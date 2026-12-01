"""The loop back-end on GammaLoop's UV forest: ``--loop-backend gammaloop --gammaloop <binary>``.

:class:`GammaLoopBackend` implements :class:`~hepkit_renorm.backend.LoopBackend` with GammaLoop's command line
(``import model`` + ``import graphs`` + ``renormalize --records``; the contract of the command is
``SCRATCHPAD/automation/stageE/gl_cli/CONTRACT.md``, version 11, DESIGN_R3 2.5, T14, T15). It serves the one-loop
graphs of order 1 (the swap of the package's own one-loop back-end; order ``l >= 2`` is the package ``gl_adapter``)
and is registered with the driver under the name ``"gammaloop"`` when this module is imported
(:func:`~hepkit_renorm.driver.register_loop_backend`).

What it computes
----------------
For a multiplet-level graph ``K`` of a class (a :class:`~hepkit_renorm.graphs.GraphRecord` with its canonical
topology key) the value on fingerprint samples is (scout_swap 3.3, checked by running on 11 classes against the
package's one-loop back-end)::

    value(K) = sum_{t in component_tuples(written, class)}  sum_{d generated for t, key(d) = K}
               sum_{(r, k)}  fp.evaluate(c_d[r, k], reduced_samples(samples, components(t)))

with ``c_d[r, k]`` the package's coefficient of the component diagram ``d``: GammaLoop's record of ``d`` translated
by :mod:`hepkit_renorm.extraction` (:func:`~hepkit_renorm.extraction.record_keys` with the record's own loop count,
:func:`~hepkit_renorm.extraction.to_package`). Graphs the generator does not produce (group-theoretical zeros) are
zero. The model is the format-version-2 tree model written in-process from the order store
(:func:`~hepkit_renorm.output.tree_model`, Feynman gauge, as the driver's step ``tree_model``), never a shipped file.

Outcomes of a graph
-------------------
Every component diagram ends with one :class:`DiagramOutcome`: ``ok`` (translated, its value is served), ``refused``
(the engine's named refusal, ``reason`` = the ``LorentzError`` variant of the record's ``refusal``), ``failed`` (an
engine failure, ``reason`` ``EngineFailure``; ``TimedOut`` for a record ``timed_out`` of the binary's own per-graph
wall limit; or no record at all, ``NoRecord``, also after the watchdog stopped a binary that made no progress) or ``rejected`` (the adapter could not use the record: ``reason`` = the name of the
translator's or the record check's error, e.g. ``RecordError``, ``NonLocalPower``, ``NonLocalKey``, or
``WorkerDied`` / ``WorkerTimeout`` from the watchdog of the worker processes). A graph is served only when every one
of its component diagrams is ``ok``; otherwise :meth:`GammaLoopBackend.prepare_many` raises :class:`IncompleteClass`
naming every graph asked for that is not served, with the status and reason of its diagrams: a graph that is not
served is never zero and never silently dropped, and its class is incomplete (:meth:`GammaLoopBackend.incomplete`).

The steps of :meth:`GammaLoopBackend.prepare_many`
-------------------------------------------------
1. Generation (watched worker processes, the generator with ``threads = 1``; no generation in the parent): for every
   component tuple of every class asked for, the one-loop diagrams with the package's generation options
   (:func:`~hepkit_renorm.hepkit_graphs.generation_options`) and ``projector = "1"``, ``numerator_prefactor = 1``
   (DESIGN_R3 T26 (b): GammaLoop refuses any other weight under BMHV); per diagram its multiplet-level key
   (:func:`~hepkit_renorm.hepkit_graphs.topology`; a diagram whose odd slots are not determined is ``rejected``,
   ``Undetermined``), its legs (:class:`~hepkit_renorm.extraction.DiagramLegs`) and its DOT text.
2. Identity: the graph id written into the DOT (``feynkit_name``) is ``<class>-<digest>`` with the sha256 of the
   DOT in canonical form (:func:`canonical_dot`: the generator writes the ``num_interface`` lists in an order that
   changes from run to run), the written model, the settings and the binary's ``GAMMALOOP_ID`` (the caller digest of
   DESIGN_R3 2.5).
3. The forest: the diagrams of one component tuple (GammaLoop refuses graphs with different external states in one
   process), in sorted id order, form graph sets of at most :data:`SET_SIZE` diagrams; each set has its own
   directory ``<workdir>/sets/<label>`` (``label`` from its ids only: the DOTs, the records file and its journal), so
   that a rerun in the same work directory reads every finished set and resumes every unfinished one with the
   command's ``--resume`` whatever the number of processes. The sets are spread over at most ``processes`` chunks,
   each one ``gammaloop`` process (:func:`run_gammaloop`, the one place where the binary is called) with the BMHV
   settings of bookkeeping B* (:data:`SETTINGS`), under a watchdog: a binary whose journals show no progress for
   ``graph_timeout`` seconds (a per-graph wall limit) is stopped and started again with ``--resume``; the command
   then retries the interrupted graph once and records it ``failed`` the second time (gl_cli contract, section 2).
   A set is complete when its journal has the ``finished`` line; every record is checked (:func:`record_problem`:
   schema, binary, run fields, ``loops``, the engine's ``checks``).
4. Translation (watched worker processes): every key ``k >= 1`` of every ``ok`` record, once per diagram; the
   coefficients of the diagrams of one component tuple and one multiplet-level key are added.

Values are cached by the package's :class:`~hepkit_renorm.class_results.ResultCache` only (no third cache): the
back-end's :attr:`~GammaLoopBackend.cache_id` holds the binary's ``GAMMALOOP_ID``, the sha256 of the written model, of
the settings and :data:`TRANSLATOR_VERSION`, so a value computed by one binary or with other settings is never taken
for another.
"""

from __future__ import annotations

import concurrent.futures
import hashlib
import json
import multiprocessing
import os
import re
import signal
import subprocess
import time
from collections import defaultdict
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from multiprocessing.connection import wait as _wait
from pathlib import Path

import numpy as np
from symbolica import Expression

from .backend import ONE_LOOP, Capabilities, LoopBackend, LoopRequest, PreparedGraph
from .diagrams import graph_propagators, line_keys, store_families
from .extraction import (
    DiagramLegs,
    NonLocalKey,
    RecordError,
    TranslationError,
    coupling_map,
    leg_labels,
    nonlocal_survivors,
    record_keys,
    record_loops,
    reduced_samples,
    split_nonlocal,
    to_package,
)
from .fingerprint import Fingerprinter, Samples
from .functional import standard_legs
from .graphs import GraphRecord
from .hepkit_graphs import component_tuples, generation_options, process, topology
from .laurent import Laurent
from .output import WriterOptions, _native_factor, tree_model
from .spec import Model
from .store import OrderStore

__all__ = [
    "CHECK_FLAGS",
    "GAMMALOOP_DIMENSION",
    "GRAPH_TIMEOUT",
    "MAX_SPLIT_GAMMAS",
    "RECORD_SCHEMA",
    "RUN_FIELDS",
    "SETTINGS",
    "SET_SIZE",
    "TRANSLATOR_VERSION",
    "WORKER_TIMEOUT",
    "DiagramOutcome",
    "GammaLoopBackend",
    "GammaLoopError",
    "IncompleteClass",
    "canonical_dot",
    "gammaloop_capabilities",
    "read_records",
    "record_problem",
    "run_gammaloop",
    "watched_map",
]

GAMMALOOP_DIMENSION = "dim"
"""The name of GammaLoop's own symbol of the full dimension (``gammalooprs::dim``) in its records: the forest writes
the full slots ``mink(d)`` of the generator's numerators with it."""

RECORD_SCHEMA = "gammaloop.renormalize.record/1"
"""The record schema the translator reads (gl_cli contract, section 3)."""

CAPABILITIES_SCHEMA = "gammaloop.renormalize.capabilities/1"

TRANSLATOR_VERSION = "2"
"""Changes whenever the translation of a record changes (part of :attr:`GammaLoopBackend.cache_id`). 2: canonical
relabelling of dummies, locality on values, the record's own loop count."""

MAX_SPLIT_GAMMAS = 1000
"""The limit of full gamma matrices per term that the BMHV algebra of GammaLoop splits into barred and hatted parts.
Its default, 12, refuses the one-loop quark triangles of ``G G G`` (18 full gammas, measured) and every one-loop graph
of ghost number one (56 to 69 for ``B gh_B``, measured; the engine's ``SplitLimit`` refusal); the engine's own
chiral-QED tests use 1000."""

SETTINGS = f"""\
[global.generation.uv]
generate_integrated = true
[global.generation.uv.lorentz_scheme]
scheme = "bmhv"
max_split_gammas = {MAX_SPLIT_GAMMAS}
[global.generation.uv.vakint]
evaluation_methods = ["rustred"]
n_cores = 1
[global.generation.uv.renormalization_prescription]
log_divergent = "PolePart"
massive_power_divergent = "PolePart"
massless_power_divergent = "PolePart"
"""
"""GammaLoop's settings of bookkeeping B* (gl_cli contract, section 2), merged by ``set global file``: the BMHV scheme
with the symbols of the model's regularization block and the split limit :data:`MAX_SPLIT_GAMMAS`, the pole part for
every divergence class, RustRed for the vacuum integrals with one Vakint worker (parallelism comes from several
processes, :func:`run_gammaloop`)."""

RUN_FIELDS: Mapping[str, object] = {
    "lorentz_scheme": "bmhv",
    "symbolic_couplings": True,
    "record_level": "elements",
    "depth_margin": 0,
}
"""The run fields of a record (gl_cli contract, section 3) for the command this back-end runs (``--symbolic-couplings``,
the default record level ``elements`` and depth margin ``0``, the settings :data:`SETTINGS`): a record with another
value is not used (``depth_margin`` may be absent in records of binaries before contract v10)."""

CHECK_FLAGS = ("auxiliary_mass", "logarithm", "master_constant", "float")
"""The engine's flags of a graph's pole keys (record field ``checks``, contract v10). ``master_constant`` and ``float``
reject the record (a master integral left symbolic or numerical is not an exact datum); ``auxiliary_mass`` and
``logarithm`` are judged on raw keys, so the translator decides on canonical values (module docstring of
:mod:`hepkit_renorm.extraction`)."""

GRAPH_TIMEOUT = 7200.0
"""Seconds without progress in a binary's journals (no graph started or done) after which the watchdog stops the
binary (step 3 of the module docstring): a per-graph wall limit. One-loop graphs of the one-family model take at most
about 260 s on a loaded host (measured)."""

WORKER_TIMEOUT = 3600.0
"""Seconds one generation job (a component tuple) or one translation job (a record) may take in a worker process
before the watchdog stops the worker (:func:`watched_map`)."""

SET_SIZE = 4
"""The largest number of diagrams of one graph set (step 3): a class with many slow diagrams of one component tuple
is spread over several processes. Independent of the number of processes, so that a rerun finds its sets."""

_STALLED = -1000
"""The exit status :func:`run_gammaloop` reports when its watchdog stopped the binary."""


class GammaLoopError(RuntimeError):
    """The binary or the back-end failed: no capabilities, capabilities that do not serve the request, or a graph
    that cannot be served (:class:`IncompleteClass`)."""


@dataclass(frozen=True)
class DiagramOutcome:
    """The end of one component diagram (module docstring, "Outcomes of a graph"): ``status`` ``ok``, ``refused``,
    ``failed`` or ``rejected``; ``reason`` the refusal's or error's name; ``detail`` the message."""

    id: str
    status: str
    reason: str = ""
    detail: str = ""

    def describe(self) -> str:
        return f"{self.id}: {self.status} ({self.reason}) {self.detail.strip()[:1500]}"


class IncompleteClass(GammaLoopError):
    """Graphs asked for that cannot be served: ``graphs`` = ``[(fields, graph name, [DiagramOutcome, ...])]`` (the
    outcomes that are not ``ok``); every class named in ``classes`` is incomplete. Never a zero."""

    def __init__(self, graphs: Sequence[tuple[tuple[str, ...], str, Sequence[DiagramOutcome]]]) -> None:
        self.graphs = [(fields, name, list(outcomes)) for fields, name, outcomes in graphs]
        self.classes = sorted({fields for fields, _, _ in self.graphs})
        counts = defaultdict(int)
        for _, _, outcomes in self.graphs:
            for o in outcomes:
                counts[(o.status, o.reason)] += 1
        first = self.graphs[0]
        super().__init__(
            f"{len(self.graphs)} graph(s) of class(es) {', '.join(' '.join(c) for c in self.classes)} cannot be served "
            f"(classes incomplete; outcomes {dict(sorted(counts.items()))}); graph {first[1]} of {' '.join(first[0])}, "
            f"diagram {first[2][0].describe()}"
        )


# ---------------------------------------------------------------------------------------------- the binary
def run_gammaloop(
    binary: Path | str,
    state: Path | str,
    commands: Sequence[str],
    log: Path | str,
    *,
    journals: Sequence[Path | str] = (),
    stall: float | None = None,
    timeout: float | None = None,
    poll: float = 2.0,
) -> int:
    """Run ``commands`` (each a command of ``gammaloop run``) in one process of ``binary`` with the private state
    directory ``state`` (deleted first by ``--clean-state``), output and errors appended to ``log``; the exit status.
    The one place where the package calls the binary. The subprocess runs with one Rayon thread
    (``RAYON_NUM_THREADS=1``; parallelism comes from several processes) in its own process group. Watchdog: with
    ``stall``, the process group is killed when none of ``journals`` (the journals of its records files) has changed
    for ``stall`` seconds; with ``timeout``, when the call has run for ``timeout`` seconds; the status is then
    ``_STALLED`` and the log says so."""
    env = dict(os.environ, RAYON_NUM_THREADS="1")
    line = "; ".join([*commands, "quit"])
    paths = [Path(j) for j in journals]

    def mark() -> tuple:
        return tuple((p.stat().st_size, p.stat().st_mtime_ns) if p.exists() else None for p in paths)

    with open(log, "ab") as out:
        out.write(f"$ {binary} --clean-state -s {state} -n run -c {line!r}\n".encode())
        out.flush()
        proc = subprocess.Popen(
            [str(binary), "--clean-state", "-s", str(state), "-n", "run", "-c", line],
            stdout=out,
            stderr=subprocess.STDOUT,
            stdin=subprocess.DEVNULL,
            env=env,
            start_new_session=True,
        )
        if stall is not None:
            poll = min(poll, max(0.2, stall / 4))
        start = last = time.monotonic()
        seen = mark()
        while True:
            try:
                return proc.wait(timeout=poll)
            except subprocess.TimeoutExpired:
                pass
            now = time.monotonic()
            current = mark()
            if current != seen:
                seen, last = current, now
            why = None
            if stall is not None and now - last > stall:
                why = f"no progress in its journals for {now - last:.0f} s (limit {stall:.0f} s)"
            elif timeout is not None and now - start > timeout:
                why = f"running for {now - start:.0f} s (limit {timeout:.0f} s)"
            if why is not None:
                try:
                    os.killpg(proc.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                proc.wait()
                out.write(f"hepkit_renorm watchdog: the binary was stopped: {why}\n".encode())
                return _STALLED


def gammaloop_capabilities(binary: Path | str, scratch: Path | str) -> dict:
    """The capabilities JSON of ``binary`` (gl_cli contract, section 5), written into ``scratch``."""
    scratch = Path(scratch)
    scratch.mkdir(parents=True, exist_ok=True)
    path = scratch / "capabilities.json"
    if path.exists():
        path.unlink()
    rc = run_gammaloop(
        binary, scratch / "state", [f"renormalize --capabilities {path}"], scratch / "capabilities.log", timeout=900
    )
    if not path.exists():
        raise GammaLoopError(f"{binary} wrote no capabilities (exit {rc}; log {scratch / 'capabilities.log'})")
    caps = json.loads(path.read_text())
    if caps.get("schema") != CAPABILITIES_SCHEMA:
        raise GammaLoopError(f"{binary}: capabilities of schema {caps.get('schema')!r}, expected {CAPABILITIES_SCHEMA}")
    if "bmhv" not in caps.get("lorentz_schemes", ()):
        raise GammaLoopError(f"{binary} does not offer the Lorentz scheme bmhv: {caps.get('lorentz_schemes')}")
    if caps.get("record_schema") != RECORD_SCHEMA:
        raise GammaLoopError(
            f"{binary} writes records of schema {caps.get('record_schema')!r}, expected {RECORD_SCHEMA}"
        )
    return caps


def _journal_events(journal: Path) -> list[dict]:
    events = []
    if journal.exists():
        for x in journal.read_text().splitlines():
            try:
                events.append(json.loads(x))
            except json.JSONDecodeError:
                pass  # a line cut by a crash; the command removes it on --resume
    return events


def _finished(journal: Path) -> bool:
    return any(e.get("event") == "finished" for e in _journal_events(journal))


def read_records(path: Path | str, ids: Sequence[str]) -> tuple[dict[str, dict], bool]:
    """``({id: record}, finished)``: the records of ``ids`` present in the records file ``path`` (an id without a
    record is absent; a line cut by a crash is skipped) and whether its journal ``<path>.journal`` has the
    ``finished`` line (the contract's only success signal)."""
    path = Path(path)
    wanted = set(ids)
    out = {}
    if path.exists():
        for line in path.read_text().splitlines():
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            if isinstance(rec, dict) and rec.get("id") in wanted:
                out[rec["id"]] = rec
    return out, _finished(Path(f"{path}.journal"))


def record_problem(record: Mapping, gammaloop_id: str, loops: int) -> str | None:
    """Why ``record`` cannot be used for a graph of ``loops`` loops generated by this back-end (``None`` if it can):
    its schema, binary, status, run fields (:data:`RUN_FIELDS`), and for an ``ok`` record its ``loops``
    (:func:`~hepkit_renorm.extraction.record_loops`), ``keys`` and ``checks`` (:data:`CHECK_FLAGS`); a ``refused``
    record must name its refusal."""
    if record.get("schema") != RECORD_SCHEMA:
        return f"record of schema {record.get('schema')!r}, expected {RECORD_SCHEMA}"
    if record.get("gammaloop_id") != gammaloop_id:
        return f"record of binary {record.get('gammaloop_id')!r}, not {gammaloop_id!r}"
    status = record.get("status")
    if status not in ("ok", "refused", "failed", "timed_out"):
        return f"record with status {status!r}"
    for name, want in RUN_FIELDS.items():
        got = record.get(name, 0 if name == "depth_margin" else None)
        if got != want:
            return f"run field {name} = {got!r}, this back-end runs with {want!r}"
    if status == "refused" and not isinstance(record.get("refusal"), str):
        return "a refused record without the name of its refusal"
    if status != "ok":
        return None
    try:
        record_loops(record, loops)
    except RecordError as error:
        return str(error)
    if not isinstance(record.get("keys"), list) or not isinstance(record.get("legs"), list):
        return "an ok record without keys or legs"
    checks = record.get("checks")
    if not isinstance(checks, dict) or any(not isinstance(checks.get(f), bool) for f in CHECK_FLAGS):
        return f"engine checks {checks!r}: expected the booleans {', '.join(CHECK_FLAGS)} (contract v10)"
    flagged = [f for f in ("master_constant", "float") if checks[f]]
    if flagged:
        return f"the engine flags the pole keys with {', '.join(flagged)}: not an exact local datum"
    return None


def _outcome(gid: str, record: Mapping | None, finished: bool, problem: str | None, where: str) -> DiagramOutcome:
    if record is None:
        why = "the set finished without it" if finished else "the command did not finish (no 'finished' line)"
        return DiagramOutcome(gid, "failed", "NoRecord", f"no record: {why}; {where}")
    if problem is not None:
        return DiagramOutcome(gid, "rejected", "RecordError", problem)
    status = record["status"]
    if status == "refused":
        return DiagramOutcome(gid, "refused", str(record["refusal"]), str(record.get("error", "")))
    if status == "failed":
        return DiagramOutcome(gid, "failed", "EngineFailure", str(record.get("error", "")))
    if status == "timed_out":  # the per-graph wall limit of the binary (announced for the contract after v11)
        return DiagramOutcome(gid, "failed", "TimedOut", str(record.get("error", "")))
    return DiagramOutcome(gid, "ok")


# ---------------------------------------------------------------------------------------------- watched workers
def _worker_loop(fn: Callable, jobs: Sequence, conn) -> None:
    while True:
        try:
            index = conn.recv()
        except (EOFError, OSError):
            return
        if index is None:
            return
        try:
            out = ("ok", fn(jobs[index]))
        except (KeyboardInterrupt, SystemExit):
            raise
        except BaseException as error:  # noqa: BLE001 - every error of one job, a Rust panic too, is that job's outcome
            out = ("error", f"{type(error).__name__}: {error}")
        conn.send((index, out))


def watched_map(fn: Callable, jobs: Sequence, processes: int, timeout: float | None) -> list[tuple[str, object]]:
    """``fn(job)`` for every job in at most ``processes`` forked worker processes, each job under a watchdog:
    ``[(status, value)]`` in the order of ``jobs`` with status ``ok`` (``value`` = the result), ``error`` (an
    exception of ``fn``: ``"<name>: <message>"``), ``died`` (the worker died during the job, as a crash of native code
    would: its exit code) or ``timeout`` (the job ran longer than ``timeout`` seconds: its worker is killed). A dead
    or killed worker is replaced; the other jobs go on. Results must be picklable; ``fn`` and ``jobs`` reach the
    workers by the fork."""
    n = len(jobs)
    results: list[tuple[str, object] | None] = [None] * n
    if not n:
        return []
    ctx = multiprocessing.get_context("fork")
    pending = list(range(n))
    active: dict = {}  # connection -> [process, job index or None, start]

    def start() -> None:
        parent, child = ctx.Pipe()
        proc = ctx.Process(target=_worker_loop, args=(fn, jobs, child), daemon=True)
        proc.start()
        child.close()
        active[parent] = [proc, None, 0.0]
        assign(parent)

    def assign(conn) -> None:
        if pending:
            index = pending.pop(0)
            active[conn][1:] = [index, time.monotonic()]
            conn.send(index)
        else:
            proc = active.pop(conn)[0]
            try:
                conn.send(None)
            except OSError:
                pass
            conn.close()
            proc.join(timeout=10)
            if proc.is_alive():
                proc.kill()
                proc.join()

    def lost(conn, status: str, text: str) -> None:
        proc, index, _ = active.pop(conn)
        if proc.is_alive():
            proc.kill()
        proc.join()
        conn.close()
        if index is not None and results[index] is None:
            results[index] = (status, text.format(code=proc.exitcode))
        if pending:
            start()

    for _ in range(max(1, min(processes, n))):
        if pending:
            start()
    while active:
        sentinels = {state[0].sentinel: conn for conn, state in active.items()}
        ready = _wait([*active, *sentinels], timeout=1.0)
        for conn in [r for r in ready if r in active]:
            try:
                index, out = conn.recv()
            except (EOFError, OSError):
                lost(conn, "died", "the worker died during the job (exit code {code})")
                continue
            results[index] = out
            assign(conn)
        for sentinel in [r for r in ready if r in sentinels]:
            conn = sentinels[sentinel]
            if conn in active and not conn.poll():
                lost(conn, "died", "the worker died during the job (exit code {code})")
        if timeout is not None:
            now = time.monotonic()
            for conn, (_, index, t0) in list(active.items()):
                if index is not None and now - t0 > timeout:
                    lost(conn, "timeout", f"no result after {timeout:.0f} s (the worker was stopped)")
    return [r if r is not None else ("died", "no result") for r in results]


# ---------------------------------------------------------------------------------------------- generation
@dataclass
class _Diagram:
    """One component diagram: its class, component tuple (particles and components), multiplet-level key, legs and
    DOT text (with the graph id written in); ``determined`` from :func:`~hepkit_renorm.hepkit_graphs.topology`."""

    fields: tuple[str, ...]
    particles: tuple[str, ...]
    components: tuple[tuple[tuple[int, int], ...], ...]
    key: tuple
    legs: DiagramLegs
    dot: str
    id: str = ""
    determined: bool = True


_STATE: dict[str, object] = {}
_NAME = re.compile(r'feynkit_name="[^"]*"')
_INTERFACE = re.compile(r'num_interface="((?:[^"\\]|\\.)*)"')


def canonical_dot(text: str) -> str:
    """A DOT of ``FeynmanDiagram.to_dot()`` with every ``num_interface`` list sorted, for the graph id only: the
    generator writes these lists in an order that changes from run to run (measured), and the graph id is a digest of
    the DOT. The DOT handed to GammaLoop keeps FeynKit's own order, which its reader needs (measured: a sorted list
    makes ``import graphs`` refuse the diagram, "diagram-wide numerator differs from the product of the vertex and edge
    numerator fragments")."""

    def sort(match: re.Match) -> str:
        entries = json.loads(match.group(1).replace('\\"', '"'))
        return 'num_interface="' + json.dumps(sorted(entries), separators=(",", ":")).replace('"', '\\"') + '"'

    return _INTERFACE.sub(sort, text)


_ZERO = Expression.num(0)


def _generate(job: tuple[tuple[str, ...], tuple[str, ...], int]) -> list[tuple]:
    """Generation of one component tuple in a worker (module docstring, step 1): plain data only."""
    fields, particles, insertions = job
    backend: GammaLoopBackend = _STATE["backend"]  # type: ignore[assignment]
    hm = _STATE.get("hepkit_model")
    if hm is None:
        hm = _STATE["hepkit_model"] = backend.written.load()
    written, model = backend.written, backend.model
    from symbolica import E

    opts = generation_options(written, model, fields, loops=1, order=backend.order, insertions=insertions)
    inc, outg, index = process(written, particles)
    opts.update(projector=E("1"), numerator_prefactor=E("1"), grassmann_leg_order=sorted(index, key=index.get))
    rmap = written.reverse_map
    comps = tuple(rmap.particles[x].components for x in particles)
    out = []
    for d in hm.process(inc, outg).generate_diagrams(**opts):
        top, determined = topology(d, written, model, fields, backend.families, backend.line_keys, index)
        legs = DiagramLegs.of(d, index)
        out.append((fields, particles, comps, top.key, legs.hedge_leg, legs.edge_momentum, d.to_dot(), determined))
    return out


def _translate(gid: str) -> dict[tuple[int, int], str]:
    """Translation of one record in a worker (module docstring, step 4): canonical strings."""
    backend: GammaLoopBackend = _STATE["backend"]  # type: ignore[assignment]
    record, diagram = _STATE["records"][gid], _STATE["diagrams"][gid]  # type: ignore[index]
    return {rk: e.to_canonical_string() for rk, e in backend.translate(record, diagram).items()}


_WATCH_REASONS = {"died": "WorkerDied", "timeout": "WorkerTimeout"}


def _job_outcome(gid: str, status: str, value: object, what: str) -> DiagramOutcome:
    if status == "error":
        name, _, message = str(value).partition(": ")
        return DiagramOutcome(gid, "rejected", name, f"{what}: {message}")
    return DiagramOutcome(gid, "rejected", _WATCH_REASONS.get(status, status), f"{what}: {value}")


# ---------------------------------------------------------------------------------------------- back-end
class GammaLoopBackend(LoopBackend):
    """The loop back-end on GammaLoop's UV forest (module docstring).

    ``model`` and ``store`` (the order store of order ``< order``; at order 1 the tree store), ``binary`` the GammaLoop
    command-line binary, ``workdir`` the directory of DOTs, records and logs, ``processes`` the number of worker
    processes (generation, binary, translation), ``classes`` the leg classes prepared together with the first class
    asked for (the driver passes every class of ghost number 0 and 1, so that one parallel batch serves the whole
    order; default: only the classes asked for), ``graph_timeout`` the per-graph wall limit of the binary's watchdog
    and ``worker_timeout`` the limit of one generation or translation job (:data:`GRAPH_TIMEOUT`,
    :data:`WORKER_TIMEOUT`)."""

    max_loops = 1
    capabilities = Capabilities(max_order=1, bookkeepings=frozenset({"A", "B"}), exact_finite=False)

    def __init__(
        self,
        model: Model,
        store: OrderStore,
        binary: Path | str,
        workdir: Path | str,
        *,
        order: int = 1,
        processes: int = 1,
        classes: Sequence[Sequence[str]] = (),
        log: Callable[[str], None] | None = None,
        graph_timeout: float | None = GRAPH_TIMEOUT,
        worker_timeout: float | None = WORKER_TIMEOUT,
    ) -> None:
        if order != 1:
            raise NotImplementedError(
                "the GammaLoop back-end of this package serves order 1 (order l >= 2: gl_adapter)"
            )
        self.model, self.store, self.order = model, store, order
        self.binary = Path(binary).resolve()
        if not os.access(self.binary, os.X_OK):
            raise GammaLoopError(f"no executable GammaLoop binary at {self.binary}")
        self.workdir = Path(workdir).resolve()
        self.processes = max(1, processes)
        self.batch = [tuple(c) for c in classes]
        self.log = log
        self.graph_timeout, self.worker_timeout = graph_timeout, worker_timeout
        self.workdir.mkdir(parents=True, exist_ok=True)
        caps = gammaloop_capabilities(self.binary, self.workdir / "capabilities")
        self.gammaloop_id = str(caps["gammaloop_id"])
        self.written = tree_model(model, WriterOptions(schema="v2", substitutions=_gauge(model)))
        self._model_written()
        self.settings_sha256 = hashlib.sha256(SETTINGS.encode()).hexdigest()
        self.regularization = self.written.data["regularization"]
        self.native = _native_factor(model, self.written.options.native_colour)
        self.families = tuple(store_families(model, store, order))
        self.line_keys = set(line_keys(graph_propagators(model, store)))
        self.values: dict[tuple[str, ...], dict[tuple, list]] = {}
        self.outcomes: dict[tuple[str, ...], dict[tuple, list[DiagramOutcome]]] = {}
        self.class_failures: dict[tuple[str, ...], list[DiagramOutcome]] = {}
        self._samplers: dict[tuple, list[tuple[Fingerprinter, Samples]]] = {}
        self.statistics = {
            "diagrams": 0,
            "chunks": 0,
            "launches": 0,
            "stalled": 0,
            "not_ok_diagrams": 0,
            "graphs_without_diagram": 0,
        }

    def _model_written(self) -> None:
        """The written model's text, digest, file and couplings (after :attr:`written` is set or changed)."""
        self.model_text = self.written.json_string(None)
        self.model_sha256 = hashlib.sha256(self.model_text.encode()).hexdigest()
        self.model_path = self.workdir / f"model_{self.model_sha256[:16]}.json"  # a "-" would name a restriction
        if not self.model_path.exists() or self.model_path.read_text() != self.model_text:
            self.model_path.write_text(self.model_text)
        self.couplings = coupling_map(self.model, self.written, self.written.data)

    # ------------------------------------------------------------------ identity
    @property
    def cache_id(self) -> str:
        """``GammaLoopBackend:<GAMMALOOP_ID>:<written model sha256, 16>:<settings sha256, 8>:t<TRANSLATOR_VERSION>``
        (module docstring)."""
        return (
            f"GammaLoopBackend:{self.gammaloop_id}:{self.model_sha256[:16]}:{self.settings_sha256[:8]}"
            f":t{TRANSLATOR_VERSION}"
        )

    def supports(self, graph: GraphRecord, request: LoopRequest = ONE_LOOP) -> bool:
        """One-loop graphs of order 1 with a topology key, tree vertices only, legs without flavour slots."""
        return not self._refusal(graph, request)

    def _refusal(self, graph: GraphRecord, request: LoopRequest) -> str:
        if request.order != 1:
            return f"order {request.order} (the GammaLoop back-end of this package serves order 1)"
        if graph.loops != 1:
            return f"{graph.loops} loops"
        if graph.key is None:
            return "no topology key (the graph does not come from an enumeration)"
        if any(getattr(v, "laurent", None) is not None or getattr(v, "order", 0) for v in graph.vertices):
            return "a counterterm vertex"
        if any(s.space.kind == "flavour" for leg in graph.legs for s in self.model.fields[leg.field].slots):
            return "a leg with a flavour slot (three families: swap_flavour)"
        return ""

    def incomplete(self) -> dict[tuple[str, ...], dict[tuple, list[DiagramOutcome]]]:
        """Every prepared class with at least one graph that cannot be served: ``{fields: {graph key: [outcomes that
        are not ok]}}``."""
        out = {}
        for fields, by in self.outcomes.items():
            bad = {k: [o for o in os_ if o.status != "ok"] for k, os_ in by.items()}
            bad = {k: v for k, v in bad.items() if v}
            if fields in self.class_failures:
                bad[None] = list(self.class_failures[fields])  # the generation failed: every graph
            if bad:
                out[fields] = bad
        return out

    # ------------------------------------------------------------------ preparation
    def prepare(self, graph: GraphRecord, model: Model, request: LoopRequest = ONE_LOOP) -> PreparedGraph:
        return self.prepare_many([graph], model, request)[0]

    def prepare_many(
        self, graphs: Sequence[GraphRecord], model: Model, request: LoopRequest = ONE_LOOP, *, processes: int = 1
    ) -> list[PreparedGraph]:
        if model is not self.model and model.fields is not self.model.fields:
            raise ValueError("the graphs belong to another model than the back-end's")
        for g in graphs:
            why = self._refusal(g, request)
            if why:
                raise NotImplementedError(f"graph {g.name or g.key}: {why}")
        wanted = {tuple(leg.field for leg in g.legs) for g in graphs}
        todo = [c for c in dict.fromkeys([*sorted(wanted), *(self.batch if wanted - set(self.values) else [])])]
        todo = [c for c in todo if c not in self.values]
        if todo:
            self._prepare_classes(todo)
        bad = []
        for g in graphs:
            fields = tuple(leg.field for leg in g.legs)
            not_ok = self.class_failures.get(fields, []) + [
                o for o in self.outcomes[fields].get(g.key, []) if o.status != "ok"
            ]
            if not_ok:
                bad.append((fields, g.name or str(g.key), not_ok))
        if bad:
            raise IncompleteClass(bad)
        out = []
        for g in graphs:
            fields = tuple(leg.field for leg in g.legs)
            data = self.values[fields].get(g.key, [])
            if not data and not self.outcomes[fields].get(g.key):
                self.statistics["graphs_without_diagram"] += 1
            omega = g.superficial_degree(model.fields)
            out.append(PreparedGraph(g, 1, omega, 0, data))
        return out

    def _note(self, text: str) -> None:
        if self.log is not None:
            self.log(text)

    def _prepare_classes(self, classes: Sequence[tuple[str, ...]]) -> None:
        """Steps 1-4 of the module docstring for ``classes``; fills :attr:`values` and :attr:`outcomes`."""
        jobs = []
        for fields in classes:
            insertions = sum(self.model.fields[f].ghost_number for f in fields)
            if insertions not in (0, 1):
                raise ValueError(f"class {fields}: ghost number {insertions} has no loop graphs in the recipe")
            jobs += [(fields, tuple(t), insertions) for t in component_tuples(self.written, fields)]
        _STATE.clear()
        _STATE["backend"] = self
        try:
            generated = watched_map(_generate, jobs, self.processes, self.worker_timeout)
        finally:
            _STATE.clear()
        broken: dict[tuple[str, ...], list[DiagramOutcome]] = defaultdict(list)
        for job, (status, value) in zip(jobs, generated):
            if status != "ok":
                broken[job[0]].append(
                    _job_outcome(" ".join(job[1]), status, value, "generation of the component tuple")
                )
        for fields, failures in broken.items():
            self.class_failures[fields] = failures  # no graph of the class can be served
        diagrams: dict[str, _Diagram] = {}
        for part in (value for (status, value), job in zip(generated, jobs) if status == "ok" and job[0] not in broken):
            for fields, particles, comps, key, hedge_leg, edge_momentum, dot, determined in part:
                digest = hashlib.sha256(
                    "\0".join([canonical_dot(dot), self.model_sha256, self.settings_sha256, self.gammaloop_id]).encode()
                ).hexdigest()
                gid = f"{'_'.join(fields)}-{digest[:16]}"
                if gid in diagrams:
                    raise GammaLoopError(f"two diagrams with the same DOT text in class {fields} (id {gid})")
                if _NAME.search(dot) is None:
                    raise GammaLoopError(f"a DOT without feynkit_name: {dot[:200]}")
                diagrams[gid] = _Diagram(
                    fields,
                    particles,
                    comps,
                    key,
                    DiagramLegs(hedge_leg, edge_momentum),
                    _NAME.sub(f'feynkit_name="{gid}"', dot, count=1),
                    gid,
                    determined,
                )
        self.statistics["diagrams"] += len(diagrams)
        self._note(f"gammaloop: {len(diagrams)} diagrams of {len(classes)} classes ({len(jobs)} component tuples)")
        outcomes: dict[str, DiagramOutcome] = {}
        for gid, d in diagrams.items():
            if not d.determined:
                outcomes[gid] = DiagramOutcome(
                    gid, "rejected", "Undetermined", "the slots of equal Grassmann-odd particles at a vertex"
                )
        records = self._run_forest({gid: d for gid, d in diagrams.items() if gid not in outcomes}, outcomes)
        _STATE.clear()
        _STATE.update(backend=self, records=records, diagrams=diagrams)
        ok = sorted(gid for gid, o in outcomes.items() if o.status == "ok")
        try:
            translated = watched_map(_translate, ok, self.processes, self.worker_timeout)
        finally:
            _STATE.clear()
        per: dict[tuple[str, ...], dict[tuple, dict]] = {c: defaultdict(dict) for c in classes}
        for gid, (status, value) in zip(ok, translated):
            d = diagrams[gid]
            if status != "ok":
                outcomes[gid] = _job_outcome(gid, status, value, "translation")
                continue
            acc = per[d.fields][d.key].setdefault(d.components, {})
            for rk, text in value.items():
                acc[rk] = (acc.get(rk, Expression.num(0)) + Expression.parse(text)).expand()
        by_class: dict[tuple[str, ...], dict[tuple, list[DiagramOutcome]]] = {c: defaultdict(list) for c in classes}
        for gid, d in sorted(diagrams.items()):
            by_class[d.fields][d.key].append(outcomes[gid])
        self.statistics["not_ok_diagrams"] += sum(o.status != "ok" for o in outcomes.values())
        for fields in classes:
            self.outcomes[fields] = dict(by_class[fields])
            self.values[fields] = {
                key: [(comps, {rk: e for rk, e in sorted(c.items()) if e != _ZERO}) for comps, c in sorted(by.items())]
                for key, by in per[fields].items()
            }

    def _sets(self, diagrams: Mapping[str, _Diagram]) -> list[tuple[str, list[str]]]:
        """The graph sets (step 3 of the module docstring): ``[(label, ids)]``."""
        groups: dict[tuple[str, ...], list[str]] = defaultdict(list)
        for gid in sorted(diagrams):
            groups[diagrams[gid].particles].append(gid)
        out = []
        for _, ids in sorted(groups.items()):
            for k in range(0, len(ids), SET_SIZE):
                part = ids[k : k + SET_SIZE]
                out.append(("s" + hashlib.sha256("\n".join(part).encode()).hexdigest()[:16], part))
        return out

    def _run_forest(self, diagrams: Mapping[str, _Diagram], outcomes: dict[str, DiagramOutcome]) -> dict[str, dict]:
        """Step 3 of the module docstring: the records of every diagram (``{id: record}``); fills ``outcomes`` with
        the outcome of every diagram (``ok`` for a usable ``ok`` record, before translation)."""
        if not diagrams:
            return {}
        sets = self._sets(diagrams)
        root = self.workdir / "sets"
        for label, ids in sets:
            dots = root / label / "dots"
            dots.mkdir(parents=True, exist_ok=True)
            for gid in ids:
                path = dots / f"{gid}.dot"
                if not path.exists():
                    path.write_text(diagrams[gid].dot)
        todo = [(label, ids) for label, ids in sets if not _finished(root / label / "records.jsonl.journal")]
        n = min(self.processes, len(todo))
        chunks: list[list[tuple[str, list[str]]]] = [[] for _ in range(n)]
        loads = [0] * n
        for label, ids in sorted(todo, key=lambda s: (-len(s[1]), s[0])):
            j = loads.index(min(loads))
            chunks[j].append((label, ids))
            loads[j] += len(ids)
        settings = self.workdir / "settings.toml"
        if not settings.exists() or settings.read_text() != SETTINGS:
            settings.write_text(SETTINGS)
        self.statistics["chunks"] += len(chunks)
        if chunks:
            with concurrent.futures.ThreadPoolExecutor(max_workers=len(chunks)) as pool:
                list(pool.map(lambda chunk: self._run_chunk(chunk, root, settings), chunks))
        out: dict[str, dict] = {}
        for label, ids in sets:
            path = root / label / "records.jsonl"
            records, finished = read_records(path, ids)
            for gid in ids:
                rec = records.get(gid)
                problem = None if rec is None else record_problem(rec, self.gammaloop_id, 1)
                outcomes[gid] = _outcome(gid, rec, finished, problem, f"set {root / label}")
                if outcomes[gid].status == "ok":
                    out[gid] = rec
        return out

    def _run_chunk(self, chunk: Sequence[tuple[str, list[str]]], root: Path, settings: Path) -> None:
        """One chunk of graph sets in one ``gammaloop`` process at a time (step 3 of the module docstring), started
        again with ``--resume`` as long as an unfinished set makes progress (a graph started or recorded)."""
        name = hashlib.sha256("\n".join(label for label, _ in chunk).encode()).hexdigest()[:16]
        base = self.workdir / "chunks" / name
        base.mkdir(parents=True, exist_ok=True)

        def progress(labels: Sequence[str]) -> tuple[int, int]:
            records = sum(
                len((root / x / "records.jsonl").read_text().splitlines())
                for x in labels
                if (root / x / "records.jsonl").exists()
            )
            started = sum(
                1
                for x in labels
                for e in _journal_events(root / x / "records.jsonl.journal")
                if e.get("event") == "started"
            )
            return records, started

        limit = 2 * sum(len(ids) for _, ids in chunk) + 2
        for _ in range(limit):
            labels = [x for x, _ in chunk if not _finished(root / x / "records.jsonl.journal")]
            if not labels:
                return
            before = progress(labels)
            commands = [f"set global file {settings}", f"import model {self.model_path}"]
            for label in labels:
                records = root / label / "records.jsonl"
                commands += [
                    f"import graphs {root / label / 'dots'} -p {label} -i {label}",
                    f"renormalize -p {label} -i {label} --records {records} --symbolic-couplings"
                    + (" --resume" if records.exists() else ""),
                ]
            rc = run_gammaloop(
                self.binary,
                base / "state",
                commands,
                base / "gammaloop.log",
                journals=[root / x / "records.jsonl.journal" for x in labels],
                stall=self.graph_timeout,
            )
            self.statistics["launches"] += 1
            if rc == _STALLED:
                self.statistics["stalled"] += 1
                self._note(f"gammaloop: chunk {name} stopped by the watchdog; started again with --resume")
            if progress(labels) == before:
                return

    # ------------------------------------------------------------------ translation
    def translate(self, record: Mapping, diagram: _Diagram) -> dict[tuple[int, int], Expression]:
        """The package's ``c[r, k]`` (``k >= 1``) of one record (module docstring, step 4), labelled by the standard
        legs of the class: the keys divided by the factor of the record's own loop count
        (:func:`~hepkit_renorm.extraction.record_loops`, which must be the generated graph's, one), translated after
        a canonical relabelling of dummies, the local part kept and the coefficient of every logarithm or auxiliary
        mass required to vanish as a value (:class:`~hepkit_renorm.extraction.NonLocalKey` otherwise)."""
        loops = record_loops(record, 1)
        legs = DiagramLegs(dict(diagram.legs.hedge_leg), dict(diagram.legs.edge_momentum))
        for leg in record["legs"]:
            edge = int(leg["edge"])
            if edge not in legs.edge_momentum:
                raise TranslationError(f"record {record['id']}: external momentum on edge {edge}, not an external edge")
            sign = legs.edge_momentum[edge][1]
            incoming = leg["orientation"] == "in" if "orientation" in leg else leg["flow"] == "sink"
            if incoming != (sign == 1):
                raise TranslationError(f"record {record['id']}: leg {leg} disagrees with the direction of edge {edge}")
            legs.external_momentum[int(leg["momentum"])] = legs.edge_momentum[edge]
        keys = {(int(x["r"]), int(x["k"])): x["value"] for x in record["keys"]}
        reg = self.regularization
        full = (reg["dimension"], GAMMALOOP_DIMENSION)
        coeffs = record_keys(keys, loops, tag=reg["evanescent_tag"], dimensions=(*full, reg["hat_dimension"]))
        labels = leg_labels(self.model, standard_legs(self.model.fields, list(diagram.fields)), self.native)

        def package(expr: Expression) -> Expression:
            return to_package(expr, labels, legs, self.couplings, dimension=full, hat_dimension=reg["hat_dimension"])

        out = {}
        for rk, expr in coeffs.items():
            local, nonlocal_ = split_nonlocal(expr)
            try:
                value = package(local)
                survivors = nonlocal_survivors(
                    {s: package(c) for s, c in nonlocal_.items()}, lambda c: self._nonzero(c, diagram)
                )
            except TranslationError as error:
                raise type(error)(f"record {record['id']} key {rk}: {error}") from None
            if survivors:
                raise NonLocalKey(
                    f"record {record['id']} key {rk}: the coefficient of {', '.join(survivors)} is not zero after "
                    "canonicalisation (a non-local pole)"
                )
            if value.expand() != _ZERO:
                out[rk] = value
        return out

    def _nonzero(self, expr: Expression, diagram: _Diagram) -> bool:
        """Whether a package expression of the diagram's class and components is non-zero on two independent sample
        sets in ``D = 6`` (exact, prime field; momenta conserved)."""
        key = (diagram.fields, diagram.components)
        if key not in self._samplers:
            out = []
            for seed in (101, 103):
                fp = Fingerprinter(self.model, dimension=6, seed=seed)
                smp = fp.samples(list(diagram.fields), 2, seed)
                out.append((fp, reduced_samples(self.model, smp, diagram.components)))
            self._samplers[key] = out
        for fp, smp in self._samplers[key]:
            if np.any(np.asarray(fp.evaluate(expr, smp), dtype=np.int64) % fp.field.p):
                return True
        return False

    # ------------------------------------------------------------------ evaluation
    def evaluate(self, prepared: PreparedGraph, fingerprinter: Fingerprinter, samples: Samples) -> Laurent:
        fp, p = fingerprinter, fingerprinter.field.p
        graph = prepared.graph
        if tuple(leg.labels for leg in samples.legs) != tuple(leg.labels for leg in graph.legs):
            raise ValueError("the samples' leg labels are not those of the graph (standard legs of its class)")
        coefficients: dict[tuple[int, int], np.ndarray] = {}
        for comps, per in prepared.data:
            reduced = reduced_samples(self.model, samples, comps)
            for rk, expr in per.items():
                v = np.asarray(fp.evaluate(expr, reduced), dtype=np.int64) % p
                coefficients[rk] = (coefficients.get(rk, np.zeros(samples.n, dtype=np.int64)) + v) % p
        return Laurent(1, fp.field, samples.n, {rk: v for rk, v in coefficients.items() if np.any(v)})


def _gauge(model: Model) -> dict[str, int]:
    from .matching import feynman_gauge

    return feynman_gauge(model)


# ---------------------------------------------------------------------------------------------- registration
def _factory(model: Model, store: OrderStore, order: int, options) -> GammaLoopBackend:
    """The driver's factory (:data:`~hepkit_renorm.driver.LoopBackendFactory`): the binary ``options.gammaloop``,
    the work directory ``<output>/gammaloop``, the driver's workers, every class of ghost number 0 and 1 in one
    batch."""
    from .classes import leg_classes
    from .driver import RunOptionsError

    if options.gammaloop is None:
        raise RunOptionsError("the loop back-end 'gammaloop' needs the GammaLoop binary (--gammaloop <binary>)")
    if model.generations > 1:
        raise RunOptionsError("the loop back-end 'gammaloop' serves one family (three families: swap_flavour)")
    classes = [tuple(c.fields) for g in (0, 1) for c in leg_classes(model, g)]
    return GammaLoopBackend(
        model,
        store,
        options.gammaloop,
        Path(options.output) / "gammaloop",
        order=order,
        processes=options.processes,
        classes=classes,
        log=options.log,
    )


def _register() -> None:
    from .driver import LOOP_BACKENDS, register_loop_backend

    if "gammaloop" not in LOOP_BACKENDS:
        register_loop_backend("gammaloop", _factory)


_register()
