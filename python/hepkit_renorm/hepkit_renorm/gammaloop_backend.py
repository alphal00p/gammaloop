"""The loop back-end on GammaLoop's UV forest: ``--loop-backend gammaloop --gammaloop <binary>``.

:class:`GammaLoopBackend` implements :class:`~hepkit_renorm.backend.LoopBackend` with GammaLoop's command line
(``import model`` + ``import graphs`` + ``renormalize --records``; the contract of the command is
``SCRATCHPAD/automation/stageE/gl_cli/CONTRACT.md``, DESIGN_R3 2.5, T14, T15). It serves the one-loop graphs of
order 1 (the swap of the package's own one-loop back-end; order ``l >= 2`` is the package ``gl_adapter``) and is
registered with the driver under the name ``"gammaloop"`` when this module is imported
(:func:`~hepkit_renorm.driver.register_loop_backend`).

What it computes
----------------
For a multiplet-level graph ``K`` of a class (a :class:`~hepkit_renorm.graphs.GraphRecord` with its canonical
topology key) the value on fingerprint samples is (scout_swap 3.3, checked by running on 11 classes against the
package's one-loop back-end)::

    value(K) = sum_{t in component_tuples(written, class)}  sum_{d generated for t, key(d) = K}
               sum_{(r, k)}  fp.evaluate(c_d[r, k], reduced_samples(samples, components(t)))

with ``c_d[r, k]`` the package's coefficient of the component diagram ``d``: GammaLoop's record of ``d`` translated
by :mod:`hepkit_renorm.extraction` (:func:`~hepkit_renorm.extraction.record_keys`,
:func:`~hepkit_renorm.extraction.to_package`). Graphs the generator does not produce (group-theoretical zeros) are
zero. The model is the format-version-2 tree model written in-process from the order store
(:func:`~hepkit_renorm.output.tree_model`, Feynman gauge, as the driver's step ``tree_model``), never a shipped file.

The steps of :meth:`GammaLoopBackend.prepare_many`
-------------------------------------------------
1. Generation (forked workers, the generator with ``threads = 1``; no generation in the parent): for every component
   tuple of every class asked for, the one-loop diagrams with the package's generation options
   (:func:`~hepkit_renorm.hepkit_graphs.generation_options`) and ``projector = "1"``, ``numerator_prefactor = 1``
   (DESIGN_R3 T26 (b): GammaLoop refuses any other weight under BMHV); per diagram its multiplet-level key
   (:func:`~hepkit_renorm.hepkit_graphs.topology`), its legs (:class:`~hepkit_renorm.extraction.DiagramLegs`) and its
   DOT text.
2. Identity: the graph id written into the DOT (``feynkit_name``) is ``<class>-<digest>`` with the sha256 of the
   DOT in canonical form (:func:`canonical_dot`: the generator writes the ``num_interface`` lists in an order that
   changes from run to run), the written model, the settings and the binary's ``GAMMALOOP_ID`` (the caller digest of
   DESIGN_R3 2.5).
3. The forest: the diagrams of one component tuple form one graph set (GammaLoop refuses graphs with different
   external states in one process): ``import graphs <set> -p <name> -i <name>`` and ``renormalize -p <name> -i <name>
   --records <file> --symbolic-couplings [--resume]``; the sets are spread over at most ``processes`` chunks, each
   one ``gammaloop`` process (:func:`run_gammaloop`, the one place where the binary is called) with the BMHV settings
   of bookkeeping B* (:data:`SETTINGS`). A set is complete when its journal has the ``finished`` line
   (:func:`read_records`); chunk and set directories are named by their graph ids, so a rerun in the same work
   directory reads a complete set and resumes an incomplete one with the command's ``--resume``. A diagram whose record
   failed (``status`` ``failed``) is kept with its error: every graph of its key is refused by
   :meth:`~GammaLoopBackend.prepare_many` (:class:`GammaLoopError` naming the diagram and the engine's error); the
   other graphs are served.
4. Translation (forked workers): every key ``k >= 1`` of every ok record, once per diagram; the coefficients of the
   diagrams of one component tuple and one multiplet-level key are added.

Values are cached by the package's :class:`~hepkit_renorm.class_results.ResultCache` only (no third cache): the
back-end's :attr:`~GammaLoopBackend.cache_id` holds the binary's ``GAMMALOOP_ID``, the sha256 of the written model
and :data:`TRANSLATOR_VERSION`, so a value computed by one binary is never taken for another.
"""

from __future__ import annotations

import concurrent.futures
import hashlib
import json
import multiprocessing
import os
import re
import subprocess
from collections import defaultdict
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from symbolica import Expression

from .backend import ONE_LOOP, Capabilities, LoopBackend, LoopRequest, PreparedGraph
from .diagrams import graph_propagators, line_keys, store_families
from .extraction import (
    DiagramLegs,
    TranslationError,
    coupling_map,
    leg_labels,
    record_keys,
    reduced_samples,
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
    "GAMMALOOP_DIMENSION",
    "MAX_SPLIT_GAMMAS",
    "RECORD_SCHEMA",
    "SETTINGS",
    "TRANSLATOR_VERSION",
    "GammaLoopBackend",
    "GammaLoopError",
    "canonical_dot",
    "gammaloop_capabilities",
    "read_records",
    "run_gammaloop",
]

GAMMALOOP_DIMENSION = "dim"
"""The name of GammaLoop's own symbol of the full dimension (``gammalooprs::dim``) in its records: the forest writes
the full slots ``mink(d)`` of the generator's numerators with it."""

RECORD_SCHEMA = "gammaloop.renormalize.record/1"
"""The record schema the translator reads (gl_cli contract, section 3)."""

CAPABILITIES_SCHEMA = "gammaloop.renormalize.capabilities/1"

TRANSLATOR_VERSION = "1"
"""Changes whenever the translation of a record changes (part of :attr:`GammaLoopBackend.cache_id`)."""

MAX_SPLIT_GAMMAS = 1000
"""The limit of full gamma matrices per term that the BMHV algebra of GammaLoop splits into barred and hatted parts.
Its default, 12, refuses the one-loop quark triangles of ``G G G`` (18 full gammas, measured) and, with the loop
momentum embedding of the engine line that reads function-valued index labels, every one-loop graph of ghost number
one (56 to 69 for ``B gh_B``, measured: with 100 all seven diagrams pass, 28 to 40 s each in a debug build, and equal
the package); the engine's own chiral-QED tests use 1000."""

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


class GammaLoopError(RuntimeError):
    """The binary failed: no ``finished`` line in a journal, a record with ``status`` ``failed``, a missing record, a
    record of another schema or binary, or capabilities that do not serve the request."""


# ---------------------------------------------------------------------------------------------- the binary
def run_gammaloop(binary: Path | str, state: Path | str, commands: Sequence[str], log: Path | str) -> int:
    """Run ``commands`` (each a command of ``gammaloop run``) in one process of ``binary`` with the private state
    directory ``state`` (deleted first by ``--clean-state``), output and errors appended to ``log``; the exit status.
    The one place where the package calls the binary. The subprocess runs with one Rayon thread
    (``RAYON_NUM_THREADS=1``): parallelism comes from several processes."""
    env = dict(os.environ, RAYON_NUM_THREADS="1")
    line = "; ".join([*commands, "quit"])
    with open(log, "ab") as out:
        out.write(f"$ {binary} --clean-state -s {state} -n run -c {line!r}\n".encode())
        out.flush()
        return subprocess.run(
            [str(binary), "--clean-state", "-s", str(state), "-n", "run", "-c", line],
            stdout=out,
            stderr=subprocess.STDOUT,
            stdin=subprocess.DEVNULL,
            env=env,
            check=False,
        ).returncode


def gammaloop_capabilities(binary: Path | str, scratch: Path | str) -> dict:
    """The capabilities JSON of ``binary`` (gl_cli contract, section 5), written into ``scratch``."""
    scratch = Path(scratch)
    scratch.mkdir(parents=True, exist_ok=True)
    path = scratch / "capabilities.json"
    if path.exists():
        path.unlink()
    rc = run_gammaloop(binary, scratch / "state", [f"renormalize --capabilities {path}"], scratch / "capabilities.log")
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


def read_records(path: Path | str, ids: Sequence[str], gammaloop_id: str) -> dict[str, dict]:
    """The records of ``ids`` in the records file ``path`` of a finished chunk (its journal ``<path>.journal`` has the
    ``finished`` line): ``{id: record}``, failed ones included (``status`` ``failed`` with the ``error``). Raises
    :class:`GammaLoopError` for a missing journal line, a missing record, or a record of another schema or binary."""
    path = Path(path)
    journal = Path(str(path) + ".journal")
    events = [json.loads(x) for x in journal.read_text().splitlines() if x.strip()] if journal.exists() else []
    if not any(e.get("event") == "finished" for e in events):
        raise GammaLoopError(f"{journal}: no 'finished' line (the command did not complete)")
    out = {}
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        rec = json.loads(line)
        out[rec["id"]] = rec
    for gid in ids:
        rec = out.get(gid)
        if rec is None:
            raise GammaLoopError(f"{path}: no record of graph {gid}")
        if rec.get("schema") != RECORD_SCHEMA:
            raise GammaLoopError(f"{path}: record {gid} of schema {rec.get('schema')!r}")
        if rec.get("gammaloop_id") != gammaloop_id:
            raise GammaLoopError(f"{path}: record {gid} of binary {rec.get('gammaloop_id')!r}, not {gammaloop_id!r}")
        if rec.get("status") not in ("ok", "failed"):
            raise GammaLoopError(f"{path}: record {gid} with status {rec.get('status')!r}")
    return {gid: out[gid] for gid in ids}


# ---------------------------------------------------------------------------------------------- generation
@dataclass
class _Diagram:
    """One component diagram: its class, component tuple (particles and components), multiplet-level key, legs and
    DOT text (with the graph id written in)."""

    fields: tuple[str, ...]
    particles: tuple[str, ...]
    components: tuple[tuple[tuple[int, int], ...], ...]
    key: tuple
    legs: DiagramLegs
    dot: str
    id: str = ""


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
    """Generation of one component tuple in a forked worker (module docstring, step 1): plain data only."""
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
        top, _ = topology(d, written, model, fields, backend.families, backend.line_keys, index)
        legs = DiagramLegs.of(d, index)
        out.append((fields, particles, comps, top.key, legs.hedge_leg, legs.edge_momentum, d.to_dot()))
    return out


def _translate(job: tuple[str, int]) -> tuple[str, dict[tuple[int, int], str] | str]:
    """Translation of one record in a forked worker (module docstring, step 4): canonical strings, or the refusal of
    the translator as a string."""
    gid, _ = job
    backend: GammaLoopBackend = _STATE["backend"]  # type: ignore[assignment]
    record, diagram = _STATE["records"][gid], _STATE["diagrams"][gid]  # type: ignore[index]
    try:
        return gid, {rk: e.to_canonical_string() for rk, e in backend.translate(record, diagram).items()}
    except TranslationError as error:
        return gid, f"translation: {error}"


def _pool_map(fn: Callable, jobs: Sequence, processes: int) -> list:
    if processes <= 1 or len(jobs) < 2:
        return [fn(j) for j in jobs]
    with multiprocessing.get_context("fork").Pool(min(processes, len(jobs))) as pool:
        return pool.map(fn, jobs, chunksize=1)


# ---------------------------------------------------------------------------------------------- back-end
class GammaLoopBackend(LoopBackend):
    """The loop back-end on GammaLoop's UV forest (module docstring).

    ``model`` and ``store`` (the order store of order ``< order``; at order 1 the tree store), ``binary`` the GammaLoop
    command-line binary, ``workdir`` the directory of DOTs, records and logs, ``processes`` the number of worker
    processes (generation, binary, translation), ``classes`` the leg classes prepared together with the first class
    asked for (the driver passes every class of ghost number 0 and 1, so that one parallel batch serves the whole
    order; default: only the classes asked for)."""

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
        self.workdir.mkdir(parents=True, exist_ok=True)
        caps = gammaloop_capabilities(self.binary, self.workdir / "capabilities")
        self.gammaloop_id = str(caps["gammaloop_id"])
        self.written = tree_model(model, WriterOptions(schema="v2", substitutions=_gauge(model)))
        self.model_text = self.written.json_string(None)
        self.model_sha256 = hashlib.sha256(self.model_text.encode()).hexdigest()
        self.model_path = self.workdir / f"model_{self.model_sha256[:16]}.json"  # a "-" would name a restriction
        if not self.model_path.exists():
            self.model_path.write_text(self.model_text)
        self.regularization = self.written.data["regularization"]
        self.native = _native_factor(model, self.written.options.native_colour)
        self.couplings = coupling_map(model, self.written, self.written.data)
        self.families = tuple(store_families(model, store, order))
        self.line_keys = set(line_keys(graph_propagators(model, store)))
        self.values: dict[tuple[str, ...], dict[tuple, list]] = {}
        self.failures: dict[tuple[str, ...], dict[tuple, list[tuple[str, str]]]] = {}
        self.statistics = {"diagrams": 0, "chunks": 0, "failed_diagrams": 0, "graphs_without_diagram": 0}

    # ------------------------------------------------------------------ identity
    @property
    def cache_id(self) -> str:
        """``GammaLoopBackend:<GAMMALOOP_ID>:<written model sha256, 16>:t<TRANSLATOR_VERSION>`` (module docstring)."""
        return f"GammaLoopBackend:{self.gammaloop_id}:{self.model_sha256[:16]}:t{TRANSLATOR_VERSION}"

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
        failed = [
            (g.name or str(g.key), gid, error)
            for g in graphs
            for gid, error in self.failures[tuple(leg.field for leg in g.legs)].get(g.key, [])
        ]
        if failed:
            name, gid, error = failed[0]
            raise GammaLoopError(
                f"{len(failed)} component diagram(s) of the graphs asked for failed in GammaLoop; graph {name}, "
                f"diagram {gid}: {error.strip()[:2000]}"
            )
        out = []
        for g in graphs:
            fields = tuple(leg.field for leg in g.legs)
            data = self.values[fields].get(g.key, [])
            if not data:
                self.statistics["graphs_without_diagram"] += 1
            omega = g.superficial_degree(model.fields)
            out.append(PreparedGraph(g, 1, omega, 0, data))
        return out

    def _note(self, text: str) -> None:
        if self.log is not None:
            self.log(text)

    def _prepare_classes(self, classes: Sequence[tuple[str, ...]]) -> None:
        """Steps 1-4 of the module docstring for ``classes``; fills :attr:`values`."""
        jobs = []
        for fields in classes:
            insertions = sum(self.model.fields[f].ghost_number for f in fields)
            if insertions not in (0, 1):
                raise ValueError(f"class {fields}: ghost number {insertions} has no loop graphs in the recipe")
            jobs += [(fields, tuple(t), insertions) for t in component_tuples(self.written, fields)]
        _STATE.clear()
        _STATE["backend"] = self
        try:
            generated = [d for part in _pool_map(_generate, jobs, self.processes) for d in part]
        finally:
            _STATE.clear()
        diagrams: dict[str, _Diagram] = {}
        settings_sha = hashlib.sha256(SETTINGS.encode()).hexdigest()
        for fields, particles, comps, key, hedge_leg, edge_momentum, dot in generated:
            digest = hashlib.sha256(
                "\0".join([canonical_dot(dot), self.model_sha256, settings_sha, self.gammaloop_id]).encode()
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
            )
        self.statistics["diagrams"] += len(diagrams)
        self._note(f"gammaloop: {len(diagrams)} diagrams of {len(classes)} classes ({len(jobs)} component tuples)")
        records = self._run_forest(diagrams)
        failures: dict[tuple[str, ...], dict[tuple, list]] = {c: defaultdict(list) for c in classes}
        for gid, rec in sorted(records.items()):
            if rec["status"] != "ok":
                failures[diagrams[gid].fields][diagrams[gid].key].append((gid, str(rec.get("error"))))
        self.statistics["failed_diagrams"] += sum(len(x) for by in failures.values() for x in by.values())
        _STATE.clear()
        _STATE.update(backend=self, records=records, diagrams=diagrams)
        try:
            ok = [(gid, 0) for gid in sorted(diagrams) if records[gid]["status"] == "ok"]
            translated = dict(_pool_map(_translate, ok, self.processes))
        finally:
            _STATE.clear()
        per: dict[tuple[str, ...], dict[tuple, dict]] = {c: defaultdict(dict) for c in classes}
        for gid, coeffs in sorted(translated.items()):
            d = diagrams[gid]
            if isinstance(coeffs, str):
                failures[d.fields][d.key].append((gid, coeffs))
                self.statistics["failed_diagrams"] += 1
                continue
            acc = per[d.fields][d.key].setdefault(d.components, {})
            for rk, text in coeffs.items():
                acc[rk] = (acc.get(rk, Expression.num(0)) + Expression.parse(text)).expand()
        for fields in classes:
            self.failures[fields] = dict(failures[fields])
            self.values[fields] = {
                key: [(comps, {rk: e for rk, e in sorted(c.items()) if e != _ZERO}) for comps, c in sorted(by.items())]
                for key, by in per[fields].items()
            }

    def _run_forest(self, diagrams: Mapping[str, _Diagram]) -> dict[str, dict]:
        """Step 3 of the module docstring: the records of every diagram. GammaLoop builds one process per imported
        graph set and refuses graphs with different external states in one set, so the diagrams of each component
        tuple are one set (``import graphs`` + ``renormalize --records`` with its own process name and records file);
        the sets are spread over at most ``processes`` chunks, the largest first to the smallest chunk, and each chunk
        is one ``gammaloop`` process."""
        if not diagrams:
            return {}
        groups: dict[tuple[str, ...], list[str]] = defaultdict(list)
        for gid in sorted(diagrams):
            groups[diagrams[gid].particles].append(gid)
        n = min(self.processes, len(groups))
        chunks: list[list[list[str]]] = [[] for _ in range(n)]
        loads = [0] * n
        for _, ids in sorted(groups.items(), key=lambda item: (-len(item[1]), item[0])):
            j = loads.index(min(loads))
            chunks[j].append(ids)
            loads[j] += len(ids)
        settings = self.workdir / "settings.toml"
        if not settings.exists() or settings.read_text() != SETTINGS:
            settings.write_text(SETTINGS)

        def finished(journal: Path) -> bool:
            return journal.exists() and any(
                json.loads(x).get("event") == "finished" for x in journal.read_text().splitlines() if x.strip()
            )

        def run(chunk: list[list[str]]) -> dict[str, dict]:
            name = hashlib.sha256("\n".join(g for ids in chunk for g in ids).encode()).hexdigest()[:16]
            base = self.workdir / "chunks" / name
            commands = [f"set global file {settings}", f"import model {self.model_path}"]
            sets = []
            for ids in chunk:
                label = "s" + hashlib.sha256("\n".join(ids).encode()).hexdigest()[:12]
                dots = base / label / "dots"
                dots.mkdir(parents=True, exist_ok=True)
                for gid in ids:
                    path = dots / f"{gid}.dot"
                    if not path.exists():
                        path.write_text(diagrams[gid].dot)
                records = base / label / "records.jsonl"
                sets.append((ids, records))
                if finished(Path(f"{records}.journal")):
                    try:
                        read_records(records, ids, self.gammaloop_id)
                        continue  # complete from an earlier run in this work directory
                    except GammaLoopError:
                        pass  # incomplete: run again with --resume
                commands += [
                    f"import graphs {dots} -p {label} -i {label}",
                    f"renormalize -p {label} -i {label} --records {records} --symbolic-couplings"
                    + (" --resume" if records.exists() else ""),
                ]
            rc = 0
            if len(commands) > 2:
                rc = run_gammaloop(self.binary, base / "state", commands, base / "gammaloop.log")
            out = {}
            for ids, records in sets:
                try:
                    out.update(read_records(records, ids, self.gammaloop_id))
                except GammaLoopError as error:
                    raise GammaLoopError(f"{error} (exit status {rc}; log {base / 'gammaloop.log'})") from None
            return out

        self.statistics["chunks"] += len(chunks)
        out: dict[str, dict] = {}
        with concurrent.futures.ThreadPoolExecutor(max_workers=n) as pool:
            for part in pool.map(run, chunks):
                out.update(part)
        return out

    # ------------------------------------------------------------------ translation
    def translate(self, record: Mapping, diagram: _Diagram) -> dict[tuple[int, int], Expression]:
        """The package's ``c[r, k]`` (``k >= 1``) of one record (module docstring, step 4), labelled by the standard
        legs of the class."""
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
        coeffs = record_keys(keys, 1, tag=reg["evanescent_tag"], dimensions=(*full, reg["hat_dimension"]))
        labels = leg_labels(self.model, standard_legs(self.model.fields, list(diagram.fields)), self.native)
        out = {}
        for rk, expr in coeffs.items():
            try:
                value = to_package(
                    expr, labels, legs, self.couplings, dimension=full, hat_dimension=reg["hat_dimension"]
                )
            except TranslationError as error:
                raise TranslationError(f"record {record['id']} key {rk}: {error}") from None
            if value.expand() != _ZERO:
                out[rk] = value
        return out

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
