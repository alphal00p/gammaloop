"""The loop back-end on GammaLoop's UV forest: ``--loop-backend gammaloop --gammaloop <binary>``.

:class:`GammaLoopBackend` implements :class:`~hepkit_renorm.backend.LoopBackend` with GammaLoop's command line
(``import model`` + ``import graphs`` + ``renormalize --records``). It serves the graphs of order 1, in place of the
package's own one-loop back-end, and is registered with the driver under the name ``"gammaloop"`` when this module is
imported (:func:`~hepkit_renorm.driver.register_loop_backend`).

The direct method
-----------------
The binary runs the BMHV scheme by the direct method (Lorentz scheme ``bmhv_direct``, option ``A``; :data:`SETTINGS`):
no evanescent tag, and the finite breaking read as a constant. A record (key form :data:`KEY_FORM`) holds the keys
``k`` of ``eps^-k`` of the graph's counterterm, which the back-end hands on under the package's names
(:func:`direct_keys`)::

    k >= 1   the pole, its hatted parts kept                                           c[0, k]
    k = 0    the constant, projected to four dimensions; only for ghost number one         c[1, 1]

At one loop these are the two numbers that the solver of the package reads. The package's own back-end gives the finite
breaking as the coefficient ``c[1, 1]`` of ``eta / eps``, with its hatted parts; the constant of a record is the same
number without them. The two agree in ``D = 4``, where the solver reads it. On samples in more dimensions the hatted
parts are missing, so the back-end declares ``hatted_constant = False`` (:class:`~hepkit_renorm.backend.Capabilities`):
the driver refuses a target above the order, whose remainders are made of these parts, and the data of records in
``D != 4`` come without a finite part; those of a class of ghost number zero have none in any ``D``, since they say that
nobody asked for it. Reading one that is missing is refused by name
(:attr:`~hepkit_renorm.laurent.Laurent.finite_missing`), however it is reached. A class without graphs is
zero, and so is a graph of which the generator makes no diagram, once the package's own back-end has given zero for it
(below). The expressions themselves (:meth:`GammaLoopBackend.translate`, the ``data`` of a prepared graph) know no
``D``: their ``c[1, 1]`` is complete in ``D = 4`` only.

Refused by name before a graph is computed: an order above 1 (from two loops on the class sum of the direct method takes
more than the records of its graphs: constants that a record leaves open, and the contraction of the graphs with a
counterterm vertex; the package has neither), and a binary without the direct method or with another key form. Refused
after the binary has run and before a value is used: a record of another key form, one of ghost number one whose
constant is not certified, and a constant that holds terms with a non-local factor, which the record names and does not
settle (:func:`record_problem`).

What it computes
----------------
For a multiplet-level graph ``K`` of a class (a :class:`~hepkit_renorm.graphs.GraphRecord` with its canonical
topology key) the value on fingerprint samples is (scout_swap 3.3, checked by running on 11 classes against the
package's one-loop back-end)::

    value(K) = sum_{t in component_tuples(written, class)}  sum_{d generated for t, key(d) = K}
               sum_{(r, k)}  fp.evaluate(c_d[r, k], reduced_samples(samples, components(t)))

with ``c_d[r, k]`` the package's coefficient of the component diagram ``d``: GammaLoop's record of ``d`` translated
by :mod:`hepkit_renorm.extraction` (:func:`direct_keys`, :func:`~hepkit_renorm.extraction.record_keys` with the
record's own loop count, :func:`~hepkit_renorm.extraction.to_package`). Graphs the generator does not produce
(group-theoretical zeros) are zero. The model is the format-version-2 tree model written in-process from the order store
(:func:`~hepkit_renorm.output.tree_model`, Feynman gauge, as the driver's step ``tree_model``), never a shipped file.

Outcomes of a graph
-------------------
Every component diagram ends with one :class:`DiagramOutcome`: ``ok`` (translated, its value is served), ``refused``
(the engine's named refusal, ``reason`` = the ``LorentzError`` variant of the record's ``refusal``), ``failed`` (an
engine failure, ``reason`` ``EngineFailure``; ``TimedOut`` for a record ``timed_out`` of the binary's own per-graph
wall limit; or no record at all, ``NoRecord``: the binary died on the graph, or the watchdog stopped it there) or
``rejected`` (the adapter could not use the record: ``reason`` = the name of the
translator's or the record check's error, e.g. ``RecordError``, ``NonLocalPower``, ``NonLocalKey``, or
``WorkerDied`` / ``WorkerTimeout`` from the watchdog of the worker processes). A graph is served only when every one
of its component diagrams is ``ok``; otherwise :meth:`GammaLoopBackend.prepare_many` raises :class:`IncompleteClass`
naming every graph asked for that is not served, with the status and reason of its diagrams: a graph that is not
served is never zero and never silently dropped, and its class is incomplete (:meth:`GammaLoopBackend.incomplete`).
A graph of the package's enumeration of which the generator produced NO diagram (a group factor zero, e.g. the W
bubble of ``W H Hdag``) is not assumed zero either: the package's own one-loop evaluator evaluates that graph; every
key exactly zero, it is served as zero and recorded (``statistics["zeros_by_evaluator"]``); a non-zero value refuses
the class with both facts (``NoDiagramNotZero``); a graph the package cannot evaluate (two loops) is refused
(``NoDiagram``). There is no switch to turn this check off.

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
3. The forest: every diagram is a graph set of its own (:data:`SET_SIZE`) with its own directory
   ``<workdir>/sets/<label>`` (``label`` from its id only: the DOT, the records file and its journal), so that a rerun
   in the same work directory reads every set that a run finished, whatever the number of processes. The sets are spread
   over at most ``processes`` chunks, each one ``gammaloop`` process (:func:`run_gammaloop`, the one place where the
   binary is called) with the settings :data:`SETTINGS`, under a watchdog: a process is stopped when none of the
   journals of its sets has changed for ``graph_timeout`` seconds (not the binary's own wall limit for each graph,
   :data:`WALL_LIMIT`). The binary ends at the first graph without a value and never continues a run of the direct
   method; it is started again for the sets it has not begun. A set that it began and did not finish (it died there, or
   the watchdog stopped it) is not begun again in this run, and a record that it may hold does not count: its graph is
   ``failed`` (``NoRecord``); a rerun makes such a set afresh, its DOT file first. One place decides whether a set is
   finished and whether its files are the ones that the run wrote, :func:`read_set`; files that are not are refused
   (``SetRefused``) and left as they are. One run works in ``sets`` at a time: a second one, or one that finds a
   ``gammaloop`` process that a dead run has left behind, is refused before it changes a set (:func:`_folder_lock`);
   it does not wait. Every record is checked (:func:`record_problem`: schema, binary, run fields, ``loops``, key form,
   the certificate of its constant, the engine's checks).
4. Translation (watched worker processes): every key of every ``ok`` record, once per diagram; the
   coefficients of the diagrams of one component tuple and one multiplet-level key are added.

Values are cached by the package's :class:`~hepkit_renorm.class_results.ResultCache` only (no third cache): the
back-end's :attr:`~GammaLoopBackend.cache_id` holds the binary's ``GAMMALOOP_ID``, the sha256 of the written model, of
the settings and :data:`TRANSLATOR_VERSION`, so a value computed by one binary or with other settings is never taken
for another.
"""

from __future__ import annotations

import concurrent.futures
import contextlib
import fcntl
import hashlib
import json
import multiprocessing
import os
import re
import signal
import subprocess
import time
from collections import Counter, defaultdict
from collections.abc import Callable, Iterator, Mapping, Sequence
from dataclasses import dataclass
from multiprocessing.connection import wait as _wait
from pathlib import Path

import numpy as np
from symbolica import AtomType, Expression

from .backend import (
    ONE_LOOP,
    BookkeepingError,
    Capabilities,
    LoopBackend,
    LoopRequest,
    PreparedGraph,
    as_declared,
)
from .diagrams import VertexFamily, enumerate_graphs, graph_propagators, line_keys, store_families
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
from .output import WriterOptions, WrittenModel, _native_factor, tree_model
from .spec import Model
from .store import EVANESCENT_TAG, OrderStore

__all__ = [
    "CHECK_FLAGS",
    "EXCLUSIONS",
    "FACTORY_CAPABILITIES",
    "GAMMALOOP_DIMENSION",
    "KEY_FORM",
    "GRAPH_TIMEOUT",
    "LOOP_FACTOR",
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
    "GraphSet",
    "IncompleteClass",
    "canonical_dot",
    "direct_keys",
    "LOOP_MOMENTUM_RULE_OPTION",
    "binary_exclusions",
    "fixed_defects",
    "gammaloop_capabilities",
    "read_set",
    "record_problem",
    "run_gammaloop",
    "watched_map",
]

GAMMALOOP_DIMENSION = "dim"
"""The name of GammaLoop's own symbol of the full dimension (``gammalooprs::dim``) in its records: the forest writes
the full slots ``mink(d)`` of the generator's numerators with it."""

RECORD_SCHEMA = "gammaloop.renormalize.record/1"
"""The record schema the translator reads (gl_cli contract, section 3)."""

CAPABILITIES_SCHEMA = "gammaloop.renormalize.capabilities/2"
"""The capabilities schema this back-end reads: ``key_form`` an object per Lorentz scheme, ``fixed_defects``, the option
``loop-momentum-rule``; records then carry the run fields ``loop_momentum_rule`` and ``max_split_gammas``. Any other
schema is refused by name."""

GRAPH_FILE = "graph_file_sha256"
"""The member of a ``started`` line of the journal with the digest of the graph file that the program has read; the
capabilities of a program that writes it have a member of this name with the value ``true``."""

INSERTION_MODEL_FORMS = frozenset({"coupling"})
"""The insertion-model forms the translator reads (``insertion_model_forms``, ``S/driver_orders/FOR_ADAPTERS.md`` item
11): ``"coupling"``, every coupling an expression in the model's parameters (``WriterOptions(coefficient_parameters=
False)``). The internal-parameter form (``"coefficient_parameters"``) is refused by name
(:class:`InsertionModelFormError`): its couplings refer to internal parameters (``C1__N_Nbar_b1__em1``) whose values
the translator's coupling map does not resolve."""

TRANSLATOR_VERSION = "7"
"""Changes whenever the translation of a record changes (part of :attr:`GammaLoopBackend.cache_id`). 2: canonical
relabelling of dummies, locality on values, the record's own loop count. 3: graphs of order ``l >= 2`` (the loop
factor of the inserted couplings), the record's ``key_form``. 4: the insertion model handed by the caller, the
enumeration's keys checked against the generated ones. 5: records of the direct method (:data:`KEY_FORM`). 6: only
records of a finished run (:func:`read_set`). 7: the loop normalisation of a run and the highest pole of a record are
checked (:data:`RUN_FIELDS`, :func:`direct_keys`). A value that the cache holds from an earlier version is not used."""

LOOP_FACTOR = 16
"""``16 pi^2`` is ``LOOP_FACTOR * pi^2``: the loop factor ``(16 pi^2)^-l`` an inserted coupling of loop order ``l``
carries (gl_cli contract 13, section 3.1; :func:`inserted_order_factor`)."""

KEY_FORM = "bmhv_direct/1"
"""The key form of the records this back-end reads (field ``key_form``; the module docstring says what its keys are).
A binary that writes the direct method in another form, and a record of another form, are refused by name."""

CONSTANT_CERTIFICATES = {0: ("not_requested",), 1: ("complete", "zero_convergent_root")}
"""What a record may say of its constant (field ``constant``), by the ghost number of its graph. ``complete``: a missing
``k = 0`` means zero. ``zero_convergent_root``: the graph converges and has no counterterm. ``not_requested``: poles
only, as it has to be at ghost number zero. Anything else, ``incomplete`` first of all, refuses the graph."""

WALL_LIMIT: dict[int, float | None] = {1: None, 2: 3600.0}
"""The binary's ``--wall-limit`` per graph (seconds) by the loop count of the graphs of a run (contract 13): a graph
over it is recorded ``timed_out`` and refused (never a zero). One-loop graphs have none (the watchdog
:data:`GRAPH_TIMEOUT` stays); two-loop ghost-number-1 graphs of the Standard Model have never finished under BMHV
(FACTS 2026-12-01 17:46 UTC) and are stopped here. Three loops and more: :data:`GRAPH_TIMEOUT`. This is the DEFAULT
of every class; a class that needs longer is given its own limit (``GammaLoopBackend(wall_limits={class: s})``, or
``RunOptions.gammaloop_wall_limits`` through the driver's factory): the photon class ``(X, gh_X)`` of chiral QED needs
2,268 to 3,744 s per graph on a binary without the speed branch (review of gl_adapter, M2)."""

EXCLUSIONS = ("E5",)
"""Graphs this back-end refuses by name before any forest call (outcome ``refused``, reason ``Excluded<name>``),
because the engine of the binary is known not to serve them (FACTS 2026-12-01 16:57 UTC):

* ``E5``: a graph of two or more loops with a vertex of three vector bosons (a three-gluon, three-W vertex) under
  BMHV: the forest refuses the two-loop gluon self-energy with a gluon bubble ("tensor summands do not have
  compatible tensor interfaces", ``uv/lorentz.rs``), expected for every non-abelian gauge class at two loops; fixed
  by the package ``engine_gluon``, not in the binary of contract 13.

The exclusions of a binary are :func:`binary_exclusions`: tied to the BINARY, never to the graph kind alone, so that a
binary with the fix serves the graphs (review of gl_adapter, item 8). ``exclusions=()`` lifts them by hand."""

LOOP_MOMENTUM_RULE_OPTION = "loop-momentum-rule"
"""The name under which a binary's capabilities (``options``) list the BMHV loop-momentum rule
(``BmhvSchemeSettings::loop_momentum_rule``) and the option of ``renormalize`` that sets it, ``--loop-momentum-rule
on|off``. The back-end sends it only when the binary lists it (:class:`GammaLoopBackend`, ``loop_momentum_rule``)."""

DEFECT_BINARIES: Mapping[str, tuple[str, ...]] = {
    "E5": (
        "gl-6bbaec7d40cf-",
        "gl-fe9e3e88734f-",
        "gl-7b9cb9913098-",
        "gl-7ca893aeab71-",
        "gl-f4933b25fa91-",
        "gl-a38dfee0ca93-",
        "gl-505b32cfe801-",
        "gl-04e0b5ac5e72-",
        "gl-fdc533a5247f-",
        "gl-77dbdd751d46-",
        "gl-881bb145038a-",
    ),
}
"""The ``GAMMALOOP_ID`` prefixes (``gl-<head 12 hex>-``) of the binaries known to carry a defect: E5, every binary of gl_cli
up to contract 13 (``S/gl_cli/GLB_READY`` and its predecessors; all built from heads without the branch
``engine-gluon``). A binary whose capabilities list the defect under ``"fixed_defects"`` is never excluded, whatever its
id (a field gl_cli is asked to add); a binary not in this list is not pre-excluded either: there the engine itself
refuses or fails such a graph, recorded per graph, never a zero."""

EXCLUSIONS_TEXT = {
    "E5": "a vertex of three vector bosons under BMHV at two loops or more (engine defect E5, FACTS 2026-12-01 "
    "16:57 UTC; package engine_gluon): refused before the forest, never a zero",
}

MAX_SPLIT_GAMMAS = 1000
"""The limit of full gamma matrices per term that the BMHV algebra of GammaLoop splits into barred and hatted parts.
Its default, 12, refuses the one-loop quark triangles of ``G G G`` (18 full gammas, measured) with the engine's
``SplitLimit``; the engine's own chiral-QED tests use 1000."""

SETTINGS = f"""\
[global.generation.uv]
generate_integrated = true
[global.generation.uv.lorentz_scheme]
scheme = "bmhv_direct"
direct_option = "A"
[global.generation.uv.lorentz_scheme.bmhv]
max_split_gammas = {MAX_SPLIT_GAMMAS}
[global.generation.uv.vakint]
evaluation_methods = ["rustred"]
n_cores = 1
[global.generation.uv.renormalization_prescription]
log_divergent = "PolePart"
massive_power_divergent = "PolePart"
massless_power_divergent = "PolePart"
"""
"""GammaLoop's settings, merged by ``set global file``: the BMHV scheme by the direct method, option ``A`` (the complete
product at the root of a graph of ghost number one), with the symbols of the model's regularization block and the split
limit :data:`MAX_SPLIT_GAMMAS`, the pole part for every divergence class, RustRed for the vacuum integrals with one
Vakint worker (parallelism comes from several processes, :func:`run_gammaloop`)."""

RUN_FIELDS: Mapping[str, object] = {
    "lorentz_scheme": "bmhv_direct",
    "direct_option": "A",
    "couplings": "input_parameters",
    "external_space": None,
    "record_level": "elements",
    "depth_margin": 0,
    "max_split_gammas": MAX_SPLIT_GAMMAS,
    "barred_line_indices": None,
    "loop_normalisation": {"normalization": "MSbar", "additional_normalization": "-1", "loop_ratio": "-1"},
}
"""The run fields of a record for the command this back-end runs with :data:`SETTINGS`: a record with another value is
not used. ``couplings``: the direct method writes them in the model's input parameters. ``external_space``: named only
when a run drops the hatted parts of the external legs, which the poles of this back-end keep. ``barred_line_indices``:
named only when a run sets this option of the scheme. ``loop_normalisation``: the factor of each loop, which the
translation takes for granted. A back-end adds ``loop_momentum_rule`` (:data:`LOOP_MOMENTUM_RULE_OPTION`)."""

CHECK_FLAGS = ("auxiliary_mass", "logarithm", "master_constant", "float")
"""The engine's flags of a graph's pole keys (record field ``checks``, contract v10). ``master_constant`` and ``float``
reject the record (a master integral left symbolic or numerical is not an exact datum); ``auxiliary_mass`` and
``logarithm`` are judged on raw keys, so the translator decides on canonical values (module docstring of
:mod:`hepkit_renorm.extraction`). At ghost number one the engine raises the same flags for the forest elements too, and
``coloured_elements_clean`` false (:func:`record_problem`) refuses such a graph before the translator sees it."""

GRAPH_TIMEOUT = 7200.0
"""Seconds without a change in any of the journals of one process (no graph started or done) after which the watchdog
stops it (step 3 of the module docstring). One-loop graphs of the one-family model take at most about 260 s on a loaded
host (measured)."""

WORKER_TIMEOUT = 3600.0
"""Seconds one generation job (a component tuple) or one translation job (a record) may take in a worker process
before the watchdog stops the worker (:func:`watched_map`)."""

SET_SIZE = 1
"""The number of diagrams of one graph set (step 3). The binary ends at the first graph without a value and never
continues a run of the direct method, so the graphs behind it in the same set would stay without a record."""

ORDER_REFUSED = (
    "the GammaLoop back-end serves order 1 only: from two loops on the sum of a class takes more than the records of "
    "its graphs (constants that a record leaves open, and the contraction of the graphs with a counterterm vertex), "
    "and this package has neither. Run order 1; a higher order needs a loop back-end of your own "
    "(driver.add_loop_backend)"
)
"""Why an order above 1 is refused (module docstring)."""

SAME_SOURCE = "build GammaLoop from the source tree that holds this package"
"""What helps when a binary is too old or too new for this back-end."""

NOT_ASKED = (
    "of a graph of ghost number zero: its record says 'not_requested', since only its poles were asked for, and a "
    "missing entry is not a zero"
)
"""Why the data of a class of ghost number zero have no finite part
(:attr:`~hepkit_renorm.laurent.Laurent.finite_missing`)."""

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


class InsertionModelFormError(GammaLoopError):
    """A handed insertion model in a form the translator does not read (:data:`INSERTION_MODEL_FORMS`): ``form`` the form
    it got, ``reads`` the forms it reads."""

    def __init__(self, form: str, reads: frozenset[str], order: int) -> None:
        self.form, self.reads = form, reads
        super().__init__(
            f"order {order}: the insertion model handed is in the {form!r} form; the GammaLoop back-end reads "
            f"{sorted(reads)} only (insertion_model_forms; hand it in that form)"
        )


def insertion_model_form(handed, written: WrittenModel) -> str:
    """The form of a handed insertion model: the driver's own label when it gives one (``handed.form``), else
    ``"coefficient_parameters"`` when the model was written in the internal-parameter form (the writer's options, or
    the ``lagrangian`` block of its extension in a file read back), else ``"coupling"``."""
    form = getattr(handed, "form", None)
    if isinstance(form, str):
        return form
    if getattr(getattr(written, "options", None), "coefficient_parameters", False):
        return "coefficient_parameters"
    ext = written.data.get("extensions", {}).get("hepkit_renorm") or written.data.get("hepkit_renorm") or {}
    return "coefficient_parameters" if isinstance(ext, Mapping) and "lagrangian" in ext else "coupling"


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
def run_card(commands: Sequence[str]) -> str:
    """The run card (TOML) of ``commands``: ``commands = [...]``, each a command of ``gammaloop run`` as a basic
    string (JSON's escapes of a string are TOML's)."""
    return "commands = [\n" + "".join(f"  {json.dumps(c, ensure_ascii=False)},\n" for c in commands) + "]\n"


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
    pass_fds: Sequence[int] = (),
) -> int:
    """Run ``commands`` (each a command of ``gammaloop run``) in one process of ``binary`` with the private state
    directory ``state`` (deleted first by ``--clean-state``), output and errors appended to ``log``; the exit status.
    The one place where the package calls the binary. The commands go to the binary through a run card (TOML,
    ``commands = [...]``, its boot-commands file) written next to ``log``, never on the command line: a chunk of
    many graphs makes a command list longer than the kernel's limit for one argument (E2BIG). The subprocess runs with one Rayon thread
    (``RAYON_NUM_THREADS=1``; parallelism comes from several processes) in its own process group. Watchdog: with
    ``stall``, the process group is killed when none of ``journals`` (the journals of its records files) has changed
    for ``stall`` seconds; with ``timeout``, when the call has run for ``timeout`` seconds; the status is then
    ``_STALLED`` and the log says so. ``pass_fds``: open files that the process holds too (:func:`_folder_lock`)."""
    env = dict(os.environ, RAYON_NUM_THREADS="1")
    card = Path(log).with_name(Path(log).name + ".commands.toml")
    card.write_text(run_card([*commands, "quit"]))
    paths = [Path(j) for j in journals]

    def mark() -> tuple:
        return tuple((p.stat().st_size, p.stat().st_mtime_ns) if p.exists() else None for p in paths)

    with open(log, "ab") as out:
        out.write(f"$ {binary} --clean-state -s {state} -n {card}  ({len(commands)} commands)\n".encode())
        out.flush()
        proc = subprocess.Popen(
            [str(binary), "--clean-state", "-s", str(state), "-n", str(card)],
            stdout=out,
            stderr=subprocess.STDOUT,
            stdin=subprocess.DEVNULL,
            env=env,
            start_new_session=True,
            pass_fds=pass_fds,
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
        raise GammaLoopError(
            f"{binary}: capabilities of schema {caps.get('schema')!r}; this back-end reads {CAPABILITIES_SCHEMA}"
            f"; {SAME_SOURCE}"
        )
    if not isinstance(caps.get("key_form"), Mapping):
        raise GammaLoopError(
            f"{binary}: capabilities/2 with key_form {caps.get('key_form')!r}: expected an object per scheme; "
            f"{SAME_SOURCE}"
        )
    scheme = RUN_FIELDS["lorentz_scheme"]
    if scheme not in caps.get("lorentz_schemes", ()):
        raise GammaLoopError(
            f"{binary} does not offer the Lorentz scheme {scheme}: {caps.get('lorentz_schemes')}; {SAME_SOURCE}"
        )
    if caps["key_form"].get(scheme) != KEY_FORM:
        raise GammaLoopError(
            f"{binary} writes the records of {scheme} in the key form {caps['key_form'].get(scheme)!r}; this back-end "
            f"reads {KEY_FORM}; {SAME_SOURCE}"
        )
    if caps.get(GRAPH_FILE) is not True:
        raise GammaLoopError(f"{binary} does not say in its journal which graph files it has read; {SAME_SOURCE}")
    if caps.get("record_schema") != RECORD_SCHEMA:
        raise GammaLoopError(
            f"{binary} writes records of schema {caps.get('record_schema')!r}, expected {RECORD_SCHEMA}; {SAME_SOURCE}"
        )
    return caps


@dataclass(frozen=True)
class GraphSet:
    """What a graph set holds, as :func:`read_set` judges it. ``state`` is one of

    * ``"finished"``: the run ended with a value for every graph, and ``records`` holds them all;
    * ``"stopped"``: the run ended at a graph without a value and is void; ``records`` holds the record of that graph
      only, which says why;
    * ``"unfinished"``: no run came to such an end; a rerun makes the set afresh;
    * ``"refused"``: the files fail the checks of :func:`read_set`, or the folder fails those of :func:`_left_over`.
      Everything in it is left as it is. (If the folder of another set is reached through a link in this one, that set
      still runs in its own folder.)

    ``why`` is the reason of the last two."""

    state: str
    records: Mapping[str, dict]
    why: str = ""


def _json_lines(data: bytes) -> tuple[list[dict | None], bool]:
    """The lines of ``data`` as JSON objects (``None`` for a line that is none) and whether the last one is whole; a
    last line that a crash cut is left out."""
    *lines, rest = data.split(b"\n")
    out: list[dict | None] = []
    for line in lines:
        try:
            value = json.loads(line)
        except ValueError:
            value = None
        out.append(value if isinstance(value, dict) else None)
    return out, not rest


def _other_file(file: Path, generated: str, read: Sequence[object]) -> str:
    """Why the record of a graph is not one of the text ``generated``: ``file`` is its DOT file, and ``read`` holds the
    digests of the files that the program says it has read for it, one for each start. Empty if it is."""
    try:
        data = file.read_bytes()
        same = canonical_dot(data.decode()) == canonical_dot(generated)
    except OSError as error:
        return f"{file} cannot be read: {error}"
    except (ValueError, TypeError):  # no text, or a list in it that is none or cannot be sorted
        same = False
    if not same:
        return f"{file} was changed: it is not the graph that was generated"
    if not any(isinstance(said, str) for said in read):
        return f"the journal has no digest of the file that the program has read for this graph: {file}"
    digest = hashlib.sha256(data).hexdigest()
    if any(said != digest for said in read):
        return (
            f"the program has read another file, or one without a digest, for this graph: {file} has the sha256"
            f" {digest}, the journal {read}"
        )
    return ""


def read_set(path: Path | str, dots: Mapping[str, str]) -> GraphSet:
    """What the records file ``path`` of the graphs ``dots`` (their ids, with the generated DOT texts) holds: the one
    place that decides whether a record may be used, for a set that an earlier run left and for one just made.

    A run of the direct method writes its records, and as its last line in the journal ``<path>.journal`` how it ended:
    ``finished`` with the length and the SHA-256 of the records file, or ``stopped`` with ``void``. Only that line makes
    a record count: a process that dies between a record and this line leaves a record that nobody has confirmed. So the
    journal has to begin with this method and this number of graphs and to end with that line; the length and the digest
    have to be those of the bytes that are parsed here; and there has to be one record for each graph, no other and none
    twice. (The engine asks for that line and the digest too, before it reads the records of a finished run:
    ``direct_completion.rs`` of ``feynkit-renorm``.)

    A record counts only for the text that was generated for its graph. So the file in the folder ``dots`` beside
    ``path`` has to be that text, up to the order that :func:`canonical_dot` settles, and the ``started`` lines of the
    journal have to hold the digest of this file: they say which bytes the program has read.

    A journal without such a line is the one of a run that was interrupted, and its last line may be cut. A run that an
    error ends outside of a graph (``error``, ``panic``) names no graph, and its set is unfinished too; the text of the
    error, if the journal has it, is handed on. Every other stop has to name its graph, and every whole line has to be a
    JSON object; otherwise the set is refused."""
    path, wanted = Path(path), set(dots)
    data = path.read_bytes() if path.exists() else b""
    journal = Path(f"{path}.journal")

    def refused(why: str) -> GraphSet:
        return GraphSet("refused", {}, why)

    if not journal.exists():
        if data:
            return refused("a records file without its journal")
        return GraphSet("unfinished", {}, "no run has begun it")
    events, whole = _json_lines(journal.read_bytes())
    if None in events:
        return refused("the journal has a line that is no JSON object")
    ends = [n for n, e in enumerate(events) if e.get("event") in ("finished", "stopped")]
    if not ends:
        return GraphSet("unfinished", {}, "the command did not finish (no 'finished' line)")
    if ends != [len(events) - 1] or not whole:
        return refused("the journal has a line behind the one that ends the run")
    first, last = events[0], events[-1]
    if (first.get("event"), first.get("lorentz_scheme")) != ("begin", RUN_FIELDS["lorentz_scheme"]):
        return refused(f"the journal does not begin with a run of the method {RUN_FIELDS['lorentz_scheme']}")
    if first.get("graphs") != len(wanted):
        return refused(f"the run was one of {first.get('graphs')!r} graphs, not of {len(wanted)}")
    stopped = last["event"] == "stopped"
    if stopped != (last.get("void") is True):
        return refused(f"the journal ends with {last['event']!r} and void {last.get('void')!r}")
    if stopped and last.get("reason") in ("error", "panic") and last.get("id") is None:
        said = f": {last['error']}" if last.get("error") else ""
        return GraphSet("unfinished", {}, f"the run ended void ({last['reason']!r}) and at no graph{said}")
    if stopped and not isinstance(last.get("id"), str):
        return refused(f"the run ended at {last.get('id')!r}, which is no name of a graph")
    bound = (last.get("records_sha256"), last.get("records_bytes"))
    timed_out = stopped and last.get("reason") == "wall limit"  # the watchdog's line binds nothing, and gives no value
    if not timed_out and bound != (hashlib.sha256(data).hexdigest(), len(data)):
        return refused(
            f"the records file holds {len(data)} bytes of sha256 {hashlib.sha256(data).hexdigest()}, the journal says "
            f"{bound[1]!r} bytes of sha256 {bound[0]!r}"
        )
    lines, whole = _json_lines(data)
    if not whole or None in lines:
        return refused("the records file has a line that is no JSON object")
    names = [record.get("id") for record in lines]
    records = {name: record for name, record in zip(names, lines) if isinstance(name, str)}
    if len(records) != len(names) or not set(records) <= wanted:
        return refused(f"the records are those of {names}: a graph twice, or one that is not of this set")

    def changed() -> str:
        read = defaultdict(list)
        for event in events:
            if event.get("event") == "started" and isinstance(event.get("id"), str):
                read[event["id"]].append(event.get(GRAPH_FILE))
        found = (_other_file(path.parent / "dots" / f"{name}.dot", dots[name], read[name]) for name in records)
        return next(filter(None, found), "")

    if stopped:
        end, status = records.get(last["id"]), "timed_out" if timed_out else last.get("status")
        if end is None or status == "ok" or end.get("status") != status:
            return refused(f"the run ended at {last['id']!r} with {status!r}, and the records file does not say so")
        records = {last["id"]: end}
        if why := changed():
            return refused(why)
        return GraphSet("stopped", records)
    counts = tuple(last.get(name) for name in ("ok", "failed", "refused", "skipped"))
    if counts != (len(wanted), 0, 0, 0) or set(records) != wanted:
        return refused(f"(ok, failed, refused, skipped) = {counts} and {len(records)} records for {len(wanted)} graphs")
    if any(record.get("status") != "ok" for record in records.values()):
        return refused("a finished run with a record that is not ok")
    if why := changed():
        return refused(why)
    return GraphSet("finished", records)


@contextlib.contextmanager
def _folder_lock(sets: Path, note: Callable[[str], None]) -> Iterator[tuple[int, ...]]:
    """The folder ``sets`` for one run alone, by a lock on the file ``lock`` in it: another process, or another
    back-end of this one, that works in the folder is a :class:`GammaLoopError`. What the ``with`` statement gives is
    the open file, for the processes that the run starts (:func:`run_gammaloop`, ``pass_fds``): the lock is held until
    the last of them has ended, also when this process has died before. The file itself says nothing and stays. Where it
    cannot be made or locked (a folder that is only read, a file system without locks), ``note`` gets the reason, the
    run goes on and nothing is given."""
    held: tuple[int, ...] = ()
    with contextlib.ExitStack() as stack:
        try:
            sets.mkdir(parents=True, exist_ok=True)
            fd = os.open(sets / "lock", os.O_RDWR | os.O_CREAT | os.O_CLOEXEC, 0o666)
            stack.callback(os.close, fd)
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
            held = (fd,)
        except BlockingIOError:
            raise GammaLoopError(
                f"{sets}: another run works in this folder, or a program gammaloop that one has left behind. Wait for "
                "its end, or take another work folder. No set was changed"
            ) from None
        except OSError as error:
            note(f"gammaloop: {sets} is not locked against a second run: {error}")
        yield held


def _left_over(folder: Path) -> tuple[str, list[Path]]:
    """What an earlier run left in the ``dots`` of a set that has to run in ``folder``: ``(why it cannot, entries)``.
    The entries are those that `import graphs` would read: a name with the ending ``.dot``, which the name ``.dot``
    alone has not. The set cannot run (the first text is not empty) if the folder or its ``dots`` is a link or no
    folder, if ``dots`` cannot be listed, or if one of the entries is a folder."""
    dots = folder / "dots"
    for path in (folder, dots):
        if path.is_symlink() or (path.exists() and not path.is_dir()):
            return f"{path} is a link or no folder", []
    try:
        # not `Path.suffix`: from Python 3.14 on a name such as `..dot` has none, and the program reads this file
        entries = [path for path in dots.iterdir() if path.name.endswith(".dot") and path.name != ".dot"]
    except FileNotFoundError:
        return "", []
    except OSError as error:
        return f"{dots} cannot be listed: {error}", []
    for path in entries:
        if path.is_dir() and not path.is_symlink():
            return f"{path} is a folder", []
    return "", entries


def record_problem(
    record: Mapping, gammaloop_id: str, loops: int, ghosts: int, run_fields: Mapping[str, object] = RUN_FIELDS
) -> str | None:
    """Why ``record`` cannot be used for a graph of ``loops`` loops and ghost number ``ghosts`` generated by this
    back-end (``None`` if it can): its schema, binary, status, run fields (:data:`RUN_FIELDS`), and for an ``ok`` record
    its ``loops`` (:func:`~hepkit_renorm.extraction.record_loops`), key form (:data:`KEY_FORM`), ``keys`` and ``checks``
    (:data:`CHECK_FLAGS`), the certificate of its constant (:data:`CONSTANT_CERTIFICATES`), that it holds back no
    group of constants and that the engine's checks of the forest elements with the source vertex passed
    (``coloured_elements_clean``: poles and constant of each; true too for a graph of ghost number zero, which has no
    such element); a ``refused`` record must name its refusal."""
    if record.get("schema") != RECORD_SCHEMA:
        return f"record of schema {record.get('schema')!r}, expected {RECORD_SCHEMA}"
    if record.get("gammaloop_id") != gammaloop_id:
        return f"record of binary {record.get('gammaloop_id')!r}, not {gammaloop_id!r}"
    status = record.get("status")
    if status not in ("ok", "refused", "failed", "timed_out"):
        return f"record with status {status!r}"
    for name, want in run_fields.items():
        got = record.get(name)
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
        return f"engine checks {checks!r}: expected the booleans {', '.join(CHECK_FLAGS)}"
    if record.get("key_form") != KEY_FORM:
        return f"key form {record.get('key_form')!r}: this back-end reads {KEY_FORM}"
    certificates = CONSTANT_CERTIFICATES.get(ghosts, ())
    if record.get("constant") not in certificates:
        return (
            f"constant {record.get('constant')!r} of a graph of ghost number {ghosts}: expected "
            f"{' or '.join(certificates) or 'ghost number 0 or 1'}"
        )
    groups, retained = record.get("constant_flagged_groups"), record.get("retained_constant_groups")
    if groups != "no_flagged_group" or retained != []:
        held = len(retained) if isinstance(retained, list) else retained
        return (
            f"constant_flagged_groups {groups!r}, {held!r} retained group(s): the constant holds terms with a "
            "non-local factor, which have to cancel; the binary names them and does not settle it, so the constant is "
            "not used"
        )
    clean = record.get("coloured_elements_clean")
    if clean is not True:
        return (
            f"coloured_elements_clean {clean!r}: the engine checks the counterterm of every forest element that holds "
            "the source vertex; without true the record does not say that all of them passed"
        )
    flagged = [f for f in ("master_constant", "float") if checks[f]]
    if flagged:
        return f"the engine flags the pole keys with {', '.join(flagged)}: not an exact local datum"
    return None


def direct_keys(record: Mapping) -> dict[tuple[int, int], str]:
    """The keys of a one-loop record of the direct method under the package's names (module docstring): the pole
    ``eps^-k`` as ``(0, k)``, the constant ``k = 0`` as ``(1, 1)``. Raises
    :class:`~hepkit_renorm.extraction.RecordError` for a key with a power of a tag, a positive power of ``eps``, a pole
    of a higher power than the record has ``loops``, a power that is not a whole number, a key named twice, a constant
    that the record does not certify as ``complete``, and any key under the certificate ``zero_convergent_root``, which
    says that poles and constant are zero."""
    out: dict[tuple[int, int], str] = {}
    for x in record["keys"]:
        r, k = x.get("r"), x.get("k")
        name = (1, 1) if k == 0 else (0, k)
        if (
            (type(r), type(k)) != (int, int)
            or r != 0
            or not 0 <= k <= record["loops"]
            or name in out
            or record["constant"] == "zero_convergent_root"
            or (k == 0 and record["constant"] != "complete")
        ):
            raise RecordError(
                f"record {record.get('id')!r}: key r = {r!r}, k = {k!r} (constant {record['constant']!r}) is not one "
                f"of a record of the form {KEY_FORM}"
            )
        out[name] = x["value"]
    return out


def _outcome(gid: str, held: GraphSet, problem: str | None, where: str) -> DiagramOutcome:
    """The outcome of the graph ``gid`` of a set. The folder ``where`` and what to do come first in the text, what the
    program says last: it may be long, and :meth:`DiagramOutcome.describe` cuts the text."""
    record = held.records.get(gid)
    if held.state == "refused":
        how = "the files are left as they are; the graph is calculated again when the folder is gone"
        return DiagramOutcome(gid, "rejected", "SetRefused", f"{where}: {how}. The reason: {held.why}")
    if record is None:
        why = held.why or "the run ended at another graph"
        return DiagramOutcome(gid, "failed", "NoRecord", f"{where}: no record of a finished run: {why}")
    if problem is not None:
        return DiagramOutcome(gid, "rejected", "RecordError", problem)
    status = record["status"]
    if status == "refused":
        return DiagramOutcome(gid, "refused", str(record["refusal"]), str(record.get("error", "")))
    if status in ("failed", "timed_out"):  # timed_out: the binary's own wall limit for each graph
        how = "a rerun keeps this outcome until the folder is removed"
        why = f"{where}: {how}. The record says: {record.get('error', 'nothing')}"
        return DiagramOutcome(gid, "failed", "EngineFailure" if status == "failed" else "TimedOut", why)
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
    loops: int = 1
    excluded: str = ""


_STATE: dict[str, object] = {}
_NAME = re.compile(r'feynkit_name="[^"]*"')
_INTERFACE = re.compile(r'num_interface="((?:[^"\\]|\\.)*)"')


def canonical_dot(text: str) -> str:
    """A DOT of ``FeynmanDiagram.to_dot()`` with every ``num_interface`` list sorted, for the graph id and for the
    comparison of a graph file with the generated text (:func:`_other_file`): the generator writes these lists in an
    order that changes from run to run (measured), and the graph id is a digest of the DOT. The DOT handed to
    GammaLoop keeps FeynKit's own order, which its reader needs (measured: a sorted list makes ``import graphs`` refuse
    the diagram, "diagram-wide numerator differs from the product of the vertex and edge numerator fragments")."""

    def sort(match: re.Match) -> str:
        entries = json.loads(match.group(1).replace('\\"', '"'))
        return 'num_interface="' + json.dumps(sorted(entries), separators=(",", ":")).replace('"', '\\"') + '"'

    return _INTERFACE.sub(sort, text)


_ZERO = Expression.num(0)


def inserted_order_factor(order: int, loops: int) -> Expression:
    """``(16 pi^2)^(order - loops)``: the factor that takes a record of a graph with ``loops`` loops and inserted
    vertices of total loop order ``order - loops`` (couplings ``i (16 pi^2)^-l v``, the writer's form) to the
    package's data of the graph in the units of its own loop count (gl_cli contract 13, section 3.1, item 3:
    ``[G]^(n) = (16 pi^2)^l keys / N_L``; the package's ``c`` in its own units is ``i^(1-L)`` times the report's
    normalisation for every order, :mod:`toy_two_loop` "Conventions"). The coupling and this factor travel together:
    a coupling without its loop factor leaves ``pi`` and is refused (:meth:`GammaLoopBackend.translate`)."""
    if order < loops:
        raise ValueError(f"a graph of {loops} loops has no data at order {order}")
    return (LOOP_FACTOR * Expression.PI**2) ** (order - loops)


def tag_powers(expr: Expression) -> dict[int, Expression]:
    """``{n: x_n}`` with ``expr = sum_n eta^n x_n`` (``eta`` the package's tag, :data:`~hepkit_renorm.store.
    EVANESCENT_TAG`), ``x_n`` free of it. A coupling of a bookkeeping-B* remainder with a power of the tag (a key
    ``(n, 0)`` of the store) would stand in a record as a symbol, so its ``eta^n`` comes back only when the coupling is
    substituted: the translator moves such a term from the record's key ``(r, k)`` to ``(r + n, k)``. At order 1 no
    coupling has one. A power of the tag other than a non-negative integer is
    refused (:class:`~hepkit_renorm.extraction.TranslationError`)."""
    out: dict[int, Expression] = {}
    expr = expr.expand()
    if not expr.contains(EVANESCENT_TAG):
        return {0: expr} if expr != _ZERO else {}
    for term in list(expr) if expr.get_type() == AtomType.Add else [expr]:
        n, rest = 0, Expression.num(1)
        for fa in list(term) if term.get_type() == AtomType.Mul else [term]:
            if fa == EVANESCENT_TAG:
                n += 1
            elif fa.get_type() == AtomType.Pow and list(fa)[0] == EVANESCENT_TAG:
                ex = list(fa)[1]
                text = ex.to_canonical_string() if ex.get_type() == AtomType.Num else ""
                if not text.isdigit():
                    raise TranslationError(f"the tag to the power {ex} in a coefficient")
                n += int(text)
            elif fa.contains(EVANESCENT_TAG):
                raise TranslationError(f"the tag inside {fa} in a coefficient")
            else:
                rest = rest * fa
        out[n] = out.get(n, Expression.num(0)) + rest
    return {n: v.expand() for n, v in out.items() if v.expand() != _ZERO}


FIXED_BINARIES: Mapping[str, tuple[str, ...]] = {
    "E5": ("gl-394dd0e1b89c-",),
}
"""The ``GAMMALOOP_ID`` prefixes of binaries known to carry the fix of a defect but unable to declare it (contract 13,
no ``"fixed_defects"``). A binary of gl_cli contract 14 declares its fixes itself (``fixed_defects``; the first one,
``gl-0b4621489851``, declares E1-E5 and needs no entry here). KEPT for one binary: E5 for the CLI binary of ``engine``
``394dd0e1b`` (the speed branch, E2 and the gluon fix ``engine-gluon``; contract 13; ENGINE_HEADS 2026-12-02 03:49 UTC),
whose photon and gluon results of 2026-12-02 were computed with it; without this entry that binary would be refused
as one whose defects are unknown (:func:`binary_exclusions`). Remove the entry when that binary is retired."""


def fixed_defects(capabilities: Mapping) -> frozenset[str]:
    """The defects the binary of ``capabilities`` carries the fix of: its own ``"fixed_defects"`` (a list of names,
    when the field is present) and, until every binary declares them, :data:`FIXED_BINARIES`."""
    gid = str(capabilities.get("gammaloop_id", ""))
    declared = capabilities.get("fixed_defects") or ()
    if isinstance(declared, str) or not all(isinstance(x, str) for x in declared):
        raise GammaLoopError(f"capabilities fixed_defects {declared!r}: expected a list of names")
    known = {name for name, prefixes in FIXED_BINARIES.items() if any(gid.startswith(p) for p in prefixes)}
    return frozenset(declared) | known


def binary_exclusions(capabilities: Mapping) -> tuple[str, ...]:
    """The exclusions (:data:`EXCLUSIONS`) that apply to the binary of ``capabilities`` (its capabilities JSON):
    the defects whose :data:`DEFECT_BINARIES` name its ``gammaloop_id``, unless it carries their fix
    (:func:`fixed_defects`). A binary that declares ``"fixed_defects"`` (gl_cli contract 14) has every defect it
    does not declare fixed. A binary that declares nothing and that neither :data:`DEFECT_BINARIES` nor
    :data:`FIXED_BINARIES` name is REFUSED (:class:`GammaLoopError`): what it carries is unknown, and a missing input
    never lets a check pass (verification of python-line, N11)."""
    gid = str(capabilities.get("gammaloop_id", ""))
    fixed = fixed_defects(capabilities)
    if "fixed_defects" in capabilities:
        return tuple(name for name in EXCLUSIONS if name not in fixed)
    listed = [p for table in (DEFECT_BINARIES, FIXED_BINARIES) for prefixes in table.values() for p in prefixes]
    if not any(gid.startswith(p) for p in listed):
        raise GammaLoopError(
            f'binary {gid!r}: its defects are unknown (no "fixed_defects" in its capabilities, not in DEFECT_BINARIES '
            "nor FIXED_BINARIES): add it to one of the lists or use a binary of gl_cli contract 14, which declares them"
        )
    return tuple(
        name
        for name in EXCLUSIONS
        if name not in fixed and any(gid.startswith(prefix) for prefix in DEFECT_BINARIES.get(name, ()))
    )


def insertion_families(
    model: Model, store: OrderStore, written: WrittenModel, order: int, *, parameters: Mapping | None = None
) -> tuple[VertexFamily, ...]:
    """The vertex families of the forest-form B* graphs of order ``order`` as the insertion model ``written`` writes
    them: :func:`~hepkit_renorm.diagrams.store_families` of ``store`` with every entry the writer wrote in another
    form (:attr:`~hepkit_renorm.output.WrittenModel.written`: the remainders as functionals of ``src_A~ = src_A + d
    agh``, with their antighost vertices; GENERAL_BOOKKEEPING 2.2) in that form, so that the package's enumeration
    has the graphs the generator makes of those vertices (review of gl_adapter, F2). The caller's class computer must
    use the same families (``ClassComputer(families=...)``); a generated graph that its enumeration does not have is
    refused by name (:class:`IncompleteClass`, ``UnknownGraph``)."""
    shifted = dict(getattr(written, "written", {}) or {})
    if shifted:
        copy = OrderStore(model.fields, target=store.target)
        for e in store.entries():
            copy.add(shifted.get(e.name, e))
        store = copy
    return tuple(store_families(model, store, order, parameters=parameters))


def exclusion(written, model: Model, diagram, loops: int, names: Sequence[str] = EXCLUSIONS) -> str:
    """The name of the first exclusion of :data:`EXCLUSIONS` (among ``names``) that applies to a generated diagram
    of ``loops`` loops, or ``""``."""
    if "E5" in names and loops >= 2:
        rmap = written.reverse_map
        for v in diagram.vertices:
            fields = rmap.vertex(v.interaction).fields
            if len(fields) == 3 and all(model.fields[f].kind == "gauge" for f in fields):
                return "E5"
    return ""


def _generate(job: tuple[tuple[str, ...], tuple[str, ...], int]) -> list[tuple]:
    """Generation of one component tuple in a worker (module docstring, step 1): plain data only. At order ``l``
    the graphs of ``1 <= L <= l`` loops with inserted vertices of total loop order ``l - L`` (``total_loop_order``
    of the generator), without singular counterterms (the forest form: the engine computes the children in place,
    ``role_counts`` ``ct_singular`` 0); a diagram with a vertex of a bookkeeping-A entry (``b_d deltaS``, ``b_d
    DeltaS``, ``S_q``: never inserted in B*) is not a graph of the B* set and is left out (counted)."""
    fields, particles, insertions = job
    backend: GammaLoopBackend = _STATE["backend"]  # type: ignore[assignment]
    hm = _STATE.get("hepkit_model")
    if hm is None:
        hm = _STATE["hepkit_model"] = backend.written.load()
    written, model = backend.written, backend.model
    from symbolica import E

    inc, outg, index = process(written, particles)
    rmap = written.reverse_map
    comps = tuple(rmap.particles[x].components for x in particles)
    out = []
    for loops in range(1, backend.order + 1):
        opts = generation_options(written, model, fields, loops=loops, order=backend.order, insertions=insertions)
        opts.update(projector=E("1"), numerator_prefactor=E("1"), grassmann_leg_order=sorted(index, key=index.get))
        if backend.order > 1:
            opts["role_counts"] = {**opts.get("role_counts", {}), "ct_singular": (0, 0)}
        for d in hm.process(inc, outg).generate_diagrams(**opts):
            if d.loop_count != loops:
                raise GammaLoopError(f"the generator gave a diagram of {d.loop_count} loops for {loops}")
            entries = {rmap.vertex(v.interaction).entry for v in d.vertices}
            if entries & backend.other_bookkeeping:
                out.append(("skipped", tuple(sorted(entries & backend.other_bookkeeping))))
                continue
            try:
                top, determined = topology(d, written, model, fields, backend.families, backend.line_keys, index)
            except KeyError as error:  # a vertex of an entry the enumeration's families do not have (F2)
                out.append(("unknown", fields, loops, str(error)))
                continue
            legs = DiagramLegs.of(d, index)
            excluded = exclusion(written, model, d, loops, backend.exclusions)
            out.append(
                (
                    fields,
                    particles,
                    comps,
                    top.key,
                    legs.hedge_leg,
                    legs.edge_momentum,
                    d.to_dot(),
                    determined,
                    loops,
                    excluded,
                )
            )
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
    order; default: only the classes asked for), ``graph_timeout`` the seconds without progress after which a binary is
    stopped and ``worker_timeout`` the limit of one generation or translation job (:data:`GRAPH_TIMEOUT`,
    :data:`WORKER_TIMEOUT`)."""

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
        wall_limit: float | None | str = "default",
        families: Sequence[VertexFamily] | None = None,
        exclusions: Sequence[str] | None = None,
        insertion_model: WrittenModel | str | Path | None = None,
        wall_limits: Mapping[Sequence[str], float | None] | None = None,
        loop_momentum_rule: bool | None = None,
    ) -> None:
        if not isinstance(order, int) or order < 1:
            raise ValueError(f"order {order!r}: the order of a back-end is an integer >= 1")
        if order != 1:
            raise GammaLoopError(f"order {order}: {ORDER_REFUSED}")
        unknown = sorted(set(exclusions or ()) - set(EXCLUSIONS))
        if unknown:
            raise ValueError(f"unknown exclusions {unknown} (known: {EXCLUSIONS})")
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
        self.exclusions = binary_exclusions(caps) if exclusions is None else tuple(exclusions)
        self.fixed_defects = fixed_defects(caps)
        # the BMHV loop-momentum rule: ON by default when the binary offers it, never sent otherwise
        offered = LOOP_MOMENTUM_RULE_OPTION in caps.get("options", ())
        if loop_momentum_rule is not None and not offered:
            raise GammaLoopError(f"{self.binary} offers no --{LOOP_MOMENTUM_RULE_OPTION}")
        self.loop_momentum_rule = (True if loop_momentum_rule is None else loop_momentum_rule) if offered else None
        self.run_fields = {**RUN_FIELDS, "loop_momentum_rule": bool(self.loop_momentum_rule)}
        vacuum = caps.get("max_vacuum_loops")
        max_order = vacuum if isinstance(vacuum, int) and vacuum >= 1 else 1
        if order > max_order:
            raise GammaLoopError(
                f"{self.binary} serves graphs of at most {max_order} loops (capabilities max_vacuum_loops "
                f"{vacuum!r}): no back-end of order {order}"
            )
        self.capabilities = FACTORY_CAPABILITIES
        self.insertion_model_forms = INSERTION_MODEL_FORMS
        self.max_loops = order
        if wall_limit == "default":
            wall_limit = WALL_LIMIT.get(order, None)
        self.wall_limit = wall_limit
        self.wall_limits = wall_limit_classes(model, wall_limits)
        limits = [v for v in (wall_limit, *self.wall_limits.values()) if v is not None]
        if limits and "wall-limit" not in caps.get("options", ()):
            raise GammaLoopError(f"{self.binary} has no --wall-limit (contract 12 or later needed)")
        # order 1: the tree model (S_0 and Delta_1), written here; order l >= 2: the bookkeeping-B* insertion model of
        # the orders below l, HANDED by the caller (the driver writes it once per order; every inserted coupling
        # carries i (16 pi^2)^-l x v, contract 13 3.1); this back-end never writes a second one (review, Q1)
        if order == 1:
            if insertion_model is not None:
                raise ValueError("order 1 is generated from the tree model: no insertion model")
            self.written = tree_model(model, WriterOptions(schema="v2", substitutions=_gauge(model)))
        else:
            self.written = _insertion_model(model, insertion_model, order)
        self.other_bookkeeping = frozenset(
            e.name for e in store.entries() if e.bookkeeping not in ("", "B") and e.loop_order < order
        )
        self._model_written()
        self.settings_sha256 = hashlib.sha256(SETTINGS.encode()).hexdigest()
        self.regularization = self.written.data["regularization"]
        self.native = _native_factor(model, self.written.options.native_colour)
        if order >= 2 and families is None:
            # the caller's class computer and this back-end must enumerate alike: the run hands ONE families source
            # to both (a default here could differ from the caller's, and the graphs only one side has would leave
            # the class sum unrefused; verification of python-line, N1)
            raise GammaLoopError(
                f"order {order}: no vertex families handed (the run's families, the same as its class computer's; "
                "insertion_families(model, store, written, order) gives the forms of the insertion model)"
            )
        self.families = tuple(families) if families is not None else tuple(store_families(model, store, order))
        self.asked: dict[tuple[str, ...], set] = defaultdict(set)
        self._vanishing: dict[tuple[str, ...], set] = {}
        self.propagators = graph_propagators(model, store)
        self.line_keys = set(line_keys(self.propagators))
        self._set_class: dict[str, tuple[str, ...]] = {}
        self.values: dict[tuple[str, ...], dict[tuple, list]] = {}
        self.outcomes: dict[tuple[str, ...], dict[tuple, list[DiagramOutcome]]] = {}
        self.class_failures: dict[tuple[str, ...], list[DiagramOutcome]] = {}
        self.elements: dict[tuple[str, ...], dict[tuple, list[dict]]] = {}
        self._samplers: dict[tuple, list[tuple[Fingerprinter, Samples]]] = {}
        self._zero_refs: dict[tuple, tuple[PreparedGraph, dict]] = {}
        self.statistics = {
            "diagrams": 0,
            "chunks": 0,
            "launches": 0,
            "stalled": 0,
            "not_ok_diagrams": 0,
            "graphs_without_diagram": 0,
            "zero_by_evaluator": 0,
            "zeros_by_evaluator": [],
            "unknown_graphs": 0,
            "skipped_other_bookkeeping": 0,
            "loop_momentum_rule": self.loop_momentum_rule,
            "fixed_defects": sorted(self.fixed_defects),
            "exclusions": list(self.exclusions),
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
        rule = "" if self.loop_momentum_rule is None else f":lmr{int(self.loop_momentum_rule)}"
        return (
            f"GammaLoopBackend:{self.gammaloop_id}:{self.model_sha256[:16]}:{self.settings_sha256[:8]}"
            f":t{TRANSLATOR_VERSION}{rule}"
        )

    def supports(self, graph: GraphRecord, request: LoopRequest = ONE_LOOP) -> bool:
        """One-loop graphs of order 1 with a topology key and no Laurent coupling, legs without flavour slots;
        no complete finite parts."""
        return not self._refusal(graph, request)

    def _refusal(self, graph: GraphRecord, request: LoopRequest) -> str:
        if request.order != self.order:
            return f"order {request.order} (this GammaLoop back-end serves order {self.order})"
        if self.order >= 2 and request.bookkeeping != "B":
            return f"bookkeeping {request.bookkeeping} at order {self.order} (the GammaLoop route serves B* only)"
        if request.exact:
            return "complete finite parts (the GammaLoop route returns poles)"
        if not 1 <= graph.loops <= self.order:
            return f"{graph.loops} loops at order {self.order}"
        if graph.key is None:
            return "no topology key (the graph does not come from an enumeration)"
        for n, v in enumerate(graph.vertices):
            if getattr(v, "laurent", None) is not None:
                return (
                    f"vertex {n} ({v.origin or 'unnamed'}) has a Laurent coupling: its value cannot be substituted "
                    "after the pole part (DESIGN_R3 T9)"
                )
        inserted = sum(getattr(v, "order", 0) for v in graph.vertices)
        if inserted != self.order - graph.loops:
            return f"inserted vertices of total order {inserted} in a {graph.loops}-loop graph of order {self.order}"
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
        if self.order >= 2 and request.order == self.order and request.bookkeeping != "B":
            raise BookkeepingError(
                f"bookkeeping {request.bookkeeping} at order {self.order}: its inserted couplings carry eps keys "
                "(DESIGN_R3 T9); the GammaLoop route serves bookkeeping B* only"
            )
        for g in graphs:
            why = self._refusal(g, request)
            if why:
                raise NotImplementedError(f"graph {g.name or g.key}: {why}")
        for g in graphs:
            self.asked[tuple(leg.field for leg in g.legs)].add(g.key)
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
            if not self.outcomes[fields].get(g.key) and not self.class_failures.get(fields):
                self.statistics["graphs_without_diagram"] += 1
                refusal = self._zero_proof(fields, g, model, request)
                if refusal is not None:
                    not_ok.append(refusal)
            if not_ok:
                bad.append((fields, g.name or str(g.key), not_ok))
        if self.order >= 2:
            # a generated graph nobody asked for would be left out of the class sum: refused by name (N1)
            for fields in sorted({tuple(leg.field for leg in g.legs) for g in graphs}):
                if self.class_failures.get(fields):
                    continue
                vanishing = self._vanishing.get(fields, set())
                unasked = sorted(
                    (k for k in self.outcomes[fields] if k not in self.asked[fields] and k not in vanishing), key=str
                )
                if unasked:
                    self.statistics["unasked_graphs"] = self.statistics.get("unasked_graphs", 0) + len(unasked)
                    bad.append(
                        (
                            fields,
                            " ".join(fields),
                            [
                                DiagramOutcome(
                                    str(k),
                                    "rejected",
                                    "NotAsked",
                                    "the generator made diagrams of this graph of the class, which was never asked "
                                    "for: it would be missing from the class sum (the caller's enumeration differs "
                                    "from the back-end's; the run must hand the same families to both)",
                                )
                                for k in unasked
                            ],
                        )
                    )
        if bad:
            raise IncompleteClass(bad)
        out = []
        for g in graphs:
            fields = tuple(leg.field for leg in g.legs)
            data = self.values[fields].get(g.key, [])
            omega = g.superficial_degree(model.fields)
            out.append(PreparedGraph(g, g.loops, omega, 0, data))
        return out

    def _zero_proof(
        self, fields: tuple[str, ...], graph: GraphRecord, model: Model, request: LoopRequest
    ) -> DiagramOutcome | None:
        """A graph of the enumeration of which the generator produced no diagram (a zero of the group factor, such
        as the W bubble of W H Hdag with the vertex S0:W W H Hdag): never ASSUMED zero. The package's own loop
        evaluator (:class:`~hepkit_renorm.loops.OneLoopBackend`) evaluates THAT graph on two sample sets in
        ``D = 6`` and on physically projected samples in ``D = 4``; every key exactly zero: the graph is accepted
        as zero (no data), recorded once in ``statistics["zeros_by_evaluator"]`` (class, graph, reason, dimensions) and
        checked again at every :meth:`evaluate` on the run's own samples (a non-zero value there raises
        :class:`IncompleteClass` with both facts); otherwise the refusal (``NoDiagramNotZero``
        with both facts, or ``NoDiagram`` when the package has no evaluator of the graph). No switch turns it off."""
        from .class_results import physical_samples
        from .loops import OneLoopBackend

        name = graph.name or str(graph.key)
        if (fields, graph.key) in self._zero_refs:  # shown zero at an earlier preparation of this run
            return None
        no_diagram = "the generator produced no diagram of this graph of the package's enumeration"
        evaluator = OneLoopBackend()
        if not evaluator.supports(graph, request):
            return DiagramOutcome(
                name,
                "failed",
                "NoDiagram",
                f"{no_diagram}, and the package has no evaluator of this {graph.loops}-loop graph to show it zero: "
                "a zero is never assumed",
            )
        ref = evaluator.prepare(graph, model, request)
        dims, nonzero = [], []
        for dim, seed, physical in ((6, 101, False), (6, 103, False), (4, 107, True)):
            fp = Fingerprinter(model, dimension=dim, seed=seed)
            smp = fp.samples(list(fields), 2, seed)
            smp = physical_samples(fp, smp) if physical else smp
            value = evaluator.evaluate(ref, fp, smp)
            dims.append(f"D={dim}{' physical' if physical else ''} seed {seed}")
            nonzero += [
                f"key {rk} at D={dim} seed {seed}"
                for rk, v in sorted(value.coefficients.items())
                if np.any(v % fp.field.p)
            ]
        if nonzero:
            self.statistics.setdefault("no_diagram_not_zero", []).append(
                {"class": list(fields), "graph": name, "nonzero": nonzero}
            )
            return DiagramOutcome(
                name,
                "failed",
                "NoDiagramNotZero",
                f"{no_diagram} (no engine diagram), and the package's evaluator gives a non-zero value: "
                + "; ".join(nonzero[:6]),
            )
        entry = {
            "class": list(fields),
            "graph": name,
            "reason": "no engine diagram; zero by the package's evaluator",
            "dimensions": dims,
        }
        self.statistics["zero_by_evaluator"] += 1
        self.statistics["zeros_by_evaluator"].append(entry)
        self._zero_refs[(fields, graph.key)] = (ref, entry)
        self._note(f"gammaloop: class {' '.join(fields)} graph {name}: {entry['reason']} ({', '.join(dims)})")
        return None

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
        unknown_vertex: dict[tuple[str, ...], list[str]] = {}
        for part in (value for (status, value), job in zip(generated, jobs) if status == "ok" and job[0] not in broken):
            for item in part:
                if item[0] == "skipped":
                    self.statistics["skipped_other_bookkeeping"] += 1
                    continue
                if item[0] == "unknown":
                    _, fields, loops, why = item
                    unknown_vertex.setdefault(fields, []).append(f"{loops}-loop diagram: {why}")
                    continue
                fields, particles, comps, key, hedge_leg, edge_momentum, dot, determined, loops, excluded = item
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
                    loops,
                    excluded,
                )
        self.statistics["diagrams"] += len(diagrams)
        self._note(f"gammaloop: {len(diagrams)} diagrams of {len(classes)} classes ({len(jobs)} component tuples)")
        # the generated keys against the package's enumeration of the same class (review of gl_adapter, F1, F2): a
        # diagram of a graph the enumeration does not have would be dropped from the class sum: the class is refused
        # before any forest call; a diagram of a graph the enumeration says vanishes must translate to zero (below)
        vanishing: dict[tuple[str, ...], set] = {}
        for fields in classes:
            if fields in broken:
                continue
            known, zero = self._enumeration_keys(fields)
            vanishing[fields] = zero
            self._vanishing[fields] = zero
            unknown = sorted(gid for gid, d in diagrams.items() if d.fields == fields and d.key not in known | zero)
            if unknown or fields in unknown_vertex:
                self.statistics["unknown_graphs"] += len(unknown) + len(unknown_vertex.get(fields, ()))
                self.class_failures[fields] = [
                    DiagramOutcome(
                        " ".join(fields),
                        "rejected",
                        "UnknownGraph",
                        f"{why}: the package's enumeration has no family of that vertex, so the graph would be "
                        "missing from the class sum (review of gl_adapter F2)",
                    )
                    for why in unknown_vertex.get(fields, ())
                ] + [
                    DiagramOutcome(
                        gid,
                        "rejected",
                        "UnknownGraph",
                        f"the generator made a diagram of a graph ({diagrams[gid].loops} loops) that the package's "
                        "enumeration of the class does not have: it would be missing from the class sum (an insertion "
                        "model with vertices the enumeration's families lack, review of gl_adapter F2)",
                    )
                    for gid in unknown
                ]
        diagrams = {gid: d for gid, d in diagrams.items() if d.fields not in self.class_failures}
        outcomes: dict[str, DiagramOutcome] = {}
        for gid, d in diagrams.items():
            if d.excluded:
                outcomes[gid] = DiagramOutcome(
                    gid, "refused", f"Excluded{d.excluded}", f"{d.loops}-loop graph: {EXCLUSIONS_TEXT[d.excluded]}"
                )
            elif not d.determined:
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
        for fields in classes:
            nonzero = [
                key
                for key, by in per[fields].items()
                if key in vanishing.get(fields, ()) and any(e != _ZERO for c in by.values() for e in c.values())
            ]
            if nonzero:
                self.class_failures[fields] = [
                    DiagramOutcome(
                        str(key),
                        "rejected",
                        "VanishingGraphNotZero",
                        "the package's enumeration says this graph vanishes, the engine's records do not",
                    )
                    for key in nonzero
                ]
            # a vanishing graph is shown zero by its records only when every one of them is ok and translated: a
            # timed-out or failed record leaves the zero unverified (verification of python-line, N8)
            unverified = sorted(
                {
                    d.key
                    for gid, d in diagrams.items()
                    if d.fields == fields and d.key in vanishing.get(fields, ()) and outcomes[gid].status != "ok"
                },
                key=str,
            )
            if unverified:
                self.class_failures[fields] = self.class_failures.get(fields, []) + [
                    DiagramOutcome(
                        str(key),
                        "rejected",
                        "VanishingGraphUnverified",
                        "the package's enumeration says this graph vanishes; a record of its diagrams is not ok, so the "
                        "zero is not shown",
                    )
                    for key in unverified
                ]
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

    def _enumeration_keys(self, fields: tuple[str, ...]) -> tuple[set, set]:
        """``(keys, vanishing keys)`` of the package's enumeration of a class at the back-end's order with its
        families (:func:`~hepkit_renorm.diagrams.enumerate_graphs`)."""
        insertions = sum(self.model.fields[f].ghost_number for f in fields)
        enum = enumerate_graphs(
            self.model, fields, self.families, self.propagators, order=self.order, insertions=insertions
        )
        return {t.key for t in enum.topologies}, {t.key for t in enum.vanishing}

    def _sets(self, diagrams: Mapping[str, _Diagram]) -> list[tuple[str, list[str]]]:
        """The graph sets (step 3 of the module docstring): ``[(label, ids)]``."""
        groups: dict[tuple[str, ...], list[str]] = defaultdict(list)
        for gid in sorted(diagrams):
            groups[diagrams[gid].particles].append(gid)
        out = []
        for _, ids in sorted(groups.items()):
            for k in range(0, len(ids), SET_SIZE):
                part = ids[k : k + SET_SIZE]
                label = "s" + hashlib.sha256("\n".join(part).encode()).hexdigest()[:16]
                self._set_class[label] = diagrams[part[0]].fields
                out.append((label, part))
        return out

    def _run_sets(
        self, sets: Sequence[tuple[str, list[str]]], diagrams: Mapping[str, _Diagram], root: Path, lock: Sequence[int]
    ) -> dict[str, GraphSet]:
        """What each of ``sets`` in the folder ``root`` holds, after a run of those that are unfinished; ``lock`` is
        that of :func:`_folder_lock`."""

        def read(label: str, ids: Sequence[str]) -> GraphSet:
            return read_set(root / label / "records.jsonl", {gid: diagrams[gid].dot for gid in ids})

        held = {label: read(label, ids) for label, ids in sets}
        old: dict[str, list[Path]] = {}
        for label, _ in sets:  # asked for every set before anything is removed
            if held[label].state == "unfinished":
                why, old[label] = _left_over(root / label)
                if why:
                    held[label] = GraphSet("refused", {}, why)
        todo = [s for s in sets if held[s[0]].state == "unfinished"]
        for label, ids in todo:  # nothing that an earlier run left is used, its DOT files neither
            for name in ("records.jsonl", "records.jsonl.journal"):
                (root / label / name).unlink(missing_ok=True)
            dots = root / label / "dots"
            dots.mkdir(parents=True, exist_ok=True)
            for path in old[label]:  # `import graphs` reads these entries only; anything else stays
                path.unlink()
            for gid in ids:
                with open(dots / f"{gid}.dot", "x") as file:  # nothing that is still there is written over
                    file.write(diagrams[gid].dot)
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
                list(pool.map(lambda chunk: self._run_chunk(chunk, root, settings, lock), chunks))
            held.update((label, read(label, ids)) for label, ids in todo)
        return held

    def _run_forest(self, diagrams: Mapping[str, _Diagram], outcomes: dict[str, DiagramOutcome]) -> dict[str, dict]:
        """Step 3 of the module docstring: the records of every diagram (``{id: record}``); fills ``outcomes`` with
        the outcome of every diagram (``ok`` for a usable ``ok`` record, before translation)."""
        if not diagrams:
            return {}
        sets = self._sets(diagrams)
        root = self.workdir / "sets"
        with _folder_lock(root, self._note) as lock:
            held = self._run_sets(sets, diagrams, root, lock)
        out: dict[str, dict] = {}
        for label, ids in sets:
            for gid in ids:
                rec = held[label].records.get(gid)
                problem = (
                    None
                    if rec is None
                    else record_problem(
                        rec, self.gammaloop_id, diagrams[gid].loops, self._ghosts(diagrams[gid].fields), self.run_fields
                    )
                )
                outcomes[gid] = _outcome(gid, held[label], problem, f"set {root / label}")
                if outcomes[gid].status == "ok":
                    try:
                        self._element_records(diagrams[gid], rec)
                    except TranslationError as error:
                        outcomes[gid] = DiagramOutcome(gid, "rejected", type(error).__name__, f"elements: {error}")
                        continue
                    out[gid] = rec
        return out

    def _ghosts(self, fields: Sequence[str]) -> int:
        """The ghost number of a class, 0 or 1."""
        return sum(self.model.fields[f].ghost_number for f in fields)

    def _run_chunk(
        self, chunk: Sequence[tuple[str, list[str]]], root: Path, settings: Path, lock: Sequence[int] = ()
    ) -> None:
        """One chunk of graph sets in one ``gammaloop`` process at a time (step 3 of the module docstring), started
        again for the sets that have no records file yet, as long as the last process began one. Each process holds
        ``lock`` too (:func:`_folder_lock`)."""
        name = hashlib.sha256("\n".join(label for label, _ in chunk).encode()).hexdigest()[:16]
        base = self.workdir / "chunks" / name
        base.mkdir(parents=True, exist_ok=True)

        def untouched() -> list[str]:
            return [x for x, _ in chunk if not (root / x / "records.jsonl").exists()]

        while labels := untouched():
            commands = [f"set global file {settings}", f"import model {self.model_path}"]
            for label in labels:
                records = root / label / "records.jsonl"
                commands += [
                    f"import graphs {root / label / 'dots'} -p {label} -i {label}",
                    f"renormalize -p {label} -i {label} --records {records}"
                    + (
                        f" --{LOOP_MOMENTUM_RULE_OPTION} {'on' if self.loop_momentum_rule else 'off'}"
                        if self.loop_momentum_rule is not None
                        else ""
                    )
                    + (f" --wall-limit {limit:g}" if (limit := wall_limit_of(self, self._set_class[label])) else ""),
                ]
            rc = run_gammaloop(
                self.binary,
                base / "state",
                commands,
                base / "gammaloop.log",
                journals=[root / x / "records.jsonl.journal" for x in labels],
                stall=self.graph_timeout,
                pass_fds=lock,
            )
            self.statistics["launches"] += 1
            if rc == _STALLED:
                self.statistics["stalled"] += 1
                self._note(f"gammaloop: chunk {name} stopped by the watchdog; started again for the sets behind")
            if untouched() == labels:
                return

    def _element_records(self, diagram: _Diagram, record: Mapping) -> None:
        """The forest elements of an ``ok`` record: their ``CTIdentifier`` in package field names (the input of the
        class coverage check C10, :func:`~hepkit_renorm.extraction.ct_identifier_fields`) with support, loops, degree,
        ghost number and prescription (:attr:`elements`, per class and graph key). Element values are not
        translated."""
        from .extraction import ct_identifier_fields

        rmap = self.written.reverse_map
        out = []
        for el in record.get("elements") or []:
            out.append(
                {
                    "diagram": diagram.id,
                    "support": list(el.get("support", [])),
                    "loops": el.get("loops"),
                    "dod": el.get("dod"),
                    "ghost_number": el.get("ghost_number"),
                    "prescription": el.get("prescription"),
                    "ct_identifier": ct_identifier_fields(el["ct_identifier"], rmap),
                    "has_value": el.get("value") is not None,
                }
            )
        self.elements.setdefault(diagram.fields, {}).setdefault(diagram.key, []).extend(out)

    # ------------------------------------------------------------------ translation
    def translate(self, record: Mapping, diagram: _Diagram) -> dict[tuple[int, int], Expression]:
        """The package's ``c[r, k]`` of one record (module docstring, step 4), labelled by the standard legs of the
        class. The record has to be one that :func:`record_problem` admits: the caller asks that, not this method. The
        keys under the package's names (:func:`direct_keys`) are divided by the factor of the record's own loop count
        (:func:`~hepkit_renorm.extraction.record_loops`, which must be the generated graph's, one) and translated after
        a canonical relabelling of dummies; the local part is kept, and the coefficient of every logarithm or auxiliary
        mass is required to vanish as a value (:class:`~hepkit_renorm.extraction.NonLocalKey` otherwise).
        ``c[1, 1]``, the constant, is projected to four dimensions: it is the complete finite part in ``D = 4`` only.
        Idenso's own Levi-Civita tensor is refused: a record has ``levi_civita`` (key form :data:`KEY_FORM`)."""
        loops = record_loops(record, diagram.loops)
        factor = inserted_order_factor(self.order, loops)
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
        keys = direct_keys(record)
        reg = self.regularization
        full = (reg["dimension"], GAMMALOOP_DIMENSION)
        coeffs = record_keys(keys, loops, tag=reg["evanescent_tag"], dimensions=(*full, reg["hat_dimension"]))
        labels = leg_labels(self.model, standard_legs(self.model.fields, list(diagram.fields)), self.native)

        def package(expr: Expression) -> Expression:
            value = to_package(
                expr,
                labels,
                legs,
                self.couplings,
                dimension=full,
                hat_dimension=reg["hat_dimension"],
                idenso_epsilon=False,
            )
            value = (value * factor).expand()
            if value.contains(Expression.PI):
                raise TranslationError(
                    f"pi left after the loop factor of the inserted couplings (order {self.order}, {loops} loops: "
                    f"(16 pi^2)^{self.order - loops}): {_short_text(value)}"
                )
            return value

        out: dict[tuple[int, int], Expression] = {}
        for (r, k), expr in coeffs.items():
            local, nonlocal_ = split_nonlocal(expr)
            try:
                value = package(local)
                parts = tag_powers(value)
                survivors = nonlocal_survivors(
                    {f"{s} eta^{n}": x for s, c in nonlocal_.items() for n, x in tag_powers(package(c)).items()},
                    lambda c: self._nonzero(c, diagram),
                )
            except TranslationError as error:
                raise type(error)(f"record {record['id']} key {(r, k)}: {error}") from None
            if survivors:
                raise NonLocalKey(
                    f"record {record['id']} key {(r, k)}: the coefficient of {', '.join(survivors)} is not zero after "
                    "canonicalisation (a non-local pole)"
                )
            for n, x in parts.items():
                out[(r + n, k)] = (out.get((r + n, k), _ZERO) + x).expand()
        return {rk: v for rk, v in sorted(out.items()) if v != _ZERO}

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
        """The values of a prepared graph. ``c[1, 1]`` is the constant projected to four dimensions: in ``D = 4`` the
        finite breaking. In ``D != 4`` (:func:`~hepkit_renorm.backend.as_declared`), and for a class of ghost number
        zero (:data:`NOT_ASKED`), records have no finite part, and reading it is refused. A graph without a diagram of
        the generator has no record: it is zero if the package's own back-end gives zero for it, and is refused
        otherwise."""
        fp, p = fingerprinter, fingerprinter.field.p
        graph = prepared.graph
        if tuple(leg.labels for leg in samples.legs) != tuple(leg.labels for leg in graph.legs):
            raise ValueError("the samples' leg labels are not those of the graph (standard legs of its class)")
        fields = tuple(leg.field for leg in graph.legs)
        if (fields, graph.key) in self._zero_refs:  # no engine diagram: zero by the package's evaluator, here too
            from .loops import OneLoopBackend

            ref, entry = self._zero_refs[(fields, graph.key)]
            value = OneLoopBackend().evaluate(ref, fp, samples)
            nonzero = [f"key {rk}" for rk, v in sorted(value.coefficients.items()) if np.any(v % p)]
            if nonzero:
                raise IncompleteClass(
                    [
                        (
                            fields,
                            entry["graph"],
                            [
                                DiagramOutcome(
                                    entry["graph"],
                                    "failed",
                                    "NoDiagramNotZero",
                                    "no engine diagram, and the package's evaluator gives a non-zero value on the "
                                    f"run's samples (D={fp.dimension}): {', '.join(nonzero)}",
                                )
                            ],
                        )
                    ]
                )
            return Laurent(prepared.loops, fingerprinter.field, samples.n, {})
        coefficients: dict[tuple[int, int], np.ndarray] = {}
        for comps, per in prepared.data:
            reduced = reduced_samples(self.model, samples, comps)
            for rk, expr in per.items():
                v = np.asarray(fp.evaluate(expr, reduced), dtype=np.int64) % p
                coefficients[rk] = (coefficients.get(rk, np.zeros(samples.n, dtype=np.int64)) + v) % p
        lau = Laurent(prepared.loops, fp.field, samples.n, {rk: v for rk, v in coefficients.items() if np.any(v)})
        if not sum(self.model.fields[f].ghost_number for f in fields):
            lau = lau.without_finite(NOT_ASKED)
        return as_declared(self, fp.dimension, lau)


def _insertion_model(model: Model, handed: WrittenModel | str | Path | None, order: int) -> WrittenModel:
    """The insertion model of order ``order`` handed to the back-end: a :class:`~hepkit_renorm.output.WrittenModel`
    or the path of its format-2 file (read back with its reverse map); refused by name when absent or of another
    format."""
    if handed is None:
        raise GammaLoopError(
            f"order {order}: no insertion model was handed to the back-end (the driver writes ONE format-2 insertion "
            "model per order and hands it; the back-end does not write a second one)"
        )
    inner = getattr(handed, "model", None)
    if isinstance(inner, WrittenModel):  # the driver's InsertionModel (model, path, sha256, order, form)
        written = inner
    elif isinstance(handed, WrittenModel):
        written = handed
    else:
        written = WrittenModel.from_json(Path(handed).read_text(), model)
    form = insertion_model_form(handed, written)
    if form not in INSERTION_MODEL_FORMS:
        raise InsertionModelFormError(form, INSERTION_MODEL_FORMS, order)
    if written.data.get("schema_version") != 2:
        raise GammaLoopError(
            f"order {order}: the insertion model is of schema {written.data.get('schema_version')!r}; the binary "
            "reads FeynKit model format version 2 with split Lorentz spaces"
        )
    if written.model is not model and written.model.fields is not model.fields:
        raise GammaLoopError(f"order {order}: the insertion model was written for another model")
    return written


def wall_limit_classes(
    model: Model, wall_limits: Mapping[Sequence[str], float | None] | None
) -> dict[tuple[str, ...], float | None]:
    """The per-class wall limits keyed by their class in one stated form: the SORTED tuple of its fields (a class is
    a multiset of legs: ``(X, gh_X)`` and ``(gh_X, X)`` name the same class). Refused by name (:class:`ValueError`):
    a key with a field the model does not have, a key that is no class of loop graphs (ghost number other than 0
    or 1, fewer than one leg), two keys of the same class (verification of python-line, N4 / N7)."""
    out: dict[tuple[str, ...], float | None] = {}
    for key, value in (wall_limits or {}).items():
        fields = (key,) if isinstance(key, str) else tuple(key)
        unknown = [f for f in fields if f not in model.fields]
        if not fields or unknown:
            raise ValueError(f"wall limit for class {fields}: fields {unknown} are not fields of the model")
        ghosts = sum(model.fields[f].ghost_number for f in fields)
        if ghosts not in (0, 1):
            raise ValueError(f"wall limit for class {fields}: ghost number {ghosts} (classes have 0 or 1)")
        norm = tuple(sorted(fields))
        if norm in out:
            raise ValueError(f"wall limits: two keys of the class {norm} (one key per class, legs in any order)")
        out[norm] = value
    return out


def wall_limit_of(backend: GammaLoopBackend, fields: Sequence[str]) -> float | None:
    """The ``--wall-limit`` of a class: its own (``wall_limits``, the legs in any order) or the back-end's
    default."""
    return backend.wall_limits.get(tuple(sorted(fields)), backend.wall_limit)


def _short_text(expr: Expression) -> str:
    text = str(expr)
    return text if len(text) <= 300 else text[:300] + " ..."


def _gauge(model: Model) -> dict[str, int]:
    from .matching import feynman_gauge

    return feynman_gauge(model)


# ---------------------------------------------------------------------------------------------- registration
FACTORY_CAPABILITIES = Capabilities(
    max_order=1, bookkeepings=frozenset({"A", "B"}), exact_finite=False, hatted_constant=False
)
"""What the back-end declares, on its factory too, so that the driver refuses a higher order and a target above the
order before any computation: order 1, poles and the constant projected to four dimensions (module docstring)."""


def _factory(model: Model, store: OrderStore, order: int, options) -> GammaLoopBackend:
    """The driver's factory (:data:`~hepkit_renorm.driver.LoopBackendFactory`, capabilities
    :data:`FACTORY_CAPABILITIES`): the binary ``options.gammaloop``, the work directory ``<output>/gammaloop`` (order
    1; ``<output>/gammaloop_order<l>`` at order ``l >= 2``), the driver's workers. Order 1: every class of ghost
    number 0 and 1 in one batch (the classes the driver asks for one by one are then served from it). An order above 1
    is refused."""
    from .classes import leg_classes
    from .driver import InsertionModel, RunOptionsError

    if options.gammaloop is None:
        raise RunOptionsError("the loop back-end 'gammaloop' needs the GammaLoop binary (--gammaloop <binary>)")
    if model.generations > 1:
        raise RunOptionsError("the loop back-end 'gammaloop' serves one family (three families: swap_flavour)")
    if order != 1:
        raise RunOptionsError(f"order {order}: {ORDER_REFUSED}")
    classes = [tuple(c.fields) for g in (0, 1) for c in leg_classes(model, g)] if order == 1 else []
    workdir = Path(options.output) / ("gammaloop" if order == 1 else f"gammaloop_order{order}")
    handed = getattr(options, "insertion_model", None) if order >= 2 else None
    if order >= 2 and handed is None:
        raise RunOptionsError(
            f"order {order}: the loop back-end 'gammaloop' needs the driver's insertion model of the order "
            "(RunOptions.insertion_model, S/driver_orders/FOR_ADAPTERS.md item 2); it never writes one itself"
        )
    if isinstance(handed, InsertionModel):
        # the driver hands a driver.InsertionModel (its model, path, sha256): the back-end takes its WrittenModel, which
        # keeps the writer's `written` forms (the antighost vertices of the remainders, F2); a file would lose them
        handed = handed.model
    # the driver's class computer of an order l >= 2 takes the run's families (RunOptions.families) when given: the
    # back-end's enumeration must be the same one (a graph it lacks is refused by name, F1)
    run_families = getattr(options, "families", None) if order >= 2 else None
    if order >= 2 and run_families is None:
        raise RunOptionsError(
            f"order {order}: the loop back-end 'gammaloop' needs the run's vertex families (RunOptions.families), the "
            "same source as the driver's class computer, so that both enumerate the same graphs (verification of "
            "python-line, N1); e.g. insertion_families of the order's insertion model"
        )
    families = run_families(model, store, order, options.bookkeeping) if run_families is not None else None
    return GammaLoopBackend(
        model,
        store,
        options.gammaloop,
        workdir,
        order=order,
        processes=options.processes,
        classes=classes,
        log=options.log,
        insertion_model=handed,
        wall_limits=getattr(options, "gammaloop_wall_limits", None),
        families=families,
    )


_factory.capabilities = FACTORY_CAPABILITIES  # type: ignore[attr-defined]
_factory.insertion_model_forms = INSERTION_MODEL_FORMS  # type: ignore[attr-defined]  # FOR_ADAPTERS 11, until Capabilities has it


def _register() -> None:
    from .driver import LOOP_BACKENDS, register_loop_backend

    if "gammaloop" not in LOOP_BACKENDS:
        register_loop_backend("gammaloop", _factory)


_register()
