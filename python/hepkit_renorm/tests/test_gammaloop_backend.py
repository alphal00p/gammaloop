"""The loop back-end on GammaLoop's UV forest (:mod:`hepkit_renorm.gammaloop_backend`) and its translator
(:mod:`hepkit_renorm.extraction`).

Without a binary (default suite):

* the record convention: the loop factor of the gl_cli contract (section 3.1) at ``L = 1, 2, 3`` written from the
  contract's text, and the real records of the report's toy, each at its own loop count with the inserted coupling
  of contract 13 (``GC_HATDELTA1 = -c/6``), against the toy's exact values (``1/72``, ``-5/432``;
  ``data/gammaloop_records/toy_two_loop.json``), the two conventions mixed giving ``-29/432``;
* the translator's refusals (AMENDMENT R3-14, gate item (iii) of swap_adapter): an auxiliary mass, a placeholder of
  the generator, an unknown head or symbol, ``pi`` left after the loop factor, the tag or the regulator inside a
  coefficient, a loop momentum, the momentum of an internal edge, a coupling with a Laurent term other than ``eps^0``,
  any power other than a positive integer, a floating-point number; locality decided after canonicalisation; the
  canonical relabelling of dummies (GammaLoop's function-valued ``dummy(N)`` labels); the constants ``zeta(3..5)``;
  Idenso's Casimirs against the package's own generators; the PDG codes of every particle of the written model;
* the stored form of every evanescent vertex the back-end writes (the 23 breaking rules, "full minus barred plus
  hatted"), and the same vertex in its purely hatted form through the engine on the same graphs;
* recorded engine output (``data/gammaloop_records/``: records of the direct method on the package's DOTs, with
  provenance) served by a stand-in binary that behaves as the binary does with this method (a run never continues
  another one and ends at the first graph without a value): on the records ``one_loop``, ``one_loop_ghost1`` and
  ``one_loop_g4`` every graph, all its component diagrams added, equals the package's one-loop back-end
  (:func:`compare`), in the poles on ``D = 6`` and on physically projected ``D = 4`` samples and at ghost number one in
  the constant on the ``D = 4`` samples; every class of ``one_loop_dropped`` differs, and so does the constant of
  ``G G gh_G`` in ``D = 4`` when the sign of the Levi-Civita tensor is turned;
* the outcomes of a graph: a ``refused`` record, a failed or rejected diagram, a record with other run fields, key
  form, ``checks``, loop count or an uncertified constant, a translation refusal, a dying or hanging worker, a hanging
  or dying binary: each refuses its graph by name (never zero, never the batch); a rerun in the same work directory
  independent of the number of processes; the cache identity; the registration.

With a binary (``HEPKIT_RENORM_GAMMALOOP=<gammaloop binary>``; gate item (i), "G0"): the eleven classes of
scout_swap 5.2 and the six classes with mixed groups of rule alpha through the binary against the package's back-end,
every graph, every component tuple, every key, on both sample sets, with ``HEPKIT_RENORM_PROCESSES`` workers under a
watchdog; the colour ratio of the quark-gluon vertex graphs, ``(3/2) C_A / (C_F - C_A/2) = -27`` (Feynman gauge,
``N = 3``); the restart behind every refused graph; chiral QED through the driver with the same outputs as with the
package's back-end.
"""

from __future__ import annotations

import faulthandler
import fcntl
import gzip
import hashlib
import json
import os
import re
import shutil
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
from conftest import DATA
from symbolica import E, Expression

pytestmark = [
    pytest.mark.requires_licence,
    pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning"),
]

PROCESSES = int(os.environ.get("HEPKIT_RENORM_PROCESSES", "4"))
BINARY = os.environ.get("HEPKIT_RENORM_GAMMALOOP")
RECORDS = DATA / "gammaloop_records"
G0_CLASSES = [
    ("H", "Hdag"),
    ("W", "L", "Lbar"),
    ("G", "Q", "Qbar"),
    ("B", "gh_B"),
    ("W", "W"),
    ("G", "G", "G"),
    ("gh_G", "Q", "Qbar"),
    ("W", "W", "gh_B"),
    ("gh_B", "L", "Lbar"),
    ("gh_B", "H", "Hdag"),
    ("G", "G", "gh_G"),
]
MIXED_CLASSES = [
    ("gh_W", "L", "Ebar", "Hdag"),
    ("gh_W", "Q", "Ubar", "H"),
    ("G", "gh_G", "Q", "Qbar"),
    ("W", "gh_W", "Q", "Qbar"),
    ("gh_W", "gh_W", "L", "src_L"),
    ("gh_G", "gh_G", "Q", "src_Q"),
]
"""The six one-family classes whose one-loop graphs reach the mixed ``(dh, x)`` interpolation of rule alpha in the
package's back-end (tag_alpha_py, after review, F3): compared through the binary with G0."""
_NAME = re.compile(r'feynkit_name="[^"]*"')


# ---------------------------------------------------------------------------------------------- fixtures
@pytest.fixture
def glb():
    """The back-end module with its back-end registered under ``"gammaloop"`` for the test only: the registry of the
    driver is restored afterwards, so that the option tests of the driver (``test_loop_backend_options.py``) see no
    registered back-end."""
    import importlib

    from hepkit_renorm import driver

    saved = dict(driver.LOOP_BACKENDS)
    module = importlib.import_module("hepkit_renorm.gammaloop_backend")
    module._register()  # a no-op on the first import, which registers
    yield module
    driver.LOOP_BACKENDS.clear()
    driver.LOOP_BACKENDS.update(saved)


@pytest.fixture(scope="module")
def split():
    """Skip unless the installed Symbolica community module is the wheel of this branch: HepKIT generates with split
    Lorentz spaces and a projector (the generation of the back-end), and GammaLoop's symbols are declared with the
    attributes of its records. The PyPI release has neither (it declares ``gammalooprs::P`` with other tags)."""
    from symbolica.community import hepkit

    doc = hepkit.Process.generate_diagrams.__doc__ or ""
    if "lorentz_spaces" not in doc or "projector" not in doc:
        pytest.skip("the installed HepKIT has no split Lorentz spaces (wheel of this branch needed)")


@pytest.fixture(scope="module")
def tree(sm):
    from hepkit_renorm.brst import BRST
    from hepkit_renorm.store import tree_store

    return sm, tree_store(sm, BRST(sm))


def dot_key(text: str, blank: tuple[str, ...] = ()) -> str:
    """The sha256 of a DOT in its canonical form with its graph name (and the attributes ``blank``) blanked (the
    recorded fixtures' key of a diagram)."""
    from hepkit_renorm.gammaloop_backend import canonical_dot

    canon = _NAME.sub('feynkit_name=""', canonical_dot(text), count=1)
    for attr in blank:
        canon = re.sub(attr + '="[^"]*"', attr + '=""', canon)
    return hashlib.sha256(canon.encode()).hexdigest()


def recorded(name: str):
    path = RECORDS / name
    text = gzip.decompress(path.read_bytes()).decode() if name.endswith(".gz") else path.read_text()
    doc = json.loads(text)
    return doc, dict(doc["records"])


# ---------------------------------------------------------------------------------------------- stand-in binary
_STAND_IN = r'''#!{python}
"""A stand-in for the GammaLoop binary with the direct method that serves recorded records: the configuration (JSON,
path in $HEPKIT_RENORM_TEST_GAMMALOOP) maps the digest of a DOT to its record and to a behaviour ("hang": the graph
never ends; "crash": the process dies; "lost": it dies when the record is written and the journal has no last line yet);
"blank" lists DOT attributes left out of the digest (the model's fingerprint, for a model whose coupling VALUES a test
changes: the DOT holds their names). The last line of a journal binds the records file by its length and its sha256, as
the binary's does."""
import hashlib, json, os, re, sys, time, tomllib
from pathlib import Path

cfg = json.loads(Path(os.environ["HEPKIT_RENORM_TEST_GAMMALOOP"]).read_text())
# The commands come in the run card (the boot-commands file, a positional .toml argument), never inline with -c.
if "-c" in sys.argv or "run" in sys.argv:
    sys.exit("stand-in: commands on the command line")
card = [a for a in sys.argv[1:] if a.endswith(".toml")]
commands = tomllib.loads(Path(card[0]).read_text())["commands"]
line = "; ".join(commands)
with open(cfg["calls"], "a") as f:
    f.write(json.dumps(line) + "\n")
with open(cfg["calls"] + ".argv", "a") as f:
    f.write(json.dumps([len(a.encode()) for a in sys.argv]) + "\n")
NAME = re.compile(r'feynkit_name="([^"]*)"')
INTERFACE = re.compile(r'num_interface="((?:[^"\\]|\\.)*)"')


def key(text):
    def sort(m):
        entries = json.loads(m.group(1).replace('\\"', '"'))
        return 'num_interface="' + json.dumps(sorted(entries), separators=(",", ":")).replace('"', '\\"') + '"'

    canon = NAME.sub('feynkit_name=""', INTERFACE.sub(sort, text), count=1)
    for attr in cfg.get("blank", []):
        canon = re.sub(attr + '="[^"]*"', attr + '=""', canon)
    return hashlib.sha256(canon.encode()).hexdigest()


def put(path, obj):
    line = json.dumps(obj, sort_keys=True) + "\n"
    with open(path, "a") as f:
        f.write(line)
        f.flush()
        os.fsync(f.fileno())
    return line.encode()


def renormalize(dots, path, rule):
    journal = Path(str(path) + ".journal")
    if path.exists() or journal.exists():  # the direct method never continues a run
        print("refused: DirectRecordsExist", file=sys.stderr)
        return 1
    path.touch()
    names = [p for p in Path(dots).iterdir() if p.name.endswith(".dot") and p.name != ".dot"]  # as the binary
    graphs = sorted(names)
    begin = {{"lorentz_scheme": cfg["base"]["lorentz_scheme"], "gammaloop_id": cfg["gammaloop_id"]}}
    put(journal, {{"event": "begin", "graphs": len(graphs), **begin}})
    ok, digest, size = 0, hashlib.sha256(), 0
    for i, dot in enumerate(graphs):
        text = dot.read_text()
        gid = NAME.search(text).group(1)
        k = key(text)
        file = hashlib.sha256(text.encode()).hexdigest()
        put(journal, {{"event": "started", "id": gid, "index": i, "attempt": 1, "graph_file_sha256": file}})
        how = cfg["behaviour"].get(k, "")
        if how == "hang":
            time.sleep(3600)
        if how == "crash":
            os._exit(3)
        rec = cfg["records"].get(k) or {{"status": "failed", "error": "stand-in: no recorded record"}}
        rec = {{**cfg["base"], "loop_momentum_rule": rule, **rec, "id": gid, "gammaloop_id": cfg["gammaloop_id"]}}
        written = put(path, rec)
        digest.update(written)
        size += len(written)
        bound = {{"records_sha256": digest.hexdigest(), "records_bytes": size}}
        put(journal, {{"event": "done", "id": gid, "index": i, "status": rec["status"]}})
        if how == "lost":
            os._exit(3)
        if rec["status"] == "timed_out":  # the watchdog of the wall limit, whose line binds nothing
            put(journal, {{"event": "stopped", "reason": "wall limit", "id": gid, "void": True}})
            return 124
        if rec["status"] != "ok":  # the command ends at the first graph without a value
            stop = {{"event": "stopped", "reason": rec["status"], "id": gid, "status": rec["status"], "void": True}}
            put(journal, {{**stop, **bound}})
            return 120 if rec["status"] == "refused" else 121
        ok += 1
    put(journal, {{"event": "finished", "ok": ok, "failed": 0, "refused": 0, "skipped": 0, **bound}})
    return 0


graphs = {{}}
for command in [c.strip() for c in commands]:
    w = command.split()
    if not w:
        continue
    if w[0] == "renormalize" and "--capabilities" in w:
        Path(w[w.index("--capabilities") + 1]).write_text(json.dumps({{
            "schema": "gammaloop.renormalize.capabilities/2", "gammaloop_id": cfg["gammaloop_id"],
            "lorentz_schemes": ["conventional", "bmhv_direct"], "record_schema": "gammaloop.renormalize.record/1",
            "key_form": {{"conventional": "raw_dummies_renamed/1", "bmhv_direct": "bmhv_direct/1"}},
            "options": ["records", "resume", "symbolic-couplings", "wall-limit", "loop-momentum-rule"],
            "graph_file_sha256": True,
            **cfg.get("capabilities", {{}})}}))
    elif w[:2] == ["import", "graphs"]:
        graphs[w[w.index("-p") + 1]] = w[2]
    elif w[0] == "renormalize":
        if "--symbolic-couplings" in w or "--resume" in w:  # neither goes with the direct method
            sys.exit("stand-in: an option that the direct method refuses")
        rule = "--loop-momentum-rule" in w and w[w.index("--loop-momentum-rule") + 1] == "on"
        status = renormalize(graphs[w[w.index("-p") + 1]], Path(w[w.index("--records") + 1]), rule)
        if status:
            sys.exit(status)
'''

NORMALISATION = {"normalization": "MSbar", "additional_normalization": "-1", "loop_ratio": "-1"}

_BASE = {
    "schema": "gammaloop.renormalize.record/1",
    "lorentz_scheme": "bmhv_direct",
    "direct_option": "A",
    "couplings": "input_parameters",
    "record_level": "elements",
    "depth_margin": 0,
    "max_split_gammas": 1000,
    "loop_normalisation": NORMALISATION,
}
"""The run fields of the recorded records, which the files leave out; the stand-in adds ``loop_momentum_rule`` as its
command line sets it."""

CERTIFIED = {
    "key_form": "bmhv_direct/1",
    "constant": "complete",
    "constant_flagged_groups": "no_flagged_group",
    "retained_constant_groups": [],
    "coloured_elements_clean": True,
}
"""What an ``ok`` record of ghost number one says of its constant when nothing is left open, and of the checks
of its forest elements with the source vertex."""


class StandIn:
    """The stand-in binary (:data:`_STAND_IN`) in ``directory``: :meth:`serve` sets the records it serves."""

    def __init__(self, directory: Path, monkeypatch) -> None:
        directory.mkdir(parents=True, exist_ok=True)
        self.binary = directory / "gammaloop"
        self.binary.write_text(_STAND_IN.format(python=sys.executable))
        self.binary.chmod(0o755)
        self.config = directory / "config.json"
        self.calls_path = directory / "calls.jsonl"
        monkeypatch.setenv("HEPKIT_RENORM_TEST_GAMMALOOP", str(self.config))

    def serve(
        self,
        records: dict,
        gammaloop_id: str = "recorded",
        behaviour: dict | None = None,
        *,
        blank: tuple[str, ...] = (),
        capabilities: dict | None = None,
    ) -> None:
        from hepkit_renorm.gammaloop_backend import DEFECT_BINARIES, FIXED_BINARIES

        capabilities = dict(capabilities or {})
        listed = [x for table in (DEFECT_BINARIES, FIXED_BINARIES) for prefixes in table.values() for x in prefixes]
        if "fixed_defects" not in capabilities and not any(gammaloop_id.startswith(x) for x in listed):
            # a stand-in serves records: it carries no engine defect (an unknown binary must declare them, N11)
            capabilities["fixed_defects"] = ["E5"]
        cfg = {
            "records": records,
            "gammaloop_id": gammaloop_id,
            "behaviour": behaviour or {},
            "calls": str(self.calls_path),
            "base": _BASE,
            "blank": list(blank),
            "capabilities": capabilities or {},
        }
        self.config.write_text(json.dumps(cfg))

    def calls(self) -> list[str]:
        """The command lines of the forest runs (``renormalize --records``; capability queries left out)."""
        if not self.calls_path.exists():
            return []
        lines = [json.loads(x) for x in self.calls_path.read_text().splitlines()]
        return [x for x in lines if "--records" in x]

    def argv(self) -> list[list[int]]:
        """The byte lengths of the arguments of every call of the stand-in."""
        path = Path(str(self.calls_path) + ".argv")
        return [json.loads(x) for x in path.read_text().splitlines()] if path.exists() else []


@pytest.fixture
def stand_in(tmp_path, monkeypatch):
    return StandIn(tmp_path / "binary", monkeypatch)


def compare(backend, model, store, classes, processes, samples=2):
    """Every graph of ``classes`` through ``backend`` and through the package's one-loop back-end, on ``D = 6`` and
    on physically projected ``D = 4`` samples: ``(compared keys, non-zero keys, failures)``. The constant, key
    ``(1, 1)``, is compared in ``D = 4`` only, because a record holds it projected to four dimensions while the
    package's back-end keeps its hatted parts, which do not vanish on samples in ``D = 6``."""
    from hepkit_renorm.class_results import ClassComputer
    from hepkit_renorm.fingerprint import Fingerprinter
    from hepkit_renorm.loops import OneLoopBackend

    mine = ClassComputer(model, store, 1, backend=backend, processes=processes)
    ref = ClassComputer(model, store, 1, backend=OneLoopBackend(), processes=processes)
    compared, nonzero, failures = 0, 0, []
    for fields in classes:
        for fp, physical in (
            (Fingerprinter(model, dimension=6, seed=29), False),
            (Fingerprinter(model, seed=31), True),
        ):
            smp = ref.samples(fp, fields, samples, salt=7, physical=physical)
            want, got = ref.compute(fields, fp, smp), mine.compute(fields, fp, smp)
            assert [g.name for g in want.graphs] == [g.name for g in got.graphs]
            p = fp.field.p
            for gw, gg in zip(want.graphs, got.graphs):
                for rk in sorted(set(gw.laurent.coefficients) | set(gg.laurent.coefficients)):
                    if rk == (1, 1) and fp.dimension != 4:
                        continue
                    w, g = gw.laurent.coefficient(*rk) % p, gg.laurent.coefficient(*rk) % p
                    compared += 1
                    nonzero += bool(np.any(w) or np.any(g))
                    if np.any((w - g) % p):
                        failures.append((fields, fp.dimension, gw.name, rk, w.tolist(), g.tolist()))
    return compared, nonzero, failures


def class_records(model, store, fields):
    """The package's graph records of a class (enumeration)."""
    from hepkit_renorm.class_results import ClassComputer
    from hepkit_renorm.loops import OneLoopBackend

    _, recs = ClassComputer(model, store, 1, backend=OneLoopBackend()).records(fields)
    return recs


def backend_for(glb, tree, stand_in, tmp_path, classes, records, *, name="work", **kw):
    sm, store = tree
    stand_in.serve(records, kw.pop("gammaloop_id", "recorded"), kw.pop("behaviour", None))
    return glb.GammaLoopBackend(sm, store, stand_in.binary, tmp_path / name, classes=classes, **kw)


# ---------------------------------------------------------------------------------------------- record convention
def _legs():
    from hepkit_renorm.extraction import DiagramLegs

    return DiagramLegs({0: 1, 1: 2}, {0: (1, 1), 1: (2, 1)}, {0: (1, 1)})


def _labels(sm):
    from hepkit_renorm.extraction import leg_labels
    from hepkit_renorm.functional import standard_legs

    return leg_labels(sm, standard_legs(sm.fields, ["W", "W"]))


PG = "gammalooprs::P(0,spenso::mink(gammalooprs::dim))"
GOOD = f"(-3𝑖/32)*𝜋^(-2)*UFO::GC_10*UFO::GC_9*spenso::dot({PG},{PG})"
SCALAR = "(-3𝑖/32)*𝜋^(-2)*UFO::GC_9"
# the symbols with the attributes GammaLoop's canonical strings carry (the PyPI Symbolica declares none of them)
MINK = "spenso::{spenso::representation,spenso::self_dual}::mink"
VEC = "gammalooprs::{spenso::rank1,spenso::tensor,spenso::component-labels:subscript,spenso::tensor-label:p}::P"
HEDGE, DIM = "gammalooprs::{spenso::index}::hedge", "gammalooprs::{}::dim"


def pibar(arg: str, slot: int = 0) -> str:
    """``PiBar(mink(dim, hedge(slot, 1)), arg)``: an open Lorentz slot of leg ``slot + 1`` (as GammaLoop writes it)."""
    return "spenso::{spenso::tensor}::PiBar(" + f"{MINK}({DIM},{HEDGE}({slot},1)),{arg})"


P4 = f"{VEC}(0,{MINK}(4))"
OPEN = f"{pibar(P4, 0)}*{pibar(P4, 1)}"
"""One open Lorentz slot on each of two legs (samples of ``B B`` have exactly these labels)."""


def _numbers():
    from hepkit_renorm.extraction import Couplings

    return Couplings({}, {"GC_9": {0: Expression.num(5)}, "GC_10": {0: Expression.num(7)}})


def _values(sm, texts, fields=("B", "B"), seed=5):
    """The translated ``c[0, 1]`` of each text (couplings 5 and 7) on two ``D = 6`` samples, mod ``p``."""
    from hepkit_renorm.fingerprint import Fingerprinter

    fp = Fingerprinter(sm, dimension=6, seed=seed)
    smp = fp.samples(list(fields), 2)
    return [
        np.asarray(fp.evaluate(_translate(sm, t, _numbers())[(0, 1)], smp), dtype=np.int64) % fp.field.p for t in texts
    ], fp.field.p


def _couplings():
    from hepkit_renorm.extraction import Couplings

    return Couplings({}, {"GC_9": {0: E("x9")}, "GC_10": {0: E("x10")}})


def _translate(sm, text, couplings=None, **kw):
    from hepkit_renorm.extraction import record_keys, to_package

    couplings = couplings or _couplings()
    keys = record_keys({(0, 1): text}, 1, tag="eta", dimensions=("d", "dim", "dh"), **kw)
    return {rk: to_package(e, _labels(sm), _legs(), couplings, dimension=("d", "dim")) for rk, e in keys.items()}


def test_record_keys_divide_the_loop_factor(sm):
    """``c[r, k] = -keys / c^L`` with ``c = -i/(16 pi^2)``: the pole of the ``W W`` sample key is rational, ``pi``
    and ``i`` cancel; the finite part ``k = 0`` is not returned."""
    from hepkit_renorm import tensors as tn
    from hepkit_renorm.extraction import per_loop_factor, record_keys

    assert (per_loop_factor() + tn.I / (16 * Expression.PI**2)).expand() == Expression.num(0)
    keys = record_keys({(0, 1): GOOD, (0, 0): "UFO::GC_9"}, 1)
    assert list(keys) == [(0, 1)]
    # -(-3i/32 pi^-2) / (-i/(16 pi^2)) = -3/2
    expected = E("-3/2*UFO::GC_10*UFO::GC_9") * E(f"spenso::dot({PG},{PG})")
    assert (keys[(0, 1)] - expected).expand() == Expression.num(0)
    value = _translate(sm, GOOD)[(0, 1)]
    assert not value.contains(Expression.PI) and not value.contains(tn.I)


@pytest.mark.parametrize("loops", [1, 2, 3])
def test_record_keys_follow_the_contract_at_every_loop_count(loops):
    """The gl_cli contract, section 3.1, written out here (not taken from :func:`per_loop_factor`): a record key is
    ``N_L [K_f Rbar G]`` with ``N_L = i (-1)^(L+1) (16 pi^2)^-L``, and ``[K_f Rbar G]`` (the report's normalisation:
    the Minkowski amplitude over ``i (16 pi^2)^-L``) is ``i^(L-1)`` times the package's ``c`` (the amplitude over
    ``(i/(16 pi^2))^L``, :mod:`hepkit_renorm.laurent`). So the package's coefficient ``X`` comes back at every ``L``:
    the sign alternates with ``L``, and a factor fitted at one loop (``expr / (-c)^L``) fails at ``L = 2``."""
    from hepkit_renorm.extraction import record_keys

    i, pi = Expression.I, Expression.PI
    n_l = i * (-1) ** (loops + 1) / (16 * pi**2) ** loops
    x = E("7/5*UFO::GC_9*UFO::GC_10")
    key = (n_l * i ** (loops - 1) * x).expand()
    out = record_keys({(1, 2): key, (0, 1): -key}, loops)
    assert (out[(1, 2)] - x).expand() == Expression.num(0)
    assert (out[(0, 1)] + x).expand() == Expression.num(0)


def _toy_value(record, couplings, order, loops=None):
    """``sum_{r, k} c[r, k] eta^r eps^-k`` of a toy record at the order ``order`` in the package's units, by the rule
    of gl_cli contract 13, section 3.1: :func:`record_keys` with the record's OWN loop count ``L``, the couplings
    replaced by ``couplings`` (an inserted coupling with its loop factor, ``i (16 pi^2)^-l v``), times
    ``(16 pi^2)^(order - L)`` (:func:`~hepkit_renorm.gammaloop_backend.inserted_order_factor`) and ``(-i)^(order - L)``
    (:meth:`~hepkit_renorm.laurent.Laurent.in_order`); ``pb2 = pbar^2`` and ``ph2 = phat^2`` for the Minkowski squares
    of the external momentum."""
    from hepkit_renorm import tensors as tn
    from hepkit_renorm.extraction import TranslationError, record_keys, record_loops
    from hepkit_renorm.gammaloop_backend import inserted_order_factor

    loops = record_loops(record) if loops is None else loops
    keys = {(x["r"], x["k"]): x["value"] for x in record["keys"]}
    out = Expression.num(0)
    p = "gammalooprs::{spenso::rank1,spenso::tensor,spenso::component-labels:subscript,spenso::tensor-label:p}::P"
    mink = "spenso::{spenso::representation,spenso::self_dual}::mink"
    dot = "spenso::{symmetric,linear,scalar}::dot"
    squares = {
        f"{dot}({p}(0,{mink}(gammalooprs::{{}}::dim)),{p}(0,{mink}(gammalooprs::{{}}::dim)))": E("pb2+ph2"),
        f"{dot}({p}(0,{mink}(UFO::{{}}::dh)),{p}(0,{mink}(UFO::{{}}::dh)))": E("ph2"),
    }
    factor = inserted_order_factor(order, loops) * (-tn.I) ** (order - loops)
    for (r, k), c in record_keys(keys, loops, tag="eta", dimensions=("d", "dim", "dh")).items():
        for text, value in squares.items():
            c = c.replace(E(text), value)
        for name, value in couplings.items():
            c = c.replace(E(f"UFO::{{}}::{name}"), value)
        c = (c * factor).expand()
        if c.contains(Expression.PI):
            raise TranslationError(f"pi left after the loop factor of the inserted couplings: {c}")
        out = out + c * E("eta") ** r * E("eps") ** (-k)
    return out.expand()


def test_two_loop_toy_records_give_the_exact_toy_values(split):
    """The real records (tagged method) of the report's two-loop toy (graph (a), ``loops`` 2, and the contact graph
    (c'), ``loops`` 1, with the inserted remainder coupling ``GC_HATDELTA1``;
    ``data/gammaloop_records/toy_two_loop.json``, the engine's own toy model: its tree couplings carry no ``i``), each
    divided by the factor of ITS OWN loop count, in the convention of the engine's records: the remainder's coupling is
    ``GC_HATDELTA1 = -c/6 = i/(96 pi^2)`` (``c = -i/(16 pi^2)``) and (c') enters order 2 with ``(16 pi^2)^1`` and
    ``(-i)^1``. Graph (a), (c') and their physical sum ``pbar^2 (eta/(72 eps^2) - 5 eta/(432 eps))`` equal the toy's
    exact values. The two conventions mixed (the per-order coupling ``c/6`` of the forest's own test with the per-graph
    division) give the known wrong ``-29/432``, ``c`` gives ``-89/432``; a normalisation fitted at one loop turns graph
    (a); dividing graph (a) by the one-loop factor, or a remainder coupling without its loop factor, leaves ``pi``
    (refused)."""
    from hepkit_renorm import tensors as tn
    from hepkit_renorm.extraction import TranslationError, per_loop_factor

    doc, recs = recorded("toy_two_loop.json")
    a, c_prime = recs["graph_a"], recs["graph_c_prime"]
    assert (a["loops"], c_prime["loops"]) == (2, 1)
    one = {name: Expression.num(1) for name in ("GC_A", "GC_B", "GC_D", "GC_DELTA")}
    c = per_loop_factor()
    assert (c + tn.I / (16 * Expression.PI**2)).expand() == Expression.num(0)
    remainder = (-c / 6).expand()  # = i/(96 pi^2): the contract's i (16 pi^2)^-1 x 1/6
    value_a = _toy_value(a, one, 2)
    value_c = _toy_value(c_prime, {"GC_A": one["GC_A"], "GC_B": one["GC_B"], "GC_HATDELTA1": remainder}, 2)
    oracle = doc["oracle"]
    assert oracle["feynkit_graph_a_over_dot_graph_a"] == "GC_A*GC_B*GC_D*GC_DELTA"
    assert (value_a - E(oracle["graph_a"])).expand() == Expression.num(0)
    assert (value_c - E(oracle["graph_c_prime"])).expand() == Expression.num(0)

    def physical(value_c):
        return (value_a + value_c).replace(E("ph2"), Expression.num(0)).expand()

    assert (physical(value_c) - E(oracle["sum_physical"])).expand() == Expression.num(0)
    assert (physical(value_c) - E("pb2*(eta/(72*eps^2)-5*eta/(432*eps))")).expand() == Expression.num(0)
    for wrong, eps1 in (((c / 6).expand(), "-29/432"), (c, "-89/432")):  # the conventions mixed
        value = _toy_value(c_prime, {"GC_A": one["GC_A"], "GC_B": one["GC_B"], "GC_HATDELTA1": wrong}, 2)
        assert (physical(value) - E(f"pb2*(eta/(72*eps^2)+({eps1})*eta/eps)")).expand() == Expression.num(0)
    with pytest.raises(TranslationError, match="pi left"):
        _toy_value(a, one, 2, loops=1)
    with pytest.raises(TranslationError, match="pi left"):
        _toy_value(c_prime, {"GC_A": one["GC_A"], "GC_B": one["GC_B"], "GC_HATDELTA1": E("1/6")}, 2)


def test_a_record_without_its_loop_count_or_with_another_is_refused():
    from hepkit_renorm.extraction import RecordError, record_loops

    assert record_loops({"id": "a", "loops": 2}) == 2
    for record in ({"id": "a"}, {"id": "a", "loops": 0}, {"id": "a", "loops": "1"}, {"id": "a", "loops": True}):
        with pytest.raises(RecordError, match="no loop count"):
            record_loops(record)
    with pytest.raises(RecordError, match="2 loops, but the generated graph has 1"):
        record_loops({"id": "a", "loops": 2}, 1)


# ---------------------------------------------------------------------------------------------- translator
@pytest.mark.parametrize(
    "text, match",
    [
        (GOOD.replace("UFO::GC_9", "gammalooprs::mUV^2*UFO::GC_9"), "auxiliary mass gammalooprs::mUV"),
        (GOOD.replace("UFO::GC_9", "UFO::M*UFO::GC_9"), "auxiliary mass UFO::M"),
        (GOOD.replace("UFO::GC_9", "feynkit_generator_factor::AutG(2)*UFO::GC_9"), "placeholder"),
        (GOOD.replace("UFO::GC_9", "spenso::nonsense(1)*UFO::GC_9"), "head spenso::nonsense"),
        (GOOD.replace("UFO::GC_9", "UFO::nonsense*UFO::GC_9"), "unknown symbol UFO::nonsense"),
        (GOOD.replace("𝜋^(-2)", "𝜋^(-1)"), "pi left"),
        (GOOD.replace("UFO::GC_9", "UFO::eta*UFO::GC_9"), "eta inside a coefficient"),
        (GOOD.replace("UFO::GC_9", "gammalooprs::ε*UFO::GC_9"), "ε inside a coefficient"),
        (GOOD.replace("UFO::GC_9", "UFO::dh*UFO::GC_9"), "dh inside a coefficient"),
        (
            GOOD.replace(
                f"spenso::dot({PG},{PG})", f"spenso::dot({PG},gammalooprs::K(0,spenso::mink(gammalooprs::dim)))"
            ),
            "loop momentum",
        ),
        (
            GOOD.replace(
                f"spenso::dot({PG},{PG})", f"spenso::dot({PG},gammalooprs::Q(7,spenso::mink(gammalooprs::dim)))"
            ),
            "internal edge",
        ),
        (
            GOOD.replace(
                f"spenso::dot({PG},{PG})", f"spenso::dot({PG},gammalooprs::P(3,spenso::mink(gammalooprs::dim)))"
            ),
            "outside the record's external basis",
        ),
        (GOOD.replace("gammalooprs::dim", "UFO::dx"), "Lorentz dimension"),
    ],
)
def test_translator_refusals(sm, text, match):
    from hepkit_renorm.extraction import TranslationError

    with pytest.raises(TranslationError, match=match):
        _translate(sm, text)


@pytest.mark.parametrize(
    "factor",
    [
        f"spenso::dot({PG},{PG})^-1",
        f"spenso::dot({PG},{PG})^-2",
        f"spenso::dot({PG},{PG})^(1/2)",
        f"spenso::dot({PG},{PG})^(-3/2)",
        "UFO::GC_10^-1",
        "UFO::GC_10^(1/2)",
    ],
)
def test_a_power_other_than_a_positive_integer_is_refused_never_dropped(split, sm, factor):
    """Review finding B1: ``scalar * dot(P, P)^-1`` was read as ``scalar`` (the factor dropped), a fractional power
    crashed. Every power other than a positive integer of a function or a coupling is a non-local (or non-polynomial)
    factor: refused by :class:`NonLocalPower`; the same coefficient without it is accepted, and a positive integer
    power is the product of its factors."""
    from hepkit_renorm.extraction import NonLocalPower

    assert _translate(sm, SCALAR)
    with pytest.raises(NonLocalPower, match="power"):
        _translate(sm, f"{SCALAR}*{factor}")
    (base, once, square), q = _values(
        sm,
        [
            f"{SCALAR}*{OPEN}",
            f"{SCALAR}*spenso::dot({PG},{PG})*{OPEN}",
            f"{SCALAR}*spenso::dot({PG},{PG})^2*{OPEN}",
        ],
    )
    assert np.any(square) and np.array_equal((square * base) % q, (once * once) % q)


def test_a_floating_point_number_is_refused(sm):
    from hepkit_renorm.extraction import FloatCoefficient

    with pytest.raises(FloatCoefficient, match="floating-point"):
        _translate(sm, GOOD.replace("UFO::GC_9", "1.5*UFO::GC_9"))


def test_locality_is_decided_after_canonicalisation(split, sm):
    """Review finding M4 (FACTS 06:48 E4: raw keys hold terms with ``log`` or an auxiliary mass that cancel only after
    canonicalisation). :func:`split_nonlocal` moves them to the coefficient of their signature; a key is non-local
    only if such a coefficient is not zero as a value. Here ``log(mUV^2)`` multiplies ``dot(P, P)`` written once as a
    scalar product and once as an explicit contraction with a dummy label: different raw terms, zero value, so the key
    is local; with a factor 2 on one of them the coefficient survives and :class:`NonLocalKey` is raised."""
    from hepkit_renorm.extraction import (
        NonLocalKey,
        TranslationError,
        nonlocal_survivors,
        record_keys,
        split_nonlocal,
        to_package,
    )
    from hepkit_renorm.fingerprint import Fingerprinter

    fp = Fingerprinter(sm, dimension=6, seed=5)
    smp = fp.samples(["B", "B"], 2)
    explicit = (
        "gammalooprs::P(0,spenso::mink(gammalooprs::dim,test_gammaloop_backend::mu7))*"
        "gammalooprs::P(0,spenso::mink(gammalooprs::dim,test_gammaloop_backend::mu7))"
    )
    log = "symbolica::log(gammalooprs::mUV^2)"

    def nonzero(c):
        return bool(np.any(np.asarray(fp.evaluate(c, smp), dtype=np.int64) % fp.field.p))

    def survivors(text):
        (expr,) = record_keys({(0, 1): text}, 1, tag="eta", dimensions=("d", "dim", "dh")).values()
        local, rest = split_nonlocal(expr)
        package = {s: to_package(c, _labels(sm), _legs(), _numbers(), dimension=("d", "dim")) for s, c in rest.items()}
        assert len(rest) == 1 and "log" in next(iter(rest))
        assert nonzero(to_package(local, _labels(sm), _legs(), _numbers(), dimension=("d", "dim")))
        return nonlocal_survivors(package, nonzero)

    cancelling = f"{GOOD}*{OPEN} + {SCALAR}*UFO::GC_10*{log}*(spenso::dot({PG},{PG}) - {explicit})*{OPEN}"
    assert survivors(cancelling) == []
    surviving = f"{GOOD}*{OPEN} + {SCALAR}*UFO::GC_10*{log}*(2*spenso::dot({PG},{PG}) - {explicit})*{OPEN}"
    assert len(survivors(surviving)) == 1
    assert issubclass(NonLocalKey, TranslationError)


def test_dummy_labels_are_relabelled_canonically(split, sm):
    """Review finding B2: GammaLoop writes, in some runs only, function-valued dummy labels
    ``gammalooprs::dummy(N)`` (here inside an adjoint colour chain ``f(coad(8, dummy(N)), in, out)``; no kept record has
    one), which Spenso refuses. :func:`relabel_dummies` renames every contracted label canonically (the same label
    alike everywhere, open slots ``hedge`` kept); the translated value equals that of the same term with the label
    written as a plain symbol, on samples."""
    from symbolica.community.tensor import TensorExpression

    from hepkit_renorm.extraction import relabel_dummies
    from hepkit_renorm.fingerprint import Fingerprinter

    coad = "spenso::{spenso::representation,spenso::self_dual}::coad"
    hedge = "gammalooprs::{spenso::index}::hedge"
    f = "spenso::{antisymmetric,real,spenso::tensor}::f"
    chain = "spenso::{linear}::chain"

    def term(label):
        return (
            f"{chain}({coad}(8,{hedge}(0,1)),{coad}(8,{hedge}(1,1)),{f}({coad}(8,{label}),spenso::{{}}::in,"
            f"spenso::{{}}::out),{f}({coad}(8,{label}),spenso::{{}}::in,spenso::{{}}::out))"
        )

    raw = E(term("gammalooprs::{spenso::index}::dummy(1000445)"))
    with pytest.raises(ValueError, match="predefined tensor"):
        TensorExpression(raw).undo_chain()
    cooked = E(term("gammalooprs::cooked_dummy_1000445"))
    assert relabel_dummies(raw) == relabel_dummies(cooked)
    text = f"{SCALAR}*{OPEN}*{term('gammalooprs::{spenso::index}::dummy(1000445)')}"
    plain = f"{SCALAR}*{OPEN}*{term('spenso::{spenso::dummy-index}::d_0')}"
    from hepkit_renorm.extraction import DiagramLegs, leg_labels
    from hepkit_renorm.functional import standard_legs

    labels = leg_labels(sm, standard_legs(sm.fields, ["G", "G"]))
    legs = DiagramLegs({0: 1, 1: 2}, {0: (1, 1), 1: (2, 1)}, {0: (1, 1)})
    from hepkit_renorm.extraction import record_keys, to_package

    def value(t):
        (expr,) = record_keys({(0, 1): t}, 1, dimensions=("d", "dim", "dh")).values()
        return to_package(expr, labels, legs, _numbers(), dimension=("d", "dim"))

    fp = Fingerprinter(sm, dimension=6, seed=11)
    smp = fp.samples(["G", "G"], 2)
    a, b = (np.asarray(fp.evaluate(value(t), smp), dtype=np.int64) % fp.field.p for t in (text, plain))
    assert np.any(a) and np.array_equal(a, b)


def test_linear_combinations_of_vectors_in_arguments_are_distributed(split, sm):
    """GammaLoop writes ``PiBar(mink(dim, i), -1*P(0, mink(4)))``: the translator distributes the combination over
    the (linear) head before it reads the vectors (:func:`~hepkit_renorm.extraction.linear_arguments`); the
    translated value is minus that of ``PiBar(mink(dim, i), P(0, mink(4)))`` on samples."""
    from hepkit_renorm.extraction import Couplings, linear_arguments
    from hepkit_renorm.fingerprint import Fingerprinter

    pi = pibar
    p4, p4b = P4, f"{VEC}(1,{MINK}(4))"
    combined = E(pi(f"-1*{p4}+3*{p4b}"))
    assert (linear_arguments(combined) - (-E(pi(p4)) + 3 * E(pi(p4b)))).expand() == Expression.num(0)
    assert linear_arguments(E(pi(p4))) == E(pi(p4))
    numbers = Couplings({}, {"GC_9": {0: Expression.num(5)}})
    fp = Fingerprinter(sm, dimension=6, seed=5)
    smp = fp.samples(["B", "B"], 2)  # one Lorentz slot per leg, the labels of _labels
    other = pi(p4, 1)
    minus = fp.evaluate(_translate(sm, f"{SCALAR}*{other}*{pi(f'-1*{p4}')}", numbers)[(0, 1)], smp)
    plus = fp.evaluate(_translate(sm, f"{SCALAR}*{other}*{pi(p4)}", numbers)[(0, 1)], smp)
    assert np.any(plus % fp.field.p) and not np.any((minus + plus) % fp.field.p)


def test_a_coupling_with_a_pole_term_is_refused(sm):
    """A coupling read with every Laurent term: one with an ``eps^-1`` or an ``eps^+1`` term is refused where it is
    used (its value cannot be substituted after the pole part, DESIGN_R3 T9); ``eps^0`` alone passes."""
    from hepkit_renorm.extraction import Couplings, TranslationError

    for power in (-1, 1):
        couplings = Couplings({}, {"GC_9": {0: E("x9"), power: E("y")}, "GC_10": {0: E("x10")}})
        with pytest.raises(TranslationError, match=rf"GC_9 has Laurent terms eps\^\[{power}\]"):
            _translate(sm, GOOD, couplings)
    couplings = Couplings({}, {"GC_9": {0: E("x9"), -1: E("0")}, "GC_10": {0: E("x10")}})
    assert _translate(sm, GOOD, couplings)


def test_zeta_constants_and_group_invariants(sm):
    """``zeta(3..5)`` become the package's transcendental symbols; Idenso's Casimirs ``cas(2, coad(8))``,
    ``cas(2, cof(3))`` and Dynkin indices ``idx(2, cof(3))``, ``idx(2, coad(8))`` are those of the package's generators
    (computed here from :mod:`hepkit_renorm.groups`: ``T^a T^a``, ``f^acd f^bcd``, ``Tr(T^a T^b)``)."""
    from hepkit_renorm.exact import default_field
    from hepkit_renorm.extraction import ZETA, TranslationError
    from hepkit_renorm.groups import su_generators, su_structure_constants

    value = _translate(sm, SCALAR + "*symbolica::zeta(3)")[(0, 1)]
    assert (value - ZETA[3] * _translate(sm, SCALAR)[(0, 1)]).expand() == Expression.num(0)
    with pytest.raises(TranslationError, match="constant"):
        _translate(sm, SCALAR + "*symbolica::zeta(7)")
    field = default_field()
    t, f = su_generators(3, field), su_structure_constants(3, field)
    cases = [
        ("spenso::cas(2,spenso::coad(8))", field.einsum("acd,bcd->ab", f, f)),
        ("spenso::cas(2,spenso::cof(3))", field.einsum("aij,ajk->ik", t, t)),
        ("spenso::idx(2,spenso::cof(3))", field.einsum("aij,bji->ab", t, t)),
        ("spenso::idx(2,spenso::coad(8))", field.einsum("acd,bcd->ab", f, f)),
    ]
    for invariant, matrix in cases:
        value = _translate(sm, f"{SCALAR}*{invariant}")[(0, 1)]
        q = Fraction((value / _translate(sm, SCALAR)[(0, 1)]).expand().to_canonical_string())
        assert np.array_equal(matrix % field.p, field.reduce(np.eye(len(matrix), dtype=np.int64) * field(q))), invariant


def _written(sm):
    """The tree model exactly as :class:`GammaLoopBackend` writes it in process."""
    from hepkit_renorm.gammaloop_backend import _gauge
    from hepkit_renorm.output import WriterOptions, tree_model

    return tree_model(sm, WriterOptions(schema="v2", substitutions=_gauge(sm)))


def test_ct_identifier_pdg_codes_map_to_package_fields(sm):
    """Every PDG code of the written model (particles and antiparticles) maps to the package field that the written
    VERTEX rules put on that leg (:func:`written_model_support.written_pdg_fields`, independent of the reverse map's
    particle records that :func:`ct_identifier_fields` reads); a ``CTIdentifier`` of the ``G Q Qbar`` element recorded
    from the engine reads as package names; an unknown code is refused."""
    from written_model_support import written_pdg_fields

    from hepkit_renorm.extraction import TranslationError, ct_identifier_fields

    written = _written(sm)
    rmap = written.reverse_map
    expected = written_pdg_fields(written.data, rmap)
    assert len(expected) >= 40 and {"W", "B", "G", "Q", "Qbar", "gh_W", "H", "Hdag"} <= set(expected.values())
    for code, name in sorted(expected.items()):
        ct = {"external_pdg_set": [code], "internal_pdg_set": [code], "vertex_roles": ["tree"]}
        assert ct_identifier_fields(ct, rmap) == {"external": [name], "internal": [name], "vertex_roles": ["tree"]}
    q = next(name for name, rec in rmap.particles.items() if rec.field == "Q")
    code = rmap.particles[q].pdg_code
    ct = {"external_pdg_set": [-code, 9000001, code], "internal_pdg_set": [9000001, code], "vertex_roles": ["tree"]}
    assert ct_identifier_fields(ct, rmap) == {
        "external": ["G", "Q", "Qbar"],
        "internal": ["G", "Q"],
        "vertex_roles": ["tree"],
    }
    assert ct_identifier_fields(dict(ct, internal_pdg_set=None), rmap)["internal"] is None
    with pytest.raises(TranslationError, match="PDG code 4242"):
        ct_identifier_fields(dict(ct, external_pdg_set=[4242]), rmap)


# ---------------------------------------------------------------------------------------------- the stored form
_UNBAR = re.compile(r"Bar\((\w+\([0-9,]+\))\)")


def test_the_breaking_vertices_are_stored_full_minus_barred_plus_hatted(sm):
    """FACTS 2026-12-01 11:21 (toy_fixture review) and the BRST conventions sheet, section 8: the tree model this
    back-end writes in process has exactly 23 evanescent rules, the breaking vertices (role ``breaking``, operator
    ``Delta1``); each is stored as ``g [Gamma.(p1 + p2)]_full P_c - g [Gamma.(p1 + p2)]_bar P_c - g Gamma_hat.p2
    P_cbar``: the engine receives "full minus barred" (the hatted part of ``Delta_1`` in its full-minus-barred form)
    plus a purely hatted term. No other rule (73 tree, 78 source) holds a ``Hat`` wrapper, ``dh`` or a full-minus-barred
    pair (barred gauge and Yukawa vertices are four-dimensional). Whether
    the engine means the same by "full minus barred" as the package (which rewrites ``g = gbar + ghat``) is the next
    test."""
    from written_model_support import breaking_form, coupling_sum_is_zero

    written = _written(sm)
    doc = written.data
    structures = {x["name"]: x["structure"] for x in doc["lorentz_structures"]}
    roles: dict[str, int] = {}
    for rule in doc["vertex_rules"]:
        roles[rule.get("role", "")] = roles.get(rule.get("role", ""), 0) + 1
        text = " ".join(structures[n] for n in rule["lorentz_structures"])
        evanescent = written.reverse_map.vertices[rule["name"]].evanescent
        if rule.get("role") != "breaking":
            assert "Hat(" not in text and "dh" not in text and not evanescent, rule["name"]
            own = [structures[n] for n in rule["lorentz_structures"]]
            unbarred = [_UNBAR.sub(r"\1", s) for s in own if "Bar(" in s]
            assert not set(unbarred) & {s for s in own if "Bar(" not in s}, rule["name"]  # no full-minus-barred pair
            continue
        assert rule.get("operator") == "Delta1"
        form = breaking_form(doc, rule)
        full = sorted((p, leg, c) for p, s, leg, c in form if s == "full")
        bar = sorted((p, leg, c) for p, s, leg, c in form if s == "bar")
        hat = [(p, leg, c) for p, s, leg, c in form if s == "hat"]
        assert len(form) == 5 and len(full) == len(bar) == 2 and len(hat) == 1, rule["name"]
        assert [(p, leg) for p, leg, _ in full] == [(p, leg) for p, leg, _ in bar] and {leg for _, leg, _ in full} == {
            1,
            2,
        }
        assert all(coupling_sum_is_zero(doc, f[2], b[2]) for f, b in zip(full, bar))
        assert hat[0][0] != full[0][0] and hat[0][1] == 2 and coupling_sum_is_zero(doc, full[0][2], hat[0][2])
    assert roles == {"tree": 73, "source": 78, "breaking": 23}


def _hatted(glb, backend):
    from written_model_support import hatted_breaking

    backend.written.data = hatted_breaking(backend.written.data)
    backend._model_written()
    return backend


def test_the_breaking_vertex_means_the_same_through_the_engine_in_both_forms(split, tree, glb, stand_in, tmp_path):
    """The same graphs through the engine with the breaking vertex in its stored form (full minus barred plus hatted)
    and in its purely hatted form (:func:`written_model_support.hatted_breaking`), recorded from the binary
    (``one_loop_ghost1.json.gz`` and ``one_loop_hatted.json.gz``): both equal the package's one-loop back-end (which
    reads both forms alike, ``g = gbar + ghat``) on every graph, poles and constants (:func:`compare`). So at one loop
    the engine means by "full minus barred" what the package means."""
    sm, store = tree
    doc_w, written_records = recorded("one_loop_ghost1.json.gz")
    doc_h, hatted_records = recorded("one_loop_hatted.json.gz")
    classes = [tuple(c) for c in doc_h["classes"]]
    assert set(classes) <= {tuple(c) for c in doc_w["classes"]}
    for doc, records, form in ((doc_w, written_records, "written"), (doc_h, hatted_records, "hatted")):
        backend = backend_for(glb, tree, stand_in, tmp_path, classes, records, name=form, processes=PROCESSES)
        if form == "hatted":
            _hatted(glb, backend)
        compared, nonzero, failures = compare(backend, sm, store, classes, PROCESSES)
        assert not failures, (form, failures[:3])
        assert nonzero >= doc["minimum_nonzero_keys"] and not backend.incomplete()
    assert written_records.keys().isdisjoint(hatted_records.keys())  # other DOTs: the vertex numerators differ


def test_the_two_forms_test_sees_the_full_minus_barred_part(split, tree, glb, stand_in, tmp_path):
    """The control of the previous test: the breaking rules WITHOUT their full-minus-barred pairs
    (:func:`written_model_support.dropped_breaking`, records of the binary in ``one_loop_dropped.json.gz``) give
    values that differ from the package's, poles and constants alike: that part of the vertex does contribute
    on these graphs, so the agreement of its two forms is not trivial."""
    from written_model_support import dropped_breaking

    sm, store = tree
    doc, records = recorded("one_loop_dropped.json.gz")
    classes = [tuple(c) for c in doc["classes"]]
    backend = backend_for(glb, tree, stand_in, tmp_path, classes, records, processes=PROCESSES)
    backend.written.data = dropped_breaking(backend.written.data)
    backend._model_written()
    _, _, failures = compare(backend, sm, store, classes, PROCESSES)
    assert not backend.incomplete() and backend.statistics["diagrams"] == len(records)
    assert {f[0] for f in failures} == set(classes)
    assert {f[3] for f in failures} == {(0, 1), (1, 1)}  # poles and constants


# ---------------------------------------------------------------------------------------------- recorded output
@pytest.mark.parametrize("name", ["one_loop.json.gz", "one_loop_ghost1.json.gz", "one_loop_g4.json.gz"])
def test_recorded_records_equal_the_package_back_end(split, tree, glb, stand_in, tmp_path, name):
    """Recorded engine output of the binary (module docstring) through the back-end and the stand-in binary: every
    graph of the recorded classes, every component tuple and key, equal to the package's one-loop back-end; every
    component diagram had its record. ``one_loop.json.gz``: ``H Hdag``, ``G Q Qbar``, ``G G G`` (the colour ``f``);
    ``one_loop_ghost1.json.gz``: ``B gh_B``, ``gh_G Q Qbar``, ``G G gh_G`` (constants; the Levi-Civita tensor);
    ``one_loop_g4.json.gz``: ``G G G G``."""
    sm, store = tree
    doc, records = recorded(name)
    classes = [tuple(c) for c in doc["classes"]]
    backend = backend_for(glb, tree, stand_in, tmp_path, classes, records, processes=PROCESSES)
    compared, nonzero, failures = compare(backend, sm, store, classes, PROCESSES)
    assert not failures, failures[:5]
    assert backend.statistics["diagrams"] == doc["diagrams"] == len(records)
    assert nonzero >= doc["minimum_nonzero_keys"] and compared >= nonzero and not backend.incomplete()
    texts = [k["value"] for rec in records.values() for k in rec.get("keys", [])]
    for needle in doc.get("contains", []):
        assert any(needle in t for t in texts), needle


def test_the_turned_sign_of_the_levi_civita_tensor_is_seen(split, tree, glb, stand_in, tmp_path, monkeypatch):
    """The control of the previous test for the one sign that nothing else in it fixes: with ``levi_civita`` read with
    the other sign the constants of ``G G gh_G`` differ from the package's. A record writes ``eps^0123 = +1``, as the
    package does, so the translator changes nothing there; the poles of these graphs hold no Levi-Civita tensor."""
    from types import SimpleNamespace

    from hepkit_renorm import extraction

    sm, store = tree
    _, records = recorded("one_loop_ghost1.json.gz")
    fields = ("G", "G", "gh_G")
    tn = extraction.tn
    monkeypatch.setattr(extraction, "tn", SimpleNamespace(**{**vars(tn), "eps": lambda *labels: -tn.eps(*labels)}))
    backend = backend_for(glb, tree, stand_in, tmp_path, [fields], records, processes=PROCESSES)
    compared, nonzero, failures = compare(backend, sm, store, [fields], PROCESSES)
    assert not backend.incomplete() and 0 < len(failures) < nonzero <= compared
    assert {(f[1], f[3]) for f in failures} == {(4, (1, 1))}


LEVI_CIVITA = "gammalooprs::{antisymmetric,spenso::tensor}::levi_civita("
IDENSO_LEVI_CIVITA = "spenso::{antisymmetric,spenso::tensor}::epsilon("


def test_idensos_levi_civita_tensor_is_minus_i_times_the_one_of_a_record(split, sm):
    """Idenso's own ``epsilon``, which HepKIT's extraction writes, is ``-i`` times the ``levi_civita`` of a record
    (``eps^0123 = +1``), by value on samples of three vector legs; the reader of records does not take it."""
    from hepkit_renorm.extraction import Couplings, DiagramLegs, TranslationError, leg_labels, to_package
    from hepkit_renorm.fingerprint import Fingerprinter
    from hepkit_renorm.functional import standard_legs

    fields = ("B", "B", "B")
    legs = DiagramLegs({0: 1, 1: 2, 2: 3}, {0: (1, 1), 1: (2, 1), 2: (3, 1)}, {0: (1, 1)})
    slots = ",".join(f"{MINK}(4,{HEDGE}({leg},1))" for leg in range(3))
    fp = Fingerprinter(sm, seed=5)
    smp, p = fp.samples(list(fields), 2), fp.field.p

    def value(head, **options):
        expr = Expression.parse(f"{head}{slots},{MINK}(4,a))*{VEC}(0,{MINK}(4,a))")
        labels = leg_labels(sm, standard_legs(sm.fields, list(fields)))
        return np.asarray(fp.evaluate(to_package(expr, labels, legs, Couplings({}, {}), **options), smp), object) % p

    record, idenso = value(LEVI_CIVITA), value(IDENSO_LEVI_CIVITA)
    assert record.any() and np.array_equal(idenso, -fp.rep.i * record % p)
    assert np.array_equal(value(LEVI_CIVITA, idenso_epsilon=False), record)
    with pytest.raises(TranslationError, match="epsilon"):
        value(IDENSO_LEVI_CIVITA, idenso_epsilon=False)


def test_a_record_with_idensos_levi_civita_tensor_is_refused(split, tree, glb, stand_in, tmp_path):
    """The key form of a record has ``levi_civita`` with ``eps^0123 = +1``. A record with Idenso's own tensor in its
    place is not of this form: its graph is refused by name and not read with a guessed sign. The open slots of a record
    are in the full dimension, and the library takes this tensor with slots of one dimension only, so it refuses first;
    what the reader says where the library takes the tensor is in the test above."""
    sm, store = tree
    _, records = recorded("one_loop_ghost1.json.gz")
    fields = ("G", "G", "gh_G")
    victim = next(k for k, r in sorted(records.items()) if LEVI_CIVITA in json.dumps(r["keys"], ensure_ascii=False))
    text = json.dumps(records[victim], ensure_ascii=False).replace(LEVI_CIVITA, IDENSO_LEVI_CIVITA)
    changed = {**records, victim: json.loads(text)}
    backend = backend_for(glb, tree, stand_in, tmp_path, [fields], changed, processes=PROCESSES)
    with pytest.raises(glb.IncompleteClass, match="cannot be served") as info:
        backend.prepare_many(class_records(sm, store, fields), sm)
    ((_, _, outcomes),) = info.value.graphs
    (bad,) = [o for o in outcomes if o.status != "ok"]
    assert (bad.status, bad.reason) == ("rejected", "ValueError") and "epsilon" in bad.detail


@pytest.mark.parametrize("factor", [1, 2])
def test_raw_logarithms_are_judged_after_canonicalisation_in_a_record(split, tree, glb, stand_in, tmp_path, factor):
    """On a real record: one ``H Hdag`` record gets the raw terms ``log(mUV^2) (D - E)``, ``D`` a term with ``dot(P,
    P)`` and the size of its own pole and ``E`` the same term with the scalar product written as an explicit contraction
    (equal tensors, different raw forms). With ``factor`` 1 the logarithm cancels after canonicalisation: the class is
    served and equals the package; with ``factor`` 2 (``log(mUV^2) (2 D - E)``) it survives and the graph is refused
    (:class:`~hepkit_renorm.extraction.NonLocalKey`)."""
    sm, store = tree
    _, records = recorded("one_loop.json.gz")
    fields = ("H", "Hdag")
    dot = f"spenso::{{symmetric,linear,scalar}}::dot({VEC}(0,{MINK}({DIM})),{VEC}(0,{MINK}({DIM})))"
    explicit = f"{VEC}(0,{MINK}({DIM},spenso::{{spenso::dummy-index}}::d_77))^2"
    term = "(𝑖/24)*UFO::{}::g^2*𝜋^(-2)"
    victim = next(k for k, r in sorted(records.items()) if r["id"].startswith("H_Hdag-") and r["keys"])
    rec = json.loads(json.dumps(records[victim]))
    log = "symbolica::log(gammalooprs::{}::mUV^2)"
    rec["keys"][0]["value"] += f"+{term}*{log}*({factor}*{dot}-{explicit})"
    backend = backend_for(glb, tree, stand_in, tmp_path, [fields], {**records, victim: rec}, processes=PROCESSES)
    if factor == 1:
        compared, nonzero, failures = compare(backend, sm, store, [fields], PROCESSES)
        assert not failures and nonzero and not backend.incomplete()
    else:
        with pytest.raises(glb.IncompleteClass, match="NonLocalKey") as info:
            backend.prepare_many(class_records(sm, store, fields), sm)
        ((_, _, (outcome,)),) = info.value.graphs
        assert outcome.reason == "NonLocalKey" and "log" in outcome.detail


def test_a_refused_graph_is_never_zero_and_its_class_is_incomplete(split, tree, glb, stand_in, tmp_path):
    """Records of ``B gh_B`` refused by the engine's split guard (``refused`` / ``SplitLimit``, recorded with
    ``max_split_gammas = 2``; ``one_loop_refused.json.gz``): every graph of the class is refused by name
    (:class:`IncompleteClass` with the refusal's name), never served as zero; :meth:`incomplete` names the class;
    a class without a refused diagram is still served."""
    sm, store = tree
    doc, refused = recorded("one_loop_refused.json.gz")
    _, ok = recorded("one_loop.json.gz")
    fields = tuple(doc["classes"][0])
    assert all(rec["status"] == "refused" and rec["refusal"] == "SplitLimit" for rec in refused.values())
    backend = backend_for(glb, tree, stand_in, tmp_path, [fields, ("H", "Hdag")], {**refused, **ok})
    recs = class_records(sm, store, fields)
    with pytest.raises(glb.IncompleteClass, match=r"cannot be served .*refused.*SplitLimit") as info:
        backend.prepare_many(recs, sm)
    assert info.value.classes == [fields]
    assert {name for _, name, _ in info.value.graphs} == {
        r.name or str(r.key) for r in recs if backend.outcomes[fields].get(r.key)
    }
    assert all(o.status == "refused" and o.reason == "SplitLimit" for _, _, os_ in info.value.graphs for o in os_)
    assert set(backend.incomplete()) == {fields}
    served = backend.prepare_many(class_records(sm, store, ("H", "Hdag")), sm)
    assert served and any(pg.data for pg in served)


@pytest.mark.parametrize("fault, reason", [("error", "RuntimeError"), ("die", "WorkerDied")])
def test_a_class_whose_generation_failed_is_never_served(
    split, tree, glb, stand_in, tmp_path, monkeypatch, fault, reason
):
    """Verification of swap_adapter, mutation v3a (``S/swap_adapter_verify.md`` section 2): the generation of ONE
    component tuple of ``G Q Qbar`` raises (``error``) or kills its worker (``die``, as a crash of native code would),
    in one batch with the healthy class ``H Hdag``. Every graph of ``G Q Qbar`` is refused by name
    (:class:`IncompleteClass` naming the class and the failed tuple; never served, never zero, although the class's
    other component tuples generated), no diagram of the class reaches the binary, :meth:`incomplete` lists the
    class, and ``H Hdag`` is served."""
    from hepkit_renorm.hepkit_graphs import component_tuples

    sm, store = tree
    _, records = recorded("one_loop.json.gz")
    broken, healthy = ("G", "Q", "Qbar"), ("H", "Hdag")
    backend = backend_for(glb, tree, stand_in, tmp_path, [broken, healthy], records, processes=2)
    tuples = sorted(tuple(t) for t in component_tuples(backend.written, broken))
    assert len(tuples) >= 2  # the other tuples of the class generate: the class is still not served
    victim = tuples[0]
    original = glb._generate

    def faulty(job):
        if job[0] == broken and tuple(job[1]) == victim:
            if fault == "die":
                os._exit(11)
            raise RuntimeError("the generator gave up on this component tuple")
        return original(job)

    monkeypatch.setattr(glb, "_generate", faulty)
    recs = class_records(sm, store, broken)
    with pytest.raises(glb.IncompleteClass, match=re.escape(reason)) as info:
        backend.prepare_many(recs, sm)
    assert info.value.classes == [broken]
    assert {name for _, name, _ in info.value.graphs} == {r.name or str(r.key) for r in recs}
    for _, _, outcomes in info.value.graphs:
        assert [(o.status, o.reason, o.id) for o in outcomes] == [("rejected", reason, " ".join(victim))]
    assert set(backend.incomplete()) == {broken}
    dots = [p.stem for p in (backend.workdir / "sets").glob("*/dots/*.dot")]
    assert dots and not any(x.startswith("G_Q_Qbar-") for x in dots)
    served = backend.prepare_many(class_records(sm, store, healthy), sm)
    assert served and any(pg.data for pg in served)
    with pytest.raises(glb.IncompleteClass):  # asked again: still refused (no regeneration, no zero)
        backend.prepare_many(recs[:1], sm)


def test_a_diagram_whose_odd_slots_are_undetermined_is_rejected_by_name(
    split, tree, glb, stand_in, tmp_path, monkeypatch
):
    """Verification of swap_adapter, finding m1: a diagram whose slots of equal Grassmann-odd particles at a vertex
    are not determined (:func:`~hepkit_renorm.hepkit_graphs.topology` says so) is ``rejected`` / ``Undetermined``,
    never sent to the binary; its graph is refused by name and the other graphs of the class are served."""
    sm, store = tree
    _, records = recorded("one_loop.json.gz")
    fields = ("G", "Q", "Qbar")
    recs = class_records(sm, store, fields)
    probe = backend_for(glb, tree, stand_in, tmp_path, [fields], records, name="probe")
    probe.prepare_many(recs, sm)
    victim = sorted((k for k, d in probe.outcomes[fields].items() if d), key=repr)[0]
    original = glb.topology

    def undetermined(diagram, *args, **kw):
        top, determined = original(diagram, *args, **kw)
        return top, determined and top.key != victim

    monkeypatch.setattr(glb, "topology", undetermined)
    backend = backend_for(glb, tree, stand_in, tmp_path, [fields], records, name="undetermined")
    with pytest.raises(glb.IncompleteClass, match="Undetermined") as info:
        backend.prepare_many(recs, sm)
    ((got_fields, name, outcomes),) = info.value.graphs
    assert got_fields == fields and name in {r.name or str(r.key) for r in recs if r.key == victim}
    assert len(outcomes) == len(probe.outcomes[fields][victim])
    assert all(o.status == "rejected" and o.reason == "Undetermined" for o in outcomes)
    dots = {p.stem for p in (backend.workdir / "sets").glob("*/dots/*.dot")}
    assert dots and {o.id for o in outcomes}.isdisjoint(dots)
    good = [r for r in recs if r.key != victim]
    assert good and any(pg.data for pg in backend.prepare_many(good, sm))


@pytest.mark.parametrize(
    "change, reason, match",
    [
        ({"lorentz_scheme": "conventional"}, "RecordError", "run field lorentz_scheme"),
        ({"direct_option": "B"}, "RecordError", "run field direct_option"),
        ({"couplings": "symbols"}, "RecordError", "run field couplings"),
        ({"external_space": "four_dimensional"}, "RecordError", "run field external_space"),
        ({"loop_momentum_rule": False}, "RecordError", "run field loop_momentum_rule"),
        ({"max_split_gammas": 12}, "RecordError", "run field max_split_gammas"),
        ({"depth_margin": 1}, "RecordError", "run field depth_margin"),
        ({"barred_line_indices": True}, "RecordError", "run field barred_line_indices"),
        ({"loop_normalisation": {**NORMALISATION, "loop_ratio": "1"}}, "RecordError", "'loop_ratio': '1'"),
        ({"key_form": "bmhv_blocks/2"}, "RecordError", "key form 'bmhv_blocks/2'"),
        ({"key_form": None}, "RecordError", "key form None"),
        ({"constant": "complete"}, "RecordError", "constant 'complete' of a graph of ghost number 0"),
        ({"constant_flagged_groups": "unresolved"}, "RecordError", "constant_flagged_groups 'unresolved'"),
        ({"coloured_elements_clean": False}, "RecordError", "coloured_elements_clean False"),
        ({"loops": 2}, "RecordError", "2 loops, but the generated graph has 1"),
        ({"loops": None}, "RecordError", "no loop count"),
        ({"checks": None}, "RecordError", "engine checks"),
        (
            {"checks": {"auxiliary_mass": False, "logarithm": False, "master_constant": False, "float": True}},
            "RecordError",
            "float",
        ),
        (
            {"checks": {"auxiliary_mass": False, "logarithm": False, "master_constant": True, "float": False}},
            "RecordError",
            "master_constant",
        ),
        ({"status": "refused", "refusal": None}, "RecordError", "without the name of its refusal"),
        ({"status": "failed", "error": "panic: boom"}, "EngineFailure", "panic: boom"),
        ({"status": "timed_out", "error": "the graph's wall limit"}, "TimedOut", "wall limit"),
        ({"status": "started"}, "RecordError", "status 'started'"),
    ],
)
def test_a_record_with_other_run_fields_checks_or_loops_refuses_its_graph(
    split, tree, glb, stand_in, tmp_path, change, reason, match
):
    """Review finding M5 (and M2): every record is checked against the command this back-end ran (run fields), the
    contract (``loops`` of the generated graph, the engine's ``checks``, a named refusal); one bad record refuses its
    graph by name and nothing else."""
    sm, store = tree
    _, records = recorded("one_loop.json.gz")
    fields = ("H", "Hdag")
    recs = class_records(sm, store, fields)
    clean = backend_for(glb, tree, stand_in, tmp_path, [fields], records, name="clean")
    clean.prepare_many(recs, sm)
    first = sorted((k for k, d in clean.outcomes[fields].items() if d), key=repr)[0]
    victim = dot_key(
        next((clean.workdir / "sets").glob(f"*/dots/{clean.outcomes[fields][first][0].id}.dot")).read_text()
    )
    changed = dict(records)
    changed[victim] = {k: v for k, v in {**records[victim], **change}.items() if v is not None or k == "refusal"}
    backend = backend_for(glb, tree, stand_in, tmp_path, [fields], changed, name="changed")
    with pytest.raises(glb.IncompleteClass, match=re.escape(reason)) as info:
        backend.prepare_many(recs, sm)
    (bad,) = info.value.graphs
    assert match in bad[2][0].detail and bad[2][0].reason == reason
    stays = reason in ("EngineFailure", "TimedOut")  # a rerun in this folder ends in the same way, and the text says so
    assert ("until the folder is removed" in bad[2][0].detail) == stays
    good = [r for r in recs if r.key != bad[1] and r.name != bad[1]]
    assert good and len(backend.prepare_many(good, sm)) == len(good)


def test_translation_errors_and_dying_or_hanging_workers_refuse_one_graph(
    split, tree, glb, stand_in, tmp_path, monkeypatch
):
    """Review findings M3 (a translator refusal refuses its graph, never drops the diagram), B2 (any error of one
    record refuses that graph, never the batch) and M7 (a translation worker that dies, as a crash of native code
    would, or hangs is stopped by the watchdog and refuses its graph): four diagrams of ``H Hdag`` with four different
    faults, the other graphs served with the package's values."""
    sm, store = tree
    _, records = recorded("one_loop.json.gz")
    fields = ("H", "Hdag")
    recs = class_records(sm, store, fields)
    backend = backend_for(glb, tree, stand_in, tmp_path, [fields], records, processes=3, worker_timeout=3)
    original = backend.translate
    faults = {}

    def faulty(record, diagram):
        how = faults.get(record["id"])
        if how == "refusal":
            from hepkit_renorm.extraction import TranslationError

            raise TranslationError("a refusal of the translator")
        if how == "error":
            raise ValueError("predefined tensor f requires three equal adjoint ports")
        if how == "die":
            os._exit(9)
        if how == "hang":
            time.sleep(600)
        return original(record, diagram)

    probe = backend_for(glb, tree, stand_in, tmp_path, [fields], records, name="probe")
    probe.prepare_many(recs, sm)
    keys = sorted((k for k, d in probe.outcomes[fields].items() if d), key=repr)[:4]
    ids = [probe.outcomes[fields][k][0].id for k in keys]
    faults.update(zip(ids, ["refusal", "error", "die", "hang"]))
    monkeypatch.setattr(backend, "translate", faulty)
    with pytest.raises(glb.IncompleteClass) as info:
        backend.prepare_many(recs, sm)
    got = {o.id: o.reason for _, _, os_ in info.value.graphs for o in os_}
    assert got == dict(zip(ids, ["TranslationError", "ValueError", "WorkerDied", "WorkerTimeout"]))
    good = [r for r in recs if r.key not in keys]
    assert good and any(pg.data for pg in backend.prepare_many(good, sm))


def test_a_graph_on_which_the_binary_hangs_or_dies_is_refused_and_a_rerun_makes_it_afresh(
    split, tree, glb, stand_in, tmp_path
):
    """Review finding M7: a graph on which the binary hangs (the stand-in never ends it) is stopped by the watchdog
    (no progress in the journals for ``graph_timeout`` seconds), one on which it dies ends the process; the binary is
    started again for the sets behind, never for these two graphs. Both are refused (``NoRecord``), the others are
    served. A second back-end in the same work directory, with a binary that has got over it, runs these two sets
    afresh and no other one."""
    sm, store = tree
    _, records = recorded("one_loop.json.gz")
    fields = ("H", "Hdag")
    recs = class_records(sm, store, fields)
    probe = backend_for(glb, tree, stand_in, tmp_path, [fields], records, name="probe")
    probe.prepare_many(recs, sm)
    keys = sorted((k for k, d in probe.outcomes[fields].items() if d), key=repr)
    dots = {
        o.id: p
        for o in (probe.outcomes[fields][k][0] for k in keys[:2])
        for p in (probe.workdir / "sets").glob(f"*/dots/{o.id}.dot")
    }
    hang, crash = (dot_key(p.read_text()) for p in dots.values())
    t0 = time.time()
    backend = backend_for(
        glb,
        tree,
        stand_in,
        tmp_path,
        [fields],
        records,
        name="hang",
        behaviour={hang: "hang", crash: "crash"},
        graph_timeout=2,
    )
    with pytest.raises(glb.IncompleteClass) as info:
        backend.prepare_many(recs, sm)
    assert time.time() - t0 < 120
    outcomes = {o.id: o for _, _, os_ in info.value.graphs for o in os_}
    assert sorted((o.status, o.reason) for o in outcomes.values()) == [("failed", "NoRecord")] * 2
    assert set(outcomes) == set(dots) and all("no record" in o.detail for o in outcomes.values())
    assert backend.statistics["stalled"] == 1
    good = [r for r in recs if r.key not in keys[:2]]
    assert good and any(pg.data for pg in backend.prepare_many(good, sm))
    before = len(stand_in.calls())
    again = backend_for(glb, tree, stand_in, tmp_path, [fields], records, name="hang")
    assert len(again.prepare_many(recs, sm)) == len(recs) and not again.incomplete()
    (call,) = stand_in.calls()[before:]
    assert call.count("import graphs") == 2


def test_a_record_of_a_run_that_did_not_finish_is_not_used(split, tree, glb, stand_in, tmp_path):
    """The binary dies between the record of a graph and the last line of the journal: the record is there and complete,
    and nothing says so. Its graph is refused (``NoRecord``) in this run and calculated afresh by the next one, which
    calls the binary for this set alone."""
    sm, store = tree
    _, records = recorded("one_loop_ghost1.json.gz")
    fields = ("B", "gh_B")
    recs = class_records(sm, store, fields)
    victim = min(k for k, r in records.items() if r["id"].startswith("B_gh_B-"))
    backend = backend_for(glb, tree, stand_in, tmp_path, [fields], records, behaviour={victim: "lost"})
    with pytest.raises(glb.IncompleteClass) as info:
        backend.prepare_many(recs, sm)
    ((_, _, outcomes),) = info.value.graphs
    (bad,) = [o for o in outcomes if o.status != "ok"]
    assert (bad.status, bad.reason) == ("failed", "NoRecord") and "did not finish" in bad.detail
    (path,) = (tmp_path / "work" / "sets").glob(f"*/dots/{bad.id}.dot")
    (record,) = [json.loads(x) for x in (path.parents[1] / "records.jsonl").read_text().splitlines()]
    assert (record["id"], record["status"]) == (bad.id, "ok")
    before = len(stand_in.calls())
    again = backend_for(glb, tree, stand_in, tmp_path, [fields], records)
    assert len(again.prepare_many(recs, sm)) == len(recs) and not again.incomplete()
    (call,) = stand_in.calls()[before:]
    assert call.count("import graphs") == 1 and path.parents[1].name in call


def test_the_dot_files_of_a_set_that_runs_are_those_of_this_run(split, tree, glb, stand_in, tmp_path):
    """The run of the test above. Then the graph's DOT file is changed in its factor alone (the id in it stays), and a
    second file is laid beside it. The next run removes both and writes the generated one before it calls the binary: it
    is the one file there, and the stand-in, which knows a graph by its text, serves the value. The DOT files of the
    sets that finished are left alone."""
    sm, store = tree
    _, records = recorded("one_loop_ghost1.json.gz")
    fields = ("B", "gh_B")
    recs = class_records(sm, store, fields)
    victim = min(k for k, r in records.items() if r["id"].startswith("B_gh_B-"))
    first = backend_for(glb, tree, stand_in, tmp_path, [fields], records, behaviour={victim: "lost"})
    with pytest.raises(glb.IncompleteClass, match="NoRecord") as info:
        first.prepare_many(recs, sm)
    (bad,) = [o.id for _, _, some in info.value.graphs for o in some if o.status != "ok"]
    (path,) = (tmp_path / "work" / "sets").glob(f"*/dots/{bad}.dot")
    generated = path.read_text()
    changed, n = re.subn(r'\boverall_factor="([^"]*)"', r'overall_factor="-1*(\1)"', generated)
    assert n == 1 and f'feynkit_name="{bad}"' in changed and dot_key(changed) != dot_key(generated) == victim
    path.write_text(changed)
    path.with_name("another.dot").write_text(changed)
    files = (tmp_path / "work" / "sets").glob("*/dots/*.dot")
    others = {p: p.stat().st_mtime_ns for p in files if p.parent != path.parent}
    again = backend_for(glb, tree, stand_in, tmp_path, [fields], records)
    assert len(again.prepare_many(recs, sm)) == len(recs) and not again.incomplete()
    assert [p.name for p in path.parent.iterdir()] == [path.name]
    assert glb.canonical_dot(path.read_text()) == glb.canonical_dot(generated)
    assert others and {p: p.stat().st_mtime_ns for p in others} == others
    assert f"import graphs {path.parent} " in stand_in.calls()[-1]


def _unfinished(glb, tree, stand_in, tmp_path):
    """The run of :func:`test_a_record_of_a_run_that_did_not_finish_is_not_used`, whose binary dies at one graph: the
    graphs of the class, the kept records and the DOT file of this graph."""
    sm, store = tree
    _, records = recorded("one_loop_ghost1.json.gz")
    fields = ("B", "gh_B")
    recs = class_records(sm, store, fields)
    victim = min(k for k, r in records.items() if r["id"].startswith("B_gh_B-"))
    with pytest.raises(glb.IncompleteClass, match="NoRecord") as info:
        backend_for(glb, tree, stand_in, tmp_path, [fields], records, behaviour={victim: "lost"}).prepare_many(recs, sm)
    (bad,) = [o.id for _, _, some in info.value.graphs for o in some if o.status != "ok"]
    (path,) = (tmp_path / "work" / "sets").glob(f"*/dots/{bad}.dot")
    return recs, records, path


def test_what_lies_beside_the_dot_files_of_a_set_stays(split, tree, glb, stand_in, tmp_path):
    """A note, a file whose whole name is ``.dot`` and a folder with files of its own lie beside the DOT file of a set
    that did not finish: they are there after the next run, which gives the value. The files ``.another.dot``, ``..dot``
    and ``...dot``, which the binary would read, are gone, in every version of Python."""
    recs, records, path = _unfinished(glb, tree, stand_in, tmp_path)
    names = ("notes.txt", ".dot", "more/notes.txt", "more/another.dot")
    kept = [path.parent / name for name in names]
    kept[2].parent.mkdir()
    read = [path.parent / name for name in (".another.dot", "..dot", "...dot")]
    for p in (*kept, *read):
        p.write_text(f"text of {p.name}")
    assert set(glb._left_over(path.parents[1])[1]) == {path, *read}
    again = backend_for(glb, tree, stand_in, tmp_path, [("B", "gh_B")], records)
    assert len(again.prepare_many(recs, tree[0])) == len(recs) and not again.incomplete()
    assert [p.read_text() for p in kept] == [f"text of {p.name}" for p in kept]
    assert {p.name for p in path.parent.iterdir()} == {path.name, "notes.txt", ".dot", "more"}


@pytest.mark.skipif(os.geteuid() == 0, reason="the rights of a folder do not bind this user")
def test_a_set_whose_dot_files_cannot_be_listed_is_refused(split, tree, glb, stand_in, tmp_path):
    """The folder of the DOT files of a set that did not finish may be written and not listed, and under the name of its
    DOT file stands a link to a note elsewhere. The next run refuses the graph by name before anything is removed, and
    the note keeps its text."""
    recs, records, path = _unfinished(glb, tree, stand_in, tmp_path)
    note = tmp_path / "note.txt"
    note.write_text("text")
    path.unlink()
    path.symlink_to(note)
    files = {p: p.read_bytes() for p in path.parents[1].iterdir() if p.is_file()}
    path.parent.chmod(0o300)
    try:
        with pytest.raises(glb.IncompleteClass, match="SetRefused.*cannot be listed"):
            backend_for(glb, tree, stand_in, tmp_path, [("B", "gh_B")], records).prepare_many(recs, tree[0])
    finally:
        path.parent.chmod(0o700)
    assert note.read_text() == "text" and path.is_symlink()
    assert len(files) == 2 and {p: p.read_bytes() for p in files} == files


def test_a_second_run_in_a_work_folder_is_refused(split, tree, glb, stand_in, tmp_path, monkeypatch):
    """Somebody else holds the lock of a work folder with a set that did not finish: the run is refused before it
    changes a set or starts a run of one. When the lock is free the same run gives the values, and the binary holds the
    lock."""
    recs, records, path = _unfinished(glb, tree, stand_in, tmp_path)
    sets, held, original = path.parents[2], [], glb.run_gammaloop
    files = {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in sets.rglob("*") if p.is_file()}
    calls = len(stand_in.calls())
    with open(sets / "lock", "r+") as other:
        fcntl.flock(other, fcntl.LOCK_EX)
        with pytest.raises(glb.GammaLoopError, match="another run works in this folder.*No set was changed"):
            backend_for(glb, tree, stand_in, tmp_path, [("B", "gh_B")], records).prepare_many(recs, tree[0])
    assert {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in sets.rglob("*") if p.is_file()} == files
    assert len(files) > 3 and len(stand_in.calls()) == calls

    def run(*args, pass_fds=(), **kw):
        held.extend(os.fstat(fd).st_ino for fd in pass_fds)
        return original(*args, pass_fds=pass_fds, **kw)

    monkeypatch.setattr(glb, "run_gammaloop", run)
    again = backend_for(glb, tree, stand_in, tmp_path, [("B", "gh_B")], records)
    assert len(again.prepare_many(recs, tree[0])) == len(recs) and not again.incomplete()
    assert held == [(sets / "lock").stat().st_ino]


def test_a_binary_that_a_run_left_behind_keeps_the_lock(glb, tmp_path):
    """A binary that has started another process and ends: this process holds the lock of the folder until its own end,
    though the run has given it back. Where no lock can be made, a note says so and nothing is held."""
    sets, go, notes = tmp_path / "sets", tmp_path / "go", []
    binary = tmp_path / "gammaloop"
    binary.write_text(f'#!/bin/sh\n(while [ ! -e "{go}" ]; do sleep 0.1; done) &\nexit 0\n')
    binary.chmod(0o755)
    try:
        with glb._folder_lock(sets, notes.append) as lock:
            assert glb.run_gammaloop(binary, tmp_path / "state", [], tmp_path / "log", timeout=60, pass_fds=lock) == 0
        with pytest.raises(glb.GammaLoopError, match="that one has left behind"), glb._folder_lock(sets, notes.append):
            pass
    finally:
        go.touch()
    end = time.monotonic() + 60
    while True:
        try:
            with glb._folder_lock(sets, notes.append) as lock:
                assert len(lock) == 1
            break
        except glb.GammaLoopError:
            assert time.monotonic() < end, "the lock is still held after the end of the process"
            time.sleep(0.1)
    assert notes == [] and (sets / "lock").read_bytes() == b""
    (tmp_path / "other" / "lock").mkdir(parents=True)
    with glb._folder_lock(tmp_path / "other", notes.append) as lock:
        assert lock == () and len(notes) == 1 and "is not locked against a second run" in notes[0]


@pytest.mark.parametrize("what", ["linked dots", "linked set", "dots is a file", "a DOT entry is a folder"])
def test_a_set_whose_folder_is_no_plain_folder_is_refused(what, split, tree, glb, stand_in, tmp_path):
    """The set that did not finish has a folder that no run makes: the next run refuses its graph by name, calculates
    nothing and removes nothing, neither in the folder of the set nor in the one that a link points to."""
    recs, records, path = _unfinished(glb, tree, stand_in, tmp_path)
    dots, elsewhere = path.parent, tmp_path / "elsewhere"
    if what.startswith("linked"):
        folder = dots if what == "linked dots" else dots.parent
        folder.rename(elsewhere)
        folder.symlink_to(elsewhere)
    elif what == "dots is a file":
        path.unlink()
        dots.rmdir()
        dots.write_text("text")
    else:
        (dots / "another.dot").mkdir()
        (dots / "another.dot" / "notes.txt").write_text("text")
    places = [p for p in (dots.parent, dots, elsewhere) if p.exists()]
    files = {p: p.read_bytes() for place in places for p in [place, *place.rglob("*")] if p.is_file()}
    calls = len(stand_in.calls())
    with pytest.raises(glb.IncompleteClass, match="SetRefused") as info:
        backend_for(glb, tree, stand_in, tmp_path, [("B", "gh_B")], records).prepare_many(recs, tree[0])
    ((_, _, outcomes),) = info.value.graphs
    (bad,) = [o for o in outcomes if o.status != "ok"]
    assert (bad.status, bad.reason) == ("rejected", "SetRefused") and "folder" in bad.detail
    assert {"records.jsonl", "records.jsonl.journal"} <= {p.name for p in files} and len(files) >= 3
    assert {p: p.read_bytes() for p in files} == files and len(stand_in.calls()) == calls


@pytest.mark.parametrize(
    "line, why",
    [
        (b"[]\n", "no JSON object"),
        (b'{"event": \n', "no JSON object"),
        (b'{"event": "stopped", "reason": "failed", "void": true, "id": null}\n', "no name of a graph"),
        (b'{"event": "stopped", "reason": "wall limit", "void": true}\n', "no name of a graph"),
    ],
)
def test_a_journal_that_cannot_be_read_is_not_taken_for_an_interruption(
    line, why, split, tree, glb, stand_in, tmp_path
):
    """The run of :func:`test_a_record_of_a_run_that_did_not_finish_is_not_used`, and in the place of the line that is
    not there a whole line that is no JSON object, or a stop that does not name its graph: a rerun refuses the graph by
    name, calculates nothing and leaves both files as they are."""
    sm, store = tree
    _, records = recorded("one_loop_ghost1.json.gz")
    fields = ("B", "gh_B")
    recs = class_records(sm, store, fields)
    victim = min(k for k, r in records.items() if r["id"].startswith("B_gh_B-"))
    with pytest.raises(glb.IncompleteClass, match="NoRecord"):
        backend_for(glb, tree, stand_in, tmp_path, [fields], records, behaviour={victim: "lost"}).prepare_many(recs, sm)
    (journal,) = [
        p for p in (tmp_path / "work" / "sets").glob("*/records.jsonl.journal") if b"finished" not in p.read_bytes()
    ]
    with open(journal, "ab") as f:
        f.write(line)
    files = {p: p.read_bytes() for p in (journal, journal.with_name("records.jsonl"))}
    calls = len(stand_in.calls())
    with pytest.raises(glb.IncompleteClass, match="SetRefused") as info:
        backend_for(glb, tree, stand_in, tmp_path, [fields], records).prepare_many(recs, sm)
    ((_, _, outcomes),) = info.value.graphs
    (bad,) = [o for o in outcomes if o.status != "ok"]
    assert (bad.status, bad.reason) == ("rejected", "SetRefused") and why in bad.detail
    assert all(files.values()) and {p: p.read_bytes() for p in files} == files and len(stand_in.calls()) == calls


def without_constants(records: dict) -> dict:
    """``records`` with the seven of ``B gh_B`` without the key of the constant, which all of them hold."""
    out = dict(records)
    for key, r in records.items():
        if r["id"].startswith("B_gh_B-"):
            out[key] = {**r, "keys": [x for x in r["keys"] if x["k"] != 0]}
    assert sum(len(out[k]["keys"]) == len(r["keys"]) - 1 for k, r in records.items()) == 7
    return out


def test_changed_records_are_refused_and_a_finished_sparse_zero_is_served(split, tree, glb, stand_in, tmp_path):
    """The seven records of ``B gh_B`` hold a constant, and each certifies it as complete. Without its key a constant is
    zero under that certificate. When the lines are changed so behind a finished run, the class is refused by name, the
    binary is not called and the files stay as they are. When the run itself writes the same lines, they are a complete
    record of a constant that is zero, and it is served: nobody asks for a key that says zero."""
    from hepkit_renorm.class_results import ClassComputer
    from hepkit_renorm.fingerprint import Fingerprinter

    sm, store = tree
    _, records = recorded("one_loop_ghost1.json.gz")
    fields = ("B", "gh_B")
    recs = class_records(sm, store, fields)
    fp = Fingerprinter(sm, seed=7)

    def finite_part(backend):
        computer = ClassComputer(sm, store, 1, backend=backend)
        return computer.laurent(fields, fp, computer.samples(fp, fields, 2, salt=1, physical=True)).N1

    assert finite_part(backend_for(glb, tree, stand_in, tmp_path, [fields], records, name="found")).any()
    changed = {}
    for path in sorted((tmp_path / "found" / "sets").glob("*/records.jsonl")):
        record = json.loads(path.read_text())
        record["keys"] = [x for x in record["keys"] if x["k"] != 0]
        path.write_text(json.dumps(record, sort_keys=True) + "\n")
        changed[path] = path.read_bytes()
    calls = len(stand_in.calls())
    with pytest.raises(glb.IncompleteClass, match="SetRefused") as info:
        backend_for(glb, tree, stand_in, tmp_path, [fields], records, name="found").prepare_many(recs, sm)
    outcomes = [o for _, _, some in info.value.graphs for o in some]
    assert len(outcomes) == len(changed) == 7
    assert {(o.status, o.reason) for o in outcomes} == {("rejected", "SetRefused")}
    assert all("the journal says" in o.detail for o in outcomes) and len(stand_in.calls()) == calls
    assert {path: path.read_bytes() for path in changed} == changed
    sparse = backend_for(glb, tree, stand_in, tmp_path, [fields], without_constants(records), name="sparse")
    assert not finite_part(sparse).any() and not sparse.incomplete()


def test_the_constant_of_a_graph_with_a_ghost_needs_its_certificate(split, tree, glb, stand_in, tmp_path):
    """A graph of ghost number one is served only when its record certifies the constant: ``incomplete`` (a part of the
    constant was left out), ``not_requested`` (poles only), a group of constants that the record holds back, a key with
    a power of a tag and a constant under the certificate ``zero_convergent_root`` are each refused by name; the other
    graphs of ``B gh_B`` are served."""
    sm, store = tree
    _, records = recorded("one_loop_ghost1.json.gz")
    fields = ("B", "gh_B")
    recs = class_records(sm, store, fields)
    victim = next(
        k for k, r in sorted(records.items()) if r["id"].startswith("B_gh_B-") and any(x["k"] == 0 for x in r["keys"])
    )
    group = {"key": 0, "coefficient": "1", "value": "1"}
    tagged = [{**x, "r": 1} for x in records[victim]["keys"]]
    for n, (change, match) in enumerate(
        (
            ({"constant": "incomplete"}, "constant 'incomplete' of a graph of ghost number 1"),
            ({"constant": "not_requested"}, "constant 'not_requested' of a graph of ghost number 1"),
            ({"constant": None}, "constant None of a graph of ghost number 1"),
            ({"constant_flagged_groups": "flagged_all_resolved"}, "'flagged_all_resolved', 0 retained"),
            ({"retained_constant_groups": [group]}, "'no_flagged_group', 1 retained"),
            ({"keys": tagged}, "is not one of a record of the form bmhv_direct/1"),
            ({"constant": "zero_convergent_root"}, "is not one of a record of the form bmhv_direct/1"),
        )
    ):
        changed = {**records, victim: {**records[victim], **change}}
        backend = backend_for(glb, tree, stand_in, tmp_path, [fields], changed, name=f"changed{n}")
        with pytest.raises(glb.IncompleteClass, match="RecordError") as info:
            backend.prepare_many(recs, sm)
        ((_, name, outcomes),) = info.value.graphs
        (bad,) = [o for o in outcomes if o.status != "ok"]
        assert match in bad.detail, (change, bad.detail)
        good = [r for r in recs if (r.name or str(r.key)) != name]
        assert good and any(pg.data for pg in backend.prepare_many(good, sm))


def run_sets(glb, stand_in, tmp_path, sets):
    """The loop over processes on ``sets``: ``{label: {graph: "ok", "refused" or "crash"}}``, graphs without content that
    only the stand-in knows (no generation, so no HepKIT). Returns the statuses of the records, the graphs that were
    started, one entry per start, and the number of processes."""
    root, records, behaviour = tmp_path / "sets", {}, {}
    for label, graphs in sets.items():
        (root / label / "dots").mkdir(parents=True)
        for name, end in graphs.items():
            text = f'digraph {{ feynkit_name="{name}"; what="{label} {name}" }}'
            (root / label / "dots" / f"{name}.dot").write_text(text)
            if end == "crash":
                behaviour[dot_key(text)] = end
            else:
                records[dot_key(text)] = {"status": end}
    stand_in.serve(records, behaviour=behaviour)
    backend = glb.GammaLoopBackend.__new__(glb.GammaLoopBackend)
    vars(backend).update(
        workdir=tmp_path / "work",
        binary=stand_in.binary,
        model_path="model.json",
        loop_momentum_rule=None,
        wall_limit=None,
        wall_limits={},
        graph_timeout=600.0,
        statistics={"launches": 0, "stalled": 0},
        _set_class=dict.fromkeys(sets, ("H", "Hdag")),
    )
    backend._run_chunk([(label, list(graphs)) for label, graphs in sets.items()], root, tmp_path / "settings.toml")
    statuses, started = {}, []
    for label in sets:
        path = root / label / "records.jsonl"
        lines = [json.loads(x) for x in path.read_text().splitlines()] if path.exists() else []
        statuses[label] = {x["id"]: x["status"] for x in lines}
        assert len(statuses[label]) == len(lines), "one record for each graph"
        journal = Path(f"{path}.journal")
        events = [json.loads(x) for x in journal.read_text().splitlines()] if journal.exists() else []
        started += [(label, x["id"]) for x in events if x["event"] == "started"]
    assert backend.statistics["launches"] == len(stand_in.calls())
    return statuses, started, len(stand_in.calls())


def test_a_graph_that_kills_the_binary_is_started_once(glb, stand_in, tmp_path):
    """Three sets of one graph, and each graph kills the binary: one process for each, no graph started twice, no
    record. The loop ends by itself: every process begins a set, and a set that was begun is not begun again."""
    sets = {name: {f"g_{name}": "crash"} for name in "abc"}
    statuses, started, launches = run_sets(glb, stand_in, tmp_path, sets)
    assert statuses == {"a": {}, "b": {}, "c": {}}
    assert (started, launches) == ([("a", "g_a"), ("b", "g_b"), ("c", "g_c")], 3)


@pytest.mark.parametrize("bad", ["a", "b", "c"])
@pytest.mark.parametrize("end", ["refused", "crash"])
def test_the_sets_behind_a_graph_without_a_value_get_theirs(end, bad, glb, stand_in, tmp_path):
    """Three sets of one graph in one process, one graph refused or fatal. The process ends there and a second one makes
    the sets behind it; when it was the last set nothing is left to do. No graph is started twice."""
    sets = {name: {f"g_{name}": end if name == bad else "ok"} for name in "abc"}
    statuses, started, launches = run_sets(glb, stand_in, tmp_path, sets)
    assert statuses == {**sets, bad: {} if end == "crash" else sets[bad]}
    assert (started, launches) == ([(name, f"g_{name}") for name in "abc"], 1 if bad == "c" else 2)


def test_a_binary_that_begins_no_set_is_not_started_again(glb, stand_in, tmp_path):
    """A binary that ends before its first set (the run card's settings or model refused, say) is started once."""
    stand_in.binary.write_text("#!/bin/sh\nexit 1\n")
    stand_in.binary.chmod(0o755)
    backend = glb.GammaLoopBackend.__new__(glb.GammaLoopBackend)
    vars(backend).update(
        workdir=tmp_path / "work",
        binary=stand_in.binary,
        model_path="model.json",
        loop_momentum_rule=None,
        wall_limit=None,
        wall_limits={},
        graph_timeout=600.0,
        statistics={"launches": 0, "stalled": 0},
        _set_class={"a": ("H", "Hdag"), "b": ("H", "Hdag")},
    )
    backend._run_chunk([("a", ["g_a"]), ("b", ["g_b"])], tmp_path / "sets", tmp_path / "settings.toml")
    assert backend.statistics["launches"] == 1


def test_a_rerun_does_not_depend_on_the_number_of_processes(split, tree, glb, stand_in, tmp_path):
    """Graph sets live in ``<workdir>/sets/<label>`` named by their ids only. A run with three
    processes, then a run with one process in the same work directory: no binary call, the same values; a set that was
    begun and has no record and no last line in its journal (as a binary that was killed leaves it) is the only one run
    again, afresh, by a run with two processes."""
    from hepkit_renorm.fingerprint import Fingerprinter

    sm, store = tree
    _, records = recorded("one_loop.json.gz")
    classes = [("H", "Hdag"), ("G", "Q", "Qbar")]
    fp = Fingerprinter(sm, dimension=6, seed=3)

    def values(backend):
        out = {}
        for fields in classes:
            recs = class_records(sm, store, fields)
            smp = fp.samples(list(fields), 2)
            for pg in backend.prepare_many(recs, sm):
                lau = backend.evaluate(pg, fp, smp)
                out[(fields, pg.graph.key)] = {rk: lau.coefficient(*rk).tolist() for rk in lau.coefficients}
        return out

    first = backend_for(glb, tree, stand_in, tmp_path, classes, records, processes=3)
    v1 = values(first)
    calls = len(stand_in.calls())
    assert calls == 3 and first.statistics["chunks"] == 3
    assert len(list((tmp_path / "work" / "sets").glob("*/dots"))) == first.statistics["diagrams"]  # one graph in each
    again = backend_for(glb, tree, stand_in, tmp_path, classes, records, processes=1)
    assert values(again) == v1 and len(stand_in.calls()) == calls
    path = sorted((tmp_path / "work" / "sets").glob("*/records.jsonl"))[0]
    path.write_text("")
    journal = Path(f"{path}.journal")
    journal.write_text("".join(journal.read_text().splitlines(keepends=True)[:-2]))  # neither "done" nor "finished"
    third = backend_for(glb, tree, stand_in, tmp_path, classes, records, processes=2)
    assert values(third) == v1
    new = stand_in.calls()[calls:]
    assert len(new) == 1 and new[0].count("import graphs") == 1 and path.parent.name in new[0]


def test_a_cached_value_is_not_taken_under_another_gammaloop_id(split, tree, glb, stand_in, tmp_path):
    """Gate item (iv): the cache identity holds the binary's ``GAMMALOOP_ID`` (and the written model and settings):
    a value put under one id is a miss under another, a hit under the same."""
    from hepkit_renorm.class_results import ClassComputer, ResultCache
    from hepkit_renorm.fingerprint import Fingerprinter

    sm, store = tree
    _, records = recorded("one_loop.json.gz")
    fields = ("H", "Hdag")
    fp = Fingerprinter(sm, dimension=6, seed=3)
    cache = ResultCache(tmp_path / "cache")
    a = backend_for(glb, tree, stand_in, tmp_path, [fields], records, name="a", gammaloop_id="id-A")
    computer = ClassComputer(sm, store, 1, backend=a)
    _, recs = computer.records(fields)
    smp = computer.samples(fp, fields, 2)
    values = [(pg.graph, a.evaluate(pg, fp, smp)) for pg in a.prepare_many(recs, sm)]
    graph, lau = next((g, v) for g, v in values if any(np.any(c) for c in v.coefficients.values()))
    key_a = ResultCache.key(graph, a, fp, smp)
    cache.put(key_a, lau, graph.name)
    b = backend_for(glb, tree, stand_in, tmp_path, [fields], records, name="b", gammaloop_id="id-B")
    assert a.gammaloop_id == "id-A" and b.gammaloop_id == "id-B" and "id-A" in a.cache_id and "id-B" in b.cache_id
    assert glb.SETTINGS and a.settings_sha256[:8] in a.cache_id
    key_b = ResultCache.key(graph, b, fp, smp)
    assert key_a != key_b and cache.get(key_b, fp, smp.n) is None
    hit = cache.get(key_a, fp, smp.n)
    assert hit is not None
    assert all(np.array_equal(hit.coefficient(*rk), lau.coefficient(*rk)) for rk in lau.coefficients)
    again = b.evaluate(b.prepare(graph, sm), fp, smp)  # the same records under the other id: the same value
    assert all(np.array_equal(again.coefficient(*rk), lau.coefficient(*rk)) for rk in lau.coefficients)


OK_LINES = [{"id": name, "status": "ok"} for name in "ab"]
"""The records of the sets of :func:`test_a_set_is_judged_by_its_journal`, which judges nothing else in a record."""


DOTS = {name: f'digraph {{ feynkit_name="{name}"; num_interface="[1,2]" }}' for name in "ab"}
"""The generated texts of the two graphs of these sets."""


def _started(name: str, text: str) -> dict:
    return {"event": "started", "id": name, "graph_file_sha256": hashlib.sha256(text.encode()).hexdigest()}


def _write_dots(folder: Path) -> None:
    (folder / "dots").mkdir()
    for name, text in DOTS.items():
        (folder / "dots" / f"{name}.dot").write_text(text)


def _journal(records: bytes, *middle, begin=None, end=None) -> list[dict]:
    """The journal of a finished run of the graphs ``a`` and ``b`` over the bytes ``records``; ``begin`` and ``end``
    change its first and last line."""
    last = {"event": "finished", "ok": 2, "failed": 0, "refused": 0, "skipped": 0}
    last |= {"records_sha256": hashlib.sha256(records).hexdigest(), "records_bytes": len(records)}
    first = {"event": "begin", "graphs": 2, "lorentz_scheme": "bmhv_direct"}
    return [first | (begin or {}), *(_started(*graph) for graph in DOTS.items()), *middle, last | (end or {})]


def _lines(objects) -> bytes:
    return "".join(x if isinstance(x, str) else json.dumps(x) + "\n" for x in objects).encode()


STOP = {"event": "stopped", "reason": "refused", "void": True, "id": "b", "status": "refused"}
UNNAMED = {name: said for name, said in STOP.items() if name != "id"}
REFUSED = [OK_LINES[0], {"id": "b", "status": "refused", "refusal": "SplitLimit"}]
TIMED_OUT = [OK_LINES[0], {"id": "b", "status": "timed_out"}]
NO_END = {"event": "done", "id": "b"}
SETS = {  # name: (records, what the journal says over them, state, text)
    "finished": (OK_LINES, {}, "finished", ""),
    "stopped at a refusal": (REFUSED, {"end": STOP}, "stopped", ""),
    "stopped by the wall limit": (
        TIMED_OUT,
        {"end": {**STOP, "reason": "wall limit", "records_sha256": None, "records_bytes": None}},
        "stopped",
        "",
    ),
    "no last line": (OK_LINES, {"end": NO_END}, "unfinished", "did not finish"),
    "no last line and no JSON": (OK_LINES, {"middle": ["{\n"], "end": NO_END}, "refused", "no JSON object"),
    "no last line and a list": (OK_LINES, {"middle": ["[]\n"], "end": NO_END}, "refused", "no JSON object"),
    "void without a graph": (OK_LINES, {"end": {**STOP, "reason": "error", "id": None}}, "unfinished", "ended void"),
    "a panic outside of a graph": (OK_LINES, {"end": {**UNNAMED, "reason": "panic"}}, "unfinished", "ended void"),
    "an error outside of a graph": (
        OK_LINES,
        {"end": {**UNNAMED, "reason": "error", "error": "no model of this name"}},
        "unfinished",
        "('error') and at no graph: no model of this name",
    ),
    "a refusal at null": (REFUSED, {"end": {**STOP, "id": None}}, "refused", "no name of a graph"),
    "a refusal at no graph": (REFUSED, {"end": UNNAMED}, "refused", "no name of a graph"),
    "a wall limit at null": (
        TIMED_OUT,
        {"end": {**STOP, "reason": "wall limit", "id": None}},
        "refused",
        "no name of a graph",
    ),
    "a wall limit at no graph": (TIMED_OUT, {"end": {**UNNAMED, "reason": "wall limit"}}, "refused", "no name of"),
    "finished and void": (OK_LINES, {"end": {"void": True}}, "refused", "ends with 'finished' and void True"),
    "a stop that is not void": (REFUSED, {"end": {**STOP, "void": False}}, "refused", "and void False"),
    "a stop at a value": (OK_LINES, {"end": {**STOP, "status": "ok"}}, "refused", "does not say so"),
    "a stop at another graph": (REFUSED, {"end": {**STOP, "id": "a"}}, "refused", "does not say so"),
    "a stop at a list": (REFUSED, {"end": {**STOP, "id": ["b"]}}, "refused", "no name of a graph"),
    "a stop at a number": (REFUSED, {"end": {**STOP, "id": 1}}, "refused", "no name of a graph"),
    "a line behind the end": (OK_LINES, {"middle": [_journal(_lines(OK_LINES))[-1]]}, "refused", "a line behind"),
    "a journal line that is no JSON": (OK_LINES, {"middle": ["{\n"]}, "refused", "no JSON object"),
    "the other method": (OK_LINES, {"begin": {"lorentz_scheme": "bmhv"}}, "refused", "the method bmhv_direct"),
    "another number of graphs": (OK_LINES, {"begin": {"graphs": 3}}, "refused", "one of 3 graphs"),
    "no digest": (OK_LINES, {"end": {"records_sha256": None}}, "refused", "of sha256 None"),
    "another length": (OK_LINES, {"end": {"records_bytes": 7}}, "refused", "7 bytes"),
    "a record twice": ([OK_LINES[0]] * 2, {}, "refused", "a graph twice"),
    "a record of no graph of the set": ([OK_LINES[0], {"id": "c", "status": "ok"}], {}, "refused", "not of this set"),
    "a record without a name": ([OK_LINES[0], {"status": "ok"}], {}, "refused", "not of this set"),
    "a record too few": (OK_LINES[:1], {}, "refused", "1 records for 2 graphs"),
    "a record that is no JSON": ([*OK_LINES, "[]\n"], {}, "refused", "no JSON object"),
    "a record that is cut": ([*OK_LINES, "{"], {}, "refused", "no JSON object"),
    "a finished run with a failure": (OK_LINES, {"end": {"ok": 1, "failed": 1}}, "refused", "= (1, 1, 0, 0)"),
    "a finished run with a refusal": (REFUSED, {}, "refused", "a record that is not ok"),
}


@pytest.mark.parametrize("name", SETS)
def test_a_set_is_judged_by_its_journal(glb, tmp_path, name):
    """:func:`~hepkit_renorm.gammaloop_backend.read_set`: records are used only when the last line of the journal says
    that the run finished and binds the bytes that are read; a run that stopped at a graph gives that graph's record
    alone; a run without an end gives none, and files that do not fit are refused with the reason."""
    records, said, state, why = SETS[name]
    data = _lines(records)
    path = tmp_path / "records.jsonl"
    path.write_bytes(data)
    Path(f"{path}.journal").write_bytes(
        _lines(_journal(data, *said.get("middle", ()), begin=said.get("begin"), end=said.get("end")))
    )
    _write_dots(tmp_path)
    held = glb.read_set(path, DOTS)
    assert (held.state, sorted(held.records)) == (state, {"finished": ["a", "b"], "stopped": ["b"]}.get(state, []))
    assert why in held.why and bool(held.why) == (state in ("unfinished", "refused"))


def test_a_long_error_does_not_hide_the_folder(glb):
    """What :class:`IncompleteClass` prints of a graph ends after 1,500 letters. Behind an error text that is longer,
    the folder of the set and what to do are still there."""
    long, where = "x" * 5000, "set /work/sets/s1"
    failed = glb.GraphSet("stopped", {"a": {"id": "a", "status": "failed", "error": long}})
    for held, how in (
        (failed, "until the folder is removed"),
        (glb.GraphSet("unfinished", {}, long), "no record of a finished run"),
        (glb.GraphSet("refused", {}, long), "when the folder is gone"),
    ):
        told = glb._outcome("a", held, None, where).describe()
        assert where in told and how in told and told.endswith("xxx") and len(told) < 1700


def test_a_set_whose_bytes_changed_or_that_has_no_journal(glb, tmp_path):
    """The table of the test above has the journal over the bytes that are read; here the bytes change after it, by one
    letter and by a line, and the journal goes."""
    path, ids = tmp_path / "records.jsonl", DOTS
    _write_dots(tmp_path)
    data = _lines(OK_LINES)
    journal = Path(f"{path}.journal")
    assert glb.read_set(path, ids).state == "unfinished"
    path.write_bytes(data)
    assert glb.read_set(path, ids).why == "a records file without its journal"
    *begun, end = _lines(_journal(data, NO_END)).splitlines(keepends=True)
    for cut in (b"", end[:9], end[:-1]):  # a run that was interrupted, also in its last line
        journal.write_bytes(b"".join(begun) + cut)
        assert "did not finish" in glb.read_set(path, ids).why and glb.read_set(path, ids).state == "unfinished"
    journal.write_bytes(_lines(_journal(data)))
    assert glb.read_set(path, ids).state == "finished"
    assert glb.read_set(path, {"a": DOTS["a"]}).state == "refused"
    for changed in (data.replace(b'"b"', b'"a"'), data.replace(b'"ok"', b'"oK"'), data + b"\n", data[:-1], b""):
        path.write_bytes(changed)
        held = glb.read_set(path, ids)
        assert held.state == "refused" and "the journal says" in held.why, changed
    path.unlink()
    assert "the journal says" in glb.read_set(path, ids).why


def test_a_record_counts_only_for_the_text_that_was_generated(glb, tmp_path):
    """The program has read another file than the one that lies there, or the one that lies there is not the generated
    graph: the set is refused with the file and the reason. The order of a ``num_interface`` list does not matter: the
    generator writes another one in each run."""
    path, file = tmp_path / "records.jsonl", tmp_path / "dots" / "b.dot"
    _write_dots(tmp_path)
    changed, turned = DOTS["b"].replace("digraph", "digraph changed"), DOTS["b"].replace("1,2", "2,1")

    def held(records, *read, end=None):
        """``read`` is what the program says it has read for ``b``; ``a`` is as it was generated."""
        data = _lines(records)
        begin, *_, last = _journal(data, end=end)
        path.write_bytes(data)
        started = [_started("a", DOTS["a"]), *read]
        Path(f"{path}.journal").write_bytes(_lines([begin, *started, last]))
        return glb.read_set(path, DOTS)

    right, other = _started("b", DOTS["b"]), _started("b", changed)
    for records, end, state in ((OK_LINES, None, "finished"), (REFUSED, STOP, "stopped")):
        file.write_text(DOTS["b"])
        assert held(records, right, end=end).state == state
        nothing = {"event": "started", "id": "b"}
        another, none = "has read another file, or one without a digest", "the journal has no digest"
        for why, *read in (
            (another, other),
            (another, right, other),
            (another, right, nothing),
            (none,),
            (none, nothing),
            (none, nothing | {"graph_file_sha256": [1]}),
        ):
            found = held(records, *read, end=end)
            assert found.state == "refused" and not found.records, read
            assert why in found.why and str(file) in found.why
        file.write_text(turned)
        assert held(records, _started("b", turned), end=end).state == state
        assert "has read another file" in held(records, right, end=end).why
        no_lists = (DOTS["b"].replace("[1,2]", text) for text in ("[1,", "null", "[1,{}]"))
        for text in (changed, *no_lists):  # changed before the program has read it
            file.write_text(text)
            found = held(records, _started("b", text), end=end)
            assert found.state == "refused" and "was changed" in found.why and str(file) in found.why
        file.write_bytes(b"\xff")
        assert "was changed" in held(records, right, end=end).why
        file.unlink()
        assert "cannot be read" in held(records, right, end=end).why


def test_a_graph_file_that_is_changed_while_the_program_runs_gives_no_value(
    split, tree, glb, stand_in, tmp_path, monkeypatch
):
    """Between the writing of the DOT files and the program one of them is changed in its factor. The stand-in has a value
    for the changed text too: the graph is refused, and the message names the file. When the folder of the set is gone,
    the next run gives the value."""
    sm, store = tree
    _, records = recorded("one_loop_ghost1.json.gz")
    fields = ("B", "gh_B")
    recs = class_records(sm, store, fields)
    victim = min(k for k, r in records.items() if r["id"].startswith("B_gh_B-"))
    run, touched = glb.GammaLoopBackend._run_chunk, []

    def change(self, chunk, root, *rest):
        for path in root.glob("*/dots/*.dot"):
            if not touched and dot_key(path.read_text()) == victim:
                text, n = re.subn(r'\boverall_factor="([^"]*)"', r'overall_factor="2*(\1)"', path.read_text())
                assert n == 1
                path.write_text(text)
                stand_in.serve({**records, dot_key(text): records[victim]})
                touched.append(path)
        return run(self, chunk, root, *rest)

    monkeypatch.setattr(glb.GammaLoopBackend, "_run_chunk", change)
    backend = backend_for(glb, tree, stand_in, tmp_path, [fields], records)
    with pytest.raises(glb.IncompleteClass, match="SetRefused") as info:
        backend.prepare_many(recs, sm)
    (path,) = touched
    ((_, _, outcomes),) = info.value.graphs
    assert any(str(path) in o.detail and "was changed" in o.detail for o in outcomes)
    again = backend_for(glb, tree, stand_in, tmp_path, [fields], records)
    with pytest.raises(glb.IncompleteClass, match="SetRefused"):
        again.prepare_many(recs, sm)
    shutil.rmtree(path.parents[1])
    again = backend_for(glb, tree, stand_in, tmp_path, [fields], records)
    assert len(again.prepare_many(recs, sm)) == len(recs) and not again.incomplete()


def test_record_problem(glb):
    from hepkit_renorm.gammaloop_backend import record_problem

    checks = dict.fromkeys(glb.CHECK_FLAGS, False)
    ok = dict(_BASE, id="a", status="ok", gammaloop_id="X", loops=1, keys=[], legs=[], checks=checks, **CERTIFIED)
    assert record_problem(ok, "X", 1, 1) is None
    assert record_problem(dict(ok, constant="zero_convergent_root"), "X", 1, 1) is None
    assert "of binary 'X', not 'Y'" in record_problem(ok, "Y", 1, 1)
    assert "schema" in record_problem(dict(ok, schema="other"), "X", 1, 1)
    assert "ghost number 0" in record_problem(ok, "X", 1, 0)
    assert record_problem(dict(ok, constant="not_requested"), "X", 1, 0) is None
    refused = dict(_BASE, id="a", status="refused", refusal="SplitLimit", gammaloop_id="X", loops=1)
    assert record_problem(refused, "X", 1, 1) is None
    without = {k: v for k, v in ok.items() if k != "depth_margin"}
    assert "run field depth_margin = None" in record_problem(without, "X", 1, 1)
    for clean in (None, False, "true", 1):
        problem = record_problem(dict(ok, coloured_elements_clean=clean), "X", 1, 1)
        assert f"coloured_elements_clean {clean!r}" in problem
    del ok["coloured_elements_clean"]
    assert "coloured_elements_clean None" in record_problem(ok, "X", 1, 1)


def test_direct_keys_name_the_poles_and_the_constant(glb):
    """``k >= 1`` is the pole ``c[0, k]``, ``k = 0`` the constant ``c[1, 1]``; a missing constant stays missing (zero
    under the certificate ``complete``). A power is a whole number and not above the number of loops, and the
    certificate ``zero_convergent_root`` has no key at all."""
    from hepkit_renorm.extraction import RecordError

    def record(*keys, constant="complete"):
        keys = [{"r": r, "k": k, "value": v} for r, k, v in keys]
        return {"id": "a", "loops": 2, "constant": constant, "keys": keys}

    assert glb.direct_keys(record((0, 1, "x"), (0, 0, "y"))) == {(0, 1): "x", (1, 1): "y"}
    assert glb.direct_keys(record((0, 2, "x"))) == {(0, 2): "x"}
    assert glb.direct_keys(record((0, 1, "x"), constant="not_requested")) == {(0, 1): "x"}
    assert glb.direct_keys(record(constant="zero_convergent_root")) == {}
    for bad in (
        record((1, 1, "x")),
        record((0, -1, "x")),
        record((0, 3, "x")),
        record((0, 1, "x"), (0, 1, "y")),
        record((0, 0, "x"), constant="zero_convergent_root"),
        record((0, 1, "x"), constant="zero_convergent_root"),
        record((0.5, 1, "x")),
        record((0, 1.5, "x")),
        record((0, 1.0, "x")),
        record((0, "1", "x")),
        record((0, True, "x")),
        record((0, None, "x")),
        record((0, 0, "x"), constant="not_requested"),
    ):
        with pytest.raises(RecordError, match="is not one of a record of the form"):
            glb.direct_keys(bad)


def test_watched_map_contains_errors_deaths_and_hangs(glb):
    """The watchdog of the worker processes (:func:`watched_map`): an exception, a dying worker and a hanging job are
    each that job's outcome; the other jobs end normally, in order."""

    def job(x):
        if x == "error":
            raise KeyError("k")
        if x == "die":
            os._exit(4)
        if x == "hang":
            time.sleep(600)
        return x * 2

    t0 = time.time()
    out = glb.watched_map(job, ["a", "error", "die", "b", "hang", "c"], 2, 3)
    assert time.time() - t0 < 60
    assert [s for s, _ in out] == ["ok", "error", "died", "ok", "timeout", "ok"]
    assert out[0][1] == "aa" and out[5][1] == "cc" and out[1][1].startswith("KeyError") and "exit code 4" in out[2][1]


def test_registration_factory_and_refusals(glb, tree, stand_in, tmp_path):
    """Importing the module registers the back-end; the driver's factory builds it on ``<output>/gammaloop`` with the
    driver's workers and every class of ghost number 0 and 1 as one batch; it refuses a run without a binary and a
    model with three families."""
    from hepkit_renorm import builtin_model, driver
    from hepkit_renorm.classes import leg_classes
    from hepkit_renorm.driver import RunOptions, RunOptionsError

    assert "gammaloop" in driver.LOOP_BACKENDS
    sm, store = tree
    stand_in.serve({}, "factory")
    options = RunOptions(output=tmp_path, loop_backend="gammaloop", gammaloop=stand_in.binary, processes=3)
    backend = driver.loop_backend_factory(options)(sm, store, 1, options)
    assert isinstance(backend, glb.GammaLoopBackend) and backend.workdir == (tmp_path / "gammaloop").resolve()
    assert backend.processes == 3 and backend.cache_id.startswith("GammaLoopBackend:factory:")
    assert set(backend.batch) == {tuple(c.fields) for g in (0, 1) for c in leg_classes(sm, g)}
    with pytest.raises(RunOptionsError, match="needs the GammaLoop binary"):
        driver.LOOP_BACKENDS["gammaloop"](sm, store, 1, RunOptions(output=tmp_path, loop_backend="gammaloop"))
    sm3 = builtin_model("sm")
    with pytest.raises(RunOptionsError, match="one family"):
        driver.LOOP_BACKENDS["gammaloop"](
            sm3, None, 1, RunOptions(output=tmp_path, loop_backend="gammaloop", gammaloop=stand_in.binary)
        )


# ---------------------------------------------------------------------------------------------- the binary (G0)
needs_binary = pytest.mark.skipif(BINARY is None, reason="HEPKIT_RENORM_GAMMALOOP (a GammaLoop binary) is not set")


@needs_binary
def test_what_the_binary_says_of_itself_and_of_its_records(split, tree, glb, tmp_path):
    """The binary of ``HEPKIT_RENORM_GAMMALOOP``: its capabilities are of the schema this back-end reads and name the
    direct method with its key form; its own ``fixed_defects`` decide its exclusions; the loop-momentum rule goes ON
    through the command line by default; every record names the values of the run (:data:`RUN_FIELDS`), the key form and
    what it certifies of its constant. The class ``W H Hdag`` (with the W bubble that has no engine diagram, zero by the
    package's evaluator) and ``B gh_B`` equal the package's back-end key by key."""
    import hepkit_renorm.gammaloop_backend as gb

    sm, store = tree
    caps = gb.gammaloop_capabilities(BINARY, tmp_path / "caps")
    assert caps["schema"] == gb.CAPABILITIES_SCHEMA and caps["key_form"]["bmhv_direct"] == gb.KEY_FORM
    classes = [("W", "H", "Hdag"), ("B", "gh_B")]
    backend = glb.GammaLoopBackend(sm, store, BINARY, tmp_path / "work", processes=PROCESSES, classes=classes)
    compared, nonzero, failures = compare(backend, sm, store, classes, PROCESSES)
    assert not failures and nonzero >= 10 and not backend.incomplete(), failures[:5]
    assert backend.statistics["zero_by_evaluator"] == 1
    assert backend.exclusions == tuple(n for n in gb.EXCLUSIONS if n not in caps["fixed_defects"])
    cards = "".join(f.read_text() for f in (tmp_path / "work").glob("chunks/*/gammaloop.log.commands.toml"))
    assert "--loop-momentum-rule on" in cards and backend.statistics["loop_momentum_rule"] is True
    records = [
        json.loads(x) for f in (tmp_path / "work").glob("sets/*/records.jsonl") for x in f.read_text().splitlines()
    ]
    assert len(records) == backend.statistics["diagrams"] and all(r["status"] == "ok" for r in records)
    for r in records:
        assert {k: r.get(k) for k in backend.run_fields} == backend.run_fields and r["key_form"] == gb.KEY_FORM
        assert r["constant"] in gb.CONSTANT_CERTIFICATES[int(r["id"].startswith("B_gh_B-"))]
    elements = [el for some in backend.elements[("B", "gh_B")].values() for el in some]
    assert len(elements) == sum(r["id"].startswith("B_gh_B-") for r in records)  # one loop: the graph itself
    assert all(el["ct_identifier"]["external"] == ["B", "gh_B"] and el["ghost_number"] == 1 for el in elements)


@needs_binary
def test_the_binary_is_started_again_behind_every_refused_graph(split, tree, glb, tmp_path, monkeypatch):
    """``G G G`` with a split limit of 2 in one process: the binary ends at each graph it refuses and is started again
    for the graphs behind it. Every graph has one record, and the number of starts is that of the refused graphs plus
    one when a graph with a value is the last."""
    sm, store = tree
    fields = ("G", "G", "G")
    limit = f"max_split_gammas = {glb.MAX_SPLIT_GAMMAS}"
    assert glb.SETTINGS.count(limit) == 1
    monkeypatch.setattr(glb, "SETTINGS", glb.SETTINGS.replace(limit, "max_split_gammas = 2"))
    monkeypatch.setattr(glb, "RUN_FIELDS", {**glb.RUN_FIELDS, "max_split_gammas": 2})
    backend = glb.GammaLoopBackend(sm, store, BINARY, tmp_path, processes=1, classes=[fields])
    with pytest.raises(glb.IncompleteClass, match="SplitLimit"):
        backend.prepare_many(class_records(sm, store, fields), sm)
    outcomes = {o.id: o for by in backend.outcomes.values() for some in by.values() for o in some}
    refused = {k for k, o in outcomes.items() if (o.status, o.reason) == ("refused", "SplitLimit")}
    assert len(outcomes) == backend.statistics["diagrams"] == 14 and len(refused) == 8
    assert {o.status for k, o in outcomes.items() if k not in refused} == {"ok"}
    files = sorted(tmp_path.glob("sets/*/records.jsonl"))  # one process takes the sets in the order of their names
    assert [len(f.read_text().splitlines()) for f in files] == [1] * 14
    ends = [json.loads(Path(f"{f}.journal").read_text().splitlines()[-1])["event"] for f in files]
    assert sorted(ends) == ["finished"] * 6 + ["stopped"] * 8
    assert backend.statistics["launches"] == len(refused) + (ends[-1] == "finished")


@needs_binary
def test_chiral_qed_through_the_driver_gives_the_same_outputs(split, glb, tmp_path):
    """The whole one-loop run of the driver (poles, pole identity, breaking, restoring counterterms) of chiral QED with
    ``--loop-backend gammaloop`` writes the four files :data:`~test_loop_backend_options.OUTPUTS` with the same bytes as
    with the package's back-end: the driver reads nothing that the constant of the direct method leaves out."""
    from test_loop_backend_options import OUTPUTS, _spec

    from hepkit_renorm.__main__ import main

    spec = _spec(tmp_path)
    for name, extra in (("python", []), ("gammaloop", ["--gammaloop", BINARY])):
        args = [str(spec), "-o", str(tmp_path / name), "-j", str(PROCESSES), "--no-cache", "-q"]
        assert main([*args, "--loop-backend", name, *extra]) == 0
    for f in OUTPUTS:
        assert (tmp_path / "python" / f).read_bytes() == (tmp_path / "gammaloop" / f).read_bytes(), f


@needs_binary
def test_g0_classes_through_the_binary(split, tree, glb, tmp_path):
    """Gate item (i): the eleven classes of scout_swap 5.2 and the six classes with mixed groups of rule alpha
    (:data:`MIXED_CLASSES`) through the binary, all component tuples, every graph and key against the package's
    back-end, under a watchdog (a hang fails the run with a traceback)."""
    sm, store = tree
    classes = G0_CLASSES + MIXED_CLASSES
    faulthandler.dump_traceback_later(int(os.environ.get("HEPKIT_RENORM_WATCHDOG", "7200")), exit=True)
    try:
        backend = glb.GammaLoopBackend(sm, store, BINARY, tmp_path, processes=PROCESSES, classes=classes)
        compared, nonzero, failures = compare(backend, sm, store, classes, PROCESSES)
    finally:
        faulthandler.cancel_dump_traceback_later()
    assert not failures, failures[:5]
    # a graph served as zero (no generated diagram) is compared with the package's value like every other graph
    assert nonzero > 0 and not backend.incomplete() and backend.statistics["not_ok_diagrams"] == 0
    assert backend.statistics["diagrams"] > 0


@needs_binary
def test_quark_gluon_vertex_ratio_through_the_binary(split, tree, glb, tmp_path):
    """The non-abelian over the abelian one-loop graph of the ``G D Dbar`` vertex through the binary is
    ``(3/2) C_A / (C_F - C_A/2) = -27`` on every sample (the colour convention of the writer, Idenso and the
    translator together)."""
    from hepkit_renorm.class_results import ClassComputer
    from hepkit_renorm.fingerprint import Fingerprinter

    sm, store = tree
    fields = ("G", "D", "Dbar")
    backend = glb.GammaLoopBackend(sm, store, BINARY, tmp_path, processes=PROCESSES, classes=[fields])
    computer = ClassComputer(sm, store, 1, backend=backend, processes=PROCESSES)
    fp = Fingerprinter(sm, dimension=6, seed=5)
    res = computer.compute(fields, fp, computer.samples(fp, fields, 3))
    _, recs = computer.records(fields)
    kinds = {}
    for rec, graph in zip(recs, res.graphs):
        lines = sorted(
            "G" if "G" in p.fields else "D" if set(p.fields) == {"D", "Dbar"} else "other" for p in rec.propagators
        )
        if lines == ["D", "G", "G"]:
            kinds["non-abelian"] = graph.laurent.coefficient(0, 1)
        elif lines == ["D", "D", "G"]:
            kinds["abelian"] = graph.laurent.coefficient(0, 1)
    assert set(kinds) == {"non-abelian", "abelian"}
    p = fp.field.p
    assert np.all(kinds["abelian"] % p)
    assert np.array_equal(kinds["non-abelian"] % p, (-27 * kinds["abelian"]) % p)


def test_a_chunk_longer_than_the_argument_limit_goes_through_the_run_card(stand_in, tmp_path):
    """E2BIG (full SM run, 16 workers): a chunk's command list exceeded the kernel's limit for one argument. The
    commands now reach the binary through the run card, whatever their length: a list of the shape of a chunk
    (``import graphs`` and ``renormalize --records`` per graph set) larger than both ``MAX_ARG_STRLEN`` and
    ``ARG_MAX`` reaches the stand-in whole (its last command is executed), with short arguments only. Positive
    control: the same list as one ``-c`` argument, as before, fails with E2BIG."""
    import errno
    import subprocess

    from hepkit_renorm.gammaloop_backend import run_card, run_gammaloop

    stand_in.serve({})
    root = tmp_path / ("w" * 200)
    commands = ["set global file settings.toml", "import model model.json"]
    i = 0
    limit = max(os.sysconf("SC_ARG_MAX"), 32 * 4096)
    while sum(len(c) + 2 for c in commands) <= 2 * limit:
        label = f"set{i:05d}"
        commands.append(f"import graphs {root / label / 'dots'} -p {label} -i {label}")
        i += 1
    caps = tmp_path / "caps.json"
    # (the stand-in's import only notes a set; the last command writes the capabilities: the list arrived whole)
    commands.append(f"renormalize --capabilities {caps}")
    line = "; ".join([*commands, "quit"])
    assert len(line.encode()) > 2 * limit
    with pytest.raises(OSError) as e:
        subprocess.run([str(stand_in.binary), "-n", "run", "-c", line], capture_output=True)
    assert e.value.errno == errno.E2BIG

    rc = run_gammaloop(stand_in.binary, tmp_path / "state", commands, tmp_path / "gl.log", timeout=300)
    assert rc == 0, (tmp_path / "gl.log").read_text()
    assert json.loads(caps.read_text())["gammaloop_id"] == "recorded"
    (argv,) = stand_in.argv()
    assert max(argv) < 4096
    card = tmp_path / "gl.log.commands.toml"
    import tomllib

    assert tomllib.loads(card.read_text())["commands"] == [*commands, "quit"]
    odd = ['a "quoted" path\\with\tescapes', "ünïcode"]
    assert tomllib.loads(run_card(odd))["commands"] == odd


W_BUBBLE = "[S0:W W H Hdag @1,2] [S0:W W W @0] | 1-0:W 1-0:W"


def test_a_graph_without_engine_diagram_is_zero_only_by_the_package_evaluator(split, tree, glb, stand_in, tmp_path):
    """Full SM run (follow-up 3, defect 1): the enumeration's W bubble of ``W H Hdag`` (group factor zero) has no
    diagram of the generator (``one_loop_w_h_hdag.json.gz``). The package's own
    evaluator gives it exactly zero: it is served as zero and recorded once in the run's statistics (class, graph,
    reason, dimensions); every other graph equals the package. A non-zero graph left without its diagrams
    (artificially) refuses its class with both facts (``NoDiagramNotZero``: no engine diagram, the non-zero keys)."""
    from hepkit_renorm.backend import ONE_LOOP

    sm, store = tree
    doc, records = recorded("one_loop_w_h_hdag.json.gz")
    fields = ("W", "H", "Hdag")
    backend = backend_for(glb, tree, stand_in, tmp_path, [fields], records, processes=PROCESSES)
    compared, nonzero, failures = compare(backend, sm, store, [fields], PROCESSES)
    assert not failures and nonzero >= 10 and not backend.incomplete()
    assert backend.statistics["diagrams"] == doc["diagrams"] == len(records)
    assert backend.statistics["zero_by_evaluator"] == 1
    (entry,) = backend.statistics["zeros_by_evaluator"]
    assert entry["class"] == list(fields) and entry["graph"] == W_BUBBLE
    assert entry["reason"] == "no engine diagram; zero by the package's evaluator"
    assert entry["dimensions"] == ["D=6 seed 101", "D=6 seed 103", "D=4 physical seed 107"]
    graphs = class_records(sm, store, fields)
    (bubble,) = [g for g in graphs if g.name == W_BUBBLE]
    assert backend.prepare_many([bubble], sm, ONE_LOOP)[0].data == []

    (triangle,) = [g for g in graphs if g.name.startswith("[S0:W H Hdag @0] [S0:W H Hdag @1] [S0:W H Hdag @2]")]
    backend.outcomes[fields].pop(triangle.key)
    backend.values[fields].pop(triangle.key)
    with pytest.raises(glb.IncompleteClass, match="NoDiagramNotZero") as info:
        backend.prepare_many([triangle], sm, ONE_LOOP)
    ((_, name, outcomes),) = info.value.graphs
    assert name == triangle.name and [(o.status, o.reason) for o in outcomes] == [("failed", "NoDiagramNotZero")]
    assert "no engine diagram" in outcomes[0].detail and "non-zero value" in outcomes[0].detail
    assert "key (" in outcomes[0].detail and backend.statistics["zero_by_evaluator"] == 1

    # the check again at evaluation, on the run's own samples: a reference that is not zero there is refused
    from hepkit_renorm.fingerprint import Fingerprinter
    from hepkit_renorm.loops import OneLoopBackend

    prepared = backend.prepare_many([bubble], sm, ONE_LOOP)[0]
    fp = Fingerprinter(sm, dimension=6, seed=37)
    smp = fp.samples(list(fields), 2, 37)
    assert not backend.evaluate(prepared, fp, smp).coefficients
    ref, entry = backend._zero_refs[(fields, bubble.key)]
    backend._zero_refs[(fields, bubble.key)] = (OneLoopBackend().prepare(triangle, sm, ONE_LOOP), entry)
    with pytest.raises(glb.IncompleteClass, match="NoDiagramNotZero") as info:
        backend.evaluate(prepared, fp, smp)
    assert "run's samples" in info.value.graphs[0][2][0].detail
