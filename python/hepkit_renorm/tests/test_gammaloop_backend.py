"""The loop back-end on GammaLoop's UV forest (:mod:`hepkit_renorm.gammaloop_backend`) and its translator
(:mod:`hepkit_renorm.extraction`).

Without a binary (default suite):

* the translator's refusals (AMENDMENT R3-14, gate item (iii) of swap_adapter): an auxiliary mass, a placeholder of
  the generator, an unknown head or symbol, ``pi`` left after the loop factor, the tag or the regulator inside a
  coefficient, a loop momentum, the momentum of an internal edge, a coupling with a Laurent term other than ``eps^0``;
  the constants ``zeta(3..5)``; Idenso's Casimirs against the package's own generators;
* recorded engine output (``data/gammaloop_records/``: records of GammaLoop's forest on the package's DOTs, with
  provenance) served through the back-end in place of the binary: every graph of the recorded classes, every
  component tuple, every key ``c[r, k]`` equal to the package's one-loop back-end on ``D = 6`` and on physically
  projected ``D = 4`` samples;
* the cache identity: a value cached under one ``GAMMALOOP_ID`` is not found under another (gate item (iv));
* the journal and record checks of :func:`~hepkit_renorm.gammaloop_backend.read_records`; the registration.

With a binary (``HEPKIT_RENORM_GAMMALOOP=<gammaloop binary>``; gate item (i), "G0"): the eleven classes of
scout_swap 5.2 through the binary against the package's back-end, every graph, every component tuple, every key, on
both sample sets, with ``HEPKIT_RENORM_PROCESSES`` workers under a watchdog; the colour ratio of the quark-gluon
vertex graphs, ``(3/2) C_A / (C_F - C_A/2) = -27`` (Feynman gauge, ``N = 3``).
"""

from __future__ import annotations

import faulthandler
import hashlib
import json
import os
import re
import sys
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


def dot_key(text: str) -> str:
    """The sha256 of a DOT in its canonical form with its graph name blanked (the recorded fixture's key of a
    diagram)."""
    from hepkit_renorm.gammaloop_backend import canonical_dot

    return hashlib.sha256(_NAME.sub('feynkit_name=""', canonical_dot(text), count=1).encode()).hexdigest()


def serve(monkeypatch, glb, records: dict, gammaloop_id: str) -> list:
    """Replace the binary by recorded records (``{dot_key: record}``): the capabilities report ``gammaloop_id``, a
    chunk gets the record of each of its DOTs (named by the DOT's graph id) and a journal with ``finished``. Returns
    the list of chunk directories served."""
    served = []

    def capabilities(binary, scratch):
        return {
            "schema": glb.CAPABILITIES_SCHEMA,
            "gammaloop_id": gammaloop_id,
            "lorentz_schemes": ["conventional", "bmhv"],
            "record_schema": glb.RECORD_SCHEMA,
        }

    def run(binary, state, commands, log):
        line = "; ".join(commands)
        sets = list(zip(re.findall(r"import graphs (\S+)", line), re.findall(r"--records (\S+)", line)))
        assert sets and line.count("--symbolic-couplings") == len(sets)
        for dots, path in sets:
            out, externals = [], set()
            for f in sorted(Path(dots).glob("*.dot")):
                text = f.read_text()
                assert 'projector="1"' in text and 'numerator_prefactor="1"' in text
                externals.add(tuple(sorted(re.findall(r'particle="([^"]+)"[^\]]*external="\{', text))))
                gid = re.search(r'feynkit_name="([^"]*)"', text).group(1)
                rec = records.get(dot_key(text))
                if rec is not None:
                    out.append(json.dumps(dict(rec, id=gid, gammaloop_id=gammaloop_id)))
            assert len(externals) == 1, externals  # GammaLoop refuses different external states in one set
            Path(path).write_text("".join(x + "\n" for x in out))
            Path(f"{path}.journal").write_text(json.dumps({"event": "finished", "ok": len(out)}) + "\n")
            served.append(Path(dots).parent)
        return 0

    monkeypatch.setattr(glb, "gammaloop_capabilities", capabilities)
    monkeypatch.setattr(glb, "run_gammaloop", run)
    return served


def recorded(name: str = "one_loop.json"):
    doc = json.loads((RECORDS / name).read_text())
    return doc, {k: rec for k, rec in doc["records"].items()}


def compare(backend, model, store, classes, processes, samples=2):
    """Every graph of ``classes`` through ``backend`` and through the package's one-loop back-end, on ``D = 6`` and
    on physically projected ``D = 4`` samples: ``(compared keys, non-zero keys, failures)``."""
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
                    w, g = gw.laurent.coefficient(*rk) % p, gg.laurent.coefficient(*rk) % p
                    compared += 1
                    nonzero += bool(np.any(w) or np.any(g))
                    if np.any((w - g) % p):
                        failures.append((fields, fp.dimension, gw.name, rk, w.tolist(), g.tolist()))
    return compared, nonzero, failures


# ---------------------------------------------------------------------------------------------- translator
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


def _translate(sm, text, couplings=None, **kw):
    from hepkit_renorm.extraction import Couplings, record_keys, to_package

    couplings = couplings or Couplings({}, {"GC_9": {0: E("x9")}, "GC_10": {0: E("x10")}})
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


def test_linear_combinations_of_vectors_in_arguments_are_distributed(split, sm):
    """GammaLoop writes ``PiBar(mink(dim, i), -1*P(0, mink(4)))``: the translator distributes the combination over
    the (linear) head before it reads the vectors (:func:`~hepkit_renorm.extraction.linear_arguments`); the
    translated value is minus that of ``PiBar(mink(dim, i), P(0, mink(4)))`` on samples."""
    from hepkit_renorm.extraction import Couplings, linear_arguments
    from hepkit_renorm.fingerprint import Fingerprinter

    # the symbols with the attributes GammaLoop's canonical strings carry (the PyPI Symbolica declares none of them)
    mink = "spenso::{spenso::representation,spenso::self_dual}::mink"
    vec = "gammalooprs::{spenso::rank1,spenso::tensor,spenso::component-labels:subscript,spenso::tensor-label:p}::P"
    hedge, dim = "gammalooprs::{spenso::index}::hedge", "gammalooprs::{}::dim"

    def pi(arg: str, slot: int = 0) -> str:
        return "spenso::{spenso::tensor}::PiBar(" + f"{mink}({dim},{hedge}({slot},1)),{arg})"

    p4, p4b = f"{vec}(0,{mink}(4))", f"{vec}(1,{mink}(4))"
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


def test_ct_identifier_pdg_codes_map_to_package_fields(tree):
    """The PDG sets of a ``CTIdentifier`` (here those of the ``G Q Qbar`` element recorded from the engine:
    ``{-9000011, 9000001, 9000011}`` external, ``{9000001, 9000011}`` internal) in package field names; an unknown
    code is refused."""
    from hepkit_renorm.brst import BRST
    from hepkit_renorm.extraction import TranslationError, ct_identifier_fields
    from hepkit_renorm.orders import feynman_gauge
    from hepkit_renorm.output import WriterOptions, tree_model

    sm, _ = tree
    written = tree_model(sm, WriterOptions(schema="v2", substitutions=feynman_gauge(sm)), brst=BRST(sm))
    rmap = written.reverse_map
    q = next(name for name, rec in rmap.particles.items() if rec.field == "Q")
    code = rmap.particles[q].pdg_code
    ct = {"external_pdg_set": [-code, 9000001, code], "internal_pdg_set": [9000001, code], "vertex_roles": ["tree"]}
    assert rmap.particles["G"].pdg_code == 9000001
    out = ct_identifier_fields(ct, rmap)
    assert out == {"external": ["G", "Q", "Qbar"], "internal": ["G", "Q"], "vertex_roles": ["tree"]}
    assert ct_identifier_fields(dict(ct, internal_pdg_set=None), rmap)["internal"] is None
    with pytest.raises(TranslationError, match="PDG code 4242"):
        ct_identifier_fields(dict(ct, external_pdg_set=[4242]), rmap)


# ---------------------------------------------------------------------------------------------- recorded engine output
def test_recorded_records_equal_the_package_back_end(split, tree, glb, monkeypatch, tmp_path):
    """Recorded engine output (module docstring) through the back-end: every graph of the recorded classes, every
    component tuple and key, equal to the package's one-loop back-end; every component diagram had its record."""
    sm, store = tree
    doc, records = recorded()
    served = serve(monkeypatch, glb, records, "recorded")
    classes = [tuple(c) for c in doc["classes"]]
    backend = glb.GammaLoopBackend(sm, store, sys.executable, tmp_path, processes=PROCESSES, classes=classes)
    compared, nonzero, failures = compare(backend, sm, store, classes, PROCESSES)
    assert not failures, failures[:5]
    assert backend.statistics["diagrams"] == doc["diagrams"] and served
    assert nonzero >= doc["minimum_nonzero_keys"] and compared >= nonzero


def test_recorded_ghost1_records_equal_the_package_back_end(split, tree, glb, monkeypatch, tmp_path):
    """The ghost-number-1 class ``B gh_B`` recorded from the engine with the loop-momentum embedding that reads
    function-valued labels (``data/gammaloop_records/one_loop_ghost1.json``): every graph and key, the tagged
    ``c[1, 1]`` included, equal to the package's one-loop back-end on both sample sets."""
    sm, store = tree
    doc, records = recorded("one_loop_ghost1.json")
    serve(monkeypatch, glb, records, doc["gammaloop_id"])
    classes = [tuple(c) for c in doc["classes"]]
    backend = glb.GammaLoopBackend(sm, store, sys.executable, tmp_path, processes=PROCESSES, classes=classes)
    compared, nonzero, failures = compare(backend, sm, store, classes, PROCESSES)
    assert not failures, failures[:5]
    assert backend.statistics["diagrams"] == doc["diagrams"] and nonzero >= doc["minimum_nonzero_keys"]
    tagged = [v for rec in records.values() for k in rec["keys"] if k["r"] == 1 for v in [k["value"]]]
    assert tagged  # the class has tagged keys, and they agree


def test_a_graph_with_a_failed_diagram_is_refused_naming_it(split, tree, glb, monkeypatch, tmp_path):
    """A component diagram whose record failed in GammaLoop (here every diagram of ``B gh_B``, recorded on an engine
    tree that refuses them) makes its graph refused with the diagram's id and the engine's error; the class is not
    retried on the next request."""
    sm, store = tree
    doc, records = recorded()
    serve(monkeypatch, glb, records, "recorded")
    fields = tuple(doc["failing_classes"][0])
    from hepkit_renorm.class_results import ClassComputer

    backend = glb.GammaLoopBackend(sm, store, sys.executable, tmp_path, classes=[fields])
    _, recs = ClassComputer(sm, store, 1, backend=backend).records(fields)
    with pytest.raises(glb.GammaLoopError, match=r"failed in GammaLoop; graph .*, diagram B_gh_B-[0-9a-f]{16}: "):
        backend.prepare_many(recs, sm)
    n = backend.statistics["diagrams"]
    with pytest.raises(glb.GammaLoopError, match="loop-momentum embedding"):
        backend.prepare(recs[0], sm)
    assert backend.statistics["diagrams"] == n and backend.statistics["failed_diagrams"] == n > 0


def test_a_cached_value_is_not_taken_under_another_gammaloop_id(split, tree, glb, monkeypatch, tmp_path):
    """Gate item (iv): the cache identity holds the binary's ``GAMMALOOP_ID`` (and the written model): a value put
    under one id is a miss under another, a hit under the same."""
    from hepkit_renorm.class_results import ClassComputer, ResultCache
    from hepkit_renorm.fingerprint import Fingerprinter

    sm, store = tree
    _, records = recorded()
    fields = ("H", "Hdag")
    fp = Fingerprinter(sm, dimension=6, seed=3)
    cache = ResultCache(tmp_path / "cache")
    serve(monkeypatch, glb, records, "id-A")
    a = glb.GammaLoopBackend(sm, store, sys.executable, tmp_path / "a", classes=[fields])
    computer = ClassComputer(sm, store, 1, backend=a)
    _, recs = computer.records(fields)
    smp = computer.samples(fp, fields, 2)
    values = [(pg.graph, a.evaluate(pg, fp, smp)) for pg in a.prepare_many(recs, sm)]
    graph, lau = next((g, v) for g, v in values if any(np.any(c) for c in v.coefficients.values()))
    key_a = ResultCache.key(graph, a, fp, smp)
    cache.put(key_a, lau, graph.name)
    serve(monkeypatch, glb, records, "id-B")
    b = glb.GammaLoopBackend(sm, store, sys.executable, tmp_path / "b", classes=[fields])
    assert a.gammaloop_id == "id-A" and b.gammaloop_id == "id-B" and "id-A" in a.cache_id and "id-B" in b.cache_id
    key_b = ResultCache.key(graph, b, fp, smp)
    assert key_a != key_b and cache.get(key_b, fp, smp.n) is None
    hit = cache.get(key_a, fp, smp.n)
    assert hit is not None
    assert all(np.array_equal(hit.coefficient(*rk), lau.coefficient(*rk)) for rk in lau.coefficients)
    again = b.evaluate(b.prepare(graph, sm), fp, smp)  # the same records under the other id: the same value
    assert all(np.array_equal(again.coefficient(*rk), lau.coefficient(*rk)) for rk in lau.coefficients)


def test_read_records_refuses_incomplete_or_foreign_records(glb, tmp_path):
    from hepkit_renorm.gammaloop_backend import GammaLoopError, read_records

    path = tmp_path / "records.jsonl"
    ok = {"schema": glb.RECORD_SCHEMA, "id": "a", "status": "ok", "gammaloop_id": "X", "attempts": 1}
    path.write_text(json.dumps(ok) + "\n")
    with pytest.raises(GammaLoopError, match="no 'finished' line"):
        read_records(path, ["a"], "X")
    Path(f"{path}.journal").write_text(json.dumps({"event": "finished"}) + "\n")
    assert read_records(path, ["a"], "X")["a"]["status"] == "ok"
    with pytest.raises(GammaLoopError, match="no record of graph b"):
        read_records(path, ["a", "b"], "X")
    with pytest.raises(GammaLoopError, match="of binary 'X', not 'Y'"):
        read_records(path, ["a"], "Y")
    path.write_text(json.dumps(dict(ok, status="failed", attempts=2, error="no record after 2 attempts")) + "\n")
    assert read_records(path, ["a"], "X")["a"]["error"] == "no record after 2 attempts"
    path.write_text(json.dumps(dict(ok, status="started")) + "\n")
    with pytest.raises(GammaLoopError, match="status 'started'"):
        read_records(path, ["a"], "X")


def test_registration_factory_and_refusals(glb, tree, monkeypatch, tmp_path):
    """Importing the module registers the back-end; the driver's factory builds it on ``<output>/gammaloop`` with the
    driver's workers and every class of ghost number 0 and 1 as one batch; it refuses a run without a binary and a
    model with three families."""
    from hepkit_renorm import builtin_model, driver
    from hepkit_renorm.classes import leg_classes
    from hepkit_renorm.driver import RunOptions, RunOptionsError

    assert "gammaloop" in driver.LOOP_BACKENDS
    sm, store = tree
    serve(monkeypatch, glb, {}, "factory")
    options = RunOptions(output=tmp_path, loop_backend="gammaloop", gammaloop=sys.executable, processes=3)
    backend = driver.loop_backend_factory(options)(sm, store, 1, options)
    assert isinstance(backend, glb.GammaLoopBackend) and backend.workdir == (tmp_path / "gammaloop").resolve()
    assert backend.processes == 3 and backend.cache_id.startswith("GammaLoopBackend:factory:")
    assert set(backend.batch) == {tuple(c.fields) for g in (0, 1) for c in leg_classes(sm, g)}
    with pytest.raises(RunOptionsError, match="needs the GammaLoop binary"):
        driver.LOOP_BACKENDS["gammaloop"](sm, store, 1, RunOptions(output=tmp_path, loop_backend="gammaloop"))
    sm3 = builtin_model("sm")
    with pytest.raises(RunOptionsError, match="one family"):
        driver.LOOP_BACKENDS["gammaloop"](
            sm3, None, 1, RunOptions(output=tmp_path, loop_backend="gammaloop", gammaloop=sys.executable)
        )


# ---------------------------------------------------------------------------------------------- the binary (G0)
needs_binary = pytest.mark.skipif(BINARY is None, reason="HEPKIT_RENORM_GAMMALOOP (a GammaLoop binary) is not set")


@needs_binary
def test_g0_classes_through_the_binary(split, tree, glb, tmp_path):
    """Gate item (i): the eleven classes of scout_swap 5.2 through the binary, all component tuples, every graph and
    key against the package's back-end, under a watchdog (a hang fails the run with a traceback)."""
    sm, store = tree
    faulthandler.dump_traceback_later(int(os.environ.get("HEPKIT_RENORM_WATCHDOG", "7200")), exit=True)
    try:
        backend = glb.GammaLoopBackend(sm, store, BINARY, tmp_path, processes=PROCESSES, classes=G0_CLASSES)
        compared, nonzero, failures = compare(backend, sm, store, G0_CLASSES, PROCESSES)
    finally:
        faulthandler.cancel_dump_traceback_later()
    assert not failures, failures[:5]
    assert nonzero > 0 and backend.statistics["graphs_without_diagram"] >= 0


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
