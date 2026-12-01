"""The two-loop toy at order 2 through the package on recorded data (:mod:`toy_two_loop.recorded`).

The records (``records_order2.json``) are served by :class:`~hepkit_renorm.recorded_backend.RecordedLaurentBackend`;
the class sums and readouts are computed by the package (:class:`~hepkit_renorm.class_results.ClassComputer`,
:class:`~hepkit_renorm.laurent.Readout`, :class:`~hepkit_renorm.loopdata.ResolvedLoopData` with
:func:`~hepkit_renorm.loopdata.localise`). Every expected number is computed at test time: the normalisation by the
package's one-loop back-end, every key (``pbar^2`` and ``phat^2``) by the oracle ``toy_nested.py`` through
:meth:`~toy_two_loop.oracle.ToyReference.graph_keys`; the records also carry the keys of the reviewed reference
``toy_bstar_ref`` (``reference.oracle_keys``, provenance in the file), which must equal the oracle's.

Cited (report 02_method sec:m-beyond, the toy's exact numbers; ``GENERAL_BOOKKEEPING`` Revision 2.3, "Cross-engine
agreements"; ``WORKPACKAGES.md`` section ``exact_ref``, gate V19): in bookkeeping B ``P_phys S_B = eta/(72 eps^2) -
5 eta/(432 eps)`` (coefficients of ``pbar^2`` in the oracle's units: Euclidean, ``d^dk / pi^(d/2)`` per loop, no
couplings), no ``eta^0`` term; graph (a) ``c[1, 1] / c[1, 2] = -17/6``, the sum ``-5/6``, ``(c')c[1, 1] /
(a)c[1, 2] = 2``. The oracle must reproduce them (:data:`CITED`); the package's numbers are ``-i N_gamma N_cog``
times them (:mod:`toy_two_loop.recorded`).
"""

from __future__ import annotations

import copy
import dataclasses
import hashlib
from fractions import Fraction

import numpy as np
import pytest
from symbolica import Expression

from hepkit_renorm import model_from_dict
from hepkit_renorm.backend import BookkeepingError, LoopRequest
from hepkit_renorm.bases import BasisElement
from hepkit_renorm.exact import default_field
from hepkit_renorm.fingerprint import Fingerprinter
from hepkit_renorm.functional import LocalFunctional
from hepkit_renorm.laurent import NonLocalReadout, Readout
from hepkit_renorm.loopdata import ResolvedLoopData, localise
from hepkit_renorm.matching import OrderContext
from hepkit_renorm.recorded_backend import MalformedRecords, RecordedLaurentBackend, UnrecordedGraph, UnrecordedSetting
from hepkit_renorm.store import OrderStore
from toy_two_loop import model as toy
from toy_two_loop import recorded as rec
from toy_two_loop.oracle import ORACLE

pytestmark = pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning")

CITED = {
    "S_B": {(1, 2): Fraction(1, 72), (1, 1): Fraction(-5, 432)},
    "(a) c11/c12": Fraction(-17, 6),
    "sum c11/c12": Fraction(-5, 6),
    "(c') c11 / (a) c12": Fraction(2),
}
"""The cited numbers of the module docstring."""

B2 = LoopRequest(order=2, bookkeeping="B")
ZERO = (Fraction(0), Fraction(0))


@pytest.fixture(scope="module")
def order1():
    return toy.derive_order1()


@pytest.fixture(scope="module")
def store(order1):
    return toy.order1_store(order1)


@pytest.fixture(scope="module")
def norm(order1):
    return {cls: rec.normalisation(order1, cls) for cls in rec.ORIENTATIONS}


def _graphs(order1, store, cls):
    """``{"(a)": record, "(c')": record}`` of the class at order 2 (bookkeeping B, forest form)."""
    graphs = rec.order2_computer(order1.model, store).records(cls)[1]
    assert len(graphs) == 2, [g.name for g in graphs]
    return {"(a)" if g.loops == 2 else "(c')": g for g in graphs}


def _doc(cls, label):
    (doc,) = [g for g in rec.records()["graphs"] if tuple(g["class"]) == tuple(cls) and g["label"] == label]
    return doc


def _image(fp, z: tuple[Fraction, Fraction]) -> int:
    return fp.rep.complex(*z)


HEX = set("0123456789abcdef")


def _hex(text, n):
    return isinstance(text, str) and len(text) >= n and set(text[:n]) <= HEX


def test_the_records_name_their_provenance_and_the_oracle_copy():
    """The provenance names the generator, the command (with its condition on ``--engine-values``), the commits and
    the sources with their SHA-256; the oracle's hash is that of the copy in the tests (the records were
    cross-checked against this very file)."""
    doc = rec.records()
    prov = doc["provenance"]
    for key in ("generator", "command", "reference", "oracle", "engine_values"):
        assert isinstance(prov[key], str) and prov[key].strip(), key
    assert "git checkout" in prov["command"] and "NotInCheckout" in prov["command"]
    assert _hex(prov["package_commit"], 40) and _hex(prov["engine_commit"], 40)
    for key in ("generator_sha256", "reference_sha256", "oracle_sha256", "engine_values_sha256"):
        assert _hex(prov[key], 64) and len(prov[key]) == 64, key
    assert prov["oracle_sha256"] == hashlib.sha256(ORACLE.read_bytes()).hexdigest()
    assert doc["model"] == toy.toy_model().name
    assert {k: Fraction(v) for k, v in doc["parameters"].items()} == {
        k: Fraction(v) for k, v in toy.VALUES.items() if k in doc["parameters"]
    }
    assert set(doc["parameters"]) == {"gF", "gA", "gB", "gD"}


def test_the_conventions_and_check_blocks_are_those_of_the_data(norm):
    """The metadata blocks hold what the data and the oracle say now: the units text and the map; per graph its loop
    number, its inserted vertex and its factor (``-i kappa`` for (a), ``kappa`` for (c') in its own one-loop units);
    ``kappa`` and the measured ``N_gamma``, ``N_cog`` of both leg orders; the physical oracle keys of the
    generator's checks."""
    doc = rec.records()
    conv = doc["conventions"]
    assert "(i/(16 pi^2))^L" in conv["units"] and "in_order" in conv["units"]
    assert "tests/toy_two_loop/__init__.py" in conv["map"]
    kappa = norm[toy.TOY_CLASS].kappa
    assert Fraction(conv["kappa"]["value"]) == kappa and conv["kappa"]["formula"] == "2 gF gD gA gB"
    expect = {"(a)": (2, (Fraction(0), -kappa)), "(c')": (1, (kappa, Fraction(0)))}
    assert set(conv["graphs"]) == set(expect)
    for label, (loops, factor) in expect.items():
        entry = conv["graphs"][label]
        assert entry["loops"] == loops and (Fraction(entry["factor"]["re"]), Fraction(entry["factor"]["im"])) == factor
        assert bool(entry["inserted"]) == (label == "(c')") and "CONTRACT" in conv["graphs"]["(c')"]["engine"]
        for g in [g for g in doc["graphs"] if g["label"] == label]:
            assert g["loops"] == loops
            assert (Fraction(g["reference"]["factor"]["re"]), Fraction(g["reference"]["factor"]["im"])) == factor
    for cls in rec.ORIENTATIONS:
        per = doc["normalisation"]["per_class"][" ".join(cls)]
        assert (Fraction(per["N_gamma"]), Fraction(per["N_cog"])) == (norm[cls].n_gamma, norm[cls].n_cog)
    checks = doc["checks"]["oracle_physical_keys"]
    phys = rec.oracle_physical()
    for name, piece in (("cog<gamma1>", "(a)"), ("cog<[hatDelta*1(C1[gamma1])]>", "(c')"), ("S_B", "S_B")):
        got = {tuple(int(x) for x in rk.split(",")): Fraction(v) for rk, v in checks[name].items()}
        assert got == phys[piece], name


def test_kappa_is_the_coupling_product_at_the_toy_point(norm):
    """The measured constant is the coupling product of the Feynman-rule count (``tests/toy_two_loop/__init__.py``,
    "Conventions": ``K_1 = 2 gF gD``, ``K_cog = gA gB``, ``K_2 = -2i gF gD gA gB``), absolutely at the toy's
    couplings: a factor 2 or a sign in the normalisation fails here."""
    g = {k: Fraction(v) for k, v in toy.VALUES.items()}
    for cls in rec.ORIENTATIONS:
        assert norm[cls].n_gamma == 2 * g["gF"] * g["gD"]
        assert norm[cls].n_cog == g["gA"] * g["gB"]
        assert norm[cls].kappa == 2 * g["gF"] * g["gD"] * g["gA"] * g["gB"]
        assert norm[cls].kappa > 0


def test_the_recorded_reference_keys_are_the_oracle_keys():
    """The ``toy_bstar_ref`` keys the records carry equal the oracle's unprojected keys computed now (every graph, both
    leg orders, both structures)."""
    for doc in rec.records()["graphs"]:
        assert rec.oracle_keys(doc) == rec.oracle_keys_now(doc["label"]), (doc["label"], doc["class"])


def test_capabilities_are_those_of_the_records():
    be = rec.backend()
    assert be.capabilities.max_order == 2
    assert be.capabilities.bookkeepings == frozenset({"B"})
    assert be.capabilities.exact_finite is False
    assert be.digest[:16] in be.cache_id and "Recorded" in be.cache_id


def test_the_oracle_reproduces_the_cited_numbers():
    """The oracle run now gives the cited class sum and ratios (module docstring)."""
    phys = rec.oracle_physical()
    assert phys["S_B"] == CITED["S_B"]
    assert phys["(a)"][(1, 1)] / phys["(a)"][(1, 2)] == CITED["(a) c11/c12"]
    assert phys["S_B"][(1, 1)] / phys["S_B"][(1, 2)] == CITED["sum c11/c12"]
    assert phys["(c')"][(1, 1)] / phys["(a)"][(1, 2)] == CITED["(c') c11 / (a) c12"]
    assert all(r >= 1 for r, _ in phys["S_B"])  # P_phys S_B has no eta^0 key


@pytest.mark.parametrize("cls", rec.ORIENTATIONS)
def test_every_graph_of_the_b_graph_set_is_served_on_its_recorded_support(order1, store, cls):
    """Both graphs of the class (forest form) are served; the served keys are exactly the recorded support, all
    poles (``k >= 1``), and their values are the recorded ones."""
    be = rec.backend()
    model = order1.model
    for label, graph in _graphs(order1, store, cls).items():
        doc = _doc(cls, label)
        assert be.supports(graph, B2)
        pg = be.prepare(graph, model, B2)
        assert pg.loops == doc["loops"] == graph.loops
        fp = Fingerprinter(model, default_field(), 6, values=toy.VALUES)
        lau = be.evaluate(pg, fp, fp.samples(list(cls), 3))
        support = {tuple(int(x) for x in rk.split(",")) for rk in doc["keys"]}
        assert set(lau.coefficients) == support and all(k >= 1 for _, k in support)
        assert not lau.transcendental and not lau.exact
        assert rec.served(model, cls, graph=graph) == rec.recorded_values(doc)


@pytest.mark.parametrize("cls", rec.ORIENTATIONS)
def test_the_remainder_graph_is_the_package_one_loop_value(order1, store, norm, cls):
    """(c'), the cograph with ``hatDelta1``: the served keys equal the package's own one-loop value of the graph
    (all keys, barred and hatted), which equals ``N_gamma N_cog`` times the oracle's keys computed now."""
    graph = _graphs(order1, store, cls)["(c')"]
    got = rec.served(order1.model, cls, graph=graph)
    assert got == rec.one_loop_c_prime(order1, store, cls)
    kappa = norm[cls].kappa
    assert got == rec.times(rec.oracle_keys_now("(c')"), kappa, Fraction(0))
    assert rec.physical(got) == {rk: (kappa * v, Fraction(0)) for rk, v in rec.oracle_physical()["(c')"].items()}


@pytest.mark.parametrize("cls", rec.ORIENTATIONS)
def test_graph_a_is_minus_i_n_gamma_n_cog_times_the_oracle(order1, store, norm, cls):
    """(a) with its child in place: ``-i N_gamma N_cog`` times the oracle's keys (``K_f T Rbar_eta`` of the graph,
    ``pbar^2`` and ``phat^2``) computed now, on every key; physically also the oracle's own ``graph + child``. The
    factor ``-i N_gamma N_cog = -2i gF gD gA gB`` is also the Feynman-rule count of ``tests/toy_two_loop/__init__.py``
    ("Conventions": ``i^9``, the Wick sign, ``V_A V_B V_C V_D``, the Wick rotation), not only the composition and
    locality argument of :mod:`toy_two_loop.recorded`; :func:`test_kappa_is_the_coupling_product_at_the_toy_point`
    asserts ``N_gamma N_cog`` absolutely."""
    graph = _graphs(order1, store, cls)["(a)"]
    got = rec.served(order1.model, cls, graph=graph)
    kappa = norm[cls].kappa
    assert got == rec.times(rec.oracle_keys_now("(a)"), Fraction(0), -kappa)
    assert rec.physical(got) == {rk: (Fraction(0), -kappa * v) for rk, v in rec.oracle_physical()["(a)"].items()}


@pytest.mark.parametrize("cls", rec.ORIENTATIONS)
def test_class_sum_at_order_two_gives_one_over_72_and_minus_5_over_432(order1, store, norm, cls):
    """The class sum of ``ClassComputer.laurent`` (every graph after ``in_order``): ``-i N_gamma N_cog`` times the
    oracle's ``S_B`` computed now on every key, and physically ``-i N_gamma N_cog`` times ``1/72`` (``eta/eps^2``)
    and ``-5/432`` (``eta/eps``), no ``eta^0`` key at ``pbar^2``."""
    kappa = norm[cls].kappa
    got = rec.served(order1.model, cls, computer=rec.order2_computer(order1.model, store))
    assert got == rec.times(rec.oracle_keys_now("S_B"), Fraction(0), -kappa)
    one = Fraction(1)
    reference = rec.add(
        rec.times(rec.oracle_keys(_doc(cls, "(a)")), one, Fraction(0)),
        rec.times(rec.oracle_keys(_doc(cls, "(c')")), one, Fraction(0)),
    )
    assert got == {rk: {s: (Fraction(0), -kappa * re) for s, (re, _) in per.items()} for rk, per in reference.items()}
    s_b = rec.oracle_physical()["S_B"]
    assert rec.physical(got) == {rk: (Fraction(0), -kappa * v) for rk, v in s_b.items()}
    assert s_b == CITED["S_B"]


@pytest.mark.parametrize("cls", rec.ORIENTATIONS)
def test_readouts_on_physical_samples(order1, store, norm, cls):
    """``Readout`` on the class sum in four dimensions with physical legs: ``finite() = -i N_gamma N_cog (-5/432)
    V_gbar``, ``pole(1) = -i N_gamma N_cog (1/72) V_gbar``, ``pole(2) = 0``, no ``eta^0`` key; a readout that needs
    exact finite parts is refused (``BookkeepingError``)."""
    kappa = norm[cls].kappa
    s_b = rec.oracle_physical()["S_B"]
    cc = rec.order2_computer(order1.model, store)
    gbar = rec.outer_structures(order1.model)["gbar"]
    for i_sign in (1, -1):
        fp = Fingerprinter(order1.model, default_field(), 4, values=toy.VALUES, i_sign=i_sign)
        smp = cc.samples(fp, cls, 4, physical=True)
        lau = cc.laurent(cls, fp, smp)
        v = fp.functional(gbar, smp)
        p = fp.field.p
        expect = {
            Readout.finite(): (Fraction(0), -kappa * s_b[(1, 1)]),
            Readout.pole(1): (Fraction(0), -kappa * s_b[(1, 2)]),
            Readout.kf(1, 2): (Fraction(0), -kappa * s_b[(1, 2)]),
            Readout.kf(1, 1): (Fraction(0), -kappa * s_b[(1, 1)]),
            Readout.pole(2): ZERO,
            Readout.kf(0, 1): ZERO,
            Readout.kf(0, 2): ZERO,
        }
        for readout, z in expect.items():
            assert np.array_equal(readout.value(lau) % p, v * _image(fp, z) % p), readout
        with pytest.raises(BookkeepingError, match="exact"):
            Readout.at_eta_eps(0).apply(lau)


def test_normalisation_free_ratios(order1, store):
    """Ratios on the served data (driver's leg order): (a) ``c[1, 1] / c[1, 2]``, the class sum, and (c') in the
    units of the order over (a) ``c[1, 2]`` equal the oracle's (and the cited) values."""
    cls = rec.ORIENTATIONS[1]
    graphs = _graphs(order1, store, cls)
    a = rec.physical(rec.served(order1.model, cls, graph=graphs["(a)"]))
    c = rec.physical(rec.served(order1.model, cls, graph=graphs["(c')"]))
    total = rec.physical(rec.served(order1.model, cls, computer=rec.order2_computer(order1.model, store)))
    phys = rec.oracle_physical()

    def div(x, y):  # complex rationals (re, im)
        (a1, b1), (a2, b2) = x, y
        den = a2 * a2 + b2 * b2
        return ((a1 * a2 + b1 * b2) / den, (b1 * a2 - a1 * b2) / den)

    c_order = {rk: (im, -re) for rk, (re, im) in c.items()}  # (-i) x (c'): its value in the units of order 2
    assert div(a[(1, 1)], a[(1, 2)]) == (phys["(a)"][(1, 1)] / phys["(a)"][(1, 2)], 0) == (CITED["(a) c11/c12"], 0)
    assert div(total[(1, 1)], total[(1, 2)]) == (CITED["sum c11/c12"], 0)
    assert div(c_order[(1, 1)], a[(1, 2)]) == (CITED["(c') c11 / (a) c12"], 0)


def test_the_finite_readout_localised_through_resolved_loop_data(order1, store, norm):
    """The driver's path: ``ResolvedLoopData`` on the records and ``localise(Readout.finite(), physical=True)`` in
    four dimensions give ``X_2 = -i N_gamma N_cog (-5/432) gbar gh_X dd E`` (equal fingerprints)."""
    cls = rec.ORIENTATIONS[1]
    model = order1.model
    ctx = OrderContext(model, 2, brst=order1.brst, fixed=toy.VALUES)
    data = ResolvedLoopData(rec.order2_computer(model, store), ctx.space)
    gbar = rec.outer_structures(model)["gbar"]
    element = BasisElement(f"gbar[{' '.join(cls)}]", gbar, tuple(cls), (tuple(cls),), 2, "four-dimensional", "")
    form = localise(ctx, data, Readout.finite(), [element], [cls], dimension=4, physical=True, complex_values=True)
    coefficient = -norm[cls].kappa * rec.oracle_physical()["S_B"][(1, 1)]
    real = Expression.num(coefficient.numerator) / Expression.num(coefficient.denominator)
    fp = Fingerprinter(model, default_field(), 4, values=toy.VALUES)
    got = form.functional(ctx)
    assert fp.equal(got, LocalFunctional.integrate(gbar.scale(Expression.I * real)))
    assert not fp.equal(got, LocalFunctional.integrate(gbar.scale(real)))


# ---------------------------------------------------------------------------------------------- refusals
def test_a_graph_without_a_record_is_refused(order1, store):
    """An order-2 graph of another class, and (c') with a different ``hatDelta1`` coupling, are refused by name."""
    be = rec.backend()
    model = order1.model
    other = rec.order2_computer(model, store).records(("gh_X", "F"))[1]
    assert other
    for graph in other:
        assert not be.supports(graph, B2)
        with pytest.raises(UnrecordedGraph, match="no record of the graph"):
            be.prepare(graph, model, B2)
    with pytest.raises(UnrecordedGraph):
        rec.order2_computer(model, store).laurent(("gh_X", "F"), *_fp_samples(model, ("gh_X", "F")))
    doubled = OrderStore(model.fields)
    for entry in store.entries():
        if entry.name == "hatDelta1":
            twice = {k: LocalFunctional.integrate(entry.coefficient(*k).scale(2)) for k in entry.keys}
            entry = dataclasses.replace(entry, laurent=twice)
        doubled.add(entry)
    (c_prime,) = [g for g in rec.order2_computer(model, doubled).records(toy.TOY_CLASS)[1] if g.loops == 1]
    assert not be.supports(c_prime, B2)
    with pytest.raises(UnrecordedGraph, match="vertex value differs"):
        be.prepare(c_prime, model, B2)


def _fp_samples(model, cls, values=None, dimension=4):
    fp = Fingerprinter(model, default_field(), dimension, values=toy.VALUES if values is None else values)
    return fp, fp.samples(list(cls), 2)


@pytest.mark.parametrize(
    "request_, what",
    [
        (LoopRequest(order=2, bookkeeping="A"), "bookkeeping A"),
        (LoopRequest(order=1, bookkeeping="B"), "order 1"),
        (LoopRequest(order=3, bookkeeping="B"), "order 3"),
        (LoopRequest(), "order 1"),
        (LoopRequest(order=2, bookkeeping="B", exact=True), "exact finite parts"),
        (LoopRequest(order=2, bookkeeping="B", records=True), "per-element records"),
    ],
)
def test_a_request_without_records_is_refused(order1, store, request_, what):
    be = rec.backend()
    graph = _graphs(order1, store, toy.TOY_CLASS)["(a)"]
    assert not be.supports(graph, request_)
    with pytest.raises(UnrecordedSetting, match=what):
        be.prepare(graph, order1.model, request_)


def test_another_bookkeeping_and_an_exact_request_are_refused_through_the_class_computer(order1, store):
    model = order1.model
    with pytest.raises(UnrecordedSetting, match="bookkeeping A"):
        rec.order2_computer(model, store, "A").laurent(toy.TOY_CLASS, *_fp_samples(model, toy.TOY_CLASS))
    with pytest.raises(BookkeepingError, match="exact"):
        rec.order2_computer(model, store).laurent(
            toy.TOY_CLASS, *_fp_samples(model, toy.TOY_CLASS), LoopRequest(order=2, bookkeeping="B", exact=True)
        )


def test_another_model_parameter_point_or_class_is_refused(order1, store):
    be = rec.backend()
    model = order1.model
    graph = _graphs(order1, store, toy.TOY_CLASS)["(a)"]
    other = model_from_dict({**toy.TOY_DOC, "name": "toy_two_loop_other"})
    with pytest.raises(UnrecordedSetting, match="model 'toy_two_loop_other'"):
        be.prepare(graph, other, B2)
    pg = be.prepare(graph, model, B2)
    fp, smp = _fp_samples(model, toy.TOY_CLASS, values={**toy.VALUES, "gA": 11})
    with pytest.raises(UnrecordedSetting, match="parameter gA"):
        be.evaluate(pg, fp, smp)
    fp = Fingerprinter(model, default_field(), 4)  # random parameter values
    with pytest.raises(UnrecordedSetting, match="parameter"):
        be.evaluate(pg, fp, fp.samples(list(toy.TOY_CLASS), 2))
    fp, smp = _fp_samples(model, rec.ORIENTATIONS[1])
    with pytest.raises(UnrecordedSetting, match="samples of the legs"):
        be.evaluate(pg, fp, smp)


# ---------------------------------------------------------------------------------------------- negative controls
def _altered(mutate) -> dict:
    doc = copy.deepcopy(rec.records())
    mutate(doc)
    return doc


def _first(doc, label="(a)"):
    return next(g for g in doc["graphs"] if g["label"] == label and tuple(g["class"]) == toy.TOY_CLASS)


def test_an_altered_record_fails_the_comparison(order1, store, norm):
    """Negative control: (a)'s ``eta/eps`` key at ``gbar`` shifted by ``1/432`` of its factor is served (it is a
    valid record) but no longer equals ``-i N_gamma N_cog`` times the oracle, and the class sum's finite readout
    moves away from ``-5/432``."""

    def shift(doc):
        entry = _first(doc)["keys"]["1,1"]["gbar"]
        entry["im"] = str(Fraction(entry["im"]) - norm[toy.TOY_CLASS].kappa * Fraction(1, 432))

    be = RecordedLaurentBackend(_altered(shift))
    assert be.cache_id != rec.backend().cache_id
    cls = toy.TOY_CLASS
    kappa = norm[cls].kappa
    graph = _graphs(order1, store, cls)["(a)"]
    pg = be.prepare(graph, order1.model, B2)

    def values(fp, smp):
        return dict(be.evaluate(pg, fp, smp).coefficients)

    got = rec.fit(order1.model, values, rec.outer_structures(order1.model), cls)
    expect = rec.times(rec.oracle_keys_now("(a)"), Fraction(0), -kappa)
    assert got != expect and got[(1, 2)] == expect[(1, 2)] and got[(1, 1)]["ghat"] == expect[(1, 1)]["ghat"]
    total = rec.physical(rec.served(order1.model, cls, computer=rec.order2_computer(order1.model, store, be=be)))
    assert total[(1, 1)] != (Fraction(0), -kappa * CITED["S_B"][(1, 1)])


def test_records_that_break_c1_or_the_support_are_refused():
    """Negative controls on reading: a logarithm at a pole key (check C1), a finite key in records without exact
    finite parts, a listed key with a zero coefficient, an unknown structure, and a graph recorded twice."""

    def log_at_pole(doc):
        _first(doc)["transcendental"] = {"L": {"1,1": {"gbar": {"re": "1", "im": "0"}}}}

    with pytest.raises(NonLocalReadout, match="C1"):
        RecordedLaurentBackend(_altered(log_at_pole))

    def finite_key(doc):
        _first(doc)["keys"]["1,0"] = {"gbar": {"re": "1", "im": "0"}}

    with pytest.raises(ValueError, match="finite key"):
        RecordedLaurentBackend(_altered(finite_key))

    def zero_key(doc):
        _first(doc)["keys"]["2,2"] = {"gbar": {"re": "0", "im": "0"}}

    with pytest.raises(ValueError, match="zero coefficient"):
        RecordedLaurentBackend(_altered(zero_key))

    def unknown_structure(doc):
        _first(doc)["keys"]["1,1"]["g"] = {"re": "1", "im": "0"}

    with pytest.raises(ValueError, match="unknown structure"):
        RecordedLaurentBackend(_altered(unknown_structure))

    def twice(doc):
        doc["graphs"].append(copy.deepcopy(_first(doc)))

    with pytest.raises(ValueError, match="recorded twice"):
        RecordedLaurentBackend(_altered(twice))


def test_a_class_that_is_not_the_legs_is_refused_when_served(order1, store):
    """A record whose ``class`` no longer matches its legs (changed after reading) is refused by ``prepare`` and
    ``evaluate`` (``MalformedRecords``); at reading the same is refused in ``test_recorded_backend.py``."""
    doc = _altered(lambda d: None)
    be = RecordedLaurentBackend(doc)
    graph = _graphs(order1, store, toy.TOY_CLASS)["(a)"]
    pg = be.prepare(graph, order1.model, B2)
    _first(doc)["class"] = list(reversed(_first(doc)["class"]))
    with pytest.raises(MalformedRecords, match="is not the fields of its legs"):
        be.prepare(graph, order1.model, B2)
    fp, smp = _fp_samples(order1.model, toy.TOY_CLASS)
    with pytest.raises(MalformedRecords, match="is not the fields of its legs"):
        be.evaluate(pg, fp, smp)


def test_a_log_at_a_pole_in_served_data_fails_check_c1_of_the_class_computer(order1, store):
    """Check C1 of the class computer sees a transcendental monomial in served pole data (a back-end that skipped
    its own check): the class sum is refused naming the graph."""
    doc = _altered(lambda d: None)
    be = RecordedLaurentBackend(doc)
    record = be._records[next(i for i, g in enumerate(doc["graphs"]) if g is _first(doc))]
    object.__setattr__(record, "transcendental", {"L": {(1, 1): {"gbar": (Fraction(1), Fraction(0))}}})
    with pytest.raises(NonLocalReadout, match="check C1"):
        rec.order2_computer(order1.model, store, be=be).laurent(
            toy.TOY_CLASS, *_fp_samples(order1.model, toy.TOY_CLASS)
        )
