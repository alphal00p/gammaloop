"""The two-loop toy at order 2 through the GammaLoop back-end (:mod:`hepkit_renorm.gammaloop_backend`, package
``gl_adapter``; WP3 ``gl_adapter`` gate items (i), (ii), (iv), (v); gl_cli contract 13 section 3.1).

The route: the package writes the toy's bookkeeping-B* insertion model itself (:func:`hepkit_renorm.output.
insertion_model` of the order-1 store at target 2: the remainder ``hatDelta1`` hatted, its coupling
``i (16 pi^2)^-1 v``), generates the order-2 graphs of the class ``(E, gh_X)`` with HepKIT (graph (a), two loops, and
(c'), one loop with ``hatDelta1``; the bookkeeping-A graphs with ``bd_deltaS1``, ``bd_DeltaS1`` left out), runs them
through ``renormalize --records`` and translates every record with its OWN loop count and the loop factor of its
inserted couplings (:func:`~hepkit_renorm.gammaloop_backend.inserted_order_factor`); the class sum applies
``(-i)^(2 - L)`` (:meth:`~hepkit_renorm.laurent.Laurent.in_order`).

Without a binary the records of the binary are served by the stand-in binary of ``test_gammaloop_backend.py``
(``data/gammaloop_records/toy_order2.json.gz``, ``toy_order2_full_minus_barred.json.gz``, with provenance). With
``HEPKIT_RENORM_GAMMALOOP=<binary>`` the same graphs run through the binary.

References, computed at test time, never typed in: the per-graph records of ``exact_ref`` (``records_order2.json``,
package units, checked there against the oracle) and the oracle ``toy_nested.py`` (:func:`toy_two_loop.recorded.
oracle_physical`); ``kappa = 2 gF gD gA gB`` from :data:`toy_two_loop.model.VALUES`. At order 2 both graphs and the
class sum are ``-i kappa`` times the oracle: the physical keys are ``-i kappa`` times the report's ``1/72``
(``eta/eps^2``) and ``-5/432`` (``eta/eps``).

The store the back-end writes from is the toy's order-1 store (:func:`toy_two_loop.model.order1_store`) at target 2
with ``S0`` WITHOUT its BRST source term ``src_X d gh_X``: the package's writer cannot write a source whose field has
no vertex (``KeyError: 'X'`` in ``output._Layout.particle_name``; the toy's ``X`` couples to nothing), and the source
enters no graph of the toy's classes (a writer limitation, reported by ``gl_adapter``).
"""

from __future__ import annotations

import dataclasses
import json
import os
import re
from fractions import Fraction

import pytest
from conftest import DATA
from symbolica import E, Expression, S

pytestmark = [
    pytest.mark.requires_licence,
    pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning"),
]

BINARY = os.environ.get("HEPKIT_RENORM_GAMMALOOP")
try:  # the order loop of the driver (bmhv-order-l 8ccbbba9d, package driver_orders): its toy fixture and helpers
    from test_driver_orders import TOY_REASON, _equal, _expected, _functional, toy  # noqa: F401

    HAS_ORDER_LOOP = True
except ImportError:  # a line without the order loop of the driver
    HAS_ORDER_LOOP = False
RECORDS = DATA / "gammaloop_records"
needs_binary = pytest.mark.skipif(BINARY is None, reason="HEPKIT_RENORM_GAMMALOOP (a GammaLoop binary) is not set")


@pytest.fixture(scope="module")
def split():
    from symbolica.community import hepkit

    doc = hepkit.Process.generate_diagrams.__doc__ or ""
    if "lorentz_spaces" not in doc or "total_loop_order" not in doc:
        pytest.skip("the installed HepKIT has no split Lorentz spaces (wheel of this branch needed)")


@pytest.fixture(scope="module")
def order1():
    from toy_two_loop import model as toy

    return toy.derive_order1()


def toy_store(order1, *, remainder: str = "hatted"):
    """The toy's order-1 store at target 2 for the GammaLoop route (module docstring); ``remainder`` ``"hatted"``
    (as stored) or ``"full_minus_barred"`` (``ghat -> g - gbar`` in ``hatDelta1``: the stored-form control)."""
    from hepkit_renorm import tensors as tn
    from hepkit_renorm.functional import LocalFunctional
    from hepkit_renorm.store import OrderStore
    from toy_two_loop import model as toy

    model = order1.model
    store = OrderStore(model.fields, target=2)
    for e in toy.order1_store(order1).entries():
        if e.name == "S0":
            e = dataclasses.replace(e, laurent={0: e.coefficient(0, 0) - order1.brst.external})
        if e.name == "hatDelta1" and remainder == "full_minus_barred":
            a, b = S("a_"), S("b_")
            expr = e.coefficient(0, 0).expr.replace(
                tn.HEADS["ghat"](a, b), tn.HEADS["g"](a, b) - tn.HEADS["gbar"](a, b)
            )
            e = dataclasses.replace(e, laurent={(0, 0): LocalFunctional(model.fields, expr)})
        store.add(e)
    return store


def written_insertion_model(model, store):
    """The format-2 insertion model of ``store`` as the driver writes it for the back-end (one ``insertion_model``
    call; the back-end never writes one: review of gl_adapter, Q1). Written here, in the tests only."""
    from hepkit_renorm.matching import feynman_gauge
    from hepkit_renorm.output import WriterOptions, insertion_model

    return insertion_model(model, store, WriterOptions(schema="v2", substitutions=feynman_gauge(model)))


def make_backend(order1, store, binary, workdir, *, written=None, **kw):
    from hepkit_renorm.gammaloop_backend import GammaLoopBackend
    from toy_two_loop import model as toy

    kw.setdefault("families", toy.families(order1.model, store, 2, "B"))
    return GammaLoopBackend(
        order1.model,
        store,
        binary,
        workdir,
        order=2,
        classes=[toy.TOY_CLASS],
        insertion_model=written if written is not None else written_insertion_model(order1.model, store),
        **kw,
    )


def make_computer(order1, store, backend):
    from hepkit_renorm.class_results import ClassComputer
    from hepkit_renorm.diagrams import graph_propagators
    from toy_two_loop import model as toy

    model = order1.model
    return ClassComputer(
        model,
        store,
        2,
        backend=backend,
        families=toy.families(model, store, 2, "B"),
        propagators=graph_propagators(model, store),
        bookkeeping="B",
    )


def stand_in(tmp_path, monkeypatch, name: str):
    """The stand-in binary of ``test_gammaloop_backend.py`` serving the recorded fixture ``name`` (keyed with the
    model's fingerprint blanked, so that a test may change the VALUE of a written coupling: the DOT holds its name),
    with the capabilities of the binary of contract 13 (``max_vacuum_loops`` 3, ``--wall-limit``)."""
    from test_gammaloop_backend import StandIn, recorded

    doc, records = recorded(name)
    assert doc["blank"] == ["model_fingerprint"]
    binary = StandIn(tmp_path / "binary", monkeypatch)
    binary.serve(
        records,
        doc["gammaloop_id"],
        blank=tuple(doc["blank"]),
        capabilities={"max_vacuum_loops": 3, "options": ["records", "symbolic-couplings", "resume", "wall-limit"]},
    )
    return binary, doc


def evaluate(order1, store, backend):
    """``(per graph {name: (loops, Values)}, class sum Values, {L: stratum sum Values})`` of the class ``(E, gh_X)``
    at order 2 through ``backend`` (every graph prepared, fitted on the two structures of the records)."""
    from hepkit_renorm.backend import LoopRequest
    from toy_two_loop import model as toy
    from toy_two_loop import recorded as rec

    model = order1.model
    cc = make_computer(order1, store, backend)
    _, graphs = cc.records(toy.TOY_CLASS)
    prepared = backend.prepare_many(graphs, model, LoopRequest(order=2, bookkeeping="B"))
    structs = rec.outer_structures(model)
    per = {}
    strata: dict[int, dict] = {}
    for pg in prepared:
        own = rec.fit(
            model, lambda fp, smp, pg=pg: dict(backend.evaluate(pg, fp, smp).coefficients), structs, toy.TOY_CLASS
        )
        at_order = rec.fit(
            model,
            lambda fp, smp, pg=pg: dict(backend.evaluate(pg, fp, smp).in_order(2, fp).coefficients),
            structs,
            toy.TOY_CLASS,
        )
        per[pg.graph.name] = (pg.loops, own)
        strata[pg.loops] = rec.add(strata.get(pg.loops, {}), at_order)
    total = rec.fit(
        model, lambda fp, smp: dict(cc.laurent(toy.TOY_CLASS, fp, smp).coefficients), structs, toy.TOY_CLASS
    )
    return per, total, strata


def only_hatted_slots(structure: str) -> bool:
    """Whether every Lorentz slot of a written structure (``P(slot, leg)``, ``Metric(slot, slot)``) is hatted,
    ``Hat(..)``: no full (unwrapped) and no barred (``Bar(..)``) slot."""
    opened = len(re.findall(r"\b(?:P|Metric)\(", structure))
    first = re.findall(r"\b(?:P|Metric)\((\w+)\(", structure)
    second = re.findall(r"\bMetric\(\w+\((?:\w+\(-?\d+\)|-?\d+)\),(\w+)\(", structure)
    return (
        opened > 0
        and len(first) == opened
        and len(second) == structure.count("Metric(")
        and all(h == "Hat" for h in first + second)
    )


def kappa():
    from toy_two_loop import model as toy

    v = toy.VALUES
    return 2 * v["gF"] * v["gD"] * v["gA"] * v["gB"]


def expected_physical(eps1: Fraction) -> dict:
    """The physical keys of the class sum, ``-i kappa`` times the oracle's ``S_B`` with its ``eta/eps`` coefficient
    replaced by ``eps1`` (the wrong values of the controls)."""
    from toy_two_loop import recorded as rec

    s_b = rec.oracle_physical()["S_B"]
    assert s_b == {(1, 2): Fraction(1, 72), (1, 1): Fraction(-5, 432)}  # the report's numbers, from the oracle now
    keys = {(1, 2): s_b[(1, 2)], (1, 1): eps1}
    return {rk: (Fraction(0), -kappa() * v) for rk, v in keys.items()}


def exact_records():
    """``{graph name: Values}`` of ``exact_ref``'s records of the class ``(E, gh_X)`` in its leg order."""
    from toy_two_loop import model as toy
    from toy_two_loop import recorded as rec

    doc = rec.records()
    return {g["name"]: rec.recorded_values(g) for g in doc["graphs"] if tuple(g["class"]) == toy.TOY_CLASS}


def check_exact(per, total, strata):
    from toy_two_loop import recorded as rec

    exact = exact_records()
    assert sorted(per) == sorted(exact) and sorted(loops for loops, _ in per.values()) == [1, 2]
    for name, (_, values) in per.items():
        assert values == exact[name], name
    assert rec.physical(total) == expected_physical(Fraction(-5, 432))
    assert rec.add(strata[1], strata[2]) == total
    (a,) = [v for loops, v in per.values() if loops == 2]
    assert strata[2] == a  # the two-loop stratum is graph (a), unchanged by in_order


# ---------------------------------------------------------------------------------------------- the written model
def test_the_writer_writes_the_remainder_hatted_with_the_loop_factor_in_its_coupling(
    split, order1, tmp_path, monkeypatch
):
    """The insertion model the back-end writes (contract 13 section 3.1, FACTS 2026-12-01 11:21 and 14:58 UTC):
    ``hatDelta1`` is ONE vertex rule ``gh_X F`` of loop order 1 and role ``breaking`` whose Lorentz structure has only
    hatted slots (``Hat(..)``), and its coupling is ``i (16 pi^2)^-1 v`` with ``v`` the coefficient of the stored
    entry in units (``-14/3`` = ``N_gamma`` times the oracle's ``Evan N1 = khat^2/6`` on ``-phat^2``); the
    bookkeeping-A vertices are in the file and never in a graph of the B* set; no singular counterterm enters (forest
    form)."""
    from hepkit_renorm import tensors as tn

    binary, _ = stand_in(tmp_path, monkeypatch, "toy_order2.json.gz")
    store = toy_store(order1)
    backend = make_backend(order1, store, binary.binary, tmp_path / "work")
    data = backend.written.data
    rules = {r["name"]: r for r in data["vertex_rules"]}
    (hat,) = [r for r in rules.values() if r.get("operator") == "hatDelta1"]
    assert (hat["particles"], hat["loop_order"], hat["role"]) == (["gh_X", "F"], 1, "breaking")
    lorentz = {x["name"]: x["structure"] for x in data["lorentz_structures"]}
    assert all(only_hatted_slots(lorentz[name]) for name in hat["lorentz_structures"])
    (coupling,) = {c for row in hat["couplings"] for c in row}
    value = backend.couplings[coupling]
    v = (value * 16 * Expression.PI**2 / tn.I).expand()
    assert v == E("-14/3"), value
    entry = next(e for e in store.entries() if e.name == "hatDelta1")
    assert tn.contains_head(entry.coefficient(0, 0).expr, tn.HEADS["ghat"])
    assert {r.get("operator") for r in rules.values()} >= {"bd_deltaS1", "bd_DeltaS1", "hatDelta1", "deltaS1"}


# ---------------------------------------------------------------------------------------------- recorded records
def test_the_toy_at_order_two_equals_the_exact_records(split, order1, tmp_path, monkeypatch):
    """Gate item (i) of WP3 gl_adapter (M2) on recorded records of the binary: both graphs per key and structure
    (``pbar^2`` and ``phat^2``) equal ``exact_ref``'s records in the package's units, absolutely; the class sum's
    physical keys are ``-i kappa x (1/72, -5/432)``; the two strata (``L = 2``: graph (a); ``L = 1``: (c') after
    ``in_order``) add up to the class sum; the bookkeeping-A graphs were left out by name; every record names its
    key form."""
    binary, doc = stand_in(tmp_path, monkeypatch, "toy_order2.json.gz")
    store = toy_store(order1)
    backend = make_backend(order1, store, binary.binary, tmp_path / "work")
    per, total, strata = evaluate(order1, store, backend)
    check_exact(per, total, strata)
    assert backend.statistics["skipped_other_bookkeeping"] == 2 and not backend.incomplete()
    assert backend.statistics["key_forms"] == {"raw_dummies_renamed/1": 2} and doc["diagrams"] == 2
    assert all("--wall-limit 3600" in c for c in binary.calls())


@pytest.mark.parametrize(
    "factor, eps1",
    [
        # the per-order bookkeeping of the forest's own toy test: GC = c^l v (c = -i/(16 pi^2)), i.e. minus the
        # contract's i (16 pi^2)^-1 v, with each record divided by its own N_L: the contract's -29/432
        (-1, Fraction(-29, 432)),
        # the engine test's GC_HATDELTA1 = c on a vertex WITHOUT its 1/6 (six times the per-order value): -89/432
        (-6, Fraction(-89, 432)),
    ],
)
def test_mixed_conventions_give_the_known_wrong_values(split, order1, tmp_path, monkeypatch, factor, eps1):
    """gl_cli contract 13, section 3.1, item 5: the coupling of the remainder in the other bookkeeping (``c v`` with
    each record divided by its own ``N_L``) gives ``-29/432`` at ``eta/eps``, and ``6 c v`` gives ``-89/432``; graph (a)
    and the double pole are unchanged. The records are the same (the DOT holds coupling names, not values): only the
    written coupling changes."""
    from toy_two_loop import recorded as rec

    binary, _ = stand_in(tmp_path, monkeypatch, "toy_order2.json.gz")
    store = toy_store(order1)
    backend = make_backend(order1, store, binary.binary, tmp_path / "work")
    (hat,) = [r for r in backend.written.data["vertex_rules"] if r.get("operator") == "hatDelta1"]
    (name,) = {c for row in hat["couplings"] for c in row}
    for c in backend.written.data["couplings"]:
        if c["name"] == name:
            c["expression"] = f"({factor})*({c['expression']})"
            c["laurent"]["terms"]["0"] = f"({factor})*({c['laurent']['terms']['0']})"
    backend._model_written()
    _, total, _ = evaluate(order1, store, backend)
    assert rec.physical(total) == expected_physical(eps1)


def test_a_coupling_without_its_loop_factor_is_refused(split, order1, tmp_path, monkeypatch):
    """The two halves travel together (contract 13): the remainder's coupling written without ``(16 pi^2)^-1``
    leaves ``pi`` after the back-end's factor ``(16 pi^2)^(l - L)``: the graph (c') is refused by name
    (``TranslationError``), never served; graph (a) is served."""
    from hepkit_renorm.backend import LoopRequest
    from hepkit_renorm.gammaloop_backend import IncompleteClass
    from toy_two_loop import model as toy

    binary, _ = stand_in(tmp_path, monkeypatch, "toy_order2.json.gz")
    store = toy_store(order1)
    backend = make_backend(order1, store, binary.binary, tmp_path / "work")
    (hat,) = [r for r in backend.written.data["vertex_rules"] if r.get("operator") == "hatDelta1"]
    (name,) = {c for row in hat["couplings"] for c in row}
    for c in backend.written.data["couplings"]:
        if c["name"] == name:
            c["expression"] = c["laurent"]["terms"]["0"] = "(-14/3)*1𝑖"
    backend._model_written()
    _, graphs = make_computer(order1, store, backend).records(toy.TOY_CLASS)
    request = LoopRequest(order=2, bookkeeping="B")
    with pytest.raises(IncompleteClass, match="TranslationError") as info:
        backend.prepare_many(graphs, order1.model, request)
    ((_, graph, outcomes),) = info.value.graphs
    assert "hatDelta1" in graph and "pi left after the loop factor of the inserted couplings" in outcomes[0].detail
    two_loop = [g for g in graphs if g.loops == 2]
    assert len(backend.prepare_many(two_loop, order1.model, request)) == 1


def test_a_tagged_coupling_shifts_every_key_of_its_graph(split, order1, tmp_path, monkeypatch):
    """WP3 gl_adapter gate (ii), the ``eta`` commutation of the translator: the remainder's coupling multiplied by
    ``eta`` (a key ``(1, 0)`` of a B* remainder, written as a tagged coupling and kept symbolic by the record) moves
    every key ``(r, k)`` of (c') to ``(r + 1, k)`` with the same values; graph (a) is unchanged."""
    binary, _ = stand_in(tmp_path, monkeypatch, "toy_order2.json.gz")
    store = toy_store(order1)
    plain = make_backend(order1, store, binary.binary, tmp_path / "plain")
    tagged = make_backend(order1, store, binary.binary, tmp_path / "tagged")
    (hat,) = [r for r in tagged.written.data["vertex_rules"] if r.get("operator") == "hatDelta1"]
    (name,) = {c for row in hat["couplings"] for c in row}
    tag = tagged.written.data["regularization"]["evanescent_tag"]
    for c in tagged.written.data["couplings"]:
        if c["name"] == name:
            c["expression"] = f"{tag}*({c['expression']})"
            c["laurent"]["terms"]["0"] = f"{tag}*({c['laurent']['terms']['0']})"
    tagged._model_written()
    per_plain, _, _ = evaluate(order1, store, plain)
    per_tagged, _, _ = evaluate(order1, store, tagged)
    for name_, (loops, values) in per_plain.items():
        shifted = {(r + 1, k): v for (r, k), v in values.items()} if loops == 1 else values
        assert per_tagged[name_][1] == shifted, name_


def test_the_full_minus_barred_remainder_gives_minus_17_over_432(split, order1, tmp_path, monkeypatch):
    """The stored-form rule (FACTS 2026-12-01 11:21, 14:58 UTC) through the back-end: the same remainder written
    "full minus barred" (``g - gbar`` for ``ghat``) is a different vertex for the engine at two loops: on records of
    the binary (``toy_order2_full_minus_barred.json.gz``) the class sum has ``-17/432`` at ``eta/eps`` instead of
    ``-5/432`` (its (c') loses the tagged key), while the package's own one-loop back-end, which splits a full metric,
    gives the same (c') for both forms."""
    from hepkit_renorm.backend import LoopRequest
    from hepkit_renorm.loops import OneLoopBackend
    from toy_two_loop import model as toy
    from toy_two_loop import recorded as rec

    binary, _ = stand_in(tmp_path, monkeypatch, "toy_order2_full_minus_barred.json.gz")
    store = toy_store(order1, remainder="full_minus_barred")
    backend = make_backend(order1, store, binary.binary, tmp_path / "work")
    (hat,) = [r for r in backend.written.data["vertex_rules"] if r.get("operator") == "hatDelta1"]
    lorentz = {x["name"]: x["structure"] for x in backend.written.data["lorentz_structures"]}
    assert not any(only_hatted_slots(lorentz[n]) for n in hat["lorentz_structures"])  # full and barred slots
    per, total, _ = evaluate(order1, store, backend)
    assert rec.physical(total) == expected_physical(Fraction(-17, 432))
    exact = exact_records()
    for name, (loops, values) in per.items():
        assert (values == exact[name]) == (loops == 2), name
    # the package's own one-loop back-end cannot tell the two forms apart on (c')
    model = order1.model
    structs = rec.outer_structures(model)
    one = OneLoopBackend()
    values = []
    for form in ("hatted", "full_minus_barred"):
        st = toy_store(order1, remainder=form)
        cc = make_computer(order1, st, one)
        _, graphs = cc.records(toy.TOY_CLASS)
        (c_prime,) = [g for g in graphs if g.loops == 1]
        pg = one.prepare(c_prime, model, LoopRequest(order=2, bookkeeping="B"))
        values.append(
            rec.fit(model, lambda fp, smp, pg=pg: dict(one.evaluate(pg, fp, smp).coefficients), structs, toy.TOY_CLASS)
        )
    assert values[0] == values[1] == exact[c_prime.name]


# ---------------------------------------------------------------------------------------------- refusals
def test_bookkeeping_a_and_laurent_couplings_are_refused(split, order1, tmp_path, monkeypatch):
    """WP3 gl_adapter gate items (iv) and (v): a bookkeeping-A request at order 2 is refused with
    :class:`~hepkit_renorm.backend.BookkeepingError` (its inserted couplings carry ``eps`` keys, DESIGN_R3 T9); a graph
    with a vertex of a Laurent coupling (an ``eps^-1`` or an ``eps^+1`` key) is refused naming the vertex; a written
    coupling with such a term is refused by the translator naming the coupling; a request of another order, of
    complete finite parts, or a graph whose inserted order does not make up the order is refused."""
    from hepkit_renorm.backend import BookkeepingError, LoopRequest
    from hepkit_renorm.extraction import TranslationError
    from hepkit_renorm.graphs import GraphRecord
    from toy_two_loop import model as toy

    binary, _ = stand_in(tmp_path, monkeypatch, "toy_order2.json.gz")
    store = toy_store(order1)
    backend = make_backend(order1, store, binary.binary, tmp_path / "work")
    model = order1.model
    _, graphs = make_computer(order1, store, backend).records(toy.TOY_CLASS)
    with pytest.raises(BookkeepingError, match="bookkeeping A at order 2"):
        backend.prepare_many(graphs, model, LoopRequest(order=2, bookkeeping="A"))
    assert not backend.supports(graphs[0], LoopRequest(order=2, bookkeeping="A"))
    assert not backend.supports(graphs[0], LoopRequest(order=2, bookkeeping="B", exact=True))
    with pytest.raises(NotImplementedError, match="order 1"):
        backend.prepare_many(graphs, model, LoopRequest(order=1))
    (c_prime,) = [g for g in graphs if g.loops == 1]
    k = next(n for n, v in enumerate(c_prime.vertices) if v.order == 1)
    for power in (-1, 1):
        v = c_prime.vertices[k]
        laurent = {(0, power): v.value, (0, 0): v.value}
        bad = dataclasses.replace(
            c_prime,
            vertices=(*c_prime.vertices[:k], dataclasses.replace(v, laurent=laurent), *c_prime.vertices[k + 1 :]),
        )
        assert isinstance(bad, GraphRecord)
        with pytest.raises(NotImplementedError, match=f"vertex {k} .*Laurent coupling"):
            backend.prepare_many([bad], model, LoopRequest(order=2, bookkeeping="B"))
    unordered = dataclasses.replace(
        c_prime,
        vertices=(*c_prime.vertices[:k], dataclasses.replace(c_prime.vertices[k], order=0), *c_prime.vertices[k + 1 :]),
    )
    with pytest.raises(NotImplementedError, match="inserted vertices of total order 0 in a 1-loop graph of order 2"):
        backend.prepare_many([unordered], model, LoopRequest(order=2, bookkeeping="B"))
    (hat,) = [r for r in backend.written.data["vertex_rules"] if r.get("operator") == "hatDelta1"]
    (name,) = {c for row in hat["couplings"] for c in row}
    for power in ("-1", "1"):
        laurent = {"0": "(-7/24)*1𝑖*(pi)^(-2)", power: "(1/3)*1𝑖*(pi)^(-2)"}
        couplings = dict(backend.couplings.laurent)
        from hepkit_renorm.extraction import Couplings, ufo_scalar

        params = backend.couplings.parameters
        couplings[name] = {int(p): ufo_scalar(t, params) for p, t in laurent.items()}
        with pytest.raises(TranslationError, match=f"coupling {name} has Laurent terms eps\\^\\[{power}\\]"):
            Couplings(params, couplings)[name]


# ---------------------------------------------------------------------------------------------- the binary
@needs_binary
def test_the_toy_at_order_two_through_the_binary(split, order1, tmp_path):
    """Gate item (i) of WP3 gl_adapter through the binary itself: the toy at order 2 equals the exact records per
    graph, its class sum is ``-i kappa x (1/72, -5/432)``; the full-minus-barred remainder gives ``-17/432``."""
    from toy_two_loop import recorded as rec

    store = toy_store(order1)
    backend = make_backend(order1, store, BINARY, tmp_path / "hatted")
    check_exact(*evaluate(order1, store, backend))
    # the binary's key form under BMHV: raw relabelled dummies up to contract 13, canonical from contract 14 (its
    # capabilities name it per scheme); the values are the same either way (the translator decides by value)
    from hepkit_renorm.gammaloop_backend import gammaloop_capabilities

    form = gammaloop_capabilities(BINARY, tmp_path / "caps")["key_form"]
    assert backend.statistics["key_forms"] == {form["bmhv"] if isinstance(form, dict) else form: 2}
    fmb = toy_store(order1, remainder="full_minus_barred")
    backend = make_backend(order1, fmb, BINARY, tmp_path / "fmb")
    _, total, _ = evaluate(order1, fmb, backend)
    assert rec.physical(total) == expected_physical(Fraction(-17, 432))


def test_element_identifiers_and_numerators_of_the_toy_reach_python(split, order1, tmp_path, monkeypatch):
    """WP3 gl_adapter gate item (vi) and the C10 input: at record level ``numerators`` (records of the binary,
    ``toy_order2_numerators.json.gz``, elements kept) every forest element comes back with its ``CTIdentifier`` in
    package field names (graph (a): the child ``(F, gh_X)`` with the internal ``H`` line, pole part, and the
    two-loop root; (c'): its one-loop root with the breaking remainder vertex), the self-conjugate ``H`` read with
    either sign of its PDG code; the numerators at tag zero of the graph and of every ghost-number-1 element are 0;
    the values are those of the level ``elements``."""
    from test_gammaloop_backend import StandIn, recorded

    doc, records = recorded("toy_order2_numerators.json.gz")
    assert all(r["record_level"] == "numerators" for r in records.values())
    binary = StandIn(tmp_path / "binary", monkeypatch)
    binary.serve(
        records,
        doc["gammaloop_id"],
        blank=tuple(doc["blank"]),
        capabilities={"max_vacuum_loops": 3, "options": ["records", "symbolic-couplings", "resume", "wall-limit"]},
    )
    store = toy_store(order1)
    backend = make_backend(order1, store, binary.binary, tmp_path / "work", record_level="numerators")
    per, total, strata = evaluate(order1, store, backend)
    check_exact(per, total, strata)
    assert all("--record-level numerators" in c for c in binary.calls())
    ((_, by_key),) = backend.elements.items()
    elements = sorted(
        (
            e["loops"],
            e["dod"],
            e["prescription"] or "",
            tuple(e["ct_identifier"]["external"]),
            tuple(e["ct_identifier"]["internal"]),
        )
        for els in by_key.values()
        for e in els
    )
    assert elements == [
        (1, -1, "", ("E", "H", "gh_X"), ("F", "H", "S", "gh_X")),
        (1, -1, "", ("E", "H", "gh_X"), ("F", "H", "S", "gh_X")),
        (1, 1, "PolePart", ("E", "gh_X"), ("F", "S", "gh_X")),
        (1, 2, "PolePart", ("F", "gh_X"), ("H",)),
        (2, 1, "PolePart", ("E", "gh_X"), ("F", "H", "S", "gh_X")),
    ]
    assert all(e["ct_identifier"]["vertex_roles"] == ["breaking", "tree"] for els in by_key.values() for e in els)
    ((_, numerators),) = backend.numerators.items()
    values = [n["value"] for runs in numerators.values() for run in runs for n in run]
    assert len(values) == 5 and set(values) == {"0"}
    with pytest.raises(ValueError, match="record level"):
        make_backend(order1, store, binary.binary, tmp_path / "w", record_level="none")


@pytest.mark.skipif(not HAS_ORDER_LOOP, reason="the line has no order loop of the driver (driver_orders, 8ccbbba9d)")
def test_the_driver_loop_reads_the_toy_at_order_two_through_the_back_end(split, toy, tmp_path, monkeypatch):
    """The order loop of the driver (``run_from_store``, ``driver_orders``) at order 2 on the toy's class ``(gh_X,
    E)`` with this back-end over the records of the binary (``toy_order2_gh_x_e.json.gz``; the driver's leg order) in
    place of ``exact_ref``'s recorded back-end, added under a name of its own with the factory's capabilities: the
    readouts are those of the driver's own toy test, ``C_j = -i pole(j)`` and the finite part ``kappa`` times the
    oracle's ``S_B`` keys and ``X_2 = -175/36 gbar gh_X dd E`` (the report's ``1/72``, ``-5/432``). The back-end is
    built from the driver's store (``S0`` without its source term, module docstring) per class, as the driver asks."""
    from pathlib import Path

    from hepkit_renorm import driver
    from hepkit_renorm.driver import RunOptions, add_loop_backend, run_from_store
    from hepkit_renorm.functional import LocalFunctional
    from hepkit_renorm.gammaloop_backend import FACTORY_CAPABILITIES, INSERTION_MODEL_FORMS, GammaLoopBackend
    from hepkit_renorm.store import OrderStore
    from test_gammaloop_backend import StandIn, recorded

    doc, records = recorded("toy_order2_gh_x_e.json.gz")
    binary = StandIn(tmp_path / "binary", monkeypatch)
    binary.serve(
        records,
        doc["gammaloop_id"],
        blank=tuple(doc["blank"]),
        capabilities={"max_vacuum_loops": 3, "options": ["records", "symbolic-couplings", "resume", "wall-limit"]},
    )
    tm, rec, order1 = toy["toy"], toy["rec"], toy["order1"]
    built = []

    def factory(model, store, order, options):
        st = OrderStore(model.fields, target=store.target)
        for e in store.entries():
            if e.name == "S0":
                e = dataclasses.replace(e, laurent={0: e.coefficient(0, 0) - order1.brst.external})
            st.add(e)
        be = GammaLoopBackend(
            model,
            st,
            binary.binary,
            Path(options.output) / f"gammaloop_order{order}",
            order=order,
            insertion_model=written_insertion_model(model, st),
            families=tm.families(model, st, order, "B"),
            processes=1,
        )
        built.append(be)
        return be

    factory.capabilities = FACTORY_CAPABILITIES
    factory.insertion_model_forms = INSERTION_MODEL_FORMS  # the forms its translator reads (as the real factory)
    monkeypatch.setattr(driver, "ADDED_LOOP_BACKENDS", {})
    add_loop_backend("gammaloop_toy", factory)
    sel = {
        "order": 2,
        "ghost_number_0": [],
        "ghost_number_1": [["E", "gh_X"]],
        "through": "readouts",
        "reason": TOY_REASON,
    }
    options = RunOptions(
        output=tmp_path / "out",
        order=2,
        target=2,
        # the toy's hatDelta1 comes from the toy fixture, not from a fit of the loop: "not recorded", inserted on purpose
        insert_unverified=True,
        insert_unchecked=True,  # a fixture store: its checks are not recorded (as the driver's own toy test)
        coefficient_parameters=False,  # the toy has no all-order basis: its models are written in the direct form
        loop_backend="gammaloop_toy",
        classes=sel,
        cache=False,
        processes=1,
        structural=[toy["zero"]],
        fixed=tm.VALUES,
        basis=lambda ctx, g, classes: [e for c in classes for e in tm.class_elements(ctx, c, hats=True)],
        families=lambda model, store, order, bookkeeping: tm.families(model, store, order, bookkeeping),
    )
    result = run_from_store(toy["model"], toy["store"], options, brst=order1.brst)
    assert result.report.status == "partial" and len(built) == 1 and built[0].batch == []
    assert built[0].statistics["diagrams"] == 2 and not built[0].incomplete()
    model = toy["model"]
    got = json.loads((tmp_path / "out" / "toy_two_loop_order2_classes.json").read_text())["classes"]["gh_X E"]
    for j in (1, 2):
        expect = _expected(toy, lambda mono, r, k, j=j: k - r == j).scale(-1)
        for D in (4, 6):
            assert _equal(model, _functional(model, got["C"][str(j)]), LocalFunctional.integrate(expect), D), (j, D)
    for D in (4, 6):
        assert _equal(model, _functional(model, got["finite"]), _expected(toy, lambda mono, r, k: r == k), D)
    gbar = rec.outer_structures(model)["gbar"]
    x2 = LocalFunctional.integrate(gbar.scale(Expression.num(-175) / 36))
    assert _equal(model, _functional(model, got["X_loop"]), x2, 4)
    manifest = json.loads(next((tmp_path / "out").glob("*manifest*.json")).read_text())
    assert manifest["orders"]["2"]["loop_backend"]["identity"].startswith("GammaLoopBackend:")
