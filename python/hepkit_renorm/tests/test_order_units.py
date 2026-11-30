"""Order units, entry-level vertex families, class sums at order l, the per-graph check C1, the result cache at order
l and the classes of the forest elements (hepkit_renorm.laurent, .diagrams, .graphs, .class_results).

* A stub back-end that returns ``1 / eps`` per graph gives the class sum ``sum_G (-i)^(l - L_G)`` exactly: the only
  place where graphs of different loop numbers meet is :meth:`Laurent.in_order`.
* Chiral QED at order 2 on its order-1 store (made by the driver in the test): the graphs of the forest form are those
  of the vertex form without the graphs with a ``deltaS1`` vertex, class by class; the forest form has no ``deltaS1``
  family.
* Entries with keys ``(1, -1)`` or ``(1, 0), (2, 0)`` become one family each, whose rules (loop factor stripped)
  fingerprint and whose vertices carry the Laurent coupling; a super-renormalisable vertex with a numerical coupling
  gets its actual degree, an ``m^2`` coupling counts like a mass (the weighted degree of GENERAL_BOOKKEEPING 2.2).
* Requests: complete finite parts from a back-end without them are refused; check C1 names the graph whose pole data
  carry ``logM`` for a bookkeeping-B request, and not for an exact or an A request, nor at a key ``k <= 0``.
* The cache: one key per request at order 2; an order-1 key equals the formula of the parent commit (recomputed
  here); entries with a transcendental channel, ``k <= 0`` keys and the exact flag round-trip, an order-1 entry keeps
  its former fields.
* :func:`subgraph_classes`: the toy two-loop graph of sec:m-beyond has one divergent element, of ghost number 1 and
  degree 2; on the order-2 graphs of chiral QED the classes equal those of an independent brute force.
"""

from __future__ import annotations

import hashlib
import json
import os

import numpy as np
import pytest
from symbolica import Expression
from test_loopdata import QED, YUKAWA

from hepkit_renorm import model_from_dict
from hepkit_renorm import rules as rl
from hepkit_renorm import tensors as tn
from hepkit_renorm.action import gauge_kinetic
from hepkit_renorm.backend import ONE_LOOP, BookkeepingError, Capabilities, LoopBackend, LoopRequest, PreparedGraph
from hepkit_renorm.brst import BRST
from hepkit_renorm.class_results import CACHE_VERSION, ClassComputer, ResultCache, graph_digest, samples_digest
from hepkit_renorm.classes import leg_classes
from hepkit_renorm.diagrams import (
    VertexFamily,
    enumerate_graphs,
    graph_propagators,
    record,
    store_families,
    topology_key,
)
from hepkit_renorm.driver import RunOptions, renormalise
from hepkit_renorm.fingerprint import Fingerprinter
from hepkit_renorm.functional import Density, LocalFunctional, Occurrence
from hepkit_renorm.graphs import ExternalEnd, PropagatorEnd, subgraph_classes
from hepkit_renorm.laurent import Laurent, NonLocalReadout
from hepkit_renorm.loops import OneLoopBackend
from hepkit_renorm.orders import loop_factor
from hepkit_renorm.store import OrderStore, Role, StoreEntry, tree_store

pytestmark = pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning")

PROCESSES = int(os.environ.get("HEPKIT_RENORM_PROCESSES", "4"))


# ---------------------------------------------------------------------------------------------- stub back-ends
class Stub(LoopBackend):
    """Returns, per graph, ``1/eps`` (``c[0, 1] = 1``) in the units of its loop number, plus ``extra`` (a function of
    the graph name giving ``(coefficients, transcendental)`` as rationals)."""

    capabilities = Capabilities(max_order=4, bookkeepings=frozenset({"A", "B"}), exact_finite=False)

    def __init__(self, extra=None, exact: bool = False) -> None:
        self.extra = extra
        self.exact = exact
        if exact:
            self.capabilities = Capabilities(max_order=4, bookkeepings=frozenset({"A", "B"}), exact_finite=True)

    def supports(self, graph, request=ONE_LOOP) -> bool:
        return True

    def prepare(self, graph, model, request=ONE_LOOP) -> PreparedGraph:
        return PreparedGraph(graph, graph.loops, graph.superficial_degree(model.fields), 0, None)

    def evaluate(self, prepared, fingerprinter, samples) -> Laurent:
        f, n = fingerprinter.field, samples.n
        coeffs = {(0, 1): np.ones(n, dtype=np.int64)}
        trans = {}
        if self.extra is not None:
            more, tr = self.extra(prepared.graph.name)
            coeffs.update({rk: np.full(n, f(v), dtype=np.int64) for rk, v in more.items()})
            trans = {t: {rk: np.full(n, f(v), dtype=np.int64) for rk, v in per.items()} for t, per in tr.items()}
        return Laurent(prepared.loops, f, n, coeffs, trans, self.exact)


# ---------------------------------------------------------------------------------------------- fixtures
@pytest.fixture(scope="module")
def qed1(tmp_path_factory):
    """Chiral QED and its order-1 store, from the driver (about a minute)."""
    model = model_from_dict(QED)
    out = tmp_path_factory.mktemp("qed1")
    res = renormalise(model, RunOptions(output=out, processes=PROCESSES, pole_identity=False, schema="v2"))
    assert res.report.passed
    return model, res.store


def _name_key(top, fams):
    """The canonical key of a topology with the family names in place of the family indices (comparable between
    two family lists)."""
    return topology_key([(fams[f].name, c) for f, c in top.vertices], top.externals, top.lines)


SMALL = [("X", "X"), ("P", "Pbar"), ("X", "P", "Pbar"), ("X", "gh_X"), ("gh_X", "P", "Pbar")]


# ---------------------------------------------------------------------------------------------- order units
def test_stub_class_sum_is_the_sum_of_order_units(qed1):
    model, store = qed1
    stub = Stub()
    comp = ClassComputer(model, store, 2, backend=stub)
    for fields in (("X", "gh_X"), ("X", "X")):
        _, recs = comp.records(fields)
        loops = sorted({g.loops for g in recs})
        assert loops == [1, 2]  # one-loop graphs with a DeltaS1 vertex and two-loop graphs
        for i_sign in (1, -1):
            fp = Fingerprinter(model, dimension=6, seed=3, i_sign=i_sign)
            smp = fp.samples(list(fields), 2)
            p = fp.field.p
            minus_i = (-fp.rep.i) % p
            want = sum(pow(minus_i, 2 - g.loops, p) for g in recs) % p
            lau = comp.laurent(fields, fp, smp)
            assert lau.loops == 2 and set(lau.coefficients) == {(0, 1)}
            assert np.array_equal(lau.coefficient(0, 1) % p, np.full(2, want))
            assert want != len(recs) % p  # the phases matter


def test_forest_form_is_the_vertex_form_without_deltaS1(qed1):
    model, store = qed1
    assert [e.name for e in store.entries(max_loop_order=1, roles=[Role.CT_SINGULAR])] == ["deltaS1"]
    props = graph_propagators(model, store)
    forest = store_families(model, store, 2, "B", form="forest")
    vertex = store_families(model, store, 2, "B", form="vertex")
    assert "deltaS1" not in [f.name for f in forest] and "deltaS1" in [f.name for f in vertex]
    assert [f.name for f in forest] == [f.name for f in vertex if f.name != "deltaS1"]
    with_ct = 0
    for fields in SMALL:
        g = sum(model.fields[f].ghost_number for f in fields)
        ef = enumerate_graphs(model, fields, forest, props, order=2, insertions=g)
        ev = enumerate_graphs(model, fields, vertex, props, order=2, insertions=g)
        keys_f = {_name_key(t, forest) for t in ef.topologies}
        keep = [t for t in ev.topologies if all(vertex[f].name != "deltaS1" for f, _ in t.vertices)]
        with_ct += len(ev.topologies) - len(keep)
        assert keys_f == {_name_key(t, vertex) for t in keep}, fields
        assert len(keys_f) == len(ef.topologies)
    assert with_ct > 0


def test_families_of_laurent_entries_fingerprint(qed1):
    """Keys (1, -1) and (0, -1), and the eta-polynomial (1, 0), (2, 0): one family each, rules in units."""
    model, _ = qed1
    brst = BRST(model)
    store = tree_store(model, brst)
    kin = gauge_kinetic(model)
    k_x = LocalFunctional.integrate(Density.from_monomials(model.fields, list(kin.monomials())))
    lf = loop_factor(1)
    store.add(StoreEntry("T1", 1, Role.CT_FINITE, {(1, -1): k_x.scale(lf * 3), (0, -1): k_x.scale(lf)}, "", "B"))
    store.add(StoreEntry("E1", 1, Role.CT_FINITE, {(1, 0): k_x.scale(lf * 2), (2, 0): k_x.scale(lf * 5)}, "", "B"))
    fams = {f.name: f for f in store_families(model, store, 2)}
    t1, e1 = fams["T1"], fams["E1"]
    assert t1.keys == ((0, -1), (1, -1)) and e1.keys == ((1, 0), (2, 0)) and not t1.rules and not e1.rules
    assert e1.power == 0 and t1.power == -1  # the power of eps the keys share
    two = VertexFamily(
        "two", {}, {(0, -1): t1.laurent_rules[(0, -1)], (0, -2): t1.laurent_rules[(0, -1)]}, t1.dimension
    )
    with pytest.raises(ValueError):
        _ = two.power  # keys with two powers of eps: no single power
    fp = Fingerprinter(model, dimension=6, seed=9)
    cls = ("X", "X")
    smp = fp.samples(list(cls), 3)
    ref = fp.evaluate(rl.vertex_rule(k_x, cls, model.simplifier()).value, smp) % fp.field.p
    assert np.any(ref)
    for fam, factors in ((t1, {(0, -1): 1, (1, -1): 3}), (e1, {(1, 0): 2, (2, 0): 5})):
        assert set(fam.classes) == {cls} and fam.dimension[cls] == 4
        for key, c in factors.items():
            got = fp.evaluate(fam.laurent_rules[key][cls].value, smp) % fp.field.p
            assert np.array_equal(got, ref * c % fp.field.p), (fam.name, key)
        coupling = fam.laurent(cls)
        assert coupling is not None and set(coupling) == set(factors)
    # a graph with the vertex carries the coupling, and its digest sees it
    props = graph_propagators(model, store)
    fl = list(fams.values())
    enum = enumerate_graphs(model, ("P", "Pbar"), fl, props, order=2, loops=1)  # the X X vertex on the photon line
    with_e1 = [t for t in enum.topologies if any(fl[f].name == "E1" for f, _ in t.vertices)]
    assert with_e1
    rec = record(with_e1[0], fl, model, props)
    vert = next(v for v in rec.vertices if v.origin == "E1")
    assert set(vert.laurent) == {(1, 0), (2, 0)} and vert.value == Expression.num(0)
    assert "\nl:1,0:" in graph_digest(rec)
    plain = [t for t in enum.topologies if all(fl[f].plain for f, _ in t.vertices)]
    assert all("\nl:" not in graph_digest(record(t, fl, model, props)) for t in plain)


def test_actual_and_weighted_vertex_dimensions():
    """A phi^3 vertex with a numerical coupling has dimension 3 (super-renormalisable: the graph degree drops by
    one per vertex); the same operator times m2 (dimension 2 from the grading of S_0) has dimension 5; the dimension
    bound would give 4 to both."""
    model = model_from_dict(YUKAWA)
    brst = BRST(model)
    tab = model.fields
    m2 = model.param("m2")
    cubic = [Occurrence("phi"), Occurrence("phi"), Occurrence("phidag")]
    base = tree_store(model, brst)
    props = graph_propagators(model, base)
    degrees = {}
    for name, coupling, want in (("num", Expression.num(2), 3), ("mass", m2, 5)):
        store = tree_store(model, brst)
        store.add(
            StoreEntry("C1", 1, Role.CT_FINITE, {0: LocalFunctional.integrate(Density.monomial(tab, coupling, *cubic))})
        )
        fams = store_families(model, store, 2)
        fam = fams[-1]
        assert fam.name == "C1" and fam.dimension == {("phi", "phi", "phidag"): want}
        enum = enumerate_graphs(model, ("phi", "phi", "phidag"), fams, props, order=2, loops=1)
        recs = [record(t, fams, model, props) for t in enum.topologies]
        assert recs
        for t, rec in zip(enum.topologies, recs):
            n = sum(1 for f, _ in t.vertices if f == len(fams) - 1)
            bound = rec.superficial_degree(tab) + n * (4 - want)  # every C1 vertex at the dimension bound
            degrees.setdefault(t.describe(fams).replace("C1", "#"), {})[name] = (rec.superficial_degree(tab), n, bound)
    for per in degrees.values():
        (dn, n, bn), (dm, _, bm) = per["num"], per["mass"]
        assert bn == bm and dn == bn - n and dm == bm + n


# ---------------------------------------------------------------------------------------------- requests and C1
def test_exact_request_needs_an_exact_back_end(qed1):
    model, store = qed1
    fields = ("X", "gh_X")
    fp = Fingerprinter(model, dimension=6, seed=4)
    smp = fp.samples(list(fields), 2)
    comp = ClassComputer(model, store, 2, backend=Stub())
    with pytest.raises(BookkeepingError):
        comp.laurent(fields, fp, smp, LoopRequest(order=2, exact=True))
    with pytest.raises(ValueError):
        comp.laurent(fields, fp, smp, LoopRequest(order=1))
    exact = ClassComputer(model, store, 2, backend=Stub(exact=True))
    assert exact.laurent(fields, fp, smp, LoopRequest(order=2, exact=True)).exact


def test_check_c1_names_the_graph(qed1):
    model, store = qed1
    fields = ("X", "gh_X")
    fp = Fingerprinter(model, dimension=6, seed=4)
    smp = fp.samples(list(fields), 2)
    recs = ClassComputer(model, store, 2, backend=Stub()).records(fields)[1]
    target, target_loops = recs[-1].name, recs[-1].loops
    p = fp.field.p
    want = 7 * pow((-fp.rep.i) % p, 2 - target_loops, p) % p  # the graph's 7 logM in the units of the order

    def logm(name):
        return {(1, 1): 1}, ({"logM": {(1, 1): 7}} if name == target else {})

    with pytest.raises(NonLocalReadout) as info:
        ClassComputer(model, store, 2, backend=Stub(logm)).laurent(fields, fp, smp)
    assert target in str(info.value) and "logM" in str(info.value)
    # an A request, an exact request: the monomial is legitimate and is summed
    lau = ClassComputer(model, store, 2, backend=Stub(logm), bookkeeping="A").laurent(fields, fp, smp)
    assert int(lau.transcendental["logM"][(1, 1)][0]) == want
    exact = ClassComputer(model, store, 2, backend=Stub(logm, exact=True))
    lau = exact.laurent(fields, fp, smp, LoopRequest(order=2, exact=True))
    assert lau.exact and set(lau.transcendental) == {"logM"}

    def finite_log(name):
        return {(0, 0): 1}, {"L": {(0, 0): 3}}

    lau = ClassComputer(model, store, 2, backend=Stub(finite_log)).laurent(fields, fp, smp)
    assert set(lau.transcendental) == {"L"}


# ---------------------------------------------------------------------------------------------- cache
def _parent_graph_digest(graph) -> str:
    """graph_digest as it was before the order-l machinery (commit a5297e8d0), copied: the reference formula."""

    def canonical(e):
        return e.to_canonical_string()

    parts = [
        "legs:" + ";".join(f"{leg.field}|{','.join(map(canonical, leg.labels))}|{leg.momentum}" for leg in graph.legs)
    ]
    for v in graph.vertices:
        ends = ",".join(f"e{x.leg}" if isinstance(x, ExternalEnd) else f"p{x.propagator}.{x.side}" for x in v.ends)
        legs = ";".join(f"{leg.field}|{','.join(map(canonical, leg.labels))}|{leg.momentum}" for leg in v.legs)
        parts.append(f"v:{legs}|{ends}|{sorted(v.outgoing)}|{v.dimension}|{v.order}|{canonical(v.value)}")
    for pr in graph.propagators:
        labs = "|".join(",".join(map(canonical, side)) for side in pr.labels)
        dens = ";".join(f"{canonical(m)}^{n}" for m, n in pr.denominators)
        parts.append(f"p:{pr.fields}|{labs}|{canonical(pr.numerator)}|{dens}")
    parts.append(f"s:{graph.symmetry_factor}")
    return "\n".join(parts)


def test_cache_keys_per_request_and_round_trip(qed1, tmp_path):
    model, store = qed1
    fp = Fingerprinter(model, dimension=6, seed=4)
    backend = OneLoopBackend()
    # order 1: the key of the parent commit
    one = ClassComputer(model, store, 1)
    assert one.request == ONE_LOOP
    for fields in SMALL:
        smp = fp.samples(list(fields), 2)
        for g in one.records(fields)[1]:
            assert graph_digest(g) == _parent_graph_digest(g)
            h = hashlib.sha256()
            for part in (CACHE_VERSION, "OneLoopBackend", _parent_graph_digest(g), samples_digest(fp, smp)):
                h.update(part.encode())
                h.update(b"\0")
            assert ResultCache.key(g, backend, fp, smp) == h.hexdigest()
            assert ResultCache.key(g, backend, fp, smp, LoopRequest()) == h.hexdigest()
    # order 2: one key per request
    fields = ("X", "gh_X")
    smp = fp.samples(list(fields), 2)
    g = ClassComputer(model, store, 2).records(fields)[1][0]
    keys = {
        ResultCache.key(g, backend, fp, smp, r)
        for r in (LoopRequest(2, "A"), LoopRequest(2, "B"), LoopRequest(2, "B", exact=True), ONE_LOOP)
    }
    assert len(keys) == 4
    # round trip of an entry with a transcendental channel, a k <= 0 key and the exact flag
    cache = ResultCache(tmp_path)
    f, n = fp.field, 3
    lau = Laurent(
        2,
        f,
        n,
        {(0, 1): np.array([1, 2, 3]), (1, 0): np.array([4, 5, 6]), (0, -1): np.array([7, 8, 9])},
        {"logM": {(1, 1): np.array([10, 11, 12]), (0, 0): np.array([1, 0, 1])}, "L": {(0, 0): np.array([2, 2, 2])}},
        True,
    )
    cache.put("ab" * 32, lau, "g")
    back = cache.get("ab" * 32, fp, n)
    assert back.loops == 2 and back.exact and set(back.transcendental) == {"logM", "L"}
    for name, per in lau.channels():
        assert set(back.channel(name)) == set(per)
        assert all(np.array_equal(back.channel(name)[rk], per[rk]) for rk in per)
    plain = Laurent(1, f, n, {(0, 1): np.array([1, 2, 3])})
    cache.put("cd" * 32, plain, "h")
    doc = json.loads((tmp_path / "cd" / f"{'cd' * 32}.json").read_text())
    assert set(doc) == {"key", "name", "loops", "prime", "coefficients"}
    again = cache.get("cd" * 32, fp, n)
    assert not again.exact and not again.transcendental


# ---------------------------------------------------------------------------------------------- forest classes
def _toy():
    """The toy two-loop graph of sec:m-beyond as a package model and store (scout_toy 4.1), with numerical couplings:
    vertices D = F H H, A = S dE.dF, B = agh gh S and the hatted breaking C = gh H ghat dd H."""
    doc = {
        "name": "toy2",
        "gauge": {"X": {"group": "U(1)", "coupling": "e"}},
        "scalars": {n: {"complex": False} for n in ("E", "F", "H", "S")},
        "gauge_fixing": {"kind": "linear_covariant", "xi": "xi"},
    }
    model = model_from_dict(doc)
    tab = model.fields
    brst = BRST(model)
    mu, nu = tn.fresh(tn.LORENTZ), tn.fresh(tn.LORENTZ)
    one = Expression.num(1)
    tree = (
        Density.monomial(tab, one, Occurrence("F"), Occurrence("H"), Occurrence("H"))
        + Density.monomial(tab, one, Occurrence("S"), Occurrence("E", (), (mu,)), Occurrence("F", (), (mu,)))
        + Density.monomial(tab, one, Occurrence("agh_X"), Occurrence("gh_X"), Occurrence("S"))
    )
    brk = Density.monomial(tab, tn.ghat(mu, nu), Occurrence("gh_X"), Occurrence("H"), Occurrence("H", (), (mu, nu)))
    store = OrderStore(tab)
    store.add(StoreEntry("S0", 0, Role.TREE, {0: brst.action + LocalFunctional.integrate(tree)}))
    store.add(StoreEntry("DeltaToy", 0, Role.BREAKING, {0: LocalFunctional.integrate(brk)}))
    return model, store


def test_subgraph_classes_of_the_toy():
    """The toy graph (a) has the degree-2 ghost-1 element (the hatted H-H bubble, class (F, gh_X)) and one more
    element of weighted degree 0: the loop S, gh, F, H, class (gh_X, E, H, H). Its loop-only degree is -1 (scout_toy
    4.2), its weighted degree (GENERAL_BOOKKEEPING 2.2: the momenta of its vertices count whether they are loop or
    external momenta) 0, so it is an element of the forest with a vanishing K_f; the weighted degree only over-counts,
    which a class-coverage input may do."""
    model, store = _toy()
    fams = store_families(model, store, 2)
    props = graph_propagators(model, store)
    enum = enumerate_graphs(model, ("E", "gh_X"), fams, props, order=2, insertions=1, loops=2)
    assert len(enum.topologies) == 1
    graph = record(enum.topologies[0], fams, model, props)
    tab = model.fields
    assert sorted(v.dimension for v in graph.vertices) == [3, 3, 5, 5]  # D, B: 3; A, C: 5 (couplings are numbers)
    assert graph.superficial_degree(tab) == 2  # the explicit p of vertex A counts
    bubble = tuple(sorted(("F", "gh_X"), key=tab.order))
    loop = tuple(sorted(("gh_X", "E", "H", "H"), key=tab.order))
    got = subgraph_classes(graph, model)
    assert got == frozenset({(1, bubble, 1), (1, loop, 1)}) == _oracle(graph, model)
    assert [c for gn, c, _ in got if gn == 1 and len(c) == 2] == [bubble]


def _oracle(graph, model):
    """Independent brute force: line subsets as bit masks, components and bridges from the cycle rank (a line is a
    bridge iff removing it leaves the cycle rank unchanged), the degree as ``4 - sum_ext dim + sum_v (dim_v - 4)``, the
    legs as each vertex's fields minus the ends of its inner lines."""
    tab = model.fields
    ne = len(graph.propagators)
    ends = [(graph.attachment(PropagatorEnd(e, 0))[0], graph.attachment(PropagatorEnd(e, 1))[0]) for e in range(ne)]

    def rank(lines):
        parent = {}

        def find(x):
            while parent.setdefault(x, x) != x:
                x = parent[x]
            return x

        verts = set()
        for e in lines:
            a, b = ends[e]
            verts |= {a, b}
            parent[find(a)] = find(b)
        comps = len({find(v) for v in verts})
        return len(lines) - len(verts) + comps, comps, verts

    out = set()
    for mask in range(1, 2**ne - 1):
        lines = [e for e in range(ne) if mask >> e & 1]
        loops, comps, verts = rank(lines)
        if comps != 1 or loops < 1 or any(rank([x for x in lines if x != e])[0] != loops - 1 for e in lines):
            continue
        legs = []
        for v in verts:
            fields = list(graph.vertices[v].fields)
            for e in lines:
                for side in (0, 1):
                    w, j = graph.attachment(PropagatorEnd(e, side))
                    if w == v:
                        fields.remove(graph.propagators[e].fields[side])
            legs += fields
        omega = 4 - sum(tab[f].dimension for f in legs) + sum(graph.vertices[v].dimension - 4 for v in verts)
        if omega >= 0:
            order = loops + sum(graph.vertices[v].order for v in verts)
            out.add((sum(tab[f].ghost_number for f in legs), tuple(sorted(legs, key=tab.order)), order))
    return frozenset(out)


def test_subgraph_classes_against_a_brute_force(qed1):
    model, store = qed1
    comp = ClassComputer(model, store, 2)
    seen = set()
    count = 0
    for fields in SMALL:
        for g in comp.records(fields)[1]:
            got = subgraph_classes(g, model)
            assert got == _oracle(g, model), g.name
            seen |= got
            count += 1
    assert count > 20
    # ghost-0 and ghost-1 elements occur, all of order 1 (one-loop subgraphs of the two-loop graphs)
    assert {gn for gn, _, _ in seen} == {0, 1} and {o for _, _, o in seen} == {1}
    assert all(c in {lc.fields for g in (0, 1) for lc in leg_classes(model, g)} for _, c, _ in seen)
