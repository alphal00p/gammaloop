"""The graph sets of the two-loop toy at order 2 in the class ``(E, gh_X)`` (report 02_method sec:m-beyond, classes
(a)-(d) and tab:m-bookkeeping; scout_toy 4.2), enumerated by the package from the store after order 1
(:func:`toy_two_loop.model.order1_store`: the order-1 entries derived in :mod:`toy_two_loop.model` and a dummy
ghost-number-0 ``deltaS1``).

- (a) the two-loop toy graph ``A(E, F, S) -S- B(agh_X, gh_X, S) -gh- C(gh_X, H, H) =H H= D(F, H, H) -F- A``,
  symmetry factor 1/2, Wick sign -1, degree 2, in both bookkeepings;
- (c) bookkeeping A: the one-loop cograph (lines F, S, gh) with ``bd_deltaS1`` and with ``bd_DeltaS1``;
- (c') bookkeeping B: the same cograph with ``hatDelta1``;
- no (b) (the toy has no ``DeltaS1`` vertex), no (d) (no tree), and no graph with the ghost-number-0 ``deltaS1``.

Two of these negative statements hold by construction, and the tests pin the construction rather than test a
mechanism: "no (b)" because the store has no ``ct_finite`` entry (a stored ``DeltaS1 = r gbar X_mu d_nu F`` would add
no graph either: ``X`` enters no other vertex of the toy); "no ``deltaS1``" because among the ghost-number-0
monomials of two to four legs only ``E H H`` could enter ``(E, gh_X)`` at order 2, and the dummy does not contain it
(``(E, H, H)`` has no one-loop graph in the toy, so no real counterterm sits there). The positive control
:func:`test_a_ghost_zero_counterterm_on_e_h_h_would_enter_the_class` shows that the enumeration admits such a vertex.
The Wick sign ``-1`` of (a), (c) and (c') is the package's convention (:mod:`toy_two_loop`, "Conventions": FeynKit
writes ``+1`` for the same graph with the opposite order of the ghost fields of ``B``; the products agree).
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction

import pytest

from hepkit_renorm import tensors as tn
from hepkit_renorm.diagrams import enumerate_graphs
from hepkit_renorm.functional import Density, LocalFunctional, Occurrence
from hepkit_renorm.store import Role, StoreEntry
from toy_two_loop import model as toy

pytestmark = pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning")

TWO_LOOP = Counter({"S0": 3, "DeltaToy": 1})
TWO_LOOP_LINES = Counter([("F", "F"), ("S", "S"), ("H", "H"), ("H", "H"), ("gh_X", "agh_X")])
COGRAPH_LINES = Counter([("F", "F"), ("S", "S"), ("gh_X", "agh_X")])


@pytest.fixture(scope="module")
def order1():
    return toy.derive_order1()


@pytest.fixture(scope="module")
def store(order1):
    return toy.order1_store(order1)


def _graphs(order1, store, bookkeeping: str, form: str = "forest"):
    """``[(families of the vertices, propagator fields, loops, symmetry factor, Wick sign, degree)]`` of the class
    ``(E, gh_X)`` at order 2, and the families."""
    cc = toy.computer(order1.model, store, 2, bookkeeping, form=form)
    enum, recs = cc.records(toy.TOY_CLASS)
    tab = order1.model.fields
    out = []
    for top, g in zip(enum.topologies, recs):
        out.append(
            (
                Counter(cc.families[f].name for f, _ in top.vertices),
                Counter(tuple(p.fields) for p in g.propagators),
                top.loops,
                g.symmetry_factor,
                g.grassmann_sign(tab),
                g.superficial_degree(tab),
            )
        )
    assert not enum.vanishing
    return out, cc


def _two_loop(graphs):
    found = [g for g in graphs if g[2] == 2]
    assert len(found) == 1, found
    return found[0]


def _check_a(graph):
    names, lines, loops, sym, sign, degree = graph
    assert names == TWO_LOOP
    assert lines == TWO_LOOP_LINES
    assert (loops, sym, sign, degree) == (2, Fraction(1, 2), -1, 2)


def _one_loop(graphs):
    """``{insertion family: graph}`` of the one-loop graphs (each must have exactly one order-1 vertex)."""
    out = {}
    for names, lines, loops, sym, sign, degree in [g for g in graphs if g[2] == 1]:
        inserted = [n for n in names if n not in ("S0", "DeltaToy")]
        assert len(inserted) == 1 and names[inserted[0]] == 1 and names["S0"] == 2, names
        assert lines == COGRAPH_LINES
        assert (sym, sign, degree) == (1, -1, 2)
        assert inserted[0] not in out
        out[inserted[0]] = names
    return out


@pytest.mark.parametrize("form", ["forest", "vertex"])
def test_bookkeeping_b_has_the_toy_graph_and_one_c_prime_graph(order1, store, form):
    graphs, _ = _graphs(order1, store, "B", form)
    assert len(graphs) == 2
    _check_a(_two_loop(graphs))
    assert set(_one_loop(graphs)) == {"hatDelta1"}


@pytest.mark.parametrize("form", ["forest", "vertex"])
def test_bookkeeping_a_has_the_toy_graph_and_two_c_graphs(order1, store, form):
    graphs, _ = _graphs(order1, store, "A", form)
    assert len(graphs) == 3
    _check_a(_two_loop(graphs))
    assert set(_one_loop(graphs)) == {"bd_deltaS1", "bd_DeltaS1"}


@pytest.mark.parametrize("bookkeeping", ["A", "B"])
def test_no_b_no_d_and_no_ghost_zero_counterterm(order1, store, bookkeeping):
    """No graph with a restoring counterterm (class (b)), no tree (class (d): the enumeration from zero loops finds
    the same graphs), and the dummy ghost-number-0 ``deltaS1`` enters no graph of the class although it is a vertex
    family in the vertex form and enters graphs of ghost-number-0 classes there."""
    assert not [e for e in store.entries() if e.role == Role.CT_FINITE]
    for form in ("forest", "vertex"):
        graphs, cc = _graphs(order1, store, bookkeeping, form)
        assert all(sum(names.values()) >= 3 for names, *_ in graphs)
        assert not any("deltaS1" in names for names, *_ in graphs)
        trees = enumerate_graphs(
            order1.model, toy.TOY_CLASS, cc.families, cc.propagators, order=2, insertions=1, min_loops=0
        )
        assert sorted(t.loops for t in trees.topologies) == sorted(g[2] for g in graphs)
    _, cc = _graphs(order1, store, bookkeeping, "vertex")
    assert "deltaS1" in [f.name for f in cc.families]
    elsewhere = enumerate_graphs(order1.model, ("E", "E"), cc.families, cc.propagators, order=2, insertions=0)
    assert any(cc.families[f].name == "deltaS1" for t in elsewhere.topologies for f, _ in t.vertices)
    _, cc = _graphs(order1, store, bookkeeping, "forest")
    assert "deltaS1" not in [f.name for f in cc.families]


def test_bd_delta_s1_vertex_is_barred(order1, store):
    """The vertex rule of ``bd_DeltaS1`` (the ``(c)`` insertion of bookkeeping A) is written barred: a barred
    contraction inside the loop (DESIGN S29), never full minus hatted; ``hatDelta1`` is hatted."""
    _, cc = _graphs(order1, store, "A")
    fams = {f.name: f for f in cc.families}
    (rule,) = fams["bd_DeltaS1"].rules.values()
    assert tn.contains_head(rule.value, tn.spbar)
    for head in (tn.sp, tn.sphat, tn.g, tn.ghat):
        assert not tn.contains_head(rule.value, head)
    _, cc = _graphs(order1, store, "B")
    (rule,) = {f.name: f for f in cc.families}["hatDelta1"].rules.values()
    assert tn.contains_head(rule.value, tn.sphat)
    for head in (tn.sp, tn.spbar, tn.g, tn.gbar):
        assert not tn.contains_head(rule.value, head)


def test_a_ghost_zero_counterterm_on_e_h_h_would_enter_the_class(order1, store):
    """Positive control of the dummy ``deltaS1`` (module docstring): a ghost-number-0 order-1 vertex ``E H H`` added to
    the store enters a graph of ``(E, gh_X)`` at order 2 in the vertex form (the one-loop ``H H`` bubble between it and
    ``DeltaToy``), so "no graph with ``deltaS1``" is a property of the dummy, not of the enumeration."""
    tab = order1.model.fields
    extra = toy.order1_store(order1)
    ehh = LocalFunctional.integrate(Density.monomial(tab, 1, Occurrence("E"), Occurrence("H"), Occurrence("H")))
    extra.add(StoreEntry("deltaS1_EHH", 1, Role.CT_SINGULAR, {-1: ehh}, "ghost-number-0 E H H (positive control)"))
    graphs, _ = _graphs(order1, extra, "B", "vertex")
    with_ehh = [g for g in graphs if "deltaS1_EHH" in g[0]]
    assert len(with_ehh) == 1 and with_ehh[0][2] == 1, graphs
    plain, _ = _graphs(order1, store, "B", "vertex")
    assert len(graphs) == len(plain) + 1
