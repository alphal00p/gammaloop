"""The loop back-end protocol (:mod:`hepkit_renorm.backend`) and the topology key of graph records.

* The cache key is SHA-256 over ``CACHE_VERSION``, the back-end's ``cache_id``, the graph digest and the samples
  digest, each followed by a zero byte, recomputed here from its parts. A back-end enters the key through its
  ``cache_id`` only (not through its class name), so a new ``cache_id`` invalidates the cached values.
* The one-loop back-end (rule alpha, ``tag_alpha_py``): its ``cache_id`` is ``"OneLoopBackend:alpha"``, so no cache
  of the stage-A rule is read for it (``"OneLoopBackend:P"`` with the test hook ``identify_dimensions``, which
  recomputes the stage-A values; a subclass gets its own class name with the same suffix); it serves one-loop graphs
  whose vertices are pole-free and whose counterterm vertices are literal at any order (DESIGN S14), with the value
  of order 1, and refuses a vertex with Laurent couplings, a counterterm vertex with the split of a full metric and
  graphs of more loops.
* ``prepare_many`` forwards the request and prepares in order; the class results (:class:`ClassComputer` and
  :class:`ResolvedLoopData`) prepare through it, with the values of one ``prepare`` per graph.
* ``GraphRecord.key`` is the canonical topology key set by the enumeration and kept by the flavour pieces; it takes
  no part in the graph digest or the equality of records.
* The names moved out of :mod:`hepkit_renorm.loops` are re-exported there unchanged.
"""

from __future__ import annotations

import dataclasses
import hashlib
from fractions import Fraction

import numpy as np
import pytest

from hepkit_renorm import backend, builtin_model, laurent, loops
from hepkit_renorm.brst import BRST
from hepkit_renorm.backend import ONE_LOOP, BookkeepingError, Capabilities, LoopBackend, LoopRequest
from hepkit_renorm.class_results import CACHE_VERSION, ClassComputer, ResultCache, graph_digest, samples_digest
from hepkit_renorm.diagrams import topology_key
from hepkit_renorm.fingerprint import Fingerprinter
from hepkit_renorm.graphs import flavour_pieces
from hepkit_renorm.loopdata import ResolvedLoopData
from hepkit_renorm.loops import OneLoopBackend
from hepkit_renorm.matching import POLE, feynman_gauge
from hepkit_renorm.parametric import ParameterSpace
from hepkit_renorm.store import tree_store

FIELDS = ("Q", "Qbar")


@pytest.fixture(scope="module")
def computer(sm):
    return ClassComputer(sm, tree_store(sm))


@pytest.fixture(scope="module")
def records(computer):
    return computer.records(FIELDS)


def cache_key(graph, cache_id: str, fp, samples) -> str:
    """The cache key formula recomputed from its parts (the stage-A formula has ``cache_id = "OneLoopBackend"``,
    the qualified name of the one-loop back-end at the parent commit)."""
    h = hashlib.sha256()
    for part in (CACHE_VERSION, cache_id, graph_digest(graph), samples_digest(fp, samples)):
        h.update(part.encode())
        h.update(b"\0")
    return h.hexdigest()


def test_cache_key_is_the_formula_over_the_cache_id(sm, computer, records):
    _, recs = records
    fp = Fingerprinter(sm, dimension=6, seed=3)
    smp = computer.samples(fp, FIELDS, 2)
    be = OneLoopBackend()
    keys = [ResultCache.key(g, be, fp, smp) for g in recs]
    assert keys == [cache_key(g, be.cache_id, fp, smp) for g in recs]
    assert len(set(keys)) == len(recs) > 1


def test_one_loop_backend_pins(sm, computer, records):
    """The cache identity of rule alpha and of the test hook, and pole-free one-loop graphs at any order."""
    _, recs = records
    fp = Fingerprinter(sm, dimension=6, seed=3)
    smp = computer.samples(fp, FIELDS, 2)
    alpha, hook = OneLoopBackend(), OneLoopBackend(identify_dimensions=True)
    assert alpha.cache_id == "OneLoopBackend:alpha" and hook.cache_id == "OneLoopBackend:P"
    keys = [ResultCache.key(g, alpha, fp, smp) for g in recs]
    assert keys == [cache_key(g, "OneLoopBackend:alpha", fp, smp) for g in recs]
    assert not set(keys) & {cache_key(g, "OneLoopBackend", fp, smp) for g in recs}
    assert not set(keys) & {ResultCache.key(g, hook, fp, smp) for g in recs}
    for order in (2, 3, 4):
        request = LoopRequest(order=order, bookkeeping="A")
        assert all(alpha.supports(g, request) for g in recs)
        many = alpha.prepare_many(recs, sm, request)
        for g, pg in zip(recs, many):
            one = alpha.prepare(g, sm)
            assert pg.loops == one.loops == 1 and (pg.omega, pg.degree) == (one.omega, one.degree)
            x, y = alpha.evaluate(pg, fp, smp), alpha.evaluate(one, fp, smp)
            assert x.coefficients.keys() == y.coefficients.keys()
            assert all(np.array_equal(x.coefficients[k], y.coefficients[k]) for k in x.coefficients)


def test_stage_a_keys_change_only_through_the_cache_id(sm):
    """``test_flavour_loops.FROZEN_KEYS`` (the cache keys of a one-generation class, frozen with the stage-A
    package) are the keys of a one-loop back-end that keeps the stage-A ``cache_id`` (or, once that pin is ported to
    rule alpha by its owner, of the default back-end): rule alpha changes the keys only through its ``cache_id``."""
    from test_flavour_loops import FROZEN_KEYS

    class StageA(OneLoopBackend):
        cache_id = "OneLoopBackend"

    fields, dim, seed, keys = FROZEN_KEYS
    got = []
    for be in (StageA(), OneLoopBackend()):
        computer = ClassComputer(sm, tree_store(sm), backend=be)
        fp = Fingerprinter(sm, dimension=dim, seed=seed)
        smp = computer.samples(fp, fields, 2)
        _, recs = computer.records(fields)
        got.append(tuple(ResultCache.key(pc.graph, be, fp, smp) for g in recs for pc in flavour_pieces(g, sm)))
    assert keys in got and got[0] != got[1]


def test_one_loop_backend_refuses_pole_vertices(sm, records):
    """A vertex with a Laurent coupling (``GraphVertex.laurent`` not ``None``) is refused at every order."""
    _, recs = records
    g = recs[0]
    pole = dataclasses.replace(g.vertices[0], laurent={(0, -1): g.vertices[0].value})
    marked = dataclasses.replace(g, vertices=(pole,) + tuple(g.vertices[1:]))
    be = OneLoopBackend()
    assert be.supports(g, LoopRequest(order=2)) and be.supports(g)
    for order in (1, 2):
        assert not be.supports(marked, LoopRequest(order=order))
        with pytest.raises(NotImplementedError, match="Laurent couplings"):
            be.prepare(marked, sm, LoopRequest(order=order))
    with pytest.raises(ValueError):
        be.prepare(g, sm, LoopRequest(order=0))


def test_one_loop_backend_refuses_split_counterterm_vertices(sm, computer, records):
    """Under rule alpha a counterterm vertex (order >= 1) is served only if it is literal (``loops.literal``): the
    three-gluon vertex of ``S_0`` raised to order 1 has the canonical split of its full metrics (a barred metric next
    to its hatted partner) and is refused, as the split of a full metric cannot be told from an explicit barred plus
    hatted pair; the quark vertices are literal and served with the value of order 1. The test hook serves both."""
    _, quark = records
    _, gluon = computer.records(("G", "G"))
    alpha, hook = OneLoopBackend(), OneLoopBackend(identify_dimensions=True)
    request = LoopRequest(order=2)

    def raised(g):
        return dataclasses.replace(g, vertices=tuple(dataclasses.replace(v, order=1) for v in g.vertices))

    bubble = next(g for g in gluon if any(p.fields == ("G", "G") for p in g.propagators) and len(g.vertices) == 2)
    served = next(g for g in quark if len(g.vertices) == 2)
    assert alpha.supports(bubble, request) and alpha.supports(served, request)
    assert not alpha.supports(raised(bubble), request) and hook.supports(raised(bubble), request)
    assert not all(loops.literal(v.value) for v in bubble.vertices)
    with pytest.raises(NotImplementedError, match="canonical"):
        alpha.prepare(raised(bubble), sm, request)
    assert alpha.supports(raised(served), request)
    fp = Fingerprinter(sm, dimension=6, seed=3)
    smp = computer.samples(fp, FIELDS, 2)
    x = alpha.evaluate(alpha.prepare(raised(served), sm, request), fp, smp)
    y = alpha.evaluate(alpha.prepare(served, sm), fp, smp)
    assert x.coefficients.keys() == y.coefficients.keys()
    assert all(np.array_equal(x.coefficients[k], y.coefficients[k]) for k in x.coefficients)


def test_cache_id_and_not_the_class_name_enters_the_key(sm, computer, records):
    """The protocol default (the qualified class name) and an explicit ``cache_id``, on back-ends of the bare
    protocol (only their keys are computed); a subclass of the one-loop back-end is named by its own class with the
    suffix of its rule, so that it never shares cache entries with rule alpha, unless it sets ``cache_id``."""

    class Delegate(LoopBackend):
        capabilities = OneLoopBackend.capabilities

    class Variant(OneLoopBackend):
        pass

    class Pinned(OneLoopBackend):
        cache_id = "pinned/1"

    class Renamed(Delegate):
        pass

    class Explicit(Delegate):
        cache_id = "explicit/1"

    class Twin(Delegate):
        """Same qualified name as ``Explicit``, no explicit ``cache_id``."""

    Twin.__qualname__ = Explicit.__qualname__

    _, recs = records
    fp = Fingerprinter(sm, dimension=6, seed=3)
    smp = computer.samples(fp, FIELDS, 1)
    g = recs[0]
    assert Renamed().cache_id == Renamed.__qualname__
    assert Explicit().cache_id == "explicit/1"
    assert Twin().cache_id == Explicit.__qualname__ != "explicit/1"
    assert ResultCache.key(g, Renamed(), fp, smp) == cache_key(g, Renamed.__qualname__, fp, smp)
    assert ResultCache.key(g, Explicit(), fp, smp) == cache_key(g, "explicit/1", fp, smp)
    assert ResultCache.key(g, Explicit(), fp, smp) != ResultCache.key(g, Twin(), fp, smp)
    keys = {ResultCache.key(g, be, fp, smp) for be in (OneLoopBackend(), Renamed(), Explicit(), Twin())}
    assert len(keys) == 4
    assert Variant().cache_id == f"{Variant.__qualname__}:alpha" != OneLoopBackend().cache_id
    assert Variant(identify_dimensions=True).cache_id == f"{Variant.__qualname__}:P"
    assert Pinned().cache_id == Pinned(identify_dimensions=True).cache_id == "pinned/1"
    keys = {ResultCache.key(g, be, fp, smp) for be in (OneLoopBackend(), Variant(), Pinned())}
    assert len(keys) == 3


def test_requests_and_capabilities(sm, records):
    assert ONE_LOOP == LoopRequest() == LoopRequest(order=1, bookkeeping="B", exact=False, records=False)
    assert issubclass(BookkeepingError, ValueError)
    be = OneLoopBackend()
    assert LoopBackend in type(be).__mro__
    declared = dict(max_order=1, bookkeepings=frozenset({"A", "B"}), exact_finite=False)
    assert be.capabilities == Capabilities(**declared, hatted_constant=True)
    with pytest.raises(TypeError, match="hatted_constant"):  # no default: every back-end says it
        Capabilities(**declared)
    _, recs = records
    g = recs[0]
    assert be.supports(g) and be.supports(g, LoopRequest(order=1, bookkeeping="A"))
    a, b = be.prepare(g, sm), be.prepare(g, sm, LoopRequest(order=1, bookkeeping="A", records=True))
    assert (a.loops, a.omega, a.degree) == (b.loops, b.omega, b.degree)


def test_default_prepare_many_forwards_the_request(sm, records):
    """The default :meth:`LoopBackend.prepare_many` (inherited by order-l back-ends) passes the request on to
    :meth:`~LoopBackend.prepare` for every graph, in order."""
    seen = []

    class Recorder(LoopBackend):
        capabilities = Capabilities(
            max_order=4, bookkeepings=frozenset({"B"}), exact_finite=True, hatted_constant=True
        )

        def prepare(self, graph, model, request=ONE_LOOP):
            seen.append((graph, request))
            return backend.PreparedGraph(graph, 1, Fraction(0), 0)

    _, recs = records
    request = LoopRequest(order=3, bookkeeping="B", exact=True, records=True)
    got = Recorder().prepare_many(recs, sm, request, processes=4)
    assert [pg.graph for pg in got] == list(recs)
    assert seen == [(g, request) for g in recs]


def test_prepare_many_is_prepare_in_order(sm, records):
    _, recs = records
    be = OneLoopBackend()
    many = be.prepare_many(recs, sm, processes=4)
    assert [pg.graph for pg in many] == list(recs)
    fp = Fingerprinter(sm, dimension=6, seed=5)
    smp = fp.samples(list(FIELDS), 2, 0)
    for pg, g in zip(many, recs):
        one = be.prepare(g, sm)
        assert (pg.loops, pg.omega, pg.degree) == (one.loops, one.omega, one.degree)
        x, y = be.evaluate(pg, fp, smp), be.evaluate(one, fp, smp)
        assert x.coefficients.keys() == y.coefficients.keys()
        assert all(np.array_equal(x.coefficients[k], y.coefficients[k]) for k in x.coefficients)


def test_class_results_prepare_through_prepare_many(sm, computer):
    calls = []

    class Spy(OneLoopBackend):
        def prepare_many(self, graphs, model, request=ONE_LOOP, *, processes=1):
            calls.append(len(graphs))
            return super().prepare_many(graphs, model, request, processes=processes)

    spy = ClassComputer(sm, computer.store, backend=Spy())
    fp = Fingerprinter(sm, dimension=6, seed=7)
    smp = spy.samples(fp, FIELDS, 2)
    got, want = spy.compute(FIELDS, fp, smp).laurent, computer.compute(FIELDS, fp, smp).laurent
    assert calls == [len(computer.records(FIELDS)[1])]
    assert got.coefficients.keys() == want.coefficients.keys()
    assert all(np.array_equal(got.coefficients[k], want.coefficients[k]) for k in got.coefficients)


def test_resolved_loop_data_prepares_through_prepare_many(sm, computer):
    calls = []

    class Spy(OneLoopBackend):
        def prepare_many(self, graphs, model, request=ONE_LOOP, *, processes=1):
            calls.append((len(graphs), processes))
            return super().prepare_many(graphs, model, request, processes=processes)

    space = ParameterSpace(sm, BRST(sm).action, feynman_gauge(sm))
    spy = ResolvedLoopData(ClassComputer(sm, computer.store, backend=Spy()), space, processes=2)
    plain = ResolvedLoopData(computer, space, processes=2)
    fp = Fingerprinter(sm, dimension=6, seed=8)
    smp = computer.samples(fp, FIELDS, 2, salt=2)
    fpp = fp.replace(values=space.values(space.random_points(fp.field, 1, seed=3)[0]))
    got, want = spy.values(POLE, FIELDS, fpp, smp), plain.values(POLE, FIELDS, fpp, smp)
    assert calls == [(len(spy.pieces(FIELDS)), 2)]
    assert np.array_equal(got, want)


def test_graph_records_carry_the_topology_key(records):
    enum, recs = records
    for top, g in zip(enum.topologies, recs):
        assert g.key == top.key
        assert g.key == topology_key(top.vertices, top.externals, top.lines)
        plain = dataclasses.replace(g, key=None)
        assert graph_digest(plain) == graph_digest(g)
        assert plain == g and hash(plain) == hash(g)
        assert "key=" not in repr(g)
    assert len({g.key for g in recs}) == len(recs)


def test_flavour_pieces_keep_the_key():
    toy = builtin_model("toy_flavour")
    comp = ClassComputer(toy, tree_store(toy))
    enum, recs = comp.records(("L", "Lbar"))
    assert recs
    for top, g in zip(enum.topologies, recs):
        pieces = flavour_pieces(g, toy)
        assert pieces and all(pc.graph.key == top.key for pc in pieces)


def test_fingerprinter_values_are_read_only(sm):
    """``Fingerprinter.values`` is a view: writing through it would change every later evaluation and the cache key
    (``samples_digest`` reads it)."""
    fp = Fingerprinter(sm, dimension=6, seed=3)
    before = dict(fp.values)
    assert before
    key = next(iter(before))
    with pytest.raises(TypeError):
        fp.values[key] = 0
    assert dict(fp.values) == before


def test_moved_names_are_re_exported_from_loops():
    assert loops.Laurent is laurent.Laurent
    for name in backend.__all__:
        assert getattr(loops, name) is getattr(backend, name)
        assert name in loops.__all__
