"""The loop back-end protocol (:mod:`hepkit_renorm.backend`) and the topology key of graph records.

* The cache key is SHA-256 over ``CACHE_VERSION``, the back-end's ``cache_id``, the graph digest and the samples
  digest, each followed by a zero byte, recomputed here from its parts. A back-end enters the key through its
  ``cache_id`` only (not through its class name), so a new ``cache_id`` invalidates the cached values.
* Interim pins (stage A, until ``tag_alpha_py``): the one-loop back-end's ``cache_id`` is ``"OneLoopBackend"``, so
  the key is the stage-A formula and every existing cache stays valid; it serves the request of order 1 (the
  default) and refuses higher orders. ``tag_alpha_py`` changes both (``"OneLoopBackend:alpha"``; pole-free one-loop
  graphs at any order) and replaces :func:`test_stage_a_pins_until_tag_alpha_py`.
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


def test_stage_a_pins_until_tag_alpha_py(sm, computer, records):
    """Interim (stage A): ``tag_alpha_py`` sets ``cache_id = "OneLoopBackend:alpha"`` and accepts pole-free one-loop
    graphs at any order (DESIGN S14), and replaces this test. Until then the key is the stage-A formula (every
    existing cache stays valid) and a request of order 2 is refused."""
    _, recs = records
    fp = Fingerprinter(sm, dimension=6, seed=3)
    smp = computer.samples(fp, FIELDS, 2)
    be = OneLoopBackend()
    assert be.cache_id == "OneLoopBackend"
    assert [ResultCache.key(g, be, fp, smp) for g in recs] == [cache_key(g, "OneLoopBackend", fp, smp) for g in recs]
    g = recs[0]
    assert not be.supports(g, LoopRequest(order=2))
    with pytest.raises(NotImplementedError):
        be.prepare(g, sm, LoopRequest(order=2))
    with pytest.raises(NotImplementedError):
        be.prepare_many(recs, sm, LoopRequest(order=2))


def test_cache_id_and_not_the_class_name_enters_the_key(sm, computer, records):
    class Renamed(OneLoopBackend):
        pass

    class Explicit(OneLoopBackend):
        cache_id = "explicit/1"

    class Twin(OneLoopBackend):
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


def test_requests_and_capabilities(sm, records):
    assert ONE_LOOP == LoopRequest() == LoopRequest(order=1, bookkeeping="B", exact=False, records=False)
    assert issubclass(BookkeepingError, ValueError)
    be = OneLoopBackend()
    assert LoopBackend in type(be).__mro__
    assert be.capabilities == Capabilities(max_order=1, bookkeepings=frozenset({"A", "B"}), exact_finite=False)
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
        capabilities = Capabilities(max_order=4, bookkeepings=frozenset({"B"}), exact_finite=True)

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
