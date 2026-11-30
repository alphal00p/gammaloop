"""The loop back-end protocol (:mod:`hepkit_renorm.backend`) and the topology key of graph records.

* The cache key of the one-loop back-end is the stage-A formula, recomputed here from its parts: SHA-256 over
  ``CACHE_VERSION``, the class name ``"OneLoopBackend"``, the graph digest and the samples digest, each followed by a
  zero byte; so every existing cache stays valid. A back-end enters the key through its ``cache_id`` only.
* ``OneLoopBackend`` serves the request of order 1 (the default) and refuses higher orders; ``prepare_many``
  prepares in order, and the class results are those of one ``prepare`` per graph.
* ``GraphRecord.key`` is the canonical topology key set by the enumeration and kept by the flavour pieces; it takes
  no part in the graph digest or the equality of records.
* The names moved out of :mod:`hepkit_renorm.loops` are re-exported there unchanged.
"""

from __future__ import annotations

import dataclasses
import hashlib

import numpy as np
import pytest

from hepkit_renorm import backend, builtin_model, laurent, loops
from hepkit_renorm.backend import ONE_LOOP, BookkeepingError, Capabilities, LoopBackend, LoopRequest
from hepkit_renorm.class_results import CACHE_VERSION, ClassComputer, ResultCache, graph_digest, samples_digest
from hepkit_renorm.diagrams import topology_key
from hepkit_renorm.fingerprint import Fingerprinter
from hepkit_renorm.graphs import flavour_pieces
from hepkit_renorm.loops import OneLoopBackend
from hepkit_renorm.store import tree_store

FIELDS = ("Q", "Qbar")


@pytest.fixture(scope="module")
def computer(sm):
    return ClassComputer(sm, tree_store(sm))


@pytest.fixture(scope="module")
def records(computer):
    return computer.records(FIELDS)


def stage_a_key(graph, fp, samples) -> str:
    """The cache key formula of the parent commit (``type(backend).__qualname__`` of the one-loop back-end)."""
    h = hashlib.sha256()
    for part in (CACHE_VERSION, "OneLoopBackend", graph_digest(graph), samples_digest(fp, samples)):
        h.update(part.encode())
        h.update(b"\0")
    return h.hexdigest()


def test_cache_key_of_the_one_loop_backend_is_the_stage_a_formula(sm, computer, records):
    _, recs = records
    fp = Fingerprinter(sm, dimension=6, seed=3)
    smp = computer.samples(fp, FIELDS, 2)
    be = OneLoopBackend()
    assert be.cache_id == "OneLoopBackend"
    keys = [ResultCache.key(g, be, fp, smp) for g in recs]
    assert keys == [stage_a_key(g, fp, smp) for g in recs]
    assert len(set(keys)) == len(recs) > 1


def test_cache_id_names_the_backend_in_the_key(sm, computer, records):
    class Renamed(OneLoopBackend):
        pass

    class Explicit(OneLoopBackend):
        cache_id = "explicit/1"

    _, recs = records
    fp = Fingerprinter(sm, dimension=6, seed=3)
    smp = computer.samples(fp, FIELDS, 1)
    g = recs[0]
    assert Renamed().cache_id == Renamed.__qualname__
    assert Explicit().cache_id == "explicit/1"
    keys = {ResultCache.key(g, be, fp, smp) for be in (OneLoopBackend(), Renamed(), Explicit())}
    assert len(keys) == 3


def test_requests_and_capabilities(sm, records):
    assert ONE_LOOP == LoopRequest() == LoopRequest(order=1, bookkeeping="B", exact=False, records=False)
    assert issubclass(BookkeepingError, ValueError)
    be = OneLoopBackend()
    assert LoopBackend in type(be).__mro__
    assert be.capabilities == Capabilities(max_order=1, bookkeepings=frozenset({"A", "B"}), exact_finite=False)
    _, recs = records
    g = recs[0]
    assert be.supports(g) and be.supports(g, LoopRequest(order=1, bookkeeping="A"))
    assert not be.supports(g, LoopRequest(order=2))
    with pytest.raises(NotImplementedError):
        be.prepare(g, sm, LoopRequest(order=2))
    a, b = be.prepare(g, sm), be.prepare(g, sm, LoopRequest(order=1, bookkeeping="A", records=True))
    assert (a.loops, a.omega, a.degree) == (b.loops, b.omega, b.degree)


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


def test_moved_names_are_re_exported_from_loops():
    assert loops.Laurent is laurent.Laurent
    for name in backend.__all__:
        assert getattr(loops, name) is getattr(backend, name)
        assert name in loops.__all__
