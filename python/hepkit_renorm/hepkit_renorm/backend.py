"""The loop back-end protocol: what a back-end is asked (:class:`LoopRequest`), what it declares
(:class:`Capabilities`), what it must implement (:class:`LoopBackend`) and the batch evaluator of many graphs
(:func:`evaluate_jobs`).

A loop back-end takes a :class:`~hepkit_renorm.graphs.GraphRecord` and returns its local ultraviolet data as exact
values on fingerprint samples (:class:`~hepkit_renorm.laurent.Laurent`; the conventions of the values are in
:mod:`hepkit_renorm.laurent` and, for the one-loop back-end, :mod:`hepkit_renorm.loops`). The work is split into a
symbolic, dimension-independent :meth:`LoopBackend.prepare` (a :class:`PreparedGraph`, reusable for any prime,
dimension, parameter point and samples) and a numerical :meth:`LoopBackend.evaluate`.

Requests
--------
:class:`LoopRequest` names what is asked of a graph: the total order ``l`` (the graph has ``L <= l`` loops), the
bookkeeping whose forest elements the back-end subtracts (``"A"`` or ``"B"``; irrelevant at order 1, where the forest
is empty), whether complete finite parts are needed (``exact``) and whether per-element records are wanted.
:data:`ONE_LOOP` is the default request; every method takes it as default, so a caller that passes no request asks
what the one-loop pipeline always asked.

Identity and caching
--------------------
:attr:`LoopBackend.cache_id` names the back-end in the keys of the per-graph value cache
(:class:`~hepkit_renorm.class_results.ResultCache`); a back-end's code enters a key only through this name and the
cache version, so a back-end that changes its values must change one of them. The default is the qualified class
name, which keeps the keys of existing caches.

Parallelism
-----------
:meth:`LoopBackend.prepare_many` prepares many graphs (default: one after the other); :func:`evaluate_jobs`
evaluates many ``(prepared graph, fingerprinter, samples)`` jobs, in forked worker processes when asked. A back-end
must therefore keep :attr:`PreparedGraph.data` usable in a forked child (it is inherited, not pickled) and must not
start thread pools in the parent before the fork.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from fractions import Fraction
from typing import Literal, Protocol

from .fingerprint import Fingerprinter, Samples
from .graphs import GraphRecord
from .laurent import Laurent
from .spec import Model

__all__ = [
    "ONE_LOOP",
    "BookkeepingError",
    "Capabilities",
    "LoopBackend",
    "LoopRequest",
    "PreparedGraph",
    "evaluate_jobs",
    "local_uv",
]


class BookkeepingError(ValueError):
    """A request that the chosen bookkeeping or back-end cannot serve (for instance complete finite parts from a
    back-end that returns poles only)."""


@dataclass(frozen=True)
class LoopRequest:
    """What is asked of a graph (module docstring): ``order`` the total order ``l`` (the graph has ``L <= l`` loops),
    ``bookkeeping`` the forest-element policy (``"A"`` or ``"B"``), ``exact`` complete finite parts (bookkeeping A
    read-off at order ``>= 2``), ``records`` per-element records."""

    order: int = 1
    bookkeeping: Literal["A", "B"] = "B"
    exact: bool = False
    records: bool = False


ONE_LOOP = LoopRequest()
"""The default request: order 1 (the forest is empty, so the bookkeeping does not matter)."""


@dataclass(frozen=True)
class Capabilities:
    """What a back-end declares: ``max_order`` the highest total order it serves, ``bookkeepings`` the forest policies
    it implements, ``exact_finite`` whether it returns complete finite parts, ``hatted_constant`` whether the finite
    part of its counterterms holds its hatted parts; every back-end says it, there is no default. ``False``: the finite
    part is projected to four dimensions, so it is a datum in ``D = 4`` only; the driver then refuses a target above the
    order, and the data in ``D != 4`` come without a finite part (:func:`as_declared`)."""

    max_order: int
    bookkeepings: frozenset[str]
    exact_finite: bool
    hatted_constant: bool


@dataclass
class PreparedGraph:
    """The dimension-independent part of a back-end's work on one graph (symbolic integrand, parts, combinations).

    ``data`` is private to the back-end that prepared it; ``degree`` bounds the polynomial degree in the internal
    hatted dimension (:mod:`hepkit_renorm.loops`).
    """

    graph: GraphRecord
    loops: int
    omega: Fraction
    degree: int
    data: object = field(repr=False, default=None)


class LoopBackend(Protocol):
    """The interface of a loop back-end (module docstring). A back-end that subclasses it inherits the defaults of
    :attr:`cache_id` and :meth:`prepare_many`."""

    capabilities: Capabilities

    @property
    def cache_id(self) -> str:
        """The back-end's name in the cache keys (module docstring); default: the qualified class name."""
        return type(self).__qualname__

    def supports(self, graph: GraphRecord, request: LoopRequest = ONE_LOOP) -> bool:
        """True if the back-end can treat the graph under the request (loop order, forest)."""

    def prepare(self, graph: GraphRecord, model: Model, request: LoopRequest = ONE_LOOP) -> PreparedGraph:
        """Symbolic, dimension-independent preparation (can be reused for any samples and dimension)."""

    def prepare_many(
        self, graphs: Sequence[GraphRecord], model: Model, request: LoopRequest = ONE_LOOP, *, processes: int = 1
    ) -> list[PreparedGraph]:
        """:meth:`prepare` for many graphs, in order; the default prepares them one after the other (``processes`` is
        a hint a back-end may use)."""
        return [self.prepare(g, model, request) for g in graphs]

    def evaluate(self, prepared: PreparedGraph, fingerprinter: Fingerprinter, samples: Samples) -> Laurent:
        """The local ultraviolet data on the samples (in ``fingerprinter.dimension`` dimensions). A back-end whose
        finite part is projected to four dimensions gives it in ``D = 4`` only (:func:`as_declared`)."""


def as_declared(backend: LoopBackend, dimension: int, laurent: Laurent) -> Laurent:
    """The data ``laurent`` of ``backend`` on samples in ``dimension`` dimensions, without the finite part
    (:meth:`~hepkit_renorm.laurent.Laurent.without_finite`) in ``D != 4`` unless the back-end declares that it holds
    the hatted parts (:attr:`Capabilities.hatted_constant`; a back-end that does not say so is not believed).
    :func:`local_uv` and :func:`evaluate_jobs` return no other data."""
    declared = getattr(getattr(backend, "capabilities", None), "hatted_constant", None)
    if dimension == 4 or declared:
        return laurent
    if declared is None:
        why = "the back-end does not say whether its finite part holds the hatted parts (capabilities.hatted_constant)"
    else:
        why = (
            "the back-end returns the finite part projected to four dimensions (capabilities.hatted_constant is "
            "False), so its hatted parts would be missing"
        )
    return laurent.without_finite(f"in D = {dimension}: {why}")


def _default_backend() -> LoopBackend:
    from .loops import OneLoopBackend  # the one-loop back-end imports this module

    return OneLoopBackend()


def local_uv(
    graph: GraphRecord, model: Model, fingerprinter: Fingerprinter, samples: Samples, backend: LoopBackend | None = None
) -> Laurent:
    """``backend.evaluate(backend.prepare(graph, model), fingerprinter, samples)`` (default: one loop)."""
    be = backend or _default_backend()
    if not be.supports(graph):
        raise NotImplementedError(f"the back-end does not support the graph {graph.name or ''}")
    return as_declared(be, fingerprinter.dimension, be.evaluate(be.prepare(graph, model), fingerprinter, samples))


# ---------------------------------------------------------------------------------------------- many graphs
_POOL_STATE: dict[str, object] = {}


def _pool_task(index: int) -> tuple[int, Laurent]:
    backend, jobs = _POOL_STATE["backend"], _POOL_STATE["jobs"]
    pg, fp, smp = jobs[index]
    return index, as_declared(backend, fp.dimension, backend.evaluate(pg, fp, smp))


def evaluate_jobs(
    jobs: Sequence[tuple[PreparedGraph, Fingerprinter, Samples]],
    *,
    backend: LoopBackend | None = None,
    processes: int = 1,
) -> list[Laurent]:
    """:meth:`LoopBackend.evaluate` for many ``(prepared graph, fingerprinter, samples)`` jobs (any mix of classes,
    primes, dimensions and parameter points). With ``processes > 1`` the jobs are distributed over forked worker
    processes, the most expensive first (estimated by the number of part combinations and the degree in the hatted
    dimension). A worker gives back the whole :class:`~hepkit_renorm.laurent.Laurent` (the rational coefficients, the
    transcendental channel, ``exact`` and ``finite_missing``), so the results are identical, since everything is exact
    and deterministic. What the back-end returns has to be data that can be sent between processes: otherwise Python's
    own error ends the call. Default back-end: one loop."""
    be = backend or _default_backend()
    jobs = list(jobs)
    if processes <= 1 or len(jobs) < 2:
        return [as_declared(be, fp.dimension, be.evaluate(pg, fp, smp)) for pg, fp, smp in jobs]
    import multiprocessing

    def cost(k: int) -> int:
        pg, fp, _ = jobs[k]
        combos = len(getattr(pg.data, "combinations", ()) or ())
        return (combos + 1) * (pg.degree + 1) * fp.dimension

    order = sorted(range(len(jobs)), key=lambda k: -cost(k))
    _POOL_STATE.update(backend=be, jobs=jobs)
    try:
        with multiprocessing.get_context("fork").Pool(min(processes, len(jobs))) as pool:
            results = dict(pool.imap_unordered(_pool_task, order))
    finally:
        _POOL_STATE.clear()
    return [results[k] for k in range(len(jobs))]
