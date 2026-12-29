"""Local results per class of external legs: the summed ultraviolet data of all graphs of a class.

For a leg class ``(Phi_1, ..., Phi_n)`` and an order ``l`` this module enumerates the graphs
(:mod:`hepkit_renorm.diagrams`), evaluates each with a loop back-end (:mod:`hepkit_renorm.loops`) on fingerprint
samples, and sums them (report 02_method sec:m-algorithm steps 2-4 and 7-8)::

    K_f T Gamma_{Phi_1..Phi_n}^(l)  =  (i/(16 pi^2))^l  sum_{r, k}  c[r, k]  eta^r / eps^k

``c[r, k]`` is a value on every sample (:class:`~hepkit_renorm.laurent.Laurent`), in the units of the order: a graph
with ``L_G < l`` loops (its other ``l - L_G`` orders in its counterterm vertices, whose Laurent couplings the
back-end applies) enters with ``(-i)^(l - L_G)`` (:meth:`~hepkit_renorm.laurent.Laurent.in_order`), the only place
where graphs of different loop numbers meet. The readouts of :class:`~hepkit_renorm.laurent.Readout` act on the sum.
At one loop the two numbers the recipe needs are

* ``N0 = c[0, 1]`` (every class): the pole. At ghost number zero it equals ``-16 pi^2 eps V_{deltaS}`` (the vertex
  function of the counterterm with ``1/(16 pi^2 eps)`` written as unity); at ghost number one it equals
  ``-16 pi^2 eps V_{b_d deltaS}`` (the pole identity ``[(Delta . Gamma)^(1)]_div + b_d deltaS^(1) = 0``);
* ``N1 = c[1, 1]`` at ghost number one in ``D = 4`` with physical external spinors: the finite breaking ``P N1``
  (report eq:N0N1; ``X_1`` is its local functional).

The values are exact (``GF(p)``) on the samples of a :class:`~hepkit_renorm.fingerprint.Fingerprinter`, so the
same samples evaluate any local functional (:meth:`ClassResult.compare`, or a fingerprint matrix of a basis on
``ClassResult.samples`` for :mod:`hepkit_renorm.linalg`). ``N1`` is there only where the back-end has the whole finite
part: one that projects it to four dimensions has none in ``D != 4``, and one that is asked for the poles of a class has
none at all. Reading it there is refused by name (:attr:`~hepkit_renorm.laurent.Laurent.finite_missing`). A class
without graphs is zero.

Requests and checks
-------------------
Every graph is evaluated under one :class:`~hepkit_renorm.backend.LoopRequest` (default: the order and bookkeeping of
the :class:`ClassComputer`, which at order 1 is :data:`~hepkit_renorm.backend.ONE_LOOP`). A request for complete
finite parts (``exact``) is refused (:class:`~hepkit_renorm.backend.BookkeepingError`) unless the back-end declares
them (``capabilities.exact_finite``). For a bookkeeping-B request that is not exact, the pole data of every graph
(keys ``k >= 1``) may contain only the transcendental monomials of
:meth:`Constants.allowed(order) <hepkit_renorm.laurent.Constants.allowed>` (check C1 of ``GENERAL_BOOKKEEPING`` 2.9,
per graph): a ``logM`` or a logarithm there is an unsubtracted or wrong element, and
:class:`~hepkit_renorm.laurent.NonLocalReadout` names the graph. Exact back-ends, bookkeeping-A requests and keys
``k <= 0`` legitimately carry such monomials and are not checked.

Physical external legs
----------------------
:func:`physical_samples` projects the spinor polarisation of every fermion leg on its physical chirality (report
``Pphys``: the sterile partners have no external legs): ``P_c u`` for ``Psi``, ``P_cbar`` for ``Psibar`` and the
chirality of the field for a source, as in :mod:`hepkit_renorm.classes` (``gamma5`` is symmetric in the explicit
representation, so row and column legs are projected alike). The finite breaking ``P N1`` is read on physical
samples in ``D = 4``; the poles are compared on full Dirac spinors in ``D > 4``, where the evanescent poles of
graphs with the breaking vertex on an external fermion (``Delta_1`` couples the physical to the sterile chirality)
are non-zero.

Insertions
----------
The graphs of a class of ghost number ``0`` have no insertion (``Gamma``); those of ghost number ``1`` exactly one
vertex of an insertion family (``Delta . Gamma``, linear in the breaking). Higher ghost numbers have no loop graphs
in the recipe.

Flavour
-------
With flavour slots every graph is a sum of flavour pieces (:func:`~hepkit_renorm.graphs.flavour_pieces`): a
:class:`~hepkit_renorm.flavour.Structure` ``W``, a power ``N_f^loops`` and a flavour-blind graph. Only the
flavour-blind graphs are evaluated, on the flavour-blind samples of the class
(:func:`~hepkit_renorm.flavour.flavour_blind`: the polarisations without their flavour factors, no flavour matrices),
so the cost is that of one family; no flavour component is enumerated. The class result is organised by structure,
``{W: L_W}`` with ``L_W`` the flavour-blind sum of the graphs with structure ``W`` (times ``N_f^loops``,
:meth:`ClassResult.by_structure`), and its value on the samples is ``sum_W structure_values(W) x L_W``
(:class:`FlavourContraction`; the reference is :func:`~hepkit_renorm.flavour.factorised_evaluation`), which is what
:attr:`ClassResult.laurent` and the class data of :mod:`hepkit_renorm.loopdata` return. Without flavour slots
nothing changes (one piece per graph, the samples themselves).

Cache (:class:`ResultCache`)
----------------------------
The value of one graph on one set of samples is stored as a JSON file under a directory chosen by the user, named
by a SHA-256 key of everything it depends on: the graph record (vertex functions, ends, dimensions and orders, the
Laurent couplings of the vertices that have one, propagators, symmetry factor), the back-end, the prime, the
dimension, the embedding of ``i``, the parameter values, the sample arrays (with flavour: the per-sample flavour
matrices, if the samples carry any) and the request when it is not :data:`~hepkit_renorm.backend.ONE_LOOP`. A
changed rule, sample or request gives a new key. The entry holds the rational coefficients and, only when present,
the transcendental channel (``"transcendental"``), the flag ``"exact"`` and why the finite part is missing
(``"finite_missing"``). The back-end's code enters only through its :attr:`~hepkit_renorm.backend.LoopBackend.cache_id`
(default: its class name) and :data:`CACHE_VERSION`, one of
which must change when a back-end changes its values. What a back-end declares when a value is read holds for this
value, as for a new one (:func:`~hepkit_renorm.backend.as_declared`). With flavour the cached values are those of the
flavour-blind graphs on the flavour-blind samples, which carry no flavour matrices: they do not depend on the matrices
(nor on the structure of the piece, which multiplies them afterwards), so a cache stays valid for any per-sample
matrices; matrices fixed in the fingerprinter's values enter the key (conservatively).
"""

from __future__ import annotations

import hashlib
import json
import os
import time
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace
from fractions import Fraction
from pathlib import Path

import numpy as np

from .backend import ONE_LOOP, BookkeepingError, LoopBackend, LoopRequest, as_declared
from .classes import spinor_chirality
from .diagrams import Enumeration, VertexFamily, enumerate_graphs, graph_propagators, store_families
from .fingerprint import Fingerprinter, Samples
from .flavour import FlavourAlgebra, Structure, flavour_blind, flavour_role, structure_values
from .graphs import NO_FLAVOUR, ExternalEnd, FlavourPiece, GraphPropagator, GraphRecord, flavour_pieces
from .laurent import Constants, Laurent, NonLocalReadout
from .loops import OneLoopBackend, evaluate_graphs
from .spec import Model
from .store import OrderStore

__all__ = [
    "ClassComputer",
    "ClassResult",
    "FlavourContraction",
    "GraphResult",
    "ResultCache",
    "check_local",
    "graph_digest",
    "job_processes",
    "physical_samples",
    "request_digest",
    "samples_digest",
]

CACHE_VERSION = "1"
"""Version of the cache layout and of the key; bumped whenever a value could change for an unchanged key."""


# ---------------------------------------------------------------------------------------------- samples
def physical_samples(fp: Fingerprinter, samples: Samples) -> Samples:
    """The samples with the spinor polarisation of every fermion leg projected on its physical chirality (the flavour
    data are kept: the projection does not touch the flavour slot)."""
    table = fp.model.fields
    pl, pr = fp.rep.projectors
    proj = {"L": pl.astype(object), "R": pr.astype(object)}
    p = fp.field.p
    pols = []
    for leg, pol in zip(samples.legs, samples.polarisations):
        fi = table[leg.field]
        out = pol
        for axis, slot in enumerate(fi.slots, start=1):
            if slot.space.kind == "spinor":
                m = proj[spinor_chirality(fp.model, fi)]
                moved = np.moveaxis(out.astype(object), axis, -1)
                out = np.moveaxis(moved.dot(m.T) % p, -1, axis).astype(np.int64)
        pols.append(out)
    return replace(samples, polarisations=tuple(pols))


class FlavourContraction:
    """The flavour part of class data on one set of samples (module docstring): ``blind`` are the flavour-blind
    samples on which the flavour-blind graphs are evaluated (the samples themselves without flavour), and
    :meth:`apply` multiplies flavour-blind data by ``N_f^loops`` and the values of a structure on the samples
    (:func:`~hepkit_renorm.flavour.structure_values` with the flavour vectors of the start and end legs and the
    matrices of the samples or of the fingerprinter)."""

    def __init__(self, fp: Fingerprinter, samples: Samples) -> None:
        self.fp, self.samples = fp, samples
        model = fp.model
        roles = [flavour_role(model, leg.field) for leg in samples.legs]
        self.algebra = FlavourAlgebra(model) if model.flavour_matrices or any(roles) else None
        self._values: dict[tuple[Structure, int], np.ndarray] = {}
        if any(roles):
            blind, phis = flavour_blind(fp, samples)
            self.blind = replace(blind, parameters={})
            self._starts = [phis[k] for k, r in enumerate(roles) if r == "start"]
            self._ends = [phis[k] for k, r in enumerate(roles) if r == "end"]
        else:
            self.blind = replace(samples, parameters={}) if samples.parameters else samples
            self._starts = self._ends = []

    def values(self, structure: Structure, loops: int = 0) -> np.ndarray | None:
        """``N_f^loops x`` the values of ``structure`` on the samples (``None`` for the trivial factor 1)."""
        if not structure.chains and not structure.traces and not loops:
            return None
        key = (structure, loops)
        if key not in self._values:
            p = self.fp.field.p
            val = structure_values(self.algebra, self.fp, structure, self.samples, self._starts, self._ends)
            scale = pow(self.fp.model.generations, loops, p)
            self._values[key] = (val.astype(object) * scale % p).astype(np.int64)
        return self._values[key]

    def apply(self, structure: Structure, loops: int, laurent: Laurent) -> Laurent:
        """Flavour-blind data times the flavour factor of ``(structure, loops)`` (the data on the samples)."""
        val = self.values(structure, loops)
        if val is None:
            return laurent
        return laurent.multiply(val)


# ---------------------------------------------------------------------------------------------- results
@dataclass(frozen=True)
class GraphResult:
    """The data of one flavour piece of a graph (one per graph without flavour): its description, symmetry factor,
    Wick sign, ``power`` (retired, always 0: the back-end applies the vertex couplings,
    :class:`~hepkit_renorm.diagrams.Topology`) and its Laurent coefficients on the samples, in the units of its own
    loop number; ``structure`` and ``identity_loops`` of the piece and ``blind``, its flavour-blind Laurent
    coefficients on the flavour-blind samples (without ``N_f^loops``; equal to ``laurent`` without flavour)."""

    name: str
    symmetry_factor: Fraction
    sign: int
    power: int
    laurent: Laurent
    structure: Structure = NO_FLAVOUR
    identity_loops: int = 0
    blind: Laurent | None = None


@dataclass
class ClassResult:
    """The summed local data of the graphs of one leg class on one set of samples (module docstring)."""

    fields: tuple[str, ...]
    ghost_number: int
    order: int
    samples: Samples
    fingerprinter: Fingerprinter
    graphs: list[GraphResult] = field(default_factory=list)
    vanishing: list[str] = field(default_factory=list)
    seconds: float = 0.0
    cached: int = 0

    def by_structure(self) -> dict[Structure, Laurent]:
        """The flavour-blind sums ``L_W`` per structure (module docstring; ``N_f^loops`` included), on the
        flavour-blind samples, in the units of the order; without flavour ``{NO_FLAVOUR: laurent}``."""
        out: dict[Structure, Laurent] = {}
        p = self.fingerprinter.field.p
        for g in self.graphs:
            lau = (g.blind if g.blind is not None else g.laurent).in_order(self.order, self.fingerprinter)
            if g.identity_loops:
                lau = lau.scale(pow(self.fingerprinter.model.generations, g.identity_loops, p))
            out[g.structure] = out[g.structure] + lau if g.structure in out else lau
        return out

    def by_loops(self) -> dict[int, Laurent]:
        """The sums over the graphs of each loop number ``L`` in their own units ``(i/(16 pi^2))^L`` (at order ``l >
        1`` the graphs with counterterm vertices have ``L < l`` and carry the remaining ``1/(16 pi^2)`` in their
        vertices; :attr:`laurent` converts them to the units of the order)."""
        out: dict[int, Laurent] = {}
        for g in self.graphs:
            lau = g.laurent
            out[lau.loops] = out[lau.loops] + lau if lau.loops in out else lau
        return out

    @property
    def laurent(self) -> Laurent:
        """Sum over the graphs in the units ``(i/(16 pi^2))^order`` of the order: every graph after
        :meth:`~hepkit_renorm.laurent.Laurent.in_order` (module docstring). Without graphs it is zero, exactly and at
        every key: no back-end was asked, so nothing can be missing."""
        total = None
        for g in self.graphs:
            lau = g.laurent.in_order(self.order, self.fingerprinter)
            total = lau if total is None else total + lau
        if total is None:
            return Laurent(self.order, self.fingerprinter.field, self.samples.n, {}, exact=True)
        return total

    @property
    def N0(self) -> np.ndarray:
        """One loop: the pole residue ``c[0, 1]`` summed over the graphs."""
        return self.laurent.N0

    @property
    def N1(self) -> np.ndarray:
        """One loop: the ``eta / eps`` coefficient ``c[1, 1]`` (``P N1`` in ``D = 4`` with physical legs); refused
        (:class:`~hepkit_renorm.backend.BookkeepingError`) when the finite part is missing (module docstring)."""
        return self.laurent.N1

    def compare(self, values: np.ndarray, r: int = 0, k: int = 1) -> bool:
        """True if ``c[r, k]`` equals ``values`` on every sample (e.g. ``fingerprinter.functional(F, samples)``), which
        it cannot if a transcendental monomial has a part there that is not zero in the sum of the graphs; refused like
        :attr:`N1` for ``r >= k`` when the finite part is missing, and for ``k <= 0`` when the data are not exact
        (:meth:`~hepkit_renorm.laurent.Laurent.coefficient`)."""
        total, p = self.laurent, self.fingerprinter.field.p
        rational = np.array_equal(total.coefficient(r, k) % p, np.asarray(values, dtype=np.int64) % p)
        return bool(rational and not total.nonzero_monomials([(r, k)]))


def check_local(name: str, lau: Laurent, request: LoopRequest) -> None:
    """Check C1 on the data of one graph (module docstring): for a bookkeeping-B request that is not exact, no
    transcendental monomial outside :meth:`Constants.allowed(request.order)
    <hepkit_renorm.laurent.Constants.allowed>` is non-zero at a key ``k >= 1``. Raises
    :class:`~hepkit_renorm.laurent.NonLocalReadout` naming the graph."""
    if request.bookkeeping != "B" or request.exact:
        return
    allowed = Constants.allowed(request.order)
    poles = {rk for per in lau.transcendental.values() for rk in per if rk[1] >= 1}
    bad = sorted(lau.nonzero_monomials(poles) - allowed)
    if bad:
        raise NonLocalReadout(
            f"graph {name or 'unnamed'}: the pole data contain {bad}, not admitted at order {request.order} "
            f"(allowed: {sorted(allowed)}); an unsubtracted or wrong forest element (check C1)"
        )


def job_processes(backend: LoopBackend, request: LoopRequest, processes: int) -> int:
    """The worker count for evaluating graphs under ``request``: ``processes`` for a :data:`ONE_LOOP
    <hepkit_renorm.backend.ONE_LOOP>` request to a back-end without complete finite parts, else 1.

    The values do not depend on it: the workers of :func:`~hepkit_renorm.backend.evaluate_jobs` give back the whole
    :class:`~hepkit_renorm.laurent.Laurent`, the transcendental channel and ``exact`` included. Beyond the plain
    one-loop poles the graphs are evaluated in this process, one after the other."""
    if request == ONE_LOOP and not backend.capabilities.exact_finite:
        return processes
    return 1


def check_request(backend: LoopBackend, request: LoopRequest) -> None:
    """Refuse a request the back-end cannot serve: complete finite parts from a back-end without them
    (:class:`~hepkit_renorm.backend.BookkeepingError`)."""
    if request.exact and not backend.capabilities.exact_finite:
        raise BookkeepingError(
            f"the request asks for complete finite parts (exact) and the back-end {backend.cache_id} returns poles "
            "only (capabilities.exact_finite is False)"
        )


# ---------------------------------------------------------------------------------------------- cache
def _canonical(e) -> str:
    return e.to_canonical_string()


def graph_digest(graph: GraphRecord) -> str:
    """A stable description of a graph record (everything its value depends on)."""
    parts = [
        "legs:" + ";".join(f"{leg.field}|{','.join(map(_canonical, leg.labels))}|{leg.momentum}" for leg in graph.legs)
    ]
    for v in graph.vertices:
        ends = ",".join(f"e{x.leg}" if isinstance(x, ExternalEnd) else f"p{x.propagator}.{x.side}" for x in v.ends)
        legs = ";".join(f"{leg.field}|{','.join(map(_canonical, leg.labels))}|{leg.momentum}" for leg in v.legs)
        parts.append(f"v:{legs}|{ends}|{sorted(v.outgoing)}|{v.dimension}|{v.order}|{_canonical(v.value)}")
        if v.laurent is not None:
            parts.append("l:" + ";".join(f"{r},{e}:{_canonical(x)}" for (r, e), x in sorted(v.laurent.items())))
    for pr in graph.propagators:
        labs = "|".join(",".join(map(_canonical, side)) for side in pr.labels)
        dens = ";".join(f"{_canonical(m)}^{n}" for m, n in pr.denominators)
        parts.append(f"p:{pr.fields}|{labs}|{_canonical(pr.numerator)}|{dens}")
    parts.append(f"s:{graph.symmetry_factor}")
    return "\n".join(parts)


def request_digest(request: LoopRequest) -> str:
    """A stable description of a request (it enters a cache key only when it is not ``ONE_LOOP``)."""
    return f"request:{request.order}|{request.bookkeeping}|{int(request.exact)}|{int(request.records)}"


def samples_digest(fp: Fingerprinter, samples: Samples) -> str:
    """SHA-256 of everything the samples' values depend on besides the graph (module docstring, cache): model, prime,
    dimension, embedding of ``i``, parameter values, momenta, polarisations and per-sample flavour matrices."""
    h = hashlib.sha256()
    h.update(
        repr(
            (
                fp.model.name,
                fp.field.p,
                fp.dimension,
                fp.rep.i_sign,
                sorted(
                    (k, np.asarray(v).tolist() if isinstance(v, np.ndarray) else int(v)) for k, v in fp.values.items()
                ),
            )
        ).encode()
    )
    for leg in samples.legs:
        h.update(f"{leg.field}|{leg.momentum}".encode())
        h.update(np.ascontiguousarray(samples.momenta[leg.momentum], dtype=np.int64).tobytes())
    for pol in samples.polarisations:
        h.update(repr(pol.shape).encode())
        h.update(np.ascontiguousarray(pol, dtype=np.int64).tobytes())
    for key in sorted(samples.parameters):  # per-sample flavour matrices (none without flavour)
        h.update(key.encode())
        h.update(np.ascontiguousarray(samples.parameters[key], dtype=np.int64).tobytes())
    return h.hexdigest()


class ResultCache:
    """Per-graph values on disk (module docstring): ``directory/<key[:2]>/<key>.json``."""

    def __init__(self, directory: str | os.PathLike) -> None:
        self.directory = Path(directory)
        self.directory.mkdir(parents=True, exist_ok=True)

    @staticmethod
    def key(
        graph: GraphRecord, backend: LoopBackend, fp: Fingerprinter, samples: Samples, request: LoopRequest = ONE_LOOP
    ) -> str:
        """The key of a graph's value (module docstring); the request enters only when it is not ``ONE_LOOP``."""
        h = hashlib.sha256()
        parts = [CACHE_VERSION, backend.cache_id, graph_digest(graph), samples_digest(fp, samples)]
        if request != ONE_LOOP:
            parts.append(request_digest(request))
        for part in parts:
            h.update(part.encode())
            h.update(b"\0")
        return h.hexdigest()

    def _path(self, key: str) -> Path:
        return self.directory / key[:2] / f"{key}.json"

    def get(self, key: str, fp: Fingerprinter, n: int) -> Laurent | None:
        path = self._path(key)
        if not path.exists():
            return None
        doc = json.loads(path.read_text())
        if doc.get("key") != key:
            return None

        def read(per: Mapping[str, list]) -> dict[tuple[int, int], np.ndarray]:
            return {tuple(int(x) for x in rk.split(",")): np.array(v, dtype=np.int64) for rk, v in per.items()}

        trans = {t: read(per) for t, per in doc.get("transcendental", {}).items()}
        return Laurent(
            int(doc["loops"]),
            fp.field,
            n,
            read(doc["coefficients"]),
            trans,
            bool(doc.get("exact", False)),
            tuple(doc.get("finite_missing", ())),
        )

    def put(self, key: str, lau: Laurent, name: str = "") -> None:
        path = self._path(key)
        path.parent.mkdir(parents=True, exist_ok=True)

        def write(per: Mapping[tuple[int, int], np.ndarray]) -> dict[str, list]:
            return {f"{r},{k}": np.asarray(c, dtype=np.int64).tolist() for (r, k), c in sorted(per.items())}

        doc = {
            "key": key,
            "name": name,
            "loops": lau.loops,
            "prime": lau.field.p,
            "coefficients": write(lau.coefficients),
        }
        if lau.transcendental:
            doc["transcendental"] = {t: write(per) for t, per in sorted(lau.transcendental.items())}
        if lau.exact:
            doc["exact"] = True
        if lau.finite_missing:
            doc["finite_missing"] = list(lau.finite_missing)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(doc))
        tmp.replace(path)


# ---------------------------------------------------------------------------------------------- driver
class ClassComputer:
    """Graphs and summed local data of leg classes at a fixed order, for one model and order store.

    ``order`` is the loop order ``l`` of sec:m-algorithm (families: :func:`~hepkit_renorm.diagrams.store_families`
    of the store with ``bookkeeping`` ``"A"`` or ``"B"`` and ``form`` ``"forest"`` or ``"vertex"``); ``backend`` the
    loop back-end (default: one loop); ``cache`` an optional :class:`ResultCache`; ``processes`` the number of
    forked workers for the graph evaluation (one for a request other than ``ONE_LOOP``, :func:`job_processes`).
    :attr:`request` is the default request of the evaluations (module
    docstring).
    """

    def __init__(
        self,
        model: Model,
        store: OrderStore,
        order: int = 1,
        *,
        backend: LoopBackend | None = None,
        cache: ResultCache | None = None,
        processes: int = 1,
        families: Sequence[VertexFamily] | None = None,
        propagators: Mapping[tuple[str, str], GraphPropagator] | None = None,
        bookkeeping: str = "B",
        form: str = "forest",
    ) -> None:
        if bookkeeping not in ("A", "B"):
            raise ValueError("bookkeeping is 'A' or 'B'")
        self.model, self.store, self.order = model, store, order
        self.bookkeeping, self.form = bookkeeping, form
        self.backend = backend or OneLoopBackend()
        self.cache, self.processes = cache, processes
        self.families = (
            tuple(families)
            if families is not None
            else tuple(store_families(model, store, order, bookkeeping, form=form))
        )
        self.propagators = dict(propagators) if propagators is not None else graph_propagators(model, store)

    @property
    def request(self) -> LoopRequest:
        """The default request: ``ONE_LOOP`` at order 1 (the forest is empty, the bookkeeping does not matter), else
        the order and the bookkeeping of the computer."""
        return ONE_LOOP if self.order == 1 else LoopRequest(order=self.order, bookkeeping=self.bookkeeping)

    def resolve(self, request: LoopRequest | None) -> LoopRequest:
        """``request`` (default :attr:`request`), checked against the computer and the back-end: same order, and
        complete finite parts only from an exact back-end (:func:`check_request`)."""
        req = self.request if request is None else request
        if req.order != self.order:
            raise ValueError(f"a request of order {req.order} for the graphs of order {self.order}")
        check_request(self.backend, req)
        return req

    def ghost_number(self, fields: Sequence[str]) -> int:
        return sum(self.model.fields[f].ghost_number for f in fields)

    def insertions(self, fields: Sequence[str]) -> int:
        """Number of insertion vertices of the graphs of a class (module docstring)."""
        g = self.ghost_number(fields)
        if g not in (0, 1):
            raise ValueError(f"classes of ghost number {g} have no loop graphs in the recipe")
        return g

    def enumerate(self, fields: Sequence[str]) -> Enumeration:
        """The graphs of a class (:func:`~hepkit_renorm.diagrams.enumerate_graphs`)."""
        return enumerate_graphs(
            self.model, fields, self.families, self.propagators, order=self.order, insertions=self.insertions(fields)
        )

    def records(self, fields: Sequence[str]) -> tuple[Enumeration, list[GraphRecord]]:
        """The enumeration of a class and the graph records of its topologies (same order)."""
        enum = self.enumerate(fields)
        return enum, enum.records(self.model, self.propagators)

    def samples(
        self, fp: Fingerprinter, fields: Sequence[str], n: int, *, salt: int = 0, physical: bool = False
    ) -> Samples:
        """``n`` samples of the class; ``physical=True`` projects the external spinors (module docstring)."""
        smp = fp.samples(list(fields), n, salt)
        return physical_samples(fp, smp) if physical else smp

    def compute(
        self, fields: Sequence[str], fp: Fingerprinter, samples: Samples, request: LoopRequest | None = None
    ) -> ClassResult:
        """Enumerate, evaluate (with the cache) and sum the graphs of a class on ``samples`` (their flavour-blind
        pieces on the flavour-blind samples, contracted with the flavour structures, module docstring), under
        ``request`` (default :attr:`request`; checked by :meth:`resolve`, every graph by :func:`check_local`)."""
        t0 = time.time()
        req = self.resolve(request)
        fields = tuple(fields)
        if tuple(leg.field for leg in samples.legs) != fields:
            raise ValueError("the samples belong to another class")
        enum, recs, pieces = self.pieces(fields)
        table = self.model.fields
        flavour = FlavourContraction(fp, samples)
        values: dict[int, Laurent] = {}
        todo: list[int] = []
        keys = {}
        for k, (_, pc) in enumerate(pieces):
            if self.cache is not None:
                keys[k] = ResultCache.key(pc.graph, self.backend, fp, flavour.blind, req)
                hit = self.cache.get(keys[k], fp, samples.n)
                if hit is not None:
                    values[k] = as_declared(self.backend, fp.dimension, hit)
                    continue
            todo.append(k)
        if todo:
            prepared = self.backend.prepare_many(
                [pieces[k][1].graph for k in todo], self.model, req, processes=self.processes
            )
            for k, lau in zip(
                todo,
                evaluate_graphs(
                    prepared,
                    fp,
                    {fields: flavour.blind},
                    backend=self.backend,
                    processes=job_processes(self.backend, req, self.processes),
                ),
            ):
                values[k] = lau
                if self.cache is not None:
                    self.cache.put(keys[k], lau, pieces[k][1].graph.name)
        out = ClassResult(
            fields,
            self.ghost_number(fields),
            self.order,
            samples,
            fp,
            vanishing=[t.describe(enum.families) for t in enum.vanishing],
            cached=len(pieces) - len(todo),
        )
        for k, (i, pc) in enumerate(pieces):
            top, g = enum.topologies[i], recs[i]
            blind = values[k]
            check_local(g.name, blind, req)
            out.graphs.append(
                GraphResult(
                    g.name,
                    g.symmetry_factor,
                    g.grassmann_sign(table),
                    top.power,
                    flavour.apply(pc.structure, pc.identity_loops, blind),
                    pc.structure,
                    pc.identity_loops,
                    blind,
                )
            )
        out.seconds = time.time() - t0
        return out

    def laurent(
        self, fields: Sequence[str], fp: Fingerprinter, samples: Samples, request: LoopRequest | None = None
    ) -> Laurent:
        """The class sum of order ``l`` on ``samples``: every graph after
        :meth:`~hepkit_renorm.laurent.Laurent.in_order` (module docstring). Raises
        :class:`~hepkit_renorm.backend.BookkeepingError` when ``request.exact`` and the back-end has no complete
        finite parts, and :class:`~hepkit_renorm.laurent.NonLocalReadout` naming a graph that fails check C1."""
        return self.compute(fields, fp, samples, request).laurent

    def pieces(self, fields: Sequence[str]) -> tuple[Enumeration, list[GraphRecord], list[tuple[int, FlavourPiece]]]:
        """The enumeration, the graph records and the flavour pieces ``(graph index, piece)`` of a class."""
        enum, recs = self.records(fields)
        return enum, recs, [(i, pc) for i, g in enumerate(recs) for pc in flavour_pieces(g, self.model)]
