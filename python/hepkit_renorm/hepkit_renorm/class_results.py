"""Local results per class of external legs: the summed ultraviolet data of all graphs of a class.

For a leg class ``(Phi_1, ..., Phi_n)`` and an order ``l`` this module enumerates the graphs
(:mod:`hepkit_renorm.diagrams`), evaluates each with a loop back-end (:mod:`hepkit_renorm.loops`) on fingerprint
samples, and sums them (report 02_method sec:m-algorithm steps 2-4 and 7-8)::

    T Gamma_{Phi_1..Phi_n}^(l)  =  (i/(16 pi^2))^L  sum_{r, k}  c[r, k]  eta^r / eps^k  + ...

``c[r, k]`` is a value on every sample (:class:`~hepkit_renorm.laurent.Laurent`). At one loop the two numbers the
recipe needs are

* ``N0 = c[0, 1]`` (every class): the pole. At ghost number zero it equals ``-16 pi^2 eps V_{deltaS}`` (the vertex
  function of the counterterm with ``1/(16 pi^2 eps)`` written as unity); at ghost number one it equals
  ``-16 pi^2 eps V_{b_d deltaS}`` (the pole identity ``[(Delta . Gamma)^(1)]_div + b_d deltaS^(1) = 0``);
* ``N1 = c[1, 1]`` at ghost number one in ``D = 4`` with physical external spinors: the finite breaking ``P N1``
  (report eq:N0N1; ``X_1`` is its local functional).

The values are exact (``GF(p)``) on the samples of a :class:`~hepkit_renorm.fingerprint.Fingerprinter`, so the
same samples evaluate any local functional (:meth:`ClassResult.compare`, or a fingerprint matrix of a basis on
``ClassResult.samples`` for :mod:`hepkit_renorm.linalg`). Graphs with vertices of non-zero ``eps`` power (counterterm
insertions, ``l >= 2``) shift ``k`` by that power.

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
by a SHA-256 key of everything it depends on: the graph record (vertex functions, ends, dimensions and orders,
propagators, symmetry factor), the back-end, the prime, the dimension, the embedding of ``i``, the parameter values
and the sample arrays (with flavour: the per-sample flavour matrices, if the samples carry any). A changed rule or
sample gives a new key. The back-end's code enters only through its
:attr:`~hepkit_renorm.backend.LoopBackend.cache_id` (default: its class name) and :data:`CACHE_VERSION`, one of
which must change when a back-end changes its values. With flavour the cached values are those of the flavour-blind
graphs on the flavour-blind samples, which carry no flavour matrices: they do not depend on the matrices (nor on
the structure of the piece, which multiplies them afterwards), so a cache stays valid for any per-sample matrices;
matrices fixed in the fingerprinter's values enter the key (conservatively). Without flavour the keys are those of
stage A, so existing one-family caches stay valid.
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

from .backend import LoopBackend
from .classes import spinor_chirality
from .diagrams import Enumeration, VertexFamily, enumerate_graphs, graph_propagators, store_families
from .fingerprint import Fingerprinter, Samples
from .flavour import FlavourAlgebra, Structure, flavour_blind, flavour_role, structure_values
from .graphs import NO_FLAVOUR, ExternalEnd, FlavourPiece, GraphPropagator, GraphRecord, flavour_pieces
from .laurent import Laurent
from .loops import OneLoopBackend, evaluate_graphs
from .spec import Model
from .store import OrderStore

__all__ = [
    "ClassComputer",
    "ClassResult",
    "FlavourContraction",
    "GraphResult",
    "ResultCache",
    "physical_samples",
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
        p = self.fp.field.p
        return Laurent(
            laurent.loops,
            laurent.field,
            laurent.n,
            {rk: (np.asarray(c, dtype=object) * val % p).astype(np.int64) for rk, c in laurent.coefficients.items()},
        )


# ---------------------------------------------------------------------------------------------- results
@dataclass(frozen=True)
class GraphResult:
    """The data of one flavour piece of a graph (one per graph without flavour): its description, symmetry factor,
    Wick sign, ``eps`` power of its vertices and its Laurent coefficients on the samples (power shift applied);
    ``structure`` and ``identity_loops`` of the piece and ``blind``, its flavour-blind Laurent coefficients on the
    flavour-blind samples (without ``N_f^loops``; equal to ``laurent`` without flavour)."""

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
        flavour-blind samples; without flavour ``{NO_FLAVOUR: laurent}``."""
        out: dict[Structure, Laurent] = {}
        p = self.fingerprinter.field.p
        for g in self.graphs:
            lau = g.blind if g.blind is not None else g.laurent
            if g.identity_loops:
                lau = lau.scale(pow(self.fingerprinter.model.generations, g.identity_loops, p))
            out[g.structure] = out[g.structure] + lau if g.structure in out else lau
        return out

    def by_loops(self) -> dict[int, Laurent]:
        """The sums over the graphs of each loop number ``L`` (units ``(i/(16 pi^2))^L``; at order ``l > 1`` the
        graphs with counterterm vertices have ``L < l`` and carry the remaining ``1/(16 pi^2)`` in their vertices)."""
        out: dict[int, Laurent] = {}
        for g in self.graphs:
            lau = g.laurent
            out[lau.loops] = out[lau.loops] + lau if lau.loops in out else lau
        return out

    @property
    def laurent(self) -> Laurent:
        """Sum over the graphs, all of one loop number (zero data of loop number ``order`` without graphs)."""
        parts = self.by_loops()
        if len(parts) > 1:
            raise ValueError(f"graphs with {sorted(parts)} loops: use by_loops()")
        return (
            next(iter(parts.values())) if parts else Laurent(self.order, self.fingerprinter.field, self.samples.n, {})
        )

    @property
    def N0(self) -> np.ndarray:
        """One loop: the pole residue ``c[0, 1]`` summed over the graphs."""
        return self.laurent.N0

    @property
    def N1(self) -> np.ndarray:
        """One loop: the ``eta / eps`` coefficient ``c[1, 1]`` (``P N1`` in ``D = 4`` with physical legs)."""
        return self.laurent.N1

    def compare(self, values: np.ndarray, r: int = 0, k: int = 1) -> bool:
        """True if ``c[r, k]`` equals ``values`` on every sample (e.g. ``fingerprinter.functional(F, samples)``)."""
        return bool(
            np.array_equal(
                self.laurent.coefficient(r, k) % self.fingerprinter.field.p,
                np.asarray(values, dtype=np.int64) % self.fingerprinter.field.p,
            )
        )


def _shift(lau: Laurent, power: int) -> Laurent:
    if not power:
        return lau
    return Laurent(lau.loops, lau.field, lau.n, {(r, k - power): c for (r, k), c in lau.coefficients.items()})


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
    for pr in graph.propagators:
        labs = "|".join(",".join(map(_canonical, side)) for side in pr.labels)
        dens = ";".join(f"{_canonical(m)}^{n}" for m, n in pr.denominators)
        parts.append(f"p:{pr.fields}|{labs}|{_canonical(pr.numerator)}|{dens}")
    parts.append(f"s:{graph.symmetry_factor}")
    return "\n".join(parts)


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
    def key(graph: GraphRecord, backend: LoopBackend, fp: Fingerprinter, samples: Samples) -> str:
        h = hashlib.sha256()
        for part in (CACHE_VERSION, backend.cache_id, graph_digest(graph), samples_digest(fp, samples)):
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
        coeffs = {
            tuple(int(x) for x in rk.split(",")): np.array(v, dtype=np.int64) for rk, v in doc["coefficients"].items()
        }
        return Laurent(int(doc["loops"]), fp.field, n, coeffs)

    def put(self, key: str, lau: Laurent, name: str = "") -> None:
        path = self._path(key)
        path.parent.mkdir(parents=True, exist_ok=True)
        doc = {
            "key": key,
            "name": name,
            "loops": lau.loops,
            "prime": lau.field.p,
            "coefficients": {
                f"{r},{k}": np.asarray(c, dtype=np.int64).tolist() for (r, k), c in sorted(lau.coefficients.items())
            },
        }
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(doc))
        tmp.replace(path)


# ---------------------------------------------------------------------------------------------- driver
class ClassComputer:
    """Graphs and summed local data of leg classes at a fixed order, for one model and order store.

    ``order`` is the loop order ``l`` of sec:m-algorithm (families: :func:`~hepkit_renorm.diagrams.store_families`
    of the store, with the insertions of ``bookkeeping`` ``"A"`` or ``"B"``); ``backend`` the loop back-end
    (default: one loop); ``cache`` an optional :class:`ResultCache`; ``processes`` the number of forked workers for
    the graph evaluation.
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
        bookkeeping: str = "A",
    ) -> None:
        self.model, self.store, self.order = model, store, order
        self.backend = backend or OneLoopBackend()
        self.cache, self.processes = cache, processes
        self.families = (
            tuple(families) if families is not None else tuple(store_families(model, store, order, bookkeeping))
        )
        self.propagators = dict(propagators) if propagators is not None else graph_propagators(model, store)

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

    def compute(self, fields: Sequence[str], fp: Fingerprinter, samples: Samples) -> ClassResult:
        """Enumerate, evaluate (with the cache) and sum the graphs of a class on ``samples`` (their flavour-blind
        pieces on the flavour-blind samples, contracted with the flavour structures, module docstring)."""
        t0 = time.time()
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
                keys[k] = ResultCache.key(pc.graph, self.backend, fp, flavour.blind)
                hit = self.cache.get(keys[k], fp, samples.n)
                if hit is not None:
                    values[k] = hit
                    continue
            todo.append(k)
        if todo:
            prepared = self.backend.prepare_many(
                [pieces[k][1].graph for k in todo], self.model, processes=self.processes
            )
            for k, lau in zip(
                todo,
                evaluate_graphs(prepared, fp, {fields: flavour.blind}, backend=self.backend, processes=self.processes),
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
            blind = _shift(values[k], top.power)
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

    def pieces(self, fields: Sequence[str]) -> tuple[Enumeration, list[GraphRecord], list[tuple[int, FlavourPiece]]]:
        """The enumeration, the graph records and the flavour pieces ``(graph index, piece)`` of a class."""
        enum, recs = self.records(fields)
        return enum, recs, [(i, pc) for i, g in enumerate(recs) for pc in flavour_pieces(g, self.model)]
