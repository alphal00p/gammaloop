"""Graph records: the input of the loop back-ends (:mod:`hepkit_renorm.loops`).

A :class:`GraphRecord` is one Feynman graph of an amputated (1PI) vertex function ``Gamma_{Phi_1 ... Phi_n}``, in the
conventions of the report (02_method sec:m-objects, eq:m-Gamma): ``i Gamma = sum_G G`` and the value of ``G``
includes the Feynman rules ``i V`` of its vertices, the propagators ``D``, the symmetry factor and the Grassmann
sign (closed fermion and ghost loops included). The record holds data only; the loop integration is done by a
back-end. Nothing in this module depends on the loop order.

Contents of a record
--------------------
* ``legs``: the external legs of the vertex function, in the order of the Grassmann parameters ``theta_1 ...
  theta_n`` (the leg order of the class). Their labels are the free labels of the result and their momenta
  ``p(k, mu)`` are incoming; with :func:`~hepkit_renorm.functional.standard_legs` they are exactly the legs of the
  :class:`~hepkit_renorm.fingerprint.Fingerprinter` samples, so the value of the graph is evaluated on the same
  samples as the vertex functions of local operators.
* ``vertices``: each :class:`GraphVertex` carries a vertex function ``V`` (any expression in the vocabulary of
  :mod:`hepkit_renorm.tensors`, e.g. :class:`~hepkit_renorm.rules.VertexRule` values of ``S_0``, of ``Delta_1`` or of
  counterterms) with its own legs (field, labels, momentum number), and for every leg the :data:`End` it is joined
  to: an external leg (:class:`ExternalEnd`) or one end of a propagator (:class:`PropagatorEnd`). A leg number in
  ``outgoing`` denotes the outgoing momentum (as in :class:`~hepkit_renorm.rules.VertexRule`). ``dimension`` is the
  actual (weighted) mass dimension of the vertex: its leg dimensions plus its momenta plus the dimensions of its
  parameters, the largest over the monomials of its value (4 for ``S_0`` in a renormalisable model; ``Delta_1 = s
  S_0`` has dimension 5, since ``s`` raises the dimension by one; a super-renormalisable vertex with a numerical
  coupling less; :func:`~hepkit_renorm.diagrams.rule_dimension`), ``order`` its loop order (0 for ``S_0``, ``L`` for
  a counterterm of order ``L``); both enter power counting and the order bookkeeping of higher loops. ``laurent``
  (``None`` for a vertex without one) is the coupling of a vertex of a store entry with Laurent keys: ``{(r, e):
  vertex function}``, the coefficient of ``eta^r eps^e`` in units (loop factor stripped); a loop back-end that
  accepts such a vertex applies the whole coupling (``value`` is then only its ``(0, 0)`` part).
* ``propagators``: each :class:`GraphPropagator` joins two vertex legs. ``fields = (X, Y)``: the ``X`` end is
  joined to a leg of field ``X``, the ``Y`` end to a leg of field ``Y`` (for a Dirac field ``(Psi, Psibar)``, for a
  ghost ``(omega, omegabar)``, for a complex scalar ``(H, H^dagger)``), as in :class:`~hepkit_renorm.rules.Propagator`.
  The momentum ``k`` of the propagator flows into the vertex at the ``X`` end (for an odd field: along the arrow,
  from the ``Y = Xbar`` end to the ``X`` end). The value is ``numerator / prod_j (k^2 - m_j^2)^{n_j}`` with the
  numerator in ``k = p(0, mu)`` (:data:`~hepkit_renorm.rules.PROPAGATOR_MOMENTUM`) and the full ``d``-dimensional
  ``k^2`` (never split) in the denominators.

Derived, not typed in
---------------------
* :meth:`GraphRecord.routing`: the momentum of every propagator as a combination of loop momenta
  ``p(LOOP_MOMENTUM + l, mu)`` and external momenta, from momentum conservation at the vertices (spanning tree; the
  chords carry the loop momenta, in propagator order).
* :meth:`GraphRecord.grassmann_sign`: the Wick sign. Let ``S`` be the concatenation, over the vertices in record
  order, of the Grassmann-odd legs of each vertex in its leg order (the order of the ``theta`` of its vertex
  function); every external odd leg is the parameter ``theta_j`` of its class leg ``j``, every internal odd leg the
  token of its propagator end. The sign is the parity of the permutation that brings ``S`` to ``(X_1 Y_1) (X_2 Y_2)
  ... theta_1 theta_2 ...``: each odd propagator as its pair (``X`` end, ``Y`` end), then the external parameters in
  class order. A closed loop of odd propagators gets its ``-1`` from this rule. The product of the vertex
  functionals is taken in record order, which matters only when more than one vertex is Grassmann odd.
* :meth:`GraphRecord.superficial_degree`: ``omega(G) = 4 L + sum_v (dim_v - sum_legs dim) + sum_e (dim X_e + dim Y_e
  - 4)`` (mass dimension of the graph at ``d = 4``, with the actual vertex dimensions: the weighted degree of
  ``GENERAL_BOOKKEEPING`` 2.2; for vertices of dimension 4 it is ``4 - sum_ext dim``).
* :func:`subgraph_classes`: the leg classes of the proper 1PI subgraphs with ``omega >= 0`` (the elements of the
  forest), with their ghost numbers and orders: the input of the class-coverage check C10
  (``GENERAL_BOOKKEEPING`` 2.9).

Flavour (:func:`flavour_pieces`)
--------------------------------
With flavour slots (``generations > 1``, :mod:`hepkit_renorm.flavour`) a graph stays multiplet level and its flavour
dependence is a word in the flavour matrices, determined combinatorially from its vertices: every vertex value and
propagator numerator is split into ``(flavour factor) x (flavour-free rest)``
(:func:`~hepkit_renorm.flavour.split_flavour`); the flavour factors, with the flavour labels of the vertex legs
renamed to those of the external legs or of the propagator ends they are joined to, multiply into a flavour tensor
in the external flavour labels, which :meth:`~hepkit_renorm.flavour.FlavourAlgebra.structure` reads as a
:class:`~hepkit_renorm.flavour.Structure` (open chains along the fermion lines from the ``fbar``-like to the
``f``-like external legs, the order of the matrices fixed by the line; traces of closed fermion loops) and a number
of closed identity loops (a factor ``N_f`` each: closed fermion loops without flavour matrices). The value of the
graph is ``sum_pieces N_f^loops x (structure contracted with the external flavour vectors) x (value of the
flavour-blind graph)``, where the flavour-blind graph has the rests as vertex values and propagator numerators and
no flavour labels. A vertex with several flavour terms makes the graph a sum of pieces (one per choice); at one loop
every vertex of ``S_0`` and ``Delta_1`` has one. A graph without flavour slots is its own single piece, unchanged.
"""

from __future__ import annotations

import itertools
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from fractions import Fraction

from symbolica import AtomType, Expression, S

from . import tensors as tn
from .fields import FieldTable
from .flavour import FlavourAlgebra, Structure, flavour_role, split_flavour
from .functional import Leg
from .rules import PROPAGATOR_MOMENTUM, Propagator, VertexRule
from .spec import Model

__all__ = [
    "LOOP_MOMENTUM",
    "NO_FLAVOUR",
    "End",
    "ExternalEnd",
    "FlavourPiece",
    "GraphPropagator",
    "GraphRecord",
    "GraphVertex",
    "Momentum",
    "PropagatorEnd",
    "flavour_pieces",
    "subgraph_classes",
]

LOOP_MOMENTUM = 900
"""Momentum number of the loop momenta: loop ``l`` is ``p(LOOP_MOMENTUM + l, mu)``."""

Momentum = Mapping[int, Fraction]
"""A momentum as ``{momentum number: coefficient}`` (external legs ``leg.momentum``, loops ``LOOP_MOMENTUM + l``)."""


@dataclass(frozen=True)
class ExternalEnd:
    """A vertex leg joined to the external leg ``leg`` (index into :attr:`GraphRecord.legs`)."""

    leg: int


@dataclass(frozen=True)
class PropagatorEnd:
    """A vertex leg joined to end ``side`` (0: the ``X`` end, into which the momentum flows; 1: the ``Y`` end) of
    propagator ``propagator`` (index into :attr:`GraphRecord.propagators`)."""

    propagator: int
    side: int


End = ExternalEnd | PropagatorEnd


@dataclass(frozen=True)
class GraphVertex:
    """A vertex of a graph: vertex function ``value`` (Feynman rule ``i value``) on ``legs``, joined to ``ends``;
    ``laurent``: the Laurent coupling ``{(r, e): vertex function}`` of a vertex with one (module docstring)."""

    legs: tuple[Leg, ...]
    value: Expression
    ends: tuple[End, ...]
    outgoing: frozenset[int] = frozenset()
    dimension: Fraction = Fraction(4)
    order: int = 0
    origin: str = ""
    laurent: Mapping[tuple[int, int], Expression] | None = field(default=None, hash=False)

    def __post_init__(self) -> None:
        if len(self.legs) != len(self.ends):
            raise ValueError("one end per leg is required")
        object.__setattr__(self, "dimension", Fraction(self.dimension))
        if self.laurent is not None:
            object.__setattr__(self, "laurent", {(int(r), int(e)): v for (r, e), v in sorted(self.laurent.items())})

    @classmethod
    def from_rule(
        cls,
        rule: VertexRule,
        ends: Sequence[End],
        *,
        dimension: int | Fraction = 4,
        order: int = 0,
        origin: str = "",
        laurent: Mapping[tuple[int, int], Expression] | None = None,
    ) -> GraphVertex:
        """The vertex of a :class:`~hepkit_renorm.rules.VertexRule` (its legs, value and outgoing momenta), with the
        Laurent coupling ``laurent`` if it has one."""
        return cls(
            tuple(rule.legs),
            rule.value,
            tuple(ends),
            frozenset(rule.outgoing),
            Fraction(dimension),
            order,
            origin,
            laurent,
        )

    @property
    def fields(self) -> tuple[str, ...]:
        return tuple(leg.field for leg in self.legs)


@dataclass(frozen=True)
class GraphPropagator:
    """``D_{XY}(k) = numerator / prod (k^2 - mass2)^power`` (module docstring); ``labels`` are the labels of the two
    ends in ``numerator`` (``X`` end first) and ``k = p(PROPAGATOR_MOMENTUM, mu)``."""

    fields: tuple[str, str]
    labels: tuple[tuple[Expression, ...], tuple[Expression, ...]]
    numerator: Expression
    denominators: tuple[tuple[Expression, int], ...]

    @classmethod
    def from_rule(
        cls,
        propagator: Propagator,
        substitutions: Mapping[Expression, Expression] | None = None,
    ) -> GraphPropagator:
        """Split a :class:`~hepkit_renorm.rules.Propagator` into numerator and denominators.

        ``substitutions`` (symbol -> value) are applied first, e.g. ``{model.gauge_fixing.xi: 1}`` for the Feynman
        gauge, in which the ``k^mu k^nu`` terms cancel and a common ``k^2`` cancels between numerator and denominator.
        The denominator must be a polynomial in the full ``k^2`` (``spbar(0,0) + sphat(0,0)``); its roots are the
        masses.
        """
        value = propagator.value
        for sym, val in (substitutions or {}).items():
            value = value.replace(sym, val)
        numerator, denominators = split_denominators(value)
        return cls(propagator.fields, propagator.labels, numerator, denominators)


_K2 = S("hepkit_renorm_graphs::k2")


def split_denominators(value: Expression) -> tuple[Expression, tuple[tuple[Expression, int], ...]]:
    """``value = numerator / prod (k^2 - m^2)^n`` for an expression in the propagator momentum ``p(0, mu)``."""
    k = PROPAGATOR_MOMENTUM
    v = value.replace(tn.spbar(k, k), _K2 - tn.sphat(k, k)).replace(tn.sp(k, k), _K2).together()
    num, den_factors = Expression.num(1), []
    for f in list(v) if v.get_type() == AtomType.Mul else [v]:
        if f.get_type() == AtomType.Pow:
            base, ex = list(f)
            if ex.get_type() == AtomType.Num and ex.to_canonical_string().startswith("-"):
                den_factors.append((base, -int(ex.to_canonical_string())))
                continue
        num = num * f
    const = Expression.num(1)
    dens: list[tuple[Expression, int]] = []
    pieces: list[tuple[Expression, int]] = []
    for base, power in den_factors:
        if tn.contains_head(base, tn.sphat) or tn.contains_head(base, tn.spbar) or tn.contains_head(base, tn.p):
            raise NotImplementedError(f"denominator {base} is not a function of the full k^2")
        fac = base.factor()
        for f in list(fac) if fac.get_type() == AtomType.Mul else [fac]:
            if f.get_type() == AtomType.Pow and list(f)[1].get_type() == AtomType.Num:
                b, ex = list(f)
                pieces.append((b, power * int(ex.to_canonical_string())))
            else:
                pieces.append((f, power))
    for base, power in pieces:
        coeffs = {str(c[0]): c[1] for c in base.expand().coefficient_list(_K2)}
        if set(coeffs) == {"1"}:
            const = const * base**power
            continue
        if set(coeffs) - {"1", str(_K2)} or str(_K2) not in coeffs:
            raise NotImplementedError(f"denominator factor {base} is not linear in k^2")
        lead = coeffs[str(_K2)]
        mass2 = (-coeffs.get("1", Expression.num(0)) / lead).expand()
        const = const * lead**power
        dens.append((mass2, power))
    numerator = (num / const).replace(_K2, tn.sp(k, k)).expand()
    return numerator, tuple(dens)


@dataclass(frozen=True)
class GraphRecord:
    """One graph of ``Gamma_{legs}`` (module docstring).

    ``key`` is the canonical topology key of the graph (:func:`~hepkit_renorm.diagrams.topology_key`) when it comes
    from an enumeration (:func:`~hepkit_renorm.diagrams.record`; kept by :func:`flavour_pieces`), else ``None``. It
    names the graph and takes no part in its value, its equality or its digest.
    """

    legs: tuple[Leg, ...]
    vertices: tuple[GraphVertex, ...]
    propagators: tuple[GraphPropagator, ...]
    symmetry_factor: Fraction = Fraction(1)
    name: str = ""
    tags: tuple[str, ...] = field(default_factory=tuple)
    key: tuple | None = field(default=None, compare=False, repr=False)

    def __post_init__(self) -> None:
        object.__setattr__(self, "symmetry_factor", Fraction(self.symmetry_factor))
        seen: dict[End, tuple[int, int]] = {}
        for v, vert in enumerate(self.vertices):
            for j, end in enumerate(vert.ends):
                if end in seen:
                    raise ValueError(f"{end} is joined twice")
                if isinstance(end, ExternalEnd):
                    if not 0 <= end.leg < len(self.legs):
                        raise ValueError(f"external leg {end.leg} does not exist")
                    if self.legs[end.leg].field != vert.legs[j].field:
                        raise ValueError(
                            f"vertex {v} leg {j}: field {vert.legs[j].field} joined to external "
                            f"{self.legs[end.leg].field}"
                        )
                else:
                    if not 0 <= end.propagator < len(self.propagators) or end.side not in (0, 1):
                        raise ValueError(f"{end} does not exist")
                    want = self.propagators[end.propagator].fields[end.side]
                    if want != vert.legs[j].field:
                        raise ValueError(f"vertex {v} leg {j}: field {vert.legs[j].field} joined to a {want} end")
                seen[end] = (v, j)
        missing = [ExternalEnd(j) for j in range(len(self.legs)) if ExternalEnd(j) not in seen]
        missing += [
            PropagatorEnd(e, s) for e in range(len(self.propagators)) for s in (0, 1) if PropagatorEnd(e, s) not in seen
        ]
        if missing:
            raise ValueError(f"unjoined ends {missing}")
        object.__setattr__(self, "_attachment", seen)

    # ------------------------------------------------------------------ topology
    def attachment(self, end: End) -> tuple[int, int]:
        """``(vertex, leg position)`` joined to ``end``."""
        return self._attachment[end]  # type: ignore[attr-defined]

    @property
    def loops(self) -> int:
        """Number of loops ``E - V + 1`` (the graph must be connected)."""
        return len(self.propagators) - len(self.vertices) + 1

    def routing(self) -> tuple[dict[int, Fraction], ...]:
        """The momentum of every propagator (module docstring), as ``{momentum number: coefficient}``."""
        nv = len(self.vertices)
        adj: dict[int, list[tuple[int, int, int]]] = {v: [] for v in range(nv)}
        for e in range(len(self.propagators)):
            a, _ = self.attachment(PropagatorEnd(e, 0))
            b, _ = self.attachment(PropagatorEnd(e, 1))
            adj[a].append((e, b, 0))
            adj[b].append((e, a, 1))
        parent: dict[int, tuple[int, int] | None] = {0: None}
        order, stack = [], [0]
        while stack:
            v = stack.pop()
            order.append(v)
            for e, w, _ in adj[v]:
                if w not in parent:
                    parent[w] = (e, v)
                    stack.append(w)
        if len(parent) != nv:
            raise ValueError("the graph is not connected")
        tree = {pe[0] for pe in parent.values() if pe is not None}
        mom: dict[int, dict[int, Fraction]] = {}
        chords = [e for e in range(len(self.propagators)) if e not in tree]
        for l_, e in enumerate(chords):
            mom[e] = {LOOP_MOMENTUM + l_: Fraction(1)}
        # incoming momentum of a leg joined to propagator end (e, s): +k_e for s = 0, -k_e for s = 1
        for v in reversed(order):
            if parent[v] is None:
                continue
            e_up, _ = parent[v]
            total: dict[int, Fraction] = {}
            up_sign = 0
            for j, end in enumerate(self.vertices[v].ends):
                if isinstance(end, ExternalEnd):
                    num = self.legs[end.leg].momentum
                    total[num] = total.get(num, Fraction(0)) + 1
                elif end.propagator == e_up:
                    up_sign += 1 if end.side == 0 else -1
                else:
                    sgn = 1 if end.side == 0 else -1
                    for n, c in mom[end.propagator].items():
                        total[n] = total.get(n, Fraction(0)) + sgn * c
            if up_sign not in (1, -1):
                raise ValueError("a tadpole edge is a tree edge")
            mom[e_up] = {n: -c / up_sign for n, c in total.items() if c}
        return tuple(dict(sorted(mom[e].items())) for e in range(len(self.propagators)))

    def leg_momentum(
        self, vertex: int, position: int, routing: Sequence[Momentum] | None = None
    ) -> dict[int, Fraction]:
        """The incoming momentum of a vertex leg."""
        end = self.vertices[vertex].ends[position]
        if isinstance(end, ExternalEnd):
            return {self.legs[end.leg].momentum: Fraction(1)}
        k = (routing or self.routing())[end.propagator]
        sgn = 1 if end.side == 0 else -1
        return {n: sgn * c for n, c in k.items()}

    # ------------------------------------------------------------------ derived numbers
    def grassmann_sign(self, table: FieldTable) -> int:
        """The Wick sign of the graph (module docstring)."""
        seq: list[tuple] = []
        for vert in self.vertices:
            for leg, end in zip(vert.legs, vert.ends):
                if table.odd(leg.field):
                    seq.append(
                        ("theta", end.leg) if isinstance(end, ExternalEnd) else ("end", end.propagator, end.side)
                    )
        target: list[tuple] = []
        for e, prop in enumerate(self.propagators):
            odd = [table.odd(f) for f in prop.fields]
            if odd[0] != odd[1]:
                raise ValueError(f"propagator {e} joins an even and an odd field")
            if odd[0]:
                target += [("end", e, 0), ("end", e, 1)]
        target += [("theta", j) for j, leg in enumerate(self.legs) if table.odd(leg.field)]
        if sorted(seq) != sorted(target):
            raise ValueError("Grassmann-odd legs and odd ends do not match")
        pos = [seq.index(x) for x in target]
        inv = sum(1 for i in range(len(pos)) for j in range(i + 1, len(pos)) if pos[i] > pos[j])
        return -1 if inv % 2 else 1

    def superficial_degree(self, table: FieldTable) -> Fraction:
        """``omega(G)`` (module docstring)."""
        omega = Fraction(4 * self.loops)
        for vert in self.vertices:
            omega += vert.dimension - sum(table[f].dimension for f in vert.fields)
        for prop in self.propagators:
            omega += table[prop.fields[0]].dimension + table[prop.fields[1]].dimension - 4
        return omega

    def is_one_particle_irreducible(self) -> bool:
        """True if removing any single propagator leaves the graph connected."""
        for cut in range(len(self.propagators)):
            seen, stack = {0}, [0]
            while stack:
                v = stack.pop()
                for e in range(len(self.propagators)):
                    if e == cut:
                        continue
                    a, _ = self.attachment(PropagatorEnd(e, 0))
                    b, _ = self.attachment(PropagatorEnd(e, 1))
                    for x, y in ((a, b), (b, a)):
                        if x == v and y not in seen:
                            seen.add(y)
                            stack.append(y)
            if len(seen) != len(self.vertices):
                return False
        return True


# ---------------------------------------------------------------------------------------------- subgraphs
def _bridgeless(lines: Sequence[int], ends: Sequence[tuple[int, int]], verts: Sequence[int]) -> bool:
    """True if the lines connect ``verts`` and stay connected after removing any one of them."""
    for cut in [None, *lines]:
        edges = [ends[e] for e in lines if e != cut]
        seen, stack = {verts[0]}, [verts[0]]
        while stack:
            v = stack.pop()
            for a, b in edges:
                for x, y in ((a, b), (b, a)):
                    if x == v and y not in seen:
                        seen.add(y)
                        stack.append(y)
        if len(seen) != len(verts):
            return False
    return True


def _stored_leg(model: Model) -> dict[str, str]:
    """``{antighost: source of the gauge field of its factor}`` (:func:`subgraph_classes`)."""
    table = model.fields
    out = {}
    for name, info in table.items():
        if info.kind == "antighost":
            gauge = [g for g, gi in table.items() if gi.kind == "gauge" and gi.factor == info.factor]
            if len(gauge) != 1 or table[gauge[0]].source is None:
                raise ValueError(f"antighost {name!r}: no gauge field with a source in factor {info.factor!r}")
            out[name] = table[gauge[0]].source
    return out


def subgraph_classes(graph: GraphRecord, model: Model) -> frozenset[tuple[int, tuple[str, ...], int]]:
    """``{(ghost number, leg class, order)}`` of the proper one-particle-irreducible subgraphs of ``graph`` with
    loops and superficial degree ``omega >= 0`` (the actual vertex dimensions, the weighted degree of
    ``GENERAL_BOOKKEEPING`` 2.2): the classes of the elements of its forest, the input of check C10. By brute force
    over the proper subsets of lines (each with the vertices it touches); the leg class of a subgraph is the fields of
    its vertex legs that are external legs of the graph or ends of lines outside it, in canonical order; its order is
    its loop number plus the loop orders of its vertices.

    An antighost leg ``agh_r`` is reported as the source ``src_A~`` of the gauge field of its factor (the source
    ``src_A`` of the table): no class with an antighost leg is stored, the stored functionals depend on ``agh`` only
    through ``src_A~ = src_A + d agh`` (``GENERAL_BOOKKEEPING`` 2.2, C10 (c)), so the element is covered by that
    class. Ghost number and dimension agree (``agh`` with its derivative has those of ``src_A``).

    The weighted degree counts the momenta of the element's vertices also where they sit on its own external legs, so
    a class can be reported beyond the dimension bound of its ghost number (in Yang-Mills ``(X, X, gh_X, src_X)``,
    from the derivative on the antighost leg): such an element has a vanishing ``K_f`` (the momentum on its external
    leg is an explicit factor, and what multiplies it has a negative degree). A consumer that compares the classes
    with ``leg_classes`` drops the classes beyond :func:`~hepkit_renorm.classes.dimension_bound` first."""
    table = model.fields
    stored = _stored_leg(model)
    nprop = len(graph.propagators)
    ends = [(graph.attachment(PropagatorEnd(e, 0))[0], graph.attachment(PropagatorEnd(e, 1))[0]) for e in range(nprop)]
    out: set[tuple[int, tuple[str, ...], int]] = set()
    for size in range(1, nprop):
        for sub in itertools.combinations(range(nprop), size):
            verts = sorted({v for e in sub for v in ends[e]})
            loops = len(sub) - len(verts) + 1
            if loops < 1 or not _bridgeless(sub, ends, verts):
                continue
            inside = set(sub)
            legs: list[str] = []
            omega = Fraction(4 * loops)
            order = loops
            for v in verts:
                vert = graph.vertices[v]
                omega += vert.dimension - sum(table[f].dimension for f in vert.fields)
                order += vert.order
                for leg, end in zip(vert.legs, vert.ends):
                    if isinstance(end, ExternalEnd) or end.propagator not in inside:
                        legs.append(stored.get(leg.field, leg.field))
            for e in sub:
                prop = graph.propagators[e]
                omega += table[prop.fields[0]].dimension + table[prop.fields[1]].dimension - 4
            if omega >= 0:
                cls = tuple(sorted(legs, key=table.order))
                out.add((sum(table[f].ghost_number for f in cls), cls, order))
    return frozenset(out)


# ---------------------------------------------------------------------------------------------- flavour
_FLAVOUR_BASE = 70_000_000
"""Label numbers of the flavour labels of propagator ends (``+ 2 e + side``) and of the internal flavour labels of
vertex factors (``+ 10^7 + n``) in the flavour tensor of a graph (:func:`flavour_pieces`)."""


NO_FLAVOUR = Structure(())
"""The structure of a graph or piece without flavour labels (the factor 1)."""


@dataclass(frozen=True)
class FlavourPiece:
    """One term of a graph's value in flavour (module docstring): ``N_f^identity_loops x structure x graph``, with
    ``graph`` the flavour-blind record (no flavour labels; the legs of flavoured fields without their flavour
    label, the last slot) and ``structure`` on the external flavour labels (start labels: the ``fbar``-like legs in
    leg order, end labels: the ``f``-like legs, :func:`~hepkit_renorm.flavour.flavour_role`)."""

    structure: Structure
    identity_loops: int
    graph: GraphRecord


def _flavoured(table: FieldTable, name: str) -> bool:
    slots = table[name].slots
    return bool(slots) and slots[-1].space.kind == "flavour"


def _blind_leg(table: FieldTable, leg: Leg) -> Leg:
    return Leg(leg.field, leg.labels[:-1], leg.momentum) if _flavoured(table, leg.field) else leg


def _flavour_terms(value: Expression) -> list[tuple[Expression, Expression]]:
    """``(flavour factor, rest)`` terms of a value; a value whose only flavour factor is 1 is kept as it is."""
    terms = split_flavour(value.expand())
    if len(terms) == 1 and terms[0][0] == Expression.num(1):
        return [(terms[0][0], value)]
    return terms


def flavour_pieces(graph: GraphRecord, model: Model) -> list[FlavourPiece]:
    """The flavour pieces of a graph (module docstring), deterministic order; a graph without flavour slots is
    one piece ``(NO_FLAVOUR, 0, graph)``."""
    table = model.fields
    if not any(_flavoured(table, leg.field) for vert in graph.vertices for leg in vert.legs):
        return [FlavourPiece(NO_FLAVOUR, 0, graph)]
    if any(vert.laurent is not None for vert in graph.vertices):
        raise NotImplementedError(
            f"flavour pieces of a graph with a Laurent-coupled vertex ({graph.name or 'unnamed'}): the flavour split "
            "of each Laurent coefficient is not implemented (order >= 2 with flavour matrices)"
        )
    algebra = FlavourAlgebra(model)
    space = tn.FLAVOUR(model.generations)
    dummies = iter(range(_FLAVOUR_BASE + 10**7, _FLAVOUR_BASE + 2 * 10**7))

    def end_label(e: int, side: int) -> Expression:
        return space.label(_FLAVOUR_BASE + 2 * e + side)

    def renamed(factor: Expression, mapping: dict[str, Expression]) -> Expression:
        pairs = dict(mapping)
        for lab in tn.labels_in(factor):
            pairs.setdefault(lab.to_canonical_string(), space.label(next(dummies)))
        return tn.rename(factor, pairs)

    vertex_choices = []
    for vert in graph.vertices:
        mapping = {}
        for leg, end in zip(vert.legs, vert.ends):
            if _flavoured(table, leg.field):
                target = (
                    graph.legs[end.leg].labels[-1]
                    if isinstance(end, ExternalEnd)
                    else end_label(end.propagator, end.side)
                )
                mapping[leg.labels[-1].to_canonical_string()] = target
        legs = tuple(_blind_leg(table, leg) for leg in vert.legs)
        vertex_choices.append(
            [
                (
                    renamed(flav, mapping),
                    GraphVertex(legs, rest, vert.ends, vert.outgoing, vert.dimension, vert.order, vert.origin),
                )
                for flav, rest in _flavour_terms(vert.value)
            ]
        )
    propagator_choices = []
    for e, prop in enumerate(graph.propagators):
        mapping = {
            prop.labels[side][-1].to_canonical_string(): end_label(e, side)
            for side in (0, 1)
            if _flavoured(table, prop.fields[side])
        }
        labels = tuple(labs[:-1] if _flavoured(table, f) else labs for f, labs in zip(prop.fields, prop.labels))
        propagator_choices.append(
            [
                (renamed(flav, mapping), GraphPropagator(prop.fields, labels, rest, prop.denominators))
                for flav, rest in _flavour_terms(prop.numerator)
            ]
        )
    roles = [flavour_role(model, leg.field) for leg in graph.legs]
    starts = [leg.labels[-1] for leg, r in zip(graph.legs, roles) if r == "start"]
    ends = [leg.labels[-1] for leg, r in zip(graph.legs, roles) if r == "end"]
    blind_legs = tuple(_blind_leg(table, leg) for leg in graph.legs)
    out = []
    for vs in itertools.product(*vertex_choices):
        for ps in itertools.product(*propagator_choices):
            factor = Expression.num(1)
            for flav, _ in vs + ps:
                factor = factor * flav
            structure, loops = algebra.structure(factor, starts, ends)
            blind = GraphRecord(
                blind_legs,
                tuple(v for _, v in vs),
                tuple(p for _, p in ps),
                graph.symmetry_factor,
                graph.name,
                graph.tags,
                graph.key,
            )
            out.append(FlavourPiece(structure, loops, blind))
    return out
