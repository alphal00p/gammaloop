"""Local ultraviolet data of Feynman graphs: the loop back-end interface and the one-loop back-end.

The interface (:class:`LoopBackend`) takes a :class:`~hepkit_renorm.graphs.GraphRecord` and returns the local
ultraviolet data of the graph as exact values on fingerprint samples (:class:`Laurent`), so that the driver can
compare a sum of graphs with the vertex functions of local operators through :mod:`hepkit_renorm.fingerprint`
and decide every equality and every solve in :mod:`hepkit_renorm.linalg`. Nothing is returned in a symbolic
canonical form. Any back-end (this module's one-loop back-end, later an ``l``-loop back-end on Idenso and the Rust
extraction path) must return the same object.

What is returned (report 03_setup sec:integrals, eq:N0N1, eq:extraction; 02_method sec:m-K)
-------------------------------------------------------------------------------------------
For a graph ``G`` with ``L`` loops (value as in :mod:`hepkit_renorm.graphs`: Feynman rules ``i V``, propagators,
symmetry factor, Grassmann sign; amputated, legs ``Phi_1 .. Phi_n``)::

    T G  =  (i / (16 pi^2))^L  sum_{r >= 0, k >= 1}  c[r, k]  eta^r / eps^k  +  (finite, M_UV-dependent)

``d = 4 - 2 eps``; ``eta`` is the evanescent tag. ``c[r, k]`` is a polynomial in the external momenta and masses,
with the complete ``d``-dimensional tensor structure of the external legs (barred and hatted momenta, metrics and
gamma matrices of the legs are kept). :class:`Laurent` holds ``c[r, k]`` evaluated on samples: at the momenta and
polarisations of :class:`~hepkit_renorm.fingerprint.Samples` (in any explicit dimension ``D = 4, 6, 8, ...``,
contracted with the polarisations exactly like :meth:`~hepkit_renorm.fingerprint.Fingerprinter.evaluate` contracts
a vertex function), with the parameter values, prime and embedding of ``i`` of the
:class:`~hepkit_renorm.fingerprint.Fingerprinter`. At one loop ``N0 = c[0, 1]`` and ``N1 = c[1, 1]``
(eq:N0N1); the pole operators of sec:m-K act on the map (:meth:`Laurent.K`, :meth:`Laurent.Kf`, :meth:`Laurent.Ke`).
So ``-K T G`` is ``Z(G)``, the contribution of ``G`` to the Feynman rule ``i delta S`` of the counterterm
(eq:m-dS-per-graph): compare ``sum_G c[0, 1]`` with ``-16 pi^2 eps V_{delta S}``, i.e. the vertex function of a
local operator with the prefactor ``1/(16 pi^2 eps)`` written as unity.

The tag: rule alpha (sec:m-K, "the tag at any loop order"; DESIGN section 3)
----------------------------------------------------------------------------
The value of an integrand is its value in an explicit tensor algebra with two dimensions. Loop momenta, every full
metric (of a vertex, of a propagator, of the tensor reduction) and every contraction they close live in a space of
dimension ``D_B = d = 4 - 2 eps``; every Dirac matrix (in every Dirac word, with or without ``gamma5``, also in
words made only of full gammas), ``gamma5 = i g0 g1 g2 g3``, every barred or hatted object and every external
momentum and polarisation live in its subspace of dimension ``D_F = 4 + dh`` (the gammas have no components outside
it; ``gamma = gammabar + gammahat``, ``gamma5`` anticommutes with the barred and commutes with the hatted matrices).
The tag is defined by ``dh = -2 eta`` and enters nowhere else: the ``eps``-dependence of the reduction coefficients,
of the vacuum integrals and of closed cycles of full metrics (``g^mu_mu = d``) is never tagged. Equivalently, after
the reduction: a closed index line made only of full metrics gives ``d``; a line through a Dirac matrix gives
``4 + dh``; through hatted objects only, ``dh``; through a barred object, ``4``. A numerator ``k^2`` or ``k.k'`` of
the loop momentum is a full metric (never split into barred plus hatted), a hatted bosonic structure is written
hatted (``khat^2``, ``ghat``), and ``gamma - gammabar = gammahat`` is an identity of the algebra while ``kslash
kslash = k^2`` is not. Because the algebra is explicit, the tag of a subgraph is the same whether it is integrated
first or inside the complete graph (scout_tag Lemma 2), which the forest at order ``l`` needs; the full metric must
then be untagged (Lemma 3: a numerator ``k^2`` reduced as ``k^a k^b g_ab`` and cancelled against a denominator must
give the same power of ``eta``).

At one loop only the residue is needed, so ``d -> 4`` in every coefficient and ``D_B -> 4`` at the end, and
``c[r, k]`` is the coefficient of ``(-2 eta)^r`` of the value as a polynomial in ``dh``. ``N0`` (``eta`` set to
zero) and the physical projection ``P N1`` of the graphs with a ghost-number-one vertex, where every term carries a
hatted object, do not depend on how unsplit objects are treated; the unprojected ``N1`` does: under rule alpha a
graph of the Standard Model without a hatted vertex has ``N1 = 0`` (its fermion vertices carry projectors or barred
matrices), while a vector-like line of full gammas has ``N1 != 0``. The test hook ``identify_dimensions=True``
(:class:`OneLoopBackend`) sets ``D_B = D_F``: every internal summation is tagged, the rule of stage A, which is not
consistent between graphs and subgraphs; it exists only as a negative control and to recompute the values that rule
alpha changed (``tests/data/tag_alpha_changes.json``).

Rule alpha and the canonical form
---------------------------------
The vertex rules and propagators of the package are in the canonical form of :class:`~hepkit_renorm.tensors.
Simplifier`, whose last step splits every remaining full metric between free labels and every full scalar product
into barred plus hatted parts (``g = gbar + ghat``, ``sp = spbar + sphat``). That is an identity when ``d = 4 + dh``
but not under rule alpha, where a full metric also has the components outside the Dirac space. How a rule is read
therefore depends on what it is:

* The classical action ``S_0`` and its breaking ``Delta_1`` (order 0, and the propagators) are written with full
  metrics and scalar products; their only explicit barred and hatted objects are the gammas and momenta of fermion
  bilinears. The back-end restores the full objects before it builds the integrand (:func:`unsplit`: a pair ``c T
  gbar + c T ghat`` with the same coefficient and cofactor is the split of ``c T g``). ``tests/test_tag_alpha.py``
  checks this against the readable form of every rule of the one-family Standard Model
  (:class:`~hepkit_renorm.tensors.Simplifier` with ``expand_projectors=False``, where full metrics stay full), and
  the Rust extraction, which reads the written model in that form, agrees with this back-end on every ``(r, k)`` of
  the classes compared there.
* A counterterm vertex (order ``>= 1``) is a stored object, written in the coordinates of the all-order basis
  (barred representatives, hatted objects written hatted, never "full minus barred": ``MODEL_REPRESENTATION.md`` 1.4)
  and inserted literally in them (a barred line traces ``4``, a hatted one ``dh``; ``GENERAL_BOOKKEEPING.md`` 2.5).
  It is served when it is literal (:func:`literal`): no barred object in it has its hatted partner with the same
  cofactor and coefficient, so that its canonical form is the rule as written (the toy's ``hatDelta = khat^2/6`` and
  ``bd_DeltaS1 = -kbar^2/6``; every ``DeltaS1`` rule of the one-family Standard Model). A counterterm vertex with such
  a pair is refused (:meth:`OneLoopBackend.supports` is false, :meth:`~OneLoopBackend.prepare` raises): the pair is
  either the split of a full metric (``deltaS1``, ``bd_deltaS1`` with the full metrics of the continued invariants)
  or an explicit barred plus hatted pair, and the canonical form does not say which. A rule given in the readable
  form is read exactly (its full objects stay full) and refused only if it has such an explicit pair. The one form
  the reading cannot see is the one the convention excludes: a full object minus its barred (hatted) part is read as
  its hatted (barred) part.

Exact evaluation
----------------
External data live in ``D_ext`` explicit dimensions (the samples). The graph is evaluated with a Dirac space of
dimension ``D_F = D_ext + m_F`` inside a metric space of dimension ``D_B = D_F + m_x`` (integers ``m_F, m_x >= 0``;
:class:`~hepkit_renorm.fingerprint.Representation` with ``dirac_dimension``): external vectors padded with zeros,
external spinors embedded as ``u (x) e_0``, so that ``ubar M u`` is unchanged by the extra directions. The components
``D_F .. D_B - 1`` are reached only by full metrics (every other head has no components there), so they count
exactly the closed lines of full metrics. Odd ``D_F`` use the gammas of ``D_F - 1`` dimensions plus their product
as the last one (:class:`_OddRepresentation`): an extra direction is reached only through internal summations, hence
an even number of times in every word, on which this representation is faithful; the spinor dimension then grows
only every second step. The value is a polynomial ``P(dh, x)`` in ``dh = D_F - 4`` and ``x = D_B - D_F`` of total
degree at most ``B``, one factor per internal index line that can run over the extra directions; per combination of
parts ``B`` = half the number of loop-momentum slots that can lie on such a line (not on an external momentum,
``gbar``, ``gammabar`` or ``eps``), plus the internal propagators with two Lorentz ends, plus the closed lines inside
single vertices. Its degree in ``x`` alone is at most ``B_x``, the same count for the lines made of full metrics
only (a line that touches any other head has no component outside the Dirac space; a vector propagator counts only
when its labels can lie on such a line at both ends). Its values on the grid
``m_F + m_x <= B``, ``m_x <= B_x`` (a lower set of points, unisolvent for the monomials ``dh^i x^j`` with the same
bounds; at most ``(B + 1)(B + 2)/2`` points) determine it exactly (:func:`~hepkit_renorm.linalg.solve`); each
combination is evaluated only on the points its own bounds need, and the points of large ``m_x`` have the smallest
spinor dimension. A combination in which no line can pass a Dirac matrix or a hatted head (a purely bosonic loop)
depends on the two dimensions only through ``D_B``: its value is a polynomial ``R(u)``, ``u = dh + x``, of degree
``<= B_x``, read on ``m_F = 0``, ``m_x <= B_x``, and its pole is ``R(0)`` (untagged). The pole is ``P(dh, -dh)`` (``D_B = 4``). With ``identify_dimensions`` only ``m_x = 0`` is
evaluated and ``P(dh, 0)`` is read. Everything is over ``GF(p)``.

The one-loop back-end (:class:`OneLoopBackend`)
------------------------------------------------
1. Integrand. The vertex functions and propagator numerators are relabelled (vertex legs take the labels of the
   external legs or of the propagator ends they are joined to, dummies become graph-unique), the momenta of the
   routing (:meth:`GraphRecord.routing`) are substituted, and ``d -> 4`` in coefficients (only the pole is needed).
2. ``T^(omega)`` (eq:uv-expansion) with the expansion point ``k^2``: every denominator is expanded,
   ``1/((k+q)^2 - m^2)^n = sum_j binom(-n, j) (2 k.q + q^2 - m^2)^j / (k^2)^(n+j)``, and every term of degree
   ``<= omega(G)`` in the small quantities (external momenta and masses, counted by mass dimension;
   :meth:`GraphRecord.superficial_degree`) is kept (DESIGN S17). A term contributes to the pole iff its vacuum
   integral is logarithmic, ``int (k^2)^n / (k^2)^b`` with ``2n = 2b - 4``: power divergences are proportional to
   the auxiliary mass ``M_UV`` and cancel in the pole (sec:integrals), and terms of higher degree converge. Each
   factor is split into parts of fixed degree in ``k``, and the parts are combined. The small degree of a vertex or
   propagator part is the mass dimension of its factor (``GraphVertex.dimension``, the actual dimension of the rule)
   minus its degree in ``k``, the numbers :meth:`GraphRecord.superficial_degree` adds up, and that of a denominator
   part its exact degree; so every combination of ``r`` slots over ``(k^2)^b`` has the small degree ``omega(G) - 4 +
   2b - r``, whatever the vertex dimensions are. A combination is therefore logarithmic iff its small degree is
   ``omega(G)``, which is the selection of stage A: here S17 holds by construction (a vertex dimension above the
   actual one, a dimension bound, raises ``omega(G)`` and the small degrees alike). Keeping every degree ``<=
   omega(G)`` matters only for parts whose small degree is below the share their factor declares; their logarithmic
   combinations are kept (``tests/test_loops.py``).
3. Tensor reduction (eq:tensor-red): ``k^{mu_1} .. k^{mu_2n} -> (k^2)^n / (d (d+2) .. (d+2n-2)) sum_pairings g g ..``;
   each pairing of the loop-momentum slots is a full metric contraction of the network.
4. Vacuum integral (eq:logpole): ``int (k^2)^n / (k^2)^(n+2) -> i/(16 pi^2) / eps``; the pole coefficient is the
   numerator coefficient at ``d = 4`` (``1 / (4 . 6 ... (2n + 2))`` from the reduction).
5. Numerics. Every part is evaluated once per dimension as a dense tensor in its Lorentz and spinor labels (on the
   samples when it depends on external momenta), times a separate tensor in its group and flavour labels, with the
   head arrays of :class:`~hepkit_renorm.fingerprint.Fingerprinter`; the network of a combination of parts and a
   pairing is contracted exactly; closed spinor cycles are normalised to ``tr 1 = 4`` as in the fingerprints.

Flavour
-------
Flavour stays out of the back-ends: the class results (:mod:`hepkit_renorm.class_results`) evaluate the flavour-blind
pieces of a graph (:func:`~hepkit_renorm.graphs.flavour_pieces`) on flavour-blind samples
(:func:`~hepkit_renorm.flavour.flavour_blind`) and contract the flavour structures themselves. A graph that still
carries flavour labels is evaluated only if its flavour matrices are fixed by the fingerprinter's ``values``: then
they are constant tensors in the flavour labels like the group tensors, and every flavour component is summed
explicitly (the brute-force reference of the flavour pieces); per-sample matrices raise ``ValueError``.

Higher loops
------------
:class:`Laurent` keeps every ``(eta^r, eps^-k)`` coefficient and the loop order; :meth:`GraphRecord.loops`, the
vertex ``order`` and the forest of divergent subgraphs (:func:`divergent_subgraphs`) are part of the input, and an
``l``-loop back-end implements the same :class:`LoopBackend` methods. The one-loop back-end serves one-loop graphs
at any order ``l`` of the request when every vertex is pole-free (``GraphVertex.laurent`` absent or ``None``: only
``(0, 0)`` couplings; DESIGN S14) and every counterterm vertex is literal (section "Rule alpha and the canonical
form"), with the same value as at order 1 (units ``i/(16 pi^2)``, the vertices in units with their loop factors
stripped), and refuses graphs with ``L != 1``. Its cache identity is ``"OneLoopBackend:alpha"``
(``"OneLoopBackend:P"`` with the test hook; a subclass is named by its own class).
"""

from __future__ import annotations

import itertools
import math
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, replace
from fractions import Fraction
from functools import cached_property

import numpy as np
from symbolica import AtomType, Expression, Replacement, S

from . import linalg as la
from . import tensors as tn
from .backend import (
    ONE_LOOP,
    BookkeepingError,
    Capabilities,
    LoopBackend,
    LoopRequest,
    PreparedGraph,
    evaluate_jobs,
    local_uv,
)
from .fields import FieldTable
from .fingerprint import Fingerprinter, Representation, Samples, closed_spinor_cycles, contract_pair
from .graphs import LOOP_MOMENTUM, ExternalEnd, GraphRecord, PropagatorEnd
from .laurent import Laurent
from .rules import PROPAGATOR_MOMENTUM
from .spec import Model

__all__ = [
    "ONE_LOOP",
    "BookkeepingError",
    "Capabilities",
    "Laurent",
    "LoopBackend",
    "LoopRequest",
    "OneLoopBackend",
    "PreparedGraph",
    "divergent_subgraphs",
    "embed_samples",
    "evaluate_graphs",
    "evaluate_jobs",
    "literal",
    "local_uv",
    "unsplit",
]

_LETTERS = list("abcdefghijklmnopqrstuvwxyABCDEFGHIJKLMNOPQRSTUVWXYZ")
_BATCH = "#batch"


def divergent_subgraphs(graph: GraphRecord, table: FieldTable) -> list[frozenset[int]]:
    """Proper 1PI subgraphs with loops and ``omega >= 0`` (the elements of the forests of eq:m-Rbar), as sets of
    propagator indices; each subgraph is the set of propagators together with the vertices they touch."""
    nprop = len(graph.propagators)
    out = []
    ends = [(graph.attachment(PropagatorEnd(e, 0))[0], graph.attachment(PropagatorEnd(e, 1))[0]) for e in range(nprop)]
    for size in range(1, nprop):
        for sub in itertools.combinations(range(nprop), size):
            verts = sorted({v for e in sub for v in ends[e]})
            loops = len(sub) - len(verts) + 1
            if loops < 1 or not _connected_1pi(sub, ends, verts):
                continue
            omega = Fraction(4 * loops)
            for v in verts:
                vert = graph.vertices[v]
                omega += vert.dimension - sum(table[f].dimension for f in vert.fields)
            for e in sub:
                prop = graph.propagators[e]
                omega += table[prop.fields[0]].dimension + table[prop.fields[1]].dimension - 4
            if omega >= 0:
                out.append(frozenset(sub))
    return out


def _connected_1pi(sub: Sequence[int], ends: Sequence[tuple[int, int]], verts: Sequence[int]) -> bool:
    for cut in [None, *sub]:
        edges = [ends[e] for e in sub if e != cut]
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


# ---------------------------------------------------------------------------------------------- samples
def embed_samples(samples: Samples, source: Fingerprinter, target: Fingerprinter) -> Samples:
    """The samples of ``source`` (dimension ``D``) in the larger dimension of ``target``: momenta and Lorentz
    polarisations padded with zeros, spinor polarisations ``u -> u (x) e_0`` (module docstring); the flavour data
    of the samples are kept (the flavour slot is not touched)."""
    d_src, d_tgt = source.dimension, target.dimension
    if d_tgt == d_src:
        return samples
    if d_tgt < d_src:
        raise ValueError("can only embed into a larger dimension")
    ratio = target.rep.spinor_dim // source.rep.spinor_dim
    moms = {k: np.pad(v, ((0, 0), (0, d_tgt - d_src))) for k, v in samples.momenta.items()}
    pols = []
    for leg, pol in zip(samples.legs, samples.polarisations):
        out = pol
        for axis, slot in enumerate(source.model.fields[leg.field].slots, start=1):
            if slot.space.kind == "lorentz":
                width = [(0, 0)] * out.ndim
                width[axis] = (0, d_tgt - d_src)
                out = np.pad(out, width)
            elif slot.space.kind == "spinor":
                shape = list(out.shape)
                new = np.zeros(shape[:axis] + [shape[axis] * ratio] + shape[axis + 1 :], dtype=np.int64)
                index = [slice(None)] * out.ndim
                index[axis] = slice(0, shape[axis] * ratio, ratio)
                new[tuple(index)] = out
                out = new
        pols.append(out)
    return replace(samples, momenta=moms, polarisations=tuple(pols))


# ---------------------------------------------------------------------------------------------- dense evaluation
def _key(label: Expression) -> str:
    return label.to_canonical_string()


def _factors(term: Expression) -> list[Expression]:
    """The factors of a product term, powers of functions repeated."""
    out = []
    for fa in list(term) if term.get_type() == AtomType.Mul else [term]:
        if fa.get_type() == AtomType.Pow:
            base, ex = list(fa)
            if ex.get_type() == AtomType.Num and base.get_type() == AtomType.Fn:
                out.extend([base] * int(ex.to_canonical_string()))
                continue
        out.append(fa)
    return out


def _terms(expr: Expression) -> list[Expression]:
    e = expr.expand()
    if e.get_type() == AtomType.Add:
        return list(e)
    if e.get_type() == AtomType.Num and e.to_canonical_string() == "0":
        return []
    return [e]


def _contract(
    operands: Sequence[tuple[np.ndarray, Sequence[str]]], output: Sequence[str], p: int, paths: dict | None = None
) -> np.ndarray:
    """Exact contraction of a labelled network over ``GF(p)`` (greedy pairwise order, cached per structure in
    ``paths``; every pairwise step is the limb-split product of :mod:`hepkit_renorm.fingerprint`)."""
    ops = [(a, list(labs)) for a, labs in operands]
    out = list(output)
    signature = (tuple(tuple(labs) for _, labs in ops), tuple(out))
    path = paths.get(signature) if paths is not None else None
    if path is None:
        sizes = {lab: n for a, labs in ops for lab, n in zip(labs, a.shape)}
        path = []
        cur = [list(labs) for _, labs in ops]
        while len(cur) > 1:
            best = None
            for i in range(len(cur)):
                for j in range(i + 1, len(cur)):
                    rest = {lab for k, labs in enumerate(cur) if k not in (i, j) for lab in labs} | set(out)
                    union = list(dict.fromkeys(cur[i] + cur[j]))
                    keep = [lab for lab in union if lab in rest]
                    size = math.prod(sizes[lab] for lab in keep)
                    cost = math.prod(sizes[lab] for lab in union)
                    score = (
                        not (set(cur[i]) & set(cur[j])),
                        cost - math.prod(sizes[lab] for lab in cur[i]) - math.prod(sizes[lab] for lab in cur[j]) + size,
                        size,
                    )
                    if best is None or score < best[0]:
                        best = (score, i, j, keep)
            _, i, j, keep = best
            path.append((i, j, tuple(keep)))
            cur = [labs for k, labs in enumerate(cur) if k not in (i, j)] + [keep]
        if paths is not None:
            paths[signature] = path
    for i, j, keep in path:
        (a, la_), (b, lb) = ops[i], ops[j]
        ops = [op for k, op in enumerate(ops) if k not in (i, j)] + [(_pairwise(a, la_, b, lb, keep, p), list(keep))]
    a, labs = ops[0]
    letters = {lab: _LETTERS[n] for n, lab in enumerate(dict.fromkeys(labs + out))}
    return np.einsum("".join(letters[x] for x in labs) + "->" + "".join(letters[x] for x in out), a) % p


def _pairwise(
    a: np.ndarray, la_: Sequence[str], b: np.ndarray, lb: Sequence[str], keep: Sequence[str], p: int
) -> np.ndarray:
    """One exact pairwise contraction; summations longer than the int64 bound of :mod:`fingerprint` are split into
    slices of a summed label."""
    summed = [lab for lab in dict.fromkeys(list(la_) + list(lb)) if lab not in keep]
    sizes = {lab: n for labs, x in ((la_, a), (lb, b)) for lab, n in zip(labs, x.shape)}
    if math.prod(sizes[lab] for lab in summed) >= 1 << 16:
        lab = max(summed, key=lambda x: sizes[x])
        total = None
        for idx in range(sizes[lab]):
            sa = a[tuple(idx if x == lab else slice(None) for x in la_)] if lab in la_ else a
            sb = b[tuple(idx if x == lab else slice(None) for x in lb)] if lab in lb else b
            na = [x for x in la_ if x != lab] if lab in la_ else list(la_)
            nb = [x for x in lb if x != lab] if lab in lb else list(lb)
            part = _pairwise(sa, na, sb, nb, keep, p)
            total = part if total is None else (total + part) % p
        return total
    letters = {lab: _LETTERS[n] for n, lab in enumerate(dict.fromkeys(list(la_) + list(lb)))}
    c, _ = contract_pair(
        a, "".join(letters[x] for x in la_), b, "".join(letters[x] for x in lb), {letters[x] for x in keep}, p
    )
    return c


class _Dense:
    """Dense tensors of expressions over their open labels, with the head arrays of a
    :class:`~hepkit_renorm.fingerprint.Fingerprinter` (one dimension, one set of samples)."""

    def __init__(self, fp: Fingerprinter, samples: Samples) -> None:
        self.fp, self.samples = fp, samples
        self.p = fp.field.p
        self.paths: dict = {}

    def dim(self, label: Expression) -> int:
        kind, _, fac = tn.label_space(label).partition(":")
        return self.fp.space_dim(kind, fac or None)

    def tensor(self, expr: Expression, open_labels: Sequence[Expression]) -> tuple[np.ndarray, bool]:
        """``(array, batched)``: the tensor of ``expr`` over ``open_labels`` (contravariant components; labels that
        occur twice are contracted with the metric), with a leading sample axis if ``batched``."""
        keys = [_key(lab) for lab in open_labels]
        dims = tuple(self.dim(lab) for lab in open_labels)
        values: list[tuple[np.ndarray, bool]] = []
        for term in _terms(expr):
            coeff, ops, b = self._term(term, keys)
            if coeff == 0:
                continue
            if not ops:
                values.append((np.full(dims, coeff, dtype=np.int64), False))
                continue
            val = _contract(ops, ([_BATCH] if b else []) + keys, self.p, self.paths)
            values.append((val * coeff % self.p, b))
        batched = any(b for _, b in values)
        shape = ((self.samples.n,) if batched else ()) + dims
        total = np.zeros(shape, dtype=np.int64)
        for val, _ in values:
            total = (total + val) % self.p
        return total, batched

    def _term(self, term: Expression, open_keys: Sequence[str]) -> tuple[int, list, bool]:
        fp, p = self.fp, self.p
        coeff = 1
        raw: list[tuple[str, list[str], object]] = []
        label_space: dict[str, str] = {}

        def labels_of(args: Sequence[Expression]) -> list[str]:
            out = []
            for a in args:
                k = _key(a)
                label_space[k] = tn.label_space(a)
                out.append(k)
            return out

        for fa in list(term) if term.get_type() == AtomType.Mul else [term]:
            reps, base = 1, fa
            if fa.get_type() == AtomType.Pow:
                base, ex = list(fa)
                reps = int(ex.to_canonical_string())
            t = base.get_type()
            if t == AtomType.Num:
                coeff = coeff * pow(fp.rep.number(base), reps, p) % p
            elif t == AtomType.Var or (
                t == AtomType.Fn
                and base.get_name() == "symbolica::conj"
                and next(iter(base)).get_type() == AtomType.Var
            ):
                coeff = coeff * pow(fp.scalar(base), reps, p) % p
            elif t == AtomType.Fn:
                for _ in range(reps):
                    raw.append(fp.head(base, labels_of))
            else:
                raise ValueError(f"cannot evaluate {fa}")
        counts: dict[str, int] = {}
        for _, keys, _ in raw:
            for k in keys:
                counts[k] = counts.get(k, 0) + 1
        opened = set(open_keys)
        for k in open_keys:
            if counts.get(k, 0) != 1:
                raise ValueError(f"open label {k} occurs {counts.get(k, 0)} times in {term}")
        bad = [k for k, c in counts.items() if k not in opened and c != 2]
        if bad:
            raise ValueError(f"labels {bad} are neither open nor contracted in {term}")
        ops: list[tuple[np.ndarray, list[str]]] = []
        batched = False
        for kind, keys, data in raw:
            if kind == "const":
                ops.append((data, keys))
            elif kind == "mom":
                ops.append((self.samples.momenta[data], [_BATCH] + keys))
                batched = True
            elif kind == "par":
                raise ValueError(
                    f"the flavour matrix {data} is per-sample data: evaluate the flavour-blind pieces "
                    "of the graph (graphs.flavour_pieces) or fix the matrix in the fingerprinter's values"
                )
            else:
                name, k, l_ = data
                mask = {"sp": 1, "spbar": fp.rep.bar, "sphat": fp.rep.hat}[name]
                w = fp.rep.metric * mask % p
                ops.append(
                    (
                        _contract(
                            [
                                (self.samples.momenta[k], [_BATCH, "m"]),
                                (self.samples.momenta[l_], [_BATCH, "m"]),
                                (w, ["m"]),
                            ],
                            [_BATCH],
                            p,
                        ),
                        [_BATCH],
                    )
                )
                batched = True
        for k, sp in label_space.items():
            if sp == "lorentz" and k not in opened:
                ops.append((fp.rep.metric, [k]))
        closed = closed_spinor_cycles(raw, label_space, opened)
        coeff = coeff * pow(fp.rep.trace_norm, closed, p) % p
        return coeff, ops, batched


# ---------------------------------------------------------------------------------------------- one-loop integrand
_LABEL_BASE = 50_000_000
_SLOT_BASE = 60_000_000
_x_ = S("x_")


class _OddRepresentation(Representation):
    """Explicit tensors with an odd Dirac dimension ``D_F = 2K + 1`` (inside a metric space of dimension ``D >= D_F``,
    default ``D_F``): the gammas of ``D_F - 1`` dimensions and ``Gamma^(D_F-1) = c Gamma^0 ... Gamma^(D_F-2)`` with
    ``c`` fixed by ``(Gamma^(D_F-1))^2 = -1``; spinor dimension that of ``D_F - 1``.

    Odd dimensions are exact for the graphs: an extra direction is reached only through internal summations, so it
    occurs an even number of times in every word, and on such words the representation is faithful (the relation
    ``Gamma^0 ... Gamma^(D_F-1) ~ 1`` of odd dimensions never applies)."""

    def __post_init__(self) -> None:
        if self.dirac < 5 or self.dirac % 2 == 0:
            raise ValueError("odd dimension >= 5 expected")
        if self.dimension < self.dirac:
            raise ValueError("the metric space must contain the Dirac space")

    @property
    def hat_pairs(self) -> int:
        return (self.dirac - 5) // 2

    @cached_property
    def gamma(self) -> np.ndarray:
        p = self.p
        even = Representation(self.field, self.dirac - 1, self.i_sign).gamma.astype(object)
        prod = np.eye(even.shape[1], dtype=object)
        for gm in even:
            prod = prod.dot(gm) % p
        square = int(prod.dot(prod)[0, 0] % p)
        c = 1 if square == p - 1 else self.i
        last = prod * c % p
        return self.pad_gammas(np.concatenate([even, last[None]]).astype(np.int64))


_FINGERPRINTERS: dict[tuple, tuple[Fingerprinter, Fingerprinter]] = {}


def _with_dimensions(fp: Fingerprinter, metric: int, dirac: int) -> Fingerprinter:
    """``fp`` with a Dirac space of dimension ``dirac`` inside a metric space of dimension ``metric`` (module
    docstring; odd Dirac dimensions through :class:`_OddRepresentation`), with the same prime, seed, parameter
    values and embedding of ``i``; cached. Its ``dimension`` is ``metric``."""
    key = (id(fp), metric, dirac)
    hit = _FINGERPRINTERS.get(key)
    if hit is None or hit[0] is not fp:
        if dirac % 2 == 0 and metric == dirac:
            new = fp.replace(dimension=dirac)
        else:
            new = fp.replace(dimension=dirac - dirac % 2)
            kind = Representation if dirac % 2 == 0 else _OddRepresentation
            new.rep = kind(fp.field, metric, fp.rep.i_sign, dirac)
        hit = (fp, new)
        _FINGERPRINTERS[key] = hit
    return hit[1]


def _with_dimension(fp: Fingerprinter, dimension: int) -> Fingerprinter:
    """``fp`` in another explicit dimension, the Dirac space filling the metric space (:func:`_with_dimensions`)."""
    return _with_dimensions(fp, dimension, dimension)


_SPLIT_PAIRS = {tn.gbar.get_name(): (tn.gbar, tn.ghat, tn.g), tn.spbar.get_name(): (tn.spbar, tn.sphat, tn.sp)}
_UNSPLIT: dict[str, tuple[Expression, bool]] = {}


def unsplit(expr: Expression) -> Expression:
    """The full metrics and scalar products of a rule in the package's canonical form (module docstring, "Rule
    alpha and the canonical form"): every pair of terms ``c T gbar(a, b) + c T ghat(a, b)`` with the same
    coefficient ``c`` and cofactor ``T`` (dummies compared after canonical relabelling) becomes ``c T g(a, b)``, and
    ``c T spbar(k, l) + c T sphat(k, l)`` becomes ``c T sp(k, l)``, repeatedly (several metrics in one term). An
    object that occurs ``n`` times in a term (``sp(k, l)^2``, ...) is restored from its whole group, the terms ``T
    B^j H^(n - j)`` with the same cofactor ``T`` (``B``, ``H`` its barred and hatted parts): the group must be the
    split ``C T F^m B^b H^h`` of one product with ``m`` full factors (``c_(b + i) = C binom(m, i)``, checked term by
    term), which it becomes. A barred or hatted object without its partner is kept; a group that is not such a split
    (for one occurrence: a partner with another coefficient) is refused (``NotImplementedError``): the canonical form
    does not say which part of such a sum is full."""
    return _unsplit(expr)[0]


def _unsplit(expr: Expression) -> tuple[Expression, bool]:
    """:func:`unsplit` and whether it restored any full object (``False``: the rule is returned as it is, up to the
    canonical names of its dummies)."""
    key = expr.to_canonical_string()
    hit = _UNSPLIT.get(key)
    if hit is not None:
        return hit
    terms: dict[str, tuple[Expression, list[Expression]]] = {}
    merged = False

    def add(num: Expression, factors: list[Expression]) -> None:
        rest = Expression.num(1)
        for fa in factors:
            rest = rest * fa
        rest = tn.canonical_relabel(rest)
        k = rest.to_canonical_string()
        if k in terms:
            num = (num + terms[k][0]).expand()
        if num == Expression.num(0):
            terms.pop(k, None)
        else:
            terms[k] = (num, [fa for fa in _factors(rest) if fa.get_type() != AtomType.Num])

    for term in _terms(expr):
        num, rest = Expression.num(1), []
        for fa in _factors(term):
            if fa.get_type() == AtomType.Num:
                num = num * fa
            else:
                rest.append(fa)
        add(num, rest)
    changed = True
    while changed:
        changed = False
        for k in list(terms):
            if k not in terms:
                continue
            _, factors = terms[k]
            for fa in factors:
                pair = _SPLIT_PAIRS.get(fa.get_name()) if fa.get_type() == AtomType.Fn else None
                if pair is None:
                    continue
                bar, hat, full = pair
                args = list(fa)
                parts = {bar(*args).to_canonical_string(), hat(*args).to_canonical_string()}
                rest = [x for x in factors if x.to_canonical_string() not in parts]
                n = len(factors) - len(rest)
                # the group T B^j H^(n - j), j = 0 .. n, of the cofactor T of this object
                group = []
                for j in range(n + 1):
                    gk = tn.canonical_relabel(_product(rest + [bar(*args)] * j + [hat(*args)] * (n - j)))
                    gk = gk.to_canonical_string()
                    group.append((gk, terms[gk][0] if gk in terms else Expression.num(0)))
                present = [j for j, (_, c) in enumerate(group) if c != Expression.num(0)]
                low, top = present[0], present[-1]
                if low == top:
                    continue  # a lone barred (or barred and hatted) product: kept
                m, coeff = top - low, group[low][1]
                if any(
                    (group[low + i][1] - coeff * math.comb(m, i)).expand() != Expression.num(0) for i in range(m + 1)
                ):
                    raise NotImplementedError(
                        f"the barred and hatted parts of {fa} * ... have different coefficients in {expr}: "
                        "the canonical form does not say which part is full"
                    )
                for gk, _ in group[low : top + 1]:
                    del terms[gk]
                add(coeff, rest + [full(*args)] * m + [bar(*args)] * low + [hat(*args)] * (n - top))
                changed = merged = True
                break
    out = Expression.num(0)
    for num, factors in terms.values():
        out = out + num * _product(factors)
    _UNSPLIT[key] = (out, merged)
    return out, merged


def literal(expr: Expression) -> bool:
    """True if a counterterm vertex function can be read literally under rule alpha (module docstring, "Rule alpha
    and the canonical form"): :func:`unsplit` restores no full metric or scalar product in it (no barred object has
    its hatted partner with the same cofactor and coefficient) and does not refuse it, so that the form the back-end
    reads is the rule as written, whether it was given in the canonical or in the readable form."""
    try:
        return not _unsplit(expr)[1]
    except NotImplementedError:
        return False


def _product(factors: Sequence[Expression]) -> Expression:
    out = Expression.num(1)
    for fa in factors:
        out = out * fa
    return out


def _relabel(label: Expression, n: int) -> Expression:
    args = list(label)
    return S(label.get_name())(*args[:-1], n)


def _num(c: Fraction | int) -> Expression:
    c = Fraction(c)
    return Expression.num(c.numerator) / c.denominator


def _combination(mom: Mapping[int, Fraction], head, *rest) -> Expression:
    out = Expression.num(0)
    for n, c in mom.items():
        out = out + _num(c) * head(n, *rest)
    return out


def _substitute_momenta(expr: Expression, mapping: Mapping[int, Mapping[int, Fraction]]) -> Expression:
    """Simultaneous substitution ``p(m) -> sum c_n p(n)`` (and bilinearly in ``sp``, ``spbar``, ``sphat``)."""
    reps = [(tn.p(m, _x_), _combination(mom, tn.p, _x_)) for m, mom in mapping.items()]
    nums = list(mapping)
    for i, a in enumerate(nums):
        for b in nums[i:]:
            for head in (tn.sp, tn.spbar, tn.sphat):
                val = Expression.num(0)
                for n1, c1 in mapping[a].items():
                    for n2, c2 in mapping[b].items():
                        val = val + _num(c1 * c2) * head(n1, n2)
                reps.append((head(a, b), val))
    return expr.replace_multiple([Replacement(a, b) for a, b in reps]).expand()


def _is_ld(fa: Expression) -> bool:
    """A factor of the Lorentz-Dirac part (numbers, scalars, momenta, Lorentz and spinor heads)."""
    if fa.get_type() != AtomType.Fn:
        return True
    labs = tn.labels_in(fa)
    return all(tn.label_space(lab) in ("lorentz", "spinor") for lab in labs)


@dataclass
class _Piece:
    group: Expression
    group_labels: tuple[Expression, ...]
    ld: Expression
    ld_labels: tuple[Expression, ...]


@dataclass
class _Part:
    small: int  # degree in the small quantities
    slots: tuple[Expression, ...]
    kpow: int  # power of 1/k^2 contributed (denominator parts)
    pieces: list[_Piece]
    live: int = 0  # slots that can lie on an index line over the extra directions
    inner: int = 0  # closed index lines inside one term (over the pieces)
    xlive: int = 0  # slots that can lie on an index line of full metrics only
    xinner: int = 0  # closed index lines of full metrics only inside one term
    xopen: frozenset[str] = frozenset()  # other open Lorentz labels that can lie on such a line
    dirac: bool = False  # some line can run over the hatted directions through a Dirac matrix or a hatted head

    def __post_init__(self) -> None:
        keys = {_key(s) for s in self.slots}
        live: set[str] = set()
        xlive: set[str] = set()
        xopen: set[str] = set()
        for piece in self.pieces:
            opened = {_key(lab) for lab in piece.ld_labels if tn.label_space(lab) == "lorentz"} - keys
            for term in _terms(piece.ld):
                find, dead = _lorentz_lines(term)
                live |= {k for k in keys if find(k) not in dead}
                xfind, xdead = _lorentz_lines(term, full_only=True)
                xlive |= {k for k in keys if xfind(k) not in xdead}
                xopen |= {k for k in opened if xfind(k) not in xdead}
                labels = {_key(lab) for lab in tn.labels_in(term) if tn.label_space(lab) == "lorentz"}
                self.dirac = self.dirac or any(find(k) not in dead and xfind(k) in xdead for k in labels)
            self.inner = max(self.inner, _inner_lorentz(piece.ld, piece.ld_labels))
            self.xinner = max(self.xinner, _inner_lorentz(piece.ld, piece.ld_labels, full_only=True))
        self.live, self.xlive, self.xopen = len(live), len(xlive), frozenset(xopen)


@dataclass
class _Factor:
    name: str
    labels: tuple[Expression, ...]  # open labels except loop-momentum slots
    lowered: frozenset[str]  # Lorentz labels whose metric this factor carries
    parts: list[_Part]


@dataclass
class _OneLoopData:
    factors: list[_Factor]
    # (part index per factor, reduction denominator, (B, B_x, pure)): the bounds on the total degree and on the
    # degree in the components outside D_F, and whether no line can pass a Dirac matrix or a hatted head
    combinations: list[tuple[tuple[int, ...], int, tuple[int, int, bool]]]
    prefactor: Fraction
    spinor_groups: list[list[str]]  # spinor labels joined inside each factor
    leg_labels: tuple[tuple[Expression, ...], ...]


class OneLoopBackend(LoopBackend):
    """The one-loop back-end (module docstring): rule alpha. It serves one-loop graphs with pole-free vertices and
    literal counterterm vertices (:func:`literal`) at any order of the request (the forest of a one-loop graph is
    empty, so the bookkeeping and the other fields do not matter).

    ``identify_dimensions`` is a test hook: ``D_B = D_F``, the tag rule of stage A (module docstring), with its own
    cache identity."""

    max_loops = 1
    capabilities = Capabilities(
        max_order=1, bookkeepings=frozenset({"A", "B"}), exact_finite=False, hatted_constant=True
    )

    def __init__(self, *, identify_dimensions: bool = False) -> None:
        self.identify_dimensions = identify_dimensions

    @property
    def cache_id(self) -> str:
        """``"OneLoopBackend:alpha"`` (``"OneLoopBackend:P"`` with ``identify_dimensions``). A subclass that does not
        set its own ``cache_id`` is named by its qualified name with the same suffix, as the protocol default names
        every back-end by its class: a subclass that changes values never shares cache entries with this one."""
        return f"{type(self).__qualname__}:{'P' if self.identify_dimensions else 'alpha'}"

    def supports(self, graph: GraphRecord, request: LoopRequest = ONE_LOOP) -> bool:
        return graph.loops == 1 and request.order >= 1 and not _pole_vertices(graph) and not self._ambiguous(graph)

    def _ambiguous(self, graph: GraphRecord) -> list[int]:
        """The counterterm vertices (order ``>= 1``) that are not literal (module docstring, "Rule alpha and the
        canonical form"): :func:`unsplit` would restore a full object in them, or refuses them; rule alpha refuses
        them."""
        if self.identify_dimensions:
            return []
        return [v for v, vert in enumerate(graph.vertices) if vert.order >= 1 and not literal(vert.value)]

    # ------------------------------------------------------------------ preparation
    def prepare(self, graph: GraphRecord, model: Model, request: LoopRequest = ONE_LOOP) -> PreparedGraph:
        table = model.fields
        if request.order < 1:
            raise ValueError(f"a request of order {request.order}")
        if graph.loops != 1:
            raise NotImplementedError("the one-loop back-end needs a one-loop graph")
        if _pole_vertices(graph):
            raise NotImplementedError(
                f"vertices {_pole_vertices(graph)} carry Laurent couplings: the one-loop back-end needs pole-free vertices"
            )
        if self._ambiguous(graph):
            raise NotImplementedError(
                f"counterterm vertices {self._ambiguous(graph)} are not literal: their canonical (split) form has a "
                "barred metric or scalar product next to its hatted partner, which rule alpha cannot tell from the split "
                "of a full one"
            )
        if not graph.is_one_particle_irreducible():
            raise ValueError("the graph is not one-particle irreducible")
        omega = graph.superficial_degree(table)
        if omega.denominator != 1:
            raise ValueError(f"non-integer superficial degree {omega}")
        routing = graph.routing()
        loop = LOOP_MOMENTUM
        sigma = []
        for e, mom in enumerate(routing):
            s = mom.get(loop, Fraction(0))
            if s not in (1, -1):
                raise ValueError(f"propagator {e} carries no loop momentum")
            sigma.append(int(s))
        counter = itertools.count(_LABEL_BASE)

        def fresh_like(label: Expression) -> Expression:
            return _relabel(label, next(counter))

        # labels of the propagator ends
        end_labels: dict[tuple[int, int], tuple[Expression, ...]] = {}
        for e, prop in enumerate(graph.propagators):
            for side in (0, 1):
                end_labels[(e, side)] = tuple(fresh_like(lab) for lab in prop.labels[side])
        factors: list[_Factor] = []
        dim = {name: table[name].dimension for name in table}
        slot_counter = itertools.count(_SLOT_BASE)
        # the Lorentz lines through internal vector propagators: [(factor index, label key)] along each
        vector_lines: list[list[tuple[int, str]]] = []
        # vertices
        for v, vert in enumerate(graph.vertices):
            mapping: dict[str, Expression] = {}
            momenta: dict[int, dict[int, Fraction]] = {}
            labels: list[Expression] = []
            for j, (leg, end) in enumerate(zip(vert.legs, vert.ends)):
                target = (
                    graph.legs[end.leg].labels
                    if isinstance(end, ExternalEnd)
                    else end_labels[(end.propagator, end.side)]
                )
                for a, b in zip(leg.labels, target):
                    mapping[_key(a)] = b
                labels.extend(target)
                mom = graph.leg_momentum(v, j, routing)
                if leg.momentum in vert.outgoing:
                    mom = {n: -c for n, c in mom.items()}
                momenta[leg.momentum] = mom
            value = _rename_all(tn.I * self._rule(vert.value), mapping, fresh_like)
            value = _substitute_momenta(value.replace(tn.d, 4), momenta)
            weight = vert.dimension - sum(dim[f] for f in vert.fields)
            factors.append(
                self._numerator_factor(
                    f"vertex {v}", value, tuple(labels), frozenset(), weight, slot_counter, fresh_like
                )
            )
        # propagators: numerators and denominators
        for e, prop in enumerate(graph.propagators):
            mapping = {}
            labels = []
            for side in (0, 1):
                for a, b in zip(prop.labels[side], end_labels[(e, side)]):
                    mapping[_key(a)] = b
                labels.extend(end_labels[(e, side)])
            k_e = routing[e]
            value = _rename_all(self._rule(prop.numerator), mapping, fresh_like)
            value = _substitute_momenta(value.replace(tn.d, 4), {PROPAGATOR_MOMENTUM: k_e})
            power = sum(n for _, n in prop.denominators)
            weight = dim[prop.fields[0]] + dim[prop.fields[1]] - 4 + 2 * power
            lowered = frozenset(_key(lab) for lab in labels if tn.label_space(lab) == "lorentz")
            ends = [[_key(lab) for lab in end_labels[(e, side)] if tn.label_space(lab) == "lorentz"] for side in (0, 1)]
            if all(ends):
                vector_lines.append(
                    [(len(factors), k) for side in (0, 1) for k in ends[side]]
                    + [(graph.attachment(PropagatorEnd(e, side))[0], k) for side in (0, 1) for k in ends[side]]
                )
            factors.append(
                self._numerator_factor(
                    f"propagator {e}", value, tuple(labels), lowered, weight, slot_counter, fresh_like
                )
            )
            shift = {n: sigma[e] * c for n, c in k_e.items() if n != loop}
            for mass2, n in prop.denominators:
                factors.append(
                    self._denominator_factor(
                        f"denominator {e}", shift, mass2.replace(tn.d, 4), n, int(omega), slot_counter
                    )
                )
        n_vector = sum(
            1
            for prop in graph.propagators
            if all(any(s.space.kind == "lorentz" for s in table[f].slots) for f in prop.fields)
        )
        if len(vector_lines) != n_vector:
            raise AssertionError("a vector propagator without a Lorentz label at each end")
        combos = self._combinations(factors, int(omega), n_vector, vector_lines)
        sign = graph.grassmann_sign(table)
        prefactor = Fraction(sign) * graph.symmetry_factor
        degree = max((c[2][0] for c in combos), default=0)
        groups = []
        for fac in factors:
            spin = [_key(lab) for lab in fac.labels if tn.label_space(lab) == "spinor"]
            if len(spin) > 2:
                raise NotImplementedError(f"{fac.name}: more than one spinor line through a vertex")
            groups.append(spin)
        data = _OneLoopData(factors, combos, prefactor, groups, tuple(leg.labels for leg in graph.legs))
        return PreparedGraph(graph, 1, omega, degree, data)

    def _rule(self, value: Expression) -> Expression:
        """A vertex function or propagator numerator with its full metrics restored (:func:`unsplit`; as it is
        with ``identify_dimensions``, where the split is an identity)."""
        return value if self.identify_dimensions else unsplit(value)

    def _numerator_factor(
        self,
        name: str,
        value: Expression,
        labels: tuple[Expression, ...],
        lowered: frozenset[str],
        weight: Fraction,
        slot_counter,
        fresh_like,
    ) -> _Factor:
        loop = LOOP_MOMENTUM
        by_r: dict[int, list[Expression]] = {}
        slot_names: dict[int, tuple[Expression, ...]] = {}
        for term in _terms(value):
            new, slots = _extract_slots(term, loop, fresh_like)
            r = len(slots)
            if r not in slot_names:
                slot_names[r] = tuple(tn.lor(next(slot_counter)) for _ in range(r))
            canon = slot_names[r]
            new = tn.rename(new, list(zip(slots, canon)))
            by_r.setdefault(r, []).append(new)
        parts = []
        for r, terms in sorted(by_r.items()):
            small = weight - r
            if small < 0 or small.denominator != 1:
                raise ValueError(f"{name}: a term of k-degree {r} exceeds the mass dimension {weight}")
            expr = Expression.num(0)
            for t in terms:
                expr = expr + t
            pieces = _split_pieces(expr, labels + slot_names[r])
            if pieces:
                parts.append(_Part(int(small), slot_names[r], 0, pieces))
        return _Factor(name, labels, lowered, parts)

    def _denominator_factor(
        self, name: str, shift: Mapping[int, Fraction], mass2: Expression, power: int, omega: int, slot_counter
    ) -> _Factor:
        parts = []
        q_zero = not shift
        m_zero = mass2.expand() == Expression.num(0)
        q2 = Expression.num(0)
        for n1, c1 in shift.items():
            for n2, c2 in shift.items():
                q2 = q2 + _num(c1 * c2) * tn.sp(n1, n2)
        for j in range(omega + 1):
            for a in range(j + 1):
                for b in range(j - a + 1):
                    c = j - a - b
                    small = a + 2 * b + 2 * c
                    if small > omega or (q_zero and (a or b)) or (m_zero and c):
                        continue
                    coeff = (
                        Fraction(
                            math.comb(power + j - 1, j) * (-1) ** j * math.factorial(j),
                            math.factorial(a) * math.factorial(b) * math.factorial(c),
                        )
                        * 2**a
                        * (-1) ** c
                    )
                    slots = tuple(tn.lor(next(slot_counter)) for _ in range(a))
                    expr = _num(coeff)
                    if b:
                        expr = expr * q2**b
                    if c:
                        expr = expr * mass2**c
                    for s in slots:
                        expr = expr * _combination(shift, tn.p, s)
                    pieces = _split_pieces(expr.expand(), slots)
                    if pieces:
                        parts.append(_Part(small, slots, power + j, pieces))
        return _Factor(name, (), frozenset(), parts)

    @staticmethod
    def _combinations(
        factors: Sequence[_Factor], omega: int, n_vector: int, vector_lines: Sequence[Sequence[tuple[int, str]]] = ()
    ) -> list[tuple[tuple[int, ...], int, tuple[int, int, bool]]]:
        """The logarithmic combinations of parts of total small degree ``<= omega`` (module docstring, step 2), with
        the reduction denominator ``4 . 6 ... (2 + r)`` and the bounds ``(B, B_x)`` on the total degree in the extra
        dimensions and on the degree in ``x`` alone (lines of full metrics only; a vector propagator counts for
        ``B_x`` only when its labels can lie on such a line in the chosen parts of both its vertices and its own
        numerator)."""
        out = []

        def rec(f: int, budget: int, chosen: list[int]) -> None:
            if f == len(factors):
                parts = [factors[k].parts[i] for k, i in enumerate(chosen)]
                r = sum(len(pt.slots) for pt in parts)
                b = sum(pt.kpow for pt in parts)
                if r != 2 * b - 4:
                    return  # a power divergence (no pole after M_UV cancels) or a convergent term
                denom = math.prod(4 + 2 * i for i in range(r // 2))
                degree = sum(pt.live for pt in parts) // 2 + n_vector + sum(pt.inner for pt in parts)
                x_vector = sum(1 for line in vector_lines if all(k in parts[f].xopen for f, k in line))
                xdegree = sum(pt.xlive for pt in parts) // 2 + x_vector + sum(pt.xinner for pt in parts)
                pure = not any(pt.dirac for pt in parts)
                out.append((tuple(chosen), denom, (degree, min(degree, xdegree), pure)))
                return
            for i, part in enumerate(factors[f].parts):
                if part.small <= budget:
                    rec(f + 1, budget - part.small, chosen + [i])

        rec(0, omega, [])
        return out

    # ------------------------------------------------------------------ evaluation
    def evaluate(self, prepared: PreparedGraph, fingerprinter: Fingerprinter, samples: Samples) -> Laurent:
        data: _OneLoopData = prepared.data
        if [tuple(_key(x) for x in leg.labels) for leg in samples.legs] != [
            tuple(_key(x) for x in labs) for labs in data.leg_labels
        ]:
            raise ValueError("the samples are not taken on the legs of the graph")
        fp = fingerprinter
        F = fp.field
        p = F.p
        d_ext = fp.dimension
        pref = F(data.prefactor)
        degrees = sorted({c[2] for c in data.combinations})
        values: dict[tuple[int, int, bool], dict[tuple[int, int], np.ndarray]] = {b: {} for b in degrees}
        grids = {b: set(_grid(b, self.identify_dimensions)) for b in degrees}
        for m_f, m_x in sorted(set().union(*grids.values())):
            todo = [b for b in degrees if (m_f, m_x) in grids[b]]
            if not todo:
                continue
            fp_int = fp if m_f == m_x == 0 else _with_dimensions(fp, d_ext + m_f + m_x, d_ext + m_f)
            smp = embed_samples(samples, fp, fp_int)
            for b, val in self._value(data, fp_int, smp, todo).items():
                values[b][(m_f, m_x)] = val
        total: dict[int, np.ndarray] = {}
        for b, vals in values.items():
            for r, c in _tag_polynomial(vals, b, d_ext, F, self.identify_dimensions).items():
                total[r] = (total.get(r, 0) + c) % p
        out = {}
        for r, c in sorted(total.items()):
            c = c * pref % p * pow(-2, r, p) % p
            if np.any(c):
                out[(r, 1)] = c
        return Laurent(1, F, samples.n, out)

    def _value(
        self, data: _OneLoopData, fp: Fingerprinter, samples: Samples, degrees: Sequence[tuple[int, int, bool]]
    ) -> dict[tuple[int, int, bool], np.ndarray]:
        """The pole coefficient (before the prefactor) in the dimension of ``fp``, summed per degree group."""
        p = fp.field.p
        dense = _Dense(fp, samples)
        cache: dict[tuple[int, int, int], tuple[np.ndarray, list[str], np.ndarray, list[str]]] = {}

        def piece_ops(f: int, i: int, k: int):
            key = (f, i, k)
            if key not in cache:
                piece = data.factors[f].parts[i].pieces[k]
                ld, b1 = dense.tensor(piece.ld, piece.ld_labels)
                ld_keys = [_key(lab) for lab in piece.ld_labels]
                lowered = data.factors[f].lowered
                for axis, lab in enumerate(ld_keys, start=int(b1)):
                    if lab in lowered:
                        shape = [1] * ld.ndim
                        shape[axis] = -1
                        ld = ld * fp.rep.metric.reshape(shape) % p
                gr, b2 = dense.tensor(piece.group, piece.group_labels)
                if b2:
                    raise AssertionError("group tensors do not depend on the samples")
                if not piece.group_labels:
                    ld = ld * int(gr) % p
                cache[key] = (ld, ([_BATCH] if b1 else []) + ld_keys, gr, [_key(lab) for lab in piece.group_labels])
            return cache[key]

        pols = []
        for leg, pol in zip(samples.legs, samples.polarisations):
            keys = [_key(lab) for lab in leg.labels]
            out = pol
            for axis, slot in enumerate(fp.model.fields[leg.field].slots, start=1):
                if slot.space.kind == "lorentz":
                    shape = [1] * out.ndim
                    shape[axis] = -1
                    out = out * fp.rep.metric.reshape(shape) % p
            pols.append((out, [_BATCH] + keys))
        # closed spinor cycles of the graph
        parent: dict[str, str] = {}

        def find(x: str) -> str:
            while parent.setdefault(x, x) != x:
                x = parent[x]
            return x

        for spin in data.spinor_groups:
            for a, b in itertools.pairwise(spin):
                parent[find(a)] = find(b)
        roots = {find(k) for spin in data.spinor_groups for k in spin}
        open_roots = {
            find(_key(lab))
            for labs in data.leg_labels
            for lab in labs
            if tn.label_space(lab) == "spinor" and _key(lab) in parent
        }
        norm = pow(fp.rep.trace_norm, len(roots - open_roots), p)
        totals = {b: np.zeros(samples.n, dtype=np.int64) for b in degrees}
        for chosen, denom, degree in data.combinations:
            if degree not in totals:
                continue
            total = totals[degree]
            parts = [data.factors[f].parts[i] for f, i in enumerate(chosen)]
            slots = [_key(s) for pt in parts for s in pt.slots]
            weight = fp.field(Fraction(1, denom)) * norm % p
            for choice in itertools.product(*[range(len(pt.pieces)) for pt in parts]):
                base_ops = []
                for f, (i, k) in enumerate(zip(chosen, choice)):
                    ld, ld_keys, gr, gr_keys = piece_ops(f, i, k)
                    base_ops.append((ld, ld_keys))
                    if gr_keys:
                        base_ops.append((gr, gr_keys))
                for pairing in _pairings(slots):
                    ren = {b: a for a, b in pairing}
                    ops = [(a, [ren.get(x, x) for x in labs]) for a, labs in base_ops]
                    ops += [(fp.rep.metric, [a]) for a, _ in pairing]
                    ops += pols
                    val = _contract(ops, [_BATCH], p, dense.paths)
                    total = (total + val * weight) % p
            totals[degree] = total
        return totals


def _pole_vertices(graph: GraphRecord) -> list[int]:
    """The vertices with Laurent couplings (``GraphVertex.laurent`` not ``None``)."""
    return [v for v, vert in enumerate(graph.vertices) if vert.laurent is not None]


def _grid(degree: tuple[int, int, bool], identify: bool) -> list[tuple[int, int]]:
    """The evaluation points ``(m_F, m_x)`` of a group of combinations, ``degree = (B, B_x, pure)`` (module
    docstring): ``m_F + m_x <= B``, ``m_x <= B_x`` (a lower set, unisolvent for the monomials ``dh^i x^j`` with the
    same bounds); for a pure group (no line through a Dirac matrix or a hatted head: the value is a polynomial of
    degree ``<= B_x`` in ``u = dh + x`` alone) ``m_F = 0``, ``m_x <= B_x``; ``m_x = 0``, ``m_F <= B`` when the two
    dimensions are identified."""
    total, xdeg, pure = degree
    if identify:
        return [(m, 0) for m in range(total + 1)]
    if pure:
        return [(0, m) for m in range(xdeg + 1)]
    return [(m_f, m_x) for m_f in range(total + 1) for m_x in range(min(xdeg, total - m_f) + 1)]


def _tag_polynomial(
    values: Mapping[tuple[int, int], np.ndarray], degree: tuple[int, int, bool], d_ext: int, field, identify: bool
) -> dict[int, np.ndarray]:
    """``{r: coefficient of dh^r}`` of ``P(dh, -dh)`` from the values of ``P`` at the points :func:`_grid`
    (``dh = d_ext - 4 + m_F``, ``x = m_x``); identified dimensions: of ``P(dh, 0)``, a polynomial in ``dh``."""
    p = field.p
    points = sorted(values)
    if points != sorted(_grid(degree, identify)):
        raise AssertionError(f"points {points} for the group {degree}")
    total, xdeg, pure = degree
    if identify:
        monomials = [(i, 0) for i in range(total + 1)]
    elif pure:  # P = R(u), u = dh + x: P(dh, -dh) = R(0)
        monomials = [(0, j) for j in range(xdeg + 1)]
    else:
        monomials = points
    rows = [
        [
            pow(d_ext - 4 + m_f, i, p) * pow(d_ext - 4 + m_x if pure and not identify else m_x, j, p) % p
            for i, j in monomials
        ]
        for m_f, m_x in points
    ]
    coeffs = la.solve(
        np.array(rows, dtype=np.int64), np.stack([values[pt] for pt in points]), field, require_unique=True
    )
    if pure and not identify:
        return {0: np.asarray(coeffs[0], dtype=np.int64) % p}
    out: dict[int, np.ndarray] = {}
    for (i, j), c in zip(monomials, coeffs):
        c = np.asarray(c, dtype=np.int64)
        out[i + j] = (out.get(i + j, 0) + (c if j % 2 == 0 else p - c)) % p
    return out


def _pairings(slots: Sequence[str]) -> Iterable[list[tuple[str, str]]]:
    if not slots:
        yield []
        return
    a, rest = slots[0], slots[1:]
    for i in range(len(rest)):
        for tail in _pairings(rest[:i] + rest[i + 1 :]):
            yield [(a, rest[i])] + tail


def _rename_all(expr: Expression, mapping: Mapping[str, Expression], fresh_like) -> Expression:
    """Rename the labels in ``mapping`` and give every other label of ``expr`` a fresh graph-unique name."""
    pairs = dict(mapping)
    for term in _terms(expr):
        for lab in tn.labels_in(term):
            k = _key(lab)
            if k not in pairs:
                pairs[k] = fresh_like(lab)
    return tn.rename(expr, pairs.items()).expand()


def _extract_slots(term: Expression, loop: int, fresh_like) -> tuple[Expression, list[Expression]]:
    """Remove the loop momentum from a product term: every occurrence becomes an open Lorentz slot (``k^mu ->
    g^{mu kappa}``, ``k.q -> q^kappa``, ``kbar.q -> gbar^{kappa lambda} q_lambda``, ``k^2 -> g^{kappa1 kappa2}``, ...).
    Returns the new term and the slot labels in order."""
    out = Expression.num(1)
    slots: list[Expression] = []

    def slot() -> Expression:
        s = tn.lor(10**9 + len(slots))
        slots.append(s)
        return s

    metric = {tn.sp.get_name(): tn.g, tn.spbar.get_name(): tn.gbar, tn.sphat.get_name(): tn.ghat}
    for fa in _factors(term):
        if fa.get_type() != AtomType.Fn:
            out = out * fa
            continue
        name = fa.get_name()
        args = list(fa)
        if name == tn.p.get_name() and _is_number(args[0], loop):
            out = out * tn.g(args[1], slot())
        elif name in metric:
            ks = [a for a in args if _is_number(a, loop)]
            if not ks:
                out = out * fa
            elif len(ks) == 2:
                a, b = slot(), slot()
                out = out * metric[name](a, b)
            else:
                other = next(a for a in args if not _is_number(a, loop))
                s = slot()
                if name == tn.sp.get_name():
                    out = out * tn.p(other, s)
                else:
                    lam = fresh_like(s)
                    out = out * metric[name](s, lam) * tn.p(other, lam)
        else:
            out = out * fa
    return out, slots


def _is_number(e: Expression, n: int) -> bool:
    return e.get_type() == AtomType.Num and e.to_canonical_string() == str(n)


def _split_pieces(expr: Expression, open_labels: Sequence[Expression]) -> list[_Piece]:
    """Split an expression into pieces ``group * (Lorentz-Dirac sum)`` with distinct group structures."""
    group_of: dict[str, tuple[Expression, list[Expression]]] = {}
    for term in _terms(expr):
        ld, gr = Expression.num(1), Expression.num(1)
        for fa in _factors(term):
            if _is_ld(fa):
                ld = ld * fa
            else:
                gr = gr * fa
        gr_open = [lab for lab in open_labels if tn.label_space(lab) not in ("lorentz", "spinor")]
        gr = tn.canonical_relabel(gr, gr_open) if gr.get_type() != AtomType.Num else gr
        key = gr.to_canonical_string()
        group_of.setdefault(key, (gr, []))[1].append(ld)
    pieces = []
    for gr, lds in group_of.values():
        total = Expression.num(0)
        for x in lds:
            total = total + x
        total = total.expand()
        if total == Expression.num(0):
            continue
        ld_labels = tuple(lab for lab in open_labels if tn.label_space(lab) in ("lorentz", "spinor"))
        gr_labels = tuple(lab for lab in open_labels if tn.label_space(lab) not in ("lorentz", "spinor"))
        missing = [lab for lab in gr_labels if not any(_key(x) == _key(lab) for x in tn.labels_in(gr))]
        if missing:
            raise ValueError(f"group labels {missing} do not occur in the group part {gr}")
        pieces.append(_Piece(gr, gr_labels, total, ld_labels))
    return pieces


_DEAD = (tn.p, tn.gbar, tn.gammabar, tn.eps)
_METRICS = (tn.g, tn.ghat)


def _lorentz_lines(term: Expression, full_only: bool = False):
    """Index lines of a product term: ``(find, dead)`` with ``find`` the component of a Lorentz label (labels joined
    through the metrics ``g``, ``ghat``) and ``dead`` the components that touch a head without hatted components
    (``p``, ``gbar``, ``gammabar``, ``eps``). With ``full_only`` the lines are joined through ``g`` alone and every
    other head is dead: the lines that can run over the components outside the Dirac space."""
    metric_names = {tn.g.get_name()} if full_only else {h.get_name() for h in _METRICS}
    dead_names = {h.get_name() for h in _DEAD}
    parent: dict[str, str] = {}

    def find(x: str) -> str:
        while parent.setdefault(x, x) != x:
            x = parent[x]
        return x

    killed: set[str] = set()
    for fa in _factors(term):
        if fa.get_type() != AtomType.Fn:
            continue
        labs = [_key(lab) for lab in tn.labels_in(fa) if tn.label_space(lab) == "lorentz"]
        for k in labs:
            find(k)
        if fa.get_name() in metric_names and len(labs) == 2:
            parent[find(labs[0])] = find(labs[1])
        elif fa.get_name() in dead_names or (full_only and labs):
            killed.update(labs)
    return find, {find(k) for k in killed}


def _inner_lorentz(expr: Expression, open_labels: Sequence[Expression], full_only: bool = False) -> int:
    """Maximum number, over the terms, of closed index lines inside one term (:func:`_lorentz_lines` components
    that touch no open label and no dead head)."""
    opened = [_key(lab) for lab in open_labels if tn.label_space(lab) == "lorentz"]
    best = 0
    for term in _terms(expr):
        find, dead = _lorentz_lines(term, full_only)
        labels = {_key(lab) for lab in tn.labels_in(term) if tn.label_space(lab) == "lorentz"}
        bad = dead | {find(k) for k in opened}
        best = max(best, len({find(k) for k in labels} - bad))
    return best


# ---------------------------------------------------------------------------------------------- many graphs
def evaluate_graphs(
    prepared: Sequence[PreparedGraph],
    fingerprinter: Fingerprinter,
    samples: Mapping[tuple[str, ...], Samples],
    *,
    backend: LoopBackend | None = None,
    processes: int = 1,
) -> list[Laurent]:
    """:meth:`LoopBackend.evaluate` for many prepared graphs with one fingerprinter; ``samples`` maps the leg class
    (field names in leg order) to its samples (:func:`evaluate_jobs`)."""
    return evaluate_jobs(
        [(pg, fingerprinter, samples[tuple(leg.field for leg in pg.graph.legs)]) for pg in prepared],
        backend=backend,
        processes=processes,
    )
