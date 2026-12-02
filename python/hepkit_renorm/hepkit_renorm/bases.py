"""Operator bases: independent local monomials per class of external legs, generated from the field content.

The recipe (report 02_method sec:m-algorithm, 03b sec:Qbasis, sec:Nbasis, sec:evanescent) needs, at every order
``l``, the same bases:

* ``Q``: ghost number 0, dimension ``<= 4``, four-dimensional, Lorentz and rigidly invariant, hermitian with real
  coefficients (the restoring counterterm ``Delta S^(l) = sum r_alpha Q_alpha``; :func:`counterterm_basis`);
* ``N``: ghost number 1, dimension ``<= 5``, four-dimensional (the breaking ``X_l`` and ``b Q``;
  :func:`breaking_basis`); ghost number 2 (the consistency condition ``b X_l = 0``) and ghost number -1 (``Q``
  directions that are ``b``-exact) come from the same generator (:func:`operator_basis`);
* the d-dimensional singular basis: the continuation of ``Q`` plus the evanescent operators that can carry poles
  (:func:`singular_basis`).

Nothing is listed by hand: classes, group invariants, Lorentz / Dirac structures and derivative placements are
derived from the model, and every selection is an exact rank of plane-wave fingerprints
(:mod:`hepkit_renorm.fingerprint`, :mod:`hepkit_renorm.linalg`), which takes care of integration by parts,
momentum conservation, Schouten, Chisholm and Fierz identities and Grassmann symmetry at once.

Generation (overcomplete, per class and momentum degree)
--------------------------------------------------------
For a leg class ``(Phi_1, .., Phi_n)`` of :func:`hepkit_renorm.classes.leg_classes` and each momentum degree ``k``
(``k`` partial derivatives) the candidates are products of

* a derivative placement: ``k`` derivatives distributed over the occurrences, none on one occurrence of the
  *integration-by-parts field* (the field of largest ghost number, first in canonical order: complete by
  integration by parts, and the ghost of ``N`` stays undifferentiated as in report tab:Nbasis); identical fields
  carry non-increasing numbers of derivatives (they are symmetrised by the monomial anyway);
* a Lorentz / Dirac structure on the Lorentz labels of the field slots and derivatives: every spinor line
  (a row spinor ``Psibar``, ``Rbar`` paired with a column spinor ``Psi``, ``R``) carries the projectors of its
  physical chiralities and an ordered product of up to four ``gammabar`` (with up to two internal contracted
  pairs between different lines); the remaining labels are contracted by ``gbar``, or four of them by ``eps`` and
  the rest by ``gbar`` (four-dimensional: barred heads only);
* one invariant tensor per gauge factor: every adjoint slot is written as ``T^a_{ij}`` and the fundamental-type
  indices are paired with the antifundamental-type ones by ``delta``, with ``epsf`` on the excess (the first
  fundamental theorem of SU(N): products of traces and open chains of generators span every invariant); U(1)
  factors only require neutrality (guaranteed by the class).

The physical chiral projectors remove the sterile partners; the auxiliary field and the antighost are not legs
(classes). A gauge source enters as the shifted source ``rhotilde = rho + d omegabar`` (report eq:rhotilde;
:func:`shift_gauge_sources`), so that ``b`` acting on a basis element has no ``b``-field terms; fingerprints are
taken on the classes without antighost, where ``rhotilde`` and ``rho`` coincide.

Reduction (exact)
-----------------
Candidates are fingerprinted (dimension 4) on the samples of their class (and of the conjugate class for the
hermitian bases) and kept greedily when they raise the rank (:func:`hepkit_renorm.linalg.rank`). The number of
independent structures of each class and degree is known exactly from :func:`hepkit_renorm.classes.
structure_counts` (characters); generation stops when it is reached and fails loudly if the candidates are
exhausted first, so completeness is certified class by class. For the hermitian basis a candidate ``M`` gives
``M + M^dagger`` and ``i (M - M^dagger)``; over a pair of conjugate classes ``C != Cbar`` the target is
``n(C) + n(Cbar)``, over a self-conjugate class ``n(C)`` (a hermitian family that is independent over the complex
numbers is independent over the reals, and conversely).

Evanescent operators (:func:`singular_basis`)
---------------------------------------------
The continuation of a ``Q`` element to d dimensions (report sec:evanescent, 'Continuation') keeps the barred heads
of monomials with spinor lines (barred fermion vertex, ``psibar i dslash psi = psibar i dbarslash psi`` for a
physical field) and replaces ``gbar`` by the unsplit ``g`` in bosonic monomials. The evanescent candidates that can
carry one-loop poles are derived, not listed:

* *hatted derivatives*: the generator above with every pair of derivative labels contracted by ``ghat`` instead
  of ``gbar`` and ``gammahat`` on derivative labels in spinor lines (external fields keep barred indices: they
  couple to fermion loops only through the barred vertex, and bosonic loops are d-dimensional covariant);
* *barred minus continued invariants*: ``P(K) - K`` for every kinetic invariant ``K`` of the classical action
  (per gauge factor ``-1/4 F^2``, per scalar multiplet ``|D phi|^2``), i.e. the difference between the invariant
  built from barred objects (a closed fermion loop) and its d-dimensional continuation.

Both sets are reduced by the rank of fingerprints in ``D = 6`` and ``8`` jointly (they vanish in four dimensions).
For the one-family Standard Model this gives report eq:evanescent (``E_A``, ``E_H``, ``Etilde_F``, ``Etilde_H``).
Beyond one loop the complete hatted basis (hatted field components included) is generated with
``hatted_fields=True``.

All-order basis (:func:`all_order_basis`, MODEL_REPRESENTATION 1)
-----------------------------------------------------------------
One basis ``B_g`` per ghost number for every loop order: every four-dimensional element in its barred
representative (form ``b``: the elements of :func:`operator_basis`), every hatted element with a hatted object in
each monomial (form ``e``: :func:`candidates` with ``hats``, ``hatted_fields`` and, at ghost number 1, one sterile
leg, reduced in ``D = 8, 10``), flavour free with open flavour indices. Completeness is certified by counting:
:func:`hepkit_renorm.classes.split_structure_counts` gives the dimension of each (class, sterile legs, degree,
four-dimensional / hatted) space by characters, and the selection stops only when that many elements are independent.
Classes are enumerated by their split counts, so classes without a four-dimensional structure are included. Stable
names ``<class>_<form><n>`` (a sterile leg marked ``~s``), content digests, a manifest, exact coordinates and changes
of basis; :func:`counterterm_basis` and :func:`breaking_basis` are its physical four-dimensional part element for
element (one generation), :func:`singular_basis` lies in its span.

Flavour (``generations > 1``, :mod:`hepkit_renorm.flavour`)
-----------------------------------------------------------
Flavour stays symbolic: the candidates above are flavour free (the flavour labels of the occurrences are left
open) and every candidate is multiplied by each flavour :class:`~hepkit_renorm.flavour.Structure` admissible for its
class (:class:`FlavourStructures`): a polynomial spurion tensor from the start to the end flavour labels of the
class (:func:`hepkit_renorm.classes.flavour_multiplets`), i.e. chains of words in the flavour matrices times traces.
The structures are bounded by the order ``l`` of the computation (``order``, default 1), derived from the gradings
of :class:`hepkit_renorm.parametric.ParameterSpace`: every counterterm and breaking functional of order ``l`` has
grade ``2 l``, the matrices carry their loop weight, a coefficient polynomial has non-negative weight, so a
structure ``W`` on a part of grade ``g`` (``2 - n`` for a monomial with ``n`` legs and no parameters) needs
``weight(W) <= 2 l - g``; a closed flavour cycle needs a closed fermion line, so ``W`` has at most ``l`` traces
(and ``b`` creates none). The admissible structures of each degree are reduced to an independent set by exact rank
on random flavour vectors and matrices (Cayley-Hamilton relations for small ``N_f`` are found, not assumed). The
flavour-free structure count of a class (:func:`hepkit_renorm.classes.structure_counts`) times the number of
independent structures is the exact target of the reduction (identical legs never carry flavour), so completeness
is certified as without flavour. Elements carry their structure (:attr:`BasisElement.flavour`) and it is appended
to the name, e.g. ``Q57[Q Qbar]{[y_u y_u^dag]_(0,0)}`` (degree 0: no suffix). Without flavour matrices this layer is
empty and every basis, name and fingerprint is the one of a one-family model.

Conventions: those of :mod:`hepkit_renorm.functional` (Grassmann order, vertex functions) and
:mod:`hepkit_renorm.tensors` (heads); hermitian conjugation is :meth:`Density.conjugate`. The generation is
deterministic: candidate order, pivots and names depend only on the model.
"""

from __future__ import annotations

import itertools
from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass, field
from fractions import Fraction

import numpy as np
from symbolica import Expression, S

from . import linalg
from . import tensors as tn
from .action import field_strength, scalar_kinetic
from .brst import BRST
from .classes import EXCLUDED_KINDS, LegClass, conjugate_fields, dimension_bound, flavour_multiplets, leg_classes
from .exact import PrimeField
from .fingerprint import Fingerprinter, FingerprintMatrix, Samples
from .flavour import FlavourAlgebra, Structure, flavour_role, split_flavour, structure_values
from .functional import Density, Derivation, FieldImage, LocalFunctional, Monomial, Occurrence
from .groups import GaugeFactor
from .parametric import GradingError, ParameterSpace
from .spec import Model

__all__ = [
    "ALL_ORDER_DIMENSIONS",
    "AllOrderBasis",
    "AllOrderElement",
    "BasisElement",
    "FlavourStructures",
    "IncompleteBasisError",
    "NameCollisionError",
    "OperatorBasis",
    "Reducer",
    "SingularBasis",
    "SplitCountError",
    "all_order_basis",
    "all_order_classes",
    "breaking_basis",
    "candidates",
    "class_token",
    "continuation",
    "counterterm_basis",
    "element_digest",
    "flavour_factorised_matrix",
    "flavour_factorised_values",
    "flavour_free_model",
    "flavour_symmetric",
    "operator_basis",
    "shift_gauge_sources",
    "singular_basis",
    "sterile_variants",
]

_MAX_GAMMAS = 4
_MARGIN = 4  # extra samples per class beyond the number of structures
_FLAVOUR_SALT = 1000  # sample salt offset per flavour degree (degree 0: the salts without flavour)
_PREFIX = {-1: "Y", 0: "Q", 1: "N", 2: "K"}
_WA, _WB = S("a_"), S("b_")


class IncompleteBasisError(RuntimeError):
    """The candidates of a class were exhausted before the exact number of structures was reached."""


class SplitCountError(RuntimeError):
    """The other direction of the certification of :func:`all_order_basis` (``exhaustive=True``): a candidate
    outside the span of the selected elements, i.e. the candidate pool has more independent structures than the
    split count of :func:`hepkit_renorm.classes.split_structure_counts` (the counter undercounts)."""


# ---------------------------------------------------------------------------------------------- basis objects
@dataclass(frozen=True)
class BasisElement:
    """One basis monomial.

    ``name``: deterministic, ``"<prefix><k>[<fields>]"`` (prefix ``Q``, ``N``, ``K``, ``Y`` for ghost number 0, 1,
    2, -1; ``E`` for evanescent operators); ``functional``: the local functional (gauge sources shifted to
    ``rhotilde``); ``leg_class``: the class it was generated in; ``classes``: the classes it lives in (with the
    conjugate class for hermitian elements); ``degree``: number of derivatives (``-1`` for an operator with parts
    of several degrees, e.g. ``P(K) - K``); ``kind``: ``"monomial"``,
    ``"hermitian+"`` (``M + M^dagger``), ``"hermitian-"`` (``i (M - M^dagger)``), ``"continued"``,
    ``"evanescent"``; ``origin``: the generating monomial (or the operator it was derived from) in readable form;
    ``flavour``: the flavour structure of the coefficient (module docstring; ``None`` without flavour matrices).
    """

    name: str
    functional: LocalFunctional
    leg_class: tuple[str, ...]
    classes: tuple[tuple[str, ...], ...]
    degree: int
    kind: str
    origin: str
    flavour: Structure | None = None


@dataclass
class OperatorBasis:
    """An independent set of local functionals of one ghost number, with the fingerprint layout that certifies
    its independence.

    ``classes``: the leg classes (:class:`~hepkit_renorm.classes.LegClass`) it covers; ``layout``: ``(class,
    samples)`` of the rows used to select the elements (dimension ``dimension``); ``hermitian``: real basis of
    hermitian monomials (``True``) or a complex basis (``False``); ``order``: the loop order that bounds the flavour
    structures (module docstring; irrelevant without flavour).
    """

    model: Model
    ghost_number: int
    bound: Fraction
    hermitian: bool
    elements: list[BasisElement]
    classes: list[LegClass]
    layout: tuple[tuple[tuple[str, ...], int], ...]
    dimension: int = 4
    order: int = 1
    _matrices: dict = field(default_factory=dict, init=False, repr=False, compare=False)

    def __len__(self) -> int:
        return len(self.elements)

    def __iter__(self) -> Iterator[BasisElement]:
        return iter(self.elements)

    def __getitem__(self, k: int) -> BasisElement:
        return self.elements[k]

    @property
    def names(self) -> list[str]:
        return [e.name for e in self.elements]

    @property
    def functionals(self) -> list[LocalFunctional]:
        return [e.functional for e in self.elements]

    def index(self, name: str) -> int:
        return self.names.index(name)

    def by_class(self) -> dict[tuple[str, ...], list[BasisElement]]:
        """Elements grouped by the class they were generated in."""
        out: dict[tuple[str, ...], list[BasisElement]] = {}
        for e in self.elements:
            out.setdefault(e.leg_class, []).append(e)
        return out

    def counts(self) -> dict[tuple[str, ...], int]:
        """Number of elements living in each class (conjugate classes counted for hermitian elements)."""
        out: dict[tuple[str, ...], int] = {}
        for e in self.elements:
            for c in e.classes:
                out[c] = out.get(c, 0) + 1
        return out

    def matrix(
        self, fingerprinter: Fingerprinter, functionals: Sequence[LocalFunctional] | None = None, salt: int = 0
    ) -> FingerprintMatrix:
        """Fingerprints of the basis (or of other ``functionals``) on the rows of :attr:`layout` (the basis's own
        matrix is computed once per fingerprinter and salt)."""
        if functionals is not None:
            return flavour_factorised_matrix(fingerprinter, list(functionals), self.layout, salt)
        key = (id(fingerprinter), salt)
        if key not in self._matrices or self._matrices[key][0] is not fingerprinter:
            matrix = flavour_factorised_matrix(fingerprinter, self.functionals, self.layout, salt)
            self._matrices[key] = (fingerprinter, matrix)
        return self._matrices[key][1]

    def coordinates(
        self,
        functionals: Sequence[LocalFunctional],
        fingerprinter: Fingerprinter | None = None,
    ) -> np.ndarray:
        """Coordinates ``c`` (shape ``(len(functionals), len(self))``, over the fingerprinter's prime field) with
        ``F_k = sum_alpha c[k, alpha] Q_alpha``, compared on every class of the basis. Classes with an antighost or
        an auxiliary field are not compared (gauge sources enter as ``rhotilde``). Raises
        :class:`~hepkit_renorm.linalg.InconsistentSystemError` if a functional is not in the span, also when it
        has a component in a class that the basis does not cover."""
        fp = fingerprinter or Fingerprinter(self.model, dimension=self.dimension)
        base = self.matrix(fp).values
        rhs = self.matrix(fp, functionals).values
        known = {c for c, _ in self.layout}
        for k, f in enumerate(functionals):
            for cls in external_classes(self.model, f):
                if cls not in known and not fp.vanishes(LocalFunctional.integrate(_restrict(f, cls))):
                    raise linalg.InconsistentSystemError([k])
        return linalg.solve(base, rhs, fp.field).T

    def contains(self, functionals: Sequence[LocalFunctional], fingerprinter: Fingerprinter | None = None) -> bool:
        """True if every functional lies in the span of the basis (:meth:`coordinates` succeeds)."""
        try:
            self.coordinates(functionals, fingerprinter)
        except linalg.InconsistentSystemError:
            return False
        return True


def flavour_factorised_matrix(
    fp: Fingerprinter,
    functionals: Sequence[LocalFunctional],
    layout: Sequence[tuple[tuple[str, ...], int]],
    salt: int = 0,
) -> FingerprintMatrix:
    """``fp.matrix(functionals, layout=layout, salt=salt)``, computed with :func:`flavour_factorised_values` (equal
    rests fingerprinted once per class). Exactly equal to ``fp.matrix``; without flavour matrices it is
    ``fp.matrix``."""
    if not fp.model.flavour_matrices:
        return fp.matrix(functionals, layout=layout, salt=salt)
    blocks = []
    for cls, n in layout:
        smp, cache = fp.samples(cls, n, salt), {}
        cols = [flavour_factorised_values(fp, f, smp, cache) for f in functionals]
        blocks.append(np.stack(cols, axis=1) if cols else np.zeros((n, 0), dtype=np.int64))
    values = np.concatenate(blocks, axis=0) if blocks else np.zeros((0, len(functionals)), dtype=np.int64)
    return FingerprintMatrix(fp.field, tuple((tuple(c), int(n)) for c, n in layout), values)


def flavour_factorised_values(
    fp: Fingerprinter, functional: LocalFunctional, samples: Samples, cache: dict[str, np.ndarray] | None = None
) -> np.ndarray:
    """``fp.functional(functional, samples)``, with flavour factored out where it is a number per sample: on a class
    without flavour legs every term is ``(product of traces) x (flavour-free rest)``
    (:func:`~hepkit_renorm.flavour.split_flavour`), its fingerprint the trace values
    (:func:`~hepkit_renorm.flavour.structure_values`, ``N_f`` per identity loop) times the fingerprint of the rest.
    ``cache`` (one per samples object) keeps the fingerprints of the rests, so that the trace copies of one operator
    are evaluated once. Exactly equal to ``fp.functional`` (which is used on the other classes, and without
    flavour matrices); much faster, because the engine contracts the flavour indices of a trace late."""
    model = fp.model
    cls = tuple(leg.field for leg in samples.legs)
    if not model.flavour_matrices or flavour_multiplets(model, cls) != ((), ()):
        return fp.functional(functional, samples)
    cache = {} if cache is None else cache
    algebra, p = FlavourAlgebra(model), fp.field.p
    piece = _restrict(functional, cls)
    total = np.zeros(samples.n, dtype=object)
    for flav, rest in split_flavour(piece.expr) if not piece.is_zero() else ():
        st, loops = algebra.structure(flav, [], [])
        key = rest.to_canonical_string()
        if key not in cache:
            cache[key] = fp.functional(LocalFunctional(model.fields, rest), samples).astype(object)
        trace = structure_values(algebra, fp, st, samples, [], []).astype(object) * pow(model.generations, loops, p)
        total = (total + trace % p * cache[key]) % p
    return total.astype(np.int64)


def external_classes(model: Model, functional: LocalFunctional) -> list[tuple[str, ...]]:
    """The leg classes of a functional without antighost and auxiliary legs (the classes that fingerprints
    compare; module docstring)."""
    return [c for c in functional.leg_classes() if not any(model.fields[n].kind in EXCLUDED_KINDS for n in c)]


def _restrict(functional: LocalFunctional, cls: tuple[str, ...]) -> Density:
    key = sorted(cls)
    return Density.from_monomials(functional.fields, [m for m in functional.monomials() if sorted(m.fields()) == key])


# ---------------------------------------------------------------------------------------------- shifted sources
def shift_gauge_sources(model: Model, functional: LocalFunctional) -> LocalFunctional:
    """``F[rho -> rhotilde]`` with ``rhotilde^mu_a = rho^mu_a + d^mu omegabar_a`` (report eq:rhotilde) for the
    gauge source of every factor that has an antighost: ``exp(delta) F`` with the even derivation ``delta rho =
    d omegabar`` (polynomial: the series terminates)."""
    images = {}
    for name in model.factors:
        rho = model.fields[name].source
        agh = f"agh_{name}"
        if rho is None or agh not in model.fields:
            continue
        labels = model.slot_labels(rho)
        mu, adj = labels[0], labels[1:]
        images[rho] = FieldImage(labels, Density.monomial(model.fields, 1, Occurrence(agh, tuple(adj), (mu,))))
    delta = Derivation(0, images)
    total, term, k = functional, functional, 1
    while True:
        term = LocalFunctional.integrate(delta(term).scale(Expression.num(1) / k))
        if term.is_zero():
            return total
        total = LocalFunctional.integrate(total + term)
        k += 1


# ---------------------------------------------------------------------------------------------- group tensors
def _set_partitions(items: Sequence, block: int) -> Iterator[list[tuple]]:
    """Partitions of ``items`` into blocks of size ``block`` (each block in increasing position order)."""
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for others in itertools.combinations(range(len(rest)), block - 1):
        blk = (first,) + tuple(rest[i] for i in others)
        remaining = [x for i, x in enumerate(rest) if i not in others]
        for tail in _set_partitions(remaining, block):
            yield [blk] + tail


def _group_tensors(factor: GaugeFactor, slots: Sequence[tuple[Expression, str]]) -> list[Expression]:
    """Spanning set of the invariant tensors of one SU(N) factor on the given slot labels (module docstring):
    adjoint slots as ``T^a_{ij}``, fundamental-type indices paired with antifundamental-type ones by ``delta``,
    ``epsf`` on the excess. Single traces ``T^a_{ii}`` (zero) are skipped."""
    if factor.abelian:
        return [Expression.num(1)]
    fund = factor.rep_space("F")
    heads = Expression.num(1)
    up: list[tuple[Expression, int | None]] = []  # fundamental-type index, owning generator
    down: list[tuple[Expression, int | None]] = []  # antifundamental-type index, owning generator
    for k, (lab, rep) in enumerate(slots):
        if rep == "A":
            i, j = tn.fresh(fund), tn.fresh(fund)
            heads = heads * tn.T(lab, i, j)
            up.append((i, k))
            down.append((j, k))
        elif rep == "F":
            up.append((lab, None))
        elif rep == "Fbar":
            down.append((lab, None))
        else:
            raise ValueError(f"unsupported representation {rep!r} of {factor.name}")
    excess = len(up) - len(down)
    n = factor.n
    if excess % n:
        return []
    side, other = (up, down) if excess >= 0 else (down, up)
    n_eps = abs(excess) // n
    out = []
    for chosen in itertools.combinations(range(len(side)), n_eps * n):
        eps_part = [side[i] for i in chosen]
        rest = [x for i, x in enumerate(side) if i not in chosen]
        for blocks in _set_partitions(eps_part, n):
            eps = Expression.num(1)
            for blk in blocks:
                eps = eps * tn.epsf(*[x[0] for x in blk])
            for perm in itertools.permutations(other):
                if any(a[1] is not None and a[1] == b[1] for a, b in zip(rest, perm)):
                    continue  # Tr T^a = 0
                deltas = Expression.num(1)
                for a, b in zip(rest, perm):
                    deltas = deltas * tn.delta(a[0], b[0])
                out.append(tn.absorb(heads * eps * deltas))
    return out


# ---------------------------------------------------------------------------------------------- Lorentz structures
@dataclass(frozen=True)
class _Line:
    row: Expression  # spinor label of the row spinor
    col: Expression  # spinor label of the column spinor
    row_projector: Expression  # head applied to the right of the row spinor
    col_projector: Expression  # head applied to the left of the column spinor


def _spinor_side(model: Model, name: str, sterile: bool = False) -> tuple[str, Expression] | None:
    """``("row" | "col", projector head)`` of the spinor slot of a field or source (physical chirality; with
    ``sterile`` the opposite one, the sterile partner ``chi`` of a fermion leg)."""
    fi = model.fields[name]
    if not any(s.space.kind == "spinor" for s in fi.slots):
        return None
    base = model.fields[fi.source_of] if fi.is_source else fi
    if base.chirality not in ("L", "R"):
        raise NotImplementedError(f"fermion {base.name!r} without a definite chirality")
    chir = base.chirality if base.kind == "fermion" else {"L": "R", "R": "L"}[base.chirality]
    if sterile:
        chir = {"L": "R", "R": "L"}[chir]
    head = tn.PL if chir == "L" else tn.PR
    is_row = (base.kind == "fermion") if fi.is_source else (fi.kind == "fermion_bar")
    return ("row" if is_row else "col"), head


def _matchings(labels: Sequence) -> Iterator[list[tuple]]:
    if not labels:
        yield []
        return
    first, rest = labels[0], labels[1:]
    for k in range(len(rest)):
        for tail in _matchings(rest[:k] + rest[k + 1 :]):
            yield [(first, rest[k])] + tail


def _contractions(rest: Sequence[tuple[Expression, str]], hats: bool) -> Iterator[Expression]:
    """``gbar`` matchings of ``rest``, and ``eps`` on four of them times matchings of the others; with ``hats``
    a pair of two derivative labels may be contracted by ``ghat`` instead."""
    if len(rest) % 2:
        return
    options = [(None, list(rest))]
    if len(rest) >= 4:
        for quad in itertools.combinations(range(len(rest)), 4):
            options.append((tn.eps(*[rest[i][0] for i in quad]), [x for i, x in enumerate(rest) if i not in quad]))
    for eps, others in options:
        for match in _matchings(others):
            choices = []
            for a, b in match:
                metrics = [tn.gbar(a[0], b[0])]
                if hats and a[1] == "der" and b[1] == "der":
                    metrics.append(tn.ghat(a[0], b[0]))
                choices.append(metrics)
            for picked in itertools.product(*choices):
                c = Expression.num(1) if eps is None else eps
                for x in picked:
                    c = c * x
                yield c


def _strings(pool: Sequence[tuple[Expression, str]], n_lines: int) -> Iterator[tuple[tuple, ...]]:
    """Ordered disjoint tuples of pool entries, one per line, each of length ``<= _MAX_GAMMAS``."""
    if n_lines == 0:
        yield ()
        return
    for length in range(min(len(pool), _MAX_GAMMAS) + 1):
        for chosen in itertools.permutations(range(len(pool)), length):
            rest = [x for i, x in enumerate(pool) if i not in chosen]
            for tail in _strings(rest, n_lines - 1):
                yield (tuple(pool[i] for i in chosen),) + tail


def _lorentz_structures(
    pool: Sequence[tuple[Expression, str]],
    lines: Sequence[_Line],
    hats: bool,
) -> Iterator[Expression]:
    """Lorentz / Dirac structures on the pool labels (module docstring)."""
    for n_internal in range(3 if len(lines) >= 2 else 1):
        internal = []
        for _ in range(n_internal):
            x, y = tn.fresh(tn.LORENTZ), tn.fresh(tn.LORENTZ)
            internal.append((x, y))
        ext = list(pool) + [(x, "int") for pair in internal for x in pair]
        for strings in _strings(ext, len(lines)):
            used = {x[0].to_canonical_string(): k for k, s in enumerate(strings) for x in s}
            ok = all(
                x.to_canonical_string() in used
                and y.to_canonical_string() in used
                and used[x.to_canonical_string()] != used[y.to_canonical_string()]
                for x, y in internal
            )
            if not ok:
                continue
            for dirac in _dirac_products(strings, lines, hats):
                coeff = dirac
                for x, y in internal:
                    coeff = coeff * tn.gbar(x, y)
                rest = [e for e in pool if e[0].to_canonical_string() not in used]
                for c in _contractions(rest, hats):
                    yield coeff * c


def _dirac_products(strings: Sequence[tuple], lines: Sequence[_Line], hats: bool) -> Iterator[Expression]:
    per_line = []
    for s, line in zip(strings, lines):
        variants = []
        heads = [[tn.gammabar] + ([tn.gammahat] if hats and kind == "der" else []) for _, kind in s]
        for picked in itertools.product(*heads):
            u = [tn.fresh(tn.SPINOR) for _ in range(len(s) + 1)]
            e = line.row_projector(line.row, u[0])
            for k, (head, (lab, _)) in enumerate(zip(picked, s)):
                e = e * head(lab, u[k], u[k + 1])
            variants.append(e * line.col_projector(u[-1], line.col))
        per_line.append(variants)
    for picked in itertools.product(*per_line):
        out = Expression.num(1)
        for x in picked:
            out = out * x
        yield out


# ---------------------------------------------------------------------------------------------- flavour structures
class FlavourStructures:
    """The flavour structures that a coefficient may carry at loop order ``order`` (module docstring, 'Flavour').

    ``model``; ``order``: the loop order ``l``; ``fingerprinter``: the 4D fingerprinter whose random flavour vectors
    and matrices decide the independence of the structures. Without flavour matrices (:attr:`active` false) every
    class has exactly the trivial structure and nothing is computed. ``weights``: the loop weight of every flavour
    matrix, derived from ``S_0`` (:class:`~hepkit_renorm.parametric.ParameterSpace`).
    """

    def __init__(self, model: Model, order: int = 1, fingerprinter: Fingerprinter | None = None) -> None:
        if order < 0:
            raise ValueError("the loop order must be non-negative")
        self.model, self.order = model, order
        self.active = bool(model.flavour_matrices)
        self._cache: dict[tuple, dict[int, list[Structure]]] = {}
        if not self.active:
            return
        self.algebra = FlavourAlgebra(model)
        self.space = ParameterSpace(model, BRST(model).action)
        self.weights = dict(self.space.matrix_weights)
        if any(w <= 0 for w in self.weights.values()):
            raise GradingError(f"flavour matrices of non-positive loop weight {self.weights}: no degree bound")
        self.fingerprinter = fingerprinter or Fingerprinter(model)

    def weight(self, structure: Structure) -> Fraction:
        """The loop weight of a structure: the sum of the weights of its letters."""
        words = [w for _, w, _ in structure.chains] + list(structure.traces)
        return sum((self.weights[name] for w in words for name, _ in w), Fraction(0))

    def grade(self, functional: LocalFunctional) -> Fraction:
        """The grade of a flavour-free functional (:meth:`~hepkit_renorm.parametric.ParameterSpace.grade`)."""
        return self.space.grade(functional)[0] if self.active else Fraction(0)

    def by_degree(self, fields: Sequence[str], grade: Fraction | int) -> dict[int, list[Structure]]:
        """``{degree: independent structures}`` for a part of grade ``grade`` of the class ``fields`` (canonical
        order): structures from the class's start to its end multiplets with at most ``order`` traces and weight
        ``<= 2 order - grade``, each degree reduced to its lexicographically first independent subset (exact rank of
        :func:`~hepkit_renorm.flavour.structure_values` on random samples of the class). ``fields = ()``: the trace
        structures (products of at most ``order`` traces). Degrees without a structure are omitted; without
        flavour: ``{0: [Structure(())]}``."""
        if not self.active:
            return {0: [Structure(())]}
        fields = tuple(fields)
        key = (fields, Fraction(grade))
        if key in self._cache:
            return self._cache[key]
        bound = 2 * self.order - Fraction(grade)
        starts, ends = flavour_multiplets(self.model, fields)
        out: dict[int, list[Structure]] = {}
        k = 0
        while k * min(self.weights.values()) <= bound:
            found = [st for st in self.algebra.structures(starts, ends, k, self.order) if self.weight(st) <= bound]
            if found:
                out[k] = self._independent(fields, found, salt=k)
            k += 1
        self._cache[key] = out
        return out

    def count(self, fields: Sequence[str], grade: Fraction | int) -> int:
        """The number of independent structures of all degrees (:meth:`by_degree`)."""
        return sum(len(v) for v in self.by_degree(fields, grade).values())

    def _independent(self, fields: tuple[str, ...], structures: list[Structure], salt: int) -> list[Structure]:
        fp = self.fingerprinter
        if not fields:  # trace structures only: the samples of any leg carry the matrices
            fields = (next(n for n in self.model.fields if flavour_role(self.model, n) is None),)
        samples = fp.samples(fields, len(structures) + _MARGIN, salt=_FLAVOUR_SALT * (salt + 1) + 7)
        roles = [flavour_role(self.model, leg.field) for leg in samples.legs]
        starts = [samples.flavours[j] for j, r in enumerate(roles) if r == "start"]
        ends = [samples.flavours[j] for j, r in enumerate(roles) if r == "end"]
        columns = [structure_values(self.algebra, fp, st, samples, starts, ends) for st in structures]
        pivots = linalg.independent_columns(np.stack(columns, axis=1), fp.field)
        return [structures[k] for k in pivots]

    def expression(self, structure: Structure, starts: Sequence[Expression], ends: Sequence[Expression]) -> Expression:
        """The tensor of a structure on the given flavour labels (``1`` without flavour)."""
        if not self.active:
            return Expression.num(1)
        return self.algebra.expression(structure, starts, ends)

    def attach(self, monomial: Monomial, structure: Structure) -> Monomial:
        """A flavour-free candidate (open flavour labels on its occurrences) times the tensor of ``structure`` on
        the flavour labels of the start and end occurrences, in occurrence order (unchanged without flavour)."""
        if not self.active:
            return monomial
        roles = [(flavour_role(self.model, o.field), o.slots) for o in monomial.occurrences]
        starts = [lab[-1] for r, lab in roles if r == "start"]
        ends = [lab[-1] for r, lab in roles if r == "end"]
        return Monomial(monomial.coefficient * self.expression(structure, starts, ends), monomial.occurrences)

    def element_flavour(self, structure: Structure) -> Structure | None:
        """The structure recorded on a basis element (``None`` without flavour)."""
        return structure if self.active else None


def _flavour_suffix(structure: Structure | None) -> str:
    return f"{{{structure}}}" if structure is not None and structure.degree else ""


# ---------------------------------------------------------------------------------------------- candidates
def _ibp_field(model: Model, legs: Sequence[str]) -> str:
    """The field kept free of derivatives: largest ghost number, first in canonical order."""
    return max(legs, key=lambda n: (model.fields[n].ghost_number, -model.fields.order(n)))


def _derivative_counts(legs: Sequence[str], degree: int, free: str) -> Iterator[tuple[int, ...]]:
    """Derivatives per occurrence: non-increasing within identical fields, one occurrence of ``free`` without."""
    groups: list[tuple[str, int]] = []
    for name in legs:
        if groups and groups[-1][0] == name:
            groups[-1] = (name, groups[-1][1] + 1)
        else:
            groups.append((name, 1))

    def tuples(m: int, total: int, largest: int) -> Iterator[tuple[int, ...]]:
        if m == 0:
            if total == 0:
                yield ()
            return
        for first in range(min(total, largest), -1, -1):
            for rest in tuples(m - 1, total - first, first):
                yield (first,) + rest

    def rec(k: int, budget: int) -> Iterator[tuple[int, ...]]:
        if k == len(groups):
            if budget == 0:
                yield ()
            return
        name, m = groups[k]
        for used in range(budget + 1):
            for t in tuples(m, used, used):
                if name == free and t[-1] != 0:
                    continue
                for rest in rec(k + 1, budget - used):
                    yield t + rest

    yield from rec(0, degree)


def sterile_variants(model: Model, legs: Sequence[str]) -> list[tuple[str, ...]]:
    """The one-sterile variants of a class: one tuple ``(f,)`` per fermion leg ``f`` (not a source) of ``legs``, in
    leg order (``general/m_basis.md`` 1.3 item 8: a ghost-number-1 insertion has at most one sterile leg)."""
    out = []
    for name in dict.fromkeys(legs):
        fi = model.fields[name]
        if not fi.is_source and any(s.space.kind == "spinor" for s in fi.slots):
            out.append((name,))
    return out


def candidates(
    model: Model,
    legs: Sequence[str],
    degree: int,
    *,
    hats: bool = False,
    hatted_fields: bool = False,
    sterile: bool | Sequence[str] = (),
) -> Iterator[Monomial]:
    """Overcomplete candidate monomials of the class ``legs`` (canonical order) with ``degree`` derivatives
    (module docstring), four-dimensional unless ``hats``: then derivative pairs may be contracted by ``ghat`` and
    derivative labels may carry ``gammahat``; ``hatted_fields`` also allows ``ghat`` and ``gammahat`` on field labels
    (complete d-dimensional basis). Deterministic order. With flavour the candidates are flavour free: the flavour
    labels of the occurrences are open (attach a structure with :meth:`FlavourStructures.attach`).

    ``sterile``: the fermion legs (field names of ``legs``, not sources) whose spinor end carries the opposite
    chirality, the sterile partner ``chi`` (``Delta_1``-type structures ``c chibar Gammahat psi``; scout_delta F1);
    ``True``: the physical candidates followed by those of every one-sterile variant (:func:`sterile_variants`)."""
    if sterile is True:
        for variant in [()] + sterile_variants(model, legs):
            yield from candidates(model, legs, degree, hats=hats, hatted_fields=hatted_fields, sterile=variant)
        return
    flipped = set(sterile or ())
    if not flipped <= set(legs) or any(model.fields[n].is_source for n in flipped):
        raise ValueError(f"sterile legs {sorted(flipped)} are not fermion legs of {list(legs)}")
    legs = list(legs)
    free = _ibp_field(model, legs)
    for counts in _derivative_counts(legs, degree, free):
        occs, pool, rows, cols = [], [], [], []
        group_slots: dict[str, list[tuple[Expression, str]]] = {f: [] for f in model.factors}
        for name, nder in zip(legs, counts):
            fi = model.fields[name]
            slots = []
            for s in fi.slots:
                lab = tn.fresh(s.space)
                slots.append(lab)
                if s.space.kind == "lorentz":
                    pool.append((lab, "der" if hatted_fields else "field"))
                elif s.space.kind == "spinor":
                    side, head = _spinor_side(model, name, name in flipped)
                    (rows if side == "row" else cols).append((lab, head))
                elif s.factor is not None:
                    group_slots[s.factor].append((lab, s.rep))
            ders = tuple(tn.fresh(tn.LORENTZ) for _ in range(nder))
            pool += [(mu, "der") for mu in ders]
            occs.append(Occurrence(name, tuple(slots), ders))
        if len(rows) != len(cols):
            continue
        groups = [
            _group_tensors(model.factors[f], group_slots[f])
            for f in model.factors
            if group_slots[f] or not model.factors[f].abelian
        ]
        if any(not g for g in groups):
            continue
        for perm in itertools.permutations(cols):
            lines = [_Line(r[0], c[0], r[1], c[1]) for r, c in zip(rows, perm)]
            for lorentz in _lorentz_structures(pool, lines, hats):
                if hats and not tn.is_evanescent(lorentz):
                    continue
                for combo in itertools.product(*groups):
                    coeff = lorentz
                    for g in combo:
                        coeff = coeff * g
                    yield Monomial(coeff, tuple(occs))


# ---------------------------------------------------------------------------------------------- reduction
class Reducer:
    """Greedy exact selection of independent columns on fixed rows: ``(fingerprinter, samples)`` per row block;
    a column is kept when it raises the rank (:func:`linalg.rank`)."""

    def __init__(self, blocks: Sequence[tuple[Fingerprinter, Samples]]) -> None:
        self.blocks = list(blocks)
        self.columns: list[np.ndarray] = []
        self.field = self.blocks[0][0].field
        self._caches: list[dict[str, np.ndarray]] = [{} for _ in self.blocks]

    def vector(self, functional: LocalFunctional) -> np.ndarray:
        return np.concatenate(
            [flavour_factorised_values(fp, functional, s, c) for (fp, s), c in zip(self.blocks, self._caches)]
        )

    def offer(self, functional: LocalFunctional) -> bool:
        v = self.vector(functional)
        if not np.any(v):
            return False
        trial = np.stack(self.columns + [v], axis=1)
        if linalg.rank(trial, self.field) == len(self.columns) + 1:
            self.columns.append(v)
            return True
        return False


class _Selection:
    """The greedy exact selection of one unit of classes and one momentum degree (module docstring): ``count``
    flavour-free structures times the independent flavour structures of every degree (``structures``), one
    :class:`Reducer` per flavour degree.

    Without flavour this is the stage A loop over the candidates. With flavour the tensor product is used. Stage 1:
    the candidates are reduced with one reference structure ``w0`` (self-conjugate if the class has one, so that the
    hermitian combinations behave as without flavour) on the stage A rows until ``count`` elements are found.
    Stage 2: the accepted candidates times every structure, which span the unit, are offered to the reducers of the
    flavour degrees; the remaining candidates are offered only if that does not complete every degree (a fallback,
    never needed in the tested models). Fingerprints are taken with :func:`flavour_factorised_values` (the trace
    copies of a candidate share one evaluation)."""

    def __init__(
        self,
        model: Model,
        flavour: FlavourStructures,
        fp: Fingerprinter,
        unit: tuple[tuple[str, ...], ...],
        degree: int,
        hermitian: bool,
        count: int,
        structures: dict[int, list[Structure]],
    ) -> None:
        self.model, self.flavour, self.fp, self.unit, self.degree = model, flavour, fp, unit, degree
        self.hermitian, self.count, self.structures = hermitian, count, structures
        self.targets = {k: count * len(ws) for k, ws in structures.items()}
        self.reducers = {
            k: Reducer([(fp, fp.samples(c, t + _MARGIN, salt=degree + _FLAVOUR_SALT * k)) for c in unit])
            for k, t in self.targets.items()
        }
        self.found: dict[int, list[BasisElement]] = {k: [] for k in structures}
        self.seen: set[str] = set()

    def complete(self) -> bool:
        return all(len(self.found[k]) == self.targets[k] for k in self.structures)

    def offer(self, mono: Monomial, k: int, w: Structure) -> int:
        """Offer ``mono x w`` (both hermitian combinations for a hermitian basis); the number of elements kept."""
        if len(self.found[k]) == self.targets[k]:
            return 0
        f = LocalFunctional.integrate(Density.from_monomials(self.model.fields, [self.flavour.attach(mono, w)]))
        key = f.expr.to_canonical_string()
        if f.is_zero() or key in self.seen:
            return 0
        self.seen.update((key, (-f).expr.to_canonical_string()))
        kept = 0
        for kind, g in _hermitian_pair(f) if self.hermitian else [("monomial", f)]:
            if not g.is_zero() and self.reducers[k].offer(g):
                self.found[k].append(
                    BasisElement(
                        "", g, self.unit[0], self.unit, self.degree, kind, str(f.expr), self.flavour.element_flavour(w)
                    )
                )
                kept += 1
        return kept

    def _offer_all(self, mono: Monomial) -> None:
        for k, ws in self.structures.items():
            for w in ws:
                self.offer(mono, k, w)

    def _reference_candidates(self, pool: Iterator[Monomial]) -> list[Monomial]:
        """Stage 1: the candidates that are independent with the reference structure, on the stage A rows."""
        self_conjugate = [w for ws in self.structures.values() for w in ws if w.conjugate() == w]
        w0 = self_conjugate[0] if self_conjugate else next(iter(self.structures.values()))[0]
        reducer = Reducer([(self.fp, self.fp.samples(c, self.count + _MARGIN, salt=self.degree)) for c in self.unit])
        rests, kept, seen = [], 0, set()
        for mono in pool:
            f = LocalFunctional.integrate(Density.from_monomials(self.model.fields, [self.flavour.attach(mono, w0)]))
            key = f.expr.to_canonical_string()
            if f.is_zero() or key in seen:
                continue
            seen.update((key, (-f).expr.to_canonical_string()))
            n = sum(
                1
                for _, g in (_hermitian_pair(f) if self.hermitian else [("monomial", f)])
                if not g.is_zero() and reducer.offer(g)
            )
            if n:
                rests.append(mono)
                kept += n
                if kept == self.count:
                    break
        return rests

    def run(self, pool: Iterable[Monomial]) -> None:
        pool = iter(pool)
        if self.flavour.active:
            for mono in self._reference_candidates(pool):
                self._offer_all(mono)
        for mono in pool if not self.complete() else ():
            self._offer_all(mono)
            if self.complete():
                break
        lead = self.unit[0]
        for k in self.structures:
            if len(self.found[k]) != self.targets[k]:
                raise IncompleteBasisError(
                    f"class {lead}, degree {self.degree}, flavour degree {k}: "
                    f"{len(self.found[k])} of {self.targets[k]} structures"
                )

    def elements(self) -> list[BasisElement]:
        return [e for k in self.structures for e in self.found[k]]


def _hermitian_pair(f: LocalFunctional) -> list[tuple[str, LocalFunctional]]:
    """``(M + M^dagger)/2`` and ``i (M - M^dagger)/2`` (``M`` itself for a hermitian ``M``)."""
    conj = f.conjugate()
    half = Expression.num(1) / 2
    plus = LocalFunctional.integrate((f + conj).scale(half))
    minus = LocalFunctional.integrate((f - conj).scale(tn.I * half))
    return [("hermitian+", plus), ("hermitian-", minus)]


def operator_basis(
    model: Model,
    ghost_number: int,
    *,
    bound: Fraction | int | None = None,
    hermitian: bool | None = None,
    classes: Iterable[Sequence[str]] | None = None,
    fingerprinter: Fingerprinter | None = None,
    order: int = 1,
) -> OperatorBasis:
    """The basis of local monomials of ghost number ``ghost_number`` and dimension ``<= bound`` (default
    :func:`~hepkit_renorm.classes.dimension_bound`), four-dimensional, reduced exactly (module docstring).

    ``hermitian`` (default: ``ghost_number == 0``) gives hermitian monomials with real coefficients; otherwise a
    complex basis. ``classes`` restricts the leg classes (a hermitian basis adds the conjugate classes). The
    fingerprints use ``fingerprinter`` (default: dimension 4, default prime and seed). ``order``: the loop order
    that bounds the flavour structures (module docstring, 'Flavour'; no effect without flavour matrices). Raises
    :class:`IncompleteBasisError` if a class cannot be completed (a generator bug)."""
    hermitian = ghost_number == 0 if hermitian is None else hermitian
    bound = dimension_bound(model, ghost_number) if bound is None else Fraction(bound)
    fp = fingerprinter or Fingerprinter(model)
    flavour = FlavourStructures(model, order, fp)
    all_classes = {c.fields: c for c in leg_classes(model, ghost_number, bound=bound)}
    if classes is None:
        wanted = list(all_classes)
    else:
        wanted = [tuple(sorted(c, key=model.fields.order)) for c in classes]
        missing = [c for c in wanted if c not in all_classes]
        if missing:
            raise ValueError(f"not leg classes of ghost number {ghost_number}: {missing}")
    position = model.fields.order
    units: list[tuple[tuple[str, ...], ...]] = []
    seen: set[tuple[str, ...]] = set()
    for c in sorted(wanted, key=lambda c: (len(c), [position(x) for x in c])):
        if c in seen:
            continue
        unit = (c,)
        if hermitian:
            cbar = conjugate_fields(model, c)
            unit = tuple(sorted({c, cbar}, key=lambda x: [position(n) for n in x]))
        seen.update(unit)
        units.append(unit)
    elements: list[BasisElement] = []
    layout: list[tuple[tuple[str, ...], int]] = []
    prefix = _PREFIX.get(ghost_number, f"G{ghost_number}_")
    for unit in units:
        lead = unit[0]
        info = [all_classes[c] for c in unit]
        structures = flavour.by_degree(lead, 2 - len(lead))
        multiplicity = sum(len(ws) for ws in structures.values())
        layout += [(c, info[0].n_structures * multiplicity * len(unit) + _MARGIN) for c in unit]
        for degree in range(len(info[0].structures)):
            count = sum(c.structures[degree] for c in info) if hermitian else info[0].structures[degree]
            if count == 0 or not structures:
                continue
            selection = _Selection(model, flavour, fp, unit, degree, hermitian, count, structures)
            selection.run(candidates(model, lead, degree))
            elements += selection.elements()
    named = []
    for k, e in enumerate(elements, start=1):
        func = shift_gauge_sources(model, e.functional)
        named.append(
            BasisElement(
                f"{prefix}{k}[{' '.join(e.leg_class)}]{_flavour_suffix(e.flavour)}",
                func,
                e.leg_class,
                e.classes,
                e.degree,
                e.kind,
                e.origin,
                e.flavour,
            )
        )
    return OperatorBasis(
        model,
        ghost_number,
        bound,
        hermitian,
        named,
        [all_classes[c] for u in units for c in u],
        tuple(layout),
        fp.dimension,
        order,
    )


def counterterm_basis(model: Model, **kwargs) -> OperatorBasis:
    """``Q``: ghost number 0, dimension ``<= 4``, hermitian with real coefficients (report sec:Qbasis)."""
    return operator_basis(model, 0, **kwargs)


def breaking_basis(model: Model, **kwargs) -> OperatorBasis:
    """``N``: ghost number 1, dimension ``<= 5``, complex (report sec:Nbasis; complete in every class)."""
    kwargs.setdefault("hermitian", False)
    return operator_basis(model, 1, **kwargs)


# ---------------------------------------------------------------------------------------------- singular basis
def continuation(element: BasisElement) -> BasisElement:
    """The d-dimensional continuation of a four-dimensional basis element (report sec:evanescent): barred heads
    kept in monomials with spinor lines, ``gbar -> g`` in bosonic monomials."""
    f = element.functional
    fields = f.fields
    total = Density(fields)
    for m in f.monomials():
        spinor = any(s.space.kind == "spinor" for o in m.occurrences for s in fields[o.field].slots)
        coeff = m.coefficient if spinor else m.coefficient.replace(tn.gbar(_WA, _WB), tn.g(_WA, _WB))
        total = total + Density.from_monomials(fields, [Monomial(coeff, m.occurrences)])
    return BasisElement(
        element.name,
        LocalFunctional.integrate(total),
        element.leg_class,
        element.classes,
        element.degree,
        "continued",
        element.name,
        element.flavour,
    )


@dataclass
class SingularBasis:
    """The d-dimensional basis of singular counterterms: ``continued`` (the continuation of ``Q``) and
    ``evanescent`` (operators that vanish in four dimensions and can carry poles; module docstring), with the
    fingerprint layout in ``D = 6, 8`` that certifies the independence of the evanescent ones."""

    continued: list[BasisElement]
    evanescent: list[BasisElement]
    layout: tuple[tuple[tuple[str, ...], int], ...] = field(default=())

    @property
    def elements(self) -> list[BasisElement]:
        return self.continued + self.evanescent


def kinetic_invariants(model: Model) -> list[tuple[str, LocalFunctional]]:
    """The kinetic invariants of the classical action: ``-1/4 F^2`` per gauge factor and the scalar kinetic term
    per scalar multiplet (d-dimensional, as in the action)."""
    out = []
    for name, fac in model.factors.items():
        mu, nu = tn.fresh(tn.LORENTZ), tn.fresh(tn.LORENTZ)
        a = None if fac.abelian else tn.fresh(fac.adjoint_space())
        fs = field_strength(model, name, mu, nu, a)
        out.append((f"F2[{name}]", LocalFunctional.integrate((fs * fs).scale(Expression.num(-1) / 4))))
    kin = scalar_kinetic(model)
    for name in model.scalars:
        members = {n for n, fi in model.fields.items() if fi.multiplet == name and not fi.is_source}
        part = Density.from_monomials(model.fields, [m for m in kin.monomials() if members & set(m.fields())])
        if not part.is_zero():
            out.append((f"DS2[{name}]", LocalFunctional.integrate(part)))
    return out


def singular_basis(
    basis: OperatorBasis,
    *,
    hatted_fields: bool = False,
    dimensions: Sequence[int] = (6, 8),
    field_: PrimeField | None = None,
) -> SingularBasis:
    """The d-dimensional singular basis built on a four-dimensional ghost-number-0 basis (module docstring).

    Evanescent candidates: hatted-derivative monomials of every class of ``basis`` (``hatted_fields``: also
    hatted field components), then ``P(K) - K`` for the kinetic invariants; with flavour every candidate times each
    admissible flavour structure of ``basis.order`` (module docstring; trace structures for ``P(K) - K``); reduced
    by exact rank of fingerprints in ``dimensions`` jointly; names ``E<k>[<class>]`` (with the structure suffix).
    For a hermitian ``basis`` the hatted candidates enter as hermitian combinations (``P(K) - K`` is
    hermitian)."""
    model = basis.model
    simp = model.simplifier()
    fps = [Fingerprinter(model, field_, D) for D in dimensions]
    flavour = FlavourStructures(model, basis.order, Fingerprinter(model, field_))
    conts = [continuation(e) for e in basis.elements]
    cands: list[tuple[tuple[str, ...], int, str, LocalFunctional, Structure]] = []
    for cls in basis.classes:
        structures = [w for ws in flavour.by_degree(cls.fields, 2 - len(cls.fields)).values() for w in ws]
        for degree in range(len(cls.structures)):
            for mono in candidates(model, cls.fields, degree, hats=True, hatted_fields=hatted_fields):
                for w in structures:
                    f = LocalFunctional.integrate(Density.from_monomials(model.fields, [flavour.attach(mono, w)]))
                    if f.is_zero():
                        continue
                    for _, g in _hermitian_pair(f) if basis.hermitian else [("monomial", f)]:
                        if not g.is_zero():
                            cands.append((cls.fields, degree, str(f.expr), g, w))
    for name, k in kinetic_invariants(model):
        diff = LocalFunctional.integrate(k.physical(simp) - k)
        if not diff.is_zero():
            lead = min(external_classes(model, diff), key=lambda c: (len(c), [model.fields.order(x) for x in c]))
            for ws in flavour.by_degree(lead, flavour.grade(diff)).values():
                for w in ws:
                    trace = flavour.expression(w, (), ())
                    g = diff if w.degree == 0 else LocalFunctional.integrate(diff.scale(trace))
                    cands.append((lead, -1, f"P({name}) - {name}" + (f" x {w}" if w.degree else ""), g, w))
    classes = sorted(
        {c for cand in cands for c in external_classes(model, cand[3])},
        key=lambda c: [model.fields.order(x) for x in c],
    )
    per_class = {c: sum(1 for cand in cands if c in external_classes(model, cand[3])) + _MARGIN for c in classes}
    layout = tuple((c, per_class[c]) for c in classes)
    reducer = Reducer([(fp, fp.samples(c, n, salt=7)) for fp in fps for c, n in layout])
    found = []
    for cls, degree, origin, f, w in cands:
        if reducer.offer(f):
            st = flavour.element_flavour(w)
            found.append(
                BasisElement(
                    f"E{len(found) + 1}[{' '.join(cls)}]{_flavour_suffix(st)}",
                    f,
                    cls,
                    tuple(external_classes(model, f)),
                    degree,
                    "evanescent",
                    origin,
                    st,
                )
            )
    return SingularBasis(conts, found, layout)


# ---------------------------------------------------------------------------------------------- all-order basis
FORMS = ("b", "e")
"""Forms of an all-order basis element: ``b`` four-dimensional (barred representative), ``e`` hatted (every monomial
has a hatted object)."""

ALL_ORDER_DIMENSIONS = (8, 10)
"""Fingerprint dimensions of the hatted selection: a class has at most four vector objects, so its hatted structures
(at most four hatted vectors, ``gammahat`` products of degree ``<= 4``) are separated once ``D - 4 >= 4``; ``D = 10``
is the redundant check (``general/m_basis.md`` 6, MODEL_REPRESENTATION 1.7)."""

STERILE_MARK = "~s"
"""Suffix of a sterile leg in a stable name (``gh_G_Q~s_Qbar_e1``)."""


class NameCollisionError(ValueError):
    """Two elements of an all-order basis get the same stable name (``_``-joins of field names that collide, e.g.
    the classes ``(A, B, Bdag)`` and ``(A_B, Bdag)``), or a field name contains ``__``."""


@dataclass(frozen=True)
class AllOrderElement:
    """One element of an :class:`AllOrderBasis` (MODEL_REPRESENTATION 1.4, 2.1).

    ``name``: the stable name ``<class>_<form><n>``; ``digest``: 12 hex digits of a content digest (sha256 of exact
    fingerprints, :func:`element_digest`); ``functional``: the operator, flavour free (on the one-generation form of the
    model, :func:`flavour_free_model`; gauge sources as ``rhotilde``); ``leg_class``: the class it was generated in
    (canonical order; for a hermitian pair the first of the two classes); ``classes``: the classes it lives in;
    ``sterile``: its sterile legs (field names of ``leg_class``; ``()`` physical); ``form``: ``"b"`` / ``"e"``;
    ``degree``: momentum degree; ``kind``: ``"monomial"``, ``"hermitian+"`` (``(M + M^dagger)/2``) or
    ``"hermitian-"`` (``i (M - M^dagger)/2``); ``hermiticity``: ``"self"`` (a ghost-number-0 element of a
    self-conjugate class: hermitian coefficient matrix, components ``i <= j``), ``"pair"`` (ghost number 0, a class
    and its conjugate: real unconstrained coefficient matrix, all ``i, j``) or ``"complex"`` (ghost number ``!= 0``:
    complex coefficients, all ``i, j``); ``flavour_legs``: the legs with a flavour slot in the flavoured model, start
    legs (like ``fbar``) first, then end legs (like ``f``), each in leg order; ``origin``: the generating monomial."""

    name: str
    digest: str
    functional: LocalFunctional
    leg_class: tuple[str, ...]
    classes: tuple[tuple[str, ...], ...]
    sterile: tuple[str, ...]
    form: str
    degree: int
    kind: str
    hermiticity: str
    flavour_legs: tuple[str, ...]
    origin: str

    @property
    def four_dimensional(self) -> bool:
        return self.form == "b"

    @property
    def hatted(self) -> bool:
        return self.form == "e"

    @property
    def class_token(self) -> str:
        """The ``<class>`` part of the name: the fields joined by ``_``, a sterile leg marked by ``~s``."""
        return class_token(self.leg_class, self.sterile)


def class_token(fields: Sequence[str], sterile: Sequence[str] = ()) -> str:
    """``<class>`` of a stable name (MODEL_REPRESENTATION 2.1): the fields joined by ``_`` in canonical order, the
    sterile legs suffixed with :data:`STERILE_MARK`."""
    return "_".join(f + (STERILE_MARK if f in sterile else "") for f in fields)


_DIGEST_DIMENSION, _DIGEST_SAMPLES, _DIGEST_SALT, _DIGEST_SEED = 10, 3, 9091, 0
_DIGEST_PRIME_START, _DIGEST_SQUARES = 2**31 - 2**20, (-1, 2, 3, 5, 6, 7, 10)
_DIGEST_FINGERPRINTERS: dict[int, tuple] = {}


def _digest_fingerprinter(model: Model) -> Fingerprinter:
    """The fingerprinter of :func:`element_digest`, with its prime, seed and dimension fixed here (not the defaults
    of :mod:`hepkit_renorm.fingerprint`, which may change); cached per model object."""
    import weakref

    from .exact import find_prime

    hit = _DIGEST_FINGERPRINTERS.get(id(model))
    if hit is None or hit[0]() is not model:
        field_ = PrimeField(find_prime(_DIGEST_PRIME_START, squares=_DIGEST_SQUARES))
        hit = (weakref.ref(model), Fingerprinter(model, field_, _DIGEST_DIMENSION, seed=_DIGEST_SEED))
        _DIGEST_FINGERPRINTERS[id(model)] = hit
    return hit[1]


def element_digest(model: Model, functional: LocalFunctional) -> str:
    """12 hex digits of a content digest of a functional: the sha256 of its exact fingerprints on every class it
    lives in (antighost classes excluded), with every parameter of the fingerprints fixed in this module (``D = 10``,
    the first prime above ``2^31 - 2^20`` with the square roots of the default field, seed 0, three samples per class,
    salt 9091; :func:`_digest_fingerprinter`), so that a change of the fingerprinter's defaults does not renumber the
    stable names; a change of the sample generator itself does, and the golden manifest of the tests
    (``tests/data/all_order_manifest_sm_one_family.json``) catches it. Equal functionals have equal digests whatever
    their printed form; the canonical density string is not used because it is not canonical across a process's
    history (Symbolica's canonical relabelling of a symmetric head such as ``delta`` depends on the symbols
    registered before: the same element of ``gh_G Q src_Q`` was printed with the labels of a ``delta`` exchanged
    after other models had been built)."""
    import hashlib

    fp = _digest_fingerprinter(model)
    order = model.fields.order
    h = hashlib.sha256()
    for cls in sorted(external_classes(model, functional), key=lambda c: (len(c), [order(x) for x in c])):
        values = fp.functional(functional, fp.samples(cls, _DIGEST_SAMPLES, salt=_DIGEST_SALT))
        h.update(" ".join(cls).encode())
        h.update(np.asarray(values, dtype=np.int64).tobytes())
    return h.hexdigest()[:12]


def flavour_free_model(model: Model) -> Model:
    """The one-generation form of a model (no flavour slots, flavour matrices as scalar parameters): the model on
    which every operator of the all-order basis is written, so that names and digests do not depend on the number
    of generations. The model itself when it has one generation."""
    import dataclasses

    return model if model.generations == 1 else dataclasses.replace(model, generations=1)


def _flavour_legs(model: Model, fields: Sequence[str]) -> tuple[str, ...]:
    roles = [(flavour_role(model, n), n) for n in fields]
    return tuple(n for r, n in roles if r == "start") + tuple(n for r, n in roles if r == "end")


def all_order_classes(model: Model, ghost_number: int) -> list[tuple[tuple[str, ...], tuple[str, ...]]]:
    """``(class, sterile legs)`` of every leg class of ghost number ``g`` and dimension ``<= D_g`` with a non-zero
    split count (:func:`hepkit_renorm.classes.split_structure_counts`): the physical classes and, at ghost number 1,
    every one-sterile variant (no sterile leg at ghost number 0, at most one at ghost number 1, ``general/m_basis.md``
    1.3 item 8). Enumerated from the multisets of external fields (not from the four-dimensional classes), in the
    order of :func:`hepkit_renorm.classes.leg_classes`, physical before sterile."""
    return _class_list(model, ghost_number, every=False)


def _class_list(model: Model, ghost_number: int, *, every: bool) -> list[tuple[tuple[str, ...], tuple[str, ...]]]:
    """:func:`all_order_classes`; ``every``: also the multisets and variants with a zero split count (the classes
    that the exhaustive check of :func:`all_order_basis` must find empty)."""
    from .classes import _multisets, external_fields

    bound = dimension_bound(model, ghost_number)
    names = sorted(external_fields(model), key=model.fields.order)
    out = []
    for legs in _multisets(model, names, bound):
        if sum(model.fields[n].ghost_number for n in legs) == ghost_number:
            out += [(legs, v) for v in _class_variants(model, ghost_number, legs, every=every)]
    order = model.fields.order
    return sorted(out, key=lambda c: (len(c[0]), [order(n) for n in c[0]], len(c[1]), [order(n) for n in c[1]]))


_FLAVOURED: dict[int, tuple] = {}


def _flavoured_copy(model: Model) -> Model:
    """The two-generation copy of a one-generation model (cached per model object)."""
    import dataclasses
    import weakref

    hit = _FLAVOURED.get(id(model))
    if hit is None or hit[0]() is not model:
        hit = (weakref.ref(model), dataclasses.replace(model, generations=2))
        _FLAVOURED[id(model)] = hit
    return hit[1]


def flavour_symmetric(model: Model, legs: Sequence[str]) -> bool:
    """True if a class admits a flavour structure (:func:`hepkit_renorm.classes.flavour_admissible`) in the
    flavoured form of the model: the operator list of the all-order basis is the same for every number of
    generations, so a one-generation model is checked on its two-generation copy (this removes, e.g., the
    fermion-number violating ``L L`` classes of a neutral ``L``, which the flavour group ``U(N_f)`` forbids)."""
    from .classes import flavour_admissible

    if model.generations > 1:
        return flavour_admissible(model, legs)
    try:
        flavoured = _flavoured_copy(model)
    except ValueError as err:
        raise ValueError(
            f"model {model.name!r} has no flavoured form (a Yukawa coupling is not a matrix): {err}"
        ) from err
    return flavour_admissible(flavoured, legs)


def _class_variants(
    model: Model, ghost_number: int, legs: tuple[str, ...], *, every: bool = False
) -> list[tuple[str, ...]]:
    """The sterile variants (``()`` physical) of one class with a non-zero split count (``every``: all of them, for a
    class whose ``U(1)`` charges add up to zero: :func:`candidates` does not impose abelian charges, the counter's
    characters do)."""
    from math import floor

    from .classes import split_structure_counts

    if not flavour_symmetric(model, legs):
        return []
    for name, factor in model.factors.items():
        if factor.abelian and sum((model.fields[n].charges.get(name, Fraction(0)) for n in legs), Fraction(0)):
            return []
    bound = dimension_bound(model, ghost_number)
    max_degree = floor(bound - sum((model.fields[n].dimension for n in legs), Fraction(0)))
    variants = [()] + (sterile_variants(model, legs) if ghost_number == 1 else [])
    if every:
        return variants
    return [v for v in variants if any(a or b for a, b in split_structure_counts(model, legs, max_degree, sterile=v))]


@dataclass
class AllOrderBasis:
    """The all-order basis ``B_g`` of local operators of one ghost number (MODEL_REPRESENTATION 1, 1.7;
    ``general/m_basis.md``): every element of the four-dimensional subspace in its barred representative (form
    ``b``) and of the hatted subspace (form ``e``, every monomial with a hatted object), physical and (ghost number 1)
    one-sterile classes, flavour free with open flavour indices, stable names. Completeness is certified class by
    class: per (class, sterile legs, degree, form) the number of independent elements (exact rank of fingerprints)
    equals the split count of :func:`hepkit_renorm.classes.split_structure_counts`, an independent character count of
    the whole space; independent elements in a space of that dimension span it. With ``exhaustive`` the other
    direction is checked as well: no candidate of the (overcomplete) pool lies outside the span of the selected
    elements, so the pool rank equals the split count (:class:`SplitCountError` otherwise).

    ``model``: the model asked for (any number of generations); ``free``: its one-generation form, on which the
    functionals live (:func:`flavour_free_model`); ``targets``: ``{(class, sterile, degree): (four-dimensional,
    hatted)}`` summed over a hermitian pair (keyed by its first class); ``dimensions``: the fingerprint dimensions of
    the hatted selection; ``separation``: ``{(class, sterile, degree): {D: rank}}`` of the hatted elements in each
    fingerprint dimension of the selection and in ``D = 6``, recorded to show at which dimension the hatted
    structures of a class are separated (on every one-family Standard Model class already at ``D = 6``: the rank there
    equals the target); ``exhaustive``: whether the pool rank was checked (:func:`all_order_basis`)."""

    model: Model
    free: Model
    ghost_number: int
    hermitian: bool
    elements: list[AllOrderElement]
    targets: dict[tuple, tuple[int, int]]
    dimensions: tuple[int, ...]
    separation: dict[tuple, dict[int, int]] = field(default_factory=dict)
    exhaustive: bool = False

    def __len__(self) -> int:
        return len(self.elements)

    def __iter__(self) -> Iterator[AllOrderElement]:
        return iter(self.elements)

    def __getitem__(self, k: int) -> AllOrderElement:
        return self.elements[k]

    @property
    def names(self) -> list[str]:
        return [e.name for e in self.elements]

    def index(self, name: str) -> int:
        return self.names.index(name)

    @property
    def functionals(self) -> list[LocalFunctional]:
        return [e.functional for e in self.elements]

    @property
    def four_dimensional(self) -> tuple[bool, ...]:
        """Mask of the four-dimensional elements (``P`` is the restriction to them)."""
        return tuple(e.four_dimensional for e in self.elements)

    @property
    def hatted(self) -> tuple[bool, ...]:
        return tuple(e.hatted for e in self.elements)

    @property
    def sterile(self) -> tuple[bool, ...]:
        return tuple(bool(e.sterile) for e in self.elements)

    def stable_name(self, element: AllOrderElement | int) -> str:
        return (self.elements[element] if isinstance(element, int) else element).name

    def digest(self, element: AllOrderElement | int) -> str:
        return (self.elements[element] if isinstance(element, int) else element).digest

    def by_class(self) -> dict[tuple[tuple[str, ...], tuple[str, ...]], list[AllOrderElement]]:
        """Elements grouped by ``(class, sterile legs)``."""
        out: dict[tuple, list[AllOrderElement]] = {}
        for e in self.elements:
            out.setdefault((e.leg_class, e.sterile), []).append(e)
        return out

    def restrict(self, classes: Iterable[Sequence[str]]) -> AllOrderBasis:
        """The elements that live in the given classes (any order of fields; sterile variants included), names
        unchanged."""
        order = self.free.fields.order
        wanted = {tuple(sorted(c, key=order)) for c in classes}
        keep = [e for e in self.elements if wanted & set(e.classes)]
        units = {(e.leg_class, e.sterile) for e in keep}
        return AllOrderBasis(
            self.model,
            self.free,
            self.ghost_number,
            self.hermitian,
            keep,
            {k: v for k, v in self.targets.items() if (k[0], k[1]) in units},
            self.dimensions,
            {k: v for k, v in self.separation.items() if (k[0], k[1]) in units},
            self.exhaustive,
        )

    # ------------------------------------------------------------------ flavour
    def components(self, element: AllOrderElement | int) -> list[tuple[int, ...]]:
        """The flavour components of an element in the flavoured model (1-based, in the order of
        :attr:`AllOrderElement.flavour_legs`): ``"self"``: ``(i, j)`` with ``i <= j`` (the coefficient matrix is
        hermitian; ``j < i`` is the conjugate of ``(j, i)``); ``"pair"`` and ``"complex"``: every ``(i, j)``;
        ``[()]`` for an element without flavour legs or a model with one generation."""
        e = self.elements[element] if isinstance(element, int) else element
        n = self.model.generations
        if n == 1 or not e.flavour_legs:
            return [()]
        if len(e.flavour_legs) != 2:
            raise NotImplementedError(f"{e.name}: {len(e.flavour_legs)} flavoured legs")
        pairs = itertools.product(range(1, n + 1), repeat=2)
        return [ij for ij in pairs if e.hermiticity != "self" or ij[0] <= ij[1]]

    def real_dimension(self) -> int:
        """Number of real coefficients per loop order and power of ``eps`` in the flavoured model (MODEL_
        REPRESENTATION 1.3): ``N_f^2`` per element with two flavoured legs (a hermitian matrix for ``"self"``, a real
        matrix for ``"pair"``), 1 otherwise; twice that for a complex (ghost number ``!= 0``) basis."""
        n = self.model.generations
        total = sum(n ** len(e.flavour_legs) for e in self.elements)
        return total if self.hermitian else 2 * total

    def flavour_components(self, element: BasisElement) -> dict[tuple[int, ...], Expression]:
        """The open-index components of the coefficient tensor of a word-basis element (an element of
        :func:`operator_basis` on the flavoured model, whose flavour structure :attr:`BasisElement.flavour` is a
        word ``W`` in the flavour matrices): ``{(i_1.., j_1..): [W]_{i.., j..}}``, 1-based, start labels then end
        labels in leg order (:attr:`AllOrderElement.flavour_legs`), each entry the explicit polynomial in the matrix
        entries ``y(a, b)`` (``model.param(y)`` with 1-based integer arguments; ``conj(y(b, a))`` for ``y^dagger``)
        and closed traces. This is the map "word coefficients -> component coefficients of the flavour-free operator"
        that the writer contracts (MODEL_REPRESENTATION 1.5): an element ``M x W`` has the coefficient ``W_ij`` on
        the component ``M_ij``. Every component, zero entries included; ``{(): 1}`` without flavour."""
        st = element.flavour
        n = self.model.generations
        if st is None or n == 1:
            return {(): Expression.num(1)}
        starts, ends = flavour_multiplets(self.model, element.leg_class)

        def entry(word, a: int, b: int) -> Expression:
            if not word:
                return Expression.num(1 if a == b else 0)
            total = Expression.num(0)
            for inner in itertools.product(range(1, n + 1), repeat=len(word) - 1):
                idx = (a,) + inner + (b,)
                term = Expression.num(1)
                for k, (name, dg) in enumerate(word):
                    y = self.model.param(name)
                    x, z = Expression.num(idx[k]), Expression.num(idx[k + 1])
                    term = term * (y(z, x).conj() if dg else y(x, z))
                total = total + term
            return total

        traces = Expression.num(1)
        for word in st.traces:
            traces = traces * sum((entry(word, a, a) for a in range(1, n + 1)), Expression.num(0))
        out = {}
        for comp in itertools.product(range(1, n + 1), repeat=len(starts) + len(ends)):
            value = traces
            for i, word, j in st.chains:
                value = value * entry(word, comp[i], comp[len(starts) + j])
            out[comp] = value.expand()
        return out

    def parent_functional(self, element: BasisElement) -> LocalFunctional:
        """The flavour-free operator ``M`` of a word-basis element (an element of :func:`operator_basis` on the
        flavoured model with flavour structure ``W``, :attr:`BasisElement.flavour`): the terms of the element whose
        flavour factor has the structure ``W`` (:func:`~hepkit_renorm.flavour.split_flavour`,
        :meth:`~hepkit_renorm.flavour.FlavourAlgebra.structure`), with the flavour factor removed (``N_f`` per
        closed identity loop kept) and the flavour slots dropped, on the one-generation model :attr:`free`. Then
        ``element = sum_ij W_ij M^{ij}`` plus, for a hermitian element whose ``W`` is not self-conjugate, the
        hermitian conjugate of that sum (the part with structure ``W^dagger``, dropped here). With
        :meth:`flavour_components` (``W_ij``) and :meth:`parent` (the coordinates of ``M``) this gives the
        open-index coefficients of a word coefficient (MODEL_REPRESENTATION 1.5); the writer keeps the conjugate
        part apart."""
        n = self.model.generations
        if n == 1 or element.flavour is None:
            return LocalFunctional.integrate(Density(self.free.fields, element.functional.expr))
        algebra = FlavourAlgebra(self.model)
        monos = []
        for m in element.functional.monomials():
            roles = [(flavour_role(self.model, o.field), o.slots[-1] if o.slots else None) for o in m.occurrences]
            starts = [lab for r, lab in roles if r == "start"]
            ends = [lab for r, lab in roles if r == "end"]
            for flav, rest in split_flavour(m.coefficient.expand()):
                st, loops = algebra.structure(flav, starts, ends)
                if st != element.flavour:
                    continue
                occs = tuple(
                    Occurrence(o.field, o.slots[:-1] if flavour_role(self.model, o.field) else o.slots, o.derivatives)
                    for o in m.occurrences
                )
                monos.append(Monomial(rest * Expression.num(n**loops), occs))
        return LocalFunctional.integrate(Density.from_monomials(self.free.fields, monos))

    def parent(self, element: BasisElement) -> np.ndarray:
        """Coordinates (over ``GF(p)``, shape ``(len(self),)``) of :meth:`parent_functional` in this basis."""
        return self.coordinates([self.parent_functional(element)])[0]

    # ------------------------------------------------------------------ manifest
    def manifest(self) -> dict:
        """The manifest of the basis (MODEL_REPRESENTATION 1.4 item 4): one record per element (name, digest,
        class, sterile legs, form, degree, kind, hermiticity, flavour legs, and the density as printed, for reading)
        and ``hash``, the sha256 of the records in order without the printed density (which is not canonical across
        processes, :func:`element_digest`)."""
        import hashlib
        import json

        records = [
            {
                "name": e.name,
                "digest": e.digest,
                "class": list(e.leg_class),
                "sterile": list(e.sterile),
                "form": e.form,
                "degree": e.degree,
                "kind": e.kind,
                "hermiticity": e.hermiticity,
                "flavour_legs": list(e.flavour_legs),
                "density": e.functional.expr.to_canonical_string(),
            }
            for e in self.elements
        ]
        stable = [{k: v for k, v in r.items() if k != "density"} for r in records]
        text = json.dumps(stable, sort_keys=True, separators=(",", ":"))
        return {
            "model": self.free.name,
            "ghost_number": self.ghost_number,
            "elements": records,
            "hash": hashlib.sha256(text.encode()).hexdigest(),
        }

    # ------------------------------------------------------------------ coordinates
    def _layout(self) -> tuple[tuple[tuple[str, ...], int], ...]:
        counts: dict[tuple[str, ...], int] = {}
        for e in self.elements:
            for c in e.classes:
                counts[c] = counts.get(c, 0) + 1
        order = self.free.fields.order
        return tuple((c, counts[c] + _MARGIN) for c in sorted(counts, key=lambda c: (len(c), [order(x) for x in c])))

    def coordinates(
        self,
        functionals: Sequence[LocalFunctional],
        *,
        dimensions: Sequence[int] | None = None,
        field_: PrimeField | None = None,
        i_sign: int = 1,
    ) -> np.ndarray:
        """Coordinates ``c`` (shape ``(len(functionals), len(self))``, over ``GF(p)``) with ``F_k = sum_alpha
        c[k, alpha] B_alpha``, from fingerprints in every dimension of ``dimensions`` (default: the basis's own)
        jointly, on every class of the basis. The functionals live on the flavour-free model (:attr:`free`). Raises
        :class:`~hepkit_renorm.linalg.InconsistentSystemError` if a functional is not in the span, also when it has
        a component in a class the basis does not cover."""
        dims = tuple(dimensions or self.dimensions)
        fps = [Fingerprinter(self.free, field_, D, i_sign=i_sign) for D in dims]
        layout = self._layout()
        known = {c for c, _ in layout}
        for k, f in enumerate(functionals):
            for cls in external_classes(self.free, f):
                if cls not in known and not fps[0].vanishes(LocalFunctional.integrate(_restrict(f, cls))):
                    raise linalg.InconsistentSystemError([k])
        base = np.concatenate([fp.matrix(self.functionals, layout=layout, salt=11).values for fp in fps])
        rhs = np.concatenate([fp.matrix(list(functionals), layout=layout, salt=11).values for fp in fps])
        return linalg.solve(base, rhs, fps[0].field, require_unique=True).T

    def contains(self, functionals: Sequence[LocalFunctional], *, dimensions: Sequence[int] | None = None) -> bool:
        """True if every functional lies in the span of the basis (fingerprints in every dimension of
        ``dimensions`` jointly, default the basis's own; a component in a class the basis does not cover is
        outside)."""
        dims = tuple(dimensions or self.dimensions)
        fps = [Fingerprinter(self.free, None, D) for D in dims]
        layout = self._layout()
        known = {c for c, _ in layout}
        for f in functionals:
            for cls in external_classes(self.free, f):
                if cls not in known and not fps[0].vanishes(LocalFunctional.integrate(_restrict(f, cls))):
                    return False
        base = np.concatenate([fp.matrix(self.functionals, layout=layout, salt=11).values for fp in fps])
        rhs = np.concatenate([fp.matrix(list(functionals), layout=layout, salt=11).values for fp in fps])
        return linalg.column_space_contains(base, rhs, fps[0].field)

    def change_of_basis(
        self,
        other: Sequence[LocalFunctional | BasisElement | AllOrderElement] | OperatorBasis | AllOrderBasis,
        *,
        dimensions: Sequence[int] = (),
    ) -> np.ndarray:
        """The exact matrix ``M`` (shape ``(len(other), len(self))``, entries Gaussian rationals ``(re, im)`` as
        pairs of :class:`fractions.Fraction`) with ``other_k = sum_alpha M[k, alpha] B_alpha``, for coupling-free
        functionals (another basis, the continued one-loop ``Q``): coordinates over several primes and both
        embeddings of ``i`` (:func:`~hepkit_renorm.linalg.split_gaussian`), rational reconstruction
        (:func:`~hepkit_renorm.linalg.reconstruct_rationals`). A later generator that produces a different list
        ships this matrix (MODEL_REPRESENTATION 1.4 item 4)."""
        funcs = [getattr(f, "functional", f) for f in getattr(other, "functionals", other)]

        def images(fd: PrimeField) -> np.ndarray:
            plus = self.coordinates(funcs, dimensions=dimensions or None, field_=fd, i_sign=1)
            minus = self.coordinates(funcs, dimensions=dimensions or None, field_=fd, i_sign=-1)
            re, im = linalg.split_gaussian(plus, minus, fd)
            return np.stack([re, im], axis=-1)

        values = linalg.reconstruct_rationals(images)
        out = np.empty(values.shape[:2], dtype=object)
        for idx in np.ndindex(out.shape):
            out[idx] = (values[idx + (0,)], values[idx + (1,)])
        return out


def _hermiticity(model: Model, unit: tuple[tuple[str, ...], ...], hermitian: bool) -> str:
    if not hermitian:
        return "complex"
    return "self" if len(unit) == 1 else "pair"


def all_order_basis(
    model: Model,
    ghost_number: int,
    *,
    flavour: str = "open",
    classes: Iterable[Sequence[str]] | None = None,
    dimensions: Sequence[int] = ALL_ORDER_DIMENSIONS,
    field_: PrimeField | None = None,
    exhaustive: bool = False,
) -> AllOrderBasis:
    """The all-order basis ``B_g`` of ghost number ``g`` (:class:`AllOrderBasis`; MODEL_REPRESENTATION 1).

    Per unit of classes (a class and, for the hermitian ghost-number-0 basis, its conjugate), per sterile variant
    (ghost number 1: physical, then one per fermion leg) and per momentum degree:

    * four-dimensional elements (form ``b``): the greedy exact selection of :func:`operator_basis` (same candidates,
      rows and salts in ``D = 4``), so that on the physical classes of a one-generation model they are those of
      :func:`counterterm_basis` / :func:`breaking_basis` element for element;
    * hatted elements (form ``e``): :func:`candidates` with ``hats``, ``hatted_fields`` and the sterile legs, reduced by
      exact rank of fingerprints in every dimension of ``dimensions`` jointly (one reducer per unit and degree for
      all its variants), hermitian combinations for ghost number 0.

    Each selection stops at the split count (:func:`hepkit_renorm.classes.split_structure_counts`) and raises
    :class:`IncompleteBasisError` if the candidates are exhausted first. ``flavour="open"``: the operators are flavour
    free (written on :func:`flavour_free_model`) with open flavour indices (:meth:`AllOrderBasis.components`); no other
    convention is implemented. ``classes``: restrict to these classes (names and elements unchanged). Stable names
    (MODEL_REPRESENTATION 2.1): ``<class>_<form><n>`` with ``n`` the rank in (class token, form) under the order
    (degree, digest) (the digest replaces MODEL_REPRESENTATION's canonical density string, which is not canonical
    across processes: :func:`element_digest`); a collision raises :class:`NameCollisionError`.

    ``exhaustive``: certify both directions. The selection alone shows ``rank >= split count`` (it stops there);
    with ``exhaustive`` every remaining candidate of every form, sterile variant and degree whose mass dimension is
    allowed (:func:`hepkit_renorm.classes.allowed_dimensions`) is offered as well (duplicates up to sign skipped), on
    the same rows, and none may raise the rank, so the pool rank equals the split count; the multisets and variants
    whose split count is zero are checked too (their pools must have rank 0). :class:`SplitCountError` otherwise. The
    elements and names are the same as without it."""
    from math import floor

    from .classes import allowed_dimensions, split_structure_counts

    if flavour != "open":
        raise ValueError(f"flavour convention {flavour!r}: only 'open' is implemented")
    free = flavour_free_model(model)
    for name in model.fields:
        if "__" in name:
            raise NameCollisionError(f"field name {name!r} contains '__'")
    hermitian = ghost_number == 0
    order = free.fields.order
    bound = dimension_bound(free, ghost_number)
    variants: dict[tuple[str, ...], list[tuple[str, ...]]] = {}
    wanted = None if classes is None else {tuple(sorted(c, key=order)) for c in classes}
    if wanted is None:
        for c, v in _class_list(free, ghost_number, every=exhaustive):
            variants.setdefault(c, []).append(v)
    else:
        for c in sorted(
            wanted | {conjugate_fields(free, c) for c in wanted}, key=lambda x: (len(x), [order(n) for n in x])
        ):
            if sum(free.fields[n].ghost_number for n in c) != ghost_number:
                raise ValueError(f"class {c} does not have ghost number {ghost_number}")
            found = _class_variants(free, ghost_number, c, every=exhaustive)
            if found:
                variants[c] = found
    units: list[tuple[tuple[str, ...], ...]] = []
    seen: set[tuple[str, ...]] = set()
    for c in variants:
        if c in seen:
            continue
        unit = (c,)
        if hermitian:
            unit = tuple(sorted({c, conjugate_fields(free, c)}, key=lambda x: [order(n) for n in x]))
        seen.update(unit)
        if wanted is None or wanted & set(unit):
            units.append(unit)
    fp4 = Fingerprinter(free, field_)
    fps = [Fingerprinter(free, field_, D) for D in dimensions]
    fps6 = Fingerprinter(free, field_, 6)
    trivial = FlavourStructures(free)
    allowed = allowed_dimensions(free, ghost_number) if exhaustive else frozenset()
    raw: list[AllOrderElement] = []
    targets: dict[tuple, tuple[int, int]] = {}
    separation: dict[tuple, dict[int, int]] = {}
    for unit in units:
        lead = unit[0]
        dim_lead = sum((free.fields[n].dimension for n in lead), Fraction(0))
        max_degree = floor(bound - dim_lead)
        kinds = _hermiticity(free, unit, hermitian)
        flegs = _flavour_legs(model, lead)
        for degree in range(max_degree + 1):
            check = exhaustive and dim_lead + degree in allowed
            counts = {}
            for v in variants.get(lead, [()]):
                per = [split_structure_counts(free, c, max_degree, sterile=v)[degree] for c in unit]
                counts[v] = (sum(a for a, _ in per), sum(b for _, b in per))
                targets[(lead, v, degree)] = counts[v]
            total_e = sum(b for _, b in counts.values())
            reducer = None
            if total_e or check:
                reducer = Reducer(
                    [(fp, fp.samples(c, total_e + _MARGIN, salt=degree + 101)) for fp in fps for c in unit]
                )
            for v, (n4, nh) in counts.items():
                where = f"class {class_token(lead, v)}, degree {degree}"
                selection = None
                if n4:
                    selection = _Selection(free, trivial, fp4, unit, degree, hermitian, n4, {0: [Structure(())]})
                    selection.run(candidates(free, lead, degree, sterile=v))
                    for e in selection.elements():
                        raw.append(
                            AllOrderElement(
                                "", "", e.functional, lead, unit, v, "b", degree, e.kind, kinds, flegs, e.origin
                            )
                        )
                if check:
                    red4 = (
                        selection.reducers[0] if selection else Reducer([(fp4, fp4.samples(c, _MARGIN)) for c in unit])
                    )
                    _exhaust(
                        free, red4, candidates(free, lead, degree, sterile=v), hermitian, where, "four-dimensional"
                    )
                if nh:
                    found = []
                    for mono in candidates(free, lead, degree, hats=True, hatted_fields=True, sterile=v):
                        f = LocalFunctional.integrate(Density.from_monomials(free.fields, [mono]))
                        if f.is_zero():
                            continue
                        for kind, g in _hermitian_pair(f) if hermitian else [("monomial", f)]:
                            if len(found) < nh and not g.is_zero() and reducer.offer(g):
                                found.append(
                                    AllOrderElement(
                                        "", "", g, lead, unit, v, "e", degree, kind, kinds, flegs, str(f.expr)
                                    )
                                )
                        if len(found) == nh:
                            break
                    if len(found) != nh:
                        raise IncompleteBasisError(
                            f"class {class_token(lead, v)}, degree {degree}, hatted: {len(found)} of {nh} structures"
                        )
                    raw += found
                    sep = {}
                    for fp in [fps6] + fps:
                        rows = [fp.samples(c, nh + _MARGIN, salt=degree + 202) for c in unit]
                        mat = np.concatenate(
                            [np.stack([fp.functional(e.functional, s) for e in found], axis=1) for s in rows]
                        )
                        sep[fp.dimension] = linalg.rank(mat, fp.field)
                    separation[(lead, v, degree)] = sep
                if check:
                    hatted_pool = candidates(free, lead, degree, hats=True, hatted_fields=True, sterile=v)
                    _exhaust(free, reducer, hatted_pool, hermitian, where, "hatted")
    return AllOrderBasis(
        model, free, ghost_number, hermitian, _named(free, raw), targets, tuple(dimensions), separation, exhaustive
    )


def _exhaust(model: Model, reducer: Reducer, pool: Iterable[Monomial], hermitian: bool, where: str, form: str) -> None:
    """Offer every candidate of ``pool`` (hermitian combinations for a hermitian basis; zero functionals and
    duplicates up to sign skipped) to ``reducer``, which holds the selected elements; raise :class:`SplitCountError`
    if one raises its rank (the pool spans more than the split count)."""
    seen: set[str] = set()
    for mono in pool:
        f = LocalFunctional.integrate(Density.from_monomials(model.fields, [mono]))
        if f.is_zero():
            continue
        key = f.expr.to_canonical_string()
        if key in seen:
            continue
        seen.update((key, (-f).expr.to_canonical_string()))
        for _, g in _hermitian_pair(f) if hermitian else [("monomial", f)]:
            if not g.is_zero() and reducer.offer(g):
                raise SplitCountError(
                    f"{where}, {form}: the candidate {f.expr} is outside the span of the {len(reducer.columns) - 1} "
                    "selected structures (the split count undercounts)"
                )


def _named(free: Model, raw: Sequence[AllOrderElement]) -> list[AllOrderElement]:
    """Shift the gauge sources, compute digests, assign stable names and the canonical element order."""
    order = free.fields.order
    shifted = []
    for e in raw:
        func = shift_gauge_sources(free, e.functional)
        shifted.append((e, func, element_digest(free, func)))
    groups: dict[tuple[str, str], list] = {}
    for item in shifted:
        groups.setdefault((item[0].class_token, item[0].form), []).append(item)
    out = []
    for (token, form), items in groups.items():
        items.sort(key=lambda it: (it[0].degree, it[2]))
        if len({it[2] for it in items}) != len(items):
            raise NameCollisionError(f"two elements of {token}, form {form}, have the same digest")
        for n, (e, func, digest) in enumerate(items, start=1):
            out.append(
                AllOrderElement(
                    f"{token}_{form}{n}",
                    digest,
                    func,
                    e.leg_class,
                    e.classes,
                    e.sterile,
                    e.form,
                    e.degree,
                    e.kind,
                    e.hermiticity,
                    e.flavour_legs,
                    e.origin,
                )
            )
    names = [e.name for e in out]
    tokens: dict[str, tuple] = {}
    for e in out:
        key = (e.leg_class, e.sterile)
        if tokens.setdefault(e.class_token, key) != key:
            raise NameCollisionError(
                f"the classes {tokens[e.class_token]} and {key} have the same name token {e.class_token!r}"
            )
    if len(set(names)) != len(names):
        raise NameCollisionError("duplicate stable names")
    out.sort(
        key=lambda e: (
            len(e.leg_class),
            [order(n) for n in e.leg_class],
            len(e.sterile),
            [order(n) for n in e.sterile],
            e.degree,
            FORMS.index(e.form),
            int(e.name.rsplit("_", 1)[1][1:]),
        )
    )
    return out
