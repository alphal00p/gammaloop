"""The action of the linearised Slavnov-Taylor operator on the operator bases.

At order ``l`` (report 02_method sec:m-algorithm, step 9) the restoring counterterm solves ``b Delta S^(l) = -X_l``
in the four-dimensional basis ``Q`` (:func:`hepkit_renorm.bases.counterterm_basis`), with ``X_l`` in the
ghost-number-1 basis ``N`` (:func:`hepkit_renorm.bases.breaking_basis`). This module provides the linear algebra
of ``b`` on these bases, exactly over a prime field (:mod:`hepkit_renorm.linalg`), for any model and order (the
bases and ``b`` do not depend on ``l``):

* :func:`b_closure`: the condition ``b X = 0`` on the ghost-number-1 basis, as fingerprint rows on the
  ghost-number-2 classes (no ghost-number-2 basis is needed);
* :func:`b_table`: ``b Q_alpha = sum_beta B[alpha, beta] N_beta`` (report sec:btable), the image (rank), the
  kernel (the invariant, *closed* directions, report sec:closed), with rational reconstruction of the table at
  rational parameter values (:meth:`BTable.rational`);
* :func:`invariant_directions`: a derived description of the kernel by generators that exist for every model
  (report sec:closed): ``b``-exact directions ``b Y`` for the ghost-number ``-1`` basis ``Y`` (field
  renormalisations), coupling derivatives ``p dS_0/dp`` and phase deformations of parameters that multiply
  non-hermitian monomials, charge deformations ``dS_0/d epsilon`` under ``q_U(1) -> q_U(1) + epsilon q`` for every
  global U(1) symmetry ``q`` of the classical action, and the gauge-invariant source-free operators (the kernel
  restricted to the monomials without ghosts and sources); the part of the kernel they do not span is reported;
* :func:`bd_singular`: ``b_d`` on the d-dimensional singular basis (which elements are ``b_d``-closed), and
  :func:`breaking_by_factor`, :func:`coupling_direction`, :func:`ghost_direction` for the statement that ``b_d`` of
  the coupling and ghost directions of a gauge factor is that factor's part of ``Delta_1`` (report eq:bd-Oc);
* :func:`bd_split`: ``b_d F`` with its physical and evanescent parts, ``(P b_d F)|_(d=4) = b F`` for a barred ``F``
  and ``Evan b_d DeltaS^(1) = -1/4 lf sum_r C_A(r) g_r^2 Delta_1^(r)`` (report eq:c-bd-DS).

Field names (the ghost of a gauge factor) are read from the field table (:meth:`hepkit_renorm.brst.BRST.
gauge_sector`), never built from a naming convention.

Flavour (``generations > 1``): ``b`` maps an element ``E x W`` (flavour structure ``W``) into ``N x W`` and
``N x (y W)`` (the matrices are sample data of the fingerprints, :mod:`hepkit_renorm.flavour`), and preserves the
grade, so the bases of one loop order ``l`` (:attr:`~hepkit_renorm.bases.OperatorBasis.order`) are closed under
``b``. The derived generators of the kernel become flavour covariant: the ``b``-exact directions come from the
ghost-number ``-1`` basis with its structures (field renormalisations with matrix structures, hermitian and
antihermitian; an antihermitian one is a unitary rotation, i.e. a Yukawa-matrix direction,
:data:`hepkit_renorm.flavour.FIELD_RENORMALISATION`), every flavour matrix ``y`` gives the directions
``delta y = T`` and ``delta y = i T`` for every admissible structure ``T`` from its row to its column multiplet
(:func:`yukawa_direction`, kinds ``coupling`` and ``phase``), every scalar coupling direction comes with its trace
copies (``p dS_0/dp x Tr W``), and the global symmetries are the polynomial spurion charges (:func:`spurion_charges`:
charge matrices ``X_f`` that are structures from ``f`` to ``f``, e.g. ``y_e y_e^dagger`` on the lepton doublet). With
one generation every list is the one of the one-family model.

``b`` is :attr:`hepkit_renorm.brst.BRST.b` (four-dimensional limit of ``b_d``); four-dimensional statements are
fingerprinted in ``D = 4`` (where ``d = 4`` and every component is barred), d-dimensional ones by
:func:`hepkit_renorm.fingerprint.is_zero`. Parameter values are those of the :class:`~hepkit_renorm.fingerprint.
Fingerprinter` (random by default, i.e. generic couplings).
"""

from __future__ import annotations

import dataclasses
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction

import numpy as np
from symbolica import Expression, S

from . import linalg
from . import tensors as tn
from .bases import (
    BasisElement,
    FlavourStructures,
    OperatorBasis,
    SingularBasis,
    external_classes,
    flavour_factorised_matrix,
    operator_basis,
)
from .brst import BRST
from .classes import conjugate_fields, leg_classes
from .exact import PrimeField
from .fingerprint import Fingerprinter, FingerprintMatrix, is_zero
from .flavour import FlavourAlgebra, Structure, flavour_role, structure_values
from .functional import Density, LocalFunctional, Monomial, Occurrence
from .spec import Model

__all__ = [
    "BTable",
    "Direction",
    "KernelAnalysis",
    "b_closure",
    "b_table",
    "bd_singular",
    "bd_split",
    "breaking_by_factor",
    "charge_deformation",
    "coupling_direction",
    "ghost_direction",
    "global_symmetries",
    "invariant_directions",
    "spurion_charges",
    "yukawa_class",
    "yukawa_direction",
]

Charges = Mapping[str, Fraction | Mapping[Structure, Fraction]]
"""Charges per matter multiplet: a number (a phase of the whole multiplet) or a charge matrix ``{structure:
coefficient}`` (:func:`spurion_charges`)."""

_WA, _WB = S("a_"), S("b_")
_EPS, _EPSBAR = S("hepkit_renorm_eps"), S("hepkit_renorm_epsbar")
_SLOT, _SLOTBAR = S("hepkit_renorm_delta_y"), S("hepkit_renorm_delta_ybar")


# ---------------------------------------------------------------------------------------------- the b-table
@dataclass
class BTable:
    """``b`` on a ghost-number-0 basis, expressed in a ghost-number-1 basis.

    ``images[alpha] = b Q_alpha``; ``matrix[alpha, beta] = B_{alpha beta}`` over ``fingerprinter.field`` at the
    fingerprinter's parameter values; ``image_values``: fingerprints of the images on the rows of
    ``target.layout`` (columns ``alpha``).
    """

    source: OperatorBasis
    target: OperatorBasis
    images: list[LocalFunctional]
    fingerprinter: Fingerprinter
    matrix: np.ndarray
    image_values: np.ndarray

    @property
    def field(self) -> PrimeField:
        return self.fingerprinter.field

    @property
    def rank(self) -> int:
        """Dimension of ``b(span Q)``."""
        return linalg.rank(self.image_values, self.field)

    @property
    def kernel(self) -> np.ndarray:
        """Basis of the closed directions as rows of ``Q`` coordinates (:func:`linalg.nullspace`)."""
        return linalg.nullspace(self.image_values, self.field)

    def restricted(self, columns: Sequence[int]) -> np.ndarray:
        """Kernel of ``b`` on the span of the given ``Q`` elements, embedded as rows of full ``Q`` coordinates."""
        sub = linalg.nullspace(self.image_values[:, list(columns)], self.field)
        out = np.zeros((sub.shape[0], len(self.source)), dtype=sub.dtype)
        out[:, list(columns)] = sub
        return out

    def is_closed(self, coordinates: np.ndarray) -> bool:
        """True if ``b (sum_alpha c_alpha Q_alpha) = 0`` (``coordinates`` a vector over the field)."""
        v = np.asarray(coordinates, dtype=object) % self.field.p
        prod = (np.asarray(self.image_values, dtype=object) @ v) % self.field.p
        return not np.any(prod)

    def rational(self, values: Mapping[str, object], max_primes: int = 8) -> tuple[np.ndarray, np.ndarray]:
        """The table at rational parameter values (all parameters given, e.g. unit couplings): real and imaginary
        parts as object arrays of :class:`~fractions.Fraction`, from the two embeddings of ``i``
        (:func:`linalg.split_gaussian`) reconstructed over several primes (:func:`linalg.reconstruct_rationals`)."""
        model = self.source.model

        def compute(field: PrimeField) -> np.ndarray:
            parts = []
            for sign in (1, -1):
                fp = Fingerprinter(
                    model, field, self.fingerprinter.dimension, seed=self.fingerprinter.seed, values=values, i_sign=sign
                )
                parts.append(_solve_table(self.target, self.images, fp)[0])
            return np.stack(linalg.split_gaussian(parts[0], parts[1], field))

        both = linalg.reconstruct_rationals(compute, max_primes=max_primes)
        return both[0], both[1]


def _solve_table(
    target: OperatorBasis,
    images: Sequence[LocalFunctional],
    fp: Fingerprinter,
) -> tuple[np.ndarray, np.ndarray]:
    base = target.matrix(fp).values
    rhs = target.matrix(fp, images).values
    known = {c for c, _ in target.layout}
    for k, f in enumerate(images):
        for cls in external_classes(target.model, f):
            if cls not in known:
                piece = LocalFunctional.integrate(
                    Density.from_monomials(f.fields, [m for m in f.monomials() if sorted(m.fields()) == sorted(cls)])
                )
                if not fp.vanishes(piece):
                    raise linalg.InconsistentSystemError([k])
    return linalg.solve(base, rhs, fp.field).T, rhs


def b_table(
    source: OperatorBasis,
    target: OperatorBasis,
    *,
    brst: BRST | None = None,
    fingerprinter: Fingerprinter | None = None,
) -> BTable:
    """``B`` with ``b Q_alpha = sum_beta B[alpha, beta] N_beta`` (report sec:btable) at the fingerprinter's parameter
    values (default: random, generic). Raises :class:`~hepkit_renorm.linalg.InconsistentSystemError` if some
    ``b Q_alpha`` is not in the span of ``target`` (impossible for a complete ``target``)."""
    if source.ghost_number + 1 != target.ghost_number:
        raise ValueError("the target basis must have ghost number one more than the source")
    brst = brst or BRST(source.model)
    fp = fingerprinter or Fingerprinter(source.model, dimension=4)
    images = [LocalFunctional.integrate(brst.b(e.functional)) for e in source.elements]
    matrix, values = _solve_table(target, images, fp)
    return BTable(source, target, images, fp, matrix, values)


def b_closure(
    basis: OperatorBasis,
    *,
    brst: BRST | None = None,
    fingerprinter: Fingerprinter | None = None,
    samples_per_class: int | None = None,
) -> tuple[list[LocalFunctional], FingerprintMatrix]:
    """``b`` of every element of a basis of ghost number ``g`` and the fingerprints of the images on every leg
    class of ghost number ``g + 1`` (rows). ``x`` satisfies ``b (sum_beta x_beta N_beta) = 0`` iff the matrix
    annihilates ``x``: the consistency condition ``b X_l = 0`` (report sec:Nbasis) stated without a basis of
    ghost number ``g + 1``. Default rows per class: its structure count plus four (the images in one class span
    at most that many directions, :func:`hepkit_renorm.classes.structure_counts`; with flavour: times the number of
    flavour structures of the class at ``basis.order``)."""
    model = basis.model
    brst = brst or BRST(model)
    fp = fingerprinter or Fingerprinter(model)
    images = [LocalFunctional.integrate(brst.b(e.functional)) for e in basis.elements]
    rows = leg_classes(model, basis.ghost_number + 1)
    flavour = FlavourStructures(model, basis.order, fp)
    layout = [
        (c.fields, samples_per_class or c.n_structures * flavour.count(c.fields, 2 - len(c.fields)) + 4) for c in rows
    ]
    return images, flavour_factorised_matrix(fp, images, layout)


# ---------------------------------------------------------------------------------------------- closed directions
@dataclass(frozen=True)
class Direction:
    """A derived generator of closed directions: ``functional`` (``None`` for directions known only by their
    coordinates), its ``Q`` ``coordinates`` (over the table's field) and whether ``b`` annihilates it."""

    name: str
    kind: str
    functional: LocalFunctional | None
    coordinates: np.ndarray
    closed: bool


@dataclass
class KernelAnalysis:
    """The kernel of ``b`` on ``span Q`` and its derived description.

    ``dimension``: ``dim ker b``; ``directions``: the derived generators (all kinds); ``rank_by_kind``: the rank
    of the closed generators accumulated in the order exact, coupling, phase, charge, invariant; ``spanned``:
    rank of all closed generators; ``remainder``: kernel vectors (rows) completing their span to the kernel.
    """

    dimension: int
    directions: list[Direction]
    rank_by_kind: dict[str, int]
    spanned: int
    remainder: np.ndarray


def _charged_multiplets(model: Model) -> list[str]:
    """The matter multiplets that can carry a U(1) phase: the fermions and the complex scalars."""
    return list(model.fermions) + [n for n, s in model.scalars.items() if s.complex]


def _multiplet_class(model: Model, multiplet: str) -> tuple[str, ...]:
    """``(f, fbar)`` of a matter multiplet (canonical order, no sources): the class whose structures are the charge
    matrices of ``f``."""
    names = [n for n, fi in model.fields.items() if fi.multiplet == multiplet and not fi.is_source]
    return tuple(sorted(names, key=model.fields.order))


def _structure_matrices(flavour: FlavourStructures, fp: Fingerprinter, structure: Structure, samples) -> np.ndarray:
    """``(n, N_f, N_f)`` values of a structure with one chain (or ``(n, 1, 1)`` of a trace structure) on the
    per-sample matrices: entry ``(i, j)`` is :func:`~hepkit_renorm.flavour.structure_values` on the unit vectors
    ``e_i`` (start) and ``e_j`` (end)."""
    n = samples.n
    if not structure.chains:
        return structure_values(flavour.algebra, fp, structure, samples, [], []).reshape(n, 1, 1)
    nf = flavour.model.generations
    out = np.zeros((n, nf, nf), dtype=object)
    for i in range(nf):
        for j in range(nf):
            ei, ej = (np.zeros((n, nf), dtype=np.int64) for _ in range(2))
            ei[:, i], ej[:, j] = 1, 1
            out[:, i, j] = structure_values(flavour.algebra, fp, structure, samples, [ei], [ej])
    return out


def spurion_charges(model: Model, *, order: int = 1) -> list[dict[str, dict[Structure, Fraction]]]:
    """A basis of the global symmetries of the classical action that commute with the gauge group and act on every
    matter multiplet ``f`` by a charge matrix ``X_f`` that is a polynomial spurion tensor: a combination of the
    flavour structures from ``f`` to ``f`` (trace structures for a multiplet without flavour slot) with at most
    ``order`` traces and weight ``<= 2 order`` (the charge deformation of :func:`charge_deformation` has the grade of
    ``X``, a deformation of ``S_0`` being of grade 0). Conditions: every Yukawa term ``fbar_R y phi f_C`` is
    invariant, ``-X_R y + y X_C + sigma q_phi y = 0`` (``sigma = +1`` for ``phi``, ``-1`` for ``phi^dagger``) as an
    identity of matrix polynomials, and every potential term. Exact: the identities are imposed on random matrices
    (fingerprint sample data) over several primes, the reduced null space is reconstructed. Without flavour
    matrices, or at ``order = 0``, these are the phases of whole multiplets (:func:`global_symmetries`). Result: one
    ``{multiplet: {structure: charge}}`` per symmetry (zero entries omitted, every multiplet present)."""
    flavour = FlavourStructures(model, order)
    names = _charged_multiplets(model)
    plain = [n for n in names if not flavour.active or flavour_role(model, _multiplet_class(model, n)[0]) is None]
    traces = [w for ws in flavour.by_degree((), 0).values() for w in ws]
    per_name = {
        n: traces if n in plain else [w for ws in flavour.by_degree(_multiplet_class(model, n), 0).values() for w in ws]
        for n in names
    }
    unknowns = [(n, w) for n in names for w in per_name[n]]
    index = {u: k for k, u in enumerate(unknowns)}
    n_samples = 1 if not flavour.active else len(unknowns) + 2

    def rows(fp: Fingerprinter) -> np.ndarray:
        p = fp.field.p
        out: list[np.ndarray] = []
        smp = fp.samples(_multiplet_class(model, names[0]), n_samples, salt=11) if flavour.active else None
        cache: dict[Structure, np.ndarray] = {}

        def value(w: Structure) -> np.ndarray:
            if not flavour.active:
                return np.ones((1, 1, 1), dtype=object)
            if w not in cache:
                cache[w] = _structure_matrices(flavour, fp, w, smp)
            return cache[w]

        for y in model.yukawas:
            if model.is_matrix(y.coupling):
                yv = np.asarray(fp.matrix_values(y.coupling, False, smp), dtype=object)
            else:
                yv = np.ones((n_samples, 1, 1), dtype=object)
            dim = yv.shape[1:]
            block = np.zeros((n_samples,) + dim + (len(unknowns),), dtype=object)
            sigma = 1 if model.fields[y.scalar].kind == "scalar" else -1
            for side, sign in ((y.fermion_bar, -1), (y.fermion, 1), (model.fields[y.scalar].multiplet, sigma)):
                for w in per_name.get(side, ()):
                    x = value(w)
                    if side in plain:
                        term = x * yv
                    elif side == y.fermion_bar:
                        term = np.einsum("nij,njk->nik", x, yv)
                    else:
                        term = np.einsum("nij,njk->nik", yv, x)
                    block[..., index[(side, w)]] += sign * term
            out.append(block.reshape(-1, len(unknowns)) % p)
        for term in model.potential:
            for w in traces:
                row = np.zeros(len(unknowns), dtype=object)
                for a, b in term.bilinears:
                    if (a, w) in index:
                        row[index[(a, w)]] -= 1
                    if (b, w) in index:
                        row[index[(b, w)]] += 1
                out.append(row.reshape(1, -1) % p)
        return np.concatenate(out) if out else np.zeros((0, len(unknowns)), dtype=object)

    def kernel(field: PrimeField) -> np.ndarray:
        return linalg.nullspace(linalg.as_field_matrix(rows(Fingerprinter(model, field)), field), field)

    basis = linalg.reconstruct_rationals(kernel)
    out = []
    for vec in np.atleast_2d(basis):
        charge: dict[str, dict[Structure, Fraction]] = {n: {} for n in names}
        for (n, w), x in zip(unknowns, vec):
            if x:
                charge[n][w] = Fraction(x)
        out.append(charge)
    return out


def global_symmetries(model: Model) -> list[dict[str, Fraction]]:
    """A basis of the U(1) charge assignments ``q`` (one charge per matter multiplet) that leave the Yukawa and
    potential terms invariant: the global U(1) symmetries of the classical action that act by phases on whole
    multiplets (they commute with the gauge group): :func:`spurion_charges` at ``order = 0``. Exact (rational null
    space, reconstructed)."""
    return [{n: sum(c.values(), Fraction(0)) for n, c in q.items()} for q in spurion_charges(model, order=0)]


def charge_deformation(model: Model, factor: str, charges: Charges, brst: BRST | None = None) -> LocalFunctional:
    """``d S_0 / d epsilon`` at ``epsilon = 0`` for the U(1) charges of ``factor`` shifted by ``epsilon q``
    (report eq:closed, ``cal(O)_q``: it gauges the global symmetry ``q`` with the gauge field of ``factor``).
    ``S_0`` is a polynomial of degree two in ``epsilon`` (scalar kinetic terms); the derivative is the exact
    three-point difference ``(-3 S(0) + 4 S(1) - S(2)) / 2`` (``brst``: the BRST data of ``model``, reused for
    ``S(0)``). With charge matrices ``{structure: coefficient}`` (:data:`Charges`, :func:`spurion_charges`) the
    derivative is taken term by term (it is linear in the charges): the part of a structure ``W`` on ``f`` is the
    deformation with unit charge on ``f`` with ``W`` inserted between the start (``fbar``-like) and the end
    (``f``-like) flavour labels of every monomial, or multiplied by ``W`` (a trace structure of a multiplet without
    flavour slot). A unit charge on one multiplet is not a symmetry of the Yukawa and potential terms, which do not
    depend on the charges: it is applied to the model without them (the gauge part, :func:`_gauge_part`)."""
    return _charge_deformation(model, factor, charges, brst, {})


def _charge_deformation(
    model: Model, factor: str, charges: Charges, brst: BRST | None, units: dict[str, LocalFunctional]
) -> LocalFunctional:
    """:func:`charge_deformation` with a cache ``units`` of the unit-charge deformations of the factor."""
    if not model.factors[factor].abelian:
        raise ValueError(f"{factor} is not abelian")
    if not any(isinstance(v, Mapping) for v in charges.values()):
        return _phase_deformation(model, factor, {n: Fraction(v) for n, v in charges.items()}, brst)
    algebra = FlavourAlgebra(model)
    total = LocalFunctional.integrate(Density(model.fields))
    for n, v in charges.items():
        parts = v.items() if isinstance(v, Mapping) else [(None, Fraction(v))]
        for w, c in parts:
            if not c:
                continue
            if n not in units:
                # only monomials with the multiplet depend on its charge (the others cancel up to their form)
                unit = _phase_deformation(_gauge_part(model), factor, {n: Fraction(1)}, None, model)
                mine = [m for m in unit.monomials() if any(model.fields[o.field].multiplet == n for o in m.occurrences)]
                units[n] = LocalFunctional.integrate(Density.from_monomials(model.fields, mine))
            part = units[n] if w is None else _insert_structure(model, algebra, units[n], n, w)
            total = LocalFunctional.integrate(total + part.scale(Expression.num(c.numerator) / c.denominator))
    return total


def _gauge_part(model: Model) -> Model:
    """The model without Yukawa and potential terms (and without flavour matrices): the part of ``S_0`` that
    depends on the gauge charges, for any charges."""
    params = {n: p for n, p in model.parameters.items() if not model.is_matrix(n)}
    return dataclasses.replace(model, yukawas=(), potential=(), parameters=params)


def _insert_structure(
    model: Model, algebra: FlavourAlgebra, functional: LocalFunctional, multiplet: str, structure: Structure
) -> LocalFunctional:
    """The monomials of ``functional`` with ``structure`` inserted between the start and the end flavour label of
    the occurrences of ``multiplet`` (module docstring of :func:`charge_deformation`)."""
    if not structure.chains:
        trace = algebra.expression(structure, (), ())
        return LocalFunctional.integrate(functional.scale(trace))
    out = []
    for m in functional.monomials():
        occs = list(m.occurrences)
        mine = [k for k, o in enumerate(occs) if model.fields[o.field].multiplet == multiplet]
        roles = {flavour_role(model, occs[k].field): k for k in mine}
        if len(mine) != 2 or set(roles) != {"start", "end"}:
            raise ValueError(f"a monomial of the deformation of {multiplet} is not a bilinear in {multiplet}")
        start, end = occs[roles["start"]], occs[roles["end"]]
        a = start.slots[-1]
        if end.slots[-1].to_canonical_string() != a.to_canonical_string():
            raise ValueError(f"the flavour labels of a bilinear in {multiplet} are not contracted directly")
        b = tn.fresh(tn.FLAVOUR(model.generations))
        occs[roles["end"]] = dataclasses.replace(end, slots=end.slots[:-1] + (b,))
        out.append(Monomial(m.coefficient * algebra.expression(structure, [a], [b]), tuple(occs)))
    return LocalFunctional.integrate(Density.from_monomials(model.fields, out))


def _phase_deformation(
    model: Model, factor: str, charges: Mapping[str, Fraction], brst: BRST | None, target: Model | None = None
) -> LocalFunctional:
    """:func:`charge_deformation` for phases of whole multiplets (the deformation of the model's U(1) charges), as a
    functional of the fields of ``target`` (default ``model``)."""
    target = target or model
    actions = []
    for eps in (0, 1, 2):
        fermions = {
            n: dataclasses.replace(
                f, reps={**f.reps, factor: Fraction(f.reps.get(factor, 0)) + eps * Fraction(charges.get(n, 0))}
            )
            for n, f in model.fermions.items()
        }
        scalars = {
            n: dataclasses.replace(
                s, reps={**s.reps, factor: Fraction(s.reps.get(factor, 0)) + eps * Fraction(charges.get(n, 0))}
            )
            for n, s in model.scalars.items()
        }
        deformed = model if eps == 0 else dataclasses.replace(model, fermions=fermions, scalars=scalars)
        action = (brst if eps == 0 and brst is not None else BRST(deformed)).action
        actions.append(LocalFunctional(target.fields, action.expr))
    a0, a1, a2 = actions
    half = Expression.num(1) / 2
    return LocalFunctional.integrate((a0.scale(-3) + a1.scale(4) - a2).scale(half))


def _parameter_derivative(action: LocalFunctional, symbol: Expression) -> LocalFunctional:
    return LocalFunctional.integrate(action.map_coefficients(lambda c: (c.derivative(symbol) * symbol).expand()))


def yukawa_direction(
    model: Model, action: LocalFunctional, name: str, structure: Structure | None = None, *, phase: bool = False
) -> LocalFunctional:
    """The parameter direction of a complex parameter: ``d/d eps`` of ``action`` at ``eps = 0`` under ``y -> y + eps
    T``, ``conj(y) -> conj(y) + conj(eps) conj(T)``, along ``eps`` real (``phase=False``: ``T . dS/dy + h.c.``) or
    imaginary (``phase=True``: ``i T . dS/dy + h.c.``); both are hermitian for a hermitian ``action``. For a flavour
    matrix ``T`` is the tensor of ``structure`` (from the row to the column multiplet of ``y``, first index the row);
    for a complex scalar parameter (one generation) ``structure`` is ``None`` and ``T = y``. ``action`` must be
    linear in ``y`` and ``conj(y)`` (true for ``S_0``)."""
    y = model.param(name)
    if model.is_matrix(name):
        if structure is None or len(structure.chains) != 1:
            raise ValueError("a direction of a flavour matrix needs a structure with one chain")
        algebra = FlavourAlgebra(model)
        pattern, pattern_bar = y(_WA, _WB), y(_WA, _WB).conj()
        slot, slot_bar = _SLOT(_WA, _WB), _SLOTBAR(_WA, _WB)
        value = algebra.expression(structure, [_WA], [_WB])
        value_bar = algebra.expression(structure.conjugate(), [_WB], [_WA])
    elif not model.parameters[name].real and structure is None:
        pattern, pattern_bar, slot, slot_bar, value, value_bar = y, y.conj(), _SLOT, _SLOTBAR, y, y.conj()
    else:
        raise ValueError(f"{name} is neither a flavour matrix nor a complex scalar parameter")
    unit = tn.I if phase else Expression.num(1)

    def deform(c: Expression) -> Expression:
        c = c.replace(pattern_bar, _EPSBAR * slot_bar).replace(pattern, _EPS * slot)
        c = c.replace(slot, value).replace(slot_bar, value_bar).expand()
        return (unit * c.derivative(_EPS) + (-unit if phase else unit) * c.derivative(_EPSBAR)).expand()

    return LocalFunctional.integrate(action.map_coefficients(deform))


def _phase_part(model: Model, functional: LocalFunctional) -> LocalFunctional:
    """``i sum_{C < Cbar} (F_C - F_Cbar)`` over the pairs of conjugate classes of ``F`` (zero if every class of
    ``F`` is self-conjugate)."""
    order = model.fields.order
    total = Density(model.fields)
    for cls in functional.leg_classes():
        cbar = conjugate_fields(model, cls)
        if cbar == cls:
            continue
        sign = 1 if [order(n) for n in cls] < [order(n) for n in cbar] else -1
        part = Density.from_monomials(
            model.fields, [m for m in functional.monomials() if sorted(m.fields()) == sorted(cls)]
        )
        total = total + part.scale(tn.I * sign)
    return LocalFunctional.integrate(total)


def yukawa_class(model: Model, name: str) -> tuple[str, ...]:
    """The legs ``(fbar_row, f_column, phi)`` of a Yukawa term of the matrix ``name``, in canonical order."""
    y = next(t for t in model.yukawas if t.coupling == name)
    bar = next(
        n
        for n, fi in model.fields.items()
        if fi.multiplet == y.fermion_bar and fi.kind == "fermion_bar" and not fi.is_source
    )
    plain = next(
        n for n, fi in model.fields.items() if fi.multiplet == y.fermion and fi.kind == "fermion" and not fi.is_source
    )
    return tuple(sorted((bar, plain, y.scalar), key=model.fields.order))


def _charge_label(charges: Charges) -> str:
    parts = []
    for n, v in charges.items():
        if isinstance(v, Mapping):
            parts += [f"{n}: {c} {w}" for w, c in v.items() if c]
        elif v:
            parts.append(f"{n}: {v}")
    return ", ".join(parts)


def _coordinates_in(
    basis: OperatorBasis, functionals: Sequence[LocalFunctional], fp: Fingerprinter
) -> list[np.ndarray | None]:
    """The basis coordinates of every functional, ``None`` for those outside the span (one solve per round: the
    failing right-hand sides are removed until the rest is consistent)."""
    out: list[np.ndarray | None] = [None] * len(functionals)
    todo = list(range(len(functionals)))
    while todo:
        try:
            coords = basis.coordinates([functionals[k] for k in todo], fp)
        except linalg.InconsistentSystemError as exc:
            todo = [k for j, k in enumerate(todo) if j not in set(exc.columns)]
            continue
        for k, c in zip(todo, coords):
            out[k] = c
        break
    return out


def invariant_directions(table: BTable, brst: BRST | None = None) -> KernelAnalysis:
    """The kernel of ``b`` on ``span Q`` and its derived generators (module docstring). Generators that do not lie
    in ``span Q`` (e.g. the gauge-fixing parameter, whose derivative lives in auxiliary-field classes) are
    skipped; generators outside the kernel are kept with ``closed = False``."""
    Q, fp = table.source, table.fingerprinter
    model = Q.model
    brst = brst or BRST(model)
    dirs: list[Direction] = []

    pending: list[tuple[str, str, LocalFunctional]] = []

    def add(name: str, kind: str, functional: LocalFunctional) -> None:
        pending.append((name, kind, functional))

    def keep(name: str, kind: str, functional: LocalFunctional | None, coords: np.ndarray | None) -> None:
        if coords is None or not np.any(coords):
            return
        dirs.append(Direction(name, kind, functional, coords, table.is_closed(coords)))

    flavour = FlavourStructures(model, Q.order)
    exact = operator_basis(
        model, Q.ghost_number - 1, hermitian=False, fingerprinter=Fingerprinter(model), order=Q.order
    )
    for y in exact.elements:
        image = LocalFunctional.integrate(brst.b(y.functional))
        add(f"b {y.name}", "exact", image)
    action = brst.action
    params = [f.coupling for f in model.factors.values()] + [n for n, p in model.parameters.items() if p.real]
    copies: list[tuple[str, LocalFunctional]] = []
    for name in params:
        deriv = _parameter_derivative(action, model.param(name))
        add(f"{name} dS0/d{name}", "coupling", deriv)
        copies.append((f"{name} dS0/d{name}", deriv))
        phase = _phase_part(model, deriv)
        if not phase.is_zero():
            add(f"phase {name}", "phase", phase)
    for name, par in model.parameters.items():
        if model.is_matrix(name):
            m = model.flavour_matrices[name]
            cls = yukawa_class(model, name)
            for ws in flavour.by_degree(cls, 2 - len(cls)).values():
                for w in ws:
                    for phase, kind, label in ((False, "coupling", ""), (True, "phase", "i ")):
                        d = yukawa_direction(model, action, name, w, phase=phase)
                        add(f"{label}d{name}[{w}] . dS0/d{name} + h.c. ({m.row} -> {m.column})", kind, d)
        elif not par.real:
            for phase, kind, label in ((False, "coupling", ""), (True, "phase", "i ")):
                d = yukawa_direction(model, action, name, phase=phase)
                add(f"{label}{name} dS0/d{name} + h.c.", kind, d)
    for label, deriv in copies:
        for ws in flavour.by_degree((), flavour.grade(deriv)).values():
            for w in ws:
                if w.degree:
                    copy = LocalFunctional.integrate(deriv.scale(flavour.expression(w, (), ())))
                    add(f"{label} x {w}", "coupling", copy)
    for factor, fac in model.factors.items():
        if not fac.abelian:
            continue
        units: dict[str, LocalFunctional] = {}
        for q in global_symmetries(model) if not flavour.active else spurion_charges(model, order=Q.order):
            deform = _charge_deformation(model, factor, q, brst, units)
            add(f"charge {factor} [{_charge_label(q)}]", "charge", deform)
    for (name, kind, functional), coords in zip(pending, _coordinates_in(Q, [f for _, _, f in pending], fp)):
        keep(name, kind, functional, coords)
    plain = [
        k
        for k, e in enumerate(Q.elements)
        if all(model.fields[n].ghost_number == 0 and not model.fields[n].is_source for c in e.classes for n in c)
    ]
    for k, vec in enumerate(table.restricted(plain)):
        keep(f"invariant {k + 1}", "invariant", None, vec)
    kern = table.kernel
    dim = kern.shape[0]
    rank_by_kind: dict[str, int] = {}
    rows: list[np.ndarray] = []
    for kind in ("exact", "coupling", "phase", "charge", "invariant"):
        rows += [d.coordinates for d in dirs if d.kind == kind and d.closed]
        rank_by_kind[kind] = linalg.rank(np.stack(rows), table.field) if rows else 0
    derived = np.stack(rows) if rows else np.zeros((0, len(Q)), dtype=kern.dtype)
    pivots = linalg.independent_columns(np.concatenate([derived, kern]).T, table.field)
    extra = [kern[p - len(rows)] for p in pivots if p >= len(rows)]
    remainder = np.stack(extra) if extra else np.zeros((0, len(Q)), dtype=kern.dtype)
    return KernelAnalysis(dim, dirs, rank_by_kind, rank_by_kind["invariant"], remainder)


# ---------------------------------------------------------------------------------------------- b_d, d dimensions
def bd_singular(
    singular: SingularBasis,
    brst: BRST,
    *,
    dimensions: Sequence[int] = (4, 6, 8),
) -> list[tuple[BasisElement, LocalFunctional, bool]]:
    """``(element, b_d element, closed)`` for every element of the singular basis; ``closed`` is the certified zero
    test :func:`hepkit_renorm.fingerprint.is_zero` in ``dimensions``."""
    model = brst.model
    out = []
    for e in singular.elements:
        image = LocalFunctional.integrate(brst.b_d(e.functional))
        out.append((e, image, is_zero(model, image, dimensions=dimensions)))
    return out


def bd_split(brst: BRST, functional: LocalFunctional) -> tuple[LocalFunctional, LocalFunctional, LocalFunctional]:
    """``(b_d F, P b_d F, Evan b_d F)`` of a Grassmann-even local functional ``F``, in ``d`` dimensions.

    ``P`` and ``Evan`` split every Lorentz label into its barred and hatted part and keep the terms without / with a
    hatted object (:meth:`~hepkit_renorm.functional.Density.physical`, :meth:`~hepkit_renorm.functional.Density.
    evanescent`); the dimension ``d`` is kept, so ``P b_d F + Evan b_d F = b_d F`` exactly. For a purely barred ``F``
    (``DeltaS^(l)``) the four-dimensional limit of the physical part is ``b F``: ``(P b_d F)|_(d=4) = b F``. The
    evanescent part is the ``Evan b_d DeltaS^(l)`` of the remainder ``hatDelta^(l)`` (report eq:m-LP, eq:c-bd-DS)."""
    if functional.parity():
        raise ValueError("b_d is split on Grassmann-even functionals")
    simp = brst.model.simplifier()
    image = LocalFunctional.integrate(brst.b_d(functional))
    physical = LocalFunctional.integrate(image.physical(simp))
    evanescent = LocalFunctional.integrate(image.evanescent(simp))
    return image, physical, evanescent


def breaking_by_factor(brst: BRST) -> dict[str, LocalFunctional]:
    """``Delta_1 = sum_r Delta_1^(r)``: the monomials of ``Delta_1`` with a ghost of factor ``r`` (report eq:bd-Oc;
    ``Delta_1`` is linear in the ghosts)."""
    model = brst.model
    out = {}
    for factor in model.factors:
        ghost = brst.gauge_sector(factor).ghost
        part = [m for m in brst.breaking.monomials() if ghost in m.fields()]
        out[factor] = LocalFunctional.integrate(Density.from_monomials(model.fields, part))
    return out


def coupling_direction(brst: BRST, factor: str) -> LocalFunctional:
    """``c_r dS_0/dc_r`` in d dimensions (report ``cal(O)^(r)_g``, continued)."""
    model = brst.model
    return _parameter_derivative(brst.action, model.coupling(factor))


def ghost_direction(brst: BRST, factor: str) -> LocalFunctional:
    """``-b_d int zeta_a omega^a`` of the factor (report ``cal(O)^(r)_c``, d-dimensional)."""
    model = brst.model
    ghost = brst.gauge_sector(factor).ghost
    labels = model.slot_labels(ghost)
    source = model.fields[ghost].source
    y = LocalFunctional.integrate(
        Density.monomial(model.fields, -1, Occurrence(source, labels), Occurrence(ghost, labels))
    )
    return LocalFunctional.integrate(brst.b_d(y))
