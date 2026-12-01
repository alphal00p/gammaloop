"""Matching of the summed loop data of the classes onto operator bases (report 02_method sec:m-algorithm, steps 5,
6 and 8 at order ``l``; 04z_st_solution sec:st-dS, sec:st-poles, sec:st-X).

Input data (:class:`ClassData`)
-------------------------------
The per-class results of the diagrams, in the units of :mod:`hepkit_renorm.class_results`: at order ``l`` a class
gives the amplitude ``T Gamma = (i/(16 pi^2))^l sum c[r, k] eta^r / eps^k``. A quantity is a
:class:`~hepkit_renorm.laurent.Readout` of these sums (``quantity: str | Readout`` in :class:`ClassData`); two are
read at one loop:

* ``"pole"`` (:data:`POLE` = ``Readout.pole(1)``): ``N0 = c[0, 1]`` on any samples (``D = 6`` with full spinors
  here). At ghost number 0 it equals ``-V_C`` with ``deltaS^(1) = kappa C``, ``kappa = 1/(16 pi^2 eps)``
  (eq:m-Z1); at ghost number 1 it is ``-V_{b_d C}`` (the pole identity);
* ``"breaking"`` (:data:`BREAKING` = ``Readout.finite()``): ``P N1 = c[1, 1]`` in ``D = 4`` on physical samples;
  ``X_1 = sum P N1`` in units of ``1/(16 pi^2)`` (eq:m-X1).

Providers: :class:`FunctionalData` (local functionals ``C_j`` per pole order, ``X`` and the quadratic pieces ``S_j``:
golden data, or any symbolic result), :class:`KeyData` (one local functional per key ``c[r, k]`` and per
transcendental monomial: synthetic loop data at any order) and :class:`~hepkit_renorm.loopdata.ResolvedLoopData` (the
diagram pipeline, :class:`~hepkit_renorm.class_results.ClassComputer`, resolved in the free parameters). They serve
values at the parameter point of a fingerprinter and as polynomials in the free parameters (:func:`data_rows`;
:func:`hepkit_renorm.parametric.parametric_rows` for functionals), which is what an exact symbolic result needs.

Units: amplitudes and vertex functions
--------------------------------------
Every provider serves **amplitudes** in the units ``(i/(16 pi^2))^l`` of the order (graphs with ``L_G < l`` loops
after :meth:`~hepkit_renorm.laurent.Laurent.in_order`). The counterterms ``C_j``, ``X_l``, the quadratic pieces
``S_j`` and every fitted functional are **vertex functions** in ``(1/(16 pi^2))^l`` (Feynman rule ``i V``): the
amplitude of a vertex function ``V (1/(16 pi^2))^l`` is ``(i/(16 pi^2))^l (-i)^(l-1) V``. Every function below
therefore multiplies each readout ``R`` of the class data by ``i^(l-1)`` (:func:`vertex_phase`, :func:`vertex_rows`)
before it compares it with local functionals, and nowhere else: the vertex function of the data is ``i^(l-1) R``.
At ``l = 1`` the factor is 1 (nothing changes); at ``l = 2`` it is ``i`` (a real two-loop vertex function has an
imaginary class sum, as a one-loop graph with a real counterterm vertex enters the order-2 sum with ``-i``). A
provider declares the order of its units (:func:`data_order`); a step of another order refuses it (``ValueError``).

Order ``l``
-----------
At order ``l`` the ghost-number-0 class sums have poles ``eps^-j``, ``j = 1..l``, and ``deltaS^(l) = (1/(16
pi^2))^l sum_j C_j eps^-j`` with ``C_j`` the fit of ``-i^(l-1) pole(j)`` (``GENERAL_BOOKKEEPING`` 2.3, whose class
sums are vertex functions: ``-pole(j)`` there). At ``l = 1`` every function below does exactly what it did before
(same bases, rows, salts and requests: the one-loop bytes do not change). From ``l = 2`` on (DESIGN 5.1,
``MODEL_REPRESENTATION`` 1.6-1.7):

* every fit is made on the all-order basis (:func:`hepkit_renorm.bases.all_order_basis`, barred four-dimensional and
  hatted elements, certified complete), over the classes of :meth:`OrderContext.fit_classes` (the four-dimensional
  classes and the classes of the all-order enumeration, which also has the classes with hatted structures only), with
  fingerprints in ``D = 6, 8, 10`` jointly (:data:`FIT_DIMENSIONS`, DESIGN S22), the solution required unique;
* every fit is then **verified** on independent samples (fresh momenta and polarisations, over a prime that no
  reconstruction of the fit can have used: :func:`verification_field`) in every fit dimension and in a check
  dimension above them (default ``max(D) + 2``): an operator in the data that no fit row sees, or a coefficient the
  fit cannot determine, is a :class:`MatchingError` naming the classes, never a silently dropped component (outside
  review ``general/external2_astra.md``, risk 4);
* the transcendental channel of the data is matched monomial by monomial: the monomials of
  :meth:`~hepkit_renorm.laurent.Constants.allowed` of the order (``zeta3`` from ``l = 3``) are fitted as channels of
  their own; any other monomial is refused (:class:`MatchingError` in :func:`match_singular`,
  :class:`~hepkit_renorm.laurent.NonLocalReadout` in :func:`match_local`), naming the classes;
* the one-loop gates "four-dimensional limit ``b``-closed" and "spanned by the field and parameter directions" become
  diagnostics (``SingularResult.diagnostics``): from two loops ``P deltaS^(l)`` may have non-invariant
  four-dimensional components (``MODEL_REPRESENTATION`` 1.6).

Outputs
-------
* :func:`match_singular`: the coefficients of ``C`` on the d-dimensional singular basis (continued ``Q`` plus the
  evanescent operators), its four-dimensional limit, the statement that the limit is ``b``-closed (all relations
  that ``b`` imposes on the coefficients hold: the cross-class conditions of sec:st-dS), its decomposition on the
  derived field and parameter directions (the renormalisation constants: bare ``Phi_0 = Z_Phi^(1/2) Phi`` for
  every field multiplet with its source as ``Z_Phi^(-1/2)``, ``p_0 = p + delta p``; for fermions only the physical
  chirality), and the split of the evanescent part into ``b_d``-closed and non-closed operators.
* :func:`pole_identity`: ``N0 + V_{b_d C} = 0`` class by class at ghost number 1; at order ``l`` per pole order
  ``j``: ``i^(l-1) pole(j) + V_{b_d C_j} + V_{S_j} = 0`` with ``S_j`` the coefficient of ``eps^-j`` of
  ``[S_q(C)]^(l)`` without its loop factor (:func:`quadratic_by_pole_order`; report sec:m-algorithm step 8,
  ``GENERAL_BOOKKEEPING`` 2.4 item 1, unprojected).
* :func:`match_local`: the vertex function ``i^(l-1) R`` of any readout ``R`` (or sum of readouts) of the class data
  on the all-order basis, per channel (the remainders of bookkeeping B* at ``L >= 2``, fitted per diagonal order
  from sums of per-key data).
* :func:`match_breaking`: ``X_l`` in the basis ``N``, the condition ``b X = 0`` on the ghost-number-2 classes, and
  the anomaly analysis: the components of ``X`` outside ``b(span Q)`` (zero exactly when ``X`` is ``b``-exact;
  since ``b X = 0`` they represent its class in the cohomology of ``b``, linear in the anomaly traces), and on
  request the dimension of that cohomology. For the Standard Model it is 13: besides the anomaly directions it
  contains abelian-ghost terms ``omega_B x`` (gauge-invariant operators), which the abelian ghost equation (N4)
  excludes.
* :func:`match_remainder`: the evanescent part ``Evan[sum N_1]`` of the ghost-number-1 classes (eq:m-LP, the
  remainder ``hatDelta^(l)`` of bookkeeping B), on the complete hatted basis of the classes it is asked for, sterile
  chirality included (:func:`evanescent_basis`).

Exactness: every number is exact over ``GF(p)``; symbolic coefficients are reconstructed with
:func:`hepkit_renorm.parametric.reconstruct` on the graded supports derived by
:class:`~hepkit_renorm.parametric.ParameterSpace`. Results are deterministic (fixed seeds).
"""

from __future__ import annotations

import functools
import itertools
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from fractions import Fraction
from typing import Protocol, runtime_checkable

import numpy as np
from symbolica import Expression

from . import linalg
from . import tensors as tn
from .baction import yukawa_class, yukawa_direction
from .bases import (
    AllOrderBasis,
    BasisElement,
    FlavourStructures,
    OperatorBasis,
    SingularBasis,
    all_order_basis,
    all_order_classes,
    breaking_basis,
    counterterm_basis,
    singular_basis,
)
from .brst import BRST
from .class_results import physical_samples
from .classes import dimension_bound, leg_classes, spinor_chirality
from .exact import PrimeField, default_field
from .fingerprint import Fingerprinter, Samples, is_zero
from .flavour import FIELD_RENORMALISATION, Structure, flavour_role
from .functional import Density, Derivation, FieldImage, LocalFunctional, Occurrence
from .laurent import BREAKING, POLE, RATIONAL, Constants, Laurent, NonLocalReadout, Readout
from .parametric import ParameterSpace, ParametricMatrix, Polynomial, parametric_rows, reconstruct
from .spec import Model

__all__ = [
    "BREAKING",
    "FIT_DIMENSIONS",
    "POLE",
    "AnomalyReport",
    "BreakingResult",
    "ClassData",
    "CombinedData",
    "Direction",
    "FunctionalData",
    "KeyData",
    "LocalMatch",
    "MatchingError",
    "OrderContext",
    "PoleFit",
    "PoleIdentity",
    "RemainderResult",
    "SingularResult",
    "amplitude_phase",
    "anomalous_dimensions",
    "beta_functions",
    "combine",
    "constant_matrices",
    "data_order",
    "data_rows",
    "evanescent_basis",
    "failing_classes",
    "feynman_gauge",
    "field_directions",
    "match_breaking",
    "match_local",
    "match_remainder",
    "match_singular",
    "parameter_directions",
    "pole_identity",
    "quadratic_by_pole_order",
    "verification_field",
    "vertex_phase",
    "vertex_rows",
]

FIT_DIMENSIONS = (6, 8, 10)
"""Fingerprint dimensions of the fits of order ``l >= 2`` (DESIGN S22), used jointly: every hatted structure of a
class (at most four vector objects) is separated already at ``D = 6`` on every one-family Standard-Model class
(``bases_complete`` F4); ``8`` and ``10`` are the basis's own dimensions (:data:`~hepkit_renorm.bases.
ALL_ORDER_DIMENSIONS`). The verification of a fit adds a check dimension above them (module docstring)."""


class MatchingError(ValueError):
    """Loop data that do not lie in the span of the basis (classes listed in ``classes``)."""

    def __init__(self, message: str, classes: Sequence[tuple[str, ...]] = ()) -> None:
        super().__init__(message + (f": {list(classes)}" if classes else ""))
        self.classes = list(classes)


# ---------------------------------------------------------------------------------------------- units
def _i_power(sign: int, n: int, fp: Fingerprinter) -> int:
    """The image of ``(sign i)^n`` over the prime of ``fp`` with its embedding of ``i``."""
    p = fp.field.p
    return pow(int(fp.rep.i) * sign % p, n, p)


def vertex_phase(order: int, fp: Fingerprinter) -> int:
    """The image of ``i^(order-1)`` over the prime of ``fp`` (with its embedding of ``i``): a readout ``R`` of class
    data of order ``l`` (an amplitude in ``(i/(16 pi^2))^l``) is the vertex function ``i^(l-1) R`` in ``(1/(16
    pi^2))^l`` (module docstring, 'Units'). 1 at order 1."""
    return _i_power(1, order - 1, fp)


def amplitude_phase(order: int, fp: Fingerprinter) -> int:
    """The image of ``(-i)^(order-1)``, the inverse of :func:`vertex_phase`: the amplitude, in the units of the order,
    of a vertex function in ``(1/(16 pi^2))^l`` (:class:`FunctionalData`)."""
    return _i_power(-1, order - 1, fp)


def data_order(data: object) -> int | None:
    """The order ``l`` of the units ``(i/(16 pi^2))^l`` a class-data provider serves, when it declares it: its
    ``order`` (:class:`FunctionalData`, :class:`KeyData`), the order of its
    :class:`~hepkit_renorm.class_results.ClassComputer` (``computer.order``:
    :class:`~hepkit_renorm.loopdata.ResolvedLoopData`), the common order of the providers of a :class:`CombinedData`
    (``ValueError`` if they differ); ``None`` for a provider that declares none (it is taken to serve the order of the
    step that reads it)."""
    if isinstance(data, CombinedData):
        orders = {data_order(d) for d in [data.default, *data.providers.values()]} - {None}
        if len(orders) > 1:
            raise ValueError(f"combined class data in the units of several orders {sorted(orders)}")
        return orders.pop() if orders else None
    order = getattr(data, "order", None)
    if order is None and getattr(data, "computer", None) is not None:
        order = getattr(data.computer, "order", None)
    return order if isinstance(order, int) else None


def _check_units(ctx: OrderContext, data: object) -> None:
    order = data_order(data)
    if order is not None and order != ctx.order:
        raise ValueError(
            f"class data in the units (i/(16 pi^2))^{order} of order {order} for a step of order {ctx.order} "
            "(module docstring, 'Units'; FunctionalData(..., order=l))"
        )


@functools.lru_cache(maxsize=None)
def verification_field(max_primes: int) -> PrimeField:
    """The prime of the verification of a fit (:func:`_verify`): the first prime of
    :func:`~hepkit_renorm.linalg.prime_fields` after the ``max_primes`` primes a reconstruction may use, so that the
    verification never evaluates over a prime of the fit."""
    return next(itertools.islice(linalg.prime_fields(), max_primes, None))


# ---------------------------------------------------------------------------------------------- data providers
@runtime_checkable
class ClassData(Protocol):
    """Summed loop data of the classes (module docstring)."""

    def values(
        self, quantity: str | Readout, fields: tuple[str, ...], fp: Fingerprinter, samples: Samples
    ) -> np.ndarray:
        """Values of ``quantity`` (a :class:`~hepkit_renorm.laurent.Readout`, or its name ``"pole"`` /
        ``"breaking"``, :meth:`~hepkit_renorm.laurent.Readout.of`) on ``samples`` at the parameter point of ``fp``."""


class FunctionalData:
    """Class data generated by local functionals (vertex functions), served as a back-end serves loop data: amplitudes
    in the units ``(i/(16 pi^2))^order`` (module docstring, 'Units'), i.e. ``(-i)^(order-1)`` times the vertex
    functions below (``order`` 1: the vertex functions themselves).

    ``counterterm``: ``C`` (a functional: ``deltaS^(l) = (1/(16 pi^2))^l C/eps``) or ``{j: C_j}`` (``deltaS^(l) =
    (1/(16 pi^2))^l sum_j C_j eps^-j``, d-dimensional, ``1 <= j <= order``); it gives the poles ``pole(j)``, as vertex
    functions ``-V_{C_j}`` at ghost number 0 and ``-V_{b_d C_j} - V_{S_j}`` at ghost number 1 (``b_d C_j`` computed
    unless ``counterterm_variation`` gives it, a functional for ``j = 1`` or ``{j: ...}``; ``quadratic`` ``{j: S_j}``,
    the coefficient of ``eps^-j`` of ``[S_q(C)]^(l)`` without the loop factor, :func:`quadratic_by_pole_order`); a
    pole order without a functional is zero. ``breaking`` ``X`` (``X_l`` in units of ``(1/(16 pi^2))^l``) gives the
    breaking data ``V_X`` (:data:`BREAKING`). The data are rational: every transcendental channel is zero. Other
    readouts (``kf``, ``at_eta_eps``) are not defined by these functionals (``ValueError``; :class:`KeyData` serves
    them)."""

    def __init__(
        self,
        brst: BRST,
        counterterm: LocalFunctional | Mapping[int, LocalFunctional] | None = None,
        breaking: LocalFunctional | None = None,
        counterterm_variation: LocalFunctional | Mapping[int, LocalFunctional] | None = None,
        quadratic: Mapping[int, LocalFunctional] | None = None,
        *,
        order: int = 1,
    ) -> None:
        if order < 1:
            raise ValueError("order >= 1")
        self.brst = brst
        self.order = order
        self.counterterm = counterterm
        self.counterterms = _by_pole_order(counterterm)
        self.breaking = breaking
        self._variations = _by_pole_order(counterterm_variation) or {}
        self.quadratic = {int(j): f for j, f in (quadratic or {}).items()}
        poles = list(self.counterterms or {}) + list(self._variations) + list(self.quadratic)
        if any(j < 1 or j > order for j in poles):
            raise ValueError(f"pole orders of order {order} are 1..{order}, not {sorted(set(poles))}")

    def _factor(self, sign: int, fp: Fingerprinter) -> int:
        """``sign`` times the image of ``(-i)^(order-1)`` (vertex function -> amplitude in the units of the order)."""
        if self.order == 1:
            return sign
        return sign * amplitude_phase(self.order, fp) % fp.field.p

    def variation_of(self, j: int) -> LocalFunctional | None:
        """``b_d C_j`` (given or computed; ``None`` without ``C_j``)."""
        if j in self._variations:
            return self._variations[j]
        c = (self.counterterms or {}).get(j)
        if c is None:
            return None
        self._variations[j] = LocalFunctional.integrate(self.brst.b_d(c))
        return self._variations[j]

    @property
    def variation(self) -> LocalFunctional | None:
        """``b_d C`` of the simple pole (``j = 1``)."""
        return self.variation_of(1)

    def _functional(self, quantity: str | Readout, fields: Sequence[str]) -> tuple[LocalFunctional | None, int]:
        g = sum(self.brst.fields[n].ghost_number for n in fields)
        quantity = Readout.of(quantity)
        if quantity.kind == "pole":
            if self.counterterms is None and not self.quadratic and not self._variations:
                return None, -1
            j = quantity.j
            if g == 0:
                return (self.counterterms or {}).get(j, _ZERO), -1
            parts = [f for f in (self.variation_of(j), self.quadratic.get(j)) if f is not None]
            if not parts:
                return _ZERO, -1
            return (parts[0] if len(parts) == 1 else LocalFunctional.integrate(parts[0] + parts[1])), -1
        if quantity.kind == "finite":
            return self.breaking, 1
        raise ValueError(f"the functional data define the readouts pole(j) and finite() only, not {quantity}")

    def values(
        self, quantity: str | Readout, fields: tuple[str, ...], fp: Fingerprinter, samples: Samples
    ) -> np.ndarray:
        f, sign = self._functional(quantity, fields)
        if f is None:
            raise ValueError(f"no functional for {quantity!r} on {fields}")
        if f is _ZERO or Readout.of(quantity).monomial != RATIONAL:
            return np.zeros(samples.n, dtype=np.int64)
        return fp.functional(f, samples) * self._factor(sign, fp) % fp.field.p

    def parametric(
        self,
        quantity: str | Readout,
        fields: tuple[str, ...],
        fp: Fingerprinter,
        space: ParameterSpace,
        samples: Samples,
    ) -> ParametricMatrix:
        f, sign = self._functional(quantity, fields)
        if f is None:
            raise ValueError(f"no functional for {quantity!r} on {fields}")
        if f is _ZERO or Readout.of(quantity).monomial != RATIONAL:
            return ParametricMatrix(fp.field, (samples.n, 1), {})
        return parametric_rows(fp, space, [f], [(fields, samples)]).scale(self._factor(sign, fp))


_ZERO = object()
"""Marker of an absent pole order in :class:`FunctionalData` (zero data)."""


def _by_pole_order(f: LocalFunctional | Mapping[int, LocalFunctional] | None) -> dict[int, LocalFunctional] | None:
    if f is None:
        return None
    if isinstance(f, Mapping):
        return {int(j): g for j, g in f.items()}
    return {1: f}


class KeyData:
    """Class data given by local functionals per key: ``c[r, k] = V_{F[r, k]}`` on every class (``keys``), and per
    transcendental monomial ``t`` the part ``V_{F_t[r, k]}`` (``transcendental``), in the units ``(i/(16
    pi^2))^order`` of the order (amplitudes, module docstring 'Units'). ``lower`` ``{L: {(r, k): F}}``, ``1 <= L <
    order``: rational per-key data of graphs with ``L`` loops (their other orders in counterterm vertices) in their
    own units ``(i/(16 pi^2))^L``, added after :meth:`~hepkit_renorm.laurent.Laurent.in_order` exactly as
    :class:`~hepkit_renorm.class_results.ClassComputer` sums the graphs of a class. A readout is applied exactly as to
    loop data (:meth:`~hepkit_renorm.laurent.Readout.value` with :meth:`~hepkit_renorm.laurent.Constants.allowed` of
    ``order``): a monomial outside the allowed set raises :class:`~hepkit_renorm.laurent.NonLocalReadout`, a readout
    that needs complete finite parts raises :class:`~hepkit_renorm.backend.BookkeepingError` unless ``exact``. Used
    for synthetic order-``l`` data (tests, reference slices given as per-key functionals)."""

    def __init__(
        self,
        order: int,
        keys: Mapping[tuple[int, int], LocalFunctional],
        transcendental: Mapping[str, Mapping[tuple[int, int], LocalFunctional]] | None = None,
        *,
        exact: bool = False,
        lower: Mapping[int, Mapping[tuple[int, int], LocalFunctional]] | None = None,
    ) -> None:
        if order < 1:
            raise ValueError("order >= 1")
        self.order = order
        self.keys = dict(keys)
        self.transcendental = {t: dict(per) for t, per in (transcendental or {}).items()}
        if RATIONAL in self.transcendental:
            raise ValueError(f"{RATIONAL!r} names the rational part, not a transcendental monomial")
        self.exact = exact
        self.lower = {int(L): dict(per) for L, per in (lower or {}).items()}
        if any(L < 1 or L >= order for L in self.lower):
            raise ValueError(f"graphs of lower loop number have 1 <= L < {order}, not {sorted(self.lower)}")

    def laurent(self, fields: tuple[str, ...], fp: Fingerprinter, samples: Samples) -> Laurent:
        """The data of one class on the samples (values at the parameter point of ``fp``): the order-``l`` keys plus
        every lower loop number after :meth:`~hepkit_renorm.laurent.Laurent.in_order`."""

        def vals(per: Mapping[tuple[int, int], LocalFunctional]) -> dict:
            return {rk: np.asarray(fp.functional(f, samples), dtype=np.int64) % fp.field.p for rk, f in per.items()}

        trans = {t: vals(per) for t, per in self.transcendental.items()}
        total = Laurent(self.order, fp.field, samples.n, vals(self.keys), trans, self.exact)
        for L, per in sorted(self.lower.items()):
            total = total + Laurent(L, fp.field, samples.n, vals(per), {}, self.exact).in_order(self.order, fp)
        return total

    def _in_order_factor(self, loops: int, fp: Fingerprinter) -> int:
        """The factor by which :meth:`~hepkit_renorm.laurent.Laurent.in_order` takes data of ``loops`` loops to the
        order (read off a unit datum, so that both serving paths use the one definition of the units)."""
        unit = Laurent(loops, fp.field, 1, {(0, 0): np.ones(1, dtype=np.int64)})
        return int(unit.in_order(self.order, fp).coefficients[(0, 0)][0]) % fp.field.p

    def values(
        self, quantity: str | Readout, fields: tuple[str, ...], fp: Fingerprinter, samples: Samples
    ) -> np.ndarray:
        lau = self.laurent(fields, fp, samples)
        return Readout.of(quantity).value(lau, Constants.allowed(self.order)) % fp.field.p

    def parametric(
        self,
        quantity: str | Readout,
        fields: tuple[str, ...],
        fp: Fingerprinter,
        space: ParameterSpace,
        samples: Samples,
    ) -> ParametricMatrix:
        readout = Readout.of(quantity)
        # the checks of Readout.apply (exact data, admitted monomials) on the values at the point of fp
        readout.apply(self.laurent(fields, fp, samples), Constants.allowed(self.order))
        p = fp.field.p
        groups = [(self.keys if readout.monomial == RATIONAL else self.transcendental.get(readout.monomial, {}), 1)]
        if readout.monomial == RATIONAL:
            groups += [(per, self._in_order_factor(L, fp)) for L, per in sorted(self.lower.items())]
        out = None
        for per, factor in groups:
            parts = [per[rk] for rk in readout.keys(per)]
            if not parts:
                continue
            total = parts[0] if len(parts) == 1 else LocalFunctional.integrate(sum(parts[1:], parts[0]))
            rows = parametric_rows(fp, space, [total], [(fields, samples)]).padded(len(space))
            rows = rows if factor == 1 else rows.scale(factor % p)
            out = rows if out is None else _matrix_sum([out, rows])
        return out if out is not None else ParametricMatrix(fp.field, (samples.n, 1), {})


class CombinedData:
    """Class data from several providers: ``providers[class]`` for the listed classes, ``default`` for the others
    (e.g. loop data for a selection of classes and golden data elsewhere)."""

    def __init__(self, default: ClassData, providers: Mapping[tuple[str, ...], ClassData]) -> None:
        self.default = default
        self.providers = dict(providers)

    def _pick(self, fields: tuple[str, ...]) -> ClassData:
        return self.providers.get(tuple(fields), self.default)

    def values(self, quantity: str, fields: tuple[str, ...], fp: Fingerprinter, samples: Samples) -> np.ndarray:
        return self._pick(fields).values(quantity, fields, fp, samples)

    def parametric(
        self, quantity: str, fields: tuple[str, ...], fp: Fingerprinter, space: ParameterSpace, samples: Samples
    ) -> ParametricMatrix:
        return data_rows(self._pick(fields), quantity, fp, space, [(tuple(fields), samples)])


def data_rows(
    data: ClassData,
    quantity: str,
    fp: Fingerprinter,
    space: ParameterSpace,
    blocks: Sequence[tuple[tuple[str, ...], Samples]],
) -> ParametricMatrix:
    """The data of ``quantity`` on the sample blocks ``(class, samples)``, stacked in block order, as polynomials in
    the free parameters of ``space`` (a one-column :class:`~hepkit_renorm.parametric.ParametricMatrix`): from
    ``data.parametric`` when the provider has it, else from ``data.values`` at the point of ``fp`` (then every
    parameter of ``space`` must be fixed)."""
    parts = []
    for cls, smp in blocks:
        if hasattr(data, "parametric"):
            parts.append(data.parametric(quantity, cls, fp, space, smp).padded(len(space)))
        elif len(space):
            raise NotImplementedError(
                "loop data are values at one parameter point: fix every parameter of the "
                "ParameterSpace (an exact result at that point)"
            )
        else:
            parts.append(ParametricMatrix.from_values(fp.field, data.values(quantity, cls, fp, smp)))
    if not parts:
        return ParametricMatrix(fp.field, (0, 1), {})
    return ParametricMatrix.vstack(parts)


def _in_vertex_units(rows: ParametricMatrix, order: int, fp: Fingerprinter) -> ParametricMatrix:
    """Rows of a readout times :func:`vertex_phase` (unchanged at order 1)."""
    return rows if order == 1 else rows.scale(vertex_phase(order, fp))


def vertex_rows(
    ctx: OrderContext,
    data: ClassData,
    quantity: str | Readout,
    fp: Fingerprinter,
    blocks: Sequence[tuple[tuple[str, ...], Samples]],
) -> ParametricMatrix:
    """:func:`data_rows` of ``quantity`` as vertex functions of the order of ``ctx``: ``i^(l-1)`` times the readout
    (module docstring, 'Units'; at ``l = 1`` exactly :func:`data_rows`). Refuses data in the units of another order
    (:func:`data_order`)."""
    _check_units(ctx, data)
    return _in_vertex_units(data_rows(data, quantity, fp, ctx.space, blocks), ctx.order, fp)


# ---------------------------------------------------------------------------------------------- context
def feynman_gauge(model: Model) -> dict[str, int]:
    """``{name: 1}`` for the parameter that is the gauge-fixing parameter (Feynman gauge, as in the diagrams);
    empty if the gauge-fixing parameter is a number."""
    xi = model.gauge_fixing.xi
    for name in model.parameters:
        if model.param(name) == xi:
            return {name: 1}
    return {}


class OrderContext:
    """Everything an order-``l`` step shares: the model, ``BRST``, the parameter space, the bases (built on first
    use), fingerprinters and sample blocks per prime (deterministic: ``seed``).

    ``fixed`` defaults to Feynman gauge (the gauge-fixing parameter set to 1, as in the diagrams); pass all
    parameters at rational values for a computation at one point (loop data). ``exhaustive``: the all-order bases of
    the order-``l`` fits (:meth:`all_order`) are certified in both directions (``all_order_basis(...,
    exhaustive=True)``: no candidate outside their span, besides the split counts; minutes for the Standard Model at
    ghost number 1, once per context).
    """

    def __init__(
        self,
        model: Model,
        order: int = 1,
        *,
        brst: BRST | None = None,
        fixed: Mapping[str, Fraction | int] | None = None,
        Q: OperatorBasis | None = None,
        N: OperatorBasis | None = None,
        singular: SingularBasis | None = None,
        seed: int = 0,
        margin: int = 4,
        exhaustive: bool = True,
    ) -> None:
        if order < 1:
            raise ValueError("the order of a step is l >= 1")
        self.model = model
        self.order = order
        self.brst = brst or BRST(model)
        self.space = ParameterSpace(model, self.brst.action, feynman_gauge(model) if fixed is None else fixed)
        self.seed = seed
        self.margin = margin
        self.exhaustive = exhaustive
        self._Q, self._N, self._singular = Q, N, singular
        self._fps: dict[tuple[int, int, int], Fingerprinter] = {}
        self._cache: dict[tuple, object] = {}

    # ------------------------------------------------------------------ bases
    @property
    def Q(self) -> OperatorBasis:
        if self._Q is None:
            self._Q = counterterm_basis(self.model, order=self.order)
        return self._Q

    def is_Q(self, basis: OperatorBasis) -> bool:
        """True if ``basis`` is the context's own ``Q`` (without building it)."""
        return basis is self._Q

    @property
    def N(self) -> OperatorBasis:
        if self._N is None:
            self._N = breaking_basis(self.model, order=self.order)
        return self._N

    @property
    def singular(self) -> SingularBasis:
        if self._singular is None:
            self._singular = singular_basis(self.Q)
        return self._singular

    # ------------------------------------------------------------------ evaluation set-up
    def fingerprinter(self, field_: PrimeField, dimension: int, i_sign: int = 1) -> Fingerprinter:
        key = (field_.p, dimension, i_sign)
        if key not in self._fps:
            self._fps[key] = Fingerprinter(
                self.model, field_, dimension, seed=self.seed, values=self.space.fixed, i_sign=i_sign
            )
        return self._fps[key]

    def blocks(
        self, fp: Fingerprinter, counts: Sequence[tuple[tuple[str, ...], int]], salt: int, physical: bool = False
    ) -> list[tuple[tuple[str, ...], Samples]]:
        out = []
        for cls, n in counts:
            smp = fp.samples(list(cls), n, salt)
            out.append((cls, physical_samples(fp, smp) if physical else smp))
        return out

    def cached(self, key: tuple, build):
        if key not in self._cache:
            self._cache[key] = build()
        return self._cache[key]

    def replace_cached(self, key: tuple, value) -> None:
        self._cache[key] = value

    def rows(
        self,
        fp: Fingerprinter,
        functionals: Sequence[LocalFunctional],
        blocks: Sequence[tuple[tuple[str, ...], Samples]],
    ) -> ParametricMatrix:
        return parametric_rows(fp, self.space, functionals, blocks)

    def classes(self, ghost_number: int) -> list[tuple[str, ...]]:
        return [c.fields for c in leg_classes(self.model, ghost_number)]

    def fit_classes(self, ghost_number: int) -> list[tuple[str, ...]]:
        """The classes on which an order-``l >= 2`` fit is made and checked: the union of the leg classes with full
        Dirac legs (:func:`hepkit_renorm.classes.leg_classes`, ``physical=False``) and the field multisets of the
        all-order enumeration (:func:`hepkit_renorm.bases.all_order_classes`, which also lists the classes with
        hatted structures only), in canonical order (built once)."""

        def build() -> list[tuple[str, ...]]:
            found = {c.fields for c in leg_classes(self.model, ghost_number, physical=False)}
            found |= {c for c, _ in all_order_classes(self.model, ghost_number)}
            order = self.model.fields.order
            return sorted(found, key=lambda c: (len(c), [order(n) for n in c]))

        return self.cached(("fit_classes", ghost_number), build)

    def all_order(self, ghost_number: int) -> AllOrderBasis:
        """The all-order basis of a ghost number (:func:`hepkit_renorm.bases.all_order_basis`), built once. Its
        operators are written on the one-generation form of the model; a fit on it needs a one-generation model
        (``NotImplementedError`` otherwise: direct open-index components of flavoured functionals are not
        implemented, ``bases_complete`` report 10). Certified in both directions unless the context was built with
        ``exhaustive=False``."""
        if self.model.generations != 1:
            raise NotImplementedError(
                f"order-l fits on the all-order basis need a one-generation model ({self.model.name!r} has "
                f"{self.model.generations} generations)"
            )
        return self.cached(
            ("all_order", ghost_number),
            lambda: all_order_basis(self.model, ghost_number, exhaustive=self.exhaustive),
        )

    def channels(self) -> list[str]:
        """The channels a readout of this order is fitted in: the rational part and every transcendental monomial of
        :meth:`~hepkit_renorm.laurent.Constants.allowed` (``zeta3`` from ``l = 3``)."""
        return [RATIONAL] + sorted(Constants.allowed(self.order))

    def b_d_image(self, element) -> LocalFunctional:
        """``b_d`` of a basis element (cached by name)."""
        return self.cached(
            ("b_d_element", element.name), lambda: LocalFunctional.integrate(self.brst.b_d(element.functional))
        )

    def b_image(self, element) -> LocalFunctional:
        """``b`` (four-dimensional) of a basis element (cached by name)."""
        return self.cached(
            ("b_element", element.name), lambda: LocalFunctional.integrate(self.brst.b(element.functional))
        )

    @property
    def flavour(self) -> FlavourStructures:
        """The flavour structures of the order (:class:`~hepkit_renorm.bases.FlavourStructures`)."""
        return self.cached(("flavour",), lambda: FlavourStructures(self.model, self.order))

    def n_structures(self, leg_class) -> int:
        """The dimension of the space of local functionals of a leg class (:class:`~hepkit_renorm.classes.
        LegClass`) at this order: its Lorentz and group structures times its independent flavour structures."""
        return leg_class.n_structures * self.flavour.count(leg_class.fields, 2 - len(leg_class.fields))

    def structure_counts(self, ghost_number: int) -> list[tuple[tuple[str, ...], int]]:
        """``(class, number of structures + margin)`` for every leg class of a ghost number: enough rows to
        represent any functional of the class exactly (:meth:`n_structures`)."""
        return self.cached(
            ("counts", ghost_number),
            lambda: [(c.fields, self.n_structures(c) + self.margin) for c in leg_classes(self.model, ghost_number)],
        )

    @property
    def complex_parameters(self) -> bool:
        """True if the model has a complex or matrix-valued parameter: coefficients are then reconstructed as complex
        numbers (both embeddings of ``i``), and a real result is returned with real coefficients."""
        return any(not p.real for p in self.model.parameters.values())

    def reconstruct(
        self, prepare, supports: Sequence[Sequence[tuple[int, ...]]], *, max_primes: int = 6
    ) -> list[Polynomial]:
        """:func:`~hepkit_renorm.parametric.reconstruct` with complex values for a model with complex parameters
        (:attr:`complex_parameters`), each coefficient real (a ``Fraction``) where its imaginary part vanishes."""
        if not self.complex_parameters:
            return reconstruct(prepare, supports, self.space, max_primes=max_primes, seed=self.seed)
        polys = reconstruct(prepare, supports, self.space, max_primes=max_primes, seed=self.seed, complex_values=True)
        return [{e: (c if c[1] else c[0]) for e, c in poly.items()} for poly in polys]

    def directions(self) -> list[Direction]:
        """The derived field and parameter directions of the order (:func:`field_directions`,
        :func:`parameter_directions`), built once."""
        action = self.brst.action
        return self.cached(
            ("directions",),
            lambda: (
                field_directions(self.model, action, order=self.order)
                + parameter_directions(self.model, action, order=self.order)
            ),
        )

    def support(self, element: LocalFunctional) -> list[tuple[int, ...]]:
        """The support of the coefficient of ``element`` in an order-``l`` functional (grade ``2 l``, excess 0);
        the constant monomial when every parameter is fixed."""
        if not len(self.space):
            return [()]
        grade, excess = self.space.grade(element)
        return self.space.support(2 * self.order - grade, excess)


def _counts(
    elements: Sequence[BasisElement],
    classes: Sequence[tuple[str, ...]],
    margin: int,
) -> list[tuple[tuple[str, ...], int]]:
    per = {c: margin for c in classes}
    for e in elements:
        for c in e.classes:
            if c in per:
                per[c] += 1
    return [(c, per[c]) for c in classes]


# ---------------------------------------------------------------------------------------------- directions
@dataclass(frozen=True)
class Direction:
    """A derived generator of closed directions: ``kind`` ``"field"`` (``O_Phi[M]``, coefficient ``delta Z / 2``
    along the hermitian matrix ``M``) or ``"parameter"`` (``dS_0/dp`` along ``T``, coefficient the component of
    ``delta p``); ``fields`` the fields it rescales (``+1``) and the sources (``-1``).

    Flavour (module docstring, 'Flavour'): ``constant`` is the renormalisation constant the direction belongs to
    (``"Z[Q]"``, ``"d[y_u]"``), ``structure`` the flavour structure ``W`` (``None`` without flavour), ``part``
    ``+1`` or ``-1`` (field: ``M = (W + W^dagger)/2`` or ``i (W - W^dagger)/2``; parameter: ``delta p = c W`` or
    ``i c W``). Without flavour ``constant == name``, ``structure is None``, ``part == 1``."""

    name: str
    kind: str
    functional: LocalFunctional
    fields: tuple[tuple[str, int], ...] = ()
    constant: str = ""
    structure: Structure | None = None
    part: int = 1

    def __post_init__(self) -> None:
        if not self.constant:
            object.__setattr__(self, "constant", self.name)


def _chiral_image(
    model: Model,
    name: str,
    labels: tuple[Expression, ...],
    factor: Expression | int = 1,
    slots: tuple[Expression, ...] | None = None,
) -> Density:
    """``factor P_c Psi`` (``factor Psi Pbar_c`` for ``Psibar``) on the spinor slot, ``factor`` times the field
    otherwise; the occurrence carries ``slots`` (default ``labels``; with flavour the image has a new flavour
    label)."""
    fi = model.fields[name]
    slots = labels if slots is None else slots
    spin = [k for k, s in enumerate(fi.slots) if s.space.kind == "spinor"]
    if fi.kind not in ("fermion", "fermion_bar") or not spin:
        return Density.monomial(model.fields, factor, Occurrence(name, slots))
    k = spin[0]
    inner = tn.fresh(tn.SPINOR)
    proj = tn.PL if spinor_chirality(model, fi) == "L" else tn.PR
    slots = slots[:k] + (inner,) + slots[k + 1 :]
    coeff = proj(labels[k], inner) if fi.kind == "fermion" else proj(inner, labels[k])
    return Density.monomial(model.fields, coeff * factor, Occurrence(name, slots))


def _hermitian_combinations(structures: Sequence[Structure]) -> list[tuple[Structure, int]]:
    """``(W, +1)`` for ``(W + W^dagger)/2`` and ``(W, -1)`` for ``i (W - W^dagger)/2`` over the pairs ``{W,
    W^dagger}`` of a conjugation-closed list (a self-conjugate ``W`` once, with ``+1``), in list order."""
    out: list[tuple[Structure, int]] = []
    seen: set[Structure] = set()
    for w in structures:
        if w in seen:
            continue
        conj = w.conjugate()
        seen.update({w, conj})
        out.append((w, 1))
        if conj != w:
            out.append((w, -1))
    return out


def _matrix_factor(
    flavour: FlavourStructures, structure: Structure, part: int, start: Expression, end: Expression
) -> Expression:
    """The tensor ``M_{start end}`` of the hermitian matrix ``(W + W^dagger)/2`` (``part = 1``; ``W`` if
    self-conjugate) or ``i (W - W^dagger)/2`` (``part = -1``)."""
    w = flavour.expression(structure, [start], [end])
    conj = structure.conjugate()
    if conj == structure:
        return w
    wd = flavour.expression(conj, [start], [end])
    half = Expression.num(1) / 2
    return ((w + wd) * half if part == 1 else tn.I * (w - wd) * half).expand()


def _field_image(
    model: Model,
    flavour: FlavourStructures,
    action: LocalFunctional,
    members: Sequence[str],
    inverse: Sequence[str],
    structure: Structure | None,
    part: int,
) -> LocalFunctional:
    """``O[M] = int (M Phi dS_0/dPhi + ...)``: every member ``Phi -> M Phi`` (``Phibar -> Phibar M`` for a leg that
    transforms like ``fbar``, :func:`~hepkit_renorm.flavour.flavour_role`), the ``inverse`` fields (sources,
    antighost, auxiliary field) ``-M``; ``structure is None``: ``M = 1`` (no flavour slot or one generation)."""
    images = {}
    for sign, names in ((1, members), (-1, inverse)):
        for name in names:
            labels = model.slot_labels(name)
            role = flavour_role(model, name) if structure is not None else None
            if role is None:
                factor, slots = Expression.num(sign), labels
            else:
                a, b = labels[-1], tn.fresh(tn.FLAVOUR(model.generations))
                start, end = (a, b) if role == "end" else (b, a)
                factor, slots = sign * _matrix_factor(flavour, structure, part, start, end), labels[:-1] + (b,)
            if sign == 1:
                images[name] = FieldImage(labels, _chiral_image(model, name, labels, factor, slots))
            else:
                images[name] = FieldImage(labels, Density.monomial(model.fields, factor, Occurrence(name, slots)))
    return LocalFunctional.integrate(Derivation(0, images)(action))


def _by_degree_list(structures: Mapping[int, Sequence[Structure]]) -> list[Structure]:
    return [w for k in sorted(structures) for w in structures[k]]


def _suffix(structure: Structure | None, part: int) -> str:
    """The name suffix of a direction along a structure (none for the trivial structure, as basis names)."""
    if structure is None or not structure.degree:
        return ""
    return f"{{{'i ' if part == -1 else ''}{structure}}}"


def field_directions(model: Model, action: LocalFunctional, *, order: int = 1) -> list[Direction]:
    """``O_Phi = int (Phi dS_0/dPhi - Phi^* dS_0/dPhi^*)`` for every field multiplet that is renormalised: the
    gauge field and the ghost of each factor, every fermion multiplet (physical chirality, field and conjugate)
    and every scalar multiplet (field and conjugate), each with its BRST source (report eq:sts-bare); the
    antighost and the auxiliary field of a factor scale inversely to its gauge field, like its source, so that
    the shifted source ``rhotilde = rho + d omegabar`` scales as a whole (the gauge-fixing parameter is not
    rescaled: its classes with auxiliary legs are never compared). In ``d`` dimensions a fermion direction
    also contains the evanescent kinetic term ``psibar dhat chi + chibar dhat psi``, which the counterterm does not
    contain (the sterile partner is not rescaled); the directions are compared in four dimensions.

    Flavour (``order``: the loop order that bounds the structures): a flavoured multiplet ``f`` has one direction
    ``O_f[M]`` per hermitian matrix ``M`` of :func:`_hermitian_combinations` over the independent structures from
    ``f`` to ``f`` (:class:`~hepkit_renorm.bases.FlavourStructures`; ``Z_f`` hermitian,
    :data:`~hepkit_renorm.flavour.FIELD_RENORMALISATION`), ``f -> (1 + M/2) f``, ``fbar -> fbar (1 + M/2)``,
    sources inversely; every other multiplet has its direction times each trace structure that its grade allows."""
    if FIELD_RENORMALISATION != "hermitian":
        raise NotImplementedError(f"field renormalisation convention {FIELD_RENORMALISATION!r}")
    flavour = FlavourStructures(model, order)
    groups: dict[str, list[str]] = {}
    partners: dict[str, list[str]] = {}
    for name, fi in model.fields.items():
        if fi.kind in ("gauge", "ghost"):
            groups.setdefault(name, []).append(name)
        elif fi.kind in ("fermion", "fermion_bar", "scalar", "scalar_conj"):
            groups.setdefault(fi.multiplet, []).append(name)
        elif fi.kind in ("antighost", "auxiliary") and fi.factor is not None:
            partners.setdefault(fi.factor, []).append(name)
    out = []
    for key, members in groups.items():
        inverse = [model.fields[n].source for n in members if model.fields[n].source is not None]
        if model.fields[members[0]].kind == "gauge":
            inverse += partners.get(model.fields[members[0]].factor, [])  # rhotilde = rho + d omegabar scales as rho
        signed = tuple((n, 1) for n in members) + tuple((n, -1) for n in inverse)
        name = f"Z[{key}]"
        image = _field_image(model, flavour, action, members, inverse, None, 1)
        if image.is_zero():
            continue
        if not flavour.active:
            out.append(Direction(name, "field", image, signed))
            continue
        grade = flavour.grade(image)
        if any(flavour_role(model, n) for n in members):
            pair = tuple(sorted(members, key=model.fields.order))
            ws = _by_degree_list(flavour.by_degree(pair, grade))
            for w, part in _hermitian_combinations(ws):
                f = _field_image(model, flavour, action, members, inverse, w, part)
                out.append(Direction(name + _suffix(w, part), "field", f, signed, name, w, part))
        else:
            for k, ws in sorted(flavour.by_degree((), grade).items()):
                for w in ws:
                    f = image if not k else LocalFunctional.integrate(image.scale(flavour.expression(w, (), ())))
                    out.append(Direction(name + _suffix(w, 1), "field", f, signed, name, w, 1))
    return out


def parameter_directions(model: Model, action: LocalFunctional, *, order: int = 1) -> list[Direction]:
    """``dS_0/dp`` for every coupling and real parameter except the gauge-fixing parameter (the coefficient is
    ``delta p``; the gauge fixing is not renormalised).

    Flavour (``order`` bounds the structures): a real scalar parameter has ``dS_0/dp x T`` for each trace
    structure ``T`` its grade allows (``delta p = sum_T c_T T``); a flavour matrix ``y`` has, for each independent
    structure ``T`` from its row to its column multiplet, the directions ``T . dS_0/dy + h.c.`` (``part = 1``) and
    ``i T . dS_0/dy + h.c.`` (``part = -1``) of :func:`~hepkit_renorm.baction.yukawa_direction` (``delta y =
    sum_T (a_T + i b_T) T``); a complex scalar parameter (one generation) has ``y dS_0/dy + h.c.`` and ``i y
    dS_0/dy + h.c.`` (``delta y = (a + i b) y``, structure ``None``)."""
    flavour = FlavourStructures(model, order)
    out = []
    names = [f.coupling for f in model.factors.values()] + [n for n, p in model.parameters.items() if p.real]
    for name in names:
        if model.param(name) == model.gauge_fixing.xi:
            continue
        sym = model.param(name)
        deriv = LocalFunctional.integrate(action.map_coefficients(lambda c, s=sym: c.derivative(s).expand()))
        if deriv.is_zero():
            continue
        if not flavour.active:
            out.append(Direction(f"d[{name}]", "parameter", deriv))
            continue
        for k, ws in sorted(flavour.by_degree((), flavour.grade(deriv)).items()):
            for w in ws:
                f = deriv if not k else LocalFunctional.integrate(deriv.scale(flavour.expression(w, (), ())))
                out.append(Direction(f"d[{name}]" + _suffix(w, 1), "parameter", f, (), f"d[{name}]", w, 1))
    for name, par in model.parameters.items():
        if model.is_matrix(name):
            cls = yukawa_class(model, name)
            ws = _by_degree_list(flavour.by_degree(cls, 2 - len(cls)))
            for w in ws:
                for part in (1, -1):
                    f = yukawa_direction(model, action, name, w, phase=part == -1)
                    out.append(
                        Direction(
                            f"d[{name}]{{{'i ' if part == -1 else ''}{w}}}", "parameter", f, (), f"d[{name}]", w, part
                        )
                    )
        elif not par.real:
            for part in (1, -1):
                f = yukawa_direction(model, action, name, phase=part == -1)
                if not f.is_zero():
                    out.append(
                        Direction(
                            f"d[{name}]{{{'i ' if part == -1 else ''}{name}}}",
                            "parameter",
                            f,
                            (),
                            f"d[{name}]",
                            None,
                            part,
                        )
                    )
    return out


# ---------------------------------------------------------------------------------------------- the singular counterterm
@dataclass
class PoleFit:
    """One pole order ``j`` of ``deltaS^(l) = (1/(16 pi^2))^l sum_j C_j eps^-j``: ``C_j = sum_alpha c_alpha E_alpha``
    on ``elements`` (``coefficients[name]``: rational polynomial ``c_alpha``; ``transcendental[t][name]``: the part
    multiplying the monomial ``t``, only for monomials with a non-zero part)."""

    context: OrderContext
    order: int
    elements: list
    coefficients: dict[str, Polynomial]
    transcendental: dict[str, dict[str, Polynomial]] = field(default_factory=dict)

    def functional(self, monomial: str = RATIONAL) -> LocalFunctional:
        """The rational part of ``C_j`` (or the part multiplying the monomial ``monomial``) as a local functional."""
        coeffs = self.coefficients if monomial == RATIONAL else self.transcendental.get(monomial, {})
        return combine(self.context, self.elements, coeffs)

    def channels(self) -> dict[str, dict[str, Polynomial]]:
        """``{channel: coefficients}``: the rational part (``"1"``) and every transcendental monomial."""
        return {RATIONAL: self.coefficients, **self.transcendental}


@dataclass
class SingularResult:
    """``deltaS^(l) = (1/(16 pi^2))^l sum_j C_j eps^-j``; the top-level fields describe ``C = C_j`` of
    :attr:`pole_order` (``j = 1`` whenever the simple pole was fitted), ``C = sum_alpha c_alpha S_alpha``.

    ``coefficients[name]``: polynomial ``c_alpha``; ``four_dimensional[name]``: the coefficients of the
    four-dimensional elements (``Q`` at ``l = 1``, the barred elements of the all-order basis from ``l = 2``; the
    four-dimensional limit is ``sum c_alpha Q_alpha``); ``constants[name]``: the coefficients on the derived
    directions (``Z[...]``: ``delta Z_Phi``, i.e. twice the coefficient of ``O_Phi``; ``d[p]``: ``delta p``), all
    without the factor ``(1/(16 pi^2))^l / eps``, read from ``j = 1`` only; ``evanescent``: ``{name: (polynomial,
    b_d-closed)}``; ``closure_rank``: number of independent linear conditions that ``b`` imposes on the
    four-dimensional coefficients (all hold at ``l = 1``); ``fit_rows``: number of exact equations matched.

    Order ``l`` (module docstring): ``poles`` holds every fitted pole order (``{1: ...}`` at ``l = 1``);
    ``basis`` the all-order basis of the fit (``None`` at ``l = 1``); ``diagnostics`` the one-loop gates as
    statements (``"four_dimensional_b_closed"``, ``"spanned_by_directions"``; empty at ``l = 1``, where they are
    errors); ``noninvariant``: the coefficients of the four-dimensional elements that carry the non-invariant part
    of ``P C_1`` when :func:`match_singular` was given them (``noninvariant_elements``), so that ``P C_1 = sum_d z_d
    D_d + sum noninvariant``; ``constants`` is empty from ``l = 2`` when ``P C_1`` is not spanned by the directions and
    no such elements were named (the split of a non-invariant pole is a convention, not fixed by the data);
    ``transcendental_constants[t]`` / ``transcendental_noninvariant[t]``: the same for the part of ``C_1`` multiplying
    the monomial ``t`` (``zeta3`` from three loops), only where non-zero. ``constants_computed``: whether the
    constants were determined (always at ``l = 1``; from ``l = 2`` only as above); when it is False the readers of
    the constants (:meth:`matrices`, :meth:`relative`, :func:`beta_functions`, :func:`anomalous_dimensions`) raise
    :class:`MatchingError` with the reason (:meth:`require_constants`), so that "not determined" is never read as
    zero.
    """

    context: OrderContext
    elements: list
    coefficients: dict[str, Polynomial]
    four_dimensional: dict[str, Polynomial]
    constants: dict[str, Polynomial]
    evanescent: dict[str, tuple[Polynomial, bool]]
    directions: list[Direction]
    closure_rank: int
    fit_rows: int
    unmatched_directions: list[str] = field(default_factory=list)
    pole_order: int = 1
    poles: dict[int, PoleFit] = field(default_factory=dict)
    basis: AllOrderBasis | None = None
    diagnostics: dict[str, bool] = field(default_factory=dict)
    noninvariant: dict[str, Polynomial] = field(default_factory=dict)
    four_elements: list | None = None
    transcendental_constants: dict[str, dict[str, Polynomial]] = field(default_factory=dict)
    transcendental_noninvariant: dict[str, dict[str, Polynomial]] = field(default_factory=dict)
    constants_computed: bool = False

    def require_constants(self) -> None:
        """Raise :class:`MatchingError` naming the reason unless the renormalisation constants were determined
        (:attr:`constants_computed`)."""
        if self.constants_computed:
            return
        if 1 not in self.poles:
            reason = (
                f"the result holds the pole order(s) {sorted(self.poles)}; the constants come from the simple pole "
                "(match_singular with pole_order=1 or None)"
            )
        elif not self.diagnostics.get("spanned_by_directions", True):
            reason = (
                "P C_1 is not spanned by the field and parameter directions (diagnostics "
                f"{self.diagnostics}): the split of its non-invariant part is a convention; name the four-dimensional "
                "elements that carry it (match_singular(..., noninvariant_elements=...))"
            )
        else:
            reason = "they were not computed"
        raise MatchingError(f"renormalisation constants of order {self.context.order} not determined: {reason}")

    def functional(self, pole_order: int | None = None) -> LocalFunctional:
        """``C`` (of :attr:`pole_order`, or ``C_j`` of the pole order given) as a local functional (d-dimensional,
        symbolic in the free parameters; rational part)."""
        if pole_order is None or pole_order == self.pole_order:
            return combine(self.context, self.elements, self.coefficients)
        return self.poles[pole_order].functional()

    def four_dimensional_functional(self) -> LocalFunctional:
        elements = self.context.Q.elements if self.four_elements is None else self.four_elements
        return combine(self.context, elements, self.four_dimensional)

    def relative(self, name: str) -> Expression:
        """``delta p / p`` for a parameter (the report's ``delta Z_{c_r}`` for a gauge coupling); rational part.
        :class:`MatchingError` if the constants were not determined (:meth:`require_constants`)."""
        self.require_constants()
        return (self.context.space.expression(self.constants[f"d[{name}]"]) / self.context.model.param(name)).expand()

    def constant_channels(self) -> list[str]:
        """The channels of the constants: the rational part (``"1"``) and every transcendental monomial with a
        non-zero part (``zeta3`` from three loops)."""
        return [RATIONAL] + sorted(self.transcendental_constants)

    def matrices(self, monomial: str = RATIONAL) -> dict[str, dict[str, Polynomial]]:
        """The renormalisation constants as flavour tensors: ``{constant: {structure: coefficient}}`` with
        ``constant = sum_W coefficient_W W`` (module docstring, 'Flavour'): ``Z[f]`` the hermitian ``delta Z_f``,
        ``d[y]`` the complex ``delta y`` of a matrix, ``d[p]`` a scalar parameter with its trace copies. Keys are
        ``str(W)`` (``"1"`` for the trivial structure and without flavour; the parameter's name for a complex scalar
        parameter, ``delta y = c y``); coefficients are polynomials, complex (``(re, im)``) where the imaginary
        part is non-zero. Without flavour every constant is ``{"1": constants[name]}``. ``monomial``: the part
        multiplying a transcendental monomial (:meth:`constant_channels`; default the rational part).
        :class:`MatchingError` if the constants were not determined (:meth:`require_constants`)."""
        self.require_constants()
        if monomial == RATIONAL:
            return constant_matrices(self.directions, self.constants)
        return constant_matrices(self.directions, self.transcendental_constants.get(monomial, {}))


_Complex = tuple[Fraction, Fraction]


def _structure_key(structure: Structure | None, fallback: str = "1") -> str:
    return fallback if structure is None or not structure.degree else str(structure)


def constant_matrices(
    directions: Sequence[Direction], constants: Mapping[str, Polynomial]
) -> dict[str, dict[str, Polynomial]]:
    """:meth:`SingularResult.matrices` for given directions and their coefficients (``constants[direction.name]``:
    ``delta Z`` along ``M`` for a field direction, the real coefficient for a parameter direction)."""
    half = Fraction(1, 2)
    acc: dict[str, dict[str, dict[tuple[int, ...], _Complex]]] = {}

    def add(constant: str, key: str, poly: Polynomial, factor: _Complex) -> None:
        target = acc.setdefault(constant, {}).setdefault(key, {})
        for e, c in poly.items():
            re, im = c if isinstance(c, tuple) else (Fraction(c), Fraction(0))
            value = (re * factor[0] - im * factor[1], re * factor[1] + im * factor[0])
            old = target.get(e, (Fraction(0), Fraction(0)))
            target[e] = (old[0] + value[0], old[1] + value[1])

    for d in directions:
        acc.setdefault(d.constant, {})
        poly = constants.get(d.name, {})
        w = d.structure
        if d.kind == "parameter" and w is None and d.name != d.constant:  # complex scalar: delta y = c y
            fallback = d.constant[2:-1]
            add(d.constant, fallback, poly, (Fraction(1), Fraction(0)) if d.part == 1 else (Fraction(0), Fraction(1)))
        elif d.kind == "parameter" or w is None or w.conjugate() == w:
            add(
                d.constant,
                _structure_key(w),
                poly,
                (Fraction(1), Fraction(0)) if d.part == 1 else (Fraction(0), Fraction(1)),
            )
        else:  # (W + W^dag)/2 or i (W - W^dag)/2
            wd = w.conjugate()
            if d.part == 1:
                add(d.constant, _structure_key(w), poly, (half, Fraction(0)))
                add(d.constant, _structure_key(wd), poly, (half, Fraction(0)))
            else:
                add(d.constant, _structure_key(w), poly, (Fraction(0), half))
                add(d.constant, _structure_key(wd), poly, (Fraction(0), -half))
    out: dict[str, dict[str, Polynomial]] = {}
    for constant, per in acc.items():
        out[constant] = {}
        for key, poly in per.items():
            clean: Polynomial = {e: (c if c[1] else c[0]) for e, c in poly.items() if c != (0, 0)}
            if clean:
                out[constant][key] = clean
    return out


def beta_functions(singular: SingularResult, monomial: str = RATIONAL) -> dict[str, dict[str, Polynomial]]:
    """``beta_p = mu dp/dmu`` at order ``l`` in units of ``(1/(16 pi^2))^l``: ``2 l delta p`` (leading pole, Euler
    homogeneity of the loop weight), per parameter as a flavour tensor (:meth:`SingularResult.matrices`; a matrix
    ``beta_y = sum_W beta_W W``); ``monomial``: the part multiplying a transcendental monomial
    (:meth:`SingularResult.constant_channels`). :class:`MatchingError` if the constants of ``singular`` were not
    determined (:meth:`SingularResult.require_constants`: never zeros in their place)."""
    return _scaled_constants(singular, "d[", 2 * singular.context.order, monomial)


def anomalous_dimensions(singular: SingularResult, monomial: str = RATIONAL) -> dict[str, dict[str, Polynomial]]:
    """``gamma_Phi = (1/2) mu d ln Z_Phi / d mu`` at order ``l`` in units of ``(1/(16 pi^2))^l``: ``-l delta
    Z_Phi``, per field multiplet as a (hermitian) flavour tensor (:meth:`SingularResult.matrices`; ``monomial`` and
    the refusal as :func:`beta_functions`)."""
    return _scaled_constants(singular, "Z[", -singular.context.order, monomial)


def _scaled_constants(
    singular: SingularResult, prefix: str, factor: int, monomial: str = RATIONAL
) -> dict[str, dict[str, Polynomial]]:
    out = {}
    for name, per in singular.matrices(monomial).items():
        if name.startswith(prefix):
            out[name[2:-1]] = {
                k: {
                    e: ((c[0] * factor, c[1] * factor) if isinstance(c, tuple) else c * factor) for e, c in poly.items()
                }
                for k, poly in per.items()
            }
    return out


def combine(
    ctx: OrderContext,
    elements: Sequence[BasisElement],
    coefficients: Mapping[str, Polynomial],
) -> LocalFunctional:
    """``sum_alpha c_alpha E_alpha`` over ``elements`` with the coefficients ``coefficients[name]`` (polynomials in the
    free parameters of ``ctx.space``; absent or empty ones are zero), integrated."""
    total = Density(ctx.model.fields)
    for e in elements:
        poly = coefficients.get(e.name)
        if poly:
            total = total + e.functional.scale(ctx.space.expression(poly))
    return LocalFunctional.integrate(total)


def _solve_point(a: np.ndarray, b: np.ndarray, field_: PrimeField, blocks_layout, what: str) -> np.ndarray:
    try:
        return linalg.solve(a, b, field_, require_unique=True)
    except linalg.InconsistentSystemError:
        bad = failing_classes(a, b, field_, blocks_layout)
        raise MatchingError(f"{what}: the data are not in the span of the basis", bad) from None


def failing_classes(a, b, field_, layout) -> list[tuple[str, ...]]:
    """The classes whose own rows of ``a x = b`` (``layout``: ``(class, number of rows)`` in row order) have no
    solution over ``field_``."""
    bad, start = [], 0
    for cls, n in layout:
        try:
            linalg.solve(a[start : start + n], b[start : start + n], field_)
        except linalg.InconsistentSystemError:
            bad.append(cls)
        start += n
    return bad


def match_singular(
    ctx: OrderContext,
    data: ClassData,
    *,
    pole_order: int | None = None,
    dimensions: Sequence[int] | None = None,
    max_primes: int = 6,
    verify: bool | None = None,
    check_dimension: int | None = None,
    check_samples: int = 2,
    noninvariant_elements: Sequence[str] = (),
) -> SingularResult:
    """Match the ghost-number-0 poles onto a basis: ``C_j`` = the fit of ``-i^(l-1) pole(j)``, the pole as a vertex
    function (module docstring, 'Units'; ``-pole(j)`` at ``l = 1``).

    Order 1 (``ctx.order == 1``): the simple pole on the singular basis (continued ``Q`` plus the evanescent
    operators) in ``dimensions`` (default ``(6,)``), the four-dimensional limit required ``b``-closed and decomposed
    on the field and parameter directions (the renormalisation constants), exactly as before order ``l``.

    Order ``l >= 2``: every pole order ``j = 1..l`` (or only ``pole_order``) on the whole ghost-number-0 all-order
    basis, per channel (rational part and every monomial of ``Constants.allowed(l)``), in ``dimensions`` jointly
    (default :data:`FIT_DIMENSIONS`), over :meth:`OrderContext.fit_classes`, the solution unique; then verified on
    independent samples (``verify``, default on from ``l = 2``; ``check_dimension`` default ``max(dimensions) + 2``,
    ``check_samples`` per class) (module docstring). From the simple pole: the diagnostics "four-dimensional part
    ``b``-closed" and "spanned by the directions", and the constants (per channel) when ``P C_1`` is spanned by the
    directions, or with the non-invariant part on the four-dimensional elements named in ``noninvariant_elements``
    (``SingularResult.noninvariant``; the decomposition must then be unique, else :class:`MatchingError`); otherwise
    ``SingularResult.constants_computed`` is False and :func:`beta_functions`, :func:`anomalous_dimensions`,
    :meth:`SingularResult.matrices` and :meth:`SingularResult.relative` refuse the result (:class:`MatchingError`
    with the reason), never zeros. Data outside the span of the basis, a basis the rows do not separate, non-local
    data (a monomial outside ``Constants.allowed(l)``) and a fit that the verification contradicts raise
    :class:`MatchingError` with the classes."""
    _check_units(ctx, data)
    if ctx.order == 1:
        if pole_order not in (None, 1):
            raise ValueError(f"order 1 has the simple pole only, not pole order {pole_order}")
        dims = (6,) if dimensions is None else tuple(dimensions)
        result = _match_singular_one_loop(ctx, data, dims, max_primes)
        if verify:
            _verify(
                ctx,
                data,
                (POLE,),
                -1,
                result.elements,
                {RATIONAL: result.coefficients},
                ctx.classes(0),
                dims,
                max(dims) + 2 if check_dimension is None else check_dimension,
                check_samples,
                salt=11,
                what="singular counterterm",
                refuse=MatchingError,
                max_primes=max_primes,
            )
        return result
    orders = list(range(1, ctx.order + 1)) if pole_order is None else [pole_order]
    if any(j < 1 or j > ctx.order for j in orders):
        raise ValueError(f"pole orders of order {ctx.order} are 1..{ctx.order}, not {pole_order}")
    dims = FIT_DIMENSIONS if dimensions is None else tuple(dimensions)
    basis = ctx.all_order(0)
    elements = list(basis.elements)
    classes = ctx.fit_classes(0)
    poles = {}
    for j in orders:
        fitted = _fit(
            ctx,
            data,
            (Readout.pole(j),),
            -1,
            elements,
            classes,
            dimensions=dims,
            salt=11,
            what=f"singular counterterm, pole eps^-{j}",
            refuse=MatchingError,
            verify=True if verify is None else verify,
            check_dimension=check_dimension,
            check_samples=check_samples,
            max_primes=max_primes,
            complex_values=ctx.complex_parameters,
        )
        trans = {t: c for t, c in fitted.items() if t != RATIONAL and any(c.values())}
        poles[j] = PoleFit(ctx, j, elements, fitted[RATIONAL], trans)
    lead = 1 if 1 in poles else orders[0]
    coeffs = poles[lead].coefficients
    four_elements = [e for e in elements if e.four_dimensional]
    result = SingularResult(
        ctx,
        elements,
        coeffs,
        {e.name: coeffs[e.name] for e in four_elements},
        {},
        {},
        [],
        0,
        len(dims) * sum(n for _, n in _counts(elements, classes, ctx.margin)) * len(orders),
        pole_order=lead,
        poles=poles,
        basis=basis,
        four_elements=four_elements,
    )
    if lead == 1:
        _invariant_part(ctx, result, tuple(noninvariant_elements), max_primes)
        result.evanescent = {
            e.name: (coeffs[e.name], is_zero(ctx.model, ctx.b_d_image(e), dimensions=(4, 6, 8)))
            for e in elements
            if e.hatted and coeffs[e.name]
        }
    elif noninvariant_elements:
        raise ValueError("noninvariant_elements split the simple pole: fit pole order 1")
    return result


def _poly_at(poly: Polynomial, point: np.ndarray, field_: PrimeField, i_value: int) -> int:
    """The image of a polynomial with rational or Gaussian-rational (``(re, im)``) coefficients at a point, with
    ``i_value`` the image of ``i``."""
    p = field_.p
    total = 0
    for e, c in poly.items():
        re, im = c if isinstance(c, tuple) else (c, 0)
        value = (field_(re) + field_(im) * i_value) % p
        for x, k in zip(point, e):
            value = value * pow(int(x), int(k), p) % p
        total = (total + value) % p
    return total


def _invariant_part(
    ctx: OrderContext, result: SingularResult, noninvariant_elements: tuple[str, ...], max_primes: int
) -> None:
    """Order ``l >= 2``: the diagnostics of ``P C_1`` and its decomposition on the field and parameter directions
    (``result`` is completed in place; :func:`match_singular`)."""
    four = list(result.four_elements or [])
    names4 = [e.name for e in four]
    unknown = [n for n in noninvariant_elements if n not in names4]
    if unknown:
        raise ValueError(f"noninvariant_elements must be four-dimensional basis elements: {unknown}")
    comp = [names4.index(n) for n in noninvariant_elements]
    directions = ctx.directions()
    result.directions = directions
    channels = result.poles[1].channels()
    space = ctx.space
    layout4 = _counts(four, sorted({c for e in four for c in e.classes}, key=ctx.fit_classes(0).index), ctx.margin)
    counts1 = ctx.structure_counts(1)

    def rows(field_: PrimeField, i_sign: int):
        fp4 = ctx.fingerprinter(field_, 4, i_sign)
        qblocks = ctx.blocks(fp4, layout4, salt=17)
        qm = ctx.rows(fp4, [e.functional for e in four], qblocks)
        dm = ctx.rows(fp4, [d.functional for d in directions], qblocks)
        bq = ctx.rows(fp4, [ctx.b_image(e) for e in four], ctx.blocks(fp4, counts1, salt=13))
        return qm, dm, bq, fp4.rep.i

    def coordinates(coeffs: Mapping[str, Polynomial], point, field_, i_value) -> np.ndarray:
        return np.array([_poly_at(coeffs[n], point, field_, i_value) for n in names4], dtype=np.int64)

    # analysis at one point: ranks, closure, spanned (deterministic seed)
    f0 = default_field()
    p0 = f0.p
    point0 = space.random_points(f0, 1, seed=ctx.seed + 404)[0] if len(space) else np.zeros(0, int)
    qm, dm, bq, i0 = rows(f0, 1)
    dirs = linalg.solve(qm.at(point0), dm.at(point0), f0)
    ind = linalg.independent_columns(dirs, f0)
    b0 = bq.at(point0)
    result.closure_rank = linalg.rank(b0, f0)
    closed, spanned = True, True
    for coeffs in channels.values():
        cq = coordinates(coeffs, point0, f0, i0)
        closed = closed and not np.any(b0.astype(object) @ cq.astype(object) % p0)
        spanned = spanned and linalg.column_space_contains(dirs[:, ind], cq, f0)
    result.diagnostics = {"four_dimensional_b_closed": bool(closed), "spanned_by_directions": bool(spanned)}
    result.unmatched_directions = [d.name for k, d in enumerate(directions) if k not in set(ind)]
    if not spanned and not comp:
        return
    unit = np.eye(len(four), dtype=np.int64)[:, comp]
    m0 = np.concatenate([dirs[:, ind], unit], axis=1)
    if linalg.rank(m0, f0) != m0.shape[1]:
        raise MatchingError(
            f"the non-invariant elements {list(noninvariant_elements)} are not independent of the field and "
            "parameter directions: the split of P C_1 is not unique"
        )
    nz, nc = len(ind), len(comp)

    def prepare(field_: PrimeField, i_sign: int):
        qm, dm, bq, i_value = rows(field_, i_sign)

        def evaluate(point: np.ndarray) -> np.ndarray:
            p = field_.p
            d = linalg.solve(qm.at(point), dm.at(point), field_)
            m = np.concatenate([d[:, ind], np.eye(len(four), dtype=np.int64)[:, comp]], axis=1)
            out = []
            for coeffs in channels.values():
                cq = coordinates(coeffs, point, field_, i_value)
                try:
                    x = linalg.solve(m, cq, field_, require_unique=True)
                except linalg.InconsistentSystemError:
                    raise MatchingError(
                        "P C_1 is not spanned by the field and parameter directions and the named non-invariant "
                        f"elements {list(noninvariant_elements)}"
                    ) from None
                zz = np.zeros(len(directions), dtype=np.int64)
                zz[ind] = x[:nz]
                for k, dd in enumerate(directions):
                    if dd.kind == "field":
                        zz[k] = 2 * zz[k] % p  # delta Z = 2 x coefficient of O_Phi
                out += [zz, np.asarray(x[nz:], dtype=np.int64)]
            return np.concatenate(out)

        return evaluate

    per = [ctx.support(d.functional) for d in directions] + [ctx.support(four[k].functional) for k in comp]
    polys = ctx.reconstruct(prepare, per * len(channels), max_primes=max_primes)
    width = len(directions) + nc
    for c, t in enumerate(channels):
        chunk = polys[c * width : (c + 1) * width]
        constants = {d.name: chunk[k] for k, d in enumerate(directions)}
        noninvariant = {four[k].name: chunk[len(directions) + j] for j, k in enumerate(comp)}
        if t == RATIONAL:
            result.constants, result.noninvariant = constants, noninvariant
        elif any(constants.values()) or any(noninvariant.values()):
            result.transcendental_constants[t] = constants
            result.transcendental_noninvariant[t] = noninvariant
    result.constants_computed = True


# ---------------------------------------------------------------------------------------------- order-l fits
def _matrix_sum(parts: Sequence[ParametricMatrix]) -> ParametricMatrix:
    total = parts[0]
    for m in parts[1:]:
        terms = dict(total.terms)
        for e, a in m.terms.items():
            terms[e] = (terms[e] + a) % total.field.p if e in terms else a
        total = ParametricMatrix(total.field, total.shape, terms)
    return total


def _data_rows(
    data: ClassData,
    quantity: str | Readout,
    fp: Fingerprinter,
    space: ParameterSpace,
    blocks: Sequence[tuple[tuple[str, ...], Samples]],
    *,
    what: str,
    refuse: type[Exception] = MatchingError,
    order: int = 1,
) -> ParametricMatrix:
    """:func:`data_rows` block by block (the same requests and rows), as vertex functions of ``order``
    (:func:`vertex_phase`); a block whose data carry a transcendental monomial that the order does not admit
    (:class:`~hepkit_renorm.laurent.NonLocalReadout` from the provider) is collected, and all of them are reported
    together: :class:`MatchingError` naming the classes (``refuse``), or :class:`~hepkit_renorm.laurent.NonLocalReadout`
    with the classes in its message."""
    parts, bad, message = [], [], ""
    for block in blocks:
        try:
            parts.append(data_rows(data, quantity, fp, space, [block]))
        except NonLocalReadout as err:
            bad.append(tuple(block[0]))
            message = str(err)
    if bad:
        text = f"{what}: non-local data ({message})"
        if refuse is NonLocalReadout:
            raise NonLocalReadout(f"{text}: {bad}")
        raise MatchingError(text, bad)
    if not parts:
        return ParametricMatrix(fp.field, (0, 1), {})
    return _in_vertex_units(ParametricMatrix.vstack(parts), order, fp)


def _values(
    data: ClassData,
    quantity: Readout,
    fields: tuple[str, ...],
    fp: Fingerprinter,
    samples: Samples,
    *,
    what: str,
    refuse: type[Exception],
    order: int = 1,
) -> np.ndarray:
    """The values of a readout on samples, as vertex functions of ``order`` (:func:`vertex_phase`)."""
    p = fp.field.p
    try:
        values = np.asarray(data.values(quantity, fields, fp, samples), dtype=np.int64) % p
        return values if order == 1 else values.astype(object) * vertex_phase(order, fp) % p
    except NonLocalReadout as err:
        if refuse is NonLocalReadout:
            raise NonLocalReadout(f"{what}: non-local data ({err}): {[fields]}") from None
        raise MatchingError(f"{what}: non-local data ({err})", [fields]) from None


def _prefetch(data: ClassData, fp: Fingerprinter, blocks, resolved: bool) -> None:
    """Batch the requests of loop data (:meth:`~hepkit_renorm.loopdata.ResolvedLoopData.prefetch`) when the provider
    has it."""
    if hasattr(data, "prefetch"):
        from .loopdata import Request  # loopdata imports this module

        data.prefetch([Request(tuple(c), fp, smp, resolved) for c, smp in blocks])


def _components_of(elements: Sequence, classes: Sequence[tuple[str, ...]]) -> list[tuple[list, list[int]]]:
    """The independent blocks of a fit: classes joined by elements that live in several of them; per block its
    classes and element indices."""
    parent = {c: c for c in classes}

    def find(c):
        while parent[c] != c:
            c = parent[c]
        return c

    touching = []
    for e in elements:
        cs = [tuple(c) for c in e.classes if tuple(c) in parent]
        touching.append(cs)
        for a, b in zip(cs, cs[1:]):
            parent[find(a)] = find(b)
    blocks: dict[tuple, tuple[list, list]] = {}
    for c in classes:
        blocks.setdefault(find(c), ([], []))[0].append(c)
    for j, cs in enumerate(touching):
        if cs:
            blocks[find(cs[0])][1].append(j)
    return list(blocks.values())


def _solve_components(
    a: np.ndarray, r: np.ndarray, comps, where: Mapping[tuple, list[int]], field_: PrimeField, what: str
) -> np.ndarray:
    """``a x = r`` block by block (:func:`_components_of`), every block required to have a unique solution."""
    p = field_.p
    x = np.zeros(a.shape[1], dtype=np.int64)
    for cls, cols in comps:
        idx = [k for c in cls for k in where[c]]
        if not cols:
            bad = [c for c in cls if np.any(r[where[c]] % p)]
            if bad:
                raise MatchingError(f"{what}: data in classes without basis elements", bad)
            continue
        sub, rhs = a[np.ix_(idx, cols)], r[idx]
        try:
            x[cols] = linalg.solve(sub, rhs[:, None], field_, require_unique=True)[:, 0]
        except linalg.InconsistentSystemError:
            layout = [(c, len(where[c])) for c in cls]
            raise MatchingError(
                f"{what}: the data are not in the span of the basis",
                failing_classes(sub, rhs[:, None], field_, layout),
            ) from None
        except ValueError as err:  # require_unique: a kernel
            raise MatchingError(f"{what}: the fit rows do not separate the basis elements ({err})", cls) from None
    return x


def _fit(
    ctx: OrderContext,
    data: ClassData,
    readouts: Sequence[Readout],
    sign: int,
    elements: Sequence,
    classes: Sequence[tuple[str, ...]],
    *,
    dimensions: Sequence[int],
    salt: int,
    what: str,
    refuse: type[Exception],
    verify: bool,
    check_dimension: int | None,
    check_samples: int,
    max_primes: int,
    complex_values: bool,
) -> dict[str, dict[str, Polynomial]]:
    """``sign x (sum of the readouts)`` of the class data, as vertex functions (:func:`vertex_phase`), on ``elements``
    (anything with ``name``, ``functional`` and ``classes``), per channel of :meth:`OrderContext.channels`, exact
    polynomials on the graded supports (``{channel: {name: polynomial}}``; module docstring 'Order l'): rows in every
    dimension of ``dimensions`` on every class of ``classes`` (elements per class plus the margin), solved block by
    block with a unique solution, then :func:`_verify` (``verify``)."""
    _check_units(ctx, data)
    space = ctx.space
    channels = ctx.channels()
    classes = [tuple(c) for c in classes]
    known = set(classes)
    orphans = [e.name for e in elements if not any(tuple(c) in known for c in e.classes)]
    if orphans:
        raise ValueError(
            f"{what}: elements in none of the fitted classes (their coefficients are not fixed): {orphans}"
        )
    counts = _counts(elements, classes, ctx.margin)
    comps = _components_of(elements, classes)
    functionals = [e.functional for e in elements]
    n = len(elements)

    def prepare(field_: PrimeField, i_sign: int):
        a_parts, r_parts = [], {t: [] for t in channels}
        where: dict[tuple, list[int]] = {c: [] for c in classes}
        row = 0
        for D in dimensions:
            fp = ctx.fingerprinter(field_, D, i_sign)
            blocks = ctx.blocks(fp, counts, salt=salt)
            _prefetch(data, fp, blocks, True)
            a_parts.append(ctx.rows(fp, functionals, blocks))
            for t in channels:
                per = [
                    _data_rows(data, ro.on(t), fp, space, blocks, what=what, refuse=refuse, order=ctx.order)
                    for ro in readouts
                ]
                r_parts[t].append(_matrix_sum(per).scale(sign))
            for c, smp in blocks:
                where[c].extend(range(row, row + smp.n))
                row += smp.n
        A = ParametricMatrix.vstack(a_parts)
        R = {t: ParametricMatrix.vstack(parts) for t, parts in r_parts.items()}

        def evaluate(point: np.ndarray) -> np.ndarray:
            a = A.at(point)
            return np.concatenate(
                [
                    _solve_components(a, R[t].at(point)[:, 0], comps, where, field_, f"{what} [channel {t}]")
                    for t in channels
                ]
            )

        return evaluate

    supports = [ctx.support(e.functional) for e in elements] * len(channels)
    if complex_values:
        polys = reconstruct(prepare, supports, space, complex_values=True, max_primes=max_primes, seed=ctx.seed)
    else:
        polys = ctx.reconstruct(prepare, supports, max_primes=max_primes)
    fitted = {t: {e.name: polys[c * n + k] for k, e in enumerate(elements)} for c, t in enumerate(channels)}
    if verify:
        _verify(
            ctx,
            data,
            readouts,
            sign,
            elements,
            fitted,
            classes,
            dimensions,
            max(dimensions) + 2 if check_dimension is None else check_dimension,
            check_samples,
            salt=salt,
            what=what,
            refuse=refuse,
            max_primes=max_primes,
        )
    return fitted


def _verify(
    ctx: OrderContext,
    data: ClassData,
    readouts: Sequence[Readout],
    sign: int,
    elements: Sequence,
    fitted: Mapping[str, Mapping[str, Polynomial]],
    classes: Sequence[tuple[str, ...]],
    dimensions: Sequence[int],
    check_dimension: int | None,
    samples: int,
    *,
    salt: int,
    what: str,
    refuse: type[Exception],
    max_primes: int,
) -> None:
    """The fitted functional of every channel against the data (as vertex functions, :func:`vertex_phase`) on
    independent samples (fresh momenta and polarisations: another salt; a prime no reconstruction with
    ``max_primes`` primes uses, :func:`verification_field`) in every fit dimension and in ``check_dimension``
    (``None`` or ``0``: none), at the parameter point of the fingerprinters, on every class of ``classes``. A
    difference is an operator in the data that the fit rows did not see (for instance one that vanishes in the fit
    dimensions, or on the fit's own samples) or a wrong reconstruction: :class:`MatchingError` naming the classes and
    the dimensions."""
    field_ = verification_field(max_primes)
    p = field_.p
    functionals = {t: combine(ctx, elements, coeffs) for t, coeffs in fitted.items()}
    dims = tuple(dimensions) + ((check_dimension,) if check_dimension else ())
    bad: list[tuple[str, ...]] = []
    seen: set[int] = set()
    for D in dims:
        fp = ctx.fingerprinter(field_, D)
        blocks = ctx.blocks(fp, [(tuple(c), samples) for c in classes], salt=salt + 500)
        _prefetch(data, fp, blocks, False)
        for c, smp in blocks:
            for t, F in functionals.items():
                want = np.zeros(smp.n, dtype=object)
                for ro in readouts:
                    got_ro = _values(data, ro.on(t), c, fp, smp, what=what, refuse=refuse, order=ctx.order)
                    want = want + got_ro.astype(object)
                got = np.asarray(fp.functional(F, smp), dtype=object) if not F.is_zero() else 0
                if np.any((got - sign * want) % p):
                    if c not in bad:
                        bad.append(c)
                    seen.add(D)
    if bad:
        raise MatchingError(
            f"{what}: the fit differs from the data on independent samples in D = {sorted(seen)} (an operator the "
            "fit rows do not see, or a wrong reconstruction)",
            bad,
        )


def _match_singular_one_loop(
    ctx: OrderContext, data: ClassData, dimensions: Sequence[int], max_primes: int
) -> SingularResult:
    """Order 1: the ghost-number-0 poles on the singular basis (module docstring), exactly as before order ``l``."""
    model, space = ctx.model, ctx.space
    sing = ctx.singular
    elements = sing.elements
    Q = ctx.Q
    nq = len(Q)
    directions = ctx.directions()
    classes0 = ctx.classes(0)
    counts = _counts(elements, classes0, ctx.margin)
    counts1 = ctx.structure_counts(1)
    layout = [(c, n) for _ in dimensions for c, n in counts]
    info: dict[str, object] = {}

    def prepare(field_: PrimeField, i_sign: int):
        mats, rhs = [], []
        for D in dimensions:
            fp = ctx.fingerprinter(field_, D, i_sign)
            blocks = ctx.blocks(fp, counts, salt=11)
            mats.append(ctx.rows(fp, [e.functional for e in elements], blocks))
            rhs.append(_data_rows(data, POLE, fp, space, blocks, what="singular counterterm"))
        A, R = ParametricMatrix.vstack(mats), ParametricMatrix.vstack(rhs)
        fp4 = ctx.fingerprinter(field_, 4, i_sign)
        # b on the four-dimensional limit: images of Q on the ghost-number-1 classes (closure condition)
        images = ctx.cached(("bQ",), lambda: [LocalFunctional.integrate(ctx.brst.b(e.functional)) for e in Q])
        bq = ctx.rows(fp4, images, ctx.blocks(fp4, counts1, salt=13))
        # the derived directions in Q coordinates: Q fingerprints (D = 4) against the directions
        qblocks = ctx.blocks(fp4, list(Q.layout), salt=17)
        qm = ctx.rows(fp4, Q.functionals, qblocks)
        dm = ctx.rows(fp4, [d.functional for d in directions], qblocks)

        def evaluate(point: np.ndarray) -> np.ndarray:
            p = field_.p
            c = _solve_point(A.at(point), (-R.at(point)) % p, field_, layout, "singular counterterm")[:, 0]
            cq = c[:nq]
            if np.any(bq.at(point) @ cq.astype(object) % p):
                raise MatchingError("the four-dimensional limit of the singular counterterm is not b-closed")
            qa = qm.at(point)
            dirs = linalg.solve(qa, dm.at(point), field_)  # Q coordinates of the directions (columns)
            if "closure_rank" not in info:
                info["closure_rank"] = linalg.rank(bq.at(point), field_)
                info["dir_rank"] = linalg.rank(dirs, field_)
                info["independent"] = linalg.independent_columns(dirs, field_)
            ind = info["independent"]
            try:
                z = linalg.solve(dirs[:, ind], cq, field_)
            except linalg.InconsistentSystemError:
                raise MatchingError(
                    "the four-dimensional limit is not spanned by the field and parameter directions"
                ) from None
            zz = np.zeros(len(directions), dtype=np.int64)
            zz[ind] = z
            for k, d in enumerate(directions):
                if d.kind == "field":
                    zz[k] = 2 * zz[k] % p  # delta Z = 2 x coefficient of O_Phi
            return np.concatenate([c, zz])

        return evaluate

    supports = [ctx.support(e.functional) for e in elements] + [ctx.support(d.functional) for d in directions]
    polys = ctx.reconstruct(prepare, supports, max_primes=max_primes)
    coeffs = {e.name: polys[k] for k, e in enumerate(elements)}
    constants = {d.name: polys[len(elements) + k] for k, d in enumerate(directions)}
    four = {e.name: coeffs[e.name] for e in Q.elements}
    ind = set(info["independent"])
    unmatched = [d.name for k, d in enumerate(directions) if k not in ind]
    closed = {}
    for e in sing.evanescent:
        if coeffs[e.name]:
            image = LocalFunctional.integrate(ctx.brst.b_d(e.functional))
            closed[e.name] = (coeffs[e.name], is_zero(model, image, dimensions=(4, 6, 8)))
    return SingularResult(
        ctx,
        elements,
        coeffs,
        four,
        constants,
        closed,
        directions,
        int(info["closure_rank"]),
        sum(n for _, n in layout),
        unmatched,
        poles={1: PoleFit(ctx, 1, elements, coeffs)},
        constants_computed=True,
    )


# ---------------------------------------------------------------------------------------------- pole identity
@dataclass
class PoleIdentity:
    """``i^(l-1) pole(j) + V_{b_d C_j} + V_{S_j} = 0`` on every ghost-number-1 class (``failed``: the classes where it
    does not hold), checked at ``points`` random parameter points in ``dimension`` (the first of ``dimensions``) and
    every dimension of ``dimensions``; ``pole_order`` ``j``, ``quadratic``: whether ``S_j`` was included;
    ``channels``: the channels checked (rational part and the allowed transcendental monomials). At ``l = 1`` (``j =
    1``, no ``S``): ``N0 + V_{b_d C} = 0``."""

    classes: list[tuple[str, ...]]
    failed: list[tuple[str, ...]]
    dimension: int
    points: int
    pole_order: int = 1
    dimensions: tuple[int, ...] = ()
    quadratic: bool = False
    channels: tuple[str, ...] = (RATIONAL,)

    @property
    def holds(self) -> bool:
        return not self.failed


def pole_identity(
    ctx: OrderContext,
    singular: SingularResult,
    data: ClassData,
    *,
    pole_order: int = 1,
    quadratic: Mapping[int, LocalFunctional | Mapping[str, LocalFunctional]] | None = None,
    dimension: int = 6,
    dimensions: Sequence[int] | None = None,
    samples: int = 2,
    points: int = 2,
    classes: Sequence[tuple[str, ...]] | None = None,
) -> PoleIdentity:
    """The pole identity of sec:m-oneloop at order ``l`` (report sec:m-algorithm step 8; ``GENERAL_BOOKKEEPING`` 2.4
    item 1, unprojected): for the pole order ``j = pole_order`` the ghost-number-1 data ``pole(j)``, as vertex
    functions ``i^(l-1) pole(j)`` (module docstring, 'Units'), equal ``-V_{b_d C_j} - V_{S_j}``, with ``C_j`` from
    ``singular.poles[j]`` and ``S_j`` = ``quadratic[j]`` (the coefficient of ``eps^-j`` of ``[S_q(C)]^(l)`` without the
    loop factor ``(1/(16 pi^2))^l``: :func:`quadratic_by_pole_order` of
    :func:`~hepkit_renorm.quadratic.quadratic_pieces`; a functional, or ``{channel: functional}`` for a part with a
    transcendental monomial; absent: zero), per channel (the rational part and every monomial of
    ``Constants.allowed(l)``), on every class at ``points`` random parameter points.

    The trees are fingerprinted at ``d = D``, while ``[V_T]_{eps^-j}`` needs ``d = 4 - 2 eps`` expanded across the
    pole orders: ``S_j`` and the ``b_d`` images of the elements of ``C_j`` must not contain ``d`` explicitly
    (``NotImplementedError`` naming them), and ``S_j`` must be free of ``pi`` (the loop factor stripped,
    ``ValueError``).

    Order 1, ``j = 1`` without ``quadratic``: exactly the one-loop check (``dimension``, default 6, the
    four-dimensional classes of ``ctx.classes(1)``, the same samples and requests as before order ``l``). Otherwise:
    ``dimensions`` (default ``(6, 8)``) on :meth:`OrderContext.fit_classes` (unless ``classes`` is given)."""
    _check_units(ctx, data)
    field_ = default_field()
    p = field_.p
    legacy = ctx.order == 1 and pole_order == 1 and not quadratic
    if singular.context.order != ctx.order:
        raise ValueError(f"a singular result of order {singular.context.order} in a step of order {ctx.order}")
    if pole_order not in singular.poles:
        raise ValueError(f"the singular result has no fit of the pole order {pole_order}")
    fit = singular.poles[pole_order]
    if legacy:
        dims = (dimension,) if dimensions is None else tuple(dimensions)
        cls = list(classes) if classes is not None else ctx.classes(1)
        channels = [RATIONAL]
    else:
        dims = (6, 8) if dimensions is None else tuple(dimensions)
        cls = list(classes) if classes is not None else ctx.fit_classes(1)
        channels = ctx.channels()
    pts = ctx.space.random_points(field_, points, seed=ctx.seed + 101) if len(ctx.space) else np.zeros((1, 0), int)
    s_j = (quadratic or {}).get(pole_order)
    s_by_channel = s_j if isinstance(s_j, Mapping) else ({RATIONAL: s_j} if s_j is not None else {})
    unknown = set(s_by_channel) - set(channels)
    if unknown:
        raise ValueError(f"quadratic pieces in channels the order does not admit: {sorted(unknown)}")
    if not legacy:
        _refuse_explicit_d(ctx, fit, s_by_channel)
    failed: set[tuple[str, ...]] = set()
    for D in dims:
        fp = ctx.fingerprinter(field_, D)
        blocks = ctx.blocks(fp, [(c, samples) for c in cls], salt=19)
        for t in channels:
            coeffs = fit.channels().get(t, {})
            elements = [e for e in fit.elements if coeffs.get(e.name)]
            quantity = POLE if legacy else Readout.pole(pole_order).on(t)
            R = _data_rows(data, quantity, fp, ctx.space, blocks, what="pole identity", order=ctx.order)
            V = ctx.rows(fp, [ctx.b_d_image(e) if not legacy else _b_d(ctx, e) for e in elements], blocks)
            S = ctx.rows(fp, [s_by_channel[t]], blocks) if t in s_by_channel else None
            for pt in pts:
                c = np.array([_poly_at(coeffs[e.name], pt, field_, fp.rep.i) for e in elements], dtype=object)
                total = R.at(pt)[:, 0].astype(object)
                if elements:
                    total = total + V.at(pt).astype(object) @ c
                if S is not None:
                    total = total + S.at(pt)[:, 0].astype(object)
                total = total % p
                start = 0
                for c_, smp in blocks:
                    if np.any(np.asarray(total[start : start + smp.n], dtype=object) % p):
                        failed.add(c_)
                    start += smp.n
    return PoleIdentity(
        cls,
        sorted(failed, key=lambda c: cls.index(c)),
        dims[0],
        len(pts),
        pole_order,
        dims,
        bool(s_by_channel),
        tuple(channels),
    )


def _b_d(ctx: OrderContext, element) -> LocalFunctional:
    """``b_d`` of an element, computed as the one-loop pole identity always did (not cached in the context)."""
    return LocalFunctional.integrate(ctx.brst.b_d(element.functional))


def _refuse_explicit_d(ctx: OrderContext, fit: PoleFit, s_by_channel: Mapping[str, LocalFunctional]) -> None:
    """The trees of the pole identity must be free of an explicit ``d`` (:func:`pole_identity`) and ``S_j`` free of
    ``pi``."""
    pieces = [f"S_{fit.order}[{t}]" for t, f in s_by_channel.items() if f.expr.contains(tn.d)]
    for t, coeffs in fit.channels().items():
        pieces += [f"b_d {e.name}" for e in fit.elements if coeffs.get(e.name) and ctx.b_d_image(e).expr.contains(tn.d)]
    if pieces:
        raise NotImplementedError(
            f"pole identity of the pole order {fit.order}: {sorted(set(pieces))} contain the dimension d explicitly; "
            "[V_T]_{eps^-j} needs d = 4 - 2 eps expanded across the pole orders (GENERAL_BOOKKEEPING 2.4 item 1), "
            "which is not implemented"
        )
    with_pi = [t for t, f in s_by_channel.items() if f.expr.contains(Expression.PI)]
    if with_pi:
        raise ValueError(
            f"S_{fit.order} contains pi (channels {with_pi}): pass it without the loop factor (1/(16 pi^2))^l "
            "(quadratic_by_pole_order)"
        )


def quadratic_by_pole_order(pieces: Mapping[int, LocalFunctional], order: int) -> dict[int, LocalFunctional]:
    """The quadratic pieces of :func:`pole_identity`: ``{j: S_j}`` from the output ``{e: ...}`` of
    :func:`hepkit_renorm.quadratic.quadratic_pieces` (keyed by the ``eps`` exponent ``e``, carrying the loop factor
    ``(1/(16 pi^2))^order``): the poles ``e = -j < 0``, each times ``(16 pi^2)^order``. ``ValueError`` if ``pi``
    remains (a piece without that loop factor)."""
    if order < 1:
        raise ValueError(f"order >= 1, got {order}")
    unit = (Expression.num(16) * Expression.PI**2) ** order
    out: dict[int, LocalFunctional] = {}
    for e, f in sorted(pieces.items()):
        if e >= 0:
            continue
        g = LocalFunctional.integrate(f.scale(unit))
        if g.expr.contains(Expression.PI):
            raise ValueError(
                f"the quadratic piece of eps^{e} does not carry the loop factor (1/(16 pi^2))^{order}: pi remains"
            )
        out[-e] = g
    return out


# ---------------------------------------------------------------------------------------------- the breaking
@dataclass
class AnomalyReport:
    """The part of ``X`` outside ``b(span Q)``, at the analysis point over ``field``.

    ``complement``: the names of the ``N`` monomials that complete ``b(span Q)`` to ``span N`` (pivots in the order
    of ``N``); ``coefficients``: the components of ``X`` along them (all zero iff ``X`` is ``b``-exact; since
    ``b X = 0`` they represent the class of ``X`` in the cohomology of ``b``, i.e. the anomaly, linear in the
    anomaly traces). ``cohomology``: ``dim ker(b on N) - rank b(span Q)`` (the number of independent anomaly
    directions), computed only on request (it needs ``b N`` on enough rows of every ghost-number-2 class);
    ``image_rank``: ``rank b(span Q)``."""

    complement: list[str]
    coefficients: np.ndarray
    field: PrimeField
    point: np.ndarray
    image_rank: int
    cohomology: int | None = None

    @property
    def anomalous(self) -> bool:
        return bool(np.any(self.coefficients % self.field.p))

    def components(self) -> dict[str, int]:
        """The non-zero components ``{N name: value over the field}``."""
        return {n: int(c) for n, c in zip(self.complement, self.coefficients) if c % self.field.p}


@dataclass
class BreakingResult:
    """``X_l = sum_beta x_beta N_beta`` (``(1/(16 pi^2))^l`` units) at the analysis point (``coordinates`` over
    ``field``), optionally reconstructed (``polynomials``); ``closed``: ``b X = 0`` on every ghost-number-2 class
    that ``b N`` reaches (``closure_rows`` rows); ``anomaly``: the part of ``X`` outside ``b(span Q)``."""

    context: OrderContext
    field: PrimeField
    point: np.ndarray
    coordinates: np.ndarray
    closed: bool
    closure_rows: int
    anomaly: AnomalyReport
    polynomials: dict[str, Polynomial] | None = None

    def functional(self) -> LocalFunctional:
        if self.polynomials is None:
            raise ValueError("reconstruct the coordinates first (match_breaking(..., reconstruct_coordinates=True))")
        return combine(self.context, self.context.N.elements, self.polynomials)


def _breaking_rows(ctx: OrderContext, data: ClassData, fp: Fingerprinter):
    N = ctx.N
    counts = [(c, n) for c, n in N.layout]
    blocks = ctx.blocks(fp, counts, salt=23, physical=True)
    nm = ctx.rows(fp, N.functionals, blocks)
    xr = vertex_rows(ctx, data, BREAKING, fp, blocks)
    return blocks, nm, xr


def _closure_rows(ctx: OrderContext, fp: Fingerprinter, full: bool):
    images = ctx.cached(("bN",), lambda: [LocalFunctional.integrate(ctx.brst.b(e.functional)) for e in ctx.N])
    touching: dict[tuple[str, ...], int] = {}
    for img in images:
        for c in img.leg_classes():
            touching[c] = touching.get(c, 0) + 1
    counts = [
        (c.fields, min(ctx.n_structures(c), touching[c.fields]) + ctx.margin if full else 2)
        for c in leg_classes(ctx.model, 2)
        if c.fields in touching
    ]
    return ctx.rows(fp, images, ctx.blocks(fp, counts, salt=29))


def match_breaking(
    ctx: OrderContext, data: ClassData, *, cohomology: bool = False, reconstruct_coordinates: bool = False
) -> BreakingResult:
    """``X_l`` in the basis ``N``, the consistency condition ``b X = 0`` and the anomaly analysis (module
    docstring) at a random analysis point over the default prime.

    ``b X = 0`` is tested on two samples of every ghost-number-2 class that ``b N`` reaches (a non-zero ``b X``
    is detected with probability ``>= 1 - deg/p`` per sample). ``cohomology=True`` also computes the dimension of
    the cohomology of ``b`` on ``N``, with ``b N`` on as many rows per class as its image can have dimensions
    there (slow for the Standard Model: minutes). ``reconstruct_coordinates`` reconstructs the coordinates as
    complex polynomials in the free parameters."""
    field_ = default_field()
    p = field_.p
    fp = ctx.fingerprinter(field_, 4)
    N, Q = ctx.N, ctx.Q
    blocks, nm, xr = _breaking_rows(ctx, data, fp)
    point = ctx.space.random_points(field_, 1, seed=ctx.seed + 202)[0] if len(ctx.space) else np.zeros(0, int)
    layout = [(c, s.n) for c, s in blocks]
    x = _solve_point(nm.at(point), xr.at(point), field_, layout, "breaking")[:, 0]
    bn = _closure_rows(ctx, fp, cohomology).at(point)
    closed = not np.any(bn.astype(object) @ x.astype(object) % p)
    qimages = ctx.cached(("bQ",), lambda: [LocalFunctional.integrate(ctx.brst.b(e.functional)) for e in Q])
    bq = linalg.solve(nm.at(point), ctx.rows(fp, qimages, blocks).at(point), field_).T  # rows: b Q_alpha
    rank_q = linalg.rank(bq, field_)
    eye = np.eye(len(N), dtype=np.int64)
    piv = linalg.independent_columns(np.concatenate([bq, eye]).T, field_)
    comp = [k - bq.shape[0] for k in piv if k >= bq.shape[0]]
    basis = np.concatenate([bq, eye[comp]])
    ya = linalg.solve(basis.T, x, field_)
    a = np.asarray(ya[bq.shape[0] :], dtype=np.int64)
    dim = None
    if cohomology:
        dim = linalg.nullspace(bn, field_).shape[0] - rank_q
    anomaly = AnomalyReport([N.elements[k].name for k in comp], a, field_, point, rank_q, dim)
    polys = None
    if reconstruct_coordinates:

        def prepare(f: PrimeField, i_sign: int):
            fpp = ctx.fingerprinter(f, 4, i_sign)
            bl, nmm, xrr = _breaking_rows(ctx, data, fpp)
            lay = [(c, s.n) for c, s in bl]
            return lambda pt: _solve_point(nmm.at(pt), xrr.at(pt), f, lay, "breaking")[:, 0]

        supports = [ctx.support(e.functional) for e in N.elements]
        res = reconstruct(prepare, supports, ctx.space, complex_values=True, seed=ctx.seed)
        polys = {e.name: res[k] for k, e in enumerate(N.elements)}
    return BreakingResult(ctx, field_, point, x, closed, bn.shape[0], anomaly, polys)


# ---------------------------------------------------------------------------------------------- bookkeeping B
@dataclass
class RemainderResult:
    """``Evan[sum N_1]`` of the ghost-number-1 classes (eq:m-LP, bookkeeping B) on an evanescent basis of those
    classes: ``elements`` (hatted candidates of :func:`hepkit_renorm.bases.candidates`, reduced in ``D = 6, 8``),
    ``coefficients`` (polynomials), in ``(1/(16 pi^2))^l`` units."""

    context: OrderContext
    elements: list[BasisElement]
    coefficients: dict[str, Polynomial]
    classes: list[tuple[str, ...]]

    def functional(self) -> LocalFunctional:
        return combine(self.context, self.elements, self.coefficients)


def evanescent_basis(
    ctx: OrderContext, classes: Sequence[tuple[str, ...]], dimensions: Sequence[int] = (6, 8)
) -> list[BasisElement]:
    """Independent evanescent local monomials of the given classes (complete hatted basis: hatted derivatives and
    hatted field components, :func:`hepkit_renorm.bases.candidates` with ``hats`` and ``hatted_fields``; at ghost
    number 1 with the sterile chirality on one spinor end as well, ``sterile=True``, so that ``Delta_1`` and the
    sterile components of a remainder are spanned, DESIGN V18), every momentum degree up to the dimension bound,
    reduced by the exact rank of fingerprints in ``dimensions`` jointly."""
    from math import floor

    from .bases import Reducer, candidates

    model = ctx.model
    out: list[BasisElement] = []
    for cls in classes:
        cls = tuple(cls)
        ghost = sum(model.fields[n].ghost_number for n in cls)
        dim = sum((model.fields[n].dimension for n in cls), Fraction(0))
        cands = []
        for degree in range(floor(dimension_bound(model, ghost) - dim) + 1):
            for mono in candidates(model, cls, degree, hats=True, hatted_fields=True, sterile=ghost == 1):
                f = LocalFunctional.integrate(Density.from_monomials(model.fields, [mono]))
                if not f.is_zero():
                    cands.append((degree, f))
        n = len(cands) + ctx.margin
        fps = [Fingerprinter(model, default_field(), D, seed=ctx.seed) for D in dimensions]
        reducer = Reducer([(fp, fp.samples(list(cls), n, salt=41)) for fp in fps])
        for degree, f in cands:
            if reducer.offer(f):
                out.append(
                    BasisElement(
                        f"R{len(out) + 1}[{' '.join(cls)}]",
                        f,
                        tuple(cls),
                        (tuple(cls),),
                        degree,
                        "evanescent",
                        str(f.expr),
                    )
                )
    return out


def match_remainder(
    ctx: OrderContext,
    data: ClassData,
    restoring_functional: LocalFunctional,
    classes: Sequence[tuple[str, ...]],
    *,
    dimensions: Sequence[int] = (6, 8),
    max_primes: int = 6,
) -> RemainderResult:
    """The evanescent part of the ``eta/eps`` coefficients of the ghost-number-1 classes (eq:m-LP):
    ``Evan[sum N_1] = sum N_1 - V_{X_l}`` in ``D > 4`` on full spinors, with ``X_l = -b DeltaS^(l)`` from the
    restoring counterterm (``restoring_functional``, four-dimensional), matched onto :func:`evanescent_basis`. The
    data must provide the quantity ``"breaking"`` in every dimension of ``dimensions``."""
    space = ctx.space
    elements = evanescent_basis(ctx, classes, dimensions)
    X = LocalFunctional.integrate(ctx.brst.b(restoring_functional).scale(-1))
    counts = [(tuple(c), sum(1 for e in elements if e.leg_class == tuple(c)) + ctx.margin) for c in classes]
    layout = [(c, n) for _ in dimensions for c, n in counts]

    def prepare(field_: PrimeField, i_sign: int):
        mats, rhs = [], []
        for D in dimensions:
            fp = ctx.fingerprinter(field_, D, i_sign)
            blocks = ctx.blocks(fp, counts, salt=43)
            mats.append(ctx.rows(fp, [e.functional for e in elements], blocks))
            loop_rows = vertex_rows(ctx, data, BREAKING, fp, blocks)
            xr = ctx.rows(fp, [X], blocks)
            rhs.append(ParametricMatrix.hstack([loop_rows, xr.scale(-1)]))
        A, R = ParametricMatrix.vstack(mats), ParametricMatrix.vstack(rhs)

        def evaluate(point: np.ndarray) -> np.ndarray:
            r = R.at(point)
            b = (r[:, 0] + r[:, 1]) % field_.p
            return _solve_point(A.at(point), b[:, None], field_, layout, "evanescent remainder")[:, 0]

        return evaluate

    supports = [ctx.support(e.functional) for e in elements]
    polys = reconstruct(prepare, supports, space, max_primes=max_primes, seed=ctx.seed, complex_values=True)
    return RemainderResult(ctx, elements, {e.name: polys[k] for k, e in enumerate(elements)}, list(classes))


# ---------------------------------------------------------------------------------------------- local fits at order l
@dataclass
class LocalMatch:
    """A readout (or the sum of several) of the class data as a local functional on basis elements
    (:func:`match_local`): ``coefficients`` the rational part, ``transcendental[t]`` the part multiplying the monomial
    ``t`` (only non-zero monomials of ``Constants.allowed(l)``), exact polynomials in the free parameters (``(re,
    im)`` pairs where complex): a vertex function in ``(1/(16 pi^2))^l`` (module docstring, 'Units')."""

    context: OrderContext
    readouts: tuple[Readout, ...]
    elements: list
    coefficients: dict[str, Polynomial]
    transcendental: dict[str, dict[str, Polynomial]]
    classes: list[tuple[str, ...]]
    dimensions: tuple[int, ...]
    check_dimension: int | None

    def functional(self, monomial: str = RATIONAL) -> LocalFunctional:
        """The rational part (or the part multiplying ``monomial``) as a local functional."""
        coeffs = self.coefficients if monomial == RATIONAL else self.transcendental.get(monomial, {})
        return combine(self.context, self.elements, coeffs)

    def nonzero(self) -> dict[str, Polynomial]:
        return {k: v for k, v in self.coefficients.items() if v}

    @property
    def monomials(self) -> list[str]:
        """The transcendental monomials with a non-zero part."""
        return sorted(self.transcendental)


def match_local(
    ctx: OrderContext,
    data: ClassData,
    readout: Readout | Sequence[Readout],
    basis: AllOrderBasis | Sequence,
    *,
    classes: Sequence[tuple[str, ...]] | None = None,
    dimensions: Sequence[int] = FIT_DIMENSIONS,
    verify: bool = True,
    check_dimension: int | None = None,
    check_samples: int = 2,
    max_primes: int = 6,
) -> LocalMatch:
    """The local functional ``F = sum_alpha c_alpha B_alpha`` with ``V_F`` = the readout of the class data as a vertex
    function, ``i^(l-1)`` times the readout (module docstring, 'Units'), on every class (the remainders of bookkeeping
    B* at ``L >= 2``: ``E*[n]``, ``hatDelta*[n]``, the auxiliary per-key data, ``GENERAL_BOOKKEEPING`` 2.3-2.4, C5:
    vertex functions in ``(1/(16 pi^2))^l``).

    ``readout``: a :class:`~hepkit_renorm.laurent.Readout` or several, whose values are summed (a diagonal order ``n``
    of the per-key data: ``[Readout.kf(n + k, k) for k in 1..l]``); its channel must be the rational one (every
    channel of the order is fitted, :meth:`OrderContext.channels`). ``basis``: an
    :class:`~hepkit_renorm.bases.AllOrderBasis` (:meth:`OrderContext.all_order`, or a
    :meth:`~hepkit_renorm.bases.AllOrderBasis.restrict` of it) or a list of elements (``name``, ``functional``,
    ``classes``). ``classes``: where the data are read (default :meth:`OrderContext.fit_classes` of the basis's
    ghost number: data on a class the basis does not cover are then an error, never ignored); every element must
    live in one of them. Fit in ``dimensions`` jointly (default :data:`FIT_DIMENSIONS`), the solution unique, and
    (``verify``) the result checked on independent samples in every fit dimension and in ``check_dimension``
    (default ``max(dimensions) + 2``; module docstring). Ghost number ``!= 0``: complex coefficients.

    Raises :class:`~hepkit_renorm.laurent.NonLocalReadout` (with the classes) when the data carry, at a key the
    readout sums, a transcendental monomial outside ``Constants.allowed(l)`` (a logarithm, ``gamma_E``, ...), and
    :class:`MatchingError` (with the classes) when the data are not in the span, the rows do not separate the
    elements, or the verification fails."""
    readouts = (readout,) if isinstance(readout, Readout) else tuple(readout)
    if not readouts:
        raise ValueError("match_local needs a readout")
    if any(ro.monomial != RATIONAL for ro in readouts):
        raise ValueError("pass readouts on the rational channel: every channel of the order is fitted")
    elements = list(basis.elements) if isinstance(basis, AllOrderBasis) else list(basis)
    if not elements:
        raise ValueError("match_local needs basis elements")
    if isinstance(basis, AllOrderBasis):
        if basis.free is not ctx.model:
            raise NotImplementedError(
                "the all-order basis lives on the one-generation form of the model: fit a one-generation model"
            )
        ghost = basis.ghost_number
    else:
        ghosts = {sum(ctx.model.fields[n].ghost_number for n in e.classes[0]) for e in elements}
        if len(ghosts) != 1:
            raise ValueError(f"basis elements of several ghost numbers {sorted(ghosts)}")
        ghost = ghosts.pop()
    cls = [tuple(c) for c in classes] if classes is not None else ctx.fit_classes(ghost)
    dims = tuple(dimensions)
    what = "local fit of " + " + ".join(str(ro) for ro in readouts)
    fitted = _fit(
        ctx,
        data,
        readouts,
        1,
        elements,
        cls,
        dimensions=dims,
        salt=61,
        what=what,
        refuse=NonLocalReadout,
        verify=verify,
        check_dimension=check_dimension,
        check_samples=check_samples,
        max_primes=max_primes,
        complex_values=ghost != 0 or ctx.complex_parameters,
    )
    trans = {t: c for t, c in fitted.items() if t != RATIONAL and any(c.values())}
    check = (max(dims) + 2 if check_dimension is None else check_dimension) if verify else None
    return LocalMatch(ctx, readouts, elements, fitted[RATIONAL], trans, cls, dims, check or None)
