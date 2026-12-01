"""The order-``l`` step and what it leaves for order ``l + 1`` (report 02_method sec:m-algorithm steps 5-10,
sec:m-beyond 'What must be kept from lower orders'; bookkeeping B* of ``GENERAL_BOOKKEEPING`` (GB) 2.1-2.10).

:func:`run_order` chains the algebraic steps on the class data of order ``l`` (:mod:`hepkit_renorm.matching`,
:mod:`hepkit_renorm.st_solve`):

5. the ghost-number-0 poles matched onto the singular basis: ``deltaS^(l)`` with its invariant part
   (renormalisation constants) and evanescent part;
6. ``b_d deltaS^(l)`` (a vertex of the ghost-number-1 functional ``Delta^[l]``);
8. the pole identity (ghost-number-1 poles ``= -V_{b_d deltaS}``) and ``X_l`` in the basis ``N`` with ``b X_l = 0``
   and the anomaly analysis;
9. the restoring counterterm ``b DeltaS^(l) = -X_l`` with the normalisation conditions.

:func:`order_entries` turns the result into store entries (step 10), in their d-dimensional form, with the loop
factor ``(1/(16 pi^2))^l`` written out and ``pi`` symbolic. ``T`` is the target order of the run (``target``):

=====================  ============  ====  ======  ==================  ================================================
entry                  role          bk    vertex  keys ``(r, e)``     functional
=====================  ============  ====  ======  ==================  ================================================
``deltaS<l>``          ct_singular   ""    yes     ``(0, -l..-1)``     ``-pole(j)`` of the ghost-0 class sums
``DeltaS<l>``          ct_finite     ""    yes     ``(0, 0)``          restoring solve (four-dimensional = barred)
``bd_deltaS<l>``       breaking      A     yes     ``(0, -l..-1)``     ``b_d`` of ``deltaS<l>``
``bd_DeltaS<l>``       breaking      A     yes     ``(0, 0)``          ``b_d`` of ``DeltaS<l>``
``Sq<l>`` (``l>=2``)   breaking      A     yes     ``(0, -l..0)``      ``[S_q(C)]^(l)`` (:mod:`hepkit_renorm.quadratic`)
``E<l>`` (``T>l``)     ct_finite     B     yes     ``(n, 0)``          GB 2.3: ``E*[n] = sum_{r-k=n} c0[r, k]``
``hatDelta<l>``        breaking      B     yes     ``(n, 0)``          GB 2.4: ``[0] = D_0`` hatted; ``[n] = sum_{r-k=n}
                                                                       c1[r, k] + tree[n]``; ``l = 1``: ``[0]`` =
                                                                       eq:m-LP
``deltaS<l>_eta``      ct_singular   B     no      ``(r, -k)``         ``-c0[r, k]`` in the window
``Lambda<l>``          breaking      B     no      ``(r, -k)``         ``c1[r, k]`` in the window
=====================  ============  ====  ======  ==================  ================================================

Depth (GB 2.7): ``E<l>``, ``hatDelta<l>`` carry exactly the keys ``(n, 0)``, ``0 <= n <= T - l``; the auxiliary
entries exactly the keys ``(r, -k)``, ``1 <= k <= l``, ``r - k <= T - l`` (a key outside this window is not certified
and never written; a key inside it with a zero coefficient is omitted, and the store's recorded target tells the two
apart). Without a target above ``l`` no B* entry is written, so a one-loop run is byte for byte what it was: the step
writes no ``E<l>`` entry and ``hatDelta<1>`` is eq:m-LP at the key ``0``. Under rule alpha (DESIGN section 3)
``E^(1) = 0`` for a model whose ghost-number-0 vertices have projected, single-chirality fermion legs and no hatted
object (GB 2.10; true for the committed Standard-Model files, where ``E*^(L) = 0`` at every order). It is not zero
for a model with vector-like lines, nor for the class data of a back-end with the stage-A tag rule (ghost-number-0
``c[1, 1]`` non-zero on seven Standard-Model classes). Nothing reads it at target 1. B* entries carry no class with an
antighost or auxiliary leg: they are written with ``src_A~ = src_A + d agh`` (GB 2.2), so the antighost classes of a
remainder are the image of :func:`hepkit_renorm.bases.shift_gauge_sources` of its other classes; this is checked
(:class:`RemainderIdentityError`) before they are dropped.

The convention of the class data (one place)
--------------------------------------------
Every function of this module takes the class sums ``c[r, k]`` (coefficient of ``eta^r eps^-k``, ``k >= 1``) in the
package's own convention, that of :mod:`hepkit_renorm.matching` (module docstring 'Units') and
:class:`~hepkit_renorm.matching.KeyData`: the amplitude of a class at order ``l`` is ``T Gamma = (i/(16 pi^2))^l sum
c[r, k] eta^r eps^-k``, summed over the graphs of the class with their symmetry factors and signs, graphs with ``L <
l`` loops (and counterterm or remainder vertices of total order ``l - L``) taken to the order's units by
:meth:`~hepkit_renorm.laurent.Laurent.in_order`; a fit (:func:`fit_keys`) reads the vertex function ``i^(l-1) c[r,
k]``, and that vertex function in ``(1/(16 pi^2))^l`` is what the plain layer and the store hold (the store writes the
loop factor ``(1/(16 pi^2))^l`` out). Keys of the Rust engine are **not** in this convention: GammaLoop writes ``-i^(1 -
L) (-i/(16 pi^2))^L K_f T Rbar_eta G`` for an ``L``-loop graph (DESIGN_R3 T19; ``S/r3/FACTS.md``, section
"CORRECTION", 2026-12-01 08:39 UTC), with the graph's projector, prefactor and colour, and its raw keys are not
canonical. The adapter (``swap_adapter`` / ``gl_adapter``) canonicalises every key and divides out that factor per
loop number before any value reaches this module; nothing here fits or guesses a normalisation, and keys of different
loop number are summed only after each carries its own factor. Values are compared as values (certified zero test or
exact rationals), never as text.

Plain data (the oracle of a port)
---------------------------------
The formation of the remainders and every check of GB 2.9 that does not need the model are written on plain data:
per class (or per functional), per key ``(r, k)``, a value with an addition, a negation and a zero test
(:class:`Values`). :data:`COORDINATES` is the arithmetic of coordinate maps ``{name: Fraction}`` (a value on basis
elements or on monomials; JSON-friendly), :func:`functional_values` that of local functionals (the certified zero test
of the package). :func:`ghost0_remainders` and :func:`ghost1_remainders` form ``E*``, ``hatDelta*``, the auxiliary
keys and the identity checks; :func:`check_tag_witness` is C12 on per-graph records; :func:`auxiliary_window`,
:func:`remainder_keys`, :func:`insertion_window` are the windows; :class:`PlainStore` is a store of coordinate maps on
named basis elements (JSON, :meth:`PlainStore.from_dict`), on which :func:`check_insertable` and
:func:`check_class_coverage` run exactly as on an :class:`~hepkit_renorm.store.OrderStore`. The Symbolica layer
(:func:`order_entries`, :func:`check_eta_evanescent`, :func:`tree_series`, :func:`hatted_part`) calls the same
functions.

The data that check C7 needs (``S/r4/c7_derive/r4_c7_derive_report.md`` 5.1) are kept, not used: the class sums split
by the loop number of their graphs (:class:`ClassSums` ``by_loops``; :class:`~hepkit_renorm.matching.KeyData` holds the
split as ``keys`` and ``lower``, :func:`fit_keys` fits it on request), the residues of the in-place children per class
and stratum (``residues``) and the insertion sums, to one more power of ``eta`` than the class data
(:func:`insertion_window`). :func:`check_strata` checks that the strata add up to the class sums.

Units of the identities: the tree side is ``tree[e]``, the coefficient of ``eps^e`` of ``V_{T^(l)} + V_{b_d
DeltaS^(l)}`` (``T^(l) = b_d deltaS^(l) + [S_q(C)]^(l)``, ``d = 4 - 2 eps`` expanded; :func:`tree_series`), a vertex
function in ``(1/(16 pi^2))^l`` like the fitted class sums. The ghost-number-1 identity is ``D_e = sum_{r-k=e} c1[r,
k] + tree[e]``: ``D_{-j} = 0`` for ``j = 1..l`` (the unprojected pole identity), ``P D_0 = 0`` in ``D = 4`` (``X_l +
b DeltaS^(l) = 0``), and ``hatDelta*[n] = D_n`` for ``n >= 0`` (``[0]`` in the hatted subspace, GB 2.4).

Checks C12 and C10 (a') (GB 2.9, 2.10, r2.3)
--------------------------------------------
C12 runs on per-graph records (:class:`GraphTagRecord`): the non-zero keys of each computed graph and, per proper
subgraph, whether it is ordinary (no ghost-number-1 vertex), the keys of its pole atom and whether that atom has a
hatted object. "Hatted" is decided by **projection, not by spelling**: every object of the space ``W`` in the atom is
split into its barred and hatted parts and the hatted projection is tested for zero by value (a hatted part written as
"full minus barred" has no ``mink(dh)`` slot and no ``ghat`` head, and a scan for those misses it; the review of
``r4_slice2L``, M2). :func:`hatted_part` is that projection for atoms in the package's vocabulary (all objects read in
``W``: the conservative reading, which may also flag the ``V_r`` part of an in-place child; a false alarm only
withdraws C10 (a') and the classes are computed); producers of engine records set the flag with the same definition.
C10 (a') records (:class:`StructuralZero`) are accepted only with a passing admission check and a clean C12; the
:class:`~hepkit_renorm.store.OrderStore` has no header field for them, so they are passed to the checks.
"""

from __future__ import annotations

import itertools
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from fractions import Fraction
from typing import Any

import numpy as np
from symbolica import Expression, S

from . import tensors as tn
from .classes import leg_classes, spinor_chirality
from .exact import default_field
from .fingerprint import Fingerprinter, is_zero
from .functional import Density, LocalFunctional
from .laurent import RATIONAL, Constants, NonLocalReadout, Readout
from .matching import (
    BreakingResult,
    ClassData,
    OrderContext,
    PoleIdentity,
    SingularResult,
    feynman_gauge,
    match_breaking,
    match_local,
    match_singular,
    pole_identity,
)
from .output import WriterOptions, WrittenModel, write_model
from .st_solve import Normalisation, RestoringResult, solve_restoring
from .store import OrderStore, Role, StoreEntry

__all__ = [
    "COORDINATES",
    "ChildTagRecord",
    "ClassCoverageError",
    "ClassSums",
    "GhostOneRemainders",
    "GhostZeroRemainders",
    "GraphTagRecord",
    "InsertabilityError",
    "KeyFits",
    "NonLocalRemainder",
    "OrderResult",
    "PlainEntry",
    "PlainStore",
    "RemainderIdentityError",
    "StructuralZero",
    "TagWitness",
    "TagWitnessError",
    "Values",
    "auxiliary_window",
    "child_tag_record",
    "bstar_entries",
    "check_class_coverage",
    "check_eta_evanescent",
    "check_insertable",
    "check_locality",
    "check_prefix",
    "check_strata",
    "check_tag_witness",
    "constant_symbol",
    "counterterm_model",
    "eq_m_lp",
    "fit_keys",
    "functional_values",
    "has_hatted_object",
    "ghost0_remainders",
    "ghost1_remainders",
    "hatted_part",
    "insertion_window",
    "loop_factor",
    "order_entries",
    "plain_bstar_entries",
    "prune",
    "remainder_keys",
    "run_order",
    "sq_entry",
    "tree_classes",
    "tree_finite",
    "tree_series",
    "update_store",
]

_NO_CLASS_LEG = ("antighost", "auxiliary")
"""Field kinds that never stand on a stored remainder class (GB 2.2; the store refuses them too)."""

EPSILON = S("hepkit_renorm::epsilon", is_real=True)
"""The regulator ``epsilon`` (``d = 4 - 2 epsilon``) of :func:`tree_series`."""


def loop_factor(order: int) -> Expression:
    """``(1/(16 pi^2))^order``."""
    return (Expression.num(16) * Expression.PI**2) ** (-order)


def constant_symbol(monomial: str) -> Expression:
    """The symbol that multiplies the part of a stored coefficient with the transcendental monomial ``monomial``
    (``zeta3``, ...; :meth:`hepkit_renorm.laurent.Constants.allowed`)."""
    return S(f"hepkit_renorm::{monomial}", is_real=True)


# ---------------------------------------------------------------------------------------------- errors
class RemainderIdentityError(ValueError):
    """An identity of the remainders fails (GB 2.4, C6): a negative ``eps`` power of ``D^(l)`` survives, ``P D_0 !=
    0`` in ``D = 4``, ``P b_d DeltaS^(l) != b DeltaS^(l)``, or ``E*[n]`` differs from the sum of its per-key fits. The
    message names the entry, the key and (where known) the class. Never dropped."""


class NonLocalRemainder(NonLocalReadout):
    """A remainder or auxiliary key with a transcendental monomial its order does not admit (C5; DESIGN S35)."""


class InsertabilityError(ValueError):
    """A store that cannot be inserted at the requested target (S33, C4, C11): names the entry and the key."""


class ClassCoverageError(ValueError):
    """Check C10 failed: names the order, the class, the set it came from and (C10 (b)) the key and component."""


class TagWitnessError(ValueError):
    """Check C12 failed: a tagged key on an ordinary graph, or a tag or hatted object on an ordinary child."""


# ---------------------------------------------------------------------------------------------- windows
def _check_orders(order: int, target: int) -> None:
    if not (isinstance(order, int) and isinstance(target, int)) or order < 1 or target < 1:
        raise ValueError(f"order and target are integers >= 1, got {order!r}, {target!r}")


def remainder_keys(order: int, target: int) -> tuple[tuple[int, int], ...]:
    """The store keys ``(n, 0)``, ``0 <= n <= target - order``, of ``E<l>`` and ``hatDelta<l>`` (GB 2.7); empty
    when ``target <= order`` (no remainder of that order is ever inserted)."""
    _check_orders(order, target)
    return tuple((n, 0) for n in range(target - order + 1))


def auxiliary_window(order: int, target: int) -> tuple[tuple[int, int], ...]:
    """The class keys ``(r, k)`` (``k >= 1``) that are certified and stored at the target: ``1 <= k <= order``, ``r >=
    0``, ``r - k <= target - order`` (GB 2.7, r2.1); empty when ``target <= order``."""
    _check_orders(order, target)
    if target <= order:
        return ()
    depth = target - order
    return tuple((r, k) for k in range(1, order + 1) for r in range(depth + k + 1))


def insertion_window(order: int, target: int) -> tuple[tuple[int, int], ...]:
    """The keys ``(r, k)`` to which the insertion sums of check C7 are needed at order ``order``: ``1 <= k <=
    order``, ``r - k <= target - order + 1``, one power of ``eta`` more than :func:`auxiliary_window`, also at the top
    order ``order = target`` (``r <= k + 1``; ``S/r4/c7_derive/r4_c7_derive_report.md`` 1.5, review F1). Kept for
    the port; C7's insertion run is not implemented here."""
    _check_orders(order, target)
    if order > target:
        return ()
    depth = target - order + 1
    return tuple((r, k) for k in range(1, order + 1) for r in range(depth + k + 1))


def _check_uv_keys(keys: Iterable[tuple[int, int]], order: int, what: str) -> None:
    bad = sorted(rk for rk in keys if rk[0] < 0 or not 1 <= rk[1] <= order)
    if bad:
        raise ValueError(
            f"{what}: ultraviolet class keys (r, k) have r >= 0 and 1 <= k <= {order} at order {order}, got {bad}"
        )


# ---------------------------------------------------------------------------------------------- plain values
@dataclass(frozen=True)
class Values:
    """The arithmetic of the values the remainders are formed from: ``add(a, b)``, ``neg(a)``, ``is_zero(a)`` and
    ``zero()``; ``describe(a)`` names a value in an error (optional)."""

    add: Callable[[Any, Any], Any]
    neg: Callable[[Any], Any]
    is_zero: Callable[[Any], bool]
    zero: Callable[[], Any]
    describe: Callable[[Any], str] = str

    def total(self, values: Iterable[Any]) -> Any:
        out = None
        for v in values:
            out = v if out is None else self.add(out, v)
        return self.zero() if out is None else out


def _cadd(a: Mapping[str, Fraction], b: Mapping[str, Fraction]) -> dict[str, Fraction]:
    out = dict(a)
    for name, c in b.items():
        out[name] = out.get(name, Fraction(0)) + Fraction(c)
    return {n: c for n, c in sorted(out.items()) if c}


COORDINATES = Values(
    add=_cadd,
    neg=lambda a: {n: -Fraction(c) for n, c in a.items() if c},
    is_zero=lambda a: not any(Fraction(c) for c in a.values()),
    zero=dict,
    describe=lambda a: "{" + ", ".join(f"{n}: {c}" for n, c in sorted(a.items()) if c) + "}",
)
"""Coordinate maps ``{name: Fraction}`` (a value on basis elements or monomials; zeros dropped)."""


def functional_values(model, *, dimensions: Sequence[int] | None = None) -> Values:
    """Local functionals of ``model`` with the certified zero test :func:`hepkit_renorm.fingerprint.is_zero`."""
    kwargs = {} if dimensions is None else {"dimensions": tuple(dimensions)}
    return Values(
        add=lambda a, b: LocalFunctional.integrate(a + b),
        neg=lambda a: LocalFunctional.integrate(-a),
        is_zero=lambda a: a.is_zero() or is_zero(model, a, **kwargs),
        zero=lambda: LocalFunctional(model.fields),
        describe=lambda a: f"a functional on the classes {[' '.join(c) for c in a.leg_classes()]}",
    )


def check_locality(
    channels: Mapping[str, Mapping[Any, Any]], order: int, what: str, values: Values = COORDINATES
) -> None:
    """C5 on the transcendental channels of a remainder or of per-key data: a non-zero value in a channel outside
    ``Constants.allowed(order)`` raises :class:`NonLocalRemainder` naming ``what``, the channel and the key."""
    allowed = Constants.allowed(order)
    for name, per in channels.items():
        if name == RATIONAL or name in allowed:
            continue
        for key, v in sorted(per.items()):
            if not values.is_zero(v):
                raise NonLocalRemainder(
                    f"{what}: the monomial {name!r} at key {key} is not admitted at order {order} "
                    f"(allowed: {sorted(allowed)}): a non-local remainder"
                )


def _channels(keys: Mapping) -> dict[str, dict]:
    """``{channel: {(r, k): value}}`` from per-key data that are either already split by channel or rational."""
    if keys and all(isinstance(k, str) for k in keys):
        return {str(t): dict(per) for t, per in keys.items()}
    return {RATIONAL: dict(keys)}


@dataclass
class GhostZeroRemainders:
    """GB 2.3 of one order on one set of class sums: per channel ``deltaS[j]`` (the true poles ``-pole(j)``),
    ``E[n]`` (``E*^(l)[n]``, ``0 <= n <= target - l``) and ``deltaS_eta[(r, -k)]`` (``-c0[r, k]`` in the window)."""

    order: int
    target: int
    deltaS: dict[str, dict[int, Any]]
    E: dict[str, dict[int, Any]]
    deltaS_eta: dict[str, dict[tuple[int, int], Any]]


@dataclass
class GhostOneRemainders:
    """GB 2.4 of one order: per channel ``Lambda[(r, -k)]`` (``c1[r, k]`` in the window), ``loop[n]`` (``sum_{r-k=n}
    c1[r, k]``), ``tree[n]`` and ``hat[n] = loop[n] + tree[n]`` (``0 <= n <= target - l``; ``hat[0]`` is ``D_0``,
    still to be written in the hatted subspace); the tree is rational."""

    order: int
    target: int
    Lambda: dict[str, dict[tuple[int, int], Any]]
    loop: dict[str, dict[int, Any]]
    tree: dict[int, Any]
    hat: dict[str, dict[int, Any]]


@dataclass
class ClassSums:
    """The plain class data of one class, ghost number and order (module docstring, 'The convention of the class
    data'): ``keys[(r, k)]`` the class sum; for check C7 (kept, not used here): ``by_loops[m][(r, k)]`` the sum over
    the graphs with ``m`` loops (``1 <= m <= order``; ``m < order`` carry finite vertices), ``residues[(child class,
    L', g', m')][r']`` the ``eps^-1`` coefficient of the in-place children of that stratum summed over the class's
    graphs, and ``insertions[(h, child stratum)][(r, k)]`` the insertion sums to :func:`insertion_window`."""

    cls: tuple[str, ...]
    ghost_number: int
    order: int
    keys: dict[tuple[int, int], Any]
    by_loops: dict[int, dict[tuple[int, int], Any]] = field(default_factory=dict)
    residues: dict[tuple, dict[int, Any]] = field(default_factory=dict)
    insertions: dict[tuple, dict[tuple[int, int], Any]] = field(default_factory=dict)

    def to_dict(self, encode: Callable[[Any], Any] = lambda v: {n: str(c) for n, c in v.items()}) -> dict:
        """JSON form (keys ``"r,k"``; the default encoding is that of :data:`COORDINATES`)."""

        def keyed(per: Mapping) -> dict:
            return {f"{r},{k}": encode(v) for (r, k), v in sorted(per.items())}

        return {
            "class": list(self.cls),
            "ghost_number": self.ghost_number,
            "order": self.order,
            "keys": keyed(self.keys),
            "by_loops": {str(m): keyed(per) for m, per in sorted(self.by_loops.items())},
        }


def check_strata(sums: ClassSums, values: Values = COORDINATES) -> None:
    """The strata of :attr:`ClassSums.by_loops` add up to the class sum at every key (when strata are given), each
    stratum has ``1 <= m <= order``: :class:`RemainderIdentityError` naming the class and the key otherwise."""
    if not sums.by_loops:
        return
    bad = sorted(m for m in sums.by_loops if not 1 <= m <= sums.order)
    if bad:
        raise RemainderIdentityError(f"class {sums.cls}: loop strata {bad} outside 1..{sums.order}")
    keys = set(sums.keys).union(*(set(per) for per in sums.by_loops.values()))
    for rk in sorted(keys):
        total = values.total(per[rk] for per in sums.by_loops.values() if rk in per)
        diff = values.add(total, values.neg(sums.keys.get(rk, values.zero())))
        if not values.is_zero(diff):
            raise RemainderIdentityError(
                f"class {sums.cls}, key {rk}: the loop strata add up to {values.describe(total)}, not to the class sum"
            )


def ghost0_remainders(
    keys: Mapping, *, order: int, target: int, values: Values = COORDINATES, what: str = "E"
) -> GhostZeroRemainders:
    """GB 2.3 on the ghost-number-0 class sums ``keys`` (``{(r, k): value}`` or ``{channel: {(r, k): value}}``,
    ``1 <= k <= order``): ``deltaS[j] = -sum_{k-r=j} c0``, ``E[n] = sum_{r-k=n} c0`` for ``0 <= n <= target -
    order``, ``deltaS_eta[(r, -k)] = -c0[r, k]`` exactly on the window (zeros omitted). Locality C5 first
    (:class:`NonLocalRemainder`)."""
    _check_orders(order, target)
    chans = _channels(keys)
    for per in chans.values():
        _check_uv_keys(per, order, what)
    window = set(auxiliary_window(order, target))
    check_locality(
        {t: {rk: v for rk, v in per.items() if rk in window or rk[0] < rk[1]} for t, per in chans.items()},
        order,
        what,
        values,
    )
    out = GhostZeroRemainders(order, target, {}, {}, {})
    for t, per in chans.items():
        out.deltaS[t] = {
            j: values.neg(values.total(v for (r, k), v in per.items() if k - r == j)) for j in range(1, order + 1)
        }
        if target > order:
            out.E[t] = {
                n: values.total(v for (r, k), v in per.items() if r - k == n) for n in range(target - order + 1)
            }
            out.deltaS_eta[t] = {
                (r, -k): values.neg(v)
                for (r, k), v in sorted(per.items())
                if (r, k) in window and not values.is_zero(v)
            }
    return out


def ghost1_remainders(
    keys: Mapping,
    tree: Mapping[int, Any],
    *,
    order: int,
    target: int,
    values: Values = COORDINATES,
    what: str = "hatDelta",
) -> GhostOneRemainders:
    """GB 2.4 on the ghost-number-1 class sums ``keys`` and the tree side ``tree`` (``{e: value}``, the coefficient
    of ``eps^e`` of ``V_{T^(l)} + V_{b_d DeltaS^(l)}``, rational; a missing ``e`` is zero). Raises
    :class:`RemainderIdentityError` when ``D_{-j} = sum_{k-r=j} c1 + tree[-j]`` is not zero (``j = 1..order``; every
    channel, the tree counting for the rational one), naming the key; :class:`NonLocalRemainder` first (C5). Returns
    ``loop[n]``, ``tree[n]``, ``hat[n] = D_n`` (``0 <= n <= target - order``) and the auxiliary ``Lambda`` on the
    window."""
    _check_orders(order, target)
    chans = _channels(keys)
    for per in chans.values():
        _check_uv_keys(per, order, what)
    bad_tree = [e for e in tree if not isinstance(e, int) or e < -order]
    if bad_tree:
        raise ValueError(f"{what}: tree exponents e >= -{order} at order {order}, got {bad_tree}")
    window = set(auxiliary_window(order, target))
    check_locality(
        {t: {rk: v for rk, v in per.items() if rk in window or rk[0] < rk[1]} for t, per in chans.items()},
        order,
        what,
        values,
    )
    chans.setdefault(RATIONAL, {})
    for t, per in chans.items():
        for j in range(1, order + 1):
            parts = [v for (r, k), v in per.items() if k - r == j]
            if t == RATIONAL and -j in tree:
                parts.append(tree[-j])
            d = values.total(parts)
            if not values.is_zero(d):
                raise RemainderIdentityError(
                    f"{what}: the pole identity fails at eps^-{j} (channel {t!r}): sum_(k-r={j}) c1[r, k] + "
                    f"[V_T]_(eps^-{j}) = {values.describe(d)}, not zero (GB 2.4 item 1; never dropped)"
                )
    depth = target - order
    out = GhostOneRemainders(order, target, {}, {}, {}, {})
    out.tree = {n: tree.get(n, values.zero()) for n in range(depth + 1)}
    for t, per in chans.items():
        loop = {n: values.total(v for (r, k), v in per.items() if r - k == n) for n in range(depth + 1)}
        out.loop[t] = loop
        out.hat[t] = {n: (values.add(loop[n], out.tree[n]) if t == RATIONAL else loop[n]) for n in loop}
        out.Lambda[t] = {(r, -k): v for (r, k), v in sorted(per.items()) if (r, k) in window and not values.is_zero(v)}
    return out


# ---------------------------------------------------------------------------------------------- C12 (plain records)
@dataclass(frozen=True)
class ChildTagRecord:
    """One proper subgraph of a computed graph: ``ordinary`` if it does not contain the ghost-number-1 vertex;
    ``keys`` the non-zero keys ``(r, k)`` of its pole atom; ``hatted``: a hatted object in that atom."""

    child: str
    ordinary: bool
    keys: tuple[tuple[int, int], ...] = ()
    hatted: bool = False

    @classmethod
    def from_dict(cls, doc: Mapping) -> ChildTagRecord:
        return cls(
            str(doc["child"]),
            bool(doc["ordinary"]),
            tuple(tuple(k) for k in doc.get("keys", ())),
            bool(doc.get("hatted", False)),
        )


@dataclass(frozen=True)
class GraphTagRecord:
    """One computed graph: its ghost number, the non-zero keys ``(r, k)`` of ``K_f T_G Rbar_eta G`` and its
    children (:class:`ChildTagRecord`)."""

    graph: str
    ghost_number: int
    keys: tuple[tuple[int, int], ...] = ()
    children: tuple[ChildTagRecord, ...] = ()

    @classmethod
    def from_dict(cls, doc: Mapping) -> GraphTagRecord:
        return cls(
            str(doc["graph"]),
            int(doc["ghost_number"]),
            tuple(tuple(k) for k in doc.get("keys", ())),
            tuple(ChildTagRecord.from_dict(c) for c in doc.get("children", ())),
        )


@dataclass(frozen=True)
class TagWitness:
    """The result of C12: ``graphs`` checked, ``violations`` (one line each: graph, child, key)."""

    graphs: int
    violations: tuple[str, ...]

    @property
    def clean(self) -> bool:
        return not self.violations


def check_tag_witness(records: Iterable[GraphTagRecord | Mapping], *, raise_on_violation: bool = True) -> TagWitness:
    """C12 (GB 2.9, r2.3), per graph: (i) a ghost-number-0 graph has keys ``(0, k)`` only; (ii) the pole atom of
    every ordinary child, in ghost-0 and ghost-1 parents alike, has no key with ``r >= 1`` and no hatted object. A
    violation names the graph, the child and the key; with ``raise_on_violation`` the first report raises
    :class:`TagWitnessError` (it withdraws every record made under C10 (a'))."""
    out: list[str] = []
    n = 0
    for rec in records:
        rec = rec if isinstance(rec, GraphTagRecord) else GraphTagRecord.from_dict(rec)
        n += 1
        if rec.ghost_number == 0:
            out += [f"graph {rec.graph} (ghost number 0): tagged key {rk}" for rk in rec.keys if rk[0] >= 1]
        for ch in rec.children:
            if not ch.ordinary:
                continue
            out += [f"graph {rec.graph}, ordinary child {ch.child}: tagged key {rk}" for rk in ch.keys if rk[0] >= 1]
            if ch.hatted:
                out.append(f"graph {rec.graph}, ordinary child {ch.child}: a hatted object in its pole")
    witness = TagWitness(n, tuple(out))
    if raise_on_violation and out:
        raise TagWitnessError("C12 (ordinary tag witness) fails: " + "; ".join(out))
    return witness


@dataclass(frozen=True)
class StructuralZero:
    """C10 (a') (GB 2.10): the ghost-number-0 classes of order ``order`` on which ``E<order>`` is recorded zero by
    structure instead of computed, with the results it rests on: ``admission`` (the admission check O1-O4 of every
    ghost-0 vertex family, chirality of every ``DeltaS<L'>`` included) and ``witness`` (C12 clean on everything
    computed). A record with either result missing or failed is refused."""

    order: int
    classes: tuple[tuple[str, ...], ...]
    admission: bool | None
    witness: bool | None
    detail: str = ""

    @property
    def valid(self) -> bool:
        return self.admission is True and self.witness is True


# ---------------------------------------------------------------------------------------------- the order step
@dataclass
class KeyFits:
    """The class sums of one ghost number of order ``order`` as local functionals per key (vertex functions in
    ``(1/(16 pi^2))^order``): ``keys[(r, k)]`` the rational part, ``transcendental[t][(r, k)]`` the part with the
    monomial ``t``; ``classes``: the classes the data were read on (computed zeros included); ``diagonal[n]``
    (optional): the direct fit of ``sum_{r-k=n} c[r, k]`` (C6: compared with the sum of the per-key fits);
    ``strata[m]`` (optional, for check C7): the rational per-key fits of the graphs with ``m`` loops alone
    (:func:`fit_keys` with ``strata=True``; their sum is checked against ``keys``)."""

    ghost_number: int
    order: int
    keys: dict[tuple[int, int], LocalFunctional]
    classes: tuple[tuple[str, ...], ...] = ()
    transcendental: dict[str, dict[tuple[int, int], LocalFunctional]] = field(default_factory=dict)
    diagonal: dict[int, LocalFunctional] | None = None
    strata: dict[int, dict[tuple[int, int], LocalFunctional]] | None = None

    def channels(self) -> dict[str, dict[tuple[int, int], LocalFunctional]]:
        return {RATIONAL: dict(self.keys), **{t: dict(per) for t, per in self.transcendental.items()}}


def fit_keys(
    ctx: OrderContext,
    data: ClassData,
    *,
    ghost_number: int,
    target: int,
    classes: Sequence[tuple[str, ...]] | None = None,
    diagonal: bool = True,
    strata: bool = False,
    basis=None,
    **fit_options,
) -> KeyFits:
    """The per-key fits of the order of ``ctx`` on the all-order basis of ``ghost_number``
    (:func:`hepkit_renorm.matching.match_local`, one fit per key of :func:`auxiliary_window`), and with
    ``diagonal`` the direct fit of every diagonal ``sum_{r-k=n} c[r, k]``, ``0 <= n <= target - l`` (C6). A
    transcendental monomial outside ``Constants.allowed(l)`` raises
    :class:`~hepkit_renorm.laurent.NonLocalReadout` from the fit. ``strata`` (``data`` a
    :class:`~hepkit_renorm.matching.KeyData`): also the per-key fits of every loop stratum alone (``m = l``: its
    ``keys``; ``m < l``: its ``lower[m]``), for check C7, checked to add up to the class fits (:func:`check_strata`).
    ``basis``: another basis than ``ctx.all_order(ghost_number)`` (elements with ``name``, ``functional``,
    ``classes``; a model without the all-order basis, e.g. a toy)."""
    from .matching import KeyData

    order = ctx.order
    basis = ctx.all_order(ghost_number) if basis is None else basis
    cls = list(classes) if classes is not None else ctx.fit_classes(ghost_number)
    window = auxiliary_window(order, target)

    def fit(source: ClassData):
        keys: dict[tuple[int, int], LocalFunctional] = {}
        trans: dict[str, dict[tuple[int, int], LocalFunctional]] = {}
        for r, k in window:
            m = match_local(ctx, source, Readout.kf(r, k), basis, classes=cls, **fit_options)
            keys[(r, k)] = m.functional()
            for t in m.monomials:
                trans.setdefault(t, {})[(r, k)] = m.functional(t)
        return keys, trans

    keys, trans = fit(data)
    diag = None
    if diagonal:
        diag = {}
        for n in range(target - order + 1):
            readouts = [Readout.kf(n + k, k) for k in range(1, order + 1)]
            diag[n] = match_local(ctx, data, readouts, basis, classes=cls, **fit_options).functional()
    split = None
    if strata:
        if not isinstance(data, KeyData):
            raise TypeError("fit_keys(strata=True) needs KeyData (its keys and lower are the loop strata)")
        split = {order: fit(KeyData(order, data.keys, data.transcendental, exact=data.exact))[0]}
        for m, per in sorted(data.lower.items()):
            split[m] = fit(KeyData(order, {}, exact=data.exact, lower={m: per}))[0]
        model = ctx.model
        check_strata(ClassSums(("all classes",), ghost_number, order, keys, split), functional_values(model))
    usable = tuple(c for c in cls if len(c) >= 2 and not any(ctx.model.fields[x].kind in _NO_CLASS_LEG for x in c))
    return KeyFits(ghost_number, order, keys, usable, trans, diag, split)


@dataclass
class OrderResult:
    """The algebraic results of order ``l`` (module docstring). ``target``: the target order ``T`` (B* entries are
    written when ``T > l``); ``ghost0``, ``ghost1``: the per-key class sums (:class:`KeyFits`); ``tree``: ``{e:
    V_{T^(l)} + V_{b_d DeltaS^(l)} at eps^e}`` without the loop factor (:func:`tree_series`); ``quadratic``: the
    pieces of ``[S_q(C)]^(l)`` with the loop factor (:func:`hepkit_renorm.quadratic.quadratic_pieces`; written as
    ``Sq<l>``); ``remainder``: at ``l = 1`` the ``Evan[sum N_1]`` of eq:m-LP."""

    order: int
    singular: SingularResult | None
    restoring: RestoringResult | None
    breaking: BreakingResult | None = None
    poles: PoleIdentity | None = None
    remainder: LocalFunctional | None = None
    target: int = 1
    ghost0: KeyFits | None = None
    ghost1: KeyFits | None = None
    tree: dict[int, LocalFunctional] | None = None
    quadratic: dict[int, LocalFunctional] | None = None
    model: Any = None
    brst: Any = None


def run_order(
    ctx: OrderContext,
    poles: ClassData,
    breaking: ClassData,
    normalisation: Normalisation | None = None,
    *,
    analyse_breaking: bool = True,
    check_poles: bool = True,
) -> OrderResult:
    """Steps 5-9 of order ``ctx.order`` on the class data ``poles`` (ghost numbers 0 and 1) and ``breaking``."""
    singular = match_singular(ctx, poles)
    identity = pole_identity(ctx, singular, poles) if check_poles else None
    analysis = match_breaking(ctx, breaking) if analyse_breaking else None
    restoring = solve_restoring(ctx, breaking, normalisation)
    return OrderResult(ctx.order, singular, restoring, analysis, identity)


def prune(model, functional: LocalFunctional) -> LocalFunctional:
    """The functional without its vanishing classes (certified zero test :func:`hepkit_renorm.fingerprint.is_zero`
    class by class). The density of a local functional is not a canonical form: a class can be represented by
    terms that cancel (e.g. the auxiliary-field terms of ``b_d`` on the shifted gauge source,
    ``-d b + d b``), and a written model must not contain such classes."""
    keep = Density(model.fields)
    for cls in functional.leg_classes():
        part = _restrict(model, functional, cls)
        if not is_zero(model, part):
            keep = keep + part
    return LocalFunctional.integrate(keep)


def _restrict(model, functional: LocalFunctional, cls: Sequence[str]) -> LocalFunctional:
    """The part of ``functional`` on the leg class ``cls``."""
    return LocalFunctional.integrate(
        Density.from_monomials(model.fields, [m for m in functional.monomials() if sorted(m.fields()) == sorted(cls)])
    )


def _scaled(f: LocalFunctional, order: int) -> LocalFunctional:
    return LocalFunctional.integrate(f.scale(loop_factor(order)))


def _with_constants(
    model, rational: LocalFunctional, parts: Mapping[str, LocalFunctional], what: str = "a B* entry"
) -> LocalFunctional:
    """``rational + sum_t constant_symbol(t) parts[t]``, each part in its stored form first (:func:`_stored`: pruned,
    no antighost or auxiliary class), so that no zero test ever meets a constant symbol."""
    total = _stored(model, rational, what)
    for t, f in sorted(parts.items()):
        g = _stored(model, f, f"{what} (channel {t})")
        if not g.is_zero():
            total = LocalFunctional.integrate(total + g.scale(constant_symbol(t)))
    return total


def _stored(model, f: LocalFunctional, what: str = "a B* entry") -> LocalFunctional:
    """``f`` pruned (:func:`prune`) and restricted to the classes without an antighost or auxiliary leg (GB 2.2: a
    B* entry is written with ``src_A~ = src_A + d agh``). The dropped part must be the antighost image of the kept one
    under :func:`hepkit_renorm.bases.shift_gauge_sources` (with zero on auxiliary classes):
    :class:`RemainderIdentityError` naming ``what`` and the classes otherwise (never dropped silently)."""
    from .bases import shift_gauge_sources

    g = prune(model, f)
    classes = g.leg_classes()
    excluded = [c for c in classes if any(model.fields[x].kind in _NO_CLASS_LEG for x in c)]
    if not excluded:
        return g
    kept = Density(model.fields)
    for c in classes:
        if c not in excluded:
            kept = kept + _restrict(model, g, c)
    kept = LocalFunctional.integrate(kept)
    image = shift_gauge_sources(model, kept)
    for c in excluded:
        diff = LocalFunctional.integrate(_restrict(model, g, c) - _restrict(model, image, c))
        if not diff.is_zero() and not is_zero(model, diff):
            raise RemainderIdentityError(
                f"{what}: the class {c} has an antighost or auxiliary leg and is not the src_A -> src_A + d agh image "
                "of the stored classes (GB 2.2; never dropped silently)"
            )
    return kept


def _standard_entries(result: OrderResult) -> list[StoreEntry]:
    ctx = result.singular.context
    model = ctx.model
    lo = result.order
    brst = ctx.brst
    ds = prune(model, result.restoring.functional())
    if lo == 1:
        channels = {1: {RATIONAL: prune(model, result.singular.functional())}}
    else:
        # every channel of every pole order (zeta3 from three loops), each pruned on its own (no zero test ever
        # meets a constant symbol)
        channels = {
            j: {t: prune(model, fit.functional(t)) for t in [RATIONAL, *sorted(fit.transcendental)]}
            for j, fit in sorted(result.singular.poles.items())
        }

    def combined(parts: Mapping[str, LocalFunctional]) -> LocalFunctional:
        total = parts[RATIONAL]
        for t, f in sorted(parts.items()):
            if t != RATIONAL and not f.is_zero():
                total = LocalFunctional.integrate(total + f.scale(constant_symbol(t)))
        return total

    poles = {j: combined(parts) for j, parts in channels.items()}
    images = {
        j: combined({t: prune(model, LocalFunctional.integrate(brst.b_d(f))) for t, f in parts.items()})
        for j, parts in channels.items()
    }
    entries = [
        StoreEntry(
            f"deltaS{lo}",
            lo,
            Role.CT_SINGULAR,
            {-j: _scaled(c, lo) for j, c in poles.items()},
            f"singular counterterm deltaS^({lo}) (MS-bar poles, invariant and evanescent part)",
        ),
        StoreEntry(
            f"DeltaS{lo}",
            lo,
            Role.CT_FINITE,
            {0: _scaled(ds, lo)},
            f"finite Slavnov-Taylor-restoring counterterm DeltaS^({lo}) (four-dimensional, barred)",
        ),
        StoreEntry(
            f"bd_deltaS{lo}",
            lo,
            Role.BREAKING,
            {-j: _scaled(c, lo) for j, c in images.items()},
            f"b_d deltaS^({lo}) (insertion of bookkeeping A)",
            "A",
        ),
        StoreEntry(
            f"bd_DeltaS{lo}",
            lo,
            Role.BREAKING,
            {0: _scaled(prune(model, LocalFunctional.integrate(brst.b_d(ds))), lo)},
            f"b_d DeltaS^({lo}) (insertion of bookkeeping A)",
            "A",
        ),
    ]
    if result.quadratic:
        sq = sq_entry(model, result.quadratic, lo)
        if sq is not None:
            entries.append(sq)
    if result.remainder is not None:
        entries.append(_lp_entry(result, ds, None))
    return [e for e in entries if not all(f.is_zero() for f in e.laurent.values())]


def sq_entry(model, pieces: Mapping[int, LocalFunctional], order: int) -> StoreEntry | None:
    """``Sq<order>`` (bookkeeping A): the pruned pieces ``{e: [S_q(C)]^(order) at eps^e}`` (with their loop factor,
    :func:`hepkit_renorm.quadratic.quadratic_pieces`) at the keys ``(0, e)``, ``-order <= e <= 0``; ``None`` if every
    piece vanishes. A piece outside that range is refused (``C`` has the keys ``(0, -L..0)``)."""
    bad = sorted(e for e in pieces if not -order <= e <= 0)
    if bad:
        raise ValueError(f"Sq{order}: the pieces of [S_q(C)]^({order}) have eps powers -{order}..0, got {bad}")
    laurent = {}
    for e, f in sorted(pieces.items()):
        # pruned in loop-factor units: the zero test has no value for pi
        g = prune(model, LocalFunctional.integrate(f.scale(loop_factor(-order))))
        if not g.is_zero():
            laurent[e] = _scaled(g, order)
    if not laurent:
        return None
    return StoreEntry(
        f"Sq{order}",
        order,
        Role.BREAKING,
        laurent,
        f"[S_q(C)]^({order}) of the lower-order counterterms (insertion of bookkeeping A)",
        "A",
    )


def eq_m_lp(model, brst, remainder: LocalFunctional, ds: LocalFunctional) -> LocalFunctional:
    """Report eq:m-LP, ``hatDelta^(l)`` at ``eta^0`` in ``(1/(16 pi^2))^l`` units: ``Evan[sum N_l] + Evan b_d
    DeltaS^(l)``, with ``remainder`` = ``Evan[sum N_l]`` (:func:`hepkit_renorm.matching.match_remainder`) and ``ds``
    = ``DeltaS^(l)`` without its loop factor; pruned (:func:`prune`). ``Evan b_d DeltaS`` is the third component of
    :func:`hepkit_renorm.baction.bd_split`, summed here before the integration exactly as the one-loop step always did
    (so that the one-loop store is unchanged byte for byte)."""
    simp = model.simplifier()
    evan = LocalFunctional.integrate(brst.b_d(ds)).evanescent(simp)
    return prune(model, LocalFunctional.integrate(remainder + evan))


def _lp_entry(result: OrderResult, ds: LocalFunctional, higher: Mapping[int, LocalFunctional] | None) -> StoreEntry:
    """``hatDelta<l>`` with ``[0]`` = eq:m-LP (:func:`eq_m_lp`) and ``[n]`` from ``higher``; ``higher = None``: the
    entry of a run without a higher target (the one-loop entry, unchanged)."""
    ctx = result.singular.context
    lo = result.order
    hat = _scaled(eq_m_lp(ctx.model, ctx.brst, result.remainder, ds), lo)
    if higher is None:
        return StoreEntry(
            f"hatDelta{lo}",
            lo,
            Role.BREAKING,
            {0: hat},
            f"evanescent remainder hatDelta^({lo}) (eq:m-LP; insertion of bookkeeping B)",
            "B",
        )
    laurent = {(0, 0): hat}
    for n, f in sorted(higher.items()):
        if n >= 1 and not f.is_zero():
            laurent[(n, 0)] = _scaled(f, lo)
    return StoreEntry(
        f"hatDelta{lo}",
        lo,
        Role.BREAKING,
        laurent,
        f"evanescent remainder hatDelta*^({lo}) (eq:m-LP at eta^0; insertion of bookkeeping B*)",
        "B",
    )


def order_entries(result: OrderResult, *, target: int | None = None) -> list[StoreEntry]:
    """The store entries of order ``l`` (module docstring); vanishing classes are pruned (:func:`prune`).

    ``target`` (default ``result.target``): with ``target > l`` the B* entries ``E<l>`` (from ``result.ghost0``),
    ``hatDelta<l>`` (from ``result.ghost1`` and ``result.tree``; at ``l = 1`` ``[0]`` is eq:m-LP), ``deltaS<l>_eta``
    and ``Lambda<l>`` are written at exactly the keys of GB 2.7, after the checks (hard errors naming entry and key):
    C5 (:class:`NonLocalRemainder`), the identities of C6 (:class:`RemainderIdentityError`: negative ``eps`` powers
    of ``D``; ``P D_0 = 0`` in ``D = 4``; ``P b_d DeltaS^(l) = b DeltaS^(l)`` in ``D = 4``; ``E*[n]`` and the loop part
    of ``hatDelta*[n]`` against their direct fits), C4 (:func:`check_eta_evanescent`). The remainder entries are
    written even when they vanish (a computed zero is a recorded zero, ``(0, 0)`` key with a zero coefficient), so
    that their classes can be recorded (:func:`update_store`). ``result.singular`` / ``result.restoring`` may be
    ``None``: then only the B* entries are written (synthetic and reference data)."""
    lo = result.order
    target = result.target if target is None else target
    _check_orders(lo, target)
    entries = _standard_entries(result) if result.singular is not None and result.restoring is not None else []
    if target <= lo:
        return entries
    entries = [e for e in entries if e.name != f"hatDelta{lo}"]
    entries += bstar_entries(result, target=target)
    return entries


def bstar_entries(result: OrderResult, *, target: int) -> list[StoreEntry]:
    """The B* entries of :func:`order_entries` (``target > l``): ``E<l>`` and ``deltaS<l>_eta`` from
    ``result.ghost0``, ``hatDelta<l>`` and ``Lambda<l>`` from ``result.ghost1`` and ``result.tree``."""
    lo = result.order
    model, brst = _model_of(result)
    vals = functional_values(model)
    out: list[StoreEntry] = []
    if result.ghost1 is None and result.remainder is not None:
        raise ValueError(
            f"hatDelta{lo} at target {target} > {lo} needs the ghost-number-1 class keys (OrderResult.ghost1): the keys "
            f"(n, 0), n <= {target - lo}, come from c1[r, k] with r - k = n"
        )
    if result.ghost0 is not None:
        g0 = result.ghost0
        if g0.ghost_number != 0 or g0.order != lo:
            raise ValueError(f"E{lo}: ghost-number-0 data of order {lo} expected")
        rem = ghost0_remainders(g0.channels(), order=lo, target=target, values=vals, what=f"E{lo}")
        _check_direct(g0, rem.E[RATIONAL], vals, f"E{lo}", "c0")
        e_laurent = {
            (n, 0): _scaled(_with_constants(model, f, _part(rem.E, n), f"E{lo}"), lo)
            for n, f in rem.E[RATIONAL].items()
        }
        out.append(
            _remainder_entry(
                f"E{lo}",
                lo,
                Role.CT_FINITE,
                e_laurent,
                f"ghost-0 remainder E*^({lo}) (eta-lift, keys (n, 0), n <= {target - lo}; insertion of bookkeeping B*)",
            )
        )
        aux = {
            rk: _scaled(_with_constants(model, f, _part(rem.deltaS_eta, rk), f"deltaS{lo}_eta"), lo)
            for rk, f in rem.deltaS_eta[RATIONAL].items()
        }
        out.append(
            _auxiliary_entry(
                f"deltaS{lo}_eta",
                lo,
                Role.CT_SINGULAR,
                aux,
                model,
                f"auxiliary -K_f keys of the ghost-0 class sums of order {lo} (r - k <= {target - lo})",
            )
        )
    if result.ghost1 is not None:
        out += _hat_entries(result, target, model, brst, vals)
    return out


def _part(per_channel: Mapping[str, Mapping], key) -> dict[str, Any]:
    """``{channel: value at key}`` for the transcendental channels that have the key."""
    return {t: per[key] for t, per in per_channel.items() if t != RATIONAL and key in per}


def _check_direct(fits: KeyFits, sums: Mapping[int, LocalFunctional], vals: Values, what: str, name: str) -> None:
    """C6: the direct fit of every diagonal ``sum_{r-k=n} c[r, k]`` equals the sum of the per-key fits."""
    if fits.diagonal is None:
        return
    for n, direct in sorted(fits.diagonal.items()):
        if n in sums and not vals.is_zero(LocalFunctional.integrate(direct - sums[n])):
            raise RemainderIdentityError(
                f"{what}: key ({n}, 0): the direct fit of sum_(r-k={n}) {name}[r, k] differs from the sum of the "
                "per-key fits (C6)"
            )


def _model_of(result: OrderResult):
    if result.singular is not None:
        return result.singular.context.model, result.singular.context.brst
    if result.model is None:
        raise ValueError("an order result without a singular result needs its model (OrderResult.model)")
    return result.model, result.brst


def _remainder_entry(name: str, lo: int, role: Role, laurent: Mapping, description: str) -> StoreEntry:
    """A B* remainder entry; a computed zero keeps the key ``(0, 0)`` with a zero coefficient."""
    kept = {k: f for k, f in laurent.items() if not f.is_zero()}
    if not kept:
        kept = {(0, 0): next(iter(laurent.values()))}
    return StoreEntry(name, lo, role, kept, description, "B")


def _auxiliary_entry(name: str, lo: int, role: Role, laurent: Mapping, model, description: str) -> StoreEntry:
    """An auxiliary entry (``vertex = False``): its non-zero keys, or the key ``(0, -1)`` with a zero coefficient."""
    kept = {k: f for k, f in laurent.items() if not f.is_zero()}
    return StoreEntry(name, lo, role, kept or {(0, -1): LocalFunctional(model.fields)}, description, "B", False)


def _hat_entries(result: OrderResult, target: int, model, brst, vals: Values) -> list[StoreEntry]:
    lo = result.order
    g1 = result.ghost1
    if g1.ghost_number != 1 or g1.order != lo:
        raise ValueError(f"hatDelta{lo}: ghost-number-1 data of order {lo} expected")
    if result.tree is None:
        raise ValueError(f"hatDelta{lo}: the tree side V_T + V_(b_d DeltaS) is needed (OrderResult.tree, tree_series)")
    simp = model.simplifier()
    rem = ghost1_remainders(g1.channels(), result.tree, order=lo, target=target, values=vals, what=f"hatDelta{lo}")
    _check_direct(g1, rem.loop[RATIONAL], vals, f"hatDelta{lo}", "c1")
    if result.restoring is not None:
        _check_bd_physical(model, brst, prune(model, result.restoring.functional()), f"DeltaS{lo}")
    for t, per in rem.hat.items():
        phys = LocalFunctional.integrate(per[0].physical(simp))
        if not phys.is_zero() and not is_zero(model, phys, dimensions=(4,)):
            raise RemainderIdentityError(
                f"hatDelta{lo}: key (0, 0), channel {t!r}: P D_0 = P finite + P tree_(eps^0) is not zero in D = 4 on "
                f"the classes {[' '.join(c) for c in phys.leg_classes()]} (X_{lo} + b DeltaS^({lo}) != 0; never "
                "dropped)"
            )
    hat0 = _with_constants(
        model,
        LocalFunctional.integrate(rem.hat[RATIONAL][0].evanescent(simp)),
        {t: LocalFunctional.integrate(per[0].evanescent(simp)) for t, per in rem.hat.items() if t != RATIONAL},
        f"hatDelta{lo}",
    )
    higher = {
        n: _with_constants(model, f, _part(rem.hat, n), f"hatDelta{lo}") for n, f in rem.hat[RATIONAL].items() if n >= 1
    }
    if lo == 1 and result.remainder is not None and result.singular is not None:
        ds = prune(model, result.restoring.functional())
        lp = eq_m_lp(model, brst, result.remainder, ds)
        if not vals.is_zero(LocalFunctional.integrate(lp - hat0)):
            raise RemainderIdentityError(
                "hatDelta1: key (0, 0): eq:m-LP (match_remainder + Evan b_d DeltaS1) differs from the hatted part of "
                "D_0 = sum_(r=k) c1[r, k] + [V_T + V_(b_d DeltaS)]_(eps^0) (GB 2.4 item 4; at l = 1 they agree "
                "when b_d deltaS^(1) has no explicit d)"
            )
        entry = _lp_entry(result, ds, higher)
    else:
        laurent = {(0, 0): _scaled(hat0, lo)}
        laurent.update({(n, 0): _scaled(f, lo) for n, f in higher.items()})
        entry = _remainder_entry(
            f"hatDelta{lo}",
            lo,
            Role.BREAKING,
            laurent,
            f"ghost-1 remainder hatDelta*^({lo}) (eta-lift, [0] hatted, keys (n, 0), n <= "
            f"{target - lo}; insertion of bookkeeping B*)",
        )
    check_eta_evanescent(entry)
    aux = {
        rk: _scaled(_with_constants(model, f, _part(rem.Lambda, rk), f"Lambda{lo}"), lo)
        for rk, f in rem.Lambda[RATIONAL].items()
    }
    lam = _auxiliary_entry(
        f"Lambda{lo}",
        lo,
        Role.BREAKING,
        aux,
        model,
        f"auxiliary K_f keys of the ghost-1 class sums of order {lo} (r - k <= {target - lo})",
    )
    return [entry, lam]


def _check_bd_physical(model, brst, ds: LocalFunctional, what: str) -> None:
    """C6 input (b) of GB 2.4: ``P (b_d DeltaS) = b DeltaS`` in ``D = 4`` for the barred ``DeltaS``
    (:func:`hepkit_renorm.baction.bd_split`)."""
    from .baction import bd_split

    _, phys, _ = bd_split(brst, ds)
    diff = LocalFunctional.integrate(phys - LocalFunctional.integrate(brst.b(ds)))
    if not diff.is_zero() and not is_zero(model, diff, dimensions=(4,)):
        raise RemainderIdentityError(
            f"{what}: P b_d DeltaS != b DeltaS in D = 4 on {[' '.join(c) for c in diff.leg_classes()]} (C6)"
        )


def update_store(store: OrderStore, result: OrderResult, *, target: int | None = None) -> OrderStore:
    """Add the entries of order ``l`` to the store (in place) and return it. With a target ``T > 1`` the store's
    target is set to ``T`` (a store of another recorded target above 1 is refused: one store, one target) and the
    computed classes of ``E<l>`` and ``hatDelta<l>`` are recorded (:attr:`~hepkit_renorm.store.OrderStore.
    remainder_classes`)."""
    target = result.target if target is None else target
    entries = order_entries(result, target=target)
    if target > 1:
        if store.target not in (1, target):
            raise ValueError(f"the store was written for target {store.target}, not {target}")
        store.target = target
    for entry in entries:
        store.add(entry)
    names = {e.name for e in entries}
    for name, fits in ((f"E{result.order}", result.ghost0), (f"hatDelta{result.order}", result.ghost1)):
        if name in names and fits is not None:
            store.record_classes(name, fits.classes)
    return store


# ---------------------------------------------------------------------------------------------- the tree side
def _epsilon_power(power: Expression) -> int:
    """``k`` for the monomial ``EPSILON^k`` of :meth:`Expression.coefficient_list`."""
    for k in range(65):
        if power == (EPSILON**k if k else Expression.num(1)):
            return k
    raise NotImplementedError(f"the dimension d enters non-polynomially: {power}")


def _eps_coefficients(f: LocalFunctional, shift: int) -> dict[int, LocalFunctional]:
    """``f`` with ``d = 4 - 2 eps``, as ``{e: coefficient of eps^e}`` times ``eps^shift`` (``d`` polynomial)."""
    expr = f.expr.replace(tn.d, Expression.num(4) - 2 * EPSILON).expand()
    out: dict[int, LocalFunctional] = {}
    if expr == Expression.num(0):
        return out
    for power, coeff in expr.coefficient_list(EPSILON):
        k = _epsilon_power(power)
        g = LocalFunctional(f.fields, coeff)
        if not g.is_zero():
            e = k + shift
            out[e] = LocalFunctional.integrate(out[e] + g) if e in out else g
    return out


def tree_series(
    order: int,
    store: OrderStore,
    brst,
    *,
    singular: Mapping[int, LocalFunctional] | None = None,
    restoring: LocalFunctional | None = None,
    upto: int = 0,
) -> dict[int, LocalFunctional]:
    """``{e: [V_{b_d deltaS^(l)} + V_{[S_q(C)]^(l)} (+ V_{b_d DeltaS^(l)})]_{eps^e}}``, ``-l <= e <= upto``, in
    ``(1/(16 pi^2))^l`` units (no loop factor): the tree side of the order-``l`` identities (GB 2.4), with the explicit
    ``d`` of ``b_d`` and of the coefficients expanded as ``d = 4 - 2 eps`` against every pole order (DESIGN 5.1,
    ``tree_finite``). ``singular``: ``{j: C_j}`` with ``deltaS^(l) = (1/(16 pi^2))^l sum_j C_j eps^-j`` (default:
    ``deltaS<l>`` of ``store`` without its loop factor); ``[S_q(C)]^(l)`` from the lower orders of ``store``;
    ``restoring``: ``DeltaS^(l)`` in loop-factor units (its ``b_d`` is added, ``eps``-free apart from ``d``)."""
    from .quadratic import quadratic_pieces

    if order < 1:
        raise ValueError(f"order >= 1, got {order}")
    lf = loop_factor(order)
    if singular is None:
        entry = store.entry(f"deltaS{order}")
        singular = {-e: LocalFunctional.integrate(f.scale(1 / lf)) for (r, e), f in entry.laurent.items() if not r}
    pieces: list[tuple[LocalFunctional, int]] = []
    for j, c in sorted(singular.items()):
        pieces.append((LocalFunctional.integrate(brst.b_d(c)), -j))
    for e, f in quadratic_pieces(store, order, brst).items():
        g = LocalFunctional.integrate(f.scale(1 / lf))
        if g.expr.contains(Expression.PI):
            raise ValueError(f"[S_q(C)]^({order}) at eps^{e}: the loop factor (1/(16 pi^2))^{order} does not cancel")
        pieces.append((g, e))
    if restoring is not None:
        pieces.append((LocalFunctional.integrate(brst.b_d(restoring)), 0))
    out: dict[int, LocalFunctional] = {}
    for f, shift in pieces:
        for e, g in _eps_coefficients(f, shift).items():
            if e <= upto:
                out[e] = LocalFunctional.integrate(out[e] + g) if e in out else g
    return {e: f for e, f in sorted(out.items()) if e >= -order}


def tree_finite(order: int, store: OrderStore, brst, **kwargs) -> LocalFunctional:
    """The ``eps^0`` coefficient of ``V_{b_d deltaS^(l)} + V_{[S_q(C)]^(l)}`` in ``d = 4 - 2 eps``: the tree part of
    ``X_l`` (eq:m-X2B; :func:`tree_series`, ``restoring`` not added)."""
    kwargs.pop("restoring", None)
    return tree_series(order, store, brst, upto=0, **kwargs).get(0, LocalFunctional(store.fields))


def tree_classes(model, tree: Mapping[int, LocalFunctional], *, order: int, target: int) -> list[tuple[str, ...]]:
    """``T_L`` (GB 2.2, C10 (2)): the ghost-number-1 classes of ``leg_classes(model, 1, physical=False)`` on which the
    tree side ``tree`` (:func:`tree_series` with the restoring counterterm) is non-zero at ``eps^n``, ``0 <= n <=
    target - order`` (hatted part for ``n = 0``), with the certified zero test."""
    simp = model.simplifier()
    out = []
    for c in leg_classes(model, 1, physical=False):
        for n in range(target - order + 1):
            f = tree.get(n)
            if f is None:
                continue
            part = _restrict(model, f, c.fields)
            if n == 0:
                part = LocalFunctional.integrate(part.evanescent(simp))
            if not part.is_zero() and not is_zero(model, part):
                out.append(c.fields)
                break
    return out


# ---------------------------------------------------------------------------------------------- checks on a store
def _is_hatted_term(term: Expression) -> bool:
    return tn.is_evanescent(term)


def _terms(expr: Expression) -> list[Expression]:
    from symbolica import AtomType

    e = expr.expand()
    if e == Expression.num(0):
        return []
    return list(e) if e.get_type() == AtomType.Add else [e]


def check_eta_evanescent(entry: StoreEntry, basis: Mapping | None = None) -> None:
    """C4 (GB 2.9) on the ``(0, 0)`` key of a ``hatDelta<L>`` entry: every term of its canonical density carries a
    hatted object (syntactic, no split: a "full minus barred" element is refused), and with a decomposition every
    element it uses has the hatted form ``e`` and hatted terms only. Raises :class:`InsertabilityError` naming the
    entry and the key."""
    coeff = entry.laurent.get((0, 0))
    if coeff is None:
        return
    bad = [t for t in _terms(coeff.expr) if not _is_hatted_term(t)]
    if bad:
        raise InsertabilityError(
            f"entry {entry.name!r}, key (0, 0): {len(bad)} term(s) without a hatted object (a four-dimensional "
            f"coordinate, or a full object written full minus barred), e.g. {bad[0]} (C4)"
        )
    if entry.coefficients is not None and (0, 0) in entry.coefficients:
        for name in entry.coefficients[(0, 0)]:
            record = None if basis is None else basis.get(name)
            if record is None:
                raise InsertabilityError(f"entry {entry.name!r}, key (0, 0): basis element {name!r} not recorded")
            if record.form != "e" or any(not _is_hatted_term(t) for t in _terms(Expression.parse(record.definition))):
                raise InsertabilityError(
                    f"entry {entry.name!r}, key (0, 0): basis element {name!r} is not a hatted element (C4)"
                )


def _hatted_anywhere(f: LocalFunctional) -> bool:
    """A hatted head in some term of the canonical density (syntactic; no split of full objects)."""
    return any(_is_hatted_term(t) for t in _terms(f.expr))


def hatted_part(model, f: LocalFunctional) -> LocalFunctional:
    """The hatted projection of ``f`` (C12 (ii), C4 on ``DeltaS``): every full object split into its barred and hatted
    parts (:meth:`~hepkit_renorm.functional.Density.split_lorentz`), the terms with a hatted object kept
    (:meth:`~hepkit_renorm.functional.Density.evanescent`). It is decided by value, so a hatted part written "full
    minus barred" (``g - gbar``, ``sp - spbar``) is seen although it has no hatted head. Every object is read in ``W``
    (module docstring, 'Checks C12 and C10 (a')')."""
    return LocalFunctional.integrate(f.evanescent(model.simplifier()))


def has_hatted_object(model, f: LocalFunctional) -> bool:
    """Whether :func:`hatted_part` of ``f`` is non-zero (certified zero test)."""
    h = hatted_part(model, f)
    return not (h.is_zero() or is_zero(model, h))


def child_tag_record(
    model, child: str, ordinary: bool, keys: Mapping[tuple[int, int], LocalFunctional]
) -> ChildTagRecord:
    """The :class:`ChildTagRecord` of a child whose pole atom is given per key ``(r, k)`` as local functionals in the
    package's vocabulary: its non-zero keys (certified) and ``hatted`` from :func:`has_hatted_object` (projection)."""
    nonzero = tuple(sorted(rk for rk, f in keys.items() if not (f.is_zero() or is_zero(model, f))))
    hatted = any(has_hatted_object(model, keys[rk]) for rk in nonzero)
    return ChildTagRecord(child, ordinary, nonzero, hatted)


# ---------------------------------------------------------------------------------------------- plain stores
_ROLES = {r.value for r in Role}


def _key(k) -> tuple[int, int]:
    if isinstance(k, str):
        parts = [int(x) for x in k.split(",")]
        return (0, parts[0]) if len(parts) == 1 else (parts[0], parts[1])
    if isinstance(k, int):
        return (0, k)
    return (int(k[0]), int(k[1]))


def _coords(v: Mapping) -> dict[str, Fraction]:
    return {str(n): Fraction(c) for n, c in sorted(v.items()) if Fraction(c)}


@dataclass(frozen=True)
class PlainEntry:
    """A store entry on plain data: ``laurent[(r, e)]`` a coordinate map ``{basis name: Fraction}`` (vertex functions
    in ``(1/(16 pi^2))^L`` units, the loop factor **not** written out); ``role`` one of the values of
    :class:`~hepkit_renorm.store.Role`. JSON keys of ``laurent``: ``"r,e"`` or ``"e"`` (as the store writes them)."""

    name: str
    loop_order: int
    role: str
    laurent: Mapping[tuple[int, int], Mapping[str, Fraction]]
    bookkeeping: str = ""
    vertex: bool = True

    def __post_init__(self) -> None:
        if self.role not in _ROLES:
            raise ValueError(f"entry {self.name!r}: role {self.role!r} is not one of {sorted(_ROLES)}")
        if self.bookkeeping not in ("", "A", "B"):
            raise ValueError(f"entry {self.name!r}: bookkeeping is '', 'A' or 'B'")
        object.__setattr__(self, "laurent", {_key(k): _coords(v) for k, v in sorted(self.laurent.items())})

    @property
    def keys(self) -> tuple[tuple[int, int], ...]:
        return tuple(sorted(self.laurent))

    def coefficient(self, key) -> dict[str, Fraction]:
        return dict(self.laurent.get(_key(key), {}))

    def to_dict(self) -> dict:
        out = {
            "name": self.name,
            "loop_order": self.loop_order,
            "role": self.role,
            "laurent": {
                f"{r},{e}" if r else f"{e}": {n: str(c) for n, c in v.items()} for (r, e), v in self.laurent.items()
            },
        }
        if self.bookkeeping:
            out["bookkeeping"] = self.bookkeeping
        if not self.vertex:
            out["vertex"] = False
        return out

    @classmethod
    def from_dict(cls, doc: Mapping) -> PlainEntry:
        return cls(
            str(doc["name"]),
            int(doc["loop_order"]),
            str(doc["role"]),
            dict(doc["laurent"]),
            str(doc.get("bookkeeping", "")),
            bool(doc.get("vertex", True)),
        )


@dataclass
class PlainStore:
    """A store on plain data (the oracle form of :class:`~hepkit_renorm.store.OrderStore` for a port): ``target``;
    ``entries``; ``basis[name] = {"class": [fields], "form": "b" | "e" | ...}`` (form ``e``: a hatted element, every
    monomial with a hatted object); ``remainder_classes`` per B* entry; ``excluded_fields`` the antighost and auxiliary
    fields (C10 (c)). Classes are sorted tuples of field names."""

    target: int
    entries: tuple[PlainEntry, ...]
    basis: Mapping[str, Mapping]
    remainder_classes: Mapping[str, Sequence[Sequence[str]]] = field(default_factory=dict)
    excluded_fields: frozenset[str] = frozenset()

    def __post_init__(self) -> None:
        self.entries = tuple(self.entries)
        names = [e.name for e in self.entries]
        if len(set(names)) != len(names):
            raise ValueError("a plain store has unique entry names")
        if not isinstance(self.target, int) or self.target < 1:
            raise ValueError(f"the target order of a store is an integer >= 1, got {self.target!r}")
        self.remainder_classes = {n: tuple(tuple(sorted(c)) for c in cs) for n, cs in self.remainder_classes.items()}
        self.excluded_fields = frozenset(self.excluded_fields)
        unknown = sorted({n for e in self.entries for v in e.laurent.values() for n in v} - set(self.basis))
        if unknown:
            raise ValueError(f"plain store: coordinates on unknown basis elements {unknown}")

    def __iter__(self):
        return iter(self.entries)

    def entry(self, name: str) -> PlainEntry:
        return next(e for e in self.entries if e.name == name)

    def element_class(self, name: str) -> tuple[str, ...]:
        return tuple(sorted(self.basis[name]["class"]))

    def hatted(self, name: str) -> bool:
        return self.basis[name].get("form") == "e"

    def classes_of(self, value: Mapping[str, Fraction]) -> set[tuple[str, ...]]:
        return {self.element_class(n) for n, c in value.items() if c}

    def restrict(self, value: Mapping[str, Fraction], cls: Sequence[str]) -> dict[str, Fraction]:
        c = tuple(sorted(cls))
        return {n: v for n, v in value.items() if self.element_class(n) == c}

    def to_dict(self) -> dict:
        return {
            "target": self.target,
            "entries": [e.to_dict() for e in self.entries],
            "basis": {n: {"class": list(b["class"]), "form": b.get("form", "")} for n, b in sorted(self.basis.items())},
            "remainder_classes": {n: [list(c) for c in cs] for n, cs in sorted(self.remainder_classes.items())},
            "excluded_fields": sorted(self.excluded_fields),
        }

    @classmethod
    def from_dict(cls, doc: Mapping) -> PlainStore:
        return cls(
            int(doc["target"]),
            tuple(PlainEntry.from_dict(e) for e in doc["entries"]),
            {n: dict(b) for n, b in doc["basis"].items()},
            {n: [tuple(c) for c in cs] for n, cs in doc.get("remainder_classes", {}).items()},
            frozenset(doc.get("excluded_fields", ())),
        )


def plain_bstar_entries(
    *,
    ghost0: GhostZeroRemainders | None = None,
    ghost1: GhostOneRemainders | None = None,
    hatted: Callable[[str], bool],
) -> list[PlainEntry]:
    """The B* entries of one order on plain coordinate maps (the oracle of :func:`bstar_entries`; rational channel
    only, values without the loop factor): ``E<l>`` and ``deltaS<l>_eta`` from ``ghost0``, ``hatDelta<l>`` and
    ``Lambda<l>`` from ``ghost1``, at exactly the keys of GB 2.7 (a computed zero keeps the key ``(0, 0)``, an empty
    auxiliary entry the key ``(0, -1)``, both with a zero value). ``hatted(name)``: whether a coordinate is on a hatted
    element; ``P D_0 = 0`` (no other coordinate in ``hatDelta*[0]``) raises :class:`RemainderIdentityError` naming the
    coordinates, then ``[0]`` keeps the hatted coordinates (GB 2.4 item 4)."""
    out: list[PlainEntry] = []
    for rem in (ghost0, ghost1):
        if rem is not None and set(rem.E if rem is ghost0 else rem.hat) - {RATIONAL}:
            raise NotImplementedError("plain_bstar_entries takes the rational channel only")
    if ghost0 is not None:
        lo = ghost0.order
        E = {(n, 0): v for n, v in ghost0.E.get(RATIONAL, {}).items() if not COORDINATES.is_zero(v)}
        out.append(PlainEntry(f"E{lo}", lo, Role.CT_FINITE.value, E or {(0, 0): {}}, "B"))
        aux = dict(ghost0.deltaS_eta.get(RATIONAL, {}))
        out.append(PlainEntry(f"deltaS{lo}_eta", lo, Role.CT_SINGULAR.value, aux or {(0, -1): {}}, "B", False))
    if ghost1 is not None:
        lo = ghost1.order
        hat = ghost1.hat.get(RATIONAL, {})
        d0 = hat.get(0, {})
        phys = {n: v for n, v in d0.items() if v and not hatted(n)}
        if phys:
            raise RemainderIdentityError(
                f"hatDelta{lo}: key (0, 0): P D_0 = {COORDINATES.describe(phys)} is not zero (X_{lo} + b DeltaS^({lo}) "
                "!= 0; never dropped)"
            )
        H = {(n, 0): v for n, v in hat.items() if not COORDINATES.is_zero(v)}
        out.append(PlainEntry(f"hatDelta{lo}", lo, Role.BREAKING.value, H or {(0, 0): {}}, "B"))
        aux = dict(ghost1.Lambda.get(RATIONAL, {}))
        out.append(PlainEntry(f"Lambda{lo}", lo, Role.BREAKING.value, aux or {(0, -1): {}}, "B", False))
    return out


def _role(e) -> str:
    return e.role if isinstance(e.role, str) and not isinstance(e.role, Role) else Role(e.role).value


def _canon(store, cls: Sequence[str]) -> tuple[str, ...]:
    if isinstance(store, PlainStore):
        return tuple(sorted(cls))
    return tuple(sorted(cls, key=store.fields.order))


def _entry_classes(store, e) -> set[tuple[str, ...]]:
    if isinstance(store, PlainStore):
        return set().union(*(store.classes_of(v) for v in e.laurent.values())) if e.laurent else set()
    return {_canon(store, c) for c in e.leg_classes()}


def _excluded(store, x: str) -> bool:
    if isinstance(store, PlainStore):
        return x in store.excluded_fields
    return store.fields[x].kind in _NO_CLASS_LEG


def _check_hat00(store, e) -> None:
    """C4 on the ``(0, 0)`` key of a ``hatDelta<L>`` entry (plain: every coordinate on a hatted element)."""
    if not isinstance(store, PlainStore):
        check_eta_evanescent(e, store.basis)
        return
    bad = sorted(n for n in e.coefficient((0, 0)) if not store.hatted(n))
    if bad:
        raise InsertabilityError(
            f"entry {e.name!r}, key (0, 0): coordinates on elements that are not hatted {bad} (a four-dimensional "
            "coordinate, or a full element written full minus barred) (C4)"
        )


def _deltas_hatted(store, e, model) -> bool:
    if isinstance(store, PlainStore):
        return any(store.hatted(n) for n in e.coefficient((0, 0)))
    f = e.coefficient(0, 0)
    if model is None:
        return _hatted_anywhere(f)
    # in loop-factor units: the zero test has no value for pi
    return has_hatted_object(model, LocalFunctional.integrate(f.scale(loop_factor(-e.loop_order))))


def check_insertable(
    store: OrderStore | PlainStore, target: int, *, structural: Iterable[StructuralZero] = (), model=None
) -> None:
    """S33 (DESIGN; GB 2.7, 2.9 C4, C11), on an :class:`~hepkit_renorm.store.OrderStore` or a :class:`PlainStore`:
    the store can be inserted at ``target``. Refuses (:class:`InsertabilityError` naming entry and key) a store whose
    recorded target is below ``target``; a missing ``hatDelta<L>`` for some ``L <= target - 1``; a missing ``E<L>``
    unless a valid :class:`StructuralZero` of order ``L`` stands for it (C10 (a'); an invalid one is refused); a B*
    vertex entry with a key other than ``(n, 0)`` or deeper than ``n <= T - L`` (``T`` the recorded target); an
    auxiliary entry with a key outside ``1 <= k <= L``, ``r - k <= T - L``; a B* entry of loop order ``>= T``; a
    ``hatDelta<L>[(0, 0)]`` with a four-dimensional coordinate (:func:`check_eta_evanescent`); a ``DeltaS<L>`` with a
    key other than ``(0, 0)`` or with a hatted coordinate (with ``model``: decided by projection,
    :func:`has_hatted_object`; without: a hatted head)."""
    if not isinstance(target, int) or target < 1:
        raise ValueError(f"the target is an integer >= 1, got {target!r}")
    if store.target < target:
        raise InsertabilityError(
            f"the store was written for target {store.target}; target {target} needs the remainders to depth n <= "
            f"{target} - L and the auxiliary keys of that window: rebuild the orders L <= {target - 1} (GB 2.7)"
        )
    names = {e.name: e for e in store}
    zeros = _valid_zeros(structural, InsertabilityError)
    for L in range(1, target):
        if f"hatDelta{L}" not in names:
            raise InsertabilityError(f"the store has no hatDelta{L}: target {target} inserts it (S33)")
        if f"E{L}" not in names and L not in zeros:
            raise InsertabilityError(
                f"the store has no E{L} and no zero-by-structure record of it: target {target} inserts it (S33)"
            )
    T = store.target
    for e in store:
        if e.bookkeeping != "B":
            continue
        L = e.loop_order
        if L >= T:
            raise InsertabilityError(f"entry {e.name!r}: a B* entry of loop order {L} in a store of target {T}")
        if e.vertex:
            bad = [k for k in e.keys if k[1] != 0 or not 0 <= k[0] <= T - L]
            if bad:
                raise InsertabilityError(
                    f"entry {e.name!r}: keys {bad}; a B* vertex has the keys (n, 0) with 0 <= n <= T - L = {T - L}"
                )
        else:
            bad = [k for k in e.keys if not (1 <= -k[1] <= L and k[0] >= 0 and k[0] + k[1] <= T - L)]
            if bad:
                raise InsertabilityError(
                    f"entry {e.name!r}: auxiliary keys {bad} outside the window (r, -k), 1 <= k <= {L}, r - k <= "
                    f"{T - L}"
                )
        if e.name.startswith("hatDelta"):
            _check_hat00(store, e)
    for e in store:
        if e.name.startswith("DeltaS") and _role(e) == Role.CT_FINITE.value and not e.bookkeeping:
            if set(e.keys) != {(0, 0)}:
                raise InsertabilityError(f"entry {e.name!r}: keys {list(e.keys)}; DeltaS<L> has the key (0, 0) only")
            if _deltas_hatted(store, e, model):
                raise InsertabilityError(f"entry {e.name!r}, key (0, 0): a hatted coordinate (DeltaS<L> is barred)")


def _valid_zeros(structural: Iterable[StructuralZero], error: type) -> dict[int, StructuralZero]:
    zeros: dict[int, StructuralZero] = {}
    for z in structural:
        if not z.valid:
            raise error(
                f"order {z.order}: a zero-by-structure record of E{z.order} needs a passing admission check and a "
                f"clean C12 witness (admission {z.admission}, C12 {z.witness}): refused (C10 (a'))"
            )
        if z.order in zeros:
            raise error(f"order {z.order}: two zero-by-structure records of E{z.order}")
        zeros[z.order] = z
    return zeros


def check_prefix(old: OrderStore | PlainStore, new: OrderStore | PlainStore, *, model=None) -> None:
    """C11 (GB 2.7, 2.9): ``new`` (rebuilt for a target ``>= old.target``) agrees with ``old`` on every key of the
    certified window of ``old`` (an absent key is a zero), for every entry of ``old``; ``old`` itself holds only keys of
    its window (:func:`check_insertable` at its own target). An :class:`~hepkit_renorm.store.OrderStore` needs
    ``model`` (certified zero test). Raises :class:`InsertabilityError` naming the entry and the key."""
    if new.target < old.target:
        raise InsertabilityError(f"C11: the new store has target {new.target} < {old.target}")
    if type(old) is not type(new):
        raise TypeError("C11 compares two stores of one kind")
    plain = isinstance(old, PlainStore)
    if not plain and model is None:
        raise ValueError("check_prefix on OrderStores needs the model (certified zero test)")
    new_by = {e.name: e for e in new}
    T = old.target
    for e in old:
        f = new_by.get(e.name)
        if f is None:
            raise InsertabilityError(f"C11: entry {e.name!r} of the old store is missing in the new one")
        L = e.loop_order
        if e.bookkeeping == "B" and e.vertex:
            window = {(n, 0) for n in range(T - L + 1)}
        elif e.bookkeeping == "B":
            window = {(r, -k) for (r, k) in auxiliary_window(L, T)} if T > L else set()
        else:
            window = set(e.keys) | set(f.keys)
        for key in sorted(window | set(e.keys)):
            a, b = e.coefficient(key), f.coefficient(key)
            if plain:
                same = COORDINATES.is_zero(COORDINATES.add(a, COORDINATES.neg(b)))
            else:
                # in loop-factor units: the zero test has no value for pi
                d = LocalFunctional.integrate(LocalFunctional.integrate(a - b).scale(loop_factor(-L)))
                same = d.is_zero() or is_zero(model, d)
            if not same:
                raise InsertabilityError(
                    f"C11: entry {e.name!r}, key {key}: the store rebuilt for target {new.target} differs from the store "
                    f"of target {T} (a prefix is required, GB 2.7)"
                )


def _project_legs(fp: Fingerprinter, samples, choice: Mapping[int, str]):
    """The samples with the spinor polarisation of leg ``i`` projected on ``choice[i]`` (``"L"`` / ``"R"``)."""
    from dataclasses import replace

    pl, pr = fp.rep.projectors
    proj = {"L": pl.astype(object), "R": pr.astype(object)}
    p = fp.field.p
    table = fp.model.fields
    pols = []
    for i, (leg, pol) in enumerate(zip(samples.legs, samples.polarisations)):
        out = pol
        if i in choice:
            for axis, slot in enumerate(table[leg.field].slots, start=1):
                if slot.space.kind == "spinor":
                    moved = np.moveaxis(out.astype(object), axis, -1)
                    out = np.moveaxis(moved.dot(proj[choice[i]].T) % p, -1, axis).astype(np.int64)
        pols.append(out)
    return replace(samples, polarisations=tuple(pols))


def _component(model, f: LocalFunctional, cls: Sequence[str], dimension: int = 6) -> str:
    """The first chiral component (physical / sterile per fermion leg) on which ``f`` does not vanish."""
    flip = {"L": "R", "R": "L"}
    fp = Fingerprinter(model, default_field(), dimension)
    smp = fp.samples(list(cls), 3, salt=97)
    spinor = [
        i for i, leg in enumerate(smp.legs) if any(s.space.kind == "spinor" for s in model.fields[leg.field].slots)
    ]
    if not spinor:
        return "the class (no fermion leg)"
    for kinds in itertools.product(("physical", "sterile"), repeat=len(spinor)):
        choice = {}
        for i, kind in zip(spinor, kinds):
            c = spinor_chirality(model, model.fields[smp.legs[i].field])
            choice[i] = c if kind == "physical" else flip[c]
        if np.any(fp.functional(f, _project_legs(fp, smp, choice)) % fp.field.p):
            return ", ".join(f"{smp.legs[i].field}: {k}" for i, k in zip(spinor, kinds))
    return "a component the chirality projections do not separate"


def check_class_coverage(
    store: OrderStore | PlainStore,
    forest_classes: Mapping[int, Mapping[int, Iterable[Sequence[str]]]],
    tree_classes: Mapping[int, Iterable[Sequence[str]]],
    *,
    model=None,
    brst=None,
    trees: Mapping[int, Mapping[int, Any]] | None = None,
    structural: Iterable[StructuralZero] = (),
) -> None:
    """C10 (GB 2.9, r2.1, r2.3) for every ``L <= T - 1`` (``T`` the store's target), on an
    :class:`~hepkit_renorm.store.OrderStore` or a :class:`PlainStore`. ``forest_classes[L][g]``: ``F^g_L``;
    ``tree_classes[L]``: ``T_L`` (:func:`tree_classes`). Refuses (:class:`ClassCoverageError`): (a) a class of
    ``F^0_L`` that ``E<L>`` was not computed on, unless a valid :class:`StructuralZero` of order ``L`` lists it (a');
    an invalid record is refused), a class of ``F^1_L`` or ``T_L`` that ``hatDelta<L>`` was not computed on, naming the
    set; (b) with ``trees`` (``trees[L][n]``: the tree side at ``eps^n`` without the loop factor, the same functional the
    order step used; a coordinate map for a plain store, a local functional with ``model`` otherwise): on every
    recorded class of ``hatDelta<L>`` and every ``0 <= n <= T - L``, ``hatDelta<L>[n]`` minus its loop part (the
    stored ``Lambda<L>`` keys with ``r - k = n``) differs from the tree coefficient (hatted part for ``n = 0``), naming
    the key and the component; (c) a B* entry on a class with an antighost or auxiliary leg, and (with ``brst``) a
    stored remainder that violates the ghost equation of a non-abelian factor after ``src_A -> src_A + d agh``."""
    T = store.target
    recorded = store.remainder_classes
    zeros = _valid_zeros(structural, ClassCoverageError)
    for L in range(1, T):
        f0 = {_canon(store, c) for c in forest_classes.get(L, {}).get(0, ())}
        f1 = {_canon(store, c) for c in forest_classes.get(L, {}).get(1, ())}
        t1 = {_canon(store, c) for c in tree_classes.get(L, ())}
        have0 = {_canon(store, c) for c in recorded.get(f"E{L}", ())}
        structural0 = {_canon(store, c) for c in zeros[L].classes} if L in zeros else set()
        have1 = {_canon(store, c) for c in recorded.get(f"hatDelta{L}", ())}
        for c in sorted(f0 - have0 - structural0):
            raise ClassCoverageError(
                f"order {L}: the class {c} of F^0_{L} (forest) has no computed E{L} class (C10 (a))"
            )
        for c in sorted((f1 | t1) - have1):
            source = "F^1 (forest)" if c in f1 else "T (tree)"
            raise ClassCoverageError(
                f"order {L}: the class {c} of {source}_{L} has no computed hatDelta{L} class (C10 (a))"
            )
    for e in store:
        if e.bookkeeping != "B":
            continue
        for c in sorted(_entry_classes(store, e)):
            if any(_excluded(store, x) for x in c):
                raise ClassCoverageError(f"entry {e.name!r}: the class {c} has an antighost or auxiliary leg (C10 (c))")
    if trees is not None:
        if isinstance(store, PlainStore):
            _check_tree_parts_plain(store, trees)
        elif model is not None:
            _check_tree_parts(store, model, trees)
        else:
            raise ValueError("C10 (b) on an OrderStore needs the model (certified zero test)")
    if brst is not None and not isinstance(store, PlainStore):
        _check_ghost_equation(store, brst)


def _check_tree_parts_plain(store: PlainStore, trees: Mapping[int, Mapping[int, Mapping[str, Fraction]]]) -> None:
    T = store.target
    names = {e.name: e for e in store}
    V = COORDINATES
    for L in range(1, T):
        hat = names.get(f"hatDelta{L}")
        if hat is None:
            continue
        lam = names.get(f"Lambda{L}")
        for c in store.remainder_classes.get(f"hatDelta{L}", ()):
            for n in range(T - L + 1):
                total = store.restrict(hat.coefficient((n, 0)), c)
                if lam is not None:
                    for rk in lam.keys:
                        if rk[0] + rk[1] == n:
                            total = V.add(total, V.neg(store.restrict(lam.coefficient(rk), c)))
                total = V.add(total, V.neg(store.restrict(trees.get(L, {}).get(n, {}), c)))
                if n == 0:
                    total = {k: v for k, v in total.items() if store.hatted(k)}
                if not V.is_zero(total):
                    raise ClassCoverageError(
                        f"order {L}, class {c}, key ({n}, 0): hatDelta{L} minus its loop part differs from the tree "
                        f"coefficient at eps^{n} on the component ({V.describe(total)}) (C10 (b))"
                    )


def _check_tree_parts(store: OrderStore, model, trees: Mapping[int, Mapping[int, LocalFunctional]]) -> None:
    T = store.target
    simp = model.simplifier()
    names = {e.name: e for e in store}
    for L in range(1, T):
        hat = names.get(f"hatDelta{L}")
        if hat is None:
            continue
        lam = names.get(f"Lambda{L}")
        unit = loop_factor(-L)
        for c in store.remainder_classes.get(f"hatDelta{L}", ()):
            for n in range(T - L + 1):
                stored = hat.coefficient(n, 0)
                loop = [lam.coefficient(rk) for rk in lam.keys if rk[0] + rk[1] == n] if lam is not None else []
                total = stored
                for f in loop:
                    total = LocalFunctional.integrate(total - f)
                total = LocalFunctional.integrate(total.scale(unit))
                tree = trees.get(L, {}).get(n)
                if tree is not None:
                    total = LocalFunctional.integrate(total - tree)
                part = _restrict(model, total, c)
                if n == 0:
                    part = LocalFunctional.integrate(part.evanescent(simp))
                if part.is_zero() or is_zero(model, part):
                    continue
                raise ClassCoverageError(
                    f"order {L}, class {c}, key ({n}, 0): hatDelta{L} minus its loop part differs from the tree "
                    f"coefficient at eps^{n} on the component ({_component(model, part, c)}) (C10 (b))"
                )


def _check_ghost_equation(store: OrderStore, brst) -> None:
    from .bases import shift_gauge_sources

    model = brst.model
    for e in (e for e in store if e.bookkeeping == "B"):
        if not e.vertex:
            continue
        for key, f in e.laurent.items():
            if f.is_zero():
                continue
            shifted = shift_gauge_sources(model, f)
            for name, fac in model.factors.items():
                if fac.abelian:
                    continue
                if not brst.ghost_equation(shifted, name).simplify(model.simplifier()).is_zero():
                    raise ClassCoverageError(
                        f"entry {e.name!r}, key {key}: the ghost equation of factor {name} fails after "
                        "src_A -> src_A + d agh (C10 (c))"
                    )


def counterterm_model(model, store: OrderStore, options: WriterOptions | None = None) -> WrittenModel:
    """The renormalised model of the store (tree level, counterterms of every order, breaking insertions) in
    Feynman gauge, through :func:`hepkit_renorm.output.write_model`."""
    if options is None:
        options = WriterOptions(substitutions=feynman_gauge(model))
    return write_model(model, store, options)
