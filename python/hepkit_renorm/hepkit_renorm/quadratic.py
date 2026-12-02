"""The quadratic Slavnov-Taylor pieces ``[S_q(C)]^(l)`` of the counterterms of lower orders (report 02_method
sec:m-vi, sec:m-beyond).

With ``C = sum_(L >= 1) C^(L)`` the counterterms of the action ``S_0 + C``, report eq:m-S-exact gives
``ST(S_0 + C) = Delta_1 + b_d C + S_q(C)``; ``S_q`` is quadratic, so its part of loop order ``l`` is::

    [S_q(C)]^(l) = sum_(L1 + L2 = l, L1, L2 >= 1) S_q(C^(L1), C^(L2))

with the bilinear :meth:`hepkit_renorm.brst.BRST.quadratic_bilinear` (``C^(L1)`` supplies the source derivative,
``C^(L2)`` the field derivative; both orderings occur when ``L1 != L2``). It vanishes at ``l = 1``.

``C^(L) = deltaS<L> + DeltaS<L>`` is read from the order store (:mod:`hepkit_renorm.store`): the singular and the
finite counterterm of order ``L``, each a series ``sum_e epsilon^e C^(L)_e`` with ``epsilon``-free coefficients that
carry the loop factor ``(1/(16 pi^2))^L``. ``C`` holds the true counterterms only, never a remainder
(``GENERAL_BOOKKEEPING`` 2.1: the trees of order ``l`` are ``b_d deltaS^(l) + [S_q(C)]^(l)`` with ``C^(L) =
deltaS^(L) + DeltaS^(L)``): the two entries are selected by name and must be counterterms of every bookkeeping
(roles ``ct_singular`` / ``ct_finite``, bookkeeping ``""``, vertices); every other entry of the order is ignored,
in particular the bookkeeping-B* entries ``E<L>`` (role ``ct_finite``, a vertex like ``DeltaS<L>``),
``hatDelta<L>``, ``deltaS<L>_eta``, ``Lambda<L>`` and the bookkeeping-A entries ``bd_deltaS<L>``, ``bd_DeltaS<L>``,
``Sq<L>``. The coefficient of ``epsilon^e`` of ``[S_q(C)]^(l)`` is the Laurent
product ``sum_(e1 + e2 = e) S_q(C^(L1)_e1, C^(L2)_e2)`` (``S_q`` is bilinear and the coefficients are
``epsilon``-free), for every exponent present: poles, the constant and positive powers alike. The dimension ``d`` is
kept symbolic inside the coefficients (no expansion of ``d = 4 - 2 epsilon`` here), and nothing is projected: the
result is the open ``d``-dimensional functional. Classes whose density cancels only up to integration by parts or
tensor identities are kept (:func:`hepkit_renorm.orders.prune` removes them before an entry is stored).
"""

from __future__ import annotations

from collections.abc import Mapping

from .brst import BRST
from .functional import LocalFunctional
from .store import OrderStore, Role

__all__ = ["counterterm_series", "laurent_bilinear", "quadratic_pieces"]

_COUNTERTERMS = (("deltaS", Role.CT_SINGULAR), ("DeltaS", Role.CT_FINITE))
"""The entries of ``C^(L)``: name stem and role (``GENERAL_BOOKKEEPING`` 2.1, module docstring)."""


def counterterm_series(store: OrderStore, order: int) -> dict[int, LocalFunctional]:
    """``{e: C^(order)_e}``: the Laurent coefficients of ``deltaS<order> + DeltaS<order>``, the true counterterms of
    that loop order (``GENERAL_BOOKKEEPING`` 2.1); no other entry of the store enters, whatever its role (``E<L>``,
    ``hatDelta<L>``, ``deltaS<L>_eta``, ``Lambda<L>``, ``bd_*<L>``, ``Sq<L>``; module docstring). A missing one of
    the two is zero (the order step drops an entry whose coefficients all vanish). Raises ``ValueError`` if the store
    holds no entry of that loop order at all (the order was not computed), if ``deltaS<order>`` or ``DeltaS<order>``
    is not a counterterm of every bookkeeping of that loop order (role ``ct_singular`` resp. ``ct_finite``,
    bookkeeping ``""``, a vertex), and if a coefficient carries a power of the tag ``eta`` (keys ``(r, e)`` with
    ``r > 0``: ``C`` is a series in ``epsilon`` only)."""
    if order < 1:
        raise ValueError(f"counterterms have loop order >= 1, got {order}")
    if order not in store.loop_orders():
        raise ValueError(f"the store holds no entry of loop order {order}")
    by_name = {entry.name: entry for entry in store}
    out: dict[int, LocalFunctional] = {}
    for stem, role in _COUNTERTERMS:
        entry = by_name.get(f"{stem}{order}")
        if entry is None:
            continue
        if entry.role is not role or entry.loop_order != order or entry.bookkeeping or not entry.vertex:
            raise ValueError(
                f"store entry {entry.name!r} is not a counterterm of loop order {order} of every bookkeeping (role "
                f"{entry.role.value!r}, loop order {entry.loop_order}, bookkeeping {entry.bookkeeping!r}, vertex "
                f"{entry.vertex}; expected {role.value!r}, {order}, '', True)"
            )
        for (r, e), coefficient in entry.laurent.items():
            if r:
                raise ValueError(f"store entry {entry.name!r} has a coefficient of eta^{r}: C is a series in eps only")
            out[e] = LocalFunctional.integrate(out[e] + coefficient) if e in out else coefficient
    return dict(sorted(out.items()))


def laurent_bilinear(
    brst: BRST, a: Mapping[int, LocalFunctional], b: Mapping[int, LocalFunctional]
) -> dict[int, LocalFunctional]:
    """``{e: sum_(e1 + e2 = e) S_q(a[e1], b[e2])}``: the bilinear ``S_q(A, B)`` of two Laurent series
    ``A = sum eps^e1 a[e1]``, ``B = sum eps^e2 b[e2]`` with ``epsilon``-free coefficients. Exponents whose density is
    identically zero are omitted."""
    out: dict[int, LocalFunctional] = {}
    for e1, x in sorted(a.items()):
        for e2, y in sorted(b.items()):
            piece = brst.quadratic_bilinear(x, y)
            if piece.is_zero():
                continue
            e = e1 + e2
            out[e] = LocalFunctional.integrate(out[e] + piece) if e in out else piece
    return {e: f for e, f in sorted(out.items()) if not f.is_zero()}


def quadratic_pieces(store: OrderStore, order: int, brst: BRST) -> dict[int, LocalFunctional]:
    """``{e: coefficient of epsilon^e of [S_q(C)]^(order)}`` (module docstring) from ``C^(L) = deltaS<L> +
    DeltaS<L>`` of the loop orders ``1 .. order - 1`` of ``store`` (:func:`counterterm_series`: never a remainder);
    empty at ``order = 1``. The coefficients carry the loop factor
    ``(1/(16 pi^2))^order``; identically zero densities are omitted, classes are not pruned."""
    if order < 1:
        raise ValueError(f"the order of [S_q(C)]^(l) is >= 1, got {order}")
    series = {L: counterterm_series(store, L) for L in range(1, order)}
    out: dict[int, LocalFunctional] = {}
    for L1 in range(1, order):
        for e, f in laurent_bilinear(brst, series[L1], series[order - L1]).items():
            out[e] = LocalFunctional.integrate(out[e] + f) if e in out else f
    return {e: f for e, f in sorted(out.items()) if not f.is_zero()}
