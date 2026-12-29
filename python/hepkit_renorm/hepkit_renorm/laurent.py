"""Laurent data of graphs on fingerprint samples: the coefficients ``c[r, k]`` of ``eta^r / eps^k``, their units, and
the readouts of the order-``l`` recipe.

A loop back-end (:mod:`hepkit_renorm.backend`) returns the local ultraviolet data of a graph ``G`` with ``L`` loops
as exact values on the samples of a :class:`~hepkit_renorm.fingerprint.Fingerprinter`::

    K_f T G  =  (i / (16 pi^2))^L  sum_{r >= 0, k}  c[r, k]  eta^r / eps^k

``d = 4 - 2 eps`` and ``eta`` is the evanescent tag (report 02_method sec:m-K; the conventions of the one-loop
back-end are in :mod:`hepkit_renorm.loops`). :class:`Laurent` holds the map ``(r, k) -> c[r, k]`` (one value per
sample in ``GF(p)``) and the loop number ``L`` (the units); the pole operators of sec:m-K act on it
(:meth:`Laurent.K`, :meth:`Laurent.Kf`, :meth:`Laurent.Ke`). Ultraviolet back-ends return keys ``k >= 1``; an exact
back-end (complete finite parts, :attr:`Laurent.exact`) also returns ``k <= 0``.

The finite part (the keys ``r >= k``) of some back-ends is not always there: one that projects it to four dimensions has
no hatted parts in ``D != 4``. Such data come without these keys and say why (:attr:`Laurent.finite_missing`); a sum
with a graph that lacks them holds none either. Reading one of them, or a sum that holds them, is refused
(:class:`~hepkit_renorm.backend.BookkeepingError`) here, the one place that every way to a finite part passes: a missing
entry is not a zero. For the same reason a key ``k <= 0`` is read from exact data only, and a sum of exact data and
data that are not holds none (:meth:`Laurent.as_inexact`).

Transcendental channel
----------------------
``coefficients`` are the rational parts. A coefficient that is not rational is a polynomial in named transcendental
monomials (``"zeta3"``; ``"L"`` = ``log(-p^2/mu^2)`` and ``"gE"`` from exact back-ends; ``"logM"`` from a
subtraction with an auxiliary mass, ...); :attr:`Laurent.transcendental` maps each monomial to its own ``(r, k) ->
values``. A readout (below) may contain only the monomials :meth:`Constants.allowed` admits at its order: ``zeta3``
is a legitimate three-loop pole constant, a logarithm never is.

Order units
-----------
At order ``l`` a graph with ``L < l`` loops carries the remaining ``(1/(16 pi^2))^(l - L)`` in its counterterm
vertices, whose couplings the back-end applies in units (the loop factor stripped,
:func:`~hepkit_renorm.diagrams.store_families`). Its value in the units ``(i/(16 pi^2))^l`` of the order is therefore
``(-i)^(l - L)`` times its own data: :meth:`Laurent.in_order` (with the fingerprinter's image of ``i``). Class sums at
order ``l`` add the graphs of every loop number after this conversion, in one place
(:class:`~hepkit_renorm.class_results.ClassComputer`).

Readouts (:class:`Readout`)
---------------------------
The quantities the recipe reads from the class sums ``c[r, k]`` of order ``l`` (report sec:m-K, eq:m-X2B, eq:m-Xl):

=========================  ====================================================================================
``Readout.pole(j)``        ``K`` (``eta = eps`` first) at ``eps^-j``: ``sum_{k - r = j} c[r, k]``, ``j >= 1``
``Readout.finite()``       the finite read-off of bookkeeping B (eq:m-X2B, before ``Pphys``): ``sum_{r = k >= 1}
                           c[r, k]``
``Readout.kf(r, k)``       one key ``c[r, k]`` (``K_f``, the tag kept); for ``k <= 0`` it needs exact data
``Readout.at_eta_eps(n)``  the coefficient of ``eps^n`` at ``eta = eps``: ``sum_{r - k = n} c[r, k]`` (``k <= 0``
                           included); for ``n >= 0`` it needs exact data (:attr:`Laurent.exact`), ``n = 0`` is the
                           read-off of bookkeeping A (eq:m-Xl); for ``n < 0`` it is ``pole(-n)``
=========================  ====================================================================================

At ``l = 1`` (keys ``k = 1`` only) :data:`POLE` = ``pole(1)`` is ``c[0, 1] = N0`` and :data:`BREAKING` =
``finite()`` is ``c[1, 1] = N1`` exactly. The named quantities ``"pole"`` and ``"breaking"`` of the class-data
providers (:mod:`hepkit_renorm.matching`) are these two readouts (:meth:`Readout.of`).
"""

from __future__ import annotations

from collections.abc import Iterator, Mapping
from dataclasses import dataclass, field, replace
from fractions import Fraction
from typing import TYPE_CHECKING, Literal

import numpy as np

from .exact import PrimeField

if TYPE_CHECKING:
    from .fingerprint import Fingerprinter

__all__ = ["BREAKING", "POLE", "Constants", "Laurent", "NonLocalReadout", "Readout"]

RATIONAL = "1"
"""The name of the rational channel in :meth:`Readout.apply`."""


class NonLocalReadout(ValueError):
    """A readout (or a graph's pole data, check C1) that contains a transcendental monomial its order does not admit:
    a logarithm, ``gamma_E`` or a master constant in a pole of bookkeeping B is a sign of a non-local remainder or of
    an unsubtracted subgraph (``GENERAL_BOOKKEEPING`` 2.9, C1)."""


def _zeros(n: int) -> np.ndarray:
    return np.zeros(n, dtype=np.int64)


@dataclass(frozen=True)
class Laurent:
    """Local ultraviolet data on samples: ``K_f T G = (i/(16 pi^2))^loops sum c[r, k] eta^r / eps^k``.

    ``coefficients[(r, k)]`` are arrays of values (one per sample) in ``GF(p)`` (module docstring): the rational
    parts. ``transcendental[t][(r, k)]`` are the parts of the transcendental monomial ``t``. ``exact``: every
    coefficient through ``eps^0`` (``k <= 0`` included) is present (exact back-ends only). ``finite_missing``: why the
    finite part (the keys ``r >= k``) is not in the data, empty when it is complete (:meth:`without_finite`, module
    docstring); data with a reason hold no such key, whatever they are made of. Graph values add: ``a + b`` is the sum
    of the two graphs (same samples and loop number); the sum is exact iff both are, and holds a key ``k <= 0`` only
    then; it has a finite part iff both have one.
    """

    loops: int
    field: PrimeField
    n: int
    coefficients: Mapping[tuple[int, int], np.ndarray]
    transcendental: Mapping[str, Mapping[tuple[int, int], np.ndarray]] = field(default_factory=dict)
    exact: bool = False
    finite_missing: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if RATIONAL in self.transcendental:
            raise ValueError(f"{RATIONAL!r} names the rational part, not a transcendental monomial")
        if self.finite_missing:  # in a sum, what is there would be the finite part of some of its graphs only

            def poles(per: Mapping[tuple[int, int], np.ndarray]) -> dict[tuple[int, int], np.ndarray]:
                return {rk: c for rk, c in per.items() if rk[0] < rk[1]}

            object.__setattr__(self, "coefficients", poles(self.coefficients))
            object.__setattr__(self, "transcendental", {t: poles(per) for t, per in self.transcendental.items()})

    def without_finite(self, reason: str) -> Laurent:
        """The data without the finite part (the keys ``r >= k`` of every channel), which cannot be read because of
        ``reason`` (a text that goes on after the name of what is read: ``"in D = 6: ..."``)."""
        return replace(self, exact=False, finite_missing=tuple(dict.fromkeys((*self.finite_missing, reason))))

    def as_inexact(self) -> Laurent:
        """The data as an ultraviolet back-end gives them: not :attr:`exact`, and without the keys ``k <= 0`` in any
        channel. What a sum has to take when one of its terms is not exact: these keys would be those of the others."""

        def upper(per: Mapping[tuple[int, int], np.ndarray]) -> dict[tuple[int, int], np.ndarray]:
            return {rk: c for rk, c in per.items() if rk[1] >= 1}

        trans = {t: upper(per) for t, per in self.transcendental.items()}
        return replace(self, coefficients=upper(self.coefficients), transcendental=trans, exact=False)

    def need_finite(self, what: str) -> None:
        """Refuse (:class:`~hepkit_renorm.backend.BookkeepingError`) to read ``what`` when it holds a finite part that
        is missing (:attr:`finite_missing`)."""
        if self.finite_missing:
            from .backend import BookkeepingError  # the protocol module imports this one

            raise BookkeepingError(f"{what} {'; '.join(self.finite_missing)}")

    def need_exact(self, what: str) -> None:
        """Refuse (:class:`~hepkit_renorm.backend.BookkeepingError`) to read ``what``, which needs the keys ``k <= 0``,
        from data that are not :attr:`exact`: an ultraviolet back-end does not return them."""
        if not self.exact:
            from .backend import BookkeepingError  # the protocol module imports this one

            raise BookkeepingError(
                f"{what} needs complete finite parts (exact data); the data come from a back-end without them"
            )

    def coefficient(self, r: int, k: int) -> np.ndarray:
        """``c[r, k]``, rational part; zeros if absent. Refused like the readout ``kf(r, k)`` of :class:`Readout`: a
        finite part that is missing (:meth:`need_finite`), and a key ``k <= 0`` of data that are not exact
        (:meth:`need_exact`)."""
        if r >= k:
            self.need_finite(f"c[{r}, {k}]")
        if k <= 0:
            self.need_exact(f"c[{r}, {k}]")
        c = self.coefficients.get((r, k))
        return c if c is not None else _zeros(self.n)

    def channel(self, monomial: str) -> Mapping[tuple[int, int], np.ndarray]:
        """The coefficients of one channel: :data:`RATIONAL` (``"1"``) or a transcendental monomial (empty if
        absent); a missing finite part has no keys here (:attr:`finite_missing`)."""
        return self.coefficients if monomial == RATIONAL else self.transcendental.get(monomial, {})

    def channels(self) -> Iterator[tuple[str, Mapping[tuple[int, int], np.ndarray]]]:
        """``(name, coefficients)`` of the rational channel and of every transcendental monomial."""
        yield RATIONAL, self.coefficients
        yield from self.transcendental.items()

    def nonzero_monomials(self, keys=None) -> set[str]:
        """The transcendental monomials with a non-zero value (at the keys ``keys``, all keys if ``None``)."""
        p = self.field.p
        return {
            t
            for t, per in self.transcendental.items()
            if any(np.any(np.asarray(c) % p) for rk, c in per.items() if keys is None or rk in keys)
        }

    @property
    def N0(self) -> np.ndarray:
        """One loop: ``N0 = c[0, 1]``, the residue of the pole (eq:N0N1)."""
        self._one_loop()
        return self.coefficient(0, 1)

    @property
    def N1(self) -> np.ndarray:
        """One loop: ``N1 = c[1, 1]``, the coefficient of ``eta / eps`` (eq:N0N1)."""
        self._one_loop()
        return self.coefficient(1, 1)

    def _one_loop(self) -> None:
        if self.loops != 1:
            raise ValueError("N0 and N1 are one-loop names; use coefficient(r, k)")

    def K(self) -> dict[int, np.ndarray]:
        """``K``: ``eta = eps`` first, then the pole part: ``{k - r: sum c[r, k]}`` over ``r < k`` (rational part)."""
        out: dict[int, np.ndarray] = {}
        for (r, k), c in self.coefficients.items():
            if r < k:
                out[k - r] = (out.get(k - r, 0) + c) % self.field.p
        return out

    def Kf(self) -> dict[tuple[int, int], np.ndarray]:
        """``K_f``: the pole part at fixed ``eta``, ``eta`` kept: ``{(r, k): c[r, k]}`` for ``k > 0`` (rational
        part)."""
        self.need_finite("K_f")
        return {rk: c for rk, c in self.coefficients.items() if rk[1] > 0}

    def Ke(self) -> dict[int, np.ndarray]:
        """``K_eta = [K_f]_{eta = eps}``: ``{k - r: sum c[r, k]}`` over all ``r`` (keys ``<= 0`` are finite and
        positive powers of ``eps``; rational part)."""
        out: dict[int, np.ndarray] = {}
        for (r, k), c in self.Kf().items():
            out[k - r] = (out.get(k - r, 0) + c) % self.field.p
        return out

    # ------------------------------------------------------------------ arithmetic
    def _map(self, fn) -> tuple[dict, dict]:
        coeffs = {rk: fn(c) for rk, c in self.coefficients.items()}
        trans = {t: {rk: fn(c) for rk, c in per.items()} for t, per in self.transcendental.items()}
        return coeffs, trans

    def __add__(self, other: Laurent) -> Laurent:
        if other.loops != self.loops or other.field.p != self.field.p or other.n != self.n:
            raise ValueError("incompatible Laurent data")
        p = self.field.p
        exact = self.exact and other.exact
        one, two = (self, other) if exact else (self.as_inexact(), other.as_inexact())

        def add(a: Mapping, b: Mapping) -> dict:
            return {
                k: (np.asarray(a.get(k, _zeros(self.n))) + np.asarray(b.get(k, _zeros(self.n)))) % p
                for k in set(a) | set(b)
            }

        names = set(one.transcendental) | set(two.transcendental)
        trans = {t: add(one.transcendental.get(t, {}), two.transcendental.get(t, {})) for t in sorted(names)}
        return Laurent(
            self.loops,
            self.field,
            self.n,
            add(one.coefficients, two.coefficients),
            trans,
            exact,
            tuple(dict.fromkeys((*self.finite_missing, *other.finite_missing))),
        )

    def scale(self, factor: int | Fraction) -> Laurent:
        """The data times a rational number."""
        return self.multiply(self.field(factor))

    def multiply(self, value: int | np.ndarray) -> Laurent:
        """The data times a value in ``GF(p)`` (a number, or one value per sample)."""
        p = self.field.p
        v = np.asarray(value, dtype=object)
        coeffs, trans = self._map(lambda c: (np.asarray(c, dtype=object) * v % p).astype(np.int64))
        return Laurent(self.loops, self.field, self.n, coeffs, trans, self.exact, self.finite_missing)

    def in_order(self, order: int, fingerprinter: Fingerprinter) -> Laurent:
        """The data in the units ``(i/(16 pi^2))^order`` of order ``order``: ``(-i)^(order - loops)`` times the data
        (module docstring), with the image of ``i`` of ``fingerprinter``; the loop number becomes ``order``."""
        if fingerprinter.field.p != self.field.p:
            raise ValueError("the fingerprinter works over another prime")
        shift = order - self.loops
        if shift < 0:
            raise ValueError(f"a graph with {self.loops} loops has no data at order {order}")
        if shift == 0:
            return self
        p = self.field.p
        factor = pow((-fingerprinter.rep.i) % p, shift, p)
        return replace(self.multiply(factor), loops=order)


# ---------------------------------------------------------------------------------------------- readouts
class Constants:
    """The transcendental monomials a readout of order ``l`` may contain (``GENERAL_BOOKKEEPING`` 2.9 C1, DESIGN
    S35): none up to two loops, ``zeta3`` from three loops, ``zeta4`` and ``zeta5`` at four loops."""

    _BY_ORDER = {1: frozenset(), 2: frozenset(), 3: frozenset({"zeta3"}), 4: frozenset({"zeta3", "zeta4", "zeta5"})}

    @staticmethod
    def allowed(order: int) -> frozenset[str]:
        """The admitted monomials at order ``order`` (``1 <= order <= 4``; the constants of five loops are not
        stated by the design, so a higher order is refused)."""
        if order < 1:
            raise ValueError(f"order {order}: readouts exist from order 1")
        if order not in Constants._BY_ORDER:
            raise NotImplementedError(f"the constants allowed at order {order} are not stated (orders 1 to 4)")
        return Constants._BY_ORDER[order]


@dataclass(frozen=True)
class Readout:
    """A quantity read from class sums (module docstring). Build it with :meth:`pole`, :meth:`finite`, :meth:`kf`,
    :meth:`at_eta_eps` or :meth:`of`; ``monomial`` selects the channel that :meth:`value` returns (default the
    rational part ``"1"``, :meth:`on`)."""

    kind: Literal["pole", "finite", "kf", "eta_eps"]
    j: int = 0
    r: int = 0
    k: int = 0
    n: int = 0
    monomial: str = RATIONAL

    def __post_init__(self) -> None:
        if self.kind not in ("pole", "finite", "kf", "eta_eps"):
            raise ValueError(f"unknown readout {self.kind!r}")
        if self.kind == "pole" and self.j < 1:
            raise ValueError("pole(j) needs j >= 1")
        if self.kind == "kf" and self.r < 0:
            raise ValueError("kf(r, k) needs r >= 0")

    @staticmethod
    def pole(j: int) -> Readout:
        """``K`` at ``eps^-j``: ``sum_{k - r = j} c[r, k]``."""
        return Readout("pole", j=j)

    @staticmethod
    def finite() -> Readout:
        """The finite read-off of bookkeeping B: ``sum_{r = k >= 1} c[r, k]``."""
        return Readout("finite")

    @staticmethod
    def kf(r: int, k: int) -> Readout:
        """The key ``c[r, k]``."""
        return Readout("kf", r=r, k=k)

    @staticmethod
    def at_eta_eps(n: int) -> Readout:
        """The coefficient of ``eps^n`` at ``eta = eps``: ``sum_{r - k = n} c[r, k]`` (exact data for ``n >= 0``)."""
        return Readout("eta_eps", n=n)

    @staticmethod
    def of(quantity: str | Readout) -> Readout:
        """A readout, or the readout of a named quantity of the class-data providers: ``"pole"`` (:data:`POLE`) or
        ``"breaking"`` (:data:`BREAKING`)."""
        if isinstance(quantity, Readout):
            return quantity
        if quantity == "pole":
            return POLE
        if quantity == "breaking":
            return BREAKING
        raise ValueError(f"unknown quantity {quantity!r}")

    def on(self, monomial: str) -> Readout:
        """The same readout on another channel (``"1"`` or a transcendental monomial)."""
        return Readout(self.kind, self.j, self.r, self.k, self.n, monomial)

    def __str__(self) -> str:
        what = {
            "pole": f"pole({self.j})",
            "finite": "finite()",
            "kf": f"kf({self.r}, {self.k})",
            "eta_eps": f"at_eta_eps({self.n})",
        }[self.kind]
        return what if self.monomial == RATIONAL else f"{what}[{self.monomial}]"

    def keys(self, available) -> list[tuple[int, int]]:
        """The keys ``(r, k)`` among ``available`` that this readout sums."""
        if self.kind == "pole":
            return sorted(rk for rk in available if rk[1] - rk[0] == self.j)
        if self.kind == "finite":
            return sorted(rk for rk in available if rk[0] == rk[1] >= 1)
        if self.kind == "kf":
            return [(self.r, self.k)] if (self.r, self.k) in available else []
        return sorted(rk for rk in available if rk[0] - rk[1] == self.n)

    def needs_exact(self) -> bool:
        """True for the readouts that need complete finite parts: ``at_eta_eps(n)`` with ``n >= 0`` and ``kf(r, k)``
        with ``k <= 0`` (a key an ultraviolet back-end does not return, so its absence is not a zero)."""
        return (self.kind == "eta_eps" and self.n >= 0) or (self.kind == "kf" and self.k <= 0)

    def reads_finite(self) -> bool:
        """True for the readouts that sum a finite part (``r >= k``): ``finite()``, ``at_eta_eps(n)`` with ``n >= 0``
        and ``kf(r, k)`` with ``r >= k``."""
        if self.kind == "kf":
            return self.r >= self.k
        return self.kind == "finite" or (self.kind == "eta_eps" and self.n >= 0)

    def apply(self, lau: Laurent, allowed: frozenset[str] = frozenset()) -> dict[str, np.ndarray]:
        """``{"1": rational part, t: part of each allowed monomial t}`` of the readout on ``lau`` (a monomial that is
        zero on the readout's keys is omitted). Raises :class:`NonLocalReadout` if a monomial outside ``allowed`` is
        non-zero on the readout's keys, and :class:`~hepkit_renorm.backend.BookkeepingError` if the readout needs
        exact data and ``lau`` is not exact, or sums a finite part that ``lau`` lacks (:meth:`Laurent.need_finite`)."""
        if self.reads_finite():
            lau.need_finite(str(self))
        if self.needs_exact():
            lau.need_exact(str(self))
        p = lau.field.p
        out: dict[str, np.ndarray] = {}
        for name, per in lau.channels():
            total = _zeros(lau.n)
            for rk in self.keys(per):
                total = (total + np.asarray(per[rk], dtype=np.int64)) % p
            if name == RATIONAL:
                out[name] = total
            elif np.any(total):
                if name not in allowed:
                    raise NonLocalReadout(f"{self}: the monomial {name!r} is not admitted (allowed: {sorted(allowed)})")
                out[name] = total
        return out

    def value(self, lau: Laurent, allowed: frozenset[str] = frozenset()) -> np.ndarray:
        """The channel :attr:`monomial` of :meth:`apply` (zeros if it vanishes)."""
        return self.apply(lau, allowed).get(self.monomial, _zeros(lau.n))


POLE = Readout.pole(1)
"""The pole of order one, ``K`` at ``eps^-1``; at ``l = 1`` exactly ``c[0, 1] = N0``."""
BREAKING = Readout.finite()
"""The finite read-off of bookkeeping B; at ``l = 1`` exactly ``c[1, 1] = N1`` (``P N1`` on physical samples)."""
