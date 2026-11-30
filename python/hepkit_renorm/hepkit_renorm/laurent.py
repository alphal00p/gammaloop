"""Laurent data of graphs on fingerprint samples: the coefficients ``c[r, k]`` of ``eta^r / eps^k``.

A loop back-end (:mod:`hepkit_renorm.backend`) returns the local ultraviolet data of a graph ``G`` with ``L`` loops
as exact values on the samples of a :class:`~hepkit_renorm.fingerprint.Fingerprinter`::

    T G  =  (i / (16 pi^2))^L  sum_{r >= 0, k >= 1}  c[r, k]  eta^r / eps^k  +  (finite, M_UV-dependent)

``d = 4 - 2 eps`` and ``eta`` is the evanescent tag (report 02_method sec:m-K; the conventions of the one-loop
back-end are in :mod:`hepkit_renorm.loops`). :class:`Laurent` holds the map ``(r, k) -> c[r, k]`` (one value per
sample in ``GF(p)``) and the loop number ``L`` (the units); the pole operators of sec:m-K act on it
(:meth:`Laurent.K`, :meth:`Laurent.Kf`, :meth:`Laurent.Ke`).
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from fractions import Fraction

import numpy as np

from .exact import PrimeField

__all__ = ["Laurent"]


@dataclass(frozen=True)
class Laurent:
    """Local ultraviolet data on samples: ``T G = (i/(16 pi^2))^loops sum c[r, k] eta^r / eps^k + ...``.

    ``coefficients[(r, k)]`` are arrays of values (one per sample) in ``GF(p)`` (module docstring). Graph values
    add: ``a + b`` is the sum of the two graphs (same samples and loop order).
    """

    loops: int
    field: PrimeField
    n: int
    coefficients: Mapping[tuple[int, int], np.ndarray]

    def coefficient(self, r: int, k: int) -> np.ndarray:
        """``c[r, k]`` (zeros if absent)."""
        c = self.coefficients.get((r, k))
        return c if c is not None else np.zeros(self.n, dtype=np.int64)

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
        """``K``: ``eta = eps`` first, then the pole part: ``{k - r: sum c[r, k]}`` over ``r < k``."""
        out: dict[int, np.ndarray] = {}
        for (r, k), c in self.coefficients.items():
            if r < k:
                out[k - r] = (out.get(k - r, 0) + c) % self.field.p
        return out

    def Kf(self) -> dict[tuple[int, int], np.ndarray]:
        """``K_f``: the pole part at fixed ``eta``, ``eta`` kept: ``{(r, k): c[r, k]}`` for ``k > 0``."""
        return {rk: c for rk, c in self.coefficients.items() if rk[1] > 0}

    def Ke(self) -> dict[int, np.ndarray]:
        """``K_eta = [K_f]_{eta = eps}``: ``{k - r: sum c[r, k]}`` over all ``r`` (keys ``<= 0`` are finite and
        positive powers of ``eps``)."""
        out: dict[int, np.ndarray] = {}
        for (r, k), c in self.Kf().items():
            out[k - r] = (out.get(k - r, 0) + c) % self.field.p
        return out

    def __add__(self, other: Laurent) -> Laurent:
        if other.loops != self.loops or other.field.p != self.field.p or other.n != self.n:
            raise ValueError("incompatible Laurent data")
        keys = set(self.coefficients) | set(other.coefficients)
        p = self.field.p
        return Laurent(
            self.loops, self.field, self.n, {k: (self.coefficient(*k) + other.coefficient(*k)) % p for k in keys}
        )

    def scale(self, factor: int | Fraction) -> Laurent:
        """The data times a rational number."""
        f = self.field(factor)
        return Laurent(self.loops, self.field, self.n, {k: c * f % self.field.p for k, c in self.coefficients.items()})
