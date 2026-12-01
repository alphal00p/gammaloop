"""The exact reference of the two-loop toy (report 02_method sec:m-beyond), computed at test time.

:func:`toy_reference` runs the copy ``tests/oracles/toy_nested.py`` (provenance in its header) in the report's
configuration ``2 1 l+k kp`` (outer denominators ``(k^2)^2 (k+p)^2``, outer numerator ``k.p``, inner numerator
``hat(l + k)^2``) and returns its objects; nothing is typed in. Conventions of the oracle: Euclidean, measure
``d^dk / pi^(d/2)`` per loop, ``d = 4 - 2 eps``, ``p^2 = 1``, ``L = log p^2``; every result is the coefficient of
``pbar^2`` after ``P_phys`` (``phat -> 0``).

The one-loop subgraph ``gamma(k) = int_l (lhat + khat)^2 / (l^2 (l + k)^2)`` (the class ``(F, gh_X)`` of the toy
model, :mod:`toy_two_loop.model`) has ``K_f T gamma = (e0 khat^2 - 2 eta c3 k^2) / eps``: ``N0 = e0 khat^2`` and
``N1 = -2 c3 k^2`` (``e0 = 1/3``, ``c3 = -1/12``: ``khat^2/3`` and ``k^2/6``), so ``P N1 = -2 c3 kbar^2`` and
``Evan N1 = -2 c3 khat^2``. The two-loop sums of bookkeepings A and B are the oracle's ``S_A``, ``S_B`` (series in
``eps`` whose coefficients are polynomials in ``eta``, ``L`` and ``gammaE``).
"""

from __future__ import annotations

import contextlib
import functools
import io
import runpy
import sys
from dataclasses import dataclass
from pathlib import Path

import sympy as sp

ORACLE = Path(__file__).resolve().parent.parent / "oracles" / "toy_nested.py"
REPORT_ARGUMENTS = ("2", "1", "l+k", "kp")
"""The report's configuration of the toy (scout_toy 2.1)."""


@dataclass(frozen=True)
class ToyReference:
    """The objects of one run of the oracle."""

    namespace: dict
    output: str

    @property
    def e0(self) -> sp.Rational:
        """The pole of the ``khat^2`` coefficient of the subgraph: ``N0 = e0 khat^2``."""
        return sp.Rational(self.namespace["e0"])

    @property
    def c3(self) -> sp.Rational:
        """The pole of the coefficient of ``ghat^mu_mu k^2`` of the subgraph: ``N1 = -2 c3 k^2``."""
        return sp.Rational(self.namespace["c3"])

    @property
    def n1(self) -> sp.Rational:
        """The coefficient of ``k^2`` in ``N1`` (``-2 c3``)."""
        return -2 * self.c3

    @property
    def eta(self) -> sp.Symbol:
        return self.namespace["eta"]

    def series(self, name: str, eta) -> dict[int, sp.Expr]:
        """``{k: coefficient of eps^k}`` of the oracle's function ``name`` (``"S_A"``, ``"S_B"``, ``"graph"``) at
        the tag value ``eta`` (a symbol, or the oracle's ``EPS`` series)."""
        s = self.namespace[name](eta)
        return {k: sp.expand(v) for k, v in s.c.items()}

    def checks(self) -> list[str]:
        """The oracle's printed check lines ``(1)`` to ``(5)`` (for a failure message)."""
        return [line for line in self.output.splitlines() if line.lstrip().startswith("(")]


@functools.lru_cache(maxsize=None)
def toy_reference(arguments: tuple[str, ...] = REPORT_ARGUMENTS) -> ToyReference:
    """Run the oracle with ``arguments`` (its command line) and return its namespace and printed output (a few
    seconds; cached per argument set)."""
    saved = sys.argv
    buffer = io.StringIO()
    try:
        sys.argv = [str(ORACLE), *arguments]
        with contextlib.redirect_stdout(buffer):
            namespace = runpy.run_path(str(ORACLE), run_name="toy_nested")
    finally:
        sys.argv = saved
    return ToyReference(namespace, buffer.getvalue())
