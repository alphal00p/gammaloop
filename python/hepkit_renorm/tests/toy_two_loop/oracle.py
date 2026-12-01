"""The exact reference of the two-loop toy (report 02_method sec:m-beyond), computed at test time.

:func:`toy_reference` runs the copy ``tests/oracles/toy_nested.py`` in the report's configuration ``2 1 l+k kp``
(outer denominators ``(k^2)^2 (k+p)^2``, outer numerator ``k.p``, inner numerator ``hat(l + k)^2``) and returns its
objects; nothing is typed in. Conventions of the oracle (the units and the map to the package's and the engine's
keys: :mod:`toy_two_loop`, section "Conventions"): Euclidean, measure ``d^dk / pi^(d/2)`` per loop, no couplings,
``d = 4 - 2 eps``, ``p^2 = 1``, ``L = log p^2``; its own functions (``graph``, ``cog``, ``S_A``, ``S_B``) return the
coefficient of ``pbar^2`` after ``P_phys`` (``phat -> 0``).

The one-loop subgraph ``gamma(k) = int_l (lhat + khat)^2 / (l^2 (l + k)^2)`` (the class ``(F, gh_X)`` of the toy
model, :mod:`toy_two_loop.model`) has ``K_f T gamma = (e0 khat^2 - 2 eta c3 k^2) / eps``: ``N0 = e0 khat^2`` and
``N1 = -2 c3 k^2`` (report: ``(khat^2/3 + eta k^2/6)/eps``), so ``P N1 = -2 c3 kbar^2`` and ``Evan N1 = -2 c3
khat^2``. The two-loop sums of bookkeepings A and B are the oracle's ``S_A``, ``S_B`` (series in ``eps`` whose
coefficients are polynomials in ``eta``, ``L`` and ``gammaE``).

Per graph and unprojected (:meth:`ToyReference.unprojected`, :meth:`ToyReference.graph_keys`)
------------------------------------------------------------------------------------------------
The oracle projects with ``P_phys`` inside ``graph`` and ``cog``. :meth:`ToyReference.unprojected` evaluates the same
integrals of the oracle (its tensor coefficients ``E``, ``C3`` of the child, the rank-3 coefficients ``A``, ``B`` of
the cographs, ``Ve``, ``V0`` and the powers ``(p^2)^(-n eps)``) without the projection: the external momentum lives in
``4 + dh`` dimensions, ``p^2 = pb2 + ph2`` (:data:`PB2` = ``pbar^2``, :data:`PH2` = ``phat^2``, Euclidean squares), and
the rank-3 tensor ``int k^mu k^nu k^rho (...) = A (g^{mu nu} p^rho + 2 perms) + B p^mu p^nu p^rho / p^2`` is
contracted with the vertex of the child or of the cograph under the oracle's tag rule (closed hatted trace ``-2
eta``, barred trace ``4``, full ``d``):

- ``khat^2 (k.p)`` (hatted vertex): ``A (-2 eta p^2 + 2 phat^2) + B phat^2``;
- ``kbar^2 (k.p)`` (barred vertex): ``A (4 p^2 + 2 pbar^2) + B pbar^2``;
- ``k^2 (k.p)`` (full vertex; ``k^2`` cancels a denominator): ``V p^2``.

At ``pb2 = 1, ph2 = 0`` these are the oracle's own ``graph`` and ``cog`` (asserted by the tests). The pieces
(:data:`PIECES`): bookkeeping B in the forest form (children in place) ``"(a)"`` = ``K_f T Rbar_eta`` of the
two-loop graph = ``"(a) bare"`` + ``"(a) child"`` (the cograph with ``-K_f T gamma``), ``"(c')"`` (the cograph with
``hatDelta1 = Evan N1``) and ``"S_B"``; bookkeeping A in the vertex form ``"(a) bare"``, ``"(c) bd_deltaS1"`` (the
cograph with ``-N0/eps``), ``"(c) bd_DeltaS1"`` (the cograph with ``-P N1``) and ``"S_A"``. :meth:`graph_keys` gives
the keys ``(r, k)`` (coefficient of ``eta^r / eps^k``) per structure ``"pb2"``, ``"ph2"``: rational for the poles of
the local pieces of B, with ``L`` and ``gammaE`` in finite parts and in the non-local pieces.

Provenance of the unprojected values: computed here from the copy of the oracle (no number typed in). When this was
written (2026-12-01) every key of ``"(a)"`` and ``"(c')"``, poles and finite parts, was equal to the reviewed
reference of ``toy_bstar_ref`` (``SCRATCHPAD/automation/stageE/toy_bstar_ref/toy_bstar_reference.json``, sha256
``24e0929250241c2ab27b3e4ac17e87c560624d8ed9254f8b5a24a2f249e02bd9``, family ``toy2``, class
``C2[cog.gamma1]@2``, ``graph_keys_split_k_ge_0``: ``cog<gamma1>`` = ``"(a)"``,
``cog<[hatDelta*1(C1[gamma1])]>`` = ``"(c')"``, ``qbar2`` = ``"pb2"``, ``qhat2`` = ``"ph2"``), every pole key equal
to the engine's ``crates/gammalooprs/tests/resources/uv_bmhv/toy_two_loop/toy_values.json`` (branch ``engine``,
``graph_a``, ``graph_c_prime``) and to the ``oracle_keys`` of ``exact_ref``'s ``records_order2.json`` (script
``SCRATCHPAD/automation/stageE/toy_fixture/fix/proto_unprojected.py``); in the tests the cographs are compared with the
package's own one-loop back-end (``test_toy_order1.py``).

Provenance of the copy: ``tests/oracles/toy_nested.py`` is a copy of ``SCRATCHPAD/phase7/verify_beyond/toy_nested.py``
of the one-loop gamma5 project (its header gives the sha256 of the source). ``SCRATCHPAD`` is not under version
control, so there is no commit to name; the copy differs from the source by its header and the Ruff layout and is
AST-identical to it (checked by the review of ``toy_fixture``, 2026-12-01).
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

PB2, PH2 = sp.symbols("pb2 ph2")
"""``pbar^2`` and ``phat^2`` of the external momentum (Euclidean squares; ``p^2 = pb2 + ph2``)."""

STRUCTURES = {"pb2": PB2, "ph2": PH2}
"""The two structures of a key of the class ``(E, gh_X)`` (:meth:`ToyReference.graph_keys`)."""

PIECES = {
    "(a) bare": "the two-loop graph (a) alone (no subtraction; non-local)",
    "(a) child": "the cograph with the child counterterm -K_f T gamma (bookkeeping B, in place in (a))",
    "(a)": "K_f T Rbar_eta of graph (a): (a) bare + (a) child (bookkeeping B, forest form)",
    "(c')": "the cograph with hatDelta1 = Evan N1 (bookkeeping B)",
    "S_B": "(a) + (c')",
    "(c) bd_deltaS1": "the cograph with -N0/eps (bookkeeping A)",
    "(c) bd_DeltaS1": "the cograph with -P N1 (bookkeeping A)",
    "S_A": "(a) bare + (c) bd_deltaS1 + (c) bd_DeltaS1 (bookkeeping A; non-local at fixed eta)",
}
"""The per-graph pieces of :meth:`ToyReference.unprojected` (module docstring)."""


@dataclass(frozen=True)
class ToyReference:
    """The objects of one run of the oracle."""

    namespace: dict
    output: str
    arguments: tuple[str, ...] = REPORT_ARGUMENTS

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

    @property
    def log(self) -> sp.Symbol:
        """The oracle's ``L = log p^2``."""
        return self.namespace["L"]

    @property
    def gamma_e(self) -> sp.Symbol:
        """The oracle's Euler constant ``gammaE``."""
        return self.namespace["EG"]

    def series(self, name: str, eta) -> dict[int, sp.Expr]:
        """``{k: coefficient of eps^k}`` of the oracle's function ``name`` (``"S_A"``, ``"S_B"``, ``"graph"``) at
        the tag value ``eta`` (a symbol, or the oracle's ``EPS`` series)."""
        s = self.namespace[name](eta)
        return {k: sp.expand(v) for k, v in s.c.items()}

    def checks(self) -> list[str]:
        """The oracle's printed check lines ``(1)`` to ``(5)`` (for a failure message)."""
        return [line for line in self.output.splitlines() if line.lstrip().startswith("(")]

    # ------------------------------------------------------------------------------------------ unprojected
    def unprojected(self, piece: str, eta=None) -> dict[int, sp.Expr]:
        """``{k: coefficient of eps^k}`` of one piece of :data:`PIECES` without ``P_phys``: polynomials in
        :data:`PB2`, :data:`PH2`, ``eta`` (or the value ``eta``: a symbol or the oracle's ``EPS``), ``L`` and
        ``gammaE`` (module docstring). Only in the report's configuration."""
        if self.arguments != REPORT_ARGUMENTS:
            raise ValueError(f"unprojected pieces exist for the report's configuration only, not {self.arguments}")
        if piece not in PIECES:
            raise KeyError(f"unknown piece {piece!r}; known: {sorted(PIECES)}")
        s = self._pieces(self.eta if eta is None else eta)[piece]
        return {k: sp.expand(v) for k, v in s.c.items() if sp.expand(v) != 0}

    def graph_keys(self, piece: str, *, poles_only: bool = True) -> dict[tuple[int, int], dict[str, sp.Expr]]:
        """``{(r, k): {"pb2": .., "ph2": ..}}``: the coefficient of ``eta^r / eps^k`` of :meth:`unprojected` per
        structure (:data:`STRUCTURES`), the non-zero ones; poles (``k >= 1``) only unless ``poles_only`` is false."""
        return self.keys(self.unprojected(piece), poles_only=poles_only)

    def keys(self, series: dict[int, sp.Expr], *, poles_only: bool = True) -> dict[tuple[int, int], dict[str, sp.Expr]]:
        """The keys of an unprojected series (:meth:`unprojected`, :meth:`cograph`) as in :meth:`graph_keys`. Raises
        ``ValueError`` on a term that is not linear in the squares."""
        out: dict[tuple[int, int], dict[str, sp.Expr]] = {}
        for power, coeff in series.items():
            k = -power
            if poles_only and k < 1:
                continue
            for (r, a, b), v in sp.Poly(coeff, self.eta, PB2, PH2).terms():
                if (a, b) not in ((1, 0), (0, 1)):
                    raise ValueError(f"a term {PB2}^{a} {PH2}^{b} at eps^{power}")
                v = sp.expand(v)
                if v != 0:
                    out.setdefault((r, k), {})["pb2" if a else "ph2"] = v
        return out

    def cograph(self, vh, vk, vb, eta=None) -> dict[int, sp.Expr]:
        """The unprojected cograph with the vertex ``vh khat^2 + vk k^2 + vb kbar^2`` (the oracle's ``cog`` without
        ``P_phys``; ``vh``, ``vk``, ``vb`` numbers): ``{k: coefficient of eps^k}``."""
        s = self._cograph(vh, vk, vb, self.eta if eta is None else eta)
        return {k: sp.expand(v) for k, v in s.c.items() if sp.expand(v) != 0}

    def _cograph(self, vh, vk, vb, eta):
        """The oracle's ``cog(vh, vk, vb, eta)`` without ``P_phys`` (a series of the oracle)."""
        ns = self.namespace
        a, b = ns["A3b"], ns["B3b"]
        return (vh * _hatted(a, b, eta) + vk * ns["V0"] * (PB2 + PH2) + vb * _barred(a, b)) * ns["pw"](1)

    def _pieces(self, eta) -> dict[str, object]:
        ns = self.namespace
        inv = ns["EPS"].inv()
        e0, c3 = ns["e0"], ns["c3"]
        hatted = _hatted(ns["A3a"], ns["B3a"], eta)
        bare = (ns["E"] * hatted + (-2 * eta) * ns["C3"] * ns["Ve"] * (PB2 + PH2)) * ns["pw"](2)
        child = self._cograph(-e0 * inv, 2 * c3 * eta * inv, 0, eta)
        c_prime = self._cograph(-2 * c3, 0, 0, eta)
        c_pole = self._cograph(-e0 * inv, 0, 0, eta)
        c_barred = self._cograph(0, 0, 2 * c3, eta)
        return {
            "(a) bare": bare,
            "(a) child": child,
            "(a)": bare + child,
            "(c')": c_prime,
            "S_B": bare + child + c_prime,
            "(c) bd_deltaS1": c_pole,
            "(c) bd_DeltaS1": c_barred,
            "S_A": bare + c_pole + c_barred,
        }


def _hatted(a, b, eta):
    """``ghat_{mu nu} p_rho`` contracted with ``A (g^{mu nu} p^rho + 2 perms) + B p^mu p^nu p^rho / p^2``: ``A (-2 eta
    p^2 + 2 phat^2) + B phat^2`` (the closed hatted trace is ``-2 eta``)."""
    return a * (-2 * eta * (PB2 + PH2) + 2 * PH2) + b * PH2


def _barred(a, b):
    """``gbar_{mu nu} p_rho`` contracted with the same tensor: ``A (4 p^2 + 2 pbar^2) + B pbar^2`` (barred trace 4)."""
    return a * (4 * (PB2 + PH2) + 2 * PB2) + b * PB2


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
    return ToyReference(namespace, buffer.getvalue(), tuple(arguments))
