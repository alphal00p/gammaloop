"""The recorded order-2 data of the two-loop toy and the test-time checks of them.

``records_order2.json`` holds, for the class ``(E, gh_X)`` in both leg orders, bookkeeping B, forest form, the keys
``c[r, k]`` (``k >= 1``) of the two graphs (a) (two loops, the subgraph's child in place) and (c') (the cograph with
the remainder ``hatDelta1``), in the package's units, as coefficients of the vertex functions of ``gbar(mu, nu) gh_X
d_mu d_nu E`` and ``ghat(mu, nu) gh_X d_mu d_nu E``; its ``provenance`` key names the generator, the reviewed
reference (``toy_bstar_ref``), the oracle and their SHA-256. :func:`backend` serves them
(:class:`~hepkit_renorm.recorded_backend.RecordedLaurentBackend`); :func:`loop_backend_factory` is a factory for the
driver: the package's one-loop back-end at order 1, the records at order 2 (the driver must register it under a name
of its own; never under ``"gammaloop"``, which names another back-end).

Normalisation (computed at test time by :func:`normalisation`, never typed in)
------------------------------------------------------------------------------
The oracle (``tests/oracles/toy_nested.py``, :mod:`toy_two_loop.oracle`) works with bare integrals: Euclidean, measure
``d^dk / pi^(d/2)`` per loop, no couplings. The package's data of a graph are those integrals times its Feynman
rules, symmetry factor, Wick sign and the units ``(i/(16 pi^2))^L``. For the toy the factor is computed by the
package's one-loop back-end on two one-loop graphs, each against the oracle:

- ``N_gamma``: the subgraph class ``(F, gh_X)`` (``c[0, 1] = N_gamma e0 khat^2``, ``c[1, 1] = N_gamma (-2 c3) k^2``);
- ``N_cog``: the cograph of class ``(E, gh_X)`` with a unit hatted vertex ``ghat gh_X dd F`` entered at order 0
  (every key at ``gbar`` and ``ghat`` against the oracle's unprojected cograph with ``khat^2``,
  :func:`unit_cograph_keys_now`; this also maps the oracle's ``pbar^2``, ``phat^2`` to ``"gbar"``, ``"ghat"``).

Then (c'), whose ``hatDelta1`` is ``N_gamma`` times the oracle's ``Evan N1``, is ``N_gamma N_cog`` times the oracle
(the package's one-loop back-end computes it at test time, :func:`one_loop_c_prime`), and (a) is ``-i N_gamma
N_cog`` times the oracle: in the package's units the child counterterm of (a) is a one-loop graph with the order-1
vertex ``-c_gamma``, which enters order 2 with ``(-i)`` (:meth:`~hepkit_renorm.laurent.Laurent.in_order`), and
locality of ``Rbar(a)`` gives the bare graph the same factor. At order 2 both graphs therefore carry ``-i N_gamma
N_cog`` times the oracle, and so do the class sums: ``eta/eps^2`` and ``eta/eps`` at ``pbar^2`` are ``-i N_gamma
N_cog`` times ``1/72`` and ``-5/432``.

Units of each recorded graph (the one place for the records; the map between the package, the oracle and the engine
for the whole toy is ``tests/toy_two_loop/__init__.py``, section "Conventions", which these lines agree with)
------------------------------------------------------------------------------------------------------------------
Every record holds the data of its graph in the units of the graph's OWN loop number ``L``: ``K_f T Rbar_eta G =
(i/(16 pi^2))^L sum c[r, k] eta^r / eps^k``, an inserted order-``l`` vertex with its coupling in units (the loop
factor ``(1/(16 pi^2))^l`` stripped, as the store's vertices reach the graphs). At order 2 the class sum applies
``(-i)^(2 - L)`` itself (:meth:`~hepkit_renorm.laurent.Laurent.in_order`). With ``kappa = N_gamma N_cog = 2 gF gD gA
gB`` (420 at :data:`toy_two_loop.model.VALUES`) and ``O`` the oracle's keys:

- **(a)**: ``L = 2``, no inserted vertex. Record ``c(a) = -i kappa O(a)``: the loop factor ``(16 pi^2)^-2`` and
  ``i^2`` of the units, one more ``-i`` in the value. At order 2 unchanged.
- **(c')**: ``L = 1``, one inserted order-1 vertex ``hatDelta1`` (coupling in units: ``2 gF gD`` times the oracle's
  ``Evan N1 = khat^2/6``, the vertex value ``-14/3 sphat(1, 1)``). Record ``c(c') = kappa O(c')``, real: the loop
  factor ``(16 pi^2)^-1`` and ``i`` of the units; the vertex's own ``(16 pi^2)^-1`` is stripped. At order 2 it is
  ``-i kappa O(c')`` (the class sum's ``in_order``).

Per structure ``s`` the coefficient multiplies the vertex function ``V_s``: on the package's samples ``V(m gh_X dd E)
= -m(p, p) = +s_E`` (Euclidean square) but ``= -s_M`` as a function of the Minkowski square: one more sign against a
key read as a polynomial in the Minkowski squares.

The engine's keys, per graph with its own ``L`` (engine line, ``uv_bmhv_toy.rs`` and its DOT integrands without
couplings; ``c = -i/(16 pi^2)``; read, not run here):

- (a), ``L = 2`` (``graph_a.dot``): ``key(a) = -(c^2) O(a)``, so ``c(a) = -i (16 pi^2)^2 kappa key(a)``; in T19's form
  ``key = -i^(1 - L) c^L R`` with ``R = i O``, ``c(a) = -kappa R(a)``.
- (c'), ``L = 1`` with one inserted order-1 vertex (``graph_c_prime.dot``, vertex ``GC_HATDELTA1/6 khat^2``, coupling
  symbolic): ``key(c') = -c GC_HATDELTA1 O(c')``, so ``c(c') = -kappa key(c') / (c GC_HATDELTA1)``. The forest's own
  toy test sets ``GC_HATDELTA1 = c``, which puts (c') at order 2 like (a). Through the written model (the command
  line, ``gl_cli``) the value of the inserted coupling, and whether the ``1/6`` sits in the coupling or in the
  structure, is the rule "Inserted couplings" of ``S/gl_cli/CONTRACT.md`` section 3.1, which is still being settled:
  **a factor 6 on (c') through that route is a convention of the written model, not an error of these records.** A
  per-graph comparison (``gl_adapter``) therefore compares package units with package units on the same samples
  (:func:`served`), never raw keys with a factor taken from another loop number (DESIGN_R3 T19).
"""

from __future__ import annotations

import dataclasses
import functools
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
import sympy as sp

from hepkit_renorm import tensors as tn
from hepkit_renorm.class_results import ClassComputer
from hepkit_renorm.diagrams import graph_propagators
from hepkit_renorm.exact import default_field
from hepkit_renorm.fingerprint import Fingerprinter
from hepkit_renorm.functional import Density, LocalFunctional, Occurrence
from hepkit_renorm.linalg import solve, split_gaussian
from hepkit_renorm.loops import OneLoopBackend
from hepkit_renorm.recorded_backend import RecordedLaurentBackend
from hepkit_renorm.store import Role, StoreEntry
from toy_two_loop import model as toy
from toy_two_loop.oracle import toy_reference

RECORDS = Path(__file__).resolve().parent / "records_order2.json"
STRUCTURES = {"gbar": ("gbar", "qbar2"), "ghat": ("ghat", "qhat2")}
"""Record structure name -> (metric head, monomial of the oracle's split form)."""
ORIENTATIONS = (toy.TOY_CLASS, tuple(reversed(toy.TOY_CLASS)))
"""The class of the toy in the leg order of the fixture and in the driver's (``leg_classes``) order."""

Values = dict[tuple[int, int], dict[str, tuple[Fraction, Fraction]]]
"""``{(r, k): {structure: (re, im)}}``: keys as complex rationals per structure."""


@functools.lru_cache(maxsize=None)
def records() -> dict:
    """The record document (read once)."""
    return json.loads(RECORDS.read_text())


@functools.lru_cache(maxsize=None)
def backend() -> RecordedLaurentBackend:
    """The back-end serving :data:`RECORDS`."""
    return RecordedLaurentBackend(records())


def loop_backend_factory(model, store, order, options=None):
    """A driver factory: :class:`~hepkit_renorm.loops.OneLoopBackend` at order 1, the records at the recorded
    orders (anything else is refused by the records)."""
    return OneLoopBackend() if order == 1 else backend()


def order2_computer(model, store, bookkeeping: str = "B", be=None) -> ClassComputer:
    """A :class:`~hepkit_renorm.class_results.ClassComputer` at order 2 on the toy's families with the records (or
    ``be``)."""
    return ClassComputer(
        model,
        store,
        2,
        backend=be if be is not None else backend(),
        families=toy.families(model, store, 2, bookkeeping),
        propagators=graph_propagators(model, store),
        bookkeeping=bookkeeping,
    )


def structure(model, metric: str, other: str) -> LocalFunctional:
    """``metric(mu, nu) gh_X d_mu d_nu other``."""
    mu, nu = tn.fresh(tn.LORENTZ), tn.fresh(tn.LORENTZ)
    return LocalFunctional.integrate(
        Density.monomial(model.fields, tn.HEADS[metric](mu, nu), Occurrence(toy.GHOST), Occurrence(other, (), (mu, nu)))
    )


def fit(model, values_of, structs: dict, cls, *, n: int = 6, dimension: int = 6, values=None) -> Values:
    """The data ``values_of(fp, samples) -> {(r, k): array}`` as exact complex rationals on the fingerprints of
    ``structs`` (both embeddings of ``i``; a unique solution is required)."""
    F = default_field()
    per_sign = {}
    for s in (1, -1):
        fp = Fingerprinter(model, F, dimension, seed=17, values=toy.VALUES if values is None else values, i_sign=s)
        smp = fp.samples(list(cls), n, salt=9)
        A = np.stack([fp.functional(f, smp) for f in structs.values()], axis=1)
        per_sign[s] = {rk: solve(A, v, F, require_unique=True) for rk, v in values_of(fp, smp).items()}
    out: Values = {}
    for rk in per_sign[1]:
        re, im = split_gaussian(per_sign[1][rk], per_sign[-1][rk], F)
        per = {
            name: (F.reconstruct(int(re[j])), F.reconstruct(int(im[j])))
            for j, name in enumerate(structs)
            if re[j] or im[j]
        }
        if per:
            out[rk] = per
    return out


def outer_structures(model) -> dict:
    return {name: structure(model, metric, "E") for name, (metric, _) in STRUCTURES.items()}


def served(model, cls, graph=None, computer=None) -> Values:
    """The served data of one graph (``graph``, evaluated by :func:`backend` at order 2) or of a class sum
    (``computer.laurent``), fitted on the two structures."""
    be = backend()

    def values(fp, smp):
        if computer is not None:
            return dict(computer.laurent(cls, fp, smp).coefficients)
        from hepkit_renorm.backend import LoopRequest

        pg = be.prepare(graph, model, LoopRequest(order=2, bookkeeping="B"))
        return dict(be.evaluate(pg, fp, smp).coefficients)

    return fit(model, values, outer_structures(model), cls)


def recorded_values(doc: dict) -> Values:
    """The ``keys`` of one graph's record as :data:`Values`."""
    return {
        tuple(int(x) for x in rk.split(",")): {s: (Fraction(v["re"]), Fraction(v["im"])) for s, v in per.items()}
        for rk, per in doc["keys"].items()
    }


def oracle_keys(doc: dict) -> dict[tuple[str, int, int], Fraction]:
    """The oracle keys (split form) of one graph's record (its ``reference``)."""
    out = {}
    for name, value in doc["reference"]["oracle_keys"].items():
        mono, rk = name.split()
        r, k = (int(x) for x in rk.split(","))
        out[(mono, r, k)] = Fraction(value)
    return out


def times(oracle: dict[tuple[str, int, int], Fraction], re: Fraction, im: Fraction) -> Values:
    """``(re + i im) x oracle`` as :data:`Values` (``qbar2 -> "gbar"``, ``qhat2 -> "ghat"``)."""
    out: Values = {}
    for (mono, r, k), v in oracle.items():
        name = next(s for s, (_, m) in STRUCTURES.items() if m == mono)
        if v:
            out.setdefault((r, k), {})[name] = (re * v, im * v)
    return out


def add(a: Values, b: Values) -> Values:
    out: Values = {rk: dict(per) for rk, per in a.items()}
    for rk, per in b.items():
        for s, (re, im) in per.items():
            r0, i0 = out.setdefault(rk, {}).get(s, (Fraction(0), Fraction(0)))
            out[rk][s] = (r0 + re, i0 + im)
    return {rk: {s: v for s, v in per.items() if v != (0, 0)} for rk, per in out.items() if any(per.values())}


def physical(values: Values) -> dict[tuple[int, int], tuple[Fraction, Fraction]]:
    """The barred (``P_phys``) part: ``{(r, k): (re, im)}`` at ``"gbar"``."""
    return {rk: per["gbar"] for rk, per in values.items() if "gbar" in per}


# ---------------------------------------------------------------------------------------------- oracle
def _pole_keys(series, eta) -> dict[tuple[int, int], Fraction]:
    out = {}
    for power, coeff in series.c.items():
        if power >= 0:
            continue
        for (r,), v in sp.Poly(sp.expand(coeff), eta).terms():
            if v != 0:
                out[(r, -power)] = Fraction(str(sp.Rational(v)))
    return out


@functools.lru_cache(maxsize=None)
def oracle_physical() -> dict[str, dict[tuple[int, int], Fraction]]:
    """The oracle's physical pole keys (coefficients of ``pbar^2``) of graph (a) with its child, of (c'), of the
    class sum ``S_B`` and of the cograph with a unit ``khat^2`` vertex, computed now by ``toy_nested.py``."""
    ns = toy_reference().namespace
    eta, eps = ns["eta"], ns["EPS"]
    e0, c3, cog = ns["e0"], ns["c3"], ns["cog"]
    return {
        "(a)": _pole_keys(ns["graph"](eta) + cog(-e0 * eps.inv(), 2 * c3 * eta * eps.inv(), 0, eta), eta),
        "(c')": _pole_keys(cog(-2 * c3, 0, 0, eta), eta),
        "S_B": _pole_keys(ns["S_B"](eta), eta),
        "unit": _pole_keys(cog(1, 0, 0, eta), eta),
    }


_ORACLE_MONOMIAL = {"pb2": "qbar2", "ph2": "qhat2"}


def oracle_keys_now(piece: str) -> dict[tuple[str, int, int], Fraction]:
    """The unprojected pole keys of one piece of the oracle (:meth:`~toy_two_loop.oracle.ToyReference.graph_keys`:
    ``"(a)"``, ``"(c')"``, ``"S_B"``, ...), computed now, in the split form of the records (``pb2 -> qbar2``,
    ``ph2 -> qhat2``)."""
    ref = toy_reference()
    return {
        (_ORACLE_MONOMIAL[s], r, k): Fraction(str(sp.Rational(v)))
        for (r, k), per in ref.graph_keys(piece).items()
        for s, v in per.items()
    }


def unit_cograph_keys_now() -> dict[tuple[str, int, int], Fraction]:
    """The unprojected pole keys of the oracle's cograph with a unit ``khat^2`` vertex, computed now."""
    ref = toy_reference()
    return {
        (_ORACLE_MONOMIAL[s], r, k): Fraction(str(sp.Rational(v)))
        for (r, k), per in ref.keys(ref.cograph(1, 0, 0)).items()
        for s, v in per.items()
    }


# ---------------------------------------------------------------------------------------------- normalisation
@dataclasses.dataclass(frozen=True)
class Normalisation:
    """``N_gamma``, ``N_cog`` (module docstring) and their product."""

    n_gamma: Fraction
    n_cog: Fraction

    @property
    def kappa(self) -> Fraction:
        return self.n_gamma * self.n_cog


def _ratio(package: Values, oracle: dict[tuple[str, int, int], Fraction]) -> set[Fraction]:
    out = set()
    for (mono, r, k), v in oracle.items():
        name = next(s for s, (_, m) in STRUCTURES.items() if m == mono)
        re, im = package.get((r, k), {}).get(name, (Fraction(0), Fraction(0)))
        if im:
            out.add(None)
        out.add(re / v)
    for rk, per in package.items():
        for name in per:
            if (STRUCTURES[name][1], *rk) not in oracle:
                out.add(None)
    return out


def normalisation(order1, cls) -> Normalisation:
    """``N_gamma`` and ``N_cog`` computed now by the package's one-loop back-end (module docstring); raises
    ``AssertionError`` unless every compared key gives the same ratio."""
    model = order1.model
    ref = toy_reference()
    e0, n1 = Fraction(str(ref.e0)), Fraction(str(ref.n1))
    sub = {name: structure(model, metric, "F") for name, (metric, _) in STRUCTURES.items()}
    cc = toy.computer(model, toy.tree_store(model, order1.brst), 1)
    data = fit(
        model, lambda fp, smp: dict(cc.laurent(toy.SUBGRAPH_CLASS, fp, smp).coefficients), sub, toy.SUBGRAPH_CLASS
    )
    n_gamma = _ratio(data, {("qhat2", 0, 1): e0, ("qbar2", 1, 1): n1, ("qhat2", 1, 1): n1})
    assert len(n_gamma) == 1 and None not in n_gamma, n_gamma
    store = toy.tree_store(model, order1.brst)
    store.add(StoreEntry("UnitHatted", 0, Role.BREAKING, {0: sub["ghat"]}, "unit hatted vertex ghat gh_X dd F"))
    unit = toy.computer(model, store, 1)
    data = fit(model, lambda fp, smp: dict(unit.laurent(cls, fp, smp).coefficients), outer_structures(model), cls)
    n_cog = _ratio(data, unit_cograph_keys_now())
    assert len(n_cog) == 1 and None not in n_cog, n_cog
    return Normalisation(n_gamma.pop(), n_cog.pop())


def one_loop_c_prime(order1, store, cls) -> Values:
    """Graph (c') of the class ``cls`` computed now by the package's one-loop back-end: the graph itself (its
    literal hatted counterterm vertex ``hatDelta1`` is served) and the same graph with ``hatDelta1`` entered at order
    0 (a one-loop value does not depend on the order label), asserted equal."""
    model = order1.model
    cc = toy.computer(model, store, 2, "B")
    (graph,) = [g for g in cc.records(cls)[1] if g.loops == 1]
    at_zero = dataclasses.replace(
        graph,
        vertices=tuple(dataclasses.replace(v, order=0, laurent=None) if v.order == 1 else v for v in graph.vertices),
    )
    be = OneLoopBackend()
    values = []
    for g in (graph, at_zero):
        pg = be.prepare(g, model)
        values.append(
            fit(model, lambda fp, smp: dict(be.evaluate(pg, fp, smp).coefficients), outer_structures(model), cls)
        )
    assert values[0] == values[1], values
    return values[0]
