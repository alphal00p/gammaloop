"""Rule alpha in the one-loop back-end (:mod:`hepkit_renorm.loops`; DESIGN section 3, package ``tag_alpha_py``).

* The algebra: the Dirac words of scout_tag table 1d (W1-W7) and closed bosonic cycles, evaluated by the back-end's
  representation (a Dirac space of dimension ``D_F`` inside a metric space of dimension ``D_B``, odd ``D_F``
  included) at every integer point ``D_B >= D_F >= 4`` of a grid, against an explicit numpy oracle built here (its
  own Clifford algebra of even ``D_F``, components ``D_F .. D_B - 1`` reached only by the metric), interpolated in
  both dimensions with exact rationals.
* The reading of the canonical (split) vertex rules (:func:`~hepkit_renorm.loops.unsplit`,
  :func:`~hepkit_renorm.loops.literal`): every rule of ``S_0`` and ``Delta_1`` read by the back-end equals its readable
  form (full metrics kept) on samples with components outside the Dirac space; of the order-1 rules of the one-family
  store and of chiral QED exactly the literal ones are served, each equal to its readable form, and a rule is refused
  iff its readable form has a full metric or scalar product (``deltaS1``, ``bd_deltaS1``); powers of one object.
* Lemma 3 of scout_tag: a numerator ``k^2`` reduced as ``k^a k^b g_ab`` and the same ``k^2`` cancelled against a
  denominator carry the same power of ``eta``; the test hook ``identify_dimensions=True`` (``D_B = D_F``, the stage-A
  rule) fails this, as it must.
* The one-family Standard Model: ``c[r >= 1, k] = 0`` on every graph of the gauge, Higgs and quark two-point classes
  (``D = 6``, full spinors); ``c[2, 1] = 0`` on the ghost-number-1 classes where the stage-A rule had it; the values
  that changed are exactly those of ``data/tag_alpha_changes.json`` (old values recomputed with the test hook, which
  reproduces the parent commit). With ``--runslow``: every ghost-number-0 class has ``c[r >= 1, k] = 0`` on every
  graph (``E^(1) = 0``) and every ghost-number-1 class ``c[r >= 2, k] = 0`` (``Lambda_1`` without ``r > k``).
* With the extraction binding (``requires_licence``, the wheel of this branch): Python = Rust on every pole
  coefficient ``c[r, k]``, unprojected, on ``D = 6`` and ``D = 4`` samples, for every graph of seventeen classes (the
  first component tuple; every tuple with ``--runslow``). Without the binding: those classes reach every kind of
  degree group of the interpolation (purely bosonic, Dirac lines only, and a Dirac line with lines of full metrics,
  the mixed ``(dh, x)`` form).

Every comparison is exact (``GF(p)``; the oracle in exact rationals).
"""

from __future__ import annotations

import functools
import gzip
import itertools
import json
import os
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
from conftest import DATA
from symbolica import AtomType, Expression

from hepkit_renorm import model_from_dict, standard_legs
from hepkit_renorm import rules as rl
from hepkit_renorm import tensors as tn
from hepkit_renorm.brst import BRST
from hepkit_renorm.class_results import ClassComputer
from hepkit_renorm.classes import leg_classes
from hepkit_renorm.diagrams import store_families
from hepkit_renorm.driver import RunOptions, renormalise
from hepkit_renorm.fingerprint import Fingerprinter
from hepkit_renorm.functional import LocalFunctional
from hepkit_renorm.graphs import ExternalEnd, GraphPropagator, GraphRecord, GraphVertex, PropagatorEnd
from hepkit_renorm.loops import OneLoopBackend, _Dense, _factors, _terms, _with_dimensions, literal, unsplit
from hepkit_renorm.orders import loop_factor
from hepkit_renorm.store import OrderStore, tree_store

PROCESSES = int(os.environ.get("HEPKIT_RENORM_PROCESSES", "1"))
CHANGES = json.loads((DATA / "tag_alpha_changes.json").read_text())
SHIPPED = Path(__file__).parents[1] / "models/generated/sm_one_family_bmhv.json"


# ---------------------------------------------------------------------------------------------- the words
# A word: Dirac factors closed into a trace (("f" | "b" | "h", label): full / barred / hatted gamma; "g5", "PL",
# "PR"), metric factors (("g" | "gbar" | "ghat", a, b)) and fixed components of the free (barred) labels. A label
# that occurs twice is contracted.
WORDS = {
    "W1 Yukawa loop tr(PR g^a PL g_a)": ([("PR"), ("f", "a"), ("PL"), ("f", "a")], [], {}),
    "W2 tr(g^a gb^m g_a gb_m)": ([("f", "a"), ("b", "m"), ("f", "a"), ("b", "m")], [], {}),
    "W3 tr(g^a g^c g_a g_c)": ([("f", "a"), ("f", "c"), ("f", "a"), ("f", "c")], [], {}),
    "W4 tr(g^a gb^m gb^n g_a gb^r gb^s g5)": (
        [("f", "a"), ("b", "m"), ("b", "n"), ("f", "a"), ("b", "r"), ("b", "s"), "g5"],
        [],
        {"m": 0, "n": 1, "r": 2, "s": 3},
    ),
    "W5 tr(g^a PL g_a gb^m gb^n)": ([("f", "a"), "PL", ("f", "a"), ("b", "m"), ("b", "n")], [], {"m": 1, "n": 1}),
    "W6f tr(g^a g_a PL gb^m PR gb_m)": ([("f", "a"), ("f", "a"), "PL", ("b", "m"), "PR", ("b", "m")], [], {}),
    "W6b tr(gb^a g_a PL gb^m PR gb_m)": ([("b", "a"), ("f", "a"), "PL", ("b", "m"), "PR", ("b", "m")], [], {}),
    "W7 tr(g^a g^c g_a gb_c PL)": ([("f", "a"), ("f", "c"), ("f", "a"), ("b", "c"), "PL"], [], {}),
    "B1 g^ab g_ab": ([], [("g", "a", "b"), ("g", "a", "b")], {}),
    "B2 g^ab g_bc g^ca": ([], [("g", "a", "b"), ("g", "b", "c"), ("g", "c", "a")], {}),
    "B3 ghat^ab g_ab": ([], [("ghat", "a", "b"), ("g", "a", "b")], {}),
    "B4 g^ab tr(g_a g_b)": ([("f", "a"), ("f", "b")], [("g", "a", "b")], {}),
    "B5 g^ab tr(gh_a PL gh_b)": ([("h", "a"), "PL", ("h", "b")], [("g", "a", "b")], {}),
}


def _labels(word) -> list[str]:
    dirac, metrics, _ = word
    out = [f[1] for f in dirac if isinstance(f, tuple)]
    for _, a, b in metrics:
        out += [a, b]
    return out


def _contracted(word) -> list[str]:
    labs = _labels(word)
    return sorted({x for x in labs if labs.count(x) == 2})


class _Gauss:
    """An exact complex matrix ``re + i im`` with integer parts (``int64``; the entries of these words stay small)."""

    def __init__(self, re, im=None) -> None:
        self.re = np.asarray(re, dtype=np.int64)
        self.im = np.zeros_like(self.re) if im is None else np.asarray(im, dtype=np.int64)

    def __matmul__(self, other: _Gauss) -> _Gauss:
        return _Gauss(self.re @ other.re - self.im @ other.im, self.re @ other.im + self.im @ other.re)

    def __add__(self, other: _Gauss) -> _Gauss:
        return _Gauss(self.re + other.re, self.im + other.im)

    def __sub__(self, other: _Gauss) -> _Gauss:
        return _Gauss(self.re - other.re, self.im - other.im)

    def times_i(self) -> _Gauss:
        return _Gauss(-self.im, self.re)

    def kron(self, other: _Gauss) -> _Gauss:
        k = np.kron
        return _Gauss(k(self.re, other.re) - k(self.im, other.im), k(self.re, other.im) + k(self.im, other.re))

    def trace(self) -> tuple[int, int]:
        return int(np.trace(self.re)), int(np.trace(self.im))


def _euclidean(n: int) -> list[_Gauss]:
    """``2n`` anticommuting hermitian matrices squaring to one (Jordan-Wigner, built here independently)."""
    sx, sy, sz = _Gauss([[0, 1], [1, 0]]), _Gauss([[0, 0], [0, 0]], [[0, -1], [1, 0]]), _Gauss([[1, 0], [0, -1]])
    one = _Gauss(np.eye(2, dtype=np.int64))
    out = []
    for m in range(n):
        for s in (sx, sy):
            mat = _Gauss([[1]])
            for x in [sz] * m + [s] + [one] * (n - m - 1):
                mat = mat.kron(x)
            out.append(mat)
    return out


@functools.cache
def _oracle_value(name: str, metric_dim: int, dirac_dim: int) -> tuple[Fraction, Fraction]:
    """The word (real and imaginary part, exact) in the explicit two-dimension algebra: gammas of the even dimension
    ``dirac_dim`` (``gamma^0 = E_1``, ``gamma^j = i E_(j+1)``) with zero components up to ``metric_dim``, metric
    ``diag(+1, -1, ...)``, every label that occurs twice summed with the metric, ``tr 1 = 4``. Integer arithmetic
    throughout: the projectors enter as ``2 PL = 1 - gamma5``, ``2 PR = 1 + gamma5``, their factors ``1/2`` and the
    normalisation ``4 / size`` of the trace as one exact rational."""
    dirac, metrics, fixed = WORDS[name]
    eu = _euclidean(dirac_dim // 2)
    gam = [eu[0]] + [e.times_i() for e in eu[1:]]
    size = gam[0].re.shape[0]
    zero, ident = _Gauss(np.zeros((size, size), dtype=np.int64)), _Gauss(np.eye(size, dtype=np.int64))
    g5 = (gam[0] @ gam[1] @ gam[2] @ gam[3]).times_i()
    named = {"g5": g5, "PL": ident - g5, "PR": ident + g5}
    halves = sum(1 for f in dirac if f in ("PL", "PR"))
    eta = [1] + [-1] * (metric_dim - 1)

    def gamma(kind, c):
        inside = {"f": c < dirac_dim, "b": c < 4, "h": 4 <= c < dirac_dim}[kind]
        return gam[c] if inside else zero

    def metric(kind, a, b):
        inside = {"g": True, "gbar": a < 4, "ghat": 4 <= a < dirac_dim}[kind]
        return eta[a] if a == b and inside else 0

    summed = _contracted(WORDS[name])
    re, im = 0, 0
    for comps in itertools.product(range(metric_dim), repeat=len(summed)):
        c = dict(zip(summed, comps)) | fixed
        weight = 1
        for x in summed:
            weight *= eta[c[x]]
        for kind, a, b in metrics:
            weight *= metric(kind, c[a], c[b])
        if weight == 0:
            continue
        if dirac:
            mat = ident
            for f in dirac:
                mat = mat @ (named[f] if isinstance(f, str) else gamma(f[0], c[f[1]]))
            t_re, t_im = mat.trace()
            re, im = re + weight * t_re, im + weight * t_im
        else:
            re += weight
    scale = Fraction(4, size * 2**halves) if dirac else Fraction(1)
    return re * scale, im * scale


def _solve(rows: list[list[Fraction]], rhs: list[Fraction]) -> list[Fraction]:
    """Exact Gauss-Jordan elimination (a square, regular system)."""
    a = [row[:] + [b] for row, b in zip(rows, rhs)]
    n = len(a)
    for c in range(n):
        piv = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[piv] = a[piv], a[c]
        a[c] = [x / a[c][c] for x in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0:
                a[r] = [x - a[r][c] * y for x, y in zip(a[r], a[c])]
    return [row[-1] for row in a]


@functools.cache
def _oracle_polynomial(name: str):
    """``{(i, j): (re, im)}``: the word as a polynomial in ``D_F^i (D_B - D_F)^j`` of total degree ``<= N`` (``N``
    the number of contracted labels), interpolated on the even ``D_F = 4, 6, .., 4 + 2N`` and ``D_B - D_F = 0 ..``."""
    n = len(_contracted(WORDS[name]))
    monomials = [(i, j) for i in range(n + 1) for j in range(n + 1 - i)]
    points = [(4 + 2 * i, j) for i, j in monomials]
    rows = [[Fraction(u) ** i * Fraction(x) ** j for i, j in monomials] for u, x in points]
    values = [_oracle_value(name, u + x, u) for u, x in points]
    re = _solve(rows, [v[0] for v in values])
    im = _solve(rows, [v[1] for v in values])
    return dict(zip(monomials, zip(re, im)))


def _package_expression(name: str):
    dirac, metrics, _ = WORDS[name]
    lab = {x: tn.lor(100 + k) for k, x in enumerate(sorted(set(_labels(WORDS[name]))))}
    expr = Expression.num(1)
    n = len(dirac)
    for k, f in enumerate(dirac):
        s, t = tn.spin(200 + k), tn.spin(200 + (k + 1) % n)
        if isinstance(f, str):
            expr = expr * {"g5": tn.gamma5, "PL": tn.PL, "PR": tn.PR}[f](s, t)
        else:
            expr = expr * {"f": tn.gamma, "b": tn.gammabar, "h": tn.gammahat}[f[0]](lab[f[1]], s, t)
    for kind, a, b in metrics:
        expr = expr * {"g": tn.g, "gbar": tn.gbar, "ghat": tn.ghat}[kind](lab[a], lab[b])
    return expr, lab


@pytest.mark.parametrize("name", list(WORDS))
def test_words_against_the_two_dimension_oracle(sm, name):
    """Every word at every point ``4 <= D_F <= 6 + N``, ``D_F <= D_B <= D_F + 2`` (odd ``D_F`` through the odd
    representation of the back-end) equals the oracle polynomial there."""
    fp = Fingerprinter(sm, dimension=4, seed=1)
    smp = fp.samples(["B", "B"], 1)
    expr, lab = _package_expression(name)
    _, _, fixed = WORDS[name]
    free = sorted(fixed)
    poly = _oracle_polynomial(name)
    n = len(_contracted(WORDS[name]))
    p = fp.field.p
    for dirac in range(4, 7 + n):
        for metric in range(dirac, dirac + 3):
            big = _with_dimensions(fp, metric, dirac)
            val, batched = _Dense(big, smp).tensor(expr, [lab[x] for x in free])
            assert not batched
            got = int(val[tuple(fixed[x] for x in free)]) % p
            re = sum(c[0] * dirac**i * (metric - dirac) ** j for (i, j), c in poly.items())
            im = sum(c[1] * dirac**i * (metric - dirac) ** j for (i, j), c in poly.items())
            assert got == big.rep.complex(re, im), (name, metric, dirac)


def test_bosonic_cycles_are_untagged_and_dirac_cycles_are_split():
    """The oracle itself states rule alpha: a closed cycle of full metrics depends on ``D_B`` only, a cycle through
    a Dirac matrix or a hatted metric on ``D_F`` only."""
    for name in ("B1 g^ab g_ab", "B2 g^ab g_bc g^ca"):  # D_B = D_F + (D_B - D_F)
        poly = _oracle_polynomial(name)
        assert all(c == ((1, 0) if (i, j) in ((1, 0), (0, 1)) else (0, 0)) for (i, j), c in poly.items()), name
    for name in ("B3 ghat^ab g_ab", "B4 g^ab tr(g_a g_b)", "W3 tr(g^a g^c g_a g_c)", "W7 tr(g^a g^c g_a gb_c PL)"):
        assert all(c == (0, 0) for (i, j), c in _oracle_polynomial(name).items() if j > 0), name


# ---------------------------------------------------------------------------------------------- unsplit
def test_unsplit_restores_full_metrics():
    """The canonical split ``g = gbar + ghat`` (``sp = spbar + sphat``) is undone pair by pair, also with several
    metrics in one term and dummies named differently in the two parts; lone barred or hatted objects stay; a pair
    with different coefficients is refused."""
    a, b, c, e, x, y = (tn.lor(n) for n in (1, 2, 3, 4, 50, 51))

    def same(u, v):
        return tn.canonical_form((u - v).expand()) == Expression.num(0)

    split = (tn.gbar(a, b) + tn.ghat(a, b)) * (tn.gbar(c, e) + tn.ghat(c, e)) * 3
    assert same(unsplit(split.expand()), 3 * tn.g(a, b) * tn.g(c, e))
    momenta = (tn.spbar(1, 2) + tn.sphat(1, 2)) * tn.gbar(a, b) + tn.ghat(a, b) * tn.spbar(1, 1)
    assert same(unsplit(momenta.expand()), tn.sp(1, 2) * tn.gbar(a, b) + tn.ghat(a, b) * tn.spbar(1, 1))
    assert same(unsplit(tn.gbar(a, x) * tn.p(1, x) + tn.ghat(a, y) * tn.p(1, y)), tn.g(a, x) * tn.p(1, x))
    lone = tn.ghat(a, b) * tn.p(1, x) * tn.p(2, x)
    assert same(unsplit(lone), lone)
    with pytest.raises(NotImplementedError, match="different coefficients"):
        unsplit((2 * tn.gbar(a, b) + tn.ghat(a, b)).expand())


def test_unsplit_restores_powers_of_one_object():
    """An object that occurs several times in a term is restored from its whole group: ``(spbar + sphat)^n`` is
    ``sp^n`` (``n = 2, 3``, also times another split object), a full times a barred factor stays mixed, and a group
    that is not the split of one product is refused. :func:`literal` is false exactly where a full object is
    restored or the rule is refused."""
    a, b = tn.lor(1), tn.lor(2)
    bar, hat, full = tn.spbar(1, 2), tn.sphat(1, 2), tn.sp(1, 2)

    def same(u, v):
        return tn.canonical_form((u - v).expand()) == Expression.num(0)

    for n in (2, 3):
        assert same(unsplit((5 * (bar + hat) ** n).expand()), 5 * full**n), n
    other = tn.gbar(a, b) + tn.ghat(a, b)
    assert same(unsplit(((bar + hat) ** 2 * other).expand()), full**2 * tn.g(a, b))
    assert same(unsplit((full * bar).replace(full, bar + hat).expand()), full * bar)
    assert same(unsplit((bar**2 * hat).expand()), bar**2 * hat)
    with pytest.raises(NotImplementedError, match="different coefficients"):
        unsplit((bar**2 + bar * hat + hat**2).expand())
    with pytest.raises(NotImplementedError, match="different coefficients"):
        unsplit((bar**3 + 3 * bar**2 * hat + 3 * bar * hat**2).expand())
    assert literal((bar**2 * hat).expand()) and literal(tn.sphat(1, 1) / 6) and literal(tn.sp(1, 1) / 6)
    assert not literal(((bar + hat) ** 2).expand()) and not literal((bar**2 + bar * hat + hat**2).expand())


# ---------------------------------------------------------------------------------------------- the readable form
def _alpha_fingerprinter(model) -> Fingerprinter:
    """Full metrics with one direction more than the Dirac space (``D_B = 7``, ``D_F = 6``): there a full metric or
    scalar product differs from its split, and the samples of this fingerprinter have components in every
    direction, so the values of a rule tell how it is read."""
    return _with_dimensions(Fingerprinter(model, dimension=6, seed=12), 7, 6)


def _readings(model, store, order: int):
    """``(family, loop order, leg class, canonical rule, readable rule)`` for every rule of every vertex family of
    the graphs of order ``order`` (both bookkeepings, vertex form): the canonical rule is the one the back-end gets
    (:func:`~hepkit_renorm.diagrams.store_families`), the readable one the same coefficient of the store entry with
    :class:`~hepkit_renorm.tensors.Simplifier` ``(expand_projectors=False)``, full metrics and scalar products kept."""
    readable = model.simplifier(expand_projectors=False)
    entries = {e.name: e for e in store.entries(max_loop_order=order - 1)}
    out, seen = [], set()
    for bookkeeping in ("B", "A"):
        for fam in store_families(model, store, order, bookkeeping, form="vertex"):
            if fam.name in seen:
                continue
            seen.add(fam.name)
            entry = entries[fam.name]
            for key, rules in fam.laurent_rules.items():
                functional = entry.coefficient(*key)
                if entry.loop_order:
                    functional = LocalFunctional.integrate(functional.scale(loop_factor(-entry.loop_order)))
                for cls, rule in rules.items():
                    out.append((fam.name, fam.loop_order, cls, rule, rl.vertex_rule(functional, cls, readable)))
    return out


def _has_full(expr: Expression) -> bool:
    """True if ``expr`` has a full metric or scalar product (``g``, ``sp``)."""
    names = {tn.g.get_name(), tn.sp.get_name()}
    return any(fa.get_type() == AtomType.Fn and fa.get_name() in names for t in _terms(expr) for fa in _factors(t))


def _check_readings(model, store, order: int) -> tuple[Counter, Counter]:
    """Served rules per family, and refused ones per (family, the reading that is right), of loop order ``order -
    1`` (``order = 1``: the classical rules, read through :func:`unsplit`; ``order = 2``: the counterterm vertices,
    served iff :func:`literal`). Each served rule, as the back-end reads it, equals its readable form on samples with
    components in every direction. Each refused rule is classified by its readable form: ``"pair"`` (no full object:
    an explicit barred plus hatted pair, right only as written), or, with full metrics or scalar products,
    ``"unsplit"`` (the pairing of :func:`unsplit` restores them right), ``"neither"`` (full objects next to explicit
    ones, which the pairing restores wrongly) or ``"agree"`` (read as written it agrees on these samples)."""
    big = _alpha_fingerprinter(model)
    p = big.field.p
    read = OneLoopBackend()._rule  # the back-end's reading of a vertex function
    served, refused = Counter(), Counter()
    for name, loop_order, cls, rule, readable in _readings(model, store, order):
        if loop_order != order - 1:
            continue
        smp = big.samples(list(cls), 2)
        want = big.evaluate(readable.value, smp) % p
        as_written = np.array_equal(big.evaluate(rule.value, smp) % p, want)
        if loop_order == 0 or literal(rule.value):
            served[name] += 1
            assert np.array_equal(big.evaluate(read(rule.value), smp) % p, want), (name, cls)
            assert loop_order == 0 or as_written, (name, cls)
            continue
        try:
            restored = np.array_equal(big.evaluate(unsplit(rule.value), smp) % p, want)
        except NotImplementedError:
            restored = False
        if not _has_full(readable.value.expand()):
            assert as_written, (name, cls)
            refused[(name, "pair")] += 1
        else:
            refused[(name, "agree" if as_written else "unsplit" if restored else "neither")] += 1
    return served, refused


def test_classical_rules_are_read_as_their_readable_form(sm):
    """Every rule of ``S_0`` and ``Delta_1`` of the one-family Standard Model, read by the back-end
    (:func:`unsplit` of the canonical rule), equals its readable form at ``D_B = 7``, ``D_F = 6`` (and the
    comparison sees the reading: without :func:`unsplit` some rules differ)."""
    store = tree_store(sm, BRST(sm))
    served, refused = _check_readings(sm, store, 1)
    assert set(served) == {"S0", "Delta1"} and not refused
    big = _alpha_fingerprinter(sm)
    p = big.field.p
    differ = []
    for _, _, cls, rule, readable in _readings(sm, store, 1):
        smp = big.samples(list(cls), 2)
        if not np.array_equal(big.evaluate(rule.value, smp) % p, big.evaluate(readable.value, smp) % p):
            differ.append(cls)
    assert differ


@pytest.fixture(scope="module")
def chiral_qed(tmp_path_factory):
    """Chiral QED and its order-1 store, from the driver (about a minute)."""
    from test_loopdata import QED

    model = model_from_dict(QED)
    out = tmp_path_factory.mktemp("qed1")
    res = renormalise(model, RunOptions(output=out, processes=PROCESSES, pole_identity=False, schema="v2"))
    assert res.report.passed
    return model, res.store


def test_counterterm_vertices_of_the_one_family_store(sm):
    """The order-1 vertex rules of the one-family store (``data/sm_one_family_store.json.gz``) at order 2: the served
    ones are the literal ones, each equal to its readable form; every ``DeltaS1`` and ``bd_DeltaS1`` rule is served
    (barred representatives); refused are rules of ``deltaS1`` and ``bd_deltaS1``, whose readable forms have the full
    metrics of the continued invariants: for some :func:`unsplit` would have been right, for others (full and
    explicit objects in one product) neither reading."""
    store = OrderStore.from_json(sm, gzip.decompress((DATA / "sm_one_family_store.json.gz").read_bytes()).decode())
    served, refused = _check_readings(sm, store, 2)
    assert {"DeltaS1", "bd_DeltaS1", "deltaS1", "bd_deltaS1"} <= set(served)
    assert {name for name, _ in refused} == {"deltaS1", "bd_deltaS1"}
    assert {"unsplit", "neither"} <= {how for _, how in refused} and "pair" not in {how for _, how in refused}


def test_counterterm_vertices_of_chiral_qed(chiral_qed):
    """The same for chiral QED (its ``S_0`` and ``Delta_1`` read as their readable form; every ``DeltaS1`` rule
    served). Its ``deltaS1`` has a rule refused for an explicit barred plus hatted pair, right only as written, while
    for rules of the Standard Model's ``deltaS1`` the pairing of :func:`unsplit` is right: no fixed reading of the
    canonical form serves both, hence the refusal."""
    model, store = chiral_qed
    served, refused = _check_readings(model, store, 1)
    assert set(served) == {"S0", "Delta1"} and not refused
    served, refused = _check_readings(model, store, 2)
    assert "DeltaS1" in served and {name for name, _ in refused} <= {"deltaS1", "bd_deltaS1"}
    assert ("deltaS1", "pair") in refused


# ---------------------------------------------------------------------------------------------- Lemma 3
def _lemma3_graphs(sm):
    """A tadpole of ``H`` with the numerator ``k^2`` (vertex ``k.k``) over ``(k^2 - m^2)^2``, and the same integrand
    with ``k^2 = (k^2 - m^2) + m^2`` cancelled: ``A = B1 + B2`` identically (propagator numerators ``i m^2`` for the
    squared propagator, so that every factor has its mass dimension)."""
    from hepkit_renorm import rules

    brst = BRST(sm)
    props = {
        p.fields: GraphPropagator.from_rule(p, {sm.gauge_fixing.xi: Expression.num(1)})
        for p in rules.propagators(brst.action, sm)
    }
    base = props[("H", "Hdag")]
    ((mass, _),) = base.denominators
    p1 = base
    p2 = GraphPropagator(base.fields, base.labels, base.numerator * mass, ((mass, 2),))
    legs4 = tuple(standard_legs(sm.fields, ["H", "Hdag", "H", "Hdag"]))
    deltas = Expression.num(1)
    for x, y in ((0, 1), (2, 3)):
        for a, b in zip(legs4[x].labels, legs4[y].labels):
            deltas = deltas * tn.delta(a, b)
    k2 = tn.sp(legs4[2].momentum, legs4[2].momentum)
    ends = (ExternalEnd(0), ExternalEnd(1), PropagatorEnd(0, 0), PropagatorEnd(0, 1))
    legs = tuple(standard_legs(sm.fields, ["H", "Hdag"]))

    def graph(value, prop):
        return GraphRecord(legs, (GraphVertex(legs4, value * deltas, ends, dimension=6),), (prop,))

    return graph(k2, p2), graph(mass, p1), graph(mass, p2)


@pytest.mark.parametrize("D", [4, 6])
def test_lemma3_reduced_and_cancelled_numerators_agree(sm, D):
    a, b1, b2 = _lemma3_graphs(sm)
    fp = Fingerprinter(sm, dimension=D, seed=4)
    smp = fp.samples(["H", "Hdag"], 3)
    p = fp.field.p

    def values(be):
        la, l1, l2 = (be.evaluate(be.prepare(g, sm), fp, smp) for g in (a, b1, b2))
        return la, l1 + l2

    la, lb = values(OneLoopBackend())
    keys = set(la.coefficients) | set(lb.coefficients)
    assert keys == {(0, 1)} and np.any(la.coefficient(0, 1))
    assert all(np.array_equal(la.coefficient(*rk) % p, lb.coefficient(*rk) % p) for rk in keys)
    # negative control: the stage-A rule tags the reduced k^2 (D_B = D_F) but not the cancelled one
    la, lb = values(OneLoopBackend(identify_dimensions=True))
    assert np.any(la.coefficient(1, 1)) and not np.any(lb.coefficient(1, 1))
    assert np.array_equal(la.coefficient(0, 1) % p, lb.coefficient(0, 1) % p)


@pytest.mark.parametrize("D", [4, 6])
def test_hatted_and_barred_insertions_at_order_two(sm, D):
    """Literal counterterm vertices are served at order 2 and read as written (DESIGN S14, the toy's (c') insertion
    ``hatDelta = khat^2/6`` and ``bd_DeltaS1 = -kbar^2/6``): on the tadpole of ``_lemma3_graphs`` with its vertex
    raised to order 1, a full ``k^2/6`` is untagged, ``kbar^2/6`` is untagged with the same value, and ``khat^2/6``
    is a pure tag, so ``kbar^2 + khat^2`` is not ``k^2`` at fixed ``eta``; the canonical split of the full ``k^2/6``
    (``(kbar^2 + khat^2)/6``) is refused."""
    import dataclasses

    from hepkit_renorm.backend import LoopRequest

    a, _, _ = _lemma3_graphs(sm)
    (vert,) = a.vertices
    k = vert.legs[2].momentum
    full = tn.sp(k, k)

    def insertion(x):
        return dataclasses.replace(a, vertices=(dataclasses.replace(vert, value=vert.value.replace(full, x), order=1),))

    be, request = OneLoopBackend(), LoopRequest(order=2)
    fp = Fingerprinter(sm, dimension=D, seed=4)
    smp = fp.samples(["H", "Hdag"], 2)
    p = fp.field.p
    vals = {}
    for name, x in (("full", full / 6), ("bar", tn.spbar(k, k) / 6), ("hat", tn.sphat(k, k) / 6)):
        g = insertion(x)
        assert be.supports(g, request), name
        vals[name] = be.evaluate(be.prepare(g, sm, request), fp, smp)
    assert set(vals["full"].coefficients) == set(vals["bar"].coefficients) == {(0, 1)}
    assert np.any(vals["full"].coefficient(0, 1) % p)
    assert np.array_equal(vals["full"].coefficient(0, 1) % p, vals["bar"].coefficient(0, 1) % p)
    assert set(vals["hat"].coefficients) == {(1, 1)} and np.any(vals["hat"].coefficient(1, 1) % p)
    split = insertion((tn.spbar(k, k) + tn.sphat(k, k)) / 6)
    assert not be.supports(split, request) and OneLoopBackend(identify_dimensions=True).supports(split, request)
    with pytest.raises(NotImplementedError, match="not literal"):
        be.prepare(split, sm, request)


# ---------------------------------------------------------------------------------------------- the one-family model
@pytest.fixture(scope="module")
def computers(sm):
    store = tree_store(sm, BRST(sm))
    return {
        hook: ClassComputer(sm, store, backend=OneLoopBackend(identify_dimensions=hook), processes=PROCESSES)
        for hook in (False, True)
    }


_VALUES: dict = {}


def _graph_values(sm, computers, fields, D, hook=False, n=None, salt=None):
    """Per graph ``{(r, k): values}`` of a class on the samples of ``tag_alpha_changes.json`` (full spinors)."""
    spec = CHANGES["samples"]
    n, salt = n or spec["n"], spec["salt"] if salt is None else salt
    key = (tuple(fields), D, hook, n, salt)
    if key not in _VALUES:
        comp = computers[hook]
        fp = Fingerprinter(sm, dimension=D, seed=spec["seed"])
        assert fp.field.p == spec["prime"]
        res = comp.compute(tuple(fields), fp, comp.samples(fp, tuple(fields), n, salt=salt))
        _VALUES[key] = [
            {rk: [int(x) for x in np.asarray(v) % fp.field.p] for rk, v in g.laurent.coefficients.items()}
            for g in res.graphs
        ]
    return _VALUES[key]


def _support(values) -> set[tuple[int, int]]:
    return {rk for g in values for rk, v in g.items() if any(v)}


GHOST0 = [("G", "G"), ("W", "W"), ("H", "Hdag"), ("B", "B"), ("Q", "Qbar")]
GHOST1 = [("gh_W", "L", "Ebar", "Hdag"), ("gh_W", "Q", "Ubar", "H"), ("G", "gh_G", "Q", "Qbar")]


@pytest.mark.parametrize("fields", GHOST0, ids=["_".join(f) for f in GHOST0])
def test_ghost_number_zero_graphs_have_no_tag(sm, computers, fields):
    """``c[r >= 1, k] = 0`` on every graph (``D = 6``, full spinors); the stage-A rule had ``c[1, 1] != 0`` on the
    gauge bubbles and the vector-Higgs loops (DESIGN section 3, item 1)."""
    assert _support(_graph_values(sm, computers, fields, 6)) <= {(0, 1)}


@pytest.mark.parametrize("fields", GHOST1, ids=["_".join(f) for f in GHOST1])
@pytest.mark.parametrize("D", [4, 6])
def test_no_eta_squared_on_ghost_number_one(sm, computers, fields, D):
    """``c[2, 1] = 0`` (scout_delta F2: non-zero under the stage-A rule; DESIGN section 3, item 2)."""
    support = _support(_graph_values(sm, computers, fields, D))
    assert (1, 1) in support and not {rk for rk in support if rk[0] >= 2}


def test_recorded_changes(sm, computers):
    """The values that rule alpha changed are exactly those of ``tag_alpha_changes.json``: on every graph of its
    classes, rule alpha differs from the test hook (whose values are the parent commit's, recorded as ``old``)
    exactly at the recorded entries, with the recorded old and new values."""
    want = {
        (tuple(c["fields"]), c["D"], c["graph"], (c["r"], c["k"])): (c["old"], c["new"]) for c in CHANGES["changes"]
    }
    got = {}
    for cls in CHANGES["classes"]:
        fields, D = tuple(cls["fields"]), cls["D"]
        new, old = (_graph_values(sm, computers, fields, D, hook) for hook in (False, True))
        assert len(new) == len(old) == cls["graphs"]
        zero = [0] * CHANGES["samples"]["n"]
        for i, (gn, go) in enumerate(zip(new, old)):
            for rk in set(gn) | set(go):
                vn, vo = gn.get(rk, zero), go.get(rk, zero)
                if vn != vo:
                    got[(fields, D, i, rk)] = (vo, vn)
    assert got == want
    assert {c["item"] for c in CHANGES["changes"]} <= {1, 2, 3}


@pytest.mark.slow
def test_all_ghost_number_zero_classes_have_no_tag(sm, computers):
    """``E^(1) = 0`` under rule alpha: every graph of every ghost-number-0 class (85) has ``c[r >= 1, k] = 0`` in
    ``D = 6`` with full spinors (one sample)."""
    classes = leg_classes(sm, 0)
    assert len(classes) == 85
    bad = {}
    for c in classes:
        extra = _support(_graph_values(sm, computers, c.fields, 6, n=1)) - {(0, 1)}
        if extra:
            bad[tuple(c.fields)] = extra
    assert not bad


@pytest.mark.slow
def test_all_ghost_number_one_classes_have_no_r_above_k(sm, computers):
    """``Lambda_1`` has no term with ``r > k`` under rule alpha: every graph of every ghost-number-1 class (168) has
    ``c[r, k] = 0`` for ``r > k`` in ``D = 6`` with full spinors (one sample)."""
    classes = leg_classes(sm, 1)
    assert len(classes) == 168
    bad = {}
    for c in classes:
        support = _support(_graph_values(sm, computers, c.fields, 6, n=1))
        if any(r > k for r, k in support):
            bad[tuple(c.fields)] = support
    assert not bad


# ---------------------------------------------------------------------------------------------- Python = Rust
RUST_CLASSES = [
    (("H", "Hdag"), 0),
    (("W", "L", "Lbar"), 0),
    (("G", "Q", "Qbar"), 0),
    (("B", "gh_B"), 1),
    (("W", "W"), 0),
    (("G", "G", "G"), 0),
    (("gh_G", "Q", "Qbar"), 1),
    (("W", "W", "gh_B"), 1),
    (("gh_B", "L", "Lbar"), 1),
    (("gh_B", "H", "Hdag"), 1),
    (("G", "G", "gh_G"), 1),
    # classes with the mixed (dh, x) interpolation (a Dirac line and lines of full metrics in one group); the first
    # three are those where the stage-A rule had c[2, 1] != 0
    (("gh_W", "L", "Ebar", "Hdag"), 1),
    (("gh_W", "Q", "Ubar", "H"), 1),
    (("G", "gh_G", "Q", "Qbar"), 1),
    (("W", "gh_W", "Q", "Qbar"), 1),
    (("gh_W", "gh_W", "L", "src_L"), 1),
    (("gh_G", "gh_G", "Q", "src_Q"), 1),
]
MIXED = RUST_CLASSES[11:]


def _group_kinds(sm, computers, fields) -> set[str]:
    """The kinds of degree groups ``(B, B_x, pure)`` of the back-end on the graphs of a class (prepare only):
    ``pure`` (no line through a Dirac matrix or a hatted head), ``dirac`` (``B_x = 0``) and ``mixed`` (a Dirac line
    and ``B_x > 0``: the two-variable interpolation)."""
    comp = computers[False]
    kinds = set()
    for g in comp.records(tuple(fields))[1]:
        for _, _, (_, xdeg, pure) in comp.backend.prepare(g, sm).data.combinations:
            kinds.add("pure" if pure else "mixed" if xdeg else "dirac")
    return kinds


def test_rust_classes_reach_every_kind_of_group(sm, computers):
    """The classes of the Python = Rust comparison reach every kind of degree group of the interpolation, and each
    class added for the mixed form has a mixed group (an error confined to the two-variable interpolation shows in
    the comparison)."""
    kinds = {fields: _group_kinds(sm, computers, fields) for fields, _ in RUST_CLASSES}
    assert set().union(*kinds.values()) == {"pure", "dirac", "mixed"}
    assert all("mixed" in kinds[fields] for fields, _ in MIXED)


@pytest.fixture(scope="module")
def one_family(sm):
    pytest.importorskip("symbolica.community.hepkit")
    from symbolica.community import hepkit

    if not hasattr(hepkit.FeynmanDiagram, "extract_counterterm"):
        pytest.skip("the installed HepKIT has no symbolic counterterm extraction (wheel of this branch needed)")
    from hepkit_renorm.diagrams import graph_propagators, store_families
    from hepkit_renorm.output import WrittenModel

    store = tree_store(sm, BRST(sm))
    return WrittenModel.from_json(SHIPPED.read_text(), sm), store_families(sm, store, 1), graph_propagators(sm, store)


def _rust_comparison(sm, one_family, fields, ghost, tuples_per_class):
    import extraction_support as es

    written, families, propagators = one_family
    res = es.class_comparison(
        sm, written, families, propagators, fields, ghost, tuples_per_class=tuples_per_class, processes=PROCESSES
    )
    assert res.graphs > 0 and not res.errors
    assert res.rk_compared and not res.rk_failures and not res.class_rk_failures
    assert not res.n0_failures and not res.n1_failures


@pytest.mark.requires_licence
@pytest.mark.parametrize("fields, ghost", RUST_CLASSES, ids=["_".join(f) for f, _ in RUST_CLASSES])
def test_python_equals_rust_on_every_key(sm, one_family, fields, ghost):
    """The first component tuple of the class (a class whose first tuple has no graph is skipped here and covered by
    the slow test)."""
    import extraction_support as es

    written, families, propagators = one_family
    for t in es.class_tuples(written, fields):
        res = es.class_comparison(sm, written, families, propagators, fields, ghost, tuples=[t], processes=PROCESSES)
        if res.graphs:
            assert not res.errors
            assert res.rk_compared and not res.rk_failures and not res.class_rk_failures
            assert not res.n0_failures and not res.n1_failures
            return
    pytest.fail(f"no component tuple of {fields} has a graph")


@pytest.mark.slow
@pytest.mark.requires_licence
@pytest.mark.parametrize("fields, ghost", RUST_CLASSES, ids=["_".join(f) for f, _ in RUST_CLASSES])
def test_python_equals_rust_on_every_key_and_tuple(sm, one_family, fields, ghost):
    _rust_comparison(sm, one_family, fields, ghost, None)
