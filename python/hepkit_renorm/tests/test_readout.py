"""The readouts of the order-l recipe (hepkit_renorm.laurent.Readout) and the constants a readout may contain.

* Lemma 1 (report sec:m-K): for Laurent data ``F(eta, eps) = sum c[r, k] eta^r eps^-k`` the pole part of
  ``F(eps, eps)`` at ``eps^-j`` is ``pole(j) = sum_{k - r = j} c[r, k]`` and its ``eps^0`` coefficient is
  ``at_eta_eps(0)``; checked on 200 random exact data against sympy (the oracle substitutes ``eta = eps`` and expands).
* The read-offs on synthetic data with two pole orders, with the negative control of a read-off that forgets the
  ``eta^2 / eps^2`` term.
* At one loop ``pole(1)`` and ``finite()`` are the old fixed coefficients ``c[0, 1] = N0`` and ``c[1, 1] = N1`` on every
  graph of the selected Standard-Model classes.
* The transcendental channel: ``logM`` is never admitted, ``zeta3`` from order 3.
* A coefficient is refused where its readout is; a sum with a graph that lacks its finite part holds none, and one with
  a graph that is not exact holds no key ``k <= 0``.
"""

from __future__ import annotations

import os
import random
from fractions import Fraction

import numpy as np
import pytest
import sympy
from test_class_results import SELECTION

from hepkit_renorm.backend import BookkeepingError
from hepkit_renorm.class_results import ClassComputer, ClassResult, GraphResult, physical_samples
from hepkit_renorm.exact import default_field
from hepkit_renorm.fingerprint import Fingerprinter
from hepkit_renorm.laurent import BREAKING, POLE, Constants, Laurent, NonLocalReadout, Readout
from hepkit_renorm.store import tree_store

F = default_field()
P = F.p


def _lau(coeffs: dict[tuple[int, int], Fraction], *, exact: bool = False, trans=None) -> Laurent:
    """One-sample Laurent data with the given rational coefficients (images in GF(p))."""
    data = {rk: np.array([F(c)], dtype=np.int64) for rk, c in coeffs.items()}
    tr = {t: {rk: np.array([F(c)], dtype=np.int64) for rk, c in per.items()} for t, per in (trans or {}).items()}
    return Laurent(2, F, 1, data, tr, exact)


def _value(readout: Readout, lau: Laurent) -> int:
    return int(readout.value(lau)[0])


def test_lemma1_against_sympy():
    """200 random exact data: the poles and the eps^0 coefficient of F(eps, eps) (sympy) are the readouts."""
    rng = random.Random(20261130)
    eta, eps = sympy.symbols("eta eps")
    for _ in range(200):
        coeffs = {}
        for _ in range(rng.randint(1, 9)):
            rk = (rng.randint(0, 4), rng.randint(-2, 4))
            coeffs[rk] = Fraction(rng.randint(-40, 40), rng.randint(1, 12))
        lau = _lau(coeffs, exact=True)
        expr = sum(sympy.Rational(c.numerator, c.denominator) * eta**r * eps ** (-k) for (r, k), c in coeffs.items())
        diag = sympy.expand(expr.subs(eta, eps))
        for j in range(1, 7):
            want = diag.coeff(eps, -j)
            assert _value(Readout.pole(j), lau) == F(Fraction(str(want))), (coeffs, j)
            assert _value(Readout.at_eta_eps(-j), lau) == F(Fraction(str(want)))
        for n in range(0, 5):
            want = diag.coeff(eps, n)  # n = 0: the eps-independent part
            assert _value(Readout.at_eta_eps(n), lau) == F(Fraction(str(want))), (coeffs, n)
        for rk, c in coeffs.items():
            assert _value(Readout.kf(*rk), lau) == F(c)


def test_synthetic_readouts_and_the_negative_control():
    c = {(0, 1): 3, (1, 2): 5, (0, 2): 7, (1, 1): 11, (2, 2): 13, (0, 0): 17, (2, 1): 19}
    lau = _lau({rk: Fraction(v) for rk, v in c.items()}, exact=True)
    assert _value(Readout.pole(1), lau) == F(c[0, 1] + c[1, 2])
    assert _value(Readout.pole(2), lau) == F(c[0, 2])
    assert _value(Readout.finite(), lau) == F(c[1, 1] + c[2, 2])
    assert _value(Readout.at_eta_eps(0), lau) == F(c[0, 0] + c[1, 1] + c[2, 2])
    assert _value(Readout.at_eta_eps(1), lau) == F(c[2, 1])
    assert _value(Readout.kf(1, 2), lau) == F(c[1, 2])
    # negative control: a finite read-off that keeps only c[1, 1] misses c[2, 2] != 0
    assert _value(Readout.kf(1, 1), lau) != _value(Readout.finite(), lau)
    # at_eta_eps(n >= 0) needs complete finite parts; n < 0 is a pole and does not
    inexact = _lau({rk: Fraction(v) for rk, v in c.items()})
    with pytest.raises(BookkeepingError):
        Readout.at_eta_eps(0).value(inexact)
    assert _value(Readout.at_eta_eps(-1), inexact) == _value(Readout.pole(1), inexact)
    # so does a key k <= 0: on ultraviolet data its absence is not a zero; a key k >= 1 does not
    for r, k in ((0, 0), (1, 0), (2, -1)):
        with pytest.raises(BookkeepingError):
            Readout.kf(r, k).value(inexact)
        assert _value(Readout.kf(r, k), lau) == F(c.get((r, k), 0))
    assert _value(Readout.kf(2, 1), inexact) == F(c[2, 1])
    # the named quantities
    assert Readout.of("pole") == POLE == Readout.pole(1) and Readout.of("breaking") == BREAKING == Readout.finite()
    assert Readout.of(POLE) is POLE
    with pytest.raises(ValueError):
        Readout.of("finite")


def test_constants_and_the_transcendental_channel():
    assert Constants.allowed(1) == Constants.allowed(2) == frozenset()
    assert Constants.allowed(3) == {"zeta3"} and Constants.allowed(4) == {"zeta3", "zeta4", "zeta5"}
    with pytest.raises(NotImplementedError):
        Constants.allowed(5)
    logm = _lau({(1, 1): Fraction(1)}, trans={"logM": {(1, 1): Fraction(2)}})
    with pytest.raises(NonLocalReadout, match="logM"):
        BREAKING.apply(logm, Constants.allowed(3))
    assert _value(POLE, logm) == 0  # the monomial sits at a key the pole does not read
    z3 = _lau({(0, 1): Fraction(1)}, trans={"zeta3": {(0, 1): Fraction(3)}})
    with pytest.raises(NonLocalReadout, match="zeta3"):
        POLE.apply(z3, Constants.allowed(2))
    out = POLE.apply(z3, Constants.allowed(3))
    assert int(out["1"][0]) == 1 and int(out["zeta3"][0]) == 3
    assert int(POLE.on("zeta3").value(z3, Constants.allowed(3))[0]) == 3
    # sums keep the channel and the exactness of both terms only
    s = z3 + logm
    assert set(s.transcendental) == {"zeta3", "logM"} and not s.exact
    assert (_lau({}, exact=True) + _lau({}, exact=True)).exact


def test_a_sum_with_data_that_are_not_exact_holds_no_key_of_one_term_alone():
    """Exact data and data without the keys ``k <= 0``, both ways round and as a difference: no such key stays in any
    channel, also in one that only one of the two has. Every other key is the sum, as it is for two exact terms, which
    keep the keys ``k <= 0`` too."""
    kept = {(0, 1): 2, (1, 1): 6, (1, 2): 4}
    whole = _lau(
        {**kept, (0, 0): 7, (1, 0): 9, (2, -1): 1},
        exact=True,
        trans={"L": {(0, 0): 8, (1, 0): 3, (1, 1): 5}, "gE": {(0, 0): 4}, "zeta3": {(0, 1): 1}},
    )
    other = {"trans": {"zeta3": {(0, 1): 2}, "logM": {(1, 1): 5}}}
    for sign in (1, -1):
        for one_exact in (False, True):
            part = _lau({(0, 1): 3, (1, 1): 7}, exact=one_exact, **other).scale(sign)
            for total in (whole + part, part + whole):
                assert total.exact == one_exact
                low = {name: {rk for rk in per if rk[1] <= 0} for name, per in total.channels()}
                want = {"1": {(0, 0), (1, 0), (2, -1)}, "L": {(0, 0), (1, 0)}, "gE": {(0, 0)}} if one_exact else {}
                assert {name: rks for name, rks in low.items() if rks} == want
                got = {name: {rk: int(c[0]) for rk, c in per.items() if rk[1] > 0} for name, per in total.channels()}
                assert got["1"] == {(0, 1): 2 + 3 * sign, (1, 1): (6 + 7 * sign) % P, (1, 2): 4} | (
                    {(0, 1): (2 + 3 * sign) % P}
                )
                assert got["L"] == {(1, 1): 5} and got["gE"] == {}
                assert got["zeta3"] == {(0, 1): (1 + 2 * sign) % P} and got["logM"] == {(1, 1): 5 * sign % P}
                if not one_exact:
                    with pytest.raises(BookkeepingError, match="exact data"):
                        total.coefficient(0, 0)


def test_compare_sees_a_transcendental_part(sm):
    """``ClassResult.compare`` with zero is false for ``8 zeta3`` at ``(0, 1)`` and for ``8 L`` at ``(0, 0)``, where the
    rational part is zero, and true at a key that has no such part. Two graphs whose parts cancel are zero."""
    fp = Fingerprinter(sm, seed=5)
    fields = ("H", "Hdag")
    samples = fp.samples(list(fields), 1, 3)

    def result(*data):
        graphs = [GraphResult(f"g{n}", Fraction(1), 1, 0, lau) for n, lau in enumerate(data)]
        return ClassResult(fields, 0, 2, samples, fp, graphs)

    zero = np.zeros(1, dtype=np.int64)
    zeta3 = _lau({(0, 1): 0}, exact=True, trans={"zeta3": {(0, 1): 8}})
    logarithm = _lau({(0, 0): 0}, exact=True, trans={"L": {(0, 0): 8}})
    assert not result(zeta3).compare(zero, 0, 1) and result(zeta3).compare(zero, 0, 0)
    assert not result(logarithm).compare(zero, 0, 0) and result(logarithm).compare(zero, 0, 1)
    assert not result(zeta3, logarithm).compare(zero, 0, 1)
    for one, key in ((zeta3, (0, 1)), (logarithm, (0, 0))):
        assert result(one, one.scale(-1)).compare(zero, *key)
        three = _lau({key: 3}, exact=True)
        assert result(one, three, one.scale(-1)).compare(zero + 3, *key)
        assert not result(one, three).compare(zero + 3, *key) and not result(three).compare(zero, *key)


def test_a_coefficient_is_refused_where_its_readout_is():
    """``coefficient(r, k)`` and the readout ``kf(r, k)`` give the same number or both refuse: on exact data, on data
    without the keys ``k <= 0`` and on data without a finite part. A zero is given only where the data are complete
    enough to say so."""
    c = {(0, 1): Fraction(3), (1, 1): Fraction(11), (1, 2): Fraction(5)}
    plain = _lau(c)
    refused = []
    for lau in (_lau(c, exact=True), plain, plain.without_finite("in D = 6: missing")):
        refused.append(set())
        for rk in [(r, k) for r in range(3) for k in range(-1, 3)]:
            try:
                want = _value(Readout.kf(*rk), lau)
            except BookkeepingError:
                refused[-1].add(rk)
                with pytest.raises(BookkeepingError):
                    lau.coefficient(*rk)
            else:
                assert int(lau.coefficient(*rk)[0]) == want == F(c.get(rk, 0))
    low = {(r, k) for r in range(3) for k in (-1, 0)}
    assert refused == [set(), low, low | {(1, 1), (2, 1), (2, 2)}]


def test_a_sum_with_a_graph_without_its_finite_part_holds_none():
    """``x`` has a finite part, ``y`` is the same without it: in ``x + y`` the finite part of ``x`` alone would look
    like the one of the sum. No channel of a sum holds it, whatever the order of the terms, and reading it is refused;
    the pole is the sum of both."""
    trans = {"zeta3": {(0, 1): Fraction(2), (1, 1): Fraction(5)}, "zeta5": {(2, 2): Fraction(1)}}
    x = _lau({(0, 1): Fraction(3), (1, 1): Fraction(11), (2, 1): Fraction(7)}, trans=trans)
    y = x.without_finite("missing")
    twice = y.scale(2)
    for n, total in ((2, x + y), (2, y + x), (3, x + y + x), (3, x + (x + y)), (3, x + twice), (3, twice + x)):
        assert {name: set(per) for name, per in total.channels()} == {"1": {(0, 1)}, "zeta3": {(0, 1)}, "zeta5": set()}
        pole = POLE.apply(total, Constants.allowed(3))
        assert (int(pole["1"][0]), int(pole["zeta3"][0])) == (3 * n, 2 * n) and total.finite_missing == ("missing",)
        for read in (lambda: total.coefficient(1, 1), lambda: BREAKING.value(total), total.Kf):
            with pytest.raises(BookkeepingError, match="missing"):
                read()
    whole = x + x
    assert int(whole.coefficient(1, 1)[0]) == 22 and int(whole.channel("zeta3")[1, 1][0]) == 10


@pytest.fixture(scope="module")
def computer(sm):
    return ClassComputer(sm, tree_store(sm), processes=int(os.environ.get("HEPKIT_RENORM_PROCESSES", "4")))


@pytest.mark.parametrize("fields", SELECTION, ids=[" ".join(f) for f in SELECTION])
def test_one_loop_readouts_are_the_old_coefficients(sm, computer, fields):
    """At l = 1 pole(1) = c[0, 1] and finite() = c[1, 1] (the former fixed read-off) on every graph, poles in D = 6
    and the breaking in D = 4 on physical samples."""
    for dim, physical in ((6, False), (4, True)):
        fp = Fingerprinter(sm, dimension=dim, seed=5)
        smp = fp.samples(list(fields), 2, 3)
        if physical:
            smp = physical_samples(fp, smp)
        res = computer.compute(fields, fp, smp)
        assert res.graphs
        for g in res.graphs:
            assert g.laurent.loops == 1 and all(k == 1 for _, k in g.laurent.coefficients)
            assert np.array_equal(POLE.value(g.laurent) % P, g.laurent.coefficient(0, 1) % P)
            assert np.array_equal(BREAKING.value(g.laurent) % P, g.laurent.coefficient(1, 1) % P)
        assert np.array_equal(POLE.value(res.laurent) % P, res.laurent.N0 % P)
        assert np.array_equal(BREAKING.value(res.laurent) % P, res.laurent.N1 % P)
