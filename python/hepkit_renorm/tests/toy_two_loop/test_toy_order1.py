"""The order-1 entries of the two-loop toy (report 02_method sec:m-beyond), derived by the package's own pieces on the
class ``(F, gh_X)`` of the subgraph (:mod:`toy_two_loop.model`) and compared with the exact oracle
(:mod:`toy_two_loop.oracle`, run at test time).

The oracle is Euclidean with its own normalisation; the package's graph value carries the couplings, the vertex
normalisation, the symmetry factor and the Wick rotation. They differ by one constant common to every coefficient
of the subgraph (scout_toy 2.4, 4.3), so ``N0`` and ``N1`` are compared as ratios on samples: the ratio is the same
on every sample and for both, and it is not zero.
"""

from __future__ import annotations

from fractions import Fraction

import numpy as np
import pytest
import sympy as sp
from symbolica import AtomType, Expression

from hepkit_renorm import tensors as tn
from hepkit_renorm.exact import default_field
from hepkit_renorm.functional import Density, LocalFunctional, Occurrence
from hepkit_renorm.laurent import Readout
from hepkit_renorm.orders import loop_factor
from hepkit_renorm.store import Role
from toy_two_loop import model as toy
from toy_two_loop.oracle import toy_reference

pytestmark = pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning")

SAMPLES = 6


@pytest.fixture(scope="module")
def order1():
    return toy.derive_order1()


@pytest.fixture(scope="module")
def reference():
    return toy_reference()


def _structure(order1, head: str, coefficient) -> LocalFunctional:
    """``coefficient head(mu, nu) gh_X d_mu d_nu F``: the momentum structure ``k^2`` (``head`` = ``g``), ``kbar^2``
    or ``khat^2`` of the class of the subgraph (``k`` the momentum of ``F``), ``coefficient`` a rational number."""
    tab = order1.model.fields
    mu, nu = tn.fresh(tn.LORENTZ), tn.fresh(tn.LORENTZ)
    q = Fraction(str(coefficient))
    c = tn.HEADS[head](mu, nu) * Expression.num(q.numerator) / Expression.num(q.denominator)
    return LocalFunctional.integrate(Density.monomial(tab, c, Occurrence(toy.GHOST), Occurrence("F", (), (mu, nu))))


def _fingerprint(order1, dimension: int, salt: int = 7):
    fp = order1.context.fingerprinter(default_field(), dimension)
    return fp, fp.samples(list(toy.SUBGRAPH_CLASS), SAMPLES, salt)


def _ratios(a: np.ndarray, b: np.ndarray, p: int) -> set[int]:
    a, b = np.asarray(a, dtype=object) % p, np.asarray(b, dtype=object) % p
    assert all(int(x) for x in b), "the reference vanishes on a sample"
    return {int(x) * pow(int(y), -1, p) % p for x, y in zip(a, b)}


def test_subgraph_class_holds_the_bubble_of_degree_two(order1):
    """One graph in ``(F, gh_X)`` at order 1: the ``H H`` bubble between ``D`` and ``C``, symmetry factor 1/2,
    degree 2 (the actual dimensions of the rules, couplings dimensionless), and the back-end returns exactly the keys
    ``c[0, 1]`` and ``c[1, 1]``."""
    enum, recs = order1.data.computer.records(toy.SUBGRAPH_CLASS)
    assert len(recs) == 1
    (graph,) = recs
    names = sorted(enum.families[f].name for f, _ in enum.topologies[0].vertices)
    assert names == ["DeltaToy", "S0"]
    assert sorted(p.fields for p in graph.propagators) == [("H", "H"), ("H", "H")]
    assert graph.symmetry_factor == Fraction(1, 2)
    assert graph.superficial_degree(order1.model.fields) == 2
    fp, smp = _fingerprint(order1, 6)
    lau = order1.data.computer.laurent(toy.SUBGRAPH_CLASS, fp, smp)
    assert sorted(k for k, v in lau.coefficients.items() if np.any(np.asarray(v) % fp.field.p)) == [(0, 1), (1, 1)]


def test_pole_and_kf11_equal_the_oracle_up_to_one_constant(order1, reference):
    """``pole(1)`` and ``kf(1, 1)`` of the class data, raw and localised, equal the oracle's ``N0 = e0 khat^2``
    and ``N1 = -2 c3 k^2`` (``khat^2/3``, ``k^2/6``) times one common non-zero constant (ratio on samples)."""
    assert (reference.e0, reference.n1) == (sp.Rational(1, 3), sp.Rational(1, 6))
    o0 = _structure(order1, "ghat", reference.e0)
    o1 = _structure(order1, "g", reference.n1)
    ctx = order1.context
    found = set()
    for dimension in (6, 8):
        fp, smp = _fingerprint(order1, dimension)
        p = fp.field.p
        v0, v1 = fp.functional(o0, smp), fp.functional(o1, smp)
        raw0 = order1.data.values(Readout.pole(1), toy.SUBGRAPH_CLASS, fp, smp)
        raw1 = order1.data.values(Readout.kf(1, 1), toy.SUBGRAPH_CLASS, fp, smp)
        loc0 = fp.functional(order1.n0.functional(ctx), smp)
        loc1 = fp.functional(order1.n1.functional(ctx), smp)
        for x, y in ((raw0, v0), (raw1, v1), (loc0, v0), (loc1, v1)):
            found |= _ratios(x, y, p)
    assert len(found) == 1 and 0 not in found, found


def test_pole_is_purely_hatted_and_n1_is_full(order1):
    """``N0`` lives on ``khat^2`` only (zero on four-dimensional samples), ``N1`` on the full ``k^2`` (barred and
    hatted parts equal): the localised forms."""
    simp = order1.model.simplifier()
    n0 = order1.n0.functional(order1.context)
    n1 = order1.n1.functional(order1.context)
    assert not n0.is_zero() and n0.physical(simp).is_zero()
    bar, hat = n1.physical(simp), n1.evanescent(simp)
    assert not bar.is_zero() and not hat.is_zero()
    fp, smp = _fingerprint(order1, 6)
    p = fp.field.p
    ratio = _ratios(
        fp.functional(LocalFunctional.integrate(bar), smp), fp.functional(_structure(order1, "gbar", 1), smp), p
    )
    ratio_hat = _ratios(
        fp.functional(LocalFunctional.integrate(hat), smp), fp.functional(_structure(order1, "ghat", 1), smp), p
    )
    assert ratio == ratio_hat and len(ratio) == 1


def test_physical_n1_is_the_barred_part_and_b_of_the_restoring_term(order1):
    """``localise(Readout.finite(), physical=True)`` in four dimensions is ``P N1`` (the barred part of ``N1``), and
    the toy's ``DeltaS1`` satisfies ``b DeltaS1 = -P N1`` (and ``b_d DeltaS1 = b DeltaS1``: it is barred)."""
    ctx, brst = order1.context, order1.brst
    simp = order1.model.simplifier()
    pn1 = order1.pn1.functional(ctx)
    bar = LocalFunctional.integrate(order1.n1.functional(ctx).physical(simp))
    b = LocalFunctional.integrate(brst.b(order1.restoring))
    b_d = LocalFunctional.integrate(brst.b_d(order1.restoring))
    for dimension in (4, 6):
        fp, smp = _fingerprint(order1, dimension, salt=11)
        p = fp.field.p
        vp = fp.functional(pn1, smp) % p
        assert np.any(vp)
        assert np.array_equal(vp, fp.functional(bar, smp) % p)
        assert not np.any((fp.functional(b, smp) + vp) % p)
        assert not np.any((fp.functional(b_d, smp) + vp) % p)


def _unscaled(entry, key) -> LocalFunctional:
    """The coefficient ``key`` of an entry with the loop factor removed."""
    return LocalFunctional.integrate(entry.coefficient(key).scale(loop_factor(1) ** -1))


def test_entries_are_written_as_order_entries_writes_them(order1):
    """``bd_deltaS1 = -N0/eps`` and ``bd_DeltaS1 = b_d DeltaS1 = -P N1`` (bookkeeping A), ``hatDelta1 = Evan N1``
    (bookkeeping B), each with the loop factor ``1/(16 pi^2)``, role ``breaking``, loop order 1."""
    ctx = order1.context
    simp = order1.model.simplifier()
    names = [(e.name, e.loop_order, e.role, e.bookkeeping, e.keys) for e in order1.entries]
    assert names == [
        ("bd_deltaS1", 1, Role.BREAKING, "A", ((0, -1),)),
        ("bd_DeltaS1", 1, Role.BREAKING, "A", ((0, 0),)),
        ("hatDelta1", 1, Role.BREAKING, "B", ((0, 0),)),
    ]
    targets = {
        "bd_deltaS1": ((0, -1), LocalFunctional.integrate(order1.n0.functional(ctx).scale(-1))),
        "bd_DeltaS1": ((0, 0), LocalFunctional.integrate(order1.pn1.functional(ctx).scale(-1))),
        "hatDelta1": ((0, 0), LocalFunctional.integrate(order1.n1.functional(ctx).evanescent(simp))),
    }
    for name, (key, target) in targets.items():
        got = _unscaled(order1.entry(name), key)
        for dimension in (4, 6, 8):
            fp, smp = _fingerprint(order1, dimension, salt=13)
            p = fp.field.p
            assert np.array_equal(fp.functional(got, smp) % p, fp.functional(target, smp) % p), (name, dimension)


def test_hat_delta1_is_purely_hatted_and_equals_evan_n1(order1, reference):
    """``hatDelta1`` has no four-dimensional part, equals ``Evan N1`` (from ``match_remainder``) and is the oracle's
    ``Evan N1 = -2 c3 khat^2`` times the constant of :func:`test_pole_and_kf11_equal_the_oracle_up_to_one_constant`."""
    simp = order1.model.simplifier()
    hat = _unscaled(order1.entry("hatDelta1"), (0, 0))
    assert not hat.is_zero()
    assert hat.physical(simp).is_zero()
    split = hat.split_lorentz(simp).expr.expand()
    terms = list(split) if split.get_type() == AtomType.Add else [split]
    assert terms and all(tn.is_evanescent(t) for t in terms)
    remainder = order1.remainder.functional()
    fp, smp = _fingerprint(order1, 6, salt=17)
    p = fp.field.p
    assert np.array_equal(fp.functional(hat, smp) % p, fp.functional(remainder, smp) % p)
    constant = _ratios(
        order1.data.values(Readout.pole(1), toy.SUBGRAPH_CLASS, fp, smp),
        fp.functional(_structure(order1, "ghat", reference.e0), smp),
        p,
    )
    assert _ratios(fp.functional(hat, smp), fp.functional(_structure(order1, "ghat", reference.n1), smp), p) == constant


def test_bd_delta_s1_is_barred(order1):
    """``bd_DeltaS1`` is written barred (a four-dimensional object: every metric ``gbar``, no hatted object and no
    full metric), so that inside loops it is a barred contraction (DESIGN S29); its vertex rule at order 2:
    ``test_toy_generation.py``."""
    simp = order1.model.simplifier()
    f = order1.entry("bd_DeltaS1").coefficient((0, 0))
    assert f.evanescent(simp).is_zero() and not f.is_zero()
    assert not tn.contains_head(f.expr, tn.HEADS["ghat"]) and not tn.contains_head(f.expr, tn.HEADS["g"])
    assert tn.contains_head(f.expr, tn.HEADS["gbar"])
