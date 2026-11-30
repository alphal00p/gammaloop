"""Matching at order ``l`` (hepkit_renorm.matching; WORKPACKAGES ``matching_orders``): pole orders ``j = 1..l`` on the
all-order basis, the pole identity with the quadratic pieces ``S_q``, local fits of readouts, the transcendental
channel, the verification on independent samples, and the field-name lookups of the restoring solve (stage-A review
open issue 7).

The class data are synthetic and exact: :class:`~hepkit_renorm.matching.FunctionalData` (``deltaS^(l) = sum_j C_j
eps^-j`` with the quadratic pieces ``S_j``) and :class:`~hepkit_renorm.matching.KeyData` (one local functional per key
``c[r, k]`` and per transcendental monomial), built from random rational (ghost number 1: Gaussian rational)
coefficients on the graded supports of the order, so that every expected value is known exactly. Model: abelian
chiral QED (the model of ``test_bases_complete.py``), whose all-order bases are small (26 ghost-0 and 54 ghost-1
elements).
"""

from __future__ import annotations

import dataclasses
import tomllib
from fractions import Fraction

import numpy as np
import pytest

from symbolica import Expression

from hepkit_renorm import Density, LocalFunctional, model_from_dict
from hepkit_renorm.brst import BRST
from hepkit_renorm.classes import leg_classes
from hepkit_renorm.fingerprint import Fingerprinter, is_zero
from hepkit_renorm.functional import field_symbol
from hepkit_renorm.laurent import NonLocalReadout, Readout
from hepkit_renorm.matching import (
    FIT_DIMENSIONS,
    FunctionalData,
    KeyData,
    MatchingError,
    OrderContext,
    combine,
    evanescent_basis,
    match_local,
    match_singular,
    pole_identity,
)
from hepkit_renorm.orders import prune
from hepkit_renorm.quadratic import laurent_bilinear
from hepkit_renorm.spec import Model
from hepkit_renorm.st_solve import (
    ClassCondition,
    Normalisation,
    antisymmetric_vertex,
    factor_priority,
    solve_restoring,
    standard_normalisation,
)

CHIRAL_QED = """name = "chiral_qed"
[gauge]
X = { group = "U(1)", coupling = "e" }
[fermions]
P = { chirality = "L", X = "1" }
N = { chirality = "R", X = "1" }
[gauge_fixing]
kind = "linear_covariant"
xi = "xi"
"""

TOY_SU2 = {
    "name": "toy",
    "gauge": {"X": {"group": "SU(2)", "coupling": "gx"}, "Y": {"group": "U(1)", "coupling": "gy"}},
    "fermions": {"P": {"chirality": "L", "X": "F", "Y": "1/3"}, "N": {"chirality": "R", "Y": "1/3"}},
    "scalars": {"phi": {"complex": False, "X": "A"}},
    "parameters": {"mphi": {}},
    "potential": [{"coupling": "mphi", "bilinears": [["phi", "phi"]]}],
    "gauge_fixing": {"kind": "linear_covariant", "xi": "1"},
}

GHOST_ONE_CLASSES = [("X", "gh_X"), ("gh_X", "P", "Pbar"), ("X", "X", "gh_X")]
KEYS = [(1, 1), (2, 1), (1, 2)]


def two_u1(order: tuple[str, str]) -> dict:
    """Two abelian gauge factors declared in ``order``; ``P`` is charged under both."""
    gauge = {"X": {"group": "U(1)", "coupling": "gx"}, "Y": {"group": "U(1)", "coupling": "gy"}}
    return {
        "name": "two_u1",
        "gauge": {k: gauge[k] for k in order},
        "fermions": {"P": {"chirality": "L", "X": "1", "Y": "1/2"}, "N": {"chirality": "R", "X": "1", "Y": "-1"}},
        "gauge_fixing": {"kind": "linear_covariant", "xi": "1"},
    }


class _RenamedGhosts(Model):
    """The model with its ghosts and ghost sources renamed (``gh_F -> c_F``, ``src_gh_F -> zeta_F``); ``renaming``
    maps every default name to the new one."""

    def _derive_fields(self):
        infos = super()._derive_fields()
        ren = {fi.name: "c_" + fi.factor for fi in infos if fi.kind == "ghost"}
        ren.update({fi.source: "zeta_" + fi.factor for fi in infos if fi.kind == "ghost"})
        self.renaming = ren

        def r(x):
            return ren.get(x, x) if x else x

        return [
            dataclasses.replace(
                fi, name=r(fi.name), conjugate=r(fi.conjugate), source=r(fi.source), source_of=r(fi.source_of)
            )
            for fi in infos
        ]


def renamed(model: Model) -> _RenamedGhosts:
    return _RenamedGhosts(**{f.name: getattr(model, f.name) for f in dataclasses.fields(model) if f.init})


# ---------------------------------------------------------------------------------------------- fixtures and helpers
@pytest.fixture(scope="module")
def qed():
    return model_from_dict(tomllib.loads(CHIRAL_QED))


@pytest.fixture(scope="module")
def brst(qed):
    return BRST(qed)


@pytest.fixture(scope="module")
def ctx1(qed, brst):
    return OrderContext(qed, 1, brst=brst)


@pytest.fixture(scope="module")
def ctx2(qed, brst):
    return OrderContext(qed, 2, brst=brst)


@pytest.fixture(scope="module")
def ctx3(qed, brst):
    return OrderContext(qed, 3, brst=brst)


def random_coefficients(ctx, elements, seed, *, complex_values=False, density=1.0):
    """Random coefficients on the graded supports of ``ctx`` (``{name: polynomial}``; a Gaussian rational ``(re, im)``
    with ``complex_values``); an element is left out with probability ``1 - density``."""
    rng = np.random.default_rng(seed)
    out = {}
    for e in elements:
        if rng.random() >= density:
            continue
        poly = {}
        for exp in ctx.support(e.functional):
            re = Fraction(int(rng.integers(-9, 10)), int(rng.integers(1, 7)))
            if complex_values:
                im = Fraction(int(rng.integers(-9, 10)), int(rng.integers(1, 7)))
                if (re, im) != (0, 0):
                    poly[tuple(exp)] = (re, im)
            elif re:
                poly[tuple(exp)] = re
        if poly:
            out[e.name] = poly
    return out


def nonzero(coefficients):
    """Coefficients without empty polynomials, complex values with a zero imaginary part as plain rationals."""
    out = {}
    for name, poly in coefficients.items():
        clean = {}
        for e, c in poly.items():
            if isinstance(c, tuple):
                c = c[0] if c[1] == 0 else c
            if c != 0:
                clean[tuple(e)] = c
        if clean:
            out[name] = clean
    return out


def q(x: Fraction | int) -> Expression:
    """A rational number as a Symbolica expression."""
    x = Fraction(x)
    return Expression.num(x.numerator) / x.denominator


def canonical(f: LocalFunctional) -> str:
    return f.expr.to_canonical_string()


def same_on_classes(ctx, a, b, ghost_number, dimensions=(6, 8, 10)):
    """``a == b`` on every class of the order-``l`` fits (fingerprints in each dimension, three samples per class):
    the classes with an antighost or auxiliary leg (the gauge-fixing terms of a direction, the ``d omegabar`` part of
    a shifted source) are not compared, as in every fit."""
    diff = LocalFunctional.integrate(a - b)
    for D in dimensions:
        fp = Fingerprinter(ctx.model, dimension=D)
        for c in ctx.fit_classes(ghost_number):
            if np.any(fp.functional(diff, fp.samples(list(c), 3, salt=5)) % fp.field.p):
                return False
    return True


def nonzero_classes(model, functional):
    """The classes (sorted field tuples) on which a functional does not vanish (certified zero test per class)."""
    return {tuple(sorted(c)) for c in prune(model, functional).leg_classes()}


@pytest.fixture(scope="module")
def order_two(ctx1, ctx2, brst):
    """``deltaS^(2) = C1/eps + C2/eps^2`` with random coefficients on the whole ghost-0 all-order basis, and the
    quadratic pieces ``S_j`` of a random one-loop counterterm ``C^(1) = deltaS1/eps + DeltaS1`` (``[S_q(C)]^(2) =
    S_q(C^(1), C^(1))``, keyed by pole order)."""
    b0 = ctx2.all_order(0)
    c1 = random_coefficients(ctx2, b0.elements, 1)
    c2 = random_coefficients(ctx2, b0.elements, 2)
    one = random_coefficients(ctx1, b0.elements, 3)
    finite = random_coefficients(ctx1, [e for e in b0.elements if e.four_dimensional], 4)
    series = {-1: combine(ctx1, b0.elements, one), 0: combine(ctx1, b0.elements, finite)}
    sq = laurent_bilinear(brst, series, series)
    quadratic = {-e: f for e, f in sq.items() if e < 0}
    C = {1: combine(ctx2, b0.elements, c1), 2: combine(ctx2, b0.elements, c2)}
    data = FunctionalData(brst, counterterm=C, quadratic=quadratic)
    return {"coefficients": {1: c1, 2: c2}, "C": C, "S": quadratic, "data": data}


@pytest.fixture(scope="module")
def singular_two(ctx2, order_two):
    return match_singular(ctx2, order_two["data"])


# ---------------------------------------------------------------------------------------------- pole orders
def test_pole_orders_are_recovered_exactly(ctx2, order_two, singular_two):
    """``FunctionalData({1: C1, 2: C2}, quadratic=S)`` with random ``C1``, ``C2`` on the complete ghost-0 basis of
    chiral QED: both pole orders are matched back exactly (coefficients and canonical strings), with no
    transcendental part; the top-level fields describe ``j = 1``."""
    b0 = ctx2.all_order(0)
    assert set(singular_two.poles) == {1, 2} and singular_two.pole_order == 1
    assert singular_two.basis is b0 and len(singular_two.elements) == len(b0) == 26
    assert b0.exhaustive  # certified in both directions (bases_complete request)
    for j in (1, 2):
        fit = singular_two.poles[j]
        assert nonzero(fit.coefficients) == nonzero(order_two["coefficients"][j]), j
        assert canonical(fit.functional()) == canonical(order_two["C"][j]), j
        assert not fit.transcendental
    assert singular_two.coefficients is singular_two.poles[1].coefficients
    assert canonical(singular_two.functional(2)) == canonical(order_two["C"][2])
    # random C1 has non-invariant four-dimensional components: a diagnostic from l = 2, not an error
    assert singular_two.diagnostics == {"four_dimensional_b_closed": False, "spanned_by_directions": False}
    assert not singular_two.constants


def test_single_pole_order(ctx2, order_two):
    """``pole_order=j`` fits that pole order only."""
    res = match_singular(ctx2, order_two["data"], pole_order=2)
    assert set(res.poles) == {2} and res.pole_order == 2 and not res.constants
    assert nonzero(res.coefficients) == nonzero(order_two["coefficients"][2])
    with pytest.raises(ValueError, match="pole orders"):
        match_singular(ctx2, order_two["data"], pole_order=3)


def test_pole_identity_per_order_with_the_quadratic_pieces(qed, ctx2, order_two, singular_two):
    """``pole(j) + V_{b_d C_j} + V_{S_j} = 0`` holds on every ghost-1 class for ``j = 1, 2`` with the quadratic
    pieces; without them it fails exactly on the classes where ``S_j`` does not vanish, which it names."""
    data, S = order_two["data"], order_two["S"]
    assert set(S) == {1, 2}
    for j in (1, 2):
        ok = pole_identity(ctx2, singular_two, data, pole_order=j, quadratic=S)
        assert ok.holds and ok.quadratic and ok.dimensions == (6, 8) and ok.pole_order == j
        assert set(ok.classes) == set(ctx2.fit_classes(1))
        bad = pole_identity(ctx2, singular_two, data, pole_order=j)
        expected = nonzero_classes(qed, S[j]) & {tuple(sorted(c)) for c in ctx2.fit_classes(1)}
        assert expected, j
        assert not bad.holds
        assert {tuple(sorted(c)) for c in bad.failed} == expected, j


def test_noninvariant_four_dimensional_pole(qed, ctx1, ctx2, brst):
    """A synthetic ``deltaS^(2)`` whose simple pole is invariant (field and parameter directions) plus a
    non-invariant four-dimensional component (``A^4``, not ``b``-closed) and an evanescent one, and a double pole: it
    is recovered exactly on the all-order basis, with the one-loop gates as diagnostics (``P C_1`` neither
    ``b``-closed nor spanned by the directions); the constants are read only when the non-invariant elements are
    named, and then equal the input; at order 1 the same simple pole is refused (``P C`` not ``b``-closed; with the
    hatted ``A^4`` component: not in the span of the one-loop singular basis)."""
    b0 = ctx2.all_order(0)
    e = qed.param("e")
    simp = qed.simplifier()
    coeff = {"Z[X]": Fraction(3), "Z[P]": Fraction(-2, 3), "Z[N]": Fraction(5, 4), "Z[gh_X]": Fraction(1, 7)}
    rel = {"d[e]": Fraction(-7, 6)}
    total = Density(qed.fields)
    for d in ctx2.directions():
        if d.name in coeff:
            f = d.functional
            if d.name in ("Z[P]", "Z[N]"):  # without the evanescent kinetic term psibar dhat chi (not rescaled)
                f = LocalFunctional.integrate(f.physical(simp))
            total = total + f.scale(q(coeff[d.name] / 2) * e**4)
        elif d.name in rel:
            total = total + d.functional.scale(q(rel[d.name]) * e**5)
    names = b0.names
    quartic, hatted = names.index("X_X_X_X_b1"), names.index("X_X_X_X_e2")
    total = total + b0[quartic].functional.scale(q(Fraction(5, 11)) * e**6) + b0[hatted].functional.scale(-(e**6))
    C1 = LocalFunctional.integrate(total)
    C2 = combine(ctx2, b0.elements, random_coefficients(ctx2, b0.elements, 7, density=0.5))
    data = FunctionalData(brst, counterterm={1: C1, 2: C2})
    res = match_singular(ctx2, data)
    assert canonical(combine(ctx2, b0.elements, res.coefficients)) == canonical(res.functional())
    assert same_on_classes(ctx2, res.functional(), C1, 0)
    assert canonical(res.functional(2)) == canonical(C2)
    assert res.coefficients["X_X_X_X_b1"] == {(6,): Fraction(5, 11)}  # four legs: e^6 at order 2
    assert res.coefficients["X_X_X_X_e2"] == {(6,): Fraction(-1)}
    assert res.diagnostics == {"four_dimensional_b_closed": False, "spanned_by_directions": False}
    assert not res.constants and not res.noninvariant
    split = match_singular(ctx2, data, pole_order=1, noninvariant_elements=["X_X_X_X_b1"])
    space = ctx2.space
    for name, value in {**coeff, **rel}.items():
        power = 5 if name.startswith("d[") else 4
        assert space.expression(split.constants[name]) == (q(value) * e**power).expand(), name
    assert split.noninvariant == {"X_X_X_X_b1": {(6,): Fraction(5, 11)}}
    assert not split.unmatched_directions
    # order 1: a non-invariant A^4 (the continued one-loop element) is refused by the one-loop gate; the barred and
    # hatted A^4 of the all-order basis are not in the one-loop singular basis
    continued = next(x for x in ctx1.singular.elements if x.leg_class == ("X", "X", "X", "X"))
    invariant = LocalFunctional.integrate(
        C1 - b0[quartic].functional.scale(q(Fraction(5, 11)) * e**6) + b0[hatted].functional.scale(e**6)
    )
    at_one = LocalFunctional.integrate(invariant + continued.functional.scale(e**6))
    with pytest.raises(MatchingError, match="not b-closed"):
        match_singular(ctx1, FunctionalData(brst, counterterm=at_one))
    with pytest.raises(MatchingError, match="not in the span") as err:
        match_singular(ctx1, FunctionalData(brst, counterterm=C1))
    assert err.value.classes == [("X", "X", "X", "X")]


def test_invariant_simple_pole_gives_the_constants(qed, ctx2, brst):
    """An invariant simple pole (directions only): spanned and ``b``-closed, the constants are read without naming
    any element."""
    e = qed.param("e")
    coeff = {"Z[X]": Fraction(2, 5), "d[e]": Fraction(3, 2)}
    total = Density(qed.fields)
    for d in ctx2.directions():
        if d.name == "Z[X]":
            total = total + d.functional.scale(q(coeff[d.name] / 2) * e**4)
        elif d.name == "d[e]":
            total = total + d.functional.scale(q(coeff[d.name]) * e**5)
    res = match_singular(ctx2, FunctionalData(brst, counterterm={1: LocalFunctional.integrate(total)}), pole_order=1)
    assert res.diagnostics == {"four_dimensional_b_closed": True, "spanned_by_directions": True}
    assert ctx2.space.expression(res.constants["Z[X]"]) == (q(Fraction(2, 5)) * e**4).expand()
    assert res.relative("e") == (q(Fraction(3, 2)) * e**4).expand()


def test_fit_classes_include_the_classes_with_hatted_structures_only(sm):
    """``bases_complete`` F1: three ghost-1 classes of the Standard Model have hatted structures only, so the class
    list with four-dimensional structures (``leg_classes``) misses them; the classes of an order-``l`` fit and of the
    pole identity (``OrderContext.fit_classes``) contain them, and every class of that list."""
    ctx = OrderContext(sm, 2)
    four = {c.fields for c in leg_classes(sm, 1, physical=False)}
    fit = set(ctx.fit_classes(1))
    assert four <= fit
    assert fit - four == {("G", "G", "W", "W", "gh_W"), ("W", "W", "W", "W", "gh_W"), ("W", "W", "gh_W", "B", "B")}
    assert set(ctx.fit_classes(0)) == {c.fields for c in leg_classes(sm, 0, physical=False)}


def test_evanescent_basis_spans_the_tree_breaking(qed, ctx1, brst):
    """``evanescent_basis`` with the sterile chirality at ghost number 1 (DESIGN V18): ``Delta_1`` on the fermion
    classes of chiral QED lies in the span of the basis of those classes (fingerprints in ``D = 6`` and ``8``
    jointly); the physical hatted candidates alone do not span it (``bases_complete`` gate (iii))."""
    from hepkit_renorm import linalg
    from hepkit_renorm.bases import candidates

    def spans(functionals, cls) -> bool:
        rows, target = [], []
        for D in (6, 8):
            fp = Fingerprinter(qed, dimension=D)
            smp = fp.samples(list(cls), len(functionals) + 4, salt=7)
            rows.append(np.stack([fp.functional(f, smp) for f in functionals], axis=1))
            target.append(fp.functional(brst.breaking, smp))
        b = np.concatenate(target)
        assert np.any(b % fp.field.p), cls
        return linalg.column_space_contains(np.concatenate(rows), b, fp.field)

    for cls in [("gh_X", "P", "Pbar"), ("gh_X", "N", "Nbar")]:
        assert spans([e.functional for e in evanescent_basis(ctx1, [cls])], cls), cls
        physical = [
            LocalFunctional.integrate(Density.from_monomials(qed.fields, [m]))
            for degree in (0, 1, 2)
            for m in candidates(qed, cls, degree, hats=True, hatted_fields=True)
        ]
        assert not spans([f for f in physical if not f.is_zero()], cls), cls


# ---------------------------------------------------------------------------------------------- local fits
@pytest.fixture(scope="module")
def ghost_one(ctx2):
    """The ghost-1 all-order basis restricted to three classes, random Gaussian-rational combinations for three keys
    ``(r, k)``."""
    basis = ctx2.all_order(1).restrict(GHOST_ONE_CLASSES)
    keys = {rk: random_coefficients(ctx2, basis.elements, 10 + n, complex_values=True) for n, rk in enumerate(KEYS)}
    funcs = {rk: combine(ctx2, basis.elements, c) for rk, c in keys.items()}
    return basis, keys, funcs


def test_match_local_recovers_ghost_one_combinations(ctx2, ghost_one):
    """``match_local`` recovers a random combination of the complete ghost-1 basis on three classes (with their
    sterile variants) for each of three keys ``(r, k)``, and a sum of keys (a diagonal readout) as the sum."""
    basis, keys, funcs = ghost_one
    assert any(e.sterile for e in basis.elements) and any(e.hatted for e in basis.elements)
    data = KeyData(2, funcs)
    for rk in KEYS:
        m = match_local(ctx2, data, Readout.kf(*rk), basis, classes=GHOST_ONE_CLASSES)
        assert nonzero(m.coefficients) == nonzero(keys[rk]), rk
        assert canonical(m.functional()) == canonical(funcs[rk]), rk
        assert not m.transcendental and m.dimensions == FIT_DIMENSIONS and m.check_dimension == 12
    diagonal = match_local(ctx2, data, [Readout.kf(1, 1), Readout.kf(2, 2)], basis, classes=GHOST_ONE_CLASSES)
    assert is_zero(ctx2.model, LocalFunctional.integrate(diagonal.functional() - funcs[(1, 1)]))
    both = match_local(ctx2, data, [Readout.kf(1, 1), Readout.kf(2, 1)], basis, classes=GHOST_ONE_CLASSES)
    assert is_zero(ctx2.model, LocalFunctional.integrate(both.functional() - funcs[(1, 1)] - funcs[(2, 1)]))


def test_match_local_reads_every_class_by_default(ctx2, ghost_one):
    """Without ``classes`` the data are read on every class of the ghost number: data on a class the (restricted)
    basis does not cover are an error naming that class, never ignored."""
    basis, _, funcs = ghost_one
    full = ctx2.all_order(1)
    extra = next(e for e in full.elements if e.leg_class == ("X", "gh_X", "P", "Pbar") and e.hatted)
    data = KeyData(2, {(1, 1): LocalFunctional.integrate(funcs[(1, 1)] + extra.functional)})
    with pytest.raises(MatchingError) as err:
        match_local(ctx2, data, Readout.kf(1, 1), basis)
    assert err.value.classes == [("X", "gh_X", "P", "Pbar")]


def test_verification_sees_an_operator_invisible_in_the_fit_dimensions(ctx2, ghost_one):
    """Outside review, risk 4: a fit made where an operator of the data is invisible must not drop it. Four-dimensional
    elements fitted in ``D = 4`` only, data with a hatted component: the fit rows (``D = 4``) cannot see it, the
    verification on independent samples in the check dimension does (``MatchingError`` with the class); without the
    verification the hatted part would be dropped silently. The whole basis in ``D = 4`` is refused because the
    rows do not separate its elements (insufficient rank)."""
    basis, keys, funcs = ghost_one
    four = [e for e in basis.elements if e.four_dimensional]
    hatted = next(e for e in basis.elements if e.hatted and e.leg_class == ("X", "gh_X"))
    data = KeyData(2, {(1, 1): LocalFunctional.integrate(combine(ctx2, four, keys[(1, 1)]) + hatted.functional)})
    blind = match_local(ctx2, data, Readout.kf(1, 1), four, classes=GHOST_ONE_CLASSES, dimensions=(4,), verify=False)
    assert nonzero(blind.coefficients) == nonzero({n: c for n, c in keys[(1, 1)].items() if n in blind.coefficients})
    with pytest.raises(MatchingError, match="independent samples") as err:
        match_local(ctx2, data, Readout.kf(1, 1), four, classes=GHOST_ONE_CLASSES, dimensions=(4,), check_dimension=6)
    assert err.value.classes == [("X", "gh_X")]
    with pytest.raises(MatchingError, match="do not separate"):
        match_local(ctx2, KeyData(2, funcs), Readout.kf(1, 1), basis, classes=GHOST_ONE_CLASSES, dimensions=(4,))


# ---------------------------------------------------------------------------------------------- transcendental channel
def test_logarithm_is_refused(ctx2, order_two):
    """Data with a ``"logM"`` part at a key of the readout: ``match_singular`` raises ``MatchingError`` naming the
    classes, ``match_local`` raises ``NonLocalReadout``; already in the fit (the verification on independent samples,
    which reads the data again, is a second barrier)."""
    b0 = ctx2.all_order(0)
    log = combine(ctx2, [e for e in b0.elements if e.leg_class == ("X", "X")], {"X_X_b1": {(4,): Fraction(1, 3)}})
    minus = {j: LocalFunctional.integrate(order_two["C"][j].scale(-1)) for j in (1, 2)}
    data = KeyData(2, {(0, 1): minus[1], (0, 2): minus[2]}, {"logM": {(0, 1): log}})
    for verify in (True, False):
        with pytest.raises(MatchingError, match="logM") as err:
            match_singular(ctx2, data, verify=verify)
        assert err.value.classes == [("X", "X")]
        with pytest.raises(NonLocalReadout, match="logM"):
            match_local(ctx2, data, Readout.kf(0, 1), b0, verify=verify)
    # the same part at a key the readout does not sum is not read
    m = match_local(ctx2, data, Readout.kf(0, 2), b0)
    expected = {name: _neg(poly) for name, poly in order_two["coefficients"][2].items()}
    assert nonzero(m.coefficients) == nonzero(expected)
    assert canonical(m.functional()) == canonical(combine(ctx2, b0.elements, expected))


def test_zeta3_is_a_channel_from_three_loops(ctx2, ctx3, order_two):
    """``zeta3`` is admitted from order 3 (``Constants.allowed``): its part is fitted as a channel of its own
    (``match_local`` and the simple pole of ``match_singular``); at order 2 it is refused."""
    b0 = ctx3.all_order(0)
    rational = random_coefficients(ctx3, b0.elements, 21)
    zeta = random_coefficients(ctx3, b0.elements, 22, density=0.4)
    F, Z = combine(ctx3, b0.elements, rational), combine(ctx3, b0.elements, zeta)
    data = KeyData(3, {(0, 1): F}, {"zeta3": {(0, 1): Z}})
    m = match_local(ctx3, data, Readout.kf(0, 1), b0)
    assert m.monomials == ["zeta3"]
    assert nonzero(m.coefficients) == nonzero(rational) and nonzero(m.transcendental["zeta3"]) == nonzero(zeta)
    assert canonical(m.functional("zeta3")) == canonical(Z)
    res = match_singular(ctx3, data, pole_order=1)
    assert nonzero(res.poles[1].transcendental["zeta3"]) == nonzero({k: _neg(v) for k, v in zeta.items()})
    with pytest.raises(NonLocalReadout, match="zeta3"):
        match_local(ctx2, KeyData(2, {(0, 1): F}, {"zeta3": {(0, 1): Z}}), Readout.kf(0, 1), b0)


def _neg(poly):
    return {e: -c for e, c in poly.items()}


# ---------------------------------------------------------------------------------------------- open issue 7
def _old_rule(model: Model) -> Normalisation:
    """The normalisation with the former (N1k): the gauge vertex of the first *declared* factor acting on each
    multiplet (the negative control of the declaration-order test)."""
    norm = standard_normalisation(model, fermion_kinetic=True)
    vertex = set()
    for name, fm in model.fermions.items():
        acting = [f for f in model.factors if fm.reps.get(f) not in (None, "1") and fm.reps.get(f) != 0]
        if acting:
            vertex.add(tuple(sorted((name, model.fields[name].conjugate, acting[0]), key=model.fields.order)))
    old = ClassCondition("N1k", "first declared factor", lambda m, c: tuple(c) in vertex)
    return Normalisation([old if c.name == "N1k" else c for c in norm.conditions], norm.mode, norm.fallback)


def _restoring(model: Model, normalisation=None) -> LocalFunctional:
    """The order-1 restoring counterterm of ``b DeltaS = -X`` with ``X = -b(target)`` for a fixed target (fermion gauge
    vertices of both factors and the kinetic mixing), with (N1k) (``fermion_kinetic=True``)."""
    brst = BRST(model)
    ctx = OrderContext(model, brst=brst)
    gx, gy = model.param("gx"), model.param("gy")
    gauge = {f: brst.gauge_sector(f).gauge for f in ("X", "Y")}
    want = [
        ({"P", "Pbar", gauge["X"]}, q(Fraction(3, 4)) * gx**2 * gy),
        ({"P", "Pbar", gauge["Y"]}, q(Fraction(-5, 7)) * gy**3),
        ({"N", "Nbar", gauge["X"]}, 2 * gx**3),
        ({gauge["X"], gauge["Y"]}, q(Fraction(1, 3)) * gx * gy),
    ]
    total = Density(model.fields)
    for fields, c in want:
        e = next(e for e in ctx.Q.elements if set(e.leg_class) == fields and (len(fields) > 2 or e.degree == 2))
        total = total + e.functional.scale(c)
    X = LocalFunctional.integrate(brst.b(LocalFunctional.integrate(total)).scale(-1))
    norm = normalisation or standard_normalisation(model, fermion_kinetic=True)
    sol = solve_restoring(ctx, FunctionalData(brst, breaking=X), norm)
    assert sol.unique and not any(c.relaxed for c in sol.conditions)
    return sol.functional()


def test_n1k_is_independent_of_the_declaration_order_and_of_the_ghost_names():
    """Open issue 7: the order-1 restoring solve with (N1k) of a model with two abelian factors is the same for both
    declaration orders of the factors (as a functional: the canonical densities of the two field tables differ only
    by an integration by parts in the mixed two-point class, whose canonical derivative position follows the field
    order, so the difference is checked with the certified zero test) and identical, canonical string for canonical
    string, with renamed ghost fields; with the former rule (first declared factor) the two declaration orders give
    different counterterms (negative control). (N2) has the transverse kinetic mixing of the two factors."""
    a, b = model_from_dict(two_u1(("X", "Y"))), model_from_dict(two_u1(("Y", "X")))
    assert list(a.factors) == ["X", "Y"] and list(b.factors) == ["Y", "X"]
    assert sorted(a.factors, key=lambda f: factor_priority(a, f)) == ["X", "Y"]
    assert sorted(b.factors, key=lambda f: factor_priority(b, f)) == ["X", "Y"]
    n2 = next(c for c in standard_normalisation(a).conditions if c.name == "N2")
    assert [part.leg_class for part in n2.parts] == [("X", "X"), ("Y", "Y"), ("X", "Y")]
    fa, fb = _restoring(a), _restoring(b)
    fb_in_a = LocalFunctional.integrate(Density.from_monomials(a.fields, fb.monomials()))
    assert is_zero(a, LocalFunctional.integrate(fa - fb_in_a))
    c = renamed(a)
    assert c.renaming == {"gh_X": "c_X", "gh_Y": "c_Y", "src_gh_X": "zeta_X", "src_gh_Y": "zeta_Y"}
    fc = _restoring(c)
    expr = fc.expr
    for old, new in c.renaming.items():
        expr = expr.replace(field_symbol(new), field_symbol(old))
    assert canonical(LocalFunctional.integrate(LocalFunctional(a.fields, expr))) == canonical(fa)
    oa, ob = _restoring(a, _old_rule(a)), _restoring(b, _old_rule(b))
    ob_in_a = LocalFunctional.integrate(Density.from_monomials(a.fields, ob.monomials()))
    assert not is_zero(a, LocalFunctional.integrate(oa - ob_in_a))


def test_ghost_names_are_looked_up_in_the_conditions():
    """(N3), (N4) and the antisymmetric ``(rhotilde, A, omega)`` vertex use the ghosts of the field table."""
    toy = renamed(model_from_dict(TOY_SU2))
    assert "gh_X" not in toy.fields and "c_X" in toy.fields
    assert antisymmetric_vertex(toy, "X").leg_class == tuple(sorted(("src_X", "X", "c_X"), key=toy.fields.order))
    conds = {c.name: c for c in standard_normalisation(toy).conditions}
    n3 = conds["N3"].parts[0]
    assert n3.predicate(toy, tuple(sorted(("src_X", "c_X"), key=toy.fields.order)))
    assert conds["N4"].predicate(toy, ("c_Y",)) and not conds["N4"].predicate(toy, ("c_X",))
