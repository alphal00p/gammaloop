"""The algebraic end of the recipe with flavour (matching, st_solve, orders) on the two-generation toy
(models/toy_flavour.toml): field and parameter directions with matrix structures, the singular counterterm and its
renormalisation constants as flavour tensors, the breaking, the restoring counterterm with the flavour-covariant
normalisation, spurion covariance of every result and the store entries.

Golden data: ``tests/data/toy_flavour_order_data.json.gz``, the matched loop data ``C`` (poles) and ``X_1`` of a
driver run of the toy (origin in ``tests/data/README.md``); the tests run the algebra on them (fast). The
Standard-Model gates (three families, literature beta functions) are in ``test_solve_flavour_sm.py`` (slow).
"""

import gzip
import json
from fractions import Fraction

import numpy as np
import pytest
from conftest import DATA
from symbolica import Expression

from hepkit_renorm import LocalFunctional, builtin_model
from hepkit_renorm.baction import charge_deformation, spurion_charges
from hepkit_renorm.brst import BRST
from hepkit_renorm.fingerprint import Fingerprinter, is_zero
from hepkit_renorm.flavour import Structure, rotated_samples
from hepkit_renorm.matching import (
    Direction,
    FunctionalData,
    OrderContext,
    anomalous_dimensions,
    beta_functions,
    constant_matrices,
    field_directions,
    match_breaking,
    match_singular,
    parameter_directions,
)
from hepkit_renorm.orders import OrderResult, order_entries
from hepkit_renorm.st_solve import solve_restoring

pytestmark = pytest.mark.requires_licence


@pytest.fixture(scope="module")
def toy():
    return builtin_model("toy_flavour")


@pytest.fixture(scope="module")
def brst(toy):
    return BRST(toy)


@pytest.fixture(scope="module")
def ctx(toy, brst):
    return OrderContext(toy, brst=brst)


@pytest.fixture(scope="module")
def data(toy):
    doc = json.loads(gzip.decompress((DATA / "toy_flavour_order_data.json.gz").read_bytes()))["orders"][0]
    return {k: LocalFunctional(toy.fields, Expression.parse(doc[k]), _canonical=True) for k in ("C", "X")}


@pytest.fixture(scope="module")
def singular(ctx, brst, data):
    return match_singular(ctx, FunctionalData(brst, counterterm=data["C"]))


@pytest.fixture(scope="module")
def restoring(ctx, brst, data):
    return solve_restoring(ctx, FunctionalData(brst, breaking=data["X"]))


def _covariant(model, functional, seed=3):
    """The fingerprints of ``functional`` on random spurion rotations of the samples equal the original ones in
    every class with external legs (DESIGN sec. 12), and some class is non-zero."""
    fp = Fingerprinter(model, seed=seed)
    rng = np.random.default_rng(seed)
    p = fp.field.p
    rot = {m: rng.integers(1, p, size=(model.generations,) * 2) for m in model.flavoured_multiplets()}
    nonzero = False
    for cls in functional.leg_classes():
        if any(model.fields[n].kind in ("auxiliary", "antighost") for n in cls):
            continue
        smp = fp.samples(list(cls), 3, salt=5)
        a = fp.functional(functional, smp) % p
        b = fp.functional(functional, rotated_samples(fp, smp, rot)) % p
        if not np.array_equal(a, b):
            return False
        nonzero |= bool(np.any(a))
    return nonzero


# ---------------------------------------------------------------------------------------------- directions
def test_directions_with_matrix_structures(toy, brst):
    """Hermitian field-renormalisation matrices per flavoured multiplet, trace copies of the others, two real
    directions per Yukawa structure: all hermitian, b-closed and independent (54 = the toy's N1 part 45 + the
    gauge-field, ghost and gauge-coupling directions with their trace copies 9)."""
    dirs = field_directions(toy, brst.action) + parameter_directions(toy, brst.action)
    by = {}
    for d in dirs:
        by.setdefault(d.constant, []).append(d)
    assert {k: len(v) for k, v in by.items()} == {
        "Z[X]": 3,
        "Z[gh_X]": 3,
        "Z[L]": 5,
        "Z[A]": 4,
        "Z[B]": 4,
        "Z[phi]": 3,
        "d[e]": 3,
        "d[m2]": 3,
        "d[lambda]": 6,
        "d[y_a]": 10,
        "d[y_b]": 10,
    }
    assert [str(d.structure) for d in by["Z[L]"]] == [
        "[1]_(0,0)",
        "[1]_(0,0) Tr(y_a y_a^dag)",
        "[1]_(0,0) Tr(y_b y_b^dag)",
        "[y_a y_a^dag]_(0,0)",
        "[y_b y_b^dag]_(0,0)",
    ]
    assert {(str(d.structure), d.part) for d in by["d[y_a]"]} >= {
        ("[y_b y_b^dag y_a]_(0,0)", 1),
        ("[y_b y_b^dag y_a]_(0,0)", -1),
    }
    for d in dirs:
        f = d.functional
        assert is_zero(toy, LocalFunctional.integrate(f - f.conjugate()), dimensions=(4,)), d.name
        assert is_zero(toy, LocalFunctional.integrate(brst.b(f)), dimensions=(4,)), d.name
    ctx = OrderContext(toy, brst=brst)
    fp = Fingerprinter(toy)
    blocks = ctx.blocks(fp, list(ctx.Q.layout), salt=17)
    m = ctx.rows(fp, [d.functional for d in dirs], blocks).at(np.zeros(len(ctx.space), dtype=np.int64))
    from hepkit_renorm import linalg

    assert linalg.rank(m, fp.field) == len(dirs) == 54


def test_complex_scalar_parameter_directions():
    """With one generation a complex Yukawa is a complex scalar: ``y dS_0/dy + h.c.`` and ``i y dS_0/dy + h.c.``
    (``delta y = (a + i b) y``), hermitian and b-closed; ``constant_matrices`` puts them under the key ``y``."""
    from dataclasses import replace

    toy1 = replace(builtin_model("toy_flavour"), generations=1)
    brst = BRST(toy1)
    dirs = [d for d in parameter_directions(toy1, brst.action) if d.constant == "d[y_a]"]
    assert [d.name for d in dirs] == ["d[y_a]{y_a}", "d[y_a]{i y_a}"]
    for d in dirs:
        assert is_zero(toy1, LocalFunctional.integrate(d.functional - d.functional.conjugate()), dimensions=(4,))
        assert is_zero(toy1, LocalFunctional.integrate(brst.b(d.functional)), dimensions=(4,))
    out = constant_matrices(dirs, {"d[y_a]{y_a}": {(1,): Fraction(2)}, "d[y_a]{i y_a}": {(1,): Fraction(3)}})
    assert out == {"d[y_a]": {"y_a": {(1,): (Fraction(2), Fraction(3))}}}


def test_constant_matrices_of_hermitian_pairs(toy):
    """``Z_f = sum z_k M_k``: ``(W + W^dag)/2`` and ``i (W - W^dag)/2`` give ``W`` and ``W^dag`` with complex
    conjugate coefficients (a hermitian matrix); parameter directions ``a T + i b T``."""
    w = Structure(((0, (("y_a", False), ("y_b", True)), 0),))  # a word that is not self-conjugate (typing aside)
    dummy = LocalFunctional(toy.fields)
    dirs = [
        Direction("Z[L]{W}", "field", dummy, (), "Z[L]", w, 1),
        Direction("Z[L]{i W}", "field", dummy, (), "Z[L]", w, -1),
        Direction("d[y_a]{T}", "parameter", dummy, (), "d[y_a]", w, 1),
        Direction("d[y_a]{i T}", "parameter", dummy, (), "d[y_a]", w, -1),
    ]
    one = {(): Fraction(1)}
    out = constant_matrices(
        dirs,
        {
            "Z[L]{W}": {(): Fraction(4)},
            "Z[L]{i W}": {(): Fraction(6)},
            "d[y_a]{T}": one,
            "d[y_a]{i T}": {(): Fraction(-1)},
        },
    )
    assert out["Z[L]"] == {
        str(w): {(): (Fraction(2), Fraction(3))},
        str(w.conjugate()): {(): (Fraction(2), Fraction(-3))},
    }
    assert out["d[y_a]"] == {str(w): {(): (Fraction(1), Fraction(-1))}}


# ---------------------------------------------------------------------------------------------- deltaS
def test_singular_counterterm_and_constants(ctx, singular, data):
    """The toy's poles: in the span of the singular basis, the four-dimensional limit b-closed and spanned by the
    directions; constants as flavour tensors (golden values of the toy run, checked by hand against the general
    one-loop structure: gamma_L = (y_a y_a^dag + y_b y_b^dag)/2, gamma_phi = Tr(y_a y_a^dag + y_b y_b^dag),
    beta_e = 3 e^3, beta_lambda = 20 lambda^2 + ...)."""
    assert singular.closure_rank == 69 and not singular.unmatched_directions
    e, lam, m2 = (ctx.model.param(n) for n in ("e", "lambda", "m2"))
    mats = {k: {w: ctx.space.expression(p) for w, p in v.items()} for k, v in singular.matrices().items()}
    assert mats["Z[X]"] == {"1": (-3 * e**2).expand()}
    assert mats["Z[L]"] == {
        "[y_a y_a^dag]_(0,0)": Expression.num(-1) / 2,
        "[y_b y_b^dag]_(0,0)": Expression.num(-1) / 2,
    }
    assert mats["Z[phi]"] == {
        "1": (2 * e**2).expand(),
        "Tr(y_a y_a^dag)": Expression.num(-1),
        "Tr(y_b y_b^dag)": Expression.num(-1),
    }
    assert mats["d[y_a]"] == {
        "[y_a]_(0,0)": (Expression.num(-3) / 2 * e**2).expand(),
        "[y_a]_(0,0) Tr(y_a y_a^dag)": Expression.num(1) / 2,
        "[y_a]_(0,0) Tr(y_b y_b^dag)": Expression.num(1) / 2,
        "[y_a y_a^dag y_a]_(0,0)": Expression.num(1) / 2,
        "[y_b y_b^dag y_a]_(0,0)": Expression.num(5) / 4,
    }
    beta = {k: {w: ctx.space.expression(p) for w, p in v.items()} for k, v in beta_functions(singular).items()}
    assert beta["e"] == {"1": (3 * e**3).expand()}
    assert beta["lambda"]["1"] == (20 * lam**2 - 12 * e**2 * lam + 6 * e**4).expand()
    assert beta["lambda"]["Tr(y_a y_a^dag y_b y_b^dag)"] == Expression.num(-4)
    assert beta["m2"]["Tr(y_a y_a^dag)"] == (2 * m2).expand()
    gamma = anomalous_dimensions(singular)
    assert set(gamma["L"]) == {"[y_a y_a^dag]_(0,0)", "[y_b y_b^dag]_(0,0)"}
    # the field-renormalisation matrices are hermitian: real coefficients on self-conjugate structures here
    assert all(not isinstance(c, tuple) for p in singular.matrices()["Z[A]"].values() for c in p.values())
    # deltaS and its four-dimensional limit are spurion covariant
    assert _covariant(ctx.model, singular.four_dimensional_functional())


# ---------------------------------------------------------------------------------------------- X and DeltaS
def test_breaking_closed_and_covariant(ctx, brst, data):
    res = match_breaking(ctx, FunctionalData(brst, breaking=data["X"]))
    assert res.closed and not res.anomaly.anomalous
    assert _covariant(ctx.model, data["X"])


def test_restoring_unique_and_covariant(ctx, brst, data, restoring):
    """Uniqueness as a rank statement: the 57 closed directions (the hand count of DESIGN sec. 9) are all removed
    by (N1)-(N4) without relaxation; b DeltaS = -X; DeltaS is covariant and has the toy run's coefficients."""
    assert restoring.unique and restoring.closed == 57
    assert [(c.name, c.fixed, c.relaxed) for c in restoring.conditions] == [
        ("N1", 45, False),
        ("N2", 3, False),
        ("N3", 3, False),
        ("N4", 6, False),
    ]
    assert sum(c.fixed for c in restoring.conditions) + restoring.kernel == restoring.closed
    ds = restoring.functional()
    assert is_zero(ctx.model, LocalFunctional.integrate(brst.b(ds) + data["X"]), dimensions=(4,))
    assert _covariant(ctx.model, ds)
    e = ctx.model.param("e")
    nz = {k: ctx.space.expression(v) for k, v in restoring.nonzero().items()}
    assert nz["Q41[X L Lbar]{[y_a y_a^dag]_(0,0)}"] == e / 2
    assert nz["Q54[X phi phidag]{Tr(y_a y_a^dag)}"] == (Expression.num(-2) / 3 * e).expand()
    assert len(nz) == 10


def test_flavour_symmetries_are_fixed_by_the_abelian_ghost_condition(ctx, brst, restoring):
    """The polynomial spurion charges (fermion numbers with charge matrices) are closed directions of the basis;
    every one has a component on an abelian-ghost monomial, so (N4) removes it: the flavour symmetries do not spoil
    uniqueness."""
    toy = ctx.model
    Q = ctx.Q
    fp = Fingerprinter(toy)
    abelian = {f"gh_{f}" for f, fac in toy.factors.items() if fac.abelian}
    ghost = [k for k, el in enumerate(Q.elements) if any(abelian & set(c) for c in el.classes)]
    charges = spurion_charges(toy)
    assert charges
    for q in charges:
        deform = charge_deformation(toy, "X", q, brst)
        assert is_zero(toy, LocalFunctional.integrate(brst.b(deform)), dimensions=(4,))
        coords = Q.coordinates([deform], fp)[0]
        assert np.any(coords[ghost] % fp.field.p), q


def test_order_entries(ctx, brst, singular, restoring):
    """The store entries of order 1 with flavour: the counterterms carry the matrix structures."""
    entries = {e.name: e for e in order_entries(OrderResult(1, singular, restoring))}
    assert set(entries) >= {"deltaS1", "DeltaS1", "bd_DeltaS1"}
    text = entries["DeltaS1"].laurent[0].expr.to_canonical_string()
    assert "y_a" in text and "y_b" in text


def test_diagonal_reduction_helper_on_the_tree_action(sm):
    """``flavour_reduction.compare`` (used by the three-family gate of ``DeltaS``): the three-family ``S_0`` on
    diagonal Yukawa matrices equals the one-family ``S_0`` per family on every class with fermion legs; a wrong
    one-family Yukawa coupling is detected in its classes."""
    from flavour_reduction import compare

    sm3 = builtin_model("sm")
    s3, s1 = BRST(sm3).action, BRST(sm).action
    classes = [c for c in s3.leg_classes() if any(sm3.fields[n].kind in ("fermion", "fermion_bar") for n in c)]
    scalars = {"g_s": 2, "g": 3, "gp": 5, "lambda": 7, "m2": 11, "xi": 1}
    fams = [{"y_u": 3, "y_d": 5, "y_e": 7}, {"y_u": 11, "y_d": 13, "y_e": 17}, {"y_u": 19, "y_d": 23, "y_e": 29}]
    assert compare(sm, sm3, s1, s3, classes, scalars, fams) == []
    yu = sm.param("y_u")
    wrong = LocalFunctional.integrate(s1.map_coefficients(lambda c: c.replace(yu, 2 * yu).expand()))
    assert compare(sm, sm3, wrong, s3, classes, scalars, fams) == [("Q", "Ubar", "H"), ("Qbar", "U", "Hdag")]


def test_literature_dictionary_at_one_family(golden_counterterms):
    """The general one-loop formulas with the dictionary of ``literature_rge`` reproduce the report's beta functions
    at one family (the dictionary is verified before it is used for three families)."""
    import random

    from literature_rge import P, sm_one_loop

    report = golden_counterterms["delta_S"]["beta_functions"]["beta_times_16pi2"]
    rng = random.Random(3)
    for _ in range(2):
        v = {k: rng.randrange(2, 1000) for k in ("g_s", "g", "gp", "lambda", "m2", "y_u", "y_d", "y_e")}
        env = {k.replace("lambda", "lam"): Fraction(x) for k, x in v.items()}
        y = {k: np.array([[v[k]]], dtype=object) for k in ("y_u", "y_d", "y_e")}
        lit = sm_one_loop(1, y, y, v["g_s"], v["g"], v["gp"], v["lambda"], v["m2"])
        assert lit["tensor_consistent"]
        for key, text in report.items():
            name = key.replace("g'", "gp").replace("m^2", "m2")
            want = eval(text.replace("^", "**").replace("lambda", "lam"), {}, env)
            got = lit["conj:" + name][0, 0] if name.startswith("y_") else lit[name]
            assert int(got) % P == want.numerator % P * pow(want.denominator, P - 2, P) % P, name


def test_literature_matrix_beta_functions_of_the_design_note():
    """The three-family matrix beta functions stated in DESIGN.md sec. 11 equal the general formulas (exact, random
    independent matrices and conjugates)."""
    from literature_rge import P, frac, mm, sm_one_loop

    rng = np.random.default_rng(5)
    nf = 3
    y = {k: rng.integers(1, 1000, size=(nf, nf)).astype(object) for k in ("y_u", "y_d", "y_e")}
    yb = {k: rng.integers(1, 1000, size=(nf, nf)).astype(object) for k in ("y_u", "y_d", "y_e")}
    gs, g, gp, lam, m2 = 3, 5, 7, 11, 13
    lit = sm_one_loop(nf, y, yb, gs, g, gp, lam, m2)
    # conj(beta_y) is the formula with y -> conj(y), y^dag -> y^T
    u, ud, d, dd, e, ed = yb["y_u"], y["y_u"].T, yb["y_d"], y["y_d"].T, yb["y_e"], y["y_e"].T
    y2 = (3 * np.trace(mm(u, ud)) + 3 * np.trace(mm(d, dd)) + np.trace(mm(e, ed))) % P
    bu = (
        frac(3, 2) * mm((mm(u, ud) - mm(d, dd)) % P, u)
        + y2 * u
        - (8 * gs**2 + frac(9, 4) * g**2 + frac(17, 12) * gp**2) * u
    )
    bd = (
        frac(3, 2) * mm((mm(d, dd) - mm(u, ud)) % P, d)
        + y2 * d
        - (8 * gs**2 + frac(9, 4) * g**2 + frac(5, 12) * gp**2) * d
    )
    be = frac(3, 2) * mm(e, ed, e) + y2 * e - (frac(9, 4) * g**2 + frac(15, 4) * gp**2) * e
    t4 = (3 * np.trace(mm(u, ud, u, ud)) + 3 * np.trace(mm(d, dd, d, dd)) + np.trace(mm(e, ed, e, ed))) % P
    bl = (
        24 * lam**2
        + 4 * lam * y2
        - 2 * t4
        - 3 * lam * (3 * g**2 + gp**2)
        + frac(3, 8) * (2 * g**4 + (g**2 + gp**2) ** 2)
    )
    bm = m2 * (12 * lam + 2 * y2 - frac(9, 2) * g**2 - frac(3, 2) * gp**2)
    for ours, name in ((bu, "conj:y_u"), (bd, "conj:y_d"), (be, "conj:y_e")):
        assert not np.any((ours - lit[name]) % P), name
    assert (bl - lit["lambda"]) % P == 0 and (bm - lit["m2"]) % P == 0
    assert lit["g_s"] == (-(gs**3) * (11 - frac(4, 3) * nf)) % P
    assert lit["g"] == (-(g**3) * (frac(22, 3) - frac(4, 3) * nf - frac(1, 6))) % P
    assert lit["gp"] == (gp**3 * (frac(20, 9) * nf + frac(1, 6))) % P
