"""The flavour layer (stage D foundations): specifications with generations > 1, complex and matrix parameters,
flavour structures (hepkit_renorm.flavour), per-sample flavour data of the fingerprints, spurion rotations and the
gradings with matrix parameters (hepkit_renorm.parametric). Fast; the gates V1/V2 with three generations are in
test_flavour_gates.py."""

from __future__ import annotations

import copy
import tomllib
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
from symbolica import Expression

from hepkit_renorm import LocalFunctional, builtin_model, linalg, model_from_dict
from hepkit_renorm import tensors as tn
from hepkit_renorm.brst import BRST
from hepkit_renorm.fingerprint import Fingerprinter
from hepkit_renorm.flavour import (
    FIELD_RENORMALISATION,
    FlavourAlgebra,
    Structure,
    dagger,
    factorised_evaluation,
    field_renormalisation_words,
    flavour_role,
    rotated_samples,
    split_flavour,
)
from hepkit_renorm.functional import Density, Occurrence, standard_legs
from hepkit_renorm.parametric import ParameterSpace, reconstruct

MODELS = Path(__file__).parent.parent / "hepkit_renorm" / "models"
YU, YUD = ("y_u", False), ("y_u", True)
YD, YDD = ("y_d", False), ("y_d", True)
YE, YED = ("y_e", False), ("y_e", True)


def sm_doc() -> dict:
    return tomllib.loads((MODELS / "sm.toml").read_text())


@pytest.fixture(scope="module")
def sm3():
    return builtin_model("sm")


@pytest.fixture(scope="module")
def toy():
    return builtin_model("toy_flavour")


@pytest.fixture(scope="module")
def algebra(sm3):
    return FlavourAlgebra(sm3)


# ---------------------------------------------------------------------------------------------- specification
def test_three_family_specification(sm3):
    assert sm3.generations == 3
    assert sm3.flavoured_multiplets() == ["Q", "U", "D", "L", "E"]
    assert {n: (m.row, m.column) for n, m in sm3.flavour_matrices.items()} == {
        "y_u": ("Q", "U"),
        "y_d": ("Q", "D"),
        "y_e": ("L", "E"),
    }
    assert sm3.is_matrix("y_u") and not sm3.is_matrix("lambda") and not sm3.is_matrix("g")
    assert [s.space.key for s in sm3.fields["Q"].slots] == ["spinor", "fund:G", "fund:W", "flavour"]
    assert sm3.fields["src_Qbar"].slots[-1].space.kind == "flavour" and len(sm3.fields["H"].slots) == 1
    one = builtin_model("sm_one_family")
    assert one.flavour_matrices == {} and one.flavoured_multiplets() == []


@pytest.mark.parametrize(
    "mutate, error",
    [
        (lambda d: d["parameters"]["y_u"].update(flavour=False), ValueError),  # Yukawa of flavoured fermions
        (lambda d: d["fermions"]["U"].update(flavoured=False), NotImplementedError),  # a flavour vector
        (lambda d: d["scalars"]["H"].update(flavoured=True), NotImplementedError),  # three-index flavour tensor
        (
            lambda d: d["yukawa"].append({"coupling": "y_u", "fermion_bar": "Q", "scalar": "H", "fermion": "D"}),
            ValueError,
        ),  # y_u typed twice
        (lambda d: d["parameters"].update(y_x={"flavour": True}), ValueError),  # untyped matrix
        (lambda d: d["potential"].append({"coupling": "y_e", "bilinears": [["H", "H"]]}), ValueError),
    ],
)
def test_invalid_flavour_specifications_are_rejected(mutate, error):
    doc = copy.deepcopy(sm_doc())
    mutate(doc)
    with pytest.raises(error):
        model_from_dict(doc)


def test_flavour_roles(sm3):
    roles = {n: flavour_role(sm3, n) for n in ("Q", "Qbar", "src_Q", "src_Qbar", "E", "H", "Hdag", "G", "gh_B")}
    assert roles == {
        "Q": "end",
        "Qbar": "start",
        "src_Q": "start",
        "src_Qbar": "end",
        "E": "end",
        "H": None,
        "Hdag": None,
        "G": None,
        "gh_B": None,
    }


# ---------------------------------------------------------------------------------------------- words and structures
def test_words_traces_and_structures(algebra):
    assert algebra.words("Q", "U", 1) == [(YU,)]
    assert sorted(algebra.words("Q", "U", 3)) == sorted([(YU, YUD, YU), (YD, YDD, YU)])
    assert algebra.words("Q", "Q", 0) == [()] and algebra.words("Q", "U", 0) == []
    assert algebra.words("Q", "U", 2) == []  # typing: odd degree only
    assert algebra.traces(2) == [(YD, YDD), (YE, YED), (YU, YUD)]
    assert algebra.traces(4) == sorted([(YD, YDD, YD, YDD), (YD, YDD, YU, YUD), (YE, YED, YE, YED), (YU, YUD, YU, YUD)])
    yuk = algebra.structures(["Q"], ["U"], 3, max_traces=1)
    assert [str(s) for s in yuk] == [
        "[y_d y_d^dag y_u]_(0,0)",
        "[y_u]_(0,0) Tr(y_d y_d^dag)",
        "[y_u]_(0,0) Tr(y_e y_e^dag)",
        "[y_u]_(0,0) Tr(y_u y_u^dag)",
        "[y_u y_u^dag y_u]_(0,0)",
    ]
    assert len(algebra.structures(["Q"], ["U"], 3, max_traces=0)) == 2
    two = algebra.structures(["Q", "U"], ["Q", "U"], 2, max_traces=0)  # two pairings
    assert Structure(((0, (YU,), 1), (1, (YUD,), 0))) in two
    assert Structure(((0, (YU, YUD), 0), (1, (), 1))) in two
    assert dagger((YU, YUD, YD)) == (YDD, YU, YUD)
    st = Structure(((0, (YU, YUD, YD), 0),), ((YE, YED),))
    assert st.conjugate() == Structure(((0, (YDD, YU, YUD), 0),), ((YE, YED),))
    assert st.conjugate().conjugate() == st and st.degree == 5


def test_structure_expression_round_trip(sm3, algebra):
    a, b, c, d = (tn.flav(k) for k in (1, 2, 3, 4))
    for st in algebra.structures(["Q", "U"], ["Q", "U"], 4, max_traces=1) + algebra.structures(["Q"], ["D"], 3, 1):
        n = len(st.chains)
        starts, ends = [a, b][:n], [c, d][:n]
        expr = algebra.expression(st, starts, ends)
        assert algebra.structure(expr.expand(), starts, ends) == (st, 0)
    y = sm3.param("y_u")
    assert algebra.structure(y(a, b) * y(c, b).conj(), [a], [c]) == (Structure(((0, (YU, YUD), 0),)), 0)
    assert algebra.structure(tn.delta(a, c) * tn.delta(b, b), [a], [c]) == (Structure(((0, (), 0),)), 1)
    with pytest.raises(ValueError):
        algebra.structure(y(b, a), [a], [b])  # start label on a column index


def test_split_flavour_of_the_action(sm3, algebra):
    """Every vertex function of S_0 factorises into a flavour structure and a flavour-free rest: Yukawa classes
    carry one letter (the matrix or its conjugate), every other class the identity."""
    S0 = BRST(sm3).action
    simp = sm3.simplifier()
    words = {}
    for cls in S0.leg_classes():
        legs = standard_legs(sm3.fields, cls)
        starts = [leg.labels[-1] for leg in legs if flavour_role(sm3, leg.field) == "start"]
        ends = [leg.labels[-1] for leg in legs if flavour_role(sm3, leg.field) == "end"]
        found = set()
        for flav, rest in split_flavour(S0.vertex_function(legs, simp)):
            assert not any(tn.label_space(lab) == "flavour" for lab in tn.labels_in(rest))
            found.add(algebra.structure(flav, starts, ends))
        words[cls] = found
    yukawa = {c: w for c, w in words.items() if any(st.degree for st, _ in w)}
    assert {c: {str(st) for st, _ in w} for c, w in yukawa.items()} == {
        ("Q", "Ubar", "H"): {"[y_u^dag]_(0,0)"},
        ("Qbar", "U", "Hdag"): {"[y_u]_(0,0)"},
        ("Q", "Dbar", "Hdag"): {"[y_d^dag]_(0,0)"},
        ("Qbar", "D", "H"): {"[y_d]_(0,0)"},
        ("L", "Ebar", "Hdag"): {"[y_e^dag]_(0,0)"},
        ("Lbar", "E", "H"): {"[y_e]_(0,0)"},
    }
    assert all(loops == 0 for w in words.values() for _, loops in w)


def test_field_renormalisation_words(algebra):
    assert FIELD_RENORMALISATION == "hermitian"
    zq = field_renormalisation_words(algebra, "Q", 2, max_traces=1)
    assert sorted((str(s), k) for s, k in zq) == [
        ("[1]_(0,0) Tr(y_d y_d^dag)", 1),
        ("[1]_(0,0) Tr(y_e y_e^dag)", 1),
        ("[1]_(0,0) Tr(y_u y_u^dag)", 1),
        ("[y_d y_d^dag]_(0,0)", 1),
        ("[y_u y_u^dag]_(0,0)", 1),
    ]
    z4 = field_renormalisation_words(algebra, "Q", 4, max_traces=0)
    w = Structure(((0, (YU, YUD, YD, YDD), 0),))
    kinds = sorted(k for st, k in z4 if st in (w, w.conjugate()))
    assert kinds == [-1, 1] and len(z4) == 4  # W != W^dagger: both hermitian combinations, once per pair


# ---------------------------------------------------------------------------------------------- fingerprints
def test_flavour_samples(sm3):
    fp = Fingerprinter(sm3)
    smp = fp.samples(("Q", "Ubar", "H"), 4)
    assert sorted(smp.parameters) == sorted(fp.per_sample_matrices) and len(smp.parameters) == 6
    assert all(v.shape == (4, 3, 3) for v in smp.parameters.values())
    again = Fingerprinter(sm3, dimension=6).samples(("Q", "Ubar", "H"), 2)
    assert all(np.array_equal(again.parameters[k], v[:2]) for k, v in smp.parameters.items())  # D-independent
    assert smp.flavours[2] is None and smp.flavours[0].shape == (4, 3)
    rest, phi = smp.factor(0, fp.field.p)
    assert rest.shape == (4, 4, 3, 2)  # Q: spinor, colour, weak isospin
    rebuilt = (rest.astype(object)[..., None] * phi.astype(object)[:, None, None, None, :]) % fp.field.p
    assert np.array_equal(rebuilt, smp.polarisations[0])
    fixed = Fingerprinter(sm3, values={"y_u": np.eye(3, dtype=np.int64)})
    assert "hepkit_renorm_cparam::y_u" not in fixed.per_sample_matrices
    S0 = BRST(sm3).action
    bare = Fingerprinter(sm3).samples(("Qbar", "U", "Hdag"), 2)
    from dataclasses import replace

    with pytest.raises(KeyError, match="carry no values"):
        fp.functional(S0, replace(bare, parameters={}))


def test_one_generation_samples_are_unchanged(field):
    """With one generation nothing flavour-specific exists: no matrices, no flavour factors."""
    sm1 = builtin_model("sm_one_family")
    smp = Fingerprinter(sm1).samples(("Qbar", "U", "Hdag"), 3)
    assert smp.parameters == {} and smp.flavours == ()


def flavour_functional(model, multiplet: str, expr) -> LocalFunctional:
    """int fbar_i gamma^mu d_mu f_j T_ij for a flavour tensor ``expr`` in flav(1) (fbar) and flav(2) (f)."""
    labels = list(model.slot_labels(multiplet))
    bar = list(labels)
    s, t = tn.fresh(tn.SPINOR), tn.fresh(tn.SPINOR)
    bar[0], labels[0] = s, t
    bar[-1], labels[-1] = tn.flav(1), tn.flav(2)
    mu = tn.fresh(tn.LORENTZ)
    return LocalFunctional.integrate(
        Density.monomial(
            model.fields,
            tn.I * tn.gamma(mu, s, t) * expr,
            Occurrence(f"{multiplet}bar", tuple(bar)),
            Occurrence(multiplet, tuple(labels), (mu,)),
        )
    )


def rank_of(model, structures, fp, n=12):
    """Rank of the kinetic-type functionals with the given flavour structures (one start, one end label)."""
    alg = FlavourAlgebra(model)
    fs = [
        flavour_functional(model, "L" if "L" in model.fermions else "Q", alg.expression(st, [tn.flav(1)], [tn.flav(2)]))
        for st in structures
    ]
    m = fp.matrix(fs, samples_per_class=n)
    return linalg.rank(m.values, fp.field)


def test_flavour_matrices_are_sample_data(toy, sm3):
    """Ranks over the rationals: Tr(y y^dag) y y^dag and y y^dag are independent although proportional at any one
    value of y; Cayley-Hamilton of 2 x 2 matrices is found as a relation (rank 3 of 4 words of degree four with two
    generations, rank 4 with three)."""
    alg = FlavourAlgebra(toy)
    a, ad = ("y_a", False), ("y_a", True)
    pair = [Structure(((0, (a, ad), 0),)), Structure(((0, (a, ad), 0),), ((a, ad),))]
    assert rank_of(toy, pair, Fingerprinter(toy)) == 2
    const = Fingerprinter(toy, values={"y_a": [[1, 2], [3, 5]], "conj:y_a": [[2, 7], [1, 1]]})
    assert rank_of(toy, pair, const) == 1  # one fixed matrix: proportional
    ch = [
        Structure(((0, (a, ad, a, ad), 0),)),
        Structure(((0, (a, ad), 0),), ((a, ad),)),
        Structure(((0, (), 0),), ((a, ad, a, ad),)),
        Structure(((0, (), 0),), ((a, ad), (a, ad))),
    ]
    assert all(st in alg.structures(["L"], ["L"], 4, max_traces=2) for st in ch)
    assert rank_of(toy, ch, Fingerprinter(toy)) == 3
    u, ud = YU, YUD
    ch3 = [
        Structure(((0, (u, ud, u, ud), 0),)),
        Structure(((0, (u, ud), 0),), ((u, ud),)),
        Structure(((0, (), 0),), ((u, ud, u, ud),)),
        Structure(((0, (), 0),), ((u, ud), (u, ud))),
    ]
    assert rank_of(sm3, ch3, Fingerprinter(sm3)) == 4


def test_spurion_rotations(toy):
    """S_0 and Delta_1 are invariant under GL(2) rotations of every flavoured multiplet with the matrices
    transformed as spurions; rotating the fields alone changes the Yukawa vertices."""
    brst = BRST(toy)
    fp = Fingerprinter(toy)
    rng = np.random.default_rng(3)
    rots = {f: rng.integers(1, fp.field.p, size=(2, 2)) for f in toy.flavoured_multiplets()}
    for F in (brst.action, brst.breaking):
        for cls in F.leg_classes():
            smp = fp.samples(cls, 2)
            assert np.array_equal(fp.functional(F, smp), fp.functional(F, rotated_samples(fp, smp, rots))), cls
    smp = fp.samples(("Lbar", "A", "phi"), 2)
    rot = rotated_samples(fp, smp, rots)
    from dataclasses import replace

    fields_only = replace(rot, parameters=smp.parameters)
    assert not np.array_equal(fp.functional(brst.action, smp), fp.functional(brst.action, fields_only))


# ---------------------------------------------------------------------------------------------- gradings
def test_gradings_with_matrix_parameters(sm3):
    S0 = BRST(sm3).action
    space = ParameterSpace(sm3, S0, {"xi": 1})
    assert space.names == ("g_s", "g", "gp", "m2", "lambda") and space.matrices == ("y_u", "y_d", "y_e")
    assert space.matrix_weights == {"y_u": 1, "y_d": 1, "y_e": 1}
    assert space.matrix_dimensions == {"y_u": 0, "y_d": 0, "y_e": 0}
    alg = FlavourAlgebra(sm3)
    for st, grade in ((Structure(((0, (YU, YUD), 0),)), 2), (Structure(((0, (), 0),)), 0)):
        F = flavour_functional(sm3, "Q", alg.expression(st, [tn.flav(1)], [tn.flav(2)]))
        assert space.grade(F) == (grade, 0)  # n = 2: grade = degree
    with pytest.raises(ValueError, match="cannot be fixed"):
        ParameterSpace(sm3, S0, {"y_u": 1})


def test_complex_scalar_parameters_are_two_variables():
    """generations = 1 with complex Yukawas: y and conj(y) are independent variables of the reconstruction."""
    doc = sm_doc()
    doc["generations"] = 1
    m = model_from_dict(doc)
    space = ParameterSpace(m, BRST(m).action, {"xi": 1})
    assert space.names == ("g_s", "g", "gp", "m2", "lambda", "y_u", "conj:y_u", "y_d", "conj:y_d", "y_e", "conj:y_e")
    assert dict(zip(space.names, space.weights))["conj:y_d"] == 1
    assert space.symbols[6] == m.param("y_u").conj()
    k = space.names.index

    def prepare(field, i_sign):
        i = field.i if i_sign == 1 else field.p - field.i

        def evaluate(pt):
            x = [int(v) for v in pt]
            return np.array([(x[k("y_u")] * x[k("conj:y_u")] * 3 + i * x[k("y_d")] ** 2) % field.p])

        return evaluate

    poly = reconstruct(prepare, [space.support(2, 0)], space, complex_values=True)[0]
    e = [0] * len(space.names)
    uu, dd = list(e), list(e)
    uu[5] = uu[6] = 1
    dd[7] = 2
    assert poly == {tuple(uu): (Fraction(3), Fraction(0)), tuple(dd): (Fraction(0), Fraction(1))}
    conj = space.conjugate(poly)
    dd_c = list(e)
    dd_c[8] = 2
    assert conj == {tuple(uu): (Fraction(3), Fraction(0)), tuple(dd_c): (Fraction(0), Fraction(-1))}
    assert (
        space.expression(poly)
        == (3 * m.param("y_u") * m.param("y_u").conj() + Expression.I * m.param("y_d") ** 2).expand()
    )
    point = {n: 1 for n in space.names if not n.startswith("conj:")} | {"xi": 1, "y_e": 2}
    fixed = ParameterSpace(m, BRST(m).action, point)  # a computation at one point
    assert fixed.names == () and fixed.values(())["conj:y_e"] == 2 and fixed.values(())["y_e"] == 2


@pytest.mark.parametrize("dimension", [4, 6])
def test_factorised_evaluation_equals_the_direct_one(sm3, dimension):
    """The flavour-blind path (flavour structure on the flavour vectors and matrices times the rest on the
    flavour-free polarisations) reproduces the direct fingerprint of every class of S_0 and Delta_1."""
    brst = BRST(sm3)
    fp = Fingerprinter(sm3, dimension=dimension)
    for F in (brst.action, brst.breaking):
        for cls in F.leg_classes():
            smp = fp.samples(cls, 2)
            expr = F.vertex_function(list(smp.legs), None, momentum_conservation=False)
            assert np.array_equal(factorised_evaluation(fp, expr, smp), fp.evaluate(expr, smp)), cls
