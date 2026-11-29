"""Stage D gates of the foundations with three generations (models/sm.toml) and the two-generation toy
(models/toy_flavour.toml):

* V1, Feynman rules of S_0 with matrix Yukawas: every rule equals the one-family rule times the flavour identity
  once the matrices are replaced by the one-family couplings; the Yukawa vertices and their conjugates equal the
  hand-written ``-y(i, j) PR`` and ``conj(y(i, j)) PL`` with the first index on the doublet; on explicit (diagonal
  and general) matrices every flavour component equals the one-family rule at the corresponding coupling;
* S_0 hermitian; V2: ST(S_0) = Delta_1 exactly, Delta_1 evanescent and equal to the one-family Delta_1 times the
  flavour identity, b_d and b defined with b^2 = 0 in four dimensions on every field and source;
* the anomaly tensor is N_f times the one-family one; S_0 and Delta_1 are spurion covariant;
* regression: models/sm.toml with one generation and real Yukawas gives exactly the S_0 and Delta_1 of
  models/sm_one_family.toml.
"""

from __future__ import annotations

import tomllib
from pathlib import Path

import numpy as np
import pytest
from symbolica import AtomType, Expression, S

from hepkit_renorm import LocalFunctional, builtin_model, model_from_dict
from hepkit_renorm import tensors as tn
from hepkit_renorm.brst import BRST, paired, vanishes
from hepkit_renorm.fingerprint import Fingerprinter, is_zero
from hepkit_renorm.flavour import FlavourAlgebra, flavour_role, rotated_samples, split_flavour
from hepkit_renorm.functional import standard_legs
from hepkit_renorm.rules import propagators, tree_rules

MODELS = Path(__file__).parent.parent / "hepkit_renorm" / "models"
YUKAWA_CLASSES = {
    # class: (matrix, conjugated, (doublet leg, singlet leg), projector, spinor order, contraction of the doublets)
    ("Qbar", "U", "Hdag"): ("y_u", False, (0, 1), tn.PR, (0, 1), "epsf"),
    ("Q", "Ubar", "H"): ("y_u", True, (0, 1), tn.PL, (1, 0), "epsf"),
    ("Qbar", "D", "H"): ("y_d", False, (0, 1), tn.PR, (0, 1), "delta"),
    ("Q", "Dbar", "Hdag"): ("y_d", True, (0, 1), tn.PL, (1, 0), "delta"),
    ("Lbar", "E", "H"): ("y_e", False, (0, 1), tn.PR, (0, 1), "delta"),
    ("L", "Ebar", "Hdag"): ("y_e", True, (0, 1), tn.PL, (1, 0), "delta"),
}


@pytest.fixture(scope="module")
def sm3():
    return builtin_model("sm")


@pytest.fixture(scope="module")
def sm1():
    return builtin_model("sm_one_family")


@pytest.fixture(scope="module")
def brst3(sm3):
    return BRST(sm3)


@pytest.fixture(scope="module")
def brst1(sm1):
    return BRST(sm1)


def zero(model, functional) -> bool:
    return vanishes(model, LocalFunctional.integrate(functional))


def to_one_family(sm3, sm1, flavour_free_value: Expression, flavour: Expression) -> Expression:
    """A three-generation vertex term with its flavour factor replaced by the one-family couplings: each letter
    ``y`` or ``conj(y)`` becomes the (real) one-family ``y``; flavour deltas become 1."""
    out = flavour_free_value
    for fa in list(flavour) if flavour.get_type() == AtomType.Mul else [flavour]:
        base, n = fa, 1
        if fa.get_type() == AtomType.Pow:
            base, ex = list(fa)
            n = int(ex.to_canonical_string())
        if base.get_type() == AtomType.Num:
            continue
        if base.get_name() == "symbolica::conj":
            base = next(iter(base))
        if base.get_name() == tn.delta.get_name():
            continue
        name = base.get_name().split("::")[-1]
        out = out * sm1.param(name) ** n
    return out


def map_parameters(sm3, sm1, expr: Expression) -> Expression:
    """Scalar parameters of the three-generation model replaced by those of the one-family model (same names)."""
    for name in list(sm3.parameters) + [f.coupling for f in sm3.factors.values()]:
        if not sm3.is_matrix(name):
            expr = expr.replace(sm3.param(name), sm1.param(name))
    return expr


# ---------------------------------------------------------------------------------------------- V1
def test_v1_rules_are_the_one_family_rules_times_the_flavour_identity(sm3, sm1, brst3, brst1):
    rules3 = tree_rules(brst3.action, sm3)
    rules1 = tree_rules(brst1.action, sm1)
    assert set(rules3) == set(rules1) and len(rules3) == 59
    simp1 = sm1.simplifier()
    alg = FlavourAlgebra(sm3)
    for cls, rule in rules3.items():
        legs = standard_legs(sm3.fields, cls)
        starts = [leg.labels[-1] for leg in legs if flavour_role(sm3, leg.field) == "start"]
        ends = [leg.labels[-1] for leg in legs if flavour_role(sm3, leg.field) == "end"]
        mapped = Expression.num(0)
        for flav, rest in split_flavour(rule.value.expand()):
            st, loops = alg.structure(flav, starts, ends)
            assert loops == 0 and st.degree == (1 if cls in YUKAWA_CLASSES else 0), cls
            mapped = mapped + to_one_family(sm3, sm1, map_parameters(sm3, sm1, rest), flav)
        assert simp1(mapped - rules1[cls].value).expand() == Expression.num(0), cls
    props3, props1 = propagators(brst3.action, sm3), propagators(brst1.action, sm1)
    assert len(props3) == len(props1) == 19


def test_v1_yukawa_vertices_by_hand(sm3, brst3):
    """V(fbar_d, f_s, phi) = -y(i_d, j_s) P_R and V(f_d, fbar_s, phi^dagger) = +conj(y(i_d, j_s)) P_L (spinor
    labels reversed): first index on the doublet, second on the singlet, colour delta, the derived SU(2)
    contraction (epsf for Htilde)."""
    rules = tree_rules(brst3.action, sm3)
    simp = sm3.simplifier()
    for cls, (name, conj, (d, s), proj, order, su2) in YUKAWA_CLASSES.items():
        legs = standard_legs(sm3.fields, cls)
        y = sm3.param(name)(legs[d].labels[-1], legs[s].labels[-1])
        coeff = y.conj() if conj else -y
        spin = [legs[k].labels[0] for k in order]
        expect = coeff * proj(*spin)
        lab = {k: [x for x in legs[k].labels if tn.label_space(x) == "fund:W"] for k in range(3)}
        expect = expect * (tn.epsf if su2 == "epsf" else tn.delta)(lab[d][0], lab[2][0])
        col = [[x for x in legs[k].labels if tn.label_space(x) == "fund:G"] for k in (d, s)]
        if col[0]:
            expect = expect * tn.delta(col[0][0], col[1][0])
        assert simp(rules[cls].value - expect).expand() == Expression.num(0), cls
        assert simp(rules[cls].value + expect).expand() != Expression.num(0)


@pytest.mark.parametrize("cls", list(YUKAWA_CLASSES))
def test_v1_flavour_components_on_explicit_matrices(sm3, sm1, brst3, brst1, cls):
    """Every flavour component (a, b) of a Yukawa vertex of the three-generation model, on samples built from
    one-family samples times flavour basis vectors, is M[a, b] (or conj M[a, b]) times the one-family vertex at unit
    coupling: diagonal matrices give the sum of the families, general ones the right index order."""
    name, conj, (d, _), *_ = YUKAWA_CLASSES[cls]
    fp1 = Fingerprinter(sm1, values={name: 1})
    p = fp1.field.p
    rng = np.random.default_rng(11)
    for matrix in (np.diag([2, 5, 7]), rng.integers(0, p, size=(3, 3))):
        mbar = rng.integers(0, p, size=(3, 3))
        values = {n: np.zeros((3, 3), dtype=np.int64) for n in sm3.flavour_matrices}
        values |= {f"conj:{n}": np.zeros((3, 3), dtype=np.int64) for n in sm3.flavour_matrices}
        values |= {name: matrix, f"conj:{name}": mbar}
        scalars = {n: fp1._values[sm1.param(n).get_name()] for n in sm1.parameters if not sm1.parameters[n].flavour}
        scalars |= {f.coupling: fp1._values[sm1.param(f.coupling).get_name()] for f in sm1.factors.values()}
        fp3 = Fingerprinter(sm3, values=values | scalars)
        smp1 = fp1.samples(cls, 3)
        ref = fp1.functional(brst1.action, smp1)
        legs = list(cls)
        for a in range(3):
            for b in range(3):
                pols = []
                for k, (leg, pol) in enumerate(zip(legs, smp1.polarisations)):
                    if flavour_role(sm3, leg) is None:
                        pols.append(pol)
                        continue
                    e = np.zeros(3, dtype=np.int64)
                    e[a if k == d else b] = 1
                    pols.append(np.multiply.outer(pol, e))
                moms = np.stack([smp1.momenta[leg.momentum] for leg in smp1.legs], axis=1)
                smp3 = fp3.explicit_samples(cls, moms, pols, parameters={})
                coeff = int((mbar if conj else matrix)[a, b]) % p
                assert np.array_equal(fp3.functional(brst3.action, smp3), ref * coeff % p), (cls, a, b)


# ---------------------------------------------------------------------------------------------- hermiticity and V2
def test_s0_is_hermitian(sm3, brst3):
    S0 = brst3.action
    assert zero(sm3, S0 - S0.conjugate())
    yuk = LocalFunctional.integrate(
        brst3.classical.map_coefficients(
            lambda c: c.replace(sm3.param("y_u")(S("i_"), S("j_")).conj(), Expression.num(0))
        )
    )
    assert not zero(sm3, yuk - yuk.conjugate())  # dropping conj(y_u) breaks hermiticity


def test_v2_slavnov_taylor_identity_and_breaking(sm3, sm1, brst3, brst1):
    S0, D1 = brst3.action, brst3.breaking
    assert zero(sm3, brst3.slavnov_taylor(S0) - D1)
    simp = sm3.simplifier()
    assert zero(sm3, D1.physical(simp)) and not zero(sm3, D1)
    assert sorted(D1.leg_classes()) == sorted(brst1.breaking.leg_classes())
    simp1 = sm1.simplifier()
    for cls in D1.leg_classes():
        legs = standard_legs(sm3.fields, cls)
        mapped = Expression.num(0)
        for flav, rest in split_flavour(D1.vertex_function(legs, simp)):
            mapped = mapped + to_one_family(sm3, sm1, map_parameters(sm3, sm1, rest), flav)
        one = brst1.breaking.vertex_function(standard_legs(sm1.fields, cls), simp1)
        assert simp1(mapped - one).expand() == Expression.num(0), cls


def test_v2_b_squared_on_every_field_and_source(sm3, brst3):
    """b_d = ST_{S_0} and its four-dimensional limit b are defined with matrix Yukawas; b^2 = 0 in four dimensions
    on every field and source (the probe pairs each image with its partner)."""
    simp = sm3.simplifier()
    for pr in brst3.pairs:
        for target, partner in ((pr.field, pr.source), (pr.source, pr.field)):
            img = brst3.b.images.get(target)
            if img is None:
                assert target == "gh_B"
                continue
            probe = paired(sm3, partner, img.labels, brst3.b(img.density))
            assert zero(sm3, probe.four_dimensional_limit(simp)), target
    eom = brst3.b_d.images["src_Q"]  # b_d src_Q contains y_u and y_d
    assert any("y_u" in str(m.coefficient) for m in eom.density.monomials())


def test_anomaly_tensor_is_n_f_times_the_one_family_one(sm3, sm1, field):
    assert field.is_zero(sm3.anomaly_tensor(field))
    docs = []
    for path in ("sm.toml", "sm_one_family.toml"):
        doc = tomllib.loads((MODELS / path).read_text())
        doc["fermions"] = {k: v for k, v in doc["fermions"].items() if k not in ("L", "E")}
        doc["yukawa"] = [y for y in doc["yukawa"] if y["coupling"] != "y_e"]
        doc["parameters"].pop("y_e")
        docs.append(model_from_dict(doc))
    d3, d1 = (m.anomaly_tensor(field) for m in docs)
    assert not field.is_zero(d1) and np.array_equal(d3 % field.p, (3 * d1) % field.p)


def test_spurion_covariance_of_s0_and_delta1(sm3, brst3):
    fp = Fingerprinter(sm3)
    rng = np.random.default_rng(5)
    rots = {f: rng.integers(1, fp.field.p, size=(3, 3)) for f in sm3.flavoured_multiplets()}
    for F in (brst3.action, brst3.breaking):
        for cls in F.leg_classes():
            if not any(flavour_role(sm3, n) for n in cls):
                continue
            smp = fp.samples(cls, 2)
            assert np.array_equal(fp.functional(F, smp), fp.functional(F, rotated_samples(fp, smp, rots))), cls


def test_d_dimensional_fingerprints_with_flavour(sm3, brst3):
    """The certified zero test runs in D = 4, 6, 8 with per-sample matrices; Delta_1 is non-zero in D = 6."""
    assert not is_zero(sm3, brst3.breaking, dimensions=(6,))
    assert is_zero(sm3, LocalFunctional.integrate(brst3.breaking.physical(sm3.simplifier())))


# ---------------------------------------------------------------------------------------------- regression
def test_one_generation_of_the_full_specification_is_the_one_family_model(sm1, brst1):
    doc = tomllib.loads((MODELS / "sm.toml").read_text())
    doc["generations"] = 1
    doc["name"] = "sm_one_family"
    for y in ("y_u", "y_d", "y_e"):
        doc["parameters"][y]["real"] = True
    m = model_from_dict(doc)
    b = BRST(m)
    assert list(m.fields) == list(sm1.fields) and m.flavour_matrices == {}
    assert b.action.expr == brst1.action.expr
    assert b.breaking.expr == brst1.breaking.expr


# ---------------------------------------------------------------------------------------------- the toy
def test_two_generation_toy(field):
    """The fast test bed: S_0 hermitian, ST(S_0) = Delta_1 evanescent, b^2 = 0 in four dimensions, anomaly free,
    and words in two matrices (y_a y_a^dagger y_b)."""
    toy = builtin_model("toy_flavour")
    b = BRST(toy)
    S0 = b.action
    assert toy.generations == 2 and set(toy.flavour_matrices) == {"y_a", "y_b"}
    assert zero(toy, S0 - S0.conjugate())
    assert zero(toy, b.slavnov_taylor(S0) - b.breaking)
    assert zero(toy, b.breaking.physical(toy.simplifier())) and not zero(toy, b.breaking)
    simp = toy.simplifier()
    for name, img in b.b.images.items():
        info = toy.fields[name]
        partner = info.source_of if info.is_source else info.source
        if partner is not None:
            assert zero(toy, paired(toy, partner, img.labels, b.b(img.density)).four_dimensional_limit(simp)), name
    assert field.is_zero(toy.anomaly_tensor(field))
    alg = FlavourAlgebra(toy)
    assert (("y_a", False), ("y_a", True), ("y_b", False)) in alg.words("L", "B", 3)
