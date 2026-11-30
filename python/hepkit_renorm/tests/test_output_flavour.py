"""Stage D gates of the model writer: several generations, complex and flavour-matrix parameters.

* The tree-level model of the two-generation toy (``models/toy_flavour.toml``) and of the three-family Standard
  Model (``models/sm.toml``, general complex Yukawa matrices) is written in flavour components, loads in the
  installed HepKIT, and every vertex rule, read back from its UFO strings, equals ``i V`` of the package's rule
  through the reverse map, with explicit random matrices (``y`` and ``conj(y)`` independent) on the components of
  the legs; a transposed matrix is detected (negative control).
* Parameters: real and imaginary parts of every entry are external, the complex entries internal; couplings use
  ``y_u_i_j`` and ``complexconjugate(y_u_i_j)``; the flavour metadata block; reverse map with flavour components.
* A synthetic flavoured counterterm store (a singular entry ``(c d / eps) [y_a y_a^dag y_a] + c' eta Tr(y_b
  y_b^dag) y_a`` on the Yukawa operators, a finite entry with the matrix ``y_a y_a^dag`` on the kinetic term of
  ``L``) is written per component with Laurent coefficients and orders, equals the package's entries, and
  round-trips (store JSON, reverse map).
* The mass basis (``mass_basis``): derived from the specification (``y_u``, ``y_e`` diagonal, ``y_d = V diag``),
  the CKM matrix is unitary in the standard parametrisation (exact, at a rational point), and the restricted
  model is the general model with the parametrisation substituted, without its vanishing vertices.
* Regression with one generation: the tree and renormalised files of ``sm_one_family`` are byte-identical to the
  stage A run (``tests/data/stage_a_one_family_outputs.json``, the stored order store
  ``tests/data/sm_one_family_store.json.gz``), checked in a fresh process (the printed order of the factors of a
  coupling follows Symbolica's symbol order, i.e. the order in which a process creates the symbols, as in the driver).
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
import sys
import tomllib
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
from conftest import DATA
from symbolica import AtomType, Expression, S
from test_output import UfoConverter, by_name

from hepkit_renorm import LocalFunctional, builtin_model, model_from_dict
from hepkit_renorm import tensors as tn
from hepkit_renorm.action import yukawa_terms
from hepkit_renorm.brst import BRST
from hepkit_renorm.fingerprint import Fingerprinter
from hepkit_renorm.flavour import split_flavour
from hepkit_renorm.functional import Density, Occurrence
from hepkit_renorm.output import (
    MassBasis,
    ReverseMap,
    WriterOptions,
    component_samples,
    mass_basis,
    tree_model,
    write_model,
)
from hepkit_renorm.store import EVANESCENT_TAG, OrderStore, Role, StoreEntry, tree_store

I = tn.I
EPS = S("test_output_flavour::eps")
MODELS = Path(__file__).parent.parent / "hepkit_renorm" / "models"
FEYNMAN = {"xi": 1}


# ---------------------------------------------------------------------------------------------- fixtures
@pytest.fixture(scope="module")
def hk():
    from symbolica.community import hepkit

    return hepkit


@pytest.fixture(scope="module")
def toy():
    return builtin_model("toy_flavour")


@pytest.fixture(scope="module")
def sm3():
    return builtin_model("sm")


@pytest.fixture(scope="module")
def toy_tree(toy):
    return tree_model(toy, WriterOptions(substitutions=FEYNMAN), brst=BRST(toy))


@pytest.fixture(scope="module")
def sm3_brst(sm3):
    return BRST(sm3)


@pytest.fixture(scope="module")
def sm3_tree(sm3, sm3_brst):
    return tree_model(sm3, WriterOptions(substitutions=FEYNMAN), brst=sm3_brst)


@pytest.fixture(scope="module")
def sm3_mass(sm3, sm3_brst):
    return tree_model(sm3, WriterOptions(substitutions=FEYNMAN, mass_basis=mass_basis(sm3)), brst=sm3_brst)


# ---------------------------------------------------------------------------------------------- comparison
class FlavourConverter(UfoConverter):
    """:class:`test_output.UfoConverter` for any model (native colour optional)."""

    def __init__(self, model, legs, params):
        self.sm, self.legs, self.params = model, legs, params
        self.spaces = {"lorentz": tn.LORENTZ, "spinor": tn.SPINOR}
        self.colour_factor = "G"
        if "G" in model.factors:
            fac = model.factors["G"]
            self.spaces.update({"adj": fac.adjoint_space(), "fund": fac.rep_space("F")})


_CC = re.compile(r"complexconjugate\(([A-Za-z0-9_]+)\)")


def rule_expression(v: dict, couplings: dict, lorentz: dict, conv: UfoConverter) -> Expression:
    """sum_{c, l} coupling * colour * lorentz of a written rule; ``complexconjugate(x)`` is read as ``cc__x``."""
    total = Expression.num(0)
    for c, row in zip(v["color_structures"], v["couplings"]):
        colour = conv.convert(c, colour=True)
        for lname, cname in zip(v["lorentz_structures"], row):
            if cname is not None:
                text = _CC.sub(r"cc__\1", couplings[cname]["expression"])
                total = total + colour * conv.convert(lorentz[lname]["structure"]) * conv.convert(text)
    return total.expand()


def random_matrices(model, seed: int = 7) -> dict[str, np.ndarray]:
    """Independent random integer matrices for ``y`` and ``conj(y)`` (fingerprinter value keys)."""
    rng = np.random.default_rng(seed)
    n = model.generations
    out = {}
    for name in model.flavour_matrices:
        out[name] = rng.integers(2, 1000, size=(n, n))
        if not model.parameters[name].real:
            out[f"conj:{name}"] = rng.integers(2, 1000, size=(n, n))
    return out


def written_parameters(model, rmap: ReverseMap, matrices: dict[str, np.ndarray]) -> dict[str, Expression]:
    """UFO name -> package expression; matrix entries (and ``cc__`` conjugates) -> the numbers of ``matrices``."""
    out = {
        "eps": EPS,
        "eta": EVANESCENT_TAG,
        "pi": Expression.PI,
        Expression.PI.get_name().split("::")[-1]: Expression.PI,
    }
    for ufo, (kind, _) in rmap.parameters.items():
        if kind in ("coupling", "parameter", "gauge_parameter"):
            out[ufo] = rmap.symbol(model, ufo)
            if kind == "parameter" and not model.parameters[rmap.parameters[ufo][1]].real:
                out[f"cc__{ufo}"] = rmap.symbol(model, ufo).conj()
        elif kind == "matrix_entry":
            name, i, j = rmap.matrix_entry(ufo)
            out[ufo] = Expression.num(int(matrices[name][i, j]))
            if f"conj:{name}" in matrices:
                out[f"cc__{ufo}"] = Expression.num(int(matrices[f"conj:{name}"][i, j]))
    return out


def stripped(samples, components):
    """The samples without the component slots: legs without their labels, polarisations at the components."""
    from dataclasses import replace

    from hepkit_renorm.functional import Leg

    legs, pols = [], []
    for leg, pol, comps in zip(samples.legs, samples.polarisations, components):
        slots = dict(comps)
        for slot in sorted(slots, reverse=True):
            pol = np.take(pol, slots[slot], axis=1 + slot)
        legs.append(Leg(leg.field, tuple(x for s, x in enumerate(leg.labels) if s not in slots), leg.momentum))
        pols.append(np.ascontiguousarray(pol))
    return replace(samples, legs=tuple(legs), polarisations=tuple(pols), flavours=())


def mismatches(written, *, dimension: int = 6, names=None, transpose: bool = False) -> list[str]:
    """Written vertex rules (all or ``names``) whose value differs from ``i V`` of the package at their components
    (``transpose``: the written side reads every matrix transposed, a negative control). Rules of one store entry
    with the same particles (split by coupling orders) are summed before the comparison."""
    model, rmap, d = written.model, written.reverse_map, written.data
    matrices = random_matrices(model)
    fp = Fingerprinter(model, dimension=dimension, values=matrices)
    seen = {k: (v.T if transpose else v) for k, v in matrices.items()}
    params = written_parameters(model, rmap, seen)
    couplings, lorentz = by_name(d["couplings"]), by_name(d["lorentz_structures"])
    numbers = [(EPS, Expression.num(17)), (EVANESCENT_TAG, Expression.num(23)), (Expression.PI, Expression.num(5))]
    groups: dict[tuple, list[dict]] = {}
    for v in d["vertex_rules"]:
        if names is None or v["name"] in names:
            rec = rmap.vertex(v["name"])
            groups.setdefault((rec.entry, rec.particles), []).append(v)
    bad = []
    for rules in groups.values():
        rec = rmap.vertex(rules[0]["name"])
        target, legs = Expression.num(0), None
        for r, k in rec.keys or [(0, k) for k in rec.powers]:
            rule = written.package_rule(rules[0]["name"], (r, k))
            legs = rule.legs
            target = target + (I * rule.value * EVANESCENT_TAG**r * EPS**k).replace(tn.d, 4 - 2 * EPS)
        conv = FlavourConverter(model, legs, params)
        ours = sum((rule_expression(v, couplings, lorentz, conv) for v in rules), Expression.num(0))
        for a, b in numbers:
            target, ours = target.replace(a, b), ours.replace(a, b)
        smp = component_samples(fp, rec.fields, rec.components, 2, salt=3)
        if not np.array_equal(
            fp.evaluate(target.expand(), smp), fp.evaluate(ours.expand(), stripped(smp, rec.components))
        ):
            bad.extend(v["name"] for v in rules)
    return bad


# ---------------------------------------------------------------------------------------------- tree models
def test_toy_tree_model(toy, toy_tree, hk):
    d = toy_tree.data
    names = {p["name"] for p in d["particles"]}
    assert {"L_1", "L_2~", "A_2", "B_1~", "phi", "phi~", "src_Abar_2~"} <= names
    assert toy_tree.reverse_map.particle("L_2") == ("L", {1: 1})
    yukawa = [
        v
        for v in d["vertex_rules"]
        if {"YUK"} & {o for c in v["couplings"] for x in c if x for o, _ in by_name(d["couplings"])[x]["orders"]}
    ]
    assert len(yukawa) == 2 * 2 * 2 * 2  # two matrices, both chiralities, all 2 x 2 components
    expressions = {by_name(d["couplings"])[c]["expression"] for v in yukawa for row in v["couplings"] for c in row}
    assert "(-1)*1\U0001d456*y_a_1_2" in expressions and "(1)*1\U0001d456*complexconjugate(y_b_2_1)" in expressions
    params = by_name(d["parameters"])
    assert params["Re_y_a_1_2"]["nature"] == "external" and params["Re_y_a_1_2"]["lhablock"] == "Y_A"
    assert params["Im_y_a_1_2"]["lhablock"] == "IMY_A" and params["Im_y_a_1_2"]["lhacode"] == [1, 2]
    assert params["y_a_1_2"]["nature"] == "internal" and params["y_a_1_2"]["parameter_type"] == "complex"
    assert params["y_a_1_2"]["expression"] == "Re_y_a_1_2+1\U0001d456*Im_y_a_1_2"
    assert d["flavour"]["generations"] == 2 and d["flavour"]["field_renormalisation"] == "hermitian"
    assert [(m["name"], m["row"], m["column"]) for m in d["flavour"]["matrices"]] == [
        ("y_a", "L", "A"),
        ("y_b", "L", "B"),
    ]
    rmap = toy_tree.reverse_map
    assert rmap.matrix_entry("Im_y_b_2_1") == ("y_b", 1, 0)
    assert ReverseMap.from_dict(d["hepkit_renorm"]["reverse_map"]).to_dict() == rmap.to_dict()
    assert len(hk.Model.from_json(toy_tree.json_string()).vertex_rules) == len(d["vertex_rules"])


def test_toy_rules_equal_package_rules(toy_tree):
    assert mismatches(toy_tree) == []


def test_transposed_matrices_are_detected(toy_tree):
    """Reading every matrix transposed breaks exactly the Yukawa rules with different generations on their legs."""
    rmap = toy_tree.reverse_map
    off_diagonal = set()
    for name, rec in rmap.vertices.items():
        generations = [
            dict(c)[len(toy_tree.model.fields[f].slots) - 1] for f, c in zip(rec.fields, rec.components) if c
        ]
        if "phi" in rec.fields[-1] and len(set(generations)) == 2:
            off_diagonal.add(name)
    assert len(off_diagonal) == 8
    assert set(mismatches(toy_tree, transpose=True)) == off_diagonal


def test_three_family_tree_model(sm3, sm3_tree, hk):
    d = sm3_tree.data
    rmap = sm3_tree.reverse_map
    assert len(d["particles"]) == 116 and len(d["vertex_rules"]) == 454
    assert rmap.particle("Q1_2") == ("Q", {2: 0, 3: 1}) and rmap.particle("Q2_3~") == ("Qbar", {2: 1, 3: 2})
    assert rmap.particle("E_3") == ("E", {1: 2}) and rmap.particle("G") == ("G", {})
    assert all(p["mass"] == "ZERO" for p in d["particles"])
    assert len({p["pdg_code"] for p in d["particles"]}) == len(d["particles"])
    entries = [p for p in d["parameters"] if p["name"].startswith(("Re_y_", "Im_y_"))]
    assert len(entries) == 3 * 2 * 9
    loaded = hk.Model.from_json(sm3_tree.json_string())
    assert len(loaded.vertex_rules) == 454 and len(loaded.particles) == 116


def test_three_family_rules_equal_package_rules(sm3_tree):
    """Every Yukawa rule and every rule with a flavoured leg of S_0 and Delta_1, read back from its strings."""
    assert mismatches(sm3_tree, dimension=4) == []


def test_complex_scalar_parameters(hk):
    """One generation with complex Yukawa couplings: ``Re_y``, ``Im_y`` external, ``y`` internal, ``conj(y)`` written
    as ``complexconjugate(y)``; the rules equal the package's (``y`` and ``conj(y)`` independent)."""
    doc = tomllib.loads((MODELS / "sm.toml").read_text())
    doc["generations"] = 1
    model = model_from_dict(doc)
    written = tree_model(model, WriterOptions(substitutions=FEYNMAN), brst=BRST(model))
    params = by_name(written.data["parameters"])
    assert params["Re_y_u"]["lhablock"] == "HEPKITRENORM" and params["Im_y_u"]["lhablock"] == "IMHEPKITRENORM"
    assert params["Re_y_u"]["lhacode"] == params["Im_y_u"]["lhacode"]
    assert params["y_u"]["nature"] == "internal" and params["y_u"]["expression"] == "Re_y_u+1\U0001d456*Im_y_u"
    texts = {c["expression"] for c in written.data["couplings"]}
    assert "(1)*1\U0001d456*complexconjugate(y_d)" in texts and "(-1)*1\U0001d456*y_d" in texts
    assert written.reverse_map.parameters["Im_y_e"] == ("parameter_imaginary", "y_e")
    assert "flavour" not in written.data and len(written.data["vertex_rules"]) == 174
    assert mismatches(written, dimension=4) == []
    assert len(hk.Model.from_json(written.json_string()).vertex_rules) == 174


# ---------------------------------------------------------------------------------------------- counterterms
def _word(model, expr: Expression, word) -> Expression:
    """Replace the matrix ``y(a, b)`` (or ``conj(y(a, b))``) of every term of ``expr`` by ``word(y, a, b)`` (resp.
    its conjugate)."""
    names = {model.param(n).get_name(): n for n in model.flavour_matrices}
    out = Expression.num(0)
    for flav, rest in split_flavour(expr.expand()):
        conj = flav.get_name() == "symbolica::conj"
        head = next(iter(flav)) if conj else flav
        w = word(names[head.get_name()], *head)
        out = out + rest * (tn.conjugate(w) if conj else w)
    return out.expand()


@pytest.fixture(scope="module")
def ct_store(toy):
    """S_0, Delta_1, a singular flavoured entry with Laurent coefficients and the evanescent tag, and a finite one."""
    nf = tn.FLAVOUR(toy.generations)
    c, f, g = (nf.label(n) for n in (900, 901, 902))
    ya, yb = toy.param("y_a"), toy.param("y_b")
    yuk = yukawa_terms(toy).density()
    # y -> y_a y_a^dag y for both matrices (words L -> A and L -> B of degree 3)
    cubic = yuk.map_coefficients(
        lambda e: _word(toy, e, lambda n, a, b: ya(a, c) * ya(f, c).conj() * toy.param(n)(f, b))
    )
    trace = yuk.map_coefficients(lambda e: (e * yb(f, g) * yb(f, g).conj()).expand())
    e_ = toy.coupling("X")
    singular = StoreEntry(
        "dS1",
        1,
        Role.CT_SINGULAR,
        {
            -1: LocalFunctional.integrate(cubic.scale(Expression.num(3) / 7 * tn.d / (16 * Expression.PI**2))),
            (1, 0): LocalFunctional.integrate(trace.scale(e_**2 / 5)),
        },
    )
    # Lbar_i (y_a y_a^dag)_ij i gammabar.d L_j
    s0, s1, mu = tn.spin(0), tn.spin(1), tn.lor(0)
    i0, i1 = nf.label(0), nf.label(1)
    kinetic = Density.monomial(
        toy.fields,
        -I * tn.gammabar(mu, s0, s1) * ya(i0, c) * ya(i1, c).conj(),
        Occurrence("L", (s1, i1), (mu,)),
        Occurrence("Lbar", (s0, i0), ()),
    )
    finite = StoreEntry("DS1", 1, Role.CT_FINITE, {0: LocalFunctional.integrate(kinetic.scale(e_**2 / 11))})
    store = tree_store(toy, BRST(toy))
    store.add(singular)
    store.add(finite)
    return store


@pytest.fixture(scope="module")
def ct_written(toy, ct_store):
    return write_model(toy, ct_store, WriterOptions(substitutions=FEYNMAN))


def test_flavoured_counterterms_are_written_per_component(ct_written, hk):
    d = ct_written.data
    couplings = by_name(d["couplings"])
    singular = [v for v in d["vertex_rules"] if v["operator"] == "dS1"]
    finite = [v for v in d["vertex_rules"] if v["operator"] == "DS1"]
    # every component (two matrices, both chiralities, 2 x 2 generations) is split into two rules by its orders
    assert len(singular) == 2 * (2 * 2 * 2 * 2) and len(finite) == 2 * 2
    for v in singular:
        rec = ct_written.reverse_map.vertex(v["name"])
        orders = dict(rec.orders)
        assert orders["CT"] == 1 and orders["CTPOLE"] == 1 and v["role"] == "ct_singular"
        laurent = couplings[v["couplings"][0][0]]["laurent"]["terms"]
        for row in v["couplings"]:
            for name in row:
                if name is None:
                    continue
                ords = dict(couplings[name]["orders"])
                # the cubic word has YUK = 3, the trace term YUK = 3 and GX = 2 (both at eps^0)
                assert ords["YUK"] == 3
                terms = couplings[name]["laurent"]["terms"]
                assert set(terms) <= {"-1", "0"}
                if "GX" in ords:
                    assert set(terms) == {"0"} and "eta" in terms["0"]
                else:
                    assert "-1" in terms and "pi" in terms["-1"]
        assert laurent
    # every component of the cubic word is a polynomial of degree 3 in the entries: sum over the internal index
    text = " ".join(couplings[c]["expression"] for v in singular for row in v["couplings"] for c in row if c)
    assert "y_a_1_1" in text and "complexconjugate(y_a_2_1)" in text and "y_b_2_2" in text
    for v in finite:
        assert v["role"] == "ct_finite" and dict(ct_written.reverse_map.vertex(v["name"]).orders)["YUK"] == 2
    assert len(hk.Model.from_json(ct_written.json_string()).vertex_rules) == len(d["vertex_rules"])


def test_flavoured_counterterm_values(ct_written):
    names = {v["name"] for v in ct_written.data["vertex_rules"] if v["operator"] in ("dS1", "DS1")}
    assert mismatches(ct_written, names=names) == []
    assert mismatches(ct_written, names=names, transpose=True)


def test_flavoured_counterterms_round_trip(toy, ct_store, ct_written):
    back = OrderStore.from_json(toy, ct_store.to_json())
    for name in ("dS1", "DS1"):
        for k in ct_store.entry(name).keys:
            assert back.entry(name).coefficient(k) == ct_store.entry(name).coefficient(k)
    again = write_model(toy, back, WriterOptions(substitutions=FEYNMAN))
    assert again.json_string() == ct_written.json_string()
    rmap = ReverseMap.from_dict(ct_written.data["hepkit_renorm"]["reverse_map"])
    assert rmap.to_dict() == ct_written.reverse_map.to_dict()
    rec = rmap.vertex(next(v["name"] for v in ct_written.data["vertex_rules"] if v["operator"] == "DS1"))
    assert rec.fields == ("L", "Lbar") and all(c[-1][0] == 1 for c in rec.components)


# ---------------------------------------------------------------------------------------------- mass basis
def test_mass_basis_is_derived_from_the_specification(sm3, toy):
    assert mass_basis(sm3) == MassBasis(("y_u", "y_e"), {"y_d": "CKM"})
    assert mass_basis(toy, "V") == MassBasis(("y_a",), {"y_b": "V"})
    with pytest.raises(ValueError, match="every flavour matrix"):
        write_model(sm3, OrderStore(sm3.fields), WriterOptions(mass_basis=MassBasis(("y_u",), {"y_d": "CKM"})))


def _parse(text: str) -> Expression:
    return Expression.parse(_CC.sub(r"cc__\1", text).replace("1\U0001d456", "hkI"))


def _short(e: Expression) -> str:
    return e.get_name().split("::")[-1]


def _ckm_at_rational_point(written) -> dict[tuple[int, int], tuple[Fraction, Fraction]]:
    """The written CKM entries at s12 = 3/5, s23 = 5/13, s13 = 8/17, exp(i delta) = (3 + 4 i)/5 (exact)."""
    point = {
        "CKM_s12": Fraction(3, 5),
        "CKM_s23": Fraction(5, 13),
        "CKM_s13": Fraction(8, 17),
        "CKM_c12": Fraction(4, 5),
        "CKM_c23": Fraction(12, 13),
        "CKM_c13": Fraction(15, 17),
    }
    phase = (Fraction(3, 5), Fraction(4, 5))

    def value(e: Expression) -> tuple[Fraction, Fraction]:
        t = e.get_type()
        if t == AtomType.Num:
            return Fraction(e.to_canonical_string()), Fraction(0)
        if t == AtomType.Var:
            name = _short(e)
            if name == "CKM_phase":
                return phase
            if name == "cc__CKM_phase":
                return phase[0], -phase[1]
            return point[name], Fraction(0)
        parts = [value(a) for a in e]
        if t == AtomType.Add:
            return sum(p[0] for p in parts), sum(p[1] for p in parts)
        out = (Fraction(1), Fraction(0))
        for re_, im in parts:
            out = (out[0] * re_ - out[1] * im, out[0] * im + out[1] * re_)
        return out

    params = by_name(written.data["parameters"])
    return {
        (i, j): value(_parse(params[f"CKM_{i + 1}_{j + 1}"]["expression"]).expand()) for i in range(3) for j in range(3)
    }


def test_ckm_is_unitary(sm3_mass):
    v = _ckm_at_rational_point(sm3_mass)
    for i in range(3):
        for k in range(3):
            s = [
                sum(v[(i, j)][0] * v[(k, j)][0] + v[(i, j)][1] * v[(k, j)][1] for j in range(3)),
                sum(v[(i, j)][1] * v[(k, j)][0] - v[(i, j)][0] * v[(k, j)][1] for j in range(3)),
            ]
            assert s == [Fraction(int(i == k)), 0]
    # the standard parametrisation: V_us = s12 c13, V_ub = s13 exp(-i delta), V_cb = s23 c13
    assert v[(0, 1)] == (Fraction(9, 17), 0) and v[(0, 2)] == (Fraction(24, 85), Fraction(-32, 85))
    assert v[(1, 2)] == (Fraction(75, 221), 0)


def test_mass_basis_restriction(sm3, sm3_tree, sm3_mass, hk):
    """The mass-basis model is the general one with y_u -> diag, y_e -> diag, y_d -> V diag substituted in every
    coupling; vertices that vanish there are not written."""

    def restricted(name: str, conj: bool) -> Expression:
        matrix, i, j = sm3_tree.reverse_map.matrix_entry(name)
        y = S(f"{matrix}_{j + 1}")
        if matrix == "y_d":
            return S(f"cc__CKM_{i + 1}_{j + 1}" if conj else f"CKM_{i + 1}_{j + 1}") * y
        return y if i == j else Expression.num(0)

    def couplings_of(written, rule, subst):
        cs = by_name(written.data["couplings"])
        out = {}
        for c, row in zip(rule["color_structures"], rule["couplings"]):
            for lname, cname in zip(rule["lorentz_structures"], row):
                if cname is not None:
                    lz = by_name(written.data["lorentz_structures"])[lname]["structure"]
                    out[(c, lz)] = subst(_parse(cs[cname]["expression"]))
        return out

    rules = {}
    for (kind, _), name in ((sm3_tree.reverse_map.parameters[n], n) for n in sm3_tree.reverse_map.parameters):
        if kind == "matrix_entry":
            rules[name] = restricted(name, False)
            rules["cc__" + name] = restricted(name, True)

    def subst(e: Expression) -> Expression:
        for n, val in rules.items():
            e = e.replace(S(n), val)
        return e.expand()

    general = {v["name"]: v for v in sm3_tree.data["vertex_rules"]}
    mass = {v["name"]: v for v in sm3_mass.data["vertex_rules"]}
    assert set(mass) < set(general)
    for name, v in general.items():
        expected = {k: e for k, e in couplings_of(sm3_tree, v, subst).items() if e != Expression.num(0)}
        if name not in mass:
            assert not expected, name
            continue
        assert expected == couplings_of(sm3_mass, mass[name], lambda e: e.expand()), name
    dropped = set(general) - set(mass)
    assert "S0_Q1_1bar_U_2_H2bar" in dropped and "S0_Q1_1bar_D_2_H1" in mass and "S0_L2_1bar_E_3_H2" in dropped
    params = {p["name"]: p for p in sm3_mass.data["parameters"]}
    assert {"y_u_1", "y_d_3", "y_e_2", "CKM_s12", "CKM_s23", "CKM_s13", "CKM_delta"} <= set(params)
    assert not any(n.startswith(("Re_y", "Im_y")) for n in params)
    assert sm3_mass.data["flavour"]["mass_basis"] == {
        "diagonal": ["y_u", "y_e"],
        "mixed": {"y_d": {"unitary": "CKM", "side": "row"}},
    }
    assert len(hk.Model.from_json(sm3_mass.json_string()).vertex_rules) == len(mass)


# ---------------------------------------------------------------------------------------------- regression
_REGRESSION = """
import gzip, hashlib, json, sys
from hepkit_renorm import builtin_model
from hepkit_renorm.brst import BRST
from hepkit_renorm.orders import counterterm_model, feynman_gauge
from hepkit_renorm.output import WriterOptions, tree_model
from hepkit_renorm.store import OrderStore
sm = builtin_model("sm_one_family")
tree = tree_model(sm, brst=BRST(sm))
store = OrderStore.from_json(sm, gzip.open(sys.argv[1]).read().decode())
ren = counterterm_model(sm, store, WriterOptions(substitutions=feynman_gauge(sm), coefficient_parameters=False))
print(json.dumps({k: hashlib.sha256(w.json_string().encode()).hexdigest() for k, w in
                  (("sm_one_family_tree.json", tree), ("sm_one_family_renormalised.json", ren))}))
"""


@pytest.mark.requires_licence
def test_one_generation_files_are_identical_to_stage_a():
    """In a fresh process (Symbolica's symbol order as in the driver): the tree file from the specification and the
    renormalised file from the stored order store have the sha256 of the stage A files after the colour fix (stage
    A's bytes with every ``f(a,b,c)`` written ``f(a,c,b)``, nothing else changed; ``after_colour_fix`` of the data
    file); the stored order store is stage A's. The renormalised file is written with today's couplings, explicitly
    (``coefficient_parameters=False``), whatever the writer's or the driver's default."""
    record = json.loads((DATA / "stage_a_one_family_outputs.json").read_text())
    golden = {**record["files"], **record["after_colour_fix"]["files"]}
    package = Path(__file__).parent.parent
    env = dict(os.environ, PYTHONPATH=str(package))
    out = subprocess.run(
        [sys.executable, "-c", _REGRESSION, str(DATA / "sm_one_family_store.json.gz")],
        cwd=package,
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    digests = json.loads(out.stdout.strip().splitlines()[-1])
    assert digests == {k: golden[k]["sha256"] for k in digests}
    stored = hashlib.sha256(__import__("gzip").open(DATA / "sm_one_family_store.json.gz").read()).hexdigest()
    assert stored == golden["sm_one_family_store.json"]["sha256"]


# ---------------------------------------------------------------------------------------------- format version 2
def _v2_reader(hk, text: str):
    model = hk.Model.from_json(text)
    if getattr(model, "schema_version", 1) != 2:
        pytest.skip("the installed HepKIT does not read format version 2 (wheel of this branch needed)")
    return model


def _flavour_round_trip(hk, written) -> dict:
    """Load a version-2 file, check the canonical round trip, the flavour block, the writer's flavour metadata in
    the extension and every parameter (complex entries, mixing parameters) by name, nature and type."""
    d = written.data
    model = _v2_reader(hk, written.json_string(None))
    canonical = model.to_json()
    assert hk.Model.from_json(canonical).to_json() == canonical
    back = json.loads(canonical)
    assert back["flavour"] == d["flavour"]
    assert back["extensions"]["hepkit_renorm"]["flavour"] == d["extensions"]["hepkit_renorm"]["flavour"]
    assert {p["name"]: (p["nature"], p["parameter_type"]) for p in back["parameters"]} == {
        p["name"]: (p["nature"], p["parameter_type"]) for p in d["parameters"]
    }
    assert len(model.vertex_rules) == len(d["vertex_rules"])
    return back


def test_v2_flavour_block(toy):
    """Format version 2: the format's ``flavour`` block (families, matrices of parameter names) replaces the
    writer's metadata, which moves to ``extensions.hepkit_renorm.flavour``; flavoured particles name their family
    component; in the mass basis a diagonal matrix lists its eigenvalues and a mixed one gets internal entries
    ``V_ij y_j``."""
    general = tree_model(toy, WriterOptions(schema="v2", substitutions=FEYNMAN), brst=BRST(toy))
    d = general.data
    assert d["flavour"] == {
        "families": 2,
        "matrices": [
            {"name": y, "rows": 2, "cols": 2, "entries": [[f"{y}_{i}_{j}" for j in (1, 2)] for i in (1, 2)]}
            for y in ("y_a", "y_b")
        ],
    }
    meta = d["extensions"]["hepkit_renorm"]["flavour"]
    assert meta["generations"] == 2 and meta["field_renormalisation"] == "hermitian" and meta["mass_basis"] is None
    params = {p["name"]: p for p in d["parameters"]}
    assert all(params[e]["nature"] == "internal" for m in d["flavour"]["matrices"] for row in m["entries"] for e in row)
    families = {p["multiplet"]["components"].get("flavour") for p in d["particles"]}
    assert families == {None, 1, 2}
    restricted = tree_model(
        toy, WriterOptions(schema="v2", substitutions=FEYNMAN, mass_basis=mass_basis(toy)), brst=BRST(toy)
    )
    r = restricted.data
    diagonal, mixed = r["flavour"]["matrices"]
    assert diagonal == {"name": "y_a", "rows": 2, "cols": 2, "entries": [["y_a_1", None], [None, "y_a_2"]]}
    rparams = {p["name"]: p for p in r["parameters"]}
    assert rparams["y_a_1"]["nature"] == "external"
    entry = rparams[mixed["entries"][0][1]]
    assert entry["nature"] == "internal" and "y_b_2" in entry["expression"] and "CKM" in entry["expression"]
    assert r["extensions"]["hepkit_renorm"]["flavour"]["mass_basis"] == {
        "diagonal": ["y_a"],
        "mixed": {"y_b": {"unitary": "CKM", "side": "row"}},
    }


def test_v2_flavour_round_trips(hk, toy, sm3, sm3_brst):
    """Version-2 files with complex matrix entries and the CKM parameters load in a version-2 HepKIT and
    round-trip canonically: the toy and the three-family tree models, general and in the mass basis."""
    for model, brst in ((toy, BRST(toy)), (sm3, sm3_brst)):
        for basis in (None, mass_basis(model)):
            options = WriterOptions(schema="v2", substitutions=FEYNMAN, mass_basis=basis)
            back = _flavour_round_trip(hk, tree_model(model, options, brst=brst))
            if basis is not None and model is sm3:
                names = {p["name"] for p in back["parameters"]}
                assert {"CKM_s12", "CKM_s23", "CKM_s13", "CKM_delta", "CKM_phase", "CKM_1_3"} <= names


@pytest.mark.slow
@pytest.mark.requires_licence
def test_v2_three_family_renormalised_round_trips(hk, sm3):
    """The renormalised three-family model from the stored order store (``tests/data/sm_store.json.gz``) in format
    version 2, general and in the mass basis: Laurent couplings with complex entries and CKM parameters load in a
    version-2 HepKIT and round-trip canonically (a few minutes)."""
    import gzip

    from hepkit_renorm.orders import counterterm_model

    store = OrderStore.from_json(sm3, gzip.decompress((DATA / "sm_store.json.gz").read_bytes()).decode())
    for basis in (None, mass_basis(sm3)):
        options = WriterOptions(schema="v2", substitutions=FEYNMAN, mass_basis=basis)
        written = counterterm_model(sm3, store, options)
        back = _flavour_round_trip(hk, written)
        laurent = [c for c in back["couplings"] if "laurent" in c]
        assert laurent and any("complexconjugate" in c["expression"] for c in laurent)
        if basis is not None:
            assert any("CKM_" in c["expression"] for c in back["couplings"])


_HISTORY = """
import gzip, hashlib, sys
from hepkit_renorm import builtin_model
from hepkit_renorm.brst import BRST
from hepkit_renorm.orders import counterterm_model, feynman_gauge
from hepkit_renorm.output import WriterOptions, tree_model
sm = builtin_model("sm_one_family")
if sys.argv[2] == "tree first":
    tree_model(sm, WriterOptions(schema="v2", substitutions=feynman_gauge(sm)), brst=BRST(sm))
from hepkit_renorm.store import OrderStore
store = OrderStore.from_json(sm, gzip.open(sys.argv[1]).read().decode())
text = counterterm_model(sm, store, WriterOptions(schema="v2", substitutions=feynman_gauge(sm))).json_string()
print(hashlib.sha256(text.encode()).hexdigest())
"""


@pytest.mark.slow
@pytest.mark.requires_licence
def test_v2_text_does_not_depend_on_the_process_history():
    """Format version 2 prints sums, products, terms and structures in a canonical order: the renormalised
    one-family file is the same whether or not the process wrote the version-2 tree model first (which changes
    Symbolica's symbol order; it changed the factor order of the printed couplings before)."""
    package = Path(__file__).parent.parent
    env = dict(os.environ, PYTHONPATH=str(package))
    store = str(DATA / "sm_one_family_store.json.gz")
    runs = [
        subprocess.Popen(
            [sys.executable, "-c", _HISTORY, store, history], cwd=package, env=env, text=True, stdout=subprocess.PIPE
        )
        for history in ("fresh", "tree first")
    ]
    digests = [run.communicate()[0].strip().splitlines()[-1] for run in runs]
    assert all(run.returncode == 0 for run in runs) and digests[0] == digests[1]
