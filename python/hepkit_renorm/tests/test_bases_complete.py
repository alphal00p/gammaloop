"""The all-order operator basis ``bases.all_order_basis`` (WORKPACKAGES bases_complete, gate items (ii)-(vii)).

MODEL_REPRESENTATION 1 (Revision 2): one basis ``B_g`` of local operators per ghost number, fixed once: every
four-dimensional element in its barred representative (form ``b``), every hatted element with a hatted object in
every monomial (form ``e``), the one-sterile ghost-number-1 elements (``c chibar Gammahat psi``, the space of
``Delta_1``), open flavour indices, stable names ``<class>_<form><n>``. Completeness is certified by counting: per
(class, sterile legs, degree, form) the number of independent elements (exact rank of fingerprints in ``D = 8`` and
``10``) equals the split count of ``classes.split_structure_counts``.

With ``exhaustive=True`` the other direction is certified too: no candidate of the overcomplete pool lies outside the
span of the selected elements (pool rank = split count), so a counter that undercounts is caught.

Numbers are computed at test time (the counter, the package's own bases, ``structure_values``); the stage-A
evanescent names are read from ``tests/data/stage_a_one_family_bases.json``, the golden stable names and digests of
``sm_one_family`` (ghost numbers 0 and 1) from ``tests/data/all_order_manifest_sm_one_family.json`` (its
``provenance`` key says how it was written).
"""

from __future__ import annotations

import json
import subprocess
import sys
import tomllib
from fractions import Fraction
from math import floor
from pathlib import Path

import numpy as np
import pytest
from conftest import DATA
from symbolica import AtomType, Expression

from hepkit_renorm import LocalFunctional, builtin_model, model_from_dict
from hepkit_renorm import tensors as tn
from hepkit_renorm import classes as classes_module
from hepkit_renorm import fingerprint as fingerprint_module
from hepkit_renorm.bases import (
    STERILE_MARK,
    AllOrderBasis,
    FlavourStructures,
    IncompleteBasisError,
    NameCollisionError,
    SplitCountError,
    all_order_basis,
    all_order_classes,
    breaking_basis,
    candidates,
    class_token,
    continuation,
    counterterm_basis,
    element_digest,
    flavour_free_model,
    operator_basis,
    singular_basis,
)
from hepkit_renorm.brst import BRST
from hepkit_renorm.classes import conjugate_fields, dimension_bound, leg_classes, split_structure_counts
from hepkit_renorm.exact import second_field
from hepkit_renorm.fingerprint import Fingerprinter
from hepkit_renorm.flavour import FlavourAlgebra, flavour_role, structure_values
from hepkit_renorm.functional import Density, Monomial, Occurrence

GOLDEN = DATA / "all_order_manifest_sm_one_family.json"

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

# Two classes whose "_"-joins collide: (A, B, Bdag) and (A_B, Bdag) both give "A_B_Bdag".
COLLIDING = """name = "colliding"
[gauge]
A = { group = "U(1)", coupling = "e" }
[scalars]
A_B = { complex = true, A = "1" }
B = { complex = true, A = "1" }
[gauge_fixing]
kind = "linear_covariant"
xi = "xi"
"""

FOUR_CLASSES = [("G", "G"), ("W", "W", "W"), ("H", "Hdag"), ("gh_G", "Q", "src_Q")]
# the gluon, W, B and Higgs classes of gate (vi)
BOSONIC_CLASSES = [
    ("G", "G"),
    ("G", "G", "G"),
    ("G", "G", "G", "G"),
    ("W", "W"),
    ("W", "W", "W"),
    ("W", "W", "W", "W"),
    ("B", "B"),
    ("H", "Hdag"),
    ("H", "H", "Hdag", "Hdag"),
]


def _model(text: str):
    return model_from_dict(tomllib.loads(text))


@pytest.fixture(scope="module")
def qed():
    return _model(CHIRAL_QED)


@pytest.fixture(scope="module")
def g0(sm):
    return all_order_basis(sm, 0)


@pytest.fixture(scope="module")
def g1_part(sm):
    return all_order_basis(
        sm,
        1,
        classes=[
            ("G", "gh_G"),
            ("gh_G", "Q", "Qbar"),
            ("gh_B", "L", "Lbar"),
            ("G", "gh_G", "Q", "Qbar"),
            ("G", "G", "W", "W", "gh_W"),
            ("W", "W", "gh_B"),
        ],
    )


def _expected_targets(model, basis: AllOrderBasis) -> dict:
    """The targets recomputed from the counter, summed over a hermitian pair, for every class the basis covers."""
    order = model.fields.order
    bound = dimension_bound(model, basis.ghost_number)
    out = {}
    for lead, sterile in {(e.leg_class, e.sterile) for e in basis}:
        unit = {lead, conjugate_fields(model, lead)} if basis.hermitian else {lead}
        max_degree = floor(bound - sum(model.fields[n].dimension for n in lead))
        per = [
            split_structure_counts(model, c, max_degree, sterile=sterile)
            for c in sorted(unit, key=lambda c: [order(x) for x in c])
        ]
        for k in range(max_degree + 1):
            out[(lead, sterile, k)] = (sum(p[k][0] for p in per), sum(p[k][1] for p in per))
    return out


def _check_targets(model, basis: AllOrderBasis) -> None:
    """Gate (ii): per (class, sterile legs, degree) the elements of each form reach the split count; the hatted
    elements have that rank in every fingerprint dimension of the selection and already in ``D = 6`` (two hatted
    dimensions: every hatted structure of the class is separated there, so a fit in ``D >= 6`` sees each of them;
    outside review, risk 4); every hatted monomial contains a hatted object, no four-dimensional one does."""
    expected = _expected_targets(model, basis)
    found: dict[tuple, list[int]] = {}
    for e in basis:
        found.setdefault((e.leg_class, e.sterile, e.degree), [0, 0])[0 if e.four_dimensional else 1] += 1
    for key, target in expected.items():
        assert tuple(found.get(key, (0, 0))) == target, key
        assert basis.targets[key] == target, key
        if target[1]:
            for D in (6, *basis.dimensions):
                assert basis.separation[key][D] == target[1], (key, D)
    for e in basis:
        monomials = e.functional.monomials()
        assert monomials, e.name
        hatted = [tn.is_evanescent(m.coefficient) for m in monomials]
        assert all(hatted) if e.hatted else not any(hatted), e.name


# ---------------------------------------------------------------------------------------------- (ii) targets
def test_ghost_zero_basis_meets_the_split_targets(sm, g0):
    _check_targets(sm, g0)
    assert sum(g0.four_dimensional) == sum(c.n_structures for c in leg_classes(sm, 0))
    assert not any(g0.sterile)
    assert all(e.hermiticity in ("self", "pair") and e.kind.startswith("hermitian") for e in g0)


def test_ghost_one_basis_meets_the_split_targets_on_some_classes(sm, g1_part):
    _check_targets(sm, g1_part)
    assert any(g1_part.sterile)
    assert all(e.hermiticity == "complex" and e.kind == "monomial" for e in g1_part)


@pytest.mark.slow
def test_full_ghost_one_basis_meets_the_split_targets(sm):
    """Gate (ii) on every one-family ghost-number-1 class and sterile variant, certified in both directions
    (``exhaustive``: the pool rank of every class, form, sterile variant and allowed degree equals the split count,
    and the multisets with a zero count have empty pools); names, digests and the manifest hash equal the golden
    manifest, which pins the totals (four-dimensional, hatted, one-sterile hatted)."""
    basis = all_order_basis(sm, 1, exhaustive=True)
    assert basis.exhaustive
    _check_targets(sm, basis)
    physical = leg_classes(sm, 1)
    assert sum(basis.four_dimensional) == sum(c.n_structures for c in physical)
    assert all(not e.four_dimensional for e in basis if e.sterile)  # the parity removes c chibar psi
    golden = json.loads(GOLDEN.read_text())["ghost_1"]
    assert [[e.name, e.digest] for e in basis] == golden["elements"]
    assert basis.manifest()["hash"] == golden["hash"]


@pytest.mark.slow
def test_full_ghost_zero_basis_is_certified_in_both_directions(sm, g0):
    """The pool rank of every ghost-number-0 class and degree equals the split count (``exhaustive``), and the
    elements are those of the plain selection: the four-dimensional total is the package's own count of
    :func:`leg_classes`, the hatted total the counter's."""
    basis = all_order_basis(sm, 0, exhaustive=True)
    assert basis.exhaustive
    assert [(e.name, e.digest) for e in basis] == [(e.name, e.digest) for e in g0]
    assert sum(basis.four_dimensional) == sum(c.n_structures for c in leg_classes(sm, 0))
    assert sum(basis.hatted) == sum(b for _, b in basis.targets.values())


# the units of the two-sided check in the default suite: a four-gluon and a two-gluon class, the two source
# classes, a fermion class with both sterile variants, a hatted-only class (F1 of the report), and chiral QED
EXHAUSTIVE_UNITS = {
    0: [("G", "G", "G", "G"), ("G", "G"), ("gh_W", "H", "src_H"), ("gh_G", "Q", "src_Q")],
    1: [("gh_G", "Q", "Qbar"), ("G", "gh_G", "Q", "Qbar"), ("G", "G", "W", "W", "gh_W"), ("G", "G", "gh_G")],
}


@pytest.mark.parametrize("ghost_number", [0, 1])
def test_representative_units_are_certified_in_both_directions(sm, qed, ghost_number):
    """No candidate lies outside the span of the selected elements (pool rank = split count) on representative
    units of ``sm_one_family`` and on all of chiral QED; the elements and names do not change."""
    units = EXHAUSTIVE_UNITS[ghost_number]
    plain = all_order_basis(sm, ghost_number, classes=units)
    checked = all_order_basis(sm, ghost_number, classes=units, exhaustive=True)
    assert checked.exhaustive and not plain.exhaustive
    assert [(e.name, e.digest) for e in checked] == [(e.name, e.digest) for e in plain]
    if ghost_number == 1:
        assert {e.class_token for e in checked if e.sterile} >= {"gh_G_Q~s_Qbar", "gh_G_Q_Qbar~s"}
    all_order_basis(qed, ghost_number, exhaustive=True)


def _undercounting(fields, change):
    """A wrong counter: :func:`split_structure_counts` with ``change(a, b) -> (a, b)`` applied to every degree of
    the classes ``fields``."""
    real = classes_module.split_structure_counts
    fields = {tuple(sorted(c)) for c in fields}

    def wrong(model, legs, max_degree, **kwargs):
        counts = real(model, legs, max_degree, **kwargs)
        if tuple(sorted(legs)) in fields:
            return tuple(change(a, b) for a, b in counts)
        return counts

    return wrong


@pytest.mark.parametrize(
    "ghost_number, cls, change, form",
    [
        # review probe A: one hatted structure less on a ghost-number-1 class with four legs
        (1, ("G", "gh_G", "Q", "Qbar"), lambda a, b: (a, max(b - 1, 0)), "hatted"),
        (0, ("G", "G"), lambda a, b: (max(a - 1, 0), b), "four-dimensional"),
        # a class counted empty: its multiset must have an empty pool
        (1, ("G", "G", "W", "W", "gh_W"), lambda a, b: (0, 0), "hatted"),
    ],
)
def test_an_undercounting_counter_is_caught(sm, monkeypatch, ghost_number, cls, change, form):
    """The selection alone cannot see a counter that gives too few structures (it stops at the count and meets it);
    the exhaustive check refuses it with a named error."""
    monkeypatch.setattr(classes_module, "split_structure_counts", _undercounting([cls], change))
    all_order_basis(sm, ghost_number, classes=[cls])  # one direction only: passes
    with pytest.raises(SplitCountError, match=form):
        all_order_basis(sm, ghost_number, classes=[cls], exhaustive=True)


@pytest.mark.parametrize("ghost_number", [0, 1])
def test_chiral_qed_basis_meets_the_split_targets(qed, ghost_number):
    basis = all_order_basis(qed, ghost_number)
    _check_targets(qed, basis)
    if ghost_number == 1:
        assert {e.class_token for e in basis if e.sterile} >= {"gh_X_P~s_Pbar", "gh_X_P_Pbar~s"}


def test_elements_are_independent_across_forms_and_variants(sm, g1_part):
    """Four-dimensional, hatted, physical and sterile elements of one class are jointly independent (exact rank in
    ``D = 8`` on the rows of the class)."""
    fp = Fingerprinter(sm, None, 8, seed=3)
    for cls in [("gh_G", "Q", "Qbar"), ("G", "gh_G", "Q", "Qbar"), ("G", "gh_G")]:
        elems = [e for e in g1_part if e.leg_class == cls]
        smp = fp.samples(cls, len(elems) + 6, salt=5)
        mat = np.stack([fp.functional(e.functional, smp) for e in elems], axis=1)
        from hepkit_renorm import linalg

        assert linalg.rank(mat, fp.field) == len(elems), cls


def test_classes_with_only_hatted_structures_are_covered(sm, g1_part):
    """Three ghost-number-1 classes (``c^W G G W W``, ``c^W W W W W``, ``c^W W W B B``) have no four-dimensional
    structure but one hatted structure each: they are not leg classes (four-dimensional) and are in the basis
    (``all_order_classes`` enumerates the multisets by their split counts)."""
    four = {c.fields for c in leg_classes(sm, 1, physical=False)}
    hatted_only = [c for c, v in all_order_classes(sm, 1) if c not in four]
    assert hatted_only
    for c in hatted_only:
        counts = split_structure_counts(sm, c, floor(dimension_bound(sm, 1) - sum(sm.fields[n].dimension for n in c)))
        assert not any(a for a, _ in counts) and any(b for _, b in counts)
    cls = ("G", "G", "W", "W", "gh_W")
    assert cls in hatted_only
    assert [e.form for e in g1_part if e.leg_class == cls] == ["e"]


def test_incomplete_selection_is_refused(sm):
    """Hatted structures vanish in four dimensions: a selection in ``D = 4`` cannot reach the hatted count."""
    with pytest.raises(IncompleteBasisError, match="hatted"):
        all_order_basis(sm, 0, classes=[("G", "G")], dimensions=(4,))


# ---------------------------------------------------------------------------------------------- (iii) Delta_1
def _delta1(model, cls):
    breaking = BRST(model).breaking
    key = sorted(cls)
    return LocalFunctional.integrate(
        Density.from_monomials(model.fields, [m for m in breaking.monomials() if sorted(m.fields()) == key])
    )


@pytest.mark.parametrize(
    "which, cls", [("sm", ("gh_G", "Q", "Qbar")), ("sm", ("gh_B", "L", "Lbar")), ("qed", ("gh_X", "P", "Pbar"))]
)
def test_delta1_lies_in_the_span(sm, qed, which, cls):
    """Gate (iii): ``Delta_1`` restricted to a fermion class lies in the span of the all-order basis in ``D = 6`` and
    ``8`` (on the parent commit, ``a5297e8d0``, the hatted candidates had no sterile chirality and the span check of
    ``scout_delta/evan_basis_probe.py`` failed on all three classes: ``bases_complete/parent_delta1_probe.log``). It
    needs the sterile elements: the physical part of the basis does not span it."""
    model = sm if which == "sm" else qed
    d1 = _delta1(model, cls)
    assert not d1.is_zero()
    basis = all_order_basis(model, 1, classes=[cls])
    for dims in ((6,), (8,), (6, 8)):
        assert basis.contains([d1], dimensions=dims), dims
    physical = AllOrderBasis(
        basis.model, basis.free, 1, False, [e for e in basis if not e.sterile], basis.targets, basis.dimensions
    )
    assert not physical.contains([d1], dimensions=(6, 8))


def test_sterile_candidates(sm):
    """``candidates(sterile=True)`` is the physical pool followed by every one-sterile pool; a source or a missing
    leg cannot be sterile."""
    legs = ("gh_G", "Q", "Qbar")
    phys = list(candidates(sm, legs, 1, hats=True, hatted_fields=True))
    left = list(candidates(sm, legs, 1, hats=True, hatted_fields=True, sterile=("Q",)))
    right = list(candidates(sm, legs, 1, hats=True, hatted_fields=True, sterile=("Qbar",)))
    both = list(candidates(sm, legs, 1, hats=True, hatted_fields=True, sterile=True))
    assert len(both) == len(phys) + len(left) + len(right)
    assert str(left[0].coefficient) != str(phys[0].coefficient)
    with pytest.raises(ValueError, match="sterile"):
        list(candidates(sm, ("gh_G", "Q", "src_Q"), 0, sterile=("src_Q",)))
    with pytest.raises(ValueError, match="sterile"):
        list(candidates(sm, legs, 0, sterile=("L",)))


# ---------------------------------------------------------------------------------------------- (iv) views
def test_counterterm_and_breaking_bases_are_the_four_dimensional_elements(sm, g0, g1_part):
    """Gate (iv): ``counterterm_basis`` is the four-dimensional part of ``B_0`` element for element (content
    digests, class by class), ``breaking_basis`` the physical four-dimensional part of ``B_1``."""

    def by_class(elements, key):
        out = {}
        for e in elements:
            out.setdefault(key(e), set()).add(element_digest(sm, e.functional))
        return out

    q = counterterm_basis(sm)
    assert by_class(q, lambda e: e.leg_class) == by_class([e for e in g0 if e.four_dimensional], lambda e: e.leg_class)
    classes = sorted(
        {e.leg_class for e in g1_part if any(x.four_dimensional for x in g1_part if x.leg_class == e.leg_class)}
    )
    n = breaking_basis(sm, classes=classes)
    assert by_class(n, lambda e: e.leg_class) == by_class(
        [e for e in g1_part if e.four_dimensional and not e.sterile and e.leg_class in classes], lambda e: e.leg_class
    )


def test_singular_basis_is_unchanged_and_spanned(sm, g0):
    """Gate (iv): the one-loop singular basis keeps its stage-A names, and every element of it (continued ``Q`` and
    evanescent ``E``) lies in the span of ``B_0`` (``D = 8, 10``)."""
    sing = singular_basis(counterterm_basis(sm))
    golden = json.loads((DATA / "stage_a_one_family_bases.json").read_text())
    assert [e.name for e in sing.evanescent] == golden["E"]
    assert [e.name for e in sing.continued] == golden["Q"]
    assert g0.contains([e.functional for e in sing.elements])


# ---------------------------------------------------------------------------------------------- (v) names
def test_names_do_not_depend_on_the_classes_enumerated(sm, g0):
    """Gate (v): the elements of four classes have the same names and digests in the full basis and in the basis
    restricted to them (today's enumeration names change: ``Q30[G Q Qbar]`` becomes ``Q6``)."""
    part = all_order_basis(sm, 0, classes=FOUR_CLASSES)
    full = {e.name: e.digest for e in g0.restrict(FOUR_CLASSES)}
    assert {e.name: e.digest for e in part} == full
    assert len(full) == len(part) > 4


def test_names_do_not_depend_on_the_generations(sm):
    """Gate (v): the operators are flavour free: three families and one family give the same names and digests
    (bosonic and flavoured classes), and so do ``toy_flavour`` (two generations) and its one-generation form."""
    classes = [("G", "G"), ("Q", "Qbar"), ("gh_G", "Q", "src_Q"), ("Q", "Ubar", "H")]
    three = all_order_basis(builtin_model("sm"), 0, classes=classes)
    one = all_order_basis(sm, 0, classes=classes)
    assert [(e.name, e.digest) for e in three] == [(e.name, e.digest) for e in one]
    toy = builtin_model("toy_flavour")
    for g in (0, 1):
        two = all_order_basis(toy, g)
        single = all_order_basis(flavour_free_model(toy), g)
        assert [(e.name, e.digest) for e in two] == [(e.name, e.digest) for e in single]
        assert any(e.flavour_legs for e in two) and not any(e.flavour_legs for e in single)


def test_names_are_unique_and_readable(sm, g0, g1_part):
    for basis in (g0, g1_part):
        names = basis.names
        assert len(set(names)) == len(names)
        assert all("__" not in n for n in names)
        for e in basis:
            assert e.name == f"{class_token(e.leg_class, e.sterile)}_{e.form}{e.name.rsplit('_', 1)[1][1:]}"
    tokens = {e.class_token for e in g1_part if e.leg_class == ("gh_G", "Q", "Qbar")}
    assert tokens == {"gh_G_Q_Qbar", f"gh_G_Q{STERILE_MARK}_Qbar", f"gh_G_Q_Qbar{STERILE_MARK}"}
    ranks = {}
    for e in g0:
        ranks.setdefault((e.class_token, e.form), []).append(int(e.name.rsplit("_", 1)[1][1:]))
    assert all(sorted(r) == list(range(1, len(r) + 1)) for r in ranks.values())


def test_name_collisions_are_refused():
    """Gate (v): a synthetic model whose ``_``-joins collide, and a field name with ``__``, raise a named error."""
    model = _model(COLLIDING)
    with pytest.raises(NameCollisionError, match="A_B_Bdag"):
        all_order_basis(model, 0, classes=[("A", "B", "Bdag"), ("A_B", "Bdag")])
    all_order_basis(model, 0, classes=[("A", "B", "Bdag")])
    bad = _model(COLLIDING.replace("A_B =", "A__B ="))
    with pytest.raises(NameCollisionError, match="__"):
        all_order_basis(bad, 0, classes=[("A", "B", "Bdag")])


def test_names_and_manifest_are_stable_across_processes(sm):
    """The digests and the manifest hash of a restricted basis are the same in a fresh interpreter (no dependence
    on label counters or symbol registration order)."""
    basis = all_order_basis(sm, 0, classes=FOUR_CLASSES)
    code = (
        "from hepkit_renorm import builtin_model\n"
        "from hepkit_renorm.bases import all_order_basis\n"
        f"b = all_order_basis(builtin_model('sm_one_family'), 0, classes={FOUR_CLASSES!r})\n"
        "import json\n"
        "print(json.dumps(b.manifest()))\n"
    )
    root = Path(__file__).resolve().parents[1]
    out = subprocess.run([sys.executable, "-c", code], cwd=root, capture_output=True, text=True, check=True)
    fresh = json.loads(out.stdout)
    diffs = [
        {k: (x[k], y[k]) for k in x if x[k] != y[k] and k != "density"}
        for x, y in zip(fresh["elements"], basis.manifest()["elements"])
        if any(x[k] != y[k] for k in x if k != "density")
    ]
    assert not diffs
    assert fresh["hash"] == basis.manifest()["hash"]
    manifest = basis.manifest()
    assert [r["name"] for r in manifest["elements"]] == basis.names
    assert all(len(r["digest"]) == 12 for r in manifest["elements"])


def test_names_and_digests_equal_the_golden_manifest(sm, g0, g1_part):
    """MODEL_REPRESENTATION 1.4 item 4 (no silent renumbering): the stable names, digests and manifest hash of
    ``B_0`` and of the ghost-number-1 classes of ``g1_part`` equal the committed golden manifest (the whole of
    ``B_1`` in the slow test). A change of the digest or of the fingerprints' samples fails here."""
    golden = json.loads(GOLDEN.read_text())
    assert golden["model"] == sm.name and golden["provenance"]
    assert [[e.name, e.digest] for e in g0] == golden["ghost_0"]["elements"]
    assert g0.manifest()["hash"] == golden["ghost_0"]["hash"]
    tokens = {e.class_token for e in g1_part}
    ref = {n: d for n, d in golden["ghost_1"]["elements"] if n.rsplit("_", 1)[0] in tokens}
    assert {e.name: e.digest for e in g1_part} == ref


def test_digests_do_not_depend_on_the_fingerprinter_defaults(sm, g0, monkeypatch):
    """The digest fixes its prime, seed and dimension itself: another default prime of the fingerprinter (a fresh
    model object, so nothing is cached) gives the same digests."""
    monkeypatch.setattr(fingerprint_module, "default_field", second_field)
    assert Fingerprinter(sm).field.p == second_field().p
    fresh = builtin_model("sm_one_family")
    for e in g0.restrict(FOUR_CLASSES):
        assert element_digest(fresh, e.functional) == e.digest, e.name


# ---------------------------------------------------------------------------------------------- (vi) change of basis
def _gaussian(z: tuple[Fraction, Fraction]) -> Expression:
    re, im = z
    return Expression.num(re.numerator) / re.denominator + tn.I * Expression.num(im.numerator) / im.denominator


def test_change_of_basis_from_the_continued_q(sm):
    """Gate (vi): the continued one-loop ``Q`` (the coordinates of today's ``deltaS1``) in the barred
    representatives plus hatted elements, exactly: ``sum_alpha M[k, alpha] B_alpha - Qcont_k`` vanishes in ``D = 6``
    and ``12`` on other samples; the four-dimensional part of each row is the unit vector of the barred element equal
    to ``Q_k`` (same content digest); the bosonic elements with a metric get hatted coordinates."""
    basis = all_order_basis(sm, 0, classes=BOSONIC_CLASSES)
    q = counterterm_basis(sm, classes=BOSONIC_CLASSES)
    conts = [continuation(e) for e in q]
    m = basis.change_of_basis(conts, dimensions=(8,))
    canon = [e.digest for e in basis]
    checks = [Fingerprinter(sm, None, D, seed=9) for D in (6, 12)]
    hatted_rows = 0
    for k, (qe, cont) in enumerate(zip(q, conts)):
        for a, e in enumerate(basis):
            if e.four_dimensional:
                unit = (Fraction(1), Fraction(0)) if canon[a] == element_digest(sm, qe.functional) else (0, 0)
                assert m[k, a] == unit, (qe.name, e.name)
        hatted_rows += any(m[k, a] != (0, 0) for a, e in enumerate(basis) if e.hatted)
        combo = Density(sm.fields)
        for a, e in enumerate(basis):
            if m[k, a] != (0, 0):
                combo = combo + e.functional.scale(_gaussian(m[k, a]))
        diff = LocalFunctional.integrate(combo - cont.functional)
        for fp in checks:
            assert fp.vanishes(diff, samples_per_class=6, salt=4), qe.name
    assert hatted_rows > 0


# ---------------------------------------------------------------------------------------------- (vii) flavour
def _evaluate(expr: Expression, model, values: dict, p: int) -> int:
    """An expression in the matrix entries ``y(i, j)`` / ``conj(y(i, j))`` (1-based) at given entries, in GF(p)."""
    t = expr.get_type()
    if t == AtomType.Num:
        q = Fraction(expr.to_canonical_string())
        return q.numerator % p * pow(q.denominator, p - 2, p) % p
    if t == AtomType.Add:
        return sum(_evaluate(a, model, values, p) for a in expr) % p
    if t == AtomType.Mul:
        out = 1
        for a in expr:
            out = out * _evaluate(a, model, values, p) % p
        return out
    if t == AtomType.Pow:
        base, ex = list(expr)
        return pow(_evaluate(base, model, values, p), int(ex.to_canonical_string()), p)
    if t == AtomType.Fn:
        conj = expr.get_name() == "symbolica::conj"
        inner = next(iter(expr)) if conj else expr
        i, j = (int(a.to_canonical_string()) for a in inner)
        return int(values[(inner.get_name(), conj)][i - 1, j - 1])
    raise ValueError(f"unexpected atom {expr}")


def test_flavour_components_reproduce_the_structure_values():
    """Gate (vii): for every word-basis element of ``toy_flavour`` (two generations, words of order 2), the
    components ``W_ij`` contracted with the flavour vectors of the samples equal ``structure_values`` (exact, per
    sample, with the samples' random matrices)."""
    toy = builtin_model("toy_flavour")
    words = operator_basis(toy, 0, order=2)
    basis = all_order_basis(toy, 0)
    fp = Fingerprinter(toy)
    algebra = FlavourAlgebra(toy)
    p = fp.field.p
    checked = 0
    parents = []
    for e in words:
        comps = basis.flavour_components(e)
        smp = fp.samples(e.leg_class, 3, salt=8)
        roles = [flavour_role(toy, leg.field) for leg in smp.legs]
        starts = [smp.flavours[j] for j, r in enumerate(roles) if r == "start"]
        ends = [smp.flavours[j] for j, r in enumerate(roles) if r == "end"]
        ref = structure_values(algebra, fp, e.flavour, smp, starts, ends)
        for s in range(smp.n):
            values = {}
            for name in toy.flavour_matrices:
                sym = toy.param(name).get_name()
                values[(sym, False)] = fp.matrix_values(name, False, smp)[s]
                values[(sym, True)] = fp.matrix_values(name, True, smp)[s]
            total = 0
            for comp, w in comps.items():
                vec = 1
                for leg, c in enumerate(comp):
                    v = (starts + ends)[leg][s]
                    vec = vec * int(v[c - 1]) % p
                total = (total + vec * _evaluate(w, toy, values, p)) % p
            assert total == int(ref[s]) % p, e.name
        checked += bool(e.flavour.degree)
        # the flavour-free operator of the word element
        parents.append(basis.parent_functional(e))
        assert not parents[-1].is_zero(), e.name
    assert checked > 0
    assert basis.contains(parents)


def _rebuild(model, basis: AllOrderBasis, element, order: int) -> LocalFunctional:
    """``sum_ij W_ij M^{ij}`` (plus its hermitian conjugate when ``W`` is not self-conjugate) on the flavoured
    model, from the parent ``M = basis.parent_functional(element)``: each occurrence of a flavoured leg gets its
    flavour slot back and the word ``W`` of the element is contracted with the flavour labels (the tensor whose
    components are :meth:`AllOrderBasis.flavour_components`)."""
    flavour = FlavourStructures(model, order)
    monos = []
    for m in basis.parent_functional(element).monomials():
        occs = tuple(
            Occurrence(o.field, o.slots + (tn.fresh(model.fields[o.field].slots[-1].space),), o.derivatives)
            if flavour_role(model, o.field)
            else o
            for o in m.occurrences
        )
        monos.append(flavour.attach(Monomial(m.coefficient, occs), element.flavour))
    rebuilt = Density.from_monomials(model.fields, monos)
    if element.flavour.conjugate() != element.flavour:
        rebuilt = rebuilt + rebuilt.conjugate()
    return LocalFunctional.integrate(rebuilt)


def _check_parents(model, words, basis: AllOrderBasis, order: int) -> int:
    """Every word element equals its rebuild from the parent and the word (exact fingerprints in ``D = 4`` on every
    class, flavoured samples); the number of elements with a non-trivial word."""
    fp = Fingerprinter(model, None, 4, seed=5)
    nontrivial = 0
    for e in words:
        diff = LocalFunctional.integrate(e.functional - _rebuild(model, basis, e, order))
        assert fp.vanishes(diff, samples_per_class=6, salt=3), e.name
        nontrivial += bool(e.flavour.degree)
    return nontrivial


def test_word_elements_are_rebuilt_from_their_parents():
    """Review M3: the relation that the writer uses for open-index coefficients, ``element = sum_ij W_ij M^{ij}``
    (+ h.c. for a word that is not self-conjugate), holds exactly for every word-basis element of ``toy_flavour``
    (words of order 2); a parent with another normalisation or the wrong terms fails. The parents' coordinates have
    the same stable names in the basis of the flavoured model and of its one-generation form (gate (v))."""
    toy = builtin_model("toy_flavour")
    words = operator_basis(toy, 0, order=2)
    basis = all_order_basis(toy, 0)
    assert _check_parents(toy, words, basis, 2) > 0
    single = all_order_basis(flavour_free_model(toy), 0)
    parents = [basis.parent_functional(e) for e in words]
    two, one = basis.coordinates(parents), single.coordinates(parents)
    for k, e in enumerate(words):
        named_two = {basis.names[a]: int(v) for a, v in enumerate(two[k]) if v}
        named_one = {single.names[a]: int(v) for a, v in enumerate(one[k]) if v}
        assert named_two == named_one and named_two, e.name


def test_three_family_yukawa_and_source_words_are_rebuilt_from_their_parents():
    """Review M3 on the three-family Standard Model: the word elements of a Yukawa class (``W = y_u``, not
    self-conjugate: the hermitian conjugate part is the ``W^dagger`` half) and of a source class (``W = 1``)."""
    three = builtin_model("sm")
    classes = [("Q", "Ubar", "H"), ("gh_G", "Q", "src_Q")]
    words = operator_basis(three, 0, classes=classes)
    basis = all_order_basis(three, 0, classes=classes)
    assert any(e.flavour.degree == 0 for e in words)
    assert _check_parents(three, words, basis, 1) > 0


def test_hermiticity_kinds_and_components(sm):
    """Gate (vii): with three families a Yukawa class and a source class are ``"pair"`` with ``2 x 9`` real
    components, a fermion kinetic class ``"self"`` (components ``i <= j`` of a hermitian matrix, 9 real); the real
    dimension of ``B_0^4`` with open flavour indices is the sum over the elements of ``N_f^(flavoured legs)``."""
    three = builtin_model("sm")
    yukawa = ("Q", "Ubar", "H")
    source = ("gh_G", "Q", "src_Q")
    kinetic = ("Q", "Qbar")
    basis = all_order_basis(three, 0, classes=[yukawa, source, kinetic])
    order = three.fields.order
    for cls, kind in ((yukawa, "pair"), (source, "pair"), (kinetic, "self")):
        unit = {tuple(sorted(cls, key=order)), conjugate_fields(three, cls)}
        elems = [e for e in basis if e.leg_class in unit and e.four_dimensional]
        assert elems and all(e.hermiticity == kind for e in elems), cls
        assert all(len(e.flavour_legs) == 2 for e in elems)
        if kind == "pair":
            assert sorted(e.kind for e in elems) == ["hermitian+", "hermitian-"]
            assert all(len(basis.components(e)) == 9 for e in elems)
        else:
            assert all(len(basis.components(e)) == 6 for e in elems)
            assert all(all(i <= j for i, j in basis.components(e)) for e in elems)
    b4 = AllOrderBasis(three, basis.free, 0, True, [e for e in basis if e.four_dimensional], {}, basis.dimensions)
    assert b4.real_dimension() == 9 * len(b4)
    one = all_order_basis(sm, 0, classes=[kinetic])
    assert one.components(one[0]) == [()]


@pytest.mark.slow
def test_real_dimension_with_open_flavour():
    """MODEL_REPRESENTATION 1.3: the real dimension of ``B_0`` for three families with open flavour indices equals
    the counter's four-dimensional count times ``N_f^2`` on flavoured classes plus the hatted count (no hatted
    element has a flavoured leg)."""
    three = builtin_model("sm")
    basis = all_order_basis(three, 0)
    free = basis.free
    bound = dimension_bound(free, 0)
    expected = 0
    for c in leg_classes(free, 0):
        counts = split_structure_counts(free, c.fields, floor(bound - c.dimension))
        flavoured = sum(1 for n in c.fields if flavour_role(three, n))
        expected += sum(a for a, _ in counts) * three.generations**flavoured + sum(b for _, b in counts)
    assert basis.real_dimension() == expected
    assert not any(e.flavour_legs for e in basis if e.hatted)
