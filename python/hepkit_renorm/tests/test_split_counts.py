"""The split counter ``classes.split_structure_counts`` (WORKPACKAGES bases_complete, gate (i) and (viii)).

The counter is the character count of the regularised (BMHV) operator space, ``SO(4) x SO(2r + 1)`` tori with a
hatted Clifford factor on fermion lines (``general/m_basis.md``; MODEL_REPRESENTATION 1.3). Its four-dimensional part
must equal the package's own count (:func:`hepkit_renorm.classes.structure_counts`, a different Weyl integration)
class by class and degree by degree, and the hatted part must not depend on the rank ``r`` once ``2r + 1`` exceeds
twice the largest number of vector objects of a class (stable range: ``r = 4`` and ``r = 5`` agree). Totals are
compared between the two ranks, never typed in.
"""

from __future__ import annotations

from fractions import Fraction
from math import floor

import pytest

from hepkit_renorm import builtin_model, model_from_dict
from hepkit_renorm import spec as spec_module
from hepkit_renorm.bases import sterile_variants
from hepkit_renorm.classes import (
    allowed_dimensions,
    dimension_bound,
    leg_classes,
    split_structure_counts,
    structure_counts,
)
from hepkit_renorm.spec import OddDimensionError, check_parameter_dimensions, parameter_dimensions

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


def _variants(model, ghost_number):
    """``(class, sterile, max degree)`` of every class of ``leg_classes(physical=False)``; one-sterile variants at
    ghost number 1."""
    bound = dimension_bound(model, ghost_number)
    out = []
    for c in leg_classes(model, ghost_number, physical=False):
        max_degree = floor(bound - c.dimension)
        out.append((c.fields, (), max_degree))
        if ghost_number == 1:
            out += [(c.fields, v, max_degree) for v in sterile_variants(model, c.fields)]
    return out


def _totals(model, ghost_number, rank):
    tot = {"four": 0, "hatted": 0, "sterile_four": 0, "sterile_hatted": 0}
    per = {}
    for fields, sterile, max_degree in _variants(model, ghost_number):
        counts = split_structure_counts(model, fields, max_degree, sterile=sterile, hatted_rank=rank)
        per[(fields, sterile)] = counts
        prefix = "sterile_" if sterile else ""
        tot[prefix + "four"] += sum(a for a, _ in counts)
        tot[prefix + "hatted"] += sum(b for _, b in counts)
    return tot, per


@pytest.fixture(scope="module")
def counts_one_family(sm):
    return {(g, r): _totals(sm, g, r) for g in (0, 1) for r in (4, 5)}


@pytest.mark.parametrize("ghost_number", [0, 1])
def test_four_dimensional_counts_equal_the_package_counts(sm, ghost_number, counts_one_family):
    """Gate (i): on every physical one-family class of ghost number 0 and 1, degree by degree, the counter's
    four-dimensional part equals :func:`structure_counts` (the classes of ``leg_classes``, physical legs)."""
    _, per = counts_one_family[(ghost_number, 4)]
    physical = leg_classes(sm, ghost_number)
    assert physical
    for c in physical:
        four = tuple(a for a, _ in per[(c.fields, ())])
        assert four == c.structures == structure_counts(sm, c.fields, len(c.structures) - 1), c.fields
    # the classes with full Dirac spinors that are not physical classes have no physical structure
    names = {c.fields for c in physical}
    for (fields, sterile), counts in per.items():
        if not sterile and fields not in names:
            assert not any(a or b for a, b in counts), fields


@pytest.mark.parametrize("ghost_number", [0, 1])
def test_split_counts_are_stable_in_the_hatted_rank(ghost_number, counts_one_family):
    """Gate (i): ``r = 4`` and ``r = 5`` give the same split counts on every class and sterile variant, and so the
    same totals. Over the classes of ``leg_classes(physical=False)`` these are 109 + 100 at ghost number 0 and
    353 + 484 + 110 sterile at ghost number 1 (``general/m_basis.md``); the all-order basis has 487 hatted ghost-1
    elements, because three ghost-1 classes have only a hatted structure and are not leg classes
    (``test_bases_complete.py::test_classes_with_only_hatted_structures_are_covered``). The totals are pinned by the
    golden manifest of ``test_bases_complete.py``, not typed here."""
    tot4, per4 = counts_one_family[(ghost_number, 4)]
    tot5, per5 = counts_one_family[(ghost_number, 5)]
    assert per4 == per5
    assert tot4 == tot5
    assert tot4["hatted"] > 0
    if ghost_number == 0:
        assert tot4["sterile_four"] == tot4["sterile_hatted"] == 0
    else:
        # the four-dimensional one-sterile structures (c chibar psi, dimension 4) have odd dimension
        assert tot4["sterile_four"] == 0 and tot4["sterile_hatted"] > 0


def test_counts_below_the_stable_range_are_refused(sm):
    with pytest.raises(ValueError, match="stable range"):
        split_structure_counts(sm, ("G", "G"), 2, hatted_rank=3)


def test_sterile_leg_must_be_a_fermion_leg(sm):
    with pytest.raises(ValueError, match="sterile"):
        split_structure_counts(sm, ("gh_G", "Q", "Qbar"), 1, sterile=("gh_G",))
    with pytest.raises(ValueError, match="sterile"):
        split_structure_counts(sm, ("gh_G", "Q", "src_Q"), 0, sterile=("src_Q",))


def test_odd_number_of_spinor_legs_has_no_structure(sm):
    assert split_structure_counts(sm, ("G", "G", "Q"), 0) == ((0, 0),)


def test_chiral_qed_counts():
    """The counter on chiral QED: ranks 4 and 5 agree; the four-dimensional part equals the package's count at every
    allowed dimension. Massless chiral QED has no dimensionful parameter, so only dimension ``D_g`` is allowed: the
    package's photon mass structure ``X X`` (dimension 2, which its four-dimensional count keeps) has no
    coefficient in a massless theory and is not in the all-order basis."""
    qed = model_from_dict(__import__("tomllib").loads(CHIRAL_QED))
    dropped = 0
    for g in (0, 1):
        tot4, per4 = _totals(qed, g, 4)
        tot5, per5 = _totals(qed, g, 5)
        assert per4 == per5
        allowed = allowed_dimensions(qed, g)
        assert allowed == frozenset({dimension_bound(qed, g)})
        for c in leg_classes(qed, g):
            for k, ((a, _), ref) in enumerate(zip(per4[(c.fields, ())], c.structures)):
                if c.dimension + k in allowed:
                    assert a == ref, (c.fields, k)
                else:
                    assert a == 0
                    dropped += ref
    assert dropped > 0


# ---------------------------------------------------------------------------------------------- dimensions
def test_parameter_dimensions_are_derived(sm):
    """The dimensions come from the terms each parameter multiplies; in the Standard Model only ``m2`` is
    dimensionful."""
    dims = parameter_dimensions(sm)
    assert {n for n, v in dims.items() if v} == {"m2"}
    assert dims["m2"] == 4 - sm.fields["H"].dimension - sm.fields["Hdag"].dimension
    for name in ("g_s", "g", "gp", "lambda", "y_u", "xi"):
        assert dims[name] == 0


def test_allowed_dimensions_from_the_parameters(sm):
    """Gate (viii): with even parameter dimensions the allowed dimensions are ``D_g - 2j``; a dimension-1 parameter
    (passed explicitly) allows every integer dimension below the bound, so the odd one-sterile structures that the
    parity drops come back."""
    for g in (0, 1):
        bound = dimension_bound(sm, g)
        default = allowed_dimensions(sm, g)
        assert default == frozenset(bound - 2 * j for j in range(int(bound) // 2 + 1))
        odd = allowed_dimensions(sm, g, parameter_dimensions_={**parameter_dimensions(sm), "kappa": Fraction(1)})
        assert odd == frozenset(bound - j for j in range(int(bound) + 1))
    legs = ("gh_G", "Q", "Qbar")
    parity = split_structure_counts(sm, legs, 1, sterile=("Q",))
    derived = split_structure_counts(sm, legs, 1, sterile=("Q",), parameter_dimensions_={"kappa": 1, "m2": 2})
    # the dimension-4 structure c chibar psi (degree 0) is dropped by the parity and kept with kappa
    assert parity[0][0] == 0 and derived[0][0] > 0
    assert parity[1] == derived[1]


def test_odd_dimension_parameter_is_refused(sm, monkeypatch):
    """Gate (viii): ``spec.py`` refuses a parameter of odd dimension with a named error, directly and on the default
    path of the counter (the model's derived dimensions)."""
    with pytest.raises(OddDimensionError, match="kappa"):
        check_parameter_dimensions(sm, {"kappa": Fraction(1)})
    with pytest.raises(OddDimensionError, match="kappa"):
        check_parameter_dimensions(sm, {"kappa": Fraction(1, 2)})
    check_parameter_dimensions(sm)
    monkeypatch.setattr(spec_module, "parameter_dimensions", lambda model: {"kappa": Fraction(3)})
    with pytest.raises(OddDimensionError, match="kappa"):
        allowed_dimensions(sm, 0)
    with pytest.raises(OddDimensionError, match="kappa"):
        split_structure_counts(sm, ("G", "G"), 2)


def test_builtin_models_have_even_parameter_dimensions():
    for name in ("sm_one_family", "sm", "toy_flavour"):
        model = builtin_model(name)
        assert all(v.denominator == 1 and v.numerator % 2 == 0 for v in parameter_dimensions(model).values())
