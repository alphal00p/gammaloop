"""The Standard Model with three families (models/sm.toml): gates of the algebraic end of the recipe.

Golden data (origin in ``tests/data/README.md``) from a driver run ``renormalise("sm")``: ``sm_order_data.json.gz``
(the matched loop data ``C`` and ``X_1``), ``sm_store.json.gz`` (the order store) and ``sm_solve_golden.json`` (the
renormalisation constants, beta functions and anomalous dimensions as flavour tensors).

Default (fast, on the golden data):

* the one-loop beta functions of ``g_s, g, g'``, of the matrices ``y_u, y_d, y_e``, of ``lambda`` and ``m2``
  against the general one-loop formulas (Luo, Wang, Xiao; Machacek, Vaughn) with the dictionary of
  ``literature_rge.py`` (verified at one family against the report's beta functions in ``test_solve_flavour.py``),
  exactly at random points and random independent matrices and conjugates;
* the anomalous dimensions have the expected words, ``gamma_H`` the traces of ``Y_2``;
* on diagonal matrices ``DeltaS^(1)`` and ``b_d DeltaS^(1)`` are the sum over the families of the report's (stage A's
  entries): with one non-zero family and with three different families;
* spurion covariance of ``deltaS^(1)``, ``DeltaS^(1)``, ``b_d DeltaS^(1)``;
* the flavour structures of the restoring counterterm (the new results beyond the report).

Slow (``--runslow``, about 30 min on the loaded host: the three-family bases, the breaking analysis): the
algebra recomputed from ``C`` and ``X_1``, equal to the golden data; closure (rank 450), ``b X = 0``, no anomaly,
uniqueness with the 121 closed directions removed as 76 / 12 / 20 / 13 by (N1)-(N4) (the hand count of DESIGN
sec. 9).
"""

import gzip
import json
from fractions import Fraction

import numpy as np
import pytest
from conftest import DATA
from flavour_reduction import compare
from literature_rge import P, evaluate_tensor, sm_one_loop
from symbolica import Expression
from test_solve_flavour import _covariant

from hepkit_renorm import LocalFunctional, builtin_model
from hepkit_renorm.brst import BRST
from hepkit_renorm.fingerprint import is_zero
from hepkit_renorm.matching import (
    FunctionalData,
    OrderContext,
    anomalous_dimensions,
    beta_functions,
    match_breaking,
    match_singular,
)
from hepkit_renorm.parametric import monomial_exponents as _monomial_exponents
from hepkit_renorm.st_solve import solve_restoring
from hepkit_renorm.store import OrderStore

pytestmark = pytest.mark.requires_licence

SCALARS = ("g_s", "g", "gp", "lambda", "m2")
PI2 = Expression.num(16) * Expression.PI**2


@pytest.fixture(scope="module")
def sm3():
    return builtin_model("sm")


@pytest.fixture(scope="module")
def golden():
    return json.loads((DATA / "sm_solve_golden.json").read_text())


@pytest.fixture(scope="module")
def store3(sm3):
    return OrderStore.from_json(sm3, gzip.decompress((DATA / "sm_store.json.gz").read_bytes()).decode())


@pytest.fixture(scope="module")
def store1(sm):
    return OrderStore.from_json(sm, gzip.decompress((DATA / "sm_one_family_store.json.gz").read_bytes()).decode())


def _unit(store, name):
    """The entry without the loop factor ``1/(16 pi^2)`` (its leading Laurent coefficient)."""
    e = store.entry(name)
    return LocalFunctional.integrate(e.coefficient(min(e.laurent)).scale(PI2))


def _polynomials(per):
    """``{structure: expression string}`` -> ``{structure: {exponents over SCALARS: Fraction}}``."""
    syms = [Expression.parse(n) for n in SCALARS]
    out = {}
    for key, text in per.items():
        out[key] = {
            _monomial_exponents(mono, syms): Fraction(coeff.to_canonical_string())
            for mono, coeff in Expression.parse(text).expand().coefficient_list(*syms)
        }
    return out


def _check_literature(beta, seed):
    rng = np.random.default_rng(seed)
    nf = 3
    y = {k: rng.integers(1, P, size=(nf, nf)).astype(object) for k in ("y_u", "y_d", "y_e")}
    ybar = {k: rng.integers(1, P, size=(nf, nf)).astype(object) for k in ("y_u", "y_d", "y_e")}
    point = {n: int(rng.integers(2, P)) for n in SCALARS}
    lit = sm_one_loop(nf, y, ybar, *(point[n] for n in SCALARS))
    assert lit["tensor_consistent"]
    for name in SCALARS:
        assert evaluate_tensor(beta[name], SCALARS, point, y, ybar, nf) % P == lit[name], name
    for name in ("y_u", "y_d", "y_e"):
        # theirs is the beta function of conj(y): ours conjugated (y <-> conj(y), i -> -i in the coefficients)
        conj = {
            k: {e: ((c[0], -c[1]) if isinstance(c, tuple) else c) for e, c in p.items()} for k, p in beta[name].items()
        }
        got = evaluate_tensor(conj, SCALARS, point, ybar, y, nf)
        assert not np.any((np.asarray(got, dtype=object) - lit["conj:" + name]) % P), name


def _strings(ctx, tensors):
    return {k: {w: str(ctx.space.expression(p)) for w, p in v.items()} for k, v in tensors.items()}


# ---------------------------------------------------------------------------------------------- golden (fast)
@pytest.mark.parametrize("seed", [1, 2])
def test_beta_functions_against_the_literature(golden, seed):
    _check_literature({k: _polynomials(v) for k, v in golden["beta"].items()}, seed)


def test_beta_functions_negative_control(golden):
    """A changed coefficient of one matrix word is detected by the literature comparison."""
    beta = {k: _polynomials(v) for k, v in golden["beta"].items()}
    beta["y_u"]["[y_d y_d^dag y_u]_(0,0)"] = {(0,) * 5: Fraction(3, 2)}
    with pytest.raises(AssertionError, match="y_u"):
        _check_literature(beta, 1)


def test_anomalous_dimensions(golden):
    """``gamma_f`` with the words of ``Y_2(F)`` (``Q``: ``(y_u y_u^dag + y_d y_d^dag)/2``, ``U``: ``y_u^dag y_u``,
    ``E``: ``y_e^dag y_e``), ``gamma_H`` with ``Y_2 = Tr(3 y_u y_u^dag + 3 y_d y_d^dag + y_e y_e^dag)``."""
    g = golden["gamma"]
    assert {k: v for k, v in g["Q"].items() if k != "1"} == {"[y_d y_d^dag]_(0,0)": "1/2", "[y_u y_u^dag]_(0,0)": "1/2"}
    assert {k: v for k, v in g["U"].items() if k != "1"} == {"[y_u^dag y_u]_(0,0)": "1"}
    assert {k: v for k, v in g["E"].items() if k != "1"} == {"[y_e^dag y_e]_(0,0)": "1"}
    assert {k: v for k, v in g["H"].items() if k != "1"} == {
        "Tr(y_d y_d^dag)": "3",
        "Tr(y_e y_e^dag)": "1",
        "Tr(y_u y_u^dag)": "3",
    }


@pytest.mark.parametrize("families", [((3, 5, 7), (0, 0, 0), (0, 0, 0)), ((3, 5, 7), (11, 13, 17), (19, 23, 29))])
@pytest.mark.parametrize("entry", ["DeltaS1", "bd_DeltaS1"])
def test_restoring_reduces_to_the_report_on_diagonal_matrices(sm, sm3, store1, store3, entry, families):
    """On diagonal Yukawa matrices (``(y_u, y_d, y_e)`` per family) the three-family entry is the sum over the
    families of stage A's (the report's) entry, per family on the classes with fermion legs, zero between different
    families (``flavour_reduction``)."""
    f1, f3 = _unit(store1, entry), _unit(store3, entry)
    classes = sorted(set(f1.leg_classes()) | set(f3.leg_classes()))
    classes = [c for c in classes if not any(sm.fields[n].kind in ("auxiliary", "antighost") for n in c)]
    scalars = {"g_s": 2, "g": 3, "gp": 5, "lambda": 7, "m2": 11, "xi": 1}
    fams = [dict(zip(("y_u", "y_d", "y_e"), f)) for f in families]
    assert compare(sm, sm3, f1, f3, classes, scalars, fams) == []


@pytest.mark.parametrize("entry", ["deltaS1", "DeltaS1", "bd_DeltaS1"])
def test_spurion_covariance(sm3, store3, entry):
    assert _covariant(sm3, _unit(store3, entry))


def test_flavour_structures_of_the_restoring_counterterm(sm3, store3):
    """The restoring counterterm in the general Yukawa matrices: the fermion-gauge vertices carry the words of the
    field-renormalisation matrices of their multiplet (``Q``: ``y_u y_u^dag``, ``y_d y_d^dag``; ``U``:
    ``y_u^dag y_u``; ``D``: ``y_d^dag y_d``; ``L``: ``y_e y_e^dag``; ``E``: ``y_e^dag y_e``; the ``W L Lbar`` vertex
    none), the Higgs-gauge classes traces; nothing with an abelian ghost (N4)."""
    ds = _unit(store3, "DeltaS1")

    def text(cls):
        key = sorted(cls)
        return " ".join(m.coefficient.to_canonical_string() for m in ds.monomials() if sorted(m.fields()) == key)

    for cls, words in (
        (("G", "Q", "Qbar"), ("y_u", "y_d")),
        (("B", "U", "Ubar"), ("y_u",)),
        (("B", "D", "Dbar"), ("y_d",)),
        (("W", "L", "Lbar"), ()),
        (("B", "L", "Lbar"), ("y_e",)),
        (("B", "E", "Ebar"), ("y_e",)),
        (("W", "H", "Hdag"), ("y_u", "y_d", "y_e")),
    ):
        t = text(cls)
        assert t, cls
        for y in ("y_u", "y_d", "y_e"):
            assert (y in t) == (y in words), (cls, y)
    assert not any("gh_B" in c for c in ds.leg_classes())


# ---------------------------------------------------------------------------------------------- recomputed (slow)
@pytest.fixture(scope="module")
def ctx(sm3):
    return OrderContext(sm3, brst=BRST(sm3))


@pytest.fixture(scope="module")
def data(sm3):
    doc = json.loads(gzip.decompress((DATA / "sm_order_data.json.gz").read_bytes()))["orders"][0]
    return {k: LocalFunctional(sm3.fields, Expression.parse(doc[k]), _canonical=True) for k in ("C", "X")}


@pytest.mark.slow
def test_recomputed_algebra(ctx, data, golden, store3):
    brst = ctx.brst
    singular = match_singular(ctx, FunctionalData(brst, counterterm=data["C"]))
    assert singular.closure_rank == 450 and not singular.unmatched_directions
    assert _strings(ctx, singular.matrices()) == golden["constants"]
    assert _strings(ctx, beta_functions(singular)) == golden["beta"]
    assert _strings(ctx, anomalous_dimensions(singular)) == golden["gamma"]
    breaking = match_breaking(ctx, FunctionalData(brst, breaking=data["X"]))
    assert breaking.closed and not breaking.anomaly.anomalous
    restoring = solve_restoring(ctx, FunctionalData(brst, breaking=data["X"]))
    assert restoring.unique and restoring.closed == 121
    assert [(c.name, c.fixed, c.relaxed) for c in restoring.conditions] == [
        ("N1", 76, False),
        ("N2", 12, False),
        ("N3", 20, False),
        ("N4", 13, False),
    ]
    ds = restoring.functional()
    assert is_zero(ctx.model, LocalFunctional.integrate(brst.b(ds) + data["X"]), dimensions=(4,))
    assert is_zero(ctx.model, LocalFunctional.integrate(ds - _unit(store3, "DeltaS1")), dimensions=(4,))
