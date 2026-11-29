"""The flavour run checks (hepkit_renorm.flavour_checks and driver.flavour_checks) on golden data: the three-family
order store and ``X_1`` of a driver run (``sm_store.json.gz``, ``sm_order_data.json.gz``) against stage A's
one-family store and order data (``sm_one_family_store.json.gz``, ``sm_one_family_order_data.json.gz``; origins in
``tests/data/README.md``).

* spurion covariance holds for the counterterms and fails for a non-covariant functional (``y_d y_d^T`` in place of
  ``y_d y_d^dag``);
* on diagonal matrices the restoring counterterm is the full family sum of stage A's; the singular counterterm is
  not (gauge and scalar loops do not scale with the families), only its flavour-dependent part is, and the check
  sees the difference;
* the reference run is validated (one generation, same fields and parameters), and the driver's flavour checks of
  order 1 pass on the golden data.
"""

from __future__ import annotations

import gzip
import json

import pytest
from conftest import DATA
from symbolica import Expression

from hepkit_renorm import LocalFunctional, builtin_model, model_from_dict
from hepkit_renorm.driver import ReferenceRun, RunOptionsError, flavour_checks
from hepkit_renorm.flavour_checks import covariance, diagonal_reduction, reference_mismatch
from hepkit_renorm.orders import loop_factor
from hepkit_renorm.store import OrderStore

pytestmark = pytest.mark.requires_licence

SCALARS = {"g_s": 2, "g": 3, "gp": 5, "lambda": 7, "m2": 11, "xi": 1}
FAMILIES = [{"y_u": 3, "y_d": 5, "y_e": 7}, {"y_u": 11, "y_d": 13, "y_e": 17}, {"y_u": 19, "y_d": 23, "y_e": 29}]


@pytest.fixture(scope="module")
def sm3():
    return builtin_model("sm")


def _text(name: str) -> str:
    return gzip.decompress((DATA / name).read_bytes()).decode()


@pytest.fixture(scope="module")
def store3(sm3):
    return OrderStore.from_json(sm3, _text("sm_store.json.gz"))


@pytest.fixture(scope="module")
def store1(sm):
    return OrderStore.from_json(sm, _text("sm_one_family_store.json.gz"))


def _unit(store, name):
    e = store.entry(name)
    return LocalFunctional.integrate(e.coefficient(min(e.laurent)).scale(loop_factor(-e.loop_order)))


def test_covariance_and_a_negative_control(sm3, store3):
    ds = _unit(store3, "DeltaS1")
    check = covariance(sm3, ds)
    assert check.passed and check.nonzero == check.classes == 38
    text = ds.expr.to_canonical_string()
    conj = "conj(hepkit_renorm_cparam::{}::y_d("
    assert conj in text
    transposed = LocalFunctional(sm3.fields, Expression.parse(text.replace(conj, "(hepkit_renorm_cparam::{}::y_d(")))
    bad = covariance(sm3, transposed)
    assert not bad.passed and {"G", "Q", "Qbar"} in [set(c) for c in bad.failed]


def test_diagonal_reduction_of_the_counterterms(sm, sm3, store1, store3):
    """``DeltaS^(1)`` is the family sum of stage A's in every class; ``deltaS^(1)`` only in its flavour-dependent
    part: its gauge self-energies count the fermion loops ``N_f`` times and the gauge loops once."""
    ds3, ds1 = _unit(store3, "DeltaS1"), _unit(store1, "DeltaS1")
    assert diagonal_reduction(sm3, sm, ds3, ds1, SCALARS, FAMILIES, bosonic="sum").passed
    c3, c1 = _unit(store3, "deltaS1"), _unit(store1, "deltaS1")
    strict = diagonal_reduction(sm3, sm, c3, c1, SCALARS, FAMILIES, bosonic="sum")
    assert ("G", "G") in strict.failed and not any(n in ("Q", "U", "D", "L", "E") for c in strict.failed for n in c)
    assert diagonal_reduction(sm3, sm, c3, c1, SCALARS, FAMILIES, bosonic="flavour", dimension=6).passed
    one = [FAMILIES[0], {k: 0 for k in FAMILIES[0]}, {k: 0 for k in FAMILIES[0]}]
    assert diagonal_reduction(sm3, sm, c3, c1, SCALARS, one, bosonic="flavour").passed
    wrong = diagonal_reduction(sm3, sm, ds3, LocalFunctional.integrate(ds1.scale(2)), SCALARS, FAMILIES)
    assert len(wrong.failed) == wrong.classes


@pytest.fixture(scope="module")
def reference_dir(tmp_path_factory):
    """A reference run directory from the golden one-family data (store, order data, a finished run report)."""
    d = tmp_path_factory.mktemp("sm1")
    (d / "sm_one_family_store.json").write_text(_text("sm_one_family_store.json.gz"))
    (d / "sm_one_family_order_data.json").write_text(_text("sm_one_family_order_data.json.gz"))
    (d / "run_report.json").write_text(json.dumps({"model": "sm_one_family", "status": "done", "outputs": {}}))
    return d


def test_reference_is_validated(sm3, sm, reference_dir, tmp_path):
    assert reference_mismatch(sm3, sm) == []
    toy = builtin_model("toy_flavour")
    assert reference_mismatch(sm3, toy)
    assert reference_mismatch(sm3, sm3) == ["the reference has 3 generations"] + [
        f"{y} is a matrix of the reference" for y in ("y_u", "y_d", "y_e")
    ]
    ref = ReferenceRun.load(reference_dir, sm3)
    # read only when used: parsing it before the run's own symbols exist changes the printed factor order
    assert "store" not in ref.__dict__ and "order_data" not in ref.__dict__
    assert ref.model.name == "sm_one_family" and [e.name for e in ref.store][:2] == ["S0", "Delta1"]
    (tmp_path / "run_report.json").write_text(json.dumps({"model": "sm_one_family", "status": "failed"}))
    with pytest.raises(RunOptionsError, match="not finished"):
        ReferenceRun.load(tmp_path, sm3)
    (tmp_path / "run_report.json").write_text(json.dumps({"model": "sm_one_family", "status": "done"}))
    with pytest.raises(RunOptionsError, match="lacks"):
        ReferenceRun.load(tmp_path, sm3)
    qed = model_from_dict(
        {
            "name": "qed",
            "gauge": {"X": {"group": "U(1)", "coupling": "e"}},
            "fermions": {"P": {"chirality": "L", "X": "1"}, "N": {"chirality": "R", "X": "1"}},
            "gauge_fixing": {"kind": "linear_covariant", "xi": "xi"},
        }
    )
    with pytest.raises(RunOptionsError, match="not the one-generation run"):
        ReferenceRun.load(reference_dir, qed)


def test_driver_flavour_checks_on_the_golden_run(sm3, store3, reference_dir):
    doc = json.loads(_text("sm_order_data.json.gz"))["orders"][0]
    X = LocalFunctional(sm3.fields, Expression.parse(doc["X"]), _canonical=True)
    checks, summary = flavour_checks(sm3, store3, 1, X, ReferenceRun.load(reference_dir, sm3), dimensions=(4,))
    names = [c.name for c in checks]
    assert [n for n in names if n.startswith("spurion")] == [
        f"spurion covariance of {e}" for e in ("deltaS1", "DeltaS1", "bd_deltaS1", "bd_DeltaS1", "X1")
    ]
    assert [n.split()[0] for n in names if "diagonal" in n] == [
        "S0",
        "Delta1",
        "deltaS1",
        "DeltaS1",
        "bd_deltaS1",
        "bd_DeltaS1",
        "X1",
    ]
    failed = [c for c in checks if not c.passed]
    # bd_deltaS1 and Delta1 vanish in D = 4: covariance needs a non-zero class (the driver uses D = 4 and 6)
    assert [c.name for c in failed] == ["spurion covariance of bd_deltaS1"], failed
    assert "full" in next(c.detail for c in checks if c.name.startswith("X1 on diagonal"))
    assert summary["reduction X1"]["D=4, 3 families"]["nonzero"] > 0
