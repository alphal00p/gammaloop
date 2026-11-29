"""The order loop (hepkit_renorm.driver) with flavour matrices: the run report with flavour tensors, the options
that need flavour, and end to end on the two-generation toy and on the Standard Model with three families.

Fast: the report and summary formatting of flavour tensors; ``--mass-basis`` and ``--reference`` are refused before
any computation for a model without flavour matrices.

Slow (``--runslow``):

* the toy (``toy_flavour``, about 3 min with 16 processes): every check passes, the constants are the hand-checked
  ones of the solve step (``Z_L = -(y_a y_a^dag + y_b y_b^dag)/2``, ``beta_{y_a} = y_a y_a^dag y_a + 5/2 y_b y_b^dag
  y_a + Tr(y_a y_a^dag + y_b y_b^dag) y_a - 3 e^2 y_a``), the mass-basis models are written;
* the Standard Model with three families (``python -m hepkit_renorm sm --mass-basis --reference ...``, hours
  without a cache): every check of the run passes, including the flavour checks against stage A's one-family run
  (the reference is built from ``tests/data``); the matrix beta functions equal the general one-loop formulas of the
  literature (``literature_rge.py``), the anomalous dimensions carry the words of ``Y_2(F)``, the constants and the
  order store equal the golden data of the solve step, the restoring counterterm has the flavour structures of
  ``test_solve_flavour_sm.py``, the mass-basis model carries the CKM parametrisation. ``HEPKIT_RENORM_SM3_RUN``
  names a finished run directory to check instead of running (its ``run_report.json`` must say ``done``);
  ``HEPKIT_RENORM_PROCESSES`` and ``HEPKIT_RENORM_CACHE`` apply to a new run.
"""

from __future__ import annotations

import gzip
import json
import os
import tomllib
from pathlib import Path

import pytest
from conftest import DATA
from test_solve_flavour_sm import _check_literature, _polynomials

from hepkit_renorm import LocalFunctional, builtin_model, model_from_dict
from hepkit_renorm.__main__ import main
from hepkit_renorm.driver import RunOptions, RunOptionsError, RunReport, renormalise
from hepkit_renorm.fingerprint import is_zero
from hepkit_renorm.store import OrderStore

pytestmark = [
    pytest.mark.requires_licence,
    pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning"),
]
PROCESSES = int(os.environ.get("HEPKIT_RENORM_PROCESSES", "16"))
QED = {
    "name": "chiral_qed",
    "gauge": {"X": {"group": "U(1)", "coupling": "e"}},
    "fermions": {"P": {"chirality": "L", "X": "1"}, "N": {"chirality": "R", "X": "1"}},
    "gauge_fixing": {"kind": "linear_covariant", "xi": "xi"},
}


# ---------------------------------------------------------------------------------------------- fast
def test_summary_writes_flavour_tensors_as_sums():
    report = RunReport("toy", 1, {}, status="done")
    report.results["1"] = {
        "beta": {"e": {"1": "3*e^3"}, "y_a": {"[y_a]_(0,0)": "-3*e^2", "[y_a y_a^dag y_a]_(0,0)": "1"}, "z": {}},
        "restoring": {"Q4[X X]": "-2/3*e^2"},
        "restoring_operators": {"Q4[X X]": "gbar(...)", "Q5[X X]": "unused"},
    }
    text = report.summary()
    assert "    y_a = (-3*e^2) [y_a]_(0,0)\n        + (1) [y_a y_a^dag y_a]_(0,0)" in text
    assert "    e = (3*e^3)" in text and "    z: 0" in text
    assert "Q4[X X] = gbar(...)" in text and "Q5" not in text
    assert text.split("\n", 3)[3] in report.text()


def test_flavour_options_are_refused_without_flavour(tmp_path):
    qed = model_from_dict(QED)
    with pytest.raises(RunOptionsError, match="mass basis"):
        renormalise(qed, RunOptions(output=tmp_path / "a", mass_basis=True))
    with pytest.raises(RunOptionsError, match="reference"):
        renormalise(qed, RunOptions(output=tmp_path / "b", reference=tmp_path))
    assert not any(tmp_path.iterdir())  # refused before any computation
    assert main(["sm_one_family", "-o", str(tmp_path / "c"), "--mass-basis", "-q"]) == 2
    assert not (tmp_path / "c").exists()


def test_mass_basis_is_refused_when_it_is_not_implemented(tmp_path):
    """Two flavour matrices on one column multiplet (output.mass_basis raises NotImplementedError): the option is
    refused before any computation, not at the tree model step of a started run (stage D review)."""
    spec = tomllib.loads(TWO_ON_ONE_COLUMN)
    model = model_from_dict(spec)
    with pytest.raises(RunOptionsError, match="no mass basis"):
        renormalise(model, RunOptions(output=tmp_path / "a", mass_basis=True))
    assert not any(tmp_path.iterdir())


TWO_ON_ONE_COLUMN = """name = "two_on_one_column"
generations = 2
[gauge]
X = { group = "U(1)", coupling = "e" }
[fermions]
L = { chirality = "L", X = "0" }
N = { chirality = "L", X = "0" }
A = { chirality = "R", X = "1" }
[scalars]
phi = { complex = true, X = "-1" }
[parameters]
y_a = { flavour = true, real = false }
y_c = { flavour = true, real = false }
[[yukawa]]
coupling = "y_a"
fermion_bar = "L"
scalar = "phi"
fermion = "A"
[[yukawa]]
coupling = "y_c"
fermion_bar = "N"
scalar = "phi"
fermion = "A"
[gauge_fixing]
kind = "linear_covariant"
xi = "xi"
"""


# ---------------------------------------------------------------------------------------------- toy (slow)
@pytest.mark.slow
def test_toy_end_to_end(tmp_path):
    out = tmp_path / "toy"
    assert main(["toy_flavour", "-o", str(out), "-j", str(PROCESSES), "--mass-basis", "-q"]) == 0
    report = json.loads((out / "run_report.json").read_text())
    assert report["all_checks_passed"]
    names = [c["name"] for c in report["checks"]]
    assert "spurion covariance of DeltaS1" in names and "renormalised model in the mass basis loads in HepKIT" in names
    res = report["results"]["1"]
    assert res["constants"]["Z[L]"] == {"[y_a y_a^dag]_(0,0)": "-1/2", "[y_b y_b^dag]_(0,0)": "-1/2"}
    assert res["beta"]["y_a"] == {
        "[y_a]_(0,0)": "-3*e^2",
        "[y_a]_(0,0) Tr(y_a y_a^dag)": "1",
        "[y_a]_(0,0) Tr(y_b y_b^dag)": "1",
        "[y_a y_a^dag y_a]_(0,0)": "1",
        "[y_b y_b^dag y_a]_(0,0)": "5/2",
    }
    assert res["beta"]["e"] == {"1": "3*e^3"} and len(res["restoring"]) == 10
    mb = json.loads((out / "toy_flavour_renormalised_mass_basis.json").read_text())
    assert _flavour_metadata(mb)["mass_basis"] == {"diagonal": ["y_a"], "mixed": {"y_b": {"unitary": "CKM", "side": "row"}}}
    assert (out / "toy_flavour_summary.txt").read_text().startswith("hepkit_renorm results: model toy_flavour")


# ---------------------------------------------------------------------------------------------- SM, 3 families (slow)
def _text(name: str) -> str:
    return gzip.decompress((DATA / name).read_bytes()).decode()



def _flavour_metadata(doc: dict) -> dict:
    """The writer's flavour metadata: the top-level block of a version-1 file, ``extensions.hepkit_renorm.flavour``
    of a file in format version 2."""
    return doc["extensions"]["hepkit_renorm"]["flavour"] if doc.get("schema_version") == 2 else doc["flavour"]

@pytest.fixture(scope="module")
def sm3_run(tmp_path_factory):
    """A finished three-family run: ``HEPKIT_RENORM_SM3_RUN`` or a new run with the reference from ``tests/data``."""
    given = os.environ.get("HEPKIT_RENORM_SM3_RUN")
    if given:
        return Path(given)
    ref = tmp_path_factory.mktemp("sm1")
    (ref / "sm_one_family_store.json").write_text(_text("sm_one_family_store.json.gz"))
    (ref / "sm_one_family_order_data.json").write_text(_text("sm_one_family_order_data.json.gz"))
    (ref / "run_report.json").write_text(json.dumps({"model": "sm_one_family", "status": "done", "outputs": {}}))
    out = tmp_path_factory.mktemp("sm3")
    opts = RunOptions(
        output=out, processes=PROCESSES, cache=os.environ.get("HEPKIT_RENORM_CACHE"), mass_basis=True, reference=ref
    )
    renormalise("sm", opts)
    return out


@pytest.fixture(scope="module")
def sm3_report(sm3_run):
    report = json.loads((sm3_run / "run_report.json").read_text())
    assert report["status"] == "done"
    return report


@pytest.mark.slow
def test_sm3_every_check_passes(sm3_report):
    failed = [c for c in sm3_report["checks"] if not c["passed"]]
    assert not failed, failed
    names = [c["name"] for c in sm3_report["checks"]]
    for entry in ("S0", "Delta1", "deltaS1", "DeltaS1", "bd_deltaS1", "bd_DeltaS1", "X1"):
        assert f"{entry} on diagonal matrices = sum over the families of the one-generation result" in names
    for entry in ("deltaS1", "DeltaS1", "bd_deltaS1", "bd_DeltaS1", "X1"):
        assert f"spurion covariance of {entry}" in names
    assert "gauge anomaly tensor vanishes" in names
    detail = {c["name"]: c["detail"] for c in sm3_report["checks"]}
    assert detail["Q and N complete"].startswith("|Q| = 571, |N| = 2892")
    assert "168 of 168 classes" in detail["pole identity (ghost-number-1 poles = -V_{b_d deltaS})"]
    assert detail["restoring counterterm unique"].startswith("571 unknowns, 383 allowed by the normalisation, rank 383")


@pytest.mark.slow
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_sm3_beta_functions_against_the_literature(sm3_report, seed):
    beta = sm3_report["results"]["1"]["beta"]
    _check_literature({k: _polynomials(v) for k, v in beta.items()}, seed)


@pytest.mark.slow
def test_sm3_results_equal_the_golden_data(sm3_run, sm3_report):
    """The constants, beta functions and anomalous dimensions and the order store of the run equal those of the
    solve step's run (golden data, code before the final speed-ups). The coefficients are compared as polynomials:
    the printed order of their terms follows the order in which a process created its Symbolica symbols."""
    golden = json.loads((DATA / "sm_solve_golden.json").read_text())
    res = sm3_report["results"]["1"]
    for key in ("constants", "beta", "gamma"):
        assert set(res[key]) == set(golden[key]), key
        for name in res[key]:
            assert _polynomials(res[key][name]) == _polynomials(golden[key][name]), (key, name)
    sm3 = builtin_model("sm")
    mine = OrderStore.from_json(sm3, (sm3_run / "sm_store.json").read_text())
    gold = OrderStore.from_json(sm3, _text("sm_store.json.gz"))
    assert [e.name for e in mine] == [e.name for e in gold]
    for e in mine:
        g = gold.entry(e.name)
        assert sorted(e.laurent) == sorted(g.laurent), e.name
        for k, f in e.laurent.items():
            assert is_zero(sm3, LocalFunctional.integrate(f - g.coefficient(k))), (e.name, k)


@pytest.mark.slow
def test_sm3_flavour_structures_and_mass_basis(sm3_run, sm3_report):
    res = sm3_report["results"]["1"]
    gamma = res["gamma"]
    assert {k: v for k, v in gamma["Q"].items() if k != "1"} == {
        "[y_d y_d^dag]_(0,0)": "1/2",
        "[y_u y_u^dag]_(0,0)": "1/2",
    }
    assert {k: v for k, v in gamma["H"].items() if k != "1"} == {
        "Tr(y_d y_d^dag)": "3",
        "Tr(y_e y_e^dag)": "1",
        "Tr(y_u y_u^dag)": "3",
    }
    words = {k.split("{", 1)[1].rstrip("}") for k in res["restoring"] if "{" in k}
    assert words == {
        "[y_u y_u^dag]_(0,0)",
        "[y_d y_d^dag]_(0,0)",
        "[y_u^dag y_u]_(0,0)",
        "[y_d^dag y_d]_(0,0)",
        "[y_e y_e^dag]_(0,0)",
        "[y_e^dag y_e]_(0,0)",
        "Tr(y_u y_u^dag)",
        "Tr(y_d y_d^dag)",
        "Tr(y_e y_e^dag)",
    }
    mb = json.loads((sm3_run / "sm_renormalised_mass_basis.json").read_text())
    assert _flavour_metadata(mb)["mass_basis"] == {
        "diagonal": ["y_u", "y_e"],
        "mixed": {"y_d": {"unitary": "CKM", "side": "row"}},
    }
    names = {p["name"] for p in mb["parameters"]}
    assert {"CKM_s12", "CKM_s23", "CKM_s13", "CKM_delta", "y_d_1", "y_u_3", "y_e_2"} <= names
    assert not any(n.startswith("Re_y_") for n in names)
