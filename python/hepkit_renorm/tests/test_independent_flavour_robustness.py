"""Robustness of the flavour pipeline (stage D review), on the two-generation toy and on two extra specifications
written here: wrong signs in one flavour structure of a class result, anomalous content, a different gauge group
with a charged second scalar.

* A sign flipped in one flavour piece of ``X_1`` in the fermion-ghost class ``(gh_X, Lbar, L)``: with flavour the
  stage A blind spot (``N^(f r)_F = -b Q^(f r)_V``, b-exact on its own) becomes one blind direction *per flavour
  structure* ``C`` (``N^(f r)_F[C] = -b Q^(f r)_V[C]``): ``b X = 0`` and the anomaly analysis stay intact and the
  solver returns a different, equally consistent restoring counterterm that differs only in the coefficient of
  ``Q^(f r)_V[C]``. Such an error is caught only by an independent computation (for the Standard Model: the
  diagonal reduction against an independently verified one-generation run, or ``test_independent_flavour.py``).
* A flipped Higgs-type piece (``Tr(y_a y_a^dag)`` in ``(gh_X, phi, phidag, X)``-type classes) is not b-exact on
  its own and is detected.

Slow: one toy run (about 1-3 min with a few workers).
"""

from __future__ import annotations

import os
import tomllib

import pytest
from symbolica import AtomType, Expression

from hepkit_renorm import model_from_dict
from hepkit_renorm.driver import RunOptions, renormalise
from hepkit_renorm.functional import LocalFunctional
from hepkit_renorm.matching import FunctionalData, match_breaking
from hepkit_renorm.st_solve import AnomalyError, solve_restoring

pytestmark = [pytest.mark.slow, pytest.mark.requires_licence,
              pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning")]

PROCESSES = int(os.environ.get("HEPKIT_RENORM_PROCESSES", "4"))


def _run(spec, out):
    import json

    opts = RunOptions(output=out, processes=PROCESSES, cache=str(out / "cache"), pole_identity=False)
    result = renormalise(spec, opts)
    assert result.report.passed
    doc = json.loads((out / f"{result.model.name}_order_data.json").read_text())
    X = LocalFunctional(result.model.fields, Expression.parse(doc["orders"][0]["X"]), _canonical=True)
    return result, X


@pytest.fixture(scope="module")
def toy(tmp_path_factory):
    return _run("toy_flavour", tmp_path_factory.mktemp("toy"))


def _occurrences(term: Expression) -> list[str]:
    factors = list(term) if term.get_type() == AtomType.Mul else [term]
    return sorted(next(iter(list(f)[1:])).get_name().split("::")[-1] for f in factors
                  if f.get_type() == AtomType.Fn and f.get_name().endswith("::occ"))


def _heads(term: Expression, names=("y_a", "y_b", "y_c", "y_d", "y_u", "y_e")) -> list[str]:
    s = term.to_canonical_string()
    return sorted(m for m in names for _ in range(s.count("::" + m + "(")))


def _piece(model, X: LocalFunctional, cls: tuple[str, ...], heads: list[str]) -> LocalFunctional:
    """The terms of ``X`` in the leg class ``cls`` with exactly the matrix heads ``heads`` (with multiplicity)."""
    e = X.expr.expand()
    total = Expression.num(0)
    for t in list(e) if e.get_type() == AtomType.Add else [e]:
        if _occurrences(t) == sorted(cls) and _heads(t) == sorted(heads):
            total = total + t
    return LocalFunctional(model.fields, total, _canonical=False)


def test_flipped_flavour_piece_along_a_b_exact_direction_is_not_detectable(toy):
    result, X = toy
    model, brst, ctx = result.model, result.brst, result.contexts[0]
    piece = _piece(model, X, ("gh_X", "L", "Lbar"), ["y_a", "y_a"])           # the word y_a y_a^dag
    assert piece.expr.to_canonical_string() != "0"
    X_bad = LocalFunctional.integrate(X - piece.scale(2))
    res = match_breaking(ctx, FunctionalData(brst, breaking=X_bad))
    assert res.closed and not res.anomaly.anomalous
    good = solve_restoring(ctx, FunctionalData(brst, breaking=X)).nonzero()
    bad = solve_restoring(ctx, FunctionalData(brst, breaking=X_bad)).nonzero()
    changed = sorted(k for k in set(good) | set(bad) if good.get(k) != bad.get(k))
    assert changed and all("L Lbar" in k and "y_a y_a^dag" in k for k in changed), changed


def test_flipped_trace_pieces_of_the_abelian_toy_are_not_detectable_either(toy):
    """In the U(1) toy also the Higgs-type pieces are blind: Tr(y_a y_a^dag) flipped in (gh_X, phi, phidag) or in
    (gh_X, X, phi, phidag) leaves b X = 0 and the anomaly analysis intact (each class piece lies in the span of the
    b-images of the operators of its own class)."""
    result, X = toy
    model, brst, ctx = result.model, result.brst, result.contexts[0]
    detected = {}
    for cls in [c for c in X.leg_classes() if "gh_X" in c and "phi" in c and "phidag" in c]:
        piece = _piece(model, X, cls, ["y_a", "y_a"])
        if piece.expr.to_canonical_string() == "0":
            continue
        res = match_breaking(ctx, FunctionalData(brst, breaking=LocalFunctional.integrate(X - piece.scale(2))))
        detected[cls] = (not res.closed) or res.anomaly.anomalous
    assert len(detected) == 2 and not any(detected.values()), detected


EW2 = """# review: two generations, SU(2) x U(1)_X, a doublet scalar phi and a charged singlet scalar chi, four Yukawa
# matrices (two sharing the row multiplet L, two sharing a column multiplet with them). Anomaly free:
# SU(2)^2 U(1): X_L = 0; U(1)^3 and grav: N1 (+1) and N2 (-1) left-handed, A (+1/2) and B (-1/2) right-handed.
name = "toy_ew2"
generations = 2

[gauge]
W = { group = "SU(2)", coupling = "g" }
X = { group = "U(1)", coupling = "e" }

[fermions]
L = { chirality = "L", W = "F", X = "0" }
N1 = { chirality = "L", X = "1" }
N2 = { chirality = "L", X = "-1" }
A = { chirality = "R", X = "1/2" }
B = { chirality = "R", X = "-1/2" }

[scalars]
phi = { complex = true, W = "F", X = "-1/2" }
chi = { complex = true, X = "1/2" }

[parameters]
m2 = {}
mc2 = {}
lambda = {}
lambdac = {}
lambdax = {}
y_a = { flavour = true, real = false }
y_b = { flavour = true, real = false }
y_c = { flavour = true, real = false }
y_d = { flavour = true, real = false }

[[potential]]
coupling = "m2"
bilinears = [["phi", "phi"]]

[[potential]]
coupling = "mc2"
bilinears = [["chi", "chi"]]

[[potential]]
coupling = "lambda"
bilinears = [["phi", "phi"], ["phi", "phi"]]

[[potential]]
coupling = "lambdac"
bilinears = [["chi", "chi"], ["chi", "chi"]]

[[potential]]
coupling = "lambdax"
bilinears = [["phi", "phi"], ["chi", "chi"]]

[[yukawa]]
coupling = "y_a"
fermion_bar = "L"
scalar = "phi"
fermion = "A"

[[yukawa]]
coupling = "y_b"
fermion_bar = "L"
scalar = "phidag"
fermion = "B"

[[yukawa]]
coupling = "y_c"
fermion_bar = "N1"
scalar = "chi"
fermion = "A"

[[yukawa]]
coupling = "y_d"
fermion_bar = "N2"
scalar = "chidag"
fermion = "B"

[gauge_fixing]
kind = "linear_covariant"
xi = "xi"
"""


@pytest.fixture(scope="module")
def ew2(tmp_path_factory):
    """A different content end to end: SU(2) x U(1), a doublet and a charged singlet scalar, four Yukawa matrices
    (two share the row multiplet L, two pairs share a column multiplet), two generations."""
    import json

    out = tmp_path_factory.mktemp("ew2")
    model = model_from_dict(tomllib.loads(EW2))
    result = renormalise(model, RunOptions(output=out, processes=PROCESSES, cache=str(out / "cache")))
    assert result.report.passed, [c.name for c in result.report.checks if not c.passed]
    doc = json.loads((out / "toy_ew2_order_data.json").read_text())
    X = LocalFunctional(model.fields, Expression.parse(doc["orders"][0]["X"]), _canonical=True)
    return result, X


def test_two_generation_ew_toy_with_a_charged_second_scalar_runs_end_to_end(ew2):
    result, _ = ew2
    rep = result.report
    assert rep.status == "done" and rep.passed
    names = {c.name for c in rep.checks}
    assert "spurion covariance of DeltaS1" in names and "pole identity (ghost-number-1 poles = -V_{b_d deltaS})" in names


def test_flipped_flavour_pieces_in_the_ew_toy(ew2):
    """In the SU(2) x U(1) toy a flipped Tr(y_a y_a^dag) piece of the non-abelian Higgs-ghost class
    (gh_W, phi, phidag) is detected (b X != 0 or anomalous), the flipped word y_a y_a^dag of the fermion-ghost class
    (gh_X, Lbar, L) is not (b-exact on its own), and X_1 has no Yukawa word on (gh_W, Lbar, L) (as nu_QW = 0 in
    the Standard Model)."""
    result, X = ew2
    model, brst, ctx = result.model, result.brst, result.contexts[0]

    def detected(cls):
        piece = _piece(model, X, cls, ["y_a", "y_a"])
        assert piece.expr.to_canonical_string() != "0", cls
        res = match_breaking(ctx, FunctionalData(brst, breaking=LocalFunctional.integrate(X - piece.scale(2))))
        return (not res.closed) or res.anomaly.anomalous

    assert detected(("gh_W", "phi", "phidag"))
    assert not detected(("gh_X", "L", "Lbar"))
    for heads in (["y_a", "y_a"], ["y_b", "y_b"]):
        assert _piece(model, X, ("gh_W", "L", "Lbar"), heads).expr.to_canonical_string() == "0"


RELABEL = """# A small chiral model with two generations and two Yukawa matrices: the fast test bed of the flavour layer.
# U(1)_X: a left-handed neutral multiplet L, right-handed A (charge 1) and B (charge -1), a complex scalar phi
# (charge -1). Anomaly free (sum over right-handed q^3 = 1 - 1 = 0, sum q = 0). y_b: L -> A, y_a: L -> B, so that
# words such as y_b y_b^dagger y_a exist.  L contains - y_b(i,j) Lbar_i phi PR A_j - y_a(i,j) Lbar_i phi^dagger PR B_j
# + h.c. and - m2 phi^dagger phi - lambda (phi^dagger phi)^2.

name = "toy_relabel"
generations = 2

[gauge]
X = { group = "U(1)", coupling = "e" }

[fermions]
L = { chirality = "L", X = "0" }
B = { chirality = "R", X = "-1" }
A = { chirality = "R", X = "1" }

[scalars]
phi = { complex = true, X = "-1" }

[parameters]
m2 = {}
lambda = {}
y_b = { flavour = true, real = false }
y_a = { flavour = true, real = false }

[[potential]]
coupling = "m2"
bilinears = [["phi", "phi"]]

[[potential]]
coupling = "lambda"
bilinears = [["phi", "phi"], ["phi", "phi"]]

[[yukawa]]
coupling = "y_a"
fermion_bar = "L"
scalar = "phidag"
fermion = "B"

[[yukawa]]
coupling = "y_b"
fermion_bar = "L"
scalar = "phi"
fermion = "A"

[gauge_fixing]
kind = "linear_covariant"
xi = "xi"
"""


def test_relabelling_the_matrices_changes_nothing(toy, tmp_path):
    """toy_flavour with the names y_a and y_b exchanged and A, B and the Yukawa entries reordered: the constants,
    beta functions and anomalous dimensions (flavour tensors at random 2 x 2 matrices) and every store entry and X_1
    (every class, D = 4 and 6, own evaluator) are the same after the relabelling."""
    import numpy as np
    from independent_flavour import FlavourEvaluator, structure_matrix
    from independent_support import P, Sampler

    from hepkit_renorm.functional import Leg

    r1, X1 = toy
    r2, X2 = _run(model_from_dict(tomllib.loads(RELABEL)), tmp_path / "relabel")
    smp = Sampler(5)

    def mat():
        return np.array([[smp.element() for _ in range(2)] for _ in range(2)], dtype=object)

    Ya, Yac, Yb, Ybc = mat(), mat(), mat(), mat()
    params = {n: smp.element() for n in ("e", "lambda", "m2", "𝜋")} | {"xi": 1}
    mats1, mats2 = {"y_a": (Ya, Yac), "y_b": (Yb, Ybc)}, {"y_b": (Ya, Yac), "y_a": (Yb, Ybc)}

    def tensor(doc, m, ev):
        letters = {k: v[0] for k, v in m.items()} | {k + "^dag": v[1].T % P for k, v in m.items()}
        out = np.zeros((2, 2), dtype=object)
        for st, c in doc.items():
            out = (out + ev._scalar(Expression.parse(c), {}) * structure_matrix(st, letters, 2)) % P
        return out

    res1, res2 = r1.report.results["1"], r2.report.results["1"]
    ev1, ev2 = FlavourEvaluator(4, params, 2, mats1), FlavourEvaluator(4, params, 2, mats2)
    swap = {"y_a": "y_b", "y_b": "y_a"}
    for key in ("constants", "beta", "gamma"):
        for name, doc in res1[key].items():
            other = swap.get(name, name)
            if name.startswith("d[") and name[2:-1] in swap:
                other = f"d[{swap[name[2:-1]]}]"
            assert np.array_equal(tensor(doc, mats1, ev1), tensor(res2[key][other], mats2, ev2)), (key, name)
    pairs = [(e.name, e.coefficient(e.powers[0]), r2.store.entry(e.name).coefficient(e.powers[0]))
             for e in r1.store] + [("X1", X1, X2)]
    for D in (4, 6):
        e1, e2 = FlavourEvaluator(D, params, 2, mats1), FlavourEvaluator(D, params, 2, mats2)
        for name, F1, F2 in pairs:
            c1 = {tuple(sorted(c)) for c in F1.leg_classes()}
            c2 = {tuple(sorted(c)) for c in F2.leg_classes()}
            for cls in sorted(c1 | c2):
                legs = [Leg(f, tuple(sl.space.label(70000 + 10 * k + j)
                                     for j, sl in enumerate(r1.model.fields[f].slots)), k)
                        for k, f in enumerate(cls, start=1)]
                moms = smp.momenta(len(legs), D)
                pols = {e1.label_key(lab): smp.vector(e1.dim(e1.space(lab))) for leg in legs for lab in leg.labels}
                v1 = e1.value(F1.vertex_function(legs), pols, moms) if cls in c1 else 0
                v2 = e2.value(F2.vertex_function(legs), pols, moms) if cls in c2 else 0
                assert v1 == v2, (D, name, cls)


@pytest.mark.slow
def test_sm_flipped_word_piece_is_caught_by_the_diagonal_reduction():
    """The guard of the Standard-Model run against the blind directions: the word y_u y_u^dag of X_1 in
    (gh_G, Qbar, Q) flipped is invisible to b X = 0 (a b-exact direction) but fails the reduction on three
    different diagonal families against stage A's X_1 (golden data)."""
    import gzip
    from pathlib import Path

    from hepkit_renorm import builtin_model
    from hepkit_renorm.bases import _restrict
    from hepkit_renorm.flavour_checks import diagonal_reduction
    from hepkit_renorm.matching import feynman_gauge

    data = Path(__file__).parent / "data"
    sm3, sm1 = builtin_model("sm"), builtin_model("sm_one_family")

    def x_of(model, name):
        import json

        doc = json.loads(gzip.decompress((data / name).read_bytes()).decode())
        return LocalFunctional(model.fields, Expression.parse(doc["orders"][0]["X"]), _canonical=True)

    cls = tuple(sorted(("gh_G", "Q", "Qbar"), key=sm3.fields.order))
    X3 = LocalFunctional.integrate(_restrict(x_of(sm3, "sm_order_data.json.gz"), cls))
    X1 = LocalFunctional.integrate(_restrict(x_of(sm1, "sm_one_family_order_data.json.gz"), cls))
    piece = _piece(sm3, X3, cls, ["y_u", "y_u"])
    assert piece.expr.to_canonical_string() != "0"
    scalars = {n: v for n, v in {"g_s": 7, "g": 11, "gp": 13, "lambda": 17, "m2": 19}.items()}
    scalars.update(feynman_gauge(sm3))
    families = [{"y_u": 3, "y_d": 5, "y_e": 23}, {"y_u": 29, "y_d": 31, "y_e": 37}, {"y_u": 41, "y_d": 43, "y_e": 47}]

    def reduction(X):
        return diagonal_reduction(sm3, sm1, X, X1, scalars, families, bosonic="sum").passed

    assert reduction(X3)
    assert not reduction(LocalFunctional.integrate(X3 - piece.scale(2)))


# ---------------------------------------------------------------------------------------------- other content
ANOMALOUS = """name = "toy_anomalous"
generations = 2
[gauge]
X = { group = "U(1)", coupling = "e" }
[fermions]
L = { chirality = "L", X = "0" }
A = { chirality = "R", X = "1" }
[scalars]
phi = { complex = true, X = "-1" }
[parameters]
m2 = {}
lambda = {}
y_a = { flavour = true, real = false }
[[potential]]
coupling = "m2"
bilinears = [["phi", "phi"]]
[[potential]]
coupling = "lambda"
bilinears = [["phi", "phi"], ["phi", "phi"]]
[[yukawa]]
coupling = "y_a"
fermion_bar = "L"
scalar = "phi"
fermion = "A"
[gauge_fixing]
kind = "linear_covariant"
xi = "xi"
"""


def test_anomalous_flavoured_content_is_reported(tmp_path):
    """toy_flavour without B: U(1)^3 anomaly (sum_R q^3 = N_f). The anomaly tensor check fails at once and the run
    stops at the restoring counterterm with AnomalyError, the report says so."""
    import json

    model = model_from_dict(tomllib.loads(ANOMALOUS))
    out = tmp_path / "run"
    with pytest.raises(AnomalyError):
        renormalise(model, RunOptions(output=out, processes=PROCESSES, cache=str(tmp_path / "cache"),
                                      pole_identity=False))
    report = json.loads((out / "run_report.json").read_text())
    checks = {c["name"]: c["passed"] for c in report["checks"]}
    assert report["status"] == "failed" and "AnomalyError" in report["error"]
    assert checks["gauge anomaly tensor vanishes"] is False
    assert checks["no anomaly (X in b(span Q))"] is False
