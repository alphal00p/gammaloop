"""The order loop of the driver above the one-loop run (hepkit_renorm.driver, module docstring: 'Orders l >= 2',
'Class selection', 'Manifest, resume, start store', 'Refusals'; WORKPACKAGES.md section driver_orders as changed by
r3/WORKPACKAGES_R3.md 0.5, r4/WORKPACKAGES_R4.md 0.6 and the coordinator's task of 2026-12-01).

* Refusals by capability, before any computation (fast).
* Chiral QED at order 1 with the targets 2 and 3 (``--runslow``): the bookkeeping-B* remainders of order 1 (``E1``,
  ``hatDelta1`` with keys ``(n, 0)``, the auxiliary keys), check C10 in the loop, the insertion model, the stored
  forms (hatted objects hatted, never "full minus barred"), C11 from a start store of a lower target. The fits are made
  and verified in ``D = 6`` alone (``--fit-dimensions 6 --fit-check-dimension 6``: the ghost-number-1 graphs cost many
  times more in ``D = 8``), which separates every structure of these classes; the runs share one per-graph cache (``HEPKIT_RENORM_PROCESSES`` worker processes, default 4).
* The checks the loop makes before it inserts a store and after it writes remainders, on real and synthetic stores.
* The report's two-loop toy (02_method sec:m-beyond) at order 2 through the loop on recorded data
  (:mod:`toy_two_loop.recorded`): the order-2 step restricted to the class ``(E, gh_X)``, from the toy's order-1 store
  in its B* form, reproduces the exact numbers of the report and of ``GENERAL_BOOKKEEPING`` (the class sum
  ``eta/(72 eps^2) - 5 eta/(432 eps)`` at ``pbar^2``, its pole counterterms, ``X_2 = -5/432``) times the package's
  constant ``-2i gF gD gA gB`` computed at test time; the toy is not a BRST model, so its selection's scope ends after
  the readouts (the whole-basis steps are named as not run), and a class the records do not serve is refused by
  name, with no class sum.
"""

from __future__ import annotations

import dataclasses
import json
import os
from fractions import Fraction

import pytest
from symbolica import AtomType, Expression
from test_driver import SPEC
from test_loopdata import QED
from test_remainders import agh_toy  # noqa: F401 -- the fixture: the writer's SU(2) x U(1) toy

from hepkit_renorm import driver, model_from_dict
from hepkit_renorm import tensors as tn
from hepkit_renorm.__main__ import main
from hepkit_renorm.backend import Capabilities, LoopRequest, PreparedGraph
from hepkit_renorm.brst import BRST
from hepkit_renorm.class_results import ClassComputer
from hepkit_renorm.diagrams import graph_propagators
from hepkit_renorm.driver import (
    EXACT,
    LOOP_BACKEND_NAMES,
    MANIFEST,
    NOT_RECORDED,
    STORE_RECORD,
    UNVERIFIED,
    VERIFIED,
    BackendCapabilityError,
    ChecksFailed,
    ClassRefused,
    InsertionMissing,
    OrderNotSupported,
    RunOptions,
    RunOptionsError,
    TranscendentalTreeSide,
    UnverifiedRemainders,
    add_loop_backend,
    check_coverage,
    load_store,
    loop_backend_factory,
    renormalise,
    run_from_store,
)
from hepkit_renorm.exact import default_field
from hepkit_renorm.fingerprint import Fingerprinter, is_zero
from hepkit_renorm.functional import Density, LocalFunctional, Occurrence
from hepkit_renorm.laurent import Laurent
from hepkit_renorm.loops import OneLoopBackend
from hepkit_renorm.matching import OrderContext
from hepkit_renorm.orders import (
    ClassCoverageError,
    GraphTagRecord,
    InsertabilityError,
    StructuralZero,
    check_tag_witness,
    check_insertable,
    loop_factor,
    tree_classes,
    tree_series,
)
from hepkit_renorm.store import OrderStore, Role, StoreEntry, tree_store

pytestmark = pytest.mark.filterwarnings("ignore:This process .* is multi-threaded:DeprecationWarning")
PROCESSES = int(os.environ.get("HEPKIT_RENORM_PROCESSES", "4"))
FIT = (6,)
"""The fingerprint dimensions of the remainder fits of the chiral-QED runs (``--fit-dimensions 6``), not verified
(``--no-fit-verification``: a verification needs another dimension, ``D = 8``, where the one-loop back-end is many
times slower): the stores record every remainder class "fitted, not verified", and the order-2 tests that insert
them say so (``insert_unverified``)."""
REMAINDERS = ("E1", "hatDelta1", "deltaS1_eta", "Lambda1")
ONE_LOOP_ENTRIES = ("deltaS1", "DeltaS1", "bd_deltaS1", "bd_DeltaS1")


@pytest.fixture(autouse=True)
def added(monkeypatch):
    """A fresh table of added back-ends for every test (the registry of the command-line names is not touched)."""
    monkeypatch.setattr(driver, "ADDED_LOOP_BACKENDS", {})
    return driver.ADDED_LOOP_BACKENDS


def _qed():
    return model_from_dict(QED)


def _stand_in(capabilities: Capabilities | None):
    """A factory of the package's one-loop back-end that declares ``capabilities`` (or nothing)."""

    def factory(model, store, order, options):
        return OneLoopBackend()

    if capabilities is not None:
        factory.capabilities = capabilities
        factory.insertion_model_forms = frozenset({"coupling", "coefficient_parameters"})
    return factory


# ---------------------------------------------------------------------------------------------- refusals
def test_orders_the_back_end_does_not_reach_are_refused_naming_the_loop_count(tmp_path, capsys):
    """Order 3 with the one-loop back-end is refused naming "three-loop" (no back-end reaching three loops is chosen),
    order 2 naming "two-loop", on the command line too (exit 2); order 5 and target 5 are refused for every
    back-end; nothing is written."""
    model = _qed()
    with pytest.raises(BackendCapabilityError, match="order 3 needs three-loop graphs: the loop back-end 'python'"):
        renormalise(model, RunOptions(output=tmp_path / "o3", order=3, classes="all"))
    with pytest.raises(BackendCapabilityError, match="order 2 needs two-loop graphs: the loop back-end 'python'"):
        renormalise(model, RunOptions(output=tmp_path / "o2", order=2, classes="all"))
    args = ["sm_one_family", "-o", str(tmp_path / "x"), "--order", "2", "--loop-backend", "python"]
    assert main(args + ["--classes", "all", "-q"]) == 2
    assert "two-loop" in capsys.readouterr().err
    with pytest.raises(OrderNotSupported, match="order 5 is not supported"):
        renormalise(model, RunOptions(output=tmp_path / "o5", order=5))
    with pytest.raises(OrderNotSupported, match="target 5 is not supported"):
        renormalise(model, RunOptions(output=tmp_path / "t5", order=1, target=5))
    with pytest.raises(RunOptionsError, match="target order is an integer >= the order 2"):
        renormalise(model, RunOptions(output=tmp_path / "t1", order=2, target=1))
    assert not any(tmp_path.iterdir())


def test_bookkeeping_a_and_missing_selections_are_refused(tmp_path):
    """With a back-end that reaches two loops but has no exact finite parts, bookkeeping A at order 2 is refused naming
    "exact finite parts"; bookkeeping A with a target above the order, an order 2 without a class selection, a
    selection with a class of another ghost number or an unknown field, a selection for order 1 and a selection
    without one of its ghost numbers are refused; nothing is written."""
    model = _qed()
    no_finite = Capabilities(2, frozenset({"A", "B"}), False, hatted_constant=True)
    add_loop_backend("two_loop_stand_in", _stand_in(no_finite))
    two = dict(loop_backend="two_loop_stand_in")
    with pytest.raises(BackendCapabilityError, match="bookkeeping A at order 2 needs exact finite parts"):
        renormalise(model, RunOptions(output=tmp_path / "a", order=2, bookkeeping="A", classes="all", **two))
    with pytest.raises(RunOptionsError, match="bookkeeping A with target 2 > order 1"):
        renormalise(model, RunOptions(output=tmp_path / "b", order=1, target=2, bookkeeping="A"))
    with pytest.raises(RunOptionsError, match="need an explicit class selection"):
        renormalise(model, RunOptions(output=tmp_path / "c", order=2, **two))
    wrong = {"order": 2, "ghost_number_0": [["X", "gh_X"]], "ghost_number_1": []}
    with pytest.raises(RunOptionsError, match=r"\['X', 'gh_X'\] is refused \(ghost number 1, not 0"):
        renormalise(model, RunOptions(output=tmp_path / "d", order=2, classes=wrong, **two))
    unknown = {"order": 2, "ghost_number_0": [["X", "Q"]], "ghost_number_1": []}
    with pytest.raises(RunOptionsError, match="unknown field"):
        renormalise(model, RunOptions(output=tmp_path / "e", order=2, classes=unknown, **two))
    with pytest.raises(RunOptionsError, match="order 1 always runs on every class"):
        renormalise(model, RunOptions(output=tmp_path / "f", order=2, classes={"order": 1}, **two))
    with pytest.raises(RunOptionsError, match="'ghost_number_1' is missing"):
        renormalise(
            model, RunOptions(output=tmp_path / "g", order=2, classes={"order": 2, "ghost_number_0": []}, **two)
        )
    scope = {"order": 2, "ghost_number_0": [], "ghost_number_1": [], "through": "readouts"}
    with pytest.raises(RunOptionsError, match="needs its 'reason'"):
        renormalise(model, RunOptions(output=tmp_path / "h", order=2, classes=scope, **two))
    with pytest.raises(RunOptionsError, match="a class selection is given, but the run computes no order >= 2"):
        renormalise(model, RunOptions(output=tmp_path / "i", order=1, classes="all"))
    assert not any(tmp_path.iterdir())


def test_zero_by_structure_records_are_checked_before_any_computation(tmp_path):
    """C10 (a') records (``RunOptions.structural``) are refused before any computation when they name a class of
    ghost number 1 or one outside the model's list, no class, a class twice, or an order at or above the target; a
    valid record is written into the manifest with the statement that the driver ran no C12."""
    model = _qed()
    ok = StructuralZero(1, (("X", "X"),), True, True, "test")
    bad = {
        "not ghost-number-0 classes": StructuralZero(1, (("X", "gh_X"),), True, True),
        "names no class": StructuralZero(1, (), True, True),
        "lists a class twice": StructuralZero(1, (("X", "X"), ("X", "X")), True, True),
        "only for 1 <= L < target 2": StructuralZero(2, (("X", "X"),), True, True),
    }
    for what, z in bad.items():
        with pytest.raises(RunOptionsError, match=what):
            renormalise(model, RunOptions(output=tmp_path / "x", target=2, structural=[z]))
    with pytest.raises(RunOptionsError, match="only for 1 <= L < target 1"):
        renormalise(model, RunOptions(output=tmp_path / "x", structural=[ok]))
    assert not any(tmp_path.iterdir())
    plan = driver._plan(RunOptions(output=tmp_path / "y", target=2, structural=[ok]), model)
    assert [list(c) for c in plan.run["structural"][0]["classes"]] == [["X", "X"]]
    assert "the driver runs no C12" in plan.run["structural_witness"]


def test_the_fit_dimensions_of_the_command_line(tmp_path):
    """``--fit-dimensions``: comma-separated distinct dimensions >= 5 (argparse refuses others); the parsed tuple is
    the run's ``fit_dimensions``."""
    from hepkit_renorm.__main__ import _dimension, _dimensions

    assert _dimensions("6") == (6,) and _dimensions("6,8,10") == (6, 8, 10) and _dimension("6") == 6
    for bad in ("4", "6,6", "six", ""):
        with pytest.raises(SystemExit):
            main(["chiral_qed.toml", "-o", str(tmp_path / "x"), "--fit-dimensions", bad])
    for bad in ("4", "six", "6,8"):
        with pytest.raises(SystemExit):
            main(["chiral_qed.toml", "-o", str(tmp_path / "x"), "--fit-check-dimension", bad])
    assert not any(tmp_path.iterdir())


def test_start_stores_are_continued_or_rerun(tmp_path):
    """The plan of a run from a start store (C11, GB 2.7): a store of a lower target is computed again at the new
    target (all its orders, so the run's order is at least its highest; a lower order is refused), a store of a
    target at least the run's is continued at its first missing order, and one that holds the run's order with a
    sufficient target leaves nothing to compute (refused). Nothing is computed or written."""
    model = _qed()

    def store(target, orders):
        st = OrderStore(model.fields, target=target)
        for L in orders:
            st.add(StoreEntry(f"deltaS{L}", L, Role.CT_SINGULAR, {(0, -1): LocalFunctional(model.fields)}, ""))
        return st

    plan = driver._plan(RunOptions(output=tmp_path, order=1, target=3), model, store=store(2, [1]))
    assert plan.rerun and plan.first == 1 and plan.run["rerun_lower_orders"] is True
    with pytest.raises(RunOptionsError, match=r"recomputes all of them, so the order of the run is at least 2, not 1"):
        driver._plan(RunOptions(output=tmp_path, order=1, target=3), model, store=store(2, [1, 2]))
    checked = {"failed_checks": {"1": []}, "coverage": {"1": {"passed": True}}}
    plan = driver._plan(
        RunOptions(output=tmp_path, order=2, target=3, classes="all"), model, store=store(3, [1]), record=checked
    )
    assert not plan.rerun and plan.first == 2
    with pytest.raises(RunOptionsError, match="nothing to compute up to order 1"):
        driver._plan(RunOptions(output=tmp_path, order=1, target=2), model, store=store(2, [1]))
    with pytest.raises(RunOptionsError, match=r"holds the orders \[2\], not 1..2"):
        driver._plan(RunOptions(output=tmp_path, order=2, target=3, classes="all"), model, store=store(3, [2]))
    # review M2: a store of a target above the run's could only be stored for that target: refused at the start
    with pytest.raises(RunOptionsError, match=r"written for target 3, above the run's target 2: .* --target 3"):
        driver._plan(RunOptions(output=tmp_path, order=2, target=2, classes="all"), model, store=store(3, [1]))
    assert not any(tmp_path.iterdir())


def test_added_back_ends_have_names_of_their_own():
    """``add_loop_backend`` never takes a command-line name (the run report would name the wrong back-end, exact_ref
    review F1), refuses malformed and repeated names; an added name is not a command-line choice, its factory is
    found by name and refuses a GammaLoop binary."""
    factory = _stand_in(None)
    for name in LOOP_BACKEND_NAMES:
        with pytest.raises(ValueError, match="is a name of the command line"):
            add_loop_backend(name, factory)
    for bad in ("Recorded", "rec-orded", "", "1rec"):
        with pytest.raises(ValueError, match="lowercase letters"):
            add_loop_backend(bad, factory)
    add_loop_backend("recorded", factory)
    with pytest.raises(ValueError, match="already added under 'recorded'"):
        add_loop_backend("recorded", factory)
    assert loop_backend_factory(RunOptions(loop_backend="recorded")) is factory
    with pytest.raises(RunOptionsError, match="applies to the back-end 'gammaloop' only"):
        loop_backend_factory(RunOptions(loop_backend="recorded", gammaloop="/some/gammaloop"))
    assert LOOP_BACKEND_NAMES == ("python", "gammaloop") and "recorded" not in driver.LOOP_BACKENDS
    with pytest.raises(SystemExit):  # argparse: an added name is not among the choices of --loop-backend
        main(["chiral_qed.toml", "--loop-backend", "recorded"])


def test_a_back_end_without_declared_capabilities_is_refused_up_front(tmp_path):
    """Review M3: a factory that declares no ``capabilities`` may be assumed to reach one loop only
    (``UNDECLARED_MAX_ORDER``), so an order ``>= 2`` with it is refused before any computation, naming the back-end
    (before, the refusal came when the back-end was built, after the whole order 1); order 1 is accepted. The
    package's own back-end declares its capabilities."""
    model = _qed()
    add_loop_backend("undeclared", _stand_in(None))
    with pytest.raises(BackendCapabilityError, match="the loop back-end 'undeclared' declares no capabilities"):
        run_from_store(
            model,
            _synthetic_store(model, BRST(model)),
            RunOptions(
                output=tmp_path / "a", order=2, classes="all", loop_backend="undeclared", insert_unverified=True
            ),
        )
    with pytest.raises(BackendCapabilityError, match=r"order 2 needs two-loop graphs: the loop back-end 'undeclared'"):
        renormalise(model, RunOptions(output=tmp_path / "b", order=2, classes="all", loop_backend="undeclared"))
    assert not any(tmp_path.iterdir())
    driver._static_checks(RunOptions(output=tmp_path / "c", loop_backend="undeclared"))  # order 1: accepted
    assert driver.UNDECLARED_MAX_ORDER == 1
    assert isinstance(driver.loop_backend_factory(RunOptions()).capabilities, Capabilities)


def test_the_verification_dimension_is_never_a_fit_dimension(tmp_path, capsys):
    """Review M4: a verification in one of the fit dimensions cannot see a part of the data that vanishes only there
    (``-(D - 6) X`` with fits and verification in ``D = 6``): refused by name before any computation (options and
    command line), as is a verification dimension without verification; a verification in another dimension and
    fits without verification are accepted, and the run block records the verification dimension."""
    model = _qed()
    cases = (
        (
            dict(fit_dimensions=(6,), fit_check_dimension=6),
            r"verification dimension 6 is one of the fit dimensions \[6\]",
        ),
        (dict(fit_check_dimension=8), r"verification dimension 8 is one of the fit dimensions \[6, 8, 10\]"),
        (dict(fit_dimensions=(6,), fit_check_dimension=8, fit_verification=False), "the fits are not verified"),
    )
    for opts, what in cases:
        with pytest.raises(RunOptionsError, match=what):
            driver._static_checks(RunOptions(output=tmp_path / "x", target=2, **opts))
        with pytest.raises(RunOptionsError, match=what):
            renormalise(model, RunOptions(output=tmp_path / "x", target=2, **opts))
    out = str(tmp_path / "y")
    assert (
        main(["sm_one_family", "-o", out, "--target", "2", "--fit-dimensions", "6", "--fit-check-dimension", "6"]) == 2
    )
    assert "is one of the fit dimensions" in capsys.readouterr().err
    assert not any(tmp_path.iterdir())
    for opts, check in (
        (dict(fit_dimensions=(6,), fit_check_dimension=8), 8),
        (dict(fit_dimensions=(6,)), 8),
        (dict(), 12),
        (dict(fit_dimensions=(6,), fit_verification=False), None),
    ):
        o = RunOptions(output=tmp_path / "z", target=2, **opts)
        driver._static_checks(o)
        plan = driver._plan(o, model)
        assert plan.run["verification_dimension"] == check and driver._verification_dimension(o) == check


def _num(q) -> Expression:
    q = Fraction(q)
    return Expression.num(q.numerator) / Expression.num(q.denominator)


def _scaled(f: LocalFunctional, order: int = 1) -> LocalFunctional:
    return LocalFunctional.integrate(f.scale(loop_factor(order)))


def _synthetic_store(model, brst, *, delta=None, hat=None, hat_classes=(), target=2, orders=(1,)) -> OrderStore:
    """A store of chiral QED for target ``target`` with the entries of the orders ``orders`` the loop writes, zero
    unless given: ``deltaS1 = delta / eps`` and ``hatDelta1[(0, 0)] = hat`` (package units; the loop factor is applied
    here), the classes ``hat_classes`` recorded for ``hatDelta1``. Synthetic: not the result of a computation."""
    st = tree_store(model, brst)
    st.target = target
    z = LocalFunctional(model.fields)
    for L in orders:
        d = delta if (L == 1 and delta is not None) else z
        h = hat if (L == 1 and hat is not None) else z
        st.add(StoreEntry(f"deltaS{L}", L, Role.CT_SINGULAR, {(0, -1): _scaled(d, L)}, "synthetic"))
        st.add(StoreEntry(f"deltaS{L}_eta", L, Role.CT_SINGULAR, {(0, -1): z}, "synthetic", "B", False))
        st.add(StoreEntry(f"E{L}", L, Role.CT_FINITE, {(0, 0): z}, "synthetic", "B"))
        st.add(StoreEntry(f"hatDelta{L}", L, Role.BREAKING, {(0, 0): _scaled(h, L)}, "synthetic", "B"))
        st.add(StoreEntry(f"Lambda{L}", L, Role.BREAKING, {(0, -1): z}, "synthetic", "B", False))
        st.record_classes(f"E{L}", [])
        st.record_classes(f"hatDelta{L}", hat_classes if L == 1 else [])
    return st


def _record(status, classes=("gh_X P Pbar",), failed=None, checks=True) -> dict:
    """A driver block for the synthetic store: the fit status of its classes and (``checks``) the record of order 1's
    checks (none failed, unless ``failed``) and of its C10."""
    rule1 = {"h": 1, "t": 1, "set": [6, 8, 10, 12], "decided": True}
    out = {
        "fits": {
            "E1": {},
            "hatDelta1": {c: {"fit_dimensions": [6], "status": status, "rule1": rule1} for c in classes},
        }
    }
    if checks:
        out["failed_checks"] = {"1": []}
        out["coverage"] = {"1": {"passed": True}}
    if failed:
        out["failed_checks"] = failed
    return out


GH_P_PBAR = ("gh_X", "P", "Pbar")


def test_rule_one_of_the_dimension_sets():
    """Rule 1 of GB 2.9 (Revision 2.5): a set decides terms with ``h`` hatted open-index objects and ``t`` hatted
    contractions iff for every rank ``k <= h`` its dimensions with ``D >= 4 + k`` outnumber ``(h - k)/2 + t``, ``D = 4``
    never counting for a term that holds a hatted object. GB's table (largest ``h`` at ``t = 0 / 1 / 2``) and the Rust
    port review's telling case (``S/r4/port/P6/P6_review.md`` 2: ``(D-6)(D-8)(D-10) E``, degree 3, accepted silently by
    ``(6, 8, 10)``): not decided by that set, decided by ``(6, 8, 10, 12)``; ``D = 4`` added changes nothing for a
    hatted term and counts for a term without one."""
    table = {(4, 6, 8): (3, 1, -1), (6, 8, 10): (5, 3, 1), (4, 6, 8, 10): (5, 3, 1), (6, 8, 10, 12): (7, 5, 3)}
    for dims, hmax in table.items():
        for t, hm in enumerate(hmax):
            got = max([h for h in range(10) if all(driver.rule1_decides(dims, x, t) for x in range(h + 1))], default=-1)
            assert got == hm, (dims, t, got)
    assert not driver.rule1_decides((6, 8, 10), 0, 3) and driver.rule1_decides((6, 8, 10, 12), 0, 3)  # P6's case
    assert not driver.rule1_decides((6,), 0, 1) and driver.rule1_decides((6, 8), 0, 1)
    assert not driver.rule1_decides((4, 6), 0, 2) and driver.rule1_decides((4, 6, 8), 0, 2, hatted=False)
    assert driver.rule1_minimal_set(0, 3) == (6, 8, 10, 12) and driver.rule1_minimal_set(1, 0) == (6,)


def test_the_rule_one_bound_of_a_class():
    """The bound of rule 1 for class data that reach the fits as numbers (GB 2.9 r2.5 (iii)), derived from the class:
    ``h = I + omega``, ``t = omega // 2`` (``I`` the Lorentz indices of the legs, ``omega`` the superficial degree)."""
    model = _qed()
    assert driver.rule1_bound(model, ("X", "X")) == (4, 1, 2, 2)
    assert driver.rule1_bound(model, ("X", "gh_X")) == (4, 1, 1, 3)
    assert driver.rule1_bound(model, ("gh_X",)) == (4, 2, 0, 4)
    assert driver.rule1_bound(model, ("X", "X", "X", "X")) == (4, 0, 4, 0)
    req = driver.rule1_requirements(model, [("gh_X", "X"), ("P", "Pbar")])
    assert set(req) == {("X", "gh_X"), ("P", "Pbar")}


def test_a_set_that_does_not_decide_the_data_is_refused_before_any_loop(tmp_path):
    """Rule 1 (GB 2.9 r2.5) at order 2 on chiral QED: the class data are numbers, bounded per class by ``h <= I +
    omega``, ``t <= omega/2``; with VERIFIED fits the set ``{6, 8}`` does not decide e.g. ``(X, X)`` (``h = 4, t = 1``),
    so the run is refused by name after ``insertable`` and before the insertion model and the graphs (no loop
    evaluation), naming the classes and the smallest deciding set ``6, 8, 10, 12``; a one-leg class is exempt (never
    inserted); the manifest records the step. ``(6, 8, 10, 12)`` (the default: fits in 6, 8, 10, verification in 12)
    decides every chiral-QED class with two legs or more, ``(6, 8, 10)`` does not."""
    model = _qed()
    brst = BRST(model)
    store = _synthetic_store(model, brst)
    add_loop_backend("zero_two_loop", _zero_two_loop)
    sel = {"order": 2, "ghost_number_0": "all", "ghost_number_1": "all", "through": "poles", "reason": "test"}
    common = dict(
        order=2,
        classes=sel,
        loop_backend="zero_two_loop",
        cache=False,
        processes=1,
        insert_unverified=True,
        insert_unchecked=True,  # a synthetic / fixture store: its checks are not recorded
        coefficient_parameters=False,
        fit_dimensions=(6,),
    )
    with pytest.raises(
        driver.RuleOneRefused,
        match=r"\[6, 8\] do not decide the data of \d+ class.*X X \(h=4, t=1\).* is \[6, 8, 10, 12\]",
    ) as err:
        run_from_store(model, store, RunOptions(output=tmp_path / "a", fit_check_dimension=8, **common), brst=brst)
    assert err.value.classes["X X"] == (4, 1) and err.value.classes["X gh_X"] == (4, 1)
    assert "gh_X" not in err.value.classes  # one leg: never inserted, exempt (recorded)
    m = _manifest(tmp_path / "a")
    assert m["orders"]["2"]["steps"] == ["insertable"] and m["error"]["type"] == "RuleOneRefused"
    assert m["orders"]["2"]["rule1"]["set"] == [6, 8] and m["orders"]["2"]["rule1"]["verified"] is True
    assert not (tmp_path / "a" / "chiral_qed_order2_insertions.json").exists()
    ctx = OrderContext(model, brst=brst)
    classes = [c for g in (0, 1) for c in ctx.fit_classes(g) if len(c) >= 2]
    req = driver.rule1_requirements(model, classes)
    assert max(h for h, *_ in req.values()) == 4  # e.g. X X: I = 2, omega = 2
    assert all(driver.rule1_decides((6, 8, 10, 12), h, t) for h, t, *_ in req.values())
    assert not all(driver.rule1_decides((6, 8, 10), h, t) for h, t, *_ in req.values())


def test_remainders_fitted_but_not_verified_are_not_inserted(tmp_path):
    """Review M4, the status "fitted, not verified": an order ``l >= 2`` refuses, before any computation, to insert
    a store whose remainder classes are recorded "fitted, not verified" or carry no record at all (naming the
    entries and classes), unless ``insert_unverified`` says so (then the run goes on and a check and the manifest
    record it); verified and exact classes are inserted; a run that fits without verification and would insert its own
    order 1 at order 2 is refused; a start store that records failed checks of the orders it would insert is refused
    (minor m2)."""
    model = _qed()
    brst = BRST(model)
    store = _synthetic_store(model, brst, hat_classes=[GH_P_PBAR])
    add_loop_backend("zero_two_loop", _zero_two_loop)
    sel = {"order": 2, "ghost_number_0": [], "ghost_number_1": [["X", "gh_X"]], "through": "readouts", "reason": "test"}

    def opts(out, **kw):
        return RunOptions(
            output=tmp_path / out,
            order=2,
            classes=sel,
            loop_backend="zero_two_loop",
            cache=False,
            processes=1,
            fit_dimensions=FIT,
            fit_verification=False,
            coefficient_parameters=False,
            **kw,
        )

    with pytest.raises(
        UnverifiedRemainders, match=r"hatDelta1: 1 class\(es\), e.g. 'gh_X P Pbar' \(fitted, not verified\)"
    ) as err:
        run_from_store(model, store, opts("a"), brst=brst, record=_record(UNVERIFIED))
    assert err.value.classes == {"hatDelta1": ["gh_X P Pbar"]}
    with pytest.raises(UnverifiedRemainders, match=r"not recorded") as err:
        run_from_store(model, store, opts("b", insert_unchecked=True), brst=brst)
    assert set(err.value.classes) == {"hatDelta1"}  # E1: zero, no class: nothing to insert
    with pytest.raises(ChecksFailed, match=r"records failed checks .* order 2 is refused"):
        run_from_store(model, store, opts("c"), brst=brst, record=_record(VERIFIED, failed={"1": ["a check"]}))
    with pytest.raises(UnverifiedRemainders, match=r"order 2 would insert the remainders of order 1"):
        driver._plan(RunOptions(output=tmp_path / "d", order=2, target=2, classes="all", fit_verification=False), model)
    assert not any(tmp_path.iterdir())
    for status in (VERIFIED, EXACT):
        res = run_from_store(model, store, opts(status[:5]), brst=brst, record=_record(status))
        assert res.report.status == "partial" and not any("not verified" in c.name for c in res.report.checks)
    res = run_from_store(model, store, opts("e", insert_unverified=True), brst=brst, record=_record(UNVERIFIED))
    assert res.report.status == "partial" and res.manifest["run"]["insert_unverified"] is True
    (check,) = [c for c in res.report.checks if "with fits not verified" in c.name]
    assert "NOT a production result" in check.detail
    assert res.manifest["orders"]["2"]["inserted_unverified"] == {"hatDelta1": [["gh_X P Pbar", UNVERIFIED]]}
    assert driver._unverified(store, _record(VERIFIED), 2) == {}
    # GB 2.5: every class of an insertable entry carries its rule-1 record, decided when verified
    no_rule1 = _record(VERIFIED)
    del no_rule1["fits"]["hatDelta1"]["gh_X P Pbar"]["rule1"]
    assert driver._unverified(store, no_rule1, 2) == {"hatDelta1": [["gh_X P Pbar", driver.RULE1_NOT_RECORDED]]}
    undecided = _record(VERIFIED)
    undecided["fits"]["hatDelta1"]["gh_X P Pbar"]["rule1"] = {"h": 4, "t": 1, "set": [6, 8], "decided": False}
    assert driver._unverified(store, undecided, 2) == {"hatDelta1": [["gh_X P Pbar", driver.RULE1_NOT_DECIDED]]}
    assert driver._unverified(store, {}, 2)["hatDelta1"] == [["gh_X P Pbar", NOT_RECORDED]]


def test_the_pole_identity_is_not_skipped_above_order_one(tmp_path, capsys):
    """Review minor m3: from order 2 on the pole identity is the check of the inserted remainders and of
    ``[S_q(C)]^(l)``, and at ``T = l`` nothing else asserts it: ``pole_identity=False`` (``--no-pole-identity``) is
    refused at orders ``>= 2`` before any computation, and accepted at order 1."""
    model = _qed()
    add_loop_backend("zero_two_loop", _zero_two_loop)
    opts = RunOptions(
        output=tmp_path / "a",
        order=2,
        classes="all",
        loop_backend="zero_two_loop",
        pole_identity=False,
        insert_unverified=True,
        insert_unchecked=True,  # a synthetic / fixture store: its checks are not recorded
    )
    with pytest.raises(RunOptionsError, match="the pole identity cannot be skipped at order 2"):
        run_from_store(model, _synthetic_store(model, BRST(model)), opts)
    args = ["sm_one_family", "-o", str(tmp_path / "b"), "--order", "2", "--classes", "all", "--no-pole-identity"]
    assert main(args + ["-q"]) == 2 and "cannot be skipped" in capsys.readouterr().err
    assert not any(tmp_path.iterdir())
    driver._static_checks(RunOptions(output=tmp_path / "c", pole_identity=False))


def test_a_check_that_fails_without_raising_stops_the_next_order():
    """Review minor m2: a check of order ``l`` that fails without raising (recorded only) stops the loop before order
    ``l + 1`` by :class:`~hepkit_renorm.driver.ChecksFailed`, naming the check; the order loop itself on a stand-in run
    whose order 1 records one failed check."""
    from types import SimpleNamespace

    class Run:
        failed_checks = driver._Run.failed_checks
        refuse_failed_checks = driver._Run.refuse_failed_checks

        def __init__(self, fail):
            self.report, self.ran, self.fail = driver.RunReport("m", 2, {}), [], fail

        def run_order(self, lo):
            self.ran.append(lo)
            self.report.checks.append(driver.Check(f"check of order {lo}", not (self.fail and lo == 1), "", lo))
            return lo, None, None

    run = Run(True)
    with pytest.raises(ChecksFailed, match=r"order 2 is refused: 1 check\(s\) .*\['check of order 1'\]") as err:
        driver._loop(run, SimpleNamespace(rerun=False, first=1, order=3))
    assert run.ran == [1] and err.value.failed == ["check of order 1"]
    run = Run(False)
    assert driver._loop(run, SimpleNamespace(rerun=False, first=1, order=3))[3] and run.ran == [1, 2, 3]


# ---------------------------------------------------------------------------------------------- chiral QED, order 1
@pytest.fixture(scope="module")
def qed_runs(tmp_path_factory):
    """Chiral QED at order 1 with the targets 1 and 2 (command line), one per-graph cache."""
    d = tmp_path_factory.mktemp("qed_orders")
    spec = d / "chiral_qed.toml"
    spec.write_text(SPEC)
    cache = d / "cache"
    common = ["-j", str(PROCESSES), "--no-pole-identity", "--cache", str(cache), "--fit-dimensions", "6", "-q"]
    common += ["--schema", "v2"]
    common += ["--no-fit-verification"]
    status = {t: main([str(spec), "-o", str(d / f"t{t}"), "--target", str(t)] + common) for t in (1, 2)}
    return {"dir": d, "spec": spec, "cache": cache, "status": status}


def _store(model, out) -> OrderStore:
    return OrderStore.from_json(model, (out / "chiral_qed_store.json").read_text())


def _manifest(out) -> dict:
    return json.loads((out / MANIFEST).read_text())


@pytest.mark.slow
def test_target_one_is_the_one_loop_run(qed_runs):
    """Target 1 (the default): no remainder, no insertion model; the manifest names the run, the back-end and its
    identity, and every class of order 1 as finished."""
    out = qed_runs["dir"] / "t1"
    assert qed_runs["status"][1] == 0
    store = _store(_qed(), out)
    assert [e.name for e in store] == ["S0", "Delta1", "deltaS1", "DeltaS1", "bd_deltaS1", "bd_DeltaS1"]
    assert store.target == 1 and not store.remainder_classes
    assert not (out / "chiral_qed_bstar_insertions.json").exists()
    m = _manifest(out)
    assert m["status"] == "done" and m["run"]["order"] == 1 and m["run"]["target"] == 1
    assert m["run"]["coefficient_parameters"] is False
    assert m["orders"]["1"]["loop_backend"] == {
        "name": "python",
        "identity": "OneLoopBackend:alpha",
        "capabilities": {
            "max_order": 1,
            "bookkeepings": ["A", "B"],
            "exact_finite": False,
            "hatted_constant": True,
        },
    }
    assert len(m["orders"]["1"]["classes"]["finished"]) == 15 + 12


@pytest.mark.slow
def test_order_one_at_target_two_writes_the_remainders(qed_runs):
    """Target 2: the B* entries of order 1 at exactly the keys of GB 2.7 (``E1``, ``hatDelta1``: ``(n, 0)``, ``n <=
    1``; auxiliary ``(r, -1)``, ``r - 1 <= 1``), the classes of every remainder entry recorded, the store's target 2,
    check C10 run and passed, the store insertable at order 2; the order-1 counterterms equal those of the run with
    target 1 (the target changes nothing else)."""
    model = _qed()
    out = qed_runs["dir"] / "t2"
    assert qed_runs["status"][2] == 0
    store = _store(model, out)
    names = [e.name for e in store]
    assert set(REMAINDERS) <= set(names) and store.target == 2
    for name in ("E1", "hatDelta1"):
        e = store.entry(name)
        assert e.bookkeeping == "B" and e.vertex and set(e.keys) <= {(0, 0), (1, 0)}, (name, e.keys)
    for name in ("deltaS1_eta", "Lambda1"):
        e = store.entry(name)
        assert not e.vertex and all(k == -1 and 0 <= r <= 2 for r, k in e.keys), (name, e.keys)
    assert store.remainder_classes["hatDelta1"] and "E1" in store.remainder_classes
    check_insertable(store, 2, model=model)
    one = _store(model, qed_runs["dir"] / "t1")
    for name in ONE_LOOP_ENTRIES:
        a, b = store.entry(name), one.entry(name)
        assert set(a.keys) == set(b.keys)
        for k in a.keys:
            diff = LocalFunctional.integrate((a.coefficient(k) - b.coefficient(k)).scale(loop_factor(-1)))
            assert diff.is_zero() or is_zero(model, diff), (name, k)
    report = json.loads((out / "run_report.json").read_text())
    steps = [s["name"] for s in report["steps"]]
    assert steps.index("restoring") < steps.index("remainders") < steps.index("store") < steps.index("coverage")
    c10 = next(c for c in report["checks"] if c["name"].startswith("C10"))
    assert c10["passed"] and "F^1_1" in c10["detail"]
    # the ghost tadpole class has one-loop graphs but no B* record (one leg): listed, and no B* part on it
    assert "F^1_1 not storable, no B* part: [['gh_X']]" in c10["detail"]
    m = _manifest(out)
    assert m["status"] == "done" and m["run"]["target"] == 2 and m["run"]["coefficient_parameters"] is True
    assert m["run"]["fit_dimensions"] == list(FIT) and m["run"]["fit_check_dimension"] is None
    assert m["run"]["fit_verification"] is False and m["run"]["verification_dimension"] is None
    assert {"remainders", "store", "coverage", "model"} <= set(m["orders"]["1"]["steps"])
    # the fit record (review M4): per remainder class its fit dimensions, no verification, "fitted, not verified";
    # in the store's driver block and the manifest
    _, record = load_store(model, out / "chiral_qed_store.json")
    assert record == json.loads((out / "chiral_qed_store.json").read_text())[STORE_RECORD]
    for name in ("E1", "hatDelta1"):
        per = record["fits"][name]
        assert sorted(per) == sorted(" ".join(c) for c in store.remainder_classes[name]), name
        for v in per.values():
            rule1 = v.pop("rule1", None)
            assert v == {"fit_dimensions": [6], "verification_dimension": None, "status": UNVERIFIED}
            # rule 1 of GB 2.9 per class: one dimension decides only (h, t) = (0, 0) or (1, 0)
            assert rule1 is not None and rule1["set"] == [6]
            assert rule1["decided"] == driver.rule1_decides([6], rule1["h"], rule1["t"])
    assert m["orders"]["1"]["fits"]["status"] == UNVERIFIED and record["failed_checks"] == {"1": []}
    assert record["coverage"]["1"]["passed"] is True  # C10 of order 1, recorded for a later run (review m6 (f))
    assert m["orders"]["1"]["rule1"]["not_decided"] > 0 and m["orders"]["1"]["rule1"]["verified"] is False
    assert "rule1" in m["orders"]["1"]["steps"]
    # a one-leg class (the ghost tadpole (gh_X,), with one-loop graphs) carries no B* record and no B* part: a one-leg
    # vertex cannot sit in a one-particle-irreducible graph (driver.check_coverage)
    for name in ("E1", "hatDelta1"):
        assert all(len(c) >= 2 for c in store.remainder_classes[name])
        for k in store.entry(name).keys:
            assert all(len(c) >= 2 for c in store.entry(name).coefficient(k).leg_classes()), (name, k)


@pytest.mark.slow
def test_the_insertion_model_holds_the_remainders_and_the_physical_model_none(qed_runs):
    """The renormalised model of a target-2 run has no B* remainder; the insertion model of order 2 has
    ``hatDelta1`` (and every non-zero ``E1``) as insertion-only operators of bookkeeping B, and says it is not a
    physical model (MODEL_REPRESENTATION 2.5)."""
    out = qed_runs["dir"] / "t2"
    phys = json.loads((out / "chiral_qed_renormalised.json").read_text())
    ins = json.loads((out / "chiral_qed_bstar_insertions.json").read_text())
    phys_ops = {v.get("operator") for v in phys["vertex_rules"]}
    ins_ops = {v.get("operator") for v in ins["vertex_rules"]}
    assert not phys_ops & {"E1", "hatDelta1"}
    assert "hatDelta1" in ins_ops and phys_ops <= ins_ops
    ext = ins["extensions"]["hepkit_renorm"]
    assert ext["insertion_model"]
    assert ext["operators"]["hatDelta1"]["bookkeeping"] == "B" and ext["operators"]["hatDelta1"]["insertion_only"]
    report = json.loads((out / "run_report.json").read_text())
    assert any(c["name"].startswith("insertion model of order 2 loads") and c["passed"] for c in report["checks"])
    # the WRITTEN form (what the engine reads): every Lorentz structure of a hatDelta1 rule is a product of barred and
    # hatted objects with a hatted object in every term, never a full object (FACTS 2026-12-01 11:21, 14:58)
    lorentz = {x["name"]: x["structure"] for x in ins["lorentz_structures"]}
    rules = [v for v in ins["vertex_rules"] if v.get("operator") == "hatDelta1"]
    assert rules
    for rule in rules:
        for name in rule["lorentz_structures"]:
            assert _written_hatted(lorentz[name]), (rule["name"], lorentz[name])
    assert not _written_hatted("Metric(idx(1,1),idx(2,1))*P(Hat(dummy(1)),1)*P(Hat(dummy(1)),1)")
    assert not _written_hatted("Metric(Bar(idx(1,1)),Bar(idx(2,1)))")


def _written_hatted(structure: str) -> bool:
    """A written Lorentz structure (format version 2) in which every Lorentz slot of a metric, momentum or gamma matrix
    is wrapped in ``Bar`` or ``Hat`` and every term has a ``Hat``."""
    import re

    if re.search(r"\b(Metric|P|Gamma)\((?!Bar\(|Hat\()", structure):
        return False
    terms = re.split(r"(?<![(,*])[+-](?![^()]*\))", structure)
    return all("Hat(" in t for t in terms if t.strip())


FULL_HEADS = ("g", "sp", "gamma")
BARRED_HEADS = ("gbar", "spbar", "gammabar")
HATTED_HEADS = ("ghat", "sphat", "gammahat")


def _written_form(expr: Expression) -> tuple[set[str], list[str], list[str]]:
    """As written (expanded, nothing split): the heads of full, barred and hatted objects, the terms with a Lorentz
    label contracted outside every barred and hatted object (an implicit full metric) and the terms with no hatted
    object."""
    heads = {h for h in FULL_HEADS + BARRED_HEADS + HATTED_HEADS if tn.contains_head(expr, tn.HEADS[h])}
    split = {tn.HEADS[h].get_name() for h in BARRED_HEADS + HATTED_HEADS}

    def carried(e: Expression) -> list:
        if e.get_type() == AtomType.Fn and e.get_name() in split:
            return [lab for lab in tn.labels_in(e) if tn.label_space(lab) == "lorentz"]
        if e.get_type() in (AtomType.Fn, AtomType.Mul, AtomType.Add, AtomType.Pow):
            return [lab for a in e for lab in carried(a)]
        return []

    expanded = expr.expand()
    if expanded == Expression.num(0):
        return heads, [], []
    terms = list(expanded) if expanded.get_type() == AtomType.Add else [expanded]
    implicit, unhatted = [], []
    for term in terms:
        inside = {str(lab) for lab in carried(term)}
        if any(tn.label_space(lab) == "lorentz" and str(lab) not in inside for lab in tn.labels_in(term)):
            implicit.append(str(term))
        if not any(tn.contains_head(term, tn.HEADS[h]) for h in HATTED_HEADS):
            unhatted.append(str(term))
    return heads, implicit, unhatted


@pytest.mark.slow
def test_the_stored_remainders_are_hatted_where_hatted_never_full_minus_barred(qed_runs):
    """FACTS 2026-12-01 11:21 UTC (toy_fixture review): the GammaLoop route inserts a full object as full, so every
    stored remainder and the restoring counterterm the loop hands to the writer is written in barred and hatted
    objects only: ``hatDelta1[(0, 0)]`` every term with a hatted object; ``hatDelta1[(1, 0)]``, ``E1`` and
    ``DeltaS1`` no full object and no implicit full contraction. Checked on the STORED form (the package's own rule
    derivation splits a full metric and would not see the difference); the check itself sees "full minus barred"."""
    model = _qed()
    store = _store(model, qed_runs["dir"] / "t2")
    hat = store.entry("hatDelta1").coefficient(0, 0)
    heads, implicit, unhatted = _written_form(hat.expr)
    assert heads and heads <= set(BARRED_HEADS + HATTED_HEADS) and heads & set(HATTED_HEADS), heads
    assert not implicit and not unhatted
    for name in ("E1", "hatDelta1", "DeltaS1"):
        e = store.entry(name)
        for k in e.keys:
            heads, implicit, _ = _written_form(e.coefficient(k).expr)
            assert not heads & set(FULL_HEADS) and not implicit, (name, k, heads, implicit)
    # the check sees "full minus barred": g - gbar in place of ghat has a full head and a term without a hatted object
    mu, nu = tn.fresh(tn.LORENTZ), tn.fresh(tn.LORENTZ)
    heads, _, unhatted = _written_form(tn.HEADS["g"](mu, nu) - tn.HEADS["gbar"](mu, nu))
    assert "g" in heads and unhatted
    heads, implicit, unhatted = _written_form(tn.HEADS["ghat"](mu, nu))
    assert heads == {"ghat"} and not unhatted


@pytest.fixture(scope="module")
def qed_t3(qed_runs):
    """Target 3 from the store of the target-2 run (C11: order 1 computed again at the new target)."""
    model = _qed()
    out = qed_runs["dir"] / "t3"
    opts = RunOptions(
        output=out,
        target=3,
        start_store=qed_runs["dir"] / "t2" / "chiral_qed_store.json",
        cache=qed_runs["cache"],
        processes=PROCESSES,
        pole_identity=False,
        fit_dimensions=FIT,
        fit_verification=False,
    )
    return renormalise(model, opts), out


@pytest.mark.slow
def test_a_higher_target_recomputes_the_orders_and_the_old_store_is_a_prefix(qed_runs, qed_t3):
    """C11 (GB 2.7): a target-2 store is never extended by adding keys: the order-1 step is computed again at target
    3, the old entries are asserted equal on their keys (step ``prefix``), the new store has the keys of target 3
    (``(n, 0)``, ``n <= 2``; auxiliary ``r - k <= 2``) and is insertable at order 2 (not at 3, which needs
    ``hatDelta2``), the old one is refused at 3 for its target."""
    model = _qed()
    res, out = qed_t3
    assert res.report.passed
    store = res.store
    assert store.target == 3
    for name in ("E1", "hatDelta1"):
        assert set(store.entry(name).keys) <= {(0, 0), (1, 0), (2, 0)}
    for name in ("deltaS1_eta", "Lambda1"):
        assert all(k == -1 and r - 1 <= 2 for r, k in store.entry(name).keys)
    check_insertable(store, 2, model=model)  # the next order, with the keys of target 3 (order 3 needs hatDelta2)
    with pytest.raises(InsertabilityError, match="no hatDelta2"):
        check_insertable(store, 3, model=model)
    old = _store(model, qed_runs["dir"] / "t2")
    with pytest.raises(InsertabilityError, match="written for target 2"):
        check_insertable(old, 3, model=model)
    steps = [s.name for s in res.report.steps]
    assert "prefix" in steps
    assert any(c.name.startswith("C11") and c.passed for c in res.report.checks)
    m = _manifest(out)
    assert m["run"]["rerun_lower_orders"] is True and m["run"]["start_store_sha256"]
    add_loop_backend("two_loop_stand_in", _stand_in(Capabilities(2, frozenset({"B"}), False, hatted_constant=True)))
    with pytest.raises(RunOptionsError, match="written for target 2 < 3"):
        run_from_store(
            model,
            old,
            RunOptions(output=out / "no", order=2, target=3, classes="all", loop_backend="two_loop_stand_in"),
        )


# ---------------------------------------------------------------------------------------------- checks of the loop
def _replaced(store: OrderStore, name: str, laurent: dict) -> OrderStore:
    out = OrderStore(store.fields, target=store.target)
    for e in store:
        out.add(dataclasses.replace(e, laurent=laurent) if e.name == name else e)
    for k, v in store.remainder_classes.items():
        out.record_classes(k, v)
    return out


@pytest.mark.slow
def test_the_loop_checks_the_store_before_it_inserts(qed_t3, tmp_path):
    """Before an order-2 step reads anything (step ``insertable``, :func:`~hepkit_renorm.orders.check_insertable`):
    a target-3 store with ``E1 != 0`` (its ``deltaS1_eta`` changed with it, C6) is accepted (the old one-loop refusal inverted: the run stops only afterwards,
    at the back-end that reaches one loop, by name); one whose ``E1`` has a pole key is refused naming the entry and
    the key, before the graphs; the manifest records both."""
    model = _qed()
    store = qed_t3[0].store
    # declares two loops but builds the one-loop back-end: refused when built, at the start of the order
    add_loop_backend("one_loop_stand_in", _stand_in(Capabilities(2, frozenset({"B"}), False, hatted_constant=True)))
    nonzero = LocalFunctional.integrate(store.entry("DeltaS1").coefficient(0, 0).scale(Expression.num(3) / 7))
    e1_entry, eta = store.entry("E1"), store.entry("deltaS1_eta")
    plus = LocalFunctional.integrate(e1_entry.coefficient(1, 0) + nonzero)
    e1 = _replaced(store, "E1", {**e1_entry.laurent, (1, 0): plus})
    # C6 on the store: E1[n] = -sum_(r-k=n) deltaS1_eta[(r, -k)], so the auxiliary entry moves with it
    e1 = _replaced(
        e1, "deltaS1_eta", {**eta.laurent, (2, -1): LocalFunctional.integrate(eta.coefficient(2, -1) - nonzero)}
    )
    opts = dict(
        order=2,
        target=3,
        classes="all",
        loop_backend="one_loop_stand_in",
        processes=1,
        insert_unverified=True,
        insert_unchecked=True,
    )
    with pytest.raises(BackendCapabilityError, match="order 2 needs two-loop graphs"):
        run_from_store(model, e1, RunOptions(output=tmp_path / "accepted", **opts))
    m = _manifest(tmp_path / "accepted")
    assert m["orders"]["2"]["steps"] == ["insertable", "rule1", "insertion_model"]
    assert m["error"]["type"] == "BackendCapabilityError"
    pole = _replaced(store, "E1", {(0, -1): nonzero})
    with pytest.raises(InsertabilityError, match=r"'E1': keys \[\(0, -1\)\]"):
        run_from_store(model, pole, RunOptions(output=tmp_path / "refused", **opts))
    m = _manifest(tmp_path / "refused")
    assert m["orders"]["2"]["steps"] == [] and m["error"]["type"] == "InsertabilityError"
    assert m["status"] == "failed"


@pytest.mark.slow
def test_the_coverage_step_refuses_a_store_that_misses_a_forest_class(qed_runs, tmp_path, monkeypatch):
    """C10 (a) in the loop: when the remainder step records ``hatDelta1`` without a class that has a one-loop graph
    (``F^1_1`` from the loop's own graph enumeration), the step ``coverage`` refuses the store naming the class and
    the set, and the run fails by that name."""
    real = driver.update_store

    def dropping(store, result, **kwargs):
        out = real(store, result, **kwargs)
        kept = [c for c in store.remainder_classes["hatDelta1"] if sorted(c) != sorted(("gh_X", "P", "Pbar"))]
        assert len(kept) < len(store.remainder_classes["hatDelta1"])
        store.record_classes("hatDelta1", kept)
        return out

    monkeypatch.setattr(driver, "update_store", dropping)
    opts = RunOptions(
        output=tmp_path,
        target=2,
        cache=qed_runs["cache"],
        processes=PROCESSES,
        pole_identity=False,
        fit_dimensions=FIT,
        fit_verification=False,
    )
    with pytest.raises(ClassCoverageError, match=r"class \('gh_X', 'P', 'Pbar'\) of F\^1 \(forest\)_1 has no computed"):
        renormalise(_qed(), opts)
    m = _manifest(tmp_path)
    assert m["status"] == "failed" and m["error"]["type"] == "ClassCoverageError"


STERILE_CLASS = ("gh_X", "P", "Pbar")


def test_the_coverage_check_of_the_loop_on_tree_classes_and_sterile_components():
    """:func:`~hepkit_renorm.driver.check_coverage` (the check of the step ``coverage``) on synthetic stores of chiral
    QED, as in the package ``remainders``: a class passed in ``T_1`` only (no one-loop graph claimed) that the store
    does not record is refused (C10 (a)); with a ``Q_R`` term ``z = 3/5`` in ``DeltaS1`` the class ``(gh_X, P,
    Pbar)`` is in ``T_1``, and a store whose ``hatDelta1`` lacks the tree part ``z Delta_1`` on its sterile component
    is refused naming class, key and component (C10 (b)); with it, accepted."""
    model = _qed()
    brst = BRST(model)
    ctx = OrderContext(model, brst=brst)
    simp = model.simplifier()
    q_r = None
    for e in ctx.Q.elements:
        img = LocalFunctional.integrate(brst.b_d(e.functional))
        if any(
            sorted(c) == sorted(STERILE_CLASS) for c in LocalFunctional.integrate(img.evanescent(simp)).leg_classes()
        ):
            q_r = e.functional
            break
    assert q_r is not None
    ds = LocalFunctional.integrate(q_r.scale(Expression.num(3) / Expression.num(5)))
    tree = tree_series(1, tree_store(model, brst), brst, singular={}, restoring=ds, upto=1)
    t1 = tree_classes(model, tree, order=1, target=2)
    canon = tuple(sorted(STERILE_CLASS, key=model.fields.order))
    assert any(sorted(c) == sorted(STERILE_CLASS) for c in t1)
    hat0 = LocalFunctional.integrate(tree[0].evanescent(simp))

    def store_with(value: LocalFunctional, classes) -> OrderStore:
        st = OrderStore(model.fields, target=2)
        lf = loop_factor(1)
        st.add(StoreEntry("hatDelta1", 1, Role.BREAKING, {(0, 0): LocalFunctional.integrate(value.scale(lf))}, "", "B"))
        st.add(StoreEntry("Lambda1", 1, Role.BREAKING, {(0, -1): LocalFunctional(model.fields)}, "", "B", False))
        st.add(StoreEntry("E1", 1, Role.CT_FINITE, {(0, 0): LocalFunctional(model.fields)}, "", "B"))
        st.record_classes("hatDelta1", classes)
        st.record_classes("E1", [])
        return st

    forest = {1: {0: [], 1: [canon]}}
    with pytest.raises(ClassCoverageError, match=r"of T \(tree\)_1 has no computed hatDelta1 class"):
        check_coverage(
            store_with(hat0, []), model, brst, forest={1: {0: [], 1: []}}, tree={1: [canon]}, trees={1: tree}
        )
    with pytest.raises(ClassCoverageError, match=r"order 1, class .*key \(0, 0\).*sterile"):
        check_coverage(
            store_with(LocalFunctional(model.fields), [canon]),
            model,
            brst,
            forest=forest,
            tree={1: [canon]},
            trees={1: tree},
        )
    counts = check_coverage(store_with(hat0, [canon]), model, brst, forest=forest, tree={1: [canon]}, trees={1: tree})
    assert counts["F^1_1"] == 1 and counts["recorded hatDelta1"] == 1


@pytest.mark.slow
def test_resume_needs_the_same_run(qed_runs, tmp_path):
    """``--resume`` continues only the run of the manifest in the output directory (the graph values come from the
    cache: no evaluation); another target is refused by name before any computation."""
    model = _qed()
    out = tmp_path / "resumed"
    common = dict(
        output=out,
        cache=qed_runs["cache"],
        processes=PROCESSES,
        pole_identity=False,
        target=2,
        fit_dimensions=FIT,
        fit_verification=False,
    )
    renormalise(model, RunOptions(**common))
    res = renormalise(model, RunOptions(resume=True, **common))
    assert res.report.passed and res.manifest["resumed_from"]["status"] == "done"
    assert res.report.results["1"]["loop_statistics"]["evaluations"] == 0
    with pytest.raises(driver.ManifestMismatch, match=r"differs in \['target'\]"):
        renormalise(model, RunOptions(resume=True, **{**common, "target": 3}))
    with pytest.raises(driver.ManifestMismatch, match="no manifest"):
        renormalise(model, RunOptions(resume=True, **{**common, "output": tmp_path / "none"}))


# ---------------------------------------------------------------------------------------------- order 2, plumbing
class _ZeroTwoLoop:
    """A stand-in order-2 back-end: every graph of up to two loops is served with zero local data. It computes
    nothing; it lets the order-2 step of the loop run on a real model (chiral QED) through every call of the steps on
    the whole basis, with real stores, bases and trees. Its numbers are not physics."""

    capabilities = Capabilities(2, frozenset({"B"}), False, hatted_constant=True)
    cache_id = "ZeroTwoLoopStandIn"

    def supports(self, graph, request=LoopRequest()):
        return request.order <= 2 and request.bookkeeping == "B" and graph.loops <= 2

    def prepare(self, graph, model, request=LoopRequest()):
        return PreparedGraph(graph, graph.loops, Fraction(0), 0)

    def prepare_many(self, graphs, model, request=LoopRequest(), *, processes=1):
        return [self.prepare(g, model, request) for g in graphs]

    def evaluate(self, prepared, fingerprinter, samples):
        return Laurent(prepared.loops, fingerprinter.field, samples.n, {}, {}, False)


def _zero_two_loop(model, store, order, options):
    return _ZeroTwoLoop()


_zero_two_loop.capabilities = _ZeroTwoLoop.capabilities
_zero_two_loop.insertion_model_forms = frozenset({"coupling", "coefficient_parameters"})


@pytest.mark.slow
def test_order_two_on_zero_data_reaches_the_pole_identity(qed_runs, tmp_path):
    """Plumbing of the order-2 step on chiral QED from the target-2 store of the loop (its ``hatDelta1`` inserted),
    with :class:`_ZeroTwoLoop` and the scope ``"poles"`` of decision D12: graphs, readouts, ``deltaS^(2)`` on the whole
    ghost-number-0 basis and the pole identity per pole order run; with zero loop data ``deltaS^(2) = 0`` and the
    renormalisation constants are zero, the pole identity fails exactly where the tree side ``[S_q(C)]^(2)`` has a pole
    (recorded as failed checks, never raised), the run is ``partial`` and the later steps are named as not run."""
    model = _qed()
    store, record = load_store(model, qed_runs["dir"] / "t2" / "chiral_qed_store.json")
    add_loop_backend("zero_two_loop", _zero_two_loop)
    sel = {
        "order": 2,
        "ghost_number_0": "all",
        "ghost_number_1": "all",
        "through": "poles",
        "reason": "plumbing test on zero data",
    }
    opts = RunOptions(
        output=tmp_path,
        order=2,
        target=2,
        classes=sel,
        loop_backend="zero_two_loop",
        cache=False,
        processes=PROCESSES,
        fit_dimensions=FIT,
        fit_verification=False,
    )
    # the target-2 store's remainders are "fitted, not verified": refused before anything is computed or written
    with pytest.raises(UnverifiedRemainders, match="would insert remainders whose fits are not verified") as err:
        run_from_store(model, store, opts, brst=BRST(model), record=record)
    assert set(err.value.classes) == {"E1", "hatDelta1"} and not any(tmp_path.iterdir())
    opts = dataclasses.replace(opts, insert_unverified=True)
    res = run_from_store(model, store, opts, brst=BRST(model), record=record)
    assert any(c.name.startswith("remainders inserted at order 2 with fits not verified") for c in res.report.checks)
    assert res.report.status == "partial" and not res.report.passed
    m = _manifest(tmp_path)
    o2 = m["orders"]["2"]
    assert m["status"] == "partial" and o2["status"] == "partial"
    assert o2["steps"] == ["insertable", "rule1", "insertion_model", "graphs", "readouts", "poles", "pole_identity"]
    assert set(o2["not_run"]) == {"breaking", "restoring", "remainders", "store", "coverage", "model"}
    assert o2["loop_backend"] == {
        "name": "zero_two_loop",
        "identity": "ZeroTwoLoopStandIn",
        "capabilities": {"max_order": 2, "bookkeepings": ["B"], "exact_finite": False, "hatted_constant": True},
    }
    results = res.report.results["2"]
    assert set(results["poles"]) == {"1", "2"} and all(p == "0" for p in results["poles"].values())
    assert results["constants"]  # zero data: computed (all zero), not refused
    doc = json.loads((tmp_path / "chiral_qed_order2_classes.json").read_text())
    assert len(doc["classes"]) == len(o2["classes"]["selected"]["0"]) + len(o2["classes"]["selected"]["1"])
    pieces = driver.quadratic_by_pole_order(driver.quadratic_pieces(store, 2, BRST(model)), 2)
    identity = {int(c.name.split("eps^-")[1].split(" ")[0]): c for c in res.report.checks if "pole identity" in c.name}
    assert set(identity) == {1, 2}
    for j in (1, 2):
        assert identity[j].passed == (j not in pieces or pieces[j].is_zero()), (j, identity[j].detail)
    assert not (tmp_path / "chiral_qed_renormalised.json").exists() and max(res.store.loop_orders()) == 1


@pytest.mark.slow
def test_order_two_on_zero_data_runs_every_step_to_the_target_three_store(qed_t3, tmp_path):
    """The same plumbing with the scope ``"all"`` and target 3, from the target-3 store of the loop. In chiral QED
    ``[S_q(C)]^(2)`` vanishes identically (abelian), so zero loop data are a consistent (trivial) order-2 solution and
    the loop runs every step: ``breaking`` (``X_2 = 0`` on ``N``), ``restoring`` (``DeltaS^(2) = 0``), the remainders
    of order 2 at the depth ``T - l = 1``, the store of target 3 (``E2``, ``hatDelta2`` with keys ``(n, 0)``, ``n <= 1``;
    the auxiliary keys in the window ``r - k <= 1``; the classes recorded), C10 against ``F^g_2`` of the order-2 graph
    enumeration, the store insertable at order 3, and the models (the insertion model of order 3). The values are
    zeros by construction: this checks the wiring of the order-2 step, not physics."""
    model = _qed()
    _, t3 = qed_t3
    store, record = load_store(model, t3 / "chiral_qed_store.json")
    assert not driver.quadratic_pieces(store, 2, BRST(model))  # the premise: no tree side at order 2
    add_loop_backend("zero_two_loop", _zero_two_loop)
    sel = {"order": 2, "ghost_number_0": "all", "ghost_number_1": "all"}
    opts = RunOptions(
        insert_unverified=True,
        output=tmp_path,
        order=2,
        target=3,
        classes=sel,
        loop_backend="zero_two_loop",
        cache=False,
        processes=PROCESSES,
        fit_dimensions=FIT,
        fit_verification=False,
    )
    res = run_from_store(model, store, opts, brst=BRST(model), record=record)
    assert res.report.status == "done", res.report.error
    m = _manifest(tmp_path)
    assert m["status"] == "done"
    steps = m["orders"]["2"]["steps"]
    for name in (
        "insertable",
        "rule1",
        "insertion_model",
        "graphs",
        "readouts",
        "poles",
        "pole_identity",
        "breaking",
        "restoring",
    ):
        assert name in steps
    assert steps[-4:] == ["remainders", "store", "coverage", "model"], steps
    assert res.report.results["2"]["breaking"]["nonzero"] == 0
    out = res.store
    assert out.target == 3 and max(out.loop_orders()) == 2
    for name in ("E2", "hatDelta2"):
        e = out.entry(name)
        assert e.bookkeeping == "B" and e.vertex and set(e.keys) <= {(0, 0), (1, 0)}, (name, e.keys)
        assert out.remainder_classes[name], name
    for name in ("deltaS2_eta", "Lambda2"):
        e = out.entry(name)
        assert not e.vertex and all(k in (-1, -2) and r + k <= 1 for r, k in e.keys), (name, e.keys)
    check_insertable(out, 3, model=model)
    c10 = [c for c in res.report.checks if c.name.startswith("C10") and c.order == 2]
    assert c10 and c10[0].passed and "F^1_2" in c10[0].detail
    assert _store(model, tmp_path).target == 3
    assert (tmp_path / "chiral_qed_bstar_insertions.json").exists()
    assert any(c.name.startswith("insertion model of order 3 loads") and c.passed for c in res.report.checks)


# ---------------------------------------------------------------------------------------------- order 2, non-zero data
class _Serving(_ZeroTwoLoop):
    """A stand-in back-end serving zero for every graph except one graph of the class ``cls`` (the first one asked
    for, with ``loops`` loops if given): its key ``key`` (rational, or of the monomial ``monomial``) is the vertex
    function ``functional`` on the samples (times the amplitude phase of the order: class data are amplitudes)."""

    def __init__(self, cls, functional, key, *, order=2, loops=None, monomial=None):
        self.cls, self.f, self.key, self.order, self.loops, self.monomial = (
            tuple(sorted(cls)),
            functional,
            key,
            order,
            loops,
            monomial,
        )
        self.capabilities = Capabilities(order, frozenset({"B"}), False, hatted_constant=True)
        self.cache_id = f"Serving{order}"
        self.first = None

    def supports(self, graph, request=LoopRequest()):
        return request.order <= self.order and request.bookkeeping == "B"

    def evaluate(self, prepared, fp, samples):
        from hepkit_renorm.matching import amplitude_phase

        legs = tuple(sorted(leg.field for leg in prepared.graph.legs))
        if legs == self.cls and (self.loops is None or prepared.loops == self.loops):
            if self.first in (None, prepared.graph.name):
                self.first = prepared.graph.name
                vals = fp.functional(self.f, samples) * amplitude_phase(self.order, fp) % fp.field.p
                rational, trans = (
                    ({self.key: vals}, {}) if self.monomial is None else ({}, {self.monomial: {self.key: vals}})
                )
                return Laurent(prepared.loops, fp.field, samples.n, rational, trans, False)
        return super().evaluate(prepared, fp, samples)


def _serving(name, backend):
    backend.seen = []

    def factory(model, store, order, options):
        backend.seen.append((order, options.insertion_model))
        return backend

    factory.capabilities = backend.capabilities
    factory.insertion_model_forms = frozenset({"coupling", "coefficient_parameters"})
    add_loop_backend(name, factory)


def _sq_setup(model, brst):
    """The synthetic order-1 store of the S_q test and the hand-derived ``[S_q(C)]^(2)`` (test docstring)."""
    tab = model.fields
    mu, nu = tn.fresh(tn.LORENTZ), tn.fresh(tn.LORENTZ)
    e2 = model.param("e") ** 2
    a, c = Fraction(3, 7), Fraction(5, 11)
    F = LocalFunctional.integrate(Density.monomial(tab, 1, Occurrence("gh_X", (), (mu,)), Occurrence("src_X", (mu,))))
    G = LocalFunctional.integrate(Density.monomial(tab, 1, Occurrence("X", (mu,)), Occurrence("X", (mu,), (nu, nu))))
    delta = LocalFunctional.integrate(F.scale(_num(a) * e2) + G.scale(_num(c) * e2))
    ctx = OrderContext(model, 1, brst=brst)
    (hat,) = [e for e in ctx.all_order(1).elements if e.name == "gh_X_P~s_Pbar_e1"]
    store = _synthetic_store(
        model, brst, delta=delta, hat=hat.functional.scale(_num(Fraction(2, 9)) * e2), hat_classes=[GH_P_PBAR]
    )
    # [S_q(C)]^(2) at eps^-2, by hand (test docstring): a c e^4 S_q(F, G) = -2 a c e^4 int (d_mu gh_X) box X^mu
    hand = LocalFunctional.integrate(
        Density.monomial(tab, -2, Occurrence("gh_X", (), (mu,)), Occurrence("X", (mu,), (nu, nu))).scale(
            _num(a * c) * e2 * e2
        )
    )
    return store, hand


def _check_handed_insertion_model(res, order, ins, operators) -> None:
    """What a back-end receives from order 2 on (``options.insertion_model``, FOR_ADAPTERS): an ``InsertionModel`` of
    the order, the model of one format-2 ``insertion_model`` call, written to the file named (absolute path, sha256 as
    in the manifest, the same document as the model); every vertex family of the order's graphs (``inserted_families``)
    is one of its operators, and ``operators`` are."""
    import hashlib

    from hepkit_renorm.output import WrittenModel

    rec = res.manifest["orders"][str(order)]["insertion_model"]
    assert isinstance(ins, driver.InsertionModel) and ins.order == order and isinstance(ins.model, WrittenModel)
    assert ins.path.is_absolute() and str(ins.path) == rec["path"] and ins.sha256 == rec["sha256"]
    assert hashlib.sha256(ins.path.read_bytes()).hexdigest() == ins.sha256
    assert json.loads(ins.path.read_text()) == ins.model.data and ins.model.data["schema_version"] == 2
    written = {v.get("operator") for v in ins.model.data["vertex_rules"]}
    families = set(res.manifest["orders"][str(order)]["inserted_families"])
    assert operators <= written and {f for f in families if f not in ("Delta1", "DeltaToy")} <= written, (
        written,
        families,
    )
    assert len(ins.model.load().vertex_rules) == len(ins.model.data["vertex_rules"])


def test_order_two_inserts_the_lower_order_vertices_and_the_quadratic_piece(tmp_path):
    """Review M1 (mutants r3a, r2b): order 2 on NON-ZERO data that sees the inserted order-1 vertices and the
    quadratic Slavnov-Taylor piece ``[S_q(C)]^(2)`` through the loop.

    Model: chiral QED. In an abelian model the true counterterms carry no source term beyond what the field
    rescalings leave invariant, so ``[S_q(C)]^(2)`` vanishes identically (chiral QED: run, ``quadratic_pieces`` of its
    order-1 store is empty); the smallest setting that exposes it is chiral QED with a synthetic order-1 counterterm
    that has a source term, as the ghost renormalisation of a non-abelian model brings: ``deltaS1 = (a F + c G) e^2 /
    eps`` (times ``1/(16 pi^2)``) with ``F = int (d_mu gh_X) src_X^mu``, ``G = int X_mu box X^mu``, ``a = 3/7``,
    ``c = 5/11``, and ``hatDelta1 = (2/9) e^2 Q`` with ``Q = gh_X_P~s_Pbar_e1`` (hatted, class ``(gh_X, P, Pbar)``).

    By hand (``brst.quadratic_bilinear``: ``S_q(A, B) = int sum s_X (dL A / d src_X)(dL B / dX)``, the source pair
    ``(X, src_X)`` with sign ``+1``): ``F = -int src_X^mu d_mu gh_X`` (two odd factors exchanged), so ``dL F / d
    src_X^mu = -d_mu gh_X``; ``dG / dX_mu = 2 box X^mu``; hence ``S_q(F, G) = -2 int (d_mu gh_X) box X^mu``, while
    ``S_q(F, F) = 0`` (``F`` has no ``X``) and ``S_q(G, .) = 0`` (``G`` has no source). With ``C^(1) = deltaS1``:
    ``[S_q(C)]^(2) = S_q(C^(1), C^(1)) = -2 a c e^4 int (d_mu gh_X) box X^mu / eps^2`` in ``(1/(16 pi^2))^2``, on the
    class ``(X, gh_X)`` and at ``eps^-2`` only.

    The pole identity of order 2 (GB 2.4, C2) is ``pole(j) = -V_(b_d deltaS^(2) + S_q)`` per ``j``; the stand-in
    serves zero on every graph (so ``deltaS^(2) = 0``) except one graph of ``(X, gh_X)``, whose ``eps^-2`` key is
    ``-V`` of the hand value. With the right sign of ``S_q`` the identity holds at ``eps^-1`` and ``eps^-2`` on every
    class; served with the opposite sign it fails on ``(X, gh_X)`` at ``eps^-2``. The order-2 graphs insert
    ``hatDelta1``: its family is in the graph generation, and the step ``graphs`` finds graphs with a ``hatDelta1``
    vertex in the ghost-number-1 classes where a ``(gh_X, P, Pbar)`` vertex closes a fermion loop (``(X, gh_X)``:
    one; ``(gh_X, P, Pbar)``: one), none in a ghost-number-0 class; a ``families`` option that leaves the non-zero
    ``hatDelta1`` out is refused (:class:`~hepkit_renorm.driver.InsertionMissing`)."""
    from hepkit_renorm.quadratic import quadratic_pieces

    model = _qed()
    brst = BRST(model)
    store, hand = _sq_setup(model, brst)
    q = quadratic_pieces(store, 2, brst)
    assert sorted(q) == [-2]
    want = LocalFunctional.integrate(hand.scale(loop_factor(2)))
    assert is_zero(model, LocalFunctional.integrate(q[-2] - want))
    sel = {"order": 2, "ghost_number_0": "all", "ghost_number_1": "all", "through": "poles", "reason": "test"}

    backends = {}

    def run(out, sign, **kw):
        name = f"serving_{out}"
        backends[out] = _Serving(("X", "gh_X"), LocalFunctional.integrate(hand.scale(-sign)), (0, 2))
        _serving(name, backends[out])
        opts = RunOptions(
            output=tmp_path / out,
            order=2,
            classes=sel,
            loop_backend=name,
            cache=False,
            processes=PROCESSES,
            fit_dimensions=FIT,
            fit_verification=False,
            insert_unverified=True,
            insert_unchecked=True,  # a synthetic / fixture store: its checks are not recorded
            coefficient_parameters=False,
            **kw,
        )
        return run_from_store(model, store, opts, brst=brst)

    res = run("right", 1)
    served = backends["right"]
    identity = {c.name.split("eps^-")[1][0]: c for c in res.report.checks if c.name.startswith("pole identity")}
    assert set(identity) == {"1", "2"} and all(c.passed for c in identity.values()), [
        c.detail for c in identity.values()
    ]
    inserted = res.report.results["2"]["graphs_with_inserted_vertices"]
    assert inserted["X gh_X"] == {"hatDelta1": 1} and inserted["gh_X P Pbar"] == {"hatDelta1": 1}, inserted
    assert all(sum(model.fields[x].ghost_number for x in c.split()) == 1 for c in inserted)
    assert "hatDelta1" in res.manifest["orders"]["2"]["inserted_families"]
    # the back-end gets the insertion model of the driver's one format-2 call for the order (its single source of the
    # inserted vertices): the written model, the file's absolute path and sha256 (as in the manifest)
    ((order, ins),) = served.seen
    _check_handed_insertion_model(res, order, ins, {"hatDelta1"})
    assert res.manifest["orders"]["2"]["classes"]["graphs_with_inserted_vertices"] == inserted
    wrong = run("wrong", -1)
    (failed,) = [c for c in wrong.report.checks if c.name.startswith("pole identity at eps^-2")]
    assert not failed.passed and "failed: ['X gh_X']" in failed.detail
    assert [c.passed for c in wrong.report.checks if c.name.startswith("pole identity at eps^-1")] == [True]
    # a families option that leaves the inserted remainder out is refused before the graphs
    from hepkit_renorm.diagrams import store_families

    def without_hat(m, st, order, bookkeeping):
        return [f for f in store_families(m, st, order, bookkeeping) if not f.name.startswith("hatDelta")]

    with pytest.raises(InsertionMissing, match=r"the non-zero store entries \['hatDelta1'\]") as err:
        run("dropped", 1, families=without_hat)
    assert err.value.missing == ["hatDelta1"]
    assert _manifest(tmp_path / "dropped")["orders"]["2"]["steps"] == ["insertable", "rule1", "insertion_model"]
    # an insertion model that would not carry an inserted family (here: the writer's output without the hatDelta1
    # rules) is refused before the back-end generates anything from it
    real = driver.insertion_model

    def stripped(*args, **kwargs):
        w = real(*args, **kwargs)
        # strict HepKIT (the wheel) loads only a consistent document: the rules AND the operator's references to them go
        gone = {v["name"] for v in w.data["vertex_rules"] if v.get("operator") == "hatDelta1"}
        w.data["vertex_rules"] = [v for v in w.data["vertex_rules"] if v["name"] not in gone]
        for op in w.data.get("operators", []):  # a consistent document: no operator names a removed rule
            op["vertex_rules"] = [n for n in op.get("vertex_rules", []) if n not in gone]
        return w

    driver.insertion_model, saved = stripped, real
    try:
        with pytest.raises(InsertionMissing, match=r"the vertex families \['hatDelta1'\] .* not operators"):
            run("stripped", 1)
    finally:
        driver.insertion_model = saved


def test_a_transcendental_part_of_x_l_is_refused_never_dropped(tmp_path):
    """Review M5: at order 3 ``zeta3`` is admitted (C1); a ``zeta3`` part of the finite readout of a ghost-number-1
    class enters ``X_3``, ``DeltaS^(3)`` and the remainders, which this loop carries on the rational channel only:
    the loop stops after the readouts by :class:`~hepkit_renorm.driver.TranscendentalTreeSide` naming the class and
    the monomial (before, ``X_3`` took the rational part and dropped it). Synthetic data: a target-3 store of chiral
    QED with zero orders 1, 2, and a stand-in serving ``zeta3`` times an all-order element at the key ``(1, 1)`` of
    one three-loop graph of ``(X, gh_X)``; the readouts keep it per monomial."""
    model = _qed()
    brst = BRST(model)
    store = _synthetic_store(model, brst, target=3, orders=(1, 2))
    ctx = OrderContext(model, 3, brst=brst)
    (el,) = [x for x in ctx.all_order(1).elements if x.name == "X_gh_X_b1"]
    f = LocalFunctional.integrate(el.functional.scale(model.param("e") ** 6))
    _serving("zeta3", _Serving(("X", "gh_X"), f, (1, 1), order=3, loops=3, monomial="zeta3"))
    sel = {"order": 3, "ghost_number_0": [], "ghost_number_1": [["X", "gh_X"]], "through": "all", "reason": "test"}
    opts = RunOptions(
        output=tmp_path,
        order=3,
        target=3,
        classes=sel,
        loop_backend="zeta3",
        cache=False,
        processes=1,
        fit_dimensions=FIT,
        fit_verification=False,
        insert_unverified=True,
        insert_unchecked=True,  # a synthetic / fixture store: its checks are not recorded
        coefficient_parameters=False,
    )
    with pytest.raises(
        TranscendentalTreeSide, match=r"ghost-number-1 classes \['X gh_X'\] have transcendental parts .*zeta3"
    ):
        run_from_store(model, store, opts, brst=brst)
    m = _manifest(tmp_path)
    assert m["orders"]["3"]["steps"] == ["insertable", "rule1", "insertion_model", "graphs", "readouts"]
    assert m["orders"]["3"]["transcendental_breaking"] == {"X gh_X": ["zeta3"]}
    doc = json.loads((tmp_path / "chiral_qed_order3_classes.json").read_text())
    assert set(doc["classes"]["X gh_X"]["finite_transcendental"]) == {"zeta3"}


def test_a_one_leg_class_carries_no_bstar_part():
    """Minor (Q3 of the package, review m1): a one-leg class such as the ghost tadpole ``(gh_X,)`` has graphs but no
    B* record, because a one-leg vertex cannot sit in a one-particle-irreducible graph (its line is a bridge);
    :func:`~hepkit_renorm.driver.check_coverage` lists it as not storable and refuses a B* entry with a part on it."""
    model = _qed()
    brst = BRST(model)
    tad = LocalFunctional.integrate(Density.monomial(model.fields, 1, Occurrence("gh_X")))
    assert not tad.is_zero()
    forest = {1: {0: [], 1: [("gh_X",)]}}
    counts = check_coverage(_synthetic_store(model, brst), model, brst, forest=forest, tree={1: []}, trees={1: {}})
    assert counts["F^1_1 not storable, no B* part"] == [["gh_X"]] and counts["F^1_1"] == 0
    with pytest.raises(ClassCoverageError, match=r"hatDelta1\(0, 0\) has a part on \[\('gh_X',\)\]"):
        check_coverage(_synthetic_store(model, brst, hat=tad), model, brst, forest=forest, tree={1: []}, trees={1: {}})


# ---------------------------------------------------------------------------------------------- verification items
def test_a_nonzero_remainder_without_a_recorded_class_is_refused(tmp_path):
    """Verification N2: a non-zero remainder entry whose classes are not recorded (and whose fit record is empty) was
    inserted; it is refused before any computation ("no class recorded"), whatever its (empty) record says; a zero
    entry without classes (nothing to insert) is accepted."""
    model = _qed()
    brst = BRST(model)
    ctx = OrderContext(model, brst=brst)
    (q,) = [e for e in ctx.all_order(1).elements if e.name == "gh_X_P~s_Pbar_e1"]
    hat = q.functional.scale(model.param("e") ** 2)
    add_loop_backend("zero_two_loop", _zero_two_loop)
    sel = {"order": 2, "ghost_number_0": [], "ghost_number_1": [["X", "gh_X"]], "through": "readouts", "reason": "test"}
    rec = {"fits": {"E1": {}, "hatDelta1": {}}, "failed_checks": {"1": []}, "coverage": {"1": {"passed": True}}}

    def opts(out):
        return RunOptions(
            output=tmp_path / out,
            order=2,
            classes=sel,
            loop_backend="zero_two_loop",
            cache=False,
            processes=1,
            fit_dimensions=FIT,
            fit_verification=False,
            coefficient_parameters=False,
        )

    with pytest.raises(UnverifiedRemainders, match=r"hatDelta1: 1 class\(es\), e.g. '\(no class recorded\)'") as err:
        run_from_store(model, _synthetic_store(model, brst, hat=hat), opts("a"), brst=brst, record=rec)
    assert err.value.classes == {"hatDelta1": ["(no class recorded)"]} and not (tmp_path / "a").exists()
    assert driver._unverified(_synthetic_store(model, brst, hat=hat), rec, 2) == {
        "hatDelta1": [["(no class recorded)", NOT_RECORDED]]
    }
    assert driver._unverified(_synthetic_store(model, brst), rec, 2) == {}  # zero entries, no class: nothing to insert
    res = run_from_store(model, _synthetic_store(model, brst), opts("b"), brst=brst, record=rec)
    assert res.report.status == "partial"


def test_the_checks_of_a_start_store_must_be_recorded(tmp_path):
    """Verification N9 and review m6 (f): an order ``l >= 2`` inserts the orders of a start store only when its
    driver block records, per order, the failed checks (an empty list: none) and the C10 result; a store without them
    is refused by name before any computation (``ChecksNotRecorded``), also with ``insert_unverified`` (which names fit
    status only); ``insert_unchecked`` inserts it on purpose. A store with failed checks stays refused."""
    model = _qed()
    brst = BRST(model)
    store = _synthetic_store(model, brst, hat_classes=[GH_P_PBAR])
    add_loop_backend("zero_two_loop", _zero_two_loop)
    sel = {"order": 2, "ghost_number_0": [], "ghost_number_1": [["X", "gh_X"]], "through": "readouts", "reason": "test"}

    def opts(out, **kw):
        return RunOptions(
            output=tmp_path / out,
            order=2,
            classes=sel,
            loop_backend="zero_two_loop",
            cache=False,
            processes=1,
            fit_dimensions=FIT,
            fit_verification=False,
            coefficient_parameters=False,
            **kw,
        )

    for rec in (_record(VERIFIED, checks=False), {**_record(VERIFIED), "coverage": {}}):
        with pytest.raises(driver.ChecksNotRecorded, match=r"does not record the checks .* order\(s\) \[1\]") as err:
            run_from_store(model, store, opts("a", insert_unverified=True), brst=brst, record=rec)
        assert err.value.orders == [1]
    assert not (tmp_path / "a").exists()
    res = run_from_store(
        model, store, opts("b", insert_unchecked=True), brst=brst, record=_record(VERIFIED, checks=False)
    )
    assert res.report.status == "partial" and res.manifest["run"]["insert_unchecked"] is True
    with pytest.raises(ChecksFailed):
        run_from_store(
            model,
            store,
            opts("c", insert_unchecked=True),
            brst=brst,
            record=_record(VERIFIED, failed={"1": ["a check"]}),
        )


@pytest.mark.parametrize("said", [False, None])
def test_the_target_is_checked_on_the_back_end_that_was_built(tmp_path, said):
    """A factory without ``capabilities`` passes the checks of the options. The back-end that it builds projects its
    finite part (``hatted_constant`` False) or does not say whether it does: a target above the order is refused by name
    when it is built, before a graph is prepared; a target equal to the order is not. The manifest has the field."""
    from types import SimpleNamespace

    declared = dict(max_order=1, bookkeepings=frozenset({"B"}), exact_finite=False)

    class Projecting(OneLoopBackend):
        capabilities = SimpleNamespace(**declared) if said is None else Capabilities(**declared, hatted_constant=said)

        def prepare_many(self, graphs, model, request=LoopRequest(), *, processes=1):
            raise AssertionError("a graph is prepared")

    add_loop_backend("undeclared", lambda model, store, order, options: Projecting())
    match = "target 2 above order 1: the loop back-end 'undeclared' " + (
        "returns the finite part projected" if said is False else "does not say whether"
    )
    with pytest.raises(BackendCapabilityError, match=match):
        renormalise(_qed(), RunOptions(output=tmp_path / "two", target=2, loop_backend="undeclared"))
    assert _manifest(tmp_path / "two")["error"]["type"] == "BackendCapabilityError"
    with pytest.raises(AssertionError, match="a graph is prepared"):
        renormalise(_qed(), RunOptions(output=tmp_path / "one", target=1, loop_backend="undeclared"))
    written = _manifest(tmp_path / "one")["orders"]["1"]["loop_backend"]["capabilities"]
    assert written["hatted_constant"] is said


def test_the_excluded_classes_of_a_selection_are_checked(tmp_path):
    """Review m6 (c) (verification N10): ``excluded`` names classes of the model's list, none of them selected as
    well, with a reason; anything else is refused before any computation."""
    model = _qed()
    add_loop_backend("two_loop_stand_in", _stand_in(Capabilities(2, frozenset({"B"}), False, hatted_constant=True)))

    def plan(excluded, g1=(("X", "gh_X"),)):
        sel = {
            "order": 2,
            "ghost_number_0": [],
            "ghost_number_1": [list(c) for c in g1],
            "through": "readouts",
            "reason": "test",
            "excluded": excluded,
        }
        return driver._plan(
            RunOptions(output=tmp_path, order=2, classes=sel, loop_backend="two_loop_stand_in"),
            model,
            store=_synthetic_store(model, BRST(model)),
            record=_record(VERIFIED),
        )

    with pytest.raises(RunOptionsError, match=r"\['gh_X', 'X'\] is both selected and excluded"):
        plan({"ghost_number_1": [["gh_X", "X"]], "reason": "over its watchdog"})
    with pytest.raises(RunOptionsError, match="is not a ghost-number-1 class"):
        plan({"ghost_number_1": [["X", "X"]], "reason": "r"})
    with pytest.raises(RunOptionsError, match="need their 'reason'"):
        plan({"ghost_number_1": [["gh_X", "P", "Pbar"]]})
    with pytest.raises(RunOptionsError, match="unknown keys"):
        plan({"classes": []})
    p = plan({"ghost_number_1": [["gh_X", "P", "Pbar"]], "reason": "over its watchdog"})
    assert p.selection.order(2).excluded["reason"] == "over its watchdog"
    assert not any(tmp_path.iterdir())


def test_the_per_class_wall_limits_reach_the_back_end(tmp_path, monkeypatch):
    """Verification N4: the per-class wall limits of the back-end ``gammaloop`` (``RunOptions.gammaloop_wall_limits``,
    ``--gammaloop-wall-limits FILE``) reach the factory, keyed by the model's class tuples; an unknown class, a class
    whose legs are in another order, a non-positive limit and limits for another back-end are refused before any
    computation, never ignored. Also verification N1: the factory gets the run's vertex families of the order
    (``options.families``), the very list the driver's class computer uses."""
    model = _qed()
    seen = []

    def factory(m, store, order, options):
        seen.append((order, options.gammaloop_wall_limits, options.families(m, store, order, "B")))
        return _ZeroTwoLoop()

    factory.capabilities = _ZeroTwoLoop.capabilities
    factory.insertion_model_forms = frozenset({"coupling"})
    monkeypatch.setitem(driver.LOOP_BACKENDS, "gammaloop", factory)
    sel = {"order": 2, "ghost_number_0": [], "ghost_number_1": [["X", "gh_X"]], "through": "readouts", "reason": "test"}
    common = dict(
        order=2,
        classes=sel,
        loop_backend="gammaloop",
        gammaloop="/a/binary",
        cache=False,
        processes=1,
        fit_dimensions=FIT,
        fit_verification=False,
        coefficient_parameters=False,
        insert_unverified=True,
        insert_unchecked=True,
    )
    store = _synthetic_store(model, BRST(model))
    for limits, what in (
        ({("X", "Y"): 10}, "not a class of leg_classes"),
        ({("gh_X", "X"): 10}, r"legs are in another order than the model's class \['X', 'gh_X'\]"),
        ({("X", "gh_X"): 0}, "a positive number of seconds"),
    ):
        with pytest.raises(RunOptionsError, match=what):
            run_from_store(model, store, RunOptions(output=tmp_path / "x", gammaloop_wall_limits=limits, **common))
    with pytest.raises(RunOptionsError, match="apply to the back-end 'gammaloop' only"):
        driver._plan(RunOptions(output=tmp_path / "x", gammaloop_wall_limits={"X gh_X": 10}), model)
    assert not any(tmp_path.iterdir())
    res = run_from_store(
        model, store, RunOptions(output=tmp_path / "ok", gammaloop_wall_limits={"X gh_X": 7200}, **common)
    )
    ((order, limits, families),) = seen
    assert order == 2 and limits == {("X", "gh_X"): 7200.0}
    assert res.manifest["run"]["gammaloop_wall_limits"] == {"X gh_X": 7200.0}
    assert sorted({f.name for f in families}) == res.manifest["orders"]["2"]["families"]["names"]


def test_the_driver_enumerates_the_antighost_graphs_the_back_end_generates(tmp_path, agh_toy):  # noqa: F811
    """Verification N1: with a remainder on a gauge-source class (the writer's SU(2) x U(1) toy, ``hatDelta1`` on
    ``(gh_X, gh_Y, src_X)``), the insertion model writes its antighost vertex (``src_A~``); the driver's class computer
    enumerates with the same families (the written forms), so a graph with that vertex is asked for, not dropped
    (``(X, gh_X)``: one graph more than with the stored form). The manifest names the written forms."""
    from test_remainders import _agh_stored

    from hepkit_renorm.diagrams import store_families

    model, brst, els = agh_toy
    # the verification's four elements: the hatted one at eta^0, the barred ones at eta^1 (C4: (0, 0) is hatted)
    hat = _agh_stored(model, els[1], ("gh_X_gh_X_src_X_e1",))
    bar = _agh_stored(model, els[1], ("gh_X_gh_X_src_X_b1", "gh_X_gh_Y_src_X_b1", "gh_X_gh_Y_src_X_b2"))
    st = tree_store(model, brst)
    st.target = 2
    z = LocalFunctional(model.fields)
    st.add(StoreEntry("deltaS1", 1, Role.CT_SINGULAR, {(0, -1): z}, "synthetic"))
    st.add(StoreEntry("deltaS1_eta", 1, Role.CT_SINGULAR, {(0, -1): z}, "synthetic", "B", False))
    st.add(StoreEntry("E1", 1, Role.CT_FINITE, {(0, 0): z}, "synthetic", "B"))
    st.add(StoreEntry("hatDelta1", 1, Role.BREAKING, {(0, 0): _scaled(hat), (1, 0): _scaled(bar)}, "synthetic", "B"))
    st.add(StoreEntry("Lambda1", 1, Role.BREAKING, {(0, -1): z}, "synthetic", "B", False))
    st.record_classes("E1", [])
    st.record_classes("hatDelta1", sorted({tuple(c) for f in (hat, bar) for c in f.leg_classes()}))
    add_loop_backend("zero_two_loop", _zero_two_loop)
    cls = ["X", "gh_X"]
    sel = {"order": 2, "ghost_number_0": [], "ghost_number_1": [cls], "through": "readouts", "reason": "test"}
    opts = RunOptions(
        output=tmp_path,
        order=2,
        classes=sel,
        loop_backend="zero_two_loop",
        cache=False,
        processes=1,
        fit_dimensions=FIT,
        fit_verification=False,
        coefficient_parameters=False,
        insert_unverified=True,
        insert_unchecked=True,
    )
    res = run_from_store(model, st, opts, brst=brst)
    fam = res.manifest["orders"]["2"]["families"]
    assert fam["written_forms"] == ["hatDelta1"] and fam["source"] == "store_families"
    plain = ClassComputer(model, st, 2, families=store_families(model, st, 2, "B"))
    stored_count = len(plain.records(tuple(cls))[1])
    asked = res.report.results["2"]["graphs_per_class"][" ".join(cls)]
    assert asked == stored_count + 1, (asked, stored_count)


def test_a_two_key_inserted_entry_with_one_zero_key_still_needs_its_family(tmp_path):
    """Verification N12 (mutant d_M1_zero_test): an inserted entry counts as zero only when ALL its keys vanish: a
    target-3 store whose ``hatDelta1`` has a non-zero ``(0, 0)`` and a zero ``(1, 0)`` key, run with families that
    leave it out, is refused (``InsertionMissing``)."""
    model = _qed()
    brst = BRST(model)
    ctx = OrderContext(model, brst=brst)
    (q,) = [e for e in ctx.all_order(1).elements if e.name == "gh_X_P~s_Pbar_e1"]
    st = _synthetic_store(model, brst, target=3, hat=q.functional.scale(model.param("e") ** 2), hat_classes=[GH_P_PBAR])
    hat = st.entry("hatDelta1")
    # a key that is zero by the certified test but not as written: the hatted element minus itself with its gammahat
    # written as gamma - gammabar (a literal zero key has no ghost number and no family at all)
    x, y, w = Expression.parse("x_"), Expression.parse("y_"), Expression.parse("w_")
    h00 = hat.coefficient(0, 0)
    spelled = h00.expr.replace(
        tn.HEADS["gammahat"](x, y, w), tn.HEADS["gamma"](x, y, w) - tn.HEADS["gammabar"](x, y, w)
    )
    zero_key = LocalFunctional(model.fields, (h00.expr - spelled).expand())
    assert not zero_key.is_zero() and is_zero(model, LocalFunctional.integrate(zero_key.scale(loop_factor(-1))))
    st = _replaced(st, "hatDelta1", {(0, 0): h00, (1, 0): zero_key})
    assert set(st.entry("hatDelta1").keys) == {(0, 0), (1, 0)}
    from hepkit_renorm.diagrams import store_families

    def without_hat(m, s, order, bookkeeping):
        return [f for f in store_families(m, s, order, bookkeeping) if not f.name.startswith("hatDelta")]

    add_loop_backend("zero_two_loop", _zero_two_loop)
    sel = {"order": 2, "ghost_number_0": [], "ghost_number_1": [["X", "gh_X"]], "through": "readouts", "reason": "test"}
    opts = RunOptions(
        output=tmp_path,
        order=2,
        target=3,
        classes=sel,
        loop_backend="zero_two_loop",
        cache=False,
        processes=1,
        fit_dimensions=FIT,
        fit_verification=False,
        coefficient_parameters=False,
        insert_unverified=True,
        insert_unchecked=True,
        families=without_hat,
    )
    with pytest.raises(InsertionMissing, match=r"the non-zero store entries \['hatDelta1'\]"):
        run_from_store(model, st, opts, brst=brst)


# ---------------------------------------------------------------------------------------------- the two-loop toy
TOY_REASON = (
    "the two-loop toy of 02_method sec:m-beyond is not a BRST model (its vertices are store entries, no "
    "Slavnov-Taylor solve, its order 1 is toy_fixture's derive_order1); only (E, gh_X) is recorded at order 2"
)


@pytest.fixture(scope="module")
def toy():
    """The toy's order-1 store in its B* form for target 2: ``hatDelta1 = hatDelta*^(1)[0]`` (GB 3.1), key ``(0, 0)``,
    the class of the subgraph recorded; ``Lambda1`` the auxiliary keys of that class in the window ``r - k <= 1``
    (``c[0, 1] = N0``, ``c[1, 1] = N1``, no ``c[2, 1]`` at one loop); ``E1`` recorded zero by structure (C10 (a')):
    the admission is the fixture's statement (no ghost-number-0 vertex of the toy has a hatted object or a fermion,
    O1-O4 of GB 2.10; the package has no admission check), and the C12 witness is a real C12 result
    (:func:`~hepkit_renorm.orders.check_tag_witness`) on graphs computed here by the one-loop back-end: every one-loop
    graph of every ghost-number-0 class the record names (C12 (i): keys ``(0, k)`` only, checked on their computed
    keys) and of the subgraph class ``(F, gh_X)``; a one-loop graph has no proper subgraph, so C12 (ii) has no child
    to see (stated, not vacuous: the witness covers exactly the classes of the record). The record names the
    ghost-number-0 classes with one-loop graphs and at most three legs (cost); the four-leg ones carry no ``E1``
    statement at all, which a run whose scope ends after the readouts does not need (no C10). The records' back-end
    is added under its own name with the capabilities of the records."""
    import numpy as np
    from toy_two_loop import model as toy_model
    from toy_two_loop import recorded as rec

    order1 = toy_model.derive_order1()
    model = order1.model
    lf = loop_factor(1)

    def scaled(form) -> LocalFunctional:
        return LocalFunctional.integrate(form.functional(order1.context).scale(lf))

    report_b = toy_model.order1_store(order1)
    store = OrderStore(model.fields, target=2)
    for e in report_b:
        store.add(e)
    store.add(
        StoreEntry(
            "Lambda1",
            1,
            Role.BREAKING,
            {(0, -1): scaled(order1.n0), (1, -1): scaled(order1.n1)},
            "the toy's ghost-number-1 class keys of order 1 (auxiliary)",
            "B",
            False,
        )
    )
    store.record_classes("hatDelta1", [toy_model.SUBGRAPH_CLASS])
    tree = toy_model.tree_store(model, order1.brst)
    one = ClassComputer(
        model,
        tree,
        1,
        families=toy_model.families(model, tree, 1),
        propagators=graph_propagators(model, tree),
        processes=1,
    )
    fp = Fingerprinter(model, default_field(), toy_model.FIT_DIMENSION, values=toy_model.VALUES)
    # the ghost-number-0 classes with one-loop graphs and at most three legs (C12 on their graphs takes about a
    # second; the four-leg classes with two S legs take minutes each in the one-loop back-end): the record names these
    ghost0 = tuple(
        tuple(c.fields)
        for c in driver.leg_classes(model, 0, physical=False)
        if len(c.fields) <= 3 and one.records(c.fields)[1]
    )
    sub = toy_model.SUBGRAPH_CLASS
    records = []
    for cls, g_number in [(c, 0) for c in ghost0] + [(sub, 1)]:
        for g in one.compute(cls, fp, one.samples(fp, cls, 2)).graphs:
            keys = tuple(sorted(rk for rk, v in g.laurent.coefficients.items() if np.any(np.asarray(v) % fp.field.p)))
            records.append(GraphTagRecord(g.name, g_number, keys, (), 1))
    witness = check_tag_witness(records)
    assert witness.clean and witness.graphs == len(records) > 0 and witness.orders == (1,)
    assert ghost0 and sum(r.ghost_number == 0 for r in records) >= len(ghost0)
    # the detector sees a tagged key of a ghost-number-0 graph (negative control of the witness)
    tagged = [GraphTagRecord("probe", 0, ((1, 1),), (), 1)]
    assert not check_tag_witness(records + tagged, raise_on_violation=False).clean
    zero = StructuralZero(
        1,
        ghost0,
        True,
        witness,
        "toy: S0 and the cubic singlet vertices carry no hatted object and no fermion (O1-O4 of GB 2.10: the fixture's "
        "statement); C12 computed on the one-loop graphs of every recorded class and of (F, gh_X)",
    )
    return {"model": model, "order1": order1, "store": store, "zero": zero, "toy": toy_model, "rec": rec}


def _toy_options(
    toy, out, selection, *, forms=("coupling", "coefficient_parameters"), name="recorded", **kw
) -> RunOptions:
    tm, rec = toy["toy"], toy["rec"]

    def factory(model, store, order, options):
        toy.setdefault("handed", []).append((order, options.insertion_model))
        return rec.loop_backend_factory(model, store, order, options)

    factory.capabilities = rec.backend().capabilities
    if forms is not None:
        factory.insertion_model_forms = frozenset(forms)
    if name not in driver.ADDED_LOOP_BACKENDS:
        add_loop_backend(name, factory)
    opts = dict(
        # the toy has no all-order basis: its models are written in the direct (coupling) form
        coefficient_parameters=False,
    )
    opts.update(kw)
    return RunOptions(
        output=out,
        order=2,
        target=2,
        # the toy's hatDelta1 comes from the toy fixture, not from a fit of the loop: "not recorded", inserted on purpose
        insert_unverified=True,
        insert_unchecked=True,  # a synthetic / fixture store: its checks are not recorded
        loop_backend=name,
        **opts,
        classes=selection,
        cache=False,
        processes=1,
        structural=[toy["zero"]],
        fixed=tm.VALUES,
        basis=lambda ctx, g, classes: [e for c in classes for e in tm.class_elements(ctx, c, hats=True)],
        families=lambda model, store, order, bookkeeping: tm.families(model, store, order, bookkeeping),
    )


@pytest.fixture(scope="module")
def toy_run(toy, tmp_path_factory):
    out = tmp_path_factory.mktemp("toy_order2")
    sel = {
        "order": 2,
        "ghost_number_0": [],
        "ghost_number_1": [["E", "gh_X"]],
        "through": "readouts",
        "reason": TOY_REASON,
    }
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(driver, "ADDED_LOOP_BACKENDS", {})
        result = run_from_store(toy["model"], toy["store"], _toy_options(toy, out, sel), brst=toy["order1"].brst)
    return result, out


def _functional(model, text: str) -> LocalFunctional:
    return LocalFunctional(model.fields, Expression.parse(text), _canonical=True)


def _expected(toy, select) -> LocalFunctional:
    """``kappa`` times the oracle's ``S_B`` keys ``(r, k)`` that ``select`` takes, on the structures ``gbar`` and
    ``ghat`` of ``(gh_X, E)`` (vertex functions of order 2: ``i x (-i kappa) x oracle``)."""
    rec = toy["rec"]
    model = toy["model"]
    cls = rec.ORIENTATIONS[1]
    kappa = rec.normalisation(toy["order1"], cls).kappa
    structs = rec.outer_structures(model)
    out = LocalFunctional(model.fields)
    for (mono, r, k), v in rec.oracle_keys_now("S_B").items():
        if select(mono, r, k):
            name = "gbar" if mono == "qbar2" else "ghat"
            c = kappa * v
            coefficient = Expression.num(c.numerator) / Expression.num(c.denominator)
            out = LocalFunctional.integrate(out + structs[name].scale(coefficient))
    return out


def _equal(model, a: LocalFunctional, b: LocalFunctional, dimension: int) -> bool:
    from toy_two_loop import model as tm

    fp = Fingerprinter(model, default_field(), dimension, values=tm.VALUES)
    return fp.equal(a, b)


def test_the_toy_at_order_two_through_the_loop(toy, toy_run):
    """The order-2 step of the loop on the toy's class ``(E, gh_X)`` (recorded back-end, forest form, bookkeeping B):
    per class, as vertex functions in ``(1/(16 pi^2))^2``, the pole counterterms ``C_j = -i pole(j)`` and the finite
    part are ``kappa`` times the oracle's ``S_B`` keys and ``X_2`` (the loop part; the toy has no tree) is ``kappa x
    (-5/432) gbar gh_X dd E``, with the package's constant ``kappa = 2 gF gD gA gB`` computed at test time
    (``-i kappa`` on the class sum). Cited (report 02_method sec:m-beyond; GENERAL_BOOKKEEPING 3.2): the
    physical keys ``1/72`` (``eta/eps^2``) and ``-5/432`` (``eta/eps``), no ``eta^0`` term; at the toy's point
    ``kappa = 420``, so ``C_1 = -35/6`` and ``X_2 = -175/36`` on ``gbar gh_X dd E`` (toy_fixture, 'Conventions')."""
    rec, tm = toy["rec"], toy["toy"]
    model = toy["model"]
    result, out = toy_run
    cls = rec.ORIENTATIONS[1]
    kappa = rec.normalisation(toy["order1"], cls).kappa
    v = tm.VALUES
    assert kappa == 2 * v["gF"] * v["gD"] * v["gA"] * v["gB"] == 420
    phys = rec.oracle_physical()["S_B"]
    assert phys == {(1, 2): Fraction(1, 72), (1, 1): Fraction(-5, 432)}
    assert -kappa * phys[(1, 2)] == Fraction(-35, 6) and kappa * phys[(1, 1)] == Fraction(-175, 36)
    doc = json.loads((out / "toy_two_loop_order2_classes.json").read_text())
    assert list(doc["classes"]) == ["gh_X E"]
    got = doc["classes"]["gh_X E"]
    assert got["ghost_number"] == 1 and set(got["C"]) == {"1", "2"}
    for j in (1, 2):
        expect = _expected(toy, lambda mono, r, k, j=j: k - r == j).scale(-1)
        for D in (4, 6):
            assert _equal(model, _functional(model, got["C"][str(j)]), LocalFunctional.integrate(expect), D), (j, D)
    finite = _expected(toy, lambda mono, r, k: r == k)
    x2 = _expected(toy, lambda mono, r, k: r == k and mono == "qbar2")
    for D in (4, 6):
        assert _equal(model, _functional(model, got["finite"]), finite, D)
    assert _equal(model, _functional(model, got["X_loop"]), x2, 4)
    gbar = rec.outer_structures(model)["gbar"]
    assert _equal(
        model, _functional(model, got["X_loop"]), LocalFunctional.integrate(gbar.scale(Expression.num(-175) / 36)), 4
    )
    assert not _equal(
        model, _functional(model, got["X_loop"]), LocalFunctional.integrate(gbar.scale(Expression.num(175) / 36)), 4
    )
    c1 = _functional(model, got["C"]["1"])
    phys_c1 = LocalFunctional.integrate(c1.physical(model.simplifier()))
    assert _equal(model, phys_c1, LocalFunctional.integrate(gbar.scale(Expression.num(-35) / 6)), 4)
    # review M1: the class sum holds the graph (c') with the inserted order-1 vertex hatDelta1, generated from the
    # store the loop holds (its vertex families and its graph computer are built from that one store)
    assert result.report.results["2"]["graphs_with_inserted_vertices"] == {"gh_X E": {"hatDelta1": 1}}
    assert "hatDelta1" in json.loads((out / MANIFEST).read_text())["orders"]["2"]["inserted_families"]
    # the recorded back-end got the driver's format-2 insertion model of order 2 (the decision of 2026-12-01 23:35 UTC
    # and 2026-12-02 01:25 UTC): the written model with the toy's hatDelta1 vertex, its file and digest
    ((order, ins),) = [h for h in toy["handed"] if h[1] is not None and h[1].path.parent == out.resolve()]
    _check_handed_insertion_model(result, order, ins, {"hatDelta1"})
    assert [p["name"] for p in ins.model.data["particles"] if p.get("source_of")] == ["src_X"]  # W1: in place


def test_the_toy_run_is_partial_with_the_steps_not_run_named(toy, toy_run):
    """The selection's scope ends after the readouts: the run is ``partial`` (no model file, no order-2 store
    entries), the steps on the whole basis are recorded as not run with the selection's reason, the manifest names
    the back-end by its own name and identity, the selected class as finished, and the zero-by-structure record."""
    rec = toy["rec"]
    result, out = toy_run
    assert result.report.status == "partial" and not result.report.passed
    m = _manifest(out)
    assert m["status"] == "partial" and m["orders"]["2"]["status"] == "partial"
    o2 = m["orders"]["2"]
    assert o2["loop_backend"]["name"] == "recorded" and o2["loop_backend"]["identity"] == rec.backend().cache_id
    assert o2["loop_backend"]["identity"].startswith("RecordedLaurentBackend[")
    assert o2["classes"]["selected"] == {"0": [], "1": [["gh_X", "E"]]} and o2["classes"]["finished"] == [["gh_X", "E"]]
    assert o2["steps"] == ["insertable", "rule1", "insertion_model", "graphs", "readouts"]
    assert set(o2["not_run"]) == {
        "poles",
        "pole_identity",
        "breaking",
        "restoring",
        "remainders",
        "store",
        "coverage",
        "model",
    }
    assert all(TOY_REASON in why for why in o2["not_run"].values())
    assert m["run"]["structural"][0]["order"] == 1 and m["run"]["class_selection"]["document"]["through"] == "readouts"
    assert max(result.store.loop_orders()) == 1 and not (out / "toy_two_loop_renormalised.json").exists()
    graphs = next(s for s in result.report.steps if s.name == "graphs")
    assert graphs.summary["graphs"] == 2 and graphs.summary["loop_backend"] == "recorded"


def test_a_toy_class_the_records_do_not_serve_has_no_sum(toy, tmp_path):
    """A selected class whose order-2 graphs the records do not hold (``(gh_X, F)``) is refused by name after the
    back-end was asked about every graph (``supports``), the other selected class finishes, the refused one gets no
    class sum (no readouts are written) and the loop stops by :class:`~hepkit_renorm.driver.ClassRefused`."""
    sel = {
        "order": 2,
        "ghost_number_0": [],
        "ghost_number_1": [["E", "gh_X"], ["F", "gh_X"]],
        "through": "readouts",
        "reason": TOY_REASON,
    }
    with pytest.raises(ClassRefused, match=r"refused 1 selected class\(es\), which have no class sum: gh_X F"):
        run_from_store(toy["model"], toy["store"], _toy_options(toy, tmp_path, sel), brst=toy["order1"].brst)
    m = _manifest(tmp_path)
    classes = m["orders"]["2"]["classes"]
    assert classes["finished"] == [["gh_X", "E"]] and list(classes["refused"]) == ["gh_X F"]
    assert "does not support the graph" in classes["refused"]["gh_X F"]
    assert m["status"] == "failed" and m["error"]["type"] == "ClassRefused"
    assert not (tmp_path / "toy_two_loop_order2_classes.json").exists()


@pytest.mark.parametrize("through", ["poles", "all"])
def test_a_whole_basis_step_needs_every_class_with_a_graph(toy, tmp_path, through):
    """A selection whose scope reaches the steps on the whole basis (``"poles"``: ``deltaS^(2)`` and the pole
    identity, the scope of decision D12; ``"all"``) but holds only ``(E, gh_X)`` of the toy: after the graphs and the
    readouts of the selected class, the step ``poles`` refuses before it computes anything, by
    :class:`~hepkit_renorm.driver.IncompleteClassSelection` naming the ghost-number-0 classes with order-2 graphs that
    the selection lacks (the toy has such classes, exact_ref report 8); a missing class is never a zero."""
    sel = {
        "order": 2,
        "ghost_number_0": [],
        "ghost_number_1": [["E", "gh_X"]],
        "through": through,
        "reason": "test of the refusal of an incomplete selection",
    }
    with pytest.raises(driver.IncompleteClassSelection, match="the selection lacks") as err:
        run_from_store(toy["model"], toy["store"], _toy_options(toy, tmp_path, sel), brst=toy["order1"].brst)
    assert err.value.missing and all(
        sum(toy["model"].fields[x].ghost_number for x in c) == 0 for c in err.value.missing
    )
    m = _manifest(tmp_path)
    assert m["status"] == "failed" and m["error"]["type"] == "IncompleteClassSelection"
    assert m["orders"]["2"]["steps"] == ["insertable", "rule1", "insertion_model", "graphs", "readouts"]
    assert {tuple(c) for c in m["orders"]["2"]["classes"]["missing"]["0"]} == set(err.value.missing)
    assert (tmp_path / "toy_two_loop_order2_classes.json").exists()


def test_bstar_keys_keep_the_recorded_remainder_graph(toy):
    """exact_ref review F4: the records of graph (c') are tied to the name and the Laurent keys of ``hatDelta1``. In
    the B* store of target 3 written by the loop the entry has the keys ``(n, 0)``, ``n <= 2``; on the toy ``n >= 1``
    vanish (no key with ``r - k >= 1`` and no ``eps^n`` tree term) and are not written, so (c') is still served; a
    non-zero ``hatDelta1[(1, 0)]`` makes the records refuse (c'): those records must then be re-recorded from that
    store (``S/exact_ref/make_records.py`` with the B* store)."""
    rec, tm = toy["rec"], toy["toy"]
    model = toy["model"]
    be = rec.backend()
    request = LoopRequest(order=2, bookkeeping="B")

    def c_prime(store):
        cc = ClassComputer(
            model,
            store,
            2,
            backend=be,
            families=tm.families(model, store, 2, "B"),
            propagators=graph_propagators(model, store),
        )
        (graph,) = [g for g in cc.records(rec.ORIENTATIONS[1])[1] if g.loops == 1]
        return graph

    t3 = OrderStore(model.fields, target=3)
    for e in toy["store"]:
        t3.add(e)
    assert be.supports(c_prime(t3), request)
    hat = toy["store"].entry("hatDelta1")
    deeper = dataclasses.replace(hat, laurent={(0, 0): hat.coefficient(0, 0), (1, 0): hat.coefficient(0, 0)})
    t3b = OrderStore(model.fields, target=3)
    for e in toy["store"]:
        t3b.add(deeper if e.name == "hatDelta1" else e)
    assert not be.supports(c_prime(t3b), request)


def test_the_back_end_gets_the_insertion_model_in_a_form_it_reads(toy, toy_run, tmp_path):
    """The coordinator's decision of 2026-12-02 (FOR_ADAPTERS 11-13): the driver hands each back-end the insertion model
    in a form the back-end declares it reads (``insertion_model_forms``). With the recorded toy back-end: one that reads
    only the coupling form gets it although the run's own form is the internal-parameter one (the default at order 2,
    which the toy cannot even be written in), and its readouts equal, string for string, those of the toy run whose
    back-end reads the run's form; the manifest names the form handed. A back-end that declares no form, or only a form
    the driver does not write, is refused by name before anything is written."""
    sel = {
        "order": 2,
        "ghost_number_0": [],
        "ghost_number_1": [["E", "gh_X"]],
        "through": "readouts",
        "reason": TOY_REASON,
    }
    out = tmp_path / "coupling_only"
    opts = _toy_options(toy, out, sel, forms=("coupling",), name="recorded_coupling", coefficient_parameters=None)
    res = run_from_store(toy["model"], toy["store"], opts, brst=toy["order1"].brst)
    assert res.report.status == "partial" and res.manifest["run"]["coefficient_parameters"] is True
    rec = res.manifest["orders"]["2"]["insertion_model"]
    assert rec["form"] == "coupling"
    ((order, ins),) = [h for h in toy["handed"] if h[1] is not None and h[1].path.parent == out.resolve()]
    assert ins.form == "coupling" and order == 2
    _, ref_out = toy_run
    ref = json.loads((ref_out / "toy_two_loop_order2_classes.json").read_text())["classes"]
    got = json.loads((out / "toy_two_loop_order2_classes.json").read_text())["classes"]
    assert got == ref
    assert json.loads((ref_out / MANIFEST).read_text())["orders"]["2"]["insertion_model"]["form"] == "coupling"
    for forms, what in (
        (None, "declares no insertion-model form"),
        (("vertex_form",), r"reads the insertion-model forms \['vertex_form'\] only"),
    ):
        name = "recorded_none" if forms is None else "recorded_other"
        bad = tmp_path / name
        with pytest.raises(BackendCapabilityError, match=f"'{name}' {what}"):
            run_from_store(
                toy["model"], toy["store"], _toy_options(toy, bad, sel, forms=forms, name=name), brst=toy["order1"].brst
            )
        assert not bad.exists()


def test_a_graph_whose_legs_are_not_its_class_is_refused(toy, tmp_path, monkeypatch):
    """The driver's own check of every graph's external legs against its class (package mutant m9, review m6 (e)):
    when the graph generation hands the loop, for the selected class ``(E, gh_X)``, graphs of another class (here those
    of ``(F, gh_X)``), the class is refused naming the graph and its legs, with no class sum."""
    real = driver.ClassComputer

    class Swapped(real):
        def records(self, fields):
            if sorted(fields) == sorted(toy["toy"].TOY_CLASS):
                return super().records(toy["toy"].SUBGRAPH_CLASS)
            return super().records(fields)

    monkeypatch.setattr(driver, "ClassComputer", Swapped)
    sel = {
        "order": 2,
        "ghost_number_0": [],
        "ghost_number_1": [["E", "gh_X"]],
        "through": "readouts",
        "reason": TOY_REASON,
    }
    with pytest.raises(
        ClassRefused, match=r"gh_X E: ValueError: graph .*: external legs \['F', 'gh_X'\]|external legs"
    ):
        run_from_store(toy["model"], toy["store"], _toy_options(toy, tmp_path, sel), brst=toy["order1"].brst)
    m = _manifest(tmp_path)
    assert list(m["orders"]["2"]["classes"]["refused"]) == ["gh_X E"] and not m["orders"]["2"]["classes"]["finished"]
    assert "external legs" in m["orders"]["2"]["classes"]["refused"]["gh_X E"]
    assert not (tmp_path / "toy_two_loop_order2_classes.json").exists()


def test_the_records_class_is_the_class_of_their_legs(toy):
    """exact_ref review F7, checked where the loop consumes the records: every record's ``class`` is the field list
    of its ``legs`` (the loop itself checks the external legs of every graph it asks the back-end for)."""
    for g in toy["rec"].records()["graphs"]:
        assert tuple(g["class"]) == tuple(leg["field"] for leg in g["legs"]), g["label"]
