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

from hepkit_renorm import driver, model_from_dict
from hepkit_renorm import tensors as tn
from hepkit_renorm.__main__ import main
from hepkit_renorm.backend import Capabilities, LoopRequest, PreparedGraph
from hepkit_renorm.brst import BRST
from hepkit_renorm.class_results import ClassComputer
from hepkit_renorm.diagrams import graph_propagators
from hepkit_renorm.driver import (
    LOOP_BACKEND_NAMES,
    MANIFEST,
    BackendCapabilityError,
    ClassRefused,
    OrderNotSupported,
    RunOptions,
    RunOptionsError,
    add_loop_backend,
    check_coverage,
    loop_backend_factory,
    renormalise,
    run_from_store,
)
from hepkit_renorm.exact import default_field
from hepkit_renorm.fingerprint import Fingerprinter, is_zero
from hepkit_renorm.functional import LocalFunctional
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
"""The fingerprint dimensions of the remainder fits of the chiral-QED runs (``--fit-dimensions 6``), verified in the
same dimension (``--fit-check-dimension 6``): the one-loop back-end is many times slower in ``D = 8``."""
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
    add_loop_backend("two_loop_stand_in", _stand_in(Capabilities(2, frozenset({"A", "B"}), False)))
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
    plan = driver._plan(RunOptions(output=tmp_path, order=2, target=3, classes="all"), model, store=store(3, [1]))
    assert not plan.rerun and plan.first == 2
    with pytest.raises(RunOptionsError, match="nothing to compute up to order 1"):
        driver._plan(RunOptions(output=tmp_path, order=1, target=2), model, store=store(2, [1]))
    with pytest.raises(RunOptionsError, match=r"holds the orders \[2\], not 1..2"):
        driver._plan(RunOptions(output=tmp_path, order=2, target=3, classes="all"), model, store=store(3, [2]))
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
    common += ["--fit-check-dimension", "6"]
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
        "capabilities": {"max_order": 1, "bookkeepings": ["A", "B"], "exact_finite": False},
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
    assert m["run"]["fit_dimensions"] == list(FIT) and m["run"]["fit_check_dimension"] == FIT[0]
    assert {"remainders", "store", "coverage", "model"} <= set(m["orders"]["1"]["steps"])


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
        fit_check_dimension=FIT[0],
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
    add_loop_backend("two_loop_stand_in", _stand_in(Capabilities(2, frozenset({"B"}), False)))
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
    add_loop_backend("one_loop_stand_in", _stand_in(None))  # no declared capabilities: checked when built
    nonzero = LocalFunctional.integrate(store.entry("DeltaS1").coefficient(0, 0).scale(Expression.num(3) / 7))
    e1_entry, eta = store.entry("E1"), store.entry("deltaS1_eta")
    plus = LocalFunctional.integrate(e1_entry.coefficient(1, 0) + nonzero)
    e1 = _replaced(store, "E1", {**e1_entry.laurent, (1, 0): plus})
    # C6 on the store: E1[n] = -sum_(r-k=n) deltaS1_eta[(r, -k)], so the auxiliary entry moves with it
    e1 = _replaced(
        e1, "deltaS1_eta", {**eta.laurent, (2, -1): LocalFunctional.integrate(eta.coefficient(2, -1) - nonzero)}
    )
    opts = dict(order=2, target=3, classes="all", loop_backend="one_loop_stand_in", processes=1)
    with pytest.raises(BackendCapabilityError, match="order 2 needs two-loop graphs"):
        run_from_store(model, e1, RunOptions(output=tmp_path / "accepted", **opts))
    m = _manifest(tmp_path / "accepted")
    assert m["orders"]["2"]["steps"] == ["insertable"] and m["error"]["type"] == "BackendCapabilityError"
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
        fit_check_dimension=FIT[0],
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
        fit_check_dimension=FIT[0],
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

    capabilities = Capabilities(2, frozenset({"B"}), False)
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


@pytest.mark.slow
def test_order_two_on_zero_data_reaches_the_pole_identity(qed_runs, tmp_path):
    """Plumbing of the order-2 step on chiral QED from the target-2 store of the loop (its ``hatDelta1`` inserted),
    with :class:`_ZeroTwoLoop` and the scope ``"poles"`` of decision D12: graphs, readouts, ``deltaS^(2)`` on the whole
    ghost-number-0 basis and the pole identity per pole order run; with zero loop data ``deltaS^(2) = 0`` and the
    renormalisation constants are zero, the pole identity fails exactly where the tree side ``[S_q(C)]^(2)`` has a pole
    (recorded as failed checks, never raised), the run is ``partial`` and the later steps are named as not run."""
    model = _qed()
    store = _store(model, qed_runs["dir"] / "t2")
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
        fit_check_dimension=FIT[0],
    )
    res = run_from_store(model, store, opts, brst=BRST(model))
    assert res.report.status == "partial" and not res.report.passed
    m = _manifest(tmp_path)
    o2 = m["orders"]["2"]
    assert m["status"] == "partial" and o2["status"] == "partial"
    assert o2["steps"] == ["insertable", "graphs", "readouts", "poles", "pole_identity"]
    assert set(o2["not_run"]) == {"breaking", "restoring", "remainders", "store", "coverage", "model"}
    assert o2["loop_backend"] == {
        "name": "zero_two_loop",
        "identity": "ZeroTwoLoopStandIn",
        "capabilities": {"max_order": 2, "bookkeepings": ["B"], "exact_finite": False},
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
    store = _store(model, t3)
    assert not driver.quadratic_pieces(store, 2, BRST(model))  # the premise: no tree side at order 2
    add_loop_backend("zero_two_loop", _zero_two_loop)
    sel = {"order": 2, "ghost_number_0": "all", "ghost_number_1": "all"}
    opts = RunOptions(
        output=tmp_path,
        order=2,
        target=3,
        classes=sel,
        loop_backend="zero_two_loop",
        cache=False,
        processes=PROCESSES,
        fit_dimensions=FIT,
        fit_check_dimension=FIT[0],
    )
    res = run_from_store(model, store, opts, brst=BRST(model))
    assert res.report.status == "done", res.report.error
    m = _manifest(tmp_path)
    assert m["status"] == "done"
    steps = m["orders"]["2"]["steps"]
    for name in ("insertable", "graphs", "readouts", "poles", "pole_identity", "breaking", "restoring"):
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
    the admission holds (no ghost-number-0 vertex of the toy has a hatted object or a fermion, O1-O4 of GB 2.10) and
    the C12 witness is computed here on what the toy's order 1 computes, the graphs of the class ``(F, gh_X)`` (their
    keys; a one-loop graph has no child; the toy computes no ghost-number-0 graph, so ``E1 = 0`` rests on the
    admission). The records' back-end is added under its own name with the capabilities of the records."""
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
    one = toy_model.computer(model, toy_model.tree_store(model, order1.brst), 1)
    fp = Fingerprinter(model, default_field(), toy_model.FIT_DIMENSION, values=toy_model.VALUES)
    ghost0 = tuple(tuple(c.fields) for c in driver.leg_classes(model, 0, physical=False) if one.records(c.fields)[1])
    sub = toy_model.SUBGRAPH_CLASS
    records = []
    for g in one.compute(sub, fp, one.samples(fp, sub, 2)).graphs:
        keys = tuple(sorted(rk for rk, v in g.laurent.coefficients.items() if np.any(np.asarray(v) % fp.field.p)))
        records.append(GraphTagRecord(g.name, 1, keys, (), 1))
    witness = check_tag_witness(records)
    assert witness.clean and witness.graphs == len(records) > 0 and witness.orders == (1,)
    zero = StructuralZero(
        1,
        ghost0,
        True,
        witness,
        "toy: S0 and the cubic singlet vertices carry no hatted object and no fermion (O1-O4 of GB 2.10 hold); C12 on "
        "the computed graphs of order 1 (class (F, gh_X))",
    )
    return {"model": model, "order1": order1, "store": store, "zero": zero, "toy": toy_model, "rec": rec}


def _toy_options(toy, out, selection) -> RunOptions:
    tm, rec = toy["toy"], toy["rec"]

    def factory(model, store, order, options):
        return rec.loop_backend_factory(model, store, order, options)

    factory.capabilities = rec.backend().capabilities
    if "recorded" not in driver.ADDED_LOOP_BACKENDS:
        add_loop_backend("recorded", factory)
    return RunOptions(
        output=out,
        order=2,
        target=2,
        loop_backend="recorded",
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
    assert o2["steps"] == ["insertable", "graphs", "readouts"]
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
    assert m["orders"]["2"]["steps"] == ["insertable", "graphs", "readouts"]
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


def test_the_records_class_is_the_class_of_their_legs(toy):
    """exact_ref review F7, checked where the loop consumes the records: every record's ``class`` is the field list
    of its ``legs`` (the loop itself checks the external legs of every graph it asks the back-end for)."""
    for g in toy["rec"].records()["graphs"]:
        assert tuple(g["class"]) == tuple(leg["field"] for leg in g["legs"]), g["label"]
