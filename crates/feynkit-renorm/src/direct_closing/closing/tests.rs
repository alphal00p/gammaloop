//! Steps 6 to 15 on chiral QED at order 1, target 2 (the closing fixture of `close::tests`), with the `#[cfg(test)]`
//! double of the fit verification's emitter: steps 6 to 14 close order 1, and the release of step 15 refuses
//! `UnaccountedDecision` at each of step 11's two obligations, by name (their emitter is owed; no test double records
//! them). The positive release (the order-1 store, its provenance, the report, its admission at order 2) is owed with
//! that emitter. Without the fit verification's records the gate refuses `UnaccountedDecision`.

use std::collections::BTreeSet;

use serde_json::{Value, json};

use super::{Core, checks_by_name, close_order, finish, producer_scope_step, release};
use crate::certificate::{self, RefusalName};
use crate::direct::{DirectOptionLabel, ExternalSpace};
use crate::direct_closing::close::tests::{Case, ctx_of, hold, neg, sum};
use crate::direct_closing::decide::{Decider, test_double};
use crate::direct_closing::{DirectClosingError, gate};
use crate::mu_ladder::binding::BindingKind;

fn core<'a>() -> Core<'a> {
    Core {
        target: 2,
        option: DirectOptionLabel::A,
        space: ExternalSpace::DDimensional,
        lower: None,
        run_model: None,
        binding: (BindingKind::GateVerdictDirect, "7".repeat(64)),
        join: None,
        sampling: json!({"seed": 0, "prime_offset": 0, "default": true}),
        fields: vec![998_244_353],
        symbolic: false,
        provisional: false,
        scope: crate::direct_closing::StepScope::full(),
    }
}

fn doubles(on: bool) {
    if on { test_double::fit_on() } else { test_double::fit_off() }
}

/// Every check exactly once, by name, with one of the four statuses.
fn once_each(checks: &[Value]) {
    let names: Vec<&str> = checks.iter().map(|c| c["check"].as_str().expect("a name")).collect();
    let set: BTreeSet<&str> = names.iter().copied().collect();
    assert_eq!(set.len(), names.len(), "a check named twice: {names:?}");
    for c in checks {
        assert!(["passed", "not_applicable", "owed", "made elsewhere"].contains(&c["status"].as_str().unwrap()), "{c}");
    }
}

/// The release refuses `UnaccountedDecision` at the step-11 obligation of the stage `stage`, its identity named.
fn unaccounted_at(e: &DirectClosingError, stage: &str) {
    match e {
        DirectClosingError::Gate(g) => {
            assert_eq!(g.name, RefusalName::UnaccountedDecision, "{g}");
            assert_eq!(g.identity.as_ref().map(|i| i.stage.as_str()), Some(stage), "{g}");
        }
        other => panic!("not refused UnaccountedDecision at {stage}: {}: {other}", other.name()),
    }
}

/// Steps 6 to 14 close order 1; step 15 (in `finish`) refuses `UnaccountedDecision` at step 11's first obligation
/// (`restoring_solve`), and the release with that one set aside refuses at the second (`restoring_verification`):
/// their emitter is owed, `X_1` is non-zero, so the gate admits no exact or modular record for it as formed. With
/// both set aside, the release on every other decision passes. The positive release of steps 15 and 16 (the
/// store, the report, the admission at order 2) is owed with that emitter.
#[test]
fn steps_6_to_15_close_order_one_and_the_release_refuses_both_step_11_obligations() {
    let _d = test_double::guard();
    let case = Case::new();
    let m = &case.model;
    let (f, x, tm1, t0) = case.pieces();
    let data = case.data(vec![((0, 1), sum(&[&f, &neg(m, &tm1)])), ((0, 0), sum(&[&x, &neg(m, &t0)]))], vec![]);
    let (_lock, _scope) = hold();
    certificate::set_producer_fields(&[998_244_353]);
    doubles(true);
    let ctx = ctx_of(m, 1);
    let core = core();
    let mut dec = Decider::new(m, &producer_scope_step(1, 2));
    let mut ev = json!({"order": 1});
    let closed = close_order(&ctx, &data, &core, &mut dec, &mut ev).unwrap_or_else(|r| panic!("{}: {}", r.refusal.name(), r.refusal));
    assert_eq!(ev["existence"]["outcome"], "exists", "{}", ev["existence"]);
    // step 11's two obligations: formed once each, in this order, and without a record
    let solve_stages = ["restoring_solve", "restoring_verification"];
    let formed: Vec<&str> =
        dec.ledger.obligations().iter().map(|o| o.stage.as_str()).filter(|s| solve_stages.contains(s)).collect();
    assert_eq!(formed, solve_stages, "step 11: exactly its two obligations, each once");
    // the step's records, kept for the second call and recorded again, as they were, for step 15
    let records = gate::drain().expect("drained");
    assert!(!records.iter().any(|c| solve_stages.contains(&c.identity.stage.as_str())), "no record for step 11's obligations");
    for c in &records {
        certificate::record(c.clone());
    }
    let r = finish(1, &core, &dec, closed, ev).err().expect("refused at step 15");
    unaccounted_at(&r.refusal, "restoring_solve");
    let others: Vec<_> = dec.ledger.obligations().iter().filter(|o| o.stage != "restoring_solve").cloned().collect();
    let replay = |c: &certificate::Certificate| dec.ledger.operand(&c.identity).cloned();
    let e = gate::release(&others, dec.ledger.kept(), &records, &core.fields, &replay).err().expect("refused");
    unaccounted_at(&e, "restoring_verification");
    // with both set aside, the release on every other decision of steps 6 to 14 and their kept candidates: released,
    // each obligation in exactly one of the two calls
    let decided: Vec<_> = others.iter().filter(|o| o.stage != "restoring_verification").cloned().collect();
    let released = gate::release(&decided, dec.ledger.kept(), &records, &core.fields, &replay).expect("released");
    assert!(released.invariants.obligations >= 1, "{released:?}");
    assert_eq!(released.invariants.obligations + released.classifications.obligations, decided.len(), "{released:?}");
    doubles(false);
    certificate::take();
}

#[test]
fn without_the_fit_verifications_records_the_gate_refuses() {
    let _d = test_double::guard();
    let case = Case::new();
    let m = &case.model;
    let (f, x, tm1, t0) = case.pieces();
    let data = case.data(vec![((0, 1), sum(&[&f, &neg(m, &tm1)])), ((0, 0), sum(&[&x, &neg(m, &t0)]))], vec![]);
    let (_lock, _scope) = hold();
    doubles(true);
    test_double::fit_off();
    let ctx = ctx_of(m, 1);
    let core = core();
    let mut dec = Decider::new(m, &producer_scope_step(1, 2));
    let mut ev = json!({});
    let closed = close_order(&ctx, &data, &core, &mut dec, &mut ev).unwrap_or_else(|r| panic!("{}", r.refusal));
    assert!(closed.fitted_keys.iter().sum::<usize>() > 0);
    let e = release(&core, &dec, closed.fitted_keys).unwrap_err();
    assert_eq!(e.name(), "UnaccountedDecision", "{e}");
    assert!(e.to_string().contains("FitVerification"), "{e}");
    doubles(false);
    certificate::take();
}

#[test]
fn every_check_has_exactly_one_status_by_name() {
    for (l, t, space) in [
        (1, 2, ExternalSpace::DDimensional),
        (2, 2, ExternalSpace::DDimensional),
        (1, 1, ExternalSpace::FourDimensional),
        (2, 3, ExternalSpace::DDimensional),
        (3, 4, ExternalSpace::DDimensional),
    ] {
        let passed = vec![json!({"check": if space == ExternalSpace::FourDimensional { "C2 direct (P_ext form)" } else { "C2 direct" }}), json!({"check": "D-4"})];
        let checks = checks_by_name(l, t, space, false, &passed);
        once_each(&checks);
        let status = |n: &str| checks.iter().find(|c| c["check"] == n).map(|c| c["status"].as_str().unwrap().to_owned());
        assert_eq!(status("C9").as_deref(), Some("owed"));
        assert_eq!(status("C3").as_deref(), Some("not_applicable"));
        assert_eq!(status("M13 direct").as_deref(), Some(if l >= 2 { "passed" } else { "not_applicable" }));
        // Made elsewhere up to the highest admitted composition order
        let reviewed = crate::direct_closing::compose::REVIEWED_COMPOSITION_ORDER;
        let c13 = if l == t { "not_applicable" } else if l + 1 <= reviewed { "made elsewhere" } else { "owed" };
        assert_eq!(status("C13 on a<l>").as_deref(), Some(c13), "l = {l}, T = {t}");
        let c13_detail = checks.iter().find(|c| c["check"] == "C13 on a<l>").map(|c| c["detail"].to_string()).unwrap();
        match (l, t) {
            (2, 3) => assert_eq!(c13, "made elsewhere", "the M1 of a2 runs at check 10 of order 3"),
            (3, 4) => {
                assert_eq!(c13, "owed");
                assert!(c13_detail.contains("DirectAdmissionBeyondOrderThree stops that M1"), "{c13_detail}");
            }
            _ => {}
        }
        // The numeric text names no refusal of a symbolic model at the reading
        let covariance = checks.iter().find(|c| c["check"] == "flavour covariance (step 14)").unwrap();
        assert!(!covariance["detail"].to_string().contains("refused at the reading"), "{covariance}");
        if space == ExternalSpace::FourDimensional {
            assert!(status("C1 (physical keys)").is_some() && status("C1").is_none());
        } else {
            assert!(status("C1").is_some());
        }
        if l == t {
            assert_eq!(status("N1 (read-back) on a<l>").as_deref(), Some("not_applicable"));
        }
    }
}

#[test]
fn a_symbolic_closing_records_step_14_owed_and_a_numeric_one_not_applicable() {
    // The symbolic closing is no longer refused; step 14 is named `owed`, never `not_applicable`
    let passed = vec![json!({"check": "C2 direct"}), json!({"check": "D-4"})];
    for (symbolic, want) in [(true, "owed"), (false, "not_applicable")] {
        let checks = checks_by_name(1, 2, ExternalSpace::DDimensional, symbolic, &passed);
        once_each(&checks);
        let step14: Vec<&Value> = checks.iter().filter(|c| c["check"] == "flavour covariance (step 14)").collect();
        assert_eq!(step14.len(), 1);
        assert_eq!(step14[0]["status"], want, "symbolic = {symbolic}");
    }
}

/// The closing of an order >= 3 is refused `OrderThreeTreeTermsOwed` by `tree_terms_reviewed`, which `step` calls
/// after the reading and the admissions (an `admission_only` step returns before it); orders 1 and 2 close. The
/// full order-3 reading through `step` needs real order-3 inputs.
#[test]
fn the_order_three_closing_is_refused_after_the_reading() {
    for l in [1, 2] {
        super::tree_terms_reviewed(l).unwrap_or_else(|e| panic!("order {l}: {e}"));
    }
    for l in [3, 4] {
        let e = super::tree_terms_reviewed(l).unwrap_err();
        assert_eq!(e.name(), "OrderThreeTreeTermsOwed", "{e}");
        assert!(e.detail().contains("the reading and the admissions passed, the closing is refused"), "{e}");
    }
}
