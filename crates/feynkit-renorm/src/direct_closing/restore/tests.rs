//! Steps 11 to 13 on chiral QED at order 1, target 2 (the closing fixture of `close::tests`, `X_1 = X = -c b(Q_k)`):
//! the solve (unique, strict, the rule text exactly `rule_text(1)`) with its two obligations formed before the call
//! and left without a record (their emitter is owed; no test double records them), the residual decided per class, the
//! order's entries with check 8b, the source `a1` through `eps^1` with its projection on `T_full^(1)[0]`, its slot
//! erasures, N1 as read back and its explicit `eps` terms; the release refuses `UnaccountedDecision` at each of step
//! 11's two obligations, by name (the positive release is owed with the emitter). Plants: each refusal of steps 11 to
//! 13 by name.

use std::collections::BTreeMap;

use serde_json::json;
use super::{own_entries, residual, solve, source};
use crate::certificate::{self, RefusalName};
use crate::direct::ExternalSpace;
use crate::direct_closing::close::tests::{Case, ctx_of, direct, hold, neg, sum, unit};
use crate::direct_closing::close::{RestoringInput, fits, readouts, restoring_input_from, tree_side};
use crate::direct_closing::decide::{Decider, test_double};
use crate::direct_closing::{DirectClosingError, gate, restoring_name, rule_text, singular_name, source_name};
use crate::functional::LocalFunctional;
use crate::matching::OrderContext;
use crate::orders::FitOptions;
use crate::store::{Normalisation, OrderStore};

/// The closing fixture through step 10 (the certified prune; the tree side's prunes in a fixture decider's list):
/// `deltaS^(1)` per pole order and `X_1`.
fn closed(case: &Case, ctx: &OrderContext) -> (BTreeMap<u32, LocalFunctional>, RestoringInput) {
    let m = &case.model;
    let (f, x, tm1, t0) = case.pieces();
    let d = case.data(vec![((0, 1), sum(&[&f, &neg(m, &tm1)])), ((0, 0), sum(&[&x, &neg(m, &t0)]))], vec![]);
    let fitted = fits(ctx, &d, ExternalSpace::DDimensional, &FitOptions::default()).expect("step 6");
    let ro = readouts(ctx, &fitted, direct()).expect("step 7");
    let lower = OrderStore::new(m.name(), 1).unwrap();
    let mut dec = Decider::new(m, "direct_closing/step/test");
    let tree = tree_side(ctx, &mut dec, &lower, &ro.singular, None, 0, "the test's tree side").expect("step 8");
    let input = restoring_input_from(ctx, &ro.c1, &tree).expect("step 9");
    (ro.singular, input)
}

/// Under option A and option C the module closes the
/// fixture with `deltaS^(1) = -F` and the SAME `DeltaS^(1)` as the tagged step on the tagged form of the same
/// functionals (`c1[1, 1]` in place of `c1[0, 0]`: `X_1 = X` either way); the tagged synthetic door
/// (`order_l::solve_order`) refuses the direct data, `DirectRecordsInTaggedStep`.
#[test]
fn the_module_closes_order_one_like_the_tagged_step_for_a_and_c() {
    let _d = test_double::guard();
    use crate::direct::{DirectCertificate, DataForm, DirectOptionLabel};
    use crate::direct_closing::close::tests::equal_value;
    use crate::orders::{ClassSelection, KeyData};
    let case = Case::new();
    let m = &case.model;
    let (_lock, _scope) = hold();
    let ctx = ctx_of(m, 1);
    let (f, x, tm1, t0) = case.pieces();
    let pole = sum(&[&f, &neg(m, &tm1)]);
    let loop_part = sum(&[&x, &neg(m, &t0)]);
    let all = ClassSelection::Enumeration;
    let lower = OrderStore::new(m.name(), 1).unwrap();
    let keys = BTreeMap::from([((0, 1), pole.clone()), ((1, 1), loop_part.clone())]);
    let tagged = KeyData::new(1, keys, BTreeMap::new(), false, BTreeMap::new()).unwrap();
    let t = crate::mu_ladder::order_l::solve_order(&ctx, &tagged, [&all, &all], &lower, 1).expect("the tagged step");
    assert!(!t.restoring.functional.is_zero());
    for option in [DirectOptionLabel::A, DirectOptionLabel::C] {
        let form = DataForm::Direct { option, constant: DirectCertificate::Complete, space: Some(ExternalSpace::DDimensional) };
        let keys = BTreeMap::from([((0, 1), pole.clone()), ((0, 0), loop_part.clone())]);
        let d = KeyData::new_stamped(1, keys, BTreeMap::new(), false, BTreeMap::new(), form).unwrap();
        let fitted = fits(&ctx, &d, ExternalSpace::DDimensional, &FitOptions::default()).expect("step 6");
        let ro = readouts(&ctx, &fitted, form).expect("step 7");
        assert!(equal_value(m, &ro.singular[&1], &neg(m, &f)), "{option:?}: deltaS^(1) = -F");
        let mut dec = Decider::new(m, "direct_closing/step/test");
        let tree = tree_side(&ctx, &mut dec, &lower, &ro.singular, None, 0, "the test's tree side").expect("step 8");
        let input = restoring_input_from(&ctx, &ro.c1, &tree).expect("step 9");
        let (_, solved) = solve(&ctx, &mut dec, &input);
        let solved = solved.unwrap_or_else(|e| panic!("{option:?}: step 11: {e}"));
        assert!(equal_value(m, &solved.functional, &t.restoring.functional), "{option:?}: DeltaS^(1) equals the tagged step's");
        let e = crate::mu_ladder::order_l::solve_order(&ctx, &d, [&all, &all], &lower, 1).err().expect("refused");
        assert!(e.starts_with("DirectRecordsInTaggedStep: order_l::solve_order"), "{option:?}: {e}");
    }
}

/// A stage either decided (an obligation) or counted structurally empty: never silently absent.
fn accounted(dec: &Decider<'_>, stage: &str) -> bool {
    dec.ledger.obligations().iter().any(|o| o.stage == stage) || dec.ledger.report()["empty_operands_by_stage"][stage].as_u64().unwrap_or(0) > 0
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

/// Steps 11 to 13 close the fixture: one solve, unique and strict, the rule text exactly; `b DeltaS^(1) + X_1 = 0`;
/// `deltaS1`, `DeltaS1` (strict, the rule) with check 8b; `a1` through `eps^1` with every decision of step 13; the
/// gate calls refuse `UnaccountedDecision` at each of step 11's two obligations, by name (option (b): their emitter
/// is owed, and the positive release with it), and with both set aside release every other decision.
#[test]
fn steps_11_to_13_close_the_fixture_and_the_release_refuses_both_step_11_obligations() {
    let _d = test_double::guard();
    let case = Case::new();
    let m = &case.model;
    let (_lock, _scope) = hold();
    let ctx = ctx_of(m, 1);
    let (singular, input) = closed(&case, &ctx);
    let mut dec = Decider::new(m, "direct_closing/step/test");
    // step 11: the solve's outcome matched by variant; its two obligations formed before the call
    let (record, solved) = solve(&ctx, &mut dec, &input);
    let solved = solved.unwrap_or_else(|e| panic!("step 11: {e}"));
    assert_eq!(record["outcome"], "exists", "{record}");
    assert_eq!(record["unique"], true, "{record}");
    assert_eq!(solved.rule, rule_text(1));
    assert!(!solved.functional.is_zero());
    let solve_ids: Vec<_> = dec.ledger.obligations().iter().map(|o| (o.boundary, o.stage.clone())).collect();
    assert_eq!(
        solve_ids,
        vec![
            (certificate::Boundary::StrictNormalisation, "restoring_solve".to_owned()),
            (certificate::Boundary::OrderCheck, "restoring_verification".to_owned()),
        ],
        "one solve: exactly its two obligations, each once"
    );
    assert!(dec.ledger.obligations().iter().all(|o| dec.ledger.operand(o) == Some(&input.digest)), "the operand is X_1");
    // step 12
    let r = residual(&ctx, &mut dec, &solved.functional, &input).expect("step 12");
    assert_eq!(r["check"], "residual");
    // the order's entries and check 8b
    let mut store = OrderStore::new(m.name(), 2).unwrap();
    let e = own_entries(&ctx, &mut dec, &mut store, &singular, &solved.functional).expect("the order's entries");
    assert_eq!(e["entries"], json!([singular_name(1), restoring_name(1)]));
    assert_eq!(store.restoring_normalisation(&restoring_name(1)), Some(&Normalisation::Strict));
    assert_eq!(store.restoring_rule(&restoring_name(1)), Some(rule_text(1).as_str()));
    // step 13
    let src = source(&ctx, &mut dec, &store, &input.calx).unwrap_or_else(|e| panic!("step 13: {e}"));
    assert_eq!(src.entry.name, source_name(1));
    assert_eq!(src.report["slots"], 2, "{}", src.report);
    assert_eq!(src.report["explicit_eps_terms"].as_array().map(Vec::len), Some(1), "{}", src.report);
    // Step 13's tree side T_full^(1) reached Brst::bd_image inside the collector; its certified prunes are in
    // the step's ONE list, bound "fields" to the declared producers
    assert!(!dec.prunes.entries().is_empty(), "step 13's certified prunes, by value");
    assert!(dec.prunes.evidence().iter().all(|e| e.invocation.producer_fields == [998_244_353, 1_000_000_007]));
    for stage in ["residual", "deltaS_four_dim", "source_projection", "n1", "eps_terms"] {
        assert!(accounted(&dec, stage), "{stage}: {}", dec.ledger.report());
    }
    // step 15's gate on these decisions: no Prune record in the sink (the prunes came by value); no record for step
    // 11's two obligations (their emitter is owed; `X_1` is non-zero, so the gate admits no exact or modular record
    // for it as formed): the release refuses `UnaccountedDecision` at the first, then, with the first set aside, at
    // the second
    let rest = gate::drain().expect("drained");
    let solve_stages = ["restoring_solve", "restoring_verification"];
    assert!(!rest.iter().any(|c| solve_stages.contains(&c.identity.stage.as_str())), "no record for step 11's obligations");
    let replay = |c: &certificate::Certificate| dec.ledger.operand(&c.identity).cloned();
    let producers = [998_244_353, 1_000_000_007];
    let e = gate::release(dec.ledger.obligations(), dec.ledger.kept(), &rest, &producers, &replay).err().expect("refused");
    unaccounted_at(&e, "restoring_solve");
    let others: Vec<_> = dec.ledger.obligations().iter().filter(|o| o.stage != "restoring_solve").cloned().collect();
    let e = gate::release(&others, dec.ledger.kept(), &rest, &producers, &replay).err().expect("refused");
    unaccounted_at(&e, "restoring_verification");
    // with both set aside, the release on every other decision of steps 12 and 13 and their kept candidates: released,
    // each obligation in exactly one of the two calls
    let decided: Vec<_> = others.iter().filter(|o| o.stage != "restoring_verification").cloned().collect();
    let released = gate::release(&decided, dec.ledger.kept(), &rest, &producers, &replay).expect("released");
    assert!(released.invariants.obligations >= 1, "{released:?}");
    assert_eq!(released.invariants.obligations + released.classifications.obligations, decided.len(), "{released:?}");
    certificate::take();
}

/// The production state while the emitter is owed: the solve passes, its two obligations have no record, and the gate
/// refuses `UnaccountedDecision`.
#[test]
fn the_solve_without_its_emitters_records_is_refused_by_the_gate() {
    let _d = test_double::guard();
    let case = Case::new();
    let m = &case.model;
    let (_lock, _scope) = hold();
    let ctx = ctx_of(m, 1);
    let (_, input) = closed(&case, &ctx);
    let mut dec = Decider::new(m, "direct_closing/step/test");
    let (_, solved) = solve(&ctx, &mut dec, &input);
    solved.unwrap_or_else(|e| panic!("step 11: {e}"));
    let rest = gate::drain().expect("drained");
    let replay = |c: &certificate::Certificate| dec.ledger.operand(&c.identity).cloned();
    match gate::release(dec.ledger.obligations(), dec.ledger.kept(), &rest, &[998_244_353, 1_000_000_007], &replay) {
        Err(DirectClosingError::Gate(g)) => assert_eq!(g.name, RefusalName::UnaccountedDecision, "{g}"),
        other => panic!("not refused UnaccountedDecision: {other:?}"),
    }
    certificate::take();
}

/// The refusals of steps 11 to 13 by name.
#[test]
fn steps_11_to_13_refuse_by_name() {
    let _d = test_double::guard();
    let case = Case::new();
    let m = &case.model;
    let (_lock, _scope) = hold();
    let ctx = ctx_of(m, 1);
    let (singular, input) = closed(&case, &ctx);
    let mut dec = Decider::new(m, "direct_closing/step/test");
    // step 11: X plus the one-leg breaking operator (b-closed, not b-exact): an anomaly, matched by variant
    let fp = crate::fingerprint::Fingerprinter::new(m, crate::exact::PrimeField::standard(), 4).unwrap();
    let n = crate::matching::Basis::from_operator_basis(&crate::bases::breaking_basis(m, &fp, 1).unwrap());
    let one_leg = n
        .elements
        .iter()
        .find(|e| e.classes.len() == 1 && e.classes[0].len() == 1)
        .expect("a one-leg breaking operator")
        .functional
        .clone();
    let planted = RestoringInput { x: sum(&[&input.x, &one_leg]), ..input.clone() };
    let (record, e) = solve(&ctx, &mut dec, &planted);
    let e = e.err().expect("refused");
    assert_eq!(e.name(), "Anomaly", "{e}");
    assert_eq!(record["outcome"], "anomaly", "{record}");
    // step 12: twice the solution leaves b DeltaS on the classes
    let (_, solved) = solve(&ctx, &mut dec, &input);
    let delta = solved.expect("step 11").functional;
    let twice = sum(&[&delta, &delta]);
    let e = residual(&ctx, &mut dec, &twice, &input).unwrap_err();
    assert_eq!(e.name(), "ResidualFails", "{e}");
    // check 8b: a DeltaS^(1) with a hatted (evanescent) ghost-zero element added
    let hat = crate::orders::elements(&crate::orders::all_order(&ctx, 0).unwrap())
        .into_iter()
        .find(|e| e.evanescent && !ctx.support(&e.functional).unwrap().is_empty())
        .expect("an evanescent ghost-zero element");
    let hatted = sum(&[&delta, &unit(&ctx, &hat.functional, 1)]);
    let mut store = OrderStore::new(m.name(), 2).unwrap();
    let e = own_entries(&ctx, &mut dec, &mut store, &singular, &hatted).unwrap_err();
    assert_eq!(e.name(), "DeltaSNotFourDimensional", "{e}");
    // step 13: l = T writes no source
    let mut at_target = OrderStore::new(m.name(), 1).unwrap();
    own_entries(&ctx, &mut dec, &mut at_target, &singular, &delta).expect("the order's entries");
    assert_eq!(source(&ctx, &mut dec, &at_target, &input.calx).err().expect("refused").name(), "Layer");
    let mut store = OrderStore::new(m.name(), 2).unwrap();
    own_entries(&ctx, &mut dec, &mut store, &singular, &delta).expect("the order's entries");
    // step 13: calX_1 shifted by X_1 (four-dimensional, ghost one): P[T_full^(1)]_0 + calX_1 = X_1 != 0
    let shifted = sum(&[&input.calx, &input.x]);
    let e = source(&ctx, &mut dec, &store, &shifted).err().expect("refused");
    assert_eq!(e.name(), "SourceProjectionFails", "{e}");
    certificate::take();
}
