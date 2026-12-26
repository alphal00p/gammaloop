//! `m13_ng` BEFORE LAUNCH (`m13_ng::pre_launch`) runs THE stages of the admission (`run_stages`, the same code as
//! `m13_ng::admit`) on the run model's bytes against the composition store's bytes, with no binding, as a `PreLaunch`
//! (never an `Admission`). Before the stages, the composition must be the DIRECT composition of the consuming order:
//! its provenance states the direct composer and the order `c`, the direct writer's maximum is `c - 1`, its target is
//! at least `c`, and its highest VERTEX entry is of loop order `c - 1`.
//!
//! On the `DeltaS1 B Q Qbar [y_d y_d^dag]` fixture of `ng_propgate_admit.rs` (an `sm_ng` run model written from a store
//! of target 2, whose composition holds loop orders 0 and 1). The SHARED-STAGES case: the TAGGED composition the
//! admission composes (`tagged_store`), given the provenance header of a direct composition of order 2 (the two keys
//! `pre_launch` reads of `direct_closing::compose`'s provenance), agrees with the admission on the same model and store
//! (operators, group counts, the values' digest, the statement). It is a test of the shared stages, NOT the bound final
//! check: the consuming step's own bound M13-ng against its own composition is unchanged and stays mandatory. The
//! refusals: no provenance or another producer (not direct); a provenance order, a consuming order or a target of
//! another order; a non-vertex entry of a higher loop order (it supplies no order); a text that is not a store; a run
//! model with a written rule deleted (refused by the same name as the admission refuses it); a composition that names a
//! lower-order solution this program did not compute. The record's assembly and check are `model_admission`'s unit tests.

mod m13ng_support;
mod ng_fits_support;

use feynkit_renorm::{
    m13_ng::{
        INPUT, LOWER_SOLUTION_KEYS, LOWER_SOLUTION_UNREADABLE, PRE_LAUNCH_CHECK, PRE_LAUNCH_KEYS, PRE_LAUNCH_NOT_DIRECT,
        PRE_LAUNCH_ORDER, admission_statement, direct_composition_producer, port_model, pre_launch, tagged_store,
    },
    spec::Model,
    store::{OrderStore, Role, StoreEntry},
};
use m13ng_support::*;
use serde_json::{Value, json};

/// The order consuming the fixture's composition (its target).
const CONSUMING: u32 = 2;

/// The `DeltaS1 B Q Qbar` fixture `[y_d y_d^dag]` (`ng_propgate_admit.rs`'s).
fn fixture() -> Fixture {
    let ng = ng_fits_support::sm_ng(1);
    let b = basis(&ng, 0, &["Qbar", "Q", "B"]);
    let e = b
        .elements
        .iter()
        .find(|e| e.flavour.as_ref().is_some_and(|x| x.to_string() == "[y_d y_d^dag]_(0,0)"))
        .expect("the element");
    let f = piece(&ng, &b, &e.name.clone(), 0);
    let mut store = OrderStore::for_model(&ng, 2).unwrap();
    store
        .add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), f)], "P4 pre-launch: B Q Qbar [y_d y_d^dag]").unwrap())
        .unwrap();
    write(Model::builtin("sm_one_family").unwrap(), ng, store)
}

/// The port model, the lower store, and the TAGGED composition the admission composes (`tagged_store` of the lower
/// store), not yet written.
fn tagged(fx: &Fixture) -> (Model, OrderStore, OrderStore) {
    let lower_text = fx.lower_text();
    let spec = port_model(&lower_text).expect("the port model");
    let lower = OrderStore::from_json(&spec, &lower_text).expect("the lower store");
    let store = tagged_store(&spec, &lower).expect("the tagged store");
    (spec, lower, store)
}

/// The provenance header of a direct composition of order `order`: the keys `pre_launch` reads of
/// `direct_closing::compose`'s provenance (its producer and its order); the other keys are the composer's.
fn direct(order: u32) -> Value {
    json!({"producer": direct_composition_producer(), "order": order})
}

/// A composition's BYTES, as a file would hold them, with the provenance `provenance` stated (`None`: none stated).
fn text_of(mut store: OrderStore, provenance: Option<Value>) -> String {
    if let Some(p) = provenance {
        store.set_provenance(p);
    }
    store.to_native_json().expect("the composition's text")
}

/// The port model and the composition's BYTES of the shared-stages case: the tagged composition with the provenance
/// header of a direct composition of the consuming order.
fn composition(fx: &Fixture) -> (Model, String) {
    let (spec, _, store) = tagged(fx);
    (spec, text_of(store, Some(direct(CONSUMING))))
}

#[test]
fn pre_launch_runs_the_admissions_stages_unbound() {
    let fx = fixture();
    let (spec, comp) = composition(&fx);
    let text = fx.text();
    let p = pre_launch(&spec, &text, &comp, CONSUMING).unwrap_or_else(|e| panic!("{}: {}", e.name, e.detail));
    let a = fx.m13(&text).unwrap_or_else(|e| panic!("{}: {}", e.name, e.detail));
    println!(
        "PRE-LAUNCH OUTCOME sm_ng: PASSED operators {:?} groups {} digest {}; admission digest {}",
        p.operators(),
        p.values().groups,
        p.values().digest,
        a.values().digest
    );
    // the result binds the bytes it read: the run model, the composition, the port model and the consuming order;
    // the composition's direct provenance and the direct writer's maximum on it
    assert_eq!(p.model_sha256(), a.model_sha256());
    assert_eq!(p.composition_sha256(), feynkit_renorm::group_graphs::sha256_hex(comp.as_bytes()));
    assert_eq!(p.port_model(), spec.name());
    assert_eq!(p.consuming_order(), CONSUMING);
    assert_eq!(p.provenance_producer(), direct_composition_producer());
    assert_eq!(p.writer_max_loop_order(), CONSUMING - 1);
    // the same stages as the admission, on the same model and store: the same findings (the provenance header is no
    // input of the stages)
    assert_eq!(p.operators(), a.operators());
    assert_eq!((p.expected_groups(), p.written_groups()), (a.expected_groups(), a.written_groups()));
    assert_eq!((p.values().groups, p.values().digest.as_str()), (a.values().groups, a.values().digest.as_str()));
    assert_eq!(p.values().digest.len(), 64);
    assert!(p.propagator_gate().is_none(), "the gate is not run on an N_g model file");
    assert_eq!(p.statement(), admission_statement().as_slice());
    // the report the pre-use record carries: every key, unbound
    let r = p.report();
    let mut keys: Vec<&str> = r.as_object().expect("an object").keys().map(String::as_str).collect();
    keys.sort_unstable();
    let mut want = PRE_LAUNCH_KEYS.to_vec();
    want.sort_unstable();
    assert_eq!(keys, want);
    assert_eq!(r["check"], PRE_LAUNCH_CHECK);
    assert_eq!(r["bound"], Value::Bool(false));
    assert_eq!(r["consuming_order"], Value::from(CONSUMING));
    assert_eq!(
        r["composition_provenance"],
        json!({"producer": direct_composition_producer(), "order": CONSUMING, "writer_max_loop_order": CONSUMING - 1})
    );
    assert_eq!(r["values"]["digest"], a.values().digest.as_str());
}

/// Only the DIRECT composition is read before launch.
#[test]
fn pre_launch_refuses_a_composition_that_is_not_direct() {
    let fx = fixture();
    let text = fx.text();
    for (what, provenance) in [
        ("no provenance (the tagged composition as composed)", None),
        ("another producer", Some(json!({"producer": "mu_ladder::order_l", "order": CONSUMING}))),
        ("the bare composer's name", Some(json!({"producer": "direct_closing", "order": CONSUMING}))),
        ("no producer", Some(json!({"order": CONSUMING}))),
    ] {
        let (spec, _, store) = tagged(&fx);
        let e = pre_launch(&spec, &text, &text_of(store, provenance), CONSUMING).expect_err("not direct");
        println!("PRE-LAUNCH OUTCOME {what}: REFUSED {}: {}", e.name, e.detail);
        assert_eq!(e.name, PRE_LAUNCH_NOT_DIRECT, "{what}: {}", e.detail);
    }
}

#[test]
fn pre_launch_refuses_a_composition_of_another_order_or_not_a_store() {
    let fx = fixture();
    let (spec, comp) = composition(&fx);
    let text = fx.text();
    // the direct composition of order 2 (target 2, vertex entries up to loop order 1) is consumed by order 2 only
    for consuming in [0, 1, CONSUMING + 1] {
        let e = pre_launch(&spec, &text, &comp, consuming).expect_err("another order");
        println!("PRE-LAUNCH OUTCOME consuming {consuming}: REFUSED {}: {}", e.name, e.detail);
        assert_eq!(e.name, PRE_LAUNCH_ORDER, "consuming {consuming}: {}", e.detail);
    }
    // the same store stating another order (the writer's maximum and the target then disagree), or none
    for provenance in [direct(CONSUMING + 1), direct(1), json!({"producer": direct_composition_producer()})] {
        let (spec, _, store) = tagged(&fx);
        let e = pre_launch(&spec, &text, &text_of(store, Some(provenance.clone())), CONSUMING).expect_err("another order");
        assert_eq!(e.name, PRE_LAUNCH_ORDER, "{provenance}: {}", e.detail);
    }
    let e = pre_launch(&spec, &text, "not a store", CONSUMING).expect_err("not a store");
    assert_eq!(e.name, INPUT, "{}", e.detail);
}

/// An irrelevant non-vertex entry cannot supply an order. A store of target 3 holding the lower store's entries
/// (vertex entries up to loop order 1) and an AUXILIARY entry of loop order 2 (never a vertex, never written):
/// consumed by order 3 it is refused whatever order its provenance states (stated 2: not the consuming order; stated
/// 3: the writer's maximum 2 and the target agree, but the highest vertex entry is of loop order 1).
#[test]
fn a_non_vertex_entry_supplies_no_order() {
    let fx = fixture();
    let text = fx.text();
    let (spec, lower, _) = tagged(&fx);
    let with_aux = || {
        let mut s = OrderStore::for_model(&spec, 3).expect("a store of target 3");
        for e in lower.entries() {
            s.add(e.clone()).expect("a lower entry");
        }
        let mut aux = lower.entry("DeltaS1").expect("the lower store's DeltaS1").clone();
        aux.name = "Xaux2".to_owned();
        aux.loop_order = 2;
        aux.description = "planted: an auxiliary entry of loop order 2 (refused by the check)".to_owned();
        aux.vertex = false;
        s.add(aux).expect("the auxiliary entry");
        assert_eq!(s.entries().iter().map(|e| e.loop_order).max(), Some(2), "the highest entry is the auxiliary one");
        s
    };
    for stated in [2, 3] {
        let e = pre_launch(&spec, &text, &text_of(with_aux(), Some(direct(stated))), 3).expect_err("no order 3");
        println!("PRE-LAUNCH OUTCOME auxiliary loop order 2, provenance order {stated}, consuming 3: REFUSED {}: {}", e.name, e.detail);
        assert_eq!(e.name, PRE_LAUNCH_ORDER, "provenance order {stated}: {}", e.detail);
    }
}

#[test]
fn pre_launch_refuses_a_run_model_as_the_admission_does() {
    let fx = fixture();
    let (spec, comp) = composition(&fx);
    let mut doc = fx.doc.clone();
    delete_rule(&mut doc, fx.rules.first().expect("a written rule"));
    let text = serde_json::to_string_pretty(&doc).unwrap();
    let a = fx.m13(&text).expect_err("the admission refuses the run model");
    let p = pre_launch(&spec, &text, &comp, CONSUMING).expect_err("the pre-launch stages refuse it");
    println!("PRE-LAUNCH OUTCOME rule {} deleted: REFUSED {}: {}", fx.rules[0], p.name, p.detail);
    assert_eq!(p.name, a.name, "pre-launch: {}; admission: {}", p.detail, a.detail);
}

/// A composition that names a lower-order solution this program did not compute is refused as not direct, with a plain
/// sentence, before the order checks.
#[test]
fn pre_launch_refuses_a_composition_that_names_another_lower_order_solution() {
    let fx = fixture();
    let text = fx.text();
    for key in LOWER_SOLUTION_KEYS {
        let mut provenance = direct(CONSUMING);
        provenance[key] = Value::from("elsewhere");
        let (spec, _, store) = tagged(&fx);
        let e = pre_launch(&spec, &text, &text_of(store, Some(provenance)), CONSUMING).expect_err("refused");
        println!("PRE-LAUNCH OUTCOME the key {key}: REFUSED {}: {}", e.name, e.detail);
        assert_eq!(e.name, PRE_LAUNCH_NOT_DIRECT, "{key}: {}", e.detail);
        assert!(e.detail.contains(LOWER_SOLUTION_UNREADABLE), "{key}: {}", e.detail);
    }
}
