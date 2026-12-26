//! The checker's flavour rules of loop order >= 1 (probes 2d and 2e):
//!
//! - a rule whose legs carry no slot (`B B`) may carry a CLOSED flavour trace
//!   (`y_u(sum(1),sum(2))*y_u_dag(sum(2),sum(1))`); everything else on such a rule keeps
//!   `rule_entry_without_slots`;
//! - a closed EMPTY generation delta (`delta[gen.Q](sum(n),sum(n))`, or a closed chain of generation deltas) in a
//!   row of loop order >= 1 is refused `closed_generation_delta` (`N_g` lives in the couplings).
//!
//! The model is the `N_g` model written by `writer::generations` from the one-family store (loop order 0); the
//! loop-order-1 rules added are the accepted one-family model's `DeltaS1_B_B` and `DeltaS1_G_G` (particles,
//! Lorentz structure `L41`, colour network), each with ONE planted change. Every refusal is asserted by name, and
//! with its check switched off the planted model passes (no other check refuses it first).

use std::io::Read;

use feynkit_renorm::{
    index_model::{
        RefusalKind as K, admit_for_run,
        validate::{Level, Switches, check_with},
    },
    spec::Model,
    store::{OrderStore, json::Json},
    writer::{generations, index_rules::layout_options},
};
use serde_json::{Value, json};

fn gz(name: &str) -> String {
    let raw = std::fs::read(
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/multiplet")
            .join(name),
    )
    .expect("fixture");
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice())
        .read_to_string(&mut text)
        .expect("gzip");
    text
}

fn val(doc: &Json) -> Value {
    serde_json::from_str(&doc.dumps(Some(1), false)).unwrap()
}

/// The `N_g` model at loop order 0, as `feynkit-multiplet-writer write --generations symbolic` writes it.
fn sm_ng() -> Value {
    let m = Model::builtin("sm_one_family").unwrap();
    let store = OrderStore::from_json(&m, &gz("sm_one_family_store_T2_verified.json.gz")).expect("the store");
    // The producers' fields the real path binds for the order-1 store with a symbolic N_g (prime offset
    // 0), declared as a binary's main declares them
    feynkit_renorm::certificate::set_producer_fields(&feynkit_renorm::certificate::engine_and_fit_window(0).unwrap());
    let w = generations::write(&m, &store, &layout_options(&m, "multiplet").unwrap(), Some(0))
        .expect("the N_g model");
    val(&w.document)
}

fn block_mut(doc: &mut Value) -> &mut Value {
    doc.pointer_mut("/extensions/hepkit_renorm/index_model").unwrap()
}

/// `doc` with the loop-order-1 two-point rule `name` on `particles` (Lorentz `L41` of the accepted one-family
/// model, an existing coupling of the document, loop order `loop_order`) and its rank-1 entry `network`.
fn with_rule(doc: &Value, name: &str, particles: [&str; 2], loop_order: i64, network: &str) -> Value {
    let mut d = doc.clone();
    if !d["lorentz_structures"]
        .as_array()
        .unwrap()
        .iter()
        .any(|l| l["name"] == "L41")
    {
        d["lorentz_structures"].as_array_mut().unwrap().push(json!({
            "name": "L41", "spins": [3, 3],
            "structure": "P(Bar(idx(1,1)),1)*P(Bar(idx(1,2)),1)+P(Bar(idx(1,1)),2)*P(Bar(idx(1,2)),2)"}));
    }
    let coupling = d["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["name"] == "S0_B_B_H_Hbar")
        .unwrap()["couplings"][0][0]
        .clone();
    d["vertex_rules"].as_array_mut().unwrap().push(json!({
        "name": name, "particles": particles, "color_structures": ["1"], "lorentz_structures": ["L41"],
        "couplings": [[coupling]], "loop_order": loop_order,
        "role": if loop_order == 0 { "tree" } else { "ct_finite" }, "grassmann_order": []}));
    block_mut(&mut d)["rules"][name] = json!({"rank": 1, "rows": [{"label": null, "network": network}]});
    d
}

const TRACE: &str = "y_u(sum(1),sum(2))*y_u_dag(sum(2),sum(1))";
const GLUON_COLOUR: &str = "TG(leg(1),sum(1),sum(2))*TG(leg(2),sum(2),sum(1))";

fn refused(doc: &Value) -> K {
    let r = admit_for_run(doc).expect_err("refused");
    println!("refused [{}] {}", r.name(), r.context);
    r.kind
}

fn passes_without(doc: &Value, family: &'static str) {
    let sw = Switches {
        off: [family].into_iter().collect(),
        ..Switches::default()
    };
    if let Err(r) = check_with(doc, Level::Run, &sw) {
        panic!("with {family} off, refused [{}] {}", r.name(), r.context);
    }
}

#[test]
fn a_closed_flavour_trace_on_a_slot_free_rule_is_admitted() {
    let base = sm_ng();
    admit_for_run(&base).expect("the N_g model");
    // probe 2e: DeltaS1_B_B carrying Tr(y_u y_u^dag)
    let m = with_rule(&base, "DeltaS1_B_B", ["B", "B"], 1, TRACE);
    admit_for_run(&m).expect("probe 2e: a closed flavour trace on B B");
    // a trace of weight four and two traces in one term are closed flavour networks as well
    let w4 = "y_u(sum(1),sum(2))*y_u_dag(sum(2),sum(3))*y_d(sum(3),sum(4))*y_d_dag(sum(4),sum(1))";
    admit_for_run(&with_rule(&base, "DeltaS1_B_B", ["B", "B"], 1, w4)).expect("a weight-4 trace");
    let two = format!("{TRACE}*y_e(sum(3),sum(4))*y_e_dag(sum(4),sum(3))");
    admit_for_run(&with_rule(&base, "DeltaS1_B_B", ["B", "B"], 1, &two)).expect("two traces");
    // the gluon two-point rule with its colour trace (control of probe 2d)
    admit_for_run(&with_rule(&base, "DeltaS1_G_G", ["G", "G"], 1, GLUON_COLOUR)).expect("DeltaS1_G_G");
}

#[test]
fn a_closed_generation_delta_at_loop_order_one_is_refused() {
    let base = sm_ng();
    // probe 2d: N_g as a closed generation delta on DeltaS1_G_G
    let net = format!("{GLUON_COLOUR}*delta[gen.Q](sum(3),sum(3))");
    let m = with_rule(&base, "DeltaS1_G_G", ["G", "G"], 1, &net);
    assert_eq!(refused(&m), K::ClosedGenerationDelta);
    passes_without(&m, "closed_generation_delta");
    // a closed chain of two generation deltas
    let chain = format!("{GLUON_COLOUR}*delta[gen.L](sum(3),sum(4))*delta[gen.L](sum(4),sum(3))");
    let m = with_rule(&base, "DeltaS1_G_G", ["G", "G"], 1, &chain);
    assert_eq!(refused(&m), K::ClosedGenerationDelta);
    passes_without(&m, "closed_generation_delta");
    // a closed trace times a closed generation delta on the slot-free rule
    let net = format!("{TRACE}*delta[gen.U](sum(3),sum(3))");
    let m = with_rule(&base, "DeltaS1_B_B", ["B", "B"], 1, &net);
    assert_eq!(refused(&m), K::ClosedGenerationDelta);
    passes_without(&m, "closed_generation_delta");
    // a closed generation delta alone on the slot-free rule at loop order 1: the specific name
    let m = with_rule(&base, "DeltaS1_B_B", ["B", "B"], 1, "delta[gen.Q](sum(1),sum(1))");
    assert_eq!(refused(&m), K::ClosedGenerationDelta);
}

#[test]
fn everything_else_on_a_slot_free_rule_keeps_rule_entry_without_slots() {
    let base = sm_ng();
    for (what, loop_order, net) in [
        ("a gauge delta loop", 1, "delta[G.A](sum(1),sum(1))"),
        ("a colour trace", 1, "TG(sum(3),sum(1),sum(2))*TG(sum(3),sum(2),sum(1))"),
        ("a flavour trace times a gauge loop", 1, "y_u(sum(1),sum(2))*y_u_dag(sum(2),sum(1))*delta[G.A](sum(3),sum(3))"),
        ("a closed generation delta alone at loop order 0", 0, "delta[gen.Q](sum(1),sum(1))"),
    ] {
        let m = with_rule(&base, "DeltaS1_B_B", ["B", "B"], loop_order, net);
        println!("{what}:");
        assert_eq!(refused(&m), K::RuleEntryWithoutSlots, "{what}");
    }
}
