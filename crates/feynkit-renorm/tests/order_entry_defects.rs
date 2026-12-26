//! Defective inputs, on the functions (`settle_classes`, `Plan3::verify_proofs`, `one_loop_route::search`). The tests
//! of the functions beside them are in `order_entry_plan_rules.rs`.
//!
//! - the plan decides: a class the plan refuses is refused although its record is given; a record of a class the plan
//!   proves empty is refused.
//! - a proof of vanishing is bound to its class: a plan that puts the tuple of the empty `gh_W B src_W` under the name
//!   of the generated `W gh_W src_W` (with a proof re-made for it) is refused (`ClassIdentity`).
//! - route 4 refuses a model outside its domain: the run's model with `W` saying `propagating: false` (its field kind
//!   unchanged: FeynKit still runs it on internal lines) is `IneligibleModel`, never a zero.
//! - no binding of the records, or an outputs index at order 2, or a record its index does not cover: refused.
//! - A route-4 proof under a header older than the route is refused by the reader; step (B)
//!   of the model admission (rung M1) refuses a multiplet model with one coupling doubled.

use std::collections::{BTreeMap, BTreeSet};
use std::io::Read;

use feynkit_renorm::{
    empty_groups::RuleSet,
    group_graphs::Scheme,
    group_plan::vertex_cut::VertexCut,
    group_plan::plan3::{
        ClassRefusalRef, ClassStatus, Plan3, Plan3Class, Plan3Header, PlanLeg, ProofContext,
        empty_proof,
    },
    mu_ladder::order_l::settle_classes,
    networks::formats::SlotInfo,
    one_loop_route::{CycleRules, search},
    spec::Model,
};
use serde_json::{Value, json};

fn gz(rel: &str) -> String {
    let p = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures")
        .join(rel);
    let mut s = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(p).unwrap())
        .read_to_string(&mut s)
        .unwrap();
    s
}

/// The run's multiplet model.
fn run_model() -> String {
    gz("multiplet/sm1f_multiplet_exact_rank.json.gz")
}

fn v(x: &[&str]) -> Vec<String> {
    x.iter().map(|s| (*s).to_owned()).collect()
}

fn header(model_sha256: &str, order: usize) -> Plan3Header {
    Plan3Header {
        generated_utc: "2026-12-06T00:00:00Z".into(),
        order,
        model_name: "sm1f_multiplet_exact_rank".into(),
        model_sha256: model_sha256.into(),
        model_fingerprint: "fp".into(),
        index_model_sha256: "im".into(),
        port_model: "sm_one_family".into(),
        tool_commit: "c".into(),
        tool_binary_sha256: "b".into(),
        max_graphs_per_chunk: 5000,
        stages: json!(null),
        class_bases_sha256: Some("cb".into()),
        stage_scope: Default::default(),
        model_admission_sha256: None,
        vertex_cut: Default::default(),
    }
}

/// A class with legs `fields` written by `particles` (slots not read by these tests).
fn class(fields: &[&str], particles: &[&str], ghost: i32, status: ClassStatus) -> Plan3Class {
    Plan3Class {
        id: fields.join("_"),
        class_fields: v(fields),
        ghost_number: ghost,
        field_kinds: BTreeMap::new(),
        stage: None,
        legs: fields
            .iter()
            .zip(particles)
            .enumerate()
            .map(|(k, (f, p))| PlanLeg {
                leg: k as u32 + 1,
                field: (*f).to_owned(),
                particle: (*p).to_owned(),
                antiparticle: false,
                slots: vec![SlotInfo {
                    space: "s".into(),
                    group: None,
                    rep: None,
                }],
            })
            .collect(),
        graphs: Some(BTreeMap::from([(
            1usize,
            usize::from(status == ClassStatus::Generated),
        )])),
        basis: None,
        status: Some(status),
        proof: None,
        refusal: (status == ClassStatus::Refused).then(|| ClassRefusalRef {
            name: "undecided_empty".into(),
            detail: "planted".into(),
        }),
        before: None,
    }
}

#[test]
fn the_plan_decides_whatever_records_exist() {
    let plan = Plan3 {
        header: header("m", 2),
        classes: vec![
            class(&["G", "G"], &["G", "G"], 0, ClassStatus::Generated),
            class(&["B", "B"], &["B", "B"], 0, ClassStatus::Refused),
            class(
                &["gh_B", "src_B"],
                &["gh_B", "src_B"],
                0,
                ClassStatus::ProvedEmpty,
            ),
        ],
    };
    let every0 = vec![v(&["G", "G"]), v(&["B", "B"]), v(&["gh_B", "src_B"])];
    let every = [every0.as_slice(), &[][..]];
    // A record of B B is given although the plan refuses B B
    let have: BTreeSet<Vec<String>> = [v(&["G", "G"]), v(&["B", "B"])].into_iter().collect();
    let e = settle_classes(every, &have, &plan).unwrap_err();
    assert!(e.contains("RefusedClass") && e.contains("B B"), "{e}");
    // a record of a class the plan proves empty
    let mut ok_plan = plan.clone();
    ok_plan.classes[1].status = Some(ClassStatus::Generated);
    ok_plan.classes[1].refusal = None;
    let have: BTreeSet<Vec<String>> = [v(&["G", "G"]), v(&["B", "B"]), v(&["gh_B", "src_B"])]
        .into_iter()
        .collect();
    let e = settle_classes(every, &have, &ok_plan).unwrap_err();
    assert!(
        e.contains("RecordForEmptyClass") && e.contains("gh_B src_B"),
        "{e}"
    );
    // the plan's own reading passes
    let have: BTreeSet<Vec<String>> = [v(&["G", "G"]), v(&["B", "B"])].into_iter().collect();
    let s = settle_classes(every, &have, &ok_plan).unwrap();
    assert_eq!(s.kept[0].len(), 2);
    assert_eq!(s.proved_empty.len(), 1);
}

#[test]
fn a_proof_is_bound_to_its_class() {
    let text = run_model();
    let scheme = Scheme::from_text(&text).unwrap();
    let rules = RuleSet::from_text(&text).unwrap();
    let cycle = CycleRules::from_text(&text).unwrap();
    let port = Model::builtin("sm_one_family").unwrap();
    let ctx = ProofContext {
        port: &port,
        scheme: &scheme,
        rules: &rules,
        cycle: Some(&cycle),
    };
    // the genuine empty class gh_W B src_W, its proof made by the plan's own function
    let mut genuine = class(
        &["gh_W", "B", "src_W"],
        &["gh_W", "B", "src_W"],
        0,
        ClassStatus::ProvedEmpty,
    );
    genuine.graphs = Some(BTreeMap::from([(1usize, 0usize)]));
    genuine.proof = Some(empty_proof(&ctx, 1, VertexCut::Uncut, &genuine).unwrap());
    let good = Plan3 {
        header: header(&scheme.model_sha256, 1),
        classes: vec![genuine.clone()],
    };
    assert_eq!(good.verify_proofs(&ctx).unwrap(), 1);
    // the relabelling: the empty tuple put under the name of the generated W gh_W src_W (two graphs), the leg
    // field labels and the proof re-made for the relabelled document
    let mut fake = class(
        &["W", "gh_W", "src_W"],
        &["gh_W", "B", "src_W"],
        0,
        ClassStatus::ProvedEmpty,
    );
    fake.graphs = Some(BTreeMap::from([(1usize, 0usize)]));
    fake.proof = Some(empty_proof(&ctx, 1, VertexCut::Uncut, &fake).unwrap());
    let bad = Plan3 {
        header: header(&scheme.model_sha256, 1),
        classes: vec![fake],
    };
    let e = bad.verify_proofs(&ctx).unwrap_err();
    assert!(
        e.contains("ClassIdentity") && e.contains("W_gh_W_src_W"),
        "{e}"
    );
    // and the genuine class W gh_W src_W has graphs: route 4 never proves it empty
    let s = search(&cycle, &v(&["W", "gh_W", "src_W"]), 1, 0).unwrap();
    assert_eq!(s.graphs.len(), 2, "{:?}", s.graphs);
}

#[test]
fn route_four_gives_no_zero_on_a_model_outside_its_domain() {
    let text = run_model();
    // the counterexample: W says propagating false, its field kind (field) unchanged; FeynKit's generator makes
    // one graph of gh_W src_W on this model.
    let mut doc: Value = serde_json::from_str(&text).unwrap();
    for p in doc["particles"].as_array_mut().unwrap() {
        if p["name"] == "W" {
            p["propagating"] = json!(false);
        }
    }
    let planted = CycleRules::from_text(&serde_json::to_string(&doc).unwrap()).unwrap();
    let r = search(&planted, &v(&["gh_W", "src_W"]), 1, 0);
    assert!(
        r.is_err(),
        "the route certified a zero on a model outside its domain: {:?}",
        r.map(|s| s.graphs)
    );
}
