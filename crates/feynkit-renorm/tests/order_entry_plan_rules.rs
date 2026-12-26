//! What the entry of the order step refuses of a plan and of the records of a run.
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

mod o2_run;

use std::collections::{BTreeMap, BTreeSet};
use std::io::Read;

use feynkit_renorm::{
    empty_groups::RuleSet,
    group_graphs::Scheme,
    group_plan::vertex_cut::VertexCut,
    group_plan::plan3::{
        ClassRefusalRef, ClassStatus, PROOF_ROUTES_BEFORE_D0A, Plan3, Plan3Class, Plan3Header,
        PlanLeg, ProofContext, STATUS_RULE_BEFORE_D0A, empty_proof,
    },
    mu_ladder::order_l::{admit_multiplet_by_m1, settle_classes},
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
fn route_four_refuses_a_model_outside_its_domain() {
    let text = run_model();
    // both frozen models pass the eligibility check
    let ok = CycleRules::from_text(&text).unwrap();
    assert_eq!(ok.eligibility.as_ref().unwrap()["verdict"], "eligible");
    let mj = CycleRules::from_text(&gz("rigid_su2/model_order2_minimal.json.gz")).unwrap();
    assert!(mj.eligibility.is_ok(), "{:?}", mj.eligibility);
    // the counterexample: W says propagating false, its field kind (field) unchanged
    let mut doc: Value = serde_json::from_str(&text).unwrap();
    for p in doc["particles"].as_array_mut().unwrap() {
        if p["name"] == "W" {
            p["propagating"] = json!(false);
        }
    }
    let planted = CycleRules::from_text(&serde_json::to_string(&doc).unwrap()).unwrap();
    // the generator makes one graph of gh_W src_W on this model
    let e = search(&planted, &v(&["gh_W", "src_W"]), 1, 0).unwrap_err();
    assert!(
        e.starts_with("IneligibleModel") && e.contains("E2: particle W"),
        "{e}"
    );
    // a BRST source that says propagating: true is outside too
    let mut doc: Value = serde_json::from_str(&text).unwrap();
    for p in doc["particles"].as_array_mut().unwrap() {
        if p["name"] == "src_W" {
            p["propagating"] = json!(true);
        }
    }
    let e = CycleRules::from_text(&serde_json::to_string(&doc).unwrap())
        .unwrap()
        .eligibility
        .unwrap_err();
    assert!(e.contains("src_W"), "{e}");
    // arity guard
    let legs = vec!["B".to_owned(); 32];
    assert!(
        search(&ok, &legs, 1, 0)
            .unwrap_err()
            .starts_with("TooManyLegs")
    );
}

#[test]
fn the_records_must_be_bound_to_the_run() {
    // the binding is the bytes and their pin (`VerifiedBinding::admit`), then the records it names, each read at
    // <dir>/<id>/class_record.json and verified against the digest it states
    use feynkit_renorm::mu_ladder::binding::{BindingInput, VerifiedBinding};
    let r = o2_run::run("plan_rules");
    // no pin
    let e = VerifiedBinding::admit(&BindingInput { bytes: &r.binding, pin: "" }, 2).unwrap_err();
    assert!(e.starts_with("BindingNotPinned"), "{e}");
    // an outputs index binds order 1 only
    let i = o2_run::index_run("plan_rules");
    let b1 = o2_run::admit(&i.binding, 1).unwrap();
    assert_eq!(b1.read_records(&i.dir, None).unwrap(), i.records);
    let e = o2_run::admit(&i.binding, 2).unwrap_err();
    assert!(e.starts_with("OutputsIndexAtOrder"), "{e}");
    // a changed record (any byte) is not the index's
    std::fs::write(&i.records[0].0, i.records[0].1.replace("[]", "[ ]")).unwrap();
    let e = b1.read_records(&i.dir, None).unwrap_err();
    assert!(e.contains("RecordNotTheBindings") && e.contains("B_B"), "{e}");
    // nor the verdict's
    let b = o2_run::admit(&r.binding, 2).unwrap();
    assert_eq!(b.read_records(&r.dir, None).unwrap(), r.records);
    std::fs::write(&r.records[0].0, r.records[0].1.replace("[]", "[ ]")).unwrap();
    let e = b.read_records(&r.dir, None).unwrap_err();
    assert!(e.contains("RecordNotTheBindings") && e.contains("B_B"), "{e}");
}

#[test]
fn a_route_four_proof_under_a_header_older_than_the_route_is_refused() {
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
    let mut c = class(
        &["gh_W", "B", "src_W"],
        &["gh_W", "B", "src_W"],
        0,
        ClassStatus::ProvedEmpty,
    );
    c.graphs = Some(BTreeMap::from([(1usize, 0usize)]));
    c.proof = Some(empty_proof(&ctx, 1, VertexCut::Uncut, &c).unwrap());
    assert_eq!(c.proof.as_ref().unwrap()["route"], "one-loop-cycle");
    let plan = Plan3 {
        header: header(&scheme.model_sha256, 1),
        classes: vec![c],
    };
    let doc = plan.to_json();
    assert!(Plan3::read(&doc.to_string()).is_ok());
    let mut old = doc.clone();
    old["status_rule"] = json!(STATUS_RULE_BEFORE_D0A);
    old["proof_routes"] = json!(PROOF_ROUTES_BEFORE_D0A);
    let e = Plan3::read(&old.to_string()).unwrap_err().to_string();
    assert!(
        e.contains("one-loop-cycle") && e.contains("not admitted by the plan's routes"),
        "{e}"
    );
}

#[test]
fn step_b_of_the_model_admission_refuses_a_multiplet_model_with_one_coupling_doubled() {
    let port = Model::builtin("sm_one_family").unwrap();
    let run: Value = serde_json::from_str(&run_model()).unwrap();
    let mj: Value = serde_json::from_str(&gz("rigid_su2/model_order2_minimal.json.gz")).unwrap();
    let ok = admit_multiplet_by_m1(&port, &run, &mj).unwrap();
    assert_eq!(ok["failures"], 0);
    // the plant: one coupling of the rule S0_B_E_Ebar cloned with twice its expression
    let mut planted = run.clone();
    let rule = planted["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .position(|r| r["name"] == "S0_B_E_Ebar")
        .expect("the rule S0_B_E_Ebar");
    let name = planted["vertex_rules"][rule]["couplings"][0][0]
        .as_str()
        .unwrap()
        .to_owned();
    let mut clone = planted["couplings"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["name"] == name.as_str())
        .unwrap()
        .clone();
    let expr = clone["expression"].as_str().unwrap().to_owned();
    clone["name"] = json!(format!("{name}_planted"));
    clone["expression"] = json!(format!("2*({expr})"));
    planted["couplings"].as_array_mut().unwrap().push(clone);
    planted["vertex_rules"][rule]["couplings"][0][0] = json!(format!("{name}_planted"));
    let e = admit_multiplet_by_m1(&port, &planted, &mj).unwrap_err();
    assert!(
        e.starts_with("ForeignModel (B)") && e.contains("S0_B_E_Ebar"),
        "{e}"
    );
}
