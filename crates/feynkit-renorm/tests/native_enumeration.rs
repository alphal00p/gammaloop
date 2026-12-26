//! The port's completeness against the native generator
//! (`feynkit_renorm::native_enumeration`) and the proofs of empty groups
//! (`feynkit_renorm::empty_groups`).
//!
//! The tests run on FeynKit's schema-v2 example (gluon, one quark, the ghost, two
//! BRST sources, the breaking vertex, a singular and a finite counterterm) with
//! the `hepkit_renorm` annotations.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use feynkit_model::Model;
use feynkit_renorm::{
    empty_groups::{EmptyProof, RuleSet, prove_empty},
    group_graphs::Scheme,
    native_enumeration::{
        GeneratorIdentity, NativeContext, RecordFacts, RunGenerator, SELECTION,
        TupleOutcome, check_class_native, check_generator, computed_zero_classes, enumerate_tuple,
    },
};
use serde_json::{Value, json};

const FIXTURE: &str = include_str!("../../feynkit-model/tests/fixtures/schema_v2_example.json");

/// The fixture with roles, loop orders, the operators' bookkeeping and a reverse map.
fn model_text() -> String {
    let mut d: Value = serde_json::from_str(FIXTURE).unwrap();
    for r in d["vertex_rules"].as_array_mut().unwrap() {
        if r.get("role").is_none_or(Value::is_null) {
            r["role"] = json!("tree");
        }
        if r.get("loop_order").is_none_or(Value::is_null) {
            r["loop_order"] = json!(0);
        }
    }
    d["extensions"]["hepkit_renorm"] = json!({
        "operators": {"S0": {}, "Delta_1": {}, "dS1_GG": {}, "Q_L_G": {}},
        "reverse_map": {"particles": {
            "G": {"field": "G"}, "Q": {"field": "Q"}, "Q~": {"field": "Qbar"},
            "ghG": {"field": "ghG"}, "ghG~": {"field": "ghGbar"}, "rhoG": {"field": "rhoG"},
            "RQ": {"field": "RQ"}, "RQ~": {"field": "RQbar"}
        }}
    });
    serde_json::to_string(&d).unwrap()
}

fn v(s: &str) -> Vec<String> {
    s.split_whitespace().map(str::to_owned).collect()
}

fn run_of(scheme: &Scheme, commit: &str) -> RunGenerator {
    RunGenerator {
        format: "gamma5-twoloop-plan/1".into(),
        tool_commit: commit.into(),
        tool_binary_sha256: "test".into(),
        selection: SELECTION.into(),
        model_sha256: scheme.model_sha256.clone(),
        order: 2,
        plan_sha256: "test".into(),
    }
}

fn ctx(commit_ours: &str, commit_run: &str) -> NativeContext {
    let text = model_text();
    let scheme = Scheme::from_text(&text).unwrap();
    let run = run_of(&scheme, commit_run);
    NativeContext::new(
        &text,
        2,
        GeneratorIdentity::of_build(commit_ours),
        run,
        "sm_one_family",
    )
    .unwrap()
}

/// The records a run would hand in for a class: one per generated graph.
fn records_of(c: &NativeContext, class: &[String]) -> BTreeMap<String, RecordFacts> {
    let mut out = BTreeMap::new();
    for t in c.scheme.component_tuples(class).unwrap() {
        let e = enumerate_tuple(&c.model, &c.scheme, 2, class, &t, false).unwrap();
        for (id, g) in e.graphs {
            out.insert(
                id,
                RecordFacts {
                    class: class.to_vec(),
                    tuple: t.clone(),
                    loops: g.loops as u32,
                    dot_sha256: g.dot_sha256,
                    relabelled: None,
                    content: None,
                },
            );
        }
    }
    out
}

#[test]
fn the_two_proof_routes_and_their_controls_on_the_fixture() {
    let text = model_text();
    let scheme = Scheme::from_text(&text).unwrap();
    let rules = RuleSet::from_text(&text).unwrap();
    // (Q, Q): quark number, a U(1) every rule conserves and the tuple does not
    let p = prove_empty(
        &rules,
        &scheme,
        2,
        0,
        &v("Q Q"),
        &v("Q Q"),
        Err("no premise in this test"),
    )
    .unwrap();
    match &p {
        EmptyProof::Charge {
            modulus,
            charges,
            tuple_charge,
            ..
        } => {
            assert_eq!(*modulus, 0, "{p:?}");
            assert_eq!(tuple_charge.abs(), 2 * charges["Q"].abs(), "{p:?}");
        }
        other => panic!("{other:?}"),
    }
    // (rhoG, ghG): the source rhoG has one rule of two legs: no loop vertex
    let p = prove_empty(
        &rules,
        &scheme,
        2,
        0,
        &v("rhoG ghG"),
        &v("rhoG ghG"),
        Err("no premise in this test"),
    )
    .unwrap();
    assert_eq!(p.route(), "no-loop-vertex", "{p:?}");
    // controls: groups WITH graphs are never proven empty
    let model = Arc::new(Model::from_json(&text).unwrap());
    for (class, tuple, g) in [
        ("G G", "G G", 0),
        ("RQbar ghG Q", "RQ~ ghG Q", 0),
        ("ghG Qbar Q", "ghG Q~ Q", 1),
    ] {
        let e = enumerate_tuple(&model, &scheme, 2, &v(class), &v(tuple), false).unwrap();
        assert!(!e.graphs.is_empty(), "{class}: the control needs graphs");
        assert!(
            prove_empty(
                &rules,
                &scheme,
                2,
                g,
                &v(class),
                &v(tuple),
                Err("no premise in this test")
            )
            .is_err(),
            "{class}: a false proof"
        );
    }
    // asked at the wrong ghost number, the tuple's ghost number is the charge that forbids it
    let p = prove_empty(
        &rules,
        &scheme,
        2,
        0,
        &v("ghG Qbar Q"),
        &v("ghG Q~ Q"),
        Err("no premise in this test"),
    )
    .unwrap();
    assert_eq!(p.route(), "charge", "{p:?}");
}

/// The classes without records are those of the whole order's plan; a plan with a vertex cut is refused by name.
#[test]
fn the_computed_zeros_are_not_read_from_a_cut_plan() {
    use feynkit_renorm::group_plan::vertex_cut::{VERTEX_CUT_ALONE, VertexCut};
    let port = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    let of = |plan: &Value| computed_zero_classes(&ctx("a", "a"), &port, &plan.to_string(), &BTreeSet::new());
    let mut plan = json!({"groups": []});
    assert_eq!(of(&plan), Ok((Vec::new(), Vec::new())));
    for cut in [VertexCut::LoopOrderZero, VertexCut::Counterterms] {
        let mut p = plan.clone();
        cut.stamp(&mut p);
        assert!(of(&p).unwrap_err().starts_with(cut.alone()), "{cut:?}");
    }
    VertexCut::LoopOrderZero.stamp(&mut plan);
    assert!(of(&plan).unwrap_err().starts_with(VERTEX_CUT_ALONE));
}

#[test]
fn the_generator_identity_is_compared_before_any_set() {
    let text = model_text();
    let scheme = Scheme::from_text(&text).unwrap();
    let ours = GeneratorIdentity::of_build("abc");
    let run = run_of(&scheme, "abc");
    assert!(check_generator(&ours, &run, &scheme.model_sha256, 2).unwrap());
    let other = run_of(&scheme, "def");
    assert!(!check_generator(&ours, &other, &scheme.model_sha256, 2).unwrap());
    let mut sel = run.clone();
    sel.selection = "another selection".into();
    let e = check_generator(&ours, &sel, &scheme.model_sha256, 2).unwrap_err();
    assert!(
        e.contains("the generator of this build is not the run's"),
        "{e}"
    );
    let e = check_generator(&ours, &run, "0000", 2).unwrap_err();
    assert!(e.contains("made with the model"), "{e}");
    let e = check_generator(&ours, &run, &scheme.model_sha256, 3).unwrap_err();
    assert!(e.contains("of order 2"), "{e}");
}

#[test]
fn a_class_is_complete_against_the_native_graphs_and_every_control_is_refused_by_name() {
    let c = ctx("abc", "abc");
    let gg = v("G G");
    let recs = records_of(&c, &gg);
    assert!(recs.len() > 2);
    let ok = check_class_native(&c, &gg, &recs).unwrap();
    assert_eq!(ok.records, recs.len());
    assert_eq!(ok.graphs, recs.len());
    assert!(matches!(
        ok.tuples.as_slice(),
        [TupleOutcome::Computed { .. }]
    ));
    // a dropped record
    let first = recs.keys().next().unwrap().clone();
    let mut drop = recs.clone();
    drop.remove(&first);
    let e = check_class_native(&c, &gg, &drop).unwrap_err();
    assert!(
        e.contains(&format!("graph {first}")) && e.contains("has no record"),
        "{e}"
    );
    // an extra record (no graph of the generator)
    let mut extra = recs.clone();
    let mut f = recs[&first].clone();
    f.dot_sha256 = "00".into();
    extra.insert("G_G-0000000000000000".into(), f.clone());
    let e = check_class_native(&c, &gg, &extra).unwrap_err();
    assert!(
        e.contains("record G_G-0000000000000000: not a graph the native generator makes"),
        "{e}"
    );
    // a record whose DOT is not its graph
    let mut wrong = recs.clone();
    wrong.get_mut(&first).unwrap().dot_sha256 = "11".into();
    let e = check_class_native(&c, &gg, &wrong).unwrap_err();
    assert!(
        e.contains(&format!(
            "record {first}: its DOT is not the generated graph's"
        )),
        "{e}"
    );
    // a record of another class
    let mut other = recs.clone();
    let mut g = recs[&first].clone();
    g.class = v("Q Qbar");
    other.insert("Q_Qbar-0000000000000001".into(), g);
    let e = check_class_native(&c, &gg, &other).unwrap_err();
    assert!(
        e.contains("record Q_Qbar-0000000000000001: of the class Q Qbar"),
        "{e}"
    );
    // another generator commit: the same ids pass (the test of identical ids), a difference is ONE refusal
    let c2 = ctx("abc", "def");
    let same = check_class_native(&c2, &gg, &recs).unwrap();
    assert!(
        same.generator_note
            .contains("the id sets of this class are equal")
    );
    let e = check_class_native(&c2, &gg, &drop).unwrap_err();
    assert!(
        e.contains("the generator of this build (commit abc) is not the run's (commit def)")
            && !e.contains("has no record"),
        "{e}"
    );
}

#[test]
fn an_empty_class_needs_its_proof_and_takes_no_record() {
    let c = ctx("abc", "abc");
    let qq = v("Q Q");
    let r = check_class_native(&c, &qq, &BTreeMap::new()).unwrap();
    assert!(r.is_empty_class());
    assert!(matches!(
        &r.tuples[0],
        TupleOutcome::ProvenEmpty {
            proof: EmptyProof::Charge { .. },
            ..
        }
    ));
    // a record on an empty tuple is foreign
    let mut recs = BTreeMap::new();
    recs.insert(
        "Q_Q-0000000000000002".to_owned(),
        RecordFacts {
            class: qq.clone(),
            tuple: qq.clone(),
            loops: 1,
            dot_sha256: "00".into(),
            relabelled: None,
            content: None,
        },
    );
    let e = check_class_native(&c, &qq, &recs).unwrap_err();
    assert!(
        e.contains("the generator makes no graph") && e.contains("Q_Q-0000000000000002"),
        "{e}"
    );
}

// ------------------------------------------------------------------------------------- real data

