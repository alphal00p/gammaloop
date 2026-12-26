//! The vertex cut of a plan `/3` (`feynkit_renorm::group_plan::vertex_cut`) through the generator, the plan's
//! readers and the plan writer: the cut's graphs are exactly the uncut run's graphs without a counterterm vertex, a
//! graph with one is refused by name whoever hands it over, and a header that says 0 over a graph list that says
//! otherwise is refused.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;
use std::process::Command;
use std::sync::Arc;

use feynkit_model::Model;
use feynkit_renorm::group_graphs::{
    Bookkeeping, GroupError, GroupGraph, GroupRequest, Legs, RuleInfo, Scheme, dot, for_each_graph, for_each_graph_cut,
};
use feynkit_renorm::group_plan::GroupCount;
use feynkit_renorm::group_plan::generator_dot::GENERATOR_FORM;
use feynkit_renorm::group_plan::plan3::{ClassStatus, Plan3, Plan3Class, Plan3Header, count_class};
use feynkit_renorm::group_plan::vertex_cut::{
    BREAKING_COUNT, COMPLEMENT_ALONE, COMPLEMENT_SELECTION, COMPLEMENT_STATUS_RULE, CUT_SELECTION, CUT_STATUS_RULE,
    MAX_VERTEX_LOOP_ORDER_FIELD, MIN_VERTEX_LOOP_ORDER_FIELD, NOT_ONE_GRAPH, UNKNOWN_VERTEX_CUT, VERTEX_ABOVE_CUT, VERTEX_CUT_ALONE, VERTEX_CUT_OVERLAP,
    VertexCut, whole_order_plan,
};
use feynkit_renorm::pre_use_route::{PIN_NOT_STATED, STATED_NOT_REQUIRED};
use serde_json::{Value, json};

#[path = "vertex_cut/empty.rs"]
mod empty;
#[path = "vertex_cut/form.rs"]
mod form;
#[path = "vertex_cut/sealed.rs"]
mod sealed;

const CUT: VertexCut = VertexCut::LoopOrderZero;
const PIN: &str = "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef";
const FIXTURE: &str = include_str!("../../feynkit-model/tests/fixtures/schema_v2_example.json");

/// FeynKit's schema-2 example (gluon, one quark, the ghost, two sources, the breaking vertex, a singular and a finite
/// one-loop counterterm) with the annotations the generator's entry reads; its breaking operator has the Standard
/// Model file's name.
fn model_text() -> String {
    let mut d: Value = serde_json::from_str(&FIXTURE.replace("Delta_1", "Delta1")).unwrap();
    for r in d["vertex_rules"].as_array_mut().unwrap() {
        if r.get("role").is_none_or(Value::is_null) {
            r["role"] = json!("tree");
        }
        if r.get("loop_order").is_none_or(Value::is_null) {
            r["loop_order"] = json!(0);
        }
    }
    d["extensions"]["hepkit_renorm"] = json!({
        "operators": {"S0": {}, "Delta1": {}, "dS1_GG": {}, "Q_L_G": {}},
        "reverse_map": {"particles": {
            "G": {"field": "G"}, "Q": {"field": "Q"}, "Q~": {"field": "Qbar"}, "ghG": {"field": "ghG"},
            "ghG~": {"field": "ghGbar"}, "rhoG": {"field": "rhoG"}, "RQ": {"field": "RQ"}, "RQ~": {"field": "RQbar"}
        }}
    });
    d.to_string()
}

fn load() -> (Scheme, Arc<Model>) {
    let text = model_text();
    let scheme = Scheme::from_text(&text).unwrap();
    let model = Model::from_json(&text).unwrap();
    scheme.check_model(&model).unwrap();
    (scheme, Arc::new(model))
}

fn graphs(cut: Option<VertexCut>, order: usize, fields: &[&str]) -> (Vec<GroupGraph>, BTreeMap<usize, usize>) {
    let (scheme, model) = load();
    let request = GroupRequest {
        order,
        legs: Legs::Fields(fields.iter().map(|f| (*f).to_owned()).collect()),
        empty_reason: None,
        one_particle_irreducible: true,
    };
    let mut out = Vec::new();
    let mut sink = |g: GroupGraph| {
        out.push(g);
        Ok(())
    };
    let group = match cut {
        None => for_each_graph(&model, &scheme, &request, &mut sink),
        Some(c) => for_each_graph_cut(&model, &scheme, &request, c, &mut sink),
    }
    .unwrap();
    (out, group.per_loops)
}

fn has_counterterm(scheme: &Scheme, g: &GroupGraph) -> bool {
    dot::parse(&g.dot)
        .unwrap()
        .nodes
        .iter()
        .filter_map(|(_, a)| a.get("interaction"))
        .any(|r| scheme.rules[r].loop_order > 0)
}

#[test]
fn the_cut_generates_exactly_the_graphs_without_a_counterterm_vertex() {
    let (scheme, _) = load();
    let mut with_counterterm = 0;
    for (fields, order) in [(vec!["Q", "Qbar"], 2), (vec!["Q", "Qbar"], 3), (vec!["ghG", "Q", "Qbar"], 2)] {
        let (all, _) = graphs(None, order, &fields);
        let (cut, per_loops) = graphs(Some(CUT), order, &fields);
        let kept = |g: &&GroupGraph| !has_counterterm(&scheme, g);
        let want: Vec<(&str, &str)> = all.iter().filter(kept).map(|g| (g.id.as_str(), g.dot.as_str())).collect();
        let have: Vec<(&str, &str)> = cut.iter().map(|g| (g.id.as_str(), g.dot.as_str())).collect();
        assert_eq!(have, want, "{fields:?} at order {order}: the same graphs, byte for byte");
        assert_eq!(per_loops, BTreeMap::from([(order, cut.len())]), "the other loop counts are absent, not zero");
        with_counterterm += all.len() - cut.len();
        // the complementary run: the other graphs, byte for byte
        let (rest, per_loops) = graphs(Some(VertexCut::Counterterms), order, &fields);
        let want: Vec<&str> = all.iter().filter(|g| has_counterterm(&scheme, g)).map(|g| g.dot.as_str()).collect();
        assert_eq!(rest.iter().map(|g| g.dot.as_str()).collect::<Vec<_>>(), want, "{fields:?} at order {order}");
        assert!(per_loops.keys().copied().eq(1..order), "{per_loops:?}");
        assert_eq!(cut.len() + rest.len(), all.len());
        // the uncut wrapper is the generator as before
        let (uncut, _) = graphs(Some(VertexCut::Uncut), order, &fields);
        assert_eq!(uncut.iter().map(|g| &g.dot).collect::<Vec<_>>(), all.iter().map(|g| &g.dot).collect::<Vec<_>>());
    }
    assert!(with_counterterm > 0, "the example must leave graphs out, else the test shows nothing");
}

#[test]
fn a_graph_with_a_counterterm_vertex_is_refused_by_name_from_its_text() {
    let (scheme, _) = load();
    let (all, _) = graphs(None, 2, &["Q", "Qbar"]);
    let (mut above, mut passed) = (0, 0);
    for g in &all {
        let r = CUT.check_dot(&g.id, &g.dot, &scheme, 2, 0);
        assert_eq!(VertexCut::Uncut.check_dot(&g.id, "not a graph", &scheme, 2, 0), Ok(()), "nothing is read without a cut");
        if has_counterterm(&scheme, g) {
            let e = r.unwrap_err();
            assert!(e.starts_with(VERTEX_ABOVE_CUT) && e.contains(&g.id) && e.contains("FCT1_GG"), "{e}");
            assert_eq!(VertexCut::Counterterms.check_dot(&g.id, &g.dot, &scheme, 2, 0), Ok(()));
            above += 1;
        } else {
            assert_eq!(r, Ok(()));
            let e = VertexCut::Counterterms.check_dot(&g.id, &g.dot, &scheme, 2, 0).unwrap_err();
            assert!(e.starts_with(VERTEX_CUT_OVERLAP) && e.contains(&g.id), "{e}");
            // the same graph in a run of the next order: its loops say that something is missing
            let e = CUT.check_dot(&g.id, &g.dot, &scheme, 3, 0).unwrap_err();
            assert!(e.starts_with(VERTEX_ABOVE_CUT) && e.contains("has 2 integration loops") && e.contains("at order 3"), "{e}");
            passed += 1;
        }
    }
    assert!(above > 0 && passed > 0, "{above} above, {passed} passed");
    // a rule the model does not have, and a text that is no graph, are refused too
    let g = &all[0];
    let rule = dot::parse(&g.dot).unwrap().nodes.iter().find_map(|(_, a)| a.get("interaction").cloned()).unwrap();
    let e = CUT.check_dot(&g.id, &g.dot.replace(&rule, "NO_SUCH_RULE"), &scheme, 2, 0).unwrap_err();
    assert!(e.contains("NO_SUCH_RULE"), "{e}");
    assert!(CUT.check_dot(&g.id, "", &scheme, 2, 0).is_err());
}

/// What no graph file of campaign B may hold, each made from a file of the generator by another rule at one vertex or
/// by another word of the model about the rule.
#[test]
fn a_file_with_a_vertex_that_is_never_inserted_or_with_other_breaking_vertices_is_refused() {
    let (scheme, _) = load();
    let first = |fields: &[&str]| graphs(Some(VertexCut::Counterterms), 2, fields).0.swap_remove(0);
    let (zero, one) = (first(&["Q", "Qbar"]), first(&["ghG", "Q", "Qbar"]));
    let check = |g: &GroupGraph, dot: &str, scheme: &Scheme, ghost| VertexCut::Counterterms.check_dot(&g.id, dot, scheme, 2, ghost);
    assert_eq!((check(&zero, &zero.dot, &scheme, 0), check(&one, &one.dot, &scheme, 1)), (Ok(()), Ok(())));
    let other = |g: &GroupGraph, from: &str, to: &str| {
        let at = |rule: &str| format!(" interaction=\"{rule}\"");
        assert!(g.dot.contains(&at(from)), "{from}");
        g.dot.replacen(&at(from), &at(to), 1)
    };
    let model = |rule: &str, change: &dyn Fn(&mut RuleInfo)| {
        let mut scheme = scheme.clone();
        change(scheme.rules.get_mut(rule).unwrap());
        scheme
    };
    const BREAKING: &str = "V_DELTA_GHG_QQ";
    let singular = other(&zero, "FCT1_GG", "CT1_GG");
    let refused = [
        ("a singular counterterm of one loop", check(&zero, &singular, &scheme, 0), VERTEX_ABOVE_CUT),
        ("and of two loops", check(&zero, &singular, &model("CT1_GG", &|r| r.loop_order = 2), 0), VERTEX_ABOVE_CUT),
        ("two breaking vertices", check(&one, &other(&one, "V_QQG", BREAKING), &scheme, 1), BREAKING_COUNT),
        ("none at ghost number one", check(&one, &other(&one, BREAKING, "V_QQG"), &scheme, 1), BREAKING_COUNT),
        ("one at ghost number zero", check(&zero, &other(&zero, "V_QQG", BREAKING), &scheme, 0), BREAKING_COUNT),
        ("bd of a counterterm", check(&one, &one.dot, &model(BREAKING, &|r| r.operator = "bd_DeltaS1".into()), 1), BREAKING_COUNT),
        ("marked A", check(&one, &one.dot, &model(BREAKING, &|r| r.bookkeeping = Bookkeeping::A), 1), VERTEX_ABOVE_CUT),
    ];
    for (what, r, name) in refused {
        let e = r.expect_err(what);
        assert!(e.starts_with(name), "{what}: {e}");
    }
}

/// A counterterm vertex without its rule would raise the counted loops by one, so that a two-loop graph with it looks
/// like a three-loop graph without: every node is a vertex with a rule or the end of an outer line.
#[test]
fn a_node_without_a_rule_is_refused() {
    let (scheme, _) = load();
    let (all, _) = graphs(None, 3, &["Q", "Qbar"]);
    let mut hidden = 0;
    for g in all.iter().filter(|g| has_counterterm(&scheme, g)) {
        let counterterms: Vec<String> = dot::parse(&g.dot)
            .unwrap()
            .nodes
            .iter()
            .filter_map(|(_, a)| a.get("interaction").filter(|r| scheme.rules[*r].loop_order > 0).cloned())
            .collect();
        let text = counterterms.iter().fold(g.dot.clone(), |t, r| t.replace(&format!(" interaction=\"{r}\","), ""));
        assert_ne!(text, g.dot);
        let e = CUT.check_dot(&g.id, &text, &scheme, 3, 0).unwrap_err();
        assert!(e.starts_with(GENERATOR_FORM) && e.contains(&g.id) && e.contains(", interaction="), "{e}");
        hidden += 1;
    }
    assert!(hidden > 0);
}

#[test]
fn a_cut_at_order_one_is_refused() {
    let (scheme, model) = load();
    let request = GroupRequest {
        order: 1,
        legs: Legs::Fields(vec!["Q".into(), "Qbar".into()]),
        empty_reason: None,
        one_particle_irreducible: true,
    };
    let e = for_each_graph_cut(&model, &scheme, &request, CUT, &mut |_| Ok(())).unwrap_err();
    assert!(matches!(&e, GroupError::VertexCut(t) if t.starts_with(UNKNOWN_VERTEX_CUT)), "{e}");
}

// ------------------------------------------------------------------------------------------ the plan

fn class(graphs: Option<BTreeMap<usize, usize>>) -> Plan3Class {
    let leg = |leg: u32, field: &str, particle: &str| feynkit_renorm::group_plan::plan3::PlanLeg {
        leg,
        field: field.into(),
        particle: particle.into(),
        antiparticle: false,
        slots: Vec::new(),
    };
    Plan3Class {
        id: "Q_Qbar".into(),
        class_fields: vec!["Q".into(), "Qbar".into()],
        ghost_number: 0,
        field_kinds: BTreeMap::from([("fermion".to_owned(), 2)]),
        stage: Some("1".into()),
        legs: vec![leg(1, "Q", "Q"), leg(2, "Qbar", "Q~")],
        graphs,
        basis: None,
        status: None,
        proof: None,
        refusal: None,
        before: None,
    }
}

fn plan(cut: VertexCut, order: usize, graphs: BTreeMap<usize, usize>) -> Plan3 {
    Plan3 {
        header: Plan3Header {
            generated_utc: "2026-12-22T00:00:00Z".into(),
            order,
            model_name: "m".into(),
            model_sha256: "m".into(),
            model_fingerprint: "fp".into(),
            index_model_sha256: "im".into(),
            port_model: "sm_ng".into(),
            tool_commit: "c".into(),
            tool_binary_sha256: "b".into(),
            max_graphs_per_chunk: 256,
            stages: json!(null),
            class_bases_sha256: None,
            stage_scope: Default::default(),
            model_admission_sha256: None,
            vertex_cut: cut,
        },
        classes: vec![class(Some(graphs))],
    }
}

#[test]
fn the_count_of_a_class_is_the_cuts() {
    let (scheme, model) = load();
    let count = |cut| match count_class(&model, &scheme, 2, &class(None), cut) {
        GroupCount::Counted { per_loops, .. } => per_loops,
        GroupCount::Error { message, .. } => panic!("{message}"),
    };
    let (all, cut) = (count(VertexCut::Uncut), count(CUT));
    assert_eq!(all.keys().copied().collect::<Vec<_>>(), [1, 2]);
    assert!(all[&1] > 0, "the one-loop graphs with the counterterm");
    assert_eq!(cut, BTreeMap::from([(2, all[&2])]));
}

#[test]
fn a_plan_with_a_cut_states_it_and_is_refused_where_a_complete_order_is_needed() {
    let whole = BTreeMap::from([(1, 4), (2, 5), (3, 600)]);
    let uncut = plan(VertexCut::Uncut, 3, whole.clone()).to_json();
    assert!(uncut.get(MAX_VERTEX_LOOP_ORDER_FIELD).is_none(), "a plan without a cut is written as before");
    assert_eq!(Plan3::read(&uncut.to_string()).unwrap(), Plan3::read_with_cut(&uncut.to_string()).unwrap());

    let p = plan(CUT, 3, BTreeMap::from([(3, 600)]));
    let doc = p.to_json();
    assert_eq!(doc[MAX_VERTEX_LOOP_ORDER_FIELD], json!(0));
    assert_eq!(doc["groups"][0]["graphs"], json!({"3": 600, "total": 600}));
    assert_eq!(doc["groups"][0]["chunks"], json!(3));
    assert_eq!(Plan3::read_with_cut(&doc.to_string()).unwrap(), p);
    let e = Plan3::read(&doc.to_string()).unwrap_err().0;
    assert!(e.starts_with(VERTEX_CUT_ALONE), "{e}");
    for bad in [json!(null), json!(1), json!("0"), json!(0.0), json!(true)] {
        let mut d = doc.clone();
        d[MAX_VERTEX_LOOP_ORDER_FIELD] = bad.clone();
        let e = Plan3::read_with_cut(&d.to_string()).unwrap_err().0;
        assert!(e.contains(UNKNOWN_VERTEX_CUT), "{bad}: {e}");
    }
    let mut d = doc;
    d["order"] = json!(1);
    assert!(Plan3::read_with_cut(&d.to_string()).unwrap_err().0.contains(UNKNOWN_VERTEX_CUT));
}

/// The document with the selection and the status rule of a plan with `cut`.
fn with_words_of(cut: VertexCut, mut doc: Value) -> Value {
    let of = plan(cut, 3, BTreeMap::new()).to_json();
    for k in ["selection", "status_rule"] {
        doc[k] = of[k].clone();
    }
    doc
}

#[test]
fn a_cut_plan_has_its_own_selection_and_status_rule() {
    let uncut = plan(VertexCut::Uncut, 3, BTreeMap::from([(1, 4), (2, 5), (3, 600)])).to_json();
    assert_eq!(uncut["selection"], feynkit_renorm::native_enumeration::SELECTION);
    assert_eq!(uncut["status_rule"], feynkit_renorm::group_plan::plan3::STATUS_RULE);
    let cut = plan(CUT, 3, BTreeMap::from([(3, 600)])).to_json();
    assert_eq!((&cut["selection"], &cut["status_rule"]), (&json!(CUT_SELECTION), &json!(CUT_STATUS_RULE)));
    let rest = plan(VertexCut::Counterterms, 3, BTreeMap::from([(1, 4), (2, 5)])).to_json();
    assert_eq!((&rest["selection"], &rest["status_rule"]), (&json!(COMPLEMENT_SELECTION), &json!(COMPLEMENT_STATUS_RULE)));
    // one text of the other kind of plan: refused, in both directions; the rule before route 4 is none of a cut plan
    let both = ["selection", "status_rule"].as_slice();
    for (doc, other, keys) in [(&uncut, &cut, both), (&cut, &uncut, both), (&rest, &uncut, both), (&rest, &cut, &both[..1])] {
        for k in keys.iter().copied() {
            let mut d = doc.clone();
            d[k] = other[k].clone();
            let e = Plan3::read_with_cut(&d.to_string()).unwrap_err().0;
            assert!(e.contains(k), "{k}: {e}");
        }
    }
    let mut old = cut.clone();
    old["status_rule"] = json!(feynkit_renorm::group_plan::plan3::STATUS_RULE_BEFORE_D0A);
    old["proof_routes"] = json!(feynkit_renorm::group_plan::plan3::PROOF_ROUTES_BEFORE_D0A);
    assert!(Plan3::read_with_cut(&old.to_string()).unwrap_err().0.contains("status_rule"));
    // a cut plan with a pre-use pin contradicts itself; the complementary plan uses counterterms and carries one
    let pinned = |mut d: Value| {
        d["model_admission_sha256"] = json!(PIN);
        Plan3::read_with_cut(&d.to_string())
    };
    assert!(pinned(cut).unwrap_err().0.contains(STATED_NOT_REQUIRED));
    assert_eq!(pinned(rest).unwrap().header.model_admission_sha256.as_deref(), Some(PIN));
}

/// The readers that take a plan's rows without the plan's own reader: the same cut plan the strict reader reads is
/// refused by name, the uncut one is read as before.
#[test]
fn a_raw_reader_of_a_whole_order_refuses_the_cut_by_name() {
    use feynkit_renorm::class_proofs::classes_of_multiplet_plan2;
    use feynkit_renorm::{direct_qual::graphs::plan_classes, native_enumeration::RunGenerator};
    let uncut = plan(VertexCut::Uncut, 3, BTreeMap::from([(1, 4), (2, 5), (3, 600)])).to_json();
    let cut = plan(CUT, 3, BTreeMap::from([(3, 600)])).to_json();
    assert!(Plan3::read_with_cut(&cut.to_string()).is_ok());
    let errors = |d: &Value| {
        let t = d.to_string();
        let raw = [whole_order_plan(&t, "the plan").err(), RunGenerator::from_plan(&t).err()];
        raw.into_iter().chain([plan_classes(&t, "--plan").err().map(|e| e.to_string())]).collect::<Vec<_>>()
    };
    assert_eq!(errors(&uncut), [None, None, None]);
    assert_eq!(whole_order_plan(&uncut.to_string(), "the plan").unwrap(), uncut);
    for e in errors(&cut) {
        assert!(e.as_ref().is_some_and(|e| e.contains(VERTEX_CUT_ALONE)), "{e:?}");
    }
    let mut bad = cut.clone();
    bad[MAX_VERTEX_LOOP_ORDER_FIELD] = json!(1);
    for e in errors(&bad) {
        assert!(e.as_ref().is_some_and(|e| e.contains(UNKNOWN_VERTEX_CUT)), "{e:?}");
    }

    // the commands of feynkit-mu-ladder that read the rows themselves
    let dir = std::env::temp_dir().join(format!("vertex_cut_raw_{}", std::process::id()));
    std::fs::create_dir_all(dir.join("classes")).unwrap();
    let at = |n: &str| dir.join(n).display().to_string();
    std::fs::write(at("cut.json"), cut.to_string()).unwrap();
    std::fs::write(at("model.json"), "{}").unwrap();
    std::fs::write(at("own.json"), model_text()).unwrap();
    let (model, classes, plan, out) = (at("model.json"), at("classes"), at("cut.json"), at("out.json"));
    // a cut plan /3 in the place of a plan /2, and of a component plan
    for args in [
        vec!["empty-proofs", "--model", &at("own.json"), "--port-model", "sm_one_family", "--plan", &plan, "--out", &out],
        vec!["class-list-equality", "--component-plan", &plan, "--component-model", &model, "--multiplet-plan2", &plan, "--out", &out],
    ] {
        let (code, e) = tool(&args);
        assert!(code == Some(2) && e.contains(VERTEX_CUT_ALONE), "{}: {e}", args[0]);
    }
    assert!(classes_of_multiplet_plan2(&cut).unwrap_err().starts_with(VERTEX_CUT_ALONE));
    assert!(classes_of_multiplet_plan2(&uncut).unwrap_err().contains("plan /2 is read"));
    for args in [
        vec!["cycle-route", "--model", &model, "--plan", &plan, "--out", &out],
        vec!["rung-g", "--model", &model, "--component-model", &model, "--pairing", &model, "--order", "3", "--dots", &classes,
             "--plan2", &plan, "--out", &out],
        vec!["key-census", "--port-model", "sm_one_family", "--model", &model, "--classes", &classes, "--plan", &plan, "--out", &out],
    ] {
        let o = Command::new(env!("CARGO_BIN_EXE_feynkit-mu-ladder")).args(&args).output().expect("the binary runs");
        let e = String::from_utf8_lossy(&o.stderr).into_owned();
        assert!(!o.status.success() && e.contains(VERTEX_CUT_ALONE), "{}: {e}", args[0]);
    }
    assert!(!Path::new(&out).exists());
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The complementary plan states its own key, counts the graphs of fewer loops, and is refused alone too.
#[test]
fn a_complementary_plan_states_it_and_is_refused_alone() {
    let p = plan(VertexCut::Counterterms, 3, BTreeMap::from([(1, 4), (2, 5)]));
    let doc = p.to_json();
    assert_eq!((&doc[MIN_VERTEX_LOOP_ORDER_FIELD], doc.get(MAX_VERTEX_LOOP_ORDER_FIELD)), (&json!(1), None));
    assert_eq!(doc["groups"][0]["graphs"], json!({"1": 4, "2": 5, "total": 9}));
    assert_eq!(Plan3::read_with_cut(&doc.to_string()).unwrap(), p);
    let e = Plan3::read(&doc.to_string()).unwrap_err().0;
    assert!(e.starts_with(COMPLEMENT_ALONE), "{e}");
    let mut d = doc.clone();
    d["groups"][0]["graphs"]["3"] = json!(600);
    let e = Plan3::read_with_cut(&d.to_string()).unwrap_err().0;
    assert!(e.contains(VERTEX_CUT_OVERLAP) && e.contains("Q_Qbar"), "{e}");
    let mut d = doc;
    d[MAX_VERTEX_LOOP_ORDER_FIELD] = json!(0);
    assert!(Plan3::read_with_cut(&d.to_string()).unwrap_err().0.contains(UNKNOWN_VERTEX_CUT));
}

#[test]
fn a_header_and_a_graph_list_that_disagree_are_refused() {
    // the header says 0, the class counts graphs of fewer loops: they carry a counterterm vertex
    let whole = BTreeMap::from([(1, 4), (2, 5), (3, 600)]);
    let mut d = with_words_of(CUT, plan(VertexCut::Uncut, 3, whole).to_json());
    d[MAX_VERTEX_LOOP_ORDER_FIELD] = json!(0);
    let e = Plan3::read_with_cut(&d.to_string()).unwrap_err().0;
    assert!(e.contains(VERTEX_ABOVE_CUT) && e.contains("Q_Qbar"), "{e}");
    // a zero count of them is no count of a cut plan either
    let mut d = plan(CUT, 3, BTreeMap::from([(3, 600)])).to_json();
    d["groups"][0]["graphs"]["2"] = json!(0);
    assert!(Plan3::read_with_cut(&d.to_string()).unwrap_err().0.contains(VERTEX_ABOVE_CUT));
    // the header does not say it, the class counts three loops only
    let mut d = with_words_of(VertexCut::Uncut, plan(CUT, 3, BTreeMap::from([(3, 600)])).to_json());
    d.as_object_mut().unwrap().remove(MAX_VERTEX_LOOP_ORDER_FIELD);
    for r in [Plan3::read(&d.to_string()), Plan3::read_with_cut(&d.to_string())] {
        let e = r.unwrap_err().0;
        assert!(e.contains("graphs.1"), "{e}");
    }
}

/// Under a cut the classes outside the run's stage scope may stay pending; without one the rule is as before, and a
/// pending class in the scope is never accepted.
#[test]
fn a_cut_plan_needs_the_classes_of_its_stage_scope_only() {
    use feynkit_renorm::group_plan::StageScope;
    let complete = |cut: VertexCut, scope: StageScope, stage: Option<&str>| {
        let mut p = plan(cut, 3, BTreeMap::new());
        p.header.stage_scope = scope;
        p.header.class_bases_sha256 = Some("cb".into());
        p.classes[0].graphs = None;
        p.classes[0].stage = stage.map(str::to_owned);
        let back = Plan3::read_with_cut(&p.to_json().to_string()).unwrap();
        assert_eq!(back.complete(), back.require_complete().is_ok());
        back.complete()
    };
    let s = StageScope::Stages12;
    assert!(complete(CUT, s, Some("5")) && complete(CUT, s, Some("4")));
    assert!(!complete(CUT, s, Some("1")) && !complete(CUT, s, Some("2c")) && !complete(CUT, s, None));
    assert!(!complete(CUT, StageScope::Full, Some("5")));
    assert!(!complete(VertexCut::Uncut, s, Some("5")), "without a cut every class needs its status, as before");
}

// ------------------------------------------------------------------------------------------ the plan writer

fn tool(args: &[&str]) -> (Option<i32>, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_feynkit-group-graphs")).args(args).output().expect("the binary runs");
    (o.status.code(), String::from_utf8_lossy(&o.stderr).into_owned())
}

/// The bytes of a run model that holds only a flavour group of symbolic dimension: enough for the pre-use decision,
/// refused by the model's reader right after it.
fn symbolic_model(dir: &Path) -> String {
    let block = json!({
        "format": feynkit_renorm::index_model::FORMAT, "conventions": {},
        "index_spaces": [
            {"name": "gen", "dim": "N_g", "dual": "genbar"}, {"name": "genbar", "dim": "N_g", "dual": "gen"},
        ],
        "groups": [{"name": "flavour", "kind": "flavour", "spaces": {"Q": "gen", "Qbar": "genbar"}}],
        "gradings": [], "tensors": [], "particles": {}, "rules": {},
    });
    let p = dir.join("run_model.json");
    std::fs::write(&p, json!({"extensions": {"hepkit_renorm": {"index_model": block}}}).to_string()).unwrap();
    p.display().to_string()
}

/// `generate` under a cut writes the files of the cut's graphs, and says in its list which cut it is (the graph files
/// of campaign B, from which its networks and class bases are made before there is a plan).
#[test]
fn the_generator_writes_the_graphs_of_one_half() {
    let dir = std::env::temp_dir().join(format!("vertex_cut_generate_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let model = dir.join("model.json").display().to_string();
    std::fs::write(&model, model_text()).unwrap();
    let written = |cut: &[&str]| {
        let out = dir.join(format!("out{}", cut.concat())).display().to_string();
        let (code, err) = tool(&[&["generate", "--model", &model, "--order", "2", "--fields", "Q Qbar", "--out", &out][..], cut].concat());
        assert_eq!(code, Some(0), "{err}");
        let names = std::fs::read_dir(&out).unwrap().map(|e| e.unwrap().file_name().into_string().unwrap());
        let files: BTreeSet<String> = names.filter_map(|n| n.strip_suffix(".dot").map(str::to_owned)).collect();
        let list: Value = serde_json::from_str(&std::fs::read_to_string(Path::new(&out).join("graphs.json")).unwrap()).unwrap();
        let ids: BTreeSet<String> = list["graphs"].as_array().unwrap().iter().map(|g| g["id"].as_str().unwrap().to_owned()).collect();
        assert_eq!(files, ids);
        (files, list)
    };
    let (all, list) = written(&[]);
    assert!(list.get(MIN_VERTEX_LOOP_ORDER_FIELD).is_none() && list.get(MAX_VERTEX_LOOP_ORDER_FIELD).is_none());
    let (with, list) = written(&["--min-vertex-loop-order", "1"]);
    assert_eq!((&list[MIN_VERTEX_LOOP_ORDER_FIELD], &list["selection"]), (&json!(1), &json!(COMPLEMENT_SELECTION)));
    let (without, list) = written(&["--max-vertex-loop-order", "0"]);
    assert_eq!((&list[MAX_VERTEX_LOOP_ORDER_FIELD], &list["selection"]), (&json!(0), &json!(CUT_SELECTION)));
    assert!(!with.is_empty() && !without.is_empty() && with.is_disjoint(&without));
    assert_eq!(with.union(&without).cloned().collect::<BTreeSet<_>>(), all);
    let both = ["generate", "--model", &model, "--order", "2", "--fields", "G G", "--out", "x", "--min-vertex-loop-order", "1", "--max-vertex-loop-order", "0"];
    let (code, err) = tool(&both);
    assert!(code == Some(2) && err.contains(UNKNOWN_VERTEX_CUT), "{err}");
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn the_plan_writer_needs_no_record_under_the_cut_and_takes_none() {
    let dir = std::env::temp_dir().join(format!("vertex_cut_writer_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let model = symbolic_model(&dir);
    let out = dir.join("plan.json").display().to_string();
    let run = |order: &str, extra: &[&str]| {
        let base = ["plan", "--model", &model, "--port-model", "sm_ng", "--order", order, "--out", &out];
        let (code, err) = tool(&[&base[..], extra].concat());
        assert_eq!(code, Some(2), "{err}");
        err
    };
    assert!(run("3", &[]).contains(PIN_NOT_STATED), "without the cut the record is needed as before");
    // past the pre-use decision, to the model's own reader (this file is no whole model)
    let names: BTreeSet<&str> = feynkit_renorm::pre_use_route::REFUSALS.into_iter().collect();
    let e = run("3", &["--max-vertex-loop-order", "0"]);
    assert!(!names.iter().any(|n| e.contains(n)) && e.contains("run_model.json"), "{e}");
    assert!(run("3", &["--max-vertex-loop-order", "0", "--model-admission-sha256", PIN]).contains(STATED_NOT_REQUIRED));
    for bad in ["1", "3"] {
        assert!(run("3", &["--max-vertex-loop-order", bad]).contains(UNKNOWN_VERTEX_CUT));
    }
    assert!(run("1", &["--max-vertex-loop-order", "0"]).contains(UNKNOWN_VERTEX_CUT));
    assert!(!Path::new(&out).exists(), "no plan written");
    std::fs::remove_dir_all(&dir).unwrap();
}
