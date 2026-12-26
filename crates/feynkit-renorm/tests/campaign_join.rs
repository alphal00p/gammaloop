//! The join of two campaigns (`feynkit_renorm::campaign_join`): each check on equal inputs, and with one planted
//! difference per kind, which must be refused by name (or, in an object no graph uses, only named).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use feynkit_model::Model;
use feynkit_renorm::campaign_join::assemble::{
    Accepted, CampaignA, Contents, FrozenClass, JOIN_CLASS_VERDICT_OTHER, JOIN_CLASSES_DIFFER, RecordsOf, Statements, assemble, classes_of_a, match_classes,
};
use feynkit_renorm::campaign_join::bind::{Bound, Files, JOIN_INPUT_NOT_BOUND, bind};
use feynkit_renorm::campaign_join::class_bases::{JOIN_CLASS_BASIS_DIFFERS, compare_class_basis};
use feynkit_renorm::campaign_join::computation::{self, Computation, EarlierCall, GraphFile, JOIN_SAMPLE_NOT_COMPUTED, Pair, graph_files, pairs_text, read_pairs};
use feynkit_renorm::campaign_join::graphs::{JOIN_GRAPH_LIST_NOT_AS, JOIN_GRAPHS_DIFFER, compare_graphs};
use feynkit_renorm::campaign_join::rules::{JOIN_RULE_DIFFERS, RulesEqual, compare_used_rules};
use feynkit_renorm::campaign_join::sample::{
    ComparedPair, HARMLESS, JOIN_SAMPLE_DIFFERS, JOIN_SAMPLE_EVIDENCE, JOIN_SAMPLE_NOT_DRAWN, JOIN_SAMPLE_OTHER_COUNTS,
    JOIN_SAMPLE_UNDECIDED, OtherCount, PairOutcome, SAMPLE_COMPARISON_FORMAT, SAMPLE_MODULUS, SampleComparison, check_sample, draw, draw_number,
    other_counts_sha256,
};
use feynkit_renorm::campaign_join::{
    ClassCount, Engine, EngineDecision, INPUTS, JOIN_ENGINE_DIFFERS, JOIN_FORMAT, JOIN_MALFORMED, JOIN_SETTINGS_DIFFER, Join,
    NOT_AN_INPUT, Run, SETTINGS, SampleCount, compare_runs,
};
use feynkit_renorm::direct_completion::journal_path;
use feynkit_renorm::direct_verdict::{C12_CHECK, DIRECT_LIMITS, DIRECT_VERDICT_FORMAT};
use feynkit_renorm::group_graphs::{GroupRequest, Legs, Scheme, dot, for_each_graph_cut, sha256_hex};
use feynkit_renorm::group_plan::StageScope;
use feynkit_renorm::group_plan::plan3::{ClassStatus, Plan3, Plan3Class, Plan3Header, PlanLeg, ProofContext, count_class, decide};
use feynkit_renorm::group_plan::vertex_cut::VertexCut;
use feynkit_renorm::index_model::qi::Qi;
use feynkit_renorm::networks::formats::{
    Basis, BasisElement, BasisFactor, BasisGroup, BasisTerm, ClassBasisLine, ClassCounts, ClassLeg, HEADS_TEXT, LabelRef,
    SlotInfo,
};
use feynkit_renorm::class_verdict::FileRef;
use feynkit_renorm::run_class_verdict::{CHECKS, Class, ClassSum, Document, RUN_CLASS_VERDICT_MALFORMED, RunId, VERDICT_SCHEMA};
use serde_json::{Value, json};

mod index_model_support;
use index_model_support::trivial_block;

fn refused<T: std::fmt::Debug>(r: Result<T, String>, name: &str, about: &[&str]) {
    let e = r.expect_err("must be refused");
    assert!(e.starts_with(name), "{e}");
    for a in about {
        assert!(e.contains(a), "{a:?} is not named in: {e}");
    }
}

// ------------------------------------------------------------------------------------------------ (a) the rules

/// A model with a used rule `S0_G_Q_Q~` and an unused one-loop rule `dS1_G_G`, and its rank table. Every object of the
/// used rule is its own, so that a plant reaches exactly one of the two.
fn model() -> (Value, Value) {
    let particle = |n: &str, anti: &str| json!({"name": n, "antiname": anti, "mass": "MQ", "width": "ZERO"});
    let m = json!({
        "vertex_rules": [
            {"name": "S0_G_Q_Q~", "operator": "S0", "loop_order": 0, "particles": ["G", "Q", "Q~"],
             "lorentz_structures": ["L1"], "color_structures": ["1"], "couplings": [["GC_1", null]]},
            {"name": "dS1_G_G", "operator": "dS1", "loop_order": 1, "particles": ["G", "G"],
             "lorentz_structures": ["L2"], "color_structures": ["1"], "couplings": [["GC_2"]]},
        ],
        "couplings": [{"name": "GC_1", "expression": "(1)*g_s"}, {"name": "GC_2", "expression": "(3)*xi"}],
        "lorentz_structures": [{"name": "L1", "structure": "Gamma(1,2,3)"}, {"name": "L2", "structure": "Metric(1,2)"}],
        "particles": [particle("G", "G"), particle("Q", "Q~"), particle("Q~", "Q"), particle("H", "H")],
        "propagators": [
            {"name": "G_prop", "particle": "G", "numerator": "1", "denominator": "(P(1))^2"},
            {"name": "Q_prop", "particle": "Q", "numerator": "P(1)", "denominator": "(P(1))^2"},
            {"name": "H_prop", "particle": "H", "numerator": "1", "denominator": "(P(1))^2"},
        ],
        "parameters": [
            {"name": "ZERO", "expression": null}, {"name": "g_s", "expression": "2*root"}, {"name": "root", "expression": null},
            {"name": "MQ", "expression": null}, {"name": "xi", "expression": null},
        ],
        "operators": [{"name": "S0", "loop_order": 0, "role": "tree", "vertex_rules": ["S0_G_Q_Q~"]},
                      {"name": "dS1", "loop_order": 1, "role": "ct_singular", "vertex_rules": ["dS1_G_G"]}],
        "name": "m", "orders": [{"name": "GG", "hierarchy": 1}], "regularization": {"scheme": "bmhv"}, "gauge_groups": [],
        "extensions": {"hepkit_renorm": {
            "conventions": "c", "header": {"target": 2}, "operators": {"S0": {"laurent_powers": [0]}, "dS1": {}},
            "index_model": {
            "format": "f", "conventions": {"eps": "1"}, "groups": [], "index_spaces": [], "tensors": [], "gradings": [],
            "particles": {"G": {"slots": ["A"]}, "Q": {"slots": ["F"]}, "H": {"slots": []}},
            "rules": {"S0_G_Q_Q~": {"rank": 1}, "dS1_G_G": {"rank": 1}},
        }}},
    });
    let ranks = json!({"layouts": {"multiplet": {"rules": [{"rule": "S0_G_Q_Q~", "rank": 1}, {"rule": "dS1_G_G", "rank": 1}]}}});
    (m, ranks)
}

fn used() -> BTreeSet<String> {
    BTreeSet::from(["S0_G_Q_Q~".to_owned()])
}

#[test]
fn the_used_rules_are_compared_with_everything_they_are_made_of() {
    let (m, r) = model();
    // the final model: more rules, more operators' rules, another order of the tables
    let (mut f, rf) = model();
    let mut extra = f["vertex_rules"][1].clone();
    extra["name"] = json!("dS2_G_G");
    f["vertex_rules"].as_array_mut().unwrap().insert(0, extra);
    f["operators"][0]["vertex_rules"] = json!(["S0_G_Q_Q~", "S0_new"]);
    f["couplings"].as_array_mut().unwrap().reverse();
    // what names the file or numbers its lists
    (f["name"], f["orders"][0]["hierarchy"]) = (json!("final"), json!(7));
    f["extensions"]["hepkit_renorm"]["header"]["target"] = json!(3);
    f["extensions"]["hepkit_renorm"]["operators"]["dS2"] = json!({"laurent_powers": [0]});
    let ok = compare_used_rules((&m, Some(&r)), (&f, &rf), &used()).unwrap();
    assert_eq!(ok.couplings, BTreeSet::from(["GC_1".to_owned()]));
    assert_eq!(ok.structures, BTreeSet::from(["L1".to_owned()]));
    assert_eq!(ok.particles.len(), 3);
    assert_eq!(ok.propagators.len(), 2);
    // g_s through the coupling, root through g_s, MQ and ZERO through the particles; xi belongs to the unused rule
    assert_eq!(ok.parameters.iter().map(String::as_str).collect::<Vec<_>>(), ["MQ", "ZERO", "g_s", "root"]);
    assert!(ok.unused_differing.is_empty() && ok.without_index_rule.is_empty() && ok.without_rank_row == Some(BTreeSet::new()));
    // what is not compared is said: the three keys changed above, and the one that is absent in both
    let proof = ok.to_json(["aa", "ff"]);
    let left_out = json!({
        "model block name": false, "model block orders": false, "hepkit_renorm block header": false, "hepkit_renorm block writer": true,
    });
    assert_eq!(proof["left_out_equal"], left_out);
    let new = json!({"operator": null, "hepkit_renorm": {"laurent_powers": [0]}});
    assert_eq!(proof["operators_differing"], json!({"dS2": {"campaign_a": null, "final_model": new}}));
}

/// An operator that no used rule belongs to may differ, as `a1` does between the real models (`laurent_powers` [0]
/// against [0, 1, 2]): the proof writes out what each model says of it, on whichever side it stands.
#[test]
fn an_unused_operator_that_differs_is_written_out() {
    let (mut m, r) = model();
    let powers = "/extensions/hepkit_renorm/operators/dS1";
    *m.pointer_mut(powers).unwrap() = json!({"laurent_powers": [0]});
    let whole = |m: &Value| {
        let listed = json!({"name": "dS1", "loop_order": m["operators"][1]["loop_order"], "role": m["operators"][1]["role"]});
        json!({"operator": listed, "hepkit_renorm": m.pointer(powers)})
    };
    let proof = |a: &Value, f: &Value| compare_used_rules((a, Some(&r)), (f, &r), &used()).unwrap().to_json(["aa", "ff"]);
    let same = proof(&m, &m);
    assert_eq!(same["operators_differing"], json!({}));
    assert!(same["left_out_equal"].as_object().unwrap().values().all(|equal| *equal == json!(true)));
    for (at, planted) in [(format!("{powers}/laurent_powers"), json!([0, 1, 2])), ("/operators/1/role".to_owned(), json!("ct_finite"))] {
        let mut f = m.clone();
        *f.pointer_mut(&at).unwrap() = planted;
        assert_ne!(whole(&m), whole(&f));
        assert_eq!(proof(&m, &f)["operators_differing"], json!({"dS1": {"campaign_a": whole(&m), "final_model": whole(&f)}}));
        assert_eq!(proof(&f, &m)["operators_differing"], json!({"dS1": {"campaign_a": whole(&f), "final_model": whole(&m)}}));
    }
}

#[test]
fn a_change_in_a_used_object_is_refused_and_in_an_unused_one_named() {
    let (m, r) = model();
    let index = "/extensions/hepkit_renorm/index_model";
    // the plants in objects the used rule needs, each with the name the refusal must give
    for (at, name) in [
        ("/couplings/0/expression".to_owned(), "coupling GC_1"),
        ("/lorentz_structures/0/structure".to_owned(), "Lorentz structure L1"),
        ("/vertex_rules/0/color_structures/0".to_owned(), "rule S0_G_Q_Q~"),
        ("/particles/2/mass".to_owned(), "particle Q~"),
        ("/propagators/1/numerator".to_owned(), "propagator of Q"),
        ("/parameters/2/expression".to_owned(), "parameter root"),
        ("/operators/0/role".to_owned(), "operator S0"),
        (format!("{index}/rules/S0_G_Q_Q~/rank"), "index rule S0_G_Q_Q~"),
        (format!("{index}/particles/Q/slots/0"), "index_model entry of the particle Q"),
        (format!("{index}/conventions/eps"), "index_model block conventions"),
        ("/regularization/scheme".to_owned(), "model block regularization"),
        ("/extensions/hepkit_renorm/conventions".to_owned(), "hepkit_renorm block conventions"),
        ("/extensions/hepkit_renorm/operators/S0/laurent_powers".to_owned(), "hepkit_renorm entry of the operator S0"),
    ] {
        let mut f = m.clone();
        *f.pointer_mut(&at).unwrap_or_else(|| panic!("{at}")) = json!("PLANTED");
        refused(compare_used_rules((&m, Some(&r)), (&f, &r), &used()), JOIN_RULE_DIFFERS, &[name, "differs"]);
        // the plant on the other side is the same difference
        refused(compare_used_rules((&f, Some(&r)), (&m, &r), &used()), JOIN_RULE_DIFFERS, &[]);
    }
    let mut ranks = r.clone();
    ranks["layouts"]["multiplet"]["rules"][0]["rank"] = json!(2);
    refused(compare_used_rules((&m, Some(&r)), (&m, &ranks), &used()), JOIN_RULE_DIFFERS, &["rank row S0_G_Q_Q~"]);

    // the same plants in objects only the unused rule needs: no refusal; the rule is named where its value is concerned
    for (at, named) in [
        ("/couplings/1/expression".to_owned(), true),
        ("/lorentz_structures/1/structure".to_owned(), true),
        ("/vertex_rules/1/color_structures/0".to_owned(), true),
        (format!("{index}/rules/dS1_G_G/rank"), true),
        ("/particles/3/mass".to_owned(), false),
        ("/propagators/2/numerator".to_owned(), false),
    ] {
        let mut f = m.clone();
        *f.pointer_mut(&at).unwrap() = json!("PLANTED");
        let ok = compare_used_rules((&m, Some(&r)), (&f, &r), &used()).unwrap_or_else(|e| panic!("{at}: {e}"));
        assert_eq!(ok.unused_differing.contains("dS1_G_G"), named, "{at}");
    }
}

#[test]
fn missing_and_repeated_objects_are_refused() {
    let (m, r) = model();
    for (list, n, name) in [("vertex_rules", 0, "rule S0_G_Q_Q~"), ("couplings", 0, "coupling GC_1"), ("propagators", 0, "propagator of G")] {
        let mut f = m.clone();
        f[list].as_array_mut().unwrap().remove(n);
        refused(compare_used_rules((&m, Some(&r)), (&f, &r), &used()), JOIN_RULE_DIFFERS, &[name, "missing in the final model"]);
        let mut twice = m.clone();
        let x = twice[list][n].clone();
        twice[list].as_array_mut().unwrap().push(x);
        refused(compare_used_rules((&m, Some(&r)), (&twice, &r), &used()), JOIN_RULE_DIFFERS, &["twice"]);
    }
    refused(compare_used_rules((&m, Some(&r)), (&m, &r), &BTreeSet::new()), JOIN_RULE_DIFFERS, &["no used rule"]);
    // a block nobody planned for is compared, on whichever side it stands
    for at in ["", "/extensions", "/extensions/hepkit_renorm", "/extensions/hepkit_renorm/index_model"] {
        let mut f = m.clone();
        f.pointer_mut(at).unwrap()["a_later_block"] = json!(1);
        refused(compare_used_rules((&m, Some(&r)), (&f, &r), &used()), JOIN_RULE_DIFFERS, &["a_later_block"]);
        refused(compare_used_rules((&f, Some(&r)), (&m, &r), &used()), JOIN_RULE_DIFFERS, &["a_later_block"]);
    }
}

/// A rule declared zero in one model only: accepted and recorded if campaign A cannot need it, else refused.
#[test]
fn a_zero_declared_in_one_model_only_must_be_out_of_campaign_as_reach() {
    let (mut m, r) = model();
    m["operators"].as_array_mut().unwrap().push(json!({"name": "dS2", "loop_order": 2, "role": "ct_singular", "vertex_rules": []}));
    let zero = |operator: &str, loop_order: i64, legs: &[&str]| {
        json!({"operator": operator, "loop_order": loop_order, "particles": legs, "flavour_factor": "1", "evidence": "rank 0"})
    };
    let with = |entries: &[Value]| {
        let mut m = m.clone();
        m["extensions"]["hepkit_renorm"]["zero_rules"] = json!(entries);
        m
    };
    let one = |ok: &RulesEqual| ok.to_json(["aa", "ff"])["zero_rules_of_one_model"].clone();
    let recorded = |of_a: &[&Value], of_f: &[&Value]| json!({"campaign_a": {"model_sha256": "aa", "entries": of_a}, "final_model": {"model_sha256": "ff", "entries": of_f}});
    let (two, legs) = (zero("dS2", 2, &["G", "G"]), ["Q~", "Q", "G"]);
    let f = with(&[two.clone()]);
    let ok = compare_used_rules((&m, Some(&r)), (&f, &r), &used()).unwrap();
    assert_eq!(one(&ok), recorded(&[], &[&two]));
    let ok = compare_used_rules((&f, Some(&r)), (&m, &r), &used()).unwrap();
    assert_eq!(one(&ok), recorded(&[&two], &[]));
    // in both models, also a tree zero: equal, nothing to record
    let both = with(&[zero("S0", 0, &["H", "H"]), two.clone()]);
    let ok = compare_used_rules((&both, Some(&r)), (&both, &r), &used()).unwrap();
    assert_eq!(one(&ok), recorded(&[], &[]));
    // the final model has another piece of the declared rule: right beside its own entry, refused for one of campaign A
    let piece = |mut m: Value| {
        m["vertex_rules"].as_array_mut().unwrap().push(json!({"name": "dS2_G_G", "operator": "dS2", "particles": ["G", "G"]}));
        m
    };
    let ok = compare_used_rules((&m, Some(&r)), (&piece(f.clone()), &r), &used()).unwrap();
    assert_eq!(one(&ok), recorded(&[], &[&two]));
    refused(compare_used_rules((&f, Some(&r)), (&piece(m.clone()), &r), &used()), JOIN_RULE_DIFFERS, &["dS2_G_G", "of the final model"]);
    refused(compare_used_rules((&piece(m.clone()), Some(&r)), (&f, &r), &used()), JOIN_RULE_DIFFERS, &["dS2_G_G", "of campaign A's model"]);

    for (entries, about) in [
        // a zero of the tree, also under another order
        (vec![zero("S0", 0, &["H", "H"])], "loop order 1 or more"),
        (vec![zero("S0", 2, &["H", "H"])], "loop order 1 or more"),
        (vec![zero("dS2", 1, &["G", "G"])], "loop order 1 or more"),
        // the legs in another order name the same rule of campaign A, used or not
        (vec![zero("S0", 2, &legs)], "S0_G_Q_Q~"),
        (vec![zero("dS1", 1, &["G", "G"])], "dS1_G_G"),
        (vec![two.clone(), two.clone()], "twice"),
        (vec![zero("unknown", 2, &["G", "G"])], "loop order 1 or more"),
        (vec![zero("dS2", 2, &[])], "loop order 1 or more"),
        (vec![json!("dS2")], "loop order 1 or more"),
    ] {
        let f = with(&entries);
        refused(compare_used_rules((&m, Some(&r)), (&f, &r), &used()), JOIN_RULE_DIFFERS, &["zero_rules", about]);
        refused(compare_used_rules((&f, Some(&r)), (&m, &r), &used()), JOIN_RULE_DIFFERS, &["zero_rules"]);
    }
    // the entry's operator has the entry's loop order in its own model and another one in the other model
    let mut f = with(&[zero("dS2", 3, &["G", "G"])]);
    f["operators"][2]["loop_order"] = json!(3);
    let about = |model: &str| format!("{model} has its operator at the loop order 2");
    let e = [about("campaign A's model"), about("the final model")];
    refused(compare_used_rules((&m, Some(&r)), (&f, &r), &used()), JOIN_RULE_DIFFERS, &["zero_rules", &e[0]]);
    refused(compare_used_rules((&f, Some(&r)), (&m, &r), &used()), JOIN_RULE_DIFFERS, &["zero_rules", &e[1]]);
}

// ------------------------------------------------------------------------------------------------ (b) the graphs

/// The file of FeynKit's schema-2 example as in `vertex_cut.rs`; `change` makes another model file of it.
fn example_file(change: impl FnOnce(&mut Value)) -> String {
    let mut d: Value = serde_json::from_str(include_str!("../../feynkit-model/tests/fixtures/schema_v2_example.json")).unwrap();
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
            "G": {"field": "G"}, "Q": {"field": "Q"}, "Q~": {"field": "Qbar"}, "ghG": {"field": "ghG"},
            "ghG~": {"field": "ghGbar"}, "rhoG": {"field": "rhoG"}, "RQ": {"field": "RQ"}, "RQ~": {"field": "RQbar"}
        }}
    });
    change(&mut d);
    d.to_string()
}

fn example(change: impl FnOnce(&mut Value)) -> (Arc<Model>, Scheme) {
    let text = example_file(change);
    let scheme = Scheme::from_text(&text).unwrap();
    let model = Model::from_json(&text).unwrap();
    scheme.check_model(&model).unwrap();
    (Arc::new(model), scheme)
}

#[test]
fn the_graph_sets_are_compared_both_ways() {
    let request = GroupRequest {
        order: 2,
        legs: Legs::Fields(vec!["Q".into(), "Qbar".into()]),
        empty_reason: None,
        one_particle_irreducible: true,
    };
    let (ma, sa) = example(|_| {});
    // another file with the same rules: every ID differs, no content does
    let (mb, sb) = example(|d| d["extensions"]["hepkit_renorm"]["header"] = json!({"target": 3}));
    let mut ids = BTreeSet::new();
    for_each_graph_cut(&ma, &sa, &request, VertexCut::LoopOrderZero, &mut |g| {
        ids.insert(g.id);
        Ok(())
    })
    .unwrap();
    let none = BTreeSet::new();
    let ok = compare_graphs("Q_Qbar", (&ma, &sa), (&mb, &sb), &request, &ids, &none).unwrap();
    assert!(ok.dots.is_empty());
    assert_eq!((ok.graphs, ok.partner.len()), (ids.len(), ids.len()));
    assert!(ids.len() > 1 && ok.partner.keys().eq(ids.iter()));
    assert!(ok.partner.iter().all(|(a, b)| a != b), "an ID holds the model's digest");
    assert_eq!(ok.partner.values().collect::<BTreeSet<_>>().len(), ids.len(), "one to one");
    // the graphs asked for come with the text that the final model's generator gives their partners, the others without
    let mut on_b = BTreeMap::new();
    for_each_graph_cut(&mb, &sb, &request, VertexCut::LoopOrderZero, &mut |g| {
        on_b.insert(g.id, g.dot);
        Ok(())
    })
    .unwrap();
    for n in [1, 2, ids.len()] {
        let asked: BTreeSet<String> = ids.iter().take(n).cloned().collect();
        let with = compare_graphs("Q_Qbar", (&ma, &sa), (&mb, &sb), &request, &ids, &asked).unwrap();
        assert_eq!(with.partner, ok.partner);
        let want: BTreeMap<String, String> = asked.iter().map(|a| (ok.partner[a].clone(), on_b[&ok.partner[a]].clone())).collect();
        assert_eq!(with.dots, want);
    }

    // one graph missing in campaign A's list, one foreign graph in it
    let gone = ids.first().unwrap().clone();
    let fewer: BTreeSet<String> = ids.iter().filter(|i| **i != gone).cloned().collect();
    refused(compare_graphs("Q_Qbar", (&ma, &sa), (&mb, &sb), &request, &fewer, &none), JOIN_GRAPH_LIST_NOT_AS, &["Q_Qbar", &gone]);
    let mut more = ids.clone();
    more.insert("Q_Qbar-0000000000000000".into());
    refused(
        compare_graphs("Q_Qbar", (&ma, &sa), (&mb, &sb), &request, &more, &none),
        JOIN_GRAPH_LIST_NOT_AS,
        &["Q_Qbar-0000000000000000"],
    );

    // the ghost vertex has another name in the final model, so the graphs with a ghost loop have no partner on either side
    let (mc, sc) = example(|d| {
        let text = d.to_string().replace("\"V_GHOST\"", "\"V_OTHER\"");
        *d = serde_json::from_str(&text).unwrap();
    });
    refused(
        compare_graphs("Q_Qbar", (&ma, &sa), (&mc, &sc), &request, &ids, &none),
        JOIN_GRAPHS_DIFFER,
        &["only in campaign A", "only on the final model"],
    );
    // a frozen list of the right length with one graph exchanged is not the list
    let mut exchanged = fewer.clone();
    exchanged.insert("Q_Qbar-0000000000000000".into());
    refused(compare_graphs("Q_Qbar", (&ma, &sa), (&mb, &sb), &request, &exchanged, &none), JOIN_GRAPH_LIST_NOT_AS, &[&gone]);
}

// ------------------------------------------------------------------------------------------------ (c) the class bases

fn basis_line(normalisation: &str) -> ClassBasisLine {
    basis_line_of("W_W", normalisation)
}

fn basis_line_of(class: &str, normalisation: &str) -> ClassBasisLine {
    let open = |leg| LabelRef::Open { leg, slot: 0 };
    let t = |leg, a, b| BasisFactor { head: "T".into(), group: "W".into(), args: vec![open(leg), LabelRef::Sum(a), LabelRef::Sum(b)] };
    let n = Qi::parse(normalisation).unwrap();
    let mut basis = Basis {
        id: String::new(),
        sha256: String::new(),
        groups: vec![BasisGroup {
            group: "W".into(),
            kind: "SU".into(),
            n: 2,
            slots: vec![(1, 0, "A".into()), (2, 0, "A".into())],
            spanning: 1,
            chosen: vec![0],
            rank: 1,
            null_space_dimension: 1,
            invariant_count: 1,
        }],
        elements: vec![BasisElement {
            j: 0,
            name: "W0".into(),
            per_group: vec![0],
            expression: vec![BasisTerm { coef: Qi::one(), factors: vec![t(1, 1, 2), t(2, 2, 1)] }],
            normalisation: n.clone(),
        }],
        gram: vec![vec![n]],
    };
    basis.seal(class);
    let leg = |leg| ClassLeg {
        leg,
        particle: "W".into(),
        state: "incoming".into(),
        external_index: leg - 1,
        slots: vec![SlotInfo { space: "W.A".into(), group: Some("W".into()), rep: Some("A".into()) }],
        graph: None,
        record: None,
    };
    ClassBasisLine {
        class: class.into(),
        legs: vec![leg(1), leg(2)],
        model_fingerprint: "a".repeat(64),
        model_file_sha256: "e".repeat(64),
        index_model_sha256: "b".repeat(64),
        concrete_model: Some("sm_one_family".into()),
        conventions: json!({"chain": "column to row"}),
        heads: json!({"text": HEADS_TEXT, "groups": []}),
        status: "generated".into(),
        refusal: None,
        networks_only: false,
        counts: ClassCounts { graphs: 1, decorations: 2, computed_zero_decorations: Some(0), computed_zero_graphs: Some(0) },
        basis: Some(basis),
    }
}

#[test]
fn class_bases_are_compared_by_content() {
    let a = basis_line("3/4");
    // the final model's line: other digests and other counts, the same basis
    let mut b = a.clone();
    (b.model_fingerprint, b.model_file_sha256, b.index_model_sha256) = ("1".repeat(64), "2".repeat(64), "3".repeat(64));
    b.counts.graphs = 77;
    let digest = compare_class_basis("W_W", &a.to_json(), &b.to_json()).unwrap();
    assert_eq!(digest, a.basis.as_ref().unwrap().content_sha256());

    let other = basis_line("5/4");
    refused(compare_class_basis("W_W", &a.to_json(), &other.to_json()), JOIN_CLASS_BASIS_DIFFERS, &["W_W", "basis differs"]);
    let mut c = b.clone();
    c.conventions = json!({"chain": "row to column"});
    refused(compare_class_basis("W_W", &a.to_json(), &c.to_json()), JOIN_CLASS_BASIS_DIFFERS, &["conventions differs"]);
    refused(compare_class_basis("G_G", &a.to_json(), &b.to_json()), JOIN_CLASS_BASIS_DIFFERS, &["is of the class W_W"]);
    let mut none = b.clone();
    none.basis = None;
    refused(compare_class_basis("W_W", &a.to_json(), &none.to_json()), JOIN_CLASS_BASIS_DIFFERS, &["no basis"]);
}

// ------------------------------------------------------------------------------------------------ (d), (e) the runs

fn run(commit: char) -> Run {
    let settings = [("settings_sha256", json!("5".repeat(64))), ("row_form", json!("exact_rank")),
        ("external_space", json!("four_dimensional")), ("direct_option", json!("A")), ("port_model", json!("sm_ng")),
        ("order", json!(3)), ("stage_scope", json!("stages_1_2"))];
    Run {
        engine: Engine {
            engine_commit: commit.to_string().repeat(40),
            engine_sha256: commit.to_string().repeat(64),
            contraction_tool_commit: "c".repeat(40),
            contraction_tool_sha256: "c".repeat(64),
        },
        settings: settings.into_iter().map(|(k, v)| (k.to_owned(), v)).collect(),
    }
}

#[test]
fn other_settings_or_an_undecided_engine_are_refused() {
    let a = run('a');
    let (_, engine) = compare_runs(&a, &run('a'), None).unwrap();
    assert_eq!(engine["equal"], json!(a.engine));
    for name in a.settings.keys() {
        let mut b = run('a');
        b.settings.insert(name.clone(), json!("another"));
        refused(compare_runs(&a, &b, None), JOIN_SETTINGS_DIFFER, &[name]);
        // a setting neither run states is not an equal one
        let (mut x, mut y) = (a.clone(), a.clone());
        x.settings.remove(name);
        y.settings.remove(name);
        refused(compare_runs(&x, &y, None), JOIN_SETTINGS_DIFFER, &[name]);
    }
    let b = run('b');
    refused(compare_runs(&a, &b, None), JOIN_ENGINE_DIFFERS, &["no decision"]);
    // another contraction tool is another engine: it makes the sums
    let mut tool = run('a');
    tool.engine.contraction_tool_sha256 = "d".repeat(64);
    refused(compare_runs(&a, &tool, None), JOIN_ENGINE_DIFFERS, &["no decision"]);
    let decision = |x: &Run, y: &Run| EngineDecision { campaign_a: x.engine.clone(), campaign_b: y.engine.clone(), evidence: "e".into() };
    let (_, engine) = compare_runs(&a, &b, Some(("pin", &decision(&a, &b)))).unwrap();
    assert!(engine.get("equal").is_none() && engine["decided"]["sha256"] == "pin");
    refused(compare_runs(&a, &b, Some(("pin", &decision(&b, &a)))), JOIN_ENGINE_DIFFERS, &["does not name these two"]);
    refused(compare_runs(&a, &a, Some(("pin", &decision(&a, &a)))), JOIN_ENGINE_DIFFERS, &["or they are one"]);
}

// ------------------------------------------------------------------------------------------------ the sample

#[test]
fn the_sample_is_drawn_by_rule_and_every_class_has_one() {
    let ids: Vec<String> = (0..100_000).map(|n| format!("W_W-{n:016x}")).collect();
    let drawn = draw("plan", &ids);
    let by_rule = ids.iter().filter(|i| draw_number("plan", i) % SAMPLE_MODULUS == 0).count();
    assert!((60..=140).contains(&by_rule), "about one in {SAMPLE_MODULUS}: {by_rule}");
    assert!(drawn.len() == by_rule || drawn.len() == by_rule + 1);
    let mut reversed = ids.clone();
    reversed.reverse();
    assert_eq!(draw("plan", &reversed), drawn, "the order of the list does not matter");
    assert_ne!(draw("another plan", &ids), drawn);
    for n in 1..20 {
        assert!(!draw("plan", &ids[..n]).is_empty(), "a class of {n} graphs has a drawn one");
    }
    assert!(draw("plan", &[]).is_empty());
}

#[test]
fn a_sample_passes_only_when_every_drawn_pair_is_decided_equal() {
    let drawn: BTreeSet<String> = ["g1", "g2", "g3"].map(str::to_owned).into();
    let with = |o: [PairOutcome; 3]| drawn.iter().cloned().zip(o).collect::<BTreeMap<_, _>>();
    use PairOutcome::{Different, Equal, EqualOtherCount, EqualZero, Undecided};
    let ok = check_sample("c", &drawn, &with([Equal, EqualZero, Equal])).unwrap();
    assert_eq!((ok.drawn, ok.equal, ok.equal_zero, ok.equal_other_count), (3, 2, 1, 0));
    // a pair with another count is accepted and counted by itself
    let ok = check_sample("c", &drawn, &with([Equal, EqualZero, EqualOtherCount])).unwrap();
    assert_eq!((ok.drawn, ok.equal, ok.equal_zero, ok.equal_other_count), (3, 1, 1, 1));
    refused(check_sample("c", &drawn, &with([EqualOtherCount, Different, Equal])), JOIN_SAMPLE_DIFFERS, &["g2"]);
    refused(check_sample("c", &drawn, &with([Equal, Different, Undecided])), JOIN_SAMPLE_DIFFERS, &["g2"]);
    // two sides that both ran out of time have no value to be equal
    refused(check_sample("c", &drawn, &with([Equal, Undecided, Equal])), JOIN_SAMPLE_UNDECIDED, &["g2"]);
    let mut left_out = with([Equal; 3]);
    left_out.remove("g3");
    refused(check_sample("c", &drawn, &left_out), JOIN_SAMPLE_NOT_DRAWN, &["g3"]);
    let mut chosen = with([Equal; 3]);
    chosen.insert("g4".into(), Equal);
    refused(check_sample("c", &drawn, &chosen), JOIN_SAMPLE_NOT_DRAWN, &["g4"]);
}

// ------------------------------------------------------------------------------------------------ the document

#[test]
fn an_edited_document_is_refused_by_its_reader() {
    let good = json!({
        "format": JOIN_FORMAT, "tool_commit": "a".repeat(40),
        "inputs": INPUTS.iter().map(|n| ((*n).to_owned(), json!("b".repeat(64)))).collect::<serde_json::Map<_, _>>(),
        "not_checked": [], "rules": {"used": ["S0_G_Q_Q~"]},
        "graphs": [{"class": "W_W", "a": 5, "final": 5, "matched": 5, "b": 3},
                   {"class": "B_W", "a": 0, "final": 0, "matched": 0, "b": 0},
                   {"class": "B_B", "a": 0, "final": 0, "matched": 0, "b": 2}],
        "class_bases": {"B_B": "e", "W_W": "d"}, "settings": {}, "engine": {"equal": {}},
        "sample": [{"class": "W_W", "drawn": 2, "equal": 1, "equal_zero": 1, "equal_other_count": 0}],
        "sample_other_counts": {"number": 0, "list_sha256": sha(b"")},
    });
    Join::read(&good.to_string()).unwrap();
    // one pair with another count: the row, the number and the digest of the list say so together
    let other = |rows: usize, number: usize, list: String| {
        let mut d = good.clone();
        d["sample"][0]["equal_zero"] = json!(1 - rows);
        d["sample"][0]["equal_other_count"] = json!(rows);
        d["sample_other_counts"] = json!({"number": number, "list_sha256": list});
        Join::read(&d.to_string())
    };
    assert_eq!(other(1, 1, sha(b"a list")).unwrap().sample_other_counts.number, 1);
    for (rows, number, list) in [(1, 0, sha(b"a list")), (0, 1, sha(b"a list")), (0, 0, sha(b"a list")), (1, 1, sha(b"")), (1, 1, "abc".into())] {
        refused(other(rows, number, list), JOIN_MALFORMED, &["sample_other_counts"]);
    }
    // sums that do not fit into a number: a row that would come back to its drawn number, and two right rows
    let mut d = good.clone();
    d["sample"][0] = json!({"class": "W_W", "drawn": 1, "equal": 2, "equal_zero": 0, "equal_other_count": usize::MAX});
    d["sample_other_counts"] = json!({"number": usize::MAX, "list_sha256": sha(b"a list")});
    refused(Join::read(&d.to_string()), JOIN_MALFORMED, &["the sample of the class W_W"]);
    let mut d = good.clone();
    d["graphs"] = json!([{"class": "W_W", "a": usize::MAX, "final": usize::MAX, "matched": usize::MAX, "b": 1},
                         {"class": "B_B", "a": 1, "final": 1, "matched": 1, "b": 2}]);
    d["sample"] = json!([{"class": "W_W", "drawn": usize::MAX, "equal": 0, "equal_zero": 0, "equal_other_count": usize::MAX},
                         {"class": "B_B", "drawn": 1, "equal": 0, "equal_zero": 0, "equal_other_count": 1}]);
    refused(Join::read(&d.to_string()), JOIN_MALFORMED, &["sample_other_counts", "None"]);
    for (at, v, about) in [
        ("/format", json!("gamma5-campaign-join/3"), "format"),
        ("/tool_commit", json!("abc"), "tool_commit"),
        ("/inputs/plan_a", json!("abc"), "inputs"),
        ("/rules/used", json!([]), "used rule"),
        ("/graphs/0/matched", json!(4), "W_W"),
        ("/graphs/0/final", json!(6), "W_W"),
        ("/graphs/1", json!({"class": "W_W", "a": 1, "final": 1, "matched": 1, "b": 0}), "twice"),
        ("/class_bases", json!({}), "class_bases"),
        ("/graphs/2/b", json!(0), "class_bases"),
        ("/engine", json!({"different": {}}), "engine"),
        ("/sample/0/equal", json!(0), "sample"),
        ("/sample/0/equal_other_count", json!(1), "sample"),
        ("/sample/0/drawn", json!(9), "sample"),
        ("/sample", json!([]), "sample"),
    ] {
        let mut d = good.clone();
        *d.pointer_mut(at).unwrap() = v;
        refused(Join::read(&d.to_string()), JOIN_MALFORMED, &[about]);
    }
    // only campaign A can compute without a rank table
    for (name, passes) in [("rank_table_a", true), ("rank_table_final", false), ("plan_a", false)] {
        let mut d = good.clone();
        d["inputs"][name] = json!(NOT_AN_INPUT);
        assert_eq!(Join::read(&d.to_string()).is_ok(), passes, "{name}");
    }
    let mut d = good.clone();
    d["passed"] = json!(true);
    refused(Join::read(&d.to_string()), JOIN_MALFORMED, &["passed"]);
    let mut d = good;
    let mut old = d.clone();
    d["inputs"].as_object_mut().unwrap().remove("class_verdict_b");
    refused(Join::read(&d.to_string()), JOIN_MALFORMED, &["inputs"]);
    // a missing statement about the checks is not an empty one
    old.as_object_mut().unwrap().remove("not_checked");
    refused(Join::read(&old.to_string()), JOIN_MALFORMED, &["not_checked"]);
}

// ------------------------------------------------------------------------------------------------ the inputs

/// The files of one campaign as [`bind`] reads them, by name; a plant changes one of them.
type Campaign = BTreeMap<&'static str, Vec<u8>>;

fn sha(b: &[u8]) -> String {
    feynkit_renorm::group_graphs::sha256_hex(b)
}

/// The verdict and the frozen identity of a campaign whose other files are `c`, with the digests of these files.
fn sealed(mut c: Campaign, frozen: impl Fn(&mut Value), verdict: impl Fn(&mut Value)) -> Campaign {
    let mut f = json!({
        "plan_sha256": sha(&c["plan"]), "model_sha256": sha(&c["model"]), "rank_table_sha256": sha(&c["rank_table"]),
        "settings_sha256": sha(&c["settings"]), "dot_only_class_bases_sha256": sha(&c["class_bases"]),
        "dot_only_manifest_sha256": "9".repeat(64), "row_form": "exact_rank",
        "engine_commit": "a".repeat(40), "engine_sha256": "a".repeat(64),
        "contraction_tool_commit": "c".repeat(40), "contraction_tool_sha256": "c".repeat(64),
    });
    frozen(&mut f);
    c.insert("frozen", f.to_string().into_bytes());
    let own = json!({
        "run_id": "r", "plan_sha256": sha(&c["plan"]), "barrier_sha256": "5".repeat(64),
        "outputs_digest": "6".repeat(64), "direct_option": "A",
    });
    let mut v = json!({
        "format": DIRECT_VERDICT_FORMAT, "verdict": "pass", "attempt": "1", "scheme": "bmhv_direct",
        "counted": {"witnesses_computed": 0, "witnesses_not_applicable": 0, "witnesses_by_outcome": {}},
        "refusals_by_name": {}, "refusals_total": 0, "refusals": [], "classes": [],
        "not_computed": [{"check": C12_CHECK, "not_computed": "direct_scheme"}], "limits": DIRECT_LIMITS,
        "direct_records": own.clone(), "frozen_sha256": sha(&c["frozen"]),
        "direct_run_evidence": {"ghost_one_external_space": "four_dimensional"},
    });
    for (k, x) in own.as_object().unwrap() {
        v[k] = x.clone();
    }
    verdict(&mut v);
    c.insert("verdict", v.to_string().into_bytes());
    c
}

/// A plan of order `order` with these classes.
fn plan(order: usize, vertex_cut: VertexCut, classes: Vec<Plan3Class>) -> Plan3 {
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
            class_bases_sha256: Some("cb".into()),
            stage_scope: StageScope::Stages12,
            model_admission_sha256: None,
            vertex_cut,
        },
        classes,
    }
}

/// A campaign under the cut, with a plan without classes.
fn campaign() -> Campaign {
    let plan = plan(3, VertexCut::LoopOrderZero, Vec::new());
    let mut c: Campaign = ["model", "rank_table", "settings", "class_bases"].map(|n| (n, n.as_bytes().to_vec())).into();
    c.insert("plan", plan.to_json().to_string().into_bytes());
    c
}

fn bound(c: &Campaign) -> Result<Bound, String> {
    bind("campaign A", &Files {
        verdict: &c["verdict"],
        frozen: &c["frozen"],
        plan: &c["plan"],
        model: &c["model"],
        rank_table: &c["rank_table"],
        settings: &c["settings"],
        class_bases: &c["class_bases"],
    })
}

#[test]
fn a_campaign_is_what_its_verdict_leads_to() {
    let good = sealed(campaign(), |_| {}, |_| {});
    let b = bound(&good).unwrap();
    assert_eq!(b.plan.header.vertex_cut, VertexCut::LoopOrderZero);
    assert_eq!(b.run.settings.keys().map(String::as_str).collect::<BTreeSet<_>>(), BTreeSet::from(SETTINGS));
    assert_eq!(b.run.settings["external_space"], "four_dimensional");
    assert_eq!(b.run.settings["order"], 3);
    assert_eq!((b.run.engine.engine_commit.as_str(), b.sha256["graphs"].as_str()), (&*"a".repeat(40), &*"9".repeat(64)));
    compare_runs(&b.run, &b.run, None).unwrap();

    // every file exchanged after the run, one by one
    for name in ["plan", "model", "rank_table", "settings", "class_bases", "frozen"] {
        let mut c = good.clone();
        c.get_mut(name).unwrap().push(b' ');
        refused(bound(&c), JOIN_INPUT_NOT_BOUND, &["campaign A", name]);
    }
    // a statement left out of the frozen identity is not a default
    for key in [
        "plan_sha256", "model_sha256", "rank_table_sha256", "settings_sha256", "dot_only_class_bases_sha256",
        "dot_only_manifest_sha256", "row_form", "engine_commit", "engine_sha256", "contraction_tool_commit",
        "contraction_tool_sha256",
    ] {
        let without = |f: &mut Value| {
            f.as_object_mut().unwrap().remove(key).unwrap();
        };
        refused(bound(&sealed(campaign(), without, |_| {})), JOIN_INPUT_NOT_BOUND, &[key]);
    }
    // the verdict and the frozen identity name two plans
    let other_plan = |f: &mut Value| f["plan_sha256"] = json!("8".repeat(64));
    refused(bound(&sealed(campaign(), other_plan, |_| {})), JOIN_INPUT_NOT_BOUND, &["plan_sha256"]);
    let no_space = |v: &mut Value| v["direct_run_evidence"] = json!({"x": 1});
    refused(bound(&sealed(campaign(), |_| {}, no_space)), JOIN_INPUT_NOT_BOUND, &["external space"]);
    // a run its gate refused
    let gate_refused = |v: &mut Value| {
        v["verdict"] = json!("refused");
        v["refusals_by_name"] = json!({"VertexAboveCut": 1});
        v["refusals_total"] = json!(1);
    };
    refused(bound(&sealed(campaign(), |_| {}, gate_refused)), JOIN_INPUT_NOT_BOUND, &["did not pass"]);
}

// ------------------------------------------------------------------------------------------------ all of it

const ORDER: usize = 2;

/// Two campaigns of order 2 on two model files, with everything the join reads.
struct Two {
    models: [String; 2],
    ranks: String,
    bases: [String; 2],
    bound: [Bound; 2],
    frozen: BTreeMap<String, FrozenClass>,
    /// Campaign B's.
    class_verdict: Document,
    sample: SampleComparison,
    /// The DOT of each drawn graph on the final model.
    dots: BTreeMap<String, String>,
    /// What the caller accepted, where it is not what the statements are: class verdict, sample, commit and sha256 of
    /// the comparing program.
    accepted: [Option<String>; 4],
}

fn class(id: &str, stage: &str, graphs: BTreeMap<usize, usize>) -> Plan3Class {
    let field = |f: &str| if f == "Qbar" { "Q~".to_owned() } else { f.to_owned() };
    let fields: Vec<String> = id.split('_').map(str::to_owned).collect();
    let none = graphs.values().all(|n| *n == 0);
    Plan3Class {
        id: id.into(),
        ghost_number: 0,
        field_kinds: BTreeMap::new(),
        stage: Some(stage.into()),
        legs: (1..)
            .zip(&fields)
            .map(|(leg, f)| PlanLeg { leg, field: f.clone(), particle: field(f), antiparticle: f == "Qbar", slots: Vec::new() })
            .collect(),
        class_fields: fields,
        graphs: Some(graphs),
        basis: None,
        status: Some(if none { ClassStatus::ProvedEmpty } else { ClassStatus::Generated }),
        proof: none.then(|| json!({"route": "a test", "proof": {"class": id}})),
        refusal: None,
        before: None,
    }
}

/// What the class verdict of a run says of the classes of its plan: each of them, with graphs its sum, without one the
/// proof of the plan.
fn judged(plan: &Plan3) -> BTreeMap<String, Class> {
    let class = |c: &Plan3Class| {
        let graphs: BTreeMap<usize, usize> = c.graphs.iter().flatten().filter(|(_, n)| **n > 0).map(|(l, n)| (*l, *n)).collect();
        let sum = (!graphs.is_empty()).then(|| ClassSum {
            class_record_sha256: sha(c.id.as_bytes()),
            contraction_check_sha256: "1".repeat(64),
            sum_check_sha256: "2".repeat(64),
            records_sha256: "3".repeat(64),
            keys: 1,
            keys_zero: 0,
            equal_after_identities: 0,
        });
        let proof = c.proof.clone().filter(|_| graphs.is_empty());
        Class { ghost_number: c.ghost_number, graphs, sum, proof }
    };
    plan.classes.iter().map(|c| (c.id.clone(), class(c))).collect()
}

/// The graphs of a class under a cut, as the frozen networks state them.
fn frozen(model: &str, fields: &[&str], cut: VertexCut) -> FrozenClass {
    let (m, s) = (Arc::new(Model::from_json(model).unwrap()), Scheme::from_text(model).unwrap());
    let request = GroupRequest {
        order: ORDER,
        legs: Legs::Fields(fields.iter().map(|f| (*f).to_owned()).collect()),
        empty_reason: Some("a test".into()),
        one_particle_irreducible: true,
    };
    let mut out = FrozenClass::default();
    for_each_graph_cut(&m, &s, &request, cut, &mut |g| {
        let nodes = dot::parse(&g.dot).unwrap().nodes;
        out.rules.extend(nodes.iter().filter_map(|(_, at)| at.get("interaction").map(ToString::to_string)));
        out.graphs.insert(g.id);
        Ok(())
    })
    .unwrap();
    out
}

/// `change`: the second model file against the first (both with an index block, which the rule check reads).
fn two(change: impl FnOnce(&mut Value)) -> Two {
    let index = |d: &mut Value| {
        let block = trivial_block(d);
        d["extensions"]["hepkit_renorm"]["index_model"] = block;
    };
    let model_a = example_file(index);
    let model_b = example_file(|d| {
        index(d);
        d["extensions"]["hepkit_renorm"]["header"] = json!({"target": 3});
        change(d);
    });
    let classes = [("Q_Qbar", ["Q", "Qbar"]), ("G_G", ["G", "G"])];
    let of_a: BTreeMap<String, FrozenClass> =
        classes.iter().map(|(id, f)| ((*id).to_owned(), frozen(&model_a, f, VertexCut::LoopOrderZero))).collect();
    let rows = |cut: VertexCut| {
        classes
            .iter()
            .map(|(id, f)| {
                let (n, loops) = if cut == VertexCut::LoopOrderZero {
                    (of_a[*id].graphs.len(), ORDER)
                } else {
                    (frozen(&model_b, f, cut).graphs.len(), 1)
                };
                class(id, "1", BTreeMap::from([(loops, n)]))
            })
            .collect::<Vec<_>>()
    };
    let bases = ["1", "2"].map(|digest| {
        classes
            .iter()
            .map(|(id, _)| {
                let mut l = basis_line_of(id, "3/4");
                l.model_file_sha256 = digest.repeat(64);
                l.to_json().to_string() + "\n"
            })
            .collect::<String>()
    });
    let bound = |cut: VertexCut, model: &str, tag: &str| Bound {
        run: run('a'),
        plan: plan(ORDER, cut, rows(cut)),
        sha256: ["verdict", "plan", "model", "rank_table", "settings", "class_bases", "graphs"]
            .map(|n| (n, if n == "model" { sha(model.as_bytes()) } else { sha(format!("{n}{tag}").as_bytes()) }))
            .into(),
        class_records: classes.iter().map(|(id, _)| ((*id).to_owned(), sha(id.as_bytes()))).collect(),
    };
    let bound = [bound(VertexCut::LoopOrderZero, &model_a, "a"), bound(VertexCut::Counterterms, &model_b, "b")];
    let digest = |name: &str| bound[1].sha256[name].clone();
    let class_verdict = Document {
        schema: VERDICT_SCHEMA.into(),
        program_sha256: "e".repeat(64),
        list_sha256: "e".repeat(64),
        list: FileRef { path: "list.json".into(), sha256: "e".repeat(64) },
        rulings_sha256: "e".repeat(64),
        order: ORDER,
        stage_scope: StageScope::Stages12.label().into(),
        run: RunId {
            gate_verdict_sha256: digest("verdict"),
            plan_sha256: digest("plan"),
            model_sha256: digest("model"),
            engine_sha256: "a".repeat(64),
            contraction_sha256: "c".repeat(64),
        },
        checks: CHECKS.iter().map(|(name, _)| ((*name).to_owned(), "f".repeat(64))).collect(),
        not_checked: BTreeSet::new(),
        not_run: BTreeSet::new(),
        digests_computed: BTreeSet::new(),
        programs: BTreeMap::new(),
        classes: judged(&bound[1].plan),
        files_sha256: "f".repeat(64),
    };
    let mut t = Two {
        class_verdict,
        ranks: json!({"layouts": {"multiplet": {"rules": []}}}).to_string(),
        sample: SampleComparison {
            format: SAMPLE_COMPARISON_FORMAT.into(),
            tool_commit: "d".repeat(40),
            program_sha256: "0".repeat(64),
            pairs_sha256: String::new(),
            dots_tsv_sha256: "1".repeat(64),
            computation_sha256: "2".repeat(64),
            model_final_sha256: bound[1].sha256["model"].clone(),
            index_model_final: "3".repeat(64),
            settings_sha256: "5".repeat(64),
            engine_final_sha256: "a".repeat(64),
            engine_a: "a".repeat(40),
            engine_final: "a".repeat(40),
            records_a_sha256: "7".repeat(64),
            records_final_sha256: "8".repeat(64),
            pairs: Vec::new(),
            other_counts: Vec::new(),
        },
        models: [model_a, model_b],
        bases,
        bound,
        frozen: of_a,
        dots: BTreeMap::new(),
        accepted: [None, None, None, None],
    };
    t.draw();
    t
}

/// A key that both records have and that the first rule decided equal.
fn equal_key(k: usize) -> Value {
    json!({"r": 0, "k": k, "status": "equal", "rule": "expanded_difference_zero", "in_new": true, "in_old": true})
}

/// A key that one record has, decided equal by the exact reduction: the reduced difference has no coordinate.
fn reduced_key(k: usize) -> Value {
    json!({"r": 0, "k": k, "status": "equal", "rule": "difference_zero_by_exact_reduction", "in_new": false, "in_old": true,
        "exact_reduction": {"terms_of_difference": 4, "coordinates_new": 0, "coordinates_old": "no head", "coordinates_difference": 0}})
}

/// The evidence of a pair with equal values: `n` keys of the graph, each decided equal, and both counts if they differ.
fn evidence(n: usize, counts: Option<[u64; 2]>) -> Value {
    let keys: Vec<Value> = (0..n).map(equal_key).collect();
    let mut e = json!({"keys": keys, "elements[0]/value": []});
    if let Some(c) = counts {
        e[HARMLESS] = json!(c);
    }
    e
}

impl Two {
    /// Fills the sample with the drawn pairs in their order, all equal (none if the graph sets differ).
    fn draw(&mut self) {
        let models = [self.models[0].as_bytes(), self.models[1].as_bytes()];
        let list = classes_of_a(&self.bound[0].plan).unwrap();
        let plan = self.bound[0].sha256["plan"].as_str();
        let matched = match_classes(&list, ORDER, models, 2, &|c| Ok(self.frozen[c].clone()), Some(plan));
        let drawn = matched.as_ref().map(|m| m.drawn(plan)).unwrap_or_default();
        // every drawn graph has its DOT on the final model, and no other graph has one
        if let Ok(m) = &matched {
            self.dots = drawn.iter().map(|p| (p.final_model.clone(), m.dot(&p.class, &p.final_model).unwrap().to_owned())).collect();
            assert!(self.dots.iter().all(|(id, d)| d.contains(id.as_str())));
            assert_eq!(m.classes.values().map(|c| c.dots.len()).sum::<usize>(), drawn.len());
        }
        self.sample.pairs_sha256 = sha(pairs_text(&drawn).as_bytes());
        let pair = |p: Pair| {
            let file = GraphFile::of(&p.class, &p.final_model, &self.dots[&p.final_model]);
            ComparedPair {
                class: p.class,
                a_record_sha256: Some(sha(p.a.as_bytes())),
                a: p.a,
                final_model: p.final_model,
                dot_sha256: file.sha256,
                dot_canonical_sha256: file.canonical_sha256,
                outcome: PairOutcome::Equal,
                evidence: evidence(1, None),
            }
        };
        self.sample.pairs = drawn.into_iter().map(pair).collect();
        self.sample.pairs.sort_by(|x, y| x.a.cmp(&y.a));
    }

    fn join(&self, decision: Option<&[u8]>) -> Result<Join, String> {
        self.join_with(decision, Some(self.ranks.as_bytes()), None)
    }

    /// With the rank table of campaign A and the list of its records.
    fn join_with(&self, decision: Option<&[u8]>, ranks_a: Option<&[u8]>, records: Option<RecordsOf>) -> Result<Join, String> {
        let of = |k: usize, rank_table| Contents { model: self.models[k].as_bytes(), rank_table, class_bases: self.bases[k].as_bytes() };
        let sample = serde_json::to_vec(&self.sample).unwrap();
        let class_verdict = serde_json::to_vec(&self.class_verdict).unwrap();
        let own = [sha(&class_verdict), sha(&sample), self.sample.tool_commit.clone(), self.sample.program_sha256.clone()];
        let [v, s, commit, program] = [0, 1, 2, 3].map(|n| self.accepted[n].as_ref().unwrap_or(&own[n]).as_str());
        let accepted = Accepted { class_verdict_b: v, sample: s, sample_tool_commit: commit, sample_program: program };
        let given = Statements { class_verdict_b: &class_verdict, sample: &sample, engine_decision: decision, accepted };
        let a = CampaignA { bound: &self.bound[0], contents: of(0, ranks_a), graphs: &|c| Ok(self.frozen[c].clone()), records };
        assemble(a, (&self.bound[1], of(1, Some(self.ranks.as_bytes()))), given, &"d".repeat(40), 2)
    }
}

#[test]
fn two_campaigns_that_split_one_order_are_joined() {
    let t = two(|d| {
        // a counterterm's coupling only, with its Laurent coefficient: campaign A does not use it
        let c = d["couplings"].as_array_mut().unwrap().iter_mut().find(|c| c["name"] == "GC_CT1_GG_T").unwrap();
        *c = serde_json::from_str(&c.to_string().replace("-5*", "-7*")).unwrap();
    });
    let j = t.join(None).unwrap();
    assert_eq!(Join::read(&serde_json::to_string(&j).unwrap()).unwrap(), j);
    // by hand. The quark's two loops: rainbow, crossed, a quark or a ghost loop in the gluon; one loop with the gluon's
    // counterterm. The gluon's: a quark or a ghost loop with one gluon on a line (two ways) or across it; at one loop no
    // line for a counterterm
    let counts = |g: &ClassCount| (g.class.clone(), g.a, g.final_model, g.matched, g.b);
    let want = [("Q_Qbar", 4, 1), ("G_G", 6, 0)].map(|(class, a, b)| (class.to_owned(), a, a, a, b));
    assert_eq!(j.graphs.iter().map(counts).collect::<Vec<_>>(), want);
    assert_eq!(j.rules["unused_differing"], json!(["CT1_GG"]));
    let used: Vec<&str> = j.rules["used"].as_array().unwrap().iter().map(|r| r.as_str().unwrap()).collect();
    assert!(used.contains(&"V_QQG") && !used.iter().any(|r| r.contains("CT1")), "{used:?}");
    assert_eq!(j.class_bases.keys().collect::<Vec<_>>(), ["G_G", "Q_Qbar"]);
    assert_eq!(j.sample.iter().map(|s| s.drawn).sum::<usize>(), t.sample.pairs.len());
    assert!(j.sample.iter().all(|s| s.drawn > 0 && s.equal_other_count == 0));
    assert_eq!((j.sample_other_counts.number, &j.sample_other_counts.list_sha256), (0, &sha(b"")));
}

/// A pair whose counter of harmless open contractions alone differs is accepted, and the proof names the number and
/// the list; a list that is not that of these pairs is refused.
#[test]
fn a_pair_with_another_count_is_accepted_and_named_in_the_proof() {
    let mut t = two(|_| {});
    t.sample.pairs[0].outcome = PairOutcome::EqualOtherCount;
    t.sample.pairs[0].evidence = evidence(1, Some([18, 17]));
    let p = t.sample.pairs[0].clone();
    let (class, a, final_model) = (p.class.clone(), p.a.clone(), p.final_model.clone());
    refused(t.join(None), JOIN_SAMPLE_OTHER_COUNTS, &[&p.a]);
    t.sample.other_counts = vec![OtherCount { class, a, final_model, harmless_a: 18, harmless_final: 17 }];
    let j = t.join(None).unwrap();
    let line = format!("{}\t{}\t{}\t18\t17\n", p.class, p.a, p.final_model);
    assert_eq!((j.sample_other_counts.number, &j.sample_other_counts.list_sha256), (1, &sha(line.as_bytes())));
    assert_eq!(other_counts_sha256(&t.sample.other_counts), sha(line.as_bytes()));
    for r in &j.sample {
        let here = usize::from(r.class == p.class);
        assert_eq!((r.equal, r.equal_zero, r.equal_other_count), (r.drawn - here, 0, here), "{}", r.class);
    }
    assert_eq!(Join::read(&serde_json::to_string(&j).unwrap()).unwrap(), j);
    let good = t.sample.clone();
    let plants: [(&dyn Fn(&mut SampleComparison), &str); 6] = [
        (&|s| s.pairs[0].outcome = PairOutcome::Equal, "the list has"),
        (&|s| s.other_counts.push(s.other_counts[0].clone()), "the list has"),
        (&|s| s.other_counts[0].a = s.other_counts[0].final_model.clone() + "x", "the list has"),
        (&|s| s.other_counts[0].class = "G".into(), "the list has"),
        (&|s| s.other_counts[0].final_model.push('x'), "the list has"),
        (&|s| s.other_counts[0].harmless_final = 18, "18 on both sides"),
    ];
    for (plant, about) in plants {
        t.sample = good.clone();
        plant(&mut t.sample);
        refused(t.join(None), JOIN_SAMPLE_OTHER_COUNTS, &[about]);
    }
    // the outcome does not cover a value that differs in another pair
    t.sample = good;
    t.sample.pairs[1].outcome = PairOutcome::Different;
    refused(t.join(None), JOIN_SAMPLE_DIFFERS, &[&t.sample.pairs[1].a]);
}

/// An accepted outcome is held against the evidence of its own pair, and the pairs stand in one order.
#[test]
fn an_outcome_that_its_evidence_contradicts_is_refused() {
    let mut t = two(|_| {});
    let p = t.sample.pairs[0].clone();
    t.sample.pairs[0].outcome = PairOutcome::EqualOtherCount;
    t.sample.pairs[0].evidence = evidence(0, Some([18, 17]));
    t.sample.other_counts = vec![OtherCount { class: p.class, a: p.a, final_model: p.final_model, harmless_a: 18, harmless_final: 17 }];
    t.sample.pairs[1].outcome = PairOutcome::EqualZero;
    t.sample.pairs[1].evidence = evidence(0, None);
    let j = t.join(None).unwrap();
    let sum = |of: fn(&SampleCount) -> usize| j.sample.iter().map(of).sum::<usize>();
    assert_eq!((sum(|r| r.equal_zero), sum(|r| r.equal_other_count)), (1, 1), "both without a key of the graph");
    let good = t.sample.clone();
    let different = json!([{"r": 0, "k": 1, "status": "different", "rule": "different", "in_new": true, "in_old": true}]);
    let no_keys = json!({"elements[0]/value": []});
    let mut refused_key = json!([reduced_key(1)]);
    refused_key[0]["exact_reduction"]["refused"] = json!("a head");
    let plants: [(&dyn Fn(&mut SampleComparison), &str, &str); 17] = [
        // the numbers of the list are those of the evidence, campaign A's first; no other pair has two
        (&|s| (s.other_counts[0].harmless_a, s.other_counts[0].harmless_final) = (17, 18), JOIN_SAMPLE_OTHER_COUNTS, "the evidence has"),
        (&|s| s.pairs[0].evidence = evidence(0, None), JOIN_SAMPLE_OTHER_COUNTS, "the evidence has None"),
        (&|s| s.pairs[0].evidence[HARMLESS] = json!(["18", "17"]), JOIN_SAMPLE_OTHER_COUNTS, "the evidence has"),
        (&|s| (s.pairs[0].outcome, s.other_counts) = (PairOutcome::EqualZero, vec![]), JOIN_SAMPLE_OTHER_COUNTS, "the list None"),
        (&|s| s.pairs[1].evidence[HARMLESS] = json!([18, 17]), JOIN_SAMPLE_OTHER_COUNTS, "the list None"),
        // every key is decided equal
        (&|s| s.pairs[0].evidence["keys"] = different.clone(), JOIN_SAMPLE_EVIDENCE, "has keys"),
        (&|s| s.pairs[1].evidence["elements[0]/value"] = different.clone(), JOIN_SAMPLE_EVIDENCE, "has elements[0]/value"),
        (&|s| s.pairs[0].evidence["keys"] = refused_key.clone(), JOIN_SAMPLE_EVIDENCE, "has keys"),
        (&|s| s.pairs[1].evidence["fields"] = json!("loops"), JOIN_SAMPLE_EVIDENCE, "has fields"),
        (&|s| s.pairs[1].evidence = json!(null), JOIN_SAMPLE_EVIDENCE, "is null"),
        (&|s| s.pairs[1].evidence = no_keys.clone(), JOIN_SAMPLE_EVIDENCE, "has no keys of the graph"),
        // zero is the outcome of a graph without a key, and of no other
        (&|s| s.pairs[1].evidence = evidence(1, None), JOIN_SAMPLE_EVIDENCE, "has 1 keys of the graph"),
        (&|s| s.pairs[1].outcome = PairOutcome::Equal, JOIN_SAMPLE_EVIDENCE, "has 0 keys of the graph"),
        // an accepted pair has a record of campaign A
        (&|s| s.pairs[1].a_record_sha256 = None, JOIN_SAMPLE_NOT_DRAWN, "campaign A's record is None"),
        (&|s| s.pairs[0].a_record_sha256 = Some("abc".into()), JOIN_SAMPLE_NOT_DRAWN, "campaign A's record is"),
        // the other order of all pairs, with the list in the same order; a graph twice
        (&|s| s.pairs.reverse(), JOIN_SAMPLE_NOT_DRAWN, "stands before a smaller one"),
        (&|s| s.pairs.insert(1, s.pairs[0].clone()), JOIN_SAMPLE_NOT_DRAWN, "compared twice"),
    ];
    for (plant, name, about) in plants {
        t.sample = good.clone();
        plant(&mut t.sample);
        refused(t.join(None), name, &[about]);
    }
    // two pairs with another count, both lists the other way round
    t.sample = good.clone();
    let q = t.sample.pairs[1].clone();
    t.sample.pairs[1].outcome = PairOutcome::EqualOtherCount;
    t.sample.pairs[1].evidence = evidence(1, Some([3, 5]));
    t.sample.other_counts.push(OtherCount { class: q.class, a: q.a, final_model: q.final_model, harmless_a: 3, harmless_final: 5 });
    assert_eq!(t.join(None).unwrap().sample_other_counts.number, 2);
    t.sample.pairs.reverse();
    t.sample.other_counts.reverse();
    refused(t.join(None), JOIN_SAMPLE_NOT_DRAWN, &["stands before a smaller one"]);
    // a pair that is not accepted may state both counts: it is refused by its outcome
    t.sample = good.clone();
    t.sample.pairs[1].outcome = PairOutcome::Different;
    t.sample.pairs[1].evidence = json!({"keys": different, HARMLESS: [18, 17]});
    refused(t.join(None), JOIN_SAMPLE_DIFFERS, &[&good.pairs[1].a]);
    // the digest of the record is written also when there is none
    let mut text = serde_json::to_value(&good).unwrap();
    assert!(serde_json::from_value::<SampleComparison>(text.clone()).is_ok());
    text["pairs"][0].as_object_mut().unwrap().remove("a_record_sha256").unwrap();
    assert!(serde_json::from_value::<SampleComparison>(text).unwrap_err().to_string().contains("a_record_sha256"));
}

/// The class verdict is of campaign B's run, and what it did not check stands in the proof.
#[test]
fn the_class_verdict_of_campaign_b_goes_into_the_proof() {
    let mut t = two(|_| {});
    let j = t.join(None).unwrap();
    assert_eq!((j.not_checked.len(), &j.inputs["class_verdict_b"]), (0, &sha(&serde_json::to_vec(&t.class_verdict).unwrap())));
    assert_eq!(j.inputs["sample_computation"], "2".repeat(64), "as the comparison states it");
    let good = t.class_verdict.clone();
    let of_run: [(&str, fn(&mut RunId) -> &mut String); 3] =
        [("verdict", |r| &mut r.gate_verdict_sha256), ("plan", |r| &mut r.plan_sha256), ("model", |r| &mut r.model_sha256)];
    for (name, digest) in of_run {
        *digest(&mut t.class_verdict.run) = "0".repeat(64);
        refused(t.join(None), JOIN_CLASS_VERDICT_OTHER, &[&format!("of the {name} 000")]);
        t.class_verdict.clone_from(&good);
    }
    // A run of a selection never stands for campaign B
    t.class_verdict.not_run.insert("W_W".into());
    refused(t.join(None), JOIN_CLASS_VERDICT_OTHER, &["trial run", "W_W"]);
    t.class_verdict.clone_from(&good);
    t.class_verdict.digests_computed.insert("G_G".into());
    refused(t.join(None), JOIN_CLASS_VERDICT_OTHER, &["trial run", "G_G"]);
    t.class_verdict.clone_from(&good);
    // a check is there or named as missing
    t.class_verdict.checks.remove("graph-check").unwrap();
    refused(t.join(None), RUN_CLASS_VERDICT_MALFORMED, &["of the checks it names"]);
    t.class_verdict.not_checked.insert("graph-check".into());
    let j = t.join(None).unwrap();
    assert_eq!(j.not_checked, BTreeSet::from(["graph-check".to_owned()]));
    assert_eq!(Join::read(&serde_json::to_string(&j).unwrap()).unwrap(), j);
}

/// The class verdict has judged exactly the classes of campaign B's plan, those without a graph too, and says of
/// each what the plan says.
#[test]
fn a_class_that_the_class_verdict_leaves_out_or_judged_otherwise_is_refused() {
    let mut t = two(|_| {});
    let good = t.class_verdict.clone();
    // the quark has a graph in campaign B, the gluon has none
    let with = good.classes["Q_Qbar"].clone();
    assert!(with.sum.is_some() && good.classes["G_G"].proof.is_some());
    let plants: [(&str, &dyn Fn(&mut Document), &str); 14] = [
        ("another class record than the gate's", &|d| {
            d.classes.get_mut("Q_Qbar").unwrap().sum.as_mut().unwrap().class_record_sha256 = "0".repeat(64);
        }, "the class record of Q_Qbar"),
        ("no class", &|d| d.classes.clear(), "G_G"),
        ("a class with graphs left out", &|d| drop(d.classes.remove("Q_Qbar").unwrap()), "Q_Qbar"),
        ("a class without a graph left out", &|d| drop(d.classes.remove("G_G").unwrap()), "G_G"),
        ("a class that the plan does not have", &|d| drop(d.classes.insert("W_W".into(), with.clone())), "W_W"),
        ("another ghost number", &|d| d.classes.get_mut("Q_Qbar").unwrap().ghost_number = 1, "Q_Qbar"),
        ("another ghost number without a graph", &|d| d.classes.get_mut("G_G").unwrap().ghost_number = 1, "G_G"),
        ("one graph more", &|d| *d.classes.get_mut("Q_Qbar").unwrap().graphs.get_mut(&1).unwrap() += 1, "Q_Qbar"),
        ("as many graphs with another number of loops", &|d| {
            let graphs = &mut d.classes.get_mut("Q_Qbar").unwrap().graphs;
            let n = graphs.remove(&1).unwrap();
            graphs.insert(2, n);
        }, "Q_Qbar"),
        ("another proof", &|d| d.classes.get_mut("G_G").unwrap().proof = Some(json!({"route": "another"})), "G_G"),
        ("another order", &|d| d.order = 3, "order"),
        ("another stage scope", &|d| d.stage_scope = "full".into(), "full"),
        ("another engine", &|d| d.run.engine_sha256 = "0".repeat(64), "engine"),
        ("another contraction", &|d| d.run.contraction_sha256 = "0".repeat(64), "contraction"),
    ];
    let mut accepted = Vec::new();
    for (name, plant, about) in plants {
        t.class_verdict.clone_from(&good);
        plant(&mut t.class_verdict);
        match t.join(None) {
            Ok(_) => accepted.push(name),
            Err(e) => assert!(e.starts_with(JOIN_CLASS_VERDICT_OTHER) && e.contains(about), "{name}: {e}"),
        }
    }
    assert!(accepted.is_empty(), "accepted: {accepted:?}");
    // the gate names no record of the class
    t.class_verdict.clone_from(&good);
    let record = t.bound[1].class_records.remove("Q_Qbar").unwrap();
    refused(t.join(None), JOIN_CLASS_VERDICT_OTHER, &["the class record of Q_Qbar", "None"]);
    t.bound[1].class_records.insert("Q_Qbar".into(), record);
    // a number of loops without a graph is no difference
    t.class_verdict.clone_from(&good);
    t.class_verdict.classes.get_mut("Q_Qbar").unwrap().graphs.insert(2, 0);
    assert_eq!(t.join(None).unwrap().graphs.len(), 2);
}

/// In every list of an accepted pair each key is decided equal by a rule that says so, at least one record has it, and
/// an exact reduction left no coordinate.
#[test]
fn a_key_that_contradicts_its_own_decision_is_refused_in_every_list() {
    let mut s = two(|_| {}).sample;
    let one_sided = json!({"r": 0, "k": 3, "status": "equal", "rule": "expanded_difference_zero", "in_new": true, "in_old": false});
    let list = json!([equal_key(0), reduced_key(1), one_sided]);
    s.pairs[0].evidence = json!({"keys": list, "elements[0]/value": list, "elements[1]/value/value_symbolic_colour": list});
    s.check().unwrap();
    let good = s.clone();
    let plants: [(&str, &dyn Fn(&mut Value)); 21] = [
        ("a coordinate of the difference is left", &|l| l[1]["exact_reduction"]["coordinates_difference"] = json!(1)),
        ("minus zero coordinates", &|l| l[1]["exact_reduction"]["coordinates_difference"] = json!(-0.0)),
        ("the number of coordinates as a text", &|l| l[1]["exact_reduction"]["coordinates_difference"] = json!("0")),
        ("no number of coordinates", &|l| drop(l[1]["exact_reduction"].as_object_mut().unwrap().remove("coordinates_difference").unwrap())),
        ("a reduction that refused", &|l| l[1]["exact_reduction"] = json!({"refused": "a head"})),
        ("a refusal beside the numbers", &|l| l[1]["exact_reduction"]["refused"] = json!("a head")),
        ("the rule of the reduction without one", &|l| drop(l[1].as_object_mut().unwrap().remove("exact_reduction").unwrap())),
        ("a reduction beside another rule", &|l| l[1]["rule"] = json!("equal_up_to_summed_labels")),
        ("the rule different", &|l| l[0]["rule"] = json!("different")),
        ("an unknown rule", &|l| l[0]["rule"] = json!("equal")),
        ("no rule", &|l| drop(l[0].as_object_mut().unwrap().remove("rule").unwrap())),
        ("no record has it", &|l| l[2]["in_new"] = json!(false)),
        ("a side that is not said", &|l| drop(l[0].as_object_mut().unwrap().remove("in_old").unwrap())),
        ("a side that is no truth value", &|l| l[2]["in_old"] = json!(0)),
        ("a key twice", &|l| l[2]["k"] = json!(1)),
        ("a key before a smaller one", &|l| l[0]["k"] = json!(2)),
        ("no coordinate r", &|l| drop(l[0].as_object_mut().unwrap().remove("r").unwrap())),
        ("a negative coordinate", &|l| l[0]["k"] = json!(-1)),
        ("a coordinate as a text", &|l| l[0]["k"] = json!("0")),
        ("the status different", &|l| l[0]["status"] = json!("different")),
        ("no status", &|l| drop(l[0].as_object_mut().unwrap().remove("status").unwrap())),
    ];
    let mut accepted = Vec::new();
    for at in ["keys", "elements[0]/value", "elements[1]/value/value_symbolic_colour"] {
        for (name, plant) in &plants {
            s.clone_from(&good);
            plant(&mut s.pairs[0].evidence[at]);
            match s.check() {
                Ok(()) => accepted.push(format!("{at}: {name}")),
                Err(e) => assert!(e.starts_with(JOIN_SAMPLE_EVIDENCE) && e.contains(at), "{at}: {name}: {e}"),
            }
        }
    }
    assert!(accepted.is_empty(), "accepted {} of {}: {accepted:#?}", accepted.len(), 3 * plants.len());
}

/// The gluon's two-point class has six graphs in campaign A and none in campaign B. Campaign B's plan proves that of
/// its own half, is written and read, and the two are joined.
#[test]
fn a_class_with_graphs_in_campaign_a_only_is_proved_empty_in_campaign_bs_plan() {
    let mut t = two(|_| {});
    let text = &t.models[1];
    let (scheme, model) = (Scheme::from_text(text).unwrap(), Arc::new(Model::from_json(text).unwrap()));
    let rules = feynkit_renorm::empty_groups::RuleSet::from_text(text).unwrap();
    let cycle = feynkit_renorm::one_loop_route::CycleRules::from_text(text).unwrap();
    let port = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    let ctx = ProofContext { port: &port, scheme: &scheme, rules: &rules, cycle: Some(&cycle) };
    let mut p = plan(ORDER, VertexCut::Counterterms, vec![class("G_G", "1", BTreeMap::new())]);
    p.header.model_sha256.clone_from(&scheme.model_sha256);
    let count = count_class(&model, &scheme, ORDER, &p.classes[0], VertexCut::Counterterms);
    decide(&mut p.classes[0], &p.header, Some(&count), None, &ctx);
    let back = Plan3::read_with_cut(&p.to_json().to_string()).unwrap();
    assert_eq!(back.verify_proofs(&ctx), Ok(1), "{:?}", back.classes[0].refusal);
    let of_b = t.bound[1].plan.classes.iter_mut().find(|c| c.id == "G_G").unwrap();
    of_b.clone_from(&back.classes[0]);
    // the class verdict states the proof of the plan, and this is now another one
    refused(t.join(None), JOIN_CLASS_VERDICT_OTHER, &["G_G", "proof"]);
    t.class_verdict.classes = judged(&t.bound[1].plan);
    let j = t.join(None).unwrap();
    let gluon = j.graphs.iter().find(|c| c.class == "G_G").unwrap();
    assert_eq!((gluon.a, gluon.matched, gluon.b), (6, 6, 0));
}

#[test]
fn one_planted_difference_of_each_kind_stops_the_join() {
    // (a) a coupling of a used rule; (b) a rule of a used graph under another name
    let t = two(|d| {
        let c = d["couplings"].as_array_mut().unwrap().iter_mut().find(|c| c["name"] == "GC_QQG").unwrap();
        c["expression"] = json!("77*GS");
    });
    refused(t.join(None), JOIN_RULE_DIFFERS, &["coupling GC_QQG", "V_QQG"]);
    let t = two(|d| *d = serde_json::from_str(&d.to_string().replace("\"V_GHOST\"", "\"V_OTHER\"")).unwrap());
    refused(t.join(None), JOIN_GRAPHS_DIFFER, &["only in campaign A", "only on the final model"]);

    let fresh = || two(|_| {});
    // (b) a graph that the frozen networks lack, with the plan's count and with a count that hides it
    let mut t = fresh();
    let gone = t.frozen["Q_Qbar"].graphs.first().unwrap().clone();
    t.frozen.get_mut("Q_Qbar").unwrap().graphs.remove(&gone);
    refused(t.join(None), JOIN_GRAPH_LIST_NOT_AS, &["Q_Qbar", "the plan counts"]);
    *t.bound[0].plan.classes[0].graphs.as_mut().unwrap().get_mut(&ORDER).unwrap() -= 1;
    refused(t.join(None), JOIN_GRAPH_LIST_NOT_AS, &["Q_Qbar", &gone]);
    // (c) one class in another basis
    let mut t = fresh();
    t.bases[1] = t.bases[1].replacen("3/4", "5/4", 1);
    refused(t.join(None), JOIN_CLASS_BASIS_DIFFERS, &["Q_Qbar"]);
    // a class without a line, where campaign B has a graph and where it has none
    let mut t = fresh();
    let lines: Vec<String> = t.bases[1].lines().map(str::to_owned).collect();
    t.bases[1].clone_from(&lines[1]);
    refused(t.join(None), JOIN_CLASS_BASIS_DIFFERS, &["Q_Qbar", "no line in campaign B"]);
    t.bases[1].clone_from(&lines[0]);
    assert_eq!(t.join(None).unwrap().class_bases.len(), 2);
    // (d), (e)
    let mut t = fresh();
    t.bound[1].run.settings.insert("row_form".into(), json!("another"));
    refused(t.join(None), JOIN_SETTINGS_DIFFER, &["row_form"]);
    let mut t = fresh();
    t.bound[1].run.engine = run('b').engine;
    refused(t.join(None), JOIN_ENGINE_DIFFERS, &["no decision"]);
    let decision = serde_json::to_vec(&EngineDecision {
        campaign_a: t.bound[0].run.engine.clone(),
        campaign_b: t.bound[1].run.engine.clone(),
        evidence: "e".into(),
    })
    .unwrap();
    // the class verdict states the engine of the run too
    refused(t.join(Some(&decision)), JOIN_CLASS_VERDICT_OTHER, &["the engine"]);
    t.class_verdict.run.engine_sha256 = "b".repeat(64);
    // the decision allows two engines, but the sample was made with the first one on both sides
    refused(t.join(Some(&decision)), JOIN_ENGINE_DIFFERS, &["the sample's records of the final model"]);
    t.sample.engine_final = "b".repeat(40);
    refused(t.join(Some(&decision)), JOIN_ENGINE_DIFFERS, &["the sample was computed by the program aaa"]);
    t.sample.engine_final_sha256 = "b".repeat(64);
    assert_eq!(t.join(Some(&decision)).unwrap().engine["decided"]["sha256"], json!(sha(&decision)));
}

#[test]
fn a_sample_that_is_not_the_drawn_one_stops_the_join() {
    let mut t = two(|_| {});
    let good = t.sample.clone();
    for outcome in [PairOutcome::Undecided, PairOutcome::Different] {
        t.sample.pairs[0].outcome = outcome;
        let name = if outcome == PairOutcome::Different { JOIN_SAMPLE_DIFFERS } else { JOIN_SAMPLE_UNDECIDED };
        refused(t.join(None), name, &[&good.pairs[0].a]);
    }
    let plants: [(&dyn Fn(&mut SampleComparison), &str); 5] = [
        (&|s| drop(s.pairs.pop()), "drawn and not compared"),
        (&|s| s.pairs[0].final_model = s.pairs[0].a.clone(), "the partner is"),
        (&|s| s.pairs.push(s.pairs[0].clone()), "stands before a smaller one"),
        (&|s| s.model_final_sha256 = "0".repeat(64), "another final model"),
        (&|s| s.format = "x".into(), "format"),
    ];
    for (plant, about) in plants {
        t.sample = good.clone();
        plant(&mut t.sample);
        refused(t.join(None), JOIN_SAMPLE_NOT_DRAWN, &[about]);
    }
}

/// A DOT with the names in its first list `num_interface` in the other order, as another process can write it.
fn other_order(dot: &str) -> String {
    const KEY: &str = "num_interface=\"";
    let at = dot.find(KEY).unwrap() + KEY.len();
    let end = at + dot[at..].find("]\"").unwrap() + 1;
    let mut names: Vec<String> = serde_json::from_str(&dot[at..end].replace("\\\"", "\"")).unwrap();
    assert!(names.len() > 1);
    names.reverse();
    format!("{}{}{}", &dot[..at], serde_json::to_string(&names).unwrap().replace('"', "\\\""), &dot[end..])
}

/// The graph files that the engine read are the graphs that the join generates, the sample was computed as the run was,
/// and the caller named the statements.
#[test]
fn a_sample_of_other_graph_files_or_not_the_accepted_one_stops_the_join() {
    let mut t = two(|_| {});
    let good = t.sample.clone();
    let p = good.pairs[0].clone();
    let dot = t.dots[&p.final_model].clone();
    let with = |t: &mut Two, dot: &str| {
        let file = GraphFile::of(&p.class, &p.final_model, dot);
        assert_ne!(file.sha256, p.dot_sha256);
        (t.sample.pairs[0].dot_sha256, t.sample.pairs[0].dot_canonical_sha256) = (file.sha256, file.canonical_sha256);
    };
    // another order of a list, as the generator of another process writes it
    with(&mut t, &other_order(&dot));
    assert_eq!(t.sample.pairs[0].dot_canonical_sha256, p.dot_canonical_sha256);
    t.join(None).unwrap();
    // another factor in the same graph, under its name; one more space; the graph of another name
    let other = &good.pairs[1].final_model;
    for (from, to) in [("GrassmannSign(", "GrassmannSign(-"), ("symmetry_factor=1", "symmetry_factor=2"), ("overall_factor", " overall_factor"), (p.final_model.as_str(), other.as_str())] {
        assert!(dot.contains(from), "{from}");
        with(&mut t, &dot.replacen(from, to, 1));
        refused(t.join(None), JOIN_SAMPLE_NOT_DRAWN, &["canonical digest", &p.final_model]);
    }
    let plants: [(&dyn Fn(&mut SampleComparison), &str, &str); 5] = [
        (&|s| s.pairs_sha256 = "4".repeat(64), JOIN_SAMPLE_NOT_DRAWN, "the draw is"),
        (&|s| s.settings_sha256 = "4".repeat(64), JOIN_SAMPLE_NOT_DRAWN, "the settings 444"),
        (&|s| s.engine_final_sha256 = "4".repeat(64), JOIN_ENGINE_DIFFERS, "the program 444"),
        (&|s| s.computation_sha256 = "none".into(), JOIN_SAMPLE_NOT_DRAWN, "computation_sha256"),
        (&|s| s.pairs[1].dot_sha256.clear(), JOIN_SAMPLE_NOT_DRAWN, "dot_sha256"),
    ];
    for (plant, name, about) in plants {
        t.sample.clone_from(&good);
        plant(&mut t.sample);
        refused(t.join(None), name, &[about]);
    }
    t.sample = good;
    for (n, about) in ["class verdict", "the sample comparison", "the commit of the comparing program", "the comparing program is"].into_iter().enumerate() {
        t.accepted = [None, None, None, None];
        // of nothing, and of other bytes
        for other in [String::new(), "4".repeat(if n == 2 { 40 } else { 64 })] {
            t.accepted[n] = Some(other);
            refused(t.join(None), JOIN_INPUT_NOT_BOUND, &[about, "accepted is"]);
        }
    }
    t.accepted = [None, None, None, None];
    t.join(None).unwrap();
}

/// A computation of two graphs in a folder: the inputs, and what the engine's calls leave.
struct Computed {
    dir: std::path::PathBuf,
    pairs: Vec<Pair>,
}

const ENGINE: &str = "5555555555555555555555555555555555555555";

impl Computed {
    /// `name`: of the test, so that each has a folder of its own.
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("campaign_join_{name}_{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let pair = |n: usize| Pair { class: "W_W".into(), a: format!("W_W-a{n}"), final_model: format!("W_W-f{}", 3 - n) };
        let c = Self { dir, pairs: vec![pair(1), pair(2)] };
        for name in ["model", "settings", "engine"] {
            c.write(name, name);
        }
        c.write("pairs", &pairs_text(&c.pairs));
        let mut table = String::new();
        for p in &c.pairs {
            let dot = format!("graph {}", p.final_model);
            c.write(&format!("drawn/W_W/{}.dot", p.final_model), &dot);
            table += &GraphFile::of("W_W", &p.final_model, &dot).line();
        }
        c.write("drawn/dots.tsv", &table);
        std::fs::create_dir(c.path("out")).unwrap();
        c
    }

    fn path(&self, name: &str) -> std::path::PathBuf {
        self.dir.join(name)
    }

    fn write(&self, name: &str, text: &str) {
        let path = self.path(name);
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(path, text).unwrap();
    }

    /// A finished run with the record of one graph.
    fn records(&self, folder: &str, graph: &str, engine: &str, more: &str) {
        let line = json!({"id": graph, "gammaloop_id": engine, "lorentz_scheme": "bmhv_direct", "more": more}).to_string() + "\n";
        let begin = json!({"event": "begin", "graphs": 1, "lorentz_scheme": "bmhv_direct", "resume": false});
        let end = json!({"event": "finished", "ok": 1, "failed": 0, "records_sha256": sha(line.as_bytes()), "records_bytes": line.len()});
        let name = format!("{folder}/records.jsonl");
        self.write(&name, &line);
        std::fs::write(journal_path(&self.path(&name)), format!("{begin}\n{end}\n")).unwrap();
    }

    /// What the calls leave: a code, and the records in the folder of the call and beside those of the others.
    fn calls(&self) {
        for p in &self.pairs {
            let g = &p.final_model;
            self.write(&format!("out/work/{g}/rc"), "0\n");
            for folder in ["work", "final"] {
                self.records(&format!("out/{folder}/{g}"), g, ENGINE, "");
            }
        }
    }

    fn with<T>(&self, f: impl FnOnce(&computation::Files) -> T) -> T {
        let [pairs, dots, model, settings, engine] = ["pairs", "drawn", "model", "settings", "engine"].map(|n| self.path(n));
        f(&computation::Files { pairs: &pairs, dots: &dots, model_final: &model, settings: &settings, engine: &engine, engine_commit: ENGINE })
    }

    fn begin(&self) -> Result<computation::Begun, String> {
        self.with(|f| computation::begin(f, &self.path("out")))
    }

    fn end(&self, begun: &computation::Begun) -> Result<Computation, String> {
        self.with(|f| computation::end(f, &self.path("out"), begun, &"d".repeat(40), &"e".repeat(64)))
    }
}

/// Makes a file or folder that the computation set read-only writable again.
fn writable(path: &std::path::Path) {
    use std::os::unix::fs::PermissionsExt;
    std::fs::set_permissions(path, std::fs::Permissions::from_mode(0o755)).unwrap();
}

impl Drop for Computed {
    fn drop(&mut self) {
        let dots = self.path("out/dots");
        if dots.exists() {
            writable(&dots);
            for e in std::fs::read_dir(&dots).into_iter().flatten().flatten() {
                writable(&e.path());
            }
        }
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

#[test]
fn the_document_of_a_computation_exists_only_for_whole_calls_on_unchanged_files() {
    let c = Computed::new("whole");
    let begun = c.begin().unwrap();
    // each call reads a file of its own, which nobody can write
    for p in &c.pairs {
        let g = &p.final_model;
        let dot = c.path(&format!("out/dots/{g}/{g}.dot"));
        assert_eq!(std::fs::read_to_string(&dot).unwrap(), format!("graph {g}"));
        assert!(std::fs::metadata(&dot).unwrap().permissions().readonly());
        assert_eq!(begun.dots[g], sha(format!("graph {g}").as_bytes()));
    }
    refused(c.begin(), JOIN_SAMPLE_NOT_COMPUTED, &["out/dots"]);
    // no call yet
    refused(c.end(&begun), JOIN_SAMPLE_NOT_COMPUTED, &["2 of 2 graphs", "left no code"]);
    c.calls();
    let good = c.end(&begun).unwrap();
    assert_eq!(good.graphs.iter().map(|g| g.graph.as_str()).collect::<Vec<_>>(), ["W_W-f1", "W_W-f2"]);
    let i = &good.inputs;
    assert_eq!((&i.engine_sha256, &i.settings_sha256, &i.model_final_sha256), (&sha(b"engine"), &sha(b"settings"), &sha(b"model")));
    assert_eq!((i.pairs_sha256.as_str(), i.engine_commit.as_str()), (&*sha(pairs_text(&c.pairs).as_bytes()), ENGINE));
    let g = &good.graphs[0];
    assert_eq!((g.return_code, &g.dot_sha256_before, &g.dot_sha256_after), (0, &begun.dots["W_W-f1"], &begun.dots["W_W-f1"]));
    let records = std::fs::read(c.path("out/final").join(&g.records)).unwrap();
    assert_eq!(g.records_sha256, sha(&records));
    let text = serde_json::to_vec(&good).unwrap();
    assert_eq!(Computation::read(&text).unwrap(), good);

    // a file that is another one after the last call
    for name in ["pairs", "model", "settings", "engine"] {
        let text = std::fs::read_to_string(c.path(name)).unwrap();
        let other = if name == "pairs" { text.replace("-a1", "-a9") } else { text.clone() + " " };
        c.write(name, &other);
        refused(c.end(&begun), JOIN_SAMPLE_NOT_COMPUTED, &["before the first call they were"]);
        c.write(name, &text);
    }
    c.write("drawn/W_W/W_W-f1.dot", "graph  W_W-f1");
    refused(c.end(&begun), JOIN_SAMPLE_NOT_COMPUTED, &["W_W-f1.dot", "dots.tsv has"]);
    c.write("drawn/W_W/W_W-f1.dot", "graph W_W-f1");
    // the file that the call reads
    let own = c.path("out/dots/W_W-f1/W_W-f1.dot");
    writable(&own);
    std::fs::write(&own, "graph  W_W-f1").unwrap();
    refused(c.end(&begun), JOIN_SAMPLE_NOT_COMPUTED, &["1 of 2 graphs", "W_W-f1: its file has the sha256"]);
    std::fs::write(&own, "graph W_W-f1").unwrap();
    assert_eq!(c.end(&begun).unwrap(), good);

    // what the call left
    for (code, about) in [("", "left no code"), ("no end\n", "left no code"), ("1\n", "ended with 1"), ("-9\n", "ended with -9")] {
        c.write("out/work/W_W-f2/rc", code);
        refused(c.end(&begun), JOIN_SAMPLE_NOT_COMPUTED, &["1 of 2 graphs", "W_W-f2", about]);
    }
    c.write("out/work/W_W-f2/rc", "0\n");
    // earlier calls stand there with their codes; one without a code is not a 0
    c.write("out/work/W_W-f2.try_1/rc", "137\n");
    c.write("out/work/W_W-f2.try_2/engine.log", "");
    let earlier = |return_code| EarlierCall { return_code, finished: false, records_used: false };
    let again = c.end(&begun).unwrap();
    assert_eq!(again.graphs[1].earlier_calls, [earlier(Some(137)), earlier(None)]);
    assert_eq!(Computation::read(&serde_json::to_vec(&again).unwrap()).unwrap(), again);
    // one that ended with 0 without the digest of its records, then with it: whose records count is not known
    c.write("out/work/W_W-f2.try_2/rc", "0\n");
    assert_eq!(c.end(&begun).unwrap().graphs[1].earlier_calls, [earlier(Some(137)), earlier(Some(0))]);
    c.records("out/work/W_W-f2.try_2", "W_W-f2", ENGINE, "");
    refused(c.end(&begun), JOIN_SAMPLE_NOT_COMPUTED, &["1 of 2 graphs", "W_W-f2: it is claimed by two calls: try 2"]);
    // it finished them and did not end with 0
    c.write("out/work/W_W-f2.try_2/rc", "1\n");
    assert_eq!(c.end(&begun).unwrap().graphs[1].earlier_calls[1], EarlierCall { finished: true, ..earlier(Some(1)) });
    // the step was interrupted after the call that counts
    assert_eq!(again.graphs.iter().map(|g| g.taken_over).collect::<Vec<_>>(), [false, false]);
    c.write("out/work/W_W-f2/taken_over", "");
    assert_eq!(c.end(&begun).unwrap().graphs.iter().map(|g| g.taken_over).collect::<Vec<_>>(), [false, true]);
    let folders = ["out/work/W_W-f2", "out/final/W_W-f2"];
    for (engine, graph, more, about) in [("e", "W_W-f2", "", "by the engine"), (ENGINE, "W_W-f1", "", "a record of"), (ENGINE, "W_W-f2", "x", "the file to compare is")] {
        c.records(folders[1], graph, engine, more);
        refused(c.end(&begun), JOIN_SAMPLE_NOT_COMPUTED, &["1 of 2 graphs", about]);
    }
    c.records(folders[1], "W_W-f2", ENGINE, "");
    for folder in folders {
        let journal = journal_path(&c.path(folder).join("records.jsonl"));
        let text = std::fs::read_to_string(&journal).unwrap();
        std::fs::write(&journal, text.lines().next().unwrap().to_owned() + "\n").unwrap();
        refused(c.end(&begun), JOIN_SAMPLE_NOT_COMPUTED, &["1 of 2 graphs", "DirectRunNotFinished"]);
        std::fs::write(&journal, text).unwrap();
    }
    assert_eq!(c.end(&begun).unwrap().graphs[0], good.graphs[0]);

    // a document that does not say of every graph what it exists for
    let plants: [&dyn Fn(&mut Value); 17] = [
        &|d| d["graphs"][0]["earlier_calls"] = json!([{"return_code": 0, "finished": true, "records_used": false}]),
        &|d| d["graphs"][0]["earlier_calls"] = json!([{"return_code": 137, "finished": false, "records_used": true}]),
        &|d| d["graphs"][0]["earlier_calls"] = json!([{"return_code": 137, "finished": false}]),
        &|d| d["graphs"][0]["earlier_calls"] = json!([{"finished": false, "records_used": false}]),
        &|d| d["graphs"][0]["earlier_calls"] = json!([{"return_code": 0, "records_used": false}]),
        &|d| drop(d["graphs"][0].as_object_mut().unwrap().remove("taken_over").unwrap()),
        &|d| drop(d["graphs"][0].as_object_mut().unwrap().remove("earlier_calls").unwrap()),
        &|d| d["graphs"][0]["records"] = d["graphs"][1]["records"].clone(),
        &|d| d["format"] = json!("gamma5-join-sample-computation/0"),
        &|d| d["graphs"] = json!([]),
        &|d| d["graphs"].as_array_mut().unwrap().reverse(),
        &|d| d["graphs"][1] = d["graphs"][0].clone(),
        &|d| d["graphs"][0]["return_code"] = json!(1),
        &|d| drop(d["graphs"][0].as_object_mut().unwrap().remove("return_code").unwrap()),
        &|d| d["graphs"][0]["dot_sha256_after"] = json!("0".repeat(64)),
        &|d| d["graphs"][0]["records_sha256"] = json!(""),
        &|d| d["inputs"]["engine_commit"] = json!("98fccb306"),
    ];
    for plant in plants {
        let mut d = serde_json::to_value(&good).unwrap();
        plant(&mut d);
        refused(Computation::read(d.to_string().as_bytes()), JOIN_SAMPLE_NOT_COMPUTED, &[]);
    }
}

#[test]
fn the_list_of_the_pairs_and_the_table_of_the_graph_files_are_of_the_same_graphs() {
    let c = Computed::new("lists");
    assert_eq!(read_pairs(&pairs_text(&c.pairs)).unwrap(), c.pairs);
    let good = pairs_text(&c.pairs);
    for (bad, about) in [
        (String::new(), "no pair"),
        ("one column\n".into(), "class, ID, ID"),
        (good.clone() + "W_W\tW_W-a1\tW_W-f9\n", "W_W-a1 is drawn twice"),
        (good.clone() + "W_W\tW_W-a9\tW_W-f1\n", "W_W-f1 is drawn twice"),
    ] {
        refused(read_pairs(&bad), JOIN_SAMPLE_NOT_COMPUTED, &[about]);
    }
    let files = |pairs: &[Pair]| graph_files(&c.path("drawn"), pairs, &mut |_, _| Ok(()));
    let table = std::fs::read_to_string(c.path("drawn/dots.tsv")).unwrap();
    let (sha256, rows) = files(&c.pairs).unwrap();
    assert_eq!((sha256, rows.iter().map(GraphFile::line).collect::<String>()), (sha(table.as_bytes()), table.clone()));
    // a graph less, a graph more, the other order, a cut last line, another canonical digest
    refused(files(&c.pairs[..1]), JOIN_SAMPLE_NOT_COMPUTED, &["not drawn"]);
    let more = Pair { class: "W_W".into(), a: "W_W-a9".into(), final_model: "W_W-f9".into() };
    refused(files(&[&c.pairs[..], &[more]].concat()), JOIN_SAMPLE_NOT_COMPUTED, &["W_W-f9.dot"]);
    refused(files(&[c.pairs[1].clone(), c.pairs[0].clone()]), JOIN_SAMPLE_NOT_COMPUTED, &["dots.tsv has"]);
    let first = table.lines().next().unwrap();
    let canonical = first.rsplit('\t').next().unwrap();
    for bad in [table.trim_end().to_owned(), table.replacen(canonical, &"0".repeat(64), 2), String::new()] {
        assert_ne!(bad, table);
        c.write("drawn/dots.tsv", &bad);
        refused(files(&c.pairs), JOIN_SAMPLE_NOT_COMPUTED, &["dots.tsv has"]);
    }
}

/// A campaign of packs: no rank table of its own, and the compared records are those that its files list.
#[test]
fn the_sample_of_a_campaign_with_a_list_of_records_is_of_these_records() {
    let mut t = two(|_| {});
    t.bound[0].sha256.insert("rank_table", NOT_AN_INPUT.into());
    let of = |digest: fn(&str) -> String| move |_: &str, graphs: &BTreeSet<String>| Ok(graphs.iter().map(|g| (g.clone(), digest(g))).collect());
    let j = t.join_with(None, None, Some(&of(|g| sha(g.as_bytes())))).unwrap();
    assert_eq!((j.inputs["rank_table_a"].as_str(), &j.rules["without_rank_row"]), (NOT_AN_INPUT, &json!(null)));
    refused(t.join_with(None, None, Some(&of(|_| sha(b"another")))), JOIN_SAMPLE_NOT_DRAWN, &["campaign A holds"]);
    let first = t.sample.pairs[0].a.clone();
    t.sample.pairs[0].a_record_sha256 = None;
    refused(t.join_with(None, None, Some(&of(|g| sha(g.as_bytes())))), JOIN_SAMPLE_NOT_DRAWN, &[&first, "None"]);
    // The list does not hold that record either
    let without = |c: &str, graphs: &BTreeSet<String>| -> Result<BTreeMap<String, String>, String> {
        let mut all: BTreeMap<String, String> = of(|g| sha(g.as_bytes()))(c, graphs)?;
        all.remove(&first);
        Ok(all)
    };
    refused(t.join_with(None, None, Some(&without)), JOIN_SAMPLE_NOT_DRAWN, &[&first, "None"]);
}

#[test]
fn plans_that_do_not_split_one_order_are_refused() {
    let plants: [(&dyn Fn(&mut Two), &str); 8] = [
        (&|t| t.bound.swap(0, 1), "campaign A is a plan with min_vertex_loop_order 1"),
        (&|t| t.bound[1].plan.header.vertex_cut = VertexCut::Uncut, "campaign B is a plan with no vertex cut"),
        (&|t| drop(t.bound[1].plan.classes.pop()), "G_G"),
        (&|t| t.bound[1].plan.classes[0].stage = Some("2a".into()), "Q_Qbar"),
        (&|t| t.bound[1].plan.classes[0].legs.swap(0, 1), "Q_Qbar"),
        (&|t| t.bound[1].plan.classes[0].status = Some(ClassStatus::Refused), "refused or not counted"),
        (&|t| t.bound[0].plan.classes[0].status = None, "not complete"),
        (&|t| t.bound[1].plan.header.order = 3, "orders"),
    ];
    for (plant, about) in plants {
        let mut t = two(|_| {});
        plant(&mut t);
        refused(t.join(None), JOIN_CLASSES_DIFFER, &[about]);
    }
    // a class outside the stage scope is in neither campaign, whatever one plan says of it
    let mut t = two(|_| {});
    let mut other = class("G_G_G", "5", BTreeMap::new());
    (other.graphs, other.status) = (None, None);
    t.bound[0].plan.classes.push(other);
    assert_eq!(t.join(None).unwrap().graphs.len(), 2);
}

#[test]
fn frozen_networks_are_read_line_by_line() {
    let line = |class: &str, graph: &str, rules: &[&str]| {
        let occurrences: Vec<Value> = (0..).zip(rules).map(|(v, r)| json!({"vertex": v, "rule": r})).collect();
        json!({"class": class, "graph": graph, "loops": 3, "labels": [], "occurrences": occurrences}).to_string() + "\n"
    };
    // two decorations of one graph, a blank line, another graph
    let text = line("W_W", "g1", &["a", "b"]) + line("W_W", "g1", &["a", "c"]).as_str() + "\n" + line("W_W", "g2", &["a"]).as_str();
    let f = FrozenClass::read("W_W", text.as_bytes()).unwrap();
    let set = |x: &[&str]| x.iter().map(|s| (*s).to_owned()).collect::<BTreeSet<_>>();
    assert_eq!(f, FrozenClass { graphs: set(&["g1", "g2"]), rules: set(&["a", "b", "c"]) });
    for (bad, about) in [
        (line("B_B", "g3", &["a"]), "of the class B_B"),
        (line("W_W", "g3", &[]), "0 vertices"),
        ("{\"class\": \"W_W\"}\n".to_owned(), "graph"),
        (text[..40].to_owned(), "line 5"),
    ] {
        refused(FrozenClass::read("W_W", (text.clone() + bad.as_str()).as_bytes()), JOIN_GRAPH_LIST_NOT_AS, &[about, "line 5"]);
    }
}
