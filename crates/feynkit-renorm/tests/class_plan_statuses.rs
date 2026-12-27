//! The plan `/3` (its decision of the class status, its strict reader), the dropped classes in their two cases,
//! the class-list equality and the route "zero by structure". Every test has its PLANTED control, named
//! `planted_*` in the test and shown to fire.

use std::collections::BTreeMap;

use feynkit_renorm::class_proofs::{
    DropCase, class_list_equality, classify, dropped_classes, grading_route, planted_rule,
};
use feynkit_renorm::classes::candidate_classes;
use feynkit_renorm::empty_groups::RuleSet;
use feynkit_renorm::group_graphs::{Bookkeeping, ParticleInfo, Role, RuleInfo, Scheme};
use feynkit_renorm::group_plan::GroupCount;
use feynkit_renorm::group_plan::vertex_cut::whole_order_plan;
use feynkit_renorm::group_plan::plan3::{
    ClassStatus, Plan3, Plan3Class, Plan3Header, PlanLeg, ProofContext, decide, structure_route,
};
use feynkit_renorm::networks::formats::{
    ClassBasisLine, ClassCounts, ClassLeg, ClassRefusal, SlotInfo,
};
use feynkit_renorm::spec::Model;
use serde_json::{Value, json};

fn v(x: &[&str]) -> Vec<String> {
    x.iter().map(|s| (*s).to_owned()).collect()
}

fn sm() -> Model {
    Model::builtin("sm_one_family").expect("the port model")
}

// ------------------------------------------------------------------------------------------ dropped classes

#[test]
fn dropped_classes_partition_the_candidates_and_b_w_is_case_i() {
    let model = sm();
    for ghost in [0, 1] {
        let kept = feynkit_renorm::orders::model_fit_classes(&model, ghost).unwrap();
        let (dropped, candidates) = dropped_classes(&model, ghost).unwrap();
        assert_eq!(candidates, candidate_classes(&model, ghost).unwrap().len());
        assert_eq!(
            kept.len() + dropped.len(),
            candidates,
            "kept + dropped = candidates (ghost {ghost})"
        );
        for d in &dropped {
            assert!(!kept.contains(&d.fields));
            if d.case == DropCase::JointCount {
                assert!(d.invariants.iter().all(|(_, n)| *n > 0));
                assert!(d.full_dirac.as_ref().unwrap().iter().all(|x| *x == 0));
                assert!(
                    d.split
                        .as_ref()
                        .unwrap()
                        .iter()
                        .all(|(_, c)| c.iter().all(|(a, b)| a + b == 0))
                );
            }
        }
    }
    let (dropped, _) = dropped_classes(&model, 0).unwrap();
    let bw = dropped
        .iter()
        .find(|d| sorted(&d.fields) == v(&["B", "W"]))
        .expect("B W is dropped");
    assert_eq!(bw.case, DropCase::NonAbelianNoInvariant);
    assert_eq!(bw.zero_factors(), v(&["W"]));
}

fn sorted(x: &[String]) -> Vec<String> {
    let mut s = x.to_vec();
    s.sort();
    s
}

#[test]
fn planted_a_kept_class_classified_as_dropped_is_refused() {
    // kept classes (non-zero joint count): classifying one as dropped must be refused by name
    let model = sm();
    for (ghost, fields) in [(0, v(&["W", "W"])), (1, v(&["W", "gh_W"]))] {
        let (cand, dim) = candidate_classes(&model, ghost)
            .unwrap()
            .into_iter()
            .find(|(c, _)| sorted(c) == sorted(&fields))
            .expect("a candidate");
        assert!(
            feynkit_renorm::orders::model_fit_classes(&model, ghost)
                .unwrap()
                .contains(&cand),
            "{cand:?} is kept"
        );
        let e = classify(&model, ghost, &cand, dim).unwrap_err();
        assert!(e.contains("inconsistent_with_enumeration"), "{e}");
    }
}

// ------------------------------------------------------------------------------------------ class-list equality

fn component_model() -> String {
    let p = |n: &str, a: &str, pdg: i64, m: &str| json!({"name": n, "antiname": a, "pdg_code": pdg, "multiplet": {"name": m, "components": {}}});
    let rm = |f: &str| json!({"field": f});
    json!({
        "particles": [p("W1", "W1", 1, "W"), p("W2", "W2", 2, "W"), p("H1", "H1~", 3, "H"), p("H1~", "H1", -3, "Hdag")],
        "extensions": {"hepkit_renorm": {"reverse_map": {"particles": {
            "W1": rm("W"), "W2": rm("W"), "H1": rm("H"), "H1~": rm("Hdag")}}}},
    })
    .to_string()
}

fn component_plan(model_text: &str) -> Value {
    let leg = |f: &str, p: &str| json!({"field": f, "particle": p});
    json!({
        "format": "gamma5-twoloop-plan/2",
        "model": {"sha256": feynkit_renorm::group_graphs::sha256_hex(model_text.as_bytes())},
        "groups": [
            {"id": "W_W__W1_W1", "class_id": "W W", "ghost_number": 0, "legs": [leg("W", "W1"), leg("W", "W1")]},
            {"id": "W_W__W1_W2", "class_id": "W W", "ghost_number": 0, "legs": [leg("W", "W1"), leg("W", "W2")]},
            {"id": "H_Hdag__H1_H1~", "class_id": "H Hdag", "ghost_number": 0, "legs": [leg("H", "H1"), leg("Hdag", "H1~")]},
            {"id": "gh_G_src_gh_B__", "class_id": "gh_G src_gh_B", "ghost_number": 1, "legs": []},
        ],
    })
}

#[test]
fn the_class_list_equality_holds_and_planted_a_missing_class_fails_it() {
    let text = component_model();
    let plan = component_plan(&text);
    let full = vec![
        (0, v(&["W", "W"])),
        (0, v(&["H", "Hdag"])),
        (1, v(&["gh_G", "src_gh_B"])),
    ];
    let r = class_list_equality(&full, "test", &plan, &text).unwrap();
    assert_eq!(r["equal"], true);
    assert_eq!(r["multiplet_classes"], 3);
    // PLANTED: one class removed from the multiplet list
    let e = class_list_equality(&full[..2], "test", &plan, &text).unwrap_err();
    assert!(e.contains("FAILS") && e.contains("g1 gh_G src_gh_B"), "{e}");
    // PLANTED: a class only on the multiplet side
    let mut more = full.clone();
    more.push((0, v(&["B", "W"])));
    let e = class_list_equality(&more, "test", &plan, &text).unwrap_err();
    assert!(e.contains("g0 B W"), "{e}");
    // PLANTED: a group whose tuple collapses onto another class
    let mut bad = plan.clone();
    bad["groups"][2]["legs"][1]["particle"] = json!("H1");
    let e = class_list_equality(&full, "test", &bad, &text).unwrap_err();
    assert!(e.contains("collapses onto"), "{e}");
    // PLANTED: the plan of another model
    let e = class_list_equality(&full, "test", &plan, &(text.clone() + " ")).unwrap_err();
    assert!(e.contains("was made with the model"), "{e}");
}

// ------------------------------------------------------------------------------------------ proofs and the decision

fn info(role: Role) -> RuleInfo {
    RuleInfo {
        role,
        loop_order: 0,
        operator: "S0".into(),
        bookkeeping: Bookkeeping::Plain,
    }
}

/// A small multiplet model: G, gh_G (+ antighost), gh_B (+ antighost, NO interaction), src_B (a source that
/// sits only in a rule with gh_B); rules G G G, G gh_G~ gh_G, src_B gh_B.
fn toy() -> (Scheme, RuleSet) {
    let mut particles = BTreeMap::new();
    let mut add = |n: &str, a: &str, pdg: i64, ghost: i64, f: &str| {
        particles.insert(
            n.to_owned(),
            ParticleInfo {
                pdg,
                antiname: a.to_owned(),
                ghost,
                field: Some(f.to_owned()),
            },
        );
    };
    add("G", "G", 1, 0, "G");
    add("gh_G", "gh_G~", 2, 1, "gh_G");
    add("gh_G~", "gh_G", -2, -1, "agh_G");
    add("gh_B", "gh_B~", 3, 1, "gh_B");
    add("gh_B~", "gh_B", -3, -1, "agh_B");
    add("src_B", "src_B", 4, -1, "src_B");
    let rules_list = [
        ("S0_G_G_G", v(&["G", "G", "G"])),
        ("S0_G_gh", v(&["G", "gh_G~", "gh_G"])),
        ("Src_B", v(&["src_B", "gh_B"])),
    ];
    let scheme = Scheme {
        model_sha256: "toy".into(),
        rules: rules_list
            .iter()
            .map(|(n, _)| {
                (
                    (*n).to_owned(),
                    info(if *n == "Src_B" {
                        Role::Source
                    } else {
                        Role::Tree
                    }),
                )
            })
            .collect(),
        particles: particles.clone(),
        has_reverse_map: true,
        labels: None,
        label_rewrite_off: false,
    };
    let rules = RuleSet {
        rules: rules_list
            .iter()
            .map(|(n, p)| ((*n).to_owned(), p.clone()))
            .collect(),
        propagates: particles
            .keys()
            .map(|p| (p.clone(), p != "src_B"))
            .collect(),
        anti: particles
            .iter()
            .map(|(n, i)| (n.clone(), i.antiname.clone()))
            .collect(),
        pdg: particles.iter().map(|(n, i)| (n.clone(), i.pdg)).collect(),
    };
    (scheme, rules)
}

fn class(fields: &[&str], particles: &[&str], ghost: i32) -> Plan3Class {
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
                    space: format!("{f}.A"),
                    group: Some("G".into()),
                    rep: Some("A".into()),
                }],
            })
            .collect(),
        graphs: None,
        basis: None,
        status: None,
        proof: None,
        refusal: None,
        before: None,
    }
}

fn header() -> Plan3Header {
    Plan3Header {
        generated_utc: "2026-12-05T00:00:00Z".into(),
        order: 2,
        model_name: "toy".into(),
        model_sha256: "toy".into(),
        model_fingerprint: "toy".into(),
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

fn counted(one: usize, two: usize) -> GroupCount {
    GroupCount::Counted {
        per_loops: BTreeMap::from([(1, one), (2, two)]),
        seconds: 0.0,
    }
}

fn line(c: &Plan3Class, status: &str, graphs: u64) -> ClassBasisLine {
    ClassBasisLine {
        class: c.id.clone(),
        legs: c
            .legs
            .iter()
            .map(|l| ClassLeg {
                leg: l.leg,
                particle: l.field.clone(),
                state: "incoming".into(),
                external_index: l.leg - 1,
                slots: l.slots.clone(),
                graph: None,
                record: None,
            })
            .collect(),
        model_fingerprint: "toy".into(),
        model_file_sha256: "toy".into(),
        index_model_sha256: "im".into(),
        concrete_model: None,
        conventions: json!({}),
        heads: json!({}),
        networks_only: false,
        status: status.into(),
        refusal: (status == "refused").then(|| ClassRefusal {
            name: "basis_incomplete".into(),
            graph: None,
            labels: None,
            detail: "planted".into(),
        }),
        counts: ClassCounts {
            graphs,
            decorations: graphs,
            computed_zero_decorations: None,
            computed_zero_graphs: None,
        },
        basis: None,
    }
}

#[test]
fn a_class_without_graph_is_proved_by_route_1_and_planted_a_rule_giving_it_a_graph_removes_the_proof()
 {
    let (scheme, rules) = toy();
    let port = sm();
    let ctx = ProofContext {
        port: &port,
        scheme: &scheme,
        rules: &rules,
        cycle: None,
    };
    let h = header();
    let mut c = class(&["gh_B", "src_B"], &["gh_B", "src_B"], 0);
    let l = line(&c, "no_graphs", 0);
    decide(&mut c, &h, Some(&counted(0, 0)), Some(Some(&l)), &ctx);
    assert_eq!(c.status, Some(ClassStatus::ProvedEmpty), "{:?}", c.refusal);
    let route = c.proof.as_ref().unwrap()["route"]
        .as_str()
        .unwrap()
        .to_owned();
    assert!(route == "no-vertex" || route == "no-loop-vertex", "{route}");
    // PLANTED: a tadpole rule (gh_B src_B G G) gives the class a one-loop graph: the proof must go
    let (s2, r2, name) = planted_rule(&scheme, &rules, 2, &c).unwrap();
    let planted = ProofContext {
        port: &port,
        scheme: &s2,
        rules: &r2,
        cycle: None,
    };
    let mut c2 = class(&["gh_B", "src_B"], &["gh_B", "src_B"], 0);
    decide(&mut c2, &h, Some(&counted(0, 0)), Some(Some(&l)), &planted);
    assert_eq!(
        c2.status,
        Some(ClassStatus::Refused),
        "{name}: {:?}",
        c2.proof
    );
    assert_eq!(c2.refusal.as_ref().unwrap().name, "undecided_empty");
}

#[test]
fn the_status_follows_the_counts_and_the_class_bases_and_planted_disagreements_are_refused_by_name()
{
    let (scheme, rules) = toy();
    let port = sm();
    let ctx = ProofContext {
        port: &port,
        scheme: &scheme,
        rules: &rules,
        cycle: None,
    };
    let h = header();
    let base = class(&["G", "G"], &["G", "G"], 0);
    let mut c = base.clone();
    decide(
        &mut c,
        &h,
        Some(&counted(2, 7)),
        Some(Some(&line(&base, "generated", 9))),
        &ctx,
    );
    assert_eq!(c.status, Some(ClassStatus::Generated));
    let mut c = base.clone();
    decide(&mut c, &h, None, None, &ctx);
    assert_eq!(c.status, None, "no count: pending");
    let mut c = base.clone();
    decide(&mut c, &h, Some(&counted(2, 7)), None, &ctx);
    assert_eq!(c.status, None, "no class bases read: pending");
    let planted = |l: Option<Option<&ClassBasisLine>>, count: GroupCount, name: &str| {
        let mut c = base.clone();
        decide(&mut c, &h, Some(&count), l, &ctx);
        assert_eq!(c.status, Some(ClassStatus::Refused), "{name}");
        assert_eq!(c.refusal.as_ref().unwrap().name, name);
    };
    planted(
        Some(Some(&line(&base, "generated", 8))),
        counted(2, 7),
        "class_basis_disagrees",
    );
    planted(
        Some(Some(&line(&base, "no_graphs", 0))),
        counted(2, 7),
        "class_basis_disagrees",
    );
    planted(
        Some(Some(&line(&base, "refused", 0))),
        counted(2, 7),
        "class_basis_refused",
    );
    planted(Some(None), counted(2, 7), "class_basis_missing");
    let mut foreign = line(&base, "generated", 9);
    foreign.index_model_sha256 = "another".into();
    planted(Some(Some(&foreign)), counted(2, 7), "class_basis_foreign");
    let mut slots = line(&base, "generated", 9);
    slots.legs[1].slots[0].rep = Some("F".into());
    planted(Some(Some(&slots)), counted(2, 7), "class_basis_disagrees");
    planted(
        None,
        GroupCount::Error {
            message: "x".into(),
            seconds: 0.0,
        },
        "generator",
    );
    // G G with no graph: G has a loop vertex and no charge forbids the class: undecided, refused
    planted(None, counted(0, 0), "undecided_empty");

    // a class that the class bases refuse is not proved empty, though its proof exists
    let base = class(&["gh_B", "src_B"], &["gh_B", "src_B"], 0);
    let status = |l: &ClassBasisLine| {
        let mut c = base.clone();
        decide(&mut c, &h, Some(&counted(0, 0)), Some(Some(l)), &ctx);
        (c.status, c.proof.is_some(), c.refusal.map(|r| r.name))
    };
    assert_eq!(status(&line(&base, "no_graphs", 0)), (Some(ClassStatus::ProvedEmpty), true, None));
    assert_eq!(status(&line(&base, "refused", 0)), (Some(ClassStatus::Refused), false, Some("class_basis_refused".into())));
}

#[test]
fn zero_by_structure_holds_for_src_gh_b_and_planted_a_rule_carrying_the_source_loses_it() {
    let (scheme, rules) = toy();
    let port = sm();
    let ctx = ProofContext {
        port: &port,
        scheme: &scheme,
        rules: &rules,
        cycle: None,
    };
    let fields = v(&["gh_G", "gh_G", "gh_G", "src_gh_B"]);
    let p = structure_route(&ctx, &fields).unwrap();
    assert_eq!(p["route"], "zero-by-structure");
    let mut c = class(&["gh_G", "gh_G", "gh_G", "src_gh_B"], &[], 1);
    c.legs.clear();
    c.before = Some(feynkit_renorm::group_plan::plan3::ClassRefusalRef {
        name: "no_particle".into(),
        detail: "no particle writes src_gh_B".into(),
    });
    let mut d = c.clone();
    decide(&mut d, &header(), None, None, &ctx);
    assert_eq!(d.status, Some(ClassStatus::ProvedEmpty));
    // PLANTED: a particle of src_gh_B and a rule carrying it: the proof is lost
    let (s2, r2, _) = planted_rule(&scheme, &rules, 2, &c).unwrap();
    let planted = ProofContext {
        port: &port,
        scheme: &s2,
        rules: &r2,
        cycle: None,
    };
    let e = structure_route(&planted, &fields).unwrap_err();
    assert!(e.contains("carries the source"), "{e}");
    let mut d = c.clone();
    decide(&mut d, &header(), None, None, &planted);
    assert_eq!(d.status, Some(ClassStatus::Refused));
    // a class without a source of a BRST-zero field: not shown
    assert!(structure_route(&ctx, &v(&["G", "G"])).is_err());
}

// ------------------------------------------------------------------------------------------ the reader

fn plan_of_four() -> Plan3 {
    let (scheme, rules) = toy();
    let port = sm();
    let ctx = ProofContext {
        port: &port,
        scheme: &scheme,
        rules: &rules,
        cycle: None,
    };
    let h = header();
    let mut a = class(&["G", "G"], &["G", "G"], 0);
    decide(
        &mut a,
        &h,
        Some(&counted(2, 7)),
        Some(Some(&line(
            &class(&["G", "G"], &["G", "G"], 0),
            "generated",
            9,
        ))),
        &ctx,
    );
    let mut b = class(&["gh_B", "src_B"], &["gh_B", "src_B"], 0);
    decide(
        &mut b,
        &h,
        Some(&counted(0, 0)),
        Some(Some(&line(
            &class(&["gh_B", "src_B"], &["gh_B", "src_B"], 0),
            "no_graphs",
            0,
        ))),
        &ctx,
    );
    let mut c = class(&["G", "G", "G"], &["G", "G", "G"], 0);
    decide(
        &mut c,
        &h,
        Some(&counted(0, 0)),
        Some(Some(&line(
            &class(&["G", "G", "G"], &["G", "G", "G"], 0),
            "no_graphs",
            0,
        ))),
        &ctx,
    );
    let mut d = class(&["G", "gh_G"], &["G", "gh_G"], 1);
    decide(&mut d, &h, None, None, &ctx);
    Plan3 {
        header: h,
        classes: vec![a, b, c, d],
    }
}

/// A name written twice in one object, at any depth: serde_json keeps the last one, both readers of a plan refuse it.
#[test]
fn a_name_written_twice_in_a_plan_is_refused() {
    let mut plan = plan_of_four();
    plan.header.stages = json!({"labels": {"1": "one", "2a": "two"}});
    let text = plan.to_json().to_string();
    assert_eq!(Plan3::read(&text).unwrap().to_json().to_string(), text);
    assert!(whole_order_plan(&text, "the plan").is_ok());
    let order = format!("\"order\":{}", plan.header.order);
    for (once, second, at) in [
        ("\"1\":\"one\"", "\"1\":\"another\"", "/stages/labels/1"),
        ("\"1\":\"one\"", "\"1\":\"one\"", "/stages/labels/1"),
        (&order, &order, "/order"),
    ] {
        assert_eq!(text.matches(once).count(), 1, "{once} in {text}");
        let twice = text.replacen(once, &format!("{once},{second}"), 1);
        let last: Value = serde_json::from_str(&twice).unwrap();
        assert!(last.is_object(), "a reader that keeps the last one takes it");
        let wanted = format!("duplicate_member at {at:?}");
        for e in [
            Plan3::read(&twice).unwrap_err().to_string(),
            whole_order_plan(&twice, "the plan").unwrap_err(),
        ] {
            assert!(e.contains(&wanted), "{e}");
        }
    }
}

#[test]
fn the_plan_reads_back_and_planted_defects_are_refused_by_the_strict_reader() {
    let plan = plan_of_four();
    let statuses: Vec<_> = plan.classes.iter().map(|c| c.status).collect();
    assert_eq!(
        statuses,
        vec![
            Some(ClassStatus::Generated),
            Some(ClassStatus::ProvedEmpty),
            Some(ClassStatus::Refused),
            None
        ]
    );
    let doc = plan.to_json();
    assert_eq!(doc["complete"], false);
    assert_eq!(doc["totals"]["pending"], 1);
    let text = doc.to_string();
    let back = Plan3::read(&text).unwrap();
    assert_eq!(back.to_json(), doc);
    assert!(back.require_complete().is_err());
    let mut done = plan.clone();
    done.classes.pop();
    let back = Plan3::read(&done.to_json().to_string()).unwrap();
    assert!(back.require_complete().is_ok());
    let (scheme, rules) = toy();
    let port = sm();
    let ctx = ProofContext {
        port: &port,
        scheme: &scheme,
        rules: &rules,
        cycle: None,
    };
    assert_eq!(back.verify_proofs(&ctx).unwrap(), 1);
    let refused = |doc: &Value, what: &str| {
        let e = Plan3::read(&doc.to_string()).unwrap_err().to_string();
        assert!(e.contains(what), "{what}: {e}");
    };
    // PLANTED defects
    let mut x = doc.clone();
    x["groups"][0]["orbit"] = json!({"size": 1});
    refused(&x, "unknown key orbit");
    let mut x = doc.clone();
    x["groups"][1]["proof"] = Value::Null;
    refused(&x, "inconsistent");
    let mut x = doc.clone();
    x["groups"][1]["proof"]["route"] = json!("rigid-su2");
    refused(&x, "never rigid-su2");
    let mut x = doc.clone();
    x["totals"]["generated"] = json!(2);
    refused(&x, "totals");
    let mut x = doc.clone();
    x["groups"][2]["refusal"]["name"] = json!("assumed_empty");
    refused(&x, "closed list");
    let mut x = doc.clone();
    x["groups"][0]["chunks"] = json!(7);
    refused(&x, "derived field");
    let mut x = doc.clone();
    x["format"] = json!("gamma5-twoloop-plan/2");
    refused(&x, "format");
    let mut x = doc.clone();
    x["complete"] = json!(true);
    refused(&x, "complete");
    // PLANTED: a proof that is not reproduced on the model (a tadpole rule added) is caught at admission
    let (s2, r2, _) = planted_rule(&scheme, &rules, 2, &back.classes[1]).unwrap();
    let planted = ProofContext {
        port: &port,
        scheme: &s2,
        rules: &r2,
        cycle: None,
    };
    assert!(
        back.verify_proofs(&planted)
            .unwrap_err()
            .contains("not reproduced")
    );
}

// ------------------------------------------------------------------------------------------ the declared gradings

#[test]
fn the_declared_grading_route_proves_no_graph_and_planted_a_rule_violating_the_grading_disables_it()
{
    let text = include_str!("fixtures/index_model/fragment_multiplets.json");
    let doc: Value = serde_json::from_str(text).unwrap();
    let block = feynkit_renorm::index_model::IndexModel::from_model(&doc)
        .unwrap()
        .unwrap();
    let anti = [
        ("H", "H~"),
        ("H~", "H"),
        ("L", "L~"),
        ("L~", "L"),
        ("E", "E~"),
        ("E~", "E"),
        ("W", "W"),
    ];
    let rules = RuleSet {
        rules: [("yuk", v(&["L~", "E", "H"])), ("ww", v(&["W", "W", "W"]))]
            .into_iter()
            .map(|(n, p)| (n.to_owned(), p))
            .collect(),
        propagates: anti.iter().map(|(p, _)| ((*p).to_owned(), true)).collect(),
        anti: anti
            .iter()
            .map(|(p, a)| ((*p).to_owned(), (*a).to_owned()))
            .collect(),
        pdg: anti
            .iter()
            .enumerate()
            .map(|(i, (p, _))| ((*p).to_owned(), i as i64 + 1))
            .collect(),
    };
    // H H: Y = 1/2 + 1/2 = 1: no graph
    let p = grading_route(&block, &rules, &v(&["H", "H"]))
        .unwrap()
        .expect("forbidden by Y");
    assert_eq!(p["grading"], "Y");
    assert_eq!(p["sum"], "1");
    // H H~: Y = 0: no proof
    assert!(
        grading_route(&block, &rules, &v(&["H", "H~"]))
            .unwrap()
            .is_none()
    );
    // PLANTED: a rule that does not conserve Y: the route is not available (refused by name)
    let mut bad = rules.clone();
    bad.rules.insert("planted".into(), v(&["H", "W"]));
    let e = grading_route(&block, &bad, &v(&["H", "H"])).unwrap_err();
    assert!(
        e.contains("does not conserve") && e.contains("planted"),
        "{e}"
    );
}

// ------------------------------------------------------------------------------------------ rung Z

fn ia_line(class: &str, proof: Option<Value>) -> Value {
    json!({"schema": feynkit_renorm::class_proofs::DROPPED_SCHEMA, "class": class, "ghost_number": 0,
           "kind": "i_a_no_invariant_non_abelian", "zero_factors": ["W"], "tuple": class.split(' ').collect::<Vec<_>>(),
           "no_graph_proof": proof})
}

fn empty_basis_line(class: &str, graphs: u64, decorations: u64, zero: u64) -> ClassBasisLine {
    use feynkit_renorm::networks::formats::{Basis, BasisGroup};
    ClassBasisLine {
        class: class.replace(' ', "_"),
        legs: Vec::new(),
        model_fingerprint: "toy".into(),
        model_file_sha256: "toy".into(),
        index_model_sha256: "im".into(),
        concrete_model: Some("sm".into()),
        conventions: json!({}),
        heads: json!({}),
        networks_only: false,
        status: "generated".into(),
        refusal: None,
        counts: ClassCounts {
            graphs,
            decorations,
            computed_zero_decorations: Some(zero),
            computed_zero_graphs: Some(if zero == decorations { graphs } else { 0 }),
        },
        basis: Some(Basis {
            id: "x".into(),
            sha256: "y".into(),
            groups: vec![BasisGroup {
                group: "W".into(),
                kind: "SU".into(),
                n: 2,
                slots: vec![(1, 0, "A".into())],
                spanning: 0,
                chosen: vec![],
                rank: 0,
                null_space_dimension: 0,
                invariant_count: 0,
            }],
            elements: vec![],
            gram: vec![],
        }),
    }
}

#[test]
fn rung_z_records_every_decoration_zero_and_planted_a_non_zero_decoration_and_a_missing_count_are_caught()
 {
    use feynkit_renorm::class_proofs::{RigidZeroLine, rung_z};
    let (scheme, rules) = toy();
    let port = sm();
    let ctx = ProofContext {
        port: &port,
        scheme: &scheme,
        rules: &rules,
        cycle: None,
    };
    let dropped = vec![
        ia_line("B W", None),
        ia_line("W B B", None),
        ia_line(
            "H H W",
            Some(json!({"route": "declared-grading", "grading": "Y"})),
        ),
        ia_line("G W", None),
    ];
    let mut bases = BTreeMap::new();
    bases.insert(
        "B_W".to_owned(),
        (empty_basis_line("B W", 4, 4, 4), "s1".to_owned()),
    );
    // PLANTED: one decoration of W B B not a computed zero
    bases.insert(
        "W_B_B".to_owned(),
        (empty_basis_line("W B B", 9, 10, 9), "s2".to_owned()),
    );
    let lines = rung_z(&dropped, &bases, 1, &ctx).unwrap();
    let r: Vec<(&str, &str)> = lines
        .iter()
        .map(|l| (l.class.as_str(), l.result.as_str()))
        .collect();
    assert_eq!(
        r,
        vec![
            ("B W", "zero"),
            ("W B B", "not_zero"),
            ("H H W", "no_graph"),
            ("G W", "refused")
        ]
    );
    assert!(lines[1].refusal.as_ref().unwrap().contains("FINDING"));
    assert!(
        lines[3]
            .refusal
            .as_ref()
            .unwrap()
            .contains("class_basis_missing")
    );
    for l in &lines {
        assert_eq!(&RigidZeroLine::read(&l.to_json()).unwrap(), l);
    }
    // PLANTED: a line without its decoration count is refused by the strict reader
    let mut v = lines[0].to_json();
    v.as_object_mut().unwrap().remove("decorations");
    assert!(
        RigidZeroLine::read(&v)
            .unwrap_err()
            .contains("missing key decorations")
    );
    // PLANTED: a line that claims zero with a decoration not computed zero
    let mut v = lines[0].to_json();
    v["computed_zero_decorations"] = json!(3);
    assert!(
        RigidZeroLine::read(&v)
            .unwrap_err()
            .contains("inconsistent")
    );
}

/// The plan states its stage scope. `full` writes no key (the plan before the scope, byte for byte); a restricted
/// scope is stamped and read back; a planted `full`, unknown label or non-string is refused.
#[test]
fn the_plan_states_its_stage_scope_and_the_strict_reader_refuses_a_planted_one() {
    use feynkit_renorm::group_plan::{STAGE_SCOPE_FIELD, StageScope};
    let plan = plan_of_four();
    let doc = plan.to_json();
    assert!(doc.get(STAGE_SCOPE_FIELD).is_none(), "a full plan carries no stage scope");
    assert_eq!(Plan3::read(&doc.to_string()).unwrap().header.stage_scope, StageScope::Full);
    for s in [StageScope::NoStage5, StageScope::Stages12] {
        let mut p = plan.clone();
        p.header.stage_scope = s;
        let d = p.to_json();
        assert_eq!(d[STAGE_SCOPE_FIELD], s.label());
        let back = Plan3::read(&d.to_string()).unwrap();
        assert_eq!(back.header.stage_scope, s);
        assert_eq!(back.to_json(), d);
    }
    let refused = |doc: &Value, what: &str| {
        let e = Plan3::read(&doc.to_string()).unwrap_err().to_string();
        assert!(e.contains(what), "{what}: {e}");
    };
    // PLANTED
    let mut x = doc.clone();
    x[STAGE_SCOPE_FIELD] = json!("full");
    refused(&x, "a full plan carries no stage scope");
    let mut x = doc.clone();
    x[STAGE_SCOPE_FIELD] = json!("stages_1_3");
    refused(&x, "UnknownStageScope");
    let mut x = doc;
    x[STAGE_SCOPE_FIELD] = json!(4);
    refused(&x, "UnknownStageScope");
}

/// The ONE filter splits the plan's rows by stage (fields sorted, any leg order), the stage of every row kept; a
/// stageless row is refused by name under a restricted scope, never under `full`.
#[test]
fn the_filter_splits_the_plans_rows_by_stage_and_refuses_a_stageless_row_when_restricted() {
    use feynkit_renorm::group_plan::StageScope;
    use std::collections::BTreeSet;
    let mut plan = plan_of_four();
    for (c, s) in plan.classes.iter_mut().zip(["1", "2a", "4", "5"]) {
        c.stage = Some(s.into());
    }
    let keys: Vec<Vec<String>> = plan
        .classes
        .iter()
        .map(|c| {
            let mut k = c.class_fields.clone();
            k.sort();
            k
        })
        .collect();
    let full = StageScope::Full.split_plan(&plan).unwrap();
    assert_eq!(full.kept.len(), 4);
    assert!(full.dropped.is_empty());
    let ns5 = StageScope::NoStage5.split_plan(&plan).unwrap();
    assert_eq!(ns5.kept, keys[..3].iter().cloned().collect::<BTreeSet<_>>());
    assert_eq!(ns5.dropped.get(&keys[3]).map(String::as_str), Some("5"));
    let s12 = StageScope::Stages12.split_plan(&plan).unwrap();
    assert_eq!(s12.kept, keys[..2].iter().cloned().collect::<BTreeSet<_>>());
    assert_eq!(s12.dropped.keys().cloned().collect::<BTreeSet<_>>(), keys[2..].iter().cloned().collect::<BTreeSet<_>>());
    assert_eq!(s12.stage_of[&keys[2]], "4");
    let mut reversed = plan.classes[0].class_fields.clone();
    reversed.reverse();
    assert!(s12.keeps(&reversed));
    // PLANTED: a row without a stage
    plan.classes[1].stage = None;
    assert!(StageScope::Full.split_plan(&plan).is_ok());
    for s in [StageScope::NoStage5, StageScope::Stages12] {
        let e = s.split_plan(&plan).unwrap_err();
        assert!(e.contains("UnlistedStageInScope") && e.contains(&plan.classes[1].id), "{e}");
    }
}
