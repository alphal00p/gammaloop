//! `feynkit_renorm::rigid_su2`: the representation table read from the order-2 minimal model, compared with the
//! port's field description, and the PREMISE of the rigid-SU(2) check on every vertex rule of that model, with
//! controls that must fail:
//!
//! - one component's coupling of the W-lepton vertex changed: the premise fails on that rule group (operator `S0`,
//!   fields `L Lbar W`), refusing every class;
//! - the two components of the Higgs doublet exchanged in the table: the premise fails on the rules of `H`;
//! - the doublet and its conjugate given the wrong representations (`H` as `Fbar`, `Hdag` as `F`), and the Higgs
//!   sources given the representation of their field: the premise fails;
//! - a table that contradicts the port, and a model whose doublet has two particles of one component: refused.

use std::io::Read;

use feynkit_renorm::rigid_su2::{self, Premise, Scope, Su2Rep, Su2Table};
use serde_json::Value;

fn model() -> Value {
    let gz: &[u8] = include_bytes!("fixtures/rigid_su2/model_order2_minimal.json.gz");
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    serde_json::from_str(&text).unwrap()
}

fn premise(doc: &Value, table: &Su2Table) -> Premise {
    rigid_su2::premise(doc, table).unwrap()
}

fn fails_on(p: &Premise, field: &str) -> bool {
    p.failures
        .iter()
        .any(|f| f.fields.iter().any(|x| x == field))
}

#[test]
fn the_table_is_read_from_the_model_and_agrees_with_the_port() {
    let doc = model();
    let table = Su2Table::from_model(&doc).unwrap();
    assert_eq!(table.factor, "W");
    let port = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    let fields = table.check_port(&port).unwrap();
    assert!(fields >= 20, "{fields} fields checked");
    // what the statement says, read from the model (not typed into the tool)
    let rep = |p: &str| table.particles[p].rep;
    assert_eq!(rep("W1"), Some(Su2Rep::Adjoint));
    assert_eq!(rep("H1"), Some(Su2Rep::Fundamental));
    assert_eq!(rep("H1~"), Some(Su2Rep::Antifundamental));
    assert_eq!(rep("gh_W2~"), Some(Su2Rep::Adjoint));
    assert_eq!(rep("src_Hdag1"), Some(Su2Rep::Fundamental));
    assert_eq!(rep("src_Hdag1~"), Some(Su2Rep::Antifundamental));
    assert_eq!(rep("src_Lbar2"), Some(Su2Rep::Fundamental));
    assert_eq!(rep("Q2~"), Some(Su2Rep::Antifundamental));
    assert_eq!(rep("E"), None);
    assert_eq!(rep("B"), None);
    assert_eq!(table.particles["H2~"].field, "Hdag");
    assert_eq!(table.particles["H2~"].component, Some(1));
    assert_eq!(table.particle_with("Hdag", 0), Some("H1~"));
}

#[test]
fn a_table_that_contradicts_the_model_or_the_port_is_refused() {
    let doc = model();
    // two particles of one component of the doublet H
    let mut bad = doc.clone();
    for p in bad["particles"].as_array_mut().unwrap() {
        if p["name"] == "H2" || p["name"] == "H2~" {
            p["multiplet"]["components"]["W"] = 1.into();
        }
    }
    assert!(Su2Table::from_model(&bad).is_err());
    // the reverse map disagrees with the particle record
    let mut bad = doc.clone();
    bad["extensions"]["hepkit_renorm"]["reverse_map"]["particles"]["W2"]["components"] =
        serde_json::json!([[1, 0]]);
    assert!(Su2Table::from_model(&bad).is_err());
    // the port says something else about a field's slot
    let mut table = Su2Table::from_model(&doc).unwrap();
    table.particles.get_mut("H1").unwrap().slot = Some(3);
    let port = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    assert!(table.check_port(&port).is_err());
}

#[test]
fn the_premise_holds_on_the_minimal_model() {
    let doc = model();
    let table = Su2Table::from_model(&doc).unwrap();
    let p = premise(&doc, &table);
    println!(
        "premise: {} rules, {} groups ({} with SU(2) legs), {} tuples, {} relations ({} trivial), {} structures \
         decided, {} symmetry pairs, {} propagator fields, {} failures",
        p.rules,
        p.groups,
        p.groups_with_su2,
        p.tuples,
        p.relations,
        p.trivial_relations,
        p.structures_decided,
        p.symmetry_pairs,
        p.propagator_fields,
        p.failures_total
    );
    for f in p.failures.iter().take(10) {
        println!("  {:?}", f);
    }
    assert!(p.passed(), "{} failures", p.failures_total);
    assert_eq!(p.rules, 933);
    assert!(p.relations > 1000);
    assert!(p.symmetry_pairs > 0);
    assert!(p.propagator_fields >= 6);
    assert_eq!(p.refusal(0), None);
    assert_eq!(p.refusal(1), None);
}

#[test]
fn control_one_component_coupling_of_the_w_lepton_vertex_changed_fails() {
    let mut doc = model();
    doc["couplings"].as_array_mut().unwrap().push(serde_json::json!({
        "name": "GC_SU2_CONTROL", "expression": "(-1)*1𝑖*g", "orders": [["GW", 1]], "value": null
    }));
    let mut found = false;
    for r in doc["vertex_rules"].as_array_mut().unwrap() {
        if r["name"] == "S0_W1_L1_L2bar" {
            r["couplings"] = serde_json::json!([["GC_SU2_CONTROL"]]);
            found = true;
        }
    }
    assert!(found);
    let table = Su2Table::from_model(&doc).unwrap();
    let p = premise(&doc, &table);
    assert!(!p.passed());
    assert!(p.failing_rules.contains("S0_W1_L1_L2bar"));
    assert!(
        p.failures
            .iter()
            .all(|f| f.operator == "S0" && f.fields == ["L", "Lbar", "W"]),
        "{:?}",
        p.failures
    );
    assert!(p.by_scope.contains_key(&Scope::All));
    assert!(p.refusal(0).is_some() && p.refusal(1).is_some());
}

#[test]
fn control_two_components_of_a_doublet_swapped_in_the_table_fails() {
    let doc = model();
    let table = Su2Table::from_model(&doc).unwrap();
    let swapped = table.with_components_swapped("H", 0, 1);
    assert_ne!(swapped, table);
    let p = premise(&doc, &swapped);
    assert!(!p.passed());
    assert!(fails_on(&p, "H"), "{:?}", p.failures.first());
    // the tree-level gauge vertex of the doublet is among the failures
    assert!(
        p.failures
            .iter()
            .any(|f| f.operator == "S0" && f.fields == ["H", "Hdag", "W"])
            || p.failures_total > p.failures.len(),
        "{:?}",
        p.failures
            .iter()
            .map(|f| (&f.operator, &f.fields))
            .collect::<Vec<_>>()
    );
}

#[test]
fn control_wrong_representations_fail() {
    let doc = model();
    let table = Su2Table::from_model(&doc).unwrap();
    // H as Fbar, Hdag as F (the conjugation convention reversed)
    let mut wrong = table.clone();
    for p in wrong.particles.values_mut() {
        if p.field == "H" {
            p.rep = Some(Su2Rep::Antifundamental);
        } else if p.field == "Hdag" {
            p.rep = Some(Su2Rep::Fundamental);
        }
    }
    let p = premise(&doc, &wrong);
    assert!(!p.passed() && fails_on(&p, "H"));
    // the Higgs sources in the representation of their field (src_Hdag couples to s Hdag: it must be F)
    let mut wrong = table.clone();
    for p in wrong.particles.values_mut() {
        if p.field == "src_Hdag" {
            p.rep = Some(Su2Rep::Antifundamental);
        } else if p.field == "src_H" {
            p.rep = Some(Su2Rep::Fundamental);
        }
    }
    let p = premise(&doc, &wrong);
    assert!(!p.passed());
    assert!(
        fails_on(&p, "src_H") || fails_on(&p, "src_Hdag"),
        "{:?}",
        p.failures.first()
    );
}

#[test]
fn the_port_entry_points_premise_check_and_the_empty_tuple_certificate() {
    let gz: &[u8] = include_bytes!("fixtures/rigid_su2/model_order2_minimal.json.gz");
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    let (table, p) = rigid_su2::premise_check(&text, "sm_one_family").unwrap();
    assert_eq!(p.verdict(), rigid_su2::PremiseVerdict::Pass);
    // the four tuples without generated graph that no abelian charge forbids (port_enum's table): no invariant
    // tensor of their class has a component on them
    let t = |s: &str| s.split(' ').map(str::to_owned).collect::<Vec<_>>();
    for empty in [
        "gh_W1 gh_W1 src_gh_W3",
        "gh_W2 gh_W2 src_gh_W3",
        "gh_W1 gh_W1 gh_B src_gh_W3",
        "gh_W2 gh_W2 gh_B src_gh_W3",
    ] {
        assert!(
            !rigid_su2::tuple_has_invariant_component(&table, &t(empty)).unwrap(),
            "{empty}"
        );
    }
    // controls: tuples of the same classes that do carry the invariant
    for full in ["gh_W1 gh_W2 src_gh_W3", "gh_W3 gh_W1 gh_B src_gh_W2"] {
        assert!(
            rigid_su2::tuple_has_invariant_component(&table, &t(full)).unwrap(),
            "{full}"
        );
    }
    // a doublet pair: H1 Hdag2 has no invariant component, H2 Hdag2 has
    assert!(!rigid_su2::tuple_has_invariant_component(&table, &t("H1 H2~")).unwrap());
    assert!(rigid_su2::tuple_has_invariant_component(&table, &t("H2 H2~")).unwrap());
    // a failing premise names its rules
    let mut doc: Value = serde_json::from_str(&text).unwrap();
    for r in doc["vertex_rules"].as_array_mut().unwrap() {
        if r["name"] == "S0_W2_H1_H2bar" {
            r["couplings"] = serde_json::json!([["GC_21"]]);
        }
    }
    let (_, p) = rigid_su2::premise_check(&doc.to_string(), "sm_one_family").unwrap();
    match p.verdict() {
        rigid_su2::PremiseVerdict::Fail {
            failing_rules,
            failures,
        } => {
            assert!(
                failures > 0 && failing_rules.iter().any(|r| r == "S0_W2_H1_H2bar"),
                "{failing_rules:?}"
            );
        }
        rigid_su2::PremiseVerdict::Pass => panic!("the control did not fire"),
    }
}
