//! Two defective inputs, on `settle_classes`.
//!
//! - Two plan rows for ONE physical class (`B E Ebar` generated, and a refused row `Ebar E B` with the fields and
//!   particles reversed, another id) must be refused whatever their order.
//! - The only row of the class in another leg order (`Ebar E B`) than the model's enumeration (`B E Ebar`), its record
//!   in the enumeration's order: refused by name.

use std::collections::{BTreeMap, BTreeSet};

use feynkit_renorm::{
    group_plan::plan3::{ClassRefusalRef, ClassStatus, Plan3, Plan3Class, Plan3Header, PlanLeg},
    mu_ladder::order_l::settle_classes,
    networks::formats::SlotInfo,
};
use serde_json::json;

fn v(x: &[&str]) -> Vec<String> {
    x.iter().map(|s| (*s).to_owned()).collect()
}

fn header() -> Plan3Header {
    Plan3Header {
        generated_utc: "2026-12-07T00:00:00Z".into(),
        order: 1,
        model_name: "m".into(),
        model_sha256: "m".into(),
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

fn row(fields: &[&str], particles: &[&str], status: ClassStatus) -> Plan3Class {
    Plan3Class {
        id: fields.join("_"),
        class_fields: v(fields),
        ghost_number: 0,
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
                antiparticle: p.ends_with('~'),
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
            name: "class_basis_missing".into(),
            detail: "planted".into(),
        }),
        before: None,
    }
}

#[test]
fn or1_two_rows_for_one_class_are_refused_whatever_their_order() {
    let generated = row(
        &["B", "E", "Ebar"],
        &["B", "E", "E~"],
        ClassStatus::Generated,
    );
    let alias = row(&["Ebar", "E", "B"], &["E~", "E", "B"], ClassStatus::Refused);
    let every0 = vec![v(&["B", "E", "Ebar"])];
    let every = [every0.as_slice(), &[][..]];
    let have: BTreeSet<Vec<String>> = [v(&["B", "E", "Ebar"])].into_iter().collect();
    for (name, classes) in [
        ("refusal first", vec![alias.clone(), generated.clone()]),
        ("refusal last", vec![generated.clone(), alias.clone()]),
    ] {
        let plan = Plan3 {
            header: header(),
            classes,
        };
        let r = settle_classes(every, &have, &plan);
        let e = match r {
            Ok(_) => panic!("{name}: two rows for one class ADMITTED"),
            Err(e) => e,
        };
        assert!(
            e.contains("DuplicateRow") && e.contains("B E Ebar"),
            "{name}: {e}"
        );
    }
}

#[test]
fn or3_the_row_must_be_in_the_enumerations_leg_order() {
    let only = row(
        &["Ebar", "E", "B"],
        &["E~", "E", "B"],
        ClassStatus::Generated,
    );
    let plan = Plan3 {
        header: header(),
        classes: vec![only],
    };
    let every0 = vec![v(&["B", "E", "Ebar"])];
    let every = [every0.as_slice(), &[][..]];
    let have: BTreeSet<Vec<String>> = [v(&["B", "E", "Ebar"])].into_iter().collect();
    let r = settle_classes(every, &have, &plan);
    let e = match r {
        Ok(_) => panic!("a row in another leg order than the enumeration ADMITTED"),
        Err(e) => e,
    };
    assert!(e.contains("RowLegOrder") && e.contains("Ebar E B"), "{e}");
}
