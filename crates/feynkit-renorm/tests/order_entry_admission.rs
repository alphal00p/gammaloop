//! The new admission functions.
//!
//! - `plan_rows`: every enumerated class has exactly one row, in the enumerator's leg order; a duplicate (whatever the
//!   order of the rows), a missing class, a row for a class the enumeration does not have and a row in another leg
//!   order are refused by name.
//! - the binding's place: the binding is its pin; nothing of a run is read, so the place of a verdict in its run is not
//!   checked (tests `order_entry_pins.rs`).
//! - `zero_data_classes` (engine_h1 2b.3): the classes partial-step takes as zero data are the plan's PROVED EMPTY
//!   classes coupled by `b_d` into a ghost-1 class taken, closed under shared basis elements (the hermitian pair
//!   `gh_B D src_D` / `gh_B Dbar src_Dbar` shares `Q76`, `Q77`: one class alone leaves a fit kernel); a partner the plan
//!   does not prove empty is never zero.

use std::collections::{BTreeMap, BTreeSet};

use feynkit_renorm::{
    group_plan::plan3::{ClassRefusalRef, ClassStatus, Plan3, Plan3Class, Plan3Header, PlanLeg},
    mu_ladder::order_l::{plan_rows, settle_classes, zero_data_classes},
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

fn row(fields: &[&str], status: ClassStatus) -> Plan3Class {
    Plan3Class {
        id: fields.join("_"),
        class_fields: v(fields),
        ghost_number: 0,
        field_kinds: BTreeMap::new(),
        stage: None,
        legs: fields
            .iter()
            .enumerate()
            .map(|(k, f)| PlanLeg {
                leg: k as u32 + 1,
                field: (*f).to_owned(),
                particle: (*f).to_owned(),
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
            name: "class_basis_missing".into(),
            detail: "planted".into(),
        }),
        before: None,
    }
}

#[test]
fn the_plans_rows_are_one_to_one_with_the_enumeration() {
    let every0 = vec![v(&["B", "E", "Ebar"]), v(&["G", "G"])];
    let every = [every0.as_slice(), &[][..]];
    let ok = Plan3 {
        header: header(),
        classes: vec![
            row(&["B", "E", "Ebar"], ClassStatus::Generated),
            row(&["G", "G"], ClassStatus::Generated),
        ],
    };
    let m = plan_rows(every, &ok).unwrap();
    assert_eq!(m.len(), 2);
    for first in [true, false] {
        let mut p = ok.clone();
        let alias = row(&["Ebar", "E", "B"], ClassStatus::Refused);
        if first {
            p.classes.insert(0, alias);
        } else {
            p.classes.push(alias);
        }
        let e = plan_rows(every, &p).unwrap_err();
        assert!(
            e.contains("DuplicateRow: the class B E Ebar has 2 rows"),
            "{e}"
        );
    }
    let mut p = ok.clone();
    p.classes.pop();
    assert!(
        plan_rows(every, &p)
            .unwrap_err()
            .contains("MissingRow: the enumerated class G G")
    );
    let mut p = ok.clone();
    p.classes.push(row(&["W", "W"], ClassStatus::Generated));
    assert!(
        plan_rows(every, &p)
            .unwrap_err()
            .contains("RowNotEnumerated: the row W_W")
    );
    let mut p = ok.clone();
    p.classes[0] = row(&["Ebar", "E", "B"], ClassStatus::Generated);
    assert!(
        plan_rows(every, &p)
            .unwrap_err()
            .contains("RowLegOrder: the row Ebar_E_B")
    );
}

/// The row in the enumeration's order, the record in another order -> `LegOrder`; two records of one class (two leg
/// orders) -> `DuplicateRecord`, never one of them dropped.
#[test]
fn a_record_is_joined_to_its_row_in_the_rows_leg_order() {
    let every0 = vec![v(&["B", "E", "Ebar"])];
    let every = [every0.as_slice(), &[][..]];
    let plan = Plan3 {
        header: header(),
        classes: vec![row(&["B", "E", "Ebar"], ClassStatus::Generated)],
    };
    let ok: std::collections::BTreeSet<Vec<String>> =
        [v(&["B", "E", "Ebar"])].into_iter().collect();
    assert_eq!(settle_classes(every, &ok, &plan).unwrap().kept[0].len(), 1);
    let other: std::collections::BTreeSet<Vec<String>> =
        [v(&["Ebar", "E", "B"])].into_iter().collect();
    let e = settle_classes(every, &other, &plan).unwrap_err();
    assert!(
        e.contains("LegOrder: the record of B E Ebar lists its legs in the order Ebar E B"),
        "{e}"
    );
    let both: std::collections::BTreeSet<Vec<String>> =
        [v(&["B", "E", "Ebar"]), v(&["Ebar", "E", "B"])]
            .into_iter()
            .collect();
    let e = settle_classes(every, &both, &plan).unwrap_err();
    assert!(
        e.contains("DuplicateRecord: the class B E Ebar has two class records"),
        "{e}"
    );
}

#[test]
fn the_zero_data_classes_are_closed_under_shared_elements() {
    let taken1 = vec![v(&["B", "gh_B", "D", "Dbar"])];
    let every0 = vec![
        v(&["gh_B", "D", "src_D"]),
        v(&["gh_B", "Dbar", "src_Dbar"]),
        v(&["D", "Dbar"]),
    ];
    let every1 = taken1.clone();
    let plan = |partner: ClassStatus| Plan3 {
        header: header(),
        classes: vec![
            row(&["B", "gh_B", "D", "Dbar"], ClassStatus::Generated),
            row(&["gh_B", "D", "src_D"], ClassStatus::ProvedEmpty),
            row(&["gh_B", "Dbar", "src_Dbar"], partner),
            row(&["D", "Dbar"], ClassStatus::Generated),
        ],
    };
    let sorted = |c: &[&str]| {
        let mut x = v(c);
        x.sort();
        x
    };
    let couplings: BTreeMap<Vec<String>, BTreeSet<Vec<String>>> = BTreeMap::from([(
        sorted(&["B", "gh_B", "D", "Dbar"]),
        BTreeSet::from([sorted(&["gh_B", "D", "src_D"]), sorted(&["D", "Dbar"])]),
    )]);
    let elements = vec![
        (
            "Q76".to_owned(),
            vec![v(&["gh_B", "D", "src_D"]), v(&["gh_B", "Dbar", "src_Dbar"])],
        ),
        (
            "Q77".to_owned(),
            vec![v(&["gh_B", "D", "src_D"]), v(&["gh_B", "Dbar", "src_Dbar"])],
        ),
        ("Q1".to_owned(), vec![v(&["D", "Dbar"])]),
    ];
    let p = plan(ClassStatus::ProvedEmpty);
    let rows = plan_rows([&every0, &every1], &p).unwrap();
    let z = zero_data_classes([&[], &taken1], &couplings, &elements, &rows);
    let names: Vec<String> = z.iter().map(|(c, _)| c.join(" ")).collect();
    assert_eq!(names, ["gh_B D src_D", "gh_B Dbar src_Dbar"], "{z:?}");
    assert!(
        z[0].1
            .starts_with("b_d couples it into the ghost-1 class taken B gh_B D Dbar"),
        "{z:?}"
    );
    assert!(
        z[1].1
            .starts_with("shares the basis element Q76 with the fitted class"),
        "{z:?}"
    );
    // a partner the plan does not prove empty is never zero data (the generated D Dbar is never zero either)
    for partner in [ClassStatus::Generated, ClassStatus::Refused] {
        let p = plan(partner);
        let rows = plan_rows([&every0, &every1], &p).unwrap();
        let z = zero_data_classes([&[], &taken1], &couplings, &elements, &rows);
        let names: Vec<String> = z.iter().map(|(c, _)| c.join(" ")).collect();
        assert_eq!(names, ["gh_B D src_D"], "{partner:?}: {z:?}");
    }
    // the partner already taken: nothing to add for it
    let p = plan(ClassStatus::ProvedEmpty);
    let rows = plan_rows([&every0, &every1], &p).unwrap();
    let z = zero_data_classes(
        [&[v(&["gh_B", "Dbar", "src_Dbar"])], &taken1],
        &couplings,
        &elements,
        &rows,
    );
    assert_eq!(z.len(), 1, "{z:?}");
}
