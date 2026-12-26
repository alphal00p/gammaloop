//! The entry reads a file only if its sha256 is a pin or is stated in bytes already verified, and only after that
//! digest is verified. On synthetic chains:
//!
//! - the chain's bytes, each refused by a digest mismatch naming the file and the digest that states it: the verdict
//!   against its pin, the plan against the verdict's `plan_sha256`, each record against its row's
//!   `class_record_sha256`; the order-1 index against its pin and each record against its row's `sha256`;
//! - the verdict's own acceptance: `verdict` not `pass`, a refusal counted or listed, under its own true pin: refused
//!   by name; its `refusals_by_name` absent, mistyped or with a name counted, each under its own true pin: refused by
//!   name (a pass needs no refusal by any count); each row once, in the verdict and in the index; the verdict's rows
//!   one to one with the plan's classes;
//! - what is NOT read is irrelevant by construction: no run directory is given (the input types have no field for one),
//!   and of the records' directory only the files the binding names are opened (a planted extra class, a dangling link
//!   and side files beside the records change nothing).

mod o2_run;

use std::collections::BTreeMap;

use feynkit_renorm::{
    group_graphs::sha256_hex,
    group_plan::plan3::{ClassStatus, Plan3, Plan3Class, Plan3Header},
    mu_ladder::binding::{BindingInput, STATED_LIMIT, VerifiedBinding},
};
use o2_run::{admit, index_run, run, verdict_doc};
use serde_json::{Value, json};

fn pinned(doc: &Value) -> (Vec<u8>, String) {
    let b = serde_json::to_vec(doc).unwrap();
    let pin = sha256_hex(&b);
    (b, pin)
}

#[test]
fn the_chain_from_the_pin_is_admitted_and_states_its_limit() {
    let r = run("pins_control");
    let b = admit(&r.binding, 2).unwrap();
    b.check_plan(&o2_run::plan_sha()).unwrap();
    assert_eq!(b.read_records(&r.dir, None).unwrap(), r.records);
    assert_eq!(b.report()["limit"], STATED_LIMIT);
    assert_eq!(b.report()["pin"], sha256_hex(&r.binding).as_str());
    let i = index_run("pins_control");
    let b1 = admit(&i.binding, 1).unwrap();
    assert_eq!(b1.read_records(&i.dir, None).unwrap(), i.records);
    assert_eq!(b1.report()["limit"], STATED_LIMIT);
    assert_eq!(b1.report()["plan_bound"], false);
}

#[test]
fn each_byte_in_the_chain_is_refused_by_a_digest_mismatch_naming_the_digest_that_states_it() {
    let r = run("pins_digests");
    let pin = sha256_hex(&r.binding);
    // the verdict changed under its pin (one byte)
    let mut changed = r.binding.clone();
    let k = changed.iter().position(|c| *c == b'2').unwrap();
    changed[k] = b'3';
    let e = VerifiedBinding::admit(
        &BindingInput {
            bytes: &changed,
            pin: &pin,
        },
        2,
    )
    .unwrap_err();
    assert!(
        e.starts_with("BindingNotThePin") && e.contains(&pin) && e.contains(&sha256_hex(&changed)),
        "{e}"
    );
    // the plan read is not the plan the verdict states
    let b = admit(&r.binding, 2).unwrap();
    let other = sha256_hex(b"another plan");
    let e = b.check_plan(&other).unwrap_err();
    assert!(
        e.starts_with("PlanNotTheVerdicts")
            && e.contains(&other)
            && e.contains(&o2_run::plan_sha())
            && e.contains(&pin),
        "{e}"
    );
    // a record changed: named with the digest the verdict states for it
    let stated = verdict_doc()["classes"][0]["class_record_sha256"]
        .as_str()
        .unwrap()
        .to_owned();
    std::fs::write(&r.records[0].0, r.records[0].1.replace("[]", "[ ]")).unwrap();
    let e = b.read_records(&r.dir, None).unwrap_err();
    assert!(
        e.contains("RecordNotTheBindings") && e.contains(&r.records[0].0) && e.contains(&stated),
        "{e}"
    );
    // a record missing: named, with the digest stated
    std::fs::remove_file(&r.records[1].0).unwrap();
    let e = b.read_records(&r.dir, None).unwrap_err();
    assert!(
        e.contains("MissingClass") && e.contains(&r.records[1].0),
        "{e}"
    );
    // the order-1 index changed under its pin; a record not the index's
    let i = index_run("pins_digests");
    let ipin = sha256_hex(&i.binding);
    let mut ichanged = i.binding.clone();
    ichanged.push(b' ');
    let e = VerifiedBinding::admit(
        &BindingInput {
            bytes: &ichanged,
            pin: &ipin,
        },
        1,
    )
    .unwrap_err();
    assert!(e.starts_with("BindingNotThePin"), "{e}");
    std::fs::write(&i.records[0].0, i.records[0].1.replace("[]", "[ ]")).unwrap();
    let e = admit(&i.binding, 1)
        .unwrap()
        .read_records(&i.dir, None)
        .unwrap_err();
    assert!(
        e.contains("RecordNotTheBindings") && e.contains("B_B"),
        "{e}"
    );
}

#[test]
fn a_verdict_that_does_not_pass_is_refused_under_its_own_true_pin() {
    for (case, k, v) in [
        ("verdict fail", "verdict", json!("fail")),
        ("a refusal counted", "refusals_total", json!(1)),
        ("a refusal listed", "refusals", json!([{"name": "planted"}])),
        ("refusals_total a string", "refusals_total", json!("0")),
    ] {
        let mut doc = verdict_doc();
        doc[k] = v;
        let (bytes, pin) = pinned(&doc);
        let e = VerifiedBinding::admit(
            &BindingInput {
                bytes: &bytes,
                pin: &pin,
            },
            2,
        )
        .unwrap_err();
        assert!(e.contains("VerdictNotPassed"), "{case}: {e}");
    }
}

/// The verdict `change` makes from the passing one, admitted under its own true pin (the sha256 of its own bytes):
/// the refusal of the binding.
fn refusal_under_its_own_pin(change: impl FnOnce(&mut Value)) -> String {
    let mut doc = verdict_doc();
    change(&mut doc);
    let (bytes, pin) = pinned(&doc);
    VerifiedBinding::admit(
        &BindingInput {
            bytes: &bytes,
            pin: &pin,
        },
        2,
    )
    .unwrap_err()
}

#[test]
fn a_verdict_without_its_refusal_names_is_refused_under_its_own_true_pin() {
    let e = refusal_under_its_own_pin(|d| {
        d.as_object_mut().unwrap().remove("refusals_by_name");
    });
    assert!(e.contains("VerdictNotPassed") && e.contains("refusals_by_name null"), "{e}");
}

#[test]
fn a_verdict_with_mistyped_refusal_names_is_refused_under_its_own_true_pin() {
    let e = refusal_under_its_own_pin(|d| d["refusals_by_name"] = json!([]));
    assert!(e.contains("VerdictNotPassed") && e.contains("refusals_by_name []"), "{e}");
}

#[test]
fn a_verdict_with_a_refusal_name_counted_is_refused_under_its_own_true_pin() {
    let e = refusal_under_its_own_pin(|d| d["refusals_by_name"] = json!({"NoRecords": 1}));
    assert!(e.contains("VerdictNotPassed") && e.contains(r#"refusals_by_name {"NoRecords":1}"#), "{e}");
}

#[test]
fn each_row_once_and_the_verdicts_rows_are_the_plans() {
    // a verdict row twice
    let mut doc = verdict_doc();
    let row = doc["classes"][0].clone();
    doc["classes"].as_array_mut().unwrap().push(row);
    let (bytes, pin) = pinned(&doc);
    let e = VerifiedBinding::admit(
        &BindingInput {
            bytes: &bytes,
            pin: &pin,
        },
        2,
    )
    .unwrap_err();
    assert!(e.contains("VerdictRowTwice: the class B_B"), "{e}");
    // an index row twice
    let i = index_run("pins_rows");
    let mut idoc: Value = serde_json::from_slice(&i.binding).unwrap();
    let row = idoc["groups"][0].clone();
    idoc["groups"].as_array_mut().unwrap().push(row);
    let (bytes, pin) = pinned(&idoc);
    let e = VerifiedBinding::admit(
        &BindingInput {
            bytes: &bytes,
            pin: &pin,
        },
        1,
    )
    .unwrap_err();
    assert!(e.contains("IndexRowTwice: the class B_B"), "{e}");
    // the verdict's rows against the plan's classes: one to one, each status the plan's
    let b = admit(&run("pins_rows").binding, 2).unwrap();
    let plan = |rows: &[(&str, ClassStatus)]| Plan3 {
        header: header(),
        classes: rows.iter().map(|(id, s)| class(id, *s)).collect(),
    };
    let genuine = [
        ("B_B", ClassStatus::Generated),
        ("B_gh_B", ClassStatus::Generated),
        ("gh_B_src_B", ClassStatus::ProvedEmpty),
    ];
    assert_eq!(
        b.check_plan_rows(&plan(&genuine)).unwrap()["one_to_one"],
        true
    );
    let e = b.check_plan_rows(&plan(&genuine[..2])).unwrap_err();
    assert!(
        e.starts_with("VerdictNotThePlans")
            && e.contains("gh_B_src_B has a row in the verdict and none in the plan"),
        "{e}"
    );
    let e = b
        .check_plan_rows(&plan(&[
            genuine[0],
            genuine[1],
            ("gh_B_src_B", ClassStatus::Refused),
        ]))
        .unwrap_err();
    assert!(
        e.contains("gh_B_src_B: the verdict says \"proved empty\", the plan \"refused\""),
        "{e}"
    );
    let mut more = genuine.to_vec();
    more.push(("B_B_B", ClassStatus::ProvedEmpty));
    let e = b.check_plan_rows(&plan(&more)).unwrap_err();
    assert!(
        e.contains("B_B_B (proved empty in the plan) has no row in the verdict"),
        "{e}"
    );
}

#[test]
fn what_is_not_in_the_chain_is_irrelevant_by_construction() {
    let r = run("pins_irrelevant");
    // beside the records: a planted extra class, a dangling link, side files of a run (status, a failed receipt)
    std::fs::create_dir_all(r.dir.join("X_X")).unwrap();
    std::fs::write(r.dir.join("X_X/class_record.json"), "not even JSON").unwrap();
    std::os::unix::fs::symlink(r.dir.join("no_such_file"), r.dir.join("dangling")).unwrap();
    std::fs::write(
        r.dir.join("status.json"),
        r#"{"state": "failed", "state": "finished"}"#,
    )
    .unwrap();
    std::fs::create_dir_all(r.dir.join("attempts/2")).unwrap();
    std::fs::write(r.dir.join("attempts/2/driver.rc"), "7\n").unwrap();
    let b = admit(&r.binding, 2).unwrap();
    assert_eq!(b.read_records(&r.dir, None).unwrap(), r.records);
    // a named class that the binding does not name is refused, never read
    let e = b
        .read_records(&r.dir, Some(&["X_X".to_owned()]))
        .unwrap_err();
    assert!(e.contains("RecordNotNamed: X_X"), "{e}");
}

fn header() -> Plan3Header {
    Plan3Header {
        generated_utc: "2026-12-07T00:00:00Z".into(),
        order: 2,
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

fn class(id: &str, status: ClassStatus) -> Plan3Class {
    Plan3Class {
        id: id.to_owned(),
        class_fields: id.split('_').map(str::to_owned).collect(),
        ghost_number: 0,
        field_kinds: BTreeMap::new(),
        stage: None,
        legs: Vec::new(),
        graphs: None,
        basis: None,
        status: Some(status),
        proof: None,
        refusal: None,
        before: None,
    }
}
