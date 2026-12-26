//! THE DECODING CHECK of the tagged class-record reader for `sm_ng` (`forest_keys::ng_decode`): on REAL class records
//! of the order-1 run, the reader's ASSEMBLED coefficients (what the fit consumes) agree with a witness assembled
//! from the written record at `N = 3` and at `N = 4` (the value sets of `ng_flavour_support`, the bytes of the
//! digest-bound files); the reader's planted exchange of two type-compatible trace words (`ReaderPlant::SwapTraces`)
//! and the erasure of the assembled coefficients (`ReaderPlant::EraseAssembled`: the sole non-zero coefficient of
//! `Q_Ubar_H`) fail the check at both sizes; a class whose words the trace plant does not touch passes. The run check
//! reads the records ONLY through the run's binding (its gate verdict and plan, fixtures of the run): a record of
//! another class in a class's place (`RecordNotTheBindings`), a missing record (`MissingClass`), a class the binding
//! does not name (`RecordNotNamed`), another pin (`BindingNotThePin`) are refused by name.

mod ng_flavour_support;
mod ng_reader_support;

use std::path::PathBuf;

use feynkit_renorm::{
    forest_keys::{
        class_records::{ClassRecordSource, ReaderPlant},
        ng_decode::{DecodeCheck, RunInput, check_run, decode_check, read_values},
    },
    functional::standard_legs,
    group_graphs::sha256_hex,
};
use ng_reader_support::*;

/// The values files of the check at `N = 3` and `N = 4` (the support module's sets; their bytes as the Rust
/// writers of `flavour_numeric` write them).
fn values_bytes(n: u32) -> Vec<u8> {
    let (v, name) = match n {
        3 => (ng_flavour_support::five_space_numeric(), "sm_ng_n3"),
        _ => (ng_flavour_support::five_space_numeric_n4(), "sm_ng_n4"),
    };
    let set = v["extensions"]["hepkit_renorm"]["index_model"]["values"][name].clone();
    (serde_json::to_string(&serde_json::json!({"name": name, "values": set})).unwrap() + "\n").into_bytes()
}

fn checked(c: &str, plant: ReaderPlant, values: &feynkit_renorm::forest_keys::ng_decode::DecodeValues) -> DecodeCheck {
    let text = model_text();
    let port = port();
    let mut src = ClassRecordSource::new(&port, &text).unwrap().with_plant(plant);
    let class = src.add(&record(c).to_string()).unwrap();
    let legs = standard_legs(port.fields(), &class).unwrap();
    decode_check(&src, &class, &legs, values).unwrap_or_else(|e| panic!("{c} {plant:?}: {e}"))
}

fn values(n: u32) -> feynkit_renorm::forest_keys::ng_decode::DecodeValues {
    let bytes = values_bytes(n);
    let v = read_values(&model_text(), &bytes, &sha256_hex(&bytes), "N_g").unwrap();
    assert_eq!(v.n, u64::from(n));
    v
}

fn genuine(n: u32) {
    let values = values(n);
    for c in CLASSES {
        let d = checked(c, ReaderPlant::None, &values);
        assert!(d.keys > 0 && d.parts > 0 && d.evaluations > 0, "{c} N={n}: {d:?}");
        assert_eq!(d.mismatches, 0, "{c} N={n}: {d:?}");
    }
}

#[test]
fn the_assembled_coefficients_agree_with_the_witness_at_n_3() {
    genuine(3);
}

#[test]
fn the_assembled_coefficients_agree_with_the_witness_at_n_4() {
    genuine(4);
}

#[test]
fn the_planted_readers_fail_the_check_at_both_sizes() {
    for n in [3, 4] {
        let values = values(n);
        // the trace exchange in the reader (inputs unchanged)
        let d = checked("H_Hdag", ReaderPlant::SwapTraces, &values);
        assert!(d.mismatches > 0, "N={n}: the trace plant must fail the check: {d:?}");
        // the mutation: the assembled coefficients erased after the flavour factors were decoded; the sole
        // non-zero coefficient of Q Ubar H
        let d = checked("Q_Ubar_H", ReaderPlant::EraseAssembled, &values);
        assert!(d.mismatches > 0, "N={n}: the erased coefficient must fail the check: {d:?}");
        // a plant that touches no word of a class is not seen there (the control of the control)
        assert_eq!(checked("Q_Ubar_H", ReaderPlant::SwapTraces, &values).mismatches, 0);
    }
}

/// A reader whose assembled terms are off by `1 + p1 p2` (right modulo the standard pair only) passes the standard
/// pair and fails the independent pair: the decoding check refuses `FieldsDisagree` by name (it would have passed
/// a check in the standard pair alone).
#[test]
fn a_reader_right_only_modulo_the_standard_pair_is_refused_fields_disagree() {
    let values = values(3);
    let text = model_text();
    let port = port();
    let mut src = ClassRecordSource::new(&port, &text)
        .unwrap()
        .with_plant(ReaderPlant::ScaleByStandardPair);
    let class = src.add(&record("Q_Ubar_H").to_string()).unwrap();
    let legs = standard_legs(port.fields(), &class).unwrap();
    let e = decode_check(&src, &class, &legs, &values).unwrap_err();
    assert!(e.contains("FieldsDisagree:"), "{e}");
    // control: the genuine reader passes the same class in every field
    assert_eq!(checked("Q_Ubar_H", ReaderPlant::None, &values).mismatches, 0);
}

/// A scratch directory of class records `<id>/class_record.json` (`records`: id -> the fixture class to write there).
fn records_dir(name: &str, records: &[(&str, &str)]) -> PathBuf {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("ng_decode_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    for (id, c) in records {
        std::fs::create_dir_all(dir.join(id)).unwrap();
        std::fs::write(dir.join(id).join("class_record.json"), gz(&format!("tests/fixtures/ng_reader/{c}.class_record.json.gz")))
            .unwrap();
    }
    dir
}

#[test]
fn records_are_bound_to_their_classes_through_the_run_binding() {
    let text = model_text();
    let port = port();
    let plan = gz("tests/fixtures/ng_reader/order1_plan.json.gz");
    let verdict = gz("tests/fixtures/ng_reader/order1_verdict.json.gz").into_bytes();
    let pin = sha256_hex(&verdict);
    let bytes = values_bytes(3);
    let values = read_values(&text, &bytes, &sha256_hex(&bytes), "N_g").unwrap();
    let ids: Vec<String> = CLASSES.iter().map(|c| (*c).to_owned()).collect();
    let run = |dir: &PathBuf, ids: &[String], pin: &str| {
        check_run(
            &RunInput {
                port: &port,
                model_text: &text,
                verdict: &verdict,
                verdict_pin: pin,
                plan_text: &plan,
                classes_dir: dir,
                ids: Some(ids),
                plant: ReaderPlant::None,
            },
            &values,
        )
    };
    // the genuine records: every class checked once, no mismatch
    let genuine: Vec<(&str, &str)> = CLASSES.iter().map(|c| (*c, *c)).collect();
    let dir = records_dir("genuine", &genuine);
    let r = run(&dir, &ids, &pin).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(r.total.classes, 4);
    assert_eq!(r.total.mismatches, 0);
    assert_eq!(r.plan_generated, 202);
    for (id, c) in &r.per_class {
        assert!(c.as_ref().is_ok_and(|d| d.mismatches == 0 && d.evaluations > 0), "{id}: {c:?}");
    }
    // another pin
    let e = run(&dir, &ids, &"0".repeat(64)).err().expect("refused");
    assert!(e.starts_with("BindingNotThePin"), "{e}");
    // the plant: the record of B_B in the place of Q_Ubar_H
    let dup: Vec<(&str, &str)> = vec![("B_B", "B_B"), ("H_Hdag", "H_Hdag"), ("Q_Qbar", "Q_Qbar"), ("Q_Ubar_H", "B_B")];
    let dir2 = records_dir("duplicate", &dup);
    let e = run(&dir2, &ids, &pin).err().expect("refused");
    assert!(e.contains("RecordNotTheBindings") && e.contains("Q_Ubar_H"), "{e}");
    // a missing record
    let dir3 = records_dir("missing", &genuine[..3]);
    let e = run(&dir3, &ids, &pin).err().expect("refused");
    assert!(e.contains("MissingClass") && e.contains("Q_Ubar_H"), "{e}");
    // a class the binding does not name
    let mut more = ids.clone();
    more.push("Q_Q_Q".into());
    let e = run(&dir, &more, &pin).err().expect("refused");
    assert!(e.contains("RecordNotNamed") && e.contains("Q_Q_Q"), "{e}");
    for d in [dir, dir2, dir3] {
        let _ = std::fs::remove_dir_all(d);
    }
}

/// The run check reads records only through a run's GATE VERDICT: the same records bound by a rehearsal index of
/// the run's classes (its own pin; it states no plan digest, so the plan's digest and rows would not be checked)
/// are refused `BindingKind`, before any record is read.
#[test]
fn the_run_check_refuses_a_rehearsal_index_binding_kind() {
    let text = model_text();
    let port = port();
    let plan = gz("tests/fixtures/ng_reader/order1_plan.json.gz");
    let verdict: serde_json::Value = serde_json::from_str(&gz("tests/fixtures/ng_reader/order1_verdict.json.gz")).unwrap();
    let groups: Vec<serde_json::Value> = verdict["classes"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|c| c["status"] == "generated")
        .map(|c| serde_json::json!({"id": c["id"], "state": "done", "sha256": c["class_record_sha256"]}))
        .collect();
    let index = serde_json::json!({ "groups": groups }).to_string().into_bytes();
    let pin = sha256_hex(&index);
    let bytes = values_bytes(3);
    let values = read_values(&text, &bytes, &sha256_hex(&bytes), "N_g").unwrap();
    let ids: Vec<String> = CLASSES.iter().map(|c| (*c).to_owned()).collect();
    let genuine: Vec<(&str, &str)> = CLASSES.iter().map(|c| (*c, *c)).collect();
    let dir = records_dir("index", &genuine);
    let e = check_run(
        &RunInput {
            port: &port,
            model_text: &text,
            verdict: &index,
            verdict_pin: &pin,
            plan_text: &plan,
            classes_dir: &dir,
            ids: Some(&ids),
            plant: ReaderPlant::None,
        },
        &values,
    )
    .err()
    .expect("refused");
    assert!(e.starts_with("BindingKind:") && e.contains("rehearsal"), "{e}");
    let _ = std::fs::remove_dir_all(dir);
}

/// In selected-class mode the classes checked are exactly the ids asked for (`ClassCount` otherwise).
#[test]
fn selected_classes_are_the_classes_checked_class_count() {
    use feynkit_renorm::forest_keys::ng_decode::selected_classes_seen;
    let ids: Vec<String> = vec!["B_B".into(), "Q_Qbar".into()];
    let seen = |x: &[&str]| x.iter().map(|s| (*s).to_owned()).collect::<std::collections::BTreeSet<String>>();
    assert!(selected_classes_seen(&ids, &seen(&["B_B", "Q_Qbar"])).is_ok());
    let e = selected_classes_seen(&ids, &seen(&["B_B"])).unwrap_err();
    assert!(e.starts_with("ClassCount:") && e.contains("Q_Qbar"), "{e}");
    let e = selected_classes_seen(&ids, &seen(&["B_B", "Q_Qbar", "H_Hdag"])).unwrap_err();
    assert!(e.starts_with("ClassCount:") && e.contains("H_Hdag"), "{e}");
}

/// The witness's power of N_g sums the word's power and the dimension factor without overflow
/// (`UnboundDimension` beyond u32, and for another symbol).
#[test]
fn the_witness_power_is_checked_unbound_dimension() {
    use feynkit_renorm::flavour_words::FlavourFactor;
    use feynkit_renorm::forest_keys::ng_decode::witness_power;
    let w = FlavourFactor::parse("N_g^2 [y_u y_u^dag]_(0,0)").unwrap();
    let df = |s: &str, p: u32| [(s.to_owned(), p)].into_iter().collect::<std::collections::BTreeMap<String, u32>>();
    assert_eq!(witness_power(&w, &df("N_g", 3), "N_g", "Q_Qbar"), Ok(5));
    let e = witness_power(&w, &df("N_g", u32::MAX - 1), "N_g", "Q_Qbar").unwrap_err();
    assert!(e.starts_with("UnboundDimension:") && e.contains("beyond u32"), "{e}");
    let e = witness_power(&w, &df("N_x", 1), "N_g", "Q_Qbar").unwrap_err();
    assert!(e.starts_with("UnboundDimension:") && e.contains("N_x"), "{e}");
}
