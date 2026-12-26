//! The final readers of class records and the direct method.
//!
//! - A direct class sum over one chunk (`gammaloop-contract-networks class-sum --chunk`) writes the constant
//!   `partial`; the reader of class records (`ClassRecordSource::add`) and so every binding refuse it by name
//!   (`PartialClassRecord`).
//! - The rehearsal binding (an order-1 run's merged outputs index) binds tagged records only: a direct class
//!   record under it is refused by name before any reading (`OutputsIndexOnDirectRecords`); a gate verdict is not
//!   refused that way, nor a tagged record under the index.

mod o2_run;

use std::io::Read;

use feynkit_renorm::{
    forest_keys::class_records::ClassRecordSource,
    networks::formats::{
        CLASS_RECORD_SCHEMA_V2, DIRECT_VALUE_FORM, PARTIAL_CONSTANT, is_direct_class_record,
    },
    spec::Model,
};
use serde_json::{Value, json};

fn run_model() -> String {
    let p = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/multiplet/sm1f_multiplet_exact_rank.json.gz");
    let mut s = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(p).unwrap())
        .read_to_string(&mut s)
        .unwrap();
    s
}

/// The synthetic record of `o2_run` made direct: the schema `/2`, the direct value form, the option and `constant`.
fn direct(text: &str, constant: &str) -> String {
    let mut v: Value = serde_json::from_str(text).unwrap();
    v["schema"] = json!(CLASS_RECORD_SCHEMA_V2);
    v["header"]["value_form"] = json!(DIRECT_VALUE_FORM);
    v["header"]["direct_option"] = json!("A");
    v["header"]["constant"] = json!(constant);
    v.to_string()
}

#[test]
fn a_partial_class_sum_is_refused_by_every_final_reader() {
    let model = Model::builtin("sm_one_family").unwrap();
    let model_text = run_model();
    let r = o2_run::run("direct_partial");
    let partial = direct(&r.records[0].1, PARTIAL_CONSTANT);
    let mut src = ClassRecordSource::new(&model, &model_text).unwrap();
    let e = src.add(&partial).unwrap_err().to_string();
    assert!(e.contains("PartialClassRecord"), "{e}");
    let b = o2_run::admit(&r.binding, 2).unwrap();
    let e = b
        .bind_records(&model, &model_text, &[(r.records[0].0.clone(), partial)])
        .err()
        .unwrap();
    assert!(e.contains("PartialClassRecord"), "the gate verdict's binding: {e}");
    // control: the same document with the constant complete is not refused as partial
    let mut src = ClassRecordSource::new(&model, &model_text).unwrap();
    let e = src.add(&direct(&r.records[0].1, "complete")).unwrap_err().to_string();
    assert!(!e.contains("PartialClassRecord"), "{e}");
}

#[test]
fn the_rehearsal_index_refuses_direct_records_by_name() {
    let model = Model::builtin("sm_one_family").unwrap();
    let model_text = run_model();
    let i = o2_run::index_run("direct_index");
    let b1 = o2_run::admit(&i.binding, 1).unwrap();
    let records: Vec<(String, String)> = i
        .records
        .iter()
        .map(|(path, text)| (path.clone(), direct(text, "complete")))
        .collect();
    assert!(records.iter().all(|(_, text)| is_direct_class_record(&serde_json::from_str(text).unwrap())));
    let e = b1.bind_records(&model, &model_text, &records).err().unwrap();
    assert!(e.starts_with("OutputsIndexOnDirectRecords"), "{e}");
    // one direct record among tagged ones is enough
    let mixed = vec![i.records[0].clone(), records[1].clone()];
    let e = b1.bind_records(&model, &model_text, &mixed).err().unwrap();
    assert!(e.starts_with("OutputsIndexOnDirectRecords") && e.contains(&records[1].0), "{e}");
    // controls: a tagged record under the index, and a direct record under a gate verdict, are not refused that way
    let e = b1.bind_records(&model, &model_text, &i.records[..1]).err().unwrap();
    assert!(!e.contains("OutputsIndexOnDirectRecords"), "{e}");
    let r = o2_run::run("direct_verdict");
    let b2 = o2_run::admit(&r.binding, 2).unwrap();
    let e = b2
        .bind_records(&model, &model_text, &[(r.records[0].0.clone(), direct(&r.records[0].1, "complete"))])
        .err()
        .unwrap();
    assert!(!e.contains("OutputsIndexOnDirectRecords"), "{e}");
}
