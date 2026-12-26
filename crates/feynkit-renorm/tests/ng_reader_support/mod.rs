//! Shared pieces of the tests of the tagged class-record reader for `sm_ng` (`ng_reader.rs`, `ng_decode.rs`): the
//! model file of the order-1 run (written here by the multiplet writer: the bytes whose digest is the records'
//! `model_file_sha256`), the port model `sm_ng` sampled at the step minimum of order 1, REAL class records of the run
//! (`tests/fixtures/ng_reader/`, gzip), and planted copies of them.
#![allow(dead_code)]

use std::collections::BTreeSet;
use std::io::Read;

use feynkit_renorm::{
    forest_keys::class_records::ClassRecordSource,
    functional::standard_legs,
    spec::{Model, SamplingSize},
    store::OrderStore,
    writer::{generations, index_rules::layout_options},
};
use serde_json::Value;

pub fn gz(path: &str) -> String {
    let raw = std::fs::read(std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(path)).expect("fixture");
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice()).read_to_string(&mut text).expect("gzip");
    text
}

/// The model file of the run, as the multiplet writer writes it.
pub fn model_text() -> String {
    static TEXT: std::sync::OnceLock<String> = std::sync::OnceLock::new();
    TEXT.get_or_init(written_model_text).clone()
}

fn written_model_text() -> String {
    let one = Model::builtin("sm_one_family").unwrap();
    let store = OrderStore::from_json(&one, &gz("tests/fixtures/multiplet/sm_one_family_store_T2_verified.json.gz")).unwrap();
    // The producers' fields the real path binds for the order-1 store with a symbolic N_g (prime offset
    // 0), declared as a binary's main declares them
    feynkit_renorm::certificate::set_producer_fields(&feynkit_renorm::certificate::engine_and_fit_window(0).unwrap());
    let w = generations::write(&one, &store, &layout_options(&one, "multiplet").unwrap(), Some(0)).unwrap();
    w.document.dumps(Some(1), false)
}

/// `sm_ng` sampled at the step minimum of order 1.
pub fn port() -> Model {
    let probe = Model::builtin_sampled("sm_ng", SamplingSize { minimum: 2, margin: 0 }).unwrap();
    let minimum = feynkit_renorm::classes::step_sampling_minimum(&probe, 1).unwrap().minimum;
    Model::builtin_sampled("sm_ng", SamplingSize { minimum, margin: 0 }).unwrap()
}

pub fn record(class: &str) -> Value {
    serde_json::from_str(&gz(&format!("tests/fixtures/ng_reader/{class}.class_record.json.gz"))).unwrap()
}

pub const CLASSES: [&str; 4] = ["B_B", "H_Hdag", "Q_Qbar", "Q_Ubar_H"];

/// The reader's refusal of a record copy as text (its `KeyError` display: `record: <NAME>: ...`).
pub fn refused_name(port: &Model, text: &str, v: &Value) -> String {
    let mut src = ClassRecordSource::new(port, text).unwrap();
    match src.add(&v.to_string()) {
        Err(e) => e.to_string(),
        Ok(class) => {
            let legs = standard_legs(port.fields(), &class).unwrap();
            src.class_atoms(&class, &legs).expect_err("refused at the decoding").to_string()
        }
    }
}

/// Every flavour text of a record (`by_invariant[].flavour`), with its value key.
pub fn flavour_texts(v: &Value) -> BTreeSet<String> {
    v["keys"]
        .as_array()
        .unwrap()
        .iter()
        .flat_map(|k| k["by_invariant"].as_array().unwrap().iter())
        .map(|iv| iv["flavour"].as_str().unwrap().to_owned())
        .collect()
}

/// Replaces `from` by `to` in every flavour text of a record copy.
pub fn replace_word(v: &Value, from: &str, to: &str) -> Value {
    let mut c = v.clone();
    for k in c["keys"].as_array_mut().unwrap() {
        for iv in k["by_invariant"].as_array_mut().unwrap() {
            let t = iv["flavour"].as_str().unwrap().replace(from, to);
            iv["flavour"] = Value::from(t);
        }
    }
    c
}

/// Sets the space of the generation slot of class leg `leg` (1-based) of a record copy.
pub fn set_generation_space(v: &mut Value, leg: usize, space: &str) {
    let slots = v["header"]["legs"][leg - 1]["slots"].as_array_mut().unwrap();
    let s = slots.iter_mut().find(|s| s["space"].as_str().unwrap().starts_with("gen.")).expect("a generation slot");
    s["space"] = Value::from(space);
}

