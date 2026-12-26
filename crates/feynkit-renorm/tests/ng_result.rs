//! THE RESULT FILE `feynkit-renorm-d18-result/3` (`feynkit_renorm::ng_result::write_result`). Inputs: the fixture store
//! `tests/fixtures/ng_store_o1/sm_ng_store_o1.json.gz` (the bytes of the order-1 store), a step record SYNTHESIZED here
//! that states the store's digest (a fixture, not the run's record), the run's model file (written here by the writer,
//! `ng_reader_support::model_text`), and a stand-in producer binary digest listed in a stand-in `SHA256SUMS`. The file
//! is written twice with the same bytes, in its canonical serialisation, with the agreed entries, every agreed key in
//! exactly one of the two slot lists, and the six slot digests of the store pinned (computed here from the stored
//! strings AND written as literals). Every refusal is planted by name on a private copy, and no other refusal fires
//! first (the planted name is asserted exactly; the checks run in a fixed order). The plant of `WriterUnidentified` is
//! the crate's unit test `ng_result::tests` (its seam is crate-private); here the field's value is asserted.
//!
//! These tests need a build that knows its commit (`GAMMALOOP_ID`, set when it is built). In another build each of them
//! asserts only that the writer refuses, by that name, and says that the rest was not tested.

mod ng_reader_support;

use std::collections::BTreeMap;
use std::io::Read;

use feynkit_renorm::build_identity::{build_commit, is_full_commit};
use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::index_model::canonical_json_bytes;
use feynkit_renorm::ng_result::{
    AGREED_ENTRY_MISSING, AGREED_KEY_MISSING, DIGEST_MISMATCH, DIRECT_VALUE_FORM, ENTRY_ORDER_DISAGREES, FORMAT, INPUT,
    MODEL_UNBOUND, OUTSIDE_AGREED_LIST, PRODUCER_UNBOUND, RECORD_COPIES_DISAGREE, RECORD_NOT_FINAL, ResultInputs, SCHEME_UNKNOWN,
    UNVERIFIED_FITS, WRITER_UNIDENTIFIED, write_atomically, write_result,
};
use serde_json::{Value, json};

/// The sha256 of the fixture store's bytes (the adopted order-1 store of `sm_ng`).
const FIXTURE_SHA256: &str = "f31d869cad8194c4bb415e4bdd7f21ffa92dc6a8fba598bc25171dd4efb1e03f";

/// The six slot digests of the order-1 store (from the store's bytes): the sha256 of each STORED string,
/// JSON-decoded, UTF-8.
const F31D869C_SLOTS: [(&str, u64, i64, &str); 6] = [
    ("deltaS1", 0, -1, "81be3fbeeea497557e45030020ee762a175b50b412e8025030c5dadb408aba82"),
    ("DeltaS1", 0, 0, "3141597e97f3d31aa854969e43166a318df9ebe110fc9e8d63f6186b5f747f2b"),
    ("deltaS1_eta", 0, -1, "ae1cc0db1709f949edc82e9df4257cf041da4cd826f733973e1fc2d10f4af033"),
    ("hatDelta1", 0, 0, "b683941b2d3c52531293c46b09d3a7344957f5900e5c836b1e050f1e340621c7"),
    ("Lambda1", 0, -1, "84166b2bdfbeb646659bbff89bba98668b92b40fac0902af868ea873cf246004"),
    ("Lambda1", 1, -1, "b9ed9ecdfbbdc7f346f6479b6e7409a43fd10a08745654d7d4cb921af85cfe43"),
];

/// The six zero slots of the order-1 store (stored, the string `"0"`).
const F31D869C_ZERO: [(&str, u64, i64); 6] =
    [("E1", 0, 0), ("E1", 1, 0), ("deltaS1_eta", 1, -1), ("deltaS1_eta", 2, -1), ("hatDelta1", 1, 0), ("Lambda1", 2, -1)];

/// The run's model file as the multiplet writer writes it (`ng_reader_support::model_text`): the writer reads the store
/// on the record's port model as `ng_result::bind_model` admits it on this file, so a stand-in file is refused
/// `ModelUnbound`.
fn model_file() -> &'static [u8] {
    static M: std::sync::OnceLock<Vec<u8>> = std::sync::OnceLock::new();
    M.get_or_init(|| ng_reader_support::model_text().into_bytes())
}

/// The stand-in producer's build commit, and the short commit that names its sums' directory.
const PRODUCER_COMMIT: &str = "0123456789abcdef0123456789abcdef01234567";
const SUMS_DIR: &str = "0123456789";
const BINARY_NAME: &str = "feynkit-mu-ladder";

/// The closed list's producer.
const OLD_PRODUCER: &str = "19a90584279f403f2e2c32b08c1d402a84312fcf";

/// The bytes of a `SHA256SUMS` file as a producer writes it (sha256 [`SUMS_SHA256`]): three binaries of one build, only
/// one of which ran the step.
const SUMS: &str = "1111111111111111111111111111111111111111111111111111111111111111  feynkit-mu-ladder
2222222222222222222222222222222222222222222222222222222222222222  feynkit-bases
3333333333333333333333333333333333333333333333333333333333333333  feynkit-ng-compare
";
const SUMS_SHA256: &str = "8510bf2ee4e2c28133745e33c936e20e8f01d1bdcedfc1df0bc69b9aec1a360f";

fn store_bytes() -> Vec<u8> {
    let raw = std::fs::read(std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/ng_store_o1/sm_ng_store_o1.json.gz"))
        .expect("the fixture store");
    let mut out = Vec::new();
    flate2::read::GzDecoder::new(raw.as_slice()).read_to_end(&mut out).expect("gzip");
    out
}

fn store_value() -> Value {
    serde_json::from_slice(&store_bytes()).expect("the fixture store is JSON")
}

fn producer_sha256() -> String {
    sha256_hex(b"a stand-in for the producer's binary")
}

/// The producer's side of the inputs: the binary's sha256 and name, the sums' bytes and directory.
#[derive(Clone)]
struct Producer {
    sha256: String,
    name: String,
    sums: Vec<u8>,
    dir: String,
}

fn producer() -> Producer {
    Producer {
        sha256: producer_sha256(),
        name: BINARY_NAME.into(),
        sums: format!("{}  feynkit-bases\n{}  {BINARY_NAME}\n", sha256_hex(b"another binary"), producer_sha256()).into_bytes(),
        dir: SUMS_DIR.into(),
    }
}

/// A step record that binds `store` (its sha256), the run's model file, and digests for the producer's inputs, with
/// the copies, the completeness and the bases admission that the project's ledger of step records reads.
fn record_for(store: &[u8], order: u32, target: u32) -> Value {
    let doc: Value = serde_json::from_slice(store).expect("JSON");
    let d = |s: &str| sha256_hex(s.as_bytes());
    let bases = json!({"breaking": d("breaking"), "counterterm": d("counterterm"), "singular": d("singular")});
    json!({
        "pass": true,
        "provenance": {"final": true, "records_binding": "gate verdict", "records_binding_pin": d("verdict")},
        "order": order, "target": target,
        "header": {"port_model": doc["header"]["model"], "tool": "feynkit-mu-ladder order-step",
                   "build_commit": PRODUCER_COMMIT, "model_file_sha256": sha256_hex(model_file()),
                   "plan_sha256": d("plan"), "binding": {"kind": "gate verdict", "pin": d("verdict"), "sha256": d("verdict")},
                   "lower_store_sha256": null,
                   "bases_sha256": bases, "port_sampling": {"loop_order": order, "margin": 0},
                   "bases_sampling": {"files": bases}},
        "inputs": {
            "binding": {"kind": "gate verdict", "pin": d("verdict")},
            "plan": {"sha256": d("plan")},
            "model": {"sha256": sha256_hex(model_file())},
            "bases": bases,
            "component_model": null,
        },
        "completeness": {"named_by_the_binding": 3, "records_read_and_verified": 3,
                         "rows_against_the_plan": {"one_to_one": true, "plan_classes": 4, "rows": 4}},
        "proved_empty": [{"class": "f1 f2"}],
        "solve_admission": {"order": order, "value_form": "bmhv_blocks/2"},
        "store": {"sha256": sha256_hex(store)},
        "fit_verification": {"fits": 6, "verified": 6, "unverified": 0},
    })
}

fn bytes(v: &Value) -> Vec<u8> {
    serde_json::to_vec_pretty(v).unwrap()
}

/// [`write_result`] on a record, a store and a producer; the record's pin is the sha256 of its bytes unless `pin` is
/// given.
fn write_by(record: &Value, store: &[u8], pin: Option<&str>, model: &[u8], p: &Producer) -> Result<Vec<u8>, String> {
    let rec = bytes(record);
    let own = sha256_hex(&rec);
    write_result(&ResultInputs {
        step_record: &rec,
        step_record_sha256: pin.unwrap_or(&own),
        store,
        model_file: model,
        producer_binary_sha256: &p.sha256,
        producer_binary_name: &p.name,
        producer_sums: &p.sums,
        producer_sums_dir: &p.dir,
    })
    .map_err(|e| e.to_string())
}

fn write(record: &Value, store: &[u8], pin: Option<&str>, model: &[u8]) -> Result<Vec<u8>, String> {
    write_by(record, store, pin, model, &producer())
}

/// A planted store (a private copy, edited) with a record that states its digest: only the planted defect differs.
fn planted(edit: impl FnOnce(&mut Value)) -> (Value, Vec<u8>) {
    let mut v = store_value();
    edit(&mut v);
    let s = bytes(&v);
    (record_for(&s, 1, 2), s)
}

/// Whether this build knows its commit. A result file states the full commit of its writer, so a build without one writes
/// none: it refuses a good record and a good store as [`WRITER_UNIDENTIFIED`], which is asserted here.
fn identified() -> bool {
    if is_full_commit(build_commit()) {
        return true;
    }
    let store = store_bytes();
    refused(write(&record_for(&store, 1, 2), &store, None, model_file()), WRITER_UNIDENTIFIED);
    eprintln!("NOT TESTED: all but this refusal needs a build with GAMMALOOP_ID (a full commit)");
    false
}

fn refused(result: Result<Vec<u8>, String>, name: &str) -> String {
    let e = result.expect_err("a planted defect is refused");
    assert_eq!(e.split(':').next(), Some(name), "refused by another name than {name}: {e}");
    e
}

fn remove_entry(v: &mut Value, name: &str) {
    v["entries"].as_array_mut().unwrap().retain(|e| e["name"] != name);
    v["header"]["windows"].as_object_mut().unwrap().remove(name);
}

fn entry_mut<'v>(v: &'v mut Value, name: &str) -> &'v mut Value {
    v["entries"].as_array_mut().unwrap().iter_mut().find(|e| e["name"] == name).unwrap()
}

/// The stored strings of the fixture, by (entry, key text), read here without the library.
fn stored_strings() -> BTreeMap<(String, String), String> {
    let mut out = BTreeMap::new();
    for e in store_value()["entries"].as_array().unwrap() {
        for (k, v) in e["laurent"].as_object().unwrap() {
            out.insert((e["name"].as_str().unwrap().to_owned(), k.clone()), v.as_str().unwrap().to_owned());
        }
    }
    out
}

fn key_text(r: u64, e: i64) -> String {
    if r == 0 { e.to_string() } else { format!("{r},{e}") }
}

#[test]
fn the_file_is_written_twice_with_the_same_bytes_in_its_canonical_form() {
    if !identified() {
        return;
    }
    let store = store_bytes();
    assert_eq!(sha256_hex(&store), FIXTURE_SHA256, "the fixture is the adopted store");
    let record = record_for(&store, 1, 2);
    let first = write(&record, &store, None, model_file()).unwrap();
    let second = write(&record, &store, None, model_file()).unwrap();
    assert_eq!(first, second, "the same inputs, the same bytes");
    let doc: Value = serde_json::from_slice(&first).unwrap();
    let mut canonical = canonical_json_bytes(&doc);
    canonical.push(b'\n');
    assert_eq!(canonical, first, "the file is its canonical serialisation");
    assert_eq!(doc["format"], FORMAT);
    assert_eq!(FORMAT, "feynkit-renorm-d18-result/3");
    let top: Vec<&str> = doc.as_object().unwrap().keys().map(String::as_str).collect();
    assert_eq!(top, ["entries", "format", "identity", "limit", "slots", "writer", "zero_slots"]);
    let id = &doc["identity"];
    let members: Vec<&str> = id.as_object().unwrap().keys().map(String::as_str).collect();
    assert_eq!(members, ["fit_verification", "model", "order", "producer", "scheme", "scheme_stamp", "step_record_sha256",
        "store_sha256", "target", "x_l"]);
    assert_eq!((id["order"].as_u64(), id["target"].as_u64()), (Some(1), Some(2)));
    assert_eq!((id["scheme"].as_str(), id["scheme_stamp"].as_str()), (Some("tagged"), Some("bmhv_blocks/2")));
    assert_eq!(id["store_sha256"], FIXTURE_SHA256);
    assert_eq!(id["step_record_sha256"], sha256_hex(&bytes(&record)));
    assert_eq!(id["model"]["file_sha256"], sha256_hex(model_file()));
    assert_eq!(id["model"]["name"], store_value()["header"]["model"]);
    assert_eq!(id["x_l"]["sha256"], record["inputs"]["binding"]["pin"]);
    assert_eq!(id["x_l"]["binding_kind"], "gate verdict");
    assert_eq!(id["x_l"]["plan_sha256"], record["inputs"]["plan"]["sha256"]);
    assert_eq!(id["x_l"]["bases_sha256"], record["inputs"]["bases"]);
    let bases: Vec<&str> = id["x_l"]["bases_sha256"].as_object().unwrap().keys().map(String::as_str).collect();
    assert_eq!(bases, ["breaking", "counterterm", "singular"]);
    assert_eq!(id["x_l"]["component_model_sha256"], Value::Null);
    assert_eq!(id["x_l"]["lower_store_sha256"], Value::Null);
    let p = producer();
    // The binary's sha256 left the form; the binding stays a rule of the writer
    assert_eq!(id["producer"], json!({"build_commit": PRODUCER_COMMIT,
        "sums_sha256": sha256_hex(&p.sums), "tool": "feynkit-mu-ladder order-step"}));
    assert_eq!(id["fit_verification"], json!({"fits": 6, "stated": true, "unverified": 0, "verified": 6}));
    // the writer is always a full commit, this build's
    let w = doc["writer"]["build_commit"].as_str().unwrap();
    assert!(feynkit_renorm::build_identity::is_full_commit(w), "{w}");
    assert_eq!(w, feynkit_renorm::build_identity::build_commit());
    assert_eq!(doc["writer"]["tool"], "feynkit_renorm::ng_result::write_result");
    // the agreed list of order 1 at target 2, tagged (order_entries(1, 2)), in its order
    let entries: Vec<&str> = doc["entries"].as_array().unwrap().iter().map(|e| e.as_str().unwrap()).collect();
    assert_eq!(entries, ["deltaS1", "DeltaS1", "E1", "deltaS1_eta", "hatDelta1", "Lambda1"]);
    // every agreed key in exactly one list, by entry in the order of `entries`, then by (r, e)
    let row = |x: &Value| (x["entry"].as_str().unwrap().to_owned(), x["key"][0].as_u64().unwrap(), x["key"][1].as_i64().unwrap());
    let slots: Vec<_> = doc["slots"].as_array().unwrap().iter().map(row).collect();
    let zero: Vec<_> = doc["zero_slots"].as_array().unwrap().iter().map(row).collect();
    let expect: Vec<_> = F31D869C_SLOTS.iter().map(|(n, r, e, _)| (n.to_string(), *r, *e)).collect();
    assert_eq!(slots, expect);
    let expect_zero: Vec<_> = F31D869C_ZERO.iter().map(|(n, r, e)| (n.to_string(), *r, *e)).collect();
    assert_eq!(zero, expect_zero);
    // each slot digest is the sha256 of the STORED string; computed here AND the literal; both agree
    let stored = stored_strings();
    for (x, (n, r, e, literal)) in doc["slots"].as_array().unwrap().iter().zip(F31D869C_SLOTS) {
        let computed = sha256_hex(stored[&(n.to_owned(), key_text(r, e))].as_bytes());
        assert_eq!(computed, literal, "{n} ({r}, {e}): the literal is the stored string's sha256");
        assert_eq!(x["sha256"], literal, "{n} ({r}, {e})");
    }
    for (n, r, e) in F31D869C_ZERO {
        assert_eq!(stored[&(n.to_owned(), key_text(r, e))], "0", "{n} ({r}, {e}) is stored as \"0\"");
    }
}

#[test]
fn a_record_of_the_closed_list_without_fit_verification_is_written_as_not_stated() {
    if !identified() {
        return;
    }
    let store = store_bytes();
    let mut record = record_for(&store, 1, 2);
    record.as_object_mut().unwrap().remove("fit_verification");
    record["header"]["build_commit"] = json!(OLD_PRODUCER);
    let p = Producer { dir: "19a9058427".into(), ..producer() };
    let doc: Value = serde_json::from_slice(&write_by(&record, &store, None, model_file(), &p).unwrap()).unwrap();
    assert_eq!(doc["identity"]["fit_verification"], json!({"fits": null, "stated": false, "unverified": null, "verified": null}));
    assert_eq!(doc["identity"]["producer"]["build_commit"], OLD_PRODUCER);
}

#[test]
fn input_a_record_that_is_not_json() {
    if !identified() {
        return;
    }
    let store = store_bytes();
    let p = producer();
    let e = write_result(&ResultInputs {
        step_record: b"not JSON",
        step_record_sha256: &sha256_hex(b"not JSON"),
        store: &store,
        model_file: model_file(),
        producer_binary_sha256: &p.sha256,
        producer_binary_name: &p.name,
        producer_sums: &p.sums,
        producer_sums_dir: &p.dir,
    })
    .unwrap_err();
    assert_eq!(e.name, INPUT, "{e}");
}

/// Every field of the record is read before check 1: a record without `inputs.plan.sha256`, with a wrong pin and a
/// store with an entry outside the agreed list, is refused `Input`.
#[test]
fn input_every_record_field_is_read_before_the_first_check() {
    if !identified() {
        return;
    }
    let (mut record, s) = planted(|v| {
        let mut a = v["entries"].as_array().unwrap().iter().find(|e| e["name"] == "E1").unwrap().clone();
        a["name"] = json!("a1");
        v["entries"].as_array_mut().unwrap().push(a);
    });
    record["inputs"]["plan"].as_object_mut().unwrap().remove("sha256");
    let e = refused(write(&record, &s, Some(&sha256_hex(b"another record")), model_file()), INPUT);
    assert!(e.contains("inputs.plan.sha256"), "{e}");
}

/// An `Input` from the library's store reader (a header member it does not know).
#[test]
fn input_the_librarys_store_reader_refuses() {
    if !identified() {
        return;
    }
    let (record, s) = planted(|v| v["header"]["a_planted_member"] = json!(true));
    let e = refused(write(&record, &s, None, model_file()), INPUT);
    assert!(e.contains("the store:"), "{e}");
}

/// [`write_result`] on the BYTES of a step record, pinned by their own sha256, and a store.
fn write_raw(record: &[u8], store: &[u8]) -> Result<Vec<u8>, String> {
    let p = producer();
    write_result(&ResultInputs {
        step_record: record,
        step_record_sha256: &sha256_hex(record),
        store,
        model_file: model_file(),
        producer_binary_sha256: &p.sha256,
        producer_binary_name: &p.name,
        producer_sums: &p.sums,
        producer_sums_dir: &p.dir,
    })
    .map_err(|e| e.to_string())
}

/// `doc` with `text` inserted right after the first occurrence of `after`.
fn inserted(doc: &[u8], after: &[u8], text: &str) -> Vec<u8> {
    let at = doc.windows(after.len()).position(|w| w == after).expect("the anchor") + after.len();
    [&doc[..at], text.as_bytes(), &doc[at..]].concat()
}

/// What the writer did with a plant, printed before the assertion.
fn outcome(result: &Result<Vec<u8>, String>) -> String {
    match result {
        Ok(b) => format!("ADMITTED: the file's bytes were written ({} bytes, sha256 {})", b.len(), sha256_hex(b)),
        Err(e) => format!("REFUSED {e}"),
    }
}

/// A STORE in which the member `"-1"` of `deltaS1`'s `laurent` occurs twice, its first copy `"0"` and its LAST copy
/// the stored string, so that serde_json (which keeps the last copy) reads the genuine store. The record states the
/// planted store's sha256 and is pinned by its own. Refused `Input` (json-strict's `duplicate_member`).
#[test]
fn input_a_store_with_a_laurent_member_twice_its_last_copy_genuine() {
    if !identified() {
        return;
    }
    let genuine = store_value();
    assert_eq!(genuine["entries"][0]["name"], "deltaS1");
    assert!(genuine["entries"][0]["laurent"]["-1"].is_string());
    let s = inserted(&bytes(&genuine), b"\"laurent\": {", "\"-1\": \"0\",");
    let last_wins: Value = serde_json::from_slice(&s).expect("serde_json reads the planted store");
    assert_eq!(last_wins, genuine, "under serde_json's last-wins reading the planted store is the genuine one");
    let record = record_for(&s, 1, 2);
    let result = write(&record, &s, None, model_file());
    println!("(s) {}", outcome(&result));
    let e = refused(result, INPUT);
    assert!(e.contains("the store is not JSON: duplicate_member at \"/entries/0/laurent/-1\""), "{e}");
    assert!(e.contains("the member \"-1\""), "{e}");
}

/// A STEP RECORD in which `pass` occurs twice, its first copy `false` and its LAST copy the genuine `true`, so that
/// serde_json (which keeps the last copy) reads the genuine record. It is pinned by the sha256 of its own bytes and
/// states the genuine store's. Refused `Input` (json-strict's `duplicate_member`).
#[test]
fn input_a_step_record_with_pass_twice_its_last_copy_genuine() {
    if !identified() {
        return;
    }
    let store = store_bytes();
    let genuine = record_for(&store, 1, 2);
    assert_eq!(genuine["pass"], json!(true));
    let rec = inserted(&bytes(&genuine), b"{", "\"pass\": false,");
    let last_wins: Value = serde_json::from_slice(&rec).expect("serde_json reads the planted record");
    assert_eq!(last_wins, genuine, "under serde_json's last-wins reading the planted record is the genuine one");
    let result = write_raw(&rec, &store);
    println!("(r) {}", outcome(&result));
    let e = refused(result, INPUT);
    assert!(e.contains("the step record is not JSON: duplicate_member at \"/pass\""), "{e}");
    assert!(e.contains("the member \"pass\""), "{e}");
}

#[test]
fn digest_mismatch_the_step_record_the_store_the_model_file_the_store_target_the_model_name() {
    if !identified() {
        return;
    }
    let store = store_bytes();
    let record = record_for(&store, 1, 2);
    // the record is not the pinned one
    refused(write(&record, &store, Some(&sha256_hex(b"another record")), model_file()), DIGEST_MISMATCH);
    // the store's bytes are not those the record states (one more byte, still JSON)
    let mut other = store.clone();
    other.push(b'\n');
    refused(write(&record, &other, None, model_file()), DIGEST_MISMATCH);
    // the model file is not the record's
    refused(write(&record, &store, None, b"another model file"), DIGEST_MISMATCH);
    // the record states another target than the store's header
    let e = refused(write(&record_for(&store, 1, 3), &store, None, model_file()), DIGEST_MISMATCH);
    assert!(e.contains("target"), "{e}");
    // the record states another model name than the store's header
    let mut record = record_for(&store, 1, 2);
    record["header"]["port_model"] = json!("another_model");
    let e = refused(write(&record, &store, None, model_file()), DIGEST_MISMATCH);
    assert!(e.contains("another_model"), "{e}");
}

/// The project's ledger of step records (`ng_compare::Ledger::from_step_record`) is the check after the pin; its
/// refusal is named `RecordNotFinal`, its text kept.
#[test]
fn record_not_final_by_the_ledger_provenance_pass_completeness_bases_admission() {
    if !identified() {
        return;
    }
    let store = store_bytes();
    let mut record = record_for(&store, 1, 2);
    record["provenance"]["final"] = json!(false);
    refused(write(&record, &store, None, model_file()), RECORD_NOT_FINAL);
    let mut record = record_for(&store, 1, 2);
    record["pass"] = json!(false);
    refused(write(&record, &store, None, model_file()), RECORD_NOT_FINAL);
    // 2 of 3 records read and verified; the bases' manifest digest not the decoded one
    let mut record = record_for(&store, 1, 2);
    record["completeness"]["records_read_and_verified"] = json!(2);
    let e = refused(write(&record, &store, None, model_file()), RECORD_NOT_FINAL);
    assert!(e.contains("class_ledger") && e.contains("incomplete"), "{e}");
    let mut record = record_for(&store, 1, 2);
    record["header"]["bases_sampling"]["files"]["breaking"] = json!(sha256_hex(b"planted"));
    let e = refused(write(&record, &store, None, model_file()), RECORD_NOT_FINAL);
    assert!(e.contains("bases_sampling"), "{e}");
}

/// The copies inside the record.
#[test]
fn record_copies_disagree_binding_pin_bases_model_sha256() {
    if !identified() {
        return;
    }
    let store = store_bytes();
    // inputs.binding.pin planted, inputs.bases = {}
    let mut record = record_for(&store, 1, 2);
    record["inputs"]["binding"]["pin"] = json!(sha256_hex(b"planted"));
    record["inputs"]["bases"] = json!({});
    let e = refused(write(&record, &store, None, model_file()), RECORD_COPIES_DISAGREE);
    assert!(e.contains("records_binding_pin"), "{e}");
    let mut record = record_for(&store, 1, 2);
    record["inputs"]["bases"] = json!({});
    let e = refused(write(&record, &store, None, model_file()), RECORD_COPIES_DISAGREE);
    assert!(e.contains("keys"), "{e}");
    // a fourth key in every copy (the ledger's bases admission compares header.bases_sampling.files with
    // header.bases_sha256, so both carry it)
    let mut record = record_for(&store, 1, 2);
    record["inputs"]["bases"]["extra"] = json!(sha256_hex(b"extra"));
    record["header"]["bases_sha256"]["extra"] = json!(sha256_hex(b"extra"));
    record["header"]["bases_sampling"]["files"]["extra"] = json!(sha256_hex(b"extra"));
    let e = refused(write(&record, &store, None, model_file()), RECORD_COPIES_DISAGREE);
    assert!(e.contains("keys"), "{e}");
    let mut record = record_for(&store, 1, 2);
    record["header"]["bases_sha256"]["singular"] = json!(sha256_hex(b"planted"));
    record["header"]["bases_sampling"]["files"]["singular"] = json!(sha256_hex(b"planted"));
    let e = refused(write(&record, &store, None, model_file()), RECORD_COPIES_DISAGREE);
    assert!(e.contains("header.bases_sha256"), "{e}");
    let mut record = record_for(&store, 1, 2);
    record["header"]["model_file_sha256"] = json!(sha256_hex(b"planted"));
    let e = refused(write(&record, &store, None, model_file()), RECORD_COPIES_DISAGREE);
    assert!(e.contains("header.model_file_sha256"), "{e}");
    // Header.plan_sha256 is not inputs.plan.sha256
    let mut record = record_for(&store, 1, 2);
    record["header"]["plan_sha256"] = json!(sha256_hex(b"planted"));
    let e = refused(write(&record, &store, None, model_file()), RECORD_COPIES_DISAGREE);
    assert!(e.contains("header.plan_sha256"), "{e}");
    // The header's binding pin (and sha256) is not inputs.binding.pin
    let mut record = record_for(&store, 1, 2);
    record["header"]["binding"]["pin"] = json!(sha256_hex(b"planted"));
    record["header"]["binding"]["sha256"] = json!(sha256_hex(b"planted"));
    let e = refused(write(&record, &store, None, model_file()), RECORD_COPIES_DISAGREE);
    assert!(e.contains("header.binding.pin"), "{e}");
    let mut record = record_for(&store, 1, 2);
    record["header"]["binding"]["sha256"] = json!(sha256_hex(b"planted"));
    let e = refused(write(&record, &store, None, model_file()), RECORD_COPIES_DISAGREE);
    assert!(e.contains("header.binding.sha256"), "{e}");
}

/// The producer binary is bound by its `SHA256SUMS` and the record's build commit.
#[test]
fn producer_unbound_binary_sums_commit() {
    if !identified() {
        return;
    }
    let store = store_bytes();
    let record = record_for(&store, 1, 2);
    // The "producer binary" is the model file
    let p = Producer { sha256: sha256_hex(model_file()), ..producer() };
    refused(write_by(&record, &store, None, model_file(), &p), PRODUCER_UNBOUND);
    // a sums file that does not list the binary
    let p = Producer { sums: format!("{}  feynkit-bases\n", sha256_hex(b"another binary")).into_bytes(), ..producer() };
    refused(write_by(&record, &store, None, model_file(), &p), PRODUCER_UNBOUND);
    // the binary listed under another name
    let p = Producer { name: "feynkit-ng-compare".into(), ..producer() };
    refused(write_by(&record, &store, None, model_file(), &p), PRODUCER_UNBOUND);
    // the record's build commit does not start with the sums' directory
    let p = Producer { dir: "fedcba9876".into(), ..producer() };
    let e = refused(write_by(&record, &store, None, model_file(), &p), PRODUCER_UNBOUND);
    assert!(e.contains("header.build_commit"), "{e}");
    // the record's build commit is not a full commit
    let mut short = record_for(&store, 1, 2);
    short["header"]["build_commit"] = json!(SUMS_DIR);
    refused(write(&short, &store, None, model_file()), PRODUCER_UNBOUND);
    // the sums' directory is not a short commit
    let p = Producer { dir: "bin".into(), ..producer() };
    refused(write_by(&record, &store, None, model_file(), &p), PRODUCER_UNBOUND);
    // Two equal lines for the binary's name
    let mut sums = producer().sums;
    sums.extend(format!("{}  {BINARY_NAME}\n", producer_sha256()).bytes());
    let p = Producer { sums, ..producer() };
    let e = refused(write_by(&record, &store, None, model_file(), &p), PRODUCER_UNBOUND);
    assert!(e.contains("not exactly"), "{e}");
}

/// With the real sums file, the binary must be the one the record's `header.tool` names (its first word), listed
/// there exactly once with the binary's sha256.
#[test]
fn producer_unbound_another_binary_of_the_real_sums_file() {
    if !identified() {
        return;
    }
    assert_eq!(sha256_hex(SUMS.as_bytes()), SUMS_SHA256, "the sums file is the pinned one");
    let store = store_bytes();
    let mut record = record_for(&store, 1, 2);
    record["header"]["build_commit"] = json!(OLD_PRODUCER);
    let real = |name: &str, sha: &str| Producer { sha256: sha.into(), name: name.into(), sums: SUMS.as_bytes().to_vec(), dir: "19a9058427".into() };
    // control: the binary that ran the step
    let doc: Value = serde_json::from_slice(
        &write_by(&record, &store, None, model_file(), &real("feynkit-mu-ladder", "1111111111111111111111111111111111111111111111111111111111111111")).unwrap(),
    )
    .unwrap();
    assert_eq!(doc["identity"]["producer"]["sums_sha256"], SUMS_SHA256);
    assert!(doc["identity"]["producer"].get("binary_sha256").is_none());
    // Another binary of the same sums file, listed under its own name
    for (name, sha) in [
        ("feynkit-ng-compare", "3333333333333333333333333333333333333333333333333333333333333333"),
        ("feynkit-bases", "2222222222222222222222222222222222222222222222222222222222222222"),
    ] {
        let e = refused(write_by(&record, &store, None, model_file(), &real(name, sha)), PRODUCER_UNBOUND);
        assert!(e.contains("header.tool"), "{e}");
    }
    // a binary named feynkit-mu-ladder whose bytes are not those the sums list
    let e = refused(write_by(&record, &store, None, model_file(), &real("feynkit-mu-ladder", &sha256_hex(b"other bytes"))), PRODUCER_UNBOUND);
    assert!(e.contains("not exactly"), "{e}");
}

/// An order-1 record states no lower store; at order 2 every copy of the lower store's sha256 agrees (refused
/// `RecordCopiesDisagree`).
#[test]
fn record_copies_disagree_lower_store_at_order_1_and_2() {
    if !identified() {
        return;
    }
    let store = store_bytes();
    // o1_lower_store
    let mut record = record_for(&store, 1, 2);
    record["inputs"]["lower_store"] = json!({"sha256": "e".repeat(64)});
    let e = refused(write(&record, &store, None, model_file()), RECORD_COPIES_DISAGREE);
    assert!(e.contains("order 1"), "{e}");
    // order 2 (target 2): the fixture store is of order 1, so a record whose copies agree passes this check and is
    // refused later, by the agreed list (control)
    let lower = sha256_hex(b"the lower store");
    let order2 = || {
        let mut r = record_for(&store, 2, 2);
        r["inputs"]["lower_store"] = json!({"sha256": lower});
        r["header"]["lower_store_sha256"] = json!(lower);
        r["lower_store"] = json!({"sha256": lower, "provenance": {"lower_store_sha256": lower}});
        r
    };
    refused(write(&order2(), &store, None, model_file()), AGREED_ENTRY_MISSING);
    for at in ["header", "ledger", "provenance"] {
        let mut r = order2();
        let other = json!(sha256_hex(b"another lower store"));
        match at {
            "header" => r["header"]["lower_store_sha256"] = other,
            "ledger" => r["lower_store"]["sha256"] = other,
            _ => r["lower_store"]["provenance"]["lower_store_sha256"] = other,
        }
        let e = refused(write(&r, &store, None, model_file()), RECORD_COPIES_DISAGREE);
        assert!(e.contains("inputs.lower_store.sha256"), "{at}: {e}");
    }
}

/// Unverified fits outside the closed list of producers are refused, stated or absent.
#[test]
fn unverified_fits_stated_or_absent_outside_the_closed_list() {
    if !identified() {
        return;
    }
    let store = store_bytes();
    let mut record = record_for(&store, 1, 2);
    record["fit_verification"] = json!({"fits": 6, "verified": 6, "unverified": 3});
    refused(write(&record, &store, None, model_file()), UNVERIFIED_FITS);
    record["fit_verification"] = json!({});
    refused(write(&record, &store, None, model_file()), UNVERIFIED_FITS);
    // Verified 5 of 6, unverified 0
    record["fit_verification"] = json!({"fits": 6, "verified": 5, "unverified": 0});
    let e = refused(write(&record, &store, None, model_file()), UNVERIFIED_FITS);
    assert!(e.contains("verified = 5"), "{e}");
    // verified 5 of 6, unverified 1: refused by verified != fits
    record["fit_verification"] = json!({"fits": 6, "verified": 5, "unverified": 1});
    refused(write(&record, &store, None, model_file()), UNVERIFIED_FITS);
    // A producer outside the closed list, the field left out
    let mut record = record_for(&store, 1, 2);
    record.as_object_mut().unwrap().remove("fit_verification");
    let e = refused(write(&record, &store, None, model_file()), UNVERIFIED_FITS);
    assert!(e.contains("closed list"), "{e}");
}

#[test]
fn scheme_unknown_none_another_or_two_stamps() {
    if !identified() {
        return;
    }
    let store = store_bytes();
    let mut record = record_for(&store, 1, 2);
    record["solve_admission"].as_object_mut().unwrap().remove("value_form");
    refused(write(&record, &store, None, model_file()), SCHEME_UNKNOWN);
    let mut record = record_for(&store, 1, 2);
    record["solve_admission"]["value_form"] = json!("another_form/1");
    refused(write(&record, &store, None, model_file()), SCHEME_UNKNOWN);
    // the store stamped direct, the record tagged
    let (record, s) = planted(|v| v["header"]["provenance"] = json!({"value_form": DIRECT_VALUE_FORM}));
    let e = refused(write(&record, &s, None, model_file()), SCHEME_UNKNOWN);
    assert!(e.contains("differ"), "{e}");
}

/// An entry whose NAME is of order 2 but whose stated loop order is 0.
#[test]
fn entry_order_disagrees_name_and_loop_order() {
    if !identified() {
        return;
    }
    let (record, s) = planted(|v| {
        let mut x = v["entries"].as_array().unwrap().iter().find(|e| e["name"] == "Lambda1").unwrap().clone();
        x["name"] = json!("Lambda2");
        x["loop_order"] = json!(0);
        v["entries"].as_array_mut().unwrap().push(x);
    });
    let e = refused(write(&record, &s, None, model_file()), ENTRY_ORDER_DISAGREES);
    assert!(e.contains("Lambda2"), "{e}");
}

#[test]
fn outside_agreed_list_an_entry_a_key_an_order_above_another_loop_order() {
    if !identified() {
        return;
    }
    // a direct-method source in a tagged store
    let (record, s) = planted(|v| {
        let mut a = v["entries"].as_array().unwrap().iter().find(|e| e["name"] == "E1").unwrap().clone();
        a["name"] = json!("a1");
        v["entries"].as_array_mut().unwrap().push(a);
    });
    let e = refused(write(&record, &s, None, model_file()), OUTSIDE_AGREED_LIST);
    assert!(e.contains("\"a1\""), "{e}");
    // a key of an agreed entry outside its agreed keys (E1 at order 1, target 2: (0, 0) and (1, 0))
    let (record, s) = planted(|v| {
        entry_mut(v, "E1")["laurent"]["2,0"] = json!("0");
    });
    let e = refused(write(&record, &s, None, model_file()), OUTSIDE_AGREED_LIST);
    assert!(e.contains("(2, 0)"), "{e}");
    // an entry of loop order 2 in the result of order 1
    let (record, s) = planted(|v| {
        let mut d = v["entries"].as_array().unwrap().iter().find(|e| e["name"] == "DeltaS1").unwrap().clone();
        d["name"] = json!("DeltaS2");
        d["loop_order"] = json!(2);
        v["entries"].as_array_mut().unwrap().push(d);
    });
    let e = refused(write(&record, &s, None, model_file()), OUTSIDE_AGREED_LIST);
    assert!(e.contains("DeltaS2"), "{e}");
    // the `lo != l` branch: the direct list's agreed `a1` (its name states no order) at loop order 2
    let (mut record, s) = planted(|v| {
        for n in ["deltaS1_eta", "hatDelta1", "Lambda1"] {
            remove_entry(v, n);
        }
        let e1 = entry_mut(v, "E1");
        e1["name"] = json!("a1");
        e1["loop_order"] = json!(2);
        v["header"]["provenance"] = json!({"value_form": DIRECT_VALUE_FORM});
    });
    record["solve_admission"]["value_form"] = json!(DIRECT_VALUE_FORM);
    let e = refused(write(&record, &s, None, model_file()), OUTSIDE_AGREED_LIST);
    assert!(e.contains("\"a1\" has loop order 2, not 1"), "{e}");
}

#[test]
fn agreed_entry_missing_tagged_and_direct() {
    if !identified() {
        return;
    }
    let (record, s) = planted(|v| remove_entry(v, "Lambda1"));
    let e = refused(write(&record, &s, None, model_file()), AGREED_ENTRY_MISSING);
    assert!(e.contains("Lambda1"), "{e}");
    // the direct method at order 1, target 2 requires a1 (l <= T - 1): a direct-stamped store with deltaS1 and DeltaS1
    let (mut record, s) = planted(|v| {
        for n in ["E1", "deltaS1_eta", "hatDelta1", "Lambda1"] {
            remove_entry(v, n);
        }
        v["header"]["provenance"] = json!({"value_form": DIRECT_VALUE_FORM});
    });
    record["solve_admission"]["value_form"] = json!(DIRECT_VALUE_FORM);
    let e = refused(write(&record, &s, None, model_file()), AGREED_ENTRY_MISSING);
    assert!(e.contains("\"a1\"") && e.contains("direct"), "{e}");
}

/// The NON-zero `Lambda1 (1, -1)` removed from the store is refused, not listed as a zero slot; a removed zero slot
/// likewise.
#[test]
fn agreed_key_missing_never_a_zero_by_absence() {
    if !identified() {
        return;
    }
    let (record, s) = planted(|v| {
        entry_mut(v, "Lambda1")["laurent"].as_object_mut().unwrap().remove("1,-1");
    });
    let e = refused(write(&record, &s, None, model_file()), AGREED_KEY_MISSING);
    assert!(e.contains("Lambda1") && e.contains("(1, -1)"), "{e}");
    let (record, s) = planted(|v| {
        entry_mut(v, "E1")["laurent"].as_object_mut().unwrap().remove("1,0");
    });
    let e = refused(write(&record, &s, None, model_file()), AGREED_KEY_MISSING);
    assert!(e.contains("E1") && e.contains("(1, 0)"), "{e}");
}

/// `--out` is written through `<out>.tmp`, created new; an existing `out` is never overwritten and a failure
/// leaves no `out`.
#[test]
fn the_file_is_written_atomically_and_never_overwritten() {
    if !identified() {
        return;
    }
    let dir = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("ng_result_atomic_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let out = dir.join("result.json");
    let tmp = dir.join("result.json.tmp");
    write_atomically(&out, b"first\n").unwrap();
    assert_eq!(std::fs::read(&out).unwrap(), b"first\n");
    assert!(!tmp.exists(), "the tmp is removed");
    // an existing out: refused, out unchanged, no tmp left
    assert!(write_atomically(&out, b"second\n").unwrap_err().contains("never overwritten"));
    assert_eq!(std::fs::read(&out).unwrap(), b"first\n");
    assert!(!tmp.exists(), "the tmp is removed after a refusal");
    // a stale tmp: refused, no out written, the stale tmp left as it was
    let out2 = dir.join("other.json");
    let tmp2 = dir.join("other.json.tmp");
    std::fs::write(&tmp2, b"stale").unwrap();
    assert!(write_atomically(&out2, b"x\n").unwrap_err().contains("created new"));
    assert!(!out2.exists());
    assert_eq!(std::fs::read(&tmp2).unwrap(), b"stale");
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The writer takes its model through `ng_result::bind_model`. A model file the reader refuses (the index-model block
/// removed, the name kept), with the record made consistent and re-pinned, the genuine store and the producer's sums:
/// refused `ModelUnbound`, nothing earlier (in an earlier version the file was written). And a port model that is no
/// built-in (the store's header and the record both name it): `ModelUnbound`, where it was `Input`.
#[test]
fn model_unbound_a_model_file_the_reader_refuses_and_an_unknown_builtin() {
    if !identified() {
        return;
    }
    let store = store_bytes();
    let mut m: Value = serde_json::from_slice(model_file()).unwrap();
    m["extensions"]["hepkit_renorm"].as_object_mut().unwrap().remove("index_model").expect("the index-model block");
    let unread = bytes(&m);
    let mut record = record_for(&store, 1, 2);
    for at in ["/inputs/model/sha256", "/header/model_file_sha256"] {
        *record.pointer_mut(at).unwrap() = Value::String(sha256_hex(&unread));
    }
    let e = refused(write(&record, &store, None, &unread), MODEL_UNBOUND);
    assert!(e.contains("StampedRecordWithoutIndexModel"), "{e}");
    let (record, s) = planted(|v| v["header"]["model"] = Value::String("mssm".into()));
    let e = refused(write(&record, &s, None, model_file()), MODEL_UNBOUND);
    assert!(e.contains("\"mssm\""), "{e}");
}
