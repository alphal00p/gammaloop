//! A class record WITHOUT a key (every key of the class zero in the sum) is a
//! legitimate record: the port's reader (`ClassRecordSource`) reads it as an ALL-ZERO class, and the gate tool
//! `feynkit-group-graphs read-class-record` passes it (the planted copies that need a key named not applicable)
//! instead of panicking on `keys[0]`. A malformed record (truncated, a required field missing) is refused BY NAME
//! (`MalformedClassRecord`), never a panic.
//!
//! Fixtures (`tests/fixtures/multiplet/`): THE MODEL OF THE RUN `sm1f_multiplet_exact_rank.json` (gzip), and the
//! real keyless class record of `gh_G gh_B D src_D` at order 1.

use std::io::Read;
use std::path::{Path, PathBuf};

use feynkit_renorm::forest_keys::class_records::ClassRecordSource;
use feynkit_renorm::spec::Model;
use serde_json::Value;

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/multiplet")
        .join(name)
}

fn run_model() -> String {
    let mut text = String::new();
    flate2::read::GzDecoder::new(
        std::fs::File::open(fixture("sm1f_multiplet_exact_rank.json.gz")).unwrap(),
    )
    .read_to_string(&mut text)
    .unwrap();
    text
}

fn keyless() -> String {
    std::fs::read_to_string(fixture("class_record_keyless_gh_G_gh_B_D_src_D_o1.json")).unwrap()
}

#[test]
fn a_class_record_without_a_key_reads_as_an_all_zero_class() {
    let port = Model::builtin("sm_one_family").unwrap();
    let model = run_model();
    let text = keyless();
    let doc: Value = serde_json::from_str(&text).unwrap();
    assert_eq!(
        doc["keys"].as_array().map(Vec::len),
        Some(0),
        "the fixture has no key"
    );
    let mut src = ClassRecordSource::new(&port, &model).unwrap();
    let class = src.add(&text).unwrap();
    assert_eq!(class, ["gh_G", "gh_B", "D", "src_D"]);
    let legs = feynkit_renorm::functional::standard_legs(port.fields(), &class).unwrap();
    let (order, atoms) = src.class_atoms(&class, &legs).unwrap();
    assert_eq!(order, 1);
    assert!(atoms.is_empty(), "an all-zero class has no key");
}

/// The keyless record with one key planted ([`planted_control_copy`]).
fn with_a_key() -> Value {
    let doc: Value = serde_json::from_str(&keyless()).unwrap();
    let (planted, all_zero) = feynkit_renorm::forest_keys::class_records::planted_control_copy(&doc).unwrap();
    assert!(all_zero && planted["keys"].as_array().map(Vec::len) == Some(1), "one planted key");
    planted
}

/// A dimension factor in a model without a flavour group: nothing after the read looks at it there, so a value with one
/// would be read without its factor. The read refuses it by name, whatever its symbol; the same record without it reads.
#[test]
fn a_dimension_factor_is_refused_in_a_model_without_a_flavour_group() {
    let port = Model::builtin("sm_one_family").unwrap();
    let model = run_model();
    let good = with_a_key();
    let read = |v: &Value| ClassRecordSource::new(&port, &model).unwrap().add(&v.to_string()).map_err(|e| e.to_string());
    assert_eq!(good["keys"][0]["by_invariant"][0]["dimension_factor"], serde_json::json!({}));
    read(&good).expect("the record without a factor");
    for symbol in ["N_x", "N_g"] {
        let mut bad = good.clone();
        bad["keys"][0]["by_invariant"][0]["dimension_factor"] = serde_json::json!({symbol: 1});
        let e = read(&bad).expect_err("a factor");
        assert!(e.contains("UnboundDimension: class gh_G_gh_B_D_src_D") && e.contains(symbol), "{e}");
    }
}

#[test]
fn a_malformed_class_record_is_refused_by_name_never_a_panic() {
    let port = Model::builtin("sm_one_family").unwrap();
    let model = run_model();
    let text = keyless();
    let refusal = |t: &str| {
        let mut src = ClassRecordSource::new(&port, &model).unwrap();
        src.add(t).unwrap_err().to_string()
    };
    // truncated (a write cut half way, or one byte short)
    for cut in [text.len() / 2, text.trim_end().len() - 1] {
        let e = refusal(&text[..cut]);
        assert!(e.contains("MalformedClassRecord"), "cut at {cut}: {e}");
    }
    // a required field missing, and one of another type
    let mut doc: Value = serde_json::from_str(&text).unwrap();
    doc.as_object_mut().unwrap().remove("keys");
    let e = refusal(&doc.to_string());
    assert!(e.contains("MalformedClassRecord"), "{e}");
    let mut doc: Value = serde_json::from_str(&text).unwrap();
    doc["keys"] = Value::from("none");
    let e = refusal(&doc.to_string());
    assert!(e.contains("MalformedClassRecord"), "{e}");
}

/// The gate tool itself (it was a panic once): the keyless record passes, its key-dependent controls named not
/// applicable; a copy with a planted key passes with every control, those included; a truncated copy is refused by name
/// with a nonzero exit, no panic.
#[test]
fn read_class_record_passes_a_keyless_record_and_refuses_a_truncated_one_by_name() {
    let dir = tempfile_dir();
    let model = dir.join("sm1f_multiplet_exact_rank.json");
    std::fs::write(&model, run_model()).unwrap();
    let rec = dir.join("class_record.json");
    std::fs::write(&rec, keyless()).unwrap();
    let out = dir.join("report.json");
    let run = |record: &Path| {
        std::process::Command::new(env!("CARGO_BIN_EXE_feynkit-group-graphs"))
            .args([
                "read-class-record",
                "--port-model",
                "sm_one_family",
                "--model",
            ])
            .arg(&model)
            .arg("--class-record")
            .arg(record)
            .arg("--out")
            .arg(&out)
            .output()
            .unwrap()
    };
    let o = run(&rec);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let report: Value = serde_json::from_str(&std::fs::read_to_string(&out).unwrap()).unwrap();
    assert_eq!(report["all_zero_class"], true);
    assert_eq!(report["keys"].as_array().map(Vec::len), Some(0));
    assert_eq!(report["every_control_fired"], true);
    assert_eq!(
        report["controls_not_applicable"],
        serde_json::json!(["imension", "GroupSlotInValue"])
    );
    // the controls that need no key still fire
    assert!(
        report["controls"].as_array().unwrap().len() >= 5,
        "{report}"
    );
    // with a key the two controls run and fire
    let keyed = dir.join("keyed.json");
    std::fs::write(&keyed, with_a_key().to_string()).unwrap();
    let o = run(&keyed);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let report: Value = serde_json::from_str(&std::fs::read_to_string(&out).unwrap()).unwrap();
    assert_eq!(report["keys"].as_array().map(Vec::len), Some(1));
    assert_eq!(report["every_control_fired"], true);
    assert_eq!(report["controls_not_applicable"], serde_json::json!([]));
    let refusal = |plant: &str| {
        let row = report["controls"].as_array().unwrap().iter().find(|row| row["plant"] == plant);
        row.and_then(|row| row["refusal"].as_str()).unwrap_or("not run").to_owned()
    };
    assert!(refusal("imension").contains("UnboundDimension") && refusal("imension").contains("N_x"), "{report}");
    assert!(refusal("GroupSlotInValue").contains("GroupSlotInValue"), "{report}");
    let text = keyless();
    let truncated = dir.join("truncated.json");
    std::fs::write(&truncated, &text[..text.len() / 2]).unwrap();
    let o = run(&truncated);
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(
        !o.status.success() && o.status.code() != Some(101) && !err.contains("panicked"),
        "{:?} {err}",
        o.status
    );
    assert!(err.contains("MalformedClassRecord"), "{err}");
}

fn tempfile_dir() -> PathBuf {
    let d = std::env::temp_dir().join(format!("class_record_keyless_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// An all-zero class is COMPARABLE (`compare-class-data`). Its planted control copy (one non-zero key) is read by
/// the port's reader and is NOT zero, while the class itself is zero: zero against zero is equal, zero against a
/// value is a difference. The verdict rule: an all-zero class passes with equal sides, a zero multiplet side and
/// the planted control firing; the negation control is not required (zero negated is zero).
#[test]
fn an_all_zero_class_is_comparable_with_a_planted_non_zero_control() {
    use feynkit_renorm::forest_keys::class_records::{class_data_passes, planted_control_copy};
    use symbolica::atom::Atom;
    let port = Model::builtin("sm_one_family").unwrap();
    let model = run_model();
    let text = keyless();
    let doc: Value = serde_json::from_str(&text).unwrap();
    let (planted, all_zero) = planted_control_copy(&doc).unwrap();
    assert!(all_zero);
    let atoms = |t: &str| {
        let mut src = ClassRecordSource::new(&port, &model).unwrap();
        let class = src.add(t).unwrap();
        let legs = feynkit_renorm::functional::standard_legs(port.fields(), &class).unwrap();
        src.class_atoms(&class, &legs).unwrap().1
    };
    assert!(atoms(&text).is_empty(), "the class is zero");
    let p = atoms(&planted.to_string());
    assert_eq!(p.len(), 1, "one planted key: {p:?}");
    assert!(p.values().all(|a| *a != Atom::Zero), "the planted key is not zero: {p:?}");
    // the verdict rule (all_zero, equal, multiplet zero, negated differs, planted differs)
    assert!(class_data_passes(true, true, true, false, true), "zero = zero and the plant fires: pass");
    assert!(!class_data_passes(true, false, true, false, true), "zero against a value: a difference");
    assert!(!class_data_passes(true, true, true, false, false), "the plant must fire");
    assert!(!class_data_passes(true, true, false, true, true), "an all-zero class reads zero");
    // a class with a key: as before (not zero, both controls)
    assert!(class_data_passes(false, true, false, true, true));
    assert!(!class_data_passes(false, true, false, false, true));
    assert!(!class_data_passes(false, true, true, true, true));
    // a keyed record: the sign of its first value flipped
    let mut keyed = doc.clone();
    keyed["keys"] = serde_json::json!([{"r": 0, "k": 1, "by_invariant": [
        {"j": 0, "dimension_factor": {}, "value": "x", "terms": 1}]}]);
    let (k, z) = planted_control_copy(&keyed).unwrap();
    assert!(!z);
    assert_eq!(k["keys"][0]["by_invariant"][0]["value"], "-(x)");
    // no list of keys: refused by name
    let mut bad = doc.clone();
    bad.as_object_mut().unwrap().remove("keys");
    assert!(planted_control_copy(&bad).unwrap_err().contains("MalformedClassRecord"));
}

/// `compare-class-data` reads its component records files through their journals' `begin` lines, ALL decided before
/// any is read. A file without a journal is refused `SchemeUndeclared`, a finished direct run
/// `DirectOnComponentRoute` (the component route's one name; the component route is tagged; the concatenation it
/// writes is journaled tagged), and a tagged file beside a direct one `MixedSchemeLoad`; each exit 2, by name.
#[test]
fn compare_class_data_reads_its_component_records_through_their_journals() {
    let dir = tempfile_dir().join("component_schemes");
    std::fs::create_dir_all(&dir).unwrap();
    let model = dir.join("sm1f_multiplet_exact_rank.json");
    std::fs::write(&model, run_model()).unwrap();
    let rec = dir.join("class_record.json");
    std::fs::write(&rec, keyless()).unwrap();
    let journal = |records: &Path| feynkit_renorm::direct_completion::journal_path(records);
    let tagged = dir.join("tagged.jsonl");
    std::fs::write(&tagged, "{\"id\":\"g\",\"status\":\"ok\",\"keys\":[]}\n").unwrap();
    std::fs::write(journal(&tagged), "{\"event\":\"begin\"}\n").unwrap();
    let no_journal = dir.join("no_journal.jsonl");
    std::fs::write(&no_journal, "{\"id\":\"g\",\"status\":\"ok\",\"keys\":[]}\n").unwrap();
    let direct = dir.join("direct.jsonl");
    let text = "{\"id\":\"g\",\"status\":\"ok\",\"keys\":[],\"lorentz_scheme\":\"bmhv_direct\"}\n";
    std::fs::write(&direct, text).unwrap();
    let sha256 = feynkit_renorm::group_graphs::sha256_hex(text.as_bytes());
    std::fs::write(
        journal(&direct),
        format!(
            "{{\"event\":\"begin\",\"lorentz_scheme\":\"bmhv_direct\"}}\n{{\"event\":\"finished\",\"records_sha256\":\"{sha256}\",\"records_bytes\":{}}}\n",
            text.len()
        ),
    )
    .unwrap();
    for (what, inputs, name) in [
        ("no journal", vec![&no_journal], "REFUSED SchemeUndeclared"),
        ("a tagged file beside one without a journal", vec![&tagged, &no_journal], "REFUSED SchemeUndeclared"),
        ("a finished direct run", vec![&direct], "REFUSED DirectOnComponentRoute"),
        ("a tagged and a direct file", vec![&tagged, &direct], "REFUSED MixedSchemeLoad"),
    ] {
        let mut command = std::process::Command::new(env!("CARGO_BIN_EXE_feynkit-group-graphs"));
        command
            .args(["compare-class-data", "--port-model", "sm_one_family", "--model"])
            .arg(&model)
            .arg("--class-record")
            .arg(&rec)
            .arg("--component-model")
            .arg(&model)
            .arg("--component-dots")
            .arg(&dir)
            .args(["--order", "1", "--out"])
            .arg(dir.join("compare.json"));
        for input in inputs {
            command.arg("--component-records").arg(input);
        }
        let output = command.output().unwrap();
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(2), "{what}: {stderr}");
        assert!(stderr.contains(name), "{what}: not refused {name}: {stderr}");
        assert!(!dir.join("compare.json").exists(), "{what}: a comparison is written");
    }
}
