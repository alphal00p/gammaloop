//! THE MODEL OF A TOOL THAT DECIDES ON A STORE, BOUND BY THE STORE'S STEP RECORD (`ng_result::bind_tool`,
//! `ng_result::bind_step`, `ng_result::tool_options`): `covariance`, `bcheck`, `ng-decode-check` and `reality` decide
//! on the model the record names, never on the store's header alone. Inputs: the fixture store
//! `tests/fixtures/ng_store_o1/sm_ng_store_o1.json.gz` (the bytes of the order-1 store), the run's model file as the
//! writer writes it (`ng_reader_support::model_text`), and a step record SYNTHESIZED here that binds both by digest
//! (`modelbind_support::record_for`; a fixture, not the run's record). Every plant is made on a private copy and
//! refused by its exact name, and no other refusal fires first (the refusal's name is asserted exactly; the checks run
//! in a fixed order). Two probes that would pass by the header alone are planted on the store a genuine record binds,
//! and through the two commands.

mod modelbind_support;
mod ng_reader_support;

use std::io::Read;

use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::ng_result::{
    DIGEST_MISMATCH, INPUT, MODEL_UNBOUND, RECORD_NOT_FINAL, ResultRefusal, ToolBinding, bind_tool, tool_options,
};
use modelbind_support::{Case, bytes, record_for};
use ng_reader_support::model_text;
use serde_json::Value;

fn gz_bytes(path: &str) -> Vec<u8> {
    let raw = std::fs::read(std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(path)).expect("fixture");
    let mut out = Vec::new();
    flate2::read::GzDecoder::new(raw.as_slice()).read_to_end(&mut out).expect("gzip");
    out
}

fn store_bytes() -> Vec<u8> {
    gz_bytes("tests/fixtures/ng_store_o1/sm_ng_store_o1.json.gz")
}

fn json(b: &[u8]) -> Value {
    serde_json::from_slice(b).expect("JSON")
}

/// `bind_tool` on a record (pinned by the sha256 of its bytes unless `pin` is given), a store and a model file, each
/// parsed here as a tool parses it.
fn bind(record: &Value, pin: Option<&str>, store: &[u8], model: &[u8]) -> Result<feynkit_renorm::ng_result::BoundModel, ResultRefusal> {
    let rec = bytes(record);
    let own = sha256_hex(&rec);
    bind_tool(&ToolBinding {
        step_record: &rec,
        step_record_sha256: pin.unwrap_or(&own),
        record: &json(&rec),
        store,
        store_doc: &json(store),
        model_file: model,
        model_doc: &json(model),
    })
}

fn refused(r: Result<feynkit_renorm::ng_result::BoundModel, ResultRefusal>, name: &str) -> String {
    match r {
        Ok(b) => panic!("expected {name}, bound {}", b.port_model),
        Err(e) => {
            assert_eq!(e.name, name, "{e}");
            e.detail
        }
    }
}

/// The order-1 store with `N_g -> 3` in every stored string and a consistent `"sm"` header (`header.generations`
/// removed).
fn probe_sm_ng3_consistent() -> Vec<u8> {
    let mut v = json(&store_bytes());
    for e in v["entries"].as_array_mut().unwrap() {
        for (_, t) in e["laurent"].as_object_mut().unwrap() {
            let s = t.as_str().unwrap().replace("N_g", "3");
            *t = Value::String(s);
        }
    }
    v["header"]["model"] = Value::String("sm".into());
    v["header"].as_object_mut().unwrap().remove("generations");
    bytes(&v)
}

/// The golden three-family `sm` store relabelled `sm_ng`, `generations` `"N_g"`, with the header's target 1 that
/// the copy states (the fixture's golden store has no header).
fn probe_golden_as_sm_ng() -> Vec<u8> {
    let mut v = json(&gz_bytes("tests/fixtures/golden/sm_store.json.gz"));
    v["header"]["model"] = Value::String("sm_ng".into());
    v["header"]["generations"] = Value::String("N_g".into());
    v["header"]["target"] = Value::from(1);
    bytes(&v)
}

#[test]
fn the_genuine_inputs_are_bound_to_the_model_the_record_names() {
    let (store, model) = (store_bytes(), model_text().into_bytes());
    let b = bind(&record_for(&store, &model, 1, 2), None, &store, &model).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!((b.port_model.as_str(), b.order, b.target), ("sm_ng", 1, 2));
    assert_eq!(b.model.name(), "sm_ng");
    assert_eq!(b.bound.store_sha256, sha256_hex(&store));
    assert_eq!(b.bound.model_file_sha256, sha256_hex(&model));
    // the step's sampling size of order 1, as the step built the model
    let (step, _) = feynkit_renorm::classes::step_model("sm_ng", 1, None).unwrap();
    assert_eq!(b.model.generations(), step.generations());
}

#[test]
fn probes_are_refused_digest_mismatch() {
    let (store, model) = (store_bytes(), model_text().into_bytes());
    let genuine = record_for(&store, &model, 1, 2);
    for (name, planted) in [("sm_ng3_consistent", probe_sm_ng3_consistent()), ("golden_as_sm_ng", probe_golden_as_sm_ng())] {
        let d = refused(bind(&genuine, None, &planted, &model), DIGEST_MISMATCH);
        assert!(d.starts_with("the store's bytes have sha256"), "{name}: {d}");
    }
}

#[test]
fn the_records_pin_wrong_is_refused_digest_mismatch() {
    let (store, model) = (store_bytes(), model_text().into_bytes());
    let d = refused(bind(&record_for(&store, &model, 1, 2), Some(&sha256_hex(b"another record")), &store, &model), DIGEST_MISMATCH);
    assert!(d.starts_with("the step record's bytes have sha256"), "{d}");
}

#[test]
fn a_record_that_is_not_final_is_refused_record_not_final() {
    let (store, model) = (store_bytes(), model_text().into_bytes());
    for edit in ["final", "pass"] {
        let mut r = record_for(&store, &model, 1, 2);
        match edit {
            "final" => r["provenance"]["final"] = Value::Bool(false),
            _ => r["pass"] = Value::Bool(false),
        }
        refused(bind(&r, None, &store, &model), RECORD_NOT_FINAL);
    }
    // a stated unverified fit: UnverifiedFits, as the writer refuses it (the ledger reads the record without
    // its fits, in every caller)
    let mut r = record_for(&store, &model, 1, 2);
    r["fit_verification"]["unverified"] = Value::from(1);
    refused(bind(&r, None, &store, &model), feynkit_renorm::ng_result::UNVERIFIED_FITS);
}

#[test]
fn the_stores_bytes_changed_are_refused_digest_mismatch() {
    let (store, model) = (store_bytes(), model_text().into_bytes());
    let r = record_for(&store, &model, 1, 2);
    let mut changed = store.clone();
    changed.extend_from_slice(b"\n");
    let d = refused(bind(&r, None, &changed, &model), DIGEST_MISMATCH);
    assert!(d.starts_with("the store's bytes have sha256"), "{d}");
}

#[test]
fn the_model_file_of_another_model_is_refused_digest_mismatch() {
    let (store, model) = (store_bytes(), model_text().into_bytes());
    let other = std::fs::read(std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/golden/sm_unbroken_bmhv.json")).unwrap();
    // the record binds the run's model file: another file is refused by its digest
    let d = refused(bind(&record_for(&store, &model, 1, 2), None, &store, &other), DIGEST_MISMATCH);
    assert!(d.starts_with("the model file's bytes have sha256"), "{d}");
    // a record that binds the other file: refused by the file's name (not the record's port model)
    let d = refused(bind(&record_for(&store, &other, 1, 2), None, &store, &other), DIGEST_MISMATCH);
    assert!(d.starts_with("the model file names the model"), "{d}");
}

#[test]
fn header_model_naming_another_builtin_is_refused_by_name() {
    let model = model_text().into_bytes();
    let relabel = |name: &str| {
        let mut v = json(&store_bytes());
        v["header"]["model"] = Value::String(name.into());
        bytes(&v)
    };
    // everything else consistent (the record binds the relabelled store and names its model): the model file names
    // another model
    let sm = relabel("sm");
    let d = refused(bind(&record_for(&sm, &model, 1, 2), None, &sm, &model), DIGEST_MISMATCH);
    assert!(d.starts_with("the model file names the model \"sm_ng\""), "{d}");
    // the genuine record: the store's bytes
    let store = store_bytes();
    let d = refused(bind(&record_for(&store, &model, 1, 2), None, &sm, &model), DIGEST_MISMATCH);
    assert!(d.starts_with("the store's bytes have sha256"), "{d}");
    // the store relabelled, the record genuine but re-pinned on the relabelled store's digest: the header's model is
    // not the record's port model
    let mut r = record_for(&store, &model, 1, 2);
    r["store"]["sha256"] = Value::String(sha256_hex(&sm));
    let d = refused(bind(&r, None, &sm, &model), DIGEST_MISMATCH);
    assert!(d.starts_with("the store states target 2 and model \"sm\""), "{d}");
    // and the model file renamed too (every name consistent): the reader of the model file refuses the built-in
    let mut m = json(&model);
    m["name"] = Value::String("sm".into());
    let renamed = bytes(&m);
    let d = refused(bind(&record_for(&sm, &renamed, 1, 2), None, &sm, &renamed), MODEL_UNBOUND);
    assert!(d.contains("FlavourFactor"), "{d}");
    // no built-in of that name
    let mssm = relabel("mssm");
    m["name"] = Value::String("mssm".into());
    let renamed = bytes(&m);
    refused(bind(&record_for(&mssm, &renamed, 1, 2), None, &mssm, &renamed), MODEL_UNBOUND);
}

#[test]
fn a_declared_statement_and_model_alone_do_not_bind_input() {
    let e = tool_options(Some("declared:the store is the adopted one"), Some(&"0".repeat(64)), Some("m.json"), None).unwrap_err();
    assert_eq!(e.name, INPUT, "{e}");
    assert!(e.detail.contains("a declared: statement does not bind"), "{e}");
    let e = tool_options(None, None, None, Some("sm_ng")).unwrap_err();
    assert_eq!(e.name, INPUT, "{e}");
    assert!(e.detail.contains("with no step record"), "{e}");
    let e = tool_options(Some("r.json"), Some(&"0".repeat(64)), Some("m.json"), Some("sm_ng")).unwrap_err();
    assert_eq!(e.name, INPUT, "{e}");
    let e = tool_options(None, None, None, None).unwrap_err();
    assert_eq!(e.name, INPUT, "{e}");
    assert_eq!(tool_options(Some("r.json"), Some("p"), Some("m.json"), None).unwrap(), ("r.json", "p", "m.json"));
}

#[test]
fn input_fires_before_any_check() {
    let (store, model) = (store_bytes(), model_text().into_bytes());
    let mut r = record_for(&store, &model, 1, 2);
    r["header"].as_object_mut().unwrap().remove("port_model");
    // the pin is wrong as well: Input fires first
    refused(bind(&r, Some(&sha256_hex(b"x")), &store, &model), INPUT);
    refused(bind(&record_for(&store, &model, 1, 2), Some("not a digest"), &store, &model), INPUT);
    let mut m = json(&model);
    m.as_object_mut().unwrap().remove("name");
    refused(bind(&record_for(&store, &model, 1, 2), Some(&sha256_hex(b"x")), &store, &bytes(&m)), INPUT);
}

// --------------------------------------------------------------------------------------------- through the commands

fn compare(args: &[String]) -> (i32, String) {
    let o = std::process::Command::new(env!("CARGO_BIN_EXE_feynkit-ng-compare")).args(args).output().unwrap();
    (o.status.code().unwrap_or(-1), String::from_utf8_lossy(&o.stderr).into_owned())
}

fn group_graphs(args: &[String]) -> (i32, String) {
    let o = std::process::Command::new(env!("CARGO_BIN_EXE_feynkit-group-graphs")).args(args).output().unwrap();
    (o.status.code().unwrap_or(-1), String::from_utf8_lossy(&o.stderr).into_owned())
}

fn s(x: &[&str]) -> Vec<String> {
    x.iter().map(|y| (*y).to_owned()).collect()
}

/// The refusal line of a command: `REFUSED <name>:` and no other refusal before it.
fn assert_refused(rc: i32, stderr: &str, name: &str) {
    assert_eq!(rc, 2, "{stderr}");
    let first = stderr.find("REFUSED ").unwrap_or_else(|| panic!("no refusal: {stderr}"));
    assert!(stderr[first..].starts_with(&format!("REFUSED {name}: ")), "{stderr}");
}

#[test]
fn the_commands_refuse_probes_and_unbound_options_by_name() {
    let (store, model) = (store_bytes(), model_text().into_bytes());
    let genuine = record_for(&store, &model, 1, 2);
    for (name, planted) in [("p1", probe_sm_ng3_consistent()), ("p2", probe_golden_as_sm_ng())] {
        let case = Case::new(&format!("cmd_{name}"), &planted, &genuine, &model, None);
        let out = case.dir.join("report.json").to_str().unwrap().to_owned();
        let mut cov = s(&["covariance"]);
        cov.extend(case.options());
        cov.extend(s(&["--out", &out]));
        let (rc, e) = compare(&cov);
        assert_refused(rc, &e, DIGEST_MISMATCH);
        assert!(!case.dir.join("report.json").exists(), "a refused binding writes no report");
        // bcheck: refused by the binding before its records, plan or values are opened (none exists here)
        let mut b = s(&["bcheck"]);
        b.extend(case.options());
        b.extend(s(&["--verdict", "/nonexistent/v", "--verdict-sha256", &"0".repeat(64), "--plan", "/nonexistent/p",
            "--classes", "/nonexistent/c", "--values", "/nonexistent/x:00", "--out", &out]));
        let (rc, e) = compare(&b);
        assert_refused(rc, &e, DIGEST_MISMATCH);
    }
    // --model with no record; a declared: statement
    let case = Case::new("cmd_unbound", &store, &genuine, &model, None);
    let st = case.store.to_str().unwrap().to_owned();
    let out = case.dir.join("report.json").to_str().unwrap().to_owned();
    let (rc, e) = compare(&s(&["covariance", "--store", &st, "--model", "sm_ng", "--out", &out]));
    assert_refused(rc, &e, INPUT);
    assert!(e.contains("--model \"sm_ng\" with no step record"), "{e}");
    let (rc, e) = compare(&s(&["covariance", "--store", &st, "--out", &out]));
    assert_refused(rc, &e, INPUT);
    let mut d = s(&["covariance"]);
    d.extend(case.options());
    d[4] = "declared:the adopted store".into();
    d.extend(s(&["--out", &out]));
    let (rc, e) = compare(&d);
    assert_refused(rc, &e, INPUT);
    assert!(e.contains("a declared: statement does not bind"), "{e}");
    // --order other than the record's
    let mut o = s(&["covariance"]);
    o.extend(case.options());
    o.extend(s(&["--order", "2", "--samples", "0", "--out", &out]));
    let (rc, e) = compare(&o);
    assert_refused(rc, &e, INPUT);
    // ng-decode-check: --model (its old option, the model file) does not bind
    let (rc, e) = group_graphs(&s(&["ng-decode-check", "--model", "m.json", "--classes", "c", "--plan", "p", "--verdict", "v",
        "--verdict-sha256", "h", "--flavour-values", "f", "--flavour-values-sha256", "h", "--store", &st]));
    assert_refused(rc, &e, INPUT);
    // and a store it is not bound to
    let planted = probe_golden_as_sm_ng();
    let bad = Case::new("cmd_decode", &planted, &genuine, &model, None);
    let mut g = s(&["ng-decode-check"]);
    g.extend(bad.options());
    g.extend(s(&["--classes", "c", "--plan", "p", "--verdict", "v", "--verdict-sha256", "h", "--flavour-values", "f",
        "--flavour-values-sha256", "h"]));
    let (rc, e) = group_graphs(&g);
    assert_refused(rc, &e, DIGEST_MISMATCH);
    // reality: a store without its step record
    let (rc, e) = compare(&s(&["reality", "--parameters-file", "x", "--store", &st, "--bases", "b", "--out", &out]));
    assert_refused(rc, &e, INPUT);
    let zeros = "0".repeat(64);
    let mut r = s(&["reality", "--parameters-file", "x", "--parameters-sha256", &zeros, "--bases", "b", "--out", &out]);
    r.extend(bad.options());
    let (rc, e) = compare(&r);
    assert_refused(rc, &e, DIGEST_MISMATCH);
}

/// The verdict `feynkit-ng-compare reality` writes carries `model_binding`, by exact text; and `record_admission`,
/// and the parameters file pinned by `--parameters-sha256` with `bound_by`, the basis Q the one every record names
/// (`inputs.bases.counterterm`). A one-family store (the crate's verified fixture) bound to a synthesized record
/// and the one-family multiplet model file (renamed, see the body); no entry fitted (`--entries` names none), so
/// only the binding and the verdict's fields are exercised.
#[test]
fn the_reality_verdict_states_the_model_binding_limit() {
    // the verified fixture in its native form (with the header a store states)
    let one = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    let verified = String::from_utf8(gz_bytes("tests/fixtures/multiplet/sm_one_family_store_T2_verified.json.gz")).unwrap();
    let store = feynkit_renorm::store::OrderStore::from_json(&one, &verified).unwrap().to_native_json().unwrap().into_bytes();
    // the one-family multiplet model file names itself "sm_one_family_bmhv_bstar_insertions", not its port model: the
    // binding refuses that by name (DigestMismatch, the model file's name), so this test binds a copy that names the
    // port model
    let mut m = json(&gz_bytes("tests/fixtures/multiplet/sm1f_multiplet_exact_rank.json.gz"));
    m["name"] = Value::String(json(&store)["header"]["model"].as_str().unwrap().to_owned());
    let model = bytes(&m);
    let target = json(&store)["header"]["target"].as_u64().map_or(2, |t| u32::try_from(t).unwrap());
    let port = json(&store)["header"]["model"].as_str().unwrap().to_owned();
    let q = format!("{port}_counterterm_Q.json.gz");
    let q_bytes = std::fs::read(std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/bases").join(&q)).unwrap();
    let mut record = record_for(&store, &model, 1, target);
    modelbind_support::tie_counterterm(&mut record, &sha256_hex(&q_bytes));
    let case = Case::new("reality_limit", &store, &record, &model, None);
    let bases = case.dir.join("bases");
    std::fs::create_dir_all(&bases).unwrap();
    std::fs::write(bases.join(&q), &q_bytes).unwrap();
    let out = case.dir.join("report.json").to_str().unwrap().to_owned();
    let mut args = s(&["reality", "--parameters-file", case.model.to_str().unwrap(), "--parameters-sha256", &sha256_hex(&model),
        "--bases", case.dir.to_str().unwrap(), "--entries", "none", "--prefixes", "none", "--out", &out]);
    args.extend(case.options());
    let (rc, e) = compare(&args);
    let report: Value = serde_json::from_str(&std::fs::read_to_string(&out).unwrap_or_else(|_| panic!("no report (rc {rc}): {e}"))).unwrap();
    assert_eq!(report["model_binding"], feynkit_renorm::ng_result::MODEL_BINDING_LIMIT, "{report}");
    assert_eq!(report["stores"][0]["binding"]["port_model"], port.as_str());
    // by exact text
    assert_eq!(
        report["record_admission"],
        "record: admitted by its own fields under the caller's pin; acceptance is shown only by an accepted row naming binding.step_record.sha256",
        "{report}"
    );
    assert_eq!(
        report["parameters_file"]["bound_by"],
        "the caller's pin (--parameters-sha256); no step record names this file",
        "{report}"
    );
    assert_eq!(report["parameters_file"]["sha256"], sha256_hex(&model).as_str());
    assert_eq!(report["basis"]["sha256"], sha256_hex(&q_bytes).as_str());
}
