//! The tools that decide on a store (`covariance`, `bcheck`, `ng-decode-check`, `reality`) read the step record's
//! copies and fits as the writer does, compare the record's sampling with the model they build, bind the model at the
//! record's ORDER, and `reality` reads each store on its own bound model, its basis Q by every record's
//! `inputs.bases.counterterm` and its parameters file by the caller's pin. Inputs: the fixture store
//! `tests/fixtures/ng_store_o1/sm_ng_store_o1.json.gz`, the run's model file (`ng_reader_support::model_text`), and
//! step records SYNTHESIZED here (`modelbind_support::record_for`; fixtures, not a run's records). Every plant is made
//! on a private copy, re-pinned, and refused by its exact name with no other refusal first.
//!
//! `reality` runs through its part (b) on a basis Q the records name (an EMPTY basis, `{"elements": []}`, a fixture: no
//! Q of `sm_ng` exists), and its verdict states the model each store's basis and fit were made on; Q is
//! refused unless EVERY record names it, in either order of the stores; a stated `unverified` other than 0 is
//! refused `UnverifiedFits` by the library and by the four tools, as the writer refuses it; the store reader
//! gives the same store on the model of every order of `sm_ng`, which is why the read on the first store's model cannot
//! be told apart by any input.

mod modelbind_support;
mod ng_reader_support;

use std::io::Read;

use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::ng_result::{
    BoundModel, DIGEST_MISMATCH, INPUT, RECORD_COPIES_DISAGREE, ResultRefusal, ToolBinding, UNVERIFIED_FITS, bind_tool,
};
use modelbind_support::{Case, bytes, record_for, tie_counterterm};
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

/// `bind_tool` on a record pinned by the sha256 of its bytes, the fixture store and the run's model file, each parsed
/// here as a tool parses it.
fn bind(record: &Value) -> Result<BoundModel, ResultRefusal> {
    let (store, model) = (store_bytes(), model_text().into_bytes());
    let rec = bytes(record);
    bind_tool(&ToolBinding {
        step_record: &rec,
        step_record_sha256: &sha256_hex(&rec),
        record: &json(&rec),
        store: &store,
        store_doc: &json(&store),
        model_file: &model,
        model_doc: &json(&model),
    })
}

fn refused(r: Result<BoundModel, ResultRefusal>, name: &str) -> String {
    match r {
        Ok(b) => panic!("expected {name}, bound {}", b.port_model),
        Err(e) => {
            assert_eq!(e.name, name, "{e}");
            e.detail
        }
    }
}

fn genuine(order: u32) -> Value {
    record_for(&store_bytes(), model_text().as_bytes(), order, 2)
}

/// The plants of the fits and the sampling on the record of order 1: (name, the record, the
/// refusal).
fn plants() -> Vec<(&'static str, Value, &'static str)> {
    let mut copies = genuine(1);
    copies["inputs"]["binding"]["pin"] = Value::String(sha256_hex(b"another verdict"));
    let mut fits = genuine(1);
    fits.as_object_mut().unwrap().remove("fit_verification");
    let mut margin = genuine(1);
    let size = margin["header"]["port_sampling"]["size"].as_u64().unwrap();
    margin["header"]["port_sampling"]["margin"] = Value::from(1);
    margin["header"]["port_sampling"]["size"] = Value::from(size + 1);
    vec![
        ("copies_disagree", copies, RECORD_COPIES_DISAGREE),
        ("fit_verification_removed", fits, UNVERIFIED_FITS),
        ("margin_1", margin, DIGEST_MISMATCH),
    ]
}

// ------------------------------------------------------------------------------------------------ the library

#[test]
fn bind_tool_refuses_the_writers_rows_5_and_7_and_a_stated_margin_by_name() {
    for (name, record, refusal) in plants() {
        let d = refused(bind(&record), refusal);
        match name {
            "copies_disagree" => assert!(d.contains("is not provenance.records_binding_pin"), "{d}"),
            "fit_verification_removed" => assert!(d.contains("states no fit_verification"), "{d}"),
            _ => assert!(d.contains("sampling margin 1"), "{d}"),
        }
    }
    // fit_verification stated with verified not fits: refused by the writer too
    let mut r = genuine(1);
    r["fit_verification"]["verified"] = Value::from(5);
    refused(bind(&r), UNVERIFIED_FITS);
}

/// a symbolic model's record that states no sampling, or the sampling of another order, is refused.
#[test]
fn the_records_sampling_is_the_model_built() {
    let mut r = genuine(1);
    r["header"]["port_sampling"] = Value::Null;
    let d = refused(bind(&r), DIGEST_MISMATCH);
    assert!(d.contains("states no sampling"), "{d}");
    let mut r = genuine(1);
    r["header"]["port_sampling"] = modelbind_support::port_sampling("sm_ng", 2);
    let d = refused(bind(&r), DIGEST_MISMATCH);
    assert!(d.contains("header.port_sampling"), "{d}");
    // not four counts: Input, before any check
    let mut r = genuine(1);
    r["header"]["port_sampling"]["size"] = Value::String("6".into());
    refused(bind(&r), INPUT);
}

/// the record's ORDER is the order the model is built at. In an earlier version this held already (the test could
/// not fail first); it fails under `bind_model(.., 1, ..)`.
#[test]
fn the_order_2_record_binds_the_port_model_at_order_2() {
    let (one, _) = feynkit_renorm::classes::step_model("sm_ng", 1, None).unwrap();
    let (two, _) = feynkit_renorm::classes::step_model("sm_ng", 2, None).unwrap();
    assert_ne!(one.generations(), two.generations(), "the sampling sizes of orders 1 and 2 differ");
    let b = bind(&genuine(2)).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(b.order, 2);
    assert_eq!(b.model.generations(), two.generations());
    assert_eq!(b.model.sampling(), two.sampling());
}

// ------------------------------------------------------------------------------------------ through the commands

fn run(exe: &str, args: &[String]) -> (i32, String) {
    let o = std::process::Command::new(exe).args(args).output().unwrap();
    (o.status.code().unwrap_or(-1), String::from_utf8_lossy(&o.stderr).into_owned())
}

fn s(x: &[&str]) -> Vec<String> {
    x.iter().map(|y| (*y).to_owned()).collect()
}

fn p(x: &std::path::Path) -> String {
    x.to_str().unwrap().to_owned()
}

/// The refusal line of a command: exit 2, `REFUSED <name>:` and no other refusal before it.
fn assert_refused(rc: i32, stderr: &str, name: &str) {
    assert_eq!(rc, 2, "{stderr}");
    let first = stderr.find("REFUSED ").unwrap_or_else(|| panic!("no refusal: {stderr}"));
    assert!(stderr[first..].starts_with(&format!("REFUSED {name}: ")), "{stderr}");
}

/// The four tools on a bound case; every other input names a file that does not exist (a binding refusal fires before
/// any of them is opened).
fn four_tools(case: &Case) -> Vec<(&'static str, i32, String)> {
    let out = p(&case.dir.join("report.json"));
    let zeros = "0".repeat(64);
    let compare = env!("CARGO_BIN_EXE_feynkit-ng-compare");
    let mut cov = s(&["covariance"]);
    cov.extend(case.options());
    cov.extend(s(&["--samples", "0", "--out", &out]));
    let mut b = s(&["bcheck"]);
    b.extend(case.options());
    b.extend(s(&["--verdict", "/nonexistent/v", "--verdict-sha256", &zeros, "--plan", "/nonexistent/p", "--classes",
        "/nonexistent/c", "--values", "/nonexistent/x:00", "--out", &out]));
    let mut d = s(&["ng-decode-check"]);
    d.extend(case.options());
    d.extend(s(&["--classes", "/nonexistent/c", "--plan", "/nonexistent/p", "--verdict", "/nonexistent/v", "--verdict-sha256",
        &zeros, "--flavour-values", "/nonexistent/f", "--flavour-values-sha256", &zeros]));
    let mut r = s(&["reality", "--parameters-file", "/nonexistent/x", "--parameters-sha256", &zeros, "--bases", "/nonexistent",
        "--out", &out]);
    r.extend(case.options());
    let (c, bc, dc, rc) = (run(compare, &cov), run(compare, &b), run(env!("CARGO_BIN_EXE_feynkit-group-graphs"), &d), run(compare, &r));
    vec![("covariance", c.0, c.1), ("bcheck", bc.0, bc.1), ("ng-decode-check", dc.0, dc.1), ("reality", rc.0, rc.1)]
}

/// These plants through the four tools: a record whose `inputs.binding.pin` is not
/// `provenance.records_binding_pin` (`RecordCopiesDisagree`), one without `fit_verification` (`UnverifiedFits`),
/// one stating the sampling margin 1 (`DigestMismatch`), each re-pinned.
#[test]
fn the_four_tools_refuse_the_records_copies_fits_and_margin_by_name() {
    let (store, model) = (store_bytes(), model_text().into_bytes());
    for (name, record, refusal) in plants() {
        let case = Case::new(&format!("flavour_{name}"), &store, &record, &model, None);
        for (tool, rc, e) in four_tools(&case) {
            assert_refused(rc, &e, refusal);
            assert!(!case.dir.join("report.json").exists(), "{name} {tool}: a refused binding writes no report");
        }
    }
}

/// A record that states `fit_verification` `{fits 6, verified 6, unverified 1}` is refused `UnverifiedFits` by
/// `bind_tool` and by the four tools, as the writer refuses it.
#[test]
fn a_stated_unverified_fit_is_refused_unverified_fits_by_the_library_and_the_four_tools() {
    let mut r = genuine(1);
    r["fit_verification"] = serde_json::json!({"fits": 6, "verified": 6, "unverified": 1});
    let d = refused(bind(&r), UNVERIFIED_FITS);
    assert!(d.contains("unverified"), "{d}");
    let (store, model) = (store_bytes(), model_text().into_bytes());
    let case = Case::new("c5_unverified_1", &store, &r, &model, None);
    for (tool, rc, e) in four_tools(&case) {
        assert_refused(rc, &e, UNVERIFIED_FITS);
        assert!(!e.contains("RecordNotFinal"), "{tool}: {e}");
    }
}

/// `reality`'s arguments for the bound cases `cases`, one `--model-file` (theirs), the parameters file and its pin, the
/// bases directory.
fn reality_args(cases: &[&Case], params: &std::path::Path, params_pin: Option<&str>, bases: &std::path::Path, out: &str) -> Vec<String> {
    let mut a = s(&["reality", "--parameters-file", &p(params), "--bases", &p(bases), "--entries", "none", "--prefixes", "none",
        "--out", out, "--model-file", &p(&cases[0].model)]);
    if let Some(pin) = params_pin {
        a.extend(s(&["--parameters-sha256", pin]));
    }
    for c in cases {
        a.extend(s(&["--store", &p(&c.store), "--step", &p(&c.step), "--step-sha256", &c.pin]));
    }
    a
}

/// The bytes of an EMPTY basis Q (`{"elements": []}`, gzipped): a fixture the basis reader admits for any model.
fn empty_q() -> Vec<u8> {
    use std::io::Write;
    let mut z = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    z.write_all(br#"{"elements": []}"#).unwrap();
    z.finish().unwrap()
}

/// A bases directory holding `q` as `sm_ng`'s counterterm basis, under `dir`.
fn bases_with(dir: &std::path::Path, q: &[u8]) -> std::path::PathBuf {
    let bases = dir.join("bases_q");
    std::fs::create_dir_all(bases.join("bases")).unwrap();
    std::fs::write(bases.join("bases/sm_ng_counterterm_Q.json.gz"), q).unwrap();
    bases
}

/// Two records of the symbolic model `sm_ng`, of orders 1 and 2, both naming the basis Q, through `reality`'s parts (a)
/// and (b): each store is read on ITS OWN record's model, the port model at that record's order (the order-2 store at
/// `step_model(sm_ng, 2)`'s sampling size, not the first store's), and the verdict's `stores[i].read_on` is the model
/// its basis and fit were made on (the same `m`), so the basis and fit on the first store's model are seen.
#[test]
fn reality_reads_each_store_on_its_own_records_model() {
    let (store, model) = (store_bytes(), model_text().into_bytes());
    let (one, _) = feynkit_renorm::classes::step_model("sm_ng", 1, None).unwrap();
    let (two, _) = feynkit_renorm::classes::step_model("sm_ng", 2, None).unwrap();
    assert_ne!(one.generations(), two.generations());
    let q = empty_q();
    let (mut r1, mut r2) = (genuine(1), genuine(2));
    tie_counterterm(&mut r1, &sha256_hex(&q));
    tie_counterterm(&mut r2, &sha256_hex(&q));
    let c1 = Case::new("reality_o1", &store, &r1, &model, None);
    let c2 = Case::new("reality_o2", &store, &r2, &model, None);
    let bases = bases_with(&c1.dir, &q);
    let out = c1.dir.join("report.json");
    let (rc, e) = run(env!("CARGO_BIN_EXE_feynkit-ng-compare"), &reality_args(&[&c1, &c2], &c1.model, Some(&sha256_hex(&model)), &bases, &p(&out)));
    for (c, order, size) in [(&c1, 1, one.generations()), (&c2, 2, two.generations())] {
        let want = format!(
            "reality (store) {}: read on the port model sm_ng of its own step record, order {order}, sampling size {size}",
            p(&c.store)
        );
        assert!(e.lines().any(|l| l == want), "{want:?} not in\n{e}");
    }
    assert_eq!(rc, 0, "{e}");
    let v: Value = serde_json::from_slice(&std::fs::read(&out).unwrap()).unwrap();
    assert_eq!(v["basis"]["sha256"], Value::String(sha256_hex(&q)), "{v}");
    let stores = v["stores"].as_array().unwrap();
    assert_eq!(stores.len(), 2, "{v}");
    for (s, order, size) in [(&stores[0], 1, one.generations()), (&stores[1], 2, two.generations())] {
        assert_eq!(s["read_on"]["model"], "sm_ng", "{s}");
        assert_eq!(s["read_on"]["order"], order, "{s}");
        assert_eq!(s["read_on"]["sampling_size"], size, "the basis and fit of the order-{order} store: {s}");
        assert_eq!(s["basis_elements"], 0, "{s}");
    }
}

/// The store reader reads the same store on the model of every order of `sm_ng` (the models differ only in their
/// sampling size, and the reader reads none: `OrderStore` holds the model's name and the symbol of its multiplicity
/// only). So the read of a store on the first store's model gives the same store, and no input can tell it apart;
/// what depends on the size is the basis and fit (the test above).
#[test]
fn the_store_read_is_the_same_on_the_model_of_every_order() {
    let store = String::from_utf8(store_bytes()).unwrap();
    let (one, _) = feynkit_renorm::classes::step_model("sm_ng", 1, None).unwrap();
    let (two, _) = feynkit_renorm::classes::step_model("sm_ng", 2, None).unwrap();
    assert_ne!(one.generations(), two.generations());
    let a = feynkit_renorm::store::OrderStore::from_json(&one, &store).unwrap();
    let b = feynkit_renorm::store::OrderStore::from_json(&two, &store).unwrap();
    assert!(a == b, "the store read on the models of orders 1 and 2 differs");
}

/// Two stores, one record naming the basis Q and one not, in both orders: each is refused `DigestMismatch` naming
/// the record that does not name Q, before check (a); with both records naming Q the run passes (the control).
#[test]
fn reality_refuses_a_basis_unless_every_record_names_it() {
    let (store, model) = (store_bytes(), model_text().into_bytes());
    let q = empty_q();
    let mut named = genuine(1);
    tie_counterterm(&mut named, &sha256_hex(&q));
    let a = Case::new("q_named", &store, &named, &model, None);
    let b = Case::new("q_not_named", &store, &genuine(1), &model, None);
    let bases = bases_with(&a.dir, &q);
    let exe = env!("CARGO_BIN_EXE_feynkit-ng-compare");
    let params = Some(sha256_hex(&model));
    for (order, cases) in [("named first", [&a, &b]), ("named second", [&b, &a])] {
        let out = a.dir.join(format!("report_{}.json", order.replace(' ', "_")));
        let (rc, e) = run(exe, &reality_args(&cases, &a.model, params.as_deref(), &bases, &p(&out)));
        assert_refused(rc, &e, DIGEST_MISMATCH);
        assert!(e.contains(&format!("the step record {} states", b.pin)), "{order}: {e}");
        assert!(!e.contains(&format!("the step record {} states", a.pin)), "{order}: {e}");
        assert!(e.contains("inputs.bases.counterterm"), "{order}: {e}");
        assert!(!e.contains("reality (a)"), "{order}: refused before check (a): {e}");
        assert!(!out.exists(), "{order}: a refused run writes no verdict");
    }
    let out = a.dir.join("report_control.json");
    let (rc, e) = run(exe, &reality_args(&[&a, &a], &a.model, params.as_deref(), &bases, &p(&out)));
    assert_eq!(rc, 0, "control, both records name Q: {e}");
}

/// the basis Q of another model (the one-family Q under the `sm_ng` name) is refused `DigestMismatch` by the records'
/// `inputs.bases.counterterm`, before the basis reader runs (in an earlier version only the basis reader refused it,
/// by its own structure check).
#[test]
fn reality_refuses_a_basis_the_records_do_not_name() {
    let (store, model) = (store_bytes(), model_text().into_bytes());
    let case = Case::new("reality_q", &store, &genuine(1), &model, None);
    let bases = case.dir.join("bases");
    std::fs::create_dir_all(&bases).unwrap();
    let q = std::fs::read(std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/bases/sm_one_family_counterterm_Q.json.gz")).unwrap();
    std::fs::write(bases.join("sm_ng_counterterm_Q.json.gz"), &q).unwrap();
    let out = p(&case.dir.join("report.json"));
    let (rc, e) = run(env!("CARGO_BIN_EXE_feynkit-ng-compare"), &reality_args(&[&case], &case.model, Some(&sha256_hex(&model)), &case.dir, &out));
    assert_refused(rc, &e, DIGEST_MISMATCH);
    assert!(e.contains("inputs.bases.counterterm"), "{e}");
    assert!(!e.contains("reality (a)"), "refused before check (a) and the basis reader: {e}");
}

/// the parameters file is bound by `--parameters-sha256`: a wrong pin is refused `DigestMismatch`, a missing one
/// `Input` (before any binding).
#[test]
fn reality_refuses_a_parameters_file_by_its_pin() {
    let (store, model) = (store_bytes(), model_text().into_bytes());
    let case = Case::new("reality_params", &store, &genuine(1), &model, None);
    let out = p(&case.dir.join("report.json"));
    let exe = env!("CARGO_BIN_EXE_feynkit-ng-compare");
    let (rc, e) = run(exe, &reality_args(&[&case], &case.model, Some(&sha256_hex(b"another file")), &case.dir, &out));
    assert_refused(rc, &e, DIGEST_MISMATCH);
    assert!(e.contains("the parameters file's bytes have sha256"), "{e}");
    let (rc, e) = run(exe, &reality_args(&[&case], &case.model, None, &case.dir, &out));
    assert_refused(rc, &e, INPUT);
    assert!(e.contains("--parameters-sha256"), "{e}");
}
