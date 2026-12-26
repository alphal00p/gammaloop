//! THE B CHECK of the order-1 store of `sm_ng` (`ng_compare::bcheck`), on REAL inputs: the store the order step made
//! from a run of order 1 (fixture `tests/fixtures/ng_store_o1/sm_ng_store_o1.json.gz`), the run's class records, gate
//! verdict and plan, at `N = 3` and `N = 4` (the value sets of `ng_flavour_support`: the bytes of the digest-bound
//! files of the check of every class). The genuine store equals the records' contracted values on every row of the
//! classes; one coefficient of one entry changed is refused `value_differs` at both sizes; the same term times `N_g /
//! 3` (invisible at `N = 3` alone) passes at `N = 3` and is refused at `N = 4`; another pin and a values file under
//! another digest are refused before any value is compared.
//!
//! One test per plant, each on a PRIVATE copy of the committed fixture (the accepted inputs unchanged), each refused
//! by name: a non-zero term in a zero slot, an entry removed together with its declaration, missing entries and keys,
//! a piece stored on a class with an antighost leg, a coefficient of too high a degree in the multiplicity, and a
//! covariance run with nothing tested.

mod modelbind_support;
mod ng_flavour_support;
mod ng_reader_support;

use std::path::PathBuf;

use feynkit_renorm::{
    group_graphs::sha256_hex,
    ng_compare::bcheck::{BCheck, BInput, Plant, bcheck},
    store::OrderStore,
};
use ng_reader_support::{CLASSES, gz, model_text};
use serde_json::Value;
use symbolica::atom::{Atom, AtomCore, AtomView};

fn values_bytes(n: u32) -> Vec<u8> {
    let (v, name) = match n {
        3 => (ng_flavour_support::five_space_numeric(), "sm_ng_n3"),
        _ => (ng_flavour_support::five_space_numeric_n4(), "sm_ng_n4"),
    };
    let set = v["extensions"]["hepkit_renorm"]["index_model"]["values"][name].clone();
    (serde_json::to_string(&serde_json::json!({"name": name, "values": set})).unwrap() + "\n").into_bytes()
}

/// A scratch directory with the fixture records at `<id>/class_record.json`.
fn records_dir(name: &str) -> PathBuf {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("ng_bcheck_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    for c in CLASSES {
        std::fs::create_dir_all(dir.join(c)).unwrap();
        std::fs::write(dir.join(c).join("class_record.json"), gz(&format!("tests/fixtures/ng_reader/{c}.class_record.json.gz")))
            .unwrap();
    }
    dir
}

fn run(dir: &PathBuf, ids: &[&str], n: u32, plant: Plant, pin: Option<&str>, values_sha: Option<&str>) -> Result<BCheck, String> {
    run_on(&fixture_store(), dir, ids, n, plant, pin, values_sha, 2)
}

const FIXTURE_STORE: &str = "tests/fixtures/ng_store_o1/sm_ng_store_o1.json.gz";

fn fixture_store() -> String {
    gz(FIXTURE_STORE)
}

#[allow(clippy::too_many_arguments)]
fn run_on(
    store: &str,
    dir: &PathBuf,
    ids: &[&str],
    n: u32,
    plant: Plant,
    pin: Option<&str>,
    values_sha: Option<&str>,
    samples: usize,
) -> Result<BCheck, String> {
    let plan = gz("tests/fixtures/ng_reader/order1_plan.json.gz");
    let verdict = gz("tests/fixtures/ng_reader/order1_verdict.json.gz").into_bytes();
    let values = values_bytes(n);
    let ids: Vec<String> = ids.iter().map(|c| (*c).to_owned()).collect();
    let plant_class: Vec<String> = ["Q", "Ubar", "H"].map(str::to_owned).to_vec();
    // the port model the store's step record binds (the CLI: ng_result::bind_tool); here the model the fixture's
    // header names
    let header: Value = serde_json::from_str(store).map_err(|e| e.to_string())?;
    let port = feynkit_renorm::spec::Model::builtin_spec(header["header"]["model"].as_str().unwrap_or_default())
        .map_err(|e| e.to_string())?;
    bcheck(&BInput {
        store_text: store,
        store_sha256: &sha256_hex(store.as_bytes()),
        verdict: &verdict,
        verdict_pin: pin.unwrap_or(&sha256_hex(&verdict)),
        plan_text: &plan,
        model_text: &model_text(),
        port: &port,
        classes_dir: dir,
        ids: Some(&ids),
        values: &values,
        values_sha256: values_sha.unwrap_or(&sha256_hex(&values)),
        samples,
        plant,
        plant_class: Some(&plant_class),
    })
}

#[test]
fn the_store_equals_the_records_at_n_3_and_at_n_4() {
    let dir = records_dir("genuine");
    // the four generated classes of the fixtures and two classes of ghost number 1 the plan proves empty without
    // listing their legs (their class fields are the class: zero data)
    let mut ids: Vec<&str> = CLASSES.to_vec();
    ids.extend(["gh_G_gh_G_gh_G_src_gh_B", "gh_W_gh_W_gh_W_src_gh_B"]);
    for n in [3, 4] {
        let r = run(&dir, &ids, n, Plant::None, None, None).unwrap_or_else(|e| panic!("N = {n}: {e}"));
        assert!(r.pass(), "N = {n}: {:?}", r.refusals);
        assert_eq!(r.n, u64::from(n));
        assert_eq!(r.report["classes"], 6, "{}", r.report);
        // every row of ghost number 0 on the four classes: deltaS1, deltaS1_eta (3 keys), E1 (2 keys); every row of
        // ghost number 1 on the two: DeltaS1, hatDelta1 (2 keys), Lambda1 (3 keys)
        assert_eq!(r.decisions, 4 * 6 + 2 * 6, "{}", r.report["rows"]);
        assert!(r.nonzero >= 8, "non-vacuous: deltaS1 and deltaS1_eta (0, -1) on the four classes: {}", r.report["rows"]);
    }
    let _ = std::fs::remove_dir_all(dir);
}

#[test]
fn one_coefficient_changed_is_refused_at_both_sizes_and_an_n_g_over_3_alias_at_n_4() {
    let dir = records_dir("plants");
    let only = ["Q_Ubar_H"];
    for n in [3, 4] {
        let r = run(&dir, &only, n, Plant::OneCoefficient, None, None).unwrap();
        assert!(!r.pass());
        assert_eq!(r.refusals.len(), 1, "{:?}", r.refusals);
        assert_eq!(r.refusals[0].name, "value_differs");
        assert!(r.refusals[0].detail.starts_with(&format!("deltaS1 (0, -1) on Q Ubar H at N = {n}")), "{}", r.refusals[0]);
        let a = run(&dir, &only, n, Plant::Alias, None, None).unwrap();
        if n == 3 {
            assert!(a.pass(), "the alias N_g / 3 is invisible at N = 3: {:?}", a.refusals);
        } else {
            assert_eq!(a.refusals.len(), 1, "{:?}", a.refusals);
            assert_eq!(a.refusals[0].name, "value_differs");
            assert!(a.refusals[0].detail.starts_with("deltaS1 (0, -1) on Q Ubar H at N = 4"), "{}", a.refusals[0]);
        }
    }
    let _ = std::fs::remove_dir_all(dir);
}

#[test]
fn the_records_are_read_only_through_the_pin_and_the_tables_only_under_their_digest() {
    let dir = records_dir("pins");
    let e = run(&dir, &["Q_Ubar_H"], 3, Plant::None, Some(&"0".repeat(64)), None).unwrap_err();
    assert!(e.starts_with("BindingNotThePin"), "{e}");
    let e = run(&dir, &["Q_Ubar_H"], 3, Plant::None, None, Some(&"0".repeat(64))).unwrap_err();
    assert!(e.contains("flavour_values_digest"), "{e}");
    let _ = std::fs::remove_dir_all(dir);
}

// The plants

/// The model the fixture is read with (`sm_ng` at the step minimum of order 1).
fn port() -> feynkit_renorm::spec::Model {
    ng_reader_support::port()
}

/// A class as the store's pieces key it (field names sorted).
fn class_of(c: &[&str]) -> Vec<String> {
    let mut c: Vec<String> = c.iter().map(|x| (*x).to_owned()).collect();
    c.sort();
    c
}

/// The piece of the fixture's `entry` at `key` on `class` (with its loop factor, as stored); `first`: its first term.
fn piece(entry: &str, key: (u32, i32), class: &[&str], first: bool) -> Atom {
    let store = OrderStore::from_json(&port(), &fixture_store()).unwrap();
    let pieces = store.entry(entry).unwrap().coefficient(key).by_class().unwrap();
    let p = pieces.get(&class_of(class)).filter(|p| !p.is_zero()).unwrap_or_else(|| panic!("{entry} {key:?}: no term on {class:?}"));
    let e = p.density().expression().clone();
    match (first, e.as_view()) {
        (true, AtomView::Add(a)) => a.iter().next().unwrap().to_owned(),
        _ => e,
    }
}

/// The multiplicity of the fixture's model as an atom.
fn n_g() -> Atom {
    Atom::var(feynkit_renorm::functional::parameter(&port(), "N_g").unwrap())
}

/// The fixture's Laurent text of `entry` at its key text `key` (the store's spelling: `-1`, `1,0`, ...).
fn text_at<'a>(doc: &'a mut Value, entry: &str, key: &str) -> &'a mut Value {
    let e = doc["entries"].as_array_mut().unwrap().iter_mut().find(|e| e["name"] == entry).unwrap();
    &mut e["laurent"][key]
}

/// `term` added to the text of `entry` at `key`.
fn add_term(doc: &mut Value, entry: &str, key: &str, term: &Atom) {
    let t = text_at(doc, entry, key);
    let old = t.as_str().unwrap().to_owned();
    *t = Value::String(format!("({old})+({})", term.to_canonical_string()));
}

/// A PRIVATE copy of the fixture with `edit` applied to its document. `consistent`: the header is made again by the
/// library for what the copy then holds (the plant removes an entry or key together with its declaration, so the
/// header and windows declare exactly what is stored); otherwise the copy keeps the fixture's header.
fn planted(consistent: bool, edit: impl FnOnce(&mut Value)) -> String {
    let mut v: Value = serde_json::from_str(&fixture_store()).unwrap();
    edit(&mut v);
    if !consistent {
        return v.to_string();
    }
    v.as_object_mut().unwrap().remove("header");
    OrderStore::from_value(&port(), &v).unwrap().to_native_json().unwrap()
}

/// Removes the entries `names` from the document, with their recorded classes.
fn without_entries(v: &mut Value, names: &[&str]) {
    v["entries"].as_array_mut().unwrap().retain(|e| !names.iter().any(|n| e["name"] == *n));
    if let Some(rc) = v["remainder_classes"].as_object_mut() {
        for n in names {
            rc.remove(*n);
        }
    }
}

fn names(r: &BCheck) -> std::collections::BTreeSet<&'static str> {
    r.refusals.iter().map(|x| x.name).collect()
}

fn refused_with(r: &BCheck, name: &str, starts: &str) -> bool {
    r.refusals.iter().any(|x| x.name == name && x.detail.starts_with(starts))
}

/// A non-zero `B B` term in the zero slot `E1 (1, 0)`. Compared (two samples), it is refused `value_differs`; with
/// zero samples the B check refuses the run `not_evaluated` before reading anything (it once passed it with 6/6
/// decisions and no value compared).
#[test]
fn b_zero_a_wrong_entry_with_zero_samples_is_refused_not_evaluated() {
    let dir = records_dir("b_zero");
    let term = piece("deltaS1", (0, -1), &["B", "B"], true);
    let store = planted(false, |v| {
        assert_eq!(text_at(v, "E1", "1,0").as_str(), Some("0"), "the fixture's E1 (1, 0) is zero");
        *text_at(v, "E1", "1,0") = Value::String(term.to_canonical_string());
    });
    let r = run_on(&store, &dir, &["B_B"], 3, Plant::None, None, None, 2).unwrap();
    assert!(!r.pass());
    assert!(refused_with(&r, "value_differs", "E1 (1, 0) on B B at N = 3"), "{:?}", r.refusals);
    let e = run_on(&store, &dir, &["B_B"], 3, Plant::None, None, None, 0).unwrap_err();
    assert!(e.starts_with("not_evaluated: zero samples per class"), "{e}");
    let _ = std::fs::remove_dir_all(dir);
}

/// `Lambda1` removed together with its header and window declaration (a consistent store): refused
/// `key_missing` by the order's own definition (it once passed 1023/1023).
#[test]
fn b_omit_consistent_lambda1_and_its_declaration_removed_is_refused_key_missing() {
    let dir = records_dir("b_omit");
    let store = planted(true, |v| without_entries(v, &["Lambda1"]));
    assert!(!store.contains("\"Lambda1\""), "the copy declares no Lambda1");
    let r = run_on(&store, &dir, &["Q_Ubar_H"], 3, Plant::None, None, None, 2).unwrap();
    assert!(!r.pass());
    assert_eq!(names(&r), std::collections::BTreeSet::from(["key_missing"]), "{:?}", r.refusals);
    assert!(refused_with(&r, "key_missing", "Lambda1: the entry is absent"), "{:?}", r.refusals);
    let _ = std::fs::remove_dir_all(dir);
}

/// A store with only `DeltaS1` and a store without any B* entry, both consistent: every absent entry of the
/// order's definition is refused `key_missing` by name, and `DeltaS1`'s row is not formed without `deltaS1`
/// (never zero).
#[test]
fn missing_entries_are_refused_key_missing() {
    let dir = records_dir("missing");
    let s2 = planted(true, |v| without_entries(v, &["deltaS1", "E1", "deltaS1_eta", "hatDelta1", "Lambda1"]));
    let r = run_on(&s2, &dir, &["Q_Ubar_H"], 3, Plant::None, None, None, 2).unwrap();
    assert!(!r.pass());
    assert_eq!(names(&r), std::collections::BTreeSet::from(["key_missing"]), "{:?}", r.refusals);
    for e in ["deltaS1", "E1", "deltaS1_eta", "hatDelta1", "Lambda1"] {
        assert!(refused_with(&r, "key_missing", &format!("{e}: the entry is absent")), "{e}: {:?}", r.refusals);
    }
    assert!(refused_with(&r, "key_missing", "DeltaS1 (0, 0): not compared"), "{:?}", r.refusals);
    let s3 = planted(true, |v| without_entries(v, &["E1", "deltaS1_eta", "hatDelta1", "Lambda1"]));
    let r = run_on(&s3, &dir, &["Q_Ubar_H"], 3, Plant::None, None, None, 2).unwrap();
    assert!(!r.pass());
    assert_eq!(names(&r), std::collections::BTreeSet::from(["key_missing"]), "{:?}", r.refusals);
    for e in ["E1", "deltaS1_eta", "hatDelta1", "Lambda1"] {
        assert!(refused_with(&r, "key_missing", &format!("{e}: the entry is absent")), "{e}: {:?}", r.refusals);
    }
    let _ = std::fs::remove_dir_all(dir);
}

/// The key `(1, 0)` removed from `E1` and `hatDelta1` with their windows (a consistent store): refused
/// `key_missing` naming both keys.
#[test]
fn missing_keys_are_refused_key_missing() {
    let dir = records_dir("keys");
    let store = planted(true, |v| {
        for e in ["E1", "hatDelta1"] {
            let ent = v["entries"].as_array_mut().unwrap().iter_mut().find(|x| x["name"] == e).unwrap();
            assert!(ent["laurent"].as_object_mut().unwrap().remove("1,0").is_some(), "{e} (1, 0)");
        }
    });
    let r = run_on(&store, &dir, &["Q_Ubar_H"], 3, Plant::None, None, None, 2).unwrap();
    assert!(!r.pass());
    assert_eq!(names(&r), std::collections::BTreeSet::from(["key_missing"]), "{:?}", r.refusals);
    assert!(refused_with(&r, "key_missing", "E1 (1, 0): the key is absent"), "{:?}", r.refusals);
    assert!(refused_with(&r, "key_missing", "hatDelta1 (1, 0): the key is absent"), "{:?}", r.refusals);
    let _ = std::fs::remove_dir_all(dir);
}

/// C10 (c): `deltaS1`'s `agh_G gh_G` piece added to `deltaS1_eta (0, -1)`, and `(N_g - 1)` times its `agh_W
/// gh_W` piece there: a B* row with a term on a class with an antighost leg is refused `c10c_stored` by name,
/// whatever the selection (it was once listed "C10 (c), not stored").
#[test]
fn c10c_antighost_terms_in_a_bstar_entry_are_refused_c10c_stored() {
    let dir = records_dir("c10c");
    let g = piece("deltaS1", (0, -1), &["agh_G", "gh_G"], false);
    let w = piece("deltaS1", (0, -1), &["agh_W", "gh_W"], false) * (n_g() - Atom::num(1));
    for (name, term, class) in [("gluon", g, "agh_G gh_G"), ("weak", w, "agh_W gh_W")] {
        let store = planted(false, |v| add_term(v, "deltaS1_eta", "-1", &term));
        let r = run_on(&store, &dir, &["Q_Ubar_H"], 3, Plant::None, None, None, 2).unwrap();
        assert!(!r.pass(), "{name}");
        assert_eq!(names(&r), std::collections::BTreeSet::from(["c10c_stored"]), "{name}: {:?}", r.refusals);
        assert!(
            refused_with(&r, "c10c_stored", &format!("deltaS1_eta (0, -1): a term on the class {class}")),
            "{name}: {:?}",
            r.refusals
        );
    }
    let _ = std::fs::remove_dir_all(dir);
}

/// The multiplicity's degree: `(N_g - 3)(N_g - 4)` times a `B B` term of `deltaS1 (0, -1)`, zero at both sizes, and
/// `(N_g - 1)(N_g - 3)(N_g - 4)` times a term of `hatDelta1 (0, 0)`: refused `flavour_split` by the comparison's
/// one bound `k + #traces <= 1`, before any value (they once passed 1536/1536).
#[test]
fn degree_beyond_the_loop_order_is_refused_flavour_split() {
    let dir = records_dir("degree");
    let n = n_g();
    let p1a = piece("deltaS1", (0, -1), &["B", "B"], true) * (n.clone() - Atom::num(3)) * (n.clone() - Atom::num(4));
    let store = OrderStore::from_json(&port(), &fixture_store()).unwrap();
    let hat = store.entry("hatDelta1").unwrap().coefficient((0, 0)).by_class().unwrap();
    let want = class_of(&["G", "Q", "Qbar", "gh_G"]);
    let class: Vec<String> = if hat.get(&want).is_some_and(|p| !p.is_zero()) {
        want
    } else {
        hat.iter().find(|(_, p)| !p.is_zero()).map(|(c, _)| c.clone()).expect("a term of hatDelta1 (0, 0)")
    };
    let c: Vec<&str> = class.iter().map(String::as_str).collect();
    let p1b = piece("hatDelta1", (0, 0), &c, true) * (n.clone() - Atom::num(1)) * (n.clone() - Atom::num(3)) * (n - Atom::num(4));
    for (name, entry, key, key_text, term) in [("p1a", "deltaS1", "-1", "(0, -1)", p1a), ("p1b", "hatDelta1", "0", "(0, 0)", p1b)] {
        let store = planted(false, |v| add_term(v, entry, key, &term));
        let r = run_on(&store, &dir, &["Q_Ubar_H"], 3, Plant::None, None, None, 2).unwrap();
        assert!(!r.pass(), "{name}");
        assert!(names(&r).contains("flavour_split"), "{name}: {:?}", r.refusals);
        assert!(
            r.refusals.iter().any(|x| x.name == "flavour_split"
                && x.detail.starts_with(&format!("{entry} {key_text} class"))
                && x.detail.contains("beyond the bound k + #traces <= 1")),
            "{name}: {:?}",
            r.refusals
        );
        assert!(r.report["degree"]["refused"].as_u64().unwrap() >= 1, "{name}: {}", r.report["degree"]);
    }
    let _ = std::fs::remove_dir_all(dir);
}

/// The genuine fixture's report states the rows of the order's definition, the degree bound held on every monomial,
/// and what B does not check.
#[test]
fn the_report_states_the_required_rows_the_degree_and_what_b_does_not_check() {
    let dir = records_dir("report");
    let r = run(&dir, &["Q_Ubar_H"], 3, Plant::None, None, None).unwrap();
    assert!(r.pass(), "{:?}", r.refusals);
    let req = r.report["required"]["entries"].as_array().unwrap();
    let got: Vec<(String, usize)> =
        req.iter().map(|e| (e["entry"].as_str().unwrap().to_owned(), e["keys"].as_array().unwrap().len())).collect();
    let want: Vec<(String, usize)> =
        [("deltaS1", 1), ("DeltaS1", 1), ("E1", 2), ("deltaS1_eta", 3), ("hatDelta1", 2), ("Lambda1", 3)]
            .map(|(a, b)| (a.to_owned(), b))
            .to_vec();
    assert_eq!(got, want);
    assert!(r.report["degree"]["monomials_held"].as_u64().unwrap() > 1000, "{}", r.report["degree"]);
    assert_eq!(r.report["degree"]["refused"], 0);
    assert!(r.report["not_checked_by_b"].as_str().unwrap().contains("b_d-closed"));
    assert_eq!(r.report["model"]["name"], "sm_ng");
    let _ = std::fs::remove_dir_all(dir);
}

// ------------------------------------------------------------------------------------------ the covariance command

/// `feynkit-ng-compare covariance` on a private copy written to disk, bound to a step record synthesized for it and the
/// run's model file: its exit code and report.
fn covariance(name: &str, store: &str, extra: &[&str]) -> (i32, Value) {
    let model = model_text();
    let record = modelbind_support::record_for(store.as_bytes(), model.as_bytes(), 1, 2);
    let case = modelbind_support::Case::new(&format!("cov_{name}"), store.as_bytes(), &record, model.as_bytes(), None);
    let out = case.dir.join("report.json");
    let mut args: Vec<String> = vec!["covariance".into()];
    args.extend(case.options());
    args.extend(["--order".into(), "1".into(), "--out".into(), out.to_str().unwrap().to_owned()]);
    args.extend(extra.iter().map(|x| (*x).to_owned()));
    let o = std::process::Command::new(env!("CARGO_BIN_EXE_feynkit-ng-compare")).args(&args).output().unwrap();
    let rc = o.status.code().unwrap_or(-1);
    let report: Value = serde_json::from_str(&std::fs::read_to_string(&out).unwrap_or_else(|_| {
        panic!("{name}: no report (rc {rc}): {}", String::from_utf8_lossy(&o.stderr))
    }))
    .unwrap();
    drop(case);
    (rc, report)
}

fn cov_refused(report: &Value, name: &str) -> bool {
    report["refusals"].as_array().unwrap().iter().any(|r| r["name"] == name)
}

/// The adopted store with zero samples is refused `no_samples` (exit 1, `all_covariant: false`); it
/// once reported success with nothing tested.
#[test]
fn covariance_zero_samples_is_refused() {
    let (rc, r) = covariance("zero", &fixture_store(), &["--samples", "0"]);
    assert_eq!(rc, 1, "{r}");
    assert_eq!(r["all_covariant"], false);
    assert!(cov_refused(&r, "no_samples"), "{}", r["refusals"]);
    assert_eq!(r["pieces_checked"], 0);
    assert_eq!(r["model"], "sm_ng", "the model the store's step record names");
    assert_eq!(r["binding"]["port_model"], "sm_ng");
    // The verdict states the limit of the model's binding, by exact text
    assert_eq!(r["model_binding"], feynkit_renorm::ng_result::MODEL_BINDING_LIMIT);
    // And the limit of the record's admission, by exact text
    assert_eq!(r["record_admission"], RECORD_ADMISSION, "{r}");
}

/// The `p3g` (every coefficient zero: refused `all_zero`) and `p3j` (only an antighost piece, which the library
/// cannot check: refused `not_checked`; declared, the run still has nothing tested: refused `nothing_tested`).
#[test]
fn covariance_with_nothing_tested_is_refused() {
    let all_zero = planted(false, |v| {
        for e in v["entries"].as_array_mut().unwrap() {
            for (_, t) in e["laurent"].as_object_mut().unwrap() {
                *t = Value::String("0".into());
            }
        }
    });
    let (rc, r) = covariance("p3g", &all_zero, &[]);
    assert_eq!((rc, &r["all_covariant"]), (1, &Value::Bool(false)), "{r}");
    assert!(cov_refused(&r, "all_zero"), "{}", r["refusals"]);
    let agh = piece("deltaS1", (0, -1), &["agh_W", "gh_W"], false);
    let only = planted(false, |v| {
        for e in v["entries"].as_array_mut().unwrap() {
            for (_, t) in e["laurent"].as_object_mut().unwrap() {
                *t = Value::String("0".into());
            }
        }
        *text_at(v, "deltaS1", "-1") = Value::String(agh.to_canonical_string());
    });
    let (rc, r) = covariance("p3j", &only, &[]);
    assert_eq!((rc, &r["all_covariant"]), (1, &Value::Bool(false)), "{r}");
    assert!(cov_refused(&r, "not_checked"), "{}", r["refusals"]);
    let (rc, r) = covariance("p3j_declared", &only, &["--declared-not-checked", "deltaS1 (0, -1): an antighost source image"]);
    assert_eq!((rc, &r["all_covariant"]), (1, &Value::Bool(false)), "{r}");
    assert!(!cov_refused(&r, "not_checked") && cov_refused(&r, "nothing_tested"), "{}", r["refusals"]);
}

// The limit in the printed verdicts

/// The limit of the record's admission, by exact text.
const RECORD_ADMISSION: &str =
    "record: admitted by its own fields under the caller's pin; acceptance is shown only by an accepted row naming binding.step_record.sha256";

/// The files of a bound run of the records' commands (`bcheck`, `ng-decode-check`): the fixture store bound to a
/// synthesized record and the run's model file, the run's verdict, plan, records and the values file at `N = 3`.
struct BoundRun {
    case: modelbind_support::Case,
    records: PathBuf,
    verdict: PathBuf,
    verdict_sha256: String,
    plan: PathBuf,
    values: PathBuf,
    values_sha256: String,
}

fn bound_run(name: &str) -> BoundRun {
    let (store, model) = (fixture_store(), model_text());
    let vb = gz("tests/fixtures/ng_reader/order1_verdict.json.gz").into_bytes();
    let pb = gz("tests/fixtures/ng_reader/order1_plan.json.gz").into_bytes();
    // the record states the run's gate verdict and plan
    let mut record = modelbind_support::record_for(store.as_bytes(), model.as_bytes(), 1, 2);
    modelbind_support::tie_run(&mut record, &sha256_hex(&vb), &sha256_hex(&pb));
    let case = modelbind_support::Case::new(name, store.as_bytes(), &record, model.as_bytes(), None);
    let (verdict, plan, values) = (case.dir.join("verdict.json"), case.dir.join("plan.json"), case.dir.join("n3.values.json"));
    std::fs::write(&verdict, &vb).unwrap();
    std::fs::write(&plan, &pb).unwrap();
    let values_bytes = values_bytes(3);
    std::fs::write(&values, &values_bytes).unwrap();
    BoundRun {
        records: records_dir(name),
        case,
        verdict,
        verdict_sha256: sha256_hex(&vb),
        plan,
        values,
        values_sha256: sha256_hex(&values_bytes),
    }
}

fn path(p: &std::path::Path) -> String {
    p.to_str().unwrap().to_owned()
}

/// The verdict `feynkit-ng-compare bcheck` writes carries `model_binding`, by exact text.
#[test]
fn the_bcheck_verdict_states_the_model_binding_limit() {
    let r = bound_run("bcheck_limit");
    let out = r.case.dir.join("report.json");
    let mut args: Vec<String> = vec!["bcheck".into()];
    args.extend(r.case.options());
    args.extend([
        "--verdict".into(), path(&r.verdict), "--verdict-sha256".into(), r.verdict_sha256.clone(),
        "--plan".into(), path(&r.plan), "--classes".into(), path(&r.records),
        "--values".into(), format!("{}:{}", path(&r.values), r.values_sha256),
        "--ids".into(), CLASSES.join(","), "--samples".into(), "1".into(), "--out".into(), path(&out),
    ]);
    let o = std::process::Command::new(env!("CARGO_BIN_EXE_feynkit-ng-compare")).args(&args).output().unwrap();
    let report: Value = serde_json::from_str(&std::fs::read_to_string(&out).unwrap_or_else(|_| {
        panic!("no report (rc {:?}): {}", o.status.code(), String::from_utf8_lossy(&o.stderr))
    }))
    .unwrap();
    assert_eq!(report["model_binding"], feynkit_renorm::ng_result::MODEL_BINDING_LIMIT, "{report}");
    assert_eq!(report["binding"]["port_model"], "sm_ng");
    // The limit of the record's admission, the verdict pin and the plan's digest
    assert_eq!(report["record_admission"], RECORD_ADMISSION, "{report}");
    assert_eq!(report["run_records"]["verdict_pin"], r.verdict_sha256.as_str(), "{report}");
    assert_eq!(report["run_records"]["plan_sha256"], sha256_hex(&std::fs::read(&r.plan).unwrap()).as_str(), "{report}");
    let _ = std::fs::remove_dir_all(&r.records);
}

/// The text verdict `feynkit-group-graphs ng-decode-check` prints has the line of the limit, by exact text.
#[test]
fn the_ng_decode_check_verdict_states_the_model_binding_limit() {
    let r = bound_run("decode_limit");
    let mut args: Vec<String> = vec!["ng-decode-check".into()];
    args.extend(r.case.options());
    args.extend([
        "--verdict".into(), path(&r.verdict), "--verdict-sha256".into(), r.verdict_sha256.clone(),
        "--plan".into(), path(&r.plan), "--classes".into(), path(&r.records),
        "--flavour-values".into(), path(&r.values), "--flavour-values-sha256".into(), r.values_sha256.clone(),
    ]);
    for c in CLASSES {
        args.extend(["--class".into(), c.to_owned()]);
    }
    let o = std::process::Command::new(env!("CARGO_BIN_EXE_feynkit-group-graphs")).args(&args).output().unwrap();
    let stdout = String::from_utf8_lossy(&o.stdout);
    assert!(
        stdout.lines().any(|l| l == feynkit_renorm::ng_result::MODEL_BINDING_LIMIT),
        "rc {:?}\n{stdout}\n{}",
        o.status.code(),
        String::from_utf8_lossy(&o.stderr)
    );
    assert!(stdout.lines().any(|l| l.starts_with("decode check: ")), "a verdict was printed: {stdout}");
    // The limit of the record's admission, a line of its own, by exact text
    assert!(stdout.lines().any(|l| l == RECORD_ADMISSION), "{stdout}");
    // One binding line, before any class line, with the store's sha256, the model file's path and sha256, the
    // record's order, the verdict pin and the plan's sha256
    let lines: Vec<&str> = stdout.lines().collect();
    let at = lines.iter().position(|l| l.starts_with("binding: ")).unwrap_or_else(|| panic!("no binding line: {stdout}"));
    assert_eq!(lines.iter().filter(|l| l.starts_with("binding: ")).count(), 1, "{stdout}");
    assert!(lines.iter().position(|l| l.starts_with("class ")).is_some_and(|c| at < c), "{stdout}");
    let b = lines[at];
    let store_sha = sha256_hex(fixture_store().as_bytes());
    let model_sha = sha256_hex(model_text().as_bytes());
    let plan_sha = sha256_hex(&std::fs::read(&r.plan).unwrap());
    for want in [
        format!("store {} sha256 {store_sha}", path(&r.case.store)),
        format!("model file {} sha256 {model_sha}", path(&r.case.model)),
        "order 1;".to_owned(),
        format!("verdict pin {}", r.verdict_sha256),
        format!("plan {} sha256 {plan_sha}", path(&r.plan)),
    ] {
        assert!(b.contains(&want), "{want:?} not in {b:?}");
    }
    let _ = std::fs::remove_dir_all(&r.records);
}

/// The two commands on a run (`bcheck` and `ng-decode-check`), with `--verdict` and `--plan` given: (exit code, stderr).
fn run_records_commands(r: &BoundRun, verdict: &std::path::Path, verdict_sha256: &str, plan: &std::path::Path) -> [(i32, String); 2] {
    let out = r.case.dir.join("report.json");
    let mut b: Vec<String> = vec!["bcheck".into()];
    b.extend(r.case.options());
    b.extend([
        "--verdict".into(), path(verdict), "--verdict-sha256".into(), verdict_sha256.to_owned(),
        "--plan".into(), path(plan), "--classes".into(), path(&r.records),
        "--values".into(), format!("{}:{}", path(&r.values), r.values_sha256),
        "--ids".into(), CLASSES.join(","), "--samples".into(), "1".into(), "--out".into(), path(&out),
    ]);
    let mut d: Vec<String> = vec!["ng-decode-check".into()];
    d.extend(r.case.options());
    d.extend([
        "--verdict".into(), path(verdict), "--verdict-sha256".into(), verdict_sha256.to_owned(),
        "--plan".into(), path(plan), "--classes".into(), path(&r.records),
        "--flavour-values".into(), path(&r.values), "--flavour-values-sha256".into(), r.values_sha256.clone(),
    ]);
    for c in CLASSES {
        d.extend(["--class".into(), c.to_owned()]);
    }
    let run = |exe: &str, args: &[String]| {
        let o = std::process::Command::new(exe).args(args).output().unwrap();
        (o.status.code().unwrap_or(-1), String::from_utf8_lossy(&o.stderr).into_owned())
    };
    [run(env!("CARGO_BIN_EXE_feynkit-ng-compare"), &b), run(env!("CARGO_BIN_EXE_feynkit-group-graphs"), &d)]
}

/// The refusal line of a command: exit 2, `REFUSED <name>:` and no other refusal before it.
fn assert_refused(rc: i32, stderr: &str, name: &str) {
    assert_eq!(rc, 2, "{stderr}");
    let first = stderr.find("REFUSED ").unwrap_or_else(|| panic!("no refusal: {stderr}"));
    assert!(stderr[first..].starts_with(&format!("REFUSED {name}: ")), "{stderr}");
}

/// The run's gate verdict and plan are the ones the store's step record names. A plant (the run's verdict with one
/// newline appended, re-pinned: the binding of the records admits it by its own pin) and the run's plan with one byte
/// changed are refused `DigestMismatch` by both commands, before anything else is read (in an earlier version both
/// commands passed the first).
#[test]
fn a_verdict_or_plan_the_record_does_not_name_is_refused_digest_mismatch() {
    let r = bound_run("run_records");
    let mut vb = std::fs::read(&r.verdict).unwrap();
    vb.push(b'\n');
    let v_nl = r.case.dir.join("verdict_nl.json");
    std::fs::write(&v_nl, &vb).unwrap();
    for (rc, e) in run_records_commands(&r, &v_nl, &sha256_hex(&vb), &r.plan) {
        assert_refused(rc, &e, feynkit_renorm::ng_result::DIGEST_MISMATCH);
        assert!(e.contains("inputs.binding.pin"), "{e}");
    }
    let mut pb = std::fs::read(&r.plan).unwrap();
    let i = pb.iter().position(|b| b.is_ascii_digit()).unwrap();
    pb[i] = if pb[i] == b'9' { b'8' } else { pb[i] + 1 };
    let p_changed = r.case.dir.join("plan_changed.json");
    std::fs::write(&p_changed, &pb).unwrap();
    for (rc, e) in run_records_commands(&r, &r.verdict, &r.verdict_sha256, &p_changed) {
        assert_refused(rc, &e, feynkit_renorm::ng_result::DIGEST_MISMATCH);
        assert!(e.contains("inputs.plan.sha256"), "{e}");
    }
    let _ = std::fs::remove_dir_all(&r.records);
}
