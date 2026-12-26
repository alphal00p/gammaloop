//! The writer on three families against the committed files of the oracle
//! (`written/sm_bmhv.json.gz`, `written/sm_bmhv_mass_basis.json.gz`: gzips of
//! `models/generated/*.json` of the Python oracle): general complex Yukawa
//! matrices and the mass basis (CKM), from the frozen three-family store, in
//! canonical form; then the binding hatted form (the same file except the rules
//! of the evanescent operators, which pass the test on the heads). The values
//! of every rule are checked by the oracle's reader in the gate.

mod store_support;

use feynkit_renorm::{
    spec::Model,
    store::json::Json,
    writer::{WriterOptions, mass_basis, write_model},
};
use serde_json::Value;
use store_support::{canonical_model, frozen_store, json, model, report};

fn to_value(doc: &Json) -> Value {
    serde_json::from_str(&doc.dumps(None, false)).expect("valid JSON")
}

fn without(doc: &Value, operators: &[&str]) -> Value {
    let mut d = doc.clone();
    d["vertex_rules"]
        .as_array_mut()
        .unwrap()
        .retain(|r| !operators.contains(&r["operator"].as_str().unwrap()));
    d
}

fn check(m: &Model, golden: &str, file: &str, basis: bool) {
    let store = frozen_store(m);
    let golden_name = golden;
    let golden = canonical_model(&json(golden));
    let mut o = WriterOptions::couplings(m);
    o.split_full_objects = true; // the frozen store is full minus barred
    if basis {
        o.mass_basis = Some(mass_basis(m, "CKM").unwrap());
    }
    let mut oracle = o.clone();
    oracle.hatted_form = false;
    let written = write_model(m, &store, &oracle).expect("written");
    if let Ok(dir) = std::env::var("FEYNKIT_RENORM_WRITER_OUT") {
        let path = std::path::Path::new(&dir).join(file.replace(".json", "_oracle_form.json"));
        std::fs::write(path, written.json_text()).unwrap();
    }
    assert_eq!(
        report(&canonical_model(&to_value(&written.document)), &golden),
        "",
        "{file}"
    );
    let hatted = write_model(m, &store, &o).expect("written");
    if let Ok(dir) = std::env::var("FEYNKIT_RENORM_WRITER_OUT") {
        std::fs::write(std::path::Path::new(&dir).join(file), hatted.json_text()).unwrap();
    }
    let h = canonical_model(&to_value(&hatted.document));
    let evanescent = ["Delta1", "bd_deltaS1", "bd_DeltaS1"];
    assert_eq!(
        report(&without(&h, &evanescent), &without(&golden, &evanescent)),
        "",
        "{file}"
    );
    assert!(hatted.check_hatted().expect("hatted") > 0);
    // the hatted evanescent rules by value against the committed file
    store_support::values::assert_same_values(
        &to_value(&hatted.document),
        &json(golden_name),
        Some(&evanescent),
        &format!("{file}: evanescent rules, hatted form vs committed"),
    );
}

#[test]
#[ignore = "over 60 s: the three-family renormalised model"]
fn the_three_family_model_reproduces_the_committed_file() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    check(
        &model("sm"),
        "written/sm_bmhv.json.gz",
        "sm_bmhv.json",
        false,
    );
}

#[test]
#[ignore = "over 60 s: the three-family renormalised model in the mass basis"]
fn the_mass_basis_model_reproduces_the_committed_file() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    check(
        &model("sm"),
        "written/sm_bmhv_mass_basis.json.gz",
        "sm_bmhv_mass_basis.json",
        true,
    );
}

#[test]
fn the_mass_basis_is_refused_where_the_oracle_refuses_it() {
    let m = model("sm");
    let b = mass_basis(&m, "CKM").unwrap();
    assert_eq!(b.diagonal, ["y_u", "y_e"]);
    let mut o = WriterOptions::couplings(&m);
    o.mass_basis = Some(feynkit_renorm::writer::MassBasis {
        diagonal: vec!["y_u".into()],
        mixed: vec![],
    });
    // a basis that does not list every matrix once
    let err = write_model(&m, &frozen_store(&m), &o).unwrap_err();
    assert!(
        err.to_string().contains("every flavour matrix once"),
        "{err}"
    );
}
