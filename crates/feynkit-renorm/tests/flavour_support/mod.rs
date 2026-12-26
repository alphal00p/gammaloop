//! Support of the run checks with flavour matrices: the tree model in the
//! mass basis written from a run's store, the checks of
//! [`feynkit_renorm::flavour_checks`] on a run's outputs, and the oracle's
//! details of the same checks (`matching/sm_run.json.gz`) read as numbers.
#![allow(dead_code)]

use feynkit_renorm::{
    flavour_checks::{Reference, RunCheck, RunOptions, mass_basis_equivalence, run_checks},
    functional::LocalFunctional,
    spec::Model,
    store::OrderStore,
    writer::{WriterOptions, mass_basis, write_model},
};

/// The tree model in the mass basis from a store's tree entries (Feynman
/// gauge, coupling form, full objects split as in the renormalised model
/// that HepKIT loads): `(flavour-basis document, mass-basis document)`.
pub fn tree_models(model: &Model, store: &OrderStore) -> (serde_json::Value, serde_json::Value) {
    let mut o = WriterOptions::couplings(model);
    o.split_full_objects = true;
    o.max_loop_order = Some(0);
    let flavour = write_model(model, store, &o).unwrap();
    o.mass_basis = Some(mass_basis(model, "CKM").unwrap());
    let mass = write_model(model, store, &o).unwrap();
    mass.check_hatted().unwrap();
    (
        serde_json::from_str(&flavour.json_text()).unwrap(),
        serde_json::from_str(&mass.json_text()).unwrap(),
    )
}

/// The check "tree model in the mass basis loads in HepKIT" on given
/// documents: the mass-basis document loads with every rule it has, and it
/// is the flavour-basis model at the mass-basis point
/// ([`mass_basis_equivalence`]).
pub fn tree_mass_basis_check(
    model: &Model,
    flavour: &serde_json::Value,
    mass: &serde_json::Value,
) -> RunCheck {
    let text = serde_json::to_string(mass).unwrap();
    let loaded = feynkit_model::Model::from_json(&text)
        .unwrap_or_else(|e| panic!("the tree model in the mass basis does not load: {e}"));
    let rules = mass["vertex_rules"].as_array().map_or(0, Vec::len);
    let couplings = mass["couplings"].as_array().map_or(0, Vec::len);
    let loaded_rules = loaded.vertex_rules().len();
    let basis = mass_basis(model, "CKM").unwrap();
    let eq = mass_basis_equivalence(flavour, mass, &basis).unwrap();
    RunCheck {
        name: "tree model in the mass basis loads in HepKIT".into(),
        passed: loaded_rules == rules && eq.passed(),
        detail: format!(
            "{rules} vertex rules ({loaded_rules} loaded), {couplings} couplings; parametrisation diagonal {:?}, mixed {:?} (row side); \
             equal to the flavour-basis tree model at the mass-basis point: {} rules compared, {} non-zero couplings, {} flavour-basis rules zero there, {} failed{}",
            basis.diagonal,
            basis.mixed,
            eq.compared,
            eq.nonzero,
            eq.vanishing,
            eq.failed.len(),
            if eq.failed.is_empty() {
                String::new()
            } else {
                format!(
                    " ({})",
                    eq.failed
                        .iter()
                        .take(5)
                        .cloned()
                        .collect::<Vec<_>>()
                        .join("; ")
                )
            }
        ),
        skipped: None,
    }
}

/// The 13 checks of a three-family run of order 1 on its own data: the 12
/// of [`run_checks`] (store entries of the order, `X1`, the tree entries,
/// against the one-generation run) and the tree model in the mass basis.
pub fn run_flavour_checks(
    model: &Model,
    store: &OrderStore,
    x: &LocalFunctional,
    reference: Reference,
) -> Vec<RunCheck> {
    let mut checks = run_checks(model, store, 1, x, reference, &RunOptions::default()).unwrap();
    let (flavour, mass) = tree_models(model, store);
    checks.insert(0, tree_mass_basis_check(model, &flavour, &mass));
    checks
}

/// The integers of a detail text, in order.
pub fn integers(text: &str) -> Vec<i64> {
    let mut out = Vec::new();
    let mut cur = String::new();
    for c in text.chars().chain([' ']) {
        if c.is_ascii_digit() {
            cur.push(c);
        } else if !cur.is_empty() {
            out.push(cur.parse().unwrap());
            cur.clear();
        }
    }
    out
}

/// The oracle's check of that name in its three-family run
/// (`matching/sm_run.json.gz`): `(passed, detail)`.
pub fn oracle_check(name: &str) -> (bool, String) {
    let doc = super::store_support::json("matching/sm_run.json.gz");
    let c = doc["checks"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["name"] == name)
        .unwrap_or_else(|| panic!("the oracle has no check {name:?}"));
    (
        c["passed"].as_bool().unwrap(),
        c["detail"].as_str().unwrap().to_owned(),
    )
}

/// The `(classes, non-zero)` pairs of a detail (`"<n> classes (<m> non-zero)"`).
pub fn class_counts(detail: &str) -> Vec<(i64, i64)> {
    detail
        .split(';')
        .filter(|p| p.contains("classes ("))
        .map(|p| {
            let n = integers(p);
            (n[0], n[1])
        })
        .collect()
}

/// Every check against the oracle's check of the same name: both pass, the
/// counts of classes and non-zero classes per dimension and parameter point
/// equal (the family sums and covariance), the rule count of the tree model
/// in the mass basis equal. Returns the names that differ, with why.
pub fn against_the_oracle(checks: &[RunCheck]) -> Vec<String> {
    let mut bad = Vec::new();
    for c in checks {
        let (passed, detail) = oracle_check(&c.name);
        if !c.passed || !passed {
            bad.push(format!(
                "{}: passed {} (oracle {passed}): {}",
                c.name, c.passed, c.detail
            ));
            continue;
        }
        if c.name.starts_with("tree model") {
            if integers(&c.detail)[0] != integers(&detail)[0] {
                bad.push(format!(
                    "{}: {} against the oracle's {detail}",
                    c.name, c.detail
                ));
            }
        } else if class_counts(&c.detail) != class_counts(&detail) {
            bad.push(format!(
                "{}: {} against the oracle's {detail}",
                c.name, c.detail
            ));
        }
    }
    bad
}
