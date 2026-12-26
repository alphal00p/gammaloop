//! M13-ng step 3 (`fr/m13_ng/values.rs`): the comparison BY VALUE per group (operator, printed legs, canonical factor
//! with its power of `N_g`, `eta`, `eps`) of the run model's rules with the vertex functions the port's functionals
//! expect, in every field.
//!
//! - On the fixture `sm_ng` store (written by `write_loops_upto` at loop order 1): every group equal; a sign planted
//!   on one written coupling refused `m13ng_value`, naming its group.
//! - On the accepted one-family model `sm1f_multiplet_exact_rank.json` against the store it was written from
//!   (`sm_one_family_store_T2_verified.json`): every group of every operator equal (the conventions of the evaluator:
//!   SU(3) and SU(2) components, Lorentz, couplings, Laurent keys, against an independent writer's output).

mod ng_fits_support;
mod support;

use std::io::Read;

use feynkit_renorm::{
    bases::all_order_basis_on,
    classes::canonical,
    functional::LocalFunctional,
    m13_ng::values::{VALUE, ValueOptions, compare_values, expected_of_store},
    networks::build::NetModel,
    spec::Model,
    store::{OrderStore, Role, StoreEntry, json::Json},
    writer::{flavour_rows::write_loops_upto, generations, index_rules::layout_options},
};
use ng_fits_support::*;
use serde_json::Value;

fn gz(name: &str) -> String {
    let raw = std::fs::read(
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/multiplet")
            .join(name),
    )
    .expect("fixture");
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice())
        .read_to_string(&mut text)
        .expect("gzip");
    text
}

fn val(doc: &Json) -> Value {
    serde_json::from_str(&doc.dumps(Some(1), false)).unwrap()
}

fn base(one: &Model) -> Value {
    let store = OrderStore::from_json(one, &gz("sm_one_family_store_T2_verified.json.gz")).expect("the store");
    // The producers' fields the real path binds for the order-1 store with a symbolic N_g (prime offset 0),
    // declared as a binary's main declares them
    feynkit_renorm::certificate::set_producer_fields(&feynkit_renorm::certificate::engine_and_fit_window(0).unwrap());
    let w = generations::write(one, &store, &layout_options(one, "multiplet").unwrap(), Some(0))
        .expect("the N_g model");
    val(&w.document)
}

fn coefficient(ng: &Model) -> LocalFunctional {
    let lead = canonical(ng, &class(&["B", "B"]));
    let q = canonical(ng, &class(&["Qbar", "Q", "B"]));
    let basis = all_order_basis_on(ng, 0, 1, Some(&[lead, q])).unwrap();
    let ctx = context(ng, 1);
    let pick = |w: &str| {
        let e = basis
            .elements
            .iter()
            .find(|e| e.flavour.as_ref().is_some_and(|x| x.to_string() == w))
            .unwrap_or_else(|| panic!("an element {w}"));
        scale(ng, &e.functional, &monomial(&ctx, &e.functional, 0))
    };
    let plain = basis
        .elements
        .iter()
        .find(|e| e.leg_class.len() == 3 && e.flavour.as_ref().is_some_and(|s| s.degree() == 0))
        .unwrap();
    let with_n_g = scale(ng, &plain.functional, &monomial(&ctx, &plain.functional, 1));
    sum(&[&pick("Tr(y_u y_u^dag)"), &pick("[y_d y_d^dag]_(0,0)"), &with_n_g])
}

#[test]
fn the_fixture_rules_equal_the_expected_vertices_by_value_and_a_sign_is_refused() {
    let one = Model::builtin("sm_one_family").unwrap();
    let ng = sm_ng(1);
    let f = coefficient(&ng);
    let mut store = OrderStore::for_model(&ng, 2).unwrap();
    store
        .add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), f.clone())], "fixture").unwrap())
        .unwrap();
    let o = layout_options(&one, "multiplet").unwrap();
    let w = write_loops_upto(&one, &ng, &store, &o, &base(&one), 1).unwrap_or_else(|e| panic!("{e}"));
    let expected = vec![("DeltaS1".to_owned(), vec![((0u32, 0i32), f.clone())])];
    let check = |d: &Value| {
        let m = NetModel::from_text(&d.to_string()).unwrap_or_else(|e| panic!("admission: {e}"));
        let r = compare_values(&ng, &m, &expected, &ValueOptions::default()).unwrap_or_else(|e| panic!("{e}"));
        println!(
            "tuples {} groups {} nonzero {} values {} fields {}\n{:#?}",
            r.tuples, r.groups, r.nonzero, r.values, r.fields, r.failures
        );
        r
    };
    let r = check(&w.document);
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    assert!(r.groups >= 3 && r.nonzero >= 3, "{r:?}");
    // a sign on the coupling of the B B rule: refused by value, naming its group
    let bb = w.rules.iter().find(|n| n.contains("_B_B")).expect("a B B rule").clone();
    let mut d = w.document.clone();
    let rule = d["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["name"] == bb.as_str())
        .unwrap()
        .clone();
    let cn = rule["couplings"][0][0].as_str().unwrap().to_owned();
    let c = d["couplings"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|c| c["name"] == cn.as_str())
        .unwrap();
    let flip = |x: &str| format!("-({x})");
    let e = flip(c["expression"].as_str().unwrap());
    c["expression"] = Value::String(e);
    if let Some(t) = c.pointer_mut("/laurent/terms").and_then(Value::as_object_mut) {
        for v in t.values_mut() {
            *v = Value::String(flip(v.as_str().unwrap()));
        }
    }
    let r = check(&d);
    assert!(!r.failures.is_empty(), "the sign is refused");
    assert!(
        r.failures.iter().all(|x| x.starts_with(VALUE) && x.contains("DeltaS1") && x.contains("Tr(y_u y_u^dag)")),
        "{:?}",
        r.failures
    );
}

/// The evaluator's conventions on the accepted one-family model against the store it was written from: every group
/// of the operators named in `M13NG_OPS` (default: all of the store's that the file carries) equal by value.
#[test]
fn the_one_family_model_equals_its_store_by_value() {
    let one = Model::builtin("sm_one_family").unwrap();
    let store = OrderStore::from_json(&one, &gz("sm_one_family_store_T2_verified.json.gz")).expect("the store");
    let text = gz("sm1f_multiplet_exact_rank.json.gz");
    let m = NetModel::from_text(&text).unwrap_or_else(|e| panic!("admission: {e}"));
    let file_ops: std::collections::BTreeSet<String> = m.value["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|r| r["operator"].as_str().map(str::to_owned))
        .collect();
    let names: Vec<String> = store.entries().iter().map(|e| e.name.clone()).collect();
    println!("file operators {file_ops:?}\nstore entries {names:?}");
    let ops: std::collections::BTreeSet<String> = match std::env::var("M13NG_OPS") {
        Ok(v) => v.split(',').map(str::to_owned).collect(),
        Err(_) => file_ops.iter().filter(|o| names.contains(o)).cloned().collect(),
    };
    let expected = expected_of_store(&store, &ops);
    let opts = ValueOptions::default();
    let t = std::time::Instant::now();
    let r = compare_values(&one, &m, &expected, &opts).unwrap_or_else(|e| panic!("{e}"));
    println!(
        "ops {ops:?}: tuples {} groups {} nonzero {} values {} ({:.1} s) fields {}",
        r.tuples,
        r.groups,
        r.nonzero,
        r.values,
        t.elapsed().as_secs_f64(),
        r.fields
    );
    println!("zero on both sides at every sample: {}", r.zero.len());
    for z in &r.zero {
        println!("  {z}");
    }
    for f in r.failures.iter().take(60) {
        println!("{f}");
    }
    assert!(r.failures.is_empty(), "{} failures", r.failures.len());
}
