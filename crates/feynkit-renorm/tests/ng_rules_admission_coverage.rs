//! M13-ng step 1 (`fr/m13_ng.rs`): coverage both ways between the groups the port's functionals expect
//! (`flavour_split::split_functional`, never the writer) and the groups the run model writes (rows walked, couplings
//! expanded in `N_g`), on the fixture store of `tests/ng_rules_writer.rs`. Plants on the written model: D2 (a rule
//! deleted) and C3 (`N_g` dropped from a coupling: equal at `N_g = 1`), each refused by name `m13ng_coverage` naming
//! its group.

mod ng_fits_support;
mod support;

use std::{
    collections::{BTreeMap, BTreeSet},
    io::Read,
};

use feynkit_renorm::{
    bases::all_order_basis_on,
    classes::canonical,
    functional::LocalFunctional,
    m13_ng::{COVERAGE, METADATA, ORDERS, coverage, expected_groups, metadata, model_groups},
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
    // The producers' fields the real path binds for the order-1 store with a symbolic N_g (prime offset
    // 0), declared as a binary's main declares them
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

fn failures(doc: &Value, expected: &BTreeSet<feynkit_renorm::m13_ng::Group>) -> Vec<String> {
    let m = NetModel::from_text(&doc.to_string()).unwrap_or_else(|e| panic!("admission: {e}"));
    let written = model_groups(&m, &["DeltaS1".to_owned()].into()).unwrap();
    let f = coverage(expected, &written);
    println!("{f:?}");
    f
}

#[test]
fn the_written_groups_are_exactly_the_expected_ones_and_a_missing_or_extra_group_is_refused() {
    let one = Model::builtin("sm_one_family").unwrap();
    let ng = sm_ng(1);
    let f = coefficient(&ng);
    let mut store = OrderStore::for_model(&ng, 2).unwrap();
    store
        .add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), f.clone())], "fixture").unwrap())
        .unwrap();
    let o = layout_options(&one, "multiplet").unwrap();
    let w = write_loops_upto(&one, &ng, &store, &o, &base(&one), 1).unwrap_or_else(|e| panic!("{e}"));
    let expected = expected_groups(&ng, &[("DeltaS1".to_owned(), f)]).unwrap();
    println!("expected {expected:?}");
    // Counted by hand: `coefficient` adds three elements, each of one class and one flavour factor.
    assert_eq!(expected.len(), 3, "{expected:?}");
    let with = |word: &str| expected.iter().filter(|g| g.factor.contains(word)).map(|g| g.fields.len()).collect::<Vec<_>>();
    assert_eq!((with("Tr(y_u y_u^dag)"), with("[y_d y_d^dag]_(0,0)")), (vec![2], vec![3]), "{expected:?}");
    assert!(expected.iter().any(|g| g.factor.starts_with("N_g^1 ") && g.fields.len() == 3), "{expected:?}");
    assert!(failures(&w.document, &expected).is_empty());
    // The B B rule deleted (and its entry and its place in the operator)
    let bb = w.rules.iter().find(|n| n.contains("_B_B")).expect("a B B rule").clone();
    let mut d = w.document.clone();
    d["vertex_rules"].as_array_mut().unwrap().retain(|r| r["name"] != bb.as_str());
    if let Some(rules) = d.pointer_mut("/extensions/hepkit_renorm/index_model/rules").and_then(Value::as_object_mut) {
        rules.remove(&bb);
    }
    for op in d["operators"].as_array_mut().unwrap() {
        if let Some(l) = op["vertex_rules"].as_array_mut() {
            l.retain(|r| r != bb.as_str());
        }
    }
    let f = failures(&d, &expected);
    assert_eq!(f.len(), 1, "{f:?}");
    assert!(f[0].starts_with(&format!("{COVERAGE}: expected and not written: DeltaS1")) && f[0].contains("Tr(y_u y_u^dag)"), "{f:?}");
    // N_g dropped from the coupling that carries it (the value at N_g = 1 unchanged)
    let mut d = w.document.clone();
    let c = d["couplings"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|c| c["expression"].as_str().unwrap().ends_with(")*N_g)"))
        .expect("a coupling ((c)*N_g)");
    // ((c)*N_g) -> ((c))
    let drop = |x: &str| x.strip_suffix("*N_g)").map(|y| format!("{y})")).unwrap_or_else(|| x.to_owned());
    let e = drop(c["expression"].as_str().unwrap());
    c["expression"] = Value::String(e);
    if let Some(t) = c.pointer_mut("/laurent/terms").and_then(Value::as_object_mut) {
        for v in t.values_mut() {
            *v = Value::String(drop(v.as_str().unwrap()));
        }
    }
    let f = failures(&d, &expected);
    assert_eq!(f.len(), 2, "{f:?}");
    assert!(f.iter().any(|x| x.contains("expected and not written") && x.contains("N_g^1 ")), "{f:?}");
    assert!(f.iter().any(|x| x.contains("written and not expected")), "{f:?}");
}

/// M13-ng's metadata checks on the fixture's written model: clean, then D4 (b) (a coupling's YUK changed: the value
/// is unchanged) refused `m13ng_orders` alone; D4 (c) (a Laurent term changed with the expression intact) is refused
/// before, at the admission (format 2's parser), which every input of M13-ng passes.
#[test]
fn the_metadata_checks_see_a_wrong_yuk_and_the_admission_a_laurent_block_that_is_not_the_expression() {
    let one = Model::builtin("sm_one_family").unwrap();
    let ng = sm_ng(1);
    let mut store = OrderStore::for_model(&ng, 2).unwrap();
    store
        .add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), coefficient(&ng))], "fixture").unwrap())
        .unwrap();
    let o = layout_options(&one, "multiplet").unwrap();
    let w = write_loops_upto(&one, &ng, &store, &o, &base(&one), 1).unwrap_or_else(|e| panic!("{e}"));
    let expected: BTreeMap<String, (i64, BTreeSet<String>)> =
        [("DeltaS1".to_owned(), (1, ["ct_finite".to_owned()].into()))].into();
    let check = |d: &Value| -> Vec<String> {
        let m = NetModel::from_text(&d.to_string()).unwrap_or_else(|e| panic!("admission: {e}"));
        let f = metadata(&ng, &m, &expected).unwrap();
        println!("{f:?}");
        f
    };
    assert!(check(&w.document).is_empty());
    // The written rules against an operator of another loop order and another role (the defect is the mismatch; a
    // document whose role or loop order disagrees with its coupling orders is refused by format 2 first)
    let m = NetModel::from_text(&w.document.to_string()).unwrap();
    let other: BTreeMap<String, (i64, BTreeSet<String>)> =
        [("DeltaS1".to_owned(), (2, ["breaking".to_owned()].into()))].into();
    let f = metadata(&ng, &m, &other).unwrap();
    println!("D4 (a): {f:?}");
    // per rule its loop order and its role; per cell its CT tag against the loop order 2
    assert_eq!(f.iter().filter(|x| x.starts_with(METADATA)).count(), 2 * w.rules.len(), "{f:?}");
    assert!(
        f.iter().all(|x| x.starts_with(METADATA) || (x.starts_with(ORDERS) && x.contains("CT 1, loop order 2"))),
        "{f:?}"
    );
    // the role alone: one m13ng_metadata per rule, nothing else
    let role: BTreeMap<String, (i64, BTreeSet<String>)> =
        [("DeltaS1".to_owned(), (1, ["breaking".to_owned()].into()))].into();
    let f = metadata(&ng, &m, &role).unwrap();
    assert_eq!(f.len(), w.rules.len(), "{f:?}");
    assert!(f.iter().all(|x| x.starts_with(METADATA) && x.contains("role ct_finite")), "{f:?}");
    let new: BTreeSet<String> = w.rules.iter().cloned().collect();
    let cells: BTreeSet<String> = w.document["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|r| r["name"].as_str().is_some_and(|n| new.contains(n)))
        .flat_map(|r| r["couplings"].as_array().unwrap().iter().flat_map(|row| row.as_array().unwrap().clone()))
        .filter_map(|c| c.as_str().map(str::to_owned))
        .collect();
    // YUK 2 -> 0 on a coupling of the [y_d y_d^dag] row
    let mut d = w.document.clone();
    let c = d["couplings"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|c| cells.contains(c["name"].as_str().unwrap()) && c["orders"].to_string().contains("[\"YUK\",2]"))
        .expect("a written coupling with YUK 2");
    for p in c["orders"].as_array_mut().unwrap() {
        if p[0] == "YUK" {
            p[1] = serde_json::json!(0);
        }
    }
    let f = check(&d);
    assert!(!f.is_empty() && f.iter().all(|x| x.starts_with(ORDERS)), "{f:?}");
    // A Laurent term doubled, the expression intact
    let mut d = w.document.clone();
    let c = d["couplings"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|c| cells.contains(c["name"].as_str().unwrap()) && c.pointer("/laurent/terms/0").is_some())
        .expect("a written coupling with a Laurent term 0");
    let t = c.pointer("/laurent/terms/0").unwrap().as_str().unwrap().to_owned();
    *c.pointer_mut("/laurent/terms/0").unwrap() = Value::String(format!("(2)*({t})"));
    let e = NetModel::from_text(&d.to_string()).err().expect("refused at admission");
    println!("D4 (c): {e}");
    assert!(e.to_string().contains("format2_parser") && e.to_string().contains("Laurent block"), "{e}");
}
