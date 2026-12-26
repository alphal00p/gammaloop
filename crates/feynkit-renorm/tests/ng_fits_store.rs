//! The store of `sm_ng` (`fr/store.rs`): the header names the symbolic multiplicity, flavoured entries
//! with powers of `N_g` are written and read back by value.

mod ng_fits_support;
mod support;

use feynkit_renorm::{bases::all_order_basis_on, classes::canonical, spec::Model};
use ng_fits_support::*;

// ------------------------------------------------------------------------------ the store

/// The store of `sm_ng` (`fr/store.rs`): the header names the model and its symbolic multiplicity
/// (`"generations": "N_g"`, after the model; absent for a numeric model); an entry with flavour labels,
/// matrices and powers of `N_g` is written and read back by value; a header of `sm_ng` without the
/// multiplicity, or a store of `sm_ng` read with `sm_one_family`, is refused.
#[test]
fn the_store_of_sm_ng_names_its_multiplicity_and_keeps_flavoured_densities() {
    use feynkit_renorm::store::{OrderStore, Role, StoreEntry};
    let ng = sm_ng(1);
    let lead = canonical(&ng, &class(&["B", "B"]));
    let q = canonical(&ng, &class(&["Qbar", "Q", "B"]));
    let basis = all_order_basis_on(&ng, 0, 1, Some(&[lead, q])).unwrap();
    let ctx = context(&ng, 1);
    let pick = |w: &str| {
        let e = basis
            .elements
            .iter()
            .find(|e| e.flavour.as_ref().is_some_and(|s| s.to_string() == w))
            .unwrap_or_else(|| panic!("an element {w}"));
        scale(&ng, &e.functional, &monomial(&ctx, &e.functional, 0))
    };
    let n_g = feynkit_renorm::functional::parameter(&ng, "N_g").unwrap();
    let plain = basis
        .elements
        .iter()
        .find(|e| e.leg_class.len() == 2 && e.flavour.as_ref().is_some_and(|s| s.degree() == 0))
        .unwrap();
    let with_n_g = scale(
        &ng,
        &plain.functional,
        &(monomial(&ctx, &plain.functional, 1)),
    );
    let f = sum(&[
        &pick("Tr(y_u y_u^dag)"),
        &pick("[y_d y_d^dag]_(0,0)"),
        &with_n_g,
    ]);
    assert!(
        feynkit_renorm::orders::contains(&f, n_g),
        "the entry holds N_g"
    );
    let mut store = OrderStore::for_model(&ng, 2).unwrap();
    store
        .add(
            StoreEntry::new(
                "deltaS1",
                1,
                Role::CtSingular,
                [((0, -1), f.clone())],
                "a flavoured test entry",
            )
            .unwrap(),
        )
        .unwrap();
    assert_eq!(store.generations(), Some("N_g"));
    let text = store.to_json().unwrap();
    let doc: serde_json::Value = serde_json::from_str(&text).unwrap();
    assert_eq!(doc["header"]["model"], "sm_ng");
    assert_eq!(doc["header"]["generations"], "N_g");
    let back = OrderStore::from_json(&ng, &text).unwrap();
    assert!(store.same_values(&back), "the flavoured entry read back");
    let read = back.entry("deltaS1").unwrap().coefficient((0, -1));
    assert!(equal_by_value(
        &ng,
        &read,
        &f,
        &read.leg_classes(ng.fields()).unwrap()
    ));
    // a header of sm_ng without its multiplicity: refused
    let mut bad = doc.clone();
    bad["header"].as_object_mut().unwrap().remove("generations");
    let e = OrderStore::from_value(&ng, &bad).unwrap_err().to_string();
    assert!(e.contains("generations"), "{e}");
    // a numeric model's store has no such key (and refuses one)
    let one = Model::builtin("sm_one_family").unwrap();
    let s1 = OrderStore::for_model(&one, 2).unwrap();
    assert_eq!(s1.generations(), None);
    let d1: serde_json::Value = serde_json::from_str(&s1.to_json().unwrap()).unwrap();
    assert!(d1["header"].get("generations").is_none());
    let mut planted = d1.clone();
    planted["header"]["generations"] = serde_json::json!("N_g");
    assert!(OrderStore::from_value(&one, &planted).is_err());
}
