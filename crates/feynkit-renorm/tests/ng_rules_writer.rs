//! The writer of the loop-order-1 rules of `sm_ng` with flavour rows (`fr/writer/flavour_rows.rs`), on a FIXTURE
//! store of `sm_ng` in the header format of `ng-fits` (`fr/store.rs`: `"model": "sm_ng"`, `"generations": "N_g"`): a
//! `DeltaS1` entry with a closed trace on `B B`, an open chain and an `N_g` term on `Qbar Q B`. Checked: the merged
//! document is admitted for a run; every written row walks back (N2's walker) to a word of the store's flavour split
//! with its power of `N_g` in the coupling, never a closed delta; the factors written are exactly the store's; `N_g`
//! is an external parameter and no value set of the index model gives it a dimension. Refused by name: the
//! one-family writer handed the `N_g` model (the component expansion `n.pow(#internal labels)` of `writer.rs` is
//! never reached on the `N_g` path).

mod ng_fits_support;
mod support;

use std::{collections::BTreeSet, io::Read};

use feynkit_renorm::{
    bases::all_order_basis_on,
    classes::canonical,
    flavour_split::flavour_split,
    networks::build::NetModel,
    ng_rules::walk_row,
    spec::Model,
    store::{OrderStore, Role, StoreEntry, json::Json},
    writer::{
        flavour_rows::{self, write_loops_upto},
        generations,
        index_rules::layout_options,
    },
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

/// The loop-order-0 `N_g` document (N1's route).
fn base() -> Value {
    let m = Model::builtin("sm_one_family").unwrap();
    let store = OrderStore::from_json(&m, &gz("sm_one_family_store_T2_verified.json.gz")).expect("the store");
    // The producers' fields the real path binds for the order-1 store with a symbolic N_g (prime offset
    // 0), declared as a binary's main declares them
    feynkit_renorm::certificate::set_producer_fields(&feynkit_renorm::certificate::engine_and_fit_window(0).unwrap());
    let w = generations::write(&m, &store, &layout_options(&m, "multiplet").unwrap(), Some(0))
        .expect("the N_g model");
    val(&w.document)
}

/// The fixture store of `sm_ng`: `DeltaS1` = Tr(y_u y_u^dag) on B B + [y_d y_d^dag]_(0,0) on Qbar Q B + N_g x (a
/// flavour-blind element on Qbar Q B), read back through the store's JSON (the header format of `ng-fits`).
fn fixture(ng: &Model) -> OrderStore {
    let lead = canonical(ng, &class(&["B", "B"]));
    let q = canonical(ng, &class(&["Qbar", "Q", "B"]));
    let basis = all_order_basis_on(ng, 0, 1, Some(&[lead, q])).unwrap();
    let ctx = context(ng, 1);
    let pick = |w: &str| {
        let e = basis
            .elements
            .iter()
            .find(|e| e.flavour.as_ref().is_some_and(|s| s.to_string() == w))
            .unwrap_or_else(|| panic!("an element {w}"));
        scale(ng, &e.functional, &monomial(&ctx, &e.functional, 0))
    };
    let plain = basis
        .elements
        .iter()
        .find(|e| e.leg_class.len() == 3 && e.flavour.as_ref().is_some_and(|s| s.degree() == 0))
        .unwrap();
    let with_n_g = scale(ng, &plain.functional, &monomial(&ctx, &plain.functional, 1));
    let f = sum(&[&pick("Tr(y_u y_u^dag)"), &pick("[y_d y_d^dag]_(0,0)"), &with_n_g]);
    let mut store = OrderStore::for_model(ng, 2).unwrap();
    store
        .add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), f)], "a flavoured fixture entry").unwrap())
        .unwrap();
    let text = store.to_json().unwrap();
    let doc: Value = serde_json::from_str(&text).unwrap();
    assert_eq!(doc["header"]["model"], "sm_ng");
    assert_eq!(doc["header"]["generations"], "N_g");
    OrderStore::from_json(ng, &text).unwrap()
}

#[test]
fn the_loop_order_one_rules_of_a_fixture_store_are_written_with_flavour_rows() {
    let one = Model::builtin("sm_one_family").unwrap();
    let ng = sm_ng(1);
    let store = fixture(&ng);
    let options = layout_options(&one, "multiplet").unwrap();
    let w = write_loops_upto(&one, &ng, &store, &options, &base(), 1).unwrap_or_else(|e| panic!("{e}"));
    println!("factors {:?}", w.factors);
    println!("rules {:?}", w.rules);
    // the factors written are exactly the store's split
    let split = flavour_split(&ng, store.entry("DeltaS1").unwrap().coefficient((0, 0)).density()).unwrap();
    assert_eq!(w.factors, split.texts());
    // every written row walks back to a word of the split; the N_g power sits in the coupling
    let text = w.document.to_string();
    assert!(!text.contains("delta[gen.Q](sum("), "no closed generation delta");
    let m = NetModel::from_text(&text).unwrap();
    let words: BTreeSet<String> = split
        .pieces()
        .keys()
        .map(|f| {
            let mut g = f.clone();
            g.powers.clear();
            g.to_string()
        })
        .collect();
    let mut walked: BTreeSet<String> = BTreeSet::new();
    for name in &w.rules {
        let rule = w.document["vertex_rules"].as_array().unwrap().iter().find(|r| &r["name"] == name).unwrap();
        assert_eq!(rule["loop_order"], 1);
        assert_eq!(rule["operator"], "DeltaS1");
        let rows = rule["color_structures"].as_array().unwrap().len();
        if m.vm.rule_legs[name].iter().all(|p| m.particle_slots(p).is_none_or(Vec::is_empty))
            && w.document.pointer(&format!("/extensions/hepkit_renorm/index_model/rules/{name}")).is_none()
        {
            continue;
        }
        for r in 0..rows {
            for t in walk_row(&m, name, r).unwrap_or_else(|e| panic!("{name} row {r}: {e}")) {
                assert!(t.flavour.powers.is_empty(), "{name}: N_g in a row");
                walked.insert(t.flavour.to_string());
            }
        }
    }
    assert_eq!(walked, words, "the rows carry exactly the store's words");
    // the N_g term: some coupling carries N_g, and N_g is declared without value
    assert!(w.document["couplings"].as_array().unwrap().iter().any(|c| c["expression"].as_str().unwrap().contains("N_g")));
    let p = w.document["parameters"].as_array().unwrap().iter().find(|p| p["name"] == "N_g").expect("N_g declared");
    assert_eq!(p["nature"], "external");
    // no value set of the index model gives N_g a dimension
    let sets = w.document.pointer("/extensions/hepkit_renorm/index_model/values").and_then(Value::as_object);
    assert!(sets.into_iter().flatten().all(|(_, v)| v["dimensions"].get("N_g").is_none()));
}

#[test]
fn the_one_family_writer_is_never_handed_the_n_g_model() {
    let ng = sm_ng(1);
    let store = fixture(&ng);
    let one = Model::builtin("sm_one_family").unwrap();
    let options = layout_options(&one, "multiplet").unwrap();
    let e = write_loops_upto(&ng, &ng, &store, &options, &base(), 1).unwrap_err();
    assert_eq!(e.name, flavour_rows::COMPONENT_COUNT, "{e}");
}
