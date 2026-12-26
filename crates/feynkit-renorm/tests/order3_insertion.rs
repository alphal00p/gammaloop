//! The insertion model of order 3: what the writer emits for the graphs of
//! order 3 from a target-3 store with the entries of orders 1 and 2 (the
//! remainders of order 1 at depth `T - 1 = 2`, of order 2 at depth 1, their
//! auxiliary entries in their windows, `DeltaS2` with a `src_A~` coordinate),
//! against the oracle's file of the same store (fixtures `tests/fixtures/antighost`,
//! exported from the oracle line with `with_antighost_images`): the agh vertices
//! of the remainders of BOTH orders, the restoring entry with its own agh image,
//! the header windows, and the physical model (no remainder; `DeltaS2` with its
//! agh vertices). Controls: `DeltaS2` stored without its image is refused; a
//! remainder of order 2 with a source class is refused without the rule.

mod store_support;

use std::sync::Arc;

use feynkit_renorm::{
    antighost::RemainderImages,
    functional::LocalFunctional,
    spec::Model,
    store::{OrderStore, json::Json},
    writer::{WriterOptions, insertion_model, write_model},
};
use serde_json::Value;
use store_support::{canonical_model, json, report, text};

fn to_value(doc: &Json) -> Value {
    serde_json::from_str(&doc.dumps(None, false)).expect("valid JSON")
}

fn toy() -> Model {
    Model::from_toml(&text("antighost/agh_toy.toml")).expect("model")
}

fn store(m: &Model) -> OrderStore {
    OrderStore::from_json(m, &text("antighost/order3_toy_store.json.gz")).expect("store")
}

fn opts(m: &Model, rule: bool) -> WriterOptions {
    let mut o = WriterOptions::couplings(m);
    o.hatted_form = false;
    if rule {
        o.antighost = Some(Arc::new(RemainderImages::default()));
    }
    o
}

fn strip(doc: &Value) -> Value {
    let mut a = canonical_model(doc);
    let ext = a["extensions"]["hepkit_renorm"].as_object_mut().unwrap();
    ext.remove("header");
    // auxiliary (non-vertex) entries: canonical density texts, labels not ported; names and keys compared below
    ext.remove("auxiliary");
    a
}

fn auxiliary(doc: &Value) -> Vec<(String, Vec<String>)> {
    doc["extensions"]["hepkit_renorm"]["auxiliary"]
        .as_object()
        .map(|o| {
            o.iter()
                .map(|(n, e)| {
                    (
                        n.clone(),
                        e["laurent"].as_object().unwrap().keys().cloned().collect(),
                    )
                })
                .collect()
        })
        .unwrap_or_default()
}

fn agh_rules(doc: &Value, entry: &str) -> usize {
    doc["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|r| {
            r["name"]
                .as_str()
                .unwrap()
                .starts_with(&format!("{entry}_"))
        })
        .filter(|r| {
            r["particles"]
                .as_array()
                .unwrap()
                .iter()
                .any(|p| p.as_str().unwrap().ends_with('~'))
        })
        .count()
}

#[test]
fn the_order_three_insertion_model_is_the_oracles() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = toy();
    let st = store(&m);
    let ours = to_value(
        &insertion_model(&m, &st, &opts(&m, true))
            .expect("written")
            .document,
    );
    let theirs = json("antighost/order3_toy_insertion.json.gz");
    assert_eq!(report(&strip(&ours), &strip(&theirs)), "");
    assert_eq!(auxiliary(&ours), auxiliary(&theirs));
    // the agh vertices of the remainders of both orders and of the restoring entry
    for entry in ["hatDelta1", "hatDelta2", "DeltaS2"] {
        assert!(agh_rules(&ours, entry) > 0, "{entry}");
        assert_eq!(
            agh_rules(&ours, entry),
            agh_rules(&theirs, entry),
            "{entry}"
        );
    }
    let rec = &ours["extensions"]["hepkit_renorm"]["insertion_model"]["antighost_images"];
    assert_eq!(
        rec,
        &theirs["extensions"]["hepkit_renorm"]["insertion_model"]["antighost_images"]
    );
    assert!(rec["hatDelta2"]["1,0"].is_array(), "{rec}");
    // the header: target 3, the windows of both orders (depth T - L)
    let h = &ours["extensions"]["hepkit_renorm"]["header"];
    assert_eq!(h["target"], 3, "{h}");
    assert_eq!(h["windows"]["hatDelta1"]["depth"], 2, "{h}");
    assert_eq!(h["windows"]["hatDelta2"]["depth"], 1, "{h}");
}

#[test]
fn the_order_three_physical_model_is_the_oracles() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = toy();
    let st = store(&m);
    let ours = to_value(
        &write_model(&m, &st, &opts(&m, true))
            .expect("written")
            .document,
    );
    let theirs = json("antighost/order3_toy_physical.json.gz");
    assert_eq!(report(&strip(&ours), &strip(&theirs)), "");
    assert!(agh_rules(&ours, "DeltaS2") > 0);
    assert_eq!(
        agh_rules(&ours, "hatDelta2"),
        0,
        "no remainder in the physical model"
    );
}

#[test]
fn a_restoring_entry_without_its_antighost_image_is_refused() {
    let m = toy();
    let st = store(&m);
    let mut out = OrderStore::new(st.model(), st.target()).unwrap();
    for e in st.entries() {
        let mut e = e.clone();
        if e.name == "DeltaS2" {
            for f in e.laurent.values_mut() {
                // drop the antighost classes: a src_A~ coordinate written without its agh vertices
                let monos = f
                    .density()
                    .monomials()
                    .unwrap()
                    .into_iter()
                    .filter(|x| !x.fields().iter().any(|n| n.starts_with("agh_")));
                *f = LocalFunctional::integrate(
                    feynkit_renorm::functional::Density::from_monomials(m.fields(), monos).unwrap(),
                )
                .unwrap();
            }
        }
        out.add(e).unwrap();
    }
    let err = insertion_model(&m, &out, &opts(&m, true)).unwrap_err();
    assert!(err.to_string().contains("DeltaS2"), "{err}");
    let err = write_model(&m, &out, &opts(&m, true)).unwrap_err();
    assert!(err.to_string().contains("DeltaS2"), "{err}");
    // without the rule the remainders of order 2 (source classes) are refused by name
    let err = insertion_model(&m, &st, &opts(&m, false)).unwrap_err();
    assert!(err.to_string().contains("src_X"), "{err}");
}
