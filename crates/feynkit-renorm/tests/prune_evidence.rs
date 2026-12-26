//! The evidence of a certified prune and its binding. The honest `Delta1` prune (`Brst::breaking_certified`, an input
//! of exact algebra, no producer field) is bound `exact_from_model` with the source `brst_breaking`, and a bd prune
//! (`Brst::bd_image_certified`, the producers' fields of the process) is bound `fields`; both pass `check_binding`.
//! Every planted binding is refused by its exact name: the shape `ReceiptRefused`, a relabelled input
//! `ExactInputMismatch` (the binding is CHECKED by recomputing the input from the model, never declared).

use feynkit_renorm::action::gauge_kinetic;
use feynkit_renorm::brst::{self, Brst, CertifiedPrune};
use feynkit_renorm::certificate::{
    self, BoundPrune, EXACT_SOURCES, Invocation, PruneBinding, PruneEvidence,
};
use feynkit_renorm::spec::Model;
use serde_json::json;

fn window() -> Vec<u64> {
    certificate::engine_and_fit_window(0).unwrap()
}

fn text() -> &'static str {
    Model::builtin_text("toy_flavour").unwrap()
}

fn model() -> Model {
    Model::from_toml(text()).unwrap()
}

/// The `Delta1` prune: the certified prune of the breaking (exact algebra, `producer_fields == []`).
fn delta1(m: &Model) -> CertifiedPrune {
    Brst::new(m).breaking_certified().unwrap().clone()
}

/// A bd prune: `b_d` of the gauge kinetic terms, its producers' fields those the process declares.
fn bd(m: &Model) -> CertifiedPrune {
    certificate::set_producer_fields(&window());
    let (p, carried) = certificate::collect_bd_prunes(|| {
        Brst::new(m).bd_image_certified(&gauge_kinetic(m).unwrap())
    })
    .unwrap();
    assert_eq!(carried.len(), 1, "the collector carries the one bd prune");
    assert_eq!(carried[0].prune().invocation, p.invocation);
    p
}

fn starts(r: Result<(), String>, name: &str, what: &str, fails: &mut Vec<String>) {
    let ok =
        matches!(&r, Err(e) if e.starts_with(&format!("{name}: ")) && e.ends_with(" (refused)"));
    println!(
        "PLANT\t{what}\t{}",
        r.as_ref()
            .err()
            .map_or("passed", |e| e.split(':').next().unwrap_or(""))
    );
    if !ok {
        fails.push(format!("{what}: {r:?}"));
    }
}

/// The honest entries pass, and the JSON form round-trips (one entry and the list, in order).
#[test]
fn c11e_the_honest_delta1_and_bd_entries_pass_check_binding() {
    let m = model();
    let d = BoundPrune::exact(delta1(&m), "brst_breaking").unwrap();
    assert_eq!(
        *d.binding(),
        PruneBinding::ExactFromModel {
            source: "brst_breaking"
        }
    );
    let de = d.evidence();
    assert!(de.invocation.producer_fields.is_empty());
    de.check_binding(&m).unwrap();
    let b = BoundPrune::fields(bd(&m)).unwrap();
    assert_eq!(*b.binding(), PruneBinding::Fields);
    let be = b.evidence();
    assert!(!be.invocation.producer_fields.is_empty());
    be.check_binding(&m).unwrap();
    for e in [&de, &be] {
        assert_eq!(&PruneEvidence::from_json(&e.to_json()).unwrap(), e);
    }
    assert_eq!(de.to_json()["producer_binding"], json!("exact_from_model"));
    assert_eq!(de.to_json()["exact_source"], json!("brst_breaking"));
    assert_eq!(be.to_json()["producer_binding"], json!("fields"));
    assert!(be.to_json().get("exact_source").is_none());
    let list = vec![de.clone(), be.clone()];
    let text = PruneEvidence::list_text(&list);
    assert_eq!(
        PruneEvidence::list_from_bytes(text.as_bytes()).unwrap(),
        list
    );
    assert_eq!(b.clone().into_prune().invocation, b.prune().invocation);
    // the invocation's reader reads what its writer writes
    assert_eq!(
        Invocation::from_json(&be.invocation.to_json()).unwrap(),
        be.invocation
    );
}

/// C11 plants (exact names) and its model plant with its control.
#[test]
fn c11e_plants_the_binding_is_checked_not_declared() {
    let m = model();
    let de = BoundPrune::exact(delta1(&m), "brst_breaking")
        .unwrap()
        .evidence();
    let be = BoundPrune::fields(bd(&m)).unwrap().evidence();
    let mut fails = Vec::new();
    let reads = |v: serde_json::Value| PruneEvidence::from_json(&v).map(|_| ());
    // producer_fields absent; producer_binding absent; an exact_source off the list (the untyped part: from_json)
    let mut v = be.to_json();
    v["invocation"]
        .as_object_mut()
        .unwrap()
        .remove("producer_fields");
    starts(
        reads(v),
        "ReceiptRefused",
        "producer_fields absent",
        &mut fails,
    );
    let mut v = be.to_json();
    v.as_object_mut().unwrap().remove("producer_binding");
    starts(
        reads(v),
        "ReceiptRefused",
        "producer_binding absent",
        &mut fails,
    );
    let mut v = de.to_json();
    v["exact_source"] = json!("brst_breaking_2");
    starts(
        reads(v),
        "ReceiptRefused",
        "exact_source off the list",
        &mut fails,
    );
    let mut v = be.to_json();
    v["producer_binding"] = json!("declared");
    starts(
        reads(v),
        "ReceiptRefused",
        "a binding off the list",
        &mut fails,
    );
    // "fields" with []: the Delta1 entry relabelled
    let relabel = PruneEvidence {
        binding: PruneBinding::Fields,
        ..de.clone()
    };
    starts(
        relabel.check_binding(&m),
        "ReceiptRefused",
        "fields with []",
        &mut fails,
    );
    // "exact_from_model" with a non-empty list: the bd entry relabelled, its producers kept
    let relabel = PruneEvidence {
        binding: de.binding,
        ..be.clone()
    };
    starts(
        relabel.check_binding(&m),
        "ReceiptRefused",
        "exact with producers",
        &mut fails,
    );
    // the honest bd entry with its producers ERASED and relabelled exact_from_model: its input is not the breaking's
    let mut erased = be.clone();
    erased.invocation.producer_fields.clear();
    erased.binding = de.binding;
    erased.check_shape().unwrap();
    starts(
        erased.check_binding(&m),
        "ExactInputMismatch",
        "bd erased and relabelled",
        &mut fails,
    );
    // The Delta1 entry against the model with ONE BYTE changed that changes the breaking (the gauge coupling's
    // name): ExactInputMismatch
    let changed = text().replacen("coupling = \"e\"", "coupling = \"h\"", 1);
    assert_eq!(changed.len(), text().len());
    let m2 = Model::from_toml(&changed).unwrap();
    starts(
        de.check_binding(&m2),
        "ExactInputMismatch",
        "one byte of the model",
        &mut fails,
    );
    // C11 CONTROL: one byte changed outside the breaking (the comment): the recomputation is equal, the honest
    // entry passes although the model's digest moved
    let comment = text().replacen("# A small", "# a small", 1);
    assert_ne!(comment, text());
    de.check_binding(&Model::from_toml(&comment).unwrap())
        .unwrap();
    assert!(fails.is_empty(), "{fails:#?}");
}

/// The C11 plants: the constructors run `check_shape` only; a prune of honest shape relabelled exact
/// passes construction and is refused by `check_binding`.
#[test]
fn c11h_plants_the_constructors_run_check_shape_only() {
    let m = model();
    let mut fails = Vec::new();
    starts(
        BoundPrune::exact(bd(&m), "brst_breaking").map(|_| ()),
        "ReceiptRefused",
        "exact on a bd prune",
        &mut fails,
    );
    starts(
        BoundPrune::exact(delta1(&m), "breaking").map(|_| ()),
        "ReceiptRefused",
        "exact with a source off the list",
        &mut fails,
    );
    starts(
        BoundPrune::fields(delta1(&m)).map(|_| ()),
        "ReceiptRefused",
        "fields on the Delta1 prune",
        &mut fails,
    );
    // a prune of another exact input (the raw breaking, no producer field): honest shape, wrong input
    let raw = Brst::new(&m).breaking_raw().unwrap().clone();
    let other = brst::prune_certified(&m, &raw, &[]).unwrap();
    assert!(other.invocation.producer_fields.is_empty());
    let relabelled = BoundPrune::exact(other, "brst_breaking").expect("passes construction");
    starts(
        relabelled.evidence().check_binding(&m),
        "ExactInputMismatch",
        "honest shape relabelled exact",
        &mut fails,
    );
    assert!(fails.is_empty(), "{fails:#?}");
}

/// `brst::exact_source_scope` recomputes every entry of `EXACT_SOURCES` (the Delta1 prune's input scope for
/// `brst_breaking`) and refuses a source off the list.
#[test]
fn c11f_exact_source_scope_recomputes_every_listed_source_and_refuses_another() {
    let m = model();
    assert_eq!(EXACT_SOURCES, ["brst_breaking"]);
    for s in EXACT_SOURCES {
        brst::exact_source_scope(&m, s).unwrap();
    }
    assert_eq!(
        brst::exact_source_scope(&m, "brst_breaking").unwrap(),
        delta1(&m).invocation.input_sha256
    );
    assert!(brst::exact_source_scope(&m, "brst_breaking_raw").is_err());
}
