//! The antighost vertices of the stored `src_A~` coordinates (`feynkit_renorm::antighost`): the
//! insertion models written with the rule equal the oracle's (`with_antighost_images`, exported
//! from the oracle line with that commit; fixtures `tests/fixtures/antighost`, provenance in
//! `provenance.json`) in canonical form, the images record included, on the oracle's own toy (SU(2)
//! x U(1), `hatDelta1` on `src_X` classes), on chiral SU(2) at target 2 (`E1` on the `src_G` class:
//! the ghost two-point vertex `gh_G agh_G`) and on the one-family Standard Model at target 2
//! (slow). Controls: without the rule the writer refuses; with a rule that keeps the entry the file
//! is the oracle's file without the shift, and differs from the oracle's; a held antighost class
//! that is not the image is refused; an ordinary loop entry whose `src_A` class lacks its `agh`
//! image is refused.

mod store_support;

use std::sync::Arc;

use feynkit_renorm::{
    antighost::RemainderImages,
    functional::LocalFunctional,
    spec::Model,
    store::{Bookkeeping, OrderStore, Role, StoreEntry, json::Json},
    writer::{AntighostRule, WriterError, WriterOptions, insertion_model, write_model},
};
use serde_json::Value;
use store_support::{canonical_model, json, report, text};

fn to_value(doc: &Json) -> Value {
    serde_json::from_str(&doc.dumps(None, false)).expect("valid JSON")
}

fn model(name: &str) -> Model {
    Model::from_toml(&text(&format!("antighost/{name}.toml"))).expect("model")
}

fn store(m: &Model, name: &str) -> OrderStore {
    OrderStore::from_json(m, &text(&format!("antighost/{name}.json.gz"))).expect("store")
}

/// The coupling form with the oracle's text of the evanescent entries (its
/// tree stores hold `Delta1` as "full minus barred"; `hatted_form = false` is
/// the writer's comparison mode, value-neutral).
fn opts(m: &Model) -> WriterOptions {
    let mut o = WriterOptions::couplings(m);
    o.hatted_form = false;
    o
}

fn with_rule(m: &Model) -> WriterOptions {
    let mut o = opts(m);
    o.antighost = Some(Arc::new(RemainderImages::default()));
    o
}

/// The auxiliary (non-vertex) entries of the extension block by name and keys:
/// their coefficients are the stored canonical density texts, whose labels
/// are not ported (compared as values by the store's tests).
fn auxiliary_keys(doc: &mut Value) -> Vec<(String, Vec<String>)> {
    let ext = doc["extensions"]["hepkit_renorm"].as_object_mut().unwrap();
    let Some(aux) = ext.remove("auxiliary") else {
        return Vec::new();
    };
    aux.as_object()
        .unwrap()
        .iter()
        .map(|(name, e)| {
            let keys = e["laurent"].as_object().unwrap().keys().cloned().collect();
            (name.clone(), keys)
        })
        .collect()
}

/// Ours (without the port's header block) against the oracle's file, canonical.
fn differences(ours: &Value, theirs: &str) -> String {
    let mut a = canonical_model(ours);
    a["extensions"]["hepkit_renorm"]
        .as_object_mut()
        .unwrap()
        .remove("header");
    let mut b = canonical_model(&json(&format!("antighost/{theirs}.json.gz")));
    let (ka, kb) = (auxiliary_keys(&mut a), auxiliary_keys(&mut b));
    let mut out = report(&a, &b);
    if ka != kb {
        out.push_str(&format!("\nauxiliary entries: {ka:?} vs {kb:?}"));
    }
    out
}

fn images(doc: &Value) -> &Value {
    &doc["extensions"]["hepkit_renorm"]["insertion_model"]["antighost_images"]
}

fn rules_with(doc: &Value, entry: &str, particle: &str) -> usize {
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
                .any(|p| p.as_str().unwrap().contains(particle))
        })
        .count()
}

/// A rule that keeps every remainder (the oracle's writer with the shift off).
struct Keep;

impl AntighostRule for Keep {
    fn identity(&self) -> String {
        "Keep (test)".into()
    }

    fn images(
        &self,
        _m: &Model,
        entry: &StoreEntry,
    ) -> Result<(StoreEntry, Option<Json>), WriterError> {
        Ok((entry.clone(), None))
    }
}

#[test]
fn the_toy_remainder_on_source_classes_is_the_oracles_insertion_model() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = model("agh_toy");
    let st = store(&m, "agh_toy_store_kept");
    let ours = to_value(
        &insertion_model(&m, &st, &with_rule(&m))
            .expect("written")
            .document,
    );
    assert_eq!(differences(&ours, "agh_toy_insertion_kept"), "");
    // the record, exactly; the agh vertices: three colour components of each of two classes
    let theirs = json("antighost/agh_toy_insertion_kept.json.gz");
    assert_eq!(images(&ours), images(&theirs));
    assert!(images(&ours)["hatDelta1"]["0"].as_array().unwrap().len() == 2);
    assert_eq!(rules_with(&ours, "hatDelta1", "src_X"), 6);
    assert_eq!(
        rules_with(&ours, "hatDelta1", "~"),
        6,
        "the agh_X legs (written as gh_X~)"
    );
}

#[test]
fn an_entry_stored_with_its_images_is_not_shifted_twice() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = model("agh_toy");
    let kept = to_value(
        &insertion_model(&m, &store(&m, "agh_toy_store_kept"), &with_rule(&m))
            .unwrap()
            .document,
    );
    let full = to_value(
        &insertion_model(&m, &store(&m, "agh_toy_store_full"), &with_rule(&m))
            .unwrap()
            .document,
    );
    assert_eq!(differences(&full, "agh_toy_insertion_full"), "");
    assert_eq!(report(&canonical_model(&kept), &canonical_model(&full)), "");
}

#[test]
fn a_held_antighost_class_that_is_not_the_image_is_refused() {
    let m = model("agh_toy");
    let err = insertion_model(&m, &store(&m, "agh_toy_store_bad"), &with_rule(&m)).unwrap_err();
    let s = err.to_string();
    assert!(
        s.contains("hatDelta1") && s.contains("agh_X") && s.contains("not the src_A"),
        "{s}"
    );
}

#[test]
fn without_the_rule_the_writer_refuses_and_without_the_shift_the_file_differs() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = model("agh_toy");
    let st = store(&m, "agh_toy_store_kept");
    let err = insertion_model(&m, &st, &opts(&m)).unwrap_err();
    assert!(err.to_string().contains("src_X"), "{err}");
    let mut o = opts(&m);
    o.antighost = Some(Arc::new(Keep));
    let kept = to_value(&insertion_model(&m, &st, &o).unwrap().document);
    assert_eq!(rules_with(&kept, "hatDelta1", "~"), 0);
    assert_eq!(differences(&kept, "agh_toy_insertion_kept_noshift"), "");
    assert_ne!(differences(&kept, "agh_toy_insertion_kept"), "");
    // the physical model never asks for the rule
    write_model(&m, &st, &opts(&m)).expect("physical model");
}

/// `entry` of the store renamed `DeltaS1` as an ordinary restoring entry.
fn as_ordinary(st: &OrderStore, entry: &str) -> OrderStore {
    let mut out = OrderStore::new(st.model(), st.target()).unwrap();
    for e in st.entries() {
        let mut e = e.clone();
        if e.name == entry {
            e.name = "DeltaS1".into();
            e.role = Role::CtFinite;
            e.bookkeeping = Bookkeeping::Common;
        }
        out.add(e).unwrap();
    }
    out
}

#[test]
fn an_ordinary_entry_with_a_source_class_needs_its_images() {
    let m = model("agh_toy");
    let rule = RemainderImages::default();
    let full = as_ordinary(&store(&m, "agh_toy_store_full"), "hatDelta1");
    let kept = as_ordinary(&store(&m, "agh_toy_store_kept"), "hatDelta1");
    let entry = |s: &OrderStore| {
        s.entries()
            .iter()
            .find(|e| e.name == "DeltaS1")
            .unwrap()
            .clone()
    };
    rule.check_ordinary(&m, &entry(&full))
        .expect("stored with its images");
    let err = rule.check_ordinary(&m, &entry(&kept)).unwrap_err();
    assert!(
        err.to_string().contains("DeltaS1") && err.to_string().contains("agh"),
        "{err}"
    );
    // and through the writer: the insertion model with the rule refuses it
    let err = insertion_model(&m, &kept, &with_rule(&m)).unwrap_err();
    assert!(err.to_string().contains("DeltaS1"), "{err}");
    // a remainder entry is not an ordinary entry; a zero ordinary entry passes
    let mut zero = entry(&kept);
    for f in zero.laurent.values_mut() {
        *f = LocalFunctional::integrate(
            f.density()
                .scale(m.fields(), &symbolica::atom::Atom::num(0))
                .unwrap(),
        )
        .unwrap();
    }
    rule.check_ordinary(&m, &zero).expect("zero");
}

#[test]
fn chiral_su2_at_target_2_is_the_oracles_insertion_model() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    // the model and the store are the writer's SU(2) fixtures (one copy of each)
    let m = Model::from_toml(&text("written/su2/chiral_su2.toml")).expect("model");
    let st = OrderStore::from_json(&m, &text("written/su2/chiral_su2_target2_store.json.gz"))
        .expect("store");
    let ours = to_value(
        &insertion_model(&m, &st, &with_rule(&m))
            .expect("written")
            .document,
    );
    assert_eq!(differences(&ours, "su2_insertion"), "");
    let theirs = json("antighost/su2_insertion.json.gz");
    assert_eq!(images(&ours), images(&theirs));
    assert_eq!(
        rules_with(&ours, "E1", "~"),
        3,
        "the ghost two-point vertex of E1, three colours"
    );
    let err = insertion_model(&m, &st, &opts(&m)).unwrap_err();
    assert!(err.to_string().contains("src_G"), "{err}");
}

mod slow {
    use super::*;

    /// The one-family Standard Model at target 2 (the oracle's driver store,
    /// fitted in D = 6): every source coordinate of `hatDelta1` and `E1` is
    /// zero, so the rule changes nothing and writes no record; the file is the
    /// oracle's (written with the rule) and the same as with a rule that keeps.
    #[test]
    #[ignore = "over 60 s in the debug profile (137 s alone): the one-family store at target 2"]
    fn the_one_family_sm_at_target_2_is_the_oracles_insertion_model() {
        // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
        // binary's main declares them: the writer refuses an undeclared store.
        feynkit_renorm::certificate::set_producer_fields(
            &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
        );
        let m = store_support::model("sm_one_family");
        let st = store(&m, "sm_t2_store");
        let mut o = with_rule(&m);
        let ours = to_value(&insertion_model(&m, &st, &o).expect("written").document);
        assert_eq!(differences(&ours, "sm_t2_insertion"), "");
        assert!(images(&ours).is_null());
        o.antighost = Some(Arc::new(Keep));
        let kept = to_value(&insertion_model(&m, &st, &o).expect("written").document);
        assert_eq!(ours, kept);
    }
}

/// The zero tests of the images are the one zero decision (`decide_zero`), not the 6d (N4 for the
/// image check): the zero test takes the dimensions of rule 1 of the object, not only the rule's
/// `6, 8`: the planted `(ghat^a_a - 2)(ghat^b_b - 4) Ebar gammahat^mu E d_mu agh_B` (zero in `6,
/// 8`, non-zero in `10`) on an antighost class is decided non-zero by both decisions and refused as
/// a non-zero image difference, not as a disagreement.
#[test]
fn the_image_check_takes_the_dimensions_of_rule_1() {
    use feynkit_renorm::functional::LocalFunctional;
    let m = Model::builtin("sm_one_family").unwrap();
    let rule = RemainderImages::default();
    let f: LocalFunctional = store_support::planted_traces(&m, ("agh_B", true), &[2, 4]);
    let entry = StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), f)], "").unwrap();
    let err = rule
        .check_ordinary(&m, &entry)
        .expect_err("a planted term is found")
        .to_string();
    assert!(
        !err.contains("says zero") && !err.contains("disagree"),
        "{err}"
    );
}

/// fingerprint alone: an ordinary loop entry whose only class is an antighost class with the planted
/// term `(d - 6)(d - 8) Ebar gammahat^mu E d_mu agh_B` (no `src_B` class, so the image is zero and the
/// difference is the term itself) reads as zero in the rule's dimensions `6, 8`; the exact reduction
/// says non-zero, and the check refuses by name (the disagreement), never accepts it.
#[test]
fn an_image_is_decided_by_the_one_zero_decision() {
    use feynkit_renorm::{
        fields::Space,
        functional::{Density, Occurrence, fresh, heads},
    };
    use symbolica::atom::Atom;
    let m = Model::builtin("sm_one_family").unwrap();
    let rule = RemainderImages::default();
    assert_eq!(rule.dimensions, vec![6, 8]);
    let h = heads();
    let (s0, s1, mu) = (
        fresh(&Space::Spinor),
        fresh(&Space::Spinor),
        fresh(&Space::Lorentz),
    );
    let d = Atom::var(h.d);
    let c = (&d - Atom::num(6)) * (&d - Atom::num(8)) * h.gammahat.call((&mu, &s0, &s1));
    let f = LocalFunctional::integrate(
        Density::monomial(
            m.fields(),
            c,
            vec![
                Occurrence::new("Ebar", vec![s0]),
                Occurrence::new("E", vec![s1]),
                Occurrence::new("agh_B", vec![]).with_derivatives(vec![mu]),
            ],
        )
        .unwrap(),
    )
    .unwrap();
    let entry = StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), f)], "").unwrap();
    assert!(entry.vertex && entry.bookkeeping != Bookkeeping::B);
    let err = rule
        .check_ordinary(&m, &entry)
        .expect_err("a planted hatted term the dimensions 6, 8 call zero is refused")
        .to_string();
    // 6d: rule 1 counts its two d-factors and adds D = 10: both decisions say non-zero, and the
    // entry is refused as not the image (with the fixed 6, 8 alone: a disagreement)
    assert!(
        err.contains("are not the src_A -> src_A + d agh image") && !err.contains("says zero"),
        "{err}"
    );
}
