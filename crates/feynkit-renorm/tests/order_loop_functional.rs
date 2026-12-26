//! The order loop on the functional layer (fits of forest numbers): the
//! admission of the store of the lower orders (a missing lower-order record, a
//! store of the wrong target, a store of the wrong order, a window too shallow,
//! each refused by name), the counterterm entries, a remainder with a changed
//! coefficient caught by C6, the insertion requirement of the next order and
//! its check against a model file. The values are small functionals of the
//! one-family model (no fit): the formation is the one of `tests/tree_side.rs`.

mod action_support;

use std::collections::{BTreeMap, BTreeSet};

use action_support::{monomial, scaled};
use feynkit_renorm::{
    brst::Brst,
    fields::Space,
    functional::{LocalFunctional, Occurrence, fresh, heads},
    order_loop::{
        admit_lower_store, check_insertion_model, check_lower_insertable, counterterm_entries,
        enumerated_vertex_classes, insertion_requirement, insertion_store, lower_entries,
        order_keys, records_of_own_model, without_antighost_classes, write_order_model,
    },
    remainders::{BstarError, ClassKey},
    spec::Model,
    store::{ClassRecord, ClassStatus, Normalisation, OrderStore},
    tree_side::{
        FunctionalChannels, check_stored_identities, ghost0_entries, ghost1_entries, tree_series,
    },
    writer::{WriterOptions, insertion_model},
};
use symbolica::{atom::Atom, domains::rational::Rational};

fn q(n: i64, d: i64) -> Atom {
    Atom::num(Rational::new(n, d))
}

/// `Qbar c gamma^mu d_mu Q` with the Lorentz head `head`.
fn kinetic(m: &Model, head: symbolica::atom::Symbol, c: Atom) -> LocalFunctional {
    let lq: Vec<Atom> = m
        .fields()
        .field("Q")
        .unwrap()
        .slots
        .iter()
        .map(|s| fresh(&s.space))
        .collect();
    let (sb, u) = (fresh(&Space::Spinor), fresh(&Space::Spinor));
    let mu = fresh(&Space::Lorentz);
    let mut qbar = vec![sb.clone()];
    qbar.extend(lq[1..].iter().cloned());
    let mut qq = vec![u.clone()];
    qq.extend(lq[1..].iter().cloned());
    monomial(
        m,
        c * Atom::i() * head.call((&mu, &sb, &u)),
        vec![
            Occurrence::new("Qbar", qbar),
            Occurrence::new("Q", qq).with_derivatives(vec![mu]),
        ],
    )
}

fn rational(keys: impl IntoIterator<Item = (ClassKey, LocalFunctional)>) -> FunctionalChannels {
    BTreeMap::from([("1".to_owned(), keys.into_iter().collect())])
}

/// The store of order 1 at target `target`, formed as the loop forms it:
/// `deltaS1`, `DeltaS1`, `E1`, `deltaS1_eta`, `hatDelta1`, `Lambda1`, with
/// the classes of `hatDelta1` recorded.
fn order1_store(m: &Model, target: u32) -> OrderStore {
    feynkit_renorm::certificate::bd_prunes_not_carried(
        "tests/order_loop_functional.rs:order1_store",
        || Ok::<_, std::convert::Infallible>(order1_store_body(m, target)),
    )
    .unwrap()
}

/// The body of `order1_store`, inside its not-carried scope (a non-closing entry).
fn order1_store_body(m: &Model, target: u32) -> OrderStore {
    let brst = Brst::new(m);
    let khat = kinetic(m, heads().gammahat, Atom::num(1));
    let img = brst.bd_image(&khat).unwrap();
    let y = kinetic(m, heads().gammabar, Atom::num(1));
    let empty = OrderStore::new("sm_one_family", target).unwrap();
    let singular = BTreeMap::from([(1u32, khat.clone())]);
    let tree = tree_series(
        m,
        &brst,
        1,
        &empty,
        Some(&singular),
        None,
        (target - 1) as i32,
    )
    .unwrap();
    let pole = tree.terms[&-1].clone();
    let keys1 = rational([
        ((0, 1), scaled(m, &pole, &Atom::num(-1))),
        ((1, 1), scaled(m, &img, &Atom::num(3))),
        ((2, 1), scaled(m, &img, &q(1, 7))),
    ]);
    let keys0 = rational([
        ((0, 1), scaled(m, &khat, &Atom::num(-1))),
        ((1, 1), kinetic(m, heads().gammahat, q(2, 3))),
        ((2, 1), kinetic(m, heads().gammabar, q(-5, 11))),
    ]);
    let mut s = OrderStore::new("sm_one_family", target).unwrap();
    for e in counterterm_entries(m, 1, &singular, &y).unwrap() {
        s.add(e).unwrap();
    }
    for e in ghost0_entries(m, &keys0, 1, target).unwrap() {
        s.add(e).unwrap();
    }
    for e in ghost1_entries(m, &keys1, &tree, 1, target).unwrap() {
        s.add(e).unwrap();
    }
    s.record_classes(
        "hatDelta1",
        &img.leg_classes(m.fields()).unwrap(),
        m.fields(),
    )
    .unwrap();
    s
}

/// A verified fit record of two fit dimensions and a verification dimension outside them, with its
/// rule-1 record.
fn verified_record() -> ClassRecord {
    ClassRecord {
        fit_dimensions: vec![6, 8],
        verification_dimension: Some(10),
        status: ClassStatus::Verified,
        rule1: Some(serde_json::json!({"decided": true, "status": "verified",
            "fit": [6, 8], "verification": [6, 8, 10]})),
    }
}

/// `s` made insertable as the loop makes its store: the class lists of `E1`
/// and `hatDelta1` are the model's enumeration of vertex classes (computed
/// zeros included), every class with its fit record, `DeltaS1` with its
/// strict normalisation.
fn insertable(m: &Model, mut s: OrderStore) -> OrderStore {
    for (name, g) in [("E1", 0), ("hatDelta1", 1)] {
        let cs: Vec<Vec<String>> = enumerated_vertex_classes(m, g)
            .unwrap()
            .into_iter()
            .collect();
        s.record_classes(name, &cs, m.fields()).unwrap();
        // the records are kept under the store's canonical form of the class
        for c in s.remainder_classes()[name].clone() {
            s.set_class_record(name, &c, &verified_record()).unwrap();
        }
    }
    s.set_restoring_normalisation("DeltaS1", Normalisation::Strict)
        .unwrap();
    s
}

/// `out` with the class lists, fit records and normalisations of `s` whose
/// entry `out` holds.
fn copy_records(m: &Model, s: &OrderStore, mut out: OrderStore) -> OrderStore {
    for (name, cs) in s.remainder_classes() {
        if out.entry(name).is_some() {
            out.record_classes(name, cs, m.fields()).unwrap();
            for c in cs {
                if let Some(r) = s.class_record(name, c).unwrap() {
                    out.set_class_record(name, c, &r).unwrap();
                }
            }
        }
    }
    if out.entry("DeltaS1").is_some()
        && let Some(n) = s.restoring_normalisation("DeltaS1")
    {
        out.set_restoring_normalisation("DeltaS1", n.clone())
            .unwrap();
    }
    out
}

fn rebuilt(s: &OrderStore, target: u32, keep: impl Fn(&str) -> bool) -> OrderStore {
    let mut out = OrderStore::new("sm_one_family", target).unwrap();
    for e in s.entries().iter().filter(|e| keep(&e.name)) {
        out.add(e.clone()).unwrap();
    }
    out
}

#[test]
fn the_lower_store_is_admitted_or_refused_by_name() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = Model::builtin("sm_one_family").unwrap();
    let s = insertable(&m, order1_store(&m, 3));
    assert_eq!(
        lower_entries(2),
        [
            "deltaS1",
            "DeltaS1",
            "E1",
            "deltaS1_eta",
            "hatDelta1",
            "Lambda1"
        ]
    );
    admit_lower_store(&m, &s, 2, 3).unwrap();
    check_stored_identities(&m, &s).unwrap();
    // the empty store is the store below order 1
    admit_lower_store(&m, &OrderStore::new("sm_one_family", 3).unwrap(), 1, 3).unwrap();
    // a missing lower-order record (deltaS1 would be read as zero by the tree side)
    let err = admit_lower_store(&m, &rebuilt(&s, 3, |n| n != "deltaS1"), 2, 3)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("missing lower-order record") && err.contains("deltaS1"),
        "{err}"
    );
    let err = admit_lower_store(&m, &rebuilt(&s, 3, |n| n != "Lambda1"), 2, 3)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("missing lower-order record") && err.contains("Lambda1"),
        "{err}"
    );
    // a store of the wrong target
    let s2 = order1_store(&m, 2);
    let err = admit_lower_store(&m, &s2, 2, 3).unwrap_err().to_string();
    assert!(err.contains("wrong target"), "{err}");
    // a store of the wrong order: it already holds an entry of order 2
    let mut s_over = s.clone();
    let one = BTreeMap::from([(1u32, kinetic(&m, heads().gammabar, q(1, 2)))]);
    for e in counterterm_entries(&m, 2, &one, &kinetic(&m, heads().gammabar, q(1, 3))).unwrap() {
        s_over.add(e).unwrap();
    }
    let err = admit_lower_store(&m, &s_over, 2, 3)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("wrong order") && err.contains("deltaS2"),
        "{err}"
    );
    // a window too shallow: hatDelta1 without its deepest key (2, 0); deltaS1_eta without (3, -1)
    for (name, key) in [("hatDelta1", (2u32, 0i32)), ("deltaS1_eta", (3, -1))] {
        let mut shallow = OrderStore::new("sm_one_family", 3).unwrap();
        for mut e in s.entries().iter().cloned() {
            if e.name == name {
                assert!(e.laurent.remove(&key).is_some(), "{name} {key:?}");
            }
            shallow.add(e).unwrap();
        }
        let err = admit_lower_store(&m, &shallow, 2, 3)
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("window too shallow") && err.contains(name),
            "{err}"
        );
    }
    // a remainder with a changed coefficient: E1[(1, 0)] shifted -> C6
    let mut bad = OrderStore::new("sm_one_family", 3).unwrap();
    for mut e in s.entries().iter().cloned() {
        if e.name == "E1" {
            let v = e.coefficient((1, 0));
            let w = kinetic(&m, heads().gammabar, q(1, 9));
            let w = feynkit_renorm::tree_side::with_loop_factor(&m, &w, 1).unwrap();
            e.laurent.insert(
                (1, 0),
                LocalFunctional::integrate(v.density() + w.density()).unwrap(),
            );
        }
        bad.add(e).unwrap();
    }
    let bad = copy_records(&m, &s, bad);
    admit_lower_store(&m, &bad, 2, 3).unwrap();
    let err = check_stored_identities(&m, &bad).unwrap_err();
    assert!(
        matches!(&err, BstarError::Insertability(e) if e.contains("'E1', key (1, 0)") && e.contains("C6")),
        "{err}"
    );
    // the order outside 1..=T
    assert!(admit_lower_store(&m, &s, 4, 3).is_err());
    assert!(admit_lower_store(&m, &s, 0, 3).is_err());
    // the keys read per order
    assert_eq!(order_keys(1, 1).unwrap(), vec![(0, 1)]);
    assert_eq!(order_keys(2, 2).unwrap(), vec![(0, 1), (0, 2), (1, 2)]);
    assert_eq!(order_keys(1, 2).unwrap(), vec![(0, 1), (1, 1), (2, 1)]);
    assert!(order_keys(3, 2).is_err());
}

#[test]
fn the_insertion_requirement_of_the_next_order_and_the_model_file() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = Model::builtin("sm_one_family").unwrap();
    let s = order1_store(&m, 3);
    let req = insertion_requirement(&m, &s, 2).unwrap();
    let names: Vec<&str> = req.keys().map(String::as_str).collect();
    assert_eq!(names, ["DeltaS1", "E1", "hatDelta1"]);
    assert!(!req["hatDelta1"].is_empty(), "{req:?}");
    assert!(!req["DeltaS1"].is_empty(), "{req:?}");
    let err = insertion_requirement(&m, &rebuilt(&s, 3, |n| n != "hatDelta1"), 2)
        .unwrap_err()
        .to_string();
    assert!(err.contains("missing lower-order record"), "{err}");
    // a model file: the reverse map, one DeltaS1 vertex per required class, no hatDelta1, one bd_ vertex
    let names_of =
        |c: &Vec<String>| -> Vec<String> { c.iter().map(|f| format!("{f}_p")).collect() };
    let mut parts = serde_json::Map::new();
    let mut rules = Vec::new();
    for c in &req["DeltaS1"] {
        for f in c {
            parts.insert(
                format!("{f}_p"),
                serde_json::json!({"field": f, "components": []}),
            );
        }
        rules.push(
            serde_json::json!({"name": "x", "operator": "DeltaS1", "particles": names_of(c)}),
        );
    }
    for c in &req["E1"] {
        for f in c {
            parts.insert(
                format!("{f}_p"),
                serde_json::json!({"field": f, "components": []}),
            );
        }
        rules.push(serde_json::json!({"name": "x", "operator": "E1", "particles": names_of(c)}));
    }
    let first = req["DeltaS1"].iter().next().unwrap();
    rules.push(
        serde_json::json!({"name": "y", "operator": "bd_DeltaS1", "particles": names_of(first)}),
    );
    let doc = serde_json::json!({
        "vertex_rules": rules,
        "extensions": {"hepkit_renorm": {"reverse_map": {"particles": parts}}}
    });
    let problems = check_insertion_model(&req, &doc.to_string(), None).unwrap();
    assert!(
        problems
            .iter()
            .any(|p| p.contains("hatDelta1") && p.contains("has none")),
        "{problems:?}"
    );
    assert!(
        problems
            .iter()
            .any(|p| p.contains("O4 (i)") && p.contains("bd_DeltaS1")),
        "{problems:?}"
    );
    assert!(
        !problems.iter().any(|p| p.contains("vertex of DeltaS1")),
        "{problems:?}"
    );
    // restricted to classes the model carries: only the forbidden operator is left
    let only: BTreeSet<Vec<String>> = req["DeltaS1"].iter().cloned().collect();
    let problems = check_insertion_model(&req, &doc.to_string(), Some(&only)).unwrap();
    let missing_hat = req["hatDelta1"].iter().any(|c| only.contains(c));
    assert_eq!(
        problems.iter().any(|p| p.contains("hatDelta1")),
        missing_hat,
        "{problems:?}"
    );
    // a vertex of the operator on another class does not stand for the required class
    let mut parts2 = parts.clone();
    let mut rules2 = Vec::new();
    for (k, c) in req["DeltaS1"].iter().enumerate() {
        for f in c {
            parts2.insert(
                format!("{f}_p"),
                serde_json::json!({"field": f, "components": []}),
            );
        }
        if k > 0 {
            rules2.push(
                serde_json::json!({"name": "x", "operator": "DeltaS1", "particles": names_of(c)}),
            );
        }
    }
    let other = vec!["B".to_owned(), "B".to_owned()];
    assert!(!req["DeltaS1"].contains(&other));
    parts2.insert(
        "B_p".into(),
        serde_json::json!({"field": "B", "components": []}),
    );
    rules2
        .push(serde_json::json!({"name": "x", "operator": "DeltaS1", "particles": ["B_p", "B_p"]}));
    let doc2 = serde_json::json!({
        "vertex_rules": rules2,
        "extensions": {"hepkit_renorm": {"reverse_map": {"particles": parts2}}}
    });
    let problems = check_insertion_model(&req, &doc2.to_string(), None).unwrap();
    let first = req["DeltaS1"].iter().next().unwrap();
    assert!(
        problems
            .iter()
            .any(|p| p.contains("vertex of DeltaS1") && p.contains(&format!("{first:?}"))),
        "{problems:?}"
    );
    // an unknown particle is refused
    let bad = serde_json::json!({
        "vertex_rules": [{"name": "z", "operator": "S0", "particles": ["nope"]}],
        "extensions": {"hepkit_renorm": {"reverse_map": {"particles": {}}}}
    });
    assert!(check_insertion_model(&req, &bad.to_string(), None).is_err());
}

/// The insertion model of order 2 written from the loop's own list
/// ([`insertion_store`], [`write_order_model`]): the port's writer on exactly
/// the entries the list names; the file at `models/order2.json` with the
/// writer's sha256 equal to that of the bytes on disk; vertices of every
/// listed operator, none that O4 (i) forbids; the loop's model check passes.
/// Controls: the whole store written as an insertion model carries
/// `deltaS1` vertices and fails the check; a store without `hatDelta1` is
/// refused by name.
#[test]
fn the_insertion_model_of_the_next_order_from_the_loops_list() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    use sha2::{Digest, Sha256};
    let m = Model::builtin("sm_one_family").unwrap();
    let s = insertable(&m, order1_store(&m, 3));
    let opts = WriterOptions::couplings(&m);
    let (sub, req) = insertion_store(&m, &s, 2).unwrap();
    let names: Vec<&str> = sub.entries().iter().map(|e| e.name.as_str()).collect();
    assert_eq!(names, ["S0", "Delta1", "DeltaS1", "E1", "hatDelta1"]);
    assert_eq!(
        sub.remainder_classes().get("hatDelta1"),
        s.remainder_classes().get("hatDelta1")
    );
    let dir = std::env::temp_dir().join(format!("order-loop-model-{}", std::process::id()));
    let om = write_order_model(&m, &s, 2, &opts, &dir).unwrap();
    assert!(om.path.ends_with("models/order2.json"), "{:?}", om.path);
    let bytes = std::fs::read(&om.path).unwrap();
    let hex: String = Sha256::digest(&bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    assert_eq!(hex, om.sha256);
    assert_eq!(om.required, req);
    for op in ["DeltaS1", "hatDelta1"] {
        assert!(
            om.rules.get(op).is_some_and(|n| *n > 0),
            "{op}: {:?}",
            om.rules
        );
    }
    let forbidden: Vec<&String> = om
        .rules
        .keys()
        .filter(|k| {
            k.as_str() == "deltaS1"
                || k.starts_with("Lambda")
                || k.starts_with("bd_")
                || k.starts_with("Sq")
                || k.ends_with("_eta")
        })
        .collect();
    assert!(forbidden.is_empty(), "{forbidden:?}");
    let text = String::from_utf8(bytes).unwrap();
    assert!(check_insertion_model(&req, &text, None).unwrap().is_empty());
    // record sets are read only with this model. The writer tags this toy's evanescent bookkeeping couplings with `eta`
    // (`writer.rs`, a key `(r, e)` with `r > 0` times `eta^r`), a name the closed list does not admit: BOTH readers
    // refuse the model by name (`NotInClosedList`, naming `eta`), the same text and a model with every hatDelta1 vertex
    // rule deleted alike. A NAMED LIMIT: a chain that compares such models stops at this refusal. The TYPED refusal
    // NotInClosedList (matched by its variant), its text naming `eta`
    let named = |e: &feynkit_renorm::closed_list::ReaderRefusal| {
        e.kind == feynkit_renorm::closed_list::ReaderRefusalKind::NotInClosedList
            && e.text.contains("the undeclared name eta ")
    };
    let refusal = |e: feynkit_renorm::remainders::BstarError| match e {
        feynkit_renorm::remainders::BstarError::Refused(r) => r,
        other => panic!("not a typed refusal: {other}"),
    };
    let err = refusal(records_of_own_model(&text, &text).unwrap_err());
    assert!(named(&err), "model equivalence, the same text: {err}");
    let own: serde_json::Value = serde_json::from_str(&text).unwrap();
    let mut doc = own.clone();
    doc["vertex_rules"]
        .as_array_mut()
        .unwrap()
        .retain(|r| r["operator"].as_str() != Some("hatDelta1"));
    let err = refusal(records_of_own_model(&text, &doc.to_string()).unwrap_err());
    assert!(named(&err), "model equivalence, hatDelta1 deleted: {err}");
    let scope = feynkit_renorm::model_values::Scope {
        dims: &[4],
        seeds: &[1],
        operators: None,
        groups_of_a: false,
    };
    for (what, b) in [("the same text", &own), ("hatDelta1 deleted", &doc)] {
        let err = feynkit_renorm::model_values::compare(&own, b, &scope).unwrap_err();
        assert!(named(&err), "model values, {what}: {err}");
    }
    // control: the whole store as an insertion model carries deltaS1 and fails the check
    let mut whole = OrderStore::new("sm_one_family", 3).unwrap();
    for name in ["S0", "Delta1"] {
        whole.add(sub.entry(name).unwrap().clone()).unwrap();
    }
    for e in s.entries() {
        whole.add(e.clone()).unwrap();
    }
    for (name, cs) in s.remainder_classes() {
        whole.record_classes(name, cs, m.fields()).unwrap();
    }
    let full = insertion_model(&m, &whole, &opts).unwrap();
    let problems = check_insertion_model(&req, &full.json_text(), None).unwrap();
    assert!(
        problems
            .iter()
            .any(|p| p.contains("O4 (i)") && p.contains("deltaS1")),
        "{problems:?}"
    );
    // a store without hatDelta1: refused by name, nothing written
    let dir2 = dir.join("refused");
    let err = write_order_model(&m, &rebuilt(&s, 3, |n| n != "hatDelta1"), 2, &opts, &dir2)
        .unwrap_err()
        .to_string();
    assert!(err.contains("missing lower-order record"), "{err}");
    assert!(!dir2.exists());
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The rules of the fit at the hand-over (a store as the loop wrote it before this check): a store
/// whose B\* classes carry no fit record is refused by name by the admission AND by the writer of
/// the next order's model (nothing written); so is a class with one fit dimension (the verified
/// Python store's `E1` classes, fit dimensions `[6]`), a class fitted but not verified, a rule-1
/// record that does not decide, and `DeltaS1` without its normalisation record or with a relaxed
/// one. Control: the same store with its records is admitted and its model written.
#[test]
fn a_lower_store_without_its_fit_records_is_refused_at_admission_and_by_the_writer() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = Model::builtin("sm_one_family").unwrap();
    let s = insertable(&m, order1_store(&m, 3));
    admit_lower_store(&m, &s, 2, 3).unwrap();
    check_lower_insertable(&m, &s, 2).unwrap();
    let opts = WriterOptions::couplings(&m);
    let dir = std::env::temp_dir().join(format!("order-loop-records-{}", std::process::id()));
    // no fit records at all (the loop's order-1 store before this check)
    let mut none = s.clone();
    none.set_driver_record(serde_json::json!({})).unwrap();
    let err = admit_lower_store(&m, &none, 2, 3).unwrap_err().to_string();
    assert!(
        err.contains("not insertable")
            && err.contains("E1")
            && err.contains("hatDelta1")
            && err.contains("not recorded"),
        "{err}"
    );
    let err = write_order_model(&m, &none, 2, &opts, &dir)
        .unwrap_err()
        .to_string();
    assert!(err.contains("not recorded"), "{err}");
    assert!(!dir.exists(), "a refused store wrote a model");
    // one class with one fit dimension; one fitted, not verified; one undecided rule 1
    let cls: Vec<Vec<String>> = s.remainder_classes()["E1"].clone();
    let h: Vec<Vec<String>> = s.remainder_classes()["hatDelta1"].clone();
    let one_dim = ClassRecord {
        fit_dimensions: vec![6],
        rule1: Some(serde_json::json!({"decided": true, "status": "verified",
            "fit": [6], "verification": [6, 10]})),
        ..verified_record()
    };
    let unverified = ClassRecord {
        status: ClassStatus::Unverified,
        verification_dimension: None,
        ..verified_record()
    };
    let undecided = ClassRecord {
        rule1: Some(serde_json::json!({"decided": false, "status": "verified",
            "fit": [6, 8], "verification": [6, 8, 10]})),
        ..verified_record()
    };
    for (rec, class, entry, words) in [
        (&one_dim, &cls[0], "E1", "fewer than two fit dimensions"),
        (&unverified, &h[0], "hatDelta1", "fitted, not verified"),
        (&undecided, &cls[1], "E1", "do not decide"),
    ] {
        let mut bad = s.clone();
        bad.set_class_record(entry, class, rec).unwrap();
        let err = admit_lower_store(&m, &bad, 2, 3).unwrap_err().to_string();
        assert!(
            err.contains(words) && err.contains(&class.join(" ")),
            "{words}: {err}"
        );
        assert!(write_order_model(&m, &bad, 2, &opts, &dir).is_err());
    }
    // DeltaS1 without its normalisation record; with a relaxed one
    let bare = copy_records(
        &m,
        &rebuilt_without_normalisation(&s),
        rebuilt(&s, 3, |_| true),
    );
    let err = admit_lower_store(&m, &bare, 2, 3).unwrap_err().to_string();
    assert!(err.contains("no restoring normalisation"), "{err}");
    let mut relaxed = s.clone();
    relaxed
        .set_restoring_normalisation("DeltaS1", Normalisation::Relaxed(vec!["N4".into()]))
        .unwrap();
    let err = admit_lower_store(&m, &relaxed, 2, 3)
        .unwrap_err()
        .to_string();
    assert!(err.contains("relaxed normalisation"), "{err}");
    assert!(!dir.exists(), "a refused store wrote a model");
    // the rule a restoring entry was solved with (at L >= 2) is named in the
    // store's header and read back; an unknown entry, an empty rule refused
    let mut named = s.clone();
    named
        .set_restoring_rule("DeltaS1", "the one-loop rule (N1)-(N4)")
        .unwrap();
    let back = OrderStore::from_json(&m, &named.to_json().unwrap()).unwrap();
    assert_eq!(
        back.restoring_rule("DeltaS1"),
        Some("the one-loop rule (N1)-(N4)")
    );
    assert!(
        back.same_values(&named) && !back.same_values(&s),
        "the rule is part of the store"
    );
    assert!(named.set_restoring_rule("DeltaS9", "x").is_err());
    assert!(named.set_restoring_rule("DeltaS1", " ").is_err());
}

fn rebuilt_without_normalisation(s: &OrderStore) -> OrderStore {
    // the class lists and records, not the normalisation
    let mut out = rebuilt(s, s.target(), |_| true);
    for (name, cs) in s.remainder_classes() {
        out.record_classes(name, cs, Model::builtin("sm_one_family").unwrap().fields())
            .unwrap();
        for c in cs {
            out.set_class_record(name, c, &s.class_record(name, c).unwrap().unwrap())
                .unwrap();
        }
    }
    out
}

/// C10 (a) against the model's enumeration : a
/// lower store whose `hatDelta1` lacks the class `B gh_B` (values and class
/// list), or lacks the three five-leg ghost-number-1 classes the loop's
/// order-1 store lacked, or whose `E1` lacks a class, is refused by name at
/// admission and by the writer; a class list with a class outside the
/// enumeration is refused. The enumeration has 256 fit classes on the
/// one-family model; its vertex classes (two legs or more, no antighost or
/// auxiliary leg) are the class lists of `E1` and `hatDelta1`.
#[test]
fn class_coverage_against_the_models_enumeration_c10_a() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = Model::builtin("sm_one_family").unwrap();
    let all: usize = [0, 1]
        .iter()
        .map(|g| {
            feynkit_renorm::orders::model_fit_classes(&m, *g)
                .unwrap()
                .len()
        })
        .sum();
    assert_eq!(all, 256, "the model's enumeration of fit classes");
    let v1 = enumerated_vertex_classes(&m, 1).unwrap();
    assert_eq!(v1.len(), 170, "ghost-number-1 vertex classes");
    let v0 = enumerated_vertex_classes(&m, 0).unwrap();
    let s = insertable(&m, order1_store(&m, 3));
    let opts = WriterOptions::couplings(&m);
    let dir = std::env::temp_dir().join(format!("order-loop-c10-{}", std::process::id()));
    let names = |cs: &[&str]| -> Vec<String> { cs.iter().map(|x| (*x).to_owned()).collect() };
    let five: Vec<Vec<String>> = [
        names(&["B", "B", "W", "W", "gh_W"]),
        names(&["G", "G", "W", "W", "gh_W"]),
        names(&["W", "W", "W", "W", "gh_W"]),
    ]
    .into_iter()
    .map(|mut c| {
        c.sort();
        c
    })
    .collect();
    for c in &five {
        assert!(v1.contains(c), "{c:?} is a ghost-number-1 vertex class");
    }
    let bgh = {
        let mut c = names(&["B", "gh_B"]);
        c.sort();
        c
    };
    assert!(v1.contains(&bgh));
    let first0 = v0.iter().next().unwrap().clone();
    for (entry, drop, named) in [
        ("hatDelta1", vec![bgh.clone()], vec!["B gh_B"]),
        ("hatDelta1", five.clone(), vec!["gh_W", "3 of the 170"]),
        ("E1", vec![first0.clone()], vec!["no computed E1 class"]),
    ] {
        let mut bad = s.clone();
        let kept: Vec<Vec<String>> = s.remainder_classes()[entry]
            .iter()
            .filter(|c| {
                let mut c = (*c).clone();
                c.sort();
                !drop.contains(&c)
            })
            .cloned()
            .collect();
        bad.record_classes(entry, &kept, m.fields()).unwrap();
        let err = admit_lower_store(&m, &bad, 2, 3).unwrap_err().to_string();
        assert!(err.contains("C10 (a)"), "{err}");
        for w in named {
            assert!(err.contains(w), "{w}: {err}");
        }
        let err = write_order_model(&m, &bad, 2, &opts, &dir)
            .unwrap_err()
            .to_string();
        assert!(err.contains("C10 (a)"), "{err}");
    }
    // a class outside the enumeration
    let mut extra = s.clone();
    let mut cs = s.remainder_classes()["E1"].clone();
    cs.push(names(&["B", "B", "B", "B", "B", "B"]));
    extra.record_classes("E1", &cs, m.fields()).unwrap();
    let err = admit_lower_store(&m, &extra, 2, 3).unwrap_err().to_string();
    assert!(err.contains("outside the model's enumeration"), "{err}");
    assert!(!dir.exists(), "a refused store wrote a model");
}

/// C10 (c): no B\* entry holds a term on a class with an antighost leg. At the
/// formation such parts are removed and named ([`without_antighost_classes`]);
/// a lower store that holds one is refused at the hand-over by name. The term
/// planted is the tree action's part on the class `agh_G gh_G`.
#[test]
fn antighost_classes_are_not_stored_c10_c() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = Model::builtin("sm_one_family").unwrap();
    let s = insertable(&m, order1_store(&m, 3));
    let brst = Brst::new(&m);
    let s0 = brst.action().unwrap();
    let (class, part) = s0
        .by_class()
        .unwrap()
        .into_iter()
        .find(|(c, p)| c.len() == 2 && c.iter().any(|x| x == "agh_G") && !p.is_zero())
        .expect("the ghost kinetic term");
    let part = feynkit_renorm::tree_side::with_loop_factor(&m, &part, 1).unwrap();
    let mut entries: Vec<_> = s.entries().to_vec();
    let eta = entries
        .iter_mut()
        .find(|e| e.name == "deltaS1_eta")
        .unwrap();
    let key = *eta.laurent.keys().next().unwrap();
    let v = eta.coefficient(key);
    eta.laurent.insert(
        key,
        LocalFunctional::integrate(v.density() + part.density()).unwrap(),
    );
    let mut planted = OrderStore::new("sm_one_family", 3).unwrap();
    for e in &entries {
        planted.add(e.clone()).unwrap();
    }
    let planted = copy_records(&m, &s, planted);
    let err = admit_lower_store(&m, &planted, 2, 3)
        .unwrap_err()
        .to_string();
    let mut c = class.clone();
    c.sort();
    assert!(
        err.contains("C10 (c)") && err.contains("deltaS1_eta") && err.contains(&c.join(" ")),
        "{err}"
    );
    // the formation removes it and names it; the rest is unchanged
    let dropped = without_antighost_classes(&m, &mut entries).unwrap();
    assert_eq!(dropped.len(), 1, "{dropped:?}");
    assert!(dropped[0].starts_with("deltaS1_eta"), "{dropped:?}");
    let mut back = OrderStore::new("sm_one_family", 3).unwrap();
    for e in &entries {
        back.add(e.clone()).unwrap();
    }
    admit_lower_store(&m, &copy_records(&m, &s, back), 2, 3).unwrap();
    let mut again = s.entries().to_vec();
    assert!(
        without_antighost_classes(&m, &mut again)
            .unwrap()
            .is_empty()
    );
}
