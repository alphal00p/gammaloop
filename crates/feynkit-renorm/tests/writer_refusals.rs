//! Default (fast) tests of the writer that pin written rules ABSOLUTELY: the toy of the Python route
//! (`written/toy/*`: its store and the insertion model the Python writer writes
//! from it, the model of the toy's 1/72 and -5/432), a few rules of the
//! one-family model written from the frozen store restricted to their classes
//! (against the committed file), the file identity (`sha256` of the written
//! bytes), the Grassmann order, the one-leg parts, the refusal of a remainder
//! with a BRST-source class without the antighost rule, of a full object in an
//! evanescent entry, of a named constant.

mod store_support;

use std::{collections::BTreeSet, sync::Arc};

use feynkit_renorm::{
    fields::Space,
    functional::{Density, LocalFunctional, Occurrence, heads, label},
    spec::Model,
    store::{Bookkeeping, OrderStore, Role, StoreEntry, json::Json},
    writer::{AntighostRule, WriterError, WriterOptions, insertion_model, write_model},
};
use serde_json::Value;
use sha2::{Digest, Sha256};
use store_support::{canonical_model, frozen_store, json, model, report, text};
use symbolica::atom::Atom;

fn to_value(doc: &Json) -> Value {
    serde_json::from_str(&doc.dumps(None, false)).expect("valid JSON")
}

fn toy() -> Model {
    Model::from_toml(&text("written/toy/toy_two_loop.toml")).expect("toy model")
}

fn toy_store(m: &Model, tag: &str) -> OrderStore {
    OrderStore::from_json(m, &text(&format!("written/toy/toy_store_{tag}.json.gz")))
        .expect("toy store")
}

/// The store with `f` added to the `(0, 0)` coefficient of `hatDelta1`.
fn with_remainder_part(m: &Model, store: &OrderStore, f: &LocalFunctional) -> OrderStore {
    let mut out = OrderStore::new(store.model(), store.target()).unwrap();
    for e in store.entries() {
        let mut e = e.clone();
        if e.name == "hatDelta1" {
            let c = e.coefficient((0, 0));
            e.laurent.insert(
                (0, 0),
                LocalFunctional::integrate(c.density() + f.density()).unwrap(),
            );
        }
        out.add(e).unwrap();
    }
    let _ = m;
    out
}

fn rule<'a>(doc: &'a Value, name: &str) -> &'a Value {
    doc["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["name"] == name)
        .unwrap_or_else(|| panic!("no rule {name}"))
}

fn structure<'a>(doc: &'a Value, name: &str) -> &'a str {
    doc["lorentz_structures"]
        .as_array()
        .unwrap()
        .iter()
        .find(|l| l["name"] == name)
        .unwrap()["structure"]
        .as_str()
        .unwrap()
}

fn coupling<'a>(doc: &'a Value, name: &str) -> &'a Value {
    doc["couplings"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["name"] == name)
        .unwrap()
}

/// `(structure, coupling expression, orders, laurent)` of every cell of a rule.
fn cells(doc: &Value, name: &str) -> Vec<(String, String, Value, Value)> {
    let r = rule(doc, name);
    let mut out = Vec::new();
    for row in r["couplings"].as_array().unwrap() {
        for (g, l) in row
            .as_array()
            .unwrap()
            .iter()
            .zip(r["lorentz_structures"].as_array().unwrap())
        {
            if let Some(g) = g.as_str() {
                let c = coupling(doc, g);
                out.push((
                    store_support::canonical_structure(structure(doc, l.as_str().unwrap())),
                    c["expression"].as_str().unwrap().to_owned(),
                    c["orders"].clone(),
                    c.get("laurent").cloned().unwrap_or(Value::Null),
                ));
            }
        }
    }
    out.sort_by_key(|c| format!("{c:?}"));
    out
}

#[test]
fn the_toy_insertion_model_is_the_python_routes_model() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = toy();
    let store = toy_store(&m, "hatted");
    let written = insertion_model(&m, &store, &WriterOptions::couplings(&m)).expect("written");
    let ours = to_value(&written.document);
    // the Python route's file in its minimal form (the one form the writer emits)
    let theirs = store_support::minimal(&json("written/toy/toy_py_insertion_hatted.json.gz"));
    // the whole file in canonical form (the header is the port's addition)
    let mut a = canonical_model(&ours);
    a["extensions"]["hepkit_renorm"]
        .as_object_mut()
        .unwrap()
        .remove("header");
    assert_eq!(report(&a, &canonical_model(&theirs)), "");
    // the remainder rule absolutely: legs, role, loop order, Grassmann order, structure and coupling texts
    let r = rule(&ours, "hatDelta1_gh_X_F");
    assert_eq!(
        (
            r["particles"].clone(),
            r["role"].clone(),
            r["loop_order"].clone(),
            r["grassmann_order"].clone()
        ),
        (
            rule(&theirs, "hatDelta1_gh_X_F")["particles"].clone(),
            Value::from("breaking"),
            Value::from(1),
            Value::from(vec![0])
        )
    );
    assert_eq!(
        cells(&ours, "hatDelta1_gh_X_F"),
        cells(&theirs, "hatDelta1_gh_X_F")
    );
    // i (16 pi^2)^-1 (-14/3) = (-7/24) i pi^-2 (the adapter's value), on the hatted structure
    let c = &cells(&ours, "hatDelta1_gh_X_F")[0];
    assert_eq!(c.0, "P(Hat(dummy(1)),2)*P(Hat(dummy(1)),2)");
    assert_eq!(c.1, "(-7/24)*1\u{1d456}*(pi)^(-2)");
    // every rule of every loop operator equals the Python one cell by cell
    for v in theirs["vertex_rules"].as_array().unwrap() {
        let n = v["name"].as_str().unwrap();
        assert_eq!(cells(&ours, n), cells(&theirs, n), "{n}");
        assert_eq!(
            rule(&ours, n)["grassmann_order"],
            v["grassmann_order"],
            "{n}"
        );
    }
    // the physical model has no remainder
    let phys = to_value(
        &write_model(&m, &store, &WriterOptions::couplings(&m))
            .unwrap()
            .document,
    );
    assert!(
        phys["vertex_rules"]
            .as_array()
            .unwrap()
            .iter()
            .all(|r| r["operator"] != "hatDelta1")
    );
}

#[test]
fn the_identity_of_the_file_is_the_digest_of_its_bytes() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = toy();
    let written =
        insertion_model(&m, &toy_store(&m, "hatted"), &WriterOptions::couplings(&m)).unwrap();
    let hex = |b: &[u8]| {
        Sha256::digest(b)
            .iter()
            .map(|x| format!("{x:02x}"))
            .collect::<String>()
    };
    assert_eq!(written.sha256(), hex(written.json_text().as_bytes()));
    let dir = std::env::temp_dir().join(format!("writer_sha_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("insertion.json");
    std::fs::write(&path, written.json_text()).unwrap();
    assert_eq!(written.sha256(), hex(&std::fs::read(&path).unwrap()));
    std::fs::remove_dir_all(&dir).unwrap();
    // the text is the whole document: every block, the extensions included
    let parsed: Value = serde_json::from_str(&written.json_text()).unwrap();
    assert_eq!(parsed, to_value(&written.document));
    assert!(parsed["extensions"]["hepkit_renorm"]["header"]["target"] == 2);
}

#[test]
fn the_grassmann_order_is_the_odd_legs_in_order() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = toy();
    let store = toy_store(&m, "source");
    let doc = to_value(
        &insertion_model(&m, &store, &WriterOptions::couplings(&m))
            .unwrap()
            .document,
    );
    let rmap = &doc["extensions"]["hepkit_renorm"]["reverse_map"]["vertices"];
    let mut two_odd = 0;
    for r in doc["vertex_rules"].as_array().unwrap() {
        let fields = rmap[r["name"].as_str().unwrap()]["fields"]
            .as_array()
            .unwrap();
        let odd: Vec<Value> = fields
            .iter()
            .enumerate()
            .filter(|(_, f)| m.fields().field(f.as_str().unwrap()).unwrap().odd)
            .map(|(k, _)| Value::from(k))
            .collect();
        two_odd += usize::from(odd.len() >= 2);
        assert_eq!(r["grassmann_order"], Value::from(odd), "{}", r["name"]);
    }
    assert!(two_odd >= 2, "rules with two odd legs: {two_odd}");
}

/// A store with `S0` restricted to the classes the rules below need (and the
/// quadratic forms of their fields).
fn restricted_sm(m: &Model, classes: &[&[&str]]) -> OrderStore {
    let full = frozen_store(m);
    let s0 = full.entry("S0").unwrap().coefficient((0, 0));
    let mut want: BTreeSet<Vec<String>> = BTreeSet::new();
    for c in classes {
        let mut v: Vec<String> = c.iter().map(|x| (*x).to_owned()).collect();
        v.sort();
        want.insert(v);
    }
    let keep: Vec<_> = s0
        .density()
        .monomials()
        .unwrap()
        .into_iter()
        .filter(|mo| {
            let mut fs: Vec<String> = mo.occurrences.iter().map(|o| o.field.clone()).collect();
            fs.sort();
            // the chosen vertex classes and every quadratic form (the propagators)
            want.contains(&fs) || fs.len() == 2
        })
        .collect();
    let s0 =
        LocalFunctional::integrate(Density::from_monomials(m.fields(), keep).unwrap()).unwrap();
    let mut store = OrderStore::new(m.name(), 1).unwrap();
    store
        .add(StoreEntry::new("S0", 0, Role::Tree, [((0, 0), s0)], "restricted").unwrap())
        .unwrap();
    store
}

#[test]
fn one_family_tree_rules_equal_the_committed_file() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    // a fermion-gauge, a ghost and a Higgs-gauge vertex of S0, absolutely against the committed file
    let m = model("sm_one_family");
    let store = restricted_sm(
        &m,
        &[
            &["G", "Q", "Qbar"],
            &["G", "gh_G", "agh_G"],
            &["B", "H", "Hdag"],
        ],
    );
    let doc = to_value(
        &write_model(&m, &store, &WriterOptions::couplings(&m))
            .unwrap()
            .document,
    );
    // the committed file in its minimal form (the one form the writer emits)
    let golden = store_support::minimal(&json("golden/sm_one_family_bmhv.json.gz"));
    for name in [
        "S0_G_Q1_Q1bar",
        "S0_G_Q2_Q2bar",
        "S0_G_gh_G_gh_Gbar",
        "S0_B_H1_H1bar",
        "S0_B_H2_H2bar",
    ] {
        assert_eq!(cells(&doc, name), cells(&golden, name), "{name}");
        assert_eq!(
            rule(&doc, name)["grassmann_order"],
            rule(&golden, name)["grassmann_order"],
            "{name}"
        );
        assert_eq!(
            rule(&doc, name)["color_structures"],
            rule(&golden, name)["color_structures"],
            "{name}"
        );
    }
}

fn ghat_term(m: &Model, fields: &[(&str, bool)]) -> LocalFunctional {
    // ghat(mu, nu) on the Lorentz slots of the given legs (true: carries a Lorentz slot), coefficient 3
    let h = heads();
    let (mu, nu) = (label(&Space::Lorentz, 801), label(&Space::Lorentz, 802));
    let mut lor = vec![mu.clone(), nu.clone()].into_iter();
    let occs: Vec<Occurrence> = fields
        .iter()
        .map(|(f, l)| {
            Occurrence::new(
                f,
                if *l {
                    vec![lor.next().unwrap()]
                } else {
                    vec![]
                },
            )
        })
        .collect();
    let d = Density::monomial(m.fields(), Atom::num(3) * h.ghat.call((&mu, &nu)), occs).unwrap();
    LocalFunctional::integrate(d).unwrap()
}

#[test]
fn a_one_leg_part_of_a_remainder_is_recorded_and_not_written() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = toy();
    let one_leg = LocalFunctional::integrate(
        Density::monomial(
            m.fields(),
            Atom::num(3),
            vec![Occurrence::new("gh_X", vec![])],
        )
        .unwrap(),
    )
    .unwrap();
    let store = with_remainder_part(&m, &toy_store(&m, "hatted"), &one_leg);
    let doc = to_value(
        &insertion_model(&m, &store, &WriterOptions::couplings(&m))
            .unwrap()
            .document,
    );
    assert!(
        doc["vertex_rules"]
            .as_array()
            .unwrap()
            .iter()
            .all(|r| r["name"] != "hatDelta1_gh_X")
    );
    let rec =
        &doc["extensions"]["hepkit_renorm"]["header"]["not_insertable_one_leg"]["hatDelta1"]["0"];
    assert!(rec.as_str().unwrap().contains("gh_X"), "{rec}");
}

/// A rule that keeps every remainder (a stand-in for the remainders' rule in tests).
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
fn a_remainder_with_a_source_class_is_refused_without_the_antighost_rule() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = toy();
    let source = ghat_term(&m, &[("X", true), ("gh_X", false), ("src_X", true)]);
    let store = with_remainder_part(&m, &toy_store(&m, "hatted"), &source);
    let err = insertion_model(&m, &store, &WriterOptions::couplings(&m)).unwrap_err();
    assert!(
        err.to_string().contains("antighost") && err.to_string().contains("src_X"),
        "{err}"
    );
    // with a rule given, it is written; the physical model never asks for it
    let mut o = WriterOptions::couplings(&m);
    o.antighost = Some(Arc::new(Keep));
    insertion_model(&m, &store, &o).expect("written with a rule");
    write_model(&m, &store, &WriterOptions::couplings(&m)).expect("physical model");
    // a remainder without a source class is unaffected (the toy itself)
    insertion_model(&m, &toy_store(&m, "hatted"), &WriterOptions::couplings(&m))
        .expect("no source class");
}

#[test]
fn a_full_object_in_an_evanescent_entry_is_refused_unless_split_is_asked() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = toy();
    let fmb = toy_store(&m, "fmb");
    let err = insertion_model(&m, &fmb, &WriterOptions::couplings(&m)).unwrap_err();
    assert!(
        err.to_string().contains("hatDelta1") && err.to_string().contains("full"),
        "{err}"
    );
    // with the explicit option the store is split: the written model is the hatted one
    let mut o = WriterOptions::couplings(&m);
    o.split_full_objects = true;
    let split = to_value(&insertion_model(&m, &fmb, &o).unwrap().document);
    let hatted = to_value(
        &insertion_model(&m, &toy_store(&m, "hatted"), &WriterOptions::couplings(&m))
            .unwrap()
            .document,
    );
    let strip = |v: &Value| {
        let mut c = canonical_model(v);
        c["extensions"]["hepkit_renorm"]
            .as_object_mut()
            .unwrap()
            .remove("header");
        c
    };
    assert_eq!(report(&strip(&split), &strip(&hatted)), "");
    // and the oracle's form (no split) is the Python route's full-minus-barred model
    o.split_full_objects = false;
    o.hatted_form = false;
    let mut nohat = canonical_model(&to_value(&insertion_model(&m, &fmb, &o).unwrap().document));
    nohat["extensions"]["hepkit_renorm"]
        .as_object_mut()
        .unwrap()
        .remove("header");
    assert_eq!(
        report(
            &nohat,
            &canonical_model(&json("written/toy/toy_py_insertion_fmb.json.gz"))
        ),
        ""
    );
}

#[test]
fn a_full_scalar_product_in_an_evanescent_entry_is_refused() {
    // a full p_1.p_1 (sp) planted in the hatted toy's hatDelta1
    let m = toy();
    let h = heads();
    let store = toy_store(&m, "hatted");
    let planted = Density::monomial(
        m.fields(),
        Atom::num(5) * h.sp.call((1, 1)),
        vec![
            Occurrence::new("gh_X", vec![]),
            Occurrence::new("H", vec![]),
            Occurrence::new("H", vec![]),
        ],
    )
    .unwrap();
    let mut out = OrderStore::new(store.model(), store.target()).unwrap();
    for e in store.entries() {
        let mut e = e.clone();
        if e.name == "hatDelta1" {
            let f = e.coefficient((0, 0));
            e.laurent.insert(
                (0, 0),
                LocalFunctional::integrate(f.density() + &planted).unwrap(),
            );
        }
        out.add(e).unwrap();
    }
    let err = insertion_model(&m, &out, &WriterOptions::couplings(&m))
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("hatDelta1") && err.contains("full Lorentz object"),
        "{err}"
    );
}

/// A declared constant below its first order: the store refuses the entry by name, so the writer never sees
/// one; the writer's own refusal (by identity, `c = 4`) stays behind it.
#[test]
fn a_named_constant_is_refused_until_order_three() {
    let m = toy();
    let zeta = feynkit_renorm::constants::by_name("zeta3").unwrap().store_symbol();
    let store = toy_store(&m, "hatted");
    let mut out = OrderStore::new(store.model(), store.target()).unwrap();
    for e in store.entries() {
        let mut e = e.clone();
        if e.name == "hatDelta1" {
            let c = e.coefficient((0, 0));
            let d = c
                .density()
                .scale(m.fields(), &(Atom::num(1) + Atom::var(zeta)))
                .unwrap();
            e.laurent
                .insert((0, 0), LocalFunctional::integrate(d).unwrap());
            assert_eq!(e.bookkeeping, Bookkeeping::B);
            let err = out.add(e).unwrap_err().to_string();
            assert!(
                err.contains("hatDelta1")
                    && err.contains("the constant zeta3 (odd_zeta) is admitted from loop order 3; the data are of order 1"),
                "{err}"
            );
            continue;
        }
        out.add(e).unwrap();
    }
    // without the refused entry the writer runs as on the toy store
    assert!(out.entry("hatDelta1").is_none());
}
