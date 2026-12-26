//! The model writer against the oracle's files: the committed one-family
//! renormalised model (`golden/sm_one_family_bmhv.json.gz`, a gzip of
//! `models/generated/sm_one_family_bmhv.json`) and the four files the oracle
//! writes from its synthetic order-2 store (`orders/writer_order2.json.gz`:
//! physical and insertion model). Compared in canonical form (rules as sets of
//! (colour, structure, coupling) up to dummy labels; no names of structures or
//! couplings), with the oracle's form of the evanescent entries
//! (`hatted_form = false`), then the binding hatted form: the same file except
//! the rules of the evanescent operators, which pass the test on the heads of
//! every written term. The values of every rule against `i V` of the store are
//! checked by the oracle's own reader in the gate (`compare_models.py`).

mod store_support;

use std::sync::Arc;

use feynkit_renorm::{
    brst::Brst,
    functional::LocalFunctional,
    spec::Model,
    store::{OrderStore, Role, StoreEntry, json::Json},
    writer::{AntighostRule, WriterError, WriterOptions, field_kind, insertion_model, write_model},
};
use serde_json::Value;
use store_support::{canonical_model, frozen_store, json, model, order_two_store, report};

fn to_value(doc: &Json) -> Value {
    serde_json::from_str(&doc.dumps(None, false)).expect("valid JSON")
}

/// The coupling form for the oracle's frozen stores, whose `Delta1`, `bd_` (and the
/// order-2 remainders) are stored "full minus barred": the split is asked for explicitly.
fn frozen(model: &Model) -> WriterOptions {
    let mut o = WriterOptions::couplings(model);
    o.split_full_objects = true;
    o
}

fn oracle_form(model: &Model) -> WriterOptions {
    let mut o = WriterOptions::couplings(model);
    o.hatted_form = false;
    o
}

/// The rules of the evanescent operators removed (they differ in form only).
fn without_evanescent(doc: &Value, operators: &[&str]) -> Value {
    let mut d = doc.clone();
    d["vertex_rules"]
        .as_array_mut()
        .unwrap()
        .retain(|r| !operators.contains(&r["operator"].as_str().unwrap()));
    d
}

/// `(name, operator, particles, role, loop order, grassmann order)` of every rule.
fn rule_heads(doc: &Value) -> Vec<String> {
    let mut v: Vec<String> = doc["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| {
            format!(
                "{} {} {} {} {} {}",
                r["name"],
                r["operator"],
                r["particles"],
                r["role"],
                r["loop_order"],
                r["grassmann_order"]
            )
        })
        .collect();
    v.sort();
    v
}

#[test]
#[ignore = "over 60 s: the one-family renormalised model (every component vertex fingerprinted)"]
fn the_one_family_model_reproduces_the_committed_file() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = model("sm_one_family");
    let store = frozen_store(&m);
    let golden = canonical_model(&json("golden/sm_one_family_bmhv.json.gz"));
    // the oracle's form: the committed file, canonically
    let written = write_model(&m, &store, &oracle_form(&m)).expect("written");
    if let Ok(dir) = std::env::var("FEYNKIT_RENORM_WRITER_OUT") {
        let dir = std::path::Path::new(&dir);
        std::fs::write(
            dir.join("sm_one_family_bmhv_oracle_form.json"),
            written.json_text(),
        )
        .unwrap();
    }
    let ours = canonical_model(&to_value(&written.document));
    assert_eq!(report(&ours, &golden), "");
    assert!(
        written.check_hatted().is_err(),
        "the oracle's form has full-minus-barred breaking rules"
    );
    // the binding form: the same file except the rules of the evanescent operators, which are hatted
    let hatted = write_model(&m, &store, &frozen(&m)).expect("written");
    let h = canonical_model(&to_value(&hatted.document));
    let evanescent = ["Delta1", "bd_deltaS1", "bd_DeltaS1"];
    assert_eq!(
        report(
            &without_evanescent(&h, &evanescent),
            &without_evanescent(&golden, &evanescent)
        ),
        ""
    );
    assert_eq!(
        rule_heads(&h),
        rule_heads(&golden),
        "the same rules (names, legs, roles, orders)"
    );
    let checked = hatted
        .check_hatted()
        .expect("every evanescent structure hatted or barred");
    assert!(checked > 300, "{checked} structures checked");
    // the written rules by value against the committed file
    let c = store_support::values::assert_same_values(
        &to_value(&hatted.document),
        &json("golden/sm_one_family_bmhv.json.gz"),
        None,
        "one family, hatted form vs committed",
    );
    assert!(c.nonzero() > 2000, "{}", c.nonzero());
    // the counts of the oracle's test_native_v2 (vertex groups per operator are in the gate's value check)
    let ops: Vec<(String, usize)> = h["operators"]
        .as_array()
        .unwrap()
        .iter()
        .map(|o| {
            (
                o["name"].as_str().unwrap().to_owned(),
                o["vertex_rules"].as_array().unwrap().len(),
            )
        })
        .collect();
    let committed: Vec<(String, usize)> = golden["operators"]
        .as_array()
        .unwrap()
        .iter()
        .map(|o| {
            (
                o["name"].as_str().unwrap().to_owned(),
                o["vertex_rules"].as_array().unwrap().len(),
            )
        })
        .collect();
    assert_eq!(
        ops, committed,
        "rules per operator, as in the committed file"
    );
    // the gate's value check reads these files (`FEYNKIT_RENORM_WRITER_OUT`)
    if let Ok(dir) = std::env::var("FEYNKIT_RENORM_WRITER_OUT") {
        let dir = std::path::Path::new(&dir);
        std::fs::write(dir.join("sm_one_family_bmhv.json"), hatted.json_text()).unwrap();
    }
}

#[test]
#[ignore = "over 60 s: the four order-2 files of the oracle"]
fn the_order_two_files_reproduce_the_oracles() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = model("sm_one_family");
    let store = order_two_store(&m);
    let doc = json("orders/writer_order2.json.gz");
    for (label, insertion) in [("physical_couplings", false), ("insertion_couplings", true)] {
        let mut golden = canonical_model(&doc["files"][label]);
        let write = if insertion {
            insertion_model
        } else {
            write_model
        };
        let written = write(&m, &store, &oracle_form(&m)).expect("written");
        let mut ours = canonical_model(&to_value(&written.document));
        // the auxiliary entries are printed by the oracle with its stable labels: compared as values below
        let aux_ours = ours["extensions"]["hepkit_renorm"]
            .as_object_mut()
            .unwrap()
            .remove("auxiliary");
        let aux_golden = golden["extensions"]["hepkit_renorm"]
            .as_object_mut()
            .unwrap()
            .remove("auxiliary");
        assert_eq!(aux_ours.is_some(), aux_golden.is_some(), "{label}");
        if let (Some(a), Some(b)) = (aux_ours, aux_golden) {
            for (name, rec) in a.as_object().unwrap() {
                let other = &b[name];
                for k in ["loop_order", "role", "bookkeeping", "description"] {
                    assert_eq!(rec[k], other[k], "{label} {name} {k}");
                }
                for (key, text) in rec["laurent"].as_object().unwrap() {
                    let x =
                        LocalFunctional::from_oracle(m.fields(), text.as_str().unwrap()).unwrap();
                    let y = LocalFunctional::from_oracle(
                        m.fields(),
                        other["laurent"][key].as_str().unwrap(),
                    )
                    .unwrap();
                    assert_eq!(x, y, "{label} {name} {key}");
                }
            }
        }
        // the header is the port's addition
        let header = ours["extensions"]["hepkit_renorm"]
            .as_object_mut()
            .unwrap()
            .remove("header");
        assert_eq!(header.is_some(), insertion, "{label}");
        assert_eq!(report(&ours, &golden), "", "{label}");
        // hatted form: the evanescent operators are E2, hatDelta2, Sq2, Delta1
        let hatted = write(&m, &store, &frozen(&m)).expect("written");
        let h = canonical_model(&to_value(&hatted.document));
        assert_eq!(rule_heads(&h), rule_heads(&golden), "{label}");
        hatted.check_hatted().expect("hatted");
        store_support::values::assert_same_values(
            &to_value(&hatted.document),
            &doc["files"][label],
            None,
            &format!("order 2 {label}, hatted form vs the oracle's file"),
        );
        if let Ok(dir) = std::env::var("FEYNKIT_RENORM_WRITER_OUT") {
            let path = std::path::Path::new(&dir).join(format!("order2_{label}.json"));
            std::fs::write(path, hatted.json_text()).unwrap();
        }
    }
}

#[test]
#[ignore = "over 60 s: writes the one-family file and the order-2 insertion model"]
fn the_insertion_model_carries_its_header_and_keeps_the_particle_table() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = model("sm_one_family");
    let one = write_model(&m, &frozen_store(&m), &frozen(&m)).unwrap();
    let store = with_one_leg_part(&m, &order_two_store(&m));
    let ins = insertion_model(&m, &store, &frozen(&m)).unwrap();
    // The part of hatDelta2 on the one-leg class (gh_B,) is not inserted, and recorded in the header
    let names: Vec<String> = to_value(&ins.document)["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| r["name"].as_str().unwrap().to_owned())
        .collect();
    assert!(
        !names.iter().any(|n| n == "hatDelta2_gh_B"),
        "a one-leg remainder vertex was written"
    );
    assert!(
        to_value(&ins.document)["extensions"]["hepkit_renorm"]["header"]["not_insertable_one_leg"]
            ["hatDelta2"]["0"]
            .is_string()
    );
    // the order-2 insertion model keeps the order-1 particle table as a prefix
    assert!(ins.particle_table().starts_with(&one.particle_table()));
    let doc = to_value(&ins.document);
    let ext = &doc["extensions"]["hepkit_renorm"];
    let header = &ext["header"];
    assert_eq!(header["target"], 3);
    assert_eq!(header["format"], "feynkit-renorm-store/1");
    assert_eq!(
        header["windows"]["E2"],
        serde_json::json!({"loop_order": 2, "r_max": 1, "e_min": 0, "e_max": 0, "depth": 1})
    );
    assert_eq!(header["windows"]["hatDelta2"]["depth"], 1);
    assert_eq!(
        header["written_entries"],
        Value::Array(
            json("orders/writer_order2.json.gz")["files"]["insertion_couplings"]["operators"]
                .as_array()
                .unwrap()
                .iter()
                .map(|o| o["name"].clone())
                .collect()
        )
    );
    assert_eq!(
        ext["insertion_model"]["remainders"],
        serde_json::json!(["E2", "hatDelta2"])
    );
    assert_eq!(ext["operators"]["E2"]["insertion_only"], true);
    assert_eq!(
        ext["operators"]["hatDelta2"]["laurent_keys"],
        serde_json::json!([[0, 0], [1, 0]])
    );
    // the remainders are separate families: their own operators, their own rules
    for name in ["E2", "hatDelta2"] {
        let rules: Vec<&Value> = doc["vertex_rules"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|r| r["operator"] == name)
            .collect();
        assert!(!rules.is_empty(), "{name}");
        assert!(rules.iter().all(|r| r["loop_order"] == 2), "{name}");
    }
    // the physical model has no remainder and no header
    let phys = to_value(&write_model(&m, &store, &frozen(&m)).unwrap().document);
    assert!(
        phys["vertex_rules"]
            .as_array()
            .unwrap()
            .iter()
            .all(|r| r["operator"] != "E2" && r["operator"] != "hatDelta2")
    );
    assert!(phys["extensions"]["hepkit_renorm"].get("header").is_none());
    // the identity of the file is its sha256
    assert_eq!(ins.sha256().len(), 64);
    assert_eq!(
        ins.sha256(),
        insertion_model(&m, &store, &frozen(&m)).unwrap().sha256()
    );
    // INSERTED COUPLINGS: every coupling of an inserted vertex of loop order l is i (16 pi^2)^-l v
    let couplings: std::collections::HashMap<&str, &Value> = doc["couplings"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| (c["name"].as_str().unwrap(), c))
        .collect();
    for r in doc["vertex_rules"].as_array().unwrap() {
        let l = r["loop_order"].as_i64().unwrap();
        if l == 0 {
            continue;
        }
        for g in r["couplings"]
            .as_array()
            .unwrap()
            .iter()
            .flat_map(|row| row.as_array().unwrap())
        {
            let Some(g) = g.as_str() else { continue };
            for (_, term) in couplings[g]["laurent"]["terms"].as_object().unwrap() {
                let t = term.as_str().unwrap();
                assert!(
                    t.contains(&format!("(pi)^(-{})", 2 * l)),
                    "{} {g}: {t}",
                    r["name"]
                );
            }
        }
    }
}

/// The toy: a U(1) field X that couples to nothing but has its BRST source term `src_X d gh_X`.
fn toy_w1() -> (Model, OrderStore) {
    let m = Model::from_toml(
        "name = \"toy_w1\"\ngenerations = 1\n[gauge]\nX = { group = \"U(1)\", coupling = \"e\" }\n[gauge_fixing]\nkind = \"linear_covariant\"\nxi = \"xi\"\n",
    )
    .expect("toy model");
    let brst = Brst::new(&m);
    let mut store = OrderStore::new(m.name(), 1).unwrap();
    store
        .add(
            StoreEntry::new(
                "S0",
                0,
                Role::Tree,
                [((0, 0), brst.action().unwrap().clone())],
                "toy",
            )
            .unwrap(),
        )
        .unwrap();
    (m, store)
}

#[test]
fn every_particle_kind_is_written_in_one_place() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let (m, store) = toy_w1();
    let written = write_model(&m, &store, &frozen(&m)).expect("the oracle fails here");
    let doc = to_value(&written.document);
    let particles: Vec<&Value> = doc["particles"].as_array().unwrap().iter().collect();
    let names: Vec<&str> = particles
        .iter()
        .map(|p| p["name"].as_str().unwrap())
        .collect();
    assert!(
        names.contains(&"X") && names.contains(&"src_X") && names.contains(&"gh_X"),
        "{names:?}"
    );
    let src = particles.iter().find(|p| p["name"] == "src_X").unwrap();
    assert_eq!(
        (
            src["field_kind"].as_str(),
            src["propagating"].as_bool(),
            src["source_of"].as_str()
        ),
        (Some("brst_source"), Some(false), Some("X"))
    );
    assert!(doc["vertex_rules"].as_array().unwrap().iter().any(|r| {
        r["particles"]
            .as_array()
            .unwrap()
            .contains(&Value::from("src_X"))
    }));
    assert!(
        doc["propagators"]
            .as_array()
            .unwrap()
            .iter()
            .any(|p| p["particle"] == "X")
    );
    // every particle's kind is the one of field_kind
    let fields = m.fields();
    let rmap = &doc["extensions"]["hepkit_renorm"]["reverse_map"]["particles"];
    for p in particles {
        let f = rmap[p["name"].as_str().unwrap()]["field"].as_str().unwrap();
        let info = fields.field(f).unwrap();
        assert_eq!(p["field_kind"].as_str().unwrap(), field_kind(info), "{f}");
        assert_eq!(
            p["propagating"].as_bool().unwrap(),
            !info.is_source(),
            "{f}"
        );
    }
}

/// The synthetic order-2 store with a part of hatDelta2 on the one-leg class (gh_B,).
fn with_one_leg_part(m: &Model, store: &OrderStore) -> OrderStore {
    let one_leg = LocalFunctional::from_oracle(
        m.fields(),
        "7*hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)",
    )
    .unwrap();
    let mut out = OrderStore::new(store.model(), store.target()).unwrap();
    for e in store.entries() {
        let mut e = e.clone();
        if e.name == "hatDelta2" {
            let f = e.coefficient((0, 0));
            e.laurent.insert(
                (0, 0),
                LocalFunctional::integrate(f.density() + one_leg.density()).unwrap(),
            );
        }
        out.add(e).unwrap();
    }
    out
}

/// A test rule: records every remainder and keeps it.
struct Recorder;

impl AntighostRule for Recorder {
    fn identity(&self) -> String {
        "Recorder (test)".into()
    }

    fn images(
        &self,
        _model: &Model,
        entry: &StoreEntry,
    ) -> Result<(StoreEntry, Option<Json>), WriterError> {
        Ok((
            entry.clone(),
            Some(Json::Object(vec![("0".into(), Json::Array(vec![]))])),
        ))
    }
}

/// A wrong rule: drops a key.
struct Dropper;

impl AntighostRule for Dropper {
    fn identity(&self) -> String {
        "Dropper (test)".into()
    }

    fn images(
        &self,
        _model: &Model,
        entry: &StoreEntry,
    ) -> Result<(StoreEntry, Option<Json>), WriterError> {
        let mut e = entry.clone();
        let first = *e.laurent.keys().next().unwrap();
        e.laurent.remove(&first);
        Ok((e, None))
    }
}

#[test]
#[ignore = "over 60 s: writes the order-2 insertion model twice"]
fn the_antighost_hook_is_applied_to_the_remainders_of_an_insertion_model() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = model("sm_one_family");
    let store = order_two_store(&m);
    let mut o = frozen(&m);
    o.antighost = Some(Arc::new(Recorder));
    let doc = to_value(&insertion_model(&m, &store, &o).unwrap().document);
    let images = &doc["extensions"]["hepkit_renorm"]["insertion_model"]["antighost_images"];
    assert_eq!(
        images.as_object().unwrap().keys().collect::<Vec<_>>(),
        ["E2", "hatDelta2"]
    );
    // the physical model never calls it
    let phys = to_value(&write_model(&m, &store, &o).unwrap().document);
    assert!(
        phys["extensions"]["hepkit_renorm"]
            .get("insertion_model")
            .is_none()
    );
    // a rule that changes the keys of an entry is refused by name
    o.antighost = Some(Arc::new(Dropper));
    let err = insertion_model(&m, &store, &o).unwrap_err();
    assert!(err.to_string().contains("antighost rule changed"), "{err}");
}

#[test]
fn a_bstar_entry_outside_its_window_or_with_eps_is_refused() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = model("sm_one_family");
    let store = order_two_store(&m);
    // a remainder needs T > L
    let mut low = OrderStore::new("sm_one_family", 2).unwrap();
    for e in store
        .entries()
        .iter()
        .filter(|e| e.name == "S0" || e.name == "Delta1")
    {
        low.add(e.clone()).unwrap();
    }
    assert!(low.add(store.entry("E2").unwrap().clone()).is_err());
    // an operator that names an entry the store lacks
    let (toy, toy_store) = toy_w1();
    let mut o = WriterOptions::couplings(&toy);
    o.operators.push(("X".into(), Json::object()));
    let err = write_model(&toy, &toy_store, &o).unwrap_err();
    assert!(
        err.to_string().contains("not written and not in the store"),
        "{err}"
    );
}
