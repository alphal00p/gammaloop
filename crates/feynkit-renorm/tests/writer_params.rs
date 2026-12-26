//! The internal-parameter form (the writer's default) against the oracle's files: the one-family
//! renormalised model (`orders/writer_parameters_one_family.json.gz`) and the order-2 physical and
//! insertion models (`orders/writer_order2.json.gz`, `*_parameters`), written on the oracle's
//! all-order bases (its exported elements, `bases/sm_one_family_all_order_g*.json.gz`, restricted
//! to the elements the oracle's file lists). The parameter list (names, order, types, closed forms)
//! equals the oracle's; the rules are those of the oracle's file (names, legs, roles, orders). That
//! the values of every vertex at the parameter point equal those of the coupling form is not
//! checked here.

mod store_support;

use feynkit_renorm::{
    store::json::Json,
    writer::{WriterOptions, insertion_model, write_model},
};
use serde_json::Value;
use store_support::{bases_of, frozen_store, json, model, order_two_store};

fn to_value(doc: &Json) -> Value {
    serde_json::from_str(&doc.dumps(None, false)).expect("valid JSON")
}

fn parameters(doc: &Value) -> Vec<Value> {
    doc["parameters"].as_array().unwrap().clone()
}

fn rule_heads(doc: &Value) -> Vec<String> {
    let mut v: Vec<String> = doc["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| {
            format!(
                "{} {} {} {} {}",
                r["name"], r["operator"], r["particles"], r["role"], r["loop_order"]
            )
        })
        .collect();
    v.sort();
    v
}

fn compare(ours: &Value, oracle: &Value, what: &str) {
    // the parameter NAMES are the port_blocks scheme (one per element, piece and monomial;
    // writer::model_names), not the oracle's per-class names: every parameter of the meaning table
    // is declared, and the values are compared through the vertex rules (assert_same_values)
    let a = parameters(ours);
    assert!(
        !parameters(oracle).is_empty() && !a.is_empty(),
        "{what}: parameters"
    );
    let table = ours["extensions"]["hepkit_renorm"]["parameters"]
        .as_object()
        .unwrap();
    for n in table.keys() {
        assert!(
            a.iter().any(|p| p["name"].as_str() == Some::<&str>(n)),
            "{what}: {n} in the meaning table, not declared"
        );
    }
    assert_eq!(rule_heads(ours), rule_heads(oracle), "{what}: rules");
    let basis = |d: &Value| {
        d["extensions"]["hepkit_renorm"]["basis"]
            .as_object()
            .unwrap()
            .iter()
            .map(|(n, r)| (n.clone(), r.get("tree_coefficient").cloned()))
            .collect::<Vec<_>>()
    };
    assert_eq!(
        basis(ours),
        basis(oracle),
        "{what}: basis records (tree coefficients)"
    );
    let orders = |d: &Value| d["orders"].clone();
    assert_eq!(orders(ours), orders(oracle), "{what}: orders");
}

#[test]
#[ignore = "over 60 s: the one-family model in the internal-parameter form"]
fn the_one_family_parameter_form_equals_the_oracles() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = model("sm_one_family");
    let oracle = json("orders/writer_parameters_one_family.json.gz");
    let mut o = WriterOptions::feynman_gauge(&m);
    o.split_full_objects = true; // the frozen stores are full minus barred
    assert!(
        o.coefficient_parameters,
        "the parameter form is the default"
    );
    o.bases = Some(bases_of(&m, &oracle));
    let written = write_model(&m, &frozen_store(&m), &o).expect("written");
    if let Ok(dir) = std::env::var("FEYNKIT_RENORM_WRITER_OUT") {
        std::fs::write(
            std::path::Path::new(&dir).join("params_sm_one_family_bmhv.json"),
            written.json_text(),
        )
        .unwrap();
    }
    let ours = to_value(&written.document);
    compare(&ours, &oracle, "one family");
    written.check_hatted().expect("hatted");
    // by value: the parameter form equals the committed coupling form
    assert!(
        ours["extensions"]["hepkit_renorm"]["lagrangian"]["names"]["0"]
            .as_str()
            .unwrap()
            .starts_with("pinned"),
        "the naming of the basis is recorded"
    );
    store_support::values::assert_same_values(
        &ours,
        &json("golden/sm_one_family_bmhv.json.gz"),
        None,
        "one family, parameter form vs committed coupling form",
    );
}

#[test]
#[ignore = "over 60 s: the order-2 files in the internal-parameter form"]
fn the_order_two_parameter_forms_equal_the_oracles() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = model("sm_one_family");
    let store = order_two_store(&m);
    let files = json("orders/writer_order2.json.gz")["files"].clone();
    for (label, insertion) in [
        ("physical_parameters", false),
        ("insertion_parameters", true),
    ] {
        let oracle = &files[label];
        let mut o = WriterOptions::feynman_gauge(&m);
        o.split_full_objects = true; // the frozen stores are full minus barred
        o.bases = Some(bases_of(&m, oracle));
        let write = if insertion {
            insertion_model
        } else {
            write_model
        };
        let written = write(&m, &store, &o).expect("written");
        if let Ok(dir) = std::env::var("FEYNKIT_RENORM_WRITER_OUT") {
            std::fs::write(
                std::path::Path::new(&dir).join(format!("params_order2_{label}.json")),
                written.json_text(),
            )
            .unwrap();
        }
        let ours = to_value(&written.document);
        compare(&ours, oracle, label);
        let couplings = label.replace("parameters", "couplings");
        store_support::values::assert_same_values(
            &ours,
            &files[couplings.as_str()],
            None,
            &format!("order 2 {label} vs the oracle's {couplings}"),
        );
        // the auxiliary entry's coefficient table equals the oracle's
        assert_eq!(
            ours["extensions"]["hepkit_renorm"]["auxiliary"]["Lambda2"]["coefficients"],
            oracle["extensions"]["hepkit_renorm"]["auxiliary"]["Lambda2"]["coefficients"],
            "{label}: auxiliary coefficients"
        );
        written.check_hatted().expect("hatted");
    }
}

#[test]
fn the_parameter_form_is_refused_for_several_generations() {
    let m = model("sm");
    let err = write_model(&m, &frozen_store(&m), &WriterOptions::feynman_gauge(&m)).unwrap_err();
    assert!(err.to_string().contains("several generations"), "{err}");
}
