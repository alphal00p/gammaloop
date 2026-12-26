//! Plants for the input-error refusals of the new modules, each refused by its name with no earlier check refusing:
//! `m13ng_input` (M13-ng: a coupling with a negative power of `N_g`, a model with two value sets, after the admission
//! passed; a particle without its field in the reverse map, which in a run the admission's scheme refuses first,
//! `m13ng_admission`, and the groups' walker by `m13ng_input`); `ng_rules_model` (the rows' walker and the walker
//! cross-check on a model without a flavour group, a rule the model does not have; a card of a parameter the model
//! does not have).

mod m13ng_support;
mod ng_fits_support;

use feynkit_renorm::{
    m13_ng::{ADMISSION, INPUT, model_groups, walker::walker_check},
    networks::build::NetModel,
    ng_rules::{MODEL, parameter_card, walk_row},
};
use m13ng_support::*;
use serde_json::{Value, json};

/// M13-ng's refusal of a planted document, after asserting that the admission passes it.
fn m13_refusal(fx: &Fixture, d: &Value) -> (String, String) {
    let text = serde_json::to_string_pretty(d).unwrap();
    NetModel::from_text(&text).unwrap_or_else(|e| panic!("the admission refuses first: {e}"));
    match fx.m13(&text) {
        Err(e) => (e.name, e.detail),
        Ok(_) => panic!("not refused as an input: admitted"),
    }
}

#[test]
fn the_input_errors_of_m13ng_and_the_rows_walker_are_refused_by_name() {
    let fx = tagged();
    let rule = rules_of(&fx.doc, "DeltaS1", &["B", "Q", "Qbar"]).into_iter().next().expect("a B Q Qbar rule");
    // m13ng_input (1): a coupling with a negative power of N_g (the admission takes any expression)
    let mut d = fx.doc.clone();
    // (times N_g^-2: the row's cells carry N_g^0 and N_g^1, so every monomial gets a negative power)
    map_couplings(&mut d, &rule, Some(0), "inv", &|_, x| format!("({x})*(N_g)^(-2)"));
    let (n, x) = m13_refusal(&fx, &d);
    println!("negative power of N_g: {n}: {x}");
    assert_eq!(n, INPUT);
    assert!(x.contains("a power -") && x.contains("of N_g"), "{x}");
    // m13ng_input (2): a particle without its field in the reverse map
    let mut d = fx.doc.clone();
    let p = d["vertex_rules"].as_array().unwrap().iter().find(|r| r["name"] == rule.as_str()).unwrap()["particles"][1]
        .as_str()
        .unwrap()
        .to_owned();
    d.pointer_mut("/extensions/hepkit_renorm/reverse_map/particles")
        .and_then(Value::as_object_mut)
        .unwrap()
        .remove(&p);
    // ... in a run, M13-ng's admission (the scheme of `NetModel::from_text`) refuses such a file first, by its name
    let e = fx.m13(&serde_json::to_string_pretty(&d).unwrap()).map(|_| ()).expect_err("refused");
    println!("no field of {p}, the run: {}: {}", e.name, e.detail);
    assert_eq!(e.name, ADMISSION);
    assert!(e.detail.contains("not in the reverse map"), "{e}");
    // ... the groups of an admitted model whose reverse map is then lost: m13ng_input by name (no check before it)
    let mut m = NetModel::from_text(&fx.text()).unwrap();
    m.value
        .pointer_mut("/extensions/hepkit_renorm/reverse_map/particles")
        .and_then(Value::as_object_mut)
        .unwrap()
        .remove(&p);
    let e = model_groups(&m, &fx.ops(&fx.doc)).expect_err("refused");
    println!("no field of {p}, the groups: {}: {}", e.name, e.detail);
    assert_eq!(e.name, INPUT);
    assert!(e.detail.contains("no field in the reverse map"), "{e}");
    // m13ng_input (3): two value sets in the index-model block (the comparison reads exactly one)
    let mut d = fx.doc.clone();
    let vs = d.pointer_mut("/extensions/hepkit_renorm/index_model/values").and_then(Value::as_object_mut).unwrap();
    let (k, v) = vs.iter().next().map(|(k, v)| (k.clone(), v.clone())).unwrap();
    vs.insert(format!("{k}_copy"), v);
    let (n, x) = m13_refusal(&fx, &d);
    println!("two value sets: {n}: {x}");
    assert_eq!(n, INPUT);
    assert!(x.contains("value sets"), "{x}");
    // ng_rules_model: the walker on a rule the model does not have
    let m = NetModel::from_text(&fx.text()).unwrap();
    let e = walk_row(&m, "no_such_rule", 0).expect_err("refused");
    println!("no such rule: {e}");
    assert_eq!(e.name, MODEL);
    let e = walker_check(&m, &["no_such_rule".to_owned()], 3, 4).expect_err("refused");
    assert_eq!(e.name, MODEL);
    // ng_rules_model: the walker on a model without a flavour group (the accepted one-family model)
    let one = NetModel::from_text(&gz("sm1f_multiplet_exact_rank.json.gz")).unwrap();
    let r = one.vm.rule_legs.keys().find(|r| r.starts_with("DeltaS1")).unwrap().clone();
    let e = walk_row(&one, &r, 0).expect_err("refused");
    println!("no flavour group: {e}");
    assert_eq!(e.name, MODEL);
    assert!(e.detail.contains("no flavour group"), "{e}");
    let e = walker_check(&one, &[r], 3, 4).expect_err("refused");
    assert_eq!(e.name, MODEL);
    // ng_rules_model: a card of a parameter the model does not have
    let e = parameter_card(&json!({"parameters": []}), "g_s").expect_err("refused");
    assert_eq!(e.name, MODEL);
}
