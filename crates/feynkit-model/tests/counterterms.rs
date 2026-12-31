//! `role` and `loop_order` of a vertex rule, and the coupling order whose powers they are
//! compared with.

mod common;

use bincode::config;
use common::{entry, push, read, refusals};
use feynkit_model::{Model, ModelError, ModelValidationError, OrderKind, VertexRole};
use serde_json::{Value, json};

/// QED with one lepton, and four counterterms: of the electron line, of the photon line and of
/// the vertex at loop order 1, and of the vertex at loop order 2. `TWO` has two couplings.
fn definition() -> Value {
    let sm = Model::standard_model();
    let qed = sm.qed_sector([sm.particle_id("e-").unwrap()]).unwrap();
    let mut definition: Value = serde_json::from_str(&qed.to_json().unwrap()).unwrap();
    definition["schema_version"] = json!(2);
    definition["vertex_rules"][0]["name"] = json!("TREE");
    definition["vertex_rules"][0]["grassmann_order"] = json!([0, 1]);
    push(
        &mut definition,
        "orders",
        json!({"name": "CT", "expansion_order": 99, "hierarchy": 1, "kind": "loop_counterterm"}),
    );
    for (name, spins, structure) in [
        ("FF", [2, 2], "Identity(1,2)"),
        ("VV", [3, 3], "P(-1,1)*P(-1,1)*Metric(1,2) - P(1,1)*P(2,1)"),
    ] {
        let lorentz = json!({"name": name, "spins": spins, "structure": structure});
        push(&mut definition, "lorentz_structures", lorentz);
    }
    for (name, qed, ct) in [("CT_1", 2, 1), ("CT_1B", 3, 1), ("CT_2", 5, 2)] {
        let coupling = json!({
            "name": name, "expression": format!("1𝑖*ee^{qed}"), "value": null,
            "orders": [["QED", qed], ["CT", ct]]
        });
        push(&mut definition, "couplings", coupling);
    }
    let vector = definition["vertex_rules"][0]["lorentz_structures"][0].clone();
    for (name, particles, lorentz, coupling, loop_order) in [
        ("LINE", vec!["e+", "e-"], json!("FF"), "CT_1", 1),
        ("PHOTON", vec!["a", "a"], json!("VV"), "CT_1", 1),
        ("ONE", vec!["e+", "e-", "a"], vector.clone(), "CT_1B", 1),
        ("TWO", vec!["e+", "e-", "a"], vector, "CT_2", 2),
    ] {
        let mut rule = json!({
            "name": name, "particles": particles, "color_structures": ["1"],
            "lorentz_structures": [lorentz], "couplings": [[coupling]],
            "role": "ct_finite", "loop_order": loop_order
        });
        if particles[0] == "e+" {
            rule["grassmann_order"] = json!([0, 1]);
        }
        if name == "TWO" {
            rule["color_structures"] = json!(["1", "2"]);
            rule["couplings"] = json!([["CT_2"], [null]]);
        }
        push(&mut definition, "vertex_rules", rule);
    }
    definition
}

#[test]
fn a_model_states_its_counterterms() {
    let model = read(&definition()).unwrap();
    let rules: Vec<_> = (model.vertex_rules().iter())
        .map(|rule| (rule.name.as_str(), rule.role, rule.loop_order))
        .collect();
    assert_eq!(
        rules,
        [
            ("TREE", VertexRole::Tree, 0),
            ("LINE", VertexRole::CtFinite, 1),
            ("PHOTON", VertexRole::CtFinite, 1),
            ("ONE", VertexRole::CtFinite, 1),
            ("TWO", VertexRole::CtFinite, 2),
        ]
    );
    assert_eq!(model.order("QED").unwrap().kind, OrderKind::Coupling);
    assert_eq!(model.order("CT").unwrap().kind, OrderKind::LoopCounterterm);
    assert_eq!(model.loop_counterterm_order().unwrap().name, "CT");
}

#[test]
fn the_defaults_are_accepted_and_not_written() {
    let mut definition = definition();
    let expected = read(&definition).unwrap();
    let written = expected.to_json().unwrap();
    let count = |key: &str| written.matches(&format!("\"{key}\":")).count();
    assert_eq!(
        [count("role"), count("loop_order"), count("kind")],
        [4, 4, 1]
    );

    for (role, loop_order, kind) in [
        (json!("tree"), json!(0), json!("coupling")),
        (Value::Null, Value::Null, Value::Null),
    ] {
        entry(&mut definition, "vertex_rules", "TREE")["role"] = role;
        entry(&mut definition, "vertex_rules", "TREE")["loop_order"] = loop_order;
        entry(&mut definition, "orders", "QED")["kind"] = kind;
        let model = read(&definition).unwrap();
        assert_eq!(model.to_json().unwrap(), written);
        assert_eq!(model.fingerprint(), expected.fingerprint());
    }
}

#[test]
fn every_rebuilt_model_keeps_its_counterterms() {
    let mut definition = definition();
    // Two parameters that no other definition uses, one of them zero.
    for (code, name, value) in [(1, "other", 1.0), (2, "none", 0.0)] {
        let parameter = json!({
            "name": name, "lhablock": "OTHER", "lhacode": [code], "nature": "external",
            "parameter_type": "real", "value": [value, 0.0], "expression": null
        });
        push(&mut definition, "parameters", parameter);
    }
    let model = read(&definition).unwrap();
    let electron = model.particle_id("e-").unwrap();
    let mut simplified = model.clone();
    simplified.simplify_zero_values().unwrap();
    let binary = bincode::encode_to_vec(&model, config::standard()).unwrap();
    let (binary, _): (Model, usize) =
        bincode::decode_from_slice(&binary, config::standard()).unwrap();
    for (what, rebuilt) in [
        ("text", read(&definition).unwrap()),
        (
            "written",
            Model::from_json(&model.to_json().unwrap()).unwrap(),
        ),
        ("binary", binary),
        (
            "restriction",
            model.with_restriction(Some("other".into())).unwrap(),
        ),
        (
            "zero parameters",
            (model.with_zero_parameters([model.parameter_id("other").unwrap()])).unwrap(),
        ),
        (
            "massless",
            model.with_massless_particles([electron]).unwrap(),
        ),
        ("zero values", simplified),
        ("sector", model.qed_sector([electron]).unwrap()),
    ] {
        assert_eq!(rebuilt.vertex_rules().len(), 5, "{what}");
        for rule in rebuilt.vertex_rules() {
            let kept = model.vertex_rule(&rule.name).unwrap();
            assert_eq!(
                (rule.role, rule.loop_order),
                (kept.role, kept.loop_order),
                "{what}"
            );
        }
        assert_eq!(rebuilt.orders(), model.orders(), "{what}");
    }

    // The new keys are part of the identity of a model. Without them the file has the same rules,
    // couplings and powers: every rule has the role `tree`, and `CT` is an ordinary order.
    let without_keys = |file: &Value| {
        let mut file = file.clone();
        for (list, keys) in [
            ("vertex_rules", &["role", "loop_order"][..]),
            ("orders", &["kind"]),
        ] {
            for entry in file[list].as_array_mut().unwrap() {
                let entry = entry.as_object_mut().unwrap();
                entry.retain(|key, _| !keys.contains(&key.as_str()));
            }
        }
        file
    };
    let written = |model: &Model| serde_json::from_str::<Value>(&model.to_json().unwrap()).unwrap();
    // `kind` alone, in a file without counterterm rules.
    let mut trees = definition.clone();
    let rules = trees["vertex_rules"].as_array_mut().unwrap();
    rules.retain(|rule| rule["role"].is_null());
    for file in [&definition, &trees] {
        let stated = read(file).unwrap();
        let ordinary = read(&without_keys(file)).unwrap();
        assert_ne!(written(&ordinary), written(&stated));
        assert_eq!(written(&ordinary), without_keys(&written(&stated)));
        assert_ne!(ordinary.fingerprint(), stated.fingerprint());
        assert_ne!(
            ordinary.structure_fingerprint(),
            stated.structure_fingerprint()
        );
    }
}

#[test]
fn a_simplified_model_may_lose_every_counterterm() {
    let mut definition = definition();
    for coupling in definition["couplings"].as_array_mut().unwrap() {
        if coupling["name"].as_str().unwrap().starts_with("CT_") {
            coupling["value"] = json!([0.0, 0.0]);
        }
    }
    let mut model = read(&definition).unwrap();
    model.simplify_zero_values().unwrap();
    let rules: Vec<_> = (model.vertex_rules().iter())
        .map(|rule| rule.name.as_str())
        .collect();
    assert_eq!(rules, ["TREE"]);
    assert!(model.loop_counterterm_order().is_some());
}

#[test]
fn version_1_has_none_of_the_keys() {
    let sm = Model::standard_model();
    let definition: Value = serde_json::from_str(&sm.to_json().unwrap()).unwrap();
    for (list, key, values) in [
        ("vertex_rules", "role", [json!("ct_finite"), json!("tree")]),
        ("vertex_rules", "loop_order", [json!(1), json!(0)]),
        (
            "orders",
            "kind",
            [json!("loop_counterterm"), json!("coupling")],
        ),
    ] {
        for value in values.into_iter().chain([Value::Null]) {
            let mut candidate = definition.clone();
            candidate[list][0][key] = value;
            for error in refusals(&candidate) {
                let expected = format!(r#"the key `{key}` needs "schema_version": 2"#);
                assert!(
                    error.replace('\\', "").contains(&expected),
                    "{key}: {error}"
                );
            }
        }
    }
}

#[test]
fn other_words_are_refused_with_the_accepted_ones() {
    for (word, list, name, key, accepted) in [
        (
            "breaking",
            "vertex_rules",
            "ONE",
            "role",
            ["tree", "ct_finite"],
        ),
        (
            "source",
            "vertex_rules",
            "ONE",
            "role",
            ["tree", "ct_finite"],
        ),
        (
            "insertion",
            "vertex_rules",
            "ONE",
            "role",
            ["tree", "ct_finite"],
        ),
        (
            "ct_singular",
            "vertex_rules",
            "ONE",
            "role",
            ["tree", "ct_finite"],
        ),
        (
            "CT_FINITE",
            "vertex_rules",
            "ONE",
            "role",
            ["tree", "ct_finite"],
        ),
        (
            "auxiliary",
            "orders",
            "CT",
            "kind",
            ["coupling", "loop_counterterm"],
        ),
        (
            "role",
            "orders",
            "CT",
            "kind",
            ["coupling", "loop_counterterm"],
        ),
    ] {
        let mut candidate = definition();
        entry(&mut candidate, list, name)[key] = json!(word);
        for error in refusals(&candidate) {
            assert!(error.contains(word), "{error}");
            for accepted in accepted {
                assert!(error.contains(&format!("`{accepted}`")), "{error}");
            }
        }
    }
    let mut candidate = definition();
    entry(&mut candidate, "vertex_rules", "ONE")["loop_order"] = json!(-1);
    for error in refusals(&candidate) {
        assert!(error.contains("expected usize"), "{error}");
    }
}

#[test]
fn roles_loop_orders_and_powers_have_to_agree() {
    let validation = |change: &dyn Fn(&mut Value)| {
        let mut candidate = definition();
        change(&mut candidate);
        let ModelError::Validation(error) = read(&candidate).unwrap_err() else {
            panic!("another kind of error");
        };
        for text in refusals(&candidate) {
            assert!(
                text.contains(&error.to_string()) || text.contains('\\'),
                "{text}"
            );
        }
        error
    };
    fn rule<'a>(file: &'a mut Value, name: &str) -> &'a mut Value {
        entry(file, "vertex_rules", name)
    }

    // The role and the loop order of one rule.
    for (name, key, value, role, loop_order) in [
        ("TREE", "loop_order", json!(1), VertexRole::Tree, 1),
        ("TREE", "role", json!("ct_finite"), VertexRole::CtFinite, 0),
        ("ONE", "loop_order", json!(0), VertexRole::CtFinite, 0),
        ("ONE", "role", json!("tree"), VertexRole::Tree, 1),
    ] {
        let error = validation(&|file| rule(file, name)[key] = value.clone());
        assert_eq!(
            error,
            ModelValidationError::LoopOrderOfRole {
                rule: name.to_owned(),
                role,
                loop_order,
            }
        );
        let text = error.to_string();
        for part in [name, "`role`", role.as_str(), "`loop_order`"] {
            assert!(text.contains(part), "{text}");
        }
    }

    // The power of the order in every coupling, a rule of role "tree" included.
    let power =
        |rule: &str, coupling: &str, loop_order, power| ModelValidationError::CountertermPower {
            rule: rule.to_owned(),
            coupling: coupling.to_owned(),
            order: "CT".to_owned(),
            loop_order,
            power,
        };
    let error = validation(&|file| rule(file, "TWO")["loop_order"] = json!(1));
    assert_eq!(error, power("TWO", "CT_2", 1, 2));
    let text = error.to_string();
    assert_eq!(
        text,
        "vertex rule 'TWO' has `loop_order` 1, but its coupling 'CT_2' has the power 2 of the order 'CT' of kind \"loop_counterterm\""
    );
    let error = validation(&|file| rule(file, "TWO")["couplings"][1][0] = json!("CT_1B"));
    assert_eq!(error, power("TWO", "CT_1B", 2, 1));
    let error = validation(&|file| rule(file, "TREE")["couplings"][0][0] = json!("CT_1B"));
    assert_eq!(error, power("TREE", "CT_1B", 0, 1));
    let without_power = |file: &mut Value| {
        entry(file, "couplings", "CT_1")["orders"] = json!([["QED", 2]]);
    };
    assert_eq!(validation(&without_power), power("LINE", "CT_1", 1, 0));

    // A counterterm without a coupling has no power to compare.
    let error = validation(&|file| rule(file, "TWO")["couplings"][0][0] = Value::Null);
    let ModelValidationError::CountertermWithoutCoupling { rule: name, .. } = &error else {
        panic!("{error}");
    };
    assert_eq!(name, "TWO");

    // No order, or two of them, that count loops of counterterms.
    let error = validation(&|file| entry(file, "orders", "CT")["kind"] = json!("coupling"));
    let text = error.to_string();
    for part in ["'LINE'", "`loop_order` 1", "declare one", "power 1"] {
        assert!(text.contains(part), "{text}");
    }
    let error = validation(&|file| {
        entry(file, "orders", "QED")["kind"] = json!("loop_counterterm");
    });
    assert_eq!(
        error,
        ModelValidationError::SeveralLoopCountertermOrders {
            first: "QED".to_owned(),
            second: "CT".to_owned(),
        }
    );
}

/// The text of a request does not distinguish the case of an order.
#[test]
fn the_order_differs_from_the_others_by_more_than_case() {
    let with_order = |name: &str, kind: &str, first: bool| {
        let mut definition = definition();
        let order = json!({"name": name, "expansion_order": 99, "hierarchy": 1, "kind": kind});
        let list = definition["orders"].as_array_mut().unwrap();
        list.insert(if first { 0 } else { list.len() }, order);
        definition
    };
    for first in [true, false] {
        let definition = with_order("ct", "coupling", first);
        let ModelError::Validation(error) = read(&definition).unwrap_err() else {
            panic!("another kind of error");
        };
        assert_eq!(
            error,
            ModelValidationError::CountertermOrderCase {
                counterterms: "CT".to_owned(),
                other: "ct".to_owned(),
            }
        );
        for text in refusals(&definition) {
            for part in ["'CT'", "'ct'", "only in case", "text of a request"] {
                assert!(text.contains(part), "{text}");
            }
        }
        // Two other orders may differ in case, as before.
        let accepted = read(&with_order("qed", "coupling", first)).unwrap();
        assert!(accepted.order("qed").is_ok() && accepted.order("QED").is_ok());
    }
}

/// If the last of two powers counted, a tree rule could have the coupling of a counterterm.
#[test]
fn a_repeated_order_is_refused() {
    for orders in [
        json!([["CT", 1], ["CT", 0]]),
        json!([["QED", 1], ["CT", 0], ["CT", 0]]),
    ] {
        let mut candidate = definition();
        entry(&mut candidate, "vertex_rules", "TREE")["couplings"] = json!([["CT_1B"]]);
        entry(&mut candidate, "couplings", "CT_1B")["orders"] = orders;
        for error in refusals(&candidate) {
            let expected = "`orders` of coupling 'CT_1B' has the order 'CT' twice";
            assert!(error.contains(expected), "{error}");
        }
    }
    // Version 1 reads the last one.
    let mut file: Value = serde_json::from_str(&Model::phi4().to_json().unwrap()).unwrap();
    file["couplings"][0]["orders"] = json!([["SCALAR", 2], ["SCALAR", 1]]);
    let model = read(&file).unwrap();
    assert_eq!(model.couplings()[0].orders["SCALAR"], 1);
    file["schema_version"] = json!(2);
    assert!(refusals(&file)[0].contains("has the order 'SCALAR' twice"));
}

/// The message does not depend on the order in the file.
#[test]
fn the_first_unknown_order_is_named() {
    for version in [1, 2] {
        for orders in [json!([["Z", 1], ["A", 1]]), json!([["A", 1], ["Z", 1]])] {
            let mut file = serde_json::to_value(Model::phi4()).unwrap();
            file["schema_version"] = json!(version);
            file["couplings"][0]["orders"] = orders;
            for error in refusals(&file) {
                assert!(error.contains("'A'") && !error.contains("'Z'"), "{error}");
            }
        }
    }
}

/// A tree rule may state the power 0. Its orders are those of a rule that does not.
#[test]
fn a_stated_zero_is_no_power() {
    let mut stated = definition();
    let coupling = stated["vertex_rules"][0]["couplings"][0][0].clone();
    let coupling = entry(&mut stated, "couplings", coupling.as_str().unwrap());
    (coupling["orders"].as_array_mut().unwrap()).push(json!(["CT", 0]));
    let (model, plain) = (read(&stated).unwrap(), read(&definition()).unwrap());
    let orders = |model: &Model, rule: &str| {
        let rule = model.vertex_rule(rule).unwrap();
        rule.coupling_orders(model).into_iter().collect::<Vec<_>>()
    };
    assert_eq!(orders(&model, "TREE"), [("QED".to_owned(), 1)]);
    assert_eq!(orders(&model, "TREE"), orders(&plain, "TREE"));
    assert_eq!(
        orders(&model, "TWO"),
        [("CT".to_owned(), 2), ("QED".to_owned(), 5)]
    );
    // The file keeps what it states.
    let mut written: Value = serde_json::from_str(&model.to_json().unwrap()).unwrap();
    let name = stated["vertex_rules"][0]["couplings"][0][0].as_str();
    let coupling = entry(&mut written, "couplings", name.unwrap());
    assert_eq!(coupling["orders"], json!([["CT", 0], ["QED", 1]]));
    // The power 0 of another order is reported as before.
    let coupling = stated["vertex_rules"][1]["couplings"][0][0].clone();
    let coupling = entry(&mut stated, "couplings", coupling.as_str().unwrap());
    coupling["orders"] = json!([["QED", 0], ["CT", 1]]);
    assert_eq!(
        orders(&read(&stated).unwrap(), "LINE"),
        [("CT".to_owned(), 1), ("QED".to_owned(), 0)]
    );
}

#[test]
fn the_order_may_have_any_name() {
    let text = definition().to_string().replace("\"CT\"", "\"L\"");
    let model = Model::from_json(&text).unwrap();
    assert_eq!(model.loop_counterterm_order().unwrap().name, "L");
    assert_eq!(model.vertex_rule("TWO").unwrap().loop_order, 2);
}

/// `ONE` is a multiple of the minimal vertex, with another power of the charge.
#[test]
fn counterterms_do_not_define_the_electric_charge() {
    let charge = |definition: &Value| {
        let model = read(definition).unwrap();
        (model.particle("e-").unwrap()).electric_charge(&model)
    };
    let definition = definition();
    let mut tree = definition.clone();
    (tree["vertex_rules"].as_array_mut().unwrap()).truncate(1);
    let expected = charge(&tree).unwrap();
    assert_eq!(charge(&definition).unwrap(), expected);
    let mut reversed = definition.clone();
    (reversed["vertex_rules"].as_array_mut().unwrap()).reverse();
    assert_eq!(charge(&reversed).unwrap(), expected);

    // Without the tree rule there is no charge, and none is read from the counterterms.
    let mut counterterms = definition;
    (counterterms["vertex_rules"].as_array_mut().unwrap()).remove(0);
    assert!(matches!(
        charge(&counterterms),
        Err(ModelError::MissingElectricCharge { .. })
    ));
}
