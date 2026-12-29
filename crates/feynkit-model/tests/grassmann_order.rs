//! `grassmann_order`: the order of the anticommuting legs for which a vertex rule states its
//! coefficient.

use feynkit_model::{Model, ModelError, ModelValidationError, ParameterCard};
use serde_json::{Value, json};
use symbolica::atom::{Atom, AtomCore};

/// An electron, a self-conjugate fermion, a ghost and two bosons. The rules have from zero to
/// four anticommuting legs. The file has version 1.
fn definition() -> Value {
    let particle = |pdg: i64, name: &str, antiname: &str, spin: i64, charge: i64, ghost: i64| {
        json!({
            "pdg_code": pdg, "name": name, "antiname": antiname, "spin": spin, "color": 1,
            "mass": "ZERO", "width": "ZERO", "texname": name, "antitexname": antiname,
            "charge": charge, "ghost_number": ghost, "lepton_number": 0, "y_charge": 0
        })
    };
    let rule = |name: &str, particles: &[&str], lorentz: &str| {
        json!({
            "name": name, "particles": particles, "color_structures": ["1"],
            "lorentz_structures": [lorentz], "couplings": [["GC"]]
        })
    };
    json!({
        "name": "legs",
        "restriction": null,
        "orders": [{"name": "QED", "expansion_order": 99, "hierarchy": 1}],
        "parameters": [
            {"name": "ZERO", "lhablock": null, "lhacode": null, "nature": "internal",
             "parameter_type": "real", "value": [0.0, 0.0], "expression": null},
            {"name": "ee", "lhablock": "GAUGE", "lhacode": [1], "nature": "external",
             "parameter_type": "real", "value": [0.5, 0.0], "expression": null},
            {"name": "other", "lhablock": "GAUGE", "lhacode": [2], "nature": "external",
             "parameter_type": "real", "value": [0.0, 0.0], "expression": null}
        ],
        "particles": [
            particle(11, "e-", "e+", 2, -1, 0),
            particle(-11, "e+", "e-", 2, 1, 0),
            particle(12, "n", "n", 2, 0, 0),
            particle(9000001, "c", "c~", -1, 0, 1),
            particle(-9000001, "c~", "c", -1, 0, -1),
            particle(22, "a", "a", 3, 0, 0),
            particle(25, "h", "h", 1, 0, 0)
        ],
        "propagators": [],
        "lorentz_structures": [
            {"name": "FFV", "spins": [2, 2, 3], "structure": "Gamma(idx(1,3),idx(1,1),idx(1,2))"},
            {"name": "VFF", "spins": [3, 2, 2], "structure": "Gamma(idx(1,1),idx(1,3),idx(1,2))"},
            {"name": "UUV", "spins": [-1, -1, 3], "structure": "P(3,1)"},
            {"name": "FFFF", "spins": [2, 2, 2, 2], "structure": "Identity(1,2)*Identity(3,4)"},
            {"name": "FFF", "spins": [2, 2, 2], "structure": "Identity(1,2)"},
            {"name": "FS", "spins": [2, 1], "structure": "1"},
            {"name": "SSS", "spins": [1, 1, 1], "structure": "1"}
        ],
        "couplings": [
            {"name": "GC", "expression": "-1𝑖*ee", "orders": [["QED", 1]], "value": [0.0, -0.5]}
        ],
        "vertex_rules": [
            rule("PAIR", &["e+", "e-", "a"], "FFV"),
            rule("SWAPPED", &["a", "e-", "e+"], "VFF"),
            rule("GHOSTS", &["c", "c~", "a"], "UUV"),
            rule("MIXED", &["e-", "n", "a"], "FFV"),
            rule("SAME", &["e-", "e-", "a"], "FFV"),
            rule("NEUTRAL", &["n", "n", "a"], "FFV"),
            rule("THREE", &["e-", "n", "e+"], "FFF"),
            rule("FOUR", &["e+", "e-", "e+", "e-"], "FFFF"),
            rule("ONE", &["n", "h"], "FS"),
            rule("NONE", &["h", "h", "h"], "SSS")
        ]
    })
}

/// The orders that version 1 reads, where it reads one, and some order for the other rules.
const ORDERS: [(&str, &[usize]); 8] = [
    ("PAIR", &[0, 1]),
    ("SWAPPED", &[2, 1]),
    ("GHOSTS", &[1, 0]),
    ("MIXED", &[1, 0]),
    ("SAME", &[0, 1]),
    ("NEUTRAL", &[1, 0]),
    ("THREE", &[2, 1, 0]),
    ("FOUR", &[0, 1, 2, 3]),
];

fn rule_of<'a>(definition: &'a mut Value, name: &str) -> &'a mut Value {
    (definition["vertex_rules"]
        .as_array_mut()
        .unwrap()
        .iter_mut())
    .find(|rule| rule["name"] == name)
    .unwrap()
}

fn version_2() -> Value {
    let mut definition = definition();
    definition["schema_version"] = json!(2);
    for (rule, order) in ORDERS {
        rule_of(&mut definition, rule)["grassmann_order"] = json!(order);
    }
    definition
}

fn read(definition: &Value) -> Result<Model, ModelError> {
    Model::from_json(&definition.to_string())
}

/// The factor of `rule` in version 2 if its coefficient is stated for `order`.
fn sign(rule: &str, order: &[usize]) -> i64 {
    let mut definition = version_2();
    rule_of(&mut definition, rule)["grassmann_order"] = json!(order);
    let model = read(&definition).unwrap();
    let rule = model.vertex_rule(rule).unwrap();
    rule.coupling_sign(&model).unwrap()
}

#[test]
fn version_2_needs_an_order_for_two_or_more_anticommuting_legs() {
    let mut definition = definition();
    definition["schema_version"] = json!(2);
    let error = read(&definition).unwrap_err();
    let expected = [
        ("PAIR", Some(vec![0, 1])),
        ("SWAPPED", Some(vec![2, 1])),
        ("GHOSTS", Some(vec![1, 0])),
        ("MIXED", Some(vec![1, 0])),
        ("SAME", None),
        ("NEUTRAL", None),
        ("THREE", Some(vec![2, 1, 0])),
        ("FOUR", None),
    ]
    .map(|(rule, order)| (rule.to_owned(), order));
    assert!(
        matches!(
            &error,
            ModelError::Validation(ModelValidationError::MissingGrassmannOrders { rules })
                if *rules == expected
        ),
        "{error:?}"
    );
    let error = error.to_string();
    for part in [
        "`grassmann_order` must state",
        "'SWAPPED' (version 1 reads [2, 1])",
        "'FOUR' (version 1 has no order for it)",
    ] {
        assert!(error.contains(part), "{error}");
    }

    // Only the rules that lack it are listed, and `null` states no order.
    let mut definition = version_2();
    rule_of(&mut definition, "GHOSTS")["grassmann_order"] = Value::Null;
    let error = read(&definition).unwrap_err();
    assert!(
        matches!(
            &error,
            ModelError::Validation(ModelValidationError::MissingGrassmannOrders { rules })
                if rules == &[("GHOSTS".to_owned(), Some(vec![1, 0]))]
        ),
        "{error:?}"
    );

    // With fewer legs it may be left out or stated.
    let mut definition = version_2();
    for (rule, order) in [("ONE", json!([0])), ("NONE", json!([]))] {
        assert!(read(&definition).is_ok());
        rule_of(&mut definition, rule)["grassmann_order"] = Value::Null;
        assert!(read(&definition).is_ok());
        rule_of(&mut definition, rule)["grassmann_order"] = order;
        assert!(read(&definition).is_ok());
    }
}

#[test]
fn an_order_names_every_anticommuting_leg_once() {
    for (rule, order, legs) in [
        ("PAIR", vec![], vec![0, 1]),
        ("PAIR", vec![0], vec![0, 1]),
        ("PAIR", vec![0, 0], vec![0, 1]),
        ("PAIR", vec![0, 1, 1], vec![0, 1]),
        ("PAIR", vec![0, 2], vec![0, 1]),
        ("PAIR", vec![0, 1, 2], vec![0, 1]),
        ("PAIR", vec![1, 3], vec![0, 1]),
        ("SWAPPED", vec![0, 1], vec![1, 2]),
        ("FOUR", vec![0, 1, 2], vec![0, 1, 2, 3]),
        ("ONE", vec![1], vec![0]),
        ("ONE", vec![], vec![0]),
        ("NONE", vec![0], vec![]),
    ] {
        let mut definition = version_2();
        rule_of(&mut definition, rule)["grassmann_order"] = json!(order);
        let error = read(&definition).unwrap_err();
        let text = error.to_string();
        assert!(text.contains(&format!("vertex rule '{rule}'")), "{text}");
        assert!(text.contains(&format!("the positions {legs:?}")), "{text}");
        let ModelError::Validation(ModelValidationError::InvalidGrassmannOrder {
            order: found,
            legs: expected,
            ..
        }) = error
        else {
            panic!("{rule} {order:?}: {error:?}");
        };
        assert_eq!((found, expected), (order, legs));
    }
    for order in [
        json!(-1),
        json!([-1, 0]),
        json!([0.5, 1]),
        json!("01"),
        json!([["0"]]),
    ] {
        let mut definition = version_2();
        rule_of(&mut definition, "PAIR")["grassmann_order"] = order.clone();
        let error = read(&definition).unwrap_err();
        assert!(matches!(error, ModelError::Json(_)), "{order}: {error:?}");
    }
}

#[test]
fn the_factor_is_the_sign_of_the_permutation_to_the_reference_order() {
    // Version 1 states no order, and its factor is 1 for every rule.
    let model = read(&definition()).unwrap();
    for rule in model.vertex_rules() {
        assert_eq!(rule.grassmann_order, None);
        assert_eq!(rule.coupling_sign(&model).unwrap(), 1, "{}", rule.name);
    }

    // The antiparticles come first, then the self-conjugate legs, then the particles, and
    // legs of one kind in the order of `particles`.
    let version_2 = read(&version_2()).unwrap();
    for (rule, reference) in [
        ("PAIR", vec![0, 1]),
        ("SWAPPED", vec![2, 1]),
        ("GHOSTS", vec![1, 0]),
        ("MIXED", vec![1, 0]),
        ("SAME", vec![0, 1]),
        ("NEUTRAL", vec![0, 1]),
        ("THREE", vec![2, 1, 0]),
        ("FOUR", vec![0, 2, 1, 3]),
    ] {
        assert_eq!(sign(rule, &reference), 1, "{rule}");
        let found = version_2.vertex_rule(rule).unwrap();
        assert_eq!(found.reference_order(&version_2).unwrap(), reference);
        for first in 0..reference.len() {
            for second in first + 1..reference.len() {
                let mut order = reference.clone();
                order.swap(first, second);
                assert_eq!(sign(rule, &order), -1, "{rule} {order:?}");
                // A second exchange restores the sign.
                order.swap(0, 1);
                assert_eq!(sign(rule, &order), 1, "{rule} {order:?}");
            }
        }
        let mut cycled = reference;
        cycled.rotate_left(1);
        let expected = if cycled.len() == 3 { 1 } else { -1 };
        assert_eq!(sign(rule, &cycled), expected, "{rule} {cycled:?}");
    }
    assert_eq!(sign("ONE", &[0]), 1);
    assert_eq!(sign("NONE", &[]), 1);
}

#[test]
fn a_graph_sign_needs_the_order_of_the_legs_and_different_directed_fermions() {
    // MIXED, NEUTRAL, THREE and ONE have a leg of the fermion that is its own antiparticle, and
    // SAME and FOUR have two equal legs.
    let line = ["PAIR", "SWAPPED", "GHOSTS", "NONE"];
    let mut version_1 = definition();
    (version_1["lorentz_structures"].as_array_mut().unwrap())
        .push(json!({"name": "FUFU", "spins": [2, -1, 2, -1], "structure": "Identity(1,3)"}));
    (version_1["vertex_rules"].as_array_mut().unwrap()).push(json!({
        "name": "DIFFERENT", "particles": ["e+", "c~", "e-", "c"], "color_structures": ["1"],
        "lorentz_structures": ["FUFU"], "couplings": [["GC"]]
    }));
    let mut version_2 = self::version_2();
    for key in ["lorentz_structures", "vertex_rules"] {
        let added = version_1[key].as_array().unwrap().last().unwrap().clone();
        version_2[key].as_array_mut().unwrap().push(added);
    }
    rule_of(&mut version_2, "DIFFERENT")["grassmann_order"] = json!([0, 1, 2, 3]);
    // Without an order, only the line of one antiparticle and one particle has a sign.
    for (definition, expected) in [
        (version_1, line.to_vec()),
        (version_2, [&line[..], &["DIFFERENT"]].concat()),
    ] {
        let model = read(&definition).unwrap();
        let supported = (model.vertex_rules().iter())
            .filter(|rule| rule.has_graph_sign(&model).unwrap())
            .map(|rule| rule.name.as_str())
            .collect::<Vec<_>>();
        assert_eq!(supported, expected);
    }
}

/// A field that anticommutes cannot contract with one that commutes, so no graph with a line of
/// such a pair has a sign. The mirror image of a graph needs a ghost number for both members or
/// for none, and exactly one of the two ends of a beam or a line has a negative PDG code.
#[test]
fn version_2_refuses_a_pair_that_is_not_a_field_and_its_conjugate() {
    // The positions of a fermion or a boson in `particles`, the PDG codes and the ghost numbers.
    for (like, codes, ghosts, valid) in [
        ([0, 6], [9000002, -9000002], [0, 0], false),
        ([6, 0], [9000002, -9000002], [0, 0], false),
        ([6, 6], [9000002, -9000002], [0, 1], false),
        ([6, 6], [9000002, -9000002], [1, 0], false),
        ([0, 0], [9000002, -9000002], [0, 1], false),
        ([0, 0], [9000002, -9000002], [1, 0], false),
        ([6, 6], [9000002, 9000003], [1, -1], false),
        ([6, 6], [-9000002, -9000003], [1, -1], false),
        ([0, 0], [9000002, 9000003], [0, 0], false),
        ([6, 6], [9000002, 9000003], [0, 0], false),
        ([6, 6], [9000002, -9000003], [1, -1], true),
        ([6, 6], [0, -9000003], [1, -1], true),
        ([6, 6], [0, 9000003], [1, -1], false),
        ([0, 0], [-9000002, 9000002], [1, -1], true),
        ([6, 6], [9000002, -9000002], [0, 0], true),
    ] {
        let mut definition = version_2();
        for (member, (name, antiname)) in [("v", "a~"), ("a~", "v")].into_iter().enumerate() {
            let mut particle = definition["particles"][like[member]].clone();
            particle["pdg_code"] = json!(codes[member]);
            particle["name"] = json!(name);
            particle["antiname"] = json!(antiname);
            particle["ghost_number"] = json!(ghosts[member]);
            (definition["particles"].as_array_mut().unwrap()).push(particle);
        }
        let result = read(&definition);
        assert_eq!(result.is_ok(), valid, "{like:?}, {codes:?}, {ghosts:?}");
        if let Err(error) = result {
            let error = error.to_string();
            for part in ["'v'", "'a~'", "version 2", "antiparticle"] {
                assert!(error.contains(part), "{part}: {error}");
            }
        }
        // A file of version 1 keeps its behaviour.
        let mut version_1 = self::definition();
        version_1["particles"] = definition["particles"].take();
        read(&version_1).unwrap();
    }
}

#[test]
fn every_rebuilt_model_keeps_version_and_orders() {
    let definition = version_2();
    let model = read(&definition).unwrap();
    let mut simplified = model.clone();
    simplified.simplify_zero_values().unwrap();
    let mut carded = model.clone();
    let card = model.default_parameter_card().unwrap();
    let card = ParameterCard::from_json(&card.to_json().unwrap().replace("0.5", "0.25")).unwrap();
    carded.apply_parameter_card(&card).unwrap();
    let electron = model.particle_id("e-").unwrap();
    for (what, rebuilt) in [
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
        ("card", carded),
        ("sector", model.qed_sector([electron]).unwrap()),
        ("text", Model::from_json(&model.to_json().unwrap()).unwrap()),
    ] {
        assert_eq!(rebuilt.schema_version(), 2, "{what}");
        for rule in rebuilt.vertex_rules() {
            let kept = model.vertex_rule(&rule.name).unwrap();
            assert_eq!(rule.grassmann_order, kept.grassmann_order, "{what}");
        }
        let written: Value = serde_json::from_str(&rebuilt.to_json().unwrap()).unwrap();
        assert_eq!(written["schema_version"], 2, "{what}");
        assert_eq!(written["vertex_rules"][0]["grassmann_order"], json!([0, 1]));
    }
    assert_eq!(
        model.qed_sector([electron]).unwrap().vertex_rules().len(),
        4
    );

    // Version and order are part of the identity of a model.
    let mut other = definition.clone();
    rule_of(&mut other, "PAIR")["grassmann_order"] = json!([1, 0]);
    let version_1 = read(&self::definition()).unwrap();
    for other in [read(&other).unwrap(), version_1] {
        assert_ne!(other.fingerprint(), model.fingerprint());
        assert_ne!(other.structure_fingerprint(), model.structure_fingerprint());
    }
}

#[test]
fn the_electric_charge_does_not_depend_on_the_written_order() {
    // The rules of QED: the photon couples to ψ̄γψ with -i e Q, here for one and two leptons.
    let charge = |changes: &[(&str, Value)], negative: &[&str], version: u32| {
        let mut definition = definition();
        definition["schema_version"] = json!(version);
        let mut negated = definition["couplings"][0].clone();
        negated["name"] = json!("GC_NEGATIVE");
        negated["expression"] = json!("1𝑖*ee");
        definition["couplings"]
            .as_array_mut()
            .unwrap()
            .push(negated);
        // PAIR and SWAPPED are two electron rules with either position of the electron.
        definition["vertex_rules"]
            .as_array_mut()
            .unwrap()
            .retain(|rule| rule["name"] == "PAIR" || rule["name"] == "SWAPPED");
        for (rule, order) in changes {
            rule_of(&mut definition, rule)["grassmann_order"] = order.clone();
        }
        for rule in negative {
            rule_of(&mut definition, rule)["couplings"][0][0] = json!("GC_NEGATIVE");
        }
        let model = read(&definition).unwrap();
        (model.particle("e-").unwrap()).electric_charge(&model)
    };
    let expected = charge(&[], &[], 1).unwrap();
    assert!(!expected.is_zero());
    let written = |pair: [usize; 2], swapped: [usize; 2]| {
        [("PAIR", json!(pair)), ("SWAPPED", json!(swapped))]
    };
    for (orders, negative) in [
        (written([0, 1], [2, 1]), vec![]),
        (written([1, 0], [1, 2]), vec!["PAIR", "SWAPPED"]),
        // One rule in each writing.
        (written([1, 0], [2, 1]), vec!["PAIR"]),
        (written([0, 1], [1, 2]), vec!["SWAPPED"]),
    ] {
        let found = charge(&orders, &negative, 2).unwrap();
        assert!(
            (&found - &expected).expand().is_zero(),
            "{orders:?}: {found}"
        );
    }
    // Both rules with one coefficient, stated for two different orders, are two charges.
    assert!(matches!(
        charge(&written([1, 0], [2, 1]), &[], 2),
        Err(ModelError::InconsistentElectricCharge { .. })
    ));
    let opposite = charge(&written([1, 0], [1, 2]), &[], 2).unwrap();
    assert_eq!((opposite + expected).expand(), Atom::Zero);
}
