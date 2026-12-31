//! What a model file may contain: its version and its keys.

use std::collections::BTreeSet;

use bincode::config;
use bincode::error::DecodeError;
use feynkit_model::Model;
use serde_json::{Value, json};

const SCALARS: &str = include_str!("fixtures/scalars_2p_3p.json");
const STANDARD_MODEL: &str = include_str!("fixtures/sm.json");

/// A model with an entry in every list of the format.
fn definition() -> Value {
    let mut definition: Value = serde_json::from_str(&Model::phi4().to_json().unwrap()).unwrap();
    definition["functions"] = json!([{"name": "twice", "arguments": ["x"], "expression": "2*x"}]);
    definition["form_factors"] = json!([{"name": "FF", "type": "real", "value": "twice(2)"}]);
    definition
}

fn with_first_key(model: &str, key: &str) -> String {
    model.replacen('{', &format!("{{{key},"), 1)
}

fn with_last_key(model: &str, key: &str) -> String {
    let (body, _) = model.rsplit_once('}').unwrap();
    format!("{body},{key}}}")
}

fn from_binary(json: &str) -> Result<Model, String> {
    let bytes = bincode::encode_to_vec(json, config::standard()).unwrap();
    bincode::decode_from_slice(&bytes, config::standard())
        .map(|(model, _)| model)
        .map_err(|error| match error {
            // The display of this error would escape the text.
            DecodeError::OtherString(text) => text,
            other => other.to_string(),
        })
}

/// The error of each route that reads the version before anything else.
fn refusals(json: &str) -> [String; 3] {
    [
        Model::from_json(json).unwrap_err().to_string(),
        from_binary(json).unwrap_err(),
        Model::check_json_keys(json).unwrap_err().to_string(),
    ]
}

fn refused_by_deserialize(json: &str) -> String {
    serde_json::from_str::<Model>(json).unwrap_err().to_string()
}

#[test]
fn another_schema_version_is_reported_before_unknown_keys() {
    let model = definition().to_string();
    let newer = with_first_key(&model, r#""later_key":{"dimension":"d"}"#);
    for found in [0, 3, 99] {
        let key = format!(r#""schema_version":{found}"#);
        let expected = format!("unsupported model schema version {found}; expected 1 or 2");
        for json in [
            with_first_key(&model, &key),
            with_last_key(&model, &key),
            with_last_key(&newer, &key),
        ] {
            for error in refusals(&json) {
                assert!(error.contains(&expected), "{error}");
                assert!(!error.contains("unknown field"), "{error}");
            }
        }
        for json in [with_first_key(&model, &key), with_last_key(&model, &key)] {
            let error = refused_by_deserialize(&json);
            assert!(error.contains(&expected), "{error}");
        }
        // Only the text readers can look ahead for the version.
        let error = refused_by_deserialize(&with_last_key(&newer, &key));
        assert!(error.contains("unknown field `later_key`"), "{error}");
    }
}

#[test]
fn malformed_and_repeated_schema_versions_are_refused() {
    let model = definition().to_string();
    for version in ["null", "1.0", "\"1\"", "-1", "4294967296", "[1]"] {
        let json = with_last_key(&model, &format!(r#""schema_version":{version}"#));
        for error in refusals(&json) {
            assert!(error.contains("expected u32"), "{version}: {error}");
        }
        assert!(refused_by_deserialize(&json).contains("expected u32"));
    }
    for versions in [[1, 1], [99, 1], [1, 99]] {
        let [first, second] = versions.map(|version| format!(r#""schema_version":{version}"#));
        let json = with_last_key(&with_first_key(&model, &first), &second);
        for error in refusals(&json) {
            assert!(error.contains("schema"), "{versions:?}: {error}");
        }
        assert!(refused_by_deserialize(&json).contains("schema"));
    }
}

#[test]
fn a_misspelled_key_is_refused_by_name_in_every_object() {
    let definition = definition();
    let mut root = definition.clone();
    root["restricton"] = json!("default");
    let mut candidates = vec![("model".to_owned(), root)];
    for (list, entries) in definition.as_object().unwrap() {
        if entries.get(0).is_some_and(Value::is_object) {
            let mut candidate = definition.clone();
            candidate[list][0]["restricton"] = json!("default");
            candidates.push((list.clone(), candidate));
        }
    }
    assert_eq!(candidates.len(), 10, "the model object and its nine lists");
    for (object, candidate) in candidates {
        let json = candidate.to_string();
        for error in refusals(&json)
            .into_iter()
            .chain([refused_by_deserialize(&json)])
        {
            assert!(
                error.contains("unknown field `restricton`"),
                "{object}: {error}"
            );
        }
    }

    // The silent case that motivates the check: the default would replace the given value.
    let mut candidate = definition.clone();
    candidate["particles"][0]["chemical_potental"] = json!("mass");
    let error = Model::from_json(&candidate.to_string())
        .unwrap_err()
        .to_string();
    assert!(
        error.contains("unknown field `chemical_potental`"),
        "{error}"
    );
}

#[test]
fn accepted_format_keys_change_neither_the_model_nor_its_output() {
    for text in [SCALARS, STANDARD_MODEL, &definition().to_string()] {
        let model = Model::from_json(text).unwrap();
        for key in [
            r#""schema_version":1"#,
            r#""raw_ufo":{"files":[{"path":"particles.py"}],"schema_version":7}"#,
            r#""raw_ufo":null"#,
            r#""raw_ufo_error":"not available""#,
            r#""raw_ufo_error":null"#,
        ] {
            for json in [with_first_key(text, key), with_last_key(text, key)] {
                Model::check_json_keys(&json).unwrap();
                let read = Model::from_json(&json).unwrap();
                assert_eq!(read.to_json().unwrap(), model.to_json().unwrap(), "{key}");
                assert_eq!(read.fingerprint(), model.fingerprint(), "{key}");
                assert_eq!(read.structure_fingerprint(), model.structure_fingerprint());
                assert!(from_binary(&json).is_ok(), "{key}");
                assert!(serde_json::from_str::<Model>(&json).is_ok(), "{key}");
            }
        }
        for output in [model.to_json().unwrap(), model.to_json_pretty().unwrap()] {
            for key in ["schema_version", "raw_ufo", "raw_ufo_error"] {
                assert!(!output.contains(&format!("\"{key}\"")), "{key} is written");
            }
        }
    }
}

#[test]
fn the_key_check_leaves_values_to_another_reader() {
    // Values, and entries without a required key, that `from_json` refuses.
    let mut values = definition();
    values["parameters"][0]["value"] = json!("cmath.sqrt(2)");
    values["parameters"][1] = json!({"name": "g", "value": [2.5]});
    values["couplings"][0]["orders"] = json!({"QED": 1, "anything": {"at": "all"}});
    values["particles"][0]["charge"] = json!("1e-3");
    // The two spellings of this key are two names, of which another reader may use one.
    values["particles"][0]["goldstone"] = json!(true);
    values["particles"][0]["goldstoneboson"] = json!(true);
    let other_shapes = json!({
        "orders": {"QED": 1}, "parameters": [["g", 1], 2, null], "particles": "none",
        "functions": {}, "form_factors": null, "couplings": false,
        "vertex_rules": [1.5, ["V", [], [], [], [], "not an order"]]
    });
    for text in [values.to_string(), other_shapes.to_string()] {
        assert!(Model::from_json(&text).is_err());
        Model::check_json_keys(&text).unwrap();
    }
    for text in [
        "null",
        "1",
        "[]",
        "[1]",
        "[2]",
        "{\"name\":NaN}",
        "{} {}",
        "{",
        "",
    ] {
        assert!(Model::check_json_keys(text).is_err(), "{text}");
    }
}

#[test]
fn the_key_check_reads_keys_as_they_are_written() {
    let model = definition().to_string();
    let escaped = model.replacen(r#""particles""#, r#""p\u0061rticles""#, 1);
    assert_ne!(escaped, model);
    Model::check_json_keys(&escaped).unwrap();

    for (text, expected) in [
        (
            escaped.replacen(r#""pdg_code""#, r#""pdg\u005fcod""#, 1),
            "unknown field `pdg_cod`",
        ),
        (
            with_first_key(&model, r#""particles":[]"#),
            "duplicate field `particles`",
        ),
        (
            model.replacen(r#""pdg_code""#, r#""pdg_code":7,"pdg_code""#, 1),
            "duplicate field `pdg_code`",
        ),
    ] {
        for error in [
            Model::check_json_keys(&text).unwrap_err().to_string(),
            Model::from_json(&text).unwrap_err().to_string(),
        ] {
            assert!(error.contains(expected), "{expected}: {error}");
        }
    }
}

#[test]
fn a_key_of_version_2_is_refused_in_version_1_by_the_version_it_needs() {
    let model = definition();
    let expected = r#"the key `grassmann_order` needs "schema_version": 2"#;
    for value in [json!([]), json!([0, 1]), Value::Null] {
        let mut candidate = model.clone();
        candidate["vertex_rules"][0]["grassmann_order"] = value.clone();
        let json = candidate.to_string();
        let version = r#""schema_version":1"#;
        for json in [
            json.clone(),
            with_first_key(&json, version),
            with_last_key(&json, version),
        ] {
            for error in refusals(&json)
                .into_iter()
                .chain([refused_by_deserialize(&json)])
            {
                assert!(error.contains(expected), "{value}: {error}");
            }
        }
    }

    // An array is found beside an object in the same list.
    let mut mixed = model.clone();
    let mut rule = model["vertex_rules"][0].clone();
    rule["grassmann_order"] = json!([]);
    let rules = mixed["vertex_rules"].as_array_mut().unwrap();
    rules.insert(0, as_array(&rule, &RULE_KEYS));
    let json = mixed.to_string();
    for error in refusals(&json)
        .into_iter()
        .chain([refused_by_deserialize(&json)])
    {
        assert!(error.contains(expected), "{error}");
    }

    // The typed reader would refuse this value. The check comes first.
    let mut candidate = model;
    candidate["vertex_rules"][0]["grassmann_order"] = json!("first");
    for error in refusals(&candidate.to_string()) {
        assert!(error.contains(expected), "{error}");
    }
}

#[test]
fn an_unknown_key_is_answered_with_the_keys_of_the_version() {
    let mut candidate = definition();
    candidate["vertex_rules"][0]["grassman_order"] = json!([]);
    for (version, offered) in [(1, false), (2, true)] {
        candidate["schema_version"] = json!(version);
        for error in refusals(&candidate.to_string()) {
            assert!(error.contains("unknown field `grassman_order`"), "{error}");
            assert!(error.contains("`couplings`"), "{error}");
            assert_eq!(error.contains("`grassmann_order`"), offered, "{error}");
        }
    }
}

#[test]
fn a_model_keeps_version_2_and_writes_it_as_the_first_key() {
    let version = r#""schema_version":2"#;
    let model = definition().to_string();
    let expected = with_first_key(
        &Model::from_json(&model).unwrap().to_json().unwrap(),
        version,
    );
    for json in [
        with_first_key(&model, version),
        with_last_key(&model, version),
    ] {
        assert_eq!(Model::check_json_keys(&json).unwrap(), 2);
        for read in [
            Model::from_json(&json).unwrap(),
            from_binary(&json).unwrap(),
            serde_json::from_str(&json).unwrap(),
        ] {
            // No key of version 2 is in use, and the version still stays.
            assert_eq!(read.schema_version(), 2);
            assert_eq!(read.to_json().unwrap(), expected);
            assert!((read.to_json_pretty().unwrap()).starts_with("{\n  \"schema_version\": 2,\n"),);
            let bytes = bincode::encode_to_vec(&read, config::standard()).unwrap();
            let (restored, _): (Model, usize) =
                bincode::decode_from_slice(&bytes, config::standard()).unwrap();
            assert_eq!(restored.to_json().unwrap(), expected);
            assert_eq!(restored.fingerprint(), read.fingerprint());
        }
    }
    assert_eq!(Model::from_json(&model).unwrap().schema_version(), 1);
    assert_eq!(Model::check_json_keys(&model).unwrap(), 1);
}

/// The keys of a model and of its entries, in the order of their definitions. An alias has no
/// position.
const MODEL_KEYS: [&str; 16] = [
    "name",
    "restriction",
    "covariant_cut_multiplets",
    "orders",
    "parameters",
    "particles",
    "propagators",
    "lorentz_structures",
    "couplings",
    "vertex_rules",
    "functions",
    "form_factors",
    "schema_version",
    "raw_ufo",
    "raw_ufo_error",
    "regularization",
];
const ENTRY_KEYS: [(&str, &[&str]); 9] = [
    ("orders", &["name", "expansion_order", "hierarchy", "kind"]),
    (
        "parameters",
        &[
            "name",
            "texname",
            "typstname",
            "mathmlname",
            "lhablock",
            "lhacode",
            "nature",
            "parameter_type",
            "value",
            "expression",
        ],
    ),
    (
        "particles",
        &[
            "pdg_code",
            "name",
            "antiname",
            "spin",
            "color",
            "mass",
            "width",
            "chemical_potential",
            "texname",
            "antitexname",
            "typstname",
            "antitypstname",
            "charge",
            "ghost_number",
            "lepton_number",
            "y_charge",
            "y_charge_right",
            "propagating",
            "goldstoneboson",
            "propagator",
        ],
    ),
    (
        "propagators",
        &["name", "particle", "numerator", "denominator"],
    ),
    ("lorentz_structures", &["name", "spins", "structure"]),
    (
        "couplings",
        &["name", "expression", "orders", "value", "laurent"],
    ),
    ("vertex_rules", &RULE_KEYS),
    ("functions", &["name", "arguments", "expression"]),
    ("form_factors", &["name", "type", "value"]),
];
const RULE_KEYS: [&str; 8] = [
    "name",
    "particles",
    "color_structures",
    "lorentz_structures",
    "couplings",
    "grassmann_order",
    "role",
    "loop_order",
];

/// `object` as an array of its values, which ends with the last key that it has.
fn as_array(object: &Value, keys: &[&str]) -> Value {
    let end = keys.iter().rposition(|key| object.get(key).is_some());
    let values = keys[..=end.unwrap()].iter().map(|key| match *key {
        "covariant_cut_multiplets" => json!({}),
        key => object[key].clone(),
    });
    values.collect()
}

/// serde reads an object of the format also from an array, in which a key is a position.
#[test]
fn a_later_key_is_found_by_its_name_and_by_its_position() {
    let sm = Model::standard_model();
    let qed = sm.qed_sector([sm.particle_id("e-").unwrap()]).unwrap();
    let mut definition: Value = serde_json::from_str(&qed.to_json().unwrap()).unwrap();
    let particles = &definition["vertex_rules"][0]["particles"];
    assert_eq!(*particles, json!(["e+", "e-", "a"]));
    let needs_version_2 = r#"the key `grassmann_order` needs "schema_version": 2"#;
    let missing = "`grassmann_order` must state the order";
    let wrong = "must name each of its anticommuting legs once";
    let orders = [
        (None, Ok(1), Err(missing)),
        (Some(json!([1, 0])), Err(needs_version_2), Ok(-1)),
        (Some(json!([7, 7])), Err(needs_version_2), Err(wrong)),
        (Some(Value::Null), Err(needs_version_2), Err(missing)),
    ];
    let mut failures = Vec::new();
    for version in [None, Some(1), Some(2)] {
        if let Some(version) = version {
            definition["schema_version"] = json!(version);
        }
        for (order, in_version_1, in_version_2) in &orders {
            let mut named = definition.clone();
            if let Some(order) = order {
                named["vertex_rules"][0]["grassmann_order"] = order.clone();
            }
            let mut rule = named.clone();
            rule["vertex_rules"][0] = as_array(&named["vertex_rules"][0], &RULE_KEYS);
            let (loaded, checked) = match version {
                Some(2) => (*in_version_2, Ok(2)),
                // In version 1 the presence of the key decides, for every route.
                _ => (*in_version_1, in_version_1.map(|_| 1)),
            };
            let mut written = BTreeSet::new();
            let mut sign = |model: Model| {
                written.insert(model.to_json().unwrap());
                model.vertex_rules()[0].coupling_sign(&model).unwrap()
            };
            for (arrays, json) in [
                ("none", named.to_string()),
                ("rule", rule.to_string()),
                ("model", as_array(&named, &MODEL_KEYS).to_string()),
                ("model and rule", as_array(&rule, &MODEL_KEYS).to_string()),
            ] {
                for (route, found, expected) in [
                    (
                        "from_json",
                        (Model::from_json(&json).map(&mut sign)).map_err(|error| error.to_string()),
                        loaded,
                    ),
                    ("binary form", from_binary(&json).map(&mut sign), loaded),
                    (
                        "Deserialize",
                        (serde_json::from_str(&json).map(&mut sign))
                            .map_err(|error| error.to_string()),
                        loaded,
                    ),
                    (
                        "check_json_keys",
                        (Model::check_json_keys(&json).map(i64::from))
                            .map_err(|error| error.to_string()),
                        checked,
                    ),
                ] {
                    let agree = match (&found, expected) {
                        (Ok(found), Ok(expected)) => *found == expected,
                        (Err(found), Err(expected)) => found.contains(expected),
                        _ => false,
                    };
                    if !agree {
                        failures.push(format!(
                            "{route}, version {version:?}, order {order:?}, arrays: {arrays}: {found:?}"
                        ));
                    }
                }
            }
            if written.len() > 1 {
                failures.push(format!("version {version:?}, order {order:?}: {written:?}"));
            }
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

/// The keys of a counterterm, in the same ways to write them.
#[test]
fn the_keys_of_a_counterterm_are_found_by_name_and_by_position() {
    let mut definition = definition();
    let mut coupling = definition["couplings"][0].clone();
    coupling["name"] = json!("GC_CT");
    let orders = coupling["orders"].as_array_mut().unwrap();
    orders.push(json!(["CT", 1]));
    let mut rule = definition["vertex_rules"][0].clone();
    rule["name"] = json!("V_CT");
    rule["couplings"] = json!([["GC_CT"]]);
    let order = json!({"name": "CT", "expansion_order": 99, "hierarchy": 1});
    for (list, entry) in [
        ("orders", order),
        ("couplings", coupling),
        ("vertex_rules", rule),
    ] {
        let entries = definition[list].as_array_mut().unwrap();
        assert_eq!(entries.len(), 1, "{list}");
        entries.push(entry);
    }
    // By names, with the order and the rule as arrays, the model as an array, and both.
    let written = |file: &Value| {
        let mut arrays = file.clone();
        for (list, keys) in ENTRY_KEYS {
            if ["orders", "vertex_rules"].contains(&list) {
                arrays[list][1] = as_array(&file[list][1], keys);
            }
        }
        let models = [file, &arrays].map(|file| as_array(file, &MODEL_KEYS).to_string());
        let [names, both] = models;
        [
            (false, file.to_string()),
            (true, arrays.to_string()),
            (false, names),
            (true, both),
        ]
    };
    let keys = [
        ("orders", "kind", json!("loop_counterterm")),
        ("vertex_rules", "role", json!("ct_finite")),
        ("vertex_rules", "loop_order", json!(1)),
    ];
    for (list, key, value) in keys.clone() {
        for value in [value, Value::Null] {
            let mut file = definition.clone();
            file[list][1][key] = value;
            for (arrays, json) in written(&file) {
                // An array has a value for every key before the last one.
                let first = if arrays && list == "vertex_rules" {
                    "grassmann_order"
                } else {
                    key
                };
                let expected = format!(r#"the key `{first}` needs "schema_version": 2"#);
                for error in refusals(&json)
                    .into_iter()
                    .chain([refused_by_deserialize(&json)])
                {
                    assert!(error.contains(&expected), "{key}: {error}");
                }
            }
        }
    }

    definition["schema_version"] = json!(2);
    for (list, key, value) in keys {
        definition[list][1][key] = value;
    }
    let expected = Model::from_json(&definition.to_string()).unwrap();
    assert_eq!(expected.vertex_rules()[1].loop_order, 1);
    assert!(expected.loop_counterterm_order().is_some());
    for (_, json) in written(&definition) {
        assert_eq!(Model::check_json_keys(&json).unwrap(), 2);
        for read in [
            Model::from_json(&json).unwrap(),
            from_binary(&json).unwrap(),
            serde_json::from_str(&json).unwrap(),
        ] {
            assert_eq!(read.to_json().unwrap(), expected.to_json().unwrap());
        }
    }
}

/// The keys of the regulator, in the same ways to write them. Their values are objects of the
/// format too, with keys of their own.
#[test]
fn the_keys_of_the_regulator_are_found_by_name_and_by_position() {
    let mut definition = definition();
    let mut pole = definition["couplings"][0].clone();
    (pole["name"], pole["value"]) = (json!("GC_POLE"), Value::Null);
    let terms = json!({"-1": "-1𝑖*lam^2"});
    definition["couplings"].as_array_mut().unwrap().push(pole);
    // By names, with the coupling as an array, the model as an array, and both.
    let written = |file: &Value| {
        let mut arrays = file.clone();
        let (_, keys) = (ENTRY_KEYS.iter())
            .find(|(list, _)| *list == "couplings")
            .unwrap();
        arrays["couplings"][1] = as_array(&file["couplings"][1], keys);
        [file.clone(), arrays]
            .map(|file| [file.to_string(), as_array(&file, &MODEL_KEYS).to_string()])
            .concat()
    };
    let laurent = json!({"variable": "eps", "terms": terms});
    let regularization = json!({"scheme": "BMHV", "epsilon": "eps"});
    definition["schema_version"] = json!(1);
    for (key, value) in [
        ("laurent", laurent.clone()),
        ("laurent", Value::Null),
        ("regularization", regularization.clone()),
        ("regularization", Value::Null),
    ] {
        let mut file = definition.clone();
        if key == "laurent" {
            file["couplings"][1][key] = value;
        } else {
            file[key] = value;
        }
        let expected = format!(r#"the key `{key}` needs "schema_version": 2"#);
        for json in written(&file) {
            for error in refusals(&json)
                .into_iter()
                .chain([refused_by_deserialize(&json)])
            {
                assert!(error.contains(&expected), "{key}: {error}");
            }
        }
    }

    definition["schema_version"] = json!(2);
    definition["couplings"][1]["expression"] = json!("-1𝑖*lam^2/eps");
    let mut expected = None;
    for (laurent, regularization) in [
        (laurent, regularization),
        (json!(["eps", terms]), json!(["BMHV", "eps"])),
    ] {
        definition["couplings"][1]["laurent"] = laurent;
        definition["regularization"] = regularization;
        for json in written(&definition) {
            assert_eq!(Model::check_json_keys(&json).unwrap(), 2);
            for read in [
                Model::from_json(&json).unwrap(),
                from_binary(&json).unwrap(),
                serde_json::from_str(&json).unwrap(),
            ] {
                assert!(read.couplings()[1].depends_on_regulator());
                let text = read.to_json().unwrap();
                assert_eq!(text, *expected.get_or_insert(text.clone()));
            }
        }
    }
}

#[test]
fn a_version_1_file_may_write_every_entry_as_an_array() {
    let mut definition = definition();
    let expected = Model::from_json(&definition.to_string()).unwrap();
    for (list, keys) in ENTRY_KEYS {
        let entries = definition[list].as_array_mut().unwrap();
        assert!(!entries.is_empty(), "{list}");
        for entry in entries {
            *entry = as_array(entry, keys);
        }
    }
    for json in [
        definition.to_string(),
        as_array(&definition, &MODEL_KEYS).to_string(),
    ] {
        assert_eq!(Model::check_json_keys(&json).unwrap(), 1);
        for read in [
            Model::from_json(&json).unwrap(),
            from_binary(&json).unwrap(),
            serde_json::from_str(&json).unwrap(),
        ] {
            assert_eq!(read.to_json().unwrap(), expected.to_json().unwrap());
        }
    }
}

/// `Bar` and `Hat` have no meaning in a model file. Without this check, `Gamma(-1,1,2)*Metric(Bar(-1),3)`
/// is read as a chain through an index that has the name `Bar(-1)`.
#[test]
fn a_split_index_is_refused_in_every_version() {
    let definition: Value = serde_json::from_str(STANDARD_MODEL).unwrap();
    let position = |list: &str, name: &str| {
        let mut entries = definition[list].as_array().unwrap().iter();
        entries.position(|entry| entry["name"] == name).unwrap()
    };
    let structure = position("lorentz_structures", "FFV1");
    let rule = position("vertex_rules", "V_98");
    let changed = |list: &str, index: usize, key: &str, text: Value| {
        let mut changed = definition.clone();
        changed[list][index][key] = text;
        changed
    };
    let photon = (definition["propagators"].as_array().unwrap().iter())
        .position(|propagator| propagator["particle"] == "a")
        .unwrap();
    let propagator = &definition["propagators"][photon]["name"];
    let propagator = format!("propagator '{}'", propagator.as_str().unwrap());
    let structure = ("lorentz_structures", structure, "structure");
    let cases = [
        (structure, "Gamma(?(3),1,2)", "Lorentz structure 'FFV1'"),
        (
            structure,
            "2*Gamma(-1,1,2)*(Metric(-1,3)+Metric(?(-1),idx(1,3)))",
            "Lorentz structure 'FFV1'",
        ),
        (
            ("propagators", photon, "numerator"),
            "-1𝑖*Metric(?(1),?(2))",
            &propagator,
        ),
        (
            ("propagators", photon, "denominator"),
            "P(?(-1))**2",
            &propagator,
        ),
        (
            ("vertex_rules", rule, "color_structures"),
            "?(1)",
            "vertex rule 'V_98'",
        ),
    ];
    for function in ["Bar", "Hat"] {
        for ((list, index, key), text, place) in cases {
            let text = text.replace('?', function);
            let text = if key == "color_structures" {
                json!([text])
            } else {
                json!(text)
            };
            let candidate = changed(list, index, key, text);
            let json = candidate.to_string();
            for error in [
                Model::from_json(&json).unwrap_err().to_string(),
                from_binary(&json).unwrap_err(),
                refused_by_deserialize(&json),
            ] {
                let expected = format!("{place} contains `{function}(...)`");
                assert!(error.contains(&expected), "{error}");
            }
            // The file may declare the function, or a form factor, itself.
            for (list, entry) in [
                (
                    "functions",
                    json!({"name": function, "arguments": ["x"], "expression": "x"}),
                ),
                (
                    "form_factors",
                    json!({"name": function, "type": "real", "value": "1"}),
                ),
            ] {
                let mut declared = candidate.clone();
                declared[list] = json!([entry]);
                Model::from_json(&declared.to_string()).unwrap();
            }
        }
    }
    // Only a call of exactly these two names is meant.
    for text in ["EpsilonBar(1,2,3)", "Bar*Identity(1,2)", "other::Bar(1)"] {
        let model = changed("vertex_rules", rule, "color_structures", json!([text]));
        Model::from_json(&model.to_string()).unwrap();
    }
    // A model with version 2 obeys the same rule.
    let mut model = json!({"schema_version": 2});
    let scalar: Value = serde_json::from_str(SCALARS).unwrap();
    (model.as_object_mut().unwrap()).extend(scalar.as_object().unwrap().clone());
    Model::from_json(&model.to_string()).unwrap();
    model["lorentz_structures"][0]["structure"] = json!("Bar(1)");
    let error = Model::from_json(&model.to_string())
        .unwrap_err()
        .to_string();
    assert!(error.contains("contains `Bar(...)`"), "{error}");
}
