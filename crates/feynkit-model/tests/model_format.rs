//! What a model file may contain: its version and its keys.

use bincode::config;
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
        .map_err(|error| error.to_string())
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
    let newer = with_first_key(&model, r#""regularization":{"dimension":"d"}"#);
    for found in [0, 2, 99] {
        let key = format!(r#""schema_version":{found}"#);
        let expected = format!("unsupported model schema version {found}; expected 1");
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
        assert!(error.contains("unknown field `regularization`"), "{error}");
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
        "functions": {}, "form_factors": null, "vertex_rules": 1.5, "couplings": false
    });
    for text in [values.to_string(), other_shapes.to_string()] {
        assert!(Model::from_json(&text).is_err());
        Model::check_json_keys(&text).unwrap();
    }
    for text in ["null", "1", "{\"name\":NaN}", "{} {}", "{", ""] {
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
