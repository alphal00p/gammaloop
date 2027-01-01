//! Grouping finds the functions and form factors of a model by their symbols.

use std::sync::Arc;

use feynkit_generator::{
    GenerationType, GraphGroupingOptions, Grouping, NumeratorOptions, Request, Run,
};
use feynkit_model::Model;
use serde_json::{Value, json};

/// How many groups phi phi > phi phi has, if a second scalar couples with the factor `call`.
fn groups(list: &str, entry: Value, call: &str) -> usize {
    let mut file: Value = serde_json::from_str(&Model::phi3().to_json().unwrap()).unwrap();
    file[list].as_array_mut().unwrap().push(entry);
    let changes = [
        (
            "particles",
            json!({"pdg_code": 35, "name": "chi", "antiname": "chi"}),
        ),
        (
            "propagators",
            json!({"name": "chi_prop", "particle": "chi"}),
        ),
        (
            "lorentz_structures",
            json!({"name": "OTHER", "structure": call}),
        ),
        ("couplings", json!({"name": "OTHER_COUPLING"})),
        (
            "vertex_rules",
            json!({
                "name": "V_OTHER", "particles": ["phi", "phi", "chi"],
                "lorentz_structures": ["OTHER"], "couplings": [["OTHER_COUPLING"]]
            }),
        ),
    ];
    for (list, change) in changes {
        let mut entry = file[list][0].clone();
        entry
            .as_object_mut()
            .unwrap()
            .extend(change.as_object().unwrap().clone());
        if list == "particles" && !entry["propagator"].is_null() {
            entry["propagator"] = json!("chi_prop");
        }
        file[list].as_array_mut().unwrap().push(entry);
    }
    let model = Arc::new(Model::from_json(&file.to_string()).unwrap());
    let request = "phi phi > phi phi [{0}]";
    let request = Request::parse(&model, GenerationType::Amplitude, request, None).unwrap();
    let run = Run::default().threads(1);
    let set = request.generate(model, &run).unwrap();
    let built = set.build(&NumeratorOptions::default(), &run).unwrap();
    assert_eq!(built.iter().count(), 6);
    let grouping = Grouping::UpToScalar(GraphGroupingOptions::default());
    built.group(&grouping, &run).unwrap().groups().len()
}

#[test]
fn a_name_with_its_namespace_is_a_scalar_of_the_model() {
    for name in ["twice", "UFO::twice"] {
        let function = json!({"name": name, "arguments": ["z"], "expression": "2*z"});
        assert_eq!(groups("functions", function, "twice(mass)"), 3, "{name}");
    }
    for name in ["F2", "UFO::F2"] {
        let form_factor = json!({"name": name, "type": "real", "value": "2"});
        assert_eq!(groups("form_factors", form_factor, "F2"), 3, "{name}");
    }
}
