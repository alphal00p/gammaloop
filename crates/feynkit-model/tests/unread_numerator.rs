//! The forms in the numerator of a propagator that the program does not read.

use feynkit_model::{Model, UnreadNumerator};
use serde_json::{Value, json};

/// QED with this numerator for the line of the electron, in the entry `e-` or only in the one of its antiparticle, and
/// with these `functions` or `form_factors`.
fn qed(numerator: &str, entry: &str, declared: &[(&str, &str)]) -> Model {
    let mut model = serde_json::to_value(Model::qed()).unwrap();
    let propagators = model["propagators"].as_array_mut().unwrap();
    propagators
        .retain(|propagator| propagator["particle"] != "e-" && propagator["particle"] != "e+");
    propagators.push(json!({
        "name": "electron_line", "particle": entry, "numerator": numerator, "denominator": "P(1)^2-Me^2"
    }));
    for particle in model["particles"].as_array_mut().unwrap() {
        particle["propagator"] = Value::Null;
    }
    model["covariant_cut_multiplets"] = json!({});
    for (list, name) in declared {
        let entry = if *list == "functions" {
            json!({"name": name, "arguments": ["x"], "expression": "2*x"})
        } else {
            json!({"name": name, "type": "real", "value": "2"})
        };
        let mut entries = model[list].as_array().cloned().unwrap_or_default();
        entries.push(entry);
        model[list] = entries.into();
    }
    Model::from_json(&model.to_string()).unwrap()
}

fn unread(model: &Model) -> Option<UnreadNumerator> {
    let electron = model.particle("e-").unwrap();
    model.unread_in_numerator(electron).unwrap()
}

#[test]
fn forms_that_are_not_read_in_the_numerator_of_a_propagator_are_named() {
    for (numerator, part) in [
        ("PSlash(2,1)+Mass(id)*Identity(2,1)", "Mass(id)"),
        ("PSlash(2,1)+Width(id)*Identity(2,1)", "Width(id)"),
        ("P(-1)*P(-1)*OverMass2(id)*Identity(2,1)", "OverMass2(id)"),
        ("Gamma(-1,2,1)*P(-1,1)", "P(-1,1)"),
        ("Gamma(-1,2,1)*P(-1,2)", "P(-1,2)"),
        ("Gamma(-1,2,1)*P(-1,idx(1,1))", "P(-1,idx(1,1))"),
        ("Gamma('mu',2,1)*P('mu',id)", "P('mu',id)"),
        ("PSlash(2,1,1)", "PSlash(2,1,1)"),
        ("PSlash(2,1,id)", "PSlash(2,1,id)"),
        ("P^2*Identity(2,1)", "P"),
        ("Slash(P)", "P"),
        ("UFO::sub::P(-1,1)*Gamma(-1,2,1)", "UFO::sub::P(-1,1)"),
    ] {
        for entry in ["e-", "e+"] {
            let found = unread(&qed(numerator, entry, &[])).expect(numerator);
            assert_eq!(found.part, part, "{numerator}");
            assert_eq!(found.propagator, "electron_line");
            assert!(found.numerator.contains(part), "{}", found.numerator);
        }
    }
}

#[test]
fn a_numerator_with_the_momentum_and_the_parameters_is_read() {
    for numerator in [
        "PSlash(2,1)+Me*Identity(2,1)",
        "Gamma(-1,2,1)*P(-1)+Me*Identity(2,1)",
        "P(1)*P(2)*P(-1)*P(-1)",
        // names of the file itself
        "(other::P+other::Mass(id)+Mass+Width)*Identity(2,1)",
    ] {
        for entry in ["e-", "e+"] {
            assert_eq!(unread(&qed(numerator, entry, &[])), None, "{numerator}");
        }
    }
    // only a line without a propagator has nothing to read
    let mut bare = serde_json::to_value(Model::qed()).unwrap();
    bare["propagators"] = json!([]);
    for particle in bare["particles"].as_array_mut().unwrap() {
        particle["propagator"] = Value::Null;
    }
    bare["covariant_cut_multiplets"] = json!({});
    assert_eq!(unread(&Model::from_json(&bare.to_string()).unwrap()), None);
}

/// A call of a function or a form factor that the model file declares is admitted and stays symbolic, also if it has a
/// name that UFO gives to the line.
#[test]
fn a_declared_function_is_read_in_the_numerator_of_a_propagator() {
    let numerator = "PSlash(2,1)+(Mass(Me)+Width(Me)+OverMass2(Me))*Identity(2,1)";
    let names = [
        ("functions", "Mass"),
        ("functions", "UFO::Width"),
        ("form_factors", "OverMass2"),
    ];
    assert_eq!(unread(&qed(numerator, "e-", &names)), None);
    for left_out in names {
        let declared = names.into_iter().filter(|name| *name != left_out);
        let found = unread(&qed(numerator, "e-", &declared.collect::<Vec<_>>())).unwrap();
        let name = left_out.1.trim_start_matches("UFO::");
        assert_eq!(found.part, format!("{name}(Me)"));
    }
}
