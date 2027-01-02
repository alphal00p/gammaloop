//! The denominator that a model file gives a line, against the one of the particle's mass ([`Model::line_form`]).

use std::path::Path;

use feynkit_model::{LineForm, Model, ParameterCard};
use serde_json::{Value, json};
use symbolica::{
    atom::{Atom, AtomCore},
    symbol,
};

/// The model `phi^4`, whose particle has the mass `mass` and the width `ZERO`, changed by `change`.
fn phi4(change: impl FnOnce(&mut Value)) -> Model {
    let mut value = serde_json::from_str(&Model::phi4().to_json().unwrap()).unwrap();
    change(&mut value);
    Model::from_json(&value.to_string()).unwrap()
}

fn with(denominator: &str) -> Model {
    phi4(|value| value["propagators"][0]["denominator"] = json!(denominator))
}

/// As [`with`], for a particle whose width is the parameter `lam`.
fn with_width(denominator: &str) -> Model {
    phi4(|value| {
        value["particles"][0]["width"] = json!("lam");
        value["propagators"][0]["denominator"] = json!(denominator);
    })
}

/// The internal `parameters`, each with its definition, in a model file, and this denominator for its particle.
fn define(file: &mut Value, parameters: &[(&str, &str)], denominator: &str) {
    for (name, expression) in parameters {
        file["parameters"].as_array_mut().unwrap().push(json!({
            "name": name, "lhablock": null, "lhacode": null, "nature": "internal",
            "parameter_type": "real", "value": null, "expression": expression,
        }));
    }
    file["propagators"][0]["denominator"] = json!(denominator);
}

fn form(model: &Model) -> LineForm {
    model.line_form(model.particle("phi").unwrap()).unwrap()
}

/// Every way to write the square of the momentum that `Propagator::has_squared_mass` names. Those with a second argument, with `Mass`
/// and `Width` and with a name in quotation marks can come from the `propagators.py` of a UFO model.
#[test]
fn every_spelling_of_the_mass_is_the_same_form() {
    for denominator in [
        "P^2-mass^2",
        "P(1)^2-mass^2",
        "P(7)*P(7)-mass^2",
        // a negative number is a contracted index
        "P(-1)*P(-1)-mass^2",
        "P(idx(1,1))^2-mass^2",
        "P(idx(1,2))*P(idx(1,2))-mass^2",
        "P(dummy(1))^2-mass^2",
        "P(dummy(1),idx(1,1))^2+-1*mass^2",
        "P(idx(1,1),idx(1,1))^2-mass^2",
        "P('mu',id)*P('mu',id)-Mass(id)*Mass(id)",
        "(P(1)-mass)*(P(1)+mass)",
        "P(1)^2-mass^2+ZERO",
        // two ways to write the same momentum
        "P*P(1)-mass^2",
        "P(1)^2-mass^2+mass*(P-P(idx(1,1)))",
        // the width of the particle is `ZERO`
        "(Mass(id))^2*-1+(P('mu',id))^2+(1𝑖)*Mass(id)*Width(id)",
    ] {
        assert_eq!(form(&with(denominator)), LineForm::Mass, "{denominator}");
    }
}

#[test]
fn a_width_is_a_form_of_its_own() {
    for denominator in [
        "P(1)^2-mass^2+1𝑖*mass*lam",
        "(Mass(id))^2*-1+(P('mu',id))^2+(1𝑖)*Mass(id)*Width(id)",
    ] {
        let form = form(&with_width(denominator));
        assert!(
            matches!(&form, LineForm::MassAndWidth { propagator, .. } if propagator == "phi_prop"),
            "{denominator}"
        );
    }
    assert_eq!(form(&with_width("P(1)^2-mass^2")), LineForm::Mass);
    for denominator in [
        "P(1)^2-mass^2-1𝑖*mass*lam",
        "P(1)^2-mass^2+1𝑖*mass^2",
        "P(1)^2-mass^2+1𝑖*mass*Width(2)",
    ] {
        assert!(
            matches!(form(&with_width(denominator)), LineForm::Other { .. }),
            "{denominator}"
        );
    }
}

/// Another power, mass, sign or factor, and a momentum that is none: with another name, with two different indices, with
/// an argument that is no index, or of another line.
#[test]
fn another_denominator_comes_with_its_text() {
    for denominator in [
        "(P(1)^2-mass^2)^2",
        "P(1)^2",
        "P(1)^2-lam^2",
        "P(1)^2+mass^2",
        "2*(P(1)^2-mass^2)",
        "P(1)-mass",
        "Q(1)^2-mass^2",
        "P(1)*P(2)-mass^2",
        "P*P(2)-mass^2",
        "P(idx(1,1))*P(idx(1,2))-mass^2",
        "P(0)^2-mass^2",
        "P(dummy(0))^2-mass^2",
        "P(idx(0,1))^2-mass^2",
        "P(1+Q)^2-mass^2",
        "P(Q)^2-mass^2",
        "P(idx(1,Q))^2-mass^2",
        "P(1,2)^2-mass^2",
        "P(mu,id)^2-mass^2",
        "P('mu',other)^2-mass^2",
        "P(1)^2-Mass(other)^2",
    ] {
        let LineForm::Other {
            propagator,
            denominator: text,
        } = form(&with(denominator))
        else {
            panic!("{denominator}");
        };
        assert_eq!(propagator, "phi_prop");
        // the text is the one of the file: read again it is the same denominator
        let again = with(&text);
        assert_eq!(
            again.propagator("phi_prop").unwrap().denominator,
            with(denominator)
                .propagator("phi_prop")
                .unwrap()
                .denominator,
            "{denominator}: {text}"
        );
    }
}

/// `Mass(1)` is a call of the function that the file declares under this name.
#[test]
fn a_declared_function_is_not_the_mass_or_the_width_of_the_particle() {
    let mass = "P(1)^2-Mass(1)^2";
    let width = "P(1)^2-mass^2+1𝑖*mass*Width(id)";
    let function = |name| json!({"name": name, "arguments": ["x"], "expression": "2*x"});
    let factor = |name| json!({"name": name, "type": "real", "value": "2"});
    for (denominator, list, entry, known) in [
        (mass, "functions", function("other"), true),
        (mass, "functions", function("Mass"), false),
        (mass, "functions", function("UFO::Mass"), false),
        (mass, "functions", function("Width"), true),
        (mass, "form_factors", factor("Mass"), false),
        (width, "functions", function("Mass"), true),
        (width, "functions", function("Width"), false),
        (width, "form_factors", factor("UFO::Width"), false),
    ] {
        let case = format!("{denominator}, {entry}");
        let model = phi4(|value| {
            value["particles"][0]["width"] = json!("lam");
            value["propagators"][0]["denominator"] = json!(denominator);
            value[list] = json!([entry]);
        });
        assert_eq!(
            !matches!(form(&model), LineForm::Other { .. }),
            known,
            "{case}"
        );
    }
}

#[test]
fn a_particle_without_a_propagator_is_a_form_of_its_own() {
    let model = phi4(|value| {
        value["propagators"] = json!([]);
        value["particles"][0]
            .as_object_mut()
            .unwrap()
            .remove("propagator");
    });
    assert_eq!(form(&model), LineForm::Missing);
}

/// The short question compares with the mass that is given, and it does not know the particle: `Mass(id)` is no mass for
/// it.
#[test]
fn the_short_question_compares_with_a_given_mass() {
    let mass = Atom::var(symbol!("UFO::mass"));
    let ask = |denominator: &str, squared: &Atom| {
        with(denominator)
            .propagator("phi_prop")
            .unwrap()
            .has_squared_mass(squared)
    };
    assert!(ask("P(1)^2-mass^2", &mass.pow(2)));
    assert!(!ask("P(1)^2-mass^2", &mass));
    assert!(!ask("P(1)^2-mass^2", &Atom::Zero));
    assert!(ask("P(1)^2-ZERO^2", &Atom::Zero));
    assert!(!ask("P(1)^2-Mass(id)^2", &mass.pow(2)));
}

/// Every line of the built-in models and of the model files in this repository is the one of the mass of its particle.
#[test]
fn every_line_of_the_models_here_is_the_one_of_its_mass() {
    let mut models = vec![
        ("standard_model".to_owned(), Model::standard_model()),
        ("qcd".to_owned(), Model::qcd()),
        ("qed".to_owned(), Model::qed()),
        ("electroweak".to_owned(), Model::electroweak()),
        ("qcd_qed".to_owned(), Model::qcd_qed()),
        ("yang_mills".to_owned(), Model::yang_mills()),
        ("phi3".to_owned(), Model::phi3()),
        ("phi4".to_owned(), Model::phi4()),
        ("phi_3_4".to_owned(), Model::phi_3_4()),
        ("scalar_qed".to_owned(), Model::scalar_qed()),
    ];
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    for path in [
        "assets/models/json/scalar_gravity/scalar_gravity.json",
        "assets/models/json/scalars/scalars.json",
        "assets/models/json/scalars/scalars_2p_3p.json",
        "assets/models/json/sm/sm.json",
        "crates/feynkit-generator/tests/fixtures/tt_higgs_nlo_model.json",
        "crates/feynkit-model/tests/fixtures/scalars_2p_3p.json",
        "crates/gammalooprs/src/test_resources/gammaloop_models/scalars.json",
    ] {
        models.push((path.to_owned(), Model::from_path(root.join(path)).unwrap()));
    }
    for (name, model) in models {
        for particle in model.particles() {
            assert_eq!(
                model.line_form(particle).unwrap(),
                LineForm::Mass,
                "{name}: {}",
                particle.name
            );
        }
    }
}

/// A mass named like the momentum would make `2*(P(1)^2-Mass(id)^2)` zero, and with it the form of the mass.
#[test]
fn no_mass_has_the_name_of_the_momentum() {
    let mut value: Value = serde_json::from_str(&Model::phi4().to_json().unwrap()).unwrap();
    let mass = (value["parameters"].as_array_mut().unwrap().iter_mut())
        .find(|entry| entry["name"] == "mass")
        .unwrap();
    mass["name"] = json!("P");
    value["particles"][0]["mass"] = json!("P");
    value["propagators"][0]["denominator"] = json!("2*(P(1)^2-Mass(id)^2)");
    let error = Model::from_json(&value.to_string())
        .unwrap_err()
        .to_string();
    assert!(
        error.contains("parameter name 'P' is not allowed"),
        "{error}"
    );
}

/// What an amplitude can use: the mass form, with or without the width of the particle. The other two are errors by name.
#[test]
fn an_amplitude_takes_the_mass_and_the_width_of_the_particle_only() {
    let judge = |model: &Model| {
        (model.validate_denominator(model.particle("phi").unwrap()))
            .map_err(|error| error.to_string())
    };
    assert_eq!(judge(&with("P^2-mass^2")), Ok(()));
    let width = "P(1)^2-mass^2+1𝑖*mass*lam";
    assert_eq!(judge(&with_width(width)), Ok(()));
    for (model, denominator) in [
        (with(width), "(P(1))^2+(𝑖)*lam*mass+-1*mass^2"),
        (with("P(1)^4"), "(P(1))^4"),
        (with("P(1)^2"), "(P(1))^2"),
    ] {
        assert_eq!(
            judge(&model).unwrap_err(),
            format!(
                "propagator 'phi_prop' for the line of particle 'phi' has the denominator '{denominator}' instead of '(P(1))^2+-1*mass^2'"
            )
        );
    }
    let missing = phi4(|value| {
        value["propagators"] = json!([]);
        value["particles"][0]["propagator"] = json!(null);
    });
    assert_eq!(
        judge(&missing).unwrap_err(),
        "neither particle 'phi' nor its antiparticle has a propagator"
    );
}

/// The line of a particle may be the entry of its antiparticle.
#[test]
fn the_entry_of_the_antiparticle_counts() {
    let electron = |denominator: Option<&str>| {
        let mut value: Value = serde_json::from_str(&Model::qed().to_json().unwrap()).unwrap();
        let entries = value["propagators"].as_array_mut().unwrap();
        entries.retain(|entry| entry["particle"] != "e-");
        let entry = (entries.iter_mut())
            .find(|entry| entry["particle"] == "e+")
            .unwrap();
        if let Some(denominator) = denominator {
            entry["denominator"] = json!(denominator);
        }
        for particle in value["particles"].as_array_mut().unwrap() {
            particle["propagator"] = json!(null);
        }
        let model = Model::from_json(&value.to_string()).unwrap();
        model.validate_denominator(model.particle("e-").unwrap())
    };
    electron(None).unwrap();
    let error = electron(Some("P(1)^2")).unwrap_err().to_string();
    assert!(error.contains("of particle 'e-' has"), "{error}");
}

/// A width that is exactly zero leaves `P^2 - m^2`, also where the file writes its name. One whose value is zero can
/// change.
#[test]
fn a_width_counts_unless_it_is_exactly_zero() {
    for width in ["lam", "Width(id)"] {
        let mut model = phi4(|value| {
            let lam = (value["parameters"].as_array_mut().unwrap().iter_mut())
                .find(|entry| entry["name"] == "lam")
                .unwrap();
            lam["value"] = json!([0.0, 0.0]);
            value["particles"][0]["width"] = json!("lam");
            value["propagators"][0]["denominator"] =
                json!(format!("P(1)^2-mass^2+1𝑖*mass*{width}"));
        });
        assert!(
            matches!(form(&model), LineForm::MassAndWidth { .. }),
            "{width}"
        );
        model.simplify_zero_values().unwrap();
        assert_eq!(form(&model), LineForm::Mass, "{width}");
    }
}

/// Another parameter in a denominator is compared by its name, also if it is exactly zero.
#[test]
fn another_parameter_in_a_denominator_counts() {
    for value in ["0", "2*ZERO"] {
        let model = phi4(|file| define(file, &[("x", value)], "P(1)^2-mass^2-x*mass^2"));
        assert!(matches!(form(&model), LineForm::Other { .. }), "{value}");
    }
}

/// A parameter card can give a parameter another value than its definition does. So a mass or a width that the
/// definition makes zero is a mass and a width like every other, before and after such a card.
#[test]
fn a_definition_does_not_make_a_mass_or_a_width_exactly_zero() {
    for definition in ["y-lam", "2*ZERO", "3*v", "y+lam"] {
        for (mass, denominator, expected) in [
            ("mass", "P(1)^2-mass^2", "Mass"),
            ("mass", "P(1)^2-mass^2+1𝑖*mass*w", "MassAndWidth"),
            (
                "mass",
                "P(1)^2-Mass(id)^2+1𝑖*Mass(id)*Width(id)",
                "MassAndWidth",
            ),
            ("mass", "P(1)^2-mass^2+2𝑖*mass*w", "Other"),
            ("w", "P(1)^2-w^2", "Mass"),
            ("w", "P(1)^2-w^2+1𝑖*w*w", "MassAndWidth"),
            (
                "w",
                "P(1)^2-Mass(id)^2+1𝑖*Mass(id)*Width(id)",
                "MassAndWidth",
            ),
            ("w", "P(1)^2-2*w^2", "Other"),
        ] {
            // A mass that is a multiple of `ZERO` is `ZERO`, and its name is zero in the denominators of the model.
            if mass == "w" && definition.contains(['Z', 'v']) {
                continue;
            }
            let mut model = phi4(|file| {
                define(
                    file,
                    &[("y", "lam"), ("v", "2*ZERO"), ("w", definition)],
                    denominator,
                );
                file["particles"][0]["mass"] = json!(mass);
                file["particles"][0]["width"] = json!("w");
            });
            let found = form(&model);
            let name = format!("{found:?}");
            assert_eq!(
                name.split(' ').next(),
                Some(expected),
                "{definition}, {denominator}"
            );
            let refused = model.validate_denominator(model.particle("phi").unwrap());
            assert_eq!(
                refused.is_err(),
                expected == "Other",
                "{definition}, {denominator}"
            );
            let card = ParameterCard::from_json(r#"{"w": [1.0, 0.0]}"#).unwrap();
            model.apply_parameter_card(&card).unwrap();
            assert_eq!(model.parameter("w").unwrap().value.unwrap().re, 1.0);
            assert_eq!(form(&model), found, "{definition}, {denominator}");
        }
    }
}

/// The Standard Model with other entries for two particles, `None` for no entry. The width of the second particle is
/// `second_width`.
fn standard_model_with(names: [&str; 2], entries: [Option<&str>; 2], second_width: &str) -> Model {
    let mut value: Value =
        serde_json::from_str(&Model::standard_model().to_json().unwrap()).unwrap();
    for particle in value["particles"].as_array_mut().unwrap() {
        particle["propagator"] = json!(null);
        if particle["name"] == names[1] {
            particle["width"] = json!(second_width);
        }
    }
    let propagators = value["propagators"].as_array_mut().unwrap();
    propagators.retain(|entry| !names.map(Value::from).contains(&entry["particle"]));
    propagators.extend(
        (names.iter().zip(entries)).filter_map(|(particle, denominator)| {
            Some(json!({
                "name": format!("{particle}_line"), "particle": particle,
                "numerator": "1", "denominator": denominator?,
            }))
        }),
    );
    Model::from_json(&value.to_string()).unwrap()
}

/// A line of a particle is the one of its antiparticle running backwards, and a program meets it as either. So both have
/// the worse of their two forms, with the entry that states it. The first entry of each row is the worse one.
#[test]
fn a_particle_and_its_antiparticle_have_the_worse_of_their_forms() {
    let mass = Some("P(1)^2-MT^2");
    let own = Some("P('mu',id)^2-Mass(id)^2");
    let width = Some("P(1)^2-MT^2+1𝑖*MT*WT");
    let own_width = Some("P('mu',id)^2-Mass(id)^2+1𝑖*Mass(id)*Width(id)");
    let squared = Some("(P(1)^2-MT^2)^2");
    for (entries, second_width, expected) in [
        ([mass, None], "WT", "Mass"),
        ([mass, own], "WT", "Mass"),
        ([width, mass], "WT", "MassAndWidth"),
        ([width, None], "WT", "MassAndWidth"),
        ([squared, own], "WT", "Other"),
        ([squared, None], "WT", "Other"),
        ([squared, width], "WT", "Other"),
        // the second particle has no width
        ([own_width, own_width], "ZERO", "MassAndWidth"),
        ([mass, mass], "ZERO", "Mass"),
    ] {
        for names in [["t", "t~"], ["t~", "t"]] {
            let case = format!("{names:?}: {entries:?}, {second_width}");
            let model = standard_model_with(names, entries, second_width);
            let entry = format!("{}_line", names[0]);
            for name in names {
                let particle = model.particle(name).unwrap();
                let form = format!("{:?}", model.line_form(particle).unwrap());
                assert_eq!(form.split(' ').next(), Some(expected), "{name}, {case}");
                assert_eq!(form.contains(&entry), expected != "Mass", "{form}, {case}");
                match model.validate_denominator(particle) {
                    Ok(()) => assert_ne!(expected, "Other", "{name}, {case}"),
                    Err(error) => {
                        assert_eq!(expected, "Other", "{name}, {case}");
                        let error = error.to_string();
                        assert!(error.contains(&entry), "{error}, {case}");
                        assert!(error.contains("-1*MT^2)^2'"), "{error}, {case}");
                    }
                }
            }
        }
    }
    // where both are refused, each names its own
    let model = standard_model_with(["t", "t~"], [squared, Some("P(1)^2")], "WT");
    for name in ["t", "t~"] {
        let particle = model.particle(name).unwrap();
        let error = model.validate_denominator(particle).unwrap_err();
        assert!(
            error.to_string().contains(&format!("'{name}_line'")),
            "{error}"
        );
    }
}

#[test]
fn a_particle_and_its_antiparticle_have_one_mass() {
    let read = |particle: &str, mass: &str, zero: &str| {
        let text = Model::standard_model().to_json().unwrap();
        let mut value: Value =
            serde_json::from_str(&text.replace(r#""ZERO""#, &format!(r#""{zero}""#))).unwrap();
        let parameters = value["parameters"].as_array_mut().unwrap();
        parameters.retain(|entry| entry["name"] != zero);
        parameters.extend([zero, "nothing"].map(|name| {
            json!({
                "name": name, "lhablock": null, "lhacode": null, "nature": "internal",
                "parameter_type": "real", "value": [0.0, 0.0], "expression": "0",
            })
        }));
        let particles = value["particles"].as_array_mut().unwrap();
        (particles.iter_mut())
            .find(|entry| entry["name"] == particle)
            .unwrap()["mass"] = json!(mass);
        Model::from_json(&value.to_string())
    };
    for particle in ["t", "t~"] {
        let error = read(particle, "MZ", "ZERO").unwrap_err().to_string();
        for part in ["'t'", "'t~'", "'MT'", "'MZ'"] {
            assert!(error.contains(part), "{part}: {error}");
        }
    }
    // two names of zero are one mass
    for zero in ["ZERO", "nil"] {
        read("ve~", "nothing", zero).unwrap();
    }
}

/// `P^2` beside a mass of value zero is right for this value only. A mass that is exactly zero is another matter.
#[test]
fn a_mass_of_value_zero_can_change() {
    let mut model = phi4(|value| {
        let mass = (value["parameters"].as_array_mut().unwrap().iter_mut())
            .find(|entry| entry["name"] == "mass")
            .unwrap();
        mass["value"] = json!([0.0, 0.0]);
        value["propagators"][0]["denominator"] = json!("P(1)^2");
    });
    let judge = |model: &Model| model.validate_denominator(model.particle("phi").unwrap());
    assert!(judge(&model).is_err());
    model.simplify_zero_values().unwrap();
    judge(&model).unwrap();
}
