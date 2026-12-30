//! The denominator that a model file gives a line, against the one of the particle's mass ([`Model::line_form`]).

use feynkit_model::{LineForm, Model, UnreadNumerator};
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

fn form(model: &Model) -> LineForm {
    model.line_form(model.particle("phi").unwrap()).unwrap()
}

/// Every way to write the square of the momentum that the format page names. Those with a second argument, with `Mass`
/// and `Width` and with a name in quotation marks can come from the `propagators.py` of a UFO model.
#[test]
fn every_spelling_of_the_mass_is_the_same_form() {
    for denominator in [
        "P^2-mass^2",
        "P(1)^2-mass^2",
        "P(7)*P(7)-mass^2",
        "P(idx(1,1))^2-mass^2",
        "P(idx(1,2))*P(idx(1,2))-mass^2",
        "P(dummy(1))^2-mass^2",
        "P(dummy(1),idx(1,1))^2+-1*mass^2",
        "P(idx(1,1),idx(1,1))^2-mass^2",
        "P('mu',id)*P('mu',id)-Mass(id)*Mass(id)",
        "(P(1)-mass)*(P(1)+mass)",
        "P(1)^2-mass^2+ZERO",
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
        assert_eq!(
            form(&with_width(denominator)),
            LineForm::MassAndWidth,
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
        "P*P(1)-mass^2",
        "P(idx(1,1))*P(idx(1,2))-mass^2",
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

/// A denominator that holds a parameter with the name of the momentum is refused, and the message gives this
/// reason: as the mass or the width of the particle, and as a parameter that has nothing to do with the line. With it a
/// wrong factor before the denominator would cancel. The same holds for the name that the comparison uses itself.
#[test]
fn a_parameter_with_the_name_of_the_momentum_is_refused() {
    // the parameter `P` for `of`: the mass or the width of the particle, or neither
    let load = |of: &str, denominator: &str| {
        phi4(|value| {
            let parameters = value["parameters"].as_array_mut().unwrap();
            let mut other = parameters[1].clone();
            other["name"] = json!("P");
            other["lhacode"] = json!([9]);
            parameters.push(other);
            if of != "neither" {
                value["particles"][0][of] = json!("P");
            }
            value["propagators"][0]["denominator"] = json!(denominator);
        })
    };
    for (of, denominator) in [
        ("mass", "2*(P(1)^2-Mass(id)^2)"),
        ("mass", "P(1)^2-Mass(id)^2"),
        ("mass", "2*(P(1)^2-P^2)"),
        ("mass", "P(1)^2-P^2"),
        ("width", "P(1)^2-mass^2+1𝑖*mass*Width(id)"),
        ("neither", "2*P(1)^2-P^2-mass^2"),
        ("neither", "P^2-mass^2"),
    ] {
        let LineForm::Other {
            propagator,
            denominator: text,
        } = form(&load(of, denominator))
        else {
            panic!("{of}, {denominator}");
        };
        assert_eq!(propagator, "phi_prop");
        assert!(
            text.contains("a parameter with the name P of the momentum"),
            "{of}, {denominator}: {text}"
        );
    }
    // the denominator does not hold it: compared as always
    for of in ["width", "neither"] {
        assert_eq!(form(&load(of, "P(1)^2-mass^2")), LineForm::Mass, "{of}");
    }
    assert!(matches!(
        form(&load("mass", "P(1)^2")),
        LineForm::Other { .. }
    ));
    for denominator in [
        "2*P(1)^2-feynkit_model::line_momentum^2-mass^2",
        "feynkit_model::line_momentum^2-mass^2",
    ] {
        assert!(
            matches!(form(&with(denominator)), LineForm::Other { .. }),
            "{denominator}"
        );
    }
    // the short question with such a mass
    for name in [symbol!("UFO::P"), symbol!("feynkit_model::line_momentum")] {
        let squared = Atom::var(name).pow(2);
        for denominator in ["2*(P(1)^2-Mass(id)^2)", "2*(P(1)^2-P^2)", "P(1)^2-P^2"] {
            let model = with(denominator);
            let line = model.propagator("phi_prop").unwrap();
            assert!(!line.has_squared_mass(&squared), "{denominator}");
        }
    }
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

/// The loader compares the two for a declared squared mass only, and takes no width beside it.
#[test]
fn the_loader_reads_a_declared_squared_mass_in_the_same_way() {
    let load = |denominator: &str| {
        let mut value: Value = serde_json::from_str(&Model::phi4().to_json().unwrap()).unwrap();
        value["schema_version"] = json!(2);
        value["particles"][0]["mass"] = json!("ZERO");
        value["particles"][0]["mass_squared"] = json!("mass");
        value["particles"][0]["width"] = json!("lam");
        value["propagators"][0]["denominator"] = json!(denominator);
        Model::from_json(&value.to_string()).map_err(|error| error.to_string())
    };
    for denominator in ["P^2-mass", "P(1)^2-mass", "P('mu',id)^2-Mass(id)^2"] {
        assert_eq!(
            form(&load(denominator).unwrap()),
            LineForm::Mass,
            "{denominator}"
        );
    }
    for (denominator, reason) in [
        ("P(1)^2-lam", "is not P^2 - mass"),
        ("P(1)*P(2)-mass", "is not P^2 - mass"),
        ("P(1+Q)^2-mass", "is not P^2 - mass"),
        (
            "P('mu',id)^2-Mass(id)^2+1𝑖*Mass(id)*Width(id)",
            "has a width beside P^2 - mass",
        ),
    ] {
        let error = load(denominator).unwrap_err();
        assert!(error.contains(reason), "{denominator}: {error}");
    }
}

/// A squared mass that is exactly zero is a line without a mass, also in the file's denominator: by a restriction to
/// zero, by its own expression, or by the one of another parameter. Another denominator is refused as before.
#[test]
fn a_squared_mass_that_is_zero_is_a_line_without_a_mass() {
    let file = |denominator: &str, change: &dyn Fn(&mut Value)| {
        let mut value: Value = serde_json::from_str(&Model::phi4().to_json().unwrap()).unwrap();
        value["schema_version"] = json!(2);
        value["particles"][0]["mass"] = json!("ZERO");
        value["particles"][0]["mass_squared"] = json!("mass");
        value["propagators"][0]["denominator"] = json!(denominator);
        change(&mut value);
        value
    };
    let load = |value: &Value| Model::from_json(&value.to_string());
    let massless = |model: &Model| {
        let phi = model.particle("phi").unwrap();
        assert_eq!(form(model), LineForm::Mass);
        assert!(phi.is_massless(model) && phi.symbolic_mass_squared(model).is_zero());
        let line = model.propagator("phi_prop").unwrap();
        let name = symbol!("UFO::mass");
        assert!(
            !line.denominator.contains_symbol(name),
            "{}",
            line.denominator
        );
        // written and read again it is the same model
        let text = model.to_json().unwrap();
        assert_eq!(Model::from_json(&text).unwrap().to_json().unwrap(), text);
    };
    let internal = |value: &mut Value, name: &str, expression: &str| {
        let parameters = value["parameters"].as_array_mut().unwrap();
        let parameter = parameters.iter_mut().find(|entry| entry["name"] == name);
        let parameter = parameter.unwrap();
        parameter["nature"] = json!("internal");
        parameter["expression"] = json!(expression);
        parameter["value"] = json!([0.0, 0.0]);
        parameter["lhablock"] = Value::Null;
        parameter["lhacode"] = Value::Null;
    };
    let zero_value = |value: &mut Value| {
        let parameters = value["parameters"].as_array_mut().unwrap();
        let mass = parameters.iter_mut().find(|entry| entry["name"] == "mass");
        mass.unwrap()["value"] = json!([0.0, 0.0]);
    };

    // a value of zero can be changed later, so the mass stays; the simplification takes it away
    for denominator in ["P(1)^2-mass", "P^2-mass", "P('mu',id)^2-Mass(id)^2"] {
        let mut model = load(&file(denominator, &zero_value)).unwrap();
        assert_eq!(form(&model), LineForm::Mass, "{denominator}");
        assert!(!model.particle("phi").unwrap().is_massless(&model));
        model.simplify_zero_values().unwrap();
        massless(&model);
    }
    let by_hand = [
        ("its own expression", vec![("mass", "0")]),
        ("a product with `ZERO`", vec![("mass", "lam*ZERO")]),
        ("another parameter", vec![("mass", "2*lam"), ("lam", "0")]),
    ];
    for (name, changes) in by_hand {
        let change = |value: &mut Value| {
            for (parameter, expression) in &changes {
                internal(value, parameter, expression);
            }
        };
        for denominator in ["P(1)^2-mass", "P(1)^2", "P(1)^2-Mass(id)^2"] {
            let model = load(&file(denominator, &change));
            massless(&model.unwrap_or_else(|error| panic!("{name}, {denominator}: {error}")));
        }
        for denominator in [
            "P(1)^2-g",
            "2*(P(1)^2-mass)",
            "P(1)*P(2)-mass",
            "P(1)^2-mass-1",
        ] {
            let mut value = file(denominator, &change);
            let mut other = value["parameters"][1].clone();
            other["name"] = json!("g");
            other["nature"] = json!("external");
            other["lhablock"] = json!("SCALAR");
            other["lhacode"] = json!([9]);
            other["expression"] = Value::Null;
            value["parameters"].as_array_mut().unwrap().push(other);
            let error = load(&value).expect_err(denominator).to_string();
            assert!(
                error.contains("is not P^2 - ZERO"),
                "{name}, {denominator}: {error}"
            );
        }
    }
}

/// A name that ends in `_` stands for itself and is no wildcard. A zero parameter with such a name leaves the squared mass
/// of a particle alone, so a file without the mass term is refused. A squared mass with such a name that is exactly zero
/// leaves the line of another particle alone.
#[test]
fn a_zero_parameter_whose_name_ends_in_an_underscore_is_no_wildcard() {
    let file = || {
        let mut value: Value = serde_json::from_str(&Model::phi4().to_json().unwrap()).unwrap();
        value["schema_version"] = json!(2);
        value
    };
    let add = |value: &mut Value, list: &str, changes: Value| {
        let entries = value[list].as_array_mut().unwrap();
        let mut entry = entries[0].clone();
        for (key, change) in changes.as_object().unwrap() {
            entry[key] = change.clone();
        }
        entries.push(entry);
    };
    let load = |value: &Value| Model::from_json(&value.to_string());

    // the squared mass of phi is the external parameter `lam`, and another parameter is zero
    for zero in ["z0", "z_"] {
        let with = |denominator: &str| {
            let mut value = file();
            add(
                &mut value,
                "parameters",
                json!({"name": zero, "expression": "0"}),
            );
            let mass = &mut value["parameters"][1];
            assert_eq!(mass["name"], "mass");
            for (key, change) in [("nature", json!("internal")), ("expression", json!("lam"))] {
                mass[key] = change;
            }
            for key in ["value", "lhablock", "lhacode"] {
                mass[key] = Value::Null;
            }
            value["particles"][0]["mass"] = json!("ZERO");
            value["particles"][0]["mass_squared"] = json!("mass");
            value["propagators"][0]["denominator"] = json!(denominator);
            load(&value)
        };
        let model = with("P(1)^2-mass").unwrap();
        assert_eq!(form(&model), LineForm::Mass, "{zero}");
        assert!(
            !model.particle("phi").unwrap().is_massless(&model),
            "{zero}"
        );
        let error = with("P(1)^2").expect_err(zero).to_string();
        assert!(error.contains("is not P^2 - mass"), "{zero}: {error}");
    }

    // beside phi with its mass a particle X whose squared mass is zero
    for zero in ["MX2", "MX2_"] {
        let mut value = file();
        add(
            &mut value,
            "parameters",
            json!({"name": zero, "expression": "0"}),
        );
        let x = json!({"name": "X", "antiname": "X", "pdg_code": 9000002, "mass": "ZERO", "mass_squared": zero,
            "propagator": "X_prop"});
        add(&mut value, "particles", x);
        let line =
            json!({"name": "X_prop", "particle": "X", "denominator": format!("P(1)^2-{zero}")});
        add(&mut value, "propagators", line);
        let model = load(&value).unwrap();
        let x = model.particle("X").unwrap();
        assert!(x.is_massless(&model), "{zero}");
        assert_eq!(model.line_form(x).unwrap(), LineForm::Mass, "{zero}");
        assert_eq!(form(&model), LineForm::Mass, "{zero}");
        let numerator = |model: &Model| model.propagator("phi_prop").unwrap().numerator.clone();
        assert_eq!(numerator(&model), numerator(&Model::phi4()), "{zero}");
    }
}

/// The file for one family that comes with `hepkit_renorm`, restricted to `m2 = 0`: every line has the mass of its
/// particle, and the doublet has none.
#[test]
fn the_unbroken_model_is_read_without_the_mass_of_the_doublet() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let path = root.join("python/hepkit_renorm/models/generated/sm_one_family_bmhv.json");
    let mut value: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let parameters = value["parameters"].as_array_mut().unwrap();
    let mass = parameters.iter_mut().find(|entry| entry["name"] == "m2");
    mass.unwrap()["value"] = json!([0.0, 0.0]);
    let mut model = Model::from_json(&value.to_string()).unwrap();
    let massive = |model: &Model| {
        let particles = model.particles().iter();
        let lines = particles.filter(|particle| particle.is_propagating());
        lines
            .filter(|particle| {
                assert_eq!(model.line_form(particle).unwrap(), LineForm::Mass);
                !particle.is_massless(model)
            })
            .count()
    };
    assert_eq!(massive(&model), 4);
    model.simplify_zero_values().unwrap();
    assert_eq!(massive(&model), 0);
}

/// Files whose particles have the mass `ZERO` beside a denominator with a mass, the Higgs doublet of the unbroken phase:
/// they are read, and only the lines of the doublet have another denominator than the mass of their particle asks for.
#[test]
fn the_files_with_a_massless_doublet_are_read() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    for path in [
        "crates/feynkit-generator/tests/fixtures/bmhv_native_v2.json",
        "crates/feynkit-model/tests/fixtures/bmhv_hand_written_v1.json",
        "crates/feynkit-model/tests/fixtures/bmhv_one_family_tree_v1.json",
        "crates/feynkit-renorm/tests/fixtures/golden/sm_unbroken_bmhv.json",
        "gamma5_docs/site/resources/report_model/sm_unbroken_bmhv.json",
        "gamma5_docs/site/resources/report_model/sm_unbroken_bmhv_native.json",
        "gamma5_docs/site/resources/run_sm_one_family/sm_one_family_renormalised.json",
        "gamma5_docs/site/resources/run_sm_one_family/sm_one_family_tree.json",
        "python/hepkit_renorm/tests/data/sm_unbroken_bmhv.json",
    ] {
        let model = Model::from_json(&std::fs::read_to_string(root.join(path)).unwrap())
            .unwrap_or_else(|error| panic!("{path}: {error}"));
        let mut others = 0;
        for particle in model
            .particles()
            .iter()
            .filter(|particle| particle.is_propagating())
        {
            match model.line_form(particle).unwrap() {
                LineForm::Mass => {}
                LineForm::Other { denominator, .. } => {
                    assert!(
                        particle.is_massless(&model) && particle.is_scalar(),
                        "{path}: {}",
                        particle.name
                    );
                    assert!(
                        denominator.contains("MH") || denominator.contains("m2"),
                        "{path}: {denominator}"
                    );
                    others += 1;
                }
                form => panic!("{path}: {} has {form:?}", particle.name),
            }
        }
        assert_eq!(others, 4, "{path}");
    }
}

/// The forms that a numerator is not calculated with, each alone in a fermion line. The line of the antiparticle
/// answers for a particle without an entry of its own.
#[test]
fn mass_id_and_the_end_of_a_line_in_a_numerator_are_named() {
    let qed = |change: &dyn Fn(&mut Vec<Value>)| {
        let mut value: Value = serde_json::from_str(&Model::qed().to_json().unwrap()).unwrap();
        change(value["propagators"].as_array_mut().unwrap());
        for particle in value["particles"].as_array_mut().unwrap() {
            particle["propagator"] = Value::Null;
        }
        value["covariant_cut_multiplets"] = json!({});
        Model::from_json(&value.to_string()).unwrap()
    };
    let of = |numerator: &str, only_antiparticle: bool| {
        let model = qed(&|entries| {
            if only_antiparticle {
                entries.retain(|entry| entry["particle"] != "e-");
            }
            let name = if only_antiparticle { "e+" } else { "e-" };
            let entry = entries.iter_mut().find(|entry| entry["particle"] == name);
            entry.unwrap()["numerator"] = json!(numerator);
        });
        model
            .unread_in_numerator(model.particle("e-").unwrap())
            .unwrap()
    };
    let one = "Identity(idx(1,2),idx(1,1))";
    for read in [
        format!("1𝑖*(PSlash(idx(1,2),idx(1,1))+Me*{one})"),
        format!("1𝑖*(Gamma(dummy(1),idx(1,2),idx(1,1))*P(dummy(1))+Me*{one})"),
    ] {
        assert_eq!(of(&read, false), None, "{read}");
    }
    for (numerator, part) in [
        (
            format!("1𝑖*(PSlash(idx(1,2),idx(1,1))+Mass(id)*{one})"),
            "Mass(id)",
        ),
        (
            format!("1𝑖*(PSlash(idx(1,2),idx(1,1))+Width(id)*{one})"),
            "Width(id)",
        ),
        (
            "1𝑖*Gamma(dummy(1),idx(1,2),idx(1,1))*P(dummy(1),idx(1,1))".into(),
            "P(dummy(1),idx(1,1))",
        ),
        (
            "1𝑖*Gamma('mu',idx(1,2),idx(1,1))*P('mu',id)".into(),
            "P('mu',id)",
        ),
        (
            "1𝑖*PSlash(idx(1,2),idx(1,1),1)".into(),
            "PSlash(idx(1,2),idx(1,1),1)",
        ),
    ] {
        for only_antiparticle in [false, true] {
            let found = of(&numerator, only_antiparticle);
            let UnreadNumerator {
                part: named,
                propagator,
                numerator: text,
            } = found.expect(&numerator);
            assert_eq!(named, part, "{numerator}");
            assert!(text.contains(part), "{text}");
            assert!(
                propagator.starts_with(if only_antiparticle { "e+" } else { "e-" }),
                "{propagator}"
            );
        }
    }
}
