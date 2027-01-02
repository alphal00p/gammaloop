//! `mass_squared`: a particle that is given by the denominator `P^2 - X` of its lines.

use bincode::config;
use feynkit_model::{ComplexValue, LineForm, Model, ModelError, ParameterCard};
use serde_json::{Value, json};
use symbolica::atom::{Atom, AtomCore};
use symbolica::printer::RenderExt;
use symbolica::symbol;

/// A complex scalar and a massive vector with its Goldstone boson and ghosts share the squared
/// mass `m2`, which is also in a coupling. A second scalar has another one, and a third scalar
/// and a fermion have an ordinary mass.
fn definition() -> Value {
    let parameter = |name: &str, code: usize, value: f64| {
        json!({
            "name": name, "lhablock": "MASS", "lhacode": [code], "nature": "external",
            "parameter_type": "real", "value": [value, 0.0], "expression": null
        })
    };
    let particle = |pdg: i64, name: &str, antiname: &str, spin: i64, squared: Option<&str>| {
        let mut particle = json!({
            "pdg_code": pdg, "name": name, "antiname": antiname, "spin": spin, "color": 1,
            "mass": "ZERO", "width": "ZERO", "texname": name, "antitexname": antiname,
            "charge": 0, "ghost_number": if spin == -1 { pdg.signum() } else { 0 },
            "lepton_number": 0, "y_charge": 0, "goldstone": name == "G"
        });
        match squared {
            Some(squared) => particle["mass_squared"] = json!(squared),
            None => particle["mass"] = json!("MH"),
        }
        particle
    };
    let line = |particle: &str, numerator: &str, denominator: &str| {
        json!({
            "name": format!("{particle}_line"), "particle": particle,
            "numerator": numerator, "denominator": denominator
        })
    };
    let mut m2 = parameter("m2", 1, 2.0);
    m2["texname"] = json!("m_S^2");
    m2["typstname"] = json!("m_S^2");
    json!({
        "schema_version": 2,
        "name": "squares",
        "restriction": null,
        "covariant_cut_multiplets": {"22": [22, 250, 82, -82]},
        "orders": [{"name": "QED", "expansion_order": 99, "hierarchy": 1}],
        "parameters": [
            {"name": "ZERO", "lhablock": null, "lhacode": null, "nature": "internal",
             "parameter_type": "real", "value": [0.0, 0.0], "expression": null},
            m2,
            parameter("M2", 2, 9.0),
            parameter("MH", 3, 5.0)
        ],
        "particles": [
            particle(37, "S-", "S+", 1, Some("m2")),
            particle(-37, "S+", "S-", 1, Some("m2")),
            particle(22, "V", "V", 3, Some("m2")),
            particle(250, "G", "G", 1, Some("m2")),
            particle(82, "c", "c~", -1, Some("m2")),
            particle(-82, "c~", "c", -1, Some("m2")),
            particle(35, "T", "T", 1, Some("M2")),
            particle(25, "h", "h", 1, None),
            particle(11, "f", "f~", 2, None),
            particle(-11, "f~", "f", 2, None)
        ],
        "propagators": [
            line("S-", "1𝑖", "P^2-m2"),
            line("V", "-1𝑖*(Metric(1,2)-P(1)*P(2)/m2)", "P(idx(1,1))^2-m2"),
            line("G", "1𝑖", "P(idx(1,1))^2-m2"),
            line("c", "1𝑖", "P(idx(1,1))^2-m2"),
            line("T", "1𝑖", "P(1)^2-M2"),
            line("h", "1𝑖", "P(1)^2-MH^2")
        ],
        "lorentz_structures": [{"name": "SSS", "spins": [1, 1, 1], "structure": "1"}],
        "couplings": [
            {"name": "GC", "expression": "-1𝑖*m2/3", "orders": [["QED", 1]],
             "value": [0.0, -2.0 / 3.0]}
        ],
        "vertex_rules": [
            {"name": "SSH", "particles": ["S-", "S+", "h"], "color_structures": ["1"],
             "lorentz_structures": ["SSS"], "couplings": [["GC"]], "grassmann_order": []}
        ]
    })
}

/// The same model with the mass parameters written by hand.
fn by_hand() -> Value {
    let mut definition = definition();
    for (square, root) in [("m2", 2.0_f64.sqrt()), ("M2", 3.0)] {
        entries(&mut definition, "parameters").push(json!({
            "name": format!("sqrt_{square}"), "lhablock": null, "lhacode": null,
            "nature": "internal", "parameter_type": "real", "value": [root, 0.0],
            "expression": format!("cmath.sqrt({square})")
        }));
    }
    for particle in entries(&mut definition, "particles") {
        if let Some(square) = particle.as_object_mut().unwrap().remove("mass_squared") {
            particle["mass"] = json!(format!("sqrt_{}", square.as_str().unwrap()));
        }
    }
    let text = |particle: &str| match particle {
        "S-" => ("1𝑖", "P^2-sqrt_m2^2"),
        "V" => (
            "-1𝑖*(Metric(1,2)-P(1)*P(2)/sqrt_m2^2)",
            "P(idx(1,1))^2-sqrt_m2^2",
        ),
        "T" => ("1𝑖", "P(1)^2-sqrt_M2^2"),
        "h" => ("1𝑖", "P(1)^2-MH^2"),
        _ => ("1𝑖", "P(idx(1,1))^2-sqrt_m2^2"),
    };
    for line in entries(&mut definition, "propagators") {
        let (numerator, denominator) = text(line["particle"].as_str().unwrap());
        line["numerator"] = json!(numerator);
        line["denominator"] = json!(denominator);
    }
    definition
}

fn entries<'a>(definition: &'a mut Value, list: &str) -> &'a mut Vec<Value> {
    definition[list].as_array_mut().unwrap()
}

fn entry<'a>(definition: &'a mut Value, list: &str, name: &str) -> &'a mut Value {
    let mut entries = entries(definition, list).iter_mut();
    entries.find(|entry| entry["name"] == name).unwrap()
}

/// The definition without the vector and its partners, whose numerator has `1/m2`.
fn scalars(mut definition: Value) -> Value {
    definition["covariant_cut_multiplets"] = json!({});
    entries(&mut definition, "particles")
        .retain(|particle| !["V", "G", "c", "c~"].contains(&particle["name"].as_str().unwrap()));
    entries(&mut definition, "propagators")
        .retain(|line| !["V", "G", "c"].contains(&line["particle"].as_str().unwrap()));
    definition
}

/// The definition with `m2` exactly zero. The value that it states stays 2.
fn with_exact_zero(mut definition: Value) -> Value {
    let m2 = entry(&mut definition, "parameters", "m2");
    m2["nature"] = json!("internal");
    m2["expression"] = json!("0");
    definition
}

fn read(definition: &Value) -> Result<Model, ModelError> {
    Model::from_json(&definition.to_string())
}

fn parameter(name: &str) -> Atom {
    Atom::var(symbol!(&format!("UFO::{name}")))
}

fn assert_same(what: &str, left: &Model, right: &Model) {
    let bytes = |model: &Model| bincode::encode_to_vec(model, config::standard()).unwrap();
    assert_eq!(left.to_json().unwrap(), right.to_json().unwrap(), "{what}");
    assert_eq!(bytes(left), bytes(right), "{what}");
    assert_eq!(left.fingerprint(), right.fingerprint(), "{what}");
    assert_eq!(
        left.structure_fingerprint(),
        right.structure_fingerprint(),
        "{what}"
    );
}

#[test]
fn the_key_is_an_internal_mass_parameter() {
    let model = read(&definition()).unwrap();
    assert_same("by hand", &model, &read(&by_hand()).unwrap());

    // One parameter for all particles with this squared mass, and the propagators have it.
    let root = model.parameter_id("sqrt_m2").unwrap();
    for name in ["S-", "S+", "V", "G", "c", "c~"] {
        assert_eq!(model.particle(name).unwrap().mass, root, "{name}");
    }
    let vector = model.propagator("V_line").unwrap();
    assert!(!(&vector.numerator * &vector.denominator).contains_symbol(symbol!("UFO::m2")));
    assert_eq!(model.parameters().len(), 6);

    // The square of the mass is the squared mass for every sign of its value.
    let mass = model.particle("S-").unwrap().symbolic_mass(&model);
    let difference = model.expand_parameters(&mass.pow(2)).unwrap() - parameter("m2");
    assert!(difference.expand().is_zero());

    // A written model has the parameter and not the key, and is read as the same model.
    let written = model.to_json().unwrap();
    assert!(written.starts_with(r#"{"schema_version":2,"#));
    assert!(!written.contains("mass_squared"));
    let bytes = bincode::encode_to_vec(&model, config::standard()).unwrap();
    let (binary, _): (Model, usize) =
        bincode::decode_from_slice(&bytes, config::standard()).unwrap();
    let unrestricted = (model.with_restriction(Some("other".to_owned())))
        .and_then(|model| model.with_restriction(None))
        .unwrap();
    for (what, same) in [
        ("text", Model::from_json(&written).unwrap()),
        (
            "reader",
            serde_json::from_str(&definition().to_string()).unwrap(),
        ),
        ("binary", binary),
        ("restriction", unrestricted),
    ] {
        assert_same(what, &same, &model);
    }

    // A sector keeps all parameters. Only the vector is left in this one.
    let sector = model.qed_sector([]).unwrap();
    assert_eq!(sector.particles().len(), 1);
    assert_eq!(sector.parameters(), model.parameters());
    assert_eq!(sector.propagators()[0].numerator, vector.numerator);
}

#[test]
fn the_label_of_the_squared_mass_is_kept() {
    read(&definition()).unwrap();
    assert_eq!(parameter("m2").render().latex().to_string().trim(), "m_S^2");
    assert_eq!(parameter("m2").render().typst().to_string().trim(), "m_S^2");
}

#[test]
fn null_makes_no_statement() {
    let mut other = definition();
    entry(&mut other, "particles", "h")["mass_squared"] = Value::Null;
    assert_same(
        "null",
        &read(&other).unwrap(),
        &read(&definition()).unwrap(),
    );
}

#[test]
fn a_statement_that_cannot_be_an_ordinary_mass_is_refused_by_name() {
    let refused = |change: &dyn Fn(&mut Value), expected: &str| {
        let mut definition = definition();
        change(&mut definition);
        let error = read(&definition).unwrap_err().to_string();
        assert!(error.contains(expected), "{expected}\n{error}");
    };
    let particle = |name: &'static str, key: &'static str, value: Value| {
        move |definition: &mut Value| {
            entry(definition, "particles", name)[key] = value.clone();
        }
    };
    let line = |name: &'static str, key: &'static str, text: &'static str| {
        move |definition: &mut Value| {
            entry(definition, "propagators", name)[key] = json!(text);
        }
    };
    let named = |list: &'static str, value: Value| {
        move |definition: &mut Value| {
            if definition.get(list).is_none() {
                definition[list] = json!([]);
            }
            entries(definition, list).push(value.clone());
        }
    };
    let scalar = "particle 'S-' with `mass_squared` 'm2'";
    let vector = "particle 'V' with `mass_squared` 'm2'";

    refused(
        &particle("S-", "mass", json!("MH")),
        &format!("{scalar} needs `mass` ZERO, not 'MH'"),
    );
    refused(
        &particle("S-", "mass_squared", json!("m3")),
        "particle 'S-' references unknown parameter 'm3' through 'mass_squared'",
    );
    refused(
        &|definition| entry(definition, "parameters", "m2")["parameter_type"] = json!("complex"),
        &format!("{scalar} needs a parameter of the type real"),
    );
    refused(
        &|definition| entry(definition, "parameters", "m2")["value"] = json!([3.0, 4.0]),
        &format!("{scalar} needs a real value, not (3+4i)"),
    );
    refused(
        &particle("S-", "mass_squared", json!("ZERO")),
        "particle 'S-' with `mass_squared` 'ZERO' is massless: state `mass` ZERO alone",
    );
    for other in [json!("M2"), Value::Null] {
        refused(
            &particle("S+", "mass_squared", other),
            &format!("{scalar} has the antiparticle 'S+' with another statement about its mass"),
        );
    }
    refused(
        &|definition| {
            for name in ["f", "f~"] {
                let fermion = entry(definition, "particles", name);
                fermion["mass"] = json!("ZERO");
                fermion["mass_squared"] = json!("m2");
            }
        },
        "particle 'f' with `mass_squared` 'm2' is a fermion",
    );

    let external = json!({
        "name": "sqrt_m2", "lhablock": "MASS", "lhacode": [9], "nature": "external",
        "parameter_type": "real", "value": [1.0, 0.0], "expression": null
    });
    let coupling = json!({"name": "sqrt_m2", "expression": "1", "orders": [], "value": null});
    let function = json!({"name": "sqrt_m2", "arguments": ["x"], "expression": "x"});
    let form_factor = json!({"name": "UFO::sqrt_m2", "type": "real", "value": "1"});
    for (list, value, kind) in [
        ("parameters", external, "parameter"),
        ("couplings", coupling, "coupling"),
        ("functions", function, "model function"),
        ("form_factors", form_factor, "form factor"),
    ] {
        refused(
            &named(list, value),
            &format!(
                "{scalar} needs the name 'sqrt_m2' for its mass, which is the name of a {kind}"
            ),
        );
    }

    for denominator in ["P^2-M2", "P^2-2*m2", "P^2-m2+1𝑖*MH", "P^2", "2*P^2-2*m2"] {
        let mut definition = definition();
        entry(&mut definition, "propagators", "S-_line")["denominator"] = json!(denominator);
        let error = read(&definition).unwrap_err().to_string();
        let start = format!("{scalar} has the propagator 'S-_line' with the denominator '");
        assert!(error.contains(&start), "{denominator}: {error}");
        assert!(error.contains("' instead of '"), "{denominator}: {error}");
    }
    for numerator in ["m2^(1/2)", "P(1)*P(2)*(1+m2)^(-1/2)", "m2^MH"] {
        refused(
            &line("V_line", "numerator", numerator),
            &format!("{vector} has the propagator 'V_line' whose numerator"),
        );
    }
}

/// The mass of a particle with the key has no name in the file, so nothing else can use it.
#[test]
fn the_name_of_the_mass_is_refused_where_the_file_does_not_define_it() {
    let internal = json!({
        "name": "y", "lhablock": null, "lhacode": null, "nature": "internal",
        "parameter_type": "real", "value": null, "expression": "2*sqrt_m2"
    });
    let function = json!({"name": "twice", "arguments": ["x"], "expression": "x*sqrt_m2"});
    let form_factor = json!({"name": "FF", "type": "real", "value": "UFO::sqrt_m2"});
    for (list, value, user) in [
        ("parameters", internal, "parameter 'y'"),
        ("functions", function, "model function 'twice'"),
        ("form_factors", form_factor, "form factor 'FF'"),
    ] {
        let mut definition = definition();
        if definition.get(list).is_none() {
            definition[list] = json!([]);
        }
        entries(&mut definition, list).push(value);
        assert_undefined(&definition, user);
    }
    for (list, name, key, value, user) in [
        ("particles", "h", "mass", json!("sqrt_m2"), "particle 'h'"),
        ("particles", "V", "width", json!("sqrt_m2"), "particle 'V'"),
        (
            "particles",
            "f",
            "chemical_potential",
            json!("sqrt_m2"),
            "particle 'f'",
        ),
        (
            "propagators",
            "S-_line",
            "numerator",
            json!("sqrt_m2"),
            "propagator 'S-_line'",
        ),
        (
            "propagators",
            "h_line",
            "denominator",
            json!("P^2-sqrt_m2^2"),
            "propagator 'h_line'",
        ),
        (
            "lorentz_structures",
            "SSS",
            "structure",
            json!("sqrt_m2"),
            "Lorentz structure 'SSS'",
        ),
        (
            "couplings",
            "GC",
            "expression",
            json!("sqrt_m2^2/3"),
            "coupling 'GC'",
        ),
        (
            "vertex_rules",
            "SSH",
            "color_structures",
            json!(["sqrt_m2"]),
            "vertex rule 'SSH'",
        ),
    ] {
        let mut definition = definition();
        entry(&mut definition, list, name)[key] = value;
        assert_undefined(&definition, user);
    }
    // A longer name is another name.
    let mut longer = definition();
    entry(&mut longer, "couplings", "GC")["expression"] = json!("sqrt_m22");
    read(&longer).unwrap();
}

fn assert_undefined(definition: &Value, user: &str) {
    let error = read(definition).unwrap_err().to_string();
    let expected = format!("{user} uses 'sqrt_m2', which the model does not define");
    assert!(error.contains(&expected), "{expected}\n{error}");
}

/// The members of a quartet may write the momentum in different ways, but not different poles.
#[test]
fn a_quartet_has_one_denominator_in_every_spelling() {
    let with_denominator = |denominator: &str, parameter: &str| {
        let mut definition = by_hand();
        let line = entry(&mut definition, "propagators", "G_line");
        line["denominator"] = json!(denominator.replace("m2", parameter));
        read(&definition)
    };
    for momentum in ["P", "P(1)", "P(idx(1,1))"] {
        let denominator = format!("{momentum}^2-m2^2");
        with_denominator(&denominator, "sqrt_m2").unwrap();
        let error = with_denominator(&denominator, "MH")
            .unwrap_err()
            .to_string();
        let expected = "members must have the same propagator denominator";
        assert!(error.contains(expected), "{denominator}: {error}");
    }
}

/// This file has no key. It keeps every value that it states, and the sign of a zero: a saved
/// diagram has the fingerprint of its model, which contains the values.
#[test]
fn a_file_without_the_key_keeps_its_values() {
    let text = include_str!("../../feynkit-generator/tests/fixtures/tt_higgs_nlo_model.json");
    let file: Value = serde_json::from_str(text).unwrap();
    let model = Model::from_json(text).unwrap();
    let mut negative_zeros = 0;
    for stated in file["parameters"].as_array().unwrap() {
        let name = stated["name"].as_str().unwrap();
        let part = |index: usize| stated["value"][index].as_f64().unwrap().to_bits();
        let value = model.parameter(name).unwrap().value.unwrap();
        let bits = [value.re.to_bits(), value.im.to_bits()];
        assert_eq!(bits, [part(0), part(1)], "{name}");
        negative_zeros += usize::from(bits.contains(&(-0.0_f64).to_bits()));
    }
    assert_eq!(negative_zeros, 17);
}

/// All checks hold for the key and for the hand-written parameter. Only the value that a file
/// states for the root of an exact zero is different.
#[test]
fn a_squared_mass_that_is_zero_gives_a_massless_particle() {
    for (definition, root) in [(definition(), 0.0), (by_hand(), 2.0_f64.sqrt())] {
        let assert_massless = |what: &str, model: &Model| {
            let scalar = model.particle("S-").unwrap();
            assert!(scalar.is_massless(model), "{what}");
            let line = model.propagator("S-_line").unwrap();
            assert_eq!(line.denominator, parameter("P").pow(2), "{what}");
            assert_eq!(model.line_form(scalar).unwrap(), LineForm::Mass, "{what}");
            assert!(model.parameter("m2").unwrap().is_zero(), "{what}");
            // The other squared mass stays.
            assert!(!model.particle("T").unwrap().is_massless(model), "{what}");
        };
        let model = read(&scalars(definition.clone())).unwrap();
        let ids = ["S-", "S+", "h"].map(|name| model.particle_id(name).unwrap());
        let square = model.parameter_id("m2").unwrap();
        let mut simplified = model.clone();
        let card = r#"{"m2": [0.0, 0.0], "M2": [9.0, 0.0], "MH": [5.0, 0.0]}"#;
        simplified
            .apply_parameter_card(&ParameterCard::from_json(card).unwrap())
            .unwrap();
        // A value alone leaves the structure as it is.
        assert!(!(simplified.particle("S-").unwrap()).is_massless(&simplified));
        simplified.simplify_zero_values().unwrap();
        let exact = read(&with_exact_zero(scalars(definition.clone()))).unwrap();
        assert_massless("exact", &exact);
        // The value of `m2` in both files is 2. The root from the key follows the proof.
        for (name, expected) in [("m2", 0.0), ("sqrt_m2", root)] {
            let value = exact.parameter(name).unwrap().value;
            assert_eq!(value, Some(ComplexValue::new(expected, 0.0)), "{name}");
        }
        let written = exact.to_json().unwrap();
        assert_same("exact", &Model::from_json(&written).unwrap(), &exact);
        assert_massless("parameter", &model.with_zero_parameters([square]).unwrap());
        assert_massless("value", &simplified);
        let massless = model.with_massless_particles([ids[0]]).unwrap();
        assert_massless("particle", &massless);
        assert_eq!(massless.coupling("GC").unwrap().value, None);
        // An ordinary mass is zeroed itself.
        let massless = model.with_massless_particles([ids[2]]).unwrap();
        assert!(massless.parameter("MH").unwrap().is_zero());
        assert!(!massless.parameter("m2").unwrap().is_zero());

        // `P P/m2` has no massless limit.
        let model = read(&definition).unwrap();
        for error in [
            read(&with_exact_zero(definition)).unwrap_err(),
            model.with_zero_parameters([square]).unwrap_err(),
            (model.with_massless_particles([model.particle_id("V").unwrap()])).unwrap_err(),
        ] {
            let error = error.to_string();
            let start = "propagator 'V_line' of particle 'V' has the numerator '";
            assert!(error.contains(start), "{error}");
            assert!(!error.contains("sqrt_m2"), "{error}");
        }
    }
}

/// A numerator is checked with every parameter that is exactly zero, a mass or not, on every line.
#[test]
fn a_numerator_that_an_exact_zero_makes_infinite_is_refused() {
    let with_numerator = |mut definition: Value, particle: &str, numerator: &str| {
        let line = format!("{particle}_line");
        entry(&mut definition, "propagators", &line)["numerator"] = json!(numerator);
        definition
    };
    for (definition, particle, numerator) in [
        (scalars(by_hand()), "h", "1𝑖*MH^2/sqrt_m2^2"),
        (scalars(by_hand()), "h", "1𝑖*MH^2/m2"),
        (scalars(definition()), "h", "1𝑖*MH^2/m2"),
        (scalars(definition()), "h", "1𝑖*MH^2/m2^(1/2)"),
        (by_hand(), "V", "-1𝑖*(Metric(1,2)-P(1)*P(2)/m2)"),
    ] {
        let definition = with_numerator(definition, particle, numerator);
        let model = read(&definition).unwrap();
        let massless = model.with_massless_particles([model.particle_id("S-").unwrap()]);
        for refused in [massless, read(&with_exact_zero(definition))] {
            let error = refused.unwrap_err().to_string();
            let start = format!(
                "propagator '{particle}_line' of particle '{particle}' has the numerator '"
            );
            assert!(error.contains(&start), "{numerator}: {error}");
        }
    }

    // A value that is zero is no exact zero.
    let mut zero_value = with_numerator(scalars(definition()), "h", "1𝑖*MH^2/m2");
    entry(&mut zero_value, "parameters", "m2")["value"] = json!([0.0, 0.0]);
    read(&zero_value).unwrap();
    // Only known zeros are put into a definition: `M2-MH` with `M2 = MH` is not found.
    for (name, expression) in [("M2", "MH"), ("m2", "M2-MH")] {
        let internal = entry(&mut zero_value, "parameters", name);
        internal["nature"] = json!("internal");
        internal["expression"] = json!(expression);
    }
    let model = read(&zero_value).unwrap();
    assert!(!model.particle("S-").unwrap().is_massless(&model));
    assert!(model.expand_parameters(&parameter("m2")).unwrap().is_zero());
    // The zeros of the check are not stored.
    let finite = with_numerator(scalars(definition()), "h", "1𝑖*(MH^2+m2)");
    let numerator = |definition: &Value| {
        let model = read(definition).unwrap();
        model.propagator("h_line").unwrap().numerator.clone()
    };
    assert_eq!(
        numerator(&with_exact_zero(finite.clone())),
        numerator(&finite)
    );
}

#[test]
fn the_mass_has_the_principal_root_as_its_value() {
    for (square, root) in [
        (json!([4.0, 0.0]), Some(ComplexValue::new(2.0, 0.0))),
        (json!([0.0, 0.0]), Some(ComplexValue::new(0.0, 0.0))),
        (json!([-4.0, 0.0]), Some(ComplexValue::new(0.0, 2.0))),
        (Value::Null, None),
    ] {
        let with_square = |definition: Value| {
            let mut definition = scalars(definition);
            let m2 = entry(&mut definition, "parameters", "m2");
            m2["value"] = square.clone();
            if square.is_null() {
                m2["nature"] = json!("internal");
                m2["expression"] = json!("2*M2");
            }
            definition
        };
        let model = read(&with_square(definition())).unwrap();
        assert_eq!(model.parameter("sqrt_m2").unwrap().value, root, "{square}");
        assert!(!model.particle("S-").unwrap().is_massless(&model));
        // A file that defines the root by hand has to state the same value.
        let mut by_hand = with_square(by_hand());
        let value = root.map(|root| [root.re, root.im]);
        entry(&mut by_hand, "parameters", "sqrt_m2")["value"] = json!(value);
        assert_same("by hand", &model, &read(&by_hand).unwrap());
    }
    // The value 2 that both files state for `m2` does not count if `m2` is exactly zero.
    let model = read(&with_exact_zero(scalars(definition()))).unwrap();
    let mut by_hand = with_exact_zero(scalars(by_hand()));
    entry(&mut by_hand, "parameters", "sqrt_m2")["value"] = json!([0.0, 0.0]);
    assert_same("exact zero by hand", &model, &read(&by_hand).unwrap());
}

/// `expand_couplings` would put a coupling with the name `P` in place of the momentum.
#[test]
fn a_coupling_with_the_name_of_the_momentum_is_refused() {
    let mut definition: Value = serde_json::from_str(&Model::phi4().to_json().unwrap()).unwrap();
    definition["schema_version"] = json!(2);
    entry(&mut definition, "parameters", "mass")["name"] = json!("m2");
    let phi = entry(&mut definition, "particles", "phi");
    phi["mass"] = json!("ZERO");
    phi["mass_squared"] = json!("m2");
    entry(&mut definition, "propagators", "phi_prop")["denominator"] = json!("P^2-m2");
    read(&definition).unwrap();
    let coupling = entry(&mut definition, "couplings", "SCALAR_COUPLING");
    coupling["name"] = json!("P");
    coupling["expression"] = json!("2");
    coupling["value"] = json!([2.0, 0.0]);
    entry(&mut definition, "vertex_rules", "V_SCALAR")["couplings"] = json!([["P"]]);
    assert_eq!(
        read(&definition).unwrap_err().to_string(),
        "coupling name 'P' is not allowed because 'P' is the momentum in propagators and vertices: use another name"
    );
}
