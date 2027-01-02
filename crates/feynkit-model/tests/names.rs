//! The names in the expressions of a model file. A file of version 2 declares them.

mod common;

use std::convert::Infallible;

use common::{entry, push, read, refusals};
use feynkit_model::{
    ComplexValue, EvaluatedValues, EvaluationRequest, Model, ModelError, ModelValidationError,
    ParameterCard,
};
use serde_json::{Value, json};

/// QED with one lepton, an internal parameter, a function and a form factor.
fn definition() -> Value {
    let sm = Model::standard_model();
    let qed = sm.qed_sector([sm.particle_id("e-").unwrap()]).unwrap();
    let mut definition = serde_json::to_value(&qed).unwrap();
    definition["schema_version"] = json!(2);
    definition["vertex_rules"][0]["name"] = json!("VERTEX");
    definition["vertex_rules"][0]["grassmann_order"] = json!([0, 1]);
    definition["lorentz_structures"][0]["name"] = json!("VECTOR");
    definition["vertex_rules"][0]["lorentz_structures"] = json!(["VECTOR"]);
    definition["couplings"][0]["name"] = json!("GC");
    definition["vertex_rules"][0]["couplings"] = json!([["GC"]]);
    let half = json!({
        "name": "half", "lhablock": null, "lhacode": null, "nature": "internal",
        "parameter_type": "real", "value": null, "expression": "ee/2"
    });
    push(&mut definition, "parameters", half);
    let double = json!({"name": "double", "arguments": ["x"], "expression": "2*x"});
    push(&mut definition, "functions", double);
    let factor = json!({"name": "FF", "type": "real", "value": "1"});
    push(&mut definition, "form_factors", factor);
    definition
}

/// The definition with this text in an expression, given by the list, the name and the key.
fn with([list, name, key]: [&str; 3], text: &str) -> Value {
    let mut definition = definition();
    let entry = entry(&mut definition, list, name);
    let is_list = entry[key].is_array();
    entry[key] = if is_list { json!([text]) } else { json!(text) };
    definition
}

const STRUCTURE: [&str; 3] = ["lorentz_structures", "VECTOR", "structure"];
const COLOR: [&str; 3] = ["vertex_rules", "VERTEX", "color_structures"];
const COUPLING: [&str; 3] = ["couplings", "GC", "expression"];
const PARAMETER: [&str; 3] = ["parameters", "half", "expression"];
const FUNCTION: [&str; 3] = ["functions", "double", "expression"];
const FORM_FACTOR: [&str; 3] = ["form_factors", "FF", "value"];
const PROPAGATOR: [&str; 3] = ["propagators", "a_propFeynman", "numerator"];
const DENOMINATOR: [&str; 3] = ["propagators", "a_propFeynman", "denominator"];

/// Every route refuses the file with these texts. Version 1 has no such check.
fn assert_refused(mut definition: Value, texts: &[&str]) {
    for error in refusals(&definition) {
        for text in texts {
            assert!(error.contains(text), "{text}: {error}");
        }
    }
    read(&version_1(&mut definition)).unwrap_or_else(|error| panic!("{texts:?}: {error}"));
}

/// The same file without the keys of version 2.
fn version_1(definition: &mut Value) -> Value {
    definition["schema_version"] = json!(1);
    (definition["vertex_rules"][0].as_object_mut().unwrap()).remove("grassmann_order");
    definition.take()
}

/// A name that the file does not declare, or that it declares in another form.
#[test]
fn an_undeclared_name_is_refused() {
    let missing = "the file does not declare it";
    let form = "it is declared in another form";
    let built_in = "this built-in name has no value in this form";
    let tensor = "a tensor or an index with this name cannot stand here";
    let conjugate = "this function of UFO is read as `conj`, and has one argument";
    let reserved = "this function name is reserved";
    for (place, text, target, reason) in [
        (STRUCTURE, "lab(1)*Gamma(3,1,2)", "lab", missing),
        (STRUCTURE, "y*Gamma(3,1,2)", "y", missing),
        (STRUCTURE, "(1+y^2)*Gamma(3,1,2)", "y", missing),
        // The dimension, not the tensor of this name.
        (STRUCTURE, "(d-4)*Gamma(3,1,2)", "d", missing),
        // No tensors.
        (STRUCTURE, "idx(1,3)*Gamma(3,1,2)", "idx", tensor),
        (STRUCTURE, "dummy(1)*Gamma(3,1,2)", "dummy", tensor),
        (STRUCTURE, "Slash(1/ee)*Gamma(3,1,2)", "Slash", reserved),
        (COUPLING, "1𝑖*Slash(ee)", "Slash", reserved),
        (COUPLING, "complex(0,1)*ee", "complex", reserved),
        (COUPLING, "1𝑖*complex", "complex", missing),
        (COLOR, "y", "y", missing),
        // The tensors of the other kind of structure.
        (STRUCTURE, "f(1,2,3)*Gamma(3,1,2)", "f", tensor),
        (STRUCTURE, "Gamma(3,1,2)*T(3,mu,1)", "T", tensor),
        (
            STRUCTURE,
            "Gamma(3,1,2)*EpsilonBar(1,2,3)",
            "EpsilonBar",
            tensor,
        ),
        (COLOR, "Metric(a,b)", "Metric", tensor),
        (COLOR, "Identity(1,2)*Gamma5(1,2)", "Gamma5", tensor),
        (COLOR, "Identity(1,2)*P(1,2)", "P", tensor),
        (COUPLING, "1𝑖*lab(ee)", "lab", missing),
        (COUPLING, "1𝑖*double(y)", "y", missing),
        // The argument of another entry.
        (COUPLING, "1𝑖*x", "x", missing),
        // A tensor has no place in a coupling.
        (COUPLING, "1𝑖*ee*C(ee)", "C", tensor),
        (PARAMETER, "y*ee", "y", missing),
        (FUNCTION, "x*y", "y", missing),
        // Any name can stand in this namespace.
        (COUPLING, "1𝑖*ee*symbolica::lab", "symbolica::lab", missing),
        (
            COUPLING,
            "1𝑖*complexconjugate*ee",
            "complexconjugate",
            conjugate,
        ),
        (
            STRUCTURE,
            "complexconjugate(ee,half)*Gamma(3,1,2)",
            "complexconjugate",
            conjugate,
        ),
        // A function without its arguments, or with too many.
        (COUPLING, "1𝑖*double*ee", "double", form),
        (COUPLING, "1𝑖*double(ee,half)", "double", form),
        // Without a sign, a product is a function.
        (COUPLING, "1𝑖*ee(1+half)", "ee", form),
        (FUNCTION, "x(1+ee)", "x", form),
        // The matrix is `Gamma`.
        (STRUCTURE, "gamma(3,1,2)", "gamma", built_in),
        (STRUCTURE, "gamma*Gamma(3,1,2)", "gamma", built_in),
        (COLOR, "exp", "exp", built_in),
        (COUPLING, "1𝑖*zeta*ee", "zeta", built_in),
        (COUPLING, "1𝑖*ee*pi(1+half)", "pi", built_in),
        (PARAMETER, "polylog(ee)", "polylog", built_in),
        (PARAMETER, "log(ee,half)", "log", built_in),
        (PARAMETER, "if(ee,half)", "if", built_in),
        (PARAMETER, "atan(ee,half,2)", "atan", built_in),
        // The constant is `pi`.
        (PARAMETER, "pi()", "pi", built_in),
        (PARAMETER, "euler_gamma()", "γ", built_in),
        // The order is no variable, and no name without a value.
        (PARAMETER, "polylog(half,ee)", "polylog", built_in),
        (PARAMETER, "polylog(exp,ee)", "exp", built_in),
        (PARAMETER, "polylog(1+exp,ee)", "exp", built_in),
        (PARAMETER, "polylog(gamma(1,2,3),ee)", "gamma", built_in),
        (PARAMETER, "polylog(der(1,2),ee)", "der", built_in),
        (PARAMETER, "polylog(pi(),ee)", "polylog", built_in),
        (PARAMETER, "polylog(root_var,ee)", "polylog", built_in),
        (
            PARAMETER,
            "polylog(hpl_indices(0,1),ee)",
            "hpl_indices",
            built_in,
        ),
        (PARAMETER, "polygamma(sin,ee)", "polygamma", built_in),
        (PARAMETER, "bessel_j(exp,ee)", "bessel_j", built_in),
        // What the enclosing function has as its first argument, and only there.
        (PARAMETER, "root(x^5-x-ee,0)", "root", built_in),
        (
            PARAMETER,
            "root(root_var^5-root_var-exp,0)",
            "exp",
            built_in,
        ),
        (
            PARAMETER,
            "root(root_var^5-root_var-1,root_var)",
            "root",
            built_in,
        ),
        (PARAMETER, "hpl_at_sixth_root(exp,1)", "exp", built_in),
        (
            PARAMETER,
            "hpl_at_sixth_root(hpl_indices,1)",
            "hpl_at_sixth_root",
            built_in,
        ),
        (
            PARAMETER,
            "hpl_at_sixth_root(root_var,1)",
            "hpl_at_sixth_root",
            built_in,
        ),
        (
            PARAMETER,
            "hpl_at_sixth_root(gpl_letters(1),1)",
            "gpl_letters",
            built_in,
        ),
        (
            PARAMETER,
            "hpl_at_sixth_root(1+hpl_indices(1),1)",
            "hpl_at_sixth_root",
            built_in,
        ),
        (
            PARAMETER,
            "hpl_at_sixth_root(hpl_indices(0,exp),1)",
            "exp",
            built_in,
        ),
        (
            PARAMETER,
            "hpl_at_sixth_root(hpl_indices(0,ee),1)",
            "hpl_at_sixth_root",
            built_in,
        ),
        (
            PARAMETER,
            "hpl_at_sixth_root(hpl_indices(0,1),exp)",
            "exp",
            built_in,
        ),
        (
            PARAMETER,
            "hpl_at_sixth_root(2,1)",
            "hpl_at_sixth_root",
            built_in,
        ),
        (PARAMETER, "gpl_at_one(2)", "gpl_at_one", built_in),
        (PARAMETER, "gpl_at_one(exp)", "exp", built_in),
        (
            PARAMETER,
            "gpl_at_one(gpl_letters(2,ee))",
            "gpl_at_one",
            built_in,
        ),
        (PARAMETER, "arg(ee)", "arg", built_in),
    ] {
        // Symbolica prints the constant as one character.
        let target = if target == "pi" { "𝜋" } else { target };
        let has = format!("'{}' has '", place[1]);
        let name = format!("{target}', but {reason}");
        assert_refused(with(place, text), &[place[2], &has, &name]);
    }
}

/// Nothing would see the orders of a coupling in the expression of another entry. The symbol of a
/// coupling is searched for in a diagram, also in an index.
#[test]
fn a_coupling_in_an_expression_is_refused() {
    for coupling in ["GC_2", "complexconjugate"] {
        let other = json!({"name": coupling, "expression": "1𝑖*ee", "orders": [], "value": null});
        for (place, text) in [
            (COUPLING, "1𝑖*ee+GC_2"),
            (PARAMETER, "GC_2/2"),
            (FUNCTION, "x*GC_2"),
            (FORM_FACTOR, "GC_2"),
            (STRUCTURE, "GC_2*Gamma(3,1,2)"),
            (STRUCTURE, "Gamma(3,1,2)*Metric(GC_2,4)"),
            (STRUCTURE, "Gamma(mu(GC_2),1,2)*Metric(mu(GC_2),3)"),
            (COLOR, "GC_2"),
            (PROPAGATOR, "GC_2"),
            (PROPAGATOR, "1𝑖*polylog(GC_2,2)"),
            (DENOMINATOR, "P(1)^2-GC_2"),
        ] {
            let mut definition = with(place, &text.replace("GC_2", coupling));
            push(&mut definition, "couplings", other.clone());
            let reason = if text.contains("(GC_2,4)") || text.contains("mu(GC_2)") {
                "an index cannot have a name that the file declares"
            } else {
                "no expression can have a coupling"
            };
            let expected = format!("'{}' has '{coupling}', but {reason}", place[1]);
            assert_refused(definition, &[&expected]);
        }
    }
    // The momentum of a propagator is not the coupling of this name.
    let mut definition = definition();
    let other = json!({"name": "P", "expression": "1𝑖*ee", "orders": [], "value": null});
    push(&mut definition, "couplings", other);
    entry(&mut definition, "propagators", "a_propFeynman")["denominator"] = json!("P(1)^2");
    read(&definition).unwrap();
}

/// A number can hide a name from every check, or have no value.
#[test]
fn a_number_with_names_or_without_a_value_is_refused() {
    let hidden = "a number hides the names in it";
    let places = [STRUCTURE, COLOR, COUPLING, PARAMETER, FUNCTION, FORM_FACTOR];
    for place in [&places[..], &[PROPAGATOR]].concat() {
        for text in ["coeff(1/ee)", "coeff(y)", "1/0", "0/0", "1/0.0"] {
            let definition = with(place, text);
            let is_number = !text.starts_with("coeff");
            if place == PROPAGATOR && is_number {
                read(&definition).unwrap_or_else(|error| panic!("{text}: {error}"));
                continue;
            }
            let reason = if is_number {
                "a number needs a value"
            } else {
                hidden
            };
            assert_refused(definition, &[place[1], reason]);
        }
    }
    for (place, text, reason) in [
        (STRUCTURE, "Gamma(3,1,2)*Metric(coeff(ee),4)", hidden),
        (COUPLING, "1𝑖*polylog(2,coeff(1/ee))", hidden),
        (COUPLING, "1𝑖*polylog(2,1/0)", "a number needs a value"),
    ] {
        assert_refused(with(place, text), &[reason]);
    }
}

/// A model is written without `UFO::`, and the built-in symbol would be read in place of the name.
#[test]
fn a_built_in_name_with_a_prefix_is_refused() {
    for (place, text) in [
        (COUPLING, "1𝑖*UFO::gamma(ee)"),
        (COUPLING, "1𝑖*UFO::{}::gamma(ee)"),
        (PARAMETER, "UFO::pi*ee"),
        (PROPAGATOR, "1𝑖*UFO::pi"),
        (FORM_FACTOR, "UFO::pi"),
        (STRUCTURE, "Gamma(3,1,2)*Metric(UFO::pi,4)"),
        (COUPLING, "UFO::𝑖*ee"),
        (PROPAGATOR, "1𝑖*UFO::𝑖"),
        (FORM_FACTOR, "UFO::𝑖"),
        (STRUCTURE, "Gamma(3,1,2)*Metric(UFO::𝑖,4)"),
        // Other names of a built-in symbol, and its own.
        (COUPLING, "1𝑖*UFO::euler_gamma"),
        (COUPLING, "1𝑖*UFO::𝜋"),
        (COUPLING, "1𝑖*UFO::𝑒"),
        (PROPAGATOR, "1𝑖*UFO::euler_gamma"),
        (FORM_FACTOR, "UFO::root_var"),
        (STRUCTURE, "Gamma(3,1,2)*Metric(UFO::euler_gamma,4)"),
    ] {
        let mut definition = with(place, text);
        push(&mut definition, "functions", function("gamma", "z", None));
        assert_refused(
            definition,
            &[place[1], "this name is built in: write it without `UFO::`"],
        );
    }
    // These signs stand for infinite and undefined numbers, and for no name.
    for text in ["1𝑖*UFO::∞", "1𝑖*UFO::⧞", "1𝑖*UFO::¿"] {
        let error = read(&with(COUPLING, text)).unwrap_err().to_string();
        assert!(error.contains("could not parse"), "{text}: {error}");
    }
}

/// A mass that is zero is replaced in the whole propagator, also in an index. A name of the file is
/// no name of an index in any expression.
#[test]
fn an_index_with_a_declared_name_is_refused() {
    let reason = "but an index cannot have a name that the file declares: rename one of them";
    for name in ["MV", "P", "dummy", "half", "double", "FF", "sec"] {
        for (place, text) in [
            (PROPAGATOR, "1𝑖*Metric(1,NAME)*Metric(NAME,2)"),
            (PROPAGATOR, "1𝑖*Metric(1,mu(NAME))*Metric(mu(NAME),2)"),
            (PROPAGATOR, "1𝑖*spenso::mink(4,idx(1,NAME))"),
            (PROPAGATOR, "1𝑖*spenso::mink(4,dummy(NAME))"),
            (STRUCTURE, "Gamma(NAME,1,2)*Metric(NAME,3)"),
            (STRUCTURE, "Gamma(NAME(1),1,2)*Metric(NAME(1),3)"),
            (COLOR, "Identity(1,NAME)*Identity(NAME,1)"),
        ] {
            let mut definition = with(place, &text.replace("NAME", name));
            if name == "sec" {
                push(&mut definition, "functions", function(name, "x", None));
            }
            if ["MV", "P", "dummy"].contains(&name) {
                // Without the parameter, it is the name of an index.
                read(&definition).unwrap();
                push(&mut definition, "parameters", external(name, 1.0));
                entry(&mut definition, "particles", "a")["mass"] = json!(name);
            }
            assert_refused(definition, &[place[1], &format!("'{name}', {reason}")]);
        }
    }
    // These two go when the function is replaced.
    for name in ["GC", "half"] {
        let text = format!("Gamma(mu,1,2)*Metric(mu,3+complexconjugate({name})-conj({name}))");
        assert_refused(with(STRUCTURE, &text), &[&format!("'{name}', {reason}")]);
    }
    let text = "Gamma(3+complexconjugate*(complexconjugate(1)-1),1,2)";
    let name = "complexconjugate";
    let coupling = json!({"name": name, "expression": "1𝑖*ee", "orders": [], "value": null});
    for (list, new) in [("couplings", coupling), ("parameters", external(name, 1.0))] {
        let mut definition = with(STRUCTURE, text);
        push(&mut definition, list, new);
        assert_refused(definition, &[&format!("'{name}', {reason}")]);
    }
    // Another symbol than the parameter `half`.
    let other = "Gamma(symbolica::half,1,2)*Metric(symbolica::half,3)";
    read(&with(STRUCTURE, other)).unwrap();
}

/// The model keeps `mu(1)`, with or without the function in the file.
#[test]
fn an_index_can_have_the_conjugate_of_a_number() {
    for (place, text) in [
        (STRUCTURE, "Gamma(mu(CALL),1,2)*Metric(mu(CALL),3)"),
        (COLOR, "Identity(1,mu(CALL))*Identity(mu(CALL),1)"),
        (PROPAGATOR, "1𝑖*Metric(1,mu(CALL))*Metric(mu(CALL),2)"),
    ] {
        for declared in [false, true] {
            let file = |number: &str| {
                let mut definition = with(place, &text.replace("CALL", number));
                if declared {
                    let conjugate = function("complexconjugate", "z", None);
                    push(&mut definition, "functions", conjugate);
                }
                read(&definition).unwrap()
            };
            let model = file("complexconjugate(1)");
            assert_eq!(model.fingerprint(), file("1").fingerprint(), "{text}");
        }
    }
}

/// The propagator of a massive vector in the unitary gauge, as a UFO model has it. Its numerator
/// has no value at the mass 0.
#[test]
fn a_vector_that_becomes_massless_is_accepted() {
    let mut definition = with(PROPAGATOR, "1𝑖*(-Metric(1,2)+P(1)*P(2)/MV^2)");
    push(&mut definition, "parameters", external("MV", 1.0));
    entry(&mut definition, "particles", "a")["mass"] = json!("MV");
    let model = read(&definition).unwrap();
    let vector = model.particle_id("a").unwrap();
    let mass = model.parameter_id("MV").unwrap();
    // The card of a restriction has the value 0.
    entry(&mut definition, "parameters", "MV")["value"] = json!([0.0, 0.0]);
    let mut simplified = read(&definition).unwrap();
    simplified.simplify_zero_values().unwrap();
    for rebuilt in [
        model.with_zero_parameters([mass]).unwrap(),
        model.with_massless_particles([vector]).unwrap(),
        simplified,
    ] {
        let numerator = &rebuilt.propagator("a_propFeynman").unwrap().numerator;
        assert!(!numerator.to_string().contains("P("), "{numerator}");
        let again = read(&serde_json::to_value(&rebuilt).unwrap()).unwrap();
        assert_eq!(again.fingerprint(), rebuilt.fingerprint());
    }
}

fn external(name: &str, value: f64) -> Value {
    json!({
        "name": name, "lhablock": "OTHER", "lhacode": [1], "nature": "external",
        "parameter_type": "real", "value": [value, 0.0], "expression": null
    })
}

fn function(name: &str, argument: &str, expression: Option<&str>) -> Value {
    json!({"name": name, "arguments": [argument], "expression": expression})
}

/// One name for two entries would give one of them the value of the other.
#[test]
fn a_name_of_two_entries_is_refused() {
    let coupling =
        |name: &str| json!({"name": name, "expression": "7", "orders": [], "value": null});
    let factor = |name: &str| json!({"name": name, "type": "real", "value": "1"});
    for (list, expected, new) in [
        (
            "couplings",
            "a parameter and a coupling have the name 'ee'",
            coupling("ee"),
        ),
        (
            "functions",
            "a parameter and a model function have the name 'ee'",
            function("ee", "x", Some("x")),
        ),
        (
            "functions",
            "a parameter and a model function have the name 'ee'",
            function("UFO::ee", "x", None),
        ),
        (
            "functions",
            "a coupling and a model function have the name 'GC'",
            function("GC", "x", Some("x")),
        ),
        (
            "form_factors",
            "a parameter and a form factor have the name 'half'",
            factor("half"),
        ),
        (
            "form_factors",
            "a coupling and a form factor have the name 'GC'",
            factor("GC"),
        ),
        (
            "form_factors",
            "a model function and a form factor have the name 'double'",
            factor("double"),
        ),
        (
            "form_factors",
            "a model function and a form factor have the name 'double'",
            factor("UFO::double"),
        ),
        (
            "functions",
            "duplicate model function name 'double'",
            function("UFO::double", "x", Some("x")),
        ),
        (
            "form_factors",
            "duplicate form factor name 'FF'",
            factor("UFO::FF"),
        ),
    ] {
        let mut definition = definition();
        push(&mut definition, list, new);
        assert_refused(definition, &[expected]);
    }
}

/// The name of an entry or of an argument that would be read as something else.
#[test]
fn a_name_without_its_own_symbol_is_refused() {
    let not_plain = "is built in, such as `pi` and `gamma`, or not plain";
    let tensor = "is that of a tensor or an index";
    let library = "is built in: set `expression` to null";
    let coupling =
        |name: &str| json!({"name": name, "expression": "1𝑖*ee", "orders": [], "value": null});
    let factor = |name: &str, value| json!({"name": name, "type": "real", "value": value});
    let mut cases = Vec::new();
    for name in ["gamma", "pi", "sec", "zeta", "UFO::g", "a::g"] {
        cases.push((
            "parameters",
            "parameter",
            external(name, 7.0),
            name,
            not_plain,
        ));
        cases.push(("couplings", "coupling", coupling(name), name, not_plain));
    }
    for (name, target, reason) in [
        ("symbolica::gammas", "symbolica::gammas", not_plain),
        ("UFO::{}::sec", "{}::sec", not_plain),
        ("UFO::{}::g", "{}::g", not_plain),
        ("C", "C", tensor),
        ("UFO::P", "P", tensor),
        ("idx", "idx", tensor),
    ] {
        let body = function(name, "x", Some("2*x"));
        cases.push(("functions", "model function", body, target, reason));
        for value in [Some("2"), None] {
            let factor = factor(name, value);
            cases.push(("form_factors", "form factor", factor, target, reason));
        }
    }
    let conjugate = "is that of the conjugate: only a function can have it";
    for (name, reason) in [
        ("Slash", "is read as a matrix in `Slash(P)`"),
        ("complex", "is read as a complex number"),
        ("complexconjugate", conjugate),
    ] {
        let body = function(name, "x", Some("2*x"));
        cases.push(("functions", "model function", body, name, reason));
        let factor = factor(name, Some("2"));
        cases.push(("form_factors", "form factor", factor, name, reason));
    }
    let mut pair = function("complexconjugate", "x", None);
    pair["arguments"] = json!(["x", "y"]);
    let name = "complexconjugate";
    cases.push(("functions", "model function", pair, name, conjugate));
    for (name, target) in [
        ("gamma", "gamma"),
        ("symbolica::gamma", "gamma"),
        ("UFO::sec", "sec"),
    ] {
        let factor = factor(name, Some("2"));
        cases.push(("form_factors", "form factor", factor, target, not_plain));
        // UFO defines `sec` with an expression, but the built-in function would be used.
        let body = function(name, "x", Some("1/cos(x)"));
        cases.push(("functions", "model function", body, target, library));
    }
    // The same symbol, but not the name.
    for name in [
        "(sec)",
        " sec",
        "sec ",
        "1*sec",
        "sec^1",
        "0+sec",
        "sec+0*GC",
        "math.sqrt",
        "symbolica::{}::sec",
        "symbolica::symbolica::sec",
        "symbolica::UFO::sec",
    ] {
        let library = function(name, "x", None);
        cases.push(("functions", "model function", library, name, not_plain));
    }
    let library = function("UFO::symbolica::sec", "x", None);
    let name = "symbolica::sec";
    cases.push(("functions", "model function", library, name, not_plain));
    // A constant is no function, and `sec` needs its argument.
    for (name, target) in [
        ("pi", "pi"),
        ("symbolica::pi", "pi"),
        ("𝜋", "𝜋"),
        ("math.pi", "math.pi"),
        ("euler_gamma", "euler_gamma"),
        ("sec", "sec"),
    ] {
        for body in [None, Some("3")] {
            let mut constant = function(name, "x", body);
            constant["arguments"] = json!([]);
            cases.push(("functions", "model function", constant, target, not_plain));
        }
    }
    let coupling = function("g", "GC", Some("2*GC"));
    let reason = "of an argument is that of a coupling or the regulator";
    cases.push(("functions", "model function", coupling, "GC", reason));
    // Symbolica reads `cos(arg(x))` as `cos(x)`, and `sec` has one argument.
    let mut secant = function("sec", "x", None);
    secant["arguments"] = json!(["x", "y"]);
    for (function, target) in [
        (function("arg", "x", None), "arg"),
        (secant, "sec"),
        (function("g", "gamma", Some("gamma^2")), "gamma"),
        (function("g", "UFO::pi", None), "pi"),
        (function("g", "x_", Some("2*x_")), "x_"),
    ] {
        cases.push(("functions", "model function", function, target, not_plain));
    }
    let mut twice = function("g", "x", Some("2*x"));
    twice["arguments"] = json!(["x", "UFO::x"]);
    let reason = "stands twice among the arguments";
    cases.push(("functions", "model function", twice, "x", reason));
    for (list, kind, new, target, reason) in cases {
        // The error has the name without its namespace. `g` has an argument with this name.
        let owner = if new["name"] == "g" { "g" } else { target };
        let expected = format!("{kind} '{owner}': the name '{target}' {reason}");
        let mut definition = definition();
        push(&mut definition, list, new);
        assert_refused(definition, &[&expected]);
    }
}

/// A line with the mass `UFO::ZERO` is massless, whatever the model declares.
#[test]
fn only_a_parameter_has_the_name_zero() {
    let text = definition().to_string().replace("\"ZERO\"", "\"W0\"");
    let definition: Value = serde_json::from_str(&text).unwrap();
    read(&definition).unwrap();
    let coupling = json!({"name": "ZERO", "expression": "7", "orders": [], "value": null});
    let factor = json!({"name": "ZERO", "type": "real", "value": "1"});
    let zero = "is that of the parameter that is zero";
    for (list, owner, new) in [
        ("couplings", "coupling 'ZERO'", coupling),
        ("form_factors", "form factor 'ZERO'", factor),
        (
            "functions",
            "model function 'ZERO'",
            function("UFO::ZERO", "x", Some("x")),
        ),
        (
            "functions",
            "model function 'g'",
            function("g", "ZERO", Some("2*ZERO")),
        ),
    ] {
        let mut definition = definition.clone();
        push(&mut definition, list, new);
        assert_refused(definition, &[&format!("{owner}: the name 'ZERO' {zero}")]);
    }
}

/// Its value would be replaced by 0 without a message.
#[test]
fn a_parameter_with_the_name_zero_is_zero() {
    let zero = |nature: &str, value: Value, expression: Value| {
        let mut definition = definition();
        let entry = entry(&mut definition, "parameters", "ZERO");
        entry["nature"] = json!(nature);
        entry["value"] = value;
        entry["expression"] = expression;
        definition
    };
    let (none, null) = (json!([0.0, 0.0]), Value::Null);
    for accepted in [
        zero("external", none.clone(), null.clone()),
        zero("internal", none.clone(), null.clone()),
        zero("internal", null.clone(), json!("0")),
        zero("internal", none.clone(), json!("0")),
    ] {
        let mut model = read(&accepted).unwrap();
        // No later way gives it another value.
        let value = ComplexValue::new(5.0, 0.0);
        let card = ParameterCard::from_iter([("ZERO".to_owned(), value)]);
        let error = model.apply_parameter_card(&card).unwrap_err().to_string();
        assert!(error.contains("ZERO"), "{error}");
        let evaluated = |request: EvaluationRequest| {
            let internal = request.internal_parameters.iter();
            let couplings = request.couplings.iter();
            Ok::<_, Infallible>(EvaluatedValues {
                internal_parameters: internal
                    .map(|it| (it.name.clone(), value))
                    .chain([("ZERO".to_owned(), value)])
                    .collect(),
                couplings: couplings.map(|it| (it.name.clone(), value)).collect(),
            })
        };
        let error = model.recompute_with(&mut { evaluated }).unwrap_err();
        assert!(error.to_string().contains("ZERO"), "{error}");
        let zero = model.parameter("ZERO").unwrap().value;
        assert_eq!(zero, Some(ComplexValue::new(0.0, 0.0)));
    }
    let five = json!([5.0, 0.0]);
    for refused in [
        zero("external", five.clone(), null.clone()),
        zero("external", json!([0.0, 5.0]), null.clone()),
        zero("internal", five, null.clone()),
        zero("internal", null.clone(), json!("5")),
        zero("internal", null, json!("ee")),
        zero("internal", none, json!("ee")),
    ] {
        let fields = "set its `value` to [0,0] and its `expression` to";
        let expected = format!("parameter 'ZERO': the name 'ZERO' is read as 0: {fields}");
        assert_refused(refused, &[&expected]);
    }
}

/// `P` is the momentum in a propagator, and anywhere else a parameter as others.
#[test]
fn a_parameter_with_the_name_of_the_momentum_is_not_in_a_propagator() {
    for (place, text) in [
        (DENOMINATOR, "P^2-ee^2"),
        (DENOMINATOR, "P(1)^2-P"),
        (PROPAGATOR, "1𝑖*(1+P)*Metric(1,2)"),
        (PROPAGATOR, "1𝑖*Slash(P)"),
    ] {
        let mut definition = with(place, text);
        // Without the parameter, it is the momentum.
        read(&definition).unwrap();
        push(&mut definition, "parameters", external("P", 3.0));
        let reason = "'P', but a propagator has its momentum in this name";
        assert_refused(definition, &[place[1], reason]);
    }
}

/// One built-in function in two entries, or with the name of another entry.
#[test]
fn a_built_in_function_has_one_entry() {
    for (list, first, second, expected) in [
        (
            "functions",
            function("sec", "z", None),
            function("symbolica::sec", "z", None),
            "duplicate model function name 'sec'",
        ),
        (
            "functions",
            function("UFO::sec", "z", None),
            function("sec", "z", None),
            "duplicate model function name 'sec'",
        ),
        (
            "couplings",
            json!({"name": "sec", "expression": "7", "orders": [], "value": null}),
            function("sec", "z", Some("1/cos(z)")),
            "coupling 'sec': the name 'sec' is built in, such as `pi`",
        ),
    ] {
        let mut definition = definition();
        push(&mut definition, list, first);
        push(&mut definition, "functions", second);
        let error = read(&definition).unwrap_err().to_string();
        assert!(error.contains(expected), "{expected}: {error}");
    }
}

/// The names are checked before a parameter that is zero takes them away.
#[test]
fn a_name_that_vanishes_is_checked() {
    let zero = |name: &str| {
        let mut parameter = external(name, 0.0);
        parameter["nature"] = json!("internal");
        parameter["value"] = Value::Null;
        parameter["expression"] = json!("0");
        parameter
    };
    for (text, reason) in [
        ("MV*GC", "'GC', but no expression can have a coupling"),
        ("MV*coeff(1/ee)", "a number hides the names in it"),
        ("MV*UFO::pi", "this name is built in"),
        ("MV*Bar(1)", "Bar"),
    ] {
        let mut definition = with(PROPAGATOR, &format!("1𝑖*(1+{text})"));
        push(&mut definition, "parameters", zero("MV"));
        entry(&mut definition, "particles", "a")["mass"] = json!("MV");
        assert_refused(definition, &["a_propFeynman", reason]);
    }
    // Without a parameter `ZERO`, an internal parameter that is zero has the expression 0.
    let missing = "but the file does not declare it";
    let text = definition().to_string().replace("\"ZERO\"", "\"W0\"");
    let mut definition: Value = serde_json::from_str(&text).unwrap();
    *entry(&mut definition, "parameters", "W0") = zero("W0");
    let mut reserved = definition.clone();
    entry(&mut reserved, "couplings", "GC")["expression"] = json!("1𝑖*ZERO(ee)");
    assert_refused(reserved, &["'ZERO', but this function name is reserved"]);
    let half = entry(&mut definition, "parameters", "half");
    half["expression"] = json!("W0*typo");
    assert_refused(
        definition,
        &["`expression` of parameter 'half' has 'typo'", missing],
    );
    // The reader replaces the first one by the second one.
    for place in [STRUCTURE, COLOR, COUPLING, PARAMETER, FUNCTION] {
        let built_in = "this built-in name has no value in this form";
        for (name, reason) in [("typo", missing), ("gamma", built_in)] {
            let text = format!("ee+complexconjugate({name})-conj({name})");
            assert_refused(with(place, &text), &[place[1], name, reason]);
        }
    }
}

/// `1/complexconjugate(0)` is no number before the function is replaced, and has no value after it.
#[test]
fn a_value_is_searched_for_after_the_conjugate_is_replaced() {
    let conjugate = function("complexconjugate", "z", None);
    for place in [STRUCTURE, COLOR, COUPLING, PARAMETER, FUNCTION, FORM_FACTOR] {
        let is_form_factor = place == FORM_FACTOR;
        for declared in [false, true] {
            let file = |text: &str| {
                let mut definition = with(place, text);
                if declared {
                    push(&mut definition, "functions", conjugate.clone());
                }
                definition
            };
            for text in ["1/complexconjugate(0)", "0^complexconjugate(-1)"] {
                assert_refused(file(text), &[place[1], "a number needs a value"]);
            }
            let built_in = "this built-in name has no value in this form";
            for text in ["polylog(complexconjugate(ee),ee)", "complexconjugate(exp)"] {
                if is_form_factor {
                    read(&file(text)).unwrap();
                } else {
                    assert_refused(file(text), &[place[1], built_in]);
                }
            }
            let model = read(&file("polylog(complexconjugate(2),ee)")).unwrap();
            let expected = read(&file("polylog(2,ee)")).unwrap();
            assert_eq!(model.fingerprint(), expected.fingerprint());
            read(&serde_json::to_value(&model).unwrap()).unwrap();
        }
    }
}

/// An earlier model with a parameter of this name gives the symbol a printer. This does not change how
/// a later file is read.
#[test]
fn the_conjugate_does_not_depend_on_an_earlier_model() {
    Model::register_parameter_display("complexconjugate", None, None, None).unwrap();
    let model = read(&with(COUPLING, "1𝑖*complexconjugate(ee)")).unwrap();
    let expected = read(&with(COUPLING, "1𝑖*conj(ee)")).unwrap();
    let expression = |model: &Model| model.coupling("GC").unwrap().expression.clone();
    assert_eq!(expression(&model), expression(&expected));
}

/// In every expression, with or without the function in the file. The UFO importer writes it without
/// an expression, so a call would have no value. Version 1 keeps the call in structures, propagators,
/// functions and form factors.
#[test]
fn the_function_of_ufo_is_the_conjugate_in_every_expression() {
    for (place, text) in [
        (STRUCTURE, "CALL(ee)*Gamma(3,1,2)"),
        (COLOR, "double(CALL(ee))"),
        (COUPLING, "1𝑖*CALL(ee)*double(CALL(half))"),
        (PARAMETER, "CALL(ee)/2"),
        (FUNCTION, "x*CALL(x)+CALL(CALL(ee))"),
        (FORM_FACTOR, "1/(1+CALL(ee))"),
        (PROPAGATOR, "-1𝑖*Metric(1,2)*CALL(ee)"),
        (DENOMINATOR, "P(1)^2-ee*CALL(ee)"),
    ] {
        for name in [
            None,
            Some("complexconjugate"),
            Some("UFO::complexconjugate"),
        ] {
            let file = |call: &str| {
                let mut definition = with(place, &text.replace("CALL", call));
                if let Some(name) = name {
                    push(&mut definition, "functions", function(name, "z", None));
                }
                read(&definition).unwrap_or_else(|error| panic!("{text}: {error}"))
            };
            let (model, expected) = (file("complexconjugate"), file("conj"));
            assert_eq!(model.fingerprint(), expected.fingerprint(), "{text}");
            let written = |model: &Model| {
                let [list, name, key] = place;
                let mut written = serde_json::to_value(model).unwrap();
                entry(&mut written, list, name)[key].to_string()
            };
            let written_2 = written(&model);
            assert!(written_2.contains("conj("), "{text}: {written_2}");
            if ![COUPLING, PARAMETER].contains(&place) {
                let mut definition = with(place, &text.replace("CALL", "complexconjugate"));
                let written_1 = written(&read(&version_1(&mut definition)).unwrap());
                assert!(
                    written_1.contains("complexconjugate("),
                    "{text}: {written_1}"
                );
            }
        }
    }
}

/// Then the file has no function of this name.
#[test]
fn a_parameter_can_have_the_name_of_the_conjugate() {
    // The Standard Model can call the function.
    let text = definition()
        .to_string()
        .replace("complexconjugate(", "conj(");
    let mut definition: Value = serde_json::from_str(&text).unwrap();
    push(
        &mut definition,
        "parameters",
        external("complexconjugate", 1.0),
    );
    read(&definition).unwrap();
    entry(&mut definition, "couplings", "GC")["expression"] = json!("1𝑖*complexconjugate(ee)");
    let error = read(&definition).unwrap_err().to_string();
    assert!(error.contains("it is declared in another form"), "{error}");
}

/// Names that are declared or built in, and those of indices. Propagators and form factors can have
/// every name.
#[test]
fn a_declared_name_is_accepted() {
    for (place, text) in [
        (STRUCTURE, "double(ee)*half*Gamma(3,1,2)"),
        (STRUCTURE, "sqrt(2)*pi*Gamma(3,1,2)"),
        (STRUCTURE, "Gamma(mu,1,2)*Metric(mu,3)"),
        (STRUCTURE, "P*cos(P)*double(P)*P(-1,1)*P(-1,2)*P(3,1)"),
        (COUPLING, "1𝑖*P*ee"),
        (STRUCTURE, "Gamma(mu(7),1,2)*Metric(mu(7),3)"),
        (STRUCTURE, "Gamma(gamma,1,2)*Metric(gamma,3)"),
        (STRUCTURE, "FF*FF(P(1,3)*P(1,3))*Gamma(3,1,2)"),
        (COLOR, "half"),
        (COUPLING, "1𝑖*double(half)*complexconjugate(ee)*re(ee)"),
        (COUPLING, "1𝑖*UFO::{}::ee*UFO::{}::double(ee)"),
        (COUPLING, "1𝑖*symbolica::gamma(ee)*sec(ee)*myF(ee)*FF"),
        (
            COUPLING,
            "1𝑖*(log(ee)+sin(ee)+cos(ee)+abs(ee)+conj(ee)+tan(ee)+euler_gamma+e)",
        ),
        (
            COUPLING,
            "1𝑖*(polylog(2,ee)+polygamma(1,ee)+zeta(3+ee)+erf(ee))",
        ),
        (COUPLING, "1𝑖*if(ee,half,2)*atan(ee)*atan(ee,half)"),
        (COUPLING, "1𝑖*ee*hpl_at_sixth_root(hpl_indices(0,1),1)"),
        (COUPLING, "1𝑖*ee*gpl_at_one(gpl_letters(2,3))"),
        (COUPLING, "1𝑖*ee*root(x^5-x-1,0)"),
        (COUPLING, "1𝑖*ee*root(root_var^5-root_var-sqrt(2),0)"),
        (COUPLING, "1𝑖*ee*polylog(sqrt(4),ee)"),
        (FUNCTION, "x*conj(ee)"),
        (PARAMETER, "exp(double(ee))"),
        (FUNCTION, "x*ee"),
        (FORM_FACTOR, "y*lab(y)"),
        (PROPAGATOR, "1𝑖*y*lab(1)*gamma"),
        (PROPAGATOR, "1𝑖*complex(1,y)*Slash(y)"),
        (DENOMINATOR, "P(1)^2-y"),
    ] {
        let mut definition = with(place, text);
        // The functions that UFO defines. Those with a built-in name have no expression here.
        for name in ["complexconjugate", "re", "im", "sec", "asec", "csc", "acsc"] {
            push(&mut definition, "functions", function(name, "z", None));
        }
        let function = function("UFO::myF", "UFO::z", Some("2*z"));
        push(&mut definition, "functions", function);
        for name in ["f", "C", "T", "e", "P"] {
            push(&mut definition, "parameters", external(name, 1.0));
        }
        let model = read(&definition).unwrap_or_else(|error| panic!("{text}: {error}"));
        let again = Model::from_json(&model.to_json().unwrap());
        let again = again.unwrap_or_else(|error| panic!("{text}: {error}"));
        assert_eq!(again.fingerprint(), model.fingerprint(), "{text}");
    }
}

/// Grouping and the Python binding compare the names of a model with symbols.
#[test]
fn a_model_of_version_2_has_the_names_of_its_symbols() {
    let file = |version: u32, [library, function_name, argument, factor]: [&str; 4]| {
        let mut definition = serde_json::to_value(Model::phi4()).unwrap();
        definition["schema_version"] = json!(version);
        definition["functions"] = json!([
            function(library, "z", None),
            function(function_name, argument, Some("2*x")),
        ]);
        definition["form_factors"] = json!([{"name": factor, "type": "real", "value": "1"}]);
        read(&definition).unwrap()
    };
    let names = |model: &Model| -> Vec<String> {
        let functions = model.functions().iter();
        let arguments = functions.flat_map(|it| it.arguments.clone());
        (model.scalar_names().map(|(_, name)| name.to_owned()))
            .chain(arguments)
            .collect()
    };
    let bare = file(2, ["sec", "myF", "x", "FF"]);
    let parameters = ["ZERO", "mass", "lam", "SCALAR_COUPLING"];
    let own = ["sec", "myF", "FF", "z", "x"];
    assert_eq!(names(&bare), [&parameters[..], &own].concat());
    for prefixed in [
        ["UFO::sec", "UFO::myF", "UFO::x", "UFO::FF"],
        ["symbolica::sec", "myF", "UFO::x", "FF"],
    ] {
        let model = file(2, prefixed);
        assert_eq!(names(&model), names(&bare));
        assert_eq!(model.fingerprint(), bare.fingerprint());
        assert_eq!(model.function("myF").unwrap().arguments, ["x"]);
        assert_eq!(model.form_factor("FF").unwrap().name, "FF");
    }
    // Version 1 keeps them as they are.
    let version_1 = file(1, ["UFO::sec", "UFO::myF", "UFO::x", "UFO::FF"]);
    let own = ["UFO::sec", "UFO::myF", "UFO::FF", "z", "UFO::x"];
    assert_eq!(names(&version_1), [&parameters[..], &own].concat());
}

/// The built-in models as files of version 2.
#[test]
fn the_built_in_models_declare_their_names() {
    for model in [
        Model::standard_model(),
        Model::qcd(),
        Model::qed(),
        Model::electroweak(),
        Model::qcd_qed(),
        Model::yang_mills(),
        Model::phi3(),
        Model::phi4(),
        Model::phi_3_4(),
        Model::scalar_qed(),
    ] {
        let mut file = serde_json::to_value(&model).unwrap();
        file["schema_version"] = json!(2);
        // The error names the orders of the legs that version 1 reads.
        if let Err(error) = read(&file) {
            let ModelError::Validation(ModelValidationError::MissingGrassmannOrders { rules }) =
                error
            else {
                panic!("{}: {error}", model.name());
            };
            for rule in file["vertex_rules"].as_array_mut().unwrap() {
                let missing = rules.iter().find(|(name, _)| rule["name"] == *name);
                if let Some((_, order)) = missing {
                    rule["grassmann_order"] = json!(order.as_ref().unwrap());
                }
            }
        }
        let version_2 = read(&file).unwrap_or_else(|error| panic!("{}: {error}", model.name()));
        assert_eq!(version_2.vertex_rules().len(), model.vertex_rules().len());
    }
}
