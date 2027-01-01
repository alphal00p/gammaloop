//! Names in a model file that are read as something else than the file means.

use feynkit_model::{Model, ModelError, ModelValidationError};
use serde_json::{Value, json};
use symbolica::atom::AtomView;

/// The phi^4 model, with the parameters `ZERO`, `mass` and `lam`, the coupling `SCALAR_COUPLING`
/// and the propagator `phi_prop`.
fn file() -> Value {
    serde_json::from_str(&Model::phi4().to_json().unwrap()).unwrap()
}

fn push(file: &mut Value, list: &str, entry: Value) {
    file[list].as_array_mut().unwrap().push(entry);
}

fn external(name: &str) -> Value {
    json!({
        "name": name, "lhablock": null, "lhacode": null, "nature": "external",
        "parameter_type": "real", "value": [1.0, 0.0], "expression": null
    })
}

fn internal(name: &str, expression: &str) -> Value {
    json!({
        "name": name, "lhablock": null, "lhacode": null, "nature": "internal",
        "parameter_type": "real", "value": null, "expression": expression
    })
}

fn function(name: &str, argument: &str, expression: Option<&str>) -> Value {
    json!({"name": name, "arguments": [argument], "expression": expression})
}

fn form_factor(name: &str) -> Value {
    json!({"name": name, "type": "real", "value": "2"})
}

fn read(file: &Value) -> Result<Model, ModelError> {
    Model::from_json(&file.to_string())
}

/// The message of a refusal, which names the entry.
fn refusal(file: &Value) -> String {
    let error = read(file).expect_err(&file.to_string());
    assert!(
        matches!(
            error,
            ModelError::Validation(
                ModelValidationError::DeclaredName { .. }
                    | ModelValidationError::MisplacedName { .. }
            )
        ),
        "{error}"
    );
    error.to_string()
}

#[test]
fn a_parameter_zero_is_zero() {
    let with = |key: &str, value: Value| {
        let mut file = file();
        let parameters = file["parameters"].as_array_mut().unwrap();
        let zero = (parameters.iter_mut()).find(|it| it["name"] == "ZERO");
        zero.unwrap()[key] = value;
        file
    };
    for expression in [
        "0",
        "0.0",
        "0*lam",
        "lam-lam",
        "nothing",
        "nothing*lam",
        "2*ZERO",
    ] {
        let mut file = with("expression", json!(expression));
        push(&mut file, "parameters", internal("nothing", "0"));
        let model = read(&file).unwrap();
        assert!(model.parameter("ZERO").unwrap().is_zero(), "{expression}");
    }
    for expression in ["5", "lam", "lam+nothing", "1e-30"] {
        let mut file = with("expression", json!(expression));
        push(&mut file, "parameters", internal("nothing", "0"));
        let message = refusal(&file);
        assert!(
            message.contains("parameter 'ZERO': the name 'ZERO' is read as 0"),
            "{message}"
        );
    }
    // Without an expression, and for an external parameter, the value counts.
    for (nature, expression) in [
        ("internal", Value::Null),
        ("external", Value::Null),
        ("external", json!("lam")),
    ] {
        for (value, zero) in [([0.0, 0.0], true), ([5.0, 0.0], false), ([0.0, 1.0], false)] {
            let mut file = with("value", json!(value));
            for parameter in file["parameters"].as_array_mut().unwrap() {
                if parameter["name"] == "ZERO" {
                    parameter["nature"] = json!(nature);
                    parameter["expression"] = expression.clone();
                }
            }
            assert_eq!(read(&file).is_ok(), zero, "{nature} {expression} {value:?}");
        }
    }
}

#[test]
fn only_a_parameter_has_the_name_zero() {
    for (list, entry, kind) in [
        ("functions", function("ZERO", "x", None), "model function"),
        (
            "functions",
            function("UFO::ZERO", "x", Some("x+1")),
            "model function",
        ),
        (
            "functions",
            function("double", "ZERO", Some("2*ZERO")),
            "model function",
        ),
        ("form_factors", form_factor("ZERO"), "form factor"),
        ("form_factors", form_factor("UFO::ZERO"), "form factor"),
    ] {
        let mut file = file();
        let name = entry["name"].as_str().unwrap().to_owned();
        push(&mut file, list, entry);
        let message = refusal(&file);
        assert!(
            message.starts_with(&format!("{kind} '{name}': the name")),
            "{message}"
        );
        assert!(message.contains("choose another one"), "{message}");
    }
    let coupling = file()["couplings"][0]["name"].as_str().unwrap().to_owned();
    let renamed = file()
        .to_string()
        .replace(&format!("\"{coupling}\""), "\"ZERO\"");
    let message = refusal(&serde_json::from_str(&renamed).unwrap());
    assert!(
        message.starts_with("coupling 'ZERO': the name 'ZERO'"),
        "{message}"
    );
}

#[test]
fn a_form_factor_is_not_the_conjugate() {
    for name in ["complexconjugate", "UFO::complexconjugate"] {
        let mut file = file();
        push(&mut file, "form_factors", form_factor(name));
        let message = refusal(&file);
        assert!(
            message.contains("is that of the function for the conjugate"),
            "{message}"
        );
    }
    // The function of UFO, and one of the model.
    for expression in [None, Some("z+1")] {
        let mut file = file();
        push(
            &mut file,
            "functions",
            function("complexconjugate", "z", expression),
        );
        assert!(read(&file).is_ok(), "{expression:?}");
    }
}

#[test]
fn a_parameter_does_not_replace_the_momentum_of_a_propagator() {
    let with = |field: &str, expression: &str, parameter: Value| {
        let mut file = file();
        file["propagators"][0][field] = json!(expression);
        push(&mut file, "parameters", parameter);
        file
    };
    for (field, expression) in [
        ("denominator", "P^2-mass^2"),
        ("denominator", "UFO::P^2-mass^2"),
        ("denominator", "P^2-P^2"),
        ("denominator", "P(idx(1,1))^2-P^2"),
        ("denominator", "P(idx(1,1))*P-mass^2"),
        ("numerator", "1𝑖*Slash(P)"),
        ("numerator", "1𝑖*Slash(P)*P(idx(1,1))"),
    ] {
        for parameter in [external("P"), internal("P", "2*lam"), internal("P", "0")] {
            let message = refusal(&with(field, expression, parameter));
            assert!(
                message.starts_with(&format!("`{field}` of propagator '"))
                    && message.contains("has 'P', but a propagator has its momentum"),
                "{message}"
            );
        }
        // Without such a parameter, `P` is the momentum.
        assert!(
            read(&with(field, expression, external("Q"))).is_ok(),
            "{expression}"
        );
    }
    // `P` with arguments is not the parameter. In a numerator outside of `Slash`, `P` is the
    // parameter.
    for (field, expression) in [
        ("denominator", "P(idx(1,1))^2-mass^2"),
        ("numerator", "1𝑖*P"),
        ("numerator", "1𝑖*P*Slash(P(idx(1,1)))"),
    ] {
        let mut file = with(field, expression, external("P"));
        file["particles"][0]["mass"] = json!("P");
        assert!(read(&file).is_ok(), "{expression}");
    }
}

#[test]
fn an_expression_gives_no_attributes_to_a_name_of_the_model() {
    let call = "misread_double(lam+2*mass)";
    let attributed = "UFO::{linear}::misread_double(lam+2*mass)";
    let mut plain = file();
    push(
        &mut plain,
        "functions",
        function("misread_double", "z", Some("z^2")),
    );
    let places = [
        ("couplings", "expression"),
        ("propagators", "numerator"),
        ("propagators", "denominator"),
        ("lorentz_structures", "structure"),
    ];
    for (list, field) in places {
        let mut file = plain.clone();
        file[list][0][field] = json!(attributed);
        let message = refusal(&file);
        assert!(
            message.contains(&format!("`{field}` of "))
                && message.contains("has '{linear}', but an expression cannot give attributes"),
            "{message}"
        );
    }
    let mut file = plain.clone();
    file["vertex_rules"][0]["color_structures"][0] = json!(attributed);
    refusal(&file);
    for entry in [
        ("functions", function("other", "z", Some(attributed))),
        ("parameters", internal("other", attributed)),
        (
            "form_factors",
            json!({"name": "other", "type": "real", "value": attributed}),
        ),
    ] {
        let mut file = plain.clone();
        push(&mut file, entry.0, entry.1);
        refusal(&file);
    }
    // Behind empty braces, a number, a tag or the name of another namespace, inside of a function, and
    // in a power as Python has it.
    for text in [
        "UFO::{}::lam*UFO::{linear}::misread_double(lam)",
        "2UFO::{linear}::misread_double(lam)",
        "UFO::{spenso::tensor,linear}::misread_double(lam)",
        "misread_other::{linear}::g(lam)+UFO::{symmetric}::misread_double(lam)",
        "sqrt(1+UFO::{linear}::misread_double(lam))",
        "UFO::{linear}::misread_double(lam)**2",
        "UFO::misread_part::{linear}::misread_double(lam)",
    ] {
        let mut file = plain.clone();
        file["couplings"][0]["expression"] = json!(text);
        refusal(&file);
    }
    for text in [
        "misread_other::{linear}::g(lam)",
        "UFO::{spenso::tensor}::misread_tagged(lam)",
    ] {
        let mut file = plain.clone();
        file["lorentz_structures"][0]["structure"] = json!(text);
        assert!(read(&file).is_ok(), "{text}");
    }
    // No refused file has changed the name, and empty braces change nothing.
    for text in [call, "UFO::{}::misread_double(UFO::{}::lam+2*mass)"] {
        let mut file = plain.clone();
        file["couplings"][0]["expression"] = json!(text);
        let model = read(&file).unwrap();
        let expression = &model.couplings()[0].expression;
        assert!(matches!(expression.as_view(), AtomView::Fun(_)), "{text}");
        let written = model.to_json().unwrap();
        assert!(
            !written.contains('{') || !written.contains("::{"),
            "{written}"
        );
        assert_eq!(
            Model::from_json(&written).unwrap().fingerprint(),
            model.fingerprint()
        );
    }
}
