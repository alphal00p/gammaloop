//! `regularization` of a model, `laurent` of a coupling, and the rules of role `ct_singular`.

mod common;

use std::collections::BTreeMap;

use bincode::config;
use common::{entry, push, read, refusals, refusals_of_text};
use feynkit_model::{
    ComplexValue, Coupling, EvaluatedValues, EvaluationRequest, Model, RecomputeError,
    RegularizationScheme, VertexRole,
};
use serde_json::{Value, json};

/// QED with one lepton in dimension 4 - 2 eps. `POLE` is the counterterm of the vertex at one loop
/// in the Feynman gauge: it is e^2/(16 pi^2 eps) times the vertex, with the opposite sign. The
/// other values are examples. `POLES` has every power of loop order 2, and `GAP` two of the three
/// powers of loop order 3. `FINITE` has a finite value, and `ZEROTH` states one as a power 0.
fn definition() -> Value {
    let sm = Model::standard_model();
    let qed = sm.qed_sector([sm.particle_id("e-").unwrap()]).unwrap();
    let mut definition: Value = serde_json::from_str(&qed.to_json().unwrap()).unwrap();
    definition["schema_version"] = json!(2);
    definition["regularization"] = json!({"scheme": "BMHV", "epsilon": "eps"});
    let tree = &mut definition["vertex_rules"][0];
    tree["name"] = json!("TREE");
    tree["grassmann_order"] = json!([0, 1]);
    let tree = tree.clone();
    let order = json!({
        "name": "CT", "expansion_order": 99, "hierarchy": 1, "kind": "loop_counterterm"
    });
    push(&mut definition, "orders", order);
    let half = json!({
        "name": "half", "lhablock": null, "lhacode": null, "nature": "internal",
        "parameter_type": "real", "value": null, "expression": "ee/2"
    });
    push(&mut definition, "parameters", half);
    let double = json!({"name": "double", "arguments": ["x"], "expression": "2*x"});
    push(&mut definition, "functions", double);
    for (name, role, loop_order, expression, terms) in [
        (
            "POLE",
            "ct_singular",
            1,
            "1𝑖*ee^3/(16*pi^2*eps)",
            json!({"-1": "1𝑖*ee^3/(16*pi^2)"}),
        ),
        ("FINITE", "ct_finite", 1, "1𝑖*ee^3/(8*pi^2)", Value::Null),
        (
            "ZEROTH",
            "ct_finite",
            1,
            "1𝑖*ee^3/(8*pi^2)",
            json!({"0": "1𝑖*ee^3/(8*pi^2)"}),
        ),
        (
            "POLES",
            "ct_singular",
            2,
            "1𝑖*ee^5*(2+3*eps*complexconjugate(half))/eps^2",
            json!({"-2": "2*1𝑖*ee^5", "-1": "3*1𝑖*ee^5*complexconjugate(half)"}),
        ),
        (
            "GAP",
            "ct_singular",
            3,
            "1𝑖*ee^7*(eps*double(ee)+1/3)/eps^3",
            json!({"-3": "1𝑖*ee^7/3", "-2": "1𝑖*ee^7*double(ee)"}),
        ),
    ] {
        let mut coupling = json!({
            "name": format!("GC_{name}"), "expression": expression, "value": null,
            "orders": [["QED", 2 * loop_order + 1], ["CT", loop_order]]
        });
        if !terms.is_null() {
            coupling["laurent"] = json!({"variable": "eps", "terms": terms});
        }
        push(&mut definition, "couplings", coupling);
        let mut rule = tree.clone();
        rule["name"] = json!(name);
        rule["couplings"] = json!([[format!("GC_{name}")]]);
        rule["role"] = json!(role);
        rule["loop_order"] = json!(loop_order);
        push(&mut definition, "vertex_rules", rule);
    }
    definition
}

fn coupling<'a>(definition: &'a mut Value, name: &str) -> &'a mut Value {
    entry(definition, "couplings", &format!("GC_{name}"))
}

/// Every route that reads a model gives an error with this text after this change.
fn refused(expected: &str, change: impl Fn(&mut Value)) {
    let mut candidate = definition();
    change(&mut candidate);
    for error in refusals(&candidate) {
        assert!(error.replace('\\', "").contains(expected), "{error}");
    }
}

/// The terms of every coupling that states them, as they are written.
fn terms(model: &Model) -> BTreeMap<String, BTreeMap<i32, String>> {
    (model.couplings().iter())
        .filter_map(|coupling| {
            let terms = coupling.laurent.as_ref()?.iter();
            let terms = terms.map(|(power, term)| (*power, term.to_string()));
            Some((coupling.name.clone(), terms.collect()))
        })
        .collect()
}

#[test]
fn a_model_states_its_poles() {
    let model = read(&definition()).unwrap();
    let stated = model.regularization().unwrap();
    assert_eq!(stated.scheme, Some(RegularizationScheme::Bmhv));
    assert_eq!(model.scalar_symbol("eps"), Some(stated.symbol()));
    assert_eq!(stated.symbol().get_name(), "UFO::eps");
    let powers = |name: &str| {
        let coupling = model.coupling(&format!("GC_{name}")).unwrap();
        let terms = coupling.laurent.as_ref();
        (
            terms.map(|terms| terms.keys().copied().collect::<Vec<_>>()),
            coupling.depends_on_regulator(),
            model.vertex_rule(name).unwrap().role,
        )
    };
    let (finite, singular) = (VertexRole::CtFinite, VertexRole::CtSingular);
    assert_eq!(powers("POLE"), (Some(vec![-1]), true, singular));
    assert_eq!(powers("POLES"), (Some(vec![-2, -1]), true, singular));
    assert_eq!(powers("GAP"), (Some(vec![-3, -2]), true, singular));
    assert_eq!(powers("FINITE"), (None, false, finite));
    assert_eq!(powers("ZEROTH"), (Some(vec![0]), false, finite));

    // A file may leave the scheme open, and have a regulator that no coupling has.
    let mut open = definition();
    open["regularization"] = json!({"epsilon": "eps"});
    let written = read(&open).unwrap().to_json().unwrap();
    assert!(written.ends_with(r#","regularization":{"epsilon":"eps"}}"#));
    let plain = json!({"schema_version": 2, "regularization": {"scheme": null, "epsilon": "x"}});
    let mut scalar: Value = serde_json::from_str(&Model::phi4().to_json().unwrap()).unwrap();
    (scalar.as_object_mut().unwrap()).extend(plain.as_object().unwrap().clone());
    assert_eq!(
        read(&scalar).unwrap().regularization().unwrap().scheme,
        None
    );
}

/// Every way to make a model from another one keeps what the file states, compared with the file.
#[test]
fn every_rebuilt_model_keeps_its_poles() {
    let mut definition = definition();
    for (code, name, value) in [(1, "other", 1.0), (2, "none", 0.0)] {
        let parameter = json!({
            "name": name, "lhablock": "OTHER", "lhacode": [code], "nature": "external",
            "parameter_type": "real", "value": [value, 0.0], "expression": null
        });
        push(&mut definition, "parameters", parameter);
    }
    // The parameter 0 makes one term of `POLES` zero, and every term of `GAP`.
    let poles = coupling(&mut definition, "POLES");
    poles["expression"] = json!("1𝑖*ee^5*(2+3*eps*none)/eps^2");
    poles["laurent"]["terms"]["-1"] = json!("3*1𝑖*ee^5*none");
    let gap = coupling(&mut definition, "GAP");
    gap["expression"] = json!("1𝑖*ee^7*none*(eps+1)/eps^3");
    gap["laurent"]["terms"] = json!({"-3": "1𝑖*ee^7*none", "-2": "1𝑖*ee^7*none"});
    let model = read(&definition).unwrap();
    let electron = model.particle_id("e-").unwrap();
    let mut simplified = model.clone();
    simplified.simplify_zero_values().unwrap();
    let binary = bincode::encode_to_vec(&model, config::standard()).unwrap();
    let (binary, _): (Model, usize) =
        bincode::decode_from_slice(&binary, config::standard()).unwrap();
    let expected = terms(&model);
    let powers: Vec<_> = (expected.values())
        .map(|terms| terms.keys().copied().collect::<Vec<_>>())
        .collect();
    assert_eq!(powers, [vec![-3, -2], vec![-1], vec![-2, -1], vec![0]]);
    let zero = ["other", "none"].map(|name| model.parameter_id(name).unwrap());
    for (what, rebuilt) in [
        (
            "written",
            read(&serde_json::to_value(&model).unwrap()).unwrap(),
        ),
        ("binary", binary),
        (
            "restriction",
            model.with_restriction(Some("other".into())).unwrap(),
        ),
        ("zero parameters", model.with_zero_parameters(zero).unwrap()),
        (
            "massless",
            model.with_massless_particles([electron]).unwrap(),
        ),
        ("zero values", simplified),
        ("sector", model.qed_sector([electron]).unwrap()),
    ] {
        assert_eq!(terms(&rebuilt), expected, "{what}");
        assert_eq!(rebuilt.regularization(), model.regularization(), "{what}");
        let written = serde_json::to_value(&rebuilt).unwrap();
        assert_eq!(
            written["regularization"], definition["regularization"],
            "{what}"
        );
        for coupling in written["couplings"].as_array().unwrap() {
            let name = coupling["name"].as_str().unwrap();
            let stated = &entry(&mut definition, "couplings", name)["laurent"];
            assert_eq!(
                coupling["laurent"].is_null(),
                stated.is_null(),
                "{what}: {name}"
            );
            if let Some(laurent) = coupling["laurent"].as_object() {
                assert_eq!(laurent["variable"], "eps");
                let keys = |terms: &Value| -> Vec<String> {
                    terms.as_object().unwrap().keys().cloned().collect()
                };
                assert_eq!(
                    keys(&laurent["terms"]),
                    keys(&stated["terms"]),
                    "{what}: {name}"
                );
            }
        }
    }

    // Both keys belong to the identity of the model.
    let mut open = definition.clone();
    open["regularization"] = json!({"epsilon": "eps"});
    let mut unstated = definition.clone();
    coupling(&mut unstated, "ZEROTH")["laurent"] = Value::Null;
    for other in [open, unstated] {
        let other = read(&other).unwrap();
        assert_ne!(other.fingerprint(), model.fingerprint());
        assert_ne!(other.structure_fingerprint(), model.structure_fingerprint());
    }
}

/// Where the regulator is stated, and its name.
#[test]
fn a_regularization_that_says_too_little_is_refused() {
    let needs = "`laurent` of coupling 'GC_POLE' needs `regularization` of the model";
    refused(needs, |file| file["regularization"] = Value::Null);
    refused("missing field `epsilon`", |file| {
        file["regularization"] = json!({"scheme": "BMHV"});
    });
    refused("unknown variant `NDR`, expected `BMHV`", |file| {
        file["regularization"]["scheme"] = json!("NDR");
    });
    for key in ["dimension", "hat_dimension", "evanescent_tag"] {
        let expected = format!("unknown field `{key}`, expected `scheme` or `epsilon`");
        refused(&expected, |file| file["regularization"][key] = json!("d"));
    }
    refused(
        "unknown field `power`, expected `variable` or `terms`",
        |file| {
            coupling(file, "POLE")["laurent"]["power"] = json!(1);
        },
    );
    let taken = "is also the name of a parameter, a coupling, a function or a form factor";
    let symbol = "is built in, such as `gamma`, or not plain, such as `a::b` and `x_`";
    let structure = "is that of a tensor or an index";
    let graph = "has a meaning of its own in the text of a graph";
    for (name, reason) in [
        ("ee", taken),
        ("GC_FINITE", taken),
        ("double", taken),
        ("Metric", structure),
        ("Epsilon", structure),
        ("P", structure),
        ("ZERO", "is that of the parameter that is zero"),
        ("Slash", "is read as a matrix in `Slash(P)`"),
        ("complex", "is read as a complex number"),
        ("complexconjugate", "is that of the conjugate"),
        ("dim", graph),
        ("dim_hat", graph),
        ("Nc", graph),
        ("mUV", graph),
        ("ε", graph),
        ("eid", graph),
        ("source", graph),
        ("sink", graph),
        ("in", graph),
        ("out", graph),
        ("pi", symbol),
        ("sqrt", symbol),
        ("eps_", symbol),
        ("2", symbol),
        ("a+b", symbol),
        ("x::eps", symbol),
        ("UFO::eps", symbol),
        (" eps", symbol),
        ("", symbol),
    ] {
        let expected = format!("the name '{name}' of the regulator in `regularization` {reason}");
        refused(&expected, |file| {
            file["regularization"]["epsilon"] = json!(name);
            for coupling in file["couplings"].as_array_mut().unwrap() {
                if !coupling["laurent"].is_null() {
                    coupling["laurent"]["variable"] = json!(name);
                    coupling["laurent"]["terms"] = json!({"0": "1"});
                }
            }
        });
    }
}

/// The regulator is an ordinary symbol, which the file declares before it uses it.
#[test]
fn a_regulator_with_an_attribute_is_refused() {
    // The process has another use for this name.
    symbolica::symbol!("UFO::attributed"; Scalar);
    refused(
        "the name 'attributed' of the regulator in `regularization` has attributes in this process",
        |file| file["regularization"]["epsilon"] = json!("attributed"),
    );
    refused("could not parse", |file| {
        let pole = "1𝑖*ee^3/(16*pi^2*UFO::{scalar}::eps)";
        coupling(file, "POLE")["expression"] = json!(pole);
    });
    refused(
        "the name 'eps' of the regulator in `regularization` is also the name of",
        |file| {
            let function = json!({"name": "UFO::eps", "arguments": ["x"], "expression": "x"});
            push(file, "functions", function);
        },
    );
}

/// Also where the function has no expression.
#[test]
fn an_argument_with_the_name_of_the_regulator_is_refused() {
    for expression in [Value::Null, json!("eps^2")] {
        refused(
            "model function 'g': the name 'eps' of an argument is that of a coupling or the regulator",
            |file| {
                let function = json!({"name": "g", "arguments": ["eps"], "expression": expression});
                push(file, "functions", function);
            },
        );
    }
}

/// A [`Value`] cannot have the two terms, so this is a test of the text.
#[test]
fn a_repeated_power_is_refused() {
    let text = definition().to_string();
    let term = r#""-1":"1𝑖*ee^3/(16*pi^2)""#;
    assert_eq!(text.matches(term).count(), 1);
    for first in ["0", "ee", "1𝑖*ee^3/(16*pi^2)"] {
        let text = text.replace(term, &format!(r#""-1":"{first}",{term}"#));
        for error in refusals_of_text(&text) {
            assert!(error.contains("`terms` has the power -1 twice"), "{error}");
        }
    }
}

/// The terms and the expression of a coupling say the same.
#[test]
fn terms_that_are_not_those_of_the_expression_are_refused() {
    let laurent = |name: &str, reason: &str, laurent: Value| {
        let expected = format!("`laurent` of coupling 'GC_{name}' {reason}");
        refused(&expected, |file| {
            coupling(file, name)["laurent"] = laurent.clone()
        });
    };
    let terms = |terms: Value| json!({"variable": "eps", "terms": terms});
    laurent(
        "POLE",
        "has the `variable` 'epsilon', but `regularization` names the regulator 'eps'",
        json!({"variable": "epsilon", "terms": {"-1": "1𝑖*ee^3/(16*pi^2)"}}),
    );
    laurent(
        "POLE",
        "is missing, but `expression` has the regulator 'eps'",
        Value::Null,
    );
    laurent("POLE", "has no `terms`", terms(json!({})));
    laurent(
        "POLE",
        "has the term 0 at the power -2",
        terms(json!({"-2": "(ee+1)^2-ee^2-2*ee-1", "-1": "1𝑖*ee^3/(16*pi^2)"})),
    );
    laurent(
        "POLE",
        "has the regulator 'eps' in the term at the power 0",
        terms(json!({"0": "1𝑖*ee^3/(16*pi^2*eps)"})),
    );
    let sum = "does not add up to `expression`";
    // Another factor, another sign, another power, one term too many and one too few.
    laurent("POLE", sum, terms(json!({"-1": "1𝑖*ee^3/(32*pi^2)"})));
    laurent("POLE", sum, terms(json!({"-1": "-1𝑖*ee^3/(16*pi^2)"})));
    laurent("POLE", sum, terms(json!({"-2": "1𝑖*ee^3/(16*pi^2)"})));
    laurent(
        "POLE",
        sum,
        terms(json!({"-1": "1𝑖*ee^3/(16*pi^2)", "0": "1𝑖*ee^3"})),
    );
    laurent("POLES", sum, terms(json!({"-2": "2*1𝑖*ee^5"})));
    laurent("ZEROTH", sum, terms(json!({"0": "1𝑖*ee^3/(4*pi^2)"})));
    // A coupling with a number has no regulator, also none that would cancel.
    for (expression, term) in [
        ("ee+((ee+1)^2-ee^2-2*ee-1)/eps", "ee"),
        ("(eps*ee+eps)/eps", "ee+1"),
    ] {
        refused(
            "`laurent` of coupling 'GC_ZEROTH' has the power 0 alone, but `expression` has the regulator 'eps'",
            |file| {
                coupling(file, "ZEROTH")["expression"] = json!(expression);
                coupling(file, "ZEROTH")["laurent"] = terms(json!({"0": term}));
            },
        );
    }
    // A name that cancels in a term is a name of the file too.
    for (name, expected) in [
        (
            "bad",
            "`laurent` of coupling 'GC_POLE' has 'bad', but the file does not declare it",
        ),
        (
            "symbolica::bad",
            "has 'symbolica::bad', but the file does not declare it",
        ),
        (
            "GC_FINITE",
            "`laurent` of coupling 'GC_POLE' has 'GC_FINITE', but no expression can have a coupling",
        ),
    ] {
        let zero = format!("({name}+1)^2-{name}^2-2*{name}-1");
        refused(expected, |file| {
            let term = format!("1𝑖*ee^3/(16*pi^2)+{zero}");
            coupling(file, "POLE")["laurent"] = terms(json!({"-1": term}));
        });
    }
    refused(
        "`expression` of coupling 'GC_ZEROTH' has '[eps]', but a number hides the names in it",
        |file| {
            coupling(file, "ZEROTH")["expression"] = json!("ee^3*coeff(eps)");
            coupling(file, "ZEROTH")["laurent"] = terms(json!({"0": "ee^3*coeff(eps)"}));
        },
    );
    // Decimal numbers are compared as they are written, and so are denominators.
    for (factor, term, accepted) in [
        ("0.33", "0.33", true),
        ("0.33", "0.3300001", false),
        ("0.33", "1/3", false),
        ("1/(2*ee+2*half)", "1/(2*ee+2*half)", true),
        ("1/(2*ee+2*half)", "1/(2*(ee+half))", false),
    ] {
        let mut candidate = definition();
        let pole = coupling(&mut candidate, "POLE");
        pole["expression"] = json!(format!("{factor}*ee^3/eps"));
        pole["laurent"] = terms(json!({"-1": format!("{term}*ee^3")}));
        match read(&candidate) {
            Ok(_) => assert!(accepted, "{term}"),
            Err(error) => assert!(!accepted && error.to_string().contains(sum), "{error}"),
        }
    }
    refused(
        "`laurent` of coupling 'GC_POLE' has a power of 'eps' other than 0, so that the coupling has no number, but `value` states one",
        |file| coupling(file, "POLE")["value"] = json!([0.0, 1.0]),
    );
}

/// The regulator stands only in the expression of a coupling, under its own name.
#[test]
fn a_regulator_in_another_place_is_refused() {
    refused(
        "`expression` of coupling 'GC_FINITE' has 'epss', but the file does not declare it",
        |file| coupling(file, "FINITE")["expression"] = json!("1𝑖*ee^3/epss"),
    );
    refused(
        "`laurent` of coupling 'GC_FINITE' is missing, but `expression` has the regulator 'eps'",
        |file| coupling(file, "FINITE")["expression"] = json!("1𝑖*ee^3/eps(2)"),
    );
    // The regulator would be hidden in a number. The product with 1𝑖 has no value.
    for (hidden, reason) in [
        ("ee^3*coeff(1/eps)", "but a number hides the names in it"),
        ("1𝑖*ee^3*coeff(1/eps)", "but a number needs a value"),
    ] {
        refused(reason, |file| {
            coupling(file, "FINITE")["expression"] = json!(hidden);
        });
    }
    let metric = "2*P(-1,1)*P(-1,1)/eps";
    let expected = |place: &str| {
        let text = "has 'eps', but only the `expression` of a coupling can have the regulator";
        format!("{place} {text}")
    };
    refused(&expected("`expression` of parameter 'half'"), |file| {
        entry(file, "parameters", "half")["expression"] = json!("ee/eps");
    });
    // An external parameter may have an expression too.
    refused(&expected("`expression` of parameter 'ee'"), |file| {
        entry(file, "parameters", "ee")["expression"] = json!("1/eps");
    });
    refused(
        &expected("`expression` of model function 'double'"),
        |file| {
            entry(file, "functions", "double")["expression"] = json!("x/eps");
        },
    );
    refused(&expected("`value` of form factor 'FF'"), |file| {
        push(
            file,
            "form_factors",
            json!({"name": "FF", "type": "real", "value": "1/eps"}),
        );
    });
    // Also where the name of an index can stand.
    for structure in [metric, "Metric(1/eps,2)", "Gamma(mu(eps),1,2)*P(mu(eps),1)"] {
        refused(
            &expected("`structure` of Lorentz structure 'SLASHED'"),
            |file| {
                push(
                    file,
                    "lorentz_structures",
                    json!({"name": "SLASHED", "spins": [2, 2], "structure": structure}),
                );
            },
        );
    }
    refused(
        &expected("`color_structures` of vertex rule 'FINITE'"),
        |file| {
            entry(file, "vertex_rules", "FINITE")["color_structures"] = json!(["1/eps"]);
        },
    );
    refused(
        &expected("`numerator` of propagator 'a_propFeynman'"),
        |file| {
            entry(file, "propagators", "a_propFeynman")["numerator"] = json!("1𝑖*eps");
        },
    );
}

/// The powers that a rule can have depend on its role and on its loop order.
#[test]
fn a_power_that_does_not_fit_the_role_is_refused() {
    let poles = |file: &mut Value, name: &str, terms: &[(i32, &str)]| {
        let sum: Vec<_> = (terms.iter())
            .map(|(power, term)| format!("({term})*eps^({power})"))
            .collect();
        let terms: BTreeMap<_, _> = (terms.iter())
            .map(|(power, term)| (power.to_string(), *term))
            .collect();
        let coupling = coupling(file, name);
        coupling["expression"] = json!(sum.join("+"));
        coupling["laurent"] = json!({"variable": "eps", "terms": terms});
    };
    let singular = "has `role` \"ct_singular\" and `loop_order`";
    let finite = "has `role` \"ct_finite\" and `loop_order` 1, so that the power of the regulator in its couplings is at least 0 and at most 0, but its coupling 'GC_FINITE' has the power";
    for (rule, terms, expected) in [
        ("FINITE", &[(-1, "ee")][..], format!("{finite} -1")),
        ("FINITE", &[(0, "ee"), (1, "ee")], format!("{finite} 1")),
        (
            "POLE",
            &[(-1, "ee"), (0, "ee")],
            format!(
                "{singular} 1, so that the power of the regulator in its couplings is at least -1 and at most -1, but its coupling 'GC_POLE' has the power 0"
            ),
        ),
        // Deeper than the loop order.
        (
            "POLE",
            &[(-2, "ee"), (-1, "ee")],
            format!(
                "{singular} 1, so that the power of the regulator in its couplings is at least -1 and at most -1, but its coupling 'GC_POLE' has the power -2"
            ),
        ),
        (
            "POLES",
            &[(-3, "ee")],
            format!(
                "{singular} 2, so that the power of the regulator in its couplings is at least -2 and at most -1, but its coupling 'GC_POLES' has the power -3"
            ),
        ),
    ] {
        let expected = format!("vertex rule '{rule}' {expected}");
        refused(&expected, |file| poles(file, rule, terms));
    }
    // A finite value under the role of a pole, and a pole under that of a tree rule.
    refused("but its coupling 'GC_FINITE' has the power 0", |file| {
        entry(file, "vertex_rules", "FINITE")["role"] = json!("ct_singular");
    });
    refused(
        "vertex rule 'TREE' has `role` \"tree\" and `loop_order` 0, so that the power of the regulator in its couplings is at least 0 and at most 0, but its coupling 'GC_POLE' has the power -1",
        |file| {
            entry(file, "vertex_rules", "TREE")["couplings"] = json!([["GC_POLE"]]);
        },
    );
    // Also without an order that counts the loops of counterterms.
    let mut trees = definition();
    (trees["vertex_rules"].as_array_mut().unwrap()).truncate(1);
    trees["orders"].as_array_mut().unwrap().pop();
    for coupling in trees["couplings"].as_array_mut().unwrap() {
        coupling["orders"] = json!([["QED", 1]]);
    }
    read(&trees).unwrap();
    entry(&mut trees, "vertex_rules", "TREE")["couplings"] = json!([["GC_POLE"]]);
    let error = read(&trees).unwrap_err().to_string();
    assert!(error.contains("'GC_POLE' has the power -1"), "{error}");
}

/// An evaluation asks for the couplings that have a number, wherever the others stand.
#[test]
fn a_coupling_with_a_pole_has_no_number() {
    let evaluate = |request: EvaluationRequest| {
        let mut couplings = request.couplings.iter();
        assert!(couplings.all(|entry| !entry.expression.contains("eps")));
        let number = |name: &str| ComplexValue::new(name.len() as f64, 0.0);
        Ok::<_, std::convert::Infallible>(EvaluatedValues {
            internal_parameters: (request.internal_parameters.iter())
                .map(|entry| (entry.name.clone(), number(&entry.name)))
                .collect(),
            couplings: (request.couplings.iter())
                .map(|entry| (entry.name.clone(), number(&entry.name)))
                .collect(),
        })
    };
    let values = |model: &Model| -> BTreeMap<_, _> {
        (model.couplings().iter())
            .map(|coupling| (coupling.name.clone(), coupling.value))
            .collect()
    };
    let mut without = definition();
    for list in ["couplings", "vertex_rules"] {
        let poles = ["POLE", "POLES", "GAP"].map(|name| [name.to_owned(), format!("GC_{name}")]);
        let entries = without[list].as_array_mut().unwrap();
        entries.retain(|entry| {
            !poles
                .as_flattened()
                .iter()
                .any(|name| entry["name"] == *name)
        });
    }
    let mut without = read(&without).unwrap();
    without.recompute_with(&mut &evaluate).unwrap();
    for first in [true, false] {
        let mut file = definition();
        let couplings = file["couplings"].as_array_mut().unwrap();
        if first {
            couplings.reverse();
        }
        let mut model = read(&file).unwrap();
        let names: Vec<_> = (model.numeric_couplings())
            .map(|coupling| coupling.name.clone())
            .collect();
        assert_eq!(names.len(), 3, "{names:?}");
        model.recompute_with(&mut &evaluate).unwrap();
        let mut found = values(&model);
        for name in ["GC_POLE", "GC_POLES", "GC_GAP"] {
            assert_eq!(found.remove(name), Some(None), "{name}");
        }
        assert!(found.values().all(Option::is_some));
        assert_eq!(found, values(&without));
        // The evaluated model can be written and read, and a value for a pole is an error.
        let restored = read(&serde_json::to_value(&model).unwrap()).unwrap();
        assert_eq!(values(&restored), values(&model));
        let error = model.recompute_with(&mut |request: EvaluationRequest| {
            let mut values = evaluate(request)?;
            (values.couplings).insert("GC_POLE".to_owned(), ComplexValue::new(1.0, 0.0));
            Ok::<_, std::convert::Infallible>(values)
        });
        assert!(matches!(
            error,
            Err(RecomputeError::UnexpectedValue { name, .. }) if name == "GC_POLE"
        ));
    }
    let finite = |coupling: &Coupling| !coupling.depends_on_regulator();
    assert!(Model::standard_model().couplings().iter().all(finite));
}
