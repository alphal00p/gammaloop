//! The ONE model reader `ForestCouplings::from_model_json` binds the port model's SYMBOLIC multiplicity (`sm_ng`'s
//! `N_g`) to the port parameter of that name, as a `parameter` row would, when the model file declares it an EXTERNAL
//! parameter and its reverse map does not name it. Any other unknown symbol stays refused by name; a port of numeric
//! multiplicity binds nothing.
//!
//! - Synthetic model files (a minimal format-2 document: declared parameters, one coupling, a reverse map) on the
//!   port `sm_ng` and on the numeric port `sm`.
//! - The row refusal by its type and finding; the two spellings `N_g`, `CC__N_g` reserved; an internal's conjugate
//!   formed only when manifestly real (a complex one refused where used).

use feynkit_renorm::{
    forest_keys::{ForestCouplings, KeyError, REVERSE_MAP_ROW},
    functional::parameter,
    spec::{Model, SamplingSize},
};
use serde_json::{Value, json};
use symbolica::atom::{Atom, AtomCore};

fn ng_port() -> Model {
    Model::builtin_sampled("sm_ng", SamplingSize { minimum: 5, margin: 0 }).expect("sm_ng")
}

/// An external real parameter as the writer declares `N_g` (block HEPKITRENORM).
fn external(name: &str) -> Value {
    json!({"name": name, "nature": "external", "parameter_type": "real", "lhablock": "HEPKITRENORM",
           "lhacode": [6], "value": [1.0, 0.0], "expression": null})
}

/// A minimal model file: the parameters, one coupling `GC_T` = `expr`, the reverse map `rows`.
fn doc(params: Value, expr: &str, rows: Value) -> String {
    json!({
        "parameters": params,
        "couplings": [{"name": "GC_T", "expression": expr, "orders": [["CT", 1]], "value": null}],
        "extensions": {"hepkit_renorm": {"reverse_map": {"parameters": rows}}}
    })
    .to_string()
}

fn ng_symbol(port: &Model) -> Atom {
    Atom::var(parameter(port, "N_g").expect("the port's N_g"))
}

#[test]
fn a_symbolic_multiplicity_declared_external_is_the_port_parameter() {
    let port = ng_port();
    let ng = ng_symbol(&port);
    let c = ForestCouplings::from_model_json(&doc(json!([external("N_g")]), "(5/144)*N_g", json!({})), &port)
        .expect("the reader admits a coupling in N_g");
    let got = c.get("GC_T").expect("not refused").expect("GC_T").clone();
    let want = Atom::num(5) / Atom::num(144) * ng.clone();
    assert!((&got - &want).expand().is_zero(), "GC_T = {got}, want {want}");
    // complexconjugate(N_g) reads CC__N_g: the same real symbol
    let c = ForestCouplings::from_model_json(
        &doc(json!([external("N_g")]), "2*complexconjugate(N_g)", json!({})),
        &port,
    )
    .expect("the reader admits complexconjugate(N_g)");
    let got = c.get("GC_T").expect("not refused").expect("GC_T").clone();
    assert!((&got - &(Atom::num(2) * ng.clone())).expand().is_zero(), "GC_T = {got}");
}

#[test]
fn any_other_unknown_external_symbol_stays_refused() {
    let port = ng_port();
    for (params, expr, unknown) in [
        (json!([external("N_g"), external("N_x")]), "N_g*N_x", "N_x"),
        (json!([external("N_x")]), "N_x", "N_x"),
    ] {
        let e = ForestCouplings::from_model_json(&doc(params, expr, json!({})), &port)
            .expect_err("an unknown symbol is refused");
        assert!(e.to_string().contains(&format!("coupling GC_T: unknown symbol {unknown}")), "{e}");
    }
}

#[test]
fn the_multiplicity_is_bound_only_when_declared_external() {
    let port = ng_port();
    // not declared at all
    let e = ForestCouplings::from_model_json(&doc(json!([]), "N_g", json!({})), &port).expect_err("undeclared");
    assert!(e.to_string().contains("coupling GC_T: unknown symbol N_g"), "{e}");
    // declared internal with an expression in an unknown symbol: the internal path, unresolved, refused
    let internal = json!([{"name": "N_g", "nature": "internal", "parameter_type": "real", "expression": "N_x"}]);
    let e = ForestCouplings::from_model_json(&doc(internal, "N_g", json!({})), &port).expect_err("internal");
    assert!(e.to_string().contains("coupling GC_T: unknown symbol N_g"), "{e}");
}

#[test]
fn a_reverse_map_row_naming_the_multiplicity_is_not_overridden() {
    // a `parameter` row N_g: THE row check refuses it by its name, the port declares no parameter N_g (the typed
    // refusal and its finding). No row the check admits on sm_ng names an EXTERNAL N_g, so the binding's own
    // `!rmap.contains_key(m)` is defence in depth, not reachable from an admitted file
    let port = ng_port();
    let e = ForestCouplings::from_model_json(
        &doc(json!([external("N_g")]), "N_g", json!({"N_g": ["parameter", "N_g"]})),
        &port,
    )
    .expect_err("the row is refused");
    match &e {
        KeyError::ReverseMapRow { count, first } => {
            assert_eq!(*count, 1, "{e}");
            assert!(first.starts_with("row N_g -> ") && first.contains("declares no parameter N_g"), "{first}");
        }
        other => panic!("not ReverseMapRow: {other}"),
    }
    assert!(e.to_string().starts_with(REVERSE_MAP_ROW), "{e}");
    // an admitted row naming N_g (a coefficient, of an INTERNAL N_g): its own expression, never the port's symbol
    let internal = json!([{"name": "N_g", "nature": "internal", "parameter_type": "real", "expression": "3"}]);
    let c = ForestCouplings::from_model_json(&doc(internal, "N_g", json!({"N_g": ["coefficient", "dZ_test"]})), &port)
        .expect("an internal N_g with its coefficient row");
    let got = c.get("GC_T").expect("not refused").expect("GC_T").clone();
    assert!((&got - &Atom::num(3)).expand().is_zero(), "GC_T = {got}");
}

#[test]
fn the_multiplicity_s_two_spellings_are_reserved() {
    // The binding gives N_g AND CC__N_g; a model file that declares the alias, or N_g a second time (an internal of
    // the same name), is refused by name, never shadowed
    let port = ng_port();
    let twice = json!([external("N_g"), {"name": "N_g", "nature": "internal", "parameter_type": "real", "expression": "3"}]);
    for (params, why) in [
        (json!([external("N_g"), external("CC__N_g")]), "its conjugate alias CC__N_g as [\"external\"]"),
        (twice, "declared as [\"external\", \"internal\"]"),
    ] {
        let e = ForestCouplings::from_model_json(&doc(params, "CC__N_g", json!({})), &port).expect_err("refused");
        assert!(e.to_string().contains("the port's multiplicity N_g") && e.to_string().contains(why), "{e}");
    }
}

#[test]
fn an_internal_s_conjugate_is_its_value_only_when_manifestly_real() {
    // A chain of real internals in N_g and their conjugates resolve
    let port = ng_port();
    let ng = ng_symbol(&port);
    let chain = json!([
        external("N_g"),
        {"name": "N2", "nature": "internal", "parameter_type": "real", "expression": "2*N_g"},
        {"name": "N3", "nature": "internal", "parameter_type": "real", "expression": "N2 + 1"},
    ]);
    let c = ForestCouplings::from_model_json(&doc(chain, "N3*complexconjugate(N2)", json!({})), &port)
        .expect("a real chain");
    let got = c.get("GC_T").expect("not refused").expect("GC_T").clone();
    let want = (Atom::num(2) * ng.clone() + Atom::num(1)) * (Atom::num(2) * ng.clone());
    assert!((&got - &want).expand().is_zero(), "GC_T = {got}, want {want}");
    // a complex internal: its value resolves; its conjugate is refused where used (never the value itself)
    let complex = || {
        json!([external("N_g"), {"name": "Ni", "nature": "internal", "parameter_type": "complex", "expression": "2*\u{1d456}*N_g"}])
    };
    let c = ForestCouplings::from_model_json(&doc(complex(), "Ni", json!({})), &port).expect("Ni");
    let got = c.get("GC_T").expect("not refused").expect("GC_T").clone();
    assert!((&got - &(Atom::num(2) * Atom::i() * ng.clone())).expand().is_zero(), "GC_T = {got}");
    let c = ForestCouplings::from_model_json(&doc(complex(), "3*complexconjugate(Ni)", json!({})), &port)
        .expect("the reader admits the file; the coupling is refused where used");
    let e = c.get("GC_T").expect_err("the conjugate of a complex internal");
    assert!(e.starts_with("coupling GC_T: the conjugate of the internal parameter Ni") && e.contains("not manifestly real"), "{e}");
    assert!(c.get("CC__Ni").is_err());
}

#[test]
fn an_unknown_symbol_beside_a_refused_conjugate_refuses_the_file_in_every_order() {
    // A coupling with an unknown symbol and the conjugate of a complex internal (not formed) refuses the FILE for
    // the unknown symbol, whatever the order of the coupling's symbol set (a hash set whose order changes per
    // instance: each read below is a new one); with two unknown symbols the first by name, every time. The control:
    // the conjugate alone defers the coupling (refused where used), the file admitted, every time
    let port = ng_port();
    let complex = || {
        json!([external("N_g"), {"name": "Ni", "nature": "internal", "parameter_type": "complex", "expression": "2*\u{1d456}*N_g"}])
    };
    for expr in ["N_x*complexconjugate(Ni)", "complexconjugate(Ni)*N_x", "N_y*complexconjugate(Ni)*N_x*N_g"] {
        for _ in 0..64 {
            let e = ForestCouplings::from_model_json(&doc(complex(), expr, json!({})), &port)
                .expect_err("an unknown symbol refuses the file");
            assert!(matches!(e, KeyError::Record(_)), "{expr}: {e}");
            assert!(e.to_string().contains("coupling GC_T: unknown symbol N_x"), "{expr}: {e}");
        }
    }
    for _ in 0..64 {
        let c = ForestCouplings::from_model_json(&doc(complex(), "N_g*complexconjugate(Ni)", json!({})), &port)
            .expect("the conjugate alone: the file admitted");
        let e = c.get("GC_T").expect_err("refused where used");
        assert!(e.starts_with("coupling GC_T: the conjugate of the internal parameter Ni"), "{e}");
    }
}

#[test]
fn a_numeric_multiplicity_port_binds_nothing() {
    let port = Model::builtin("sm").expect("sm");
    assert!(port.multiplicity().symbol().is_none());
    let e = ForestCouplings::from_model_json(&doc(json!([external("N_g")]), "N_g", json!({})), &port)
        .expect_err("a numeric port does not bind N_g");
    assert!(e.to_string().contains("coupling GC_T: unknown symbol N_g"), "{e}");
}

