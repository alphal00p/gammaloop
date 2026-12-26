//! `m13_ng`'s stage `names` (`m13_ng::names`), planted on written `sm_ng` fixtures through THE ADMISSION
//! (`m13_ng::admit`, via `Fixture::m13`). The stage runs right after the model's admission and the artifact, before
//! every other stage: each plant asserts the admission's refusal NAME, which is the stage's own (so no other stage
//! refused it first), and a part of its detail. The controls: the clean fixtures are admitted (the stage finds nothing
//! on them), and the stage's named limits are carried as written.
//!
//! THE check of the reverse map's parameter rows (`reverse_map::check_rows`), with the file alone and with the port,
//! and through the admission (`m13ng_reverse_map`).
//!
//! Every plant prints ONE line `NAMES OUTCOME <tag>: ADMITTED ... | REFUSED <name>: <detail>` before its assertion.
//! Statements of an admission: `m13_ng::STATEMENT`'s three lines (line 1: `propagators::NOT_COMPARED`).

mod m13ng_support;
mod ng_fits_support;

use feynkit_renorm::{
    bases::AllOrderBasis,
    functional::LocalFunctional,
    m13_ng::names::{LIMITS, NG_UNUSED, ORDER, PORT_PARAMETER, REGULARIZATION, RESERVED, REVERSE_MAP, UNUSED_PARAMETER, ZERO_DECLARATION},
    reverse_map::check_rows,
    spec::Model,
    store::{OrderStore, Role, StoreEntry},
};
use m13ng_support::*;
use serde_json::{Value, json};

/// The basis element of `b` whose flavour factor prints as `word`, times its first coupling monomial with `N_g^k`.
fn word(ng: &Model, b: &AllOrderBasis, word: &str, k: i64) -> LocalFunctional {
    let e = b
        .elements
        .iter()
        .find(|e| e.flavour.as_ref().is_some_and(|x| x.to_string() == word))
        .unwrap_or_else(|| panic!("no element {word}"));
    piece(ng, b, &e.name.clone(), k)
}

/// A one-entry `DeltaS1` store on `B Q Qbar`: `[y_d y_d^dag]`, and with `with_ng` also `N_g x [1]` (so that the
/// written model uses and declares `N_g`).
fn fixture(with_ng: bool) -> Fixture {
    let ng = ng_fits_support::sm_ng(1);
    let b = basis(&ng, 0, &["Qbar", "Q", "B"]);
    let mut parts = vec![word(&ng, &b, "[y_d y_d^dag]_(0,0)", 0)];
    if with_ng {
        parts.push(word(&ng, &b, "[1]_(0,0)", 1));
    }
    let refs: Vec<&LocalFunctional> = parts.iter().collect();
    let f = ng_fits_support::sum(&refs);
    let mut store = OrderStore::for_model(&ng, 2).unwrap();
    store
        .add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), f)], "names: B Q Qbar").unwrap())
        .unwrap();
    let fx = write(Model::builtin("sm_one_family").unwrap(), ng, store);
    let declared = fx.doc["parameters"].as_array().unwrap().iter().any(|p| p["name"] == "N_g");
    assert_eq!(declared, with_ng, "N_g declared by the writer");
    fx
}

/// The admission of `doc`, printed as ONE `NAMES OUTCOME` line: `Ok` (groups, digest) or `Err` (name, detail).
fn outcome(tag: &str, fx: &Fixture, doc: &Value) -> Result<String, (String, String)> {
    let text = serde_json::to_string_pretty(doc).unwrap();
    match fx.m13(&text) {
        Ok(a) => {
            let x = format!("groups {} digest {}", a.values().groups, a.values().digest);
            println!("NAMES OUTCOME {tag}: ADMITTED {x}; {}", a.propagators());
            Ok(x)
        }
        Err(e) => {
            println!("NAMES OUTCOME {tag}: REFUSED {}: {}", e.name, e.detail.chars().take(1200).collect::<String>());
            Err((e.name, e.detail))
        }
    }
}

/// `doc` is refused `name` by the admission, its detail holding `part`.
fn refused(tag: &str, fx: &Fixture, doc: &Value, name: &str, part: &str) {
    match outcome(tag, fx, doc) {
        Err((n, d)) => {
            assert_eq!(n, name, "{tag}: {d}");
            assert!(d.contains(part), "{tag}: {part:?} not in {d}");
        }
        Ok(x) => panic!("{tag}: admitted ({x}), not refused {name}"),
    }
}

/// The parameter `name` of `doc`.
fn parameter<'a>(doc: &'a mut Value, name: &str) -> &'a mut Value {
    doc["parameters"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|p| p["name"] == name)
        .unwrap_or_else(|| panic!("no parameter {name}"))
}

/// `doc` with one more parameter `name`, external real, value `[value, 0]`, in block HEPKITRENORM (next code).
fn declare(doc: &Value, name: &str, value: f64) -> Value {
    let mut d = doc.clone();
    let code = d["parameters"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|p| p["lhablock"] == "HEPKITRENORM")
        .filter_map(|p| p["lhacode"][0].as_i64())
        .max()
        .unwrap_or(0)
        + 1;
    d["parameters"].as_array_mut().unwrap().push(json!({
        "name": name, "lhablock": "HEPKITRENORM", "lhacode": [code], "nature": "external",
        "parameter_type": "real", "value": [value, 0.0], "expression": null}));
    d
}

#[test]
fn names_control_the_clean_fixtures_are_admitted() {
    for with_ng in [false, true] {
        let fx = fixture(with_ng);
        // THE check of the reverse map's rows finds nothing on the clean fixture, with the port
        let rows = check_rows(&fx.doc, Some(&fx.ng));
        println!("NAMES OUTCOME CONTROL (N_g used: {with_ng}) reverse map: {} rows, {}; findings {:?}", rows.rows, rows.scope(), rows.findings);
        assert!(rows.port_checked && rows.rows > 0 && rows.findings.is_empty(), "{rows:?}");
        let o = outcome(&format!("CONTROL (N_g used: {with_ng})"), &fx, &fx.doc);
        assert!(o.is_ok(), "{o:?}");
    }
}

/// The table of the reverse map's parameter rows of `doc`.
fn rows_of(doc: &mut Value) -> &mut serde_json::Map<String, Value> {
    doc.pointer_mut("/extensions/hepkit_renorm/reverse_map/parameters").and_then(Value::as_object_mut).expect("the table")
}

/// The stage `names` on `doc`: its first finding is `name` and no finding of an earlier name exists.
fn names_first(fx: &Fixture, doc: &Value, name: &str) {
    let f = feynkit_renorm::m13_ng::names::names(&fx.ng, doc);
    let at = ORDER.iter().position(|n| *n == name).expect("a name of ORDER");
    assert!(f.first().is_some_and(|l| l.starts_with(&format!("{name}: "))), "{f:#?}");
    for l in &f {
        let n = l.split(':').next().unwrap_or("");
        assert!(ORDER.iter().position(|x| *x == n).is_some_and(|p| p >= at), "an earlier name: {l}");
    }
}

/// A coupling row naming another gauge factor (`g_s -> ["coupling", "W"]`) PASSES the check of the file alone (no
/// port: the port checks are NOT run, and say so) and is refused WITH the port; through THE ADMISSION it is refused
/// `m13ng_reverse_map`, the row in the detail.
#[test]
fn names_rev1_a_coupling_row_naming_another_factor_is_refused_reverse_map_with_the_port() {
    let fx = fixture(false);
    let mut d = fx.doc.clone();
    rows_of(&mut d).insert("g_s".to_owned(), json!(["coupling", "W"]));
    let alone = check_rows(&d, None);
    println!("NAMES OUTCOME REV1 g_s -> [coupling, W], no port: {}; findings {:?}", alone.scope(), alone.findings);
    assert!(!alone.port_checked && alone.findings.is_empty(), "{alone:?}");
    let with = check_rows(&d, Some(&fx.ng));
    println!("NAMES OUTCOME REV1 g_s -> [coupling, W], the port: {}; findings {:?}", with.scope(), with.findings);
    assert!(with.port_checked && with.findings.len() == 1 && with.findings[0].starts_with("row g_s -> "), "{with:?}");
    names_first(&fx, &d, REVERSE_MAP);
    refused("REV1 g_s -> [coupling, W]", &fx, &d, REVERSE_MAP, "row g_s -> [\"coupling\",\"W\"]");
}

/// A parameter row that does not name itself (`lambda -> ["parameter", "m2"]`) is refused by the check of the file
/// ALONE, and through THE ADMISSION `m13ng_reverse_map`.
#[test]
fn names_rev2_a_parameter_row_not_naming_itself_is_refused_without_the_port() {
    let fx = fixture(false);
    let mut d = fx.doc.clone();
    rows_of(&mut d).insert("lambda".to_owned(), json!(["parameter", "m2"]));
    let alone = check_rows(&d, None);
    println!("NAMES OUTCOME REV2 lambda -> [parameter, m2], no port: {}; findings {:?}", alone.scope(), alone.findings);
    assert!(!alone.port_checked && alone.findings.len() == 1, "{alone:?}");
    assert!(alone.findings[0].contains("the target m2 is not the row's own name"), "{alone:?}");
    names_first(&fx, &d, REVERSE_MAP);
    refused("REV2 lambda -> [parameter, m2]", &fx, &d, REVERSE_MAP, "row lambda -> [\"parameter\",\"m2\"]");
}

#[test]
fn a_declared_pi_eta_or_eps_is_refused_reserved() {
    let fx = fixture(false);
    for (id, name) in [("N1", "pi"), ("N2", "eta"), ("N3", "eps")] {
        let d = declare(&fx.doc, name, 3.0);
        refused(&format!("{id} a declared {name}"), &fx, &d, RESERVED, &format!("declares a parameter {name} "));
    }
}

#[test]
fn n_g_declared_and_unused_is_refused_ng_unused() {
    let fx = fixture(false);
    let d = declare(&fx.doc, "N_g", 1.0);
    refused("N4 N_g declared, no coupling uses it", &fx, &d, NG_UNUSED, "declares N_g and no coupling uses it");
}

/// The declared value of `N_g` is a NAMED LIMIT, not a refusal (format 2's card placeholder; the writer's card is
/// `NG_CARD`, `ng_rules_card` writes 1.0 and 7.0): `N_g` used, declared with value 3.0, is admitted.
#[test]
fn the_declared_value_of_n_g_is_a_named_limit() {
    assert_eq!(
        LIMITS[1],
        "named limit: the declared value of N_g is not read (format 2's card placeholder; parameter_card refuses reading it)"
    );
    let fx = fixture(true);
    let mut d = fx.doc.clone();
    parameter(&mut d, "N_g")["value"] = json!([3.0, 0.0]);
    let o = outcome("N5 N_g used, declared value 3.0 (named limit)", &fx, &d);
    assert!(o.is_ok(), "{o:?}");
    println!("N5: {}", LIMITS[1]);
}

#[test]
fn a_port_parameter_declared_otherwise_is_refused_port_parameter() {
    let fx = fixture(false);
    let mut d = fx.doc.clone();
    parameter(&mut d, "g")["parameter_type"] = json!("complex");
    refused("N6 g declared complex", &fx, &d, PORT_PARAMETER, "g, a parameter of the port model");
    let mut d = fx.doc.clone();
    let p = parameter(&mut d, "m2");
    p["nature"] = json!("internal");
    p["expression"] = json!("lambda");
    refused("N6b m2 internal, expression lambda", &fx, &d, PORT_PARAMETER, "m2, a parameter of the port model");
}

#[test]
fn zero_declared_non_zero_is_refused_zero_declaration() {
    let fx = fixture(false);
    let mut d = fx.doc.clone();
    parameter(&mut d, "ZERO")["value"] = json!([1.0, 0.0]);
    refused("N7 ZERO value 1.0", &fx, &d, ZERO_DECLARATION, "read as zero by name by FeynKit");
}

#[test]
fn a_parameter_used_nowhere_is_refused_unused_parameter() {
    let fx = fixture(false);
    let d = declare(&fx.doc, "unused_x", 2.0);
    refused("N8 unused_x declared, used nowhere", &fx, &d, UNUSED_PARAMETER, "declares unused_x and the engine reads it nowhere");
}

/// The regularization block names `eps` and `eta`; a file with `"epsilon": "ep"` and one without the block are
/// refused by the stage's name, the key and the value found in the detail.
#[test]
fn the_regularization_block_names_eps_and_eta() {
    let fx = fixture(false);
    let mut d = fx.doc.clone();
    d["regularization"]["epsilon"] = json!("ep");
    refused("R1 regularization.epsilon ep", &fx, &d, REGULARIZATION, "regularization.epsilon is \"ep\"");
    let mut d = fx.doc.clone();
    d.as_object_mut().unwrap().remove("regularization");
    refused("R2 no regularization block", &fx, &d, REGULARIZATION, "regularization.epsilon is missing (no regularization block)");
}
