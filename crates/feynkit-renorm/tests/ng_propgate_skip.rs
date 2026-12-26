//! The values stage's skip narrowed to the propagator gate's classes. A two-leg class of `S0` with a SOURCE leg is a
//! vertex class (`rules::is_vertex_class`), which the writer writes as a vertex rule; it is now expected of the vertex
//! rules and compared like every vertex.
//!
//! The plant: one `S0` two-leg source rule deleted from a written `sm_ng` fixture is refused `m13ng_coverage` by THE
//! ADMISSION (`m13_ng::admit`, via `Fixture::m13`). Before the narrowing the skip hid it and the file was admitted; that
//! unarmed run is the mutant run that restores the old skip. The control: the clean fixture is admitted, with every
//! `S0` two-leg source class compared.
//!
//! Every outcome prints ONE line `SKIP OUTCOME <tag>: ADMITTED ... | REFUSED <name>: <detail>` before its assertion.
//! Statements of an admission: `m13_ng::STATEMENT`'s three lines (line 1: `propagators::NOT_COMPARED`).

mod m13ng_support;
mod ng_fits_support;

use feynkit_renorm::{
    bases::AllOrderBasis,
    m13_ng::{COVERAGE, Group},
    rules::is_vertex_class,
    spec::Model,
    store::{OrderStore, Role, StoreEntry},
};
use m13ng_support::*;
use serde_json::Value;

/// The `DeltaS1 B Q Qbar` fixture `[y_d y_d^dag]`.
fn fixture() -> Fixture {
    let ng = ng_fits_support::sm_ng(1);
    let b: AllOrderBasis = basis(&ng, 0, &["Qbar", "Q", "B"]);
    let e = b
        .elements
        .iter()
        .find(|e| e.flavour.as_ref().is_some_and(|x| x.to_string() == "[y_d y_d^dag]_(0,0)"))
        .expect("the element");
    let f = piece(&ng, &b, &e.name.clone(), 0);
    let mut store = OrderStore::for_model(&ng, 2).unwrap();
    store
        .add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), f)], "skip: B Q Qbar [y_d y_d^dag]").unwrap())
        .unwrap();
    write(Model::builtin("sm_one_family").unwrap(), ng, store)
}

/// Every `S0` rule of `doc` with two particles whose fields form a vertex class (a source leg): (rule, sorted fields).
fn source_rules(fx: &Fixture, doc: &Value) -> Vec<(String, Vec<String>)> {
    let field = |p: &str| -> String {
        doc.pointer(&format!("/extensions/hepkit_renorm/reverse_map/particles/{p}/field"))
            .and_then(Value::as_str)
            .unwrap_or_else(|| panic!("particle {p}: no field"))
            .to_owned()
    };
    let mut out = Vec::new();
    for r in doc["vertex_rules"].as_array().unwrap() {
        if r["operator"] != "S0" {
            continue;
        }
        let ps: Vec<&str> = r["particles"].as_array().unwrap().iter().map(|p| p.as_str().unwrap()).collect();
        let mut fields: Vec<String> = ps.iter().map(|p| field(p)).collect();
        fields.sort();
        if fields.len() == 2 && is_vertex_class(fx.ng.fields(), &fields) {
            out.push((r["name"].as_str().unwrap().to_owned(), fields));
        }
    }
    out
}

fn outcome(tag: &str, fx: &Fixture, doc: &Value) -> Result<feynkit_renorm::m13_ng::Admission, (String, String)> {
    match fx.m13(&serde_json::to_string_pretty(doc).unwrap()) {
        Ok(a) => {
            println!("SKIP OUTCOME {tag}: ADMITTED groups {} digest {}; {}", a.values().groups, a.values().digest, a.propagators());
            Ok(a)
        }
        Err(e) => {
            println!("SKIP OUTCOME {tag}: REFUSED {}: {}", e.name, e.detail.chars().take(1200).collect::<String>());
            Err((e.name, e.detail))
        }
    }
}

#[test]
fn skip_control_every_s0_two_leg_source_class_is_compared() {
    let fx = fixture();
    let rules = source_rules(&fx, &fx.doc);
    println!("S0 two-leg source rules: {rules:?}");
    assert!(!rules.is_empty(), "the fixture writes S0 two-leg source rules");
    let a = outcome("CONTROL", &fx, &fx.doc).expect("the clean fixture is admitted");
    let s0: Vec<&Group> = a.values().expected_nonzero.iter().filter(|g| g.operator == "S0" && g.fields.len() == 2).collect();
    println!("S0 two-leg groups expected non-zero: {s0:?}");
    for (rule, fields) in &rules {
        assert!(s0.iter().any(|g| &g.fields == fields), "rule {rule} {fields:?}: its class is expected and compared");
    }
}

#[test]
fn skip_plant_an_s0_two_leg_source_rule_deleted_is_refused_coverage() {
    let fx = fixture();
    let rules = source_rules(&fx, &fx.doc);
    let (rule, fields) = rules.first().cloned().expect("an S0 two-leg source rule");
    let mut d = fx.doc.clone();
    delete_rule(&mut d, &rule);
    assert!(source_rules(&fx, &d).iter().all(|(r, _)| *r != rule), "{rule} deleted");
    match outcome(&format!("PLANT {rule} {fields:?} deleted"), &fx, &d) {
        Err((n, x)) => {
            assert_eq!(n, COVERAGE, "{x}");
            assert!(x.contains("S0") && fields.iter().all(|f| x.contains(f.as_str())), "{x}");
        }
        Ok(_) => panic!("{rule} deleted: admitted (the skip hides it)"),
    }
}
