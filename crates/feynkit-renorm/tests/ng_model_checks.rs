//! Check 3(b) (`multiplet_check::n_g_at_one`): the model with a symbolic number of generations `N_g`, written by
//! `writer::generations` from the store the accepted one-family multiplet model was written from, at `N_g = 1`
//! (the value set `sm_ng_n1`) equal by value, rule by rule, to the accepted one-family model
//! (`multiplet/sm1f_multiplet_exact_rank.json.gz`), EXACTLY over Q(i), with its coupling orders, after the
//! admission of the SM artifact against the fixed tables. Planted controls: every refusal of the artifact by
//! name (the conjugation-deleted and orientation attacks, a frozen generation dimension, swapped labels, a
//! closed delta, a scalar Yukawa parameter, a misplaced particle slot, a Yukawa tensor on the wrong leg pair, a
//! missing delta); a coupling of the wrong sign; the coupling that differs by the product of the two primes
//! (passes modularly, refused exactly); a coupling order changed.

use std::io::Read;

use feynkit_renorm::{
    multiplet_check::{n_g_at_one_within, ng_n1_yukawas},
    spec::Model,
    store::{OrderStore, json::Json},
    writer::{generations, index_rules::layout_options},
};
use serde_json::{Value, json};

fn gz(name: &str) -> String {
    let raw = std::fs::read(
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/multiplet")
            .join(name),
    )
    .expect("fixture");
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice())
        .read_to_string(&mut text)
        .expect("gzip");
    text
}

fn port() -> Model {
    Model::builtin("sm_one_family").unwrap()
}

fn store(m: &Model) -> OrderStore {
    OrderStore::from_json(m, &gz("sm_one_family_store_T2_verified.json.gz")).expect("the store")
}

/// The accepted one-family multiplet model.
fn accepted() -> Value {
    serde_json::from_str(&gz("sm1f_multiplet_exact_rank.json.gz")).unwrap()
}

fn val(doc: &Json) -> Value {
    serde_json::from_str(&doc.dumps(Some(1), false)).unwrap()
}

fn ng(m: &Model) -> generations::WrittenGenerations {
    // The producers' fields the real path binds for the order-1 store with a symbolic N_g (prime offset
    // 0), declared as a binary's main declares them
    feynkit_renorm::certificate::set_producer_fields(&feynkit_renorm::certificate::engine_and_fit_window(0).unwrap());
    generations::write(
        m,
        &store(m),
        &layout_options(m, "multiplet").unwrap(),
        Some(0),
    )
    .expect("the N_g model")
}

fn rule<'a>(doc: &'a Value, name: &str) -> &'a Value {
    doc["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["name"] == name)
        .unwrap_or_else(|| panic!("rule {name}"))
}

fn coupling_mut<'a>(doc: &'a mut Value, name: &str) -> &'a mut Value {
    doc["couplings"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|c| c["name"] == name)
        .unwrap()
}

fn row_mut<'a>(doc: &'a mut Value, rule: &str) -> &'a mut Value {
    doc.pointer_mut(&format!(
        "/extensions/hepkit_renorm/index_model/rules/{rule}/rows/0/network"
    ))
    .unwrap()
}

fn block_mut(doc: &mut Value) -> &mut Value {
    doc.pointer_mut("/extensions/hepkit_renorm/index_model")
        .unwrap()
}

fn named<'a>(list: &'a mut Value, name: &str) -> &'a mut Value {
    list.as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|x| x["name"] == name)
        .unwrap_or_else(|| panic!("{name}"))
}

#[test]
fn at_one_generation_every_rule_equals_the_accepted_one_family_rule_exactly() {
    let m = port();
    let doc = val(&ng(&m).document);
    let r = n_g_at_one_within(&doc, &accepted(), &ng_n1_yukawas(), Some(0)).unwrap();
    println!(
        "{} rules, {} cells exactly, {} values ({} non-zero); conjugations {:?}",
        r.rules, r.exact, r.values, r.nonzero, r.conjugations
    );
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    assert_eq!(r.rules, 69);
    assert_eq!(r.conjugations.len(), 6);
    // the scope is stated: the accepted model's rules of loop order 1 are listed, not compared
    assert_eq!(r.excluded, vec!["loop order 1: 275 rules".to_owned()]);
    assert!(r.exact > 0 && r.nonzero > 0);
}

#[test]
fn every_refusal_of_the_artifact_is_planted() {
    let m = port();
    let doc = val(&ng(&m).document);
    let one = accepted();
    let ys = ng_n1_yukawas();
    let plant = |f: &dyn Fn(&mut Value)| -> String {
        let mut d = doc.clone();
        f(&mut d);
        let r = n_g_at_one_within(&d, &one, &ys, Some(0)).unwrap();
        println!("{:?}", r.failures);
        assert!(r.failures.len() <= 1, "the artifact refusal ends the check");
        r.failures.first().cloned().unwrap_or_default()
    };
    let cases: Vec<(&str, String, &str)> = vec![
        (
            "gen.U and gen.Ubar frozen at dimension 1",
            plant(&|d| {
                for s in ["gen.U", "gen.Ubar"] {
                    named(&mut block_mut(d)["index_spaces"], s)["dim"] = json!(1);
                }
            }),
            "sm_ng_spaces",
        ),
        (
            "the label pairs of Q and U swapped in Fl",
            plant(&|d| {
                let sp = &mut named(&mut block_mut(d)["groups"], "Fl")["spaces"];
                for (a, b) in [("Q", "U"), ("Qbar", "Ubar")] {
                    let (x, y) = (sp[a].clone(), sp[b].clone());
                    sp[a] = y;
                    sp[b] = x;
                }
            }),
            "sm_ng_group",
        ),
        (
            "the names of y_u and y_u_dag exchanged in the declarations and the vertices",
            plant(&|d| {
                let text = serde_json::to_string(block_mut(d)).unwrap();
                let text = text
                    .replace("y_u_dag", "@@")
                    .replace("y_u", "y_u_dag")
                    .replace("@@", "y_u");
                *block_mut(d) = serde_json::from_str(&text).unwrap();
            }),
            "sm_ng_tensor",
        ),
        (
            "the conjugation declaration of y_u deleted",
            plant(&|d| {
                named(&mut block_mut(d)["tensors"], "y_u")
                    .as_object_mut()
                    .unwrap()
                    .remove("conjugate");
            }),
            "sm_ng_conjugate",
        ),
        (
            "a scalar parameter y_u",
            plant(&|d| {
                d["parameters"].as_array_mut().unwrap().push(json!({"name": "y_u", "lhablock": "HEPKITRENORM", "lhacode": [6], "nature": "external", "parameter_type": "real", "value": [1.0, 0.0], "expression": null}));
            }),
            "sm_ng_parameter",
        ),
        (
            "the generation slot of Q first",
            plant(&|d| {
                block_mut(d)["particles"]["Q"]["slots"] = json!(["gen.Q", "G.F", "W.F"]);
            }),
            "sm_ng_particle",
        ),
        (
            "a Yukawa tensor on the wrong leg pair (its arguments swapped)",
            plant(&|d| {
                *row_mut(d, "S0_Q_Ubar_H") =
                    json!("epsF(leg(1),leg(3))*delta[G.F](leg(1),leg(2))*y_u_dag(leg(1),leg(2))");
            }),
            "sm_ng_flavour_factor",
        ),
        (
            "a missing delta[gen.Q]",
            plant(&|d| {
                let net = row_mut(d, "S0_W_Q_Qbar");
                let without = net
                    .as_str()
                    .unwrap()
                    .replace("*delta[gen.Q](leg(2),leg(3))", "");
                assert_ne!(&without, net.as_str().unwrap(), "the delta is there");
                *net = json!(without);
            }),
            "sm_ng_flavour_factor",
        ),
        (
            "the up vertex times a closed delta[gen.Q] (a factor N_g)",
            plant(&|d| {
                let net = row_mut(d, "S0_Qbar_U_Hbar");
                let with = format!(
                    "({})*delta[gen.Q](sum(202),sum(202))",
                    net.as_str().unwrap()
                );
                *net = json!(with);
            }),
            "sm_ng_flavour_factor",
        ),
    ];
    for (what, first, name) in cases {
        assert!(
            first.starts_with(&format!("artifact [{name}]")),
            "{what}: {first}"
        );
    }
}

/// The coupling of the rule `S0_Qbar_U_Hbar` (the GC_28) with a new expression or orders.
fn up_coupling(doc: &Value, f: impl Fn(&mut Value)) -> Value {
    let mut d = doc.clone();
    let g = rule(&d, "S0_Qbar_U_Hbar")["couplings"][0][0]
        .as_str()
        .unwrap()
        .to_owned();
    f(coupling_mut(&mut d, &g));
    d
}

#[test]
fn a_wrong_coupling_or_order_is_refused_exactly() {
    let m = port();
    let doc = val(&ng(&m).document);
    let one = accepted();
    let ys = ng_n1_yukawas();
    let failures = |d: &Value| -> Vec<String> {
        let r = n_g_at_one_within(d, &one, &ys, Some(0)).unwrap();
        println!("{:?}", r.failures);
        r.failures
    };
    let exact = |f: &String| f.starts_with("S0_Qbar_U_Hbar: cell (0, 0)") && f.contains("exactly");
    let modular = |f: &String| f.starts_with("S0_Qbar_U_Hbar: ") && f.contains("differ by value");
    // the sign: refused exactly and in every field of the one function (index_model::values::fields)
    let nfields = feynkit_renorm::index_model::values::fields().len();
    let d = up_coupling(&doc, |c| {
        let e = c["expression"].as_str().unwrap().to_owned();
        c["expression"] = json!(if e.starts_with("(-1)") {
            "(1)*1\u{1d456}"
        } else {
            "(-1)*1\u{1d456}"
        });
    });
    let f = failures(&d);
    assert_eq!(f.iter().filter(|x| exact(x)).count(), 1, "{f:?}");
    assert_eq!(f.iter().filter(|x| modular(x)).count(), nfields, "{f:?}");
    assert_eq!(f.len(), 1 + nfields, "{f:?}");
    // the coefficient: it differs from -i by the product of the two primes times i
    let primes: Vec<u64> = feynkit_renorm::index_model::values::fields()
        .iter()
        .map(|p| p.p())
        .collect();
    let product = u128::from(primes[0]) * u128::from(primes[1]);
    assert_eq!(
        product - 1,
        2_305_842_806_242_423_008,
        "the planted coefficient"
    );
    let d = up_coupling(&doc, |c| {
        c["expression"] = json!("(2305842806242423008)*1\u{1d456}");
    });
    let f = failures(&d);
    // the standard pair does not see it; the independent pair of the one function does, and the exact comparison
    let independent: Vec<String> = feynkit_renorm::exact::decision_fields()
        .iter()
        .filter(|x| x.role == feynkit_renorm::exact::FieldRole::Independent)
        .map(|x| format!("(p = {})", x.field.p()))
        .collect();
    assert_eq!(f.iter().filter(|x| exact(x)).count(), 1, "{f:?}");
    let seen: Vec<&String> = f.iter().filter(|x| modular(x)).collect();
    assert_eq!(seen.len(), independent.len(), "{f:?}");
    assert!(seen.iter().all(|x| independent.iter().any(|p| x.contains(p.as_str()))), "{f:?}");
    assert_eq!(f.len(), 1 + independent.len(), "{f:?}");
    // a coupling order changed: YUK 1 -> YUK 2
    let d = up_coupling(&doc, |c| c["orders"] = json!([["YUK", 2]]));
    let f = failures(&d);
    assert_eq!(f.len(), 1, "{f:?}");
    assert!(f[0].starts_with("S0_Qbar_U_Hbar: coupling orders"), "{f:?}");
}
