//! The flavour rows of `sm_ng` at loop order 1 (`fr/ng_rules.rs`): every word shape of the grammar is written on a
//! rule's legs by `flavour_network` and walked back by `walk_row` (N2's walker) to the SAME canonical factor: empty
//! chain, one letter, several letters with adjoints, chain times one and two traces, a weight-four trace, traces on
//! a slot-free rule, a trace on a rule with a gauge trace, and the trivial factor. Refused by name: a power of
//! `N_g`, a chain on a rule without generation legs, a mistyped chain (`flavour_type`).

use std::io::Read;

use feynkit_renorm::{
    flavour_words::FlavourFactor,
    networks::build::NetModel,
    ng_rules::{self, flavour_network, particles_chain_ends, rule_chain_ends, walk_row},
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

fn val(doc: &Json) -> Value {
    serde_json::from_str(&doc.dumps(Some(1), false)).unwrap()
}

fn sm_ng() -> Value {
    let m = Model::builtin("sm_one_family").unwrap();
    let store = OrderStore::from_json(&m, &gz("sm_one_family_store_T2_verified.json.gz")).expect("the store");
    // The producers' fields the real path binds for the order-1 store with a symbolic N_g (prime offset
    // 0), declared as a binary's main declares them
    feynkit_renorm::certificate::set_producer_fields(&feynkit_renorm::certificate::engine_and_fit_window(0).unwrap());
    let w = generations::write(&m, &store, &layout_options(&m, "multiplet").unwrap(), Some(0))
        .expect("the N_g model");
    val(&w.document)
}

fn rule<'a>(doc: &'a Value, name: &str) -> &'a Value {
    doc["vertex_rules"].as_array().unwrap().iter().find(|r| r["name"] == name).unwrap()
}

/// A loop-order-1 rule `name` on `particles` with the Lorentz structures and couplings of `like` (or `L41` and
/// `S0_B_B_H_Hbar`'s coupling for two vectors) and the rank-1 entry `network`.
fn add_rule(doc: &mut Value, name: &str, particles: &[&str], like: Option<&str>, network: &str) {
    let (lorentz, couplings, grassmann) = match like {
        Some(l) => {
            let r = rule(doc, l);
            let same: Vec<&str> = r["particles"].as_array().unwrap().iter().map(|p| p.as_str().unwrap()).collect();
            assert_eq!(same, particles, "{name}: the template's legs");
            (r["lorentz_structures"].clone(), r["couplings"].clone(), r["grassmann_order"].clone())
        }
        None => {
            if !doc["lorentz_structures"].as_array().unwrap().iter().any(|l| l["name"] == "L41") {
                doc["lorentz_structures"].as_array_mut().unwrap().push(json!({
                    "name": "L41", "spins": [3, 3],
                    "structure": "P(Bar(idx(1,1)),1)*P(Bar(idx(1,2)),1)+P(Bar(idx(1,1)),2)*P(Bar(idx(1,2)),2)"}));
            }
            let c = rule(doc, "S0_B_B_H_Hbar")["couplings"][0][0].clone();
            (json!(["L41"]), json!([[c]]), json!([]))
        }
    };
    let ncol = lorentz.as_array().unwrap().len();
    let couplings = json!([couplings[0].as_array().unwrap()[..ncol].to_vec()]);
    let rules = doc["vertex_rules"].as_array_mut().unwrap();
    rules.retain(|r| r["name"] != name);
    rules.push(json!({
        "name": name, "particles": particles, "color_structures": ["1"], "lorentz_structures": lorentz,
        "couplings": couplings, "loop_order": 1, "role": "ct_finite", "operator": "DeltaS1",
        "grassmann_order": grassmann}));
    let ops = doc["operators"].as_array_mut().unwrap();
    if !ops.iter().any(|o| o["name"] == "DeltaS1") {
        ops.push(json!({"name": "DeltaS1", "loop_order": 1, "role": "ct_finite", "description": "test rules",
                        "vertex_rules": []}));
    }
    let ext = doc.pointer_mut("/extensions/hepkit_renorm/operators").unwrap();
    if ext.get("DeltaS1").is_none() {
        ext["DeltaS1"] = json!({"laurent_powers": [0]});
    }
    let ops = doc["operators"].as_array_mut().unwrap();
    let op = ops.iter_mut().find(|o| o["name"] == "DeltaS1").unwrap();
    let list = op["vertex_rules"].as_array_mut().unwrap();
    if !list.iter().any(|r| r == name) {
        list.push(json!(name));
    }
    doc.pointer_mut("/extensions/hepkit_renorm/index_model/rules").unwrap()[name] =
        json!({"rank": 1, "rows": [{"label": null, "network": network}]});
}

fn load(doc: &Value) -> NetModel {
    NetModel::from_text(&serde_json::to_string(doc).unwrap()).unwrap_or_else(|e| panic!("model: {e}"))
}

fn product(gauge: &str, flavour: &str) -> String {
    match (gauge.is_empty(), flavour.is_empty()) {
        (true, _) => flavour.to_owned(),
        (_, true) => gauge.to_owned(),
        _ => format!("{gauge}*{flavour}"),
    }
}

/// Writes each factor on rule `name` (gauge part `gauge`, whose summed labels end below `first_sum`), loads the
/// model, walks the row and asserts the factor is read back with equal bytes and no `N_g` in the gauge part.
fn round_trip(base: &Value, name: &str, particles: &[&str], like: Option<&str>, gauge: &str, first_sum: u32, words: &[&str]) {
    let m0 = load(base);
    let ps: Vec<String> = particles.iter().map(|p| (*p).to_owned()).collect();
    let (alphabet, ends) = particles_chain_ends(&m0, &ps).expect("chain ends");
    let mut doc = base.clone();
    for w in words {
        let f = FlavourFactor::parse(w).unwrap();
        let (net, next) = flavour_network(&alphabet, &f, &ends, first_sum).unwrap_or_else(|e| panic!("{w}: {e}"));
        assert!(next >= first_sum);
        add_rule(&mut doc, name, particles, like, &product(gauge, &net));
        let m = load(&doc);
        let terms = walk_row(&m, name, 0).unwrap_or_else(|e| panic!("{w}: {e}"));
        assert_eq!(terms.len(), 1, "{w}: one canonical term");
        assert_eq!(terms[0].flavour, f, "{w}: written as {net}");
        assert_eq!(terms[0].flavour.to_string(), *w, "{w}: equal bytes");
        assert!(terms[0].gauge.dims.symbols.is_empty(), "{w}: no N_g left in the gauge part");
        println!("{name}: {w} -> {net} -> {}", terms[0].flavour);
    }
}

#[test]
fn every_word_shape_is_written_on_its_legs_and_walked_back() {
    let base = sm_ng();
    round_trip(
        &base,
        "W_G_Q_Qbar",
        &["G", "Q", "Q~"],
        Some("S0_G_Q_Qbar"),
        "TG(leg(1),leg(3),leg(2))*delta[W.F](leg(2),leg(3))",
        1,
        &[
            "[1]_(0,0)",
            "[y_u y_u^dag]_(0,0)",
            "[y_d y_d^dag y_u y_u^dag]_(0,0)",
            "[y_u y_u^dag]_(0,0) Tr(y_e y_e^dag)",
            "[1]_(0,0) Tr(y_d y_d^dag) Tr(y_u y_u^dag)",
            "[1]_(0,0) Tr(y_d y_d^dag y_u y_u^dag)",
        ],
    );
    round_trip(
        &base,
        "W_Q_Ubar_H",
        &["Q", "U~", "H"],
        Some("S0_Q_Ubar_H"),
        "epsF(leg(1),leg(3))*delta[G.F](leg(1),leg(2))",
        1,
        &["[y_u^dag]_(0,0)", "[y_u^dag y_d y_d^dag]_(0,0)", "[y_u^dag]_(0,0) Tr(y_u y_u^dag)"],
    );
    round_trip(
        &base,
        "W_B_B",
        &["B", "B"],
        None,
        "",
        1,
        &["Tr(y_u y_u^dag)", "Tr(y_e y_e^dag) Tr(y_u y_u^dag)", "Tr(y_d y_d^dag y_u y_u^dag)"],
    );
    round_trip(
        &base,
        "W_G_G",
        &["G", "G"],
        None,
        "TG(leg(1),sum(1),sum(2))*TG(leg(2),sum(2),sum(1))",
        3,
        &["1", "Tr(y_u y_u^dag)", "Tr(y_d y_d^dag) Tr(y_e y_e^dag)"],
    );
}

#[test]
fn a_power_a_chain_without_legs_and_a_mistyped_chain_are_refused() {
    let base = sm_ng();
    let mut d = base.clone();
    add_rule(
        &mut d,
        "W_G_Q_Qbar",
        &["G", "Q", "Q~"],
        Some("S0_G_Q_Qbar"),
        "TG(leg(1),leg(3),leg(2))*delta[W.F](leg(2),leg(3))*delta[gen.Q](leg(2),leg(3))",
    );
    add_rule(&mut d, "W_B_B", &["B", "B"], None, "y_u(sum(1),sum(2))*y_u_dag(sum(2),sum(1))");
    let m = load(&d);
    let (a, ends) = rule_chain_ends(&m, "W_G_Q_Qbar").unwrap();
    let e = flavour_network(&a, &FlavourFactor::parse("N_g^1 [1]_(0,0)").unwrap(), &ends, 1).unwrap_err();
    assert_eq!(e.name, ng_rules::POWER, "{e}");
    let e = flavour_network(&a, &FlavourFactor::parse("[y_u]_(0,0)").unwrap(), &ends, 1).unwrap_err();
    assert_eq!(e.name, "flavour_type", "{e}");
    let e = flavour_network(&a, &FlavourFactor::parse("Tr(y_u y_u^dag)").unwrap(), &ends, 1).unwrap_err();
    assert_eq!(e.name, ng_rules::LABELS, "{e}");
    let (a, ends) = rule_chain_ends(&m, "W_B_B").unwrap();
    let e = flavour_network(&a, &FlavourFactor::parse("[1]_(0,0)").unwrap(), &ends, 1).unwrap_err();
    assert_eq!(e.name, ng_rules::LABELS, "{e}");
}
