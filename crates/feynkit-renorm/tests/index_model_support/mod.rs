//! Shared fixtures of the index-model tests: the pinned files and the
//! format-2 models built from them (all logic in Rust).
#![allow(dead_code)]

use std::fs;
use std::io::Read;
use std::path::PathBuf;
use std::sync::OnceLock;

use feynkit_renorm::index_model::{Refusal, ValidatedModel, admit_for_run, validate};
use serde_json::{Value, json};

/// The fixture directory of the index model.
pub fn dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/index_model")
}

/// A JSON fixture of `tests/fixtures/index_model`.
pub fn fixture(name: &str) -> Value {
    let text = fs::read_to_string(dir().join(name)).unwrap_or_else(|e| panic!("{name}: {e}"));
    serde_json::from_str(&text).unwrap_or_else(|e| panic!("{name}: {e}"))
}

/// The raw bytes of a fixture.
pub fn fixture_bytes(name: &str) -> Vec<u8> {
    fs::read(dir().join(name)).unwrap_or_else(|e| panic!("{name}: {e}"))
}

/// The colour sector of [`port`]: the gluon, its ghost, the right-handed up quark and the sources of their BRST
/// transformations, with the rules of `S0` and `Delta1` between them. A selection of the rules of the Standard Model
/// (`index_model.rs` compares them one by one), small enough for many checks of a whole model; it is no theory of its
/// own, the chiral quark alone has an anomaly.
pub const COLOUR_SECTOR: &str = "sm_colour_sector.json";

/// The text of the one-family Standard Model in multiplets, with its counterterms and breaking of one loop, as the
/// writer gives it (`multiplet/sm1f_multiplet_exact_rank.json.gz`).
pub fn port_text() -> String {
    let raw = fs::read(
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/multiplet/sm1f_multiplet_exact_rank.json.gz"),
    )
    .expect("the one-family model");
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice())
        .read_to_string(&mut text)
        .expect("gzip");
    text
}

/// The model of [`port_text`].
pub fn port() -> Value {
    static PORT: OnceLock<Value> = OnceLock::new();
    PORT.get_or_init(|| serde_json::from_str(&port_text()).expect("the one-family model is JSON"))
        .clone()
}

/// [`port`] with the vertex rules `names` only, in this order; its particles, tensors and tables stay whole.
pub fn port_with(names: &[&str]) -> Value {
    let mut m = port();
    let rules = names
        .iter()
        .map(|n| find(&m["vertex_rules"], n).clone())
        .collect();
    keep_rules(&mut m, rules);
    block_mut(&mut m)["rules"]
        .as_object_mut()
        .unwrap()
        .retain(|k, _| names.contains(&k.as_str()));
    m
}

/// Adds the entries `new` to the list `key` of a model or of its block.
fn extend(at: &mut Value, key: &str, new: impl IntoIterator<Item = Value>) {
    at[key].as_array_mut().unwrap().extend(new);
}

/// An external parameter of a model.
fn parameter(name: &str, code: u32) -> Value {
    json!({"name": name, "lhablock": "TEST", "lhacode": [code], "nature": "external",
           "parameter_type": "complex", "value": [1.0, 0.0], "expression": null})
}

/// The leptons of [`port`] in any number `N_g` of generations. `L`, `E` and their sources carry a generation index in
/// one group of kind `flavour`; the Yukawa matrix `yE` is a tensor and its adjoint `yE_dag` declares nothing. Added is
/// the operator of dimension five of two lepton and two Higgs doublets (Weinberg's; its conjugate is left out): its
/// matrix `cLL` is symmetric and has the mass dimension -1, its two spinors are of one kind and are joined by the charge conjugation matrix `C`,
/// which keeps the model from a run, and it leaves lepton number conserved modulo two only.
pub fn generations_model() -> Value {
    let mut m = port_with(&[
        "S0_W_W_W",
        "S0_W_L_Lbar",
        "S0_W_H_Hbar",
        "S0_gh_W_L_src_Lbarbar",
        "S0_gh_W_Lbar_src_Lbar",
        "S0_gh_W_src_W",
        "S0_B_L_Lbar",
        "S0_B_E_Ebar",
        "S0_B_H_Hbar",
        "S0_gh_B_E_src_Ebarbar",
        "S0_L_Ebar_Hbar",
        "S0_Lbar_E_H",
        "S0_H_H_Hbar_Hbar",
        "Delta1_gh_W_L_Lbar",
    ]);
    let rule = "S0_L_L_H_H";
    extend(
        &mut m,
        "orders",
        [json!({"name": "DIM5", "expansion_order": 99, "hierarchy": 11, "kind": "coupling"})],
    );
    extend(&mut m, "parameters", [parameter("c_LLHH", 1)]);
    extend(
        &mut m,
        "couplings",
        [
            json!({"name": "GC_LLHH", "expression": "1\u{1D456}*c_LLHH", "orders": [["DIM5", 1]], "value": null}),
        ],
    );
    extend(
        &mut m,
        "lorentz_structures",
        [
            json!({"name": "L_LLHH", "spins": [2, 2, 1, 1], "structure": "C(idx(1,1),dummy(1))*ProjM(dummy(1),idx(1,2))"}),
        ],
    );
    let mut rules = m["vertex_rules"].as_array().unwrap().clone();
    rules.push(json!({"name": rule, "particles": ["L", "L", "H", "H"], "color_structures": ["1"],
                      "lorentz_structures": ["L_LLHH"], "couplings": [["GC_LLHH"]], "loop_order": 0, "role": "tree",
                      "operator": "S0", "grassmann_order": [0, 1]}));
    keep_rules(&mut m, rules);

    let b = block_mut(&mut m);
    let mut labels = serde_json::Map::new();
    for f in ["L", "E"] {
        let (space, dual) = (format!("gen.{f}"), format!("gen.{f}bar"));
        extend(
            b,
            "index_spaces",
            [
                json!({"name": space, "dim": "N_g", "dual": dual}),
                json!({"name": dual, "dim": "N_g", "dual": space}),
            ],
        );
        for p in [f.to_owned(), format!("src_{f}bar")] {
            extend(&mut b["particles"][p.as_str()], "slots", [json!(space)]);
        }
        labels.insert(f.into(), json!(space));
        labels.insert(format!("{f}bar"), json!(dual));
    }
    extend(
        b,
        "groups",
        [json!({"name": "Fl", "kind": "flavour", "spaces": labels})],
    );
    extend(
        b,
        "tensors",
        [
            json!({"name": "yE", "slots": ["gen.Lbar", "gen.E"], "group": "Fl",
                   "conjugate": {"tensor": "yE_dag", "perm": [1, 0], "factor": "1"}}),
            json!({"name": "yE_dag", "slots": ["gen.Ebar", "gen.L"], "group": "Fl"}),
            json!({"name": "cLL", "slots": ["gen.L", "gen.L"], "symmetric": [[0, 1]], "group": "Fl", "mass_dimension": -1,
                   "conjugate": {"tensor": "cLL_dag", "perm": [0, 1], "factor": "1"}}),
            json!({"name": "cLL_dag", "slots": ["gen.Lbar", "gen.Lbar"], "symmetric": [[0, 1]], "group": "Fl",
                   "mass_dimension": -1}),
        ],
    );
    for (rule, generations) in [
        ("S0_W_L_Lbar", "delta[gen.L](leg(2),leg(3))"),
        ("S0_B_L_Lbar", "delta[gen.L](leg(2),leg(3))"),
        ("Delta1_gh_W_L_Lbar", "delta[gen.L](leg(2),leg(3))"),
        ("S0_gh_W_L_src_Lbarbar", "delta[gen.L](leg(2),leg(3))"),
        ("S0_gh_W_Lbar_src_Lbar", "delta[gen.L](leg(3),leg(2))"),
        ("S0_L_Ebar_Hbar", "yE_dag(leg(2),leg(1))"),
        ("S0_Lbar_E_H", "yE(leg(1),leg(2))"),
    ] {
        let row = &mut b["rules"][rule]["rows"][0]["network"];
        *row = json!(format!("{}*{generations}", row.as_str().unwrap()));
    }
    for (rule, network) in [
        ("S0_B_E_Ebar", "delta[gen.E](leg(2),leg(3))"),
        ("S0_gh_B_E_src_Ebarbar", "delta[gen.E](leg(2),leg(3))"),
        (
            rule,
            "(epsF(leg(1),leg(3))*epsF(leg(2),leg(4)) + epsF(leg(1),leg(4))*epsF(leg(2),leg(3)))*cLL(leg(1),leg(2))",
        ),
    ] {
        b["rules"][rule] = json!({"rank": 1, "rows": [{"label": null, "network": network}]});
    }
    b["conventions"]["like_spinors"] =
        json!("the first leg of grassmann_order is the row, the second the column");
    grading_mut(&mut m, "lepton")["modulus"] = json!(2);
    m
}

/// The grading `name` of a model file, mutable.
pub fn grading_mut<'a>(m: &'a mut Value, name: &str) -> &'a mut Value {
    block_mut(m)["gradings"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|g| g["name"] == name)
        .unwrap()
}

/// The electroweak part of [`port`] with the coupling orders on its tensors (`TW` and `epsA` carry one power of the
/// coupling each) and with free coefficients `c1` to `c5` in two pole terms. The self-energy of the `W` has its two
/// covariant Lorentz structures on one network, `c4` and `c5`. The vertex of the `W` with two ghosts has three networks
/// on one Lorentz structure, the two traces of three generators and the loop of three structure constants, `c1`, `c2`
/// and `c3`; the three are independent as networks and not as tensors of SU(2), so the model has no tables.
pub fn free_coefficients_model() -> Value {
    let mut m = port_with(&[
        "S0_W_W_W",
        "S0_W_W_W_W",
        "S0_W_W_H_Hbar",
        "S0_W_gh_W_gh_Wbar",
        "S0_W_gh_W_src_W",
        "S0_W_L_Lbar",
        "S0_W_H_Hbar",
        "S0_gh_W_gh_W_src_gh_W",
        "S0_gh_W_L_src_Lbarbar",
        "S0_gh_W_src_W",
        "Delta1_gh_W_L_Lbar",
        "deltaS1_W_W",
        "deltaS1_W_gh_W_gh_Wbar",
    ]);
    for k in 1..=5 {
        let power = if k <= 3 { 3 } else { 2 };
        extend(&mut m, "parameters", [parameter(&format!("c{k}"), k)]);
        extend(
            &mut m,
            "couplings",
            [
                json!({"name": format!("GC_c{k}"), "expression": format!("c{k}*(eps)^(-1)"),
                    "orders": [["CT", 1], ["CTPOLE", 1], ["GW", power]], "value": null,
                    "laurent": {"variable": "eps", "terms": {"-1": format!("c{k}")}}}),
            ],
        );
    }
    extend(
        &mut m,
        "lorentz_structures",
        [
            json!({"name": "L_WW_1", "spins": [3, 3], "structure": "Metric(idx(1,1),idx(1,2))*P(dummy(1),1)*P(dummy(1),1)"}),
            json!({"name": "L_WW_2", "spins": [3, 3], "structure": "P(idx(1,1),1)*P(idx(1,2),1)"}),
        ],
    );
    for r in m["vertex_rules"].as_array_mut().unwrap() {
        if r["name"] == "deltaS1_W_W" {
            r["lorentz_structures"] = json!(["L_WW_1", "L_WW_2"]);
            r["couplings"] = json!([["GC_c4", "GC_c5"]]);
        } else if r["name"] == "deltaS1_W_gh_W_gh_Wbar" {
            r["color_structures"] = json!(["lab(31)", "lab(32)", "lab(33)"]);
            r["couplings"] = json!([["GC_c1"], ["GC_c2"], ["GC_c3"]]);
        }
    }
    let b = block_mut(&mut m);
    b.as_object_mut().unwrap().remove("values");
    for t in b["tensors"].as_array_mut().unwrap() {
        if t["name"] == "TW" || t["name"] == "epsA" {
            t["orders"] = json!([["GW", 1]]);
        }
    }
    b["rules"]["deltaS1_W_gh_W_gh_Wbar"] = json!({"rank": 3, "rows": [
        {"label": 31, "network": "TW(leg(1),sum(1),sum(2))*TW(leg(2),sum(2),sum(3))*TW(leg(3),sum(3),sum(1))"},
        {"label": 32, "network": "TW(leg(1),sum(1),sum(2))*TW(leg(3),sum(2),sum(3))*TW(leg(2),sum(3),sum(1))"},
        {"label": 33, "network": "epsA(leg(1),sum(1),sum(2))*epsA(leg(2),sum(2),sum(3))*epsA(leg(3),sum(3),sum(1))"}]});
    m
}

/// The whole models of the tests, by name.
pub fn models() -> Vec<(&'static str, Value)> {
    vec![
        ("the colour sector", fixture(COLOUR_SECTOR)),
        ("the one-family Standard Model", port()),
        ("the leptons in N_g generations", generations_model()),
        ("free coefficients", free_coefficients_model()),
    ]
}

/// The name of the first coupling of a rule.
pub fn coupling_of(model: &Value, rule: &str) -> String {
    find(&model["vertex_rules"], rule)["couplings"]
        .as_array()
        .unwrap()
        .iter()
        .flat_map(|row| row.as_array().unwrap())
        .find_map(|c| c.as_str())
        .unwrap()
        .to_owned()
}

/// MJ, the minimal component model (`rigid_su2/model_order2_minimal.json.gz`).
pub fn mj() -> Value {
    let raw = fs::read(
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/rigid_su2/model_order2_minimal.json.gz"),
    )
    .expect("MJ fixture");
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice())
        .read_to_string(&mut text)
        .expect("gzip");
    serde_json::from_str(&text).expect("MJ is JSON")
}

/// The block of a model file.
pub fn block(model: &Value) -> &Value {
    model
        .pointer("/extensions/hepkit_renorm/index_model")
        .expect("a block")
}

/// The block of a model file, mutable.
pub fn block_mut(model: &mut Value) -> &mut Value {
    model
        .pointer_mut("/extensions/hepkit_renorm/index_model")
        .expect("a block")
}

/// Sets the block of a model file.
pub fn set_block(model: &mut Value, b: Value) {
    if model.get("extensions").is_none_or(|e| !e.is_object()) {
        model["extensions"] = json!({});
    }
    if model["extensions"]
        .get("hepkit_renorm")
        .is_none_or(|e| !e.is_object())
    {
        model["extensions"]["hepkit_renorm"] = json!({});
    }
    model["extensions"]["hepkit_renorm"]["index_model"] = b;
}

/// The refusal of `validate`, printed (the test output names it).
pub fn refused(what: &str, model: &Value) -> Refusal {
    match validate(model) {
        Ok(_) => panic!("{what}: accepted, a refusal was expected"),
        Err(r) => {
            println!("{what}: refused [{}] {}", r.name(), r.context);
            r
        }
    }
}

/// The refusal of `admit_for_run`, printed.
pub fn refused_run(what: &str, model: &Value) -> Refusal {
    match admit_for_run(model) {
        Ok(_) => panic!("{what}: admitted for a run, a refusal was expected"),
        Err(r) => {
            println!("{what}: refused for a run [{}] {}", r.name(), r.context);
            r
        }
    }
}

/// `validate` must accept.
pub fn accepted(what: &str, model: &Value) -> ValidatedModel {
    match validate(model) {
        Ok(m) => {
            println!("{what}: accepted (index_model_sha256 {:?})", m.fingerprint);
            m
        }
        Err(r) => panic!("{what}: refused [{}] {}", r.name(), r.context),
    }
}

/// `admit_for_run` must accept.
pub fn admitted(what: &str, model: &Value) -> ValidatedModel {
    match admit_for_run(model) {
        Ok(m) => {
            println!("{what}: admitted for a run");
            m
        }
        Err(r) => panic!("{what}: refused for a run [{}] {}", r.name(), r.context),
    }
}

fn find<'a>(list: &'a Value, name: &str) -> &'a Value {
    list.as_array()
        .expect("a list")
        .iter()
        .find(|x| x["name"] == name)
        .unwrap_or_else(|| panic!("{name} not found"))
}

/// Keeps only the vertex rules `keep` of a model and the operators' lists.
pub fn keep_rules(model: &mut Value, rules: Vec<Value>) {
    let names: Vec<String> = rules
        .iter()
        .map(|r| r["name"].as_str().unwrap().to_owned())
        .collect();
    model["vertex_rules"] = Value::Array(rules.clone());
    for op in model["operators"].as_array_mut().unwrap() {
        let name = op["name"].as_str().unwrap().to_owned();
        op["vertex_rules"] = Value::Array(
            rules
                .iter()
                .filter(|r| r["operator"] == name.as_str())
                .map(|r| r["name"].clone())
                .collect(),
        );
    }
    let _ = names;
}

/// The trivial block on MJ: no space, every particle covered with no slot, no rule, colour through
/// a native group.
pub fn trivial_block(model: &Value) -> Value {
    let mut particles = serde_json::Map::new();
    for p in model["particles"].as_array().unwrap() {
        let name = p["name"].as_str().unwrap();
        let anti = p["antiname"].as_str().unwrap();
        // one member of each pair: the one whose name sorts first
        if name <= anti {
            particles.insert(name.to_owned(), json!({"slots": []}));
        }
    }
    json!({"format": "gamma5-index-model/1", "conventions": {}, "index_spaces": [],
           "groups": [{"name": "G", "kind": "SU", "n": 3, "native": true}],
           "gradings": [], "tensors": [], "particles": particles, "rules": {}})
}

/// The colour part of a block with colour declared (SU(3), conventions (ii), (iii)).
fn colour_declared() -> (Vec<Value>, Value, Vec<Value>) {
    let spaces = vec![
        json!({"name": "G.A", "dim": 8, "dual": "self"}),
        json!({"name": "G.F", "dim": 3, "dual": "G.Fbar"}),
        json!({"name": "G.Fbar", "dim": 3, "dual": "G.F"}),
    ];
    let group = json!({"name": "G", "kind": "SU", "n": 3, "spaces": {"A": "G.A", "F": "G.F", "Fbar": "G.Fbar"},
                       "heads": {"structure": "fG", "dsym": "dG", "generator": "TG"}});
    let tensors = vec![
        json!({"name": "fG", "slots": ["G.A","G.A","G.A"], "antisymmetric": [[0,1,2]], "group": "G"}),
        json!({"name": "dG", "slots": ["G.A","G.A","G.A"], "symmetric": [[0,1,2]], "group": "G"}),
        json!({"name": "TG", "slots": ["G.A","G.Fbar","G.F"], "conjugate": {"tensor": "TG", "perm": [0,2,1], "factor": "1"}, "group": "G"}),
    ];
    (spaces, group, tensors)
}

/// A rule from an MJ template: every format-2 field of `template`, then
/// the overrides.
pub fn rule_from(
    mj: &Value,
    template: &str,
    name: &str,
    particles: &[&str],
    colour: &[&str],
) -> Value {
    let mut r = find(&mj["vertex_rules"], template).clone();
    r["name"] = json!(name);
    r["particles"] = json!(particles);
    r["color_structures"] = json!(colour);
    r
}

/// The component model with colour declared (rung 0's declared arm), a
/// fragment: MJ's particles with colour 1, the rules `S0_G_G_G`,
/// `S0_G_Q1_Q1bar`, `Delta1_gh_G_Q1_Q1bar`, `S0_gh_G_src_G`, and the
/// four-gluon rule at its exact rank (two label rows), with values.
pub fn component_colour_declared() -> Value {
    let mj = mj();
    let mut m = mj.clone();
    for p in m["particles"].as_array_mut().unwrap() {
        p["color"] = json!(1);
    }
    for g in m["gauge_groups"].as_array_mut().unwrap() {
        g["native"] = Value::Null;
    }
    let rules = vec![
        rule_from(&mj, "S0_G_G_G", "S0_G_G_G", &["G", "G", "G"], &["1"]),
        rule_from(
            &mj,
            "S0_G_Q1_Q1bar",
            "S0_G_Q1_Q1bar",
            &["G", "Q1", "Q1~"],
            &["1"],
        ),
        rule_from(
            &mj,
            "Delta1_gh_G_Q1_Q1bar",
            "Delta1_gh_G_Q1_Q1bar",
            &["gh_G", "Q1", "Q1~"],
            &["1"],
        ),
        rule_from(
            &mj,
            "S0_gh_G_src_G",
            "S0_gh_G_src_G",
            &["gh_G", "src_G"],
            &["1"],
        ),
        {
            let mut r = rule_from(
                &mj,
                "S0_G_G_G_G",
                "S0_G_G_G_G",
                &["G", "G", "G", "G"],
                &["lab(1)", "lab(2)"],
            );
            r["couplings"] = json!([["GC_2", null], [null, "GC_3"]]);
            r
        },
    ];
    keep_rules(&mut m, rules);
    let (spaces, group, tensors) = colour_declared();
    let mut particles = serde_json::Map::new();
    for p in m["particles"].as_array().unwrap() {
        let name = p["name"].as_str().unwrap();
        let anti = p["antiname"].as_str().unwrap();
        if name > anti {
            continue;
        }
        let slots: Vec<&str> = match name {
            "G" | "gh_G" | "src_G" | "src_gh_G" => vec!["G.A"],
            "Q1" | "Q2" | "U" | "D" | "src_Qbar1" | "src_Qbar2" | "src_Ubar" | "src_Dbar" => {
                vec!["G.F"]
            }
            _ => vec![],
        };
        let mut e = json!({"slots": slots});
        match name {
            "src_G" => e["source_of"] = json!("G"),
            "src_Qbar1" => e["source_of"] = json!("Q1~"),
            _ => {}
        }
        particles.insert(name.to_owned(), e);
    }
    // MJ's T(a, i, jb) is (T^a)_{jb, i}; UFO f(a, b, c) is -fG(a, b, c)
    let c1 = "fG(sum(1),leg(2),leg(1))*fG(sum(1),leg(4),leg(3))";
    let c2 = "fG(sum(1),leg(3),leg(1))*fG(sum(1),leg(4),leg(2))";
    let c3 = "fG(sum(1),leg(4),leg(1))*fG(sum(1),leg(3),leg(2))";
    let b = json!({
        "format": "gamma5-index-model/1",
        "conventions": {"matrix_slots": "(adjoint, row = barred leg, column = unbarred leg)", "T_F": "lambda/2",
                         "f_G": "[TG^a, TG^b] = i fG^{abc} TG^c", "chain": "column to row",
                         "same_kind_spinors": "(vi) the first in grassmann_order is the row"},
        "index_spaces": spaces,
        "groups": [group],
        "gradings": [],
        "tensors": tensors,
        "values": {"sm_component": {"fG": {"builtin": "structure"}, "dG": {"builtin": "dsym"}, "TG": {"builtin": "generator_F"}}},
        "particles": particles,
        "rules": {
            "S0_G_G_G": {"rank": 1, "rows": [{"label": null, "network": "-fG(leg(1),leg(3),leg(2))"}]},
            "S0_G_Q1_Q1bar": {"rank": 1, "rows": [{"label": null, "network": "TG(leg(1),leg(3),leg(2))"}]},
            "Delta1_gh_G_Q1_Q1bar": {"rank": 1, "rows": [{"label": null, "network": "TG(leg(1),leg(3),leg(2))"}]},
            "S0_gh_G_src_G": {"rank": 1, "rows": [{"label": null, "network": "delta[G.A](leg(1),leg(2))"}]},
            "S0_G_G_G_G": {"rank": 2, "rows": [
                {"label": 1, "network": format!("{c1} - {c3}")},
                {"label": 2, "network": format!("{c1} + {c2}")}]}
        }
    });
    set_block(&mut m, b);
    m
}

/// The three dependent colour rows of MJ's four-gluon rule (a plant).
pub fn four_gluon_as_mj(model: &mut Value) {
    let c1 = "fG(sum(1),leg(2),leg(1))*fG(sum(1),leg(4),leg(3))";
    let c2 = "fG(sum(1),leg(3),leg(1))*fG(sum(1),leg(4),leg(2))";
    let c3 = "fG(sum(1),leg(4),leg(1))*fG(sum(1),leg(3),leg(2))";
    let mj = mj();
    let template = find(&mj["vertex_rules"], "S0_G_G_G_G").clone();
    for r in model["vertex_rules"].as_array_mut().unwrap() {
        if r["name"] == "S0_G_G_G_G" {
            r["couplings"] = template["couplings"].clone();
            r["color_structures"] = json!(["lab(1)", "lab(2)", "lab(3)"]);
        }
    }
    block_mut(model)["rules"]["S0_G_G_G_G"] = json!({"rank": 3, "rows": [
        {"label": 1, "network": c1}, {"label": 2, "network": c2}, {"label": 3, "network": c3}]});
}

/// The multiplet model, a fragment (the block on the rules it names, in carrier 2's form), with
/// colour declared (`native == false`) or native (the fallback: SU(2) declared, colour native).
pub fn multiplet_model(native: bool) -> Value {
    let mj = mj();
    let rename = [
        ("G", "G"),
        ("gh_G", "gh_G"),
        ("gh_G~", "gh_G~"),
        ("W1", "W"),
        ("gh_W1", "gh_W"),
        ("gh_W1~", "gh_W~"),
        ("Q1", "Q"),
        ("Q1~", "Q~"),
        ("U", "U"),
        ("U~", "U~"),
        ("H1", "H"),
        ("H1~", "H~"),
    ];
    let new_name = |old: &str| rename.iter().find(|(o, _)| *o == old).map(|(_, n)| *n);
    let mut m = mj.clone();
    let mut particles = Vec::new();
    for p in mj["particles"].as_array().unwrap() {
        let Some(n) = new_name(p["name"].as_str().unwrap()) else {
            continue;
        };
        let mut q = p.clone();
        q["name"] = json!(n);
        q["antiname"] = json!(new_name(p["antiname"].as_str().unwrap()).expect("partner kept"));
        q["antitexname"] = q["antiname"].clone();
        q["texname"] = json!(n);
        if !native {
            q["color"] = json!(1);
        }
        particles.push(q);
    }
    m["particles"] = Value::Array(particles);
    let mut props = Vec::new();
    for p in mj["propagators"].as_array().unwrap() {
        let Some(n) = new_name(p["particle"].as_str().unwrap()) else {
            continue;
        };
        let mut q = p.clone();
        q["particle"] = json!(n);
        q["name"] = json!(format!("{n}_prop"));
        props.push(q);
    }
    m["propagators"] = Value::Array(props);
    if !native {
        for g in m["gauge_groups"].as_array_mut().unwrap() {
            g["native"] = Value::Null;
        }
    }
    let colour = |declared: &str, nat: &str| -> String {
        if native {
            nat.to_owned()
        } else {
            declared.to_owned()
        }
    };
    let mut rules = vec![
        rule_from(&mj, "S0_W1_W2_W3", "S0_W_W_W", &["W", "W", "W"], &["1"]),
        rule_from(
            &mj,
            "S0_W1_Q1_Q2bar",
            "S0_W_Q_Q~",
            &["W", "Q", "Q~"],
            &[&colour("1", "Identity(2,3)")],
        ),
        rule_from(
            &mj,
            "Delta1_gh_W2_Q1_Q2bar",
            "Delta1_gh_W_Q_Q~",
            &["gh_W", "Q", "Q~"],
            &[&colour("1", "Identity(2,3)")],
        ),
        rule_from(
            &mj,
            "S0_Q1_Ubar_H2",
            "S0_Q_U~_H",
            &["Q", "U~", "H"],
            &[&colour("1", "Identity(1,2)")],
        ),
        rule_from(
            &mj,
            "S0_H1_H1_H1bar_H1bar",
            "S0_H_H_H~_H~",
            &["H", "H", "H~", "H~"],
            &["1"],
        ),
        rule_from(
            &mj,
            "S0_G_G_G",
            "S0_G_G_G",
            &["G", "G", "G"],
            &[&colour("1", "f(1,3,2)")],
        ),
        rule_from(
            &mj,
            "S0_G_Q1_Q1bar",
            "S0_G_Q_Q~",
            &["G", "Q", "Q~"],
            &[&colour("1", "T(1,2,3)")],
        ),
        {
            let mut r = rule_from(
                &mj,
                "S0_W1_W1_W2_W2",
                "S0_W_W_W_W",
                &["W", "W", "W", "W"],
                &["lab(101)", "lab(102)"],
            );
            r["lorentz_structures"] = json!(["L2", "L3"]);
            r["couplings"] = json!([["GC_9", null], [null, "GC_9"]]);
            r
        },
        {
            let mut r = rule_from(
                &mj,
                "DeltaS1_W1_W1_W2_W2",
                "DeltaS1_W_W_W_W",
                &["W", "W", "W", "W"],
                &["lab(201)", "lab(202)", "lab(203)"],
            );
            r["lorentz_structures"] = json!(["L2", "L3", "L14"]);
            r["couplings"] = json!([
                ["GC_235", null, null],
                [null, "GC_235", null],
                [null, null, "GC_235"]
            ]);
            r
        },
    ];
    if native {
        let mut r = find(&mj["vertex_rules"], "S0_G_G_G_G").clone();
        r["particles"] = json!(["G", "G", "G", "G"]);
        rules.push(r);
    } else {
        let mut r = rule_from(
            &mj,
            "S0_G_G_G_G",
            "S0_G_G_G_G",
            &["G", "G", "G", "G"],
            &["lab(301)", "lab(302)"],
        );
        r["couplings"] = json!([["GC_2", null], [null, "GC_3"]]);
        rules.push(r);
    }
    keep_rules(&mut m, rules);
    let w_spaces = vec![
        json!({"name": "W.A", "dim": 3, "dual": "self"}),
        json!({"name": "W.F", "dim": 2, "dual": "W.Fbar"}),
        json!({"name": "W.Fbar", "dim": 2, "dual": "W.F"}),
    ];
    let w_group = json!({"name": "W", "kind": "SU", "n": 2, "spaces": {"A": "W.A", "F": "W.F", "Fbar": "W.Fbar"},
                         "heads": {"structure": "epsA", "generator": "TW", "epsilon": ["epsF", "epsFb"]}});
    let w_tensors = vec![
        json!({"name": "epsA", "slots": ["W.A","W.A","W.A"], "antisymmetric": [[0,1,2]], "group": "W"}),
        json!({"name": "TW", "slots": ["W.A","W.Fbar","W.F"], "conjugate": {"tensor": "TW", "perm": [0,2,1], "factor": "1"}, "group": "W"}),
        json!({"name": "epsF", "slots": ["W.F","W.F"], "antisymmetric": [[0,1]], "group": "W"}),
        json!({"name": "epsFb", "slots": ["W.Fbar","W.Fbar"], "antisymmetric": [[0,1]], "group": "W"}),
    ];
    let mut values = json!({"epsA": {"builtin": "structure"}, "TW": {"builtin": "generator_F"},
                            "epsF": {"builtin": "levi_civita_F"}, "epsFb": {"builtin": "levi_civita_F"}});
    let (mut spaces, mut groups, mut tensors) = (w_spaces, vec![w_group], w_tensors);
    let g_on = |s: Vec<&'static str>| if native { vec![] } else { s };
    if native {
        groups.insert(
            0,
            json!({"name": "G", "kind": "SU", "n": 3, "native": true}),
        );
    } else {
        let (cs, cg, ct) = colour_declared();
        spaces.splice(0..0, cs);
        groups.insert(0, cg);
        tensors.splice(0..0, ct);
        values["fG"] = json!({"builtin": "structure"});
        values["dG"] = json!({"builtin": "dsym"});
        values["TG"] = json!({"builtin": "generator_F"});
    }
    let mut q_slots = g_on(vec!["G.F"]);
    q_slots.push("W.F");
    let particles = json!({
        "G": {"slots": g_on(vec!["G.A"])}, "gh_G": {"slots": g_on(vec!["G.A"])},
        "W": {"slots": ["W.A"]}, "gh_W": {"slots": ["W.A"]},
        "Q": {"slots": q_slots, "chirality": "L"}, "U": {"slots": g_on(vec!["G.F"]), "chirality": "R"},
        "H": {"slots": ["W.F"]}
    });
    let mut rules_block = json!({
        "S0_W_W_W": {"rank": 1, "rows": [{"label": null, "network": "epsA(leg(1),leg(2),leg(3))"}]},
        "S0_H_H_H~_H~": {"rank": 1, "rows": [{"label": null, "network": "delta[W.F](leg(1),leg(3))*delta[W.F](leg(2),leg(4)) + delta[W.F](leg(1),leg(4))*delta[W.F](leg(2),leg(3))"}]},
        "S0_W_W_W_W": {"rank": 2, "rows": [
            {"label": 101, "network": "2*delta[W.A](leg(1),leg(2))*delta[W.A](leg(3),leg(4)) - delta[W.A](leg(1),leg(3))*delta[W.A](leg(2),leg(4)) - delta[W.A](leg(1),leg(4))*delta[W.A](leg(2),leg(3))"},
            {"label": 102, "network": "2*delta[W.A](leg(1),leg(3))*delta[W.A](leg(2),leg(4)) - delta[W.A](leg(1),leg(2))*delta[W.A](leg(3),leg(4)) - delta[W.A](leg(1),leg(4))*delta[W.A](leg(2),leg(3))"}]},
        "DeltaS1_W_W_W_W": {"rank": 3, "rows": [
            {"label": 201, "network": "delta[W.A](leg(1),leg(2))*delta[W.A](leg(3),leg(4))"},
            {"label": 202, "network": "delta[W.A](leg(1),leg(3))*delta[W.A](leg(2),leg(4))"},
            {"label": 203, "network": "delta[W.A](leg(1),leg(4))*delta[W.A](leg(2),leg(3))"}]}
    });
    let r = rules_block.as_object_mut().unwrap();
    if native {
        r.insert(
            "S0_W_Q_Q~".into(),
            json!({"rank": 1, "rows": [{"label": null, "network": "TW(leg(1),leg(3),leg(2))"}]}),
        );
        r.insert(
            "Delta1_gh_W_Q_Q~".into(),
            json!({"rank": 1, "rows": [{"label": null, "network": "TW(leg(1),leg(3),leg(2))"}]}),
        );
        r.insert(
            "S0_Q_U~_H".into(),
            json!({"rank": 1, "rows": [{"label": null, "network": "epsF(leg(1),leg(3))"}]}),
        );
        r.insert(
            "S0_G_Q_Q~".into(),
            json!({"rank": 1, "rows": [{"label": null, "network": "delta[W.F](leg(2),leg(3))"}]}),
        );
    } else {
        r.insert("S0_W_Q_Q~".into(), json!({"rank": 1, "rows": [{"label": null, "network": "TW(leg(1),leg(3),leg(2))*delta[G.F](leg(2),leg(3))"}]}));
        r.insert("Delta1_gh_W_Q_Q~".into(), json!({"rank": 1, "rows": [{"label": null, "network": "TW(leg(1),leg(3),leg(2))*delta[G.F](leg(2),leg(3))"}]}));
        r.insert("S0_Q_U~_H".into(), json!({"rank": 1, "rows": [{"label": null, "network": "epsF(leg(1),leg(3))*delta[G.F](leg(1),leg(2))"}]}));
        r.insert("S0_G_Q_Q~".into(), json!({"rank": 1, "rows": [{"label": null, "network": "TG(leg(1),leg(3),leg(2))*delta[W.F](leg(2),leg(3))"}]}));
        r.insert(
            "S0_G_G_G".into(),
            json!({"rank": 1, "rows": [{"label": null, "network": "-fG(leg(1),leg(3),leg(2))"}]}),
        );
        r.insert("S0_G_G_G_G".into(), json!({"rank": 2, "rows": [
            {"label": 301, "network": "fG(sum(1),leg(1),leg(3))*fG(sum(1),leg(2),leg(4)) + fG(sum(1),leg(1),leg(4))*fG(sum(1),leg(2),leg(3))"},
            {"label": 302, "network": "fG(sum(1),leg(1),leg(2))*fG(sum(1),leg(3),leg(4)) - fG(sum(1),leg(1),leg(4))*fG(sum(1),leg(2),leg(3))"}]}));
    }
    let b = json!({
        "format": "gamma5-index-model/1",
        "conventions": {"matrix_slots": "(adjoint, row = barred leg, column = unbarred leg)", "T_F": "sigma/2; lambda/2",
                         "T_Fbar": "-T_F^T", "f_W": "eps^{abc}, eps^{123} = +1", "eps_F": "eps_12 = +1, j on Q, k on H",
                         "adjoint_basis": "cartesian", "chain": "column to row",
                         "same_kind_spinors": "(vi) the first in grassmann_order is the row"},
        "index_spaces": spaces,
        "groups": groups,
        "gradings": [{"name": "Y", "modulus": null, "charges": {"Q": "1/6", "U": "2/3", "H": "1/2"}}],
        "tensors": tensors,
        "values": {"sm_one_family": values},
        "particles": particles,
        "rules": rules_block
    });
    set_block(&mut m, b);
    m
}
