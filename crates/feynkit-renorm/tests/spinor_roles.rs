//! `index_model::spinor_roles::check`, the ONE check of the roles of the spinor indices of a model file's vertex rules,
//! on the JSON `Value` alone.
//!
//! - one plant per kind and wording of (i), (ii), (iii) and of an unreadable model, each refused with its exact kind
//!   and its exact detail; the honest controls admitted;
//! - the accepted one-family model (the repository's copy `tests/fixtures/multiplet/sm1f_multiplet_exact_rank.json.gz`,
//!   sha256 asserted): admitted, its census (the census 4: 344 rules, 224 uses, 289 chain terms, every one oriented
//!   from the barred leg to the fermion leg);
//! - the declaration the check reads (`pdg_code < 0`, `spin % 2 == 0`) equals FeynKit's `is_antiparticle()` and
//!   `is_fermion()` for every particle (the copy here);
//! - `eta` in a coupling: the same result as without it (the check reads no coupling; the field reader refuses `eta`);

use std::collections::BTreeMap;

use feynkit_renorm::{
    group_graphs::sha256_hex,
    index_model::spinor_roles::{SpinorRoleCensus, SpinorRoleKind, census, check, declared_roles},
};
use serde_json::{Value, json};

/// A three-leg model `[q~, q, g]` (leg 1 barred, leg 2 the fermion, leg 3 a vector) with one rule `V` (operator
/// `S0`) whose one Lorentz structure `L` is `structure`.
fn model(structure: &str) -> Value {
    model_on(&["q~", "q", "g"], structure)
}

fn model_on(legs: &[&str], structure: &str) -> Value {
    json!({
        "particles": [
            {"name": "q", "pdg_code": 1, "spin": 2},
            {"name": "q~", "pdg_code": -1, "spin": 2},
            {"name": "g", "pdg_code": 21, "spin": 3},
            {"name": "h", "pdg_code": 25, "spin": 1}],
        "lorentz_structures": [{"name": "L", "spins": [2, 2, 3], "structure": structure}],
        "couplings": [{"name": "GC_1", "expression": "(1)*g_s", "orders": [["QCD", 1]], "value": null}],
        "vertex_rules": [{"name": "V", "operator": "S0", "particles": legs, "lorentz_structures": ["L"]}],
    })
}

/// `check` refuses `m` with `kind` and exactly `detail`.
fn refused(tag: &str, m: &Value, kind: SpinorRoleKind, detail: &str) {
    let e = check(m).expect_err(tag);
    println!("{tag}: {e}");
    assert_eq!(e.kind, kind, "{tag}: {e}");
    assert_eq!(e.to_string(), detail, "{tag}");
}

const CLEAN: &str = "Gamma(idx(1,3),idx(1,1),idx(1,2))";

#[test]
fn honest_chains_are_admitted() {
    for s in [
        CLEAN,
        "Gamma(idx(1,3),idx(1,1),dummy(1))*ProjM(dummy(1),idx(1,2))+Gamma(idx(1,3),idx(1,1),dummy(1))*ProjP(dummy(1),idx(1,2))",
        "Identity(idx(1,1),dummy(7))*Gamma(Hat(dummy(2)),dummy(7),dummy(8))*Gamma(Hat(dummy(2)),dummy(8),dummy(9))*Gamma5(dummy(9),idx(1,2))*P(idx(1,3),1)",
        // a closed cycle beside the open chain: not this check's (M13-ng's m13ng_spinor_cycle)
        "Identity(dummy(3),dummy(4))*Identity(dummy(4),dummy(3))*Identity(idx(1,1),idx(1,2))*Metric(idx(1,3),idx(1,3))",
    ] {
        let c = census(&model(s)).unwrap_or_else(|e| panic!("{s}: {e}"));
        println!("{s}: {c:?}");
        assert_eq!((c.rules, c.uses, c.chains, c.oriented), (1, 1, split(s), split(s)), "{s}");
    }
    // a rule without fermion legs and without spinor matrices
    let c = census(&model_on(&["h", "h", "g"], "Metric(idx(1,3),idx(1,3))")).unwrap();
    assert_eq!((c.uses, c.chain_terms, c.chains), (0, 0, 0));
}

fn split(s: &str) -> usize {
    feynkit_renorm::rules_min::lorentz::split_top(s, '+').len()
}

#[test]
fn part_i_every_summed_label_once_a_row_and_once_a_column() {
    let t = |s: &str, what: &str| {
        let d = format!("(i) rule V (S0), Lorentz structure L, term 1 {s:?}: {what}");
        refused(what, &model(s), SpinorRoleKind::Dummy, &d);
    };
    t("Gamma(idx(1,3),idx(1,1),dummy(5))", "a dummy used once: dummy(5) (as a column)");
    t("Identity(dummy(5),idx(1,2))*Identity(idx(1,1),idx(1,2))", "a dummy used once: dummy(5) (as a row)");
    t(
        "Gamma(Hat(dummy(1)),dummy(2),idx(1,1))*Gamma(Hat(dummy(1)),dummy(2),idx(1,2))",
        "a dummy used twice as a row: dummy(2)",
    );
    t("Gamma(dummy(1),idx(1,1),dummy(2))*Gamma(dummy(1),idx(1,2),dummy(2))", "a dummy used twice as a column: dummy(2)");
    t(
        "Identity(idx(1,1),dummy(1))*Identity(dummy(1),idx(1,2))*Identity(dummy(1),dummy(2))",
        "a dummy used 3 times: dummy(1) (2 as a row, 1 as a column)",
    );
    // the dangling all-dummy chain: two ends, a dummy used once
    let s = "Identity(idx(1,1),idx(1,2))*Identity(dummy(1),dummy(2))";
    refused(
        "dangling",
        &model(s),
        SpinorRoleKind::Dummy,
        &format!("(i) rule V (S0), Lorentz structure L, term 1 {s:?}: a dummy used once: dummy(1) (as a row)"),
    );
}

#[test]
fn part_ii_every_leg_label_used_once_and_every_fermion_leg_carried() {
    let t = |s: &str, what: &str| {
        let d = format!("(ii) rule V (S0), Lorentz structure L, term 1 {s:?}: {what}");
        refused(what, &model(s), SpinorRoleKind::Leg, &d);
    };
    t(
        "Identity(idx(1,1),dummy(1))*Identity(dummy(1),idx(1,1))*Identity(idx(1,1),idx(1,2))",
        "a leg label used 3 times in spinor position: idx(1,1)",
    );
    t("Identity(idx(1,1),idx(1,4))", "a spinor label of no leg: idx(1,4) (the rule has 3 legs)");
    t("Metric(idx(1,3),idx(1,3))", "a fermion leg's label missing: idx(1,1) (leg 1, q~, pdg_code -1, a barred fermion)");
    t("Gamma(idx(1,3),idx(1,1),dummy(1))*Identity(dummy(1),idx(1,3))", "a fermion leg's label missing: idx(1,2) (leg 2, q, pdg_code 1, an unbarred fermion)");
    // the second term of an otherwise honest structure
    let s = format!("{CLEAN}+1+(-1)");
    refused(
        "1 + (-1)",
        &model(&s),
        SpinorRoleKind::Leg,
        "(ii) rule V (S0), Lorentz structure L, term 2 \"1\": a fermion leg's label missing: idx(1,1) (leg 1, q~, pdg_code -1, a barred fermion)",
    );
}

#[test]
fn part_iii_every_open_chain_from_the_barred_leg_to_the_fermion_leg() {
    let what = |r: usize, rd: &str, c: usize, cd: &str| {
        format!(
            "an open chain from idx(1,{r}) (row; leg {r}, {rd}) to idx(1,{c}) (column; leg {c}, {cd}): not from the barred-fermion leg (row) to the fermion leg (column)"
        )
    };
    let (bar, fer, vec_) = ("q~, pdg_code -1, a barred fermion", "q, pdg_code 1, an unbarred fermion", "g, pdg_code 21, not a fermion, spin 3");
    let s = "Gamma(idx(1,3),idx(1,2),idx(1,1))";
    refused("reversed", &model(s), SpinorRoleKind::Orientation, &format!("(iii) rule V (S0), Lorentz structure L, term 1 {s:?}: {}", what(2, fer, 1, bar)));
    let s = "Gamma(idx(1,3),idx(1,1),dummy(1))*ProjM(idx(1,2),dummy(1))";
    // a two-factor chain transposed at its end: (i), a dummy used twice as a column
    refused(
        "transposed end",
        &model(s),
        SpinorRoleKind::Dummy,
        &format!("(i) rule V (S0), Lorentz structure L, term 1 {s:?}: a dummy used twice as a column: dummy(1)"),
    );
    // a chain ending on the vector's leg (and the fermion leg carried apart)
    let s = "Identity(idx(1,1),idx(1,3))*Metric(idx(1,2),idx(1,2))";
    refused("leg 3", &model(s), SpinorRoleKind::Leg, &format!("(ii) rule V (S0), Lorentz structure L, term 1 {s:?}: a fermion leg's label missing: idx(1,2) (leg 2, q, pdg_code 1, an unbarred fermion)"));
    let s = "Identity(idx(1,1),idx(1,3))*Identity(idx(1,2),dummy(1))*Identity(dummy(1),idx(1,2))";
    refused("leg 2 twice", &model(s), SpinorRoleKind::Leg, &format!("(ii) rule V (S0), Lorentz structure L, term 1 {s:?}: a leg label used 2 times in spinor position: idx(1,2)"));
    // two barred legs: the second chain's column end is barred
    let m = model_on(&["q~", "q", "q~", "q"], "Identity(idx(1,1),idx(1,2))*Identity(idx(1,3),idx(1,4))+Identity(idx(1,1),idx(1,4))*Identity(idx(1,2),idx(1,3))");
    let e = check(&m).unwrap_err();
    println!("four fermions: {e}");
    assert_eq!(e.kind, SpinorRoleKind::Orientation);
    assert_eq!(
        e.to_string(),
        format!(
            "(iii) rule V (S0), Lorentz structure L, term 2 \"Identity(idx(1,1),idx(1,4))*Identity(idx(1,2),idx(1,3))\": {}",
            what(2, fer, 3, bar)
        )
    );
    let s = "Identity(idx(1,1),idx(1,3))";
    let m = model_on(&["q~", "q", "q~"], s);
    let e = check(&m).unwrap_err();
    assert_eq!(e.kind, SpinorRoleKind::Leg, "{e}");
    let m = model_on(&["q~", "g", "q"], "Identity(idx(1,1),idx(1,2))*Identity(idx(1,3),dummy(1))*Identity(dummy(1),idx(1,3))");
    let e = check(&m).unwrap_err();
    assert_eq!(e.kind, SpinorRoleKind::Leg, "{e}");
    let m = model_on(&["q~", "g", "q"], "Identity(idx(1,2),idx(1,3))*Identity(idx(1,1),dummy(1))*Metric(idx(1,2),idx(1,2))");
    let e = check(&m).unwrap_err();
    assert_eq!(e.kind, SpinorRoleKind::Dummy, "{e}");
    let m = model_on(&["q~", "g", "q"], "Identity(idx(1,2),idx(1,3))+Identity(idx(1,1),idx(1,3))");
    let e = check(&m).unwrap_err();
    println!("vector leg at a row: {e}");
    assert_eq!(e.kind, SpinorRoleKind::Leg, "{e}");
    assert_eq!(
        e.to_string(),
        "(ii) rule V (S0), Lorentz structure L, term 1 \"Identity(idx(1,2),idx(1,3))\": a fermion leg's label missing: idx(1,1) (leg 1, q~, pdg_code -1, a barred fermion)"
    );
    let m = model_on(&["q~", "g", "q", "q~"], "Identity(idx(1,1),idx(1,3))*Identity(idx(1,2),idx(1,4))");
    let e = check(&m).unwrap_err();
    println!("vector leg at a row (four legs): {e}");
    assert_eq!(e.kind, SpinorRoleKind::Orientation, "{e}");
    let m = model_on(&["q~", "g", "q", "h"], "Identity(idx(1,1),idx(1,3))*Identity(idx(1,2),idx(1,4))");
    let e = check(&m).unwrap_err();
    println!("non-fermion chain: {e}");
    assert_eq!(e.kind, SpinorRoleKind::Orientation, "{e}");
    assert_eq!(
        e.to_string(),
        format!(
            "(iii) rule V (S0), Lorentz structure L, term 1 \"Identity(idx(1,1),idx(1,3))*Identity(idx(1,2),idx(1,4))\": {}",
            what(2, vec_, 4, "h, pdg_code 25, not a fermion, spin 1")
        )
    );
}

#[test]
fn an_unreadable_model_is_refused_never_a_panic() {
    let t = |m: &Value, detail: &str| refused(detail, m, SpinorRoleKind::Unreadable, detail);
    t(&json!({}), "(unreadable): the model has no `particles` array");
    t(&json!({"particles": []}), "(unreadable): the model has no `lorentz_structures` array");
    t(&json!({"particles": [], "lorentz_structures": []}), "(unreadable): the model has no `vertex_rules` array");
    t(&json!({"particles": [{"name": "q", "spin": 2}]}), "(unreadable): particle q has no integer `pdg_code`");
    let mut m = model(CLEAN);
    m["vertex_rules"][0]["particles"][2] = json!("z");
    t(&m, "(unreadable) rule V (S0): leg 3: the particle \"z\" is not declared");
    let mut m = model(CLEAN);
    m["vertex_rules"][0]["lorentz_structures"][0] = json!("L9");
    t(&m, "(unreadable) rule V (S0), Lorentz structure L9: the Lorentz structure is not declared");
    let s = "Gamma(idx(1,3),idx(1,1),idx(2,2))";
    let e = check(&model(s)).unwrap_err();
    println!("an index of shift 2: {e}");
    assert_eq!(e.kind, SpinorRoleKind::Unreadable);
    assert!(e.to_string().starts_with(&format!("(unreadable) rule V (S0), Lorentz structure L, term 1 {s:?}: the structure parser refuses the term: ")), "{e}");
}

/// The declaration check reads, per particle: (barred, fermion).
fn declared(m: &Value) -> BTreeMap<String, (bool, bool)> {
    declared_roles(m).unwrap().into_iter().map(|(n, r)| (n, (r.is_barred(), r.is_fermion()))).collect()
}

/// FeynKit's reading of the same file: per particle, (`is_antiparticle()`, `is_fermion()`).
fn feynkit(text: &str) -> BTreeMap<String, (bool, bool)> {
    let fk = feynkit_model::Model::from_json(text).unwrap_or_else(|e| panic!("FeynKit's reader: {e}"));
    let v: Value = serde_json::from_str(text).unwrap();
    v["particles"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| {
            let n = p["name"].as_str().unwrap();
            let fp = fk.particle(n).unwrap_or_else(|e| panic!("{n}: {e}"));
            (n.to_owned(), (fp.is_antiparticle(), fp.is_fermion()))
        })
        .collect()
}

fn one_family_text() -> String {
    let raw = std::fs::read(std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/multiplet/sm1f_multiplet_exact_rank.json.gz"))
        .expect("the fixture");
    let mut text = String::new();
    std::io::Read::read_to_string(&mut flate2::read::GzDecoder::new(raw.as_slice()), &mut text).expect("gzip");
    assert_eq!(sha256_hex(text.as_bytes()), "829a8ed517ee4cb1d89a1c85c6922de31c3320da7d3756829a8d8c819066f5ae");
    text
}

fn pdg_reading_equals_feynkit(tag: &str, text: &str) {
    let m: Value = serde_json::from_str(text).unwrap();
    let (ours, theirs) = (declared(&m), feynkit(text));
    let barred = ours.values().filter(|x| x.0).count();
    let fermions = ours.values().filter(|x| x.1).count();
    println!("{tag}: {} particles, {barred} barred (pdg_code < 0), {fermions} fermions; FeynKit's reading equal: {}", ours.len(), ours == theirs);
    assert_eq!(ours, theirs, "{tag}");
    assert!(barred > 0 && fermions > 0, "{tag}");
}

fn census_of(tag: &str, text: &str) -> SpinorRoleCensus {
    let m: Value = serde_json::from_str(text).unwrap();
    let c = census(&m).unwrap_or_else(|e| panic!("{tag}: REFUSED {e}"));
    println!(
        "{tag}: ADMITTED; {} rules, {} uses, {} chain terms, {} open chains, {} oriented barred (row) -> fermion (column), {} closed",
        c.rules, c.uses, c.chain_terms, c.chains, c.oriented, c.closed
    );
    assert_eq!(c.oriented, c.chains, "{tag}");
    c
}

#[test]
fn the_accepted_one_family_model_is_admitted_with_census_4s_counts() {
    let text = one_family_text();
    let c = census_of("829a8ed5 (repository copy)", &text);
    assert_eq!((c.rules, c.uses, c.chain_terms, c.chains, c.oriented, c.closed), (344, 224, 289, 289, 289, 0));
    pdg_reading_equals_feynkit("829a8ed5 (repository copy)", &text);
}

#[test]
fn eta_in_a_coupling_gives_the_same_result() {
    let text = one_family_text();
    let clean: Value = serde_json::from_str(&text).unwrap();
    let mut eta = clean.clone();
    let mut n = 0;
    for c in eta["couplings"].as_array_mut().unwrap() {
        if let Some(e) = c["expression"].as_str() {
            c["expression"] = json!(format!("({e})*eta"));
            n += 1;
        }
    }
    assert!(n > 0);
    println!("eta in {n} couplings");
    assert_eq!(census(&clean), census(&eta));
    assert!(check(&eta).is_ok());
    // and a planted model: the same refusal with eta
    let fermions: Vec<&str> =
        clean["particles"].as_array().unwrap().iter().filter(|p| p["spin"].as_i64().unwrap() % 2 == 0).map(|p| p["name"].as_str().unwrap()).collect();
    let rule = clean["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .position(|r| r["particles"].as_array().unwrap().iter().any(|p| fermions.contains(&p.as_str().unwrap())))
        .unwrap();
    let mut plant = clean.clone();
    let ln = plant["vertex_rules"][rule]["lorentz_structures"][0].as_str().unwrap().to_owned();
    plant["lorentz_structures"].as_array_mut().unwrap().push(json!({"name": "F3Eta", "spins": [], "structure": "1"}));
    plant["vertex_rules"][rule]["lorentz_structures"][0] = json!("F3Eta");
    let mut plant_eta = plant.clone();
    plant_eta["couplings"] = eta["couplings"].clone();
    let (a, b) = (check(&plant).unwrap_err(), check(&plant_eta).unwrap_err());
    println!("planted (structure {ln} -> F3Eta = 1): {a}");
    assert_eq!(a, b);
    assert_eq!(a.kind, SpinorRoleKind::Leg);
    // the reader refuses eta; this check does not read it
    let mut only = model(CLEAN);
    only["couplings"][0]["expression"] = json!("eta");
    assert_eq!(check(&only), check(&model(CLEAN)));
}

