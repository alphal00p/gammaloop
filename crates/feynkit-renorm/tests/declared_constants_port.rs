//! THE raw rule on every path engine data flow through the port. Every key of every record is checked BEFORE
//! anything is summed and whatever its flags or `clean` say, under the record's scheme (tagged on this route), the
//! class's ghost number and the GRAPH's loops (never the record's order); again on the translated atom (a constant
//! that appears only through a coupling is refused at its key). A raised `master_constant` still refuses the record
//! (no explained-flag path).
//!
//! Synthetic data: the frozen one-loop records of `B B` (`fixtures/forest_records/records_sample.json.gz`), in the
//! engine's layout taken to order 3 by an inserted coupling `GC_INS = i (16 pi^2)^-1` per order, and
//! as the bundle the engine sets write (order 1).

mod matching_support;

use std::{collections::BTreeMap, path::PathBuf};

use feynkit_renorm::{
    engine_sets::{EngineSets, read_engine_sets},
    exact::PrimeField,
    fingerprint::Fingerprinter,
    forest_keys::RecordSource,
    functional::standard_legs,
    laurent_data::LaurentSource,
    spec::Model,
};
use matching_support::json;

type Bundle = BTreeMap<String, BTreeMap<String, String>>;
type Rec = (String, serde_json::Value, String);

const CLASS: &str = "B_B";
/// A bundle record of the sample.
const PLANTED: &str = "00002.json";

fn sample() -> (String, Bundle) {
    let doc = json("forest_records/records_sample.json.gz");
    let model = doc["model_json"].as_str().unwrap().to_owned();
    let files = doc["classes"][CLASS]
        .as_object()
        .unwrap()
        .iter()
        .map(|(f, t)| (f.clone(), t.as_str().unwrap().to_owned()))
        .collect();
    (model, BTreeMap::from([(CLASS.to_owned(), files)]))
}

/// One forest record of the bundle in the engine's layout (as `tests/engine_sets.rs` writes it).
fn engine_record(class: &str, file: &str, text: &str) -> Rec {
    let r: serde_json::Value = serde_json::from_str(text).unwrap();
    let id = format!("{class}-{}", file.trim_end_matches(".json"));
    let mut keys = Vec::new();
    for (k, v) in r["keys"].as_object().unwrap() {
        let (a, b) = k.split_once(',').unwrap();
        keys.push(serde_json::json!({"r": a.parse::<i64>().unwrap(), "k": b.parse::<i64>().unwrap(), "value": v}));
    }
    let mut legs = Vec::new();
    let mut dot = format!("digraph feynkit {{\n  graph [feynkit_name=\"{id}\"];\n");
    for l in r["legs"].as_array().unwrap() {
        let p = l["particle"].as_str().unwrap();
        let index = l["leg"].as_u64().unwrap();
        let incoming = l["flow"] == "sink";
        let state = if incoming { "incoming" } else { "outgoing" };
        let ext = serde_json::json!({"name": format!("ext{index}"), "index": index, "state": state, "connection": index}).to_string();
        let ends = if incoming { format!("ext{index} -> v0") } else { format!("v0 -> ext{index}") };
        dot.push_str(&format!(
            "  {ends} [id={}, particle_id=1, pdg=1, particle=\"{p}\", directed=false, external=\"{}\", is_dummy=false, numerator=\"1\"];\n",
            l["edge"],
            ext.replace('"', "\\\"")
        ));
        legs.push(serde_json::json!({"edge": l["edge"], "flow": l["flow"], "hedge": l["hedge"], "momentum": l["momentum"], "particle": p}));
    }
    dot.push_str("  v0 -> v0 [id=99, particle=\"B\", external=\"null\"];\n}\n");
    let rec = serde_json::json!({
        "schema": "gammaloop.renormalize.record/1",
        "id": id,
        "status": r["status"],
        "gammaloop_id": "gl-test",
        "loops": r["loops"],
        "keys": keys,
        "legs": legs,
        "checks": {"auxiliary_mass": false, "logarithm": false, "master_constant": false, "float": false},
        "key_form": "bmhv_canonical/1",
        "lorentz_scheme": "bmhv",
        "symbolic_couplings": true,
        "record_level": "elements",
        "depth_margin": 0,
    });
    (id, rec, dot)
}

/// The engine records of the sample at order `order`: every key times `GC_INS^(order - 1)` (one-loop graphs).
fn records_at(bundle: &Bundle, order: u32) -> Vec<Rec> {
    let mut out = Vec::new();
    for (f, t) in &bundle[CLASS] {
        if f == "graphs.json" {
            continue;
        }
        let (id, mut r, d) = engine_record(CLASS, f, t);
        if order > 1 {
            for k in r["keys"].as_array_mut().unwrap() {
                let v = k["value"].as_str().unwrap().to_owned();
                k["value"] = serde_json::json!(format!("({v})*UFO::{{}}::GC_INS^{}", order - 1));
            }
        }
        out.push((id, r, d));
    }
    out
}

/// The sample's model with the coupling `GC_INS = i (16 pi^2)^-1` and, for N6, `GC_Z3` bound to the store symbol of
/// `zeta3` (test-built: no written model declares a constant before `c = 4`).
fn model_with(model_json: &str, couplings: &[(&str, &str)]) -> String {
    let mut doc: serde_json::Value = serde_json::from_str(model_json).unwrap();
    for (name, expression) in couplings {
        doc["couplings"].as_array_mut().unwrap().push(serde_json::json!(
            {"name": name, "expression": expression, "orders": [], "value": null}
        ));
    }
    doc.to_string()
}

const INS: (&str, &str) = ("GC_INS", "(1/16)*1𝑖*(pi)^(-2)");

fn work_dir(name: &str, model_json: &str, recs: &[Rec]) -> PathBuf {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("declared_constants_port_{name}"));
    let _ = std::fs::remove_dir_all(&dir);
    let set = dir.join("sets/s0");
    std::fs::create_dir_all(set.join("dots")).unwrap();
    std::fs::write(dir.join("model_0000000000000000.json"), model_json).unwrap();
    let mut lines = String::new();
    for (id, rec, dot) in recs {
        lines.push_str(&rec.to_string());
        lines.push('\n');
        std::fs::write(set.join(format!("dots/{id}.dot")), dot).unwrap();
    }
    std::fs::write(set.join("records.jsonl"), lines).unwrap();
    // a tagged run's journal: its `begin` line (as tests/engine_sets.rs)
    std::fs::write(set.join("records.jsonl.journal"), "{\"event\":\"begin\"}\n").unwrap();
    dir
}

fn read(name: &str, model_json: &str, recs: &[Rec], order: u32) -> Result<EngineSets, String> {
    read_engine_sets(&[work_dir(name, model_json, recs)], order).map_err(|e| e.to_string())
}

/// The engine records with `zeta(3)` planted in the record `id`: at `k = 1` beside the simple pole's value, at `k = 2`
/// as a new key; `flag` raises `master_constant`.
fn with_zeta(recs: &[Rec], id: &str, k: i64, flag: bool) -> Vec<Rec> {
    let mut out = recs.to_vec();
    let one = out.iter_mut().find(|(i, _, _)| i == id).unwrap();
    one.1["checks"]["master_constant"] = serde_json::json!(flag);
    let keys = one.1["keys"].as_array_mut().unwrap();
    let simple = keys.iter().position(|e| e["k"] == 1).expect("a simple pole");
    let (r, v) = (keys[simple]["r"].clone(), keys[simple]["value"].as_str().unwrap().to_owned());
    match k {
        1 => keys[simple]["value"] = serde_json::json!(format!("{v}+({v})*symbolica::zeta(3)")),
        _ => keys.push(serde_json::json!({"r": r, "k": k, "value": format!("({v})*symbolica::zeta(3)")})),
    }
    out
}

/// THE raw rule's refusal at `(0, k)` of a one-loop ghost-zero graph.
fn raw_refusal(k: i64) -> String {
    format!("the constant zeta3 at the engine key (r, k) = (0, {k}) of a tagged record, ghost number 0, L = 1")
}

/// The bundle with the record `PLANTED`'s key `key` replaced by `f(value)` (a new key from the simple pole's value)
/// and its engine checks `checks`.
fn bundle_with(bundle: &Bundle, key: &str, f: impl Fn(&str) -> String, checks: serde_json::Value) -> Bundle {
    let mut rec: serde_json::Value = serde_json::from_str(&bundle[CLASS][PLANTED]).unwrap();
    let v = rec["keys"]["0,1"].as_str().unwrap().to_owned();
    rec["keys"][key] = serde_json::json!(f(&v));
    rec["engine_checks"] = checks;
    let mut out = bundle.clone();
    out.get_mut(CLASS).unwrap().insert(PLANTED.to_owned(), rec.to_string());
    out
}

fn clean() -> serde_json::Value {
    serde_json::json!({"auxiliary_mass": false, "logarithm": false, "master_constant": false, "float": false, "clean": true})
}

/// The two bundle paths of the port on `bundle`: the text objects ([`RecordSource::package_atoms`]) and the class
/// data ([`LaurentSource::laurent`]); each refusal's text.
fn bundle_paths(model: &Model, model_json: &str, bundle: &Bundle) -> [Result<(), String>; 2] {
    let class: Vec<String> = vec!["B".into(), "B".into()];
    let legs = standard_legs(model.fields(), &class).unwrap();
    let src = match RecordSource::from_bundle(model, model_json, bundle.clone()) {
        Ok(s) => s,
        Err(e) => return [Err(e.to_string()), Err(e.to_string())],
    };
    let atoms = src.package_atoms(&class, &legs).map(|_| ()).map_err(|e| e.to_string());
    let names: Vec<String> = model.parameter_dimensions().iter().map(|(n, _)| n.clone()).collect();
    let fp = Fingerprinter::new(model, PrimeField::standard(), 6).unwrap();
    let samples = fp.samples(&class, 2, 19).unwrap();
    let data = src.laurent(&class, &fp, &names, &samples).map(|_| ()).map_err(|e| e.to_string());
    [atoms, data]
}

/// A one-loop graph taken to order 3 by inserted vertices (`GC_INS^2`) with `zeta(3)` in its simple pole. Flag
/// raised: refused by the flag (no explain path). Flag clear: THE raw rule refuses it (`L = 1`, the graph's loops,
/// never the order), in the engine sets and on both bundle paths.
#[test]
fn inserted_vertices_never_admit_a_constant() {
    let (model_json, bundle) = sample();
    let mj = model_with(&model_json, &[INS]);
    let three = records_at(&bundle, 3);
    let id = three[0].0.clone();
    let err = read("n1_flag", &mj, &with_zeta(&three, &id, 1, true), 3).unwrap_err();
    assert!(err.contains(&id) && err.contains("the engine flags the pole keys with master_constant"), "{err}");
    let err = read("n1_clear", &mj, &with_zeta(&three, &id, 1, false), 3).unwrap_err();
    assert!(err.contains(&id) && err.contains(&raw_refusal(1)), "{err}");
    // the bundle paths (order 1: the bundle the engine sets would have written), flag clear and raised
    let model = Model::builtin("sm_one_family").unwrap();
    let planted = bundle_with(&bundle, "0,1", |v| format!("{v}+({v})*symbolica::zeta(3)"), clean());
    for (path, got) in ["package_atoms", "laurent"].iter().zip(bundle_paths(&model, &model_json, &planted)) {
        let err = got.unwrap_err();
        assert!(err.contains(&raw_refusal(1)), "{path}: {err}");
    }
    let mut flagged = clean();
    flagged["master_constant"] = serde_json::json!(true);
    flagged["clean"] = serde_json::json!(false);
    let planted = bundle_with(&bundle, "0,1", |v| format!("{v}+({v})*symbolica::zeta(3)"), flagged);
    for (path, got) in ["package_atoms", "laurent"].iter().zip(bundle_paths(&model, &model_json, &planted)) {
        let err = got.unwrap_err();
        assert!(err.contains("engine checks not clean"), "{path}: {err}");
    }
}

/// The flag CLEARED and `zeta(3)` in a double pole: refused by THE raw rule naming `k = 2` on every reader; on the
/// bundle paths also with `clean: true` beside a raised flag (the keys are checked whatever the flags say).
#[test]
fn a_constant_in_a_double_pole_is_refused_whatever_the_flags_say() {
    let (model_json, bundle) = sample();
    let mj = model_with(&model_json, &[INS]);
    let three = records_at(&bundle, 3);
    let id = three[0].0.clone();
    let err = read("n2_clear", &mj, &with_zeta(&three, &id, 2, false), 3).unwrap_err();
    assert!(err.contains(&id) && err.contains(&raw_refusal(2)), "{err}");
    let model = Model::builtin("sm_one_family").unwrap();
    let mut contradicting = clean();
    contradicting["master_constant"] = serde_json::json!(true);
    for checks in [clean(), contradicting] {
        let planted = bundle_with(&bundle, "0,2", |v| format!("({v})*symbolica::zeta(3)"), checks.clone());
        for (path, got) in ["package_atoms", "laurent"].iter().zip(bundle_paths(&model, &model_json, &planted)) {
            let err = got.unwrap_err();
            assert!(err.contains(&raw_refusal(2)), "{path}, checks {checks}: {err}");
        }
    }
}

/// After the substitution. A coupling bound to the store symbol of `zeta3` (test-built) in a key whose raw text
/// carries no zeta: the raw check passes, the translated atom carries the constant, and THE raw rule refuses it at
/// its key after the translation (and again after the units, the same check). The spec's `(0, 2)` is outside a
/// one-loop graph's pole window, so the sample's simple pole `(0, 1)` carries it.
#[test]
fn a_constant_through_a_coupling_is_refused_at_its_key() {
    let z3 = feynkit_renorm::constants::by_name("zeta3").unwrap().store_symbol();
    let (model_json, bundle) = sample();
    let mj = model_with(&model_json, &[("GC_Z3", &z3.get_name().to_owned())]);
    let model = Model::builtin("sm_one_family").unwrap();
    let planted = bundle_with(&bundle, "0,1", |v| format!("({v})*UFO::{{}}::GC_Z3"), clean());
    for (path, got) in ["package_atoms", "laurent"].iter().zip(bundle_paths(&model, &mj, &planted)) {
        let err = got.unwrap_err();
        assert!(err.contains(&raw_refusal(1)), "{path}: {err}");
    }
}

/// The class translation runs the native check on every translated invariant. N6's coupling technique on N3's class
/// record (order 3, ghost number 1): couplings bound to `vakint::EulerGamma`, Symbolica's `zeta(5)`, Symbolica's
/// built-in `euler_gamma` and a float `0.5`, so that no raw function occurs in the invariant. Each is refused by name
/// at its key and invariant, alone at `(0, 1)` and beside the admitted `zeta(3)` channel at `(1, 1)`; the plain value
/// and N3's admitted `zeta(3)` read. In an earlier version `class_key_check` returned at once when no store symbol
/// was present, and otherwise split without the native check.
#[test]
fn a_foreign_constant_or_float_through_a_coupling_is_refused_at_the_class_key() {
    use feynkit_renorm::forest_keys::class_records::ClassRecordSource;
    use std::io::Read;
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/multiplet");
    let mut model = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(dir.join("sm1f_multiplet_exact_rank.json.gz")).unwrap())
        .read_to_string(&mut model)
        .unwrap();
    let model = model_with(
        &model,
        &[
            ("GC_EG", "vakint::EulerGamma"),
            ("GC_Z5", "symbolica::zeta(5)"),
            ("GC_SEG", "symbolica::euler_gamma"),
            ("GC_FL", "0.5"),
        ],
    );
    let fingerprint = feynkit_model::Model::from_json(&model).unwrap().fingerprint().to_string();
    let file_sha = feynkit_renorm::group_graphs::sha256_hex(model.as_bytes());
    let text = std::fs::read_to_string(dir.join("class_record_keyless_gh_G_gh_B_D_src_D_o1.json")).unwrap();
    let port = Model::builtin("sm_one_family").unwrap();
    let read = |r: u32, k: u32, terms: &[String]| {
        let mut doc: serde_json::Value = serde_json::from_str(&text).unwrap();
        doc["header"]["order"] = serde_json::json!(3);
        doc["header"]["model_fingerprint"] = serde_json::json!(fingerprint);
        doc["header"]["model_file_sha256"] = serde_json::json!(file_sha);
        doc["keys"] = serde_json::json!([{"r": r, "k": k, "by_invariant": [
            {"j": 0, "dimension_factor": {}, "value": terms.join("+"), "terms": terms.len()}]}]);
        let mut src = ClassRecordSource::new(&port, &model).unwrap();
        let class = src.add(&doc.to_string()).unwrap();
        let legs = standard_legs(port.fields(), &class).unwrap();
        src.class_atoms(&class, &legs).map(|_| ()).map_err(|e| e.to_string())
    };
    let base = "UFO::{}::g^6*𝜋^(-6)".to_owned();
    let with = |factor: &str| format!("{base}*{factor}");
    // the controls: the plain value at (0, 1); the admitted zeta(3) channel at (1, 1) (N3)
    assert!(read(0, 1, std::slice::from_ref(&base)).is_ok(), "{:?}", read(0, 1, std::slice::from_ref(&base)));
    assert!(read(1, 1, &[base.clone(), with("symbolica::zeta(3)")]).is_ok(), "N3's admitted zeta(3)");
    let foreign = "a foreign constant in a stored or translated value (refused)";
    let inexact = "an inexact (floating-point) coefficient (refused)";
    let couplings = [("GC_EG", foreign), ("GC_Z5", foreign), ("GC_SEG", foreign), ("GC_FL", inexact)];
    for (coupling, refusal) in couplings {
        let c = with(&format!("UFO::{{}}::{coupling}"));
        // (where, key, the terms)
        let cases = [
            ("alone", (0, 1), vec![base.clone(), c.clone()]),
            ("beside the admitted zeta(3) channel", (1, 1), vec![base.clone(), with("symbolica::zeta(3)"), c.clone()]),
        ];
        for (place, (r, k), terms) in cases {
            let err = read(r, k, &terms).unwrap_err();
            let at = format!("key ({r},{k}) j 0");
            assert!(err.contains(refusal) && err.contains(&at), "{coupling} {place}: {err}");
        }
    }
}

/// The order-3 class fixture, the keyless record of `gh_G gh_B D src_D` (`tests/fixtures/multiplet/`), tagged, with
/// `zeta(3)` planted in one key. The class has ghost number 1 (ghost +1, ghost +1, quark 0, BRST source of the quark
/// -1): THE class rule admits `zeta3` at `(1, 1)` only, so `(0, 1)`, `(0, 2)` and `(0, 3)` are refused
/// `NotAdmittedAtClassKey` by the class reader and `(1, 1)` is read, its channel `zeta3`.
#[test]
fn a_class_record_reads_a_constant_only_at_its_class_key() {
    use feynkit_renorm::forest_keys::class_records::ClassRecordSource;
    use std::io::Read;
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/multiplet");
    let mut model = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(dir.join("sm1f_multiplet_exact_rank.json.gz")).unwrap())
        .read_to_string(&mut model)
        .unwrap();
    let text = std::fs::read_to_string(dir.join("class_record_keyless_gh_G_gh_B_D_src_D_o1.json")).unwrap();
    let port = Model::builtin("sm_one_family").unwrap();
    let at = |r: u32, k: u32| {
        let mut doc: serde_json::Value = serde_json::from_str(&text).unwrap();
        doc["header"]["order"] = serde_json::json!(3);
        doc["keys"] = serde_json::json!([{"r": r, "k": k, "by_invariant": [
            {"j": 0, "dimension_factor": {}, "value": "UFO::{}::g^6*𝜋^(-6)+UFO::{}::g^6*𝜋^(-6)*symbolica::zeta(3)", "terms": 2}]}]);
        let mut src = ClassRecordSource::new(&port, &model).unwrap();
        let class = src.add(&doc.to_string()).unwrap();
        assert_eq!(feynkit_renorm::matching::ghost_number(&port, &class).unwrap(), 1, "{class:?}");
        let legs = standard_legs(port.fields(), &class).unwrap();
        src.class_atoms(&class, &legs).map_err(|e| e.to_string())
    };
    for (r, k) in [(0, 1), (0, 2), (0, 3)] {
        let err = at(r, k).unwrap_err();
        let want = format!("the constant zeta3 at the class key (r, k) = ({r}, {k}) of a tagged class of order 3, ghost number 1");
        assert!(err.contains(&want), "({r}, {k}): {err}");
    }
    let (order, atoms) = at(1, 1).unwrap();
    assert_eq!(order, 3);
    let channels = feynkit_renorm::constants::split_linear(&atoms[&(1, 1)]).unwrap();
    assert!(channels.contains_key("zeta3"), "{channels:?}");
}

/// A written model's internal parameter `P = feynkit_renorm::zeta3` and a coupling `GC = complexconjugate(P)`, which
/// the reader spells `CC__P`. The translator binds `CC__P` to `P`'s value (`ForestCouplings::from_model_json`); the
/// member check does too, so a member of ONE loop holding `GC` at `(0, 1)`, where zeta3 is not admitted at L = 1, is
/// refused at its own key; the same key of a three-loop member reads (zeta3 admitted at `(0, 1)`). The census names
/// `P` as a carrying parameter a coupling conjugates. Control: the same model with an exact parameter (`P = 1/3`): no
/// carrier, the key reads as written, the census is empty.
#[test]
fn fa_a_coupling_that_conjugates_a_carrying_parameter_carries_its_constant() {
    use feynkit_renorm::constants::{Ghost, Scheme};
    use feynkit_renorm::member_check::{ConstantCarriers, GraphRule, check_graph_key};
    let model = |p: &str| {
        serde_json::json!({
            "parameters": [{"name": "P", "nature": "internal", "expression": p}],
            "couplings": [{"name": "GC", "expression": "complexconjugate(P)", "orders": [], "value": null}],
        })
    };
    let rule = |loops: u32| move || -> Result<GraphRule, String> { Ok(GraphRule { scheme: Scheme::Tagged, ghost: Ghost::Zero, loops }) };
    let key = symbolica::atom::Atom::parse("UFO::ee^2*(1+UFO::GC)", "feynkit_renorm_forest", Default::default()).unwrap();
    let zeta = model("feynkit_renorm::zeta3");
    let carriers = ConstantCarriers::of_written_model(&zeta).unwrap();
    let e = check_graph_key(&key, rule(1), (0, 1), &carriers).unwrap_err();
    assert!(
        e.contains("the graph's own key (0, 1) before any sum: the constant zeta3 at the engine key (r, k) = (0, 1) of a tagged record, ghost number 0, L = 1"),
        "{e}"
    );
    check_graph_key(&key, rule(3), (0, 1), &carriers).expect("the same key of a three-loop member");
    let census = ConstantCarriers::census_of_written_model(&zeta).unwrap();
    assert_eq!(census.conjugated, std::collections::BTreeSet::from(["P".to_owned()]));
    assert!(census.native_only.is_empty(), "{:?}", census.native_only);
    // the control: an exact parameter
    let exact = model("1/3");
    let carriers = ConstantCarriers::of_written_model(&exact).unwrap();
    assert!(carriers.is_empty());
    check_graph_key(&key, rule(1), (0, 1), &carriers).expect("an exact coupling: the key reads as written");
    assert!(ConstantCarriers::census_of_written_model(&exact).unwrap().is_empty());
}

/// The shared function `member_check::check_used_carriers`, on three carriers of one model: `GC_X =
/// vakint::ForeignScalar` (a carrier only because `check_native` refuses the namespace `vakint`), `GC_Z` the store
/// `zeta3` and `GC_K` Symbolica's `zeta(3)` (the key spelling, which `check_native` alone refuses). A key using `GC_X`
/// is refused, naming the key and the carrier; keys using `GC_Z` or `GC_K` pass (the replacement is read after
/// `key_to_store`); a key using no carrier passes although `GC_X` is one (only the carriers a key uses are read).
/// Through `check_graph_key`: the `GC_X` key is refused even at L = 3, and the `GC_Z` key is admitted at L = 3 (zeta3
/// at `(0, 1)`, as `fa_`).
#[test]
fn the_native_check_reads_the_replacement_of_every_used_carrier() {
    use feynkit_renorm::constants::{ConstantError, Ghost, Scheme, check_native};
    use feynkit_renorm::member_check::{ConstantCarriers, GraphRule, check_graph_key, check_used_carriers};
    use symbolica::atom::Atom;
    let ufo = |text: &str| Atom::parse(text, "feynkit_renorm_ufo", Default::default()).unwrap();
    let forest = |text: &str| Atom::parse(text, "feynkit_renorm_forest", Default::default()).unwrap();
    let couplings =
        [("GC_X", "vakint::ForeignScalar"), ("GC_Z", "feynkit_renorm::zeta3"), ("GC_K", "symbolica::zeta(3)")]
            .map(|(name, text)| (name.to_owned(), ufo(text)));
    // the key spelling alone is refused by the native check: the replacement is read after key_to_store
    assert!(matches!(check_native(&couplings[2].1, "v"), Err(ConstantError::ForeignConstant(_))));
    let carriers = ConstantCarriers::of_expressions(Vec::<(String, Atom)>::new(), couplings);
    let names: std::collections::BTreeSet<&str> = carriers.names().collect();
    assert_eq!(names, std::collections::BTreeSet::from(["GC_K", "GC_X", "GC_Z"]), "all three are carriers");
    let key = |coupling: &str| forest(&format!("UFO::ee^2*(1+UFO::{coupling})"));
    let foreign = |e: &str| {
        e.contains("the graph's own key (0, 1) before any sum: the carrier GC_X: ")
            && e.contains("a foreign constant in a stored or translated value (refused)")
    };
    let e = check_used_carriers(&key("GC_X"), (0, 1), &carriers).unwrap_err();
    assert!(foreign(&e), "{e}");
    check_used_carriers(&key("GC_Z"), (0, 1), &carriers).expect("the store zeta3");
    check_used_carriers(&key("GC_K"), (0, 1), &carriers).expect("Symbolica's zeta(3), after key_to_store");
    let plain = forest("UFO::ee^2");
    check_used_carriers(&plain, (0, 1), &carriers).expect("a key using no carrier");
    let rule = |loops: u32| {
        move || -> Result<GraphRule, String> { Ok(GraphRule { scheme: Scheme::Tagged, ghost: Ghost::Zero, loops }) }
    };
    let e = check_graph_key(&key("GC_X"), rule(3), (0, 1), &carriers).unwrap_err();
    assert!(foreign(&e), "check_graph_key, L = 3: {e}");
    check_graph_key(&key("GC_Z"), rule(3), (0, 1), &carriers).expect("zeta3 at (0, 1) of a three-loop member");
}

/// The text of the FOREIGN refusal of the check (`ConstantError::ForeignConstant`).
const J2_FOREIGN: &str = "a foreign constant in a stored or translated value (refused)";

/// The kind of a refusal of the check, by its variant only (never its text, which quotes the value).
fn j2_error_kind(e: &feynkit_renorm::constants::ConstantError) -> &'static str {
    use feynkit_renorm::constants::ConstantError as E;
    match e {
        E::Undeclared(_) => "Undeclared",
        E::InexactCoefficient(_) => "InexactCoefficient",
        E::ForeignConstant(_) => "ForeignConstant",
        E::UnknownStoreScalar(_) => "UnknownStoreScalar",
        _ => "another ConstantError",
    }
}

/// the stripped names of the variables a key uses, as `ConstantCarriers::substitute` and
/// `member_check::check_used_carriers` match a carrier.
fn j2_used_names(key: &symbolica::atom::Atom) -> std::collections::BTreeSet<String> {
    use symbolica::atom::{AtomCore, AtomView};
    let mut out = std::collections::BTreeSet::new();
    key.visitor(&mut |view| {
        if let AtomView::Var(v) = view {
            out.insert(v.get_symbol().get_stripped_name().to_owned());
        }
        true
    });
    out
}

/// one carrier of one reading of a model, by NAME: its kind, the number of keys that use it, and the check's
/// verdict on its actual replacement (`None`: admitted; else the refusal's kind).
#[derive(Debug, PartialEq, Eq)]
struct J2Row {
    name: String,
    kind: &'static str,
    used_keys: usize,
    refused: Option<&'static str>,
}

/// Every carrier of `carriers` (whatever made it one, the conjugate aliases included) with its kind (from the model's
/// `parameters` and `couplings` names), its actual use (the keys `keys`, each the stripped names it uses), and the
/// check of its ACTUAL replacement through `member_check::check_used_carriers` (`key_to_store`, then `check_native`)
/// on a key holding the carrier alone. The refusal's kind is read from the same two typed calls; the two readings must
/// agree.
fn j2_rows(
    carriers: &feynkit_renorm::member_check::ConstantCarriers,
    parameters: &std::collections::BTreeSet<String>,
    couplings: &std::collections::BTreeSet<String>,
    keys: &[std::collections::BTreeSet<String>],
) -> Vec<J2Row> {
    use feynkit_renorm::constants::{check_native, key_to_store};
    use feynkit_renorm::member_check::check_used_carriers;
    carriers
        .names()
        .map(|name| {
            let kind = if couplings.contains(name) {
                "coupling"
            } else if parameters.contains(name) {
                "parameter"
            } else if name.strip_prefix("CC__").is_some_and(|p| parameters.contains(p)) {
                "conjugate alias of a parameter"
            } else {
                "carrier of no listed name"
            };
            // the carrier's ACTUAL replacement: the substitution of a key that holds it alone (mixed bindings included)
            let key = symbolica::atom::Atom::var(symbolica::symbol!(format!("UFO::{name}")));
            let replacement = carriers.substitute(&key);
            let typed = match key_to_store(&replacement) {
                Err(e) => Some(j2_error_kind(&e)),
                Ok(store) => check_native(&store, "the J2 census").err().map(|e| j2_error_kind(&e)),
            };
            // THE verdict: the check of that replacement (its text quotes the value: never printed here)
            let verdict = check_used_carriers(&key, (0, 0), carriers);
            assert_eq!(verdict.is_err(), typed.is_some(), "the check and its typed reading disagree on {name}");
            J2Row {
                name: name.to_owned(),
                kind,
                used_keys: keys.iter().filter(|k| k.contains(name)).count(),
                refused: typed,
            }
        })
        .collect()
}

/// the planted written model: ONE mixed carrier `GC_M = zeta(3) + vakint::ForeignScalar` (Symbolica's `zeta(3)`)
/// and the legal `zeta3` control `GC_Z = zeta(3)`, with a member key using each at (0, 1). SETUP: the model loads,
/// both are carriers, and `GC_M` holds both terms.
fn j2_planted() -> (feynkit_renorm::member_check::ConstantCarriers, symbolica::atom::Atom, symbolica::atom::Atom) {
    use feynkit_renorm::member_check::ConstantCarriers;
    use symbolica::atom::{Atom, AtomCore, AtomView};
    let doc = serde_json::json!({
        "parameters": [],
        "couplings": [
            {"name": "GC_M", "expression": "symbolica::zeta(3) + vakint::ForeignScalar", "orders": [], "value": null},
            {"name": "GC_Z", "expression": "symbolica::zeta(3)", "orders": [], "value": null},
        ],
    });
    let carriers = ConstantCarriers::of_written_model(&doc).expect("SETUP: the planted model loads");
    let names: std::collections::BTreeSet<&str> = carriers.names().collect();
    assert_eq!(names, std::collections::BTreeSet::from(["GC_M", "GC_Z"]), "SETUP: GC_M and GC_Z are carriers");
    let forest = |t: &str| Atom::parse(t, "feynkit_renorm_forest", Default::default()).expect("SETUP: a planted key");
    let m = carriers.substitute(&forest("UFO::GC_M"));
    let (mut zeta, mut foreign) = (false, false);
    m.visitor(&mut |view| {
        match view {
            AtomView::Fun(f) if f.get_symbol() == symbolica::transcendental::zeta() => zeta = true,
            AtomView::Var(v) if v.get_symbol().get_namespace() == "vakint" => foreign = true,
            _ => {}
        }
        true
    });
    assert!(zeta && foreign, "SETUP: GC_M does not load with both terms (Symbolica's zeta(3) and the foreign scalar)");
    (carriers, forest("UFO::ee^2*(1+UFO::GC_M)"), forest("UFO::ee^2*(1+UFO::GC_Z)"))
}

/// ONE planted USED mixed carrier `GC_M = zeta(3) + vakint::ForeignScalar` read by a member key at L = 3, an order that
/// permits `zeta3`, beside the legal `zeta3` control `GC_Z` at the same order and coordinate (0, 1). The FOREIGN
/// refusal is required, naming the carrier `GC_M` (`ForeignConstant`); its admission, or a refusal for another cause,
/// is a FAIL. The control is admitted. The census reads `GC_M` as used and refused `ForeignConstant` and `GC_Z` as used
/// and admitted. A setup failure is labelled SETUP (`j2_planted`), never a pass or a fail of the property.
#[test]
fn j2_a_planted_used_mixed_carrier_is_refused_foreign_at_l3() {
    use feynkit_renorm::constants::{ConstantError, Ghost, Scheme, check_native, key_to_store};
    use feynkit_renorm::member_check::{GraphRule, check_graph_key};
    let (carriers, key_m, key_z) = j2_planted();
    let rule =
        || -> Result<GraphRule, String> { Ok(GraphRule { scheme: Scheme::Tagged, ghost: Ghost::Zero, loops: 3 }) };
    check_graph_key(&key_z, rule, (0, 1), &carriers)
        .expect("FAIL: the legal zeta3 control GC_Z refused at L = 3, (0, 1)");
    let e = match check_graph_key(&key_m, rule, (0, 1), &carriers) {
        Ok(()) => panic!("FAIL: the planted mixed carrier GC_M was ADMITTED at L = 3, (0, 1)"),
        Err(e) => e,
    };
    assert!(
        e.starts_with("the graph's own key (0, 1) before any sum: the carrier GC_M: ") && e.ends_with(J2_FOREIGN),
        "FAIL: GC_M refused for another cause: {e}"
    );
    // the typed reading of the same check: key_to_store admits (zeta(3) is declared), check_native refuses FOREIGN
    let replacement = carriers.substitute(&symbolica::atom::Atom::var(symbolica::symbol!("UFO::GC_M")));
    let store = key_to_store(&replacement).expect("FAIL: GC_M's replacement refused before the native check");
    assert!(
        matches!(check_native(&store, "GC_M"), Err(ConstantError::ForeignConstant(_))),
        "FAIL: GC_M's replacement not refused ForeignConstant by the native check"
    );
    let census = j2_rows(
        &carriers,
        &std::collections::BTreeSet::new(),
        &std::collections::BTreeSet::from(["GC_M".to_owned(), "GC_Z".to_owned()]),
        &[j2_used_names(&key_m), j2_used_names(&key_z)],
    );
    let expected = [("GC_M", Some("ForeignConstant")), ("GC_Z", None)].map(|(n, r)| J2Row {
        name: n.to_owned(),
        kind: "coupling",
        used_keys: 1,
        refused: r,
    });
    assert_eq!(census, expected, "FAIL: the census does not read the planted carrier as used and refused");
}

