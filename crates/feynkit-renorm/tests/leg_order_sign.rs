//! The sign of a class read in its records' leg order: the engine writes a
//! class's keys with the fermion legs in the generator's order, the port's
//! vertex function orders the Grassmann-odd fields by leg position; a leg order
//! that exchanges odd legs against the model's multiplies the data by the
//! parity of that exchange (`forest_keys::grassmann_sign`), applied by the
//! record source (`RecordSource::set_leg_order_sign`, set by
//! `EngineSets::source` from the completeness leg map). Without it the Yukawa
//! pair `L Ebar Hdag` + `E H Lbar` read anti-hermitian data (a real fit has no
//! rational solution).

//!
//! The general rule: the sign is the signature of the leg permutation
//! restricted to the Grassmann-odd legs, odd read from the model's statistics
//! of the field (`forest_keys::leg_order_sign`, the one function the reader
//! uses).

mod matching_support;
mod order1_support;

use std::collections::BTreeMap;

use feynkit_renorm::{
    engine_sets::leg_map,
    exact::PrimeField,
    forest_keys::{RecordSource, grassmann_sign, leg_order_sign},
    functional::standard_legs,
    laurent_data::LaurentData,
    matching::{ClassData, OrderContext},
    spec::Model,
    summed_labels::merge_terms,
};
use matching_support::json;
use order1_support::*;
use symbolica::atom::AtomCore;

fn c(s: &str) -> Vec<String> {
    s.split_whitespace().map(str::to_owned).collect()
}

/// The sign of the records' order `record` against the model's class
/// `stated`, through the reader's one function.
fn sign(model: &Model, record: &str, stated: &str) -> i64 {
    let (r, s) = (c(record), c(stated));
    let map = leg_map(&r, &s).unwrap();
    leg_order_sign(model, &r, &map).unwrap()
}

/// The sign on the classes of a leg map: a Yukawa class
/// with its antifermion moved past a fermion is odd; a source class (the
/// BRST source of a fermion is even) and the identity are even.
#[test]
fn the_sign_of_a_leg_order_is_the_parity_of_its_odd_legs() {
    let model = Model::builtin("sm_one_family").unwrap();
    assert_eq!(sign(&model, "E H Lbar", "Lbar E H"), -1);
    assert_eq!(sign(&model, "D H Qbar", "Qbar D H"), -1);
    assert_eq!(sign(&model, "L Ebar Hdag", "L Ebar Hdag"), 1);
    assert_eq!(sign(&model, "gh_G src_Dbar Dbar", "gh_G Dbar src_Dbar"), 1);
    assert_eq!(sign(&model, "gh_W src_Hdag Hdag", "gh_W Hdag src_Hdag"), 1);
    // two odd legs and a ghost: a cyclic order of three odd legs is even, a transposition odd
    assert_eq!(grassmann_sign(&[1, 2, 0], &[true, true, true]), 1);
    assert_eq!(grassmann_sign(&[1, 0, 2], &[true, true, true]), -1);
    assert_eq!(grassmann_sign(&[1, 0, 2], &[true, false, true]), 1);
}

/// The record source multiplies every key of a class with an odd leg order
/// by -1 (here on the frozen `G Q Qbar` records) and leaves the other
/// classes alone.
#[test]
fn the_record_source_applies_the_sign_to_every_key_of_the_class() {
    let model = Model::builtin("sm_one_family").unwrap();
    let doc = json("forest_records/records_sample.json.gz");
    let model_json = doc["model_json"].as_str().unwrap().to_owned();
    let bundle: BTreeMap<String, BTreeMap<String, String>> = doc["classes"]
        .as_object()
        .unwrap()
        .iter()
        .filter(|(k, _)| k.as_str() == "G_Q_Qbar" || k.as_str() == "B_B")
        .map(|(k, files)| {
            (
                k.clone(),
                files
                    .as_object()
                    .unwrap()
                    .iter()
                    .map(|(f, t)| (f.clone(), t.as_str().unwrap().to_owned()))
                    .collect(),
            )
        })
        .collect();
    let gqq = c("G Q Qbar");
    let bb = c("B B");
    let atoms = |src: &RecordSource, class: &[String]| {
        let legs = standard_legs(model.fields(), class).unwrap();
        src.package_atoms(class, &legs).unwrap()
    };
    let plain = RecordSource::from_bundle(&model, &model_json, bundle.clone()).unwrap();
    let mut signed = RecordSource::from_bundle(&model, &model_json, bundle).unwrap();
    signed.set_leg_order_sign(&gqq, -1);
    assert_eq!(signed.leg_order_signs().get(&gqq), Some(&-1));
    let (a, b) = (atoms(&plain, &gqq), atoms(&signed, &gqq));
    assert!(!a.is_empty() && a.len() == b.len());
    for (x, y) in a.iter().zip(&b) {
        assert_eq!((x.0, x.1), (y.0, y.1));
        assert!(merge_terms(&(&x.2 + &y.2).expand()).is_zero(), "{:?}", x.1);
        assert!(!merge_terms(&x.2.expand()).is_zero());
    }
    let (a, b) = (atoms(&plain, &bb), atoms(&signed, &bb));
    for (x, y) in a.iter().zip(&b) {
        assert!(merge_terms(&(&x.2 - &y.2).expand()).is_zero());
    }
}

/// The general rule's default cases (condition (2)): the three Yukawa pairs (the class of each pair
/// stated in another order than the model's carries the sign, its partner in the model's order
/// none); two ghost legs in swapped order (odd); a fermion and its even BRST source swapped (no
/// sign); a three-cycle of odd legs (no sign). Odd is the model's statistics, not the name: the
/// source of the boson `G` is odd (a ghost and it exchanged: -1), the source of the fermion `Dbar`
/// even.
#[test]
fn the_general_rule_reads_the_parity_from_the_model() {
    let model = Model::builtin("sm_one_family").unwrap();
    let odd = |f: &str| model.fields().get(f).unwrap().odd;
    assert!(odd("Q") && odd("gh_G") && odd("agh_G") && odd("src_G"));
    assert!(!odd("src_Dbar") && !odd("src_gh_G") && !odd("H") && !odd("G"));
    // the three Yukawa pairs (records' order, the model's order)
    for (rec, model_order, want) in [
        ("E H Lbar", "Lbar E H", -1),
        ("L Ebar Hdag", "L Ebar Hdag", 1),
        ("D H Qbar", "Qbar D H", -1),
        ("Q Dbar Hdag", "Q Dbar Hdag", 1),
        ("U Qbar Hdag", "Qbar U Hdag", -1),
        ("Q H Ubar", "Q Ubar H", 1),
    ] {
        assert_eq!(
            sign(&model, rec, model_order),
            want,
            "{rec} / {model_order}"
        );
    }
    // two ghost legs in swapped order
    assert_eq!(sign(&model, "G agh_G gh_G", "G gh_G agh_G"), -1);
    // a ghost and the (odd) source of a boson swapped
    assert_eq!(sign(&model, "src_G gh_G G", "G gh_G src_G"), -1);
    // a fermion and its even source swapped: no sign
    assert_eq!(sign(&model, "gh_G src_Dbar Dbar", "gh_G Dbar src_Dbar"), 1);
    assert_eq!(sign(&model, "gh_W src_Qbar Qbar", "gh_W Qbar src_Qbar"), 1);
    // a three-cycle of odd legs: even
    assert_eq!(sign(&model, "Q Qbar gh_G", "gh_G Q Qbar"), 1);
    assert_eq!(
        leg_order_sign(&model, &c("Q Qbar gh_G"), &[1, 2, 0]).unwrap(),
        1
    );
    // the one function refuses what is not a leg permutation, and a field the model does not know
    for map in [&[0usize, 0, 1][..], &[0, 1][..], &[0, 1, 3][..]] {
        assert!(
            leg_order_sign(&model, &c("Q Qbar gh_G"), map).is_err(),
            "{map:?}"
        );
    }
    let e = leg_order_sign(&model, &c("Q Qbar Xbar"), &[0, 1, 2])
        .unwrap_err()
        .to_string();
    assert!(e.contains("Xbar"), "{e}");
}

/// The order-1 basis context (as `order_one_end_to_end`).
fn context(model: &Model) -> OrderContext<'_> {
    let q = matching_support::oracle_basis(model, "bases/sm_one_family_counterterm_Q.json.gz");
    OrderContext::new(model, 1, q, None, None).unwrap()
}

/// The records of `from` with their legs restated in the order `perm`
/// (record leg `j` becomes leg `perm[j]`): `class`, `fields`, `particles`,
/// the `legs` entries (their `leg`, listed in the new order) and the graph
/// list, under the class directory of the new order.
fn permuted(
    bundle: &BTreeMap<String, BTreeMap<String, String>>,
    from: &str,
    perm: &[usize],
) -> (String, BTreeMap<String, String>) {
    let re = |a: &serde_json::Value| -> serde_json::Value {
        let a = a.as_array().unwrap();
        let mut out = vec![serde_json::Value::Null; a.len()];
        for (j, x) in a.iter().enumerate() {
            out[perm[j]] = x.clone();
        }
        serde_json::Value::Array(out)
    };
    let mut name = String::new();
    let files = bundle[from]
        .iter()
        .map(|(f, t)| {
            let mut v: serde_json::Value = serde_json::from_str(t).unwrap();
            let fields = re(&v["fields"]);
            let class = fields
                .as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_str().unwrap().to_owned())
                .collect::<Vec<_>>();
            name = class.join("_");
            v["fields"] = fields;
            v["class"] = serde_json::json!(class.join(" "));
            if let Some(graphs) = v["graphs"].as_array_mut() {
                for g in graphs {
                    g["particles"] = re(&g["particles"]);
                }
            }
            if v.get("particles").is_some() {
                v["particles"] = re(&v["particles"]);
            }
            if let Some(legs) = v["legs"].as_array() {
                let mut legs = legs.clone();
                for l in &mut legs {
                    let j = l["leg"].as_u64().unwrap() as usize;
                    l["leg"] = serde_json::json!(perm[j]);
                }
                legs.sort_by_key(|l| l["leg"].as_u64().unwrap());
                v["legs"] = serde_json::Value::Array(legs);
            }
            (f.clone(), v.to_string())
        })
        .collect();
    (name, files)
}

/// The self-consistency of the rule on ORDER-1 data (condition (3)): the
/// frozen one-loop records of `G Q Qbar` (two odd legs) restated with their
/// legs in the order `Qbar G Q` (a three-cycle of the legs that exchanges the
/// two odd ones: sign -1). Read through the one function, the reader returns
/// the verified value: the vertex function of the verified one-loop
/// counterterm `C` (the frozen order data of the gate) on `Qbar G Q`, on the
/// golden configurations of `G Q Qbar` restated in that order. Without the
/// sign it returns minus that (the control); the unpermuted records give the
/// golden values.
#[test]
fn order1_records_with_their_legs_permuted_read_the_verified_value() {
    let model = Model::builtin("sm_one_family").unwrap();
    let ctx = context(&model);
    let doc = json("forest_records/records_sample.json.gz");
    let model_json = doc["model_json"].as_str().unwrap().to_owned();
    let bundle: BTreeMap<String, BTreeMap<String, String>> = doc["classes"]
        .as_object()
        .unwrap()
        .iter()
        .filter(|(k, _)| k.as_str() == "G_Q_Qbar")
        .map(|(k, files)| {
            (
                k.clone(),
                files
                    .as_object()
                    .unwrap()
                    .iter()
                    .map(|(f, t)| (f.clone(), t.as_str().unwrap().to_owned()))
                    .collect(),
            )
        })
        .collect();
    let (cmat, x) = matching_support::order_data(&model, "golden/sm_one_family_order_data.json.gz");
    let frozen = FrozenBackend {
        model: &model,
        space: &ctx.space,
        pole0: Some(cmat.clone()),
        pole1: Some(matching_support::bd(&model, &cmat)),
        breaking: Some(x),
    };
    let gqq = c("G Q Qbar");
    // G -> 1, Q -> 2, Qbar -> 0
    let perm = [1usize, 2, 0];
    let (pname, pfiles) = permuted(&bundle, "G_Q_Qbar", &perm);
    assert_eq!(pname, "Qbar_G_Q");
    let pclass = c("Qbar G Q");
    let map = leg_map(&pclass, &gqq).unwrap();
    assert_eq!(map, vec![2, 0, 1]);
    let pbundle = BTreeMap::from([(pname, pfiles)]);
    let plain = RecordSource::from_bundle(&model, &model_json, bundle).unwrap();
    let mut signed = RecordSource::from_bundle(&model, &model_json, pbundle.clone()).unwrap();
    assert_eq!(signed.set_leg_order(&pclass, &map).unwrap(), -1);
    let unsigned = RecordSource::from_bundle(&model, &model_json, pbundle).unwrap();
    let field = PrimeField::standard();
    let p = field.p();
    let (cases, couplings) = golden_cases();
    let mut fps = BTreeMap::new();
    let mut checked = 0;
    for case in cases.iter().filter(|k| k.fields == gqq) {
        let fp = fps
            .entry(case.dimension)
            .or_insert_with(|| golden_fingerprinter(&ctx, &field, case.dimension, &couplings));
        let readout = case.quantity.readout();
        let at = |src: &dyn feynkit_renorm::laurent_data::LaurentSource,
                  class: &[String],
                  smp: &feynkit_renorm::fingerprint::Samples| {
            LaurentData::new(src, 1, &ctx.space)
                .unwrap()
                .values(&readout, class, fp, smp)
                .unwrap()[0]
        };
        // the unpermuted records: the golden value
        let (smp, want) = golden_sample(fp, case);
        assert_eq!(at(&plain, &gqq, &smp), want, "case {}", case.index);
        // the configuration restated in the order Qbar G Q
        let mut pc = case.clone();
        pc.fields = pclass.clone();
        for k in ["momenta", "polarisations"] {
            let a = case.raw[k].as_array().unwrap();
            let mut out = vec![serde_json::Value::Null; a.len()];
            for (j, v) in a.iter().enumerate() {
                out[perm[j]] = v.clone();
            }
            pc.raw[k] = serde_json::Value::Array(out);
        }
        let (psmp, _) = golden_sample(fp, &pc);
        let verified = at(&frozen, &pclass, &psmp);
        assert_ne!(verified, 0, "case {}", case.index);
        assert_eq!(at(&signed, &pclass, &psmp), verified, "case {}", case.index);
        assert_eq!(
            at(&unsigned, &pclass, &psmp),
            (p - verified) % p,
            "case {}: the control (no sign) must read minus the verified value",
            case.index
        );
        checked += 1;
    }
    assert!(checked >= 2, "{checked}");
}
