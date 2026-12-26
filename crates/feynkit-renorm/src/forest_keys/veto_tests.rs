//! The summary `clean` of a bundle record never overrides a raised engine veto. Both bundle paths, the text
//! objects ([`RecordSource::package_atoms`]) and the class data ([`LaurentSource::laurent`]), read the frozen
//! one-loop records of `B B` (`tests/fixtures/forest_records/records_sample.json.gz`) with one record's engine
//! checks replaced. The keys are otherwise valid: the sample's rational keys (order 1), or a key THE raw rule
//! admits (the record taken to three loops with `zeta(3)` in its simple pole: tagged, ghost number 0, L = 3, `(0,
//! 1)`), read through the admitted bundle of the engine sets. In an earlier version `clean: true` returned at
//! once, so every contradictory veto passed.

use std::{collections::BTreeMap, io::Read};

use crate::{
    exact::PrimeField, fingerprint::Fingerprinter, forest_keys::RecordSource, functional::standard_legs,
    laurent_data::LaurentSource, spec::Model,
};

type Bundle = BTreeMap<String, BTreeMap<String, String>>;

const CLASS: &str = "B_B";
/// A bundle record of the sample.
const PLANTED: &str = "00002.json";

fn sample() -> (String, Bundle) {
    let raw = std::fs::read(
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/forest_records/records_sample.json.gz"),
    )
    .expect("fixture");
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice()).read_to_string(&mut text).expect("gzip");
    let doc: serde_json::Value = serde_json::from_str(&text).expect("json");
    let model = doc["model_json"].as_str().expect("model json").to_owned();
    let files = doc["classes"][CLASS]
        .as_object()
        .expect("class")
        .iter()
        .map(|(f, t)| (f.clone(), t.as_str().expect("record text").to_owned()))
        .collect();
    (model, BTreeMap::from([(CLASS.to_owned(), files)]))
}

/// The four engine flags with `raised` true and the summary `clean`; `missing` left out.
fn checks(raised: &[&str], clean: bool, missing: Option<&str>) -> serde_json::Value {
    let mut c = serde_json::Map::new();
    for f in crate::engine_sets::CHECK_FLAGS {
        if Some(f) != missing {
            c.insert(f.to_owned(), serde_json::json!(raised.contains(&f)));
        }
    }
    c.insert("clean".to_owned(), serde_json::json!(clean));
    c.insert("canonical_fallbacks".to_owned(), serde_json::json!(0));
    serde_json::Value::Object(c)
}

/// The bundle with the record `PLANTED`'s engine checks `checks`; `three_loops`: the record taken to L = 3 with
/// `zeta(3)` in its simple pole (admitted there by THE raw rule).
fn planted(bundle: &Bundle, three_loops: bool, checks: serde_json::Value) -> Bundle {
    let mut rec: serde_json::Value = serde_json::from_str(&bundle[CLASS][PLANTED]).expect("record");
    if three_loops {
        let v = rec["keys"]["0,1"].as_str().expect("simple pole").to_owned();
        rec["keys"]["0,1"] = serde_json::json!(format!("{v}+({v})*symbolica::zeta(3)"));
        rec["loops"] = serde_json::json!(3);
        rec["order"] = serde_json::json!(3);
    }
    rec["engine_checks"] = checks;
    let mut out = bundle.clone();
    out.get_mut(CLASS).expect("class").insert(PLANTED.to_owned(), rec.to_string());
    out
}

/// The two bundle paths on `bundle` (`admitted`: the engine sets' admitted bundle, order `>= 2` read).
fn paths(model: &Model, model_json: &str, bundle: Bundle, admitted: bool) -> [Result<(), String>; 2] {
    let class: Vec<String> = vec!["B".into(), "B".into()];
    let legs = standard_legs(model.fields(), &class).expect("legs");
    let src = if admitted {
        RecordSource::from_admitted_bundle(model, model_json, bundle)
    } else {
        RecordSource::from_bundle(model, model_json, bundle)
    };
    let src = match src {
        Ok(s) => s,
        Err(e) => return [Err(e.to_string()), Err(e.to_string())],
    };
    let atoms = src.package_atoms(&class, &legs).map(|_| ()).map_err(|e| e.to_string());
    let names: Vec<String> = model.parameter_dimensions().iter().map(|(n, _)| n.clone()).collect();
    let fp = Fingerprinter::new(model, PrimeField::standard(), 6).expect("fingerprinter");
    let samples = fp.samples(&class, 2, 19).expect("samples");
    let data = src.laurent(&class, &fp, &names, &samples).map(|_| ()).map_err(|e| e.to_string());
    [atoms, data]
}

#[test]
fn a_summary_never_overrides_a_raised_engine_veto() {
    let (model_json, bundle) = sample();
    let model = Model::builtin("sm_one_family").expect("model");
    let contradicts = |raised: &str| format!("the summary contradicts the flags (clean = true, raised: [{raised}])");
    // (case, three loops, checks, the refusal; None: read)
    let mut cases: Vec<(String, bool, serde_json::Value, Option<String>)> =
        vec![("consistent clean".into(), false, checks(&[], true, None), None)];
    for three_loops in [false, true] {
        for f in crate::engine_sets::CHECK_FLAGS {
            cases.push((format!("{f} beside clean"), three_loops, checks(&[f], true, None), Some(contradicts(f))));
        }
        cases.push((
            "auxiliary_mass and logarithm beside clean".into(),
            three_loops,
            checks(&["auxiliary_mass", "logarithm"], true, None),
            Some(contradicts("auxiliary_mass, logarithm")),
        ));
        cases.push((
            "clean false, nothing raised".into(),
            three_loops,
            checks(&[], false, None),
            Some("the summary contradicts the flags (clean = false, raised: [])".into()),
        ));
        cases.push((
            "master_constant missing".into(),
            three_loops,
            checks(&[], true, Some("master_constant")),
            Some("the flag master_constant is null, not a boolean".into()),
        ));
        cases.push((
            "C9 with master_constant beside it".into(),
            three_loops,
            checks(&["auxiliary_mass", "master_constant"], false, None),
            Some("engine checks not clean (raised: auxiliary_mass, master_constant)".into()),
        ));
    }
    for (case, three_loops, c, want) in cases {
        let got = paths(&model, &model_json, planted(&bundle, three_loops, c), three_loops);
        for (path, got) in ["package_atoms", "laurent"].iter().zip(got) {
            match &want {
                None => assert!(got.is_ok(), "{case}, {path}: {got:?}"),
                Some(w) => {
                    let err = got.expect_err(&format!("{case} (L = {}), {path}: read", if three_loops { 3 } else { 1 }));
                    assert!(err.contains(w), "{case}, {path}: {err}");
                }
            }
        }
    }
}
