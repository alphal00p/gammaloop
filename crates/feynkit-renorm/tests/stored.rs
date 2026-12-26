//! The engine against the frozen Python oracle on the oracle's own explicit
//! samples: every coefficient of the two frozen stores (`sm_one_family`,
//! `sm`) on every class it has, the antighost and auxiliary classes included,
//! in `D = 4, 6, 8, 10` (`sm`: `4, 6`), and the functionals that exercise the
//! paths of an evaluator no basis element reaches (closed traces with and
//! without `gamma5`, `dsym`, a conjugate scalar, squared tensors, a Lorentz
//! `delta`). The values come from `tests/fixtures/functionals/*` and
//! `tests/fixtures/evaluator/paths.json.gz` (provenance in
//! `tests/fixtures/provenance.json`); the functionals are read from the
//! oracle's canonical strings.

mod engine_support;

use std::collections::BTreeMap;

use engine_support::{OracleSamples, json, model};
use feynkit_renorm::{
    fingerprint::Fingerprinter,
    functional::{Density, LocalFunctional},
};
use serde_json::Value;

/// `(entry, key) -> canonical string` of a frozen store.
fn store_texts(name: &str) -> BTreeMap<(String, i64), String> {
    let store = json(name);
    let mut out = BTreeMap::new();
    for entry in store["entries"].as_array().expect("entries") {
        for (key, text) in entry["laurent"].as_object().expect("laurent") {
            out.insert(
                (
                    entry["name"].as_str().expect("name").to_owned(),
                    key.parse::<i64>().expect("a power of eps"),
                ),
                text.as_str().expect("text").to_owned(),
            );
        }
    }
    out
}

/// Compares the values of `functional` with the exported record; returns
/// `(compared, non-zero)`.
fn compare(
    record: &Value,
    functional: &LocalFunctional,
    samples: &OracleSamples,
    fps: &BTreeMap<usize, Fingerprinter>,
    what: &str,
) -> (usize, usize) {
    let mut counts = (0, 0);
    let values = record["values"].as_object().expect("values").iter();
    let antighost = record["antighost_values"].as_object().into_iter().flatten();
    for (class, by_dimension) in values.chain(antighost) {
        for (dimension, expected) in by_dimension.as_object().expect("dimensions") {
            let dimension: usize = dimension.parse().expect("dimension");
            let space = &samples.spaces[&dimension];
            let fp = &fps[&dimension];
            let smp = space.samples(fp, fp.model(), class);
            let got = fp
                .functional(functional, &smp)
                .unwrap_or_else(|e| panic!("{what} {class} D = {dimension}: {e}"));
            let expected: Vec<u64> = expected
                .as_array()
                .expect("values")
                .iter()
                .map(|x| x.as_u64().expect("value"))
                .collect();
            assert_eq!(got, expected, "{what}: class {class}, D = {dimension}");
            counts.0 += got.len();
            counts.1 += got.iter().filter(|&&x| x != 0).count();
        }
    }
    counts
}

fn check_store(store: &str, expected_records: usize) {
    let document = json(&format!("functionals/{store}.json.gz"));
    let texts = store_texts(document["store"].as_str().expect("store"));
    let name = document["model"].as_str().expect("model");
    let m = model(name);
    let samples = OracleSamples::load(name);
    let fps: BTreeMap<usize, Fingerprinter> = samples
        .spaces
        .iter()
        .map(|(d, space)| (*d, space.fingerprinter(&m)))
        .collect();
    let records = document["coefficients"].as_array().expect("coefficients");
    assert_eq!(
        records.len(),
        texts.len(),
        "{store}: every coefficient has a record"
    );
    assert_eq!(records.len(), expected_records);
    let (mut compared, mut nonzero, mut unphysical) = (0, 0, 0);
    for record in records {
        let entry = record["entry"].as_str().expect("entry");
        let key = record["key"][1].as_i64().expect("key");
        let text = &texts[&(entry.to_owned(), key)];
        let functional = LocalFunctional::from_oracle(m.fields(), text)
            .unwrap_or_else(|e| panic!("{store} {entry}: {e}"));
        let (c, n) = compare(
            record,
            &functional,
            &samples,
            &fps,
            &format!("{store} {entry} {key}"),
        );
        compared += c;
        nonzero += n;
        // every class of the record was compared, the antighost and auxiliary ones included
        let classes = record["classes"].as_array().expect("classes");
        let have = record["values"].as_object().map_or(0, |v| v.len())
            + record["antighost_values"]
                .as_object()
                .map_or(0, |v| v.len());
        assert_eq!(
            have,
            classes.len(),
            "{store} {entry}: classes without values"
        );
        unphysical += classes
            .iter()
            .filter(|c| {
                c.as_array().expect("class").iter().any(|l| {
                    l.as_str()
                        .is_some_and(|l| l.starts_with("agh_") || l.starts_with("b_"))
                })
            })
            .count();
    }
    println!(
        "{store}: {compared} values compared, {nonzero} non-zero, {unphysical} antighost or auxiliary classes"
    );
    assert!(nonzero > compared / 2, "{store}: too few non-zero values");
    assert!(unphysical > 0, "{store}: no antighost or auxiliary class");
}

#[test]
fn one_family_store_equals_the_oracle_in_every_dimension() {
    check_store("sm_one_family_store", 6);
}

#[test]
fn three_family_store_equals_the_oracle() {
    check_store("sm_store", 6);
}

#[test]
fn evaluator_paths_equal_the_oracle() {
    let document = json("evaluator/paths.json.gz");
    let name = document["model"].as_str().expect("model");
    let m = model(name);
    let samples = OracleSamples::load(name);
    let fps: BTreeMap<usize, Fingerprinter> = samples
        .spaces
        .iter()
        .map(|(d, space)| (*d, space.fingerprinter(&m)))
        .collect();
    let mut seen = Vec::new();
    for case in document["functionals"].as_array().expect("functionals") {
        let what = case["name"].as_str().expect("name");
        let functional =
            LocalFunctional::from_oracle(m.fields(), case["density"].as_str().expect("density"))
                .unwrap_or_else(|e| panic!("{what}: {e}"));
        if what == "delta_lorentz" {
            // the oracle evaluates a delta of two Lorentz labels as the unit matrix on contravariant
            // components (not covariant); this engine evaluates it as the identity map delta^mu_nu,
            // i.e. as g^{mu nu} in the all-upper convention: compare with the same density written with g
            let with_g = LocalFunctional::from_oracle(
                m.fields(),
                &case["density"].as_str().expect("density").replace(
                    "hepkit_renorm::{symmetric,real}::delta(",
                    "hepkit_renorm::{symmetric,real}::g(",
                ),
            )
            .expect("the density with g");
            let mut differs = 0;
            for (class, by_dimension) in case["values"].as_object().expect("values") {
                for (dimension, oracle) in by_dimension.as_object().expect("dimensions") {
                    let d: usize = dimension.parse().expect("dimension");
                    let fp = &fps[&d];
                    let smp = samples.spaces[&d].samples(fp, &m, class);
                    let mine = fp.functional(&functional, &smp).unwrap();
                    assert_eq!(mine, fp.functional(&with_g, &smp).unwrap());
                    let oracle: Vec<u64> = oracle
                        .as_array()
                        .unwrap()
                        .iter()
                        .map(|x| x.as_u64().unwrap())
                        .collect();
                    differs += mine.iter().zip(&oracle).filter(|(a, b)| a != b).count();
                }
            }
            // the difference from the oracle's non-covariant reading is real (on the samples whose polarisations
            // have time components)
            assert!(
                differs > 0,
                "the covariant Lorentz delta differs from the oracle's unit matrix"
            );
            seen.push(what.to_owned());
            continue;
        }
        let (compared, _) = compare(case, &functional, &samples, &fps, what);
        assert!(compared > 0, "{what}");
        if let Some(equals) = case.get("equals").and_then(|e| e["density"].as_str()) {
            // the identity the case stands for, evaluated by this engine on the same samples
            let other = LocalFunctional::from_oracle(m.fields(), equals).expect("the identity");
            let difference =
                LocalFunctional::integrate(functional.density() - other.density()).expect("closed");
            let zero = Density::zero();
            assert!(difference.density() != &zero || other == functional);
            let (c, nonzero) = compare_identity(&difference, case, &samples, &fps);
            assert_eq!(
                nonzero, 0,
                "{what}: the identity {} fails on {c} values",
                case["equals"]["what"]
            );
        }
        seen.push(what.to_owned());
    }
    for path in [
        "trace",
        "trace_gamma5",
        "dsym",
        "gamma5",
        "conjugate_scalar",
        "power_f",
        "power_eps",
        "delta_lorentz",
    ] {
        assert!(
            seen.iter().any(|s| s == path),
            "the path {path} is in the fixture"
        );
    }
}

/// The values of `difference` on the classes of a case; returns `(compared, non-zero)`.
fn compare_identity(
    difference: &LocalFunctional,
    case: &Value,
    samples: &OracleSamples,
    fps: &BTreeMap<usize, Fingerprinter>,
) -> (usize, usize) {
    let mut counts = (0, 0);
    for (class, by_dimension) in case["values"].as_object().expect("values") {
        for dimension in by_dimension.as_object().expect("dimensions").keys() {
            let d: usize = dimension.parse().expect("dimension");
            let fp = &fps[&d];
            let smp = samples.spaces[&d].samples(fp, fp.model(), class);
            let values = fp.functional(difference, &smp).expect("values");
            counts.0 += values.len();
            counts.1 += values.iter().filter(|&&x| x != 0).count();
        }
    }
    counts
}

/// The other direction of the exchange: samples drawn by this crate (`D = 4, 6`, salt 11) for every class of every
/// stored coefficient, with this engine's values, written for the oracle (`--check` of the scratch script of the
/// gate, which evaluates the same canonical strings with the oracle's engine on these explicit numbers). The test
/// prints the directory; it asserts that the dump is complete and not trivial.
#[test]
fn stored_functionals_on_samples_of_this_crate_are_written_for_the_oracle() {
    let directory = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("stored_reverse");
    std::fs::create_dir_all(&directory).expect("a directory");
    for store in ["sm_one_family_store", "sm_store"] {
        let document = json(&format!("functionals/{store}.json.gz"));
        let store_file = document["store"].as_str().expect("store").to_owned();
        let texts = store_texts(&store_file);
        let name = document["model"].as_str().expect("model");
        let m = model(name);
        let pi = symbolica::atom::Symbol::PI;
        let mut out_dimensions = serde_json::Map::new();
        let (mut values_written, mut nonzero) = (0, 0);
        for d in [4usize, 6] {
            let fp = Fingerprinter::new(&m, feynkit_renorm::exact::PrimeField::standard(), d)
                .expect("a fingerprinter")
                .with_constant(pi, 13);
            let mut scalars = serde_json::Map::new();
            for (key, value) in fp.scalar_values() {
                if key.symbol != feynkit_renorm::functional::heads().d {
                    scalars.insert(key.name(), serde_json::json!(value));
                }
            }
            let mut classes = serde_json::Map::new();
            let mut records = Vec::new();
            for record in document["coefficients"].as_array().expect("coefficients") {
                let entry = record["entry"].as_str().expect("entry");
                let key = record["key"][1].as_i64().expect("key");
                let functional =
                    LocalFunctional::from_oracle(m.fields(), &texts[&(entry.to_owned(), key)])
                        .expect("a functional");
                let mut by_class = serde_json::Map::new();
                for class in record["classes"].as_array().expect("classes") {
                    let class: Vec<String> = class
                        .as_array()
                        .unwrap()
                        .iter()
                        .map(|x| x.as_str().unwrap().to_owned())
                        .collect();
                    let label = class.join(" ");
                    let samples = fp.samples(&class, 2, 11).expect("samples");
                    if !classes.contains_key(&label) {
                        let momenta: Vec<Vec<Vec<u64>>> = (0..samples.n())
                            .map(|j| {
                                (1..=class.len())
                                    .map(|k| {
                                        (0..d)
                                            .map(|mu| samples.momenta()[&k].get(&[j, mu]))
                                            .collect()
                                    })
                                    .collect()
                            })
                            .collect();
                        let polarisations: Vec<serde_json::Value> = samples
                            .polarisations()
                            .iter()
                            .map(|a| serde_json::json!({"shape": a.shape(), "data": a.data()}))
                            .collect();
                        let parameters: serde_json::Map<String, serde_json::Value> = samples
                            .parameters()
                            .iter()
                            .map(|(k, a)| {
                                (
                                    k.name(),
                                    serde_json::json!({"shape": a.shape(), "data": a.data()}),
                                )
                            })
                            .collect();
                        classes.insert(
                            label.clone(),
                            serde_json::json!({"legs": class, "momenta": momenta, "polarisations": polarisations, "parameters": parameters}),
                        );
                    }
                    let values = fp.functional(&functional, &samples).expect("values");
                    values_written += values.len();
                    nonzero += values.iter().filter(|&&x| x != 0).count();
                    by_class.insert(label, serde_json::json!(values));
                }
                records.push(serde_json::json!({"entry": entry, "key": key, "values": by_class}));
            }
            out_dimensions.insert(
                d.to_string(),
                serde_json::json!({"scalars": scalars, "pi": 13, "classes": classes, "records": records}),
            );
        }
        let path = directory.join(format!("{store}.json"));
        std::fs::write(
            &path,
            serde_json::to_vec(&serde_json::json!({
                "model": name, "store": store_file, "prime": feynkit_renorm::exact::PrimeField::standard().p(),
                "dimensions": out_dimensions,
            }))
            .expect("json"),
        )
        .expect("the dump");
        assert!(
            nonzero > values_written / 2,
            "{store}: {nonzero} of {values_written} non-zero"
        );
        println!(
            "p2 reverse dump written: {} ({values_written} values, {nonzero} non-zero)",
            path.display()
        );
    }
}
