//! Shared support of the integration tests of `functional`, `fingerprint` and
//! `params`: the explicit samples exported by the frozen Python oracle
//! (`tests/fixtures/samples/*`, provenance in `tests/fixtures/provenance.json`)
//! as samples of this crate's engine, and the oracle's parameter values.
#![allow(dead_code)]

use std::{collections::BTreeMap, fs, io::Read, path::PathBuf};

use feynkit_renorm::{
    exact::{FieldArray, PrimeField},
    fingerprint::{Fingerprinter, Samples, Value, ValueKey},
    functional::parameter,
    spec::Model,
};
use flate2::read::GzDecoder;
use serde_json::Value as Json;
use symbolica::{
    atom::{Atom, AtomCore},
    domains::rational::Rational,
};

/// The directory of the exported fixtures.
pub fn fixtures() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures")
}

/// A fixture as JSON (`.gz` files are decompressed).
pub fn json(name: &str) -> Json {
    let raw = fs::read(fixtures().join(name)).unwrap_or_else(|error| panic!("{name}: {error}"));
    let bytes = if name.ends_with(".gz") {
        let mut out = Vec::new();
        GzDecoder::new(raw.as_slice())
            .read_to_end(&mut out)
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        out
    } else {
        raw
    };
    serde_json::from_slice(&bytes).unwrap_or_else(|error| panic!("{name}: {error}"))
}

/// The model of a fixture name (the shipped ones, or a specification of `specs/`).
pub fn model(name: &str) -> Model {
    Model::builtin(name).unwrap_or_else(|_| {
        let text = fs::read_to_string(fixtures().join(format!("specs/{name}.toml")))
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        Model::from_toml(&text).unwrap_or_else(|error| panic!("{name}: {error}"))
    })
}

fn array(value: &Json) -> FieldArray {
    let shape: Vec<usize> = value["shape"]
        .as_array()
        .expect("shape")
        .iter()
        .map(|n| n.as_u64().expect("shape") as usize)
        .collect();
    let data: Vec<u64> = value["data"]
        .as_array()
        .expect("data")
        .iter()
        .map(|n| n.as_u64().expect("data"))
        .collect();
    FieldArray::from_data(&shape, data).expect("an array")
}

/// The name of a parameter in an oracle key (`hepkit_renorm_param::g`,
/// `symbolica::conj:hepkit_renorm_cparam::y`) as the specification writes it.
fn spec_name(key: &str) -> Option<String> {
    let (conj, rest) = match key.strip_prefix("symbolica::conj:") {
        Some(rest) => (true, rest),
        None => (false, key),
    };
    let base = rest
        .strip_prefix("hepkit_renorm_param::")
        .or_else(|| rest.strip_prefix("hepkit_renorm_cparam::"))?;
    Some(if conj {
        format!("conj:{base}")
    } else {
        base.to_owned()
    })
}

/// The exported samples of one model in one dimension.
pub struct OracleSpace {
    pub dimension: usize,
    pub prime: u64,
    pub i: u64,
    pub scalars: Vec<(String, u64)>,
    pub pi: Option<u64>,
    pub classes: BTreeMap<String, Json>,
}

/// The exported samples document of a model (`samples/<model>.json.gz`).
pub struct OracleSamples {
    pub model: String,
    pub spaces: BTreeMap<usize, OracleSpace>,
    pub odd: BTreeMap<String, bool>,
}

impl OracleSamples {
    pub fn load(model: &str) -> Self {
        let document = json(&format!("samples/{model}.json.gz"));
        let mut spaces = BTreeMap::new();
        for (dimension, data) in document["dimensions"].as_object().expect("dimensions") {
            let dimension: usize = dimension.parse().expect("dimension");
            let mut scalars = Vec::new();
            let mut pi = None;
            for (key, value) in data["scalars"].as_object().expect("scalars") {
                let value = value.as_u64().expect("scalar");
                if key == "symbolica::𝜋" {
                    pi = Some(value);
                } else if let Some(name) = spec_name(key) {
                    scalars.push((name, value));
                }
            }
            spaces.insert(
                dimension,
                OracleSpace {
                    dimension,
                    prime: data["prime"].as_u64().expect("prime"),
                    i: data["i"].as_u64().expect("i"),
                    scalars,
                    pi,
                    classes: data["classes"]
                        .as_object()
                        .expect("classes")
                        .iter()
                        .map(|(k, v)| (k.clone(), v.clone()))
                        .collect(),
                },
            );
        }
        Self {
            model: document["model"].as_str().expect("model").to_owned(),
            spaces,
            odd: document["odd"]
                .as_object()
                .expect("odd")
                .iter()
                .map(|(k, v)| (k.clone(), v.as_bool().expect("odd")))
                .collect(),
        }
    }
}

impl OracleSpace {
    /// A fingerprinter of this crate at the oracle's point: the same prime, the
    /// same image of `i` (asserted), the oracle's parameter values and `pi`.
    pub fn fingerprinter<'m>(&self, model: &'m Model) -> Fingerprinter<'m> {
        let field = PrimeField::new(self.prime).expect("a prime");
        let fp = Fingerprinter::new(model, field, self.dimension).expect("a fingerprinter");
        assert_eq!(
            fp.representation().i(),
            self.i,
            "the image of i of the oracle"
        );
        let values: Vec<(&str, Value)> = self
            .scalars
            .iter()
            .filter(|(name, _)| fp.value_key(name).is_ok())
            .map(|(name, v)| (name.as_str(), Value::Scalar(Rational::from(*v))))
            .collect();
        let mut fp = fp.with_values(values).expect("the oracle's values");
        if let Some(pi) = self.pi {
            let symbol = Atom::var(symbolica::atom::Symbol::PI)
                .get_symbol()
                .expect("pi");
            fp = fp.with_constant(symbol, pi);
        }
        fp
    }

    /// The legs of an exported class, in the oracle's order.
    pub fn legs(&self, class: &str) -> Vec<String> {
        self.classes[class]["legs"]
            .as_array()
            .expect("legs")
            .iter()
            .map(|x| x.as_str().expect("leg").to_owned())
            .collect()
    }

    /// The exported samples of a class as samples of the engine.
    pub fn samples(&self, fp: &Fingerprinter, model: &Model, class: &str) -> Samples {
        let data = &self.classes[class];
        let legs = self.legs(class);
        let momenta = array(&data["momenta"]);
        let shape = momenta.shape().to_vec();
        let (n, nlegs, d) = (shape[0], shape[1], shape[2]);
        let momenta: Vec<Vec<Vec<u64>>> = (0..n)
            .map(|j| {
                (0..nlegs)
                    .map(|k| (0..d).map(|mu| momenta.get(&[j, k, mu])).collect())
                    .collect()
            })
            .collect();
        let polarisations: Vec<FieldArray> = data["polarisations"]
            .as_array()
            .expect("polarisations")
            .iter()
            .map(array)
            .collect();
        let mut parameters = BTreeMap::new();
        for (key, value) in data["parameters"].as_object().expect("parameters") {
            let name = spec_name(key).unwrap_or_else(|| panic!("parameter {key}"));
            let (base, conjugate) = match name.strip_prefix("conj:") {
                Some(base) => (base.to_owned(), true),
                None => (name.clone(), false),
            };
            let symbol = parameter(model, &base).expect("a parameter of the model");
            parameters.insert(ValueKey { symbol, conjugate }, array(value));
        }
        fp.explicit_samples(&legs, &momenta, polarisations, Some(parameters))
            .unwrap_or_else(|error| panic!("{class}: {error}"))
    }
}

/// A coefficient of a frozen store (`golden/<store>.json.gz`): the entry `name`
/// at the power `key` of `eps`, read with the model's field table.
pub fn store_functional(
    store: &str,
    model: &Model,
    name: &str,
    key: i64,
) -> feynkit_renorm::functional::LocalFunctional {
    let document = json(&format!("golden/{store}.json.gz"));
    let entry = document["entries"]
        .as_array()
        .expect("entries")
        .iter()
        .find(|e| e["name"] == name)
        .unwrap_or_else(|| panic!("{store}: no entry {name}"));
    let text = entry["laurent"][key.to_string()]
        .as_str()
        .unwrap_or_else(|| panic!("{store} {name}: no coefficient at eps^{key}"));
    feynkit_renorm::functional::LocalFunctional::from_oracle(model.fields(), text)
        .unwrap_or_else(|e| panic!("{store} {name}: {e}"))
}

/// Fresh labels for the slots of a field.
pub fn slot_labels(model: &Model, field: &str) -> Vec<Atom> {
    model
        .fields()
        .field(field)
        .expect("a field")
        .slots
        .iter()
        .map(|s| feynkit_renorm::functional::fresh(&s.space))
        .collect()
}
