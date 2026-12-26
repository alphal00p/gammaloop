//! Shared support of the tests of the classes and bases: the oracle's bases as named functionals, the
//! row layouts of the leg classes, and the exported fixtures of the bases
//! (`tests/fixtures/bases_rows`, recorded in `tests/fixtures/provenance.json`).
#![allow(dead_code)]

use std::{fs, io::Read, path::PathBuf};

use feynkit_renorm::{
    baction::Named, bases::MARGIN, classes::leg_classes, functional::LocalFunctional, spec::Model,
};
use flate2::read::GzDecoder;
use serde_json::Value;

/// The fixture directory of the bases.
pub fn bases_fixtures() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/bases_rows")
}

/// Bytes of a fixture of the bases (`.gz` decompressed).
pub fn bases_bytes(name: &str) -> Vec<u8> {
    let raw = fs::read(bases_fixtures().join(name)).unwrap_or_else(|e| panic!("{name}: {e}"));
    if name.ends_with(".gz") {
        let mut out = Vec::new();
        GzDecoder::new(raw.as_slice())
            .read_to_end(&mut out)
            .expect("gzip");
        out
    } else {
        raw
    }
}

/// A fixture of the bases as JSON.
pub fn bases_json(name: &str) -> Value {
    serde_json::from_slice(&bases_bytes(name)).unwrap_or_else(|e| panic!("{name}: {e}"))
}

/// The rows of every leg class of a ghost number: `(class, structures x
/// flavour multiplicity + MARGIN)`.
pub fn class_layout(
    model: &Model,
    ghost: i32,
    flavour_multiplicity: impl Fn(&[String]) -> usize,
) -> Vec<(Vec<String>, usize)> {
    leg_classes(model, ghost, None, true, None)
        .expect("classes")
        .into_iter()
        .map(|c| {
            let n = c.n_structures() as usize * flavour_multiplicity(&c.fields) + MARGIN;
            (c.fields, n)
        })
        .collect()
}

/// The elements of an exported oracle basis (`tests/fixtures/bases/*.json.gz`)
/// as named functionals (layout to be set by the caller).
pub fn oracle_basis(model: &Model, doc: &Value) -> Named {
    let mut names = Vec::new();
    let mut functionals = Vec::new();
    for e in doc["elements"].as_array().expect("elements") {
        names.push(e["name"].as_str().expect("name").to_owned());
        let text = e["density"].as_str().expect("density");
        functionals
            .push(LocalFunctional::from_oracle(model.fields(), text).expect("an oracle density"));
    }
    Named {
        names,
        functionals,
        layout: Vec::new(),
    }
}
