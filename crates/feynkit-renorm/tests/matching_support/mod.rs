//! Shared support of the tests of the order-1 matching: the oracle's bases, order data and run results
//! from the fixtures (`tests/fixtures`), and comparisons of exact polynomials
//! with the oracle's printed polynomials as VALUES (parsed and subtracted,
//! never compared as text).
#![allow(dead_code)]

use std::{collections::BTreeMap, fs, io::Read, path::PathBuf};

use feynkit_renorm::{
    functional::LocalFunctional,
    matching::{Basis, Element},
    params::{ParameterSpace, Polynomial},
    spec::Model,
};
use flate2::read::GzDecoder;
use serde_json::Value;
use symbolica::{
    atom::{Atom, AtomCore},
    parser::ParseSettings,
};

/// The fixture directory.
pub fn fixtures() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures")
}

/// A fixture as JSON (`.gz` decompressed).
pub fn json(rel: &str) -> Value {
    let raw = fs::read(fixtures().join(rel)).unwrap_or_else(|e| panic!("{rel}: {e}"));
    let bytes = if rel.ends_with(".gz") {
        let mut out = Vec::new();
        GzDecoder::new(raw.as_slice())
            .read_to_end(&mut out)
            .expect("gzip");
        out
    } else {
        raw
    };
    serde_json::from_slice(&bytes).unwrap_or_else(|e| panic!("{rel}: {e}"))
}

fn classes_of(v: &Value) -> Vec<Vec<String>> {
    v.as_array()
        .expect("classes")
        .iter()
        .map(|c| {
            c.as_array()
                .expect("a class")
                .iter()
                .map(|n| n.as_str().unwrap().to_owned())
                .collect()
        })
        .collect()
}

/// One exported element (`name`, `classes`, `degree` (-1: mixed), `density`):
/// the library's reader ([`feynkit_renorm::order_loop::basis_element`]).
pub fn element(model: &Model, e: &Value, evanescent: bool) -> Element {
    feynkit_renorm::order_loop::basis_element(model, e, evanescent).expect("an exported element")
}

/// An exported oracle basis (`tests/fixtures/bases/*.json.gz`, `bases_rows/n3.json.gz`):
/// the library's reader ([`feynkit_renorm::order_loop::basis_from_json`]).
pub fn oracle_basis(model: &Model, rel: &str) -> Basis {
    feynkit_renorm::order_loop::basis_from_json(model, &json(rel))
        .unwrap_or_else(|e| panic!("{rel}: {e}"))
}

/// The oracle's singular basis: continued elements (exported, or the
/// continuation of `q` when the export lists none) then the evanescent ones
/// (the library's reader, [`feynkit_renorm::order_loop::singular_basis_from_json`]).
pub fn oracle_singular(model: &Model, rel: &str, q: &Basis) -> Basis {
    feynkit_renorm::order_loop::singular_basis_from_json(model, &json(rel), q)
        .unwrap_or_else(|e| panic!("{rel}: {e}"))
}

/// The frozen order data of the oracle (`C`, `X` of order 1).
pub fn order_data(model: &Model, rel: &str) -> (LocalFunctional, LocalFunctional) {
    let doc = json(rel);
    let o = &doc["orders"][0];
    assert_eq!(o["order"].as_u64(), Some(1));
    let c = LocalFunctional::from_oracle(model.fields(), o["C"].as_str().unwrap()).expect("C");
    let x = LocalFunctional::from_oracle(model.fields(), o["X"].as_str().unwrap()).expect("X");
    (c, x)
}

const NS: &str = "feynkit_renorm_p6test";

/// A printed polynomial of the oracle as an atom over plain parameter names
/// (`g'` -> `gp`, `**` -> `^`, the printed imaginary unit, colour codes removed).
pub fn parse(text: &str) -> Atom {
    let mut t = String::new();
    let mut chars = text.chars().peekable();
    while let Some(c) = chars.next() {
        if c == '\u{1b}' {
            for d in chars.by_ref() {
                if d == 'm' {
                    break;
                }
            }
            continue;
        }
        t.push(c);
    }
    let t = t.replace("**", "^").replace("g'", "gp");
    // the imaginary unit: "8𝑖/3" -> "8*ii/3", "𝑖" -> "ii"
    let mut u = String::new();
    let mut prev: Option<char> = None;
    for c in t.chars() {
        if c == '𝑖' {
            if prev.is_some_and(|p| p.is_ascii_digit() || p == ')') {
                u.push('*');
            }
            u.push_str("ii");
        } else {
            u.push(c);
        }
        prev = Some(c);
    }
    let a = Atom::parse(&u, NS, ParseSettings::symbolica()).unwrap_or_else(|e| panic!("{u}: {e}"));
    let ii = Atom::parse("ii", NS, ParseSettings::symbolica()).unwrap();
    a.replace(ii.to_pattern())
        .with(Atom::i().to_pattern())
        .expand()
}

/// A polynomial of the parameter space as an atom over plain names.
pub fn atom(space: &ParameterSpace, poly: &Polynomial) -> Atom {
    let vars: Vec<Atom> = space
        .names()
        .iter()
        .map(|n| {
            Atom::parse(
                n.replace("conj:", "conj_").as_str(),
                NS,
                ParseSettings::symbolica(),
            )
            .unwrap()
        })
        .collect();
    let mut out = Atom::num(0);
    for (e, c) in poly {
        let q = |r: &symbolica::domains::rational::Rational| {
            Atom::num(r.numerator().clone()) / Atom::num(r.denominator().clone())
        };
        let mut term = q(&c.re) + Atom::i() * q(&c.im);
        for (v, k) in vars.iter().zip(e) {
            term *= v.pow(Atom::num(*k));
        }
        out += term;
    }
    out.expand()
}

/// True if the polynomial equals the oracle's printed value.
pub fn same(space: &ParameterSpace, poly: &Polynomial, text: &str) -> bool {
    (atom(space, poly) - parse(text)).expand().is_zero()
}

/// The mismatches of `{name: polynomial}` against `{name: printed}`: every
/// printed name equal, every other name zero.
pub fn mismatches(
    space: &ParameterSpace,
    ours: &BTreeMap<String, Polynomial>,
    theirs: &serde_json::Map<String, Value>,
) -> Vec<String> {
    let mut bad = Vec::new();
    for (k, v) in theirs {
        let text = v.as_str().expect("a printed polynomial");
        match ours.get(k) {
            Some(p) if same(space, p, text) => {}
            Some(p) => bad.push(format!("{k}: ours {} theirs {text}", atom(space, p))),
            None => bad.push(format!("{k}: missing")),
        }
    }
    for (k, p) in ours {
        if !theirs.contains_key(k) && !p.is_empty() {
            bad.push(format!(
                "{k}: ours {} not in the oracle's list",
                atom(space, p)
            ));
        }
    }
    bad
}

/// The run results of order 1 of a run fixture.
pub fn run_results(rel: &str) -> Value {
    json(rel)["results"]["1"].clone()
}

/// The detail of a named check of a run fixture.
pub fn check_detail(rel: &str, name: &str) -> String {
    json(rel)["checks"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["name"].as_str() == Some(name))
        .unwrap_or_else(|| panic!("no check {name}"))["detail"]
        .as_str()
        .unwrap()
        .to_owned()
}

/// The integers of a text in order.
pub fn integers(text: &str) -> Vec<i64> {
    let mut out = Vec::new();
    let mut cur = String::new();
    for c in text.chars().chain(std::iter::once(' ')) {
        if c.is_ascii_digit() {
            cur.push(c);
        } else if !cur.is_empty() {
            out.push(cur.parse().unwrap());
            cur.clear();
        }
    }
    out
}

/// The mismatches of flavour tensors `{constant: {structure: polynomial}}`
/// against the oracle's printed ones (every printed entry equal, every other
/// entry zero).
pub fn tensor_mismatches(
    space: &ParameterSpace,
    ours: &BTreeMap<String, BTreeMap<String, Polynomial>>,
    theirs: &serde_json::Map<String, Value>,
) -> Vec<String> {
    let mut bad = Vec::new();
    let empty = BTreeMap::new();
    for (k, per) in theirs {
        let mine = ours.get(k).unwrap_or(&empty);
        for m in mismatches(space, mine, per.as_object().expect("a tensor")) {
            bad.push(format!("{k} {m}"));
        }
    }
    for (k, per) in ours {
        if !theirs.contains_key(k) && per.values().any(|p| !p.is_empty()) {
            bad.push(format!("{k}: not in the oracle's list"));
        }
    }
    bad
}

/// The entries `{key: functional}` of a frozen store entry (the oracle's
/// `laurent` field, `{"k": printed functional}`).
pub fn store_entry(model: &Model, rel: &str, name: &str) -> BTreeMap<i32, LocalFunctional> {
    let doc = json(rel);
    let e = doc["entries"]
        .as_array()
        .unwrap()
        .iter()
        .find(|e| e["name"].as_str() == Some(name))
        .unwrap_or_else(|| panic!("no entry {name}"));
    let mut out = BTreeMap::new();
    for (k, v) in e["laurent"].as_object().expect("a Laurent map") {
        let key: i32 = k.parse().expect("a Laurent key");
        let f =
            LocalFunctional::from_oracle(model.fields(), v.as_str().expect("a printed functional"))
                .expect("a stored functional");
        out.insert(key, f);
    }
    out
}

/// Two functionals equal as values: their difference is a certified zero
/// (`D = 4, 6, 8`, `10` with four hatted gammas; two primes, other samples).
pub fn equal_value(model: &Model, a: &LocalFunctional, b: &LocalFunctional) -> bool {
    let d = LocalFunctional::integrate(a.density() - b.density()).unwrap();
    feynkit_renorm::baction::certified_zero(model, &d)
        .unwrap()
        .agreed()
        .expect("decided exactly")
}

/// A frozen store entry at a key without its loop factor `1/(16 pi^2)`.
pub fn stored_unit(model: &Model, rel: &str, name: &str, key: i32) -> LocalFunctional {
    let e = store_entry(model, rel, name);
    feynkit_renorm::brst::without_loop_factor(model.fields(), &e[&key], 1).expect("one loop factor")
}

/// `b_d` of a functional (raw).
pub fn bd(model: &Model, f: &LocalFunctional) -> LocalFunctional {
    let brst = feynkit_renorm::brst::Brst::new(model);
    let d = brst
        .b_d()
        .unwrap()
        .apply(model.fields(), f.density())
        .unwrap();
    LocalFunctional::integrate(d).unwrap()
}

/// The crate's singular basis on the ORACLE's `q` (continued `q` in its order,
/// then the evanescent operators generated by `bases::singular_basis`, whose
/// names follow the oracle's scheme).
pub fn crate_singular(model: &Model, q: &Basis) -> Basis {
    use feynkit_renorm::{bases, classes};
    let bound = classes::dimension_bound(model, 0).unwrap();
    let ob = bases::OperatorBasis {
        ghost_number: 0,
        bound,
        hermitian: true,
        elements: q
            .elements
            .iter()
            .map(|e| bases::BasisElement {
                name: e.name.clone(),
                functional: e.functional.clone(),
                leg_class: e.classes[0].clone(),
                classes: e.classes.clone(),
                degree: e.degree.unwrap_or(usize::MAX),
                kind: "oracle".into(),
                origin: e.name.clone(),
                flavour: None,
            })
            .collect(),
        classes: classes::leg_classes(model, 0, Some(bound), true, None).unwrap(),
        layout: Vec::new(),
        order: 1,
    };
    let s = bases::singular_basis(model, &ob).unwrap();
    Basis::from_singular_basis(&s)
}
