//! Shared support of the order-l tests: chiral QED and its all-order bases pinned to
//! the oracle's names, the synthetic order-`l` inputs and exact results of the
//! oracle's `test_matching_orders.py` (fixtures `orders/matching_chiral_qed`,
//! `orders/matching_more`), and exact comparisons of coefficients as VALUES.
#![allow(dead_code)]

use std::{collections::BTreeMap, fs, io::Read, path::PathBuf};

use feynkit_renorm::{
    bases::all_order_basis,
    functional::{Density, LocalFunctional},
    matching::{Basis, Element, OrderContext},
    orders,
    params::{GaussianRational, Polynomial},
    spec::Model,
};
use flate2::read::GzDecoder;
use serde_json::Value;
use symbolica::{
    atom::{Atom, AtomCore},
    domains::rational::Rational,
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

/// The order-2 document of chiral QED.
pub fn qed_doc() -> Value {
    json("orders/matching_chiral_qed.json.gz")
}

/// The further order-`l` document.
pub fn more_doc() -> Value {
    json("orders/matching_more.json.gz")
}

/// Chiral QED (the model of the oracle's test, from the fixture).
pub fn chiral_qed() -> Model {
    let doc = qed_doc();
    Model::from_toml(doc["model_toml"].as_str().unwrap()).expect("chiral QED")
}

/// A context of order `l` (no order-1 bases: the order-`l` fits use the
/// all-order basis).
pub fn context(model: &Model, order: u32) -> OrderContext<'_> {
    OrderContext::new(model, order, Basis::default(), None, None).expect("a context")
}

/// An oracle density as a functional.
pub fn oracle(model: &Model, text: &str) -> LocalFunctional {
    LocalFunctional::from_oracle(model.fields(), text).expect("an oracle density")
}

/// The ghost-number-0 all-order basis of the model, built by the crate and
/// pinned to the oracle's names and digests (every element must have an equal
/// oracle element).
pub fn pinned_g0(model: &Model) -> Vec<Element> {
    let doc = qed_doc();
    let oracle_elements: Vec<(String, String, LocalFunctional)> = doc["ghost0_basis"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| {
            (
                e["name"].as_str().unwrap().to_owned(),
                e["digest"].as_str().unwrap().to_owned(),
                oracle(model, e["density"].as_str().unwrap()),
            )
        })
        .collect();
    let mut b = all_order_basis(model, 0).expect("the all-order basis");
    assert_eq!(b.len(), oracle_elements.len(), "ghost 0: element count");
    b.pin(model, &oracle_elements).expect("pinned");
    orders::elements(&b)
}

/// The classes of the oracle's ghost-number-1 local fits.
pub fn ghost_one_classes(model: &Model) -> Vec<Vec<String>> {
    qed_doc()["ghost1_classes"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| {
            let v: Vec<String> = c
                .as_array()
                .unwrap()
                .iter()
                .map(|n| n.as_str().unwrap().to_owned())
                .collect();
            feynkit_renorm::classes::canonical(model, &v)
        })
        .collect()
}

/// The ghost-number-1 all-order basis restricted to the classes of the
/// oracle's local fits, pinned (and the full ghost-1 basis, unpinned).
pub fn pinned_g1(model: &Model) -> (Vec<Element>, Vec<Element>) {
    let doc = qed_doc();
    let oracle_elements: Vec<(String, String, LocalFunctional)> = doc["ghost1_basis"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| {
            (
                e["name"].as_str().unwrap().to_owned(),
                e["digest"].as_str().unwrap().to_owned(),
                oracle(model, e["density"].as_str().unwrap()),
            )
        })
        .collect();
    let full = all_order_basis(model, 1).expect("the all-order basis");
    let classes = ghost_one_classes(model);
    let mut restricted = full.clone();
    restricted
        .elements
        .retain(|e| classes.contains(&feynkit_renorm::classes::canonical(model, &e.leg_class)));
    assert_eq!(
        restricted.len(),
        oracle_elements.len(),
        "ghost 1 restricted: element count"
    );
    restricted.pin(model, &oracle_elements).expect("pinned");
    (orders::elements(&restricted), orders::elements(&full))
}

/// A rational of the oracle's text (`"n/d"`).
pub fn rational(text: &str) -> Rational {
    let (n, d) = text.split_once('/').unwrap_or((text, "1"));
    Rational::from(n.trim().parse::<i64>().unwrap())
        / Rational::from(d.trim().parse::<i64>().unwrap())
}

/// The oracle's coefficients `{name: {exponents: value}}` (exponents joined by
/// commas; a value `"n/d"` or `["re", "im"]`) as polynomials, zeros dropped.
pub fn coefficients(v: &Value) -> BTreeMap<String, Polynomial> {
    let mut out = BTreeMap::new();
    for (name, poly) in v.as_object().unwrap() {
        let mut p = Polynomial::new();
        for (exps, c) in poly.as_object().unwrap() {
            let e: Vec<i64> = if exps.is_empty() {
                Vec::new()
            } else {
                exps.split(',').map(|x| x.trim().parse().unwrap()).collect()
            };
            let g = match c {
                Value::String(s) => GaussianRational::real(rational(s)),
                Value::Array(a) => GaussianRational {
                    re: rational(a[0].as_str().unwrap()),
                    im: rational(a[1].as_str().unwrap()),
                },
                _ => panic!("coefficient {c}"),
            };
            if !g.is_zero() {
                p.insert(e, g);
            }
        }
        if !p.is_empty() {
            out.insert(name.clone(), p);
        }
    }
    out
}

/// The non-zero coefficients.
pub fn nonzero(c: &BTreeMap<String, Polynomial>) -> BTreeMap<String, Polynomial> {
    c.iter()
        .map(|(n, p)| {
            (
                n.clone(),
                p.iter()
                    .filter(|(_, v)| !v.is_zero())
                    .map(|(e, v)| (e.clone(), v.clone()))
                    .collect::<Polynomial>(),
            )
        })
        .filter(|(_, p)| !p.is_empty())
        .collect()
}

/// The coefficients times a rational.
pub fn scaled(c: &BTreeMap<String, Polynomial>, k: i64) -> BTreeMap<String, Polynomial> {
    c.iter()
        .map(|(n, p)| {
            (
                n.clone(),
                p.iter()
                    .map(|(e, v)| {
                        (
                            e.clone(),
                            GaussianRational {
                                re: v.re.clone() * Rational::from(k),
                                im: v.im.clone() * Rational::from(k),
                            },
                        )
                    })
                    .collect(),
            )
        })
        .collect()
}

/// `f` times an atom.
pub fn scale(model: &Model, f: &LocalFunctional, c: &Atom) -> LocalFunctional {
    LocalFunctional::integrate(f.density().scale(model.fields(), c).unwrap()).unwrap()
}

/// The sum of functionals.
pub fn sum(parts: &[&LocalFunctional]) -> LocalFunctional {
    let mut d = Density::zero();
    for p in parts {
        d = &d + p.density();
    }
    LocalFunctional::integrate(d).unwrap()
}

/// `f - g`.
pub fn minus(model: &Model, f: &LocalFunctional, g: &LocalFunctional) -> LocalFunctional {
    sum(&[f, &scale(model, g, &Atom::num(-1))])
}

/// The amplitude of a vertex function of order `l`: `(-i)^(l-1) V` (the units
/// of the class data).
pub fn amplitude(model: &Model, f: &LocalFunctional, order: u32) -> LocalFunctional {
    let mut c = Atom::num(1);
    for _ in 1..order {
        c *= Atom::num(-1) * Atom::i();
    }
    scale(model, f, &c.expand())
}

/// True if `a - b` is a certified zero (values, never texts).
pub fn equal_value(model: &Model, a: &LocalFunctional, b: &LocalFunctional) -> bool {
    let d = minus(model, a, b);
    d.is_zero()
        || feynkit_renorm::baction::certified_zero(model, &d)
            .unwrap()
            .agreed()
            .expect("decided exactly")
}

/// The classes on which a functional does not vanish (canonical field order).
pub fn nonzero_classes(model: &Model, f: &LocalFunctional) -> Vec<Vec<String>> {
    let pruned = feynkit_renorm::brst::prune(model, f).unwrap();
    pruned
        .leg_classes(model.fields())
        .unwrap()
        .into_iter()
        .map(|c| feynkit_renorm::classes::canonical(model, &c))
        .collect()
}

/// An oracle expression in the parameters (namespaces removed) minus a
/// polynomial of the space is zero.
pub fn same_expression(ctx: &OrderContext, poly: &Polynomial, text: &str) -> bool {
    let mut t = String::new();
    let mut rest = text;
    while let Some(k) = rest.find("hepkit_renorm_param::") {
        t.push_str(&rest[..k]);
        let after = &rest[k + "hepkit_renorm_param::".len()..];
        let end = after.find("}::").map_or(0, |e| e + 3);
        rest = &after[end..];
    }
    t.push_str(rest);
    let theirs = Atom::parse(&t, "p8atest", symbolica::parser::ParseSettings::symbolica())
        .unwrap_or_else(|e| panic!("{t}: {e}"));
    let vars: Vec<Atom> = ctx
        .space
        .names()
        .iter()
        .map(|n| Atom::parse(n, "p8atest", symbolica::parser::ParseSettings::symbolica()).unwrap())
        .collect();
    let mut ours = Atom::num(0);
    for (e, c) in poly {
        let q =
            |r: &Rational| Atom::num(r.numerator().clone()) / Atom::num(r.denominator().clone());
        let mut term = q(&c.re) + Atom::i() * q(&c.im);
        for (v, k) in vars.iter().zip(e) {
            term *= v.pow(Atom::num(*k));
        }
        ours += term;
    }
    (ours - theirs).expand().is_zero()
}
