//! Support of the order-1 end-to-end tests: the gate's reference
//! configurations (`golden/class_results_golden.json`) as explicit samples of
//! the port's fingerprinter, and a back-end that serves local functionals as
//! Laurent data (the frozen order data of the oracle), so that a loop back-end
//! (the forest's class sums) can be put in its place on the same samples.

#![allow(dead_code)]

use std::collections::{BTreeMap, BTreeSet};

use feynkit_renorm::{
    exact::{FieldArray, parse_rational},
    fingerprint::{Fingerprinter, ISign, Samples, Value},
    functional::LocalFunctional,
    laurent_data::{LaurentSource, ParametricLaurent},
    matching::{MatchingError, OrderContext, ghost_number},
    params::{ParameterSpace, parametric_rows},
    readout::{Key, Laurent, Readout},
    spec::Model,
};
use serde_json::Value as Json;

/// The fixture directory of the crate.
pub fn fixtures() -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures")
}

/// A JSON fixture (plain or gzip).
pub fn json(rel: &str) -> Json {
    let path = fixtures().join(rel);
    let raw = std::fs::read(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let text = if rel.ends_with(".gz") {
        use std::io::Read;
        let mut s = String::new();
        flate2::read::GzDecoder::new(&raw[..])
            .read_to_string(&mut s)
            .unwrap();
        s
    } else {
        String::from_utf8(raw).unwrap()
    };
    serde_json::from_str(&text).unwrap()
}

/// What a configuration of `class_results_golden.json` reads.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Quantity {
    /// `c[0, 1]` in `D = 6` on full spinors: `V_G` (ghost number 0) or
    /// `V_{b_d G}` (ghost number 1), units `1/(16 pi^2 eps)`.
    Pole,
    /// `c[1, 1]` in `D = 4` on physical spinors: `V_{X_1}`, units `1/(16 pi^2)`.
    Breaking,
}

impl Quantity {
    /// The readout of the quantity.
    pub fn readout(self) -> Readout {
        match self {
            Quantity::Pole => Readout::pole(1).unwrap(),
            Quantity::Breaking => Readout::finite(),
        }
    }
}

/// One reference configuration.
#[derive(Clone, Debug)]
pub struct GoldenCase {
    /// The position in the file.
    pub index: usize,
    /// The fields in the package's leg order.
    pub fields: Vec<String>,
    /// The ghost number.
    pub ghost_number: i32,
    /// What is read.
    pub quantity: Quantity,
    /// The dimension.
    pub dimension: usize,
    /// Fermion spinors projected on the physical chirality.
    pub physical: bool,
    /// The case as written.
    pub raw: Json,
}

/// The 842 configurations of the gate (pole and breaking of every derived class
/// of ghost number 0 and 1 of the one-family model).
pub fn golden_cases() -> (Vec<GoldenCase>, BTreeMap<String, String>) {
    let doc = json("golden/class_results_golden.json");
    let couplings: BTreeMap<String, String> = doc["couplings"]
        .as_object()
        .unwrap()
        .iter()
        .map(|(k, v)| (k.clone(), v.as_str().unwrap().to_owned()))
        .collect();
    let cases = doc["cases"]
        .as_array()
        .unwrap()
        .iter()
        .enumerate()
        .map(|(index, c)| GoldenCase {
            index,
            fields: c["fields"]
                .as_array()
                .unwrap()
                .iter()
                .map(|f| f.as_str().unwrap().to_owned())
                .collect(),
            ghost_number: c["ghost_number"].as_i64().unwrap() as i32,
            quantity: match c["quantity"].as_str().unwrap() {
                "pole" => Quantity::Pole,
                "breaking" => Quantity::Breaking,
                other => panic!("unknown quantity {other}"),
            },
            dimension: c["dimension"].as_u64().unwrap() as usize,
            physical: c["physical"].as_bool().unwrap(),
            raw: c.clone(),
        })
        .collect();
    (cases, couplings)
}

fn flatten(v: &Json, out: &mut Vec<String>) {
    match v {
        Json::Array(a) => a.iter().for_each(|x| flatten(x, out)),
        Json::String(s) => out.push(s.clone()),
        Json::Number(n) => out.push(n.to_string()),
        other => panic!("unexpected entry {other}"),
    }
}

/// The fingerprinter of a configuration: the context's (gauge parameter fixed)
/// in the case's dimension over the context's prime `fp0`, with the
/// couplings of the file.
pub fn golden_fingerprinter<'m>(
    ctx: &OrderContext<'m>,
    field: &feynkit_renorm::exact::PrimeField,
    dimension: usize,
    couplings: &BTreeMap<String, String>,
) -> Fingerprinter<'m> {
    let fp = ctx.fingerprinter(field, dimension, ISign::Plus).unwrap();
    fp.with_values(
        couplings
            .iter()
            .map(|(k, v)| (k.as_str(), Value::Scalar(parse_rational(v).unwrap()))),
    )
    .unwrap()
}

/// The explicit sample (one) of a configuration, and its reference value in
/// `GF(p)`.
pub fn golden_sample(fp: &Fingerprinter, case: &GoldenCase) -> (Samples, u64) {
    let f = fp.field();
    let p = f.p();
    let reduce = |x: i64| -> u64 {
        let r = x.rem_euclid(p as i64);
        r as u64
    };
    let momenta: Vec<Vec<u64>> = case.raw["momenta"]
        .as_array()
        .unwrap()
        .iter()
        .map(|leg| {
            leg.as_array()
                .unwrap()
                .iter()
                .map(|x| reduce(x.as_i64().unwrap()))
                .collect()
        })
        .collect();
    let rep = fp.representation();
    let mut pols = Vec::new();
    for (leg, pol) in case
        .fields
        .iter()
        .zip(case.raw["polarisations"].as_array().unwrap())
    {
        let parts = pol.as_array().unwrap();
        assert_eq!(parts.len(), 2, "case {}: [re, im] of {leg}", case.index);
        let (mut re, mut im) = (Vec::new(), Vec::new());
        flatten(&parts[0], &mut re);
        flatten(&parts[1], &mut im);
        assert_eq!(re.len(), im.len());
        let dims = fp.slot_dims(leg).unwrap();
        let size: usize = dims.iter().product();
        assert_eq!(
            size,
            re.len(),
            "case {}: slot dimensions {dims:?} of {leg} against {} entries",
            case.index,
            re.len()
        );
        let data: Vec<u64> = re
            .iter()
            .zip(&im)
            .map(|(a, b)| {
                rep.complex(&parse_rational(a).unwrap(), &parse_rational(b).unwrap())
                    .unwrap()
            })
            .collect();
        let mut shape = vec![1];
        shape.extend(dims);
        pols.push(FieldArray::from_data(&shape, data).unwrap());
    }
    let samples = fp
        .explicit_samples(&case.fields, std::slice::from_ref(&momenta), pols, None)
        .unwrap();
    let value = case.raw["value"].as_array().unwrap();
    let expected = rep
        .complex(
            &parse_rational(value[0].as_str().unwrap()).unwrap(),
            &parse_rational(value[1].as_str().unwrap()).unwrap(),
        )
        .unwrap();
    (samples, expected)
}

/// A back-end serving local functionals as one-loop Laurent data:
/// `c[0, 1] = -V_C` on ghost-number-0 classes and `-V_{b_d C}` on the
/// others, `c[1, 1] = V_X` (the conventions of the oracle's class data:
/// `deltaS^(1) = C / (16 pi^2 eps)`, `X_1 = sum P N1`).
pub struct FrozenBackend<'a> {
    /// The model.
    pub model: &'a Model,
    /// The free parameters.
    pub space: &'a ParameterSpace<'a>,
    /// `C` (ghost number 0).
    pub pole0: Option<LocalFunctional>,
    /// `b_d C` (ghost number 1).
    pub pole1: Option<LocalFunctional>,
    /// `X_1`.
    pub breaking: Option<LocalFunctional>,
}

impl FrozenBackend<'_> {
    fn rows(
        &self,
        f: &LocalFunctional,
        fp: &Fingerprinter,
        samples: &Samples,
    ) -> BTreeMap<Vec<i64>, Vec<u64>> {
        parametric_rows(
            fp,
            self.space,
            std::slice::from_ref(f),
            std::slice::from_ref(samples),
        )
        .unwrap()
        .terms()
        .clone()
    }
}

impl LaurentSource for FrozenBackend<'_> {
    fn has_key_text(&self) -> bool {
        false
    }

    fn classes(&self) -> Vec<Vec<String>> {
        let mut out = BTreeSet::new();
        for f in [&self.pole0, &self.pole1, &self.breaking]
            .into_iter()
            .flatten()
        {
            for mut c in f.leg_classes(self.model.fields()).unwrap() {
                c.sort();
                out.insert(c);
            }
        }
        out.into_iter().collect()
    }

    fn laurent(
        &self,
        class: &[String],
        fp: &Fingerprinter,
        names: &[String],
        samples: &Samples,
    ) -> Result<ParametricLaurent, MatchingError> {
        assert_eq!(names, self.space.names());
        let f = fp.field();
        let n = samples.n();
        let mut out = ParametricLaurent::zero(1, f.clone(), n);
        let g = ghost_number(self.model, class)?;
        let pole = if g == 0 { &self.pole0 } else { &self.pole1 };
        let mut add = |e: Vec<i64>, key: Key, v: Vec<u64>| {
            let lau = Laurent::new(1, f.clone(), n, BTreeMap::from([(key, v)]), false).unwrap();
            out.add_term(e, lau).unwrap();
        };
        if let Some(p) = pole {
            for (e, v) in self.rows(p, fp, samples) {
                add(e, (0, 1), v.iter().map(|x| f.neg(*x)).collect());
            }
        }
        if let Some(x) = &self.breaking {
            for (e, v) in self.rows(x, fp, samples) {
                add(e, (1, 1), v);
            }
        }
        Ok(out)
    }
}

/// Every one-loop graph with ONE vertex (its two loop slots joined by a
/// propagator, every other slot an external leg) and the external legs
/// `external`: `(Delta_1?, vertex fields, loop slot a, loop slot b)`, each
/// unordered pair of loop slots once. For a one-leg class these are all its
/// one-loop 1PI graphs (each vertex of such a graph carries an external leg).
pub fn single_vertex_graphs(
    model: &Model,
    external: &[String],
    breaking: usize,
) -> Vec<(bool, Vec<String>, String, String)> {
    use feynkit_renorm::brst::Brst;
    let fields = model.fields();
    let brst = Brst::new(model);
    let pairs: std::collections::BTreeSet<(String, String)> =
        feynkit_renorm::rules::propagators(model, brst.action().unwrap())
            .unwrap()
            .into_iter()
            .flat_map(|p| {
                let (x, y) = p.fields;
                [(x.clone(), y.clone()), (y, x)]
            })
            .collect();
    let mut ext = external.to_vec();
    ext.sort();
    let mut out = Vec::new();
    for (f, delta) in [
        (brst.action().unwrap(), false),
        (brst.breaking().unwrap(), true),
    ] {
        if usize::from(delta) != breaking {
            continue;
        }
        for mut c in f.leg_classes(fields).unwrap() {
            c.sort();
            for i in 0..c.len() {
                for j in i + 1..c.len() {
                    let (a, b) = (&c[i], &c[j]);
                    if fields.field(a).unwrap().is_source()
                        || !pairs.contains(&(a.clone(), b.clone()))
                    {
                        continue;
                    }
                    let mut rest: Vec<String> = c
                        .iter()
                        .enumerate()
                        .filter(|(k, _)| *k != i && *k != j)
                        .map(|(_, x)| x.clone())
                        .collect();
                    rest.sort();
                    let g = (delta, c.clone(), a.clone(), b.clone());
                    if rest == ext && !out.contains(&g) {
                        out.push(g);
                    }
                }
            }
        }
    }
    out
}

/// The parameters (other than the gauge parameter `xi`, dimensionless) in
/// the propagator `<a b>` of the port's action `S_0`: empty for a massless
/// propagator without a dimensionful parameter; an error when the action
/// has no such propagator. Read from the propagator itself (structure), not
/// from a mass field of a model file.
pub fn propagator_parameters(model: &Model, a: &str, b: &str) -> Result<Vec<String>, String> {
    use feynkit_renorm::brst::Brst;
    use symbolica::atom::AtomCore;
    let brst = Brst::new(model);
    let props = feynkit_renorm::rules::propagators(model, brst.action().unwrap())
        .map_err(|e| e.to_string())?;
    let p = props
        .iter()
        .find(|p| (p.fields.0 == a && p.fields.1 == b) || (p.fields.0 == b && p.fields.1 == a))
        .ok_or_else(|| format!("no propagator <{a} {b}> in S_0"))?;
    let mut names: Vec<String> = model
        .spec()
        .parameters
        .iter()
        .map(|q| q.name.clone())
        .chain(
            model
                .group()
                .factors()
                .iter()
                .map(|f| f.coupling().to_owned()),
        )
        .collect();
    names.sort();
    names.dedup();
    Ok(names
        .into_iter()
        .filter(|n| n != "xi")
        .filter(|n| {
            feynkit_renorm::functional::parameter(model, n)
                .is_ok_and(|s| p.value.contains_symbol(s))
        })
        .collect())
}
