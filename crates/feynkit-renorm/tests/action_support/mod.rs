//! Shared support of the integration tests of the action and BRST (`action`, `brst`, `quadratic`,
//! `rules`, `split`): equality and zero tests of local functionals by exact
//! fingerprints in explicit dimensions, and the gluing oracle of `S_q`.
//!
//! The gluing oracle (report eq:m-glue; the oracle's `tests/test_sq.py`,
//! function `glue`) builds the vertex function of `S_q(A, B)` from vertex
//! functions of `A` and `B` only: for every pair `(X, X^*)` and every split of
//! the legs into `J` (glued to the source side) and `I` (field side), order
//! kept, `V^A(X^*, J)` (source leg first, incoming momentum `-k`) times
//! `V^B(X, I)` (momentum `k = sum_J p_j`), the glued legs carrying the same
//! labels, times the pair sign and the sign of the permutation of the odd legs.
//! It never calls `functional_derivative`, `quadratic_bilinear` or
//! `Brst::pairs`: its pair signs are read off `L_ext` here
//! ([`independent_pairs`]).
#![allow(dead_code)]

use std::collections::{BTreeMap, BTreeSet};

use feynkit_renorm::{
    brst::Brst,
    exact::PrimeField,
    fingerprint::Fingerprinter,
    functional::{Density, Leg, LocalFunctional, Occurrence, fresh, heads, labels_in},
    spec::Model,
};
use symbolica::atom::{Atom, AtomCore, AtomView};

/// Samples per class of the tests' zero tests.
pub const SAMPLES: usize = 3;

/// `f` vanishes (up to integration by parts) in every dimension of `dims`.
pub fn zero_in(model: &Model, f: &LocalFunctional, dims: &[usize]) -> bool {
    dims.iter().all(|&d| {
        Fingerprinter::new(model, PrimeField::standard(), d)
            .unwrap()
            .vanishes(f, SAMPLES, 0)
            .unwrap()
    })
}

/// `a == b` as functionals in every dimension of `dims`.
pub fn equal_in(model: &Model, a: &LocalFunctional, b: &LocalFunctional, dims: &[usize]) -> bool {
    let difference = LocalFunctional::integrate(a.density() - b.density()).unwrap();
    zero_in(model, &difference, dims)
}

/// The leg classes on which `f` does not vanish in some dimension of `dims`.
pub fn nonzero_classes(model: &Model, f: &LocalFunctional, dims: &[usize]) -> Vec<Vec<String>> {
    let fields = model.fields();
    f.leg_classes(fields)
        .unwrap()
        .into_iter()
        .filter(|c| {
            let piece = LocalFunctional::integrate(f.density().restricted(c).unwrap()).unwrap();
            !zero_in(model, &piece, dims)
        })
        .collect()
}

/// The functional made of the monomials of `f` whose field list satisfies `keep`.
pub fn part(model: &Model, f: &LocalFunctional, keep: impl Fn(&[&str]) -> bool) -> LocalFunctional {
    let monomials: Vec<_> = f
        .density()
        .monomials()
        .unwrap()
        .into_iter()
        .filter(|m| keep(&m.fields()))
        .collect();
    LocalFunctional::integrate(Density::from_monomials(model.fields(), monomials).unwrap()).unwrap()
}

/// `int c * occ_1 ... occ_n` as a local functional.
pub fn monomial(model: &Model, c: Atom, occurrences: Vec<Occurrence>) -> LocalFunctional {
    LocalFunctional::integrate(Density::monomial(model.fields(), c, occurrences).unwrap()).unwrap()
}

/// `f` scaled by `c`.
pub fn scaled(model: &Model, f: &LocalFunctional, c: &Atom) -> LocalFunctional {
    LocalFunctional::integrate(f.density().scale(model.fields(), c).unwrap()).unwrap()
}

/// `sum_k c_k f_k`.
pub fn combination(model: &Model, parts: &[(Atom, &LocalFunctional)]) -> LocalFunctional {
    let mut total = Density::zero();
    for (c, f) in parts {
        total = &total + &f.density().scale(model.fields(), c).unwrap();
    }
    LocalFunctional::integrate(total).unwrap()
}

/// A pair of the gluing oracle: field, source, sign with a left derivative on the source.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GluePair {
    pub field: String,
    pub source: String,
    pub sign: i64,
}

/// The pair signs read off `L_ext` (not from `Brst::pairs`): the part of `L_ext`
/// with the source `X^*` equals `s_X int X^* (s X)`, `X^*` leftmost, decided by
/// the zero test of `L_ext|_{X^*} -+ probe`. For `s X = 0` the gauge-fermion
/// term `kappa int X^* X` gives `s_X = (-1)^{|X^*|} kappa`.
pub fn independent_pairs(model: &Model, brst: &Brst) -> Vec<GluePair> {
    let f = model.fields();
    let mut out = Vec::new();
    for info in f {
        let Some(src) = info.source.clone() else {
            continue;
        };
        let labels: Vec<Atom> = info.slots.iter().map(|s| fresh(&s.space)).collect();
        let variation = brst.variation(&info.name, &labels).unwrap();
        let has = |fs: &[&str]| fs.contains(&src.as_str());
        let probe_occ = Occurrence::new(&src, labels.clone());
        let (mine, probe) = if !variation.is_zero() {
            let probe = Density::monomial(f, Atom::num(1), vec![probe_occ]).unwrap();
            (
                part(model, brst.external().unwrap(), has),
                LocalFunctional::integrate(probe.product(f, &variation).unwrap()).unwrap(),
            )
        } else {
            (
                part(model, brst.gauge_fermion_sources().unwrap(), has),
                monomial(
                    model,
                    Atom::num(1),
                    vec![probe_occ, Occurrence::new(&info.name, labels.clone())],
                ),
            )
        };
        let plus = zero_in(
            model,
            &LocalFunctional::integrate(mine.density() - probe.density()).unwrap(),
            &[4, 6, 8],
        );
        let minus = zero_in(
            model,
            &LocalFunctional::integrate(mine.density() + probe.density()).unwrap(),
            &[4, 6, 8],
        );
        assert!(plus != minus, "L_ext is not +- int {src} s {}", info.name);
        let mut sign = if plus { 1 } else { -1 };
        if variation.is_zero() && f.field(&src).unwrap().odd {
            sign = -sign;
        }
        out.push(GluePair {
            field: info.name.clone(),
            source: src,
            sign,
        });
    }
    out
}

fn perm_sign(seq: &[usize]) -> i64 {
    let mut sign = 1;
    for i in 0..seq.len() {
        for j in i + 1..seq.len() {
            if seq[i] > seq[j] {
                sign = -sign;
            }
        }
    }
    sign
}

/// The class pieces of a functional by the sorted list of its fields.
pub struct Pieces(pub BTreeMap<Vec<String>, LocalFunctional>);

impl Pieces {
    pub fn new(f: &LocalFunctional) -> Self {
        let mut out = BTreeMap::new();
        for (class, piece) in f.by_class().unwrap() {
            let mut key = class.clone();
            key.sort();
            out.insert(key, piece);
        }
        Pieces(out)
    }

    fn get(&self, fields: &[&str]) -> Option<&LocalFunctional> {
        let mut key: Vec<String> = fields.iter().map(|s| s.to_string()).collect();
        key.sort();
        self.0.get(&key)
    }
}

/// Replace `p(k, x)` by `f(x)`.
pub fn replace_momentum(expr: &Atom, k: i64, f: impl Fn(AtomView) -> Atom) -> Atom {
    let h = heads();
    expr.replace_map(|view, _, out| {
        let AtomView::Fun(fun) = view else { return };
        if fun.get_symbol() != h.p || fun.get_nargs() != 2 {
            return;
        }
        let args: Vec<AtomView> = fun.iter().collect();
        if let AtomView::Num(_) = args[0]
            && args[0] == Atom::num(k).as_view()
        {
            **out = f(args[1]);
        }
    })
}

/// `V_{S_q(A, B)}` on `legs` by the gluing rule (module documentation); the
/// coefficients may contain formal symbols.
pub fn glue(model: &Model, pairs: &[GluePair], a: &Pieces, b: &Pieces, legs: &[Leg]) -> Atom {
    let fields = model.fields();
    let h = heads();
    let n = legs.len();
    let odd: Vec<bool> = legs
        .iter()
        .map(|l| fields.field(&l.field).unwrap().odd)
        .collect();
    let mut total = Atom::Zero;
    for pr in pairs {
        for mask in 0..(1u32 << n) {
            let js: Vec<usize> = (0..n).filter(|i| mask & (1 << i) != 0).collect();
            let fs: Vec<usize> = (0..n).filter(|i| mask & (1 << i) == 0).collect();
            let mut ca: Vec<&str> = vec![pr.source.as_str()];
            ca.extend(js.iter().map(|&i| legs[i].field.as_str()));
            let mut cb: Vec<&str> = vec![pr.field.as_str()];
            cb.extend(fs.iter().map(|&i| legs[i].field.as_str()));
            let (Some(pa), Some(pb)) = (a.get(&ca), b.get(&cb)) else {
                continue;
            };
            let labels: Vec<Atom> = fields
                .field(&pr.source)
                .unwrap()
                .slots
                .iter()
                .map(|s| fresh(&s.space))
                .collect();
            let src = Leg {
                field: pr.source.clone(),
                labels: labels.clone(),
                momentum: 97,
            };
            let fld = Leg {
                field: pr.field.clone(),
                labels,
                momentum: 98,
            };
            let mut la = vec![src];
            la.extend(js.iter().map(|&i| legs[i].clone()));
            let mut lb = vec![fld];
            lb.extend(fs.iter().map(|&i| legs[i].clone()));
            let va = pa.vertex_function(fields, &la, false).unwrap();
            let vb = pb.vertex_function(fields, &lb, false).unwrap();
            let k = |mu: AtomView| -> Atom {
                js.iter()
                    .map(|&i| h.p.call((legs[i].momentum as i64, mu)))
                    .sum::<Atom>()
            };
            let va = replace_momentum(&va, 97, |mu| -k(mu));
            let vb = replace_momentum(&vb, 98, k);
            let order: Vec<usize> = js.iter().chain(&fs).copied().filter(|&i| odd[i]).collect();
            total += (va * vb).expand() * Atom::num(pr.sign * perm_sign(&order));
        }
    }
    total
}

/// Every leg class (sorted names) that the gluing of `a` (source side) and `b`
/// (field side) can reach.
pub fn glue_classes(pairs: &[GluePair], a: &Pieces, b: &Pieces) -> BTreeSet<Vec<String>> {
    let mut out = BTreeSet::new();
    for pr in pairs {
        for ca in a.0.keys() {
            let Some(pos) = ca.iter().position(|x| *x == pr.source) else {
                continue;
            };
            let mut rest_a = ca.clone();
            rest_a.remove(pos);
            for cb in b.0.keys() {
                let Some(pos) = cb.iter().position(|x| *x == pr.field) else {
                    continue;
                };
                let mut rest = cb.clone();
                rest.remove(pos);
                rest.extend(rest_a.iter().cloned());
                if !rest.is_empty() {
                    rest.sort();
                    out.insert(rest);
                }
            }
        }
    }
    out
}

/// The class (sorted names) in the field order of the table.
pub fn in_field_order(model: &Model, class: &[String]) -> Vec<String> {
    let mut v = class.to_vec();
    v.sort_by_key(|x| model.fields().order(x).unwrap());
    v
}

/// No label of `expr` is left open but those of `legs` (a check that the glue contracted every glued slot).
pub fn only_leg_labels(expr: &Atom, legs: &[Leg]) -> bool {
    let open: BTreeSet<Atom> = legs.iter().flat_map(|l| l.labels.iter().cloned()).collect();
    feynkit_renorm::functional::free_labels(expr.expand().as_view())
        .iter()
        .all(|l| open.contains(l))
        && !labels_in(expr.as_view()).is_empty()
}
