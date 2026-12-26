//! The independent check by explicit matrices: a structure text is evaluated
//! directly (no split, no canonical form) with the port's explicit
//! representation ([`crate::fingerprint::Representation`]: Dirac matrices in
//! `D` dimensions, `gamma5 = i gamma^0 gamma^1 gamma^2 gamma^3`, barred and
//! hatted directions, `eps^{0123} = +1`) over `GF(p)`, every open Lorentz
//! index contracted with a random vector, every open spinor index with a
//! random spinor, momenta and parameters random (no momentum conservation).
//! Two rules equal as objects give equal numbers on every sample; a
//! difference is caught with probability at least `1 - deg/p` per sample.

use std::collections::BTreeMap;

use crate::exact::PrimeField;
use crate::fingerprint::{Metric, Representation};

use super::lorentz::{FILE_EPSILON_SIGN, Factor, MatKind, Name, Sp, parse_product, split_top};
use super::num::Q;
use super::poly::Poly;

/// A dense tensor over `GF(p)` with labelled axes.
#[derive(Clone, Debug)]
struct T {
    labels: Vec<u32>,
    dims: Vec<usize>,
    data: Vec<u64>,
}

impl T {
    fn scalar(v: u64) -> T {
        T {
            labels: vec![],
            dims: vec![],
            data: vec![v],
        }
    }
}

fn contract(f: &PrimeField, a: &T, b: &T) -> T {
    let shared: Vec<u32> = a
        .labels
        .iter()
        .copied()
        .filter(|l| b.labels.contains(l))
        .collect();
    let mut out_labels = Vec::new();
    let mut out_dims = Vec::new();
    for (l, d) in a
        .labels
        .iter()
        .zip(&a.dims)
        .chain(b.labels.iter().zip(&b.dims))
    {
        if !shared.contains(l) && !out_labels.contains(l) {
            out_labels.push(*l);
            out_dims.push(*d);
        }
    }
    let dim_of = |l: u32| -> usize {
        a.labels
            .iter()
            .position(|x| *x == l)
            .map(|i| a.dims[i])
            .unwrap_or_else(|| b.dims[b.labels.iter().position(|x| *x == l).unwrap()])
    };
    let all: Vec<u32> = out_labels.iter().chain(shared.iter()).copied().collect();
    let all_dims: Vec<usize> = all.iter().map(|l| dim_of(*l)).collect();
    let strides = |t: &T| -> Vec<usize> {
        // stride of every label of `all` in t (0 if absent)
        let mut st = vec![0usize; all.len()];
        let mut s = 1usize;
        let mut per = vec![0usize; t.labels.len()];
        for i in (0..t.labels.len()).rev() {
            per[i] = s;
            s *= t.dims[i];
        }
        for (j, l) in all.iter().enumerate() {
            if let Some(i) = t.labels.iter().position(|x| x == l) {
                st[j] = per[i];
            }
        }
        st
    };
    let sa = strides(a);
    let sb = strides(b);
    let n_out: usize = out_dims.iter().product();
    let n_sh: usize = all_dims[out_labels.len()..].iter().product();
    let mut data = vec![0u64; n_out.max(1)];
    let mut idx = vec![0usize; all.len()];
    for (o, slot) in data.iter_mut().enumerate() {
        // decode o into the out part of idx
        let mut r = o;
        for j in (0..out_labels.len()).rev() {
            idx[j] = r % all_dims[j];
            r /= all_dims[j];
        }
        let mut acc = 0u64;
        for s in 0..n_sh.max(1) {
            let mut r = s;
            for j in (out_labels.len()..all.len()).rev() {
                idx[j] = r % all_dims[j];
                r /= all_dims[j];
            }
            let ia: usize = idx.iter().zip(&sa).map(|(i, s)| i * s).sum();
            let ib: usize = idx.iter().zip(&sb).map(|(i, s)| i * s).sum();
            let (x, y) = (a.data[ia], b.data[ib]);
            if x != 0 && y != 0 {
                acc = f.add(acc, f.mul(x, y));
            }
        }
        *slot = acc;
    }
    T {
        labels: out_labels,
        dims: out_dims,
        data,
    }
}

fn contract_all(f: &PrimeField, mut ts: Vec<T>) -> u64 {
    while ts.len() > 1 {
        // contract the pair sharing a label with the smallest result
        let mut best: Option<(usize, usize, usize)> = None;
        for i in 0..ts.len() {
            for j in i + 1..ts.len() {
                if !ts[i].labels.iter().any(|l| ts[j].labels.contains(l)) {
                    continue;
                }
                let size: usize = ts[i]
                    .labels
                    .iter()
                    .zip(&ts[i].dims)
                    .chain(ts[j].labels.iter().zip(&ts[j].dims))
                    .filter(|(l, _)| !(ts[i].labels.contains(l) && ts[j].labels.contains(l)))
                    .map(|(_, d)| *d)
                    .product();
                if best.is_none_or(|b| size < b.2) {
                    best = Some((i, j, size));
                }
            }
        }
        let (i, j) = match best {
            Some((i, j, _)) => (i, j),
            None => (0, 1),
        };
        let b = ts.remove(j);
        let a = ts.remove(i);
        ts.push(contract(f, &a, &b));
    }
    let t = ts.pop().unwrap_or(T::scalar(1));
    assert!(t.labels.is_empty(), "open labels left");
    t.data[0]
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn nonzero(&mut self, p: u64) -> u64 {
        loop {
            let v = self.next() % p;
            if v != 0 {
                return v;
            }
        }
    }
}

/// One sample: a representation and random data.
pub struct Sample {
    rep: Representation,
    legs: BTreeMap<usize, Vec<u64>>,
    spinors: BTreeMap<usize, Vec<u64>>,
    momenta: BTreeMap<usize, Vec<u64>>,
    values: std::sync::Mutex<(Rng, BTreeMap<String, u64>)>,
}

impl Sample {
    /// A sample in dimension `d` (even, `>= 6`) over `field`, from `seed`,
    /// for vertices of up to `legs` legs.
    pub fn new(field: PrimeField, d: usize, seed: u64, legs: usize) -> Result<Sample, String> {
        let rep = Representation::new(field.clone(), d).map_err(|e| e.to_string())?;
        let p = field.p();
        let mut rng = Rng(seed ^ (d as u64) << 32);
        let s = rep.spinor_dim();
        let mut vec = |n: usize| -> Vec<u64> { (0..n).map(|_| rng.nonzero(p)).collect() };
        let legs_v = (1..=legs).map(|k| (k, vec(d))).collect();
        let spin_v = (1..=legs).map(|k| (k, vec(s))).collect();
        let mom = (1..=legs).map(|k| (k, vec(d))).collect();
        Ok(Sample {
            rep,
            legs: legs_v,
            spinors: spin_v,
            momenta: mom,
            values: std::sync::Mutex::new((Rng(seed.wrapping_mul(31) ^ 7), BTreeMap::new())),
        })
    }

    /// A sample on GIVEN data (no draw): the representation `rep` and, per leg (one-based), its Lorentz vector, its
    /// spinor and its momentum (each of the representation's dimension; a leg without one is absent from that map).
    /// The parameters of [`Sample::poly`] are drawn from `seed` as in [`Sample::new`]. Used by M13-ng
    /// ([`crate::m13_ng::values`]) to evaluate a printed structure on the data of a fingerprint sample (conserved
    /// momenta).
    pub fn from_data(
        rep: Representation,
        legs: BTreeMap<usize, Vec<u64>>,
        spinors: BTreeMap<usize, Vec<u64>>,
        momenta: BTreeMap<usize, Vec<u64>>,
        seed: u64,
    ) -> Sample {
        Sample {
            rep,
            legs,
            spinors,
            momenta,
            values: std::sync::Mutex::new((Rng(seed.wrapping_mul(31) ^ 7), BTreeMap::new())),
        }
    }

    /// The field of the sample.
    pub fn field(&self) -> &PrimeField {
        self.rep.field()
    }

    fn q(&self, c: &Q) -> Result<u64, String> {
        self.rep.complex(&c.re, &c.im).map_err(|e| e.to_string())
    }

    fn value(&self, sym: &str) -> u64 {
        let p = self.field().p();
        let mut g = self.values.lock().unwrap();
        if let Some(v) = g.1.get(sym) {
            return *v;
        }
        let v = g.0.nonzero(p);
        g.1.insert(sym.to_owned(), v);
        v
    }

    /// A coupling polynomial at the sample's random parameter values.
    pub fn poly(&self, p: &Poly) -> Result<u64, String> {
        let f = self.field();
        let mut tot = 0;
        for (m, c) in p {
            let mut v = self.q(c)?;
            for (s, e) in m {
                let x = self.value(s);
                let x = if *e < 0 {
                    f.inv(x).map_err(|e| e.to_string())?
                } else {
                    x
                };
                v = f.mul(v, f.pow(x, e.unsigned_abs()));
            }
            tot = f.add(tot, v);
        }
        Ok(tot)
    }

    /// A structure text, evaluated directly.
    pub fn structure(&self, text: &str) -> Result<u64, String> {
        let f = self.field().clone();
        let d = self.rep.dimension();
        let s = self.rep.spinor_dim();
        let mut total = 0;
        for term in split_top(text.trim(), '+') {
            let (coef, fs) = parse_product(&term)?;
            let mut ts: Vec<T> = vec![T::scalar(self.q(&coef)?)];
            let mut next = 0u32;
            let mut fresh = || {
                next += 1;
                next
            };
            let mut lor: BTreeMap<Name, Vec<u32>> = BTreeMap::new();
            let mut spi: BTreeMap<Name, u32> = BTreeMap::new();
            let mut masks: Vec<T> = Vec::new();
            // a Lorentz occurrence: a fresh label, its mask, recorded under its name
            let occ = |ix: &super::lorentz::Ix,
                       fresh: &mut dyn FnMut() -> u32,
                       masks: &mut Vec<T>,
                       lor: &mut BTreeMap<Name, Vec<u32>>|
             -> u32 {
                let l = fresh();
                let target = match ix.mark {
                    None => l,
                    Some(sp) => {
                        let l2 = fresh();
                        let m = if sp == Sp::B {
                            self.rep.bar()
                        } else {
                            self.rep.hat()
                        };
                        let mut data = vec![0u64; d * d];
                        for i in 0..d {
                            data[i * d + i] = m[i];
                        }
                        masks.push(T {
                            labels: vec![l, l2],
                            dims: vec![d, d],
                            data,
                        });
                        l2
                    }
                };
                lor.entry(ix.name).or_default().push(target);
                l
            };
            let spl = |n: Name,
                       fresh: &mut dyn FnMut() -> u32,
                       spi: &mut BTreeMap<Name, u32>|
             -> u32 { *spi.entry(n).or_insert_with(fresh) };
            for fct in &fs {
                match fct {
                    Factor::P(ix, k) => {
                        let l = occ(ix, &mut fresh, &mut masks, &mut lor);
                        let p = self
                            .momenta
                            .get(k)
                            .ok_or("momentum of a leg beyond the sample")?
                            .clone();
                        ts.push(T {
                            labels: vec![l],
                            dims: vec![d],
                            data: p,
                        });
                    }
                    Factor::Metric(a, b) => {
                        let la = occ(a, &mut fresh, &mut masks, &mut lor);
                        let lb = occ(b, &mut fresh, &mut masks, &mut lor);
                        let g = self.rep.metric_tensor(Metric::Full);
                        ts.push(T {
                            labels: vec![la, lb],
                            dims: vec![d, d],
                            data: g.data().to_vec(),
                        });
                    }
                    Factor::Epsilon(ix) => {
                        let ls: Vec<u32> = ix
                            .iter()
                            .map(|i| occ(i, &mut fresh, &mut masks, &mut lor))
                            .collect();
                        let sign = if FILE_EPSILON_SIGN < 0 { f.p() - 1 } else { 1 };
                        let data = self
                            .rep
                            .eps()
                            .data()
                            .iter()
                            .map(|x| f.mul(*x, sign))
                            .collect();
                        ts.push(T {
                            labels: ls,
                            dims: vec![d; 4],
                            data,
                        });
                    }
                    Factor::Gamma(ix, r, c) => {
                        let l = occ(ix, &mut fresh, &mut masks, &mut lor);
                        let lr = spl(*r, &mut fresh, &mut spi);
                        let lc = spl(*c, &mut fresh, &mut spi);
                        ts.push(T {
                            labels: vec![l, lr, lc],
                            dims: vec![d, s, s],
                            data: self.rep.gamma().data().to_vec(),
                        });
                    }
                    Factor::Mat(k, r, c) => {
                        let lr = spl(*r, &mut fresh, &mut spi);
                        let lc = spl(*c, &mut fresh, &mut spi);
                        let data = match k {
                            MatKind::ProjM => self.rep.projectors().0.data().to_vec(),
                            MatKind::ProjP => self.rep.projectors().1.data().to_vec(),
                            MatKind::G5 => self.rep.gamma5().data().to_vec(),
                            MatKind::Id => (0..s * s).map(|i| u64::from(i / s == i % s)).collect(),
                        };
                        ts.push(T {
                            labels: vec![lr, lc],
                            dims: vec![s, s],
                            data,
                        });
                    }
                }
            }
            ts.extend(masks);
            // pairs of a summed Lorentz index: the lower metric; open indices: the leg's vector
            let metric = self.rep.metric().to_vec();
            for (n, ls) in &lor {
                match n {
                    Name::D(_) => {
                        if ls.len() != 2 {
                            return Err(format!("summed index {n:?} occurs {} times", ls.len()));
                        }
                        let mut data = vec![0u64; d * d];
                        for i in 0..d {
                            data[i * d + i] = metric[i];
                        }
                        ts.push(T {
                            labels: vec![ls[0], ls[1]],
                            dims: vec![d, d],
                            data,
                        });
                    }
                    Name::E(k) => {
                        for l in ls {
                            let v = self.legs.get(k).ok_or("leg beyond the sample")?.clone();
                            ts.push(T {
                                labels: vec![*l],
                                dims: vec![d],
                                data: v,
                            });
                        }
                    }
                }
            }
            for (n, l) in &spi {
                if let Name::E(k) = n {
                    let v = self.spinors.get(k).ok_or("leg beyond the sample")?.clone();
                    ts.push(T {
                        labels: vec![*l],
                        dims: vec![s],
                        data: v,
                    });
                }
            }
            total = f.add(total, contract_all(&f, ts));
        }
        Ok(total)
    }
}
