//! The SM back end: values, the class basis with its completeness, the projection of every decoration's network
//! with its residual, and the reconstruction of the exact coordinates. Arithmetic: `GF(p)` in the primes of
//! `exact::PrimeSequence::standard`, every embedding (both signs of `i`; with an SU(3) group both signs of `sqrt
//! 3`), reconstruction confirmed by one more prime (the `arithmetic` text of [`super::formats`]). Every refusal is
//! by name ([`NetRefusal`]). In a model with a group of kind `flavour` the class's generation slots are not
//! projected: every term is split by [`super::flavour::FlavourCtx::split`] into its gauge part (projected as
//! above) and its flavour factor, which keys the coordinates beside the unbound dimension monomial ([`CoordKey`]).
#![allow(clippy::needless_range_loop)]

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, Mutex};

use symbolica::atom::{Atom, AtomView};

use super::build::{GraphNets, NetModel, NetRefusal, refuse};
use super::contract::{Arr, contract};
use super::flavour::{FlavourCtx, flavour_spaces};
use super::formats::{
    Basis, BasisElement, BasisFactor, BasisGroup, BasisTerm, ClassLeg, Coordinate, CoordinatesLine, LabelRef,
    Residual,
};
use crate::exact::{ExactError, FieldArray, PrimeField, PrimeSequence, reconstruct_rationals_over};
use crate::fields::Space;
use crate::fingerprint::ISign;
use crate::functional::{heads, label as port_label};
use crate::groups::explicit::GroupEvaluator;
use crate::groups::{GaugeFactor, GaugeGroup, Rep};
use crate::index_model::canon::CanonicalNetwork;
use crate::index_model::values::concrete_tables;
use crate::index_model::{ExplicitTerm, GroupKind as BlockGroupKind, Head, Label, OpenLabel, Qi};

/// The most primes a reconstruction may use (the last one confirming).
pub const MAX_PRIMES: usize = 8;

/// An embedding of the number field of the values into `GF(p)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Emb {
    /// `i -> -i` (the complex conjugate tables).
    pub conj_i: bool,
    /// `sqrt 3 -> -sqrt 3` (SU(3) only).
    pub flip_s3: bool,
}

/// One group of a class: its open slots.
#[derive(Clone, Debug)]
pub struct GroupSpec {
    /// The group's name.
    pub name: String,
    /// `n` of SU(n).
    pub n: usize,
    /// `fr/groups`' factor.
    pub factor: GaugeFactor,
    /// Its adjoint space.
    pub adjoint: String,
    /// The class's open slots in this group: (leg, slot, rep).
    pub slots: Vec<(u32, u32, Rep)>,
}

impl GroupSpec {
    fn open(&self) -> Vec<Label> {
        self.slots
            .iter()
            .map(|(leg, slot, _)| Label::Open(OpenLabel { leg: *leg, slot: *slot }))
            .collect()
    }

    fn dim(&self, rep: &Rep) -> usize {
        match rep {
            Rep::Adjoint => self.n * self.n - 1,
            _ => self.n,
        }
    }

    fn components(&self) -> usize {
        self.slots.iter().map(|(_, _, r)| self.dim(r)).product()
    }
}

/// A projection error: a refusal or an arithmetic error of the reconstruction.
#[derive(Debug)]
enum PErr {
    Exact(ExactError),
    Refuse(NetRefusal),
}

impl From<ExactError> for PErr {
    fn from(e: ExactError) -> Self {
        PErr::Exact(e)
    }
}

impl From<NetRefusal> for PErr {
    fn from(e: NetRefusal) -> Self {
        PErr::Refuse(e)
    }
}

fn perr_to_refusal(e: PErr, graph: &str) -> NetRefusal {
    match e {
        PErr::Refuse(r) => r,
        PErr::Exact(ExactError::Unstable(n)) => refuse(
            "reconstruction",
            graph,
            format!("no reconstruction confirmed within {n} primes"),
        ),
        PErr::Exact(e) => refuse("arithmetic", graph, e.to_string()),
    }
}

fn arr_of(fa: &FieldArray) -> Arr {
    Arr {
        dims: fa.shape().to_vec(),
        data: fa.data().to_vec(),
    }
}

/// Negates the entries whose index on the axes `axes` equals `index` an odd number of times (the `sqrt 3`
/// conjugation of SU(3) tables: the adjoint component of the last diagonal generator negated on every adjoint slot).
fn flip(field: &PrimeField, a: &Arr, axes: &[usize], index: usize) -> Arr {
    let mut out = a.clone();
    if axes.is_empty() {
        return out;
    }
    let n = a.dims.len();
    let mut idx = vec![0usize; n];
    for k in 0..a.data.len() {
        if axes.iter().filter(|ax| idx[**ax] == index).count() % 2 == 1 {
            out.data[k] = field.neg(a.data[k]);
        }
        for ax in (0..n).rev() {
            idx[ax] += 1;
            if idx[ax] < a.dims[ax] {
                break;
            }
            idx[ax] = 0;
        }
    }
    out
}

fn identity(n: usize) -> Arr {
    let mut a = Arr::zeros(&[n, n]);
    for k in 0..n {
        a.data[k * n + k] = 1;
    }
    a
}

/// The tables of one prime field in every embedding, the class basis evaluated there.
pub struct FieldCtx {
    /// The field.
    pub field: PrimeField,
    /// Per embedding: declared tensor -> table.
    pub declared: Vec<BTreeMap<String, Arr>>,
    /// Per embedding: group -> T table `[adj, n, n]`.
    pub port_t: Vec<BTreeMap<String, Arr>>,
    /// Per embedding: group -> f table.
    pub port_f: Vec<BTreeMap<String, Arr>>,
    /// group -> the Levi-Civita table.
    pub port_eps: BTreeMap<String, Arr>,
    /// Per embedding: the image of `i`.
    pub i_img: Vec<u64>,
    /// space -> dimension.
    pub dims: BTreeMap<String, usize>,
    /// Per group, per embedding: the chosen elements evaluated.
    chosen_vals: Vec<Vec<Vec<Arr>>>,
    /// Per group, per embedding: the inverse Gram matrix.
    gram_inv: Vec<Vec<Vec<Vec<u64>>>>,
    /// Per group, per embedding: the Gram matrix.
    gram: Vec<Vec<Vec<Vec<u64>>>>,
}

/// The key of a coordinate beside `j`: the unbound dimension monomial and, in a model with a flavour group, the
/// canonical text of the flavour factor (`None` without a flavour group).
pub type CoordKey = (BTreeMap<String, u32>, Option<String>);

/// The projector of one class: its groups, its basis (sealed), the field contexts.
pub struct ClassProjector<'a> {
    m: &'a NetModel,
    class: String,
    concrete: String,
    /// The class's groups (in `index_model.groups` order).
    pub groups: Vec<GroupSpec>,
    embs: Vec<Emb>,
    /// Per group: the spanning set (port heads), each element with its exact coefficient.
    spanning: Vec<Vec<(Qi, Vec<BasisFactor>)>>,
    /// Per group: the indices of the chosen elements.
    chosen: Vec<Vec<usize>>,
    /// Per group: (null-space dimension, invariant count).
    counts: Vec<(usize, usize)>,
    cache: Mutex<BTreeMap<u64, Arc<FieldCtx>>>,
    /// SU(3) groups' adjoint spaces with the index of their `sqrt 3` generator.
    sqrt3: BTreeMap<String, usize>,
    /// The sealed basis.
    pub basis: Basis,
    /// The primes of each basis call, in call order (the request (8)): the selection, null space and counts in
    /// the first prime (`"select"`), then each group's exact Gram matrix over the primes its reconstruction drew
    /// (`"gram <group>"`). Written to `class_bases.jsonl` only on request
    /// ([`crate::networks::dotonly::Options::record_primes`]).
    pub basis_primes: Vec<(String, Vec<u64>)>,
    knobs: Knobs,
    /// The flavour reading of the class (a model with a flavour group).
    pub flavour: Option<FlavourCtx>,
}

/// PLANTED CONTROLS of the basis and the values (tests only; never set in production).
#[doc(hidden)]
#[derive(Clone, Debug, Default)]
pub struct Knobs {
    /// Remove chosen element `.1` of group `.0` from the basis (one invariant missing: completeness must refuse).
    pub drop_chosen: Option<(usize, usize)>,
    /// Add 1 to the first component of chosen element `.1` of group `.0` (invariance must refuse).
    pub perturb_chosen: Option<(usize, usize)>,
    /// Add 1 to the first entry of this declared tensor's table (a changed coefficient: rung Z must refuse).
    pub perturb_table: Option<String>,
}

fn rep_of(label: &str) -> Option<Rep> {
    match label {
        "A" => Some(Rep::Adjoint),
        "F" => Some(Rep::Fundamental),
        "Fbar" => Some(Rep::Antifundamental),
        _ => None,
    }
}

fn mat_inverse(field: &PrimeField, m: &[Vec<u64>]) -> Option<Vec<Vec<u64>>> {
    let n = m.len();
    let mut a: Vec<Vec<u64>> = m
        .iter()
        .enumerate()
        .map(|(i, r)| {
            let mut row = r.clone();
            row.extend((0..n).map(|j| u64::from(i == j)));
            row
        })
        .collect();
    for col in 0..n {
        let piv = (col..n).find(|r| a[*r][col] != 0)?;
        a.swap(col, piv);
        let inv = field.inv(a[col][col]).ok()?;
        for x in a[col].iter_mut() {
            *x = field.mul(*x, inv);
        }
        for r in 0..n {
            if r != col && a[r][col] != 0 {
                let f = a[r][col];
                let pivot_row = a[col].clone();
                for (x, y) in a[r].iter_mut().zip(&pivot_row) {
                    *x = field.sub(*x, field.mul(f, *y));
                }
            }
        }
    }
    Some(a.into_iter().map(|r| r[n..].to_vec()).collect())
}

/// Incremental row echelon: returns whether `v` was independent of the rows kept (and keeps it if so).
fn add_independent(field: &PrimeField, rows: &mut Vec<(usize, Vec<u64>)>, v: &[u64]) -> bool {
    let mut w = v.to_vec();
    for (piv, r) in rows.iter() {
        if w[*piv] != 0 {
            let f = w[*piv];
            for (x, y) in w.iter_mut().zip(r) {
                *x = field.sub(*x, field.mul(f, *y));
            }
        }
    }
    let Some(piv) = w.iter().position(|x| *x != 0) else { return false };
    let inv = field.inv(w[piv]).expect("non-zero");
    for x in w.iter_mut() {
        *x = field.mul(*x, inv);
    }
    // keep the stored rows reduced at the new pivot
    for (_, r) in rows.iter_mut() {
        if r[piv] != 0 {
            let f = r[piv];
            for (x, y) in r.iter_mut().zip(&w) {
                *x = field.sub(*x, field.mul(f, *y));
            }
        }
    }
    rows.push((piv, w));
    true
}

fn rank_mod(field: &PrimeField, mut rows: Vec<Vec<u64>>) -> usize {
    let ncols = rows.first().map_or(0, Vec::len);
    let mut rank = 0;
    for col in 0..ncols {
        let Some(piv) = (rank..rows.len()).find(|r| rows[*r][col] != 0) else { continue };
        rows.swap(rank, piv);
        let inv = field.inv(rows[rank][col]).expect("non-zero");
        let pr: Vec<u64> = rows[rank].iter().map(|x| field.mul(*x, inv)).collect();
        rows[rank] = pr.clone();
        for r in rank + 1..rows.len() {
            if rows[r][col] != 0 {
                let f = rows[r][col];
                for (x, y) in rows[r].iter_mut().zip(&pr) {
                    *x = field.sub(*x, field.mul(f, *y));
                }
            }
        }
        rank += 1;
    }
    rank
}

/// The dimension of the joint null space of the generators on the ordered-tuple space of `reps` (the count of
/// invariant tensors), by weights: invariants lie in the zero-weight subspace and are exactly its vectors
/// annihilated by the simple raising operators `E_{j,j+1}`. Every weight vector is checked to be one.
pub fn null_space_dimension(factor: &GaugeFactor, reps: &[Rep], field: &PrimeField) -> Result<usize, String> {
    let n = factor.n();
    let tf = factor.generators(&Rep::Fundamental, field).map_err(|e| e.to_string())?;
    let na = factor.dim_adjoint();
    let cartan: Vec<usize> = (0..na)
        .filter(|a| (0..n).all(|i| (0..n).all(|j| i == j || tf.get(&[*a, i, j]) == 0)))
        .collect();
    if cartan.len() != n - 1 {
        return Err(format!("{} diagonal generators, {} wanted", cartan.len(), n - 1));
    }
    // per rep: weight basis U (columns), its inverse, the weights
    struct WRep {
        d: usize,
        weights: Vec<Vec<u64>>,
        raise: Vec<Vec<Vec<u64>>>, // per simple root: matrix in the weight basis [out][in]
    }
    let mut cache: BTreeMap<String, WRep> = BTreeMap::new();
    for rep in reps {
        let key = rep.to_string();
        if cache.contains_key(&key) {
            continue;
        }
        let g = factor.generators(rep, field).map_err(|e| e.to_string())?;
        let d = g.shape()[1];
        // candidate weight vectors
        let mut cols: Vec<Vec<u64>> = Vec::new();
        if *rep == Rep::Adjoint {
            for j in 0..n {
                for k in 0..n {
                    if j != k {
                        // E_jk = sum_a c_a T^a, c_a = 2 (T_F^a)_{kj}
                        cols.push((0..na).map(|a| field.mul(2, tf.get(&[a, k, j]))).collect());
                    }
                }
            }
            for h in &cartan {
                cols.push((0..na).map(|a| u64::from(a == *h)).collect());
            }
        } else {
            for i in 0..d {
                cols.push((0..d).map(|j| u64::from(i == j)).collect());
            }
        }
        if cols.len() != d {
            return Err(format!("{key}: {} weight vectors for dimension {d}", cols.len()));
        }
        let apply = |a: usize, v: &[u64]| -> Vec<u64> {
            (0..d)
                .map(|i| {
                    (0..d).fold(0u64, |acc, j| field.add(acc, field.mul(g.get(&[a, i, j]), v[j])))
                })
                .collect()
        };
        let mut weights = Vec::with_capacity(d);
        for v in &cols {
            let mut w = Vec::new();
            for h in &cartan {
                let hv = apply(*h, v);
                let p = v.iter().position(|x| *x != 0).ok_or("a zero weight vector")?;
                let lambda = field.mul(hv[p], field.inv(v[p]).map_err(|e| e.to_string())?);
                if hv.iter().zip(v).any(|(x, y)| *x != field.mul(lambda, *y)) {
                    return Err(format!("{key}: a candidate is not a weight vector"));
                }
                w.push(lambda);
            }
            weights.push(w);
        }
        // U (columns = cols) and its inverse
        let u: Vec<Vec<u64>> = (0..d).map(|i| cols.iter().map(|c| c[i]).collect()).collect();
        let uinv = mat_inverse(field, &u).ok_or("the weight basis is singular")?;
        let mut raise = Vec::new();
        for j in 0..n - 1 {
            // E_{j,j+1}: c_a = 2 (T_F^a)_{j+1, j}
            let c: Vec<u64> = (0..na).map(|a| field.mul(2, tf.get(&[a, j + 1, j]))).collect();
            let x: Vec<Vec<u64>> = (0..d)
                .map(|r| {
                    (0..d)
                        .map(|s| (0..na).fold(0u64, |acc, a| field.add(acc, field.mul(c[a], g.get(&[a, r, s])))))
                        .collect()
                })
                .collect();
            // U^-1 X U
            let xu: Vec<Vec<u64>> = (0..d)
                .map(|r| (0..d).map(|s| (0..d).fold(0, |acc, t| field.add(acc, field.mul(x[r][t], u[t][s])))).collect())
                .collect();
            let m: Vec<Vec<u64>> = (0..d)
                .map(|r| (0..d).map(|s| (0..d).fold(0, |acc, t| field.add(acc, field.mul(uinv[r][t], xu[t][s])))).collect())
                .collect();
            raise.push(m);
        }
        cache.insert(key, WRep { d, weights, raise });
    }
    let wr: Vec<&WRep> = reps.iter().map(|r| &cache[&r.to_string()]).collect();
    let dims: Vec<usize> = wr.iter().map(|w| w.d).collect();
    let total: usize = dims.iter().product();
    let nc = cartan.len();
    // zero-weight tuples
    let mut zero: Vec<Vec<usize>> = Vec::new();
    let mut idx = vec![0usize; reps.len()];
    for _ in 0..total {
        let mut w = vec![0u64; nc];
        for (l, i) in idx.iter().enumerate() {
            for (c, x) in w.iter_mut().enumerate() {
                *x = field.add(*x, wr[l].weights[*i][c]);
            }
        }
        if w.iter().all(|x| *x == 0) {
            zero.push(idx.clone());
        }
        for k in (0..reps.len()).rev() {
            idx[k] += 1;
            if idx[k] < dims[k] {
                break;
            }
            idx[k] = 0;
        }
    }
    if zero.is_empty() {
        return Ok(0);
    }
    let mut rows: BTreeMap<(usize, Vec<usize>), Vec<u64>> = BTreeMap::new();
    let ncols = zero.len();
    for (c, t) in zero.iter().enumerate() {
        for root in 0..n - 1 {
            for (l, w) in wr.iter().enumerate() {
                let m = &w.raise[root];
                for (out_i, row) in m.iter().enumerate() {
                    let x = row[t[l]];
                    if x == 0 {
                        continue;
                    }
                    let mut out = t.clone();
                    out[l] = out_i;
                    let r = rows.entry((root, out)).or_insert_with(|| vec![0; ncols]);
                    r[c] = field.add(r[c], x);
                }
            }
        }
    }
    let rank = rank_mod(field, rows.into_values().collect());
    Ok(ncols - rank)
}

fn basis_factors_of(atom: &Atom, back: &BTreeMap<String, LabelRef>) -> Result<(Qi, Vec<BasisFactor>, String), String> {
    let h = heads();
    let mut coef = Qi::one();
    let mut factors = Vec::new();
    let mut sums: BTreeMap<String, u32> = BTreeMap::new();
    let views: Vec<AtomView<'_>> = match atom.as_view() {
        AtomView::Mul(m) => m.iter().collect(),
        v => vec![v],
    };
    for v in views {
        match v {
            AtomView::Num(_) => {
                let q = Qi::parse(&v.to_owned().to_string()).map_err(|e| e.to_string())?;
                coef = coef.mul(&q);
            }
            AtomView::Fun(f) => {
                let s = f.get_symbol();
                let head = if s == h.t {
                    "T"
                } else if s == h.epsf {
                    "epsf"
                } else if s == h.delta {
                    "delta"
                } else {
                    return Err(format!("a head outside T, epsf, delta: {}", v.to_owned()));
                };
                let mut args = Vec::new();
                for a in f.iter() {
                    let key = a.to_owned().to_string();
                    args.push(match back.get(&key) {
                        Some(l) => *l,
                        None => {
                            let n = sums.len() as u32 + 1;
                            LabelRef::Sum(*sums.entry(key).or_insert(n))
                        }
                    });
                }
                factors.push(BasisFactor {
                    head: head.into(),
                    group: String::new(),
                    args,
                });
            }
            other => return Err(format!("an unexpected factor {}", other.to_owned())),
        }
    }
    Ok((coef, factors, atom.to_string()))
}

impl<'a> ClassProjector<'a> {
    /// The projector of class `class` (its class legs `legs`) in concrete model `concrete`.
    pub fn new(m: &'a NetModel, class: &str, legs: &[ClassLeg], concrete: &str) -> Result<Self, NetRefusal> {
        Self::with_knobs(m, class, legs, concrete, Knobs::default())
    }

    /// [`Self::new`] with planted controls (tests only).
    #[doc(hidden)]
    pub fn with_knobs(
        m: &'a NetModel,
        class: &str,
        legs: &[ClassLeg],
        concrete: &str,
        knobs: Knobs,
    ) -> Result<Self, NetRefusal> {
        let block = m.block();
        let g = |name: &str, d: String| refuse(name, &format!("class {class}"), d);
        // the class's groups and their slots
        let mut groups: Vec<GroupSpec> = Vec::new();
        let mut sqrt3 = BTreeMap::new();
        let mut any_su3 = false;
        for grp in block.groups.iter().flatten() {
            let Some(spaces) = &grp.spaces else { continue };
            if grp.kind != BlockGroupKind::Su {
                continue;
            }
            let n = grp.n.ok_or_else(|| g("group", format!("{}: SU without n", grp.name)))? as usize;
            if n == 3 {
                any_su3 = true;
            }
            let mut slots = Vec::new();
            for l in legs {
                for (s, info) in l.slots.iter().enumerate() {
                    if info.group.as_deref() == Some(grp.name.as_str()) {
                        let rep = info
                            .rep
                            .as_deref()
                            .and_then(rep_of)
                            .ok_or_else(|| g("slot_without_group", format!("leg {} slot {s}", l.leg)))?;
                        slots.push((l.leg, s as u32, rep));
                    }
                }
            }
            let adjoint = spaces.get("A").cloned().ok_or_else(|| g("group", format!("{}: no A space", grp.name)))?;
            if n == 3 {
                sqrt3.insert(adjoint.clone(), 7usize);
            } else if n > 3 {
                return Err(g("group_unsupported", format!("{}: SU({n}) (SU(2), SU(3) only)", grp.name)));
            }
            if slots.is_empty() {
                continue;
            }
            let factor = GaugeFactor::new(&grp.name, &format!("SU({n})"), &grp.name)
                .map_err(|e| g("group", e.to_string()))?;
            groups.push(GroupSpec {
                name: grp.name.clone(),
                n,
                factor,
                adjoint,
                slots,
            });
        }
        // the generation slots of a model with a flavour group are walked, never projected (networks::flavour)
        let fl_spaces = flavour_spaces(m);
        for l in legs {
            for (s, info) in l.slots.iter().enumerate() {
                if fl_spaces.contains_key(&info.space) {
                    continue;
                }
                if !groups.iter().any(|x| Some(&x.name) == info.group.as_ref()) {
                    return Err(g(
                        "slot_without_group",
                        format!("leg {} slot {s} in space {} of no SU(n) group", l.leg, info.space),
                    ));
                }
            }
        }
        let flavour = FlavourCtx::new(m, legs, class)?;
        let embs: Vec<Emb> = if any_su3 {
            vec![
                Emb { conj_i: false, flip_s3: false },
                Emb { conj_i: true, flip_s3: false },
                Emb { conj_i: false, flip_s3: true },
                Emb { conj_i: true, flip_s3: true },
            ]
        } else {
            vec![Emb { conj_i: false, flip_s3: false }, Emb { conj_i: true, flip_s3: false }]
        };
        // the spanning sets (the port's group_tensors on the class's slots)
        let mut spanning = Vec::new();
        for gs in &groups {
            let fund = Space::Fundamental {
                factor: gs.name.clone(),
                dim: gs.n,
            };
            let adj = Space::Adjoint {
                factor: gs.name.clone(),
                dim: gs.n * gs.n - 1,
            };
            let mut back = BTreeMap::new();
            let mut atoms = Vec::new();
            for (k, (leg, slot, rep)) in gs.slots.iter().enumerate() {
                let a = port_label(if *rep == Rep::Adjoint { &adj } else { &fund }, 1000 + k as u64);
                back.insert(a.to_string(), LabelRef::Open { leg: *leg, slot: *slot });
                atoms.push((a, rep.clone()));
            }
            let elems = crate::bases::group_tensors(&gs.factor, &atoms)
                .map_err(|e| g("spanning_set", format!("{}: {e}", gs.name)))?;
            let mut set = Vec::new();
            for e in &elems {
                let (coef, mut factors, text) =
                    basis_factors_of(e, &back).map_err(|d| g("spanning_set", format!("{}: {d}", gs.name)))?;
                if coef.is_zero() {
                    return Err(g("spanning_set", format!("{}: an element with coefficient 0: {text}", gs.name)));
                }
                for f in factors.iter_mut() {
                    f.group = gs.name.clone();
                }
                // the element keeps its exact coefficient (the port writes some with -1: an epsilon reordered)
                set.push((coef, factors));
            }
            spanning.push(set);
        }
        let mut proj = Self {
            m,
            class: class.to_owned(),
            concrete: concrete.to_owned(),
            groups,
            embs,
            spanning,
            chosen: Vec::new(),
            counts: Vec::new(),
            cache: Mutex::new(BTreeMap::new()),
            sqrt3,
            knobs,
            flavour,
            basis: Basis {
                id: String::new(),
                sha256: String::new(),
                groups: Vec::new(),
                elements: Vec::new(),
                gram: Vec::new(),
            },
            basis_primes: Vec::new(),
        };
        // first prime: the chosen subsets, then the counts and completeness
        let first = PrimeSequence::standard().next().expect("a prime");
        proj.basis_primes.push(("select".to_owned(), vec![first.p()]));
        let mut chosen = proj.select(&first)?;
        if let Some((kg, kj)) = proj.knobs.drop_chosen
            && kg < chosen.len()
            && kj < chosen[kg].len()
        {
            chosen[kg].remove(kj); // PLANT (tests): one invariant missing from the basis
        }
        proj.chosen = chosen;
        for (k, gs) in proj.groups.iter().enumerate() {
            let reps: Vec<Rep> = gs.slots.iter().map(|(_, _, r)| r.clone()).collect();
            let null = null_space_dimension(&gs.factor, &reps, &first)
                .map_err(|d| g("null_space", format!("{}: {d}", gs.name)))?;
            // the port's invariant_tensors as a second route where the space is small
            if gs.components() <= 729 {
                let direct = gs
                    .factor
                    .invariant_tensors(&reps, &first)
                    .map_err(|e| g("null_space", e.to_string()))?
                    .len();
                if direct != null {
                    return Err(g(
                        "null_space",
                        format!("{}: weights give {null}, invariant_tensors {direct}", gs.name),
                    ));
                }
            }
            let cycles: Vec<(Rep, i64)> = reps.iter().map(|r| (r.clone(), 1)).collect();
            let count = crate::classes::invariant_trace(&gs.factor, &cycles);
            if count < 0 {
                return Err(g("invariant_count", format!("{}: {count}", gs.name)));
            }
            let count = count as usize;
            let rank = proj.chosen[k].len();
            if rank != null || rank != count {
                return Err(g(
                    "basis_incomplete",
                    format!("{}: rank {rank}, null space {null}, invariant count {count}", gs.name),
                ));
            }
            proj.counts.push((null, count));
        }
        proj.seal_basis()?;
        Ok(proj)
    }

    fn sqrt3_axes(&self, spaces: &[String]) -> Vec<usize> {
        spaces
            .iter()
            .enumerate()
            .filter(|(_, s)| self.sqrt3.contains_key(*s))
            .map(|(k, _)| k)
            .collect()
    }

    /// The tables (and the class basis evaluated) in one prime, every embedding ([`Self::embeddings`]).
    pub fn tables(&self, field: &PrimeField) -> Result<Arc<FieldCtx>, NetRefusal> {
        self.ctx(field)
    }

    /// The embeddings, in the order of [`FieldCtx`]'s per-embedding tables.
    pub fn embeddings(&self) -> Vec<Emb> {
        self.embs.clone()
    }

    /// The field context of a prime (cached).
    fn ctx(&self, field: &PrimeField) -> Result<Arc<FieldCtx>, NetRefusal> {
        if let Some(c) = self.cache.lock().expect("lock").get(&field.p()) {
            return Ok(c.clone());
        }
        let c = Arc::new(self.build_ctx(field, Some(&self.chosen))?);
        self.cache.lock().expect("lock").insert(field.p(), c.clone());
        Ok(c)
    }

    /// The maximal independent subset, in the set's order, of each group's spanning set (first embedding).
    fn select(&self, field: &PrimeField) -> Result<Vec<Vec<usize>>, NetRefusal> {
        let c = self.build_ctx(field, None)?;
        let mut out = Vec::new();
        for k in 0..self.groups.len() {
            let vals = self.eval_spanning(&c, k, 0)?;
            let mut rows = Vec::new();
            let mut pick = Vec::new();
            for (n, v) in vals.iter().enumerate() {
                if add_independent(&c.field, &mut rows, &v.data) {
                    pick.push(n);
                }
            }
            out.push(pick);
        }
        Ok(out)
    }

    fn eval_factors(&self, c: &FieldCtx, e: usize, factors: &[BasisFactor], open: &[Label], gs: &GroupSpec) -> Result<Arr, NetRefusal> {
        let gname = &gs.name;
        let mut list = Vec::new();
        let rep_of_label = |l: &LabelRef| -> Option<Rep> {
            match l {
                LabelRef::Open { leg, slot } => gs
                    .slots
                    .iter()
                    .find(|(a, b, _)| a == leg && b == slot)
                    .map(|(_, _, r)| r.clone()),
                LabelRef::Sum(_) => None,
            }
        };
        for f in factors {
            let arr = match f.head.as_str() {
                "T" => c.port_t[e][gname].clone(),
                "epsf" => c.port_eps[gname].clone(),
                "delta" => {
                    let rep = f
                        .args
                        .iter()
                        .find_map(&rep_of_label)
                        .unwrap_or(Rep::Fundamental);
                    identity(gs.dim(&rep))
                }
                other => return Err(refuse("basis_head", &self.class, other.to_owned())),
            };
            let labels = f
                .args
                .iter()
                .map(|a| match a {
                    LabelRef::Open { leg, slot } => Label::Open(OpenLabel { leg: *leg, slot: *slot }),
                    LabelRef::Sum(n) => Label::Summed(*n),
                })
                .collect();
            list.push((arr, labels));
        }
        contract(&c.field, list, open).map_err(|d| refuse("basis_contraction", &self.class, d))
    }

    fn eval_spanning(&self, c: &FieldCtx, k: usize, e: usize) -> Result<Vec<Arr>, NetRefusal> {
        let gs = &self.groups[k];
        let open = gs.open();
        self.spanning[k]
            .iter()
            .map(|(coef, f)| {
                let mut a = self.eval_factors(c, e, f, &open, gs)?;
                let x = crate::index_model::values::qi_image(&c.field, coef, self.embs[e].conj_i)
                    .map_err(|err| refuse("spanning_set", &self.class, err.context))?;
                for v in a.data.iter_mut() {
                    *v = c.field.mul(*v, x);
                }
                Ok(a)
            })
            .collect()
    }

    fn build_ctx(&self, field: &PrimeField, chosen: Option<&Vec<Vec<usize>>>) -> Result<FieldCtx, NetRefusal> {
        let cls = format!("class {}", self.class);
        let r = |name: &str, d: String| refuse(name, &cls, d);
        let block = self.m.block();
        let tables = concrete_tables(block, &self.concrete, field)
            .map_err(|e| r(&format!("index_model.{}", e.name()), e.context))?;
        let mut declared = Vec::new();
        let mut port_t = Vec::new();
        let mut port_f = Vec::new();
        let mut i_img = Vec::new();
        let i = field.i().map_err(|e| r("arithmetic", e.to_string()))?;
        let mut port_eps = BTreeMap::new();
        for emb in &self.embs {
            let mut d = BTreeMap::new();
            for t in &block.tensors {
                let base = if emb.conj_i { tables.minus.get(&t.name) } else { tables.plus.get(&t.name) };
                let Some(base) = base else { continue };
                let arr = Arr {
                    dims: base.shape.clone(),
                    data: base.data.clone(),
                };
                let axes = if emb.flip_s3 { self.sqrt3_axes(&t.slots) } else { Vec::new() };
                let arr = if axes.is_empty() {
                    arr
                } else {
                    let is_builtin = block
                        .values
                        .as_ref()
                        .and_then(|v| v.get(&self.concrete))
                        .and_then(|cv| cv.tables.get(&t.name))
                        .is_some_and(|vt| matches!(vt, crate::index_model::ValueTable::Builtin(_)));
                    if !is_builtin {
                        return Err(r(
                            "entries_on_sqrt3_space",
                            format!("{}: explicit entries on an SU(3) adjoint slot", t.name),
                        ));
                    }
                    flip(field, &arr, &axes, 7)
                };
                let mut arr = arr;
                if self.knobs.perturb_table.as_deref() == Some(t.name.as_str()) {
                    arr.data[0] = field.add(arr.data[0], 1); // PLANT (tests): a changed value
                }
                d.insert(t.name.clone(), arr);
            }
            declared.push(d);
            let mut ts = BTreeMap::new();
            let mut fs = BTreeMap::new();
            for gs in &self.groups {
                let group = GaugeGroup::new(vec![gs.factor.clone()]).map_err(|e| r("group", e.to_string()))?;
                let ev = GroupEvaluator::new(
                    &group,
                    1,
                    field.clone(),
                    if emb.conj_i { ISign::Minus } else { ISign::Plus },
                )
                .map_err(|e| r("group", e.to_string()))?;
                let h = heads();
                let t = arr_of(&*ev.table(h.t, &gs.name).ok_or_else(|| r("group", "no T table".into()))?);
                let f = arr_of(&*ev.table(h.f, &gs.name).ok_or_else(|| r("group", "no f table".into()))?);
                let eps = arr_of(&*ev.table(h.epsf, &gs.name).ok_or_else(|| r("group", "no epsf table".into()))?);
                let (t, f) = if emb.flip_s3 && gs.n == 3 {
                    // the sqrt 3 generator: diagonal with entries +-1/sqrt(12)
                    let x = t.get(&[7, 0, 0]);
                    if field.mul(12, field.mul(x, x)) != 1 || t.get(&[7, 0, 1]) != 0 {
                        return Err(r("sqrt3_index", format!("{}: T^8 is not diag(1,1,-2)/sqrt(12)", gs.name)));
                    }
                    (flip(field, &t, &[0], 7), flip(field, &f, &[0, 1, 2], 7))
                } else {
                    (t, f)
                };
                ts.insert(gs.name.clone(), t);
                fs.insert(gs.name.clone(), f);
                port_eps.insert(gs.name.clone(), eps);
            }
            port_t.push(ts);
            port_f.push(fs);
            i_img.push(if emb.conj_i { field.neg(i) } else { i });
        }
        let mut c = FieldCtx {
            field: field.clone(),
            declared,
            port_t,
            port_f,
            port_eps,
            i_img,
            dims: tables.dims.clone(),
            chosen_vals: Vec::new(),
            gram_inv: Vec::new(),
            gram: Vec::new(),
        };
        let Some(chosen) = chosen else { return Ok(c) };
        // the chosen elements in every embedding: the same maximal independent subset, invariant
        for (k, gs) in self.groups.iter().enumerate() {
            let mut per_emb = Vec::new();
            for e in 0..self.embs.len() {
                let vals = self.eval_spanning(&c, k, e)?;
                let mut rows = Vec::new();
                let mut pick = Vec::new();
                for (n, v) in vals.iter().enumerate() {
                    if add_independent(field, &mut rows, &v.data) {
                        pick.push(n);
                    }
                }
                if pick != chosen[k] {
                    return Err(r(
                        "basis_rank_unstable",
                        format!("{}: chosen {:?} in prime {} embedding {e}, {:?} before", gs.name, pick, field.p(), chosen[k]),
                    ));
                }
                let mut mine: Vec<Arr> = chosen[k].iter().map(|n| vals[*n].clone()).collect();
                if let Some((kg, kj)) = self.knobs.perturb_chosen
                    && kg == k
                    && kj < mine.len()
                {
                    mine[kj].data[0] = field.add(mine[kj].data[0], 1); // PLANT (tests): a non-invariant element
                }
                for (j, b) in mine.iter().enumerate() {
                    self.check_invariant(&c, k, e, b).map_err(|d| {
                        r("basis_not_invariant", format!("{} element {j} (prime {}, embedding {e}): {d}", gs.name, field.p()))
                    })?;
                }
                per_emb.push(mine);
            }
            c.chosen_vals.push(per_emb);
        }
        // Gram matrices <B_j*, B_k> (conjugate: the embedding with i flipped) and their inverses
        for (k, gs) in self.groups.iter().enumerate() {
            let mut grams = Vec::new();
            let mut invs = Vec::new();
            for (e, emb) in self.embs.iter().enumerate() {
                let ce = self.conj_emb(*emb);
                let b = &c.chosen_vals[k][e];
                let bc = &c.chosen_vals[k][ce];
                let n = b.len();
                let gram: Vec<Vec<u64>> = (0..n)
                    .map(|j| (0..n).map(|l| dot(field, &bc[j].data, &b[l].data)).collect())
                    .collect();
                let inv = mat_inverse(field, &gram)
                    .ok_or_else(|| r("gram_singular", format!("{} in prime {} embedding {e}", gs.name, field.p())))?;
                grams.push(gram);
                invs.push(inv);
            }
            c.gram.push(grams);
            c.gram_inv.push(invs);
        }
        Ok(c)
    }

    fn conj_emb(&self, emb: Emb) -> usize {
        self.embs
            .iter()
            .position(|x| x.conj_i != emb.conj_i && x.flip_s3 == emb.flip_s3)
            .expect("the conjugate embedding")
    }

    /// Invariance under every generator: the variation of the fully contracted vertex, sum over slots of the
    /// element contracted on that slot with the slot's generator TRANSPOSED (`F`: `T`; `Fbar`: `-T^T`; `A`:
    /// `-i f`), vanishes at every component.
    fn check_invariant(&self, c: &FieldCtx, k: usize, e: usize, b: &Arr) -> Result<(), String> {
        let field = &c.field;
        let gs = &self.groups[k];
        let t = &c.port_t[e][&gs.name];
        let f = &c.port_f[e][&gs.name];
        let na = gs.n * gs.n - 1;
        let i = c.i_img[e];
        for a in 0..na {
            let mut total = vec![0u64; b.data.len()];
            for (l, (_, _, rep)) in gs.slots.iter().enumerate() {
                let d = gs.dim(rep);
                // M[k][i] = (T_R^a)_{k,i}
                let m: Vec<Vec<u64>> = (0..d)
                    .map(|kk| {
                        (0..d)
                            .map(|ii| match rep {
                                Rep::Fundamental => t.get(&[a, kk, ii]),
                                Rep::Antifundamental => field.neg(t.get(&[a, ii, kk])),
                                Rep::Adjoint => field.mul(field.neg(i), f.get(&[a, kk, ii])),
                                _ => 0,
                            })
                            .collect()
                    })
                    .collect();
                // result[.., i_l, ..] = sum_k B[.., k, ..] M[k][i_l]
                let n = b.dims.len();
                let mut idx = vec![0usize; n];
                for x in b.data.iter() {
                    if *x != 0 {
                        let kk = idx[l];
                        for ii in 0..d {
                            let mm = m[kk][ii];
                            if mm == 0 {
                                continue;
                            }
                            let mut out = idx.clone();
                            out[l] = ii;
                            let o = b.offset(&out);
                            total[o] = field.add(total[o], field.mul(*x, mm));
                        }
                    }
                    for ax in (0..n).rev() {
                        idx[ax] += 1;
                        if idx[ax] < b.dims[ax] {
                            break;
                        }
                        idx[ax] = 0;
                    }
                }
            }
            if total.iter().any(|x| *x != 0) {
                return Err(format!("generator {a} does not annihilate it"));
            }
        }
        Ok(())
    }

    /// Reconstructs exact numbers from `compute` (images of re and im parts, interleaved) over the primes.
    fn reconstruct(
        &self,
        what: &str,
        mut compute: impl FnMut(&FieldCtx) -> Result<Vec<u64>, PErr>,
        primes: &mut Vec<u64>,
    ) -> Result<Vec<Qi>, NetRefusal> {
        let rats = reconstruct_rationals_over(PrimeSequence::standard(), MAX_PRIMES, |field: &PrimeField| {
            primes.push(field.p());
            let c = self.ctx(field)?;
            compute(c.as_ref())
        })
        .map_err(|e| perr_to_refusal(e, what))?;
        Ok(rats
            .chunks(2)
            .map(|p| Qi::new(p[0].clone(), p[1].clone()))
            .collect())
    }

    fn seal_basis(&mut self) -> Result<(), NetRefusal> {
        let cls = self.class.clone();
        // per group Gram matrices, exact
        let mut grams: Vec<Vec<Vec<Qi>>> = Vec::new();
        for k in 0..self.groups.len() {
            let n = self.chosen[k].len();
            let embs = self.embs.clone();
            let mut primes = Vec::new();
            let flat = self.reconstruct(
                &cls,
                |c| {
                    let mut out = Vec::new();
                    for j in 0..n {
                        for l in 0..n {
                            out.extend(gaussian(c, &embs, |e| c.gram[k][e][j][l])?);
                        }
                    }
                    Ok(out)
                },
                &mut primes,
            )?;
            self.basis_primes.push((format!("gram {}", self.groups[k].name), primes));
            grams.push(flat.chunks(n.max(1)).map(|r| r.to_vec()).collect::<Vec<_>>().into_iter().take(n).collect());
        }
        // the product basis
        let ranks: Vec<usize> = self.chosen.iter().map(Vec::len).collect();
        let total: usize = ranks.iter().product();
        let mut elements = Vec::with_capacity(total);
        let mut gram = vec![vec![Qi::zero(); total]; total];
        let multi = |mut j: usize| -> Vec<usize> {
            let mut v = vec![0; ranks.len()];
            for k in (0..ranks.len()).rev() {
                v[k] = j % ranks[k];
                j /= ranks[k];
            }
            v
        };
        for j in 0..total {
            let pj = multi(j);
            let mut factors = Vec::new();
            let mut offset = 0u32;
            let mut names = Vec::new();
            let mut coef = Qi::one();
            for (k, gs) in self.groups.iter().enumerate() {
                let (c, src) = &self.spanning[k][self.chosen[k][pj[k]]];
                coef = coef.mul(c);
                let mut maxsum = 0;
                for f in src {
                    let mut f = f.clone();
                    for a in f.args.iter_mut() {
                        if let LabelRef::Sum(n) = a {
                            maxsum = maxsum.max(*n);
                            *n += offset;
                        }
                    }
                    factors.push(f);
                }
                offset += maxsum;
                names.push(format!("{}{}", gs.name, pj[k]));
            }
            for l in 0..total {
                let pl = multi(l);
                gram[j][l] = (0..self.groups.len()).fold(Qi::one(), |acc, k| acc.mul(&grams[k][pj[k]][pl[k]]));
            }
            elements.push(BasisElement {
                j,
                name: if names.is_empty() { "1".into() } else { names.join(".") },
                per_group: pj,
                expression: vec![BasisTerm { coef, factors }],
                normalisation: gram[j][j].clone(),
            });
        }
        let groups = self
            .groups
            .iter()
            .enumerate()
            .map(|(k, gs)| BasisGroup {
                group: gs.name.clone(),
                kind: "SU".into(),
                n: gs.n as u32,
                slots: gs
                    .slots
                    .iter()
                    .map(|(l, s, r)| (*l, *s, r.to_string()))
                    .collect(),
                spanning: self.spanning[k].len(),
                chosen: self.chosen[k].clone(),
                rank: self.chosen[k].len(),
                null_space_dimension: self.counts[k].0,
                invariant_count: self.counts[k].1,
            })
            .collect();
        let mut basis = Basis {
            id: String::new(),
            sha256: String::new(),
            groups,
            elements,
            gram,
        };
        basis.seal(&self.class);
        self.basis = basis;
        Ok(())
    }

    /// The `coordinates.jsonl` lines of a graph (one per decoration, the order of `g.decorations`).
    pub fn coordinates(&self, g: &GraphNets) -> Result<Vec<CoordinatesLine>, NetRefusal> {
        let mut out = Vec::new();
        for d in &g.decorations {
            let (coords, primes) = self.project(&d.canonical, &g.graph).map_err(|mut e| {
                e.labels = Some(d.labels.clone());
                e
            })?;
            let components: u64 = self.groups.iter().map(|gs| gs.components() as u64).product();
            let zero = coords.iter().all(|c| c.value.is_zero());
            out.push(CoordinatesLine {
                class: g.class.clone(),
                graph: g.graph.clone(),
                labels: d.labels.clone(),
                network_sha256: d.canonical.sha256(),
                index_model_sha256: self.m.fingerprint.clone(),
                concrete_model: self.concrete.clone(),
                basis_id: self.basis.id.clone(),
                basis_sha256: self.basis.sha256.clone(),
                coordinates: coords,
                zero,
                residual: Residual {
                    zero: true,
                    components,
                    evaluations: components * primes.len() as u64 * self.embs.len() as u64,
                },
                primes,
                // the version of the loaded model: /2 with a flavour group, /1 without
                version: super::flavour::value_form(&self.flavour).version(),
            });
        }
        Ok(out)
    }

    /// The exact coordinates of a canonical network on the class basis, with the residual checked at every
    /// component in every prime and embedding; returns the coordinates and the primes used.
    pub fn project(&self, net: &CanonicalNetwork, graph: &str) -> Result<(Vec<Coordinate>, Vec<u64>), NetRefusal> {
        // the keys: the unbound dimension monomials and the flavour factors (structural: the same in every prime);
        // with a flavour group every term is split into its gauge part and its flavour factor (networks::flavour)
        let mut terms: Vec<(Cow<'_, ExplicitTerm>, CoordKey)> = Vec::with_capacity(net.terms.len());
        for t in &net.terms {
            if !t.params.is_empty() {
                return Err(refuse(
                    "row_parameter",
                    graph,
                    "a network term with a parameter monomial cannot be projected in this format",
                ));
            }
            match &self.flavour {
                None => terms.push((Cow::Borrowed(t), (self.unbound(&t.dims.symbols), None))),
                Some(fc) => {
                    let s = fc.split(self.m, t, graph)?;
                    let key = (self.unbound(&s.gauge.dims.symbols), Some(s.flavour.to_string()));
                    terms.push((Cow::Owned(s.gauge), key));
                }
            }
        }
        let mut keys: BTreeSet<CoordKey> = terms.iter().map(|(_, k)| k.clone()).collect();
        // a network without terms: without a flavour group, one zero coordinate per element (the key of no dimension
        // factor, as before); with one, NO key and no coordinate (`coordinates: []`, `zero: true`): a flavour factor
        // "1" is not a word of a class with generation labels, and the reader admits each coordinate's flavour
        // against the class. `reconstruct` of no values ends at its second prime; the residual is still checked in
        // every prime and embedding (`project_in`)
        if keys.is_empty() && self.flavour.is_none() {
            keys.insert((BTreeMap::new(), None));
        }
        let keys: Vec<CoordKey> = keys.into_iter().collect();
        let total: usize = self.basis.elements.len();
        let embs = self.embs.clone();
        let mut primes = Vec::new();
        let flat = self.reconstruct(
            graph,
            |c| {
                let per_emb: Vec<BTreeMap<CoordKey, Vec<u64>>> = (0..embs.len())
                    .map(|e| self.project_in(c, e, &terms, graph, total))
                    .collect::<Result<_, _>>()?;
                let mut out = Vec::new();
                for key in &keys {
                    for j in 0..total {
                        out.extend(gaussian(c, &embs, |e| per_emb[e].get(key).map_or(0, |v| v[j]))?);
                    }
                }
                Ok(out)
            },
            &mut primes,
        )?;
        let mut coords = Vec::new();
        for j in 0..total {
            for (n, key) in keys.iter().enumerate() {
                coords.push(Coordinate {
                    j,
                    dimension_factor: key.0.clone(),
                    flavour: key.1.clone(),
                    value: flat[n * total + j].clone(),
                });
            }
        }
        Ok((coords, primes))
    }

    fn unbound(&self, symbols: &BTreeMap<String, u32>) -> BTreeMap<String, u32> {
        let bound = self.bound_dims();
        symbols
            .iter()
            .filter(|(s, _)| !bound.contains_key(*s))
            .map(|(s, k)| (s.clone(), *k))
            .collect()
    }

    fn bound_dims(&self) -> BTreeMap<String, i64> {
        let block = self.m.block();
        let mut out = BTreeMap::new();
        if let Some(cv) = block.values.as_ref().and_then(|v| v.get(&self.concrete)) {
            for (s, n) in &cv.dimensions {
                out.insert(s.clone(), *n as i64);
            }
        }
        out
    }

    /// The coordinates (per unbound dimension monomial) in one prime and embedding; the residual checked.
    fn project_in(
        &self,
        c: &FieldCtx,
        e: usize,
        terms: &[(Cow<'_, ExplicitTerm>, CoordKey)],
        graph: &str,
        total: usize,
    ) -> Result<BTreeMap<CoordKey, Vec<u64>>, PErr> {
        let field = &c.field;
        let emb = self.embs[e];
        let ce = self.conj_emb(emb);
        let block = self.m.block();
        let bound = self.bound_dims();
        let mut out: BTreeMap<CoordKey, Vec<u64>> = BTreeMap::new();
        for (t, key) in terms {
            // the coefficient: number, bound dimensions
            let mut coef = crate::index_model::values::qi_image(field, &t.coef, emb.conj_i)
                .map_err(|e| refuse("arithmetic", graph, e.context))?;
            coef = field.mul(coef, t.dims.number % field.p());
            for (s, k) in &t.dims.symbols {
                if let Some(n) = bound.get(s) {
                    coef = field.mul(coef, field.pow(field.int(*n), u64::from(*k)));
                }
            }
            // the factors by group
            let mut per_group: Vec<Vec<(Arr, Vec<Label>)>> = vec![Vec::new(); self.groups.len()];
            let mut scalars: BTreeMap<String, Vec<(Arr, Vec<Label>)>> = BTreeMap::new();
            for f in &t.factors {
                let spaces: Vec<String> = match &f.head {
                    Head::Tensor(name) => block
                        .tensors
                        .iter()
                        .find(|x| &x.name == name)
                        .map(|x| x.slots.clone())
                        .ok_or_else(|| refuse("unknown_tensor", graph, name.clone()))?,
                    Head::Delta(s) => vec![s.clone(), self.m.dual(s).unwrap_or_default()],
                };
                let groups: BTreeSet<String> = spaces
                    .iter()
                    .map(|s| self.m.vm.space_group(s).map(|g| g.group))
                    .collect::<Option<_>>()
                    .ok_or_else(|| refuse("no_group", graph, format!("{f}: a slot in a space of no group")))?;
                if groups.len() != 1 {
                    return Err(refuse("cross_group_factor", graph, format!("{f}")).into());
                }
                let gname = groups.into_iter().next().expect("one");
                let arr = match &f.head {
                    Head::Tensor(name) => c.declared[e]
                        .get(name)
                        .cloned()
                        .ok_or_else(|| refuse("no_values", graph, format!("{name} has no values")))?,
                    Head::Delta(s) => identity(
                        *c.dims
                            .get(s)
                            .ok_or_else(|| refuse("no_values", graph, format!("space {s} has no dimension")))?,
                    ),
                };
                let entry = (arr, f.args.clone());
                match self.groups.iter().position(|g| g.name == gname) {
                    Some(k) => per_group[k].push(entry),
                    None => scalars.entry(gname).or_default().push(entry),
                }
            }
            // groups without class slots: scalars
            for (gname, list) in scalars {
                let s = contract(field, list, &[]).map_err(|d| refuse("contraction", graph, format!("{gname}: {d}")))?;
                coef = field.mul(coef, s.data[0]);
            }
            // per group: contract, project, residual
            let mut coords_g: Vec<Vec<u64>> = Vec::new();
            for (k, gs) in self.groups.iter().enumerate() {
                let open = gs.open();
                let list = std::mem::take(&mut per_group[k]);
                let cg = contract(field, list, &open).map_err(|d| refuse("contraction", graph, format!("{}: {d}", gs.name)))?;
                let b = &c.chosen_vals[k][e];
                let bc = &c.chosen_vals[k][ce];
                let rhs: Vec<u64> = bc.iter().map(|x| dot(field, &x.data, &cg.data)).collect();
                let inv = &c.gram_inv[k][e];
                let cj: Vec<u64> = (0..b.len())
                    .map(|j| (0..b.len()).fold(0, |acc, l| field.add(acc, field.mul(inv[j][l], rhs[l]))))
                    .collect();
                // residual
                for (x, v) in cg.data.iter().enumerate() {
                    let mut s = *v;
                    for (j, bj) in b.iter().enumerate() {
                        s = field.sub(s, field.mul(cj[j], bj.data[x]));
                    }
                    if s != 0 {
                        return Err(refuse(
                            "residual",
                            graph,
                            format!(
                                "group {}: the residual is not zero at component {x} (prime {}, embedding {e})",
                                gs.name,
                                field.p()
                            ),
                        )
                        .into());
                    }
                }
                coords_g.push(cj);
            }
            // the product coordinates
            let acc = out.entry(key.clone()).or_insert_with(|| vec![0; total]);
            for (j, a) in acc.iter_mut().enumerate() {
                let mut jj = j;
                let mut v = coef;
                for k in (0..self.groups.len()).rev() {
                    let r = coords_g[k].len();
                    if r == 0 {
                        v = 0;
                        break;
                    }
                    v = field.mul(v, coords_g[k][jj % r]);
                    jj /= r;
                }
                *a = field.add(*a, v);
            }
        }
        Ok(out)
    }
}

fn dot(field: &PrimeField, a: &[u64], b: &[u64]) -> u64 {
    let p = u128::from(field.p());
    let mut acc = 0u128;
    for (k, (x, y)) in a.iter().zip(b).enumerate() {
        acc += u128::from(*x) * u128::from(*y);
        if k % 64 == 63 {
            acc %= p;
        }
    }
    (acc % p) as u64
}

/// The images of the real and imaginary part of a number of `Q(i)` from its values in the embeddings (`value(e)`):
/// equal in both signs of `sqrt 3` (else refused), split by the two signs of `i`.
fn gaussian(c: &FieldCtx, embs: &[Emb], value: impl Fn(usize) -> u64) -> Result<[u64; 2], PErr> {
    let find = |ci: bool, fs: bool| embs.iter().position(|x| x.conj_i == ci && x.flip_s3 == fs);
    let plus = value(find(false, false).expect("plus"));
    let minus = value(find(true, false).expect("minus"));
    if let (Some(a), Some(b)) = (find(false, true), find(true, true))
        && (value(a) != plus || value(b) != minus)
    {
        return Err(refuse("sqrt3_dependent", "-", "a number differs between the two signs of sqrt 3").into());
    }
    let (re, im) = c.field.split_gaussian(plus, minus)?;
    Ok([re, im])
}

