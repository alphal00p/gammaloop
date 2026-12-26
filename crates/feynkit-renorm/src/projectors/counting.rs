//! Completeness of a structure set by two arguments that do not use the set:
//! (a) characters of `su(2) + su(2)` and (b) the kernel of the `so(1,3)`
//! generators on the explicit projector space (exact, over a prime field),
//! split by parity with the parity mask on bosonic classes.

use std::collections::{BTreeMap, HashMap};

use super::{
    ClassShape, ProjectorError, SlotKind,
    structures::{Block, StructureSet, Tables},
};
use crate::{exact::PrimeField, fields::Chirality};

// ------------------------------------------------------------------------------------- characters

/// Torus weights `(2 j_L, 2 j_R)` of a slot's representation: vector
/// `(1/2, 1/2)`, left spinor `(1/2, 0)`, right spinor `(0, 1/2)`, scalar
/// trivial (the slot chirality; a Weyl representation and its dual have the
/// same weights).
fn weights(kind: &SlotKind) -> Vec<(i64, i64)> {
    match kind {
        SlotKind::Scalar => vec![(0, 0)],
        SlotKind::Vector => vec![(1, 1), (1, -1), (-1, 1), (-1, -1)],
        SlotKind::Spinor {
            chirality: Chirality::Left,
            ..
        } => vec![(1, 0), (-1, 0)],
        SlotKind::Spinor {
            chirality: Chirality::Right,
            ..
        } => vec![(0, 1), (0, -1)],
    }
}

fn multiply(a: &HashMap<(i64, i64), i64>, w: &[(i64, i64)]) -> HashMap<(i64, i64), i64> {
    let mut out = HashMap::new();
    for ((x, y), c) in a {
        for (u, v) in w {
            *out.entry((x + u, y + v)).or_insert(0) += c;
        }
    }
    out
}

/// The number of invariants of `(x)_legs R(leg) (x) Sym^k(C^m (x) V)` under
/// `su(2) + su(2)`: the multiplicity of the weight `(0, 0)` minus those of
/// `(2, 0)` and `(0, 2)` plus that of `(2, 2)` in the character (Weyl).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::projectors::{ClassShape, character_count};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// // V V V S at k = 1 with three momenta: 3 g g + 1 eps per momentum
/// let s = ClassShape::new(&model, &["W", "W", "W", "gh_W"])?;
/// assert_eq!(character_count(&s, 1), 12);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn character_count(shape: &ClassShape, k: usize) -> u64 {
    let mut ch: HashMap<(i64, i64), i64> = HashMap::from([((0, 0), 1)]);
    for kind in &shape.kinds {
        ch = multiply(&ch, &weights(kind));
    }
    // Sym^k of C^m (x) V: weights of the 4 m variables, multisets of size k
    let vw = weights(&SlotKind::Vector);
    let vars: Vec<(i64, i64)> = (0..shape.m()).flat_map(|_| vw.iter().copied()).collect();
    let mut sym: HashMap<(usize, i64, i64), i64> = HashMap::from([((0, 0, 0), 1)]);
    for w in &vars {
        let mut next: HashMap<(usize, i64, i64), i64> = HashMap::new();
        for ((deg, a, b), c) in &sym {
            for j in 0..=(k - deg) {
                let j64 = j as i64;
                *next
                    .entry((deg + j, a + j64 * w.0, b + j64 * w.1))
                    .or_insert(0) += c;
            }
        }
        sym = next;
    }
    let symk: HashMap<(i64, i64), i64> = sym
        .into_iter()
        .filter(|((deg, _, _), _)| *deg == k)
        .map(|((_, a, b), c)| ((a, b), c))
        .collect();
    let mut total: HashMap<(i64, i64), i64> = HashMap::new();
    for (wa, ca) in &ch {
        for (wb, cb) in &symk {
            *total.entry((wa.0 + wb.0, wa.1 + wb.1)).or_insert(0) += ca * cb;
        }
    }
    let at = |w: (i64, i64)| total.get(&w).copied().unwrap_or(0);
    let n = at((0, 0)) - at((2, 0)) - at((0, 2)) + at((2, 2));
    u64::try_from(n).expect("a multiplicity")
}

/// The parity-even invariants of a bosonic class by characters: `(N + T)/2`
/// with `T = int tr(Pi (g, h))` over `SU(2) x SU(2)`, `Pi` the parity (the
/// exchange of the two factors). `tr(Pi (g, h))` depends on the class of `h g`
/// only, so `T` is one `SU(2)` integral: on a vector slot `Pi (1, u)` has the
/// eigenvalues `w, 1/w, 1, -1` (`u ~ diag(w, 1/w)`), on `Sym^k` the
/// complete homogeneous polynomial of the eigenvalues of the `4 m` variables;
/// `int f = CT[f(w) (1 - w^2)]` (Weyl). `None` for a class with spinor legs.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::projectors::{ClassShape, counting::character_count_even};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let s = ClassShape::new(&model, &["W", "W", "W", "gh_W"])?;
/// assert_eq!(character_count_even(&s, 1), Some(9)); // 12 channels, 3 with eps
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn character_count_even(shape: &ClassShape, k: usize) -> Option<u64> {
    if !shape.bosonic() {
        return None;
    }
    // Laurent polynomials in w: exponent -> coefficient
    let mut f: HashMap<i64, i64> = HashMap::from([(0, 1)]);
    let vector = [(1i64, 1i64), (-1, 1)]; // trace w + 1/w (the eigenvalues 1 and -1 cancel)
    for kind in &shape.kinds {
        if *kind == SlotKind::Vector {
            let mut next = HashMap::new();
            for (e, c) in &f {
                for (d, x) in vector {
                    *next.entry(e + d).or_insert(0) += c * x;
                }
            }
            f = next;
        }
    }
    // [t^k] prod_lambda 1/(1 - t lambda), lambda in {w, 1/w, 1, -1} per variable copy
    let eig: [(i64, i64); 4] = [(1, 1), (-1, 1), (0, 1), (0, -1)]; // (w exponent, sign)
    let mut series: HashMap<(usize, i64), i64> = HashMap::from([((0, 0), 1)]);
    for _ in 0..shape.m() {
        for (d, sg) in eig {
            let mut next: HashMap<(usize, i64), i64> = HashMap::new();
            for ((deg, e), c) in &series {
                let mut sign = 1;
                for j in 0..=(k - deg) {
                    *next.entry((deg + j, e + d * j as i64)).or_insert(0) += c * sign;
                    sign *= sg;
                }
            }
            series = next;
        }
    }
    let mut total: HashMap<i64, i64> = HashMap::new();
    for ((deg, e), c) in &series {
        if *deg == k {
            for (e2, c2) in &f {
                *total.entry(e + e2).or_insert(0) += c * c2;
            }
        }
    }
    let t = total.get(&0).copied().unwrap_or(0) - total.get(&-2).copied().unwrap_or(0);
    let n = character_count(shape, k) as i64;
    u64::try_from((n + t) / 2).ok()
}

// ------------------------------------------------------------------------------------- the kernel

/// Sparse rows over `GF(p)`, reduced incrementally (pivot = first column).
pub(crate) struct SparseEchelon {
    f: PrimeField,
    pivots: BTreeMap<usize, Vec<(usize, u64)>>,
}

impl SparseEchelon {
    pub(crate) fn new(f: &PrimeField) -> Self {
        SparseEchelon {
            f: f.clone(),
            pivots: BTreeMap::new(),
        }
    }

    fn sub_scaled(&self, a: &[(usize, u64)], c: u64, b: &[(usize, u64)]) -> Vec<(usize, u64)> {
        let f = &self.f;
        let mut out = Vec::with_capacity(a.len() + b.len());
        let (mut i, mut j) = (0, 0);
        while i < a.len() || j < b.len() {
            let take_a = j == b.len() || (i < a.len() && a[i].0 < b[j].0);
            let take_b = i == a.len() || (j < b.len() && b[j].0 < a[i].0);
            if take_a {
                out.push(a[i]);
                i += 1;
            } else if take_b {
                out.push((b[j].0, f.neg(f.mul(c, b[j].1))));
                j += 1;
            } else {
                let v = f.sub(a[i].1, f.mul(c, b[j].1));
                if v != 0 {
                    out.push((a[i].0, v));
                }
                i += 1;
                j += 1;
            }
        }
        out
    }

    /// Add a row; true if it raised the rank.
    pub(crate) fn add(&mut self, mut row: Vec<(usize, u64)>) -> bool {
        row.retain(|x| x.1 != 0);
        row.sort_by_key(|x| x.0);
        loop {
            let Some(&(c, v)) = row.first() else {
                return false;
            };
            if let Some(p) = self.pivots.get(&c) {
                row = self.sub_scaled(&row, v, p);
            } else {
                let inv = self.f.inv(v).expect("non-zero");
                let r: Vec<(usize, u64)> =
                    row.iter().map(|(k, x)| (*k, self.f.mul(*x, inv))).collect();
                self.pivots.insert(c, r);
                return true;
            }
        }
    }

    /// A basis of the kernel (dense vectors of length `ncols`).
    pub(crate) fn kernel(&self, ncols: usize) -> Vec<Vec<u64>> {
        let f = &self.f;
        // back substitution: fully reduce the pivot rows, last pivot first
        let mut reduced: BTreeMap<usize, Vec<(usize, u64)>> = BTreeMap::new();
        for (c, row) in self.pivots.iter().rev() {
            let mut r = row.clone();
            loop {
                let hit = r
                    .iter()
                    .skip(1)
                    .find(|(k, _)| reduced.contains_key(k))
                    .copied();
                match hit {
                    Some((k, v)) => r = self.sub_scaled(&r, v, &reduced[&k]),
                    None => break,
                }
            }
            reduced.insert(*c, r);
        }
        let free: Vec<usize> = (0..ncols)
            .filter(|c| !self.pivots.contains_key(c))
            .collect();
        free.iter()
            .map(|&fc| {
                let mut v = vec![0; ncols];
                v[fc] = 1;
                for (pc, row) in &reduced {
                    if let Some((_, x)) = row.iter().find(|(k, _)| *k == fc) {
                        v[*pc] = f.neg(*x);
                    }
                }
                v
            })
            .collect()
    }
}

/// The generator `M^{ab}` of `so(1,3)` on contravariant vectors:
/// `M^mu_nu = eta^{a mu} delta^b_nu - eta^{b mu} delta^a_nu`.
fn vector_generator(t: &Tables, a: usize, b: usize) -> [[u64; 4]; 4] {
    let f = &t.field;
    let mut m = [[0; 4]; 4];
    m[a][b] = t.eta[a];
    m[b][a] = f.neg(t.eta[b]);
    m
}

/// `Sigma^{ab} = (gamma^a gamma^b - gamma^b gamma^a) / 4`.
fn spinor_generator(t: &Tables, a: usize, b: usize) -> [[u64; 4]; 4] {
    let f = &t.field;
    let quarter = f.inv(4).expect("4 is invertible");
    let mut s = [[0; 4]; 4];
    for (i, row) in s.iter_mut().enumerate() {
        for (j, x) in row.iter_mut().enumerate() {
            let mut v = 0;
            for e in 0..4 {
                v = f.add(v, f.mul(t.gamma(a, i, e), t.gamma(b, e, j)));
                v = f.sub(v, f.mul(t.gamma(b, i, e), t.gamma(a, e, j)));
            }
            *x = f.mul(v, quarter);
        }
    }
    s
}

/// The equations of the invariants of degree `k` on the projector space:
/// the six generators, the chirality conditions of the spinor legs and, when
/// `even`, the parity mask (bosonic classes only).
fn equations(shape: &ClassShape, t: &Tables, block: &Block, even: bool) -> Vec<Vec<(usize, u64)>> {
    let f = &t.field;
    let nm = block.monos.len();
    let ld = shape.ld_size();
    let mut rows = Vec::new();
    let coord = |comps: &[usize], mono: &[usize]| shape.ld_index(comps) * nm + block.index[mono];
    let mut gens = Vec::new();
    for a in 0..4 {
        for b in a + 1..4 {
            gens.push((vector_generator(t, a, b), spinor_generator(t, a, b)));
        }
    }
    for c in 0..ld {
        let comps = shape.ld_components(c);
        for mono in &block.monos {
            for (mv, sg) in &gens {
                let mut row: HashMap<usize, u64> = HashMap::new();
                let mut push = |k: usize, v: u64| {
                    if v != 0 {
                        let e = row.entry(k).or_insert(0);
                        *e = f.add(*e, v);
                    }
                };
                for (j, kind) in shape.kinds.iter().enumerate() {
                    match kind {
                        SlotKind::Scalar => {}
                        SlotKind::Vector => {
                            for (nu, &v) in mv[comps[j]].iter().enumerate() {
                                if v != 0 {
                                    let mut c2 = comps.clone();
                                    c2[j] = nu;
                                    push(coord(&c2, mono), v);
                                }
                            }
                        }
                        SlotKind::Spinor { row: false, .. } => {
                            // (Sigma Pi)_{a .} = sum_e Sigma_{a e} Pi_{e .}
                            for (e, &v) in sg[comps[j]].iter().enumerate() {
                                if v != 0 {
                                    let mut c2 = comps.clone();
                                    c2[j] = e;
                                    push(coord(&c2, mono), v);
                                }
                            }
                        }
                        SlotKind::Spinor { row: true, .. } => {
                            // -(Pi Sigma)_{. b} = -sum_e Pi_{. e} Sigma_{e b}
                            for (e, row) in sg.iter().enumerate() {
                                let v = row[comps[j]];
                                if v != 0 {
                                    let mut c2 = comps.clone();
                                    c2[j] = e;
                                    push(coord(&c2, mono), f.neg(v));
                                }
                            }
                        }
                    }
                }
                for (i, x) in mono.iter().enumerate() {
                    let (lab, mu) = (x / 4, x % 4);
                    for (nu, &v) in mv[mu].iter().enumerate() {
                        if v != 0 {
                            let mut m2 = mono.clone();
                            m2[i] = 4 * lab + nu;
                            m2.sort_unstable();
                            push(coord(&comps, &m2), v);
                        }
                    }
                }
                rows.push(row.into_iter().collect());
            }
            // chirality: (1 - P_chi) Pi = 0 for Psi-type, Pi (1 - P_chi) = 0 for Psibar-type
            for (j, kind) in shape.kinds.iter().enumerate() {
                if let SlotKind::Spinor {
                    row: is_row,
                    chirality,
                } = kind
                {
                    let pc = t.chiral(*chirality);
                    let mut r: Vec<(usize, u64)> = Vec::new();
                    for e in 0..4 {
                        let p = if *is_row {
                            pc.get(&[e, comps[j]])
                        } else {
                            pc.get(&[comps[j], e])
                        };
                        let v = f.sub(u64::from(e == comps[j]), p);
                        if v != 0 {
                            let mut c2 = comps.clone();
                            c2[j] = e;
                            r.push((coord(&c2, mono), v));
                        }
                    }
                    rows.push(r);
                }
            }
            if even {
                let spatial = comps
                    .iter()
                    .zip(&shape.kinds)
                    .filter(|(c, k)| **k == SlotKind::Vector && **c != 0)
                    .count()
                    + mono.iter().filter(|x| *x % 4 != 0).count();
                if spatial % 2 == 1 {
                    rows.push(vec![(coord(&comps, mono), 1)]);
                }
            }
        }
    }
    rows
}

/// A basis of the invariants of degree `k` on the projector space (the
/// second code: no enumeration of structures), all of them or the
/// parity-even ones (bosonic classes only).
///
/// # Errors
///
/// [`ProjectorError::Class`] for `even` on a class with spinor legs.
pub fn invariants(
    shape: &ClassShape,
    field: &PrimeField,
    k: usize,
    even: bool,
) -> Result<Vec<Vec<u64>>, ProjectorError> {
    if even && !shape.bosonic() {
        return Err(ProjectorError::Class {
            class: shape.class.clone(),
            what: "parity is not a symmetry of a class with spinor legs".into(),
        });
    }
    let t = Tables::new(field)?;
    let block = Block::new(shape, k);
    let mut ech = SparseEchelon::new(field);
    for r in equations(shape, &t, &block, even) {
        ech.add(r);
    }
    Ok(ech.kernel(block.dim(shape)))
}

/// Whether a projector-space vector of degree `k` is annihilated by the
/// generators and the chirality conditions (and is parity even / odd when
/// `parity` is given).
///
/// # Errors
///
/// The tables.
pub fn invariant(
    shape: &ClassShape,
    field: &PrimeField,
    k: usize,
    v: &[u64],
    parity: Option<bool>,
) -> Result<bool, ProjectorError> {
    let t = Tables::new(field)?;
    let block = Block::new(shape, k);
    let f = field;
    for r in equations(shape, &t, &block, false) {
        let s = r.iter().fold(0, |acc, (c, x)| f.add(acc, f.mul(*x, v[*c])));
        if s != 0 {
            return Ok(false);
        }
    }
    if let Some(odd) = parity {
        let nm = block.monos.len();
        for c in 0..shape.ld_size() {
            let comps = shape.ld_components(c);
            for (mi, mono) in block.monos.iter().enumerate() {
                let spatial = comps
                    .iter()
                    .zip(&shape.kinds)
                    .filter(|(c, k)| **k == SlotKind::Vector && **c != 0)
                    .count()
                    + mono.iter().filter(|x| *x % 4 != 0).count();
                // even: no component with an odd number of spatial indices; odd: none with an even number
                if (spatial % 2 == 1) != odd && v[c * nm + mi] != 0 {
                    return Ok(false);
                }
            }
        }
    }
    Ok(true)
}

/// The completeness checks of one momentum degree.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct KCheck {
    /// The momentum degree.
    pub k: usize,
    /// (a) invariants by characters.
    pub characters: u64,
    /// (a) parity-even invariants by characters (bosonic classes).
    pub characters_even: Option<u64>,
    /// (b) dimension of the kernel of the generators.
    pub kernel: usize,
    /// (b) parity-even part of the kernel (bosonic classes).
    pub kernel_even: Option<usize>,
    /// Channels of the set at this degree.
    pub channels: usize,
    /// Rank of the set's projectors.
    pub rank: usize,
    /// Rank of the set's channels without `eps` (bosonic classes).
    pub rank_even: Option<usize>,
    /// Every channel annihilated by the generators, with its parity.
    pub invariant: bool,
    /// The rank of the set and the rank of the set together with the kernel
    /// basis both equal the kernel dimension (the set spans the kernel).
    pub spans: bool,
}

impl KCheck {
    /// All numbers agree: complete, independent, invariant, per parity.
    pub fn complete(&self) -> bool {
        self.channels == self.rank
            && self.rank as u64 == self.characters
            && self.kernel as u64 == self.characters
            && self.invariant
            && self.spans
            && self.kernel_even == self.rank_even
            && self.characters_even.map(|c| c as usize) == self.rank_even
    }
}

/// The completeness checks of a set.
#[derive(Clone, Debug)]
pub struct Completeness {
    /// The class.
    pub class: Vec<String>,
    /// Per momentum degree.
    pub per_k: Vec<KCheck>,
    /// Gram non-singular.
    pub gram: bool,
}

impl Completeness {
    /// Every degree complete and the Gram matrix non-singular.
    pub fn complete(&self) -> bool {
        self.gram && self.per_k.iter().all(KCheck::complete)
    }

    /// Channels summed over the degrees.
    pub fn channels(&self) -> usize {
        self.per_k.iter().map(|c| c.channels).sum()
    }
}

/// The completeness of a set against (a) characters and (b) the kernel of
/// the generators, per degree and parity.
///
/// # Errors
///
/// The evaluator, the tables.
pub fn completeness(set: &StructureSet) -> Result<Completeness, ProjectorError> {
    let shape = &set.shape;
    let f = &set.field;
    let mut per_k = Vec::new();
    for k in shape.ks() {
        let idx = set.of_degree(k);
        let kernel = invariants(shape, f, k, false)?;
        let kernel_even = if shape.bosonic() {
            Some(invariants(shape, f, k, true)?.len())
        } else {
            None
        };
        let mut invariant_all = true;
        for i in &idx {
            let parity = shape.bosonic().then_some(set.channels[*i].parity_odd);
            if !invariant(shape, f, k, set.projector(*i), parity)? {
                invariant_all = false;
            }
        }
        let rank = set.rank(k, None);
        let rank_even = shape.bosonic().then(|| set.rank(k, Some(false)));
        let mut both: Vec<Vec<u64>> = idx.iter().map(|i| set.projector(*i).to_vec()).collect();
        both.extend(kernel.iter().cloned());
        let spans = rank == kernel.len()
            && (both.is_empty() || crate::matching::linalg::rank(f, &both) == kernel.len());
        per_k.push(KCheck {
            k,
            characters: character_count(shape, k),
            characters_even: character_count_even(shape, k),
            kernel: kernel.len(),
            kernel_even,
            channels: idx.len(),
            rank,
            rank_even,
            invariant: invariant_all,
            spans,
        });
    }
    Ok(Completeness {
        class: shape.class.clone(),
        per_k,
        gram: set.gram_nonsingular()?,
    })
}
