//! Canonical keys, closed forms, a bounded reduction cache and the pure-Rust
//! numerator lowering of the shipped unit-mass vacuum families.
//!
//! This module is pure: it uses `symbolica` numbers, `std` and
//! [`super::fast_laurent`] only. RustRed enters through [`RowReducer`].
//!
//! # Families
//!
//! Edge momenta in the loop momenta `k1..kL`, `D_e = q_e^2 - 1` (Minkowski,
//! unit mass), in the parent slot order that `matching.rs` authenticates:
//!
//! | family | edges |
//! |---|---|
//! | K1 (1L) | `k1` |
//! | K3 (2L) | `k1, k2, k1+k2` |
//! | K6 (3L) | `k1, k2, k3, k3-k1, k1-k2, k2-k3` |
//!
//! # Symmetries
//!
//! [`VacuumFamily::symmetries`] does not hard-code a group: it keeps every
//! edge permutation `sigma` realised by a unimodular change of loop momenta
//! `k -> T k` with `q_e(T k) = +-q_sigma(e)(k)` for every edge. Then
//! `I(a) = I(b)` with `b[sigma(e)] = a[e]` for any integer powers (numerator
//! powers included): the Jacobian is `|det T| = 1` and `D_e` is even in
//! `q_e`. The tests check that the group found is S_3 for K3 and the S_4 of
//! the tetrahedron's vertices for K6 (24 elements).
//!
//! # Rows on value slots
//!
//! A [`ReducedRow`] expresses an integral on caller-numbered SLOTS: classes
//! of terminal masters with the same terminal value. When the slot values
//! are linearly independent over `Q(eps)`, the row of an integral is
//! determined by its value, hence `row(a) = row(canonical(a))`. This is not
//! assumed: [`CanonicalIbp`] serves canonical keys (and the closed forms)
//! only after the reducer reproduced the expected row of every symmetry
//! image of the witnesses it supplies ([`RowReducer::symmetry_witnesses`]).
//! Without verified witnesses every key is reduced as given.
use std::collections::{BTreeMap, HashMap};
use std::hash::Hash;
use std::sync::{Arc, Mutex, MutexGuard, OnceLock};

use symbolica::domains::rational::Rational;

use super::RustRedEvaluationError;
use super::fast_laurent::{MAX_RATIONAL_DEGREE, UniPoly, UniRatEps};

// ---------------------------------------------------------------------------
// Families and their symmetries
// ---------------------------------------------------------------------------

/// The shipped unit-mass vacuum families (`ArtifactFamily::UnitMassVacuumK1`,
/// `K3`, `K6`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum VacuumFamily {
    K1,
    K3,
    K6,
}

/// At most six propagators (K6).
pub const MAX_PROPAGATORS: usize = 6;

const K1_EDGES: [[i64; 3]; 1] = [[1, 0, 0]];
const K3_EDGES: [[i64; 3]; 3] = [[1, 0, 0], [0, 1, 0], [1, 1, 0]];
const K6_EDGES: [[i64; 3]; 6] = [
    [1, 0, 0],
    [0, 1, 0],
    [0, 0, 1],
    [-1, 0, 1],
    [1, -1, 0],
    [0, 1, -1],
];

impl VacuumFamily {
    pub fn loops(self) -> usize {
        match self {
            Self::K1 => 1,
            Self::K3 => 2,
            Self::K6 => 3,
        }
    }

    pub fn propagators(self) -> usize {
        self.edge_momenta().len()
    }

    /// Edge `e` (0-based) has momentum `sum_a edge_momenta()[e][a] k_(a+1)`.
    pub fn edge_momenta(self) -> &'static [[i64; 3]] {
        match self {
            Self::K1 => &K1_EDGES,
            Self::K3 => &K3_EDGES,
            Self::K6 => &K6_EDGES,
        }
    }

    /// The scalar products `(i, j)`, `1 <= i <= j <= L`, in the manifest's
    /// coordinate order (`(0,0),(0,1),...` 0-based, i.e. row-major upper
    /// triangle).
    pub fn scalar_products(self) -> Vec<(usize, usize)> {
        let l = self.loops();
        (1..=l).flat_map(|i| (i..=l).map(move |j| (i, j))).collect()
    }

    /// Every edge permutation realised by a unimodular change of loop
    /// momenta (see the module documentation). `perm[e]` is the image edge.
    pub fn symmetries(self) -> &'static [Vec<usize>] {
        static K1: OnceLock<Vec<Vec<usize>>> = OnceLock::new();
        static K3: OnceLock<Vec<Vec<usize>>> = OnceLock::new();
        static K6: OnceLock<Vec<Vec<usize>>> = OnceLock::new();
        let cell = match self {
            Self::K1 => &K1,
            Self::K3 => &K3,
            Self::K6 => &K6,
        };
        cell.get_or_init(|| realised_permutations(self))
    }

    /// The canonical key of `powers`: the lexicographic minimum over the
    /// symmetry group of `b` with `b[sigma(e)] = powers[e]`. `None` for a
    /// wrong length or a power outside `i16`.
    pub fn canonical(self, powers: &[i64]) -> Option<CanonicalKey> {
        if powers.len() != self.propagators() {
            return None;
        }
        let mut best: Option<[i16; MAX_PROPAGATORS]> = None;
        for perm in self.symmetries() {
            let mut image = [0i16; MAX_PROPAGATORS];
            for (e, power) in powers.iter().enumerate() {
                image[perm[e]] = i16::try_from(*power).ok()?;
            }
            if best.is_none_or(|current| image < current) {
                best = Some(image);
            }
        }
        best.map(|powers| CanonicalKey {
            family: self,
            powers,
            canonical: true,
        })
    }

    /// The key of `powers` as given (no symmetry applied). `None` for a
    /// wrong length or a power outside `i16`.
    pub fn exact(self, powers: &[i64]) -> Option<CanonicalKey> {
        if powers.len() != self.propagators() {
            return None;
        }
        let mut key = [0i16; MAX_PROPAGATORS];
        for (slot, power) in key.iter_mut().zip(powers) {
            *slot = i16::try_from(*power).ok()?;
        }
        Some(CanonicalKey {
            family: self,
            powers: key,
            canonical: false,
        })
    }
}

/// All edge permutations `sigma` with a unimodular `T` such that
/// `c_e T = s_e c_sigma(e)` for every edge `e` (row vectors `c_e` of the
/// edge momenta, signs `s_e = +-1`). The first `L` edges are `k1..kL` in
/// every family, so the rows of `T` are `+-c_sigma(1..L)`: every sign choice
/// is tried.
fn realised_permutations(family: VacuumFamily) -> Vec<Vec<usize>> {
    let l = family.loops();
    let edges = family.edge_momenta();
    let n = edges.len();
    for (a, edge) in edges.iter().enumerate().take(l) {
        // the construction below needs edge a = k_(a+1)
        for (b, entry) in edge.iter().enumerate() {
            assert_eq!(*entry, i64::from(a == b), "edge {a} is not k{}", a + 1);
        }
    }
    let mut out = Vec::new();
    for perm in permutations(n) {
        'signs: for signs in 0..(1u32 << l) {
            // T row a = s_a c_perm(a)
            let mut t = [[0i64; 3]; 3];
            for a in 0..l {
                let s = if signs >> a & 1 == 1 { -1 } else { 1 };
                for b in 0..l {
                    t[a][b] = s * edges[perm[a]][b];
                }
            }
            if determinant(&t, l).abs() != 1 {
                continue;
            }
            for e in 0..n {
                // c_e T
                let mut image = [0i64; 3];
                for b in 0..l {
                    for a in 0..l {
                        image[b] += edges[e][a] * t[a][b];
                    }
                }
                let target = edges[perm[e]];
                let plus = (0..l).all(|b| image[b] == target[b]);
                let minus = (0..l).all(|b| image[b] == -target[b]);
                if !plus && !minus {
                    continue 'signs;
                }
            }
            out.push(perm.clone());
            break;
        }
    }
    out
}

fn determinant(t: &[[i64; 3]; 3], l: usize) -> i64 {
    match l {
        1 => t[0][0],
        2 => t[0][0] * t[1][1] - t[0][1] * t[1][0],
        3 => {
            t[0][0] * (t[1][1] * t[2][2] - t[1][2] * t[2][1])
                - t[0][1] * (t[1][0] * t[2][2] - t[1][2] * t[2][0])
                + t[0][2] * (t[1][0] * t[2][1] - t[1][1] * t[2][0])
        }
        _ => unreachable!("one to three loops"),
    }
}

/// All permutations of `0..n` (Heap's algorithm; `n <= 6`).
fn permutations(n: usize) -> Vec<Vec<usize>> {
    let mut items: Vec<usize> = (0..n).collect();
    let mut out = vec![items.clone()];
    let mut c = vec![0usize; n];
    let mut i = 0;
    while i < n {
        if c[i] < i {
            if i % 2 == 0 {
                items.swap(0, i);
            } else {
                items.swap(c[i], i);
            }
            out.push(items.clone());
            c[i] += 1;
            i = 0;
        } else {
            c[i] = 0;
            i += 1;
        }
    }
    out
}

/// A cache key: family and powers (unused slots 0), canonical over the
/// symmetry group or exactly as given.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct CanonicalKey {
    pub family: VacuumFamily,
    pub powers: [i16; MAX_PROPAGATORS],
    /// Whether `powers` is the orbit minimum ([`VacuumFamily::canonical`])
    /// rather than the powers as given ([`VacuumFamily::exact`]).
    pub canonical: bool,
}

impl CanonicalKey {
    pub fn powers(&self) -> Vec<i64> {
        self.powers[..self.family.propagators()]
            .iter()
            .map(|p| i64::from(*p))
            .collect()
    }
}

// ---------------------------------------------------------------------------
// Closed forms
// ---------------------------------------------------------------------------

/// `I1(a) / I1(1)` for the unit-mass Minkowski tadpole `1/(k^2-1)^a`:
/// `0` for `a <= 0`, else `(-1)^(a-1) prod_{j=1}^{a-1} (j - 2 + eps) / j`
/// (from `Gamma(a - d/2) / (Gamma(a) Gamma(1 - d/2))` at `d = 4 - 2 eps`).
/// Used only after [`CanonicalIbp`] has calibrated it against the reducer.
pub fn one_loop_ratio(a: i64) -> UniRatEps {
    if a <= 0 {
        return UniRatEps::zero();
    }
    let mut p = UniPoly::one();
    for j in 1..a {
        // (j - 2 + eps) / j
        let factor =
            UniPoly::from_coefficients(vec![Rational::from((j - 2, j)), Rational::from((1, j))]);
        p = p.mul(&factor);
    }
    if (a - 1) % 2 == 1 {
        p = p.neg();
    }
    UniRatEps::from_poly(p)
}

// ---------------------------------------------------------------------------
// Rows on value slots
// ---------------------------------------------------------------------------

/// A reduction onto value slots: `(slot, coefficient)`, sorted by slot, no
/// zero coefficient. Slots are numbered by the caller (one slot per distinct
/// terminal value).
#[derive(Clone, Debug, Default)]
pub struct ReducedRow {
    pub terms: Vec<(u16, UniRatEps)>,
}

impl ReducedRow {
    pub fn zero() -> Self {
        Self::default()
    }

    /// From unsorted terms; equal slots are added, zeros dropped.
    pub fn from_terms(terms: impl IntoIterator<Item = (u16, UniRatEps)>) -> Self {
        let mut map: BTreeMap<u16, UniRatEps> = BTreeMap::new();
        for (slot, c) in terms {
            match map.get_mut(&slot) {
                Some(existing) => *existing = existing.add(&c).reduced(),
                None => {
                    map.insert(slot, c);
                }
            }
        }
        Self {
            terms: map.into_iter().filter(|(_, c)| !c.is_zero()).collect(),
        }
    }

    pub fn scaled(&self, factor: &UniRatEps) -> Self {
        if factor.is_zero() {
            return Self::zero();
        }
        Self {
            terms: self
                .terms
                .iter()
                .map(|(slot, c)| (*slot, c.mul(factor).reduced()))
                .collect(),
        }
    }

    /// Exact equality (same slots, equal rational functions).
    pub fn exact_eq(&self, other: &Self) -> bool {
        self.terms.len() == other.terms.len()
            && self
                .terms
                .iter()
                .zip(&other.terms)
                .all(|((s, a), (t, b))| s == t && a == b)
    }
}

/// Witness points `(powers, expected row)` of the symmetry check.
pub type SymmetryWitnesses = Vec<(Vec<i64>, ReducedRow)>;

/// The exact reduction of one unit-mass integral onto value slots,
/// `Ok(None)` to decline (outside the certified domain, unsupported data).
/// Implemented by the Vakint glue with RustRed.
pub trait RowReducer {
    /// A poisoned cache lock is reported as
    /// [`RustRedEvaluationError::CacheLockPoisoned`].
    type Error: From<RustRedEvaluationError>;
    fn reduce_row(
        &self,
        family: VacuumFamily,
        powers: &[i64],
    ) -> Result<Option<ReducedRow>, Self::Error>;

    /// Points whose every symmetry image must reduce to the given row before
    /// canonical keys are used for `family` (typically every terminal master
    /// with its own unit row). `None`: no witness, the symmetry is not used.
    fn symmetry_witnesses(
        &self,
        family: VacuumFamily,
    ) -> Result<Option<SymmetryWitnesses>, Self::Error> {
        let _ = family;
        Ok(None)
    }
}

// ---------------------------------------------------------------------------
// Bounded LRU cache
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct CacheStats {
    pub hits: u64,
    pub misses: u64,
    pub evictions: u64,
}

/// A least-recently-used map with a fixed capacity (`O(log n)` per access).
#[derive(Debug)]
pub struct LruCache<K, V> {
    capacity: usize,
    map: HashMap<K, (V, u64)>,
    order: BTreeMap<u64, K>,
    tick: u64,
    stats: CacheStats,
}

impl<K: Clone + Eq + Hash, V: Clone> LruCache<K, V> {
    pub fn new(capacity: usize) -> Self {
        Self {
            capacity: capacity.max(1),
            map: HashMap::new(),
            order: BTreeMap::new(),
            tick: 0,
            stats: CacheStats::default(),
        }
    }

    pub fn get(&mut self, key: &K) -> Option<V> {
        self.tick += 1;
        let tick = self.tick;
        match self.map.get_mut(key) {
            Some((value, last)) => {
                self.order.remove(last);
                *last = tick;
                self.order.insert(tick, key.clone());
                self.stats.hits += 1;
                Some(value.clone())
            }
            None => {
                self.stats.misses += 1;
                None
            }
        }
    }

    /// Insert, evicting the least recently used entry when full. An entry
    /// already present is kept (results are deterministic).
    pub fn insert(&mut self, key: K, value: V) -> V {
        self.tick += 1;
        let tick = self.tick;
        if let Some((existing, last)) = self.map.get_mut(&key) {
            self.order.remove(last);
            *last = tick;
            self.order.insert(tick, key);
            return existing.clone();
        }
        if self.map.len() >= self.capacity
            && let Some((&oldest, _)) = self.order.iter().next()
            && let Some(evicted) = self.order.remove(&oldest)
        {
            self.map.remove(&evicted);
            self.stats.evictions += 1;
        }
        self.order.insert(tick, key.clone());
        self.map.insert(key, (value.clone(), tick));
        value
    }

    #[allow(dead_code)]
    pub fn len(&self) -> usize {
        self.map.len()
    }

    #[allow(dead_code)]
    pub fn is_empty(&self) -> bool {
        self.map.is_empty()
    }

    pub fn stats(&self) -> CacheStats {
        self.stats
    }
}

// ---------------------------------------------------------------------------
// The canonical reduction service of one data scope
// ---------------------------------------------------------------------------

/// Whether a family's closed forms (or its symmetry) agreed with the reducer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Calibration {
    Unchecked,
    Verified,
    Refuted,
}

/// Rows of one data scope (one loaded artifact and its terminal catalog):
/// closed forms where calibrated, else the reducer behind an LRU keyed by the
/// canonical key (symmetry verified) or by the powers as given.
#[derive(Debug)]
pub struct CanonicalIbp {
    cache: Mutex<LruCache<CanonicalKey, Arc<ReducedRow>>>,
    calibration: Mutex<BTreeMap<VacuumFamily, Calibration>>,
    symmetry: Mutex<BTreeMap<VacuumFamily, Calibration>>,
}

/// Default capacity of a scope's cache (rows are small: at most a few
/// rational functions).
pub const DEFAULT_CAPACITY: usize = 1 << 16;

fn lock<T>(mutex: &Mutex<T>) -> Result<MutexGuard<'_, T>, RustRedEvaluationError> {
    mutex
        .lock()
        .map_err(|_| RustRedEvaluationError::CacheLockPoisoned)
}

fn state(
    cell: &Mutex<BTreeMap<VacuumFamily, Calibration>>,
    family: VacuumFamily,
) -> Result<Calibration, RustRedEvaluationError> {
    Ok(lock(cell)?
        .get(&family)
        .copied()
        .unwrap_or(Calibration::Unchecked))
}

fn record(
    cell: &Mutex<BTreeMap<VacuumFamily, Calibration>>,
    family: VacuumFamily,
    ok: bool,
) -> Result<(), RustRedEvaluationError> {
    let calibration = if ok {
        Calibration::Verified
    } else {
        Calibration::Refuted
    };
    lock(cell)?.insert(family, calibration);
    Ok(())
}

impl CanonicalIbp {
    pub fn new(capacity: usize) -> Self {
        Self {
            cache: Mutex::new(LruCache::new(capacity)),
            calibration: Mutex::new(BTreeMap::new()),
            symmetry: Mutex::new(BTreeMap::new()),
        }
    }

    pub fn stats(&self) -> Result<CacheStats, RustRedEvaluationError> {
        Ok(lock(&self.cache)?.stats())
    }

    /// The state of the closed forms of `family`.
    pub fn calibration(&self, family: VacuumFamily) -> Result<Calibration, RustRedEvaluationError> {
        state(&self.calibration, family)
    }

    /// The state of the symmetry check of `family`.
    pub fn symmetry(&self, family: VacuumFamily) -> Result<Calibration, RustRedEvaluationError> {
        state(&self.symmetry, family)
    }

    /// The row of `powers` (unit mass), `Ok(None)` when the reducer declines
    /// both the canonical and the original powers.
    pub fn row<R: RowReducer>(
        &self,
        reducer: &R,
        family: VacuumFamily,
        powers: &[i64],
    ) -> Result<Option<Arc<ReducedRow>>, R::Error> {
        if powers.len() != family.propagators() {
            return Ok(None);
        }
        let symmetric = self.symmetry_holds(reducer, family)?;
        if symmetric
            && family != VacuumFamily::K6
            && self.closed_forms_hold(reducer, family)?
            && let Some(row) = self.closed_form(reducer, family, powers)?
        {
            return Ok(Some(row));
        }
        self.cached(reducer, family, powers, symmetric)
    }

    /// The reducer behind the cache, keyed by the canonical key when the
    /// symmetry is verified and by the powers as given otherwise.
    fn cached<R: RowReducer>(
        &self,
        reducer: &R,
        family: VacuumFamily,
        powers: &[i64],
        symmetric: bool,
    ) -> Result<Option<Arc<ReducedRow>>, R::Error> {
        let key = if symmetric {
            family.canonical(powers)
        } else {
            family.exact(powers)
        };
        let Some(key) = key else {
            return Ok(None);
        };
        if let Some(row) = lock(&self.cache)?.get(&key) {
            return Ok(Some(row));
        }
        // reduce without holding the lock
        let canonical = key.powers();
        let row = match reducer.reduce_row(family, &canonical)? {
            Some(row) => Some(row),
            None if canonical != powers => reducer.reduce_row(family, powers)?,
            None => None,
        };
        let Some(row) = row else {
            return Ok(None);
        };
        Ok(Some(lock(&self.cache)?.insert(key, Arc::new(row))))
    }

    /// Check once that every symmetry image of every witness reduces to the
    /// witness's expected row. No witness, a declined image or a different
    /// row disables the canonical keys (and the closed forms) of `family`.
    fn symmetry_holds<R: RowReducer>(
        &self,
        reducer: &R,
        family: VacuumFamily,
    ) -> Result<bool, R::Error> {
        match self.symmetry(family)? {
            Calibration::Verified => return Ok(true),
            Calibration::Refuted => return Ok(false),
            Calibration::Unchecked => {}
        }
        let Some(witnesses) = reducer.symmetry_witnesses(family)? else {
            record(&self.symmetry, family, false)?;
            return Ok(false);
        };
        let n = family.propagators();
        let mut images: BTreeMap<Vec<i64>, &ReducedRow> = BTreeMap::new();
        let mut verified = !witnesses.is_empty();
        'witnesses: for (powers, expected) in &witnesses {
            if powers.len() != n {
                verified = false;
                break;
            }
            for perm in family.symmetries() {
                let mut image = vec![0; n];
                for (e, power) in powers.iter().enumerate() {
                    image[perm[e]] = *power;
                }
                if let Some(previous) = images.get(&image) {
                    if !previous.exact_eq(expected) {
                        verified = false;
                        break 'witnesses;
                    }
                    continue;
                }
                match reducer.reduce_row(family, &image)? {
                    Some(row) if row.exact_eq(expected) => {
                        images.insert(image, expected);
                    }
                    _ => {
                        verified = false;
                        break 'witnesses;
                    }
                }
            }
        }
        record(&self.symmetry, family, verified)?;
        Ok(verified)
    }

    /// One loop: `I1(a) = ratio(a) I1(1)`. Two loops: zero with two lines
    /// of power `<= 0`; `I(0,b,c) = ratio(b) ratio(c) I(0,1,1)` up to the
    /// S_3 symmetry. `None` when no closed form applies. Used only with a
    /// verified symmetry.
    fn closed_form<R: RowReducer>(
        &self,
        reducer: &R,
        family: VacuumFamily,
        powers: &[i64],
    ) -> Result<Option<Arc<ReducedRow>>, R::Error> {
        match family {
            VacuumFamily::K1 => {
                let [a] = powers else { return Ok(None) };
                if *a <= 0 {
                    return Ok(Some(Arc::new(ReducedRow::zero())));
                }
                let Some(base) = self.cached(reducer, family, &[1], true)? else {
                    return Ok(None);
                };
                Ok(Some(Arc::new(base.scaled(&one_loop_ratio(*a)))))
            }
            VacuumFamily::K3 => {
                let Some(key) = family.canonical(powers) else {
                    return Ok(None);
                };
                let p = key.powers();
                let non_positive = p.iter().filter(|x| **x <= 0).count();
                if non_positive >= 2 {
                    return Ok(Some(Arc::new(ReducedRow::zero())));
                }
                // sorted ascending: (0, b, c) with b, c >= 1
                if non_positive == 1 && p[0] == 0 {
                    let Some(base) = self.cached(reducer, family, &[0, 1, 1], true)? else {
                        return Ok(None);
                    };
                    let factor = one_loop_ratio(p[1]).mul(&one_loop_ratio(p[2]));
                    return Ok(Some(Arc::new(base.scaled(&factor))));
                }
                Ok(None)
            }
            VacuumFamily::K6 => Ok(None),
        }
    }

    /// Calibrate the closed forms of `family` against the reducer once
    /// (exact comparison of rows); refuted or declined points disable them.
    fn closed_forms_hold<R: RowReducer>(
        &self,
        reducer: &R,
        family: VacuumFamily,
    ) -> Result<bool, R::Error> {
        match self.calibration(family)? {
            Calibration::Verified => return Ok(true),
            Calibration::Refuted => return Ok(false),
            Calibration::Unchecked => {}
        }
        let points: &[&[i64]] = match family {
            VacuumFamily::K1 => &[&[2], &[3], &[4], &[0], &[-1]],
            VacuumFamily::K3 => &[
                &[0, 1, 2],
                &[0, 2, 2],
                &[2, 0, 3],
                &[1, 0, 0],
                &[-1, 0, 2],
                &[0, -2, -1],
            ],
            VacuumFamily::K6 => return Ok(false),
        };
        let mut verified = true;
        for point in points {
            let direct = reducer.reduce_row(family, point)?;
            let closed = self.closed_form(reducer, family, point)?;
            match (direct, closed) {
                (Some(direct), Some(closed)) if direct.exact_eq(&closed) => {}
                _ => {
                    verified = false;
                    break;
                }
            }
        }
        record(&self.calibration, family, verified)?;
        Ok(verified)
    }
}

// ---------------------------------------------------------------------------
// Numerator lowering
// ---------------------------------------------------------------------------

/// `constant + sum_e d[e] D_e`.
#[derive(Clone, Debug, PartialEq)]
pub struct Affine {
    pub constant: Rational,
    pub d: Vec<Rational>,
}

/// Why a numerator could not be lowered.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum LoweringError {
    /// A scalar product index outside `1..=L`.
    LoopIndex(usize, usize),
    /// Wrong number of propagator powers.
    Powers(usize),
    /// A power or degree overflow.
    Overflow,
    /// A combined coefficient of degree above [`MAX_RATIONAL_DEGREE`].
    DegreeOverflow,
    /// More than [`MAX_LOWERED_TERMS`] terms.
    TooManyTerms,
    /// The lowering memo's lock is poisoned.
    Poisoned,
}

impl std::fmt::Display for LoweringError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::LoopIndex(i, j) => write!(f, "scalar product ({i},{j}) outside the family"),
            Self::Powers(n) => write!(f, "{n} propagator powers for the family"),
            Self::Overflow => write!(f, "power overflow"),
            Self::DegreeOverflow => {
                write!(
                    f,
                    "lowered coefficient of degree above {MAX_RATIONAL_DEGREE}"
                )
            }
            Self::TooManyTerms => write!(f, "more than {MAX_LOWERED_TERMS} lowered terms"),
            Self::Poisoned => write!(f, "the lowering memo lock is poisoned"),
        }
    }
}

impl std::error::Error for LoweringError {}

/// The scalar products in the propagator basis, by exact Gaussian
/// elimination of `D_e + 1 = q_e^2 = sum_{a<=b} m_e,ab s_ab` (unit mass).
/// The system is square (one, three and six unknowns) and regular.
pub fn scalar_products_in_denominators(family: VacuumFamily) -> &'static [Affine] {
    static K1: OnceLock<Vec<Affine>> = OnceLock::new();
    static K3: OnceLock<Vec<Affine>> = OnceLock::new();
    static K6: OnceLock<Vec<Affine>> = OnceLock::new();
    let cell = match family {
        VacuumFamily::K1 => &K1,
        VacuumFamily::K3 => &K3,
        VacuumFamily::K6 => &K6,
    };
    cell.get_or_init(|| solve_scalar_products(family))
}

fn solve_scalar_products(family: VacuumFamily) -> Vec<Affine> {
    let pairs = family.scalar_products();
    let edges = family.edge_momenta();
    let n = pairs.len();
    assert_eq!(n, edges.len(), "square system");
    // matrix m[e][p]: coefficient of s_pair(p) in q_e^2
    let mut m: Vec<Vec<Rational>> = edges
        .iter()
        .map(|c| {
            pairs
                .iter()
                .map(|(i, j)| {
                    let (a, b) = (i - 1, j - 1);
                    let v = if a == b { c[a] * c[a] } else { 2 * c[a] * c[b] };
                    Rational::from(v)
                })
                .collect()
        })
        .collect();
    // right-hand sides: D_e + 1, as Affine over D
    let mut rhs: Vec<Affine> = (0..n)
        .map(|e| {
            let mut d = vec![Rational::zero(); n];
            d[e] = Rational::one();
            Affine {
                constant: Rational::one(),
                d,
            }
        })
        .collect();
    // Gauss-Jordan
    for col in 0..n {
        let pivot = (col..n)
            .find(|r| !m[*r][col].is_zero())
            .expect("regular system");
        m.swap(col, pivot);
        rhs.swap(col, pivot);
        let inv = m[col][col].inv();
        for entry in m[col].iter_mut() {
            *entry = &*entry * &inv;
        }
        rhs[col] = scale_affine(&rhs[col], &inv);
        let pivot_row = m[col].clone();
        for r in 0..n {
            if r != col && !m[r][col].is_zero() {
                let f = m[r][col].clone();
                for (entry, pivot) in m[r].iter_mut().zip(&pivot_row) {
                    let delta = &f * pivot;
                    *entry -= &delta;
                }
                let sub = scale_affine(&rhs[col], &f);
                rhs[r] = add_affine(&rhs[r], &scale_affine(&sub, &Rational::from(-1)));
            }
        }
    }
    rhs
}

fn scale_affine(a: &Affine, f: &Rational) -> Affine {
    Affine {
        constant: &a.constant * f,
        d: a.d.iter().map(|x| x * f).collect(),
    }
}

fn add_affine(a: &Affine, b: &Affine) -> Affine {
    Affine {
        constant: &a.constant + &b.constant,
        d: a.d.iter().zip(&b.d).map(|(x, y)| x + y).collect(),
    }
}

/// A polynomial in the `D_e`: exponent vector -> coefficient.
pub type DPolynomial = BTreeMap<[u16; MAX_PROPAGATORS], Rational>;

fn multiply_by_affine(p: &DPolynomial, a: &Affine) -> Result<DPolynomial, LoweringError> {
    let mut out = DPolynomial::new();
    let mut add = |k: [u16; MAX_PROPAGATORS], q: Rational| {
        if q.is_zero() {
            return;
        }
        let entry = out.entry(k).or_insert_with(Rational::zero);
        *entry += &q;
        if entry.is_zero() {
            out.remove(&k);
        }
    };
    for (k, q) in p {
        if !a.constant.is_zero() {
            add(*k, q * &a.constant);
        }
        for (e, c) in a.d.iter().enumerate() {
            if c.is_zero() {
                continue;
            }
            let mut k2 = *k;
            k2[e] = k2[e].checked_add(1).ok_or(LoweringError::Overflow)?;
            add(k2, q * c);
        }
    }
    Ok(out)
}

/// A monomial of scalar products, `((i, j), exponent)` with `i <= j`,
/// sorted: the memo key.
pub type ScalarMonomial = Vec<((usize, usize), u32)>;

/// The largest total scalar-product degree [`lower_monomial`] expands.
pub const MAX_SCALAR_DEGREE: u32 = 64;

/// The largest number of `D_e` monomials [`lower_monomial`] builds; a larger
/// lowering is refused rather than expanded.
pub const MAX_LOWERED_TERMS: usize = 1 << 16;

/// Entries kept by the process-wide lowering memo before it is reset.
const LOWERING_MEMO_CAPACITY: usize = 1 << 14;

type LoweringMemo = Mutex<HashMap<(VacuumFamily, ScalarMonomial), Arc<DPolynomial>>>;

/// The process-wide memo of [`lower_monomial`], keyed by canonical monomials.
static LOWERING_MEMO: OnceLock<LoweringMemo> = OnceLock::new();

/// Drop every memoised lowering. A poisoned memo is discarded unread.
pub(crate) fn clear_lowering_memo() {
    if let Some(memo) = LOWERING_MEMO.get() {
        match memo.lock() {
            Ok(mut entries) => entries.clear(),
            Err(poisoned) => {
                poisoned.into_inner().clear();
                memo.clear_poison();
            }
        }
    }
}

/// `monomial` with every pair written `(i, j)` with `i <= j`, sorted, equal
/// pairs merged and zero exponents dropped: one key per product.
fn canonical_monomial(monomial: &ScalarMonomial) -> Result<ScalarMonomial, LoweringError> {
    let mut merged: BTreeMap<(usize, usize), u32> = BTreeMap::new();
    for ((i, j), e) in monomial {
        let entry = merged.entry(((*i).min(*j), (*i).max(*j))).or_default();
        *entry = entry.checked_add(*e).ok_or(LoweringError::Overflow)?;
    }
    Ok(merged.into_iter().filter(|(_, e)| *e > 0).collect())
}

/// `prod s_ij^e` in the `D_e` (unit mass), memoised per family. A total
/// degree above [`MAX_SCALAR_DEGREE`], or more than [`MAX_LOWERED_TERMS`]
/// terms, is refused.
pub fn lower_monomial(
    family: VacuumFamily,
    monomial: &ScalarMonomial,
) -> Result<Arc<DPolynomial>, LoweringError> {
    let monomial = canonical_monomial(monomial)?;
    let mut degree: u32 = 0;
    for (_, e) in &monomial {
        degree = degree
            .checked_add(*e)
            .filter(|d| *d <= MAX_SCALAR_DEGREE)
            .ok_or(LoweringError::Overflow)?;
    }
    let memo = LOWERING_MEMO.get_or_init(Default::default);
    let key = (family, monomial);
    let poisoned = |_| LoweringError::Poisoned;
    if let Some(p) = memo.lock().map_err(poisoned)?.get(&key).cloned() {
        return Ok(p);
    }
    let pairs = family.scalar_products();
    let table = scalar_products_in_denominators(family);
    let mut p = DPolynomial::new();
    p.insert([0; MAX_PROPAGATORS], Rational::one());
    for ((i, j), e) in &key.1 {
        let index = pairs
            .iter()
            .position(|pair| *pair == (*i, *j))
            .ok_or(LoweringError::LoopIndex(*i, *j))?;
        for _ in 0..*e {
            p = multiply_by_affine(&p, &table[index])?;
            if p.len() > MAX_LOWERED_TERMS {
                return Err(LoweringError::TooManyTerms);
            }
        }
    }
    let p = Arc::new(p);
    let mut entries = memo.lock().map_err(poisoned)?;
    if entries.len() >= LOWERING_MEMO_CAPACITY {
        entries.clear();
    }
    entries.insert(key, Arc::clone(&p));
    Ok(p)
}

/// One term of a numerator in scalar products of the PARENT loop momenta
/// (after Vakint's routing): `coefficient * prod s_ij^e`.
#[derive(Clone, Debug)]
pub struct ScalarTerm {
    pub monomial: ScalarMonomial,
    pub coefficient: UniRatEps,
}

/// A shifted unit-mass integral with its mass weight and coefficient: the
/// numerator term contributes `coefficient * (m^2)^mass_weight * I_unit(powers)`.
#[derive(Clone, Debug)]
pub struct LoweredTerm {
    pub powers: Vec<i64>,
    pub mass_weight: i64,
    pub coefficient: UniRatEps,
}

/// `sum_t c_t prod s^e / prod D^a` as shifted integrals. A `D`-monomial
/// `prod D_e^(n_e)` cancels propagators: powers `b = a - n`. With mass `m`
/// the constant of each `s_ij` carries `m^2`, and `I_m(b) = (m^2)^(2L - sum b)
/// (m^2)^(-L eps) I_1(b)`; the `(m^2)^(-L eps)` is in Vakint's normalisation.
/// The weight is `2L - sum b + (r - |n|)` (`r` the degree of the scalar
/// monomial), equal to `2L - sum a + r` for every term of the monomial
/// (in `materialize.rs`: the reduction power `sum(master) - sum b`, the
/// numerator power and the terminal power `2L - sum(master)` add up to it).
pub fn lower_numerator(
    family: VacuumFamily,
    base: &[i64],
    numerator: &[ScalarTerm],
) -> Result<Vec<LoweredTerm>, LoweringError> {
    let n = family.propagators();
    if base.len() != n {
        return Err(LoweringError::Powers(base.len()));
    }
    let l = family.loops() as i64;
    let mut grouped: BTreeMap<(Vec<i64>, i64), UniRatEps> = BTreeMap::new();
    for term in numerator {
        if term.coefficient.is_zero() {
            continue;
        }
        let mut r: i64 = 0;
        for &(_, e) in &term.monomial {
            r = r.checked_add(i64::from(e)).ok_or(LoweringError::Overflow)?;
        }
        let lowered = lower_monomial(family, &term.monomial)?;
        for (shift, q) in lowered.iter() {
            let mut powers = Vec::with_capacity(n);
            let mut cancelled: i64 = 0;
            for e in 0..n {
                let s = i64::from(shift[e]);
                cancelled = cancelled.checked_add(s).ok_or(LoweringError::Overflow)?;
                powers.push(base[e].checked_sub(s).ok_or(LoweringError::Overflow)?);
            }
            let mut sum_b: i64 = 0;
            for &b in &powers {
                sum_b = sum_b.checked_add(b).ok_or(LoweringError::Overflow)?;
            }
            let weight = (2 * l)
                .checked_sub(sum_b)
                .and_then(|v| r.checked_sub(cancelled).and_then(|d| v.checked_add(d)))
                .ok_or(LoweringError::Overflow)?;
            let contribution = term.coefficient.scale(q);
            match grouped.get_mut(&(powers.clone(), weight)) {
                Some(existing) => {
                    *existing = existing
                        .checked_add(&contribution)
                        .map_err(|_| LoweringError::DegreeOverflow)?;
                }
                None => {
                    if grouped.len() == MAX_LOWERED_TERMS {
                        return Err(LoweringError::TooManyTerms);
                    }
                    grouped.insert((powers, weight), contribution);
                }
            }
        }
    }
    Ok(grouped
        .into_iter()
        .map(|((powers, mass_weight), coefficient)| LoweredTerm {
            powers,
            mass_weight,
            coefficient: coefficient.reduced(),
        })
        .filter(|t| !t.coefficient.is_zero())
        .collect())
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use std::slice;

    use super::*;

    fn q(n: i64, d: i64) -> Rational {
        Rational::from((n, d))
    }

    #[test]
    fn symmetry_groups_have_the_expected_orders() {
        assert_eq!(VacuumFamily::K1.symmetries().len(), 1);
        assert_eq!(VacuumFamily::K3.symmetries().len(), 6);
        assert_eq!(VacuumFamily::K6.symmetries().len(), 24);
    }

    /// The K6 group is exactly the S_4 of the tetrahedron's vertices
    /// A={e1,e2,e5}, B={e2,e3,e6}, C={e1,e3,e4}, D={e4,e5,e6}
    /// (edges as vertex pairs e1=AC, e2=AB, e3=BC, e4=CD, e5=AD, e6=BD; the
    /// pairs follow from momentum conservation at each vertex).
    #[test]
    fn k6_group_is_the_vertex_s4() {
        let edges: [(usize, usize); 6] = [(0, 2), (0, 1), (1, 2), (2, 3), (0, 3), (1, 3)];
        // momentum conservation: the edges at each vertex sum to zero with signs
        for v in 0..4 {
            let at: Vec<usize> = (0..6)
                .filter(|e| edges[*e].0 == v || edges[*e].1 == v)
                .collect();
            assert_eq!(at.len(), 3);
            let found = (0..8).any(|signs: u32| {
                (0..3).all(|a| {
                    at.iter()
                        .enumerate()
                        .map(|(i, e)| {
                            let s = if signs >> i & 1 == 1 { -1 } else { 1 };
                            s * K6_EDGES[*e][a]
                        })
                        .sum::<i64>()
                        == 0
                })
            });
            assert!(found, "vertex {v} conserves momentum");
        }
        let mut induced: Vec<Vec<usize>> = permutations(4)
            .into_iter()
            .map(|pi| {
                (0..6)
                    .map(|e| {
                        let (u, v) = edges[e];
                        let image = (pi[u].min(pi[v]), pi[u].max(pi[v]));
                        edges
                            .iter()
                            .position(|(a, b)| (*a.min(b), *a.max(b)) == image)
                            .unwrap()
                    })
                    .collect()
            })
            .collect();
        induced.sort();
        let mut found = VacuumFamily::K6.symmetries().to_vec();
        found.sort();
        assert_eq!(induced, found);
    }

    #[test]
    fn canonical_keys_are_orbit_invariants() {
        for family in [VacuumFamily::K3, VacuumFamily::K6] {
            let n = family.propagators();
            let a: Vec<i64> = (0..n as i64).map(|x| (x * 7 + 3) % 5 - 1).collect();
            let key = family.canonical(&a).unwrap();
            for perm in family.symmetries() {
                let mut b = vec![0; n];
                for e in 0..n {
                    b[perm[e]] = a[e];
                }
                assert_eq!(family.canonical(&b).unwrap(), key);
            }
        }
        // two loops: canonical = sorted
        assert_eq!(
            VacuumFamily::K3.canonical(&[3, -1, 2]).unwrap().powers(),
            vec![-1, 2, 3]
        );
    }

    /// The Gaussian elimination reproduces the hand inversion of the
    /// manifest matrices: 2L `s12 = (D3 - D1 - D2 - 1)/2`; 3L
    /// `s12 = (D1 + D2 + 1 - D5)/2`, `s13 = (D1 + D3 + 1 - D4)/2`,
    /// `s23 = (D2 + D3 + 1 - D6)/2`, `s_aa = D_a + 1`.
    #[test]
    fn scalar_products_match_the_hand_inversion() {
        let k3 = scalar_products_in_denominators(VacuumFamily::K3);
        // pairs (1,1),(1,2),(2,2)
        assert_eq!(
            k3[0],
            Affine {
                constant: q(1, 1),
                d: vec![q(1, 1), q(0, 1), q(0, 1)]
            }
        );
        assert_eq!(
            k3[1],
            Affine {
                constant: q(-1, 2),
                d: vec![q(-1, 2), q(-1, 2), q(1, 2)]
            }
        );
        assert_eq!(
            k3[2],
            Affine {
                constant: q(1, 1),
                d: vec![q(0, 1), q(1, 1), q(0, 1)]
            }
        );
        let k6 = scalar_products_in_denominators(VacuumFamily::K6);
        let z = q(0, 1);
        let h = q(1, 2);
        let mh = q(-1, 2);
        // pairs (1,1),(1,2),(1,3),(2,2),(2,3),(3,3)
        assert_eq!(
            k6[1],
            Affine {
                constant: h.clone(),
                d: vec![
                    h.clone(),
                    h.clone(),
                    z.clone(),
                    z.clone(),
                    mh.clone(),
                    z.clone()
                ]
            }
        );
        assert_eq!(
            k6[2],
            Affine {
                constant: h.clone(),
                d: vec![
                    h.clone(),
                    z.clone(),
                    h.clone(),
                    mh.clone(),
                    z.clone(),
                    z.clone()
                ]
            }
        );
        assert_eq!(
            k6[4],
            Affine {
                constant: h.clone(),
                d: vec![
                    z.clone(),
                    h.clone(),
                    h.clone(),
                    z.clone(),
                    z.clone(),
                    mh.clone()
                ]
            }
        );
        for (index, a) in [(0usize, 0usize), (3, 1), (5, 2)] {
            let mut d = vec![z.clone(); 6];
            d[a] = q(1, 1);
            assert_eq!(
                k6[index],
                Affine {
                    constant: q(1, 1),
                    d
                }
            );
        }
    }

    /// `I1(2)/I1(1) = 1 - eps`, `I1(3)/I1(1) = eps (eps - 1) / 2`.
    #[test]
    fn one_loop_ratio_values() {
        assert_eq!(
            one_loop_ratio(2),
            UniRatEps::from_poly(UniPoly::from_coefficients(vec![q(1, 1), q(-1, 1)]))
        );
        assert_eq!(
            one_loop_ratio(3),
            UniRatEps::from_poly(UniPoly::from_coefficients(vec![q(0, 1), q(-1, 2), q(1, 2)]))
        );
        assert!(one_loop_ratio(0).is_zero());
        assert!(one_loop_ratio(-2).is_zero());
    }

    /// Lowering `k1.k2` on K3 with powers (1,1,1): `s12 = (D3-D1-D2-1)/2`,
    /// so `(1/2) I(1,1,0) - (1/2) I(0,1,1) - (1/2) I(1,0,1) - (1/2) I(1,1,1) m^2`.
    #[test]
    fn lowering_two_loop_scalar_product() {
        let term = ScalarTerm {
            monomial: vec![((1, 2), 1)],
            coefficient: UniRatEps::one(),
        };
        let lowered = lower_numerator(VacuumFamily::K3, &[1, 1, 1], &[term]).unwrap();
        let mut got: Vec<(Vec<i64>, i64, Rational)> = lowered
            .iter()
            .map(|t| {
                assert!(t.coefficient.denominator() == &UniPoly::one());
                (
                    t.powers.clone(),
                    t.mass_weight,
                    t.coefficient.numerator().coefficient(0),
                )
            })
            .collect();
        got.sort_by(|a, b| a.0.cmp(&b.0));
        // weight 2L - sum a + r = 4 - 3 + 1 = 2 for every term
        assert_eq!(
            got,
            vec![
                (vec![0, 1, 1], 2, q(-1, 2)),
                (vec![1, 0, 1], 2, q(-1, 2)),
                (vec![1, 1, 0], 2, q(1, 2)),
                (vec![1, 1, 1], 2, q(-1, 2)),
            ]
        );
    }

    /// Lowering is exact as polynomial algebra: `(k1.k2)^2` on K6 expands
    /// into `D`-monomials whose re-substitution `D_e = q_e^2 - 1` gives back
    /// `s12^2` (checked on random integer points of the `s` coordinates).
    #[test]
    fn lowering_resubstitutes_to_the_monomial() {
        let family = VacuumFamily::K6;
        let pairs = family.scalar_products();
        let monomial: ScalarMonomial = vec![((1, 2), 2), ((1, 3), 1), ((3, 3), 1)];
        let p = lower_monomial(family, &monomial).unwrap();
        for seed in 0..5i64 {
            let s: Vec<Rational> = (0..6)
                .map(|x| Rational::from((seed * 13 + x * 7) % 11 - 5))
                .collect();
            // D_e = q_e^2 - 1 in the s coordinates
            let d: Vec<Rational> = family
                .edge_momenta()
                .iter()
                .map(|c| {
                    let mut v = Rational::from(-1);
                    for (index, (i, j)) in pairs.iter().enumerate() {
                        let (a, b) = (i - 1, j - 1);
                        let m = if a == b { c[a] * c[a] } else { 2 * c[a] * c[b] };
                        v += &(&Rational::from(m) * &s[index]);
                    }
                    v
                })
                .collect();
            let mut lhs = Rational::one();
            for ((i, j), e) in &monomial {
                let index = pairs.iter().position(|x| *x == (*i, *j)).unwrap();
                lhs = &lhs * &s[index].pow(u64::from(*e));
            }
            let mut rhs = Rational::zero();
            for (k, c) in p.iter() {
                let mut t = c.clone();
                for e in 0..6 {
                    t = &t * &d[e].pow(u64::from(k[e]));
                }
                rhs += &t;
            }
            assert_eq!(lhs, rhs, "seed {seed}");
        }
    }

    #[test]
    fn lru_evicts_the_least_recently_used() {
        let mut c: LruCache<u32, u32> = LruCache::new(2);
        c.insert(1, 10);
        c.insert(2, 20);
        assert_eq!(c.get(&1), Some(10));
        c.insert(3, 30);
        assert_eq!(c.get(&2), None);
        assert_eq!(c.get(&1), Some(10));
        assert_eq!(c.get(&3), Some(30));
        assert_eq!(c.stats().evictions, 1);
    }

    /// A reducer that knows the closed forms (to test the calibration and
    /// the cache plumbing without RustRed).
    struct ToyReducer {
        calls: Mutex<u32>,
        /// Calls refused with an error before the reducer answers.
        refusals: Mutex<u32>,
        wrong: bool,
        /// K6 rows depend on the first power (a reducer that is NOT
        /// invariant under the symmetry group).
        asymmetric: bool,
    }

    impl ToyReducer {
        fn new(wrong: bool, asymmetric: bool) -> Self {
            Self {
                calls: Mutex::new(0),
                refusals: Mutex::new(0),
                wrong,
                asymmetric,
            }
        }
    }

    impl RowReducer for ToyReducer {
        type Error = RustRedEvaluationError;
        fn reduce_row(
            &self,
            family: VacuumFamily,
            powers: &[i64],
        ) -> Result<Option<ReducedRow>, RustRedEvaluationError> {
            *self.calls.lock().unwrap() += 1;
            {
                let mut refusals = self.refusals.lock().unwrap();
                if *refusals > 0 {
                    *refusals -= 1;
                    return Err(RustRedEvaluationError::Reduction {
                        detail: "toy refusal".into(),
                    });
                }
            }
            let base = |slot: u16| ReducedRow::from_terms([(slot, UniRatEps::one())]);
            Ok(Some(match family {
                VacuumFamily::K1 => {
                    let r = if self.wrong && powers[0] != 1 {
                        one_loop_ratio(powers[0]).scale(&q(2, 1))
                    } else {
                        one_loop_ratio(powers[0])
                    };
                    base(0).scaled(&r)
                }
                VacuumFamily::K3 => {
                    let mut p = powers.to_vec();
                    p.sort();
                    if p.iter().filter(|x| **x <= 0).count() >= 2 {
                        ReducedRow::zero()
                    } else if p[0] == 0 {
                        base(0).scaled(&one_loop_ratio(p[1]).mul(&one_loop_ratio(p[2])))
                    } else {
                        base(1)
                    }
                }
                VacuumFamily::K6 if self.asymmetric && powers[0] == 0 => base(1),
                VacuumFamily::K6 => base(0),
            }))
        }

        fn symmetry_witnesses(
            &self,
            family: VacuumFamily,
        ) -> Result<Option<SymmetryWitnesses>, RustRedEvaluationError> {
            let unit = |slot: u16| ReducedRow::from_terms([(slot, UniRatEps::one())]);
            Ok(Some(match family {
                VacuumFamily::K1 => vec![(vec![1], unit(0))],
                VacuumFamily::K3 => vec![(vec![0, 1, 1], unit(0)), (vec![1, 1, 1], unit(1))],
                VacuumFamily::K6 => vec![
                    (vec![1, 1, 1, 1, 1, 1], unit(0)),
                    (vec![1, 1, 1, 1, 1, 0], unit(0)),
                ],
            }))
        }
    }

    #[test]
    fn closed_forms_are_calibrated_before_use() {
        let good = ToyReducer::new(false, false);
        let ibp = CanonicalIbp::new(16);
        let row = ibp.row(&good, VacuumFamily::K1, &[5]).unwrap().unwrap();
        assert!(row.exact_eq(&ReducedRow::from_terms([(0, one_loop_ratio(5))])));
        assert_eq!(
            ibp.symmetry(VacuumFamily::K1).unwrap(),
            Calibration::Verified
        );
        assert_eq!(
            ibp.calibration(VacuumFamily::K1).unwrap(),
            Calibration::Verified
        );
        let bad = ToyReducer::new(true, false);
        let ibp = CanonicalIbp::new(16);
        let row = ibp.row(&bad, VacuumFamily::K1, &[5]).unwrap().unwrap();
        assert_eq!(
            ibp.calibration(VacuumFamily::K1).unwrap(),
            Calibration::Refuted
        );
        // the reducer's own row is served, not the refuted closed form
        assert!(row.exact_eq(&ReducedRow::from_terms([(
            0,
            one_loop_ratio(5).scale(&q(2, 1))
        )])));
    }

    /// A reducer error is a transient refusal, not a counterexample: it
    /// propagates, the symmetry and the closed forms stay unchecked, and a
    /// later call verifies them.
    #[test]
    fn transient_refusals_are_not_recorded_as_counterexamples() {
        for family in [VacuumFamily::K1, VacuumFamily::K3, VacuumFamily::K6] {
            let powers = vec![1; family.propagators()];
            let reducer = ToyReducer::new(false, false);
            let ibp = CanonicalIbp::new(16);
            *reducer.refusals.lock().unwrap() = 1;
            assert!(ibp.row(&reducer, family, &powers).is_err(), "{family:?}");
            assert_eq!(
                ibp.symmetry(family).unwrap(),
                Calibration::Unchecked,
                "{family:?}"
            );
            assert_eq!(
                ibp.calibration(family).unwrap(),
                Calibration::Unchecked,
                "{family:?}"
            );
            assert!(ibp.row(&reducer, family, &powers).unwrap().is_some());
            assert_eq!(
                ibp.symmetry(family).unwrap(),
                Calibration::Verified,
                "{family:?}"
            );
            if family != VacuumFamily::K6 {
                assert_eq!(
                    ibp.calibration(family).unwrap(),
                    Calibration::Verified,
                    "{family:?}"
                );
            }
        }
    }

    #[test]
    fn two_loop_closed_forms_match_the_reducer() {
        let reducer = ToyReducer::new(false, false);
        let ibp = CanonicalIbp::new(16);
        for powers in [[0, 3, 2], [2, 0, 1], [0, 0, 4], [-1, 2, 0], [2, 3, -1]] {
            let row = ibp
                .row(&reducer, VacuumFamily::K3, &powers)
                .unwrap()
                .unwrap();
            let direct = reducer
                .reduce_row(VacuumFamily::K3, &powers)
                .unwrap()
                .unwrap();
            assert!(row.exact_eq(&direct), "{powers:?}");
        }
        assert_eq!(
            ibp.calibration(VacuumFamily::K3).unwrap(),
            Calibration::Verified
        );
    }

    #[test]
    fn canonical_cache_serves_permuted_keys() {
        let reducer = ToyReducer::new(false, false);
        let ibp = CanonicalIbp::new(16);
        let a = ibp
            .row(&reducer, VacuumFamily::K6, &[1, 1, 1, 1, 1, 0])
            .unwrap();
        assert_eq!(
            ibp.symmetry(VacuumFamily::K6).unwrap(),
            Calibration::Verified
        );
        let calls = *reducer.calls.lock().unwrap();
        let b = ibp
            .row(&reducer, VacuumFamily::K6, &[0, 1, 1, 1, 1, 1])
            .unwrap();
        assert_eq!(*reducer.calls.lock().unwrap(), calls, "served by the cache");
        assert!(a.unwrap().exact_eq(&b.unwrap()));
        assert!(ibp.stats().unwrap().hits >= 1);
    }

    /// A reducer whose rows are not invariant under the group never has its
    /// rows shared between orbit images.
    #[test]
    fn unverified_symmetry_keeps_exact_keys() {
        let reducer = ToyReducer::new(false, true);
        let ibp = CanonicalIbp::new(16);
        let a = ibp
            .row(&reducer, VacuumFamily::K6, &[1, 1, 1, 1, 1, 0])
            .unwrap()
            .unwrap();
        assert_eq!(
            ibp.symmetry(VacuumFamily::K6).unwrap(),
            Calibration::Refuted
        );
        let b = ibp
            .row(&reducer, VacuumFamily::K6, &[0, 1, 1, 1, 1, 1])
            .unwrap()
            .unwrap();
        assert!(a.exact_eq(&ReducedRow::from_terms([(0, UniRatEps::one())])));
        assert!(b.exact_eq(&ReducedRow::from_terms([(1, UniRatEps::one())])));
        // a ragged power vector is declined, never padded or truncated
        assert!(
            ibp.row(&reducer, VacuumFamily::K6, &[1, 1, 1])
                .unwrap()
                .is_none()
        );
        assert!(VacuumFamily::K6.exact(&[1, 1, 1, 1, 1, 1, 1]).is_none());
        assert!(VacuumFamily::K3.canonical(&[1, 1]).is_none());
        assert!(VacuumFamily::K1.exact(&[i64::from(i16::MAX) + 1]).is_none());
    }

    #[test]
    fn lowering_refuses_excessive_degrees() {
        let term = ScalarTerm {
            monomial: vec![((1, 1), MAX_SCALAR_DEGREE), ((1, 2), 1)],
            coefficient: UniRatEps::one(),
        };
        assert_eq!(
            lower_numerator(VacuumFamily::K3, &[1, 1, 1], &[term]).unwrap_err(),
            LoweringError::Overflow
        );
        let ragged = ScalarTerm {
            monomial: vec![((1, 1), 1)],
            coefficient: UniRatEps::one(),
        };
        assert_eq!(
            lower_numerator(VacuumFamily::K3, &[1, 1], &[ragged]).unwrap_err(),
            LoweringError::Powers(2)
        );
    }

    /// `s11/(1+eps^64)^9 + s22/(2+eps^64)^8` on K3: each coefficient is within
    /// [`MAX_RATIONAL_DEGREE`], but both monomials contribute to the
    /// unshifted integral, whose combined denominator has degree 1088.
    #[test]
    fn lowering_refuses_combined_coefficients_above_the_degree_ceiling() {
        let coefficient = |constant: i64, exponent: i64| {
            let mut coefficients = vec![q(0, 1); 65];
            coefficients[0] = q(constant, 1);
            coefficients[64] = q(1, 1);
            UniRatEps::from_poly(UniPoly::from_coefficients(coefficients))
                .pow(-exponent)
                .unwrap()
        };
        let first = ScalarTerm {
            monomial: vec![((1, 1), 1)],
            coefficient: coefficient(1, 9),
        };
        let second = ScalarTerm {
            monomial: vec![((2, 2), 1)],
            coefficient: coefficient(2, 8),
        };
        for term in [&first, &second] {
            assert!(term.coefficient.denominator().degree() <= Some(MAX_RATIONAL_DEGREE));
            assert!(lower_numerator(VacuumFamily::K3, &[1, 1, 1], slice::from_ref(term)).is_ok());
        }
        assert_eq!(
            lower_numerator(VacuumFamily::K3, &[1, 1, 1], &[first, second]).unwrap_err(),
            LoweringError::DegreeOverflow
        );
    }
}
