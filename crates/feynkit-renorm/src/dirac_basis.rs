//! The exact reduction of BMHV Dirac objects onto the basis of antisymmetrised
//! gamma products (the decision for objects held as text).
//!
//! On `W = V_4 + V_h` the Clifford algebra is the graded tensor product of the
//! barred (four-dimensional) and the hatted algebra (formal dimension `dh`,
//! `d = 4 + dh`). Its basis is
//!
//! ```text
//! E(S, T) = gammabar^{s_1} ... gammabar^{s_a}  gammahat^[t_1 ... t_b]
//! ```
//!
//! with `S` an ordered subset of the barred directions `0..3` (`a <= 4`;
//! `gamma5 = i gammabar^0 gammabar^1 gammabar^2 gammabar^3`, the rank-4
//! element) and `T` the sorted slots of an antisymmetrised hatted product
//! (weight `1/b!`): open hatted indices and hatted momenta. Conventions of the
//! crate: metric `diag(+1, -1, ..., -1)` (the hatted directions are spacelike),
//! `eps^{0123} = +1` on barred components, `PL, PR = (1 -+ gamma5)/2`.
//!
//! The barred sector is kept in explicit components (an open barred index is a
//! component value, a barred momentum a component variable, `gamma5` and `eps`
//! explicit): exact and canonical, without four-dimensional identities to
//! impose. The hatted sector is symbolic: every hatted contraction gives a
//! factor linear in `dh` (`gammahat^nu gammahat^[b] gammahat_nu = (-1)^b (dh -
//! 2b) gammahat^[b]`), hatted bosonic factors (`ghat^{l1 l2}`, `phat^l`,
//! `phat_1.phat_2`) obey no relation at formal `dh`. So every coordinate is a
//! polynomial in `dh` with coefficients in `Q(i)`, and an object is zero
//! exactly when every coordinate is the zero polynomial: no dimension set, no
//! bound, no declaration.
//!
//! Full objects: a full gamma or slash on a line is its barred plus hatted
//! parts; a full bosonic object linked to a Dirac index follows that index; a
//! full bosonic object that is not linked to any Dirac object is NEVER split
//! (`(k^2 - kbar^2) gbar` is a four-dimensional object) and is kept whole as an
//! opaque factor of the key (contractions among such objects are carried out
//! first: `g^{ab} p_b` is the whole `p^a`).
//!
//! The algorithm (module `fast`): contractions of metrics and momenta are done
//! symbolically first, then every line is multiplied left to right directly on
//! the basis with all states in one merging map (a full gamma branches only
//! while its index is open), and a contracted pair on one line is applied in
//! closed form, `gamma^a E(S, T) gamma_a = (-1)^(|S|+|T|) ((4 - 2|S|) + (dh -
//! 2|T|)) E(S, T)`. Terms that differ only in coefficient, named scalars and
//! dummy names are reduced once. The first implementation, which enumerated
//! every space assignment, is kept as [`reduce_reference`] for the tests.
//!
//! Uses: [`c12_split`] (the C12 detector: the part with every `b = 0`, no hatted
//! bosonic factor and no `dh`, against the rest), [`Coordinates::max_b`], the
//! exact zero decision [`Coordinates::is_zero`].

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

use symbolica::atom::AtomCore as _;
use symbolica::domains::rational::Rational;
use thiserror::Error;

/// Errors of the reduction.
#[derive(Debug, Error, PartialEq, Eq)]
pub enum ReduceError {
    /// An index label occurs more than twice in a term.
    #[error("index {label:?} occurs {count} times in one term")]
    Label {
        /// The label.
        label: String,
        /// How often it occurs.
        count: usize,
    },
    /// An input this reducer does not read (named).
    #[error("{0}")]
    Input(String),
    /// The input or the coordinates exceed the size limit of the reduction
    /// (refused by name, never silent: [`decide_zero`] then returns the
    /// decision by dimensions as [`ZeroDecision::DimensionsAfterRefusal`]).
    #[error("too large for the exact reduction: {what} {size} > {limit}")]
    TooLarge {
        /// What exceeded the limit (`terms`, `coordinates`).
        what: &'static str,
        /// Its size.
        size: usize,
        /// The limit.
        limit: usize,
    },
    /// The exact reduction and the decision by dimensions disagree (refused).
    #[error(
        "the exact reduction says {} and the decision by dimensions in {dimensions} says {}: refused (one of them is wrong)",
        if *exact { "zero" } else { "non-zero" },
        if *by_dimensions { "zero" } else { "non-zero" }
    )]
    Disagree {
        /// The exact decision (zero).
        exact: bool,
        /// The decision by dimensions (zero).
        by_dimensions: bool,
        /// The dimensions of that decision.
        dimensions: String,
    },
    /// A closed flavour delta of a model with a symbolic multiplicity: its
    /// trace is the multiplicity, never the sampling size. Also a flavour
    /// delta that reaches the group step of a symbolic model (its flavour is
    /// split off before: [`crate::flavour_split`]).
    #[error(transparent)]
    NumericFlavourTrace(crate::spec::NumericFlavourTrace),
    /// The fields of the decision are refused ([`crate::exact::ZeroFields`]).
    #[error(transparent)]
    ZeroFields(crate::exact::ZeroFieldsError),
    /// The flavour split of a symbolic model's object refused it
    /// ([`crate::flavour_split::SplitError`]).
    #[error(transparent)]
    FlavourSplit(crate::flavour_split::SplitError),
    /// The fields of the group step ([`crate::exact::decision_fields`]) do not agree
    /// (`FieldsDisagree` by name when the standard pair and the independent pair disagree).
    #[error("the group decision: {0}")]
    Fields(crate::exact::FieldsRefusal),
}

impl From<crate::flavour_split::SplitError> for ReduceError {
    fn from(e: crate::flavour_split::SplitError) -> Self {
        match e {
            crate::flavour_split::SplitError::NumericFlavourTrace(t) => ReduceError::NumericFlavourTrace(t),
            e => ReduceError::FlavourSplit(e),
        }
    }
}

// ------------------------------------------------------------------------------------------ Q(i)

/// A Gaussian rational `re + i im`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct C {
    /// The real part.
    pub re: Rational,
    /// The imaginary part.
    pub im: Rational,
}

impl C {
    /// Zero.
    pub fn zero() -> Self {
        C {
            re: Rational::zero(),
            im: Rational::zero(),
        }
    }
    /// A rational.
    pub fn real(r: Rational) -> Self {
        C {
            re: r,
            im: Rational::zero(),
        }
    }
    /// An integer.
    pub fn int(n: i64) -> Self {
        C::real(Rational::new(n, 1))
    }
    /// `i`.
    pub fn i() -> Self {
        C {
            re: Rational::zero(),
            im: Rational::one(),
        }
    }
    /// `a / b`.
    pub fn frac(a: i64, b: i64) -> Self {
        C::real(Rational::new(a, b))
    }
    /// Whether zero.
    pub fn is_zero(&self) -> bool {
        self.re.is_zero() && self.im.is_zero()
    }
    /// The sum.
    pub fn add(&self, o: &C) -> C {
        C {
            re: &self.re + &o.re,
            im: &self.im + &o.im,
        }
    }
    /// The product.
    pub fn mul(&self, o: &C) -> C {
        C {
            re: &(&self.re * &o.re) - &(&self.im * &o.im),
            im: &(&self.re * &o.im) + &(&self.im * &o.re),
        }
    }
    /// The negative.
    pub fn neg(&self) -> C {
        C {
            re: -self.re.clone(),
            im: -self.im.clone(),
        }
    }
    /// Times an integer.
    pub fn scale(&self, k: i64) -> C {
        self.mul(&C::int(k))
    }
}

impl fmt::Display for C {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match (self.re.is_zero(), self.im.is_zero()) {
            (_, true) => write!(f, "{}", self.re),
            (true, false) => write!(f, "{}*i", self.im),
            _ => write!(f, "({} + {}*i)", self.re, self.im),
        }
    }
}

// ------------------------------------------------------------------------------------------ Q(i)[dh]

/// A polynomial in the hatted dimension `dh`: power -> coefficient (no zero entry).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Poly(pub BTreeMap<u32, C>);

impl Poly {
    /// The constant `c`.
    pub fn constant(c: C) -> Self {
        let mut p = Poly::default();
        if !c.is_zero() {
            p.0.insert(0, c);
        }
        p
    }
    /// `dh`.
    pub fn dh() -> Self {
        Poly(BTreeMap::from([(1, C::int(1))]))
    }
    /// Whether the zero polynomial.
    pub fn is_zero(&self) -> bool {
        self.0.is_empty()
    }
    /// Adds `o` in place.
    pub fn add_assign(&mut self, o: &Poly) {
        for (k, v) in &o.0 {
            let x = self.0.get(k).map_or_else(|| v.clone(), |a| a.add(v));
            if x.is_zero() {
                self.0.remove(k);
            } else {
                self.0.insert(*k, x);
            }
        }
    }
    /// The product.
    pub fn mul(&self, o: &Poly) -> Poly {
        let mut r = Poly::default();
        for (i, x) in &self.0 {
            for (j, y) in &o.0 {
                r.add_assign(&Poly(BTreeMap::from([(i + j, x.mul(y))])));
            }
        }
        r
    }
    /// Times a constant.
    pub fn scale(&self, c: &C) -> Poly {
        Poly(
            self.0
                .iter()
                .map(|(k, v)| (*k, v.mul(c)))
                .filter(|(_, v)| !v.is_zero())
                .collect(),
        )
    }
    /// The value at `dh = x`.
    pub fn eval(&self, x: i64) -> C {
        let mut out = C::zero();
        for (k, v) in &self.0 {
            let mut p = C::int(1);
            for _ in 0..*k {
                p = p.scale(x);
            }
            out = out.add(&v.mul(&p));
        }
        out
    }
    /// Whether `dh` occurs (a power above 0).
    pub fn has_dh(&self) -> bool {
        self.0.keys().any(|k| *k > 0)
    }
}

impl fmt::Display for Poly {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.0.is_empty() {
            return write!(f, "0");
        }
        let parts: Vec<String> = self
            .0
            .iter()
            .rev()
            .map(|(k, v)| match k {
                0 => format!("{v}"),
                1 => format!("{v}*dh"),
                _ => format!("{v}*dh^{k}"),
            })
            .collect();
        write!(f, "{}", parts.join(" + "))
    }
}

// ------------------------------------------------------------------------------------------ input

/// The space of an index, momentum or gamma.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Space {
    /// Four-dimensional.
    Bar,
    /// Evanescent (`d - 4` dimensions).
    Hat,
    /// `d`-dimensional (barred plus hatted).
    Full,
}

/// The slot of a gamma: an index or a momentum (a slash).
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Slot {
    /// An index label (open if it occurs once in the term, contracted if twice).
    Index(String),
    /// A momentum: `gamma^mu p_mu`.
    Mom(String),
}

/// A factor of a Dirac line (read left to right).
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Dirac {
    /// `gamma^slot` of a space.
    Gamma(Space, Slot),
    /// `gamma5`.
    Gamma5,
    /// `(1 - gamma5)/2`.
    PL,
    /// `(1 + gamma5)/2`.
    PR,
}

/// A bosonic factor.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Bosonic {
    /// `g^{l1 l2}` of a space.
    Metric(Space, String, String),
    /// `p^l` of a space (momentum, label).
    Mom(Space, String, String),
    /// `p.q` of a space.
    Dot(Space, String, String),
    /// An explicit `dh`.
    Dh,
    /// `eps^{l1 l2 l3 l4}` (barred).
    Eps([String; 4]),
    /// A scalar kept as it is (a name).
    Opaque(String),
}

/// One term: a coefficient, Dirac lines and bosonic factors.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Term {
    /// The coefficient.
    pub coef: C,
    /// The Dirac lines (each a product, left to right; an empty line is `1`).
    pub lines: Vec<Vec<Dirac>>,
    /// The bosonic factors.
    pub bosonic: Vec<Bosonic>,
}

// ------------------------------------------------------------------------------------------ keys

/// A barred factor of a coordinate key.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum BarFactor {
    /// The open barred index `label` takes the component value `c`.
    Index(String, u8),
    /// The component `p^c` of a barred momentum.
    Mom(String, u8),
}

/// A hatted bosonic factor of a coordinate key.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum HatFactor {
    /// `phat_1.phat_2` (sorted).
    Dot(String, String),
    /// `ghat^{l1 l2}` (sorted).
    Metric(String, String),
    /// `phat^l` (momentum, label).
    Mom(String, String),
}

/// A full bosonic object kept whole (never split).
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Whole {
    /// `g^{l1 l2}`.
    Metric(String, String),
    /// `p^l`.
    Mom(String, String),
    /// `p.q` (sorted).
    Dot(String, String),
    /// A named scalar.
    Opaque(String),
}

/// The key of one coordinate: per line `(S, T)`, the barred factors, the
/// hatted bosonic factors, the whole full factors.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Key {
    /// Per line: the barred directions `S` (ascending) and the hatted slots `T` (sorted).
    pub lines: Vec<(Vec<u8>, Vec<Slot>)>,
    /// Barred factors (sorted).
    pub barred: Vec<BarFactor>,
    /// Hatted bosonic factors (sorted).
    pub hatted: Vec<HatFactor>,
    /// Whole full bosonic factors (sorted).
    pub whole: Vec<Whole>,
}

impl Key {
    /// `(a, b)` per line.
    pub fn ab(&self) -> Vec<(usize, usize)> {
        self.lines.iter().map(|(s, t)| (s.len(), t.len())).collect()
    }
    /// The total hatted Dirac rank `sum b`.
    pub fn b(&self) -> usize {
        self.lines.iter().map(|(_, t)| t.len()).sum()
    }
}

/// The coordinates of an object: key -> polynomial in `dh` (no zero entry).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Coordinates(pub BTreeMap<Key, Poly>);

impl Coordinates {
    fn add(&mut self, k: Key, v: Poly) {
        use std::collections::btree_map::Entry;
        match self.0.entry(k) {
            Entry::Occupied(mut e) => {
                e.get_mut().add_assign(&v);
                if e.get().is_zero() {
                    e.remove();
                }
            }
            Entry::Vacant(e) => {
                if !v.is_zero() {
                    e.insert(v);
                }
            }
        }
    }
    /// Exactly zero: every coordinate is the zero polynomial.
    pub fn is_zero(&self) -> bool {
        self.0.is_empty()
    }
    /// The largest `sum b` over the coordinates.
    pub fn max_b(&self) -> usize {
        self.0.keys().map(Key::b).max().unwrap_or(0)
    }
    /// The largest power of `dh`.
    pub fn max_dh_degree(&self) -> u32 {
        self.0
            .values()
            .flat_map(|p| p.0.keys().copied())
            .max()
            .unwrap_or(0)
    }
}

// ------------------------------------------------------------------------------------------ barred sector

const BAR: [u8; 4] = [0, 1, 2, 3];

/// `eta(v)` of the barred metric.
fn eta(v: u8) -> i64 {
    if v == 0 { 1 } else { -1 }
}

/// `gammabar^S gammabar^c` = sign * `gammabar^{S'}` (Minkowski).
fn bar_mul_right(s: &[u8], c: u8) -> (i64, Vec<u8>) {
    let larger = s.iter().filter(|x| **x > c).count();
    let mut sign = if larger % 2 == 1 { -1 } else { 1 };
    if s.contains(&c) {
        sign *= eta(c);
        (sign, s.iter().copied().filter(|x| *x != c).collect())
    } else {
        let mut t = s.to_vec();
        t.push(c);
        t.sort_unstable();
        (sign, t)
    }
}

// ------------------------------------------------------------------------------------------ hatted sector

/// The hatted metric contracted between two slots: a factor, or `None` for `dh`.
fn gfactor(t: &Slot, v: &Slot) -> Option<HatFactor> {
    match (t, v) {
        (Slot::Index(a), Slot::Index(b)) if a == b => None,
        (Slot::Index(a), Slot::Index(b)) => {
            let (x, y) = if a <= b { (a, b) } else { (b, a) };
            Some(HatFactor::Metric(x.clone(), y.clone()))
        }
        (Slot::Mom(a), Slot::Mom(b)) => {
            let (x, y) = if a <= b { (a, b) } else { (b, a) };
            Some(HatFactor::Dot(x.clone(), y.clone()))
        }
        (Slot::Mom(m), Slot::Index(l)) | (Slot::Index(l), Slot::Mom(m)) => {
            Some(HatFactor::Mom(m.clone(), l.clone()))
        }
    }
}

/// Sorts the slots of an antisymmetrised product: the sign, or `None` for a repeated slot.
fn sort_slots(t: &[Slot]) -> Option<(i64, Vec<Slot>)> {
    let mut t = t.to_vec();
    let mut sign = 1;
    let n = t.len();
    for i in 0..n {
        for j in 0..n.saturating_sub(1 + i) {
            if t[j] > t[j + 1] {
                t.swap(j, j + 1);
                sign = -sign;
            }
        }
    }
    if t.windows(2).any(|w| w[0] == w[1]) {
        return None;
    }
    Some((sign, t))
}

type HState = BTreeMap<(Vec<Vec<Slot>>, Vec<HatFactor>), Poly>;

/// Slots per line, hatted factors and the coefficient after [`normalize`].
type Normalized = (Vec<Vec<Slot>>, Vec<HatFactor>, Poly);

/// A partial walk over the four labels of `eps`: (position, assignment, values, weight).
type EpsFrame = (usize, BTreeMap<String, u8>, Vec<u8>, i64);

/// One barred option: (value, assignment, barred factors, weight).
type BarOption = (u8, BTreeMap<String, u8>, Vec<BarFactor>, i64);

/// Resolves every label that occurs twice among the slots and the hatted
/// factors; a label on two slots of different lines (contracted across the
/// lines) stays as a shared slot. `None` for a zero.
fn normalize(
    ts: &[Vec<Slot>],
    mono: &[HatFactor],
    coef: Poly,
) -> Result<Option<Normalized>, ReduceError> {
    #[derive(Clone, Copy)]
    enum At {
        T(usize, usize),
        M(usize, u8),
    }
    let mut ts: Vec<Vec<Slot>> = ts.to_vec();
    let mut mono: Vec<HatFactor> = mono.to_vec();
    let mut coef = coef;
    loop {
        let mut occ: BTreeMap<String, Vec<At>> = BTreeMap::new();
        for (li, t) in ts.iter().enumerate() {
            for (si, s) in t.iter().enumerate() {
                if let Slot::Index(l) = s {
                    occ.entry(l.clone()).or_default().push(At::T(li, si));
                }
            }
        }
        for (fi, f) in mono.iter().enumerate() {
            match f {
                HatFactor::Metric(a, b) => {
                    occ.entry(a.clone()).or_default().push(At::M(fi, 1));
                    occ.entry(b.clone()).or_default().push(At::M(fi, 2));
                }
                HatFactor::Mom(_, l) => occ.entry(l.clone()).or_default().push(At::M(fi, 2)),
                HatFactor::Dot(..) => {}
            }
        }
        let mut changed = false;
        for (lab, lst) in &occ {
            if lst.len() < 2 {
                continue;
            }
            if lst.len() > 2 {
                return Err(ReduceError::Label {
                    label: lab.clone(),
                    count: lst.len(),
                });
            }
            let (mut x, mut y) = (lst[0], lst[1]);
            if let (At::T(a1, _), At::T(a2, _)) = (x, y) {
                if a1 == a2 {
                    return Ok(None);
                }
                continue;
            }
            if matches!(x, At::M(..)) && matches!(y, At::T(..)) {
                std::mem::swap(&mut x, &mut y);
            }
            let rest = |f: &HatFactor, b: u8| -> Slot {
                match f {
                    HatFactor::Metric(a, c) => {
                        Slot::Index(if b == 1 { c.clone() } else { a.clone() })
                    }
                    HatFactor::Mom(m, _) => Slot::Mom(m.clone()),
                    HatFactor::Dot(..) => unreachable!("a dot product has no label"),
                }
            };
            match (x, y) {
                (At::T(li, si), At::M(fi, b)) => {
                    ts[li][si] = rest(&mono[fi], b);
                    mono.remove(fi);
                }
                (At::M(f1, b1), At::M(f2, b2)) => {
                    if f1 == f2 {
                        mono.remove(f1);
                        coef = coef.mul(&Poly::dh());
                    } else {
                        let (s1, s2) = (rest(&mono[f1], b1), rest(&mono[f2], b2));
                        let (hi, lo) = if f1 > f2 { (f1, f2) } else { (f2, f1) };
                        mono.remove(hi);
                        mono.remove(lo);
                        match gfactor(&s1, &s2) {
                            None => coef = coef.mul(&Poly::dh()),
                            Some(g) => mono.push(g),
                        }
                    }
                }
                _ => unreachable!(),
            }
            changed = true;
            break;
        }
        if !changed {
            break;
        }
    }
    let mut out = Vec::with_capacity(ts.len());
    for t in &ts {
        match sort_slots(t) {
            None => return Ok(None),
            Some((s, t2)) => {
                if s < 0 {
                    coef = coef.scale(&C::int(-1));
                }
                out.push(t2);
            }
        }
    }
    mono.sort();
    Ok(Some((out, mono, coef)))
}

/// Multiplies the hatted product of line `line` on the right by the slots of `word`.
fn hat_line(word: &[Slot], state: HState, line: usize) -> Result<HState, ReduceError> {
    let mut state = state;
    for v in word {
        let mut new: HState = BTreeMap::new();
        for ((ts, mono0), c0) in &state {
            let t = &ts[line];
            let k = t.len();
            let mut cands: Vec<(Vec<Slot>, Vec<HatFactor>, Poly)> = Vec::new();
            let mut ext = t.clone();
            ext.push(v.clone());
            cands.push((ext, mono0.clone(), c0.clone()));
            for (i, ti) in t.iter().enumerate() {
                let sign = if (k - 1 - i) % 2 == 1 { -1 } else { 1 };
                let mut c1 = c0.scale(&C::int(sign));
                let mut m1 = mono0.clone();
                match gfactor(ti, v) {
                    None => c1 = c1.mul(&Poly::dh()),
                    Some(g) => m1.push(g),
                }
                let mut t2 = t.clone();
                t2.remove(i);
                cands.push((t2, m1, c1));
            }
            for (t2, m2, c2) in cands {
                let mut ts2 = ts.clone();
                ts2[line] = t2;
                if let Some((ts3, m3, c3)) = normalize(&ts2, &m2, c2)? {
                    let e = new.entry((ts3, m3)).or_default();
                    e.add_assign(&c3);
                }
            }
        }
        new.retain(|_, v| !v.is_zero());
        state = new;
    }
    Ok(state)
}

// ------------------------------------------------------------------------------------------ the reducer

/// The exact coordinates of a sum of terms.
///
/// `split_bosonic = false` (the default of every decision C12): a full bosonic object that is not
/// linked to a Dirac index is kept whole; `true` splits it as well (for ranks and canonical forms).
///
/// # Errors
///
/// A label that occurs more than twice in a term.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::dirac_basis::{reduce, Dirac, Slot, Space, Term, C};
/// // gammahat^nu gammahat^mu gammahat_nu = (2 - dh) gammahat^mu
/// let h = |l: &str| Dirac::Gamma(Space::Hat, Slot::Index(l.into()));
/// let t = Term { coef: C::int(1), lines: vec![vec![h("nu"), h("mu"), h("nu")]], bosonic: vec![] };
/// let c = reduce(&[t], false)?;
/// assert_eq!(c.0.len(), 1);
/// assert_eq!(c.0.values().next().unwrap().to_string(), "-1*dh + 2");
/// # Ok::<(), feynkit_renorm::dirac_basis::ReduceError>(())
/// ```
pub fn reduce(terms: &[Term], split_bosonic: bool) -> Result<Coordinates, ReduceError> {
    let mut out = Coordinates::default();
    let mut memo = fast::Memo::default();
    for t in terms {
        fast::reduce_term(t, split_bosonic, None, &mut memo, &mut out)?;
    }
    Ok(out)
}

/// The first implementation of [`reduce`] (every space assignment of the full
/// objects enumerated, every barred label run over its components): slow, kept
/// as an independent reference for the tests. Full bosonic objects contracted
/// with each other are kept as they are written (no contraction).
///
/// # Errors
///
/// As [`reduce`].
#[doc(hidden)]
pub fn reduce_reference(terms: &[Term], split_bosonic: bool) -> Result<Coordinates, ReduceError> {
    let mut out = Coordinates::default();
    for t in terms {
        for (k, v) in reduce_term(t, split_bosonic)?.0 {
            out.add(k, v);
        }
    }
    Ok(out)
}

/// Every label of a term with the spaces of its occurrences.
fn labels(lines: &[Vec<Dirac>], bos: &[Bosonic]) -> BTreeMap<String, Vec<Space>> {
    let mut occ: BTreeMap<String, Vec<Space>> = BTreeMap::new();
    for line in lines {
        for f in line {
            if let Dirac::Gamma(sp, Slot::Index(l)) = f {
                occ.entry(l.clone()).or_default().push(*sp);
            }
        }
    }
    for f in bos {
        match f {
            Bosonic::Metric(sp, a, b) => {
                occ.entry(a.clone()).or_default().push(*sp);
                occ.entry(b.clone()).or_default().push(*sp);
            }
            Bosonic::Mom(sp, _, l) => occ.entry(l.clone()).or_default().push(*sp),
            Bosonic::Eps(ls) => {
                for l in ls {
                    occ.entry(l.clone()).or_default().push(Space::Bar);
                }
            }
            _ => {}
        }
    }
    occ
}

fn bos_labels(f: &Bosonic) -> Vec<String> {
    match f {
        Bosonic::Metric(_, a, b) => vec![a.clone(), b.clone()],
        Bosonic::Mom(_, _, l) => vec![l.clone()],
        Bosonic::Eps(ls) => ls.to_vec(),
        _ => vec![],
    }
}

fn reduce_term(t: &Term, split_bosonic: bool) -> Result<Coordinates, ReduceError> {
    let occ = labels(&t.lines, &t.bosonic);
    for (l, sp) in &occ {
        if sp.len() > 2 {
            return Err(ReduceError::Label {
                label: l.clone(),
                count: sp.len(),
            });
        }
    }
    // labels linked to a Dirac object (directly or through bosonic factors) get a space
    let mut linked: BTreeSet<String> = BTreeSet::new();
    for line in &t.lines {
        for f in line {
            if let Dirac::Gamma(_, Slot::Index(l)) = f {
                linked.insert(l.clone());
            }
        }
    }
    if split_bosonic {
        for f in &t.bosonic {
            if matches!(f, Bosonic::Metric(..) | Bosonic::Mom(..)) {
                linked.extend(bos_labels(f));
            }
        }
    }
    loop {
        let mut changed = false;
        for f in &t.bosonic {
            let labs = bos_labels(f);
            let not_full = match f {
                Bosonic::Metric(sp, ..) | Bosonic::Mom(sp, ..) => *sp != Space::Full,
                Bosonic::Eps(_) => true,
                _ => false,
            };
            if labs.iter().any(|l| linked.contains(l)) || not_full {
                for l in labs {
                    changed |= linked.insert(l);
                }
            }
        }
        if !changed {
            break;
        }
    }
    let mut whole: Vec<Whole> = Vec::new();
    let mut bos2: Vec<Bosonic> = Vec::new();
    for f in &t.bosonic {
        match f {
            Bosonic::Metric(Space::Full, a, b) if !linked.contains(a) && !linked.contains(b) => {
                whole.push(Whole::Metric(a.clone(), b.clone()));
            }
            Bosonic::Mom(Space::Full, m, l) if !linked.contains(l) => {
                whole.push(Whole::Mom(m.clone(), l.clone()));
            }
            Bosonic::Dot(Space::Full, a, b) if !split_bosonic => {
                let (x, y) = if a <= b { (a, b) } else { (b, a) };
                whole.push(Whole::Dot(x.clone(), y.clone()));
            }
            Bosonic::Opaque(s) => whole.push(Whole::Opaque(s.clone())),
            _ => bos2.push(f.clone()),
        }
    }
    whole.sort();
    let lab_list: Vec<String> = linked.iter().cloned().collect();
    let mut choices: Vec<Vec<Space>> = Vec::new();
    for l in &lab_list {
        let sps: BTreeSet<Space> = occ
            .get(l)
            .into_iter()
            .flatten()
            .copied()
            .filter(|s| *s != Space::Full)
            .collect();
        if sps.len() > 1 {
            // a barred and a hatted occurrence of one label: zero (gbar.ghat = 0)
            return Ok(Coordinates::default());
        }
        choices.push(match sps.iter().next() {
            Some(s) => vec![*s],
            None => vec![Space::Bar, Space::Hat],
        });
    }
    let slash_pos: Vec<(usize, usize)> = t
        .lines
        .iter()
        .enumerate()
        .flat_map(|(li, line)| {
            line.iter().enumerate().filter_map(move |(fi, f)| {
                matches!(f, Dirac::Gamma(Space::Full, Slot::Mom(_))).then_some((li, fi))
            })
        })
        .collect();
    let dot_pos: Vec<usize> = bos2
        .iter()
        .enumerate()
        .filter_map(|(i, f)| matches!(f, Bosonic::Dot(Space::Full, ..)).then_some(i))
        .collect();
    let mut out = Coordinates::default();
    for lab_sp in product(&choices) {
        let space: BTreeMap<&String, Space> = lab_list.iter().zip(lab_sp.iter().copied()).collect();
        let bin = vec![vec![Space::Bar, Space::Hat]; slash_pos.len()];
        for sl in product(&bin) {
            let slsp: BTreeMap<(usize, usize), Space> =
                slash_pos.iter().copied().zip(sl.iter().copied()).collect();
            let clines: Vec<Vec<Dirac>> = t
                .lines
                .iter()
                .enumerate()
                .map(|(li, line)| {
                    line.iter()
                        .enumerate()
                        .map(|(fi, f)| match f {
                            Dirac::Gamma(_, Slot::Index(l)) => {
                                Dirac::Gamma(space[l], Slot::Index(l.clone()))
                            }
                            Dirac::Gamma(Space::Full, s) => {
                                Dirac::Gamma(slsp[&(li, fi)], s.clone())
                            }
                            other => other.clone(),
                        })
                        .collect()
                })
                .collect();
            let dbin = vec![vec![Space::Bar, Space::Hat]; dot_pos.len()];
            'dots: for dsp in product(&dbin) {
                let mut cbos: Vec<Bosonic> = Vec::new();
                for (i, f) in bos2.iter().enumerate() {
                    match f {
                        Bosonic::Metric(sp, a, b) => {
                            let (s1, s2) = (space[a], space[b]);
                            let s = if *sp == Space::Full { s1 } else { *sp };
                            if s1 != s || s2 != s {
                                continue 'dots;
                            }
                            cbos.push(Bosonic::Metric(s, a.clone(), b.clone()));
                        }
                        Bosonic::Mom(sp, m, l) => {
                            let s = if *sp == Space::Full { space[l] } else { *sp };
                            if space[l] != s {
                                continue 'dots;
                            }
                            cbos.push(Bosonic::Mom(s, m.clone(), l.clone()));
                        }
                        Bosonic::Dot(sp, a, b) => {
                            let s = if *sp == Space::Full {
                                dsp[dot_pos.iter().position(|p| *p == i).expect("a dot")]
                            } else {
                                *sp
                            };
                            cbos.push(Bosonic::Dot(s, a.clone(), b.clone()));
                        }
                        Bosonic::Eps(ls) => {
                            if ls.iter().any(|l| space[l] != Space::Bar) {
                                continue 'dots;
                            }
                            cbos.push(f.clone());
                        }
                        _ => cbos.push(f.clone()),
                    }
                }
                for (k, v) in reduce_concrete(&t.coef, &clines, &cbos, &whole)?.0 {
                    out.add(k, v);
                }
            }
        }
    }
    Ok(out)
}

/// The Cartesian product of choice lists.
fn product<T: Clone>(choices: &[Vec<T>]) -> Vec<Vec<T>> {
    let mut out: Vec<Vec<T>> = vec![Vec::new()];
    for c in choices {
        let mut next = Vec::with_capacity(out.len() * c.len());
        for p in &out {
            for x in c {
                let mut q = p.clone();
                q.push(x.clone());
                next.push(q);
            }
        }
        out = next;
    }
    out
}

/// `PL`, `PR` expanded into `1` and `gamma5`.
fn expand_projectors(line: &[Dirac]) -> Vec<(C, Vec<Dirac>)> {
    let mut res: Vec<(C, Vec<Dirac>)> = vec![(C::int(1), Vec::new())];
    for f in line {
        match f {
            Dirac::PL | Dirac::PR => {
                let s = if matches!(f, Dirac::PL) { -1 } else { 1 };
                let mut next = Vec::new();
                for (c, w) in &res {
                    next.push((c.mul(&C::frac(1, 2)), w.clone()));
                    let mut w5 = w.clone();
                    w5.push(Dirac::Gamma5);
                    next.push((c.mul(&C::frac(s, 2)), w5));
                }
                res = next;
            }
            _ => {
                for (_, w) in &mut res {
                    w.push(f.clone());
                }
            }
        }
    }
    res
}

/// Moves `gamma5` to the right and barred gammas to the left: (sign, barred
/// slots, an odd number of `gamma5`, hatted slots).
fn split_line(word: &[Dirac]) -> (i64, Vec<Slot>, bool, Vec<Slot>) {
    let mut sign = 1;
    let mut g5 = 0;
    for (i, f) in word.iter().enumerate() {
        if matches!(f, Dirac::Gamma5) {
            g5 += 1;
            let nbar = word[i + 1..]
                .iter()
                .filter(|g| matches!(g, Dirac::Gamma(Space::Bar, _)))
                .count();
            if nbar % 2 == 1 {
                sign = -sign;
            }
        }
    }
    let gam: Vec<&Dirac> = word
        .iter()
        .filter(|f| !matches!(f, Dirac::Gamma5))
        .collect();
    let mut inv = 0;
    let mut nh = 0;
    for f in &gam {
        match f {
            Dirac::Gamma(Space::Hat, _) => nh += 1,
            _ => inv += nh,
        }
    }
    if inv % 2 == 1 {
        sign = -sign;
    }
    let bar = gam
        .iter()
        .filter_map(|f| match f {
            Dirac::Gamma(Space::Bar, s) => Some(s.clone()),
            _ => None,
        })
        .collect();
    let hat = gam
        .iter()
        .filter_map(|f| match f {
            Dirac::Gamma(Space::Hat, s) => Some(s.clone()),
            _ => None,
        })
        .collect();
    (sign, bar, g5 % 2 == 1, hat)
}

/// One occurrence of a barred label: (value, assignment, metric factor); the
/// second occurrence of a contracted label consumes it with `eta(v)` (lowering).
fn use_label(
    asg: &BTreeMap<String, u8>,
    lab: &str,
    nocc: &BTreeMap<String, usize>,
) -> Vec<(u8, BTreeMap<String, u8>, i64)> {
    if let Some(v) = asg.get(lab) {
        let mut d = asg.clone();
        if nocc.get(lab) == Some(&2) {
            d.remove(lab);
            return vec![(*v, d, eta(*v))];
        }
        return vec![(*v, d, 1)];
    }
    BAR.iter()
        .map(|v| {
            let mut d = asg.clone();
            d.insert(lab.to_owned(), *v);
            (*v, d, 1)
        })
        .collect()
}

type BState = BTreeMap<(Vec<Vec<u8>>, BTreeMap<String, u8>, Vec<BarFactor>), C>;

fn reduce_concrete(
    coef: &C,
    clines: &[Vec<Dirac>],
    cbos: &[Bosonic],
    whole: &[Whole],
) -> Result<Coordinates, ReduceError> {
    let per_line: Vec<Vec<(C, Vec<Dirac>)>> = clines.iter().map(|l| expand_projectors(l)).collect();
    let mut out = Coordinates::default();
    for combo in product(&per_line) {
        let mut c = coef.clone();
        let mut bars: Vec<(Vec<Slot>, bool)> = Vec::new();
        let mut hats: Vec<Vec<Slot>> = Vec::new();
        for (cc, w) in &combo {
            c = c.mul(cc);
            let (s, b, e, h) = split_line(w);
            c = c.scale(s);
            bars.push((b, e));
            hats.push(h);
        }
        let bar_bos: Vec<&Bosonic> = cbos
            .iter()
            .filter(|f| {
                matches!(
                    f,
                    Bosonic::Metric(Space::Bar, ..)
                        | Bosonic::Mom(Space::Bar, ..)
                        | Bosonic::Dot(Space::Bar, ..)
                        | Bosonic::Eps(_)
                )
            })
            .collect();
        let hat_bos: Vec<&Bosonic> = cbos
            .iter()
            .filter(|f| {
                matches!(
                    f,
                    Bosonic::Metric(Space::Hat, ..)
                        | Bosonic::Mom(Space::Hat, ..)
                        | Bosonic::Dot(Space::Hat, ..)
                )
            })
            .collect();
        let n_dh = cbos.iter().filter(|f| matches!(f, Bosonic::Dh)).count();
        let mut nocc: BTreeMap<String, usize> = BTreeMap::new();
        for (b, _) in &bars {
            for s in b {
                if let Slot::Index(l) = s {
                    *nocc.entry(l.clone()).or_default() += 1;
                }
            }
        }
        for f in &bar_bos {
            for l in bos_labels(f) {
                *nocc.entry(l).or_default() += 1;
            }
        }
        // ---- barred part: explicit components
        let mut bstate: BState = BTreeMap::new();
        bstate.insert(
            (vec![Vec::new(); bars.len()], BTreeMap::new(), Vec::new()),
            C::int(1),
        );
        let push =
            |m: &mut BState, k: (Vec<Vec<u8>>, BTreeMap<String, u8>, Vec<BarFactor>), v: C| {
                let e = m.entry(k).or_insert_with(C::zero);
                *e = e.add(&v);
            };
        for f in &bar_bos {
            let mut new: BState = BTreeMap::new();
            for ((ss, asg, mono), cv) in &bstate {
                match f {
                    Bosonic::Metric(_, a, b) => {
                        for (v1, a1, e1) in use_label(asg, a, &nocc) {
                            for (v2, a2, e2) in use_label(&a1, b, &nocc) {
                                if v1 == v2 {
                                    // g^{v v} = eta(v), times the lowering of consumed labels
                                    let w = eta(v1) * e1 * e2;
                                    push(&mut new, (ss.clone(), a2, mono.clone()), cv.scale(w));
                                }
                            }
                        }
                    }
                    Bosonic::Mom(_, m, l) => {
                        for (v1, a1, e1) in use_label(asg, l, &nocc) {
                            let mut m2 = mono.clone();
                            m2.push(BarFactor::Mom(m.clone(), v1));
                            m2.sort();
                            push(&mut new, (ss.clone(), a1, m2), cv.scale(e1));
                        }
                    }
                    Bosonic::Eps(ls) => {
                        let mut stack: Vec<EpsFrame> = vec![(0, asg.clone(), Vec::new(), 1)];
                        while let Some((i, a, vals, w)) = stack.pop() {
                            if i == 4 {
                                let set: BTreeSet<u8> = vals.iter().copied().collect();
                                if set.len() < 4 {
                                    continue;
                                }
                                let mut sg = 1;
                                for x in 0..4 {
                                    for y in x + 1..4 {
                                        if vals[x] > vals[y] {
                                            sg = -sg;
                                        }
                                    }
                                }
                                push(&mut new, (ss.clone(), a, mono.clone()), cv.scale(sg * w));
                                continue;
                            }
                            for (v, a2, e) in use_label(&a, &ls[i], &nocc) {
                                let mut v2 = vals.clone();
                                v2.push(v);
                                stack.push((i + 1, a2, v2, w * e));
                            }
                        }
                    }
                    Bosonic::Dot(_, p, q) => {
                        for v in BAR {
                            let mut m2 = mono.clone();
                            m2.push(BarFactor::Mom(p.clone(), v));
                            m2.push(BarFactor::Mom(q.clone(), v));
                            m2.sort();
                            push(&mut new, (ss.clone(), asg.clone(), m2), cv.scale(eta(v)));
                        }
                    }
                    _ => unreachable!(),
                }
            }
            new.retain(|_, v| !v.is_zero());
            bstate = new;
        }
        for (li, (b, e)) in bars.iter().enumerate() {
            // gamma5 = i gammabar^0 gammabar^1 gammabar^2 gammabar^3
            let mut word: Vec<Option<Slot>> = b.iter().cloned().map(Some).collect();
            if *e {
                word.extend([None, None, None, None]);
            }
            let mut g5_dir = 0u8;
            let mut g5_phase = false;
            for f in &word {
                let mut new: BState = BTreeMap::new();
                for ((ss, asg, mono), cv) in &bstate {
                    let opts: Vec<BarOption> = match f {
                        None => vec![(g5_dir, asg.clone(), mono.clone(), 1)],
                        Some(Slot::Index(l)) => use_label(asg, l, &nocc)
                            .into_iter()
                            .map(|(v, a, w)| (v, a, mono.clone(), w))
                            .collect(),
                        Some(Slot::Mom(m)) => BAR
                            .iter()
                            .map(|v| {
                                let mut m2 = mono.clone();
                                m2.push(BarFactor::Mom(m.clone(), *v));
                                m2.sort();
                                // pslash = p_mu gamma^mu = eta(v) p^v gamma^v
                                (*v, asg.clone(), m2, eta(*v))
                            })
                            .collect(),
                    };
                    for (v, a, m, w) in opts {
                        let (s, s2) = bar_mul_right(&ss[li], v);
                        let mut ss2 = ss.clone();
                        ss2[li] = s2;
                        push(&mut new, (ss2, a, m), cv.scale(s * w));
                    }
                }
                new.retain(|_, v| !v.is_zero());
                bstate = new;
                if f.is_none() {
                    g5_dir += 1;
                    g5_phase = true;
                }
            }
            if g5_phase {
                for v in bstate.values_mut() {
                    *v = v.mul(&C::i());
                }
            }
        }
        // ---- hatted part: symbolic
        let mut mono: Vec<HatFactor> = Vec::new();
        let mut hc = Poly::constant(C::int(1));
        for f in &hat_bos {
            let g = match f {
                Bosonic::Metric(_, a, b) => {
                    gfactor(&Slot::Index(a.clone()), &Slot::Index(b.clone()))
                }
                Bosonic::Mom(_, m, l) => Some(HatFactor::Mom(m.clone(), l.clone())),
                Bosonic::Dot(_, p, q) => gfactor(&Slot::Mom(p.clone()), &Slot::Mom(q.clone())),
                _ => unreachable!(),
            };
            match g {
                None => hc = hc.mul(&Poly::dh()),
                Some(g) => mono.push(g),
            }
        }
        for _ in 0..n_dh {
            hc = hc.mul(&Poly::dh());
        }
        let Some((ts0, m0, c0)) = normalize(&vec![Vec::new(); hats.len()], &mono, hc)? else {
            continue;
        };
        let mut hstate: HState = BTreeMap::from([((ts0, m0), c0)]);
        for (li, h) in hats.iter().enumerate() {
            hstate = hat_line(h, hstate, li)?;
        }
        // ---- combine
        for ((ss, asg, bmono), bc) in &bstate {
            let mut bkey: Vec<BarFactor> = bmono.clone();
            bkey.extend(asg.iter().map(|(l, v)| BarFactor::Index(l.clone(), *v)));
            bkey.sort();
            for ((ts, hmono), hcoef) in &hstate {
                let (ts2, sign) = canon_cross(ts);
                let mut hm = hmono.clone();
                hm.sort();
                let key = Key {
                    lines: ss.iter().cloned().zip(ts2).collect(),
                    barred: bkey.clone(),
                    hatted: hm,
                    whole: whole.to_vec(),
                };
                out.add(key, hcoef.scale(&c.mul(bc).scale(sign)));
            }
        }
    }
    Ok(out)
}

/// Canonical names for hatted labels contracted across lines; the sign of the re-sorting.
fn canon_cross(ts: &[Vec<Slot>]) -> (Vec<Vec<Slot>>, i64) {
    let mut cnt: BTreeMap<&String, usize> = BTreeMap::new();
    for t in ts {
        for s in t {
            if let Slot::Index(l) = s {
                *cnt.entry(l).or_default() += 1;
            }
        }
    }
    let dummies: Vec<String> = cnt
        .into_iter()
        .filter(|(_, n)| *n > 1)
        .map(|(l, _)| l.clone())
        .collect();
    if dummies.is_empty() {
        return (ts.to_vec(), 1);
    }
    let mut best: Option<(Vec<Vec<Slot>>, i64)> = None;
    for perm in permutations(dummies.len()) {
        let ren: BTreeMap<&String, String> = dummies
            .iter()
            .enumerate()
            .map(|(i, d)| (d, format!("~{}", perm[i])))
            .collect();
        let mut sign = 1;
        let mut ts2 = Vec::new();
        for t in ts {
            let t2: Vec<Slot> = t
                .iter()
                .map(|s| match s {
                    Slot::Index(l) => Slot::Index(ren.get(l).cloned().unwrap_or_else(|| l.clone())),
                    other => other.clone(),
                })
                .collect();
            let (sg, t3) = sort_slots(&t2).expect("distinct slots");
            sign *= sg;
            ts2.push(t3);
        }
        if best.as_ref().is_none_or(|(b, _)| ts2 < *b) {
            best = Some((ts2, sign));
        }
    }
    best.expect("a permutation")
}

/// Every permutation of `0..n`.
fn permutations(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for p in permutations(n - 1) {
        for i in 0..=p.len() {
            let mut q = p.clone();
            q.insert(i, n - 1);
            out.push(q);
        }
    }
    out
}

mod fast;
pub mod lorentz;

pub use lorentz::{hatted_by_value, lorentz_terms};

// ------------------------------------------------------------------------------------------ views

/// The C12 split: the part with every `b = 0`, no hatted bosonic factor and
/// no `dh` (four-dimensional), against the rest (hatted). A coordinate whose
/// coefficient carries `dh` gives its `dh`-free part to the first and the rest
/// to the second. Full bosonic objects not linked to a Dirac index were kept
/// whole by [`reduce`] (never split).
pub fn c12_split(c: &Coordinates) -> (Coordinates, Coordinates) {
    let mut four = Coordinates::default();
    let mut hatted = Coordinates::default();
    for (k, v) in &c.0 {
        let pure = k.b() == 0 && k.hatted.is_empty();
        if pure && !v.has_dh() {
            four.0.insert(k.clone(), v.clone());
        } else if pure {
            if let Some(c0) = v.0.get(&0) {
                four.0.insert(k.clone(), Poly::constant(c0.clone()));
            }
            let rest = Poly(
                v.0.iter()
                    .filter(|(p, _)| **p > 0)
                    .map(|(p, x)| (*p, x.clone()))
                    .collect(),
            );
            hatted.0.insert(k.clone(), rest);
        } else {
            hatted.0.insert(k.clone(), v.clone());
        }
    }
    (four, hatted)
}

/// C12 (ii) on one object: `true` when it has a hatted part (flagged).
///
/// # Errors
///
/// As [`reduce`].
pub fn c12_flagged(terms: &[Term]) -> Result<bool, ReduceError> {
    let c = reduce(terms, false)?;
    Ok(!c12_split(&c).1.is_zero())
}

// ------------------------------------------------------------------------------------------ from the vocabulary

/// A product term of the crate's coefficient vocabulary
/// ([`crate::functional::heads`]) as reducer input: Dirac chains are followed
/// through their spinor indices (`gamma(mu,s,t)`, `gammabar`, `gammahat`,
/// `gamma5(s,t)`, `PL`, `PR`, spinor `delta`), open chains become lines in the
/// order of their end labels, closed chains traces (`Tr 1 = 4`); `g`, `gbar`,
/// `ghat` with Lorentz indices, `p(k,mu)`, `sp`, `spbar`, `sphat`, `eps`; `d`
/// is `4 + dh`. Every other factor (couplings, parameters, group tensors,
/// Kronecker deltas of other spaces) is kept whole as a named scalar: it is a
/// coefficient, never split.
#[derive(Clone, Debug)]
pub struct TextTerm {
    /// The reducer input of the open lines and bosonic factors.
    pub term: Term,
    /// Closed chains (traces), each a word.
    pub traces: Vec<Vec<Dirac>>,
    /// The end labels of every open line (start, end).
    pub ends: Vec<(String, String)>,
}

/// Reads an expression of the crate's coefficient vocabulary as a sum of
/// [`TextTerm`]s (expanded).
///
/// # Errors
///
/// [`ReduceError::Input`] for a spinor index used other than as a chain link,
/// a non-integer power of a Dirac or Lorentz object, a number that is not a
/// complex rational.
pub fn text_terms(expr: &symbolica::atom::Atom) -> Result<Vec<TextTerm>, ReduceError> {
    use symbolica::atom::{AtomCore, AtomView};
    let e = expr.expand();
    let mut out = Vec::new();
    match e.as_view() {
        AtomView::Add(a) => {
            for t in a.iter() {
                out.push(text_term(t)?);
            }
        }
        v => {
            if !e.is_zero() {
                out.push(text_term(v)?);
            }
        }
    }
    Ok(out)
}

fn number(view: symbolica::atom::AtomView) -> Option<C> {
    use symbolica::{atom::AtomView, coefficient::CoefficientView};
    let AtomView::Num(n) = view else {
        return None;
    };
    match n.get_coeff_view() {
        CoefficientView::Natural(a, b, c, d) => Some(C {
            re: Rational::from((a, b)),
            im: Rational::from((c, d)),
        }),
        CoefficientView::Large(re, im) => Some(C {
            re: re.to_rat(),
            im: im.to_rat(),
        }),
        _ => None,
    }
}

fn text_term(view: symbolica::atom::AtomView) -> Result<TextTerm, ReduceError> {
    use symbolica::atom::AtomView;
    let h = crate::functional::heads();
    let bad = |w: String| ReduceError::Input(w);
    let mut coef = C::int(1);
    let mut bos: Vec<Bosonic> = Vec::new();
    // spinor links: (kind, from, to)
    let mut links: Vec<(Dirac, String, String)> = Vec::new();
    let mut dh_powers: u32 = 0;
    let mut factors: Vec<(symbolica::atom::Atom, u32)> = Vec::new();
    match view {
        AtomView::Mul(m) => {
            for f in m.iter() {
                factors.push((f.to_owned(), 1));
            }
        }
        v => factors.push((v.to_owned(), 1)),
    }
    let label = |a: AtomView| -> Result<(String, bool), ReduceError> {
        // (name, is_spinor)
        match a {
            AtomView::Fun(f) if f.get_symbol() == h.lor => Ok((format!("l{}", a), false)),
            AtomView::Fun(f) if f.get_symbol() == h.spin => Ok((format!("s{}", a), true)),
            other => Err(ReduceError::Input(format!(
                "an index {other} of an unknown space"
            ))),
        }
    };
    let mut k = 0;
    while k < factors.len() {
        let (f, n) = factors[k].clone();
        k += 1;
        if let Some(c) = number(f.as_view()) {
            for _ in 0..n {
                coef = coef.mul(&c);
            }
            continue;
        }
        match f.as_view() {
            AtomView::Pow(p) => {
                let (b, e) = p.get_base_exp();
                let Some(C { re, im }) = number(e) else {
                    bos.push(Bosonic::Opaque(f.to_canonical_string()));
                    continue;
                };
                let ok = im.is_zero() && re.is_integer() && !re.is_negative();
                let Ok(times) =
                    u32::try_from(re.numerator().to_string().parse::<i64>().unwrap_or(-1))
                else {
                    bos.push(Bosonic::Opaque(f.to_canonical_string()));
                    continue;
                };
                if !ok {
                    bos.push(Bosonic::Opaque(f.to_canonical_string()));
                    continue;
                }
                factors.push((b.to_owned(), n * times));
            }
            AtomView::Var(v) if v.get_symbol() == h.d => dh_powers += n,
            AtomView::Fun(fun) => {
                let s = fun.get_symbol();
                let args: Vec<AtomView> = fun.iter().collect();
                let rep = |n: u32, x: Bosonic, bos: &mut Vec<Bosonic>| {
                    for _ in 0..n {
                        bos.push(x.clone());
                    }
                };
                let space_of = |s: symbolica::atom::Symbol| {
                    if s == h.gbar || s == h.spbar || s == h.gammabar {
                        Space::Bar
                    } else if s == h.ghat || s == h.sphat || s == h.gammahat {
                        Space::Hat
                    } else {
                        Space::Full
                    }
                };
                if s == h.gamma || s == h.gammabar || s == h.gammahat {
                    if n != 1 || args.len() != 3 {
                        return Err(bad(format!("a gamma matrix {f} (power {n})")));
                    }
                    let (mu, sp) = label(args[0])?;
                    let (a, sa) = label(args[1])?;
                    let (b, sb) = label(args[2])?;
                    if sp || !sa || !sb {
                        return Err(bad(format!("the indices of {f}")));
                    }
                    links.push((Dirac::Gamma(space_of(s), Slot::Index(mu)), a, b));
                } else if s == h.gamma5 || s == h.pl || s == h.pr {
                    if n != 1 || args.len() != 2 {
                        return Err(bad(format!("{f} (power {n})")));
                    }
                    let (a, _) = label(args[0])?;
                    let (b, _) = label(args[1])?;
                    let d = if s == h.gamma5 {
                        Dirac::Gamma5
                    } else if s == h.pl {
                        Dirac::PL
                    } else {
                        Dirac::PR
                    };
                    links.push((d, a, b));
                } else if s == h.delta && args.len() == 2 && label(args[0]).is_ok_and(|x| x.1) {
                    if n != 1 {
                        return Err(bad(format!("a power of a spinor delta {f}")));
                    }
                    let (a, _) = label(args[0])?;
                    let (b, _) = label(args[1])?;
                    links.push((identity_marker(), a, b));
                } else if (s == h.g || s == h.gbar || s == h.ghat)
                    && args.len() == 2
                    && label(args[0]).is_ok_and(|x| !x.1)
                {
                    let (a, _) = label(args[0])?;
                    let (b, _) = label(args[1])?;
                    rep(n, Bosonic::Metric(space_of(s), a, b), &mut bos);
                } else if s == h.p && args.len() == 2 {
                    let (mu, _) = label(args[1])?;
                    rep(
                        n,
                        Bosonic::Mom(Space::Full, format!("p{}", args[0]), mu),
                        &mut bos,
                    );
                } else if (s == h.sp || s == h.spbar || s == h.sphat) && args.len() == 2 {
                    rep(
                        n,
                        Bosonic::Dot(
                            space_of(s),
                            format!("p{}", args[0]),
                            format!("p{}", args[1]),
                        ),
                        &mut bos,
                    );
                } else if s == h.eps && args.len() == 4 {
                    let ls: Vec<String> = args
                        .iter()
                        .map(|a| label(*a).map(|x| x.0))
                        .collect::<Result<_, _>>()?;
                    let arr: [String; 4] =
                        [ls[0].clone(), ls[1].clone(), ls[2].clone(), ls[3].clone()];
                    rep(n, Bosonic::Eps(arr), &mut bos);
                } else {
                    // a coefficient factor (coupling, parameter, group tensor, ...): kept whole
                    rep(n, Bosonic::Opaque(f.to_canonical_string()), &mut bos);
                }
            }
            _ => {
                for _ in 0..n {
                    bos.push(Bosonic::Opaque(f.to_canonical_string()));
                }
            }
        }
    }
    // `d = 4 + dh`: `d^n` is recorded by a marker and expanded by `reduce_text`
    let (lines, traces, ends) = chains(&links)?;
    let mut term = Term {
        coef,
        lines,
        bosonic: bos,
    };
    for _ in 0..dh_powers {
        term.bosonic.push(Bosonic::Opaque(D_MARK.into()));
    }
    Ok(TextTerm { term, traces, ends })
}

/// The marker of a factor `d` (expanded as `4 + dh` by [`reduce_text`]).
const D_MARK: &str = "\u{1}d";

/// The spinor `delta` as a chain link (the identity).
fn identity_marker() -> Dirac {
    Dirac::Gamma(Space::Bar, Slot::Mom("\u{1}identity".into()))
}

/// Follows the spinor links into open chains (ordered by their start labels)
/// and closed chains.
#[allow(clippy::type_complexity)]
fn chains(
    links: &[(Dirac, String, String)],
) -> Result<(Vec<Vec<Dirac>>, Vec<Vec<Dirac>>, Vec<(String, String)>), ReduceError> {
    let mut by_start: BTreeMap<&String, usize> = BTreeMap::new();
    let mut ends: BTreeSet<&String> = BTreeSet::new();
    for (i, (_, a, b)) in links.iter().enumerate() {
        if by_start.insert(a, i).is_some() {
            return Err(ReduceError::Input(format!(
                "the spinor index {a} starts two links"
            )));
        }
        if !ends.insert(b) {
            return Err(ReduceError::Input(format!(
                "the spinor index {b} ends two links"
            )));
        }
    }
    let mut used = vec![false; links.len()];
    let mut open: Vec<(String, String, Vec<Dirac>)> = Vec::new();
    for (i, (_, a, _)) in links.iter().enumerate() {
        if ends.contains(a) {
            continue;
        }
        let mut word = Vec::new();
        let mut j = i;
        loop {
            used[j] = true;
            let (d, _, b) = &links[j];
            if *d != identity_marker() {
                word.push(d.clone());
            }
            match by_start.get(b) {
                Some(n) => j = *n,
                None => {
                    open.push((a.clone(), b.clone(), word));
                    break;
                }
            }
        }
    }
    let mut traces = Vec::new();
    for i in 0..links.len() {
        if used[i] {
            continue;
        }
        let mut word = Vec::new();
        let mut j = i;
        while !used[j] {
            used[j] = true;
            let (d, _, b) = &links[j];
            if *d != identity_marker() {
                word.push(d.clone());
            }
            j = by_start[b];
        }
        traces.push(word);
    }
    open.sort_by(|x, y| (&x.0, &x.1).cmp(&(&y.0, &y.1)));
    let ends = open
        .iter()
        .map(|(a, b, _)| (a.clone(), b.clone()))
        .collect();
    Ok((open.into_iter().map(|(_, _, w)| w).collect(), traces, ends))
}

/// The coordinates of an expression of the crate's vocabulary: open lines in
/// the order of their end labels (equal end labels across the terms are
/// required for a sum), traces taken (`Tr E(S, T) = 4 delta_{S, 0} delta_{T, 0}`),
/// `d = 4 + dh`.
///
/// # Errors
///
/// As [`text_terms`] and [`reduce`]; terms of one sum with different open
/// spinor ends.
pub fn reduce_text(
    expr: &symbolica::atom::Atom,
    split_bosonic: bool,
) -> Result<Coordinates, ReduceError> {
    reduce_text_limited(expr, split_bosonic, MAX_TEXT_TERMS, MAX_COORDINATES)
}

/// The size limits of [`reduce_text`]: input terms (after expansion) and
/// coordinates. The largest measured: 5,300 terms (a one-loop forest key),
/// 92,000 coordinates (a key), 23,275 (a functional of the slow suite).
pub const MAX_TEXT_TERMS: usize = 200_000;
/// See [`MAX_TEXT_TERMS`].
pub const MAX_COORDINATES: usize = 2_000_000;
/// The size limit inside one term's reduction: the products one step would form
/// (each state of the map times the branches of the next factor, counted
/// exactly before the step; the new map holds at most that many states and the
/// step's time is proportional to it). Tested BEFORE the step, so a refused
/// step takes no memory. Calibrated on measurements (one step, dev-optim): the
/// largest legitimate step of the worst-case chain table is 3,879,920 products
/// (eight open slots on one line, 13 s; the two-line output of 2,421,136
/// coordinates needs 2,421,136); the steps that ran away were 6,635,520 and
/// 11,796,480 products (random objects) and 9,123,840 (a growing term). A
/// refusal by this limit is [`ReduceError::TooLarge`] (`decide_zero` then
/// returns the decision by dimensions with the refusal,
/// [`ZeroDecision::DimensionsAfterRefusal`]).
pub const MAX_STEP_PRODUCTS: usize = 5_000_000;

/// The largest number of states one step of a term's reduction held in this
/// process (see [`MAX_STEP_PRODUCTS`]).
#[must_use]
pub fn peak_states() -> usize {
    fast::peak_states()
}

/// Runs `f` with another limit of the products of one step on this thread
/// (for tests of the guard; see [`MAX_STEP_PRODUCTS`]).
#[doc(hidden)]
pub fn with_state_limit<R>(limit: usize, f: impl FnOnce() -> R) -> R {
    fast::with_state_limit(limit, f)
}

/// [`reduce_text`] with explicit size limits.
///
/// # Errors
///
/// [`ReduceError::TooLarge`] beyond a limit; as [`reduce_text`].
pub fn reduce_text_limited(
    expr: &symbolica::atom::Atom,
    split_bosonic: bool,
    max_terms: usize,
    max_coordinates: usize,
) -> Result<Coordinates, ReduceError> {
    // terms equal up to a renaming of their summed labels merged first (the one
    // canonical form of summed labels; a refused term is kept as it is)
    let terms = text_terms(&crate::summed_labels::merge_terms(expr))?;
    if terms.len() > max_terms {
        return Err(ReduceError::TooLarge {
            what: "terms",
            size: terms.len(),
            limit: max_terms,
        });
    }
    let mut out = Coordinates::default();
    let mut memo = fast::Memo::default();
    memo.max_out = Some(max_coordinates);
    let mut ends: Option<Vec<(String, String)>> = None;
    for t in &terms {
        match &ends {
            None => ends = Some(t.ends.clone()),
            Some(e) if *e != t.ends => {
                return Err(ReduceError::Input(format!(
                    "the terms of one sum have different open spinor ends: {e:?} and {:?}",
                    t.ends
                )));
            }
            Some(_) => {}
        }
        let nopen = t.term.lines.len();
        // d^n = (4 + dh)^n
        let n_d = t
            .term
            .bosonic
            .iter()
            .filter(|b| **b == Bosonic::Opaque(D_MARK.into()))
            .count();
        let base: Vec<Bosonic> = t
            .term
            .bosonic
            .iter()
            .filter(|b| **b != Bosonic::Opaque(D_MARK.into()))
            .cloned()
            .collect();
        let mut binom = vec![1i64];
        for _ in 0..n_d {
            let mut next = vec![1i64; binom.len() + 1];
            for j in 1..binom.len() {
                next[j] = binom[j - 1] + binom[j];
            }
            binom = next;
        }
        for (j, b) in binom.iter().enumerate() {
            // (4 + dh)^n = sum_j C(n, j) 4^(n-j) dh^j
            let mut c = t.term.coef.scale(*b);
            for _ in 0..(n_d - j) {
                c = c.scale(4);
            }
            let mut bos = base.clone();
            bos.extend(std::iter::repeat_n(Bosonic::Dh, j));
            let mut lines = t.term.lines.clone();
            lines.extend(t.traces.iter().cloned());
            let term = Term {
                coef: c,
                lines,
                bosonic: bos,
            };
            // traces: only E(0, 0) has a trace, 4
            fast::reduce_term(&term, split_bosonic, Some(nopen), &mut memo, &mut out)?;
            if out.0.len() > max_coordinates {
                return Err(ReduceError::TooLarge {
                    what: "coordinates",
                    size: out.0.len(),
                    limit: max_coordinates,
                });
            }
        }
    }
    Ok(out)
}

// ------------------------------------------------------------------------------------------ decisions

/// The exact coordinates of a local functional: per leg class, its vertex
/// function (momentum conservation imposed) reduced by [`reduce_text`] with
/// full bosonic objects split into their barred and hatted parts. The split
/// is what makes the coordinates canonical for a zero decision: kept whole, a
/// full `p^mu` in one term and `pbar^mu + phat^mu` in another are different
/// keys of one value (keeping them whole is the C12 question, not the value's).
///
/// # Errors
///
/// The vertex functions; as [`reduce_text`].
pub fn functional_coordinates(
    f: &crate::functional::LocalFunctional,
    fields: &crate::fields::FieldTable,
) -> Result<Vec<(Vec<String>, Coordinates)>, ReduceError> {
    let mut out = Vec::new();
    let classes = f
        .leg_classes(fields)
        .map_err(|e| ReduceError::Input(e.to_string()))?;
    for class in classes {
        let legs = crate::functional::standard_legs(fields, &class)
            .map_err(|e| ReduceError::Input(e.to_string()))?;
        let v = f
            .vertex_function(fields, &legs, true)
            .map_err(|e| ReduceError::Input(e.to_string()))?;
        out.push((class, reduce_text(&v, true)?));
    }
    Ok(out)
}

/// The exact zero decision of a local functional: every vertex function's
/// coordinates are the zero polynomial, or vanish modulo the group algebra
/// ([`vanishes_modulo_group`]: the opaque group factors of the coordinates
/// evaluated on the model's explicit group tables).
///
/// # Errors
///
/// As [`functional_coordinates`] and [`vanishes_modulo_group`].
pub fn functional_is_zero(
    f: &crate::functional::LocalFunctional,
    model: &crate::spec::Model,
) -> Result<bool, ReduceError> {
    functional_is_zero_in(f, model, &crate::exact::ZeroFields::standard())
}

/// [`functional_is_zero`] on the fields `fields`. For a model with a symbolic
/// multiplicity the coordinates are those of the flavour pieces
/// ([`flavoured_coordinates`]): the group step sees gauge factors only.
///
/// # Errors
///
/// As [`functional_is_zero`]; [`ReduceError::FlavourSplit`],
/// [`ReduceError::ZeroFields`].
pub fn functional_is_zero_in(
    f: &crate::functional::LocalFunctional,
    model: &crate::spec::Model,
    fields: &crate::exact::ZeroFields,
) -> Result<bool, ReduceError> {
    coordinates_vanish(&model_coordinates(f, model)?, model, fields)
}

/// The coordinates of [`flavoured_coordinates`]: per (leg class, flavour factor text).
pub type FlavouredCoordinates = Vec<((Vec<String>, String), Coordinates)>;

/// The exact coordinates of a local functional of a model with a SYMBOLIC
/// multiplicity, per flavour piece: per leg class and canonical flavour factor
/// (its text, the words library's print form), the flavour-free vertex function
/// ([`crate::flavour_split::split_functional`]) reduced by [`reduce_text`] with
/// full bosonic objects split. A sum is zero exactly when every piece is (on
/// fixed legs distinct canonical factors are independent functions of the
/// matrices and `N_g`), and no piece holds a flavour factor.
///
/// # Errors
///
/// [`ReduceError::FlavourSplit`] (and [`ReduceError::NumericFlavourTrace`] for a
/// closed empty generation cycle); as [`reduce_text`].
pub fn flavoured_coordinates(
    f: &crate::functional::LocalFunctional,
    model: &crate::spec::Model,
) -> Result<FlavouredCoordinates, ReduceError> {
    let mut out = Vec::new();
    for (class, factor, piece) in crate::flavour_split::split_functional(model, f)? {
        out.push(((class, factor.to_string()), reduce_text(&piece, true)?));
    }
    Ok(out)
}

/// The coordinates a zero decision of `model` reduces: [`functional_coordinates`]
/// for a numeric multiplicity (unchanged), [`flavoured_coordinates`] for a
/// symbolic one.
fn model_coordinates(
    f: &crate::functional::LocalFunctional,
    model: &crate::spec::Model,
) -> Result<Vec<(String, Coordinates)>, ReduceError> {
    if model.is_symbolic() {
        Ok(flavoured_coordinates(f, model)?
            .into_iter()
            .map(|((class, factor), c)| (format!("{} {{{factor}}}", class.join(" ")), c))
            .collect())
    } else {
        Ok(functional_coordinates(f, model.fields())?
            .into_iter()
            .map(|(class, c)| (class.join(" "), c))
            .collect())
    }
}

/// Every class's coordinates vanish, exactly or modulo the group algebra (one
/// [`GroupDecider`] for all classes, built only if a class has non-zero
/// coordinates), on the fields `fields`.
fn coordinates_vanish<K>(
    coords: &[(K, Coordinates)],
    model: &crate::spec::Model,
    fields: &crate::exact::ZeroFields,
) -> Result<bool, ReduceError> {
    // The recorded decision for EVERY decision of a symbolic model, also when every coordinate is
    // zero
    crate::ng_cert::admit_fields(model, fields).map_err(ReduceError::ZeroFields)?;
    let mut decider: Option<GroupDecider> = None;
    for (_, c) in coords {
        if c.is_zero() {
            continue;
        }
        let d = match &mut decider {
            Some(d) => d,
            None => decider.insert(GroupDecider::new(model, fields)?),
        };
        if !d.vanishes(c)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether coordinates vanish once their opaque factors are in a unique
/// form. The reduction is exact in the Dirac and Lorentz structure but keeps
/// group and flavour factors as text, so a sum that is zero only by an
/// identity of the group algebra (Fierz identities of `T`, the symmetry of
/// `T^a eps` in SU(2), Jacobi) or by the names of its summed labels has
/// non-zero coordinates. Two steps, each value-preserving:
///
/// 1. summed labels (a label that occurs twice among a key's opaque factors)
///    are renamed canonically (factors ordered by their text with the summed
///    labels masked, every order of tied factors tried and the least form
///    taken, labels numbered by first appearance). This is how FLAVOUR
///    factors (Yukawa matrices: generic, no identities but renaming) and the
///    other non-group factors are made unique;
/// 2. per key without its group factors (and per power of `dh`), the GROUP
///    parts (factors with an adjoint or fundamental label) are evaluated as
///    explicit arrays over their open group labels on the model's tables
///    (SU(3), SU(2) generators, `f`, `d`, `epsf`), each distinct product once
///    per prime (memoised), and summed with the coefficients.
///
/// It cannot say zero for a non-zero: both steps keep the value (a renaming
/// of summed labels; an evaluation that is exact for the given group, in
/// every field of [`crate::exact::decision_fields`], zero only if all say
/// zero, refused by [`crate::exact::fields_verdict`]'s names if they
/// disagree: `FieldsDisagree` for the standard and the independent pair). It says
/// non-zero for a zero only where a summed label is shared between a group
/// factor and a non-group factor, or a tie has more than 720 orders: then the
/// dimensions say zero and [`decide_zero`] refuses (never silent). A group
/// label that is open in one term and summed in another is refused.
///
/// # Errors
///
/// [`ReduceError::Input`] naming the refusal or the evaluator's error.
pub fn vanishes_modulo_group(
    c: &Coordinates,
    model: &crate::spec::Model,
) -> Result<bool, ReduceError> {
    vanishes_modulo_group_in(c, model, &crate::exact::ZeroFields::standard())
}

/// [`vanishes_modulo_group`] on the fields `fields`.
///
/// # Errors
///
/// As [`vanishes_modulo_group`]; [`ReduceError::ZeroFields`] for a symbolic
/// model on a producing field; [`ReduceError::NumericFlavourTrace`] for a
/// flavour delta of a symbolic model.
pub fn vanishes_modulo_group_in(
    c: &Coordinates,
    model: &crate::spec::Model,
    fields: &crate::exact::ZeroFields,
) -> Result<bool, ReduceError> {
    GroupDecider::new(model, fields)?.vanishes(c)
}

/// The ghost numbers whose leg classes bound the group step
/// ([`group_entries_bound`]): the vertex functions decided are those of
/// ghost numbers -1 to 1 and their `b_d` images (ghost number up to 2).
pub const GROUP_BOUND_GHOST_NUMBERS: std::ops::RangeInclusive<i32> = -1..=2;

/// The size limit of the group step ([`vanishes_modulo_group`]), derived by
/// counting, not chosen: the largest dense array over the group labels of the
/// legs of any leg class the model admits ([`crate::classes::leg_classes`],
/// ghost numbers [`GROUP_BOUND_GHOST_NUMBERS`], every leg's adjoint and
/// fundamental labels with their dimensions). A vertex function's open group
/// labels are its legs' labels, so every admissible object fits; a collection
/// whose array over its open group labels is larger is refused by name
/// ([`ReduceError::TooLarge`], before any evaluation; `decide_zero` then
/// returns the decision by dimensions with the refusal). Counted once per
/// model and process. For both Standard-Model builtins: 262,144 (the class
/// `G G G G gh_G gh_G`, ghost number 2: six SU(3) adjoint legs).
///
/// # Errors
///
/// The enumeration of the leg classes; a label the group tables do not know.
pub fn group_entries_bound(model: &crate::spec::Model) -> Result<usize, ReduceError> {
    type Bounds = std::collections::HashMap<String, usize>;
    static BOUNDS: std::sync::OnceLock<std::sync::Mutex<Bounds>> = std::sync::OnceLock::new();
    let name = format!(
        "{} {:?} {} {:?}",
        model.name(),
        model
            .group()
            .factors()
            .iter()
            .map(|f| (f.name().to_owned(), f.n(), f.is_abelian()))
            .collect::<Vec<_>>(),
        model.generations(),
        GROUP_BOUND_GHOST_NUMBERS
    );
    let bounds = BOUNDS.get_or_init(Default::default);
    if let Some(b) = bounds.lock().ok().and_then(|t| t.get(&name).copied()) {
        return Ok(b);
    }
    let err = |e: String| ReduceError::Input(format!("the group step's bound: {e}"));
    let mut bound = 1usize;
    for g in GROUP_BOUND_GHOST_NUMBERS {
        let classes = crate::classes::leg_classes(model, g, None, true, None)
            .map_err(|e| err(format!("ghost number {g}: {e}")))?;
        for c in classes {
            let mut dense = 1usize;
            for f in &c.fields {
                // the dimensions from the slots' spaces (no label is built)
                let info = model.fields().field(f).map_err(|e| err(e.to_string()))?;
                for slot in &info.slots {
                    match &slot.space {
                        crate::fields::Space::Adjoint { dim, .. }
                        | crate::fields::Space::Fundamental { dim, .. } => {
                            dense = dense.saturating_mul(*dim);
                        }
                        _ => {}
                    }
                }
            }
            bound = bound.max(dense);
        }
    }
    if let Ok(mut t) = bounds.lock() {
        t.insert(name, bound);
    }
    Ok(bound)
}

/// The entries of an intermediate tensor while one group product is
/// contracted (sparse; see [`group_entries_bound`]).
pub const MAX_GROUP_INTERMEDIATE: usize = 1 << 21;
/// The entries the group step keeps memoised (its arrays per distinct product);
/// above it the memo is emptied (slower, never larger).
const MAX_GROUP_MEMO: usize = 1 << 24;

thread_local! {
    /// Another limit than [`group_entries_bound`] on this thread (a test may set one).
    static GROUP_LIMIT: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
}

/// Runs `f` with another limit of the group step's arrays on this thread (for
/// tests of the guard).
#[doc(hidden)]
pub fn with_group_limit<R>(limit: usize, f: impl FnOnce() -> R) -> R {
    let old = GROUP_LIMIT.with(|c| c.replace(Some(limit)));
    let r = f();
    GROUP_LIMIT.with(|c| c.set(old));
    r
}

/// The group decision of [`vanishes_modulo_group`] with its memo tables: one
/// per decision of a functional, so that every distinct factor text is parsed
/// once and every distinct group product is evaluated once per prime (not
/// once per term).
struct GroupDecider {
    /// one per field: one per field of [`crate::exact::decision_fields`], in
    /// its order, on the standard fields and for every symbolic model;
    /// otherwise ([`crate::exact::ZeroFields`] of a numeric model off the
    /// standard pair) the two fields given
    evaluators: std::sync::Arc<Vec<crate::groups::explicit::GroupEvaluator>>,
    /// the evaluators are those of [`crate::exact::decision_fields`] (combined
    /// by [`crate::exact::fields_verdict`]); otherwise the two fields given
    standard: bool,
    /// a symbolic model: the producers' bound of the decided object (the step fields,
    /// [`crate::ng_cert::producer_of`]); its decision is the boundary `sm_ng.group_step` of
    /// [`crate::ng_cert`]
    producer: Option<crate::ng_cert::Producer>,
    /// `(model, multiplicity)` of a model with a symbolic multiplicity: a
    /// flavour delta reaching the group step is refused (its flavour is split
    /// off before, [`crate::flavour_split`])
    symbolic: Option<(String, String)>,
    /// a factor text: its atom, its labels, whether it is a group factor
    parsed: std::collections::HashMap<
        String,
        Option<(symbolica::atom::Atom, Vec<symbolica::atom::Atom>, bool)>,
    >,
    /// summed labels renamed, per key's opaque factors
    dummies: DummyCache,
    /// (prime, group product text, open labels) -> its explicit array
    arrays: std::collections::HashMap<(usize, String, String), Vec<u64>>,
    /// the entries held in `arrays`
    memo_entries: usize,
    /// the limit of one array ([`group_entries_bound`], or a test's)
    limit: usize,
}

/// One collection of [`GroupDecider::vanishes`]: the open group labels (union
/// over the terms), the summed ones, and the terms (group product text,
/// complex rational coefficient).
#[derive(Default)]
struct GroupCollection {
    open: BTreeMap<String, symbolica::atom::Atom>,
    summed: BTreeSet<String>,
    items: Vec<(String, Rational, Rational)>,
}

impl GroupDecider {
    /// The decider of `model` on the two fields `fields` (an argument for a
    /// numeric model; a symbolic model takes no caller's fields, only its
    /// step's are admitted and it decides in every field of the one function:
    /// [`crate::ng_cert::admit_fields`]).
    fn new(model: &crate::spec::Model, fields: &crate::exact::ZeroFields) -> Result<Self, ReduceError> {
        use crate::groups::explicit::GroupEvaluator;
        type Tables = std::collections::HashMap<String, std::sync::Arc<Vec<GroupEvaluator>>>;
        crate::ng_cert::admit_fields(model, fields).map_err(ReduceError::ZeroFields)?;
        // the tables are built once per group, number of generations and set of
        // fields (building them costs seconds; a decision needs them often); a
        // symbolic multiplicity has its own entry (its evaluators refuse a closed
        // flavour delta)
        static TABLES: std::sync::OnceLock<std::sync::Mutex<Tables>> = std::sync::OnceLock::new();
        let mut name = format!(
            "{:?} {}",
            model
                .group()
                .factors()
                .iter()
                .map(|f| (f.name().to_owned(), f.n(), f.is_abelian()))
                .collect::<Vec<_>>(),
            model.generations()
        );
        if let Some(symbol) = model.multiplicity().symbol() {
            name.push_str(&format!(" symbolic {} {}", model.name(), symbol));
        }
        // the fields of the one function: on the standard fields and for every symbolic model
        let four = fields.is_standard() || model.is_symbolic();
        if !four {
            name.push_str(&format!(" fields {:?}", fields.primes()));
        }
        let ev = |field: &crate::exact::PrimeField| {
            GroupEvaluator::for_model(model, field.clone(), crate::fingerprint::ISign::Plus)
                .map_err(|e| ReduceError::Input(format!("the group decision: {e}")))
        };
        let tables = TABLES.get_or_init(Default::default);
        let cached = tables.lock().ok().and_then(|t| t.get(&name).cloned());
        let evaluators = match cached {
            Some(e) => e,
            None => {
                let e = if four {
                    // every field of the one function
                    std::sync::Arc::new(
                        crate::exact::decision_fields()
                            .iter()
                            .map(|df| ev(&df.field))
                            .collect::<Result<Vec<_>, _>>()?,
                    )
                } else {
                    // the two fields given
                    let [first, second] = fields.fields();
                    std::sync::Arc::new(vec![ev(first)?, ev(second)?])
                };
                if let Ok(mut t) = tables.lock() {
                    t.insert(name, e.clone());
                }
                e
            }
        };
        Ok(Self {
            evaluators,
            standard: fields.is_standard(),
            // the producers of a symbolic model's object: the step's window (no caller's fields choose
            // anything of the decision)
            producer: model
                .is_symbolic()
                .then_some(crate::ng_cert::Producer::Window(crate::orders::SYMBOLIC_STEP_PRIMES)),
            symbolic: model
                .multiplicity()
                .symbol()
                .map(|s| (model.name().to_owned(), s.to_owned())),
            parsed: std::collections::HashMap::new(),
            dummies: DummyCache::default(),
            arrays: std::collections::HashMap::new(),
            memo_entries: 0,
            limit: match GROUP_LIMIT.with(std::cell::Cell::get) {
                Some(l) => l,
                None => group_entries_bound(model)?,
            },
        })
    }

    fn parse(
        &mut self,
        s: &str,
    ) -> Option<&(symbolica::atom::Atom, Vec<symbolica::atom::Atom>, bool)> {
        use crate::functional::{LabelKind, label_kind, labels_in};
        use symbolica::atom::Atom;
        self.parsed
            .entry(s.to_owned())
            .or_insert_with(|| {
                let a = Atom::parse(s, "feynkit_renorm", Default::default()).ok()?;
                let labels = labels_in(a.as_view());
                let group = labels.iter().any(|l| {
                    matches!(
                        label_kind(l.as_view()),
                        Some(LabelKind::Adjoint | LabelKind::Fundamental)
                    )
                });
                Some((a, labels, group))
            })
            .as_ref()
    }

    fn vanishes(&mut self, c: &Coordinates) -> Result<bool, ReduceError> {
        let err = |e: String| ReduceError::Input(format!("the group decision: {e}"));
        // first the cheap step: summed labels renamed canonically; a sum zero only by
        // the names of its summed labels is decided here, without the tables
        let mut renamed = Coordinates::default();
        for (k, v) in &c.0 {
            let mut k2 = k.clone();
            // Kronecker deltas of flavour and group labels contracted first
            let (whole, trace) = self.contract_deltas(&k.whole)?;
            k2.whole = canonical_dummies(&whole, &mut self.dummies)?;
            renamed.add(
                k2,
                if trace == 1 {
                    v.clone()
                } else {
                    v.scale(&C::int(trace))
                },
            );
        }
        if renamed.is_zero() {
            return Ok(true);
        }
        // per key without its group factors (and per power of dh): the group parts of
        // its terms, as products of factor texts
        let mut collections: BTreeMap<String, GroupCollection> = BTreeMap::new();
        for (k, v) in &renamed.0 {
            let mut stripped = k.clone();
            let mut kept = Vec::new();
            let mut group_texts: Vec<String> = Vec::new();
            let mut counts: BTreeMap<String, (symbolica::atom::Atom, usize)> = BTreeMap::new();
            for w in &k.whole {
                let parsed = match w {
                    Whole::Opaque(s) if s != D_MARK => self.parse(s).map(|p| (s, p)),
                    _ => None,
                };
                match parsed {
                    Some((s, (_, labels, true))) => {
                        for l in labels {
                            counts
                                .entry(symbolica::atom::AtomCore::to_canonical_string(l))
                                .or_insert((l.clone(), 0))
                                .1 += 1;
                        }
                        group_texts.push(s.clone());
                    }
                    _ => kept.push(w.clone()),
                }
            }
            group_texts.sort();
            let group_text = group_texts.join(GROUP_SEP);
            stripped.whole = kept;
            for (p, x) in &v.0 {
                let entry = collections
                    .entry(format!("{stripped:?} dh^{p}"))
                    .or_default();
                for (s, (l, n)) in &counts {
                    if *n == 1 {
                        if entry.summed.contains(s) {
                            return Err(err(format!(
                                "the label {s} is open in one term and summed in another"
                            )));
                        }
                        entry.open.entry(s.clone()).or_insert_with(|| l.clone());
                    } else {
                        if entry.open.contains_key(s) {
                            return Err(err(format!(
                                "the label {s} is open in one term and summed in another"
                            )));
                        }
                        entry.summed.insert(s.clone());
                    }
                }
                entry
                    .items
                    .push((group_text.clone(), x.re.clone(), x.im.clone()));
            }
        }
        let mut answers = vec![true; self.evaluators.len()];
        // inside a decision (a symbolic model's standard pair is evaluated with the independent pair)
        crate::exact::in_decision(|| -> Result<(), ReduceError> {
            for (which, answer) in answers.iter_mut().enumerate() {
                for col in collections.values() {
                    if !self.collection_vanishes(which, col)? {
                        *answer = false;
                        break;
                    }
                }
            }
            Ok(())
        })?;
        if let Some(producer) = &self.producer {
            // a symbolic model: the boundary `sm_ng.group_step`
            return crate::ng_cert::verdict(crate::ng_cert::Boundary::GroupStep, producer, &answers).map_err(
                |e| match e {
                    crate::ng_cert::CertError::Fields { refusal, .. } => ReduceError::Fields(refusal),
                    e => ReduceError::Input(format!("the group decision: {e}")),
                },
            );
        }
        if self.standard {
            return crate::exact::fields_verdict(&answers).map_err(ReduceError::Fields);
        }
        // the two fields given: they must agree
        if answers.iter().any(|a| *a != answers[0]) {
            return Err(err("the two primes disagree".into()));
        }
        Ok(answers[0])
    }

    /// The opaque factors of a key with their Kronecker deltas of flavour and
    /// group labels contracted (value-preserving): `delta(i, j) X(.., j, ..)`
    /// with `j` summed between the two becomes `X(.., i, ..)`, `delta(i, i)` the
    /// dimension of the label's space (returned as a factor). A delta with two
    /// open labels stays. Without such a delta the factors are returned as
    /// they are.
    fn contract_deltas(&mut self, whole: &[Whole]) -> Result<(Vec<Whole>, i64), ReduceError> {
        use crate::functional::{LabelKind, heads, label_kind, labels_in, rename};
        use symbolica::atom::{Atom, AtomCore, AtomView};
        let err = |e: String| ReduceError::Input(format!("the group decision: {e}"));
        // a cheap filter on the text (the canonical text carries the head's
        // attributes between the namespace and the name); the head is checked
        // on the parsed factor
        let delta_head = "::delta(";
        if !whole
            .iter()
            .any(|w| matches!(w, Whole::Opaque(s) if s.contains(delta_head)))
        {
            return Ok((whole.to_vec(), 1));
        }
        let (opaque, mut out): (Vec<Whole>, Vec<Whole>) = whole
            .iter()
            .cloned()
            .partition(|w| matches!(w, Whole::Opaque(s) if s != D_MARK));
        let mut atoms: Vec<Atom> = Vec::new();
        for w in &opaque {
            let Whole::Opaque(s) = w else { continue };
            match Atom::parse(s, "feynkit_renorm", Default::default()) {
                Ok(a) => atoms.push(a),
                // an unreadable factor: nothing contracted (never a zero by it)
                Err(_) => return Ok((whole.to_vec(), 1)),
            }
        }
        let summable = |l: &Atom| {
            matches!(
                label_kind(l.as_view()),
                Some(LabelKind::Flavour | LabelKind::Adjoint | LabelKind::Fundamental)
            )
        };
        let mut trace = 1i64;
        'contract: loop {
            let occurrences: Vec<Vec<Atom>> =
                atoms.iter().map(|a| labels_in(a.as_view())).collect();
            for (idx, a) in atoms.iter().enumerate() {
                let AtomView::Fun(fun) = a.as_view() else {
                    continue;
                };
                if fun.get_symbol() != heads().delta || fun.get_nargs() != 2 {
                    continue;
                }
                let args: Vec<Atom> = fun.iter().map(|x| x.to_owned()).collect();
                if !summable(&args[0])
                    || label_kind(args[0].as_view()) != label_kind(args[1].as_view())
                {
                    continue;
                }
                // a symbolic model's flavour is split off before the group step: a flavour
                // delta here (open or closed) is refused, never contracted or counted
                if label_kind(args[0].as_view()) == Some(LabelKind::Flavour)
                    && let Some((model, multiplicity)) = &self.symbolic
                {
                    return Err(ReduceError::NumericFlavourTrace(crate::spec::NumericFlavourTrace {
                        model: model.clone(),
                        multiplicity: multiplicity.clone(),
                        site: "dirac_basis::GroupDecider::contract_deltas".into(),
                        what: format!(
                            "the flavour delta {} (a symbolic model's flavour is split off before the group step)",
                            a.to_canonical_string()
                        ),
                    }));
                }
                if args[0] == args[1] {
                    // a trace: the dimension of the space (refused for a flavour label of a
                    // symbolic multiplicity: N_g, never the sampling size)
                    let dim = self.evaluators[0]
                        .summed_dim(args[0].as_view())
                        .map_err(|e| match e {
                            crate::fingerprint::FingerprintError::NumericFlavourTrace(t) => {
                                ReduceError::NumericFlavourTrace(t)
                            }
                            e => err(e.to_string()),
                        })?;
                    trace *= i64::try_from(dim).map_err(|e| err(e.to_string()))?;
                    let _ = atoms.remove(idx);
                    continue 'contract;
                }
                for (from, to) in [(&args[1], &args[0]), (&args[0], &args[1])] {
                    let total: usize = occurrences
                        .iter()
                        .map(|ls| ls.iter().filter(|l| *l == from).count())
                        .sum();
                    let others: Vec<usize> = (0..atoms.len())
                        .filter(|&o| o != idx && occurrences[o].contains(from))
                        .collect();
                    // summed between the delta and exactly one other factor
                    if total == 2 && others.len() == 1 {
                        let o = others[0];
                        atoms[o] = rename(&atoms[o], &[(from.clone(), to.clone())]);
                        let _ = atoms.remove(idx);
                        continue 'contract;
                    }
                }
            }
            break;
        }
        out.extend(atoms.iter().map(|a| Whole::Opaque(a.to_canonical_string())));
        out.sort();
        Ok((out, trace))
    }

    /// The sum of a collection's terms as one explicit array over its open labels.
    fn collection_vanishes(
        &mut self,
        which: usize,
        col: &GroupCollection,
    ) -> Result<bool, ReduceError> {
        use symbolica::atom::Atom;
        let err = |e: String| ReduceError::Input(format!("the group decision: {e}"));
        let open: Vec<Atom> = col.open.values().cloned().collect();
        let open_key: String = col.open.keys().cloned().collect::<Vec<_>>().join(",");
        let ev = &self.evaluators[which];
        let field = ev.field().clone();
        let i = ev.i();
        // the size of the dense array over the open labels, before anything is taken
        let limit = self.limit;
        let mut dense = 1usize;
        for l in &open {
            let n = ev.label_dim(l.as_view()).map_err(|e| err(e.to_string()))?;
            dense = dense.saturating_mul(n);
        }
        if dense > limit {
            return Err(ReduceError::TooLarge {
                what: "entries of one group array",
                size: dense,
                limit,
            });
        }
        // the coefficients summed per distinct group product first: one array
        // operation per product, not per term
        let mut per_product: BTreeMap<&str, u64> = BTreeMap::new();
        for (text, re, im) in &col.items {
            let coef = field.add(
                field.rational(re).map_err(|e| err(e.to_string()))?,
                field.mul(i, field.rational(im).map_err(|e| err(e.to_string()))?),
            );
            let e = per_product.entry(text.as_str()).or_insert(0);
            *e = field.add(*e, coef);
        }
        let mut acc: Vec<u64> = Vec::new();
        for (text, coef) in per_product {
            if coef == 0 {
                continue;
            }
            let key = (which, text.to_owned(), open_key.clone());
            if !self.arrays.contains_key(&key) {
                let mut product = Atom::num(1);
                for t in text.split(GROUP_SEP).filter(|t| !t.is_empty()) {
                    // the texts were parsed when the collection was built
                    let a = self
                        .parsed
                        .get(t)
                        .and_then(|p| p.as_ref())
                        .map(|p| p.0.clone())
                        .ok_or_else(|| err(format!("unparsed factor {t}")))?;
                    product *= a;
                }
                let (shape, sparse) = self.evaluators[which]
                    .evaluate_sparse_limited(&product, &open, MAX_GROUP_INTERMEDIATE.max(limit))
                    .map_err(|e| match e {
                        crate::fingerprint::FingerprintError::TooLarge { what, size, limit } => {
                            ReduceError::TooLarge { what, size, limit }
                        }
                        // never downgraded to a plain input error (the summed flavour labels
                        // are contracted before, `contract_deltas`, so it is not reached today)
                        crate::fingerprint::FingerprintError::NumericFlavourTrace(t) => {
                            ReduceError::NumericFlavourTrace(t)
                        }
                        e => err(e.to_string()),
                    })?;
                // dense, row-major over the open labels: summing is then a plain loop
                let mut arr = vec![0u64; shape.iter().product::<usize>().max(1)];
                for (ix, v) in sparse {
                    let mut k = 0usize;
                    for (pos, x) in ix.iter().enumerate() {
                        k = k * shape[pos] + x;
                    }
                    arr[k] = v;
                }
                if self.memo_entries + arr.len() > MAX_GROUP_MEMO {
                    self.arrays.clear();
                    self.memo_entries = 0;
                }
                self.memo_entries += arr.len();
                self.arrays.insert(key.clone(), arr);
            }
            let arr = &self.arrays[&key];
            if acc.is_empty() {
                acc = vec![0u64; arr.len()];
            }
            for (a, v) in acc.iter_mut().zip(arr) {
                if *v != 0 {
                    *a = field.add(*a, field.mul(coef, *v));
                }
            }
        }
        Ok(acc.iter().all(|v| *v == 0))
    }
}

/// The separator of the factor texts of a group product.
const GROUP_SEP: &str = "\u{2}";

/// The rule-1 bound of an object counted on its exact coordinates (the object
/// as delivered): per coordinate, `h` = the hatted Dirac rank plus every hatted
/// bosonic factor with an open index, `t` = every hatted scalar product plus
/// the power of `dh` (a hatted trace); `hatted` when any of them is non-zero.
/// Reduce with `split_bosonic = true` first, so that a full bosonic object
/// shows its hatted part.
pub fn rule1_bound(c: &Coordinates) -> crate::orders::TermBound {
    let mut out = crate::orders::TermBound::default();
    for (k, v) in &c.0 {
        let open = k
            .hatted
            .iter()
            .filter(|f| !matches!(f, HatFactor::Dot(..)))
            .count();
        let dots = k.hatted.len() - open;
        let deg = v.0.keys().copied().max().unwrap_or(0) as usize;
        let b = crate::orders::TermBound {
            h: k.b() + open,
            t: dots + deg,
            hatted: k.b() + open + dots + deg > 0,
        };
        out = out.max(b);
    }
    out
}

/// The bound a provider of numbers declares for one class, computed from the
/// key texts it sums (never the generic bound of bare numbers): per key the
/// larger of its count from the text as delivered ([`literal_key_bound`]:
/// literally, independent of any reduction) and the count of its exact
/// coordinates ([`rule1_bound`], full bosonic objects split); the largest over
/// the keys. The literal count alone meets rule 1; the reduced count can only
/// raise it (a reducer that lost a hatted object cannot lower the bound), so
/// the cross-check by the exact reduction does not rest on a bound the reducer
/// made.
///
/// # Errors
///
/// As [`reduce_text`] (a key the reduction refuses refuses its class).
pub fn declaration_from_keys(
    keys: &[symbolica::atom::Atom],
    by: &str,
) -> Result<crate::orders::Declaration, ReduceError> {
    let mut bound = crate::orders::TermBound::default();
    for k in keys {
        bound = bound
            .max(literal_key_bound(k)?)
            .max(rule1_bound(&reduce_text(k, true)?));
    }
    Ok(crate::orders::Declaration {
        bound,
        by: by.to_owned(),
        from: format!(
            "the keys of this class ({} keys, counted on their text as delivered and on their exact reduction, the larger)",
            keys.len()
        ),
    })
}

/// The rule-1 count of a key's text as delivered, by
/// [`crate::orders::TermBound::of_atom`]: hatted and full gamma matrices, and
/// hatted and full metrics and momenta with an open index, in `h`; metrics
/// contracted inside a term, scalar products (full or hatted), two full momenta
/// contracted with each other, powers of a momentum and of `d` in `t`. The open
/// Lorentz labels are those that occur once in a term.
///
/// # Errors
///
/// [`ReduceError::Input`]: a head that carries a Lorentz label and that rule 1
/// has no counting rule for ([`crate::functional::lorentz_heads`]; fail closed).
pub fn literal_key_bound(
    key: &symbolica::atom::Atom,
) -> Result<crate::orders::TermBound, ReduceError> {
    use symbolica::atom::AtomCore;
    let expanded = key.expand();
    let mut open = BTreeSet::new();
    let terms: Vec<symbolica::atom::AtomView> = match expanded.as_view() {
        symbolica::atom::AtomView::Add(a) => a.iter().collect(),
        v => vec![v],
    };
    for t in &terms {
        let mut count: BTreeMap<String, usize> = BTreeMap::new();
        count_lorentz_labels(*t, 1, &mut count);
        open.extend(count.into_iter().filter(|(_, n)| *n == 1).map(|(l, _)| l));
    }
    crate::orders::TermBound::of_atom(expanded.as_view(), &open)
        .map_err(|e| ReduceError::Input(e.to_string()))
}

fn count_lorentz_labels(
    view: symbolica::atom::AtomView,
    times: usize,
    out: &mut BTreeMap<String, usize>,
) {
    use crate::functional::{LabelKind, label_kind};
    use symbolica::atom::AtomView;
    if label_kind(view) == Some(LabelKind::Lorentz) {
        *out.entry(format!("{view}")).or_insert(0) += times;
        return;
    }
    match view {
        AtomView::Fun(f) => f.iter().for_each(|a| count_lorentz_labels(a, times, out)),
        AtomView::Mul(m) => m.iter().for_each(|a| count_lorentz_labels(a, times, out)),
        AtomView::Add(a) => a.iter().for_each(|x| count_lorentz_labels(x, times, out)),
        AtomView::Pow(p) => {
            let (base, exp) = p.get_base_exp();
            let n = match exp {
                AtomView::Num(_) => format!("{exp}").parse::<usize>().unwrap_or(1).max(1),
                _ => 1,
            };
            count_lorentz_labels(base, times * n, out);
        }
        AtomView::Var(_) | AtomView::Num(_) => {}
    }
}

/// The opaque factors of a key with their summed labels (labels of any kind
/// that occur twice among them: group, flavour) renamed by the one canonical
/// form of summed labels ([`crate::summed_labels`]). Two terms that differ only
/// by the names of their summed labels then have the same factors.
fn canonical_dummies(whole: &[Whole], cache: &mut DummyCache) -> Result<Vec<Whole>, ReduceError> {
    let (opaque, mut out): (Vec<Whole>, Vec<Whole>) = whole
        .iter()
        .cloned()
        .partition(|w| matches!(w, Whole::Opaque(s) if s != D_MARK));
    let mut texts: Vec<&str> = opaque
        .iter()
        .map(|w| match w {
            Whole::Opaque(s) => s.as_str(),
            _ => "",
        })
        .collect();
    texts.sort_unstable();
    let key = texts.join(GROUP_SEP);
    if !cache.forms.contains_key(&key) {
        let form = canonical_dummies_of(&opaque)?;
        cache.forms.insert(key.clone(), form);
    }
    out.extend(cache.forms[&key].iter().cloned());
    out.sort();
    Ok(out)
}

/// The memo table of [`canonical_dummies`]: the canonical form of a multiset of
/// opaque factor texts.
#[derive(Default)]
struct DummyCache {
    forms: std::collections::HashMap<String, Vec<Whole>>,
}

/// [`canonical_dummies`] without its memo of forms: the opaque factors renamed
/// by [`crate::summed_labels::canonical_factors`] (the one canonical form of
/// summed labels). A product the form refuses above its tie bound is refused
/// by size ([`ReduceError::TooLarge`], `what` = "orders of tied summed labels":
/// `decide_zero` records the refusal and the dimension rule decides alone); a
/// factor text that does not parse, or any other refusal of the form, is an
/// error. The factors are never kept unrenamed (two names of one product would
/// read as a non-zero) nor dropped (a wrong zero).
fn canonical_dummies_of(whole: &[Whole]) -> Result<Vec<Whole>, ReduceError> {
    use crate::summed_labels::SummedLabelError;
    use symbolica::atom::{Atom, AtomCore};
    let mut out: Vec<Whole> = Vec::new();
    let mut atoms: Vec<Atom> = Vec::new();
    for w in whole {
        match w {
            Whole::Opaque(s) if s != D_MARK => {
                let a = Atom::parse(s, "feynkit_renorm", Default::default()).map_err(|e| {
                    ReduceError::Input(format!("the group step: factor {s:.80}: {e}"))
                })?;
                atoms.push(a);
            }
            other => out.push(other.clone()),
        }
    }
    match crate::summed_labels::canonical_factors(&atoms) {
        Ok(fs) => {
            out.extend(fs.iter().map(|f| Whole::Opaque(f.to_canonical_string())));
            out.sort();
            Ok(out)
        }
        Err(SummedLabelError::TooManyTies { orders, bound, .. }) => Err(ReduceError::TooLarge {
            what: "orders of tied summed labels",
            size: usize::try_from(orders).unwrap_or(usize::MAX),
            limit: usize::try_from(bound).unwrap_or(usize::MAX),
        }),
        Err(e) => Err(ReduceError::Input(format!(
            "the group step: the form of summed labels refused the product: {e}"
        ))),
    }
}

/// With `FEYNKIT_RENORM_DECIDE_TIMING` set: the cumulative time of the exact
/// zero decisions (reduction, group step) printed every 100 decisions and
/// for every decision slower than a second (the speed record of the gate).
fn decide_timing(reduce: std::time::Duration, group: std::time::Duration, coordinates: usize) {
    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
    static N: AtomicU64 = AtomicU64::new(0);
    static TR: AtomicU64 = AtomicU64::new(0);
    static TG: AtomicU64 = AtomicU64::new(0);
    if std::env::var_os("FEYNKIT_RENORM_DECIDE_TIMING").is_none() {
        return;
    }
    let n = N.fetch_add(1, Relaxed) + 1;
    let tr = TR.fetch_add(reduce.as_micros() as u64, Relaxed) + reduce.as_micros() as u64;
    let tg = TG.fetch_add(group.as_micros() as u64, Relaxed) + group.as_micros() as u64;
    if n.is_multiple_of(100) || reduce.as_secs() >= 1 || group.as_secs() >= 1 {
        eprintln!(
            "DECIDE_TIMING decisions {n} reduce {} ms group {} ms; this one: {coordinates} coordinates, reduce {} ms, group {} ms",
            tr / 1000,
            tg / 1000,
            reduce.as_millis(),
            group.as_millis()
        );
    }
}

/// Why the exact reduction did not decide an object (refused by name).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ExactRefusal {
    /// A size limit: of the reduction (`step = "reduction"`: terms,
    /// coordinates, states of one term) or of the group step (`step = "group
    /// step"`: entries of one explicit group array).
    Size {
        /// The step that refused.
        step: &'static str,
        /// What exceeded the limit.
        what: &'static str,
        /// Its size.
        size: usize,
        /// The limit.
        limit: usize,
    },
}

impl ExactRefusal {
    /// The reason as one key of a count (`"<step>: too large: <what>"`).
    #[must_use]
    pub fn key(&self) -> String {
        match self {
            ExactRefusal::Size { step, what, .. } => format!("{step}: too large: {what}"),
        }
    }
}

impl fmt::Display for ExactRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ExactRefusal::Size {
                step,
                what,
                size,
                limit,
            } => write!(
                f,
                "{step}: too large for the exact decision: {what} {size} > {limit}"
            ),
        }
    }
}

/// Which rule decides an identity held as text. The default is the INTERIM
/// rule, in force at every order: the dimension rule decides and the exact
/// reduction is its cross-check (both must agree; the outcome is
/// [`ZeroDecision::Dimensions`]). The exact reduction decides only at orders
/// the caller NAMES ([`DecisionRule::exact_at_orders`]; an empty list is
/// refused, so no caller selects the exact rule without naming the orders).
/// Read by [`decide_zero`] and [`decide_key_difference`]; written into the run
/// record with the decisions ([`ZeroDecisionCounts::decision_rule`]).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct DecisionRule {
    /// The orders at which the exact reduction decides (empty: interim).
    exact_orders: BTreeSet<u32>,
}

impl DecisionRule {
    /// The interim rule (the default): the dimension rule decides at every
    /// order, the exact reduction cross-checks.
    #[must_use]
    pub fn interim() -> Self {
        Self::default()
    }

    /// The exact reduction decides at the named orders (the interim rule at
    /// every other order).
    ///
    /// # Errors
    ///
    /// [`ReduceError::Input`] for no order or order 0.
    pub fn exact_at_orders(orders: impl IntoIterator<Item = u32>) -> Result<Self, ReduceError> {
        let exact_orders: BTreeSet<u32> = orders.into_iter().collect();
        if exact_orders.is_empty() {
            return Err(ReduceError::Input(
                "the exact rule is selected only at named orders: no order given".into(),
            ));
        }
        if exact_orders.contains(&0) {
            return Err(ReduceError::Input(
                "the exact rule at order 0: orders start at 1".into(),
            ));
        }
        Ok(Self { exact_orders })
    }

    /// The orders at which the exact reduction decides (empty: interim).
    #[must_use]
    pub fn exact_orders(&self) -> &BTreeSet<u32> {
        &self.exact_orders
    }

    /// True if the exact reduction decides at `order` (`None`: an object of no
    /// named order, decided under the interim rule).
    #[must_use]
    pub fn exact_at(&self, order: Option<u32>) -> bool {
        order.is_some_and(|o| self.exact_orders.contains(&o))
    }

    /// One line for the run record. Counts are added to those of a stored record only under the same text
    /// ([`ZeroDecisionCounts::merge`]): another text needs a new format.
    #[must_use]
    pub fn record(&self) -> String {
        if self.exact_orders.is_empty() {
            "interim: the dimension rule decides, the exact reduction cross-checks (GB 2.9 (a))"
                .into()
        } else {
            format!(
                "exact at orders {:?}; interim (the dimension rule decides, the exact reduction cross-checks) at every other order",
                self.exact_orders.iter().collect::<Vec<_>>()
            )
        }
    }
}

/// The outcome of [`decide_zero`]: the decision together with the rule that
/// took it. There is no bare boolean: a caller matches on the rule, so that a
/// decision the dimension rule took alone (the exact reduction refused it by
/// name) is never read as an exact one. Record it with
/// [`ZeroDecision::record`] and count a run's decisions with
/// [`count_by_rule`].
#[must_use]
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ZeroDecision {
    /// The object is text, under the interim rule ([`DecisionRule`]): the
    /// dimension rule decided, and the exact reduction (with the group step)
    /// cross-checked and agreed.
    Dimensions {
        /// Zero.
        zero: bool,
        /// The dimensions of the decision.
        dimensions: String,
        /// The primes of the fields its dimension rule was evaluated in ([`DecidedFields`]).
        fields: DecidedFields,
    },
    /// The object is text at an order where the exact rule is selected
    /// ([`DecisionRule::exact_at_orders`]): its exact reduction (with the
    /// group step) decided, and the decision by dimensions agreed.
    Exact {
        /// Zero.
        zero: bool,
        /// The dimensions of the cross-check.
        dimensions: String,
        /// The primes of the fields its dimension rule was evaluated in ([`DecidedFields`]).
        fields: DecidedFields,
    },
    /// The object exists only as numbers: the dimension rule decided.
    Numbers {
        /// Zero.
        zero: bool,
        /// The dimensions of the decision.
        dimensions: String,
        /// The primes of the fields its dimension rule was evaluated in ([`DecidedFields`]).
        fields: DecidedFields,
    },
    /// The object is text, the exact decision refused it by name, and the dimension rule decided
    /// alone (a legitimate skip, recorded).
    DimensionsAfterRefusal {
        /// Zero, by dimensions.
        zero: bool,
        /// The dimensions of the decision.
        dimensions: String,
        /// Why the exact decision refused.
        refusal: ExactRefusal,
        /// The primes of the fields its dimension rule was evaluated in ([`DecidedFields`]).
        fields: DecidedFields,
    },
}

/// The fields a zero decision was taken in, carried BY the decision: the primes its dimension rule was actually
/// evaluated in, set where they are evaluated ([`crate::orders::recorded_zero_decision`], the one zero decision of
/// the crate) and never written later; empty for a decision whose caller evaluated the dimension rule
/// ([`decide_zero`] called directly, the group decisions). Outside the crate only the empty value can be made: no
/// caller states the fields of a decision.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct DecidedFields(Vec<u64>);

impl DecidedFields {
    /// The fields evaluated, set by the decision that evaluated them (crate only).
    pub(crate) fn evaluated(primes: Vec<u64>) -> Self {
        DecidedFields(primes)
    }

    /// The primes, in the order evaluated.
    #[must_use]
    pub fn primes(&self) -> &[u64] {
        &self.0
    }
}

impl ZeroDecision {
    /// The fields the decision was taken in ([`DecidedFields`]).
    #[must_use]
    pub fn fields(&self) -> &DecidedFields {
        match self {
            ZeroDecision::Exact { fields, .. }
            | ZeroDecision::Dimensions { fields, .. }
            | ZeroDecision::Numbers { fields, .. }
            | ZeroDecision::DimensionsAfterRefusal { fields, .. } => fields,
        }
    }

    /// The decision with the fields its dimension rule was evaluated in (crate only: the decision site,
    /// [`crate::orders::recorded_zero_decision`]).
    pub(crate) fn with_fields(mut self, primes: Vec<u64>) -> Self {
        match &mut self {
            ZeroDecision::Exact { fields, .. }
            | ZeroDecision::Dimensions { fields, .. }
            | ZeroDecision::Numbers { fields, .. }
            | ZeroDecision::DimensionsAfterRefusal { fields, .. } => *fields = DecidedFields::evaluated(primes),
        }
        self
    }

    /// The decision when the exact reduction took it; `None` when the
    /// dimension rule decided (numbers, or a refusal of the exact decision).
    #[must_use]
    pub fn exact(&self) -> Option<bool> {
        match self {
            ZeroDecision::Exact { zero, .. } => Some(*zero),
            ZeroDecision::Dimensions { .. }
            | ZeroDecision::Numbers { .. }
            | ZeroDecision::DimensionsAfterRefusal { .. } => None,
        }
    }

    /// The decision when the exact reduction and the dimension rule both
    /// decided and agree (exact rule, or interim rule with its cross-check);
    /// `None` when only the dimension rule decided.
    #[must_use]
    pub fn agreed(&self) -> Option<bool> {
        match self {
            ZeroDecision::Exact { zero, .. } | ZeroDecision::Dimensions { zero, .. } => Some(*zero),
            ZeroDecision::Numbers { .. } | ZeroDecision::DimensionsAfterRefusal { .. } => None,
        }
    }

    /// The decision, whatever rule took it (record the rule with it).
    #[must_use]
    pub fn zero(&self) -> bool {
        match self {
            ZeroDecision::Exact { zero, .. }
            | ZeroDecision::Dimensions { zero, .. }
            | ZeroDecision::Numbers { zero, .. }
            | ZeroDecision::DimensionsAfterRefusal { zero, .. } => *zero,
        }
    }

    /// The rule that decided, as the key of a count: `exact`, `dimensions;
    /// exact cross-check agreed`, `numbers`, or `dimensions (exact refused:
    /// <reason key>)`.
    #[must_use]
    pub fn rule(&self) -> String {
        match self {
            ZeroDecision::Exact { .. } => "exact".into(),
            ZeroDecision::Dimensions { .. } => DIMENSIONS_AGREED.into(),
            ZeroDecision::Numbers { .. } => "numbers".into(),
            ZeroDecision::DimensionsAfterRefusal { refusal, .. } => {
                format!("dimensions (exact refused: {})", refusal.key())
            }
        }
    }

    /// One line: the decision, the rule and its dimensions (and the refusal).
    #[must_use]
    pub fn record(&self) -> String {
        let z = |zero: bool| if zero { "zero" } else { "non-zero" };
        match self {
            ZeroDecision::Exact { zero, dimensions, .. } => {
                format!("{} (exact; dimensions {dimensions} agree)", z(*zero))
            }
            ZeroDecision::Dimensions { zero, dimensions, .. } => {
                format!(
                    "{} ({DIMENSIONS_AGREED}; dimensions {dimensions})",
                    z(*zero)
                )
            }
            ZeroDecision::Numbers { zero, dimensions, .. } => {
                format!("{} (numbers: dimensions {dimensions})", z(*zero))
            }
            ZeroDecision::DimensionsAfterRefusal {
                zero,
                dimensions,
                refusal,
                ..
            } => format!(
                "{} (dimensions {dimensions} alone; the exact decision refused: {refusal})",
                z(*zero)
            ),
        }
    }

    /// As JSON: `{"zero", "rule", "dimensions", "refusal"}` (`refusal` null
    /// unless the exact decision refused).
    #[must_use]
    pub fn to_json(&self) -> serde_json::Value {
        let (zero, dimensions, refusal) = match self {
            ZeroDecision::Exact { zero, dimensions, .. }
            | ZeroDecision::Dimensions { zero, dimensions, .. }
            | ZeroDecision::Numbers { zero, dimensions, .. } => (*zero, dimensions, None),
            ZeroDecision::DimensionsAfterRefusal {
                zero,
                dimensions,
                refusal,
                ..
            } => (*zero, dimensions, Some(refusal.to_string())),
        };
        serde_json::json!({
            "zero": zero,
            "rule": self.rule(),
            "dimensions": dimensions,
            "refusal": refusal,
        })
    }
}

/// The zero decisions of a run as its report records them: counted by the
/// rule that decided ([`ZeroDecision::rule`]), the refusals of the exact
/// decision counted by their reason ([`ExactRefusal::key`]) and listed by name
/// (what was decided, and [`ZeroDecision::record`]). Written into the store's
/// run record by [`crate::store::OrderStore::set_zero_decisions`].
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ZeroDecisionCounts {
    /// The selection of the rule of the run ([`DecisionRule::record`]).
    pub decision_rule: String,
    /// Decisions per rule.
    pub by_rule: BTreeMap<String, usize>,
    /// Refusals of the exact decision per reason.
    pub by_reason: BTreeMap<String, usize>,
    /// Each refusal: (what was decided, its one-line record).
    pub refusals: Vec<(String, String)>,
}

impl ZeroDecisionCounts {
    /// Adds the decision about `what`.
    pub fn add(&mut self, what: &str, d: &ZeroDecision) {
        *self.by_rule.entry(d.rule()).or_insert(0) += 1;
        if let ZeroDecision::DimensionsAfterRefusal { refusal, .. } = d {
            *self.by_reason.entry(refusal.key()).or_insert(0) += 1;
            self.refusals.push((what.to_owned(), d.record()));
        }
    }

    /// The counts of named decisions taken under `rule`.
    pub fn of<'a>(
        rule: &DecisionRule,
        decisions: impl IntoIterator<Item = (&'a str, &'a ZeroDecision)>,
    ) -> Self {
        let mut out = Self {
            decision_rule: rule.record(),
            ..Self::default()
        };
        for (w, d) in decisions {
            out.add(w, d);
        }
        out
    }

    /// Adds a decision that is not a [`ZeroDecision`] (a per-key fit decided
    /// by `rule`, e.g. [`crate::orders::KEYS_BY_DIMENSIONS`]).
    pub fn add_rule(&mut self, rule: &str) {
        *self.by_rule.entry(rule.to_owned()).or_insert(0) += 1;
    }

    /// Adds the decisions of `other` (of the same run: the same selection of
    /// the rule; an empty record takes `other`'s).
    ///
    /// # Errors
    ///
    /// [`ReduceError::Input`] for decisions under another selection.
    pub fn merge(&mut self, other: &Self) -> Result<(), ReduceError> {
        if self.decision_rule.is_empty() {
            self.decision_rule.clone_from(&other.decision_rule);
        } else if self.decision_rule != other.decision_rule {
            return Err(ReduceError::Input(format!(
                "zero decisions under two selections of the rule in one record: {:?} and {:?} (refused)",
                self.decision_rule, other.decision_rule
            )));
        }
        for (k, n) in &other.by_rule {
            *self.by_rule.entry(k.clone()).or_insert(0) += n;
        }
        for (k, n) in &other.by_reason {
            *self.by_reason.entry(k.clone()).or_insert(0) += n;
        }
        self.refusals.extend(other.refusals.iter().cloned());
        Ok(())
    }

    /// The run report's lines of order `order`: the selection, the count per
    /// rule, and each refusal of the exact decision by name.
    #[must_use]
    pub fn report(&self, order: u32) -> Vec<String> {
        let mut out = vec![format!(
            "order {order}: zero decisions under {}",
            self.decision_rule
        )];
        for (rule, n) in &self.by_rule {
            out.push(format!("order {order}: {n} decided by {rule}"));
        }
        for (what, record) in &self.refusals {
            out.push(format!(
                "order {order}: REFUSED BY THE EXACT DECISION: {what}: {record}"
            ));
        }
        out
    }

    /// The number of refusals of the exact decision.
    #[must_use]
    pub fn refused(&self) -> usize {
        self.by_reason.values().sum()
    }

    /// As JSON: `{"decision_rule", "by_rule": {..}, "by_reason": {..},
    /// "refusals": [[what, record], ..]}`.
    #[must_use]
    pub fn to_json(&self) -> serde_json::Value {
        serde_json::json!({
            "decision_rule": self.decision_rule,
            "by_rule": self.by_rule,
            "by_reason": self.by_reason,
            "refusals": self.refusals,
        })
    }

    /// From [`ZeroDecisionCounts::to_json`] (refused: any other shape).
    ///
    /// # Errors
    ///
    /// [`ReduceError::Input`] naming the field.
    pub fn from_json(v: &serde_json::Value) -> Result<Self, ReduceError> {
        let bad = |w: &str| ReduceError::Input(format!("zero decisions record: {w}: {v}"));
        let counts = |k: &str| -> Result<BTreeMap<String, usize>, ReduceError> {
            v.get(k)
                .and_then(serde_json::Value::as_object)
                .ok_or_else(|| bad(k))?
                .iter()
                .map(|(n, x)| {
                    x.as_u64()
                        .and_then(|x| usize::try_from(x).ok())
                        .map(|x| (n.clone(), x))
                        .ok_or_else(|| bad(k))
                })
                .collect()
        };
        let refusals = v
            .get("refusals")
            .and_then(serde_json::Value::as_array)
            .ok_or_else(|| bad("refusals"))?
            .iter()
            .map(|r| match r.as_array().map(Vec::as_slice) {
                Some([a, b]) => match (a.as_str(), b.as_str()) {
                    (Some(a), Some(b)) => Ok((a.to_owned(), b.to_owned())),
                    _ => Err(bad("refusals")),
                },
                _ => Err(bad("refusals")),
            })
            .collect::<Result<Vec<_>, _>>()?;
        let decision_rule = v
            .get("decision_rule")
            .and_then(serde_json::Value::as_str)
            .filter(|r| !r.is_empty())
            .ok_or_else(|| bad("decision_rule"))?
            .to_owned();
        Ok(Self {
            decision_rule,
            by_rule: counts("by_rule")?,
            by_reason: counts("by_reason")?,
            refusals,
        })
    }
}

/// A match result that took zero decisions (the evanescent elements'
/// `b_d`-closedness, the per-key fits): what the library writer
/// [`crate::store::OrderStore::record_match_decisions`] writes into the store's
/// run record and the run report wherever a store is written from it.
pub trait MatchDecisions {
    /// The order of the result.
    fn decision_order(&self) -> u32;
    /// Its decisions, counted with their selection of the rule.
    fn zero_decision_counts(&self) -> ZeroDecisionCounts;
}

/// The decisions of a run counted by [`ZeroDecision::rule`] (the refusals by
/// their reason).
pub fn count_by_rule<'a>(
    decisions: impl IntoIterator<Item = &'a ZeroDecision>,
) -> BTreeMap<String, usize> {
    let mut out = BTreeMap::new();
    for d in decisions {
        *out.entry(d.rule()).or_insert(0) += 1;
    }
    out
}

/// The key of a count and the record of a decision of the dimension rule
/// whose exact cross-check agreed (the interim rule, [`DecisionRule`]).
pub const DIMENSIONS_AGREED: &str = "dimensions; exact cross-check agreed";

/// The one decision of a zero: an object held as text is reduced exactly and decided by dimensions
/// (`by_dimensions`, the dimension rule's result on the same object); a disagreement is refused,
/// naming both. Which of the two decides is `rule` at `order` ([`DecisionRule`]): under the interim
/// rule (the default, every order) the dimension rule decides and the exact reduction cross-checks
/// ([`ZeroDecision::Dimensions`]); at an order the caller named for the exact rule the exact
/// reduction decides ([`ZeroDecision::Exact`]). An object that exists only as numbers has no text:
/// its decision is the dimension rule's (`text = None`, [`ZeroDecision::Numbers`]). When the exact
/// decision refuses the object by size (the reduction or the group step,
/// [`ReduceError::TooLarge`]), the dimension rule decides alone and the outcome says so with the
/// reason ([`ZeroDecision::DimensionsAfterRefusal`]); every other refusal of the exact decision is
/// an error.
///
/// The exact reduction is exact in the Dirac and Lorentz structure; when its
/// coordinates are non-zero, its opaque factors are brought to a unique form
/// by [`vanishes_modulo_group`] (summed labels renamed canonically, group
/// factors evaluated on the model's tables) whatever the dimensions say, so
/// the two decisions stay independent and are compared on every object.
///
/// A caller matches on the outcome:
///
/// ```text
/// match decide_zero(Some(f), model, by_dims, &dims, &rule, Some(order), &fields)? {
///     ZeroDecision::Exact { zero, .. }
///     | ZeroDecision::Dimensions { zero, .. }
///     | ZeroDecision::Numbers { zero, .. } => zero,
///     d @ ZeroDecision::DimensionsAfterRefusal { .. } => {
///         // record `d` (or refuse); never read it as an exact decision
///     }
/// }
/// ```
///
/// The two prime fields of the evaluation (the group step) are an argument: a model with a symbolic
/// multiplicity refuses a producing field ([`crate::exact::ZeroFields::check_independent`]) and
/// reduces its object PER FLAVOUR PIECE ([`flavoured_coordinates`]: per class and canonical flavour
/// factor, the flavour-free vertex function), so that the group step sees gauge factors only; a
/// numeric model reduces the whole object as before.
///
/// # Errors
///
/// [`ReduceError::Disagree`]; the reduction and the group decision (other
/// than by size); [`ReduceError::ZeroFields`]; [`ReduceError::FlavourSplit`].
pub fn decide_zero(
    text: Option<&crate::functional::LocalFunctional>,
    model: &crate::spec::Model,
    by_dimensions: bool,
    dimensions: &str,
    rule: &DecisionRule,
    order: Option<u32>,
    fields: &crate::exact::ZeroFields,
) -> Result<ZeroDecision, ReduceError> {
    crate::ng_cert::admit_fields(model, fields).map_err(ReduceError::ZeroFields)?;
    let Some(f) = text else {
        return Ok(ZeroDecision::Numbers {
            zero: by_dimensions,
            dimensions: dimensions.to_owned(),
            fields: DecidedFields::default(),
        });
    };
    let refused = |step: &'static str, e: ReduceError| match e {
        ReduceError::TooLarge { what, size, limit } => Ok(ZeroDecision::DimensionsAfterRefusal {
            zero: by_dimensions,
            dimensions: dimensions.to_owned(),
            refusal: ExactRefusal::Size {
                step,
                what,
                size,
                limit,
            },
            fields: DecidedFields::default(),
        }),
        e => Err(e),
    };
    let t0 = std::time::Instant::now();
    let coords = match model_coordinates(f, model) {
        Ok(c) => c,
        Err(e) => return refused("reduction", e),
    };
    let t1 = t0.elapsed();
    let exact = match coordinates_vanish(&coords, model, fields) {
        Ok(x) => x,
        Err(e) => return refused("group step", e),
    };
    decide_timing(
        t1,
        t0.elapsed() - t1,
        coords.iter().map(|(_, c)| c.0.len()).sum(),
    );
    if exact != by_dimensions {
        return Err(ReduceError::Disagree {
            exact,
            by_dimensions,
            dimensions: dimensions.to_owned(),
        });
    }
    Ok(agreed(exact, dimensions, rule, order))
}

/// The outcome of an agreement of the two decisions under `rule` at `order`.
fn agreed(zero: bool, dimensions: &str, rule: &DecisionRule, order: Option<u32>) -> ZeroDecision {
    let dimensions = dimensions.to_owned();
    let fields = DecidedFields::default();
    if rule.exact_at(order) {
        ZeroDecision::Exact { zero, dimensions, fields }
    } else {
        ZeroDecision::Dimensions { zero, dimensions, fields }
    }
}

/// The difference of two forest keys decided as an identity. Equal canonical
/// forms ([`crate::summed_labels::equal`]) mean equal keys; different texts
/// decide nothing, so the difference `a - b` is decided like any text object
/// ([`decide_zero`]): its exact reduction ([`reduce_text`], full bosonic
/// objects split) with the group step ([`vanishes_modulo_group`]) against the
/// decision by dimensions of the same difference (`by_dimensions`, taken by the
/// caller in `dimensions`); a disagreement is refused naming both, a refusal of
/// the exact decision by size leaves the dimension rule's decision with the
/// reason ([`ZeroDecision::DimensionsAfterRefusal`]). `zero` means the two keys
/// are equal by value. Which decision decides is `rule` at `order`, as in
/// [`decide_zero`].
///
/// # Errors
///
/// [`ReduceError::Disagree`]; the canonical form; the reduction and the group
/// step (other than by size).
pub fn decide_key_difference(
    a: &symbolica::atom::Atom,
    b: &symbolica::atom::Atom,
    model: &crate::spec::Model,
    by_dimensions: bool,
    dimensions: &str,
    rule: &DecisionRule,
    order: Option<u32>,
) -> Result<ZeroDecision, ReduceError> {
    // the numeric route's fields: a symbolic model is refused here, also for equal keys
    crate::exact::ZeroFields::standard()
        .check_independent(model.name(), model.is_symbolic())
        .map_err(ReduceError::ZeroFields)?;
    let refused = |step: &'static str, e: ReduceError| match e {
        ReduceError::TooLarge { what, size, limit } => Ok(ZeroDecision::DimensionsAfterRefusal {
            zero: by_dimensions,
            dimensions: dimensions.to_owned(),
            refusal: ExactRefusal::Size {
                step,
                what,
                size,
                limit,
            },
            fields: DecidedFields::default(),
        }),
        e => Err(e),
    };
    let same = crate::summed_labels::equal(a, b)
        .map_err(|e| ReduceError::Input(format!("the canonical form of a key: {e}")))?;
    let exact = if same {
        true
    } else {
        let coords = match reduce_text(&(a - b), true) {
            Ok(c) => c,
            Err(e) => return refused("reduction", e),
        };
        match coordinates_vanish(&[((), coords)], model, &crate::exact::ZeroFields::standard()) {
            Ok(x) => x,
            Err(e) => return refused("group step", e),
        }
    };
    if exact != by_dimensions {
        return Err(ReduceError::Disagree {
            exact,
            by_dimensions,
            dimensions: dimensions.to_owned(),
        });
    }
    Ok(agreed(exact, dimensions, rule, order))
}

/// The zero decision of the interim rule for an object held as TEXT that is not a local functional:
/// a coefficient of class data on the standard legs of a class (a translated key, momentum
/// conservation already imposed by the caller). The dimension rule decides (`by_dimensions`, given
/// the rule-1 bound of the object as delivered, [`rule1_bound`] on its exact coordinates with full
/// bosonic objects split; it returns the decision and the dimensions it used, or refuses a bound it
/// cannot decide) and the exact reduction ([`reduce_text`] with the group step,
/// [`vanishes_modulo_group`]) cross-checks; both must agree, and the outcome is recorded as
/// [`decide_zero`] records it under the interim rule ([`ZeroDecision::Dimensions`]: both rules
/// agreed). Used by the admission of records flagged `auxiliary_mass`
/// ([`crate::forest_keys::split_nonlocal`]).
///
/// # Errors
///
/// [`ReduceError::Disagree`]; every refusal of the reduction or of the group
/// step (a refusal by size included: the dimension rule never decides alone
/// here); the refusal of `by_dimensions`.
pub fn decide_text_zero(
    text: &symbolica::atom::Atom,
    model: &crate::spec::Model,
    by_dimensions: &mut dyn FnMut(crate::orders::TermBound) -> Result<(bool, String), ReduceError>,
) -> Result<ZeroDecision, ReduceError> {
    // the numeric route's fields: a symbolic model is refused here, also for a zero text
    crate::exact::ZeroFields::standard()
        .check_independent(model.name(), model.is_symbolic())
        .map_err(ReduceError::ZeroFields)?;
    let coords = reduce_text(text, true)?;
    let bound = rule1_bound(&coords);
    let (dims_zero, dimensions) = by_dimensions(bound)?;
    let exact = coords.is_zero() || vanishes_modulo_group(&coords, model)?;
    if exact != dims_zero {
        return Err(ReduceError::Disagree {
            exact,
            by_dimensions: dims_zero,
            dimensions,
        });
    }
    // recorded as decide_zero records it: under the interim rule the dimension rule decided and the
    // exact reduction agreed; the reduction never decides alone
    Ok(agreed(exact, &dimensions, &DecisionRule::interim(), None))
}

/// The pieces a decision of a text object of `model` on the legs `legs` reduces (the zero route for objects held as
/// text): for a model of SYMBOLIC multiplicity the flavour split of the vertex function
/// ([`crate::flavour_split::split_vertex`]: per canonical flavour factor, the flavour-free piece), each piece reduced
/// ([`reduce_text`], full bosonic objects split), so that the group step sees gauge factors only; for a numeric model
/// the whole object, as [`decide_key_difference`] and [`decide_text_zero`] reduce it.
fn text_pieces(
    expr: &symbolica::atom::Atom,
    model: &crate::spec::Model,
    legs: &[crate::functional::Leg],
) -> Result<Vec<(String, Coordinates)>, ReduceError> {
    if model.is_symbolic() {
        let mut out = Vec::new();
        for (factor, piece) in crate::flavour_split::split_vertex(model, expr, legs)? {
            out.push((factor.to_string(), reduce_text(&piece, true)?));
        }
        Ok(out)
    } else {
        Ok(vec![(String::new(), reduce_text(expr, true)?)])
    }
}

/// [`decide_key_difference`] for a model of SYMBOLIC multiplicity (`sm_ng`), on the fields `fields` of the zero
/// route (a symbolic model refuses a producing field, [`crate::exact::ZeroFields::check_independent`], before
/// anything is evaluated) and the legs `legs` of the keys: equal canonical forms mean equal keys; otherwise the
/// difference `a - b` is split by flavour on `legs` ([`crate::flavour_split::split_vertex`]; words that coincide
/// at one family and the powers of `N_g` stay apart), each flavour-free piece reduced exactly and decided by the
/// group step on `fields`; the decision must agree with `by_dimensions` (the dimension rule at the sampling size,
/// taken by the caller). A numeric model reduces the whole difference on `fields`, as [`decide_key_difference`]
/// does on the standard pair.
///
/// # Errors
///
/// [`ReduceError::ZeroFields`]; [`ReduceError::FlavourSplit`]; [`ReduceError::Disagree`]; the canonical form; the
/// reduction and the group step (other than by size).
#[allow(clippy::too_many_arguments)]
pub fn decide_key_difference_in(
    a: &symbolica::atom::Atom,
    b: &symbolica::atom::Atom,
    model: &crate::spec::Model,
    legs: &[crate::functional::Leg],
    by_dimensions: bool,
    dimensions: &str,
    rule: &DecisionRule,
    order: Option<u32>,
    fields: &crate::exact::ZeroFields,
) -> Result<ZeroDecision, ReduceError> {
    crate::ng_cert::admit_fields(model, fields).map_err(ReduceError::ZeroFields)?;
    let refused = |step: &'static str, e: ReduceError| match e {
        ReduceError::TooLarge { what, size, limit } => Ok(ZeroDecision::DimensionsAfterRefusal {
            zero: by_dimensions,
            dimensions: dimensions.to_owned(),
            refusal: ExactRefusal::Size {
                step,
                what,
                size,
                limit,
            },
            fields: DecidedFields::default(),
        }),
        e => Err(e),
    };
    let same = crate::summed_labels::equal(a, b)
        .map_err(|e| ReduceError::Input(format!("the canonical form of a key: {e}")))?;
    let exact = if same {
        true
    } else {
        let coords = match text_pieces(&(a - b), model, legs) {
            Ok(c) => c,
            Err(e) => return refused("reduction", e),
        };
        match coordinates_vanish(&coords, model, fields) {
            Ok(x) => x,
            Err(e) => return refused("group step", e),
        }
    };
    if exact != by_dimensions {
        return Err(ReduceError::Disagree {
            exact,
            by_dimensions,
            dimensions: dimensions.to_owned(),
        });
    }
    Ok(agreed(exact, dimensions, rule, order))
}

/// [`decide_text_zero`] for a model of SYMBOLIC multiplicity (`sm_ng`), on the fields `fields` of the zero route
/// (checked first) and the legs `legs` of the text: the text is split by flavour on `legs`
/// ([`crate::flavour_split::split_vertex`]), each flavour-free piece reduced exactly; the dimension rule decides on
/// the bound of all pieces (the componentwise maximum of [`rule1_bound`]; the flavour factor holds no hatted object)
/// and the exact reduction cross-checks on `fields` (every piece zero, or vanishing modulo the group); both must
/// agree, recorded as [`decide_text_zero`] records it. A numeric model reduces the whole text on `fields`.
///
/// # Errors
///
/// [`ReduceError::ZeroFields`]; [`ReduceError::FlavourSplit`]; [`ReduceError::Disagree`]; every refusal of the
/// reduction or of the group step (a refusal by size included); the refusal of `by_dimensions`.
pub fn decide_text_zero_in(
    text: &symbolica::atom::Atom,
    model: &crate::spec::Model,
    legs: &[crate::functional::Leg],
    by_dimensions: &mut dyn FnMut(crate::orders::TermBound) -> Result<(bool, String), ReduceError>,
    fields: &crate::exact::ZeroFields,
) -> Result<ZeroDecision, ReduceError> {
    crate::ng_cert::admit_fields(model, fields).map_err(ReduceError::ZeroFields)?;
    let pieces = text_pieces(text, model, legs)?;
    let bound = pieces
        .iter()
        .fold(crate::orders::TermBound::default(), |b, (_, c)| b.max(rule1_bound(c)));
    let (dims_zero, dimensions) = by_dimensions(bound)?;
    let exact = coordinates_vanish(&pieces, model, fields)?;
    if exact != dims_zero {
        return Err(ReduceError::Disagree {
            exact,
            by_dimensions: dims_zero,
            dimensions,
        });
    }
    Ok(agreed(exact, &dimensions, &DecisionRule::interim(), None))
}
