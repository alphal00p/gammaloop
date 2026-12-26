//! Classes of external legs of the 1PI functions the recipe needs, derived
//! from the field content of a model (port of the oracle's `classes.py`).
//!
//! A *leg class* is a multiset of fields and sources `(Phi_1, ..., Phi_n)`
//! (in the canonical field order of [`FieldTable`]) of fixed ghost number `g`
//! and total dimension `sum_j dim Phi_j <= D_g = 4 + g dim s`. It is kept if
//! some local monomial with exactly these fields is non-zero, Lorentz invariant
//! and rigidly invariant (and, with flavour, if some flavour structure exists:
//! [`flavour_admissible`]). The leg classes depend on power counting and
//! symmetry only; which of them carry a graph, a remainder or a flavour
//! structure at a given loop order is a function of the order
//! ([`ClassSet::at_order`], [`Support`]).
//!
//! # Counting (exact, by characters)
//!
//! The number of independent Lorentz-covariant, rigidly invariant,
//! graded-symmetric vertex structures of degree `k` in the momenta is
//!
//! ```text
//! N_k = 1/|H| sum_{sigma in H} eps(sigma) tr(sigma | L_k^{so(4)}) prod_F tr(sigma | R_F^{G_F})
//! ```
//!
//! with `H` the permutations of identical legs, `eps` the sign on odd legs,
//! and every `tr(sigma | V^G)` the constant term of a Laurent polynomial on the
//! maximal torus times the Weyl denominator ([`structure_counts`]). The split
//! counts of the regularised theory (`SO(1,3) x O(d - 4)`, four-dimensional and
//! hatted structures, sterile legs) are [`split_structure_counts`], counted by
//! Weyl's character formula (an independent route). Every count is an exact
//! integer (a non-integer sum is refused by name).
//!
//! U(1) charges enter as exponents scaled by the least common multiple of
//! their denominators (the constant term of a Laurent polynomial does not
//! change under that scaling).

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt;

use symbolica::domains::rational::Rational;
use thiserror::Error;

use crate::fields::{Chirality, FieldInfo, FieldKind, Space};
use crate::flavour::{FlavourAlgebra, FlavourError, FlavourStructures, Role, flavour_role};
use crate::groups::{GaugeFactor, Rep};
use crate::spec::Model;

/// Errors of the class enumeration and of the counters.
#[derive(Debug, Error)]
pub enum ClassError {
    /// A field name the model does not know.
    #[error("unknown field {0:?}")]
    UnknownField(String),
    /// The dimension of the BRST operator differs between source pairs.
    #[error("inconsistent dimensions of the BRST sources: dim s in {0:?}")]
    BrstDimension(Vec<String>),
    /// A fermion without a definite chirality.
    #[error("fermion {0:?} without a definite chirality")]
    NoChirality(String),
    /// A character sum that is not an integer (a bug of the counter).
    #[error("non-integer structure count {counts:?} for {fields:?}")]
    NonInteger {
        /// The legs.
        fields: Vec<String>,
        /// The sums.
        counts: Vec<String>,
    },
    /// Two identical legs that carry a flavour slot (not supported, as in the oracle).
    #[error("identical legs with a flavour slot in the class {0:?}")]
    IdenticalFlavourLegs(Vec<String>),
    /// The split counter supports at most one fermion line of distinct legs.
    #[error("split counts need at most one fermion line of distinct legs: {0:?}")]
    UnsupportedSplit(Vec<String>),
    /// A sterile leg that is not a fermion leg of the class.
    #[error("{0:?} is not a fermion leg of the class that can be sterile")]
    BadSterile(String),
    /// The hatted rank is below the stable range.
    #[error("hatted rank {0} is below the stable range (>= {HATTED_RANK})")]
    HattedRank(usize),
    /// The split count is below the four-dimensional count.
    #[error("split count below the four-dimensional count for {0:?}")]
    SplitBelowFour(Vec<String>),
    /// An external field of non-positive dimension (no finite enumeration).
    #[error("every external field must have positive dimension for a finite enumeration")]
    NonPositiveDimension,
    /// A parameter of negative mass dimension.
    #[error("parameters of negative mass dimension: the power counting does not hold")]
    NegativeParameterDimension,
    /// A field of an excluded kind given as a leg.
    #[error("field {0:?} of kind {1} is not an external leg")]
    NotALeg(String, String),
    /// An error of the flavour layer.
    #[error(transparent)]
    Flavour(#[from] FlavourError),
}

// ------------------------------------------------------------------------------------------ rationals

/// A small exact rational (`i128` numerator and positive denominator, reduced):
/// dimensions, bounds and the weights of the character sums.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Q {
    n: i128,
    d: i128,
}

fn gcd(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

impl Q {
    /// `n / d` reduced (`d != 0`).
    pub fn new(n: i128, d: i128) -> Self {
        assert!(d != 0, "zero denominator");
        let g = gcd(n, d).max(1);
        let s = if d < 0 { -1 } else { 1 };
        Q {
            n: s * n / g,
            d: s * d / g,
        }
    }

    /// An integer.
    pub fn int(n: i128) -> Self {
        Q { n, d: 1 }
    }

    /// From a Symbolica rational (small numerator and denominator).
    pub fn from_rational(r: &Rational) -> Self {
        let n = r.numerator().to_i64().expect("a small numerator") as i128;
        let d = r.denominator().to_i64().expect("a small denominator") as i128;
        Q::new(n, d)
    }

    /// As a Symbolica rational.
    pub fn to_rational(self) -> Rational {
        Rational::from((self.n as i64, self.d as i64))
    }

    /// The numerator.
    pub fn numer(self) -> i128 {
        self.n
    }

    /// The denominator (positive).
    pub fn denom(self) -> i128 {
        self.d
    }

    /// `floor(self)`.
    pub fn floor(self) -> i128 {
        self.n.div_euclid(self.d)
    }

    /// True for an integer.
    pub fn is_integer(self) -> bool {
        self.d == 1
    }
}

impl std::ops::Add for Q {
    type Output = Q;
    fn add(self, o: Q) -> Q {
        Q::new(self.n * o.d + o.n * self.d, self.d * o.d)
    }
}

impl std::ops::Sub for Q {
    type Output = Q;
    fn sub(self, o: Q) -> Q {
        Q::new(self.n * o.d - o.n * self.d, self.d * o.d)
    }
}

impl std::ops::Mul for Q {
    type Output = Q;
    fn mul(self, o: Q) -> Q {
        Q::new(self.n * o.n, self.d * o.d)
    }
}

impl PartialOrd for Q {
    fn partial_cmp(&self, o: &Q) -> Option<std::cmp::Ordering> {
        Some(self.cmp(o))
    }
}

impl Ord for Q {
    fn cmp(&self, o: &Q) -> std::cmp::Ordering {
        (self.n * o.d).cmp(&(o.n * self.d))
    }
}

impl fmt::Display for Q {
    /// As the oracle's fixtures write it: `3/2`, `4`, `-1/3`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.d == 1 {
            write!(f, "{}", self.n)
        } else {
            write!(f, "{}/{}", self.n, self.d)
        }
    }
}

// ------------------------------------------------------------------------------------------ Laurent polynomials

type Exp = Vec<i64>;
type Laurent = HashMap<Exp, i128>;

fn one(nvars: usize) -> Laurent {
    let mut out = Laurent::new();
    out.insert(vec![0; nvars], 1);
    out
}

fn mul(a: &Laurent, b: &Laurent) -> Laurent {
    let mut out = Laurent::with_capacity(a.len() * b.len());
    for (ea, ca) in a {
        for (eb, cb) in b {
            let e: Exp = ea.iter().zip(eb).map(|(x, y)| x + y).collect();
            *out.entry(e).or_insert(0) += ca * cb;
        }
    }
    out.retain(|_, c| *c != 0);
    out
}

fn add_into(out: &mut Laurent, b: &Laurent, scale: i128) {
    for (e, c) in b {
        *out.entry(e.clone()).or_insert(0) += scale * c;
    }
    out.retain(|_, c| *c != 0);
}

fn power_map(a: &Laurent, k: i64) -> Laurent {
    let mut out = Laurent::with_capacity(a.len());
    for (e, c) in a {
        *out.entry(e.iter().map(|x| k * x).collect()).or_insert(0) += c;
    }
    out.retain(|_, c| *c != 0);
    out
}

fn from_weights<I: IntoIterator<Item = Exp>>(weights: I) -> Laurent {
    let mut out = Laurent::new();
    for w in weights {
        *out.entry(w).or_insert(0) += 1;
    }
    out
}

/// The maximal torus of a compact group: number of variables and the Weyl
/// denominator `prod_{alpha > 0} (1 - e^{-alpha})`.
struct Torus {
    nvars: usize,
    weyl: Laurent,
}

impl Torus {
    fn integrate(&self, character: &Laurent) -> i128 {
        // constant term of chi * weyl, without forming the whole product
        let mut total = 0;
        for (e, c) in character {
            let neg: Exp = e.iter().map(|x| -x).collect();
            if let Some(w) = self.weyl.get(&neg) {
                total += c * w;
            }
        }
        total
    }

    fn su(n: usize) -> Torus {
        let mut weyl = one(n - 1);
        for i in 0..n {
            for j in (i + 1)..n {
                let mut root = vec![0i64; n];
                root[i] = -1;
                root[j] = 1;
                let mut f = one(n - 1);
                f.insert(su_weight(n, &root), -1);
                weyl = mul(&weyl, &f);
            }
        }
        Torus { nvars: n - 1, weyl }
    }

    fn u1() -> Torus {
        Torus {
            nvars: 1,
            weyl: one(1),
        }
    }

    fn lorentz() -> Torus {
        let a: Laurent = [(vec![0, 0], 1), (vec![-2, 0], -1)].into_iter().collect();
        let b: Laurent = [(vec![0, 0], 1), (vec![0, -2], -1)].into_iter().collect();
        Torus {
            nvars: 2,
            weyl: mul(&a, &b),
        }
    }
}

fn su_weight(n: usize, v: &[i64]) -> Exp {
    (0..n - 1).map(|i| v[i] - v[n - 1]).collect()
}

fn su_character(n: usize, rep: &Rep) -> Laurent {
    let fund = from_weights((0..n).map(|i| {
        let unit: Vec<i64> = (0..n).map(|k| i64::from(k == i)).collect();
        su_weight(n, &unit)
    }));
    match rep {
        Rep::Fundamental => fund,
        Rep::Antifundamental => power_map(&fund, -1),
        Rep::Adjoint => {
            let mut out = mul(&fund, &power_map(&fund, -1));
            add_into(&mut out, &one(n - 1), -1);
            out
        }
        Rep::Singlet | Rep::Charge(_) => one(n - 1),
    }
}

fn vector4() -> Laurent {
    from_weights([vec![1, 1], vec![1, -1], vec![-1, 1], vec![-1, -1]])
}

fn spinor4(c: Chirality) -> Laurent {
    match c {
        Chirality::Left => from_weights([vec![1, 0], vec![-1, 0]]),
        Chirality::Right => from_weights([vec![0, 1], vec![0, -1]]),
    }
}

// ------------------------------------------------------------------------------------------ per-field data

const EXCLUDED: [FieldKind; 2] = [FieldKind::Auxiliary, FieldKind::Antighost];

fn info<'m>(model: &'m Model, name: &str) -> Result<&'m FieldInfo, ClassError> {
    model
        .fields()
        .get(name)
        .ok_or_else(|| ClassError::UnknownField(name.to_owned()))
}

fn order_of(model: &Model, name: &str) -> usize {
    model.fields().order(name).unwrap_or(usize::MAX)
}

/// `dim s` from the source terms: `4 - dim X^* - dim X`, the same for every pair.
///
/// # Errors
///
/// [`ClassError::BrstDimension`] if the pairs disagree.
pub fn brst_dimension(model: &Model) -> Result<Q, ClassError> {
    let mut values = BTreeSet::new();
    for fi in model.fields().iter().filter(|f| f.is_source()) {
        let of = fi.source_of.as_deref().unwrap_or_default();
        let field = info(model, of)?;
        let v = Q::int(4) - Q::from_rational(&fi.dimension) - Q::from_rational(&field.dimension);
        values.insert(v);
    }
    if values.len() != 1 {
        return Err(ClassError::BrstDimension(
            values.iter().map(Q::to_string).collect(),
        ));
    }
    Ok(*values.iter().next().expect("one value"))
}

/// `D_g = 4 + g dim s`: the largest dimension of a local functional of ghost number `g`.
///
/// # Errors
///
/// As [`brst_dimension`].
pub fn dimension_bound(model: &Model, ghost_number: i32) -> Result<Q, ClassError> {
    Ok(Q::int(4) + Q::int(ghost_number as i128) * brst_dimension(model)?)
}

/// The fields and sources that occur as external legs (all but the auxiliary
/// field and the antighost), in canonical order.
pub fn external_fields(model: &Model) -> Vec<String> {
    model
        .fields()
        .iter()
        .filter(|f| !EXCLUDED.contains(&f.kind))
        .map(|f| f.name.clone())
        .collect()
}

/// The physical chirality of the spinor slot: `P_c` for `Psi`, `P_cbar` for
/// `Psibar`, that of the field for a source.
///
/// # Errors
///
/// [`ClassError::NoChirality`] for a fermion without a definite chirality.
pub fn spinor_chirality(model: &Model, fi: &FieldInfo) -> Result<Chirality, ClassError> {
    let base = match &fi.source_of {
        Some(of) => info(model, of)?,
        None => fi,
    };
    let c = base
        .chirality
        .ok_or_else(|| ClassError::NoChirality(base.name.clone()))?;
    Ok(if base.kind == FieldKind::Fermion {
        c
    } else {
        c.opposite()
    })
}

/// Per-model data of the counters: tori and characters of every field.
struct Characters<'m> {
    model: &'m Model,
    factors: Vec<(GaugeFactor, Torus, i64)>,
    lorentz: Torus,
}

impl<'m> Characters<'m> {
    fn new(model: &'m Model) -> Self {
        let factors = model
            .group()
            .factors()
            .iter()
            .map(|f| {
                if f.is_abelian() {
                    let mut l: i128 = 1;
                    for fi in model.fields().iter() {
                        let d = Q::from_rational(&fi.charge(f.name())).denom();
                        l = l / gcd(l, d) * d;
                    }
                    (f.clone(), Torus::u1(), l as i64)
                } else {
                    (f.clone(), Torus::su(f.n()), 1)
                }
            })
            .collect();
        Characters {
            model,
            factors,
            lorentz: Torus::lorentz(),
        }
    }

    fn lorentz_character(&self, name: &str, physical: bool) -> Result<Laurent, ClassError> {
        let fi = info(self.model, name)?;
        let mut out = one(2);
        for slot in &fi.slots {
            match slot.space {
                Space::Lorentz => out = mul(&out, &vector4()),
                Space::Spinor => {
                    let s = if physical {
                        spinor4(spinor_chirality(self.model, fi)?)
                    } else {
                        let mut d = spinor4(Chirality::Left);
                        add_into(&mut d, &spinor4(Chirality::Right), 1);
                        d
                    };
                    out = mul(&out, &s);
                }
                _ => {}
            }
        }
        Ok(out)
    }

    fn group_character(&self, name: &str, k: usize) -> Result<Laurent, ClassError> {
        let fi = info(self.model, name)?;
        let (f, _, scale) = &self.factors[k];
        if f.is_abelian() {
            let q = Q::from_rational(&fi.charge(f.name()));
            let e = (q.numer() * (*scale as i128) / q.denom()) as i64;
            return Ok(from_weights([vec![e]]));
        }
        let mut out = one(f.n() - 1);
        for slot in &fi.slots {
            let same = slot.factor.as_deref() == Some(f.name());
            let kind_ok = matches!(
                slot.space,
                Space::Adjoint { .. } | Space::Fundamental { .. }
            );
            if same
                && kind_ok
                && let Some(rep) = &slot.rep
            {
                out = mul(&out, &su_character(f.n(), rep));
            }
        }
        Ok(out)
    }
}

fn cycle_trace(torus: &Torus, cycles: &[(&Laurent, i64)]) -> i128 {
    let mut chi = one(torus.nvars);
    for (c, l) in cycles {
        chi = mul(&chi, &power_map(c, *l));
    }
    torus.integrate(&chi)
}

/// Trace of a permutation of identical legs on the invariant subspace of a
/// product representation of one factor: `cycles` are `(representation,
/// length)`; all lengths 1 give the dimension of the space of invariant
/// tensors. U(1) representations are charges.
pub fn invariant_trace(factor: &GaugeFactor, cycles: &[(Rep, i64)]) -> i128 {
    if factor.is_abelian() {
        let mut l: i128 = 1;
        for (r, _) in cycles {
            if let Rep::Charge(q) = r {
                let d = Q::from_rational(q).denom();
                l = l / gcd(l, d) * d;
            }
        }
        let chars: Vec<Laurent> = cycles
            .iter()
            .map(|(r, _)| {
                let q = match r {
                    Rep::Charge(q) => Q::from_rational(q),
                    _ => Q::int(0),
                };
                from_weights([vec![(q.numer() * l / q.denom()) as i64]])
            })
            .collect();
        let cyc: Vec<(&Laurent, i64)> = chars
            .iter()
            .zip(cycles)
            .map(|(c, (_, n))| (c, *n))
            .collect();
        return cycle_trace(&Torus::u1(), &cyc);
    }
    let torus = Torus::su(factor.n());
    let chars: Vec<Laurent> = cycles
        .iter()
        .map(|(r, _)| su_character(factor.n(), r))
        .collect();
    let cyc: Vec<(&Laurent, i64)> = chars
        .iter()
        .zip(cycles)
        .map(|(c, (_, n))| (c, *n))
        .collect();
    cycle_trace(&torus, &cyc)
}

fn partitions(m: usize) -> Vec<Vec<usize>> {
    fn rec(m: usize, largest: usize, out: &mut Vec<Vec<usize>>, cur: &mut Vec<usize>) {
        if m == 0 {
            out.push(cur.clone());
            return;
        }
        for first in (1..=m.min(largest)).rev() {
            cur.push(first);
            rec(m - first, first, out, cur);
            cur.pop();
        }
    }
    let mut out = Vec::new();
    rec(m, m, &mut out, &mut Vec::new());
    out
}

fn centraliser(parts: &[usize]) -> i128 {
    let mut mult: BTreeMap<usize, i128> = BTreeMap::new();
    for p in parts {
        *mult.entry(*p).or_insert(0) += 1;
    }
    let mut out: i128 = 1;
    for (len, m) in mult {
        out *= (len as i128).pow(m as u32);
        out *= (1..=m).product::<i128>();
    }
    out
}

/// `[t^k]` of `det(1 - t g | V) prod_c chi_c(g^l) / det(1 - t^l g^l | V)` for
/// `V` with the given weights.
fn series(
    nvars: usize,
    weights: &[Exp],
    cycles: &[(Option<&Laurent>, i64)],
    max_degree: usize,
) -> Vec<Laurent> {
    let mut s: Vec<Laurent> = vec![Laurent::new(); max_degree + 1];
    s[0] = one(nvars);
    let times = |s: &mut Vec<Laurent>, poly: &[(usize, Laurent)]| {
        let mut new = vec![Laurent::new(); max_degree + 1];
        for (k, sk) in s.iter().enumerate() {
            if sk.is_empty() {
                continue;
            }
            for (deg, c) in poly {
                if k + deg <= max_degree {
                    let prod = mul(sk, c);
                    add_into(&mut new[k + deg], &prod, 1);
                }
            }
        }
        *s = new;
    };
    for w in weights {
        // (1 - t e^w)
        let mut minus = Laurent::new();
        minus.insert(w.clone(), -1);
        times(&mut s, &[(0, one(nvars)), (1, minus)]);
    }
    for (chi, length) in cycles {
        if let Some(chi) = chi {
            times(&mut s, &[(0, power_map(chi, *length))]);
        }
        let l = *length as usize;
        for w in weights {
            let geometric: Vec<(usize, Laurent)> = (0..=max_degree / l)
                .map(|j| {
                    let mut m = Laurent::new();
                    m.insert(w.iter().map(|x| *length * j as i64 * x).collect(), 1);
                    (l * j, m)
                })
                .collect();
            times(&mut s, &geometric);
        }
    }
    s
}

fn content(model: &Model, fields: &[String]) -> Vec<(String, usize)> {
    let mut c: BTreeMap<String, usize> = BTreeMap::new();
    for f in fields {
        *c.entry(f.clone()).or_insert(0) += 1;
    }
    let mut v: Vec<(String, usize)> = c.into_iter().collect();
    v.sort_by_key(|(n, _)| order_of(model, n));
    v
}

fn cycle_types(content: &[(String, usize)]) -> Vec<Vec<Vec<usize>>> {
    let mut out: Vec<Vec<Vec<usize>>> = vec![Vec::new()];
    for (_, m) in content {
        let parts = partitions(*m);
        let mut next = Vec::new();
        for prefix in &out {
            for p in &parts {
                let mut v = prefix.clone();
                v.push(p.clone());
                next.push(v);
            }
        }
        out = next;
    }
    out
}

/// The weight `1/z` and sign of a choice of cycle types, and the rigid factor
/// (the product over the gauge factors of the traces on the invariants).
fn rigid_weight(
    chars: &Characters,
    model: &Model,
    content: &[(String, usize)],
    group: &[Vec<Laurent>],
    types: &[Vec<usize>],
) -> Result<(Q, i128), ClassError> {
    let mut weight = Q::int(1);
    let mut sign: i128 = 1;
    for ((n, _), parts) in content.iter().zip(types) {
        weight = weight * Q::new(1, centraliser(parts));
        if info(model, n)?.odd {
            let s: usize = parts.iter().map(|l| l - 1).sum();
            if s % 2 == 1 {
                sign = -sign;
            }
        }
    }
    let mut rigid: i128 = 1;
    for (k, (_, torus, _)) in chars.factors.iter().enumerate() {
        let cyc: Vec<(&Laurent, i64)> = content
            .iter()
            .enumerate()
            .flat_map(|(i, _)| types[i].iter().map(move |l| (i, *l)))
            .map(|(i, l)| (&group[i][k], l as i64))
            .collect();
        rigid *= cycle_trace(torus, &cyc);
        if rigid == 0 {
            break;
        }
    }
    Ok((weight * Q::int(sign), rigid))
}

/// `(N_0, .., N_max_degree)`: the number of independent Lorentz-covariant,
/// rigidly invariant, graded-symmetric vertex structures of the legs `fields`
/// homogeneous of degree `k` in the momenta. With flavour the counts are per
/// flavour structure. `physical`: fermion legs are the physical chiral
/// components (`false`: full Dirac spinors).
///
/// # Errors
///
/// Unknown fields, [`ClassError::NonInteger`] (a bug),
/// [`ClassError::IdenticalFlavourLegs`] when the class has structures and two
/// identical legs with a flavour slot.
pub fn structure_counts(
    model: &Model,
    fields: &[String],
    max_degree: i128,
    physical: bool,
) -> Result<Vec<u64>, ClassError> {
    if max_degree < 0 {
        return Ok(Vec::new());
    }
    let max_degree = max_degree as usize;
    let chars = Characters::new(model);
    let content = content(model, fields);
    let lorentz: Vec<Laurent> = content
        .iter()
        .map(|(n, _)| chars.lorentz_character(n, physical))
        .collect::<Result<_, _>>()?;
    let group: Vec<Vec<Laurent>> = content
        .iter()
        .map(|(n, _)| {
            (0..chars.factors.len())
                .map(|k| chars.group_character(n, k))
                .collect()
        })
        .collect::<Result<_, _>>()?;
    let vec4: Vec<Exp> = vector4().into_keys().collect();
    let mut totals = vec![Q::int(0); max_degree + 1];
    for types in cycle_types(&content) {
        let (weight, rigid) = rigid_weight(&chars, model, &content, &group, &types)?;
        if rigid == 0 {
            continue;
        }
        let cycles: Vec<(Option<&Laurent>, i64)> = content
            .iter()
            .enumerate()
            .flat_map(|(i, _)| types[i].iter().map(move |l| (i, *l)))
            .map(|(i, l)| (Some(&lorentz[i]), l as i64))
            .collect();
        for (k, c) in series(2, &vec4, &cycles, max_degree).iter().enumerate() {
            if !c.is_empty() {
                totals[k] = totals[k] + weight * Q::int(rigid * chars.lorentz.integrate(c));
            }
        }
    }
    let out = integers(fields, &totals)?;
    let flavoured = content
        .iter()
        .any(|(n, m)| *m > 1 && flavour_role(model, n).is_some());
    if out.iter().any(|x| *x != 0) && flavoured {
        return Err(ClassError::IdenticalFlavourLegs(fields.to_vec()));
    }
    Ok(out)
}

fn integers(fields: &[String], totals: &[Q]) -> Result<Vec<u64>, ClassError> {
    if totals.iter().any(|t| !t.is_integer() || t.numer() < 0) {
        return Err(ClassError::NonInteger {
            fields: fields.to_vec(),
            counts: totals.iter().map(Q::to_string).collect(),
        });
    }
    Ok(totals.iter().map(|t| t.numer() as u64).collect())
}

// ------------------------------------------------------------------------------------------ split counts

/// Default rank `r` of the compact form `SO(2r + 1)` of `O(d - 4)` in
/// [`split_structure_counts`].
pub const HATTED_RANK: usize = 4;

/// The largest antisymmetrised product of `gammahat` on a fermion line.
const CLIFFORD_DEGREE: usize = 4;

/// The mass dimensions a local functional of ghost number `g` can have:
/// `D_g - w` for every `w` that is the dimension of a monomial in the
/// dimensionful parameters (`0 <= D_g - w`).
///
/// # Errors
///
/// [`ClassError::NegativeParameterDimension`], or as [`dimension_bound`].
pub fn allowed_dimensions(model: &Model, ghost_number: i32) -> Result<BTreeSet<Q>, ClassError> {
    let dims: Vec<Q> = model
        .parameter_dimensions()
        .iter()
        .map(|(_, v)| Q::from_rational(v))
        .collect();
    if dims.iter().any(|d| *d < Q::int(0)) {
        return Err(ClassError::NegativeParameterDimension);
    }
    let bound = dimension_bound(model, ghost_number)?;
    let steps: BTreeSet<Q> = dims.into_iter().filter(|d| *d > Q::int(0)).collect();
    let mut reach: BTreeSet<Q> = [Q::int(0)].into_iter().collect();
    let mut todo = vec![Q::int(0)];
    while let Some(w) = todo.pop() {
        for s in &steps {
            let nxt = w + *s;
            if nxt <= bound && reach.insert(nxt) {
                todo.push(nxt);
            }
        }
    }
    Ok(reach.into_iter().map(|w| bound - w).collect())
}

/// Characters of `SO(4) x SO(2r + 1)` in doubled weights.
struct SplitLorentz {
    nvars: usize,
    barred: Vec<Exp>,
    hatted: Vec<Exp>,
    shifts: Vec<(Exp, i128)>,
}

fn permutation_sign(perm: &[usize]) -> i128 {
    let mut seen = vec![false; perm.len()];
    let mut sign = 1;
    for i in 0..perm.len() {
        let mut len = 0;
        let mut j = i;
        while !seen[j] {
            seen[j] = true;
            j = perm[j];
            len += 1;
        }
        if len > 0 && (len - 1) % 2 == 1 {
            sign = -sign;
        }
    }
    sign
}

fn permutations(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for p in permutations(n - 1) {
        for k in 0..n {
            let mut q = p.clone();
            q.insert(k, n - 1);
            out.push(q);
        }
    }
    out
}

impl SplitLorentz {
    fn new(r: usize) -> Self {
        let nvars = 2 + r;
        let pad = |v: Vec<i64>| -> Exp {
            let mut v = v;
            v.resize(nvars, 0);
            v
        };
        let mut barred = Vec::new();
        for a in [1, -1] {
            for b in [1, -1] {
                barred.push(pad(vec![a, b]));
            }
        }
        let mut hatted = Vec::new();
        for i in 0..r {
            for sgn in [2, -2] {
                let mut v = vec![0i64; nvars];
                v[2 + i] = sgn;
                hatted.push(v);
            }
        }
        if r > 0 {
            hatted.push(vec![0; nvars]);
        }
        let mut shifts4 = Vec::new();
        for f0 in [1i64, -1] {
            for f1 in [1i64, -1] {
                shifts4.push((vec![1 - f0, 1 - f1], (f0 * f1) as i128));
            }
        }
        let rho: Vec<i64> = (0..r).map(|i| 2 * (r - i) as i64 - 1).collect();
        let mut shifts_b: Vec<(Vec<i64>, i128)> = Vec::new();
        for perm in permutations(r) {
            let psign = permutation_sign(&perm);
            for mask in 0..(1usize << r) {
                let signs: Vec<i64> = (0..r)
                    .map(|i| if mask >> i & 1 == 1 { -1 } else { 1 })
                    .collect();
                let image: Vec<i64> = (0..r).map(|i| signs[i] * rho[perm[i]]).collect();
                let mut sign = psign;
                for x in &signs {
                    sign *= *x as i128;
                }
                shifts_b.push((rho.iter().zip(&image).map(|(a, b)| a - b).collect(), sign));
            }
        }
        let mut shifts = Vec::new();
        for (a, s) in &shifts4 {
            for (b, t) in &shifts_b {
                let mut e = a.clone();
                e.extend(b);
                shifts.push((e, s * t));
            }
        }
        SplitLorentz {
            nvars,
            barred,
            hatted,
            shifts,
        }
    }

    fn vector(&self, split: bool) -> Vec<Exp> {
        let mut v = self.barred.clone();
        if split {
            v.extend(self.hatted.iter().cloned());
        }
        v
    }

    fn invariants(&self, character: &Laurent) -> i128 {
        self.shifts
            .iter()
            .map(|(e, s)| s * character.get(e).copied().unwrap_or(0))
            .sum()
    }

    fn spinor(&self, c: Chirality) -> Laurent {
        let e = |a: i64, b: i64| {
            let mut v = vec![0i64; self.nvars];
            v[0] = a;
            v[1] = b;
            v
        };
        match c {
            Chirality::Left => from_weights([e(1, 0), e(-1, 0)]),
            Chirality::Right => from_weights([e(0, 1), e(0, -1)]),
        }
    }

    fn clifford(&self, degree: usize) -> Laurent {
        let mut out = Laurent::new();
        let n = self.hatted.len();
        for mask in 0u32..(1u32 << n) {
            if mask.count_ones() as usize > degree {
                continue;
            }
            let mut e = vec![0i64; self.nvars];
            for (i, w) in self.hatted.iter().enumerate() {
                if mask >> i & 1 == 1 {
                    for j in 0..self.nvars {
                        e[j] += w[j];
                    }
                }
            }
            *out.entry(e).or_insert(0) += 1;
        }
        out
    }
}

fn split_count(
    model: &Model,
    chars: &Characters,
    fields: &[String],
    max_degree: usize,
    chirality: &BTreeMap<String, Chirality>,
    lor: &SplitLorentz,
    split: bool,
) -> Result<Vec<i128>, ClassError> {
    let content = content(model, fields);
    let weights = lor.vector(split);
    let vector = from_weights(weights.iter().cloned());
    let mut character = Vec::new();
    let mut n_spinors = 0;
    let mut spinor_names = Vec::new();
    for (n, m) in &content {
        let mut c = one(lor.nvars);
        for slot in &info(model, n)?.slots {
            match slot.space {
                Space::Lorentz => c = mul(&c, &vector),
                Space::Spinor => {
                    c = mul(&c, &lor.spinor(chirality[n]));
                    spinor_names.push(n.clone());
                    n_spinors += m;
                }
                _ => {}
            }
        }
        character.push(c);
    }
    if n_spinors % 2 == 1 {
        return Ok(vec![0; max_degree + 1]);
    }
    let unsupported = content
        .iter()
        .any(|(n, m)| *m > 1 && spinor_names.contains(n))
        || !(n_spinors == 0 || n_spinors == 2);
    let line = if !spinor_names.is_empty() && split {
        lor.clifford(CLIFFORD_DEGREE)
    } else {
        one(lor.nvars)
    };
    let group: Vec<Vec<Laurent>> = content
        .iter()
        .map(|(n, _)| {
            (0..chars.factors.len())
                .map(|k| chars.group_character(n, k))
                .collect()
        })
        .collect::<Result<_, _>>()?;
    let mut totals = vec![Q::int(0); max_degree + 1];
    for types in cycle_types(&content) {
        let (weight, rigid) = rigid_weight(chars, model, &content, &group, &types)?;
        if rigid == 0 {
            continue;
        }
        if unsupported {
            return Err(ClassError::UnsupportedSplit(fields.to_vec()));
        }
        let mut chi = line.clone();
        let mut lengths = Vec::new();
        for (i, parts) in types.iter().enumerate() {
            for l in parts {
                chi = mul(&chi, &power_map(&character[i], *l as i64));
                lengths.push((None, *l as i64));
            }
        }
        for (k, s) in series(lor.nvars, &weights, &lengths, max_degree)
            .iter()
            .enumerate()
        {
            if !s.is_empty() {
                totals[k] = totals[k] + weight * Q::int(rigid * lor.invariants(&mul(&chi, s)));
            }
        }
    }
    Ok(integers(fields, &totals)?
        .into_iter()
        .map(|x| x as i128)
        .collect())
}

/// `((four-dimensional, hatted), ...)` per momentum degree `k = 0 ..
/// max_degree`: the number of independent vertex structures of the legs in
/// the regularised (BMHV) theory, covariant under `SO(1,3) x O(d - 4)`, split
/// into those without a hatted object and those with at least one. `sterile`:
/// legs taken with the opposite chirality (each at most once). A degree whose
/// dimension is not in [`allowed_dimensions`] counts `(0, 0)`.
///
/// # Errors
///
/// [`ClassError::HattedRank`], [`ClassError::BadSterile`],
/// [`ClassError::UnsupportedSplit`], [`ClassError::SplitBelowFour`], unknown fields.
pub fn split_structure_counts(
    model: &Model,
    fields: &[String],
    max_degree: i128,
    sterile: &[String],
    hatted_rank: usize,
) -> Result<Vec<(u64, u64)>, ClassError> {
    if max_degree < 0 {
        return Ok(Vec::new());
    }
    if hatted_rank < HATTED_RANK {
        return Err(ClassError::HattedRank(hatted_rank));
    }
    let max_degree = max_degree as usize;
    let mut chirality = BTreeMap::new();
    for n in fields {
        let fi = info(model, n)?;
        if fi.slots.iter().any(|s| s.space == Space::Spinor) {
            chirality.insert(n.clone(), spinor_chirality(model, fi)?);
        }
    }
    for n in sterile {
        let fi = info(model, n)?;
        let repeated = sterile.iter().filter(|x| *x == n).count() > 1;
        if !chirality.contains_key(n) || fi.is_source() || repeated {
            return Err(ClassError::BadSterile(n.clone()));
        }
        let c = chirality[n].opposite();
        chirality.insert(n.clone(), c);
    }
    let mut ghost = 0;
    let mut dimension = Q::int(0);
    for n in fields {
        let fi = info(model, n)?;
        ghost += fi.ghost_number;
        dimension = dimension + Q::from_rational(&fi.dimension);
    }
    let allowed = allowed_dimensions(model, ghost)?;
    let chars = Characters::new(model);
    let four = split_count(
        model,
        &chars,
        fields,
        max_degree,
        &chirality,
        &SplitLorentz::new(0),
        false,
    )?;
    let split = split_count(
        model,
        &chars,
        fields,
        max_degree,
        &chirality,
        &SplitLorentz::new(hatted_rank),
        true,
    )?;
    let mut out = Vec::new();
    for (k, (a, b)) in four.iter().zip(&split).enumerate() {
        if b < a {
            return Err(ClassError::SplitBelowFour(fields.to_vec()));
        }
        if allowed.contains(&(dimension + Q::int(k as i128))) {
            out.push((*a as u64, (b - a) as u64));
        } else {
            out.push((0, 0));
        }
    }
    Ok(out)
}

// ------------------------------------------------------------------------------------------ classes

/// One class of external legs.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LegClass {
    /// The legs in canonical field order.
    pub fields: Vec<String>,
    /// The ghost number.
    pub ghost_number: i32,
    /// `sum_j dim Phi_j`.
    pub dimension: Q,
    /// `D_g`.
    pub bound: Q,
    /// Independent vertex structures per momentum degree (per flavour structure).
    pub structures: Vec<u64>,
    /// The kind signature ([`kind_signature`]).
    pub signature: String,
    /// The sector ([`sector`]).
    pub sector: String,
}

impl LegClass {
    /// Superficial degree of divergence `D_g - sum_j dim Phi_j` of a one-loop graph.
    pub fn degree(&self) -> Q {
        self.bound - self.dimension
    }

    /// Number of independent local monomials of the class (all degrees).
    pub fn n_structures(&self) -> u64 {
        self.structures.iter().sum()
    }

    /// `g<ghost number>_<sector>`.
    pub fn key(&self) -> String {
        format!("g{}_{}", self.ghost_number, self.sector)
    }

    /// The canonical name of the class: its legs joined by spaces (the oracle's
    /// basis-name bracket, e.g. `gh_G Q Qbar`).
    pub fn name(&self) -> String {
        self.fields.join(" ")
    }
}

fn kind_letter(kind: FieldKind) -> Option<char> {
    match kind {
        FieldKind::Ghost => Some('c'),
        FieldKind::Fermion | FieldKind::FermionBar => Some('F'),
        FieldKind::Scalar | FieldKind::ScalarConj => Some('S'),
        FieldKind::Gauge => Some('V'),
        _ => None,
    }
}

fn letter_rank(c: char) -> usize {
    "cFSV".find(c).unwrap_or(usize::MAX)
}

/// The multiset of field kinds of a class, e.g. `cFFV` or `cc*FF`.
///
/// # Errors
///
/// [`ClassError::NotALeg`] for an auxiliary field or an antighost.
pub fn kind_signature(model: &Model, fields: &[String]) -> Result<String, ClassError> {
    let mut plain = Vec::new();
    let mut sources = Vec::new();
    for name in fields {
        let fi = info(model, name)?;
        if let Some(of) = &fi.source_of {
            let base = info(model, of)?;
            sources.push(
                kind_letter(base.kind)
                    .ok_or_else(|| ClassError::NotALeg(of.clone(), base.kind.as_str().into()))?,
            );
        } else {
            plain.push(
                kind_letter(fi.kind)
                    .ok_or_else(|| ClassError::NotALeg(name.clone(), fi.kind.as_str().into()))?,
            );
        }
    }
    plain.sort_by_key(|c| letter_rank(*c));
    sources.sort_by_key(|c| letter_rank(*c));
    let mut out: String = plain.into_iter().collect();
    for s in sources {
        out.push('*');
        out.push(s);
    }
    Ok(out)
}

/// `sources` for a class with a BRST source, otherwise its [`kind_signature`].
///
/// # Errors
///
/// As [`kind_signature`].
pub fn sector(model: &Model, fields: &[String]) -> Result<String, ClassError> {
    for n in fields {
        if info(model, n)?.is_source() {
            return Ok("sources".into());
        }
    }
    kind_signature(model, fields)
}

/// The legs of the hermitian-conjugate class, in canonical order.
///
/// # Errors
///
/// Unknown fields.
pub fn conjugate_fields(model: &Model, fields: &[String]) -> Result<Vec<String>, ClassError> {
    let mut out: Vec<String> = fields
        .iter()
        .map(|n| info(model, n).map(|f| f.conjugate.clone()))
        .collect::<Result<_, _>>()?;
    out.sort_by_key(|n| order_of(model, n));
    Ok(out)
}

/// The fields of `fields` in canonical order (the key of a class).
pub fn canonical(model: &Model, fields: &[String]) -> Vec<String> {
    let mut v = fields.to_vec();
    v.sort_by_key(|n| order_of(model, n));
    v
}

/// `(starts, ends)`: the multiplets of the legs with flavour role start and end,
/// in leg order. Empty without flavour.
pub fn flavour_multiplets(model: &Model, fields: &[String]) -> (Vec<String>, Vec<String>) {
    let mut starts = Vec::new();
    let mut ends = Vec::new();
    for n in fields {
        let Some(fi) = model.fields().get(n) else {
            continue;
        };
        let m = fi.multiplet.clone().unwrap_or_default();
        match flavour_role(model, n) {
            Some(Role::Start) => starts.push(m),
            Some(Role::End) => ends.push(m),
            None => {}
        }
    }
    (starts, ends)
}

/// True if some flavour structure exists for the legs: as many start as end
/// legs and a pairing such that every end multiplet is reachable from its
/// start by the letters of the flavour matrices. Always true without flavour.
pub fn flavour_admissible(model: &Model, fields: &[String]) -> bool {
    let (starts, ends) = flavour_multiplets(model, fields);
    if starts.len() != ends.len() {
        return false;
    }
    if starts.is_empty() {
        return true;
    }
    let algebra = FlavourAlgebra::new(model);
    let mut reach: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for m in &starts {
        if reach.contains_key(m) {
            continue;
        }
        let mut seen: BTreeSet<String> = [m.clone()].into_iter().collect();
        let mut todo = vec![m.clone()];
        while let Some(cur) = todo.pop() {
            for letter in algebra.letters() {
                if algebra.source(&letter) == cur {
                    let t = algebra.target(&letter);
                    if seen.insert(t.clone()) {
                        todo.push(t);
                    }
                }
            }
        }
        reach.insert(m.clone(), seen);
    }
    permutations(ends.len()).iter().any(|perm| {
        starts
            .iter()
            .zip(perm)
            .all(|(s, j)| reach[s].contains(&ends[*j]))
    })
}

fn multisets(model: &Model, names: &[String], bound: Q) -> Result<Vec<Vec<String>>, ClassError> {
    let dims: Vec<Q> = names
        .iter()
        .map(|n| info(model, n).map(|f| Q::from_rational(&f.dimension)))
        .collect::<Result<_, _>>()?;
    if dims.iter().any(|d| *d <= Q::int(0)) {
        return Err(ClassError::NonPositiveDimension);
    }
    fn rec(
        names: &[String],
        dims: &[Q],
        start: usize,
        budget: Q,
        chosen: &mut Vec<String>,
        out: &mut Vec<Vec<String>>,
    ) {
        if !chosen.is_empty() {
            out.push(chosen.clone());
        }
        for k in start..names.len() {
            if dims[k] <= budget {
                chosen.push(names[k].clone());
                rec(names, dims, k, budget - dims[k], chosen, out);
                chosen.pop();
            }
        }
    }
    let mut out = Vec::new();
    rec(names, &dims, 0, bound, &mut Vec::new(), &mut out);
    Ok(out)
}

/// All leg classes of ghost number `ghost_number` with `sum dim <= bound`
/// (default [`dimension_bound`]) that admit a non-vanishing, Lorentz-invariant,
/// rigidly invariant local monomial (with flavour: and a flavour structure).
/// `fields` restricts the legs (default [`external_fields`]). Order: by number
/// of legs, then canonical field order.
///
/// # Errors
///
/// As the counters.
pub fn leg_classes(
    model: &Model,
    ghost_number: i32,
    bound: Option<Q>,
    physical: bool,
    fields: Option<&[String]>,
) -> Result<Vec<LegClass>, ClassError> {
    let bound = match bound {
        Some(b) => b,
        None => dimension_bound(model, ghost_number)?,
    };
    let mut names: Vec<String> = match fields {
        Some(f) => f.to_vec(),
        None => external_fields(model),
    };
    names.sort_by_key(|n| order_of(model, n));
    let mut out = Vec::new();
    for legs in multisets(model, &names, bound)? {
        let mut ghost = 0;
        let mut dimension = Q::int(0);
        for n in &legs {
            let fi = info(model, n)?;
            ghost += fi.ghost_number;
            dimension = dimension + Q::from_rational(&fi.dimension);
        }
        if ghost != ghost_number || !flavour_admissible(model, &legs) {
            continue;
        }
        let counts = structure_counts(model, &legs, (bound - dimension).floor(), physical)?;
        if counts.iter().all(|c| *c == 0) {
            continue;
        }
        out.push(LegClass {
            signature: kind_signature(model, &legs)?,
            sector: sector(model, &legs)?,
            fields: legs,
            ghost_number,
            dimension,
            bound,
            structures: counts,
        });
    }
    out.sort_by_key(|c| {
        (
            c.fields.len(),
            c.fields
                .iter()
                .map(|n| order_of(model, n))
                .collect::<Vec<_>>(),
        )
    });
    Ok(out)
}

/// The classes grouped by [`LegClass::key`], ordered by ghost number, then by
/// the number of legs of their smallest class.
pub fn by_sector(classes: &[LegClass]) -> Vec<(String, Vec<LegClass>)> {
    let mut sorted: Vec<&LegClass> = classes.iter().collect();
    sorted.sort_by_key(|c| (c.ghost_number, c.fields.len()));
    let mut out: Vec<(String, Vec<LegClass>)> = Vec::new();
    for c in sorted {
        match out.iter_mut().find(|(k, _)| *k == c.key()) {
            Some((_, v)) => v.push(c.clone()),
            None => out.push((c.key(), vec![c.clone()])),
        }
    }
    out
}

// ------------------------------------------------------------------------------------------ order dependence

/// The leg classes of one ghost number at a loop order `l`, with the number of
/// independent flavour structures each class carries at that order
/// ([`FlavourStructures`]; 1 without flavour). The leg classes themselves do not
/// depend on the order; their flavour multiplicities (and so the number of
/// basis elements) do.
#[derive(Clone, Debug)]
pub struct ClassSet {
    /// The loop order.
    pub order: u32,
    /// The ghost number.
    pub ghost_number: i32,
    /// The classes.
    pub classes: Vec<LegClass>,
    /// Flavour multiplicity per class (same index).
    pub flavour_multiplicity: Vec<u64>,
}

impl ClassSet {
    /// The classes of `ghost_number` at loop order `order`.
    ///
    /// # Errors
    ///
    /// As [`leg_classes`] and [`FlavourStructures`].
    pub fn at_order(model: &Model, ghost_number: i32, order: u32) -> Result<Self, ClassError> {
        let classes = leg_classes(model, ghost_number, None, true, None)?;
        let flavour = FlavourStructures::new(model, order)?;
        let flavour_multiplicity = classes
            .iter()
            .map(|c| flavour.count(&c.fields, Q::int(2 - c.fields.len() as i128)))
            .collect::<Result<_, _>>()?;
        Ok(ClassSet {
            order,
            ghost_number,
            classes,
            flavour_multiplicity,
        })
    }

    /// Total structures, with flavour multiplicities.
    pub fn structures_with_flavour(&self) -> u64 {
        self.classes
            .iter()
            .zip(&self.flavour_multiplicity)
            .map(|(c, m)| c.n_structures() * m)
            .sum()
    }

    /// Total structures per flavour structure.
    pub fn structures(&self) -> u64 {
        self.classes.iter().map(LegClass::n_structures).sum()
    }

    /// The class with the given legs (any order).
    pub fn find(&self, model: &Model, fields: &[String]) -> Option<&LegClass> {
        let key = canonical(model, fields);
        self.classes.iter().find(|c| c.fields == key)
    }
}

/// The support of a functional at loop order `l`: the leg classes on which it
/// can be non-zero at that order (for example the ghost-1 classes with an
/// `l`-loop graph, `F^1_l`). It is a function of the order by construction:
/// the caller supplies the order-`l` evidence (a predicate from diagram
/// generation or a dump), and every class it names must be a leg class.
#[derive(Clone, Debug)]
pub struct Support {
    /// The loop order.
    pub order: u32,
    /// The classes (canonical legs), in the order of the leg classes.
    pub classes: Vec<Vec<String>>,
}

impl Support {
    /// The leg classes of `set` for which `has` is true at `order`.
    pub fn select(set: &ClassSet, order: u32, mut has: impl FnMut(&LegClass, u32) -> bool) -> Self {
        let classes = set
            .classes
            .iter()
            .filter(|c| has(c, order))
            .map(|c| c.fields.clone())
            .collect();
        Support { order, classes }
    }

    /// The support named by a list of classes (legs in any order); refuses a
    /// class that is not a leg class of `set`.
    ///
    /// # Errors
    ///
    /// [`ClassError::UnknownField`] naming the first class that is not a leg class.
    pub fn from_named(
        model: &Model,
        set: &ClassSet,
        order: u32,
        named: &[Vec<String>],
    ) -> Result<Self, ClassError> {
        let wanted: BTreeSet<Vec<String>> = named.iter().map(|c| canonical(model, c)).collect();
        for w in &wanted {
            if set.find(model, w).is_none() {
                return Err(ClassError::UnknownField(format!("class [{}]", w.join(" "))));
            }
        }
        Ok(Support::select(set, order, |c, _| {
            wanted.contains(&c.fields)
        }))
    }

    /// Number of classes.
    pub fn len(&self) -> usize {
        self.classes.len()
    }

    /// True if empty.
    pub fn is_empty(&self) -> bool {
        self.classes.is_empty()
    }
}

// ------------------------------------------------------------------------------------------ all-order classes

/// `(class, sterile legs)` of the all-order enumeration.
pub type ClassVariant = (Vec<String>, Vec<String>);

/// The one-sterile variants of a class: one `[f]` per distinct fermion leg
/// `f` (not a source), in leg order (a ghost-number-1 insertion has at most
/// one sterile leg).
pub fn sterile_variants(model: &Model, legs: &[String]) -> Vec<Vec<String>> {
    let mut out: Vec<Vec<String>> = Vec::new();
    for n in legs {
        if out.iter().any(|v| v[0] == *n) {
            continue;
        }
        if let Some(fi) = model.fields().get(n)
            && !fi.is_source()
            && fi.slots.iter().any(|s| s.space == Space::Spinor)
        {
            out.push(vec![n.clone()]);
        }
    }
    out
}

/// True if a class admits a flavour structure in the flavoured form of the
/// model: a one-generation model is checked on its two-generation copy (the
/// operator list of the all-order basis is the same for every number of
/// generations).
///
/// # Errors
///
/// [`ClassError::Flavour`] if the model has no flavoured form.
pub fn flavour_symmetric(model: &Model, legs: &[String]) -> Result<bool, ClassError> {
    if model.generations() > 1 {
        return Ok(flavour_admissible(model, legs));
    }
    let mut spec = model.spec().clone();
    spec.generations = crate::spec::Multiplicity::Number(2);
    let flavoured = Model::new(spec).map_err(|e| {
        ClassError::Flavour(FlavourError::Weights(format!(
            "model {:?} has no flavoured form: {e}",
            model.name()
        )))
    })?;
    Ok(flavour_admissible(&flavoured, legs))
}

/// `(class, sterile legs)` of every class of ghost number `g` and dimension
/// `<= D_g` with a non-zero split count: the physical classes and, at ghost
/// number 1, every one-sterile variant. Enumerated from the multisets of
/// external fields (not from the four-dimensional classes); order: legs, then
/// physical before sterile.
///
/// # Errors
///
/// As the counters.
pub fn all_order_classes(
    model: &Model,
    ghost_number: i32,
) -> Result<Vec<ClassVariant>, ClassError> {
    let bound = dimension_bound(model, ghost_number)?;
    let mut names = external_fields(model);
    names.sort_by_key(|n| order_of(model, n));
    let mut out = Vec::new();
    for legs in multisets(model, &names, bound)? {
        let mut ghost = 0;
        let mut dimension = Q::int(0);
        for n in &legs {
            let fi = info(model, n)?;
            ghost += fi.ghost_number;
            dimension = dimension + Q::from_rational(&fi.dimension);
        }
        if ghost != ghost_number || !flavour_symmetric(model, &legs)? {
            continue;
        }
        let neutral = model
            .group()
            .factors()
            .iter()
            .filter(|f| f.is_abelian())
            .all(|f| {
                legs.iter().fold(Q::int(0), |acc, n| {
                    acc + Q::from_rational(
                        &model.fields().get(n).expect("a field").charge(f.name()),
                    )
                }) == Q::int(0)
            });
        if !neutral {
            continue;
        }
        let max_degree = (bound - dimension).floor();
        let mut variants = vec![Vec::new()];
        if ghost_number == 1 {
            variants.extend(sterile_variants(model, &legs));
        }
        for v in variants {
            let counts = split_structure_counts(model, &legs, max_degree, &v, HATTED_RANK)?;
            if counts.iter().any(|(a, b)| a + b > 0) {
                out.push((legs.clone(), v));
            }
        }
    }
    let key = |c: &ClassVariant| {
        (
            c.0.len(),
            c.0.iter().map(|n| order_of(model, n)).collect::<Vec<_>>(),
            c.1.len(),
            c.1.iter().map(|n| order_of(model, n)).collect::<Vec<_>>(),
        )
    };
    out.sort_by_key(key);
    Ok(out)
}

// ------------------------------------------------------------------------------------------ sampling size of a step

/// The ghost numbers whose classes an order step evaluates on flavour
/// samples: the fits and checks of ghost numbers 0 and 1, and the image of
/// the Wess-Zumino condition D-4 (`b P X_L`, ghost number 2, split by class in
/// `crate::order_loop::wess_zumino_check`).
pub const STEP_GHOST_NUMBERS: [i32; 3] = [0, 1, 2];

/// The sampling minimum of the classes of one ghost number.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GhostSampling {
    /// The ghost number.
    pub ghost_number: i32,
    /// How many classes the enumeration has (the union of [`leg_classes`]
    /// with full Dirac legs and [`all_order_classes`], as the fits read them).
    pub classes: usize,
    /// [`crate::flavour::sampling_minimum`] over them.
    pub minimum: usize,
}

/// The derived sampling minimum of an order step of a symbolic model, to be
/// recorded with the declared margin ([`crate::spec::SamplingSize`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StepSampling {
    /// The loop order `l`.
    pub loop_order: u32,
    /// Per ghost number of [`STEP_GHOST_NUMBERS`], in that order.
    pub per_ghost: Vec<GhostSampling>,
    /// The step's minimum: the largest of `per_ghost`.
    pub minimum: usize,
}

/// The sampling minimum of an order step at loop order `l`: [`crate::flavour::sampling_minimum`]
/// over the model's OWN enumeration of the classes of every ghost number the step evaluates
/// ([`STEP_GHOST_NUMBERS`]), the ghost-2 classes of the Wess-Zumino image included. Nothing is
/// handed in: a minimum taken over the fit classes alone is 7 at two loops for `sm_ng`, while the
/// image (`H H H H gh gh`, `Q Ubar H gh gh`) needs 8, and the certificate would then refuse it
/// (`SamplingTooSmall`, which checks the declared minimum, not the margin).
///
/// # Errors
///
/// The enumeration's refusals; [`FlavourError::NotSymbolic`] for a numeric
/// multiplicity.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{classes::step_sampling_minimum, spec::{Model, SamplingSize}};
///
/// let model = Model::builtin_sampled("sm_ng", SamplingSize { minimum: 2, margin: 0 })?;
/// let step = step_sampling_minimum(&model, 1)?;
/// let per: Vec<_> = step.per_ghost.iter().map(|g| (g.ghost_number, g.minimum)).collect();
/// assert_eq!((per, step.minimum), (vec![(0, 4), (1, 5), (2, 6)], 6));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn step_sampling_minimum(model: &Model, loop_order: u32) -> Result<StepSampling, ClassError> {
    if !model.is_symbolic() {
        return Err(FlavourError::NotSymbolic(model.name().to_owned()).into());
    }
    let mut per_ghost = Vec::with_capacity(STEP_GHOST_NUMBERS.len());
    for ghost_number in STEP_GHOST_NUMBERS {
        let mut found: BTreeSet<Vec<String>> = leg_classes(model, ghost_number, None, false, None)?
            .into_iter()
            .map(|c| canonical(model, &c.fields))
            .collect();
        for (c, _) in all_order_classes(model, ghost_number)? {
            found.insert(canonical(model, &c));
        }
        let classes: Vec<Vec<String>> = found.into_iter().collect();
        let minimum = crate::flavour::sampling_minimum(model, loop_order, &classes)?;
        per_ghost.push(GhostSampling {
            ghost_number,
            classes: classes.len(),
            minimum,
        });
    }
    let minimum = per_ghost.iter().map(|g| g.minimum).max().unwrap_or(2);
    Ok(StepSampling {
        loop_order,
        per_ghost,
        minimum,
    })
}

/// The port model of an order step of loop order `loop_order` and how it was sampled: a model with a SYMBOLIC
/// multiplicity is sampled at the step's sampling minimum ([`step_sampling_minimum`] on the model's own enumeration,
/// never typed in) plus the declared `margin` (0 when `None`), and both are returned for the step's record; a model
/// with a numeric multiplicity is built as it is ([`Model::builtin`]; no record, a margin is refused).
///
/// # Errors
///
/// A text: an unknown model, a margin for a numeric model, the enumeration's error.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::classes::step_model;
///
/// let (model, sampling) = step_model("sm_ng", 1, None)?;
/// let (step, size) = sampling.expect("a symbolic model is sampled");
/// assert_eq!((step.minimum, size.minimum, size.margin, model.generations()), (6, 6, 0, 6));
/// let (one, none) = step_model("sm_one_family", 1, None)?;
/// assert!(none.is_none() && one.name() == "sm_one_family");
/// assert!(step_model("sm_one_family", 1, Some(1)).is_err());
/// # Ok::<(), String>(())
/// ```
pub fn step_model(
    name: &str,
    loop_order: u32,
    margin: Option<usize>,
) -> Result<(Model, Option<(StepSampling, crate::spec::SamplingSize)>), String> {
    use crate::spec::{Multiplicity, SamplingSize};
    let spec = Model::builtin_spec(name).map_err(|e| format!("{name:?}: {e}"))?;
    if !matches!(spec.generations, Multiplicity::Symbol(_)) {
        if let Some(k) = margin {
            return Err(format!(
                "a sampling margin ({k}) for {name}, a model with a numeric multiplicity (refused)"
            ));
        }
        return Model::new(spec).map(|m| (m, None)).map_err(|e| format!("{name:?}: {e}"));
    }
    let probe = Model::sampled(spec.clone(), SamplingSize { minimum: 2, margin: 0 })
        .map_err(|e| format!("{name:?}: {e}"))?;
    let step = step_sampling_minimum(&probe, loop_order)
        .map_err(|e| format!("the sampling minimum of {name} at order {loop_order}: {e}"))?;
    let size = SamplingSize { minimum: step.minimum, margin: margin.unwrap_or(0) };
    let model = Model::sampled(spec, size).map_err(|e| format!("{name:?}: {e}"))?;
    Ok((model, Some((step, size))))
}

/// The record of how a symbolic model was sampled for an order step ([`step_model`]), as every writer states it
/// (`feynkit-bases write --order L`'s manifest `sampling`, the step report's header `port_sampling`): loop order,
/// minimum, margin, size, the minimum per ghost number with its class count, and the derivation.
pub fn sampling_record(step: &StepSampling, size: &crate::spec::SamplingSize) -> serde_json::Value {
    serde_json::json!({
        "loop_order": step.loop_order, "minimum": step.minimum, "margin": size.margin, "size": size.size(),
        "per_ghost": step.per_ghost.iter().map(|g| serde_json::json!({"ghost_number": g.ghost_number,
            "classes": g.classes, "minimum": g.minimum})).collect::<Vec<_>>(),
        "derived_by": "classes::step_sampling_minimum",
    })
}

// ------------------------------------------------------------------------------------------------------ candidates

/// The CANDIDATE leg classes of ghost number `ghost_number`: every multiset of [`external_fields`] with
/// that ghost number and `sum dim <= D_g`, in canonical field order, with its dimension: exactly the
/// multisets [`leg_classes`] and [`all_order_classes`] iterate before their counts decide (the port's
/// joint count, its U(1) and flavour rules). A candidate that neither keeps is DROPPED
/// (`crate::class_proofs`).
///
/// # Errors
///
/// As [`dimension_bound`], unknown fields.
pub fn candidate_classes(
    model: &Model,
    ghost_number: i32,
) -> Result<Vec<(Vec<String>, Q)>, ClassError> {
    let bound = dimension_bound(model, ghost_number)?;
    let mut names = external_fields(model);
    names.sort_by_key(|n| order_of(model, n));
    let mut out = Vec::new();
    for legs in multisets(model, &names, bound)? {
        let mut ghost = 0;
        let mut dimension = Q::int(0);
        for n in &legs {
            let fi = info(model, n)?;
            ghost += fi.ghost_number;
            dimension = dimension + Q::from_rational(&fi.dimension);
        }
        if ghost == ghost_number {
            out.push((canonical(model, &legs), dimension));
        }
    }
    Ok(out)
}

/// Per factor of the model's group (in its order): the dimension of the space of invariant tensors on the
/// legs `fields` ([`invariant_trace`] with every leg at cycle length 1: each slot of the factor one
/// representation; a U(1) leg its charge, the count 1 when the charges sum to zero, else 0).
///
/// # Errors
///
/// Unknown fields.
pub fn invariant_counts(model: &Model, fields: &[String]) -> Result<Vec<(String, i128)>, ClassError> {
    let mut out = Vec::new();
    for f in model.group().factors() {
        let mut cycles: Vec<(Rep, i64)> = Vec::new();
        for n in fields {
            let fi = info(model, n)?;
            if f.is_abelian() {
                cycles.push((Rep::Charge(fi.charge(f.name())), 1));
                continue;
            }
            for slot in &fi.slots {
                if slot.factor.as_deref() == Some(f.name())
                    && matches!(slot.space, Space::Adjoint { .. } | Space::Fundamental { .. })
                    && let Some(rep) = &slot.rep
                {
                    cycles.push((rep.clone(), 1));
                }
            }
        }
        out.push((f.name().to_owned(), invariant_trace(f, &cycles)));
    }
    Ok(out)
}
