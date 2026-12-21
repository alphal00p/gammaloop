//! # Exact `O(d)` projection of vacuum loop tensors
//!
//! ## What it computes
//!
//! For a vacuum integral (no external momentum in a propagator), every tensor
//! integral is a combination of metrics:
//!
//! ```text
//!   ∫ k_{o(1)}^{μ1} … k_{o(n)}^{μn} f(k_a·k_b)
//!     = Σ_{σ pairing of 1..n}  C_σ(d, s) · g^{σ}         (n even; 0 for n odd)
//! ```
//!
//! with `o(i) ∈ {1..L}` the loop momentum that carries index `i`,
//! `g^σ = Π_{(u,v)∈σ} g^{μu μv}`, and `C_σ` a linear combination of loop
//! scalar monomials `M = Π s_ab^{e_ab}` (`s_ab = k_a·k_b`) with coefficients
//! rational in `d`.
//!
//! ## The orbit-Gram system (exact)
//!
//! `G = S_{m1} × … × S_{mL}` (permutations of the indices that one loop
//! momentum carries) acts on the pairings. Its orbits correspond one to one
//! to the owner multigraphs `e_ab` (`a ≤ b`, `2 e_aa + Σ_{b≠a} e_ab = m_a`);
//! the monomial of the orbit `α` is `M_α = Π s_ab^{e_ab}`, and distinct orbits
//! have distinct monomials. The tensor is `G`-invariant, so `C_σ = X_{orb σ}`.
//! Contracting the ansatz with the representative `σ_α` of every orbit:
//!
//! ```text
//!   Σ_β H_{αβ}(d) X_β = M_α,     H_{αβ}(d) = Σ_{τ ∈ O_β} d^{cycles(σ_α ∪ τ)}
//! ```
//!
//! so `X_β = Σ_α R_{βα}(d) M_α` with `R = H⁻¹`. The size of this system is
//! the number of orbits (owner multigraphs), not the number of pairings.
//!
//! `H` is the Gram matrix of the pairings (`⟨g^σ, g^τ⟩ = d^{cycles(σ∪τ)}`)
//! restricted to the `G`-invariant subspace. The module of pairings of `2r`
//! points is multiplicity-free (`⊕_{λ⊢r} S^{2λ}`), so the Gram matrix acts on
//! each `S^{2λ}` as the scalar `z_λ(d) = Π_{(i,j)∈λ} (d + 2j − i − 1)` and
//! `R = Σ_λ E_λ / z_λ(d)` with constant matrices `E_λ`. Hence, with
//! `L(d) = lcm_λ z_λ(d) = Π_a (d − a)^{μ_a}` (roots `a = i + 1 − 2j`, all in
//! `[2 − 2r, r − 1]`), `P = R · L` is a matrix of polynomials of degree at
//! most `deg L − r`. The solver:
//!
//! 1. evaluates `H` at `K = deg L − r + 1` integer points `d > r − 1`
//!    (where every `z_λ > 0`, so `H` is invertible) and inverts it exactly
//!    (Gauss–Jordan over `Q`, `rug::Rational`);
//! 2. interpolates every `P_{βα}` (Newton, exact) and reduces `P/L` by
//!    synthetic division at the roots of `L`;
//! 3. proves the result: `Σ_β H_{αβ}(d) P_{βγ}(d) − δ_{αγ} L(d)` has degree
//!    at most `deg L` and is checked to vanish at `deg L + 1` further points,
//!    so `H · (P / L) = 1` identically in `d`. The proof does not rely on the
//!    representation theory above (which only fixes the number of points):
//!    a wrong degree bound makes the proof step fail, never a wrong table.
//!
//! The solution depends only on the multiset of counts `(m_1, …, m_L)`: the
//! core table is memoised per canonical count vector (counts sorted
//! descending), never per integral, external vectors or topology.
//!
//! ## Instances
//!
//! The indices of a loop tensor ([`LoopTensor`]) are slots or open labels
//! (an external index on a loop momentum, kept free), or contractions with
//! an external vector (`k(i)·p(j)`); closed loop scalar products
//! (`k(i)·k(j)`) are exponent shifts. Each projected term ([`FastTerm`]) is
//! `coefficient(d) · objects · Π s_ij^{e_ij}` with objects among `g(x, y)`,
//! `p(j, x)` and `p(j)·p(l)`; terms with equal objects and exponents are
//! merged (exact rational-function sums).
//!
//! ## Vakint notation
//!
//! [`reduce_vakint_monomial`] parses one vacuum tensor monomial written in
//! Vakint's index notation (`k(i, μ)`, `p(j, μ)`, `dot(k(i), k(j))`,
//! `dot(k(i), p(j))`, `dot(p(j), p(l))`, loop-independent scalar factors)
//! and returns its exact projection in the same notation, or `None` when the
//! monomial is outside this grammar (the caller then uses the general
//! reducer). It is used by [`crate::TensorReductionMethod::FastVacuum`].
//!
//! The core (everything except the Vakint-notation section) uses `rug` and
//! `std` only.

use std::collections::hash_map::Entry;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::iter;
use std::mem;
use std::sync::{Arc, LazyLock, Mutex};

use rug::{Integer, Rational};
use spenso::structure::representation::{BaseRepName, Minkowski};
use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::function;
use thiserror::Error;

use crate::symbols::S;

// ---------------------------------------------------------------------------
// Exact univariate polynomials over Q in the dimension d
// ---------------------------------------------------------------------------

/// A polynomial in `d` over `Q`, coefficients from the constant term up, no
/// trailing zero (the zero polynomial is empty).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct QPoly(pub Vec<Rational>);

impl QPoly {
    pub fn zero() -> Self {
        QPoly(Vec::new())
    }

    pub fn one() -> Self {
        QPoly(vec![Rational::from(1)])
    }

    pub fn constant(c: Rational) -> Self {
        let mut p = QPoly(vec![c]);
        p.trim();
        p
    }

    /// `d − a`.
    pub fn linear(a: i64) -> Self {
        QPoly(vec![-Rational::from(a), Rational::from(1)])
    }

    fn trim(&mut self) {
        while self.0.last().is_some_and(|c| *c == 0) {
            self.0.pop();
        }
    }

    pub fn is_zero(&self) -> bool {
        self.0.is_empty()
    }

    pub fn degree(&self) -> Option<usize> {
        self.0.len().checked_sub(1)
    }

    pub fn eval(&self, x: &Rational) -> Rational {
        let mut acc = Rational::new();
        for c in self.0.iter().rev() {
            acc *= x;
            acc += c;
        }
        acc
    }

    pub fn eval_i(&self, x: i64) -> Rational {
        self.eval(&Rational::from(x))
    }

    pub fn add(&self, other: &QPoly) -> QPoly {
        let n = self.0.len().max(other.0.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let mut c = Rational::new();
            if let Some(a) = self.0.get(i) {
                c += a;
            }
            if let Some(b) = other.0.get(i) {
                c += b;
            }
            out.push(c);
        }
        let mut p = QPoly(out);
        p.trim();
        p
    }

    pub fn mul(&self, other: &QPoly) -> QPoly {
        if self.is_zero() || other.is_zero() {
            return QPoly::zero();
        }
        let mut out = vec![Rational::new(); self.0.len() + other.0.len() - 1];
        for (i, a) in self.0.iter().enumerate() {
            if *a == 0 {
                continue;
            }
            for (j, b) in other.0.iter().enumerate() {
                out[i + j] += Rational::from(a * b);
            }
        }
        let mut p = QPoly(out);
        p.trim();
        p
    }

    /// `self += c · other`, in place.
    pub fn add_scaled_assign(&mut self, other: &QPoly, c: &Rational) {
        if self.0.len() < other.0.len() {
            self.0.resize(other.0.len(), Rational::new());
        }
        for (a, b) in self.0.iter_mut().zip(other.0.iter()) {
            *a += Rational::from(b * c);
        }
        self.trim();
    }

    pub fn scale(&self, c: &Rational) -> QPoly {
        if *c == 0 {
            return QPoly::zero();
        }
        QPoly(self.0.iter().map(|a| Rational::from(a * c)).collect())
    }

    /// Synthetic division by `d − a`: `(quotient, remainder)`.
    pub fn div_linear(&self, a: i64) -> (QPoly, Rational) {
        if self.is_zero() {
            return (QPoly::zero(), Rational::new());
        }
        let a = Rational::from(a);
        let n = self.0.len();
        let mut quotient = vec![Rational::new(); n - 1];
        let mut carry = Rational::new();
        for i in (0..n).rev() {
            let mut value = self.0[i].clone();
            value += &carry;
            if i == 0 {
                carry = value;
            } else {
                quotient[i - 1] = value.clone();
                carry = value * &a;
            }
        }
        let mut q = QPoly(quotient);
        q.trim();
        (q, carry)
    }

    /// The polynomial `self(4 − 2 x)` in the variable `x` (`d = 4 − 2 eps`).
    pub fn at_four_minus_two(&self) -> QPoly {
        let line = QPoly(vec![Rational::from(4), Rational::from(-2)]);
        let mut acc = QPoly::zero();
        for c in self.0.iter().rev() {
            acc = acc.mul(&line).add(&QPoly::constant(c.clone()));
        }
        acc
    }
}

// ---------------------------------------------------------------------------
// Rational functions with a product of linear factors as denominator
// ---------------------------------------------------------------------------

/// `num(d) / Π (d − a)^m`, the factors sorted by `a`, reduced (no factor of
/// the denominator divides the numerator). Zero: empty numerator and
/// denominator.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct RatFun {
    pub num: QPoly,
    pub den: Vec<(i64, u32)>,
}

impl RatFun {
    pub fn zero() -> Self {
        RatFun {
            num: QPoly::zero(),
            den: Vec::new(),
        }
    }

    pub fn is_zero(&self) -> bool {
        self.num.is_zero()
    }

    /// Cancels every factor `d − a` of the denominator that divides the
    /// numerator (exact: the denominator holds linear factors only).
    pub fn reduced(mut self) -> Self {
        if self.num.is_zero() {
            return RatFun::zero();
        }
        let mut den = Vec::with_capacity(self.den.len());
        for (a, mut m) in mem::take(&mut self.den) {
            while m > 0 {
                let (q, rem) = self.num.div_linear(a);
                if rem != 0 {
                    break;
                }
                self.num = q;
                m -= 1;
            }
            if m > 0 {
                den.push((a, m));
            }
        }
        self.den = den;
        self
    }

    fn times_factors(p: &QPoly, factors: &[(i64, u32)]) -> QPoly {
        let mut out = p.clone();
        for &(a, m) in factors {
            for _ in 0..m {
                out = out.mul(&QPoly::linear(a));
            }
        }
        out
    }

    /// The exact sum, reduced.
    pub fn add(&self, other: &RatFun) -> RatFun {
        if self.is_zero() {
            return other.clone();
        }
        if other.is_zero() {
            return self.clone();
        }
        let mut common: BTreeMap<i64, u32> = BTreeMap::new();
        for &(a, m) in self.den.iter().chain(other.den.iter()) {
            let e = common.entry(a).or_insert(0);
            *e = (*e).max(m);
        }
        let missing = |den: &[(i64, u32)]| -> Vec<(i64, u32)> {
            common
                .iter()
                .map(|(&a, &m)| {
                    let have = den.iter().find(|(b, _)| *b == a).map_or(0, |(_, k)| *k);
                    (a, m - have)
                })
                .filter(|(_, k)| *k > 0)
                .collect()
        };
        let num = Self::times_factors(&self.num, &missing(&self.den))
            .add(&Self::times_factors(&other.num, &missing(&other.den)));
        RatFun {
            num,
            den: common.into_iter().collect(),
        }
        .reduced()
    }

    /// The value at `x` (`None` at a pole).
    pub fn eval(&self, x: &Rational) -> Option<Rational> {
        let mut den = Rational::from(1);
        for &(a, m) in &self.den {
            let f = x - Rational::from(a);
            if f == 0 {
                return None;
            }
            for _ in 0..m {
                den *= &f;
            }
        }
        Some(self.num.eval(x) / den)
    }
}

// ---------------------------------------------------------------------------
// The universal denominator L(d) = lcm_{λ ⊢ r} z_λ(d)
// ---------------------------------------------------------------------------

/// The partitions of `r` (parts non-increasing).
pub fn partitions(r: usize) -> Vec<Vec<usize>> {
    fn rec(left: usize, max: usize, current: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if left == 0 {
            out.push(current.clone());
            return;
        }
        for part in (1..=left.min(max)).rev() {
            current.push(part);
            rec(left - part, part, current, out);
            current.pop();
        }
    }
    let mut out = Vec::new();
    rec(r, r, &mut Vec::new(), &mut out);
    out
}

/// The factors `(a, μ_a)` of `L(d) = lcm_λ Π_{(i,j)∈λ} (d − (i + 1 − 2j))`
/// (rows `i`, columns `j`, both from 1), sorted by `a`.
pub fn universal_denominator(r: usize) -> Vec<(i64, u32)> {
    let mut mult: BTreeMap<i64, u32> = BTreeMap::new();
    for lambda in partitions(r) {
        let mut here: BTreeMap<i64, u32> = BTreeMap::new();
        for (i0, &row) in lambda.iter().enumerate() {
            for j0 in 0..row {
                let (i, j) = (i0 as i64 + 1, j0 as i64 + 1);
                *here.entry(i + 1 - 2 * j).or_insert(0) += 1;
            }
        }
        for (a, m) in here {
            let e = mult.entry(a).or_insert(0);
            *e = (*e).max(m);
        }
    }
    mult.into_iter().collect()
}

fn factors_value(factors: &[(i64, u32)], x: i64) -> Rational {
    let mut v = Integer::from(1);
    for &(a, m) in factors {
        for _ in 0..m {
            v *= x - a;
        }
    }
    Rational::from(v)
}

// ---------------------------------------------------------------------------
// Pairings, orbits, cycles
// ---------------------------------------------------------------------------

/// All perfect matchings of `0..n` (`n` even) as partner arrays.
pub fn pairings(n: usize) -> Vec<Vec<u8>> {
    fn rec(partner: &mut Vec<u8>, out: &mut Vec<Vec<u8>>) {
        let Some(u) = partner.iter().position(|&p| p == u8::MAX) else {
            out.push(partner.clone());
            return;
        };
        for v in u + 1..partner.len() {
            if partner[v] == u8::MAX {
                partner[u] = v as u8;
                partner[v] = u as u8;
                rec(partner, out);
                partner[u] = u8::MAX;
                partner[v] = u8::MAX;
            }
        }
    }
    assert!(
        n.is_multiple_of(2) && n < 64,
        "pairings of an odd or too large set"
    );
    let mut out = Vec::new();
    rec(&mut vec![u8::MAX; n], &mut out);
    out
}

/// Whether `partner` is a perfect matching of `0..partner.len()`: a
/// fixed-point-free involution.
fn is_perfect_matching(partner: &[u8]) -> bool {
    partner.iter().enumerate().all(|(u, &v)| {
        let v = usize::from(v);
        v != u && partner.get(v).is_some_and(|&w| usize::from(w) == u)
    })
}

/// The number of closed index loops of `σ ∪ τ` (`⟨g^σ, g^τ⟩ = d^cycles`).
///
/// `None` unless `σ` and `τ` are perfect matchings of the same set of at
/// most 64 points (partner arrays as [`pairings`] writes them).
pub fn cycles(sigma: &[u8], tau: &[u8]) -> Option<u32> {
    let n = sigma.len();
    if tau.len() != n || n > 64 || !is_perfect_matching(sigma) || !is_perfect_matching(tau) {
        return None;
    }
    let mut seen = [false; 64];
    let mut count = 0;
    for start in 0..n {
        if seen[start] {
            continue;
        }
        count += 1;
        let mut x = start;
        loop {
            seen[x] = true;
            let y = sigma[x] as usize;
            seen[y] = true;
            x = tau[y] as usize;
            if x == start {
                break;
            }
        }
    }
    Some(count)
}

/// One orbit: its owner multigraph `((a, b), e_ab)` (`a ≤ b`, `e > 0`, the
/// loop scalar monomial `Π s_ab^e`), its size and a representative.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Orbit {
    pub edges: Vec<((u8, u8), u32)>,
    pub size: usize,
    pub representative: usize,
}

/// The exact projection of one count vector `(m_1, …, m_L)`: the positions
/// `0..n` grouped by owner (`owner[p]`), every pairing with its orbit, and
/// per orbit `β` the row `X_β = Σ_α R_{βα} M_α` (nonzero entries).
#[derive(Debug)]
pub struct CoreTable {
    pub counts: Vec<u32>,
    pub owner: Vec<u8>,
    pub pairings: Vec<Vec<u8>>,
    pub orbit_of: Vec<u32>,
    pub orbits: Vec<Orbit>,
    pub rows: Vec<Vec<(usize, RatFun)>>,
    /// The same rows before reduction: `P_{βα}(d)` (nonzero entries) over
    /// the common denominator [`CoreTable::denominator`] `L(d)`.
    pub numerators: Vec<Vec<(usize, QPoly)>>,
    /// The factors `(a, μ_a)` of `L(d)` (see [`universal_denominator`]).
    pub denominator: Vec<(i64, u32)>,
    /// The number of interpolation points used (diagnostics).
    pub points: usize,
}

fn orbit_key(owner: &[u8], partner: &[u8], loops: usize) -> Vec<u32> {
    let mut e = vec![0u32; loops * loops];
    for u in 0..partner.len() {
        let v = partner[u] as usize;
        if u < v {
            let (a, b) = (owner[u].min(owner[v]), owner[u].max(owner[v]));
            e[a as usize * loops + b as usize] += 1;
        }
    }
    e
}

/// Exact inverse over `Q` (Gauss–Jordan); `None` when singular.
fn inverse(mut m: Vec<Vec<Rational>>) -> Option<Vec<Vec<Rational>>> {
    let n = m.len();
    let mut inv: Vec<Vec<Rational>> = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| Rational::from(if i == j { 1 } else { 0 }))
                .collect()
        })
        .collect();
    for col in 0..n {
        let pivot = (col..n).find(|&r| m[r][col] != 0)?;
        m.swap(col, pivot);
        inv.swap(col, pivot);
        let p = m[col][col].clone().recip();
        for j in 0..n {
            m[col][j] *= &p;
            inv[col][j] *= &p;
        }
        for r in 0..n {
            if r == col || m[r][col] == 0 {
                continue;
            }
            let f = m[r][col].clone();
            for j in 0..n {
                let a = Rational::from(&f * &m[col][j]);
                m[r][j] -= a;
                let b = Rational::from(&f * &inv[col][j]);
                inv[r][j] -= b;
            }
        }
    }
    Some(inv)
}

/// Newton interpolation through `(x_k, y_k)`: the polynomial of degree
/// below the number of points.
fn interpolate(x: &[i64], y: &[Rational]) -> QPoly {
    let k = x.len();
    let mut c: Vec<Rational> = y.to_vec();
    for j in 1..k {
        for i in (j..k).rev() {
            let num = Rational::from(&c[i] - &c[i - 1]);
            c[i] = num / Rational::from(x[i] - x[i - j]);
        }
    }
    let mut p = QPoly::zero();
    for i in (0..k).rev() {
        p = p
            .mul(&QPoly::linear(x[i]))
            .add(&QPoly::constant(c[i].clone()));
    }
    p
}

/// Errors of the core.
///
/// [`CoreError::TooLarge`], [`CoreError::TooManyOrbits`] and
/// [`CoreError::ShiftOverflow`] are domain declines
/// ([`CoreError::is_decline`]): the instance is valid but outside what the
/// projector handles, and the caller uses the general reducer. Every other
/// error is an internal failure that callers propagate.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum CoreError {
    #[error("tensor rank {0} exceeds the fast vacuum projector limit {limit}", limit = MAX_RANK)]
    TooLarge(usize),
    #[error("orbit-Gram system exceeds the fast vacuum projector limit of {limit} orbits")]
    TooManyOrbits { limit: usize },
    #[error("loop scalar-product exponent overflows i64")]
    ShiftOverflow,
    #[error("{0} loop momenta exceed the fast vacuum projector limit {limit}", limit = u8::MAX)]
    TooManyLoops(usize),
    #[error("orbit-Gram matrix is singular at the interpolation point d = {0}")]
    Singular(i64),
    #[error("orbit-Gram inverse failed its exactness proof")]
    ProofFailed,
    #[error("fast vacuum core-table memo lock is poisoned")]
    LockPoisoned,
}

impl CoreError {
    /// Whether the error declines an instance outside the projector's domain
    /// (the general reducer applies) rather than reporting an internal
    /// failure.
    pub fn is_decline(&self) -> bool {
        matches!(
            self,
            Self::TooLarge(_) | Self::TooManyOrbits { .. } | Self::ShiftOverflow
        )
    }
}

/// The largest total rank handled (larger ranks return [`CoreError::TooLarge`]).
pub const MAX_RANK: usize = 12;

/// The largest orbit-Gram system solved (count vectors with more orbits return
/// [`CoreError::TooManyOrbits`]).
///
/// The solver inverts dense `orbits × orbits` matrices exactly, and the number
/// of orbits grows from 1 for one loop momentum to 10395 for twelve distinct
/// ones. Every count vector on at most five loop momenta (at most 128 orbits)
/// or of rank at most 8 (at most 105) is within the limit.
pub const MAX_ORBITS: usize = 256;

/// Solves one count vector exactly (see the module documentation).
#[allow(clippy::needless_range_loop)]
pub fn solve(counts: &[u32]) -> Result<CoreTable, CoreError> {
    // Loops are numbered by `u8` in owners and orbit edges.
    if counts.len() > usize::from(u8::MAX) {
        return Err(CoreError::TooManyLoops(counts.len()));
    }
    let n: usize = counts.iter().map(|&m| m as usize).sum();
    if n > MAX_RANK {
        return Err(CoreError::TooLarge(n));
    }
    let loops = counts.len().max(1);
    let owner: Vec<u8> = counts
        .iter()
        .enumerate()
        .flat_map(|(a, &m)| iter::repeat_n(a as u8, m as usize))
        .collect();
    if n % 2 == 1 {
        return Ok(CoreTable {
            counts: counts.to_vec(),
            owner,
            pairings: Vec::new(),
            orbit_of: Vec::new(),
            orbits: Vec::new(),
            rows: Vec::new(),
            numerators: Vec::new(),
            denominator: Vec::new(),
            points: 0,
        });
    }
    let r = n / 2;
    let all = pairings(n);
    let mut index: HashMap<Vec<u32>, usize> = HashMap::new();
    let mut orbits: Vec<Orbit> = Vec::new();
    let mut orbit_of = Vec::with_capacity(all.len());
    for (p, partner) in all.iter().enumerate() {
        let key = orbit_key(&owner, partner, loops);
        let o = match index.entry(key) {
            Entry::Occupied(known) => *known.get(),
            Entry::Vacant(new) => {
                // Refused before the dense system is allocated.
                if orbits.len() >= MAX_ORBITS {
                    return Err(CoreError::TooManyOrbits { limit: MAX_ORBITS });
                }
                let mut edges = Vec::new();
                for a in 0..loops {
                    for b in a..loops {
                        let e = new.key()[a * loops + b];
                        if e > 0 {
                            edges.push(((a as u8, b as u8), e));
                        }
                    }
                }
                orbits.push(Orbit {
                    edges,
                    size: 0,
                    representative: p,
                });
                *new.insert(orbits.len() - 1)
            }
        };
        orbits[o].size += 1;
        orbit_of.push(o as u32);
    }
    let size = orbits.len();
    // cycle counts: cnt[α][β][c] = #{τ ∈ O_β : cycles(σ_α ∪ τ) = c}
    let mut cnt = vec![vec![vec![0u64; r + 1]; size]; size];
    for (alpha, orbit) in orbits.iter().enumerate() {
        let rep = &all[orbit.representative];
        for (t, tau) in all.iter().enumerate() {
            let c = cycles(rep, tau).expect("pairings() yields perfect matchings of equal size");
            cnt[alpha][orbit_of[t] as usize][c as usize] += 1;
        }
    }
    let h_at = |d: i64| -> Vec<Vec<Rational>> {
        cnt.iter()
            .map(|row| {
                row.iter()
                    .map(|c| {
                        let mut v = Integer::new();
                        for k in (0..=r).rev() {
                            v *= d;
                            v += c[k];
                        }
                        Rational::from(v)
                    })
                    .collect()
            })
            .collect()
    };
    let den = universal_denominator(r);
    let deg_l: usize = den.iter().map(|&(_, m)| m as usize).sum();
    let points = deg_l + 1 - r;
    let start = r as i64 + 1;
    let xs: Vec<i64> = (0..points as i64).map(|k| start + k).collect();
    // samples[β][α][k] = (H(x_k)^{-1})_{βα} · L(x_k)
    let mut samples = vec![vec![Vec::with_capacity(points); size]; size];
    for &x in &xs {
        let inv = inverse(h_at(x)).ok_or(CoreError::Singular(x))?;
        let l = factors_value(&den, x);
        for (beta, row) in inv.into_iter().enumerate() {
            for (alpha, v) in row.into_iter().enumerate() {
                samples[beta][alpha].push(v * &l);
            }
        }
    }
    let numerators: Vec<Vec<QPoly>> = samples
        .iter()
        .map(|row| row.iter().map(|ys| interpolate(&xs, ys)).collect())
        .collect();
    // proof: Σ_β H_{αβ}(x) P_{βγ}(x) = δ_{αγ} L(x) at deg L + 1 new points
    for k in 0..=deg_l as i64 {
        let x = start + points as i64 + k;
        let h = h_at(x);
        let l = factors_value(&den, x);
        let p: Vec<Vec<Rational>> = numerators
            .iter()
            .map(|row| row.iter().map(|q| q.eval_i(x)).collect())
            .collect();
        for alpha in 0..size {
            for gamma in 0..size {
                let mut s = Rational::new();
                for beta in 0..size {
                    s += Rational::from(&h[alpha][beta] * &p[beta][gamma]);
                }
                let expected = if alpha == gamma {
                    l.clone()
                } else {
                    Rational::new()
                };
                if s != expected {
                    return Err(CoreError::ProofFailed);
                }
            }
        }
    }
    let numerators: Vec<Vec<(usize, QPoly)>> = numerators
        .into_iter()
        .map(|row| {
            row.into_iter()
                .enumerate()
                .filter(|(_, num)| !num.is_zero())
                .collect()
        })
        .collect();
    let rows: Vec<Vec<(usize, RatFun)>> = numerators
        .iter()
        .map(|row| {
            row.iter()
                .map(|(alpha, num)| {
                    (
                        *alpha,
                        RatFun {
                            num: num.clone(),
                            den: den.clone(),
                        }
                        .reduced(),
                    )
                })
                .collect()
        })
        .collect();
    Ok(CoreTable {
        counts: counts.to_vec(),
        owner,
        pairings: all,
        orbit_of,
        orbits,
        rows,
        numerators,
        denominator: den,
        points,
    })
}

/// The process-wide memo of core tables, keyed by the canonical count
/// vector (sorted descending): a handful of entries per run.
static CORE: LazyLock<Mutex<HashMap<Vec<u32>, Arc<CoreTable>>>> =
    LazyLock::new(|| Mutex::new(HashMap::new()));

/// The core table of a canonical count vector, from the memo.
pub fn core(counts: &[u32]) -> Result<Arc<CoreTable>, CoreError> {
    if let Some(found) = CORE
        .lock()
        .map_err(|_| CoreError::LockPoisoned)?
        .get(counts)
    {
        return Ok(found.clone());
    }
    // solved outside the lock (two threads may solve the same shape once
    // each; the results are equal)
    let solved = Arc::new(solve(counts)?);
    Ok(CORE
        .lock()
        .map_err(|_| CoreError::LockPoisoned)?
        .entry(counts.to_vec())
        .or_insert(solved)
        .clone())
}

// ---------------------------------------------------------------------------
// Instances: slots, open labels, external vectors, shifts
// ---------------------------------------------------------------------------

/// One index of the loop tensor: a slot `s_i`, an open label (by its number
/// in the instance's list), or a contraction with an external vector.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Index {
    Slot(u32),
    Open(u32),
    Vector(u32),
}

/// An object of a table term.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Obj {
    /// `g(x, y)`, `x ≤ y`, both slots or open labels.
    Metric(Index, Index),
    /// `p_j(x)`, `x` a slot or an open label.
    Component(u32, Index),
    /// `p_j · p_l`, `j ≤ l`.
    Dot(u32, u32),
}

fn pair_object(x: Index, y: Index) -> Obj {
    match (x, y) {
        (Index::Vector(a), Index::Vector(b)) => Obj::Dot(a.min(b), a.max(b)),
        (Index::Vector(a), other) | (other, Index::Vector(a)) => Obj::Component(a, other),
        (a, b) => Obj::Metric(a.min(b), a.max(b)),
    }
}

/// A loop tensor: its indices (loop number from 1, index) and its closed
/// loop scalar products `((i, j), power)`. [`project`] reads `(i, j)` and
/// `(j, i)` as the same product.
#[derive(Clone, Debug, Default, PartialEq, Eq, Hash)]
pub struct LoopTensor {
    pub factors: Vec<(i64, Index)>,
    pub shifts: BTreeMap<(i64, i64), i64>,
}

/// One term of the projected table.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FastTerm {
    /// the loop scalar monomial, as `loop_scalar_exponents` writes it
    /// (sorted, `i ≤ j`, loops from 1)
    pub exponents: Vec<((i64, i64), i64)>,
    /// sorted
    pub objects: Vec<Obj>,
    pub coefficient: RatFun,
}

/// Adds `power` to the exponent of `k_i · k_j` under its canonical key
/// `(min, max)`, refusing `i64` overflow.
fn add_canonical_shift(
    shifts: &mut BTreeMap<(i64, i64), i64>,
    i: i64,
    j: i64,
    power: i64,
) -> Result<(), CoreError> {
    let entry = shifts.entry((i.min(j), i.max(j))).or_insert(0);
    *entry = entry.checked_add(power).ok_or(CoreError::ShiftOverflow)?;
    Ok(())
}

/// The exact projection of `tensor` (empty: zero). Terms sorted by
/// (exponents, objects).
pub fn project(tensor: &LoopTensor) -> Result<Vec<FastTerm>, CoreError> {
    if tensor.factors.len() % 2 == 1 {
        return Ok(Vec::new());
    }
    // the shifts with keys `(i, j)`, `i ≤ j` (checked addition)
    let mut shifts: BTreeMap<(i64, i64), i64> = BTreeMap::new();
    for (&(i, j), &k) in &tensor.shifts {
        add_canonical_shift(&mut shifts, i, j, k)?;
    }
    if tensor.factors.is_empty() {
        // rank 0: the monomial itself
        return Ok(vec![FastTerm {
            exponents: shifts.into_iter().filter(|(_, k)| *k != 0).collect(),
            objects: Vec::new(),
            coefficient: RatFun {
                num: QPoly::one(),
                den: Vec::new(),
            },
        }]);
    }
    // canonical loops: by count descending, then loop number
    let mut count: BTreeMap<i64, u32> = BTreeMap::new();
    for &(l, _) in &tensor.factors {
        *count.entry(l).or_insert(0) += 1;
    }
    let mut loops: Vec<(i64, u32)> = count.into_iter().collect();
    loops.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    let counts: Vec<u32> = loops.iter().map(|&(_, m)| m).collect();
    let actual: Vec<i64> = loops.iter().map(|&(l, _)| l).collect();
    // canonical position -> index of the instance
    let mut positions: Vec<Index> = Vec::with_capacity(tensor.factors.len());
    for &l in &actual {
        for &(m, x) in &tensor.factors {
            if m == l {
                positions.push(x);
            }
        }
    }
    let table = core(&counts)?;
    // per orbit α: the exponents of M_α in actual loops, plus the shifts (checked addition)
    let mut monomials: Vec<Vec<((i64, i64), i64)>> = Vec::with_capacity(table.orbits.len());
    for orbit in &table.orbits {
        let mut e = shifts.clone();
        for &((a, b), k) in &orbit.edges {
            add_canonical_shift(&mut e, actual[a as usize], actual[b as usize], i64::from(k))?;
        }
        monomials.push(e.into_iter().filter(|(_, k)| *k != 0).collect());
    }
    let mut object_ids: HashMap<Vec<Obj>, usize> = HashMap::new();
    let mut object_list: Vec<Vec<Obj>> = Vec::new();
    // (orbit β, objects) -> number of pairings of β writing these objects
    let mut multiplicity: HashMap<(usize, usize), u64> = HashMap::new();
    // with pairwise distinct slots and open labels (no external vector, no
    // repeated index) every pairing writes distinct objects: no merge
    let distinct = positions.iter().collect::<BTreeSet<_>>().len() == positions.len();
    if distinct && positions.iter().all(|x| !matches!(x, Index::Vector(_))) {
        let mut out = Vec::with_capacity(table.pairings.len() * 2);
        for (p, partner) in table.pairings.iter().enumerate() {
            let mut objects: Vec<Obj> = (0..partner.len())
                .filter(|&u| u < partner[u] as usize)
                .map(|u| pair_object(positions[u], positions[partner[u] as usize]))
                .collect();
            objects.sort();
            for (alpha, f) in &table.rows[table.orbit_of[p] as usize] {
                out.push(FastTerm {
                    exponents: monomials[*alpha].clone(),
                    objects: objects.clone(),
                    coefficient: f.clone(),
                });
            }
        }
        out.sort_by(|a, b| (&a.exponents, &a.objects).cmp(&(&b.exponents, &b.objects)));
        return Ok(out);
    }
    for (p, partner) in table.pairings.iter().enumerate() {
        let mut objects: Vec<Obj> = (0..partner.len())
            .filter(|&u| u < partner[u] as usize)
            .map(|u| pair_object(positions[u], positions[partner[u] as usize]))
            .collect();
        objects.sort();
        let next = object_list.len();
        let oid = *object_ids.entry(objects.clone()).or_insert(next);
        if oid == next {
            object_list.push(objects);
        }
        *multiplicity
            .entry((table.orbit_of[p] as usize, oid))
            .or_insert(0) += 1;
    }
    // Σ_β multiplicity · P_{βα} over the common denominator L, reduced once
    let mut sums: HashMap<(usize, usize), QPoly> = HashMap::new();
    for (&(beta, oid), &count) in &multiplicity {
        let count = Rational::from(count);
        for (alpha, num) in &table.numerators[beta] {
            sums.entry((*alpha, oid))
                .or_insert_with(QPoly::zero)
                .add_scaled_assign(num, &count);
        }
    }
    let mut out: Vec<FastTerm> = sums
        .into_iter()
        .filter(|(_, num)| !num.is_zero())
        .map(|((alpha, oid), num)| FastTerm {
            exponents: monomials[alpha].clone(),
            objects: object_list[oid].clone(),
            coefficient: RatFun {
                num,
                den: table.denominator.clone(),
            }
            .reduced(),
        })
        .collect();
    // equal exponents from different orbits (possible only through shifts
    // that coincide: never, the orbit monomials are distinct) are merged
    out.sort_by(|a, b| (&a.exponents, &a.objects).cmp(&(&b.exponents, &b.objects)));
    let mut merged: Vec<FastTerm> = Vec::with_capacity(out.len());
    for t in out {
        if let Some(last) = merged.last_mut()
            && last.exponents == t.exponents
            && last.objects == t.objects
        {
            last.coefficient = last.coefficient.add(&t.coefficient);
            continue;
        }
        merged.push(t);
    }
    merged.retain(|t| !t.coefficient.is_zero());
    Ok(merged)
}

// ---------------------------------------------------------------------------
// Vakint notation
// ---------------------------------------------------------------------------

/// A vacuum tensor monomial written in Vakint's index notation, in instance
/// form (see [`parse_vakint_monomial`]).
#[derive(Clone, Debug)]
pub struct VakintMonomial {
    /// The loop tensor: open labels as [`Index::Open`], contractions with
    /// external vectors as [`Index::Vector`].
    pub tensor: LoopTensor,
    /// The open labels, by their number in [`Index::Open`].
    pub open: Vec<Atom>,
    /// The external vector ids (`j` of `p(j)`), by their number in
    /// [`Index::Vector`].
    pub vectors: Vec<Atom>,
    /// The loop-independent factors, carried through unchanged.
    pub spectator: Atom,
}

/// One end of a Lorentz label: a loop momentum `k(i, ·)` or an external
/// vector `p(j, ·)` (by its id `j`).
#[derive(Clone, Debug)]
enum End {
    Loop(i64),
    Vector(Atom),
}

fn small_int(view: AtomView<'_>) -> Option<i64> {
    i64::try_from(view).ok()
}

/// `k(i)` -> `i`.
fn loop_vector(view: AtomView<'_>) -> Option<i64> {
    match view {
        AtomView::Fun(f) if f.get_symbol() == S.k && f.get_nargs() == 1 => small_int(f.get(0)),
        _ => None,
    }
}

/// `p(j)` -> `j`.
fn external_vector(view: AtomView<'_>) -> Option<Atom> {
    match view {
        AtomView::Fun(f) if f.get_symbol() == S.p && f.get_nargs() == 1 => {
            Some(f.get(0).to_owned())
        }
        _ => None,
    }
}

/// Whether `view` holds anything with a Lorentz index or a loop momentum
/// (such a factor is never treated as a loop-independent spectator).
fn has_lorentz(view: AtomView<'_>) -> bool {
    [
        S.k,
        S.p,
        S.g,
        S.dot,
        S.dot_dummy_ind,
        Minkowski::selfless_symbol(),
    ]
    .into_iter()
    .any(|symbol| view.contains_symbol(symbol))
}

fn add_shift(tensor: &mut LoopTensor, i: i64, j: i64, power: i64) -> Option<()> {
    add_canonical_shift(&mut tensor.shifts, i, j, power).ok()
}

fn vector_number(vectors: &mut Vec<Atom>, id: &Atom) -> u32 {
    match vectors.iter().position(|v| v == id) {
        Some(n) => n as u32,
        None => {
            vectors.push(id.clone());
            vectors.len() as u32 - 1
        }
    }
}

/// Parses one vacuum tensor monomial in Vakint's index notation:
///
/// * `k(i, μ)` and `p(j, μ)` with a bare label `μ` (powers 1 or 2, a power 2
///   being the self-contraction of its label); a label met twice is
///   contracted (`k(i)·k(l)`, `k(i)·p(j)` or `p(j)·p(l)`), a label met once
///   on a loop momentum is an open index, on an external vector a spectator;
/// * `dot(k(i), k(l))^n`, `dot(k(i), p(j))^n` (`n > 0`) and
///   `dot(p(j), p(l))^n`;
/// * any factor without loop momenta, vectors, metrics or Lorentz
///   representations (a spectator).
///
/// Returns `None` outside this grammar (an explicit metric, a label met more
/// than twice, a represented Minkowski slot, a power of a product, a
/// non-integer or negative power of a loop dot product, a rank above
/// [`MAX_RANK`], an exponent overflow). The rank bound is checked before any
/// power is expanded.
pub fn parse_vakint_monomial(monomial: AtomView<'_>) -> Option<VakintMonomial> {
    let factors: Vec<AtomView<'_>> = match monomial {
        AtomView::Mul(m) => m.iter().collect(),
        other => vec![other],
    };
    let mut tensor = LoopTensor::default();
    let mut vectors: Vec<Atom> = Vec::new();
    let mut ends: Vec<(Atom, End)> = Vec::new();
    let mut spectator = Atom::num(1);
    for factor in factors {
        let (base, power) = match factor {
            AtomView::Pow(p) => {
                let (b, e) = p.get_base_exp();
                (b, small_int(e))
            }
            other => (other, Some(1)),
        };
        let AtomView::Fun(f) = base else {
            if has_lorentz(factor) {
                return None;
            }
            spectator *= factor.to_owned();
            continue;
        };
        let symbol = f.get_symbol();
        if symbol == S.dot && f.get_nargs() == 2 {
            let (a, b) = (f.get(0), f.get(1));
            match (loop_vector(a), loop_vector(b)) {
                (Some(i), Some(j)) => {
                    let power = power.filter(|&e| e > 0)?;
                    add_shift(&mut tensor, i, j, power)?;
                }
                (Some(i), None) | (None, Some(i)) => {
                    let power = power.filter(|&e| e > 0)?;
                    let id = external_vector(if loop_vector(a).is_some() { b } else { a })?;
                    let copies = usize::try_from(power).ok()?;
                    if tensor.factors.len().checked_add(copies)? > MAX_RANK {
                        return None;
                    }
                    let v = vector_number(&mut vectors, &id);
                    for _ in 0..copies {
                        tensor.factors.push((i, Index::Vector(v)));
                    }
                }
                (None, None) => {
                    if external_vector(a).is_none() || external_vector(b).is_none() {
                        return None;
                    }
                    spectator *= factor.to_owned();
                }
            }
        } else if (symbol == S.k || symbol == S.p) && f.get_nargs() == 2 {
            let copies = match power {
                Some(1) => 1,
                Some(2) => 2,
                _ => return None,
            };
            let label = f.get(1);
            // a bare label (a number, a symbol, `dot_dummy_ind(n)`), never a
            // represented slot or a vector
            if [S.k, S.p, S.g, S.dot, Minkowski::selfless_symbol()]
                .into_iter()
                .any(|s| label.contains_symbol(s))
            {
                return None;
            }
            let end = if symbol == S.k {
                End::Loop(small_int(f.get(0))?)
            } else {
                End::Vector(f.get(0).to_owned())
            };
            for _ in 0..copies {
                ends.push((label.to_owned(), end.clone()));
            }
        } else if has_lorentz(factor) {
            return None;
        } else {
            spectator *= factor.to_owned();
        }
    }
    let mut open: Vec<Atom> = Vec::new();
    let mut done = vec![false; ends.len()];
    for i in 0..ends.len() {
        if done[i] {
            continue;
        }
        done[i] = true;
        let partners: Vec<usize> = (i + 1..ends.len())
            .filter(|&j| !done[j] && ends[j].0 == ends[i].0)
            .collect();
        let label = &ends[i].0;
        match partners.as_slice() {
            [] => match &ends[i].1 {
                End::Loop(l) => {
                    open.push(label.clone());
                    tensor
                        .factors
                        .push((*l, Index::Open(open.len() as u32 - 1)));
                }
                End::Vector(v) => {
                    spectator *= function!(S.p, v, label);
                }
            },
            [j] => {
                done[*j] = true;
                match (&ends[i].1, &ends[*j].1) {
                    (End::Loop(a), End::Loop(b)) => add_shift(&mut tensor, *a, *b, 1)?,
                    (End::Loop(l), End::Vector(v)) | (End::Vector(v), End::Loop(l)) => {
                        let n = vector_number(&mut vectors, v);
                        tensor.factors.push((*l, Index::Vector(n)));
                    }
                    (End::Vector(v), End::Vector(w)) => {
                        // a closed external contraction, in dot notation
                        // like every other scalar product of the output
                        spectator *= function!(S.dot, function!(S.p, v), function!(S.p, w));
                    }
                }
            }
            _ => return None,
        }
        if tensor.factors.len() > MAX_RANK {
            return None;
        }
    }
    Some(VakintMonomial {
        tensor,
        open,
        vectors,
        spectator,
    })
}

fn rational_atom(c: &Rational) -> Atom {
    Atom::num(c.clone())
}

/// `num(D) / Π (D − a)^m` with `D` the given dimension (`4 − 2ε` in Vakint).
pub fn coefficient_atom(f: &RatFun, dimension: &Atom) -> Atom {
    let mut terms = Vec::with_capacity(f.num.0.len());
    for (k, c) in f.num.0.iter().enumerate() {
        if *c == 0 {
            continue;
        }
        let c = rational_atom(c);
        terms.push(if k == 0 {
            c
        } else {
            c * dimension.pow(Atom::num(k as i64))
        });
    }
    let mut out = Atom::sum(terms);
    for &(a, m) in &f.den {
        let factor = dimension - Atom::num(a);
        out *= factor.pow(Atom::num(-(m as i64)));
    }
    out
}

fn label_atom(x: Index, open: &[Atom]) -> Atom {
    match x {
        Index::Open(o) => open[o as usize].clone(),
        Index::Slot(_) | Index::Vector(_) => {
            unreachable!("a Vakint monomial holds only open labels and vectors")
        }
    }
}

/// Writes projected terms of `parsed` in Vakint's notation: `g(μ, ν)`,
/// `p(j, μ)`, `dot(p(j), p(l))`, `dot(k(i), k(l))^e`, the coefficient a
/// rational function of `dimension`, times the spectator.
pub fn render_vakint_terms(terms: &[FastTerm], parsed: &VakintMonomial, dimension: &Atom) -> Atom {
    if terms.is_empty() {
        return Atom::Zero;
    }
    let mut coefficients: HashMap<&RatFun, Atom> = HashMap::new();
    let mut summands = Vec::with_capacity(terms.len());
    for t in terms {
        let mut factors = Vec::with_capacity(t.objects.len() + t.exponents.len() + 1);
        factors.push(
            coefficients
                .entry(&t.coefficient)
                .or_insert_with(|| coefficient_atom(&t.coefficient, dimension))
                .clone(),
        );
        for o in &t.objects {
            factors.push(match o {
                Obj::Metric(x, y) => {
                    function!(
                        S.g,
                        label_atom(*x, &parsed.open),
                        label_atom(*y, &parsed.open)
                    )
                }
                Obj::Component(j, x) => function!(
                    S.p,
                    &parsed.vectors[*j as usize],
                    label_atom(*x, &parsed.open)
                ),
                Obj::Dot(j, l) => function!(
                    S.dot,
                    function!(S.p, &parsed.vectors[*j as usize]),
                    function!(S.p, &parsed.vectors[*l as usize])
                ),
            });
        }
        for &((i, j), e) in &t.exponents {
            factors.push(function!(S.dot, function!(S.k, i), function!(S.k, j)).pow(Atom::num(e)));
        }
        summands.push(Atom::product(factors));
    }
    &parsed.spectator * Atom::sum(summands)
}

/// The exact projection of one vacuum tensor monomial in Vakint's index
/// notation (see [`parse_vakint_monomial`] for the grammar), written in the
/// same notation with scalar products in dot notation and coefficients
/// rational in `dimension`.
///
/// `Ok(None)` when the monomial is outside the grammar or the core declines
/// it ([`CoreError::is_decline`]); the caller then uses the general reducer.
/// Internal failures of the core are errors, never a silent fallback.
///
/// The monomial must belong to a vacuum integral: no propagator may depend
/// on an external momentum.
pub fn reduce_vakint_monomial(
    monomial: AtomView<'_>,
    dimension: &Atom,
) -> Result<Option<Atom>, CoreError> {
    let Some(parsed) = parse_vakint_monomial(monomial) else {
        return Ok(None);
    };
    match project(&parsed.tensor) {
        Ok(terms) => Ok(Some(render_vakint_terms(&terms, &parsed, dimension))),
        Err(error) if error.is_decline() => Ok(None),
        Err(error) => Err(error),
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;
    use std::time::Instant;

    use super::*;
    use crate::{TensorReductionMethod, Vakint, VakintSettings, vk_parse};

    fn q(n: i64, d: i64) -> Rational {
        Rational::from((n, d))
    }

    fn poly(c: &[i64]) -> QPoly {
        let mut p = QPoly(c.iter().map(|&x| Rational::from(x)).collect());
        p.trim();
        p
    }

    fn ratfun(num: &[i64], den: &[(i64, u32)]) -> RatFun {
        RatFun {
            num: poly(num),
            den: den.to_vec(),
        }
        .reduced()
    }

    /// `1 / (d (d+2) … (d+2r−2))`.
    fn single_momentum(r: usize) -> RatFun {
        let den: Vec<(i64, u32)> = (0..r as i64).map(|j| (-2 * j, 1)).rev().collect();
        let mut den = den;
        den.sort();
        RatFun {
            num: QPoly::one(),
            den,
        }
    }

    fn double_factorial(n: usize) -> usize {
        (1..n).step_by(2).product::<usize>().max(1)
    }

    fn factorial(n: usize) -> usize {
        (1..=n).product::<usize>().max(1)
    }

    #[test]
    fn polynomial_arithmetic() {
        let p = poly(&[6, -5, 1]); // (d-2)(d-3)
        let (qt, rem) = p.div_linear(2);
        assert_eq!(rem, 0);
        assert_eq!(qt, poly(&[-3, 1]));
        assert_eq!(p.div_linear(1).1, Rational::from(2));
        let f = ratfun(&[6, -5, 1], &[(2, 1), (3, 2)]);
        assert_eq!(f, ratfun(&[1], &[(3, 1)]));
        let g = ratfun(&[1], &[(0, 1)]).add(&ratfun(&[-1], &[(-2, 1)]));
        // 1/d − 1/(d+2) = 2 / (d (d+2))
        assert_eq!(g, ratfun(&[2], &[(-2, 1), (0, 1)]));
        // P(d) = d^2 at d = 4 − 2x: 16 − 16x + 4x^2
        assert_eq!(poly(&[0, 0, 1]).at_four_minus_two(), poly(&[16, -16, 4]));
    }

    /// The root is negated as a rational: `-i64::MIN` is not an `i64`.
    #[test]
    fn linear_factor_accepts_the_smallest_root() {
        let root = i64::MIN;
        let factor = QPoly::linear(root);
        assert_eq!(factor.0, [-Rational::from(root), Rational::from(1)]);
        assert_eq!(factor.eval_i(root), 0);
    }

    #[test]
    fn universal_denominators() {
        // r = 2: lcm(d(d+2), d(d−1)) = (d+2) d (d−1)
        assert_eq!(universal_denominator(2), vec![(-2, 1), (0, 1), (1, 1)]);
        // r = 1: d
        assert_eq!(universal_denominator(1), vec![(0, 1)]);
        // every root in [2 − 2r, r − 1]
        for r in 1..=7usize {
            for (a, _) in universal_denominator(r) {
                assert!(a >= 2 - 2 * r as i64 && a < r as i64);
            }
        }
    }

    #[test]
    fn pairings_and_cycles() {
        for n in [0usize, 2, 4, 6, 8, 10, 12] {
            assert_eq!(pairings(n).len(), double_factorial(n));
        }
        let p = pairings(4);
        // ⟨g^σ, g^σ⟩ = d^2
        assert_eq!(cycles(&p[0], &p[0]), Some(2));
        // two different pairings of 4 points: one loop
        assert_eq!(cycles(&p[0], &p[1]), Some(1));
    }

    /// Malformed partner arrays are refused: never an out-of-bounds index
    /// or an endless walk.
    #[test]
    fn cycles_refuses_malformed_pairings() {
        let p = pairings(4);
        // different sizes
        assert_eq!(cycles(&p[0], &pairings(2)[0]), None);
        // out of range, fixed point, not an involution
        for malformed in [vec![1u8, 0, 3, 9], vec![0, 1, 3, 2], vec![1, 2, 3, 0]] {
            assert_eq!(cycles(&malformed, &p[0]), None, "{malformed:?}");
            assert_eq!(cycles(&p[0], &malformed), None, "{malformed:?}");
        }
        // more than 64 points
        let large: Vec<u8> = (0..66u8).map(|u| u ^ 1).collect();
        assert_eq!(cycles(&large, &large), None);
    }

    /// Loops are numbered by `u8`: more loops are refused, never truncated.
    #[test]
    fn solve_refuses_too_many_loops() {
        assert_eq!(solve(&[0; 257]).err(), Some(CoreError::TooManyLoops(257)));
        assert!(!CoreError::TooManyLoops(257).is_decline());
        assert!(solve(&[0; 255]).is_ok());
    }

    /// Too many orbits are refused while they are enumerated, before the dense
    /// system is allocated, and the Vakint boundary declines the monomial.
    #[test]
    fn solve_refuses_too_many_orbits() {
        let refused = CoreError::TooManyOrbits { limit: MAX_ORBITS };
        assert!(refused.is_decline());
        // 10395, 945 and 388 orbits
        for counts in [vec![1; 12], vec![1; 10], vec![2; 6]] {
            assert_eq!(solve(&counts).err(), Some(refused.clone()), "{counts:?}");
        }
        // 105 orbits, the most of any rank-eight count vector
        assert_eq!(solve(&[1; 8]).unwrap().orbits.len(), 105);

        Vakint::initialize_vakint_symbols();
        let monomial = Atom::product((1..=12i64).map(|i| function!(S.k, i, i)));
        assert_eq!(
            parse_vakint_monomial(monomial.as_view())
                .unwrap()
                .tensor
                .factors
                .len(),
            12
        );
        assert_eq!(
            reduce_vakint_monomial(monomial.as_view(), &vakint_dimension()),
            Ok(None)
        );
    }

    #[test]
    fn odd_rank_is_zero() {
        for counts in [
            vec![1u32],
            vec![3],
            vec![2, 1],
            vec![1, 1, 1],
            vec![5, 2],
            vec![4, 4, 3],
        ] {
            let t = solve(&counts).unwrap();
            assert!(t.rows.is_empty() && t.pairings.is_empty());
        }
        let tensor = LoopTensor {
            factors: vec![
                (1, Index::Slot(0)),
                (2, Index::Slot(1)),
                (2, Index::Slot(2)),
            ],
            shifts: BTreeMap::new(),
        };
        assert!(project(&tensor).unwrap().is_empty());
    }

    #[test]
    fn rank_two() {
        // k^μ k^ν -> g^{μν} k^2 / d
        let t = solve(&[2]).unwrap();
        assert_eq!(t.orbits.len(), 1);
        assert_eq!(t.rows[0], vec![(0, single_momentum(1))]);
        assert_eq!(t.orbits[0].edges, vec![((0, 0), 1)]);
    }

    #[test]
    fn single_momentum_ranks_four_to_twelve() {
        // k^{μ1} … k^{μ2r} -> (k^2)^r / (d (d+2) … (d+2r−2)) Σ_σ g^σ
        for r in 2..=6usize {
            let t = solve(&[2 * r as u32]).unwrap();
            assert_eq!(t.orbits.len(), 1, "rank {}", 2 * r);
            assert_eq!(t.orbits[0].size, double_factorial(2 * r));
            assert_eq!(t.rows[0], vec![(0, single_momentum(r))], "rank {}", 2 * r);
        }
    }

    /// k1^μ k1^ν k2^ρ k2^σ, D = d (d−1) (d+2):
    /// g^{μν} g^{ρσ}: [(d+1) k1² k2² − 2 (k1·k2)²] / D,
    /// the two other pairings: [d (k1·k2)² − k1² k2²] / D.
    #[test]
    fn rank_four_two_momenta() {
        let t = solve(&[2, 2]).unwrap();
        assert_eq!(t.orbits.len(), 2);
        let disconnected = t
            .orbits
            .iter()
            .position(|o| o.edges == vec![((0, 0), 1), ((1, 1), 1)])
            .unwrap();
        let connected = t
            .orbits
            .iter()
            .position(|o| o.edges == vec![((0, 1), 2)])
            .unwrap();
        assert_eq!(t.orbits[disconnected].size, 1);
        assert_eq!(t.orbits[connected].size, 2);
        let den = [(-2, 1), (0, 1), (1, 1)];
        let entry = |beta: usize, alpha: usize| -> RatFun {
            t.rows[beta]
                .iter()
                .find(|(a, _)| *a == alpha)
                .map_or(RatFun::zero(), |(_, f)| f.clone())
        };
        assert_eq!(entry(disconnected, disconnected), ratfun(&[1, 1], &den));
        assert_eq!(entry(disconnected, connected), ratfun(&[-2], &den));
        assert_eq!(entry(connected, disconnected), ratfun(&[-1], &den));
        assert_eq!(entry(connected, connected), ratfun(&[0, 1], &den));
    }

    /// The defining equations for EVERY pairing τ (not only the
    /// representatives): Σ_σ X_{orb σ}(d) d^{cycles(σ,τ)} = M_{orb τ}, checked
    /// at several rational points (all monomials independent).
    fn check_all_tau(counts: &[u32]) {
        let t = solve(counts).unwrap();
        let size = t.orbits.len();
        for x in [q(7, 3), q(-11, 2), q(13, 1), q(41, 5)] {
            let mut skip = false;
            // R(x) as numbers (skip a pole)
            let mut r = vec![vec![Rational::new(); size]; size];
            for (beta, row) in t.rows.iter().enumerate() {
                for (alpha, f) in row {
                    match f.eval(&x) {
                        Some(v) => r[beta][*alpha] = v,
                        None => skip = true,
                    }
                }
            }
            if skip {
                continue;
            }
            for tau in &t.pairings {
                let gamma = t.orbit_of[t.pairings.iter().position(|p| p == tau).unwrap()] as usize;
                // coefficient of M_α in the contraction with τ
                let mut lhs = vec![Rational::new(); size];
                for (s, sigma) in t.pairings.iter().enumerate() {
                    let beta = t.orbit_of[s] as usize;
                    let mut power = Rational::from(1);
                    for _ in 0..cycles(sigma, tau).unwrap() {
                        power *= &x;
                    }
                    for alpha in 0..size {
                        lhs[alpha] += Rational::from(&r[beta][alpha] * &power);
                    }
                }
                for (alpha, v) in lhs.into_iter().enumerate() {
                    let expected = if alpha == gamma { 1 } else { 0 };
                    assert_eq!(v, expected, "counts {counts:?} at d = {x}");
                }
            }
        }
    }

    #[test]
    fn defining_equations_all_pairings() {
        for counts in [
            vec![2u32],
            vec![4],
            vec![6],
            vec![8],
            vec![2, 2],
            vec![3, 1],
            vec![4, 2],
            vec![3, 3],
            vec![2, 2, 2],
            vec![4, 2, 2],
            vec![3, 3, 2],
            vec![2, 1, 1],
            vec![6, 2],
            vec![4, 4],
        ] {
            check_all_tau(&counts);
        }
    }

    #[test]
    fn orbit_sizes_match_the_formula() {
        // |O| = Π m_a! / (Π_a 2^{e_aa} e_aa! Π_{a<b} e_ab!)
        for counts in [
            vec![4u32, 2, 2],
            vec![3, 3, 2],
            vec![6, 4, 2],
            vec![4, 4, 4],
        ] {
            let t = solve(&counts).unwrap();
            let total: usize = t.orbits.iter().map(|o| o.size).sum();
            assert_eq!(total, t.pairings.len());
            for o in &t.orbits {
                let mut den = 1usize;
                for &((a, b), e) in &o.edges {
                    den *= factorial(e as usize);
                    if a == b {
                        den *= 1 << e;
                    }
                }
                let num: usize = counts.iter().map(|&m| factorial(m as usize)).product();
                assert_eq!(o.size, num / den, "counts {counts:?} orbit {:?}", o.edges);
            }
        }
    }

    /// Mixed loops through the instance layer: k1 k1 k2 k3 with slots,
    /// a shift, and the loop relabelling (counts sorted, loops mapped back).
    #[test]
    fn mixed_loops_instance() {
        let tensor = LoopTensor {
            factors: vec![
                (3, Index::Slot(0)),
                (1, Index::Slot(1)),
                (1, Index::Slot(2)),
                (2, Index::Slot(3)),
            ],
            shifts: BTreeMap::from([((2, 2), 1)]),
        };
        let terms = project(&tensor).unwrap();
        // pairings of 4 points: 3; orbit monomials of counts (2,1,1) on
        // loops (1,3,2) [count desc, then loop]: {k1², k2·k3} and {k1·k2 k1·k3}
        let pairings: BTreeSet<_> = terms.iter().map(|t| t.objects.clone()).collect();
        assert_eq!(pairings.len(), 3);
        for t in &terms {
            // every monomial carries the shift k2² once
            assert!(t.exponents.contains(&((2, 2), 1)));
            let loops_in: Vec<(i64, i64)> = t.exponents.iter().map(|(ij, _)| *ij).collect();
            assert!(loops_in.windows(2).all(|w| w[0] < w[1]), "sorted");
        }
        // g(s1, s2) g(s0, s3): k1^μ k1^ν paired, k3·k2 left: [(d+1)·k1² (k2·k3) − 2 (k1·k2)(k1·k3)] / D
        // (the (2,1,1) system restricted: equal to the (2,2) result with
        // s_22 -> s_23 in the connected orbit's monomial)
        let den = [(-2, 1), (0, 1), (1, 1)];
        let target = vec![
            Obj::Metric(Index::Slot(0), Index::Slot(3)),
            Obj::Metric(Index::Slot(1), Index::Slot(2)),
        ];
        let find = |e: &[((i64, i64), i64)]| -> RatFun {
            terms
                .iter()
                .find(|t| t.objects == target && t.exponents == e)
                .map_or(RatFun::zero(), |t| t.coefficient.clone())
        };
        assert_eq!(
            find(&[((1, 1), 1), ((2, 2), 1), ((2, 3), 1)]),
            ratfun(&[1, 1], &den)
        );
        assert_eq!(
            find(&[((1, 2), 1), ((1, 3), 1), ((2, 2), 1)]),
            ratfun(&[-2], &den)
        );
    }

    /// Three loops, rank 6, one index each pair: k1 k1 k2 k2 k3 k3 (the
    /// all-τ equations hold through `defining_equations_all_pairings`); here
    /// the instance count and the absence of an odd orbit.
    #[test]
    fn three_loops_rank_six_and_eight() {
        let t = solve(&[2, 2, 2]).unwrap();
        // multigraphs with degrees (2,2,2): {11,22,33}, {11,23,23}, {22,13,13},
        // {33,12,12}, {12,13,23}
        assert_eq!(t.orbits.len(), 5);
        let t = solve(&[4, 2, 2]).unwrap();
        assert_eq!(t.pairings.len(), 105);
        assert!(t.rows.iter().all(|row| !row.is_empty()));
    }

    /// External vectors merge pairings: k^μ (k·p)(k·p) -> rank 3 = 0;
    /// k^μ k^ν (k·p)(k·p): the pairings g^{μν}(p·p) and 2 p^μ p^ν.
    #[test]
    fn vectors_merge() {
        let tensor = LoopTensor {
            factors: vec![
                (1, Index::Slot(0)),
                (1, Index::Slot(1)),
                (1, Index::Vector(0)),
                (1, Index::Vector(0)),
            ],
            shifts: BTreeMap::new(),
        };
        let terms = project(&tensor).unwrap();
        assert_eq!(terms.len(), 2);
        let r4 = single_momentum(2); // 1/(d(d+2))
        for t in &terms {
            match t.objects.as_slice() {
                [Obj::Dot(0, 0), Obj::Metric(Index::Slot(0), Index::Slot(1))]
                | [Obj::Metric(Index::Slot(0), Index::Slot(1)), Obj::Dot(0, 0)] => {
                    assert_eq!(t.coefficient, r4);
                }
                [
                    Obj::Component(0, Index::Slot(0)),
                    Obj::Component(0, Index::Slot(1)),
                ] => {
                    assert_eq!(t.coefficient, r4.add(&r4));
                }
                other => panic!("unexpected objects {other:?}"),
            }
            assert_eq!(t.exponents, vec![((1, 1), 2)]);
        }
    }

    /// A repeated slot merges the pairings that write equal objects:
    /// k^μ k^μ k^ν k^ν -> (k²)² [g^{μμ} g^{νν} + 2 g^{μν} g^{μν}] / (d (d+2)).
    #[test]
    fn duplicate_slots_merge() {
        let tensor = LoopTensor {
            factors: vec![
                (1, Index::Slot(0)),
                (1, Index::Slot(0)),
                (1, Index::Slot(1)),
                (1, Index::Slot(1)),
            ],
            shifts: BTreeMap::new(),
        };
        let terms = project(&tensor).unwrap();
        let r4 = single_momentum(2);
        let same = [
            Obj::Metric(Index::Slot(0), Index::Slot(0)),
            Obj::Metric(Index::Slot(1), Index::Slot(1)),
        ];
        let crossed = [
            Obj::Metric(Index::Slot(0), Index::Slot(1)),
            Obj::Metric(Index::Slot(0), Index::Slot(1)),
        ];
        assert_eq!(terms.len(), 2);
        for t in &terms {
            assert_eq!(t.exponents, vec![((1, 1), 2)]);
            if t.objects == same {
                assert_eq!(t.coefficient, r4);
            } else {
                assert_eq!(t.objects, crossed);
                assert_eq!(t.coefficient, r4.add(&r4));
            }
        }
    }

    /// Shift keys `(j, i)` and `(i, j)` name the same loop scalar product,
    /// at rank zero and above.
    #[test]
    fn noncanonical_shifts_merge() {
        let shifts = BTreeMap::from([((2, 1), 1), ((1, 2), 1)]);
        let scalar = LoopTensor {
            factors: Vec::new(),
            shifts: shifts.clone(),
        };
        let terms = project(&scalar).unwrap();
        assert_eq!(terms.len(), 1);
        assert_eq!(terms[0].exponents, vec![((1, 2), 2)]);
        let tensor = LoopTensor {
            factors: vec![(1, Index::Slot(0)), (1, Index::Slot(1))],
            shifts,
        };
        let terms = project(&tensor).unwrap();
        assert_eq!(terms.len(), 1);
        assert_eq!(terms[0].exponents, vec![((1, 1), 1), ((1, 2), 2)]);
        assert_eq!(terms[0].coefficient, single_momentum(1));
        // the canonical sum is checked as well
        let overflow = LoopTensor {
            factors: Vec::new(),
            shifts: BTreeMap::from([((2, 1), i64::MAX), ((1, 2), 1)]),
        };
        assert_eq!(project(&overflow), Err(CoreError::ShiftOverflow));
    }

    /// The largest supported instance: rank 12 on three loops (4,4,4),
    /// all slots, with a shift; prints the instance time (`--nocapture`).
    #[test]
    fn instance_rank_twelve_three_loops() {
        let mut factors = Vec::new();
        for (i, l) in [1i64, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3]
            .into_iter()
            .enumerate()
        {
            factors.push((l, Index::Slot(i as u32)));
        }
        let tensor = LoopTensor {
            factors,
            shifts: BTreeMap::from([((1, 3), 2)]),
        };
        let _ = core(&[4, 4, 4]).unwrap();
        let clock = Instant::now();
        let terms = project(&tensor).unwrap();
        let pairings: BTreeSet<_> = terms.iter().map(|t| t.objects.clone()).collect();
        assert_eq!(pairings.len(), 10395);
        println!(
            "(4,4,4) instance: {} terms, {} pairings, {:.3} s",
            terms.len(),
            pairings.len(),
            clock.elapsed().as_secs_f64()
        );
    }

    /// Shape statistics (run with `--nocapture`): orbits,
    /// interpolation points, solve time, for every count vector of up to
    /// three loops through rank 12.
    #[test]
    fn shape_statistics() {
        let mut shapes = Vec::new();
        for n in (2..=12u32).step_by(2) {
            for a in (1..=n).rev() {
                for b in (0..=a.min(n - a)).rev() {
                    let c = n - a - b;
                    if c > b {
                        continue;
                    }
                    let counts: Vec<u32> = [a, b, c].into_iter().filter(|&m| m > 0).collect();
                    shapes.push(counts);
                }
            }
        }
        let mut max_orbits = 0;
        for counts in &shapes {
            let clock = Instant::now();
            let t = solve(counts).unwrap();
            max_orbits = max_orbits.max(t.orbits.len());
            println!(
                "counts {:?}: pairings {}, orbits {}, points {}, {:.3} s",
                counts,
                t.pairings.len(),
                t.orbits.len(),
                t.points,
                clock.elapsed().as_secs_f64()
            );
        }
        println!(
            "shapes {} (rank <= 12, <= 3 loops), max orbits {}",
            shapes.len(),
            max_orbits
        );
        assert_eq!(shapes.len(), 56);
    }

    // -- Vakint notation ----------------------------------------------------

    fn vakint_dimension() -> Atom {
        Atom::num(4) - Atom::num(2) * vk_parse!("ε").unwrap()
    }

    #[test]
    fn vakint_monomial_grammar() {
        // Register Vakint's symbol attributes and tensor declarations before
        // parsing: nextest runs every test in a fresh process.
        Vakint::initialize_vakint_symbols();
        // dot(k(1),k(1)) twice, k(1)·k(2) through a shared label, two open
        // labels, a contraction with p(1), a spectator
        let parsed = parse_vakint_monomial(
            vk_parse!("x*dot(k(1),k(1))^2*k(1,3)*k(2,3)*k(1,5)*k(2,6)*k(2,7)*p(1,7)*p(2,9)")
                .unwrap()
                .as_view(),
        )
        .unwrap();
        assert_eq!(
            parsed.tensor.shifts,
            BTreeMap::from([((1, 1), 2), ((1, 2), 1)])
        );
        assert_eq!(parsed.open.len(), 2);
        assert_eq!(parsed.vectors, vec![Atom::num(1)]);
        assert_eq!(parsed.tensor.factors.len(), 3);
        assert_eq!(parsed.spectator, vk_parse!("x*p(2,9)").unwrap());
        // a squared index function is the self-contraction of its label
        let parsed =
            parse_vakint_monomial(vk_parse!("k(1,dot_dummy_ind(4))^2").unwrap().as_view()).unwrap();
        assert!(parsed.tensor.factors.is_empty());
        assert_eq!(parsed.tensor.shifts, BTreeMap::from([((1, 1), 1)]));
        // outside the grammar: an explicit metric, a label met three times,
        // a power of a product, a negative loop dot power
        for refused in [
            "g(1,2)*k(1,1)*k(2,2)",
            "k(1,1)*k(2,1)*p(1,1)",
            "(k(1,1)*p(1,1))^2",
            "dot(k(1),k(2))^-1*k(1,1)*k(1,2)",
            "k(1,1)^3",
        ] {
            assert!(
                parse_vakint_monomial(vk_parse!(refused).unwrap().as_view()).is_none(),
                "{refused}"
            );
        }
    }

    /// The rank is checked before a power of `dot(k(i), p(j))` is expanded.
    #[test]
    fn vakint_monomial_rejects_huge_power_before_allocating() {
        // Register Vakint's symbol attributes and tensor declarations before
        // parsing: nextest runs every test in a fresh process.
        Vakint::initialize_vakint_symbols();
        let huge = vk_parse!("dot(k(1),p(1))^1000000000").unwrap();
        assert!(parse_vakint_monomial(huge.as_view()).is_none());
        let rank_fourteen = vk_parse!("dot(k(1),p(1))^14").unwrap();
        assert!(parse_vakint_monomial(rank_fourteen.as_view()).is_none());
        let rank_twelve = vk_parse!("dot(k(1),p(1))^12").unwrap();
        assert!(parse_vakint_monomial(rank_twelve.as_view()).is_some());
    }

    /// Checked shift additions: `i64` overflow is refused, never wrapped.
    #[test]
    fn checked_shift_addition_rejects_i64_overflow() {
        let overflow = Atom::product([
            function!(S.dot, function!(S.k, 1), function!(S.k, 1)).pow(Atom::num(i64::MAX)),
            function!(S.k, 1, 7).pow(Atom::num(2)),
        ]);
        assert!(parse_vakint_monomial(overflow.as_view()).is_none());
        let tensor = LoopTensor {
            factors: vec![(1, Index::Slot(0)), (1, Index::Slot(1))],
            shifts: BTreeMap::from([((1, 1), i64::MAX)]),
        };
        assert_eq!(project(&tensor), Err(CoreError::ShiftOverflow));
    }

    #[test]
    fn vakint_rank_two_by_hand() {
        // Register Vakint's symbol attributes and tensor declarations before
        // parsing: nextest runs every test in a fresh process.
        Vakint::initialize_vakint_symbols();
        let reduced = reduce_vakint_monomial(
            vk_parse!("k(1,1)*k(1,2)*p(1,1)*p(1,2)").unwrap().as_view(),
            &vakint_dimension(),
        )
        .unwrap()
        .unwrap();
        let expected = vk_parse!("dot(k(1),k(1))*dot(p(1),p(1))/(4-2*ε)").unwrap();
        assert!((reduced - expected).together().cancel().is_zero());
        // odd rank: zero
        let odd = reduce_vakint_monomial(
            vk_parse!("k(1,1)*k(1,2)*k(1,3)*p(1,1)").unwrap().as_view(),
            &vakint_dimension(),
        )
        .unwrap()
        .unwrap();
        assert!(odd.is_zero());
    }

    fn topology(loops: usize) -> &'static str {
        match loops {
            1 => "topo(I1L(muvsq,1))",
            2 => "topo(I2L(muvsq,1,1,1))",
            3 => "topo(I3L(muvsq,1,1,1,1,1,1))",
            4 => "topo(I4L_H(muvsq,1,1,1,1,1,1,1,1,1))",
            _ => unreachable!(),
        }
    }

    fn settings(method: TensorReductionMethod, use_dot_product_notation: bool) -> VakintSettings {
        VakintSettings {
            allow_unknown_integrals: true,
            form_exe_path: "/nonexistent/form-is-not-needed".into(),
            tensor_reduction_method: method,
            use_dot_product_notation,
            ..VakintSettings::default()
        }
    }

    /// `k(l_1, 1) p(j_1, 1) k(l_2, 2) p(j_2, 2) …`.
    fn contracted(loop_ids: &[usize], vector_ids: &[usize]) -> String {
        loop_ids
            .iter()
            .zip(vector_ids)
            .enumerate()
            .map(|(n, (l, j))| format!("k({l},{})*p({j},{})", n + 1, n + 1))
            .collect::<Vec<_>>()
            .join("*")
    }

    /// Numerators (without topology) and loop counts of the parity cases:
    /// free indices, external contractions, internal contractions, closed
    /// loop dot products, spectators, odd ranks, one to four loops, ranks up
    /// to twelve.
    fn parity_cases() -> Vec<(String, usize)> {
        let mut cases: Vec<(String, usize)> = [
            ("k(1,1)*k(1,2)", 1),
            ("k(1,1)*k(1,2)*k(1,3)*k(1,4)", 1),
            ("k(1,1)*k(1,2)*p(1,1)*p(1,2)", 1),
            ("dot(k(1),p(1))*dot(k(1),p(2))", 1),
            ("dot(k(1),p(1))^2*k(1,7)*k(1,8)", 1),
            ("dot(k(1),p(1))^3*k(1,7)", 1),
            ("k(1,1)*k(1,2)*k(1,3)*p(1,1)*p(1,2)*p(1,3)", 1),
            ("k(1,1)*k(1,2)*k(2,3)*k(2,4)", 2),
            ("(1+3*x)*dot(k(1),k(2))*k(1,1)*k(2,2)*p(1,1)*p(2,2)", 2),
            ("k(1,1)*k(2,1)*k(1,2)*k(2,3)*p(3,2)*p(4,3)", 2),
            ("dot(k(1),k(1))*k(1,5)*k(2,6)*dot(k(2),p(1))^2", 2),
            ("k(1,1)*k(2,2)*k(3,3)*k(3,4)*p(1,3)*p(2,4)", 3),
            ("k(1,1)*k(1,2)*k(2,3)*k(2,4)*k(3,5)*k(3,6)", 3),
            ("y*p(5,9)*k(1,1)*k(2,1)*k(3,2)*k(3,3)*p(1,2)*p(1,3)", 3),
        ]
        .into_iter()
        .map(|(n, l)| (n.to_string(), l))
        .collect();
        for (loop_ids, vector_ids) in [
            (&[1usize, 1, 1, 1, 1, 1][..], &[1usize, 1, 2, 2, 3, 3][..]),
            (
                &[1, 1, 1, 1, 1, 1, 1, 1, 1, 1],
                &[1, 1, 1, 1, 2, 2, 2, 2, 3, 3],
            ),
            (&[1, 1, 1, 1, 2, 2, 2, 2], &[1, 1, 1, 1, 2, 2, 3, 3]),
            (
                &[1, 1, 2, 2, 2, 2, 2, 2, 2, 2],
                &[1, 1, 1, 1, 1, 1, 2, 2, 2, 2],
            ),
            (&[1, 1, 2, 2, 3, 3], &[1, 2, 3, 1, 2, 3]),
            (
                &[1, 1, 2, 2, 2, 2, 3, 3, 3, 3],
                &[1, 1, 1, 1, 2, 2, 2, 2, 3, 3],
            ),
            (&[1, 1, 2, 2, 3, 3, 4, 4], &[1, 2, 3, 4, 1, 2, 3, 4]),
            (
                &[1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3],
                &[1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2],
            ),
        ] {
            let loops = *loop_ids.iter().max().unwrap();
            cases.push((contracted(loop_ids, vector_ids), loops));
        }
        cases
    }

    fn assert_same(settings: &VakintSettings, what: &str, a: &Atom, b: &Atom) {
        let a = Vakint::convert_to_dot_notation(settings, a.as_view()).unwrap();
        let b = Vakint::convert_to_dot_notation(settings, b.as_view()).unwrap();
        let difference = (a.clone() - &b).together().cancel();
        assert!(
            difference.is_zero(),
            "{what}: fast projector and FeynKit differ\nfast: {a}\nFeynKit: {b}\ndifference: {difference}"
        );
    }

    /// The projector applied directly to each numerator agrees exactly with
    /// Vakint's FeynKit tensor reduction (the default backend), and the
    /// `FastVacuum` backend agrees with it in both output notations.
    #[test]
    fn parity_with_feynkit_tensor_reduction() {
        let vakint = Vakint::new().unwrap();
        let dimension = vakint_dimension();
        for (numerator, loops) in parity_cases() {
            let topo = vk_parse!(topology(loops)).unwrap();
            let input = vk_parse!(&numerator).unwrap() * &topo;
            for dot in [true, false] {
                let reference_settings = settings(TensorReductionMethod::FeynKit, dot);
                let reference = vakint
                    .tensor_reduce(&reference_settings, input.as_view())
                    .unwrap();
                let fast = vakint
                    .tensor_reduce(
                        &settings(TensorReductionMethod::FastVacuum, dot),
                        input.as_view(),
                    )
                    .unwrap();
                assert_same(
                    &reference_settings,
                    &format!("{numerator} (backend, dot notation {dot})"),
                    &fast,
                    &reference,
                );
                if dot {
                    let direct = reduce_vakint_monomial(
                        vk_parse!(&numerator).unwrap().as_view(),
                        &dimension,
                    )
                    .unwrap()
                    .unwrap_or_else(|| panic!("{numerator} is inside the grammar"))
                        * &topo;
                    assert_same(
                        &reference_settings,
                        &format!("{numerator} (direct)"),
                        &direct,
                        &reference,
                    );
                }
            }
        }
    }

    /// Monomials outside the grammar fall back to FeynKit inside the
    /// `FastVacuum` backend; sums of monomials are reduced per monomial.
    #[test]
    fn fast_vacuum_backend_falls_back_and_handles_sums() {
        let vakint = Vakint::new().unwrap();
        for input in [
            "g(1,2)*k(1,1)*k(2,2)*topo(I2L(muvsq,1,1,1))",
            "(2*a*k(1,1)*k(1,2)*p(1,1)*p(2,2)-3*b*k(2,3)*k(2,4)*p(1,3)*p(1,4))*topo(I2L(muvsq,1,1,1))",
            "(k(1,1)*k(1,2)*p(7,1)*p(8,2)*k(2,3)*k(2,4)*p(7,3)*p(8,4)+dot(k(1),k(2))*k(2,5)*k(1,6)*p(1,5)*p(1,6))*topo(I2L(muvsq,1,1,1))",
        ] {
            let input = vk_parse!(input).unwrap();
            let reference_settings = settings(TensorReductionMethod::FeynKit, true);
            let reference = vakint
                .tensor_reduce(&reference_settings, input.as_view())
                .unwrap();
            let fast = vakint
                .tensor_reduce(
                    &settings(TensorReductionMethod::FastVacuum, true),
                    input.as_view(),
                )
                .unwrap();
            assert_same(&reference_settings, &input.to_string(), &fast, &reference);
        }
    }

    /// A closed contraction of two external vectors is written as a dot
    /// product: the raw dot-notation output of `FastVacuum` equals FeynKit's
    /// without a further notation conversion and keeps no dummy label.
    #[test]
    fn external_contractions_stay_in_dot_notation() {
        let vakint = Vakint::new().unwrap();
        for input in [
            "dot(p(1),p(2))*k(1,1)*k(1,2)*p(3,1)*p(4,2)*topo(I1L(muvsq,1))",
            "p(1,3)*p(2,3)*k(1,1)*k(1,2)*topo(I1L(muvsq,1))",
            "dot(p(1),p(2))*topo(I1L(muvsq,1))",
        ] {
            let input = vk_parse!(input).unwrap();
            let reference = vakint
                .tensor_reduce(
                    &settings(TensorReductionMethod::FeynKit, true),
                    input.as_view(),
                )
                .unwrap();
            let fast = vakint
                .tensor_reduce(
                    &settings(TensorReductionMethod::FastVacuum, true),
                    input.as_view(),
                )
                .unwrap();
            let difference = (fast.clone() - &reference).together().cancel();
            assert!(
                difference.is_zero(),
                "{input}: fast {fast}, FeynKit {reference}, difference {difference}"
            );
            assert!(
                !fast.contains_symbol(S.dot_dummy_ind),
                "{input}: dummy label in {fast}"
            );
        }
        let direct = reduce_vakint_monomial(
            vk_parse!("p(1,3)*p(2,3)").unwrap().as_view(),
            &vakint_dimension(),
        )
        .unwrap()
        .unwrap();
        assert_eq!(direct, vk_parse!("dot(p(1),p(2))").unwrap());
    }

    /// The dimension follows the configured ε symbol.
    #[test]
    fn custom_epsilon_symbol() {
        let vakint = Vakint::new().unwrap();
        let input =
            vk_parse!("k(1,1)*k(1,2)*p(1,1)*p(1,2)*k(2,3)*k(2,3)*topo(I2L(muvsq,1,1,1))").unwrap();
        let with_eps = |method| VakintSettings {
            epsilon_symbol: "eps".into(),
            ..settings(method, true)
        };
        let reference = vakint
            .tensor_reduce(&with_eps(TensorReductionMethod::FeynKit), input.as_view())
            .unwrap();
        let fast = vakint
            .tensor_reduce(
                &with_eps(TensorReductionMethod::FastVacuum),
                input.as_view(),
            )
            .unwrap();
        assert!((fast.clone() - &reference).together().cancel().is_zero());
        let default_epsilon = vk_parse!("ε").unwrap();
        assert!(!fast.contains(default_epsilon.as_view()), "{fast}");
        assert!(fast.contains(vk_parse!("eps").unwrap().as_view()), "{fast}");
    }

    /// A propagator carrying an external momentum is not a vacuum integral:
    /// `FastVacuum` never projects it and behaves exactly like FeynKit. (Topology
    /// matching currently rejects an unknown integral with an external
    /// propagator momentum before either backend runs; if it is accepted, its
    /// numerator stays unprojected in dot notation.)
    #[test]
    fn non_vacuum_topology_is_not_projected() {
        let vakint = Vakint::new().unwrap();
        let topology = "topo(prop(1,edge(0,1),k(1),muvsq,1)*prop(2,edge(1,0),k(1)+p(1),muvsq,1))";
        let input = vk_parse!(&format!("k(1,1)*k(1,2)*p(1,1)*p(1,2)*{topology}")).unwrap();
        let reference = vakint.tensor_reduce(
            &settings(TensorReductionMethod::FeynKit, true),
            input.as_view(),
        );
        let fast = vakint.tensor_reduce(
            &settings(TensorReductionMethod::FastVacuum, true),
            input.as_view(),
        );
        match (fast, reference) {
            (Ok(fast), Ok(reference)) => {
                let unprojected = vk_parse!(&format!("dot(k(1),p(1))^2*{topology}")).unwrap();
                assert!((fast.clone() - &reference).expand().is_zero(), "{fast}");
                assert!((fast.clone() - &unprojected).expand().is_zero(), "{fast}");
            }
            (Err(fast), Err(reference)) => assert_eq!(fast.to_string(), reference.to_string()),
            (fast, reference) => panic!("backends disagree: {fast:?} versus {reference:?}"),
        }
    }

    /// Timing of the projector against FeynKit on rank-10 and rank-12
    /// numerators (informational, run with `--nocapture`).
    #[test]
    fn timing_against_feynkit() {
        let vakint = Vakint::new().unwrap();
        let dimension = vakint_dimension();
        for (loop_ids, vector_ids) in [
            (
                &[1usize, 1, 2, 2, 2, 2, 3, 3, 3, 3][..],
                &[1usize, 1, 1, 1, 2, 2, 2, 2, 3, 3][..],
            ),
            (
                &[1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3],
                &[1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2],
            ),
        ] {
            let numerator = vk_parse!(&contracted(loop_ids, vector_ids)).unwrap();
            let input = &numerator * vk_parse!(topology(3)).unwrap();
            let clock = Instant::now();
            let _ = reduce_vakint_monomial(numerator.as_view(), &dimension)
                .unwrap()
                .unwrap();
            let fast = clock.elapsed();
            let clock = Instant::now();
            let _ = vakint
                .tensor_reduce(
                    &settings(TensorReductionMethod::FeynKit, true),
                    input.as_view(),
                )
                .unwrap();
            let feynkit = clock.elapsed();
            println!(
                "rank {}: fast projector {:.3} ms, FeynKit {:.3} ms",
                loop_ids.len(),
                fast.as_secs_f64() * 1e3,
                feynkit.as_secs_f64() * 1e3
            );
        }
    }
}
