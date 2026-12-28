//! # Exact O(d) projection of vacuum loop tensors
//!
//! ## What it computes
//!
//! For a VACUUM integral (no external momentum in a propagator), every tensor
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
//! so `X_β = Σ_α R_{βα}(d) M_α` with `R = H⁻¹`.
//!
//! `H` is the Gram matrix of the pairings (`⟨g^σ, g^τ⟩ = d^{cycles(σ∪τ)}`)
//! restricted to the `G`-invariant subspace. The module of pairings of `2r`
//! points is multiplicity-free (`⊕_{λ⊢r} S^{2λ}`), so the Gram matrix acts on
//! each `S^{2λ}` as the scalar `z_λ(d) = Π_{(i,j)∈λ} (d + 2j − i − 1)` and
//! `R = Σ_λ E_λ / z_λ(d)` with CONSTANT matrices `E_λ`. Hence, with
//! `L(d) = lcm_λ z_λ(d) = Π_a (d − a)^{μ_a}` (roots `a = i + 1 − 2j`, all in
//! `[2 − 2r, r − 1]`), `P = R · L` is a matrix of polynomials of degree at
//! most `deg L − r`. The solver:
//!
//! 1. evaluates `H` at `K = deg L − r + 1` integer points `d > r − 1`
//!    (where every `z_λ > 0`, so `H` is invertible) and inverts it EXACTLY
//!    (Gauss–Jordan over `Q`, `rug::Rational`);
//! 2. interpolates every `P_{βα}` (Newton, exact) and reduces `P/L` by
//!    synthetic division at the roots of `L`;
//! 3. PROVES the result: `Σ_β H_{αβ}(d) P_{βγ}(d) − δ_{αγ} L(d)` has degree
//!    at most `deg L` and is checked to vanish at `deg L + 1` further points,
//!    so `H · (P / L) = 1` identically. The proof does not rely on the
//!    representation theory above (which only fixes the number of points):
//!    a wrong degree bound makes the proof step fail, never a wrong table.
//!
//! The solution depends only on the multiset of counts `(m_1, …, m_L)`: the
//! core table is memoised per canonical count vector (counts sorted
//! descending), never per integral, vectors or topology order.
//!
//! ## Instances
//!
//! The indices of a loop tensor are slots (`uv(SLOT_CHART, i)`), open labels
//! (an external index on a loop momentum, kept free), or contractions with
//! an external vector (`dot(k(i), p(j))`); closed loop scalar products
//! (`dot(k(i), k(j))`, internal labels) are exponent shifts. Each table term
//! is `coefficient(d) · objects · Π s_ij^{e_ij}` with objects among
//! `g(x, y)`, `p(j, x)`, `dot(p(j), p(l))`; terms with equal objects and
//! exponents are merged (exact rational-function sums).
//!
//! ## Two outputs
//!
//! * [`repo_adapter::vakint_table`]: the table in Vakint's own written
//!   conventions (`vk::g(a, b)`, `vk::p(j, a)`, `vk::dot(p(j), p(l))`,
//!   `k(i, ddi(n)) k(j, ddi(n))`, the slot head), a drop-in for the result
//!   of `expression.tensor_reduce(vakint, settings)` in `reduced_table`.
//! * [`repo_adapter::parsed_table`]: for pure slot tensors (no open label,
//!   no external vector), the `ParsedTable` directly, one term per
//!   (exponents, pairing) with the full rational coefficient, through the
//!   second half of `parse_table` (`assemble_table`, see the plan).
//!
//! The core (everything outside `repo_adapter`) uses `rug` and `std` only.
//! It compiles and its tests run in a standalone crate with
//! `--cfg fast_vacuum_tensor_standalone` (which leaves the adapter out);
//! in the repository the adapter is compiled and the cfg is never set.

#![allow(unexpected_cfgs)]
#![allow(dead_code)]

use std::collections::{BTreeMap, HashMap};
use std::sync::{Arc, LazyLock, Mutex};

use rug::{Integer, Rational};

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
        QPoly(vec![Rational::from(-a), Rational::from(1)])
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
        for (a, mut m) in std::mem::take(&mut self.den) {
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
            let f = Rational::from(x - Rational::from(a));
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

fn factors_poly(factors: &[(i64, u32)]) -> QPoly {
    RatFun::times_factors(&QPoly::one(), factors)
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
    assert!(n % 2 == 0 && n < 64, "pairings of an odd or too large set");
    let mut out = Vec::new();
    rec(&mut vec![u8::MAX; n], &mut out);
    out
}

/// The number of closed index loops of `σ ∪ τ` (`⟨g^σ, g^τ⟩ = d^cycles`).
pub fn cycles(sigma: &[u8], tau: &[u8]) -> u32 {
    let n = sigma.len();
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
    count
}

/// One orbit: its owner multigraph `((a, b), e_ab)` (`a ≤ b`, `e > 0`, the
/// loop scalar monomial `Π s_ab^e`), its size and a representative.
#[derive(Clone, Debug)]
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
    /// interpolation points used (for the report)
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
        p = p.mul(&QPoly::linear(x[i])).add(&QPoly::constant(c[i].clone()));
    }
    p
}

/// Errors of the core (all mean: use the present reduction instead).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CoreError {
    TooLarge(usize),
    Singular(i64),
    ProofFailed,
    ShiftOverflow,
}

/// The largest rank handled (12 is what the forests need; 14 is cheap too).
pub const MAX_RANK: usize = 14;

/// Solves one count vector exactly (see the module documentation).
pub fn solve(counts: &[u32]) -> Result<CoreTable, CoreError> {
    let n: usize = counts.iter().map(|&m| m as usize).sum();
    if n > MAX_RANK {
        return Err(CoreError::TooLarge(n));
    }
    let loops = counts.len().max(1);
    let owner: Vec<u8> = counts
        .iter()
        .enumerate()
        .flat_map(|(a, &m)| std::iter::repeat_n(a as u8, m as usize))
        .collect();
    if n % 2 == 1 {
        return Ok(CoreTable {
            counts: counts.to_vec(),
            owner,
            pairings: Vec::new(),
            orbit_of: Vec::new(),
            orbits: Vec::new(),
            rows: Vec::new(),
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
        let o = *index.entry(key.clone()).or_insert_with(|| {
            let mut edges = Vec::new();
            for a in 0..loops {
                for b in a..loops {
                    let e = key[a * loops + b];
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
            orbits.len() - 1
        });
        orbits[o].size += 1;
        orbit_of.push(o as u32);
    }
    let size = orbits.len();
    // cycle counts: cnt[α][β][c] = #{τ ∈ O_β : cycles(σ_α ∪ τ) = c}
    let mut cnt = vec![vec![vec![0u64; r + 1]; size]; size];
    for (alpha, orbit) in orbits.iter().enumerate() {
        let rep = &all[orbit.representative];
        for (t, tau) in all.iter().enumerate() {
            cnt[alpha][orbit_of[t] as usize][cycles(rep, tau) as usize] += 1;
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
                let expected = if alpha == gamma { l.clone() } else { Rational::new() };
                if s != expected {
                    return Err(CoreError::ProofFailed);
                }
            }
        }
    }
    let rows: Vec<Vec<(usize, RatFun)>> = numerators
        .into_iter()
        .map(|row| {
            row.into_iter()
                .enumerate()
                .map(|(alpha, num)| {
                    (
                        alpha,
                        RatFun {
                            num,
                            den: den.clone(),
                        }
                        .reduced(),
                    )
                })
                .filter(|(_, f)| !f.is_zero())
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
        points,
    })
}

/// The process-wide memo of core tables, keyed by the canonical count
/// vector (sorted descending): a handful of entries per run.
static CORE: LazyLock<Mutex<HashMap<Vec<u32>, Arc<CoreTable>>>> =
    LazyLock::new(|| Mutex::new(HashMap::new()));

/// The core table of a canonical count vector, from the memo.
pub fn core(counts: &[u32]) -> Result<Arc<CoreTable>, CoreError> {
    if let Some(found) = CORE.lock().unwrap().get(counts) {
        return Ok(found.clone());
    }
    // solved outside the lock (two threads may solve the same shape once
    // each; the results are equal)
    let solved = Arc::new(solve(counts)?);
    Ok(CORE
        .lock()
        .unwrap()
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
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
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
/// loop scalar products `((i, j), power)`, `i ≤ j`.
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

/// The exact projection of `tensor` (empty: zero). Terms sorted by
/// (exponents, objects).
pub fn project(tensor: &LoopTensor) -> Result<Vec<FastTerm>, CoreError> {
    if tensor.factors.len() % 2 == 1 {
        return Ok(Vec::new());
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
    // per orbit α: the exponents of M_α in actual loops, plus the shifts (checked)
    let mut monomials: Vec<Vec<((i64, i64), i64)>> = Vec::with_capacity(table.orbits.len());
    for orbit in &table.orbits {
        let mut e = tensor.shifts.clone();
        for &((a, b), k) in &orbit.edges {
            let (i, j) = (actual[a as usize], actual[b as usize]);
            let entry = e.entry((i.min(j), i.max(j))).or_insert(0);
            *entry = entry
                .checked_add(i64::from(k))
                .ok_or(CoreError::ShiftOverflow)?;
        }
        monomials.push(e.into_iter().filter(|(_, k)| *k != 0).collect());
    }
    let mut object_ids: HashMap<Vec<Obj>, usize> = HashMap::new();
    let mut object_list: Vec<Vec<Obj>> = Vec::new();
    let mut sums: HashMap<(usize, usize), RatFun> = HashMap::new();
    // without an external vector every pairing writes distinct objects
    // (slots and open labels are distinct labels): no merge, direct terms
    if !tensor.factors.is_empty() && positions.iter().all(|x| !matches!(x, Index::Vector(_))) {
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
    if tensor.factors.is_empty() {
        // rank 0: the monomial itself
        let e: Vec<((i64, i64), i64)> = tensor
            .shifts
            .iter()
            .filter(|(_, k)| **k != 0)
            .map(|(&ij, &k)| (ij, k))
            .collect();
        return Ok(vec![FastTerm {
            exponents: e,
            objects: Vec::new(),
            coefficient: RatFun {
                num: QPoly::one(),
                den: Vec::new(),
            },
        }]);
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
        for (alpha, f) in &table.rows[table.orbit_of[p] as usize] {
            let entry = sums.entry((*alpha, oid)).or_insert_with(RatFun::zero);
            *entry = entry.add(f);
        }
    }
    let mut out: Vec<FastTerm> = sums
        .into_iter()
        .filter(|(_, f)| !f.is_zero())
        .map(|((alpha, oid), f)| FastTerm {
            exponents: monomials[alpha].clone(),
            objects: object_list[oid].clone(),
            coefficient: f,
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
// The adapter to GammaLoop's pipeline (compiled in the repository only)
// ---------------------------------------------------------------------------

#[cfg(not(fast_vacuum_tensor_standalone))]
pub(crate) mod repo_adapter {
    //! Parsing of `reduced_table`'s loop tensor, the two outputs, and the
    //! applicability gate. Every written convention below was read from:
    //! `prefactor.rs` (`split_monomial`, `reduced_table`, `parse_table`,
    //! `SLOT_CHART`), `vakint/src/lib.rs` (`spenso_to_vakint_numerator`:
    //! `vk::g(a, b)` and `vk::p(j, a)` with bare labels;
    //! `tensor_reduce`: the vacuum test `p_integral::infer_kind`),
    //! `integrated.rs::restore_numerator` (`vk::g` -> `ETS.metric(mink(d, ·), ·)`),
    //! `coefficient_alias.rs::loop_scalar_exponents` (`k(i, ddi(n))` pairs).

    use std::collections::BTreeMap;

    use spenso::{
        network::library::symbolic::ETS,
        structure::representation::{BaseRepName, Minkowski, RepName},
    };
    use symbolica::{
        atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol},
        function,
    };
    use vakint::{
        VakintSettings,
        p_integral::{IntegralKind, infer_kind},
    };

    use super::{FastTerm, Index, LoopTensor, Obj, RatFun, project};
    use crate::utils::GS;

    pub(crate) fn enabled_raw() -> bool {
        static ON: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| {
            super::super::parse_bool_env("GAMMALOOP_FAST_VACUUM_TENSOR", true)
        });
        *ON
    }

    /// Whether the fast projection is switched on (default ON; strict
    /// fail-closed `GAMMALOOP_FAST_VACUUM_TENSOR`).
    pub(crate) fn enabled() -> bool {
        super::super::log_fast_path_switches_once();
        enabled_raw()
    }

    pub(crate) fn check_raw() -> bool {
        static ON: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| {
            super::super::parse_bool_env("GAMMALOOP_FAST_VACUUM_TENSOR_CHECK", false)
        });
        *ON
    }

    /// The check mode (`GAMMALOOP_FAST_VACUUM_TENSOR_CHECK=1`): every fast
    /// table is also reduced by Vakint and the two are compared exactly.
    pub(crate) fn check() -> bool {
        super::super::log_fast_path_switches_once();
        check_raw()
    }

    /// A loop tensor in the instance form, with the atoms of its open labels
    /// and external vectors (`p(j)`), by their numbers in `Index`.
    pub(crate) struct Parsed {
        pub tensor: LoopTensor,
        pub open: Vec<Atom>,
        pub vectors: Vec<Atom>,
    }

    fn small_int(view: AtomView<'_>) -> Option<i64> {
        if let AtomView::Num(n) = view {
            if let symbolica::coefficient::CoefficientView::Natural(num, 1, 0, _) =
                n.get_coeff_view()
            {
                return Some(num);
            }
            return view.to_canonical_string().parse::<i64>().ok();
        }
        None
    }

    /// `uv(SLOT_CHART, i)` -> `i`.
    fn slot_number(label: AtomView<'_>) -> Option<i64> {
        if let AtomView::Fun(f) = label
            && f.get_symbol() == GS.uvaind
            && f.get_nargs() == 2
            && small_int(f.get(0)) == Some(super::super::prefactor::SLOT_CHART)
        {
            return small_int(f.get(1));
        }
        None
    }

    /// The instance of `loop_part` (`split_monomial`'s `T`, slots renamed to
    /// `uv(SLOT_CHART, 0..slots)`, internal labels to `uv(SLOT_CHART, slots..)`).
    /// `None` for anything outside the grammar (the present reduction then
    /// runs): a dimension other than `full`, a power that is not a positive
    /// integer, an internal label not met exactly twice, an unknown factor.
    pub(crate) fn parse_loop_part(loop_part: &Atom, slots: usize, full: &Atom) -> Option<Parsed> {
        let s = &vakint::symbols::S;
        let minkowski = Minkowski::selfless_symbol();
        let factors: Vec<AtomView<'_>> = match loop_part.as_view() {
            AtomView::Mul(m) => m.iter().collect(),
            AtomView::Num(_) if *loop_part == Atom::num(1) => Vec::new(),
            other => vec![other],
        };
        let mut tensor = LoopTensor::default();
        let mut open: Vec<Atom> = Vec::new();
        let mut vectors: Vec<Atom> = Vec::new();
        let mut internal: BTreeMap<i64, Vec<i64>> = BTreeMap::new();
        let loop_of = |v: AtomView<'_>| -> Option<i64> {
            match v {
                AtomView::Fun(f) if f.get_symbol() == s.k && f.get_nargs() == 1 => small_int(f.get(0)),
                _ => None,
            }
        };
        for factor in factors {
            let (base, power) = match factor {
                AtomView::Pow(p) => {
                    let (b, e) = p.get_base_exp();
                    let e = small_int(e)?;
                    if e <= 0 {
                        return None;
                    }
                    (b, e)
                }
                other => (other, 1),
            };
            let AtomView::Fun(f) = base else {
                return None;
            };
            if f.get_symbol() == s.k && f.get_nargs() == 2 {
                let l = small_int(f.get(0))?;
                let AtomView::Fun(slot) = f.get(1) else {
                    return None;
                };
                if slot.get_symbol() != minkowski
                    || slot.get_nargs() != 2
                    || slot.get(0) != full.as_view()
                {
                    return None;
                }
                let label = slot.get(1);
                if super::super::open_slots::is_concrete_slot_label(label) {
                    return None;
                }
                match slot_number(label) {
                    Some(i) if (i as usize) < slots => {
                        let p = usize::try_from(power).ok()?;
                        if tensor.factors.len().checked_add(p)? > super::MAX_RANK {
                            return None;
                        }
                        for _ in 0..p {
                            tensor.factors.push((l, Index::Slot(i as u32)));
                        }
                    }
                    Some(i) => {
                        // Internal contracted indices must occur exactly twice in total.
                        if power > 2 {
                            return None;
                        }
                        let entry = internal.entry(i).or_default();
                        if entry.len() + (power as usize) > 2 {
                            return None;
                        }
                        for _ in 0..power {
                            entry.push(l);
                        }
                    }
                    None => {
                        // Open labels must occur strictly once.
                        if power != 1 || open.iter().any(|o| o.as_view() == label) {
                            return None;
                        }
                        if tensor.factors.len() >= super::MAX_RANK {
                            return None;
                        }
                        open.push(label.to_owned());
                        tensor
                            .factors
                            .push((l, Index::Open(open.len() as u32 - 1)));
                    }
                }
            } else if f.get_symbol() == s.dot && f.get_nargs() == 2 {
                let (a, b) = (f.get(0), f.get(1));
                match (loop_of(a), loop_of(b)) {
                    (Some(i), Some(j)) => {
                        let entry = tensor.shifts.entry((i.min(j), i.max(j))).or_insert(0);
                        *entry = entry.checked_add(power)?;
                    }
                    (Some(i), None) | (None, Some(i)) => {
                        let p = if loop_of(a).is_some() { b } else { a };
                        match p {
                            AtomView::Fun(g)
                                if g.get_symbol() == s.p
                                    && g.get_nargs() == 1
                                    && small_int(g.get(0)).is_some() => {}
                            _ => return None,
                        }
                        let pow_usize = usize::try_from(power).ok()?;
                        if tensor.factors.len().checked_add(pow_usize)? > super::MAX_RANK {
                            return None;
                        }
                        let id = match vectors.iter().position(|v| v.as_view() == p) {
                            Some(id) => id,
                            None => {
                                vectors.push(p.to_owned());
                                vectors.len() - 1
                            }
                        };
                        for _ in 0..pow_usize {
                            tensor.factors.push((i, Index::Vector(id as u32)));
                        }
                    }
                    (None, None) => return None,
                }
            } else {
                return None;
            }
        }
        for (_, owners) in internal {
            if owners.len() != 2 {
                return None;
            }
            let (i, j) = (owners[0].min(owners[1]), owners[0].max(owners[1]));
            let entry = tensor.shifts.entry((i, j)).or_insert(0);
            *entry = entry.checked_add(1)?;
        }
        if tensor.factors.len() > super::MAX_RANK {
            return None;
        }
        Some(Parsed {
            tensor,
            open,
            vectors,
        })
    }

    /// The gate: a vacuum integral, the FeynKit backend (the reference the
    /// fast table is checked against), the switch on.
    pub(crate) fn applies(integral: &Atom, settings: &VakintSettings) -> bool {
        enabled()
            && matches!(
                settings.tensor_reduction_method,
                vakint::TensorReductionMethod::FeynKit
            )
            && matches!(infer_kind(integral.as_view()), Ok(IntegralKind::Vacuum))
    }

    /// `num(4 − 2 eps) / Π ((4 − a) − 2 eps)^m` in GammaLoop's `eps`
    /// (`GS.dim_epsilon`, the symbol of `reduced_table`'s slot dimension).
    static RATFUN_ATOM_MEMO: std::sync::LazyLock<
        std::sync::Mutex<std::collections::HashMap<RatFun, Atom>>,
    > = std::sync::LazyLock::new(|| std::sync::Mutex::new(std::collections::HashMap::new()));
    static RATFUN_ATOM_BUDGET: super::super::open_slots::MemoBudget =
        super::super::open_slots::MemoBudget::new();

    pub(crate) fn coefficient_atom(f: &RatFun) -> Atom {
        if let Some(found) = RATFUN_ATOM_MEMO.lock().unwrap().get(f) {
            return found.clone();
        }
        let eps = Atom::var(GS.dim_epsilon);
        let num = f.num.at_four_minus_two();
        let mut terms = Vec::with_capacity(num.0.len());
        for (k, c) in num.0.iter().enumerate() {
            if *c == 0 {
                continue;
            }
            let c = Atom::num(c.clone());
            terms.push(if k == 0 {
                c
            } else {
                c * eps.pow(Atom::num(k as i64))
            });
        }
        let mut out = Atom::add_many(terms);
        for &(a, m) in &f.den {
            let factor = Atom::num(4 - a) - Atom::num(2) * &eps;
            out = out * factor.pow(Atom::num(-(m as i64)));
        }
        let bytes = out.as_view().get_byte_size()
            + f.num.0.len() * 32
            + f.den.len() * 16
            + 96;
        let mut guard = RATFUN_ATOM_MEMO.lock().unwrap();
        super::super::open_slots::insert_within_budget(
            &mut guard,
            &RATFUN_ATOM_BUDGET,
            f.clone(),
            out.clone(),
            bytes,
        );
        out
    }

    fn slot_atom(i: u32) -> Atom {
        function!(
            GS.uvaind,
            super::super::prefactor::SLOT_CHART,
            i as i64
        )
    }

    fn label_atom(x: Index, open: &[Atom]) -> Atom {
        match x {
            Index::Slot(i) => slot_atom(i),
            Index::Open(o) => open[o as usize].clone(),
            Index::Vector(_) => unreachable!("a vector is not a label"),
        }
    }

    /// The loop scalar monomial as `k(i, ddi(n)) k(j, ddi(n))` pairs,
    /// numbered from `base` in each term.
    fn monomial_atom(exponents: &[((i64, i64), i64)], base: i64) -> Atom {
        let s = &vakint::symbols::S;
        let mut next = base;
        let mut out = Atom::num(1);
        for &((i, j), e) in exponents {
            for _ in 0..e {
                next += 1;
                out = out
                    * function!(s.k, i, function!(s.dot_dummy_ind, next))
                    * function!(s.k, j, function!(s.dot_dummy_ind, next));
            }
        }
        out
    }

    /// `prefactor_slots(mink(full, s_0), …)` (`1` without slots), exactly as
    /// `reduced_table` builds it.
    pub(crate) fn slot_head(head: Symbol, slots: usize, full: &Atom) -> Atom {
        if slots == 0 {
            return Atom::num(1);
        }
        let minkowski = Minkowski::selfless_symbol();
        (0..slots)
            .fold(FunctionBuilder::new(head), |b, i| {
                b.add_arg(function!(minkowski, full, slot_atom(i as u32)))
            })
            .finish()
    }

    /// Output 1: the table in Vakint's conventions (the drop-in for the
    /// numerators that `tensor_reduce` returns; `reduced_table` then expands
    /// it, writes external dots in components and moves bound labels, as for
    /// Vakint's table).
    pub(crate) fn vakint_table(terms: &[FastTerm], parsed: &Parsed, head: &Atom) -> Atom {
        let s = &vakint::symbols::S;
        let mut summands = Vec::with_capacity(terms.len());
        for t in terms {
            let mut objects = Atom::num(1);
            for o in &t.objects {
                objects = objects
                    * match o {
                        Obj::Metric(x, y) => {
                            function!(s.g, label_atom(*x, &parsed.open), label_atom(*y, &parsed.open))
                        }
                        Obj::Component(j, x) => {
                            let AtomView::Fun(p) = parsed.vectors[*j as usize].as_view() else {
                                unreachable!()
                            };
                            function!(s.p, p.get(0), label_atom(*x, &parsed.open))
                        }
                        Obj::Dot(j, l) => function!(
                            s.dot,
                            &parsed.vectors[*j as usize],
                            &parsed.vectors[*l as usize]
                        ),
                    };
            }
            summands.push(
                coefficient_atom(&t.coefficient)
                    * head
                    * objects
                    * monomial_atom(&t.exponents, 70_000),
            );
        }
        Atom::add_many(summands)
    }

    /// Whether output 2 applies: only slots (no open label, no vector).
    pub(crate) fn pure_slots(parsed: &Parsed) -> bool {
        parsed.open.is_empty() && parsed.vectors.is_empty()
    }

    /// The restored metric/vector object product of one distinct `objects`
    /// pairing (independent of the loop-scalar exponents and rational
    /// coefficient). For pure slot tensors, builds `ETS.metric` directly with
    /// zero `restore` call; otherwise builds Vakint's `g`/`p`/`dot`, converts
    /// external dots to components, and calls `restore` once for the pairing.
    pub(crate) fn pairing_objects_atom(
        objects: &[Obj],
        parsed: &Parsed,
        restore: &dyn Fn(Atom) -> Atom,
    ) -> Atom {
        if objects.is_empty() {
            return Atom::num(1);
        }
        if pure_slots(parsed) {
            let mink = Minkowski {}.new_rep(GS.dim);
            let mut factors = Vec::with_capacity(objects.len());
            for o in objects {
                let Obj::Metric(Index::Slot(u), Index::Slot(v)) = o else {
                    unreachable!("pure_slots holds only slot metrics")
                };
                factors.push(function!(
                    ETS.metric,
                    mink.to_symbolic([slot_atom(*u)]),
                    mink.to_symbolic([slot_atom(*v)])
                ));
            }
            return Atom::mul_many(factors);
        }
        let s = &vakint::symbols::S;
        let mut factors = Vec::with_capacity(objects.len());
        let mut has_dot = false;
        for o in objects {
            factors.push(match o {
                Obj::Metric(x, y) => {
                    function!(s.g, label_atom(*x, &parsed.open), label_atom(*y, &parsed.open))
                }
                Obj::Component(j, x) => {
                    let AtomView::Fun(p) = parsed.vectors[*j as usize].as_view() else {
                        unreachable!()
                    };
                    function!(s.p, p.get(0), label_atom(*x, &parsed.open))
                }
                Obj::Dot(j, l) => {
                    has_dot = true;
                    function!(
                        s.dot,
                        &parsed.vectors[*j as usize],
                        &parsed.vectors[*l as usize]
                    )
                }
            });
        }
        let raw = Atom::mul_many(factors);
        let raw = if has_dot {
            super::super::prefactor::external_dots_in_components(&raw, 60_000)
        } else {
            raw
        };
        restore(raw)
    }

    /// Output 2: the raw rows of `assemble_table` for a pure slot tensor:
    /// `(exponents, args, restored rest)` per (exponents, pairing), the rest
    /// written as `restore_numerator` writes Vakint's metrics
    /// (`ETS.metric(mink(GS.dim, s_u), mink(GS.dim, s_v))`, the coefficient
    /// in `eps`). Topology-order independent (no table-bound label).
    pub(crate) fn assemble_rows(
        terms: &[FastTerm],
        slots: usize,
    ) -> Vec<(Vec<((i64, i64), i64)>, Vec<Atom>, Atom)> {
        let mink = Minkowski {}.new_rep(GS.dim);
        let args: Vec<Atom> = (0..slots as u32).map(slot_atom).collect();
        terms
            .iter()
            .map(|t| {
                let mut rest = coefficient_atom(&t.coefficient);
                for o in &t.objects {
                    let Obj::Metric(Index::Slot(u), Index::Slot(v)) = o else {
                        unreachable!("assemble_rows needs a pure slot tensor")
                    };
                    rest = rest
                        * function!(
                            ETS.metric,
                            mink.to_symbolic([slot_atom(*u)]),
                            mink.to_symbolic([slot_atom(*v)])
                        );
                }
                (t.exponents.clone(), args.clone(), rest)
            })
            .collect()
    }

    /// Counters: [accepted, refused by the gate, refused by the grammar or
    /// the core, check-mode tables compared, check-mode mismatches].
    pub(crate) static FAST_STATS: [std::sync::atomic::AtomicUsize; 5] = [
        std::sync::atomic::AtomicUsize::new(0),
        std::sync::atomic::AtomicUsize::new(0),
        std::sync::atomic::AtomicUsize::new(0),
        std::sync::atomic::AtomicUsize::new(0),
        std::sync::atomic::AtomicUsize::new(0),
    ];
    pub(crate) const FAST_ACCEPTED: usize = 0;
    pub(crate) const FAST_REFUSED_GATE: usize = 1;
    pub(crate) const FAST_REFUSED_GRAMMAR: usize = 2;
    pub(crate) const FAST_CHECKED: usize = 3;
    pub(crate) const FAST_MISMATCH: usize = 4;

    /// The two refusals behind which Vakint's own tensor reduction runs, for the line of each graph.
    pub(crate) const REFUSED: [(usize, &str); 2] = [
        (FAST_REFUSED_GATE, "fast table refused: integral or settings"),
        (FAST_REFUSED_GRAMMAR, "fast table refused: grammar"),
    ];

    pub(crate) fn stat(index: usize) {
        FAST_STATS[index].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        if let Some((_, name)) = REFUSED.iter().find(|(refused, _)| *refused == index) {
            idenso::watch::counter(name).fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        }
    }

    pub(crate) fn stats() -> [usize; 5] {
        std::array::from_fn(|i| FAST_STATS[i].load(std::sync::atomic::Ordering::Relaxed))
    }

    /// Both outputs' common entry: `None` when the gate or the grammar
    /// refuses (the present reduction runs), else the projected terms.
    pub(crate) fn fast_terms(
        integral: &Atom,
        settings: &VakintSettings,
        loop_part: &Atom,
        slots: usize,
        full: &Atom,
    ) -> Option<(Parsed, Vec<FastTerm>)> {
        if !applies(integral, settings) {
            stat(FAST_REFUSED_GATE);
            return None;
        }
        let Some(parsed) = parse_loop_part(loop_part, slots, full) else {
            stat(FAST_REFUSED_GRAMMAR);
            return None;
        };
        let Ok(terms) = project(&parsed.tensor) else {
            stat(FAST_REFUSED_GRAMMAR);
            return None;
        };
        stat(FAST_ACCEPTED);
        Some((parsed, terms))
    }

    /// The projected instance per `(loop part as written, slots)`: independent
    /// of the integral, its vectors and the topology order (the gate, which
    /// depends on the integral, is evaluated before the memo). Pre-groups terms
    /// by distinct Lorentz pairing and pre-computes each term's `eps`
    /// coefficient `Atom` once per process.
    pub(crate) struct FastGrouping {
        pub parsed: Parsed,
        pub terms: Vec<FastTerm>,
        /// Distinct pairings `(objects, Vec<(exponents, coefficient_atom)>)`.
        pub by_pairing: Vec<(Vec<Obj>, Vec<(Vec<((i64, i64), i64)>, Atom)>)>,
    }

    pub(crate) type FastEntry = std::sync::Arc<FastGrouping>;
    static FAST_MEMO: std::sync::LazyLock<
        std::sync::Mutex<std::collections::HashMap<(Atom, usize), FastEntry>>,
    > = std::sync::LazyLock::new(|| std::sync::Mutex::new(std::collections::HashMap::new()));
    static FAST_BUDGET: super::super::open_slots::MemoBudget =
        super::super::open_slots::MemoBudget::new();

    /// [`fast_terms`] through the process-wide memo (bytes estimated as for
    /// the other memos; the shared cap `GAMMALOOP_BMHV_MEMO_CAP_BYTES`).
    pub(crate) fn fast_terms_memo(
        integral: &Atom,
        settings: &VakintSettings,
        loop_part: &Atom,
        slots: usize,
        full: &Atom,
    ) -> Option<FastEntry> {
        if !applies(integral, settings) {
            stat(FAST_REFUSED_GATE);
            return None;
        }
        let key = (loop_part.clone(), slots);
        if let Some(found) = FAST_MEMO.lock().unwrap().get(&key) {
            stat(FAST_ACCEPTED);
            super::super::prefactor::TENSOR_MEMO_COUNTS
                .hits
                .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            return Some(found.clone());
        }
        let Some(parsed) = parse_loop_part(loop_part, slots, full) else {
            stat(FAST_REFUSED_GRAMMAR);
            return None;
        };
        let Ok(terms) = project(&parsed.tensor) else {
            stat(FAST_REFUSED_GRAMMAR);
            return None;
        };
        stat(FAST_ACCEPTED);
        super::super::prefactor::TENSOR_MEMO_COUNTS
            .misses
            .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let mut pairing_index: std::collections::HashMap<&[Obj], usize> =
            std::collections::HashMap::new();
        let mut local_rat_cache: std::collections::HashMap<&RatFun, Atom> =
            std::collections::HashMap::new();
        let mut by_pairing: Vec<(Vec<Obj>, Vec<(Vec<((i64, i64), i64)>, Atom)>)> = Vec::new();
        for t in &terms {
            let coeff = local_rat_cache
                .entry(&t.coefficient)
                .or_insert_with(|| coefficient_atom(&t.coefficient))
                .clone();
            if coeff.is_zero() {
                continue;
            }
            if let Some(&idx) = pairing_index.get(t.objects.as_slice()) {
                by_pairing[idx].1.push((t.exponents.clone(), coeff));
            } else {
                let idx = by_pairing.len();
                pairing_index.insert(t.objects.as_slice(), idx);
                by_pairing.push((t.objects.clone(), vec![(t.exponents.clone(), coeff)]));
            }
        }
        let bytes = key.0.as_view().get_byte_size()
            + terms
                .iter()
                .map(|t| 96 + 24 * t.objects.len() + 64 * (t.coefficient.num.0.len() + 1))
                .sum::<usize>()
            + by_pairing
                .iter()
                .map(|(o, ec)| {
                    64 + 24 * o.len()
                        + ec.iter()
                            .map(|(_, a)| a.as_view().get_byte_size() + 48)
                            .sum::<usize>()
                })
                .sum::<usize>();
        let entry: FastEntry = std::sync::Arc::new(FastGrouping {
            parsed,
            terms,
            by_pairing,
        });
        super::super::open_slots::insert_within_budget(
            &mut FAST_MEMO.lock().unwrap(),
            &FAST_BUDGET,
            key,
            entry.clone(),
            bytes,
        );
        Some(entry)
    }

    // -- the check mode -----------------------------------------------------

    /// A label without its representation (`mink(D, x)` -> `x`).
    fn bare(view: AtomView<'_>) -> Atom {
        let minkowski = Minkowski::selfless_symbol();
        match view {
            AtomView::Fun(f) if f.get_symbol() == minkowski && f.get_nargs() == 2 => {
                f.get(1).to_owned()
            }
            other => other.to_owned(),
        }
    }

    /// Exact zero of a rational function of `eps` (`together`, then expand).
    fn is_zero_rational(value: &Atom) -> bool {
        if value.is_zero() {
            return true;
        }
        let t = value.together();
        t.is_zero() || t.expand().is_zero()
    }

    /// A table in Vakint's conventions (raw `tensor_reduce` output, or the
    /// fast one) as `(exponents, objects) -> coefficient`: per summand the
    /// slot head's labels, the metrics (`vk::g`, or `ETS.metric` kept by
    /// Vakint for a dummy label) joining labels, the components `p(j, x)`,
    /// the scalar products `dot(p(j), p(l))`, the loop monomial; every class
    /// of joined labels must hold exactly two ends (a slot, an open label of
    /// `parsed`, a vector). Written labels do not matter: only the pairing.
    pub(crate) fn pairing_form(
        table: &Atom,
        parsed: &Parsed,
        head: Symbol,
        loops: i64,
    ) -> Result<std::collections::HashMap<(Vec<((i64, i64), i64)>, Vec<Obj>), Atom>, String> {
        let s = &vakint::symbols::S;
        let mut out: std::collections::HashMap<(Vec<((i64, i64), i64)>, Vec<Obj>), Atom> =
            std::collections::HashMap::new();
        let expanded = table.expand();
        let summands: Vec<AtomView<'_>> = match expanded.as_view() {
            AtomView::Add(a) => a.iter().collect(),
            other => vec![other],
        };
        let vector_id = |p: AtomView<'_>| -> Option<u32> {
            parsed
                .vectors
                .iter()
                .position(|v| match v.as_view() {
                    AtomView::Fun(f) => f.get(0) == p,
                    _ => false,
                })
                .map(|i| i as u32)
        };
        for summand in summands {
            if summand.is_zero() {
                continue;
            }
            let factors: Vec<AtomView<'_>> = match summand {
                AtomView::Mul(m) => m.iter().collect(),
                other => vec![other],
            };
            let mut labels: Vec<Atom> = Vec::new();
            let mut parent: Vec<usize> = Vec::new();
            let mut ends: Vec<(Atom, Index)> = Vec::new();
            let mut objects: Vec<Obj> = Vec::new();
            let mut monomial = Atom::num(1);
            let mut coefficient = Atom::num(1);
            fn id(l: Atom, labels: &mut Vec<Atom>, parent: &mut Vec<usize>) -> usize {
                if let Some(i) = labels.iter().position(|m| *m == l) {
                    return i;
                }
                labels.push(l);
                parent.push(parent.len());
                parent.len() - 1
            }
            fn find(parent: &mut [usize], mut x: usize) -> usize {
                while parent[x] != x {
                    parent[x] = parent[parent[x]];
                    x = parent[x];
                }
                x
            }
            let mut edges: Vec<(Atom, Atom)> = Vec::new();
            for f in factors {
                if f.contains_symbol(s.k) {
                    monomial = monomial * f.to_owned();
                    continue;
                }
                let (base, power) = match f {
                    AtomView::Pow(p) => {
                        let (b, e) = p.get_base_exp();
                        match small_int(e) {
                            Some(n) if n > 0 => (b, n),
                            _ => (f, 1),
                        }
                    }
                    other => (other, 1),
                };
                let AtomView::Fun(fun) = base else {
                    coefficient = coefficient * f.to_owned();
                    continue;
                };
                let symbol = fun.get_symbol();
                if symbol == head {
                    for (i, a) in fun.iter().enumerate() {
                        ends.push((bare(a), Index::Slot(i as u32)));
                    }
                } else if (symbol == s.g || symbol == ETS.metric) && fun.get_nargs() == 2 {
                    if power != 1 {
                        return Err(format!("a power of a metric: {f}"));
                    }
                    edges.push((bare(fun.get(0)), bare(fun.get(1))));
                } else if symbol == s.p && fun.get_nargs() == 2 {
                    let j = vector_id(fun.get(0)).ok_or_else(|| format!("unknown vector {f}"))?;
                    for _ in 0..power {
                        ends.push((bare(fun.get(1)), Index::Vector(j)));
                    }
                } else if symbol == s.dot && fun.get_nargs() == 2 {
                    let vec_of = |v: AtomView<'_>| -> Option<u32> {
                        match v {
                            AtomView::Fun(g) if g.get_symbol() == s.p && g.get_nargs() == 1 => {
                                vector_id(g.get(0))
                            }
                            _ => None,
                        }
                    };
                    let (a, b) = (
                        vec_of(fun.get(0)).ok_or_else(|| format!("unknown dot {f}"))?,
                        vec_of(fun.get(1)).ok_or_else(|| format!("unknown dot {f}"))?,
                    );
                    for _ in 0..power {
                        objects.push(Obj::Dot(a.min(b), a.max(b)));
                    }
                } else if fun.get_nargs() == 0 || !f.contains_symbol(Minkowski::selfless_symbol()) {
                    coefficient = coefficient * f.to_owned();
                } else {
                    return Err(format!("an object outside the grammar: {f}"));
                }
            }
            // open labels are ends of their own
            for (o, label) in parsed.open.iter().enumerate() {
                ends.push((label.clone(), Index::Open(o as u32)));
            }
            for (a, b) in &edges {
                let (i, j) = (
                    id(a.clone(), &mut labels, &mut parent),
                    id(b.clone(), &mut labels, &mut parent),
                );
                let (ri, rj) = (find(&mut parent, i), find(&mut parent, j));
                parent[ri] = rj;
            }
            let mut classes: std::collections::BTreeMap<usize, Vec<Index>> =
                std::collections::BTreeMap::new();
            for (label, end) in &ends {
                let i = id(label.clone(), &mut labels, &mut parent);
                let r = find(&mut parent, i);
                classes.entry(r).or_default().push(*end);
            }
            for (_, class) in classes {
                // an open label of the instance that this summand does not
                // write is absent only if Vakint dropped it: refused
                match class.as_slice() {
                    [x, y] => objects.push(super::pair_object(*x, *y)),
                    other => return Err(format!("a label class with ends {other:?} in {summand}")),
                }
            }
            objects.sort();
            let monomial = super::super::prefactor::loop_labels_as_dot_dummies(&monomial);
            let exponents = if monomial == Atom::num(1) {
                Vec::new()
            } else {
                super::super::coefficient_alias::loop_scalar_exponents(monomial.as_view(), loops)
                    .ok_or_else(|| format!("a loop monomial outside the grammar: {monomial}"))?
            };
            let entry = out.entry((exponents, objects)).or_insert_with(|| Atom::Zero);
            *entry += coefficient;
        }
        Ok(out)
    }

    /// The check: the fast terms against Vakint's raw table, exactly (every
    /// coefficient difference a zero rational function of `eps`). `Err` with
    /// the first difference.
    pub(crate) fn check_against(
        terms: &[FastTerm],
        parsed: &Parsed,
        vakint_table: &Atom,
        head: Symbol,
        loops: i64,
    ) -> Result<(), String> {
        stat(FAST_CHECKED);
        let reference = pairing_form(vakint_table, parsed, head, loops)?;
        let mut fast: std::collections::HashMap<(Vec<((i64, i64), i64)>, Vec<Obj>), Atom> =
            std::collections::HashMap::new();
        for t in terms {
            let entry = fast
                .entry((t.exponents.clone(), t.objects.clone()))
                .or_insert_with(|| Atom::Zero);
            *entry += coefficient_atom(&t.coefficient);
        }
        let zero = Atom::Zero;
        for key in fast.keys().chain(reference.keys()) {
            let a = fast.get(key).unwrap_or(&zero);
            let b = reference.get(key).unwrap_or(&zero);
            if !is_zero_rational(&(a.clone() - b)) {
                stat(FAST_MISMATCH);
                return Err(format!(
                    "fast vacuum tensor differs at {key:?}: fast {a}, vakint {b}"
                ));
            }
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// Tests (core only: run in the repository and in the standalone crate)
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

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

    #[test]
    fn universal_denominators() {
        // r = 2: lcm(d(d+2), d(d−1)) = (d+2) d (d−1)
        assert_eq!(universal_denominator(2), vec![(-2, 1), (0, 1), (1, 1)]);
        // r = 1: d
        assert_eq!(universal_denominator(1), vec![(0, 1)]);
        // every root in [2 − 2r, r − 1]
        for r in 1..=7usize {
            for (a, _) in universal_denominator(r) {
                assert!(a >= 2 - 2 * r as i64 && a <= r as i64 - 1);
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
        assert_eq!(cycles(&p[0], &p[0]), 2);
        // two different pairings of 4 points: one loop
        assert_eq!(cycles(&p[0], &p[1]), 1);
    }

    #[test]
    fn odd_rank_is_zero() {
        for counts in [vec![1u32], vec![3], vec![2, 1], vec![1, 1, 1], vec![5, 2], vec![4, 4, 3]] {
            let t = solve(&counts).unwrap();
            assert!(t.rows.is_empty() && t.pairings.is_empty());
        }
        let tensor = LoopTensor {
            factors: vec![(1, Index::Slot(0)), (2, Index::Slot(1)), (2, Index::Slot(2))],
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
        let connected = t.orbits.iter().position(|o| o.edges == vec![((0, 1), 2)]).unwrap();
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
                    for _ in 0..cycles(sigma, tau) {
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
        for counts in [vec![4u32, 2, 2], vec![3, 3, 2], vec![6, 4, 2], vec![4, 4, 4]] {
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
        let pairings: std::collections::BTreeSet<_> = terms.iter().map(|t| t.objects.clone()).collect();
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
        let target = vec![Obj::Metric(Index::Slot(0), Index::Slot(3)), Obj::Metric(Index::Slot(1), Index::Slot(2))];
        let find = |e: &[((i64, i64), i64)]| -> RatFun {
            terms
                .iter()
                .find(|t| t.objects == target && t.exponents == e)
                .map_or(RatFun::zero(), |t| t.coefficient.clone())
        };
        assert_eq!(find(&[((1, 1), 1), ((2, 2), 1), ((2, 3), 1)]), ratfun(&[1, 1], &den));
        assert_eq!(find(&[((1, 2), 1), ((1, 3), 1), ((2, 2), 1)]), ratfun(&[-2], &den));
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
                [Obj::Component(0, Index::Slot(0)), Obj::Component(0, Index::Slot(1))] => {
                    assert_eq!(t.coefficient, r4.add(&r4));
                }
                other => panic!("unexpected objects {other:?}"),
            }
            assert_eq!(t.exponents, vec![((1, 1), 2)]);
        }
    }

    /// The largest instance of the scope: rank 12 on three loops (4,4,4),
    /// all slots, with a shift; prints the instance time (`--nocapture`).
    #[test]
    fn instance_rank_twelve_three_loops() {
        let mut factors = Vec::new();
        for (i, l) in [1i64, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3].into_iter().enumerate() {
            factors.push((l, Index::Slot(i as u32)));
        }
        let tensor = LoopTensor {
            factors,
            shifts: BTreeMap::from([((1, 3), 2)]),
        };
        let _ = core(&[4, 4, 4]).unwrap();
        let clock = std::time::Instant::now();
        let terms = project(&tensor).unwrap();
        let pairings: std::collections::BTreeSet<_> = terms.iter().map(|t| t.objects.clone()).collect();
        assert_eq!(pairings.len(), 10395);
        println!(
            "(4,4,4) instance: {} terms, {} pairings, {:.3} s",
            terms.len(),
            pairings.len(),
            clock.elapsed().as_secs_f64()
        );
    }

    /// Shape statistics for the report (run with `--nocapture`): orbits,
    /// interpolation points, solve time, for every count vector of up to
    /// three loops through rank 12.
    #[test]
    fn shape_report() {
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
            let clock = std::time::Instant::now();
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
        println!("shapes {} (rank <= 12, <= 3 loops), max orbits {}", shapes.len(), max_orbits);
        assert_eq!(shapes.len(), 56);
    }

    /// `parse_loop_part` must check total rank against `MAX_RANK` BEFORE allocating/pushing vector
    /// factors for large exponents.
    #[test]
    fn parse_loop_part_rejects_huge_power_before_allocating() {
        use symbolica::atom::AtomCore;
        let s = &vakint::symbols::S;
        let full = symbolica::atom::Atom::num(4) - symbolica::atom::Atom::num(2) * symbolica::atom::Atom::var(crate::utils::GS.dim_epsilon);
        let dot_kp = symbolica::function!(
            s.dot,
            symbolica::function!(s.k, 1),
            symbolica::function!(s.p, 1)
        );
        let huge = dot_kp.pow(symbolica::atom::Atom::num(1_000_000_000));
        assert!(
            super::repo_adapter::parse_loop_part(&huge, 0, &full).is_none(),
            "huge power must be declined immediately without allocating 10^9 factors"
        );
    }

    /// Checked shift addition rejects `i64::MAX` overflow cleanly in both `parse_loop_part` and
    /// `project`.
    #[test]
    fn checked_shift_addition_rejects_i64_overflow() {
        use spenso::structure::representation::{BaseRepName, Minkowski};
        use std::collections::BTreeMap;
        use symbolica::atom::AtomCore;
        let s = &vakint::symbols::S;
        let full = symbolica::atom::Atom::num(4)
            - symbolica::atom::Atom::num(2) * symbolica::atom::Atom::var(crate::utils::GS.dim_epsilon);
        let internal_lbl = symbolica::function!(
            crate::utils::GS.uvaind,
            super::super::prefactor::SLOT_CHART,
            0i64
        );
        // `dot(k(1), k(1))^(i64::MAX) * k(1, internal)^2`: adding +1 shift overflows `i64`.
        let dot_kk = symbolica::function!(
            s.dot,
            symbolica::function!(s.k, 1),
            symbolica::function!(s.k, 1)
        )
        .pow(symbolica::atom::Atom::num(i64::MAX));
        let mink_slot = symbolica::function!(Minkowski::selfless_symbol(), &full, internal_lbl);
        let k_sq = symbolica::function!(s.k, 1, mink_slot)
            .pow(symbolica::atom::Atom::num(2));
        assert!(
            super::repo_adapter::parse_loop_part(&(dot_kk * k_sq), 0, &full).is_none(),
            "parse_loop_part must decline i64 shift overflow"
        );

        // `project` must return Err when combining a pairing shift with `i64::MAX` base shift.
        let mut shifts = BTreeMap::new();
        shifts.insert((1, 1), i64::MAX);
        let tensor = LoopTensor {
            factors: vec![(1, Index::Slot(0)), (1, Index::Slot(1))],
            shifts,
        };
        assert!(
            project(&tensor).is_err(),
            "project must reject shift overflow without wrapping"
        );
    }
}
