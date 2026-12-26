//! A value reader of WRITTEN model files (FeynKit format 2), independent of the package's evaluator: in exact
//! arithmetic. Every vertex rule is read back from its printed strings and evaluated as a
//! number: the sum over (colour `i`, Lorentz `j`) of `coupling[i][j] x colour_i x lorentz_j`, every free leg index
//! contracted with a random polarisation (Lorentz `D`, spinor `2^(D/2)`, colour 3 / 8), random incoming momenta with
//! sum zero, the metric `diag(+1, -1, ..., -1)` (each Lorentz dummy pair joined by it; every component contravariant;
//! `Epsilon` is `file_sign()` times the tensor with `+1` at `(0,1,2,3)`, `feynkit_model::levi_civita`), own gamma
//! matrices in `D` dimensions (Pauli tensor products, `{g^a, g^b} = 2 g^ab`), BMHV `gamma5 = i g^0 g^1 g^2 g^3`
//! (anticommutes with the barred, commutes with the hatted components), `ProjM = (1 - g5)/2`, `ProjP = (1 + g5)/2`,
//! `Bar` = components `0..4`, `Hat` = components `4..D`, own SU(3) (`T = lambda/2`, `f` from `[T, T]`, `d` from `{T,
//! T}`). Couplings are parsed from their text UNDER THE CLOSED LIST ([`crate::closed_list`]): every file is admitted
//! first ([`crate::closed_list::admit_model`], in [`compare`], [`compare_keys`], [`compare_in_family`],
//! [`compared_groups`] and [`compare_with_vertices`]; a node outside the list is refused `NotInClosedList`), and the
//! DECIDING reading evaluates rational literals, `𝑖`, sums, products and integer powers only: every external parameter
//! a random number shared by both files (real, i.e. in `GF(p)`, when the file declares it real, drawn as `2t/(1 +
//! t^2)`), the named indeterminate `pi` and the file's epsilon (its `regularization.epsilon` or `laurent.variable`,
//! read from the file) independent random elements of `GF(p)` shared by name, every internal parameter resolved from
//! its `expression` in its own file. A comparison that reads `pi` carries [`crate::closed_list::PI_STATEMENT`]
//! ([`Comparison::statement`]). The `laurent` block of a coupling is checked against its expression.
//!
//! NO RESULT: on a head the readers' table lists for this reader ([`crate::closed_list::NO_RESULT`]: the colour head
//! `lab` of a model in multiplet form, the BMHV bar `bmhv::bar` and hat `bmhv::hat`) the evaluation refuses the file by
//! the name [`crate::closed_list::NO_RESULT_IN_THIS_READER`] with the head's reason: fail-closed, never evaluated as if
//! absent. PER EVALUATED CELL: the refusal comes from a cell this reader evaluates (a group in scope, a non-empty
//! coupling cell); a restricted scope (`Scope.operators`, [`compare_keys`]' keys, [`compare_with_vertices`]' operators)
//! reads a multiplet-form or chiral file on the groups without the head.
//!
//! LABELS: a Lorentz or spinor slot's `dummy(n)` and `idx(n,m)` are read with integer-literal arguments only
//! ([`crate::closed_list::LABEL_HEADS`]); any other argument (`dummy(bmhv::bar(1))`) is refused `NotInClosedList`
//! naming the label, never keyed by its text.
//!
//! A NAME REPEATED within a kind (two particles, parameters, Lorentz structures or couplings of one file with the same
//! name) is REFUSED by name before anything is read ([`crate::closed_list::repeated_names`], in the admission), never
//! merged.
//!
//! The AUDIT reading ([`conjugation_agreement`] only; no zero-deciding path reaches it, it decides nothing): the
//! readings, kept for the census of conjugated radicals. There exponents `n/2` of real bases are square roots in
//! `GF(p^2)` (one fixed branch, `sqrt(1 - s^2)` real for a real `s` drawn as above), `exp(i t)` is the phase `(1 + i
//! t)/(1 - i t)`, an undeclared name is random, and `complexconjugate` is applied to the EXPRESSION, never to its
//! value. The conjugation: the argument of `complexconjugate` is evaluated conjugated term by term: `𝑖` is `-𝑖`, a
//! complex external parameter its conjugate (the Frobenius image of its value), a real one and every number itself, an
//! internal parameter its expression conjugated, a radical `b^(n/2)` the radical of the conjugated radicand (the
//! principal branch: exact for every radicand that is not a negative real; a radicand of numbers only that carries a
//! minus sign is refused, its sign is not read; a radicand with names is a positive real by the models' convention, as
//! `sqrt(1 - s^2)` above). The Frobenius map on a VALUE would be wrong for a radical: `3` is not a square mod either
//! prime of [`companion_family`], so `sqrt(3) = i sqrt(-3)` and the Frobenius map negates it, which made
//! `complexconjugate(3^(1/2)) + 3^(1/2)` read zero in both fields.
//!
//! In the library: wherever a gate or an admission compares two models, the groups whose coupling TEXTS differ are
//! decided by these vertex VALUES ([`compare_keys`], used by `crate::model_equivalence`); the text comparison stays
//! only where text identity is the point.
//!
//! Arithmetic: exact, in `GF(p^2) = GF(p)[i]/(i^2 + 1)`, `p = 2^61 - 1`
//! (`p = 3 mod 4`, so `i` is not in `GF(p)` and the conjugation is the
//! Frobenius map, a field automorphism). Rules are summed per (operator,
//! particles) over all coupling-order classes (the parameter form adds marker
//! orders and splits coefficients by order class), and the (loop order, role,
//! Grassmann order) of each group is compared.

// the exact-number type's methods keep the names of the writer tests' comparator it was moved from
#![allow(clippy::should_implement_trait)]

use std::collections::{BTreeMap, BTreeSet, HashMap};

use serde_json::Value;

use crate::closed_list::{
    ReaderRefusal, ReaderRefusalKind, missing_field, required_member, required_text,
};

/// The first prime of the companion family (the reader's historical modulus).
pub const P: u64 = (1 << 61) - 1;

thread_local! {
    /// The modulus this thread's arithmetic works in: [`P`], or another prime of [`companion_family`] while
    /// [`compare_in_family`] evaluates in it (the reader is sequential; the modulus is restored after).
    static MODULUS: std::cell::Cell<u64> = const { std::cell::Cell::new(P) };
}

/// The modulus of this thread's arithmetic.
fn p() -> u64 {
    MODULUS.with(|m| m.get())
}

/// THE COMPANION FAMILY: the fields a comparison of written models decides in. Two primes `p = 7 mod 12` (so `i` is
/// not in `GF(p)`, `-3` is a square and `3` is not: the reader's `GF(p^2)` and its `sqrt(3) = i sqrt(-3)` exist in
/// each), [`P`] `= 2^61 - 1` and the largest such prime below it. The Frobenius map of `GF(p^2)` negates `sqrt(3)`,
/// so it is NOT the conjugation of a radical: `complexconjugate` is applied to the expression (the module's
/// documentation). No producer of the engine works in them (the engine's primes are `1 mod 4`), so they never
/// overlap a producer.
///
/// # Examples
///
/// ```
/// let f = feynkit_renorm::model_values::companion_family();
/// assert_eq!(f[0], ("companion_1", (1u64 << 61) - 1));
/// assert!(f[1].1 < f[0].1 && f[1].1 % 12 == 7);
/// assert!(feynkit_renorm::exact::PrimeField::is_prime(f[1].1));
/// ```
pub fn companion_family() -> [(&'static str, u64); 2] {
    static SECOND: std::sync::OnceLock<u64> = std::sync::OnceLock::new();
    let q = *SECOND.get_or_init(|| {
        let mut n = P - 12;
        while !crate::exact::PrimeField::is_prime(n) {
            n -= 12;
        }
        n
    });
    [("companion_1", P), ("companion_2", q)]
}

fn mulmod(a: u64, b: u64) -> u64 {
    ((a as u128 * b as u128) % p() as u128) as u64
}
fn addmod(a: u64, b: u64) -> u64 {
    let s = a + b;
    let m = p();
    if s >= m { s - m } else { s }
}
fn submod(a: u64, b: u64) -> u64 {
    if a >= b { a - b } else { a + p() - b }
}
fn powmod(mut b: u64, mut e: u64) -> u64 {
    let mut r = 1;
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod(r, b);
        }
        b = mulmod(b, b);
        e >>= 1;
    }
    r
}

/// An element `re + i im` of `GF(p^2)`.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub struct C {
    pub re: u64,
    pub im: u64,
}

impl C {
    pub const ZERO: C = C { re: 0, im: 0 };
    pub const ONE: C = C { re: 1, im: 0 };
    pub const I: C = C { re: 0, im: 1 };
    pub fn int(n: i64) -> C {
        let r = n.unsigned_abs() % p();
        C {
            re: if n < 0 { submod(0, r) } else { r },
            im: 0,
        }
    }
    pub fn is_zero(self) -> bool {
        self.re == 0 && self.im == 0
    }
    pub fn add(self, o: C) -> C {
        C {
            re: addmod(self.re, o.re),
            im: addmod(self.im, o.im),
        }
    }
    pub fn sub(self, o: C) -> C {
        C {
            re: submod(self.re, o.re),
            im: submod(self.im, o.im),
        }
    }
    pub fn neg(self) -> C {
        C::ZERO.sub(self)
    }
    pub fn mul(self, o: C) -> C {
        C {
            re: submod(mulmod(self.re, o.re), mulmod(self.im, o.im)),
            im: addmod(mulmod(self.re, o.im), mulmod(self.im, o.re)),
        }
    }
    pub fn conj(self) -> C {
        C {
            re: self.re,
            im: submod(0, self.im),
        }
    }
    pub fn inv(self) -> Option<C> {
        let n = addmod(mulmod(self.re, self.re), mulmod(self.im, self.im));
        if n == 0 {
            return None;
        }
        let ni = powmod(n, p() - 2);
        Some(self.conj().mul(C { re: ni, im: 0 }))
    }
    pub fn pow(self, e: i64) -> Option<C> {
        let base = if e < 0 { self.inv()? } else { self };
        let mut r = C::ONE;
        for _ in 0..e.unsigned_abs() {
            r = r.mul(base);
        }
        Some(r)
    }
}

/// A deterministic stream (splitmix64).
pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Self {
        Rng(seed ^ 0x9e37_79b9_7f4a_7c15)
    }
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    pub fn element(&mut self) -> C {
        C {
            re: self.next() % p(),
            im: self.next() % p(),
        }
    }
    pub fn small(&mut self) -> i64 {
        (self.next() % 11) as i64 - 5
    }
}

fn hash(text: &str) -> u64 {
    text.bytes().fold(0xcbf2_9ce4_8422_2325u64, |h, b| {
        (h ^ b as u64).wrapping_mul(0x100_0000_01b3)
    })
}

// ------------------------------------------------------------------------------------------ tensors

#[derive(Clone, Debug)]
struct Tensor {
    idx: Vec<u32>,
    dims: Vec<usize>,
    data: Vec<C>,
}

impl Tensor {
    fn from_fn(idx: Vec<u32>, dims: Vec<usize>, f: impl Fn(&[usize]) -> C) -> Tensor {
        let n: usize = dims.iter().product();
        let mut data = Vec::with_capacity(n);
        let mut ix = vec![0usize; dims.len()];
        for _ in 0..n {
            data.push(f(&ix));
            for k in (0..dims.len()).rev() {
                ix[k] += 1;
                if ix[k] < dims[k] {
                    break;
                }
                ix[k] = 0;
            }
        }
        Tensor { idx, dims, data }
    }
}

/// The strides of a tensor's indices along `order` (0 where it lacks one; a
/// repeated index of the tensor adds its strides: the diagonal).
fn strides(t: &Tensor, order: &[u32]) -> Vec<usize> {
    let mut own = vec![0usize; t.idx.len()];
    let mut acc = 1;
    for k in (0..t.idx.len()).rev() {
        own[k] = acc;
        acc *= t.dims[k];
    }
    order
        .iter()
        .map(|i| {
            t.idx
                .iter()
                .zip(&own)
                .filter(|(x, _)| *x == i)
                .map(|(_, s)| *s)
                .sum()
        })
        .collect()
}

/// The full contraction of a network: an index held by several tensors is
/// summed once no other tensor holds it (greedy pairwise, smallest union first).
fn contract(mut ts: Vec<Tensor>) -> C {
    let mut scalar = C::ONE;
    loop {
        ts.retain(|t| {
            if t.idx.is_empty() {
                scalar = scalar.mul(t.data[0]);
                false
            } else {
                true
            }
        });
        if ts.is_empty() {
            return scalar;
        }
        if ts.len() == 1 {
            let t = ts.pop().unwrap();
            return scalar.mul(sum_out(&t));
        }
        let dim_of: HashMap<u32, usize> = ts
            .iter()
            .flat_map(|t| t.idx.iter().copied().zip(t.dims.iter().copied()))
            .collect();
        let (mut best, mut cost) = ((0, 1), usize::MAX);
        for a in 0..ts.len() {
            for b in a + 1..ts.len() {
                let shared = ts[a].idx.iter().any(|i| ts[b].idx.contains(i));
                let union: BTreeSet<u32> = ts[a].idx.iter().chain(&ts[b].idx).copied().collect();
                let c = union
                    .iter()
                    .map(|i| dim_of[i])
                    .product::<usize>()
                    .saturating_mul(if shared { 1 } else { 1 << 20 });
                if c < cost {
                    cost = c;
                    best = (a, b);
                }
            }
        }
        let tb = ts.remove(best.1);
        let ta = ts.remove(best.0);
        let elsewhere: BTreeSet<u32> = ts.iter().flat_map(|t| t.idx.iter().copied()).collect();
        let union: BTreeSet<u32> = ta.idx.iter().chain(&tb.idx).copied().collect();
        let keep: Vec<u32> = union
            .iter()
            .copied()
            .filter(|i| elsewhere.contains(i))
            .collect();
        let summed: Vec<u32> = union
            .iter()
            .copied()
            .filter(|i| !elsewhere.contains(i))
            .collect();
        let order: Vec<u32> = keep.iter().chain(&summed).copied().collect();
        let dims: Vec<usize> = order.iter().map(|i| dim_of[i]).collect();
        let (sa, sb) = (strides(&ta, &order), strides(&tb, &order));
        let nk: usize = dims[..keep.len()].iter().product();
        let ns: usize = dims[keep.len()..].iter().product();
        let mut data = vec![C::ZERO; nk];
        let mut ix = vec![0usize; order.len()];
        let (mut oa, mut ob) = (0usize, 0usize);
        for out in data.iter_mut() {
            let mut acc = C::ZERO;
            for _ in 0..ns {
                acc = acc.add(ta.data[oa].mul(tb.data[ob]));
                // odometer over all positions; the kept ones roll over at the outer loop
                for k in (0..order.len()).rev() {
                    ix[k] += 1;
                    oa += sa[k];
                    ob += sb[k];
                    if ix[k] < dims[k] {
                        break;
                    }
                    oa -= sa[k] * dims[k];
                    ob -= sb[k] * dims[k];
                    ix[k] = 0;
                }
            }
            *out = acc;
        }
        ts.push(Tensor {
            idx: keep,
            dims: dims[..order.len() - summed.len()].to_vec(),
            data,
        });
    }
}

/// The sum of a tensor over all its entries (repeated indices on their diagonal).
fn sum_out(t: &Tensor) -> C {
    let distinct: Vec<u32> = t
        .idx
        .iter()
        .copied()
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let dims: Vec<usize> = distinct
        .iter()
        .map(|i| t.dims[t.idx.iter().position(|x| x == i).unwrap()])
        .collect();
    let st = strides(t, &distinct);
    let n: usize = dims.iter().product();
    let mut ix = vec![0usize; dims.len()];
    let (mut acc, mut off) = (C::ZERO, 0usize);
    for _ in 0..n {
        acc = acc.add(t.data[off]);
        for k in (0..dims.len()).rev() {
            ix[k] += 1;
            off += st[k];
            if ix[k] < dims[k] {
                break;
            }
            off -= st[k] * dims[k];
            ix[k] = 0;
        }
    }
    acc
}

// ------------------------------------------------------------------------------------------ algebra

type Matrix = Vec<Vec<C>>;

fn kron(a: &Matrix, b: &Matrix) -> Matrix {
    let (n, m) = (a.len(), b.len());
    let mut out = vec![vec![C::ZERO; n * m]; n * m];
    for i in 0..n {
        for j in 0..n {
            for k in 0..m {
                for l in 0..m {
                    out[i * m + k][j * m + l] = a[i][j].mul(b[k][l]);
                }
            }
        }
    }
    out
}

fn matmul(a: &Matrix, b: &Matrix) -> Matrix {
    let n = a.len();
    let mut out = vec![vec![C::ZERO; n]; n];
    for i in 0..n {
        for k in 0..n {
            if a[i][k].is_zero() {
                continue;
            }
            for j in 0..n {
                out[i][j] = out[i][j].add(a[i][k].mul(b[k][j]));
            }
        }
    }
    out
}

fn scale(a: &Matrix, s: C) -> Matrix {
    a.iter()
        .map(|r| r.iter().map(|x| x.mul(s)).collect())
        .collect()
}

fn identity(n: usize) -> Matrix {
    (0..n)
        .map(|i| {
            (0..n)
                .map(|j| if i == j { C::ONE } else { C::ZERO })
                .collect()
        })
        .collect()
}

fn madd(a: &Matrix, b: &Matrix) -> Matrix {
    a.iter()
        .zip(b)
        .map(|(r, s)| r.iter().zip(s).map(|(x, y)| x.add(*y)).collect())
        .collect()
}

/// The gamma matrices `g^a` in `D` dimensions, `gamma5`, the metric diagonal.
struct Clifford {
    gamma: Vec<Matrix>,
    g5: Matrix,
    eta: Vec<C>,
    spinor: usize,
}

fn clifford(d: usize) -> Clifford {
    let z = C::ZERO;
    let one = C::ONE;
    let s1 = vec![vec![z, one], vec![one, z]];
    let s2 = vec![vec![z, C::I.neg()], vec![C::I, z]];
    let s3 = vec![vec![one, z], vec![z, one.neg()]];
    let i2 = identity(2);
    let n = d / 2;
    let mut es = Vec::new();
    for k in 0..n {
        for s in [&s1, &s2] {
            let mut m: Matrix = vec![vec![one]];
            for j in 0..n {
                let f = if j < k {
                    &s3
                } else if j == k {
                    s
                } else {
                    &i2
                };
                m = kron(&m, f);
            }
            es.push(m);
        }
    }
    let gamma: Vec<Matrix> = (0..d)
        .map(|a| {
            if a == 0 {
                es[0].clone()
            } else {
                scale(&es[a], C::I)
            }
        })
        .collect();
    let eta: Vec<C> = (0..d)
        .map(|a| if a == 0 { one } else { one.neg() })
        .collect();
    let spinor = 1 << n;
    for a in 0..d {
        for b in 0..d {
            let ac = madd(&matmul(&gamma[a], &gamma[b]), &matmul(&gamma[b], &gamma[a]));
            let want = if a == b {
                scale(&identity(spinor), eta[a].add(eta[a]))
            } else {
                scale(&identity(spinor), z)
            };
            assert_eq!(ac, want, "Clifford relation {a} {b} in D = {d}");
        }
    }
    let g5 = scale(
        &matmul(&matmul(&gamma[0], &gamma[1]), &matmul(&gamma[2], &gamma[3])),
        C::I,
    );
    assert_eq!(matmul(&g5, &g5), identity(spinor), "gamma5^2 = 1");
    for (a, g) in gamma.iter().enumerate() {
        let lhs = matmul(&g5, g);
        let rhs = matmul(g, &g5);
        let want = if a < 4 { scale(&rhs, one.neg()) } else { rhs };
        assert_eq!(lhs, want, "gamma5 and gamma^{a}");
    }
    Clifford {
        gamma,
        g5,
        eta,
        spinor,
    }
}

/// A square root in `GF(p^2)` of an element of `GF(p)` (every one has one: `a^((p+1)/4)` if `a` is a square
/// mod `p`, else `i (-a)^((p+1)/4)`); the branch is fixed, so both files of a comparison take the same one.
/// Reached by the AUDIT reading only ([`conjugation_agreement`]); the deciding reading refuses every
/// non-integer power (`NotInClosedList`).
fn sqrt(z: C) -> Option<C> {
    if z.im != 0 {
        return None;
    }
    let r = powmod(z.re, (p() + 1) / 4);
    if mulmod(r, r) == z.re {
        return Some(C { re: r, im: 0 });
    }
    let r = powmod(submod(0, z.re), (p() + 1) / 4);
    let out = C { re: 0, im: r };
    (out.mul(out) == z).then_some(out)
}

/// `sqrt(3)` in `GF(p^2)`: `3` is not a square mod `p`, `-3` is, so `sqrt(3) = i sqrt(-3)`.
fn sqrt3() -> C {
    let m3 = submod(0, 3);
    let s = powmod(m3, (p() + 1) / 4);
    assert_eq!(mulmod(s, s), m3, "sqrt(-3)");
    let r = C::I.mul(C { re: s, im: 0 });
    assert_eq!(r.mul(r), C::int(3));
    r
}

/// SU(3): `T^a = lambda^a / 2`, `f^abc = -2 i tr([T^a, T^b] T^c)`, `d^abc = 2 tr({T^a, T^b} T^c)`.
struct Su3 {
    t: Vec<Matrix>,
    f: Vec<C>,
    d: Vec<C>,
}

fn su3() -> Su3 {
    let z = C::ZERO;
    let mut l = vec![vec![vec![z; 3]; 3]; 8];
    let (one, i) = (C::ONE, C::I);
    l[0][0][1] = one;
    l[0][1][0] = one;
    l[1][0][1] = i.neg();
    l[1][1][0] = i;
    l[2][0][0] = one;
    l[2][1][1] = one.neg();
    l[3][0][2] = one;
    l[3][2][0] = one;
    l[4][0][2] = i.neg();
    l[4][2][0] = i;
    l[5][1][2] = one;
    l[5][2][1] = one;
    l[6][1][2] = i.neg();
    l[6][2][1] = i;
    let r3 = sqrt3().inv().unwrap();
    l[7][0][0] = r3;
    l[7][1][1] = r3;
    l[7][2][2] = r3.mul(C::int(-2));
    let half = C::int(2).inv().unwrap();
    let t: Vec<Matrix> = l.iter().map(|m| scale(m, half)).collect();
    let tr = |m: &Matrix| (0..3).fold(C::ZERO, |acc, k| acc.add(m[k][k]));
    let mut f = vec![z; 512];
    let mut d = vec![z; 512];
    for a in 0..8 {
        for b in 0..8 {
            let ab = matmul(&t[a], &t[b]);
            let ba = matmul(&t[b], &t[a]);
            let comm = madd(&ab, &scale(&ba, one.neg()));
            let anti = madd(&ab, &ba);
            for c in 0..8 {
                f[a * 64 + b * 8 + c] = tr(&matmul(&comm, &t[c])).mul(C::int(-2).mul(i));
                d[a * 64 + b * 8 + c] = tr(&matmul(&anti, &t[c])).mul(C::int(2));
            }
        }
    }
    Su3 { t, f, d }
}

// ------------------------------------------------------------------------------------------ structure strings

fn split_top(text: &str, sep: char) -> Vec<String> {
    let (mut out, mut depth, mut cur) = (Vec::new(), 0i32, String::new());
    for c in text.chars() {
        match c {
            '(' => depth += 1,
            ')' => depth -= 1,
            _ => {}
        }
        if c == sep && depth == 0 {
            out.push(std::mem::take(&mut cur));
        } else {
            cur.push(c);
        }
    }
    out.push(cur);
    out
}

/// The refusal of a head this reader does not evaluate: by the name [`crate::closed_list::NO_RESULT_IN_THIS_READER`]
/// with its reason when the readers' table lists it for model values ([`crate::closed_list::NO_RESULT`]), else as
/// before.
fn head_refusal(kind: crate::closed_list::Kind, head: &str, text: &str) -> ReaderRefusal {
    let what = if kind == crate::closed_list::Kind::Colour {
        "colour"
    } else {
        "Lorentz"
    };
    match crate::closed_list::no_result(crate::closed_list::MODEL_VALUES, kind, head) {
        Some(why) => ReaderRefusal::new(
            ReaderRefusalKind::NoResultInThisReader,
            head,
            format!(
                "{}: {what} head {head} in {text:?}: {why}",
                crate::closed_list::NO_RESULT_IN_THIS_READER
            ),
        ),
        None => ReaderRefusal::new(
            ReaderRefusalKind::Unreadable,
            head,
            format!("{what} head {head} in {text:?}"),
        ),
    }
}

fn factors(text: &str) -> Result<Vec<(String, Vec<String>)>, ReaderRefusal> {
    let text = text.trim();
    if text.is_empty() || text == "1" {
        return Ok(Vec::new());
    }
    split_top(text, '*')
        .into_iter()
        .map(|f| {
            let f = f.trim();
            let open = f
                .find('(')
                .ok_or_else(|| format!("factor {f:?} of {text:?}"))?;
            if !f.ends_with(')') {
                return Err(format!("factor {f:?} of {text:?}").into());
            }
            let head = &f[..open];
            // a qualified head `ns::name` (`bmhv::bar`) is read whole; the evaluation refuses it by name
            if head.is_empty()
                || !head
                    .split("::")
                    .all(|p| !p.is_empty() && p.chars().all(|c| c.is_ascii_alphanumeric()))
            {
                return Err(format!("factor {f:?} of {text:?}").into());
            }
            let args = split_top(&f[open + 1..f.len() - 1], ',')
                .into_iter()
                .map(|a| a.trim().to_owned())
                .collect();
            Ok((head.to_owned(), args))
        })
        .collect()
}

/// (colour?, structure text, leg colours or leg count).
type StructureKey = (bool, String, Vec<i64>);

/// The numbers of one sample point: dimension, algebra, momenta, polarisations.
pub struct Point {
    d: usize,
    cl: Clifford,
    su3: std::rc::Rc<Su3>,
    rng: std::cell::RefCell<Rng>,
    pols: std::cell::RefCell<HashMap<(String, usize), Vec<C>>>,
    momenta: std::cell::RefCell<HashMap<usize, Vec<Vec<C>>>>,
    params: std::cell::RefCell<HashMap<String, C>>,
    structures: std::cell::RefCell<HashMap<StructureKey, C>>,
    seed: u64,
}

impl Point {
    fn new(d: usize, seed: u64, su3: std::rc::Rc<Su3>) -> Point {
        Point {
            d,
            cl: clifford(d),
            su3,
            rng: std::cell::RefCell::new(Rng::new(seed * 1000 + d as u64)),
            pols: Default::default(),
            momenta: Default::default(),
            params: Default::default(),
            structures: Default::default(),
            seed,
        }
    }

    fn pol(&self, key: String, n: usize) -> Vec<C> {
        self.pols
            .borrow_mut()
            .entry((key, n))
            .or_insert_with(|| (0..n).map(|_| self.rng.borrow_mut().element()).collect())
            .clone()
    }

    fn momenta(&self, legs: usize) -> Vec<Vec<C>> {
        self.momenta
            .borrow_mut()
            .entry(legs)
            .or_insert_with(|| {
                let mut ps: Vec<Vec<C>> = (0..legs.saturating_sub(1))
                    .map(|_| {
                        (0..self.d)
                            .map(|_| C::int(self.rng.borrow_mut().small()))
                            .collect()
                    })
                    .collect();
                // momentum conservation fixes the last leg's (none for a structure of no legs)
                if legs > 0 {
                    let last = (0..self.d)
                        .map(|a| ps.iter().fold(C::ZERO, |acc, p| acc.sub(p[a])))
                        .collect();
                    ps.push(last);
                }
                ps
            })
            .clone()
    }

    /// The value of a colour (`true`) or Lorentz structure of a rule with legs of these colours.
    fn structure(&self, colour: bool, text: &str, colours: &[i64]) -> Result<C, ReaderRefusal> {
        let key = (
            colour,
            text.to_owned(),
            if colour {
                colours.to_vec()
            } else {
                vec![colours.len() as i64]
            },
        );
        if let Some(v) = self.structures.borrow().get(&key) {
            return Ok(*v);
        }
        let v = if colour {
            colour_value(text, colours, self)?
        } else {
            // a structure is a sum of products, each with an optional exact number
            let mut v = C::ZERO;
            for term in split_top(text, '+') {
                let mut num = C::int(1);
                let mut rest = Vec::new();
                for f in split_top(&term, '*') {
                    // A leading minus is a SIGN (as model equivalence reads it), the rest the factor
                    let f = match f.trim().strip_prefix('-') {
                        Some(r) => {
                            num = num.mul(C::int(-1));
                            r.trim().to_owned()
                        }
                        None => f.trim().to_owned(),
                    };
                    if f.starts_with('(')
                        || f.starts_with(|c: char| c.is_ascii_digit())
                        || f.starts_with('\u{1d456}')
                    {
                        let x = evaluate(&f, false, false, &mut |n: &str, _| {
                            Err(format!("a name {n:?} in the number of {text:?}").into())
                        })?;
                        num = num.mul(x);
                    } else {
                        rest.push(f);
                    }
                }
                let product = if rest.is_empty() {
                    "1".to_owned()
                } else {
                    rest.join("*")
                };
                v = v.add(num.mul(lorentz_value(&product, colours.len(), self)?));
            }
            v
        };
        self.structures.borrow_mut().insert(key, v);
        Ok(v)
    }

    /// The shared value of an external parameter (no name is read by name; `ZERO`'s branch is gone, it is read
    /// from its declaration like every declared name).
    fn external(&self, name: &str, real: bool) -> C {
        *self
            .params
            .borrow_mut()
            .entry(name.to_owned())
            .or_insert_with(|| {
                let mut r = Rng::new(hash(name) ^ self.seed.wrapping_mul(0x51_7cc1_b727_220a));
                if real {
                    // s = 2 t / (1 + t^2): 1 - s^2 is a square, so a mixing angle's
                    // cosine sqrt(1 - s^2) is real and the mixing matrix unitary
                    let t = C {
                        re: r.next() % p(),
                        im: 0,
                    };
                    let den = C::ONE.add(t.mul(t)).inv().unwrap_or(C::ONE);
                    C::int(2).mul(t).mul(den)
                } else {
                    r.element()
                }
            })
    }

    /// An independent random element of `GF(p)` under a RESERVED spelling (the keys of the externals are declared
    /// names, which never contain `::`): a named indeterminate ([`crate::closed_list::RESERVED_PI`]), the file's
    /// epsilon by its role ([`crate::closed_list::RESERVED_EPSILON`]), a store's evanescent tag
    /// ([`crate::closed_list::RESERVED_EVANESCENT`]). The hard-coded branch for `pi`, `eps` and `eta` is gone (`eta`
    /// is not admitted).
    fn indeterminate(&self, name: &str) -> C {
        *self
            .params
            .borrow_mut()
            .entry(name.to_owned())
            .or_insert_with(|| {
                let mut r = Rng::new(hash(name) ^ self.seed.wrapping_mul(0x51_7cc1_b727_220a));
                C {
                    re: r.next() % p(),
                    im: 0,
                }
            })
    }
}

#[derive(Default)]
struct Ids {
    next: u32,
    named: HashMap<String, u32>,
}

impl Ids {
    fn fresh(&mut self) -> u32 {
        self.next += 1;
        self.next
    }
    fn named(&mut self, key: &str) -> (u32, bool) {
        if let Some(i) = self.named.get(key) {
            return (*i, false);
        }
        let i = self.fresh();
        self.named.insert(key.to_owned(), i);
        (i, true)
    }
}

fn leg_of(arg: &str) -> Option<usize> {
    let inner = arg.strip_prefix("idx(")?.strip_suffix(')')?;
    let (slot, leg) = inner.split_once(',')?;
    if slot.trim() != "1" {
        return None;
    }
    leg.trim().parse().ok()
}

fn lorentz_value(text: &str, legs: usize, pt: &Point) -> Result<C, ReaderRefusal> {
    let (d, s) = (pt.d, pt.cl.spinor);
    let ps = pt.momenta(legs);
    let mut ids = Ids::default();
    let mut ts: Vec<Tensor> = Vec::new();
    let mut lorentz_dummies: HashMap<String, Vec<u32>> = HashMap::new();
    // one slot: its index id and the component range it is restricted to
    let mut slot = |arg: &str,
                    lorentz: bool,
                    ts: &mut Vec<Tensor>|
     -> Result<(u32, Option<bool>), ReaderRefusal> {
        let (proj, arg) =
            if let Some(x) = arg.strip_prefix("Bar(").and_then(|x| x.strip_suffix(')')) {
                (Some(true), x)
            } else if let Some(x) = arg.strip_prefix("Hat(").and_then(|x| x.strip_suffix(')')) {
                (Some(false), x)
            } else {
                (None, arg)
            };
        if proj.is_some() && !lorentz {
            return Err(format!("Bar / Hat on a spinor slot in {text:?}").into());
        }
        if let Some(k) = leg_of(arg) {
            // an open index of a leg the rule has: never a polarisation drawn for a leg it does not have
            if k == 0 || k > legs {
                return Err(format!(
                    "open index {arg} in {text:?}: leg {k} is not a leg of the rule's {legs}"
                )
                .into());
            }
            let kind = if lorentz { "L" } else { "S" };
            let (id, new) = ids.named(&format!("leg{k}{kind}"));
            if new {
                let n = if lorentz { d } else { s };
                let v = pt.pol(format!("leg{k}{kind}"), n);
                ts.push(Tensor {
                    idx: vec![id],
                    dims: vec![n],
                    data: v,
                });
            }
            return Ok((id, proj));
        }
        // A label is read only with integer-literal arguments (the census shape), never by its prefix:
        // `dummy(bmhv::bar(1))` is refused by name, not keyed by its text
        for label in crate::closed_list::LABEL_HEADS {
            if let Some(inner) = arg
                .strip_prefix(*label)
                .and_then(|x| x.strip_prefix('('))
                .and_then(|x| x.strip_suffix(')'))
                && !inner.split(',').all(crate::closed_list::is_label_integer)
            {
                return Err(crate::closed_list::label_refusal(label, inner, text));
            }
        }
        if arg
            .strip_prefix("dummy(")
            .and_then(|x| x.strip_suffix(')'))
            .is_some_and(crate::closed_list::is_label_integer)
        {
            if lorentz {
                let id = ids.fresh();
                lorentz_dummies.entry(arg.to_owned()).or_default().push(id);
                return Ok((id, proj));
            }
            return Ok((ids.named(&format!("sd{arg}")).0, proj));
        }
        Err(format!("slot {arg:?} in {text:?}").into())
    };
    let restrict = |proj: Option<bool>, c: usize| match proj {
        Some(true) => c < 4,
        Some(false) => c >= 4,
        None => true,
    };
    for (head, a) in factors(text)? {
        // the arguments each head is read with; another count is refused by name, never read past its list
        let arity: Option<&[usize]> = match head.as_str() {
            "Metric" | "Gamma5" | "ProjM" | "ProjP" | "Identity" => Some(&[2][..]),
            "Gamma" => Some(&[3][..]),
            "P" => Some(&[1, 2][..]),
            _ => None,
        };
        if let Some(n) = arity
            && !n.contains(&a.len())
        {
            return Err(format!(
                "{head} with {} arguments in {text:?} (expected {n:?})",
                a.len()
            )
            .into());
        }
        match head.as_str() {
            "Metric" => {
                let (i1, p1) = slot(&a[0], true, &mut ts)?;
                let (i2, p2) = slot(&a[1], true, &mut ts)?;
                let eta = pt.cl.eta.clone();
                ts.push(Tensor::from_fn(vec![i1, i2], vec![d, d], |ix| {
                    if ix[0] == ix[1] && restrict(p1, ix[0]) && restrict(p2, ix[1]) {
                        eta[ix[0]]
                    } else {
                        C::ZERO
                    }
                }));
            }
            "P" => {
                let (i1, p1) = slot(&a[0], true, &mut ts)?;
                let k: usize = match a.get(1) {
                    Some(x) => x
                        .parse()
                        .map_err(|_| format!("momentum {x:?} in {text:?}"))?,
                    None => 1,
                };
                let p = k
                    .checked_sub(1)
                    .and_then(|i| ps.get(i))
                    .ok_or_else(|| format!("momentum of leg {k} in {text:?}"))?
                    .clone();
                ts.push(Tensor::from_fn(vec![i1], vec![d], |ix| {
                    if restrict(p1, ix[0]) {
                        p[ix[0]]
                    } else {
                        C::ZERO
                    }
                }));
            }
            "Gamma" => {
                let (l, pl) = slot(&a[0], true, &mut ts)?;
                let (s1, _) = slot(&a[1], false, &mut ts)?;
                let (s2, _) = slot(&a[2], false, &mut ts)?;
                let g = &pt.cl.gamma;
                ts.push(Tensor::from_fn(vec![l, s1, s2], vec![d, s, s], |ix| {
                    if restrict(pl, ix[0]) {
                        g[ix[0]][ix[1]][ix[2]]
                    } else {
                        C::ZERO
                    }
                }));
            }
            "Gamma5" | "ProjM" | "ProjP" | "Identity" => {
                let (s1, _) = slot(&a[0], false, &mut ts)?;
                let (s2, _) = slot(&a[1], false, &mut ts)?;
                let id = identity(s);
                let half = C::int(2).inv().unwrap();
                let m = match head.as_str() {
                    "Gamma5" => pt.cl.g5.clone(),
                    "ProjM" => scale(&madd(&id, &scale(&pt.cl.g5, C::int(-1))), half),
                    "ProjP" => scale(&madd(&id, &pt.cl.g5), half),
                    _ => id,
                };
                ts.push(Tensor::from_fn(vec![s1, s2], vec![s, s], |ix| {
                    m[ix[0]][ix[1]]
                }));
            }
            "Epsilon" if a.len() == 4 => {
                let mut ix4 = Vec::new();
                for x in &a {
                    ix4.push(slot(x, true, &mut ts)?);
                }
                let idx: Vec<u32> = ix4.iter().map(|x| x.0).collect();
                // each slot's Bar / Hat restriction (it was dropped, so a hatted slot read as a barred one; eps has
                // barred components only, so a hatted slot gives zero, as the exact reader)
                let projs: Vec<Option<bool>> = ix4.iter().map(|x| x.1).collect();
                ts.push(Tensor::from_fn(idx, vec![d; 4], |ix| {
                    if ix.iter().any(|&c| c >= 4)
                        || ix.iter().zip(&projs).any(|(&c, &p)| !restrict(p, c))
                    {
                        return C::ZERO;
                    }
                    let mut sign = 1i64;
                    for i in 0..4 {
                        for j in i + 1..4 {
                            if ix[i] == ix[j] {
                                return C::ZERO;
                            }
                            if ix[i] > ix[j] {
                                sign = -sign;
                            }
                        }
                    }
                    // the file's Epsilon = file_sign * eps (eps^{0123} = +1 on these contravariant
                    // components): THE function of the convention
                    C::int(sign * feynkit_model::levi_civita::file_sign())
                }));
            }
            // four slots, or refused by name: another arity built a tensor whose slots and components disagree
            "Epsilon" => {
                return Err(format!(
                    "Epsilon with {} arguments in {text:?} (expected 4)",
                    a.len()
                )
                .into());
            }
            other => return Err(head_refusal(crate::closed_list::Kind::Lorentz, other, text)),
        }
    }
    for (dname, occ) in lorentz_dummies {
        if occ.len() != 2 {
            return Err(format!(
                "Lorentz dummy {dname} occurs {} times in {text:?}",
                occ.len()
            )
            .into());
        }
        let eta = pt.cl.eta.clone();
        ts.push(Tensor::from_fn(occ, vec![d, d], |ix| {
            if ix[0] == ix[1] { eta[ix[0]] } else { C::ZERO }
        }));
    }
    Ok(contract(ts))
}

fn colour_value(text: &str, colours: &[i64], pt: &Point) -> Result<C, ReaderRefusal> {
    // Every colour argument checked BY REPRESENTATION against the leg codes before anything is evaluated
    // (`multiplet_check::colour_arguments`, the check of `ufo_colour`): no leg outside the rule, no leg of another
    // representation (its polarisation of one dimension was contracted in a slot of another) a head this reader does
    // not evaluate is refused first, by its own name, as the evaluation below refuses it (`lab`: NoResultInThisReader
    // by the readers' table); `colour_arguments` reads such a head as Unreadable
    for (head, _) in factors(text)? {
        if !matches!(head.as_str(), "T" | "f" | "d" | "Identity") {
            return Err(head_refusal(crate::closed_list::Kind::Colour, &head, text));
        }
    }
    crate::multiplet_check::colour_arguments(text, colours)?;
    let mut ids = Ids::default();
    let mut ts: Vec<Tensor> = Vec::new();
    let su3 = pt.su3.clone();
    let mut slot = |arg: &str, dim: usize, ts: &mut Vec<Tensor>| -> Result<u32, ReaderRefusal> {
        let k: i64 = arg
            .parse()
            .map_err(|_| format!("colour slot {arg:?} in {text:?}"))?;
        if k > 0 {
            let (id, new) = ids.named(&format!("leg{k}"));
            if new {
                ts.push(Tensor {
                    idx: vec![id],
                    dims: vec![dim],
                    data: pt.pol(format!("col{k}"), dim),
                });
            }
            Ok(id)
        } else {
            Ok(ids.named(&format!("d{k}")).0)
        }
    };
    for (head, a) in factors(text)? {
        match head.as_str() {
            "T" => {
                let i = [
                    slot(&a[0], 8, &mut ts)?,
                    slot(&a[1], 3, &mut ts)?,
                    slot(&a[2], 3, &mut ts)?,
                ];
                let t = &su3.t;
                ts.push(Tensor::from_fn(i.to_vec(), vec![8, 3, 3], |ix| {
                    t[ix[0]][ix[1]][ix[2]]
                }));
            }
            "f" | "d" => {
                let mut i = Vec::new();
                for x in &a {
                    i.push(slot(x, 8, &mut ts)?);
                }
                let tab = if head == "f" { &su3.f } else { &su3.d };
                ts.push(Tensor::from_fn(i, vec![8, 8, 8], |ix| {
                    tab[ix[0] * 64 + ix[1] * 8 + ix[2]]
                }));
            }
            "Identity" => {
                // A leg past the rule's legs is refused by name (it indexed `colours`: a panic)
                let dims: BTreeSet<usize> = a
                    .iter()
                    .filter_map(|x| x.parse::<i64>().ok())
                    .filter(|&k| k > 0)
                    .map(|k| {
                        usize::try_from(k - 1)
                            .ok()
                            .and_then(|i| colours.get(i))
                            .map(|c| c.unsigned_abs() as usize)
                            .ok_or_else(|| {
                                ReaderRefusal::new(
                                    ReaderRefusalKind::ColourArgument,
                                    format!("Identity leg {k}"),
                                    format!(
                                        "{}: Identity names leg {k} in {text:?}; the rule has {} legs",
                                        crate::multiplet_check::COLOUR_ARGUMENT,
                                        colours.len()
                                    ),
                                )
                            })
                    })
                    .collect::<Result<_, _>>()?;
                let dim = match dims.len() {
                    0 => 3,
                    1 => *dims.iter().next().unwrap(),
                    _ => return Err(format!("Identity of two representations in {text:?}").into()),
                };
                let i = [slot(&a[0], dim, &mut ts)?, slot(&a[1], dim, &mut ts)?];
                ts.push(Tensor::from_fn(i.to_vec(), vec![dim, dim], |ix| {
                    if ix[0] == ix[1] { C::ONE } else { C::ZERO }
                }));
            }
            other => return Err(head_refusal(crate::closed_list::Kind::Colour, other, text)),
        }
    }
    Ok(contract(ts))
}

// ------------------------------------------------------------------------------------------ couplings

struct Parser<'a> {
    chars: Vec<char>,
    pos: usize,
    text: &'a str,
    /// Inside an odd number of `complexconjugate(...)`: the text read is conjugated term by term.
    conj: bool,
    /// The AUDIT reading ([`conjugation_agreement`] only): radicals, `complexconjugate` and `exp` are read by the
    /// rule for radicals. Otherwise (every zero-deciding path) a non-integer power, a function head and a number
    /// spelled otherwise are refused `NotInClosedList` ([`crate::closed_list`]).
    audit: bool,
}

/// A name's value: `(name, conjugated)`.
type Lookup<'l> = dyn FnMut(&str, bool) -> Result<C, ReaderRefusal> + 'l;

impl Parser<'_> {
    fn peek(&self) -> Option<char> {
        self.chars.get(self.pos).copied()
    }
    fn eat(&mut self, c: char) -> bool {
        if self.peek() == Some(c) {
            self.pos += 1;
            true
        } else {
            false
        }
    }
    fn err(&self, what: &str) -> ReaderRefusal {
        ReaderRefusal::unreadable(format!("{what} at {} in {:?}", self.pos, self.text))
    }
    /// THE ONE named refusal of the closed list ([`crate::closed_list::NOT_IN_CLOSED_LIST`]); typed.
    fn refuse(&self, what: &str) -> ReaderRefusal {
        ReaderRefusal::new(
            ReaderRefusalKind::NotInClosedList,
            what,
            format!(
                "{}: {what} at {} in {:?} (the deciding reading; refused)",
                crate::closed_list::NOT_IN_CLOSED_LIST,
                self.pos,
                self.text
            ),
        )
    }
}

/// The value of a coupling or parameter expression, or of its complex conjugate (`conj`: the expression conjugated
/// term by term), in the deciding reading (the closed list) or, `audit`, the audit reading.
fn evaluate(text: &str, conj: bool, audit: bool, lookup: &mut Lookup) -> Result<C, ReaderRefusal> {
    let mut p = Parser {
        chars: text.chars().filter(|c| !c.is_whitespace()).collect(),
        pos: 0,
        text,
        conj,
        audit,
    };
    let v = sum(&mut p, lookup)?;
    if p.pos != p.chars.len() {
        return Err(p.err("trailing text"));
    }
    Ok(v)
}

/// `𝑖`, conjugated inside a `complexconjugate`.
fn unit_i(p: &Parser) -> C {
    if p.conj { C::I.neg() } else { C::I }
}

fn sum(p: &mut Parser, lookup: &mut Lookup) -> Result<C, ReaderRefusal> {
    let mut v = if p.eat('-') {
        product(p, lookup)?.neg()
    } else {
        p.eat('+');
        product(p, lookup)?
    };
    loop {
        if p.eat('+') {
            v = v.add(product(p, lookup)?);
        } else if p.eat('-') {
            v = v.sub(product(p, lookup)?);
        } else {
            return Ok(v);
        }
    }
}

fn product(p: &mut Parser, lookup: &mut Lookup) -> Result<C, ReaderRefusal> {
    let mut v = power(p, lookup)?;
    loop {
        if p.eat('*') {
            v = v.mul(power(p, lookup)?);
        } else if p.eat('/') {
            let d = power(p, lookup)?;
            v = v.mul(d.inv().ok_or_else(|| p.err("division by zero"))?);
        } else {
            return Ok(v);
        }
    }
}

fn power(p: &mut Parser, lookup: &mut Lookup) -> Result<C, ReaderRefusal> {
    let start = p.pos;
    let base = primary(p, lookup)?;
    let radicand: String = p.chars[start..p.pos].iter().collect();
    if !p.eat('^') {
        return Ok(base);
    }
    let paren = p.eat('(');
    let neg = p.eat('-');
    let int = |p: &mut Parser| -> Result<i64, ReaderRefusal> {
        let start = p.pos;
        while p.peek().is_some_and(|c| c.is_ascii_digit()) {
            p.pos += 1;
        }
        let digits: String = p.chars[start..p.pos].iter().collect();
        if !p.audit && digits.len() > 1 && digits.starts_with('0') {
            return Err(p.refuse(&format!("the integer spelled {digits:?}")));
        }
        digits.parse().map_err(|_| p.err("integer exponent"))
    };
    let mut e = int(p)?;
    let half = if p.eat('/') {
        // A non-integer power is outside the closed list (`fn sqrt` and the radical rule's radicand rules: the
        // audit only)
        if !p.audit {
            return Err(p.refuse("a non-integer power"));
        }
        match int(p)? {
            2 => true,
            q => return Err(p.err(&format!("exponent with denominator {q}"))),
        }
    } else {
        false
    };
    if neg {
        e = -e;
    }
    if paren && !p.eat(')') {
        return Err(p.err("')' after the exponent"));
    }
    let base = if half {
        // Conjugated, the radical of the conjugated radicand (`base` is already conjugated): the principal branch's
        // identity, exact unless the radicand is a negative real. A radicand of numbers only is read: with a minus
        // sign its sign is not read, and it is refused; one with names is a positive real (the models' convention)
        if p.conj
            && radicand.contains('-')
            && !radicand
                .chars()
                .any(|c| c.is_ascii_alphabetic() || c == '_' || c == '\u{1d456}')
        {
            return Err(p.err(&format!(
                "the conjugate of the square root of {radicand:?}, a number with a minus sign (its sign is not read; refused)"
            )));
        }
        sqrt(base).ok_or_else(|| p.err("the square root of a non-real number"))?
    } else {
        base
    };
    base.pow(e).ok_or_else(|| p.err("zero to a negative power"))
}

fn primary(p: &mut Parser, lookup: &mut Lookup) -> Result<C, ReaderRefusal> {
    if p.eat('-') {
        return Ok(power(p, lookup)?.neg());
    }
    if p.eat('(') {
        let v = sum(p, lookup)?;
        if !p.eat(')') {
            return Err(p.err("')'"));
        }
        return Ok(v);
    }
    if p.eat('𝑖') {
        return Ok(unit_i(p));
    }
    let c = p.peek().ok_or_else(|| p.err("unexpected end"))?;
    if c.is_ascii_digit() {
        let start = p.pos;
        while p.peek().is_some_and(|c| c.is_ascii_digit()) {
            p.pos += 1;
        }
        if p.peek() == Some('.') {
            return Err(p.refuse("a decimal number"));
        }
        let digits: String = p.chars[start..p.pos].iter().collect();
        if !p.audit && digits.len() > 1 && digits.starts_with('0') {
            return Err(p.refuse(&format!("the integer spelled {digits:?}")));
        }
        let mut v = C::ZERO;
        for ch in digits.chars() {
            v = v
                .mul(C::int(10))
                .add(C::int(ch.to_digit(10).unwrap() as i64));
        }
        if p.eat('𝑖') {
            v = v.mul(unit_i(p));
        }
        return Ok(v);
    }
    if c.is_ascii_alphabetic() || c == '_' {
        let start = p.pos;
        while p
            .peek()
            .is_some_and(|c| c.is_ascii_alphanumeric() || c == '_')
        {
            p.pos += 1;
        }
        let name: String = p.chars[start..p.pos].iter().collect();
        if p.eat('(') {
            // A function head is outside the closed list (`complexconjugate`, `exp` and the Cayley transform: the
            // audit only)
            if !p.audit {
                return Err(p.refuse(&format!("the function head {name}")));
            }
            // The argument of `complexconjugate` is read conjugated term by term (a nested one undoes it); the
            // conjugate is never taken of the VALUE
            let conjugate = name == "complexconjugate";
            if conjugate {
                p.conj = !p.conj;
            }
            let arg = sum(p, lookup);
            if conjugate {
                p.conj = !p.conj;
            }
            let arg = arg?;
            if !p.eat(')') {
                return Err(p.err("')' after a function argument"));
            }
            return match name.as_str() {
                "complexconjugate" => Ok(arg),
                // exp(i t), t real: the Cayley transform (1 + i t)/(1 - i t), of norm 1
                // (its conjugate is its inverse, as for a phase; conjugated, the argument is -i t)
                "exp" if arg.re == 0 => {
                    let t = C { re: arg.im, im: 0 };
                    let up = C::ONE.add(C::I.mul(t));
                    let down = C::ONE.sub(C::I.mul(t));
                    Ok(up.mul(down.inv().ok_or_else(|| p.err("exp: 1 + t^2 = 0"))?))
                }
                other => Err(p.err(&format!("function {other}"))),
            };
        }
        return lookup(&name, p.conj);
    }
    Err(p.err(&format!("unexpected {c:?}")))
}

/// The parameters of one file at one point: externals shared, internals from their expressions.
struct FileParams<'a> {
    internal: HashMap<String, &'a Value>,
    real: BTreeSet<String>,
    /// (name, conjugated) -> value
    cache: HashMap<(String, bool), C>,
    /// Every parameter's name (the declared symbols).
    declared: BTreeSet<String>,
    /// The file's epsilon, read from the file ([`crate::closed_list::declared`]).
    epsilon: Option<String>,
    /// The audit reading ([`conjugation_agreement`] only).
    audit: bool,
}

impl<'a> FileParams<'a> {
    /// A parameter whose name is missing, not a string or `""` is refused by name (before: a panic on the internal
    /// and real external ones, the others skipped).
    fn new(doc: &'a Value) -> Result<Self, ReaderRefusal> {
        let mut internal = HashMap::new();
        let mut real = BTreeSet::new();
        let mut declared = BTreeSet::new();
        for p in doc["parameters"].as_array().into_iter().flatten() {
            let n = required_member(p, "name", "a parameter")?;
            if p["nature"] == "internal" {
                internal.insert(n.to_owned(), p);
            }
            if p["nature"] == "external" && p["parameter_type"] == "real" {
                real.insert(n.to_owned());
            }
            declared.insert(n.to_owned());
        }
        Ok(FileParams {
            internal,
            real,
            cache: HashMap::new(),
            declared,
            epsilon: crate::closed_list::declared(doc)
                .ok()
                .and_then(|d| d.epsilon),
            audit: false,
        })
    }

    /// The AUDIT reading of a file ([`conjugation_agreement`] only; it decides nothing).
    fn audit(doc: &'a Value) -> Result<Self, ReaderRefusal> {
        Ok(FileParams {
            audit: true,
            ..FileParams::new(doc)?
        })
    }

    /// The value of the file's epsilon (its name read from the file; its value by its role, the reserved spelling).
    fn epsilon_value(&self, pt: &Point) -> Result<C, ReaderRefusal> {
        match &self.epsilon {
            Some(_) => Ok(pt.indeterminate(crate::closed_list::RESERVED_EPSILON)),
            None => Err(ReaderRefusal::new(
                ReaderRefusalKind::NotInClosedList,
                "the epsilon",
                format!(
                    "{}: a Laurent block and no epsilon declared by the file (refused)",
                    crate::closed_list::NOT_IN_CLOSED_LIST
                ),
            )),
        }
    }

    /// A parameter's value, or its conjugate (`conj`): an external one's value (a real one lies in `GF(p)`, which
    /// the Frobenius map fixes; a complex one's conjugate is the Frobenius image of its random value), an
    /// internal one's expression read conjugated.
    fn value(
        &mut self,
        name: &str,
        pt: &Point,
        depth: usize,
        conj: bool,
    ) -> Result<C, ReaderRefusal> {
        let key = (name.to_owned(), conj);
        if let Some(v) = self.cache.get(&key) {
            return Ok(*v);
        }
        if depth > 64 {
            return Err(format!("parameter {name}: recursion too deep").into());
        }
        let Some(p) = self.internal.get(name).copied() else {
            // A declared external parameter; the named indeterminates and the file's epsilon, by name, each held under
            // its reserved spelling; any other name in the audit reading only (the deciding reading refuses it: the
            // closed list)
            let v = if self.declared.contains(name) {
                pt.external(name, self.real.contains(name))
            } else if let Some(r) = crate::closed_list::reserved_indeterminate(name) {
                pt.indeterminate(r)
            } else if self.epsilon.as_deref() == Some(name) {
                pt.indeterminate(crate::closed_list::RESERVED_EPSILON)
            } else if self.audit {
                pt.external(name, false)
            } else {
                return Err(ReaderRefusal::new(
                    ReaderRefusalKind::NotInClosedList,
                    name,
                    format!(
                        "{}: the undeclared name {name} (the deciding reading; refused)",
                        crate::closed_list::NOT_IN_CLOSED_LIST
                    ),
                ));
            };
            return Ok(if conj { v.conj() } else { v });
        };
        let v = if let Some(e) = p["expression"].as_str() {
            self.expr_in(e, pt, depth + 1, conj)?
        } else {
            return Err(format!("internal parameter {name} without an expression").into());
        };
        self.cache.insert(key, v);
        Ok(v)
    }

    fn expr(&mut self, text: &str, pt: &Point, depth: usize) -> Result<C, ReaderRefusal> {
        self.expr_in(text, pt, depth, false)
    }

    fn expr_in(
        &mut self,
        text: &str,
        pt: &Point,
        depth: usize,
        conj: bool,
    ) -> Result<C, ReaderRefusal> {
        let audit = self.audit;
        let mut lookup = |n: &str, c: bool| self.value(n, pt, depth, c);
        evaluate(text, conj, audit, &mut lookup)
    }
}

// ------------------------------------------------------------------------------------------ groups

type Key = (String, Vec<String>);

struct Cell<'a> {
    colour: String,
    lorentz: String,
    coupling: &'a Value,
}

struct Groups<'a> {
    cells: BTreeMap<Key, Vec<Cell<'a>>>,
    meta: BTreeMap<Key, BTreeSet<String>>,
    legs: BTreeMap<Key, Vec<i64>>,
    /// The file's admission under the closed list.
    admission: crate::closed_list::Admission,
}

/// A vertex rule's list `member`, refused by name when missing or not a list.
fn rule_list<'a>(r: &'a Value, member: &str, place: &str) -> Result<&'a Vec<Value>, ReaderRefusal> {
    r[member]
        .as_array()
        .ok_or_else(|| missing_field(place, member, "missing or not a list"))
}

fn groups<'a>(doc: &'a Value, keep: &dyn Fn(&Key) -> bool) -> Result<Groups<'a>, ReaderRefusal> {
    // THE CLOSED LIST, on the file's original syntax, before anything is read or sampled
    let admission = crate::closed_list::admit_model(doc)?;
    // Names (and structures) read with the closed list's refusal by name, never unwrapped
    let lor: HashMap<&str, &str> = doc["lorentz_structures"]
        .as_array()
        .ok_or("no lorentz_structures")?
        .iter()
        .map(|l| {
            let name = required_member(l, "name", "a Lorentz structure")?;
            Ok((
                name,
                required_member(l, "structure", &format!("Lorentz structure {name}"))?,
            ))
        })
        .collect::<Result<_, ReaderRefusal>>()?;
    let cpl: HashMap<&str, &Value> = doc["couplings"]
        .as_array()
        .ok_or("no couplings")?
        .iter()
        .map(|c| Ok((required_member(c, "name", "a coupling")?, c)))
        .collect::<Result<_, ReaderRefusal>>()?;
    let colour_of: HashMap<&str, i64> = doc["particles"]
        .as_array()
        .ok_or("no particles")?
        .iter()
        .map(|p| {
            let name = required_member(p, "name", "a particle")?;
            // `color` is REQUIRED, an integer (the loader's `ParticleDefinition::color`, feynkit-model model.rs:106,
            // no default): missing or of another type is refused by name (it read as 1, a singlet)
            let colour = p.get("color").and_then(Value::as_i64).ok_or_else(|| {
                missing_field(
                    &format!("particle {name}"),
                    "color",
                    "missing or not an integer",
                )
            })?;
            Ok((name, colour))
        })
        .collect::<Result<_, ReaderRefusal>>()?;
    let mut out = Groups {
        cells: BTreeMap::new(),
        meta: BTreeMap::new(),
        legs: BTreeMap::new(),
        admission,
    };
    for r in doc["vertex_rules"].as_array().ok_or("no vertex_rules")? {
        // Every member read here refused by name when missing or of another type (before: unwraps, a panic on a
        // malformed file)
        let place = format!("vertex rule {}", r["name"]);
        let parts: Vec<String> = rule_list(r, "particles", &place)?
            .iter()
            .map(|x| required_text(x, "particles", &place).map(str::to_owned))
            .collect::<Result<_, _>>()?;
        // `operator` is the loader's `Option<String>` (feynkit-model model.rs:254, serde default): absent or null is
        // its DECLARED "no operator" (read ""); a present value that is no text is refused by name (it read as "")
        let op = match r.get("operator") {
            None | Some(Value::Null) => "",
            Some(v) => v
                .as_str()
                .ok_or_else(|| missing_field(&place, "operator", "not a text"))?,
        };
        let key = (op.to_owned(), parts.clone());
        if !keep(&key) {
            continue;
        }
        let colours: Vec<i64> = parts
            .iter()
            .map(|p| {
                colour_of
                    .get(p.as_str())
                    .copied()
                    .ok_or(format!("particle {p}"))
            })
            .collect::<Result<_, _>>()?;
        out.legs.insert(key.clone(), colours);
        out.meta.entry(key.clone()).or_default().insert(format!(
            "{} {} {}",
            r["loop_order"], r["role"], r["grassmann_order"]
        ));
        let cols = rule_list(r, "color_structures", &place)?;
        let lors = rule_list(r, "lorentz_structures", &place)?;
        let cells = out.cells.entry(key.clone()).or_default();
        for (i, row) in rule_list(r, "couplings", &place)?.iter().enumerate() {
            let row = row.as_array().ok_or_else(|| {
                missing_field(&format!("{place} row {i}"), "couplings", "not a list")
            })?;
            for (j, g) in row.iter().enumerate() {
                // A null cell is the declared absence of a coupling; "" or a cell of another type is refused by
                // name (it was skipped here and read coup[""] in model equivalence)
                if g.is_null() {
                    continue;
                }
                let g = required_text(
                    g,
                    "couplings",
                    &format!("vertex rule {} cell ({i}, {j})", r["name"]),
                )?;
                let colour = cols
                    .get(i)
                    .ok_or_else(|| format!("{place}: no colour structure {i}"))?;
                let ln = lors
                    .get(j)
                    .ok_or_else(|| format!("{place}: no Lorentz structure {j}"))?;
                let ln = required_text(ln, "lorentz_structures", &place)?;
                cells.push(Cell {
                    colour: required_text(colour, "color_structures", &place)?.to_owned(),
                    lorentz: (*lor
                        .get(ln)
                        .ok_or_else(|| format!("{place}: unknown Lorentz structure {ln}"))?)
                    .to_owned(),
                    coupling: cpl.get(g).copied().ok_or(format!("coupling {g}"))?,
                });
            }
        }
    }
    Ok(out)
}

/// The outcome of a comparison.
#[derive(Clone, Debug, Default)]
pub struct Comparison {
    /// (operator) -> (comparisons, non-zero, failed)
    pub per_operator: BTreeMap<String, (usize, usize, usize)>,
    pub failures: Vec<String>,
    /// The (operator, particles) groups that failed (meta or value).
    pub failed_keys: BTreeSet<(String, Vec<String>)>,
    pub groups_a: usize,
    pub groups_b: usize,
    /// The sample points `(D, seed)` of the comparison's domain, never empty (an empty domain is refused).
    pub domain: Vec<(usize, u64)>,
    /// Per (operator, particles) group, the points of the domain at which BOTH values were computed: the
    /// evidence of a visit ([`Comparison::examined`]).
    pub visits: Visits,
    /// [`crate::closed_list::PI_STATEMENT`] when a file compared (or the store's side) reads a named
    /// indeterminate, verbatim; `None` otherwise.
    pub statement: Option<&'static str>,
}

/// Per (operator, particles) group, the sample points `(D, seed)` at which it was visited.
pub type Visits = BTreeMap<(String, Vec<String>), BTreeSet<(usize, u64)>>;

impl Comparison {
    pub fn compared(&self) -> usize {
        self.per_operator.values().map(|x| x.0).sum()
    }
    pub fn nonzero(&self) -> usize {
        self.per_operator.values().map(|x| x.1).sum()
    }
    /// Whether the group `k` was EXAMINED: both files' values computed at every point of the comparison's
    /// domain (a non-empty one). A group without this evidence is never equal ([`FamilyComparison::outcomes`]).
    pub fn examined(&self, k: &(String, Vec<String>)) -> bool {
        !self.domain.is_empty()
            && self
                .visits
                .get(k)
                .is_some_and(|v| self.domain.iter().all(|pt| v.contains(pt)))
    }
    /// The evidence of a visit per claimed group: the first group of `keys` that was not examined
    /// ([`Comparison::examined`]) is refused by name.
    ///
    /// # Errors
    ///
    /// `UnvisitedGroup` naming the group, the domain and the points it was visited at.
    pub fn check_visits<'k>(
        &self,
        keys: impl IntoIterator<Item = &'k (String, Vec<String>)>,
    ) -> Result<(), ReaderRefusal> {
        for k in keys {
            if !self.examined(k) {
                return Err(ReaderRefusal::new(
                    ReaderRefusalKind::UnvisitedGroup,
                    format!("{k:?}"),
                    format!(
                        "UnvisitedGroup: the group {k:?} claimed by the comparison was not evaluated at every point of its domain {:?} (visited at {:?}) (refused)",
                        self.domain,
                        self.visits.get(k)
                    ),
                ));
            }
        }
        Ok(())
    }
}

/// The sample points `(D, seed)` of a comparison's domain. An empty list of dimensions or of seeds examines nothing
/// (an empty loop finds no failure) and is refused.
///
/// # Errors
///
/// `EmptyDomain` naming the dimensions and seeds given.
fn domain(dims: &[usize], seeds: &[u64]) -> Result<Vec<(usize, u64)>, ReaderRefusal> {
    if dims.is_empty() || seeds.is_empty() {
        return Err(ReaderRefusal::new(
            ReaderRefusalKind::EmptyDomain,
            format!("dimensions {dims:?}, seeds {seeds:?}"),
            format!(
                "EmptyDomain: a comparison at dimensions {dims:?} and seeds {seeds:?} examines no sample point (refused)"
            ),
        ));
    }
    Ok(dims
        .iter()
        .flat_map(|&d| seeds.iter().map(move |&s| (d, s)))
        .collect())
}

/// What a comparison looks at.
pub struct Scope<'a> {
    pub dims: &'a [usize],
    pub seeds: &'a [u64],
    /// operators compared (all if `None`)
    pub operators: Option<&'a [&'a str]>,
    /// only the (operator, particles) groups present in file `a`
    pub groups_of_a: bool,
}

/// Group sums of two written files compared by value.
///
/// # Errors
///
/// `EmptyDomain` (no dimension or no seed); `UnvisitedGroup` (a group of either file without the evidence of
/// its visits); a file this reader cannot evaluate.
pub fn compare(a: &Value, b: &Value, scope: &Scope) -> Result<Comparison, ReaderRefusal> {
    domain(scope.dims, scope.seeds)?;
    let op_ok = |k: &Key| scope.operators.is_none_or(|o| o.contains(&k.0.as_str()));
    let ga = groups(a, &op_ok)?;
    let gb = if scope.groups_of_a {
        let keys: BTreeSet<Key> = ga.cells.keys().cloned().collect();
        groups(b, &|k: &Key| keys.contains(k))?
    } else {
        groups(b, &op_ok)?
    };
    compare_groups(a, b, &ga, &gb, scope.dims, scope.seeds)
}

/// The (operator, particles) groups `keys` of two written files compared by vertex value, in
/// `D = 4, 6, 8` on two sample sets (seeds 1, 2): every group summed over its coupling-order classes,
/// its (loop order, role, Grassmann order) compared; [`Comparison::failed_keys`] names the groups that
/// differ.
///
/// # Errors
///
/// A file this reader cannot evaluate.
pub fn compare_keys(
    a: &Value,
    b: &Value,
    keys: &BTreeSet<(String, Vec<String>)>,
) -> Result<Comparison, ReaderRefusal> {
    let keep = |k: &Key| keys.contains(k);
    let ga = groups(a, &keep)?;
    let gb = groups(b, &keep)?;
    compare_groups(a, b, &ga, &gb, &[4, 6, 8], &[1, 2])
}

/// Sets this thread's modulus to a prime of [`companion_family`] until dropped (the previous one comes back).
struct ModulusGuard(u64);

impl ModulusGuard {
    fn set(q: u64) -> Self {
        let before = p();
        MODULUS.with(|m| m.set(q));
        Self(before)
    }
}

impl Drop for ModulusGuard {
    fn drop(&mut self) {
        MODULUS.with(|m| m.set(self.0));
    }
}

/// [`compare`] in every field of [`companion_family`] (M13 (A)'s faithful family): per field, in the family's order,
/// its name, prime and comparison. A group is equal only where it is equal in every field
/// ([`FamilyComparison::outcomes`]).
///
/// # Errors
///
/// `EmptyDomain` (before any field); [`compare`]'s refusals; a file this reader cannot evaluate (in any field).
pub fn compare_in_family(
    a: &Value,
    b: &Value,
    scope: &Scope,
) -> Result<FamilyComparison, ReaderRefusal> {
    domain(scope.dims, scope.seeds)?;
    let mut per_field = Vec::new();
    for (name, q) in companion_family() {
        let _modulus = ModulusGuard::set(q);
        per_field.push((name.to_owned(), q, compare(a, b, scope)?));
    }
    Ok(FamilyComparison { per_field })
}

/// The result of [`compare_in_family`].
pub struct FamilyComparison {
    /// Per field of [`companion_family`], in its order: (name, prime, comparison).
    pub per_field: Vec<(String, u64, Comparison)>,
}

impl FamilyComparison {
    /// Per group of `keys`: per field of the family, `true` when the group was EXAMINED there (both values computed at
    /// every point of the field's domain, [`Comparison::examined`]) AND is EQUAL there (it is not among that field's
    /// failed groups). A group that was not examined is never called equal.
    pub fn outcomes(
        &self,
        keys: &BTreeSet<(String, Vec<String>)>,
    ) -> BTreeMap<(String, Vec<String>), Vec<bool>> {
        keys.iter()
            .map(|k| {
                (
                    k.clone(),
                    self.per_field
                        .iter()
                        .map(|(_, _, c)| c.examined(k) && !c.failed_keys.contains(k))
                        .collect(),
                )
            })
            .collect()
    }
}

/// The (operator, particles) groups [`compare`] compares for `scope`: the union of both files' groups (a consumer's
/// obligations, computed from the two files before the comparison).
///
/// # Errors
///
/// A file this reader cannot read.
pub fn compared_groups(
    a: &Value,
    b: &Value,
    scope: &Scope,
) -> Result<BTreeSet<(String, Vec<String>)>, ReaderRefusal> {
    let op_ok = |k: &Key| scope.operators.is_none_or(|o| o.contains(&k.0.as_str()));
    let ga = groups(a, &op_ok)?;
    let gb = if scope.groups_of_a {
        let keys: BTreeSet<Key> = ga.cells.keys().cloned().collect();
        groups(b, &|k: &Key| keys.contains(k))?
    } else {
        groups(b, &op_ok)?
    };
    Ok(ga.cells.keys().chain(gb.cells.keys()).cloned().collect())
}

fn compare_groups(
    a: &Value,
    b: &Value,
    ga: &Groups<'_>,
    gb: &Groups<'_>,
    dims: &[usize],
    seeds: &[u64],
) -> Result<Comparison, ReaderRefusal> {
    let mut out = Comparison {
        groups_a: ga.cells.len(),
        groups_b: gb.cells.len(),
        domain: domain(dims, seeds)?,
        ..Default::default()
    };
    let mut admission = ga.admission.clone();
    admission.join(&gb.admission);
    out.statement = admission.statement();
    for (k, m) in &ga.meta {
        if let Some(n) = gb.meta.get(k)
            && m != n
        {
            out.failures.push(format!(
                "{k:?}: (loop order, role, Grassmann order) {m:?} vs {n:?}"
            ));
            out.failed_keys.insert(k.clone());
        }
    }
    let keys: BTreeSet<&Key> = ga.cells.keys().chain(gb.cells.keys()).collect();
    let su3 = std::rc::Rc::new(su3());
    for &d in dims {
        for &seed in seeds {
            let pt = Point::new(d, seed, su3.clone());
            let mut fa = FileParams::new(a)?;
            let mut fb = FileParams::new(b)?;
            for k in &keys {
                let mut vals = Vec::new();
                for (fp, g) in [(&mut fa, ga), (&mut fb, gb)] {
                    let mut tot = C::ZERO;
                    let Some(cells) = g.cells.get(*k) else {
                        vals.push(tot);
                        continue;
                    };
                    let colours = &g.legs[*k];
                    for c in cells {
                        let text = c.coupling["expression"]
                            .as_str()
                            .ok_or("coupling without expression")?;
                        let cv = fp.expr(text, &pt, 0)?;
                        // A Laurent block is null or absent (the declared absence: the loader's `laurent:
                        // Option<LaurentDefinition>`, feynkit-model model.rs) or an object whose `terms` is an
                        // object of texts (`LaurentDefinition::terms`, feynkit-model model/laurent.rs:18); another
                        // shape is refused by name (it was skipped by `filter(is_object)`, or unwrapped: a panic)
                        let place = format!("coupling {}", c.coupling["name"]);
                        if let Some(l) = c.coupling.get("laurent").filter(|l| !l.is_null()) {
                            let terms =
                                l.get("terms").and_then(Value::as_object).ok_or_else(|| {
                                    missing_field(
                                        &place,
                                        "laurent.terms",
                                        "missing or not an object",
                                    )
                                })?;
                            // The file's epsilon, by its name read from the file
                            let var = fp.epsilon_value(&pt)?;
                            let mut s = C::ZERO;
                            for (n, t) in terms {
                                let n: i64 = n.parse().map_err(|_| format!("laurent key {n}"))?;
                                let t =
                                    required_text(t, "laurent.terms", &format!("{place} key {n}"))?;
                                let p = var.pow(n).ok_or_else(|| {
                                    format!(
                                        "{place}: the epsilon to the power {n} has no value (zero)"
                                    )
                                })?;
                                s = s.add(fp.expr(t, &pt, 0)?.mul(p));
                            }
                            if s != cv {
                                out.failures.push(format!(
                                    "{k:?}: the laurent block of {} disagrees with its expression",
                                    c.coupling["name"]
                                ));
                                // the group fails (every failure is a group's, by its key)
                                out.failed_keys.insert((*k).clone());
                            }
                        }
                        let v = cv
                            .mul(pt.structure(true, &c.colour, colours)?)
                            .mul(pt.structure(false, &c.lorentz, colours)?);
                        tot = tot.add(v);
                    }
                    vals.push(tot);
                }
                // The evidence of the visit: both values computed at this point
                out.visits
                    .entry((*k).clone())
                    .or_default()
                    .insert((d, seed));
                let st = out.per_operator.entry(k.0.clone()).or_default();
                st.0 += 1;
                if !vals[0].is_zero() || !vals[1].is_zero() {
                    st.1 += 1;
                }
                if vals[0] != vals[1] {
                    st.2 += 1;
                    out.failed_keys.insert((*k).clone());
                    out.failures
                        .push(format!("D = {d}, seed {seed}: {} {:?}", k.0, k.1));
                }
            }
        }
    }
    // Every claimed group (of either file) carries the evidence of its visits
    out.check_visits(keys.iter().copied())?;
    Ok(out)
}

/// Every (operator, particles) group of a file.
pub fn group_keys(doc: &Value) -> BTreeSet<(String, Vec<String>)> {
    groups(doc, &|_| true)
        .map(|g| g.cells.keys().cloned().collect())
        .unwrap_or_default()
}

/// Two written files equal by value on the given operators (all if `None`),
/// in `D = 4, 6, 8` on two sample sets; returns the comparison (printed).
pub fn assert_same_values(
    a: &Value,
    b: &Value,
    operators: Option<&[&str]>,
    what: &str,
) -> Comparison {
    let c = compare(
        a,
        b,
        &Scope {
            dims: &[4, 6, 8],
            seeds: &[1, 2],
            operators,
            groups_of_a: false,
        },
    )
    .unwrap_or_else(|e| panic!("{what}: {e}"));
    println!(
        "{what}: groups {} / {}, comparisons {}, non-zero {}, failures {} {:?}",
        c.groups_a,
        c.groups_b,
        c.compared(),
        c.nonzero(),
        c.failures.len(),
        c.per_operator
    );
    assert!(
        c.failures.is_empty(),
        "{what}: {:#?}",
        &c.failures[..c.failures.len().min(12)]
    );
    assert!(c.nonzero() > 0, "{what}: nothing non-zero compared");
    c
}

// ------------------------------------------------------------------------------------------ the store side
//
// The printed rules of a written file tied to the functionals they are written from. A vertex function `V` of the
// package (`crate::rules::vertex_rule` of a store entry, of the model's tree action or of a `b_d` image) is
// evaluated HERE, at the same points as the file's rules (the same momenta, polarisations and parameter values of
// a `Point`), directly from its package heads: no printed Lorentz or colour structure, no coupling cell, no
// component expansion of the writer is read. The file side is this module's value reader of the printed rules.
// The conventions used on the store side are the documented ones of the vocabulary (`crate::functional::Heads`)
// and of the format (`crate::writer`: rule = `i V`, colour `T(a, i, jb)` = the package's `T(a, jb, i)`, `f(a, c,
// b)` = the package's `f(a, b, c)`, `P(mu, k)` = `p(k, mu)` incoming), the SU(2) components those of the model
// (`crate::groups`: `T = sigma / 2`, Pauli order, `f = eps`, `epsf(0, 1) = +1`), and the particles' components
// those the file declares in its reverse map.

/// A vertex function of the package compared with a file's printed rules ([`compare_with_vertices`]). Made only by
/// [`ExpectedVertex::new`] under a store's admission (a private member records the store's sha256).
pub struct ExpectedVertex {
    /// The operator of the file (`deltaS2`, `S0`, `bd_DeltaS1`, ...).
    pub operator: String,
    /// The legs of `V` (fields and labels per slot, momenta `1..n`).
    pub legs: Vec<crate::functional::Leg>,
    /// `V` per Laurent key `(r, e)`: a rule's value is `i sum_keys eta^r eps^e V_key`.
    pub keys: Vec<((u32, i32), symbolica::atom::Atom)>,
    /// The Grassmann parity of every leg.
    pub parities: Vec<bool>,
    /// The loop order of the operator.
    pub loop_order: i64,
    /// The roles a printed rule of this operator may carry.
    pub roles: Vec<String>,
    /// The sha256 of the admitted store this vertex was made under (private: [`ExpectedVertex::new`] is the one way
    /// to an expected vertex).
    store_sha256: String,
}

impl ExpectedVertex {
    /// An expected vertex made under the admitted `store`: it records the store's sha256
    /// ([`crate::closed_list::AdmittedStore::sha256`]), and [`compare_with_vertices`] refuses it under any other
    /// store's admission ([`crate::closed_list::STORE_MISMATCH`]). CHECKED: the token this vertex was made under is the
    /// token of the comparison. NOT CHECKED: that the values given here (`keys`, `legs`, ...) are those of the store's
    /// entries; the caller derives them from the store it admitted (`model2.rs` `store_values_inner`).
    #[must_use]
    pub fn new(
        store: &crate::closed_list::AdmittedStore,
        operator: String,
        legs: Vec<crate::functional::Leg>,
        keys: Vec<((u32, i32), symbolica::atom::Atom)>,
        parities: Vec<bool>,
        loop_order: i64,
        roles: Vec<String>,
    ) -> Self {
        ExpectedVertex {
            operator,
            legs,
            keys,
            parities,
            loop_order,
            roles,
            store_sha256: store.sha256().to_owned(),
        }
    }

    /// The sha256 of the admitted store this vertex was made under.
    #[must_use]
    pub fn store_sha256(&self) -> &str {
        &self.store_sha256
    }
}

#[derive(Clone, Debug)]
enum SArg {
    Lor(String),
    Spin(String),
    Group {
        key: String,
        factor: String,
        adj: bool,
    },
    Int(i64),
}

#[derive(Clone, Debug)]
struct STerm {
    num: (
        symbolica::domains::rational::Rational,
        symbolica::domains::rational::Rational,
    ),
    scalars: Vec<(String, i64)>,
    funs: Vec<(String, Vec<SArg>)>,
}

fn rational_c(q: &symbolica::domains::rational::Rational) -> Result<C, ReaderRefusal> {
    let digits = |s: String| -> Result<C, ReaderRefusal> {
        let (neg, body) = match s.strip_prefix('-') {
            Some(b) => (true, b.to_owned()),
            None => (false, s),
        };
        let mut r: u128 = 0;
        for ch in body.chars() {
            let d = ch
                .to_digit(10)
                .ok_or_else(|| format!("the integer {body}"))?;
            r = (r * 10 + u128::from(d)) % u128::from(p());
        }
        let c = C {
            re: r as u64,
            im: 0,
        };
        Ok(if neg { c.neg() } else { c })
    };
    let n = digits(q.numerator().to_string())?;
    let d = digits(q.denominator().to_string())?;
    Ok(n.mul(d.inv().ok_or("a denominator divisible by p")?))
}

fn parse_arg(v: symbolica::atom::AtomView) -> Result<SArg, ReaderRefusal> {
    use crate::functional::{LabelKind, heads, label_factor, label_kind};
    use symbolica::atom::{AtomCore, AtomView};
    if let AtomView::Num(_) = v
        && let Ok(n) = v.to_canonical_string().parse::<i64>()
    {
        return Ok(SArg::Int(n));
    }
    let key = v.to_canonical_string();
    match label_kind(v) {
        Some(LabelKind::Lorentz) => Ok(SArg::Lor(key)),
        Some(LabelKind::Spinor) => Ok(SArg::Spin(key)),
        Some(LabelKind::Adjoint) | Some(LabelKind::Fundamental) => {
            let factor = label_factor(v).ok_or_else(|| format!("no factor in {key}"))?;
            let adj = matches!(v, AtomView::Fun(f) if f.get_symbol() == heads().adj);
            Ok(SArg::Group { key, factor, adj })
        }
        _ => Err(format!("the argument {key}").into()),
    }
}

/// The terms of a vertex function, split once: number, scalar factors, tensor heads with their arguments.
fn split_terms(value: &symbolica::atom::Atom) -> Result<Vec<STerm>, ReaderRefusal> {
    use symbolica::atom::{AtomCore, AtomView};
    let expanded = value.expand();
    let terms: Vec<AtomView> = match expanded.as_view() {
        AtomView::Add(a) => a.iter().collect(),
        AtomView::Num(n) if n.is_zero() => Vec::new(),
        v => vec![v],
    };
    let mut out = Vec::new();
    for t in terms {
        let factors: Vec<AtomView> = match t {
            AtomView::Mul(m) => m.iter().collect(),
            v => vec![v],
        };
        let mut term = STerm {
            num: (
                symbolica::domains::rational::Rational::from(1),
                symbolica::domains::rational::Rational::from(0),
            ),
            scalars: Vec::new(),
            funs: Vec::new(),
        };
        for fa in factors {
            match fa {
                AtomView::Num(n) => {
                    let (re, im) = match n.get_coeff_view() {
                        symbolica::coefficient::CoefficientView::Natural(a, b, c, d) => (
                            symbolica::domains::rational::Rational::from((a, b)),
                            symbolica::domains::rational::Rational::from((c, d)),
                        ),
                        symbolica::coefficient::CoefficientView::Large(re, im) => {
                            (re.to_rat(), im.to_rat())
                        }
                        _ => return Err(format!("the number {fa}").into()),
                    };
                    let (a, b) = term.num.clone();
                    term.num = (
                        a.clone() * re.clone() - b.clone() * im.clone(),
                        a * im + b * re,
                    );
                }
                AtomView::Var(v) => term.scalars.push((scalar_name(v.get_symbol()), 1)),
                AtomView::Pow(p) => {
                    let (b, e) = p.get_base_exp();
                    let AtomView::Var(v) = b else {
                        return Err(format!("the power {fa}").into());
                    };
                    let e: i64 = e
                        .to_canonical_string()
                        .parse()
                        .map_err(|_| format!("the exponent of {fa}"))?;
                    term.scalars.push((scalar_name(v.get_symbol()), e));
                }
                AtomView::Fun(f) => {
                    let head = f.get_symbol().get_stripped_name().to_owned();
                    let args = f.iter().map(parse_arg).collect::<Result<Vec<_>, _>>()?;
                    term.funs.push((head, args));
                }
                _ => return Err(format!("the factor {fa}").into()),
            }
        }
        out.push(term);
    }
    Ok(out)
}

/// The name a store's scalar symbol is read under (by its NAMESPACE, never by a stripped name): Symbolica's `𝜋` the
/// named indeterminate `pi` ([`crate::closed_list::named_indeterminate`], the ONE place) under its reserved spelling;
/// the store's dimension `feynkit_renorm::d` [`crate::closed_list::RESERVED_DIMENSION`]; a parameter
/// `feynkit_renorm_param::<name>` or `feynkit_renorm_cparam::<name>` the declared name `<name>` (a named
/// indeterminate's name excepted); any other symbol its full name, with `::`, which no declared name is (the deciding
/// reading refuses it).
fn scalar_name(s: symbolica::atom::Symbol) -> String {
    if let Some(n) = crate::closed_list::named_indeterminate(s) {
        return crate::closed_list::reserved_indeterminate(n)
            .unwrap_or_default()
            .to_owned();
    }
    let full = s.get_name();
    if full == format!("{}::d", crate::functional::NAMESPACE) {
        return crate::closed_list::RESERVED_DIMENSION.to_owned();
    }
    // a real parameter or a complex one (`crate::functional`'s two parameter namespaces): the declared name
    let parameter = [
        crate::functional::PARAMETER_NAMESPACE,
        crate::functional::COMPLEX_PARAMETER_NAMESPACE,
    ]
    .iter()
    .find_map(|ns| full.strip_prefix(ns).and_then(|r| r.strip_prefix("::")));
    match parameter {
        Some(n) if !crate::closed_list::NAMED_INDETERMINATES.contains(&n) => n.to_owned(),
        _ => full.to_owned(),
    }
}

/// The value of one term at a point: the leg labels bound to the polarisations of the point (Lorentz, spinor,
/// colour) or to the fixed component of a component layout (SU(2) here).
#[allow(clippy::too_many_arguments)]
fn term_value(
    t: &STerm,
    legs: &HashMap<String, (usize, usize)>,
    fixed: &[Vec<Option<usize>>],
    group_n: &HashMap<String, usize>,
    nlegs: usize,
    pt: &Point,
    scalar: &mut dyn FnMut(&str) -> Result<C, ReaderRefusal>,
) -> Result<C, ReaderRefusal> {
    let (d, s) = (pt.d, pt.cl.spinor);
    let mut v = rational_c(&t.num.0)?.add(C::I.mul(rational_c(&t.num.1)?));
    for (name, e) in &t.scalars {
        let x = scalar(name)?;
        v = v.mul(
            x.pow(*e)
                .ok_or_else(|| format!("{name}^{e}: zero to a negative power"))?,
        );
    }
    let ps = pt.momenta(nlegs);
    let mut ids = Ids::default();
    let mut ts: Vec<Tensor> = Vec::new();
    let mut lorentz_dummies: HashMap<String, Vec<u32>> = HashMap::new();
    let eta = pt.cl.eta.clone();
    // a Lorentz slot: (id); a leg label gets the leg's polarisation once, a dummy one id per occurrence
    let mut lor = |key: &str, ids: &mut Ids, ts: &mut Vec<Tensor>| -> u32 {
        if let Some(&(k, _)) = legs.get(key) {
            let (id, new) = ids.named(&format!("L{key}"));
            if new {
                ts.push(Tensor {
                    idx: vec![id],
                    dims: vec![d],
                    data: pt.pol(format!("leg{}L", k + 1), d),
                });
            }
            id
        } else {
            let id = ids.fresh();
            lorentz_dummies.entry(key.to_owned()).or_default().push(id);
            id
        }
    };
    let spin = |key: &str, ids: &mut Ids, ts: &mut Vec<Tensor>| -> u32 {
        let (id, new) = ids.named(&format!("S{key}"));
        if new && let Some(&(k, _)) = legs.get(key) {
            ts.push(Tensor {
                idx: vec![id],
                dims: vec![s],
                data: pt.pol(format!("leg{}S", k + 1), s),
            });
        }
        id
    };
    // a group slot: (id, dimension); the leg's fixed component or its colour polarisation
    let group = |key: &str,
                 factor: &str,
                 adj: bool,
                 ids: &mut Ids,
                 ts: &mut Vec<Tensor>|
     -> Result<(u32, usize), ReaderRefusal> {
        let n = *group_n
            .get(factor)
            .ok_or_else(|| format!("the gauge factor {factor}"))?;
        let dim = if adj { n * n - 1 } else { n };
        let (id, new) = ids.named(&format!("G{key}"));
        if new && let Some(&(k, slot)) = legs.get(key) {
            match fixed[k].get(slot).copied().flatten() {
                Some(c) => {
                    if c >= dim {
                        return Err(format!("component {c} of a {dim}-dimensional slot").into());
                    }
                    ts.push(Tensor::from_fn(vec![id], vec![dim], |ix| {
                        if ix[0] == c { C::ONE } else { C::ZERO }
                    }));
                }
                None => ts.push(Tensor {
                    idx: vec![id],
                    dims: vec![dim],
                    data: pt.pol(format!("col{}", k + 1), dim),
                }),
            }
        }
        Ok((id, dim))
    };
    let restrict = |kind: &str, c: usize| match kind {
        "bar" => c < 4,
        "hat" => c >= 4,
        _ => true,
    };
    let half = C::int(2).inv().unwrap();
    for (head, a) in &t.funs {
        let lor_arg = |i: usize| match a.get(i) {
            Some(SArg::Lor(k)) => Ok(k.clone()),
            other => Err(ReaderRefusal::unreadable(format!(
                "{head}: argument {i} {other:?}"
            ))),
        };
        let spin_arg = |i: usize| match a.get(i) {
            Some(SArg::Spin(k)) => Ok(k.clone()),
            other => Err(ReaderRefusal::unreadable(format!(
                "{head}: argument {i} {other:?}"
            ))),
        };
        let int_arg = |i: usize| match a.get(i) {
            Some(SArg::Int(k)) => Ok(*k),
            other => Err(ReaderRefusal::unreadable(format!(
                "{head}: argument {i} {other:?}"
            ))),
        };
        match head.as_str() {
            "g" | "gbar" | "ghat" => {
                let kind = &head[1..];
                let (i1, i2) = (
                    lor(&lor_arg(0)?, &mut ids, &mut ts),
                    lor(&lor_arg(1)?, &mut ids, &mut ts),
                );
                let e = eta.clone();
                ts.push(Tensor::from_fn(vec![i1, i2], vec![d, d], |ix| {
                    if ix[0] == ix[1] && restrict(kind, ix[0]) {
                        e[ix[0]]
                    } else {
                        C::ZERO
                    }
                }));
            }
            "p" => {
                let k = int_arg(0)? as usize;
                let i1 = lor(&lor_arg(1)?, &mut ids, &mut ts);
                let p = ps
                    .get(k - 1)
                    .ok_or_else(|| format!("momentum {k}"))?
                    .clone();
                ts.push(Tensor {
                    idx: vec![i1],
                    dims: vec![d],
                    data: p,
                });
            }
            "sp" | "spbar" | "sphat" => {
                let kind = &head[2..];
                let (k, l) = (int_arg(0)? as usize, int_arg(1)? as usize);
                let (pk, pl) = (
                    ps.get(k - 1).ok_or("momentum")?,
                    ps.get(l - 1).ok_or("momentum")?,
                );
                let mut x = C::ZERO;
                for c in 0..d {
                    if restrict(kind, c) {
                        x = x.add(eta[c].mul(pk[c]).mul(pl[c]));
                    }
                }
                v = v.mul(x);
            }
            "eps" => {
                let mut idx = Vec::new();
                for i in 0..4 {
                    idx.push(lor(&lor_arg(i)?, &mut ids, &mut ts));
                }
                // the package's eps^{0123} = +1 (contravariant components; the file's Epsilon is file_sign times it)
                ts.push(Tensor::from_fn(idx, vec![d; 4], |ix| {
                    if ix.iter().any(|&c| c >= 4) {
                        return C::ZERO;
                    }
                    let mut sign = 1i64;
                    for i in 0..4 {
                        for j in i + 1..4 {
                            if ix[i] == ix[j] {
                                return C::ZERO;
                            }
                            if ix[i] > ix[j] {
                                sign = -sign;
                            }
                        }
                    }
                    C::int(sign)
                }));
            }
            "gamma" | "gammabar" | "gammahat" => {
                let kind = &head[5..];
                let l = lor(&lor_arg(0)?, &mut ids, &mut ts);
                let (s1, s2) = (
                    spin(&spin_arg(1)?, &mut ids, &mut ts),
                    spin(&spin_arg(2)?, &mut ids, &mut ts),
                );
                let g = &pt.cl.gamma;
                ts.push(Tensor::from_fn(vec![l, s1, s2], vec![d, s, s], |ix| {
                    if restrict(kind, ix[0]) {
                        g[ix[0]][ix[1]][ix[2]]
                    } else {
                        C::ZERO
                    }
                }));
            }
            "gamma5" | "PL" | "PR" => {
                let (s1, s2) = (
                    spin(&spin_arg(0)?, &mut ids, &mut ts),
                    spin(&spin_arg(1)?, &mut ids, &mut ts),
                );
                let id = identity(s);
                let m = match head.as_str() {
                    "gamma5" => pt.cl.g5.clone(),
                    "PL" => scale(&madd(&id, &scale(&pt.cl.g5, C::int(-1))), half),
                    _ => scale(&madd(&id, &pt.cl.g5), half),
                };
                ts.push(Tensor::from_fn(vec![s1, s2], vec![s, s], |ix| {
                    m[ix[0]][ix[1]]
                }));
            }
            "delta" => match (a.first(), a.get(1)) {
                (Some(SArg::Spin(x)), Some(SArg::Spin(y))) => {
                    let (i1, i2) = (spin(x, &mut ids, &mut ts), spin(y, &mut ids, &mut ts));
                    ts.push(Tensor::from_fn(vec![i1, i2], vec![s, s], |ix| {
                        if ix[0] == ix[1] { C::ONE } else { C::ZERO }
                    }));
                }
                (
                    Some(SArg::Group {
                        key: x,
                        factor,
                        adj,
                    }),
                    Some(SArg::Group { key: y, .. }),
                ) => {
                    let (i1, dim) = group(x, factor, *adj, &mut ids, &mut ts)?;
                    let (i2, _) = group(y, factor, *adj, &mut ids, &mut ts)?;
                    ts.push(Tensor::from_fn(vec![i1, i2], vec![dim, dim], |ix| {
                        if ix[0] == ix[1] { C::ONE } else { C::ZERO }
                    }));
                }
                (Some(SArg::Lor(x)), Some(SArg::Lor(y))) => {
                    let (i1, i2) = (lor(x, &mut ids, &mut ts), lor(y, &mut ids, &mut ts));
                    let e = eta.clone();
                    ts.push(Tensor::from_fn(vec![i1, i2], vec![d, d], |ix| {
                        if ix[0] == ix[1] { e[ix[0]] } else { C::ZERO }
                    }));
                }
                other => return Err(format!("delta of {other:?}").into()),
            },
            "T" | "f" | "dsym" | "epsf" => {
                let mut slots = Vec::new();
                let mut factor = String::new();
                for x in a {
                    let SArg::Group {
                        key,
                        factor: fa,
                        adj,
                    } = x
                    else {
                        return Err(format!("{head}: a non-group argument {x:?}").into());
                    };
                    factor = fa.clone();
                    slots.push(group(key, fa, *adj, &mut ids, &mut ts)?);
                }
                let n = group_n[&factor];
                let idx: Vec<u32> = slots.iter().map(|x| x.0).collect();
                let dims: Vec<usize> = slots.iter().map(|x| x.1).collect();
                let tensor = match (head.as_str(), n) {
                    // colour, printed natively: the file's T(a, i, jb) is the package's T(a, jb, i), the file's
                    // f(a, c, b) the package's f(a, b, c) (crate::writer)
                    ("T", 3) => {
                        let tt = &pt.su3.t;
                        Tensor::from_fn(idx, dims, |ix| tt[ix[0]][ix[2]][ix[1]])
                    }
                    ("f", 3) => {
                        let tab = &pt.su3.f;
                        Tensor::from_fn(idx, dims, |ix| tab[ix[0] * 64 + ix[2] * 8 + ix[1]])
                    }
                    ("dsym", 3) => {
                        let tab = &pt.su3.d;
                        Tensor::from_fn(idx, dims, |ix| tab[ix[0] * 64 + ix[1] * 8 + ix[2]])
                    }
                    // SU(2) in components: T = sigma / 2 (Pauli order), f = eps, d = 0, epsf(0, 1) = +1
                    ("T", 2) => {
                        let sig = pauli();
                        Tensor::from_fn(idx, dims, |ix| sig[ix[0]][ix[1]][ix[2]].mul(half))
                    }
                    ("f", 2) => Tensor::from_fn(idx, dims, |ix| C::int(levi3(ix[0], ix[1], ix[2]))),
                    ("dsym", 2) => Tensor::from_fn(idx, dims, |_| C::ZERO),
                    ("epsf", 2) => Tensor::from_fn(idx, dims, |ix| match (ix[0], ix[1]) {
                        (0, 1) => C::ONE,
                        (1, 0) => C::int(-1),
                        _ => C::ZERO,
                    }),
                    _ => return Err(format!("the group head {head} of SU({n})").into()),
                };
                ts.push(tensor);
            }
            other => return Err(format!("the head {other}").into()),
        }
    }
    for (dname, occ) in lorentz_dummies {
        if occ.len() != 2 {
            return Err(format!("the Lorentz label {dname} occurs {} times", occ.len()).into());
        }
        let e = eta.clone();
        ts.push(Tensor::from_fn(occ, vec![d, d], |ix| {
            if ix[0] == ix[1] { e[ix[0]] } else { C::ZERO }
        }));
    }
    Ok(v.mul(contract(ts)))
}

fn levi3(a: usize, b: usize, c: usize) -> i64 {
    match (a, b, c) {
        (0, 1, 2) | (1, 2, 0) | (2, 0, 1) => 1,
        (0, 2, 1) | (2, 1, 0) | (1, 0, 2) => -1,
        _ => 0,
    }
}

/// The Pauli matrices `sigma_1, sigma_2, sigma_3` (the model's order for SU(2)).
fn pauli() -> Vec<Matrix> {
    let (z, o, i) = (C::ZERO, C::ONE, C::I);
    vec![
        vec![vec![z, o], vec![o, z]],
        vec![vec![z, i.neg()], vec![i, z]],
        vec![vec![o, z], vec![z, o.neg()]],
    ]
}

/// The particles of a file: name -> (field, fixed component per slot), from `extensions.hepkit_renorm.reverse_map`.
fn particle_table(
    doc: &Value,
) -> Result<BTreeMap<String, (String, BTreeMap<usize, usize>)>, ReaderRefusal> {
    let rm = doc
        .pointer("/extensions/hepkit_renorm/reverse_map/particles")
        .and_then(Value::as_object)
        .ok_or("no reverse map of the particles")?;
    let mut out = BTreeMap::new();
    for (name, r) in rm {
        let field = r["field"]
            .as_str()
            .ok_or_else(|| format!("particle {name} without field"))?;
        let mut comps = BTreeMap::new();
        for c in r["components"].as_array().into_iter().flatten() {
            let (Some(s), Some(k)) = (c[0].as_u64(), c[1].as_u64()) else {
                return Err(format!("particle {name}: a component {c}").into());
            };
            comps.insert(s as usize, k as usize);
        }
        out.insert(name.clone(), (field.to_owned(), comps));
    }
    Ok(out)
}

/// Every printed rule group of the given operators compared by value with the package's vertex functions:
/// per expected vertex every particle tuple of its fields (identical fields: a permutation the file writes
/// stands for the others), per file group of these operators without an expected vertex the value zero.
/// Metadata: loop order, role (one of the expected roles) and Grassmann order (the odd legs, 0-based) of every
/// covered group. `substitutions`: scalar values by name taken before the file's (the gauge parameter).
///
/// `store`: the store whose entries `expected` was made from, ADMITTED by the closed list
/// ([`crate::closed_list::admit_store_file`]): no comparison of a store's vertices without the store's closed list.
/// The token binds the compared store: every `expected` must have been made by [`ExpectedVertex::new`] under THIS
/// token (the store's sha256, compared before anything is read); one made under another store's token is refused
/// [`crate::closed_list::STORE_MISMATCH`], naming its operator. Not checked here: that `expected`'s values are
/// those of the store's entries (see [`ExpectedVertex::new`]).
#[allow(clippy::too_many_lines)]
pub fn compare_with_vertices(
    store: &crate::closed_list::AdmittedStore,
    doc: &Value,
    expected: &[ExpectedVertex],
    group_n: &HashMap<String, usize>,
    substitutions: &HashMap<String, (i64, i64)>,
    dims: &[usize],
    seeds: &[u64],
) -> Result<Comparison, ReaderRefusal> {
    // The store's side only through its admission. The token binds the compared store: every expected vertex was
    // made under THIS admission (its sha256), else refused by name before anything is read
    if let Some(e) = expected.iter().find(|e| e.store_sha256 != store.sha256()) {
        return Err(ReaderRefusal::new(
            ReaderRefusalKind::StoreMismatch,
            e.operator.clone(),
            format!(
                "{}: the expected vertex of {} was made under the store {}, not under the admitted store {} of this comparison",
                crate::closed_list::STORE_MISMATCH,
                e.operator,
                e.store_sha256,
                store.sha256()
            ),
        ));
    }
    // A non-empty domain, before anything is read
    let points = domain(dims, seeds)?;
    let ops: BTreeSet<&str> = expected.iter().map(|e| e.operator.as_str()).collect();
    let g = groups(doc, &|k: &Key| ops.contains(k.0.as_str()))?;
    let table = particle_table(doc)?;
    let mut out = Comparison {
        groups_a: g.cells.len(),
        domain: points,
        ..Default::default()
    };
    // the tuples to evaluate: (key, expected index or none, fixed components per leg)
    type Job = (Key, Option<usize>, Vec<Vec<Option<usize>>>);
    let mut jobs: Vec<Job> = Vec::new();
    let mut covered: BTreeSet<Key> = BTreeSet::new();
    for (ix, e) in expected.iter().enumerate() {
        let per_leg: Vec<Vec<&String>> = e
            .legs
            .iter()
            .map(|l| {
                table
                    .iter()
                    .filter(|(_, (f, _))| *f == l.field)
                    .map(|(n, _)| n)
                    .collect()
            })
            .collect();
        if per_leg.iter().any(Vec::is_empty) {
            return Err(format!(
                "{}: a field of {:?} has no particle in the file",
                e.operator,
                e.legs.iter().map(|l| &l.field).collect::<Vec<_>>()
            )
            .into());
        }
        let mut tuples: Vec<Vec<&String>> = vec![Vec::new()];
        for opts in &per_leg {
            tuples = tuples
                .into_iter()
                .flat_map(|t| {
                    opts.iter().map(move |o| {
                        let mut u = t.clone();
                        u.push(*o);
                        u
                    })
                })
                .collect();
        }
        for t in tuples {
            let names: Vec<String> = t.iter().map(|s| (*s).clone()).collect();
            let key = (e.operator.clone(), names.clone());
            // identical fields: the permutations of their particles
            let same: Vec<Vec<usize>> = {
                let mut by: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
                for (k, l) in e.legs.iter().enumerate() {
                    by.entry(l.field.as_str()).or_default().push(k);
                }
                by.into_values().filter(|v| v.len() > 1).collect()
            };
            let present = g.cells.contains_key(&key);
            let permuted_present = !present && {
                // any permutation within groups of identical fields that the file has
                let mut found = false;
                let n = names.len();
                let mut perm: Vec<usize> = (0..n).collect();
                let mut all: Vec<Vec<usize>> = Vec::new();
                fn rec(
                    k: usize,
                    groups: &[Vec<usize>],
                    perm: &mut Vec<usize>,
                    all: &mut Vec<Vec<usize>>,
                ) {
                    if k == groups.len() {
                        all.push(perm.clone());
                        return;
                    }
                    let gidx = groups[k].clone();
                    let mut p = gidx.clone();
                    // every permutation of the positions of group k (Heap's algorithm on a copy)
                    let mut c = vec![0usize; p.len()];
                    let apply = |p: &[usize], perm: &mut Vec<usize>| {
                        for (a, b) in gidx.iter().zip(p) {
                            perm[*a] = *b;
                        }
                    };
                    apply(&p, perm);
                    rec(k + 1, groups, perm, all);
                    let mut i = 0;
                    while i < p.len() {
                        if c[i] < i {
                            if i % 2 == 0 {
                                p.swap(0, i);
                            } else {
                                p.swap(c[i], i);
                            }
                            apply(&p, perm);
                            rec(k + 1, groups, perm, all);
                            c[i] += 1;
                            i = 0;
                        } else {
                            c[i] = 0;
                            i += 1;
                        }
                    }
                }
                rec(0, &same, &mut perm, &mut all);
                for p in all {
                    let permuted: Vec<String> = p.iter().map(|&k| names[k].clone()).collect();
                    if permuted != names && g.cells.contains_key(&(e.operator.clone(), permuted)) {
                        found = true;
                        break;
                    }
                }
                found
            };
            if permuted_present {
                continue;
            }
            let fixed: Vec<Vec<Option<usize>>> = e
                .legs
                .iter()
                .zip(&names)
                .map(|(l, n)| {
                    let comps = &table[n].1;
                    (0..l.labels.len())
                        .map(|s| comps.get(&s).copied())
                        .collect()
                })
                .collect();
            if present {
                covered.insert(key.clone());
                // metadata
                let odd: Vec<usize> = e
                    .parities
                    .iter()
                    .enumerate()
                    .filter(|(_, p)| **p)
                    .map(|(k, _)| k)
                    .collect();
                let odd = serde_json::json!(odd).to_string();
                for m in &g.meta[&key] {
                    let parts: Vec<&str> = m.splitn(3, ' ').collect();
                    let ok = parts.len() == 3
                        && parts[0] == e.loop_order.to_string()
                        && e.roles.iter().any(|r| parts[1] == format!("\"{r}\""))
                        && parts[2] == odd;
                    if !ok {
                        out.failures.push(format!(
                            "{key:?}: (loop order, role, Grassmann order) {m} against the store's ({}, {:?}, {odd})",
                            e.loop_order, e.roles
                        ));
                        out.failed_keys.insert(key.clone());
                    }
                }
            }
            jobs.push((key, Some(ix), fixed));
        }
    }
    for k in g.cells.keys() {
        if !covered.contains(k) {
            jobs.push((k.clone(), None, Vec::new()));
        }
    }
    out.groups_b = jobs.iter().filter(|j| j.1.is_some()).count();
    // the expected vertices split once
    let split: Vec<Vec<((u32, i32), Vec<STerm>)>> = expected
        .iter()
        .map(|e| {
            e.keys
                .iter()
                .map(|(k, v)| Ok((*k, split_terms(v)?)))
                .collect::<Result<Vec<_>, ReaderRefusal>>()
        })
        .collect::<Result<_, _>>()?;
    // The statement when the file or the store's side reads a named indeterminate
    let store_reads = split.iter().flatten().any(|(_, ts)| {
        ts.iter().any(|t| {
            t.scalars
                .iter()
                .any(|(n, _)| crate::closed_list::is_reserved_indeterminate(n))
        })
    });
    out.statement = if store_reads {
        Some(crate::closed_list::PI_STATEMENT)
    } else {
        g.admission.statement()
    };
    let leg_maps: Vec<HashMap<String, (usize, usize)>> = expected
        .iter()
        .map(|e| {
            let mut m = HashMap::new();
            for (k, l) in e.legs.iter().enumerate() {
                for (s, lab) in l.labels.iter().enumerate() {
                    m.insert(symbolica::atom::AtomCore::to_canonical_string(lab), (k, s));
                }
            }
            m
        })
        .collect();
    let su3 = std::rc::Rc::new(su3());
    for &d in dims {
        for &seed in seeds {
            let pt = Point::new(d, seed, su3.clone());
            let mut fp = FileParams::new(doc)?;
            for (key, ix, fixed) in &jobs {
                // the file's printed value
                let mut file = C::ZERO;
                if let Some(cells) = g.cells.get(key) {
                    let colours = &g.legs[key];
                    for c in cells {
                        let text = c.coupling["expression"]
                            .as_str()
                            .ok_or("coupling without expression")?;
                        let cv = fp.expr(text, &pt, 0)?;
                        file = file.add(
                            cv.mul(pt.structure(true, &c.colour, colours)?)
                                .mul(pt.structure(false, &c.lorentz, colours)?),
                        );
                    }
                }
                // the store's value
                let mut store = C::ZERO;
                if let Some(ix) = ix {
                    let e = &expected[*ix];
                    // The store's keys (r, e): `eps^e` the epsilon by its role, the file's own; the evanescent
                    // tag `eta^r` a key of the store; both under their reserved spellings (no declared name is
                    // one of them; a file that writes `eta` is refused)
                    let eps = pt.indeterminate(crate::closed_list::RESERVED_EPSILON);
                    let eta = pt.indeterminate(crate::closed_list::RESERVED_EVANESCENT);
                    let mut scalar = |name: &str| -> Result<C, ReaderRefusal> {
                        if let Some((n, m)) = substitutions.get(name) {
                            return Ok(
                                C::int(*n).mul(C::int(*m).inv().ok_or("a zero denominator")?)
                            );
                        }
                        // the store's dimension (`scalar_name`): d = 4 - 2 eps
                        if name == crate::closed_list::RESERVED_DIMENSION {
                            return Ok(C::int(4).sub(C::int(2).mul(eps)));
                        }
                        if crate::closed_list::is_reserved_indeterminate(name) {
                            return Ok(pt.indeterminate(name));
                        }
                        fp.value(name, &pt, 0, false)
                    };
                    for ((r, ex), terms) in &split[*ix] {
                        let mut kv = C::ZERO;
                        for t in terms {
                            kv = kv.add(term_value(
                                t,
                                &leg_maps[*ix],
                                fixed,
                                group_n,
                                e.legs.len(),
                                &pt,
                                &mut scalar,
                            )?);
                        }
                        let w = eta
                            .pow(i64::from(*r))
                            .ok_or("eta")?
                            .mul(eps.pow(i64::from(*ex)).ok_or("eps is zero")?);
                        store = store.add(kv.mul(w));
                    }
                    store = store.mul(C::I);
                }
                // The evidence of the visit: the file's and the store's values computed at this point
                out.visits.entry(key.clone()).or_default().insert((d, seed));
                let st = out.per_operator.entry(key.0.clone()).or_default();
                st.0 += 1;
                if !file.is_zero() || !store.is_zero() {
                    st.1 += 1;
                }
                if file != store {
                    st.2 += 1;
                    out.failed_keys.insert(key.clone());
                    out.failures.push(format!(
                        "D = {d}, seed {seed}: {} {:?}: the printed rule{} differs from the store's vertex",
                        key.0,
                        key.1,
                        if ix.is_none() { " (no store vertex: expected zero)" } else if g.cells.contains_key(key) { "" } else { " (absent from the file)" }
                    ));
                }
            }
        }
    }
    // Every claimed group (every tuple evaluated) carries the evidence of its visits
    out.check_visits(jobs.iter().map(|j| &j.0))?;
    Ok(out)
}

// ------------------------------------------------------------------------------- the census of radicals

/// The radicals and conjugations of a written file's expressions (the radical rule's exposure: where the conjugation
/// of a radical, which the reader took on the value before the rule for radicals, reaches a value). Read from the
/// texts: every parameter's expression, every coupling's expression and its `laurent` terms; names resolved through
/// the file's internal parameters.
#[derive(Clone, Debug, Default)]
pub struct ConjugationCensus {
    /// Expression texts read.
    pub expressions: usize,
    /// `complexconjugate(...)` occurrences in them (nested ones each).
    pub conjugations: usize,
    /// Radicals (an exponent with denominator 2) in them.
    pub radicals: usize,
    /// The distinct radicand texts.
    pub radicands: BTreeSet<String>,
    /// The internal parameters whose value holds a radical (directly or through another internal parameter).
    pub radical_parameters: BTreeSet<String>,
    /// Every `complexconjugate` whose argument holds a radical, directly or through an internal parameter:
    /// `<place>: complexconjugate(<argument>)`.
    pub conjugated_radicals: Vec<String>,
    /// The couplings whose value reaches such a conjugation (in their own text or through internal parameters).
    pub couplings_reached: BTreeSet<String>,
}

impl ConjugationCensus {
    /// As JSON (every member by its name).
    #[must_use]
    pub fn to_json(&self) -> Value {
        serde_json::json!({
            "expressions": self.expressions,
            "conjugations": self.conjugations,
            "radicals": self.radicals,
            "radicands": self.radicands,
            "radical_parameters": self.radical_parameters,
            "conjugated_radicals": self.conjugated_radicals,
            "couplings_reached": self.couplings_reached,
        })
    }
}

/// The [`ConjugationCensus`] of a written file.
///
/// # Examples
///
/// ```
/// let doc = serde_json::json!({
///     "parameters": [{"name": "r3", "nature": "internal", "expression": "3^(1/2)"}],
///     "couplings": [{"name": "GC_1", "expression": "complexconjugate(r3) + r3"},
///                   {"name": "GC_2", "expression": "complexconjugate(g)"}],
/// });
/// let c = feynkit_renorm::model_values::conjugation_census(&doc);
/// assert_eq!((c.conjugations, c.radicals, c.conjugated_radicals.len()), (2, 1, 1));
/// assert!(c.couplings_reached.contains("GC_1") && !c.couplings_reached.contains("GC_2"));
/// ```
pub fn conjugation_census(doc: &Value) -> ConjugationCensus {
    let chars = |t: &str| -> Vec<char> { t.chars().filter(|c| !c.is_whitespace()).collect() };
    // (place, text, the coupling it belongs to)
    let mut texts: Vec<(String, Vec<char>, Option<String>)> = Vec::new();
    let mut internal: BTreeMap<String, Vec<char>> = BTreeMap::new();
    for p in doc["parameters"].as_array().into_iter().flatten() {
        if let (Some(n), Some(e)) = (p["name"].as_str(), p["expression"].as_str()) {
            if p["nature"] == "internal" {
                internal.insert(n.to_owned(), chars(e));
            }
            texts.push((format!("parameter {n}"), chars(e), None));
        }
    }
    for c in doc["couplings"].as_array().into_iter().flatten() {
        let n = c["name"].as_str().unwrap_or("?").to_owned();
        if let Some(e) = c["expression"].as_str() {
            texts.push((format!("coupling {n}"), chars(e), Some(n.clone())));
        }
        if let Some(terms) = c
            .get("laurent")
            .and_then(|l| l.get("terms"))
            .and_then(Value::as_object)
        {
            for (k, t) in terms {
                if let Some(t) = t.as_str() {
                    texts.push((
                        format!("coupling {n} laurent {k}"),
                        chars(t),
                        Some(n.clone()),
                    ));
                }
            }
        }
    }
    // the internal parameters that hold a property directly, closed under "its expression names one that holds it"
    let closure = |seed: BTreeSet<String>| -> BTreeSet<String> {
        let mut set = seed;
        loop {
            let more: Vec<String> = internal
                .iter()
                .filter(|(n, e)| {
                    !set.contains(*n) && census_names(e).iter().any(|m| set.contains(m))
                })
                .map(|(n, _)| n.clone())
                .collect();
            if more.is_empty() {
                return set;
            }
            set.extend(more);
        }
    };
    let radical_parameters = closure(
        internal
            .iter()
            .filter(|(_, e)| !census_half_powers(e).is_empty())
            .map(|(n, _)| n.clone())
            .collect(),
    );
    let holds_radical = |a: &[char]| {
        !census_half_powers(a).is_empty()
            || census_names(a)
                .iter()
                .any(|m| radical_parameters.contains(m))
    };
    let sites = |e: &[char]| -> Vec<String> {
        census_conjugations(e)
            .into_iter()
            .filter(|a| holds_radical(a))
            .map(|a| a.iter().collect())
            .collect()
    };
    let conjugated_parameters = closure(
        internal
            .iter()
            .filter(|(_, e)| !sites(e).is_empty())
            .map(|(n, _)| n.clone())
            .collect(),
    );
    let mut out = ConjugationCensus {
        radical_parameters: radical_parameters.clone(),
        ..Default::default()
    };
    for (place, e, coupling) in &texts {
        out.expressions += 1;
        out.conjugations += census_conjugations(e).len();
        let radicands = census_half_powers(e);
        out.radicals += radicands.len();
        out.radicands.extend(radicands);
        let here = sites(e);
        if let Some(c) = coupling
            && (!here.is_empty()
                || census_names(e)
                    .iter()
                    .any(|m| conjugated_parameters.contains(m)))
        {
            out.couplings_reached.insert(c.clone());
        }
        out.conjugated_radicals.extend(
            here.into_iter()
                .map(|a| format!("{place}: complexconjugate({a})")),
        );
    }
    out
}

/// The radicands of the exponents with denominator 2 (the reader's radicals) in a text without whitespace.
fn census_half_powers(e: &[char]) -> Vec<String> {
    let word = |c: char| c.is_ascii_alphanumeric() || c == '_';
    let mut out = Vec::new();
    for (i, &c) in e.iter().enumerate() {
        if c != '^' {
            continue;
        }
        // the exponent as the reader reads it: [(] [-] digits [/ digits] [)]
        let mut j = i + 1;
        if e.get(j) == Some(&'(') {
            j += 1;
        }
        if e.get(j) == Some(&'-') {
            j += 1;
        }
        while e.get(j).is_some_and(char::is_ascii_digit) {
            j += 1;
        }
        if e.get(j) != Some(&'/') {
            continue;
        }
        j += 1;
        let s = j;
        while e.get(j).is_some_and(char::is_ascii_digit) {
            j += 1;
        }
        if e[s..j].iter().collect::<String>() != "2" {
            continue;
        }
        // the radicand: the primary before '^' (a group with the name of its function, a name or a number)
        let mut k = i;
        if k > 0 && e[k - 1] == ')' {
            let mut depth = 0i32;
            while k > 0 {
                k -= 1;
                match e[k] {
                    ')' => depth += 1,
                    '(' => {
                        depth -= 1;
                        if depth == 0 {
                            break;
                        }
                    }
                    _ => {}
                }
            }
        }
        while k > 0 && word(e[k - 1]) {
            k -= 1;
        }
        out.push(e[k..i].iter().collect());
    }
    out
}

/// The names a text without whitespace reads (identifiers that are not a function's).
fn census_names(e: &[char]) -> Vec<String> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < e.len() {
        if e[i].is_ascii_alphabetic() || e[i] == '_' {
            let s = i;
            while i < e.len() && (e[i].is_ascii_alphanumeric() || e[i] == '_') {
                i += 1;
            }
            if e.get(i) != Some(&'(') {
                out.push(e[s..i].iter().collect());
            }
        } else if e[i].is_ascii_digit() {
            while i < e.len() && e[i].is_ascii_digit() {
                i += 1;
            }
        } else {
            i += 1;
        }
    }
    out
}

/// The arguments of every `complexconjugate(...)` in a text without whitespace (nested ones each).
fn census_conjugations(e: &[char]) -> Vec<Vec<char>> {
    let head: Vec<char> = "complexconjugate(".chars().collect();
    let mut out = Vec::new();
    let mut i = 0;
    while i + head.len() <= e.len() {
        let starts = e[i..i + head.len()] == head[..]
            && (i == 0 || !(e[i - 1].is_ascii_alphanumeric() || e[i - 1] == '_'));
        if !starts {
            i += 1;
            continue;
        }
        let s = i + head.len();
        let mut depth = 1;
        let mut j = s;
        while j < e.len() {
            match e[j] {
                '(' => depth += 1,
                ')' => {
                    depth -= 1;
                    if depth == 0 {
                        break;
                    }
                }
                _ => {}
            }
            j += 1;
        }
        out.push(e[s..j].to_vec());
        i = s;
    }
    out
}

/// The radical rule's exposure, by value: every `complexconjugate` of the [`conjugation_census`] whose argument holds
/// a radical, read conjugated and as the Frobenius image of its value (the reader before the rule for radicals), at
/// every point of a comparison (D = 4, 6, 8; seeds 1, 2) in every field of [`companion_family`]. Where the two agree,
/// the reader before the rule for radicals read that conjugation correctly.
#[derive(Clone, Debug, Default)]
pub struct ConjugationAgreement {
    /// Distinct conjugated arguments evaluated.
    pub arguments: usize,
    /// (argument, field, point) evaluations.
    pub evaluations: usize,
    /// Those where the two readings differ: `<field> D = <d>, seed <s>: complexconjugate(<argument>)`.
    pub disagreements: Vec<String>,
}

impl ConjugationAgreement {
    /// As JSON (every member by its name).
    #[must_use]
    pub fn to_json(&self) -> Value {
        serde_json::json!({
            "arguments": self.arguments,
            "evaluations": self.evaluations,
            "disagreements": self.disagreements,
        })
    }
}

/// The [`ConjugationAgreement`] of a written file.
///
/// # Errors
///
/// An argument this reader cannot evaluate.
///
/// # Examples
///
/// ```
/// let doc = serde_json::json!({
///     "parameters": [{"name": "s", "nature": "external", "parameter_type": "real"},
///                    {"name": "c", "nature": "internal", "expression": "(1-s^2)^(1/2)"}],
///     "couplings": [{"name": "GC_1", "expression": "complexconjugate(c) + complexconjugate(3^(1/2))"}],
/// });
/// let a = feynkit_renorm::model_values::conjugation_agreement(&doc)?;
/// assert_eq!((a.arguments, a.evaluations), (2, 2 * 2 * 6));
/// // sqrt(1 - s^2) lies in GF(p) (s = 2t/(1 + t^2)): both readings agree; sqrt(3) = i sqrt(-3): they never do
/// assert_eq!(a.disagreements.len(), 2 * 6);
/// assert!(a.disagreements.iter().all(|d| d.ends_with("complexconjugate(3^(1/2))")));
/// # Ok::<(), String>(())
/// ```
pub fn conjugation_agreement(doc: &Value) -> Result<ConjugationAgreement, ReaderRefusal> {
    let census = conjugation_census(doc);
    let arguments: BTreeSet<String> = census
        .conjugated_radicals
        .iter()
        .filter_map(|s| s.split_once(": complexconjugate(").map(|(_, a)| a))
        .filter_map(|a| a.strip_suffix(')'))
        .map(str::to_owned)
        .collect();
    let mut out = ConjugationAgreement {
        arguments: arguments.len(),
        ..Default::default()
    };
    for (name, q) in companion_family() {
        let _modulus = ModulusGuard::set(q);
        let su3 = std::rc::Rc::new(su3());
        for d in [4, 6, 8] {
            for seed in [1, 2] {
                let pt = Point::new(d, seed, su3.clone());
                // The AUDIT reading (this function decides nothing)
                let mut fp = FileParams::audit(doc)?;
                for a in &arguments {
                    let conjugated = fp.expr_in(a, &pt, 0, true)?;
                    let frobenius = fp.expr_in(a, &pt, 0, false)?.conj();
                    out.evaluations += 1;
                    if conjugated != frobenius {
                        out.disagreements.push(format!(
                            "{name} D = {d}, seed {seed}: complexconjugate({a})"
                        ));
                    }
                }
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod r88f_d1_tests {
    use super::*;

    /// Model values called DIRECTLY (no closed list before it, `lorentz_value`) refuses a label wrapping a head,
    /// `dummy(bmhv::bar(1))` and `dummy(bmhv::hat(1))`, by name (`NotInClosedList` naming the label); without the fix
    /// it read `dummy(..)` by its prefix and gave the value of `dummy(1)`. The honest label is read.
    #[test]
    fn a_label_wrapping_a_head_is_refused_by_model_values_directly() {
        let pt = Point::new(6, 1, std::rc::Rc::new(su3()));
        lorentz_value("Metric(idx(1,1),dummy(1))*P(dummy(1),2)", 2, &pt).expect("dummy(1) read");
        for x in ["bmhv::bar(1)", "bmhv::hat(1)"] {
            let t = format!("Metric(idx(1,1),dummy({x}))*P(dummy({x}),2)");
            match lorentz_value(&t, 2, &pt) {
                Ok(_) => panic!(
                    "{t}: READ by model values (a label wrapping a head keyed by its text)"
                ),
                Err(e) => {
                    // By its typed kind (the stated intent: refused NotInClosedList naming the label)
                    assert!(
                        e.kind == ReaderRefusalKind::NotInClosedList
                            && e.text.contains("the label dummy"),
                        "{t}: {:?} {:.400}",
                        e.kind,
                        e.text
                    );
                    println!("PLANT\tP2 model values directly\t{t}\t{:.200}", e.text);
                }
            }
        }
    }
}

#[cfg(test)]
mod levi_civita_value_tests {
    //! The Levi-Civita vertex at the level `run`: every form `index_model::admit_for_run` admits is evaluated by the
    //! deciding reading ([`lorentz_structure_at`]) to the value of an independent component reference written here
    //! from the convention (`eps^{0123} = +1`, the file's `Epsilon = file_sign() eps`, the metric `(+, -, -, -)` on a
    //! dummy pair and no other sign), and every plant moves it: a sign, a slot exchange (parity), a deleted term, a
    //! hatted slot, another momentum, another arity.
    use super::{C, Point, Rng, su3};
    use crate::index_model::lorentz::check_levi_civita;

    /// The value of ONE Lorentz structure of a rule at given numbers, as the deciding reading evaluates it (a sum of
    /// products with exact numbers and leading signs, every head of the reader): `D = d` dimensions (`d` even, at least
    /// 4; components `0..4` barred, the rest hatted), the momentum `momenta[k - 1]` of leg `k` (`P(.., k)`) and the Lorentz
    /// polarisation `polarisations[k - 1]` contracted with an open index of leg `k` (`idx(1, k)`), each of `d`
    /// components in `GF(p^2)` of the current modulus; a dummy pair is joined by the metric `(+, -, ..., -)`. A structure
    /// that reads any number not given (a spinor polarisation of a leg, a leg beyond the given ones) is refused: its value
    /// would depend on the reader's own random numbers.
    fn lorentz_structure_at(
        text: &str,
        d: usize,
        momenta: &[Vec<C>],
        polarisations: &[Vec<C>],
    ) -> Result<C, String> {
        let legs = momenta.len();
        if polarisations.len() != legs {
            return Err(format!(
                "{} polarisations for {legs} legs",
                polarisations.len()
            ));
        }
        if d < 4 || !d.is_multiple_of(2) {
            return Err(format!("D = {d}: the reader takes an even D >= 4"));
        }
        if let Some(v) = momenta.iter().chain(polarisations).find(|v| v.len() != d) {
            return Err(format!("a vector of {} components in D = {d}", v.len()));
        }
        let pt = Point::new(d, 0, std::rc::Rc::new(su3()));
        let _ = pt.momenta.borrow_mut().insert(legs, momenta.to_vec());
        for (k, v) in polarisations.iter().enumerate() {
            let _ = pt
                .pols
                .borrow_mut()
                .insert((format!("leg{}L", k + 1), d), v.clone());
        }
        let given = pt.pols.borrow().len();
        let value = pt
            .structure(false, text, &vec![0; legs])
            .map_err(|r| r.to_string())?;
        if pt.pols.borrow().len() != given {
            return Err(format!(
                "{text:?} reads a polarisation that was not given (a spinor slot of a leg or a leg beyond {legs})"
            ));
        }
        Ok(value)
    }

    /// The file's `Epsilon^{0123}` (THE convention: `feynkit_model::levi_civita::file_sign`).
    const FILE_SIGN: i64 = -1;

    /// The spins of legs that are all vectors (format 2's `2s + 1 = 3`), the first `n` of them for a rule of `n` legs:
    /// the admission of a structure whose open indices are all on vector legs.
    const VECTORS: [i64; 5] = [3; 5];

    /// A slot of the tensor: an open index of a leg, or a dummy contracted with `P(Bar(dummy(n)), k)`.
    #[derive(Clone, Copy)]
    enum S {
        Open(usize),
        Dummy(usize),
    }

    /// A structure written by hand: its text, its rule's legs, its leading sign, its four slots in order
    /// and the leg of the momentum of each dummy.
    struct Shape {
        text: &'static str,
        legs: usize,
        sign: i64,
        slots: [S; 4],
        momenta: &'static [(usize, usize)],
    }

    use S::{Dummy as D, Open as O};

    /// Eight structures with `Epsilon` made for this test from the format's convention: three and four vector legs, no,
    /// one or two momenta, dummies in every slot but the first, both signs.
    const STRUCTURES: [Shape; 8] = [
        Shape {
            text: "P(Bar(dummy(7)),3)*Epsilon(Bar(idx(1,2)),Bar(dummy(7)),Bar(idx(1,1)),Bar(idx(1,3)))",
            legs: 3,
            sign: 1,
            slots: [O(2), D(7), O(1), O(3)],
            momenta: &[(7, 3)],
        },
        Shape {
            text: "-P(Bar(dummy(3)),2)*Epsilon(Bar(idx(1,1)),Bar(idx(1,3)),Bar(dummy(3)),Bar(idx(1,2)))",
            legs: 3,
            sign: -1,
            slots: [O(1), O(3), D(3), O(2)],
            momenta: &[(3, 2)],
        },
        Shape {
            text: "Epsilon(Bar(idx(1,2)),Bar(idx(1,4)),Bar(idx(1,1)),Bar(idx(1,3)))",
            legs: 4,
            sign: 1,
            slots: [O(2), O(4), O(1), O(3)],
            momenta: &[],
        },
        Shape {
            text: "P(Bar(dummy(5)),4)*Epsilon(Bar(idx(1,3)),Bar(idx(1,2)),Bar(dummy(5)),Bar(idx(1,1)))",
            legs: 4,
            sign: 1,
            slots: [O(3), O(2), D(5), O(1)],
            momenta: &[(5, 4)],
        },
        Shape {
            text: "P(Bar(dummy(2)),3)*P(Bar(dummy(4)),1)*Epsilon(Bar(idx(1,2)),Bar(dummy(4)),Bar(idx(1,3)),Bar(dummy(2)))",
            legs: 3,
            sign: 1,
            slots: [O(2), D(4), O(3), D(2)],
            momenta: &[(2, 3), (4, 1)],
        },
        Shape {
            text: "-P(Bar(dummy(6)),3)*P(Bar(dummy(1)),2)*Epsilon(Bar(idx(1,3)),Bar(dummy(6)),Bar(dummy(1)),Bar(idx(1,1)))",
            legs: 3,
            sign: -1,
            slots: [O(3), D(6), D(1), O(1)],
            momenta: &[(6, 3), (1, 2)],
        },
        Shape {
            text: "-P(Bar(dummy(2)),1)*Epsilon(Bar(idx(1,2)),Bar(idx(1,3)),Bar(idx(1,4)),Bar(dummy(2)))",
            legs: 4,
            sign: -1,
            slots: [O(2), O(3), O(4), D(2)],
            momenta: &[(2, 1)],
        },
        Shape {
            text: "P(Bar(dummy(9)),1)*P(Bar(dummy(8)),2)*Epsilon(Bar(idx(1,1)),Bar(dummy(8)),Bar(dummy(9)),Bar(idx(1,2)))",
            legs: 3,
            sign: 1,
            slots: [O(1), D(8), D(9), O(2)],
            momenta: &[(9, 1), (8, 2)],
        },
    ];

    /// The sign of `a -> ix[a]` as a permutation of `0..4` by its cycles (`(-1)^(4 - cycles)`); 0 for a repeated or a
    /// hatted component (the tensor is four-dimensional).
    fn parity(ix: [usize; 4]) -> i64 {
        if ix.iter().any(|&c| c >= 4) || (0..4).any(|i| ix[i + 1..].contains(&ix[i])) {
            return 0;
        }
        let (mut seen, mut cycles) = ([false; 4], 0);
        for start in 0..4 {
            if seen[start] {
                continue;
            }
            cycles += 1;
            let mut j = start;
            while !seen[j] {
                seen[j] = true;
                j = ix[j];
            }
        }
        if (4 - cycles) % 2 == 0 { 1 } else { -1 }
    }

    /// The metric `(+, -, -, -)` on a barred component.
    fn eta(c: usize) -> i64 {
        if c == 0 { 1 } else { -1 }
    }

    /// The component reference: `sign * FILE_SIGN * eps^{abcd}` over the barred components, an open slot contracted
    /// with its leg's polarisation, a dummy slot with `eta_cc` times its momentum's component.
    fn reference(shape: &Shape, ps: &[Vec<C>], es: &[Vec<C>]) -> C {
        let mut total = C::ZERO;
        for c in 0..256usize {
            let ix = [(c >> 6) & 3, (c >> 4) & 3, (c >> 2) & 3, c & 3];
            let s = parity(ix);
            if s == 0 {
                continue;
            }
            let mut v = C::int(shape.sign * FILE_SIGN * s);
            for (k, slot) in shape.slots.iter().enumerate() {
                v = v.mul(match *slot {
                    S::Open(leg) => es[leg - 1][ix[k]],
                    S::Dummy(n) => {
                        let leg = shape
                            .momenta
                            .iter()
                            .find(|(m, _)| *m == n)
                            .expect("dummy")
                            .1;
                        C::int(eta(ix[k])).mul(ps[leg - 1][ix[k]])
                    }
                });
            }
            total = total.add(v);
        }
        total
    }

    fn vectors(rng: &mut Rng, n: usize, d: usize) -> Vec<Vec<C>> {
        (0..n)
            .map(|_| (0..d).map(|_| rng.element()).collect())
            .collect()
    }

    /// The text with the arguments of its `Epsilon` changed by `f`.
    fn with_slots(text: &str, f: impl Fn(&mut Vec<String>)) -> String {
        let at = text.find("Epsilon(").expect("Epsilon") + "Epsilon(".len();
        let (mut depth, mut end, mut args, mut cur) = (0i32, at, Vec::new(), String::new());
        for (i, ch) in text[at..].char_indices() {
            match ch {
                '(' => depth += 1,
                ')' if depth == 0 => {
                    end = at + i;
                    break;
                }
                ')' => depth -= 1,
                ',' if depth == 0 => {
                    args.push(std::mem::take(&mut cur));
                    continue;
                }
                _ => {}
            }
            cur.push(ch);
        }
        args.push(cur);
        f(&mut args);
        format!("{}{}{}", &text[..at], args.join(","), &text[end..])
    }

    fn hat(slot: &mut String) {
        assert!(slot.starts_with("Bar("), "{slot}");
        slot.replace_range(0..3, "Hat");
    }

    /// Every structure of the list: admitted, and its value that of the reference, in `D = 4` and in `D = 6` (the
    /// hatted components of every vector changed: the value does not move); then the plants.
    #[test]
    fn levi_civita_structures_have_the_reference_value() {
        assert_eq!(FILE_SIGN, feynkit_model::levi_civita::file_sign());
        for d in [4, 6] {
            let mut rng = Rng::new(0x0e95_17c1 + d as u64);
            for shape in &STRUCTURES {
                let t = shape.text;
                assert_eq!(
                    check_levi_civita(t, "listed", Some(&VECTORS[..shape.legs])),
                    Ok(true),
                    "{t}"
                );
                let ps = vectors(&mut rng, shape.legs, d);
                let es = vectors(&mut rng, shape.legs, d);
                let want = reference(shape, &ps, &es);
                assert!(!want.is_zero(), "{t}: a zero reference decides nothing");
                assert_eq!(
                    lorentz_structure_at(t, d, &ps, &es),
                    Ok(want),
                    "{t} in D = {d}"
                );
                if d > 4 {
                    let (mut ps2, mut es2) = (ps.clone(), es.clone());
                    for v in ps2.iter_mut().chain(es2.iter_mut()) {
                        for c in &mut v[4..] {
                            *c = rng.element();
                        }
                    }
                    assert_eq!(
                        lorentz_structure_at(t, d, &ps2, &es2),
                        Ok(want),
                        "{t}: hatted components"
                    );
                }
                // a sign flip: a leading minus dropped, or written where there is none
                let flipped = t.strip_prefix('-').map_or_else(|| format!("-{t}"), str::to_owned);
                assert_eq!(
                    lorentz_structure_at(&flipped, d, &ps, &es),
                    Ok(want.neg()),
                    "{t}: sign"
                );
                // parity: two slots exchanged, the tensor's sign
                for (i, j) in [(0, 1), (1, 2), (0, 3)] {
                    let swapped = with_slots(t, |a| a.swap(i, j));
                    assert_eq!(
                        check_levi_civita(&swapped, "swapped", Some(&VECTORS[..shape.legs])),
                        Ok(true)
                    );
                    assert_eq!(
                        lorentz_structure_at(&swapped, d, &ps, &es),
                        Ok(want.neg()),
                        "{swapped}"
                    );
                }
                // a hatted slot (an open index, then a dummy if there is one): zero, and refused by admission
                for k in [0, 3] {
                    let hatted = with_slots(t, |a| hat(&mut a[k]));
                    assert_eq!(
                        lorentz_structure_at(&hatted, d, &ps, &es),
                        Ok(C::ZERO),
                        "{hatted}"
                    );
                    let r = check_levi_civita(&hatted, "hatted", Some(&VECTORS[..shape.legs]))
                        .unwrap_err();
                    assert_eq!(r.name(), "not_runnable_epsilon", "{hatted}");
                }
                // another momentum on the first dummy: another value
                if let Some(&(n, leg)) = shape.momenta.first() {
                    let other = leg % shape.legs + 1;
                    let moved = t.replacen(
                        &format!("P(Bar(dummy({n})),{leg})"),
                        &format!("P(Bar(dummy({n})),{other})"),
                        1,
                    );
                    assert_ne!(moved, t);
                    assert_ne!(
                        lorentz_structure_at(&moved, d, &ps, &es),
                        Ok(want),
                        "{moved}"
                    );
                }
            }
            // a deleted term: two structures of three legs summed, then one of them alone
            let (a, b) = (&STRUCTURES[0], &STRUCTURES[4]);
            let ps = vectors(&mut rng, 3, d);
            let es = vectors(&mut rng, 3, d);
            let (va, vb) = (reference(a, &ps, &es), reference(b, &ps, &es));
            let sum = format!("{}+2*{}", a.text, b.text);
            assert_eq!(
                check_levi_civita(&sum, "sum", Some(&VECTORS[..3])),
                Ok(true)
            );
            assert_eq!(
                lorentz_structure_at(&sum, d, &ps, &es),
                Ok(va.add(C::int(2).mul(vb))),
                "{sum}"
            );
            assert_ne!(
                lorentz_structure_at(a.text, d, &ps, &es),
                Ok(va.add(C::int(2).mul(vb)))
            );
        }
    }

    /// Hand numbers of the convention on unit vectors (`e_a^c = delta_a^c`): the file's `Epsilon^{0123} = -1`; the
    /// four-leg tensor `Epsilon(2,4,1,3)`: `(1,3,0,2)` is odd, `(-1)(-1) = +1`; a dummy on `P_4 = e_3` in
    /// `Epsilon(3,2,c,1)`: `Epsilon^{2130} eta_33`, `(2,1,3,0)` is even, `(-1)(+1)(-1) = +1`; on `P_4 = e_0` with
    /// `e_1, e_2, e_3` on the legs 1, 2, 3: `Epsilon^{3201} eta_00`, `(3,2,0,1)` is odd, `(-1)(-1)(+1) = +1`, and with
    /// `e_1` and `e_2` exchanged between the legs 1 and 2 the other sign; no further sign anywhere.
    #[test]
    fn unit_vectors_give_the_numbers_of_the_convention() {
        let unit = |a: usize| {
            (0..4)
                .map(|c| if c == a { C::ONE } else { C::ZERO })
                .collect::<Vec<C>>()
        };
        let zero = vec![C::ZERO; 4];
        let es = vec![unit(0), unit(1), unit(2), unit(3)];
        let none = vec![zero.clone(); 4];
        let bare = "Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),Bar(idx(1,3)),Bar(idx(1,4)))";
        assert_eq!(lorentz_structure_at(bare, 4, &none, &es), Ok(C::int(-1)));
        assert_eq!(
            lorentz_structure_at(STRUCTURES[2].text, 4, &none, &es),
            Ok(C::ONE)
        );
        let t = STRUCTURES[3].text; // P(Bar(dummy(5)),4)*Epsilon(3,2,dummy,1)
        let ps = vec![zero.clone(), zero.clone(), zero.clone(), unit(3)];
        assert_eq!(lorentz_structure_at(t, 4, &ps, &es), Ok(C::ONE));
        let es = vec![unit(1), unit(2), unit(3), zero.clone()];
        let exchanged = vec![unit(2), unit(1), unit(3), zero.clone()];
        let ps = vec![zero.clone(), zero.clone(), zero, unit(0)];
        assert_eq!(lorentz_structure_at(t, 4, &ps, &es), Ok(C::ONE));
        assert_eq!(lorentz_structure_at(t, 4, &ps, &exchanged), Ok(C::int(-1)));
    }

    /// A tensor product with a trace: `Epsilon_{abcd} tr(gamma5 gamma^a gamma^b gamma^c gamma^d)` with every index
    /// barred is `file_sign * (-i S) * eps_{abcd} eps^{abcd} = file_sign * 24 i S` (`gamma5 = i g^0 g^1 g^2 g^3`, so
    /// `tr(gamma5 g^a g^b g^c g^d) = -i S eps^{abcd}` with `S` the spinor dimension; `eps_{abcd} eps^{abcd} = -24`):
    /// `-96 i` in `D = 4`, `-192 i` in `D = 6`. A slot exchange flips it, a hatted gamma on a dummy kills it.
    #[test]
    fn a_gamma5_trace_contracts_to_the_textbook_number() {
        let tr = "Epsilon(Bar(dummy(1)),Bar(dummy(2)),Bar(dummy(3)),Bar(dummy(4)))*Gamma5(dummy(5),dummy(6))*Gamma(Bar(dummy(1)),dummy(6),dummy(7))*Gamma(Bar(dummy(2)),dummy(7),dummy(8))*Gamma(Bar(dummy(3)),dummy(8),dummy(9))*Gamma(Bar(dummy(4)),dummy(9),dummy(5))";
        assert_eq!(check_levi_civita(tr, "trace", Some(&[])), Ok(true));
        for d in [4usize, 6] {
            let s = 1i64 << (d / 2);
            let want = C::int(FILE_SIGN * 24 * s).mul(C::I);
            assert_eq!(lorentz_structure_at(tr, d, &[], &[]), Ok(want), "D = {d}");
            let swapped = with_slots(tr, |a| a.swap(0, 2));
            assert_eq!(
                lorentz_structure_at(&swapped, d, &[], &[]),
                Ok(want.neg()),
                "D = {d}"
            );
            let hatted = tr.replacen("Gamma(Bar(dummy(2))", "Gamma(Hat(dummy(2))", 1);
            assert_eq!(
                lorentz_structure_at(&hatted, d, &[], &[]),
                Ok(C::ZERO),
                "D = {d}"
            );
            assert_eq!(
                check_levi_civita(&hatted, "trace", Some(&[]))
                    .unwrap_err()
                    .name(),
                "not_runnable_epsilon"
            );
        }
    }

    /// Another arity is refused by name by the reader (it built a tensor whose slots and components disagree) and by
    /// admission; a leg not given is refused, not read from the reader's own random numbers.
    #[test]
    fn other_arities_and_missing_numbers_are_refused() {
        let v = vec![vec![C::ONE; 4]; 5];
        for (t, n) in [
            ("Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),Bar(idx(1,3)))", 3),
            (
                "Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),Bar(idx(1,3)),Bar(idx(1,4)),Bar(idx(1,5)))",
                5,
            ),
        ] {
            let e = lorentz_structure_at(t, 4, &v, &v).unwrap_err();
            assert!(e.contains(&format!("Epsilon with {n} arguments")), "{e}");
            assert_eq!(
                check_levi_civita(t, "arity", Some(&VECTORS))
                    .unwrap_err()
                    .name(),
                "lorentz_arity"
            );
        }
        let e = lorentz_structure_at(STRUCTURES[2].text, 4, &v[..3], &v[..3]).unwrap_err();
        assert!(
            e.contains("open index idx(1,4)") && e.contains("leg 4 is not a leg of the rule's 3"),
            "{e}"
        );
    }
}

/// At the deciding reader itself (`lorentz_value`, called directly, no admission in front): a malformed Lorentz
/// structure is refused by name, never a panic (a momentum of leg 0 subtracted one from zero; a head with too few
/// arguments read past its list) and never a number read from a leg the rule does not have (an open index of leg 0 or
/// beyond the legs fabricated a polarisation). Every case is collected before the test fails. The well-formed
/// controls keep their value.
#[cfg(test)]
mod malformed_structure_tests {
    use super::{Point, lorentz_value, su3};
    use std::panic::{AssertUnwindSafe, catch_unwind};

    #[test]
    fn malformed_structures_are_refused_never_panic_nor_read_a_missing_leg() {
        let pt = Point::new(4, 0, std::rc::Rc::new(su3()));
        let eps = "Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),Bar(idx(1,3)),Bar(dummy(1)))";
        let cases: Vec<(&str, String)> = vec![
            ("a momentum of leg 0", format!("P(Bar(dummy(1)),0)*{eps}")),
            (
                "a momentum beyond the legs",
                format!("P(Bar(dummy(1)),4)*{eps}"),
            ),
            (
                "a momentum with three arguments",
                format!("P(Bar(dummy(1)),1,2)*{eps}"),
            ),
            (
                "a metric with one argument",
                "Metric(Bar(idx(1,1)))".to_owned(),
            ),
            (
                "a gamma with two arguments",
                "Gamma(Bar(idx(1,1)),idx(1,2))".to_owned(),
            ),
            (
                "a projector with one argument",
                "ProjM(idx(1,2))".to_owned(),
            ),
            (
                "an open index of leg 0",
                "Metric(idx(1,0),idx(1,1))".to_owned(),
            ),
            (
                "an open index beyond the legs",
                "Metric(idx(1,4),idx(1,1))".to_owned(),
            ),
            (
                "Epsilon with an open index beyond the legs",
                "Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),Bar(idx(1,3)),Bar(idx(1,4)))".to_owned(),
            ),
        ];
        let mut bad = Vec::new();
        for (what, text) in &cases {
            match catch_unwind(AssertUnwindSafe(|| lorentz_value(text, 3, &pt))) {
                Ok(Err(r)) => println!("{what}: refused: {r}"),
                Ok(Ok(v)) => bad.push(format!("{what}: {text} evaluated to {v:?}")),
                Err(_) => bad.push(format!("{what}: {text} PANICKED")),
            }
        }
        // the controls: the same heads well formed are read
        for text in [
            format!("P(Bar(dummy(1)),3)*{eps}"),
            "Metric(idx(1,3),idx(1,1))".to_owned(),
            "Gamma(Bar(idx(1,1)),idx(1,2),idx(1,3))".to_owned(),
        ] {
            if let Err(r) = lorentz_value(&text, 3, &pt) {
                bad.push(format!("control {text} refused: {r}"));
            }
        }
        assert!(bad.is_empty(), "{bad:#?}");
    }
}
