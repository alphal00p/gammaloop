//! Flavour: matrix-valued parameters, flavour structures (words in the
//! matrices) and the structures a coefficient may carry at loop order `l`
//! (port of the oracle's `flavour.py` and of `bases.FlavourStructures`).
//!
//! With `generations = N_f > 1` every flavoured multiplet has a flavour slot
//! and the flavour matrices `y` of the specification map the flavour space of
//! `y.column` to that of `y.row`.
//!
//! * A *letter* is `y` or `y^dagger` ([`Letter`]); a *word* a product of
//!   letters from the space of `start` to that of `end`; a *trace* a cyclic
//!   class of closed words (its smallest rotation).
//! * A [`Structure`] is a flavour tensor with open indices: chains `(i, W, j)`
//!   from the `i`-th start label to the `j`-th end label, times traces. Start
//!   labels belong to legs that transform like `fbar` (`fermion_bar`,
//!   `scalar_conj`, the source of `f`), end labels to legs like `f`
//!   ([`flavour_role`]).
//! * [`FlavourStructures`]: at loop order `l` a part of grade `g` carries the
//!   structures of weight `<= 2 l - g` with at most `l` traces, reduced per
//!   degree to the lexicographically first independent subset. Independence is
//!   an exact rank of the structures' values on random flavour vectors and
//!   matrices over `GF(p)` (the matrix and its formal conjugate are independent
//!   variables), decided on one prime and salt and **confirmed on a second
//!   prime and an independent salt**; a disagreement is refused by name.
//! * A model with a SYMBOLIC multiplicity `N_g` ([`crate::spec::Multiplicity`])
//!   is sampled on matrices of a sampling size `M`
//!   ([`crate::spec::SamplingSize`]); distinct structures are formally
//!   independent there, so no subset is chosen: the FULL rank of the
//!   structures (times the powers of `N_g` asked for, [`FlavourStructures::certify`])
//!   is certified on two primes and salts, else refused by name
//!   ([`FlavourError::RankDeficient`]); a declared minimum below the weight of
//!   the structures is refused first ([`FlavourError::SamplingTooSmall`]); an
//!   empty trace (the multiplicity itself) is never evaluated
//!   ([`FlavourError::NumericFlavourTrace`]).

use std::collections::BTreeSet;
use std::fmt;

use thiserror::Error;

use crate::brst::Brst;
use crate::classes::{Q, flavour_multiplets};
use crate::exact::PrimeField;
use crate::fields::{FieldKind, Space};
use crate::params::ParameterSpace;
use crate::spec::Model;

/// Errors of the flavour layer.
#[derive(Debug, Error)]
pub enum FlavourError {
    /// The loop weights of the flavour matrices could not be derived.
    #[error("flavour weights: {0}")]
    Weights(String),
    /// A flavour matrix of non-positive loop weight (no degree bound).
    #[error("flavour matrices of non-positive loop weight: no degree bound")]
    NonPositiveWeight,
    /// The independent subsets of two independent sample sets differ.
    #[error(
        "flavour structures of {class:?} at degree {degree}: rank {first} on the first sample set, {second} on the second"
    )]
    Unconfirmed {
        /// The class.
        class: Vec<String>,
        /// The degree.
        degree: usize,
        /// Rank or pivots on the first set.
        first: String,
        /// On the second set.
        second: String,
    },
    /// An arithmetic error.
    #[error("arithmetic: {0}")]
    Arithmetic(String),
    /// A symbolic multiplicity: the structures (times the powers of `N_g`) do
    /// not have their full rank at the sampling size on both primes and salts.
    #[error(
        "RankDeficient: flavour structures of {class:?} at degree {degree}: rank {first} (first prime and salt) \
         and {second} (second) of {expected} at the sampling size {sampling}"
    )]
    RankDeficient {
        /// The class.
        class: Vec<String>,
        /// The degree.
        degree: usize,
        /// The full rank (structures times powers of `N_g`).
        expected: usize,
        /// The rank on the first prime and salt.
        first: usize,
        /// The rank on the second.
        second: usize,
        /// The sampling size.
        sampling: usize,
    },
    /// A symbolic multiplicity: a structure needs a larger sampling size than
    /// the declared minimum (a trace part of `w` letters needs `M >= w`, each
    /// open chain one more).
    #[error(
        "SamplingTooSmall: flavour structure {structure} of {class:?} needs a sampling size of at least {needed}; \
         the declared minimum is {minimum}"
    )]
    SamplingTooSmall {
        /// The class.
        class: Vec<String>,
        /// The structure.
        structure: String,
        /// The size it needs.
        needed: usize,
        /// The declared minimum.
        minimum: usize,
    },
    /// An empty trace (the multiplicity itself) of a symbolic model.
    #[error(transparent)]
    NumericFlavourTrace(#[from] crate::spec::NumericFlavourTrace),
    /// [`sampling_minimum`] of a model whose multiplicity is a number (its
    /// flavour roles are those of `N` components, or none at one generation).
    #[error("NotSymbolic: the sampling minimum is for a symbolic multiplicity; model {0} has a numeric one")]
    NotSymbolic(String),
    /// [`sampling_minimum`] of a class with a field the model does not have.
    #[error("UnknownField: model {model} has no field {field} (class {class:?})")]
    UnknownField {
        /// The model.
        model: String,
        /// The field.
        field: String,
        /// The class.
        class: Vec<String>,
    },
    /// The two prime fields of a certificate are the same field (the second
    /// must confirm the first independently).
    #[error("CertificatePrimes: the two prime fields of the flavour certificate are both p = {0}")]
    CertificatePrimes(u64),
}

/// The flavour role of a leg.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Role {
    /// Transforms like `fbar` (start label).
    Start,
    /// Transforms like `f` (end label).
    End,
}

/// `Start` for a field with a flavour slot that transforms like `fbar` (`fbar`,
/// `phi^dagger`, the source of `f`), `End` for one like `f`, `None` without a
/// flavour slot.
pub fn flavour_role(model: &Model, field: &str) -> Option<Role> {
    let info = model.fields().get(field)?;
    match info.slots.last() {
        Some(s) if matches!(s.space, Space::Flavour { .. }) => {}
        _ => return None,
    }
    let kind = match &info.source_of {
        Some(of) => model.fields().get(of)?.kind,
        None => info.kind,
    };
    let mut like_f = matches!(kind, FieldKind::Fermion | FieldKind::Scalar);
    if info.is_source() {
        like_f = !like_f;
    }
    Some(if like_f { Role::End } else { Role::Start })
}

/// `(matrix name, dagger)`.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Letter {
    /// The matrix.
    pub name: String,
    /// `y^dagger` if true.
    pub dagger: bool,
}

/// A word: letters multiplied as matrices.
pub type Word = Vec<Letter>;

/// `W^dagger`: reversed, every letter conjugated.
pub fn dagger(word: &[Letter]) -> Word {
    word.iter()
        .rev()
        .map(|l| Letter {
            name: l.name.clone(),
            dagger: !l.dagger,
        })
        .collect()
}

/// The canonical representative of the trace of a closed word: its smallest
/// rotation (letters ordered by `(name, dagger)`); empty for the empty word.
pub fn canonical_trace(word: &[Letter]) -> Word {
    (0..word.len())
        .map(|k| {
            let mut w = word[k..].to_vec();
            w.extend_from_slice(&word[..k]);
            w
        })
        .min()
        .unwrap_or_default()
}

/// A flavour tensor: chains `(i, W, j)` sorted by `i` and canonical, sorted
/// traces. Ordered as the oracle orders them (lexicographically).
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Default)]
pub struct Structure {
    /// `(start label, word, end label)`.
    pub chains: Vec<(usize, Word, usize)>,
    /// Canonical traces.
    pub traces: Vec<Word>,
}

impl Structure {
    /// The number of letters.
    pub fn degree(&self) -> usize {
        self.chains.iter().map(|(_, w, _)| w.len()).sum::<usize>()
            + self.traces.iter().map(Vec::len).sum::<usize>()
    }

    /// The structure of the hermitian-conjugate tensor.
    pub fn conjugate(&self) -> Structure {
        let mut chains: Vec<_> = self
            .chains
            .iter()
            .map(|(i, w, j)| (*j, dagger(w), *i))
            .collect();
        chains.sort();
        let mut traces: Vec<_> = self
            .traces
            .iter()
            .map(|t| canonical_trace(&dagger(t)))
            .collect();
        traces.sort();
        Structure { chains, traces }
    }
}

impl fmt::Display for Structure {
    /// As the oracle prints it: `[y_u y_u^dag]_(0,0) Tr(y_e)`, `1` when trivial.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let word = |w: &Word| -> String {
            if w.is_empty() {
                "1".into()
            } else {
                w.iter()
                    .map(|l| format!("{}{}", l.name, if l.dagger { "^dag" } else { "" }))
                    .collect::<Vec<_>>()
                    .join(" ")
            }
        };
        let mut parts: Vec<String> = self
            .chains
            .iter()
            .map(|(i, w, j)| format!("[{}]_({i},{j})", word(w)))
            .collect();
        parts.extend(self.traces.iter().map(|t| format!("Tr({})", word(t))));
        if parts.is_empty() {
            f.write_str("1")
        } else {
            f.write_str(&parts.join(" "))
        }
    }
}

/// The flavour matrices of a model as typed maps between the flavour spaces of
/// its multiplets.
#[derive(Clone, Debug)]
pub struct FlavourAlgebra {
    matrices: Vec<(String, String, String, bool)>,
    multiplets: Vec<String>,
}

impl FlavourAlgebra {
    /// The algebra of a model.
    pub fn new(model: &Model) -> Self {
        let real = |n: &str| {
            model
                .spec()
                .parameters
                .iter()
                .any(|p| p.name == n && p.real)
        };
        FlavourAlgebra {
            matrices: model
                .flavour_matrices()
                .iter()
                .map(|m| {
                    (
                        m.name.clone(),
                        m.row.clone(),
                        m.column.clone(),
                        real(&m.name),
                    )
                })
                .collect(),
            multiplets: model
                .flavoured_multiplets()
                .iter()
                .map(|s| (*s).to_owned())
                .collect(),
        }
    }

    fn matrix(&self, name: &str) -> &(String, String, String, bool) {
        self.matrices
            .iter()
            .find(|m| m.0 == name)
            .expect("a flavour matrix")
    }

    /// True if the model has flavour matrices.
    pub fn active(&self) -> bool {
        !self.matrices.is_empty()
    }

    /// The flavour matrices `(name, row, column)`.
    pub fn matrices(&self) -> Vec<(String, String, String)> {
        self.matrices
            .iter()
            .map(|m| (m.0.clone(), m.1.clone(), m.2.clone()))
            .collect()
    }

    /// True if the matrix is real (then `y^dagger` is the transpose of `y`).
    pub fn is_real(&self, name: &str) -> bool {
        self.matrix(name).3
    }

    /// The multiplet of the row index of a letter.
    pub fn source(&self, l: &Letter) -> String {
        let m = self.matrix(&l.name);
        if l.dagger { m.2.clone() } else { m.1.clone() }
    }

    /// The multiplet of the column index of a letter.
    pub fn target(&self, l: &Letter) -> String {
        let m = self.matrix(&l.name);
        if l.dagger { m.1.clone() } else { m.2.clone() }
    }

    /// Every letter: per matrix, `y` then `y^dagger`.
    pub fn letters(&self) -> Vec<Letter> {
        self.matrices
            .iter()
            .flat_map(|m| {
                [false, true].map(|dagger| Letter {
                    name: m.0.clone(),
                    dagger,
                })
            })
            .collect()
    }

    /// True if `word` maps the space of `start` to that of `end`.
    pub fn valid(&self, word: &[Letter], start: &str, end: &str) -> bool {
        let mut cur = start.to_owned();
        for l in word {
            if self.source(l) != cur {
                return false;
            }
            cur = self.target(l);
        }
        cur == end
    }

    /// All words with `degree` letters from `start` to `end`.
    pub fn words(&self, start: &str, end: &str, degree: usize) -> Vec<Word> {
        let letters = self.letters();
        let mut out = Vec::new();
        fn rec(
            a: &FlavourAlgebra,
            letters: &[Letter],
            cur: &str,
            end: &str,
            degree: usize,
            word: &mut Word,
            out: &mut Vec<Word>,
        ) {
            if word.len() == degree {
                if cur == end {
                    out.push(word.clone());
                }
                return;
            }
            for l in letters {
                if a.source(l) == cur {
                    word.push(l.clone());
                    rec(a, letters, &a.target(l), end, degree, word, out);
                    word.pop();
                }
            }
        }
        rec(
            self,
            &letters,
            start,
            end,
            degree,
            &mut Vec::new(),
            &mut out,
        );
        out
    }

    /// The traces of closed words with `degree >= 1` letters (canonical, sorted).
    pub fn traces(&self, degree: usize) -> Vec<Word> {
        if degree == 0 {
            return Vec::new();
        }
        let found: BTreeSet<Word> = self
            .multiplets
            .iter()
            .flat_map(|m| self.words(m, m, degree))
            .map(|w| canonical_trace(&w))
            .collect();
        found.into_iter().collect()
    }

    /// Every structure of total `degree` with the given start and end
    /// multiplets and at most `max_traces` traces. Sorted, without repetitions.
    pub fn structures(
        &self,
        starts: &[String],
        ends: &[String],
        degree: usize,
        max_traces: usize,
    ) -> Vec<Structure> {
        if starts.len() != ends.len() {
            return Vec::new();
        }
        let n = starts.len();
        let mut out: BTreeSet<Structure> = BTreeSet::new();
        for perm in perms(n) {
            for n_tr in 0..=max_traces {
                for parts in compositions(degree, n + n_tr, n) {
                    let chain_opts: Vec<Vec<Word>> = (0..n)
                        .map(|i| self.words(&starts[i], &ends[perm[i]], parts[i]))
                        .collect();
                    let trace_opts: Vec<Vec<Word>> =
                        parts[n..].iter().map(|d| self.traces(*d)).collect();
                    for chains in product(&chain_opts) {
                        for trs in product(&trace_opts) {
                            let mut traces = trs.clone();
                            traces.sort();
                            out.insert(Structure {
                                chains: (0..n).map(|i| (i, chains[i].clone(), perm[i])).collect(),
                                traces,
                            });
                        }
                    }
                }
            }
        }
        out.into_iter().collect()
    }
}

fn perms(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    // lexicographic order, as itertools.permutations
    fn rec(n: usize, used: &mut Vec<bool>, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if cur.len() == n {
            out.push(cur.clone());
            return;
        }
        for k in 0..n {
            if !used[k] {
                used[k] = true;
                cur.push(k);
                rec(n, used, cur, out);
                cur.pop();
                used[k] = false;
            }
        }
    }
    rec(n, &mut vec![false; n], &mut Vec::new(), &mut out);
    out
}

fn product(opts: &[Vec<Word>]) -> Vec<Vec<Word>> {
    let mut out: Vec<Vec<Word>> = vec![Vec::new()];
    for o in opts {
        let mut next = Vec::new();
        for p in &out {
            for w in o {
                let mut q = p.clone();
                q.push(w.clone());
                next.push(q);
            }
        }
        out = next;
    }
    out
}

/// Tuples of `parts` non-negative integers summing to `total`; entries after
/// the first `free` are `>= 1` (trace degrees).
fn compositions(total: usize, parts: usize, free: usize) -> Vec<Vec<usize>> {
    if parts == 0 {
        return if total == 0 {
            vec![Vec::new()]
        } else {
            Vec::new()
        };
    }
    let lo = if free > 0 { 0 } else { 1 };
    let mut out = Vec::new();
    for k in lo..=total {
        for mut rest in compositions(total - k, parts - 1, free.saturating_sub(1)) {
            rest.insert(0, k);
            out.push(rest);
        }
    }
    out
}

/// The flavour structures of the hermitian field-renormalisation matrix `Z_f`
/// of `degree`: `(structure, +1)` for `(W + W^dagger)/2`, `(structure, -1)` for
/// `i (W - W^dagger)/2`; a self-conjugate structure once with `+1`.
pub fn field_renormalisation_words(
    algebra: &FlavourAlgebra,
    multiplet: &str,
    degree: usize,
    max_traces: usize,
) -> Vec<(Structure, i32)> {
    let mut out = Vec::new();
    let mut seen = BTreeSet::new();
    let m = [multiplet.to_owned()];
    for st in algebra.structures(&m, &m, degree, max_traces) {
        if seen.contains(&st) {
            continue;
        }
        let conj = st.conjugate();
        seen.insert(st.clone());
        seen.insert(conj.clone());
        out.push((st.clone(), 1));
        if conj != st {
            out.push((st, -1));
        }
    }
    out
}

// ------------------------------------------------------------------------------------------ values over GF(p)

/// A deterministic stream of residues (splitmix64 over a seed hashed from the
/// prime, the salt and the class): independent across salts.
struct Stream {
    state: u64,
}

impl Stream {
    fn new(p: u64, salt: u64, class: &[String]) -> Self {
        let mut h: u64 = 0x9e37_79b9_7f4a_7c15 ^ p.wrapping_mul(0x100_0000_01b3);
        let mut mix = |x: u64| {
            h ^= x;
            h = h.wrapping_mul(0xff51_afd7_ed55_8ccd);
            h ^= h >> 33;
        };
        mix(salt);
        for c in class {
            for b in c.bytes() {
                mix(u64::from(b));
            }
            mix(0xff);
        }
        Stream { state: h }
    }

    fn next(&mut self, p: u64) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        (z ^ (z >> 31)) % p
    }
}

type Mat = Vec<Vec<u64>>;

/// Random flavour data of one sample: start and end vectors, and per letter its matrix.
struct FlavourSample {
    starts: Vec<Vec<u64>>,
    ends: Vec<Vec<u64>>,
    letters: Vec<(Letter, Mat)>,
}

fn matmul(f: &PrimeField, a: &Mat, b: &Mat) -> Mat {
    let n = a.len();
    (0..n)
        .map(|i| {
            (0..n)
                .map(|k| (0..n).fold(0, |acc, j| f.add(acc, f.mul(a[i][j], b[j][k]))))
                .collect()
        })
        .collect()
}

fn draw(
    algebra: &FlavourAlgebra,
    nf: usize,
    n_starts: usize,
    n_ends: usize,
    f: &PrimeField,
    s: &mut Stream,
) -> FlavourSample {
    let p = f.p();
    let vec = |s: &mut Stream| (0..nf).map(|_| s.next(p)).collect::<Vec<u64>>();
    let starts = (0..n_starts).map(|_| vec(s)).collect();
    let ends = (0..n_ends).map(|_| vec(s)).collect();
    let mut letters = Vec::new();
    for (name, _, _) in algebra.matrices() {
        let y: Mat = (0..nf)
            .map(|_| (0..nf).map(|_| s.next(p)).collect())
            .collect();
        // the formal conjugate is an independent variable unless the matrix is real
        let conj: Mat = if algebra.is_real(&name) {
            y.clone()
        } else {
            (0..nf)
                .map(|_| (0..nf).map(|_| s.next(p)).collect())
                .collect()
        };
        let ydag: Mat = (0..nf)
            .map(|i| (0..nf).map(|j| conj[j][i]).collect())
            .collect();
        letters.push((
            Letter {
                name: name.clone(),
                dagger: false,
            },
            y,
        ));
        letters.push((Letter { name, dagger: true }, ydag));
    }
    FlavourSample {
        starts,
        ends,
        letters,
    }
}

fn structure_value(f: &PrimeField, nf: usize, st: &Structure, smp: &FlavourSample) -> u64 {
    let product = |w: &Word| -> Mat {
        let mut out: Mat = (0..nf)
            .map(|i| (0..nf).map(|j| u64::from(i == j)).collect())
            .collect();
        for l in w {
            let m = &smp
                .letters
                .iter()
                .find(|(x, _)| x == l)
                .expect("a letter")
                .1;
            out = matmul(f, &out, m);
        }
        out
    };
    let mut total = 1u64;
    for (i, w, j) in &st.chains {
        let m = product(w);
        let a = &smp.starts[*i];
        let b = &smp.ends[*j];
        let mut v = 0;
        for r in 0..nf {
            for c in 0..nf {
                v = f.add(v, f.mul(a[r], f.mul(m[r][c], b[c])));
            }
        }
        total = f.mul(total, v);
    }
    for w in &st.traces {
        let m = product(w);
        let tr = (0..nf).fold(0, |acc, i| f.add(acc, m[i][i]));
        total = f.mul(total, tr);
    }
    total
}

/// The lexicographically first independent columns of a matrix over `GF(p)`
/// (greedy, exact).
pub fn independent_columns(f: &PrimeField, columns: &[Vec<u64>]) -> Vec<usize> {
    let mut basis: Vec<(usize, Vec<u64>)> = Vec::new(); // (pivot row, reduced vector)
    let mut out = Vec::new();
    for (k, col) in columns.iter().enumerate() {
        let mut v = col.clone();
        for (piv, b) in &basis {
            if v[*piv] != 0 {
                let c = v[*piv];
                for r in 0..v.len() {
                    v[r] = f.sub(v[r], f.mul(c, b[r]));
                }
            }
        }
        if let Some(piv) = v.iter().position(|x| *x != 0) {
            let inv = f.inv(v[piv]).expect("a non-zero pivot");
            for x in &mut v {
                *x = f.mul(*x, inv);
            }
            basis.push((piv, v));
            out.push(k);
        }
    }
    out
}

/// Margin of samples beyond the number of structures (as the oracle).
const MARGIN: usize = 4;

/// The flavour structures a coefficient may carry at loop order `order`.
pub struct FlavourStructures {
    algebra: FlavourAlgebra,
    nf: usize,
    /// a symbolic multiplicity: `(model, multiplicity, declared minimum of M)`
    symbolic: Option<(String, String, usize)>,
    /// the two prime fields of the certificate of a symbolic multiplicity (a caller may pass fields
    /// independent of the producer's, [`Self::with_certificate_fields`])
    certificate: [PrimeField; 2],
    order: u32,
    weights: Vec<(String, Q)>,
    fields_model: Vec<(String, Option<Role>, Option<String>)>,
}

impl FlavourStructures {
    /// The structures of `model` at loop order `order`; the loop weights of the
    /// matrices are derived from `S_0` ([`ParameterSpace`]).
    ///
    /// # Errors
    ///
    /// [`FlavourError::Weights`], [`FlavourError::NonPositiveWeight`].
    pub fn new(model: &Model, order: u32) -> Result<Self, FlavourError> {
        let algebra = FlavourAlgebra::new(model);
        let mut weights = Vec::new();
        if algebra.active() {
            let brst = Brst::new(model);
            let action = brst
                .action()
                .map_err(|e| FlavourError::Weights(e.to_string()))?;
            let space = ParameterSpace::new(model, action, &[])
                .map_err(|e| FlavourError::Weights(e.to_string()))?;
            for (n, w) in space.matrix_weights() {
                weights.push((n.clone(), Q::from_rational(w)));
            }
            if weights.iter().any(|(_, w)| *w <= Q::int(0)) {
                return Err(FlavourError::NonPositiveWeight);
            }
        }
        let fields_model = model
            .fields()
            .iter()
            .map(|f| {
                (
                    f.name.clone(),
                    flavour_role(model, &f.name),
                    f.multiplet.clone(),
                )
            })
            .collect();
        let symbolic = match (model.multiplicity().symbol(), model.sampling()) {
            (Some(symbol), Some(sampling)) => Some((
                model.name().to_owned(),
                symbol.to_owned(),
                sampling.minimum,
            )),
            _ => None,
        };
        Ok(FlavourStructures {
            algebra,
            nf: model.generations(),
            symbolic,
            certificate: [PrimeField::standard(), PrimeField::second()],
            order,
            weights,
            fields_model,
        })
    }

    /// The same structures with another pair of prime fields for the
    /// certificate of a symbolic multiplicity ([`Self::by_degree`] and its
    /// callers: fields independent of those that produced the values). The
    /// default is `PrimeField::standard()` and `PrimeField::second()`. A
    /// numeric multiplicity does not use them (its route is unchanged).
    pub fn with_certificate_fields(mut self, first: PrimeField, second: PrimeField) -> Self {
        self.certificate = [first, second];
        self
    }

    /// The two prime fields of the certificate.
    pub fn certificate_fields(&self) -> &[PrimeField; 2] {
        &self.certificate
    }

    /// True if the model has flavour matrices.
    pub fn active(&self) -> bool {
        self.algebra.active()
    }

    /// The loop order.
    pub fn order(&self) -> u32 {
        self.order
    }

    /// The algebra.
    pub fn algebra(&self) -> &FlavourAlgebra {
        &self.algebra
    }

    /// The loop weight of a structure.
    pub fn weight(&self, st: &Structure) -> Q {
        let w = |name: &str| {
            self.weights
                .iter()
                .find(|(n, _)| n == name)
                .map(|(_, w)| *w)
                .unwrap_or(Q::int(0))
        };
        st.chains
            .iter()
            .map(|(_, w, _)| w)
            .chain(st.traces.iter())
            .flat_map(|w| w.iter())
            .fold(Q::int(0), |acc, l| acc + w(&l.name))
    }

    fn multiplets(&self, fields: &[String]) -> (Vec<String>, Vec<String>) {
        let mut starts = Vec::new();
        let mut ends = Vec::new();
        for n in fields {
            if let Some((_, role, m)) = self.fields_model.iter().find(|(x, _, _)| x == n) {
                let m = m.clone().unwrap_or_default();
                match role {
                    Some(Role::Start) => starts.push(m),
                    Some(Role::End) => ends.push(m),
                    None => {}
                }
            }
        }
        (starts, ends)
    }

    /// `[(degree, independent structures)]` for a part of grade `grade` of the
    /// class `fields`: structures from the class's start to its end multiplets
    /// with at most `order` traces and weight `<= 2 order - grade`, each degree
    /// reduced to its lexicographically first independent subset, confirmed on
    /// a second prime and salt. Without flavour: `[(0, [trivial])]`. For a
    /// symbolic multiplicity every structure is kept and certified per degree
    /// ([`Self::certify`] with `ng_degree` = the loop order, `N_g^0 .. N_g^l`, on
    /// the certificate's prime fields).
    ///
    /// # Errors
    ///
    /// [`FlavourError::Unconfirmed`]; for a symbolic multiplicity
    /// [`FlavourError::SamplingTooSmall`], [`FlavourError::RankDeficient`],
    /// [`FlavourError::NumericFlavourTrace`], [`FlavourError::CertificatePrimes`].
    pub fn by_degree(
        &self,
        fields: &[String],
        grade: Q,
    ) -> Result<Vec<(usize, Vec<Structure>)>, FlavourError> {
        if !self.active() {
            return Ok(vec![(0, vec![Structure::default()])]);
        }
        let bound = Q::int(2 * i128::from(self.order)) - grade;
        let (starts, ends) = self.multiplets(fields);
        let wmin = self
            .weights
            .iter()
            .map(|(_, w)| *w)
            .min()
            .expect("an active algebra");
        let mut out = Vec::new();
        let mut k = 0usize;
        while Q::int(k as i128) * wmin <= bound {
            let found: Vec<Structure> = self
                .algebra
                .structures(&starts, &ends, k, self.order as usize)
                .into_iter()
                .filter(|st| self.weight(st) <= bound)
                .collect();
            if !found.is_empty() {
                out.push((k, self.independent(fields, &starts, &ends, &found, k)?));
            }
            k += 1;
        }
        Ok(out)
    }

    /// The number of independent structures of all degrees.
    ///
    /// # Errors
    ///
    /// As [`FlavourStructures::by_degree`].
    pub fn count(&self, fields: &[String], grade: Q) -> Result<u64, FlavourError> {
        Ok(self
            .by_degree(fields, grade)?
            .iter()
            .map(|(_, v)| v.len() as u64)
            .sum())
    }

    fn pivots(
        &self,
        f: &PrimeField,
        salt: u64,
        fields: &[String],
        n_starts: usize,
        n_ends: usize,
        structures: &[Structure],
    ) -> Vec<usize> {
        let n = structures.len() + MARGIN;
        let mut s = Stream::new(f.p(), salt, fields);
        let samples: Vec<FlavourSample> = (0..n)
            .map(|_| draw(&self.algebra, self.nf, n_starts, n_ends, f, &mut s))
            .collect();
        let columns: Vec<Vec<u64>> = structures
            .iter()
            .map(|st| {
                samples
                    .iter()
                    .map(|smp| structure_value(f, self.nf, st, smp))
                    .collect()
            })
            .collect();
        independent_columns(f, &columns)
    }

    fn independent(
        &self,
        fields: &[String],
        starts: &[String],
        ends: &[String],
        structures: &[Structure],
        degree: usize,
    ) -> Result<Vec<Structure>, FlavourError> {
        if self.symbolic.is_some() {
            // a symbolic multiplicity: every structure is kept, the bound checked and the
            // full rank of structures x N_g^0..N_g^l certified on the certificate's fields
            self.certify(fields, structures, degree, self.order, &self.certificate)?;
            return Ok(structures.to_vec());
        }
        let salt = 1000 * (degree as u64 + 1) + 7;
        let first = self.pivots(
            &PrimeField::standard(),
            salt,
            fields,
            starts.len(),
            ends.len(),
            structures,
        );
        let second = self.pivots(
            &PrimeField::second(),
            salt ^ 0x5eed_0002,
            fields,
            starts.len(),
            ends.len(),
            structures,
        );
        if first != second {
            return Err(FlavourError::Unconfirmed {
                class: fields.to_vec(),
                degree,
                first: format!("{first:?}"),
                second: format!("{second:?}"),
            });
        }
        Ok(first.into_iter().map(|k| structures[k].clone()).collect())
    }
}

impl FlavourStructures {
    /// The sampling size a structure needs: its letters, plus one per open
    /// chain (a trace part of `w` letters has no relation at `M >= w`; a chain
    /// is a trace with one more, rank-one, matrix).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::flavour::{FlavourStructures, Letter, Structure};
    ///
    /// let y = |n: &str, dagger| Letter { name: n.into(), dagger };
    /// let chain = Structure { chains: vec![(0, vec![y("y_u", true)], 0)], traces: vec![vec![y("y_d", false), y("y_d", true)]] };
    /// assert_eq!(FlavourStructures::needed_sampling(&chain), 4);
    /// ```
    pub fn needed_sampling(structure: &Structure) -> usize {
        structure.degree() + structure.chains.len()
    }

    /// A symbolic multiplicity: refuses a structure whose need
    /// ([`Self::needed_sampling`]) exceeds the declared minimum of the sampling
    /// size. `Ok` for a numeric multiplicity. [`Self::certify`] runs it first.
    ///
    /// # Errors
    ///
    /// [`FlavourError::SamplingTooSmall`].
    pub fn check_sampling(
        &self,
        fields: &[String],
        structures: &[Structure],
    ) -> Result<(), FlavourError> {
        let Some((_, _, minimum)) = &self.symbolic else {
            return Ok(());
        };
        for st in structures {
            let needed = Self::needed_sampling(st);
            if needed > *minimum {
                return Err(FlavourError::SamplingTooSmall {
                    class: fields.to_vec(),
                    structure: st.to_string(),
                    needed,
                    minimum: *minimum,
                });
            }
        }
        Ok(())
    }

    /// The full-rank certificate of a symbolic multiplicity: first the bound ([`Self::check_sampling`]: every structure
    /// needs at most the declared minimum of the sampling size), then the rank ([`Self::certify_unchecked`]): the
    /// values of the `structures` times `N_g^k` (`k = 0..=ng_degree`, `N_g` an independent random value per sample) on
    /// `count + 4` random samples of the sampling size have rank `count = structures x (ng_degree + 1)` on the first
    /// prime field `primes[0]` and salt AND on the second `primes[1]` and an independent salt (two different primes,
    /// else [`FlavourError::CertificatePrimes`]: the caller passes fields independent of those that produced its
    /// values). An empty trace is refused before anything is evaluated.
    ///
    /// # Errors
    ///
    /// [`FlavourError::SamplingTooSmall`] (first); [`FlavourError::RankDeficient`];
    /// [`FlavourError::NumericFlavourTrace`] for an empty trace of a symbolic model.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, flavour::{FlavourError, FlavourStructures, Letter, Structure}, spec::{Model, SamplingSize}};
    ///
    /// let model = Model::builtin_sampled("sm_ng", SamplingSize { minimum: 5, margin: 0 })?;
    /// let fs = FlavourStructures::new(&model, 1)?;
    /// let class: Vec<String> = ["Q", "Ubar", "H"].map(String::from).to_vec();
    /// let ud = Structure { chains: vec![(0, vec![Letter { name: "y_u".into(), dagger: true }], 0)], traces: vec![] };
    /// let primes = [PrimeField::standard(), PrimeField::second()];
    /// assert_eq!(fs.certify(&class, &[ud.clone()], 1, 2, &primes)?, 3); // [y_u^dag] N_g^0..2
    /// // the same structure twice: refused
    /// assert!(matches!(fs.certify(&class, &[ud.clone(), ud.clone()], 1, 0, &primes), Err(FlavourError::RankDeficient { .. })));
    /// // one prime twice: refused
    /// let same = [PrimeField::standard(), PrimeField::standard()];
    /// assert!(matches!(fs.certify(&class, &[ud], 1, 0, &same), Err(FlavourError::CertificatePrimes(_))));
    /// // a structure that needs more than the declared minimum: refused before the rank
    /// let small = FlavourStructures::new(&Model::builtin_sampled("sm_ng", SamplingSize { minimum: 2, margin: 0 })?, 1)?;
    /// let y = |n: &str, dagger| Letter { name: n.into(), dagger };
    /// let long = Structure { chains: vec![(0, vec![y("y_u", true)], 0)], traces: vec![vec![y("y_d", false), y("y_d", true)]] };
    /// assert!(matches!(small.certify(&class, &[long], 3, 0, &primes), Err(FlavourError::SamplingTooSmall { needed: 4, minimum: 2, .. })));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn certify(
        &self,
        fields: &[String],
        structures: &[Structure],
        degree: usize,
        ng_degree: u32,
        primes: &[PrimeField; 2],
    ) -> Result<usize, FlavourError> {
        self.check_sampling(fields, structures)?;
        self.certify_unchecked(fields, structures, degree, ng_degree, primes)
    }

    /// The rank part of [`Self::certify`] WITHOUT the bound check: only for the
    /// plants of the rank route (a trace identity at a size below the bound).
    /// Every caller that decides uses [`Self::certify`].
    ///
    /// # Errors
    ///
    /// As [`Self::certify`] but [`FlavourError::SamplingTooSmall`].
    #[doc(hidden)]
    pub fn certify_unchecked(
        &self,
        fields: &[String],
        structures: &[Structure],
        degree: usize,
        ng_degree: u32,
        primes: &[PrimeField; 2],
    ) -> Result<usize, FlavourError> {
        if primes[0].p() == primes[1].p() {
            return Err(FlavourError::CertificatePrimes(primes[0].p()));
        }
        if let Some((model, multiplicity, _)) = &self.symbolic
            && let Some(st) = structures.iter().find(|st| st.traces.iter().any(Vec::is_empty))
        {
            return Err(FlavourError::NumericFlavourTrace(
                crate::spec::NumericFlavourTrace {
                    model: model.clone(),
                    multiplicity: multiplicity.clone(),
                    site: "flavour (structure values)".into(),
                    what: format!("the empty trace of {st:?}"),
                },
            ));
        }
        let (starts, ends) = self.multiplets(fields);
        let powers = ng_degree as usize + 1;
        let expected = structures.len() * powers;
        let rank = |f: &PrimeField, salt: u64| -> usize {
            let n = expected + MARGIN;
            let mut s = Stream::new(f.p(), salt, fields);
            let mut samples = Vec::with_capacity(n);
            for _ in 0..n {
                let smp = draw(&self.algebra, self.nf, starts.len(), ends.len(), f, &mut s);
                let ng = s.next(f.p());
                samples.push((smp, ng));
            }
            let mut columns: Vec<Vec<u64>> = Vec::with_capacity(expected);
            for st in structures {
                let values: Vec<(u64, u64)> = samples
                    .iter()
                    .map(|(smp, ng)| (structure_value(f, self.nf, st, smp), *ng))
                    .collect();
                for k in 0..powers {
                    columns.push(
                        values
                            .iter()
                            .map(|(v, ng)| f.mul(*v, f.pow(*ng, k as u64)))
                            .collect(),
                    );
                }
            }
            independent_columns(f, &columns).len()
        };
        let salt = 2000 * (degree as u64 + 1) + 11 + 97 * u64::from(ng_degree);
        let first = rank(&primes[0], salt);
        let second = rank(&primes[1], salt ^ 0x5eed_0003);
        if first != expected || second != expected {
            return Err(FlavourError::RankDeficient {
                class: fields.to_vec(),
                degree,
                expected,
                first,
                second,
                sampling: self.nf,
            });
        }
        Ok(expected)
    }
}

/// The derived minimum of the sampling size of a symbolic multiplicity at loop order `l` for these classes: a class
/// with `n` legs (ghosts and sources counted) carries words of weight `w <= 2 l + n - 2`, and a class of fewer than two
/// legs (a pure trace sector, as `by_degree(&[], 0)` reads it) `w <= 2 l`; a class with flavoured legs has an open
/// chain per start leg (the empty chain `[1]` included), which needs one more (`M >= w + chains`), a class without
/// flavoured legs only traces (`M >= w`); at least 2. The declared margin is added by the caller
/// ([`crate::spec::SamplingSize`]); both are recorded. The classes must be EVERY class the step evaluates, the ghost-2
/// classes of the Wess-Zumino image included: [`crate::classes::step_sampling_minimum`] takes them from the model's
/// enumeration.
///
/// It takes a built model because the flavour roles of the legs (sources,
/// conjugates) are read from the model's field table; a symbolic model is
/// built only at a sampling size, but the roles and the answer do not depend
/// on it (any size, e.g. the model the classes were enumerated with).
///
/// # Errors
///
/// [`FlavourError::NotSymbolic`] for a numeric multiplicity (one generation
/// has no flavour slot, several generations are no symbolic model);
/// [`FlavourError::UnknownField`] for a field the model does not have.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{flavour::{FlavourError, sampling_minimum}, spec::{Model, SamplingSize}};
///
/// let model = Model::builtin_sampled("sm_ng", SamplingSize { minimum: 2, margin: 0 })?;
/// let class = |c: &[&str]| c.iter().map(|x| x.to_string()).collect::<Vec<_>>();
/// // Q Ubar H at one loop: w <= 3, one chain
/// assert_eq!(sampling_minimum(&model, 1, &[class(&["Q", "Ubar", "H"])])?, 4);
/// // and H H Hdag Hdag at two loops: w <= 6, traces only
/// assert_eq!(sampling_minimum(&model, 2, &[class(&["Q", "Ubar", "H"]), class(&["H", "H", "Hdag", "Hdag"])])?, 6);
/// // the empty class at two loops: traces of weight 4
/// assert_eq!(sampling_minimum(&model, 2, &[vec![]])?, 4);
/// assert!(matches!(sampling_minimum(&model, 1, &[class(&["Q", "Ubar_typo", "H"])]), Err(FlavourError::UnknownField { .. })));
/// let one = Model::builtin("sm_one_family")?;
/// assert!(matches!(sampling_minimum(&one, 1, &[class(&["Q", "Ubar", "H"])]), Err(FlavourError::NotSymbolic(_))));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn sampling_minimum(
    model: &Model,
    loop_order: u32,
    classes: &[Vec<String>],
) -> Result<usize, FlavourError> {
    if !model.is_symbolic() {
        return Err(FlavourError::NotSymbolic(model.name().to_owned()));
    }
    let mut minimum = 2usize;
    for class in classes {
        if let Some(field) = class.iter().find(|f| model.fields().get(f).is_none()) {
            return Err(FlavourError::UnknownField {
                model: model.name().to_owned(),
                field: field.clone(),
                class: class.clone(),
            });
        }
        let weight = 2 * loop_order as usize + class.len().max(2) - 2;
        let chains = class
            .iter()
            .filter(|f| flavour_role(model, f) == Some(Role::Start))
            .count();
        minimum = minimum.max(weight + chains);
    }
    Ok(minimum)
}

/// `(starts, ends)` multiplets of a class (re-export of
/// [`crate::classes::flavour_multiplets`] for the flavour layer's callers).
pub fn class_multiplets(model: &Model, fields: &[String]) -> (Vec<String>, Vec<String>) {
    flavour_multiplets(model, fields)
}

// ------------------------------------------------------------------------------------------ spurion charges

/// The `N_f x N_f` values of a structure with one chain (entry `(i, j)`: the
/// structure on the unit vectors `e_i`, `e_j`), or `1 x 1` for a trace structure.
fn structure_matrix(f: &PrimeField, nf: usize, st: &Structure, smp: &FlavourSample) -> Mat {
    let product = |w: &Word| -> Mat {
        let mut out: Mat = (0..nf)
            .map(|i| (0..nf).map(|j| u64::from(i == j)).collect())
            .collect();
        for l in w {
            let m = &smp
                .letters
                .iter()
                .find(|(x, _)| x == l)
                .expect("a letter")
                .1;
            out = matmul(f, &out, m);
        }
        out
    };
    let mut trace = 1u64;
    for w in &st.traces {
        let m = product(w);
        trace = f.mul(trace, (0..nf).fold(0, |acc, i| f.add(acc, m[i][i])));
    }
    match st.chains.first() {
        None => vec![vec![trace]],
        Some((_, w, _)) => product(w)
            .into_iter()
            .map(|r| r.into_iter().map(|x| f.mul(x, trace)).collect())
            .collect(),
    }
}

/// One global symmetry: per matter multiplet, its charge matrix as
/// `(structure, charge)` pairs (zero entries omitted).
pub type SpurionCharge = Vec<(
    String,
    Vec<(Structure, symbolica::domains::rational::Rational)>,
)>;

/// A basis of the global symmetries of the classical action that commute with
/// the gauge group and act on every matter multiplet `f` by a charge matrix
/// `X_f` that is a polynomial spurion tensor (a combination of the flavour
/// structures from `f` to `f`, trace structures for a multiplet without
/// flavour slot, at loop order `order`). Conditions: every Yukawa term
/// invariant, `-X_R y + y X_C + sigma q_phi y = 0` as an identity of matrix
/// polynomials, and every potential term. Exact: imposed on random matrices
/// over several primes, the reduced null space reconstructed (certified on a
/// further prime). Without flavour matrices: the phases of whole multiplets.
///
/// # Errors
///
/// From the flavour layer and the exact arithmetic.
pub fn spurion_charges(model: &Model, order: u32) -> Result<Vec<SpurionCharge>, FlavourError> {
    use crate::exact::{PrimeSequence, reconstruct_rationals_over};
    let fs = FlavourStructures::new(model, order)?;
    let spec = model.spec();
    let names: Vec<String> = spec
        .fermions
        .iter()
        .map(|f| f.name.clone())
        .chain(
            spec.scalars
                .iter()
                .filter(|s| s.complex)
                .map(|s| s.name.clone()),
        )
        .collect();
    let multiplet_class = |n: &str| -> Vec<String> {
        let mut v: Vec<String> = model
            .fields()
            .iter()
            .filter(|f| f.multiplet.as_deref() == Some(n) && !f.is_source())
            .map(|f| f.name.clone())
            .collect();
        v.sort_by_key(|x| model.fields().order(x).unwrap_or(usize::MAX));
        v
    };
    let flat =
        |v: Vec<(usize, Vec<Structure>)>| v.into_iter().flat_map(|(_, ws)| ws).collect::<Vec<_>>();
    let traces = flat(fs.by_degree(&[], Q::int(0))?);
    let plain = |n: &str| !fs.active() || flavour_role(model, &multiplet_class(n)[0]).is_none();
    let mut per_name: Vec<(String, Vec<Structure>)> = Vec::new();
    for n in &names {
        let ws = if plain(n) {
            traces.clone()
        } else {
            flat(fs.by_degree(&multiplet_class(n), Q::int(0))?)
        };
        per_name.push((n.clone(), ws));
    }
    let unknowns: Vec<(String, Structure)> = per_name
        .iter()
        .flat_map(|(n, ws)| ws.iter().map(move |w| (n.clone(), w.clone())))
        .collect();
    let index = |n: &str, w: &Structure| unknowns.iter().position(|(a, b)| a == n && b == w);
    let n_samples = if fs.active() { unknowns.len() + 2 } else { 1 };
    let nf = model.generations();
    let rows_for = |field: &PrimeField| -> Vec<Vec<u64>> {
        let mut stream = Stream::new(field.p(), 11, &names);
        let samples: Vec<FlavourSample> = (0..n_samples)
            .map(|_| draw(&fs.algebra, nf, 0, 0, field, &mut stream))
            .collect();
        let mut rows: Vec<Vec<u64>> = Vec::new();
        for y in &spec.yukawas {
            let matrix = model.is_matrix(&y.coupling);
            let fi = model
                .fields()
                .get(&y.scalar)
                .expect("the scalar of a Yukawa term");
            let sigma: i64 = if fi.kind == FieldKind::Scalar { 1 } else { -1 };
            let scalar = fi.multiplet.clone().unwrap_or_default();
            for smp in &samples {
                let yv: Mat = if matrix {
                    let l = Letter {
                        name: y.coupling.clone(),
                        dagger: false,
                    };
                    smp.letters
                        .iter()
                        .find(|(x, _)| *x == l)
                        .expect("a matrix")
                        .1
                        .clone()
                } else {
                    vec![vec![1]]
                };
                let dim = yv.len();
                let mut block = vec![vec![0u64; unknowns.len()]; dim * dim];
                for (side, sign) in [
                    (y.fermion_bar.as_str(), -1i64),
                    (y.fermion.as_str(), 1),
                    (scalar.as_str(), sigma),
                ] {
                    let Some((_, ws)) = per_name.iter().find(|(n, _)| n == side) else {
                        continue;
                    };
                    for w in ws {
                        let x = structure_matrix(field, nf, w, smp);
                        let term: Mat = if plain(side) {
                            yv.iter()
                                .map(|r| r.iter().map(|v| field.mul(*v, x[0][0])).collect())
                                .collect()
                        } else if side == y.fermion_bar {
                            matmul(field, &x, &yv)
                        } else {
                            matmul(field, &yv, &x)
                        };
                        let k = index(side, w).expect("an unknown");
                        for i in 0..dim {
                            for j in 0..dim {
                                let t = if sign < 0 {
                                    field.neg(term[i][j])
                                } else {
                                    term[i][j]
                                };
                                block[i * dim + j][k] = field.add(block[i * dim + j][k], t);
                            }
                        }
                    }
                }
                rows.extend(block);
            }
        }
        for t in &spec.potential {
            for w in &traces {
                let mut row = vec![0u64; unknowns.len()];
                for (a, b) in &t.bilinears {
                    if let Some(k) = index(a, w) {
                        row[k] = field.sub(row[k], 1);
                    }
                    if let Some(k) = index(b, w) {
                        row[k] = field.add(row[k], 1);
                    }
                }
                rows.push(row);
            }
        }
        rows
    };
    let n = unknowns.len();
    let compute = |field: &PrimeField| -> Result<Vec<u64>, FlavourError> {
        let rows = rows_for(field);
        let columns: Vec<Vec<u64>> = (0..n)
            .map(|j| rows.iter().map(|r| r[j]).collect())
            .collect();
        let (vectors, _) = crate::baction::nullspace_free(field, &columns);
        Ok(vectors.into_iter().flatten().collect())
    };
    let flat = reconstruct_rationals_over(PrimeSequence::standard(), 8, |f: &PrimeField| {
        compute(f).map_err(|e| crate::exact::ExactError::ShapeMismatch(e.to_string()))
    })
    .map_err(|e| FlavourError::Arithmetic(e.to_string()))?;
    Ok(flat
        .chunks(n.max(1))
        .filter(|_| n > 0)
        .map(|v| {
            names
                .iter()
                .map(|name| {
                    let entries = unknowns
                        .iter()
                        .zip(v)
                        .filter(|((m, _), c)| m == name && !c.is_zero())
                        .map(|((_, w), c)| (w.clone(), c.clone()))
                        .collect();
                    (name.clone(), entries)
                })
                .collect()
        })
        .collect())
}
