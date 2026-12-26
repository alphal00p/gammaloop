//! Equality BY VALUE of two densities whose canonical forms differ (the binding decision): the difference is evaluated
//! with the library's evaluation machinery ([`Fingerprinter`]: exact plane-wave fingerprints on random samples, in the
//! dimensions of rule 1, [`crate::orders::zero_decision_dimensions`]) on TWO prime fields drawn AFTER both inputs are
//! read and independent of every field the producer can have used, with a full-rank certificate on the samples. It
//! never calls the producer's comparison or zero decision (`compare_stores`, `certified_zero`,
//! `recorded_zero_decision`, `fingerprint::is_zero`, `dirac_basis::decide_zero`).
//!
//! - **The fields** ([`verification_fields`]): `find(start, STANDARD_SQUARES)` from starts derived from a hash of both
//!   inputs' digests and the domain, in `[2^28, 2^29 + 2^27)`, i.e. BELOW `2^30`: every prime the library draws
//!   (`PrimeField::standard`, `second`, the reconstruction sequence `PrimeSequence`, which starts at `2^30 + 2^25`) is
//!   above `2^30`; a prime that a ledger record mentions is skipped as well.
//! - **The certificate** ([`value_zero`], [`certificate_size`]): per class, the distinct monomials of both sides are
//!   columns of a fingerprint matrix on one draw of `n + STABILITY_SAMPLES` samples. Starting at
//!   `n = FIRST_SAMPLES`, `n` doubles until the rank of the first `n` rows is below `n` AND equals the rank of all
//!   `n + STABILITY_SAMPLES` rows (the samples over-determine the span of the class's monomials, and further samples do
//!   not raise its rank), so that a difference that vanishes on them is zero on that span. The difference is then
//!   evaluated on the same samples, in every dimension of rule 1, on both fields; both fields must agree. A non-zero
//!   difference without columns has no certificate (refused).
//! - **`pi`**: the loop factor `(16 pi^2)^-L` stays in the coefficients; `pi` is transcendental, so it gets an
//!   independent random value in each field (an identity of the two sides holds for every value).
//! - **D3 at a sampling size** ([`word_certificate`]): a symbolic `N_g` model evaluates flavour words on random
//!   `M x M` matrices; the distinct words of a class must be linearly independent there (full column rank of their
//!   values on random tables), else two different words could coincide at size `M`.
//!
//! A refusal of any step is [`super::VALUE_UNDECIDED`]: never a pass.

use std::collections::BTreeSet;

use sha2::{Digest, Sha256};

use super::{Refusal, VALUE_UNDECIDED, refuse};
use crate::exact::{PrimeField, STANDARD_SQUARES};
use crate::fingerprint::Fingerprinter;
use crate::flavour_words::{Alphabet, FlavourFactor};
use crate::functional::LocalFunctional;
use crate::networks::contract::Arr;
use crate::spec::Model;

/// The largest number of samples per class the certificate takes (its `n`; the stability samples come on top).
pub const MAX_SAMPLES: usize = 1024;

/// The certificate's first `n`.
pub const FIRST_SAMPLES: usize = 8;

/// The samples beyond `n` that must not raise the rank (the stability check of the certificate).
pub const STABILITY_SAMPLES: usize = 4;

/// Every prime the library draws is at or above this bound.
pub const LIBRARY_PRIMES_FROM: u64 = 1 << 30;

fn bits(seed: &str, k: u8) -> u64 {
    let d = Sha256::digest(format!("{k}:{seed}").as_bytes());
    u64::from_le_bytes(d[..8].try_into().expect("eight bytes"))
}

/// The two verification fields of a comparison (module documentation): `seed` is drawn from both inputs' digests;
/// `excluded` are primes a ledger record mentions.
pub fn verification_fields(seed: &str, excluded: &BTreeSet<u64>) -> [PrimeField; 2] {
    let pick = |base: u64, k: u8| -> PrimeField {
        let mut start = base + bits(seed, k) % (1 << 27);
        loop {
            let f = PrimeField::find(start, &STANDARD_SQUARES);
            if f.p() < LIBRARY_PRIMES_FROM && !excluded.contains(&f.p()) {
                return f;
            }
            start = f.p() + 1;
        }
    };
    let a = pick(1 << 29, 1);
    let mut b = pick(1 << 28, 2);
    if b.p() == a.p() {
        b = pick(1 << 28, 3);
    }
    [a, b]
}

/// The seed of the samples and parameter values of a comparison (from the same digests).
pub fn sample_seed(seed: &str) -> u64 {
    bits(seed, 9)
}

/// The rank of `columns` (each a vector of values in `GF(p)`) by Gaussian elimination.
pub fn rank(field: &PrimeField, columns: &[Vec<u64>]) -> usize {
    let Some(rows) = columns.first().map(Vec::len) else { return 0 };
    // row-major matrix rows x columns
    let mut m: Vec<Vec<u64>> = (0..rows).map(|r| columns.iter().map(|c| c[r]).collect()).collect();
    let cols = columns.len();
    let mut rank = 0;
    for c in 0..cols {
        let Some(p) = (rank..rows).find(|r| m[*r][c] != 0) else { continue };
        m.swap(rank, p);
        let inv = field.inv(m[rank][c]).expect("a non-zero pivot");
        for x in m[rank].iter_mut() {
            *x = field.mul(*x, inv);
        }
        let pivot = m[rank].clone();
        for (r, row) in m.iter_mut().enumerate() {
            if r != rank && row[c] != 0 {
                let f = row[c];
                for (x, y) in row.iter_mut().zip(&pivot) {
                    *x = field.sub(*x, field.mul(f, *y));
                }
            }
        }
        rank += 1;
        if rank == rows {
            break;
        }
    }
    rank
}

/// The size of the certificate of one class (module documentation): `draw(m)` returns one draw of `m` samples and the
/// columns' values on them (one vector of `m` values per column). Starting at `n = FIRST_SAMPLES`, `n` doubles until
/// the rank of the first `n` rows is below `n` and equals the rank of all `n + STABILITY_SAMPLES` rows of the same draw.
/// Returns `n`, that rank and the draw (the difference is evaluated on all its samples).
///
/// # Errors
///
/// A text: `n` beyond [`MAX_SAMPLES`] (the certificate does not close), a column of the wrong length, or the error of
/// `draw`.
pub fn certificate_size<T>(
    field: &PrimeField,
    mut draw: impl FnMut(usize) -> Result<(T, Vec<Vec<u64>>), String>,
) -> Result<(usize, usize, T), String> {
    let mut n = FIRST_SAMPLES;
    loop {
        if n > MAX_SAMPLES {
            return Err(format!("the certificate needs more than {MAX_SAMPLES} samples"));
        }
        let m = n + STABILITY_SAMPLES;
        let (samples, cols) = draw(m)?;
        if let Some(c) = cols.iter().find(|c| c.len() != m) {
            return Err(format!("a column has {} values on {m} samples", c.len()));
        }
        let first: Vec<Vec<u64>> = cols.iter().map(|c| c[..n].to_vec()).collect();
        let (r, all) = (rank(field, &first), rank(field, &cols));
        if r < n && r == all {
            return Ok((n, r, samples));
        }
        n *= 2;
    }
}

/// What decided a class by value.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ValueRecord {
    /// Zero (equal) or not.
    pub zero: bool,
    /// The dimensions (rule 1) and, per field, the samples per class that the certificate needed.
    pub detail: String,
}

/// Whether `delta` (one class) is zero by value, with the full-rank certificate on the samples of the class's
/// monomials `columns` (module documentation).
///
/// # Errors
///
/// [`VALUE_UNDECIDED`]: rule 1 out of reach for a zero, a certificate that does not close within [`MAX_SAMPLES`],
/// the two fields disagreeing, an evaluator error.
pub fn value_zero(
    model: &Model,
    delta: &LocalFunctional,
    columns: &[LocalFunctional],
    fields: &[PrimeField; 2],
    seed: u64,
) -> Result<ValueRecord, Refusal> {
    let undecided = |d: String| refuse(VALUE_UNDECIDED, d);
    if columns.is_empty() && !delta.is_zero() {
        return Err(undecided("a non-zero difference without certificate columns (its span is not bounded)".into()));
    }
    let (dims, beyond) = crate::orders::zero_decision_dimensions(delta).map_err(|e| undecided(format!("rule 1: {e}")))?;
    let classes = delta.leg_classes(model.fields()).map_err(|e| undecided(e.to_string()))?;
    let mut zero = [true, true];
    let mut notes = Vec::new();
    for (k, field) in fields.iter().enumerate() {
        for d in &dims {
            // pi (the loop factor) is transcendental: an independent random value, exact for an identity
            let pi = 1 + bits(&format!("pi:{seed}"), 4) % (field.p() - 1);
            let fp = Fingerprinter::new(model, field.clone(), *d)
                .and_then(|f| f.with_seed(seed))
                .map_err(|e| undecided(format!("the evaluator at D = {d}: {e}")))?
                .with_constant(symbolica::atom::Symbol::PI, pi);
            for class in &classes {
                let (n, r, samples) = certificate_size(field, |m| {
                    let s = fp.samples(class, m, 0).map_err(|e| e.to_string())?;
                    let cols: Vec<Vec<u64>> =
                        columns.iter().map(|c| fp.functional(c, &s)).collect::<Result<_, _>>().map_err(|e| e.to_string())?;
                    Ok((s, cols))
                })
                .map_err(|e| undecided(format!("class {}: {e} (D = {d}, p = {})", class.join(" "), field.p())))?;
                let values = fp.functional(delta, &samples).map_err(|e| undecided(e.to_string()))?;
                if values.iter().any(|x| *x != 0) {
                    zero[k] = false;
                }
                notes.push(format!("p = {} D = {d} {}: {n} + {STABILITY_SAMPLES} samples, rank {r}", field.p(), class.join(" ")));
            }
        }
    }
    if zero[0] != zero[1] {
        return Err(undecided(format!("the two fields disagree ({} zero, {} not)", fields[0].p(), fields[1].p())));
    }
    if zero[0]
        && let Some(e) = beyond
    {
        return Err(undecided(format!("zero in D = {dims:?}, but rule 1 needs more: {e}")));
    }
    Ok(ValueRecord { zero: zero[0], detail: format!("D = {dims:?}; {}", notes.join("; ")) })
}

/// A SplitMix64 stream (the tables of the word certificate).
struct Stream(u64);

impl Stream {
    fn next(&mut self, p: u64) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        (z ^ (z >> 31)) % p
    }
}

/// The distinct words `factors` (canonical texts without powers) of one class, on the class's start and end spaces,
/// are linearly independent as functions of random `m x m` tables over `field` (module documentation).
///
/// # Errors
///
/// [`VALUE_UNDECIDED`] naming the rank, or a word that does not parse or evaluate.
pub fn word_certificate(
    alphabet: &Alphabet,
    factors: &BTreeSet<String>,
    starts: &[String],
    ends: &[String],
    m: usize,
    field: &PrimeField,
    seed: u64,
) -> Result<(), Refusal> {
    let undecided = |d: String| refuse(VALUE_UNDECIDED, d);
    let parsed: Vec<FlavourFactor> = factors
        .iter()
        .map(|t| FlavourFactor::parse(t).map_err(|e| undecided(format!("{t}: {e}"))))
        .collect::<Result<_, _>>()?;
    let axes = starts.len() + ends.len();
    let shape = vec![m; axes];
    let start_axes: Vec<usize> = (0..starts.len()).collect();
    let end_axes: Vec<usize> = (starts.len()..axes).collect();
    let symbols: std::collections::BTreeMap<String, u64> = alphabet.dimension_symbols().into_iter().map(|s| (s, m as u64)).collect();
    let tensors: BTreeSet<String> = alphabet.letters.values().map(|t| t.tensor.clone()).collect();
    // one draw separates words only up to their scalar (trace) factors: as many draws as words, plus two
    let draws = parsed.len() + 2;
    let mut cols: Vec<Vec<u64>> = vec![Vec::new(); parsed.len()];
    let mut s = Stream(seed);
    for _ in 0..draws {
        let mut tables = std::collections::BTreeMap::new();
        for t in &tensors {
            let data: Vec<u64> = (0..m * m).map(|_| s.next(field.p())).collect();
            tables.insert(t.clone(), Arr { dims: vec![m, m], data });
        }
        for (c, f) in parsed.iter().enumerate() {
            let v = alphabet
                .evaluate(f, field, &symbols, &tables, &start_axes, &end_axes, &shape)
                .map_err(|e| undecided(format!("{f}: {e}")))?;
            cols[c].extend(v.data);
        }
    }
    let r = rank(field, &cols);
    if r < parsed.len() {
        return Err(undecided(format!(
            "the {} words of the class have rank {r} on random {m} x {m} tables: the sampling size does not separate them: {:?} (legs {starts:?} -> {ends:?})",
            parsed.len(),
            factors
        )));
    }
    Ok(())
}
