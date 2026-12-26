//! Exact arithmetic: prime fields, exact linear algebra, rational reconstruction
//! and interpolation.
//!
//! Every rank, kernel, invariance or zero test of the crate is decided exactly.
//! Numbers that are not rational (the `sqrt(3)` of the SU(3) generator `T^8`,
//! the imaginary unit) are represented in a prime field `GF(p)` in which the
//! required square roots exist: [`PrimeField::sqrt`] fixes the root once per
//! field (the smaller representative), which fixes the ring homomorphism
//! `Q(i, sqrt(n_1), ...) -> GF(p)`. Rational results are recovered by
//! rational reconstruction ([`Residue::reconstruct`]) and, when one prime is
//! not enough, by the Chinese remainder theorem over the deterministic
//! [`PrimeSequence`], accepted only once one more prime confirms them.
//!
//! The field and the matrices are Symbolica's (`numerica`): [`Zp64`] and
//! [`Matrix`]. Elements cross the public interface as canonical residues
//! `u64` in `[0, p)`; [`PrimeField::matrix`] and [`PrimeField::entries`]
//! convert to and from numerica's internal (Montgomery) form. What numerica
//! does not provide is added here: the square root, the reduced kernel, the
//! solve with several right-hand sides that names every inconsistent one, and
//! the reconstruction with the uniqueness bound `|n|, d <= sqrt(m/2)` (numerica
//! offers the maximal-quotient variant, whose acceptance is a heuristic).
//!
//! # Examples
//!
//! ```
//! use feynkit_renorm::exact::{PrimeField, Residue};
//! use symbolica::domains::{integer::Integer, rational::Rational};
//!
//! let field = PrimeField::standard();
//! let i = field.i()?;
//! assert_eq!(field.mul(i, i), field.int(-1));
//! let x = field.rational(&Rational::new(-95, 162))?;
//! assert_eq!(field.reconstruct(x)?, Rational::new(-95, 162));
//! let half = Residue::new(Integer::from(51), Integer::from(101)).reconstruct()?;
//! assert_eq!(half, Rational::new(1, 2));
//! # Ok::<(), feynkit_renorm::exact::ExactError>(())
//! ```

use std::{
    collections::{BTreeMap, BTreeSet},
    fmt,
    sync::LazyLock,
};

use symbolica::{
    domains::{
        Ring, RingOps,
        finite_field::{FiniteFieldCore, PrimeIteratorU64, Zp64},
        integer::Integer,
        rational::Rational,
    },
    tensors::matrix::Matrix,
};
use thiserror::Error;

/// The squares that the standard primes contain: enough for `i` and for the
/// orthonormal generators of SU(N), `N <= 5`.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::{PrimeField, STANDARD_SQUARES};
///
/// let field = PrimeField::standard();
/// assert!(STANDARD_SQUARES.iter().all(|&a| field.is_nonzero_square(field.int(a))));
/// ```
pub const STANDARD_SQUARES: [i64; 7] = [-1, 2, 3, 5, 6, 7, 10];

/// Errors of exact arithmetic.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::{ExactError, PrimeField};
///
/// assert!(matches!(PrimeField::new(91), Err(ExactError::NotPrime(91))));
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum ExactError {
    /// The modulus of a field is not an odd prime below `2^63`.
    #[error("{0} is not an odd prime below 2^63")]
    NotPrime(u64),
    /// A rational number has a denominator divisible by the prime.
    #[error("the denominator of {value} vanishes modulo {prime}")]
    DenominatorVanishes {
        /// The rational number.
        value: String,
        /// The prime.
        prime: u64,
    },
    /// The inverse of zero was requested.
    #[error("inverse of 0 in GF({0})")]
    InverseOfZero(u64),
    /// A square root does not exist in the field.
    #[error("{value} is not a square modulo {prime}")]
    NotASquare {
        /// The residue.
        value: u64,
        /// The prime.
        prime: u64,
    },
    /// No rational `n/d` with `|n|, d <= sqrt(m/2)` is congruent to the residue.
    #[error("{value} has no rational reconstruction modulo {modulus}")]
    NoReconstruction {
        /// The residue.
        value: String,
        /// The modulus.
        modulus: String,
    },
    /// A reconstruction over several primes was not confirmed within the limit.
    #[error("no stable rational reconstruction with {0} primes")]
    Unstable(usize),
    /// `a x = b` has no solution for the listed right-hand sides (columns of `b`).
    #[error("inconsistent linear system (right-hand sides {0:?})")]
    InconsistentSystem(Vec<usize>),
    /// The solution of `a x = b` is not unique.
    #[error("solution not unique: kernel of dimension {0}")]
    NotUnique(usize),
    /// Shapes of matrices or arrays do not fit.
    #[error("shape mismatch: {0}")]
    ShapeMismatch(String),
    /// A text is not a rational number.
    #[error("{0:?} is not a rational number")]
    NotARational(String),
}

/// The prime field `GF(p)`, `p` an odd prime below `2^63`.
///
/// Elements are canonical residues in `[0, p)`. [`PrimeField::sqrt`] returns the
/// smaller of the two roots, so `i` and every other root are fixed once per
/// field, and all identities of `Q(i, sqrt(n), ...)` hold in `GF(p)` under this
/// embedding.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::PrimeField;
///
/// let field = PrimeField::new(101)?;
/// assert_eq!(field.add(100, 3), 2);
/// assert_eq!(field.mul(field.inv(7)?, 7), 1);
/// assert_eq!(field.sqrt(4)?, 2);
/// # Ok::<(), feynkit_renorm::exact::ExactError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct PrimeField {
    p: u64,
    /// `-p^{-1} mod 2^64` for 64-bit Montgomery reduction (`R = 2^64`).
    p_inv: u64,
    /// `R^2 mod p = 2^128 mod p` for converting canonical residues to Montgomery form.
    r2: u64,
    ring: Zp64,
}

impl PrimeField {
    /// The field `GF(p)`; refuses a modulus that is not an odd prime below `2^63`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    ///
    /// assert_eq!(PrimeField::new(2_146_435_201)?.p(), 2_146_435_201);
    /// assert!(PrimeField::new(2).is_err());
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn new(p: u64) -> Result<Self, ExactError> {
        if p < 3 || p.is_multiple_of(2) || p >= 1 << 63 || !Self::is_prime(p) {
            return Err(ExactError::NotPrime(p));
        }
        // Compute p^{-1} mod 2^64 by Newton iteration (6 iterations double precision 1->64 bits).
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(inv)));
        }
        debug_assert_eq!(p.wrapping_mul(inv), 1);
        let p_inv = inv.wrapping_neg();
        let r = ((1u128 << 64) % (p as u128)) as u64;
        let r2 = (((r as u128) * (r as u128)) % (p as u128)) as u64;
        Ok(Self {
            p,
            p_inv,
            r2,
            ring: Zp64::new(p),
        })
    }

    /// Deterministic primality test of a 64-bit integer (numerica's Miller-Rabin).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    ///
    /// assert!(PrimeField::is_prime((1 << 61) - 1));
    /// assert!(!PrimeField::is_prime((1 << 61) + 1));
    /// ```
    pub fn is_prime(n: u64) -> bool {
        Integer::from(n).is_prime(0)
    }

    /// The smallest prime `p >= start` in which every integer of `squares` is a
    /// non-zero square. Deterministic.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    ///
    /// let field = PrimeField::find(1_000_000, &[-1, 3]);
    /// assert_eq!(field.p() % 12, 1);
    /// ```
    pub fn find(start: u64, squares: &[i64]) -> Self {
        PrimeIteratorU64::new(start.saturating_sub(1))
            .filter(|&p| p > 2 && p < 1 << 63)
            .map(|p| Self::new(p).expect("the iterator yields odd primes"))
            .find(|field| {
                squares
                    .iter()
                    .all(|&a| field.is_nonzero_square(field.int(a)))
            })
            .expect("a prime with the requested squares exists below 2^63")
    }

    /// The standard field: the 31-bit prime `find(2^31 - 2^20, STANDARD_SQUARES)`
    /// (`p = 2146435201`, the prime of the frozen Python oracle).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    ///
    /// assert_eq!(PrimeField::standard().p(), 2_146_435_201);
    /// ```
    pub fn standard() -> Self {
        Self::find((1 << 31) - (1 << 20), &STANDARD_SQUARES)
    }

    /// An independent prime with the same roots, for confirming reconstructed
    /// rationals: `find(2^30 + 2^19, STANDARD_SQUARES)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    ///
    /// assert_ne!(PrimeField::second().p(), PrimeField::standard().p());
    /// ```
    pub fn second() -> Self {
        Self::find((1 << 30) + (1 << 19), &STANDARD_SQUARES)
    }

    /// The prime `p`.
    ///
    /// # Examples
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::exact::PrimeField::new(7)?.p(), 7);
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    #[inline]
    pub fn p(&self) -> u64 {
        self.p
    }

    /// Montgomery multiplication: `a * b * 2^{-64} mod p` for `0 <= a, b < p`.
    /// Since `p < 2^63`, `a*b < 2^126` and `m*p < 2^127`, so `t + m*p < 2^128` never overflows.
    #[inline]
    pub(crate) fn mont_mul(&self, a: u64, b: u64) -> u64 {
        let t = (a as u128) * (b as u128);
        let m = (t as u64).wrapping_mul(self.p_inv);
        let u = ((t + (m as u128) * (self.p as u128)) >> 64) as u64;
        if u >= self.p { u - self.p } else { u }
    }

    /// Convert a canonical residue `a in [0, p)` into Montgomery form `a * 2^64 mod p`.
    #[inline]
    pub(crate) fn to_mont(&self, a: u64) -> u64 {
        let a = if a < self.p { a } else { a % self.p };
        self.mont_mul(a, self.r2)
    }

    /// Convert a Montgomery element `a * 2^64 mod p` back to canonical form `a in [0, p)`.
    #[inline]
    pub(crate) fn from_mont(&self, a: u64) -> u64 {
        self.mont_mul(a, 1)
    }

    /// Multiplicative inverse in Montgomery form.
    #[inline]
    pub(crate) fn mont_inv(&self, a: u64) -> Result<u64, ExactError> {
        let c = self.from_mont(a);
        Ok(self.to_mont(self.inv(c)?))
    }

    /// numerica's ring of this field, for its matrices and polynomials.
    ///
    /// # Examples
    ///
    /// ```
    /// use symbolica::domains::finite_field::FiniteFieldCore;
    ///
    /// let field = feynkit_renorm::exact::PrimeField::new(7)?;
    /// assert_eq!(field.ring().get_prime(), 7);
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn ring(&self) -> &Zp64 {
        &self.ring
    }

    /// The image of an integer.
    ///
    /// # Examples
    ///
    /// ```
    /// let field = feynkit_renorm::exact::PrimeField::new(7)?;
    /// assert_eq!((field.int(-1), field.int(9)), (6, 2));
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn int(&self, n: i64) -> u64 {
        (n as i128).rem_euclid(self.p as i128) as u64
    }

    /// The image of an arbitrary-size integer.
    ///
    /// # Examples
    ///
    /// ```
    /// use symbolica::domains::integer::Integer;
    ///
    /// let field = feynkit_renorm::exact::PrimeField::new(7)?;
    /// assert_eq!(field.integer(&Integer::from(-15)), 6);
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn integer(&self, n: &Integer) -> u64 {
        let r = n % &Integer::from(self.p);
        let r = if r.is_negative() {
            r + Integer::from(self.p)
        } else {
            r
        };
        r.to_i64().expect("a residue fits into i64") as u64
    }

    /// The image of a rational number; refuses a denominator divisible by `p`.
    ///
    /// # Examples
    ///
    /// ```
    /// use symbolica::domains::rational::Rational;
    ///
    /// let field = feynkit_renorm::exact::PrimeField::new(7)?;
    /// assert_eq!(field.rational(&Rational::new(1, 2))?, 4);
    /// assert!(field.rational(&Rational::new(1, 7)).is_err());
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn rational(&self, q: &Rational) -> Result<u64, ExactError> {
        let denominator = self.integer(&q.denominator());
        if denominator == 0 {
            return Err(ExactError::DenominatorVanishes {
                value: q.to_string(),
                prime: self.p,
            });
        }
        self.div(self.integer(&q.numerator()), denominator)
    }

    /// `a + b`.
    ///
    /// # Examples
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::exact::PrimeField::new(7)?.add(5, 4), 2);
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }

    /// `a - b`.
    ///
    /// # Examples
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::exact::PrimeField::new(7)?.sub(2, 5), 4);
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    #[inline]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { a + self.p - b }
    }

    /// `-a`.
    ///
    /// # Examples
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::exact::PrimeField::new(7)?.neg(2), 5);
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    #[inline]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.p - a }
    }

    /// `a b`.
    ///
    /// # Examples
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::exact::PrimeField::new(7)?.mul(3, 5), 1);
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    #[inline]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        if a < self.p && b < self.p {
            self.mont_mul(self.mont_mul(a, b), self.r2)
        } else {
            ((a as u128 * b as u128) % self.p as u128) as u64
        }
    }

    /// `a^e`.
    ///
    /// # Examples
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::exact::PrimeField::new(7)?.pow(3, 6), 1);
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn pow(&self, a: u64, mut e: u64) -> u64 {
        let (mut base, mut out) = (a % self.p, 1 % self.p);
        while e > 0 {
            if e & 1 == 1 {
                out = self.mul(out, base);
            }
            base = self.mul(base, base);
            e >>= 1;
        }
        out
    }

    /// The multiplicative inverse; refuses `0`.
    ///
    /// # Examples
    ///
    /// ```
    /// let field = feynkit_renorm::exact::PrimeField::new(7)?;
    /// assert_eq!(field.inv(3)?, 5);
    /// assert!(field.inv(0).is_err());
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn inv(&self, a: u64) -> Result<u64, ExactError> {
        if a.is_multiple_of(self.p) {
            return Err(ExactError::InverseOfZero(self.p));
        }
        Ok(self.pow(a, self.p - 2))
    }

    /// `a / b`; refuses `b = 0`.
    ///
    /// # Examples
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::exact::PrimeField::new(7)?.div(1, 2)?, 4);
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn div(&self, a: u64, b: u64) -> Result<u64, ExactError> {
        Ok(self.mul(a, self.inv(b)?))
    }

    fn legendre(&self, a: u64) -> u64 {
        self.pow(a, (self.p - 1) / 2)
    }

    /// Whether `a` is a non-zero square.
    ///
    /// # Examples
    ///
    /// ```
    /// let field = feynkit_renorm::exact::PrimeField::new(7)?;
    /// assert!(field.is_nonzero_square(2) && !field.is_nonzero_square(3));
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn is_nonzero_square(&self, a: u64) -> bool {
        !a.is_multiple_of(self.p) && self.legendre(a % self.p) == 1
    }

    /// The square root of `a` (Tonelli-Shanks): the smaller representative of
    /// the two roots. Refuses a non-square.
    ///
    /// # Examples
    ///
    /// ```
    /// let field = feynkit_renorm::exact::PrimeField::new(13)?;
    /// let r = field.sqrt(10)?;
    /// assert_eq!((r, field.mul(r, r)), (6, 10));
    /// assert!(field.sqrt(5).is_err());
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn sqrt(&self, a: u64) -> Result<u64, ExactError> {
        let (p, a) = (self.p, a % self.p);
        if a == 0 {
            return Ok(0);
        }
        if self.legendre(a) != 1 {
            return Err(ExactError::NotASquare { value: a, prime: p });
        }
        let (mut q, mut s) = (p - 1, 0u32);
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        let z = (2..p)
            .find(|&z| self.legendre(z) == p - 1)
            .expect("a non-residue exists");
        let (mut m, mut c, mut t, mut r) = (
            s,
            self.pow(z, q),
            self.pow(a, q),
            self.pow(a, q.div_ceil(2)),
        );
        while t != 1 {
            let (mut i, mut t2) = (0u32, t);
            while t2 != 1 {
                t2 = self.mul(t2, t2);
                i += 1;
            }
            let b = self.pow(c, 1 << (m - i - 1));
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Ok(r.min(p - r))
    }

    /// The imaginary unit `sqrt(-1)` (the smaller root); refuses a field without it.
    ///
    /// # Examples
    ///
    /// ```
    /// let field = feynkit_renorm::exact::PrimeField::new(13)?;
    /// assert_eq!(field.i()?, 5);
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn i(&self) -> Result<u64, ExactError> {
        self.sqrt(self.p - 1)
    }

    /// Rational reconstruction of a residue in ONE prime: the unique `n/d`
    /// with `|n|, d <= sqrt(p/2)` congruent to `x` ([`Residue::reconstruct`]).
    ///
    /// **Certified only when the true value is known to lie within the bound**
    /// (`|n|, d <= 32,760` for the standard prime). Beyond it the result is
    /// another small rational with the same image, returned WITHOUT an error
    /// (the image of `1/65536` comes back as `-32752/129`). A value that is
    /// not known to be small goes through [`reconstruct_rationals_over`] or
    /// [`PrimeSequence::reconstruct_rationals`] (several primes, confirmed by
    /// one more), as every rational of the `groups` and `spec` modules does.
    ///
    /// # Examples
    ///
    /// ```
    /// use symbolica::domains::rational::Rational;
    ///
    /// let field = feynkit_renorm::exact::PrimeField::standard();
    /// let x = field.rational(&Rational::new(11, 216))?;
    /// assert_eq!(field.reconstruct(x)?, Rational::new(11, 216));
    /// // beyond the bound: a wrong value and no error
    /// let big = field.rational(&Rational::new(1, 65_536))?;
    /// assert_eq!(field.reconstruct(big)?, Rational::new(-32_752, 129));
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn reconstruct(&self, x: u64) -> Result<Rational, ExactError> {
        Residue::new(Integer::from(x), Integer::from(self.p)).reconstruct()
    }

    /// The real and imaginary parts from the two embeddings of `Q(i)`: `plus` is
    /// a value computed with `i -> i()` and `minus` the same computation with
    /// `i -> -i()`, all other inputs being images of rationals. Then
    /// `re = (plus + minus)/2`, `im = (plus - minus)/(2 i)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use symbolica::domains::rational::Rational;
    ///
    /// let field = feynkit_renorm::exact::PrimeField::standard();
    /// let (re, im) = (field.rational(&Rational::new(2, 3))?, field.int(-5));
    /// let i = field.i()?;
    /// let plus = field.add(re, field.mul(im, i));
    /// let minus = field.sub(re, field.mul(im, i));
    /// assert_eq!(field.split_gaussian(plus, minus)?, (re, im));
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn split_gaussian(&self, plus: u64, minus: u64) -> Result<(u64, u64), ExactError> {
        let half = self.inv(2)?;
        let re = self.mul(self.add(plus, minus), half);
        let im = self.mul(self.sub(plus, minus), self.inv(self.mul(2, self.i()?))?);
        Ok((re, im))
    }

    /// numerica's matrix of the given rows of residues (reduced modulo `p`).
    /// The number of columns is the length of the first row: an empty `rows`
    /// gives a `0 x 0` matrix. For a system with zero equations and `n`
    /// unknowns use [`PrimeField::matrix_with_columns`].
    ///
    /// # Examples
    ///
    /// ```
    /// let field = feynkit_renorm::exact::PrimeField::new(101)?;
    /// let m = field.matrix(&[vec![1, 2, 3], vec![2, 4, 6]])?;
    /// assert_eq!(m.rank(), 1);
    /// assert_eq!(field.matrix(&[])?.ncols(), 0);
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn matrix(&self, rows: &[Vec<u64>]) -> Result<Matrix<Zp64>, ExactError> {
        self.matrix_with_columns(rows, rows.first().map_or(0, Vec::len))
    }

    /// numerica's matrix of the given rows, with an explicit number of columns
    /// (unknowns), so that zero rows keep their columns: the kernel of a
    /// `0 x n` system is the whole space. Refuses a row of another length.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::{ExactError, FieldMatrix, PrimeField};
    ///
    /// let field = PrimeField::new(101)?;
    /// let none = field.matrix_with_columns(&[], 3)?;
    /// assert_eq!((none.nrows(), none.ncols()), (0, 3));
    /// assert_eq!(field.entries(&none.nullspace()), vec![vec![1, 0, 0], vec![0, 1, 0], vec![0, 0, 1]]);
    /// assert!(matches!(field.matrix_with_columns(&[vec![1, 2]], 3), Err(ExactError::ShapeMismatch(_))));
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn matrix_with_columns(
        &self,
        rows: &[Vec<u64>],
        ncols: usize,
    ) -> Result<Matrix<Zp64>, ExactError> {
        if rows.iter().any(|row| row.len() != ncols) {
            return Err(ExactError::ShapeMismatch(format!(
                "rows of lengths other than the {ncols} columns"
            )));
        }
        let data = rows
            .iter()
            .flatten()
            .map(|&x| self.ring.to_element(x % self.p))
            .collect();
        Ok(
            Matrix::from_linear(data, rows.len() as u32, ncols as u32, self.ring.clone())
                .expect("the data fill the shape"),
        )
    }

    /// The rows of a matrix as residues.
    ///
    /// # Examples
    ///
    /// ```
    /// let field = feynkit_renorm::exact::PrimeField::new(101)?;
    /// let rows = vec![vec![1, 0], vec![100, 7]];
    /// assert_eq!(field.entries(&field.matrix(&rows)?), rows);
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn entries(&self, m: &Matrix<Zp64>) -> Vec<Vec<u64>> {
        (0..m.nrows() as u32)
            .map(|r| {
                (0..m.ncols() as u32)
                    .map(|c| self.ring.from_element(&m[(r, c)]))
                    .collect()
            })
            .collect()
    }
}

/// A residue `x mod m` with an arbitrary-size modulus: the Chinese remainder
/// theorem ([`Residue::combine`]) and rational reconstruction
/// ([`Residue::reconstruct`]).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::Residue;
///
/// use symbolica::domains::integer::Integer;
///
/// let x = Residue::new(Integer::from(3), Integer::from(7)).combine(&Residue::new(Integer::from(5), Integer::from(11)));
/// assert_eq!((x.value(), x.modulus()), (&Integer::from(38), &Integer::from(77)));
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Residue {
    value: Integer,
    modulus: Integer,
}

impl Residue {
    /// `value mod modulus`, normalised to `[0, modulus)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::Residue;
    ///
    /// use symbolica::domains::integer::Integer;
    ///
    /// assert_eq!(Residue::new(Integer::from(-1), Integer::from(7)).value(), &Integer::from(6));
    /// ```
    pub fn new(value: Integer, modulus: Integer) -> Self {
        let r = &value % &modulus;
        let value = if r.is_negative() { r + &modulus } else { r };
        Self { value, modulus }
    }

    /// The representative in `[0, modulus)`.
    ///
    /// # Examples
    ///
    /// See [`Residue`].
    ///
    /// ```
    /// use symbolica::domains::integer::Integer;
    ///
    /// let x = feynkit_renorm::exact::Residue::new(Integer::from(9), Integer::from(7));
    /// assert_eq!(x.value(), &Integer::from(2));
    /// ```
    pub fn value(&self) -> &Integer {
        &self.value
    }

    /// The modulus.
    ///
    /// # Examples
    ///
    /// ```
    /// use symbolica::domains::integer::Integer;
    ///
    /// let x = feynkit_renorm::exact::Residue::new(Integer::from(9), Integer::from(7));
    /// assert_eq!(x.modulus(), &Integer::from(7));
    /// ```
    pub fn modulus(&self) -> &Integer {
        &self.modulus
    }

    /// The Chinese remainder theorem: the residue modulo the product of the two
    /// (coprime) moduli that is congruent to both (numerica's Garner step).
    ///
    /// # Examples
    ///
    /// See [`Residue`].
    ///
    /// ```
    /// use feynkit_renorm::exact::Residue;
    ///
    /// use symbolica::domains::integer::Integer;
    ///
    /// let x = Residue::new(Integer::from(1), Integer::from(3)).combine(&Residue::new(Integer::from(0), Integer::from(5)));
    /// assert_eq!(x.value(), &Integer::from(10));
    /// ```
    pub fn combine(&self, other: &Residue) -> Residue {
        let x = Integer::chinese_remainder(
            self.value.clone(),
            other.value.clone(),
            self.modulus.clone(),
            other.modulus.clone(),
        );
        Residue::new(x, &self.modulus * &other.modulus)
    }

    /// Rational reconstruction (Wang): the unique `n/d` with
    /// `|n|, d <= sqrt(m/2)`, `gcd(d, m) = 1` and `n = x d (mod m)`; refuses
    /// when there is none. Certified only when the true value is known to lie
    /// within the bound (see [`PrimeField::reconstruct`]); otherwise use
    /// [`reconstruct_rationals_over`].
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::Residue;
    /// use symbolica::domains::rational::Rational;
    ///
    /// use symbolica::domains::integer::Integer;
    ///
    /// assert_eq!(Residue::new(Integer::from(51), Integer::from(101)).reconstruct()?, Rational::new(1, 2));
    /// // modulo 7 only |n|, d <= 1 is certified: 1/2 = 4 is not
    /// assert!(Residue::new(Integer::from(4), Integer::from(7)).reconstruct().is_err());
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn reconstruct(&self) -> Result<Rational, ExactError> {
        // r <= isqrt(floor(m/2))  <=>  r^2 <= floor(m/2)
        let half = &self.modulus / &Integer::from(2);
        let within = |r: &Integer| (r * r) <= half;
        let (mut r0, mut r1) = (self.modulus.clone(), self.value.clone());
        let (mut s0, mut s1) = (Integer::zero(), Integer::one());
        while !within(&r1) {
            let q = &r0 / &r1;
            let r2 = &r0 - &(&q * &r1);
            let s2 = &s0 - &(&q * &s1);
            (r0, r1, s0, s1) = (r1, r2, s1, s2);
        }
        if s1.is_zero() || !within(&s1.abs()) || !r1.gcd(&s1.abs()).is_one() {
            return Err(ExactError::NoReconstruction {
                value: self.value.to_string(),
                modulus: self.modulus.to_string(),
            });
        }
        Ok(Rational::from((r1, s1)))
    }
}

/// The deterministic sequence of distinct primes in which every integer of a
/// list is a square. With [`STANDARD_SQUARES`] it starts with
/// [`PrimeField::standard`] and [`PrimeField::second`]; then come the primes
/// from `2^30 + 2^25` upwards. Used for reconstructions over several primes.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::{PrimeField, PrimeSequence};
///
/// let primes: Vec<u64> = PrimeSequence::standard().take(3).map(|f| f.p()).collect();
/// assert_eq!(&primes[..2], &[PrimeField::standard().p(), PrimeField::second().p()]);
/// assert!(primes[2] >= (1 << 30) + (1 << 25));
/// ```
#[derive(Clone, Debug)]
pub struct PrimeSequence {
    squares: Vec<i64>,
    pending: Vec<PrimeField>,
    seen: BTreeSet<u64>,
    next_start: u64,
}

impl PrimeSequence {
    /// The sequence for the given squares.
    ///
    /// # Examples
    ///
    /// ```
    /// let mut primes = feynkit_renorm::exact::PrimeSequence::new(&[-1]);
    /// assert_eq!(primes.next().unwrap().p() % 4, 1);
    /// ```
    pub fn new(squares: &[i64]) -> Self {
        let pending = if squares == STANDARD_SQUARES {
            vec![PrimeField::second(), PrimeField::standard()]
        } else {
            Vec::new()
        };
        Self {
            squares: squares.to_vec(),
            pending,
            seen: BTreeSet::new(),
            next_start: (1 << 30) + (1 << 25),
        }
    }

    /// The sequence for [`STANDARD_SQUARES`].
    ///
    /// # Examples
    ///
    /// See [`PrimeSequence`].
    ///
    /// ```
    /// let first = feynkit_renorm::exact::PrimeSequence::standard().next().unwrap();
    /// assert_eq!(first, feynkit_renorm::exact::PrimeField::standard());
    /// ```
    pub fn standard() -> Self {
        Self::new(&STANDARD_SQUARES)
    }

    /// Rational numbers from their images: `compute(field)` returns the images
    /// of fixed rationals in `GF(p)`; primes are added (Chinese remainder
    /// theorem) until the reconstruction from the first `k` primes is confirmed
    /// by prime `k + 1`. Refuses after `max_primes` primes.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeSequence;
    /// use symbolica::domains::rational::Rational;
    ///
    /// let big = Rational::new(123_456_789_011_i64, 98_765_432);
    /// let values = PrimeSequence::standard()
    ///     .reconstruct_rationals(8, |field| Ok(vec![field.rational(&big)?]))?;
    /// assert_eq!(values, vec![big]);
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn reconstruct_rationals(
        self,
        max_primes: usize,
        compute: impl FnMut(&PrimeField) -> Result<Vec<u64>, ExactError>,
    ) -> Result<Vec<Rational>, ExactError> {
        reconstruct_rationals_over(self, max_primes, compute)
    }
}

/// Rational numbers from their images in a sequence of distinct primes:
/// `compute(field)` returns the images of fixed rationals in `GF(p)`; primes
/// are added (Chinese remainder theorem) until the reconstruction from the
/// first `k` primes is confirmed by prime `k + 1`. Refuses after `max_primes`
/// primes ([`ExactError::Unstable`]); an error of `compute` (for instance a
/// denominator that vanishes modulo one of the primes) is returned as it is.
/// The error type of `compute` is the caller's (any `E: From<ExactError>`).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::{ExactError, PrimeField, PrimeSequence, reconstruct_rationals_over};
/// use symbolica::domains::rational::Rational;
///
/// let q = Rational::new(1, 65_536); // beyond the bound of one 31-bit prime
/// let first = PrimeField::new(1_000_003)?;
/// let fields = std::iter::once(first).chain(PrimeSequence::standard());
/// let values = reconstruct_rationals_over(fields, 8, |f| Ok::<_, ExactError>(vec![f.rational(&q)?]))?;
/// assert_eq!(values, vec![q]);
/// # Ok::<(), feynkit_renorm::exact::ExactError>(())
/// ```
pub fn reconstruct_rationals_over<E: From<ExactError>>(
    fields: impl IntoIterator<Item = PrimeField>,
    max_primes: usize,
    mut compute: impl FnMut(&PrimeField) -> Result<Vec<u64>, E>,
) -> Result<Vec<Rational>, E> {
    let mut residues: Option<Vec<Residue>> = None;
    let mut candidate: Option<Vec<Rational>> = None;
    let mut used = BTreeSet::new();
    let fields = fields
        .into_iter()
        .filter(|field| used.insert(field.p()))
        .take(max_primes);
    for field in fields {
        let values = compute(&field)?;
        if let Some(candidate) = &candidate {
            let check = candidate
                .iter()
                .map(|q| field.rational(q))
                .collect::<Result<Vec<_>, _>>();
            if check.as_ref() == Ok(&values) {
                return Ok(candidate.clone());
            }
        }
        let modulus = Integer::from(field.p());
        let next: Vec<Residue> = values
            .iter()
            .map(|&v| Residue::new(Integer::from(v), modulus.clone()))
            .collect();
        let combined = match residues {
            None => next,
            Some(old) => {
                if old.len() != next.len() {
                    return Err(ExactError::ShapeMismatch(
                        "the number of values changed between primes".into(),
                    )
                    .into());
                }
                old.iter().zip(&next).map(|(a, b)| a.combine(b)).collect()
            }
        };
        candidate = combined
            .iter()
            .map(Residue::reconstruct)
            .collect::<Result<Vec<_>, _>>()
            .ok();
        residues = Some(combined);
    }
    Err(ExactError::Unstable(max_primes).into())
}

impl Iterator for PrimeSequence {
    type Item = PrimeField;

    fn next(&mut self) -> Option<PrimeField> {
        if let Some(field) = self.pending.pop() {
            self.seen.insert(field.p());
            return Some(field);
        }
        loop {
            let field = PrimeField::find(self.next_start, &self.squares);
            self.next_start = field.p() + 1;
            if self.seen.insert(field.p()) {
                return Some(field);
            }
        }
    }
}

// ------------------------------------------------------------------------------------------ zero fields

/// The primes of the standard sequence a field search looks through for
/// [`ZeroFields::after_primes`] (the reconstructions of the crate use far fewer).
pub const ZERO_FIELDS_SEARCH: usize = 64;

/// The standard pair, found once per process ([`PrimeField::standard`] and
/// [`PrimeField::second`] search for their primes on every call; a zero
/// decision asks for the pair several times).
static STANDARD_ZERO_FIELDS: LazyLock<ZeroFields> = LazyLock::new(|| ZeroFields {
    fields: [PrimeField::standard(), PrimeField::second()],
});

/// A refusal of the fields of a zero decision, by name.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum ZeroFieldsError {
    /// The two fields are one field (the second must confirm the first independently).
    #[error("ZeroFieldsEqual: the two prime fields of a zero decision are both p = {0}")]
    Equal(u64),
    /// A model with a symbolic multiplicity decided on a field that a producing reconstruction uses
    /// (a wrong reconstruction agrees with the right value modulo its own primes, so a zero
    /// decision on them cannot see it).
    #[error(
        "ZeroFieldsNotIndependent: model {model}: the zero decision's field p = {prime} is a field of the producing reconstructions ({why})"
    )]
    NotIndependent {
        /// The model.
        model: String,
        /// The shared prime.
        prime: u64,
        /// Why it is a producing field.
        why: String,
    },
    /// A model with a symbolic multiplicity decided on fields other than its step's
    /// (`crate::orders::step_zero_fields`): a symbolic decision takes no caller's fields; it is taken in every field
    /// of [`decision_fields`].
    #[error(
        "ZeroFieldsNotTheStep: model {model}: a decision handed the fields p = {primes:?}, not the step's {step:?} (refused)"
    )]
    NotTheStep {
        /// The model.
        model: String,
        /// The fields handed in.
        primes: [u64; 2],
        /// The step's.
        step: [u64; 2],
    },
    /// [`ZeroFields::after_primes`]: a used prime is not among the first
    /// [`ZERO_FIELDS_SEARCH`] primes of the standard sequence (the position
    /// after which to draw is unknown).
    #[error(
        "ZeroFieldsUnknownPrime: p = {prime} is not among the first {searched} primes of the standard sequence"
    )]
    UnknownPrime {
        /// The prime.
        prime: u64,
        /// The primes searched.
        searched: usize,
    },
}

/// The two prime fields of a zero decision, given as an ARGUMENT to the one zero decision of the crate
/// ([`crate::orders::recorded_zero_decision`]), [`crate::dirac_basis::decide_zero`] and the group step
/// (an independent field in every zero decision).
///
/// * [`ZeroFields::standard`]: the standard field and the second, the fields of
///   the numeric route (the one-family chain keeps them; its pins are
///   byte-identical).
/// * [`ZeroFields::after_reconstruction`]: the two primes of the standard
///   sequence after the `max_primes` that a reconstruction may use (the rule of
///   [`crate::orders::verification_prime`] extended to two fields): what a
///   model with a symbolic multiplicity uses.
/// * [`ZeroFields::after_primes`]: the two primes after the last of the primes a
///   set of producers used (several inputs, a reconstruction that started late).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::{PrimeField, PrimeSequence, ZeroFields};
///
/// let f = ZeroFields::after_reconstruction(4);
/// let expected: Vec<u64> = PrimeSequence::standard().skip(4).take(2).map(|f| f.p()).collect();
/// assert_eq!(f.primes().to_vec(), expected);
/// assert!(!f.primes().contains(&PrimeField::standard().p()));
/// assert_eq!(ZeroFields::standard().primes(), [PrimeField::standard().p(), PrimeField::second().p()]);
/// assert!(ZeroFields::new(PrimeField::standard(), PrimeField::standard()).is_err());
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ZeroFields {
    fields: [PrimeField; 2],
}

impl ZeroFields {
    /// Two distinct fields.
    ///
    /// # Errors
    ///
    /// [`ZeroFieldsError::Equal`].
    pub fn new(first: PrimeField, second: PrimeField) -> Result<Self, ZeroFieldsError> {
        if first.p() == second.p() {
            return Err(ZeroFieldsError::Equal(first.p()));
        }
        Ok(Self {
            fields: [first, second],
        })
    }

    /// The standard field and the second ([`PrimeField::standard`],
    /// [`PrimeField::second`]): the fields of the numeric route.
    pub fn standard() -> Self {
        STANDARD_ZERO_FIELDS.clone()
    }

    /// The two primes of the standard sequence after the first `max_primes`
    /// (positions `max_primes` and `max_primes + 1`, counted from 0), the
    /// fields after those a reconstruction with `max_primes` primes may use.
    /// For `max_primes < 2` the pair holds the standard field or the second,
    /// which a symbolic model refuses ([`ZeroFields::check_independent`]).
    pub fn after_reconstruction(max_primes: usize) -> Self {
        let mut seq = PrimeSequence::standard().skip(max_primes);
        let first = seq.next().expect("an infinite sequence");
        let second = seq.next().expect("an infinite sequence");
        Self {
            fields: [first, second],
        }
    }

    /// The two primes of the standard sequence after the last (in sequence
    /// order) of the primes `used` (the union of the primes of every producer
    /// of the compared values) and of the standard field and the second, which
    /// every reconstruction of the crate uses first: never before position 2,
    /// so the pair is one a symbolic model accepts (also for no `used`, or for
    /// the standard field alone).
    ///
    /// # Errors
    ///
    /// [`ZeroFieldsError::UnknownPrime`] for a used prime that is not among the
    /// first [`ZERO_FIELDS_SEARCH`] primes of the sequence.
    pub fn after_primes(used: &[u64]) -> Result<Self, ZeroFieldsError> {
        let wanted: BTreeSet<u64> = used.iter().copied().collect();
        let primes: Vec<u64> = PrimeSequence::standard()
            .take(ZERO_FIELDS_SEARCH)
            .map(|f| f.p())
            .collect();
        // every reconstruction starts with the standard field and the second (positions 0 and 1)
        let mut last = 2usize;
        for p in &wanted {
            let pos = primes
                .iter()
                .position(|q| q == p)
                .ok_or(ZeroFieldsError::UnknownPrime {
                    prime: *p,
                    searched: ZERO_FIELDS_SEARCH,
                })?;
            last = last.max(pos + 1);
        }
        Ok(Self::after_reconstruction(last))
    }

    /// The two fields.
    pub fn fields(&self) -> &[PrimeField; 2] {
        &self.fields
    }

    /// The two primes.
    pub fn primes(&self) -> [u64; 2] {
        [self.fields[0].p(), self.fields[1].p()]
    }

    /// True for the fields of [`ZeroFields::standard`] (in that order).
    pub fn is_standard(&self) -> bool {
        self.primes() == STANDARD_ZERO_FIELDS.primes()
    }

    /// `Ok` unless the model has a symbolic multiplicity and one of the fields
    /// is the standard field or the second, which every reconstruction of the
    /// crate uses first ([`PrimeSequence::standard`] starts with them).
    ///
    /// # Errors
    ///
    /// [`ZeroFieldsError::NotIndependent`].
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::{ZeroFields, ZeroFieldsError};
    ///
    /// assert!(ZeroFields::standard().check_independent("sm_one_family", false).is_ok());
    /// let r = ZeroFields::standard().check_independent("sm_ng", true);
    /// assert!(matches!(r, Err(ZeroFieldsError::NotIndependent { .. })));
    /// assert!(ZeroFields::after_reconstruction(4).check_independent("sm_ng", true).is_ok());
    /// ```
    pub fn check_independent(&self, model: &str, symbolic: bool) -> Result<(), ZeroFieldsError> {
        for f in &self.fields {
            Self::check_field(f, model, symbolic)?;
        }
        Ok(())
    }

    /// [`ZeroFields::check_independent`] for ONE field (a zero test that takes a
    /// single field: `fingerprint::is_zero`, `Fingerprinter::vanishes`,
    /// `GroupEvaluator::vanishes_modulo_group`).
    ///
    /// # Errors
    ///
    /// [`ZeroFieldsError::NotIndependent`].
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::{PrimeField, ZeroFields};
    ///
    /// assert!(ZeroFields::check_field(&PrimeField::standard(), "sm_ng", true).is_err());
    /// assert!(ZeroFields::check_field(&PrimeField::standard(), "sm_one_family", false).is_ok());
    /// ```
    ///
    /// Inside a decision of `crate::ng_cert` (the independent pair evaluated with it; `in_decision`, crate only)
    /// the field is admitted.
    pub fn check_field(field: &PrimeField, model: &str, symbolic: bool) -> Result<(), ZeroFieldsError> {
        // inside a decision (`crate::ng_cert`) the standard pair is evaluated WITH the independent pair
        if !symbolic || !STANDARD_ZERO_FIELDS.primes().contains(&field.p()) || deciding() {
            return Ok(());
        }
        Err(ZeroFieldsError::NotIndependent {
            model: model.to_owned(),
            prime: field.p(),
            why: "every reconstruction starts with the standard field and the second".into(),
        })
    }
}

thread_local! {
    /// The depth of the decisions running on this thread ([`in_decision`]).
    static IN_DECISION: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Runs `f` inside a decision of a model with a symbolic multiplicity (`crate::ng_cert`): the guard
/// ([`ZeroFields::check_field`]) admits a field of the standard pair there, because such a decision evaluates the
/// independent pair of [`decision_fields`] too whenever the standard pair says zero (it never rests on a
/// producing field alone). Only `crate::ng_cert` and the converted boundaries open it (crate only).
pub(crate) fn in_decision<R>(f: impl FnOnce() -> R) -> R {
    struct Depth;
    impl Drop for Depth {
        fn drop(&mut self) {
            IN_DECISION.with(|d| d.set(d.get().saturating_sub(1)));
        }
    }
    IN_DECISION.with(|d| d.set(d.get() + 1));
    let _depth = Depth;
    f()
}

/// True inside `in_decision` on this thread.
pub fn deciding() -> bool {
    IN_DECISION.with(|d| d.get() > 0)
}

// ============================================================================================ decision fields

/// How many primes at the head of [`PrimeSequence::standard`] a reconstruction
/// of the engine can have used: the class projection's limit
/// (`networks::project::MAX_PRIMES`) and every other `reconstruct_rationals_over`
/// on the standard sequence from its start. The independent fields of
/// [`decision_fields`] are taken after them (a test pins that no such limit
/// exceeds this number).
pub const RECONSTRUCTION_PRIMES: usize = 8;

/// The role of a field of [`decision_fields`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FieldRole {
    /// One of the two standard primes ([`PrimeField::standard`],
    /// [`PrimeField::second`]): the first two primes of
    /// [`PrimeSequence::standard`], which every reconstruction of the engine
    /// uses.
    Standard,
    /// A prime of [`PrimeSequence::standard`] after its first
    /// [`RECONSTRUCTION_PRIMES`]: no reconstruction of the engine can have used
    /// it, so a value that a wrong reconstruction made agree with the true one
    /// modulo the standard primes differs from it here.
    Independent,
}

/// One field of the zero and equality decisions ([`decision_fields`]).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct DecisionField {
    /// The name a report prints: `standard`, `second`, `independent_1`,
    /// `independent_2`.
    pub name: &'static str,
    /// Standard or independent.
    pub role: FieldRole,
    /// The field.
    pub field: PrimeField,
}

/// THE fields of every decision "this is zero" or "these are equal" of the crate that is not exact
/// algebra: the standard pair ([`PrimeField::standard`], [`PrimeField::second`], the first two
/// primes of [`PrimeSequence::standard`]) and an INDEPENDENT pair, the ninth and tenth primes of
/// [`PrimeSequence::standard`] (after the first [`RECONSTRUCTION_PRIMES`], which the engine's
/// reconstruction can have used; the same pair as the comparison tool `cmp2`). Every field has the
/// roots of [`STANDARD_SQUARES`]. A decision evaluates in every field and combines the outcomes
/// with [`fields_verdict`]; no decision names a prime itself (a test of the crate scans the
/// sources). Computed once per process.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::{FieldRole, PrimeField, PrimeSequence, decision_fields};
///
/// let f = decision_fields();
/// assert_eq!(f[0].field, PrimeField::standard());
/// assert_eq!(f[1].field, PrimeField::second());
/// let first8: Vec<u64> = PrimeSequence::standard().take(8).map(|x| x.p()).collect();
/// assert!(f.iter().filter(|x| x.role == FieldRole::Independent).count() >= 2);
/// assert!(f
///     .iter()
///     .filter(|x| x.role == FieldRole::Independent)
///     .all(|x| !first8.contains(&x.field.p())));
/// ```
pub fn decision_fields() -> &'static [DecisionField; 4] {
    static FIELDS: std::sync::OnceLock<[DecisionField; 4]> = std::sync::OnceLock::new();
    FIELDS.get_or_init(|| {
        let mut seq = PrimeSequence::standard().skip(RECONSTRUCTION_PRIMES);
        let mut next = || seq.next().expect("the sequence is infinite");
        let (i1, i2) = (next(), next());
        [
            DecisionField {
                name: "standard",
                role: FieldRole::Standard,
                field: PrimeField::standard(),
            },
            DecisionField {
                name: "second",
                role: FieldRole::Standard,
                field: PrimeField::second(),
            },
            DecisionField {
                name: "independent_1",
                role: FieldRole::Independent,
                field: i1,
            },
            DecisionField {
                name: "independent_2",
                role: FieldRole::Independent,
                field: i2,
            },
        ]
    })
}

/// The fields of [`decision_fields`] as a report states them:
/// `standard 2146435201, second 1074266209, independent_1 p9, independent_2 p10`
/// (the primes in decimal).
///
/// # Examples
///
/// ```
/// let t = feynkit_renorm::exact::decision_fields_text();
/// assert!(t.starts_with("standard 2146435201, second 1074266209, independent_1 "));
/// ```
pub fn decision_fields_text() -> String {
    decision_fields()
        .iter()
        .map(|f| format!("{} {}", f.name, f.field.p()))
        .collect::<Vec<_>>()
        .join(", ")
}

/// A refusal of [`fields_verdict`]: the fields of [`decision_fields`] do not
/// all say the same. Each kind is refused by its own name.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum FieldsRefusal {
    /// The two standard primes disagree.
    #[error("StandardPairDisagree: the two primes of the standard pair disagree ({0})")]
    StandardPairDisagree(String),
    /// The two independent primes disagree.
    #[error("IndependentPairDisagree: the two primes of the independent pair disagree ({0})")]
    IndependentPairDisagree(String),
    /// The standard pair and the independent pair disagree: the signature of a wrong reconstruction
    /// in the engine's primes (a value off by a multiple of the standard primes), never called zero
    /// or equal.
    #[error(
        "FieldsDisagree: the standard pair says {standard} and the independent pair {independent} ({fields})"
    )]
    FieldsDisagree {
        /// `zero` or `non-zero`.
        standard: &'static str,
        /// `zero` or `non-zero`.
        independent: &'static str,
        /// Each field's outcome.
        fields: String,
    },
    /// The outcomes do not match the fields (a caller's error).
    #[error("the decision has {got} outcomes for {want} fields")]
    Count {
        /// Outcomes given.
        got: usize,
        /// Fields of [`decision_fields`].
        want: usize,
    },
}

/// The ONE combination of a decision's outcomes in the fields of
/// [`decision_fields`] (`zero[i]`: field `i` says zero, or equal): zero needs
/// zero in every field, non-zero needs non-zero in every field; the standard
/// pair disagreeing, the independent pair disagreeing, and the two pairs
/// disagreeing (`FieldsDisagree`) are refused, each by its name.
///
/// # Errors
///
/// [`FieldsRefusal`].
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::{FieldsRefusal, fields_verdict};
///
/// assert_eq!(fields_verdict(&[true; 4]), Ok(true));
/// assert_eq!(fields_verdict(&[false; 4]), Ok(false));
/// // zero in the standard pair only: a multiple of the standard primes
/// assert!(matches!(
///     fields_verdict(&[true, true, false, false]),
///     Err(FieldsRefusal::FieldsDisagree { .. })
/// ));
/// ```
pub fn fields_verdict(zero: &[bool]) -> Result<bool, FieldsRefusal> {
    let fields = decision_fields();
    if zero.len() != fields.len() {
        return Err(FieldsRefusal::Count {
            got: zero.len(),
            want: fields.len(),
        });
    }
    let says = |z: bool| if z { "zero" } else { "non-zero" };
    let each = fields
        .iter()
        .zip(zero)
        .map(|(f, z)| format!("{} {}: {}", f.name, f.field.p(), says(*z)))
        .collect::<Vec<_>>()
        .join(", ");
    let of = |role: FieldRole| -> Vec<bool> {
        fields
            .iter()
            .zip(zero)
            .filter(|(f, _)| f.role == role)
            .map(|(_, z)| *z)
            .collect()
    };
    let (standard, independent) = (of(FieldRole::Standard), of(FieldRole::Independent));
    if standard.iter().any(|z| *z != standard[0]) {
        return Err(FieldsRefusal::StandardPairDisagree(each));
    }
    if independent.iter().any(|z| *z != independent[0]) {
        return Err(FieldsRefusal::IndependentPairDisagree(each));
    }
    if standard[0] != independent[0] {
        return Err(FieldsRefusal::FieldsDisagree {
            standard: says(standard[0]),
            independent: says(independent[0]),
            fields: each,
        });
    }
    Ok(standard[0])
}

/// A decision in the fields of [`decision_fields`]: `decide(i, field)` says whether the decided quantity vanishes
/// (or the two sides are equal) in field `i` of the one function. NOT ZERO IN THE FIRST FIELD IS FINAL: a value that
/// is non-zero modulo a prime is non-zero (the premise of every check, a faithful reduction), and a wrong
/// reconstruction in the engine's primes (a multiple of the standard primes) is zero there. ZERO IN THE FIRST FIELD
/// is decided in EVERY field, the outcomes combined by [`fields_verdict`] (zero only if zero in all; a disagreement
/// refused by its name, `FieldsDisagree` for the signature of a wrong reconstruction), the refusal mapped by
/// `refused`. A decision that cannot choose its own fields: the route for every converted site that is not the
/// recorded zero decision. It costs one field for a "not zero", every field for a "zero" (the writer's group-zero
/// decision in four fields every time made the order step's model writing 4.2 times slower).
///
/// # Errors
///
/// The first error of `decide`; a refusal of [`fields_verdict`] as `refused` maps it.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::{FieldsRefusal, PrimeField, decide_in_fields};
///
/// let p1p2 = u128::from(PrimeField::standard().p()) * u128::from(PrimeField::second().p());
/// let zero_mod = |x: u128| move |_: usize, f: &PrimeField| Ok::<bool, String>(x.is_multiple_of(u128::from(f.p())));
/// assert_eq!(decide_in_fields(zero_mod(0), |r| r.to_string()), Ok(true));
/// assert_eq!(decide_in_fields(zero_mod(7), |r| r.to_string()), Ok(false));
/// // a multiple of the standard primes: refused by name, never zero
/// let e = decide_in_fields(zero_mod(p1p2), |r| r.to_string()).unwrap_err();
/// assert!(e.starts_with("FieldsDisagree:"), "{e}");
/// # let _ = FieldsRefusal::Count { got: 0, want: 4 };
/// ```
pub fn decide_in_fields<E>(
    mut decide: impl FnMut(usize, &PrimeField) -> Result<bool, E>,
    refused: impl FnOnce(FieldsRefusal) -> E,
) -> Result<bool, E> {
    let fields = decision_fields();
    let mut outcomes = Vec::with_capacity(fields.len());
    for (i, f) in fields.iter().enumerate() {
        let zero = decide(i, &f.field)?;
        if i == 0 && !zero {
            // not zero in the first field: final
            return Ok(false);
        }
        outcomes.push(zero);
    }
    fields_verdict(&outcomes).map_err(refused)
}

/// The reduced row-echelon form of a matrix over `GF(p)`: its non-zero rows and
/// the pivot columns ([`FieldMatrix::row_echelon`]).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::{FieldMatrix, PrimeField};
///
/// let field = PrimeField::new(101)?;
/// let echelon = field.matrix(&[vec![2, 4, 6], vec![1, 0, 1]])?.row_echelon();
/// assert_eq!(echelon.pivots, vec![0, 1]);
/// assert_eq!(field.entries(&echelon.rows)[0], vec![1, 0, 1]);
/// # Ok::<(), feynkit_renorm::exact::ExactError>(())
/// ```
#[derive(Clone, Debug)]
pub struct RowEchelon {
    /// The `rank` non-zero rows of the reduced row-echelon form.
    pub rows: Matrix<Zp64>,
    /// The pivot columns: the lexicographically first maximal set of
    /// independent columns.
    pub pivots: Vec<usize>,
}

/// Exact linear algebra on numerica's matrices over `GF(p)`, with the crate's
/// conventions: rows are equations (fingerprint samples), columns are unknowns
/// (functionals); pivots are the first non-zero entry from the top in each
/// column, so every result is deterministic.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::{FieldMatrix, PrimeField};
///
/// let field = PrimeField::new(101)?;
/// let m = field.matrix(&[vec![1, 2, 3], vec![2, 4, 6], vec![1, 0, 1]])?;
/// assert_eq!(m.independent_columns(), vec![0, 1]);
/// assert_eq!(field.entries(&m.nullspace()), vec![vec![100, 100, 1]]);
/// # Ok::<(), feynkit_renorm::exact::ExactError>(())
/// ```
pub trait FieldMatrix: Sized {
    /// The reduced row-echelon form and the pivot columns.
    ///
    /// # Examples
    ///
    /// See [`RowEchelon`].
    ///
    /// ```
    /// use feynkit_renorm::exact::{FieldMatrix, PrimeField};
    ///
    /// let field = PrimeField::new(7)?;
    /// assert!(field.matrix(&[vec![0, 0]])?.row_echelon().pivots.is_empty());
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    fn row_echelon(&self) -> RowEchelon;

    /// The lexicographically first maximal set of linearly independent columns.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::{FieldMatrix, PrimeField};
    ///
    /// let field = PrimeField::new(7)?;
    /// assert_eq!(field.matrix(&[vec![0, 1, 1]])?.independent_columns(), vec![1]);
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    fn independent_columns(&self) -> Vec<usize> {
        self.row_echelon().pivots
    }

    /// A basis of `{v : m v = 0}` as the rows of a `(k, ncols)` matrix. Vector
    /// `j` has a `1` at the `j`-th free (non-pivot) column and zeros at the other
    /// free columns (reduced, deterministic).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::{FieldMatrix, PrimeField};
    ///
    /// let field = PrimeField::new(7)?;
    /// let kernel = field.matrix(&[vec![1, 1]])?.nullspace();
    /// assert_eq!(field.entries(&kernel), vec![vec![6, 1]]);
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    fn nullspace(&self) -> Self;

    /// A solution `x` of `m x = b` (`b` with one column per right-hand side),
    /// with every free unknown set to zero. Refuses with
    /// [`ExactError::InconsistentSystem`] naming every right-hand side that is
    /// not in the column space (this is the existence test).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::{ExactError, FieldMatrix, PrimeField};
    ///
    /// let field = PrimeField::new(101)?;
    /// let m = field.matrix(&[vec![1, 2, 3], vec![2, 4, 6], vec![1, 0, 1]])?;
    /// let x = m.solve_exact(&field.matrix(&[vec![6], vec![12], vec![2]])?)?;
    /// assert_eq!(field.entries(&(&m * &x)), vec![vec![6], vec![12], vec![2]]);
    /// let b = field.matrix(&[vec![6, 1], vec![12, 0], vec![2, 0]])?;
    /// assert_eq!(m.solve_exact(&b).unwrap_err(), ExactError::InconsistentSystem(vec![1]));
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    fn solve_exact(&self, b: &Self) -> Result<Self, ExactError>;

    /// As [`FieldMatrix::solve_exact`], refusing a non-trivial kernel with
    /// [`ExactError::NotUnique`].
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::{ExactError, FieldMatrix, PrimeField};
    ///
    /// let field = PrimeField::new(7)?;
    /// let m = field.matrix(&[vec![1, 1]])?;
    /// let b = field.matrix(&[vec![1]])?;
    /// assert_eq!(m.solve_unique(&b).unwrap_err(), ExactError::NotUnique(1));
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    fn solve_unique(&self, b: &Self) -> Result<Self, ExactError>;

    /// Whether every column of `b` lies in the column space.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::{FieldMatrix, PrimeField};
    ///
    /// let field = PrimeField::new(7)?;
    /// let m = field.matrix(&[vec![1], vec![1]])?;
    /// assert!(m.column_space_contains(&field.matrix(&[vec![3], vec![3]])?));
    /// assert!(!m.column_space_contains(&field.matrix(&[vec![1], vec![0]])?));
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    fn column_space_contains(&self, b: &Self) -> bool {
        !matches!(self.solve_exact(b), Err(ExactError::InconsistentSystem(_)))
    }
}

impl FieldMatrix for Matrix<Zp64> {
    fn row_echelon(&self) -> RowEchelon {
        let field = self.field().clone();
        let mut m = self.clone();
        let rank = m.row_reduce(self.ncols() as u32);
        let pivots = (0..rank as u32)
            .map(|r| {
                (0..self.ncols() as u32)
                    .find(|&c| !field.is_zero(&m[(r, c)]))
                    .expect("the first rank rows of the reduced form are non-zero")
                    as usize
            })
            .collect();
        let data = m.into_vec()[..rank * self.ncols()].to_vec();
        let rows = Matrix::from_linear(data, rank as u32, self.ncols() as u32, field)
            .expect("the rows fill the shape");
        RowEchelon { rows, pivots }
    }

    fn nullspace(&self) -> Self {
        let field = self.field().clone();
        let ncols = self.ncols();
        let RowEchelon { rows, pivots } = self.row_echelon();
        let free: Vec<usize> = (0..ncols).filter(|c| !pivots.contains(c)).collect();
        let mut basis = Matrix::new(free.len() as u32, ncols as u32, field.clone());
        for (k, &fc) in free.iter().enumerate() {
            basis[(k as u32, fc as u32)] = field.one();
            for (row, &pc) in pivots.iter().enumerate() {
                basis[(k as u32, pc as u32)] = field.neg(&rows[(row as u32, fc as u32)]);
            }
        }
        basis
    }

    fn solve_exact(&self, b: &Self) -> Result<Self, ExactError> {
        if b.nrows() != self.nrows() {
            return Err(ExactError::ShapeMismatch(format!(
                "{} equations against {} right-hand-side rows",
                self.nrows(),
                b.nrows()
            )));
        }
        let field = self.field().clone();
        let n = self.ncols() as u32;
        let mut m = self
            .augment(b)
            .map_err(|error| ExactError::ShapeMismatch(error.to_string()))?;
        let rank = m.row_reduce(n);
        let bad: Vec<usize> = (0..b.ncols() as u32)
            .filter(|&k| (rank as u32..m.nrows() as u32).any(|r| !field.is_zero(&m[(r, n + k)])))
            .map(|k| k as usize)
            .collect();
        if !bad.is_empty() {
            return Err(ExactError::InconsistentSystem(bad));
        }
        let mut x = Matrix::new(n, b.ncols() as u32, field.clone());
        for r in 0..rank as u32 {
            let pc = (0..n)
                .find(|&c| !field.is_zero(&m[(r, c)]))
                .expect("a pivot row is non-zero");
            for k in 0..b.ncols() as u32 {
                x[(pc, k)] = m[(r, n + k)];
            }
        }
        Ok(x)
    }

    fn solve_unique(&self, b: &Self) -> Result<Self, ExactError> {
        let rank = self.rank();
        if rank < self.ncols() {
            self.solve_exact(b)?;
            return Err(ExactError::NotUnique(self.ncols() - rank));
        }
        self.solve_exact(b)
    }
}

/// An exponent vector of a monomial in the interpolation variables.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::{Exponents, Interpolation};
///
/// let x_squared: Exponents = vec![2];
/// assert!(Interpolation::new(1, 2).monomials().contains(&x_squared));
/// ```
pub type Exponents = Vec<u32>;

/// Dense polynomial interpolation over `GF(p)` with a total-degree bound
/// (builder-style settings; [`Interpolation::interpolate`] in one prime,
/// [`Interpolation::reconstruct`] with rational coefficients over several).
///
/// `len(monomials) + extra_points` points are drawn deterministically from the
/// seed; the extra points test the degree bound: values that are not
/// polynomials of that degree give [`ExactError::InconsistentSystem`], a
/// degenerate sample [`ExactError::NotUnique`].
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::{Interpolation, PrimeSequence};
/// use symbolica::domains::rational::Rational;
///
/// // f = 3/4 x^2 y + 1/3
/// let polys = Interpolation::new(2, 3).reconstruct(PrimeSequence::standard(), 8, |field, pt| {
///     let c = field.rational(&Rational::new(3, 4))?;
///     let f = field.add(field.mul(c, field.mul(field.mul(pt[0], pt[0]), pt[1])), field.rational(&Rational::new(1, 3))?);
///     Ok(vec![f])
/// })?;
/// assert_eq!(polys[0][&vec![2, 1]], Rational::new(3, 4));
/// assert_eq!(polys[0].len(), 2);
/// # Ok::<(), feynkit_renorm::exact::ExactError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Interpolation {
    n_vars: usize,
    degree: u32,
    homogeneous: bool,
    seed: u64,
    extra_points: usize,
}

impl Interpolation {
    /// Polynomials in `n_vars` variables of total degree `<= degree`; seed 0,
    /// three extra points.
    ///
    /// # Examples
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::exact::Interpolation::new(2, 1).monomials().len(), 3);
    /// ```
    pub fn new(n_vars: usize, degree: u32) -> Self {
        Self {
            n_vars,
            degree,
            homogeneous: false,
            seed: 0,
            extra_points: 3,
        }
    }

    /// Only monomials of total degree exactly `degree`.
    ///
    /// # Examples
    ///
    /// ```
    /// let monomials = feynkit_renorm::exact::Interpolation::new(2, 2).homogeneous().monomials();
    /// assert_eq!(monomials, vec![vec![2, 0], vec![1, 1], vec![0, 2]]);
    /// ```
    pub fn homogeneous(mut self) -> Self {
        self.homogeneous = true;
        self
    }

    /// The seed of the sample points.
    ///
    /// # Examples
    ///
    /// ```
    /// let a = feynkit_renorm::exact::Interpolation::new(1, 1).with_seed(5);
    /// assert_ne!(a, feynkit_renorm::exact::Interpolation::new(1, 1));
    /// ```
    pub fn with_seed(mut self, seed: u64) -> Self {
        self.seed = seed;
        self
    }

    /// The number of points beyond the number of monomials (the degree test).
    ///
    /// # Examples
    ///
    /// ```
    /// let a = feynkit_renorm::exact::Interpolation::new(1, 1).with_extra_points(0);
    /// assert_ne!(a, feynkit_renorm::exact::Interpolation::new(1, 1));
    /// ```
    pub fn with_extra_points(mut self, extra_points: usize) -> Self {
        self.extra_points = extra_points;
        self
    }

    /// The exponent vectors of total degree `<= degree` (`== degree` if
    /// homogeneous), graded, and within a degree in descending lexicographic
    /// order.
    ///
    /// # Examples
    ///
    /// ```
    /// let monomials = feynkit_renorm::exact::Interpolation::new(2, 1).monomials();
    /// assert_eq!(monomials, vec![vec![0, 0], vec![1, 0], vec![0, 1]]);
    /// ```
    pub fn monomials(&self) -> Vec<Exponents> {
        let mut out = Vec::new();
        let low = if self.homogeneous { self.degree } else { 0 };
        for total in low..=self.degree {
            let mut level = Vec::new();
            Self::compositions(self.n_vars, total, &mut Vec::new(), &mut level);
            level.sort_by(|a, b| b.cmp(a));
            out.extend(level);
        }
        out
    }

    fn compositions(n: usize, total: u32, prefix: &mut Exponents, out: &mut Vec<Exponents>) {
        if prefix.len() + 1 == n {
            let mut e = prefix.clone();
            e.push(total);
            out.push(e);
            return;
        }
        if n == 0 {
            if total == 0 {
                out.push(Vec::new());
            }
            return;
        }
        for k in 0..=total {
            prefix.push(k);
            Self::compositions(n, total - k, prefix, out);
            prefix.pop();
        }
    }

    /// The coefficients in `GF(p)`: `evaluate(field, point)` returns the values of
    /// the polynomials at a point; the result has one row per monomial (in the
    /// order of [`Interpolation::monomials`]) and one column per polynomial.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::{ExactError, Interpolation, PrimeField};
    ///
    /// let field = PrimeField::standard();
    /// let cubic = |f: &PrimeField, pt: &[u64]| Ok(vec![f.pow(pt[0], 3)]);
    /// assert!(matches!(
    ///     Interpolation::new(1, 2).interpolate(&field, cubic),
    ///     Err(ExactError::InconsistentSystem(_))
    /// ));
    /// let c = Interpolation::new(1, 3).interpolate(&field, cubic)?;
    /// assert_eq!(field.entries(&c), vec![vec![0], vec![0], vec![0], vec![1]]);
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn interpolate(
        &self,
        field: &PrimeField,
        mut evaluate: impl FnMut(&PrimeField, &[u64]) -> Result<Vec<u64>, ExactError>,
    ) -> Result<Matrix<Zp64>, ExactError> {
        let monomials = self.monomials();
        let n_points = monomials.len() + self.extra_points;
        let mut stream =
            SampleStream::new(&[self.seed, field.p(), self.n_vars as u64, self.degree.into()]);
        let mut rows = Vec::with_capacity(n_points);
        let mut values = Vec::with_capacity(n_points);
        for _ in 0..n_points {
            let point: Vec<u64> = (0..self.n_vars).map(|_| stream.nonzero(field)).collect();
            rows.push(
                monomials
                    .iter()
                    .map(|e| {
                        point
                            .iter()
                            .zip(e)
                            .fold(1, |acc, (&x, &k)| field.mul(acc, field.pow(x, k.into())))
                    })
                    .collect(),
            );
            values.push(
                evaluate(field, &point)?
                    .into_iter()
                    .map(|v| v % field.p())
                    .collect(),
            );
        }
        field.matrix(&rows)?.solve_unique(&field.matrix(&values)?)
    }

    /// Polynomials with rational coefficients: [`Interpolation::interpolate`] in
    /// each prime of the sequence, coefficients reconstructed and confirmed by
    /// [`PrimeSequence::reconstruct_rationals`]. One map `{exponents:
    /// coefficient}` (non-zero coefficients only) per polynomial.
    ///
    /// # Examples
    ///
    /// See [`Interpolation`].
    ///
    /// ```
    /// use feynkit_renorm::exact::{Interpolation, PrimeSequence};
    ///
    /// let polys = Interpolation::new(1, 1)
    ///     .reconstruct(PrimeSequence::standard(), 4, |f, pt| Ok(vec![f.add(pt[0], 2)]))?;
    /// assert_eq!(polys[0].len(), 2);
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn reconstruct(
        &self,
        primes: PrimeSequence,
        max_primes: usize,
        mut evaluate: impl FnMut(&PrimeField, &[u64]) -> Result<Vec<u64>, ExactError>,
    ) -> Result<Vec<BTreeMap<Exponents, Rational>>, ExactError> {
        let monomials = self.monomials();
        let mut n_out = 0;
        let coefficients = primes.reconstruct_rationals(max_primes, |field| {
            let c = self.interpolate(field, &mut evaluate)?;
            n_out = c.ncols();
            Ok(field.entries(&c).into_iter().flatten().collect())
        })?;
        Ok((0..n_out)
            .map(|j| {
                monomials
                    .iter()
                    .enumerate()
                    .filter_map(|(k, e)| {
                        let q = &coefficients[k * n_out + j];
                        (!q.is_zero()).then(|| (e.clone(), q.clone()))
                    })
                    .collect()
            })
            .collect())
    }
}

/// A deterministic stream of 64-bit words (SplitMix64) seeded from a list of
/// integers: the sample points of the crate do not depend on any random-number
/// library's version.
///
/// The initial state is a hash of the whole seed list (fixed construction,
/// integer arithmetic on `u64` only, so independent of the platform, the
/// endianness, the run and the thread):
///
/// ```text
/// mix(z)  = SplitMix64 finaliser: z ^= z >> 30; z *= 0xBF58476D1CE4E5B9;
///           z ^= z >> 27; z *= 0x94D049BB133111EB; z ^= z >> 31   (a bijection of u64)
/// h_0     = mix(SEED_TAG ^ n)                       n = number of words
/// h_{k+1} = mix(h_k ^ mix(w_k + (k + 1) * GOLDEN))  k = 0..n-1 (wrapping arithmetic)
/// state   = h_n
/// ```
///
/// with `GOLDEN = 0x9E3779B97F4A7C15` and `SEED_TAG = 0x7365_6564_6c69_7374`
/// (`"seedlist"`). Every word passes through the full avalanche of `mix`, at
/// its position: two lists that differ in their last word never give the same
/// state, and two different lists give the same state otherwise with
/// probability about `2^-64` (the old seeding, `state ^= w; state += GOLDEN`,
/// was linear and made streams of different salts and seeds coincide).
#[derive(Clone, Debug)]
pub(crate) struct SampleStream(u64);

/// The golden-ratio increment of SplitMix64.
const GOLDEN: u64 = 0x9E37_79B9_7F4A_7C15;
/// The tag of the seed hash of [`SampleStream::new`] (`"seedlist"`).
const SEED_TAG: u64 = 0x7365_6564_6c69_7374;

/// The SplitMix64 finaliser (a bijection of `u64`).
const fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

impl SampleStream {
    pub(crate) fn new(seed: &[u64]) -> Self {
        let mut h = mix64(SEED_TAG ^ seed.len() as u64);
        for (k, &w) in seed.iter().enumerate() {
            let position = (k as u64 + 1).wrapping_mul(GOLDEN);
            h = mix64(h ^ mix64(w.wrapping_add(position)));
        }
        Self(h)
    }

    pub(crate) fn next_word(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(GOLDEN);
        mix64(self.0)
    }

    /// A non-zero element of the field (rejection sampling, no modulo bias).
    pub(crate) fn nonzero(&mut self, field: &PrimeField) -> u64 {
        let p = field.p();
        let zone = u64::MAX - u64::MAX % p;
        loop {
            let w = self.next_word();
            if w < zone && !w.is_multiple_of(p) {
                return w % p;
            }
        }
    }
}

/// A dense array of elements of `GF(p)`, row-major: the explicit group tables
/// and the other explicit tensors of the crate.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::FieldArray;
///
/// let mut a = FieldArray::zeros(&[2, 3]);
/// a.set(&[1, 2], 5);
/// assert_eq!((a.get(&[1, 2]), a.get(&[0, 0]), a.shape()), (5, 0, &[2, 3][..]));
/// ```
#[derive(Clone, PartialEq, Eq, Hash)]
pub struct FieldArray {
    shape: Vec<usize>,
    data: Vec<u64>,
}

impl FieldArray {
    /// An array of zeros.
    ///
    /// # Examples
    ///
    /// ```
    /// assert!(feynkit_renorm::exact::FieldArray::zeros(&[3]).is_zero());
    /// ```
    pub fn zeros(shape: &[usize]) -> Self {
        Self {
            shape: shape.to_vec(),
            data: vec![0; shape.iter().product()],
        }
    }

    /// An array from its row-major data; refuses data that do not fill the shape.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::FieldArray;
    ///
    /// let a = FieldArray::from_data(&[2, 2], vec![1, 2, 3, 4])?;
    /// assert_eq!(a.get(&[1, 0]), 3);
    /// assert!(FieldArray::from_data(&[2, 2], vec![1]).is_err());
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn from_data(shape: &[usize], data: Vec<u64>) -> Result<Self, ExactError> {
        if shape.iter().product::<usize>() != data.len() {
            return Err(ExactError::ShapeMismatch(format!(
                "{} values for the shape {shape:?}",
                data.len()
            )));
        }
        Ok(Self {
            shape: shape.to_vec(),
            data,
        })
    }

    /// An array whose entry at each multi-index is `f(index)`.
    ///
    /// # Examples
    ///
    /// ```
    /// let a = feynkit_renorm::exact::FieldArray::from_fn(&[2, 2], |i| (i[0] == i[1]) as u64);
    /// assert_eq!((a.get(&[1, 1]), a.get(&[0, 1])), (1, 0));
    /// ```
    pub fn from_fn(shape: &[usize], mut f: impl FnMut(&[usize]) -> u64) -> Self {
        let mut out = Self::zeros(shape);
        let mut index = vec![0; shape.len()];
        for flat in 0..out.data.len() {
            out.data[flat] = f(&index);
            for axis in (0..shape.len()).rev() {
                index[axis] += 1;
                if index[axis] < shape[axis] {
                    break;
                }
                index[axis] = 0;
            }
        }
        out
    }

    /// The shape.
    ///
    /// # Examples
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::exact::FieldArray::zeros(&[4, 1]).shape(), &[4, 1]);
    /// ```
    pub fn shape(&self) -> &[usize] {
        &self.shape
    }

    /// The row-major data.
    ///
    /// # Examples
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::exact::FieldArray::zeros(&[2]).data(), &[0, 0]);
    /// ```
    pub fn data(&self) -> &[u64] {
        &self.data
    }

    fn flat(&self, index: &[usize]) -> usize {
        assert_eq!(index.len(), self.shape.len(), "index rank");
        index.iter().zip(&self.shape).fold(0, |acc, (&i, &n)| {
            assert!(i < n, "index {index:?} outside the shape {:?}", self.shape);
            acc * n + i
        })
    }

    /// The entry at a multi-index.
    ///
    /// # Examples
    ///
    /// See [`FieldArray`].
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::exact::FieldArray::zeros(&[1]).get(&[0]), 0);
    /// ```
    pub fn get(&self, index: &[usize]) -> u64 {
        self.data[self.flat(index)]
    }

    /// Sets the entry at a multi-index.
    ///
    /// # Examples
    ///
    /// See [`FieldArray`].
    ///
    /// ```
    /// let mut a = feynkit_renorm::exact::FieldArray::zeros(&[1]);
    /// a.set(&[0], 9);
    /// assert_eq!(a.get(&[0]), 9);
    /// ```
    pub fn set(&mut self, index: &[usize], value: u64) {
        let flat = self.flat(index);
        self.data[flat] = value;
    }

    /// Whether every entry is zero.
    ///
    /// # Examples
    ///
    /// ```
    /// assert!(!feynkit_renorm::exact::FieldArray::from_fn(&[1], |_| 1).is_zero());
    /// ```
    pub fn is_zero(&self) -> bool {
        self.data.iter().all(|&x| x == 0)
    }

    /// The entrywise combination `f(self[i], other[i])` of two arrays of the
    /// same shape.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::{FieldArray, PrimeField};
    ///
    /// let field = PrimeField::new(7)?;
    /// let a = FieldArray::from_fn(&[2], |i| i[0] as u64 + 3);
    /// assert_eq!(a.zip_with(&a, |x, y| field.add(x, y))?.data(), &[6, 1]);
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn zip_with(
        &self,
        other: &FieldArray,
        f: impl Fn(u64, u64) -> u64,
    ) -> Result<FieldArray, ExactError> {
        if self.shape != other.shape {
            return Err(ExactError::ShapeMismatch(format!(
                "{:?} against {:?}",
                self.shape, other.shape
            )));
        }
        Ok(Self {
            shape: self.shape.clone(),
            data: self
                .data
                .iter()
                .zip(&other.data)
                .map(|(&a, &b)| f(a, b))
                .collect(),
        })
    }

    /// The entrywise image `f(self[i])`.
    ///
    /// # Examples
    ///
    /// ```
    /// let a = feynkit_renorm::exact::FieldArray::from_fn(&[2], |i| i[0] as u64);
    /// assert_eq!(a.map(|x| x + 1).data(), &[1, 2]);
    /// ```
    pub fn map(&self, f: impl Fn(u64) -> u64) -> FieldArray {
        Self {
            shape: self.shape.clone(),
            data: self.data.iter().map(|&x| f(x)).collect(),
        }
    }
}

impl fmt::Debug for FieldArray {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("FieldArray")
            .field("shape", &self.shape)
            .field("data", &self.data)
            .finish()
    }
}

/// Parses an exact rational number from text: an integer, `n/d`, or a decimal
/// fraction such as `-0.25` (read exactly, as Python's `Fraction` does).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::parse_rational;
/// use symbolica::domains::rational::Rational;
///
/// assert_eq!(parse_rational("-1/3")?, Rational::new(-1, 3));
/// assert_eq!(parse_rational("0.5")?, Rational::new(1, 2));
/// assert!(parse_rational("1/0").is_err());
/// # Ok::<(), feynkit_renorm::exact::ExactError>(())
/// ```
pub fn parse_rational(text: &str) -> Result<Rational, ExactError> {
    let refuse = || ExactError::NotARational(text.to_owned());
    let s = text.trim();
    let int = |t: &str| -> Result<Integer, ExactError> {
        let digits = t.strip_prefix(['-', '+']).unwrap_or(t);
        if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
            return Err(refuse());
        }
        t.trim_start_matches('+')
            .parse::<Integer>()
            .map_err(|_| refuse())
    };
    if let Some((n, d)) = s.split_once('/') {
        let (n, d) = (int(n.trim())?, int(d.trim())?);
        if d.is_zero() {
            return Err(refuse());
        }
        return Ok(Rational::from((n, d)));
    }
    if let Some((whole, frac)) = s.split_once('.') {
        if frac.is_empty() || !frac.bytes().all(|b| b.is_ascii_digit()) {
            return Err(refuse());
        }
        let negative = whole.starts_with('-');
        let whole = if whole.trim_start_matches(['-', '+']).is_empty() {
            Integer::zero()
        } else {
            int(whole)?.abs()
        };
        let scale = Integer::from(10).pow(frac.len() as u64);
        let numerator = &(&whole * &scale) + &int(frac)?;
        let numerator = if negative { -numerator } else { numerator };
        return Ok(Rational::from((numerator, scale)));
    }
    Ok(Rational::from(int(s)?))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sample_stream_is_deterministic_and_in_range() {
        let field = PrimeField::new(13).unwrap();
        let a: Vec<u64> = {
            let mut s = SampleStream::new(&[1, 2]);
            (0..50).map(|_| s.nonzero(&field)).collect()
        };
        let b: Vec<u64> = {
            let mut s = SampleStream::new(&[1, 2]);
            (0..50).map(|_| s.nonzero(&field)).collect()
        };
        assert_eq!(a, b);
        assert!(a.iter().all(|&x| (1..13).contains(&x)));
        assert_eq!(a.iter().collect::<BTreeSet<_>>().len(), 12);
    }

    #[test]
    fn sample_stream_seed_is_a_hash_of_the_list() {
        // pinned: the construction of the documentation, on every platform and run
        assert_eq!(SampleStream::new(&[]).0, mix64(SEED_TAG));
        let h0 = mix64(SEED_TAG ^ 2);
        let h1 = mix64(h0 ^ mix64(5u64.wrapping_add(GOLDEN)));
        let h2 = mix64(h1 ^ mix64(7u64.wrapping_add(2u64.wrapping_mul(GOLDEN))));
        assert_eq!(SampleStream::new(&[5, 7]).0, h2);
        // no state of 4^5 small seed lists (the shape of the fingerprint seeds) coincides with
        // another, and none is a short SplitMix64 step (k * GOLDEN, |k| < 64) away from another
        let mut states = BTreeSet::new();
        for a in 0..4u64 {
            for b in 0..4u64 {
                for c in 0..4u64 {
                    for d in 0..4u64 {
                        for e in 0..4u64 {
                            states.insert(SampleStream::new(&[a, b, c, d, e]).0);
                        }
                    }
                }
            }
        }
        assert_eq!(states.len(), 1024);
        let near: usize = states
            .iter()
            .map(|&s| {
                (1..64u64)
                    .filter(|k| states.contains(&s.wrapping_add(k.wrapping_mul(GOLDEN))))
                    .count()
            })
            .sum();
        assert_eq!(near, 0);
        // the length enters: [] , [0] and [0, 0] differ
        let short: BTreeSet<u64> = [&[][..], &[0][..], &[0, 0][..]]
            .iter()
            .map(|s| SampleStream::new(s).0)
            .collect();
        assert_eq!(short.len(), 3);
    }

    #[test]
    fn square_roots_cover_every_residue_of_small_primes() {
        for p in [3, 5, 7, 13, 17, 41, 97, 257, 65537] {
            let field = PrimeField::new(p).unwrap();
            for a in 0..p.min(400) {
                match field.sqrt(a) {
                    Ok(r) => {
                        assert_eq!(field.mul(r, r), a);
                        assert!(r <= p - r || r == 0);
                    }
                    Err(ExactError::NotASquare { .. }) => assert!(!field.is_nonzero_square(a)),
                    Err(error) => panic!("{error}"),
                }
            }
        }
    }

    #[test]
    fn reconstruction_is_unique_within_the_bound() {
        let field = PrimeField::new(10_007).unwrap();
        // bound sqrt(p/2) = 70: every n/d with |n|, d <= 70 comes back
        for n in -70i64..=70 {
            for d in [1i64, 2, 3, 7, 69, 70] {
                let q = Rational::new(n, d);
                assert_eq!(field.reconstruct(field.rational(&q).unwrap()).unwrap(), q);
            }
        }
    }
}
