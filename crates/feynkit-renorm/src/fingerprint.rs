//! Exact plane-wave fingerprints of local functionals and vertex functions.
//!
//! A fingerprint is the value of a vertex function on random external data,
//! computed exactly in `GF(p)`. Linear relations between functionals
//! (equality, rank, kernel, image, membership, solutions of linear systems)
//! are then decided on fingerprint matrices: rows are samples, grouped by
//! class of external legs, columns are functionals.
//!
//! # What is evaluated
//!
//! For a leg class `(Phi_1, ..., Phi_n)` (an ordered list of fields and
//! sources) and a sample (momenta `p_k` with `sum p_k = 0`, polarisations `e_k`
//! over the index slots of `Phi_k`), the fingerprint of `Y` is
//!
//! ```text
//! V_Y(e_1, p_1; ...; e_n, p_n) = coefficient of theta_1 ... theta_n in Y[sum_k theta_k e_k exp(-i p_k.x)]
//! ```
//!
//! with `(2 pi)^d delta(sum p)` stripped: the vertex function of
//! [`LocalFunctional::vertex_function`] contracted with the polarisations
//! (Feynman rule `i V`). `theta_k` is odd for odd fields; exchanging two odd
//! legs of the class flips the sign. Any expression of the vocabulary whose
//! free labels are the labels of the legs can be evaluated as well
//! ([`Fingerprinter::evaluate`]).
//!
//! # Explicit components (the conventions of the frozen Python oracle)
//!
//! * Dimension `D = 4 + 2k` (`4, 6, ..., 14`); the symbol `d` takes the value `D`.
//!   Lorentz components `0..3` are barred (four-dimensional), `4..D-1` hatted.
//!   Metric `g = diag(+1, -1, ..., -1)`.
//! * All Lorentz components are contravariant (`p^mu`, `e^mu`, `gamma^mu`,
//!   `eps^{mu nu rho sigma}` with `eps^{0123} = +1` on barred components only,
//!   `g^{mu nu}`, `gbar^{mu nu}`, `ghat^{mu nu}`); every label that occurs twice
//!   is contracted with `g_{mu nu}`. A `delta` of two Lorentz labels is the
//!   identity map `delta^mu_nu`, i.e. `g^{mu nu}` in this all-upper convention
//!   (covariant; the Python oracle evaluates it as the unit matrix on
//!   contravariant components, which is not covariant, and no functional of the
//!   oracle contains it).
//! * Dirac matrices: the Dirac representation `gamma^0 = diag(1, 1, -1, -1)`,
//!   `gamma^j = [[0, sigma_j], [-sigma_j, 0]]`,
//!   `gamma5 = i gamma^0 gamma^1 gamma^2 gamma^3`. For `D > 4`:
//!   `Gamma^mu = gamma^mu x 1` (`mu < 4`), `Gamma^(4+j) = gamma5 x i E_j` with the
//!   Euclidean Clifford generators `E_j` of dimension `2^k` (Jordan-Wigner), and
//!   `gamma5 x 1` as `gamma5`; hence `{gammabar, gamma5} = 0`,
//!   `[gammahat, gamma5] = 0`. The spinor dimension is `4 * 2^k`, components in
//!   Kronecker order `s = s4 * 2^k + s'`. Every closed spinor cycle (a trace) is
//!   multiplied by `2^-k`, so that `tr 1 = 4`.
//! * [`Representation::with_dirac_dimension`] embeds the Dirac algebra in the
//!   first `D_F < D` components (rule alpha of the one-loop back-end): gammas,
//!   `gamma5` and the hatted directions in `D_F`, the full metric in `D`.
//!   Fingerprints of vertex functions always have `D_F = D`.
//! * [`Representation::with_basis`]: [`SpinorBasis::Skew`] is the same algebra in another basis of the spinor space, `M
//!   -> S M S^-1` for every `gamma^mu` and `gamma5` with `S = 1 + N` (`N` the unit superdiagonal of the WHOLE `4 *
//!   2^k`-dimensional space, `S^-1 = sum_m (-N)^m`), the projectors recomputed from the new `gamma5`. A similarity
//!   keeps every product relation: `{gamma^mu, gamma^nu} = 2 g^{mu nu}`, `gamma5^2 = 1`, `gamma5 = i gamma^0 gamma^1
//!   gamma^2 gamma^3`, `{gammabar, gamma5} = 0`, `[gammahat, gamma5] = 0`, `PL + PR = 1`, and every trace; the metric
//!   and `eps` are not touched. It does not keep a transposition: `gamma5`, `PL` and `PR` are symmetric in the Dirac
//!   representation and not in this one (a contraction of two rows or of two columns, read as a matrix product, changes
//!   value here).
//! * Group components: the tables of [`crate::groups::SpecialUnitary`]
//!   (generalised Gell-Mann matrices / 2), fundamental indices `0..N-1`, flavour
//!   `0..N_f-1`.
//! * Numbers live in `GF(p)`, `p < 2^31`, with `i -> i_sign * field.i()`. With
//!   `i_sign = -1` every `i` (numbers, Dirac matrices, generators: `T -> T^T`)
//!   is replaced by `-i`: on the same samples this gives the Galois-conjugate
//!   value (real and imaginary parts: [`PrimeField::split_gaussian`]).
//! * Scalar parameters take deterministic random non-zero values unless given;
//!   `conj(y)` of a complex parameter is an independent variable.
//! * Flavour (`generations > 1`): flavour matrices and their conjugates are
//!   sample data (every sample carries its own random matrices, independent
//!   for `y` and `conj(y)`) unless fixed by a value; the polarisation of a leg
//!   with a flavour slot is a product `rest x phi` of a random tensor over its
//!   other slots and a random flavour vector `phi` ([`Samples::factor`]).
//!
//! Samples are deterministic: sample `j` of a class depends only on
//! `(seed, class, salt, j, p, D)` (a SplitMix64 stream whose state is a hash
//! of that list, independent of any random-number library, of the platform
//! and of the number of threads; different salts or seeds give independent
//! samples), so a shorter fingerprint is a prefix of a longer one; they do not depend on `i_sign` or on the parameter values. The flavour
//! matrices depend on `(seed, class, salt, j, p)` only. The streams are not
//! those of the Python oracle (numpy's PCG64): comparisons with it go through
//! exchanged explicit samples ([`Fingerprinter::explicit_samples`]).
//!
//! Exactness: every number is exact. A false zero (Schwartz-Zippel), for a
//! value that is a non-zero polynomial of degree `deg` in the random data:
//!
//! * in the sample data (momenta, polarisations, per-sample flavour matrices):
//!   probability at most `deg/p` per sample, `(deg/p)^n` for `n` samples of a
//!   class (the samples of one class are independent draws);
//! * in the scalar parameters (couplings, masses, Yukawa couplings that are
//!   not flavour matrices): their random values are drawn **once per
//!   fingerprinter** (seed and prime) and shared by every sample, class, salt
//!   and dimension, so for a value that vanishes only at special parameter
//!   values the bound is `deg/p` per fingerprinter, not per sample. An
//!   independent second draw is [`Fingerprinter::with_seed`] (new parameter
//!   values and new samples) or another prime ([`Fingerprinter::with_field`]).
//!
//! At `p = 2,146,435,201` and `deg <= 20` that is below `1e-8` per decision.
//!
//! # The engine
//!
//! A functional is compiled per leg class into tensor networks: one per
//! monomial, with the polarisations attached to the slot labels of the
//! occurrences and the momenta to the derivative labels; full metrics and
//! Kronecker deltas are absorbed by identifying their labels, constant
//! sub-networks (Dirac, group and Lorentz tensors) are contracted once at
//! compile time, and the per-sample part is contracted for all samples of a
//! block at once, pairwise along a greedy order, with native 64-bit modular
//! arithmetic. The assignments of the occurrences to the legs reuse the plan
//! of their monomial. Compiled networks are cached per (functional, class).

use std::{
    borrow::Cow,
    collections::{BTreeMap, HashMap},
    sync::{Arc, Mutex},
};

use rayon::prelude::*;
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    coefficient::CoefficientView,
    domains::{finite_field::Zp64, rational::Rational},
    tensors::matrix::Matrix,
};
use thiserror::Error;

use crate::{
    exact::{ExactError, FieldArray, PrimeField, SampleStream},
    fields::{FieldError, Space},
    functional::{
        FunctionalError, LabelKind, Leg, LocalFunctional, Monomial, assignments, factors, heads,
        label_factor, label_kind, small_integer, standard_legs, terms,
    },
    groups::{GroupError, explicit::GroupEvaluator},
    spec::Model,
};

/// The explicit dimensions of the zero test, cheapest first.
///
/// # Examples
///
/// ```
/// assert_eq!(feynkit_renorm::fingerprint::DEFAULT_DIMENSIONS, [4, 6, 8]);
/// ```
pub const DEFAULT_DIMENSIONS: [usize; 3] = [4, 6, 8];

/// The largest explicit dimension supported (`D = 14`, spinor dimension 128): the configured
/// maximum of the dimension sets of a zero decision and of a fit (the dimensions follow what rule 1
/// asks for the bound at hand, up to this maximum; a bound that needs more is refused by name with
/// the dimension it would need).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{exact::PrimeField, fingerprint::{MAX_DIMENSION, Representation}};
///
/// assert!(Representation::new(PrimeField::standard(), MAX_DIMENSION + 2).is_err());
/// ```
pub const MAX_DIMENSION: usize = 14;

/// Errors of the fingerprint engine.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{exact::PrimeField, fingerprint::{FingerprintError, Representation}};
///
/// assert!(matches!(Representation::new(PrimeField::standard(), 5), Err(FingerprintError::Dimension(5))));
/// ```
#[derive(Debug, Error)]
pub enum FingerprintError {
    /// Exact arithmetic.
    #[error(transparent)]
    Exact(#[from] ExactError),
    /// Group theory (converted explicitly: no `From` impl, so that generic code
    /// of the group module that converts its errors with `?` keeps one candidate).
    #[error(transparent)]
    Group(GroupError),
    /// The functional algebra.
    #[error(transparent)]
    Functional(#[from] FunctionalError),
    /// A zero test of a model with a symbolic multiplicity on a producing field.
    #[error(transparent)]
    ZeroFields(#[from] crate::exact::ZeroFieldsError),
    /// The field table.
    #[error(transparent)]
    Field(#[from] FieldError),
    /// An explicit dimension that is not even, `>= 4` and `<= MAX_DIMENSION`.
    #[error("the explicit dimension must be even and in 4..={max}, got {0}", max = MAX_DIMENSION)]
    Dimension(usize),
    /// A prime that does not fit the 64-bit arithmetic (`p < 2^31`) or has no `i`.
    #[error("fingerprints need a prime p < 2^31 with p = 1 mod 4, got {0}")]
    Prime(u64),
    /// An unknown parameter name.
    #[error("unknown parameter {0}")]
    UnknownParameter(String),
    /// A symbol without a value.
    #[error("no value for {0}")]
    NoValue(String),
    /// A head the engine cannot evaluate.
    #[error("cannot evaluate {0}")]
    Head(String),
    /// A label that does not occur exactly twice (after the legs are attached).
    #[error("label {label} occurs {count} times in {term}")]
    LabelCount {
        /// The label.
        label: String,
        /// Its number of occurrences.
        count: usize,
        /// The term.
        term: String,
    },
    /// Explicit data of the wrong shape.
    #[error("{0}")]
    Shape(String),
    /// A size limit of an explicit evaluation (refused by name before the
    /// memory is taken).
    #[error("too large for the explicit evaluation: {what} {size} > {limit}")]
    TooLarge {
        /// What exceeded the limit.
        what: &'static str,
        /// Its size (the first one seen above the limit).
        size: usize,
        /// The limit.
        limit: usize,
    },
    /// A decision asked for without evidence: a zero test with no samples or
    /// no dimension, a fingerprint matrix with a class of no rows, a per-class
    /// sample map that does not name exactly the classes of the matrix.
    #[error("no evidence: {0}")]
    NoEvidence(String),
    /// A group label that is summed in the group part of a term (not open)
    /// but also occurs in its non-group part
    /// ([`crate::groups::explicit::GroupEvaluator::vanishes_modulo_group`]):
    /// summing it over the group part alone would give a false zero; declare
    /// it open.
    #[error(
        "the group label {label} is summed in the group part of {term} but also occurs outside it: declare it open"
    )]
    SharedGroupLabel {
        /// The label.
        label: String,
        /// The term.
        term: String,
    },
    /// A closed flavour cycle without a matrix (the trace of the identity of
    /// the flavour space) of a model with a symbolic multiplicity.
    #[error(transparent)]
    NumericFlavourTrace(#[from] crate::spec::NumericFlavourTrace),
}

/// The sign of the image of `i`.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{exact::PrimeField, fingerprint::{ISign, Representation}};
///
/// let field = PrimeField::standard();
/// let plus = Representation::new(field.clone(), 4)?;
/// let minus = plus.with_i_sign(ISign::Minus);
/// assert_eq!(field.add(plus.i(), minus.i()), 0);
/// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default)]
pub enum ISign {
    /// `i -> field.i()`.
    #[default]
    Plus,
    /// `i -> -field.i()`: the Galois-conjugate computation.
    Minus,
}

/// The basis of the spinor space of a [`Representation`] (module documentation).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{exact::PrimeField, fingerprint::{Representation, SpinorBasis}};
///
/// let rep = Representation::new(PrimeField::standard(), 4)?;
/// assert_eq!(rep.basis(), SpinorBasis::Dirac);
/// let skew = rep.with_basis(SpinorBasis::Skew);
/// let g5 = skew.gamma5();
/// assert!((0..4).any(|a| (0..4).any(|b| g5.get(&[a, b]) != g5.get(&[b, a]))));
/// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default)]
pub enum SpinorBasis {
    /// The Dirac representation (module documentation).
    #[default]
    Dirac,
    /// `S M S^-1` with `S = 1 + N`, `N` the unit superdiagonal: `gamma5`, `PL`, `PR` not symmetric.
    Skew,
}

// ------------------------------------------------------------------------------------ representation

/// Explicit Lorentz and Dirac tensors in dimension `D` over `GF(p)` (module
/// documentation).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
///
/// let rep = Representation::new(PrimeField::standard(), 6)?;
/// assert_eq!((rep.spinor_dim(), rep.hat_pairs()), (8, 1));
/// // {gamma^mu, gamma^nu} = 2 g^{mu nu}
/// let f = rep.field();
/// let s = rep.spinor_dim();
/// let g = rep.gamma();
/// let entry = |mu: usize, a: usize, b: usize| g.get(&[mu, a, b]);
/// let mut anti = 0;
/// for k in 0..s { anti = f.add(anti, f.add(f.mul(entry(5, 0, k), entry(5, k, 0)), f.mul(entry(5, 0, k), entry(5, k, 0)))); }
/// assert_eq!(anti, f.int(-2));
/// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
/// ```
#[derive(Clone, Debug)]
pub struct Representation {
    field: PrimeField,
    dimension: usize,
    dirac: usize,
    i_sign: ISign,
    basis: SpinorBasis,
    i: u64,
    metric: Vec<u64>,
    gamma: Arc<FieldArray>,
    gamma5: Arc<FieldArray>,
    projectors: (Arc<FieldArray>, Arc<FieldArray>),
    eps: Arc<FieldArray>,
}

impl Representation {
    /// The representation of dimension `D` with `D_F = D` and `i_sign = +1`.
    ///
    /// # Examples
    ///
    /// See [`Representation`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
    ///
    /// assert_eq!(Representation::new(PrimeField::standard(), 10)?.spinor_dim(), 32);
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn new(field: PrimeField, dimension: usize) -> Result<Self, FingerprintError> {
        Self::build(field, dimension, dimension, ISign::Plus, SpinorBasis::Dirac)
    }

    /// The same representation with another embedding of `i`.
    ///
    /// # Examples
    ///
    /// See [`ISign`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::{ISign, Representation}};
    ///
    /// let rep = Representation::new(PrimeField::standard(), 4)?.with_i_sign(ISign::Minus);
    /// assert_eq!(rep.i_sign(), ISign::Minus);
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn with_i_sign(&self, i_sign: ISign) -> Self {
        Self::build(self.field.clone(), self.dimension, self.dirac, i_sign, self.basis)
            .expect("the settings were valid")
    }

    /// The same representation in another basis of the spinor space ([`SpinorBasis`]).
    ///
    /// # Examples
    ///
    /// See [`SpinorBasis`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::{Representation, SpinorBasis}};
    ///
    /// let dirac = Representation::new(PrimeField::standard(), 6)?;
    /// let rep = dirac.with_basis(SpinorBasis::Skew);
    /// assert_eq!((rep.basis(), rep.spinor_dim()), (SpinorBasis::Skew, dirac.spinor_dim()));
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn with_basis(&self, basis: SpinorBasis) -> Self {
        Self::build(self.field.clone(), self.dimension, self.dirac, self.i_sign, basis)
            .expect("the settings were valid")
    }

    /// The basis of the spinor space.
    ///
    /// # Examples
    ///
    /// See [`SpinorBasis`].
    pub fn basis(&self) -> SpinorBasis {
        self.basis
    }

    /// The same metric space with the Dirac algebra in the first `D_F`
    /// components (rule alpha): gammas, `gamma5` and the hatted directions in
    /// `D_F`, the full metric in `D`. Refuses `D_F` odd, below 4 or above `D`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
    ///
    /// let rep = Representation::new(PrimeField::standard(), 6)?.with_dirac_dimension(4)?;
    /// assert_eq!((rep.dimension(), rep.dirac_dimension(), rep.spinor_dim()), (6, 4, 4));
    /// assert!(rep.hat().iter().all(|&x| x == 0)); // no hatted Dirac direction
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn with_dirac_dimension(&self, dirac: usize) -> Result<Self, FingerprintError> {
        if dirac > self.dimension {
            return Err(FingerprintError::Dimension(dirac));
        }
        Self::build(self.field.clone(), self.dimension, dirac, self.i_sign, self.basis)
    }

    fn build(
        field: PrimeField,
        dimension: usize,
        dirac: usize,
        i_sign: ISign,
        basis: SpinorBasis,
    ) -> Result<Self, FingerprintError> {
        for d in [dimension, dirac] {
            if d < 4 || d % 2 == 1 || d > MAX_DIMENSION {
                return Err(FingerprintError::Dimension(d));
            }
        }
        if field.p() >= 1 << 31 {
            return Err(FingerprintError::Prime(field.p()));
        }
        let root = field.i().map_err(|_| FingerprintError::Prime(field.p()))?;
        let i = match i_sign {
            ISign::Plus => root,
            ISign::Minus => field.neg(root),
        };
        let p = field.p();
        let metric: Vec<u64> = (0..dimension)
            .map(|mu| if mu == 0 { 1 } else { p - 1 })
            .collect();
        let k = (dirac - 4) / 2;
        let (gamma, gamma5) = dirac_matrices(&field, i, k, dimension);
        let s = 4 << k;
        let (gamma, gamma5) = match basis {
            SpinorBasis::Dirac => (gamma, gamma5),
            SpinorBasis::Skew => skew(&field, &gamma, &gamma5, s),
        };
        let half = field.inv(2)?;
        let identity = |a: usize, b: usize| u64::from(a == b);
        let pl = FieldArray::from_fn(&[s, s], |x| {
            field.mul(
                half,
                field.sub(identity(x[0], x[1]), gamma5.get(&[x[0], x[1]])),
            )
        });
        let pr = FieldArray::from_fn(&[s, s], |x| {
            field.mul(
                half,
                field.add(identity(x[0], x[1]), gamma5.get(&[x[0], x[1]])),
            )
        });
        let mut eps = FieldArray::zeros(&[dimension; 4]);
        for perm in crate::functional::permutations(&[0usize, 1, 2, 3]) {
            let odd = perm_odd(&perm);
            eps.set(&perm, if odd { p - 1 } else { 1 });
        }
        Ok(Self {
            field,
            dimension,
            dirac,
            i_sign,
            basis,
            i,
            metric,
            gamma: Arc::new(gamma),
            gamma5: Arc::new(gamma5),
            projectors: (Arc::new(pl), Arc::new(pr)),
            eps: Arc::new(eps),
        })
    }

    /// The prime field.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
    ///
    /// assert_eq!(Representation::new(PrimeField::standard(), 4)?.field().p(), 2_146_435_201);
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn field(&self) -> &PrimeField {
        &self.field
    }

    /// The metric dimension `D`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
    ///
    /// assert_eq!(Representation::new(PrimeField::standard(), 8)?.dimension(), 8);
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn dimension(&self) -> usize {
        self.dimension
    }

    /// `D_F`: the dimension of the Dirac space (barred plus hatted directions).
    ///
    /// # Examples
    ///
    /// See [`Representation::with_dirac_dimension`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
    ///
    /// assert_eq!(Representation::new(PrimeField::standard(), 8)?.dirac_dimension(), 8);
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn dirac_dimension(&self) -> usize {
        self.dirac
    }

    /// The embedding of `i`.
    ///
    /// # Examples
    ///
    /// See [`ISign`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::{ISign, Representation}};
    ///
    /// assert_eq!(Representation::new(PrimeField::standard(), 4)?.i_sign(), ISign::Plus);
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn i_sign(&self) -> ISign {
        self.i_sign
    }

    /// The image of the imaginary unit.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
    ///
    /// let rep = Representation::new(PrimeField::standard(), 4)?;
    /// assert_eq!(rep.field().mul(rep.i(), rep.i()), rep.field().int(-1));
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn i(&self) -> u64 {
        self.i
    }

    /// The image of `re + i im`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
    /// use symbolica::domains::rational::Rational;
    ///
    /// let rep = Representation::new(PrimeField::standard(), 4)?;
    /// let z = rep.complex(&Rational::new(1, 2), &Rational::from(3))?;
    /// let f = rep.field();
    /// assert_eq!(f.mul(z, 2), f.add(1, f.mul(6, rep.i())));
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn complex(&self, re: &Rational, im: &Rational) -> Result<u64, FingerprintError> {
        let f = &self.field;
        Ok(f.add(f.rational(re)?, f.mul(f.rational(im)?, self.i)))
    }

    /// The image of a Symbolica number (a complex rational).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
    /// use symbolica::atom::Atom;
    ///
    /// let rep = Representation::new(PrimeField::standard(), 4)?;
    /// assert_eq!(rep.number((Atom::i() * Atom::num(2)).as_view())?, rep.field().mul(2, rep.i()));
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn number(&self, view: AtomView) -> Result<u64, FingerprintError> {
        number_image(&self.field, self.i, view)
    }

    /// `diag(g)`: `[1, -1, ..., -1]` modulo `p` (length `D`).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
    ///
    /// let rep = Representation::new(PrimeField::standard(), 4)?;
    /// assert_eq!(rep.metric()[..2], [1, rep.field().p() - 1]);
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn metric(&self) -> &[u64] {
        &self.metric
    }

    /// The barred directions `0..3` as a 0/1 mask of length `D`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
    ///
    /// assert_eq!(Representation::new(PrimeField::standard(), 6)?.bar(), vec![1, 1, 1, 1, 0, 0]);
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn bar(&self) -> Vec<u64> {
        (0..self.dimension).map(|mu| u64::from(mu < 4)).collect()
    }

    /// The hatted directions `4..D_F - 1` as a 0/1 mask of length `D`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
    ///
    /// assert_eq!(Representation::new(PrimeField::standard(), 6)?.hat(), vec![0, 0, 0, 0, 1, 1]);
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn hat(&self) -> Vec<u64> {
        (0..self.dimension)
            .map(|mu| u64::from(mu >= 4 && mu < self.dirac))
            .collect()
    }

    /// `k = (D_F - 4)/2`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
    ///
    /// assert_eq!(Representation::new(PrimeField::standard(), 10)?.hat_pairs(), 3);
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn hat_pairs(&self) -> usize {
        (self.dirac - 4) / 2
    }

    /// The spinor dimension `4 * 2^k`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
    ///
    /// assert_eq!(Representation::new(PrimeField::standard(), 8)?.spinor_dim(), 16);
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn spinor_dim(&self) -> usize {
        4 << self.hat_pairs()
    }

    /// `2^-k`: the factor of every closed spinor cycle (so that `tr 1 = 4`).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
    ///
    /// let rep = Representation::new(PrimeField::standard(), 6)?;
    /// assert_eq!(rep.field().mul(rep.trace_norm(), rep.spinor_dim() as u64), 4);
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn trace_norm(&self) -> u64 {
        self.field
            .inv(1 << self.hat_pairs())
            .expect("a power of two is invertible")
    }

    /// `gamma^mu` as `[mu, s, t]` (zero for `mu >= D_F`).
    ///
    /// # Examples
    ///
    /// See [`Representation`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
    ///
    /// let rep = Representation::new(PrimeField::standard(), 4)?;
    /// assert_eq!(rep.gamma().shape(), &[4, 4, 4]);
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn gamma(&self) -> &FieldArray {
        &self.gamma
    }

    /// `gamma5 = i gamma^0 gamma^1 gamma^2 gamma^3` as `[s, t]`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
    ///
    /// let rep = Representation::new(PrimeField::standard(), 4)?;
    /// // Dirac representation: gamma5 = [[0, 1], [1, 0]]
    /// assert_eq!((rep.gamma5().get(&[0, 2]), rep.gamma5().get(&[0, 0])), (1, 0));
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn gamma5(&self) -> &FieldArray {
        &self.gamma5
    }

    /// `(PL, PR) = ((1 - gamma5)/2, (1 + gamma5)/2)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
    ///
    /// let rep = Representation::new(PrimeField::standard(), 4)?;
    /// let (pl, pr) = rep.projectors();
    /// assert_eq!(rep.field().add(pl.get(&[0, 0]), pr.get(&[0, 0])), 1);
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn projectors(&self) -> (&FieldArray, &FieldArray) {
        (&self.projectors.0, &self.projectors.1)
    }

    /// `eps^{mu nu rho sigma}`, `eps^{0123} = +1`, zero outside the barred directions.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
    ///
    /// let rep = Representation::new(PrimeField::standard(), 6)?;
    /// assert_eq!((rep.eps().get(&[0, 1, 2, 3]), rep.eps().get(&[1, 0, 2, 3])), (1, rep.field().p() - 1));
    /// assert_eq!(rep.eps().get(&[0, 1, 2, 4]), 0);
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn eps(&self) -> &FieldArray {
        &self.eps
    }

    /// `g`, `gbar` or `ghat` with upper indices (diagonal `D x D`).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::{Metric, Representation}};
    ///
    /// let rep = Representation::new(PrimeField::standard(), 6)?;
    /// let ghat = rep.metric_tensor(Metric::Hat);
    /// assert_eq!((ghat.get(&[0, 0]), ghat.get(&[5, 5])), (0, rep.field().p() - 1));
    /// # Ok::<(), feynkit_renorm::fingerprint::FingerprintError>(())
    /// ```
    pub fn metric_tensor(&self, kind: Metric) -> FieldArray {
        let mask = match kind {
            Metric::Full => vec![1; self.dimension],
            Metric::Bar => self.bar(),
            Metric::Hat => self.hat(),
        };
        let d = self.dimension;
        FieldArray::from_fn(&[d, d], |x| {
            if x[0] == x[1] {
                self.metric[x[0]] * mask[x[0]]
            } else {
                0
            }
        })
    }
}

/// The image of a Symbolica number (a complex rational) for a given image `i`
/// of the imaginary unit.
pub(crate) fn number_image(
    f: &PrimeField,
    i: u64,
    view: AtomView,
) -> Result<u64, FingerprintError> {
    let AtomView::Num(num) = view else {
        return Err(FingerprintError::Head(view.to_string()));
    };
    match num.get_coeff_view() {
        CoefficientView::Natural(n, d, ni, di) => {
            let re = f.div(f.int(n), f.int(d))?;
            let im = f.div(f.int(ni), f.int(di))?;
            Ok(f.add(re, f.mul(im, i)))
        }
        CoefficientView::Large(re, im) => Ok(f.add(
            f.rational(&re.to_rat())?,
            f.mul(f.rational(&im.to_rat())?, i),
        )),
        _ => Err(FingerprintError::Head(view.to_string())),
    }
}

/// The three metrics of the vocabulary.
///
/// # Examples
///
/// See [`Representation::metric_tensor`].
///
/// ```
/// assert_ne!(feynkit_renorm::fingerprint::Metric::Bar, feynkit_renorm::fingerprint::Metric::Hat);
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Metric {
    /// `g`: all `D` directions.
    Full,
    /// `gbar`: the four barred directions.
    Bar,
    /// `ghat`: the hatted directions `4..D_F - 1`.
    Hat,
}

fn perm_odd(perm: &[usize]) -> bool {
    let mut odd = false;
    for i in 0..perm.len() {
        for j in i + 1..perm.len() {
            odd ^= perm[i] > perm[j];
        }
    }
    odd
}

type Mat = Vec<Vec<u64>>;

fn mat_mul(f: &PrimeField, a: &Mat, b: &Mat) -> Mat {
    (0..a.len())
        .map(|r| {
            (0..b[0].len())
                .map(|c| (0..b.len()).fold(0, |acc, k| f.add(acc, f.mul(a[r][k], b[k][c]))))
                .collect()
        })
        .collect()
}

fn kron(f: &PrimeField, a: &Mat, b: &Mat) -> Mat {
    let (ra, ca, rb, cb) = (a.len(), a[0].len(), b.len(), b[0].len());
    (0..ra * rb)
        .map(|r| {
            (0..ca * cb)
                .map(|c| f.mul(a[r / rb][c / cb], b[r % rb][c % cb]))
                .collect()
        })
        .collect()
}

fn scaled(f: &PrimeField, c: u64, a: &Mat) -> Mat {
    a.iter()
        .map(|row| row.iter().map(|x| f.mul(c, *x)).collect())
        .collect()
}

fn identity(n: usize) -> Mat {
    (0..n)
        .map(|r| (0..n).map(|c| u64::from(r == c)).collect())
        .collect()
}

/// The Dirac matrices `[D, S, S]` (zero beyond `D_F`) and `gamma5` `[S, S]`.
fn dirac_matrices(f: &PrimeField, i: u64, k: usize, dimension: usize) -> (FieldArray, FieldArray) {
    let (one, minus) = (1, f.p() - 1);
    let sigma: [Mat; 3] = [
        vec![vec![0, one], vec![one, 0]],
        vec![vec![0, f.neg(i)], vec![i, 0]],
        vec![vec![one, 0], vec![0, minus]],
    ];
    let mut g4: Vec<Mat> = vec![vec![
        vec![1, 0, 0, 0],
        vec![0, 1, 0, 0],
        vec![0, 0, minus, 0],
        vec![0, 0, 0, minus],
    ]];
    for s in &sigma {
        let mut m = vec![vec![0; 4]; 4];
        for r in 0..2 {
            for c in 0..2 {
                m[r][c + 2] = s[r][c];
                m[r + 2][c] = f.neg(s[r][c]);
            }
        }
        g4.push(m);
    }
    let g5 = scaled(
        f,
        i,
        &mat_mul(f, &mat_mul(f, &mat_mul(f, &g4[0], &g4[1]), &g4[2]), &g4[3]),
    );
    let unit = identity(1 << k);
    let mut gammas: Vec<Mat> = g4.iter().map(|g| kron(f, g, &unit)).collect();
    for m in 0..k {
        for s in [&sigma[0], &sigma[1]] {
            let mut e: Mat = vec![vec![1]];
            for _ in 0..m {
                e = kron(f, &e, &sigma[2]);
            }
            e = kron(f, &e, s);
            for _ in m + 1..k {
                e = kron(f, &e, &identity(2));
            }
            gammas.push(kron(f, &g5, &scaled(f, i, &e)));
        }
    }
    let s = 4 << k;
    let dirac = gammas.len();
    let gamma = FieldArray::from_fn(&[dimension, s, s], |x| {
        if x[0] < dirac {
            gammas[x[0]][x[1]][x[2]]
        } else {
            0
        }
    });
    let big5 = kron(f, &g5, &unit);
    let gamma5 = FieldArray::from_fn(&[s, s], |x| big5[x[0]][x[1]]);
    (gamma, gamma5)
}

/// [`SpinorBasis::Skew`]: `S M S^-1` for every `gamma^mu` (`[D, s, s]`) and `gamma5` (`[s, s]`), `S = 1 + N` with `N`
/// the unit superdiagonal of the `s`-dimensional spinor space, `(S^-1)_{ab} = (-1)^(b - a)` for `b >= a`, else 0.
fn skew(f: &PrimeField, gamma: &FieldArray, gamma5: &FieldArray, s: usize) -> (FieldArray, FieldArray) {
    let sm: Mat = (0..s).map(|r| (0..s).map(|c| u64::from(c == r || c == r + 1)).collect()).collect();
    let inv: Mat = (0..s)
        .map(|r| {
            (0..s)
                .map(|c| {
                    if c < r {
                        0
                    } else if (c - r) % 2 == 0 {
                        1
                    } else {
                        f.p() - 1
                    }
                })
                .collect()
        })
        .collect();
    let conj = |m: &Mat| mat_mul(f, &mat_mul(f, &sm, m), &inv);
    let d = gamma.shape()[0];
    let gs: Vec<Mat> = (0..d)
        .map(|mu| conj(&(0..s).map(|a| (0..s).map(|b| gamma.get(&[mu, a, b])).collect()).collect()))
        .collect();
    let g5 = conj(&(0..s).map(|a| (0..s).map(|b| gamma5.get(&[a, b])).collect()).collect());
    (
        FieldArray::from_fn(&[d, s, s], |x| gs[x[0]][x[1]][x[2]]),
        FieldArray::from_fn(&[s, s], |x| g5[x[0]][x[1]]),
    )
}

// ------------------------------------------------------------------------------------------ samples

/// The key of a parameter value: its symbol and whether it is the conjugate.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{fingerprint::ValueKey, functional::parameter_symbol};
///
/// let y = ValueKey { symbol: parameter_symbol("y_u", false), conjugate: true };
/// assert_eq!(y.name(), "conj:y_u");
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct ValueKey {
    /// The symbol of the parameter.
    pub symbol: Symbol,
    /// Whether the key is `conj(symbol)`.
    pub conjugate: bool,
}

impl ValueKey {
    /// The name of the key as the specification writes it (`"conj:<name>"`
    /// for a conjugate).
    ///
    /// # Examples
    ///
    /// See [`ValueKey`].
    ///
    /// ```
    /// use feynkit_renorm::{fingerprint::ValueKey, functional::parameter_symbol};
    ///
    /// assert_eq!(ValueKey { symbol: parameter_symbol("g", true), conjugate: false }.name(), "g");
    /// ```
    pub fn name(&self) -> String {
        let base = self.symbol.get_stripped_name();
        if self.conjugate {
            format!("conj:{base}")
        } else {
            base.to_owned()
        }
    }
}

/// External data for `n` evaluations of one leg class.
///
/// `legs`: the legs (fields, free labels, momentum numbers); momenta of shape
/// `[n, D]` (contravariant) by momentum number; polarisations `[n, slot dims]`
/// per leg (slot order of the field); `parameters`: per-sample flavour
/// matrices `[n, N_f, N_f]`; `flavours[j]`: the flavour factor `[n, N_f]` of the
/// polarisation of leg `j` when it is a product `rest x phi`. All entries are
/// elements of `GF(p)`.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?;
/// let s = fp.samples(&["Qbar", "Q", "G"], 5, 0)?;
/// assert_eq!((s.n(), s.polarisations()[0].shape()), (5, &[5, 4, 3, 2][..]));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct Samples {
    legs: Vec<Leg>,
    n: usize,
    momenta: BTreeMap<usize, FieldArray>,
    polarisations: Vec<FieldArray>,
    parameters: BTreeMap<ValueKey, FieldArray>,
    flavours: Vec<Option<FieldArray>>,
}

impl Samples {
    /// The samples with the component slots `(slot, component)` of each leg
    /// fixed (`components[j]` for leg `j`): the labels of those slots dropped,
    /// the polarisations taken at the components. An expression written at
    /// component level (no label for those slots, e.g. one written particle of
    /// an `SU(2)` multiplet) is evaluated on exactly the data on which the
    /// multiplet-level expression is evaluated with the polarisation restricted
    /// to the component. A leg with a fixed slot loses its flavour factor.
    ///
    /// # Errors
    ///
    /// [`FingerprintError::Shape`] for a number of legs other than the
    /// samples', a slot or a component out of range, or a slot fixed twice.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?;
    /// let s = fp.samples(&["H", "Hdag"], 2, 0)?;
    /// let r = s.reduced(&[vec![(0, 1)], vec![]])?;
    /// assert!(r.legs()[0].labels.is_empty());
    /// assert_eq!(r.polarisations()[0].shape(), &[2]);
    /// assert_eq!(r.polarisations()[0].get(&[1]), s.polarisations()[0].get(&[1, 1]));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn reduced(&self, components: &[Vec<(usize, usize)>]) -> Result<Samples, FingerprintError> {
        if components.len() != self.legs.len() {
            return Err(FingerprintError::Shape(format!(
                "{} component lists for {} legs",
                components.len(),
                self.legs.len()
            )));
        }
        let mut legs = Vec::with_capacity(self.legs.len());
        let mut pols = Vec::with_capacity(self.legs.len());
        let mut flavours = Vec::with_capacity(self.legs.len());
        for (j, (leg, comps)) in self.legs.iter().zip(components).enumerate() {
            let pol = &self.polarisations[j];
            let shape = pol.shape();
            let mut fixed: BTreeMap<usize, usize> = BTreeMap::new();
            for &(slot, c) in comps {
                if slot >= leg.labels.len()
                    || c >= shape[1 + slot]
                    || fixed.insert(slot, c).is_some()
                {
                    return Err(FingerprintError::Shape(format!(
                        "leg {j} ({}): component ({slot}, {c}) of slots {:?}",
                        leg.field,
                        &shape[1..]
                    )));
                }
            }
            let keep: Vec<usize> = (0..leg.labels.len())
                .filter(|s| !fixed.contains_key(s))
                .collect();
            let mut new_shape = vec![shape[0]];
            new_shape.extend(keep.iter().map(|s| shape[1 + s]));
            let arr = FieldArray::from_fn(&new_shape, |ix| {
                let mut full = Vec::with_capacity(shape.len());
                full.push(ix[0]);
                let mut k = 1;
                for s in 0..leg.labels.len() {
                    match fixed.get(&s) {
                        Some(c) => full.push(*c),
                        None => {
                            full.push(ix[k]);
                            k += 1;
                        }
                    }
                }
                pol.get(&full)
            });
            legs.push(Leg {
                field: leg.field.clone(),
                labels: keep.iter().map(|s| leg.labels[*s].clone()).collect(),
                momentum: leg.momentum,
            });
            pols.push(arr);
            flavours.push(if fixed.is_empty() {
                self.flavours.get(j).cloned().flatten()
            } else {
                None
            });
        }
        Ok(Samples {
            legs,
            n: self.n,
            momenta: self.momenta.clone(),
            polarisations: pols,
            parameters: self.parameters.clone(),
            flavours,
        })
    }

    /// The legs.
    ///
    /// # Examples
    ///
    /// See [`Samples`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let s = Fingerprinter::new(&model, PrimeField::standard(), 4)?.samples(&["H", "Hdag"], 1, 0)?;
    /// assert_eq!(s.legs()[1].field, "Hdag");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn legs(&self) -> &[Leg] {
        &self.legs
    }

    /// The number of samples.
    ///
    /// # Examples
    ///
    /// See [`Samples`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert_eq!(Fingerprinter::new(&model, PrimeField::standard(), 4)?.samples(&["H", "Hdag"], 3, 0)?.n(), 3);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn n(&self) -> usize {
        self.n
    }

    /// The momenta `[n, D]` by momentum number.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?;
    /// let s = fp.samples(&["H", "Hdag", "B"], 2, 0)?;
    /// let f = fp.field();
    /// // momentum conservation, component by component
    /// for j in 0..2 { for mu in 0..4 {
    ///     let total = (1..=3).fold(0, |acc, k| f.add(acc, s.momenta()[&k].get(&[j, mu])));
    ///     assert_eq!(total, 0);
    /// } }
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn momenta(&self) -> &BTreeMap<usize, FieldArray> {
        &self.momenta
    }

    /// The polarisations `[n, slot dims]` per leg.
    ///
    /// # Examples
    ///
    /// See [`Samples`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let s = Fingerprinter::new(&model, PrimeField::standard(), 6)?.samples(&["B", "B"], 1, 0)?;
    /// assert_eq!(s.polarisations()[0].shape(), &[1, 6]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn polarisations(&self) -> &[FieldArray] {
        &self.polarisations
    }

    /// The per-sample flavour matrices `[n, N_f, N_f]` by value key.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm")?;
    /// let s = Fingerprinter::new(&model, PrimeField::standard(), 4)?.samples(&["H", "Hdag"], 2, 0)?;
    /// assert_eq!(s.parameters().len(), 6); // y_u, y_d, y_e and their conjugates
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn parameters(&self) -> &BTreeMap<ValueKey, FieldArray> {
        &self.parameters
    }

    /// `(rest, phi)` with `polarisation[j] = rest x phi`: the polarisation of leg
    /// `j` without its flavour slot `[n, other slot dims]` and the flavour
    /// vectors `[n, N_f]` (exact division in `GF(p)`); refuses a leg whose
    /// polarisation is not a flavour product.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm")?;
    /// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?;
    /// let s = fp.samples(&["Ebar", "E", "B"], 1, 0)?;
    /// let (rest, phi) = s.factor(1, fp.field())?;
    /// let f = fp.field();
    /// assert_eq!(f.mul(rest.get(&[0, 2]), phi.get(&[0, 1])), s.polarisations()[1].get(&[0, 2, 1]));
    /// assert!(s.factor(2, fp.field()).is_err());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn factor(
        &self,
        j: usize,
        field: &PrimeField,
    ) -> Result<(FieldArray, FieldArray), FingerprintError> {
        let phi = self
            .flavours
            .get(j)
            .and_then(Option::as_ref)
            .ok_or_else(|| FingerprintError::Shape(format!("leg {j} is not a flavour product")))?;
        let pol = &self.polarisations[j];
        let shape = pol.shape();
        let nf = *shape.last().expect("a flavour slot");
        let rest_shape: Vec<usize> = shape[..shape.len() - 1].to_vec();
        let mut rest = FieldArray::zeros(&rest_shape);
        let inner: usize = rest_shape[1..].iter().product();
        for s in 0..self.n {
            let c = (0..nf)
                .find(|&c| phi.get(&[s, c]) != 0)
                .ok_or_else(|| FingerprintError::Shape("a zero flavour vector".into()))?;
            let inv = field.inv(phi.get(&[s, c]))?;
            for x in 0..inner {
                let v = pol.data()[(s * inner + x) * nf + c];
                let mut index = vec![s];
                let mut rem = x;
                let mut tail = Vec::new();
                for &d in rest_shape[1..].iter().rev() {
                    tail.push(rem % d);
                    rem /= d;
                }
                tail.reverse();
                index.extend(tail);
                rest.set(&index, field.mul(v, inv));
            }
        }
        Ok((rest, phi.clone()))
    }
}

/// A deterministic hash of a list of names (FNV-1a, 64 bits).
fn name_hash<S: AsRef<str>>(names: &[S]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for name in names {
        for b in name.as_ref().bytes().chain([0x1f]) {
            h ^= u64::from(b);
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    h
}

/// A uniform element of `GF(p)` (rejection sampling, no modulo bias).
fn uniform(stream: &mut SampleStream, p: u64) -> u64 {
    let zone = u64::MAX - u64::MAX % p;
    loop {
        let w = stream.next_word();
        if w < zone {
            return w % p;
        }
    }
}

const TAG_SAMPLE: u64 = 0x5341_4d50_4c45;
const TAG_MATRIX: u64 = 0x4d41_5452_4958;
const TAG_PARAMETER: u64 = 0x0050_4152_414d;

// ------------------------------------------------------------------------------------- fingerprinter

/// The value of a parameter given to a [`Fingerprinter`].
///
/// # Examples
///
/// ```
/// use feynkit_renorm::fingerprint::Value;
/// use symbolica::domains::rational::Rational;
///
/// let v = Value::Scalar(Rational::new(1, 2));
/// assert!(matches!(v, Value::Scalar(_)));
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Value {
    /// A scalar (its image in `GF(p)` is taken).
    Scalar(Rational),
    /// A flavour matrix `[N_f][N_f]`, the same in every sample.
    Matrix(Vec<Vec<Rational>>),
}

/// The number of samples per class of a fingerprint matrix.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::fingerprint::SamplesPerClass;
///
/// assert_eq!(SamplesPerClass::Fixed(2), SamplesPerClass::Fixed(2));
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub enum SamplesPerClass {
    /// The number of functionals that contribute to the class plus two (enough
    /// for an exact rank with probability `>= 1 - deg n / p`).
    #[default]
    Automatic,
    /// The same number for every class.
    Fixed(usize),
    /// A number per class.
    PerClass(BTreeMap<Vec<String>, usize>),
}

/// A fingerprint matrix: `values[row][column]` with the rows grouped by leg
/// class. `layout` lists `(class, number of samples)` in row order; pass it to
/// [`Fingerprinter::matrix`] to fingerprint further functionals on exactly
/// the same rows.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{exact::PrimeField, fingerprint::{Fingerprinter, MatrixRequest}, functional::LocalFunctional};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?;
/// let w = LocalFunctional::from_oracle(model.fields(), "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)")?;
/// let m = fp.matrix(&[w.clone(), w], &MatrixRequest::default())?;
/// assert_eq!((m.rows(), m.columns()), (4, 2)); // one class, 2 + 2 samples
/// assert_eq!(m.row(0)[0], m.row(0)[1]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FingerprintMatrix {
    field: PrimeField,
    layout: Vec<(Vec<String>, usize)>,
    columns: usize,
    values: Vec<u64>,
}

impl FingerprintMatrix {
    /// The prime field.
    ///
    /// # Examples
    ///
    /// See [`FingerprintMatrix`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::{Fingerprinter, MatrixRequest}};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let m = Fingerprinter::new(&model, PrimeField::standard(), 4)?.matrix(&[], &MatrixRequest::default())?;
    /// assert_eq!(m.field().p(), 2_146_435_201);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn field(&self) -> &PrimeField {
        &self.field
    }

    /// `(class, number of samples)` in row order.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::{Fingerprinter, MatrixRequest}};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let m = Fingerprinter::new(&model, PrimeField::standard(), 4)?.matrix(&[], &MatrixRequest::default())?;
    /// assert!(m.layout().is_empty());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn layout(&self) -> &[(Vec<String>, usize)] {
        &self.layout
    }

    /// The number of rows.
    ///
    /// # Examples
    ///
    /// See [`FingerprintMatrix`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::{Fingerprinter, MatrixRequest}};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert_eq!(Fingerprinter::new(&model, PrimeField::standard(), 4)?.matrix(&[], &MatrixRequest::default())?.rows(), 0);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn rows(&self) -> usize {
        self.layout.iter().map(|(_, n)| n).sum()
    }

    /// The number of columns.
    ///
    /// # Examples
    ///
    /// See [`FingerprintMatrix`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::{Fingerprinter, MatrixRequest}};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert_eq!(Fingerprinter::new(&model, PrimeField::standard(), 4)?.matrix(&[], &MatrixRequest::default())?.columns(), 0);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn columns(&self) -> usize {
        self.columns
    }

    /// Row `r`.
    ///
    /// # Examples
    ///
    /// See [`FingerprintMatrix`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::{Fingerprinter, MatrixRequest}, functional::LocalFunctional};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let w = LocalFunctional::from_oracle(model.fields(), "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)")?;
    /// let m = Fingerprinter::new(&model, PrimeField::standard(), 4)?.matrix(&[w], &MatrixRequest::default())?;
    /// assert_eq!(m.row(1).len(), 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn row(&self, r: usize) -> &[u64] {
        &self.values[r * self.columns..(r + 1) * self.columns]
    }

    /// The rows of one class.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::{Fingerprinter, MatrixRequest}, functional::LocalFunctional};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let w = LocalFunctional::from_oracle(model.fields(), "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)")?;
    /// let m = Fingerprinter::new(&model, PrimeField::standard(), 4)?.matrix(&[w], &MatrixRequest::default())?;
    /// assert_eq!(m.block(&["gh_B".to_owned()]).map(|b| b.len()), Some(3));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn block(&self, class: &[String]) -> Option<Vec<&[u64]>> {
        let mut start = 0;
        for (c, n) in &self.layout {
            if c.as_slice() == class {
                return Some((start..start + n).map(|r| self.row(r)).collect());
            }
            start += n;
        }
        None
    }

    /// The rows as vectors.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::{Fingerprinter, MatrixRequest}};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let m = Fingerprinter::new(&model, PrimeField::standard(), 4)?.matrix(&[], &MatrixRequest::default())?;
    /// assert!(m.to_rows().is_empty());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn to_rows(&self) -> Vec<Vec<u64>> {
        (0..self.rows()).map(|r| self.row(r).to_vec()).collect()
    }

    /// numerica's matrix of the values (for ranks, kernels and solves with
    /// [`crate::exact::FieldMatrix`]).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::{FieldMatrix, PrimeField}, fingerprint::{Fingerprinter, MatrixRequest}, functional::LocalFunctional};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let w = LocalFunctional::from_oracle(model.fields(), "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)")?;
    /// let m = Fingerprinter::new(&model, PrimeField::standard(), 4)?.matrix(&[w.clone(), w], &MatrixRequest::default())?;
    /// assert_eq!(m.to_matrix()?.rank(), 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn to_matrix(&self) -> Result<Matrix<Zp64>, FingerprintError> {
        Ok(self.field.matrix(&self.to_rows())?)
    }
}

/// The request of [`Fingerprinter::matrix`].
///
/// # Examples
///
/// See [`FingerprintMatrix`].
///
/// ```
/// use feynkit_renorm::fingerprint::{MatrixRequest, SamplesPerClass};
///
/// let r = MatrixRequest { samples_per_class: SamplesPerClass::Fixed(3), ..Default::default() };
/// assert!(r.classes.is_none() && r.layout.is_none() && r.salt == 0);
/// ```
#[derive(Clone, Debug, Default)]
pub struct MatrixRequest {
    /// The classes (default: the union of the leg classes of the functionals,
    /// in canonical order).
    pub classes: Option<Vec<Vec<String>>>,
    /// The number of samples per class.
    pub samples_per_class: SamplesPerClass,
    /// Classes and counts of a previous matrix (overrides the two above).
    pub layout: Option<Vec<(Vec<String>, usize)>>,
    /// The salt of the samples.
    pub salt: u64,
}

/// Exact evaluation of vertex functions of a model on plane-wave samples
/// (module documentation).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter, functional::LocalFunctional};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?;
/// let text = "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)*hepkit_renorm_param::{real}::gp";
/// let w = LocalFunctional::from_oracle(model.fields(), text)?;
/// let s = fp.samples(&["gh_B"], 2, 0)?;
/// let values = fp.functional(&w, &s)?;
/// // a one-point function: the polarisation times the coupling
/// assert_eq!(values[0], fp.field().mul(s.polarisations()[0].get(&[0]), fp.scalar_value("gp")?));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub struct Fingerprinter<'m> {
    model: &'m Model,
    rep: Representation,
    seed: u64,
    overrides: BTreeMap<String, Value>,
    scalars: HashMap<ValueKey, u64>,
    constants: HashMap<Symbol, u64>,
    fixed_matrices: HashMap<ValueKey, Arc<FieldArray>>,
    sample_matrices: Vec<ValueKey>,
    groups: GroupEvaluator,
    cache: Mutex<HashMap<CacheKey, Arc<Vec<Compiled>>>>,
    symbolic: SymbolicCache,
}

/// The cache key of compiled networks: the canonical text of a class piece and the fields of the legs.
type CacheKey = (String, Vec<String>);

/// Whether to keep newly compiled networks for other evaluations at this point.
/// Both modes reuse an existing entry and share the same symbolic preparation.
#[derive(Clone, Copy)]
pub(crate) enum OnMiss {
    Store,
    Discard,
}

/// The symbolic preparation of the class pieces of functionals: per functional and class, the restriction of
/// the functional to the class, the canonical text of the piece (the key of every fingerprinter's compile
/// cache) and its monomials, or `None` for a zero piece. Nothing in it depends on the prime field, the
/// embedding of `i` or the dimension, so the fingerprinters of one context share it
/// ([`Fingerprinter::with_symbolic_cache`]; the copies made by `with_seed`, `with_values`, `with_i_sign` and
/// `with_field` share their original's); each fingerprinter still compiles the numbers of its own field.
#[derive(Clone, Default)]
pub struct SymbolicCache(Arc<Mutex<SymbolicPieces>>);

/// Functional -> class -> its prepared piece (`None`: zero), the content of a [`SymbolicCache`].
type SymbolicPieces = HashMap<Atom, HashMap<Vec<String>, Option<Arc<SymbolicPiece>>>>;

/// One prepared class piece ([`SymbolicCache`]).
struct SymbolicPiece {
    key: String,
    monomials: Vec<crate::functional::Monomial>,
}

impl SymbolicCache {
    /// The prepared piece of `functional` in the class `class` (cached), `None` for a zero piece.
    fn piece(
        &self,
        functional: &LocalFunctional,
        class: &[String],
    ) -> Result<Option<Arc<SymbolicPiece>>, FingerprintError> {
        let expr = functional.density().expression();
        if let Some(hit) = self
            .0
            .lock()
            .expect("symbolic cache")
            .get(expr)
            .and_then(|per| per.get(class))
        {
            return Ok(hit.clone());
        }
        let refs: Vec<&str> = class.iter().map(String::as_str).collect();
        let piece = functional.density().restricted(&refs)?;
        let value = if piece.is_zero() {
            None
        } else {
            Some(Arc::new(SymbolicPiece {
                key: piece.expression().to_canonical_string(),
                monomials: piece.monomials()?,
            }))
        };
        self.0
            .lock()
            .expect("symbolic cache")
            .entry(expr.clone())
            .or_default()
            .insert(class.to_vec(), value.clone());
        Ok(value)
    }
}

impl std::fmt::Debug for SymbolicCache {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("SymbolicCache")
    }
}

impl std::fmt::Debug for Fingerprinter<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Fingerprinter")
            .field("model", &self.model.name())
            .field("p", &self.rep.field.p())
            .field("dimension", &self.rep.dimension)
            .field("i_sign", &self.rep.i_sign)
            .field("seed", &self.seed)
            .finish()
    }
}

impl<'m> Fingerprinter<'m> {
    /// The fingerprinter of a model in dimension `D` with seed 0, random
    /// parameter values and `i_sign = +1`.
    ///
    /// # Examples
    ///
    /// See [`Fingerprinter`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert_eq!(Fingerprinter::new(&model, PrimeField::standard(), 8)?.dimension(), 8);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn new(
        model: &'m Model,
        field: PrimeField,
        dimension: usize,
    ) -> Result<Self, FingerprintError> {
        Self::build(
            model,
            Representation::new(field, dimension)?,
            0,
            BTreeMap::new(),
        )
    }

    fn build(
        model: &'m Model,
        rep: Representation,
        seed: u64,
        overrides: BTreeMap<String, Value>,
    ) -> Result<Self, FingerprintError> {
        let mut this = Self {
            model,
            seed,
            overrides,
            scalars: HashMap::new(),
            constants: HashMap::new(),
            fixed_matrices: HashMap::new(),
            sample_matrices: Vec::new(),
            groups: GroupEvaluator::for_model(model, rep.field.clone(), rep.i_sign)?,
            cache: Mutex::new(HashMap::new()),
            symbolic: SymbolicCache::default(),
            rep,
        };
        this.parameter_values()?;
        Ok(this)
    }

    /// The same fingerprinter with the given symbolic cache ([`SymbolicCache`]: shared by the fingerprinters
    /// of one context across prime fields, embeddings of `i` and dimensions).
    pub fn with_symbolic_cache(mut self, symbolic: SymbolicCache) -> Self {
        self.symbolic = symbolic;
        self
    }

    /// A copy with another seed of the samples and of the random parameter values.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?;
    /// assert_ne!(fp.scalar_value("g")?, fp.with_seed(1)?.scalar_value("g")?);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn with_seed(&self, seed: u64) -> Result<Self, FingerprintError> {
        let mut out = Self::build(self.model, self.rep.clone(), seed, self.overrides.clone())?;
        out.constants = self.constants.clone();
        out.symbolic = self.symbolic.clone();
        Ok(out)
    }

    /// A copy with these parameter values merged into the current ones:
    /// specification names of parameters and couplings, `"conj:<name>"` for the
    /// conjugate of a complex parameter, matrices for flavour matrices (then
    /// the same matrix in every sample). Refuses unknown names.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::{Fingerprinter, Value}};
    /// use symbolica::domains::rational::Rational;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?
    ///     .with_values([("g", Value::Scalar(Rational::from(3)))])?;
    /// assert_eq!(fp.scalar_value("g")?, 3);
    /// assert!(fp.with_values([("nothing", Value::Scalar(Rational::from(1)))]).is_err());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn with_values<'a>(
        &self,
        values: impl IntoIterator<Item = (&'a str, Value)>,
    ) -> Result<Self, FingerprintError> {
        let mut overrides = self.overrides.clone();
        for (k, v) in values {
            overrides.insert(k.to_owned(), v);
        }
        let mut out = Self::build(self.model, self.rep.clone(), self.seed, overrides)?;
        out.constants = self.constants.clone();
        out.symbolic = self.symbolic.clone();
        Ok(out)
    }

    /// A copy with another embedding of `i`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::{Fingerprinter, ISign}};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?.with_i_sign(ISign::Minus)?;
    /// assert_eq!(fp.representation().i_sign(), ISign::Minus);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn with_i_sign(&self, i_sign: ISign) -> Result<Self, FingerprintError> {
        let mut out = Self::build(
            self.model,
            self.rep.with_i_sign(i_sign),
            self.seed,
            self.overrides.clone(),
        )?;
        out.constants = self.constants.clone();
        out.symbolic = self.symbolic.clone();
        Ok(out)
    }

    /// A copy in another basis of the spinor space ([`SpinorBasis`]; the samples, the parameter values and the
    /// constants unchanged: they do not depend on the basis).
    ///
    /// # Examples
    ///
    /// See [`SpinorBasis`] and [`Representation::with_basis`]; `m13_ng::values` compares every value in both bases
    /// (its `BASES`), and the tests run it.
    ///
    /// # Errors
    ///
    /// As [`Fingerprinter::with_i_sign`]: the copy's fingerprinter does not build.
    pub fn with_basis(&self, basis: SpinorBasis) -> Result<Self, FingerprintError> {
        let mut out = Self::build(self.model, self.rep.with_basis(basis), self.seed, self.overrides.clone())?;
        out.constants = self.constants.clone();
        out.symbolic = self.symbolic.clone();
        Ok(out)
    }

    /// A copy in another prime field.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?.with_field(PrimeField::second())?;
    /// assert_eq!(fp.field().p(), PrimeField::second().p());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn with_field(&self, field: PrimeField) -> Result<Self, FingerprintError> {
        let rep = Representation::new(field, self.rep.dimension)?
            .with_dirac_dimension(self.rep.dirac)?
            .with_i_sign(self.rep.i_sign)
            .with_basis(self.rep.basis);
        let mut out = Self::build(self.model, rep, self.seed, self.overrides.clone())?;
        out.constants = self.constants.clone();
        out.symbolic = self.symbolic.clone();
        Ok(out)
    }

    /// A copy in which the symbol `name` (a constant that is not a parameter of
    /// the model, e.g. `symbolica::𝜋` in loop factors) takes the value `value`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    /// use symbolica::atom::{Atom, AtomCore};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let pi = Atom::var(symbolica::atom::Symbol::PI);
    /// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?.with_constant(pi.get_symbol().unwrap(), 13);
    /// let s = fp.samples(&[] as &[&str], 1, 0)?;
    /// assert_eq!(fp.evaluate(&(&pi * &pi), &s)?, vec![169]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn with_constant(mut self, symbol: Symbol, value: u64) -> Self {
        self.constants.insert(symbol, value % self.rep.field.p());
        self.clear_cache();
        self
    }

    fn clear_cache(&self) {
        self.cache.lock().expect("cache").clear();
    }

    /// The model.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert_eq!(Fingerprinter::new(&model, PrimeField::standard(), 4)?.model().name(), "sm_one_family");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn model(&self) -> &'m Model {
        self.model
    }

    /// The explicit representation.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert_eq!(Fingerprinter::new(&model, PrimeField::standard(), 6)?.representation().spinor_dim(), 8);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn representation(&self) -> &Representation {
        &self.rep
    }

    /// The prime field.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert_eq!(Fingerprinter::new(&model, PrimeField::standard(), 4)?.field().p(), 2_146_435_201);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn field(&self) -> &PrimeField {
        &self.rep.field
    }

    /// The explicit dimension `D`.
    ///
    /// # Examples
    ///
    /// See [`Fingerprinter::new`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert_eq!(Fingerprinter::new(&model, PrimeField::standard(), 10)?.dimension(), 10);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn dimension(&self) -> usize {
        self.rep.dimension
    }

    /// The seed.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert_eq!(Fingerprinter::new(&model, PrimeField::standard(), 4)?.seed(), 0);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn seed(&self) -> u64 {
        self.seed
    }

    /// Everything that determines [`Fingerprinter::evaluate`]: the model (address and name), the
    /// representation (field, `D`, Dirac dimension, sign of `i`), the seed, the parameter
    /// overrides and the constants. Fingerprinters of equal identity give equal values on equal
    /// samples (what [`crate::laurent_data::LaurentData`] relies on to evaluate a class once).
    pub fn evaluation_identity(&self) -> String {
        let mut constants: Vec<String> = self
            .constants
            .iter()
            .map(|(s, v)| format!("{s:?}={v}"))
            .collect();
        constants.sort();
        format!(
            "{:p}|{}|{:?}|{}|{}|{:?}|{}|{:?}|{constants:?}",
            std::ptr::from_ref(self.model),
            self.model.name(),
            self.rep.field,
            self.rep.dimension,
            self.rep.dirac,
            self.rep.i_sign,
            self.seed,
            self.overrides,
        )
    }

    /// The value of a scalar parameter or coupling (`"conj:<name>"` for a
    /// conjugate) at the fingerprinter's point.
    ///
    /// # Examples
    ///
    /// See [`Fingerprinter::with_values`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert_ne!(Fingerprinter::new(&model, PrimeField::standard(), 4)?.scalar_value("lambda")?, 0);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn scalar_value(&self, name: &str) -> Result<u64, FingerprintError> {
        let key = self.value_key(name)?;
        self.scalars
            .get(&key)
            .copied()
            .ok_or_else(|| FingerprintError::NoValue(name.to_owned()))
    }

    /// The scalar values by key (the symbol `d` included, with the value `D`).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let fp = Fingerprinter::new(&model, PrimeField::standard(), 6)?;
    /// assert_eq!(fp.scalar_values().len(), 10); // 9 parameters and couplings, and d
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn scalar_values(&self) -> &HashMap<ValueKey, u64> {
        &self.scalars
    }

    /// The value keys of the flavour matrices that are sample data (not fixed
    /// by a value).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm")?;
    /// assert_eq!(Fingerprinter::new(&model, PrimeField::standard(), 4)?.per_sample_matrices().len(), 6);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn per_sample_matrices(&self) -> &[ValueKey] {
        &self.sample_matrices
    }

    /// The value key of a name (`"conj:<name>"` for a conjugate).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family_complex")
    ///     .or_else(|_| feynkit_renorm::spec::Model::builtin("sm"))?;
    /// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?;
    /// assert!(fp.value_key("conj:y_u")?.conjugate);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn value_key(&self, name: &str) -> Result<ValueKey, FingerprintError> {
        let (base, conjugate) = match name.strip_prefix("conj:") {
            Some(base) => (base, true),
            None => (name, false),
        };
        let symbol = crate::functional::parameter(self.model, base)
            .map_err(|_| FingerprintError::UnknownParameter(name.to_owned()))?;
        if conjugate && symbol.is_real() {
            return Err(FingerprintError::UnknownParameter(name.to_owned()));
        }
        Ok(ValueKey { symbol, conjugate })
    }

    fn parameter_values(&mut self) -> Result<(), FingerprintError> {
        let f = self.rep.field.clone();
        let model = self.model;
        let mut names: Vec<String> = model
            .group()
            .factors()
            .iter()
            .map(|x| x.coupling().to_owned())
            .collect();
        names.extend(model.spec().parameters.iter().map(|p| p.name.clone()));
        // a symbolic multiplicity is a real scalar variable (never the sampling size)
        names.extend(model.multiplicity().symbol().map(str::to_owned));
        for key in self.overrides.keys() {
            let base = key.strip_prefix("conj:").unwrap_or(key);
            if !names.iter().any(|n| n == base) {
                return Err(FingerprintError::UnknownParameter(key.clone()));
            }
        }
        self.scalars.insert(
            ValueKey {
                symbol: heads().d,
                conjugate: false,
            },
            (self.rep.dimension as u64) % f.p(),
        );
        for name in &names {
            let symbol = crate::functional::parameter(model, name)?;
            let matrix = model.is_matrix(name);
            let mut keys = vec![(name.clone(), false)];
            if !symbol.is_real() {
                keys.push((format!("conj:{name}"), true));
            }
            for (key_name, conjugate) in keys {
                let key = ValueKey { symbol, conjugate };
                match self.overrides.get(&key_name) {
                    Some(Value::Scalar(q)) if !matrix => {
                        self.scalars.insert(key, f.rational(q)?);
                    }
                    Some(Value::Matrix(rows)) if matrix => {
                        let nf = model.generations();
                        if rows.len() != nf || rows.iter().any(|r| r.len() != nf) {
                            return Err(FingerprintError::Shape(format!(
                                "{key_name} must be {nf} x {nf}"
                            )));
                        }
                        let mut data = Vec::with_capacity(nf * nf);
                        for r in rows {
                            for q in r {
                                data.push(f.rational(q)?);
                            }
                        }
                        self.fixed_matrices
                            .insert(key, Arc::new(FieldArray::from_data(&[nf, nf], data)?));
                    }
                    Some(_) => {
                        return Err(FingerprintError::Shape(format!(
                            "{key_name}: a matrix for a flavour matrix, a scalar otherwise"
                        )));
                    }
                    None if matrix => self.sample_matrices.push(key),
                    None => {
                        let mut stream = SampleStream::new(&[
                            TAG_PARAMETER,
                            self.seed,
                            name_hash(&[key_name.as_str()]),
                            f.p(),
                        ]);
                        self.scalars.insert(key, stream.nonzero(&f));
                    }
                }
            }
        }
        self.sample_matrices.sort();
        Ok(())
    }

    /// The component dimension of a label.
    fn label_dim(&self, label: AtomView) -> Result<usize, FingerprintError> {
        let kind = label_kind(label).ok_or_else(|| FingerprintError::Head(label.to_string()))?;
        Ok(match kind {
            LabelKind::Lorentz => self.rep.dimension,
            LabelKind::Spinor => self.rep.spinor_dim(),
            LabelKind::Flavour => self.model.generations(),
            LabelKind::Adjoint | LabelKind::Fundamental => {
                let name = label_factor(label).unwrap_or_default();
                let factor = self
                    .model
                    .group()
                    .factor(&name)
                    .ok_or_else(|| FingerprintError::Head(label.to_string()))?;
                if kind == LabelKind::Adjoint {
                    factor.dim_adjoint()
                } else {
                    factor.n()
                }
            }
        })
    }

    /// The component dimension of a space.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fields::Space, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let fp = Fingerprinter::new(&model, PrimeField::standard(), 6)?;
    /// assert_eq!((fp.space_dim(&Space::Lorentz), fp.space_dim(&Space::Spinor)), (6, 8));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn space_dim(&self, space: &Space) -> usize {
        match space {
            Space::Lorentz => self.rep.dimension,
            Space::Spinor => self.rep.spinor_dim(),
            Space::Flavour { dim } => *dim,
            Space::Adjoint { dim, .. } | Space::Fundamental { dim, .. } => *dim,
        }
    }

    /// The component dimensions of the slots of a field.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?;
    /// assert_eq!(fp.slot_dims("Q")?, vec![4, 3, 2]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn slot_dims(&self, field: &str) -> Result<Vec<usize>, FingerprintError> {
        Ok(self
            .model
            .fields()
            .field(field)?
            .slots
            .iter()
            .map(|s| self.space_dim(&s.space))
            .collect())
    }

    fn flavour_slot(&self, field: &str) -> Result<bool, FingerprintError> {
        let info = self.model.fields().field(field)?;
        Ok(matches!(
            info.slots.last().map(|s| &s.space),
            Some(Space::Flavour { .. })
        ))
    }

    /// `n` random samples of a class: momenta with `sum p = 0`, polarisations
    /// uniform in `GF(p)` (flavour products `rest x phi` on legs with a flavour
    /// slot) and the per-sample flavour matrices (module documentation).
    ///
    /// # Examples
    ///
    /// See [`Samples`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?;
    /// let (a, b) = (fp.samples(&["H", "Hdag"], 5, 0)?, fp.samples(&["H", "Hdag"], 3, 0)?);
    /// // a shorter fingerprint is a prefix of a longer one
    /// assert_eq!(a.polarisations()[0].data()[..6], b.polarisations()[0].data()[..6]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn samples<S: AsRef<str>>(
        &self,
        class: &[S],
        n: usize,
        salt: u64,
    ) -> Result<Samples, FingerprintError> {
        let legs = standard_legs(self.model.fields(), class)?;
        let names: Vec<&str> = class.iter().map(|s| s.as_ref()).collect();
        let class_hash = name_hash(&names);
        let p = self.rep.field.p();
        let dim = self.rep.dimension;
        let nlegs = legs.len();
        let mut momenta: Vec<Vec<u64>> = vec![Vec::with_capacity(n * dim); nlegs];
        let mut pols: Vec<Vec<u64>> = Vec::with_capacity(nlegs);
        let mut shapes: Vec<Vec<usize>> = Vec::with_capacity(nlegs);
        let mut flav: Vec<Option<Vec<u64>>> = Vec::with_capacity(nlegs);
        for leg in &legs {
            let dims = self.slot_dims(&leg.field)?;
            let mut shape = vec![n];
            shape.extend(&dims);
            pols.push(Vec::with_capacity(shape.iter().product()));
            shapes.push(shape);
            flav.push(self.flavour_slot(&leg.field)?.then(Vec::new));
        }
        for j in 0..n {
            let mut stream = SampleStream::new(&[
                TAG_SAMPLE, self.seed, class_hash, salt, j as u64, p, dim as u64,
            ]);
            if nlegs > 0 {
                let mut total = vec![0u64; dim];
                for leg in momenta.iter_mut().take(nlegs - 1) {
                    for t in total.iter_mut() {
                        let v = uniform(&mut stream, p);
                        leg.push(v);
                        *t = (*t + v) % p;
                    }
                }
                momenta[nlegs - 1].extend(total.iter().map(|t| (p - t) % p));
            }
            for k in 0..nlegs {
                let per: usize = shapes[k][1..].iter().product();
                match &mut flav[k] {
                    None => {
                        for _ in 0..per {
                            pols[k].push(uniform(&mut stream, p));
                        }
                    }
                    Some(phi) => {
                        let nf = *shapes[k].last().expect("a flavour slot");
                        let rest: Vec<u64> =
                            (0..per / nf).map(|_| uniform(&mut stream, p)).collect();
                        let fl: Vec<u64> =
                            (0..nf).map(|_| stream.nonzero(&self.rep.field)).collect();
                        for r in &rest {
                            for c in &fl {
                                pols[k].push(r * c % p);
                            }
                        }
                        phi.extend(fl);
                    }
                }
            }
        }
        let has_flavour = flav.iter().any(Option::is_some);
        let nf = self.model.generations();
        Ok(Samples {
            momenta: legs
                .iter()
                .zip(momenta)
                .map(|(leg, data)| {
                    (
                        leg.momentum,
                        FieldArray::from_data(&[n, dim], data).expect("shape"),
                    )
                })
                .collect(),
            polarisations: shapes
                .iter()
                .zip(pols)
                .map(|(shape, data)| FieldArray::from_data(shape, data).expect("shape"))
                .collect(),
            parameters: self.sample_matrices_for(&names, salt, n),
            flavours: if has_flavour {
                flav.into_iter()
                    .map(|x| x.map(|d| FieldArray::from_data(&[n, nf], d).expect("shape")))
                    .collect()
            } else {
                Vec::new()
            },
            legs,
            n,
        })
    }

    fn sample_matrices_for(
        &self,
        class: &[&str],
        salt: u64,
        n: usize,
    ) -> BTreeMap<ValueKey, FieldArray> {
        let nf = self.model.generations();
        let p = self.rep.field.p();
        let class_hash = name_hash(class);
        self.sample_matrices
            .iter()
            .map(|key| {
                let mut data = Vec::with_capacity(n * nf * nf);
                for j in 0..n {
                    let mut stream = SampleStream::new(&[
                        TAG_MATRIX,
                        self.seed,
                        class_hash,
                        salt,
                        j as u64,
                        p,
                        name_hash(&[key.name()]),
                    ]);
                    for _ in 0..nf * nf {
                        data.push(uniform(&mut stream, p));
                    }
                }
                (
                    *key,
                    FieldArray::from_data(&[n, nf, nf], data).expect("shape"),
                )
            })
            .collect()
    }

    /// Samples from given field elements: `momenta[j][leg][mu]` (contravariant,
    /// conserved), `polarisations[leg]` of shape `[n, slot dims]`;
    /// `parameters`: per-sample flavour matrices (default: those of
    /// `samples(class, n, 0)`). Refuses wrong shapes and momenta that are not
    /// conserved.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::{FieldArray, PrimeField}, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?;
    /// let p = fp.field().p();
    /// let momenta = vec![vec![vec![1, 2, 3, 4], vec![p - 1, p - 2, p - 3, p - 4]]];
    /// let pols = vec![FieldArray::from_data(&[1, 2], vec![1, 0])?, FieldArray::from_data(&[1, 2], vec![0, 1])?];
    /// assert!(fp.explicit_samples(&["H", "Hdag"], &momenta, pols.clone(), None).is_ok());
    /// let bad = vec![vec![vec![1, 2, 3, 4], vec![1, 2, 3, 4]]];
    /// assert!(fp.explicit_samples(&["H", "Hdag"], &bad, pols, None).is_err());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn explicit_samples<S: AsRef<str>>(
        &self,
        class: &[S],
        momenta: &[Vec<Vec<u64>>],
        polarisations: Vec<FieldArray>,
        parameters: Option<BTreeMap<ValueKey, FieldArray>>,
    ) -> Result<Samples, FingerprintError> {
        let legs = standard_legs(self.model.fields(), class)?;
        let names: Vec<&str> = class.iter().map(|s| s.as_ref()).collect();
        let p = self.rep.field.p();
        let dim = self.rep.dimension;
        let n = momenta.len();
        let mut moms: Vec<Vec<u64>> = vec![Vec::with_capacity(n * dim); legs.len()];
        for sample in momenta {
            if sample.len() != legs.len() || sample.iter().any(|m| m.len() != dim) {
                return Err(FingerprintError::Shape(format!(
                    "momenta must have shape (n, {}, {dim})",
                    legs.len()
                )));
            }
            for mu in 0..dim {
                if sample.iter().fold(0, |acc, m| (acc + m[mu] % p) % p) != 0 {
                    return Err(FingerprintError::Shape("momenta are not conserved".into()));
                }
            }
            for (k, m) in sample.iter().enumerate() {
                moms[k].extend(m.iter().map(|x| x % p));
            }
        }
        if polarisations.len() != legs.len() {
            return Err(FingerprintError::Shape(format!(
                "{} polarisations for {} legs",
                polarisations.len(),
                legs.len()
            )));
        }
        for (leg, e) in legs.iter().zip(&polarisations) {
            let mut want = vec![n];
            want.extend(self.slot_dims(&leg.field)?);
            if e.shape() != want.as_slice() {
                return Err(FingerprintError::Shape(format!(
                    "polarisation of {} must have shape {want:?}, got {:?}",
                    leg.field,
                    e.shape()
                )));
            }
        }
        let polarisations = polarisations
            .into_iter()
            .map(|e| e.map(|x| x % p))
            .collect();
        Ok(Samples {
            momenta: legs
                .iter()
                .zip(moms)
                .map(|(leg, data)| {
                    (
                        leg.momentum,
                        FieldArray::from_data(&[n, dim], data).expect("shape"),
                    )
                })
                .collect(),
            polarisations,
            parameters: parameters.unwrap_or_else(|| self.sample_matrices_for(&names, 0, n)),
            flavours: Vec::new(),
            legs,
            n,
        })
    }

    // ------------------------------------------------------------------ evaluation

    /// Values `[n]` of an expression whose free labels are the labels of
    /// `samples.legs()`, contracted with the polarisations (a vertex function,
    /// momenta `p(k, mu)` and scalar products `sp`, `spbar`, `sphat` of the legs'
    /// momentum numbers).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter, functional::heads};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let fp = Fingerprinter::new(&model, PrimeField::standard(), 6)?;
    /// let s = fp.samples(&["B", "B"], 2, 0)?;
    /// let h = heads();
    /// // the free labels of the expression are those of the legs: here g(l1, l2) contracts the polarisations
    /// let legs = h.g.call((&s.legs()[0].labels[0], &s.legs()[1].labels[0]));
    /// // sp(1,1) = spbar(1,1) + sphat(1,1)
    /// let lhs = fp.evaluate(&(h.sp.call((1, 1)) * &legs), &s)?;
    /// let rhs = fp.evaluate(&((h.spbar.call((1, 1)) + h.sphat.call((1, 1))) * &legs), &s)?;
    /// assert_eq!(lhs, rhs);
    /// assert!(fp.evaluate(&h.sp.call((1, 1)), &s).is_err()); // the leg labels are not contracted
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn evaluate(&self, expr: &Atom, samples: &Samples) -> Result<Vec<u64>, FingerprintError> {
        let expanded = expr.expand();
        let mut networks = Vec::new();
        for term in terms(&expanded) {
            if let Some(c) = self.compile_term(term, samples.legs())? {
                networks.push(c);
            }
        }
        self.run_all(&networks, samples)
    }

    /// Fingerprint `[n]` of a local functional on the samples of one leg class.
    ///
    /// # Examples
    ///
    /// See [`Fingerprinter`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter, functional::LocalFunctional};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?;
    /// let w = LocalFunctional::from_oracle(model.fields(), "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)")?;
    /// // a class the functional does not have: zero
    /// assert_eq!(fp.functional(&w, &fp.samples(&["gh_W"], 2, 0)?)?, vec![0, 0]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn functional(
        &self,
        functional: &LocalFunctional,
        samples: &Samples,
    ) -> Result<Vec<u64>, FingerprintError> {
        self.functional_with_cache(functional, samples, OnMiss::Store)
    }

    pub(crate) fn functional_with_cache(
        &self,
        functional: &LocalFunctional,
        samples: &Samples,
        on_miss: OnMiss,
    ) -> Result<Vec<u64>, FingerprintError> {
        match self.compiled_class(functional, samples, on_miss)? {
            Some(compiled) => self.run_all(&compiled, samples),
            None => Ok(vec![0; samples.n]),
        }
    }

    /// The compiled networks of the piece of a functional in the class of the
    /// samples (`None`: no such piece). All the Symbolica work of a fingerprint.
    fn compiled_class(
        &self,
        functional: &LocalFunctional,
        samples: &Samples,
        on_miss: OnMiss,
    ) -> Result<Option<Arc<Vec<Compiled>>>, FingerprintError> {
        let class: Vec<String> = samples.legs.iter().map(|l| l.field.clone()).collect();
        // the symbolic part (restriction, canonical text, monomials), shared across fields and dimensions
        let Some(piece) = self.symbolic.piece(functional, &class)? else {
            return Ok(None);
        };
        Ok(Some(self.compiled(&piece, samples.legs(), on_miss)?))
    }

    /// Look up the compiled networks by canonical text and leg fields in this fingerprinter.
    fn compiled(
        &self,
        piece: &SymbolicPiece,
        legs: &[Leg],
        on_miss: OnMiss,
    ) -> Result<Arc<Vec<Compiled>>, FingerprintError> {
        let key = (
            piece.key.clone(),
            legs.iter().map(|l| l.field.clone()).collect::<Vec<_>>(),
        );
        if let Some(hit) = self.cache.lock().expect("cache").get(&key) {
            return Ok(hit.clone());
        }
        let mut out = Vec::new();
        for m in &piece.monomials {
            if let Some(c) = self.compile_monomial(m, legs)? {
                out.push(c);
            }
        }
        let out = Arc::new(out);
        if matches!(on_miss, OnMiss::Store) {
            self.cache.lock().expect("cache").insert(key, out.clone());
        }
        Ok(out)
    }

    /// Fingerprint matrix of `functionals` (columns) on the samples of the
    /// requested classes (rows). Every Symbolica operation (restriction,
    /// compilation) runs on the calling thread; the numeric contractions of the
    /// columns run in parallel (rayon), so the matrix works without a Symbolica
    /// licence too. Refuses ([`FingerprintError::NoEvidence`]) a class with no
    /// rows (`Fixed(0)`, a zero in a layout or a map) and a
    /// [`SamplesPerClass::PerClass`] map that omits a class of the matrix or
    /// names a class it does not have.
    ///
    /// # Examples
    ///
    /// See [`FingerprintMatrix`].
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::{Fingerprinter, MatrixRequest, SamplesPerClass}, functional::LocalFunctional};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?;
    /// let w = LocalFunctional::from_oracle(model.fields(), "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)")?;
    /// let request = MatrixRequest { samples_per_class: SamplesPerClass::Fixed(1), ..Default::default() };
    /// let m = fp.matrix(&[w.clone()], &request)?;
    /// // the same rows again from the layout
    /// let again = fp.matrix(&[w], &MatrixRequest { layout: Some(m.layout().to_vec()), ..Default::default() })?;
    /// assert_eq!(m, again);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn matrix(
        &self,
        functionals: &[LocalFunctional],
        request: &MatrixRequest,
    ) -> Result<FingerprintMatrix, FingerprintError> {
        let fields = self.model.fields();
        let pieces: Vec<BTreeMap<Vec<String>, LocalFunctional>> = functionals
            .iter()
            .map(LocalFunctional::by_class)
            .collect::<Result<_, _>>()?;
        let layout: Vec<(Vec<String>, usize)> = match &request.layout {
            Some(layout) => layout.clone(),
            None => {
                let classes = match &request.classes {
                    Some(c) => c.clone(),
                    None => {
                        let mut found: Vec<Vec<String>> = Vec::new();
                        for f in functionals {
                            for c in f.leg_classes(fields)? {
                                if !found.contains(&c) {
                                    found.push(c);
                                }
                            }
                        }
                        found.sort_by_key(|c| {
                            c.iter()
                                .map(|x| fields.order(x).unwrap_or(usize::MAX))
                                .collect::<Vec<_>>()
                        });
                        found
                    }
                };
                if let SamplesPerClass::PerClass(map) = &request.samples_per_class
                    && let Some(extra) = map.keys().find(|c| !classes.contains(c))
                {
                    return Err(FingerprintError::NoEvidence(format!(
                        "the per-class sample map names the class {extra:?}, which the matrix does not have"
                    )));
                }
                classes
                    .into_iter()
                    .map(|c| {
                        let mut key = c.clone();
                        key.sort();
                        let n = match &request.samples_per_class {
                            SamplesPerClass::Automatic => {
                                pieces.iter().filter(|p| p.contains_key(&key)).count() + 2
                            }
                            SamplesPerClass::Fixed(n) => *n,
                            SamplesPerClass::PerClass(map) => *map.get(&c).ok_or_else(|| {
                                FingerprintError::NoEvidence(format!(
                                    "the per-class sample map names no number for the class {c:?}"
                                ))
                            })?,
                        };
                        Ok((c, n))
                    })
                    .collect::<Result<_, FingerprintError>>()?
            }
        };
        if let Some((class, _)) = layout.iter().find(|(_, n)| *n == 0) {
            return Err(FingerprintError::NoEvidence(format!(
                "the class {class:?} would have no rows"
            )));
        }
        let columns = functionals.len();
        let mut values = Vec::with_capacity(layout.iter().map(|(_, n)| n).sum::<usize>() * columns);
        for (class, n) in &layout {
            let samples = self.samples(class, *n, request.salt)?;
            let mut key = class.clone();
            key.sort();
            // every Symbolica operation (restriction to the class, canonical text, compilation)
            // on the calling thread: without a licence Symbolica runs on one thread only and
            // aborts the process when a second one calls it
            let compiled: Vec<Option<Arc<Vec<Compiled>>>> = pieces
                .iter()
                .map(|p| match p.get(&key) {
                    Some(piece) => self.compiled_class(piece, &samples, OnMiss::Store),
                    None => Ok(None),
                })
                .collect::<Result<_, _>>()?;
            // the numeric contractions in parallel (no Symbolica call)
            let cols: Vec<Vec<u64>> = compiled
                .par_iter()
                .map(|c| match c {
                    Some(c) => self.run_all(c, &samples),
                    None => Ok(vec![0; *n]),
                })
                .collect::<Result<_, _>>()?;
            for r in 0..*n {
                for col in &cols {
                    values.push(col[r]);
                }
            }
        }
        Ok(FingerprintMatrix {
            field: self.rep.field.clone(),
            layout,
            columns,
            values,
        })
    }

    /// True if every vertex function of the functional vanishes on
    /// `samples_per_class` samples of each of its classes (zero up to
    /// integration by parts and every identity of the explicit algebra; false
    /// zero at most `(deg/p)^n` in the sample data, `deg/p` in the parameter
    /// values of this fingerprinter: module documentation). Refuses
    /// `samples_per_class == 0` ([`FingerprintError::NoEvidence`]).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter, functional::{Density, LocalFunctional, Occurrence}};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let f = model.fields();
    /// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?;
    /// let w = Density::monomial(f, Atom::num(1), vec![Occurrence::new("gh_B", vec![])])?;
    /// let mu = feynkit_renorm::functional::fresh(&feynkit_renorm::fields::Space::Lorentz);
    /// let ww = w.product(f, &w.total_derivative(f, &mu)?)?;
    /// // d_mu (omega d_mu omega)... a total derivative vanishes, its integrand does not
    /// let total = LocalFunctional::integrate(ww.total_derivative(f, &mu)?)?;
    /// assert!(fp.vanishes(&total, 2, 0)?);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn vanishes(
        &self,
        functional: &LocalFunctional,
        samples_per_class: usize,
        salt: u64,
    ) -> Result<bool, FingerprintError> {
        // A symbolic model's zero test on a producing field is refused
        crate::exact::ZeroFields::check_field(self.field(), self.model.name(), self.model.is_symbolic())?;
        if samples_per_class == 0 {
            return Err(FingerprintError::NoEvidence(
                "a zero test on 0 samples per class".into(),
            ));
        }
        for class in functional.leg_classes(self.model.fields())? {
            let samples = self.samples(&class, samples_per_class, salt)?;
            if self
                .functional(functional, &samples)?
                .iter()
                .any(|&x| x != 0)
            {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// `a == b` as functionals ([`Fingerprinter::vanishes`] of the difference,
    /// salt 0; refuses `samples_per_class == 0`).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter, functional::LocalFunctional};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?;
    /// let w = LocalFunctional::from_oracle(model.fields(), "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)")?;
    /// assert!(fp.equal(&w, &w, 2)?);
    /// assert!(!fp.equal(&w, &LocalFunctional::default(), 2)?);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn equal(
        &self,
        a: &LocalFunctional,
        b: &LocalFunctional,
        samples_per_class: usize,
    ) -> Result<bool, FingerprintError> {
        let difference = LocalFunctional::integrate(a.density() - b.density())?;
        self.vanishes(&difference, samples_per_class, 0)
    }

    // ------------------------------------------------------------------ compilation

    /// The raw operands of the coefficient factors of a term: numbers and
    /// scalars into `coefficient`, tensors into operands with their label atoms.
    fn coefficient_operands(
        &self,
        factors_: &[AtomView],
        coefficient: &mut u64,
        raw: &mut Vec<Raw>,
    ) -> Result<(), FingerprintError> {
        let f = &self.rep.field;
        for fa in factors_ {
            let (base, reps): (AtomView, i64) = match fa {
                AtomView::Pow(pow) => {
                    let (base, exp) = pow.get_base_exp();
                    let n = small_integer(exp)
                        .ok_or_else(|| FingerprintError::Head(format!("non-numeric power {fa}")))?;
                    (base, n)
                }
                other => (*other, 1),
            };
            match base {
                AtomView::Num(_) => {
                    let v = self.rep.number(base)?;
                    *coefficient = f.mul(*coefficient, power(f, v, reps)?);
                }
                AtomView::Var(var) => {
                    let v = self.scalar(var.get_symbol(), false, base)?;
                    *coefficient = f.mul(*coefficient, power(f, v, reps)?);
                }
                AtomView::Fun(fun) if is_conj(fun.get_symbol()) => {
                    let inner = fun
                        .iter()
                        .next()
                        .ok_or_else(|| FingerprintError::Head(base.to_string()))?;
                    match inner {
                        AtomView::Var(var) => {
                            let v = self.scalar(var.get_symbol(), true, base)?;
                            *coefficient = f.mul(*coefficient, power(f, v, reps)?);
                        }
                        AtomView::Fun(m) => {
                            lorentz_head_allowed(m.get_symbol(), inner)?;
                            let key = ValueKey {
                                symbol: m.get_symbol(),
                                conjugate: true,
                            };
                            let labels: Vec<Atom> = m.iter().map(|a| a.to_owned()).collect();
                            if reps < 1 {
                                return Err(FingerprintError::Head(format!(
                                    "power of a tensor {fa}"
                                )));
                            }
                            for _ in 0..reps {
                                raw.push(Raw {
                                    source: self.matrix_source(key, base)?,
                                    labels: labels.clone(),
                                    head: None,
                                });
                            }
                        }
                        _ => return Err(FingerprintError::Head(base.to_string())),
                    }
                }
                AtomView::Fun(fun) => {
                    if reps < 1 {
                        return Err(FingerprintError::Head(format!("power of a tensor {fa}")));
                    }
                    let (source, labels) = self.head(fun.get_symbol(), base)?;
                    for _ in 0..reps {
                        raw.push(Raw {
                            source: source.clone(),
                            labels: labels.clone(),
                            head: Some(fun.get_symbol()),
                        });
                    }
                }
                _ => return Err(FingerprintError::Head(format!("{fa} (expand first)"))),
            }
        }
        Ok(())
    }

    fn scalar(
        &self,
        symbol: Symbol,
        conjugate: bool,
        view: AtomView,
    ) -> Result<u64, FingerprintError> {
        // a declared exact constant is an independent transcendental: never a number
        // (feynkit_renorm::constants; its channel is split off before an evaluation)
        if let Some(d) = crate::constants::of_store_symbol(symbol) {
            return Err(FingerprintError::NoValue(format!(
                "{view}: the declared constant {} ({}) is never given a number; its channel is split off first",
                d.name, d.kind
            )));
        }
        if let Some(v) = self.scalars.get(&ValueKey { symbol, conjugate }) {
            return Ok(*v);
        }
        if !conjugate && let Some(v) = self.constants.get(&symbol) {
            return Ok(*v);
        }
        Err(FingerprintError::NoValue(view.to_string()))
    }

    fn matrix_source(&self, key: ValueKey, view: AtomView) -> Result<Source, FingerprintError> {
        if let Some(m) = self.fixed_matrices.get(&key) {
            return Ok(Source::Constant(m.clone()));
        }
        if self.sample_matrices.contains(&key) {
            return Ok(Source::Matrix(key));
        }
        Err(FingerprintError::NoValue(view.to_string()))
    }

    /// The operand of one tensor head and its label atoms.
    fn head(
        &self,
        symbol: Symbol,
        view: AtomView,
    ) -> Result<(Source, Vec<Atom>), FingerprintError> {
        let h = heads();
        let AtomView::Fun(fun) = view else {
            unreachable!("a function")
        };
        lorentz_head_allowed(symbol, view)?;
        let args: Vec<AtomView> = fun.iter().collect();
        let labels = || args.iter().map(|a| a.to_owned()).collect::<Vec<_>>();
        let rep = &self.rep;
        let constant = |a: FieldArray| Source::Constant(Arc::new(a));
        if symbol == h.p {
            let k = args
                .first()
                .and_then(|a| small_integer(*a))
                .and_then(|k| usize::try_from(k).ok())
                .ok_or_else(|| FingerprintError::Head(view.to_string()))?;
            return Ok((
                Source::Momentum(k),
                args[1..].iter().map(|a| a.to_owned()).collect(),
            ));
        }
        if symbol == h.sp || symbol == h.spbar || symbol == h.sphat {
            let ks: Vec<usize> = args
                .iter()
                .map(|a| small_integer(*a).and_then(|k| usize::try_from(k).ok()))
                .collect::<Option<_>>()
                .filter(|v: &Vec<usize>| v.len() == 2)
                .ok_or_else(|| FingerprintError::Head(view.to_string()))?;
            let kind = if symbol == h.sp {
                Metric::Full
            } else if symbol == h.spbar {
                Metric::Bar
            } else {
                Metric::Hat
            };
            return Ok((Source::ScalarProduct(kind, ks[0], ks[1]), Vec::new()));
        }
        if self.model.is_matrix(symbol.get_stripped_name())
            && (symbol.get_namespace() == crate::functional::COMPLEX_PARAMETER_NAMESPACE
                || symbol.get_namespace() == crate::functional::PARAMETER_NAMESPACE)
        {
            let key = ValueKey {
                symbol,
                conjugate: false,
            };
            return Ok((self.matrix_source(key, view)?, labels()));
        }
        let source = if symbol == h.g {
            constant(rep.metric_tensor(Metric::Full))
        } else if symbol == h.gbar {
            constant(rep.metric_tensor(Metric::Bar))
        } else if symbol == h.ghat {
            constant(rep.metric_tensor(Metric::Hat))
        } else if symbol == h.eps {
            Source::Constant(rep.eps.clone())
        } else if symbol == h.gamma {
            Source::Constant(rep.gamma.clone())
        } else if symbol == h.gammabar || symbol == h.gammahat {
            let mask = if symbol == h.gammabar {
                rep.bar()
            } else {
                rep.hat()
            };
            let g = &rep.gamma;
            constant(FieldArray::from_fn(g.shape(), |x| g.get(x) * mask[x[0]]))
        } else if symbol == h.gamma5 {
            Source::Constant(rep.gamma5.clone())
        } else if symbol == h.pl {
            Source::Constant(rep.projectors.0.clone())
        } else if symbol == h.pr {
            Source::Constant(rep.projectors.1.clone())
        } else if symbol == h.delta {
            let first = *args
                .first()
                .ok_or_else(|| FingerprintError::Head(view.to_string()))?;
            if label_kind(first) == Some(LabelKind::Lorentz) {
                // the identity map delta^mu_nu: g^{mu nu} in the all-upper convention (covariant;
                // the oracle's unit matrix on contravariant components is not)
                constant(rep.metric_tensor(Metric::Full))
            } else {
                let n = self.label_dim(first)?;
                constant(FieldArray::from_fn(&[n, n], |x| u64::from(x[0] == x[1])))
            }
        } else if symbol == h.t || symbol == h.f || symbol == h.dsym || symbol == h.epsf {
            let factor = args
                .first()
                .and_then(|a| label_factor(*a))
                .ok_or_else(|| FingerprintError::Head(view.to_string()))?;
            Source::Constant(
                self.groups
                    .table(symbol, &factor)
                    .ok_or_else(|| FingerprintError::Head(view.to_string()))?,
            )
        } else {
            return Err(FingerprintError::Head(view.to_string()));
        };
        Ok((source, labels()))
    }

    /// One term of an expression with free leg labels.
    fn compile_term(
        &self,
        term: AtomView,
        legs: &[Leg],
    ) -> Result<Option<Compiled>, FingerprintError> {
        let mut coefficient = 1;
        let mut raw = Vec::new();
        self.coefficient_operands(&factors(term), &mut coefficient, &mut raw)?;
        if coefficient == 0 {
            return Ok(None);
        }
        for (j, leg) in legs.iter().enumerate() {
            raw.push(Raw {
                source: Source::Polarisation(j),
                labels: leg.labels.clone(),
                head: None,
            });
        }
        let network = self.network(raw, &mut coefficient, term)?;
        Ok(Some(Compiled {
            coefficient,
            network,
            assignments: vec![(1, Vec::new())],
        }))
    }

    /// One monomial of a functional on the legs of a class: the network with
    /// the polarisations on the occurrences, and the signed assignments of the
    /// occurrences to the legs.
    fn compile_monomial(
        &self,
        m: &Monomial,
        legs: &[Leg],
    ) -> Result<Option<Compiled>, FingerprintError> {
        let f = &self.rep.field;
        let mut coefficient = 1;
        let mut raw = Vec::new();
        let coefficient_atom = m.coefficient.expand();
        let coefficient_terms = terms(&coefficient_atom);
        if coefficient_terms.len() != 1 {
            return Err(FingerprintError::Head(format!(
                "a coefficient that is not a product: {}",
                m.coefficient
            )));
        }
        self.coefficient_operands(&factors(coefficient_terms[0]), &mut coefficient, &mut raw)?;
        if coefficient == 0 {
            return Ok(None);
        }
        let mut derivatives = 0u64;
        for (i, o) in m.occurrences.iter().enumerate() {
            raw.push(Raw {
                source: Source::Polarisation(i),
                labels: o.slots.clone(),
                head: None,
            });
            for mu in &o.derivatives {
                raw.push(Raw {
                    source: Source::OccurrenceMomentum(i),
                    labels: vec![mu.clone()],
                    head: None,
                });
                derivatives += 1;
            }
        }
        // -i per derivative
        coefficient = f.mul(coefficient, f.pow(f.neg(self.rep.i), derivatives));
        let network = self.network(raw, &mut coefficient, coefficient_terms[0])?;
        let fields = self.model.fields();
        let mut signed = Vec::new();
        for assign in assignments(&m.occurrences, legs) {
            let mut odd = Vec::new();
            for (i, o) in m.occurrences.iter().enumerate() {
                if fields.field(&o.field)?.odd {
                    odd.push(assign[i]);
                }
            }
            let sign = if perm_odd(&odd) { -1 } else { 1 };
            signed.push((sign, assign));
        }
        Ok(Some(Compiled {
            coefficient,
            network,
            assignments: signed,
        }))
    }

    /// Builds the network of raw operands: label identification by full
    /// metrics (Lorentz) and Kronecker deltas (other spaces), closed spinor
    /// cycles, constant folding, plan.
    fn network(
        &self,
        raw: Vec<Raw>,
        coefficient: &mut u64,
        term: AtomView,
    ) -> Result<Network, FingerprintError> {
        let f = &self.rep.field;
        let h = heads();
        let mut ids: HashMap<Atom, usize> = HashMap::new();
        let mut label_atoms: Vec<Atom> = Vec::new();
        let mut ops: Vec<(Source, Vec<usize>, Option<Symbol>)> = Vec::with_capacity(raw.len());
        for r in raw {
            let mut v = Vec::with_capacity(r.labels.len());
            for l in r.labels {
                let id = match ids.get(&l) {
                    Some(&id) => id,
                    None => {
                        ids.insert(l.clone(), label_atoms.len());
                        label_atoms.push(l);
                        label_atoms.len() - 1
                    }
                };
                v.push(id);
            }
            ops.push((r.source, v, r.head));
        }
        let mut counts = vec![0usize; label_atoms.len()];
        for (_, v, _) in &ops {
            for &id in v {
                counts[id] += 1;
            }
        }
        if let Some(id) = counts.iter().position(|&c| c != 2) {
            return Err(FingerprintError::LabelCount {
                label: label_atoms[id].to_string(),
                count: counts[id],
                term: term.to_string(),
            });
        }
        let kinds: Vec<LabelKind> = label_atoms
            .iter()
            .map(|l| label_kind(l.as_view()).ok_or_else(|| FingerprintError::Head(l.to_string())))
            .collect::<Result<_, _>>()?;
        let dims: Vec<usize> = label_atoms
            .iter()
            .map(|l| self.label_dim(l.as_view()))
            .collect::<Result<_, _>>()?;
        let mut parent: Vec<usize> = (0..label_atoms.len()).collect();
        let mut keep = vec![true; ops.len()];
        for (k, (_, v, head)) in ops.iter().enumerate() {
            let Some(symbol) = head else { continue };
            if *symbol == h.delta
                && v.len() == 2
                && v[0] == v[1]
                && kinds[v[0]] == LabelKind::Flavour
            {
                // delta(flav(a), flav(a)): N_g, never the sampling size
                self.model.refuse_flavour_trace(
                    "fingerprint (closed flavour delta)",
                    format!("delta({0},{0})", label_atoms[v[0]]),
                )?;
            }
            if v.len() != 2 || v[0] == v[1] {
                continue;
            }
            // g (Lorentz) and delta (any space; a Lorentz delta is the covariant identity map)
            let absorbable =
                (*symbol == h.g && kinds[v[0]] == LabelKind::Lorentz) || *symbol == h.delta;
            if !absorbable {
                continue;
            }
            let (a, b) = (root(&mut parent, v[0]), root(&mut parent, v[1]));
            if a == b && kinds[v[0]] == LabelKind::Flavour {
                // a closed flavour cycle without a matrix: N_g, never the sampling size
                self.model.refuse_flavour_trace(
                    "fingerprint (closed chain of flavour deltas)",
                    format!("the trace of the identity through {}", label_atoms[v[0]]),
                )?;
            }
            if a == b {
                // a closed chain of identifications: the trace of the identity of the space
                // (a Lorentz one with its metric weights: sum_mu g_mumu g^mumu = D; a spinor one
                // is a closed spinor cycle and gets the trace norm 2^-k like every other one:
                // tr 1 = 4 in every D, not the matrix dimension 4 * 2^k)
                let trace = (dims[v[0]] as u64) % f.p();
                let trace = if kinds[v[0]] == LabelKind::Spinor {
                    f.mul(trace, self.rep.trace_norm())
                } else {
                    trace
                };
                *coefficient = f.mul(*coefficient, trace);
            } else {
                parent[a] = b;
            }
            keep[k] = false;
        }
        let mut operands: Vec<Operand> = Vec::new();
        for (k, (source, v, _)) in ops.into_iter().enumerate() {
            if keep[k] {
                let labels = v.iter().map(|&id| root(&mut parent, id)).collect();
                operands.push(Operand { source, labels });
            }
        }
        // closed spinor cycles: components of spinor labels through the heads that touch no polarisation
        let mut sp_parent: Vec<usize> = (0..label_atoms.len()).collect();
        for op in &operands {
            if matches!(op.source, Source::Polarisation(_)) {
                continue;
            }
            let spin: Vec<usize> = op
                .labels
                .iter()
                .copied()
                .filter(|&l| kinds[l] == LabelKind::Spinor)
                .collect();
            for w in spin.windows(2) {
                let (a, b) = (root(&mut sp_parent, w[0]), root(&mut sp_parent, w[1]));
                sp_parent[a] = b;
            }
        }
        let mut all_roots: Vec<usize> = Vec::new();
        let mut open_roots: Vec<usize> = Vec::new();
        for op in &operands {
            for &l in &op.labels {
                if kinds[l] != LabelKind::Spinor {
                    continue;
                }
                let r = root(&mut sp_parent, l);
                if !all_roots.contains(&r) {
                    all_roots.push(r);
                }
                if matches!(op.source, Source::Polarisation(_)) && !open_roots.contains(&r) {
                    open_roots.push(r);
                }
            }
        }
        let closed = all_roots.iter().filter(|r| !open_roots.contains(r)).count();
        *coefficient = f.mul(*coefficient, f.pow(self.rep.trace_norm(), closed as u64));
        let lorentz: Vec<bool> = kinds.iter().map(|k| *k == LabelKind::Lorentz).collect();
        Network::plan(operands, dims, lorentz, &self.rep)
    }

    /// Runs compiled networks on samples and sums them.
    fn run_all(
        &self,
        compiled: &[Compiled],
        samples: &Samples,
    ) -> Result<Vec<u64>, FingerprintError> {
        let f = &self.rep.field;
        let mut total = vec![0u64; samples.n];
        for c in compiled {
            let mut sum = vec![0u64; samples.n];
            for (sign, assign) in &c.assignments {
                let v = c.network.run(samples, assign, &self.rep)?;
                for (s, x) in sum.iter_mut().zip(v) {
                    *s = if *sign < 0 {
                        f.sub(*s, x)
                    } else {
                        f.add(*s, x)
                    };
                }
            }
            for (t, s) in total.iter_mut().zip(sum) {
                *t = f.add(*t, f.mul(c.coefficient, s));
            }
        }
        Ok(total)
    }
}

fn is_conj(symbol: Symbol) -> bool {
    symbol == Symbol::CONJ
}

fn power(f: &PrimeField, v: u64, n: i64) -> Result<u64, FingerprintError> {
    let x = f.pow(v, n.unsigned_abs());
    if n < 0 { Ok(f.inv(x)?) } else { Ok(x) }
}

/// The certified zero test of a local functional (zero up to integration by
/// parts), class by class: fingerprinted exactly in every explicit dimension
/// of `dimensions` (`d = D`, cheapest first). A non-zero value certifies that
/// the functional is not zero; vanishing on all samples in every dimension
/// gives `true`: an identity in the random data up to the false-zero bounds
/// of the module documentation (`(deg/p)^n` in the sample data, `deg/p` in the
/// parameter values, which are drawn once per dimension here), for the
/// dependence on `d` that the dimensions resolve. Refuses an empty list of
/// dimensions and `samples_per_class == 0` ([`FingerprintError::NoEvidence`]),
/// also for the zero functional. (The Python oracle tries its symbolic simplifier first; its zeros
/// are proofs there. The explicit route alone is used here: the symbolic BMHV
/// rules are Idenso's in Rust.)
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{exact::PrimeField, fingerprint::{DEFAULT_DIMENSIONS, is_zero}, functional::LocalFunctional};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let w = LocalFunctional::from_oracle(model.fields(), "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)")?;
/// assert!(!is_zero(&model, &w, PrimeField::standard(), &DEFAULT_DIMENSIONS, 2)?);
/// assert!(is_zero(&model, &LocalFunctional::default(), PrimeField::standard(), &DEFAULT_DIMENSIONS, 2)?);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn is_zero(
    model: &Model,
    functional: &LocalFunctional,
    field: PrimeField,
    dimensions: &[usize],
    samples_per_class: usize,
) -> Result<bool, FingerprintError> {
    // A symbolic model's zero test on a producing field is refused before any short cut
    crate::exact::ZeroFields::check_field(&field, model.name(), model.is_symbolic())?;
    if dimensions.is_empty() || samples_per_class == 0 {
        return Err(FingerprintError::NoEvidence(format!(
            "a zero test in the dimensions {dimensions:?} on {samples_per_class} samples per class"
        )));
    }
    if functional.is_zero() {
        return Ok(true);
    }
    let mut dims = dimensions.to_vec();
    dims.sort_unstable();
    for d in dims {
        let fp = Fingerprinter::new(model, field.clone(), d)?;
        if !fp.vanishes(functional, samples_per_class, 0)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// A Lorentz label only on the heads of the one list
/// ([`crate::functional::lorentz_heads`]): the heads rule 1 counts
/// ([`crate::orders::TermBound::of_atom`]). Any other head that carries one is
/// refused by name, never evaluated as an object the count does not see.
fn lorentz_head_allowed(symbol: Symbol, view: AtomView) -> Result<(), FingerprintError> {
    let AtomView::Fun(fun) = view else {
        return Ok(());
    };
    if crate::functional::lorentz_count(symbol).is_none()
        && fun.iter().any(crate::functional::carries_lorentz_label)
    {
        return Err(FingerprintError::Head(format!(
            "{view}: the head {} carries a Lorentz label and is not one of the heads rule 1 counts (functional::lorentz_heads): refused",
            symbol.get_stripped_name()
        )));
    }
    Ok(())
}

// ------------------------------------------------------------------------------------------ networks

fn root(parent: &mut [usize], mut x: usize) -> usize {
    while parent[x] != x {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    x
}

/// A raw operand of a term: its data source, its label atoms and the head it
/// came from (for the absorption of `g` and `delta`).
#[derive(Clone, Debug)]
struct Raw {
    source: Source,
    labels: Vec<Atom>,
    head: Option<Symbol>,
}

/// Where the data of an operand come from.
#[derive(Clone, Debug)]
enum Source {
    /// An explicit constant tensor.
    Constant(Arc<FieldArray>),
    /// The polarisation of leg `j` (expression route) or of the leg assigned to
    /// occurrence `j` (monomial route).
    Polarisation(usize),
    /// The momentum of momentum number `k`.
    Momentum(usize),
    /// The momentum of the leg assigned to occurrence `i`.
    OccurrenceMomentum(usize),
    /// A scalar product of two momentum numbers.
    ScalarProduct(Metric, usize, usize),
    /// A per-sample flavour matrix.
    Matrix(ValueKey),
    /// The result of a step of the plan.
    Intermediate,
}

#[derive(Clone, Debug)]
struct Operand {
    source: Source,
    labels: Vec<usize>,
}

/// A dense tensor, optionally with a leading sample axis (`batched`).
#[derive(Clone, Debug)]
struct Dense<'a> {
    batched: bool,
    shape: Cow<'a, [usize]>,
    data: Cow<'a, [u64]>,
}

impl Dense<'_> {
    fn borrowed(&self) -> Dense<'_> {
        Dense {
            batched: self.batched,
            shape: Cow::Borrowed(&self.shape),
            data: Cow::Borrowed(&self.data),
        }
    }
}

/// One step of a plan: contract the slots `a` and `b` into the slot `target`.
#[derive(Clone, Debug)]
struct Step {
    a: usize,
    b: usize,
    target: usize,
    summed: Vec<usize>,
}

/// A compiled tensor network: the slots (the initial operands, then the
/// results of the steps), the constant data known at compile time (constant
/// sub-networks are folded), the steps of the per-sample part.
#[derive(Clone, Debug)]
struct Network {
    operands: Vec<Operand>,
    constants: Vec<Option<Dense<'static>>>,
    steps: Vec<Step>,
    dims: Vec<usize>,
    lorentz: Vec<bool>,
    /// The slots left at the end (disconnected scalar parts, multiplied).
    finals: Vec<usize>,
    /// The product of the constant parts that were contracted completely.
    constant_factor: u64,
}

/// A compiled monomial or term: its coefficient, its network and the signed
/// assignments of its occurrences to the legs (`(1, [])` for an expression).
#[derive(Clone, Debug)]
struct Compiled {
    coefficient: u64,
    network: Network,
    assignments: Vec<(i64, Vec<usize>)>,
}

/// The largest constant intermediate folded at compile time (entries).
const FOLD_LIMIT: usize = 1 << 16;

impl Network {
    fn plan(
        operands: Vec<Operand>,
        dims: Vec<usize>,
        lorentz: Vec<bool>,
        rep: &Representation,
    ) -> Result<Network, FingerprintError> {
        let f = &rep.field;
        let metric = &rep.metric;
        let constants: Vec<Option<Dense<'static>>> = operands
            .iter()
            .map(|op| match &op.source {
                Source::Constant(a) => Some(Dense {
                    batched: false,
                    shape: Cow::Owned(a.shape().to_vec()),
                    data: Cow::Owned(a.data().to_vec()),
                }),
                _ => None,
            })
            .collect();
        let mut net = Network {
            operands,
            constants,
            steps: Vec::new(),
            dims,
            lorentz,
            finals: Vec::new(),
            constant_factor: 1,
        };
        // a label twice on one operand: the trace (constants only)
        for k in 0..net.operands.len() {
            let labels = net.operands[k].labels.clone();
            let repeated = (0..labels.len()).any(|i| labels[i + 1..].contains(&labels[i]));
            if !repeated {
                continue;
            }
            let Some(c) = &net.constants[k] else {
                return Err(FingerprintError::Shape(
                    "a label twice on one per-sample operand".into(),
                ));
            };
            let (t, ls) = trace(f, c, &labels, &net.lorentz, metric);
            net.constants[k] = Some(t);
            net.operands[k].labels = ls;
        }
        let size_of = |labels: &[usize], dims: &[usize]| -> usize {
            labels.iter().map(|&l| dims[l]).product()
        };
        let mut live: Vec<usize> = (0..net.operands.len()).collect();
        loop {
            let mut best: Option<((u8, usize), usize, usize)> = None;
            for x in 0..live.len() {
                for y in x + 1..live.len() {
                    let (a, b) = (live[x], live[y]);
                    let la = &net.operands[a].labels;
                    let lb = &net.operands[b].labels;
                    if !la.iter().any(|l| lb.contains(l)) {
                        continue;
                    }
                    let out: Vec<usize> = la
                        .iter()
                        .chain(lb)
                        .copied()
                        .filter(|l| !(la.contains(l) && lb.contains(l)))
                        .collect();
                    let size = size_of(&out, &net.dims);
                    let both_constant = net.constants[a].is_some() && net.constants[b].is_some();
                    let grows = size > size_of(la, &net.dims).max(size_of(lb, &net.dims));
                    let stage = if both_constant && size <= FOLD_LIMIT && !grows {
                        0
                    } else {
                        1
                    };
                    let key = (stage, size);
                    if best.is_none_or(|(k, _, _)| key < k) {
                        best = Some((key, a, b));
                    }
                }
            }
            let Some((_, a, b)) = best else { break };
            let la = net.operands[a].labels.clone();
            let lb = net.operands[b].labels.clone();
            let summed: Vec<usize> = la.iter().copied().filter(|l| lb.contains(l)).collect();
            let out: Vec<usize> = la
                .iter()
                .chain(&lb)
                .copied()
                .filter(|l| !summed.contains(l))
                .collect();
            let target = net.operands.len();
            net.operands.push(Operand {
                source: Source::Intermediate,
                labels: out,
            });
            let folded = match (&net.constants[a], &net.constants[b]) {
                (Some(x), Some(y))
                    if size_of(&net.operands[target].labels, &net.dims) <= FOLD_LIMIT =>
                {
                    let r = contract(f, x, &la, y, &lb, &summed, &net.dims, &net.lorentz, metric);
                    Some(Dense {
                        batched: false,
                        shape: Cow::Owned(r.shape.into_owned()),
                        data: Cow::Owned(r.data.into_owned()),
                    })
                }
                _ => None,
            };
            if folded.is_none() {
                net.steps.push(Step {
                    a,
                    b,
                    target,
                    summed,
                });
            }
            net.constants.push(folded);
            live.retain(|&s| s != a && s != b);
            live.push(target);
        }
        for s in live {
            if !net.operands[s].labels.is_empty() {
                return Err(FingerprintError::Shape(
                    "open labels left in a network".into(),
                ));
            }
            match &net.constants[s] {
                Some(c) => net.constant_factor = f.mul(net.constant_factor, c.data[0]),
                None => net.finals.push(s),
            }
        }
        Ok(net)
    }

    /// The values `[n]` with the legs of `assign` (occurrence -> leg; empty:
    /// the identity, for the expression route). Refuses samples that do not
    /// carry a momentum or a flavour matrix the network needs.
    fn run(
        &self,
        samples: &Samples,
        assign: &[usize],
        rep: &Representation,
    ) -> Result<Vec<u64>, FingerprintError> {
        let f = &rep.field;
        let n = samples.n;
        if self.constant_factor == 0 {
            return Ok(vec![0; n]);
        }
        let missing =
            |what: String| FingerprintError::Shape(format!("the samples carry no {what}"));
        let leg = |i: usize| if assign.is_empty() { i } else { assign[i] };
        let mut slots: Vec<Option<Dense<'_>>> = Vec::with_capacity(self.operands.len());
        for (k, op) in self.operands.iter().enumerate() {
            let data = match (&self.constants[k], &op.source) {
                (Some(c), _) => Some(c.borrowed()),
                (None, Source::Polarisation(i)) => {
                    let pol = samples
                        .polarisations
                        .get(leg(*i))
                        .ok_or_else(|| missing(format!("polarisation of leg {}", leg(*i))))?;
                    Some(batched(pol))
                }
                (None, Source::Momentum(m)) => Some(batched(
                    samples
                        .momenta
                        .get(m)
                        .ok_or_else(|| missing(format!("momentum {m}")))?,
                )),
                (None, Source::OccurrenceMomentum(i)) => {
                    let m = samples.legs[leg(*i)].momentum;
                    Some(batched(
                        samples
                            .momenta
                            .get(&m)
                            .ok_or_else(|| missing(format!("momentum {m}")))?,
                    ))
                }
                (None, Source::Matrix(key)) => {
                    Some(batched(samples.parameters.get(key).ok_or_else(|| {
                        missing(format!("values of the flavour matrix {}", key.name()))
                    })?))
                }
                (None, Source::ScalarProduct(kind, a, b)) => {
                    let pa = samples
                        .momenta
                        .get(a)
                        .ok_or_else(|| missing(format!("momentum {a}")))?;
                    let pb = samples
                        .momenta
                        .get(b)
                        .ok_or_else(|| missing(format!("momentum {b}")))?;
                    Some(scalar_products(rep, *kind, pa, pb, n))
                }
                (None, Source::Constant(_) | Source::Intermediate) => None,
            };
            slots.push(data);
        }
        for step in &self.steps {
            let (Some(x), Some(y)) = (&slots[step.a], &slots[step.b]) else {
                unreachable!("every step reads slots that the plan filled")
            };
            let r = contract(
                f,
                x,
                &self.operands[step.a].labels,
                y,
                &self.operands[step.b].labels,
                &step.summed,
                &self.dims,
                &self.lorentz,
                &rep.metric,
            );
            slots[step.target] = Some(r);
        }
        let mut out = vec![self.constant_factor; n];
        for &s in &self.finals {
            let Some(d) = &slots[s] else {
                unreachable!("every final slot is filled")
            };
            for (j, o) in out.iter_mut().enumerate() {
                let v = if d.batched { d.data[j] } else { d.data[0] };
                *o = f.mul(*o, v);
            }
        }
        Ok(out)
    }
}

fn scalar_products(
    rep: &Representation,
    kind: Metric,
    pa: &FieldArray,
    pb: &FieldArray,
    n: usize,
) -> Dense<'static> {
    let f = &rep.field;
    let mask = match kind {
        Metric::Full => vec![1; rep.dimension],
        Metric::Bar => rep.bar(),
        Metric::Hat => rep.hat(),
    };
    let d = rep.dimension;
    let values: Vec<u64> = (0..n)
        .map(|j| {
            (0..d).fold(0, |acc, mu| {
                let w = rep.metric[mu] * mask[mu];
                f.add(acc, f.mul(w, f.mul(pa.get(&[j, mu]), pb.get(&[j, mu]))))
            })
        })
        .collect();
    Dense {
        batched: true,
        shape: Cow::Owned(Vec::new()),
        data: Cow::Owned(values),
    }
}

fn batched(a: &FieldArray) -> Dense<'_> {
    Dense {
        batched: true,
        shape: Cow::Borrowed(&a.shape()[1..]),
        data: Cow::Borrowed(a.data()),
    }
}

fn strides_of(shape: &[usize]) -> Vec<usize> {
    let mut s = vec![1; shape.len()];
    for k in (0..shape.len().saturating_sub(1)).rev() {
        s[k] = s[k + 1] * shape[k + 1];
    }
    s
}

/// Sums the axes of repeated labels of one constant (Lorentz labels with the metric weight).
fn trace(
    f: &PrimeField,
    c: &Dense,
    labels: &[usize],
    lorentz: &[bool],
    metric: &[u64],
) -> (Dense<'static>, Vec<usize>) {
    let mut data: Vec<u64> = c.data.to_vec();
    let mut shape: Vec<usize> = c.shape.to_vec();
    let mut labels = labels.to_vec();
    while let Some((i, j)) = (0..labels.len()).find_map(|i| {
        labels[i + 1..]
            .iter()
            .position(|l| *l == labels[i])
            .map(|j| (i, i + 1 + j))
    }) {
        let strides = strides_of(&shape);
        let keep: Vec<usize> = (0..labels.len()).filter(|&k| k != i && k != j).collect();
        let new_shape: Vec<usize> = keep.iter().map(|&k| shape[k]).collect();
        let size: usize = new_shape.iter().product();
        let mut out = vec![0u64; size];
        for (o, slot) in out.iter_mut().enumerate() {
            let mut rem = o;
            let mut base = 0;
            for &k in keep.iter().rev() {
                base += (rem % shape[k]) * strides[k];
                rem /= shape[k];
            }
            let mut acc = 0;
            for x in 0..shape[i] {
                let w = if lorentz[labels[i]] { metric[x] } else { 1 };
                acc = f.add(acc, f.mul(w, data[base + x * (strides[i] + strides[j])]));
            }
            *slot = acc;
        }
        data = out;
        shape = new_shape;
        labels = keep.iter().map(|&k| labels[k]).collect();
    }
    (
        Dense {
            batched: c.batched,
            shape: Cow::Owned(shape),
            data: Cow::Owned(data),
        },
        labels,
    )
}

/// `a` arranged as `[batch?][first labels][second labels]` (a matrix per
/// sample), with the metric weight `g_{mu mu}` of the Lorentz labels of `second`
/// folded in when `weighted`. Borrowed when nothing moves.
#[allow(clippy::too_many_arguments)]
fn arranged<'a>(
    f: &PrimeField,
    a: &'a Dense,
    labels: &[usize],
    first: &[usize],
    second: &[usize],
    weighted: bool,
    lorentz: &[bool],
    metric: &[u64],
) -> Cow<'a, [u64]> {
    let order: Vec<usize> = first
        .iter()
        .chain(second)
        .map(|l| {
            labels
                .iter()
                .position(|x| x == l)
                .expect("a label of the operand")
        })
        .collect();
    let negate: Vec<bool> = order
        .iter()
        .enumerate()
        .map(|(pos, &k)| weighted && pos >= first.len() && lorentz[labels[k]])
        .collect();
    let identity = order.iter().enumerate().all(|(pos, &k)| pos == k);
    if identity && !negate.iter().any(|&x| x) {
        return Cow::Borrowed(&a.data);
    }
    let strides = strides_of(&a.shape);
    let dims: Vec<usize> = order.iter().map(|&k| a.shape[k]).collect();
    let src: Vec<usize> = order.iter().map(|&k| strides[k]).collect();
    let neg_at: Vec<Option<Vec<bool>>> = dims
        .iter()
        .zip(&negate)
        .map(|(&d, &w)| w.then(|| (0..d).map(|x| metric[x] != 1).collect()))
        .collect();
    let per: usize = a.shape.iter().product();
    let batches = if a.batched {
        a.data.len() / per.max(1)
    } else {
        1
    };
    let total: usize = dims.iter().product();
    let p = f.p();
    let mut out = Vec::with_capacity(batches * total);
    let mut counter = vec![0usize; dims.len()];
    for b in 0..batches {
        let base = b * per;
        counter.iter_mut().for_each(|c| *c = 0);
        let mut offset = 0usize;
        let mut negative = neg_at.iter().flatten().fold(false, |acc, n| acc ^ n[0]);
        for _ in 0..total {
            let v = a.data[base + offset];
            out.push(if negative && v != 0 { p - v } else { v });
            for ax in (0..dims.len()).rev() {
                let before = counter[ax];
                counter[ax] += 1;
                offset += src[ax];
                if counter[ax] < dims[ax] {
                    if let Some(neg) = &neg_at[ax] {
                        negative ^= neg[before] ^ neg[counter[ax]];
                    }
                    break;
                }
                if let Some(neg) = &neg_at[ax] {
                    negative ^= neg[before] ^ neg[0];
                }
                offset -= dims[ax] * src[ax];
                counter[ax] = 0;
            }
        }
    }
    Cow::Owned(out)
}

/// Contracts two operands over `summed`:
/// `out[batch][I][J] = sum_K a[batch][I][K] g_K b[batch][K][J]`; the labels of the
/// result are the free labels of `a`, then those of `b`.
#[allow(clippy::too_many_arguments)]
fn contract(
    f: &PrimeField,
    a: &Dense,
    la: &[usize],
    b: &Dense,
    lb: &[usize],
    summed: &[usize],
    dims: &[usize],
    lorentz: &[bool],
    metric: &[u64],
) -> Dense<'static> {
    let p = f.p();
    let free_a: Vec<usize> = la.iter().copied().filter(|l| !summed.contains(l)).collect();
    let free_b: Vec<usize> = lb.iter().copied().filter(|l| !summed.contains(l)).collect();
    let m: usize = free_a.iter().map(|&l| dims[l]).product();
    let k: usize = summed.iter().map(|&l| dims[l]).product();
    let nn: usize = free_b.iter().map(|&l| dims[l]).product();
    let am = arranged(f, a, la, &free_a, summed, true, lorentz, metric);
    let bm = arranged(f, b, lb, summed, &free_b, false, lorentz, metric);
    let batched = a.batched || b.batched;
    let batches = if a.batched {
        am.len() / (m * k).max(1)
    } else if b.batched {
        bm.len() / (k * nn).max(1)
    } else {
        1
    };
    let mut result = vec![0u64; batches * m * nn];
    let mut acc = vec![0u64; nn];
    for t in 0..batches {
        let ab = if a.batched { t } else { 0 };
        let bb = if b.batched { t } else { 0 };
        let ablock = &am[ab * m * k..(ab + 1) * m * k];
        let bblock = &bm[bb * k * nn..(bb + 1) * k * nn];
        for i in 0..m {
            acc.iter_mut().for_each(|x| *x = 0);
            let mut pending = 0;
            for (kk, &x) in ablock[i * k..(i + 1) * k].iter().enumerate() {
                if x == 0 {
                    continue;
                }
                for (s, &y) in acc.iter_mut().zip(&bblock[kk * nn..(kk + 1) * nn]) {
                    *s += x * y;
                }
                pending += 1;
                if pending == 3 {
                    acc.iter_mut().for_each(|s| *s %= p);
                    pending = 0;
                }
            }
            for (d, s) in result[(t * m + i) * nn..(t * m + i + 1) * nn]
                .iter_mut()
                .zip(&acc)
            {
                *d = s % p;
            }
        }
    }
    let mut shape: Vec<usize> = free_a.iter().map(|&l| dims[l]).collect();
    shape.extend(free_b.iter().map(|&l| dims[l]));
    Dense {
        batched,
        shape: Cow::Owned(shape),
        data: Cow::Owned(result),
    }
}

#[cfg(test)]
mod verification_cache_tests {
    use super::{Atom, Fingerprinter, ISign, LocalFunctional, Model, OnMiss, Samples};
    use crate::{
        brst::Brst,
        exact::decision_fields,
        matching::{Basis, FunctionalData, MatchingError, OrderContext, verify},
        readout::Readout,
        spec::SamplingSize,
    };
    use std::sync::Arc;

    fn symbolic() -> Model {
        Model::builtin_sampled(
            "sm_ng",
            SamplingSize {
                minimum: 3,
                margin: 0,
            },
        )
        .unwrap()
    }

    #[test]
    fn transient_networks_match_retained_values_and_leave_cache_hits_intact() {
        let model = symbolic();
        let brst = Brst::new(&model);
        let action = brst.classical().unwrap();
        for field in decision_fields() {
            for d in [6, 8] {
                let fp = Fingerprinter::new(&model, field.field.clone(), d).unwrap();
                let retained = fp.with_seed(0).unwrap();
                let cold = |samples: &Samples| {
                    fp.functional_with_cache(action, samples, OnMiss::Discard)
                        .unwrap()
                };
                for salt in [3, 83] {
                    let samples = fp.samples(&["Qbar", "Q", "G"], 2, salt).unwrap();
                    let values = cold(&samples);
                    assert!(values.iter().any(|&x| x != 0));
                    assert_eq!(values, retained.functional(action, &samples).unwrap());
                    assert_eq!(values, cold(&samples));
                    assert!(fp.cache.lock().unwrap().is_empty());
                    assert_eq!(retained.cache.lock().unwrap().len(), 1);
                }
                let absent = fp.samples(&["gh_W"], 2, 19).unwrap();
                assert_eq!(cold(&absent), [0, 0]);
                assert!(fp.cache.lock().unwrap().is_empty());

                let samples = fp.samples(&["Qbar", "Q", "G"], 2, 7).unwrap();
                let kept = fp
                    .compiled_class(action, &samples, OnMiss::Store)
                    .unwrap()
                    .unwrap();
                let hit = fp
                    .compiled_class(action, &samples, OnMiss::Discard)
                    .unwrap()
                    .unwrap();
                assert!(Arc::ptr_eq(&kept, &hit));
                let other = fp.samples(&["H", "Hdag"], 2, 7).unwrap();
                assert_eq!(cold(&other), retained.functional(action, &other).unwrap());
                assert_eq!(fp.cache.lock().unwrap().len(), 1);
                assert_eq!(retained.cache.lock().unwrap().len(), 2);
                assert!(Arc::ptr_eq(
                    &kept,
                    fp.cache.lock().unwrap().values().next().unwrap()
                ));
            }
        }
    }

    #[test]
    fn verification_preserves_the_residual_and_only_retains_numeric_networks() {
        for model in [symbolic(), Model::builtin("sm_one_family").unwrap()] {
            let brst = Brst::new(&model);
            let ctx =
                OrderContext::new(&model, 1, Basis::new(vec![]).unwrap(), None, None).unwrap();
            let data = FunctionalData::one_loop(&brst, None, None).unwrap();
            let readouts = [Readout::pole(1).unwrap()];
            let class = vec!["Qbar".to_string(), "Q".to_string(), "G".to_string()];
            let classes = [class];
            let dims = [6, 8];
            for _ in 0..2 {
                let error = verify(
                    &ctx,
                    &data,
                    &readouts,
                    1,
                    brst.classical().unwrap(),
                    &classes,
                    &dims,
                    2,
                    61,
                    1,
                    "nonzero vertex against empty data",
                )
                .unwrap_err();
                match error {
                    MatchingError::Verification {
                        what,
                        dimensions,
                        classes: bad,
                    } => {
                        assert_eq!(what, "nonzero vertex against empty data");
                        assert_eq!(dimensions, dims);
                        assert_eq!(bad, classes);
                    }
                    other => panic!("wrong refusal: {other:?}"),
                }
                for d in dims {
                    if model.is_symbolic() {
                        // A mismatch in the first field short-circuits verification.
                        let first = &decision_fields()[0].field;
                        for fp in ctx.verification_points(first, d, 2).unwrap() {
                            assert!(fp.cache.lock().unwrap().is_empty());
                        }
                    } else {
                        let fp = ctx
                            .fingerprinter(&ctx.prime(1).unwrap(), d, ISign::Plus)
                            .unwrap();
                        assert_eq!(fp.cache.lock().unwrap().len(), 1);
                    }
                }
            }
        }
    }

    #[test]
    fn symbolic_success_keeps_only_the_data_network_at_every_verification_point() {
        let model = symbolic();
        let brst = Brst::new(&model);
        let action = brst.classical().unwrap();
        let ctx = OrderContext::new(&model, 1, Basis::new(vec![]).unwrap(), None, None).unwrap();
        // The pole of a ghost-zero class contributes minus its counterterm.
        // Give it the negative of the fitted action so the results agree but
        // the two canonical cache keys differ. The data use the ordinary cache.
        let negative = LocalFunctional::integrate(
            action
                .density()
                .scale(model.fields(), &Atom::num(-1))
                .unwrap(),
        )
        .unwrap();
        let data = FunctionalData::one_loop(&brst, Some(negative.clone()), None).unwrap();
        let readouts = [Readout::pole(1).unwrap()];
        let classes = [vec!["Qbar".to_string(), "Q".to_string(), "G".to_string()]];
        let dims = [6, 8];
        for _ in 0..2 {
            verify(
                &ctx,
                &data,
                &readouts,
                1,
                action,
                &classes,
                &dims,
                2,
                61,
                1,
                "the two opposite actions give equal vertices",
            )
            .unwrap();
            let mut visited = 0;
            for field in decision_fields() {
                for d in dims {
                    for fp in ctx.verification_points(&field.field, d, 2).unwrap() {
                        let prepared = |f: &LocalFunctional| {
                            fp.symbolic.piece(f, &classes[0]).unwrap().unwrap()
                        };
                        let kept = prepared(&negative);
                        let discarded = prepared(action);
                        assert_ne!(kept.key, discarded.key);
                        let cache = fp.cache.lock().unwrap();
                        assert_eq!(cache.len(), 1);
                        let ((text, legs), network) = cache.iter().next().unwrap();
                        assert_eq!(text, &kept.key);
                        assert_eq!(legs, &classes[0]);
                        assert!(!network.is_empty());
                        visited += 1;
                    }
                }
            }
            assert_eq!(visited, 16);
        }
    }
}
