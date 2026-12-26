//! Gauge groups: explicit generators, structure constants, invariants,
//! invariant tensors and anomaly traces.
//!
//! This module is the one home of every group-theory evaluation of the crate.
//! Here: the explicit route, SU(N) x U(1) over a prime field `GF(p)`
//! ([`PrimeField`]), for the exact fingerprints and every invariance or zero
//! test. The symbolic evaluator on `idenso::color` (module `groups::eval`) is
//! added beside it by a later module.
//!
//! Conventions:
//!
//! - SU(N) fundamental generators are the generalised Gell-Mann matrices
//!   divided by two, ordered as the Gell-Mann matrices for N = 3 and the Pauli
//!   matrices for N = 2: for `k = 1 .. N-1` the symmetric and antisymmetric
//!   off-diagonal pairs `(j, k)`, `j < k`, then the diagonal
//!   `diag(1, .., 1, -k, 0, ..) / sqrt(2 k (k+1))` with `k` ones. Hence
//!   `Tr(T^a T^b) = delta^{ab}/2`, `[T^a, T^b] = i f^{abc} T^c`, `f^{123} = 1`.
//! - The antifundamental carries `-(T^a)^* = -(T^a)^T`, the adjoint
//!   `(T^a)_{bc} = -i f^{abc}`, a U(1) field of charge `q` carries `q`.
//! - The combined adjoint index of a product group runs over the factors in
//!   their order, `N^2 - 1` values for SU(N) and one for U(1).
//!
//! The square roots of the diagonal normalisations and `i` are those of
//! [`PrimeField::sqrt`]: `T^8 = diag(1, 1, -2)/sqrt(12)` with `sqrt(12)` the
//! smaller root of `12`, which fixes the embedding of `sqrt(3)`.
//!
//! Every rational this module returns (Dynkin indices, Casimirs, the group
//! invariants of a multiplet, anomaly coefficients) is certified: it is
//! computed in the caller's field and in further primes with the same roots,
//! reconstructed by the Chinese remainder theorem and accepted only once one
//! more prime confirms it ([`reconstruct_rationals_over`]); after
//! [`MAX_RECONSTRUCTION_PRIMES`] primes it is refused
//! ([`ExactError::Unstable`]), never returned wrong. Residues in one field
//! (the tables, [`GaugeGroup::anomaly_coefficient_residues`]) are exact by
//! construction.
//!
//! # Examples
//!
//! ```
//! use feynkit_renorm::exact::PrimeField;
//! use feynkit_renorm::groups::{GaugeFactor, Rep};
//! use symbolica::domains::rational::Rational;
//!
//! let field = PrimeField::standard();
//! let su3 = GaugeFactor::new("G", "SU(3)", "g_s")?;
//! assert_eq!(su3.dynkin_index(&Rep::Fundamental, &field)?, Rational::new(1, 2));
//! assert_eq!(su3.casimir(&Rep::Adjoint, &field)?, Rational::from(3));
//! # Ok::<(), feynkit_renorm::groups::GroupError>(())
//! ```

pub mod builders;
pub mod explicit;

use std::{fmt, ops::Range};

use symbolica::domains::rational::Rational;
use thiserror::Error;

use crate::exact::{
    ExactError, FieldArray, FieldMatrix, PrimeField, PrimeSequence, STANDARD_SQUARES,
    parse_rational, reconstruct_rationals_over,
};

/// The largest number of primes a rational of this module is reconstructed
/// from (31-bit primes: numerators and denominators up to about `2^240`);
/// beyond it the value is refused with [`ExactError::Unstable`].
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::PrimeField;
/// use feynkit_renorm::groups::{GaugeFactor, MAX_RECONSTRUCTION_PRIMES, Rep};
/// use symbolica::domains::rational::Rational;
///
/// assert!(MAX_RECONSTRUCTION_PRIMES >= 2);
/// let u1 = GaugeFactor::new("B", "U(1)", "gp")?;
/// let q = Rep::Charge(Rational::new(1, 256)); // q^2 = 1/65536 is beyond one prime's bound
/// assert_eq!(u1.casimir(&q, &PrimeField::standard())?, Rational::new(1, 65_536));
/// # Ok::<(), feynkit_renorm::groups::GroupError>(())
/// ```
pub const MAX_RECONSTRUCTION_PRIMES: usize = 16;

/// The primes a value of the given factors is reconstructed over: `field`
/// first, then the primes of [`PrimeSequence`] that contain the roots the
/// generators need (`i` and `sqrt(2 k (k + 1))`, `k < N`).
fn certifying_primes<'a>(
    field: &PrimeField,
    factors: impl IntoIterator<Item = &'a GaugeFactor>,
) -> impl Iterator<Item = PrimeField> {
    let mut squares = STANDARD_SQUARES.to_vec();
    for factor in factors {
        if factor.is_abelian() {
            continue;
        }
        for k in 1..factor.n() as i64 {
            let square = 2 * k * (k + 1);
            // 2 k (k + 1) = 4 * (k (k + 1) / 2): its root exists iff the root of k (k + 1) / 2 does
            let reduced = k * (k + 1) / 2;
            if reduced != 1 && !squares.contains(&reduced) && !squares.contains(&square) {
                squares.push(reduced);
            }
        }
    }
    std::iter::once(field.clone()).chain(PrimeSequence::new(&squares))
}

/// A certified reconstruction of the rationals whose images `compute` gives.
fn certified<'a, E: From<ExactError>>(
    field: &PrimeField,
    factors: impl IntoIterator<Item = &'a GaugeFactor>,
    compute: impl FnMut(&PrimeField) -> Result<Vec<u64>, E>,
) -> Result<Vec<Rational>, E> {
    reconstruct_rationals_over(
        certifying_primes(field, factors),
        MAX_RECONSTRUCTION_PRIMES,
        compute,
    )
}

/// Errors of the group module.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::groups::{GaugeFactor, GroupError};
///
/// assert!(matches!(GaugeFactor::new("X", "SO(3)", "g"), Err(GroupError::UnsupportedGroup(_))));
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum GroupError {
    /// A gauge group other than SU(N), N >= 2, or U(1).
    #[error("unsupported gauge group {0:?} (SU(N) with N >= 2, or U(1))")]
    UnsupportedGroup(String),
    /// A representation the crate does not implement for this factor.
    #[error(
        "representation {rep:?} of the factor {factor} ({group}) is not supported \
         (SU(N): 1, F, Fbar, A; U(1): a rational charge)"
    )]
    UnsupportedRepresentation {
        /// The factor.
        factor: String,
        /// Its group, `SU(N)` or `U(1)`.
        group: String,
        /// The representation as given.
        rep: String,
    },
    /// Two factors of one product group have the same name.
    #[error("the gauge factor {0} is declared twice")]
    DuplicateFactor(String),
    /// The number of representations does not match the number of factors.
    #[error("{reps} representations for {factors} gauge factors")]
    RepresentationCount {
        /// Representations given.
        reps: usize,
        /// Factors of the group.
        factors: usize,
    },
    /// A quantity that must be proportional to `delta` or to the identity is not.
    #[error("{0} is not proportional to the identity")]
    NotProportional(String),
    /// A tensor that must be totally symmetric is not.
    #[error("{0} is not totally symmetric")]
    NotSymmetric(String),
    /// An error of the exact arithmetic (a missing root, a reconstruction).
    #[error(transparent)]
    Exact(#[from] ExactError),
}

/// The type of a gauge factor: SU(N) or U(1). (The variants mirror
/// `feynkit_model::GaugeGroupKind` of the format-2 model files, which the
/// writer maps onto.)
///
/// # Examples
///
/// ```
/// use feynkit_renorm::groups::{GaugeFactor, GaugeGroupKind};
///
/// assert_eq!(GaugeFactor::new("B", "U(1)", "gp")?.kind(), GaugeGroupKind::U1);
/// # Ok::<(), feynkit_renorm::groups::GroupError>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum GaugeGroupKind {
    /// The special unitary group SU(n).
    Su,
    /// The abelian group U(1).
    U1,
}

/// A representation of one gauge factor: singlet, fundamental,
/// antifundamental or adjoint of SU(N), or a charge of U(1).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::groups::Rep;
/// use symbolica::domains::rational::Rational;
///
/// assert_eq!(Rep::Antifundamental.to_string(), "Fbar");
/// assert_eq!(Rep::Charge(Rational::new(-1, 3)).to_string(), "-1/3");
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum Rep {
    /// The trivial representation of SU(N).
    Singlet,
    /// The fundamental representation `F`.
    Fundamental,
    /// The antifundamental representation `Fbar`.
    Antifundamental,
    /// The adjoint representation `A`.
    Adjoint,
    /// A U(1) charge.
    Charge(Rational),
}

impl fmt::Display for Rep {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Rep::Singlet => f.write_str("1"),
            Rep::Fundamental => f.write_str("F"),
            Rep::Antifundamental => f.write_str("Fbar"),
            Rep::Adjoint => f.write_str("A"),
            Rep::Charge(q) => write!(f, "{q}"),
        }
    }
}

impl Rep {
    /// Whether the representation is trivial (a singlet or the charge 0).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::groups::Rep;
    /// use symbolica::domains::rational::Rational;
    ///
    /// assert!(Rep::Singlet.is_trivial() && Rep::Charge(Rational::from(0)).is_trivial());
    /// assert!(!Rep::Adjoint.is_trivial());
    /// ```
    pub fn is_trivial(&self) -> bool {
        match self {
            Rep::Singlet => true,
            Rep::Charge(q) => q.is_zero(),
            _ => false,
        }
    }

    /// Whether the representation is real (singlet, adjoint, charge 0): a real
    /// scalar may only carry these.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::groups::Rep;
    ///
    /// assert!(Rep::Adjoint.is_real() && !Rep::Fundamental.is_real());
    /// ```
    pub fn is_real(&self) -> bool {
        self.is_trivial() || *self == Rep::Adjoint
    }
}

/// One factor of the gauge group: SU(N) or U(1), with the name of the factor
/// (also the name of its gauge field) and of its coupling.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::groups::{GaugeFactor, GaugeGroupKind};
///
/// let su2 = GaugeFactor::new("W", "SU(2)", "g")?;
/// assert_eq!((su2.kind(), su2.n(), su2.dim_adjoint()), (GaugeGroupKind::Su, 2, 3));
/// assert_eq!(su2.group_name(), "SU(2)");
/// # Ok::<(), feynkit_renorm::groups::GroupError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct GaugeFactor {
    name: String,
    kind: GaugeGroupKind,
    n: usize,
    coupling: String,
}

impl GaugeFactor {
    /// A factor from its group written as `SU(N)` (`N >= 2`) or `U(1)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::groups::GaugeFactor;
    ///
    /// assert!(GaugeFactor::new("B", "U(1)", "gp")?.is_abelian());
    /// assert!(GaugeFactor::new("X", "SU(1)", "g").is_err());
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn new(name: &str, group: &str, coupling: &str) -> Result<Self, GroupError> {
        let refuse = || GroupError::UnsupportedGroup(group.to_owned());
        let (kind, n) = if group == "U(1)" {
            (GaugeGroupKind::U1, 1)
        } else {
            let n: usize = group
                .strip_prefix("SU(")
                .and_then(|rest| rest.strip_suffix(')'))
                .filter(|digits| !digits.is_empty() && digits.bytes().all(|b| b.is_ascii_digit()))
                .and_then(|digits| digits.parse().ok())
                .ok_or_else(refuse)?;
            if n < 2 {
                return Err(refuse());
            }
            (GaugeGroupKind::Su, n)
        };
        Ok(Self {
            name: name.to_owned(),
            kind,
            n,
            coupling: coupling.to_owned(),
        })
    }

    /// The name of the factor and of its gauge field.
    ///
    /// # Examples
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::groups::GaugeFactor::new("G", "SU(3)", "g_s")?.name(), "G");
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn name(&self) -> &str {
        &self.name
    }

    /// The name of the coupling parameter.
    ///
    /// # Examples
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::groups::GaugeFactor::new("G", "SU(3)", "g_s")?.coupling(), "g_s");
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn coupling(&self) -> &str {
        &self.coupling
    }

    /// SU or U(1).
    ///
    /// # Examples
    ///
    /// See [`GaugeFactor`].
    ///
    /// ```
    /// use feynkit_renorm::groups::{GaugeFactor, GaugeGroupKind};
    ///
    /// assert_eq!(GaugeFactor::new("B", "U(1)", "gp")?.kind(), GaugeGroupKind::U1);
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn kind(&self) -> GaugeGroupKind {
        self.kind
    }

    /// `N` of SU(N); 1 for U(1).
    ///
    /// # Examples
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::groups::GaugeFactor::new("B", "U(1)", "gp")?.n(), 1);
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn n(&self) -> usize {
        self.n
    }

    /// Whether the factor is U(1).
    ///
    /// # Examples
    ///
    /// ```
    /// assert!(!feynkit_renorm::groups::GaugeFactor::new("W", "SU(2)", "g")?.is_abelian());
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn is_abelian(&self) -> bool {
        self.kind == GaugeGroupKind::U1
    }

    /// The group written as in a specification: `SU(N)` or `U(1)`.
    ///
    /// # Examples
    ///
    /// See [`GaugeFactor`].
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::groups::GaugeFactor::new("B", "U(1)", "gp")?.group_name(), "U(1)");
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn group_name(&self) -> String {
        match self.kind {
            GaugeGroupKind::U1 => "U(1)".to_owned(),
            GaugeGroupKind::Su => format!("SU({})", self.n),
        }
    }

    /// The dimension of the adjoint: `N^2 - 1`, or 1 for U(1).
    ///
    /// # Examples
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::groups::GaugeFactor::new("G", "SU(3)", "g_s")?.dim_adjoint(), 8);
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn dim_adjoint(&self) -> usize {
        if self.is_abelian() {
            1
        } else {
            self.n * self.n - 1
        }
    }

    /// The trivial representation: the singlet of SU(N), the charge 0 of U(1).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::groups::{GaugeFactor, Rep};
    ///
    /// assert_eq!(GaugeFactor::new("G", "SU(3)", "g_s")?.trivial_rep(), Rep::Singlet);
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn trivial_rep(&self) -> Rep {
        if self.is_abelian() {
            Rep::Charge(Rational::from(0))
        } else {
            Rep::Singlet
        }
    }

    fn unsupported(&self, rep: impl fmt::Display) -> GroupError {
        GroupError::UnsupportedRepresentation {
            factor: self.name.clone(),
            group: self.group_name(),
            rep: rep.to_string(),
        }
    }

    /// Reads a representation of this factor: `1`, `F`, `Fbar`, `A` for SU(N),
    /// a rational charge (`2/3`, `-1`, `0.5`) for U(1). Anything else is
    /// refused by name.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::groups::{GaugeFactor, GroupError, Rep};
    /// use symbolica::domains::rational::Rational;
    ///
    /// let su3 = GaugeFactor::new("G", "SU(3)", "g_s")?;
    /// assert_eq!(su3.parse_rep("Fbar")?, Rep::Antifundamental);
    /// assert!(matches!(su3.parse_rep("6"), Err(GroupError::UnsupportedRepresentation { .. })));
    /// let u1 = GaugeFactor::new("B", "U(1)", "gp")?;
    /// assert_eq!(u1.parse_rep("-1/3")?, Rep::Charge(Rational::new(-1, 3)));
    /// assert!(u1.parse_rep("F").is_err());
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn parse_rep(&self, text: &str) -> Result<Rep, GroupError> {
        if self.is_abelian() {
            return parse_rational(text)
                .map(Rep::Charge)
                .map_err(|_| self.unsupported(text));
        }
        match text {
            "1" => Ok(Rep::Singlet),
            "F" => Ok(Rep::Fundamental),
            "Fbar" => Ok(Rep::Antifundamental),
            "A" => Ok(Rep::Adjoint),
            _ => Err(self.unsupported(text)),
        }
    }

    /// Refuses a representation of the wrong kind for this factor (a charge of
    /// an SU(N) factor, a matrix representation of U(1)).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::groups::{GaugeFactor, Rep};
    ///
    /// assert!(GaugeFactor::new("B", "U(1)", "gp")?.check_rep(&Rep::Adjoint).is_err());
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn check_rep(&self, rep: &Rep) -> Result<(), GroupError> {
        match (self.is_abelian(), rep) {
            (true, Rep::Charge(_))
            | (false, Rep::Singlet | Rep::Fundamental | Rep::Antifundamental | Rep::Adjoint) => {
                Ok(())
            }
            _ => Err(self.unsupported(rep)),
        }
    }

    /// The dimension of a representation.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::groups::{GaugeFactor, Rep};
    ///
    /// let su3 = GaugeFactor::new("G", "SU(3)", "g_s")?;
    /// assert_eq!((su3.rep_dim(&Rep::Fundamental)?, su3.rep_dim(&Rep::Adjoint)?), (3, 8));
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn rep_dim(&self, rep: &Rep) -> Result<usize, GroupError> {
        self.check_rep(rep)?;
        Ok(match rep {
            Rep::Singlet | Rep::Charge(_) => 1,
            Rep::Fundamental | Rep::Antifundamental => self.n,
            Rep::Adjoint => self.dim_adjoint(),
        })
    }

    /// The representation of the conjugate field.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::groups::{GaugeFactor, Rep};
    /// use symbolica::domains::rational::Rational;
    ///
    /// let u1 = GaugeFactor::new("B", "U(1)", "gp")?;
    /// assert_eq!(u1.conjugate_rep(&Rep::Charge(Rational::new(1, 6))), Rep::Charge(Rational::new(-1, 6)));
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn conjugate_rep(&self, rep: &Rep) -> Rep {
        match rep {
            Rep::Fundamental => Rep::Antifundamental,
            Rep::Antifundamental => Rep::Fundamental,
            Rep::Charge(q) => Rep::Charge(-q.clone()),
            other => other.clone(),
        }
    }

    /// The unit-coupling generators `[a, i, j]` of a representation, shape
    /// `(dim_adjoint, dim_rep, dim_rep)`: `T` (F), `-T^T` (Fbar), `-i f` (A),
    /// zero (singlet), `q` (U(1)).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    /// use feynkit_renorm::groups::{GaugeFactor, Rep};
    ///
    /// let field = PrimeField::standard();
    /// let su2 = GaugeFactor::new("W", "SU(2)", "g")?;
    /// assert_eq!(su2.generators(&Rep::Adjoint, &field)?.shape(), &[3, 3, 3]);
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn generators(&self, rep: &Rep, field: &PrimeField) -> Result<FieldArray, GroupError> {
        self.check_rep(rep)?;
        if let Rep::Charge(q) = rep {
            let q = field.rational(q)?;
            return Ok(FieldArray::from_fn(&[1, 1, 1], |_| q));
        }
        let su = SpecialUnitary::new(self.n);
        Ok(match rep {
            Rep::Singlet => FieldArray::zeros(&[self.dim_adjoint(), 1, 1]),
            Rep::Fundamental => su.generators(field)?,
            Rep::Antifundamental => {
                let t = su.generators(field)?;
                FieldArray::from_fn(t.shape(), |x| field.neg(t.get(&[x[0], x[2], x[1]])))
            }
            Rep::Adjoint => {
                let f = su.structure_constants(field)?;
                let minus_i = field.neg(field.i()?);
                f.map(|x| field.mul(x, minus_i))
            }
            Rep::Charge(_) => unreachable!("handled above"),
        })
    }

    /// The Dynkin index `I(R)`, `Tr_R(T^a T^b) = I(R) delta^{ab}` (unit coupling;
    /// `q^2` for U(1)); refuses a trace form that is not proportional to `delta`.
    /// Computed in `field` and certified over further primes (module
    /// documentation): never a wrong rational.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    /// use feynkit_renorm::groups::{GaugeFactor, Rep};
    /// use symbolica::domains::rational::Rational;
    ///
    /// let su4 = GaugeFactor::new("X", "SU(4)", "g")?;
    /// assert_eq!(su4.dynkin_index(&Rep::Adjoint, &PrimeField::standard())?, Rational::from(4));
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn dynkin_index(&self, rep: &Rep, field: &PrimeField) -> Result<Rational, GroupError> {
        let values = certified(field, [self], |f| {
            Ok::<_, GroupError>(vec![self.dynkin_residue(rep, f)?])
        })?;
        Ok(values.into_iter().next().expect("one value"))
    }

    /// The image of the Dynkin index in one field (checked proportionality).
    fn dynkin_residue(&self, rep: &Rep, field: &PrimeField) -> Result<u64, GroupError> {
        let t = self.generators(rep, field)?;
        let (na, d) = (t.shape()[0], t.shape()[1]);
        let trace = |a: usize, b: usize| {
            (0..d)
                .flat_map(|i| (0..d).map(move |j| (i, j)))
                .fold(0, |acc, (i, j)| {
                    field.add(acc, field.mul(t.get(&[a, i, j]), t.get(&[b, j, i])))
                })
        };
        let value = trace(0, 0);
        for a in 0..na {
            for b in 0..na {
                if trace(a, b) != if a == b { value } else { 0 } {
                    return Err(GroupError::NotProportional(format!(
                        "the trace form of {rep} of {}",
                        self.name
                    )));
                }
            }
        }
        Ok(value)
    }

    /// The quadratic Casimir `C_2(R)`, `sum_a T^a T^a = C_2(R) 1` (unit
    /// coupling; `q^2` for U(1)). Certified over several primes, as
    /// [`GaugeFactor::dynkin_index`].
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    /// use feynkit_renorm::groups::{GaugeFactor, Rep};
    /// use symbolica::domains::rational::Rational;
    ///
    /// let su3 = GaugeFactor::new("G", "SU(3)", "g_s")?;
    /// assert_eq!(su3.casimir(&Rep::Antifundamental, &PrimeField::standard())?, Rational::new(4, 3));
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn casimir(&self, rep: &Rep, field: &PrimeField) -> Result<Rational, GroupError> {
        let values = certified(field, [self], |f| {
            Ok::<_, GroupError>(vec![self.casimir_residue(rep, f)?])
        })?;
        Ok(values.into_iter().next().expect("one value"))
    }

    /// The image of the Casimir in one field (checked proportionality).
    fn casimir_residue(&self, rep: &Rep, field: &PrimeField) -> Result<u64, GroupError> {
        let t = self.generators(rep, field)?;
        let c = Contraction::new(field).casimir_operator(&t);
        let value = c.get(&[0, 0]);
        let d = c.shape()[0];
        for i in 0..d {
            for k in 0..d {
                if c.get(&[i, k]) != if i == k { value } else { 0 } {
                    return Err(GroupError::NotProportional(format!(
                        "the Casimir operator of {rep} of {}",
                        self.name
                    )));
                }
            }
        }
        Ok(value)
    }

    /// A basis of the invariant tensors of `rep_1 x ... x rep_n` of this factor:
    /// the exact kernel of `sum_k T^a_(k)` (all `a`). A tensor
    /// `t[i_1, .., i_n]` is invariant if `sum_k (T^a_(k))_{i_k j} t[.., j, ..] = 0`.
    /// Basis tensor `m` is normalised to `1` at the `m`-th free component in
    /// row-major order. Dense elimination: for products of moderate size.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    /// use feynkit_renorm::groups::{GaugeFactor, Rep};
    ///
    /// let field = PrimeField::standard();
    /// let su3 = GaugeFactor::new("G", "SU(3)", "g_s")?;
    /// let adjoint = [Rep::Adjoint, Rep::Adjoint, Rep::Adjoint];
    /// assert_eq!(su3.invariant_tensors(&adjoint, &field)?.len(), 2); // f and d
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn invariant_tensors(
        &self,
        reps: &[Rep],
        field: &PrimeField,
    ) -> Result<Vec<FieldArray>, GroupError> {
        let gens = reps
            .iter()
            .map(|r| self.generators(r, field))
            .collect::<Result<Vec<_>, _>>()?;
        let dims: Vec<usize> = gens.iter().map(|g| g.shape()[1]).collect();
        let size: usize = dims.iter().product();
        let mut rows = Vec::with_capacity(self.dim_adjoint() * size);
        for a in 0..self.dim_adjoint() {
            for out in 0..size {
                let out_index = unflatten(out, &dims);
                let mut row = vec![0; size];
                for (k, g) in gens.iter().enumerate() {
                    for j in 0..dims[k] {
                        let x = g.get(&[a, out_index[k], j]);
                        if x != 0 {
                            let mut col_index = out_index.clone();
                            col_index[k] = j;
                            let col = flatten(&col_index, &dims);
                            row[col] = field.add(row[col], x);
                        }
                    }
                }
                rows.push(row);
            }
        }
        let kernel = field.matrix(&rows)?.nullspace();
        field
            .entries(&kernel)
            .into_iter()
            .map(|v| Ok(FieldArray::from_data(&dims, v)?))
            .collect()
    }
}

fn unflatten(mut flat: usize, dims: &[usize]) -> Vec<usize> {
    let mut index = vec![0; dims.len()];
    for axis in (0..dims.len()).rev() {
        index[axis] = flat % dims[axis];
        flat /= dims[axis];
    }
    index
}

fn flatten(index: &[usize], dims: &[usize]) -> usize {
    index.iter().zip(dims).fold(0, |acc, (&i, &n)| acc * n + i)
}

/// The explicit tables of SU(N) over `GF(p)`: generators, structure constants,
/// the symmetric `d` tensor and the Levi-Civita tensor of the fundamental.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::exact::PrimeField;
/// use feynkit_renorm::groups::SpecialUnitary;
///
/// let field = PrimeField::standard();
/// let f = SpecialUnitary::new(3).structure_constants(&field)?;
/// assert_eq!(f.get(&[0, 1, 2]), 1); // f^{123} = 1
/// assert!(SpecialUnitary::new(2).d_tensor(&field)?.is_zero());
/// # Ok::<(), feynkit_renorm::exact::ExactError>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct SpecialUnitary {
    n: usize,
}

impl SpecialUnitary {
    /// SU(n), `n >= 2`.
    ///
    /// # Examples
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::groups::SpecialUnitary::new(4).dim_adjoint(), 15);
    /// ```
    pub fn new(n: usize) -> Self {
        assert!(n >= 2, "SU(N) needs N >= 2");
        Self { n }
    }

    /// `N^2 - 1`.
    ///
    /// # Examples
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::groups::SpecialUnitary::new(2).dim_adjoint(), 3);
    /// ```
    pub fn dim_adjoint(&self) -> usize {
        self.n * self.n - 1
    }

    /// The fundamental generators `T[a, i, j]`, shape `(N^2 - 1, N, N)`, in the
    /// order of the module documentation.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    /// use feynkit_renorm::groups::SpecialUnitary;
    ///
    /// let field = PrimeField::standard();
    /// let t = SpecialUnitary::new(2).generators(&field)?;
    /// let half = field.inv(2)?;
    /// assert_eq!((t.get(&[2, 0, 0]), t.get(&[2, 1, 1])), (half, field.neg(half))); // sigma_3 / 2
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn generators(&self, field: &PrimeField) -> Result<FieldArray, ExactError> {
        let n = self.n;
        let half = field.inv(2)?;
        let i = field.i()?;
        let mut t = FieldArray::zeros(&[self.dim_adjoint(), n, n]);
        let mut a = 0;
        for k in 1..n {
            for j in 0..k {
                t.set(&[a, j, k], half);
                t.set(&[a, k, j], half);
                t.set(&[a + 1, j, k], field.neg(field.mul(i, half)));
                t.set(&[a + 1, k, j], field.mul(i, half));
                a += 2;
            }
            // diag(1, .., 1, -k, 0, ..) / sqrt(2 k (k + 1)) with k ones
            let norm = field.inv(field.sqrt(field.int((2 * k * (k + 1)) as i64))?)?;
            for r in 0..k {
                t.set(&[a, r, r], norm);
            }
            t.set(&[a, k, k], field.neg(field.mul(field.int(k as i64), norm)));
            a += 1;
        }
        Ok(t)
    }

    /// `f^{abc} = -2 i Tr([T^a, T^b] T^c)`, totally antisymmetric.
    ///
    /// # Examples
    ///
    /// See [`SpecialUnitary`].
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    /// use feynkit_renorm::groups::SpecialUnitary;
    ///
    /// let field = PrimeField::standard();
    /// let f = SpecialUnitary::new(2).structure_constants(&field)?;
    /// assert_eq!((f.get(&[0, 1, 2]), f.get(&[1, 0, 2])), (1, field.int(-1)));
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn structure_constants(&self, field: &PrimeField) -> Result<FieldArray, ExactError> {
        let t = self.generators(field)?;
        let scale = field.neg(field.mul(2, field.i()?));
        Ok(Contraction::new(field)
            .trace_of_products(&t, -1)
            .map(|x| field.mul(x, scale)))
    }

    /// `d^{abc} = 2 Tr({T^a, T^b} T^c)`, totally symmetric (zero for SU(2)).
    ///
    /// # Examples
    ///
    /// See [`SpecialUnitary`].
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    /// use feynkit_renorm::groups::SpecialUnitary;
    ///
    /// let field = PrimeField::standard();
    /// let d = SpecialUnitary::new(3).d_tensor(&field)?;
    /// assert_eq!(field.mul(3, field.mul(d.get(&[0, 0, 7]), d.get(&[0, 0, 7]))), 1); // d^{118} = 1/sqrt(3)
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn d_tensor(&self, field: &PrimeField) -> Result<FieldArray, ExactError> {
        let t = self.generators(field)?;
        Ok(Contraction::new(field)
            .trace_of_products(&t, 1)
            .map(|x| field.mul(x, 2)))
    }

    /// The Levi-Civita tensor of the fundamental, `epsilon_{12..N} = +1`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    /// use feynkit_renorm::groups::SpecialUnitary;
    ///
    /// let field = PrimeField::new(7)?;
    /// let e = SpecialUnitary::new(2).levi_civita(&field);
    /// assert_eq!((e.get(&[0, 1]), e.get(&[1, 0]), e.get(&[1, 1])), (1, 6, 0));
    /// # Ok::<(), feynkit_renorm::exact::ExactError>(())
    /// ```
    pub fn levi_civita(&self, field: &PrimeField) -> FieldArray {
        FieldArray::from_fn(&vec![self.n; self.n], |index| {
            let distinct = (0..self.n).all(|k| index[k + 1..].iter().all(|&j| j != index[k]));
            if !distinct {
                return 0;
            }
            let inversions = (0..self.n)
                .flat_map(|k| index[k + 1..].iter().map(move |&j| (index[k], j)))
                .filter(|(x, y)| x > y)
                .count();
            if inversions % 2 == 0 {
                1
            } else {
                field.int(-1)
            }
        })
    }
}

/// Explicit contractions of generator arrays over a field.
struct Contraction<'a> {
    field: &'a PrimeField,
}

impl<'a> Contraction<'a> {
    fn new(field: &'a PrimeField) -> Self {
        Self { field }
    }

    /// `(T^a T^b)_{ik}` as `[a, b, i, k]`.
    fn products(&self, t: &FieldArray) -> FieldArray {
        let (na, d) = (t.shape()[0], t.shape()[1]);
        let f = self.field;
        FieldArray::from_fn(&[na, na, d, d], |x| {
            (0..d).fold(0, |acc, j| {
                f.add(acc, f.mul(t.get(&[x[0], x[2], j]), t.get(&[x[1], j, x[3]])))
            })
        })
    }

    /// `Tr((T^a T^b + sign T^b T^a) T^c)` as `[a, b, c]`.
    fn trace_of_products(&self, t: &FieldArray, sign: i64) -> FieldArray {
        let (na, d) = (t.shape()[0], t.shape()[1]);
        let f = self.field;
        let tt = self.products(t);
        let s = f.int(sign);
        FieldArray::from_fn(&[na, na, na], |x| {
            let mut acc = 0;
            for i in 0..d {
                for k in 0..d {
                    let pair = f.add(
                        tt.get(&[x[0], x[1], i, k]),
                        f.mul(s, tt.get(&[x[1], x[0], i, k])),
                    );
                    acc = f.add(acc, f.mul(pair, t.get(&[x[2], k, i])));
                }
            }
            acc
        })
    }

    /// `sum_a (T^a T^a)_{ik}`.
    fn casimir_operator(&self, t: &FieldArray) -> FieldArray {
        let (na, d) = (t.shape()[0], t.shape()[1]);
        let f = self.field;
        FieldArray::from_fn(&[d, d], |x| {
            let mut acc = 0;
            for a in 0..na {
                for j in 0..d {
                    acc = f.add(acc, f.mul(t.get(&[a, x[0], j]), t.get(&[a, j, x[1]])));
                }
            }
            acc
        })
    }
}

/// The gauge group: a product of SU(N) and U(1) factors in a fixed order, with
/// the combined adjoint index over all factors.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::groups::{GaugeFactor, GaugeGroup};
///
/// let group = GaugeGroup::new(vec![
///     GaugeFactor::new("G", "SU(3)", "g_s")?,
///     GaugeFactor::new("W", "SU(2)", "g")?,
///     GaugeFactor::new("B", "U(1)", "gp")?,
/// ])?;
/// assert_eq!(group.dim_adjoint(), 12);
/// assert_eq!(group.adjoint_range("W"), Some(8..11));
/// # Ok::<(), feynkit_renorm::groups::GroupError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct GaugeGroup {
    factors: Vec<GaugeFactor>,
}

impl GaugeGroup {
    /// The product of the given factors (distinct names).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::groups::{GaugeFactor, GaugeGroup};
    ///
    /// let b = GaugeFactor::new("B", "U(1)", "gp")?;
    /// assert!(GaugeGroup::new(vec![b.clone(), b]).is_err());
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn new(factors: Vec<GaugeFactor>) -> Result<Self, GroupError> {
        for (k, factor) in factors.iter().enumerate() {
            if factors[..k].iter().any(|other| other.name == factor.name) {
                return Err(GroupError::DuplicateFactor(factor.name.clone()));
            }
        }
        Ok(Self { factors })
    }

    /// The factors in order.
    ///
    /// # Examples
    ///
    /// ```
    /// let group = feynkit_renorm::groups::GaugeGroup::new(vec![])?;
    /// assert!(group.factors().is_empty());
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn factors(&self) -> &[GaugeFactor] {
        &self.factors
    }

    /// The factor of the given name.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::groups::{GaugeFactor, GaugeGroup};
    ///
    /// let group = GaugeGroup::new(vec![GaugeFactor::new("B", "U(1)", "gp")?])?;
    /// assert_eq!(group.factor("B").map(|f| f.coupling()), Some("gp"));
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn factor(&self, name: &str) -> Option<&GaugeFactor> {
        self.factors.iter().find(|f| f.name == name)
    }

    /// The dimension of the combined adjoint index.
    ///
    /// # Examples
    ///
    /// See [`GaugeGroup`].
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::groups::GaugeGroup::new(vec![])?.dim_adjoint(), 0);
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn dim_adjoint(&self) -> usize {
        self.factors.iter().map(GaugeFactor::dim_adjoint).sum()
    }

    /// The values of the combined adjoint index that belong to a factor.
    ///
    /// # Examples
    ///
    /// See [`GaugeGroup`].
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::groups::GaugeGroup::new(vec![])?.adjoint_range("G"), None);
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn adjoint_range(&self, factor: &str) -> Option<Range<usize>> {
        let mut start = 0;
        for f in &self.factors {
            if f.name == factor {
                return Some(start..start + f.dim_adjoint());
            }
            start += f.dim_adjoint();
        }
        None
    }

    fn check_reps(&self, reps: &[Rep]) -> Result<(), GroupError> {
        if reps.len() != self.factors.len() {
            return Err(GroupError::RepresentationCount {
                reps: reps.len(),
                factors: self.factors.len(),
            });
        }
        self.factors
            .iter()
            .zip(reps)
            .try_for_each(|(f, r)| f.check_rep(r))
    }

    /// The generators of a multiplet (one representation per factor, in factor
    /// order) on the tensor product of its group slots, factor order, singlets
    /// and U(1) contributing dimension one; combined adjoint index over all
    /// factors. `couplings[r]` multiplies the generators of factor `r` (default
    /// 1). Shape `(dim_adjoint, D, D)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    /// use feynkit_renorm::groups::{GaugeFactor, GaugeGroup, Rep};
    /// use symbolica::domains::rational::Rational;
    ///
    /// let group = GaugeGroup::new(vec![
    ///     GaugeFactor::new("G", "SU(3)", "g_s")?,
    ///     GaugeFactor::new("W", "SU(2)", "g")?,
    ///     GaugeFactor::new("B", "U(1)", "gp")?,
    /// ])?;
    /// let quark_doublet = [Rep::Fundamental, Rep::Fundamental, Rep::Charge(Rational::new(1, 6))];
    /// let t = group.multiplet_generators(&quark_doublet, &PrimeField::standard(), None)?;
    /// assert_eq!(t.shape(), &[12, 6, 6]);
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn multiplet_generators(
        &self,
        reps: &[Rep],
        field: &PrimeField,
        couplings: Option<&[u64]>,
    ) -> Result<FieldArray, GroupError> {
        self.check_reps(reps)?;
        let gens = self
            .factors
            .iter()
            .zip(reps)
            .map(|(f, r)| f.generators(r, field))
            .collect::<Result<Vec<_>, _>>()?;
        let dims: Vec<usize> = gens.iter().map(|g| g.shape()[1]).collect();
        let size: usize = dims.iter().product();
        let mut out = FieldArray::zeros(&[self.dim_adjoint(), size, size]);
        let mut a_offset = 0;
        for (r, g) in gens.iter().enumerate() {
            let c = couplings.map_or(1, |c| c[r] % field.p());
            for a in 0..g.shape()[0] {
                for row in 0..size {
                    let ri = unflatten(row, &dims);
                    for j in 0..dims[r] {
                        let x = g.get(&[a, ri[r], j]);
                        if x != 0 {
                            let mut ci = ri.clone();
                            ci[r] = j;
                            out.set(&[a_offset + a, row, flatten(&ci, &dims)], field.mul(x, c));
                        }
                    }
                }
            }
            a_offset += g.shape()[0];
        }
        Ok(out)
    }

    /// The anomaly trace `D^{abc} = Tr(T^a {T^b, T^c})` of one multiplet at unit
    /// couplings over the combined adjoint index, one Weyl component of the
    /// multiplet's chirality; the anomaly of a model is the sum over its
    /// left-handed multiplets minus the sum over its right-handed ones, each
    /// times its number of generations (report eq:Dabc).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    /// use feynkit_renorm::groups::{GaugeFactor, GaugeGroup, Rep};
    /// use symbolica::domains::rational::Rational;
    ///
    /// let field = PrimeField::standard();
    /// let group = GaugeGroup::new(vec![GaugeFactor::new("B", "U(1)", "gp")?])?;
    /// let d = group.anomaly_trace(&[Rep::Charge(Rational::from(-1))], &field)?;
    /// assert_eq!(d.get(&[0, 0, 0]), field.int(-2)); // 2 q^3
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn anomaly_trace(
        &self,
        reps: &[Rep],
        field: &PrimeField,
    ) -> Result<FieldArray, GroupError> {
        let t = self.multiplet_generators(reps, field, None)?;
        let symmetric = Contraction::new(field).trace_of_products(&t, 1);
        // trace_of_products gives Tr({T^a, T^b} T^c) = Tr(T^c {T^a, T^b}): relabel to Tr(T^a {T^b, T^c})
        Ok(FieldArray::from_fn(symmetric.shape(), |x| {
            symmetric.get(&[x[1], x[2], x[0]])
        }))
    }

    /// Decomposes a totally symmetric tensor on the combined adjoint index (an
    /// anomaly tensor, [`GaugeGroup::anomaly_trace`]) in ONE field into one
    /// coefficient per combination of factors `r <= s <= t` (group order),
    /// as a residue: the coefficient of the invariant tensor of the
    /// combination, which is `d^{abc} = 2 Tr_F(T^a {T^b, T^c})` for one
    /// non-abelian factor three times (identically zero for SU(2)),
    /// `delta^{ab}` for one non-abelian factor twice and an abelian one, and `1`
    /// for three abelian indices. Every other combination has no invariant and
    /// its coefficient is `0`. Refuses a tensor that is not totally symmetric
    /// ([`GroupError::NotSymmetric`]) and one whose block is not a multiple of
    /// the invariant ([`GroupError::NotProportional`]). The rationals, certified
    /// over several primes, are [`GaugeGroup::anomaly_coefficients`].
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    /// use feynkit_renorm::groups::{GaugeFactor, GaugeGroup, GroupError, Rep};
    /// use symbolica::domains::rational::Rational;
    ///
    /// let field = PrimeField::standard();
    /// let group = GaugeGroup::new(vec![GaugeFactor::new("W", "SU(2)", "g")?])?;
    /// let doublet = group.anomaly_trace(&[Rep::Fundamental], &field)?;
    /// let residues = group.anomaly_coefficient_residues(&doublet, &field)?;
    /// assert_eq!((residues[0].factors.join(" "), residues[0].value), ("W W W".to_owned(), 0));
    /// // SU(2) has no d-symbol: a symmetric W W W block is refused
    /// let mut bad = doublet.clone();
    /// for x in [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] {
    ///     bad.set(&x, 1);
    /// }
    /// assert!(matches!(group.anomaly_coefficient_residues(&bad, &field), Err(GroupError::NotProportional(_))));
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn anomaly_coefficient_residues(
        &self,
        tensor: &FieldArray,
        field: &PrimeField,
    ) -> Result<Vec<AnomalyResidue>, GroupError> {
        let n = self.dim_adjoint();
        if tensor.shape() != [n, n, n] {
            return Err(ExactError::ShapeMismatch(format!(
                "an anomaly tensor of shape {:?} for a combined adjoint index of {n} values",
                tensor.shape()
            ))
            .into());
        }
        for a in 0..n {
            for b in a..n {
                for c in b..n {
                    let value = tensor.get(&[a, b, c]);
                    let permutations = [[a, c, b], [b, a, c], [b, c, a], [c, a, b], [c, b, a]];
                    if permutations.iter().any(|x| tensor.get(x) != value) {
                        return Err(GroupError::NotSymmetric(format!(
                            "the anomaly tensor (at the indices {a}, {b}, {c})"
                        )));
                    }
                }
            }
        }
        let ranges: Vec<Range<usize>> = self
            .factors
            .iter()
            .map(|f| self.adjoint_range(f.name()).expect("a factor of the group"))
            .collect();
        let mut out = Vec::new();
        let nf = self.factors.len();
        for r in 0..nf {
            for s in r..nf {
                for t in s..nf {
                    let combination = [r, s, t];
                    let invariant = self.combination_invariant(combination, field)?;
                    let block = |x: &[usize]| {
                        tensor.get(&[
                            ranges[r].start + x[0],
                            ranges[s].start + x[1],
                            ranges[t].start + x[2],
                        ])
                    };
                    let shape = [ranges[r].len(), ranges[s].len(), ranges[t].len()];
                    let size: usize = shape.iter().product();
                    let first = (0..size)
                        .map(|k| unflatten(k, &shape))
                        .find(|x| invariant.get(x) != 0);
                    let coefficient = match &first {
                        Some(x) => field.div(block(x), invariant.get(x))?,
                        None => 0,
                    };
                    let names = combination.map(|k| self.factors[k].name().to_owned());
                    for flat in 0..size {
                        let x = unflatten(flat, &shape);
                        if block(&x) != field.mul(coefficient, invariant.get(&x)) {
                            return Err(GroupError::NotProportional(format!(
                                "the block {} of the tensor (a multiple of its invariant)",
                                names.join(" ")
                            )));
                        }
                    }
                    out.push(AnomalyResidue {
                        factors: names,
                        value: coefficient,
                    });
                }
            }
        }
        Ok(out)
    }

    /// The exact anomaly coefficients of a tensor (see
    /// [`GaugeGroup::anomaly_coefficient_residues`] for the decomposition),
    /// certified over several primes: `tensor(f)` computes the tensor in the
    /// field `f` (it is called for `field` and for further primes with the same
    /// roots), so that each coefficient is reconstructed by the Chinese
    /// remainder theorem and confirmed by one more prime, never from one
    /// prime alone. The error type is the caller's (`GroupError`, `SpecError`).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    /// use feynkit_renorm::groups::{GaugeFactor, GaugeGroup, GroupError, Rep};
    /// use symbolica::domains::rational::Rational;
    ///
    /// let field = PrimeField::standard();
    /// let group = GaugeGroup::new(vec![
    ///     GaugeFactor::new("G", "SU(3)", "g_s")?,
    ///     GaugeFactor::new("B", "U(1)", "gp")?,
    /// ])?;
    /// let up = [Rep::Fundamental, Rep::Charge(Rational::new(2, 3))];
    /// let coefficients = group.anomaly_coefficients(|f| group.anomaly_trace(&up, f), &field)?;
    /// let value = |c: &str| coefficients.iter().find(|x| x.factors.join(" ") == c).unwrap().value.clone();
    /// assert_eq!(value("G G G"), Rational::new(1, 2)); // Tr_F(T {T, T}) = d/2
    /// assert_eq!(value("G G B"), Rational::new(2, 3)); // 2 q Tr(T T) = q delta
    /// assert_eq!(value("B B B"), Rational::new(16, 9)); // 2 q^3 dim
    /// // a charge 1/41: 2 q^3 = 2/68921 is beyond one prime's bound and still exact
    /// let lone = GaugeGroup::new(vec![GaugeFactor::new("B", "U(1)", "gp")?])?;
    /// let q = [Rep::Charge(Rational::new(1, 41))];
    /// let bbb = lone.anomaly_coefficients(|f| lone.anomaly_trace(&q, f), &field)?;
    /// assert_eq!(bbb[0].value, Rational::new(2, 68_921));
    /// # Ok::<(), GroupError>(())
    /// ```
    pub fn anomaly_coefficients<E>(
        &self,
        mut tensor: impl FnMut(&PrimeField) -> Result<FieldArray, E>,
        field: &PrimeField,
    ) -> Result<Vec<AnomalyCoefficient>, E>
    where
        E: From<GroupError> + From<ExactError>,
    {
        let mut names = Vec::new();
        let values = certified(field, &self.factors, |f| {
            let residues = self.anomaly_coefficient_residues(&tensor(f)?, f)?;
            names = residues.iter().map(|x| x.factors.clone()).collect();
            Ok::<_, E>(residues.into_iter().map(|x| x.value).collect())
        })?;
        Ok(names
            .into_iter()
            .zip(values)
            .map(|(factors, value)| AnomalyCoefficient { factors, value })
            .collect())
    }

    /// The invariant tensor of a combination of factors (see
    /// [`GaugeGroup::anomaly_coefficients`]), on the block of the combination.
    fn combination_invariant(
        &self,
        combination: [usize; 3],
        field: &PrimeField,
    ) -> Result<FieldArray, GroupError> {
        let factors = combination.map(|k| &self.factors[k]);
        let shape = factors.map(GaugeFactor::dim_adjoint);
        let abelian = factors.map(GaugeFactor::is_abelian);
        let [r, s, t] = combination;
        Ok(match abelian {
            [true, true, true] => FieldArray::from_fn(&shape, |_| 1),
            [false, false, false] if r == s && s == t => {
                SpecialUnitary::new(factors[0].n()).d_tensor(field)?
            }
            // two indices of one non-abelian factor and one abelian index, in any position
            [false, false, true] if r == s => {
                FieldArray::from_fn(&shape, |x| (x[0] == x[1]) as u64)
            }
            [false, true, false] if r == t => {
                FieldArray::from_fn(&shape, |x| (x[0] == x[2]) as u64)
            }
            [true, false, false] if s == t => {
                FieldArray::from_fn(&shape, |x| (x[1] == x[2]) as u64)
            }
            _ => FieldArray::zeros(&shape),
        })
    }

    /// The group invariants of one multiplet (report eq:invariants), as
    /// coefficients of the squared couplings `g_r^2`: per factor the Dynkin index
    /// times the dimension of the other factors' representations
    /// (`Tr(T^a T^b) = S delta^{ab}` over all group components), and the
    /// Casimir (`sum_b T^b T^b = C 1`). Certified over several primes (module
    /// documentation).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::exact::PrimeField;
    /// use feynkit_renorm::groups::{GaugeFactor, GaugeGroup, Rep};
    /// use symbolica::domains::rational::Rational;
    ///
    /// let group = GaugeGroup::new(vec![
    ///     GaugeFactor::new("G", "SU(3)", "g_s")?,
    ///     GaugeFactor::new("W", "SU(2)", "g")?,
    /// ])?;
    /// let q = group.invariants(&[Rep::Fundamental, Rep::Fundamental], &PrimeField::standard())?;
    /// assert_eq!(q.dynkin, vec![Rational::from(1), Rational::new(3, 2)]);
    /// assert_eq!(q.casimir, vec![Rational::new(4, 3), Rational::new(3, 4)]);
    /// # Ok::<(), feynkit_renorm::groups::GroupError>(())
    /// ```
    pub fn invariants(
        &self,
        reps: &[Rep],
        field: &PrimeField,
    ) -> Result<MultipletInvariants, GroupError> {
        self.check_reps(reps)?;
        let dims = self
            .factors
            .iter()
            .zip(reps)
            .map(|(f, r)| f.rep_dim(r))
            .collect::<Result<Vec<_>, _>>()?;
        let others: Vec<i64> = (0..reps.len())
            .map(|r| {
                dims.iter()
                    .enumerate()
                    .filter(|(s, _)| *s != r)
                    .map(|(_, d)| *d as i64)
                    .product()
            })
            .collect();
        // all values of the multiplet in one certified reconstruction: S^(r), then C_2(R_r)
        let mut values = certified(field, &self.factors, |f| {
            let mut out = Vec::with_capacity(2 * reps.len());
            for (r, (factor, rep)) in self.factors.iter().zip(reps).enumerate() {
                out.push(f.mul(factor.dynkin_residue(rep, f)?, f.int(others[r])));
            }
            for (factor, rep) in self.factors.iter().zip(reps) {
                out.push(factor.casimir_residue(rep, f)?);
            }
            Ok::<_, GroupError>(out)
        })?;
        let casimir = values.split_off(reps.len());
        Ok(MultipletInvariants {
            dynkin: values,
            casimir,
        })
    }
}

/// The coefficient of an anomaly tensor on one combination of factors
/// ([`GaugeGroup::anomaly_coefficients`]).
///
/// # Examples
///
/// See [`GaugeGroup::anomaly_coefficients`].
///
/// ```
/// use feynkit_renorm::groups::AnomalyCoefficient;
/// use symbolica::domains::rational::Rational;
///
/// let c = AnomalyCoefficient { factors: ["B".into(), "B".into(), "B".into()], value: Rational::from(0) };
/// assert_eq!(c.factors.join(" "), "B B B");
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AnomalyCoefficient {
    /// The factors of the combination, in group order.
    pub factors: [String; 3],
    /// The coefficient of the combination's invariant tensor.
    pub value: Rational,
}

/// The coefficient of an anomaly tensor on one combination of factors in one
/// field, as a residue ([`GaugeGroup::anomaly_coefficient_residues`]).
///
/// # Examples
///
/// See [`GaugeGroup::anomaly_coefficient_residues`].
///
/// ```
/// use feynkit_renorm::groups::AnomalyResidue;
///
/// let c = AnomalyResidue { factors: ["B".into(), "B".into(), "B".into()], value: 0 };
/// assert_eq!(c.factors.join(" "), "B B B");
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AnomalyResidue {
    /// The factors of the combination, in group order.
    pub factors: [String; 3],
    /// The image of the coefficient of the combination's invariant tensor.
    pub value: u64,
}

/// The group invariants of one multiplet, per factor in group order, as
/// coefficients of `g_r^2` ([`GaugeGroup::invariants`]).
///
/// # Examples
///
/// See [`GaugeGroup::invariants`].
///
/// ```
/// use feynkit_renorm::groups::MultipletInvariants;
///
/// let none = MultipletInvariants { dynkin: vec![], casimir: vec![] };
/// assert!(none.dynkin.is_empty());
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MultipletInvariants {
    /// `S^(r) / g_r^2`: the Dynkin index of the factor times the dimension of
    /// the representations of the other factors.
    pub dynkin: Vec<Rational>,
    /// The contribution `C_2(R_r)` of each factor to `C / g_r^2`.
    pub casimir: Vec<Rational>,
}
