//! Exact rational functions of the regulator and truncated Laurent series.
//!
//! This module is pure: it depends on `symbolica` and `std` only, and on no
//! other Vakint item.
//!
//! # Purpose
//!
//! RustRed returns every reduction coefficient as a
//! `RationalPolynomial<IntegerRing, u16>` in the single variable `rustred::d`.
//! The symbolic route renders it as an `Atom`, substitutes `d -> 4 - 2 eps`
//! and lets `Atom::series` expand the product with the master values. Here
//! the same coefficient becomes a [`UniRatEps`] (two dense polynomials in
//! `eps` over `Q`, obtained by an exact affine substitution) and its Laurent
//! coefficients come from the triangular recurrence of
//! [`UniRatEps::checked_laurent`]: no `Atom` arithmetic, no `series`, no
//! derivative.
//!
//! # Exactness
//!
//! * `d = 4 - 2 eps` is an affine bijection of `Q[eps]`, so a numerator and
//!   denominator coprime in `Z[d]` stay coprime in `Q[eps]`: the valuation
//!   computed by [`UniRatEps::valuation`] is exact (no hidden cancellation).
//! * [`LaurentSeries`] carries the order `through` up to which every
//!   coefficient is known exactly; every product computes its own `through`
//!   from the exact valuations of its factors ([`multiply`]), so a truncated
//!   factor never leaks an unknown order into a "known" one.
//! * Lengths, shifts and exponents are checked: an expansion that would
//!   overflow or exceed [`UniRatEps::MAX_LAURENT_TERMS`] is refused instead
//!   of panicking or allocating without bound.
//!
//! # Normalisation
//!
//! `MATAD::finalize_reduced_masters` (`matad.rs`) multiplies by
//! `((i pi^((4-2eps)/2)) exp(-eps EulerGamma) exp(-logmUVmu-log_mu_sq)^eps)^L`
//! times the factor of `LoopNormalizationFactor::MSbar`
//! (`(2 pi)^(-4L) exp(eps L log_mu_sq) pi^(eps L) exp(eps L EulerGamma)`).
//! The exponents add exactly (table in [`MsbarNormalization::factor_table`]):
//! `N_L(eps) = (i / (16 pi^2))^L * exp(-L eps ell)`, with
//! `ell = log(muv_sq / mu_r_sq)` (the `logmUVmu` substitution of
//! `finalize_reduced_masters`). Any additional overall sign chosen by a
//! caller (for instance a `(-1)^L` applied to the numerator before Vakint is
//! called) is not part of it.
//!
//! # Vocabulary
//!
//! The transcendental constants are not re-implemented. A [`ConstantBasis`]
//! interns opaque `Atom`s (for instance per-order master values produced by
//! Vakint's own finalisation, so that every spelling is Vakint's), plus the
//! constant `1`. [`ConstantCombination`] is a `Q`-linear combination of
//! `basis atom x ell^n` monomials; [`emit`] writes it back as an expanded
//! `Atom`.

use std::collections::BTreeMap;
use std::fmt;

use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::domains::integer::IntegerRing;
use symbolica::domains::rational::Rational;
use symbolica::domains::rational_polynomial::RationalPolynomial;
use symbolica::poly::PolyVariable;
use symbolica::poly::polynomial::MultivariatePolynomial;

/// RustRed's coefficient type (`rustred::algebra::Coefficient`).
pub type RustRedCoefficient = RationalPolynomial<IntegerRing, u16>;

/// Why an exact conversion or expansion was refused. Every refusal makes the
/// caller decline the fast path (the legacy path then runs unchanged).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum LaurentError {
    /// The coefficient depends on a variable other than the dimension.
    ForeignVariable(String),
    /// A zero denominator.
    ZeroDenominator,
    /// An atom that is not a rational function of the regulator.
    NotRationalInEpsilon(String),
    /// A power with a non-integer or too large exponent.
    UnsupportedExponent(String),
    /// A sum or product whose reduced numerator or denominator degree exceeds
    /// [`MAX_RATIONAL_DEGREE`].
    DegreeOverflow,
    /// A power of `ell` was emitted without the `ell` atom.
    MissingLogAtom,
    /// An order, shift or length left the representable range, or a series
    /// would hold more than [`UniRatEps::MAX_LAURENT_TERMS`] coefficients.
    OrderOverflow,
}

impl fmt::Display for LaurentError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ForeignVariable(v) => write!(f, "coefficient depends on {v}, not only on d"),
            Self::ZeroDenominator => write!(f, "zero denominator"),
            Self::NotRationalInEpsilon(a) => {
                write!(f, "not a rational function of the regulator: {a}")
            }
            Self::UnsupportedExponent(a) => write!(f, "unsupported exponent in {a}"),
            Self::DegreeOverflow => {
                write!(f, "rational function of degree above {MAX_RATIONAL_DEGREE}")
            }
            Self::MissingLogAtom => write!(f, "a log power without its log atom"),
            Self::OrderOverflow => write!(f, "Laurent order or length out of range"),
        }
    }
}

impl std::error::Error for LaurentError {}

/// The largest exponent the parser expands (`x^n`, `|n| <= MAX_PARSED_POWER`).
pub const MAX_PARSED_POWER: i64 = 64;

/// The largest numerator or denominator degree of a [`UniRatEps`] built by
/// [`UniRatEps::pow`], [`UniRatEps::checked_add`], [`UniRatEps::checked_mul`]
/// or [`UniRatEps::from_atom`]: nested powers such as `((1+eps)^64)^64`, and
/// sums or products of many accepted factors, are refused instead of expanded.
pub const MAX_RATIONAL_DEGREE: usize = 1024;

// ---------------------------------------------------------------------------
// Dense univariate polynomials over Q
// ---------------------------------------------------------------------------

/// A polynomial in `eps` over `Q`, dense: `c[k]` multiplies `eps^k`. No
/// trailing zero is stored, so the zero polynomial is the empty vector.
#[derive(Clone, Debug, PartialEq, Eq, Hash, Default)]
pub struct UniPoly {
    c: Vec<Rational>,
}

impl UniPoly {
    pub fn zero() -> Self {
        Self { c: Vec::new() }
    }

    pub fn one() -> Self {
        Self::constant(Rational::one())
    }

    pub fn constant(value: Rational) -> Self {
        Self::from_coefficients(vec![value])
    }

    /// `eps`.
    pub fn epsilon() -> Self {
        Self::monomial(Rational::one(), 1)
    }

    /// `value * eps^power` (the zero polynomial for a zero `value`).
    pub fn monomial(value: Rational, power: usize) -> Self {
        if value.is_zero() {
            return Self::zero();
        }
        let mut c = vec![Rational::zero(); power + 1];
        c[power] = value;
        Self::from_coefficients(c)
    }

    /// From dense coefficients (`c[k]` multiplies `eps^k`), trailing zeros
    /// removed.
    pub fn from_coefficients(mut c: Vec<Rational>) -> Self {
        while c.last().is_some_and(Rational::is_zero) {
            c.pop();
        }
        Self { c }
    }

    pub fn coefficients(&self) -> &[Rational] {
        &self.c
    }

    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    /// The degree, `None` for zero.
    pub fn degree(&self) -> Option<usize> {
        self.c.len().checked_sub(1)
    }

    /// The lowest power with a non-zero coefficient, `None` for zero.
    pub fn valuation(&self) -> Option<usize> {
        self.c.iter().position(|x| !x.is_zero())
    }

    /// The coefficient of `eps^k` (zero beyond the degree).
    pub fn coefficient(&self, k: usize) -> Rational {
        self.c.get(k).cloned().unwrap_or_else(Rational::zero)
    }

    pub fn add(&self, other: &Self) -> Self {
        let n = self.c.len().max(other.c.len());
        let mut c = Vec::with_capacity(n);
        for k in 0..n {
            match (self.c.get(k), other.c.get(k)) {
                (Some(a), Some(b)) => c.push(a + b),
                (Some(a), None) => c.push(a.clone()),
                (None, Some(b)) => c.push(b.clone()),
                (None, None) => unreachable!(),
            }
        }
        Self::from_coefficients(c)
    }

    pub fn neg(&self) -> Self {
        Self {
            c: self.c.iter().map(|x| x.clone().neg()).collect(),
        }
    }

    pub fn sub(&self, other: &Self) -> Self {
        self.add(&other.neg())
    }

    pub fn scale(&self, factor: &Rational) -> Self {
        if factor.is_zero() {
            return Self::zero();
        }
        Self {
            c: self.c.iter().map(|x| x * factor).collect(),
        }
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut c = vec![Rational::zero(); self.c.len() + other.c.len() - 1];
        for (i, a) in self.c.iter().enumerate() {
            if a.is_zero() {
                continue;
            }
            for (j, b) in other.c.iter().enumerate() {
                if !b.is_zero() {
                    c[i + j] += &(a * b);
                }
            }
        }
        Self::from_coefficients(c)
    }

    pub fn pow(&self, exponent: u32) -> Self {
        let mut result = Self::one();
        let mut base = self.clone();
        let mut e = exponent;
        while e > 0 {
            if e & 1 == 1 {
                result = result.mul(&base);
            }
            e >>= 1;
            if e > 0 {
                base = base.mul(&base);
            }
        }
        result
    }

    /// Division with remainder over `Q` (`other` non-zero).
    pub fn div_rem(&self, other: &Self) -> Result<(Self, Self), LaurentError> {
        let Some(dd) = other.degree() else {
            return Err(LaurentError::ZeroDenominator);
        };
        let lead_inv = other.c[dd].inv();
        let mut rem = self.c.clone();
        let mut quo = vec![Rational::zero(); self.c.len().saturating_sub(dd).max(1)];
        while rem.len() > dd && !rem.is_empty() {
            let top = rem.len() - 1;
            let factor = &rem[top] * &lead_inv;
            if !factor.is_zero() {
                let shift = top - dd;
                for (j, b) in other.c.iter().enumerate() {
                    if !b.is_zero() {
                        rem[shift + j] -= &(&factor * b);
                    }
                }
                quo[shift] = factor;
            }
            rem.pop();
            while rem.last().is_some_and(Rational::is_zero) {
                rem.pop();
            }
        }
        Ok((Self::from_coefficients(quo), Self::from_coefficients(rem)))
    }

    /// The monic greatest common divisor over `Q` (zero only for two zeros).
    pub fn gcd(&self, other: &Self) -> Self {
        let (mut a, mut b) = (self.clone(), other.clone());
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b).expect("b is non-zero");
            a = b;
            b = r;
        }
        match a.degree() {
            Some(d) => {
                let inv = a.c[d].inv();
                a.scale(&inv)
            }
            None => a,
        }
    }

    /// `p(a + b eps)`, by Horner's rule.
    pub fn compose_affine(&self, a: &Rational, b: &Rational) -> Self {
        let inner = Self::from_coefficients(vec![a.clone(), b.clone()]);
        let mut out = Self::zero();
        for coefficient in self.c.iter().rev() {
            out = out.mul(&inner).add(&Self::constant(coefficient.clone()));
        }
        out
    }

    pub fn evaluate(&self, x: &Rational) -> Rational {
        let mut out = Rational::zero();
        for coefficient in self.c.iter().rev() {
            out = &(&out * x) + coefficient;
        }
        out
    }

    /// The polynomial as an `Atom` in `eps` (tests and diagnostics).
    pub fn to_atom(&self, eps: Symbol) -> Atom {
        let terms: Vec<Atom> = self
            .c
            .iter()
            .enumerate()
            .filter(|(_, x)| !x.is_zero())
            .map(|(k, x)| Atom::num(x.clone()) * Atom::var(eps).pow(Atom::num(k as i64)))
            .collect();
        Atom::sum(terms)
    }
}

// ---------------------------------------------------------------------------
// Rational functions of eps
// ---------------------------------------------------------------------------

/// An exact rational function `num(eps) / den(eps)` over `Q`, `den != 0`.
/// Products and sums are not reduced automatically; [`UniRatEps::reduced`]
/// divides out the gcd.
#[derive(Clone, Debug)]
pub struct UniRatEps {
    num: UniPoly,
    den: UniPoly,
}

impl PartialEq for UniRatEps {
    /// Equality of the rational functions (cross-multiplication).
    fn eq(&self, other: &Self) -> bool {
        self.num.mul(&other.den) == other.num.mul(&self.den)
    }
}

impl UniRatEps {
    pub fn new(num: UniPoly, den: UniPoly) -> Result<Self, LaurentError> {
        if den.is_zero() {
            return Err(LaurentError::ZeroDenominator);
        }
        Ok(Self { num, den })
    }

    pub fn zero() -> Self {
        Self {
            num: UniPoly::zero(),
            den: UniPoly::one(),
        }
    }

    pub fn one() -> Self {
        Self::constant(Rational::one())
    }

    pub fn constant(value: Rational) -> Self {
        Self {
            num: UniPoly::constant(value),
            den: UniPoly::one(),
        }
    }

    pub fn from_poly(num: UniPoly) -> Self {
        Self {
            num,
            den: UniPoly::one(),
        }
    }

    /// `eps^power`, refused when `|power|` exceeds
    /// [`Self::MAX_LAURENT_TERMS`] (a dense monomial of that degree).
    pub fn epsilon_power(power: i64) -> Result<Self, LaurentError> {
        let degree = usize::try_from(power.unsigned_abs())
            .ok()
            .filter(|degree| *degree <= Self::MAX_LAURENT_TERMS)
            .ok_or(LaurentError::OrderOverflow)?;
        let monomial = UniPoly::monomial(Rational::one(), degree);
        Ok(if power >= 0 {
            Self::from_poly(monomial)
        } else {
            Self {
                num: UniPoly::one(),
                den: monomial,
            }
        })
    }

    pub fn numerator(&self) -> &UniPoly {
        &self.num
    }

    pub fn denominator(&self) -> &UniPoly {
        &self.den
    }

    pub fn is_zero(&self) -> bool {
        self.num.is_zero()
    }

    /// A RustRed coefficient (a rational function of `d` alone) with
    /// `d = 4 - 2 eps` substituted exactly. `d` is the coefficient context's
    /// dimension symbol (`rustred::d`, Vakint's `S.rustred_dimension`). A
    /// coefficient with another variable of non-zero degree is refused.
    pub fn from_rustred_coefficient(
        coefficient: &RustRedCoefficient,
        d: Symbol,
    ) -> Result<Self, LaurentError> {
        let num = polynomial_in_d_at_physical_dimension(&coefficient.numerator, d)?;
        let den = polynomial_in_d_at_physical_dimension(&coefficient.denominator, d)?;
        Self::new(num, den)
    }

    pub fn add(&self, other: &Self) -> Self {
        if self.den == other.den {
            return Self {
                num: self.num.add(&other.num),
                den: self.den.clone(),
            };
        }
        Self {
            num: self.num.mul(&other.den).add(&other.num.mul(&self.den)),
            den: self.den.mul(&other.den),
        }
    }

    pub fn neg(&self) -> Self {
        Self {
            num: self.num.neg(),
            den: self.den.clone(),
        }
    }

    pub fn mul(&self, other: &Self) -> Self {
        Self {
            num: self.num.mul(&other.num),
            den: self.den.mul(&other.den),
        }
    }

    /// `self + other`, [`Self::reduced`], refused when its numerator or
    /// denominator degree exceeds [`MAX_RATIONAL_DEGREE`]. With operands
    /// within the limit, the unreduced intermediate stays below twice it.
    pub fn checked_add(&self, other: &Self) -> Result<Self, LaurentError> {
        self.add(other).reduced().within_degree_limit()
    }

    /// `self * other`, [`Self::reduced`], refused like [`Self::checked_add`].
    pub fn checked_mul(&self, other: &Self) -> Result<Self, LaurentError> {
        self.mul(other).reduced().within_degree_limit()
    }

    fn within_degree_limit(self) -> Result<Self, LaurentError> {
        if self.num.degree().max(self.den.degree()).unwrap_or(0) > MAX_RATIONAL_DEGREE {
            return Err(LaurentError::DegreeOverflow);
        }
        Ok(self)
    }

    pub fn scale(&self, factor: &Rational) -> Self {
        Self {
            num: self.num.scale(factor),
            den: self.den.clone(),
        }
    }

    pub fn inv(&self) -> Result<Self, LaurentError> {
        Self::new(self.den.clone(), self.num.clone())
    }

    /// `self^exponent`, refused when a degree would exceed
    /// [`MAX_RATIONAL_DEGREE`] or a negative power divides by zero.
    pub fn pow(&self, exponent: i64) -> Result<Self, LaurentError> {
        let e = u32::try_from(exponent.unsigned_abs())
            .map_err(|_| LaurentError::UnsupportedExponent(exponent.to_string()))?;
        if self.is_zero() {
            return match exponent {
                0 => Ok(Self::one()),
                1.. => Ok(Self::zero()),
                _ => Err(LaurentError::ZeroDenominator),
            };
        }
        let degree = self.num.degree().max(self.den.degree()).unwrap_or(0);
        if degree
            .checked_mul(e as usize)
            .is_none_or(|degree| degree > MAX_RATIONAL_DEGREE)
        {
            return Err(LaurentError::UnsupportedExponent(exponent.to_string()));
        }
        let p = Self {
            num: self.num.pow(e),
            den: self.den.pow(e),
        };
        if exponent >= 0 { Ok(p) } else { p.inv() }
    }

    /// The same function with the gcd divided out and a monic denominator.
    pub fn reduced(&self) -> Self {
        if self.num.is_zero() {
            return Self::zero();
        }
        let g = self.num.gcd(&self.den);
        let (num, _) = self.num.div_rem(&g).expect("gcd is non-zero");
        let (den, _) = self.den.div_rem(&g).expect("gcd is non-zero");
        let d = den.degree().expect("denominator is non-zero");
        let inv = den.coefficients()[d].inv();
        Self {
            num: num.scale(&inv),
            den: den.scale(&inv),
        }
    }

    /// The exact valuation in `eps` (`None` for zero).
    pub fn valuation(&self) -> Option<i64> {
        let vn = i64::try_from(self.num.valuation()?).ok()?;
        let vd = i64::try_from(self.den.valuation().expect("denominator is non-zero")).ok()?;
        vn.checked_sub(vd)
    }

    /// Maximum number of Laurent orders materialized by [`Self::checked_laurent`].
    pub const MAX_LAURENT_TERMS: usize = 1_000_000;

    /// Fallible Laurent expansion at `eps = 0`, every order through `through`
    /// (inclusive) exact. Returns `None` on length overflow or when
    /// the requested expansion exceeds [`Self::MAX_LAURENT_TERMS`] rather than
    /// panicking or attempting an unbounded allocation.
    pub fn checked_laurent(&self, through: i64) -> Option<LaurentSeries<Rational>> {
        let Some(vn) = self.num.valuation() else {
            return Some(LaurentSeries::zero(through));
        };
        let vd = self.den.valuation().expect("denominator is non-zero");
        let start = i64::try_from(vn)
            .ok()?
            .checked_sub(i64::try_from(vd).ok()?)?;
        if through < start {
            return Some(LaurentSeries::zero(through));
        }
        let count = through
            .checked_sub(start)
            .and_then(|d| d.checked_add(1))
            .and_then(|c| usize::try_from(c).ok())?;
        if count > Self::MAX_LAURENT_TERMS {
            return None;
        }
        let n = &self.num.coefficients()[vn..];
        let q = &self.den.coefficients()[vd..];
        let q0_inv = q[0].inv();
        let mut c: Vec<Rational> = Vec::with_capacity(count);
        for j in 0..count {
            let mut value = n.get(j).cloned().unwrap_or_else(Rational::zero);
            for i in 1..=j.min(q.len() - 1) {
                if !q[i].is_zero() && !c[j - i].is_zero() {
                    value -= &(&q[i] * &c[j - i]);
                }
            }
            c.push(&value * &q0_inv);
        }
        Some(LaurentSeries::from_parts(start, c, through))
    }

    /// The Laurent expansion at `eps = 0`, every order through `through`
    /// (inclusive) exact. Panics only if `through - valuation + 1` overflows
    /// or exceeds [`Self::MAX_LAURENT_TERMS`]; production paths should use
    /// [`Self::checked_laurent`].
    pub fn laurent(&self, through: i64) -> LaurentSeries<Rational> {
        self.checked_laurent(through)
            .expect("Laurent expansion length overflow")
    }

    /// The rational function as an `Atom` `num / den` in `eps` (tests and
    /// diagnostics; production emission goes through [`emit`]).
    pub fn to_atom(&self, eps: Symbol) -> Atom {
        self.num.to_atom(eps) / self.den.to_atom(eps)
    }

    /// Parse an `Atom` that is a rational function of the regulator. Every
    /// symbol of `epsilons` stands for the same `eps` (Vakint's
    /// `settings.epsilon_symbol` and its internal `ep`). Accepted: exact
    /// rational numbers, the regulator symbols, sums, products and integer
    /// powers (`|n| <= MAX_PARSED_POWER`). Refused: every other symbol or
    /// function, floats, complex numbers.
    pub fn from_atom(view: AtomView<'_>, epsilons: &[Symbol]) -> Result<Self, LaurentError> {
        let refuse = || LaurentError::NotRationalInEpsilon(view.to_canonical_string());
        match view {
            AtomView::Num(_) => {
                let q = Rational::try_from(view).map_err(|_| refuse())?;
                Ok(Self::constant(q))
            }
            AtomView::Var(v) => {
                if epsilons.contains(&v.get_symbol()) {
                    Ok(Self::from_poly(UniPoly::epsilon()))
                } else {
                    Err(refuse())
                }
            }
            AtomView::Add(sum) => sum.iter().try_fold(Self::zero(), |out, term| {
                out.checked_add(&Self::from_atom(term, epsilons)?)
            }),
            AtomView::Mul(product) => product.iter().try_fold(Self::one(), |out, factor| {
                out.checked_mul(&Self::from_atom(factor, epsilons)?)
            }),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let n = match exponent {
                    AtomView::Num(_) => Rational::try_from(exponent)
                        .ok()
                        .filter(Rational::is_integer)
                        .and_then(|q| q.numerator_ref().to_i64()),
                    _ => None,
                }
                .filter(|n| n.unsigned_abs() <= MAX_PARSED_POWER as u64)
                .ok_or_else(|| LaurentError::UnsupportedExponent(view.to_canonical_string()))?;
                Self::from_atom(base, epsilons)?.pow(n).map(|p| p.reduced())
            }
            _ => Err(refuse()),
        }
    }
}

/// A polynomial of a RustRed coefficient (numerator or denominator) at
/// `d = 4 - 2 eps`.
fn polynomial_in_d_at_physical_dimension(
    polynomial: &MultivariatePolynomial<IntegerRing, u16>,
    d: Symbol,
) -> Result<UniPoly, LaurentError> {
    let variables = polynomial.get_vars_ref();
    let nvars = polynomial.nvars();
    let d_index = variables
        .iter()
        .position(|variable| matches!(variable, PolyVariable::Symbol(s) if *s == d));
    // (4 - 2 eps)^e, built on demand
    let base = UniPoly::from_coefficients(vec![Rational::from(4), Rational::from(-2)]);
    let mut powers = vec![UniPoly::one()];
    let mut out = UniPoly::zero();
    for (term, coefficient) in polynomial.coefficients.iter().enumerate() {
        let exponents = &polynomial.exponents[term * nvars..(term + 1) * nvars];
        let mut degree = 0usize;
        for (index, exponent) in exponents.iter().enumerate() {
            if Some(index) == d_index {
                degree = *exponent as usize;
            } else if *exponent != 0 {
                return Err(LaurentError::ForeignVariable(format!(
                    "{:?}",
                    variables[index]
                )));
            }
        }
        while powers.len() <= degree {
            let next = powers.last().expect("non-empty").mul(&base);
            powers.push(next);
        }
        out = out.add(&powers[degree].scale(&Rational::from(coefficient.clone())));
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
// Truncated Laurent series
// ---------------------------------------------------------------------------

/// The coefficient ring (or module over `Q`) of a [`LaurentSeries`].
pub trait LaurentCoefficient: Clone + fmt::Debug {
    fn zero_value() -> Self;
    fn is_zero_value(&self) -> bool;
    fn add_assign_value(&mut self, other: &Self);
    /// `self * factor`.
    fn scaled(&self, factor: &Rational) -> Self;
}

impl LaurentCoefficient for Rational {
    fn zero_value() -> Self {
        Rational::zero()
    }
    fn is_zero_value(&self) -> bool {
        self.is_zero()
    }
    fn add_assign_value(&mut self, other: &Self) {
        *self += other;
    }
    fn scaled(&self, factor: &Rational) -> Self {
        self * factor
    }
}

/// A Laurent series in `eps` known exactly through the order `through`:
/// `coefficients[i]` multiplies `eps^(start + i)`; every order below `start`
/// and every order between the last stored one and `through` is zero; the
/// orders above `through` are unknown. Invariant:
/// `start + coefficients.len() - 1 <= through`.
#[derive(Clone, Debug)]
pub struct LaurentSeries<T> {
    start: i64,
    coefficients: Vec<T>,
    through: i64,
}

/// The number of orders from `start` through `through` inclusive (zero when
/// `through < start`), refused beyond [`UniRatEps::MAX_LAURENT_TERMS`].
fn checked_span(start: i64, through: i64) -> Result<usize, LaurentError> {
    if through < start {
        return Ok(0);
    }
    usize::try_from(through.abs_diff(start))
        .ok()
        .and_then(|span| span.checked_add(1))
        .filter(|count| *count <= UniRatEps::MAX_LAURENT_TERMS)
        .ok_or(LaurentError::OrderOverflow)
}

/// `order - start` as an index, for `start <= order` (callers guarantee it).
fn offset(order: i64, start: i64) -> usize {
    debug_assert!(start <= order);
    usize::try_from(order.abs_diff(start)).expect("offset within a stored series")
}

impl<T: LaurentCoefficient> LaurentSeries<T> {
    /// Zero, known through `through`.
    pub fn zero(through: i64) -> Self {
        Self {
            start: through.saturating_add(1),
            coefficients: Vec::new(),
            through,
        }
    }

    /// From parts; coefficients past `through` are dropped.
    pub fn from_parts(start: i64, mut coefficients: Vec<T>, through: i64) -> Self {
        let keep = if through < start {
            0
        } else {
            usize::try_from(through.abs_diff(start))
                .unwrap_or(usize::MAX)
                .saturating_add(1)
        };
        coefficients.truncate(keep);
        let mut series = Self {
            start,
            coefficients,
            through,
        };
        series.trim();
        series
    }

    /// A constant (valuation 0, or zero), known to every order up to
    /// `through`.
    pub fn constant(value: T, through: i64) -> Self {
        Self::from_parts(0, vec![value], through)
    }

    pub fn through(&self) -> i64 {
        self.through
    }

    /// The coefficient of `eps^order`: `None` when the order is unknown.
    pub fn coefficient(&self, order: i64) -> Option<T> {
        if order > self.through {
            return None;
        }
        if order < self.start {
            return Some(T::zero_value());
        }
        Some(
            self.coefficients
                .get(offset(order, self.start))
                .cloned()
                .unwrap_or_else(T::zero_value),
        )
    }

    /// The exact valuation: the lowest order with a non-zero coefficient,
    /// `None` when the series vanishes through `through`.
    pub fn valuation(&self) -> Option<i64> {
        self.terms().next().map(|(order, _)| order)
    }

    /// A lower bound of the valuation that is exact when the series does not
    /// vanish through `through` (else `through + 1`, saturated).
    pub fn valuation_bound(&self) -> i64 {
        self.valuation()
            .unwrap_or_else(|| self.through.saturating_add(1))
    }

    /// The non-zero coefficients, in increasing order. Stored orders never
    /// exceed `through`, so they are representable.
    pub fn terms(&self) -> impl Iterator<Item = (i64, &T)> {
        let start = self.start;
        self.coefficients
            .iter()
            .enumerate()
            .filter(|(_, c)| !c.is_zero_value())
            .map(move |(i, c)| {
                let i = i64::try_from(i).expect("stored length fits i64");
                (start + i, c)
            })
    }

    /// Drop leading and trailing zero coefficients.
    pub fn trim(&mut self) {
        while self.coefficients.last().is_some_and(T::is_zero_value) {
            self.coefficients.pop();
        }
        let lead = self
            .coefficients
            .iter()
            .position(|c| !c.is_zero_value())
            .unwrap_or(self.coefficients.len());
        if lead == self.coefficients.len() {
            self.coefficients.clear();
            self.start = self.through.saturating_add(1);
        } else if lead > 0 {
            self.coefficients.drain(..lead);
            self.start += i64::try_from(lead).expect("stored length fits i64");
        }
    }

    /// Forget every order above `through` (never raises the known order).
    pub fn truncate(&mut self, through: i64) {
        if through >= self.through {
            return;
        }
        self.through = through;
        let keep = if through < self.start {
            0
        } else {
            offset(through, self.start).saturating_add(1)
        };
        self.coefficients.truncate(keep);
        self.trim();
    }

    /// `eps^n` times the series; `None` when an order leaves `i64`.
    pub fn checked_shifted(&self, n: i64) -> Option<Self> {
        let through = self.through.checked_add(n)?;
        let start = if self.coefficients.is_empty() {
            through.saturating_add(1)
        } else {
            self.start.checked_add(n)?
        };
        Some(Self {
            start,
            coefficients: self.coefficients.clone(),
            through,
        })
    }

    pub fn scaled(&self, factor: &Rational) -> Self {
        let mut out = Self {
            start: self.start,
            coefficients: self.coefficients.iter().map(|c| c.scaled(factor)).collect(),
            through: self.through,
        };
        out.trim();
        out
    }

    /// `self += other`; the sum is known through the lower `through`.
    /// Refused (and `self` left unchanged) when the merged span of non-zero
    /// orders would exceed [`UniRatEps::MAX_LAURENT_TERMS`].
    pub fn add_assign(&mut self, other: &Self) -> Result<(), LaurentError> {
        let through = self.through.min(other.through);
        let other_terms: Vec<(i64, T)> = other
            .terms()
            .filter(|(k, _)| *k <= through)
            .map(|(k, c)| (k, c.clone()))
            .collect();
        let mut own = self.clone();
        own.truncate(through);
        let (Some(first), Some(last)) = (other_terms.first(), other_terms.last()) else {
            *self = own;
            return Ok(());
        };
        let (low, high) = match (own.terms().next(), own.terms().last()) {
            (Some((own_low, _)), Some((own_high, _))) => {
                (own_low.min(first.0), own_high.max(last.0))
            }
            _ => (first.0, last.0),
        };
        let mut merged = vec![T::zero_value(); checked_span(low, high)?];
        for (k, c) in own.terms() {
            merged[offset(k, low)] = c.clone();
        }
        for (k, c) in &other_terms {
            merged[offset(*k, low)].add_assign_value(c);
        }
        *self = Self::from_parts(low, merged, through);
        Ok(())
    }
}

/// `a * b` for a scalar series `a` and a series `b` over any coefficient
/// module. Known through `min(a.through + v(b), b.through + v(a))` with the
/// exact valuations `v` (or `through + 1` for a factor that vanishes through
/// its known order): no unknown order of either factor reaches a known
/// order of the product. Refused when an order leaves `i64` or the product
/// would hold more than [`UniRatEps::MAX_LAURENT_TERMS`] coefficients.
pub fn multiply<T: LaurentCoefficient>(
    a: &LaurentSeries<Rational>,
    b: &LaurentSeries<T>,
) -> Result<LaurentSeries<T>, LaurentError> {
    let va = a.valuation_bound();
    let vb = b.valuation_bound();
    let through = a
        .through
        .checked_add(vb)
        .zip(b.through.checked_add(va))
        .map(|(x, y)| x.min(y))
        .ok_or(LaurentError::OrderOverflow)?;
    let start = va.checked_add(vb).ok_or(LaurentError::OrderOverflow)?;
    if through < start {
        return Ok(LaurentSeries::zero(through));
    }
    let mut c = vec![T::zero_value(); checked_span(start, through)?];
    for (i, ai) in a.terms() {
        // `i + vb <= i + j` for every stored `j`: stop once nothing can land
        if i.checked_add(vb).is_none_or(|lowest| lowest > through) {
            break;
        }
        for (j, bj) in b.terms() {
            let Some(k) = i.checked_add(j).filter(|k| *k <= through) else {
                break;
            };
            c[offset(k, start)].add_assign_value(&bj.scaled(ai));
        }
    }
    Ok(LaurentSeries::from_parts(start, c, through))
}

// ---------------------------------------------------------------------------
// Opaque transcendental constants
// ---------------------------------------------------------------------------

/// Interned opaque constants. Id `0` is the constant `1`.
#[derive(Clone, Debug)]
pub struct ConstantBasis {
    atoms: Vec<Atom>,
    index: BTreeMap<Atom, u32>,
}

impl Default for ConstantBasis {
    fn default() -> Self {
        Self::new()
    }
}

impl ConstantBasis {
    pub const ONE: u32 = 0;

    pub fn new() -> Self {
        let one = Atom::num(1);
        let mut index = BTreeMap::new();
        index.insert(one.clone(), Self::ONE);
        Self {
            atoms: vec![one],
            index,
        }
    }

    /// The id of `atom`, interned on first use. The atom is stored as
    /// given (the caller passes Vakint's own normalised spelling). `None`
    /// once the ids are exhausted.
    pub fn intern(&mut self, atom: Atom) -> Option<u32> {
        if let Some(id) = self.index.get(&atom) {
            return Some(*id);
        }
        let id = u32::try_from(self.atoms.len()).ok()?;
        self.index.insert(atom.clone(), id);
        self.atoms.push(atom);
        Some(id)
    }

    pub fn atom(&self, id: u32) -> &Atom {
        &self.atoms[id as usize]
    }

    pub fn len(&self) -> usize {
        self.atoms.len()
    }

    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }
}

/// A `Q`-linear combination of `constant(id) * ell^n`, keyed by `(id, n)`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ConstantCombination {
    terms: BTreeMap<(u32, u32), Rational>,
}

impl ConstantCombination {
    /// `1 * constant(id)`.
    pub fn constant(id: u32) -> Self {
        let mut terms = BTreeMap::new();
        terms.insert((id, 0), Rational::one());
        Self { terms }
    }

    /// `q * constant(id) * ell^n`.
    pub fn term(id: u32, log_power: u32, q: Rational) -> Self {
        let mut terms = BTreeMap::new();
        if !q.is_zero() {
            terms.insert((id, log_power), q);
        }
        Self { terms }
    }

    /// The same combination times `ell^n`; `None` when a log power leaves
    /// `u32`.
    pub fn times_log_power(&self, n: u32) -> Option<Self> {
        let mut terms = BTreeMap::new();
        for ((id, p), q) in &self.terms {
            terms.insert((*id, p.checked_add(n)?), q.clone());
        }
        Some(Self { terms })
    }

    pub fn terms(&self) -> impl Iterator<Item = (u32, u32, &Rational)> {
        self.terms.iter().map(|((id, p), q)| (*id, *p, q))
    }
}

impl LaurentCoefficient for ConstantCombination {
    fn zero_value() -> Self {
        Self::default()
    }
    fn is_zero_value(&self) -> bool {
        self.terms.is_empty()
    }
    fn add_assign_value(&mut self, other: &Self) {
        for (key, q) in &other.terms {
            let entry = self.terms.entry(*key).or_insert_with(Rational::zero);
            *entry += q;
            if entry.is_zero() {
                self.terms.remove(key);
            }
        }
    }
    fn scaled(&self, factor: &Rational) -> Self {
        if factor.is_zero() {
            return Self::default();
        }
        Self {
            terms: self
                .terms
                .iter()
                .map(|(key, q)| (*key, q * factor))
                .collect(),
        }
    }
}

// ---------------------------------------------------------------------------
// MSbar normalisation, pre-cancelled
// ---------------------------------------------------------------------------

/// The per-loop factor of one Vakint integral at MSbar normalisation, after
/// the exact cancellation of the MATAD stage against the MSbar factor:
/// `N_L(eps) = (i / (16 pi^2))^L exp(-L eps ell)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MsbarNormalization {
    pub loops: u32,
}

/// One factor of the MATAD x MSbar product, per loop, as exponents:
/// `coefficient * pi^(pi0 + pi1 eps) * exp(eps * (g * EulerGamma + m * logmUVmu + u * log_mu_sq))`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NormalizationFactor {
    pub source: &'static str,
    /// `(re, im)` of the constant prefactor, as rationals `(num, den)`.
    pub constant: ((i64, i64), (i64, i64)),
    pub pi0: (i64, i64),
    pub pi1: (i64, i64),
    pub euler_gamma: (i64, i64),
    pub log_muv_mu: (i64, i64),
    pub log_mu_sq: (i64, i64),
}

impl MsbarNormalization {
    pub fn new(loops: u32) -> Self {
        Self { loops }
    }

    /// The factors of the product per loop, transcribed from the source:
    /// `matad.rs` `finalize_reduced_masters` (the `normalization` string, with
    /// `logmUVmu` and `log_mu_sq` symbols as written there) and
    /// `LoopNormalizationFactor::MSbar` in `lib.rs`
    /// (`(2*𝜋)^(-4*n_loops)*exp(log_mu_sq)^(eps*n_loops)*𝜋^(eps*n_loops)*exp(EulerGamma)^(eps*n_loops)`).
    pub fn factor_table() -> Vec<NormalizationFactor> {
        vec![
            NormalizationFactor {
                source: "MATAD: 𝑖",
                constant: ((0, 1), (1, 1)),
                pi0: (0, 1),
                pi1: (0, 1),
                euler_gamma: (0, 1),
                log_muv_mu: (0, 1),
                log_mu_sq: (0, 1),
            },
            NormalizationFactor {
                source: "MATAD: 𝜋^((4-2*eps)/2)",
                constant: ((1, 1), (0, 1)),
                pi0: (2, 1),
                pi1: (-1, 1),
                euler_gamma: (0, 1),
                log_muv_mu: (0, 1),
                log_mu_sq: (0, 1),
            },
            NormalizationFactor {
                source: "MATAD: exp(-eps*EulerGamma)",
                constant: ((1, 1), (0, 1)),
                pi0: (0, 1),
                pi1: (0, 1),
                euler_gamma: (-1, 1),
                log_muv_mu: (0, 1),
                log_mu_sq: (0, 1),
            },
            NormalizationFactor {
                source: "MATAD: exp(-logmUVmu-log_mu_sq)^eps",
                constant: ((1, 1), (0, 1)),
                pi0: (0, 1),
                pi1: (0, 1),
                euler_gamma: (0, 1),
                log_muv_mu: (-1, 1),
                log_mu_sq: (-1, 1),
            },
            NormalizationFactor {
                source: "MSbar: (2*𝜋)^(-4)",
                constant: ((1, 16), (0, 1)),
                pi0: (-4, 1),
                pi1: (0, 1),
                euler_gamma: (0, 1),
                log_muv_mu: (0, 1),
                log_mu_sq: (0, 1),
            },
            NormalizationFactor {
                source: "MSbar: exp(log_mu_sq)^eps",
                constant: ((1, 1), (0, 1)),
                pi0: (0, 1),
                pi1: (0, 1),
                euler_gamma: (0, 1),
                log_muv_mu: (0, 1),
                log_mu_sq: (1, 1),
            },
            NormalizationFactor {
                source: "MSbar: 𝜋^eps",
                constant: ((1, 1), (0, 1)),
                pi0: (0, 1),
                pi1: (1, 1),
                euler_gamma: (0, 1),
                log_muv_mu: (0, 1),
                log_mu_sq: (0, 1),
            },
            NormalizationFactor {
                source: "MSbar: exp(EulerGamma)^eps",
                constant: ((1, 1), (0, 1)),
                pi0: (0, 1),
                pi1: (0, 1),
                euler_gamma: (1, 1),
                log_muv_mu: (0, 1),
                log_mu_sq: (0, 1),
            },
        ]
    }

    /// `(-L)^n / n!`: the coefficient of `eps^n ell^n` in `exp(-L eps ell)`.
    pub fn log_coefficient(&self, n: u32) -> Rational {
        let mut q = Rational::one();
        let minus_l = Rational::from(-(self.loops as i64));
        for k in 1..=n {
            q = &(&q * &minus_l) / &Rational::from(k as i64);
        }
        q
    }

    /// `N_L / (i/(16 pi^2))^L = exp(-L eps ell)` applied to a series of
    /// constants: every term `c eps^k` becomes `sum_n (-L)^n/n! c ell^n eps^(k+n)`,
    /// known through the input's `through` (the exponential is known to all
    /// orders and has valuation 0).
    pub fn apply_log_exponential(
        &self,
        series: &LaurentSeries<ConstantCombination>,
    ) -> Result<LaurentSeries<ConstantCombination>, LaurentError> {
        let mut out = LaurentSeries::zero(series.through());
        for (k, c) in series.terms() {
            // `k <= through` for every stored order
            let count = checked_span(k, series.through())?;
            let max_n =
                u32::try_from(count.saturating_sub(1)).map_err(|_| LaurentError::OrderOverflow)?;
            let mut parts = Vec::with_capacity(count);
            for n in 0..=max_n {
                let shifted = c.times_log_power(n).ok_or(LaurentError::OrderOverflow)?;
                parts.push(shifted.scaled(&self.log_coefficient(n)));
            }
            out.add_assign(&LaurentSeries::from_parts(k, parts, series.through()))?;
        }
        Ok(out)
    }

    /// The constant prefactor `(i / (16 pi^2))^L` as an `Atom` (Symbolica's
    /// imaginary unit and `pi`). The structural spelling of the legacy
    /// pipeline is not guaranteed to be this one: production emission uses
    /// Vakint's own normalised rows ([`ConstantBasis`]), which carry the
    /// prefactor in Vakint's spelling.
    pub fn prefactor_atom(&self) -> Atom {
        let base = Atom::i() / (Atom::num(16) * Atom::var(Symbol::PI).pow(Atom::num(2)));
        base.pow(Atom::num(self.loops as i64))
    }
}

// ---------------------------------------------------------------------------
// Emission
// ---------------------------------------------------------------------------

/// What [`emit`] needs to write a series back as an `Atom`.
pub struct EmissionContext<'a> {
    pub basis: &'a ConstantBasis,
    /// `Atom::var(eps)` with Vakint's `settings.epsilon_symbol`.
    pub epsilon: Atom,
    /// `log(muv_sq / mu_r_sq)` built exactly as `finalize_reduced_masters`
    /// builds it; required when a log power is present.
    pub log: Option<Atom>,
    /// The overall factor (e.g. `muv_sq^w`).
    pub overall: Atom,
}

/// `overall * sum_k eps^k sum q constant(id) ell^n`, expanded. The terms are
/// added in one n-way merge (`Atom::sum`) and then expanded once.
pub fn emit(
    series: &LaurentSeries<ConstantCombination>,
    context: &EmissionContext<'_>,
) -> Result<Atom, LaurentError> {
    let mut terms = Vec::new();
    for (k, combination) in series.terms() {
        let eps_k = if k == 0 {
            None
        } else {
            Some(context.epsilon.pow(Atom::num(k)))
        };
        for (id, n, q) in combination.terms() {
            let mut term = Atom::num(q.clone()) * context.basis.atom(id);
            if n > 0 {
                let log = context.log.as_ref().ok_or(LaurentError::MissingLogAtom)?;
                term *= log.pow(Atom::num(n as i64));
            }
            if let Some(eps_k) = &eps_k {
                term *= eps_k;
            }
            terms.push(term);
        }
    }
    if terms.is_empty() {
        return Ok(Atom::Zero);
    }
    Ok((Atom::sum(terms) * &context.overall).expand())
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;
    use symbolica::domains::integer::Z;
    use symbolica::{parse, symbol};

    fn q(n: i64, d: i64) -> Rational {
        Rational::from((n, d))
    }

    fn eps() -> Symbol {
        symbol!("fast_laurent_test::eps")
    }

    #[test]
    fn powers_and_products_stay_below_the_degree_ceiling() {
        let e = eps();
        assert!(UniRatEps::zero().pow(3).unwrap().is_zero());
        let unit = UniRatEps::zero().pow(0).unwrap();
        assert_eq!((unit.num, unit.den), (UniPoly::one(), UniPoly::one()));
        assert!(matches!(
            UniRatEps::zero().pow(-2),
            Err(LaurentError::ZeroDenominator)
        ));
        assert!(UniPoly::monomial(Rational::zero(), usize::MAX).is_zero());
        let linear =
            UniRatEps::from_atom(parse!("1+fast_laurent_test::eps").as_view(), &[e]).unwrap();
        let wide = linear.pow(64).unwrap();
        assert!(wide.pow(16).is_ok());
        assert!(matches!(
            wide.pow(17),
            Err(LaurentError::UnsupportedExponent(_))
        ));
        let product = (1..=17)
            .map(|k| format!("({k}+fast_laurent_test::eps)^64"))
            .collect::<Vec<_>>()
            .join("*");
        assert!(matches!(
            UniRatEps::from_atom(parse!(&product).as_view(), &[e]),
            Err(LaurentError::DegreeOverflow)
        ));
    }

    /// Sums and products of individually accepted factors are held to the
    /// same degree ceiling as powers. The sums use the pairwise coprime,
    /// sparse `eps^64 + k`: their reduced common denominators have the same
    /// degrees as those of distinct `(eps+k)^-64` (1024 for 16 terms, 1088 for
    /// 17), without the dense coefficients that make each gcd slow.
    #[test]
    fn sums_and_products_respect_the_degree_ceiling() {
        let e = eps();
        let parsed = |text: &str| UniRatEps::from_atom(parse!(text).as_view(), &[e]);
        let terms = |count: i64, base: &str, exponent: i64| {
            (1..=count)
                .map(|k| format!("({k}+fast_laurent_test::{base})^{exponent}"))
                .collect::<Vec<_>>()
        };
        let accepted = parsed(&terms(16, "eps^64", -1).join("+")).unwrap();
        assert_eq!(accepted.denominator().degree(), Some(MAX_RATIONAL_DEGREE));
        assert!(matches!(
            parsed(&terms(17, "eps^64", -1).join("+")),
            Err(LaurentError::DegreeOverflow)
        ));
        for product in [
            terms(17, "eps", 64),
            terms(17, "eps", -64),
            terms(17, "eps^64", 1),
        ] {
            assert!(matches!(
                parsed(&product.join("*")),
                Err(LaurentError::DegreeOverflow)
            ));
        }
        // The checked operations themselves, on factors parsed one by one.
        let wide = parsed("1+fast_laurent_test::eps^64")
            .unwrap()
            .pow(9)
            .unwrap();
        let other = parsed("2+fast_laurent_test::eps^64")
            .unwrap()
            .pow(8)
            .unwrap();
        assert!(matches!(
            wide.checked_mul(&other),
            Err(LaurentError::DegreeOverflow)
        ));
        assert!(matches!(
            wide.inv().unwrap().checked_add(&other.inv().unwrap()),
            Err(LaurentError::DegreeOverflow)
        ));
        // Cancellation below the ceiling is accepted: the degree is checked
        // after reduction.
        assert_eq!(
            wide.checked_mul(&wide.inv().unwrap()).unwrap(),
            UniRatEps::one()
        );
        assert_eq!(wide.checked_add(&wide.neg()).unwrap(), UniRatEps::zero());
    }

    #[test]
    fn polynomial_arithmetic() {
        let one_plus = UniPoly::from_coefficients(vec![q(1, 1), q(1, 1)]);
        let one_minus = UniPoly::from_coefficients(vec![q(1, 1), q(-1, 1)]);
        assert_eq!(
            one_plus.mul(&one_minus),
            UniPoly::from_coefficients(vec![q(1, 1), q(0, 1), q(-1, 1)])
        );
        let (quo, rem) = one_plus.mul(&one_minus).div_rem(&one_plus).unwrap();
        assert_eq!(quo, one_minus);
        assert!(rem.is_zero());
        assert_eq!(one_plus.mul(&one_minus).gcd(&one_plus), one_plus);
        // p(eps) = 3 + eps at 4 - 2 eps
        let p = UniPoly::from_coefficients(vec![q(3, 1), q(1, 1)]);
        assert_eq!(
            p.compose_affine(&q(4, 1), &q(-2, 1)),
            UniPoly::from_coefficients(vec![q(7, 1), q(-2, 1)])
        );
    }

    /// `(3d - 8)/(d - 4)` at `d = 4 - 2 eps` is `(4 - 6 eps)/(-2 eps) = -2/eps + 3`.
    #[test]
    fn rustred_coefficient_substitution() {
        let d = symbol!("rustred::d");
        let coefficient: RustRedCoefficient =
            parse!("(3*rustred::d-8)/(rustred::d-4)").to_rational_polynomial(&Z, &Z, d);
        let r = UniRatEps::from_rustred_coefficient(&coefficient, d).unwrap();
        assert_eq!(r.valuation(), Some(-1));
        let series = r.laurent(3);
        assert_eq!(series.coefficient(-2), Some(q(0, 1)));
        assert_eq!(series.coefficient(-1), Some(q(-2, 1)));
        assert_eq!(series.coefficient(0), Some(q(3, 1)));
        assert_eq!(series.coefficient(1), Some(q(0, 1)));
        assert_eq!(series.coefficient(3), Some(q(0, 1)));
        assert_eq!(series.coefficient(4), None);
    }

    /// A coefficient with a foreign variable of non-zero degree is refused.
    #[test]
    fn foreign_variable_refused() {
        let d = symbol!("rustred::d");
        let x = symbol!("fast_laurent_test::x");
        let vars = std::sync::Arc::new(vec![PolyVariable::Symbol(d), PolyVariable::Symbol(x)]);
        let coefficient: RustRedCoefficient =
            parse!("rustred::d*fast_laurent_test::x").to_rational_polynomial(&Z, &Z, vars);
        assert!(matches!(
            UniRatEps::from_rustred_coefficient(&coefficient, d),
            Err(LaurentError::ForeignVariable(_))
        ));
    }

    /// The recurrence against `Atom::series` on rational functions with
    /// poles, zeros at `eps = 0` and non-trivial denominators.
    #[test]
    fn laurent_recurrence_matches_atom_series() {
        let e = eps();
        let cases = [
            "(4-6*fast_laurent_test::eps)/(-2*fast_laurent_test::eps)",
            "1/((1-2*fast_laurent_test::eps)*(3-2*fast_laurent_test::eps))",
            "(2-fast_laurent_test::eps)^3/(fast_laurent_test::eps^2*(1+fast_laurent_test::eps)^2)",
            "fast_laurent_test::eps^2*(5+fast_laurent_test::eps)/(7-3*fast_laurent_test::eps)",
            "(1-fast_laurent_test::eps)/(1+fast_laurent_test::eps^3)/fast_laurent_test::eps^3",
        ];
        for case in cases {
            let atom = parse!(case);
            let r = UniRatEps::from_atom(atom.as_view(), &[e]).unwrap();
            let through = 4;
            let fast = r.laurent(through);
            let reference = atom
                .series(e, Atom::Zero.as_view(), Rational::from(through))
                .unwrap();
            for k in -4..=through {
                let expected = reference
                    .coefficient(Rational::from(k))
                    .unwrap_or(Atom::Zero);
                let got = Atom::num(fast.coefficient(k).unwrap());
                assert!(
                    (expected.clone() - &got).expand().is_zero(),
                    "{case}: order {k}: series {expected}, recurrence {got}"
                );
            }
        }
    }

    /// The product of truncated series is known exactly as far as claimed.
    #[test]
    fn product_through_is_exact() {
        let e = eps();
        let a = UniRatEps::from_atom(parse!("1/fast_laurent_test::eps^2+1").as_view(), &[e])
            .unwrap()
            .laurent(1);
        let b = UniRatEps::from_atom(
            parse!("fast_laurent_test::eps/(1-fast_laurent_test::eps)").as_view(),
            &[e],
        )
        .unwrap()
        .laurent(3);
        let p = multiply(&a, &b).unwrap();
        // a known through 1 with v(b) = 1: 2; b through 3 with v(a) = -2: 1
        assert_eq!(p.through(), 1);
        let exact = UniRatEps::from_atom(
            parse!(
                "(1/fast_laurent_test::eps^2+1)*fast_laurent_test::eps/(1-fast_laurent_test::eps)"
            )
            .as_view(),
            &[e],
        )
        .unwrap()
        .laurent(1);
        for k in -3..=1 {
            assert_eq!(p.coefficient(k), exact.coefficient(k), "order {k}");
        }
    }

    /// `checked_laurent` declines overflow / excessive expansion
    /// lengths cleanly with `None` instead of panicking.
    #[test]
    fn checked_laurent_declines_overflow_without_panicking() {
        let e = eps();
        let r = UniRatEps::from_atom(parse!("1/fast_laurent_test::eps^2").as_view(), &[e]).unwrap();
        assert!(r.checked_laurent(i64::MAX).is_none());
        assert!(
            r.checked_laurent(UniRatEps::MAX_LAURENT_TERMS as i64)
                .is_none()
        );
        let ok = r.checked_laurent(2).expect("small depth succeeds");
        assert_eq!(ok.coefficient(-2), Some(q(1, 1)));
    }

    /// Shifts, sums and products at the edges of `i64` are refused (or
    /// saturate where the series is empty) instead of overflowing.
    #[test]
    fn series_orders_are_checked_at_the_edges() {
        // zero series known through i64::MAX: no `through + 1` overflow
        let top = LaurentSeries::<Rational>::zero(i64::MAX);
        assert_eq!(top.valuation(), None);
        assert_eq!(top.valuation_bound(), i64::MAX);
        assert_eq!(top.coefficient(i64::MAX), Some(q(0, 1)));

        let s = LaurentSeries::from_parts(-1, vec![q(1, 1), q(2, 1)], 3);
        assert!(s.checked_shifted(i64::MAX).is_none());
        assert!(s.checked_shifted(i64::MIN).is_none());
        let shifted = s.checked_shifted(2).unwrap();
        assert_eq!(shifted.coefficient(1), Some(q(1, 1)));
        assert_eq!(shifted.coefficient(2), Some(q(2, 1)));
        assert_eq!(shifted.through(), 5);
        // an empty series shifts its known order only
        let empty = LaurentSeries::<Rational>::zero(4)
            .checked_shifted(-10)
            .unwrap();
        assert_eq!(empty.through(), -6);
        assert_eq!(empty.valuation(), None);

        // a product whose known order leaves i64 is refused
        let far = LaurentSeries::from_parts(i64::MAX - 1, vec![q(1, 1)], i64::MAX);
        assert_eq!(
            multiply(&far, &far).unwrap_err(),
            LaurentError::OrderOverflow
        );
        // a sum whose span exceeds the bound is refused and leaves self unchanged
        let mut low = LaurentSeries::from_parts(-1_000_000_000, vec![q(1, 1)], 10);
        let high = LaurentSeries::from_parts(5, vec![q(1, 1)], 10);
        assert_eq!(low.add_assign(&high), Err(LaurentError::OrderOverflow));
        assert_eq!(low.valuation(), Some(-1_000_000_000));
        assert_eq!(low.coefficient(5), Some(q(0, 1)));
        // a sum with an empty series never spans the empty series' start
        let mut zero = LaurentSeries::<Rational>::zero(i64::MAX);
        zero.add_assign(&s).unwrap();
        assert_eq!(zero.through(), 3);
        assert_eq!(zero.coefficient(0), Some(q(2, 1)));

        assert!(UniRatEps::epsilon_power(i64::MIN).is_err());
        assert!(UniRatEps::epsilon_power(i64::MAX).is_err());
        assert_eq!(UniRatEps::epsilon_power(-3).unwrap().valuation(), Some(-3));
        assert!(
            ConstantCombination::term(ConstantBasis::ONE, u32::MAX, q(1, 1))
                .times_log_power(1)
                .is_none()
        );
    }

    /// `apply_log_exponential` against the explicit product with `exp(-L eps ell)`.
    #[test]
    fn log_exponential_applies_to_a_series() {
        let n = MsbarNormalization::new(2);
        let series = LaurentSeries::from_parts(
            -1,
            vec![ConstantCombination::constant(ConstantBasis::ONE)],
            1,
        );
        let out = n.apply_log_exponential(&series).unwrap();
        assert_eq!(out.through(), 1);
        // eps^-1 * (1 - 2 eps ell + 2 eps^2 ell^2 - ...)
        assert_eq!(
            out.coefficient(-1),
            Some(ConstantCombination::term(ConstantBasis::ONE, 0, q(1, 1)))
        );
        assert_eq!(
            out.coefficient(0),
            Some(ConstantCombination::term(ConstantBasis::ONE, 1, q(-2, 1)))
        );
        assert_eq!(
            out.coefficient(1),
            Some(ConstantCombination::term(ConstantBasis::ONE, 2, q(2, 1)))
        );
        assert_eq!(out.coefficient(2), None);
    }

    /// The exponents of the MATAD x MSbar factors add up to
    /// `(i/16)^L pi^(-2L) exp(-L eps logmUVmu)`.
    #[test]
    fn msbar_normalization_cancels_exactly() {
        let mut pi0 = q(0, 1);
        let mut pi1 = q(0, 1);
        let mut gamma = q(0, 1);
        let mut muv = q(0, 1);
        let mut mu = q(0, 1);
        // constant: product of complex rationals (re, im)
        let mut re = q(1, 1);
        let mut im = q(0, 1);
        for f in MsbarNormalization::factor_table() {
            pi0 += &q(f.pi0.0, f.pi0.1);
            pi1 += &q(f.pi1.0, f.pi1.1);
            gamma += &q(f.euler_gamma.0, f.euler_gamma.1);
            muv += &q(f.log_muv_mu.0, f.log_muv_mu.1);
            mu += &q(f.log_mu_sq.0, f.log_mu_sq.1);
            let (fr, fi) = (
                q(f.constant.0.0, f.constant.0.1),
                q(f.constant.1.0, f.constant.1.1),
            );
            let new_re = &(&re * &fr) - &(&im * &fi);
            let new_im = &(&re * &fi) + &(&im * &fr);
            re = new_re;
            im = new_im;
        }
        assert_eq!(pi0, q(-2, 1), "pi^(-2) per loop");
        assert_eq!(pi1, q(0, 1), "no pi^eps left");
        assert_eq!(gamma, q(0, 1), "no EulerGamma left");
        assert_eq!(mu, q(0, 1), "no log(mu^2) left");
        assert_eq!(muv, q(-1, 1), "exp(-eps logmUVmu) per loop");
        assert_eq!((re, im), (q(0, 1), q(1, 16)), "i/16 per loop");
    }

    /// `exp(-L eps ell)` against `Atom::series` of the same exponential.
    #[test]
    fn log_exponential_matches_series() {
        let e = eps();
        let ell = parse!("fast_laurent_test::ell");
        for loops in 1..=3u32 {
            let n = MsbarNormalization::new(loops);
            let atom = parse!(&format!(
                "exp(-{loops}*fast_laurent_test::eps*fast_laurent_test::ell)"
            ));
            let reference = atom
                .series(e, Atom::Zero.as_view(), Rational::from(4))
                .unwrap();
            for k in 0..=4u32 {
                let expected = reference
                    .coefficient(Rational::from(k as i64))
                    .unwrap_or(Atom::Zero);
                let got = Atom::num(n.log_coefficient(k)) * ell.pow(Atom::num(k as i64));
                assert!((expected - got).expand().is_zero(), "L={loops} order {k}");
            }
        }
    }

    #[test]
    fn emission_is_an_expanded_sum() {
        let e = eps();
        let mut basis = ConstantBasis::new();
        let z3 = basis.intern(parse!("fast_laurent_test::z3")).unwrap();
        let mut series = LaurentSeries::<ConstantCombination>::zero(1);
        series
            .add_assign(&LaurentSeries::from_parts(
                -1,
                vec![
                    ConstantCombination::term(ConstantBasis::ONE, 0, q(2, 1)),
                    ConstantCombination::term(z3, 1, q(-1, 3)),
                ],
                1,
            ))
            .unwrap();
        let context = EmissionContext {
            basis: &basis,
            epsilon: Atom::var(e),
            log: Some(parse!("log(fast_laurent_test::m/fast_laurent_test::mu)")),
            overall: parse!("fast_laurent_test::m^2"),
        };
        let atom = emit(&series, &context).unwrap();
        let expected = parse!(
            "fast_laurent_test::m^2*(2/fast_laurent_test::eps-1/3*fast_laurent_test::z3*log(fast_laurent_test::m/fast_laurent_test::mu))"
        )
        .expand();
        assert_eq!(atom, expected);
    }

    #[test]
    fn parser_refuses_foreign_symbols_and_functions() {
        let e = eps();
        assert!(UniRatEps::from_atom(parse!("fast_laurent_test::x").as_view(), &[e]).is_err());
        assert!(
            UniRatEps::from_atom(parse!("log(fast_laurent_test::eps)").as_view(), &[e]).is_err()
        );
        assert!(
            UniRatEps::from_atom(parse!("fast_laurent_test::eps^(1/2)").as_view(), &[e]).is_err()
        );
    }
}
