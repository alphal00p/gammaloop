//! One-loop single-scale vacuum integrals in closed form, exact in `eps`.

use symbolica::atom::{Atom, AtomCore, FunctionBuilder, Symbol};

use crate::symbols::{SYMBOLS, power_of};

/// The one-loop vacuum integral `int_k (k^2)^a / (k^2 - M^2)^b` of report
/// eq:tadpole, in units of `i/(16 pi^2)`, with the MS-bar measure
/// `int_k = mu^(2 eps) int d^d k / (2 pi)^d`, `mu^2 -> mu^2 e^gamma_E / (4 pi)`,
/// `d = 4 - 2 eps` (Minkowski metric, propagators `1/(k^2 - M^2)`):
///
/// ```text
/// int_k (k^2)^a / (k^2 - M^2)^b
///   = i/(16 pi^2) (-1)^(a+b) (M^2)^(2+a-b) Gamma(a+2-eps) Gamma(b-a-2+eps)
///     / (Gamma(2-eps) Gamma(b)) e^(gamma_E eps) (mu^2/M^2)^eps
///   = i/(16 pi^2) R_(a,b)(eps) G(eps) exp(-eps log(M^2/mu^2)),
/// ```
///
/// with `G(eps) = e^(gamma_E eps) Gamma(1+eps)` (the symbol
/// [`egamma`](crate::symbols::CountertermSymbols::egamma)) and the rational
/// function `R_(a,b)(eps) = (-1)^(a+b) (M^2)^(2+a-b) prod_(j=2)^(a+1) (j - eps)
/// Gamma(b-a-2+eps) / (Gamma(1+eps) (b-1)!)`. Nothing is expanded: the value
/// is exact in `eps`, and [`universal_series`](Self::universal_series) expands
/// the common factor `G(eps) exp(-eps L)` to any depth, with the Riemann zeta
/// values as the symbol [`zeta`](crate::symbols::CountertermSymbols::zeta).
///
/// # Examples
///
/// The logarithmic case `b = a + 2` has the universal pole `1/eps` (eq:logpole):
///
/// ```
/// use feynkit_counterterm::VacuumIntegral;
/// use symbolica::{atom::{Atom, AtomCore}, symbol};
///
/// let eps = symbol!("vac_doc::eps");
/// let m2 = Atom::var(symbol!("vac_doc::m2"));
/// let r = VacuumIntegral::new(1, 3)?.rational_factor(eps, &m2);
/// let pole = r.series(eps, 0, 0).unwrap().to_atom().expand();
/// // -(2 - eps)(3 - eps) / (2 eps (1 - eps)(2 - eps)) ... has residue 1 at eps = 0
/// let residue = (pole * Atom::var(eps)).expand().replace(Atom::var(eps)).with(Atom::Zero);
/// assert_eq!(residue, Atom::num(1));
/// # Ok::<(), feynkit_counterterm::ExtractionError>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct VacuumIntegral {
    numerator_power: u32,
    denominator_power: u32,
}

impl VacuumIntegral {
    /// The integral with `(k^2)^a` in the numerator and `b >= 1` propagators.
    ///
    /// # Errors
    ///
    /// [`ExtractionError::Series`](crate::ExtractionError::Series) for `b = 0`
    /// (a scaleless integral has no closed form here; it vanishes in dimensional
    /// regularisation and never arises from the Taylor operator).
    ///
    /// # Examples
    ///
    /// See [`VacuumIntegral`].
    pub fn new(
        numerator_power: u32,
        denominator_power: u32,
    ) -> Result<Self, crate::ExtractionError> {
        if denominator_power == 0 {
            return Err(crate::ExtractionError::Series(
                "a vacuum integral without propagators is scaleless".into(),
            ));
        }
        Ok(Self {
            numerator_power,
            denominator_power,
        })
    }

    /// The superficial degree of divergence `4 + 2a - 2b` in four dimensions.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_counterterm::VacuumIntegral;
    ///
    /// assert_eq!(VacuumIntegral::new(0, 2)?.degree_of_divergence(), 0);
    /// assert_eq!(VacuumIntegral::new(0, 1)?.degree_of_divergence(), 2);
    /// # Ok::<(), feynkit_counterterm::ExtractionError>(())
    /// ```
    pub fn degree_of_divergence(&self) -> i64 {
        4 + 2 * i64::from(self.numerator_power) - 2 * i64::from(self.denominator_power)
    }

    /// The rational factor `R_(a,b)(eps)` of the closed form (see
    /// [`VacuumIntegral`]), with `mass_squared` the auxiliary mass `M^2`.
    ///
    /// # Examples
    ///
    /// See [`VacuumIntegral`].
    pub fn rational_factor(&self, epsilon: Symbol, mass_squared: &Atom) -> Atom {
        let eps = Atom::var(epsilon);
        let (a, b) = (
            i64::from(self.numerator_power),
            i64::from(self.denominator_power),
        );
        let sign = if (a + b) % 2 == 0 { 1 } else { -1 };
        let mut value = Atom::num(sign) * mass_squared.pow(Atom::num(2 + a - b));
        for j in 2..=a + 1 {
            value = value * (Atom::num(j) - &eps);
        }
        // Gamma(n + eps) / Gamma(1 + eps) for the integer n = b - a - 2.
        let n = b - a - 2;
        if n >= 1 {
            for j in 1..n {
                value = value * (Atom::num(j) + &eps);
            }
        } else {
            for j in n..=0 {
                value = value / (Atom::num(j) + &eps);
            }
        }
        let factorial = (1..b).product::<i64>();
        value / Atom::num(factorial)
    }

    /// The exact value in units of `i/(16 pi^2)`:
    /// `R_(a,b)(eps) egamma(eps) exp(-eps log(M^2/mu^2))`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_counterterm::VacuumIntegral;
    /// use symbolica::{atom::Atom, symbol};
    ///
    /// let eps = symbol!("vac_exact_doc::eps");
    /// let value = VacuumIntegral::new(0, 2)?.value(
    ///     eps,
    ///     &Atom::var(symbol!("vac_exact_doc::M2")),
    ///     &Atom::var(symbol!("vac_exact_doc::mu2")),
    /// );
    /// assert!(value.to_string().contains("egamma"));
    /// # Ok::<(), feynkit_counterterm::ExtractionError>(())
    /// ```
    pub fn value(&self, epsilon: Symbol, mass_squared: &Atom, scale_squared: &Atom) -> Atom {
        self.rational_factor(epsilon, mass_squared)
            * Self::universal_factor(epsilon, mass_squared, scale_squared)
    }

    /// The common factor `egamma(eps) exp(-eps log(M^2/mu^2))` of every
    /// integral with the same mass.
    ///
    /// # Examples
    ///
    /// See [`Self::value`].
    pub fn universal_factor(epsilon: Symbol, mass_squared: &Atom, scale_squared: &Atom) -> Atom {
        let eps = Atom::var(epsilon);
        let egamma = FunctionBuilder::new(SYMBOLS.egamma).add_arg(&eps).finish();
        let log = FunctionBuilder::new(Symbol::LOG)
            .add_arg(mass_squared / scale_squared)
            .finish();
        egamma
            * FunctionBuilder::new(Symbol::EXP)
                .add_arg(-(eps * log))
                .finish()
    }

    /// The universal factor expanded through `eps^depth`:
    /// `G(eps) = exp(sum_(k >= 2) (-1)^k zeta(k) eps^k / k)` times
    /// `exp(-eps log(M^2/mu^2))`, with `zeta(k)` symbolic.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_counterterm::VacuumIntegral;
    /// use symbolica::{atom::{Atom, AtomCore}, symbol};
    ///
    /// let eps = symbol!("vac_series_doc::eps");
    /// let m2 = Atom::var(symbol!("vac_series_doc::m2"));
    /// let series = VacuumIntegral::universal_series(eps, &m2, &m2, 2);
    /// // mu = M: G(eps) = 1 + zeta(2) eps^2 / 2 + O(eps^3)
    /// assert!(series.to_string().contains("zeta(2)"));
    /// # Ok::<(), feynkit_counterterm::ExtractionError>(())
    /// ```
    pub fn universal_series(
        epsilon: Symbol,
        mass_squared: &Atom,
        scale_squared: &Atom,
        depth: u32,
    ) -> Atom {
        let eps = Atom::var(epsilon);
        let log = FunctionBuilder::new(Symbol::LOG)
            .add_arg(mass_squared / scale_squared)
            .finish();
        let mut exponent = -(&eps * log);
        for k in 2..=i64::from(depth) {
            let zeta = FunctionBuilder::new(SYMBOLS.zeta)
                .add_arg(Atom::num(k))
                .finish();
            let sign = if k % 2 == 0 { 1 } else { -1 };
            exponent = exponent + Atom::num(sign) * zeta * eps.pow(Atom::num(k)) / Atom::num(k);
        }
        // exp(x) = sum x^n / n!; x = O(eps), so n <= depth suffices.
        let mut series = Atom::one();
        let mut power = Atom::one();
        let mut factorial = 1i64;
        for n in 1..=i64::from(depth) {
            power = (power * &exponent).expand();
            factorial *= n;
            series = series + &power / Atom::num(factorial);
        }
        truncate(&series.expand(), epsilon, depth)
    }
}

/// The terms of a polynomial in `epsilon` up to `epsilon^depth`.
fn truncate(polynomial: &Atom, epsilon: Symbol, depth: u32) -> Atom {
    polynomial
        .coefficient_list::<u32>(&[Atom::var(epsilon)])
        .into_iter()
        .filter_map(|(monomial, coefficient)| {
            let power = power_of(monomial.as_view(), epsilon).unwrap_or(i64::MAX);
            (power <= i64::from(depth)).then(|| monomial * coefficient)
        })
        .fold(Atom::Zero, |sum, term| sum + term)
}
