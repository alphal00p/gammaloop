//! Vacuum projection through universal tensor kernels and opaque coefficients.
//!
//! Source coefficients remain Symbolica ASTs while loop degrees and tensor
//! slots are reduced. The analytic numerator's epsilon dependence is then
//! resolved before truncation; FORM receives coefficient-one tensor monomials.

use std::collections::{BTreeMap, BTreeSet};

use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};
use symbolica::coefficient::CoefficientView;
use symbolica::poly::series::SeriesDepth;

use crate::utils::vakint_macros::{vk_parse, vk_symbol};
use crate::{
    LoopNormalizationFactor, PySecDecOptions, Vakint, VakintError, VakintSettings,
    lorentz::LorentzTensor, symbols::S,
};

type Degrees = BTreeMap<i64, u32>;
type TensorTerms = BTreeMap<Degrees, Atom>;

/// The symbols that a backend result can contain beyond those of its request:
/// epsilon, the renormalization scale and the loop normalization. Aliases that
/// are restored over a result must avoid them as well as the request's.
pub(crate) fn settings_symbols(settings: &VakintSettings) -> BTreeSet<Symbol> {
    let mut symbols = BTreeSet::from([vk_symbol!(&settings.epsilon_symbol)]);
    if let Ok(scale) = vk_parse!(settings.mu_r_sq_symbol.as_str()) {
        symbols.extend(scale.get_all_symbols(true));
    }
    if let Ok(normalization) = settings.get_integral_normalization_factor_atom() {
        symbols.extend(normalization.get_all_symbols(true));
    }
    symbols
}

/// A coefficient ring over scalar-product monomials. This same owning
/// representation is used for projected vacuum outputs and for scalar
/// nonvacuum inputs; the latter may have dot(k,p) in their monomial keys.
#[derive(Clone, Default)]
pub(crate) struct ScalarTerms(pub(crate) BTreeMap<Atom, Atom>);

impl ScalarTerms {
    /// Resolve the supported Laurent dependence in the analytically integrated
    /// numerator. Opaque tensor functions cannot supply an epsilon derivative;
    /// ordinary mathematical functions use Symbolica's existing series algebra.
    pub(crate) fn epsilon_series(
        input: AtomView<'_>,
        settings: &VakintSettings,
        depth: symbolica::poly::series::SeriesDepth,
    ) -> Result<symbolica::poly::series::Series<symbolica::domains::atom::AtomField>, VakintError>
    {
        fn check(view: AtomView<'_>, epsilon: Symbol) -> Result<(), VakintError> {
            if !view.get_all_symbols(true).contains(&epsilon) {
                return Ok(());
            }
            match view {
                AtomView::Fun(function)
                    if [Symbol::LOG, Symbol::EXP, Symbol::SIN, Symbol::COS]
                        .contains(&function.get_symbol())
                        && function.get_nargs() == 1 =>
                {
                    check(function.get(0), epsilon)
                }
                AtomView::Fun(_) => Err(VakintError::InvalidNumerator(
                    "epsilon-dependent opaque functions must be resolved before Laurent expansion"
                        .into(),
                )),
                AtomView::Add(sum) => sum.iter().try_for_each(|term| check(term, epsilon)),
                AtomView::Mul(product) => {
                    product.iter().try_for_each(|factor| check(factor, epsilon))
                }
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    check(base, epsilon)?;
                    check(exponent, epsilon)
                }
                _ => Ok(()),
            }
        }
        let epsilon = vk_symbol!(&settings.epsilon_symbol);
        check(input, epsilon)?;
        let series = input
            .series(epsilon, 0, depth)
            .map_err(|error| VakintError::SymbolicaError(error.to_string()))?;
        if series.terms().any(|(power, coefficient)| {
            !power.is_integer() || coefficient.get_all_symbols(true).contains(&epsilon)
        }) {
            return Err(VakintError::InvalidNumerator(
                "the numerator requires integer Laurent powers with epsilon-independent coefficients".into(),
            ));
        }
        Ok(series)
    }

    fn insert(&mut self, key: Atom, value: Atom) {
        if value.is_zero() {
            return;
        }
        let coefficient = self.0.entry(key.clone()).or_insert_with(Atom::zero);
        *coefficient += value;
        // Extracting loop monomials can leave a zero external coefficient in
        // a factored form, also inside a nonzero coefficient. Certify additive
        // subtrees before their parents, replacing only proven zeros. Keep all
        // collection on scratch candidates so surviving factors stay intact.
        // Collection can cycle between equivalent forms; never expand them.
        *coefficient = coefficient.replace_map_bottom_up(|term, _, out| {
            if !matches!(term, AtomView::Add(_)) {
                return;
            }
            let mut candidate = term.to_owned();
            let mut seen = BTreeSet::new();
            while !candidate.is_zero() && seen.insert(candidate.clone()) {
                // Numerical-content GCDs are safe only in the exact real
                // rational domain. Functions stay opaque, as in collect_num;
                // other powers can create complex or infinite coefficients.
                let mut rational = true;
                candidate.visitor(&mut |part| {
                    match part {
                        AtomView::Fun(_) => return false,
                        AtomView::Num(number) => {
                            let number = number.get_coeff_view();
                            rational &= matches!(
                                number,
                                CoefficientView::Natural(..) | CoefficientView::Large(..)
                            ) && number.is_real();
                        }
                        AtomView::Pow(power) => {
                            rational &= i64::try_from(power.get_base_exp().1)
                                .is_ok_and(|exponent| exponent > 0);
                        }
                        _ => {}
                    }
                    rational
                });
                candidate = if rational {
                    candidate.collect_num()
                } else {
                    candidate.collect_by_coefficient()
                };
            }
            if candidate.is_zero() {
                **out = Atom::zero();
            }
        });
        if coefficient.is_zero() {
            self.0.remove(&key);
        }
    }

    /// Hide selected composite coefficients only while a backend or polynomial
    /// collector works on the surrounding loop kernel. Function payloads are
    /// atomic: an unselected tensor must keep its actual exposed slots intact.
    pub(crate) fn protect_coefficients(
        input: AtomView<'_>,
        mut select: impl FnMut(AtomView<'_>) -> Result<bool, VakintError>,
    ) -> Result<(Atom, BTreeMap<Atom, Atom>), VakintError> {
        let mut used = input.get_all_symbols(true);
        let mut serial = 0;
        let mut aliases = BTreeMap::<Atom, Atom>::new();
        let mut failure = None;
        let protected = input.replace_map(|term, _, out| {
            if failure.is_some() || matches!(term, AtomView::Num(_) | AtomView::Var(_)) {
                return;
            }
            match select(term) {
                Ok(true) => {
                    let alias = aliases.entry(term.to_owned()).or_insert_with(|| {
                        loop {
                            let symbol = vk_symbol!(format!("scalar_coefficient_{serial}"));
                            serial += 1;
                            if used.insert(symbol) {
                                break Atom::var(symbol);
                            }
                        }
                    });
                    **out = alias.clone();
                }
                Ok(false) if matches!(term, AtomView::Fun(_)) => **out = term.to_owned(),
                Ok(false) => {}
                Err(error) => failure = Some(error),
            }
        });
        if let Some(error) = failure {
            return Err(error);
        }
        Ok((protected, aliases))
    }

    pub(crate) fn parse(view: AtomView<'_>) -> Result<Self, VakintError> {
        // Select only complete loop-dot atoms. Symbolica's existing AtomField
        // collector retains every external scalar/tensor AST as a coefficient;
        // it never converts the whole numerator into a polynomial over Q(i).
        fn inventory(view: AtomView<'_>, dots: &mut BTreeSet<Atom>) -> Result<i32, VakintError> {
            if !view.get_all_symbols(true).contains(&S.k) {
                return Ok(0);
            }
            let overflow = || {
                VakintError::InvalidNumerator("total loop scalar-product degree exceeds i32".into())
            };
            match view {
                AtomView::Fun(dot) if dot.get_symbol() == S.dot && dot.get_nargs() == 2 => {
                    for vector in dot {
                        let AtomView::Fun(vector) = vector else {
                            return Err(VakintError::InvalidNumerator(
                                "expected elementary vector".into(),
                            ));
                        };
                        if ![S.k, S.p].contains(&vector.get_symbol())
                            || vector.get_nargs() != 1
                            || i64::try_from(vector.get(0)).is_err()
                        {
                            return Err(VakintError::InvalidNumerator(
                                "expected elementary k(i) or p(i)".into(),
                            ));
                        }
                    }
                    dots.insert(view.to_owned());
                    Ok(1)
                }
                AtomView::Add(sum) => sum
                    .iter()
                    .try_fold(0i32, |degree, term| Ok(degree.max(inventory(term, dots)?))),
                AtomView::Mul(product) => product.iter().try_fold(0i32, |degree, factor| {
                    degree
                        .checked_add(inventory(factor, dots)?)
                        .ok_or_else(overflow)
                }),
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    let Ok(exponent @ 0..=2147483646) = i64::try_from(exponent) else {
                        return Err(VakintError::InvalidNumerator(
                            "loop dependence requires a nonnegative integer power below i32::MAX"
                                .into(),
                        ));
                    };
                    inventory(base, dots)?
                        .checked_mul(exponent as i32)
                        .ok_or_else(overflow)
                }
                _ => Err(VakintError::InvalidNumerator(format!(
                    "expected polynomial loop scalar products after contraction: {view}"
                ))),
            }
        }
        let mut dots = BTreeSet::new();
        inventory(view, &mut dots)?;
        let mut result = Self::default();
        if dots.is_empty() {
            result.insert(Atom::one(), view.to_owned());
            return Ok(result);
        }
        let dots = dots.into_iter().collect::<Vec<_>>();
        // AtomField retains products of sums, but its polynomial collector
        // can rewrite an unselected c^(a+b) as c^a*c^b. Use the same coefficient
        // boundary as FORM, retaining each complete external AST literally.
        let (protected, aliases) =
            Self::protect_coefficients(view, |term| Ok(!term.contains_symbol(S.k)))?;
        for (monomial, mut coefficient) in protected.coefficient_list::<i32>(&dots) {
            for (original, alias) in &aliases {
                coefficient = coefficient
                    .replace(alias.to_pattern())
                    .with(original.to_pattern());
            }
            if coefficient.get_all_symbols(true).contains(&S.k) {
                return Err(VakintError::InvalidNumerator(
                    "loop dependence remains outside a polynomial scalar-product monomial".into(),
                ));
            }
            result.insert(monomial, coefficient);
        }
        Ok(result)
    }

    pub(crate) fn expression(&self) -> Atom {
        self.0
            .iter()
            .fold(Atom::zero(), |sum, (monomial, coefficient)| {
                sum + coefficient * monomial.clone()
            })
    }

    /// Batch one synthetic scalar kernel, restoring each coefficient only
    /// after the backend returns. Callers must reserve topology symbols too;
    /// the symbols of the settings are reserved here.
    /// Resolve epsilon dependence before choosing the required backend order;
    /// opaque tensor functions must already have epsilon-independent bodies.
    #[allow(clippy::type_complexity)]
    pub(crate) fn backend_kernel(
        &self,
        settings: &VakintSettings,
        reserved: &[Atom],
    ) -> Result<(Atom, Vec<(Atom, Atom)>, i64), VakintError> {
        let mut used = self.expression().get_all_symbols(true);
        used.extend(settings_symbols(settings));
        for expression in reserved {
            used.extend(expression.get_all_symbols(true));
        }
        let mut kernel = Atom::zero();
        let mut aliases = Vec::new();
        let mut extra_orders = 0;
        let mut serial = 0;
        for (monomial, coefficient) in &self.0 {
            if coefficient.is_zero() {
                continue;
            }
            let pole_order = Self::epsilon_pole_order(coefficient.as_view(), settings)?;
            extra_orders = extra_orders.max(pole_order);
            let symbol = loop {
                let symbol = vk_symbol!(format!("vacuum_coefficient_{serial}"));
                serial += 1;
                if used.insert(symbol) {
                    break symbol;
                }
            };
            let alias = Atom::var(symbol);
            kernel += &alias * monomial.clone();
            aliases.push((alias, coefficient.clone()));
        }
        Ok((kernel, aliases, extra_orders))
    }

    /// Keep the conservative order for regular or evanescent coefficients;
    /// only genuine Laurent poles require additional backend terms.
    pub(crate) fn epsilon_pole_order(
        input: AtomView<'_>,
        settings: &VakintSettings,
    ) -> Result<i64, VakintError> {
        // Absolute order zero includes every pole without searching for a
        // nonzero leading term in an exactly cancelling coefficient. Retain
        // the complete coefficient for the independent final Laurent series.
        let series = Self::epsilon_series(
            input,
            settings,
            symbolica::poly::series::SeriesDepth::absolute(0),
        )?;
        series
            .get_trailing_exponent()
            .numerator()
            .to_i64()
            .and_then(i64::checked_neg)
            .map(|order| order.max(0))
            .ok_or_else(|| VakintError::InvalidNumerator("epsilon pole order exceeds i64".into()))
    }

    /// Every coefficient is evaluated at the supplied point before one
    /// numerical integral is constructed; ERROR therefore stays correlated.
    /// The owner supplies the inclusive coefficient order: the requested
    /// answer's order plus a valid pole bound for its denominator class.
    pub(crate) fn numerical_kernel(
        &self,
        vakint: &Vakint,
        settings: &VakintSettings,
        options: &PySecDecOptions,
        coefficient_order: i64,
        reserved: &[Atom],
    ) -> Result<(Atom, PySecDecOptions, i64), VakintError> {
        use symbolica::domains::{float::Complex, rational::Rational};

        let _ = vakint.scalar_numerator(settings, self.expression().as_view())?;
        let params = vakint.params_from_complex_f64(settings, &options.numerical_parameters);
        let externals = options
            .numerical_external_momenta
            .iter()
            .map(|(name, value)| {
                let id = name
                    .strip_prefix('p')
                    .and_then(|id| id.parse::<usize>().ok())
                    .ok_or_else(|| {
                        VakintError::EvaluationError(format!(
                            "external momentum name must be p followed by an integer: {name}"
                        ))
                    })?;
                Ok((id, *value))
            })
            .collect::<Result<std::collections::HashMap<_, _>, VakintError>>()?;
        let externals = vakint.externals_from_f64(settings, &externals);
        let mut values = Vec::new();
        let mut common_power = 0;
        for (monomial, coefficient) in &self.0 {
            let series = Self::epsilon_series(
                coefficient.as_view(),
                settings,
                SeriesDepth::absolute(coefficient_order),
            )?;
            for (power, coefficient) in series.terms() {
                if !power.is_integer() {
                    return Err(VakintError::InvalidNumerator(
                        "the numerator requires integer Laurent powers of epsilon".into(),
                    ));
                }
                let power = power.numerator().to_i64().ok_or_else(|| {
                    VakintError::InvalidNumerator("epsilon power exceeds i64".into())
                })?;
                // Evaluate each epsilon-independent coefficient. Passing the
                // full Laurent polynomial would unnecessarily narrow powers
                // through the numeric helper's coefficient collector.
                let evaluated = Vakint::full_numerical_evaluation_without_error(
                    settings,
                    coefficient.as_view(),
                    &Default::default(),
                    &params,
                    Some(&externals),
                )?;
                let mut value = Complex::new(0.0, 0.0);
                for (coefficient_power, term) in evaluated.get_epsilon_coefficients() {
                    if coefficient_power != 0 {
                        return Err(VakintError::InvalidNumerator(
                            "contract Lorentz traces before constructing scalar coefficient sectors".into(),
                        ));
                    }
                    value.re += binary64(&term.re)?;
                    value.im += binary64(&term.im)?;
                }
                if !value.re.is_finite() || !value.im.is_finite() {
                    return Err(VakintError::EvaluationError(
                        "a numerical numerator coefficient is not finite".into(),
                    ));
                }
                if value.re == 0. && value.im == 0. {
                    continue;
                }
                common_power = common_power.min(power);
                values.push((monomial.clone(), power, value));
            }
        }
        let mut used = self.expression().get_all_symbols(true);
        used.extend(settings_symbols(settings));
        for expression in reserved {
            used.extend(expression.get_all_symbols(true));
        }
        // PySecDec identifiers are encoded spellings, and the encoding is not
        // injective: an alias must also avoid the encoded spelling of every
        // symbol of the request, the settings and the declared parameters.
        let mut spellings = used
            .iter()
            .map(|symbol| {
                crate::utils::pysecdec_encode(&crate::utils::undress_vakint_symbols(
                    &crate::utils::get_full_name(symbol),
                ))
            })
            .collect::<BTreeSet<_>>();
        spellings.extend(
            options
                .numerical_parameters
                .keys()
                .map(|name| crate::utils::pysecdec_encode(name)),
        );
        let mut options = options.clone();
        let mut kernel = Atom::zero();
        let epsilon = Atom::var(vk_symbol!(&settings.epsilon_symbol));
        let mut serial = 0;
        for (monomial, power, value) in values {
            let shifted_power = power.checked_sub(common_power).ok_or_else(|| {
                VakintError::InvalidNumerator("epsilon power shift exceeds i64".into())
            })?;
            if !settings.project_onto_tensor_integrals {
                // Numerical integration receives one complete polynomial with
                // actual complex coefficients, rather than synthetic aliases.
                // PySecDec forwards these literals to FORM, which requires
                // exact rationals. Preserve every bit of the evaluated point.
                let coefficient = Atom::num(Complex::new(
                    Rational::try_from(value.re)
                        .map_err(|error| VakintError::EvaluationError(error.into()))?,
                    Rational::try_from(value.im)
                        .map_err(|error| VakintError::EvaluationError(error.into()))?,
                ));
                kernel += coefficient * epsilon.clone().pow(Atom::num(shifted_power)) * monomial;
                continue;
            }
            let (alias, name) = loop {
                let symbol = vk_symbol!(format!("vacuum_numerical_coefficient_{serial}"));
                serial += 1;
                let alias = Atom::var(symbol);
                let name = crate::utils::undress_vakint_symbols(&alias.to_canonical_string());
                if !options.numerical_parameters.contains_key(&name)
                    && !spellings.contains(&crate::utils::pysecdec_encode(&name))
                    && used.insert(symbol)
                {
                    break (alias, name);
                }
            };
            options.numerical_parameters.insert(name, value);
            kernel += alias * epsilon.clone().pow(Atom::num(shifted_power)) * monomial;
        }
        Ok((kernel, options, common_power))
    }
}

/// `component` as a binary64 value for the numerical integrator. A nonzero
/// component outside the normal binary64 range is refused: it would otherwise
/// underflow to an exact zero (or lose digits as a subnormal), or overflow.
fn binary64(component: &symbolica::domains::float::Float) -> Result<f64, VakintError> {
    use symbolica::domains::float::{RealLike, SingleFloat};
    let value = component.to_f64();
    if component.is_zero() {
        return Ok(0.0);
    }
    if !value.is_normal() {
        return Err(VakintError::EvaluationError(format!(
            "a numerical numerator coefficient component {component} is outside the binary64 range of the numerical integrator"
        )));
    }
    Ok(value)
}

/// The pole of the integral normalization, which a backend cannot expand: the
/// backend evaluates with the normalization times `ε^q` through `q` further
/// raw orders, and the pole is divided out afterwards.
pub(crate) struct NormalizationPole {
    /// The pole order `q` of the normalization.
    orders: i64,
    /// `ε^q`.
    power: Atom,
    /// The normalization times `ε^q`, where `q` is nonzero.
    regularized: Option<LoopNormalizationFactor>,
    /// The highest order of the result, `N - L - 1`.
    target_order: i64,
}

impl NormalizationPole {
    /// Inspect the actual loop count: a custom normalization need not scale
    /// per loop.
    fn new(settings: &VakintSettings, n_loops: usize) -> Result<Self, VakintError> {
        let overflow = || VakintError::InvalidNumerator("epsilon order overflow".into());
        let n_loops = i64::try_from(n_loops).map_err(|_| overflow())?;
        let epsilon = vk_symbol!(&settings.epsilon_symbol);
        let normalization = settings
            .get_integral_normalization_factor_atom()?
            .replace(S.n_loops.to_pattern())
            .with(Atom::num(n_loops).to_pattern());
        let invalid = |reason: String| {
            VakintError::InvalidLoopNormalization(
                normalization.to_canonical_string(),
                reason,
                LoopNormalizationFactor::allowed_symbols(settings).join(","),
            )
        };
        let order = normalization
            .series(epsilon, 0, SeriesDepth::relative(1))
            .map_err(|error| invalid(error.to_string()))?
            .get_trailing_exponent();
        let orders = order
            .is_integer()
            .then(|| order.numerator().to_i64())
            .flatten()
            .and_then(i64::checked_neg)
            .map(|order| order.max(0))
            .ok_or_else(|| {
                invalid(
                    "normalization requires integer Laurent powers within the supported range"
                        .into(),
                )
            })?;
        let target_order = settings
            .number_of_terms_in_epsilon_expansion
            .checked_sub(n_loops)
            .and_then(|order| order.checked_sub(1))
            .ok_or_else(overflow)?;
        let power = Atom::var(epsilon).pow(Atom::num(orders));
        // Restore the extracted pole only after backend evaluation. The
        // backend must truncate the regularized result at the extra raw
        // order, not request unavailable terms of the normalized series.
        let regularized = (orders != 0).then(|| {
            LoopNormalizationFactor::Custom(Vakint::serialize_expression(
                (normalization * &power).as_view(),
            ))
        });
        Ok(Self {
            orders,
            power,
            regularized,
            target_order,
        })
    }

    /// The backend's settings: the regularized normalization and `extra`
    /// further terms.
    fn backend_settings(
        &self,
        settings: &VakintSettings,
        extra: i64,
    ) -> Result<VakintSettings, VakintError> {
        let mut backend = settings.clone();
        if let Some(regularized) = &self.regularized {
            backend.integral_normalization_factor = regularized.clone();
        }
        backend.number_of_terms_in_epsilon_expansion = backend
            .number_of_terms_in_epsilon_expansion
            .checked_add(extra)
            .ok_or_else(|| VakintError::InvalidNumerator("epsilon order overflow".into()))?;
        Ok(backend)
    }
}

/// The numerical (PySecDec) boundary. Every coefficient of the numerator is
/// evaluated at the requested point through the order that the integral's
/// poles and the normalization's pole require, and their common pole is
/// factored out: the integrand sees nonnegative powers of epsilon only. The
/// backend evaluates through the corresponding further raw orders with the
/// regularized normalization; [`Self::restore`] multiplies the common pole
/// back, divides out the normalization's and truncates at the requested
/// order.
pub(crate) struct NumericalKernel {
    /// The numerical integrand: exact complex coefficients, or aliases whose
    /// values are in [`Self::options`] when projecting onto tensor integrals.
    pub(crate) kernel: Atom,
    /// The options with the values of the aliases.
    pub(crate) options: PySecDecOptions,
    /// The backend's settings.
    pub(crate) settings: VakintSettings,
    /// The common power of epsilon factored out of the coefficients.
    common_power: i64,
    pole: NormalizationPole,
}

impl NumericalKernel {
    /// `None` when every coefficient vanishes at the requested point. Callers
    /// reserve the symbols of the integral.
    pub(crate) fn new(
        vakint: &Vakint,
        settings: &VakintSettings,
        numerator: AtomView<'_>,
        topology: &crate::topologies::Topology,
        options: &PySecDecOptions,
        reserved: &[Atom],
    ) -> Result<Option<Self>, VakintError> {
        let overflow = || VakintError::InvalidNumerator("epsilon order overflow".into());
        let integral = topology.get_integral();
        let numerator = Vakint::convert_to_dot_notation(settings, numerator)?;
        let terms = ScalarTerms::parse(numerator.as_view())?;
        let pole = NormalizationPole::new(settings, integral.n_loops)?;
        let nonvacuum = integral
            .graph
            .edges
            .values()
            .any(|edge| edge.momentum.get_all_symbols(true).contains(&S.p));
        // Massive vacuum integrals have at most one pole per loop. A general
        // nonvacuum massless integral can have two per loop.
        let pole_bound = i64::try_from(integral.n_loops)
            .ok()
            .and_then(|loops| loops.checked_mul(if nonvacuum { 2 } else { 1 }))
            .ok_or_else(overflow)?;
        let coefficient_order = pole
            .target_order
            .checked_add(pole_bound)
            .and_then(|order| order.checked_add(pole.orders))
            .ok_or_else(overflow)?;
        let (kernel, options, common_power) =
            terms.numerical_kernel(vakint, settings, options, coefficient_order, reserved)?;
        if kernel.is_zero() {
            return Ok(None);
        }
        let extra = pole.orders.checked_sub(common_power).ok_or_else(overflow)?;
        let settings = pole.backend_settings(settings, extra)?;
        Ok(Some(Self {
            kernel,
            options,
            settings,
            common_power,
            pole,
        }))
    }

    /// Multiply the common pole back, divide out the normalization's and
    /// truncate the backend's result `evaluated` at the requested order.
    pub(crate) fn restore(
        &self,
        settings: &VakintSettings,
        evaluated: AtomView<'_>,
    ) -> Result<Atom, VakintError> {
        let epsilon = Atom::var(vk_symbol!(&settings.epsilon_symbol));
        let restored =
            evaluated.to_owned() * epsilon.pow(Atom::num(self.common_power)) / &self.pole.power;
        Ok(ScalarTerms::epsilon_series(
            restored.as_view(),
            settings,
            SeriesDepth::absolute(self.pole.target_order),
        )?
        .to_atom())
    }
}

/// The coefficient boundary of the analytic backends (AlphaLoop, MATAD and
/// FMFT). A backend evaluates one kernel in which every complete graph
/// coefficient is an opaque alias, through the extra Laurent orders that the
/// poles of those coefficients and of the integral normalization require. The
/// coefficients keep their factorization and epsilon dependence: they are
/// restored afterwards, and the result is truncated exactly at the requested
/// order. A depth that the backend does not support is refused.
pub(crate) struct AnalyticKernel {
    /// The alias-weighted loop monomials the backend evaluates.
    pub(crate) kernel: Atom,
    /// The Laurent depth of the backend evaluation.
    pub(crate) depth: AnalyticDepth,
    aliases: Vec<(Atom, Atom)>,
}

/// The Laurent depth of one analytic backend evaluation.
pub(crate) struct AnalyticDepth {
    /// The backend's settings: the requested terms plus the extra orders, and
    /// the normalization without its pole.
    pub(crate) settings: VakintSettings,
    /// The highest raw order the backend is asked for.
    pub(crate) kernel_order: i64,
    /// The normalization's pole, divided out after the backend.
    pole: NormalizationPole,
}

impl AnalyticDepth {
    /// `numerator_orders` is the deepest pole of the numerator coefficients.
    /// Normalization is multiplied into the backend result after its raw
    /// integral expansion. Its poles require further raw integral orders, just
    /// like poles in the numerator coefficients.
    fn new(
        settings: &VakintSettings,
        numerator_orders: i64,
        n_loops: usize,
    ) -> Result<Self, VakintError> {
        let overflow = || VakintError::InvalidNumerator("epsilon order overflow".into());
        let pole = NormalizationPole::new(settings, n_loops)?;
        let extra_orders = numerator_orders
            .checked_add(pole.orders)
            .ok_or_else(overflow)?;
        Ok(Self {
            settings: pole.backend_settings(settings, extra_orders)?,
            kernel_order: pole
                .target_order
                .checked_add(extra_orders)
                .ok_or_else(overflow)?,
            pole,
        })
    }
}

impl AnalyticKernel {
    /// Tensor projection has already completed. The backend sees one kernel,
    /// while complete graph coefficients retain their factorization and
    /// epsilon dependence for [`Self::restore`]. Callers reserve the symbols
    /// of the integral.
    pub(crate) fn new(
        settings: &VakintSettings,
        numerator: AtomView<'_>,
        n_loops: usize,
        reserved: &[Atom],
    ) -> Result<Self, VakintError> {
        let numerator = Vakint::convert_to_dot_notation(settings, numerator)?;
        let terms = ScalarTerms::parse(numerator.as_view())?;
        let (kernel, aliases, numerator_orders) = terms.backend_kernel(settings, reserved)?;
        Ok(Self {
            kernel,
            depth: AnalyticDepth::new(settings, numerator_orders, n_loops)?,
            aliases,
        })
    }

    /// Restore the coefficients in the backend's result `evaluated` and divide
    /// out the normalization's pole. A Laurent expansion (`expanded`) is then
    /// truncated exactly at the requested order; unexpanded masters keep their
    /// exact epsilon dependence. For a result that will be materialized
    /// numerically, `sums` holds the coefficients' spectator sums opaque.
    pub(crate) fn restore(
        &self,
        settings: &VakintSettings,
        evaluated: AtomView<'_>,
        expanded: bool,
        mut sums: Option<&mut SpectatorSums>,
    ) -> Result<Atom, VakintError> {
        let epsilon = vk_symbol!(&settings.epsilon_symbol);
        let coefficients = self
            .aliases
            .iter()
            .map(|(alias, coefficient)| {
                let coefficient = match sums.as_deref_mut() {
                    Some(sums) => sums.protect(coefficient.as_view(), epsilon),
                    None => coefficient.clone(),
                };
                (alias.clone(), coefficient)
            })
            .collect::<BTreeMap<_, _>>();
        let restored = evaluated.replace_map(|term, _, out| {
            if matches!(term, AtomView::Var(_))
                && let Some(coefficient) = coefficients.get(&term.to_owned())
            {
                **out = coefficient.clone();
            }
        }) / &self.depth.pole.power;
        let mut result = if expanded {
            ScalarTerms::epsilon_series(
                restored.as_view(),
                settings,
                SeriesDepth::absolute(self.depth.pole.target_order),
            )?
            .to_atom()
        } else {
            restored
        };
        // Coefficients are restored after the backend's notation conversion,
        // so apply the requested output notation to those coefficients too.
        if !settings.use_dot_product_notation {
            result = Vakint::convert_from_dot_notation(result.as_view());
        }
        Ok(result)
    }
}

/// Epsilon-independent sums of plain symbols and exact numbers in restored
/// coefficients, held as opaque symbols while a numerical result is
/// materialized: materialization expands every product, while a coefficient
/// keeps the spectator factors its caller wrote. Sums with an approximate
/// number, a function or epsilon stay exposed, so their numerical content is
/// materialized with tracked precision.
pub(crate) struct SpectatorSums {
    symbols: BTreeMap<Atom, Atom>,
    /// The symbols of the request, of the settings and of every protected
    /// coefficient: the restored result can contain any of them.
    used: BTreeSet<Symbol>,
    serial: usize,
}

impl SpectatorSums {
    /// `request` holds every expression of the request whose result is
    /// restored, all its summands included.
    pub(crate) fn new<'a>(
        settings: &VakintSettings,
        request: impl IntoIterator<Item = AtomView<'a>>,
    ) -> Self {
        let mut used = settings_symbols(settings);
        for expression in request {
            used.extend(expression.get_all_symbols(true));
        }
        Self {
            symbols: BTreeMap::new(),
            used,
            serial: 0,
        }
    }

    /// Reserve the symbols of a further expression whose result is restored.
    pub(crate) fn reserve(&mut self, expression: AtomView<'_>) {
        self.used.extend(expression.get_all_symbols(true));
    }

    fn protect(&mut self, coefficient: AtomView<'_>, epsilon: Symbol) -> Atom {
        self.used.extend(coefficient.get_all_symbols(true));
        coefficient.replace_map(|term, _, out| {
            if !Self::is_spectator_sum(term, epsilon) {
                return;
            }
            if !self.symbols.contains_key(&term.to_owned()) {
                let symbol = loop {
                    let symbol = vk_symbol!(format!("spectator_sum_{}", self.serial));
                    self.serial += 1;
                    if !self.used.contains(&symbol) {
                        break symbol;
                    }
                };
                self.symbols.insert(term.to_owned(), Atom::var(symbol));
            }
            **out = self.symbols[&term.to_owned()].clone();
        })
    }

    fn is_spectator_sum(term: AtomView<'_>, epsilon: Symbol) -> bool {
        if !matches!(term, AtomView::Add(_)) {
            return false;
        }
        let mut plain = true;
        term.visitor(&mut |part| {
            plain &= match part {
                AtomView::Var(variable) => variable.get_symbol() != epsilon,
                AtomView::Num(number) => matches!(
                    number.get_coeff_view(),
                    CoefficientView::Natural(..) | CoefficientView::Large(..)
                ),
                AtomView::Fun(_) => false,
                AtomView::Pow(_) | AtomView::Mul(_) | AtomView::Add(_) => true,
            };
            plain
        });
        plain
    }

    /// Restore the held sums in a materialized result.
    pub(crate) fn restore(&self, value: Atom) -> Atom {
        if self.symbols.is_empty() {
            return value;
        }
        let sums = self
            .symbols
            .iter()
            .map(|(sum, symbol)| (symbol.clone(), sum.clone()))
            .collect::<BTreeMap<_, _>>();
        value.replace_map(|term, _, out| {
            if matches!(term, AtomView::Var(_))
                && let Some(sum) = sums.get(&term.to_owned())
            {
                **out = sum.clone();
            }
        })
    }
}

/// One instance per VakintExpression operation; its slot family and cache
/// never escape the owning operation. Include every expression's numerator
/// when choosing the family, so a cache hit cannot collide with user indices.
pub(crate) struct VacuumProjection {
    slot: Symbol,
    dimension: Atom,
    kernels: BTreeMap<Degrees, ScalarTerms>,
}

impl VacuumProjection {
    pub(crate) fn new(settings: &VakintSettings, inputs: &[Atom]) -> Self {
        let mut serial = 0;
        let slot = loop {
            let candidate = vk_symbol!(format!("vacuum_projection_slot_{serial}"));
            if !candidate.is_symmetric()
                && !candidate.is_antisymmetric()
                && !candidate.is_cyclesymmetric()
                && !candidate.is_linear()
                && candidate.get_normalization_function().is_none()
                && inputs
                    .iter()
                    .all(|input| !input.get_all_symbols(true).contains(&candidate))
            {
                break candidate;
            }
            serial += 1;
        };
        Self {
            slot,
            dimension: Atom::num(4)
                - Atom::num(2) * Atom::var(vk_symbol!(&settings.epsilon_symbol)),
            kernels: BTreeMap::new(),
        }
    }

    fn slot(&self, loop_id: i64, ordinal: u32) -> Atom {
        FunctionBuilder::new(S.tensor_index)
            .add_arg(Atom::var(self.slot))
            .add_arg(Atom::num(loop_id))
            .add_arg(Atom::num(i64::from(ordinal)))
            .finish()
    }

    fn metric(left: Atom, right: Atom) -> Atom {
        FunctionBuilder::new(S.g)
            .add_arg(left)
            .add_arg(right)
            .finish()
    }

    fn loop_id(vector: AtomView<'_>) -> Option<i64> {
        let AtomView::Fun(vector) = vector else {
            return None;
        };
        (vector.get_symbol() == S.k && vector.get_nargs() == 1)
            .then(|| i64::try_from(vector.get(0)).ok())
            .flatten()
    }

    fn angular_dependence(view: AtomView<'_>) -> bool {
        match view {
            AtomView::Fun(dot)
                if dot.get_symbol() == S.dot
                    && dot.get_nargs() == 2
                    && dot.iter().all(|vector| Self::loop_id(vector).is_some()) =>
            {
                false
            }
            AtomView::Fun(function) => {
                function.get_symbol() == S.k || function.iter().any(Self::angular_dependence)
            }
            AtomView::Add(sum) => sum.iter().any(Self::angular_dependence),
            AtomView::Mul(product) => product.iter().any(Self::angular_dependence),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                Self::angular_dependence(base) || Self::angular_dependence(exponent)
            }
            _ => false,
        }
    }

    fn product(&self, left: &TensorTerms, right: &TensorTerms) -> Result<TensorTerms, VakintError> {
        let mut result = TensorTerms::new();
        for (a, coefficient_a) in left {
            for (b, coefficient_b) in right {
                let mut degrees = a.clone();
                let mut shifted = coefficient_b.clone();
                for (loop_id, rank) in b {
                    let offset = *a.get(loop_id).unwrap_or(&0);
                    // Descending substitution is simultaneous for a positive
                    // shift: no newly-created target can be a later source.
                    for ordinal in (0..*rank).rev() {
                        shifted = shifted
                            .replace(self.slot(*loop_id, ordinal).to_pattern())
                            .with(
                                self.slot(
                                    *loop_id,
                                    ordinal.checked_add(offset).ok_or_else(|| {
                                        VakintError::InvalidNumerator(
                                            "tensor degree overflows u32".into(),
                                        )
                                    })?,
                                )
                                .to_pattern(),
                            );
                    }
                    degrees.insert(
                        *loop_id,
                        offset.checked_add(*rank).ok_or_else(|| {
                            VakintError::InvalidNumerator("tensor degree overflows u32".into())
                        })?,
                    );
                }
                *result.entry(degrees).or_insert_with(Atom::zero) += coefficient_a * shifted;
            }
        }
        result.retain(|_, coefficient| !coefficient.is_zero());
        Ok(result)
    }

    fn tensor_terms(&self, view: AtomView<'_>) -> Result<TensorTerms, VakintError> {
        if !Self::angular_dependence(view) {
            return Ok(BTreeMap::from([(Degrees::new(), view.to_owned())]));
        }
        match view {
            AtomView::Add(sum) => {
                let mut result = TensorTerms::new();
                for term in sum {
                    for (degree, coefficient) in self.tensor_terms(term)? {
                        *result.entry(degree).or_insert_with(Atom::zero) += coefficient;
                    }
                }
                result.retain(|_, coefficient| !coefficient.is_zero());
                Ok(result)
            }
            AtomView::Mul(product) => {
                let mut result = BTreeMap::from([(Degrees::new(), Atom::one())]);
                for factor in product {
                    result = self.product(&result, &self.tensor_terms(factor)?)?;
                }
                Ok(result)
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let exponent = u32::try_from(i64::try_from(exponent).map_err(|_| {
                    VakintError::InvalidNumerator("nonpolynomial loop tensor".into())
                })?)
                .map_err(|_| VakintError::InvalidNumerator("nonpolynomial loop tensor".into()))?;
                let mut base = self.tensor_terms(base)?;
                let mut exponent = exponent;
                let mut result = BTreeMap::from([(Degrees::new(), Atom::one())]);
                while exponent != 0 {
                    if exponent % 2 == 1 {
                        result = self.product(&result, &base)?;
                    }
                    exponent /= 2;
                    if exponent != 0 {
                        base = self.product(&base, &base)?;
                    }
                }
                Ok(result)
            }
            AtomView::Fun(vector) if vector.get_symbol() == S.k && vector.get_nargs() == 2 => {
                let loop_id = i64::try_from(vector.get(0)).map_err(|_| {
                    VakintError::InvalidNumerator("loop momentum id must be an integer".into())
                })?;
                Ok(BTreeMap::from([(
                    BTreeMap::from([(loop_id, 1)]),
                    Self::metric(vector.get(1).to_owned(), self.slot(loop_id, 0)),
                )]))
            }
            AtomView::Fun(dot) if dot.get_symbol() == S.dot && dot.get_nargs() == 2 => {
                let (loop_id, external) = if let Some(loop_id) = Self::loop_id(dot.get(0)) {
                    (loop_id, dot.get(1))
                } else if let Some(loop_id) = Self::loop_id(dot.get(1)) {
                    (loop_id, dot.get(0))
                } else {
                    return Err(VakintError::InvalidNumerator(
                        "unsupported loop scalar product".into(),
                    ));
                };
                let AtomView::Fun(external) = external else {
                    return Err(VakintError::InvalidNumerator(
                        "expected elementary external vector".into(),
                    ));
                };
                if external.get_symbol() != S.p
                    || external.get_nargs() != 1
                    || i64::try_from(external.get(0)).is_err()
                {
                    return Err(VakintError::InvalidNumerator(
                        "expected elementary external vector".into(),
                    ));
                }
                Ok(BTreeMap::from([(
                    BTreeMap::from([(loop_id, 1)]),
                    FunctionBuilder::new(S.p)
                        .add_arg(external.get(0))
                        .add_arg(self.slot(loop_id, 0))
                        .finish(),
                )]))
            }
            _ => Err(VakintError::InvalidNumerator(format!(
                "unsupported polynomial loop-tensor factor: {view}"
            ))),
        }
    }

    /// The owner must certify vacuum denominators before calling this
    /// angular projector. Nonvacuum scalar inputs use ScalarTerms directly.
    pub(crate) fn project(
        &mut self,
        input: AtomView<'_>,
        mut universal_projector: impl FnMut(Atom) -> Result<Atom, VakintError>,
    ) -> Result<ScalarTerms, VakintError> {
        // This is a contraction, never a call to FORM on the input. It also
        // normalizes closed tensor powers and checks literal dummy incidence.
        let input = LorentzTensor::parse(input, &self.dimension)?.expression;
        let mut result = ScalarTerms::default();
        for (degrees, coefficient) in self.tensor_terms(input.as_view())? {
            let odd = degrees
                .values()
                .fold(false, |odd, rank| odd ^ (rank % 2 == 1));
            if odd {
                continue;
            }
            if !self.kernels.contains_key(&degrees) {
                let mut monomial = Atom::one();
                for (loop_id, rank) in &degrees {
                    for ordinal in 0..*rank {
                        monomial *= FunctionBuilder::new(S.k)
                            .add_arg(Atom::num(*loop_id))
                            .add_arg(self.slot(*loop_id, ordinal))
                            .finish();
                    }
                }
                let kernel = if degrees.is_empty() {
                    Atom::one()
                } else {
                    universal_projector(monomial)?
                };
                self.kernels
                    .insert(degrees.clone(), ScalarTerms::parse(kernel.as_view())?);
            }
            for (kernel_monomial, metric_coefficient) in &self.kernels[&degrees].0 {
                let coefficient = LorentzTensor::parse(
                    (&coefficient * metric_coefficient).as_view(),
                    &self.dimension,
                )?
                .expression;
                // Scalar invariants retained above now enter only their
                // monomial key. This also deduplicates before backend calls.
                for (coefficient_monomial, coefficient) in
                    ScalarTerms::parse(coefficient.as_view())?.0
                {
                    result.insert(kernel_monomial * coefficient_monomial, coefficient);
                }
            }
        }
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utils::vakint_macros::vk_parse;

    fn atom(source: &str) -> Atom {
        let _ = &*S;
        vk_parse!(source).unwrap()
    }

    fn rank_two_kernel(left: Atom, right: Atom, loops: &str, dimension: &Atom) -> Atom {
        VacuumProjection::metric(left, right) * atom(loops) / dimension
    }

    #[test]
    fn whole_numerical_kernel_preserves_exact_complex_coefficients() {
        use symbolica::domains::float::Complex;

        let vakint = Vakint::new().unwrap();
        let settings = VakintSettings {
            project_onto_tensor_integrals: false,
            ..VakintSettings::default()
        };
        let mut options = PySecDecOptions::default();
        options.numerical_parameters.extend([
            ("user_space::phase".into(), Complex::new(-0.1, 0.375)),
            ("user_space::signed".into(), Complex::new(-1.25, 0.0)),
        ]);
        let input = atom(
            "user_space::phase*(ε^2*dot(k(1),k(1))+dot(k(1),p(1)))
             +user_space::signed*ε*dot(k(1),k(1))^2",
        );
        let terms = ScalarTerms::parse(input.as_view()).unwrap();
        let (kernel, _, common_power) = terms
            .numerical_kernel(&vakint, &settings, &options, 2, &[])
            .unwrap();
        // IEEE -0.1 is this exact binary rational, not the decimal -1/10.
        let coefficient = atom("-3602879701896397/36028797018963968") + Atom::i() * atom("3/8");
        let expected = &coefficient * atom("ε^2*dot(k(1),k(1))")
            + coefficient * atom("dot(k(1),p(1))")
            - atom("5/4*ε*dot(k(1),k(1))^2");
        assert_eq!(kernel, expected);
        assert_eq!(common_power, 0);
    }

    #[test]
    fn projected_zero_external_sector_preserves_the_nonzero_spectator() {
        let settings = VakintSettings::default();
        let spectator = atom("(a+2*b)*(c+3*d)");
        let input = &spectator
            * atom(
                "-2*(-dot(p(3),p(3))-dot(p(3),p(4))+dot(p(3),k(1)))
                 -2*(-dot(p(3),p(4))-dot(p(4),p(4))+dot(p(4),k(1)))
                 -(dot(p(3),p(3))+2*dot(p(3),p(4))-2*dot(p(3),k(1))
                   +dot(p(4),p(4))-2*dot(p(4),k(1))+dot(k(1),k(1)))
                 -dot(p(3),p(3))-2*dot(p(3),p(4))-dot(p(4),p(4))",
            );
        let result = VacuumProjection::new(&settings, std::slice::from_ref(&input))
            .project(input.as_view(), |_| Ok(Atom::zero()))
            .unwrap();
        assert_eq!(result.expression(), -spectator * atom("dot(k(1),k(1))"));
    }

    #[test]
    fn scalar_zero_certificate_handles_cycles_and_accumulated_cancellation() {
        let complex: Atom = Atom::num(2) + Atom::i() * 2;
        for spectator in [
            atom("(a+2*b)*(c+3*d)"),
            &complex * atom("a") + atom("3*b"),
            atom("(1.25`80*a+2.5`80*b)*(c+d)"),
            atom("(2*(a+b))^(1/2)+3*c"),
            atom("(2*(a+b))^-1+3*c"),
        ] {
            assert_eq!(
                ScalarTerms::parse(spectator.as_view())
                    .unwrap()
                    .expression(),
                spectator
            );
        }
        let mut terms = ScalarTerms::default();
        terms.insert(Atom::one(), atom("2*(a+b)"));
        terms.insert(Atom::one(), atom("-2*a-2*b"));
        assert!(terms.expression().is_zero());
        terms.insert(Atom::one(), &complex * atom("a+b"));
        terms.insert(Atom::one(), -&complex * atom("a") - &complex * atom("b"));
        assert!(terms.expression().is_zero());
    }

    #[test]
    fn scalar_zero_subtrees_disappear_inside_complex_coefficients() {
        let zero = atom("2*(-a-b)+2*(-b-c)+2*a+4*b+2*c");
        let spectator = atom("(u+2*v)*(w+3*x)");
        let complex = Atom::i() * atom("eps*(2+log(mu)^2)+log(mu)/pi^2");
        let input = &spectator + &complex * &zero;
        assert_eq!(
            ScalarTerms::parse(input.as_view()).unwrap().expression(),
            spectator
        );

        let settings = VakintSettings::default();
        let positive = atom(
            "2*(-dot(p(3),p(3))-dot(p(3),p(4))+dot(p(3),k(1)))
             +2*(-dot(p(3),p(4))-dot(p(4),p(4))+dot(p(4),k(1)))
             +2*dot(p(3),p(3))+4*dot(p(3),p(4))-2*dot(p(3),k(1))
             +2*dot(p(4),p(4))-2*dot(p(4),k(1))+dot(k(1),k(1))",
        );
        let negative = atom(
            "-2*(-dot(p(3),p(3))-dot(p(3),p(4))+dot(p(3),k(1)))
             -2*(-dot(p(3),p(4))-dot(p(4),p(4))+dot(p(4),k(1)))
             -(dot(p(3),p(3))+2*dot(p(3),p(4))-2*dot(p(3),k(1))
               +dot(p(4),p(4))-2*dot(p(4),k(1))+dot(k(1),k(1)))
             -dot(p(3),p(3))-2*dot(p(3),p(4))-dot(p(4),p(4))",
        );
        let input = &spectator
            * (atom("eps") * (&complex * &positive + &positive) + atom("log(mu)") * &positive)
            * negative;
        let result = VacuumProjection::new(&settings, std::slice::from_ref(&input))
            .project(input.as_view(), |_| Ok(Atom::zero()))
            .unwrap();
        assert_eq!(
            result.expression(),
            -spectator
                * (atom("eps") * (complex + Atom::one()) + atom("log(mu)"))
                * atom("dot(k(1),k(1))^2")
        );
    }

    #[test]
    fn projected_sums_preserve_the_complete_factorized_spectator() {
        let settings = VakintSettings::default();
        let spectator = atom("(a+b)*(c+d)");
        let input =
            &spectator * atom("(dot(k(1),p(1))+dot(k(1),p(2)))*(dot(k(1),p(3))+dot(k(1),p(4)))");
        let mut projection = VacuumProjection::new(&settings, std::slice::from_ref(&input));
        let kernel = rank_two_kernel(
            projection.slot(1, 0),
            projection.slot(1, 1),
            "dot(k(1),k(1))",
            &projection.dimension,
        );
        let result = projection
            .project(input.as_view(), |_| Ok(kernel.clone()))
            .unwrap();
        assert_eq!(
            result.expression(),
            &spectator
                * atom("dot(p(1),p(3))+dot(p(1),p(4))+dot(p(2),p(3))+dot(p(2),p(4))")
                * atom("dot(k(1),k(1))")
                / &projection.dimension,
        );
        // The comparison above is exact structural Atom equality; there is
        // no expanded source numerator or baseline projection in this test.
    }

    #[test]
    fn two_loop_rank_two_has_dot12_over_dimension_and_keeps_open_indices() {
        let settings = VakintSettings::default();
        let input = atom("(a+b)*(c+d)*k(1,mu)*k(2,nu)");
        let mut projection = VacuumProjection::new(&settings, std::slice::from_ref(&input));
        let kernel = rank_two_kernel(
            projection.slot(1, 0),
            projection.slot(2, 0),
            "dot(k(1),k(2))",
            &projection.dimension,
        );
        let result = projection
            .project(input.as_view(), |_| Ok(kernel.clone()))
            .unwrap();
        assert_eq!(
            result.expression(),
            atom("(a+b)*(c+d)*g(mu,nu)*dot(k(1),k(2))") / &projection.dimension
        );
    }

    #[test]
    fn declared_spin_tensor_slots_survive_the_universal_kernel_boundary() {
        let settings = VakintSettings::default();
        let input = atom(
            "(a+b)*(c+d)*(tensor(gamma(mu),mu)*k(1,mu)+tensor(gamma(nu),nu)*k(1,nu))*k(1,rho)",
        );
        let mut projection = VacuumProjection::new(&settings, std::slice::from_ref(&input));
        let kernel = rank_two_kernel(
            projection.slot(1, 0),
            projection.slot(1, 1),
            "dot(k(1),k(1))",
            &projection.dimension,
        );
        let result = projection
            .project(input.as_view(), |_| Ok(kernel.clone()))
            .unwrap();
        assert_eq!(
            result.expression(),
            atom("2*(a+b)*(c+d)*tensor(gamma(rho),rho)*dot(k(1),k(1))") / &projection.dimension
        );
    }

    #[test]
    fn closed_spin_tensor_projection_preserves_coefficients_up_to_dummy_renaming() {
        let settings = VakintSettings::default();
        let spectator = atom("(a+b)*(c+d)");
        let input = &spectator * atom("tensor(gamma(mu),mu)*k(1,mu)*tensor(gamma(nu),nu)*k(1,nu)");
        let mut projection = VacuumProjection::new(&settings, std::slice::from_ref(&input));
        let kernel = rank_two_kernel(
            projection.slot(1, 0),
            projection.slot(1, 1),
            "dot(k(1),k(1))",
            &projection.dimension,
        );
        let result = projection
            .project(input.as_view(), |_| Ok(kernel.clone()))
            .unwrap();
        let expression = result.expression();
        assert!(
            LorentzTensor::parse(expression.as_view(), &projection.dimension)
                .unwrap()
                .is_scalar()
        );
        // A closed contraction may retain either original dummy or a projector
        // slot. Compare the complete tensor expression after alpha-renaming.
        let tensor = atom("tensor(gamma(index_),index_)").to_pattern();
        let indices = expression
            .pattern_match(&tensor, None, None)
            .map(|matched| matched[&vk_symbol!("index_")].clone())
            .collect::<BTreeSet<_>>();
        assert_eq!(indices.len(), 1);
        let restored = expression
            .replace(indices.iter().next().unwrap().to_pattern())
            .with(atom("mink(4,fresh_dummy)"));
        assert_eq!(
            restored,
            &spectator
                * atom("tensor(gamma(mink(4,fresh_dummy)),mink(4,fresh_dummy))^2*dot(k(1),k(1))")
                / &projection.dimension
        );

        // Force the marker boundary separately: a metric with one fresh slot
        // must rename the opaque leaf and its declared slot consistently.
        let marker = projection.slot(1, 0);
        let input = &spectator
            * atom("tensor(gamma(mu),mu)")
            * VacuumProjection::metric(atom("mu"), marker.clone());
        let marked = LorentzTensor::parse(input.as_view(), &projection.dimension)
            .unwrap()
            .expression;
        let restored = marked
            .replace(marker.to_pattern())
            .with(atom("mink(4,fresh_dummy)"));
        assert_eq!(
            restored,
            spectator * atom("tensor(gamma(mink(4,fresh_dummy)),mink(4,fresh_dummy))")
        );
    }

    #[test]
    fn odd_total_rank_vanishes() {
        let settings = VakintSettings::default();
        let input = atom("(a+b)*(c+d)*dot(k(1),p(1))");
        let mut projection = VacuumProjection::new(&settings, std::slice::from_ref(&input));
        let result = projection
            .project(input.as_view(), |_| Ok(Atom::zero()))
            .unwrap();
        assert!(result.expression().is_zero());
    }

    #[test]
    fn invariant_powers_preserve_the_projected_tensor_value() {
        let settings = VakintSettings::default();
        let input = atom("dot(k(1),k(1))^20*dot(k(1),p(1))*dot(k(1),p(2))");
        let mut projection = VacuumProjection::new(&settings, std::slice::from_ref(&input));
        let kernel = rank_two_kernel(
            projection.slot(1, 0),
            projection.slot(1, 1),
            "dot(k(1),k(1))",
            &projection.dimension,
        );
        let result = projection
            .project(input.as_view(), |_| Ok(kernel.clone()))
            .unwrap();
        assert_eq!(
            result.expression(),
            atom("dot(k(1),k(1))^21*dot(p(1),p(2))") / &projection.dimension
        );
    }

    #[test]
    fn scalar_sectors_preserve_complete_values_and_external_products() {
        let input = atom("(a+b)*(c+d)*(dot(k(1),k(2))+dot(k(1),k(1)))");
        let terms = ScalarTerms::parse(input.as_view()).unwrap();
        assert_eq!(
            terms.expression(),
            atom("(a+b)*(c+d)*dot(k(1),k(2))+(a+b)*(c+d)*dot(k(1),k(1))")
        );
        assert!(ScalarTerms::parse(atom("dot(k(1),p(1))^-1").as_view()).is_err());
        let external = atom("c^(a+b)*f((a+b)*(c+d))");
        let input = &external * atom("dot(k(1),p(1))+dot(k(1),k(2))");
        let terms = ScalarTerms::parse(input.as_view()).unwrap();
        assert_eq!(
            terms.expression(),
            &external * atom("dot(k(1),p(1))") + &external * atom("dot(k(1),k(2))")
        );
    }

    #[test]
    fn projection_is_idempotent_for_internal_scalar_products() {
        let settings = VakintSettings::default();
        let input = atom("(a+b)*(c+d)*dot(k(1),k(2))*dot(p(1),p(2))");
        let mut projection = VacuumProjection::new(&settings, std::slice::from_ref(&input));
        let result = projection
            .project(input.as_view(), |_| Ok(Atom::one()))
            .unwrap();
        assert_eq!(result.expression(), input);
    }

    #[test]
    fn rational_epsilon_series_uses_existing_atom_coefficient_ring() {
        use symbolica::poly::series::SeriesDepth;
        let epsilon = vk_symbol!("eps");
        let source = atom("(a+b)*(c+d)/(eps*(4-2*eps))");
        let leading = source.series(epsilon, 0, SeriesDepth::relative(1)).unwrap();
        assert_eq!(leading.get_trailing_exponent(), (-1, 1));
        let result = source.series(epsilon, 0, SeriesDepth::absolute(0)).unwrap();
        // Compare the complete Laurent value: scalar ASTs remain products of
        // sums, while epsilon alone is series-expanded.
        assert_eq!(result.to_atom(), atom("(a+b)*(c+d)/(4*eps)+(a+b)*(c+d)/8"));
    }

    #[test]
    fn rank_four_kernel_has_the_fixed_minkowski_0011_component() {
        let settings = VakintSettings::default();
        let input = atom("k(1,mu)*k(1,nu)*k(1,rho)*k(1,sigma)");
        let mut projection = VacuumProjection::new(&settings, std::slice::from_ref(&input));
        projection.dimension = Atom::num(4);
        let slots = (0..4)
            .map(|ordinal| projection.slot(1, ordinal))
            .collect::<Vec<_>>();
        let metric =
            |a: usize, b: usize| VacuumProjection::metric(slots[a].clone(), slots[b].clone());
        let kernel = atom("dot(k(1),k(1))^2")
            * (metric(0, 1) * metric(2, 3)
                + metric(0, 2) * metric(1, 3)
                + metric(0, 3) * metric(1, 2))
            / Atom::num(24);
        let result = projection
            .project(input.as_view(), |_| Ok(kernel.clone()))
            .unwrap();
        let mut expression = result.expression();
        // Fixed Minkowski component mu=nu=0, rho=sigma=1: only g00*g11 survives.
        for (metric, value) in [
            ("g(mu,nu)", 1),
            ("g(rho,sigma)", -1),
            ("g(mu,rho)", 0),
            ("g(nu,sigma)", 0),
            ("g(mu,sigma)", 0),
            ("g(nu,rho)", 0),
        ] {
            expression = expression
                .replace(atom(metric).to_pattern())
                .with(Atom::num(value));
        }
        assert_eq!(expression, atom("-dot(k(1),k(1))^2/24"));
    }

    #[test]
    fn mixed_rank_two_two_has_both_fixed_minkowski_components() {
        let settings = VakintSettings::default();
        let input = atom("k(1,mu)*k(1,nu)*k(2,rho)*k(2,sigma)");
        let mut projection = VacuumProjection::new(&settings, std::slice::from_ref(&input));
        projection.dimension = Atom::num(4);
        let slots = [
            projection.slot(1, 0),
            projection.slot(1, 1),
            projection.slot(2, 0),
            projection.slot(2, 1),
        ];
        let metric =
            |a: usize, b: usize| VacuumProjection::metric(slots[a].clone(), slots[b].clone());
        // The two metric traces give A=(5*q11*q22-2*q12^2)/72 and
        // B=(4*q12^2-q11*q22)/72 in four dimensions.
        let kernel = atom("(5*dot(k(1),k(1))*dot(k(2),k(2))-2*dot(k(1),k(2))^2)/72")
            * metric(0, 1)
            * metric(2, 3)
            + atom("(4*dot(k(1),k(2))^2-dot(k(1),k(1))*dot(k(2),k(2)))/72")
                * (metric(0, 2) * metric(1, 3) + metric(0, 3) * metric(1, 2));
        let result = projection
            .project(input.as_view(), |_| Ok(kernel.clone()))
            .unwrap();
        let metrics = [
            "g(mu,nu)",
            "g(rho,sigma)",
            "g(mu,rho)",
            "g(nu,sigma)",
            "g(mu,sigma)",
            "g(nu,rho)",
        ];
        for (values, expected) in [
            ([1, -1, 0, 0, 0, 0], ["-5/72", "1/36"]),
            ([0, 0, 1, -1, 0, 0], ["1/72", "-1/18"]),
        ] {
            let mut expression = result.expression();
            for (metric, value) in metrics.iter().zip(values) {
                expression = expression
                    .replace(atom(metric).to_pattern())
                    .with(Atom::num(value));
            }
            assert_eq!(
                expression,
                atom("dot(k(1),k(1))*dot(k(2),k(2))") * atom(expected[0])
                    + atom("dot(k(1),k(2))^2") * atom(expected[1])
            );
        }
    }

    #[test]
    fn validation_precedes_odd_projection_and_bounds_collector_degrees() {
        let settings = VakintSettings::default();
        let input = atom("1+k(1,mu)");
        let mut projection = VacuumProjection::new(&settings, std::slice::from_ref(&input));
        assert!(
            projection
                .project(input.as_view(), |_| Ok(Atom::zero()))
                .is_err()
        );
        for input in [
            "dot(k(1),p(1))^-1",
            "dot(k(1),p(1))^(1/2)",
            "f(dot(k(1),p(1)))",
            "(dot(k(1),k(1))+dot(k(1),k(2)))^2147483646*dot(k(1),k(1))^2",
        ] {
            assert!(
                ScalarTerms::parse(atom(input).as_view()).is_err(),
                "{input}"
            );
        }
    }

    #[test]
    fn analytic_aliases_preserve_coefficients_and_account_for_epsilon_poles() {
        let settings = VakintSettings {
            epsilon_symbol: "eps".into(),
            ..VakintSettings::default()
        };
        let input = atom("(a+b)*(c+d)*dot(k(1),k(1))/eps^2+(a+b)*dot(k(1),k(2))/eps");
        let terms = ScalarTerms::parse(input.as_view()).unwrap();
        let (kernel, aliases, extra_orders) = terms.backend_kernel(&settings, &[]).unwrap();
        assert_eq!(extra_orders, 2);
        let restored = aliases.iter().fold(kernel, |kernel, (alias, coefficient)| {
            kernel
                .replace(alias.to_pattern())
                .with(coefficient.to_pattern())
        });
        assert_eq!(restored, input);
        assert!(
            ScalarTerms::epsilon_series(
                atom("f(eps*(a+b)*(c+d))").as_view(),
                &settings,
                symbolica::poly::series::SeriesDepth::absolute(1),
            )
            .is_err()
        );
    }

    #[test]
    fn epsilon_pole_query_includes_nested_poles_and_regular_coefficients() {
        let settings = VakintSettings {
            epsilon_symbol: "eps".into(),
            ..VakintSettings::default()
        };
        for (input, expected) in [
            ("0", 0),
            ("(a+b)*(c+d)", 0),
            ("eps^9", 0),
            ("exp(eps)-1-eps", 0),
            ("eps^-1", 1),
            ("eps^-7", 7),
            ("1/(eps*(exp(eps)-1))", 2),
            ("1/(1-cos(eps))", 2),
            ("sin(eps)/eps^4", 3),
            ("log(1+eps)/eps^3", 2),
        ] {
            assert_eq!(
                ScalarTerms::epsilon_pole_order(atom(input).as_view(), &settings).unwrap(),
                expected,
                "{input}"
            );
        }
        for input in ["f(eps)", "log(f(eps))", "log(eps)", "eps^(-1/2)"] {
            assert!(
                ScalarTerms::epsilon_pole_order(atom(input).as_view(), &settings).is_err(),
                "{input}"
            );
        }
    }

    #[test]
    fn bounded_epsilon_zero_preserves_complete_coefficients_for_final_series() {
        let settings = VakintSettings {
            epsilon_symbol: "eps".into(),
            ..VakintSettings::default()
        };
        let a = Atom::i() * atom("8*GC_10*GC_11^3");
        let dimension = atom("-4+2*eps");
        let zero = &a
            + Atom::num(4) * &a / &dimension
            + (-Atom::num(4) * &a - &a * &dimension) / &dimension;
        assert!(!zero.is_zero());
        let spectator = atom("(a+b)*(c+d)*tensor(p(1,mu),mu)");
        // This independent scalar master keeps the terms required by a
        // coefficient pole; evanescent coefficients still multiply its poles.
        let master = atom("eps^-2+3*eps^-1+5+7*eps");
        for (coefficient, pole_order, expected) in [
            (zero, 0, "0"),
            (atom("eps^2"), 0, "spectator"),
            (atom("exp(eps)-1-eps"), 0, "spectator/2"),
            (
                atom("1/(eps*(4-2*eps))"),
                1,
                "spectator/(4*eps^3)+7*spectator/(8*eps^2)+27*spectator/(16*eps)+83*spectator/32",
            ),
        ] {
            let coefficient = &spectator * coefficient;
            assert_eq!(
                ScalarTerms::epsilon_pole_order(coefficient.as_view(), &settings).unwrap(),
                pole_order
            );
            let terms = ScalarTerms(BTreeMap::from([(Atom::one(), coefficient.clone())]));
            let (kernel, aliases, extra_orders) = terms.backend_kernel(&settings, &[]).unwrap();
            assert_eq!(extra_orders, pole_order);
            let restored = aliases.iter().fold(kernel, |kernel, (alias, coefficient)| {
                kernel
                    .replace(alias.to_pattern())
                    .with(coefficient.to_pattern())
            });
            assert_eq!(restored, coefficient);
            let result = ScalarTerms::epsilon_series(
                (restored * &master).as_view(),
                &settings,
                symbolica::poly::series::SeriesDepth::absolute(0),
            )
            .unwrap();
            assert_eq!(
                result.to_atom(),
                atom(expected)
                    .replace(atom("spectator").to_pattern())
                    .with(spectator.to_pattern())
            );
        }
    }

    #[test]
    fn scalar_laurent_boundary_preserves_powered_opaque_coefficients() {
        let settings = VakintSettings {
            epsilon_symbol: "eps".into(),
            ..VakintSettings::default()
        };
        let spectator = atom("(a+b)^11*(c+d)*tensor(p(1,mu),mu)");
        let input = &spectator * atom("(1+eps)/(eps*(4-2*eps))");
        let result = ScalarTerms::epsilon_series(
            input.as_view(),
            &settings,
            symbolica::poly::series::SeriesDepth::absolute(1),
        )
        .unwrap()
        .to_atom();
        assert_eq!(
            result,
            &spectator / atom("4*eps") + &spectator * atom("3/8") + &spectator * atom("3*eps/16")
        );
    }

    #[test]
    fn dimensional_coefficients_complete_laurent_products_before_truncation() {
        let settings = VakintSettings {
            epsilon_symbol: "eps".into(),
            ..VakintSettings::default()
        };
        for (coefficient, expected) in [
            ("(4-2*eps)^2", "16/eps^2+32/eps+36"),
            ("(4-2*eps)^-1", "1/(4*eps^2)+7/(8*eps)+27/16"),
            ("((4-2*eps)-4)^2", "4"),
        ] {
            let input = atom(coefficient) * atom("eps^-2+3*eps^-1+5");
            let result = ScalarTerms::epsilon_series(
                input.as_view(),
                &settings,
                symbolica::poly::series::SeriesDepth::absolute(0),
            )
            .unwrap()
            .to_atom();
            assert_eq!(result, atom(expected), "{coefficient}");
        }
    }

    #[test]
    fn mathematical_coefficient_functions_resolve_before_laurent_truncation() {
        let settings = VakintSettings {
            epsilon_symbol: "eps".into(),
            ..VakintSettings::default()
        };
        for (input, expected) in [
            ("log(4-2*eps)/eps^2", "log(4)/eps^2-1/(2*eps)-1/8"),
            ("exp(eps)/eps^2", "eps^-2+eps^-1+1/2"),
            ("sin(eps)/eps^2", "eps^-1"),
            ("cos(eps)/eps^2", "eps^-2-1/2"),
        ] {
            let series = ScalarTerms::epsilon_series(
                atom(input).as_view(),
                &settings,
                symbolica::poly::series::SeriesDepth::absolute(0),
            )
            .unwrap();
            assert_eq!(series.to_atom(), atom(expected), "{input}");
        }
        for input in ["f(eps)", "log(f(eps))", "log(eps)", "1+eps^(1/2)"] {
            assert!(
                ScalarTerms::epsilon_series(
                    atom(input).as_view(),
                    &settings,
                    symbolica::poly::series::SeriesDepth::absolute(1),
                )
                .is_err(),
                "{input}"
            );
        }
    }
}
