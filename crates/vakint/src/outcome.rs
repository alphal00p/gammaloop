//! What became of every integral of one call.
//!
//! [`crate::VakintExpression::evaluate_integral`] returns one sum. A term that
//! is zero does not occur in it, and nothing in the sum tells a true zero from
//! a term that got lost on the way. [`Vakint::evaluate_integral_outcomes`]
//! answers per term instead: a value, a zero with the reason that was checked
//! for it, or an error. The answer list is made by mapping the input list, so
//! it has its length and its order.
//!
//! In the scalar programs of [`crate::VakintExpression::evaluate_integral`]
//! only terms with the same spectator share a reduction. Terms that the caller
//! has to keep apart never do, so reducing term by term does the same
//! reductions. They share the engine's data and its ordered step cache.

use std::fmt;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Duration, Instant};

use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::domains::rational::Rational;
use symbolica::function;

use crate::rustred_evaluation::MatchedContribution;
use crate::rustred_evaluation::masters::{MasterCatalog, combine_exact};
use crate::symbols::S;
use crate::truncation_guard::{unknown_coefficient_symbol, unknown_tail_symbol};
use crate::utils::simplify_real;
use crate::utils::vakint_macros::vk_symbol;
use crate::{
    EvaluationMethod, OrderedCacheMode, OrderedWeightArithmetic, RustRedMasterMode, Topology,
    Vakint, VakintError, VakintSettings, VakintTerm,
};

/// Orders above the window among which the first term of a series is searched
/// that is zero through the window.
const SEARCHED_ORDERS_ABOVE_WINDOW: i64 = 8;

static CONFIRMED_ZEROS: AtomicU64 = AtomicU64::new(0);
static CONFIRMATION_NANOSECONDS: AtomicU64 = AtomicU64::new(0);

/// The second reductions that this process made to confirm a zero of the first
/// one ([`ZeroReason::ZeroReduction`], [`ZeroReason::AboveWindow`]), and the
/// time they took with the search for the first order.
pub fn zero_confirmations() -> (u64, Duration) {
    (
        CONFIRMED_ZEROS.load(Ordering::Relaxed),
        Duration::from_nanos(CONFIRMATION_NANOSECONDS.load(Ordering::Relaxed)),
    )
}

/// Why an integral is zero through the requested order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ZeroReason {
    /// The integral has no scale.
    NoScale,
    /// The numerator is zero as a polynomial.
    ZeroNumerator,
    /// The numerator changes its sign under a reversal of loop momenta that
    /// leaves every propagator unchanged.
    OddNumerator,
    /// The coefficient of every independent master is exactly zero.
    ZeroReduction,
    /// The Laurent series starts at `ε^first_order`, above the highest order
    /// that was asked for.
    AboveWindow { first_order: i64 },
}

impl fmt::Display for ZeroReason {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoScale => write!(f, "no scale"),
            Self::ZeroNumerator => write!(f, "zero numerator"),
            Self::OddNumerator => write!(f, "odd numerator"),
            Self::ZeroReduction => write!(f, "every reduction coefficient is zero"),
            Self::AboveWindow { first_order } => {
                write!(f, "first term at ε^{first_order}, above the window")
            }
        }
    }
}

/// What became of one integral.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum IntegralOutcome {
    /// Its nonzero value through the requested order.
    Value(Atom),
    /// Zero through the requested order, for this reason.
    Zero(ZeroReason),
}

impl IntegralOutcome {
    /// The value; zero for every reason.
    pub fn into_atom(self) -> Atom {
        match self {
            Self::Value(value) => value,
            Self::Zero(_) => Atom::Zero,
        }
    }

    pub fn zero_reason(&self) -> Option<ZeroReason> {
        match self {
            Self::Value(_) => None,
            Self::Zero(reason) => Some(*reason),
        }
    }
}

/// The reduction of one matched term to masters.
type Reduction<'a> = &'a dyn Fn(&VakintSettings, MatchedContribution) -> Result<Atom, VakintError>;

impl Vakint {
    /// Evaluate every vacuum integral of `terms` on its own and say what became
    /// of it: entry `i` of the answer belongs to `terms[i]`. The outer error is
    /// one of the whole call (an interrupt, a resource limit).
    ///
    /// A zero is returned only with a reason that was checked for this
    /// integral. Everything else is [`VakintError::MissingIntegral`], among it
    /// a zero of a numerical method and every p-integral.
    pub fn evaluate_integral_outcomes(
        &self,
        settings: &VakintSettings,
        terms: &[VakintTerm],
    ) -> Result<Vec<Result<IntegralOutcome, VakintError>>, VakintError> {
        self.outcomes_with(settings, terms, &|settings, contribution| {
            self.rustred_reduce_ordered(settings, vec![contribution], None, None)
        })
    }

    fn outcomes_with(
        &self,
        settings: &VakintSettings,
        terms: &[VakintTerm],
        reduce: Reduction<'_>,
    ) -> Result<Vec<Result<IntegralOutcome, VakintError>>, VakintError> {
        let _timing = crate::timing::lower();
        // As in `evaluate_integral`: unknown master coefficients are carried
        // inside and refused once, here on the value of each term.
        let boundary = crate::public_result_boundary();
        let carried = boundary
            .as_ref()
            .map(|_| crate::unknown_master_coefficients_carried(settings));
        let inner = carried.as_ref().unwrap_or(settings);
        settings.with_resource_budget(|| {
            terms
                .iter()
                .enumerate()
                .map(|(index, term)| {
                    crate::execution::checkpoint()?;
                    Ok(self
                        .integral_outcome(inner, index, term, reduce)
                        .and_then(|outcome| {
                            if boundary.is_some()
                                && let IntegralOutcome::Value(value) = &outcome
                            {
                                self.refuse_unknown_master_coefficients(settings, value)?;
                            }
                            Ok(outcome)
                        }))
                })
                .collect()
        })
    }

    fn integral_outcome(
        &self,
        settings: &VakintSettings,
        index: usize,
        input: &VakintTerm,
        reduce: Reduction<'_>,
    ) -> Result<IntegralOutcome, VakintError> {
        let mut term = input.clone();
        if !term.normalize_propagator()? {
            return Ok(IntegralOutcome::Zero(ZeroReason::NoScale));
        }
        if term.numerator.is_zero() {
            return Ok(IntegralOutcome::Zero(ZeroReason::ZeroNumerator));
        }
        let matched = term.prepare_integral_specs(self, settings, None)?;
        let loops = matched.canonical_topology.get_integral().n_loops;
        let highest_order = settings.number_of_terms_in_epsilon_expansion - loops as i64 - 1;
        let missing = |detail: String| VakintError::MissingIntegral {
            integral: input.integral.to_string(),
            numerator: input.numerator.to_string(),
            highest_order,
            detail,
        };
        if matches!(matched.canonical_topology, Topology::Propagator(_)) {
            return Err(missing("p-integrals have no outcome per term".into()));
        }
        let method = self
            .evaluation_method(settings, &matched.canonical_topology)
            .ok_or_else(|| {
                VakintError::NoEvaluationMethodFound(term.integral.to_string(), highest_order)
            })?;

        let supported =
            |settings: &VakintSettings| method.supports(settings, &matched.canonical_topology);

        if let EvaluationMethod::RustRed(options) = method {
            let mode = options.master_mode;
            let reduced = |settings: &VakintSettings| -> Result<Atom, VakintError> {
                let raw = reduce(
                    settings,
                    MatchedContribution {
                        numerator: term.numerator.clone(),
                        matched: matched.clone(),
                    },
                )?;
                Ok(MasterCatalog::combine_master_coefficients(
                    raw,
                    crate::rustred_evaluation::postprocessing_threads(settings),
                ))
            };
            let raw = reduced(settings)?;
            let value = self.finalize_rustred(raw.clone(), settings, loops, mode, None)?;
            let value = if mode == RustRedMasterMode::Numerical {
                self.resolve_rustred_numerical(
                    crate::rustred_evaluation::combine_exact(value),
                    settings,
                )?
            } else {
                value
            };
            if !value.expand().is_zero() {
                return Ok(IntegralOutcome::Value(value));
            }
            if let Some(reason) = zero_by_numerator(input, loops) {
                return Ok(IntegralOutcome::Zero(reason));
            }
            let in_basis = |raw: &Atom| -> Result<Atom, VakintError> {
                Ok(self
                    .rustred_data()?
                    .masters
                    .in_independent_masters(raw, settings))
            };
            // The weights of the reduction may be modular images and its steps
            // come from a cache. A zero stands only if a second reduction, with
            // exact weights and without the cache, has it for the same reason:
            // no term at all, or none through the window and one above it.
            let started = Instant::now();
            let confirmed = || -> Result<ZeroReason, VakintError> {
                let mut exact = settings.clone();
                exact.ordered_weight_arithmetic = OrderedWeightArithmetic::exact();
                exact.ordered_cache.mode = OrderedCacheMode::Off;
                let again = reduced(&exact)?;
                match (in_basis(&raw)?.is_zero(), in_basis(&again)?.is_zero()) {
                    (true, true) => Ok(ZeroReason::ZeroReduction),
                    (false, false) => {
                        first_order_above(settings, highest_order, 0, &supported, &|deeper| {
                            self.finalize_rustred(
                                again.clone(),
                                deeper,
                                loops,
                                RustRedMasterMode::Symbolic,
                                None,
                            )
                        })
                        .map_err(missing)
                    }
                    (nothing, _) => Err(missing(format!(
                        "the reduction gave {}, with exact weights and without the cache {}",
                        if nothing {
                            "nothing"
                        } else {
                            "a term above the window"
                        },
                        if nothing { "a term" } else { "nothing" },
                    ))),
                }
            };
            let confirmed = confirmed();
            CONFIRMED_ZEROS.fetch_add(1, Ordering::Relaxed);
            CONFIRMATION_NANOSECONDS.fetch_add(
                u64::try_from(started.elapsed().as_nanos()).unwrap_or(u64::MAX),
                Ordering::Relaxed,
            );
            return confirmed.map(IntegralOutcome::Zero);
        }

        let evaluated = |settings: &VakintSettings| -> Result<Atom, VakintError> {
            let value = method.reduce_integral(
                self,
                settings,
                term.numerator.as_view(),
                &matched,
                index,
            )?;
            Ok(simplify_real(value.as_view()))
        };
        let numerical = method.numerical_output();
        let value = evaluated(settings)?;
        let value = if numerical {
            self.resolve_rustred_numerical(
                crate::rustred_evaluation::combine_exact(value),
                settings,
            )?
        } else {
            value
        };
        if !value.expand().is_zero() {
            return Ok(IntegralOutcome::Value(value));
        }
        if let Some(reason) = zero_by_numerator(input, loops) {
            return Ok(IntegralOutcome::Zero(reason));
        }
        if numerical {
            return Err(missing(format!(
                "{} gave a numerical zero, which states no reason",
                method.backend_name()
            )));
        }
        // Each depth is a reduction of its own.
        first_order_above(settings, highest_order, 1, &supported, &evaluated)
            .map(IntegralOutcome::Zero)
            .map_err(missing)
    }
}

/// The lowest order of `ε` in a series, `None` for zero. The error says why it
/// is not known: `value` is no Laurent series in `ε`, or the coefficient of
/// that order is not available.
fn leading_order(value: &Atom, settings: &VakintSettings) -> Result<Option<i64>, String> {
    /// More than the depth of any pole: the powers are read as positive ones.
    const POLES: i64 = 64;
    let symbol = vk_symbol!(&settings.epsilon_symbol);
    let epsilon = Atom::var(symbol);
    let power = |order: i64| epsilon.pow(Atom::num(order + POLES));
    let mut leading: Option<(i64, Atom)> = None;
    for (monomial, coefficient) in (value * power(0))
        .expand()
        .coefficient_list::<i32>(std::slice::from_ref(&epsilon))
    {
        if combine_exact(coefficient.clone()).is_zero() {
            continue;
        }
        let order = (-POLES..=POLES)
            .find(|order| monomial == power(*order))
            .filter(|_| !coefficient.contains_symbol(symbol))
            .ok_or_else(|| format!("no Laurent series in ε: {value}"))?;
        if leading.as_ref().is_none_or(|(least, _)| order < *least) {
            leading = Some((order, coefficient));
        }
    }
    let Some((order, coefficient)) = leading else {
        return Ok(None);
    };
    if value.contains_symbol(unknown_tail_symbol())
        || coefficient.contains_symbol(unknown_coefficient_symbol())
    {
        return Err(format!("the coefficient of ε^{order} is not available"));
    }
    Ok(Some(order))
}

/// The first order of a series that is zero through `highest_order`: `series`
/// is asked for more orders, one at a time from `highest_order + from`, as far
/// as they are `supported`. The error says what was found instead, among it a
/// longer series that contradicts the zero.
fn first_order_above(
    settings: &VakintSettings,
    highest_order: i64,
    from: i64,
    supported: &dyn Fn(&VakintSettings) -> bool,
    series: &dyn Fn(&VakintSettings) -> Result<Atom, VakintError>,
) -> Result<ZeroReason, String> {
    // The census notes the orders that a caller asked for, not these.
    crate::census::with_master_collector(None, || {
        for extra in from..=SEARCHED_ORDERS_ABOVE_WINDOW {
            let mut deeper = settings.clone();
            deeper.number_of_terms_in_epsilon_expansion += extra;
            let through = highest_order + extra;
            let unavailable = |reason: String| {
                format!(
                    "zero through ε^{highest_order}, and ε^{through} is not available: {reason}"
                )
            };
            if !supported(&deeper) {
                return Err(unavailable("the method does not go that far".into()));
            }
            let value = series(&deeper).map_err(|error| unavailable(error.to_string()))?;
            let Some(first_order) = leading_order(&value, settings).map_err(unavailable)? else {
                continue;
            };
            return if extra > 0 && first_order == through {
                Ok(ZeroReason::AboveWindow { first_order })
            } else {
                Err(format!(
                    "zero through ε^{highest_order}, but the series through ε^{through} starts at \
                     ε^{first_order}"
                ))
            };
        }
        Err(format!(
            "zero through ε^{}, without a reason",
            highest_order + SEARCHED_ORDERS_ABOVE_WINDOW
        ))
    })
}

/// The zeros that the integrand shows without a reduction.
fn zero_by_numerator(term: &VakintTerm, loops: usize) -> Option<ZeroReason> {
    let numerator = term.numerator.expand();
    if numerator.is_zero() {
        return Some(ZeroReason::ZeroNumerator);
    }
    let momenta = propagator_momenta(term.integral.as_view())?;
    (1..1u32 << loops)
        .any(|reversed| {
            let reverse = |atom: &Atom| {
                (0..loops)
                    .filter(|index| (reversed >> index) & 1 == 1)
                    .fold(atom.clone(), |atom, index| {
                        let momentum = function!(S.k, Atom::num(index as i64 + 1), S.any___);
                        atom.replace(momentum.to_pattern())
                            .with((-momentum).to_pattern())
                    })
                    .expand()
            };
            momenta.iter().all(|momentum| {
                let image = reverse(momentum);
                (&image - momentum).expand().is_zero() || (&image + momentum).expand().is_zero()
            }) && (reverse(&numerator) + &numerator).expand().is_zero()
        })
        .then_some(ZeroReason::OddNumerator)
}

/// The momenta of the propagators of `topo(prop(id, edge, momentum, mass,
/// power) * ...)` that occur with a power other than zero. `None` for a short
/// form, which does not state them.
fn propagator_momenta(integral: AtomView<'_>) -> Option<Vec<Atom>> {
    let mut momenta = Vec::new();
    let mut complete = true;
    integral.visitor(&mut |view| {
        let AtomView::Fun(f) = view else {
            return true;
        };
        if f.get_symbol() != S.prop {
            return true;
        }
        let arguments: Vec<_> = f.iter().collect();
        if let [_, _, momentum, _, power] = arguments[..] {
            if !Rational::try_from(power).is_ok_and(|power| power.is_zero()) {
                momenta.push(momentum.expand());
            }
        } else {
            complete = false;
        }
        false
    });
    (complete && !momenta.is_empty()).then_some(momenta)
}

#[cfg(test)]
#[path = "outcome_tests.rs"]
mod tests;
