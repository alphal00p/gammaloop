//! The symbols introduced by the extraction.

use spenso::symbolica_init_lazy_static;
use symbolica::atom::{Atom, AtomView, Symbol};
use symbolica::symbol;

/// Symbols of the closed-form vacuum integrals and of the intermediate
/// integrand; see [`SYMBOLS`].
pub struct CountertermSymbols {
    /// `feynkit_counterterm::egamma(eps) = e^(gamma_E eps) Gamma(1 + eps)`, the
    /// universal factor of every one-loop vacuum integral (report eq:tadpole in
    /// the MS-bar measure).
    pub egamma: Symbol,
    /// `feynkit_counterterm::zeta(k)`, the Riemann zeta value `zeta(k)` in the
    /// expansion of `egamma`.
    pub zeta: Symbol,
    /// `feynkit_counterterm::vacuum_propagator`, the scalar `1/(k^2 - M_UV^2)`
    /// of the loop momentum between the Taylor operator and the integration.
    pub vacuum_propagator: Symbol,
}

symbolica_init_lazy_static! {
    /// The extraction's symbols.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_counterterm::SYMBOLS;
    ///
    /// assert_eq!(SYMBOLS.egamma.get_name(), "feynkit_counterterm::egamma");
    /// ```
    pub static SYMBOLS, SYMBOLS_INNER: CountertermSymbols = || CountertermSymbols {
        egamma: symbol!("feynkit_counterterm::egamma"),
        zeta: symbol!("feynkit_counterterm::zeta"),
        vacuum_propagator: symbol!("feynkit_counterterm::vacuum_propagator"),
    };
}

/// The power of `variable` in a monomial `variable^n` (`1` for the variable,
/// `0` for one), or `None` for any other atom.
pub(crate) fn power_of(monomial: AtomView<'_>, variable: Symbol) -> Option<i64> {
    match monomial {
        AtomView::Num(_) if monomial == Atom::one().as_view() => Some(0),
        AtomView::Var(var) if var.get_symbol() == variable => Some(1),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            match base {
                AtomView::Var(var) if var.get_symbol() == variable => i64::try_from(exponent).ok(),
                _ => None,
            }
        }
        _ => None,
    }
}
