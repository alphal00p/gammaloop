//! The shared p-integral finalizer: normalization, Laurent expansion and
//! master substitution of [`ReducedPropagatorValue`]s, for every backend.
//!
//! With `Q² = -dot(p,p)` and the per-loop normalization `F` of the settings,
//!
//! ```text
//! I = Σ_w [F·i·π^(d/2)·εG(1,1)]^L · (Q²)^w · (Q²/μ²)^(-Lε) · (μ²)^(-Lε) · reduced_w
//! ```
//!
//! (`docs/p_integrals.md`, section 4). The logarithms of `(Q²/μ²)^(-Lε)` and
//! `(μ²)^(-Lε)` stay separate placeholders until the end, mirroring the vacuum
//! `logmUVmu`/`log_mu_sq` split, so that normalizations carrying
//! `exp(log_mu_sq)^(εL)` (MSbar, GScheme) cancel `(μ²)^(-Lε)` symbolically.

use symbolica::atom::{Atom, AtomCore, Symbol};
use symbolica::function;
use symbolica::transcendental::gamma;

use super::master_catalogue::PMasterSource;
use super::{ReducedPropagatorValue, external_head};
use crate::rustred_evaluation::RustRedMasterMode;
use crate::symbols::S;
use crate::utils::simplify_real;
use crate::utils::vakint_macros::{vk_parse, vk_symbol};
use crate::{Vakint, VakintError, VakintSettings};

/// Placeholder for `log(Q²/μ²) = log(-dot(p,p)/mursq)`.
fn log_q_mu() -> Symbol {
    vk_symbol!("logQ2mu")
}

/// Placeholder for `log(μ²)`, as in the normalization factors.
fn log_mu() -> Symbol {
    vk_symbol!("log_mu_sq")
}

/// `Γ(1 + c·ε)` with a rational `c` (`Γ(1)` stays exact as `1`).
pub(crate) fn gamma_one_plus(c: i64, epsilon: &Atom) -> Atom {
    gamma().call(Atom::num(1) + Atom::num(c) * epsilon)
}

/// `PG(x1, x2) = (1+x1+x2)·G(1+x1ε, 1+x2ε)/(ε·G(1,1))`, Forcer's
/// `GschemeConstants(x1,x2)`, written with `Γ(1 + cε)` only:
///
/// ```text
/// Γ(1+(1+s)ε) Γ(1-(1+x1)ε) Γ(1-(1+x2)ε) (1-2ε) Γ(1-2ε)
/// / (ε Γ(1+x1ε) Γ(1+x2ε) (1-(2+s)ε) Γ(1-(2+s)ε) Γ(1+ε) Γ(1-ε)²),   s = x1+x2.
/// ```
pub(crate) fn pg_value(x1: i64, x2: i64, epsilon: Symbol) -> Atom {
    let e = Atom::var(epsilon);
    let s = x1 + x2;
    let numerator = gamma_one_plus(1 + s, &e)
        * gamma_one_plus(-(1 + x1), &e)
        * gamma_one_plus(-(1 + x2), &e)
        * (Atom::num(1) - Atom::num(2) * &e)
        * gamma_one_plus(-2, &e);
    let denominator = &e
        * gamma_one_plus(x1, &e)
        * gamma_one_plus(x2, &e)
        * (Atom::num(1) - Atom::num(2 + s) * &e)
        * gamma_one_plus(-(2 + s), &e)
        * gamma_one_plus(1, &e)
        * gamma_one_plus(-1, &e).pow(Atom::num(2));
    numerator / denominator
}

/// Marks the first omitted order of a truncated `log Γ(1+cε)`.
#[cfg(test)]
fn gamma_tail() -> Symbol {
    vk_symbol!("GammaSeriesTail")
}

/// `n + c·ε` of a linear Γ argument, with integer `n` and rational `c`.
#[cfg(test)]
fn linear_argument(argument: symbolica::atom::AtomView, epsilon: Symbol) -> Option<(i64, Atom)> {
    let argument = argument.to_owned().expand();
    let e = Atom::var(epsilon);
    let slope = argument.coefficient(e.as_view()).expand();
    let constant = argument
        .replace(e.to_pattern())
        .with(Atom::Zero.to_pattern())
        .expand();
    let n = crate::get_integer_from_atom(constant.as_view())?;
    (matches!(slope.as_view(), symbolica::atom::AtomView::Num(_))
        && (Atom::num(n) + &slope * &e - &argument).expand().is_zero())
    .then_some((n, slope))
}

/// Every `Γ(n + cε)` with integer `n` and rational `c` written as a rational
/// function of `ε` times `Γ(1+cε) = exp(-γcε + Σ_(k=2..=depth) (-1)^k ζ(k)(cε)^k/k)`,
/// the exponent ending in `ε^(depth+1)·GammaSeriesTail`. Symbolica then
/// expands the exponentials; other Γ functions are left unchanged.
#[cfg(test)]
pub(crate) fn expand_gamma_functions(expression: &Atom, epsilon: Symbol, depth: i64) -> Atom {
    use symbolica::transcendental::{euler_gamma, zeta};
    let e = Atom::var(epsilon);
    expression
        .replace(function!(gamma(), Atom::var(S.x_)).to_pattern())
        .with_map(move |matched| {
            let argument = matched.get(S.x_).unwrap().to_atom();
            let Some((n, c)) = linear_argument(argument.as_view(), epsilon) else {
                return function!(gamma(), argument);
            };
            let z = &c * &e;
            let mut rational = Atom::num(1);
            for m in 1..n {
                rational *= Atom::num(m) + &z;
            }
            for m in n..=0 {
                rational /= Atom::num(m) + &z;
            }
            if c.is_zero() {
                return rational;
            }
            let mut exponent = -Atom::var(euler_gamma()) * &z;
            for k in 2..=depth {
                let sign = if k % 2 == 0 { 1 } else { -1 };
                exponent += Atom::num(sign) * zeta().call(Atom::num(k)) * z.pow(Atom::num(k))
                    / Atom::num(k);
            }
            exponent += e.pow(Atom::num(depth + 1)) * Atom::var(gamma_tail());
            rational * function!(Symbol::EXP, exponent)
        })
}

/// The Laurent series of `expression` through `ε^order`, with every linear
/// Γ function expanded deep enough: the depth grows until no truncated
/// `log Γ` tail reaches the requested order.
#[cfg(test)]
pub(crate) fn gamma_series(
    expression: &Atom,
    epsilon: Symbol,
    order: i64,
) -> Result<Atom, VakintError> {
    let expression = Vakint::normalize_gamma_functions(expression.as_view());
    let mut depth = order.max(0) + 8;
    loop {
        let expanded = expand_gamma_functions(&expression, epsilon, depth);
        let series = truncated_exponentials(&expanded, epsilon, depth + 1)
            .series(
                epsilon,
                Atom::Zero.as_view(),
                symbolica::domains::rational::Rational::from(order),
            )
            .map_err(|error| VakintError::SymbolicaError(error.to_string()))?
            .to_atom()
            .expand();
        if !series.contains_symbol(gamma_tail()) {
            return Ok(series);
        }
        if depth > 256 {
            return Err(VakintError::EvaluationError(
                "Γ expansion beyond depth 256 in a p-integral".into(),
            ));
        }
        depth *= 2;
    }
}

/// Tests: every `exp(P)` with `P` a polynomial in `ε` without constant term
/// written as its power series `Σ_k P^k/k!` truncated after `ε^through`
/// (multiplied and truncated term by term). Symbolica's generic series of
/// `exp` of the nested Γ exponent grows steeply with the depth (4.6 s at
/// relative depth 6, over 20 s at 7 on one `products_with_unknown_tails`
/// trial; the test then ran past 30 minutes). Truncating at the Γ tail's own
/// order `ε^(depth+1)` is exact for [`gamma_series`]: a dropped coefficient can
/// only reach the requested order if the tail term below it does too, and then
/// the depth is doubled.
#[cfg(test)]
fn truncated_exponentials(expression: &Atom, epsilon: Symbol, through: i64) -> Atom {
    use symbolica::atom::AtomView;
    // the ε degree of a monomial (None: not a monomial in ε)
    let degree = move |term: AtomView<'_>| -> Option<i64> {
        let factor = |f: AtomView<'_>| -> Option<i64> {
            match f {
                AtomView::Var(v) if v.get_symbol() == epsilon => Some(1),
                AtomView::Pow(p) => {
                    let (base, exponent) = p.get_base_exp();
                    match base {
                        AtomView::Var(v) if v.get_symbol() == epsilon => crate::get_integer_from_atom(exponent),
                        _ if !f.contains_symbol(epsilon) => Some(0),
                        _ => None,
                    }
                }
                _ if !f.contains_symbol(epsilon) => Some(0),
                _ => None,
            }
        };
        match term {
            AtomView::Mul(m) => m.iter().map(factor).sum(),
            other => factor(other),
        }
    };
    let truncate = move |atom: &Atom| -> Option<Atom> {
        let expanded = atom.expand();
        let terms = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().collect::<Vec<_>>(),
            view => vec![view],
        };
        let mut kept = Vec::new();
        for term in terms {
            if degree(term)? <= through {
                kept.push(term.to_owned());
            }
        }
        Some(Atom::add_many(kept.iter()))
    };
    expression
        .replace(function!(Symbol::EXP, Atom::var(S.x_)).to_pattern())
        .with_map(move |matched| {
            let argument = matched.get(S.x_).unwrap().to_atom();
            let original = function!(Symbol::EXP, argument.clone());
            let Some(argument) = truncate(&argument) else { return original };
            let terms = match argument.as_view() {
                AtomView::Add(sum) => sum.iter().collect::<Vec<_>>(),
                view => vec![view],
            };
            // a polynomial in ε without constant term
            if terms.iter().any(|t| !matches!(degree(*t), Some(d) if d >= 1)) {
                return original;
            }
            let mut sum = Atom::num(1);
            let mut term = Atom::num(1);
            for k in 1..=through.max(0) {
                let Some(next) = truncate(&(&term * &argument)) else { return original };
                term = next / Atom::num(k);
                if term.is_zero() {
                    break;
                }
                sum += &term;
            }
            sum
        })
}

/// Expand the arguments of all exponentials so that merged factors such as
/// `exp(εL·log_mu_sq)·exp(-εL·(logQ2mu+log_mu_sq))` cancel exactly.
fn expand_exponents(expression: &Atom) -> Atom {
    expression
        .replace(function!(Symbol::EXP, Atom::var(S.x_)).to_pattern())
        .with_map(|matched| function!(Symbol::EXP, matched.get(S.x_).unwrap().to_atom().expand()))
}

/// The finalized p-integral `Σ_w ...` of the module documentation, in
/// `mode`: `Retain` keeps the exact `ε` dependence and the masters `PG`,
/// `PMaster` and the Gamma tags `PGamma`; `Symbolic` and `Numerical` expand
/// through `ε^(number_of_terms_in_epsilon_expansion - L - 1)` with `PG` and
/// `PGamma` expanded exactly and `PMaster` substituted from the Forcer table (constants stay
/// symbolic; the numerical boundary of the caller evaluates them). A surviving
/// unknown master tail is a [`crate::truncation_guard::MissingMasterOrders`]
/// error naming `backend`. Malformed `PG`, `PGamma` and `PMaster` are errors
/// in every mode ([`super::compare::check_symbols`]).
pub(crate) fn finalize(
    values: &[ReducedPropagatorValue],
    loops: usize,
    external: &Atom,
    settings: &VakintSettings,
    mode: RustRedMasterMode,
    backend: &str,
) -> Result<Atom, VakintError> {
    let _timing = crate::timing::reduce();
    let _step = crate::timing::finalize();
    finalize_with(
        values,
        loops,
        external,
        settings,
        mode,
        backend,
        PMasterSource::forcer(),
    )
}

/// [`finalize`] with the p masters of `source`: the Forcer table and, when
/// `source` carries one, a p master catalogue (five-loop masters; WP5 of the
/// five-loop p plan). Before the expansion, `PResidual` terminals are replaced
/// by their master map rows and the missing-master guard runs; after the `Oep`
/// guard, numerical-only coefficients are checked against
/// `run_time_decimal_precision` ([`super::master_catalogue`]). With
/// [`PMasterSource::forcer`] this is exactly [`finalize`].
pub(crate) fn finalize_with(
    values: &[ReducedPropagatorValue],
    loops: usize,
    external: &Atom,
    settings: &VakintSettings,
    mode: RustRedMasterMode,
    backend: &str,
    source: PMasterSource<'_>,
) -> Result<Atom, VakintError> {
    let _timing = crate::timing::reduce();
    let _step = crate::timing::finalize();
    let epsilon = vk_symbol!(&settings.epsilon_symbol);
    let (head, _) = external_head(external)?;
    let square = function!(S.dot, &head, &head);
    let mut reduced = Atom::Zero;
    for value in values {
        let sign = if value.scale_power % 2 == 0 { 1 } else { -1 };
        reduced +=
            Atom::num(sign) * square.pow(Atom::num(value.scale_power)) * value.value().as_ref();
    }
    if reduced.is_zero() {
        return Ok(Atom::Zero);
    }
    let reduced = source.resolve_terminals(&reduced, mode, epsilon)?;
    // The five-loop master basis (`settings.p_master_basis`): with the
    // default `Original` nothing below runs and no symbol is created. It is
    // applied to five-loop values only: its exchanges replace five-loop
    // GGPPSS masters, which a value of fewer loops (finalized with a
    // catalogue for its residual terminals) does not contain, and its data
    // is the five-loop package's.
    let extended;
    let (reduced, source) = match (settings.p_master_basis, source.catalogue()) {
        (super::master_basis::PMasterBasis::PoleBounded, Some(catalogue)) if loops >= 5 => {
            let basis = super::master_basis::load(source.masters_directory())?;
            extended = basis.extended_catalogue(catalogue)?;
            let rotated = super::phases::time("finalize.master_basis", || {
                basis.rotate(&reduced, &extended, epsilon)
            })?;
            let record = basis.record();
            log::info!(
                "vakint p result in the {} master basis: data {}, sha256 {}, layers {:?}",
                record.basis,
                record.data_version,
                record.sha256,
                record.layers
            );
            (rotated, source.with_catalogue(&extended))
        }
        _ => (reduced, source),
    };
    source.require_coefficients(&reduced, mode)?;
    super::compare::check_symbols_with(&reduced, &source.extra_names())?;
    let l = loops as i64;
    let normalization = settings
        .get_staged_integral_normalization_factor_atom()?
        .replace(S.n_loops.to_pattern())
        .with(Atom::num(l).to_pattern());
    let measure = vk_parse!(&format!(
        "(𝑖*𝜋^(2-({eps}))*Gamma(1+{eps})*Gamma(1-{eps})^2/Gamma(2-2*{eps}))^{l}\
         *exp(-logQ2mu-log_mu_sq)^({eps}*{l})",
        eps = settings.epsilon_symbol
    ))
    .map_err(|error| VakintError::SymbolicaError(error.to_string()))?;
    let mut result = if mode == RustRedMasterMode::Retain {
        let total = super::phases::time("finalize.normalize_gamma", || {
            Vakint::normalize_gamma_functions((&normalization * &measure * &reduced).as_view())
        });
        super::phases::time("finalize.simplify_expand_exp", || {
            expand_exponents(&simplify_real(total.as_view()))
        })
    } else {
        let target = settings.number_of_terms_in_epsilon_expansion - l - 1;
        let prefactor = Vakint::normalize_gamma_functions((normalization * measure).as_view());
        let expanded = super::laurent::expand_with(
            &prefactor,
            &reduced,
            epsilon,
            target,
            &|name, epsilon| source.expansion(name, epsilon),
        )?;
        crate::truncation_guard::ensure_known_orders(
            &expanded,
            epsilon,
            Some(target),
            &source.backend(backend),
            |master| source.describe(master),
        )?;
        source.ensure_unknown_coefficients(
            &expanded,
            epsilon,
            Some(target),
            &source.backend(backend),
            settings.allow_unknown_master_coefficients,
        )?;
        let expanded =
            source.resolve_values(expanded, mode, settings.run_time_decimal_precision)?;
        simplify_real(expanded.as_view())
    };
    if !settings.use_dot_product_notation {
        result = super::phases::time("finalize.convert_from_dot", || {
            Vakint::convert_from_dot_notation(result.as_view())
        });
    }
    let mursq = Atom::var(vk_symbol!(&settings.mu_r_sq_symbol));
    let log_q = function!(Symbol::LOG, -square / &mursq);
    Ok(result
        .replace(Atom::var(log_q_mu()).to_pattern())
        .with(log_q.to_pattern())
        .replace(Atom::var(log_mu()).to_pattern())
        .with(function!(Symbol::LOG, mursq).to_pattern()))
}

/// RE-FINALISATION of a `Retain` result (helper VH, lane l5-stage1, 2026-11-18):
/// the `Symbolic` / `Numerical` value of a p-integral sum from its finalized
/// `Retain` value `retained`, WITHOUT the reduction. `Retain` keeps the exact
/// `ε` dependence: [`finalize_with`] writes `normalize_gamma(F^L·measure·reduced)`
/// (masters `PG`, `PMaster`, Gamma tags `PGamma`, terminals `PResidual` kept,
/// the scale logarithms already resolved into `(-dot(p,p)/μ²)^(-Lε)`). Each
/// top-level term of `retained` is split into its master-free factors (the
/// prefactor: scale power, `π` power, ...) and the rest (a polynomial in the
/// masters with coefficients rational in `ε`), and expanded exactly as
/// [`finalize_with`] expands `prefactor × reduced` in `mode`: terminals
/// resolved first, the Laurent expansion through `ε^(terms - L - 1)`, the
/// unknown-tail guard, the value resolution. Exact Laurent products make the
/// result the same mathematical object as the full evaluation in `mode`; the
/// caller proves the bytes equal on its own records. The pole-bounded master
/// basis is refused (a `Retain` value is already rotated; not needed here).
pub(crate) fn refinalise_with(
    retained: &Atom,
    loops: usize,
    settings: &VakintSettings,
    mode: RustRedMasterMode,
    backend: &str,
    source: PMasterSource<'_>,
) -> Result<Atom, VakintError> {
    if mode == RustRedMasterMode::Retain {
        return Err(VakintError::EvaluationError(
            "re-finalisation of a Retain value into Retain: nothing to do".into(),
        ));
    }
    if settings.p_master_basis != super::master_basis::PMasterBasis::Original {
        return Err(VakintError::EvaluationError(
            "re-finalisation in the pole-bounded master basis is not supported".into(),
        ));
    }
    if retained.contains_symbol(log_q_mu()) || retained.contains_symbol(log_mu()) {
        return Err(VakintError::EvaluationError(
            "re-finalisation: the Retain value still holds the scale-logarithm placeholders".into(),
        ));
    }
    let epsilon = vk_symbol!(&settings.epsilon_symbol);
    let target = settings.number_of_terms_in_epsilon_expansion - loops as i64 - 1;
    let masters = [
        super::pg_symbol(),
        super::p_master_symbol(),
        super::p_gamma_symbol(),
        super::p_residual_symbol(),
    ];
    let has_master =
        |view: symbolica::atom::AtomView| masters.iter().any(|m| view.contains_symbol(*m));
    let terms: Vec<Atom> = match retained.as_view() {
        symbolica::atom::AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect(),
        _ => vec![retained.clone()],
    };
    let mut expanded = Atom::Zero;
    for term in terms {
        let (mut prefactor, mut reduced) = (Atom::num(1), Atom::num(1));
        match term.as_view() {
            symbolica::atom::AtomView::Mul(product) => {
                for factor in product.iter() {
                    if has_master(factor) {
                        reduced *= factor.to_owned();
                    } else {
                        prefactor *= factor.to_owned();
                    }
                }
            }
            view if has_master(view) => reduced = term.clone(),
            _ => prefactor = term.clone(),
        }
        let reduced = source.resolve_terminals(&reduced, mode, epsilon)?;
        source.require_coefficients(&reduced, mode)?;
        super::compare::check_symbols_with(&reduced, &source.extra_names())?;
        let prefactor = Vakint::normalize_gamma_functions(prefactor.as_view());
        expanded += super::laurent::expand_with(
            &prefactor,
            &reduced,
            epsilon,
            target,
            &|name, epsilon| source.expansion(name, epsilon),
        )?;
    }
    let expanded = expanded.expand();
    crate::truncation_guard::ensure_known_orders(
        &expanded,
        epsilon,
        Some(target),
        &source.backend(backend),
        |master| source.describe(master),
    )?;
    source.ensure_unknown_coefficients(
        &expanded,
        epsilon,
        Some(target),
        &source.backend(backend),
        settings.allow_unknown_master_coefficients,
    )?;
    let expanded = source.resolve_values(expanded, mode, settings.run_time_decimal_precision)?;
    let mut result = simplify_real(expanded.as_view());
    if !settings.use_dot_product_notation {
        result = Vakint::convert_from_dot_notation(result.as_view());
    }
    Ok(result)
}

/// At most this many `PResidual` symbols are named (test helper).
#[cfg(test)]
const NAMED_RESIDUALS: usize = 8;

/// The distinct `PResidual(..)` symbols of `expression` (at most
/// [`NAMED_RESIDUALS`], then a count). The finalizer itself resolves them
/// through [`super::master_catalogue::PMasterSource::resolve_terminals`].
#[cfg(test)]
pub(crate) fn unevaluated_terminals(expression: &Atom) -> Vec<String> {
    let mut found = std::collections::BTreeSet::new();
    expression.visitor(&mut |part| {
        if let symbolica::atom::AtomView::Fun(function) = part
            && function.get_symbol() == super::p_residual_symbol()
        {
            found.insert(part.to_owned().to_string());
            return false;
        }
        true
    });
    let total = found.len();
    let mut named = found.into_iter().take(NAMED_RESIDUALS).collect::<Vec<_>>();
    if total > NAMED_RESIDUALS {
        named.push(format!("{} more", total - NAMED_RESIDUALS));
    }
    named
}

#[cfg(test)]
pub(crate) mod tests;
