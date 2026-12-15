//! An opt-in fast route for scalar unit-mass vacuum integrals at one to three
//! loops: the glue between Vakint's matching, RustRed's reducer, the
//! canonical row cache ([`super::canonical_ibp_cache`]) and the exact
//! rational arithmetic in the regulator ([`super::fast_laurent`]).
//!
//! # Contract
//!
//! [`Vakint::evaluate_scalar_vacuum_fast`] returns `Some(value)` only when
//! the scalar kernel of the term was served by this module; `value` is then
//! the value [`VakintTerm::evaluate_integral`] produces for the same term
//! (the same matching, coefficient aliasing, normalisation, master
//! materialisation and epsilon truncation). Every refusal, unsupported input
//! or internal error returns `None` and leaves the caller to run the
//! existing path, so every existing error stays the existing error. The
//! existing evaluation is unchanged by this module.
//!
//! [`Vakint::evaluate_scalar_vacuum_shadow`] runs the existing path, runs
//! the fast route next to it and compares both. It always returns the value
//! of the existing path: the fast value is never published from a shadow
//! run, and a mismatch drops every fast-route cache.
//!
//! # What is replaced
//!
//! Only the scalar reduction inside the RustRed kernel
//! (`materialize::evaluate`):
//!
//! * the numerator lowering: [`lower_numerator`] (exact, memoised) instead
//!   of RustRed's `ScalarNumeratorService` on every call;
//! * the IBP reduction: one RustRed reduction per symmetry-canonical key,
//!   cached ([`CanonicalIbp`]), with the one- and two-loop closed forms after
//!   calibration against the reducer;
//! * the coefficient algebra: reduction coefficients become exact
//!   [`UniRatEps`] values, collected per terminal value and mass power before
//!   one materialisation.
//!
//! The master values, the normalisation and the epsilon expansion are the
//! existing code (`TerminalCatalog` values, `MATAD::finalize_reduced_masters`
//! through `materialize::finalize`) applied to the collected expression.
//!
//! # Identity of the caches
//!
//! Rows are expressed on value SLOTS (one per distinct terminal value of the
//! loaded catalog) and live in a scope bound to the loaded artifact
//! instance, its schema, algorithm, family fingerprint and terminal catalog.
//! Canonical keys are used for a family only after every symmetry image of
//! every terminal master reduced to that master's slot.

use std::cell::RefCell;
use std::collections::{BTreeMap, HashMap};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex, OnceLock};

use rustred::family::IntegralKey;
use rustred::foundry::artifact::ClosedArtifact;
use rustred::reduction::Reducer;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::domains::rational::Rational;
use symbolica::function;

use crate::symbols::S;
use crate::utils::vakint_macros::{vk_parse, vk_symbol};
use crate::{Vakint, VakintError, VakintSettings, VakintTerm};

use super::artifact::ArtifactFamily;
use super::canonical_ibp_cache::{
    CanonicalIbp, DEFAULT_CAPACITY, ReducedRow, RowReducer, ScalarMonomial, ScalarTerm,
    SymmetryWitnesses, VacuumFamily, lower_numerator,
};
use super::fast_laurent::UniRatEps;
use super::matching::MatchedScalarFamily;
use super::terminal::TerminalCatalog;
use super::{RustRedEvaluationError, RustRedEvaluationOptions, ScalarKernel};

// ---------------------------------------------------------------------------
// Counters (diagnostics only)
// ---------------------------------------------------------------------------

static SERVED: AtomicU64 = AtomicU64::new(0);
static DECLINED: AtomicU64 = AtomicU64::new(0);
static SHADOW: [AtomicU64; 3] = [AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0)];

/// `(served, declined)` terms of [`Vakint::evaluate_scalar_vacuum_fast`] in
/// this process (shadow runs included).
pub fn fast_path_counters() -> (u64, u64) {
    (
        SERVED.load(Ordering::Relaxed),
        DECLINED.load(Ordering::Relaxed),
    )
}

/// `(compared, structurally different, different values)` of the shadow
/// comparisons of this process.
pub fn fast_path_shadow_counts() -> (u64, u64, u64) {
    (
        SHADOW[0].load(Ordering::Relaxed),
        SHADOW[1].load(Ordering::Relaxed),
        SHADOW[2].load(Ordering::Relaxed),
    )
}

/// The row-cache statistics of every scope, summed: `(hits, misses, evictions)`.
pub fn fast_path_cache_stats() -> (u64, u64, u64) {
    let mut out = (0, 0, 0);
    if let Some(scopes) = SCOPES.get()
        && let Ok(scopes) = scopes.lock()
    {
        for scope in scopes.values() {
            let s = scope.ibp.stats();
            out.0 += s.hits;
            out.1 += s.misses;
            out.2 += s.evictions;
        }
    }
    out
}

/// Drop every scope and its cached rows (tests, memory pressure, and after a
/// shadow mismatch).
pub fn clear_fast_path_caches() {
    if let Some(scopes) = SCOPES.get()
        && let Ok(mut scopes) = scopes.lock()
    {
        scopes.clear();
    }
}

// ---------------------------------------------------------------------------
// Scopes
// ---------------------------------------------------------------------------

/// The loaded artifact and terminal catalog a scope's rows belong to: the
/// addresses of the process-wide loaded instances together with the
/// artifact's authenticated identity.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct ScopeKey {
    family: &'static str,
    schema: String,
    algorithm: String,
    fingerprint: String,
    artifact: usize,
    terminals: usize,
}

/// One terminal value of the catalog.
struct SlotValue {
    /// The value materialised with and without master substitution
    /// (`TerminalCatalog::materialize` at unit mass, without its mass power).
    substituted: Atom,
    symbolic: Atom,
}

struct Scope {
    family: VacuumFamily,
    ibp: CanonicalIbp,
    slots: Vec<SlotValue>,
    master_slot: BTreeMap<IntegralKey, u16>,
    /// `false` when the catalog holds a numerical terminal (the existing
    /// path warns about its precision per use) or too many values.
    enabled: bool,
}

static SCOPES: OnceLock<Mutex<HashMap<ScopeKey, Arc<Scope>>>> = OnceLock::new();

fn vacuum_family(family: ArtifactFamily) -> VacuumFamily {
    match family {
        ArtifactFamily::UnitMassVacuumK1 => VacuumFamily::K1,
        ArtifactFamily::UnitMassVacuumK3 => VacuumFamily::K3,
        ArtifactFamily::UnitMassVacuumK6 => VacuumFamily::K6,
    }
}

fn build_scope(family: VacuumFamily, terminals: &TerminalCatalog) -> Scope {
    let mut slots: Vec<SlotValue> = Vec::new();
    let mut index: BTreeMap<(Atom, Atom), u16> = BTreeMap::new();
    let mut master_slot = BTreeMap::new();
    let mut enabled = true;
    for (master, value) in terminals.exact_values() {
        let Some((symbolic, substituted)) = value else {
            enabled = false;
            continue;
        };
        let slot = match index.get(&(symbolic.clone(), substituted.clone())) {
            Some(slot) => *slot,
            None => {
                let Ok(slot) = u16::try_from(slots.len()) else {
                    enabled = false;
                    continue;
                };
                index.insert((symbolic.clone(), substituted.clone()), slot);
                slots.push(SlotValue {
                    substituted,
                    symbolic,
                });
                slot
            }
        };
        master_slot.insert(master.clone(), slot);
    }
    Scope {
        family,
        ibp: CanonicalIbp::new(DEFAULT_CAPACITY),
        slots,
        master_slot,
        enabled,
    }
}

fn scope_for(
    family: ArtifactFamily,
    artifact: &'static ClosedArtifact,
    terminals: &'static TerminalCatalog,
) -> Arc<Scope> {
    let key = ScopeKey {
        family: family.name(),
        schema: artifact.schema().stable_id().to_string(),
        algorithm: artifact.algorithm_id().to_owned(),
        fingerprint: artifact.family_fingerprint().to_owned(),
        artifact: std::ptr::from_ref(artifact) as usize,
        terminals: std::ptr::from_ref(terminals) as usize,
    };
    let scopes = SCOPES.get_or_init(Default::default);
    let mut scopes = scopes
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    Arc::clone(
        scopes
            .entry(key)
            .or_insert_with(|| Arc::new(build_scope(vacuum_family(family), terminals))),
    )
}

// ---------------------------------------------------------------------------
// RustRed behind the row interface
// ---------------------------------------------------------------------------

struct RustRedRows<'a> {
    reducer: RefCell<Reducer<'static>>,
    scope: &'a Scope,
    dimension: Symbol,
}

fn power_sum(powers: &[i64]) -> Option<i128> {
    powers
        .iter()
        .try_fold(0_i128, |sum, power| sum.checked_add(i128::from(*power)))
}

impl RowReducer for RustRedRows<'_> {
    type Error = RustRedEvaluationError;

    /// One unit-mass reduction, exactly as `materialize::evaluate` calls the
    /// reducer, mapped onto the value slots. Declined: an invalid key, a
    /// reducer error, a master outside the catalog, a mass power that is not
    /// the homogeneity power `sum(master) - sum(target)`, or a coefficient
    /// that is not a rational function of `d` alone.
    fn reduce_row(
        &self,
        family: VacuumFamily,
        powers: &[i64],
    ) -> Result<Option<ReducedRow>, RustRedEvaluationError> {
        if family != self.scope.family {
            return Ok(None);
        }
        let Ok(key) = IntegralKey::try_new(powers.iter().copied()) else {
            return Ok(None);
        };
        let Some(target) = power_sum(powers) else {
            return Ok(None);
        };
        let Ok(decomposition) = self
            .reducer
            .borrow_mut()
            .reduce_with_common_mass_homogeneity(&key)
        else {
            return Ok(None);
        };
        let mut terms = Vec::with_capacity(decomposition.terms().len());
        for (master, coefficient) in decomposition.terms() {
            let Some(slot) = self.scope.master_slot.get(master) else {
                return Ok(None);
            };
            let homogeneity = power_sum(master.powers()).and_then(|sum| sum.checked_sub(target));
            if homogeneity != Some(coefficient.common_mass_squared_power()) {
                return Ok(None);
            }
            let Ok(c) = UniRatEps::from_rustred_coefficient(
                coefficient.unit_mass_coefficient(),
                self.dimension,
            ) else {
                return Ok(None);
            };
            terms.push((*slot, c.reduced()));
        }
        Ok(Some(ReducedRow::from_terms(terms)))
    }

    /// Every terminal master with its own unit row.
    fn symmetry_witnesses(
        &self,
        family: VacuumFamily,
    ) -> Result<Option<SymmetryWitnesses>, RustRedEvaluationError> {
        if family != self.scope.family || self.scope.master_slot.is_empty() {
            return Ok(None);
        }
        Ok(Some(
            self.scope
                .master_slot
                .iter()
                .map(|(master, slot)| {
                    (
                        master.powers().to_vec(),
                        ReducedRow::from_terms([(*slot, UniRatEps::one())]),
                    )
                })
                .collect(),
        ))
    }
}

// ---------------------------------------------------------------------------
// Numerator parsing
// ---------------------------------------------------------------------------

/// `(i, j)` of `dot(k(i), k(j))` with `1 <= i, j <= loops`, `i <= j`.
fn dot_pair(view: AtomView<'_>, loops: usize) -> Option<(usize, usize)> {
    let AtomView::Fun(f) = view else { return None };
    if f.get_symbol() != S.dot || f.get_nargs() != 2 {
        return None;
    }
    let mut indices = Vec::with_capacity(2);
    for argument in f.iter() {
        let AtomView::Fun(k) = argument else {
            return None;
        };
        if k.get_symbol() != S.k || k.get_nargs() != 1 {
            return None;
        }
        let index = Rational::try_from(k.iter().next()?)
            .ok()
            .filter(Rational::is_integer)?
            .numerator_ref()
            .to_i64()?;
        let index = usize::try_from(index)
            .ok()
            .filter(|i| (1..=loops).contains(i))?;
        indices.push(index);
    }
    Some((indices[0].min(indices[1]), indices[0].max(indices[1])))
}

/// One term of a numerator: a loop-independent spectator, an exact
/// coefficient in the regulator and a monomial in the loop scalar products.
type ParsedNumerator = BTreeMap<Atom, Vec<ScalarTerm>>;

/// The routed numerator in dot notation as
/// `sum spectator * coefficient(eps) * prod s_ij^e`, grouped by spectator.
/// A spectator is the product of the factors that are neither a loop scalar
/// product nor a rational function of the regulator; it may contain no loop
/// momentum and no regulator. `None` for anything else.
fn parse_scalar_numerator(
    numerator: &Atom,
    loops: usize,
    epsilons: &[Symbol],
) -> Option<ParsedNumerator> {
    let mut grouped: BTreeMap<Atom, BTreeMap<ScalarMonomial, UniRatEps>> = BTreeMap::new();
    if numerator.is_zero() {
        return Some(BTreeMap::new());
    }
    let terms: Vec<AtomView<'_>> = match numerator.as_view() {
        AtomView::Add(sum) => sum.iter().collect(),
        view => vec![view],
    };
    for term in terms {
        let factors: Vec<AtomView<'_>> = match term {
            AtomView::Mul(product) => product.iter().collect(),
            view => vec![view],
        };
        let mut coefficient = UniRatEps::one();
        let mut spectator: Vec<Atom> = Vec::new();
        let mut monomial: BTreeMap<(usize, usize), u32> = BTreeMap::new();
        for factor in factors {
            if let Some(pair) = dot_pair(factor, loops) {
                let entry = monomial.entry(pair).or_default();
                *entry = entry.checked_add(1)?;
                continue;
            }
            if let AtomView::Pow(power) = factor {
                let (base, exponent) = power.get_base_exp();
                if let Some(pair) = dot_pair(base, loops) {
                    let e = Rational::try_from(exponent)
                        .ok()
                        .filter(Rational::is_integer)?
                        .numerator_ref()
                        .to_i64()?;
                    let e = u32::try_from(e).ok().filter(|e| *e > 0)?;
                    let entry = monomial.entry(pair).or_default();
                    *entry = entry.checked_add(e)?;
                    continue;
                }
            }
            if let Ok(value) = UniRatEps::from_atom(factor, epsilons) {
                coefficient = coefficient.mul(&value);
                continue;
            }
            // anything that is loop- or regulator-dependent is not a spectator
            if factor.contains_symbol(S.k)
                || factor.contains_symbol(S.dot)
                || epsilons.iter().any(|e| factor.contains_symbol(*e))
            {
                return None;
            }
            spectator.push(factor.to_owned());
        }
        let spectator = if spectator.is_empty() {
            Atom::num(1)
        } else {
            spectator
                .into_iter()
                .fold(Atom::num(1), |product, factor| product * factor)
        };
        let monomial: ScalarMonomial = monomial.into_iter().collect();
        let entry = grouped
            .entry(spectator)
            .or_default()
            .entry(monomial)
            .or_insert_with(UniRatEps::zero);
        *entry = entry.add(&coefficient.reduced()).reduced();
    }
    Some(
        grouped
            .into_iter()
            .map(|(spectator, monomials)| {
                let terms = monomials
                    .into_iter()
                    .filter(|(_, c)| !c.is_zero())
                    .map(|(monomial, coefficient)| ScalarTerm {
                        monomial,
                        coefficient,
                    })
                    .collect::<Vec<_>>();
                (spectator, terms)
            })
            .filter(|(_, terms)| !terms.is_empty())
            .collect(),
    )
}

// ---------------------------------------------------------------------------
// The kernel
// ---------------------------------------------------------------------------

/// RustRed's coefficient variable, parsed as `materialize::evaluate` parses it.
fn rustred_dimension() -> Option<Symbol> {
    let dimension = vk_parse!("rustred::d").ok()?;
    match dimension.as_view() {
        AtomView::Var(variable) => Some(variable.get_symbol()),
        _ => None,
    }
}

/// The value `materialize::evaluate` returns for `matched` and `numerator`,
/// computed with the cached rows, or `None` to decline.
pub(super) fn evaluate(
    matched: &MatchedScalarFamily,
    settings: &VakintSettings,
    numerator: AtomView,
    options: &RustRedEvaluationOptions,
) -> Result<Option<Atom>, RustRedEvaluationError> {
    let family = vacuum_family(matched.family);
    if family.propagators() != matched.powers.len() || family.loops() != matched.loop_count {
        return Ok(None);
    }
    let (Ok(artifact), Ok(terminals)) = (matched.family.artifact(), matched.family.terminals())
    else {
        return Ok(None);
    };
    let scope = scope_for(matched.family, artifact, terminals);
    if !scope.enabled {
        return Ok(None);
    }
    let Some(dimension) = rustred_dimension() else {
        return Ok(None);
    };
    let epsilon = vk_symbol!("ep");

    // the numerator exactly as `materialize::evaluate` prepares it
    let loop_momenta = (1..=matched.loop_count)
        .map(|index| function!(S.k, Atom::num(index as i64)))
        .collect::<Vec<_>>();
    let routed = super::numerator::route_to_parent(
        numerator,
        &loop_momenta,
        matched.parent_coordinates.as_deref(),
    );
    let Ok(internal) = Vakint::convert_to_dot_notation(settings, routed.as_view()) else {
        return Ok(None);
    };
    let internal = internal
        .replace(Atom::var(vk_symbol!(settings.epsilon_symbol.as_str())).to_pattern())
        .with(Atom::var(epsilon).to_pattern());
    let Some(parsed) = parse_scalar_numerator(&internal, matched.loop_count, &[epsilon]) else {
        return Ok(None);
    };

    let Ok(reducer) = Reducer::new(artifact) else {
        return Ok(None);
    };
    let rows = RustRedRows {
        reducer: RefCell::new(reducer),
        scope: &scope,
        dimension,
    };
    // coefficient per (mass power, slot, spectator)
    let mut collected: BTreeMap<(i64, u16, Atom), UniRatEps> = BTreeMap::new();
    for (spectator, terms) in &parsed {
        let Ok(lowered) = lower_numerator(family, &matched.powers, terms) else {
            return Ok(None);
        };
        for term in &lowered {
            let Some(row) = scope.ibp.row(&rows, family, &term.powers)? else {
                return Ok(None);
            };
            for (slot, c) in &row.terms {
                let entry = collected
                    .entry((term.mass_weight, *slot, spectator.clone()))
                    .or_insert_with(UniRatEps::zero);
                *entry = entry.add(&term.coefficient.mul(c)).reduced();
            }
        }
    }

    let mut raw = Vec::with_capacity(collected.len());
    for ((weight, slot, spectator), coefficient) in collected {
        if coefficient.is_zero() {
            continue;
        }
        let Some(value) = scope.slots.get(usize::from(slot)) else {
            return Ok(None);
        };
        let value = if options.substitute_masters {
            &value.substituted
        } else {
            &value.symbolic
        };
        raw.push(
            coefficient.to_atom(epsilon)
                * spectator
                * matched.mass_squared.clone().pow(Atom::num(weight))
                * value,
        );
    }
    let raw = if raw.is_empty() {
        Atom::Zero
    } else {
        Atom::add_many(raw)
    };
    super::materialize::finalize(matched, settings, raw, options).map(Some)
}

// ---------------------------------------------------------------------------
// Public entry points
// ---------------------------------------------------------------------------

/// The outcome of [`Vakint::evaluate_scalar_vacuum_shadow`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FastPathShadowVerdict {
    /// The fast route declined the term.
    Declined,
    /// Both values are the same expanded expression.
    Identical,
    /// The values are equal but differ structurally after expansion.
    ValueEqual,
    /// The values differ.
    Mismatch,
}

/// The value of the existing path and how the fast route compared with it.
#[derive(Debug, Clone)]
pub struct FastPathShadow {
    /// The value of the existing path (the fast value is never published).
    pub value: Atom,
    pub verdict: FastPathShadowVerdict,
}

impl Vakint {
    /// The evaluated term by the fast route, or `None` to run the existing
    /// path (see the module documentation). Never an error.
    pub fn evaluate_scalar_vacuum_fast(
        &self,
        settings: &VakintSettings,
        term: &VakintTerm,
    ) -> Option<Atom> {
        let mut term = term.clone();
        match term.evaluate_integral_with(self, settings, ScalarKernel::FastScalarVacuum) {
            Ok(true) => {
                SERVED.fetch_add(1, Ordering::Relaxed);
                Some(Atom::from(term))
            }
            Ok(false) | Err(_) => {
                DECLINED.fetch_add(1, Ordering::Relaxed);
                None
            }
        }
    }

    /// Evaluate `term` by the existing path and compare the fast route with
    /// it. The returned value is always the existing path's; existing errors
    /// are returned unchanged.
    pub fn evaluate_scalar_vacuum_shadow(
        &self,
        settings: &VakintSettings,
        term: &VakintTerm,
    ) -> Result<FastPathShadow, VakintError> {
        let mut legacy = term.clone();
        legacy.evaluate_integral(self, settings)?;
        let value = Atom::from(legacy);
        let Some(fast) = self.evaluate_scalar_vacuum_fast(settings, term) else {
            return Ok(FastPathShadow {
                value,
                verdict: FastPathShadowVerdict::Declined,
            });
        };
        SHADOW[0].fetch_add(1, Ordering::Relaxed);
        let (fast, reference) = (fast.expand(), value.expand());
        let verdict = if fast == reference {
            FastPathShadowVerdict::Identical
        } else if (&fast - &reference).expand().is_zero() {
            SHADOW[1].fetch_add(1, Ordering::Relaxed);
            FastPathShadowVerdict::ValueEqual
        } else {
            SHADOW[1].fetch_add(1, Ordering::Relaxed);
            SHADOW[2].fetch_add(1, Ordering::Relaxed);
            log::warn!("RustRed fast path differs from the existing evaluation; caches dropped");
            clear_fast_path_caches();
            FastPathShadowVerdict::Mismatch
        };
        Ok(FastPathShadow { value, verdict })
    }
}

#[cfg(test)]
#[path = "fast_path_tests.rs"]
mod tests;
