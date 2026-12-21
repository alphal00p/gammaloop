//! The fast path of one scalar unit-mass vacuum integral at one to three
//! loops: the glue between Vakint's matching, RustRed's reducer, the
//! canonical cache ([`super::canonical_ibp_cache`]) and the exact Laurent
//! arithmetic ([`super::fast_laurent`]).
//!
//! # Contract
//!
//! [`Vakint::evaluate_scalar_vacuum_fast`] returns `Some(value)` only when
//! `value` is the value the legacy call `VakintExpression(vec![term])
//! .evaluate_integral(vakint, settings)` would produce for `term`, in the
//! same vocabulary, expanded. Every failure, refusal or unsupported input
//! returns `None`, and the caller runs the legacy path unchanged (so every
//! legacy error stays a legacy error).
//!
//! # What stays legacy, by construction
//!
//! * Matching, routing and the scalar-product form:
//!   `prepare_integral_specs`, `evaluation_method`, `MatchedScalarFamily`,
//!   `route_to_parent` are called as the legacy path calls them.
//! * The NORMALISED MASTER ROWS: for each class representative `M`, mass
//!   and depth, the Laurent coefficients of `N_L M` come from Vakint's own
//!   `MATAD::finalize_reduced_masters` + `combine_master_coefficients` +
//!   `finalize_rustred` applied to the bare master symbol (coefficient one,
//!   mass power zero), computed once and cached. So every spelling (row
//!   normalisation, `normalize_constants`, period bindings, the
//!   `log(muv_sq/mu_r_sq)` atom, the prefactor) is the legacy one.
//!
//! # What is replaced
//!
//! * The numerator lowering ([`lower_numerator`], exact, memoised) instead
//!   of `FamilyScalarNumeratorService::try_new` per term. Loop-independent
//!   spectator factors of the numerator (no loop momentum, no regulator, no
//!   dimension) are peeled off first and multiply their own group of
//!   terms; every group is lowered and reduced on its own.
//! * IBP: one RustRed reduction per symmetry-canonical key
//!   ([`CanonicalIbp`]), closed forms at one and two loops after
//!   calibration. Canonical keys are used for a family only after every
//!   symmetry image of every terminal master of the loaded artifact reduced
//!   to that master's own row ([`RowReducer::symmetry_witnesses`]).
//! * The epsilon algebra: reduction coefficients become [`UniRatEps`] and
//!   Laurent series; the product with the rows is a rational convolution;
//!   one `expand` at the end. No `Atom::series`, no symbolic derivative.
//!
//! # Why the output is the legacy output
//!
//! Legacy: `expand(sum_m C_m(eps) * finalize(N M_m))` truncated at
//! `kmax = nterms - L - 1`, where the finalisation is a series expansion
//! of `C_m N M_m`. Its order-`k` coefficient is
//! `sum_j C_m,j * [eps^(k-j)](N M_m)`, `C_m,j` rational. The fast path
//! computes the same sum with the rows `[eps^i](N M_m)` produced by the same
//! finalisation, multiplies by the spectator and the mass power, and
//! expands. Both are expanded polynomials over the same leaves, hence the
//! same canonical `Atom` (checked by the `fast_path_matches_legacy_*` tests,
//! structural equality `==`).

use std::collections::{BTreeMap, HashMap};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex, MutexGuard, OnceLock};

use rustred::family::IntegralKey;
use rustred::reduction::Reducer;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::coefficient::CoefficientView;
use symbolica::domains::rational::Rational;
use symbolica::function;

use crate::citations::{CitationSource, USED_CITATIONS};
use crate::matad::MATAD;
use crate::symbols::S;
use crate::utils::vakint_macros::vk_symbol;
use crate::{
    EvaluationMethod, LoopNormalizationFactor, MATADOptions, RustRedMasterMode, Vakint,
    VakintError, VakintExpression, VakintSettings, VakintTerm,
};

use super::RustRedEvaluationError;
use super::artifact::ArtifactSnapshot;
use super::canonical_ibp_cache::{
    CanonicalIbp, DEFAULT_CAPACITY, LoweredTerm, ReducedRow, RowReducer, ScalarMonomial,
    ScalarTerm, SymmetryWitnesses, VacuumFamily, clear_lowering_memo, lower_numerator,
};
use super::data::RustRedData;
use super::fast_laurent::{
    ConstantBasis, ConstantCombination, EmissionContext, LaurentSeries, UniRatEps, emit, multiply,
};
use super::masters::MasterCatalog;
use super::matching::MatchedScalarFamily;
use super::numerator::{ScalarNumeratorForm, route_to_parent};

// ---------------------------------------------------------------------------
// Counters (diagnostics only)
// ---------------------------------------------------------------------------

static SERVED: AtomicU64 = AtomicU64::new(0);
static DECLINED: AtomicU64 = AtomicU64::new(0);
static SHADOW: [AtomicU64; 3] = [AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0)];

/// `(served, declined)` by the fast path in this process (shadow runs included).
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

/// The canonical cache statistics of every data scope, summed:
/// `(hits, misses, evictions)`.
///
/// A scope whose cache lock is poisoned is left out (with a warning); a
/// poisoned scope registry reports zeros. The next
/// [`clear_fast_path_caches`] discards either.
pub fn fast_path_cache_stats() -> (u64, u64, u64) {
    let mut out = (0, 0, 0);
    let Some(scopes) = SCOPES.get() else {
        return out;
    };
    let scopes = match lock(scopes) {
        Ok(scopes) => scopes,
        Err(error) => {
            log::warn!("RustRed fast-path statistics unavailable: {error}");
            return out;
        }
    };
    for scope in scopes.values() {
        match scope.ibp.stats() {
            Ok(s) => {
                out.0 += s.hits;
                out.1 += s.misses;
                out.2 += s.evictions;
            }
            Err(error) => log::warn!("RustRed fast-path scope statistics left out: {error}"),
        }
    }
    out
}

fn lock<T>(mutex: &Mutex<T>) -> Result<MutexGuard<'_, T>, RustRedEvaluationError> {
    mutex
        .lock()
        .map_err(|_| RustRedEvaluationError::CacheLockPoisoned)
}

// ---------------------------------------------------------------------------
// Data scopes
// ---------------------------------------------------------------------------

/// One artifact (digest), one catalogue snapshot (tag), one data version, and
/// the reduction limits / ordered weight arithmetic (without its worker
/// count: exact rows do not depend on it) governing cached IBP rows.
type ScopeKey = ([u8; 32], String, String, String);

/// Scopes kept before the registry is reset (each holds its own caches).
const MAX_SCOPES: usize = 64;

/// Normalised rows kept by one scope before its row cache is reset.
const MAX_SCOPE_ROWS: usize = 1 << 14;

/// Rows of one representative: `order -> Vakint's normalised coefficient`,
/// every order through `through` (absent = zero). Only exact `Some` rows are
/// cached; transient errors are never permanently cached as declines.
/// `order -> coefficient` with the depth it was computed through.
type RowSeries = (BTreeMap<i64, Atom>, i64);

type NormalizedRow = Arc<RowSeries>;

/// A representative's expansion over primitive basis slots.
type SlotExpansion = Arc<Vec<(u16, UniRatEps)>>;

/// The settings a normalised row depends on (the depth is part of
/// [`RowKey`]). Every other setting (paths, workers, resources, caches,
/// selection) leaves the legacy finalisation of a bare master unchanged.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct RowSettingsKey {
    epsilon_symbol: String,
    mu_r_sq_symbol: String,
    integral_normalization_factor: LoopNormalizationFactor,
    use_dot_product_notation: bool,
    allow_unknown_master_coefficients: bool,
}

impl From<&VakintSettings> for RowSettingsKey {
    fn from(settings: &VakintSettings) -> Self {
        Self {
            epsilon_symbol: settings.epsilon_symbol.clone(),
            mu_r_sq_symbol: settings.mu_r_sq_symbol.clone(),
            integral_normalization_factor: settings.integral_normalization_factor.clone(),
            use_dot_product_notation: settings.use_dot_product_notation,
            allow_unknown_master_coefficients: settings.allow_unknown_master_coefficients,
        }
    }
}

/// `(row settings, loop count, mass, slot, depth)`.
type RowKey = (RowSettingsKey, usize, String, u16, i64);

struct Scope {
    ibp: CanonicalIbp,
    basis: Mutex<RepresentativeBasis>,
    rows: Mutex<HashMap<RowKey, NormalizedRow>>,
}

static SCOPES: OnceLock<Mutex<HashMap<ScopeKey, Arc<Scope>>>> = OnceLock::new();

fn scope_for(
    data: &RustRedData,
    snapshot: &ArtifactSnapshot,
    settings: &VakintSettings,
) -> Result<Arc<Scope>, RustRedEvaluationError> {
    let reducer_policy = format!(
        "{:?}|{:?}",
        settings.rustred_application_options.reduction_limits,
        settings.rustred_ordered_weight_arithmetic().with_threads(1)
    );
    let key: ScopeKey = (
        snapshot.source_digest(),
        data.masters
            .coefficient_snapshot_tag()
            .to_canonical_string(),
        data.version.clone(),
        reducer_policy,
    );
    let mut scopes = lock(SCOPES.get_or_init(Default::default))?;
    if !scopes.contains_key(&key) && scopes.len() >= MAX_SCOPES {
        scopes.clear();
    }
    Ok(Arc::clone(scopes.entry(key).or_insert_with(|| {
        Arc::new(Scope {
            ibp: CanonicalIbp::new(DEFAULT_CAPACITY),
            basis: Mutex::new(RepresentativeBasis::default()),
            rows: Mutex::new(HashMap::new()),
        })
    })))
}

/// Drop every scope and the numerator lowering memo (tests and memory
/// pressure). A poisoned registry is discarded unread and its poisoning
/// cleared, so the fast path recovers with empty caches.
pub fn clear_fast_path_caches() {
    if let Some(scopes) = SCOPES.get() {
        match scopes.lock() {
            Ok(mut scopes) => scopes.clear(),
            Err(poisoned) => {
                poisoned.into_inner().clear();
                scopes.clear_poison();
            }
        }
    }
    clear_lowering_memo();
}

// ---------------------------------------------------------------------------
// Class representatives
// ---------------------------------------------------------------------------

/// Slots of the class representatives of one scope and the expansion of
/// every terminal master onto them, exactly as `MasterCatalog::finalize_aliased`
/// replaces it: `basis_aliases[master]` (a representative master symbol,
/// or a Fun-free rational combination of primitive master symbols in `ep`),
/// else the master itself.
#[derive(Default)]
struct RepresentativeBasis {
    slots: Vec<Atom>,
    index: BTreeMap<Atom, u16>,
    expansions: HashMap<Atom, Option<SlotExpansion>>,
}

impl RepresentativeBasis {
    fn slot(&mut self, master: &Atom) -> Option<u16> {
        if let Some(slot) = self.index.get(master) {
            return Some(*slot);
        }
        let slot = u16::try_from(self.slots.len()).ok()?;
        self.slots.push(master.clone());
        self.index.insert(master.clone(), slot);
        Some(slot)
    }

    fn atom(&self, slot: u16) -> &Atom {
        &self.slots[slot as usize]
    }

    fn expand(
        &mut self,
        catalog: &MasterCatalog,
        master: &Atom,
        epsilons: &[Symbol],
    ) -> Option<SlotExpansion> {
        if let Some(known) = self.expansions.get(master) {
            return known.clone();
        }
        let expansion = self
            .expand_uncached(catalog, master, epsilons)
            .map(Arc::new);
        self.expansions.insert(master.clone(), expansion.clone());
        expansion
    }

    fn expand_uncached(
        &mut self,
        catalog: &MasterCatalog,
        master: &Atom,
        epsilons: &[Symbol],
    ) -> Option<Vec<(u16, UniRatEps)>> {
        // Validate any aliased source master before eliminating it so corrupt
        // source formulas decline to the legacy path and surface ExternalData
        // identically to direct finalisation.
        if catalog.basis_alias(master).is_some()
            && catalog.validate_aliased_source_master(master).is_err()
        {
            return None;
        }
        let normalized = catalog
            .basis_alias(master)
            .cloned()
            .unwrap_or_else(|| master.clone())
            .expand();
        let mut masters = Vec::new();
        normalized.as_view().visitor(&mut |view| {
            if let AtomView::Fun(f) = view
                && f.get_symbol() == S.rustred_master
            {
                let owned = view.to_owned();
                if !masters.contains(&owned) {
                    masters.push(owned);
                }
                return false;
            }
            true
        });
        if masters.is_empty() {
            return None;
        }
        let mut out = Vec::new();
        for (monomial, coefficient) in normalized.coefficient_list::<i32>(&masters) {
            // linear in single master symbols, never a product or a constant
            if !masters.contains(&monomial) {
                return None;
            }
            let coefficient = UniRatEps::from_atom(coefficient.as_view(), epsilons).ok()?;
            if coefficient.is_zero() {
                continue;
            }
            out.push((self.slot(&monomial)?, coefficient));
        }
        Some(out)
    }
}

// ---------------------------------------------------------------------------
// RustRed behind the row interface
// ---------------------------------------------------------------------------

struct RustRedRows<'a> {
    vakint: &'a Vakint,
    settings: &'a VakintSettings,
    data: &'a RustRedData,
    snapshot: &'a ArtifactSnapshot,
    matched: &'a MatchedScalarFamily,
    scope: &'a Scope,
    dimension: Symbol,
    epsilons: [Symbol; 2],
}

impl RowReducer for RustRedRows<'_> {
    type Error = VakintError;

    /// One unit-coefficient reduction, exactly as `evaluate_ordered_batch`
    /// calls the reducer (limits, arithmetic, step cache), mapped onto the
    /// class representatives. Declined: another family, an uncertified key,
    /// a coefficient that is not a function of `d` alone. A reducer error is
    /// returned as an error.
    fn reduce_row(
        &self,
        family: VacuumFamily,
        powers: &[i64],
    ) -> Result<Option<ReducedRow>, VakintError> {
        if vacuum_family(self.matched.loop_count) != Some(family) {
            return Ok(None);
        }
        let Ok(key) = IntegralKey::try_new(powers.iter().copied()) else {
            return Ok(None);
        };
        if self.snapshot.program().validate_entry(&key).is_err() {
            return Ok(None);
        }
        let artifact = self.snapshot.artifact();
        let step_cache = self.vakint.ordered_step_cache(
            self.settings,
            &self.snapshot.ordered_cache_program(
                self.matched.loop_count,
                self.matched.family.name(),
                &self.data.version,
            ),
        )?;
        // A reducer refusal (limits, resources) is transient, not evidence
        // against the symmetry or the closed forms: it is an error, which the
        // calibration does not record, and the fast route declines the term.
        let reduction = Reducer::reduce_artifact_linear_combination_ordered_with_step_cache(
            artifact,
            vec![(key, artifact.coefficient_context().one())],
            self.settings.rustred_application_options.reduction_limits,
            self.settings.rustred_ordered_weight_arithmetic(),
            step_cache.as_deref(),
            &mut |_, _| Ok(()),
            None,
        )
        .map_err(|error| {
            VakintError::EvaluationError(format!("RustRed refused a fast-path row: {error}"))
        })?;
        // the reducer's guards must not vanish at d = 4 - 2 eps
        for condition in &reduction.nonzero_conditions {
            match UniRatEps::from_rustred_coefficient(condition, self.dimension) {
                Ok(c) if !c.is_zero() => {}
                _ => return Ok(None),
            }
        }
        let mut basis = lock(&self.scope.basis)?;
        let mut terms = Vec::new();
        for (master, coefficient) in reduction.terms {
            let Ok(c) = UniRatEps::from_rustred_coefficient(&coefficient, self.dimension) else {
                return Ok(None);
            };
            let symbol = self
                .data
                .masters
                .symbol(artifact.family_fingerprint(), master.powers());
            let Some(expansion) = basis.expand(&self.data.masters, &symbol, &self.epsilons) else {
                return Ok(None);
            };
            for (slot, factor) in expansion.iter() {
                terms.push((*slot, c.mul(factor).reduced()));
            }
        }
        Ok(Some(ReducedRow::from_terms(terms)))
    }

    /// Every terminal master of the loaded artifact with its own row: the
    /// expansion of its master symbol onto the class representatives, built
    /// from the catalogue alone (not by the reducer), exactly as
    /// [`Self::reduce_row`] maps a reduced master. `None` (the symmetry is
    /// not used) for another family, an artifact without masters, a master
    /// of another arity or a master without an exact expansion.
    fn symmetry_witnesses(
        &self,
        family: VacuumFamily,
    ) -> Result<Option<SymmetryWitnesses>, VakintError> {
        if vacuum_family(self.matched.loop_count) != Some(family) {
            return Ok(None);
        }
        let artifact = self.snapshot.artifact();
        let masters = artifact.masters();
        if masters.is_empty() {
            return Ok(None);
        }
        let mut basis = lock(&self.scope.basis)?;
        let mut witnesses = Vec::with_capacity(masters.len());
        for master in masters {
            if master.powers().len() != family.propagators() {
                return Ok(None);
            }
            let symbol = self
                .data
                .masters
                .symbol(artifact.family_fingerprint(), master.powers());
            let Some(expansion) = basis.expand(&self.data.masters, &symbol, &self.epsilons) else {
                return Ok(None);
            };
            witnesses.push((
                master.powers().to_vec(),
                ReducedRow::from_terms(expansion.iter().map(|(slot, c)| (*slot, c.reduced()))),
            ));
        }
        Ok(Some(witnesses))
    }
}

// ---------------------------------------------------------------------------
// Numerator parsing
// ---------------------------------------------------------------------------

/// `(i, j)` of `dot(k(i), k(j))` with `1 <= i, j <= loops`.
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

/// The parsed numerator: per loop-independent spectator, the terms
/// `coefficient(eps) * prod s_ij^e` it multiplies.
type ParsedNumerator = BTreeMap<Atom, Vec<ScalarTerm>>;

/// Whether `factor` may be carried as a spectator: it contains no loop or
/// external momentum, scalar product or vector, no regulator or dimension,
/// no metric or tensor function, no symbol of the evaluation's own
/// vocabulary (topologies, masters, staged inputs, and the scale logarithms
/// `logmUVmu` and `log_mu_sq` that the normalization replaces over the whole
/// combined result) and no floating-point number, so the legacy path
/// multiplies it through unchanged. Nor does it contain what the legacy
/// path's final `simplify_real` rewrites over the combined result: a
/// logarithm or exponential (also as a power of `e`), Euler's constant, or a
/// power with a sum as its exponent.
fn is_spectator(factor: AtomView<'_>, epsilons: &[Symbol], dimension: Symbol) -> bool {
    let reserved = [
        vk_symbol!("logmUVmu"),
        vk_symbol!("log_mu_sq"),
        Symbol::LOG,
        Symbol::EXP,
        Symbol::E,
        S.euler_gamma,
        symbolica::transcendental::euler_gamma(),
        S.k,
        S.p,
        S.dot,
        S.dot_pow,
        S.vkdot,
        S.euclidean_dot,
        S.vec,
        S.tensor,
        S.tensor_index,
        S.topo,
        S.prop,
        S.ep,
        S.form_epsilon,
        S.form_dimension,
        S.float_marker,
        S.numerical_source,
        S.partial_numerical_input,
        S.rustred_master,
        S.rustred_coefficient,
        S.rustred_finite_literal,
        S.rustred_constant,
        S.rustred_input,
        S.input_coefficient,
        S.materialize_spectator,
        dimension,
    ];
    let free = |symbol: Symbol| !reserved.contains(&symbol) && !epsilons.contains(&symbol);
    let mut admissible = true;
    factor.visitor(&mut |part| {
        admissible &= match part {
            AtomView::Num(number) => {
                !matches!(number.get_coeff_view(), CoefficientView::Float(_, _))
            }
            AtomView::Var(variable) => free(variable.get_symbol()),
            AtomView::Fun(function) => {
                let head = function.get_symbol();
                head != S.g && head != S.metric && free(head)
            }
            AtomView::Pow(power) => !matches!(power.get_base_exp().1, AtomView::Add(_)),
            _ => true,
        };
        admissible
    });
    admissible
}

/// The routed, expanded numerator as
/// `sum spectator * coefficient(eps) * prod s_ij^e`, grouped by spectator.
/// A spectator is the product of the factors that are neither a loop scalar
/// product nor a rational function of the regulator (see [`is_spectator`]).
/// `None` for anything else (vectors, loop- or regulator-dependent
/// functions, floating-point numbers).
fn parse_scalar_numerator(
    numerator: &Atom,
    loops: usize,
    epsilons: &[Symbol],
    dimension: Symbol,
) -> Option<ParsedNumerator> {
    if numerator.is_zero() {
        return Some(BTreeMap::new());
    }
    let terms: Vec<AtomView<'_>> = match numerator.as_view() {
        AtomView::Add(sum) => sum.iter().collect(),
        view => vec![view],
    };
    let mut grouped: BTreeMap<Atom, BTreeMap<ScalarMonomial, UniRatEps>> = BTreeMap::new();
    for term in terms {
        let factors: Vec<AtomView<'_>> = match term {
            AtomView::Mul(product) => product.iter().collect(),
            view => vec![view],
        };
        let mut coefficient = UniRatEps::one();
        let mut spectator = Atom::num(1);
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
            // numbers and the regulator
            if let Ok(value) = UniRatEps::from_atom(factor, epsilons) {
                // Individually accepted factors may still exceed the degree
                // ceiling together: the fast path is then declined.
                coefficient = coefficient.checked_mul(&value).ok()?;
                continue;
            }
            if !is_spectator(factor, epsilons, dimension) {
                return None;
            }
            spectator *= factor.to_owned();
        }
        let monomial: ScalarMonomial = monomial.into_iter().collect();
        let entry = grouped
            .entry(spectator)
            .or_default()
            .entry(monomial)
            .or_insert_with(UniRatEps::zero);
        *entry = entry.checked_add(&coefficient).ok()?;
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
// Normalised rows from Vakint's own finalisation
// ---------------------------------------------------------------------------

/// The canonical unit-mass vacuum family of a loop count (one to three).
fn vacuum_family(loops: usize) -> Option<VacuumFamily> {
    match loops {
        1 => Some(VacuumFamily::K1),
        2 => Some(VacuumFamily::K3),
        3 => Some(VacuumFamily::K6),
        _ => None,
    }
}

impl Vakint {
    /// `N_L M` for the representative `master` at mass `mass`, through the
    /// order `through`, by the legacy pipeline on the bare master symbol
    /// (as `evaluate_ordered_batch` and `evaluate_integral_observed` call it:
    /// `combine_exact`, MATAD normalisation without expansion,
    /// `combine_master_coefficients`, `finalize_rustred` in Symbolic mode).
    /// The census collector is detached: the fast path notes its own
    /// requirements, once per piece. `None`: not exact (placeholder,
    /// leftover master, unexpected epsilon structure).
    fn fast_path_normalized_row(
        &self,
        settings: &VakintSettings,
        loop_count: usize,
        mass: &Atom,
        master: &Atom,
        through: i64,
    ) -> Result<Option<RowSeries>, VakintError> {
        let mut deep = settings.clone();
        let Some(loops_i64) = i64::try_from(loop_count).ok() else {
            return Ok(None);
        };
        let Some(terms_count) = through
            .checked_add(loops_i64)
            .and_then(|v| v.checked_add(1))
        else {
            return Ok(None);
        };
        deep.number_of_terms_in_epsilon_expansion = terms_count;
        let raw = super::combine_exact(master.clone());
        let normalized = MATAD::with_settings(deep.clone()).finalize_reduced_masters(
            raw,
            loop_count as i64,
            None,
            mass,
            &MATADOptions {
                expand_masters: false,
                susbstitute_masters: false,
                substitute_hpls: false,
                direct_numerical_substition: false,
            },
        )?;
        let combined = MasterCatalog::combine_master_coefficients(
            normalized,
            super::postprocessing_threads(&deep),
        );
        let value = crate::census::with_master_collector(None, || {
            self.finalize_rustred(
                combined,
                &deep,
                loop_count,
                RustRedMasterMode::Symbolic,
                None,
            )
        })?;
        if value.contains_symbol(S.rustred_coefficient) || value.contains_symbol(S.rustred_master) {
            return Ok(None);
        }
        let epsilon_symbol = vk_symbol!(deep.epsilon_symbol.as_str());
        let epsilon = Atom::var(epsilon_symbol);
        // negative powers are not split by `coefficient_list`: shift first
        let shift = loop_count as i64 + 8;
        let shifted = (value * epsilon.pow(Atom::num(shift))).expand();
        let mut rows = BTreeMap::new();
        for (monomial, coefficient) in
            shifted.coefficient_list::<i32>(std::slice::from_ref(&epsilon))
        {
            let k = if monomial == Atom::num(1) {
                0
            } else if monomial == epsilon {
                1
            } else if let AtomView::Pow(p) = monomial.as_view() {
                let (base, exponent) = p.get_base_exp();
                if base != epsilon.as_view() {
                    return Ok(None);
                }
                match Rational::try_from(exponent)
                    .ok()
                    .filter(Rational::is_integer)
                    .and_then(|q| q.numerator_ref().to_i64())
                {
                    Some(k) => k,
                    None => return Ok(None),
                }
            } else {
                return Ok(None);
            };
            if k < 0 || coefficient.contains_symbol(epsilon_symbol) {
                return Ok(None);
            }
            let order = k - shift;
            if order > through {
                return Ok(None);
            }
            if !coefficient.is_zero() {
                rows.insert(order, coefficient);
            }
        }
        Ok(Some((rows, through)))
    }

    /// The scalar vacuum integral of `term` by the fast path, or `None` to
    /// run the legacy path (see the module documentation). Never an error:
    /// a cancellation, an exhausted resource budget, a poisoned cache or a
    /// refused `UNKNOWN` master coefficient declines, and the legacy path
    /// reports it. A served value records the RustRed citation, as the
    /// legacy RustRed evaluation does.
    pub fn evaluate_scalar_vacuum_fast(
        &self,
        settings: &VakintSettings,
        term: &VakintTerm,
    ) -> Option<Atom> {
        let result = settings.with_resource_budget(|| self.fast_scalar_vacuum(settings, term));
        match result {
            Ok(Some(value)) => {
                SERVED.fetch_add(1, Ordering::Relaxed);
                USED_CITATIONS.record(CitationSource::RustRed);
                Some(value)
            }
            Ok(None) | Err(_) => {
                DECLINED.fetch_add(1, Ordering::Relaxed);
                None
            }
        }
    }

    fn fast_scalar_vacuum(
        &self,
        settings: &VakintSettings,
        term: &VakintTerm,
    ) -> Result<Option<Atom>, VakintError> {
        crate::execution::checkpoint()?;
        // the certified domain of the fast path
        if !term.vectors.is_empty()
            || !matches!(
                settings.integral_normalization_factor,
                LoopNormalizationFactor::MSbar
            )
        {
            return Ok(None);
        }
        let mut term = term.clone();
        // The method that selection chose for this term, with the Laurent
        // depth of its coefficients.
        let prepared = term.prepare_integral_specs(self, settings, None)?;
        let Ok(EvaluationMethod::RustRed(options)) = prepared.method(term.integral.as_view())
        else {
            return Ok(None);
        };
        let matched_rules = prepared.specs;
        if options.master_mode != RustRedMasterMode::Symbolic {
            return Ok(None);
        }
        let Ok(matched) = MatchedScalarFamily::try_new(&matched_rules) else {
            return Ok(None);
        };
        let Some(family) = vacuum_family(matched.loop_count) else {
            return Ok(None);
        };
        if family.propagators() != matched.powers.len() {
            return Ok(None);
        }
        let loops = matched.loop_count;
        let epsilon = vk_symbol!(settings.epsilon_symbol.as_str());
        let epsilons = [epsilon, S.form_epsilon];
        // Mass scaling factors `mass^weight` are pulled outside the Laurent
        // series in epsilon; decline if the mass itself depends on epsilon.
        if matched.mass_squared.contains_symbol(epsilon)
            || matched.mass_squared.contains_symbol(S.form_epsilon)
        {
            return Ok(None);
        }
        // The normalization replaces its scale logarithms `logmUVmu` and
        // `log_mu_sq` over the result; a mass spelled with them is protected
        // only on the existing path, which multiplies the mass in before the
        // normalization. Decline it here.
        if matched.mass_squared.contains_symbol(vk_symbol!("logmUVmu"))
            || matched
                .mass_squared
                .contains_symbol(vk_symbol!("log_mu_sq"))
        {
            return Ok(None);
        }
        let Some(dimension) = S.rustred_dimension.get_symbol() else {
            return Ok(None);
        };
        // The existing path multiplies the mass factor in before its final
        // `simplify_real`, which can rewrite it (`log(x^2)` into
        // `2*log(x)`); the fast route reattaches the mass as it is. Decline
        // a mass that is not an admissible spectator.
        if !is_spectator(matched.mass_squared.as_view(), &epsilons, dimension) {
            return Ok(None);
        }

        // the numerator in the parent's scalar products, as the legacy
        // unweighted service receives it
        let loop_momenta: Vec<Atom> = (1..=loops)
            .map(|index| function!(S.k, Atom::num(index as i64)))
            .collect();
        let Ok(routed) = route_to_parent(
            term.numerator.as_view(),
            &loop_momenta,
            matched.parent_coordinates.as_deref(),
            settings,
            ScalarNumeratorForm::ExpandedPolynomial,
        ) else {
            return Ok(None);
        };
        let Some(numerator) = parse_scalar_numerator(&routed, loops, &epsilons, dimension) else {
            return Ok(None);
        };
        if numerator.is_empty() {
            return Ok(Some(Atom::Zero));
        }
        // every spectator group lowered on its own: (spectator index, term)
        let mut spectators: Vec<Atom> = Vec::with_capacity(numerator.len());
        let mut lowered: Vec<(usize, LoweredTerm)> = Vec::new();
        for (spectator, terms) in numerator {
            crate::execution::checkpoint()?;
            let Ok(terms) = lower_numerator(family, &matched.powers, &terms) else {
                return Ok(None);
            };
            let index = spectators.len();
            spectators.push(spectator);
            lowered.extend(terms.into_iter().map(|term| (index, term)));
        }

        let data = self.rustred_data()?;
        let snapshot = data.artifact(matched.family)?;
        // the legacy admission, on the ORIGINAL shifted keys
        for (_, lowered_term) in &lowered {
            let Ok(key) = IntegralKey::try_new(lowered_term.powers.iter().copied()) else {
                return Ok(None);
            };
            if snapshot.program().validate_entry(&key).is_err() {
                return Ok(None);
            }
        }
        let scope = scope_for(&data, &snapshot, settings)?;
        let reducer = RustRedRows {
            vakint: self,
            settings,
            data: &data,
            snapshot: &snapshot,
            matched: &matched,
            scope: &scope,
            dimension,
            epsilons,
        };

        // coefficient series per (spectator, mass weight, representative),
        // through kmax - (lowest leading power of a representative)
        let Some(loops_i64) = i64::try_from(loops).ok() else {
            return Ok(None);
        };
        let Some(kmax) = settings
            .number_of_terms_in_epsilon_expansion
            .checked_sub(loops_i64)
            .and_then(|v| v.checked_sub(1))
        else {
            return Ok(None);
        };
        let mut reduced: Vec<Arc<ReducedRow>> = Vec::with_capacity(lowered.len());
        for (_, lowered_term) in &lowered {
            crate::execution::checkpoint()?;
            let Some(row) = scope.ibp.row(&reducer, family, &lowered_term.powers)? else {
                return Ok(None);
            };
            reduced.push(row);
        }
        // the representatives met, with the leading power of their rows
        // (the catalogue's `leading_power`: the normalisation has valuation 0)
        let (representatives, leading): (BTreeMap<u16, Atom>, BTreeMap<u16, i64>) = {
            let basis = lock(&scope.basis)?;
            let mut atoms = BTreeMap::new();
            let mut leading = BTreeMap::new();
            for row in &reduced {
                for (slot, _) in &row.terms {
                    if leading.contains_key(slot) {
                        continue;
                    }
                    let atom = basis.atom(*slot).clone();
                    let Some(power) = data.masters.master_leading_power(&atom) else {
                        return Ok(None);
                    };
                    leading.insert(*slot, power);
                    atoms.insert(*slot, atom);
                }
            }
            (atoms, leading)
        };
        let Some(lowest_leading) = leading.values().min().copied() else {
            // every row was zero
            return Ok(Some(Atom::Zero));
        };
        // every coefficient order that can reach kmax against a row whose
        // valuation is at least `lowest_leading`
        let Some(coefficient_through) = kmax.checked_sub(lowest_leading) else {
            return Ok(None);
        };
        let mut coefficients: BTreeMap<(usize, i64, u16), LaurentSeries<Rational>> =
            BTreeMap::new();
        for ((spectator, lowered_term), row) in lowered.iter().zip(&reduced) {
            for (slot, c) in &row.terms {
                let Some(product) = lowered_term
                    .coefficient
                    .mul(c)
                    .checked_laurent(coefficient_through)
                else {
                    return Ok(None);
                };
                if coefficients
                    .entry((*spectator, lowered_term.mass_weight, *slot))
                    .or_insert_with(|| LaurentSeries::zero(coefficient_through))
                    .add_assign(&product)
                    .is_err()
                {
                    return Ok(None);
                }
            }
        }
        drop(reduced);

        // the convolution with Vakint's normalised rows
        let settings_key = RowSettingsKey::from(settings);
        let mass = &matched.mass_squared;
        let mass_key = mass.to_canonical_string();
        let mut constants = ConstantBasis::new();
        let mut by_weight: BTreeMap<(usize, i64), LaurentSeries<ConstantCombination>> =
            BTreeMap::new();
        let mut census: BTreeMap<u16, i64> = BTreeMap::new();
        for ((spectator, weight, slot), c) in &coefficients {
            let Some(valuation) = c.valuation() else {
                continue; // zero through every order that reaches kmax
            };
            let Some(through) = kmax.checked_sub(valuation) else {
                return Ok(None);
            };
            if through < leading[slot] {
                continue; // N M starts above `through`: nothing reaches kmax
            }
            census
                .entry(*slot)
                .and_modify(|last| *last = (*last).max(through))
                .or_insert(through);
            let row_key: RowKey = (
                settings_key.clone(),
                loops,
                mass_key.clone(),
                *slot,
                through,
            );
            crate::execution::checkpoint()?;
            let cached = lock(&scope.rows)?.get(&row_key).cloned();
            let row = match cached {
                Some(row) => row,
                None => {
                    // Errors and declines are never cached.
                    let Some(computed) = self
                        .fast_path_normalized_row(
                            settings,
                            loops,
                            mass,
                            &representatives[slot],
                            through,
                        )?
                        .map(Arc::new)
                    else {
                        return Ok(None);
                    };
                    let mut rows = lock(&scope.rows)?;
                    if !rows.contains_key(&row_key) && rows.len() >= MAX_SCOPE_ROWS {
                        rows.clear();
                    }
                    rows.entry(row_key).or_insert_with(|| Arc::clone(&computed));
                    computed
                }
            };
            let (orders, row_through) = &*row;
            let Some(row_start) = orders.keys().next().copied() else {
                continue; // N M vanishes through `through`: no contribution through kmax
            };
            let mut parts = Vec::new();
            for order in row_start..=*row_through {
                parts.push(match orders.get(&order) {
                    Some(atom) => {
                        let Some(id) = constants.intern(atom.clone()) else {
                            return Ok(None);
                        };
                        ConstantCombination::constant(id)
                    }
                    None => ConstantCombination::default(),
                });
            }
            let normalized_master = LaurentSeries::from_parts(row_start, parts, *row_through);
            let Ok(mut product) = multiply(c, &normalized_master) else {
                return Ok(None);
            };
            if product.through() < kmax {
                return Ok(None);
            }
            product.truncate(kmax);
            if by_weight
                .entry((*spectator, *weight))
                .or_insert_with(|| LaurentSeries::zero(kmax))
                .add_assign(&product)
                .is_err()
            {
                return Ok(None);
            }
        }
        for (slot, last) in census {
            crate::census::note_required_master(leading[&slot], last);
        }

        // emission: sum_(s, w) spectator_s * mass^w * series_(s, w), expanded once
        let mut value = Vec::with_capacity(by_weight.len());
        for ((spectator, weight), series) in &by_weight {
            crate::execution::checkpoint()?;
            let context = EmissionContext {
                basis: &constants,
                epsilon: Atom::var(epsilon),
                log: None,
                overall: spectators[*spectator].clone() * mass.pow(Atom::num(*weight)),
            };
            let Ok(part) = emit(series, &context) else {
                return Ok(None);
            };
            value.push(part);
        }
        let value = Atom::sum(value).expand();
        // As `evaluate_integral` does at its public boundary: an expected
        // but unknown master coefficient is refused unless the settings
        // allow it (the legacy path then reports it).
        self.refuse_unknown_master_coefficients(settings, &value)?;
        Ok(Some(value))
    }
}

// ---------------------------------------------------------------------------
// Shadow comparison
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

/// The value of the legacy path and how the fast route compared with it.
#[derive(Debug, Clone)]
pub struct FastPathShadow {
    /// The value of the legacy path (the fast value is never published).
    pub value: Atom,
    pub verdict: FastPathShadowVerdict,
}

impl Vakint {
    /// Evaluate `term` by the legacy path and compare the fast route with
    /// it. The returned value is always the legacy path's; legacy errors
    /// are returned unchanged.
    pub fn evaluate_scalar_vacuum_shadow(
        &self,
        settings: &VakintSettings,
        term: &VakintTerm,
    ) -> Result<FastPathShadow, VakintError> {
        let mut legacy = VakintExpression(vec![term.clone()]);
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
            log::warn!("RustRed fast path differs from the legacy evaluation; caches dropped");
            clear_fast_path_caches();
            FastPathShadowVerdict::Mismatch
        };
        Ok(FastPathShadow { value, verdict })
    }
}

#[cfg(test)]
#[path = "fast_path_tests.rs"]
mod tests;
