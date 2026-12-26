//! The fast path of one scalar vacuum integral:
//! the connection between Vakint's matching, RustRed's reducer, the canonical
//! cache ([`super::canonical_ibp_cache`]) and the exact Laurent arithmetic
//! ([`super::fast_laurent`]).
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
//! * Matching, routing and the scalar-product form: `normalize_propagator`,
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
//!   of `FamilyScalarNumeratorService::try_new` per term.
//! * IBP: one RustRed reduction per S_L-canonical key ([`CanonicalIbp`]),
//!   closed forms at one and two loops after calibration.
//! * The epsilon algebra: reduction coefficients become [`UniRatEps`] and
//!   Laurent series; the product with the rows is a rational convolution;
//!   one `expand` at the end. No `Atom::series`, no symbolic derivative.
//!
//! # Why the output is the legacy output
//!
//! Legacy: `expand(sum_m C_m(eps) * finalize(N M_m))` truncated at `kmax =
//! nterms - L - 1`, where the finalisation is a series expansion of `C_m N
//! M_m`. Its order-`k` coefficient is `sum_j C_m,j * [eps^(k-j)](N M_m)`,
//! `C_m,j` rational. The fast path computes the same sum with the rows
//! `[eps^i](N M_m)` produced by the same finalisation, and expands. Both are
//! expanded polynomials over the same leaves, hence the same canonical `Atom`
//! (checked by the tests `fast_path_matches_legacy_*`, structural equality
//! `==`).

use std::collections::{BTreeMap, HashMap};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex, OnceLock};

use rustred::family::IntegralKey;
use rustred::reduction::Reducer;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::domains::rational::Rational;
use symbolica::function;

use crate::matad::MATAD;
use crate::symbols::S;
use crate::utils::vakint_macros::vk_symbol;
use crate::{
    EvaluationMethod, LoopNormalizationFactor, MATADOptions, RustRedMasterMode, Topology, Vakint,
    VakintError, VakintSettings, VakintTerm,
};

use super::artifact::ArtifactSnapshot;
use super::canonical_ibp_cache::{
    CanonicalIbp, DEFAULT_CAPACITY, ReducedRow, RowReducer, ScalarMonomial, ScalarTerm,
    VacuumFamily, lower_numerator,
};
use super::data::RustRedData;
use super::fast_laurent::{
    ConstantBasis, ConstantCombination, EmissionContext, LaurentSeries, UniRatEps, emit, multiply,
};
use super::masters::MasterCatalog;
use super::matching::MatchedScalarFamily;
use super::numerator::{ScalarNumeratorForm, route_to_parent};
use crate::outcome::{IntegralOutcome, ZeroReason};

/// What the fast path found for one integral.
enum FastAnswer {
    Outcome(IntegralOutcome),
    /// Zero through the window. Its reason takes a second reduction, with exact
    /// weights and without a cache, which is not made here.
    UnexplainedZero,
}

// ---------------------------------------------------------------------------
// Counters (diagnostics only)
// ---------------------------------------------------------------------------

static SERVED: AtomicU64 = AtomicU64::new(0);
static DECLINED: AtomicU64 = AtomicU64::new(0);

/// `(served, declined)` by the fast path in this process.
pub fn fast_path_counters() -> (u64, u64) {
    (SERVED.load(Ordering::Relaxed), DECLINED.load(Ordering::Relaxed))
}

/// The canonical cache statistics of every data scope, summed:
/// `(hits, misses, evictions)`.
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

// ---------------------------------------------------------------------------
// Data scopes
// ---------------------------------------------------------------------------

/// One artifact (digest), one catalogue snapshot (tag), one data version, and
/// the reduction limits / ordered weight arithmetic governing cached IBP rows.
type ScopeKey = ([u8; 32], String, String, String);

/// Rows of one representative: `order -> Vakint's normalised coefficient`,
/// every order through `through` (absent = zero). Only exact `Some` rows are
/// cached; transient errors are never permanently cached as declines.
type NormalizedRow = Arc<(BTreeMap<i64, Atom>, i64)>;

/// `(settings fingerprint without the depth, loop count, mass, slot, depth)`.
type RowKey = (String, usize, String, u16, i64);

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
) -> Arc<Scope> {
    let reducer_policy = format!(
        "{:?}|{:?}",
        settings.rustred_application_options.reduction_limits,
        settings.rustred_ordered_weight_arithmetic()
    );
    let key: ScopeKey = (
        snapshot.source_digest(),
        data.masters.coefficient_snapshot_tag().to_canonical_string(),
        data.version.clone(),
        reducer_policy,
    );
    let scopes = SCOPES.get_or_init(Default::default);
    let mut scopes = scopes.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
    Arc::clone(scopes.entry(key).or_insert_with(|| {
        Arc::new(Scope {
            ibp: CanonicalIbp::new(DEFAULT_CAPACITY),
            basis: Mutex::new(RepresentativeBasis::default()),
            rows: Mutex::new(HashMap::new()),
        })
    }))
}

/// Drop every scope (tests and memory pressure).
pub fn clear_fast_path_caches() {
    if let Some(scopes) = SCOPES.get()
        && let Ok(mut scopes) = scopes.lock()
    {
        scopes.clear();
    }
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
    expansions: HashMap<Atom, Option<Arc<Vec<(u16, UniRatEps)>>>>,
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
    ) -> Option<Arc<Vec<(u16, UniRatEps)>>> {
        if let Some(known) = self.expansions.get(master) {
            return known.clone();
        }
        let expansion = self.expand_uncached(catalog, master, epsilons).map(Arc::new);
        self.expansions.insert(master.clone(), expansion.clone());
        expansion
    }

    fn expand_uncached(
        &mut self,
        catalog: &MasterCatalog,
        master: &Atom,
        epsilons: &[Symbol],
    ) -> Option<Vec<(u16, UniRatEps)>> {
        // Validate any aliased source master before eliminating it so corrupt source formulas
        // decline to the legacy path and surface ExternalData identically to direct finalisation.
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
        for (monomial, coefficient) in normalized.coefficient_list::<u8>(&masters) {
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
    /// class representatives. Declined: an uncertified key, a reducer error,
    /// a coefficient that is not a function of `d` alone.
    fn reduce_row(
        &self,
        _family: VacuumFamily,
        powers: &[i64],
    ) -> Result<Option<ReducedRow>, VakintError> {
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
        let Ok(reduction) = Reducer::reduce_artifact_linear_combination_ordered_with_step_cache(
            artifact,
            vec![(key, artifact.coefficient_context().one())],
            self.settings.rustred_application_options.reduction_limits,
            self.settings.rustred_ordered_weight_arithmetic(),
            step_cache.as_deref(),
            &mut |_, _| Ok(()),
            None,
        ) else {
            return Ok(None);
        };
        // the reducer's guards must not vanish at d = 4 - 2 eps
        for condition in &reduction.nonzero_conditions {
            match UniRatEps::from_rustred_coefficient(condition, self.dimension) {
                Ok(c) if !c.is_zero() => {}
                _ => return Ok(None),
            }
        }
        let mut basis = self
            .scope
            .basis
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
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
        let AtomView::Fun(k) = argument else { return None };
        if k.get_symbol() != S.k || k.get_nargs() != 1 {
            return None;
        }
        let index = Rational::try_from(k.iter().next()?)
            .ok()
            .filter(Rational::is_integer)?
            .numerator_ref()
            .to_i64()?;
        let index = usize::try_from(index).ok().filter(|i| (1..=loops).contains(i))?;
        indices.push(index);
    }
    Some((indices[0].min(indices[1]), indices[0].max(indices[1])))
}

/// The routed, expanded numerator as `sum coefficient(eps) prod s_ij^e`.
/// `None` for anything else (vectors, other functions, foreign symbols).
fn parse_scalar_numerator(
    numerator: &Atom,
    loops: usize,
    epsilons: &[Symbol],
) -> Option<Vec<ScalarTerm>> {
    if numerator.is_zero() {
        return Some(Vec::new());
    }
    let terms: Vec<AtomView<'_>> = match numerator.as_view() {
        AtomView::Add(sum) => sum.iter().collect(),
        view => vec![view],
    };
    let mut grouped: BTreeMap<ScalarMonomial, UniRatEps> = BTreeMap::new();
    for term in terms {
        let factors: Vec<AtomView<'_>> = match term {
            AtomView::Mul(product) => product.iter().collect(),
            view => vec![view],
        };
        let mut coefficient = UniRatEps::one();
        let mut monomial: BTreeMap<(usize, usize), u32> = BTreeMap::new();
        for factor in factors {
            if let Some(pair) = dot_pair(factor, loops) {
                *monomial.entry(pair).or_default() += 1;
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
                    *monomial.entry(pair).or_default() += e;
                    continue;
                }
            }
            // numbers and the regulator only
            coefficient = coefficient.mul(&UniRatEps::from_atom(factor, epsilons).ok()?);
        }
        let monomial: ScalarMonomial = monomial.into_iter().collect();
        let entry = grouped.entry(monomial).or_insert_with(UniRatEps::zero);
        *entry = entry.add(&coefficient.reduced()).reduced();
    }
    Some(
        grouped
            .into_iter()
            .filter(|(_, c)| !c.is_zero())
            .map(|(monomial, coefficient)| ScalarTerm {
                monomial,
                coefficient,
            })
            .collect(),
    )
}

// ---------------------------------------------------------------------------
// Normalised rows from Vakint's own finalisation
// ---------------------------------------------------------------------------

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
    ) -> Result<Option<(BTreeMap<i64, Atom>, i64)>, VakintError> {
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
            self.finalize_rustred(combined, &deep, loop_count, RustRedMasterMode::Symbolic, None)
        })?;
        if value.contains_symbol(S.rustred_coefficient) || value.contains_symbol(S.rustred_master)
        {
            return Ok(None);
        }
        let epsilon_symbol = vk_symbol!(deep.epsilon_symbol.as_str());
        let epsilon = Atom::var(epsilon_symbol);
        // negative powers are not split by `coefficient_list`: shift first
        let shift = loop_count as i64 + 8;
        let shifted = (value * epsilon.pow(Atom::num(shift))).expand();
        let mut rows = BTreeMap::new();
        for (monomial, coefficient) in shifted.coefficient_list::<u8>(&[epsilon.clone()]) {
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
    /// run the legacy path (see the module documentation). Never an error.
    pub fn evaluate_scalar_vacuum_fast(
        &self,
        settings: &VakintSettings,
        term: &VakintTerm,
    ) -> Option<Atom> {
        let result = settings.with_resource_budget(|| self.fast_scalar_vacuum(settings, term));
        match result {
            Ok(Some(answer)) => {
                SERVED.fetch_add(1, Ordering::Relaxed);
                Some(match answer {
                    FastAnswer::Outcome(outcome) => outcome.into_atom(),
                    FastAnswer::UnexplainedZero => Atom::Zero,
                })
            }
            Ok(None) | Err(_) => {
                DECLINED.fetch_add(1, Ordering::Relaxed);
                None
            }
        }
    }

    /// [`Self::evaluate_scalar_vacuum_fast`] with the reason of a zero.
    /// `None`: ask [`Self::evaluate_integral_outcomes`], which also confirms
    /// every zero of a reduction by a second one.
    pub fn evaluate_scalar_vacuum_fast_outcome(
        &self,
        settings: &VakintSettings,
        term: &VakintTerm,
    ) -> Option<IntegralOutcome> {
        let result = settings.with_resource_budget(|| self.fast_scalar_vacuum(settings, term));
        match result {
            Ok(Some(FastAnswer::Outcome(outcome))) => {
                SERVED.fetch_add(1, Ordering::Relaxed);
                Some(outcome)
            }
            Ok(Some(FastAnswer::UnexplainedZero) | None) | Err(_) => {
                DECLINED.fetch_add(1, Ordering::Relaxed);
                None
            }
        }
    }

    fn fast_scalar_vacuum(
        &self,
        settings: &VakintSettings,
        term: &VakintTerm,
    ) -> Result<Option<FastAnswer>, VakintError> {
        let zero = |reason| Ok(Some(FastAnswer::Outcome(IntegralOutcome::Zero(reason))));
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
        if !term.normalize_propagator()? {
            return zero(ZeroReason::NoScale);
        }
        let matched_rules = term.prepare_integral_specs(self, settings, None)?;
        if matches!(matched_rules.canonical_topology, Topology::Propagator(_)) {
            return Ok(None);
        }
        let Some(EvaluationMethod::RustRed(options)) =
            self.evaluation_method(settings, &matched_rules.canonical_topology)
        else {
            return Ok(None);
        };
        if options.master_mode != RustRedMasterMode::Symbolic {
            return Ok(None);
        }
        let Ok(matched) = MatchedScalarFamily::try_new(&matched_rules) else {
            return Ok(None);
        };
        let Some(family) = VacuumFamily::from_loop_count(matched.loop_count) else {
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
        let Some(dimension) = S.rustred_dimension.get_symbol() else {
            return Ok(None);
        };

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
        let Some(numerator) = parse_scalar_numerator(&routed, loops, &epsilons) else {
            return Ok(None);
        };
        if numerator.is_empty() {
            return zero(ZeroReason::ZeroNumerator);
        }
        let Ok(lowered) = lower_numerator(family, &matched.powers, &numerator) else {
            return Ok(None);
        };

        let data = self.rustred_data()?;
        let snapshot = data.artifact(matched.family)?;
        // the legacy admission, on the ORIGINAL shifted keys
        for lowered_term in &lowered {
            let Ok(key) = IntegralKey::try_new(lowered_term.powers.iter().copied()) else {
                return Ok(None);
            };
            if snapshot.program().validate_entry(&key).is_err() {
                return Ok(None);
            }
        }
        let scope = scope_for(&data, &snapshot, settings);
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

        // coefficient series per (mass weight, representative), through
        // kmax - (lowest leading power of a representative)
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
        for lowered_term in &lowered {
            crate::execution::checkpoint()?;
            let Some(row) = scope.ibp.row(&reducer, family, &lowered_term.powers)? else {
                return Ok(None);
            };
            reduced.push(row);
        }
        // the representatives met, with the leading power of their rows
        // (the catalogue's `leading_power`: the normalisation has valuation 0)
        let (representatives, leading): (BTreeMap<u16, Atom>, BTreeMap<u16, i64>) = {
            let basis = scope
                .basis
                .lock()
                .unwrap_or_else(|poisoned| poisoned.into_inner());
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
            return Ok(Some(FastAnswer::UnexplainedZero));
        };
        // every coefficient order that can reach kmax against a row whose
        // valuation is at least `lowest_leading`
        let Some(coefficient_through) = kmax.checked_sub(lowest_leading) else {
            return Ok(None);
        };
        let mut coefficients: BTreeMap<(i64, u16), LaurentSeries<Rational>> = BTreeMap::new();
        for (lowered_term, row) in lowered.iter().zip(&reduced) {
            for (slot, c) in &row.terms {
                let Some(product) = lowered_term
                    .coefficient
                    .mul(c)
                    .checked_laurent(coefficient_through)
                else {
                    return Ok(None);
                };
                coefficients
                    .entry((lowered_term.mass_weight, *slot))
                    .or_insert_with(|| LaurentSeries::zero(coefficient_through))
                    .add_assign(&product);
            }
        }
        drop(reduced);

        // the convolution with Vakint's normalised rows
        let settings_key = {
            let mut s = settings.clone();
            s.number_of_terms_in_epsilon_expansion = 0;
            format!("{s:?}")
        };
        let mass = &matched.mass_squared;
        let mass_key = mass.to_canonical_string();
        let mut constants = ConstantBasis::new();
        let mut by_weight: BTreeMap<i64, LaurentSeries<ConstantCombination>> = BTreeMap::new();
        let mut census: BTreeMap<u16, i64> = BTreeMap::new();
        for ((weight, slot), c) in &coefficients {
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
            let cached = scope
                .rows
                .lock()
                .ok()
                .and_then(|rows| rows.get(&row_key).cloned());
            let row = match cached {
                Some(row) => row,
                None => {
                    let Some(computed) = self
                        .fast_path_normalized_row(
                            settings,
                            loops,
                            mass,
                            &representatives[slot],
                            through,
                        )
                        .ok()
                        .flatten()
                        .map(Arc::new)
                    else {
                        // Do not cache transient errors or declines permanently.
                        return Ok(None);
                    };
                    if let Ok(mut rows) = scope.rows.lock() {
                        rows.entry(row_key).or_insert_with(|| Arc::clone(&computed));
                    }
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
                    Some(atom) => ConstantCombination::constant(constants.intern(atom.clone())),
                    None => ConstantCombination::default(),
                });
            }
            let normalized_master = LaurentSeries::from_parts(row_start, parts, *row_through);
            let mut product = multiply(c, &normalized_master);
            if product.through() < kmax {
                return Ok(None);
            }
            product.truncate(kmax);
            by_weight
                .entry(*weight)
                .or_insert_with(|| LaurentSeries::zero(kmax))
                .add_assign(&product);
        }
        for (slot, last) in census {
            crate::census::note_required_master(leading[&slot], last);
        }

        // emission: sum_w mass^w * series_w, expanded once
        let mut value = Vec::with_capacity(by_weight.len());
        for (weight, series) in &by_weight {
            let context = EmissionContext {
                basis: &constants,
                epsilon: Atom::var(epsilon),
                log: None,
                overall: mass.pow(Atom::num(*weight)),
            };
            let Ok(part) = emit(series, &context) else {
                return Ok(None);
            };
            value.push(part);
        }
        let value = Atom::add_many(value).expand();
        Ok(Some(if value.is_zero() {
            FastAnswer::UnexplainedZero
        } else {
            FastAnswer::Outcome(IntegralOutcome::Value(value))
        }))
    }
}

#[cfg(test)]
#[path = "fast_path_tests.rs"]
mod tests;
