//! Exact monomial-basis decomposition of repeated polynomial families.

use std::collections::{BTreeMap, HashMap, HashSet};

use rayon::iter::{IntoParallelRefIterator, ParallelIterator};
use spenso::network::parsing::{AtomStructureExt, StrictTensorFilter};
use symbolica::prelude::*;

use super::CacheFormals;
use super::family_cache;
use super::lowering::ComponentFamilyId;

/// Minimum distinct call-site argument tuples before attempting exact
/// monomial-basis decomposition of a polynomial numerator family.
pub(super) const MONOMIAL_BASIS_MIN_UNIQUE_CALLS: usize = 3;
/// Minimum factor by which a monomial-basis decomposition must reduce the
/// distinct body evaluations of a family. Slices expand each body over the
/// monomials of its formals and so forfeit its compact factorization, while
/// every call occurrence evaluates the inlined monomial sum. Fewer distinct
/// evaluations alone, such as 13 slices for 18 calls, cost more in Spenso,
/// evaluator construction and memory than they save.
const MONOMIAL_BASIS_MIN_CALL_REDUCTION: usize = 2;
/// Maximum number of weighted basis elements, distinct calls times monomials,
/// that the calls of a monomial-basis family may expand into. Each call is
/// lowered into every basis element weighted by a product of its arguments, and
/// the weights of different calls combine only where their other factors agree,
/// which is rare in a CFF root. Without this bound the lowered root, and the
/// evaluator built from it, grow quadratically with `unique_calls`; a family
/// with a larger basis keeps its body.
const MONOMIAL_BASIS_MAX_EXPANDED_TERMS: usize = 1 << 14;

/// Estimated size of one weighted slice call in the outer root: a reference to
/// a zero-argument component and to its weight.
const WEIGHTED_SLICE_CALL_BYTES: usize = 32;

/// Calls served by one lowered shadow, over every family that rebinds it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct ShadowCalls {
    /// Distinct argument tuples, each evaluating the undecomposed body once.
    pub(super) unique: usize,
    /// Call sites, each expanding into one weighted term per monomial slice.
    pub(super) sites: usize,
}

/// Largest monomial basis accepted for `unique_calls` distinct calls: at least
/// a [`MONOMIAL_BASIS_MIN_CALL_REDUCTION`]-fold reduction in distinct body
/// evaluations, and at most [`MONOMIAL_BASIS_MAX_EXPANDED_TERMS`] weighted
/// elements across all distinct calls.
pub(super) fn max_monomials(unique_calls: usize) -> usize {
    (unique_calls / MONOMIAL_BASIS_MIN_CALL_REDUCTION)
        .min(MONOMIAL_BASIS_MAX_EXPANDED_TERMS / unique_calls.max(1))
}

/// Largest monomial basis accepted for a group of alpha-equivalent families
/// sharing one canonical shadow: satisfies every member's individual
/// [`max_monomials`] bound and caps the group's combined weighted elements at
/// [`MONOMIAL_BASIS_MAX_EXPANDED_TERMS`].
pub(super) fn group_max_monomials(call_counts: impl IntoIterator<Item = usize>) -> usize {
    let mut min_budget = usize::MAX;
    let mut total_calls = 0usize;
    for calls in call_counts {
        min_budget = min_budget.min(max_monomials(calls));
        total_calls = total_calls.saturating_add(calls);
    }
    MONOMIAL_BASIS_MAX_EXPANDED_TERMS
        .checked_div(total_calls)
        .map_or(0, |limit| min_budget.min(limit))
}

/// Maximum intermediate monomials permitted inside [`DomainMonomialCollector`]
/// before algebraic cancellation can reduce a sub-expression. Preserves up to
/// `360` intermediate terms at `180` calls (`max_monomials == 90`) while
/// keeping a `256`-term floor for smaller budgets.
fn intermediate_term_limit(max_monomials: usize) -> usize {
    max_monomials.saturating_mul(4).max(256)
}
/// Maximum single collected component body size in bytes considered for
/// exact monomial-basis decomposition of an open-index tensor family.
pub(crate) const MONOMIAL_BASIS_MAX_COMPONENT_BYTES: usize = 64 * 1024;
/// Maximum raw body size in bytes considered for exact monomial-basis
/// decomposition of a scalar (0-open-port) numerator family such as a global
/// 2-loop numerator with 3-gluon vertices.
pub(super) const MONOMIAL_BASIS_MAX_SCALAR_BYTES: usize = 4 * 1024 * 1024;
/// Largest total degree of a collected monomial.
const MAX_MONOMIAL_DEGREE: u32 = 64;
/// Largest power of a non-variable polynomial base that is expanded.
const MAX_EXPANDED_POWER: i64 = 8;
/// Largest number of extra scalar-weight bytes that collecting one linear
/// combination of slice calls may add by copying its weight into every slice.
/// Heavier weights, such as per-orientation energy denominators, stay factored
/// over their combination instead.
const MAX_DISTRIBUTED_WEIGHT_BYTES: usize = 4 * 1024;

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(super) enum FormalArgDomain {
    Const(Atom),
    UnitSign,
    TernarySign,
    General,
}

impl FormalArgDomain {
    /// Smallest exponent equal to `exponent` over this domain.
    fn reduce_exponent(&self, exponent: u32) -> u32 {
        if exponent == 0 {
            return 0;
        }
        match self {
            Self::UnitSign => exponent % 2,
            Self::TernarySign => {
                if exponent % 2 == 1 {
                    1
                } else {
                    2
                }
            }
            Self::Const(_) => 0,
            Self::General => exponent,
        }
    }
}

#[derive(Clone)]
pub(super) struct CachedMonomialSlice {
    pub(super) monomial: Atom,
    /// Sorted `(logical_index, collected_coeff)` with canonical formal vars.
    pub(super) comp_coeffs: Vec<(Atom, Atom)>,
}

#[derive(Clone)]
pub(super) struct CachedMonomialDecomp {
    pub(super) raw_unique_bytes: usize,
    pub(super) total_coeff_bytes: usize,
    pub(super) slices: Vec<CachedMonomialSlice>,
}

impl CachedMonomialDecomp {
    /// Whether evaluating the slices once instead of the body at every distinct
    /// call saves more than the slices add to the outer root.
    ///
    /// Every call site grows from one shadow to a weighted term per slice, and
    /// the outer contraction visits all `populated_components` of each term.
    /// Weights rarely combine across call sites of a CFF root, so a body with
    /// little work to share, such as a color-free vertex, is cheaper to
    /// evaluate at every distinct call.
    pub(super) fn reduces_work(&self, calls: ShadowCalls, populated_components: usize) -> bool {
        let saved = calls
            .unique
            .saturating_mul(self.raw_unique_bytes)
            .saturating_sub(self.total_coeff_bytes);
        let added = calls
            .sites
            .saturating_mul(self.slices.len().saturating_sub(1))
            .saturating_mul(populated_components)
            .saturating_mul(WEIGHTED_SLICE_CALL_BYTES);
        saved > added
    }
}

#[derive(Clone)]
pub(super) enum CachedMonomialEntry {
    NotPolynomial,
    /// Final basis exceeded the accepted budget with this exact slice count.
    TooManyMonomials(usize),
    /// Intermediate polynomial collection exceeded this collector term limit
    /// before cancellation could reduce it.
    TooManyIntermediateTerms(usize),
    Ready(CachedMonomialDecomp),
}

impl CachedMonomialEntry {
    /// Whether this outcome still holds for a `max_monomials` basis budget. A
    /// monomial count that exceeded a smaller budget may fit a larger one.
    pub(super) fn covers(&self, max_monomials: usize) -> bool {
        match self {
            Self::NotPolynomial | Self::Ready(_) => true,
            Self::TooManyMonomials(monomials) => max_monomials < *monomials,
            Self::TooManyIntermediateTerms(terms) => {
                intermediate_term_limit(max_monomials) < *terms
            }
        }
    }
}

#[derive(Debug)]
enum MonomialCollectError {
    NotPolynomial,
    TooManyTerms(usize),
}

/// Polynomial over the active formals, keyed by exponent vectors.
type ExponentPolynomial = BTreeMap<Vec<u32>, Atom>;

/// Product of `factors`, or one when there are none.
fn product_or_one(factors: Vec<Atom>) -> Atom {
    if factors.is_empty() {
        Atom::num(1)
    } else {
        Atom::product(factors)
    }
}

/// Sum the terms of every exponent vector, dropping cancelled monomials.
fn collapse(terms: BTreeMap<Vec<u32>, Vec<Atom>>) -> ExponentPolynomial {
    let mut polynomial = BTreeMap::new();
    for (exponents, terms) in terms {
        let sum = Atom::sum(terms);
        if !sum.is_zero() {
            polynomial.insert(exponents, sum);
        }
    }
    polynomial
}

/// Exact expansion of a body over the monomials of its active formals, with
/// exponents reduced by the value domain of each formal.
struct DomainMonomialCollector<'a> {
    active_positions: &'a HashMap<Symbol, usize>,
    active_domains: &'a [FormalArgDomain],
    max_terms: usize,
}

impl DomainMonomialCollector<'_> {
    fn constant_exponents(&self) -> Vec<u32> {
        vec![0; self.active_domains.len()]
    }

    /// `coefficient` times the constant monomial, empty when it vanishes.
    fn constant(&self, coefficient: Atom) -> ExponentPolynomial {
        let mut polynomial = BTreeMap::new();
        if !coefficient.is_zero() {
            polynomial.insert(self.constant_exponents(), coefficient);
        }
        polynomial
    }

    /// The monomial of the active formal at `position` raised to `exponent`.
    fn power_of_active(&self, position: usize, exponent: u32) -> ExponentPolynomial {
        let mut exponents = self.constant_exponents();
        exponents[position] = self.active_domains[position].reduce_exponent(exponent);
        BTreeMap::from([(exponents, Atom::num(1))])
    }

    fn active_position(&self, view: AtomView<'_>) -> Option<usize> {
        let AtomView::Var(var) = view else {
            return None;
        };
        self.active_positions.get(&var.get_symbol()).copied()
    }

    fn has_active(&self, view: AtomView<'_>) -> bool {
        let mut found = false;
        view.visitor(&mut |part| {
            if let AtomView::Var(var) = part
                && self.active_positions.contains_key(&var.get_symbol())
            {
                found = true;
                return false;
            }
            !found
        });
        found
    }

    fn check_term_count(&self, terms: usize) -> Result<(), MonomialCollectError> {
        if terms > self.max_terms {
            Err(MonomialCollectError::TooManyTerms(terms))
        } else {
            Ok(())
        }
    }

    fn collect(&self, view: AtomView<'_>) -> Result<ExponentPolynomial, MonomialCollectError> {
        if let Some(position) = self.active_position(view) {
            return Ok(self.power_of_active(position, 1));
        }
        if !self.has_active(view) {
            return Ok(self.constant(view.to_owned()));
        }
        match view {
            AtomView::Add(sum) => self.collect_sum(sum),
            AtomView::Mul(product) => self.collect_product(product),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                self.collect_power(base, exponent)
            }
            _ => Err(MonomialCollectError::NotPolynomial),
        }
    }

    fn collect_sum<'v>(
        &self,
        terms: impl IntoIterator<Item = AtomView<'v>>,
    ) -> Result<ExponentPolynomial, MonomialCollectError> {
        let mut accumulated = BTreeMap::<Vec<u32>, Vec<Atom>>::new();
        for term in terms {
            for (exponents, coefficient) in self.collect(term)? {
                accumulated.entry(exponents).or_default().push(coefficient);
                self.check_term_count(accumulated.len())?;
            }
        }
        Ok(collapse(accumulated))
    }

    fn collect_product<'v>(
        &self,
        factors: impl IntoIterator<Item = AtomView<'v>>,
    ) -> Result<ExponentPolynomial, MonomialCollectError> {
        let mut constant_factors = Vec::new();
        let mut polynomial_factors = Vec::new();
        for factor in factors {
            if self.has_active(factor) {
                polynomial_factors.push(self.collect(factor)?);
            } else {
                constant_factors.push(factor.to_owned());
            }
        }
        let mut product = self.constant(product_or_one(constant_factors));
        if product.is_empty() {
            return Ok(product);
        }
        for factor in polynomial_factors {
            product = self.multiply(&product, &factor)?;
        }
        Ok(product)
    }

    fn collect_power(
        &self,
        base: AtomView<'_>,
        exponent: AtomView<'_>,
    ) -> Result<ExponentPolynomial, MonomialCollectError> {
        let exponent = i64::try_from(exponent).map_err(|_| MonomialCollectError::NotPolynomial)?;
        if exponent < 0 {
            return Err(MonomialCollectError::NotPolynomial);
        }
        if exponent == 0 {
            return Ok(BTreeMap::from([(self.constant_exponents(), Atom::num(1))]));
        }
        if let Some(position) = self.active_position(base) {
            let exponent = u32::try_from(exponent)
                .ok()
                .filter(|&exponent| exponent <= MAX_MONOMIAL_DEGREE)
                .ok_or(MonomialCollectError::NotPolynomial)?;
            return Ok(self.power_of_active(position, exponent));
        }
        if exponent > MAX_EXPANDED_POWER {
            return Err(MonomialCollectError::NotPolynomial);
        }
        let base = self.collect(base)?;
        let mut power = base.clone();
        for _ in 1..exponent {
            power = self.multiply(&power, &base)?;
        }
        Ok(power)
    }

    fn multiply(
        &self,
        lhs: &ExponentPolynomial,
        rhs: &ExponentPolynomial,
    ) -> Result<ExponentPolynomial, MonomialCollectError> {
        let mut accumulated = BTreeMap::<Vec<u32>, Vec<Atom>>::new();
        for (lhs_exponents, lhs_coefficient) in lhs {
            for (rhs_exponents, rhs_coefficient) in rhs {
                let exponents = self.multiply_exponents(lhs_exponents, rhs_exponents)?;
                accumulated
                    .entry(exponents)
                    .or_default()
                    .push(lhs_coefficient * rhs_coefficient);
                self.check_term_count(accumulated.len())?;
            }
        }
        Ok(collapse(accumulated))
    }

    /// Domain-reduced exponents of the product of two monomials.
    fn multiply_exponents(
        &self,
        lhs: &[u32],
        rhs: &[u32],
    ) -> Result<Vec<u32>, MonomialCollectError> {
        let mut exponents = Vec::with_capacity(lhs.len());
        let mut total_degree = 0u32;
        for ((&left, &right), domain) in lhs.iter().zip(rhs).zip(self.active_domains) {
            let sum = left
                .checked_add(right)
                .ok_or(MonomialCollectError::NotPolynomial)?;
            let reduced = domain.reduce_exponent(sum);
            total_degree = total_degree
                .checked_add(reduced)
                .ok_or(MonomialCollectError::NotPolynomial)?;
            if total_degree > MAX_MONOMIAL_DEGREE {
                return Err(MonomialCollectError::NotPolynomial);
            }
            exponents.push(reduced);
        }
        Ok(exponents)
    }
}

/// Value domain of every formal argument over the distinct call tuples.
pub(super) fn infer_formal_domains(
    formal_count: usize,
    call_tuples: Option<&HashSet<Vec<Atom>>>,
) -> Vec<FormalArgDomain> {
    if formal_count == 0 {
        Vec::new()
    } else if let Some(call_tuples) = call_tuples
        && !call_tuples.is_empty()
    {
        (0..formal_count)
            .map(|pos| {
                let mut first: Option<&Atom> = None;
                let mut all_same = true;
                let mut all_unit_sign = true;
                let mut all_ternary_sign = true;
                for tuple in call_tuples {
                    let val = &tuple[pos];
                    if let Some(prev) = first {
                        all_same &= prev == val;
                    } else {
                        first = Some(val);
                    }
                    let is_int = i64::try_from(val.as_view()).ok();
                    all_unit_sign &= matches!(is_int, Some(-1 | 1));
                    all_ternary_sign &= matches!(is_int, Some(-1..=1));
                }
                if all_same
                    && let Some(val) = first
                    && matches!(val.as_view(), AtomView::Num(_))
                {
                    FormalArgDomain::Const(val.clone())
                } else if all_unit_sign {
                    FormalArgDomain::UnitSign
                } else if all_ternary_sign {
                    FormalArgDomain::TernarySign
                } else {
                    FormalArgDomain::General
                }
            })
            .collect::<Vec<_>>()
    } else {
        vec![FormalArgDomain::General; formal_count]
    }
}

/// Successful decompositions, or the cached outcome of the first failure kind:
/// any non-polynomial body wins over the largest monomial overflow.
fn settle_decompositions(
    decomposed: Vec<Result<Vec<(Atom, Atom)>, MonomialCollectError>>,
) -> Result<Vec<Vec<(Atom, Atom)>>, CachedMonomialEntry> {
    let mut max_overflow: Option<usize> = None;
    for outcome in &decomposed {
        match outcome {
            Err(MonomialCollectError::NotPolynomial) => {
                return Err(CachedMonomialEntry::NotPolynomial);
            }
            Err(MonomialCollectError::TooManyTerms(terms)) => {
                max_overflow = Some(max_overflow.map_or(*terms, |prev| prev.max(*terms)));
            }
            Ok(_) => {}
        }
    }
    if let Some(terms) = max_overflow {
        return Err(CachedMonomialEntry::TooManyIntermediateTerms(terms));
    }
    Ok(decomposed.into_iter().flatten().collect())
}

/// Decompose raw component bodies over monomials of their active formals,
/// stopping when the basis would exceed `max_monomials`.
/// `cache_formals` must cover `formal_count` positions.
pub(super) fn compute_cached_monomial_decomp(
    raw_entries: &[(Atom, Atom)],
    formal_count: usize,
    arg_domains: &[FormalArgDomain],
    max_monomials: usize,
    compact_budget: usize,
    cache_formals: &CacheFormals,
) -> CachedMonomialEntry {
    if max_monomials == 0 {
        return CachedMonomialEntry::TooManyMonomials(1);
    }
    let formal_vars = (0..formal_count)
        .map(|pos| Atom::var(cache_formals.var(pos)))
        .collect::<Vec<_>>();
    let const_replacements = formal_vars
        .iter()
        .zip(arg_domains)
        .filter_map(|(formal, domain)| match domain {
            FormalArgDomain::Const(val) => Some(Replacement::new(formal.to_pattern(), val.clone())),
            _ => None,
        })
        .collect::<Vec<_>>();
    let mut active_vars = Vec::new();
    let mut active_domains = Vec::new();
    let mut active_positions = HashMap::new();
    for (pos, (formal, domain)) in formal_vars.iter().zip(arg_domains).enumerate() {
        if !matches!(domain, FormalArgDomain::Const(_)) {
            active_positions.insert(cache_formals.var(pos), active_vars.len());
            active_vars.push(formal.clone());
            active_domains.push(domain.clone());
        }
    }
    let collector = DomainMonomialCollector {
        active_positions: &active_positions,
        active_domains: &active_domains,
        max_terms: intermediate_term_limit(max_monomials),
    };

    let exps_to_monomial = |exps: &[u32]| -> Atom {
        let mut factors = Vec::new();
        for (var, &e) in active_vars.iter().zip(exps) {
            if e == 1 {
                factors.push(var.clone());
            } else if e > 1 {
                factors.push(var.pow(Atom::num(i64::from(e))));
            }
        }
        product_or_one(factors)
    };

    let mut unique_map = HashMap::<AtomView<'_>, usize>::new();
    let mut unique_raw = Vec::new();
    let mut entry_uid = Vec::with_capacity(raw_entries.len());
    let mut raw_unique_bytes = 0usize;
    for (_, body) in raw_entries {
        if let Some(&uid) = unique_map.get(&body.as_view()) {
            entry_uid.push(uid);
        } else {
            let uid = unique_raw.len();
            unique_map.insert(body.as_view(), uid);
            raw_unique_bytes = raw_unique_bytes.saturating_add(body.as_view().get_byte_size());
            unique_raw.push(body);
            entry_uid.push(uid);
        }
    }

    let decompose_one = |body: &&Atom| -> Result<Vec<(Atom, Atom)>, MonomialCollectError> {
        let specialized = if const_replacements.is_empty() {
            (*body).clone()
        } else {
            body.replace_multiple(&const_replacements)
        };
        if active_vars.is_empty() {
            return Ok(if specialized.is_zero() {
                Vec::new()
            } else {
                vec![(Atom::num(1), specialized)]
            });
        }
        let polynomial = collector.collect(specialized.as_view())?;
        Ok(polynomial
            .into_iter()
            .map(|(exps, coeff)| (exps_to_monomial(&exps), coeff))
            .collect())
    };

    let decomposed: Vec<Result<Vec<(Atom, Atom)>, MonomialCollectError>> = if unique_raw.len() > 1 {
        unique_raw.par_iter().map(decompose_one).collect()
    } else {
        unique_raw.iter().map(decompose_one).collect()
    };
    let decomposed = match settle_decompositions(decomposed) {
        Ok(decomposed) => decomposed,
        Err(outcome) => return outcome,
    };

    let mut monomial_map = BTreeMap::<Atom, Vec<(Atom, Atom)>>::new();
    for ((index, _), uid) in raw_entries.iter().zip(entry_uid) {
        for (monomial, coeff) in &decomposed[uid] {
            if !coeff.is_zero() {
                monomial_map
                    .entry(monomial.clone())
                    .or_default()
                    .push((index.clone(), coeff.clone()));
            }
        }
    }
    if monomial_map.is_empty() {
        return CachedMonomialEntry::NotPolynomial;
    }
    if monomial_map.len() > max_monomials {
        return CachedMonomialEntry::TooManyMonomials(monomial_map.len());
    }

    // Deduplicate raw monomial coefficients across all slices and collect them in parallel.
    let mut unique_coeff_map = HashMap::<Atom, usize>::new();
    let mut unique_coeffs_raw = Vec::new();
    let mut slice_plans = Vec::with_capacity(monomial_map.len());
    for (monomial, comp_coeffs) in monomial_map {
        let mut mapped = Vec::with_capacity(comp_coeffs.len());
        for (index, coeff) in comp_coeffs {
            let cid = match unique_coeff_map.get(&coeff) {
                Some(&id) => id,
                None => {
                    let id = unique_coeffs_raw.len();
                    unique_coeff_map.insert(coeff.clone(), id);
                    unique_coeffs_raw.push(coeff);
                    id
                }
            };
            mapped.push((index, cid));
        }
        slice_plans.push((monomial, mapped));
    }

    let collect_within = |coeff: &Atom| -> Atom {
        family_cache::collect_compact_factors_up_to(coeff, compact_budget)
    };
    let unique_coeffs_collected: Vec<Atom> = if unique_coeffs_raw.len() > 1 {
        unique_coeffs_raw.par_iter().map(collect_within).collect()
    } else {
        unique_coeffs_raw.iter().map(collect_within).collect()
    };

    let mut total_coeff_bytes = 0usize;
    let mut slices = Vec::with_capacity(slice_plans.len());
    for (monomial, mapped) in slice_plans {
        let mut seen = HashSet::<AtomView<'_>>::new();
        let mut comp_coeffs = Vec::with_capacity(mapped.len());
        for (index, cid) in mapped {
            let coeff = &unique_coeffs_collected[cid];
            if seen.insert(coeff.as_view()) {
                total_coeff_bytes =
                    total_coeff_bytes.saturating_add(coeff.as_view().get_byte_size());
            }
            comp_coeffs.push((index, coeff.clone()));
        }
        slices.push(CachedMonomialSlice {
            monomial,
            comp_coeffs,
        });
    }

    CachedMonomialEntry::Ready(CachedMonomialDecomp {
        raw_unique_bytes,
        total_coeff_bytes,
        slices,
    })
}

/// A sum term linear in monomial-basis calls.
struct BasisTerm {
    /// `(coefficient, basis_call)` of the linear basis factor.
    pairs: Vec<(Atom, Atom)>,
    /// Sorted remaining tensor factors.
    cofactors: Vec<Atom>,
    /// Product of the remaining pure scalar factors.
    weight: Atom,
}

/// Groups linear combinations of monomial-basis slice calls by their tensor
/// co-factors.
struct MonomialBasisCollector<'a> {
    monomial_slices: &'a HashSet<ComponentFamilyId>,
    shadow_symbol: Symbol,
    component_symbol: Symbol,
}

impl MonomialBasisCollector<'_> {
    fn mentions_components(&self, view: AtomView<'_>) -> bool {
        view.contains_symbol(self.shadow_symbol) || view.contains_symbol(self.component_symbol)
    }

    fn is_pure_scalar(&self, view: AtomView<'_>) -> bool {
        !self.mentions_components(view) && !view.is_tensorial(StrictTensorFilter::Tagged)
    }

    /// Whether `view` calls a monomial-basis slice.
    fn is_basis_call(&self, view: AtomView<'_>) -> bool {
        let AtomView::Fun(call) = view else {
            return false;
        };
        if call.get_symbol() != self.shadow_symbol && call.get_symbol() != self.component_symbol {
            return false;
        }
        if call.get_nargs() < 2 {
            return false;
        }
        let (Ok(family), Ok(term)) = (usize::try_from(call.get(0)), usize::try_from(call.get(1)))
        else {
            return false;
        };
        self.monomial_slices
            .contains(&ComponentFamilyId { family, term })
    }

    /// `(scalar_coefficient, basis_call)` of a single scaled basis call.
    fn single_basis(&self, view: AtomView<'_>) -> Option<(Atom, Atom)> {
        if self.is_basis_call(view) {
            return Some((Atom::num(1), view.to_owned()));
        }
        let AtomView::Mul(product) = view else {
            return None;
        };
        let mut basis: Option<Atom> = None;
        let mut scalars = Vec::new();
        for factor in product {
            if self.is_basis_call(factor) {
                if basis.is_some() {
                    return None;
                }
                basis = Some(factor.to_owned());
            } else if self.is_pure_scalar(factor) {
                scalars.push(factor.to_owned());
            } else {
                return None;
            }
        }
        Some((product_or_one(scalars), basis?))
    }

    /// Scaled basis calls of a linear combination of them.
    fn linear_basis(&self, view: AtomView<'_>) -> Option<Vec<(Atom, Atom)>> {
        if let Some(single) = self.single_basis(view) {
            return Some(vec![single]);
        }
        let AtomView::Add(sum) = view else {
            return None;
        };
        let mut pairs = Vec::new();
        for term in sum {
            pairs.push(self.single_basis(term)?);
        }
        (!pairs.is_empty()).then_some(pairs)
    }

    /// Split a sum term at its first linear basis factor.
    fn basis_term(&self, term: AtomView<'_>) -> Option<BasisTerm> {
        let factors = match term {
            AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
            _ => vec![term],
        };
        let (basis_position, pairs) =
            factors.iter().enumerate().find_map(|(position, factor)| {
                self.linear_basis(*factor).map(|pairs| (position, pairs))
            })?;
        let mut cofactors = Vec::new();
        let mut scalars = Vec::new();
        for (position, factor) in factors.into_iter().enumerate() {
            if position == basis_position {
                continue;
            }
            if self.is_pure_scalar(factor) {
                scalars.push(factor.to_owned());
            } else {
                cofactors.push(factor.to_owned());
            }
        }
        cofactors.sort();
        Some(BasisTerm {
            pairs,
            cofactors,
            weight: product_or_one(scalars),
        })
    }

    fn collect(&self, view: AtomView<'_>) -> Atom {
        if !self.mentions_components(view) {
            return view.to_owned();
        }
        match view {
            AtomView::Add(sum) => self.collect_sum(sum),
            AtomView::Mul(product) => Atom::product(
                product
                    .iter()
                    .map(|factor| self.collect(factor))
                    .collect::<Vec<_>>(),
            ),
            AtomView::Fun(call) if call.get_symbol() == Symbol::IF => Symbol::IF.call_args(
                call.iter()
                    .map(|argument| self.collect(argument))
                    .collect::<Vec<_>>(),
            ),
            _ => view.to_owned(),
        }
    }

    fn collect_sum<'v>(&self, terms: impl IntoIterator<Item = AtomView<'v>>) -> Atom {
        let mut grouped = BTreeMap::<(Atom, Vec<Atom>), Vec<Atom>>::new();
        // Heavy weights times their whole combination, by co-factors.
        let mut factored = BTreeMap::<Vec<Atom>, Vec<Atom>>::new();
        let mut passthrough = Vec::new();
        for term in terms {
            let term = self.collect(term);
            let basis_term = self.basis_term(term.as_view());
            match basis_term {
                Some(BasisTerm {
                    pairs,
                    cofactors,
                    weight,
                }) if weight
                    .as_view()
                    .get_byte_size()
                    .saturating_mul(pairs.len() - 1)
                    <= MAX_DISTRIBUTED_WEIGHT_BYTES =>
                {
                    for (coeff, basis) in pairs {
                        grouped
                            .entry((basis, cofactors.clone()))
                            .or_default()
                            .push(&weight * &coeff);
                    }
                }
                Some(BasisTerm {
                    pairs,
                    cofactors,
                    weight,
                }) => {
                    let combination = Atom::sum(
                        pairs
                            .into_iter()
                            .map(|(coeff, basis)| coeff * basis)
                            .collect::<Vec<_>>(),
                    );
                    factored
                        .entry(cofactors)
                        .or_default()
                        .push(weight * combination);
                }
                None => passthrough.push(term),
            }
        }
        for (cofactors, terms) in factored {
            let mut product = Vec::with_capacity(1 + cofactors.len());
            product.push(Atom::sum(terms));
            product.extend(cofactors);
            passthrough.push(Atom::product(product));
        }
        for ((basis, cofactors), weight_terms) in grouped {
            let weight = Atom::sum(weight_terms);
            if !weight.is_zero() {
                let mut product = Vec::with_capacity(2 + cofactors.len());
                product.push(weight);
                product.push(basis);
                product.extend(cofactors);
                passthrough.push(Atom::product(product));
            }
        }
        Atom::sum(passthrough)
    }
}

/// Group linear combinations of monomial-basis slice calls by their tensor
/// co-factors, so each slice basis appears once per distinct co-factor.
/// Scalar weights too heavy to copy into every slice multiply their whole
/// combination instead.
pub(super) fn collect_monomial_basis_sums(
    root: AtomView<'_>,
    monomial_slices: &HashSet<ComponentFamilyId>,
    shadow_symbol: Symbol,
    component_symbol: Symbol,
) -> Atom {
    if monomial_slices.is_empty() {
        return root.to_owned();
    }
    MonomialBasisCollector {
        monomial_slices,
        shadow_symbol,
        component_symbol,
    }
    .collect(root)
}

#[cfg(test)]
mod tests {
    use spenso::network::library::symbolic::ETS;
    use spenso::structure::representation::{Minkowski, RepName};
    use spenso::structure::slot::IsAbstractSlot;

    use crate::numerator::aind::Aind;

    use super::*;

    /// Slice calls of family 0 and the collected sum of a root with
    /// per-term `weights` over the combination `x^o b0 + y b1 + b2`.
    fn collect_weighted_combinations(weights: &[Atom]) -> (Atom, Atom, [Atom; 3]) {
        let shadow = symbol!("monomial_basis_test::shadow");
        let component = symbol!("monomial_basis_test::component");
        let x = Atom::var(symbol!("monomial_basis_test::x"));
        let y = Atom::var(symbol!("monomial_basis_test::y"));
        let terms = [1_000_000, 1_000_001, 1_000_002];
        let slices = terms
            .iter()
            .map(|&term| ComponentFamilyId { family: 0, term })
            .collect::<HashSet<_>>();
        let bases = terms.map(|term| function!(component, 0, term, 0));
        let root = Atom::sum(
            weights
                .iter()
                .zip(0i64..)
                .map(|(weight, power)| {
                    weight * (x.pow(power) * &bases[0] + &y * &bases[1] + &bases[2])
                })
                .collect::<Vec<_>>(),
        );
        let collected = collect_monomial_basis_sums(root.as_view(), &slices, shadow, component);
        (root, collected, bases)
    }

    #[test]
    fn light_weights_are_collected_per_slice() {
        let weights = (1..=4).map(Atom::num).collect::<Vec<_>>();
        let (_, collected, [b0, b1, b2]) = collect_weighted_combinations(&weights);
        let x = Atom::var(symbol!("monomial_basis_test::x"));
        let y = Atom::var(symbol!("monomial_basis_test::y"));
        let b0_weight = Atom::sum(
            (0i64..4)
                .map(|power| Atom::num(power + 1) * x.pow(power))
                .collect::<Vec<_>>(),
        );
        let expected = b0_weight * b0 + Atom::num(10) * y * b1 + Atom::num(10) * b2;
        assert_eq!(collected, expected);
    }

    #[test]
    fn heavy_weights_stay_factored_over_their_combination() {
        let x = Atom::var(symbol!("monomial_basis_test::x"));
        let weights = (0..4i64)
            .map(|shift| {
                Atom::product(
                    (1..=200i64)
                        .map(|n| &x + Atom::num(n + shift))
                        .collect::<Vec<_>>(),
                )
            })
            .collect::<Vec<_>>();
        assert!(
            weights
                .iter()
                .all(|weight| 2 * weight.as_view().get_byte_size() > MAX_DISTRIBUTED_WEIGHT_BYTES)
        );
        // Distributing would copy every weight into each of the three slices.
        let (root, collected, _) = collect_weighted_combinations(&weights);
        assert!(
            collected == root,
            "collected {} bytes, root {} bytes",
            collected.as_view().get_byte_size(),
            root.as_view().get_byte_size()
        );
    }

    #[test]
    fn mixed_heavy_and_light_weights_preserve_tensor_cofactors_and_sum() {
        let shadow = symbol!("monomial_basis_test::mixed_shadow");
        let component = symbol!("monomial_basis_test::mixed_component");
        let x = Atom::var(symbol!("monomial_basis_test::mixed_x"));
        let y = Atom::var(symbol!("monomial_basis_test::mixed_y"));
        let terms = [1_000_000, 1_000_001, 1_000_002];
        let slices = terms
            .iter()
            .map(|&term| ComponentFamilyId { family: 0, term })
            .collect::<HashSet<_>>();
        let bases = terms.map(|term| function!(component, 0, term, 0));
        let mink = Minkowski {}.new_rep(4);
        let cofactor_a = function!(
            ETS.metric,
            mink.slot::<Aind, _>(1).to_atom(),
            mink.slot::<Aind, _>(2).to_atom()
        );
        let cofactor_b = function!(
            ETS.metric,
            mink.slot::<Aind, _>(3).to_atom(),
            mink.slot::<Aind, _>(4).to_atom()
        );
        assert!(
            cofactor_a
                .as_view()
                .is_tensorial(StrictTensorFilter::Tagged)
        );
        assert!(
            cofactor_b
                .as_view()
                .is_tensorial(StrictTensorFilter::Tagged)
        );
        let heavy_weight = |shift: i64| {
            Atom::product(
                (1..=200i64)
                    .map(|n| &x + Atom::num(n + shift))
                    .collect::<Vec<_>>(),
            )
        };
        let heavy_a0 = heavy_weight(0);
        let heavy_a1 = heavy_weight(1);
        let heavy_b0 = heavy_weight(2);
        assert!(2 * heavy_a0.as_view().get_byte_size() > MAX_DISTRIBUTED_WEIGHT_BYTES);

        let combo_0 = &x * &bases[0] + &y * &bases[1] + &bases[2];
        let combo_1 = -(&x * &bases[0]) + Atom::num(2) * &y * &bases[1] + Atom::num(3) * &bases[2];
        let root = Atom::num(2) * &cofactor_a * &combo_0
            + Atom::num(5) * &cofactor_a * &combo_1
            + &heavy_a0 * &cofactor_a * &combo_0
            + &heavy_a1 * &cofactor_a * &combo_1
            + Atom::num(-3) * &cofactor_b * &combo_0
            + &heavy_b0 * &cofactor_b * &combo_1;

        let collected = collect_monomial_basis_sums(root.as_view(), &slices, shadow, component);

        // Light terms merge per slice and cofactor (`2*combo_0 + 5*combo_1` for
        // `cofactor_a`, `-3*combo_0` for `cofactor_b`), while heavy terms stay
        // factored over their whole combinations per cofactor.
        let expected = Atom::num(-3) * &x * &bases[0] * &cofactor_a
            + Atom::num(12) * &y * &bases[1] * &cofactor_a
            + Atom::num(17) * &bases[2] * &cofactor_a
            + (&heavy_a0 * &combo_0 + &heavy_a1 * &combo_1) * &cofactor_a
            + Atom::num(-3) * &x * &bases[0] * &cofactor_b
            + Atom::num(-3) * &y * &bases[1] * &cofactor_b
            + Atom::num(-3) * &bases[2] * &cofactor_b
            + (&heavy_b0 * &combo_1) * &cofactor_b;
        assert_eq!(collected, expected);
        assert_eq!(collected.expand(), root.expand());
        assert_ne!(collected, root);
    }

    #[test]
    fn slices_must_save_more_than_their_call_sites_expand() {
        let mut cache_formals = CacheFormals::default();
        cache_formals.reserve(1);
        let sign = Atom::var(cache_formals.var(0));
        let x = Atom::var(symbol!("monomial_basis_test::work_x"));
        let decompose = |body: Atom, components: i64| {
            let entries = (0..components)
                .map(|index| (Atom::num(index), body.clone()))
                .collect::<Vec<_>>();
            match compute_cached_monomial_decomp(
                &entries,
                1,
                &[FormalArgDomain::General],
                2,
                4096,
                &cache_formals,
            ) {
                CachedMonomialEntry::Ready(decomp) => decomp,
                _ => panic!("a linear body decomposes over two monomials"),
            }
        };
        let calls = ShadowCalls {
            unique: 4,
            sites: 36,
        };

        // A color-free vertex: evaluating its few operations four times is
        // cheaper than one more weighted term in each of 36 open contractions.
        let vertex = decompose(&sign * &x + 1, 36);
        assert_eq!(vertex.slices.len(), 2);
        assert!(!vertex.reduces_work(calls, 36));

        // A large body pays for the same expansion.
        let large = Atom::sum((1i64..=2000).map(|k| x.pow(k)).collect::<Vec<_>>());
        let large = decompose(&sign * &large + 1, 36);
        assert_eq!(large.slices.len(), 2);
        assert!(large.reduces_work(calls, 36));
        // Enough call sites outweigh even that body.
        assert!(!large.reduces_work(
            ShadowCalls {
                unique: 4,
                sites: 1 << 14,
            },
            36
        ));
    }

    #[test]
    fn max_monomials_bounds_expanded_terms_and_requires_call_reduction() {
        for (unique_calls, expected) in [
            (3, 1),
            (6, 3),
            (64, 32),
            (180, 90),
            (256, 64),
            (1024, 16),
            (16384, 1),
            (16385, 0),
        ] {
            assert_eq!(max_monomials(unique_calls), expected);
        }
        for unique_calls in MONOMIAL_BASIS_MIN_UNIQUE_CALLS..=(1 << 15) {
            let limit = max_monomials(unique_calls);
            assert!(limit * MONOMIAL_BASIS_MIN_CALL_REDUCTION <= unique_calls);
            assert!(unique_calls * limit <= MONOMIAL_BASIS_MAX_EXPANDED_TERMS);
        }
        assert!(CachedMonomialEntry::TooManyMonomials(17).covers(16));
        assert!(!CachedMonomialEntry::TooManyMonomials(17).covers(17));

        // 1024 calls allow at most 16 monomials (16 * 1024 = 16384); 17 monomials
        // exceed the expanded-term bound and must be rejected before factoring.
        let mut cache_formals = CacheFormals::default();
        cache_formals.reserve(1);
        let formal = Atom::var(cache_formals.var(0));
        let x = Atom::var(symbol!("monomial_basis_test::bound_x"));
        let poly = |terms: usize| {
            Atom::sum(
                (0..terms)
                    .map(|k| (&x + Atom::num(k as i64 + 1)) * formal.pow(Atom::num(k as i64)))
                    .collect::<Vec<_>>(),
            )
        };
        let limit = max_monomials(1024);
        assert_eq!(limit, 16);
        let ready = compute_cached_monomial_decomp(
            &[(Atom::num(0), poly(16))],
            1,
            &[FormalArgDomain::General],
            limit,
            4096,
            &cache_formals,
        );
        assert!(matches!(
            ready,
            CachedMonomialEntry::Ready(ref decomp) if decomp.slices.len() == 16
        ));
        let rejected = compute_cached_monomial_decomp(
            &[(Atom::num(0), poly(17))],
            1,
            &[FormalArgDomain::General],
            limit,
            4096,
            &cache_formals,
        );
        assert!(matches!(
            rejected,
            CachedMonomialEntry::TooManyMonomials(17)
        ));
        assert_eq!(group_max_monomials([64, 1024]), 15);
        assert_eq!(group_max_monomials([64, 64]), 32);
    }

    #[test]
    fn intermediate_overflow_is_cached_separately_and_recomputed_for_larger_budget() {
        // S_16(s) * S_16(t) - S_15(s) * S_16(t) reaches 17 * 17 = 289
        // intermediate monomials before cancellation leaves 17 final terms
        // (`s^16 * t^k` for k = 0..=16).
        let mut cache_formals = CacheFormals::default();
        cache_formals.reserve(2);
        let s = Atom::var(cache_formals.var(0));
        let t = Atom::var(cache_formals.var(1));
        let geometric = |var: &Atom, degree: usize| {
            Atom::sum(
                (0..=degree)
                    .map(|k| var.pow(Atom::num(k as i64)))
                    .collect::<Vec<_>>(),
            )
        };
        let body = geometric(&s, 16) * geometric(&t, 16) - geometric(&s, 15) * geometric(&t, 16);
        let domains = [FormalArgDomain::General, FormalArgDomain::General];

        // At 64 calls (`max_monomials = 32`), the intermediate limit is 256 < 289.
        let small = compute_cached_monomial_decomp(
            &[(Atom::num(0), body.clone())],
            2,
            &domains,
            max_monomials(64),
            4096,
            &cache_formals,
        );
        assert!(matches!(
            small,
            CachedMonomialEntry::TooManyIntermediateTerms(257)
        ));
        assert!(small.covers(max_monomials(128)));
        // At 180 calls (`max_monomials = 90`), the intermediate limit is 360 >= 289,
        // so the cached intermediate overflow must not block recomputation.
        assert!(!small.covers(max_monomials(180)));

        let large = compute_cached_monomial_decomp(
            &[(Atom::num(0), body)],
            2,
            &domains,
            max_monomials(180),
            4096,
            &cache_formals,
        );
        assert!(matches!(
            large,
            CachedMonomialEntry::Ready(ref decomp) if decomp.slices.len() == 17
        ));
    }
}
