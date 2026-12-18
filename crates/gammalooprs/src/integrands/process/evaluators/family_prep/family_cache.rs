//! Contracted family bodies shared across the evaluators of one graph.

#[cfg(test)]
use std::cell::RefCell;
use std::collections::hash_map::Entry;
use std::collections::{HashMap, HashSet};
use std::ops::Deref;
use std::sync::LazyLock;
use std::time::Instant;

use color_eyre::Result;
use eyre::ensure;
use rayon::iter::{IntoParallelRefIterator, ParallelIterator};
use spenso::iterators::IteratableTensor;
use spenso::network::ExecutionResult;
use spenso::structure::TensorStructure;
use spenso::structure::concrete_index::DualConciousExpandedIndex;
use spenso::structure::representation::RepName;
use spenso::structure::slot::IsAbstractSlot;
use symbolica::coefficient::CoefficientView;
use symbolica::evaluate::InliningPolicy;
use symbolica::prelude::*;
use tracing::info;

use crate::debug_tags;
use crate::integrands::process::param_builder::NumeratorDefinition;
use crate::numerator::symbolica_ext::NumeratorAtomExt;
use crate::processes::{
    ContractionMode, EvaluatorSettings, ExecutionMode, TensorNetworkContractionOrder,
};
use crate::utils::TENSORLIB;

use super::super::EvaluatorStack;
use super::super::compact_factors;
use super::super::subexpr_sharing::SharedComponentSubexpressions;
use super::FamilyPrepContext;
use super::catalog::FormalBinding;
use super::monomial_basis::{CachedMonomialEntry, FormalArgDomain};

// The reference switch and counters exist only in native unit-test binaries.
// Both modes execute this same lowering pipeline; the reference mode recomputes
// the existing pure scalar collection for every component.
#[cfg(test)]
thread_local! {
    pub(crate) static COMPONENT_COLLECTION_TEST_STATE: RefCell<Option<(bool, [usize; 3])>> =
        const { RefCell::new(None) };
}

/// Whether identical raw component bodies share one collection.
pub(super) fn collection_cache_enabled() -> bool {
    #[cfg(test)]
    return COMPONENT_COLLECTION_TEST_STATE
        .with(|state| state.borrow().as_ref().is_none_or(|(enabled, _)| *enabled));
    #[cfg(not(test))]
    true
}

/// Component collection counters of one preparation.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct CollectionStats {
    pub(super) requests: usize,
    pub(super) cache_hits: usize,
    pub(super) unique_inputs: usize,
}

impl CollectionStats {
    /// Count the component requests served by one family collection.
    pub(super) fn record(&mut self, collected: &CollectedEntries) {
        self.requests += collected.entries.len();
        self.cache_hits += collected.cache_hits;
        self.unique_inputs += collected.unique_inputs;
    }

    /// Publish the counters to an active unit-test collection probe.
    pub(super) fn record_for_tests(self) {
        #[cfg(test)]
        COMPONENT_COLLECTION_TEST_STATE.with(|state| {
            if let Some((_, counts)) = state.borrow_mut().as_mut() {
                *counts = [self.requests, self.cache_hits, self.unique_inputs];
            }
        });
    }
}

/// Identity of a lowered family shadow that other families of one evaluator
/// stack may rebind instead of lowering an equal body again.
#[derive(Clone, PartialEq, Eq, Hash)]
pub(super) struct CanonicalFamilyKey {
    pub(super) formal_count: usize,
    /// Body with formals replaced by positional cache variables.
    pub(super) rhs: Atom,
    pub(super) slots: Vec<Atom>,
    pub(super) domains: Vec<FormalArgDomain>,
    /// Inlined and opaque families lower to differently shaped shadows.
    pub(super) inlining: InliningPolicy,
}

#[derive(Clone, PartialEq, Eq, Hash)]
pub(super) struct PreparedFamilyCacheKey {
    formal_count: usize,
    canonical_rhs: Atom,
    canonical_slots: Vec<Atom>,
    do_algebra: bool,
    do_fn_map_replacements: bool,
    compact_factor_budget: usize,
    tensor_network_contraction_order: TensorNetworkContractionOrder,
    spenso_execution_mode: (ExecutionMode, ContractionMode),
}

impl PreparedFamilyCacheKey {
    pub(super) fn new(
        canonical: &CanonicalFamilyKey,
        settings: &EvaluatorSettings,
        compact_factor_budget: usize,
    ) -> Self {
        Self {
            formal_count: canonical.formal_count,
            canonical_rhs: canonical.rhs.clone(),
            canonical_slots: canonical.slots.clone(),
            do_algebra: settings.do_algebra,
            do_fn_map_replacements: settings.do_fn_map_replacements,
            compact_factor_budget,
            tensor_network_contraction_order: settings.tensor_network_contraction_order,
            spenso_execution_mode: settings.spenso_execution_mode,
        }
    }
}

/// Variance of a component axis, which fixes how its concrete index is written.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(super) enum AxisVariance {
    /// Base representation; the concrete index is a bare number.
    Up,
    /// Dual (lowered) representation; the concrete index is wrapped in
    /// `DualConciousIndex::Down`.
    Down,
}

/// One logical axis of a component index.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(super) struct ComponentAxis {
    pub(super) dimension: usize,
    pub(super) variance: AxisVariance,
}

impl ComponentAxis {
    /// Whether `index` is a concrete index of this axis. A dual axis expects
    /// its number wrapped in `down_symbol`.
    pub(super) fn admits(&self, index: AtomView<'_>, down_symbol: Symbol) -> bool {
        let value = match self.variance {
            AxisVariance::Up => index,
            AxisVariance::Down => {
                let AtomView::Fun(wrapper) = index else {
                    return false;
                };
                if wrapper.get_symbol() != down_symbol || wrapper.get_nargs() != 1 {
                    return false;
                }
                wrapper.get(0)
            }
        };
        matches!(value, AtomView::Num(number)
            if matches!(number.get_coeff_view(),
                CoefficientView::Natural(i, 1, 0, 1)
                    if usize::try_from(i).is_ok_and(|i| i < self.dimension)))
    }
}

/// Where the formals of a cached scalar alias are bound.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(super) enum AliasScope {
    /// An ordinary generated function taking its required formals.
    Family,
    /// A shared subexpression of oversized components. It is expanded in its
    /// caller, which binds its formals.
    Caller,
}

/// Scalar alias of a cached family body.
#[derive(Clone, Debug)]
pub(super) struct FamilyAlias {
    /// Collected body over positional cache variables and alias handles.
    pub(super) body: Atom,
    /// Sorted formal positions the body requires, including those of the
    /// aliases it references.
    pub(super) formal_positions: Vec<usize>,
    pub(super) scope: AliasScope,
}

impl FamilyAlias {
    /// Formal positions the generated alias function takes. A caller-scope
    /// alias binds its formals in its caller; the dependency pass adds them to
    /// that signature.
    pub(super) fn emitted_formal_positions(&self) -> &[usize] {
        match self.scope {
            AliasScope::Family => &self.formal_positions,
            AliasScope::Caller => &[],
        }
    }
}

/// Collected component bodies of one family and their collection counters.
#[derive(Clone, Debug)]
pub(super) struct CollectedEntries {
    /// `(logical_index, collected_body_with_cache_symbols)`, in raw entry order.
    pub(super) entries: Vec<(Atom, Atom)>,
    pub(super) unique_inputs: usize,
    pub(super) cache_hits: usize,
}

/// Contracted non-constant family body over positional cache variables.
#[derive(Clone)]
pub(super) struct TensorFamilyBody {
    pub(super) axes: Vec<ComponentAxis>,
    pub(super) logical_slots: Vec<Atom>,
    pub(super) aliases: Vec<FamilyAlias>,
    /// Sorted `(logical_index, raw_body_with_cache_symbols)`.
    pub(super) raw_entries: Vec<(Atom, Atom)>,
    /// Lazily collected `raw_entries`.
    pub(super) collected_entries: Option<CollectedEntries>,
    /// Lazily computed monomial decompositions keyed by `arg_domains`.
    pub(super) monomial_decomps: HashMap<Vec<FormalArgDomain>, CachedMonomialEntry>,
}

#[derive(Clone)]
pub(super) enum CachedFamilyBody {
    ScalarConst(Atom),
    Tensor(TensorFamilyBody),
}

/// Graph-scoped cache of contracted numerator families shared across multiple
/// cut/dual evaluators built for the same graph.
#[derive(Default)]
pub(crate) struct PreparedNumeratorFamilyCache {
    entries: HashMap<PreparedFamilyCacheKey, CachedFamilyBody>,
    hits: usize,
    misses: usize,
}

impl PreparedNumeratorFamilyCache {
    /// Number of family preparations served by an already contracted body.
    pub(crate) fn hits(&self) -> usize {
        self.hits
    }

    /// Number of family preparations that contracted a new body.
    pub(crate) fn misses(&self) -> usize {
        self.misses
    }

    /// Cached body of `key`, built by `build` on a miss.
    pub(super) fn get_or_try_insert_with(
        &mut self,
        key: PreparedFamilyCacheKey,
        build: impl FnOnce() -> Result<CachedFamilyBody>,
    ) -> Result<&mut CachedFamilyBody> {
        match self.entries.entry(key) {
            Entry::Occupied(entry) => {
                self.hits += 1;
                Ok(entry.into_mut())
            }
            Entry::Vacant(entry) => {
                self.misses += 1;
                Ok(entry.insert(build()?))
            }
        }
    }
}

/// Head of the positional alias handles of cached family bodies.
pub(super) fn cache_alias_symbol() -> Symbol {
    static CACHE_ALIAS_SYMBOL: LazyLock<Symbol> =
        LazyLock::new(|| symbol!("gammalooprs::numerator_cache_alias"; Scalar));
    *CACHE_ALIAS_SYMBOL
}

/// Compact factors of `body`, or `body` unchanged when it exceeds `budget`
/// bytes.
pub(super) fn collect_compact_factors_up_to(body: &Atom, budget: usize) -> Atom {
    if body.as_view().get_byte_size() > budget {
        body.clone()
    } else {
        body.collect_compact_factors()
    }
}

/// Collect the compact factors of every raw component body. When
/// `collection_cache_enabled`, identical bodies share one collection.
pub(super) fn compute_cached_collected_entries(
    raw_entries: &[(Atom, Atom)],
    collection_cache_enabled: bool,
    family_index: usize,
    compact_budget: usize,
) -> CollectedEntries {
    if !collection_cache_enabled {
        let mut entries = Vec::with_capacity(raw_entries.len());
        let mut seen = HashSet::new();
        for (index, raw) in raw_entries {
            let started = Instant::now();
            let input_bytes = raw.as_view().get_byte_size();
            let body = collect_compact_factors_up_to(raw, compact_budget);
            seen.insert(raw);
            debug_tags!(#generation, #profile, #compile, #summary;
                stage = "evaluator_component_factor_collection",
                family_index,
                input_bytes,
                output_bytes = body.as_view().get_byte_size(),
                cache_hit = false,
                unique_inputs = seen.len(),
                elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
                "Collected completed numerator component factors"
            );
            entries.push((index.clone(), body));
        }
        return CollectedEntries {
            entries,
            unique_inputs: seen.len(),
            cache_hits: 0,
        };
    }

    let mut unique_map = HashMap::<AtomView<'_>, usize>::new();
    let mut unique_raw = Vec::new();
    let mut mapping = Vec::with_capacity(raw_entries.len());
    let mut cache_hits = 0usize;
    for (_, raw) in raw_entries {
        if let Some(&uid) = unique_map.get(&raw.as_view()) {
            cache_hits += 1;
            mapping.push((uid, true));
        } else {
            let uid = unique_raw.len();
            unique_map.insert(raw.as_view(), uid);
            unique_raw.push(raw);
            mapping.push((uid, false));
        }
    }
    let unique_count = unique_raw.len();
    let collect_timed = |raw: &&Atom| -> (Atom, usize, f64) {
        let started = Instant::now();
        let input_bytes = raw.as_view().get_byte_size();
        let body = collect_compact_factors_up_to(raw, compact_budget);
        (body, input_bytes, started.elapsed().as_secs_f64() * 1000.0)
    };
    let unique_collected: Vec<(Atom, usize, f64)> = if unique_count > 1 {
        unique_raw.par_iter().map(collect_timed).collect()
    } else {
        unique_raw.iter().map(collect_timed).collect()
    };
    let mut entries = Vec::with_capacity(raw_entries.len());
    for ((index, _), (uid, hit)) in raw_entries.iter().zip(mapping) {
        let (body, input_bytes, elapsed_ms) = &unique_collected[uid];
        debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_component_factor_collection",
            family_index,
            input_bytes = *input_bytes,
            output_bytes = body.as_view().get_byte_size(),
            cache_hit = hit,
            unique_inputs = unique_count,
            elapsed_ms = if hit { 0.0 } else { *elapsed_ms },
            "Collected completed numerator component factors"
        );
        entries.push((index.clone(), body.clone()));
    }
    CollectedEntries {
        entries,
        unique_inputs: unique_count,
        cache_hits,
    }
}

/// Share repeated subexpressions of oversized component `bodies` through
/// caller-scope alias handles.
fn share_oversized_components(
    bodies: &[AtomView<'_>],
    ctx: &FamilyPrepContext<'_>,
    family_index: usize,
) -> SharedComponentSubexpressions {
    let sharing_started = Instant::now();
    let shared =
        SharedComponentSubexpressions::new(bodies, &ctx.parameter_keys, ctx.symbols.shared);
    // Release builds keep info events: this rare path explains the shape of an
    // oversized numerator family.
    info!(
        stage = "evaluator_component_subexpressions_shared",
        family_index,
        input_bytes = bodies
            .iter()
            .map(|body| body.get_byte_size())
            .sum::<usize>(),
        max_input_bytes = bodies
            .iter()
            .map(|body| body.get_byte_size())
            .max()
            .unwrap_or(0),
        output_bytes = shared
            .bodies
            .iter()
            .chain(shared.definitions.iter().map(|(_, body)| body))
            .map(|body| body.as_view().get_byte_size())
            .sum::<usize>(),
        definitions = shared.definitions.len(),
        elapsed_ms = sharing_started.elapsed().as_secs_f64() * 1000.0,
        "Shared repeated subexpressions of oversized numerator components"
    );
    shared
}

/// Close the formal arguments of every alias transitively over the aliases it
/// references.
fn close_alias_arguments(arguments: &mut [HashSet<usize>], dependencies: &[HashSet<usize>]) {
    for _ in 0..arguments.len() {
        let mut changed = false;
        for index in 0..arguments.len() {
            let missing = dependencies[index]
                .iter()
                .flat_map(|&dependency| &arguments[dependency])
                .copied()
                .filter(|position| !arguments[index].contains(position))
                .collect::<Vec<_>>();
            changed |= !missing.is_empty();
            arguments[index].extend(missing);
        }
        if !changed {
            break;
        }
    }
}

/// Contract one family body and store its components over positional cache
/// variables. `base_captured` lists formals that every component keeps.
pub(super) fn build_family_body(
    definition: &NumeratorDefinition,
    family_index: usize,
    ctx: &FamilyPrepContext<'_>,
    base_captured: &HashSet<usize>,
    formals: &FormalBinding,
    cache_vars: &[Symbol],
) -> Result<CachedFamilyBody> {
    let settings = ctx.settings;
    let compact_budget = ctx.compact_budget;
    let alias_sym = cache_alias_symbol();
    let mut built_body: Option<CachedFamilyBody> = None;
    EvaluatorStack::preprocess_tensor(
        &definition.rhs,
        family_index,
        settings,
        None,
        |net, scalar_aliases, _term_index, layout| {
            let tensor = match net.result_tensor(TENSORLIB.read().unwrap().deref())? {
                ExecutionResult::One => {
                    ensure!(
                        layout.order() == 0,
                        "tensor identity lost its declared ports"
                    );
                    built_body = Some(CachedFamilyBody::ScalarConst(Atom::num(1)));
                    return Ok(Atom::num(1).into());
                }
                ExecutionResult::Zero => {
                    ensure!(layout.order() == 0, "tensor zero lost its declared ports");
                    built_body = Some(CachedFamilyBody::ScalarConst(Atom::Zero));
                    return Ok(Atom::Zero.into());
                }
                ExecutionResult::Val(tensor) => tensor.into_owned(),
            };
            let representations = tensor.external_reps_iter().collect::<Vec<_>>();
            let axes = layout
                .canonical_to_logical(&representations)
                .into_iter()
                .map(|rep| {
                    let variance = if rep.rep.is_base() {
                        AxisVariance::Up
                    } else {
                        AxisVariance::Down
                    };
                    Ok(ComponentAxis {
                        dimension: usize::try_from(rep.dim)?,
                        variance,
                    })
                })
                .collect::<Result<Vec<_>>>()?;
            let (_, mut aliases) = net
                .aliased_atom(scalar_aliases, Atom::Zero)
                .into_inner_with_aliases();
            let populated_components = tensor
                .iter_flat()
                .filter(|(_, body)| !body.is_zero())
                .collect::<Vec<_>>();
            // Contraction of nested factorized sums can copy one shared
            // intermediate into a component many times. Store oversized
            // families as DAGs; their definitions are caller-scope aliases,
            // so the component evaluator expands each one once. Pattern
            // replacement cannot substitute those lexically open bodies.
            let shared_components = (!settings.do_fn_map_replacements
                && populated_components
                    .iter()
                    .any(|(_, body)| body.get_byte_size() > compact_budget))
            .then(|| {
                let bodies = populated_components
                    .iter()
                    .map(|(_, body)| *body)
                    .collect::<Vec<_>>();
                share_oversized_components(&bodies, ctx, family_index)
            });
            let shared_handles = shared_components
                .iter()
                .flat_map(|shared| &shared.definitions)
                .map(|(handle, _)| handle.clone())
                .collect::<HashSet<_>>();
            if let Some(shared) = &shared_components {
                aliases.extend(shared.definitions.iter().cloned());
            }
            let mut handles = aliases.keys().cloned().collect::<Vec<_>>();
            handles.sort();
            let handle_positions = handles
                .iter()
                .cloned()
                .enumerate()
                .map(|(index, handle)| (handle, index))
                .collect::<HashMap<_, _>>();
            let max_handle_bytes = handle_positions
                .keys()
                .map(|handle| handle.as_view().get_data().len())
                .max()
                .unwrap_or(0);
            let dependencies = |body: &Atom| {
                let mut arguments = base_captured.clone();
                let mut referenced_aliases = HashSet::new();
                body.visitor(&mut |view| {
                    if let Some(index) = formals.position(view) {
                        arguments.insert(index);
                        false
                    } else if view.get_data().len() <= max_handle_bytes
                        && let Some(index) = handle_positions.get(view.get_data())
                    {
                        referenced_aliases.insert(*index);
                        false
                    } else {
                        true
                    }
                });
                (arguments, referenced_aliases)
            };
            let (mut alias_arguments, alias_dependencies): (Vec<_>, Vec<_>) = handles
                .iter()
                .map(|handle| dependencies(&aliases[handle]))
                .unzip();
            close_alias_arguments(&mut alias_arguments, &alias_dependencies);
            let canonicalize = |atom: &Atom| -> Atom {
                if formals.is_empty() && handle_positions.is_empty() {
                    return atom.clone();
                }
                atom.replace_map(|view, _, out| {
                    if let Some(pos) = formals.position(view) {
                        **out = Atom::var(cache_vars[pos]);
                    } else if view.get_data().len() <= max_handle_bytes
                        && let Some(&idx) = handle_positions.get(view.get_data())
                    {
                        **out = function!(alias_sym, idx);
                    }
                })
            };
            let cached_aliases = handles
                .iter()
                .enumerate()
                .map(|(idx, handle)| {
                    let raw = &aliases[handle];
                    let mut formal_positions =
                        alias_arguments[idx].iter().copied().collect::<Vec<_>>();
                    formal_positions.sort_unstable();
                    let body = if raw == handle {
                        function!(alias_sym, idx)
                    } else {
                        canonicalize(&compact_factors::collect_compact_factors_within_budget(
                            raw.as_view(),
                        ))
                    };
                    let scope = if shared_handles.contains(handle) {
                        AliasScope::Caller
                    } else {
                        AliasScope::Family
                    };
                    FamilyAlias {
                        body,
                        formal_positions,
                        scope,
                    }
                })
                .collect::<Vec<_>>();
            let mut raw_entries = Vec::with_capacity(populated_components.len());
            for (position, (flat_index, body)) in populated_components.iter().enumerate() {
                let body = match &shared_components {
                    Some(shared) => shared.bodies[position].as_view(),
                    None => *body,
                };
                let logical_index: DualConciousExpandedIndex = layout
                    .canonical_to_logical(&tensor.co_expanded_index(*flat_index)?)
                    .into();
                raw_entries.push((Atom::from(logical_index), canonicalize(&body.to_owned())));
            }
            raw_entries.sort_unstable_by(|(left, _), (right, _)| left.cmp(right));
            let logical_slots = if axes.is_empty() {
                Vec::new()
            } else {
                layout
                    .canonical_to_logical(&tensor.external_structure())
                    .into_iter()
                    .map(|slot| formals.normalize(&slot.to_atom(), cache_vars))
                    .collect::<Vec<_>>()
            };
            built_body = Some(CachedFamilyBody::Tensor(TensorFamilyBody {
                axes,
                logical_slots,
                aliases: cached_aliases,
                raw_entries,
                collected_entries: None,
                monomial_decomps: HashMap::new(),
            }));
            Ok(Atom::Zero.into())
        },
    )?;
    Ok(built_body.expect("preprocess_tensor must populate family body"))
}
