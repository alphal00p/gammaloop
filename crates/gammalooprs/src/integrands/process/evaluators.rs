use bincode_trait_derive::{Decode, Encode};
use color_eyre::{Result, Section};
use eyre::{Context, eyre};
use idenso::{
    CookMode, CookSettings, IndexTooling,
    color::{ColorSimplifier, ColorSimplifySettings},
    dirac::GammaSimplifySettings,
    representations::{ColorAdjoint, ColorFundamental, ColorSextet},
    tensor::{AlgebraContraction, AlgebraSettings, ContractSettings, SymbolicTensor},
};
use linnet::half_edge::{
    involution::{EdgeVec, Orientation},
    subgraph::{SubSetIter, SubSetLike, subset::SubSet},
    typed_vec::IndexLike,
};
use rayon::prelude::*;
use smallvec::SmallVec;
use spenso::network::tags::scalar_store_alias;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::{OrderedStructure, ScalarStructure};

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use spenso::{
    algebra::{
        algebraic_traits::RefOne,
        complex::{Complex, symbolica_traits::CompiledComplexEvaluatorSpenso},
    },
    iterators::IteratableTensor,
    network::{
        DEFAULT_EXACT_JOIN_LIMIT, ExecutionResult, MinIntermediateCost, MinResultRank,
        MinResultRankWith, PAIR_SCORE_ATOM_AWARE, PAIR_SCORE_ENTRY_AWARE,
        PAIR_SCORE_RESULT_RANK_ONLY, ScalarAliases, Sequential, SequentialExtract, SequentialRef,
        SmallestDegree,
        parsing::{
            AtomStructureExt, ParseSettings, SchoonschipExpansionMode, ShadowedStructure,
            ShorthandParsing, StrictTensorFilter,
        },
        store::TensorScalarStoreMapping,
        tags::SPENSO_TAG,
    },
    shadowing::{
        ANTISYM, CYCLIC, Collectable, SYM, TensorCollectFilter,
        symbolica_utils::{LogPrint, SpensoPrintSettings},
    },
    structure::{
        CanonicalLayout, Canonicalized, IndexedStructure, TensorStructure,
        abstract_index::AIND_SYMBOLS,
        concrete_index::{DualConciousExpandedIndex, DualConciousIndex, FlatIndex},
        representation::{LibraryRep, Lorentz, Minkowski, RepName, Representation},
        slot::{IsAbstractSlot, Slot},
    },
    tensors::{
        data::{DataTensor, SparseTensor, StorageTensor},
        parametric::ParamTensor,
    },
};
use std::borrow::Cow;
#[cfg(test)]
use std::cell::Cell;
use std::cmp::Reverse;
use std::fs;
use std::fs::File;
use std::hash::BuildHasher;
use std::io::{BufWriter, IntoInnerError, Seek, Write};
use std::iter;
use std::mem;
use std::ops::Neg;
use std::path::{Path, PathBuf};
use std::time::Instant;
use std::{
    collections::{BTreeMap, BTreeSet, HashMap, HashSet},
    ops::Deref,
    sync::{
        Arc,
        atomic::{AtomicUsize, Ordering},
    },
};
use symbolica::atom::representation::FunView;
use symbolica::coefficient::CoefficientView;
use symbolica::evaluate::Slot::{Const, Out, Param, Temp};
use symbolica::evaluate::{
    ComplexEvaluatorSettings, ExportedCode, ExportedInstructions, InlineASM, InliningPolicy,
    Instruction, JITCompiledEvaluator,
};
use symbolica::get_symbol;
use symbolica::{
    domains::{dual::HyperDual, float::Complex as SymComplex, rational::Fraction},
    prelude::*,
};
use tracing::{debug, info, instrument};
use typed_index_collections::TiSlice;

use self::axis_program::{AxisProgram, CPP_PRELUDE, ExportError, InputPhase};
use self::lane_batch::{BATCH_SUFFIX, BatchKernel, LANES, MIN_INSTRUCTIONS};
use crate::{
    GammaLoopContext,
    cff::expression::OrientationID,
    cff::orientations::GraphOrientation,
    graph::Graph,
    integrands::{
        evaluation::EvaluationMetaData,
        process::param_builder::{FnMapEntry, LUParams, NumeratorDefinition},
    },
    momentum::{Helicity, sample::MomentumSample},
    numerator::{ParsingNet, aind::Aind, symbolica_ext::NumeratorAtomExt},
    processes::{
        ContractionMode, EvaluatorBuildTimings, EvaluatorSettings, ExecutionMode,
        NumeratorFamilySplit, TensorNetworkContractionOrder,
    },
    settings::{
        RuntimeSettings,
        global::{CompilationOptionsSnapshot, FrozenCompilationMode, RepresentationMode},
    },
    utils::{
        ArbPrec, F, FUN_LIB, FloatLike, GS, Length, RuntimeCache, SamplingFloat, TENSORLIB, W_,
        f128,
        hyperdual_utils::{DualOrNot, new_from_values},
    },
};

type ParsingTensorMap<'a> = dyn Fn(ParamTensor<ShadowedStructure<Aind>>) -> Result<ParamTensor<ShadowedStructure<Aind>>>
    + 'a;

use super::{
    ParamBuilder,
    param_builder::{ThresholdParams, UpdateAndGetParams},
};

const NETWORK_SCALAR_ALIAS_MIN_BYTES: usize = 4096;
/// Smallest intermediate contraction result whose components of at least
/// [`NETWORK_SCALAR_ALIAS_MIN_BYTES`] are stored once as scalar aliases.
/// Smaller tensors, including those of most numerators, stay unchanged.
const COMPONENT_ALIAS_MIN_TENSOR_BYTES: usize = 64 * 1024;
/// Compact factor collection repeatedly traverses and rebuilds its entire input.
/// Larger bodies keep their exact contracted form instead.
const COMPACT_FACTOR_COLLECTION_MAX_BYTES: usize = 4 << 20;
/// Smallest repeated subtree retained as a shared numerator-component alias.
const SHARED_COMPONENT_SUBEXPRESSION_MIN_BYTES: usize = 256;
static NETWORK_SCALAR_ALIAS_SCOPE: AtomicUsize = AtomicUsize::new(0);

/// Maximum dense open-slot component count (e.g. `coad(8)^2 * mink(4)^2 = 1024`,
/// `cof(3)^2 * coad(8) * bis(4)^2 * mink(4) = 4608`) for keeping distinct
/// non-trivial open-index numerator families unfused before componentization.
const MAX_OPEN_FAMILY_INTERFACE_COMPONENTS: usize = 4608;
/// Minimum body size in bytes for keeping distinct multi-family contractions
/// separate instead of eagerly fusing them into a single joint body.
const OPEN_FAMILY_KEEP_SEPARATE_MIN_BYTES: usize = 512;
/// Minimum distinct call-site argument tuples before attempting exact
/// monomial-basis decomposition of a polynomial numerator family.
const MONOMIAL_BASIS_MIN_UNIQUE_CALLS: usize = 3;
/// Maximum monomials per distinct call in an exact monomial-basis decomposition.
/// Each call weights every basis element by a product of its arguments, which is
/// much cheaper than evaluating another copy of the family body, so a basis may
/// have more elements than the family has calls.
const MONOMIAL_BASIS_MAX_TERMS_PER_CALL: usize = 8;
/// Maximum single collected component body size in bytes considered for
/// exact monomial-basis decomposition of an open-index tensor family.
const MONOMIAL_BASIS_MAX_COMPONENT_BYTES: usize = 64 * 1024;
/// Maximum raw body size in bytes considered for exact monomial-basis
/// decomposition of a scalar (0-open-port) numerator family such as a global
/// 2-loop numerator with 3-gluon vertices.
const MONOMIAL_BASIS_MAX_SCALAR_BYTES: usize = 4 * 1024 * 1024;
/// Maximum number of distinct color basis structures pulled out of a single
/// open-index numerator family before keeping color inside the family.
const MAX_COLOR_FACTOR_TERMS: usize = 8;
/// Maximum open-interface component count targeted when splitting a large
/// disconnected or Lorentz-bridged open-index numerator family.
const MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS: usize = 64;

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
enum FormalArgDomain {
    Const(Atom),
    UnitSign,
    TernarySign,
    General,
}

/// Identity of a lowered family shadow that other families of one evaluator
/// stack may rebind instead of lowering an equal body again.
#[derive(Clone, PartialEq, Eq, Hash)]
struct CanonicalFamilyKey {
    formal_count: usize,
    /// Body with formals replaced by positional cache variables.
    rhs: Atom,
    slots: Vec<Atom>,
    domains: Vec<FormalArgDomain>,
    /// Inlined and opaque families lower to differently shaped shadows.
    inlining: InliningPolicy,
}

#[derive(Clone, PartialEq, Eq, Hash)]
struct PreparedFamilyCacheKey {
    formal_count: usize,
    canonical_rhs: Atom,
    canonical_slots: Vec<Atom>,
    do_algebra: bool,
    do_fn_map_replacements: bool,
    compact_factor_budget: usize,
    tensor_network_contraction_order: TensorNetworkContractionOrder,
    spenso_execution_mode: (ExecutionMode, ContractionMode),
}

#[derive(Clone)]
struct CachedMonomialSlice {
    monomial: Atom,
    /// Sorted `(logical_index, collected_coeff)` with canonical formal vars.
    comp_coeffs: Vec<(Atom, Atom)>,
}

#[derive(Clone)]
struct CachedMonomialDecomp {
    raw_unique_bytes: usize,
    total_coeff_bytes: usize,
    slices: Vec<CachedMonomialSlice>,
}

#[derive(Clone)]
enum CachedMonomialEntry {
    NotPolynomial,
    /// The body exceeds the decomposition budget, or would after substituting
    /// its formal-dependent scalar aliases.
    OverBudget,
    TooManyMonomials(usize),
    Ready(CachedMonomialDecomp),
    /// A decomposition which costs more than the calls it would replace, for
    /// the usage which computed it. Only its footprint stays in the cache.
    Rejected(MonomialFootprint),
}

/// The size of a monomial decomposition, which decides whether a usage takes it.
#[derive(Clone, Copy)]
struct MonomialFootprint {
    monomials: usize,
    raw_unique_bytes: usize,
    total_coeff_bytes: usize,
}

impl MonomialFootprint {
    /// Whether the decomposition costs no more than the bodies of the calls
    /// of `usage` which it replaces.
    fn suits(self, usage: &FamilyUse) -> bool {
        self.monomials <= usage.max_monomials()
            && self.total_coeff_bytes <= self.raw_unique_bytes.saturating_mul(usage.unique_calls)
    }
}

impl CachedMonomialDecomp {
    fn footprint(&self) -> MonomialFootprint {
        MonomialFootprint {
            monomials: self.slices.len(),
            raw_unique_bytes: self.raw_unique_bytes,
            total_coeff_bytes: self.total_coeff_bytes,
        }
    }
}

type CollectedEntriesCache = (Vec<(Atom, Atom)>, usize, usize);

#[derive(Clone)]
enum CachedFamilyBody {
    ScalarConst(Atom),
    Tensor {
        dimensions: Vec<(usize, bool)>,
        logical_slots: Vec<Atom>,
        /// `(collected_body_with_cache_symbols, required_formal_positions, is_shared_caller_alias)`.
        aliases: Vec<(Atom, Vec<usize>, bool)>,
        /// Sorted `(logical_index, raw_body_with_cache_symbols)`.
        raw_entries: Vec<(Atom, Atom)>,
        /// Lazily computed `(logical_index, collected_body_with_cache_symbols)` + `(unique_inputs, cache_hits)`.
        collected_entries: Option<CollectedEntriesCache>,
        /// Lazily computed monomial decompositions keyed by `arg_domains`.
        monomial_decomps: HashMap<Vec<FormalArgDomain>, CachedMonomialEntry>,
    },
}

/// How the calls of one evaluator stack use a contracted family body.
struct FamilyUse {
    family_index: usize,
    formal_count: usize,
    arg_domains: Vec<FormalArgDomain>,
    /// Number of distinct argument tuples.
    unique_calls: usize,
    /// Whether ambient parameter functions refer to formals of the family.
    captures_formals: bool,
    compact_budget: usize,
    collection_cache_enabled: bool,
}

impl FamilyUse {
    fn allows_monomial_basis(&self) -> bool {
        !self.captures_formals
            && self.formal_count > 0
            && self.unique_calls >= MONOMIAL_BASIS_MIN_UNIQUE_CALLS
    }

    fn max_monomials(&self) -> usize {
        self.unique_calls
            .saturating_mul(MONOMIAL_BASIS_MAX_TERMS_PER_CALL)
    }
}

impl CachedFamilyBody {
    /// The monomial basis of this body, if it is computed and costs no more
    /// than the bodies of the calls it replaces.
    fn accepted_monomial_basis(&self, usage: &FamilyUse) -> Option<&CachedMonomialDecomp> {
        let Self::Tensor {
            monomial_decomps, ..
        } = self
        else {
            return None;
        };
        if !usage.allows_monomial_basis() {
            return None;
        }
        match monomial_decomps.get(&usage.arg_domains)? {
            CachedMonomialEntry::Ready(decomp) if decomp.footprint().suits(usage) => Some(decomp),
            _ => None,
        }
    }

    /// Compute the form in which `usage` lowers this body: an accepted monomial
    /// basis, or else the components with collected factors. Both are cached,
    /// so repeated calls are cheap.
    fn reduce(&mut self, usage: &FamilyUse) {
        let Self::Tensor {
            dimensions,
            aliases,
            raw_entries,
            monomial_decomps,
            ..
        } = self
        else {
            return;
        };
        if usage.allows_monomial_basis() && !raw_entries.is_empty() {
            let budget = if dimensions.is_empty() {
                MONOMIAL_BASIS_MAX_SCALAR_BYTES
            } else {
                MONOMIAL_BASIS_MAX_COMPONENT_BYTES.saturating_mul(2)
            };
            let current = match monomial_decomps.get(&usage.arg_domains) {
                None => false,
                Some(CachedMonomialEntry::TooManyMonomials(n)) => *n > usage.max_monomials(),
                // A usage which takes the decomposition computes it again.
                Some(CachedMonomialEntry::Rejected(footprint)) => !footprint.suits(usage),
                Some(_) => true,
            };
            if !current {
                let outcome = match inline_formal_dependent_aliases(raw_entries, aliases, budget) {
                    Some(entries) => compute_cached_monomial_decomp(&entries, usage),
                    None => CachedMonomialEntry::OverBudget,
                };
                // A rejected decomposition can be as large as the body itself.
                let outcome = match outcome {
                    CachedMonomialEntry::Ready(decomp) if !decomp.footprint().suits(usage) => {
                        CachedMonomialEntry::Rejected(decomp.footprint())
                    }
                    outcome => outcome,
                };
                monomial_decomps.insert(usage.arg_domains.clone(), outcome);
            }
            if self.accepted_monomial_basis(usage).is_some() {
                return;
            }
        }
        if let Self::Tensor {
            raw_entries,
            collected_entries: collected_entries @ None,
            ..
        } = self
        {
            *collected_entries = Some(compute_cached_collected_entries(
                raw_entries,
                usage.collection_cache_enabled,
                usage.family_index,
                usage.compact_budget,
            ));
        }
    }
}

/// A referenced numerator family between the construction of its contracted
/// body and the emission of its definitions.
struct PreparedFamily<'a> {
    definition: &'a NumeratorDefinition,
    usage: FamilyUse,
    inlining: InliningPolicy,
    formal_args: Vec<Atom>,
    formal_positions: HashMap<Atom, usize>,
    max_formal_bytes: usize,
    captured_arguments: HashSet<usize>,
    canonical_key: Option<CanonicalFamilyKey>,
    body: PreparedFamilyBody,
}

enum PreparedFamilyBody {
    /// Stored in the [`PreparedNumeratorFamilyCache`].
    Cached(Box<PreparedFamilyCacheKey>),
    Uncached(Box<CachedFamilyBody>),
    /// An earlier family with an equal canonical key already lowers this body.
    Duplicate,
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

    /// Reduce the cached bodies of `families` in parallel.
    fn reduce(&mut self, families: &[PreparedFamily<'_>]) {
        let mut usages = BTreeMap::<usize, Vec<&FamilyUse>>::new();
        let mut first_use = HashMap::<&PreparedFamilyCacheKey, usize>::new();
        for (index, family) in families.iter().enumerate() {
            if let PreparedFamilyBody::Cached(key) = &family.body {
                let first = *first_use.entry(key).or_insert(index);
                usages.entry(first).or_default().push(&family.usage);
            }
        }
        let mut bodies = first_use
            .into_iter()
            .map(|(key, first)| {
                let (key, body) = self
                    .entries
                    .remove_entry(key)
                    .expect("a prepared family has a cached body");
                (key, body, &usages[&first])
            })
            .collect::<Vec<_>>();
        bodies.par_iter_mut().for_each(|(_, body, usages)| {
            for usage in usages.iter() {
                body.reduce(usage);
            }
        });
        self.entries
            .extend(bodies.into_iter().map(|(key, body, _)| (key, body)));
    }

    /// Number of family preparations that contracted a new body.
    pub(crate) fn misses(&self) -> usize {
        self.misses
    }
}

fn cache_formal_var(position: usize) -> Symbol {
    static CACHE_FORMAL_VARS: std::sync::Mutex<Vec<Symbol>> = std::sync::Mutex::new(Vec::new());
    let mut vars = CACHE_FORMAL_VARS.lock().unwrap();
    while vars.len() <= position {
        let index = vars.len();
        let name = format!("gammalooprs::numerator_cache_formal_{index}");
        vars.push(symbol!(&name; Scalar));
    }
    vars[position]
}

/// Replace the formals of a family by positional cache variables.
fn formals_to_cache_vars(
    atom: &Atom,
    formal_positions: &HashMap<Atom, usize>,
    max_formal_bytes: usize,
) -> Atom {
    if formal_positions.is_empty() {
        return atom.clone();
    }
    atom.replace_map(|view, _, out| {
        if view.get_data().len() <= max_formal_bytes
            && let Some(&position) = formal_positions.get(view.get_data())
        {
            **out = Atom::var(cache_formal_var(position));
        }
    })
}

fn cache_alias_symbol() -> Symbol {
    static CACHE_ALIAS_SYMBOL: std::sync::LazyLock<Symbol> =
        std::sync::LazyLock::new(|| symbol!("gammalooprs::numerator_cache_alias"; Scalar));
    *CACHE_ALIAS_SYMBOL
}

fn compute_cached_collected_entries(
    raw_entries: &[(Atom, Atom)],
    collection_cache_enabled: bool,
    family_index: usize,
    compact_budget: usize,
) -> (Vec<(Atom, Atom)>, usize, usize) {
    let collect_within = |raw: &Atom| -> Atom {
        if raw.as_view().get_byte_size() > compact_budget {
            raw.clone()
        } else {
            raw.collect_compact_factors()
        }
    };
    if !collection_cache_enabled {
        let mut collected = Vec::with_capacity(raw_entries.len());
        let mut seen = HashSet::new();
        for (index, raw) in raw_entries {
            let started = Instant::now();
            let input_bytes = raw.as_view().get_byte_size();
            let body = collect_within(raw);
            seen.insert(raw);
            crate::debug_tags!(#generation, #profile, #compile, #summary;
                stage = "evaluator_component_factor_collection",
                family_index,
                input_bytes,
                output_bytes = body.as_view().get_byte_size(),
                cache_hit = false,
                unique_inputs = seen.len(),
                elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
                "Collected completed numerator component factors"
            );
            collected.push((index.clone(), body));
        }
        return (collected, seen.len(), 0);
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
    let unique_collected: Vec<(Atom, usize, f64)> = if unique_count > 1 {
        unique_raw
            .par_iter()
            .map(|raw| {
                let started = Instant::now();
                let input_bytes = raw.as_view().get_byte_size();
                let body = collect_within(raw);
                (body, input_bytes, started.elapsed().as_secs_f64() * 1000.0)
            })
            .collect()
    } else {
        unique_raw
            .iter()
            .map(|raw| {
                let started = Instant::now();
                let input_bytes = raw.as_view().get_byte_size();
                let body = collect_within(raw);
                (body, input_bytes, started.elapsed().as_secs_f64() * 1000.0)
            })
            .collect()
    };
    let mut collected_entries = Vec::with_capacity(raw_entries.len());
    for ((index, _), (uid, hit)) in raw_entries.iter().zip(mapping) {
        let (body, input_bytes, elapsed_ms) = &unique_collected[uid];
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_component_factor_collection",
            family_index,
            input_bytes = *input_bytes,
            output_bytes = body.as_view().get_byte_size(),
            cache_hit = hit,
            unique_inputs = unique_count,
            elapsed_ms = if hit { 0.0 } else { *elapsed_ms },
            "Collected completed numerator component factors"
        );
        collected_entries.push((index.clone(), body.clone()));
    }
    (collected_entries, unique_count, cache_hits)
}

#[derive(Debug)]
enum MonomialCollectError {
    NotPolynomial,
    TooManyTerms(usize),
}

fn reduce_domain_exponent(exp: u32, domain: &FormalArgDomain) -> u32 {
    if exp == 0 {
        return 0;
    }
    match domain {
        FormalArgDomain::UnitSign => exp % 2,
        FormalArgDomain::TernarySign => {
            if exp % 2 == 1 {
                1
            } else {
                2
            }
        }
        FormalArgDomain::Const(_) => 0,
        FormalArgDomain::General => exp,
    }
}

fn collect_monomials_with_domains(
    atom: AtomView<'_>,
    active_syms: &[Symbol],
    active_sym_pos: &HashMap<Symbol, usize>,
    active_domains: &[FormalArgDomain],
    max_terms: usize,
) -> std::result::Result<std::collections::BTreeMap<Vec<u32>, Atom>, MonomialCollectError> {
    type PolyMap = std::collections::BTreeMap<Vec<u32>, Vec<Atom>>;

    fn has_active(view: AtomView<'_>, active_sym_pos: &HashMap<Symbol, usize>) -> bool {
        let mut found = false;
        view.visitor(&mut |part| {
            if let AtomView::Var(v) = part
                && active_sym_pos.contains_key(&v.get_symbol())
            {
                found = true;
                return false;
            }
            !found
        });
        found
    }

    fn collapse(map: PolyMap) -> std::collections::BTreeMap<Vec<u32>, Atom> {
        let mut out = std::collections::BTreeMap::new();
        for (exp, terms) in map {
            let sum = Atom::add_many(terms);
            if !sum.is_zero() {
                out.insert(exp, sum);
            }
        }
        out
    }

    fn mul_maps(
        lhs: &std::collections::BTreeMap<Vec<u32>, Atom>,
        rhs: &std::collections::BTreeMap<Vec<u32>, Atom>,
        active_domains: &[FormalArgDomain],
        max_terms: usize,
    ) -> std::result::Result<std::collections::BTreeMap<Vec<u32>, Atom>, MonomialCollectError> {
        let mut acc: PolyMap = std::collections::BTreeMap::new();
        for (el, cl) in lhs {
            for (er, cr) in rhs {
                let mut e = Vec::with_capacity(el.len());
                let mut total_deg = 0u32;
                for ((&a, &b), dom) in el.iter().zip(er).zip(active_domains) {
                    let sum = a
                        .checked_add(b)
                        .ok_or(MonomialCollectError::NotPolynomial)?;
                    let red = reduce_domain_exponent(sum, dom);
                    total_deg = total_deg
                        .checked_add(red)
                        .ok_or(MonomialCollectError::NotPolynomial)?;
                    if total_deg > 64 {
                        return Err(MonomialCollectError::NotPolynomial);
                    }
                    e.push(red);
                }
                acc.entry(e).or_default().push(cl * cr);
                if acc.len() > max_terms {
                    return Err(MonomialCollectError::TooManyTerms(acc.len()));
                }
            }
        }
        Ok(collapse(acc))
    }

    fn walk(
        view: AtomView<'_>,
        active_syms: &[Symbol],
        active_sym_pos: &HashMap<Symbol, usize>,
        active_domains: &[FormalArgDomain],
        max_terms: usize,
    ) -> std::result::Result<std::collections::BTreeMap<Vec<u32>, Atom>, MonomialCollectError> {
        if let AtomView::Var(v) = view
            && let Some(&pos) = active_sym_pos.get(&v.get_symbol())
        {
            let mut e = vec![0u32; active_syms.len()];
            e[pos] = reduce_domain_exponent(1, &active_domains[pos]);
            let mut out = std::collections::BTreeMap::new();
            out.insert(e, Atom::num(1));
            return Ok(out);
        }
        if !has_active(view, active_sym_pos) {
            let mut out = std::collections::BTreeMap::new();
            let owned = view.to_owned();
            if !owned.is_zero() {
                out.insert(vec![0u32; active_syms.len()], owned);
            }
            return Ok(out);
        }
        match view {
            AtomView::Add(sum) => {
                let mut acc: PolyMap = std::collections::BTreeMap::new();
                for term in sum {
                    let sub = walk(term, active_syms, active_sym_pos, active_domains, max_terms)?;
                    for (e, c) in sub {
                        acc.entry(e).or_default().push(c);
                        if acc.len() > max_terms {
                            return Err(MonomialCollectError::TooManyTerms(acc.len()));
                        }
                    }
                }
                Ok(collapse(acc))
            }
            AtomView::Mul(product) => {
                let mut const_factors = Vec::new();
                let mut poly_factors = Vec::new();
                for factor in product {
                    if !has_active(factor, active_sym_pos) {
                        const_factors.push(factor.to_owned());
                    } else {
                        poly_factors.push(walk(
                            factor,
                            active_syms,
                            active_sym_pos,
                            active_domains,
                            max_terms,
                        )?);
                    }
                }
                let mut acc = std::collections::BTreeMap::new();
                let const_prod = if const_factors.is_empty() {
                    Atom::num(1)
                } else {
                    Atom::mul_many(const_factors)
                };
                if const_prod.is_zero() {
                    return Ok(acc);
                }
                acc.insert(vec![0u32; active_syms.len()], const_prod);
                for factor_map in poly_factors {
                    acc = mul_maps(&acc, &factor_map, active_domains, max_terms)?;
                }
                Ok(acc)
            }
            AtomView::Pow(power) => {
                let (base, exp_view) = power.get_base_exp();
                let exp =
                    i64::try_from(exp_view).map_err(|_| MonomialCollectError::NotPolynomial)?;
                if exp < 0 {
                    return Err(MonomialCollectError::NotPolynomial);
                }
                if exp == 0 {
                    let mut out = std::collections::BTreeMap::new();
                    out.insert(vec![0u32; active_syms.len()], Atom::num(1));
                    return Ok(out);
                }
                if let AtomView::Var(v) = base
                    && let Some(&pos) = active_sym_pos.get(&v.get_symbol())
                {
                    if exp > 64 {
                        return Err(MonomialCollectError::NotPolynomial);
                    }
                    let mut e = vec![0u32; active_syms.len()];
                    e[pos] = reduce_domain_exponent(exp as u32, &active_domains[pos]);
                    let mut out = std::collections::BTreeMap::new();
                    out.insert(e, Atom::num(1));
                    return Ok(out);
                }
                if exp > 8 {
                    return Err(MonomialCollectError::NotPolynomial);
                }
                let base_map = walk(base, active_syms, active_sym_pos, active_domains, max_terms)?;
                let mut acc = base_map.clone();
                for _ in 1..exp {
                    acc = mul_maps(&acc, &base_map, active_domains, max_terms)?;
                }
                Ok(acc)
            }
            _ => Err(MonomialCollectError::NotPolynomial),
        }
    }

    walk(atom, active_syms, active_sym_pos, active_domains, max_terms)
}

/// Component bodies in which every remaining scalar alias is free of formals.
///
/// Monomial extraction treats an alias call as a polynomial coefficient, which
/// is exact only if the aliased body depends on no formal, directly or through
/// other aliases. `alias.1` lists those dependencies, so aliases without any
/// stay shared and the others are substituted. Returns `None` if a body exceeds
/// `max_bytes`, before or after substitution, or an alias has no accessible body.
fn inline_formal_dependent_aliases<'a>(
    entries: &'a [(Atom, Atom)],
    aliases: &[(Atom, Vec<usize>, bool)],
    max_bytes: usize,
) -> Option<Cow<'a, [(Atom, Atom)]>> {
    struct Inliner<'a> {
        aliases: &'a [(Atom, Vec<usize>, bool)],
        symbol: Symbol,
        max_bytes: usize,
        /// Substituted bodies of the formal-dependent aliases seen so far.
        expanded: HashMap<usize, Atom>,
    }

    impl Inliner<'_> {
        fn formal_dependent_alias(&self, view: AtomView<'_>) -> Option<usize> {
            let AtomView::Fun(call) = view else {
                return None;
            };
            if call.get_symbol() != self.symbol || call.get_nargs() != 1 {
                return None;
            }
            let index = usize::try_from(call.get(0)).ok()?;
            (!self.aliases.get(index)?.1.is_empty()).then_some(index)
        }

        fn expand(&mut self, body: &Atom) -> Option<Atom> {
            let mut calls = Vec::new();
            body.visitor(&mut |view| match self.formal_dependent_alias(view) {
                Some(index) => {
                    calls.push(index);
                    false
                }
                None => true,
            });
            let mut bytes = body.as_view().get_byte_size();
            for &index in &calls {
                if !self.expanded.contains_key(&index) {
                    let alias_body = &self.aliases[index].0;
                    // An opaque alias is its own body.
                    if self.formal_dependent_alias(alias_body.as_view()) == Some(index) {
                        return None;
                    }
                    let alias_body = self.expand(alias_body)?;
                    self.expanded.insert(index, alias_body);
                }
                bytes = bytes.saturating_add(self.expanded[&index].as_view().get_byte_size());
                if bytes > self.max_bytes {
                    return None;
                }
            }
            if calls.is_empty() {
                return Some(body.clone());
            }
            Some(body.replace_map(|view, _, out| {
                if let Some(index) = self.formal_dependent_alias(view) {
                    out.set_from_view(&self.expanded[&index].as_view());
                }
            }))
        }
    }

    if entries
        .iter()
        .any(|(_, body)| body.as_view().get_byte_size() > max_bytes)
    {
        return None;
    }
    if aliases.iter().all(|(_, formals, _)| formals.is_empty()) {
        return Some(Cow::Borrowed(entries));
    }
    let mut inliner = Inliner {
        aliases,
        symbol: cache_alias_symbol(),
        max_bytes,
        expanded: HashMap::new(),
    };
    entries
        .iter()
        .map(|(index, body)| Some((index.clone(), inliner.expand(body)?)))
        .collect::<Option<Vec<_>>>()
        .map(Cow::Owned)
}

fn compute_cached_monomial_decomp(
    raw_entries: &[(Atom, Atom)],
    usage: &FamilyUse,
) -> CachedMonomialEntry {
    let arg_domains = &usage.arg_domains;
    let formal_vars = (0..usage.formal_count)
        .map(|pos| Atom::var(cache_formal_var(pos)))
        .collect::<Vec<_>>();
    let const_replacements = formal_vars
        .iter()
        .zip(arg_domains)
        .filter_map(|(formal, domain)| match domain {
            FormalArgDomain::Const(val) => Some(Replacement::new(formal.to_pattern(), val.clone())),
            _ => None,
        })
        .collect::<Vec<_>>();
    let mut active_syms = Vec::new();
    let mut active_vars = Vec::new();
    let mut active_domains = Vec::new();
    let mut active_sym_pos = HashMap::new();
    for (pos, (formal, domain)) in formal_vars.iter().zip(arg_domains).enumerate() {
        if !matches!(domain, FormalArgDomain::Const(_)) {
            let sym = cache_formal_var(pos);
            active_sym_pos.insert(sym, active_syms.len());
            active_syms.push(sym);
            active_vars.push(formal.clone());
            active_domains.push(domain.clone());
        }
    }

    let exps_to_monomial = |exps: &[u32]| -> Atom {
        let mut factors = Vec::new();
        for (var, &e) in active_vars.iter().zip(exps) {
            if e == 1 {
                factors.push(var.clone());
            } else if e > 1 {
                factors.push(var.pow(Atom::num(e as i64)));
            }
        }
        if factors.is_empty() {
            Atom::num(1)
        } else {
            Atom::mul_many(factors)
        }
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

    let max_terms = usage.max_monomials().max(256);
    let decompose_one =
        |body: &Atom| -> std::result::Result<Vec<(Atom, Atom)>, MonomialCollectError> {
            let specialized = if const_replacements.is_empty() {
                body.clone()
            } else {
                body.replace_multiple(&const_replacements)
            };
            if active_syms.is_empty() {
                return Ok(if specialized.is_zero() {
                    Vec::new()
                } else {
                    vec![(Atom::num(1), specialized)]
                });
            }
            let poly = collect_monomials_with_domains(
                specialized.as_view(),
                &active_syms,
                &active_sym_pos,
                &active_domains,
                max_terms,
            )?;
            Ok(poly
                .into_iter()
                .map(|(exps, coeff)| (exps_to_monomial(&exps), coeff))
                .collect())
        };

    let decomposed: Vec<std::result::Result<Vec<(Atom, Atom)>, MonomialCollectError>> =
        if unique_raw.len() > 1 {
            unique_raw.par_iter().map(|b| decompose_one(b)).collect()
        } else {
            unique_raw.iter().map(|b| decompose_one(b)).collect()
        };

    let mut max_overflow: Option<usize> = None;
    for res in &decomposed {
        match res {
            Err(MonomialCollectError::NotPolynomial) => {
                return CachedMonomialEntry::NotPolynomial;
            }
            Err(MonomialCollectError::TooManyTerms(n)) => {
                max_overflow = Some(max_overflow.map_or(*n, |prev| prev.max(*n)));
            }
            Ok(_) => {}
        }
    }
    if let Some(n) = max_overflow {
        return CachedMonomialEntry::TooManyMonomials(n);
    }

    let mut monomial_map = std::collections::BTreeMap::<Atom, Vec<(Atom, Atom)>>::new();
    for ((index, _), uid) in raw_entries.iter().zip(entry_uid) {
        for (monomial, coeff) in decomposed[uid].as_ref().unwrap() {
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
    if monomial_map.len() > usage.max_monomials() {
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

    let collect_within = |c: &Atom| -> Atom {
        if c.as_view().get_byte_size() > usage.compact_budget {
            c.clone()
        } else {
            c.collect_compact_factors()
        }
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

fn is_color_rep(rep: LibraryRep) -> bool {
    let base = rep.base();
    base == LibraryRep::from(ColorFundamental {})
        || base == LibraryRep::from(ColorAdjoint {})
        || base == LibraryRep::from(ColorSextet {})
}

fn is_lorentz_rep(rep: LibraryRep) -> bool {
    let base = rep.base();
    base == LibraryRep::from(Minkowski {}) || base == LibraryRep::from(Lorentz {})
}

fn color_collect_filter() -> TensorCollectFilter<3> {
    TensorCollectFilter::Reps([
        ColorFundamental {}.into(),
        ColorAdjoint {}.into(),
        ColorSextet {}.into(),
    ])
}

fn open_interface_component_count(tensor: &SymbolicTensor<IndexedStructure>) -> Option<usize> {
    tensor
        .structure()
        .logical_slots()
        .into_iter()
        .try_fold(1usize, |product, slot| {
            usize::try_from(slot.dim())
                .ok()
                .and_then(|dim| product.checked_mul(dim))
        })
}

/// Index slot identified by its base representation and abstract index.
type SlotKey = (LibraryRep, AbstractIndex);

/// Whether a function keeps its tensor arguments visible to the tensor network,
/// unlike a scalar function such as a conditional.
fn is_structural_function(view: AtomView<'_>) -> bool {
    view.is_tensorial(StrictTensorFilter::Tagged)
        || matches!(view, AtomView::Fun(fun)
            if [*SYM, *ANTISYM, *CYCLIC].contains(&fun.get_symbol()))
}

/// Family calls and slots of the caller atoms of a family split.
struct FamilyCallSurvey<'a> {
    definitions: &'a [Arc<NumeratorDefinition>],
    families: &'a HashMap<(Symbol, Vec<Atom>), usize>,
    tag_counts: &'a HashMap<Symbol, usize>,
    record_call_tuples: bool,
    /// Families called anywhere in the caller atoms.
    referenced: HashSet<usize>,
    /// Distinct argument tuples of every call, collected for the Tier 3 guard.
    call_tuples: HashMap<usize, HashSet<Vec<Atom>>>,
    /// Families whose bridges the caller could not contract exactly twice: a
    /// call inside a power or a scalar function, such as a conditional, or calls
    /// in two factors of one product at any depth.
    blocked_from_bridge_split: HashSet<usize>,
    /// Slots of the caller atoms.
    slots: HashSet<SlotKey>,
}

impl<'a> FamilyCallSurvey<'a> {
    fn new(
        definitions: &'a [Arc<NumeratorDefinition>],
        families: &'a HashMap<(Symbol, Vec<Atom>), usize>,
        tag_counts: &'a HashMap<Symbol, usize>,
        record_call_tuples: bool,
    ) -> Self {
        Self {
            definitions,
            families,
            tag_counts,
            record_call_tuples,
            referenced: HashSet::new(),
            call_tuples: HashMap::new(),
            blocked_from_bridge_split: HashSet::new(),
            slots: HashSet::new(),
        }
    }

    fn visit_all<'b>(&mut self, views: impl Iterator<Item = AtomView<'b>>) -> HashSet<usize> {
        let mut called = HashSet::new();
        for view in views {
            called.extend(self.visit(view));
        }
        called
    }

    /// Record the calls and slots in `view` and return the families it calls.
    fn visit(&mut self, view: AtomView<'_>) -> HashSet<usize> {
        if let Ok(slot) = Slot::<LibraryRep, AbstractIndex>::try_from(view) {
            self.slots.insert((slot.rep_name().base(), slot.aind()));
            return HashSet::new();
        }
        match view {
            AtomView::Fun(call) => {
                let mut called = self.visit_all(call.iter());
                let tag_count = self.tag_counts.get(&call.get_symbol()).copied();
                if tag_count.is_some() || !is_structural_function(view) {
                    // The tensor network never contracts a bridge inside a scalar
                    // function or a family call, registered or not.
                    self.blocked_from_bridge_split.extend(&called);
                }
                if let Some(tag_count) = tag_count {
                    let tags = call.iter().take(tag_count).map(|a| a.to_owned()).collect();
                    if let Some(&family) = self.families.get(&(call.get_symbol(), tags))
                        && call.get_nargs() == tag_count + self.definitions[family].args.len()
                    {
                        self.referenced.insert(family);
                        if self.record_call_tuples {
                            self.call_tuples.entry(family).or_default().insert(
                                call.iter().skip(tag_count).map(|a| a.to_owned()).collect(),
                            );
                        }
                        called.insert(family);
                    }
                }
                called
            }
            AtomView::Pow(power) => {
                // A power repeats every call in its base.
                let (base, exponent) = power.get_base_exp();
                let mut called = self.visit(base);
                called.extend(self.visit(exponent));
                self.blocked_from_bridge_split.extend(&called);
                called
            }
            AtomView::Mul(product) => {
                let mut called = HashSet::new();
                for factor in product.iter() {
                    for family in self.visit(factor) {
                        // Calls in two factors would share every bridge index.
                        if !called.insert(family) {
                            self.blocked_from_bridge_split.insert(family);
                        }
                    }
                }
                called
            }
            AtomView::Add(sum) => self.visit_all(sum.iter()),
            _ => HashSet::new(),
        }
    }
}

/// Union-find over factor positions whose roots are the smallest members.
struct DisjointSet {
    parent: Vec<usize>,
}

impl DisjointSet {
    fn new(n: usize) -> Self {
        Self {
            parent: (0..n).collect(),
        }
    }

    fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            self.parent[x] = self.parent[self.parent[x]];
            x = self.parent[x];
        }
        x
    }

    fn union(&mut self, a: usize, b: usize) {
        let ra = self.find(a);
        let rb = self.find(b);
        if ra != rb {
            if ra < rb {
                self.parent[rb] = ra;
            } else {
                self.parent[ra] = rb;
            }
        }
    }
}

/// Tier 3 partition of a product family body into classes of factors that
/// share sign formals, contracted over internal Lorentz bridges.
struct FormalSupportClasses {
    /// Formal-free Lorentz metrics joining two classes, kept in the caller prefix.
    bridge_metrics: Vec<Atom>,
    /// Class bodies; each open interface has at most
    /// `MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS` components.
    classes: Vec<SymbolicTensor<IndexedStructure>>,
    /// Sorted formal positions each class body depends on.
    class_formals: Vec<Vec<usize>>,
    /// Terms of the caller contraction over all bridge indices.
    bridge_components: usize,
}

impl FormalSupportClasses {
    /// Distinct calls the classes receive together once every family call
    /// is projected onto the formals of each class.
    fn projected_calls(&self, call_tuples: &HashSet<Vec<Atom>>) -> usize {
        self.class_formals
            .iter()
            .map(|positions| {
                call_tuples
                    .iter()
                    .map(|tuple| {
                        positions
                            .iter()
                            .map(|&position| tuple[position].clone())
                            .collect::<Vec<_>>()
                    })
                    .collect::<HashSet<_>>()
                    .len()
            })
            .sum()
    }
}

impl FormalSupportClasses {
    /// Rename every bridge index to a fresh symbol, consistently in all classes
    /// and bridge metrics.
    ///
    /// A bridge is a dummy index of the family body, so renaming it is exact.
    /// The split promotes it into the caller, where its original name could
    /// meet the same name in a caller atom, an interface or another family,
    /// such as the parent graph edge that a UV counterterm was built from.
    fn freshen_bridges(
        self,
        ports: &HashSet<SlotKey>,
        prefix: &str,
        next_index: &mut usize,
    ) -> Result<Self> {
        let mut bridges = HashMap::<SlotKey, Atom>::new();
        // Bridges are exactly the open slots of the classes that are no port.
        for class in &self.classes {
            for slot in class.structure().logical_slots() {
                let key = (slot.rep_name().base(), slot.aind());
                if !ports.contains(&key) {
                    bridges
                        .entry(key)
                        .or_insert_with(|| fresh_index(prefix, next_index));
                }
            }
        }
        let rename = |expr: &Atom| {
            rename_slot_indices(expr, |view| {
                let slot = Slot::<LibraryRep, AbstractIndex>::try_from(view).ok()?;
                bridges.get(&(slot.rep_name().base(), slot.aind())).cloned()
            })
        };
        Ok(Self {
            bridge_metrics: self.bridge_metrics.iter().map(rename).collect(),
            classes: self
                .classes
                .iter()
                .map(|class| SymbolicTensor::infer_indexed(rename(class.expression())))
                .collect::<std::result::Result<_, _>>()?,
            ..self
        })
    }
}

/// Body factors and index context of one Tier 3 family split candidate.
struct FormalSupportFactors<'a> {
    factors: &'a [AtomView<'a>],
    factor_slots: &'a [Vec<Slot<LibraryRep, AbstractIndex>>],
    tensor_indices: &'a [usize],
    formal_args: &'a [Atom],
    /// Open ports of the original family.
    ports: &'a HashSet<SlotKey>,
}

impl FormalSupportFactors<'_> {
    /// Partition the tensor factors by formal support.
    ///
    /// Factors sharing a non-Lorentz index, and single-slot Lorentz vectors
    /// with their partners, form blocks. Blocks sharing a formal form a class.
    /// Formal-free blocks join the class sharing most indices with them,
    /// directly or through one formal-free metric; the best-connected block
    /// is placed first, so chained blocks follow their placed neighbours.
    /// Formal-free two-slot Lorentz metrics join the class that owns both
    /// indices, or one index and an original port; a metric between two
    /// classes stays in the caller prefix as a bridge.
    ///
    /// Every index between classes must be an internal Lorentz index that
    /// occurs exactly twice, so the caller contraction reproduces the body
    /// exactly once [`FormalSupportClasses::freshen_bridges`] has given the
    /// bridges names that occur nowhere else.
    fn split(&self) -> Result<FormalSupportClasses, &'static str> {
        let formal_positions = |factor_idx: usize| {
            self.formal_args
                .iter()
                .enumerate()
                .filter(|(_, formal)| self.factors[factor_idx].contains(*formal))
                .map(|(position, _)| position)
                .collect::<BTreeSet<_>>()
        };
        let unique_keys = |factor_idx: usize| {
            let mut keys = Vec::new();
            for slot in &self.factor_slots[factor_idx] {
                let key = (slot.rep_name().base(), slot.aind());
                if !keys.contains(&key) {
                    keys.push(key);
                }
            }
            keys
        };
        let is_lorentz = |key: &SlotKey| is_lorentz_rep(key.0);

        let mut metrics = Vec::new();
        let mut chain = Vec::new();
        for &factor_idx in self.tensor_indices {
            let keys = unique_keys(factor_idx);
            if keys.len() == 2
                && keys.iter().all(is_lorentz)
                && formal_positions(factor_idx).is_empty()
            {
                metrics.push(factor_idx);
            } else {
                chain.push(factor_idx);
            }
        }

        let mut blocks = DisjointSet::new(chain.len());
        let mut non_lorentz_owner = HashMap::<SlotKey, usize>::new();
        let mut lorentz_owners = HashMap::<SlotKey, Vec<(usize, bool)>>::new();
        for (local, &factor_idx) in chain.iter().enumerate() {
            let keys = unique_keys(factor_idx);
            let is_vector = keys.len() == 1 && keys.iter().all(is_lorentz);
            for key in keys {
                if !is_lorentz(&key) {
                    if let Some(&previous) = non_lorentz_owner.get(&key) {
                        blocks.union(previous, local);
                    } else {
                        non_lorentz_owner.insert(key, local);
                    }
                } else {
                    lorentz_owners
                        .entry(key)
                        .or_default()
                        .push((local, is_vector));
                }
            }
        }
        for owners in lorentz_owners.values() {
            if let Some(&(vector, _)) = owners.iter().find(|(_, is_vector)| *is_vector) {
                for &(other, _) in owners {
                    blocks.union(vector, other);
                }
            }
        }

        // Blocks sharing a formal belong to one class.
        let mut classes = DisjointSet::new(chain.len());
        let mut formal_owner = HashMap::<usize, usize>::new();
        for (local, &factor_idx) in chain.iter().enumerate() {
            let block = blocks.find(local);
            classes.union(block, local);
            for position in formal_positions(factor_idx) {
                if let Some(&previous) = formal_owner.get(&position) {
                    classes.union(previous, block);
                } else {
                    formal_owner.insert(position, block);
                }
            }
        }
        let mut class_members = BTreeMap::<usize, Vec<usize>>::new();
        let mut class_formals = BTreeMap::<usize, BTreeSet<usize>>::new();
        let mut formal_free = BTreeMap::<usize, Vec<usize>>::new();
        for (local, &factor_idx) in chain.iter().enumerate() {
            let root = classes.find(local);
            class_formals
                .entry(root)
                .or_default()
                .extend(formal_positions(factor_idx));
            class_members.entry(root).or_default().push(factor_idx);
        }
        class_members.retain(|root, members| {
            if class_formals[root].is_empty() {
                formal_free.insert(*root, mem::take(members));
                false
            } else {
                true
            }
        });
        if class_members.len() < 2 {
            return Err("single_formal_class");
        }
        let mut members = class_members.into_values().collect::<Vec<_>>();
        let class_keys = |members: &[usize]| {
            members
                .iter()
                .flat_map(|&factor_idx| unique_keys(factor_idx))
                .collect::<HashSet<_>>()
        };
        let mut owned_keys = members
            .iter()
            .map(|members| class_keys(members))
            .collect::<Vec<_>>();
        // Metrics are placed only after the blocks, so a block may reach its
        // partner class through a metric alone, such as a propagator metric
        // between a formal-free trace and the class owning the other vertex.
        let metric_keys = metrics
            .iter()
            .map(|&metric| unique_keys(metric))
            .collect::<Vec<_>>();
        let connection = |block_keys: &HashSet<SlotKey>, keys: &HashSet<SlotKey>| {
            let through_metrics = metric_keys
                .iter()
                .filter(|pair| {
                    (block_keys.contains(&pair[0]) && keys.contains(&pair[1]))
                        || (block_keys.contains(&pair[1]) && keys.contains(&pair[0]))
                })
                .count();
            keys.intersection(block_keys).count() + through_metrics
        };
        let mut pending = formal_free
            .into_values()
            .map(|block| {
                let keys = class_keys(&block);
                (block, keys)
            })
            .collect::<Vec<_>>();
        // Place the best-connected block first, so that chained blocks follow
        // their already placed neighbours.
        while !pending.is_empty() {
            let (_, target, position) = pending
                .iter()
                .enumerate()
                .flat_map(|(position, (_, block_keys))| {
                    owned_keys
                        .iter()
                        .enumerate()
                        .map(move |(class, keys)| (connection(block_keys, keys), class, position))
                })
                .max_by_key(|&(score, class, position)| (score, Reverse(class), Reverse(position)))
                .expect("pending blocks are scored against at least two classes");
            let (block, block_keys) = pending.remove(position);
            owned_keys[target].extend(block_keys);
            members[target].extend(block);
        }

        let mut bridge_metrics = Vec::new();
        let mut bridge_counts = HashMap::<SlotKey, usize>::new();
        let mut seen_ports = 0usize;
        for metric in metrics {
            let keys = unique_keys(metric);
            let owner = |key: &SlotKey| owned_keys.iter().position(|keys| keys.contains(key));
            let (first, second) = (owner(&keys[0]), owner(&keys[1]));
            let absorbed = match (first, second) {
                (Some(a), Some(b)) if a == b => Some(a),
                (Some(class), None) if self.ports.contains(&keys[1]) => Some(class),
                (None, Some(class)) if self.ports.contains(&keys[0]) => Some(class),
                (Some(_), Some(_)) => None,
                _ => return Err("unowned_metric"),
            };
            match absorbed {
                Some(class) => members[class].push(metric),
                None => {
                    for key in keys {
                        self.count_slot(key, &mut seen_ports, &mut bridge_counts)?;
                    }
                    bridge_metrics.push(self.factors[metric].to_owned());
                }
            }
        }

        let mut tensors = Vec::with_capacity(members.len());
        let mut bridge_dims = HashMap::<SlotKey, usize>::new();
        for class in members {
            let expr = Atom::mul_many(class.iter().map(|&i| self.factors[i].to_owned()));
            if expr.validate_chain_like_nesting().is_err() {
                return Err("invalid_chain_nesting");
            }
            let tensor = SymbolicTensor::infer_indexed(expr).map_err(|_| "infer_indexed_failed")?;
            let dim = open_interface_component_count(&tensor).ok_or("no_dim")?;
            if dim > MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS {
                return Err("class_interface_exceeded");
            }
            for slot in tensor.structure().logical_slots() {
                let key = (slot.rep_name().base(), slot.aind());
                if !self.ports.contains(&key) {
                    bridge_dims.insert(key, usize::try_from(slot.dim()).unwrap_or(usize::MAX));
                }
                self.count_slot(key, &mut seen_ports, &mut bridge_counts)?;
            }
            tensors.push(tensor);
        }
        if seen_ports != self.ports.len() || bridge_counts.values().any(|&count| count != 2) {
            return Err("bridge_count_mismatch");
        }
        let class_formals = tensors
            .iter()
            .map(|tensor| {
                self.formal_args
                    .iter()
                    .enumerate()
                    .filter(|(_, formal)| tensor.expression().contains(*formal))
                    .map(|(position, _)| position)
                    .collect()
            })
            .collect();
        Ok(FormalSupportClasses {
            bridge_metrics,
            classes: tensors,
            class_formals,
            bridge_components: bridge_dims
                .values()
                .try_fold(1usize, |product, &dim| product.checked_mul(dim))
                .unwrap_or(usize::MAX),
        })
    }

    /// Count one class or bridge-metric slot as an original port or a bridge.
    fn count_slot(
        &self,
        key: SlotKey,
        seen_ports: &mut usize,
        bridge_counts: &mut HashMap<SlotKey, usize>,
    ) -> Result<(), &'static str> {
        if self.ports.contains(&key) {
            *seen_ports += 1;
        } else if is_lorentz_rep(key.0) {
            *bridge_counts.entry(key).or_default() += 1;
        } else {
            return Err("non_lorentz_bridge");
        }
        Ok(())
    }
}

/// A new index symbol `{prefix}_index_{n}`.
fn fresh_index(prefix: &str, next_index: &mut usize) -> Atom {
    loop {
        let name = format!("{prefix}_index_{}", *next_index);
        *next_index += 1;
        if get_symbol!(name.as_str()).is_none() {
            break Atom::var(symbol!(&name));
        }
    }
}

/// Replace the index of every tensor slot for which `rename` returns a new one.
/// Arguments of scalar functions are opaque and stay unchanged.
fn rename_slot_indices(expr: &Atom, mut rename: impl FnMut(AtomView<'_>) -> Option<Atom>) -> Atom {
    expr.replace_map(|part, _, output| {
        if let Ok(slot) = Slot::<LibraryRep, Aind>::try_from(part) {
            match rename(part) {
                Some(index) => **output = slot.rep().to_symbolic([index]),
                None => output.set_from_view(&part),
            }
        } else if let AtomView::Fun(function) = part
            && !part.is_tensorial(StrictTensorFilter::Tagged)
            && ![*SYM, *ANTISYM, *CYCLIC].contains(&function.get_symbol())
        {
            output.set_from_view(&part);
        }
    })
}

fn freshen_private_indices(
    expr: &Atom,
    interface: &[Atom],
    prefix: &str,
    next_index: &mut usize,
) -> Atom {
    let mut private_indices = HashMap::new();
    rename_slot_indices(expr, |part| {
        if interface.contains(&part.to_owned()) {
            return None;
        }
        let slot = Slot::<LibraryRep, Aind>::try_from(part).ok()?;
        let fresh = private_indices
            .entry(slot.aind())
            .or_insert_with(|| fresh_index(prefix, next_index));
        Some(fresh.clone())
    })
}

const GUARDED_CPE_PASSES: usize = 2;
const GUARDED_CPE_MAX_SOURCE_BYTES: usize = 1024 * 1024;
const GUARDED_CPE_MAX_ORIENTATIONS: usize = 64;
const GUARDED_CPE_MAX_BASELINE_INSTRUCTIONS: usize = 16_384;
const GUARDED_CPE_MAX_BASELINE_ARITHMETIC_PAIRS: usize = 1_000_000;

type RationalProgram = ExportedInstructions<SymComplex<Rational>>;

#[derive(Debug, Default, PartialEq, Eq)]
struct SelectedPathWork {
    instructions: usize,
    additions: usize,
    multiplications: usize,
}

impl SelectedPathWork {
    fn total(&self) -> usize {
        self.instructions + self.additions + self.multiplications
    }
}

/// Measures work along a guarded evaluator's selected path. Restrict
/// branch decisions to exact integer inputs so the path is independent of
/// loop momenta and the evaluator's numeric precision.
struct DispatchWork<'a> {
    program: &'a RationalProgram,
    labels: HashMap<usize, usize>,
}

impl<'a> DispatchWork<'a> {
    fn can_trial(program: &RationalProgram) -> bool {
        if !program.sub_evaluators.is_empty()
            || program.instructions.len() > GUARDED_CPE_MAX_BASELINE_INSTRUCTIONS
        {
            return false;
        }

        // Symbolica enumerates operand pairs within each Add and Mul. A short
        // stream can still be expensive when one instruction has high arity.
        let pairs = program
            .instructions
            .iter()
            .fold(0_usize, |pairs, instruction| {
                let arity = match instruction {
                    Instruction::Add(_, operands, _) | Instruction::Mul(_, operands, _) => {
                        operands.len()
                    }
                    _ => 0,
                };
                pairs.saturating_add(arity.saturating_mul(arity.saturating_sub(1)) / 2)
            });
        pairs <= GUARDED_CPE_MAX_BASELINE_ARITHMETIC_PAIRS
    }

    fn new(program: &'a RationalProgram) -> Self {
        let labels = program
            .instructions
            .iter()
            .enumerate()
            .filter_map(|(index, instruction)| match instruction {
                Instruction::Label(label) => Some((*label, index)),
                _ => None,
            })
            .collect();
        Self { program, labels }
    }

    fn selected_path(&self, parameters: &[Option<i64>]) -> Option<SelectedPathWork> {
        fn exact(value: i64) -> Option<i64> {
            (value.unsigned_abs() <= 1 << 53).then_some(value)
        }

        let mut temporaries = vec![None; self.program.temporary_count];
        let mut outputs = vec![None; self.program.output_count];
        let mut index = 0;
        let mut work = SelectedPathWork::default();
        while let Some(instruction) = self.program.instructions.get(index) {
            let read = |slot| match slot {
                Param(index) => parameters[index].and_then(exact),
                Const(index) => {
                    let constant = &self.program.constants[index];
                    if constant.im == 0
                        && constant.re.denominator_ref() == &Integer::from(1)
                        && !self
                            .program
                            .constant_functions
                            .iter()
                            .any(|function| function.index == index)
                    {
                        exact(constant.re.numerator_ref().to_i64()?)
                    } else {
                        None
                    }
                }
                Temp(index) => temporaries[index],
                Out(index) => outputs[index],
            };
            let (output, value) = match instruction {
                Instruction::IfElse(condition, target) => {
                    let value = read(*condition)?;
                    let next = if value == 0 {
                        *self.labels.get(target)?
                    } else {
                        index + 1
                    };
                    if next <= index {
                        return None;
                    }
                    work.instructions += 1;
                    index = next;
                    continue;
                }
                Instruction::Goto(target) => {
                    let target = *self.labels.get(target)?;
                    if target <= index {
                        return None;
                    }
                    work.instructions += 1;
                    index = target;
                    continue;
                }
                Instruction::Add(output, args, _) => {
                    work.additions += args.len().saturating_sub(1);
                    let value = args
                        .iter()
                        .try_fold(0_i64, |sum, &arg| exact(sum.checked_add(read(arg)?)?));
                    (*output, value)
                }
                Instruction::Mul(output, args, _) => {
                    work.multiplications += args.len().saturating_sub(1);
                    let value = args.iter().try_fold(1_i64, |product, &arg| {
                        exact(product.checked_mul(read(arg)?)?)
                    });
                    (*output, value)
                }
                Instruction::Assign(output, arg) => (*output, read(*arg)),
                Instruction::Join(output, condition, yes, no) => {
                    let value = read(*condition)
                        .and_then(|value| read(if value == 0 { *no } else { *yes }));
                    (*output, value)
                }
                Instruction::Pow(output, arg, exponent, _) => {
                    let value = read(*arg)
                        .and_then(|base| base.checked_pow((*exponent).try_into().ok()?))
                        .and_then(exact);
                    (*output, value)
                }
                Instruction::Powf(output, ..) | Instruction::Fun(output, ..) => (*output, None),
                Instruction::Label(_) => {
                    work.instructions += 1;
                    index += 1;
                    continue;
                }
            };
            work.instructions += 1;
            match output {
                Temp(index) => temporaries[index] = value,
                Out(index) => outputs[index] = value,
                _ => {}
            }
            index += 1;
        }
        Some(work)
    }

    fn improves(
        &self,
        candidate: &Self,
        builder: &ParamBuilder,
        orientations: &[EdgeVec<Orientation>],
        ids: &[OrientationID],
    ) -> bool {
        let residue_slot = builder.pairs.residue_map_id.value_range.start;
        let sign_range = &builder.pairs.orientations.value_range;
        let input_count = self.program.input_count;
        if candidate.program.input_count != input_count
            || orientations.len() != ids.len()
            || builder.pairs.residue_map_id.value_range.len() != 1
            || residue_slot >= input_count
            || sign_range.end > input_count
            || sign_range.contains(&residue_slot)
            || orientations.iter().any(|orientation| {
                orientation.orientation().into_iter().count() != sign_range.len()
            })
        {
            return false;
        }
        let mut parameters = vec![None; input_count];
        let mut signs = vec![0; sign_range.len()];
        let mut improved = false;
        for (orientation, id) in orientations.iter().zip(ids) {
            parameters[residue_slot] = i64::try_from(id.0).ok();
            InputParams::<f64>::set_orientation_values_impl(&mut signs, 1, 0, 1, 0, orientation);
            for (slot, &sign) in parameters[sign_range.clone()].iter_mut().zip(&signs) {
                *slot = Some(sign);
            }
            let (Some(before), Some(after)) = (
                self.selected_path(&parameters),
                candidate.selected_path(&parameters),
            ) else {
                return false;
            };
            if after.additions > before.additions
                || after.multiplications > before.multiplications
                || after.total() > before.total()
            {
                return false;
            }
            improved |= after.total() < before.total();
        }
        improved
    }
}

// The reference switch and counters exist only in native unit-test binaries.
// Both modes execute this same lowering pipeline; the reference mode recomputes
// the existing pure scalar collection for every component.
#[cfg(test)]
thread_local! {
    static COMPONENT_COLLECTION_TEST_STATE: std::cell::RefCell<Option<(bool, [usize; 3])>> =
        const { std::cell::RefCell::new(None) };
    // Lowers the compact-factor budget so small fixtures exercise oversized lowering.
    static COMPACT_FACTOR_COLLECTION_TEST_MAX_BYTES: Cell<Option<usize>> =
        const { Cell::new(None) };
}

fn compact_factor_collection_max_bytes() -> usize {
    #[cfg(test)]
    if let Some(max_bytes) = COMPACT_FACTOR_COLLECTION_TEST_MAX_BYTES.with(Cell::get) {
        return max_bytes;
    }
    COMPACT_FACTOR_COLLECTION_MAX_BYTES
}

/// Collect compact scalar factors only within the collection budget.
///
/// Collection is an optional simplification. An oversized body is returned
/// unchanged, which is exact and avoids repeated rebuilds of the whole body.
fn collect_compact_factors_within_budget(body: AtomView<'_>) -> Atom {
    if body.get_byte_size() > compact_factor_collection_max_bytes() {
        body.to_owned()
    } else {
        body.collect_compact_factors()
    }
}

/// Formal argument positions of a numerator family, as a bitset which keeps
/// up to 128 positions inline.
#[derive(Clone, Default, PartialEq, Eq)]
struct FormalPositionSet(SmallVec<[u64; 2]>);

impl FormalPositionSet {
    fn insert(&mut self, position: usize) {
        let word = position / 64;
        if self.0.len() <= word {
            self.0.resize(word + 1, 0);
        }
        self.0[word] |= 1 << (position % 64);
    }

    fn union_with(&mut self, other: &Self) {
        if self.0.len() < other.0.len() {
            self.0.resize(other.0.len(), 0);
        }
        for (word, other) in self.0.iter_mut().zip(&other.0) {
            *word |= other;
        }
    }

    /// Positions in increasing order.
    fn to_sorted_vec(&self) -> Vec<usize> {
        (0..self.0.len() * 64)
            .filter(|position| self.0[position / 64] >> (position % 64) & 1 == 1)
            .collect()
    }
}

/// The scalar aliases reachable from the components of a contracted family,
/// with the formal positions each one requires directly or through others.
struct ReachableAliases {
    /// Reachable handles in sorted order. A handle's position is its index.
    handles: Vec<Atom>,
    /// Sorted formal positions required by each handle, including captured ones.
    required_formals: Vec<Vec<usize>>,
}

impl ReachableAliases {
    /// Contraction leaves definitions behind which no component references,
    /// for example after a cancellation, so only the reachable ones are kept.
    fn new<H: BuildHasher>(
        roots: &[AtomView<'_>],
        aliases: &HashMap<Atom, Atom, H>,
        formal_positions: &HashMap<Atom, usize>,
        max_formal_bytes: usize,
        captured: &HashSet<usize>,
    ) -> Self {
        let max_handle_bytes = aliases
            .keys()
            .map(|handle| handle.as_view().get_data().len())
            .max()
            .unwrap_or(0);
        // Formals and handles directly referenced by `view`.
        let scan = |view: AtomView<'_>| {
            let mut formals = FormalPositionSet::default();
            let mut handles = Vec::new();
            view.visitor(&mut |part| {
                let data = part.get_data();
                if data.len() <= max_formal_bytes
                    && let Some(position) = formal_positions.get(data)
                {
                    formals.insert(*position);
                    false
                } else if data.len() <= max_handle_bytes
                    && let Some((handle, _)) = aliases.get_key_value(data)
                {
                    handles.push(handle);
                    false
                } else {
                    true
                }
            });
            (formals, handles)
        };

        // Depth-first post-order puts every alias after those it references.
        let mut index_of = HashMap::<&Atom, usize>::new();
        let mut nodes = Vec::<(&Atom, FormalPositionSet, Vec<&Atom>)>::new();
        let mut post_order = Vec::new();
        for root in roots {
            for start in scan(*root).1 {
                if index_of.contains_key(start) {
                    continue;
                }
                let (formals, children) = scan(aliases[start].as_view());
                index_of.insert(start, nodes.len());
                nodes.push((start, formals, children));
                let mut stack = vec![(nodes.len() - 1, 0usize)];
                while let Some(top) = stack.last_mut() {
                    let node = top.0;
                    let next = nodes[node].2.get(top.1).copied();
                    top.1 += 1;
                    let Some(child) = next else {
                        post_order.push(node);
                        stack.pop();
                        continue;
                    };
                    if !index_of.contains_key(child) {
                        let (formals, children) = scan(aliases[child].as_view());
                        index_of.insert(child, nodes.len());
                        nodes.push((child, formals, children));
                        stack.push((nodes.len() - 1, 0));
                    }
                }
            }
        }

        let mut captured_formals = FormalPositionSet::default();
        for position in captured {
            captured_formals.insert(*position);
        }
        let mut required = nodes
            .iter()
            .map(|(_, formals, _)| {
                let mut required = captured_formals.clone();
                required.union_with(formals);
                required
            })
            .collect::<Vec<_>>();
        // One pass in post-order is complete for a DAG; repeat only if a
        // reference cycle changed an alias already visited.
        loop {
            let mut changed = false;
            for &node in &post_order {
                let mut merged = required[node].clone();
                for child in &nodes[node].2 {
                    merged.union_with(&required[index_of[child]]);
                }
                if merged != required[node] {
                    required[node] = merged;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }

        let mut order = (0..nodes.len()).collect::<Vec<_>>();
        order.sort_unstable_by(|left, right| nodes[*left].0.cmp(nodes[*right].0));
        Self {
            handles: order.iter().map(|node| nodes[*node].0.clone()).collect(),
            required_formals: order
                .iter()
                .map(|node| required[*node].to_sorted_vec())
                .collect(),
        }
    }
}

/// Numerator components rewritten over shared caller-scope definitions.
struct SharedComponentSubexpressions {
    /// Rewritten component bodies, in input order.
    bodies: Vec<Atom>,
    /// Temporary handles and their bodies, which may reference other handles.
    definitions: Vec<(Atom, Atom)>,
}

impl SharedComponentSubexpressions {
    /// Share repeated scalar subtrees of contracted numerator components.
    ///
    /// Tensor contraction copies intermediate component expressions into each
    /// result component that uses them. Nested factorized sums therefore become
    /// trees whose size grows with every contraction level although they contain
    /// few distinct subtrees. Each repeated guard-free sum, product or power of
    /// at least `SHARED_COMPONENT_SUBEXPRESSION_MIN_BYTES` becomes one handle
    /// `handle(n)`, so the result is the same expression stored as a DAG.
    ///
    /// Function arguments and parameter keys in `boundaries` stay intact, as
    /// they define evaluator inputs and tags. Subtrees containing orientation
    /// selectors, thetas or `if` guards stay visible to guarded collection.
    fn new(bodies: &[AtomView<'_>], boundaries: &HashSet<AtomView<'_>>, handle: Symbol) -> Self {
        let max_boundary_bytes = boundaries
            .iter()
            .map(|key| key.get_data().len())
            .max()
            .unwrap_or(0);
        let is_boundary = |view: AtomView<'_>| {
            view.get_data().len() <= max_boundary_bytes && boundaries.contains(&view)
        };
        let mut interner = ComponentSubexpressionInterner {
            is_boundary: &is_boundary,
            handle,
            ids: HashMap::new(),
            definitions: Vec::new(),
            visited: HashMap::new(),
        };
        let reduced = bodies
            .iter()
            .map(|body| interner.reduce(*body))
            .collect::<Vec<_>>();
        let definitions = interner.definitions;
        let handle_index = |view: AtomView<'_>| match view {
            AtomView::Fun(call) if call.get_symbol() == handle && call.get_nargs() == 1 => {
                usize::try_from(call.iter().next()?).ok()
            }
            _ => None,
        };
        // Every distinct candidate was interned. Keep only those referenced
        // more than once by the rewritten DAG; inline all other definitions.
        let mut references = vec![0usize; definitions.len()];
        for body in reduced.iter().chain(&definitions) {
            body.visitor(&mut |view| match handle_index(view) {
                Some(index) => {
                    references[index] += 1;
                    false
                }
                None => true,
            });
        }
        let mut retained = vec![None; definitions.len()];
        let mut next = 0;
        for (index, count) in references.iter().enumerate() {
            if *count > 1 {
                retained[index] = Some(function!(handle, next));
                next += 1;
            }
        }
        // Children are interned before their parents, so each substituted body
        // is already final. Retained handles are numbered in that stable order.
        let mut resolved: Vec<Atom> = Vec::with_capacity(definitions.len());
        let resolve = |body: &Atom, resolved: &[Atom]| {
            body.replace_map(|view, _, out| {
                if let Some(index) = handle_index(view) {
                    match &retained[index] {
                        Some(renamed) => out.set_from_view(&renamed.as_view()),
                        None => out.set_from_view(&resolved[index].as_view()),
                    }
                }
            })
        };
        for definition in &definitions {
            let body = resolve(definition, &resolved);
            resolved.push(body);
        }
        Self {
            bodies: reduced
                .iter()
                .map(|body| resolve(body, &resolved))
                .collect(),
            definitions: retained
                .iter()
                .zip(resolved)
                .filter_map(|(handle, body)| Some((handle.clone()?, body)))
                .collect(),
        }
    }
}

/// Bottom-up hash-consing state of [`SharedComponentSubexpressions::new`].
///
/// Each candidate is keyed by its rewritten form, whose children are already
/// handles. Hashing therefore never revisits a repeated subtree, keeping the
/// pass linear in the size of the contracted component tree. Inputs seen
/// before are not rewritten again: contraction copies one subtree into many
/// components. The memo is only queried, so handle numbering stays in
/// traversal order.
struct ComponentSubexpressionInterner<'a, 'v> {
    is_boundary: &'a dyn Fn(AtomView<'_>) -> bool,
    handle: Symbol,
    ids: HashMap<Atom, usize>,
    definitions: Vec<Atom>,
    visited: HashMap<AtomView<'v>, Atom>,
}

impl<'v> ComponentSubexpressionInterner<'_, 'v> {
    fn reduce(&mut self, view: AtomView<'v>) -> Atom {
        // Smaller subtrees contain no candidate, and keys and functions are opaque.
        if !matches!(view, AtomView::Add(_) | AtomView::Mul(_) | AtomView::Pow(_))
            || view.get_byte_size() < SHARED_COMPONENT_SUBEXPRESSION_MIN_BYTES
            || (self.is_boundary)(view)
        {
            return view.to_owned();
        }
        if let Some(reduced) = self.visited.get(&view) {
            return reduced.clone();
        }
        let reduced = self.reduce_candidate(view);
        self.visited.insert(view, reduced.clone());
        reduced
    }

    fn reduce_candidate(&mut self, view: AtomView<'v>) -> Atom {
        let reduced = match view {
            AtomView::Add(sum) => {
                let mut terms = Vec::with_capacity(sum.get_nargs());
                for term in sum.iter() {
                    terms.push(self.reduce(term));
                }
                Atom::add_many(terms)
            }
            AtomView::Mul(product) => {
                let mut factors = Vec::with_capacity(product.get_nargs());
                for factor in product.iter() {
                    factors.push(self.reduce(factor));
                }
                Atom::mul_many(factors)
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let base = self.reduce(base);
                base.pow(self.reduce(exponent))
            }
            _ => unreachable!("only sums, products and powers are reduced"),
        };
        // Guards are never hidden in handles, so the rewritten form shows them.
        if [
            OrientationID::symbol(),
            GS.theta,
            GS.orientation_delta,
            Symbol::IF,
        ]
        .into_iter()
        .any(|guard| reduced.contains_symbol(guard))
        {
            return reduced;
        }
        let index = match self.ids.get(&reduced) {
            Some(index) => *index,
            None => {
                let index = self.definitions.len();
                self.definitions.push(reduced.clone());
                self.ids.insert(reduced, index);
                index
            }
        };
        function!(self.handle, index)
    }
}

#[derive(Clone, Copy)]
pub enum SingleOrAllOrientations<'a, OID> {
    Single {
        orientation: &'a EdgeVec<Orientation>,
        id: OID,
    },
    All {
        all: &'a TiSlice<OID, EdgeVec<Orientation>>,
        filter: &'a SubSet<OID>,
    },
}
impl<'a, OID: IndexLike> SingleOrAllOrientations<'a, OID> {
    pub fn is_all(&self) -> bool {
        let SingleOrAllOrientations::All { filter, .. } = self else {
            return false;
        };
        (**filter).is_full()
    }
    pub fn iter(&self) -> SingleOrAllOrientationsIterator<'_, OID> {
        match self {
            SingleOrAllOrientations::All { all, filter } => SingleOrAllOrientationsIterator::All {
                all: *all,
                filter: (*filter).included_iter(),
            },
            SingleOrAllOrientations::Single { orientation, id } => {
                SingleOrAllOrientationsIterator::Single {
                    orientation: Some(orientation),
                    id: *id,
                }
            }
        }
    }
}

impl<OID: IndexLike> Length for SingleOrAllOrientations<'_, OID> {
    fn len(&self) -> usize {
        match self {
            SingleOrAllOrientations::Single { .. } => 1,
            SingleOrAllOrientations::All { all, filter } => {
                if filter.is_full() {
                    all.len()
                } else {
                    filter.included_iter().count()
                }
            }
        }
    }
}

pub(crate) fn evaluate_evaluator_single<T: FloatLike + GenericEvaluatorFloat>(
    generic_evaluator: &mut GenericEvaluator,
    params: &[Complex<F<T>>],
    evaluation_metadata: &mut EvaluationMetaData,
) -> Complex<F<T>> {
    let start = std::time::Instant::now();
    let result = <T as GenericEvaluatorFloat>::get_evaluator_single(generic_evaluator)(params);
    evaluation_metadata.evaluator_evaluation_time = evaluation_metadata
        .evaluator_evaluation_time
        .saturating_add(start.elapsed());
    result
}

pub(crate) fn evaluate_evaluator<T: FloatLike + GenericEvaluatorFloat>(
    generic_evaluator: &mut GenericEvaluator,
    params: &[Complex<F<T>>],
    evaluation_metadata: &mut EvaluationMetaData,
) -> Vec<DualOrNot<Complex<F<T>>>> {
    let start = std::time::Instant::now();
    let result = <T as GenericEvaluatorFloat>::get_evaluator(generic_evaluator)(params);
    evaluation_metadata.evaluator_evaluation_time = evaluation_metadata
        .evaluator_evaluation_time
        .saturating_add(start.elapsed());
    result
}

/// [`evaluate_evaluator`] for a leaf program of an [`EvaluatorStack`], which a
/// [`lane_batch::LaneBatchScope`] may record or evaluate together with other
/// points. Programs whose values feed the arguments or the control flow of
/// other programs use [`evaluate_evaluator`], which always evaluates them.
fn evaluate_leaf_evaluator<T: FloatLike + GenericEvaluatorFloat>(
    generic_evaluator: &mut GenericEvaluator,
    params: &[Complex<F<T>>],
    evaluation_metadata: &mut EvaluationMetaData,
) -> Vec<DualOrNot<Complex<F<T>>>> {
    let start = std::time::Instant::now();
    let result = <T as GenericEvaluatorFloat>::get_leaf_evaluator(generic_evaluator)(params);
    evaluation_metadata.evaluator_evaluation_time = evaluation_metadata
        .evaluator_evaluation_time
        .saturating_add(start.elapsed());
    result
}

#[derive(Clone)]
pub enum SingleOrAllOrientationsIterator<'a, OID> {
    Single {
        orientation: Option<&'a EdgeVec<Orientation>>,
        id: OID,
    },
    All {
        all: &'a TiSlice<OID, EdgeVec<Orientation>>,
        filter: SubSetIter<'a, OID>,
    },
}

impl<'a, OID: IndexLike> Iterator for SingleOrAllOrientationsIterator<'a, OID>
where
    usize: From<OID>,
{
    type Item = (OID, &'a EdgeVec<Orientation>);

    fn next(&mut self) -> Option<Self::Item> {
        match self {
            SingleOrAllOrientationsIterator::Single { orientation, id } => {
                orientation.take().map(|a| (*id, a))
            }
            SingleOrAllOrientationsIterator::All { all, filter } => {
                let a = filter.next()?;
                Some((a, &all[a]))
            }
        }
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum ActiveF64Backend {
    Eager,
    Cpp,
    Assembly,
    Symjit,
}

impl ActiveF64Backend {
    pub fn as_str(self) -> &'static str {
        match self {
            ActiveF64Backend::Eager => "eager",
            ActiveF64Backend::Cpp => "c++",
            ActiveF64Backend::Assembly => "assembly",
            ActiveF64Backend::Symjit => "symjit",
        }
    }

    pub fn from_frozen_mode(mode: &FrozenCompilationMode) -> Self {
        match mode {
            FrozenCompilationMode::Eager => ActiveF64Backend::Eager,
            FrozenCompilationMode::Symjit(_) => ActiveF64Backend::Symjit,
            FrozenCompilationMode::Cpp(_) => ActiveF64Backend::Cpp,
            FrozenCompilationMode::Assembly(_) => ActiveF64Backend::Assembly,
        }
    }
}

impl std::fmt::Display for ActiveF64Backend {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

#[derive(Debug, Clone, Copy, Default, Encode, Decode, PartialEq, Eq)]
pub enum EvaluatorBackendPolicy {
    #[default]
    FollowIntegrand,
    EagerOnly,
}

#[derive(Clone)]
pub struct SymjitComplexEvaluatorGL(JITCompiledEvaluator<SymComplex<f64>>);

impl std::fmt::Debug for SymjitComplexEvaluatorGL {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("SymjitComplexEvaluatorGL(..)")
    }
}

impl SymjitComplexEvaluatorGL {
    pub fn evaluate(&mut self, args: &[Complex<F<f64>>], out: &mut [Complex<F<f64>>]) {
        unsafe {
            self.0.evaluate(
                mem::transmute::<&[Complex<F<f64>>], &[SymComplex<f64>]>(args),
                mem::transmute::<&mut [Complex<F<f64>>], &mut [SymComplex<f64>]>(out),
            );
        }
    }
}
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object, get_all, set_all))]
#[derive(Debug, Clone, Deserialize, Serialize, Encode, Decode, PartialEq, JsonSchema)]
pub enum EvaluatorMethod {
    SingleParametric,
    Iterative,
    SummedFunctionMap,
    Summed,
}

#[allow(clippy::derivable_impls)]
impl Default for EvaluatorMethod {
    fn default() -> Self {
        EvaluatorMethod::SingleParametric
    }
}

#[derive(Clone, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub struct EvaluatorStack {
    pub(crate) explicit_orientation_sum_only: bool,
    /// Original generalized-3D-representation map key for each dense runtime
    /// orientation channel. Physical edge directions alone do not identify a
    /// raised-energy/contact residue map.
    production_orientation_ids: Vec<OrientationID>,
    pub single_parametric: GenericEvaluator,
    pub iterative: Option<(GenericEvaluator, usize)>,
    // pub iterative_function_map: Option<GenericEvaluator>,
    pub summed_function_map: Option<GenericEvaluator>,
    pub summed: Option<GenericEvaluator>,
}

impl EvaluatorStack {
    /// Share repeated scalar factors after tensor contraction and factor collection.
    /// Visit the root and retained definitions without unfolding their DAG.
    /// Guards stay at their original use sites inside lazy branches. No subsequent
    /// algebraic collection may move an aliased inverse across them.
    fn share_scalar_factors(atom: AliasedAtom, builder: &ParamBuilder) -> AliasedAtom {
        let started = std::time::Instant::now();
        let input_bytes = atom.get_byte_size();
        let alias_symbol = loop {
            let scope = NETWORK_SCALAR_ALIAS_SCOPE.fetch_add(1, Ordering::Relaxed);
            let name = format!("gammalooprs::evaluator_factor_{scope}");
            if get_symbol!(name.as_str()).is_none() {
                break symbol!(name.as_str());
            }
        };
        let (root, aliases) = atom.into_inner_with_aliases();
        // Exact parameter/alias keys and entire functions/powers are opaque.
        // Recursive extraction would also rewrite arguments inside definitions,
        // breaking parameter and function-tag lookup before aliases are resolved.
        let boundaries = (&builder.pairs)
            .into_iter()
            .flat_map(|pair| &pair.params)
            .chain(aliases.keys())
            .map(|key| key.as_view())
            .collect::<HashSet<_>>();
        let max_key_bytes = boundaries
            .iter()
            .map(|key| key.get_data().len())
            .max()
            .unwrap_or(0);
        let is_boundary = |view: AtomView<'_>| {
            view.get_data().len() <= max_key_bytes && boundaries.contains(&view)
        };
        let has_algebra = |view: AtomView<'_>| {
            let mut found = false;
            view.visitor(&mut |part| {
                found |= matches!(part, AtomView::Add(_) | AtomView::Mul(_) | AtomView::Pow(_));
                !found
            });
            found
        };
        let sensitive_keys = boundaries
            .iter()
            .copied()
            .filter(|key| has_algebra(*key))
            .collect::<HashSet<_>>();
        // FunctionMap enforces one tag count per head, including registrations
        // absent from reps. Unknown heads conservatively treat all args as tags.
        let tag_counts = builder
            .reps
            .iter()
            .filter_map(|entry| {
                entry
                    .lhs
                    .as_fun_view()
                    .map(|call| (call.get_symbol(), entry.tags.len()))
            })
            .collect::<HashMap<_, _>>();
        let is_factor = |view: AtomView<'_>| {
            matches!(view, AtomView::Fun(_) | AtomView::Pow(_))
                && !matches!(view, AtomView::Fun(call) if call.get_symbol() == Symbol::IF)
        };
        let mut counts = HashMap::<AtomView<'_>, usize>::new();
        for body in std::iter::once(&root).chain(aliases.values()) {
            body.visitor(&mut |view| {
                if is_boundary(view) {
                    return false;
                }
                if is_factor(view) {
                    *counts.entry(view).or_default() += 1;
                    return false;
                }
                true
            });
        }
        // Sort for stable handles, and store every selected body unchanged.
        let mut candidates = counts.into_iter().collect::<Vec<_>>();
        candidates.sort_unstable_by_key(|(view, _)| *view);
        let mut replacements = HashMap::new();
        for (view, count) in candidates {
            if count < 2
                || [
                    OrientationID::symbol(),
                    GS.theta,
                    GS.orientation_delta,
                    Symbol::IF,
                ]
                .into_iter()
                .any(|guard| view.contains_symbol(guard))
            {
                continue;
            }
            // Symbolica also Horners alias bodies. Preserve exact parameter/tag
            // keys, while allowing arithmetic in ordinary arguments, particularly
            // the OnShellEnergy invariant. Atomic momentum/index labels are safe.
            let mut changes_key = false;
            view.visitor(&mut |part| {
                changes_key |=
                    part.get_data().len() <= max_key_bytes && sensitive_keys.contains(&part);
                if let AtomView::Fun(call) = part {
                    let head = call.get_symbol();
                    let tags = tag_counts.get(&head).copied().unwrap_or_else(|| {
                        if head.is_builtin() {
                            0
                        } else {
                            call.get_nargs()
                        }
                    });
                    changes_key |= call.iter().take(tags).any(has_algebra);
                }
                !changes_key
            });
            if changes_key {
                continue;
            }
            let handle = function!(alias_symbol, replacements.len());
            // Include the stored definition and its key, not just root references.
            if view.get_byte_size().saturating_mul(count - 1)
                > handle.as_view().get_byte_size().saturating_mul(count + 1)
            {
                replacements.insert(view, handle);
            }
        }
        let rewrite = |body: &Atom| {
            body.replace_map(|view, _, out| {
                if is_boundary(view) || is_factor(view) {
                    out.set_from_view(
                        &replacements
                            .get(&view)
                            .map_or(view, |handle| handle.as_view()),
                    );
                }
            })
        };
        let mut shared = AliasedAtom::from(rewrite(&root));
        for (alias, body) in &aliases {
            shared.register_alias(alias.clone(), rewrite(body));
        }
        let aliases_created = replacements.len();
        for (body, handle) in replacements {
            shared.register_alias(handle, body.to_owned());
        }
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_stack_share_scalar_factors_done",
            input_bytes,
            result_bytes = shared.get_byte_size(),
            aliases_created,
            elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
            "Shared repeated scalar factors without hiding branch guards"
        );
        shared
    }

    fn parametrize_residue_map_selectors<'a>(
        atom: impl Into<AtomOrView<'a>>,
        selected_id: Atom,
    ) -> Atom {
        let atom = atom.into();
        if !atom.contains_symbol(OrientationID::symbol()) {
            return atom.into_owned();
        }
        atom.as_atom_view()
            .replace(function!(OrientationID::symbol(), W_.a_))
            .with(Symbol::IF.call_args([selected_id - Atom::var(W_.a_), Atom::Zero, Atom::one()]))
    }

    fn sum_residue_map_selectors<A: AtomCore>(atom: &A) -> Atom {
        atom.as_atom_view()
            .replace(function!(OrientationID::symbol(), W_.a_))
            .with(Atom::one())
    }

    pub(crate) fn generic_evaluator_count(&self) -> usize {
        let mut count = 1;
        if self.iterative.is_some() {
            count += 1;
        }
        if self.summed_function_map.is_some() {
            count += 1;
        }
        if self.summed.is_some() {
            count += 1;
        }
        count
    }

    pub(crate) fn production_orientation_ids(&self) -> &[OrientationID] {
        &self.production_orientation_ids
    }

    #[instrument(skip_all)]
    fn new_single_parametric(
        parametric_atoms: Vec<AliasedAtom>,
        param_builder: &ParamBuilder,
        orientations: &[EdgeVec<Orientation>],
        production_orientation_ids: &[OrientationID],
        dual_shape: &Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
    ) -> Result<GenericEvaluator> {
        let _progress_guard = crate::processes::enter_detailed_progress_span(
            "Generating Single Parametric Evaluator",
        );
        let parametric_atoms = parametric_atoms
            .into_iter()
            .map(|atom| {
                let map = |atom| {
                    GS.collect_orientation_if(Self::parametrize_residue_map_selectors(
                        atom,
                        Atom::var(GS.residue_map_id),
                    ))
                };
                let (root, aliases) = atom.into_inner_with_aliases();
                let mut mapped = AliasedAtom::from(map(root));
                for (alias, body) in aliases {
                    mapped.register_alias(alias, map(body));
                }
                mapped
            })
            .collect::<Vec<_>>();
        let guarded_dispatch = settings.cpe_iterations.is_none()
            && parametric_atoms.iter().any(|atom| {
                iter::once(atom.get_root())
                    .chain(atom.get_aliases().values())
                    .any(|body| {
                        body.contains_symbol(GS.residue_map_id) && body.contains_symbol(Symbol::IF)
                    })
            });
        let build = |atoms, compiler_settings: &EvaluatorSettings| {
            GenericEvaluator::new_from_builder(
                atoms,
                param_builder,
                dual_shape.clone(),
                compiler_settings.optimization_settings(),
                compiler_settings,
            )
        };
        if !guarded_dispatch {
            return build(parametric_atoms, settings);
        }

        let mut compiler_settings = *settings;
        compiler_settings.cpe_iterations = Some(0);
        let source_bytes = parametric_atoms
            .iter()
            .map(AliasedAtom::get_byte_size)
            .sum::<usize>();
        if dual_shape.is_some()
            || orientations.len() > GUARDED_CPE_MAX_ORIENTATIONS
            || source_bytes > GUARDED_CPE_MAX_SOURCE_BYTES
        {
            return build(parametric_atoms, &compiler_settings);
        }

        let baseline = build(parametric_atoms.clone(), &compiler_settings)?;
        let baseline_program = baseline
            .rational
            .as_ref()
            .expect("fresh evaluators retain their rational program")
            .export_instructions();
        if !DispatchWork::can_trial(&baseline_program) {
            return Ok(baseline);
        }
        compiler_settings.cpe_iterations = Some(GUARDED_CPE_PASSES);
        let trial_started = Instant::now();
        let candidate = build(parametric_atoms, &compiler_settings).context(
            "Bounded common-pair elimination failed after zero-pass construction succeeded",
        )?;
        let candidate_program = candidate
            .rational
            .as_ref()
            .expect("fresh evaluators retain their rational program")
            .export_instructions();
        let use_candidate = candidate_program.sub_evaluators.is_empty()
            && DispatchWork::new(&baseline_program).improves(
                &DispatchWork::new(&candidate_program),
                param_builder,
                orientations,
                production_orientation_ids,
            );
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "bounded_guarded_cpe",
            source_bytes,
            selected = use_candidate,
            trial_elapsed_ms = trial_started.elapsed().as_secs_f64() * 1000.0,
            before_instructions = baseline_program.instructions.len(),
            after_instructions = candidate_program.instructions.len(),
            "Bounded common-pair elimination for guarded dispatch"
        );
        if use_candidate {
            Ok(candidate)
        } else {
            Ok(baseline)
        }
    }

    #[instrument(skip_all)]
    fn new_iterative(
        parametric_atom: &[AliasedAtom],
        param_builder: &ParamBuilder,
        orientations: &[EdgeVec<Orientation>],
        production_orientation_ids: &[OrientationID],
        dual_shape: &Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
    ) -> Result<(GenericEvaluator, usize)> {
        let _progress_guard =
            crate::processes::enter_detailed_progress_span("Generating Iterative Evaluator");
        // Each output group contains one entry per generated orientation.

        Ok((
            GenericEvaluator::new_from_builder(
                parametric_atom.iter().flat_map(|atom| {
                    orientations.iter().zip(production_orientation_ids).map(
                        |(orientation, production_id)| {
                            // Select the complete residue-map entry before
                            // resolving its physical-direction metadata. An
                            // inactive entry may contain a selector-local
                            // inverse which becomes `0^-1` in another entry's
                            // physical sector; eliminating it afterwards is too
                            // late because Symbolica has already formed
                            // infinity.
                            // Each orientation is a separate output, so handles
                            // keep their names. Only bodies still reached after
                            // selection are specialized and retained.
                            let select = Self::residue_map_selector(orientation, *production_id);
                            let selected = Self::select_reachable(
                                atom,
                                |atom| GS.collect_orientation_if(select(atom)),
                                Atom::clone,
                            );
                            debug!(
                                "Selected iterative residue-map branch {}: {}",
                                production_id.0,
                                selected.log_print(Some(240))
                            );
                            selected
                        },
                    )
                }),
                param_builder,
                dual_shape.clone(),
                settings.optimization_settings(),
                settings,
            )?,
            orientations.len(),
        ))
    }

    #[instrument(skip_all)]
    fn new_summed_function_map(
        atoms: &[AliasedAtom],
        param_builder: &ParamBuilder,
        orientations: &[EdgeVec<Orientation>],
        production_orientation_ids: &[OrientationID],
        dual_shape: &Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
    ) -> Result<GenericEvaluator> {
        let _progress_guard = crate::processes::enter_detailed_progress_span(
            "Generating Summed Function Map Evaluator",
        );
        if orientations.is_empty() {
            return Err(eyre!(
                "summed function-map evaluator requires at least one residue-map orientation"
            ));
        }
        // Select each residue-map entry symbolically, as the summed evaluator
        // does, and keep it behind the argument-free alias integrand(i, map_id).
        // Passing the selector and signs as call arguments bound them only
        // during linearization, so no downstream call simplified and the
        // program grew by orders of magnitude before common-subexpression
        // elimination.
        let sum = atoms
            .iter()
            .enumerate()
            .map(|(i, atom)| {
                let mut summed = AliasedAtom::default();
                let mut calls = Vec::with_capacity(orientations.len());
                for (orientation, production_id) in
                    orientations.iter().zip(production_orientation_ids)
                {
                    let (root, aliases) =
                        Self::select_orientation(atom, orientation, *production_id)
                            .into_inner_with_aliases();
                    let call = FunctionBuilder::new(GS.integrand)
                        .add_arg(i)
                        .add_arg(production_id.0)
                        .finish();
                    summed.register_alias(call.clone(), root);
                    for (alias, body) in aliases {
                        summed.register_alias(alias, body);
                    }
                    calls.push(call);
                }
                summed.map_root(|_| Atom::add_many(calls))
            })
            .collect::<Vec<_>>();
        GenericEvaluator::new_from_builder(
            sum,
            param_builder,
            dual_shape.clone(),
            settings.optimization_settings(),
            settings,
        )
    }

    /// Bind every runtime orientation input after discarding inactive residue maps.
    fn residue_map_selector(
        orientation: &EdgeVec<Orientation>,
        production_id: OrientationID,
    ) -> impl Fn(&Atom) -> Atom + '_ {
        // GraphOrientation::select is a partial selector: undirected edges
        // are wildcards. A compiled evaluator instead binds those inputs to
        // zero, just like InputParams::set_orientation_values_impl.
        let undirected = orientation
            .iter()
            .filter(|(_, direction)| **direction == Orientation::Undirected)
            .map(|(edge, _)| Replacement::new(GS.sign(edge).to_pattern(), Atom::Zero))
            .collect::<Vec<_>>();
        move |atom| {
            let selected = orientation.select(production_id.select(atom));
            if undirected.is_empty() {
                selected
            } else {
                selected.replace_multiple(&undirected)
            }
        }
    }

    /// Specialize the selected alias DAG from its root. Alias handles remain
    /// opaque, and dependencies are discovered only after branch selection, so
    /// inactive scalar bodies never enter orientation substitution.
    fn select_orientation(
        atom: &AliasedAtom,
        orientation: &EdgeVec<Orientation>,
        production_id: OrientationID,
    ) -> AliasedAtom {
        Self::select_reachable(
            atom,
            Self::residue_map_selector(orientation, production_id),
            |alias| {
                let function = alias.as_fun_view().unwrap();
                FunctionBuilder::new(function.get_symbol())
                    .add_args(function.iter())
                    .add_arg(production_id.0)
                    .finish()
            },
        )
    }

    /// Apply `select` to the root and to each alias body reached from it after
    /// selection, renaming every reached handle with the injective `scope`.
    /// Unreached aliases are neither selected nor retained.
    fn select_reachable(
        atom: &AliasedAtom,
        select: impl Fn(&Atom) -> Atom,
        scope: impl Fn(&Atom) -> Atom,
    ) -> AliasedAtom {
        let aliases = atom.get_aliases();
        let max_handle_bytes = aliases
            .keys()
            .map(|handle| handle.as_view().get_data().len())
            .max()
            .unwrap_or(0);
        let mut renames = HashMap::<Atom, Atom>::new();
        let mut pending = Vec::new();
        let specialize =
            |expression: &Atom, renames: &mut HashMap<Atom, Atom>, pending: &mut Vec<Atom>| {
                select(expression).replace_map(|view, _, out| {
                    if view.get_data().len() <= max_handle_bytes
                        && let Some((alias, _)) = aliases.get_key_value(view.get_data())
                    {
                        let scoped = renames.entry(alias.clone()).or_insert_with(|| {
                            // Register before traversing the body: shared
                            // dependencies are visited once, including cycles.
                            pending.push(alias.clone());
                            scope(alias)
                        });
                        out.set_from_view(&scoped.as_view());
                    }
                })
            };
        let mut selected =
            AliasedAtom::from(specialize(atom.get_root(), &mut renames, &mut pending));
        while let Some(alias) = pending.pop() {
            let body = specialize(&aliases[&alias], &mut renames, &mut pending);
            selected.register_alias(renames[&alias].clone(), body);
        }
        selected
    }

    #[instrument(skip_all)]
    fn new_summed(
        atoms: &[AliasedAtom],
        param_builder: &ParamBuilder,
        orientations: &[EdgeVec<Orientation>],
        production_orientation_ids: &[OrientationID],
        dual_shape: &Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
    ) -> Result<GenericEvaluator> {
        let _progress_guard =
            crate::processes::enter_detailed_progress_span("Generating Summed Evaluator");
        // Atom addition preserves each selected branch's product factors and
        // cancels opposite branches before numerical evaluator construction.
        // Shared numerator bodies remain in the function map.
        let started = std::time::Instant::now();
        let mut selected_alias_bodies = 0;
        let sum = atoms
            .iter()
            .map(|atom| {
                orientations
                    .iter()
                    .zip(production_orientation_ids)
                    .map(|(orientation, production_id)| {
                        let selected = Self::select_orientation(atom, orientation, *production_id);
                        selected_alias_bodies += selected.get_aliases().len();
                        selected
                    })
                    .fold(AliasedAtom::default(), |acc, atom| {
                        acc.try_add(&atom).unwrap()
                    })
            })
            .collect::<Vec<_>>();
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_summed_orientation_selection_done",
            atom_count = atoms.len(), orientation_count = orientations.len(),
            candidate_alias_bodies = atoms.iter().map(|atom| atom.get_aliases().len()).sum::<usize>()
                * orientations.len().min(production_orientation_ids.len()),
            selected_alias_bodies,
            summed_aliases = sum.iter().map(|atom| atom.get_aliases().len()).sum::<usize>(),
            elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
            "Selected reachable scalar aliases before evaluator preparation"
        );

        GenericEvaluator::new_from_builder(
            sum,
            param_builder,
            dual_shape.clone(),
            settings.optimization_settings(),
            settings,
        )
    }
    pub fn new<A: AtomCore>(
        atoms: &[A],
        param_builder: &ParamBuilder,
        orientations: &[EdgeVec<Orientation>],
        dual_shape: Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
    ) -> Result<Self> {
        let production_orientation_ids = (0..orientations.len())
            .map(OrientationID)
            .collect::<Vec<_>>();
        Ok(Self::new_with_timings(
            atoms,
            param_builder,
            &[],
            orientations,
            &production_orientation_ids,
            dual_shape,
            settings,
        )?
        .0)
    }

    #[cfg(test)]
    pub(crate) fn new_explicit_sum_with_timings<A: AtomCore>(
        atoms: &[A],
        param_builder: &ParamBuilder,
        numerator_definitions: &[Arc<NumeratorDefinition>],
        dual_shape: Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
    ) -> Result<(Self, EvaluatorBuildTimings)> {
        Self::new_explicit_sum_with_timings_and_cache(
            atoms,
            param_builder,
            numerator_definitions,
            dual_shape,
            settings,
            None,
        )
    }

    pub(crate) fn new_explicit_sum_with_timings_and_cache<A: AtomCore>(
        atoms: &[A],
        param_builder: &ParamBuilder,
        numerator_definitions: &[Arc<NumeratorDefinition>],
        dual_shape: Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
        family_cache: Option<&mut PreparedNumeratorFamilyCache>,
    ) -> Result<(Self, EvaluatorBuildTimings)> {
        let mut direct_settings = *settings;
        direct_settings.iterative_orientation_optimization = false;
        direct_settings.summed_function_map = false;
        direct_settings.summed = false;

        let atoms = atoms
            .iter()
            .map(Self::sum_residue_map_selectors)
            .collect::<Vec<_>>();
        let (mut stack, timings) = Self::new_with_timings_and_cache(
            &atoms,
            param_builder,
            numerator_definitions,
            &[],
            &[],
            dual_shape,
            &direct_settings,
            family_cache,
        )?;
        stack.explicit_orientation_sum_only = true;
        Ok((stack, timings))
    }

    pub(crate) fn from_integrand_with_timings(
        integrand: &Atom,
        param_builder: &ParamBuilder,
        numerator_definitions: &[Arc<NumeratorDefinition>],
        representation: RepresentationMode,
        orientation_catalog: Option<(&[EdgeVec<Orientation>], &[OrientationID])>,
        dual_shape: Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
    ) -> Result<(Self, EvaluatorBuildTimings)> {
        Self::from_integrand_with_timings_and_cache(
            integrand,
            param_builder,
            numerator_definitions,
            representation,
            orientation_catalog,
            dual_shape,
            settings,
            None,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn from_integrand_with_timings_and_cache(
        integrand: &Atom,
        param_builder: &ParamBuilder,
        numerator_definitions: &[Arc<NumeratorDefinition>],
        representation: RepresentationMode,
        orientation_catalog: Option<(&[EdgeVec<Orientation>], &[OrientationID])>,
        dual_shape: Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
        family_cache: Option<&mut PreparedNumeratorFamilyCache>,
    ) -> Result<(Self, EvaluatorBuildTimings)> {
        if representation == RepresentationMode::Ltd {
            // LTD always executes the complete residue sum. A single internal
            // entry lets the existing evaluator layouts compile that expression
            // without exposing its physical residues as integration channels.
            let integrand = Self::sum_residue_map_selectors(integrand);
            let (mut stack, timings) = Self::new_with_timings_and_cache(
                &[integrand],
                param_builder,
                numerator_definitions,
                &[EdgeVec::from_iter(std::iter::empty::<Orientation>())],
                &[OrientationID(0)],
                dual_shape,
                settings,
                family_cache,
            )?;
            stack.explicit_orientation_sum_only = true;
            return Ok((stack, timings));
        }
        match orientation_catalog {
            Some((orientations, production_orientation_ids)) => Self::new_with_timings_and_cache(
                std::slice::from_ref(integrand),
                param_builder,
                numerator_definitions,
                orientations,
                production_orientation_ids,
                dual_shape,
                settings,
                family_cache,
            ),
            None => Self::new_explicit_sum_with_timings_and_cache(
                std::slice::from_ref(integrand),
                param_builder,
                numerator_definitions,
                dual_shape,
                settings,
                family_cache,
            ),
        }
    }

    fn preprocess_atom<A: AtomCore>(
        a: &A,
        atom_index: usize,
        settings: &EvaluatorSettings,
        alias_symbol: Symbol,
        tensor_map: Option<&ParsingTensorMap<'_>>,
    ) -> Result<AliasedAtom> {
        let admission_started = std::time::Instant::now();
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let tensor = SymbolicTensor::infer_indexed(cooking.try_cook(a.as_atom_view())?)?;
        crate::debug_tags!(#generation, #profile, #numerator, #compile, #summary;
            stage = "evaluator_stack_raw_root_admission",
            atom_index,
            input_bytes = a.as_atom_view().get_byte_size(),
            output_bytes = tensor.expression().as_view().get_byte_size(),
            elapsed_ms = admission_started.elapsed().as_secs_f64() * 1000.0,
            "Admitted scalar evaluator root before tensor preprocessing"
        );
        // Family calls have been replaced by their component shadows before
        // this boundary. Lower finite dots inside scalar arguments as well;
        // the component parser deliberately keeps those arguments opaque.
        let components_started = std::time::Instant::now();
        let tensor = tensor.expand_dots()?;
        crate::debug_tags!(#generation, #profile, #numerator, #compile, #summary;
            stage = "evaluator_stack_raw_root_scalar_components",
            atom_index,
            output_bytes = tensor.expression().as_view().get_byte_size(),
            elapsed_ms = components_started.elapsed().as_secs_f64() * 1000.0,
            "Lowered finite dot components in scalar evaluator arguments"
        );
        Self::preprocess_tensor(
            &tensor,
            atom_index,
            settings,
            tensor_map,
            None,
            |net, scalar_aliases, term_index, layout| {
                eyre::ensure!(
                    layout.order() == 0,
                    "scalar evaluator input retains {} tensor ports",
                    layout.order(),
                );
                let root = collect_compact_factors_within_budget(
                    match net.result_scalar()? {
                        ExecutionResult::One => Atom::num(1),
                        ExecutionResult::Zero => Atom::Zero,
                        ExecutionResult::Val(value) => value.into_owned(),
                    }
                    .as_view(),
                );
                let started = std::time::Instant::now();
                let input_bytes = root.as_view().get_byte_size();
                let (root, aliases) = net
                    .aliased_atom(scalar_aliases, root)
                    .into_inner_with_aliases();
                let mut handles = aliases.keys().cloned().collect::<Vec<_>>();
                handles.sort();
                let renames = handles
                    .into_iter()
                    .enumerate()
                    .map(|(index, handle)| {
                        (
                            handle,
                            function!(alias_symbol, atom_index, term_index, index),
                        )
                    })
                    .collect::<HashMap<_, _>>();
                // Larger subtrees cannot match a handle; avoid hashing
                // their complete serialized contents during renaming.
                let max_handle_bytes = renames
                    .keys()
                    .map(|handle| handle.as_view().get_data().len())
                    .max()
                    .unwrap_or(0);
                let map = |atom: Atom| {
                    if renames.is_empty() {
                        return atom;
                    }
                    atom.replace_map(|view, _, out| {
                        if view.get_data().len() <= max_handle_bytes
                            && let Some(scoped) = renames.get(view.get_data())
                        {
                            out.set_from_view(&scoped.as_view());
                        }
                    })
                };
                let mut retained = AliasedAtom::from(map(root));
                for (alias, body) in aliases {
                    // Spenso may store the entire scalar in a definition, leaving
                    // only a handle in the root. Collect each stored body before
                    // factor sharing, while singular factors are still visible.
                    let body = if body == alias {
                        body
                    } else {
                        map(collect_compact_factors_within_budget(body.as_view()))
                    };
                    retained.register_alias(renames[&alias].clone(), body);
                }
                crate::debug_tags!(#generation, #profile, #compile, #term, #summary;
                    stage = "evaluator_stack_parse_atom_alias_retention_done",
                    atom_index,
                    term_index,
                    input_bytes,
                    result_bytes = retained.get_byte_size(),
                    elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
                    "Evaluator timing milestone"
                );
                Ok(retained)
            },
        )
    }

    fn retain_component_scalar_alias(scalar: &Atom) -> bool {
        // Keep guards visible until they enclose the complete branch, including
        // neighboring inverses.
        scalar.as_view().get_byte_size() >= NETWORK_SCALAR_ALIAS_MIN_BYTES
            && [
                OrientationID::symbol(),
                GS.theta,
                GS.orientation_delta,
                Symbol::IF,
            ]
            .into_iter()
            .all(|selector| !scalar.contains_symbol(selector))
    }

    fn preprocess_tensor(
        a: &SymbolicTensor<IndexedStructure>,
        atom_index: usize,
        settings: &EvaluatorSettings,
        tensor_map: Option<&ParsingTensorMap<'_>>,
        boundaries: Option<&HashSet<AtomView<'_>>>,
        mut finish: impl FnMut(
            &ParsingNet,
            &ScalarAliases,
            usize,
            &CanonicalLayout,
        ) -> Result<AliasedAtom>,
    ) -> Result<AliasedAtom> {
        let atom_started = std::time::Instant::now();
        crate::debug_tags!(#generation, #profile, #compile, #term, #summary;
            stage = "evaluator_stack_parse_atom_start",
            atom_index,
            do_algebra = settings.do_algebra,
            "Evaluator timing milestone"
        );
        // The shared carrier owns admission and tensor identities. Physical
        // component indices are reversibly encoded only for that strict boundary.
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let input = if settings.do_algebra {
            a.clone()
        } else {
            a.with_produced_expression(a.expression().to_cof_dimension_invariants())?
        };
        let network_input = if settings.do_algebra {
            let simplified = input.simplify_algebra(&idenso::tensor::AlgebraSettings {
                color: Some(ColorSimplifySettings::default().with_cof_dimension_invariants()),
                gamma: Some(GammaSimplifySettings::default()),
                epsilon: true,
                ..Default::default()
            })?;
            // Algebra borrows its input, whose cached graph is no longer needed.
            drop(input);
            let completion_started = std::time::Instant::now();
            let contracted = simplified.contract(idenso::tensor::ContractSettings {
                collect_chains: false,
                collect_traces: false,
                ..Default::default()
            })?;
            crate::debug_tags!(#generation, #profile, #compile, #summary;
                stage = "evaluator_post_algebra_contraction",
                atom_index,
                certified_complete = simplified.contraction_complete(),
                expression_changed = contracted.expression() != simplified.expression(),
                elapsed_ms = completion_started.elapsed().as_secs_f64() * 1000.0,
                "Completed evaluator structural contraction"
            );
            contracted
        } else {
            input
        };
        crate::debug_tags!(#generation, #profile, #compile, #term, #summary;
            stage = "evaluator_stack_parse_atom_normalization_done",
            atom_index,
            elapsed_ms = atom_started.elapsed().as_secs_f64() * 1000.0,
            "Admitted evaluator tensor input"
        );
        // Contraction copies each intermediate component into every result
        // component it contributes to, so nested factorized sums grow as trees.
        // Store oversized components once as aliases, unless pattern replacement
        // must see lexically complete bodies. Evaluator inputs stay visible.
        let max_boundary_bytes = boundaries
            .and_then(|keys| keys.iter().map(|key| key.get_data().len()).max())
            .unwrap_or(0);
        let should_alias = |component: &Atom| {
            Self::retain_component_scalar_alias(component)
                && boundaries.is_none_or(|keys| {
                    let view = component.as_view();
                    view.get_data().len() > max_boundary_bytes || !keys.contains(&view)
                })
        };
        let execute = |net: &mut ParsingNet, aliases: &mut ScalarAliases| -> Result<()> {
            let lib = TENSORLIB.read().unwrap();
            macro_rules! run {
                ($execution_strategy:ty, $contraction_strategy:ty) => {
                    if settings.do_fn_map_replacements {
                        net.execute::<$execution_strategy, $contraction_strategy, _, _, _>(
                            lib.deref(),
                            FUN_LIB.deref(),
                        )
                    } else {
                        net.execute_with_component_aliasing::<
                                                $execution_strategy,
                                                $contraction_strategy,
                                                _,
                                                _,
                                                _,
                                                _,
                                            >(
                                                lib.deref(),
                                                FUN_LIB.deref(),
                                                aliases,
                                                COMPONENT_ALIAS_MIN_TENSOR_BYTES,
                                                NETWORK_SCALAR_ALIAS_MIN_BYTES,
                                                &should_alias,
                                            )
                    }
                };
            }
            macro_rules! execute_min_result_rank {
                ($execution_strategy:ty) => {
                    match settings.tensor_network_contraction_order {
                        TensorNetworkContractionOrder::IntermediateCost => {
                            run!($execution_strategy, MinIntermediateCost)
                        }
                        TensorNetworkContractionOrder::SparseAtomAware => {
                            run!($execution_strategy, MinResultRank)
                        }
                        TensorNetworkContractionOrder::AtomAware => run!(
                            $execution_strategy,
                            MinResultRankWith<{ PAIR_SCORE_ATOM_AWARE }, { DEFAULT_EXACT_JOIN_LIMIT }>
                        ),
                        TensorNetworkContractionOrder::ResultRankOnly => run!(
                            $execution_strategy,
                            MinResultRankWith<
                                { PAIR_SCORE_RESULT_RANK_ONLY },
                                { DEFAULT_EXACT_JOIN_LIMIT },
                            >
                        ),
                        TensorNetworkContractionOrder::EntryAware => run!(
                            $execution_strategy,
                            MinResultRankWith<{ PAIR_SCORE_ENTRY_AWARE }, { DEFAULT_EXACT_JOIN_LIMIT }>
                        ),
                    }
                };
            }

            match settings.spenso_execution_mode {
                (ExecutionMode::Sequential, ContractionMode::SmallestDegree) => {
                    run!(Sequential, SmallestDegree)?;
                }
                (ExecutionMode::Sequential, ContractionMode::MinResultRank) => {
                    execute_min_result_rank!(Sequential)?;
                }
                (ExecutionMode::SequentialRef, ContractionMode::SmallestDegree) => {
                    run!(SequentialRef, SmallestDegree)?;
                }
                (ExecutionMode::SequentialRef, ContractionMode::MinResultRank) => {
                    execute_min_result_rank!(SequentialRef)?;
                }
                (ExecutionMode::SequentialExtract, ContractionMode::SmallestDegree) => {
                    run!(SequentialExtract, SmallestDegree)?;
                }
                (ExecutionMode::SequentialExtract, ContractionMode::MinResultRank) => {
                    execute_min_result_rank!(SequentialExtract)?;
                }
                _ => {
                    run!(Sequential, SmallestDegree)?;
                }
            }

            run!(SequentialRef, SmallestDegree)?;

            Ok(())
        };

        let parse_settings = ParseSettings {
            shorthand_parsing: ShorthandParsing::Expand {
                schoonschip: SchoonschipExpansionMode {
                    inner_products: false,
                    expand_schoonship: true,
                    expand_inside_chains: true,
                },
                trace: true,
                chain: true,
            },
            ..Default::default()
        };
        // Retain the checked carrier until the component library owns its ports.
        // Energy surfaces are scalar functions; their lowering preserves the interface.
        let network_input = if network_input.expression().contains_symbol(GS.esurface) {
            network_input
                .with_produced_expression(GS.lower_esurfaces(network_input.expression()))?
        } else {
            network_input
        };
        let net: Canonicalized<ParsingNet> = network_input.into_network(
            TENSORLIB.read().unwrap().deref(),
            FUN_LIB.deref(),
            &parse_settings,
            Some(&cooking),
        )?;
        let (net, layout) = net.into_parts();
        let mut net = net.map_result(Ok::<_, eyre::Report>, |tensor| match tensor_map {
            Some(map) => map(tensor),
            None => Ok(tensor),
        })?;
        // Component-network scalar storage remains independent of symbolic
        // tensor reduction. The finishers scope those scalar references once.
        let term_index = 0;
        let mut scalar_aliases =
            net.alias_scalar_refs(|_, scalar| Self::retain_component_scalar_alias(scalar));
        let closed_sum_boundaries = net.graph.contract_ready_sum_boundaries();
        crate::debug_tags!(#generation, #profile, #compile, #term, #summary;
            stage = "evaluator_stack_parse_atom_tensor_boundaries_done",
            atom_index,
            term_index,
            closed_sum_boundaries,
            elapsed_ms = atom_started.elapsed().as_secs_f64() * 1000.0,
            "Prepared finite tensor contractions through retained sums"
        );
        execute(&mut net, &mut scalar_aliases)?;
        let result = finish(&net, &scalar_aliases, term_index, &layout).map_err(|error| {
            error.with_note(|| format!("Network looks like: {}", net.dot_pretty()))
        });
        crate::debug_tags!(#generation, #profile, #compile, #term, #summary;
            stage = "evaluator_stack_parse_atom_done",
            atom_index,
            success = result.is_ok(),
            intermediate_component_aliases = scalar_aliases.component_aliases(),
            result_bytes = result.as_ref().map_or(0, AliasedAtom::get_byte_size),
            elapsed_ms = atom_started.elapsed().as_secs_f64() * 1000.0,
            "Evaluator timing milestone"
        );
        result
    }

    /// Pull open color basis tensors out of numerator family definitions so each
    /// family retains only its Lorentz/spinor/scalar ports, then simplify pure
    /// color tensor products symbolically across the outer atoms before Spenso.
    #[allow(clippy::type_complexity)]
    fn factor_color_from_numerator_families(
        atoms: Vec<Atom>,
        definitions: &[Arc<NumeratorDefinition>],
        param_builder: &ParamBuilder,
        families: &mut HashMap<(Symbol, Vec<Atom>), usize>,
        tag_counts: &mut HashMap<Symbol, usize>,
        color_factored_symbol: Symbol,
        color_index_prefix: &str,
    ) -> Result<(Vec<Atom>, Vec<Arc<NumeratorDefinition>>)> {
        let filter = color_collect_filter();
        let mut new_definitions = definitions.to_vec();
        // Per original family_index: None = unchanged; Some(terms) = replacement
        // sum of `(color_expr, color_interface, Option<(new_lhs, formal_args)>, Option<scalar_const>)`.
        type ColorReplacementTerm = (Atom, Vec<Atom>, Option<(Atom, Vec<Atom>)>, Option<Atom>);
        let mut replacements: HashMap<usize, Vec<ColorReplacementTerm>> = HashMap::new();
        let mut factored_families = 0usize;

        for (family_index, definition) in definitions.iter().enumerate() {
            let slots = definition.rhs.structure().logical_slots();
            if !slots.iter().any(|slot| is_color_rep(slot.rep_name())) {
                continue;
            }
            let formal_args = definition
                .args
                .iter()
                .cloned()
                .map(Atom::from)
                .collect::<Vec<_>>();
            let captured = formal_args.iter().any(|formal| {
                param_builder
                    .reps
                    .iter()
                    .any(|entry| entry.rhs.contains(formal))
            });
            let mut parameterized_slot = slots.iter().any(|slot| {
                let slot_atom = slot.to_atom();
                formal_args.iter().any(|formal| slot_atom.contains(formal))
            });
            if !parameterized_slot {
                definition.rhs.expression().visitor(&mut |part| {
                    if Slot::<LibraryRep, Aind>::try_from(part).is_ok() {
                        parameterized_slot |=
                            formal_args.iter().any(|formal| part.contains(formal));
                    }
                    !parameterized_slot
                });
            }
            if captured || parameterized_slot {
                continue;
            }
            let simplified = definition.rhs.simplify_algebra(&AlgebraSettings {
                color: Some(ColorSimplifySettings::default().with_cof_dimension_invariants()),
                contract: AlgebraContraction::None,
                ..Default::default()
            })?;
            let rows = simplified.coefficient_list(filter)?;
            if rows.len() > MAX_COLOR_FACTOR_TERMS {
                continue;
            }
            let valid = rows.iter().all(|(color_part, rem_part)| {
                let color_slots_ok = color_part
                    .structure()
                    .logical_slots()
                    .iter()
                    .all(|slot| is_color_rep(slot.rep_name()));
                let rem_slots_ok = rem_part
                    .structure()
                    .logical_slots()
                    .iter()
                    .all(|slot| !is_color_rep(slot.rep_name()));
                let color_formal_free = formal_args
                    .iter()
                    .all(|formal| !color_part.expression().contains(formal));
                let chain_ok = color_part
                    .expression()
                    .validate_chain_like_nesting()
                    .is_ok();
                color_slots_ok && rem_slots_ok && color_formal_free && chain_ok
            });
            if !valid {
                continue;
            }

            let mut terms = Vec::with_capacity(rows.len());
            for (term_idx, (color_part, rem_part)) in rows.into_iter().enumerate() {
                if color_part.is_zero() || rem_part.is_zero() {
                    continue;
                }
                let color_interface = color_part
                    .structure()
                    .logical_slots()
                    .into_iter()
                    .map(|slot| slot.to_atom())
                    .collect::<Vec<_>>();
                let color_expr = color_part.into_expression();
                let rem_is_const_scalar = rem_part.is_scalar()
                    && formal_args
                        .iter()
                        .all(|formal| !rem_part.expression().contains(formal));
                if rem_is_const_scalar {
                    terms.push((
                        color_expr,
                        color_interface,
                        None,
                        Some(rem_part.into_expression()),
                    ));
                } else {
                    let tags = vec![Atom::num(family_index), Atom::num(term_idx)];
                    let lhs = FunctionBuilder::new(color_factored_symbol)
                        .add_args(&tags)
                        .add_args(&formal_args)
                        .finish();
                    let new_index = new_definitions.len();
                    families.insert((color_factored_symbol, tags.clone()), new_index);
                    tag_counts.insert(color_factored_symbol, tags.len());
                    new_definitions.push(Arc::new(FnMapEntry {
                        inlining: definition.inlining,
                        is_alias: definition.is_alias,
                        lhs: lhs.clone(),
                        rhs: rem_part,
                        tags,
                        args: definition.args.clone(),
                    }));
                    terms.push((
                        color_expr,
                        color_interface,
                        Some((lhs, formal_args.clone())),
                        None,
                    ));
                }
            }
            replacements.insert(family_index, terms);
            factored_families += 1;
        }

        if replacements.is_empty() {
            return Ok((atoms, new_definitions));
        }

        let mut next_private_index = 0usize;
        let rewritten_atoms = atoms
            .into_iter()
            .map(|atom| {
                atom.replace_map(|view, _, out| {
                    let AtomView::Fun(call) = view else {
                        return;
                    };
                    let Some(&tag_count) = tag_counts.get(&call.get_symbol()) else {
                        return;
                    };
                    let tags = call
                        .iter()
                        .take(tag_count)
                        .map(|arg| arg.to_owned())
                        .collect();
                    let Some(&family_index) = families.get(&(call.get_symbol(), tags)) else {
                        return;
                    };
                    let Some(terms) = replacements.get(&family_index) else {
                        return;
                    };
                    if call.get_nargs() != tag_count + definitions[family_index].args.len() {
                        return;
                    }
                    if terms.is_empty() {
                        **out = Atom::Zero;
                        return;
                    }
                    let call_args = call
                        .iter()
                        .skip(tag_count)
                        .map(|arg| arg.to_owned())
                        .collect::<Vec<_>>();
                    let mut sum_terms = Vec::with_capacity(terms.len());
                    for (color_expr, color_interface, rem_call, rem_const) in terms {
                        let color_freshened = freshen_private_indices(
                            color_expr,
                            color_interface,
                            color_index_prefix,
                            &mut next_private_index,
                        );
                        let rem = match (rem_call, rem_const) {
                            (Some((new_lhs, formals)), _) => {
                                if formals.is_empty() {
                                    new_lhs.clone()
                                } else {
                                    new_lhs.replace_multiple(formals.iter().zip(&call_args).map(
                                        |(formal, arg)| {
                                            Replacement::new(formal.to_pattern(), arg.clone())
                                        },
                                    ))
                                }
                            }
                            (None, Some(scalar)) => scalar.clone(),
                            (None, None) => Atom::one(),
                        };
                        sum_terms.push(color_freshened * rem);
                    }
                    **out = Atom::add_many(sum_terms);
                })
            })
            .collect::<Vec<_>>();

        let simplified_atoms = Self::simplify_pure_color_products(rewritten_atoms, tag_counts);

        crate::debug_tags!(#generation, #profile, #summary;
            stage = "evaluator_stack_color_factored",
            supplied_families = definitions.len(),
            factored_families,
            total_definitions = new_definitions.len(),
            "Factored color tensors out of open numerator families"
        );

        Ok((simplified_atoms, new_definitions))
    }

    /// Factor common pure-color tensors out of additive sums and simplify
    /// pure-color tensor products symbolically (collapsing closed color loops
    /// to rational invariants before Spenso ever sees the outer expression).
    fn simplify_pure_color_products(
        atoms: Vec<Atom>,
        tag_counts: &HashMap<Symbol, usize>,
    ) -> Vec<Atom> {
        let color_filter = color_collect_filter();
        let is_pure_color_factor = |view: AtomView<'_>| -> bool {
            if !color_filter.matches(view) {
                return false;
            }
            let mut has_color = false;
            let mut valid = true;
            view.visitor(&mut |part| {
                if !valid {
                    return false;
                }
                if let Ok(slot) = Slot::<LibraryRep, Aind>::try_from(part) {
                    if is_color_rep(slot.rep_name()) {
                        has_color = true;
                        return false;
                    } else {
                        valid = false;
                        return false;
                    }
                }
                if let Ok(rep) = Representation::<LibraryRep>::try_from(part) {
                    if is_color_rep(rep.rep) {
                        has_color = true;
                        return false;
                    } else {
                        valid = false;
                        return false;
                    }
                }
                if let AtomView::Fun(fun) = part {
                    let sym = fun.get_symbol();
                    if tag_counts.contains_key(&sym)
                        || [
                            OrientationID::symbol(),
                            GS.theta,
                            GS.orientation_delta,
                            Symbol::IF,
                        ]
                        .contains(&sym)
                    {
                        valid = false;
                        return false;
                    }
                }
                true
            });
            valid && has_color
        };

        let mut color_cache = HashMap::<Atom, Atom>::new();
        let mut simplify_color_atom = |color_prod: Atom| -> Atom {
            if let Some(cached) = color_cache.get(&color_prod) {
                return cached.clone();
            }
            let simplified = SymbolicTensor::infer_indexed(color_prod.clone())
                .and_then(|tensor| {
                    tensor
                        .simplify_algebra(&AlgebraSettings {
                            color: Some(
                                ColorSimplifySettings::default().with_cof_dimension_invariants(),
                            ),
                            contract: AlgebraContraction::None,
                            ..Default::default()
                        })?
                        .contract(ContractSettings {
                            collect_chains: false,
                            collect_traces: false,
                            ..Default::default()
                        })
                })
                .map(|tensor| tensor.into_expression())
                .unwrap_or_else(|_| color_prod.clone());
            color_cache.insert(color_prod, simplified.clone());
            simplified
        };

        fn split_mul_color(
            view: AtomView<'_>,
            is_pure_color: &dyn Fn(AtomView<'_>) -> bool,
        ) -> (Vec<Atom>, Vec<Atom>) {
            let mut color = Vec::new();
            let mut rest = Vec::new();
            let mut stack = vec![view];
            while let Some(node) = stack.pop() {
                if let AtomView::Mul(prod) = node {
                    for factor in prod {
                        stack.push(factor);
                    }
                } else if is_pure_color(node) {
                    color.push(node.to_owned());
                } else {
                    rest.push(node.to_owned());
                }
            }
            color.sort();
            (color, rest)
        }

        fn walk(
            view: AtomView<'_>,
            color_filter: &TensorCollectFilter<3>,
            is_pure_color: &dyn Fn(AtomView<'_>) -> bool,
            simplify_color: &mut dyn FnMut(Atom) -> Atom,
        ) -> Atom {
            if !color_filter.matches(view) {
                return view.to_owned();
            }
            match view {
                AtomView::Add(sum) => {
                    let terms = sum
                        .iter()
                        .map(|t| walk(t, color_filter, is_pure_color, simplify_color))
                        .collect::<Vec<_>>();
                    let mut groups = std::collections::BTreeMap::<Vec<Atom>, Vec<Atom>>::new();
                    let mut passthrough = Vec::new();
                    for term in terms {
                        let (color, rest) = split_mul_color(term.as_view(), is_pure_color);
                        if color.is_empty() {
                            passthrough.push(term);
                        } else {
                            let rest_atom = if rest.is_empty() {
                                Atom::one()
                            } else {
                                Atom::mul_many(rest)
                            };
                            groups.entry(color).or_default().push(rest_atom);
                        }
                    }
                    for (color, rest_terms) in groups {
                        let rest_sum = Atom::add_many(rest_terms);
                        if !rest_sum.is_zero() {
                            let color_atom = simplify_color(Atom::mul_many(color));
                            if !color_atom.is_zero() {
                                passthrough.push(color_atom * rest_sum);
                            }
                        }
                    }
                    Atom::add_many(passthrough)
                }
                AtomView::Mul(prod) => {
                    let lowered = prod
                        .iter()
                        .map(|f| walk(f, color_filter, is_pure_color, simplify_color))
                        .collect::<Vec<_>>();
                    let mut color = Vec::new();
                    let mut rest = Vec::new();
                    for factor in lowered {
                        let (c, r) = split_mul_color(factor.as_view(), is_pure_color);
                        color.extend(c);
                        rest.extend(r);
                    }
                    if color.is_empty() {
                        return Atom::mul_many(rest);
                    }
                    // If a small additive color-basis sum (from m >= 2 basis
                    // structures) sits alongside a pure color factor, distribute
                    // ONLY the pure color factor across that sum so each color
                    // contraction collapses symbolically.
                    if let Some(add_pos) = rest.iter().position(|f| {
                        let AtomView::Add(sum) = f.as_view() else {
                            return false;
                        };
                        sum.get_nargs() <= MAX_COLOR_FACTOR_TERMS
                            && sum
                                .iter()
                                .all(|term| !split_mul_color(term, is_pure_color).0.is_empty())
                    }) {
                        let add_factor = rest.remove(add_pos);
                        let color_atom = Atom::mul_many(color);
                        let AtomView::Add(sum) = add_factor.as_view() else {
                            unreachable!()
                        };
                        let distributed = sum
                            .iter()
                            .map(|term| {
                                let product = &color_atom * term.to_owned();
                                walk(
                                    product.as_view(),
                                    color_filter,
                                    is_pure_color,
                                    simplify_color,
                                )
                            })
                            .collect::<Vec<_>>();
                        let collapsed = Atom::add_many(distributed);
                        if collapsed.is_zero() {
                            return Atom::Zero;
                        }
                        rest.push(collapsed);
                        return Atom::mul_many(rest);
                    }
                    color.sort();
                    let simplified_color = simplify_color(Atom::mul_many(color));
                    if simplified_color.is_zero() {
                        return Atom::Zero;
                    }
                    if simplified_color != Atom::one() {
                        rest.push(simplified_color);
                    }
                    if rest.is_empty() {
                        Atom::one()
                    } else {
                        Atom::mul_many(rest)
                    }
                }
                AtomView::Fun(call) if call.get_symbol() == Symbol::IF => {
                    let args = call
                        .iter()
                        .map(|a| walk(a, color_filter, is_pure_color, simplify_color))
                        .collect::<Vec<_>>();
                    Symbol::IF.call_args(args)
                }
                _ => view.to_owned(),
            }
        }

        atoms
            .into_iter()
            .map(|atom| {
                walk(
                    atom.as_view(),
                    &color_filter,
                    &is_pure_color_factor,
                    &mut simplify_color_atom,
                )
            })
            .collect()
    }

    /// Split large open-index multiplicative numerator families (such as a
    /// 4-bispinor disjoint-wood cograph `resnum`) into independent tensor
    /// sub-families with strictly smaller open interfaces and restricted formal
    /// argument sets.
    ///
    /// Tier 1 splits exact index-disjoint connected components (e.g. two
    /// disconnected 16-component `bis(4) x bis(4)` blocks inside a 256-component
    /// cograph numerator) with zero bridge indices.
    /// Tier 2 falls back to splitting a single >64-component family across
    /// strictly internal Lorentz (`mink`/`lorentz`) propagator bridges when every
    /// resulting block fits within `MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS`.
    /// Tier 3, selected by [`NumeratorFamilySplit::FormalSupport`], splits any
    /// remaining family, closed ones included, by the sign formals its factors
    /// depend on (see [`FormalSupportFactors::split`]). Its classes are named
    /// with `formal_support_symbol`, so their components can be inlined jointly.
    #[allow(clippy::type_complexity, clippy::too_many_arguments)]
    fn factor_disconnected_tensor_families(
        atoms: Vec<Atom>,
        definitions: &[Arc<NumeratorDefinition>],
        param_builder: &ParamBuilder,
        families: &mut HashMap<(Symbol, Vec<Atom>), usize>,
        tag_counts: &mut HashMap<Symbol, usize>,
        split_symbol: Symbol,
        split_rule: NumeratorFamilySplit,
        formal_support_symbol: Symbol,
    ) -> Result<(Vec<Atom>, Vec<Arc<NumeratorDefinition>>)> {
        let formal_support = split_rule == NumeratorFamilySplit::FormalSupport;
        let mut survey = FamilyCallSurvey::new(definitions, families, tag_counts, formal_support);
        for atom in &atoms {
            survey.visit(atom.as_view());
        }
        let FamilyCallSurvey {
            referenced,
            call_tuples,
            blocked_from_bridge_split,
            slots: mut all_atom_and_external_slots,
            ..
        } = survey;
        for definition in definitions {
            for slot in definition.rhs.structure().logical_slots() {
                all_atom_and_external_slots.insert((slot.rep_name().base(), slot.aind()));
            }
        }

        let collect_factor_slots = |view: AtomView<'_>| -> Vec<
            Slot<LibraryRep, spenso::structure::abstract_index::AbstractIndex>,
        > {
            let mut out = Vec::new();
            view.visitor(&mut |part| {
                if let Ok(slot) =
                    Slot::<LibraryRep, spenso::structure::abstract_index::AbstractIndex>::try_from(
                        part,
                    )
                {
                    out.push(slot);
                    false
                } else if let AtomView::Fun(function) = part
                    && !part.is_tensorial(StrictTensorFilter::Tagged)
                    && ![*SYM, *ANTISYM, *CYCLIC].contains(&function.get_symbol())
                {
                    false
                } else {
                    true
                }
            });
            out
        };

        // Per split family_index: (outer_prefix_expr_in_formals, formal_args, Vec<(new_lhs, comp_formal_positions)>)
        type SplitReplacement = (Atom, Vec<Atom>, Vec<(Atom, Vec<usize>)>);
        let mut new_definitions = definitions.to_vec();
        let mut replacements: HashMap<usize, SplitReplacement> = HashMap::new();
        let mut split_families = 0usize;
        let bridge_index_prefix = format!("{}_bridge", formal_support_symbol.get_name());
        let mut next_bridge_index = 0usize;

        for (family_index, definition) in definitions.iter().enumerate() {
            if !referenced.contains(&family_index) {
                continue;
            }
            let Some(orig_dim) = open_interface_component_count(&definition.rhs) else {
                continue;
            };
            // Tiers 1 and 2 split large open interfaces; Tier 3 applies at any size.
            let interface_split = orig_dim > 16;
            if !interface_split && !formal_support {
                continue;
            }
            let AtomView::Mul(prod) = definition.rhs.expression().as_view() else {
                if orig_dim > MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS {
                    crate::debug_tags!(#generation, #profile, #summary;
                        stage = "evaluator_stack_large_family_unsplit",
                        family_index,
                        orig_dim,
                        reason = "not_mul",
                        "Large open numerator family remained unsplit"
                    );
                }
                continue;
            };
            let factors = prod.iter().collect::<Vec<_>>();
            if factors.len() < 2 {
                continue;
            }
            let formal_args = definition
                .args
                .iter()
                .cloned()
                .map(Atom::from)
                .collect::<Vec<_>>();
            let captured = formal_args.iter().any(|formal| {
                param_builder
                    .reps
                    .iter()
                    .any(|entry| entry.rhs.contains(formal))
            });
            let orig_slots = definition.rhs.structure().logical_slots();
            let mut parameterized_slot = orig_slots.iter().any(|slot| {
                let slot_atom = slot.to_atom();
                formal_args.iter().any(|formal| slot_atom.contains(formal))
            });
            if !parameterized_slot {
                definition.rhs.expression().visitor(&mut |part| {
                    if Slot::<LibraryRep, Aind>::try_from(part).is_ok() {
                        parameterized_slot |=
                            formal_args.iter().any(|formal| part.contains(formal));
                    }
                    !parameterized_slot
                });
            }
            if captured || parameterized_slot {
                continue;
            }

            let orig_ext_keys = orig_slots
                .iter()
                .map(|s| (s.rep_name().base(), s.aind()))
                .collect::<HashSet<_>>();

            let factor_slots = factors
                .iter()
                .map(|&f| collect_factor_slots(f))
                .collect::<Vec<_>>();
            let mut scalar_factors = Vec::new();
            let mut tensor_indices = Vec::new();
            for (idx, slots) in factor_slots.iter().enumerate() {
                if slots.is_empty() {
                    scalar_factors.push(factors[idx].to_owned());
                } else {
                    tensor_indices.push(idx);
                }
            }
            if tensor_indices.len() < 2 {
                continue;
            }

            // Tier 1: exact index-disjoint connected components.
            let mut dsu = DisjointSet::new(tensor_indices.len());
            let mut slot_owner = HashMap::<
                (LibraryRep, spenso::structure::abstract_index::AbstractIndex),
                usize,
            >::new();
            for (local_i, &factor_idx) in tensor_indices.iter().enumerate() {
                for slot in &factor_slots[factor_idx] {
                    let key = (slot.rep_name().base(), slot.aind());
                    if let Some(&prev) = slot_owner.get(&key) {
                        dsu.union(prev, local_i);
                    } else {
                        slot_owner.insert(key, local_i);
                    }
                }
            }
            let mut groups_map = std::collections::BTreeMap::<usize, Vec<usize>>::new();
            for (local_i, &factor_idx) in tensor_indices.iter().enumerate() {
                let root = dsu.find(local_i);
                groups_map.entry(root).or_default().push(factor_idx);
            }

            let mut chosen: Option<(Vec<Atom>, Vec<SymbolicTensor<IndexedStructure>>)> = None;

            if interface_split && groups_map.len() >= 2 {
                let mut comp_tensors = Vec::with_capacity(groups_map.len());
                let mut valid = true;
                let mut total_ext_slots = 0usize;
                for idxs in groups_map.values() {
                    let expr = Atom::mul_many(idxs.iter().map(|&i| factors[i].to_owned()));
                    if expr.validate_chain_like_nesting().is_err() {
                        valid = false;
                        break;
                    }
                    let Ok(tensor) = SymbolicTensor::infer_indexed(expr) else {
                        valid = false;
                        break;
                    };
                    let Some(dim) = open_interface_component_count(&tensor) else {
                        valid = false;
                        break;
                    };
                    if dim >= orig_dim {
                        valid = false;
                        break;
                    }
                    let cslots = tensor.structure().logical_slots();
                    if !cslots
                        .iter()
                        .all(|s| orig_ext_keys.contains(&(s.rep_name().base(), s.aind())))
                    {
                        valid = false;
                        break;
                    }
                    total_ext_slots += cslots.len();
                    comp_tensors.push(tensor);
                }
                if valid && total_ext_slots == orig_slots.len() {
                    chosen = Some((Vec::new(), comp_tensors));
                }
            }

            // Tier 2: Lorentz-only bridge split when a single connected component
            // still exceeds `MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS`.
            let mut tier2_debug_reason: Option<&'static str> = None;
            let mut tier2_groups_count = 0usize;
            if chosen.is_none() && orig_dim > MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS {
                if blocked_from_bridge_split.contains(&family_index) {
                    tier2_debug_reason = Some("blocked_from_bridge_split");
                } else {
                    let unique_slot_keys = |slots: &[Slot<
                        LibraryRep,
                        spenso::structure::abstract_index::AbstractIndex,
                    >]|
                     -> Vec<(
                        LibraryRep,
                        spenso::structure::abstract_index::AbstractIndex,
                        bool,
                    )> {
                        let mut seen = HashSet::new();
                        let mut out = Vec::new();
                        for s in slots {
                            let key = (s.rep_name().base(), s.aind());
                            if seen.insert(key) {
                                out.push((key.0, key.1, is_lorentz_rep(s.rep_name())));
                            }
                        }
                        out
                    };
                    let mut bridge_metric_indices = Vec::new();
                    let mut chain_indices = Vec::new();
                    for &factor_idx in &tensor_indices {
                        let uslots = unique_slot_keys(&factor_slots[factor_idx]);
                        let has_non_lorentz = uslots.iter().any(|&(_, _, is_lor)| !is_lor);
                        let has_formal = formal_args
                            .iter()
                            .any(|formal| factors[factor_idx].contains(formal));
                        if !has_non_lorentz && !has_formal && uslots.len() == 2 {
                            bridge_metric_indices.push(factor_idx);
                        } else {
                            chain_indices.push(factor_idx);
                        }
                    }
                    if chain_indices.len() >= 2 {
                        let mut ldsu = DisjointSet::new(chain_indices.len());
                        let mut non_lorentz_owner = HashMap::<
                            (LibraryRep, spenso::structure::abstract_index::AbstractIndex),
                            usize,
                        >::new();
                        let mut lorentz_owners = HashMap::<
                            (LibraryRep, spenso::structure::abstract_index::AbstractIndex),
                            Vec<(usize, bool)>,
                        >::new();
                        for (local_i, &factor_idx) in chain_indices.iter().enumerate() {
                            let uslots = unique_slot_keys(&factor_slots[factor_idx]);
                            let has_non_lorentz = uslots.iter().any(|&(_, _, is_lor)| !is_lor);
                            // Only attach 1-slot pure-Lorentz vectors (e.g. Q(e, mu))
                            // to the chain sharing their Lorentz index; leave 2+ slot
                            // pure-Lorentz propagators/vertices as independent blocks
                            // so they do not fuse separate spinor chains back together.
                            let is_attachable_vector = !has_non_lorentz && uslots.len() == 1;
                            for (rep_base, aind, is_lor) in uslots {
                                let key = (rep_base, aind);
                                if !is_lor {
                                    if let Some(&prev) = non_lorentz_owner.get(&key) {
                                        ldsu.union(prev, local_i);
                                    } else {
                                        non_lorentz_owner.insert(key, local_i);
                                    }
                                } else {
                                    lorentz_owners
                                        .entry(key)
                                        .or_default()
                                        .push((local_i, is_attachable_vector));
                                }
                            }
                        }
                        for owners in lorentz_owners.values() {
                            if let Some(&(vec_idx, _)) =
                                owners.iter().find(|&&(_, attachable)| attachable)
                            {
                                for &(other_idx, _) in owners {
                                    ldsu.union(vec_idx, other_idx);
                                }
                            }
                        }
                        let mut lgroups = std::collections::BTreeMap::<usize, Vec<usize>>::new();
                        for (local_i, &factor_idx) in chain_indices.iter().enumerate() {
                            lgroups
                                .entry(ldsu.find(local_i))
                                .or_default()
                                .push(factor_idx);
                        }
                        tier2_groups_count = lgroups.len();
                        if lgroups.len() >= 2 {
                            let mut comp_tensors = Vec::with_capacity(lgroups.len());
                            let mut valid = true;
                            let mut bridge_counts = HashMap::<
                                (LibraryRep, spenso::structure::abstract_index::AbstractIndex),
                                usize,
                            >::new();
                            let mut seen_orig_ext = 0usize;
                            for idxs in lgroups.values() {
                                let expr =
                                    Atom::mul_many(idxs.iter().map(|&i| factors[i].to_owned()));
                                if expr.validate_chain_like_nesting().is_err() {
                                    valid = false;
                                    tier2_debug_reason = Some("invalid_chain_nesting");
                                    break;
                                }
                                let Ok(tensor) = SymbolicTensor::infer_indexed(expr) else {
                                    valid = false;
                                    tier2_debug_reason = Some("infer_indexed_failed");
                                    break;
                                };
                                let Some(dim) = open_interface_component_count(&tensor) else {
                                    valid = false;
                                    tier2_debug_reason = Some("no_dim");
                                    break;
                                };
                                if dim >= orig_dim || dim > MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS {
                                    valid = false;
                                    tier2_debug_reason = Some("sub_dim_exceeded");
                                    break;
                                }
                                for slot in tensor.structure().logical_slots() {
                                    let key = (slot.rep_name().base(), slot.aind());
                                    if orig_ext_keys.contains(&key) {
                                        seen_orig_ext += 1;
                                    } else if is_lorentz_rep(slot.rep_name())
                                        && !all_atom_and_external_slots.contains(&key)
                                    {
                                        *bridge_counts.entry(key).or_default() += 1;
                                    } else {
                                        valid = false;
                                        tier2_debug_reason =
                                            Some("non_lorentz_or_colliding_bridge");
                                        break;
                                    }
                                }
                                if !valid {
                                    break;
                                }
                                comp_tensors.push(tensor);
                            }
                            if valid {
                                let mut bridge_exprs =
                                    Vec::with_capacity(bridge_metric_indices.len());
                                for &bidx in &bridge_metric_indices {
                                    for (rep_base, aind, is_lor) in
                                        unique_slot_keys(&factor_slots[bidx])
                                    {
                                        let key = (rep_base, aind);
                                        if orig_ext_keys.contains(&key) {
                                            seen_orig_ext += 1;
                                        } else if is_lor
                                            && !all_atom_and_external_slots.contains(&key)
                                        {
                                            *bridge_counts.entry(key).or_default() += 1;
                                        } else {
                                            valid = false;
                                            tier2_debug_reason = Some("bridge_metric_slot_invalid");
                                            break;
                                        }
                                    }
                                    if !valid {
                                        break;
                                    }
                                    bridge_exprs.push(factors[bidx].to_owned());
                                }
                                if valid
                                    && seen_orig_ext == orig_slots.len()
                                    && bridge_counts.values().all(|&c| c == 2)
                                {
                                    chosen = Some((bridge_exprs, comp_tensors));
                                } else if valid {
                                    tier2_debug_reason = Some("bridge_count_mismatch");
                                }
                            }
                        } else {
                            tier2_debug_reason = Some("single_tier2_group");
                        }
                    } else {
                        tier2_debug_reason = Some("too_few_chain_indices");
                    }
                }
            }

            // Tier 3: classes of factors sharing sign formals, any interface size.
            let mut split_head = split_symbol;
            if chosen.is_none()
                && formal_support
                && !blocked_from_bridge_split.contains(&family_index)
            {
                let candidate = FormalSupportFactors {
                    factors: &factors,
                    factor_slots: &factor_slots,
                    tensor_indices: &tensor_indices,
                    formal_args: &formal_args,
                    ports: &orig_ext_keys,
                }
                .split();
                let family_calls = call_tuples.get(&family_index);
                let joint_calls = family_calls.map_or(0, HashSet::len);
                match candidate {
                    Ok(split) => {
                        let projected_calls =
                            family_calls.map_or(0, |calls| split.projected_calls(calls));
                        // Split only when the classes need fewer distinct calls.
                        let accepted = projected_calls < joint_calls;
                        crate::debug_tags!(#generation, #profile;
                            stage = "evaluator_family_formal_support_split",
                            family_index,
                            orig_dim,
                            classes = split.classes.len(),
                            formals_per_class = ?split.class_formals.iter().map(Vec::len).collect::<Vec<_>>(),
                            bridge_components = split.bridge_components,
                            joint_calls,
                            projected_calls,
                            accepted,
                            "Partitioned numerator family by formal support"
                        );
                        if accepted {
                            split_head = formal_support_symbol;
                            let split = split.freshen_bridges(
                                &orig_ext_keys,
                                &bridge_index_prefix,
                                &mut next_bridge_index,
                            )?;
                            chosen = Some((split.bridge_metrics, split.classes));
                        }
                    }
                    Err(reason) => {
                        crate::debug_tags!(#generation, #profile;
                            stage = "evaluator_family_formal_support_declined",
                            family_index,
                            orig_dim,
                            joint_calls,
                            reason,
                            "Numerator family not split by formal support"
                        );
                    }
                }
            }

            let Some((bridge_exprs, comp_tensors)) = chosen else {
                if orig_dim > MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS {
                    crate::debug_tags!(#generation, #profile, #summary;
                        stage = "evaluator_stack_large_family_unsplit",
                        family_index,
                        orig_dim,
                        n_factors = factors.len(),
                        n_tensor_factors = tensor_indices.len(),
                        tier1_groups = groups_map.len(),
                        tier2_groups = tier2_groups_count,
                        reason = tier2_debug_reason.unwrap_or("unknown"),
                        "Large open numerator family remained unsplit"
                    );
                }
                continue;
            };

            let mut prefix_factors = scalar_factors;
            prefix_factors.extend(bridge_exprs);
            let outer_prefix = if prefix_factors.is_empty() {
                Atom::one()
            } else {
                Atom::mul_many(prefix_factors)
            };

            let mut comp_entries = Vec::with_capacity(comp_tensors.len());
            for (comp_idx, comp_tensor) in comp_tensors.into_iter().enumerate() {
                let comp_positions = formal_args
                    .iter()
                    .enumerate()
                    .filter_map(|(pos, formal)| {
                        comp_tensor.expression().contains(formal).then_some(pos)
                    })
                    .collect::<Vec<_>>();
                let tags = vec![Atom::num(family_index), Atom::num(comp_idx)];
                let lhs = FunctionBuilder::new(split_head)
                    .add_args(&tags)
                    .add_args(comp_positions.iter().map(|&pos| &formal_args[pos]))
                    .finish();
                let new_index = new_definitions.len();
                families.insert((split_head, tags.clone()), new_index);
                tag_counts.insert(split_head, tags.len());
                new_definitions.push(Arc::new(FnMapEntry {
                    inlining: if split_head == formal_support_symbol {
                        InliningPolicy::Always
                    } else {
                        definition.inlining
                    },
                    is_alias: definition.is_alias,
                    lhs: lhs.clone(),
                    rhs: comp_tensor,
                    tags,
                    args: comp_positions
                        .iter()
                        .map(|&pos| definition.args[pos].clone())
                        .collect(),
                }));
                comp_entries.push((lhs, comp_positions));
            }
            replacements.insert(family_index, (outer_prefix, formal_args, comp_entries));
            split_families += 1;
        }

        if replacements.is_empty() {
            return Ok((atoms, new_definitions));
        }

        let rewritten_atoms = atoms
            .into_iter()
            .map(|atom| {
                atom.replace_map(|view, _, out| {
                    let AtomView::Fun(call) = view else {
                        return;
                    };
                    let Some(&tag_count) = tag_counts.get(&call.get_symbol()) else {
                        return;
                    };
                    let tags = call
                        .iter()
                        .take(tag_count)
                        .map(|arg| arg.to_owned())
                        .collect();
                    let Some(&family_index) = families.get(&(call.get_symbol(), tags)) else {
                        return;
                    };
                    let Some((outer_prefix, formals, comp_entries)) =
                        replacements.get(&family_index)
                    else {
                        return;
                    };
                    if call.get_nargs() != tag_count + definitions[family_index].args.len() {
                        return;
                    }
                    let call_args = call
                        .iter()
                        .skip(tag_count)
                        .map(|arg| arg.to_owned())
                        .collect::<Vec<_>>();
                    let mut prod_factors = Vec::with_capacity(comp_entries.len() + 1);
                    if !outer_prefix.is_one() {
                        let prefix = if formals.is_empty() {
                            outer_prefix.clone()
                        } else {
                            outer_prefix.replace_multiple(formals.iter().zip(&call_args).map(
                                |(formal, arg)| Replacement::new(formal.to_pattern(), arg.clone()),
                            ))
                        };
                        prod_factors.push(prefix);
                    }
                    for (new_lhs, positions) in comp_entries {
                        let comp_call = if positions.is_empty() {
                            new_lhs.clone()
                        } else {
                            new_lhs.replace_multiple(positions.iter().map(|&pos| {
                                Replacement::new(formals[pos].to_pattern(), call_args[pos].clone())
                            }))
                        };
                        prod_factors.push(comp_call);
                    }
                    **out = Atom::mul_many(prod_factors);
                })
            })
            .collect::<Vec<_>>();

        crate::debug_tags!(#generation, #profile, #summary;
            stage = "evaluator_stack_disconnected_families_split",
            supplied_families = definitions.len(),
            split_families,
            total_definitions = new_definitions.len(),
            "Split disconnected or Lorentz-bridged open numerator families"
        );

        Ok((rewritten_atoms, new_definitions))
    }

    /// Close products of shared tensor bodies before enumerating their components.
    /// Each joint body keeps fresh formals per call occurrence and is reused across
    /// physical argument rows. Only residue sums over opaque calls are collected;
    /// scalar weights and factorized numerator sums retain their boundaries.
    fn combine_numerator_families<A: AtomCore>(
        atoms: &[A],
        definitions: &[Arc<NumeratorDefinition>],
        param_builder: &ParamBuilder,
        families: &HashMap<(Symbol, Vec<Atom>), usize>,
        tag_counts: &HashMap<Symbol, usize>,
        symbols: (Symbol, Symbol, Symbol),
    ) -> Result<(Vec<Atom>, Vec<Arc<NumeratorDefinition>>)> {
        let (joint_symbol, argument_symbol, shadow_symbol) = symbols;
        // Renaming a formal hidden inside a parameter alias would lose its
        // lexical binding. Leave those families at the existing open interface.
        let interfaces = definitions
            .iter()
            .map(|definition| {
                let captured = definition.args.iter().any(|formal| {
                    let formal = Atom::from(formal.clone());
                    param_builder
                        .reps
                        .iter()
                        .any(|entry| entry.rhs.contains(&formal))
                });
                // Strict admission gives every retained external axis an index,
                // including a zero body. Keep the declared logical order here.
                let slots = definition
                    .rhs
                    .structure()
                    .logical_slots()
                    .into_iter()
                    .map(|slot| slot.to_atom())
                    .collect::<Vec<_>>();
                let mut parameterized_slot = slots.iter().any(|slot| {
                    definition
                        .args
                        .iter()
                        .any(|formal| slot.contains(Atom::from(formal.clone())))
                });
                definition.rhs.expression().visitor(&mut |part| {
                    if Slot::<LibraryRep, Aind>::try_from(part).is_ok() {
                        parameterized_slot |= definition
                            .args
                            .iter()
                            .any(|formal| part.contains(Atom::from(formal.clone())));
                    }
                    !parameterized_slot
                });
                // Row-dependent ports must be bound before contracting families.
                // Joint formals describe scalar energies, not tensor interfaces.
                if captured || parameterized_slot {
                    return None;
                }
                Some(slots)
            })
            .collect::<Vec<_>>();
        let open_interface_components = definitions
            .iter()
            .map(|definition| {
                definition
                    .rhs
                    .structure()
                    .logical_slots()
                    .into_iter()
                    .try_fold(1usize, |product, slot| {
                        usize::try_from(slot.dim())
                            .ok()
                            .and_then(|dim| product.checked_mul(dim))
                    })
            })
            .collect::<Vec<_>>();
        let family_call = |view: AtomView<'_>| {
            let AtomView::Fun(call) = view else {
                return None;
            };
            let &tag_count = tag_counts.get(&call.get_symbol())?;
            let tags = call.iter().take(tag_count).map(|a| a.to_owned()).collect();
            let &family = families.get(&(call.get_symbol(), tags))?;
            (interfaces[family].is_some()
                && call.get_nargs() == tag_count + definitions[family].args.len())
            .then(|| {
                (
                    family,
                    call.iter()
                        .skip(tag_count)
                        .map(|a| a.to_owned())
                        .collect::<Vec<_>>(),
                )
            })
        };
        let has_family =
            |view: AtomView<'_>| tag_counts.keys().any(|head| view.contains_symbol(*head));
        // Infer closure from small interface shadows, never by copying a body
        // into every physical residue row. Functions keep their argument scope.
        let dangling = |view: AtomView<'_>| {
            let mut valid = true;
            let shadow = view.replace_map(|part, _, out| {
                if let Some((family, _)) = family_call(part) {
                    **out = FunctionBuilder::new(shadow_symbol)
                        .add_arg(family)
                        .add_args(interfaces[family].as_ref().unwrap())
                        .finish();
                } else if matches!(part, AtomView::Fun(_) | AtomView::Pow(_))
                    && !is_structural_function(part)
                {
                    valid &= !has_family(part);
                    out.set_from_view(&part);
                }
            });
            valid.then(|| shadow.list_dangling::<Aind>().ok()).flatten()
        };
        let mut next_index = 0usize;
        let mut combined = Vec::<Arc<NumeratorDefinition>>::new();
        let mut cached = HashMap::<Atom, Option<usize>>::new();
        let mut combination_error = None;
        let mut join = |core: AtomView<'_>| -> Atom {
            let mut calls = Vec::new();
            core.visitor(&mut |part| {
                if let Some((family, arguments)) = family_call(part) {
                    calls.push((family, arguments, calls.len()));
                    false
                } else {
                    !matches!(part, AtomView::Fun(_) | AtomView::Pow(_))
                        || is_structural_function(part)
                }
            });
            if calls.is_empty() {
                return core.to_owned();
            }
            // Physical arguments can reorder a commutative product. Bind in
            // family order, while retaining each occurrence's literal context.
            calls.sort_by_key(|(family, _, _)| *family);
            let mut positions = vec![0; calls.len()];
            for (position, (_, _, original)) in calls.iter().enumerate() {
                positions[*original] = position;
            }
            let mut occurrence = 0;
            let skeleton = core.replace_map(|part, _, out| {
                if let Some((family, _)) = family_call(part) {
                    **out = function!(joint_symbol, family, positions[occurrence]);
                    occurrence += 1;
                } else if matches!(part, AtomView::Fun(_) | AtomView::Pow(_))
                    && !is_structural_function(part)
                {
                    out.set_from_view(&part);
                }
            });
            let index = *cached.entry(skeleton.clone()).or_insert_with(|| {
                // Do not materialize disconnected open outer products: a joint
                // body must remove the entire finite component interface.
                if !dangling(core).is_some_and(|slots| slots.is_empty()) {
                    return None;
                }
                // Avoid eagerly fusing distinct non-trivial families whose open
                // interfaces have bounded concrete size: keeping them separate
                // lets each family contract once in Spenso, share components
                // across independent argument rows, and avoid Cartesian call blowups.
                // Also allow at most one oversized tensor network (e.g. a disjoint
                // wood cograph `resnum`) to stay separate so it can be raw-inlined
                // into the outer Spenso contraction alongside bounded UV families.
                let distinct_families = calls.windows(2).any(|pair| pair[0].0 != pair[1].0);
                let has_nontrivial_body = calls.iter().any(|(family, _, _)| {
                    definitions[*family]
                        .rhs
                        .expression()
                        .as_view()
                        .get_byte_size()
                        >= OPEN_FAMILY_KEEP_SEPARATE_MIN_BYTES
                });
                let mut bounded_count = 0usize;
                let mut oversized_inlinable_count = 0usize;
                let mut oversized_non_inlinable = false;
                for (family, _, _) in &calls {
                    if open_interface_components[*family].is_some_and(|components| {
                        components <= MAX_OPEN_FAMILY_INTERFACE_COMPONENTS
                    }) {
                        bounded_count += 1;
                    } else if interfaces[*family].is_some()
                        && definitions[*family]
                            .rhs
                            .expression()
                            .validate_chain_like_nesting()
                            .is_ok()
                    {
                        oversized_inlinable_count += 1;
                    } else {
                        oversized_non_inlinable = true;
                    }
                }
                let interfaces_allow_separate =
                    !oversized_non_inlinable && bounded_count > 0 && oversized_inlinable_count <= 1;
                if distinct_families && has_nontrivial_body && interfaces_allow_separate {
                    return None;
                }
                let index = combined.len();
                let mut formals = Vec::new();
                let mut bodies = Vec::new();
                for (occurrence, (family, _, _)) in calls.iter().enumerate() {
                    let family = *family;
                    let definition = &definitions[family];
                    let arguments = (0..definition.args.len())
                        .map(|position| function!(argument_symbol, index, occurrence, position))
                        .collect::<Vec<_>>();
                    // Each occurrence owns private contractions; only its free
                    // ports can connect it to other factors in this template.
                    let interface = interfaces[family].as_ref().unwrap();
                    let mut private_indices = HashMap::new();
                    let body = definition.rhs.expression().replace_map(|part, _, output| {
                        if let Ok(slot) = Slot::<LibraryRep, Aind>::try_from(part) {
                            if !interface.contains(&part.to_owned()) {
                                let fresh =
                                    private_indices.entry(slot.aind()).or_insert_with(|| {
                                        loop {
                                            let name = format!(
                                                "{}_index_{next_index}",
                                                argument_symbol.get_name()
                                            );
                                            next_index += 1;
                                            if get_symbol!(name.as_str()).is_none() {
                                                break Atom::var(symbol!(&name));
                                            }
                                        }
                                    });
                                **output = slot.rep().to_symbolic([fresh.clone()]);
                            } else {
                                // A dual slot owns its inner representation;
                                // do not revisit that as a separate base slot.
                                output.set_from_view(&part);
                            }
                        } else if let AtomView::Fun(function) = part
                            && !part.is_tensorial(StrictTensorFilter::Tagged)
                            && ![*SYM, *ANTISYM, *CYCLIC].contains(&function.get_symbol())
                        {
                            // Scalar function payloads are opaque to the
                            // tensor interface, including parameter aliases.
                            output.set_from_view(&part);
                        }
                    });

                    bodies.push(
                        body.replace_multiple(
                            definition
                                .args
                                .iter()
                                .cloned()
                                .map(Atom::from)
                                .zip(&arguments)
                                .map(|(formal, argument)| {
                                    Replacement::new(formal.to_pattern(), argument.clone())
                                }),
                        ),
                    );
                    formals.extend(arguments);
                }
                let rhs = skeleton.replace_map(|part, _, out| {
                    if let AtomView::Fun(call) = part
                        && call.get_symbol() == joint_symbol
                    {
                        let position = usize::try_from(call.iter().nth(1).unwrap()).unwrap();
                        **out = bodies[position].clone();
                    }
                });
                // A body may already own a chain/trace binder. Inserting that
                // body inside another binder would change the shared in/out scope;
                // leave such calls at their existing tensor interface instead.
                if rhs.validate_chain_like_nesting().is_err() {
                    return None;
                }
                // The endpoint plan above established a closed joint body;
                // its private index allocation cannot create a free port.
                let rhs = match SymbolicTensor::from_produced_indexed_parts(
                    rhs,
                    IndexedStructure::identity(OrderedStructure::scalar_structure()),
                ) {
                    Ok(tensor) => tensor,
                    Err(error) => {
                        combination_error = Some(error);
                        return None;
                    }
                };
                combined.push(Arc::new(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: FunctionBuilder::new(joint_symbol)
                        .add_arg(index)
                        .add_args(&formals)
                        .finish(),
                    rhs,
                    args: formals
                        .into_iter()
                        .map(|arg| Indeterminate::try_from(arg).unwrap())
                        .collect(),
                    tags: vec![Atom::num(index)],
                }));
                Some(index)
            });
            match index {
                Some(index) => FunctionBuilder::new(joint_symbol)
                    .add_arg(index)
                    .add_args(calls.into_iter().flat_map(|(_, arguments, _)| arguments))
                    .finish(),
                None => core.to_owned(),
            }
        };
        let is_bounded_nontrivial_open_sum = |part: AtomView<'_>| -> bool {
            if !matches!(part, AtomView::Add(_)) {
                return false;
            }
            let mut has_nontrivial = false;
            let mut all_bounded = true;
            part.visitor(&mut |view| {
                if !all_bounded {
                    return false;
                }
                if let Some((family, _)) = family_call(view) {
                    if open_interface_components[family].is_some_and(|components| {
                        components <= MAX_OPEN_FAMILY_INTERFACE_COMPONENTS
                    }) {
                        if definitions[family]
                            .rhs
                            .expression()
                            .as_view()
                            .get_byte_size()
                            >= OPEN_FAMILY_KEEP_SEPARATE_MIN_BYTES
                        {
                            has_nontrivial = true;
                        }
                    } else {
                        all_bounded = false;
                    }
                    return false;
                }
                if let AtomView::Fun(fun) = view
                    && tag_counts.contains_key(&fun.get_symbol())
                {
                    all_bounded = false;
                    return false;
                }
                !matches!(view, AtomView::Fun(_) | AtomView::Pow(_)) || is_structural_function(view)
            });
            all_bounded && has_nontrivial && dangling(part).is_some_and(|slots| !slots.is_empty())
        };
        let mut prepare_scope = |root: AtomView<'_>| {
            // Collect only the explicit sum over family calls. Complete tensor
            // numerator sums and bounded non-trivial open-index family sums stay
            // opaque (preserving factored disjoint-wood products), as do
            // independent scalar sums and all function/power scopes.
            let collected = root.collect_with_map(|part| match part {
                AtomView::Fun(_) | AtomView::Pow(_) => true,
                AtomView::Add(_) => {
                    !has_family(part)
                        || (part != root
                            && (dangling(part).is_none_or(|slots| slots.is_empty())
                                || is_bounded_nontrivial_open_sum(part)))
                }
                _ => false,
            });
            collected
                .into_inner()
                .map_collects(|wrapped, _, out| {
                    let core = wrapped.as_fun_view().unwrap().iter().next().unwrap();
                    let factors = match core {
                        AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
                        _ => vec![core],
                    };
                    let mut open = Vec::new();
                    let mut remaining = Vec::new();
                    for factor in factors {
                        let mut eligible = !matches!(factor, AtomView::Pow(_))
                            && (family_call(factor).is_some()
                                || factor.is_tensorial(StrictTensorFilter::Tagged));
                        factor.visitor(&mut |part| {
                            eligible &= match part {
                                AtomView::Pow(power) => {
                                    i64::try_from(power.get_base_exp().1)
                                        .is_ok_and(|exponent| exponent >= 0)
                                        && !has_family(part)
                                }
                                AtomView::Fun(fun) => {
                                    ![
                                        OrientationID::symbol(),
                                        GS.theta,
                                        GS.orientation_delta,
                                        Symbol::IF,
                                    ]
                                    .contains(&fun.get_symbol())
                                        && (!tag_counts.contains_key(&fun.get_symbol())
                                            || family_call(part).is_some())
                                }
                                _ => true,
                            };
                            eligible && family_call(part).is_none()
                        });
                        // Keep an already closed family sum separate from
                        // the surrounding tensor contractions.
                        eligible &= !matches!(factor, AtomView::Add(_)) || !has_family(factor);
                        if !eligible {
                            remaining.push(factor.to_owned());
                        } else if dangling(factor).is_some_and(|slots| slots.is_empty()) {
                            remaining.push(if family_call(factor).is_some() {
                                factor.to_owned()
                            } else {
                                join(factor)
                            });
                        } else {
                            open.push(factor);
                        }
                    }
                    if !open.is_empty() {
                        remaining.push(join(Atom::mul_many(open).as_view()));
                    }
                    **out = Atom::mul_many(remaining);
                })
                .unwrap_collect()
        };
        let atoms = atoms
            .iter()
            .map(|atom| {
                let root = atom.as_atom_view();
                let mut scopes = vec![root.to_owned()];
                root.visitor(&mut |part| {
                    if matches!(part, AtomView::Fun(_) | AtomView::Pow(_)) {
                        return false;
                    }
                    if part != root
                        && matches!(part, AtomView::Add(_))
                        && has_family(part)
                        && dangling(part).is_some_and(|slots| slots.is_empty())
                    {
                        scopes.push(part.to_owned());
                    }
                    true
                });
                // Prepare closed sums independently, from the inside out. They stay
                // opaque in their parent product, but their own residue rows still
                // reuse closed bodies. A scoped worklist preserves function/power
                // barriers that an unrestricted bottom-up traversal would cross.
                let mut prepared = HashMap::<Atom, Atom>::new();
                for scope in scopes.into_iter().rev() {
                    if prepared.contains_key(&scope) {
                        continue;
                    }
                    let inner = scope.replace_map(|part, _, out| {
                        if matches!(part, AtomView::Fun(_) | AtomView::Pow(_)) {
                            out.set_from_view(&part);
                        } else if let Some(replacement) = prepared.get(part.get_data()) {
                            **out = replacement.clone();
                        }
                    });
                    prepared.insert(scope, prepare_scope(inner.as_view()));
                }
                prepared.remove(root.get_data()).unwrap()
            })
            .collect();
        if let Some(error) = combination_error {
            return Err(eyre!(error).wrap_err("while composing shared numerator tensors"));
        }
        Ok((atoms, combined))
    }

    /// Contract each shared numerator body once, then expose only its scalar
    /// components to the evaluator. Formal branch coefficients remain arguments
    /// of both component functions and the scalar aliases they retain.
    #[cfg(test)]
    fn preprocess_numerator_families<A: AtomCore>(
        atoms: &[A],
        param_builder: &ParamBuilder,
        definitions: &[Arc<NumeratorDefinition>],
        settings: &EvaluatorSettings,
        alias_symbol: Symbol,
        inlining: InliningPolicy,
    ) -> Result<(Vec<AliasedAtom>, ParamBuilder)> {
        Self::preprocess_numerator_families_with_cache(
            atoms,
            param_builder,
            definitions,
            settings,
            alias_symbol,
            inlining,
            None,
        )
    }

    fn preprocess_numerator_families_with_cache<A: AtomCore>(
        atoms: &[A],
        param_builder: &ParamBuilder,
        definitions: &[Arc<NumeratorDefinition>],
        settings: &EvaluatorSettings,
        alias_symbol: Symbol,
        inlining: InliningPolicy,
        family_cache: Option<&mut PreparedNumeratorFamilyCache>,
    ) -> Result<(Vec<AliasedAtom>, ParamBuilder)> {
        let mut builder = param_builder.clone();
        if definitions.is_empty() {
            let atoms = atoms
                .iter()
                .enumerate()
                .map(|(index, atom)| {
                    Self::preprocess_atom(atom, index, settings, alias_symbol, None)
                })
                .collect::<Result<_>>()?;
            return Ok((atoms, builder));
        }
        let family_preparation_started = std::time::Instant::now();
        let (
            shadow_symbol,
            component_symbol,
            coefficient_symbol,
            joint_symbol,
            argument_symbol,
            shared_symbol,
            color_factored_symbol,
            split_factored_symbol,
            formal_support_symbol,
            color_index_prefix,
            raw_inline_index_prefix,
        ) = loop {
            let scope = NETWORK_SCALAR_ALIAS_SCOPE.fetch_add(1, Ordering::Relaxed);
            let names = [
                format!("gammalooprs::numerator_tensor_{scope}"),
                format!("gammalooprs::numerator_component_{scope}"),
                format!("gammalooprs::numerator_coefficient_{scope}"),
                format!("gammalooprs::numerator_joint_{scope}"),
                format!("gammalooprs::numerator_joint_argument_{scope}"),
                format!("gammalooprs::numerator_shared_{scope}"),
                format!("gammalooprs::numerator_color_factored_{scope}"),
                format!("gammalooprs::numerator_split_factored_{scope}"),
                format!("gammalooprs::numerator_formal_support_{scope}"),
            ];
            if names
                .iter()
                .all(|name| get_symbol!(name.as_str()).is_none())
            {
                break (
                    SPENSO_TAG.tensor_symbol(&names[0]),
                    symbol!(&names[1]),
                    symbol!(&names[2]),
                    symbol!(&names[3]),
                    symbol!(&names[4]; Scalar),
                    symbol!(&names[5]),
                    symbol!(&names[6]),
                    symbol!(&names[7]),
                    symbol!(&names[8]),
                    format!("gammalooprs::numerator_color_private_{scope}"),
                    format!("gammalooprs::numerator_inline_private_{scope}"),
                );
            }
        };
        // Shared component subexpressions never replace an evaluator input key.
        let parameter_keys = (&param_builder.pairs)
            .into_iter()
            .flat_map(|pair| &pair.params)
            .map(|key| key.as_view())
            .collect::<HashSet<_>>();
        // Validate the flat physical family catalog before selecting bodies.
        // Unused Taylor coefficients need no tensor contraction, but malformed
        // signatures and conflicting definitions must remain errors.
        let mut families: HashMap<(Symbol, Vec<Atom>), usize> = HashMap::new();
        let mut tag_counts = HashMap::new();
        for (family_index, definition) in definitions.iter().enumerate() {
            let head = definition
                .lhs
                .as_fun_view()
                .ok_or_else(|| eyre!("shared numerator definition requires a function call"))?
                .get_symbol();
            if let Some(tag_count) = tag_counts.insert(head, definition.tags.len())
                && tag_count != definition.tags.len()
            {
                return Err(eyre!("inconsistent shared numerator tag count"));
            }
            if let Some(previous) = families.get(&(head, definition.tags.clone())) {
                if definitions[*previous] != *definition {
                    return Err(eyre!("conflicting shared numerator definitions"));
                }
                continue;
            }
            families.insert((head, definition.tags.clone()), family_index);
            let formal_args = definition
                .args
                .iter()
                .cloned()
                .map(Atom::from)
                .collect::<Vec<_>>();
            if definition.lhs
                != FunctionBuilder::new(head)
                    .add_args(&definition.tags)
                    .add_args(&formal_args)
                    .finish()
            {
                return Err(eyre!(
                    "shared numerator tags and formal arguments do not match its call"
                ));
            }
            if formal_args.iter().collect::<HashSet<_>>().len() != formal_args.len() {
                return Err(eyre!("shared numerator formal arguments must be distinct"));
            }
        }
        if definitions.iter().any(|definition| {
            tag_counts
                .keys()
                .any(|head| definition.rhs.expression().contains_symbol(*head))
        }) {
            return Err(eyre!("nested shared numerator families are unsupported"));
        }
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let atoms = atoms
            .iter()
            .map(|atom| cooking.try_cook(atom.as_atom_view()))
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let (atoms, definitions) = Self::factor_color_from_numerator_families(
            atoms,
            definitions,
            param_builder,
            &mut families,
            &mut tag_counts,
            color_factored_symbol,
            &color_index_prefix,
        )?;
        let (atoms, definitions) = Self::factor_disconnected_tensor_families(
            atoms,
            &definitions,
            param_builder,
            &mut families,
            &mut tag_counts,
            split_factored_symbol,
            settings.numerator_family_split,
            formal_support_symbol,
        )?;
        let combination_started = std::time::Instant::now();
        let (atoms, combined) = Self::combine_numerator_families(
            &atoms,
            &definitions,
            param_builder,
            &families,
            &tag_counts,
            (joint_symbol, argument_symbol, shadow_symbol),
        )?;
        crate::debug_tags!(#generation, #profile, #summary;
            stage = "evaluator_stack_numerator_families_combined",
            elapsed_ms = combination_started.elapsed().as_secs_f64() * 1000.0,
            supplied_families = definitions.len(), combined_families = combined.len(),
            "Combined closed numerator tensor families"
        );
        let mut definitions = definitions;
        for entry in combined {
            families.insert((joint_symbol, entry.tags.clone()), definitions.len());
            tag_counts.insert(joint_symbol, entry.tags.len());
            definitions.push(entry);
        }
        let mut referenced = HashSet::new();
        let mut unique_call_args = HashMap::<usize, HashSet<Vec<Atom>>>::new();
        let mut reference_error = None;
        for atom in &atoms {
            atom.as_atom_view().visitor(&mut |view| {
                let AtomView::Fun(call) = view else {
                    return true;
                };
                let Some(&tag_count) = tag_counts.get(&call.get_symbol()) else {
                    return true;
                };
                let tags = call
                    .iter()
                    .take(tag_count)
                    .map(|arg| arg.to_owned())
                    .collect::<Vec<_>>();
                let Some(&index) = families.get(&(call.get_symbol(), tags)) else {
                    reference_error = Some("unknown shared numerator family tags");
                    return false;
                };
                if call.get_nargs() != tag_count + definitions[index].args.len() {
                    reference_error = Some("invalid shared numerator family argument count");
                    return false;
                }
                referenced.insert(index);
                if !definitions[index].args.is_empty() {
                    let call_args = call
                        .iter()
                        .skip(tag_count)
                        .map(|arg| arg.to_owned())
                        .collect::<Vec<_>>();
                    unique_call_args.entry(index).or_default().insert(call_args);
                }
                true
            });
        }
        if let Some(error) = reference_error {
            return Err(eyre!(error));
        }
        // Family definitions are flat. Calls hidden inside existing parameter
        // functions cannot be lowered through the outer tensor interface.
        if param_builder.reps.iter().any(|entry| {
            tag_counts
                .keys()
                .any(|head| entry.rhs.contains_symbol(*head))
        }) {
            return Err(eyre!(
                "shared numerator calls inside parameter functions are unsupported"
            ));
        }
        // This catalog belongs to this lowering operation. An omitted sparse
        // component is zero only for a known family and a valid component index.
        // Each populated component keeps only its required backend arguments;
        // incoming physical family calls retain their complete signature.
        type FamilyComponents = (Vec<(usize, bool)>, HashMap<Atom, (Atom, Vec<usize>)>, usize);
        let mut monomial_slices = HashSet::<(usize, usize)>::new();
        let mut next_slice_term = 1_000_000usize;
        let mut components = HashMap::<(usize, usize), FamilyComponents>::new();
        let mut shadows = HashMap::new();
        // Oversized open-index families (e.g. an 8-slot disjoint-wood cograph
        // `resnum`) are inlined directly into the outer Spenso network instead
        // of materializing all of their dense open components up front.
        let mut raw_inline_families =
            HashMap::<usize, (Atom, Vec<Atom>, HashMap<Atom, usize>, usize)>::new();
        let mut canonical_families = HashMap::<CanonicalFamilyKey, Atom>::new();
        let mut local_family_cache = PreparedNumeratorFamilyCache::default();
        let family_cache = family_cache.unwrap_or(&mut local_family_cache);
        let cache_hits_before = family_cache.hits;
        let cache_misses_before = family_cache.misses;
        let mut generated = Vec::new();
        let mut component_collection_requests = 0usize;
        let mut component_collection_cache_hits = 0usize;
        let mut component_collection_unique_inputs = 0usize;
        #[cfg(test)]
        let collection_cache_enabled = COMPONENT_COLLECTION_TEST_STATE
            .with(|state| state.borrow().as_ref().is_none_or(|(enabled, _)| *enabled));
        #[cfg(not(test))]
        let collection_cache_enabled = true;
        let alias_sym = cache_alias_symbol();
        let mut prepared_families = Vec::new();
        let mut prepared_keys = HashSet::new();
        for (family_index, definition) in definitions.iter().enumerate() {
            if !referenced.contains(&family_index) {
                continue;
            }
            // Formal-support classes are inlined so the caller-scope CSE shares
            // their components across all call rows instead of calling opaque
            // per-component functions.
            let inlining = if definition
                .lhs
                .as_fun_view()
                .is_some_and(|call| call.get_symbol() == formal_support_symbol)
            {
                InliningPolicy::Always
            } else {
                inlining
            };
            let formal_args = definition
                .args
                .iter()
                .cloned()
                .map(Atom::from)
                .collect::<Vec<_>>();
            let formal_positions = formal_args
                .iter()
                .cloned()
                .enumerate()
                .map(|(index, atom)| (atom, index))
                .collect::<HashMap<_, _>>();
            let max_formal_bytes = formal_positions
                .keys()
                .map(|formal| formal.as_view().get_data().len())
                .max()
                .unwrap_or(0);
            let arg_domains = if formal_args.is_empty() {
                Vec::new()
            } else if let Some(call_tuples) = unique_call_args.get(&family_index)
                && !call_tuples.is_empty()
            {
                (0..formal_args.len())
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
                vec![FormalArgDomain::General; formal_args.len()]
            };
            // An existing zero-argument parameter alias can capture a formal
            // without mentioning it in the family body. Keep such formals
            // conservatively; generated scalar aliases are analyzed exactly below.
            let capture_started = std::time::Instant::now();
            let captured_arguments = formal_args
                .iter()
                .enumerate()
                .filter_map(|(index, formal)| {
                    param_builder
                        .reps
                        .iter()
                        .any(|entry| entry.rhs.contains(formal))
                        .then_some(index)
                })
                .collect::<HashSet<_>>();
            crate::debug_tags!(#generation, #profile, #compile, #summary;
                stage = "evaluator_family_captured_arguments",
                family_index,
                formal_count = formal_args.len(),
                captured_count = captured_arguments.len(),
                elapsed_ms = capture_started.elapsed().as_secs_f64() * 1000.0,
                "Resolved captured numerator arguments"
            );
            if captured_arguments.is_empty()
                && open_interface_component_count(&definition.rhs)
                    .is_none_or(|count| count > MAX_OPEN_FAMILY_INTERFACE_COMPONENTS)
                && definition
                    .rhs
                    .expression()
                    .validate_chain_like_nesting()
                    .is_ok()
            {
                let interface = definition
                    .rhs
                    .structure()
                    .logical_slots()
                    .into_iter()
                    .map(|slot| slot.to_atom())
                    .collect::<Vec<_>>();
                let raw_expr = if settings.do_algebra {
                    definition.rhs.expression().clone()
                } else {
                    definition.rhs.expression().to_cof_dimension_invariants()
                };
                raw_inline_families.insert(
                    family_index,
                    (raw_expr, interface, formal_positions, max_formal_bytes),
                );
                continue;
            }
            let unique_calls = unique_call_args.get(&family_index).map_or(0, HashSet::len);
            let compact_budget = compact_factor_collection_max_bytes();
            let cache_formal_vars = (0..formal_args.len())
                .map(cache_formal_var)
                .collect::<Vec<_>>();
            let normalize_formals_to_cache_vars =
                |atom: &Atom| formals_to_cache_vars(atom, &formal_positions, max_formal_bytes);
            let canonical_key = captured_arguments.is_empty().then(|| {
                let canonical_rhs = normalize_formals_to_cache_vars(definition.rhs.expression());
                let canonical_slots = definition
                    .rhs
                    .structure()
                    .logical_slots()
                    .into_iter()
                    .map(|slot| normalize_formals_to_cache_vars(&slot.to_atom()))
                    .collect::<Vec<_>>();
                let canonical_domains = if unique_calls >= MONOMIAL_BASIS_MIN_UNIQUE_CALLS {
                    arg_domains.clone()
                } else {
                    vec![FormalArgDomain::General; formal_args.len()]
                };
                CanonicalFamilyKey {
                    formal_count: formal_args.len(),
                    rhs: canonical_rhs,
                    slots: canonical_slots,
                    domains: canonical_domains,
                    inlining,
                }
            });

            let build_family_body = |base_captured: &HashSet<usize>| -> Result<CachedFamilyBody> {
                let mut built_body: Option<CachedFamilyBody> = None;
                Self::preprocess_tensor(
                    &definition.rhs,
                    family_index,
                    settings,
                    None,
                    Some(&parameter_keys),
                    |net, scalar_aliases, _term_index, layout| {
                        let tensor = match net.result_tensor(TENSORLIB.read().unwrap().deref())? {
                            ExecutionResult::One => {
                                eyre::ensure!(
                                    layout.order() == 0,
                                    "tensor identity lost its declared ports"
                                );
                                built_body = Some(CachedFamilyBody::ScalarConst(Atom::num(1)));
                                return Ok(Atom::num(1).into());
                            }
                            ExecutionResult::Zero => {
                                eyre::ensure!(
                                    layout.order() == 0,
                                    "tensor zero lost its declared ports"
                                );
                                built_body = Some(CachedFamilyBody::ScalarConst(Atom::Zero));
                                return Ok(Atom::Zero.into());
                            }
                            ExecutionResult::Val(tensor) => tensor,
                        };
                        let representations = tensor.external_reps_iter().collect::<Vec<_>>();
                        let dimensions = layout
                            .canonical_to_logical(&representations)
                            .into_iter()
                            .map(|rep| Ok((usize::try_from(rep.dim)?, !rep.rep.is_base())))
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
                            let sharing_started = Instant::now();
                            let shared = SharedComponentSubexpressions::new(
                                &populated_components
                                    .iter()
                                    .map(|(_, body)| *body)
                                    .collect::<Vec<_>>(),
                                &parameter_keys,
                                shared_symbol,
                            );
                            // Release builds keep info events: this rare path explains
                            // the shape of an oversized numerator family.
                            info!(
                                stage = "evaluator_component_subexpressions_shared",
                                family_index,
                                input_bytes = populated_components
                                    .iter()
                                    .map(|(_, body)| body.get_byte_size())
                                    .sum::<usize>(),
                                max_input_bytes = populated_components
                                    .iter()
                                    .map(|(_, body)| body.get_byte_size())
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
                        });
                        // Component aliases of the contraction are caller-scope
                        // definitions, like shared component subexpressions.
                        let mut shared_handles = scalar_aliases
                            .aliased_indices()
                            .filter(|index| scalar_aliases.is_component_alias(*index))
                            .map(scalar_store_alias)
                            .collect::<HashSet<_>>();
                        if let Some(shared) = &shared_components {
                            shared_handles.extend(
                                shared.definitions.iter().map(|(handle, _)| handle.clone()),
                            );
                            aliases.extend(shared.definitions.iter().cloned());
                        }
                        let component_bodies = populated_components
                            .iter()
                            .enumerate()
                            .map(|(position, (_, body))| match &shared_components {
                                Some(shared) => shared.bodies[position].as_view(),
                                None => *body,
                            })
                            .collect::<Vec<_>>();
                        let ReachableAliases {
                            handles,
                            required_formals,
                        } = ReachableAliases::new(
                            &component_bodies,
                            &aliases,
                            &formal_positions,
                            max_formal_bytes,
                            base_captured,
                        );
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
                        let canonicalize = |atom: &Atom| -> Atom {
                            if formal_positions.is_empty() && handle_positions.is_empty() {
                                return atom.clone();
                            }
                            atom.replace_map(|view, _, out| {
                                if view.get_data().len() <= max_formal_bytes
                                    && let Some(&pos) = formal_positions.get(view.get_data())
                                {
                                    **out = Atom::var(cache_formal_vars[pos]);
                                } else if view.get_data().len() <= max_handle_bytes
                                    && let Some(&idx) = handle_positions.get(view.get_data())
                                {
                                    **out = function!(alias_sym, idx);
                                }
                            })
                        };
                        let cache_alias =
                            |(idx, (handle, positions)): (usize, (&Atom, &Vec<usize>))| {
                                let raw = &aliases[handle];
                                let body = if raw == handle {
                                    function!(alias_sym, idx)
                                } else {
                                    canonicalize(&collect_compact_factors_within_budget(
                                        raw.as_view(),
                                    ))
                                };
                                (body, positions.clone(), shared_handles.contains(handle))
                            };
                        // Factor collection dominates for the many aliases of an
                        // oversized family; the order of the results is fixed.
                        let cached_aliases = if handles.len() > 32 {
                            handles
                                .par_iter()
                                .zip(&required_formals)
                                .enumerate()
                                .map(cache_alias)
                                .collect::<Vec<_>>()
                        } else {
                            handles
                                .iter()
                                .zip(&required_formals)
                                .enumerate()
                                .map(cache_alias)
                                .collect::<Vec<_>>()
                        };
                        let mut raw_entries = Vec::with_capacity(populated_components.len());
                        for ((flat_index, _), body) in
                            populated_components.iter().zip(component_bodies)
                        {
                            let logical_index: DualConciousExpandedIndex = layout
                                .canonical_to_logical(&tensor.co_expanded_index(*flat_index)?)
                                .into();
                            raw_entries
                                .push((Atom::from(logical_index), canonicalize(&body.to_owned())));
                        }
                        raw_entries.sort_unstable_by(|(left, _), (right, _)| left.cmp(right));
                        let logical_slots = if dimensions.is_empty() {
                            Vec::new()
                        } else {
                            layout
                                .canonical_to_logical(&tensor.external_structure())
                                .into_iter()
                                .map(|slot| normalize_formals_to_cache_vars(&slot.to_atom()))
                                .collect::<Vec<_>>()
                        };
                        built_body = Some(CachedFamilyBody::Tensor {
                            dimensions,
                            logical_slots,
                            aliases: cached_aliases,
                            raw_entries,
                            collected_entries: None,
                            monomial_decomps: HashMap::new(),
                        });
                        Ok(Atom::Zero.into())
                    },
                )?;
                Ok(built_body.expect("preprocess_tensor must populate family body"))
            };

            // Build or fetch the contracted tensor body in the cross-evaluator cache
            // when no formal arguments are captured by ambient parameter aliases.
            let body = if canonical_key
                .as_ref()
                .is_some_and(|key| !prepared_keys.insert(key.clone()))
            {
                PreparedFamilyBody::Duplicate
            } else if let Some(canonical) =
                canonical_key.as_ref().filter(|_| collection_cache_enabled)
            {
                let cache_key = PreparedFamilyCacheKey {
                    formal_count: canonical.formal_count,
                    canonical_rhs: canonical.rhs.clone(),
                    canonical_slots: canonical.slots.clone(),
                    do_algebra: settings.do_algebra,
                    do_fn_map_replacements: settings.do_fn_map_replacements,
                    compact_factor_budget: compact_budget,
                    tensor_network_contraction_order: settings.tensor_network_contraction_order,
                    spenso_execution_mode: settings.spenso_execution_mode,
                };
                if family_cache.entries.contains_key(&cache_key) {
                    family_cache.hits += 1;
                } else {
                    family_cache.misses += 1;
                    let body = build_family_body(&HashSet::new())?;
                    family_cache.entries.insert(cache_key.clone(), body);
                }
                PreparedFamilyBody::Cached(Box::new(cache_key))
            } else {
                PreparedFamilyBody::Uncached(Box::new(build_family_body(&captured_arguments)?))
            };
            prepared_families.push(PreparedFamily {
                definition,
                usage: FamilyUse {
                    family_index,
                    formal_count: formal_args.len(),
                    arg_domains,
                    unique_calls,
                    captures_formals: !captured_arguments.is_empty(),
                    compact_budget,
                    collection_cache_enabled,
                },
                inlining,
                formal_args,
                formal_positions,
                max_formal_bytes,
                captured_arguments,
                canonical_key,
                body,
            });
        }

        // Collecting factors dominates family preparation. Bodies are
        // independent, so reduce them together before the ordered emission.
        family_cache.reduce(&prepared_families);

        for family in prepared_families {
            let PreparedFamily {
                definition,
                usage,
                inlining,
                formal_args,
                formal_positions,
                max_formal_bytes,
                captured_arguments,
                canonical_key,
                mut body,
            } = family;
            let family_index = usage.family_index;
            let cache_formal_vars = (0..formal_args.len())
                .map(cache_formal_var)
                .collect::<Vec<_>>();
            let cache_var_to_pos = cache_formal_vars
                .iter()
                .enumerate()
                .map(|(pos, sym)| (*sym, pos))
                .collect::<HashMap<_, _>>();
            if let Some(key) = &canonical_key
                && let Some(canonical_shadow) = canonical_families.get(key)
            {
                let rebound_shadow = if formal_args.is_empty() {
                    canonical_shadow.clone()
                } else {
                    canonical_shadow.replace_map(|view, _, out| {
                        if let AtomView::Var(v) = view
                            && let Some(&position) = cache_var_to_pos.get(&v.get_symbol())
                        {
                            out.set_from_view(&formal_args[position].as_view());
                        }
                    })
                };
                shadows.insert(
                    family_index,
                    (rebound_shadow, formal_positions, max_formal_bytes),
                );
                continue;
            }
            let cached_body = match &mut body {
                PreparedFamilyBody::Cached(key) => family_cache
                    .entries
                    .get_mut(key.as_ref())
                    .expect("a prepared family has a cached body"),
                PreparedFamilyBody::Uncached(body) => body.as_mut(),
                PreparedFamilyBody::Duplicate => {
                    unreachable!("the first family with a canonical key lowers its body")
                }
            };
            cached_body.reduce(&usage);
            let monomial_basis = cached_body.accepted_monomial_basis(&usage);

            let term_index = 0usize;
            let tags = vec![Atom::num(family_index), Atom::num(term_index)];
            let shadow = match &*cached_body {
                CachedFamilyBody::ScalarConst(val) => val.clone(),
                CachedFamilyBody::Tensor {
                    dimensions,
                    logical_slots,
                    aliases,
                    raw_entries,
                    collected_entries,
                    monomial_decomps,
                } => {
                    let alias_calls = aliases
                        .iter()
                        .enumerate()
                        .map(|(index, (_, positions, is_shared))| {
                            let alias_tags = [tags.clone(), vec![Atom::num(index)]].concat();
                            // A caller-scope alias binds formals in its caller;
                            // the dependency pass adds them to that signature.
                            let emitted_positions = if *is_shared {
                                Vec::new()
                            } else {
                                positions.clone()
                            };
                            let call = FunctionBuilder::new(coefficient_symbol)
                                .add_args(&alias_tags)
                                .add_args(emitted_positions.iter().map(|pos| &formal_args[*pos]))
                                .finish();
                            (alias_tags, call, emitted_positions, *is_shared)
                        })
                        .collect::<Vec<_>>();
                    let rebind = |atom: &Atom| -> Atom {
                        if formal_args.is_empty() && alias_calls.is_empty() {
                            return atom.clone();
                        }
                        atom.replace_map(|view, _, out| {
                            if let AtomView::Var(v) = view
                                && let Some(&pos) = cache_var_to_pos.get(&v.get_symbol())
                            {
                                out.set_from_view(&formal_args[pos].as_view());
                            } else if !alias_calls.is_empty()
                                && let AtomView::Fun(call) = view
                                && call.get_symbol() == alias_sym
                                && call.get_nargs() == 1
                                && let Ok(idx) = usize::try_from(call.get(0))
                                && let Some((_, alias_call, _, _)) = alias_calls.get(idx)
                            {
                                out.set_from_view(&alias_call.as_view());
                            }
                        })
                    };
                    for ((body, _, _), (alias_tags, call, positions, is_shared)) in
                        aliases.iter().zip(&alias_calls)
                    {
                        generated.push(FnMapEntry {
                            inlining: if *is_shared {
                                InliningPolicy::Always
                            } else {
                                inlining
                            },
                            is_alias: *is_shared,
                            lhs: call.clone(),
                            rhs: rebind(body),
                            tags: alias_tags.clone(),
                            args: positions
                                .iter()
                                .map(|pos| definition.args[*pos].clone())
                                .collect(),
                        });
                    }

                    if let Some(decomp) = monomial_basis {
                        let num_monomials = decomp.slices.len();
                        let rebound_slots = logical_slots.iter().map(&rebind).collect::<Vec<_>>();
                        let mut slice_terms = Vec::with_capacity(num_monomials);
                        for slice in &decomp.slices {
                            let slice_term = next_slice_term;
                            next_slice_term += 1;
                            let slice_tags = vec![Atom::num(family_index), Atom::num(slice_term)];
                            let mut slice_populated = HashMap::new();
                            let mut slice_canonical = HashMap::<Atom, Atom>::new();
                            for (index, coeff) in &slice.comp_coeffs {
                                let canonical_index = match slice_canonical.get(coeff) {
                                    Some(existing) => existing.clone(),
                                    None => {
                                        slice_canonical.insert(coeff.clone(), index.clone());
                                        generated.push(FnMapEntry {
                                            inlining,
                                            is_alias: false,
                                            lhs: FunctionBuilder::new(component_symbol)
                                                .add_args(&slice_tags)
                                                .add_arg(index)
                                                .finish(),
                                            rhs: rebind(coeff),
                                            tags: [slice_tags.clone(), vec![index.clone()]]
                                                .concat(),
                                            args: Vec::new(),
                                        });
                                        index.clone()
                                    }
                                };
                                slice_populated
                                    .insert(index.clone(), (canonical_index, Vec::new()));
                            }
                            let monomial = rebind(&slice.monomial);
                            if dimensions.is_empty() {
                                let (canonical_index, _) =
                                    &slice_populated[&function!(AIND_SYMBOLS.cind)];
                                let basis = FunctionBuilder::new(component_symbol)
                                    .add_args(&slice_tags)
                                    .add_arg(canonical_index)
                                    .finish();
                                slice_terms.push(monomial * basis);
                            } else {
                                let basis = FunctionBuilder::new(shadow_symbol)
                                    .add_args(&slice_tags)
                                    .add_args(&rebound_slots)
                                    .finish();
                                components.insert(
                                    (family_index, slice_term),
                                    (dimensions.clone(), slice_populated, 0usize),
                                );
                                slice_terms.push(monomial * basis);
                            }
                            monomial_slices.insert((family_index, slice_term));
                        }
                        crate::debug_tags!(#generation, #profile, #compile, #summary;
                            stage = "evaluator_family_monomial_basis_decomposed",
                            family_index,
                            unique_calls = usage.unique_calls,
                            aliases = aliases.len(),
                            monomials = num_monomials,
                            raw_unique_bytes = decomp.raw_unique_bytes,
                            total_coeff_bytes = decomp.total_coeff_bytes,
                            open_interface = !dimensions.is_empty(),
                            "Decomposed repeated polynomial numerator family into zero-argument monomial slices"
                        );
                        Atom::add_many(slice_terms)
                    } else {
                        if raw_entries.len() >= 64
                            || monomial_decomps.contains_key(&usage.arg_domains)
                        {
                            let (reason, monomials) = match monomial_decomps.get(&usage.arg_domains)
                            {
                                Some(CachedMonomialEntry::TooManyMonomials(n)) => {
                                    ("too_many_monomials", *n)
                                }
                                Some(CachedMonomialEntry::NotPolynomial) => ("not_polynomial", 0),
                                Some(CachedMonomialEntry::OverBudget) => ("budget_exceeded", 0),
                                Some(CachedMonomialEntry::Ready(decomp)) => {
                                    ("footprint_or_count", decomp.slices.len())
                                }
                                Some(CachedMonomialEntry::Rejected(footprint)) => {
                                    ("footprint_or_count", footprint.monomials)
                                }
                                None if usage.unique_calls < MONOMIAL_BASIS_MIN_UNIQUE_CALLS => {
                                    ("too_few_calls", 0)
                                }
                                None => ("ineligible", 0),
                            };
                            crate::debug_tags!(#generation, #profile, #compile, #summary;
                                stage = "evaluator_family_monomial_basis_skipped",
                                reason,
                                family_index,
                                formal_count = formal_args.len(),
                                unique_calls = usage.unique_calls,
                                aliases = aliases.len(),
                                monomials,
                                entries = raw_entries.len(),
                                max_raw_bytes = raw_entries
                                    .iter()
                                    .map(|(_, body)| body.as_view().get_byte_size())
                                    .max()
                                    .unwrap_or(0),
                                open_interface = !dimensions.is_empty(),
                                "Skipped monomial-basis decomposition"
                            );
                        }
                        let (entries_collected, unique_inputs, hits) = collected_entries
                            .as_ref()
                            .map(|(entries, unique, hits)| (entries, *unique, *hits))
                            .expect("a body without a monomial basis has collected components");
                        component_collection_requests += entries_collected.len();
                        component_collection_cache_hits += hits;
                        component_collection_unique_inputs += unique_inputs;

                        let argument_positions = |body: &Atom| -> Vec<usize> {
                            let mut required = captured_arguments.clone();
                            let mut referenced_aliases = HashSet::new();
                            body.visitor(&mut |view| {
                                if let AtomView::Var(v) = view
                                    && let Some(&pos) = cache_var_to_pos.get(&v.get_symbol())
                                {
                                    required.insert(pos);
                                    false
                                } else if !aliases.is_empty()
                                    && let AtomView::Fun(call) = view
                                    && call.get_symbol() == alias_sym
                                    && call.get_nargs() == 1
                                    && let Ok(idx) = usize::try_from(call.get(0))
                                {
                                    referenced_aliases.insert(idx);
                                    false
                                } else {
                                    true
                                }
                            });
                            for idx in referenced_aliases {
                                if let Some((_, alias_pos, _)) = aliases.get(idx) {
                                    required.extend(alias_pos.iter().copied());
                                }
                            }
                            let mut required = required.into_iter().collect::<Vec<_>>();
                            required.sort_unstable();
                            required
                        };

                        let mut populated = HashMap::new();
                        // Share one generated component function across identical
                        // collected bodies (e.g. diagonal color-metric copies).
                        let mut canonical_bodies = HashMap::<&Atom, (Atom, Vec<usize>)>::new();
                        for (index, body) in entries_collected {
                            let (canonical_index, positions) = match canonical_bodies.get(body) {
                                Some((canonical_index, positions)) => {
                                    (canonical_index.clone(), positions.clone())
                                }
                                None => {
                                    let positions = argument_positions(body);
                                    canonical_bodies
                                        .insert(body, (index.clone(), positions.clone()));
                                    let rhs = rebind(body);
                                    // Each component keeps the family inlining policy, so an
                                    // inlined body shares its work through caller-scope CSE
                                    // rather than becoming an opaque per-component call.
                                    generated.push(FnMapEntry {
                                        inlining,
                                        is_alias: false,
                                        lhs: FunctionBuilder::new(component_symbol)
                                            .add_args(&tags)
                                            .add_arg(index)
                                            .add_args(
                                                positions
                                                    .iter()
                                                    .map(|position| &formal_args[*position]),
                                            )
                                            .finish(),
                                        rhs,
                                        tags: [tags.clone(), vec![index.clone()]].concat(),
                                        args: positions
                                            .iter()
                                            .map(|position| definition.args[*position].clone())
                                            .collect(),
                                    });
                                    (index.clone(), positions)
                                }
                            };
                            populated.insert(index.clone(), (canonical_index, positions));
                        }
                        if dimensions.is_empty() {
                            if populated.is_empty() {
                                Atom::Zero
                            } else {
                                let (canonical_index, positions) =
                                    &populated[&function!(AIND_SYMBOLS.cind)];
                                FunctionBuilder::new(component_symbol)
                                    .add_args(&tags)
                                    .add_arg(canonical_index)
                                    .add_args(positions.iter().map(|index| &formal_args[*index]))
                                    .finish()
                            }
                        } else {
                            let rebound_slots = logical_slots.iter().map(&rebind);
                            let shadow = FunctionBuilder::new(shadow_symbol)
                                .add_args(&tags)
                                .add_args(&formal_args)
                                .add_args(rebound_slots)
                                .finish();
                            components.insert(
                                (family_index, term_index),
                                (dimensions.clone(), populated, formal_args.len()),
                            );
                            shadow
                        }
                    }
                }
            };
            if let Some(key) = canonical_key {
                let canonical_shadow =
                    formals_to_cache_vars(&shadow, &formal_positions, max_formal_bytes);
                canonical_families.insert(key, canonical_shadow);
            }
            shadows.insert(family_index, (shadow, formal_positions, max_formal_bytes));
        }
        #[cfg(test)]
        COMPONENT_COLLECTION_TEST_STATE.with(|state| {
            if let Some((_, counts)) = state.borrow_mut().as_mut() {
                *counts = [
                    component_collection_requests,
                    component_collection_cache_hits,
                    component_collection_unique_inputs,
                ];
            }
        });
        crate::debug_tags!(#generation, #profile, #summary;
            stage = "evaluator_stack_numerator_families_prepared",
            elapsed_ms = family_preparation_started.elapsed().as_secs_f64() * 1000.0,
            referenced_families = referenced.len(), generated_definitions = generated.len(),
            component_collection_requests,
            component_collection_cache_hits,
            component_collection_unique_inputs,
            family_cache_hits = family_cache.hits - cache_hits_before,
            family_cache_misses = family_cache.misses - cache_misses_before,
            "Prepared shared numerator scalar components"
        );
        let down_symbol = Atom::from(DualConciousIndex::Down(0))
            .as_fun_view()
            .unwrap()
            .get_symbol();
        let lower_component_call = |call: FunView<'_>| -> Result<Atom> {
            let mut args = call.iter();
            let family = args.next().and_then(|family| usize::try_from(family).ok());
            let term = args.next().and_then(|term| usize::try_from(term).ok());
            let (Some(family), Some(term)) = (family, term) else {
                return Err(eyre!("invalid numerator tensor component family tags"));
            };
            let (dimensions, populated, argument_count) = components
                .get(&(family, term))
                .ok_or_else(|| eyre!("unknown numerator tensor component family"))?;
            if call.get_nargs() != argument_count + 3 {
                return Err(eyre!("invalid numerator tensor component argument count"));
            }
            let AtomView::Fun(index) = call.get(argument_count + 2) else {
                return Err(eyre!("invalid numerator tensor component index"));
            };
            let valid_index = index.get_symbol() == AIND_SYMBOLS.cind
                && index.get_nargs() == dimensions.len()
                && index
                    .iter()
                    .zip(dimensions)
                    .all(|(index, (dimension, down))| {
                        let index = if *down {
                            let AtomView::Fun(wrapper) = index else {
                                return false;
                            };
                            if wrapper.get_symbol() != down_symbol || wrapper.get_nargs() != 1 {
                                return false;
                            }
                            wrapper.get(0)
                        } else {
                            index
                        };
                        matches!(index, AtomView::Num(number)
                        if matches!(number.get_coeff_view(),
                            CoefficientView::Natural(i, 1, 0, 1)
                                if usize::try_from(i).is_ok_and(|i| i < *dimension)))
                    });
            if !valid_index {
                return Err(eyre!("invalid numerator tensor component index"));
            }
            let index = AtomView::Fun(index);
            let Some((canonical_index, positions)) = populated.get(index.get_data()) else {
                return Ok(Atom::Zero);
            };
            let mut lowered = FunctionBuilder::new(component_symbol)
                .add_arg(family)
                .add_arg(term)
                .add_arg(canonical_index);
            // Argument positions are sorted, so a single pass through the
            // original call binds the selected formals without copying others.
            let mut next_argument = 0;
            for &position in positions {
                let argument = args
                    .nth(position - next_argument)
                    .expect("a populated component uses its validated formal signature");
                lowered = lowered.add_arg(argument);
                next_argument = position + 1;
            }
            Ok(lowered.finish())
        };
        let lower_components = |atom: Atom| -> Result<Atom> {
            if let AtomView::Fun(call) = atom.as_view()
                && call.get_symbol() == shadow_symbol
            {
                return lower_component_call(call);
            }
            if !atom.contains_symbol(shadow_symbol) {
                return Ok(atom);
            }
            let mut error = None;
            let atom = atom.replace_map(|view, _, out| {
                if let AtomView::Fun(call) = view
                    && call.get_symbol() == shadow_symbol
                {
                    match lower_component_call(call) {
                        Ok(lowered) => **out = lowered,
                        Err(report) => error = Some(report),
                    }
                }
            });
            if let Some(error) = error {
                return Err(error);
            }
            Ok(atom)
        };
        let lower_shadow_components = |mut param: ParamTensor<ShadowedStructure<Aind>>| {
            param.tensor = match param.tensor {
                DataTensor::Dense(dense) => {
                    // Lowering an absent component gives an exact zero. The
                    // source and destination share flat order, so keep the
                    // surviving entries directly without allocating a second
                    // dense buffer or converting each index through coordinates.
                    let mut sparse = SparseTensor::empty(dense.structure, Atom::Zero);
                    for (index, value) in dense.data.into_iter().enumerate() {
                        let lowered = lower_components(value)?;
                        if lowered != Atom::Zero {
                            sparse.elements.insert(FlatIndex::from(index), lowered);
                        }
                    }
                    DataTensor::Sparse(sparse)
                }
                DataTensor::Sparse(mut sparse) => DataTensor::Sparse(
                    sparse.map_data_ref_mut_result(|value| lower_components(mem::take(value)))?,
                ),
            };
            Ok(param)
        };
        let collect_monomial_basis_sums = |root: AtomView<'_>| -> Atom {
            if monomial_slices.is_empty() {
                return root.to_owned();
            }
            let is_basis_call = |view: AtomView<'_>| -> bool {
                let AtomView::Fun(call) = view else {
                    return false;
                };
                if call.get_symbol() != shadow_symbol && call.get_symbol() != component_symbol {
                    return false;
                }
                if call.get_nargs() < 2 {
                    return false;
                }
                let (Ok(fam), Ok(term)) =
                    (usize::try_from(call.get(0)), usize::try_from(call.get(1)))
                else {
                    return false;
                };
                monomial_slices.contains(&(fam, term))
            };
            let is_pure_scalar = |view: AtomView<'_>| -> bool {
                !view.contains_symbol(shadow_symbol)
                    && !view.contains_symbol(component_symbol)
                    && !view.is_tensorial(StrictTensorFilter::Tagged)
            };
            let extract_single_basis = |view: AtomView<'_>| -> Option<(Atom, Atom)> {
                if is_basis_call(view) {
                    return Some((Atom::num(1), view.to_owned()));
                }
                let AtomView::Mul(product) = view else {
                    return None;
                };
                let mut basis: Option<Atom> = None;
                let mut scalars = Vec::new();
                for factor in product {
                    if is_basis_call(factor) {
                        if basis.is_some() {
                            return None;
                        }
                        basis = Some(factor.to_owned());
                    } else if is_pure_scalar(factor) {
                        scalars.push(factor.to_owned());
                    } else {
                        return None;
                    }
                }
                let basis = basis?;
                let coeff = if scalars.is_empty() {
                    Atom::num(1)
                } else {
                    Atom::mul_many(scalars)
                };
                Some((coeff, basis))
            };
            let extract_linear_basis = |view: AtomView<'_>| -> Option<Vec<(Atom, Atom)>> {
                if let Some(single) = extract_single_basis(view) {
                    return Some(vec![single]);
                }
                let AtomView::Add(sum) = view else {
                    return None;
                };
                let mut pairs = Vec::new();
                for term in sum {
                    pairs.push(extract_single_basis(term)?);
                }
                (!pairs.is_empty()).then_some(pairs)
            };
            type LinearBasisExtractor<'a> = dyn Fn(AtomView<'_>) -> Option<Vec<(Atom, Atom)>> + 'a;
            fn walk(
                view: AtomView<'_>,
                shadow_symbol: Symbol,
                component_symbol: Symbol,
                is_pure_scalar: &dyn Fn(AtomView<'_>) -> bool,
                extract_linear_basis: &LinearBasisExtractor<'_>,
            ) -> Atom {
                if !view.contains_symbol(shadow_symbol) && !view.contains_symbol(component_symbol) {
                    return view.to_owned();
                }
                match view {
                    AtomView::Add(sum) => {
                        let terms = sum
                            .iter()
                            .map(|t| {
                                walk(
                                    t,
                                    shadow_symbol,
                                    component_symbol,
                                    is_pure_scalar,
                                    extract_linear_basis,
                                )
                            })
                            .collect::<Vec<_>>();
                        let mut grouped =
                            std::collections::BTreeMap::<(Atom, Vec<Atom>), Vec<Atom>>::new();
                        let mut passthrough = Vec::new();
                        for term in terms {
                            let factors = match term.as_view() {
                                AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
                                _ => vec![term.as_view()],
                            };
                            let mut basis_pos = None;
                            let mut basis_pairs = None;
                            for (pos, factor) in factors.iter().enumerate() {
                                if let Some(pairs) = extract_linear_basis(*factor) {
                                    basis_pos = Some(pos);
                                    basis_pairs = Some(pairs);
                                    break;
                                }
                            }
                            if let (Some(pos), Some(pairs)) = (basis_pos, basis_pairs) {
                                let mut other_tensors = Vec::new();
                                let mut scalars = Vec::new();
                                for (i, factor) in factors.into_iter().enumerate() {
                                    if i == pos {
                                        continue;
                                    }
                                    if is_pure_scalar(factor) {
                                        scalars.push(factor.to_owned());
                                    } else {
                                        other_tensors.push(factor.to_owned());
                                    }
                                }
                                other_tensors.sort();
                                let scalar_weight = if scalars.is_empty() {
                                    Atom::num(1)
                                } else {
                                    Atom::mul_many(scalars)
                                };
                                for (coeff, basis) in pairs {
                                    grouped
                                        .entry((basis, other_tensors.clone()))
                                        .or_default()
                                        .push(&scalar_weight * &coeff);
                                }
                            } else {
                                passthrough.push(term);
                            }
                        }
                        for ((basis, other_tensors), weight_terms) in grouped {
                            let weight = Atom::add_many(weight_terms);
                            if !weight.is_zero() {
                                let mut prod = Vec::with_capacity(2 + other_tensors.len());
                                prod.push(weight);
                                prod.push(basis);
                                prod.extend(other_tensors);
                                passthrough.push(Atom::mul_many(prod));
                            }
                        }
                        Atom::add_many(passthrough)
                    }
                    AtomView::Mul(product) => {
                        let factors = product
                            .iter()
                            .map(|f| {
                                walk(
                                    f,
                                    shadow_symbol,
                                    component_symbol,
                                    is_pure_scalar,
                                    extract_linear_basis,
                                )
                            })
                            .collect::<Vec<_>>();
                        Atom::mul_many(factors)
                    }
                    AtomView::Fun(call) if call.get_symbol() == Symbol::IF => {
                        let args = call
                            .iter()
                            .map(|a| {
                                walk(
                                    a,
                                    shadow_symbol,
                                    component_symbol,
                                    is_pure_scalar,
                                    extract_linear_basis,
                                )
                            })
                            .collect::<Vec<_>>();
                        Symbol::IF.call_args(args)
                    }
                    _ => view.to_owned(),
                }
            }
            walk(
                root,
                shadow_symbol,
                component_symbol,
                &is_pure_scalar,
                &extract_linear_basis,
            )
        };
        let mut next_raw_inline_index = 0usize;
        let atoms = atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| {
                let lowering_started = std::time::Instant::now();
                let mut lowered_calls = 0usize;
                let shadowed = atom.replace_map(|view, _, out| {
                    let AtomView::Fun(call) = view else {
                        return;
                    };
                    let Some(&tag_count) = tag_counts.get(&call.get_symbol()) else {
                        return;
                    };
                    let tags = call
                        .iter()
                        .take(tag_count)
                        .map(|arg| arg.to_owned())
                        .collect();
                    let family = families[&(call.get_symbol(), tags)];
                    let arguments = call.iter().skip(tag_count).collect::<Vec<_>>();
                    if let Some((raw_expr, interface, formal_positions, max_formal_bytes)) =
                        raw_inline_families.get(&family)
                    {
                        let freshened = freshen_private_indices(
                            raw_expr,
                            interface,
                            &raw_inline_index_prefix,
                            &mut next_raw_inline_index,
                        );
                        let bound = if formal_positions.is_empty() {
                            freshened
                        } else {
                            freshened.replace_map(|part, _, output| {
                                if part.get_data().len() <= *max_formal_bytes
                                    && let Some(position) = formal_positions.get(part.get_data())
                                {
                                    output.set_from_view(&arguments[*position]);
                                }
                            })
                        };
                        out.set_from_view(&bound.as_view());
                        lowered_calls += 1;
                        return;
                    }
                    let (shadow, formal_positions, max_formal_bytes) = &shadows[&family];
                    // Calls and signatures were validated above. Dispatch by their
                    // catalog key, then bind exact formals simultaneously: inserted
                    // arguments must not be visited or substituted a second time.
                    let bound = shadow.replace_map(|part, _, output| {
                        if part.get_data().len() <= *max_formal_bytes
                            && let Some(position) = formal_positions.get(part.get_data())
                        {
                            output.set_from_view(&arguments[*position]);
                        }
                    });
                    out.set_from_view(&bound.as_view());
                    lowered_calls += 1;
                });
                let shadowed = collect_monomial_basis_sums(shadowed.as_view());
                crate::debug_tags!(#generation, #profile, #summary;
                    stage = "evaluator_stack_numerator_calls_lowered",
                    atom_index = index, lowered_calls,
                    input_bytes = atom.as_view().get_byte_size(),
                    output_bytes = shadowed.as_view().get_byte_size(),
                    elapsed_ms = lowering_started.elapsed().as_secs_f64() * 1000.0,
                    "Lowered shared numerator calls by their catalog keys"
                );
                let (root, aliases) = Self::preprocess_atom(
                    &shadowed,
                    index,
                    settings,
                    alias_symbol,
                    Some(&lower_shadow_components),
                )?
                .into_inner_with_aliases();
                let mut result = AliasedAtom::from(lower_components(root)?);
                for (alias, body) in aliases {
                    result.register_alias(alias, lower_components(body)?);
                }
                result.prune();
                Ok(result)
            })
            .collect::<Result<Vec<_>>>()?;
        // Outer projectors can discard populated tensor components. Keep only
        // generated functions reached by the final roots and retained aliases;
        // every original parameter function remains in the cloned builder.
        let generated_keys = generated
            .iter()
            .enumerate()
            .map(|(index, entry)| {
                (
                    (
                        entry.lhs.as_fun_view().unwrap().get_symbol(),
                        entry.tags.clone(),
                    ),
                    index,
                )
            })
            .collect::<HashMap<_, _>>();
        let mut pending = atoms
            .iter()
            .flat_map(|atom| std::iter::once(atom.get_root()).chain(atom.get_aliases().values()))
            .collect::<Vec<_>>();
        let mut reachable = HashSet::new();
        while let Some(body) = pending.pop() {
            let mut error = None;
            body.visitor(&mut |view| {
                let AtomView::Fun(call) = view else {
                    return true;
                };
                if ![component_symbol, coefficient_symbol].contains(&call.get_symbol()) {
                    return true;
                }
                // Generated functions use family, term and component/alias tags.
                let tags = call
                    .iter()
                    .take(3)
                    .map(|arg| arg.to_owned())
                    .collect::<Vec<_>>();
                let Some(&index) = generated_keys.get(&(call.get_symbol(), tags)) else {
                    error = Some("unknown generated numerator function");
                    return false;
                };
                if call.get_nargs() != 3 + generated[index].args.len() {
                    error = Some("invalid generated numerator function arguments");
                    return false;
                }
                if reachable.insert(index) {
                    pending.push(&generated[index].rhs);
                }
                true
            });
            if let Some(error) = error {
                return Err(eyre!(error));
            }
        }
        crate::debug_tags!(#generation, #profile, #summary;
            stage = "evaluator_stack_numerator_components_reachable",
            supplied_families = definitions.len(), referenced_families = referenced.len(),
            generated_definitions = generated.len(), retained_generated_definitions = reachable.len(),
            "Retained numerator functions after outer tensor contraction"
        );
        for (index, entry) in generated.into_iter().enumerate() {
            if reachable.contains(&index) {
                builder
                    .add_function_entry(entry)
                    .map_err(|error| eyre!(error))?;
            }
        }
        Ok((atoms, builder))
    }

    #[instrument(skip_all, err)]
    pub fn new_with_timings<A: AtomCore>(
        atoms: &[A],
        param_builder: &ParamBuilder,
        numerator_definitions: &[Arc<NumeratorDefinition>],
        orientations: &[EdgeVec<Orientation>],
        production_orientation_ids: &[OrientationID],
        dual_shape: Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
    ) -> Result<(Self, EvaluatorBuildTimings)> {
        Self::new_with_timings_and_cache(
            atoms,
            param_builder,
            numerator_definitions,
            orientations,
            production_orientation_ids,
            dual_shape,
            settings,
            None,
        )
    }

    #[instrument(skip_all, err)]
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn new_with_timings_and_cache<A: AtomCore>(
        atoms: &[A],
        param_builder: &ParamBuilder,
        numerator_definitions: &[Arc<NumeratorDefinition>],
        orientations: &[EdgeVec<Orientation>],
        production_orientation_ids: &[OrientationID],
        dual_shape: Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
        family_cache: Option<&mut PreparedNumeratorFamilyCache>,
    ) -> Result<(Self, EvaluatorBuildTimings)> {
        if orientations.len() != production_orientation_ids.len() {
            return Err(eyre!(
                "runtime orientation catalog has {} physical entries but {} exact residue-map IDs",
                orientations.len(),
                production_orientation_ids.len()
            ));
        }
        let _progress_guard =
            crate::processes::enter_detailed_progress_span("Building Evaluator Stack");
        let started = std::time::Instant::now();
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_stack_new_start",
            atom_count = atoms.len(),
            orientation_count = orientations.len(),
            iterative_orientation_optimization = settings.iterative_orientation_optimization,
            inline_numerator_functions = settings.inline_numerator_functions,
            summed_function_map = settings.summed_function_map,
            summed = settings.summed,
            do_algebra = settings.do_algebra,
            "Evaluator timing milestone"
        );
        let mut timings = EvaluatorBuildTimings::default();
        let spenso_started = std::time::Instant::now();
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_stack_parse_atoms_start",
            atom_count = atoms.len(),
            do_algebra = settings.do_algebra,
            "Evaluator timing milestone"
        );
        let alias_symbol = loop {
            let scope = NETWORK_SCALAR_ALIAS_SCOPE.fetch_add(1, Ordering::Relaxed);
            let name = format!("gammalooprs::evaluator_scalar_{scope}");
            if get_symbol!(name.as_str()).is_none() {
                break symbol!(name.as_str());
            }
        };
        let (parsed_atoms, prepared_builder) = Self::preprocess_numerator_families_with_cache(
            atoms,
            param_builder,
            numerator_definitions,
            settings,
            alias_symbol,
            if settings.inline_numerator_functions {
                InliningPolicy::Always
            } else {
                InliningPolicy::Never
            },
            family_cache,
        )?;
        let parsed_atoms = parsed_atoms
            .into_iter()
            .map(|atom| Self::share_scalar_factors(atom, &prepared_builder))
            .collect::<Vec<_>>();
        let param_builder = &prepared_builder;
        timings.spenso_time += spenso_started.elapsed();
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_stack_parse_atoms_done",
            atom_count = parsed_atoms.len(),
            orientation_count = orientations.len(),
            elapsed_ms = timings.spenso_time.as_secs_f64() * 1000.0,
            total_elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
            "Evaluator timing milestone"
        );

        let symbolica_started = std::time::Instant::now();
        let iterative_started = std::time::Instant::now();
        let iterative = if settings.iterative_orientation_optimization {
            Some(
                Self::new_iterative(
                    &parsed_atoms,
                    param_builder,
                    orientations,
                    production_orientation_ids,
                    &dual_shape,
                    settings,
                )
                .with_context(|| "Failed to create iterative evaluator")?,
            )
        } else {
            None
        };
        if settings.iterative_orientation_optimization {
            crate::debug_tags!(#generation, #profile, #compile, #summary;
                stage = "evaluator_stack_new_iterative_done",
                orientation_count = orientations.len(),
                elapsed_ms = iterative_started.elapsed().as_secs_f64() * 1000.0,
                total_elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
                "Evaluator timing milestone"
            );
        }

        let summed_function_map_started = std::time::Instant::now();
        let summed_function_map = if settings.summed_function_map {
            Some(
                Self::new_summed_function_map(
                    &parsed_atoms,
                    param_builder,
                    orientations,
                    production_orientation_ids,
                    &dual_shape,
                    settings,
                )
                .with_context(|| "Failed to create summed function map")?,
            )
        } else {
            None
        };
        if settings.summed_function_map {
            crate::debug_tags!(#generation, #profile, #compile, #summary;
                stage = "evaluator_stack_new_summed_function_map_done",
                orientation_count = orientations.len(),
                elapsed_ms = summed_function_map_started.elapsed().as_secs_f64() * 1000.0,
                total_elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
                "Evaluator timing milestone"
            );
        }

        let summed_started = std::time::Instant::now();
        let summed = if settings.summed {
            Some(
                Self::new_summed(
                    &parsed_atoms,
                    param_builder,
                    orientations,
                    production_orientation_ids,
                    &dual_shape,
                    settings,
                )
                .with_context(|| "Failed to create summed ")?,
            )
        } else {
            None
        };
        if settings.summed {
            crate::debug_tags!(#generation, #profile, #compile, #summary;
                stage = "evaluator_stack_new_summed_done",
                orientation_count = orientations.len(),
                elapsed_ms = summed_started.elapsed().as_secs_f64() * 1000.0,
                total_elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
                "Evaluator timing milestone"
            );
        }

        let single_started = Instant::now();
        // The optional variants have finished borrowing these scalars. Transfer
        // them to the final evaluator instead of retaining a second full copy.
        let single_parametric = Self::new_single_parametric(
            parsed_atoms,
            param_builder,
            orientations,
            production_orientation_ids,
            &dual_shape,
            settings,
        )
        .with_context(|| "Failed to create parametric")?;
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_stack_new_single_parametric_done",
            orientation_count = orientations.len(),
            elapsed_ms = single_started.elapsed().as_secs_f64() * 1000.0,
            total_elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
            "Evaluator timing milestone"
        );
        timings.symbolica_time += symbolica_started.elapsed();
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_stack_new_done",
            atom_count = atoms.len(),
            orientation_count = orientations.len(),
            elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
            spenso_ms = timings.spenso_time.as_secs_f64() * 1000.0,
            symbolica_ms = timings.symbolica_time.as_secs_f64() * 1000.0,
            "Evaluator timing milestone"
        );

        Ok((
            EvaluatorStack {
                explicit_orientation_sum_only: false,
                production_orientation_ids: production_orientation_ids.to_vec(),
                single_parametric,
                iterative,
                summed_function_map,
                summed,
            },
            timings,
        ))
    }

    fn evaluate_parametric<'a, T: FloatLike, OID: IndexLike>(
        &'a mut self,
        mut input: InputParams<'a, T>,
        orientations: SingleOrAllOrientations<'a, OID>,
        evaluation_metadata: &mut EvaluationMetaData,
    ) -> Vec<DualOrNot<Complex<F<T>>>>
    where
        usize: From<OID>,
    {
        let mut result: Option<Vec<DualOrNot<Complex<F<T>>>>> = None;
        for (orientation_id, e) in orientations.iter() {
            input.set_residue_map_id(self.production_orientation_ids[usize::from(orientation_id)]);
            input.set_orientation_values(e);
            let output = evaluate_leaf_evaluator(
                &mut self.single_parametric,
                input.as_slice(),
                evaluation_metadata,
            );
            if let Some(result) = &mut result {
                for (r, v) in result.iter_mut().zip(output) {
                    *r += v;
                }
            } else {
                result = Some(output)
            }
        }
        result.unwrap()
    }

    fn evaluate_iterative<'a, T: FloatLike>(
        &'a mut self,
        input: InputParams<'a, T>,
        evaluation_metadata: &mut EvaluationMetaData,
    ) -> Result<Vec<DualOrNot<Complex<F<T>>>>> {
        let Some((iterative, len)) = &mut self.iterative else {
            return Err(eyre!(
                "Iterative evaluator not available. Regenerate with iterative set to true."
            ));
        };

        let output = evaluate_leaf_evaluator(iterative, input.as_slice(), evaluation_metadata);
        if *len == 0 {
            return Err(eyre!("Iterative evaluator has no generated orientations"));
        }

        let mut values = output.into_iter();
        let mut result = Vec::with_capacity(values.len() / *len);
        while let Some(mut sum) = values.next() {
            for _ in 1..*len {
                sum += values
                    .next()
                    .ok_or_else(|| eyre!("Iterative evaluator returned an incomplete group"))?;
            }
            result.push(sum);
        }
        Ok(result)
    }

    fn evaluate_summed_fnmap<'a, T: FloatLike>(
        &'a mut self,
        input: InputParams<'a, T>,
        evaluation_metadata: &mut EvaluationMetaData,
    ) -> Result<Vec<DualOrNot<Complex<F<T>>>>> {
        let Some(summed_function_map) = &mut self.summed_function_map else {
            return Err(eyre!(
                "Runtime requested evaluator_method=SummedFunctionMap, but this integrand was generated without a summed function-map evaluator. Regenerate with global.generation.evaluator.summed_function_map=true, or set process runtime general.evaluator_method=SingleParametric."
            ));
        };

        // if let Some(exprs) = &summed_function_map.exprs {
        //     for e in exprs {
        //         debug!(expr=%e.log_print(None),"Summed evaluator");
        //     }
        // }

        Ok(evaluate_leaf_evaluator(
            summed_function_map,
            input.as_slice(),
            evaluation_metadata,
        ))
    }

    fn evaluate_summed<'a, T: FloatLike>(
        &'a mut self,
        input: InputParams<'a, T>,
        evaluation_metadata: &mut EvaluationMetaData,
    ) -> Result<Vec<DualOrNot<Complex<F<T>>>>> {
        let Some(summed) = &mut self.summed else {
            return Err(eyre!(
                "Summed evaluator not available. Regenerate with summed set to true."
            ));
        };

        Ok(evaluate_leaf_evaluator(
            summed,
            input.as_slice(),
            evaluation_metadata,
        ))
    }
    #[instrument(
        name = "evaluate",
        level = "debug",
        skip(
            self,
            input,
            orientations,
            settings,
            evaluation_metadata,
        ),
        fields(
            num_orientations = orientations.len(),
            method = ?settings.general.evaluator_method,
        )
    )]
    pub fn evaluate<'a, T: FloatLike, OID: IndexLike>(
        &'a mut self,
        input: InputParams<'a, T>,
        orientations: SingleOrAllOrientations<'a, OID>,
        settings: &RuntimeSettings,
        evaluation_metadata: &mut EvaluationMetaData,
    ) -> Result<Vec<DualOrNot<Complex<F<T>>>>>
    where
        usize: From<OID>,
    {
        if self.explicit_orientation_sum_only {
            if !orientations.is_all() {
                return Err(eyre!(
                    "An explicit orientation-sum evaluator already contains the complete orientation sum and cannot select an individual orientation"
                ));
            }

            // LTD may compile additional layouts of this same complete sum.
            // CFF explicit-sum stacks retain their single-parametric program.
            match settings.general.evaluator_method {
                EvaluatorMethod::Iterative if self.iterative.is_some() => {
                    return self.evaluate_iterative(input, evaluation_metadata);
                }
                EvaluatorMethod::SummedFunctionMap if self.summed_function_map.is_some() => {
                    return self.evaluate_summed_fnmap(input, evaluation_metadata);
                }
                EvaluatorMethod::Summed if self.summed.is_some() => {
                    return self.evaluate_summed(input, evaluation_metadata);
                }
                _ => {}
            }

            // The atom already contains the complete orientation sum, so
            // applying orientation selection again would double count it.
            return Ok(evaluate_leaf_evaluator(
                &mut self.single_parametric,
                input.as_slice(),
                evaluation_metadata,
            ));
        }

        if !orientations.is_all()
            && !matches!(
                settings.general.evaluator_method,
                EvaluatorMethod::SingleParametric
            )
        {
            return Err(eyre!(
                "Runtime evaluator_method={:?} cannot select individual orientations; use SingleParametric for Monte Carlo sampling or runtime filtering over orientations.",
                settings.general.evaluator_method
            ));
        }

        match settings.general.evaluator_method {
            EvaluatorMethod::SingleParametric => {
                Ok(self.evaluate_parametric(input, orientations, evaluation_metadata))
            }
            EvaluatorMethod::Iterative => self.evaluate_iterative(input, evaluation_metadata),
            EvaluatorMethod::SummedFunctionMap => {
                self.evaluate_summed_fnmap(input, evaluation_metadata)
            }
            EvaluatorMethod::Summed => self.evaluate_summed(input, evaluation_metadata),
        }
    }

    #[instrument(
          name = "compile",
          level = "info",
          skip(self, path, name, frozen_mode),
          fields(
              name = %name.as_ref(),
              path = %path.as_ref().display(),
          )
      )]
    pub fn compile(
        &mut self,
        name: impl AsRef<str>,
        path: impl AsRef<Path>,
        frozen_mode: &FrozenCompilationMode,
    ) -> Result<()> {
        let name = name.as_ref();
        self.single_parametric.compile_external(
            path.as_ref().join(name).with_extension("cpp"),
            name,
            path.as_ref().join(name).with_extension("so"),
            frozen_mode,
        )?;

        if let Some((iterative, _)) = &mut self.iterative {
            iterative.compile_external(
                path.as_ref()
                    .join(format!("{}_iterative", name))
                    .with_extension("cpp"),
                format!("{}_iterative", name),
                path.as_ref()
                    .join(format!("{}_iterative", name))
                    .with_extension("so"),
                frozen_mode,
            )?;
        }

        if let Some(summed_function_map) = &mut self.summed_function_map {
            summed_function_map.compile_external(
                path.as_ref()
                    .join(format!("{}_summed_function_map", name))
                    .with_extension("cpp"),
                format!("{}_summed_function_map", name),
                path.as_ref()
                    .join(format!("{}_summed_function_map", name))
                    .with_extension("so"),
                frozen_mode,
            )?;
        }

        if let Some(summed) = &mut self.summed {
            summed.compile_external(
                path.as_ref()
                    .join(format!("{}_summed", name))
                    .with_extension("cpp"),
                format!("{}_summed", name),
                path.as_ref()
                    .join(format!("{}_summed", name))
                    .with_extension("so"),
                frozen_mode,
            )?;
        }
        Ok(())
    }

    pub(crate) fn for_each_generic_evaluator_mut(
        &mut self,
        mut f: impl FnMut(&mut GenericEvaluator) -> Result<()>,
    ) -> Result<()> {
        f(&mut self.single_parametric)?;

        if let Some((iterative, _)) = &mut self.iterative {
            f(iterative)?;
        }

        if let Some(summed_function_map) = &mut self.summed_function_map {
            f(summed_function_map)?;
        }

        if let Some(summed) = &mut self.summed {
            f(summed)?;
        }

        Ok(())
    }
}

/// Dual shape and statically zero `(parameter, derivative component)` seeds.
type EvaluatorDualConfig = (Vec<Vec<usize>>, Vec<(usize, usize)>);

#[derive(Clone, Encode, Decode, Debug)]
#[trait_decode(trait = GammaLoopContext)]
pub struct GenericEvaluator {
    /// Stored roots when `store_atom` is enabled; evaluate them with the
    /// associated function map, including the definitions in `fn_map_entries`.
    pub exprs: Option<Vec<Atom>>,
    /// Stored function-map entries, including retained scalar alias definitions.
    pub fn_map_entries: Vec<FnMapEntry>,
    pub exprs_len: usize,
    pub backend_policy: EvaluatorBackendPolicy,
    pub rational: Option<ExpressionEvaluator<symbolica::domains::float::Complex<Rational>>>,
    pub f64_compiled: Option<CompiledCode<Complex<f64>>>,
    pub f64_eager: ExpressionEvaluator<Complex<F<f64>>>,
    pub f128: ExpressionEvaluator<Complex<F<f128>>>,
    pub dual_shape: Option<Vec<Vec<usize>>>,
    pub arb: ExpressionEvaluator<Complex<F<ArbPrec>>>,
    /// Only sampling programs warm this source lane; physical evaluators keep it empty.
    pub(crate) sampling_fixed256: RuntimeCache<ExpressionEvaluator<Complex<F<SamplingFloat>>>>,
    pub(crate) loaded_f64_compiled: RuntimeCache<CompiledComplexEvaluatorSpenso>,
    pub(crate) symjit_f64: RuntimeCache<SymjitComplexEvaluatorGL>,
    pub(crate) active_f64_backend: RuntimeCache<ActiveF64Backend>,
    /// Axes of the flat inputs, bound before native code is generated.
    input_phases: RuntimeCache<Vec<InputPhase>>,
    /// Four-point entry point of the loaded assembly library, if it has one.
    pub(crate) batch_f64: RuntimeCache<BatchKernel>,
}

impl GenericEvaluator {
    /// Declare the axes of the parameters which feed this evaluator. The native
    /// code generated from here on relies on them. `phases` describes the
    /// parameters of the builder this evaluator was generated from; the
    /// derivative components of a parameter share its axis, but not its sign.
    pub(crate) fn bind_input_phases(&mut self, phases: &[InputPhase]) {
        let derivatives = self
            .dual_shape
            .as_ref()
            .map_or(0, |shape| shape.len().saturating_sub(1));
        self.input_phases.set(
            phases
                .iter()
                .flat_map(|&phase| {
                    iter::once(phase).chain(iter::repeat_n(phase.axis(), derivatives))
                })
                .collect(),
        );
    }

    /// The `f64` program with its real values in real arithmetic, if the axes of
    /// the inputs are known and the program can be followed along them.
    fn axis_program(&self) -> Option<AxisProgram> {
        let phases = self.input_phases.as_ref()?;
        AxisProgram::new(&self.f64_eager.export_instructions(), phases)
            .inspect_err(|reason| {
                crate::debug_tags!(#generation, #compile, #summary;
                    reason = %reason,
                    "Evaluator stays in complex arithmetic"
                );
            })
            .ok()
    }

    pub(crate) fn into_eager_only(mut self) -> Self {
        self.backend_policy = EvaluatorBackendPolicy::EagerOnly;
        self.activate_eager_only();
        self
    }

    fn activate_eager_only(&mut self) {
        self.f64_compiled = None;
        self.activate_eager();
    }

    fn is_eager_only(&self) -> bool {
        matches!(self.backend_policy, EvaluatorBackendPolicy::EagerOnly)
    }

    pub(crate) fn compute_out_size(&self) -> usize {
        let number_type_size = if let Some(dual_shape) = &self.dual_shape {
            dual_shape.len()
        } else {
            1
        };

        number_type_size * self.exprs_len
    }

    pub(crate) fn compile_external(
        &mut self,
        cpp_path: impl AsRef<Path>,
        function_name: impl AsRef<str>,
        lib_path: impl AsRef<Path>,
        frozen_mode: &FrozenCompilationMode,
    ) -> Result<()> {
        if self.is_eager_only() {
            self.activate_eager_only();
            return Ok(());
        }

        let compile_options = frozen_mode
            .to_symbolica_compile_options()
            .ok_or_else(|| eyre!("Frozen mode {frozen_mode} is not externally compiled"))?;
        let has_x64_assembly = matches!(frozen_mode, FrozenCompilationMode::Assembly(_))
            && InlineASM::default() == InlineASM::X64;
        let axis_program = has_x64_assembly.then(|| self.axis_program()).flatten();
        let assembly_path = match axis_program {
            Some(program) => {
                Self::write_axis_source(&program, cpp_path.as_ref(), function_name.as_ref())?
            }
            None => None,
        };
        let (exported, compile_options) = match &assembly_path {
            Some(assembly_path) => {
                let assembly_path = assembly_path.to_str().ok_or_else(|| {
                    eyre!("Assembly path {} is not UTF-8", assembly_path.display())
                })?;
                // The body is assembled as such, whichever language the custom
                // arguments select, and linked with its C++ wrapper.
                let compile_options = ["-x", "assembler", assembly_path, "-x", "none"]
                    .into_iter()
                    .fold(compile_options, |options, argument| options.arg(argument));
                (
                    ExportedCode::new(cpp_path.as_ref(), function_name.as_ref().to_owned()),
                    compile_options,
                )
            }
            None => (
                self.f64_eager
                    .export_cpp::<Complex<f64>>(
                        cpp_path.as_ref(),
                        function_name.as_ref(),
                        frozen_mode.export_settings(),
                    )
                    .map_err(|err| eyre!(err))?,
                compile_options,
            ),
        };
        let compiled = exported
            .compile(lib_path.as_ref(), compile_options)
            .map_err(|err| eyre!(err))?;
        let loaded = compiled.load().map_err(|err| eyre!(err))?;

        self.f64_compiled = Some(compiled);
        self.loaded_f64_compiled.set(loaded);
        self.symjit_f64.invalidate();
        let backend = ActiveF64Backend::from_frozen_mode(frozen_mode);
        self.load_batch_kernel(backend);
        self.active_f64_backend.set(backend);
        Ok(())
    }

    /// Write the native code of `program`: the assembly of its body next to
    /// `cpp_path`, with the extension `s`, and to `cpp_path` the C++ entry point
    /// `function_name`, which calls it. A large program also gets a four-point
    /// entry point. Returns the path of the assembly, unless the program has no
    /// native code. The assembly is written as it is generated, so that little
    /// of it is held in memory.
    fn write_axis_source(
        program: &AxisProgram,
        cpp_path: &Path,
        function_name: &str,
    ) -> Result<Option<PathBuf>> {
        let name = Complex::<f64>::construct_function_name(function_name);
        let assembly_path = cpp_path.with_extension("s");
        let mut assembly = BufWriter::new(File::create(&assembly_path)?);
        let scalar = match program.export_x64(&name, &mut assembly) {
            Ok(entry) => entry,
            Err(ExportError::Unsuitable(reason)) => {
                drop(assembly);
                fs::remove_file(&assembly_path)?;
                crate::debug_tags!(#generation, #compile, #summary;
                    reason = %reason,
                    "Evaluator stays in complex arithmetic"
                );
                return Ok(None);
            }
            Err(error) => return Err(error.into()),
        };
        // The library of a large program also evaluates four points per call
        // where the processor allows it. The entry point above stays unchanged.
        let batch_start = assembly.stream_position()?;
        let batch_name =
            Complex::<f64>::construct_function_name(&format!("{function_name}{BATCH_SUFFIX}"));
        let batch = program.export_avx2(&batch_name, MIN_INSTRUCTIONS, &mut assembly);
        let assembly = assembly.into_inner().map_err(IntoInnerError::into_error)?;
        let batch = match batch {
            Ok(entry) => Some(entry),
            Err(ExportError::Unsuitable(reason)) => {
                // The library keeps the scalar body alone.
                assembly.set_len(batch_start)?;
                crate::debug_tags!(#generation, #compile, #summary;
                    reason = %reason,
                    "Evaluator evaluates one point per call"
                );
                None
            }
            Err(error) => return Err(error.into()),
        };
        let assembly_bytes = assembly.metadata()?.len();
        drop(assembly);
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_assembly_written",
            function = %name,
            scalar_instructions = scalar.instructions,
            batch_instructions = batch.as_ref().map_or(0, |entry| entry.instructions),
            assembly_bytes,
            "Evaluator assembly written"
        );
        let mut wrapper = File::create(cpp_path)?;
        wrapper.write_all(CPP_PRELUDE.as_bytes())?;
        wrapper.write_all(scalar.cpp.as_bytes())?;
        if let Some(batch) = batch {
            wrapper.write_all(batch.cpp.as_bytes())?;
        }
        Ok(Some(assembly_path))
    }

    /// Bind the four-point entry point of an assembly library, if it has one.
    fn load_batch_kernel(&mut self, backend: ActiveF64Backend) {
        let output_len = self.compute_out_size();
        match self.f64_compiled.as_ref() {
            Some(compiled) if backend == ActiveF64Backend::Assembly => {
                match BatchKernel::load(compiled, output_len) {
                    Some(kernel) => self.batch_f64.set(kernel),
                    None => self.batch_f64.invalidate(),
                }
            }
            _ => self.batch_f64.invalidate(),
        }
    }

    pub(crate) fn activate_eager(&mut self) {
        self.loaded_f64_compiled.invalidate();
        self.symjit_f64.invalidate();
        self.batch_f64.invalidate();
        self.active_f64_backend.set(ActiveF64Backend::Eager);
    }

    pub(crate) fn activate_symjit(&mut self, options: &CompilationOptionsSnapshot) -> Result<()> {
        if self.is_eager_only() {
            self.activate_eager_only();
            return Ok(());
        }

        // Use the same numeric program as eager and external compilation. Rational
        // constant slots (such as pi) remain placeholders until domain mapping.
        // SymJIT cannot compact some complex temporary layouts. Direct translation
        // emits real branches and forces O2. The configured level (capped at O2)
        // and cse=false only affect indirect translation: its function-result cache
        // crosses inactive branches, and optimization can drop stores that later
        // calls still read. Symbolica already shares expressions in this program.
        let evaluator = self
            .f64_eager
            .clone()
            .map_coeff(&|c| SymComplex::new(c.re.0, c.im.0))
            .jit_compile(
                JITCompilationSettings::new()
                    .direct_translation(options.jit_direct_translation)
                    .optimization_level(usize::from(options.optimization_level).min(2) as u8)
                    .with_option("compact", "false")
                    .with_option("cse", "false"),
            )
            .map_err(|err| eyre!(err))?;
        self.loaded_f64_compiled.invalidate();
        self.batch_f64.invalidate();
        self.symjit_f64.set(SymjitComplexEvaluatorGL(evaluator));
        self.active_f64_backend.set(ActiveF64Backend::Symjit);
        Ok(())
    }

    pub(crate) fn activate_external_from_artifact(
        &mut self,
        backend: ActiveF64Backend,
    ) -> Result<()> {
        if self.is_eager_only() {
            self.activate_eager_only();
            return Ok(());
        }

        let compiled = self
            .f64_compiled
            .as_ref()
            .ok_or_else(|| eyre!("No external compiled artifact is stored for this evaluator"))?;
        let loaded = compiled.load().map_err(|err| eyre!(err))?;
        self.symjit_f64.invalidate();
        self.loaded_f64_compiled.set(loaded);
        self.load_batch_kernel(backend);
        self.active_f64_backend.set(backend);
        Ok(())
    }

    /// Evaluate the `f64` program at up to [`LANES`] points, each with the
    /// output layout of [`GenericEvaluatorFloat::get_evaluator`]. An assembly
    /// library evaluates them in one call where it can; every other backend
    /// evaluates one point after the other. Lane batch scopes do not affect it.
    ///
    /// # Panics
    /// Panics without points, with more than [`LANES`] of them, or if `out`
    /// does not hold one buffer of [`Self::compute_out_size`] values per point.
    pub fn evaluate_batch(
        &mut self,
        params: &[&[Complex<F<f64>>]],
        out: &mut [&mut [Complex<F<f64>>]],
    ) {
        assert!((1..=LANES).contains(&params.len()) && params.len() == out.len());
        if self.has_batch_kernel()
            && let Some(kernel) = self.batch_f64.as_mut()
        {
            // `Complex<F<f64>>` is a transparent wrapper of `Complex<f64>`.
            let params = params
                .iter()
                .map(|&point| unsafe {
                    mem::transmute::<&[Complex<F<f64>>], &[Complex<f64>]>(point)
                })
                .collect::<Vec<_>>();
            let mut out = out
                .iter_mut()
                .map(|point| unsafe {
                    mem::transmute::<&mut [Complex<F<f64>>], &mut [Complex<f64>]>(&mut **point)
                })
                .collect::<Vec<_>>();
            kernel.evaluate(&params, &mut out);
            return;
        }
        for (point, out) in params.iter().zip(out.iter_mut()) {
            self.evaluate_f64(point, out);
        }
    }

    /// Whether the active `f64` backend evaluates four points per call.
    pub(crate) fn has_batch_kernel(&self) -> bool {
        self.active_f64_backend() == ActiveF64Backend::Assembly && self.batch_f64.as_ref().is_some()
    }

    /// Evaluate the active `f64` backend at one point. `out` holds
    /// [`Self::compute_out_size`] values.
    fn evaluate_f64(&mut self, params: &[Complex<F<f64>>], out: &mut [Complex<F<f64>>]) {
        match self.active_f64_backend() {
            ActiveF64Backend::Eager => {
                self.f64_eager.evaluate(params, out);
            }
            ActiveF64Backend::Cpp | ActiveF64Backend::Assembly => {
                let compiled = self
                    .loaded_f64_compiled
                    .as_mut()
                    .expect("compiled f64 backend should be activated before evaluation");
                unsafe {
                    compiled.evaluate(
                        mem::transmute::<&[Complex<F<f64>>], &[Complex<f64>]>(params),
                        mem::transmute::<&mut [Complex<F<f64>>], &mut [Complex<f64>]>(out),
                    );
                }
            }
            ActiveF64Backend::Symjit => {
                let compiled = self
                    .symjit_f64
                    .as_mut()
                    .expect("symjit f64 backend should be activated before evaluation");
                compiled.evaluate(params, out);
            }
        }
    }

    /// Serve a call of a leaf program under the current lane batch scope, and
    /// return whether `out` holds the result. While recording, every leaf
    /// program returns zeros, and those with a four-point entry point remember
    /// their arguments; the others cost nothing.
    fn intercept_leaf_f64(
        &mut self,
        params: &[Complex<F<f64>>],
        out: &mut [Complex<F<f64>>],
    ) -> bool {
        let batched = self.has_batch_kernel();
        match self.batch_f64.as_mut() {
            Some(kernel) if batched => unsafe {
                kernel.intercept(
                    mem::transmute::<&[Complex<F<f64>>], &[Complex<f64>]>(params),
                    mem::transmute::<&mut [Complex<F<f64>>], &mut [Complex<f64>]>(out),
                )
            },
            _ if lane_batch::is_recording() => {
                out.fill(Complex::default());
                true
            }
            _ => false,
        }
    }

    /// The values of the program from its `f64` outputs at one point.
    fn f64_outputs(&self, out: Vec<Complex<F<f64>>>) -> Vec<DualOrNot<Complex<F<f64>>>> {
        if let Some(dual_shape) = &self.dual_shape {
            let dual_builder = HyperDual::<Complex<F<f64>>>::new(dual_shape.clone());
            let dual_size = dual_builder.values.len();

            out.chunks(dual_size)
                .map(|chunk| DualOrNot::Dual(new_from_values(&dual_builder, chunk)))
                .collect()
        } else {
            out.into_iter().map(DualOrNot::NonDual).collect()
        }
    }

    pub(crate) fn has_external_compiled_artifact(&self) -> bool {
        self.is_eager_only() || self.f64_compiled.is_some()
    }

    pub(crate) fn active_f64_backend(&self) -> ActiveF64Backend {
        if self.is_eager_only() {
            return ActiveF64Backend::Eager;
        }

        self.active_f64_backend
            .as_ref()
            .copied()
            .unwrap_or(ActiveF64Backend::Eager)
    }

    pub(crate) fn new_from_builder<I: IntoIterator<Item: Into<AliasedAtom>>>(
        atoms: I,
        builder: &ParamBuilder<f64>,
        dual_shape: Option<Vec<Vec<usize>>>,
        optimization_settings: OptimizationSettings,
        settings: &EvaluatorSettings,
    ) -> Result<Self> {
        let params: Vec<Atom> = (&builder.pairs)
            .into_iter()
            .flat_map(|p| p.params.clone())
            .collect();

        let dual_dim = dual_shape.as_ref().map_or(1, Vec::len);
        let real_params = builder.pairs.real_param_indices(
            dual_dim,
            params.len(),
            builder.values.first().map(Vec::as_slice),
        );
        let dual_config = dual_shape.map(|shape| {
            let zero_components = builder
                .pairs
                .constant_dual_zero_components(shape.len(), params.len());
            (shape, zero_components)
        });

        Self::new_from_raw_params_impl(
            atoms,
            &params,
            &builder.fn_map,
            builder.reps.clone(),
            optimization_settings,
            dual_config,
            &real_params,
            settings,
        )
    }

    pub(crate) fn new_from_raw_params<I: IntoIterator<Item: Into<AliasedAtom>>>(
        atoms: I,
        params: &[Atom],
        fn_map: &FunctionMap,
        fn_map_entries: Vec<FnMapEntry>,
        optimization_settings: OptimizationSettings,
        dual_config: Option<EvaluatorDualConfig>,
        settings: &EvaluatorSettings,
    ) -> Result<Self> {
        Self::new_from_raw_params_impl(
            atoms,
            params,
            fn_map,
            fn_map_entries,
            optimization_settings,
            dual_config,
            &[],
            settings,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn new_from_raw_params_impl<I: IntoIterator<Item: Into<AliasedAtom>>>(
        atoms: I,
        params: &[Atom],
        fn_map: &FunctionMap,
        mut fn_map_entries: Vec<FnMapEntry>,
        optimization_settings: OptimizationSettings,
        dual_config: Option<EvaluatorDualConfig>,
        real_params: &[usize],
        settings: &EvaluatorSettings,
    ) -> Result<Self> {
        // Known-zero seed components belong to the compiled program. Supplying
        // them to Symbolica avoids evaluating a zero tangent times a singular
        // derivative of a prepared-only subexpression, such as sqrt(m) at m=0.
        // The serialized shape and input layout stay unchanged; simplification
        // is retained in the rational program and every native specialization.
        let (dual_shape, zero_components) =
            dual_config.map_or((None, Vec::new()), |(shape, zeros)| (Some(shape), zeros));
        if let Some(shape) = &dual_shape
            && zero_components.iter().any(|&(parameter, component)| {
                parameter >= params.len() || component == 0 || component >= shape.len()
            })
        {
            return Err(eyre!(
                "statically zero dual seeds must refer to valid derivative components"
            ));
        }
        let evaluator_replacements = if settings.do_fn_map_replacements {
            fn_map_entries
                .iter()
                .filter(|entry| entry.inlining != InliningPolicy::Never)
                .map(|entry| entry.replacement())
                .collect::<Vec<_>>()
        } else {
            Vec::new()
        };

        // Vakint and older Symbolica states represent the imaginary unit as a
        // symbolic constant. The evaluator domain expects the exact complex
        // coefficient used by current Symbolica instead.
        let mut fn_map = fn_map.clone();
        fn_map
            .add_aliases([
                (Atom::var(vakint::symbols::S.cmplx_i), Atom::i()),
                (Atom::var(symbol!("symbolica::𝑖")), Atom::i()),
            ])
            .map_err(|e| eyre!("Failed to register the imaginary-unit constant: {e}"))?;

        for replacement in &evaluator_replacements {
            crate::debug_tags!(#generation, #compile, #term, #dump;
                stage = "evaluator_function_map_replacement",
                file.replacement = %replacement,
                "Evaluator function-map replacement"
            );
        }

        let preparation_started = std::time::Instant::now();
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_expression_preparation_start",
            replacement_count = evaluator_replacements.len(),
            "Evaluator timing milestone"
        );
        let atoms: Vec<AliasedAtom> = atoms.into_iter().map(Into::into).collect();
        // A fresh symbol also avoids definitions supplied only through the
        // opaque FunctionMap; its registration API silently keeps duplicate keys.
        let alias_symbol = loop {
            let scope = NETWORK_SCALAR_ALIAS_SCOPE.fetch_add(1, Ordering::Relaxed);
            let name = format!("gammalooprs::evaluator_retained_scalar_{scope}");
            if get_symbol!(name.as_str()).is_none() {
                break symbol!(name.as_str());
            }
        };
        let exprs: Vec<AliasedAtom> = atoms
            .into_iter()
            .enumerate()
            .map(|(atom_index, atom)| {
                let (root, aliases) = atom.into_inner_with_aliases();
                let mut handles = aliases.keys().cloned().collect::<Vec<_>>();
                handles.sort();
                let renames = handles
                    .into_iter()
                    .enumerate()
                    .map(|(index, handle)| (handle, function!(alias_symbol, atom_index, index)))
                    .collect::<HashMap<_, _>>();
                // Alias keys may have any Atom kind. Their maximum byte length
                // excludes impossible matches without hashing large subtrees.
                let max_handle_bytes = renames
                    .keys()
                    .map(|handle| handle.as_view().get_data().len())
                    .max()
                    .unwrap_or(0);
                let map = |atom: Atom| {
                    let atom = if renames.is_empty() {
                        atom
                    } else {
                        atom.replace_map(|view, _, out| {
                            if view.get_data().len() <= max_handle_bytes
                                && let Some(scoped) = renames.get(view.get_data())
                            {
                                out.set_from_view(&scoped.as_view());
                            }
                        })
                    };
                    // An empty replacement pass still copies the entire Atom.
                    // Preserve ownership when function-map substitution is disabled.
                    if evaluator_replacements.is_empty() {
                        atom
                    } else {
                        atom.replace_multiple(&evaluator_replacements)
                            .replace_multiple(&evaluator_replacements)
                    }
                };
                let mut retained = AliasedAtom::from(map(root));
                for (alias, body) in aliases {
                    let rhs = if body == alias { body } else { map(body) };
                    retained.register_alias(renames[&alias].clone(), rhs);
                }
                retained
            })
            .collect();
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_expression_preparation_done",
            atom_count = exprs.len(),
            elapsed_ms = preparation_started.elapsed().as_secs_f64() * 1000.0,
            "Evaluator timing milestone"
        );
        // M remains an ordinary runtime input even when `store_atom` is disabled
        // or the emitted sources do not use it. Runtime validation requires a
        // nonzero value without inspecting or expanding shared function bodies.

        let recorded_function_body_bytes = fn_map_entries
            .iter()
            .map(|entry| entry.rhs.as_view().get_byte_size())
            .sum::<usize>();
        let max_recorded_function_body_bytes = fn_map_entries
            .iter()
            .map(|entry| entry.rhs.as_view().get_byte_size())
            .max()
            .unwrap_or(0);
        let shared_function_count = fn_map_entries
            .iter()
            .filter(|entry| entry.inlining == InliningPolicy::Never && !entry.is_alias)
            .count();
        let mut tree: Option<ExpressionEvaluator<SymComplex<Fraction<IntegerRing>>>> = None;
        for (atom_index, n) in exprs.iter().enumerate() {
            // Optional source capture includes recorded function bodies as well
            // as the aliased outer atom. Keep all numerators factorized.
            crate::debug_tags!(#generation, #compile, #evaluator_input, #dump;
                stage = "evaluator_symbolica_input_dump",
                atom_index,
                file.evaluator_input = %serde_json::to_string(&serde_json::json!({
                    "root": n.get_root().to_canonical_string(),
                    "aliases": n.get_aliases().iter().map(|(key, body)|
                        (key.to_canonical_string(), body.to_canonical_string())).collect::<Vec<_>>(),
                    "functions": fn_map_entries.iter().map(|entry| entry.archive::<String>()).collect::<Result<Vec<_>>>()?,
                    "parameters": params.iter().map(AtomCore::to_canonical_string).collect::<Vec<_>>(),
                    "dual_shape": dual_shape,
                    "optimization_settings": optimization_settings,
                }))?,
                "Factorized evaluator source before construction"
            );
            let build_started = std::time::Instant::now();
            crate::debug_tags!(#generation, #profile, #compile, #term, #summary;
                stage = "evaluator_symbolica_build_start",
                atom_index,
                atom_bytes = n.get_byte_size(),
                root_bytes = n.get_root().as_view().get_byte_size(),
                scalar_alias_count = n.get_aliases().len(),
                recorded_function_count = fn_map_entries.len(),
                recorded_function_body_bytes,
                max_recorded_function_body_bytes,
                shared_function_count,
                dual = dual_shape.is_some(),
                "Evaluator timing milestone"
            );
            let eval: ExpressionEvaluator<SymComplex<Fraction<IntegerRing>>> = n
                .get_root()
                .evaluator(params)
                .function_map(fn_map.clone())
                .add_aliases(n.get_aliases().iter().map(|(alias, body)| (alias.clone(), body.clone())))
                .map_err(|e| eyre!(e))?
                .optimization_settings(optimization_settings.clone())
                .build()
                .map_err(|e| {
                    let mut settings = SpensoPrintSettings::compact().nice_symbolica();
                    settings.max_line_length = Some(120);
                    settings.hide_all_namespaces = false;
                    eyre!(
                        "Failed to create evaluator for atom: {:120}\n: {}, with params: \n {:120}, and fn_map_entries: \n {}",
                        n.printer(settings),
                        e,
                        params
                            .iter()
                            .map(|a| a.to_string())
                            .collect::<Vec<_>>()
                            .join(", "),
                        fn_map_entries
                            .iter()
                            .map(|a| format!("{}->{}\n",a.lhs,a.rhs))
                            .collect::<Vec<_>>()
                            .join(", "),
                    )
                })?;

            let operations = eval.count_operations();
            crate::debug_tags!(#generation, #profile, #compile, #term, #summary;
                stage = "evaluator_symbolica_build_done",
                root_additions = operations.additions,
                root_multiplications = operations.multiplications,
                root_inversions = operations.inversions,
                root_function_calls = operations.function_calls,
                atom_index,
                elapsed_ms = build_started.elapsed().as_secs_f64() * 1000.0,
                "Evaluator timing milestone"
            );
            tree = Some(if let Some(mut tree) = tree {
                tree.merge(eval, settings.cpe_iterations)
                    .map_err(|e| eyre!("Failed to merge evaluators: {}", e))?;
                tree
            } else {
                eval
            });
        }

        let mut tree = tree.ok_or_else(|| eyre!("No expressions to evaluate"))?;
        let exprs_len = exprs.len();
        // The program owns its data. Release unstored source expressions before
        // constructing dual and numeric programs, which can themselves be large.
        let exprs = if settings.store_atom {
            Some(
                exprs
                    .into_iter()
                    .map(|atom| {
                        let (root, aliases) = atom.into_inner_with_aliases();
                        for (alias, rhs) in aliases {
                            fn_map_entries.push(FnMapEntry {
                                inlining: InliningPolicy::Always,
                                is_alias: true,
                                tags: alias
                                    .as_fun_view()
                                    .unwrap()
                                    .iter()
                                    .map(|arg| arg.to_owned())
                                    .collect(),
                                lhs: alias,
                                rhs,
                                args: Vec::new(),
                            });
                        }
                        root
                    })
                    .collect(),
            )
        } else {
            drop(exprs);
            None
        };
        drop(fn_map);

        let domains_started = std::time::Instant::now();
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_numeric_programs_start",
            "Evaluator timing milestone"
        );
        if let Some(dual_shape) = &dual_shape {
            let dual = HyperDual::<SymComplex<Rational>>::new(dual_shape.clone());
            let dualizer = Dualizer::new(dual, zero_components);
            let vectorized = tree
                .vectorize(&dualizer)
                .map_err(|error| eyre!("Failed to vectorize evaluator: {error}"))?;
            // Vectorization unrolls every operation into binary dual arithmetic
            // and runs one pair-elimination pass. Recomposing the program drops
            // derivative components that reach no output, restores the n-ary
            // operations and eliminates common work to a fixed point. This must
            // precede `set_real_params`, whose annotations it does not keep.
            let (mut composer, inputs) =
                EvaluatorComposer::new_with_inputs(vectorized.get_input_len());
            let outputs = composer
                .add(&vectorized, &inputs)
                .map_err(|error| eyre!("Failed to recompose dual evaluator: {error}"))?;
            // The composer holds its own copy of the program, so the unrolled
            // one is released before the optimisation passes.
            drop(vectorized);
            tree = composer
                .finish(&outputs, optimization_settings)
                .map_err(|error| eyre!("Failed to optimize dual evaluator: {error}"))?;
        }
        if !real_params.is_empty() {
            // Physical integrands only take sqrt of non-negative real invariants
            // (on-shell energies sqrt(k^2 + m^2) and positive constants), while
            // log/powf/custom functions stay conservative.
            tree.set_real_params(
                real_params,
                ComplexEvaluatorSettings::new(true, false, false, false),
            )
            .map_err(|error| eyre!("Failed to set real parameters on evaluator: {error}"))?;
        }

        let rational = tree.clone();
        let f64_eager = tree
            .clone()
            .map_coeff(&|r| Complex::new(F::from(&r.re), F::from(&r.im)));

        let f128 = tree
            .clone()
            .map_coeff(&|r| Complex::new(F::from(&r.re), F::from(&r.im)));
        let arb: ExpressionEvaluator<Complex<F<ArbPrec>>> =
            tree.map_coeff(&|r| Complex::new(F::from(&r.re), F::from(&r.im)));
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_numeric_programs_done",
            elapsed_ms = domains_started.elapsed().as_secs_f64() * 1000.0,
            "Evaluator timing milestone"
        );

        let evaluator = GenericEvaluator {
            exprs_len,
            fn_map_entries,
            exprs,
            backend_policy: EvaluatorBackendPolicy::FollowIntegrand,
            rational: Some(rational),
            f64_compiled: None,
            f64_eager,
            f128,
            dual_shape,
            arb,
            sampling_fixed256: RuntimeCache::default(),
            loaded_f64_compiled: RuntimeCache::default(),
            symjit_f64: RuntimeCache::default(),
            active_f64_backend: RuntimeCache::default(),
            input_phases: RuntimeCache::default(),
            batch_f64: RuntimeCache::default(),
        };

        let mut evaluator = evaluator;
        evaluator.activate_eager();
        Ok(evaluator)
    }
}

pub enum SliceMut<'a, T: FloatLike> {
    Borrowed(&'a mut [Complex<F<T>>]),
    Owned(Vec<Complex<F<T>>>),
}

pub struct InputParams<'a, T: FloatLike> {
    pub values: SliceMut<'a, T>,
    pub residue_map_id_start: usize,
    pub orientations_start: usize,
    pub multiplicative_offset: usize,
}

impl<'a, T: FloatLike> InputParams<'a, T> {
    pub(crate) fn set_residue_map_id(&mut self, id: OrientationID) {
        let index = self.residue_map_id_start * self.multiplicative_offset;
        let value = Complex::new_re(self.as_slice()[index].re.from_usize(id.0));
        self.as_mut_slice()[index] = value;
    }

    pub(crate) fn set_orientation_values_impl<A: Clone + Neg<Output = A>, O: GraphOrientation>(
        values: &mut [A],
        one: A,
        zero: A,
        mult_offset: usize,
        start: usize,
        orientation: &O,
    ) {
        let minusone = -(one.clone());
        let mut o_start = start * mult_offset;

        for (_eid, i) in orientation.orientation() {
            // debug!("Setting orientation input for edge {}: {:?}", eid, i);
            match i {
                Orientation::Default => {
                    values[o_start] = one.clone();
                    o_start += mult_offset;
                }
                Orientation::Reversed => {
                    values[o_start] = minusone.clone();
                    o_start += mult_offset;
                }
                Orientation::Undirected => {
                    values[o_start] = zero.clone();
                    o_start += mult_offset;
                }
            }
        }
    }

    pub(crate) fn set_orientation_values<O: GraphOrientation>(&mut self, orientation: &O) {
        let zero: Complex<F<T>> = Complex::new_re(F(T::from_f64(0.)));
        let one = zero.ref_one();
        let mult_offset = self.multiplicative_offset;
        let start = self.orientations_start;
        Self::set_orientation_values_impl(
            self.as_mut_slice(),
            one,
            zero,
            mult_offset,
            start,
            orientation,
        );
    }

    pub fn as_mut_slice(&mut self) -> &mut [Complex<F<T>>] {
        match &mut self.values {
            SliceMut::Borrowed(s) => s,
            SliceMut::Owned(v) => v,
        }
    }

    pub fn as_slice(&self) -> &[Complex<F<T>>] {
        match &self.values {
            SliceMut::Borrowed(s) => s,
            SliceMut::Owned(v) => v,
        }
    }
}

impl<T: FloatLike> AsMut<[Complex<F<T>>]> for InputParams<'_, T> {
    fn as_mut(&mut self) -> &mut [Complex<F<T>>] {
        self.as_mut_slice()
    }
}

pub trait GenericEvaluatorFloat<T: FloatLike = Self> {
    fn get_evaluator_single(
        generic_evaluator: &mut GenericEvaluator,
    ) -> impl FnMut(&[Complex<F<T>>]) -> Complex<F<T>>;

    #[allow(clippy::type_complexity)]
    fn get_evaluator(
        generic_evaluator: &mut GenericEvaluator,
    ) -> impl FnMut(&[Complex<F<T>>]) -> Vec<DualOrNot<Complex<F<T>>>>;

    /// [`Self::get_evaluator`] for a leaf program of an [`EvaluatorStack`]. In
    /// `f64`, a [`lane_batch::LaneBatchScope`] may record such a call, which
    /// then returns zeros, or serve it together with recorded calls.
    #[allow(clippy::type_complexity)]
    fn get_leaf_evaluator(
        generic_evaluator: &mut GenericEvaluator,
    ) -> impl FnMut(&[Complex<F<T>>]) -> Vec<DualOrNot<Complex<F<T>>>> {
        Self::get_evaluator(generic_evaluator)
    }

    #[allow(clippy::too_many_arguments)]
    fn get_parameters<'a>(
        param_builder: &'a mut ParamBuilder,
        cache: (bool, bool),
        graph: &'a Graph,
        sample: &'a MomentumSample<T>,
        helicities: &[Helicity],
        additional_params: &[F<T>],
        left_threshold_params: Option<&ThresholdParams<T>>,
        right_threshold_params: Option<&ThresholdParams<T>>,
        lu_params: Option<&LUParams<T>>,
    ) -> InputParams<'a, T>;
}

impl GenericEvaluatorFloat for f64 {
    #[inline(always)]
    fn get_evaluator_single(
        generic_evaluator: &mut GenericEvaluator,
    ) -> impl FnMut(&[Complex<F<f64>>]) -> Complex<F<f64>> {
        #[inline(always)]
        |params: &[Complex<F<f64>>]| match generic_evaluator.active_f64_backend() {
            ActiveF64Backend::Eager => generic_evaluator.f64_eager.evaluate_single(params),
            ActiveF64Backend::Cpp | ActiveF64Backend::Assembly => {
                let compiled = generic_evaluator
                    .loaded_f64_compiled
                    .as_mut()
                    .expect("compiled f64 backend should be activated before evaluation");
                let mut out = [Complex::default()];

                unsafe {
                    compiled.evaluate(
                        mem::transmute::<&[Complex<F<f64>>], &[Complex<f64>]>(params),
                        mem::transmute::<&mut [Complex<F<f64>>], &mut [Complex<f64>]>(&mut out),
                    );
                }
                out[0]
            }
            ActiveF64Backend::Symjit => {
                let compiled = generic_evaluator
                    .symjit_f64
                    .as_mut()
                    .expect("symjit f64 backend should be activated before evaluation");
                let mut out = [Complex::default()];
                compiled.evaluate(params, &mut out);
                out[0]
            }
        }
    }

    fn get_evaluator(
        generic_evaluator: &mut GenericEvaluator,
    ) -> impl FnMut(&[Complex<F<Self>>]) -> Vec<DualOrNot<Complex<F<Self>>>> {
        |params: &[Complex<F<f64>>]| {
            let mut out = vec![Complex::default(); generic_evaluator.compute_out_size()];
            generic_evaluator.evaluate_f64(params, &mut out);
            generic_evaluator.f64_outputs(out)
        }
    }

    fn get_leaf_evaluator(
        generic_evaluator: &mut GenericEvaluator,
    ) -> impl FnMut(&[Complex<F<Self>>]) -> Vec<DualOrNot<Complex<F<Self>>>> {
        |params: &[Complex<F<f64>>]| {
            let mut out = vec![Complex::default(); generic_evaluator.compute_out_size()];
            if !generic_evaluator.intercept_leaf_f64(params, &mut out) {
                generic_evaluator.evaluate_f64(params, &mut out);
            }
            generic_evaluator.f64_outputs(out)
        }
    }

    fn get_parameters<'a>(
        param_builder: &'a mut ParamBuilder,
        cache: (bool, bool),
        graph: &'a Graph,
        sample: &'a MomentumSample<Self>,
        helicities: &[Helicity],
        additional_params: &[F<f64>],
        left_threshold_params: Option<&ThresholdParams<f64>>,
        right_threshold_params: Option<&ThresholdParams<f64>>,
        lu_params: Option<&LUParams<f64>>,
    ) -> InputParams<'a, f64> {
        param_builder.update_emr_and_get_params(
            cache,
            sample,
            graph,
            helicities,
            additional_params,
            left_threshold_params,
            right_threshold_params,
            lu_params,
        )
    }

    // fn get_debug_evaluator(
    //     generic_evaluator: &GenericEvaluatorDebug,
    // ) -> impl Fn(&[Complex<F<Self>>]) -> Complex<F<Self>> {
    //     #[inline(always)]
    //     |params: &[Complex<F<f64>>]| {
    //         // generic_evaluator
    //         //     .builder
    //         //     .borrow_mut()
    //         //     .fill_in_values(Vec::from_iter(params.iter().cloned()));

    //         // let a = generic_evaluator
    //         //     .builder
    //         //     .borrow()
    //         //     .replace(&generic_evaluator.expr);

    //         // debug!("Replaced atom:{:+>}", a);
    //         // generic_evaluator
    //         //     .expr
    //         //     .evaluate(
    //         //         |c| Complex::new_re(F::<f64>::from(c)),
    //         //         const_map,
    //         //         function_map,
    //         //     )
    //         //     .unwrap()

    //         // generic_evaluator.expr.evaluate(coeff_map, const_map, function_map)

    //         if let Some(compiled) = &generic_evaluator.f64_compiled {
    //             let mut out = [Complex::default()];
    //             compiled.borrow_mut().evaluate(params, &mut out);
    //             out[0]
    //         } else {
    //             generic_evaluator
    //                 .f64_eager
    //                 .borrow_mut()
    //                 .evaluate_single(params)
    //         }
    //     }
    // }
}

// Eager scalar and dual dispatch share the same output shape at every native lane.
macro_rules! impl_eager_evaluator_float {
    ($scalar:ty, $evaluator:ident => $program:expr) => {
        impl GenericEvaluatorFloat for $scalar {
            #[inline(always)]
            fn get_evaluator_single(
                $evaluator: &mut GenericEvaluator,
            ) -> impl FnMut(&[Complex<F<Self>>]) -> Complex<F<Self>> {
                // info!("USING COMPLEX EAGER SINGLE");
                #[inline(always)]
                |params: &[Complex<F<Self>>]| ($program).evaluate_single(params)
            }

            fn get_evaluator(
                $evaluator: &mut GenericEvaluator,
            ) -> impl FnMut(&[Complex<F<Self>>]) -> Vec<DualOrNot<Complex<F<Self>>>> {
                |params: &[Complex<F<Self>>]| {
                    // info!("USING COMPLEX EAGER MULTIPLE");
                    let mut out = vec![Complex::default(); $evaluator.compute_out_size()];
                    ($program).evaluate(params, &mut out);

                    if let Some(dual_shape) = &$evaluator.dual_shape {
                        let dual_builder = HyperDual::<Complex<F<Self>>>::new(dual_shape.clone());
                        let dual_size = dual_builder.values.len();

                        out.chunks(dual_size)
                            .map(|chunk| DualOrNot::Dual(new_from_values(&dual_builder, chunk)))
                            .collect()
                    } else {
                        out.into_iter().map(DualOrNot::NonDual).collect()
                    }
                }
            }

            fn get_parameters<'a>(
                param_builder: &'a mut ParamBuilder,
                cache: (bool, bool),
                graph: &'a Graph,
                sample: &'a MomentumSample<Self>,
                helicities: &[Helicity],
                additional_params: &[F<Self>],
                left_threshold_params: Option<&ThresholdParams<Self>>,
                right_threshold_params: Option<&ThresholdParams<Self>>,
                lu_params: Option<&LUParams<Self>>,
            ) -> InputParams<'a, Self> {
                param_builder.update_emr_and_get_params(
                    cache,
                    sample,
                    graph,
                    helicities,
                    additional_params,
                    left_threshold_params,
                    right_threshold_params,
                    lu_params,
                )
            }
        }
    };
}

impl_eager_evaluator_float!(f128, evaluator => &mut evaluator.f128);
impl_eager_evaluator_float!(ArbPrec, evaluator => &mut evaluator.arb);
impl_eager_evaluator_float!(SamplingFloat, evaluator => evaluator.sampling_fixed256.as_mut()
    .expect("fixed256 sampling evaluator must be prepared during warmup"));

pub(crate) mod axis_program;
pub(crate) mod lane_batch;

#[cfg(test)]
mod hyperbolic_tests;

#[cfg(test)]
mod tests {
    use crate::numerator::symbolica_ext::NumeratorAtomExt;
    use std::io::Cursor;
    use std::sync::Arc;
    use typed_index_collections::TiVec;

    use idenso::color::CS;
    use idenso::dirac::gamma_tensor;
    use idenso::tensor::{AlgebraSettings, ReductionStatus};
    use idenso::{dirac::AGS, representations::Bispinor};
    use linnet::half_edge::involution::EdgeIndex;
    use spenso::network::tags::SPENSO_TAG;
    use spenso::structure::representation::RepName;
    use spenso::{tensor_symbol, trace};
    use symbolica::{atom::Symbol, parse_lit, state::State};

    use crate::{
        GammaLoopContextContainer, initialisation::test_initialise,
        integrands::process::param_builder::ParamValuePairs, model::Model,
        settings::global::CompilationOptimizationLevel,
    };

    use super::*;

    fn scalar_value(result: Vec<DualOrNot<Complex<F<f64>>>>) -> Complex<F<f64>> {
        let [DualOrNot::NonDual(value)] = result.as_slice() else {
            panic!("expected one scalar evaluator output")
        };
        *value
    }

    /// Overrides the compact-factor budget on this thread until dropped.
    struct CompactFactorBudget(Option<usize>);

    impl CompactFactorBudget {
        fn set(max_bytes: usize) -> Self {
            Self(
                COMPACT_FACTOR_COLLECTION_TEST_MAX_BYTES
                    .with(|budget| budget.replace(Some(max_bytes))),
            )
        }
    }

    impl Drop for CompactFactorBudget {
        fn drop(&mut self) {
            COMPACT_FACTOR_COLLECTION_TEST_MAX_BYTES.with(|budget| budget.set(self.0));
        }
    }

    fn evaluate_at(atom: &Atom, params: &[Atom], values: &[f64]) -> Complex<f64> {
        let mut evaluator = atom
            .evaluator(params)
            .build()
            .unwrap()
            .map_coeff(&|c| Complex::new(c.re.to_f64(), c.im.to_f64()));
        evaluator.evaluate_single(
            &values
                .iter()
                .map(|value| Complex::new(*value, 0.0))
                .collect::<Vec<_>>(),
        )
    }

    #[test]
    fn shared_component_subexpressions_store_exact_components_as_a_dag() {
        let x = Atom::var(symbol!("evaluator_test::shared_subexpression_x"));
        let y = Atom::var(symbol!("evaluator_test::shared_subexpression_y"));
        let z = Atom::var(symbol!("evaluator_test::shared_subexpression_z"));
        let opaque = symbol!("evaluator_test::shared_subexpression_opaque");
        let base = Atom::add_many((1..20).map(|i| (&x + i) * (&y + 2 * i)));
        assert!(base.as_view().get_byte_size() >= SHARED_COMPONENT_SUBEXPRESSION_MIN_BYTES);
        // Each level stores its predecessor twice, as tensor contraction does
        // for a component used by several products.
        let mut nested = base.clone();
        for depth in 0..10 {
            nested = &nested * (&x + depth) + &nested * (&y - depth);
        }
        let key = Atom::add_many((1..40).map(|i| (&z + i).pow(3)));
        let guarded = function!(GS.theta, &x) * &base;
        let in_argument = function!(opaque, &base);
        let components = [
            nested.clone(),
            &nested * &z + &guarded * &x + &guarded * &y,
            &in_argument * &x + &in_argument * &y,
            &key * &x + &key * &y,
        ];
        let views = components
            .iter()
            .map(|component| component.as_view())
            .collect::<Vec<_>>();
        let keys = [key.as_view()].into_iter().collect::<HashSet<_>>();
        let handle = symbol!("evaluator_test::shared_subexpression_handle");
        let shared = SharedComponentSubexpressions::new(&views, &keys, handle);

        let input_bytes = views.iter().map(|view| view.get_byte_size()).sum::<usize>();
        let output_bytes = shared
            .bodies
            .iter()
            .chain(shared.definitions.iter().map(|(_, body)| body))
            .map(|body| body.as_view().get_byte_size())
            .sum::<usize>();
        assert!(!shared.definitions.is_empty());
        assert!(
            output_bytes * 50 < input_bytes,
            "{output_bytes} bytes shared from {input_bytes}"
        );
        // Resolving the definitions reproduces every component atom exactly.
        for (component, body) in components.iter().zip(&shared.bodies) {
            let mut aliased = AliasedAtom::from(body.clone());
            for (handle, definition) in &shared.definitions {
                aliased.register_alias(handle.clone(), definition.clone());
            }
            assert_eq!(&aliased.into_inner(), component);
        }
        // Guarded products, function arguments and parameter keys stay intact.
        for (_, definition) in &shared.definitions {
            assert!(!definition.contains_symbol(GS.theta));
            assert_ne!(definition, &key);
            assert_ne!(definition, &in_argument);
        }
        assert!(shared.bodies[1].contains(function!(GS.theta, &x)));
        assert!(shared.bodies[2].contains(&in_argument));
        assert!(shared.bodies[3].contains(&key));
        // Handle numbering is independent of hash-map iteration order.
        let repeated = SharedComponentSubexpressions::new(&views, &keys, handle);
        assert_eq!(repeated.bodies, shared.bodies);
        assert_eq!(repeated.definitions, shared.definitions);
    }

    #[test]
    fn compact_factor_collection_keeps_oversized_bodies_exact() {
        let x = Atom::var(symbol!("evaluator_test::collection_budget_x"));
        let body = (&x + 1) * (&x + 2) + (&x + 1) * (&x + 3);
        let collected = body.collect_compact_factors();
        assert_ne!(collected, body);
        let size = body.as_view().get_byte_size();
        {
            let _budget = CompactFactorBudget::set(size);
            assert_eq!(
                collect_compact_factors_within_budget(body.as_view()),
                collected
            );
        }
        {
            let _budget = CompactFactorBudget::set(size - 1);
            assert_eq!(collect_compact_factors_within_budget(body.as_view()), body);
        }
        assert_eq!(
            collect_compact_factors_within_budget(body.as_view()),
            collected
        );
        let params = [x];
        for value in [-3.25, 0.375, 11.0] {
            let reference = evaluate_at(&collected, &params, &[value]);
            let guarded = evaluate_at(&body, &params, &[value]);
            let difference = reference - guarded;
            assert!(difference.re.hypot(difference.im) <= 1e-12 * reference.re.hypot(reference.im));
        }
    }

    #[test]
    fn oversized_numerator_components_share_exact_caller_scope_aliases() {
        test_initialise().unwrap();
        let q = Atom::var(symbol!("evaluator_test::oversized_component_q"));
        let x = Atom::var(symbol!("evaluator_test::oversized_component_x"));
        let family = symbol!("evaluator_test::oversized_component_family");
        let u = SPENSO_TAG.tensor_symbol("evaluator_test::oversized_component_u");
        let v = SPENSO_TAG.tensor_symbol("evaluator_test::oversized_component_v");
        let w = SPENSO_TAG.tensor_symbol("evaluator_test::oversized_component_w");
        let index = parse_lit!(spenso::mink(4, 1));
        // Small store scalars stay inline in the network. Their common factor,
        // which depends on the formal q, is copied into every component term.
        let common = Atom::add_many((1..16).map(|i| (&x + i) * (&q + 2 * i)));
        assert!(common.as_view().get_byte_size() >= SHARED_COMPONENT_SUBEXPRESSION_MIN_BYTES);
        assert!(common.as_view().get_byte_size() < NETWORK_SCALAR_ALIAS_MIN_BYTES);
        let rhs =
            &common * (&x + 1) * function!(u, &index) + &common * (&q + 3) * function!(v, &index);
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0, q.clone()),
                rhs,
                tags: vec![Atom::num(0)],
                args: vec![Indeterminate::try_from(q.clone()).unwrap()],
            })
            .unwrap(),
        );
        let atom = (function!(family, 0, 2) + function!(family, 0, 5)) * function!(w, &index);
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.residue_map_id = ParamValuePairs::default_from_symbol(GS.residue_map_id);
        builder.pairs.orientations = [GS.sign(EdgeIndex(0))].into_iter().collect();
        builder.pairs.additional_params = iter::once(x.clone())
            .chain([u, v, w].into_iter().flat_map(|tensor| {
                (0..4).map(move |i| function!(tensor, function!(AIND_SYMBOLS.cind, i)))
            }))
            .collect();
        let parameter_count = builder.pairs.update_ranges();
        builder.values = vec![vec![Complex::new_re(F(0.0)); parameter_count]];
        let orientations =
            TiVec::<OrientationID, _>::from_iter([EdgeVec::from_iter([Orientation::Default])]);
        let production_ids = [OrientationID(0)];
        // Small enough that every component of this family is oversized.
        let budget = 64;

        // The generated catalog keeps formal-dependent shared bodies as
        // argument-free caller-scope aliases, reached from component bodies.
        let settings = EvaluatorSettings::default();
        let prepare = |budget: Option<usize>| {
            let _budget = budget.map(CompactFactorBudget::set);
            EvaluatorStack::preprocess_numerator_families(
                std::slice::from_ref(&atom),
                &builder,
                std::slice::from_ref(&definition),
                &settings,
                symbol!("evaluator_test::oversized_component_scalar"),
                InliningPolicy::Always,
            )
            .unwrap()
            .1
        };
        let shared_aliases = |prepared: &ParamBuilder| {
            prepared.reps[builder.reps.len()..]
                .iter()
                .filter(|entry| entry.is_alias)
                .map(|entry| {
                    assert!(entry.args.is_empty());
                    assert_eq!(entry.inlining, InliningPolicy::Always);
                    entry.rhs.clone()
                })
                .collect::<Vec<_>>()
        };
        assert!(shared_aliases(&prepare(None)).is_empty());
        let prepared = prepare(Some(budget));
        let aliases = shared_aliases(&prepared);
        assert!(!aliases.is_empty());
        // An alias body uses a formal bound only by its calling component function.
        let formals = prepared.reps[builder.reps.len()..]
            .iter()
            .filter(|entry| !entry.is_alias)
            .flat_map(|entry| entry.args.iter().cloned().map(Atom::from))
            .collect::<Vec<_>>();
        assert!(
            aliases
                .iter()
                .any(|body| formals.iter().any(|formal| body.contains(formal)))
        );

        let values = iter::once(1.75)
            .chain([
                2.0, -3.0, 5.0, 7.0, 11.0, 13.0, -17.0, 19.0, 0.5, -0.25, 1.5, 4.0,
            ])
            .collect::<Vec<_>>();
        let evaluate = |budget: Option<usize>, method: &EvaluatorMethod| {
            let _budget = budget.map(CompactFactorBudget::set);
            let (mut stack, _) = EvaluatorStack::new_with_timings(
                std::slice::from_ref(&atom),
                &builder,
                std::slice::from_ref(&definition),
                &orientations.raw,
                &production_ids,
                None,
                &EvaluatorSettings {
                    summed_function_map: true,
                    summed: true,
                    store_atom: true,
                    ..Default::default()
                },
            )
            .unwrap();
            let mut input = vec![Complex::new_re(F(0.0)); parameter_count];
            for (offset, value) in values.iter().enumerate() {
                input[builder.pairs.additional_params.value_range.start + offset] =
                    Complex::new_re(F(*value));
            }
            let filter = SubSet::full(orientations.len());
            let mut runtime = RuntimeSettings::default();
            runtime.general.evaluator_method = method.clone();
            scalar_value(
                stack
                    .evaluate(
                        InputParams {
                            values: SliceMut::Owned(input),
                            residue_map_id_start: builder.pairs.residue_map_id.value_range.start,
                            orientations_start: builder.pairs.orientations.value_range.start,
                            multiplicative_offset: 1,
                        },
                        SingleOrAllOrientations::All {
                            all: &orientations,
                            filter: &filter,
                        },
                        &runtime,
                        &mut EvaluationMetaData::new_empty(),
                    )
                    .unwrap(),
            )
        };
        for method in [
            EvaluatorMethod::SingleParametric,
            EvaluatorMethod::SummedFunctionMap,
            EvaluatorMethod::Summed,
        ] {
            let reference = evaluate(None, &method);
            let shared = evaluate(Some(budget), &method);
            let modulus = |value: Complex<F<f64>>| value.re.0.hypot(value.im.0);
            assert!(modulus(reference).is_finite() && modulus(reference) > 0.0);
            assert!(
                modulus(reference - shared) <= 1e-12 * modulus(reference),
                "{method:?}: {reference:?} != {shared:?}"
            );
        }
    }

    #[test]
    fn guarded_cpe_accounts_for_work_on_the_skipped_path() {
        let input = Param(0);
        let independent = Param(1);
        let temporary = Temp(0);
        let multiply = || Instruction::Mul(temporary, vec![independent, independent], 2);
        let program = |instructions| RationalProgram {
            input_count: 2,
            output_count: 0,
            instructions,
            temporary_count: 1,
            constants: vec![],
            constant_functions: vec![],
            sub_evaluators: vec![],
        };
        let original = program(vec![
            Instruction::IfElse(input, 1),
            multiply(),
            multiply(),
            Instruction::Label(1),
        ]);
        let hoisted = program(vec![
            multiply(),
            Instruction::IfElse(input, 1),
            Instruction::Label(1),
        ]);
        let original = DispatchWork::new(&original);
        let hoisted = DispatchWork::new(&hoisted);

        assert_eq!(
            original
                .selected_path(&[Some(1), None])
                .map(|work| work.total()),
            Some(6)
        );
        assert_eq!(
            hoisted
                .selected_path(&[Some(1), None])
                .map(|work| work.total()),
            Some(4)
        );
        assert_eq!(
            original
                .selected_path(&[Some(0), None])
                .map(|work| work.total()),
            Some(2)
        );
        assert_eq!(
            hoisted
                .selected_path(&[Some(0), None])
                .map(|work| work.total()),
            Some(4)
        );
        assert_eq!(hoisted.selected_path(&[None, None]), None);
    }

    #[test]
    fn guarded_cpe_requires_improvement_without_work_regressions() {
        test_initialise().unwrap();
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.residue_map_id = ParamValuePairs::default_from_symbol(GS.residue_map_id);
        builder.pairs.orientations = [GS.sign(EdgeIndex(0))].into_iter().collect();
        let input_count = builder.pairs.update_ranges();
        let residue = Param(builder.pairs.residue_map_id.value_range.start);
        let sign = Param(builder.pairs.orientations.value_range.start);
        let orientations = [
            EdgeVec::from_iter([Orientation::Reversed]),
            EdgeVec::from_iter([Orientation::Undirected]),
        ];
        let ids = [OrientationID(9), OrientationID(0)];
        let program = |instructions| RationalProgram {
            input_count,
            output_count: 0,
            instructions,
            temporary_count: 1,
            constants: vec![],
            constant_functions: vec![],
            sub_evaluators: vec![],
        };
        let multiply = || Instruction::Mul(Temp(0), vec![sign, sign], 2);

        for guard in [residue, sign] {
            let original = program(vec![
                Instruction::IfElse(guard, 1),
                multiply(),
                multiply(),
                Instruction::Label(1),
            ]);
            let guarded = program(vec![
                Instruction::IfElse(guard, 1),
                multiply(),
                Instruction::Label(1),
            ]);
            let hoisted = program(vec![
                multiply(),
                Instruction::IfElse(guard, 1),
                Instruction::Label(1),
            ]);
            let better = |after: &RationalProgram,
                          orientations: &[EdgeVec<Orientation>],
                          ids: &[OrientationID]| {
                DispatchWork::new(&original).improves(
                    &DispatchWork::new(after),
                    &builder,
                    orientations,
                    ids,
                )
            };
            assert!(better(&guarded, &orientations, &ids));
            assert!(better(&hoisted, &orientations[..1], &ids[..1]));
            assert!(!better(&hoisted, &orientations, &ids));
            let extra_dispatch = program(vec![
                Instruction::Assign(Temp(0), sign),
                Instruction::IfElse(guard, 1),
                multiply(),
                Instruction::Label(1),
            ]);
            // The assignment increases only dispatch work on the skipped path.
            assert!(!better(&extra_dispatch, &orientations, &ids));
            assert!(!better(&original, &orientations, &ids));
            assert!(!better(&guarded, &orientations, &ids[..1]));
            let wrong_sign_layout = [
                EdgeVec::from_iter([Orientation::Undirected; 2]),
                orientations[1].clone(),
            ];
            assert!(!better(&guarded, &wrong_sign_layout, &ids));
            let wrong_input_layout = RationalProgram {
                input_count: input_count - 1,
                ..guarded
            };
            assert!(!better(&wrong_input_layout, &orientations, &ids));
        }

        let add = || Instruction::Add(Temp(0), vec![sign, sign], 2);
        let additions = program(vec![add(), add()]);
        let multiplication = program(vec![multiply()]);
        assert!(!DispatchWork::new(&additions).improves(
            &DispatchWork::new(&multiplication),
            &builder,
            &orientations,
            &ids,
        ));
        assert!(
            !DispatchWork::new(&program(vec![multiply(), multiply()])).improves(
                &DispatchWork::new(&program(vec![add()])),
                &builder,
                &orientations,
                &ids,
            )
        );

        assert!(DispatchWork::can_trial(&additions));
        let long = program(vec![
            Instruction::Label(0);
            GUARDED_CPE_MAX_BASELINE_INSTRUCTIONS + 1
        ]);
        let wide = program(vec![Instruction::Mul(Temp(0), vec![sign; 1500], 1500)]);
        assert!(!DispatchWork::can_trial(&long));
        assert!(!DispatchWork::can_trial(&wide));
    }

    #[test]
    fn guarded_cpe_defaults_and_overrides_preserve_selected_residue_values() {
        test_initialise().unwrap();
        let a = parse_lit!(guarded_cpe_test::a);
        let b = parse_lit!(guarded_cpe_test::b);
        let extras = [
            parse_lit!(guarded_cpe_test::x),
            parse_lit!(guarded_cpe_test::y),
            parse_lit!(guarded_cpe_test::z),
        ];
        let ids = [OrientationID(4), OrientationID(9)];
        let orientations = [
            EdgeVec::from_iter([Orientation::Reversed]),
            EdgeVec::from_iter([Orientation::Undirected]),
        ];
        let source = ids[0].atom()
            * Atom::add_many(extras.iter().map(|x| Symbol::SIN.call_args([&a * &b * x])));
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.residue_map_id = ParamValuePairs::default_from_symbol(GS.residue_map_id);
        builder.pairs.orientations = [GS.sign(EdgeIndex(0))].into_iter().collect();
        builder.pairs.additional_params = [a, b].into_iter().chain(extras).collect();
        let input_count = builder.pairs.update_ranges();

        let build =
            |iterations, orientations: &[EdgeVec<Orientation>], ids: &[OrientationID], shape| {
                EvaluatorStack::new_single_parametric(
                    vec![source.clone().into()],
                    &builder,
                    orientations,
                    ids,
                    &shape,
                    &EvaluatorSettings {
                        cpe_iterations: iterations,
                        // Direct translation bypasses CPE for a single scalar expression.
                        direct_translation: false,
                        horner_iterations: 0,
                        ..Default::default()
                    },
                )
                .unwrap()
            };
        let instructions = |evaluator: &GenericEvaluator| {
            evaluator
                .rational
                .as_ref()
                .unwrap()
                .export_instructions()
                .instructions
                .len()
        };
        let mut zero = build(Some(0), &orientations, &ids, None);
        let mut default = build(None, &orientations, &ids, None);
        let over_limit = vec![orientations[0].clone(); GUARDED_CPE_MAX_ORIENTATIONS + 1];
        let over_limit_ids = vec![ids[0]; over_limit.len()];
        let explicit = build(Some(GUARDED_CPE_PASSES), &over_limit, &over_limit_ids, None);
        assert_ne!(instructions(&explicit), instructions(&zero));
        assert_eq!(instructions(&default), instructions(&explicit));
        let out_of_bounds = build(None, &over_limit, &over_limit_ids, None);
        assert_eq!(instructions(&out_of_bounds), instructions(&zero));

        for (orientation, id) in orientations.iter().zip(ids) {
            let mut input = vec![Complex::new_re(F(1.0)); input_count];
            input[builder.pairs.residue_map_id.value_range.start] = Complex::new_re(F(id.0 as f64));
            InputParams::<f64>::set_orientation_values_impl(
                &mut input,
                Complex::new_re(F(1.0)),
                Complex::new_re(F(0.0)),
                1,
                builder.pairs.orientations.value_range.start,
                orientation,
            );
            let eval =
                |evaluator| <f64 as GenericEvaluatorFloat>::get_evaluator_single(evaluator)(&input);
            let zero_value = eval(&mut zero);
            if id == ids[0] {
                assert_ne!(zero_value, Complex::new_re(F(0.0)));
            } else {
                assert_eq!(zero_value, Complex::new_re(F(0.0)));
            }
            assert_eq!(eval(&mut default), zero_value);
        }

        let dual_shape = Some(vec![vec![0], vec![1]]);
        let dual_zero = build(Some(0), &orientations, &ids, dual_shape.clone());
        let dual_default = build(None, &orientations, &ids, dual_shape);
        assert_eq!(instructions(&dual_default), instructions(&dual_zero));
    }

    #[test]
    fn generated_numerator_bodies_remain_shared_through_rebuild_and_serialization() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::retained_body_family");
        let q = symbol!("evaluator_test::retained_body_formal");
        let x = parse_lit!(evaluator_test::retained_body_x);
        let g = parse_lit!(evaluator_test::retained_body_global);
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                lhs: function!(family, 0, q),
                rhs: Atom::add_many((1..=16).map(|i| (Atom::var(q) + &g + i).pow(-1))),
                args: vec![q.into()],
                tags: vec![Atom::num(0)],
                inlining: InliningPolicy::Always,
                is_alias: false,
            })
            .unwrap(),
        );
        let source = Atom::add_many((1..=32).map(|j| function!(family, 0, &x + j)));
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x.clone(), g.clone()].into_iter().collect();
        builder.pairs.update_ranges();
        let expected: f64 = (1..=32)
            .flat_map(|j| (1..=16).map(move |i| 1.0 / (3 + i + j) as f64))
            .sum();
        for do_fn_map_replacements in [false, true] {
            let settings = EvaluatorSettings {
                store_atom: true,
                inline_numerator_functions: false,
                do_fn_map_replacements,
                ..Default::default()
            };
            let (stack, _) = EvaluatorStack::new_explicit_sum_with_timings(
                std::slice::from_ref(&source),
                &builder,
                std::slice::from_ref(&definition),
                None,
                &settings,
            )
            .unwrap();
            let mut evaluator = stack.single_parametric;
            assert!(
                evaluator
                    .fn_map_entries
                    .iter()
                    .any(|entry| entry.inlining == InliningPolicy::Never)
            );
            let instructions = evaluator.f64_eager.export_instructions();
            assert!(!instructions.sub_evaluators.is_empty());
            let shared_count = instructions.sub_evaluators.len();
            let root_count = instructions.instructions.len();
            drop(instructions);
            let roots = evaluator.exprs.as_ref().unwrap().clone();
            let mut function_map = FunctionMap::default();
            for entry in &evaluator.fn_map_entries {
                entry.register(&mut function_map).unwrap();
            }
            let mut rebuilt = GenericEvaluator::new_from_raw_params(
                roots.clone(),
                &[x.clone(), g.clone()],
                &function_map,
                evaluator.fn_map_entries.clone(),
                settings.optimization_settings(),
                None,
                &settings,
            )
            .unwrap();
            let mut inline_map = FunctionMap::default();
            let mut inline_entries = evaluator.fn_map_entries.clone();
            for entry in &mut inline_entries {
                entry.inlining = InliningPolicy::Always;
                entry.register(&mut inline_map).unwrap();
            }
            let mut inline = GenericEvaluator::new_from_raw_params(
                roots,
                &[x.clone(), g.clone()],
                &inline_map,
                inline_entries,
                settings.optimization_settings(),
                None,
                &EvaluatorSettings {
                    do_fn_map_replacements: false,
                    ..settings
                },
            )
            .unwrap();
            let inline_instructions = inline.f64_eager.export_instructions();
            assert!(inline_instructions.sub_evaluators.is_empty());
            assert!(root_count < inline_instructions.instructions.len());
            let (inline_stack, _) = EvaluatorStack::new_explicit_sum_with_timings(
                std::slice::from_ref(&source),
                &builder,
                std::slice::from_ref(&definition),
                None,
                &EvaluatorSettings {
                    store_atom: true,
                    do_fn_map_replacements: false,
                    ..Default::default()
                },
            )
            .unwrap();
            let mut configured_inline = inline_stack.single_parametric;
            assert!(
                configured_inline
                    .fn_map_entries
                    .iter()
                    .all(|entry| entry.inlining == InliningPolicy::Always)
            );
            assert!(
                configured_inline
                    .f64_eager
                    .export_instructions()
                    .sub_evaluators
                    .is_empty()
            );
            let encoded = bincode::encode_to_vec(&evaluator, bincode::config::standard()).unwrap();
            let mut state = Vec::new();
            State::export(&mut state).unwrap();
            let state_map = State::import(&mut Cursor::new(state), None).unwrap();
            let model = crate::utils::load_generic_model("scalars");
            let (mut decoded, _): (GenericEvaluator, _) = bincode::decode_from_slice_with_context(
                &encoded,
                bincode::config::standard(),
                GammaLoopContextContainer {
                    state_map: &state_map,
                    model: &Arc::new(model.clone()),
                },
            )
            .unwrap();
            let values = [Complex::new_re(F(1.0)), Complex::new_re(F(2.0))];
            for shared in [&mut evaluator, &mut rebuilt, &mut decoded] {
                assert_eq!(
                    shared.f64_eager.export_instructions().sub_evaluators.len(),
                    shared_count
                );
                for compiled in [false, true] {
                    if compiled {
                        shared
                            .activate_symjit(&CompilationOptionsSnapshot {
                                optimization_level: CompilationOptimizationLevel::O2,
                                ..Default::default()
                            })
                            .unwrap();
                    }
                    let actual =
                        <f64 as GenericEvaluatorFloat>::get_evaluator_single(shared)(&values);
                    assert!((actual.re.0 - expected).abs() < 1e-12);
                    assert_eq!(actual.im.0, 0.0);
                }
                let precise = <f128 as GenericEvaluatorFloat>::get_evaluator_single(shared)(&[
                    Complex::new_re(F::<f128>::from_f64(1.0)),
                    Complex::new_re(F::<f128>::from_f64(2.0)),
                ]);
                assert!((precise.re.to_f64() - expected).abs() < 1e-12);
                let arbitrary =
                    <ArbPrec as GenericEvaluatorFloat>::get_evaluator_single(shared)(&[
                        Complex::new_re(F::<ArbPrec>::from_f64(1.0)),
                        Complex::new_re(F::<ArbPrec>::from_f64(2.0)),
                    ]);
                assert!((arbitrary.re.to_f64() - expected).abs() < 1e-12);
            }
            let actual = <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut inline)(&values);
            assert!((actual.re.0 - expected).abs() < 1e-12);
            let actual = <f64 as GenericEvaluatorFloat>::get_evaluator_single(
                &mut configured_inline,
            )(&values);
            assert!((actual.re.0 - expected).abs() < 1e-12);
            assert_eq!(actual.im.0, 0.0);
            let zero = F(ArbPrec::default());
            let arbitrary_values = [
                Complex::new_re(zero.one()),
                Complex::new_re(zero.from_usize(2)),
            ];
            let retained_arbitrary = <ArbPrec as GenericEvaluatorFloat>::get_evaluator_single(
                &mut evaluator,
            )(&arbitrary_values);
            let inline_arbitrary = <ArbPrec as GenericEvaluatorFloat>::get_evaluator_single(
                &mut configured_inline,
            )(&arbitrary_values);
            assert!(
                (inline_arbitrary.re - retained_arbitrary.re).abs()
                    < zero.from_usize(10).powi(-290)
            );
            assert_eq!(inline_arbitrary.im, zero);
        }
        // The same production entry point retains shared sub-evaluators for the
        // hyperdual backend when `inline_numerator_functions = false`.
        let (mut dual, _) = EvaluatorStack::new_explicit_sum_with_timings(
            &[source],
            &builder,
            &[definition],
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
            &EvaluatorSettings {
                store_atom: true,
                inline_numerator_functions: false,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(
            dual.single_parametric
                .fn_map_entries
                .iter()
                .any(|entry| entry.inlining == InliningPolicy::Never)
        );
        assert!(
            !dual
                .single_parametric
                .f64_eager
                .export_instructions()
                .sub_evaluators
                .is_empty()
        );
        let values = [1.0, 1.0, 2.0, 0.0].map(|v| Complex::new_re(F(v)));
        let actual =
            <f64 as GenericEvaluatorFloat>::get_evaluator(&mut dual.single_parametric)(&values);
        let [DualOrNot::Dual(actual)] = actual.as_slice() else {
            panic!("expected dual result")
        };
        let derivative: f64 = (1..=32)
            .flat_map(|j| (1..=16).map(move |i| -1.0 / ((3 + i + j) as f64).powi(2)))
            .sum();
        assert!((actual.values[0].re.0 - expected).abs() < 1e-12);
        assert!((actual.values[1].re.0 - derivative).abs() < 1e-12);
    }

    #[test]
    fn builder_marks_real_params_and_constant_dual_zeros_without_touching_complex_groups() {
        let mut builder = ParamBuilder::<f64>::new_empty();
        let m_real = symbol!("builder_real_test::m_real").to_atom();
        let g_complex = symbol!("builder_real_test::g_complex").to_atom();
        let k_loop = symbol!("builder_real_test::k_loop").to_atom();
        let pol = symbol!("builder_real_test::pol").to_atom();
        let extra = symbol!("builder_real_test::extra").to_atom();

        builder.pairs.model_parameters = [m_real.clone(), g_complex.clone()].into_iter().collect();
        builder.pairs.polarizations = [pol.clone()].into_iter().collect();
        builder.pairs.loop_moms_spatial = [k_loop.clone()].into_iter().collect();
        builder.pairs.additional_params = [extra.clone()].into_iter().collect();
        let param_count = builder.pairs.update_ranges();
        builder.values = vec![vec![
            Complex::new(F(4.7), F(0.0)),
            Complex::new(F(0.0), F(1.2)),
            Complex::new(F(0.5), F(-0.5)),
            Complex::new(F(1.3), F(0.0)),
            Complex::new(F(0.2), F(0.8)),
        ]];

        let m_idx = builder.pairs.model_parameters.value_range.start;
        let g_idx = m_idx + 1;
        let pol_idx = builder.pairs.polarizations.value_range.start;
        let k_idx = builder.pairs.loop_moms_spatial.value_range.start;
        let extra_idx = builder.pairs.additional_params.value_range.start;

        let zeros = builder.pairs.constant_dual_zero_components(2, param_count);
        assert!(zeros.contains(&(m_idx, 1)));
        assert!(zeros.contains(&(g_idx, 1)));
        assert!(zeros.contains(&(pol_idx, 1)));
        assert!(!zeros.contains(&(k_idx, 1)));
        assert!(!zeros.contains(&(extra_idx, 1)));

        let reals_scalar = builder.pairs.real_param_indices(
            1,
            param_count,
            builder.values.first().map(Vec::as_slice),
        );
        assert!(reals_scalar.contains(&m_idx));
        assert!(reals_scalar.contains(&k_idx));
        assert!(!reals_scalar.contains(&g_idx));
        assert!(!reals_scalar.contains(&pol_idx));
        assert!(!reals_scalar.contains(&extra_idx));

        let reals_dual = builder.pairs.real_param_indices(
            2,
            param_count,
            builder.values.first().map(Vec::as_slice),
        );
        assert!(reals_dual.contains(&(m_idx * 2)));
        assert!(reals_dual.contains(&(m_idx * 2 + 1)));
        assert!(reals_dual.contains(&(k_idx * 2)));
        assert!(reals_dual.contains(&(k_idx * 2 + 1)));
        assert!(!reals_dual.contains(&(g_idx * 2)));
        assert!(reals_dual.contains(&(g_idx * 2 + 1)));
        assert!(!reals_dual.contains(&(pol_idx * 2)));
        assert!(!reals_dual.contains(&(extra_idx * 2)));

        let expr = (m_real.pow(2) + k_loop.pow(2)).pow((1, 2)) * &g_complex * &pol + &extra;
        let mut ev = GenericEvaluator::new_from_builder(
            [expr],
            &builder,
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
            OptimizationSettings::default(),
            &EvaluatorSettings::default(),
        )
        .unwrap();

        let exported = ev.f64_eager.export_instructions();
        assert!(
            exported.instructions.iter().any(|instr| matches!(
                instr,
                Instruction::Fun(_, call, true) if call.0 == Symbol::SQRT
            )),
            "expected sqrt(m_real^2 + k_loop^2) to be marked real"
        );

        let m = 4.7_f64;
        let k = 1.3_f64;
        let g = Complex::new(F(0.0), F(1.2));
        let p = Complex::new(F(0.5), F(-0.5));
        let e = Complex::new(F(0.2), F(0.8));
        let de = Complex::new(F(0.3), F(-0.4));
        let mut inputs = vec![Complex::new(F(0.0), F(0.0)); param_count * 2];
        inputs[m_idx * 2] = Complex::new_re(F(m));
        inputs[g_idx * 2] = g;
        inputs[pol_idx * 2] = p;
        inputs[k_idx * 2] = Complex::new_re(F(k));
        inputs[k_idx * 2 + 1] = Complex::new_re(F(1.0));
        inputs[extra_idx * 2] = e;
        inputs[extra_idx * 2 + 1] = de;

        let out = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut ev)(&inputs);
        let [DualOrNot::Dual(out)] = out.as_slice() else {
            panic!("expected dual output");
        };
        let energy = (m * m + k * k).sqrt();
        let d_energy = k / energy;
        let expected_val = Complex::new_re(F(energy)) * g * p + e;
        let expected_deriv = Complex::new_re(F(d_energy)) * g * p + de;
        assert!((out.values[0].re.0 - expected_val.re.0).abs() < 1e-12);
        assert!((out.values[0].im.0 - expected_val.im.0).abs() < 1e-12);
        assert!((out.values[1].re.0 - expected_deriv.re.0).abs() < 1e-12);
        assert!((out.values[1].im.0 - expected_deriv.im.0).abs() < 1e-12);
    }

    #[test]
    fn shared_numerator_component_memoization_matches_eager_factored_reference() {
        use spenso::network::library::symbolic::ETS;

        test_initialise().unwrap();
        let family = symbol!("evaluator_test::memoized_component_family");
        let scalar = symbol!("evaluator_test::memoized_component_scalar");
        let q = Atom::var(symbol!("evaluator_test::memoized_component_q"));
        let x = Atom::var(symbol!("evaluator_test::memoized_component_x"));
        let alias = function!(symbol!("evaluator_test::memoized_component_weight"), 0);
        // This is an original scalar parameter, even though its head resembles
        // a generated numerator component. It must never enter that catalog.
        let foreign_head = symbol!("gammalooprs::numerator_component_0");
        let foreign = function!(foreign_head, 99);
        let weight = (&x + 2) * (&x + 3) * (&x + 5);
        let alias_body = &q * &x * &weight * &foreign;
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x.clone(), foreign.clone()].into_iter().collect();
        builder.pairs.update_ranges();
        builder
            .fn_map
            .add_aliases([(alias.clone(), alias_body.clone())])
            .unwrap();
        builder.reps.push(FnMapEntry {
            inlining: InliningPolicy::Always,
            is_alias: false,
            lhs: alias.clone(),
            rhs: alias_body.clone(),
            tags: vec![Atom::num(0)],
            args: vec![],
        });
        let indices = [
            parse_lit!(spenso::mink(4, 101)),
            parse_lit!(spenso::mink(4, 102)),
            parse_lit!(spenso::mink(4, 103)),
            parse_lit!(spenso::mink(4, 104)),
            parse_lit!(spenso::mink(4, 105)),
            parse_lit!(spenso::mink(4, 106)),
        ];
        let metric_product = Atom::mul_many(
            indices
                .as_chunks::<2>()
                .0
                .iter()
                .map(|pair| function!(ETS.metric, &pair[0], &pair[1])),
        );
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0, q.clone()),
                rhs: &alias * metric_product,
                tags: vec![Atom::num(0)],
                args: vec![Indeterminate::try_from(q.clone()).unwrap()],
            })
            .unwrap(),
        );
        let declared_slots = definition.rhs.structure().logical_slots();
        assert_eq!(declared_slots.len(), 6);
        let selector = |components: [i64; 6]| {
            Atom::mul_many(indices.iter().zip(components).map(|(index, component)| {
                function!(ETS.delta, function!(AIND_SYMBOLS.cind, component), index)
            }))
        };
        let roots = [
            function!(family, 0, 3) * selector([0, 0, 0, 0, 0, 0]),
            function!(family, 0, 5) * selector([1, 1, 0, 0, 0, 0]),
        ];
        let settings = EvaluatorSettings {
            store_atom: true,
            ..Default::default()
        };
        let prepare = |enabled| {
            struct Restore(Option<(bool, [usize; 3])>);
            impl Drop for Restore {
                fn drop(&mut self) {
                    COMPONENT_COLLECTION_TEST_STATE.with(|state| {
                        *state.borrow_mut() = self.0.take();
                    });
                }
            }
            let restore = Restore(
                COMPONENT_COLLECTION_TEST_STATE
                    .with(|state| state.replace(Some((enabled, [0; 3])))),
            );
            let result = EvaluatorStack::preprocess_numerator_families(
                &roots,
                &builder,
                std::slice::from_ref(&definition),
                &settings,
                scalar,
                InliningPolicy::Always,
            )
            .unwrap();
            let counts =
                COMPONENT_COLLECTION_TEST_STATE.with(|state| state.borrow().as_ref().unwrap().1);
            drop(restore);
            (result, counts)
        };
        let ((eager_atoms, eager_builder), eager_counts) = prepare(false);
        let ((cached_atoms, cached_builder), cached_counts) = prepare(true);
        // Three independent Minkowski metrics have 4^3 populated components,
        // with exactly two literal scalar values, +alias and -alias. Captured q
        // prevents closing the family before this finite component boundary.
        assert_eq!(eager_counts, [64, 0, 2]);
        assert_eq!(cached_counts, [64, 62, 2]);
        assert_eq!(definition.rhs.structure().logical_slots(), declared_slots);
        assert_eq!(
            &eager_builder.reps[..builder.reps.len()],
            builder.reps.as_slice()
        );
        assert_eq!(
            &cached_builder.reps[..builder.reps.len()],
            builder.reps.as_slice()
        );
        assert_eq!(cached_builder.reps[0].rhs, alias_body);
        assert_eq!(cached_builder.reps.len(), eager_builder.reps.len());
        // Independent sparse contractions enumerate their HashMap components
        // differently. Match the entire catalog by exact physical call arguments,
        // including component indices and formals, without sorting tensor axes.
        let signature = |entry: &FnMapEntry| {
            (
                entry.is_alias,
                entry.tags.clone(),
                entry
                    .args
                    .iter()
                    .cloned()
                    .map(Atom::from)
                    .collect::<Vec<_>>(),
                entry
                    .lhs
                    .as_fun_view()
                    .unwrap()
                    .iter()
                    .map(|arg| arg.to_owned())
                    .collect::<Vec<_>>(),
            )
        };
        let eager_generated = &eager_builder.reps[builder.reps.len()..];
        let cached_generated = &cached_builder.reps[builder.reps.len()..];
        let mut cached_by_signature = HashMap::new();
        for (index, entry) in cached_generated.iter().enumerate() {
            assert!(
                cached_by_signature
                    .insert(signature(entry), (index, entry))
                    .is_none()
            );
        }
        let mut paired = Vec::new();
        let mut eager_signatures = HashSet::new();
        let mut matched_cached = HashSet::new();
        let mut permutation = Vec::new();
        let mut heads = HashMap::new();
        for eager in eager_generated {
            let key = signature(eager);
            assert!(eager_signatures.insert(key.clone()));
            let &(index, cached) = cached_by_signature.get(&key).unwrap();
            assert!(matched_cached.insert(index));
            permutation.push(index);
            paired.push((eager, cached));
            let old = eager.lhs.as_fun_view().unwrap().get_symbol();
            let new = cached.lhs.as_fun_view().unwrap().get_symbol();
            if let Some(previous) = heads.insert(new, old) {
                assert_eq!(previous, old);
            }
        }
        assert_eq!(paired.len(), cached_generated.len());
        assert_eq!(matched_cached.len(), cached_by_signature.len());
        let mut inverse_permutation = vec![usize::MAX; permutation.len()];
        for (old, new) in permutation.iter().copied().enumerate() {
            assert_eq!(inverse_permutation[new], usize::MAX);
            inverse_permutation[new] = old;
        }
        for (old, new) in permutation.iter().copied().enumerate() {
            assert_eq!(inverse_permutation[new], old);
            assert_eq!(permutation[inverse_permutation[new]], new);
        }
        assert!(!heads.contains_key(&foreign_head));
        assert_eq!(
            heads.values().copied().collect::<HashSet<_>>().len(),
            heads.len()
        );
        let inverse = heads
            .iter()
            .map(|(new, old)| (*old, *new))
            .collect::<HashMap<_, _>>();
        assert_eq!(inverse.len(), heads.len());
        // Only the freshly scoped generated function heads differ between the
        // two complete runs; normalize those exact paired heads, never a prefix.
        let rename_heads = |atom: &Atom, names: &HashMap<Symbol, Symbol>| {
            atom.replace_map(|part, _, out| {
                if let AtomView::Fun(call) = part
                    && let Some(head) = names.get(&call.get_symbol())
                {
                    **out = FunctionBuilder::new(*head).add_args(call.iter()).finish();
                }
            })
        };
        let normalize = |atom: &Atom| rename_heads(atom, &heads);
        let restore = |atom: &Atom| rename_heads(atom, &inverse);
        assert_eq!(normalize(&foreign), foreign);
        assert_eq!(restore(&foreign), foreign);
        for (eager, cached) in paired {
            assert_eq!(eager.lhs, normalize(&cached.lhs));
            assert_eq!(eager.rhs, normalize(&cached.rhs));
            assert_eq!(restore(&normalize(&cached.lhs)), cached.lhs);
            assert_eq!(restore(&normalize(&cached.rhs)), cached.rhs);
            assert_eq!(normalize(&restore(&eager.lhs)), eager.lhs);
            assert_eq!(normalize(&restore(&eager.rhs)), eager.rhs);
            assert_eq!(eager.args, cached.args);
            assert_eq!(eager.tags, cached.tags);
            assert_eq!(eager.inlining, cached.inlining);
            assert_eq!(eager.is_alias, cached.is_alias);
        }
        assert_eq!(eager_atoms.len(), cached_atoms.len());
        for (eager, cached) in eager_atoms.iter().zip(&cached_atoms) {
            assert_eq!(eager.get_root(), &normalize(cached.get_root()));
            assert_eq!(&restore(&normalize(cached.get_root())), cached.get_root());
            assert_eq!(&normalize(&restore(eager.get_root())), eager.get_root());
            assert_eq!(eager.get_aliases().len(), cached.get_aliases().len());
            for (handle, body) in cached.get_aliases() {
                assert_eq!(restore(&normalize(handle)), *handle);
                assert_eq!(restore(&normalize(body)), *body);
            }
            for (handle, body) in eager.get_aliases() {
                assert_eq!(normalize(&restore(handle)), *handle);
                assert_eq!(normalize(&restore(body)), *body);
            }
            let normalized_aliases = cached
                .get_aliases()
                .iter()
                .map(|(handle, body)| (normalize(handle), normalize(body)))
                .collect::<HashMap<_, _>>();
            assert_eq!(normalized_aliases.len(), cached.get_aliases().len());
            assert!(
                eager
                    .get_aliases()
                    .iter()
                    .all(|(handle, body)| normalized_aliases.get(handle) == Some(body))
            );
        }
        for (atoms, prepared) in [(eager_atoms, eager_builder), (cached_atoms, cached_builder)] {
            let mut evaluator = GenericEvaluator::new_from_builder(
                atoms,
                &prepared,
                Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
                settings.optimization_settings(),
                &settings,
            )
            .unwrap();
            let values = [1.0, 1.0, 7.0, 0.0].map(|v| Complex::new_re(F(v)));
            let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&values);
            assert_eq!(actual.len(), 2);
            for (result, expected) in actual.iter().zip([[1512.0, 2646.0], [-2520.0, -4410.0]]) {
                let DualOrNot::Dual(result) = result else {
                    panic!("expected dual result");
                };
                assert_eq!(
                    result.values,
                    expected.map(|v| Complex::new_re(F(v))).to_vec()
                );
            }
        }
    }

    #[test]
    fn shared_numerator_outer_projectors_prune_unreachable_component_dependencies() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::reachable_numerator_family");
        let q = Atom::var(symbol!("evaluator_test::reachable_numerator_q"));
        let x = Atom::var(symbol!("evaluator_test::reachable_numerator_x"));
        let vector = SPENSO_TAG.tensor_symbol("evaluator_test::reachable_numerator_vector");
        let original = symbol!("evaluator_test::reachable_original_function");
        let index = parse_lit!(spenso::mink(4, 1));
        let temporal = GS.energy_delta(index.as_view());
        let spatial = GS.emr_vec(EdgeIndex(7), index.as_view());
        let weight = Atom::add_many((1..512).map(|i| (&x + i).pow(2)));
        assert!(weight.as_view().get_byte_size() >= NETWORK_SCALAR_ALIAS_MIN_BYTES);
        let definitions = [
            // All four components exist, but the outer temporal projector uses one.
            &q * &weight * function!(vector, index),
            // The outer projector kills the entire large spatial summand, including
            // its populated components and their otherwise retained scalar aliases.
            &temporal + &q * weight * spatial,
        ]
        .into_iter()
        .enumerate()
        .map(|(i, rhs)| {
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, i, q.clone()),
                    rhs,
                    tags: vec![Atom::num(i)],
                    args: vec![Indeterminate::try_from(q.clone()).unwrap()],
                })
                .unwrap(),
            )
        })
        .collect::<Vec<_>>();
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [
            x.clone(),
            function!(vector, function!(AIND_SYMBOLS.cind, 0)),
        ]
        .into_iter()
        .collect();
        builder.pairs.update_ranges();
        builder
            .add_tagged_function(
                original,
                vec![Atom::num(0)],
                String::new(),
                Vec::<Indeterminate>::new(),
                x + 11,
            )
            .unwrap();
        let settings = EvaluatorSettings {
            store_atom: true,
            ..Default::default()
        };
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[
                function!(family, 0, 3) * &temporal,
                function!(family, 1, 3) * temporal,
                function!(original, 0),
            ],
            &builder,
            &definitions,
            &settings,
            symbol!("evaluator_test::reachable_numerator_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        assert_eq!(
            &prepared.reps[..builder.reps.len()],
            builder.reps.as_slice()
        );
        let generated = &prepared.reps[builder.reps.len()..];
        assert_eq!(
            generated
                .iter()
                .filter(|entry| entry
                    .lhs
                    .as_fun_view()
                    .unwrap()
                    .get_symbol()
                    .get_name()
                    .starts_with("gammalooprs::numerator_component_"))
                .count(),
            2
        );
        assert_eq!(
            generated
                .iter()
                .filter(
                    |entry| entry.rhs.as_view().get_byte_size() >= NETWORK_SCALAR_ALIAS_MIN_BYTES
                )
                .count(),
            1
        );
        assert!(
            generated
                .iter()
                .any(|entry| entry.lhs == atoms[1].get_root()
                    && entry.rhs.is_one()
                    && entry.args.is_empty())
        );
        for component in 1..4 {
            assert!(generated.iter().all(|entry| {
                !entry
                    .rhs
                    .contains(&function!(vector, function!(AIND_SYMBOLS.cind, component)))
            }));
        }
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let w = (1..512).map(|i| i * i).sum::<i64>() as f64;
        let dw = (1..512).map(|i| 2 * i).sum::<i64>() as f64;
        let values = [0.0, 1.0, 7.0, 0.0].map(|value| Complex::new_re(F(value)));
        for compile in [false, true] {
            if compile {
                evaluator
                    .activate_symjit(&CompilationOptionsSnapshot {
                        optimization_level: CompilationOptimizationLevel::O0,
                        ..Default::default()
                    })
                    .unwrap();
                assert_eq!(evaluator.active_f64_backend(), ActiveF64Backend::Symjit);
            }
            let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&values);
            assert_eq!(actual.len(), 3);
            for (actual, expected) in
                actual
                    .iter()
                    .zip([[21.0 * w, 21.0 * dw], [1.0, 0.0], [11.0, 1.0]])
            {
                let DualOrNot::Dual(actual) = actual else {
                    panic!("expected dual result")
                };
                assert_eq!(
                    actual.values,
                    expected.map(|value| Complex::new_re(F(value))).to_vec()
                );
            }
        }
    }

    #[test]
    fn shared_numerator_families_skip_unused_bodies_and_validate_calls() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::filtered_numerator_family");
        let q = Atom::var(symbol!("evaluator_test::filtered_numerator_q"));
        let x = Atom::var(symbol!("evaluator_test::filtered_numerator_x"));
        let tensor = SPENSO_TAG.tensor_symbol("evaluator_test::unused_numerator_tensor");
        let weight = Atom::add_many((1..512).map(|i| (&x + i).pow(2)));
        let definitions = [
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 0, q.clone()),
                    rhs: &q * &x,
                    tags: vec![Atom::num(0)],
                    args: vec![Indeterminate::try_from(q.clone()).unwrap()],
                })
                .unwrap(),
            ),
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 1, q.clone()),
                    rhs: weight
                        * function!(
                            tensor,
                            parse_lit!(spenso::mink(evaluator_test::unused_dimension, 1))
                        ),
                    tags: vec![Atom::num(1)],
                    args: vec![Indeterminate::try_from(q).unwrap()],
                })
                .unwrap(),
            ),
        ];
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let alias = symbol!("evaluator_test::filtered_numerator_scalar");
        let (zero, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[Atom::Zero],
            &builder,
            &definitions,
            &settings,
            alias,
            InliningPolicy::Never,
        )
        .unwrap();
        assert!(zero[0].get_root().is_zero());
        assert!(prepared.reps.is_empty());
        let (live, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[function!(family, 0, 3)],
            &builder,
            &definitions,
            &settings,
            alias,
            InliningPolicy::Never,
        )
        .unwrap();
        assert!(
            prepared
                .reps
                .iter()
                .all(|entry| entry.tags[0] == Atom::num(0))
        );
        let mut evaluator = GenericEvaluator::new_from_builder(
            live,
            &prepared,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        assert_eq!(
            <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[
                Complex::new_re(F(2.0))
            ]),
            Complex::new_re(F(6.0))
        );
        // The unsupported dimension is harmless only while the body is unreferenced.
        assert!(
            EvaluatorStack::preprocess_numerator_families(
                &[function!(family, 1, 3)],
                &builder,
                &definitions,
                &settings,
                alias,
                InliningPolicy::Never,
            )
            .is_err()
        );
        for invalid in [
            function!(family, 99, 3),
            function!(family, 0),
            function!(family, 0, 3, 4),
        ] {
            assert!(
                EvaluatorStack::preprocess_numerator_families(
                    &[invalid],
                    &builder,
                    &definitions,
                    &settings,
                    alias,
                    InliningPolicy::Never,
                )
                .is_err()
            );
        }
        let mut conflict = (*definitions[1]).clone();
        conflict.rhs = conflict.rhs.with_checked_expression(Atom::Zero).unwrap();
        assert!(
            EvaluatorStack::preprocess_numerator_families(
                &[Atom::Zero],
                &builder,
                &[definitions[1].clone(), Arc::new(conflict)],
                &settings,
                alias,
                InliningPolicy::Never,
            )
            .is_err()
        );
        let mut repeated_formal = (*definitions[0]).clone();
        repeated_formal.args.push(repeated_formal.args[0].clone());
        repeated_formal.lhs = function!(
            family,
            0,
            Atom::from(repeated_formal.args[0].clone()),
            Atom::from(repeated_formal.args[1].clone())
        );
        let error = EvaluatorStack::preprocess_numerator_families(
            &[Atom::Zero],
            &builder,
            &[Arc::new(repeated_formal)],
            &settings,
            alias,
            InliningPolicy::Never,
        )
        .err()
        .expect("duplicate formal arguments must be rejected even for unused families");
        assert!(
            error
                .to_string()
                .contains("formal arguments must be distinct")
        );
        let mut nested = (*definitions[0]).clone();
        nested.rhs = nested
            .rhs
            .with_checked_expression(function!(family, 1, 3))
            .unwrap();
        assert!(
            EvaluatorStack::preprocess_numerator_families(
                &[function!(family, 0, 3)],
                &builder,
                &[Arc::new(nested), definitions[1].clone()],
                &settings,
                alias,
                InliningPolicy::Never,
            )
            .is_err()
        );
    }

    #[test]
    fn shared_ranked_zero_numerator_preserves_its_interface() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::ranked_zero_family");
        let vector = SPENSO_TAG.tensor_symbol("evaluator_test::ranked_zero_vector");
        let index = parse_lit!(spenso::mink(4, 1));
        let mut definition = NumeratorDefinition::try_from(FnMapEntry {
            inlining: InliningPolicy::Always,
            is_alias: false,
            lhs: function!(family, 0),
            rhs: function!(vector, index.clone()),
            tags: vec![Atom::num(0)],
            args: vec![],
        })
        .unwrap();
        definition.rhs = definition.rhs.with_checked_expression(Atom::Zero).unwrap();
        assert_eq!(definition.rhs.structure().logical_slots().len(), 1);
        let definitions = [Arc::new(definition)];
        let builder = ParamBuilder::new_empty();
        let settings = EvaluatorSettings::default();
        let alias = symbol!("evaluator_test::ranked_zero_scalar");
        let call = function!(family, 0);

        // A vanishing vector is not a scalar evaluator output.
        let error = EvaluatorStack::preprocess_numerator_families(
            std::slice::from_ref(&call),
            &builder,
            &definitions,
            &settings,
            alias,
            InliningPolicy::Never,
        )
        .err()
        .expect("an uncontracted zero vector must retain its port");
        assert!(
            error.to_string().contains("retains 1 tensor ports"),
            "{error:?}"
        );

        // A matching contraction is a scalar zero and needs no component functions.
        let (contracted, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[&call * GS.energy_delta(index.as_view())],
            &builder,
            &definitions,
            &settings,
            alias,
            InliningPolicy::Never,
        )
        .unwrap();
        assert!(contracted[0].get_root().is_zero());
        assert!(prepared.reps.is_empty());

        // Different abstract indices leave an outer product, even when every
        // component vanishes. They cannot silently close the zero family's port.
        let other_index = parse_lit!(spenso::mink(4, 2));
        let error = EvaluatorStack::preprocess_numerator_families(
            &[call * GS.energy_delta(other_index.as_view())],
            &builder,
            &definitions,
            &settings,
            alias,
            InliningPolicy::Never,
        )
        .err()
        .expect("mismatched zero-vector ports must not contract");
        assert!(
            error.to_string().contains("retains 2 tensor ports"),
            "{error:?}"
        );
    }

    #[test]
    fn shared_scalar_zero_numerator_remains_a_scalar_output() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::scalar_zero_family");
        let definitions = [Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0),
                rhs: Atom::Zero,
                tags: vec![Atom::num(0)],
                args: vec![],
            })
            .unwrap(),
        )];
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[function!(family, 0)],
            &ParamBuilder::new_empty(),
            &definitions,
            &EvaluatorSettings::default(),
            symbol!("evaluator_test::scalar_zero_alias"),
            InliningPolicy::Never,
        )
        .unwrap();
        assert!(atoms[0].get_root().is_zero());
        assert!(prepared.reps.is_empty());
    }

    #[test]
    fn scalar_argument_dots_lower_after_shared_tensor_interfaces_are_resolved() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::scalar_dot_argument_family");
        let index = parse_lit!(spenso::mink(4, 719));
        let definitions = [Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0),
                rhs: GS.energy_delta(index.as_view()),
                tags: vec![Atom::num(0)],
                args: vec![],
            })
            .unwrap(),
        )];
        assert_eq!(definitions[0].rhs.rank(), 1);
        let momentum = GS.emr_mom(EdgeIndex(8), parse_lit!(spenso::mink(4)));
        let squared = function!(SPENSO_TAG.dot, &momentum, &momentum);
        let scalar = function!(GS.tree_denom_wrapper, (&squared - 4).pow(-1))
            + function!(GS.on_shell_energy, 7, &squared + 9);
        let call = function!(family, 0);
        let mut builder = ParamBuilder::new_empty();
        let argument = symbol!("evaluator_test::scalar_dot_argument");
        builder
            .add_function(GS.tree_denom_wrapper, vec![argument], Atom::var(argument))
            .unwrap();
        builder
            .add_function(
                GS.on_shell_energy,
                vec![symbol!("evaluator_test::scalar_dot_owner"), argument],
                Atom::var(argument).pow((1, 2)),
            )
            .unwrap();
        builder.pairs.additional_params = (0..4)
            .map(|component| GS.emr_mom(EdgeIndex(8), GS.cind(component)))
            .collect();
        builder.pairs.update_ranges();
        for do_algebra in [false, true] {
            let settings = EvaluatorSettings {
                do_algebra,
                ..Default::default()
            };
            let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
                &[&call * GS.energy_delta(index.as_view()) * &scalar],
                &builder,
                &definitions,
                &settings,
                symbol!("evaluator_test::scalar_dot_alias"),
                InliningPolicy::Never,
            )
            .unwrap();
            assert!(
                std::iter::once(atoms[0].get_root())
                    .chain(atoms[0].get_aliases().values())
                    .chain(prepared.reps.iter().map(|entry| &entry.rhs))
                    .all(|body| !body.contains_symbol(SPENSO_TAG.dot))
            );
            let mut evaluator = GenericEvaluator::new_from_builder(
                atoms,
                &prepared,
                None,
                settings.optimization_settings(),
                &settings,
            )
            .unwrap();
            // q^2 = 25 - 1 - 4 - 4 = 16, so the two scalar arguments
            // independently give 1/(16-4) and sqrt(16+9).
            let values = [5.0, 1.0, 2.0, 2.0].map(|value| Complex::new_re(F(value)));
            let actual =
                <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&values);
            assert!((actual.re.0 - 61.0 / 12.0).abs() < 1e-12);
            assert_eq!(actual.im.0, 0.0);

            let error = EvaluatorStack::preprocess_numerator_families(
                &[&call * &scalar],
                &builder,
                &definitions,
                &settings,
                symbol!("evaluator_test::scalar_dot_open_alias"),
                InliningPolicy::Never,
            )
            .err()
            .expect("lowering scalar arguments must retain the unclosed family port");
            assert!(
                error.to_string().contains("retains 1 tensor ports"),
                "{error:?}"
            );
        }
    }

    #[test]
    fn shared_numerator_call_lookup_binds_function_arguments_simultaneously() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::lookup_numerator_family");
        let other_family = symbol!("evaluator_test::lookup_other_numerator_family");
        let formal = symbol!("evaluator_test::lookup_numerator_argument"; Scalar);
        let nested = symbol!("evaluator_test::lookup_nested_argument"; Scalar);
        let q = function!(formal, 0);
        let r = function!(formal, 1);
        let nested_argument = function!(nested, &q + 1);
        let definitions = [(family, &q + 10 * &r), (other_family, 2 * &q + 3 * &r)]
            .into_iter()
            .map(|(head, rhs)| {
                Arc::new(
                    NumeratorDefinition::try_from(FnMapEntry {
                        inlining: InliningPolicy::Always,
                        is_alias: false,
                        lhs: function!(head, 7, &q, &r),
                        rhs,
                        tags: vec![Atom::num(7)],
                        args: [&q, &r]
                            .into_iter()
                            .map(|arg| Indeterminate::try_from(arg.clone()).unwrap())
                            .collect(),
                    })
                    .unwrap(),
                )
            })
            .collect::<Vec<_>>();
        let roots = [
            function!(family, 7, &r, &q),
            function!(family, 7, &nested_argument, &r),
            function!(other_family, 7, &r, &q),
            function!(family, 7, &nested_argument, &q),
        ];
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &roots,
            &ParamBuilder::new_empty(),
            &definitions,
            &EvaluatorSettings::default(),
            symbol!("evaluator_test::lookup_numerator_scalar"),
            InliningPolicy::Never,
        )
        .unwrap();
        let replacements = prepared
            .reps
            .iter()
            .map(|entry| entry.replacement())
            .collect::<Vec<_>>();
        let expected = [
            &r + 10 * &q,
            &nested_argument + 10 * &r,
            2 * &r + 3 * &q,
            nested_argument + 10 * &q,
        ];
        for (atom, expected) in atoms.iter().zip(expected) {
            // Swapping formals and inserting an argument that contains another
            // formal must not substitute into an already inserted argument.
            assert_eq!(atom.get_root().replace_multiple(&replacements), expected);
        }
    }

    #[test]
    fn shared_numerator_components_prune_only_unused_formals_through_aliases() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::pruned_numerator_family");
        // Function-valued formals must be matched as complete atoms, not by head.
        let q1 = function!(symbol!("evaluator_test::pruned_numerator_q"), 0);
        let q2 = function!(symbol!("evaluator_test::pruned_numerator_q"), 1);
        let x = Atom::var(symbol!("evaluator_test::pruned_numerator_x"));
        let vector = SPENSO_TAG.tensor_symbol("evaluator_test::pruned_numerator_vector");
        let index = parse_lit!(spenso::mink(4, 1));
        let weight = Atom::add_many((1..512).map(|i| (&x + i).pow(2)));
        assert!(weight.as_view().get_byte_size() >= NETWORK_SCALAR_ALIAS_MIN_BYTES);
        let formals = [q1.clone(), q2.clone()]
            .into_iter()
            .map(|arg| Indeterminate::try_from(arg).unwrap())
            .collect::<Vec<_>>();
        let definitions = [
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 0, q1.clone(), q2.clone()),
                    rhs: (&q1 + &x) * &weight * GS.energy_delta(index.as_view()),
                    tags: vec![Atom::num(0)],
                    args: formals.clone(),
                })
                .unwrap(),
            ),
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 1, q1.clone(), q2.clone()),
                    rhs: weight,
                    tags: vec![Atom::num(1)],
                    args: formals,
                })
                .unwrap(),
            ),
        ];
        let roots = [
            function!(family, 0, 3, 5) * function!(vector, index.clone()),
            function!(family, 0, 3, 99) * function!(vector, index),
            function!(family, 1, 3, 5),
            function!(family, 1, 17, 99),
        ];
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x, function!(vector, function!(AIND_SYMBOLS.cind, 0))]
            .into_iter()
            .collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings {
            store_atom: true,
            ..Default::default()
        };
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &roots,
            &builder,
            &definitions,
            &settings,
            symbol!("evaluator_test::pruned_numerator_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        assert_eq!(atoms[0].get_root(), atoms[1].get_root());
        assert_eq!(atoms[2].get_root(), atoms[3].get_root());
        assert!(prepared.reps.iter().any(|entry| {
            entry
                .lhs
                .as_fun_view()
                .unwrap()
                .get_symbol()
                .get_name()
                .starts_with("gammalooprs::numerator_coefficient_")
                && entry.rhs.as_view().get_byte_size() >= NETWORK_SCALAR_ALIAS_MIN_BYTES
        }));
        let surviving_formals = prepared
            .reps
            .iter()
            .flat_map(|entry| entry.args.iter().cloned())
            .collect::<HashSet<_>>();
        assert_eq!(surviving_formals.len(), 1);
        assert!(prepared.reps.iter().all(|entry| entry.args.len() <= 1));
        // The already scalar family keeps its original boundary. Its additive
        // body can yield several components; none may retain either formal.
        let scalar_entries = prepared
            .reps
            .iter()
            .filter(|entry| entry.tags[0] == Atom::num(1))
            .collect::<Vec<_>>();
        assert!(!scalar_entries.is_empty());
        assert!(scalar_entries.iter().all(|entry| entry.args.is_empty()));
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let values = [0.0, 1.0, 7.0, 0.0].map(|v| Complex::new_re(F(v)));
        let w = (1..512).map(|i| i * i).sum::<i64>() as f64;
        let dw = (1..512).map(|i| 2 * i).sum::<i64>() as f64;
        for compile in [false, true] {
            if compile {
                evaluator
                    .activate_symjit(&CompilationOptionsSnapshot {
                        optimization_level: CompilationOptimizationLevel::O0,
                        ..Default::default()
                    })
                    .unwrap();
                assert_eq!(evaluator.active_f64_backend(), ActiveF64Backend::Symjit);
            }
            let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&values);
            for (i, result) in actual.iter().enumerate() {
                let DualOrNot::Dual(result) = result else {
                    panic!("expected dual result")
                };
                let expected = if i < 2 {
                    [21.0 * w, 7.0 * (w + 3.0 * dw)]
                } else {
                    [w, dw]
                };
                assert_eq!(
                    result.values,
                    expected.map(|v| Complex::new_re(F(v))).to_vec()
                );
            }
        }
    }

    #[test]
    fn shared_numerator_pruning_preserves_formals_captured_by_parameter_aliases() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::captured_numerator_family");
        let alias = function!(symbol!("evaluator_test::captured_numerator_alias"), 0);
        let q = Atom::var(symbol!("evaluator_test::captured_numerator_q"));
        let x = Atom::var(symbol!("evaluator_test::captured_numerator_x"));
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x.clone()].into_iter().collect();
        builder.pairs.update_ranges();
        builder
            .fn_map
            .add_aliases([(alias.clone(), &q * &x)])
            .unwrap();
        builder.reps.push(FnMapEntry {
            inlining: InliningPolicy::Always,
            is_alias: false,
            lhs: alias.clone(),
            rhs: &q * x,
            tags: vec![Atom::num(0)],
            args: vec![],
        });
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0, q.clone()),
                rhs: alias,
                tags: vec![Atom::num(0)],
                args: vec![Indeterminate::try_from(q).unwrap()],
            })
            .unwrap(),
        );
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[function!(family, 0, 3) + function!(family, 0, 5)],
            &builder,
            &[definition],
            &settings,
            symbol!("evaluator_test::captured_numerator_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        assert_eq!(prepared.reps.last().unwrap().args.len(), 1);
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&[
            Complex::new_re(F(2.0)),
            Complex::new_re(F(1.0)),
        ]);
        let [DualOrNot::Dual(actual)] = actual.as_slice() else {
            panic!("expected dual result")
        };
        assert_eq!(
            actual.values,
            vec![Complex::new_re(F(16.0)), Complex::new_re(F(8.0))]
        );
    }

    #[test]
    fn shared_numerator_products_close_before_componentization() {
        use spenso::network::library::symbolic::ETS;

        test_initialise().unwrap();
        let family = symbol!("evaluator_test::joint_numerator_family");
        let x = Atom::var(symbol!("evaluator_test::joint_numerator_x"));
        let q = Atom::var(symbol!("evaluator_test::joint_numerator_q"));
        let r = Atom::var(symbol!("evaluator_test::joint_numerator_r"));
        let mu = parse_lit!(spenso::mink(4, 1));
        let nu = parse_lit!(spenso::mink(4, 2));
        let projector = function!(ETS.metric, &mu, &nu);
        let definitions = [
            (&q, (&q + &x) * (&x + 1) * GS.energy_delta(mu.as_view())),
            (&r, (&r - 2 * &x) * GS.energy_delta(nu.as_view())),
        ]
        .into_iter()
        .enumerate()
        .map(|(index, (formal, rhs))| {
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, index, formal.clone()),
                    rhs,
                    tags: vec![Atom::num(index)],
                    args: vec![Indeterminate::try_from(formal.clone()).unwrap()],
                })
                .unwrap(),
            )
        })
        .collect::<Vec<_>>();
        let mut roots = vec![
            (&x + 7) * function!(family, 0, &x + 2) * function!(family, 1, 2 * &x + 3) * &projector,
            (&x + 8) * function!(family, 0, 3 * &x + 4) * function!(family, 1, &x + 5) * projector,
        ];
        // This sum is already scalar, but its interior still needs joint
        // preparation before the outer scalar product makes it opaque.
        roots.push((&x + 9) * (&roots[0] + &roots[1]));
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &roots,
            &builder,
            &definitions,
            &settings,
            symbol!("evaluator_test::joint_numerator_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        // Both argument rows reuse one closed scalar body, rather than the
        // separately materialized open components of either numerator.
        assert_eq!(prepared.reps.len(), 1);
        assert_eq!(prepared.reps[0].args.len(), 2);
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&[
            Complex::new_re(F(1.0)),
            Complex::new_re(F(1.0)),
        ]);
        for (actual, expected) in
            actual
                .iter()
                .zip([[192.0, 216.0], [576.0, 496.0], [7680.0, 7888.0]])
        {
            let DualOrNot::Dual(actual) = actual else {
                panic!("expected dual result")
            };
            assert_eq!(
                actual.values,
                expected.map(|v| Complex::new_re(F(v))).to_vec()
            );
        }
    }

    #[test]
    fn shared_numerator_residue_sum_closes_through_color_trace_and_outer_gamma() {
        use idenso::{color::CS, dirac::gamma_tensor};

        test_initialise().unwrap();
        let family = symbol!("evaluator_test::trace_joint_family");
        let q = Atom::var(symbol!("evaluator_test::trace_joint_q"));
        let x = Atom::var(symbol!("evaluator_test::trace_joint_x"));
        let mu = parse_lit!(spenso::mink(4, 1));
        let left = parse_lit!(spenso::bis(4, 3));
        let right = parse_lit!(spenso::bis(4, 4));
        let generator = CS.chain_t(parse_lit!(spenso::coad(8, 7)));
        let compact_body = (&q + &x)
            * spenso::chain!(
                &left,
                &right,
                function!(
                    idenso::dirac::AGS.gamma,
                    SPENSO_TAG.chain_in,
                    SPENSO_TAG.chain_out,
                    &mu
                )
            );
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0, &q),
                rhs: (&q + &x) * gamma_tensor(left.clone(), right.clone(), mu.clone()),
                tags: vec![Atom::num(0)],
                args: vec![Indeterminate::try_from(q).unwrap()],
            })
            .unwrap(),
        );
        let traced = |argument: Atom| {
            function!(
                SPENSO_TAG.trace,
                parse_lit!(spenso::cof(3)),
                spenso::shadowing::cyclic([
                    generator.clone(),
                    generator.clone() * function!(family, 0, argument),
                ])
            )
        };
        let root =
            ((&x + 3) * traced(&x + 2) + 2 * traced(3 * &x + 4)) * gamma_tensor(right, left, mu);
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x].into_iter().collect();
        builder.pairs.update_ranges();
        // Existing compact bodies already own in/out. They must keep their
        // ordinary interface rather than become a nested color/spin binder.
        let compact = Arc::new(FnMapEntry {
            inlining: InliningPolicy::Always,
            is_alias: false,
            rhs: definition
                .rhs
                .with_checked_expression(compact_body)
                .unwrap(),
            ..(*definition).clone()
        });
        let (unfused, joints) = EvaluatorStack::combine_numerator_families(
            std::slice::from_ref(&root),
            &[compact],
            &builder,
            &HashMap::from([((family, vec![Atom::num(0)]), 0)]),
            &HashMap::from([(family, 1)]),
            (
                symbol!("evaluator_test::trace_binder_joint"),
                symbol!("evaluator_test::trace_binder_argument"),
                SPENSO_TAG.tensor_symbol("evaluator_test::trace_binder_shadow"),
            ),
        )
        .unwrap();
        assert!(joints.is_empty());
        assert!(unfused[0].contains_symbol(family));
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[root],
            &builder,
            &[definition],
            &settings,
            symbol!("evaluator_test::trace_joint_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        assert_eq!(prepared.reps.len(), 1);
        assert_eq!(prepared.reps[0].args.len(), 1);
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&[
            Complex::new_re(F(1.0)),
            Complex::new_re(F(1.0)),
        ]);
        let [DualOrNot::Dual(actual)] = actual.as_slice() else {
            panic!("expected dual result")
        };
        // Tr_color(T^a T^a)=4 and Tr_spin(gamma_mu gamma^mu)=16.
        // The weighted affine rows give 32 at x=1, with derivative 20.
        assert_eq!(
            actual.values,
            vec![Complex::new_re(F(2048.0)), Complex::new_re(F(1280.0))]
        );
    }

    #[test]
    fn shared_numerator_core_collection_preserves_tensor_sums_and_scalar_boundaries() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::core_boundary_family");
        let joint = symbol!("evaluator_test::core_boundary_joint");
        let argument = symbol!("evaluator_test::core_boundary_argument");
        let shadow = SPENSO_TAG.tensor_symbol("evaluator_test::core_boundary_shadow");
        let q = Atom::var(symbol!("evaluator_test::core_boundary_q"));
        let x = Atom::var(symbol!("evaluator_test::core_boundary_x"));
        let vector = SPENSO_TAG.tensor_symbol("evaluator_test::core_boundary_vector");
        let mu = parse_lit!(spenso::mink(4, 1));
        let temporal = GS.energy_delta(mu.as_view());
        let companion = &temporal + &x * function!(vector, mu);
        let definitions = [&q * &temporal, &q + &x]
            .into_iter()
            .enumerate()
            .map(|(index, rhs)| {
                Arc::new(
                    NumeratorDefinition::try_from(FnMapEntry {
                        inlining: InliningPolicy::Always,
                        is_alias: false,
                        lhs: function!(family, index, &q),
                        rhs,
                        tags: vec![Atom::num(index)],
                        args: vec![Indeterminate::try_from(q.clone()).unwrap()],
                    })
                    .unwrap(),
                )
            })
            .collect::<Vec<_>>();
        let calls = HashMap::from([
            ((family, vec![Atom::num(0)]), 0),
            ((family, vec![Atom::num(1)]), 1),
        ]);
        let tag_counts = HashMap::from([(family, 1)]);
        let scalar_product = (function!(family, 1, 1) + function!(family, 1, 2))
            * (function!(family, 1, 3) + function!(family, 1, 4));
        let guarded = Symbol::IF.call_args([
            x.clone(),
            function!(family, 0, 1) * &temporal / x.clone(),
            Atom::Zero,
        ]);
        let roots = [
            (function!(family, 0, 1) + function!(family, 0, 2)) * &companion,
            scalar_product.clone(),
            guarded.clone(),
        ];
        let (prepared, joints) = EvaluatorStack::combine_numerator_families(
            &roots,
            &definitions,
            &ParamBuilder::new_empty(),
            &calls,
            &tag_counts,
            (joint, argument, shadow),
        )
        .unwrap();
        assert_eq!(joints.len(), 1);
        assert!(joints[0].rhs.expression().contains(&companion));
        assert_eq!(prepared[1], scalar_product);
        assert_eq!(prepared[2], guarded);
        assert!(!joints[0].rhs.expression().contains_symbol(Symbol::IF));
        assert!(!joints[0].rhs.expression().contains(x.pow(-1)));
    }

    #[test]
    fn shared_numerator_product_preserves_private_contractions_per_call() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::repeated_joint_family");
        let q = Atom::var(symbol!("evaluator_test::repeated_joint_q"));
        let x = Atom::var(symbol!("evaluator_test::repeated_joint_x"));
        let p = SPENSO_TAG.tensor_symbol("evaluator_test::repeated_joint_p");
        let r = SPENSO_TAG.tensor_symbol("evaluator_test::repeated_joint_r");
        let internal = parse_lit!(spenso::mink(4, 17));
        let external = parse_lit!(spenso::mink(4, 23));
        let other_internal = parse_lit!(spenso::mink(4, 19));
        let trace = function!(
            SPENSO_TAG.trace,
            parse_lit!(spenso::bis(4)),
            spenso::shadowing::sym([&internal, &other_internal].map(|slot| {
                function!(
                    idenso::dirac::AGS.gamma,
                    SPENSO_TAG.chain_in,
                    SPENSO_TAG.chain_out,
                    slot
                )
            }))
        );
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0, q.clone()),
                rhs: (&q + &x)
                    * function!(p, &internal)
                    * function!(r, other_internal)
                    * trace
                    * GS.energy_delta(external.as_view()),
                tags: vec![Atom::num(0)],
                args: vec![Indeterminate::try_from(q).unwrap()],
            })
            .unwrap(),
        );
        let root = function!(family, 0, 2 * &x + 3) * function!(family, 0, &x + 2);
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = std::iter::once(x)
            .chain((0..4).flat_map(|i| {
                [
                    function!(p, function!(AIND_SYMBOLS.cind, i)),
                    function!(r, function!(AIND_SYMBOLS.cind, i)),
                ]
            }))
            .collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[root],
            &builder,
            &[definition],
            &settings,
            symbol!("evaluator_test::repeated_joint_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        assert_eq!(prepared.reps.len(), 1);
        assert_eq!(prepared.reps[0].args.len(), 2);
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let values = std::iter::once([1.0, 1.0])
            .chain([1.0, 5.0, 2.0, 6.0, 3.0, 7.0, 4.0, 8.0].map(|value| [value, 0.0]))
            .flatten()
            .map(|v| Complex::new_re(F(v)))
            .collect::<Vec<_>>();
        let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&values);
        let [DualOrNot::Dual(actual)] = actual.as_slice() else {
            panic!("expected dual result")
        };
        // Tr(sym(gamma_mu, gamma_nu)) = 4 g_mu_nu and p.r = -60.
        // Each body owns its contraction, including slots inside sym.
        // Sharing those indices incorrectly replaces (p.r)^2 by p^2 r^2.
        assert_eq!(actual.values, vec![Complex::new_re(F(1382400.0)); 2]);
    }

    #[test]
    fn open_index_nontrivial_families_stay_unfused_and_deduplicate_components_and_bodies() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::open_unfused_family");
        let x = Atom::var(symbol!("evaluator_test::open_unfused_x"));
        let q = Atom::var(symbol!("evaluator_test::open_unfused_q"));
        let r = Atom::var(symbol!("evaluator_test::open_unfused_r"));
        let s = Atom::var(symbol!("evaluator_test::open_unfused_s"));
        let a = parse_lit!(spenso::coad(8, 1));
        let b = parse_lit!(spenso::coad(8, 2));
        let mu = parse_lit!(spenso::mink(4, 1));
        let nu = parse_lit!(spenso::mink(4, 2));
        let color = function!(spenso::network::library::symbolic::ETS.metric, &a, &b);
        let lorentz = function!(spenso::network::library::symbolic::ETS.metric, &mu, &nu);
        let pad = (1..=80).fold(Atom::Zero, |acc, k| acc + x.pow(k));
        assert!(pad.as_view().get_byte_size() >= OPEN_FAMILY_KEEP_SEPARATE_MIN_BYTES);
        let tensor_basis = &color * &lorentz;
        let definitions = [
            (&q, &tensor_basis * (&q + &x)),
            (&r, &tensor_basis * (&r + &pad)),
            (&s, &tensor_basis * (&s + &pad)),
        ]
        .into_iter()
        .enumerate()
        .map(|(index, (formal, rhs))| {
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, index, formal.clone()),
                    rhs,
                    tags: vec![Atom::num(index)],
                    args: vec![Indeterminate::try_from(formal.clone()).unwrap()],
                })
                .unwrap(),
            )
        })
        .collect::<Vec<_>>();
        let root = (function!(family, 0, 1) + function!(family, 0, 2)) * function!(family, 1, 3)
            + function!(family, 0, 1) * function!(family, 2, 5);
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[root],
            &builder,
            &definitions,
            &settings,
            symbol!("evaluator_test::open_unfused_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        // Distinct non-trivial open families stay unfused (no 2-arg joint body),
        // diagonal coad(8) and spatial mink(4) copies deduplicate to 2 entries per
        // unique family, and alpha-equivalent family 2 reuses family 1's entries.
        assert!(prepared.reps.iter().all(|entry| entry.args.len() <= 1));
        assert_eq!(prepared.reps.len(), 4);
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&[
            Complex::new_re(F(1.0)),
            Complex::new_re(F(1.0)),
        ]);
        let [DualOrNot::Dual(actual)] = actual.as_slice() else {
            panic!("expected dual result")
        };
        assert_eq!(
            actual.values,
            vec![Complex::new_re(F(18_720.0)), Complex::new_re(F(733_792.0)),]
        );
    }

    #[test]
    fn monomial_basis_decomposition_collapses_sign_domain_calls_and_preserves_values() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::monomial_basis_family");
        let x = Atom::var(symbol!("evaluator_test::monomial_basis_x"));
        let w = Atom::var(symbol!("evaluator_test::monomial_basis_w"));
        let sc = Atom::var(symbol!("evaluator_test::monomial_basis_sc"));
        let su = Atom::var(symbol!("evaluator_test::monomial_basis_su"));
        let st = Atom::var(symbol!("evaluator_test::monomial_basis_st"));
        let r = Atom::var(symbol!("evaluator_test::monomial_basis_r"));
        let su_gen = Atom::var(symbol!("evaluator_test::monomial_basis_su_gen"));
        let st_gen = Atom::var(symbol!("evaluator_test::monomial_basis_st_gen"));
        let sc_gen = Atom::var(symbol!("evaluator_test::monomial_basis_sc_gen"));

        let mu = parse_lit!(spenso::mink(4, 1));
        let nu = parse_lit!(spenso::mink(4, 2));
        let lorentz = function!(spenso::network::library::symbolic::ETS.metric, &mu, &nu);
        let pad = (1..=80).fold(Atom::Zero, |acc, k| acc + x.pow(k));
        assert!(pad.as_view().get_byte_size() >= OPEN_FAMILY_KEEP_SEPARATE_MIN_BYTES);

        // Family 0: polynomial in (sc, su, st) with higher powers su^2 and st^3.
        // On calls where sc=1, su in {-1,1}, st in {-1,0,1}:
        //   sc * (x + su^2 * x^2 + su * st^3 * (x + 2) + st^2 * 3)
        // reduces to only 3 monomials: {1, st^2, su*st}.
        let poly_body = &lorentz
            * &sc
            * (&x
                + su.pow(2) * x.pow(2)
                + &su * st.pow(3) * (&x + Atom::num(2))
                + st.pow(2) * Atom::num(3));
        // Family 1: distinct non-trivial open-index family (resnum analog).
        let resnum_body = &lorentz * (&r + &pad);
        // Family 2: alpha-equivalent to Family 0, but called on non-unit values
        // (su=2 -> su^2=4 != 1) to verify domain-tagged alpha deduplication.
        let poly_body_general = &lorentz
            * &sc_gen
            * (&x
                + su_gen.pow(2) * x.pow(2)
                + &su_gen * st_gen.pow(3) * (&x + Atom::num(2))
                + st_gen.pow(2) * Atom::num(3));

        let definitions = vec![
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 0, sc.clone(), su.clone(), st.clone()),
                    rhs: poly_body,
                    tags: vec![Atom::num(0)],
                    args: vec![
                        Indeterminate::try_from(sc).unwrap(),
                        Indeterminate::try_from(su).unwrap(),
                        Indeterminate::try_from(st).unwrap(),
                    ],
                })
                .unwrap(),
            ),
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 1, r.clone()),
                    rhs: resnum_body,
                    tags: vec![Atom::num(1)],
                    args: vec![Indeterminate::try_from(r).unwrap()],
                })
                .unwrap(),
            ),
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 2, sc_gen.clone(), su_gen.clone(), st_gen.clone()),
                    rhs: poly_body_general,
                    tags: vec![Atom::num(2)],
                    args: vec![
                        Indeterminate::try_from(sc_gen).unwrap(),
                        Indeterminate::try_from(su_gen).unwrap(),
                        Indeterminate::try_from(st_gen).unwrap(),
                    ],
                })
                .unwrap(),
            ),
        ];

        // 6 distinct sign tuples for family 0 (Const(1), UnitSign, TernarySign):
        let sign_tuples = [
            (1i64, -1i64, -1i64, 1i64),
            (1, -1, 0, 2),
            (1, -1, 1, 3),
            (1, 1, -1, 4),
            (1, 1, 0, 5),
            (1, 1, 1, 6),
        ];
        let sum0 = Atom::add_many(
            sign_tuples
                .iter()
                .map(|&(a, b, c, k)| (&w + Atom::num(k)) * function!(family, 0, a, b, c)),
        );
        // General-domain call on family 2 with su=2, st=2:
        let term2 = function!(family, 2, 1, 2, 2);
        let root = (sum0 + term2) * function!(family, 1, 3);

        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x.clone(), w.clone()].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[root],
            &builder,
            &definitions,
            &settings,
            symbol!("evaluator_test::monomial_basis_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();

        // Family 0 (6 calls -> 3 reduced monomials) must have been decomposed
        // into zero-argument slices (args.is_empty()), while family 1 (1 call)
        // and family 2 (1 call on non-unit domain) keep their exact semantics.
        let fam0_entries = prepared
            .reps
            .iter()
            .filter(|entry| entry.tags.first() == Some(&Atom::num(0)))
            .collect::<Vec<_>>();
        assert!(!fam0_entries.is_empty());
        assert!(
            fam0_entries.iter().all(|entry| entry.args.is_empty()),
            "expected zero-argument monomial slices for family 0"
        );

        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();

        // Evaluate at x = 1.0, w = 2.0:
        // metric(mu, nu) * metric(mu, nu) = 4 in 4D Minkowski.
        // pad(x=1) = 80, resnum(r=3, x=1) = 83.
        let xv = 1.0f64;
        let wv = 2.0f64;
        let eval_poly = |a: f64, b: f64, c: f64| {
            a * (xv + b * b * xv * xv + b * c * c * c * (xv + 2.0) + c * c * 3.0)
        };
        let mut expected_scalar = 0.0f64;
        for &(a, b, c, k) in &sign_tuples {
            expected_scalar += (wv + k as f64) * eval_poly(a as f64, b as f64, c as f64);
        }
        expected_scalar += eval_poly(1.0, 2.0, 2.0);
        let expected = 4.0 * 83.0 * expected_scalar;

        let actual = scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(
            &mut evaluator,
        )(&[Complex::new_re(F(xv)), Complex::new_re(F(wv))]));
        assert!(
            (actual.re.0 - expected).abs() <= 1e-10 * expected.abs(),
            "expected {expected}, got {:?}",
            actual
        );
        assert!(actual.im.0.abs() <= 1e-12);
    }

    #[test]
    fn color_factoring_and_factored_disjoint_sums_collapse_color_and_preserve_values() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::color_disjoint_family");
        let x = Atom::var(symbol!("evaluator_test::color_disjoint_x"));
        let s1 = Atom::var(symbol!("evaluator_test::color_disjoint_s1"));
        let s2 = Atom::var(symbol!("evaluator_test::color_disjoint_s2"));
        let r = Atom::var(symbol!("evaluator_test::color_disjoint_r"));

        // Two disjoint open-index families with fundamental color + Minkowski ports,
        // closed by a 4-color / 4-Minkowski cograph `resnum`:
        //   F1(s1) = g(cof(3,1), dind(cof(3,2))) * g(mink(4,1), mink(4,2)) * (s1 + pad)
        //   F2(s2) = g(cof(3,3), dind(cof(3,4))) * g(mink(4,3), mink(4,4)) * (s2 + pad)
        //   resnum(r) = g(cof(3,2), dind(cof(3,3))) * g(cof(3,4), dind(cof(3,1)))
        //             * g(mink(4,1), mink(4,2)) * g(mink(4,3), mink(4,4)) * (r + x)
        let c1 = parse_lit!(spenso::cof(3, 1));
        let c1_d = parse_lit!(spenso::dind(spenso::cof(3, 1)));
        let c2 = parse_lit!(spenso::cof(3, 2));
        let c2_d = parse_lit!(spenso::dind(spenso::cof(3, 2)));
        let c3 = parse_lit!(spenso::cof(3, 3));
        let c3_d = parse_lit!(spenso::dind(spenso::cof(3, 3)));
        let c4 = parse_lit!(spenso::cof(3, 4));
        let c4_d = parse_lit!(spenso::dind(spenso::cof(3, 4)));
        let m1 = parse_lit!(spenso::mink(4, 1));
        let m2 = parse_lit!(spenso::mink(4, 2));
        let m3 = parse_lit!(spenso::mink(4, 3));
        let m4 = parse_lit!(spenso::mink(4, 4));
        let metric = spenso::network::library::symbolic::ETS.metric;

        let color1 = function!(metric, &c1, &c2_d);
        let color2 = function!(metric, &c3, &c4_d);
        let color_res = function!(metric, &c2, &c3_d) * function!(metric, &c4, &c1_d);
        let lorentz1 = function!(metric, &m1, &m2);
        let lorentz2 = function!(metric, &m3, &m4);
        let pad = (1..=80).fold(Atom::Zero, |acc, k| acc + x.pow(k));
        assert!(pad.as_view().get_byte_size() >= OPEN_FAMILY_KEEP_SEPARATE_MIN_BYTES);

        let definitions = vec![
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 0, s1.clone()),
                    rhs: &color1 * &lorentz1 * (&s1 + &pad),
                    tags: vec![Atom::num(0)],
                    args: vec![Indeterminate::try_from(s1).unwrap()],
                })
                .unwrap(),
            ),
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 1, s2.clone()),
                    rhs: &color2 * &lorentz2 * (&s2 + &pad),
                    tags: vec![Atom::num(1)],
                    args: vec![Indeterminate::try_from(s2).unwrap()],
                })
                .unwrap(),
            ),
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 2, r.clone()),
                    rhs: &color_res * &lorentz1 * &lorentz2 * (&r + &x),
                    tags: vec![Atom::num(2)],
                    args: vec![Indeterminate::try_from(r).unwrap()],
                })
                .unwrap(),
            ),
        ];

        // Factored disjoint product of two additive sums multiplied by `resnum`.
        let sum1 = Atom::num(2) * function!(family, 0, 1) + Atom::num(3) * function!(family, 0, -1);
        let sum2 = Atom::num(5) * function!(family, 1, 1) + Atom::num(7) * function!(family, 1, -1);
        let root = sum1 * sum2 * function!(family, 2, 4);

        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[root],
            &builder,
            &definitions,
            &settings,
            symbol!("evaluator_test::color_disjoint_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();

        // Families stay unfused (at most 1 formal argument each) and color ports
        // collapse symbolically before Spenso (no 4-slot color/Lorentz product).
        assert!(prepared.reps.iter().all(|entry| entry.args.len() <= 1));
        assert!(!prepared.reps.is_empty());

        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();

        // At x = 1.0: pad = 80.
        // Color loop: tr(I_3) = 3.
        // Lorentz loops: (g_{m1 m2} g^{m1 m2}) * (g_{m3 m4} g^{m3 m4}) = 4 * 4 = 16.
        // sum1 = 2*(81) + 3*(79) = 399; sum2 = 5*(81) + 7*(79) = 958; resnum = 4 + 1 = 5.
        let expected = 3.0 * 16.0 * 399.0 * 958.0 * 5.0;
        let actual = scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(
            &mut evaluator,
        )(&[Complex::new_re(F(1.0))]));
        assert!(
            (actual.re.0 - expected).abs() <= 1e-10 * expected.abs(),
            "expected {expected}, got {:?}",
            actual
        );
        assert!(actual.im.0.abs() <= 1e-12);
    }

    #[test]
    fn shared_numerator_products_keep_alias_captured_formals_bound() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::joint_captured_family");
        let alias = function!(symbol!("evaluator_test::joint_captured_alias"), 0);
        let q = Atom::var(symbol!("evaluator_test::joint_captured_q"));
        let x = Atom::var(symbol!("evaluator_test::joint_captured_x"));
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x.clone()].into_iter().collect();
        builder.pairs.update_ranges();
        builder
            .fn_map
            .add_aliases([(alias.clone(), &q * &x)])
            .unwrap();
        builder.reps.push(FnMapEntry {
            inlining: InliningPolicy::Always,
            is_alias: false,
            lhs: alias.clone(),
            rhs: &q * x,
            tags: vec![Atom::num(0)],
            args: vec![],
        });
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0, q.clone()),
                rhs: alias,
                tags: vec![Atom::num(0)],
                args: vec![Indeterminate::try_from(q.clone()).unwrap()],
            })
            .unwrap(),
        );
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[function!(family, 0, 3) * function!(family, 0, 5)],
            &builder,
            &[definition],
            &settings,
            symbol!("evaluator_test::joint_captured_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        assert_eq!(
            prepared.reps.last().unwrap().args,
            vec![Indeterminate::try_from(q).unwrap()]
        );
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&[
            Complex::new_re(F(2.0)),
            Complex::new_re(F(1.0)),
        ]);
        let [DualOrNot::Dual(actual)] = actual.as_slice() else {
            panic!("expected dual result")
        };
        assert_eq!(actual.values, vec![Complex::new_re(F(60.0)); 2]);
    }

    #[test]
    fn scalar_products_of_independent_sums_keep_linear_instruction_growth() {
        test_initialise().unwrap();
        for terms in [2, 4, 8] {
            let parameters = (0..3 * terms)
                .map(|i| Atom::var(symbol!(format!("evaluator_test::independent_sum_{i}"))))
                .collect::<Vec<_>>();
            let sums = parameters
                .chunks(terms)
                .map(|chunk| Atom::add_many(chunk.iter().cloned()))
                .collect::<Vec<_>>();
            let product = Atom::mul_many(sums.iter().cloned());
            assert!(matches!(product.as_view(), AtomView::Mul(mul) if mul.get_nargs() == 3));
            for alias_kind in 0..3 {
                let mut source = AliasedAtom::from(product.clone());
                let mut function_map = FunctionMap::default();
                if alias_kind != 0 {
                    let aliases = (0..3)
                        .map(|i| function!(symbol!("evaluator_test::independent_sum_alias"), i))
                        .collect::<Vec<_>>();
                    source = Atom::mul_many(aliases.iter().cloned()).into();
                    for (alias, sum) in aliases.into_iter().zip(&sums) {
                        if alias_kind == 1 {
                            source.register_alias(alias, sum.clone());
                        } else {
                            function_map.add_aliases([(alias, sum.clone())]).unwrap();
                        }
                    }
                }
                for direct_translation in [false, true] {
                    for horner_iterations in [0, 1] {
                        let settings = EvaluatorSettings {
                            direct_translation,
                            horner_iterations,
                            ..Default::default()
                        };
                        let mut evaluator = GenericEvaluator::new_from_raw_params(
                            [source.clone()],
                            &parameters,
                            &function_map,
                            vec![],
                            settings.optimization_settings(),
                            None,
                            &settings,
                        )
                        .unwrap();
                        let operations = evaluator.f64_eager.count_operations();
                        assert_eq!(operations.additions, 3 * (terms - 1));
                        assert_eq!(operations.multiplications, 2);
                        let values = vec![Complex::new_re(F(1.0)); parameters.len()];
                        assert_eq!(
                            <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(
                                &values
                            ),
                            Complex::new_re(F((terms * terms * terms) as f64))
                        );
                    }
                }
            }
        }
    }

    #[test]
    #[ignore = "bounded manual preparation comparison; run explicitly with --ignored --nocapture"]
    fn shared_numerator_preparation_comparison() {
        use spenso::network::library::symbolic::ETS;

        test_initialise().unwrap();
        let x = Atom::var(symbol!("evaluator_test::preparation_comparison_x"));
        let q1 = Atom::var(symbol!("evaluator_test::preparation_comparison_q1"));
        let q2 = Atom::var(symbol!("evaluator_test::preparation_comparison_q2"));
        let family = symbol!("evaluator_test::preparation_comparison_family");
        let weight_alias = function!(symbol!("evaluator_test::preparation_comparison_weight"), 0);
        let weight = Atom::add_many((1..17).map(|i| (&x + i).pow(2)));
        assert!(weight.as_view().get_byte_size() < NETWORK_SCALAR_ALIAS_MIN_BYTES);
        let first_index = parse_lit!(spenso::mink(4, 1));
        let second_index = parse_lit!(spenso::mink(4, 2));
        let metric = function!(ETS.metric, first_index.clone(), second_index.clone());
        let temporal =
            GS.energy_delta(first_index.as_view()) * GS.energy_delta(second_index.as_view());
        let first: Atom = &weight * ((&q1 + &x) * &metric + &q1 * &x * &temporal);
        let second: Atom = &weight * ((&q2 * &x + 1) * &metric + (&q2 + 2 * &x) * &temporal);
        // Both coefficient arguments depend on the same joint (a,b) row. Their
        // residue sums therefore cannot be separated into independent factors.
        let rows = [-1i64, 1]
            .into_iter()
            .flat_map(|a| {
                [-1i64, 0, 1]
                    .into_iter()
                    .map(move |b| (a + 2 * b, 2 * a - b))
            })
            .collect::<Vec<_>>();
        let orientations = TiVec::<OrientationID, _>::from_iter(
            rows.iter()
                .map(|_| EdgeVec::from_iter([Orientation::Default])),
        );
        let production_ids = (0..rows.len())
            .map(|i| OrientationID(10 + 3 * i))
            .collect::<Vec<_>>();
        let mut base_builder = ParamBuilder::new_empty();
        base_builder.pairs.residue_map_id = ParamValuePairs::default_from_symbol(GS.residue_map_id);
        base_builder.pairs.orientations = [GS.sign(EdgeIndex(0))].into_iter().collect();
        base_builder.pairs.additional_params = [x.clone()].into_iter().collect();
        let parameter_count = base_builder.pairs.update_ranges();
        base_builder.values = vec![vec![Complex::new_re(F(0.0)); parameter_count]];
        let weight0 = (1..17).map(|i| i * i).sum::<i64>();
        let weight_derivative0 = (1..17).map(|i| 2 * i).sum::<i64>();
        let expected_sum = rows
            .iter()
            .enumerate()
            .map(|(i, (a, b))| (weight0 * weight0 * a * (4 + b)) as f64 / (10 + i) as f64)
            .sum::<f64>();
        let settings = EvaluatorSettings {
            iterative_orientation_optimization: true,
            summed_function_map: true,
            summed: true,
            store_atom: true,
            do_fn_map_replacements: false,
            ..Default::default()
        };
        // Round zero is warm-up only. Rotate the order of the four variants, and
        // report every raw round without asserting a wall-time threshold.
        // The formal-support variant reports its split decision for these rows.
        for round in 0..4 {
            for offset in 0..4 {
                let variant = (round + offset) % 4;
                let variant_name = [
                    "combined_closed_tensor",
                    "separate_open_tensors",
                    "combined_manual_scalar_alias",
                    "combined_formal_support_split",
                ][variant];
                let settings = EvaluatorSettings {
                    numerator_family_split: if variant == 3 {
                        NumeratorFamilySplit::FormalSupport
                    } else {
                        NumeratorFamilySplit::InterfaceSize
                    },
                    ..settings
                };
                let mut builder = base_builder.clone();
                let mut definitions = if variant == 1 {
                    vec![
                        Arc::new(
                            NumeratorDefinition::try_from(FnMapEntry {
                                inlining: InliningPolicy::Always,
                                is_alias: false,
                                lhs: function!(family, 1, q1.clone()),
                                rhs: first.clone(),
                                tags: vec![Atom::num(1)],
                                args: vec![Indeterminate::try_from(q1.clone()).unwrap()],
                            })
                            .unwrap(),
                        ),
                        Arc::new(
                            NumeratorDefinition::try_from(FnMapEntry {
                                inlining: InliningPolicy::Always,
                                is_alias: false,
                                lhs: function!(family, 2, q2.clone()),
                                rhs: second.clone(),
                                tags: vec![Atom::num(2)],
                                args: vec![Indeterminate::try_from(q2.clone()).unwrap()],
                            })
                            .unwrap(),
                        ),
                    ]
                } else {
                    vec![Arc::new(
                        NumeratorDefinition::try_from(FnMapEntry {
                            inlining: InliningPolicy::Always,
                            is_alias: false,
                            lhs: function!(family, 0, q1.clone(), q2.clone()),
                            rhs: &first * &second,
                            tags: vec![Atom::num(0)],
                            args: [q1.clone(), q2.clone()]
                                .into_iter()
                                .map(|arg| Indeterminate::try_from(arg).unwrap())
                                .collect(),
                        })
                        .unwrap(),
                    )]
                };
                if variant == 2 {
                    builder
                        .fn_map
                        .add_aliases([(weight_alias.clone(), weight.clone())])
                        .unwrap();
                    builder.reps.push(FnMapEntry {
                        inlining: InliningPolicy::Always,
                        is_alias: false,
                        lhs: weight_alias.clone(),
                        rhs: weight.clone(),
                        tags: vec![Atom::num(0)],
                        args: vec![],
                    });
                    let entry = Arc::make_mut(&mut definitions[0]);
                    entry.rhs = entry
                        .rhs
                        .with_checked_expression(
                            entry
                                .rhs
                                .expression()
                                .replace(weight.to_pattern())
                                .with(weight_alias.clone()),
                        )
                        .unwrap();
                }
                let root = Atom::add_many(rows.iter().zip(&production_ids).enumerate().map(
                    |(i, ((a, b), id))| {
                        let numerator = if variant == 1 {
                            function!(family, 1, *a) * function!(family, 2, *b)
                        } else {
                            function!(family, 0, *a, *b)
                        };
                        id.atom() * numerator / (&x + (10 + i))
                    },
                ));
                let input_bytes = root.as_view().get_byte_size();
                let definition_bytes = definitions
                    .iter()
                    .map(|entry| entry.rhs.expression().as_view().get_byte_size())
                    .sum::<usize>()
                    + builder
                        .reps
                        .iter()
                        .map(|entry| entry.rhs.as_view().get_byte_size())
                        .sum::<usize>();
                let (mut stack, timings) = EvaluatorStack::new_with_timings(
                    std::slice::from_ref(&root),
                    &builder,
                    &definitions,
                    &orientations.raw,
                    &production_ids,
                    None,
                    &settings,
                )
                .unwrap();
                let make_input = || InputParams {
                    values: SliceMut::Owned(vec![Complex::new_re(F(0.0)); parameter_count]),
                    residue_map_id_start: builder.pairs.residue_map_id.value_range.start,
                    orientations_start: builder.pairs.orientations.value_range.start,
                    multiplicative_offset: 1,
                };
                let mut metadata = EvaluationMetaData::new_empty();
                let filter = SubSet::full(orientations.len());
                let all = SingleOrAllOrientations::All {
                    all: &orientations,
                    filter: &filter,
                };
                for method in [
                    EvaluatorMethod::SingleParametric,
                    EvaluatorMethod::Iterative,
                    EvaluatorMethod::SummedFunctionMap,
                    EvaluatorMethod::Summed,
                ] {
                    let mut runtime = RuntimeSettings::default();
                    runtime.general.evaluator_method = method;
                    let actual = scalar_value(
                        stack
                            .evaluate(make_input(), all, &runtime, &mut metadata)
                            .unwrap(),
                    );
                    assert!(
                        (actual.re.0 - expected_sum).abs() <= 1e-11 * expected_sum.abs().max(1.0)
                    );
                }
                // Exact rational values for every selected row, independently of
                // source specialization and floating point operation order.
                // This real fixture maps exactly to Q; nonreal coefficients are
                // rejected before evaluating its selector branches in that ring.
                let mut exact_evaluator = stack
                    .single_parametric
                    .rational
                    .as_ref()
                    .unwrap()
                    .clone()
                    .map_to_ring(&Q)
                    .unwrap();
                for (i, ((a, b), id)) in rows.iter().zip(&production_ids).enumerate() {
                    let mut values = vec![
                        SymComplex::new(Rational::from(0), Rational::from(0));
                        parameter_count
                    ];
                    values[builder.pairs.residue_map_id.value_range.start].re =
                        Rational::from(id.0 as i64);
                    values[builder.pairs.orientations.value_range.start].re = Rational::from(1);
                    let mut result = [SymComplex::new(Rational::from(0), Rational::from(0))];
                    result[0].re = exact_evaluator.evaluate_single_in_ring(
                        &values
                            .iter()
                            .map(|value| value.re.clone())
                            .collect::<Vec<_>>(),
                        &Q,
                    );
                    assert_eq!(
                        result[0],
                        SymComplex::new(
                            Rational::new(weight0 * weight0 * a * (4 + b), (10 + i) as i64),
                            Rational::from(0),
                        )
                    );
                }
                let mut values = vec![Complex::new_re(F(0.0)); parameter_count];
                values[builder.pairs.residue_map_id.value_range.start] =
                    Complex::new_re(F(production_ids[0].0 as f64));
                values[builder.pairs.orientations.value_range.start] = Complex::new_re(F(1.0));
                for _ in 0..16 {
                    std::hint::black_box(<f64 as GenericEvaluatorFloat>::get_evaluator_single(
                        &mut stack.single_parametric,
                    )(&values));
                }
                let runtime_started = std::time::Instant::now();
                for _ in 0..512 {
                    std::hint::black_box(<f64 as GenericEvaluatorFloat>::get_evaluator_single(
                        &mut stack.single_parametric,
                    )(&values));
                }
                let eager_ns_per_call = runtime_started.elapsed().as_nanos() as f64 / 512.0;
                for (mode, evaluator) in [
                    ("single_parametric", &stack.single_parametric),
                    ("iterative", &stack.iterative.as_ref().unwrap().0),
                    (
                        "summed_function_map",
                        stack.summed_function_map.as_ref().unwrap(),
                    ),
                    ("summed", stack.summed.as_ref().unwrap()),
                ] {
                    let operations = evaluator.f64_eager.count_operations();
                    let program = evaluator.f64_eager.export_instructions();
                    crate::debug_tags!(#generation, #profile, #summary;
                        stage = "shared_numerator_preparation_mode_structure", variant = variant_name,
                        round, warmup = round == 0, mode,
                        stored_root_bytes = evaluator.exprs.as_ref().unwrap().iter()
                            .map(|atom| atom.as_view().get_byte_size()).sum::<usize>(),
                        retained_definitions = evaluator.fn_map_entries.len(),
                        retained_argument_slots = evaluator.fn_map_entries.iter()
                            .map(|entry| entry.args.len()).sum::<usize>(),
                        zero_argument_definitions = evaluator.fn_map_entries.iter()
                            .filter(|entry| entry.args.is_empty()).count(),
                        instructions = program.instructions.len(), temporaries = program.temporary_count,
                        additions = operations.additions, multiplications = operations.multiplications,
                        "Shared numerator preparation mode structure"
                    );
                }
                let operations = stack.single_parametric.f64_eager.count_operations();
                let instructions = stack.single_parametric.f64_eager.export_instructions();
                crate::debug_tags!(#generation, #profile, #summary;
                    stage = "shared_numerator_preparation_comparison", variant = variant_name, round,
                    warmup = round == 0, input_bytes, definition_bytes, family_count = definitions.len(),
                    retained_definitions = stack.single_parametric.fn_map_entries.len(),
                    preprocessing_ms = timings.spenso_time.as_secs_f64() * 1000.0,
                    symbolica_ms = timings.symbolica_time.as_secs_f64() * 1000.0,
                    instructions = instructions.instructions.len(), temporaries = instructions.temporary_count,
                    additions = operations.additions, multiplications = operations.multiplications,
                    eager_ns_per_call, "Shared numerator preparation comparison"
                );
                if round == 3 {
                    // Archive the complete stack so all four modes retain the same
                    // small component calls and the same common definitions.
                    let encoded =
                        bincode::encode_to_vec(&stack, bincode::config::standard()).unwrap();
                    let mut state = Vec::new();
                    State::export(&mut state).unwrap();
                    let state_map = State::import(&mut Cursor::new(state), None).unwrap();
                    let model = Model::empty("test");
                    let (mut decoded, _): (EvaluatorStack, _) =
                        bincode::decode_from_slice_with_context(
                            &encoded,
                            bincode::config::standard(),
                            GammaLoopContextContainer {
                                state_map: &state_map,
                                model: &Arc::new(model.clone()),
                            },
                        )
                        .unwrap();
                    for method in [
                        EvaluatorMethod::SingleParametric,
                        EvaluatorMethod::Iterative,
                        EvaluatorMethod::SummedFunctionMap,
                        EvaluatorMethod::Summed,
                    ] {
                        let mut runtime = RuntimeSettings::default();
                        runtime.general.evaluator_method = method;
                        let actual = scalar_value(
                            decoded
                                .evaluate(make_input(), all, &runtime, &mut metadata)
                                .unwrap(),
                        );
                        assert!(
                            (actual.re.0 - expected_sum).abs()
                                <= 1e-11 * expected_sum.abs().max(1.0)
                        );
                    }
                    let expected = <f64 as GenericEvaluatorFloat>::get_evaluator_single(
                        &mut stack.single_parametric,
                    )(&values);
                    let compile_started = std::time::Instant::now();
                    stack
                        .single_parametric
                        .activate_symjit(&CompilationOptionsSnapshot {
                            optimization_level: CompilationOptimizationLevel::O0,
                            ..Default::default()
                        })
                        .unwrap();
                    let compile_ms = compile_started.elapsed().as_secs_f64() * 1000.0;
                    assert_eq!(
                        stack.single_parametric.active_f64_backend(),
                        ActiveF64Backend::Symjit
                    );
                    let actual = <f64 as GenericEvaluatorFloat>::get_evaluator_single(
                        &mut stack.single_parametric,
                    )(&values);
                    assert!(
                        (actual.re.0 - expected.re.0).abs() <= 1e-11 * expected.re.0.abs().max(1.0)
                    );
                    for _ in 0..16 {
                        std::hint::black_box(<f64 as GenericEvaluatorFloat>::get_evaluator_single(
                            &mut stack.single_parametric,
                        )(&values));
                    }
                    let compiled_started = std::time::Instant::now();
                    for _ in 0..512 {
                        std::hint::black_box(<f64 as GenericEvaluatorFloat>::get_evaluator_single(
                            &mut stack.single_parametric,
                        )(&values));
                    }
                    crate::debug_tags!(#generation, #profile, #summary;
                        stage = "shared_numerator_preparation_compiled_comparison", variant = variant_name,
                        compile_ms, compiled_ns_per_call = compiled_started.elapsed().as_nanos() as f64 / 512.0,
                        "Shared numerator compiled sanity and runtime"
                    );
                    let dual_settings = EvaluatorSettings {
                        iterative_orientation_optimization: false,
                        summed_function_map: false,
                        summed: false,
                        ..settings
                    };
                    let (mut dual, _) = EvaluatorStack::new_with_timings(
                        &[root],
                        &builder,
                        &definitions,
                        &orientations.raw,
                        &production_ids,
                        Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
                        &dual_settings,
                    )
                    .unwrap();
                    for (i, ((a, b), id)) in rows.iter().zip(&production_ids).enumerate() {
                        let mut values = vec![Complex::new_re(F(0.0)); parameter_count * 2];
                        values[2 * builder.pairs.residue_map_id.value_range.start] =
                            Complex::new_re(F(id.0 as f64));
                        values[2 * builder.pairs.orientations.value_range.start] =
                            Complex::new_re(F(1.0));
                        values[2 * builder.pairs.additional_params.value_range.start + 1] =
                            Complex::new_re(F(1.0));
                        let result = <f64 as GenericEvaluatorFloat>::get_evaluator(
                            &mut dual.single_parametric,
                        )(&values);
                        let [DualOrNot::Dual(actual)] = result.as_slice() else {
                            panic!("expected dual result")
                        };
                        let k = a * (4 + b);
                        let k_derivative = 4 + b + 3 * a + 5 * a * b;
                        let d = (10 + i) as f64;
                        let expected = (2 * weight0 * weight_derivative0 * k) as f64 / d
                            + (weight0 * weight0) as f64
                                * (k_derivative as f64 / d - k as f64 / (d * d));
                        assert!(
                            (actual.values[1].re.0 - expected).abs()
                                <= 1e-11 * expected.abs().max(1.0)
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn shared_numerator_family_preserves_free_kinematic_derivatives_and_alias_arguments() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("evaluator_test::numerator_family_x"));
        let q = function!(symbol!("evaluator_test::numerator_coefficient"), 2, 0);
        let family = symbol!("evaluator_test::numerator_family");
        let weight = Atom::add_many((1..512).map(|i| (&x + i).pow(2)));
        assert!(weight.as_view().get_byte_size() >= NETWORK_SCALAR_ALIAS_MIN_BYTES);
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 7, q.clone()),
                rhs: &q * &weight + q.pow(2) * &x,
                tags: vec![Atom::num(7)],
                args: vec![Indeterminate::try_from(q).unwrap()],
            })
            .unwrap(),
        );
        let atom = function!(family, 7, 3) + 2 * function!(family, 7, -1);
        let expected_body: Atom = weight + 11 * &x;
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x.clone()].into_iter().collect();
        builder.pairs.update_ranges();
        let dual_shape = Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1));
        for do_fn_map_replacements in [false, true] {
            let settings = EvaluatorSettings {
                store_atom: true,
                do_fn_map_replacements,
                ..Default::default()
            };
            let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
                std::slice::from_ref(&atom),
                &builder,
                std::slice::from_ref(&definition),
                &settings,
                symbol!("evaluator_test::numerator_family_scalar"),
                InliningPolicy::Always,
            )
            .unwrap();
            assert!(prepared.reps.iter().any(|entry| {
                entry.rhs.as_view().get_byte_size() >= NETWORK_SCALAR_ALIAS_MIN_BYTES
                    && entry.args == definition.args
            }));
            let mut evaluator = GenericEvaluator::new_from_builder(
                atoms,
                &prepared,
                dual_shape.clone(),
                settings.optimization_settings(),
                &settings,
            )
            .unwrap();
            let mut expected = GenericEvaluator::new_from_raw_params(
                [expected_body.clone()],
                std::slice::from_ref(&x),
                &FunctionMap::default(),
                vec![],
                settings.optimization_settings(),
                dual_shape.clone().map(|shape| (shape, Vec::new())),
                &settings,
            )
            .unwrap();
            let values = [Complex::new_re(F(0.0)), Complex::new_re(F(1.0))];
            let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&values);
            let expected = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut expected)(&values);
            let [DualOrNot::Dual(actual)] = actual.as_slice() else {
                panic!("expected dual result")
            };
            let [DualOrNot::Dual(expected)] = expected.as_slice() else {
                panic!("expected dual result")
            };
            assert_eq!(actual.values, expected.values);
            assert_eq!(
                actual.values[1],
                Complex::new_re(F((1..512).map(|i| 2 * i).sum::<i32>() as f64 + 11.0))
            );
        }
    }

    #[test]
    fn two_shared_color_families_preserve_exact_fundamental_casimir() {
        use idenso::{color::CS, representations::ColorFundamental};

        test_initialise().unwrap();
        let family = symbol!("evaluator_test::color_numerator_family");
        let q = Atom::var(symbol!("evaluator_test::color_numerator_q"));
        let left = SPENSO_TAG.tensor_symbol("evaluator_test::color_numerator_left");
        let right = SPENSO_TAG.tensor_symbol("evaluator_test::color_numerator_right");
        let fundamental = ColorFundamental {}.new_rep(3);
        let first = CS.t_pattern(3, 8, 0, 1, 2);
        let second = CS.t_pattern(3, 8, 0, 2, 3);
        let definitions = [first.clone(), second.clone()]
            .into_iter()
            .enumerate()
            .map(|(i, tensor)| {
                Arc::new(
                    NumeratorDefinition::try_from(FnMapEntry {
                        inlining: InliningPolicy::Always,
                        is_alias: false,
                        lhs: function!(family, i, q.clone()),
                        rhs: &q * tensor,
                        tags: vec![Atom::num(i)],
                        args: vec![Indeterminate::try_from(q.clone()).unwrap()],
                    })
                    .unwrap(),
                )
            })
            .collect::<Vec<_>>();
        let outer = function!(
            left,
            fundamental
                .dual()
                .slot::<Aind, _>(Aind::Normal(1))
                .to_atom()
        ) * function!(
            right,
            fundamental.slot::<Aind, _>(Aind::Normal(3)).to_atom()
        );
        let shared = function!(family, 0, Atom::num(3) / Atom::num(2))
            * function!(family, 1, Atom::num(2) / Atom::num(3))
            * &outer;
        let unshared = first * second * outer;
        for do_algebra in [false, true] {
            let settings = EvaluatorSettings {
                do_algebra,
                ..Default::default()
            };
            let (roots, builder) = EvaluatorStack::preprocess_numerator_families(
                std::slice::from_ref(&shared),
                &ParamBuilder::new_empty(),
                &definitions,
                &settings,
                symbol!("evaluator_test::shared_color_scalar"),
                InliningPolicy::Never,
            )
            .unwrap();
            let direct = EvaluatorStack::preprocess_atom(
                &unshared,
                0,
                &settings,
                symbol!("evaluator_test::direct_color_scalar"),
                None,
            )
            .unwrap()
            .into_inner();
            let replacements = builder
                .reps
                .iter()
                .map(|entry| entry.replacement())
                .collect::<Vec<_>>();
            let mut resolved = roots[0].clone().into_inner();
            // Resolve only this finite SU(3) tensor-component fixture. The bound
            // covers its flat definitions and retained aliases without expanding
            // any momentum numerator or introducing an unbounded rewrite loop.
            for _ in 0..=builder.reps.len() {
                let next = resolved.replace_multiple(&replacements);
                if next == resolved {
                    break;
                }
                resolved = next;
            }
            assert!(builder.reps.iter().all(|entry| {
                !resolved.contains_symbol(entry.lhs.as_fun_view().unwrap().get_symbol())
            }));
            // Every diagonal and off-diagonal matrix element is checked exactly:
            // sum_a T^a T^a = (4/3) identity in the fundamental representation.
            for i in 0..3 {
                for j in 0..3 {
                    let values = (0..3)
                        .flat_map(|k| {
                            [
                                Replacement::new(
                                    function!(
                                        left,
                                        function!(
                                            AIND_SYMBOLS.cind,
                                            Atom::from(DualConciousIndex::Down(k))
                                        )
                                    )
                                    .to_pattern(),
                                    Atom::num(usize::from(k == i)),
                                ),
                                Replacement::new(
                                    function!(right, function!(AIND_SYMBOLS.cind, k)).to_pattern(),
                                    Atom::num(usize::from(k == j)),
                                ),
                            ]
                        })
                        .collect::<Vec<_>>();
                    let expected = if i == j {
                        Atom::num(4) / Atom::num(3)
                    } else {
                        Atom::Zero
                    };
                    assert_eq!(resolved.replace_multiple(&values), expected);
                    assert_eq!(direct.replace_multiple(&values), expected);
                }
            }
        }
    }

    #[test]
    fn shared_numerator_family_preserves_dual_component_indices() {
        use spenso::structure::representation::Lorentz;

        test_initialise().unwrap();
        let q = Atom::var(symbol!("evaluator_test::dual_numerator_q"));
        let family = symbol!("evaluator_test::dual_numerator_family");
        let lower = SPENSO_TAG.tensor_symbol("evaluator_test::dual_numerator_lower");
        let upper = SPENSO_TAG.tensor_symbol("evaluator_test::dual_numerator_upper");
        let representation = Lorentz {}.new_rep(4);
        let lower_slot = representation
            .dual()
            .slot::<Aind, _>(Aind::Normal(1))
            .to_atom();
        let upper_slot = representation.slot::<Aind, _>(Aind::Normal(1)).to_atom();
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 5, q.clone()),
                rhs: &q * function!(lower, lower_slot),
                tags: vec![Atom::num(5)],
                args: vec![Indeterminate::try_from(q).unwrap()],
            })
            .unwrap(),
        );
        let atom = function!(family, 5, 3) * function!(upper, upper_slot);
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = (0..4)
            .flat_map(|i| {
                [
                    function!(
                        lower,
                        function!(AIND_SYMBOLS.cind, Atom::from(DualConciousIndex::Down(i)))
                    ),
                    function!(upper, function!(AIND_SYMBOLS.cind, i)),
                ]
            })
            .collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[atom],
            &builder,
            &[definition],
            &settings,
            symbol!("evaluator_test::dual_numerator_scalar"),
            InliningPolicy::Never,
        )
        .unwrap();
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let values =
            [1.0, 5.0, 2.0, 6.0, 3.0, 7.0, 4.0, 8.0].map(|value| Complex::new_re(F(value)));
        assert_eq!(
            <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&values),
            Complex::new_re(F(210.0)),
        );
    }

    #[test]
    fn shared_sparse_numerator_family_preserves_open_indices_and_residue_map_modes() {
        test_initialise().unwrap();
        let q = Atom::var(symbol!("evaluator_test::sparse_numerator_q"));
        let family = symbol!("evaluator_test::sparse_numerator_family");
        let vector = SPENSO_TAG.tensor_symbol("evaluator_test::sparse_numerator_vector");
        let index = parse_lit!(spenso::mink(4, 1));
        let temporal = GS.energy_delta(index.as_view());
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 3, q.clone()),
                rhs: (&q + 1) * temporal,
                tags: vec![Atom::num(3)],
                args: vec![Indeterminate::try_from(q).unwrap()],
            })
            .unwrap(),
        );
        let orientations = TiVec::<OrientationID, _>::from_iter([
            EdgeVec::from_iter([Orientation::Default]),
            EdgeVec::from_iter([Orientation::Default]),
        ]);
        let production_ids = [OrientationID(7), OrientationID(11)];
        let atom = (production_ids[0].atom() * function!(family, 3, 2)
            + production_ids[1].atom() * function!(family, 3, 5))
            * function!(vector, index);
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.residue_map_id = ParamValuePairs::default_from_symbol(GS.residue_map_id);
        builder.pairs.orientations = [GS.sign(EdgeIndex(0))].into_iter().collect();
        builder.pairs.additional_params = (0..4)
            .map(|i| function!(vector, function!(AIND_SYMBOLS.cind, i)))
            .collect();
        let parameter_count = builder.pairs.update_ranges();
        builder.values = vec![vec![Complex::new_re(F(0.0)); parameter_count]];
        for do_fn_map_replacements in [false, true] {
            for store_atom in [false, true] {
                let settings = EvaluatorSettings {
                    iterative_orientation_optimization: true,
                    summed_function_map: true,
                    summed: true,
                    store_atom,
                    do_fn_map_replacements,
                    ..Default::default()
                };
                let (mut stack, _) = EvaluatorStack::new_with_timings(
                    std::slice::from_ref(&atom),
                    &builder,
                    std::slice::from_ref(&definition),
                    &orientations.raw,
                    &production_ids,
                    None,
                    &settings,
                )
                .unwrap();
                let make_input = || {
                    let mut values = vec![Complex::new_re(F(0.0)); parameter_count];
                    for (i, value) in [7.0, 11.0, 13.0, 17.0].into_iter().enumerate() {
                        values[builder.pairs.additional_params.value_range.start + i] =
                            Complex::new_re(F(value));
                    }
                    InputParams {
                        values: SliceMut::Owned(values),
                        residue_map_id_start: builder.pairs.residue_map_id.value_range.start,
                        orientations_start: builder.pairs.orientations.value_range.start,
                        multiplicative_offset: 1,
                    }
                };
                let mut metadata = EvaluationMetaData::new_empty();
                for (id, expected) in [21.0, 42.0].into_iter().enumerate() {
                    assert_eq!(
                        scalar_value(stack.evaluate_parametric(
                            make_input(),
                            SingleOrAllOrientations::Single {
                                orientation: &orientations[OrientationID(id)],
                                id: OrientationID(id),
                            },
                            &mut metadata,
                        )),
                        Complex::new_re(F(expected))
                    );
                }
                let filter = SubSet::full(orientations.len());
                let all = SingleOrAllOrientations::All {
                    all: &orientations,
                    filter: &filter,
                };
                for method in [
                    EvaluatorMethod::SingleParametric,
                    EvaluatorMethod::Iterative,
                    EvaluatorMethod::SummedFunctionMap,
                    EvaluatorMethod::Summed,
                ] {
                    let mut runtime = RuntimeSettings::default();
                    runtime.general.evaluator_method = method;
                    assert_eq!(
                        scalar_value(
                            stack
                                .evaluate(make_input(), all, &runtime, &mut metadata)
                                .unwrap()
                        ),
                        Complex::new_re(F(63.0))
                    );
                }
                if store_atom {
                    // The shared component body must survive archives in every
                    // evaluator mode, including the summed function map.
                    for evaluator in [
                        &stack.single_parametric,
                        &stack.iterative.as_ref().unwrap().0,
                        stack.summed_function_map.as_ref().unwrap(),
                        stack.summed.as_ref().unwrap(),
                    ] {
                        assert!(evaluator.fn_map_entries.iter().any(|entry| {
                            entry
                                .lhs
                                .as_fun_view()
                                .unwrap()
                                .get_symbol()
                                .get_name()
                                .starts_with("gammalooprs::numerator_component_")
                        }));
                    }
                }
            }
        }
    }

    #[test]
    fn selector_free_parametrization_preserves_factorized_scalar() {
        let (a, b, c, d) = symbol!(
            "unselected_scalar_a",
            "unselected_scalar_b",
            "unselected_scalar_c",
            "unselected_scalar_d"
        );
        let expression = (Atom::var(a) + b).pow(7) * (Atom::var(c) + d).pow(5);
        assert_eq!(
            EvaluatorStack::parametrize_residue_map_selectors(
                &expression,
                Atom::var(GS.residue_map_id)
            ),
            expression,
        );
        assert_eq!(
            EvaluatorStack::parametrize_residue_map_selectors(
                expression.clone(),
                Atom::var(GS.residue_map_id)
            ),
            expression,
        );
        let guarded = Symbol::IF.call_args([Atom::var(a), Atom::Zero, expression]);
        assert_eq!(
            EvaluatorStack::parametrize_residue_map_selectors(
                &guarded,
                Atom::var(GS.residue_map_id)
            ),
            guarded,
        );
    }

    #[test]
    fn summed_orientation_selects_reachable_alias_dependencies() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("evaluator_test::reachable_alias_x"));
        let y = Atom::var(symbol!("evaluator_test::reachable_alias_y"));
        let head = symbol!("evaluator_test::reachable_alias");
        let outer = function!(head, 0);
        let leaf = function!(head, 1);
        let dead = function!(head, 2);
        // An alias key is opaque: its argument is not a dependency on `dead`.
        let opaque = function!(head, &dead);
        let selected_id = OrientationID(7);
        let other_id = OrientationID(11);
        let sign = GS.sign(EdgeIndex(0));
        let mut source =
            AliasedAtom::from(selected_id.atom() * (&outer + 1).pow(2) + other_id.atom() * &dead);
        source.register_alias(outer, (&leaf + 1) * (&opaque + 2) + other_id.atom() * &dead);
        source.register_alias(leaf, &x * &sign);
        source.register_alias(opaque, y.clone());
        source.register_alias(dead, (&sign - 1).pow(-1));

        let selected = EvaluatorStack::select_orientation(
            &source,
            &EdgeVec::from_iter([Orientation::Default]),
            selected_id,
        );
        assert_eq!(selected.get_aliases().len(), 3);
        assert!(!selected.get_aliases().contains_key(&function!(head, 2, 7)));
        assert_eq!(selected.into_inner(), ((&x + 1) * (&y + 2) + 1).pow(2));
        // Selection owns a separate DAG; the original inactive body survives.
        assert_eq!(source.get_aliases().len(), 4);

        // Iterative outputs keep their handles. Unlike AliasedAtom::prune, which
        // would keep `dead` for its occurrence inside the opaque key, the
        // inactive body selected to 0^-1 is not retained.
        let orientation = EdgeVec::from_iter([Orientation::Default]);
        let iterative = EvaluatorStack::select_reachable(
            &source,
            |atom| GS.collect_orientation_if(orientation.select(selected_id.select(atom))),
            Atom::clone,
        );
        assert_eq!(iterative.get_aliases().len(), 3);
        assert!(!iterative.get_aliases().contains_key(&function!(head, 2)));
        assert!(
            iterative
                .get_aliases()
                .contains_key(&function!(head, function!(head, 2)))
        );
        assert_eq!(iterative.into_inner(), ((&x + 1) * (&y + 2) + 1).pow(2));
    }

    #[test]
    fn summed_orientation_aliases_preserve_lazy_branches_and_numeric_values() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("evaluator_test::selected_alias_x"));
        let head = symbol!("evaluator_test::selected_alias");
        let outer = function!(head, 0);
        let leaf = function!(head, 1);
        let dead = function!(head, 2);
        let production_ids = [OrientationID(7), OrientationID(11)];
        let orientations = [
            EdgeVec::from_iter([Orientation::Default]),
            EdgeVec::from_iter([Orientation::Reversed]),
        ];
        let mut source =
            AliasedAtom::from((production_ids[0].atom() + production_ids[1].atom()) * &outer);
        source.register_alias(
            outer,
            Symbol::IF.call_args([
                production_ids[0].atom(),
                (&leaf + 1).pow(2),
                (&leaf + 3).pow(2),
            ]),
        );
        source.register_alias(leaf, &x * GS.sign(EdgeIndex(0)));
        source.register_alias(dead, (GS.sign(EdgeIndex(0)) - 1).pow(-1));
        for (index, expected) in [(&x + 1).pow(2), (Atom::num(3) - &x).pow(2)]
            .into_iter()
            .enumerate()
        {
            let selected = EvaluatorStack::select_orientation(
                &source,
                &orientations[index],
                production_ids[index],
            );
            assert_eq!(selected.get_aliases().len(), 2);
            assert_eq!(selected.into_inner(), expected);
        }

        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings {
            direct_translation: true,
            horner_iterations: 0,
            ..Default::default()
        };
        let mut evaluator = EvaluatorStack::new_summed(
            &[source],
            &builder,
            &orientations,
            &production_ids,
            &None,
            &settings,
        )
        .unwrap();
        for (input, expected) in [(0.0, 10.0), (2.0, 10.0), (-3.0, 40.0)] {
            assert_eq!(
                <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[
                    Complex::new_re(F(input))
                ]),
                Complex::new_re(F(expected))
            );
        }
    }

    #[test]
    fn summed_orientation_preserves_products_and_exact_cancellation() {
        test_initialise().unwrap();
        let left = Atom::var(symbol!("evaluator_test::summed_branch_left"));
        let right = Atom::var(symbol!("evaluator_test::summed_branch_right"));
        let root = (&left + 1).pow(7) * (&right + 2).pow(5);
        let orientations = TiVec::<OrientationID, _>::from_iter([
            EdgeVec::from_iter([Orientation::Default]),
            EdgeVec::from_iter([Orientation::Default]),
        ]);
        let production_ids = [OrientationID(7), OrientationID(11)];
        let cancelling = (production_ids[0].atom() - production_ids[1].atom()) * left.pow(-1);
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [left, right].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings {
            store_atom: true,
            direct_translation: true,
            horner_iterations: 0,
            ..Default::default()
        };
        let mut evaluator = EvaluatorStack::new_summed(
            &[
                AliasedAtom::from(root.clone()),
                AliasedAtom::from(cancelling),
            ],
            &builder,
            &orientations.raw,
            &production_ids,
            &None,
            &settings,
        )
        .unwrap();
        assert_eq!(
            evaluator.exprs.as_ref().unwrap(),
            &vec![2 * root, Atom::Zero]
        );
        let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(
            &[Complex::new_re(F(0.0)); 2],
        );
        let [DualOrNot::NonDual(product), DualOrNot::NonDual(cancelled)] = actual.as_slice() else {
            panic!("expected two scalar outputs");
        };
        assert_eq!(*product, Complex::new_re(F(64.0)));
        assert_eq!(*cancelled, Complex::new_re(F(0.0)));
    }

    #[test]
    fn exact_residue_map_keys_distinguish_duplicate_and_undirected_orientations() {
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.residue_map_id = ParamValuePairs::default_from_symbol(GS.residue_map_id);
        builder.pairs.orientations = [GS.sign(EdgeIndex(0)), GS.sign(EdgeIndex(1))]
            .into_iter()
            .collect();
        let parameter_count = builder.pairs.update_ranges();
        builder.values = vec![vec![Complex::new_re(F(0.0)); parameter_count]];

        let orientations = TiVec::<OrientationID, _>::from_iter([
            EdgeVec::from_iter([Orientation::Reversed, Orientation::Undirected]),
            EdgeVec::from_iter([Orientation::Default, Orientation::Undirected]),
            EdgeVec::from_iter([Orientation::Default, Orientation::Undirected]),
            EdgeVec::from_iter([Orientation::Undirected, Orientation::Undirected]),
        ]);
        let production_ids = [
            OrientationID(4),
            OrientationID(9),
            OrientationID(12),
            OrientationID(15),
        ];
        // The first entry owns the inverse selector in its reversed physical
        // sector. Selecting a default-oriented key must discard that complete
        // entry before resolving the physical selector; otherwise the inactive
        // inverse becomes `0^-1` and contaminates the selected expression.
        let reversed_selector_inverse = GS.sign_theta(-GS.sign(EdgeIndex(0))).pow(-1);
        let atom = production_ids[0].atom() * Atom::num(2) * reversed_selector_inverse
            + production_ids[1].atom() * Atom::num(3)
            + production_ids[2].atom() * Atom::num(5)
            + production_ids[3].atom() * Atom::num(7);
        for ((production_id, orientation), expected) in production_ids
            .iter()
            .zip(orientations.iter())
            .zip([2, 3, 5, 7])
        {
            let selected = production_id.select(&atom);
            assert_eq!(orientation.select(&selected), Atom::num(expected));
        }
        // The public selector keeps an undirected sign symbolic. Compiled
        // orientation sums must instead bind it to zero, independently of a
        // previous evaluation's values in the reusable orientation slots.
        let undirected_sign = GS.sign(EdgeIndex(1));
        assert_eq!(
            orientations[OrientationID(0)].select(&undirected_sign),
            undirected_sign
        );
        let atom =
            atom + Atom::add_many(production_ids.iter().map(|id| id.atom())) * undirected_sign;
        for store_atom in [false, true] {
            let evaluator_settings = EvaluatorSettings {
                iterative_orientation_optimization: true,
                store_atom,
                summed: true,
                summed_function_map: true,
                ..Default::default()
            };
            let (mut stack, _) = EvaluatorStack::new_with_timings(
                std::slice::from_ref(&atom),
                &builder,
                &[],
                &orientations.raw,
                &production_ids,
                None,
                &evaluator_settings,
            )
            .unwrap();

            let make_input = || InputParams {
                values: SliceMut::Owned(vec![Complex::new_re(F(11.0)); parameter_count]),
                residue_map_id_start: builder.pairs.residue_map_id.value_range.start,
                orientations_start: builder.pairs.orientations.value_range.start,
                multiplicative_offset: 1,
            };
            let mut metadata = EvaluationMetaData::new_empty();
            for (runtime_id, expected) in [2.0, 3.0, 5.0, 7.0].into_iter().enumerate() {
                let actual = stack.evaluate_parametric(
                    make_input(),
                    SingleOrAllOrientations::Single {
                        orientation: &orientations[OrientationID(runtime_id)],
                        id: OrientationID(runtime_id),
                    },
                    &mut metadata,
                );
                assert_eq!(scalar_value(actual), Complex::new_re(F(expected)));
            }

            let filter = SubSet::full(orientations.len());
            let all = SingleOrAllOrientations::All {
                all: &orientations,
                filter: &filter,
            };
            assert_eq!(
                scalar_value(stack.evaluate_parametric(make_input(), all, &mut metadata)),
                Complex::new_re(F(17.0))
            );

            for method in [
                EvaluatorMethod::Iterative,
                EvaluatorMethod::SummedFunctionMap,
                EvaluatorMethod::Summed,
            ] {
                let mut runtime_settings = RuntimeSettings::default();
                runtime_settings.general.evaluator_method = method;
                assert_eq!(
                    scalar_value(
                        stack
                            .evaluate(make_input(), all, &runtime_settings, &mut metadata)
                            .unwrap()
                    ),
                    Complex::new_re(F(17.0))
                );
            }
        }
    }

    #[test]
    fn parameterless_function_body_preserves_multiparameter_hyperdual_derivatives() {
        let x = Atom::var(symbol!("evaluator_test::function_dual_x"));
        let y = Atom::var(symbol!("evaluator_test::function_dual_y"));
        let body = &x * &x + &x * &y + Atom::num(3) * &y;
        let function_symbol = symbol!("evaluator_test::parameterless_dual_function");
        let call = function!(function_symbol, 0);
        let entry = FnMapEntry {
            inlining: InliningPolicy::Always,
            is_alias: false,
            lhs: call.clone(),
            rhs: body.clone(),
            args: Vec::new(),
            tags: vec![Atom::num(0)],
        };
        let mut function_map = FunctionMap::default();
        function_map
            .add_tagged_function(
                function_symbol,
                vec![Atom::num(0)],
                Vec::<Indeterminate>::new(),
                body.clone(),
            )
            .unwrap();
        let dual_shape = Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1));
        let settings = EvaluatorSettings::default();
        let mut function_evaluator = GenericEvaluator::new_from_raw_params(
            [call],
            &[x.clone(), y.clone()],
            &function_map,
            vec![entry],
            OptimizationSettings::default(),
            dual_shape.clone().map(|shape| (shape, Vec::new())),
            &settings,
        )
        .unwrap();
        let mut materialized = GenericEvaluator::new_from_raw_params(
            [body],
            &[x, y],
            &FunctionMap::default(),
            vec![],
            OptimizationSettings::default(),
            dual_shape.map(|shape| (shape, Vec::new())),
            &settings,
        )
        .unwrap();
        let input = [
            Complex::new_re(F(2.0)),
            Complex::new_re(F(7.0)),
            Complex::new_re(F(5.0)),
            Complex::new_re(F(11.0)),
        ];
        let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut function_evaluator)(&input);
        let expected = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut materialized)(&input);

        let [DualOrNot::Dual(actual)] = actual.as_slice() else {
            panic!("function evaluator did not return the requested dual output")
        };
        let [DualOrNot::Dual(expected)] = expected.as_slice() else {
            panic!("materialized evaluator did not return the requested dual output")
        };
        assert_eq!(actual.values, expected.values);
        assert_eq!(actual.values[0], Complex::new_re(F(29.0)));
        assert_eq!(actual.values[1], Complex::new_re(F(118.0)));
    }

    #[test]
    fn evaluator_source_retention_preserves_nested_functions_and_multiple_outputs() {
        let x = Atom::var(symbol!("evaluator_test::retained_source_x"));
        let inner = symbol!("evaluator_test::retained_inner");
        let outer = symbol!("evaluator_test::retained_outer");
        let inner_call = function!(inner);
        let outer_call = function!(outer);
        let inner_body = (&x + 2).pow(3);
        let outer_body = &inner_call + 1;
        let mut fn_map = FunctionMap::default();
        let mut entries = Vec::new();
        for (symbol, lhs, rhs) in [
            (inner, inner_call.clone(), inner_body),
            (outer, outer_call.clone(), outer_body),
        ] {
            fn_map
                .add_function(symbol, Vec::<Indeterminate>::new(), rhs.clone())
                .unwrap();
            entries.push(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs,
                rhs,
                args: Vec::new(),
                tags: Vec::new(),
            });
        }
        let source = [outer_call.clone(), inner_call * outer_call];
        for store_atom in [false, true] {
            for do_fn_map_replacements in [false, true] {
                let settings = EvaluatorSettings {
                    store_atom,
                    do_fn_map_replacements,
                    ..Default::default()
                };
                let mut evaluator = GenericEvaluator::new_from_raw_params(
                    source.clone(),
                    std::slice::from_ref(&x),
                    &fn_map,
                    entries.clone(),
                    settings.optimization_settings(),
                    None,
                    &settings,
                )
                .unwrap();
                assert_eq!(evaluator.exprs.is_some(), store_atom);
                if let Some(stored) = &evaluator.exprs
                    && !do_fn_map_replacements
                {
                    assert_eq!(stored, &source);
                }
                for (input, expected) in [(2.0, [65.0, 4160.0]), (-1.0, [2.0, 2.0])] {
                    let values = [Complex::new_re(F(input))];
                    let actual =
                        <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&values);
                    assert_eq!(
                        actual
                            .into_iter()
                            .map(DualOrNot::unwrap_real)
                            .collect::<Vec<_>>(),
                        expected.map(|value| Complex::new_re(F(value)))
                    );
                }
            }
        }
    }

    #[test]
    fn evaluator_retained_aliases_preserve_collisions_substitutions_and_archives() {
        use spenso::network::{
            Network,
            store::{NetworkStore, TensorScalarStore},
            tags::scalar_store_alias,
        };

        test_initialise().unwrap();
        let x = Atom::var(symbol!("evaluator_test::retained_alias_x"));
        let unregistered = scalar_store_alias(99);
        let original_handle = function!(symbol!("evaluator_test::retained_original"), 0, 0);
        let model_function = symbol!("evaluator_test::retained_alias_model");
        let model_call = function!(model_function);
        let mut builder = ParamBuilder::<f64>::new_empty();
        builder
            .add_function(model_function, Vec::<Indeterminate>::new(), &x + 1)
            .unwrap();
        // A function may be registered without a persistence entry. It still
        // owns its name and must never capture a newly scoped network handle.
        builder
            .fn_map
            .add_tagged_function(
                symbol!("evaluator_retained_scalar_0"),
                vec![Atom::num(0), Atom::num(0)],
                Vec::<Indeterminate>::new(),
                Atom::num(12345),
            )
            .unwrap();

        builder
            .fn_map
            .add_tagged_function(
                symbol!(
                    "gammalooprs::retained_alternate",
                    aliases = ["gammalooprs::evaluator_retained_scalar_1"]
                ),
                vec![Atom::num(0), Atom::num(0)],
                Vec::<Indeterminate>::new(),
                Atom::num(67890),
            )
            .unwrap();

        let mut first: Network<NetworkStore<(), Atom>, i8, i8> =
            Network::from_scalar(model_call.clone());
        first.store.add_scalar(scalar_store_alias(3) * 2);
        first.store.add_scalar(model_call);
        first.store.add_scalar(scalar_store_alias(0) + 3);
        let aliases = first.alias_scalar_refs(|_, _| true);
        let first = first.aliased_atom(
            &aliases,
            scalar_store_alias(1) + scalar_store_alias(2).pow(2) + &unregistered + &original_handle,
        );
        let mut second: Network<NetworkStore<(), Atom>, i8, i8> = Network::from_scalar(&x + 7);
        let aliases = second.alias_scalar_refs(|_, _| true);
        let second = second.aliased_atom(&aliases, scalar_store_alias(0));
        let source = [first, second];
        let original = source.clone().map(AliasedAtom::into_inner);
        let params = [x, unregistered, original_handle];

        for store_atom in [false, true] {
            for do_fn_map_replacements in [false, true] {
                for dual_shape in [
                    None,
                    Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
                ] {
                    let settings = EvaluatorSettings {
                        store_atom,
                        do_fn_map_replacements,
                        ..Default::default()
                    };
                    let mut retained = GenericEvaluator::new_from_raw_params(
                        source.clone(),
                        &params,
                        &builder.fn_map,
                        builder.reps.clone(),
                        settings.optimization_settings(),
                        dual_shape.clone().map(|shape| (shape, Vec::new())),
                        &settings,
                    )
                    .unwrap();
                    let mut direct = GenericEvaluator::new_from_raw_params(
                        original.clone(),
                        &params,
                        &builder.fn_map,
                        builder.reps.clone(),
                        settings.optimization_settings(),
                        dual_shape.clone().map(|shape| (shape, Vec::new())),
                        &settings,
                    )
                    .unwrap();
                    let mut rebuilt = retained.exprs.as_ref().map(|roots| {
                        let mut function_map = FunctionMap::default();
                        for entry in &retained.fn_map_entries {
                            entry.register(&mut function_map).unwrap();
                        }
                        GenericEvaluator::new_from_raw_params(
                            roots.clone(),
                            &params,
                            &function_map,
                            retained.fn_map_entries.clone(),
                            settings.optimization_settings(),
                            dual_shape.clone().map(|shape| (shape, Vec::new())),
                            &EvaluatorSettings {
                                do_fn_map_replacements: false,
                                ..settings
                            },
                        )
                        .unwrap()
                    });
                    let encoded =
                        bincode::encode_to_vec(&retained, bincode::config::standard()).unwrap();
                    let mut state = Vec::new();
                    State::export(&mut state).unwrap();
                    let state_map = State::import(&mut Cursor::new(state), None).unwrap();
                    let model = Model::empty("test");
                    let (mut decoded, _): (GenericEvaluator, _) =
                        bincode::decode_from_slice_with_context(
                            &encoded,
                            bincode::config::standard(),
                            GammaLoopContextContainer {
                                state_map: &state_map,
                                model: &Arc::new(model.clone()),
                            },
                        )
                        .unwrap();
                    let values = if dual_shape.is_some() {
                        vec![2.0, 1.0, 5.0, 0.0, 11.0, 0.0]
                    } else {
                        vec![2.0, 5.0, 11.0]
                    }
                    .into_iter()
                    .map(|value| Complex::new_re(F(value)))
                    .collect::<Vec<_>>();
                    let expected =
                        <f64 as GenericEvaluatorFloat>::get_evaluator(&mut direct)(&values);
                    for evaluator in [&mut retained, &mut decoded]
                        .into_iter()
                        .chain(rebuilt.iter_mut())
                    {
                        let actual =
                            <f64 as GenericEvaluatorFloat>::get_evaluator(evaluator)(&values);
                        for (actual, expected) in actual.iter().zip(&expected) {
                            match (actual, expected) {
                                (DualOrNot::NonDual(actual), DualOrNot::NonDual(expected)) => {
                                    assert_eq!(actual, expected)
                                }
                                (DualOrNot::Dual(actual), DualOrNot::Dual(expected)) => {
                                    assert_eq!(actual.values, expected.values)
                                }
                                _ => panic!("retained aliases changed the output domain"),
                            }
                        }
                    }
                    if !store_atom && !do_fn_map_replacements && dual_shape.is_none() {
                        retained
                            .activate_symjit(&CompilationOptionsSnapshot {
                                optimization_level: CompilationOptimizationLevel::O0,
                                ..Default::default()
                            })
                            .unwrap();
                        let actual =
                            <f64 as GenericEvaluatorFloat>::get_evaluator(&mut retained)(&values);
                        assert_eq!(
                            actual
                                .into_iter()
                                .map(DualOrNot::unwrap_real)
                                .collect::<Vec<_>>(),
                            expected
                                .into_iter()
                                .map(DualOrNot::unwrap_real)
                                .collect::<Vec<_>>()
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn evaluator_retained_aliases_skip_inactive_singular_definitions() {
        let x = Atom::var(symbol!("evaluator_test::retained_singular_x"));
        let active = function!(symbol!("evaluator_test::retained_singular"), 0);
        let finite = function!(symbol!("evaluator_test::retained_singular"), 1);
        let mut atom =
            AliasedAtom::from(Symbol::IF.call_args([x.clone(), active.clone(), finite.clone()]));
        atom.register_alias(active, x.pow(-1));
        atom.register_alias(finite, &x + 7);
        for do_fn_map_replacements in [false, true] {
            let settings = EvaluatorSettings {
                do_fn_map_replacements,
                ..Default::default()
            };
            let mut evaluator = GenericEvaluator::new_from_raw_params(
                [atom.clone()],
                std::slice::from_ref(&x),
                &FunctionMap::new(),
                vec![],
                settings.optimization_settings(),
                None,
                &settings,
            )
            .unwrap();
            for compiled in [false, true] {
                if compiled {
                    evaluator
                        .activate_symjit(&CompilationOptionsSnapshot {
                            optimization_level: CompilationOptimizationLevel::O0,
                            ..Default::default()
                        })
                        .unwrap();
                }
                for (input, expected) in [(0.0, 7.0), (2.0, 0.5)] {
                    assert_eq!(
                        <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[
                            Complex::new_re(F(input))
                        ]),
                        Complex::new_re(F(expected))
                    );
                }
            }
        }
    }

    #[test]
    fn weighted_orientation_alias_preserves_inactive_pole_laziness() {
        test_initialise().unwrap();
        let key = Atom::var(symbol!("evaluator_test::weighted_guard_key"));
        let x = Atom::var(symbol!("evaluator_test::weighted_guard_x"));
        let weight = function!(symbol!("evaluator_test::weighted_guard_alias"), 7);
        let collected = GS.collect_orientation_if(
            Symbol::IF.call_args([key.clone(), Atom::Zero, Atom::num(3)]) * &weight,
        );
        assert_eq!(
            collected,
            Symbol::IF.call_args([key.clone(), Atom::Zero, Atom::num(3) * &weight])
        );
        let mut retained = AliasedAtom::from(collected);
        retained.register_alias(weight, x.pow(-1));
        let protected = Symbol::IF.call_args([key.clone(), Atom::Zero, Atom::num(3) / &x]);
        let params = [key, x];
        let settings = EvaluatorSettings::default();
        let mut evaluators = [retained, AliasedAtom::from(protected)].map(|atom| {
            GenericEvaluator::new_from_raw_params(
                [atom],
                &params,
                &FunctionMap::new(),
                vec![],
                settings.optimization_settings(),
                None,
                &settings,
            )
            .unwrap()
        });
        for optimization in [
            None,
            Some(CompilationOptimizationLevel::O0),
            Some(CompilationOptimizationLevel::O2),
        ] {
            for evaluator in &mut evaluators {
                if let Some(optimization) = optimization {
                    evaluator
                        .activate_symjit(&CompilationOptionsSnapshot {
                            optimization_level: optimization,
                            jit_direct_translation: false,
                            ..Default::default()
                        })
                        .unwrap();
                } else {
                    evaluator.activate_eager();
                }
                // The inverse is singular only in the inactive branch. Compare
                // with an explicitly protected expression, not the original 0/0.
                for (key, x, expected) in [(1.0, 0.0, 0.0), (0.0, 2.0, 1.5)] {
                    assert_eq!(
                        <f64 as GenericEvaluatorFloat>::get_evaluator_single(evaluator)(&[
                            Complex::new_re(F(key)),
                            Complex::new_re(F(x)),
                        ]),
                        Complex::new_re(F(expected))
                    );
                }
            }
        }
    }

    #[test]
    fn evaluator_retained_aliases_preserve_residue_map_modes() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("evaluator_test::retained_orientation_x"));
        let weight = Atom::add_many((1..512).map(|i| (&x + i).pow(2)));
        assert!(weight.as_view().get_byte_size() >= NETWORK_SCALAR_ALIAS_MIN_BYTES);
        let orientations = TiVec::<OrientationID, _>::from_iter([
            EdgeVec::from_iter([Orientation::Reversed]),
            EdgeVec::from_iter([Orientation::Default]),
        ]);
        let production_ids = [OrientationID(4), OrientationID(9)];
        let temporal = GS.energy_delta(parse_lit!(spenso::mink(4, 1)));
        // Open tensor sums keep the large scalar weights separate from the
        // outer guards during parsing. The second temporal vector closes each
        // sum with T.T = 1 before the retained scalars reach the evaluator.
        let reversed = &weight * &temporal + (&weight + 1) * &temporal;
        let default = (&weight + 5) * &temporal + (&weight + 6) * &temporal;
        let atom = production_ids[0].atom()
            * reversed
            * &temporal
            * GS.sign_theta(-GS.sign(EdgeIndex(0))).pow(-1)
            + production_ids[1].atom() * default * &temporal;
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.residue_map_id = ParamValuePairs::default_from_symbol(GS.residue_map_id);
        builder.pairs.orientations = [GS.sign(EdgeIndex(0))].into_iter().collect();
        builder.pairs.additional_params = [x].into_iter().collect();
        let parameter_count = builder.pairs.update_ranges();
        builder.values = vec![vec![Complex::new_re(F(0.0)); parameter_count]];
        let weight_at_zero = (1..512).map(|i| (i * i) as f64).sum::<f64>();
        for do_fn_map_replacements in [false, true] {
            for store_atom in [false, true] {
                let settings = EvaluatorSettings {
                    summed: true,
                    summed_function_map: true,
                    iterative_orientation_optimization: true,
                    do_fn_map_replacements,
                    store_atom,
                    ..Default::default()
                };
                let (mut stack, _) = EvaluatorStack::new_with_timings(
                    std::slice::from_ref(&atom),
                    &builder,
                    &[],
                    &orientations.raw,
                    &production_ids,
                    None,
                    &settings,
                )
                .unwrap();
                let make_input = || InputParams {
                    values: SliceMut::Owned(vec![Complex::new_re(F(0.0)); parameter_count]),
                    residue_map_id_start: builder.pairs.residue_map_id.value_range.start,
                    orientations_start: builder.pairs.orientations.value_range.start,
                    multiplicative_offset: 1,
                };
                let mut metadata = EvaluationMetaData::new_empty();
                for (id, expected) in [2.0 * weight_at_zero + 1.0, 2.0 * weight_at_zero + 11.0]
                    .into_iter()
                    .enumerate()
                {
                    let selected = SingleOrAllOrientations::Single {
                        orientation: &orientations[OrientationID(id)],
                        id: OrientationID(id),
                    };
                    assert_eq!(
                        scalar_value(stack.evaluate_parametric(
                            make_input(),
                            selected,
                            &mut metadata,
                        )),
                        Complex::new_re(F(expected))
                    );
                }
                let filter = SubSet::full(orientations.len());
                let all = SingleOrAllOrientations::All {
                    all: &orientations,
                    filter: &filter,
                };
                for method in [
                    EvaluatorMethod::SingleParametric,
                    EvaluatorMethod::Iterative,
                    EvaluatorMethod::SummedFunctionMap,
                    EvaluatorMethod::Summed,
                ] {
                    let mut runtime_settings = RuntimeSettings::default();
                    runtime_settings.general.evaluator_method = method;
                    assert_eq!(
                        scalar_value(
                            stack
                                .evaluate(make_input(), all, &runtime_settings, &mut metadata,)
                                .unwrap()
                        ),
                        Complex::new_re(F(4.0 * weight_at_zero + 12.0))
                    );
                }
            }
        }
    }

    #[test]
    fn ltd_complete_sum_uses_requested_layout_without_changing_cff_inventory() {
        test_initialise().unwrap();
        let builder = ParamBuilder::new_empty();
        let settings = EvaluatorSettings {
            iterative_orientation_optimization: true,
            summed_function_map: true,
            summed: true,
            ..Default::default()
        };
        let (cff, _) = EvaluatorStack::from_integrand_with_timings(
            &Atom::num(13),
            &builder,
            &[],
            RepresentationMode::Cff,
            None,
            None,
            &settings,
        )
        .unwrap();
        assert!(cff.explicit_orientation_sum_only);
        assert!(cff.iterative.is_none());
        assert!(cff.summed_function_map.is_none());
        assert!(cff.summed.is_none());
        assert!(cff.production_orientation_ids.is_empty());

        let residue_sum = OrientationID(5).atom() * 2 + OrientationID(9).atom() * 3;
        let (mut ltd, _) = EvaluatorStack::from_integrand_with_timings(
            &residue_sum,
            &builder,
            &[],
            RepresentationMode::Ltd,
            None,
            None,
            &settings,
        )
        .unwrap();
        assert!(ltd.explicit_orientation_sum_only);
        assert!(ltd.iterative.is_some());
        assert!(ltd.summed_function_map.is_some());
        assert!(ltd.summed.is_some());
        assert_eq!(ltd.production_orientation_ids, [OrientationID(0)]);
        let orientations = TiVec::<OrientationID, _>::from_iter([
            EdgeVec::from_iter(std::iter::empty::<Orientation>()),
            EdgeVec::from_iter(std::iter::empty::<Orientation>()),
        ]);
        let filter = SubSet::full(orientations.len());
        let all = SingleOrAllOrientations::All {
            all: &orientations,
            filter: &filter,
        };
        let make_input = || InputParams {
            values: SliceMut::Owned(Vec::new()),
            residue_map_id_start: 0,
            orientations_start: 0,
            multiplicative_offset: 1,
        };
        let mut runtime = RuntimeSettings::default();
        let mut metadata = EvaluationMetaData::new_empty();
        for method in [
            EvaluatorMethod::SingleParametric,
            EvaluatorMethod::Iterative,
            EvaluatorMethod::SummedFunctionMap,
            EvaluatorMethod::Summed,
        ] {
            runtime.general.evaluator_method = method;
            assert_eq!(
                scalar_value(
                    ltd.evaluate(make_input(), all, &runtime, &mut metadata)
                        .unwrap()
                ),
                Complex::new_re(F(5.0))
            );
        }

        // Distinguish dispatch from a silent fallback to the single program:
        // replacing that program must not affect the requested summed map.
        ltd.single_parametric = cff.single_parametric;
        runtime.general.evaluator_method = EvaluatorMethod::SummedFunctionMap;
        assert_eq!(
            scalar_value(
                ltd.evaluate(make_input(), all, &runtime, &mut metadata)
                    .unwrap()
            ),
            Complex::new_re(F(5.0))
        );
        runtime.general.evaluator_method = EvaluatorMethod::SingleParametric;
        assert_eq!(
            scalar_value(
                ltd.evaluate(make_input(), all, &runtime, &mut metadata)
                    .unwrap()
            ),
            Complex::new_re(F(13.0))
        );
    }

    #[test]
    fn explicit_sum_preprocesses_tensor_integrands() {
        test_initialise().unwrap();
        let builder = ParamBuilder::new_empty();
        let settings = EvaluatorSettings {
            do_algebra: true,
            ..Default::default()
        };
        let body = Bispinor {}.new_rep(4).g(9, 9);
        let (mut stack, _) =
            EvaluatorStack::new_explicit_sum_with_timings(&[body], &builder, &[], None, &settings)
                .unwrap();
        let (mut expected, _) = EvaluatorStack::new_explicit_sum_with_timings(
            &[Atom::num(4)],
            &builder,
            &[],
            None,
            &settings,
        )
        .unwrap();

        let actual =
            <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut stack.single_parametric)(&[]);
        let expected = <f64 as GenericEvaluatorFloat>::get_evaluator_single(
            &mut expected.single_parametric,
        )(&[]);

        assert_eq!(actual, expected);
    }

    #[test]
    fn evaluator_preprocess_constant_tensor_factors_preserve_numeric_domains() {
        use spenso::network::library::symbolic::ETS;

        test_initialise().unwrap();
        let x = Atom::var(symbol!("evaluator_test::constant_tensor_factor_x"));
        // Deliberately reverse the index labels. The metric and temporal pair
        // are both indexed tensors; their sum must retain its slot ownership.
        let left = parse_lit!(spenso::mink(4, 9));
        let right = parse_lit!(spenso::mink(4, 2));
        let metric = function!(ETS.metric, left.clone(), right.clone());
        let temporal = GS.energy_delta(left.as_view()) * GS.energy_delta(right.as_view());
        let branches = &x * &temporal + (&x + 1) * &temporal;
        for (a, b) in [
            (Atom::num(1) + 2 * Atom::i(), Atom::num(2) - Atom::i()),
            (Atom::num(1) / Atom::num(3), Atom::num(2) / Atom::num(5)),
            (Atom::num(1u64 << 54), Atom::num(1)),
            (Atom::num(1u64 << 51), Atom::num(1)),
            (x.clone(), Atom::num(2)),
        ] {
            let numerator = (a * &metric + b * &temporal) * &branches;
            // The unchanged complete-input route is the numeric oracle for
            // admitted integers and declined rational and symbolic data.
            let mut whole = numerator.parse_into_net().unwrap();
            whole.graph.contract_ready_sum_boundaries();
            whole
                .execute::<SequentialRef, SmallestDegree, _, _, _>(
                    TENSORLIB.read().unwrap().deref(),
                    FUN_LIB.deref(),
                )
                .unwrap();
            let ExecutionResult::Val(expected) = whole.result_scalar().unwrap() else {
                panic!("expected an indexed contraction to produce a scalar");
            };
            for mode in [
                ExecutionMode::Sequential,
                ExecutionMode::SequentialRef,
                ExecutionMode::SequentialExtract,
            ] {
                for contraction in [
                    ContractionMode::SmallestDegree,
                    ContractionMode::MinResultRank,
                ] {
                    let settings = EvaluatorSettings {
                        spenso_execution_mode: (mode, contraction),
                        tensor_network_contraction_order:
                            TensorNetworkContractionOrder::IntermediateCost,
                        ..Default::default()
                    };
                    let actual = EvaluatorStack::preprocess_atom(
                        &numerator,
                        0,
                        &settings,
                        symbol!("evaluator_test::constant_tensor_factor_alias"),
                        None,
                    )
                    .unwrap();
                    let mut evaluator = GenericEvaluator::new_from_raw_params(
                        [actual, expected.as_ref().clone().into()],
                        std::slice::from_ref(&x),
                        &FunctionMap::default(),
                        vec![],
                        settings.optimization_settings(),
                        None,
                        &settings,
                    )
                    .unwrap();
                    let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&[
                        Complex::new_re(F(2.0)),
                    ])
                    .into_iter()
                    .map(DualOrNot::unwrap_real)
                    .collect::<Vec<_>>();
                    assert_eq!(actual[0], actual[1], "{mode:?}, {contraction:?}");
                    let actual =
                        <ArbPrec as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&[
                            Complex::new_re(F::<ArbPrec>::from_f64(2.0)),
                        ])
                        .into_iter()
                        .map(DualOrNot::unwrap_real)
                        .collect::<Vec<_>>();
                    assert_eq!(actual[0], actual[1], "Arb: {mode:?}, {contraction:?}");
                }
            }
        }
    }
    #[test]
    fn evaluator_scalar_invariant_rewrite_keeps_declared_axes_and_ranked_zero() {
        use idenso::{color::CS, representations::ColorFundamental};
        use spenso::structure::{abstract_index::AbstractIndex, representation::Minkowski};

        test_initialise().unwrap();
        let rep = Minkowski {}.new_rep(4).to_lib();
        let slots =
            [48013, 48017].map(|index| rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(index)));
        let invariant = function!(CS.idx, 2, ColorFundamental {}.new_rep(3).to_symbolic([]));
        let expression = invariant
            * GS.emr_vec(EdgeIndex(7), slots[0].to_atom())
            * GS.emr_vec(EdgeIndex(8), slots[1].to_atom());
        assert_ne!(expression.to_cof_dimension_invariants(), expression);
        let structure = IndexedStructure::from_iter([slots[1], slots[0]]);
        let source = SymbolicTensor::from_indexed_parts(expression, structure).unwrap();
        let zero = source.with_checked_expression(Atom::Zero).unwrap();
        let expected_slots = [slots[1].to_atom(), slots[0].to_atom()];
        let settings = EvaluatorSettings {
            do_algebra: false,
            ..Default::default()
        };

        for (input, is_zero) in [(&source, false), (&zero, true)] {
            EvaluatorStack::preprocess_tensor(
                input,
                0,
                &settings,
                None,
                None,
                |net, _, _, layout| {
                    let library = TENSORLIB.read().unwrap();
                    let ExecutionResult::Val(tensor) = net.result_tensor(library.deref())? else {
                        panic!("an open matrix, including zero, must retain both axes");
                    };
                    assert_eq!(layout.order(), 2);
                    assert_eq!(
                        layout
                            .canonical_to_logical(&tensor.external_structure())
                            .into_iter()
                            .map(|slot| slot.to_atom())
                            .collect::<Vec<_>>(),
                        expected_slots,
                    );
                    let components = tensor
                        .iter_expanded()
                        .map(|(indices, body)| {
                            (layout.canonical_to_logical(&indices), body.to_owned())
                        })
                        .collect::<HashMap<_, _>>();
                    if is_zero {
                        assert!(components.values().all(Atom::is_zero));
                    } else {
                        // The logical axes are (nu, mu), so these two distinct
                        // components must not be transposed by scalar rewriting.
                        let nu_one_mu_two = GS.emr_vec(EdgeIndex(7), GS.cind(2))
                            * GS.emr_vec(EdgeIndex(8), GS.cind(1))
                            / Atom::num(2);
                        let nu_two_mu_one = GS.emr_vec(EdgeIndex(7), GS.cind(1))
                            * GS.emr_vec(EdgeIndex(8), GS.cind(2))
                            / Atom::num(2);
                        assert_ne!(nu_one_mu_two, nu_two_mu_one);
                        assert_eq!(components[&vec![1, 2]], nu_one_mu_two);
                        assert_eq!(components[&vec![2, 1]], nu_two_mu_one);
                        assert!(
                            components
                                .values()
                                .all(|body| !body.contains_symbol(CS.idx))
                        );
                    }
                    Ok(Atom::Zero.into())
                },
            )
            .unwrap();
        }
    }

    #[test]
    fn evaluator_preprocess_scalarizes_abstract_minkowski_contractions_without_algebra() {
        test_initialise().unwrap();
        let abstract_index = parse_lit!(spenso::mink(4, 1));
        let edge = EdgeIndex(7);
        let mapped_momentum = GS.emr_vec(edge, abstract_index.as_view())
            + GS.ose(edge) * GS.energy_delta(abstract_index.as_view());
        let numerator = &mapped_momentum * &mapped_momentum;
        let settings = EvaluatorSettings::default();
        let scalar = EvaluatorStack::preprocess_atom(
            &numerator,
            0,
            &settings,
            symbol!("evaluator_test::preprocess_scalar"),
            None,
        )
        .unwrap()
        .into_inner();
        let algebraic_scalar = EvaluatorStack::preprocess_atom(
            &numerator,
            0,
            &EvaluatorSettings {
                do_algebra: true,
                ..settings
            },
            symbol!("evaluator_test::preprocess_scalar"),
            None,
        )
        .unwrap()
        .into_inner();

        assert!((scalar - algebraic_scalar).expand().is_zero());
    }

    #[test]
    fn evaluator_preprocess_additive_tensor_terms_matches_whole_network() {
        test_initialise().unwrap();
        let index = parse_lit!(spenso::mink(4, 1));
        let temporal = GS.energy_delta(index.as_view());
        let momentum = GS.emr_vec(EdgeIndex(7), index.as_view()) + GS.ose(EdgeIndex(7)) * &temporal;
        let numerator = &momentum * &momentum + Atom::num(3) * &temporal * &momentum + Atom::num(5);
        let mut whole = numerator.parse_into_net().unwrap();
        whole
            .execute::<SequentialRef, SmallestDegree, _, _, _>(
                TENSORLIB.read().unwrap().deref(),
                FUN_LIB.deref(),
            )
            .unwrap();
        let ExecutionResult::Val(expected) = whole.result_scalar().unwrap() else {
            panic!("expected a nonconstant scalar");
        };
        for mode in [
            ExecutionMode::Sequential,
            ExecutionMode::SequentialRef,
            ExecutionMode::SequentialExtract,
            ExecutionMode::Parallel,
        ] {
            for (contraction, order) in [
                (
                    ContractionMode::SmallestDegree,
                    TensorNetworkContractionOrder::IntermediateCost,
                ),
                (
                    ContractionMode::MinResultRank,
                    TensorNetworkContractionOrder::IntermediateCost,
                ),
                (
                    ContractionMode::MinResultRank,
                    TensorNetworkContractionOrder::SparseAtomAware,
                ),
                (
                    ContractionMode::MinResultRank,
                    TensorNetworkContractionOrder::AtomAware,
                ),
                (
                    ContractionMode::MinResultRank,
                    TensorNetworkContractionOrder::ResultRankOnly,
                ),
                (
                    ContractionMode::MinResultRank,
                    TensorNetworkContractionOrder::EntryAware,
                ),
            ] {
                let settings = EvaluatorSettings {
                    spenso_execution_mode: (mode, contraction),
                    tensor_network_contraction_order: order,
                    ..Default::default()
                };
                assert_eq!(
                    EvaluatorStack::preprocess_atom(
                        &numerator,
                        0,
                        &settings,
                        symbol!("evaluator_test::preprocess_scalar"),
                        None
                    )
                    .unwrap()
                    .into_inner(),
                    *expected,
                    "{mode:?}, {contraction:?}, {order:?}",
                );
            }
        }
    }

    #[test]
    fn evaluator_preprocess_preserves_large_factorized_coefficients() {
        test_initialise().unwrap();
        let coefficients: Vec<_> = [
            symbol!("evaluator_test::sum_coefficient_left"),
            symbol!("evaluator_test::sum_coefficient_right"),
        ]
        .into_iter()
        .map(|symbol| {
            Atom::add_many((0..512).map(|i| function!(symbol, i)).collect::<Vec<_>>()).pow(7)
        })
        .collect();
        let numerator = Bispinor {}.new_rep(4).g(9, 9) * &coefficients[0]
            + Bispinor {}.new_rep(4).g(8, 8) * &coefficients[1];
        let expected = Atom::num(4) * (&coefficients[0] + &coefficients[1]);
        let scalar = EvaluatorStack::preprocess_atom(
            &numerator,
            0,
            &EvaluatorSettings::default(),
            symbol!("evaluator_test::preprocess_scalar"),
            None,
        )
        .unwrap()
        .into_inner();
        // Exact Atom equality checks both aliases without expanding the
        // factorized scalar blocks.
        assert_eq!(scalar, expected);
    }

    #[test]
    fn evaluator_preprocess_collects_retained_scalar_definitions() {
        test_initialise().unwrap();
        let x = parse_lit!(evaluator_test::retained_collection_x);
        let y = parse_lit!(evaluator_test::retained_collection_y);
        let z = parse_lit!(evaluator_test::retained_collection_z);
        let factors = (0..256)
            .map(|i| function!(symbol!("evaluator_test::retained_collection_factor"), i))
            .collect::<Vec<_>>();
        // A product keeps the scalar in one network instead of separate
        // top-level summands, matching the projected-4D input shape.
        let source = &z * Atom::add_many(factors.iter().map(|factor| &x * factor + &y * factor));
        let expected = z * (&x + &y) * Atom::add_many(factors);
        let scalar = EvaluatorStack::preprocess_atom(
            &source,
            0,
            &EvaluatorSettings::default(),
            symbol!("evaluator_test::retained_collection_alias"),
            None,
        )
        .unwrap();
        assert!(!scalar.get_aliases().is_empty());
        assert!(scalar.get_byte_size() < source.as_view().get_byte_size());
        assert_eq!(scalar.into_inner(), expected);
    }

    #[test]
    fn evaluator_preprocess_preserves_symbolic_empty_trace() {
        test_initialise().unwrap();
        let dimension = Atom::var(symbol!("evaluator_test::symbolic_empty_trace_dimension"));
        let trace = function!(
            SPENSO_TAG.trace,
            parse_lit!(spenso::mink(evaluator_test::symbolic_empty_trace_dimension))
        );
        let scalar = EvaluatorStack::preprocess_atom(
            &trace,
            0,
            &EvaluatorSettings {
                do_algebra: false,
                ..Default::default()
            },
            symbol!("evaluator_test::symbolic_empty_trace_scalar"),
            None,
        )
        .unwrap();
        assert_eq!(scalar.get_root(), &dimension);
        assert!(scalar.get_aliases().is_empty());
    }

    #[test]
    fn evaluator_preprocess_preserves_closed_zeros_and_rejects_open_sums() {
        test_initialise().unwrap();
        let settings = EvaluatorSettings::default();
        let index = parse_lit!(spenso::mink(4, 1));
        let spatial = GS.emr_vec(EdgeIndex(7), index.as_view());
        let temporal = GS.energy_delta(index.as_view());
        let closed_zero = &spatial * &temporal;
        let cancellation =
            Bispinor {}.new_rep(4).g(9, 9) - Bispinor {}.new_rep(4).g(8, 8) + closed_zero;
        assert!(
            EvaluatorStack::preprocess_atom(
                &cancellation,
                0,
                &settings,
                symbol!("evaluator_test::preprocess_scalar"),
                None
            )
            .unwrap()
            .into_inner()
            .is_zero()
        );
        assert!(
            EvaluatorStack::preprocess_atom(
                &(spatial + temporal),
                0,
                &settings,
                symbol!("evaluator_test::preprocess_scalar"),
                None
            )
            .is_err()
        );
        assert!(
            EvaluatorStack::preprocess_atom(
                &Atom::Zero,
                0,
                &settings,
                symbol!("evaluator_test::preprocess_scalar"),
                None
            )
            .unwrap()
            .into_inner()
            .is_zero()
        );
    }

    #[test]
    fn evaluator_algebra_certifies_factored_numerator_with_spatial_momentum() {
        test_initialise().unwrap();
        let slash = GS.emr_vec(EdgeIndex(7), parse_lit!(spenso::mink(4, 1)))
            * parse_lit!(spenso::gamma(
                spenso::bis(4, 2),
                spenso::bis(4, 3),
                spenso::mink(4, 1)
            ));
        let mass = parse_lit!(test_mass * spenso::g(spenso::bis(4, 2), spenso::bis(4, 3)));
        let outer = GS.emr_vec(EdgeIndex(8), parse_lit!(spenso::mink(4, 4)))
            * parse_lit!(spenso::gamma(
                spenso::bis(4, 3),
                spenso::bis(4, 2),
                spenso::mink(4, 4)
            ));
        let generator = CS.chain_t(parse_lit!(spenso::coad(8, 5)));
        let color = trace!(parse_lit!(spenso::cof(3)), &generator, &generator);
        let replays = Arc::new(AtomicUsize::new(0));
        let calls = Arc::clone(&replays);
        let counting_tensor = tensor_symbol!(
            "evaluator_test::counting_tensor",
            norm = move |_, _| {
                calls.fetch_add(1, Ordering::Relaxed);
            }
        );
        let shared_slot = parse_lit!(spenso::mink(4, 1));
        let counted = function!(counting_tensor, &shared_slot);
        let spectator_tensor = tensor_symbol!("evaluator_test::spectator_tensor");
        let spectator = Atom::one() + counted * function!(spectator_tensor, &shared_slot);
        assert!(replays.load(Ordering::Relaxed) > 0);
        let numerator = (mass + slash) * outer * color * spectator;
        assert!(numerator.contains_symbol(GS.emr_vec));
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let input =
            SymbolicTensor::infer_indexed(cooking.try_cook(numerator.as_view()).unwrap()).unwrap();
        replays.store(0, Ordering::Relaxed);
        let simplified = input
            .simplify_algebra(&AlgebraSettings {
                color: Some(ColorSimplifySettings::default().with_cof_dimension_invariants()),
                gamma: Some(GammaSimplifySettings::default()),
                epsilon: true,
                ..Default::default()
            })
            .unwrap();
        assert_eq!(replays.load(Ordering::Relaxed), 0);
        assert_eq!(simplified.reduction_status(), ReductionStatus::Complete);
        assert!(simplified.contraction_complete());
    }

    #[test]
    fn evaluator_preprocess_scalarizes_temporal_emr_gamma_slash() {
        test_initialise().unwrap();
        let momentum_index = parse_lit!(spenso::mink(4, 1));
        let compact_minkowski = parse_lit!(spenso::mink(4));
        let left_index = parse_lit!(spenso::bis(4, 2));
        let right_index = parse_lit!(spenso::bis(4, 3));
        let edge = EdgeIndex(7);
        let temporal_momentum = GS.ose(edge) * GS.energy_delta(compact_minkowski.as_view());
        let gamma_factor = FunctionBuilder::new(AGS.gamma)
            .add_arg(Atom::var(SPENSO_TAG.chain_in))
            .add_arg(Atom::var(SPENSO_TAG.chain_out))
            .add_arg(&temporal_momentum)
            .finish();
        let gamma_slash = FunctionBuilder::new(SPENSO_TAG.chain)
            .add_arg(&left_index)
            .add_arg(&right_index)
            .add_arg(gamma_factor)
            .finish();
        let numerator = function!(GS.vbar, 0, left_index)
            * gamma_slash
            * function!(GS.u, 1, right_index.clone());
        let explicit_numerator = function!(GS.vbar, 0, parse_lit!(spenso::bis(4, 2)))
            * GS.ose(edge)
            * GS.energy_delta(momentum_index.as_view())
            * parse_lit!(spenso::gamma(
                spenso::bis(4, 2),
                spenso::bis(4, 3),
                spenso::mink(4, 1)
            ))
            * function!(GS.u, 1, right_index);
        let settings = EvaluatorSettings::default();
        let scalar = EvaluatorStack::preprocess_atom(
            &numerator,
            0,
            &settings,
            symbol!("evaluator_test::preprocess_scalar"),
            None,
        )
        .unwrap()
        .into_inner();
        let explicit_scalar = EvaluatorStack::preprocess_atom(
            &explicit_numerator,
            0,
            &settings,
            symbol!("evaluator_test::preprocess_scalar"),
            None,
        )
        .unwrap()
        .into_inner();
        let algebraic_scalar = EvaluatorStack::preprocess_atom(
            &numerator,
            0,
            &EvaluatorSettings {
                do_algebra: true,
                ..settings
            },
            symbol!("evaluator_test::preprocess_scalar"),
            None,
        )
        .unwrap()
        .into_inner();

        assert!((&scalar - explicit_scalar).expand().is_zero());
        assert!((scalar - algebraic_scalar).expand().is_zero());
    }

    #[test]
    fn evaluator_archives_numerator_sampling_scale_input_without_stored_atoms() {
        test_initialise().unwrap();
        let source_function = symbol!("evaluator_test::sampled_source");
        let source_call = FunctionBuilder::new(source_function).finish();
        let scale = Atom::var(GS.numerator_sampling_scale);
        let source_body = &scale + Atom::num(1);
        let mut function_map = FunctionMap::default();
        function_map
            .add_function(
                source_function,
                Vec::<Indeterminate>::new(),
                source_body.clone(),
            )
            .unwrap();
        let source_entry = FnMapEntry {
            inlining: InliningPolicy::Always,
            is_alias: false,
            lhs: source_call.clone(),
            rhs: source_body,
            args: Vec::new(),
            tags: Vec::new(),
        };
        let mut evaluator = GenericEvaluator::new_from_raw_params(
            [source_call.clone()],
            std::slice::from_ref(&scale),
            &function_map,
            vec![source_entry.clone()],
            OptimizationSettings::default(),
            None,
            &EvaluatorSettings::default(),
        )
        .unwrap();
        for value in [1.0, -2.0] {
            let input = [Complex::new_re(F(value))];
            assert_eq!(
                <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&input),
                Complex::new_re(F(value + 1.0)),
            );
        }

        let encoded = bincode::encode_to_vec(&evaluator, bincode::config::standard()).unwrap();
        let mut state = Vec::new();
        State::export(&mut state).unwrap();
        let state_map = State::import(&mut Cursor::new(state), None).unwrap();
        let model = Model::empty("test");
        let (mut decoded, _): (GenericEvaluator, _) = bincode::decode_from_slice_with_context(
            &encoded,
            bincode::config::standard(),
            GammaLoopContextContainer {
                state_map: &state_map,
                model: &Arc::new(model.clone()),
            },
        )
        .unwrap();

        for value in [1.0, -2.0] {
            let input = [Complex::new_re(F(value))];
            assert_eq!(
                <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut decoded)(&input),
                Complex::new_re(F(value + 1.0)),
            );
        }

        // Argument substitution cannot introduce an absent symbol, but a custom
        // normalizer can introduce M when a formal argument becomes concrete.
        // Reachable bodies can also cancel M during substitution. Neither case
        // changes the registered M input, including for an evaluator with only
        // an unrelated M-bearing shared function body.
        let mut independent = GenericEvaluator::new_from_raw_params(
            [Atom::num(1)],
            std::slice::from_ref(&scale),
            &function_map,
            vec![source_entry],
            OptimizationSettings::default(),
            None,
            &EvaluatorSettings::default(),
        )
        .unwrap();
        for value in [1.0, -2.0] {
            let input = [Complex::new_re(F(value))];
            assert_eq!(
                <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut independent)(&input),
                Complex::new_re(F(1.0)),
            );
        }
    }

    #[test]
    fn evaluator_treats_vakint_imaginary_symbol_as_exact_constant() {
        test_initialise().unwrap();
        for (index, symbolic_i) in [
            Atom::var(vakint::symbols::S.cmplx_i),
            Atom::var(symbol!("symbolica::𝑖")),
        ]
        .into_iter()
        .enumerate()
        {
            let source_symbol = symbol!(&format!("evaluator_test::imaginary_source_{index}"));
            let source_call = FunctionBuilder::new(source_symbol).finish();
            let mut function_map = FunctionMap::default();
            function_map
                .add_function(
                    source_symbol,
                    Vec::<Indeterminate>::new(),
                    symbolic_i.clone(),
                )
                .unwrap();

            let mut evaluator = GenericEvaluator::new_from_raw_params(
                [symbolic_i + source_call],
                &[],
                &function_map,
                vec![],
                OptimizationSettings::default(),
                None,
                &EvaluatorSettings::default(),
            )
            .unwrap();
            let actual = <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[]);

            assert_eq!(actual, Complex::new(F(0.0), F(2.0)));
        }
    }

    #[test]
    fn shared_scalar_factors_preserve_exact_expression_and_existing_aliases() {
        test_initialise().unwrap();
        let x = parse_lit!(evaluator_test::shared_factor_x);
        let factor = (&x + 2).pow(-3);
        let old = function!(symbol!("evaluator_test::existing_factor_alias"));
        let source =
            Atom::add_many((0..32).map(|i| OrientationID(i).atom() * &factor * (&x + i + &old)));
        let mut input = AliasedAtom::from(source.clone());
        input.register_alias(old.clone(), &x + 7);
        let expected = input.clone().into_inner();
        let input_bytes = input.get_byte_size();
        let shared = EvaluatorStack::share_scalar_factors(input, &ParamBuilder::new_empty());
        assert!(shared.get_aliases().len() > 1);
        assert!(shared.get_byte_size() < input_bytes);
        assert_eq!(shared.get_aliases()[&old], &x + 7);
        assert!(shared.get_root().contains_symbol(OrientationID::symbol()));
        assert!(
            shared
                .get_aliases()
                .values()
                .all(|body| { !body.contains_symbol(OrientationID::symbol()) })
        );
        assert_eq!(shared.into_inner(), expected);
    }

    #[test]
    fn shared_scalar_factors_preserve_parameter_tag_and_alias_keys() {
        test_initialise().unwrap();
        let x = parse_lit!(evaluator_test::shared_key_x);
        let y = parse_lit!(evaluator_test::shared_key_y);
        let key = Atom::add_many((1..=8).map(|power| x.pow(power))).pow(-1);
        let free = Atom::add_many((1..=8).map(|power| y.pow(power))).pow(-1);
        let head = symbol!("evaluator_test::shared_key_function");
        let call = function!(head, &key);
        let source = Atom::add_many(
            (1..=4).map(|i| (&x + i) * call.pow(2) + (&y + i) * &key + (&x + &y + i) * &free),
        );
        for mode in 0..5 {
            let mut builder = ParamBuilder::new_empty();
            let mut input = AliasedAtom::from(source.clone());
            let mut params = vec![x.clone(), y.clone()];
            match mode {
                0 => {
                    // Atomic parameters take precedence over functions with the
                    // same head. Its catalog declares an ordinary argument.
                    params.push(call.clone());
                    builder
                        .add_function(
                            head,
                            vec![symbol!("evaluator_test::shared_key_formal")],
                            Atom::num(99),
                        )
                        .unwrap();
                }
                1 => builder
                    .add_tagged_function(
                        head,
                        vec![key.clone()],
                        String::new(),
                        Vec::<Indeterminate>::new(),
                        Atom::num(7),
                    )
                    .unwrap(),
                2 => builder
                    .fn_map
                    .add_tagged_function(
                        head,
                        vec![key.clone()],
                        Vec::<Indeterminate>::new(),
                        Atom::num(7),
                    )
                    .unwrap(),
                3 => input.register_alias(call.clone(), Atom::num(7)),
                4 => builder
                    .add_function(
                        head,
                        vec![symbol!("evaluator_test::shared_key_ordinary_argument")],
                        Atom::num(7),
                    )
                    .unwrap(),
                _ => unreachable!(),
            }
            builder.pairs.additional_params = params.iter().cloned().collect();
            let expected = input.clone().into_inner();
            let shared = EvaluatorStack::share_scalar_factors(input, &builder);
            assert!(shared.get_aliases().values().any(|body| body == &free));
            assert_eq!(shared.clone().into_inner(), expected);
            if mode == 3 {
                assert_eq!(shared.get_aliases()[&call], Atom::num(7));
            }
            if mode == 4 {
                assert!(
                    shared
                        .get_aliases()
                        .values()
                        .any(|body| body == &call.pow(2))
                );
            }
            let settings = EvaluatorSettings {
                do_fn_map_replacements: false,
                ..Default::default()
            };
            let mut evaluator = GenericEvaluator::new_from_raw_params(
                [shared],
                &params,
                &builder.fn_map,
                builder.reps.clone(),
                settings.optimization_settings(),
                None,
                &settings,
            )
            .unwrap();
            let mut values = vec![Complex::new_re(F(1.0)); params.len()];
            if mode == 0 {
                values[2] = Complex::new_re(F(7.0));
            }
            assert_eq!(
                <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&values),
                Complex::new_re(F(690.0)),
                "mode={mode}",
            );
        }
    }

    #[test]
    fn shared_scalar_factors_remain_lazy_in_independent_branches() {
        test_initialise().unwrap();
        let q = parse_lit!(evaluator_test::shared_singular_q);
        let r = parse_lit!(evaluator_test::shared_singular_r);
        let key = Atom::var(GS.residue_map_id);
        let inverse = Atom::add_many((1..=8).map(|power| q.pow(power))).pow(-1);
        let source = Symbol::IF.call_args([&key - 4, Atom::Zero, inverse.clone()])
            + Symbol::IF.call_args([&key - 9, Atom::Zero, (&r + 1) * &inverse])
            + Symbol::IF.call_args([&key - 17, Atom::Zero, Atom::num(5)]);
        let shared =
            EvaluatorStack::share_scalar_factors(source.into(), &ParamBuilder::new_empty());
        assert!(shared.get_aliases().values().any(|body| body == &inverse));
        assert!(shared.get_root().contains_symbol(Symbol::IF));
        let collected = shared.map_root(|root| GS.collect_orientation_if(root));
        let mut evaluator = GenericEvaluator::new_from_raw_params(
            [collected],
            &[key, q, r],
            &FunctionMap::default(),
            vec![],
            OptimizationSettings::default(),
            None,
            &EvaluatorSettings::default(),
        )
        .unwrap();
        for jit_direct_translation in [None, Some(false), Some(true)] {
            if let Some(jit_direct_translation) = jit_direct_translation {
                evaluator
                    .activate_symjit(&CompilationOptionsSnapshot {
                        optimization_level: CompilationOptimizationLevel::O2,
                        jit_direct_translation,
                        ..Default::default()
                    })
                    .unwrap();
            }
            for (inputs, expected) in [
                ([4.0, 1.0, 0.0], 0.125),
                ([9.0, 1.0, 3.0], 0.5),
                ([17.0, 0.0, 0.0], 5.0),
                ([23.0, 0.0, 0.0], 0.0),
            ] {
                let actual = <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(
                    &inputs.map(|value| Complex::new_re(F(value))),
                );
                assert_eq!(
                    actual,
                    Complex::new_re(F(expected)),
                    "jit_direct_translation={jit_direct_translation:?}, inputs={inputs:?}"
                );
            }
        }
    }

    #[test]
    fn shared_scalar_factors_inside_alias_dag_remain_lazy_and_idempotent() {
        test_initialise().unwrap();
        let q = parse_lit!(evaluator_test::shared_dag_q);
        let r = parse_lit!(evaluator_test::shared_dag_r);
        let key = Atom::var(GS.residue_map_id);
        let inverse = Atom::add_many((1..=8).map(|power| q.pow(power))).pow(-1);
        let old_a = function!(symbol!("evaluator_test::shared_dag_a"));
        let old_b = function!(symbol!("evaluator_test::shared_dag_b"));
        let outer = function!(symbol!("evaluator_test::shared_dag_outer"));
        let source = Symbol::IF.call_args([&key - 4, Atom::Zero, old_a.clone()])
            + Symbol::IF.call_args([&key - 9, Atom::Zero, old_b.clone()])
            + Symbol::IF.call_args([&key - 17, Atom::Zero, Atom::num(5)]);
        let mut input = AliasedAtom::from(outer.clone());
        input.register_alias(outer.clone(), source.clone());
        input.register_alias(old_a.clone(), inverse.clone());
        input.register_alias(old_b.clone(), &old_a + &r * &inverse);
        let expected = input.clone().into_inner();
        let input_bytes = input.get_byte_size();
        let builder = ParamBuilder::new_empty();
        let shared = EvaluatorStack::share_scalar_factors(input, &builder);
        assert_eq!(shared.get_aliases().len(), 4);
        assert!(shared.get_byte_size() < input_bytes);
        assert_eq!(shared.get_root(), &outer);
        assert_eq!(shared.get_aliases()[&outer], source);
        let factor_alias = &shared.get_aliases()[&old_a];
        assert_eq!(shared.get_aliases()[factor_alias], inverse);
        assert_eq!(shared.get_aliases()[&old_b], &old_a + &r * factor_alias);
        assert_eq!(shared.clone().into_inner(), expected);
        let repeated = EvaluatorStack::share_scalar_factors(shared.clone(), &builder);
        assert_eq!(repeated.get_root(), shared.get_root());
        assert_eq!(repeated.get_aliases(), shared.get_aliases());
        let mut evaluator = GenericEvaluator::new_from_raw_params(
            [shared],
            &[key, q, r],
            &FunctionMap::default(),
            vec![],
            OptimizationSettings::default(),
            None,
            &EvaluatorSettings::default(),
        )
        .unwrap();
        for jit_direct_translation in [None, Some(false), Some(true)] {
            if let Some(jit_direct_translation) = jit_direct_translation {
                evaluator
                    .activate_symjit(&CompilationOptionsSnapshot {
                        optimization_level: CompilationOptimizationLevel::O2,
                        jit_direct_translation,
                        ..Default::default()
                    })
                    .unwrap();
            }
            for (inputs, expected) in [
                ([4.0, 1.0, 0.0], 0.125),
                ([9.0, 1.0, 3.0], 0.5),
                ([17.0, 0.0, 0.0], 5.0),
                ([23.0, 0.0, 0.0], 0.0),
            ] {
                let actual = <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(
                    &inputs.map(|value| Complex::new_re(F(value))),
                );
                assert_eq!(
                    actual,
                    Complex::new_re(F(expected)),
                    "jit_direct_translation={jit_direct_translation:?}, inputs={inputs:?}"
                );
            }
        }
    }

    #[test]
    fn collected_residue_map_guards_preserve_lazy_values() {
        test_initialise().unwrap();
        let q = parse_lit!(evaluator_test::collected_guard_q);
        let r = parse_lit!(evaluator_test::collected_guard_r);
        let key = Atom::var(GS.residue_map_id);
        let alias = function!(symbol!("evaluator_test::collected_guard_alias"));
        for retained in [false, true] {
            let inverse = if retained { alias.clone() } else { q.pow(-1) };
            let source = Symbol::IF.call_args([&key - 4, Atom::Zero, inverse.clone()])
                + Symbol::IF.call_args([&key - 4, Atom::Zero, inverse.pow(2)])
                + Symbol::IF.call_args([&key - 9, Atom::Zero, r.pow(-1)]);
            let mut source = AliasedAtom::from(source);
            if retained {
                source.register_alias(alias.clone(), q.pow(-1));
            }
            let collected =
                EvaluatorStack::share_scalar_factors(source, &ParamBuilder::new_empty())
                    .map_root(|root| GS.collect_orientation_if(root));
            let mut evaluator = GenericEvaluator::new_from_raw_params(
                [collected],
                &[key.clone(), q.clone(), r.clone()],
                &FunctionMap::default(),
                vec![],
                OptimizationSettings::default(),
                None,
                &EvaluatorSettings::default(),
            )
            .unwrap();
            for jit_direct_translation in [None, Some(false), Some(true)] {
                if let Some(jit_direct_translation) = jit_direct_translation {
                    evaluator
                        .activate_symjit(&CompilationOptionsSnapshot {
                            optimization_level: CompilationOptimizationLevel::O2,
                            jit_direct_translation,
                            ..Default::default()
                        })
                        .unwrap();
                } else {
                    evaluator.activate_eager();
                }
                for (inputs, expected) in [
                    ([4.0, 2.0, 0.0], 0.75),
                    ([9.0, 0.0, 2.0], 0.5),
                    ([17.0, 0.0, 0.0], 0.0),
                ] {
                    let actual =
                        <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(
                            &inputs.map(|value| Complex::new_re(F(value))),
                        );
                    assert_eq!(
                        actual,
                        Complex::new_re(F(expected)),
                        "retained={retained}, jit_direct_translation={jit_direct_translation:?}, inputs={inputs:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn symjit_preserves_independently_guarded_function_results() {
        test_initialise().unwrap();
        let q = parse_lit!(evaluator_test::cached_power_q);
        let s = parse_lit!(evaluator_test::cached_power_s);
        let t = parse_lit!(evaluator_test::cached_power_t);
        let power = q.pow(parse_lit!(-1 / 2));
        let sources = [s.clone(), t.clone()]
            .map(|guard| Symbol::IF.call_args([guard, power.clone(), Atom::Zero]));
        let mut evaluator = GenericEvaluator::new_from_raw_params(
            sources,
            &[q, s, t],
            &FunctionMap::default(),
            vec![],
            OptimizationSettings::default(),
            None,
            &EvaluatorSettings::default(),
        )
        .unwrap();
        for compilation in [
            None,
            Some((CompilationOptimizationLevel::O0, false)),
            Some((CompilationOptimizationLevel::O0, true)),
            Some((CompilationOptimizationLevel::O2, false)),
            Some((CompilationOptimizationLevel::O2, true)),
        ] {
            if let Some((optimization_level, jit_direct_translation)) = compilation {
                evaluator
                    .activate_symjit(&CompilationOptionsSnapshot {
                        optimization_level,
                        jit_direct_translation,
                        ..Default::default()
                    })
                    .unwrap();
            } else {
                evaluator.activate_eager();
            }
            for (q, expected_power) in [
                (Complex::new_re(F(4.0)), (0.5, 0.0)),
                (Complex::new(F(0.0), F(2.0)), (0.5, -0.5)),
            ] {
                // The second guard must work when the first call never ran,
                // and when both calls ran but the shared result was reused.
                for guards in [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0], [1.0, 1.0]] {
                    let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&[
                        q,
                        Complex::new_re(F(guards[0])),
                        Complex::new_re(F(guards[1])),
                    ]);
                    assert_eq!(actual.len(), 2);
                    for (actual, guard) in actual.into_iter().zip(guards) {
                        let actual = actual.unwrap_real();
                        let expected = if guard == 0.0 {
                            (0.0, 0.0)
                        } else {
                            expected_power
                        };
                        let difference = (actual.re.0 - expected.0).hypot(actual.im.0 - expected.1);
                        let scale = actual
                            .re
                            .0
                            .hypot(actual.im.0)
                            .max(expected.0.hypot(expected.1));
                        assert!(actual.re.0.is_finite() && actual.im.0.is_finite());
                        assert!(
                            difference <= 1e-12 * scale,
                            "compilation={compilation:?}, q={q:?}, guards={guards:?}, actual={actual:?}, expected={expected:?}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn symjit_direct_translation_survives_reload() {
        use crate::settings::global::GammaloopCompileOptions;

        test_initialise().unwrap();
        let parameter = Atom::var(symbol!("jit_direct_translation_parameter"));
        for jit_direct_translation in [true, false] {
            let settings = EvaluatorSettings {
                compile: true,
                ..Default::default()
            };
            let compilation = GammaloopCompileOptions {
                jit_direct_translation,
                ..Default::default()
            }
            .frozen_mode(&settings);
            let evaluator = GenericEvaluator::new_from_raw_params(
                [&parameter * &parameter + Atom::num(3)],
                std::slice::from_ref(&parameter),
                &FunctionMap::default(),
                vec![],
                settings.optimization_settings(),
                None,
                &settings,
            )
            .unwrap();
            let encoded =
                bincode::encode_to_vec((&evaluator, &compilation), bincode::config::standard())
                    .unwrap();
            let mut state = Vec::new();
            State::export(&mut state).unwrap();
            let state_map = State::import(&mut Cursor::new(state), None).unwrap();
            let model = Model::empty("evaluator_fixture");
            let ((mut decoded, decoded_compilation), _): (
                (GenericEvaluator, FrozenCompilationMode),
                _,
            ) = bincode::decode_from_slice_with_context(
                &encoded,
                bincode::config::standard(),
                GammaLoopContextContainer {
                    state_map: &state_map,
                    model: &Arc::new(model.clone()),
                },
            )
            .unwrap();
            assert_eq!(decoded_compilation, compilation);
            let FrozenCompilationMode::Symjit(options) = decoded_compilation else {
                panic!("expected frozen JIT compilation settings");
            };
            decoded.activate_symjit(&options).unwrap();
            assert_eq!(decoded.active_f64_backend(), ActiveF64Backend::Symjit);
            // Symbolica serializes the compiled instance as (external functions,
            // IR, settings); inspect those settings to test actual forwarding.
            let compiled = serde_json::to_value(&decoded.symjit_f64.as_ref().unwrap().0).unwrap();
            assert_eq!(
                compiled[2]["direct_translation"].as_bool(),
                Some(jit_direct_translation)
            );
            let actual = <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut decoded)(&[
                Complex::new(F(2.0), F(1.0)),
            ]);
            assert_eq!(actual, Complex::new(F(6.0), F(4.0)));
        }
    }

    #[test]
    fn symjit_resolves_builtin_constant_slots() {
        test_initialise().unwrap();
        let pi = Atom::var(Symbol::PI);
        for (source, expected) in [
            (pi.clone(), std::f64::consts::PI),
            (pi.pow(-3), std::f64::consts::PI.powi(-3)),
        ] {
            let mut evaluator = GenericEvaluator::new_from_raw_params(
                [source],
                &[],
                &FunctionMap::default(),
                vec![],
                OptimizationSettings::default(),
                None,
                &EvaluatorSettings::default(),
            )
            .unwrap();
            evaluator.activate_eager();
            let eager = scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(
                &mut evaluator,
            )(&[]));
            for jit_direct_translation in [false, true] {
                for level in [
                    CompilationOptimizationLevel::O0,
                    CompilationOptimizationLevel::O3,
                ] {
                    evaluator
                        .activate_symjit(&CompilationOptionsSnapshot {
                            optimization_level: level,
                            jit_direct_translation,
                            ..Default::default()
                        })
                        .unwrap();
                    let jit = scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(
                        &mut evaluator,
                    )(&[]));
                    for actual in [eager, jit] {
                        assert!(actual.re.0.is_finite() && actual.im.0.is_finite());
                        assert!(
                            (actual.re.0 - expected).abs() <= 4.0 * f64::EPSILON * expected.abs(),
                            "level={level}, jit_direct_translation={jit_direct_translation}, actual={actual:?}, expected={expected}"
                        );
                        assert_eq!(actual.im.0, 0.0);
                    }
                }
            }
        }
    }

    #[test]
    fn cross_evaluator_family_cache_reuses_contracted_families_and_preserves_values() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::cached_family");
        let s = Atom::var(symbol!("evaluator_test::cached_s"));
        let x = Atom::var(symbol!("evaluator_test::cached_x"));
        let m1 = parse_lit!(spenso::mink(4, 101));
        let m2 = parse_lit!(spenso::mink(4, 102));
        let g = function!(spenso::network::library::symbolic::ETS.metric, &m1, &m2);
        let def = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0, s.clone()),
                rhs: &g * (&s * &x + 3 * &x.pow(2)),
                tags: vec![Atom::num(0)],
                args: vec![Indeterminate::try_from(s.clone()).unwrap()],
            })
            .unwrap(),
        );
        let root_a: Atom = &g * (function!(family, 0, 1) + 2 * function!(family, 0, -1));
        let root_b: Atom = &g * (3 * function!(family, 0, 1) - function!(family, 0, -1));
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let mut cache = PreparedNumeratorFamilyCache::default();
        let (atoms_a, prep_a) = EvaluatorStack::preprocess_numerator_families_with_cache(
            std::slice::from_ref(&root_a),
            &builder,
            std::slice::from_ref(&def),
            &settings,
            symbol!("evaluator_test::cached_scalar_a"),
            InliningPolicy::Always,
            Some(&mut cache),
        )
        .unwrap();
        assert_eq!(cache.misses, 1);
        assert_eq!(cache.hits, 0);
        let (atoms_b, prep_b) = EvaluatorStack::preprocess_numerator_families_with_cache(
            std::slice::from_ref(&root_b),
            &builder,
            std::slice::from_ref(&def),
            &settings,
            symbol!("evaluator_test::cached_scalar_b"),
            InliningPolicy::Always,
            Some(&mut cache),
        )
        .unwrap();
        assert_eq!(cache.misses, 1);
        assert_eq!(cache.hits, 1);
        let mut eval_a = GenericEvaluator::new_from_builder(
            atoms_a,
            &prep_a,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let mut eval_b = GenericEvaluator::new_from_builder(
            atoms_b,
            &prep_b,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let xv = 2.5f64;
        let va = scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(&mut eval_a)(
            &[Complex::new_re(F(xv))],
        ));
        let vb = scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(&mut eval_b)(
            &[Complex::new_re(F(xv))],
        ));
        // g_{mu nu} g^{mu nu} = 4.
        // root_a = 4 * ((x + 3x^2) + 2*(-x + 3x^2)) = 4 * (-x + 9x^2)
        // root_b = 4 * (3*(x + 3x^2) - (-x + 3x^2)) = 4 * (4x + 6x^2)
        let exp_a = 4.0 * (-xv + 9.0 * xv * xv);
        let exp_b = 4.0 * (4.0 * xv + 6.0 * xv * xv);
        assert!((va.re.0 - exp_a).abs() < 1e-12);
        assert!((vb.re.0 - exp_b).abs() < 1e-12);
    }

    /// Closed family `(s1 + pad) g_{mu nu} (s2 + 2 pad) g^{nu mu}` whose two
    /// Lorentz-bridged factors each depend on one sign formal.
    struct FormalSupportFixture {
        family: Symbol,
        s1: Atom,
        s2: Atom,
        x: Atom,
        definition: Arc<NumeratorDefinition>,
    }

    impl FormalSupportFixture {
        fn new() -> Self {
            let family = symbol!("evaluator_test::formal_support_family");
            let s1 = Atom::var(symbol!("evaluator_test::formal_support_s1"));
            let s2 = Atom::var(symbol!("evaluator_test::formal_support_s2"));
            let x = Atom::var(symbol!("evaluator_test::formal_support_x"));
            let mu = parse_lit!(spenso::mink(4, 301));
            let nu = parse_lit!(spenso::mink(4, 302));
            let metric = spenso::network::library::symbolic::ETS.metric;
            let pad = (1..=80).fold(Atom::Zero, |acc, k| acc + x.pow(k));
            let first = &s1 * function!(metric, &mu, &nu) + &pad * function!(metric, &mu, &nu);
            let second = &s2 * function!(metric, &nu, &mu) + 2 * &pad * function!(metric, &nu, &mu);
            // Class bodies this large stay separate families after combination.
            for factor in [&first, &second] {
                let bytes = factor.as_view().get_byte_size();
                assert!(
                    bytes >= OPEN_FAMILY_KEEP_SEPARATE_MIN_BYTES,
                    "factor bytes = {bytes}"
                );
            }
            let definition = Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 0, s1.clone(), s2.clone()),
                    rhs: first * second,
                    tags: vec![Atom::num(0)],
                    args: vec![
                        Indeterminate::try_from(s1.clone()).unwrap(),
                        Indeterminate::try_from(s2.clone()).unwrap(),
                    ],
                })
                .unwrap(),
            );
            Self {
                family,
                s1,
                s2,
                x,
                definition,
            }
        }

        /// Weighted sum of family calls over the Cartesian product of rows.
        fn root(&self, first_rows: &[i64], second_rows: &[i64]) -> Atom {
            let mut root = Atom::Zero;
            let mut weight = 1;
            for &a in first_rows {
                for &b in second_rows {
                    root += Atom::num(weight) * function!(self.family, 0, a, b);
                    weight += 1;
                }
            }
            root
        }

        fn expected(&self, first_rows: &[i64], second_rows: &[i64], x: f64) -> f64 {
            let mut expected = 0.0;
            let mut weight = 1.0;
            for &a in first_rows {
                for &b in second_rows {
                    expected += weight * Self::call_value(a, b, x);
                    weight += 1.0;
                }
            }
            expected
        }

        fn call(&self, a: i64, b: i64) -> Atom {
            function!(self.family, 0, a, b)
        }

        fn call_value(a: i64, b: i64, x: f64) -> f64 {
            let pad = (1..=80).map(|k| x.powi(k)).sum::<f64>();
            4.0 * (a as f64 + pad) * (b as f64 + 2.0 * pad)
        }

        /// Value of `root` after preprocessing the family under `rule`.
        fn evaluate(&self, root: &Atom, rule: NumeratorFamilySplit, x: f64) -> f64 {
            let settings = EvaluatorSettings {
                numerator_family_split: rule,
                ..Default::default()
            };
            let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
                std::slice::from_ref(root),
                &self.builder(),
                std::slice::from_ref(&self.definition),
                &settings,
                symbol!("evaluator_test::formal_support_evaluated_scalar"),
                InliningPolicy::Always,
            )
            .unwrap();
            let mut evaluator = GenericEvaluator::new_from_builder(
                atoms,
                &prepared,
                None,
                settings.optimization_settings(),
                &settings,
            )
            .unwrap();
            <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[
                Complex::new_re(F(x)),
            ])
            .re
            .0
        }

        fn builder(&self) -> ParamBuilder {
            let mut builder = ParamBuilder::new_empty();
            builder.pairs.additional_params = [self.x.clone()].into_iter().collect();
            builder.pairs.update_ranges();
            builder
        }

        fn split(
            &self,
            root: &Atom,
            rule: NumeratorFamilySplit,
            formal_support_symbol: Symbol,
        ) -> (Vec<Atom>, Vec<Arc<NumeratorDefinition>>) {
            let mut families = HashMap::from([((self.family, vec![Atom::num(0)]), 0)]);
            let mut tag_counts = HashMap::from([(self.family, 1)]);
            EvaluatorStack::factor_disconnected_tensor_families(
                vec![root.clone()],
                std::slice::from_ref(&self.definition),
                &self.builder(),
                &mut families,
                &mut tag_counts,
                symbol!("evaluator_test::formal_support_split_factored"),
                rule,
                formal_support_symbol,
            )
            .unwrap()
        }
    }

    fn term_count(atom: &Atom) -> usize {
        match atom.as_view() {
            AtomView::Add(add) => add.get_nargs(),
            _ => 1,
        }
    }

    #[test]
    fn formal_support_split_reproduces_family_body_with_complete_class_signatures() {
        test_initialise().unwrap();
        let fixture = FormalSupportFixture::new();
        let head = symbol!("evaluator_test::formal_support_classes");
        let rows = [-1, 1, 2];
        let root = fixture.root(&rows, &rows);
        let (atoms, definitions) = fixture.split(&root, NumeratorFamilySplit::FormalSupport, head);

        // Obligation 2: each class lists exactly the formals of its body.
        let classes = &definitions[1..];
        assert_eq!(classes.len(), 2);
        let mut signatures = classes
            .iter()
            .map(|class| {
                assert_eq!(class.lhs.as_fun_view().unwrap().get_symbol(), head);
                assert_eq!(class.inlining, InliningPolicy::Always);
                let formals = class
                    .args
                    .iter()
                    .cloned()
                    .map(Atom::from)
                    .collect::<Vec<_>>();
                for formal in [&fixture.s1, &fixture.s2] {
                    assert_eq!(
                        formals.contains(formal),
                        class.rhs.expression().contains(formal)
                    );
                }
                formals
            })
            .collect::<Vec<_>>();
        signatures.sort();
        let mut expected_signatures = vec![vec![fixture.s1.clone()], vec![fixture.s2.clone()]];
        expected_signatures.sort();
        assert_eq!(signatures, expected_signatures);

        // Obligation 3: the rewritten root keeps one term per family call.
        assert_eq!(atoms.len(), 1);
        assert_eq!(term_count(&atoms[0]), term_count(&root));

        // Obligation 1: substituting the class bodies restores the original body.
        let substitute = |atom: &Atom, definitions: &[Arc<NumeratorDefinition>]| {
            atom.replace_map(|view, _, out| {
                let AtomView::Fun(call) = view else {
                    return;
                };
                let Some(definition) = definitions.iter().find(|definition| {
                    let lhs = definition.lhs.as_fun_view().unwrap();
                    lhs.get_symbol() == call.get_symbol()
                        && definition
                            .tags
                            .iter()
                            .zip(call.iter())
                            .all(|(tag, arg)| tag.as_view() == arg)
                }) else {
                    return;
                };
                **out = definition.rhs.expression().replace_multiple(
                    definition
                        .args
                        .iter()
                        .cloned()
                        .map(Atom::from)
                        .zip(call.iter().skip(definition.tags.len()))
                        .map(|(formal, arg)| Replacement::new(formal.to_pattern(), arg.to_owned())),
                );
            })
        };
        // The bridges are fresh dummies; restore the names they replaced.
        let mut bridges = classes[0]
            .rhs
            .structure()
            .logical_slots()
            .into_iter()
            .map(|slot| slot.to_atom())
            .collect::<Vec<_>>();
        bridges.sort();
        assert_eq!(bridges.len(), 2);
        let restored = substitute(&atoms[0], classes).replace_multiple(
            bridges
                .iter()
                .zip([301, 302].map(|id| function!(symbol!("spenso::mink"), 4, id)))
                .map(|(fresh, original)| Replacement::new(fresh.to_pattern(), original)),
        );
        assert_eq!(
            restored.expand(),
            substitute(&root, std::slice::from_ref(&fixture.definition)).expand()
        );
    }

    #[test]
    fn formal_support_split_requires_fewer_projected_calls_and_explicit_setting() {
        test_initialise().unwrap();
        let fixture = FormalSupportFixture::new();
        let head = symbol!("evaluator_test::formal_support_guarded_classes");
        // Two rows per formal project to 2 + 2 class calls: no fewer than 4 joint calls.
        let root = fixture.root(&[-1, 1], &[-1, 1]);
        let (atoms, definitions) = fixture.split(&root, NumeratorFamilySplit::FormalSupport, head);
        assert_eq!(definitions.len(), 1);
        assert_eq!(atoms, vec![root]);

        let root = fixture.root(&[-1, 1, 2], &[-1, 1, 2]);
        let (atoms, definitions) = fixture.split(&root, NumeratorFamilySplit::InterfaceSize, head);
        assert_eq!(definitions.len(), 1);
        assert_eq!(atoms, vec![root]);
    }

    /// The bridges of two families built from one parent graph reuse its edge
    /// indices, as a UV counterterm and its cograph do.
    #[test]
    fn formal_support_split_freshens_bridges_shared_with_other_families_and_callers() {
        test_initialise().unwrap();
        let fixture = FormalSupportFixture::new();
        let twin = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(fixture.family, 1, fixture.s1.clone(), fixture.s2.clone()),
                rhs: fixture.definition.rhs.expression().clone(),
                tags: vec![Atom::num(1)],
                args: fixture.definition.args.clone(),
            })
            .unwrap(),
        );
        let definitions = [fixture.definition.clone(), twin];
        let [mu, nu] = [301, 302].map(|id| function!(symbol!("spenso::mink"), 4, id));
        let metric = spenso::network::library::symbolic::ETS.metric;
        // A caller contraction over the very indices that bridge both families.
        let caller = function!(metric, &mu, &nu) * function!(metric, &nu, &mu);
        let rows = [-1, 1, 2];
        let xv = 0.5;
        let mut root = Atom::Zero;
        let mut expected = 0.0;
        for a in rows {
            for b in rows {
                let weight = 2 * a + 3 * b + 7;
                root += Atom::num(weight)
                    * &caller
                    * function!(fixture.family, 0, a, b)
                    * function!(fixture.family, 1, b, a);
                expected += 4.0
                    * weight as f64
                    * FormalSupportFixture::call_value(a, b, xv)
                    * FormalSupportFixture::call_value(b, a, xv);
            }
        }

        let head = symbol!("evaluator_test::formal_support_fresh_classes");
        let mut families = HashMap::from([
            ((fixture.family, vec![Atom::num(0)]), 0),
            ((fixture.family, vec![Atom::num(1)]), 1),
        ]);
        let mut tag_counts = HashMap::from([(fixture.family, 1)]);
        let (_, split) = EvaluatorStack::factor_disconnected_tensor_families(
            vec![root.clone()],
            &definitions,
            &fixture.builder(),
            &mut families,
            &mut tag_counts,
            symbol!("evaluator_test::formal_support_fresh_factored"),
            NumeratorFamilySplit::FormalSupport,
            head,
        )
        .unwrap();
        // Both families split, and no bridge keeps a name known elsewhere.
        let ports = |classes: &[Arc<NumeratorDefinition>]| {
            classes
                .iter()
                .flat_map(|class| class.rhs.structure().logical_slots())
                .map(|slot| slot.to_atom())
                .collect::<HashSet<_>>()
        };
        assert_eq!(split.len(), 6);
        let (first, second) = (ports(&split[2..4]), ports(&split[4..6]));
        assert_eq!((first.len(), second.len()), (2, 2));
        assert!(first.is_disjoint(&second));
        assert!(
            [&mu, &nu]
                .iter()
                .all(|slot| !first.contains(*slot) && !second.contains(*slot))
        );

        let settings = EvaluatorSettings {
            numerator_family_split: NumeratorFamilySplit::FormalSupport,
            ..Default::default()
        };
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[root],
            &fixture.builder(),
            &definitions,
            &settings,
            symbol!("evaluator_test::formal_support_fresh_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let actual = <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[
            Complex::new_re(F(xv)),
        ])
        .re
        .0;
        assert!(
            (actual - expected).abs() <= 1e-12 * expected.abs(),
            "actual={actual}, expected={expected}"
        );
    }

    #[test]
    fn formal_support_split_is_blocked_by_calls_in_two_factors_of_a_product() {
        test_initialise().unwrap();
        let fixture = FormalSupportFixture::new();
        let head = symbol!("evaluator_test::formal_support_self_product_classes");
        let rows = [-1, 1, 2];
        let accepted = fixture.root(&rows, &rows);
        let (_, definitions) = fixture.split(&accepted, NumeratorFamilySplit::FormalSupport, head);
        assert_eq!(definitions.len(), 3);

        // Both calls would contract the same bridge indices inside one product.
        let root = &accepted + fixture.call(1, 1) * (1 + fixture.call(-1, 1));
        let (atoms, definitions) = fixture.split(&root, NumeratorFamilySplit::FormalSupport, head);
        assert_eq!(definitions.len(), 1);
        assert_eq!(atoms, vec![root.clone()]);

        let x = 0.5;
        let expected = fixture.expected(&rows, &rows, x)
            + FormalSupportFixture::call_value(1, 1, x)
                * (1.0 + FormalSupportFixture::call_value(-1, 1, x));
        for rule in [
            NumeratorFamilySplit::InterfaceSize,
            NumeratorFamilySplit::FormalSupport,
        ] {
            let actual = fixture.evaluate(&root, rule, x);
            assert!(
                (actual - expected).abs() <= 1e-12 * expected.abs(),
                "{rule:?}: actual={actual}, expected={expected}"
            );
        }
    }

    #[test]
    fn formal_support_split_is_blocked_inside_conditionals_and_powers() {
        test_initialise().unwrap();
        let fixture = FormalSupportFixture::new();
        let head = symbol!("evaluator_test::formal_support_opaque_classes");
        let rows = [-1, 1, 2];
        let accepted = fixture.root(&rows, &rows);
        let conditional = Symbol::IF.call_args([fixture.x.clone(), fixture.call(1, 1), Atom::Zero]);
        // The tensor network contracts no bridge inside a conditional, and a
        // power repeats the bridges of its base.
        for opaque in [
            conditional.clone(),
            fixture.call(1, 1).pow(2),
            fixture.x.pow(fixture.call(1, 1)),
        ] {
            let root = &accepted + &opaque;
            let (atoms, definitions) =
                fixture.split(&root, NumeratorFamilySplit::FormalSupport, head);
            assert_eq!(definitions.len(), 1, "{opaque}");
            assert_eq!(atoms, vec![root], "{opaque}");
        }

        let root = &accepted + &conditional;
        let x = 0.5;
        let expected =
            fixture.expected(&rows, &rows, x) + FormalSupportFixture::call_value(1, 1, x);
        for rule in [
            NumeratorFamilySplit::InterfaceSize,
            NumeratorFamilySplit::FormalSupport,
        ] {
            let actual = fixture.evaluate(&root, rule, x);
            assert!(
                (actual - expected).abs() <= 1e-12 * expected.abs(),
                "{rule:?}: actual={actual}, expected={expected}"
            );
        }
    }

    #[test]
    fn formal_support_classes_keep_their_inlining_beside_an_equal_opaque_family() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::closed_classes_family");
        let s1 = Atom::var(symbol!("evaluator_test::closed_classes_s1"));
        let s2 = Atom::var(symbol!("evaluator_test::closed_classes_s2"));
        let x = Atom::var(symbol!("evaluator_test::closed_classes_x"));
        let g = |a: i64, b: i64| {
            function!(
                spenso::network::library::symbolic::ETS.metric,
                function!(symbol!("spenso::mink"), 4, a),
                function!(symbol!("spenso::mink"), 4, b)
            )
        };
        let pad = (1..=80).fold(Atom::Zero, |acc, k| acc + x.pow(k));
        // Two closed classes; the first equals the body of the opaque family 1.
        let first = (&s1 * g(501, 502) + &pad * g(501, 502)) * g(502, 501);
        let second = (&s2 * g(503, 504) + 2 * &pad * g(503, 504)) * g(504, 503);
        let definition = |tag: i64, rhs: Atom, args: &[&Atom]| {
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Never,
                    is_alias: false,
                    lhs: FunctionBuilder::new(family)
                        .add_arg(Atom::num(tag))
                        .add_args(args.iter().copied())
                        .finish(),
                    rhs,
                    tags: vec![Atom::num(tag)],
                    args: args
                        .iter()
                        .map(|arg| Indeterminate::try_from((*arg).clone()).unwrap())
                        .collect(),
                })
                .unwrap(),
            )
        };
        let definitions = [
            definition(0, &first * &second, &[&s1, &s2]),
            definition(1, first, &[&s1]),
        ];
        let rows = [-1i64, 1, 2];
        let mut root = Atom::Zero;
        for &a in &rows {
            for &b in &rows {
                root += Atom::num(a + 3 * b + 7) * function!(family, 0, a, b);
            }
            root += function!(family, 1, a);
        }
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings {
            numerator_family_split: NumeratorFamilySplit::FormalSupport,
            ..Default::default()
        };
        let (_, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[root],
            &builder,
            &definitions,
            &settings,
            symbol!("evaluator_test::closed_classes_scalar"),
            InliningPolicy::Never,
        )
        .unwrap();
        // The classes follow the two original families. Each class lowers its
        // own inlined body instead of rebinding the opaque family 1.
        let policies = |family_index: i64| {
            prepared
                .reps
                .iter()
                .filter(|rep| rep.tags.first() == Some(&Atom::num(family_index)))
                .map(|rep| rep.inlining)
                .collect::<Vec<_>>()
        };
        let reps = prepared
            .reps
            .iter()
            .map(|rep| format!("{:?} {:?}", rep.tags, rep.inlining))
            .collect::<Vec<_>>();
        assert!(
            !policies(1).is_empty()
                && policies(1)
                    .iter()
                    .all(|&policy| policy == InliningPolicy::Never),
            "{reps:#?}"
        );
        for class in [2, 3] {
            let class_policies = policies(class);
            assert!(
                !class_policies.is_empty()
                    && class_policies
                        .iter()
                        .all(|&policy| policy == InliningPolicy::Always),
                "class {class}: {reps:#?}"
            );
        }
    }

    #[test]
    fn formal_support_split_attaches_formal_free_block_through_metrics() {
        test_initialise().unwrap();
        let s1 = Atom::var(symbol!("evaluator_test::metric_bridge_s1"));
        let s2 = Atom::var(symbol!("evaluator_test::metric_bridge_s2"));
        let x = Atom::var(symbol!("evaluator_test::metric_bridge_x"));
        let mink = |id: i64| function!(symbol!("spenso::mink"), 4, id);
        let bis = |id: i64| function!(symbol!("spenso::bis"), 4, id);
        let g =
            |a: &Atom, b: &Atom| function!(spenso::network::library::symbolic::ETS.metric, a, b);
        let [m1, m2, k1, k2, i, j] = [401, 402, 403, 404, 405, 406].map(mink);
        let [b1, b2] = [411, 412].map(bis);
        let factors = [
            &s1 * g(&m1, &m2) + &x * g(&m1, &m2),
            &s2 * g(&m2, &m1) * g(&k1, &k2) + &x * g(&m2, &m1) * g(&k2, &k1),
            // A formal-free trace that reaches the s2 class only through the
            // two propagator metrics below.
            gamma_tensor(b1.clone(), b2.clone(), i.clone()),
            gamma_tensor(b2, b1, j.clone()),
            g(&i, &k1),
            g(&j, &k2),
        ];
        let views = factors.iter().map(Atom::as_view).collect::<Vec<_>>();
        let factor_slots = factors
            .iter()
            .map(|factor| {
                let mut slots = Vec::new();
                factor.as_view().visitor(&mut |part| {
                    if let Ok(slot) = Slot::<LibraryRep, AbstractIndex>::try_from(part) {
                        slots.push(slot);
                        false
                    } else {
                        true
                    }
                });
                slots
            })
            .collect::<Vec<_>>();
        let tensor_indices = (0..factors.len()).collect::<Vec<_>>();
        let formal_args = [s1, s2];
        let no_slots = HashSet::new();
        let split = FormalSupportFactors {
            factors: &views,
            factor_slots: &factor_slots,
            tensor_indices: &tensor_indices,
            formal_args: &formal_args,
            ports: &no_slots,
        }
        .split()
        .unwrap();

        // Attaching the trace to the s1 class would bridge it through both
        // metrics and exceed the class interface bound.
        assert!(split.bridge_metrics.is_empty());
        assert_eq!(split.bridge_components, 16);
        let trace_class = split
            .classes
            .iter()
            .position(|class| class.expression().contains_symbol(AGS.gamma))
            .unwrap();
        assert_eq!(split.class_formals[trace_class], vec![1]);
    }

    #[test]
    fn formal_support_split_preserves_values_in_double_and_quad_precision() {
        test_initialise().unwrap();
        let fixture = FormalSupportFixture::new();
        let rows = [-1, 1, 2];
        let root = fixture.root(&rows, &rows);
        let builder = fixture.builder();
        let xv = 0.5;
        let expected = fixture.expected(&rows, &rows, xv);
        for rule in [
            NumeratorFamilySplit::InterfaceSize,
            NumeratorFamilySplit::FormalSupport,
        ] {
            for inlining in [InliningPolicy::Never, InliningPolicy::Always] {
                let settings = EvaluatorSettings {
                    numerator_family_split: rule,
                    ..Default::default()
                };
                let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
                    std::slice::from_ref(&root),
                    &builder,
                    std::slice::from_ref(&fixture.definition),
                    &settings,
                    symbol!("evaluator_test::formal_support_scalar"),
                    inlining,
                )
                .unwrap();
                let mut evaluator = GenericEvaluator::new_from_builder(
                    atoms,
                    &prepared,
                    None,
                    settings.optimization_settings(),
                    &settings,
                )
                .unwrap();
                let double =
                    <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[
                        Complex::new_re(F(xv)),
                    ]);
                assert!(
                    (double.re.0 - expected).abs() <= 1e-12 * expected.abs(),
                    "{rule:?} {inlining:?}: actual={}, expected={expected}",
                    double.re.0
                );
                let quad =
                    <f128 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[
                        Complex::new_re(F::<f128>::from_f64(xv)),
                    ]);
                assert!(
                    (quad.re.to_f64() - expected).abs() <= 1e-12 * expected.abs(),
                    "{rule:?} {inlining:?}: quad={}, expected={expected}",
                    quad.re.to_f64()
                );
            }
        }
    }

    #[test]
    fn disconnected_four_bispinor_family_splits_into_independent_blocks_and_preserves_values() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::split_4bis_family");
        let s1 = Atom::var(symbol!("evaluator_test::split_s1"));
        let s2 = Atom::var(symbol!("evaluator_test::split_s2"));
        let x = Atom::var(symbol!("evaluator_test::split_x"));
        let b1 = parse_lit!(spenso::bis(4, 201));
        let b2 = parse_lit!(spenso::bis(4, 202));
        let b3 = parse_lit!(spenso::bis(4, 203));
        let b4 = parse_lit!(spenso::bis(4, 204));
        let g12 = function!(spenso::network::library::symbolic::ETS.metric, &b1, &b2);
        let g34 = function!(spenso::network::library::symbolic::ETS.metric, &b3, &b4);
        let pad = (1..=40).fold(Atom::Zero, |acc, k| acc + x.pow(k));
        // 4-bispinor (256-component) disconnected outer product: block1(s1) * block2(s2)
        let resnum_rhs = (&g12 * (&s1 + &pad)) * (&g34 * (&s2 + 2 * &pad));
        let se1_rhs = &g12 * (&s1 * &x + 1);
        let se2_rhs = &g34 * (&s2 * &x + 3);
        let definitions = vec![
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 0, s1.clone(), s2.clone()),
                    rhs: resnum_rhs,
                    tags: vec![Atom::num(0)],
                    args: vec![
                        Indeterminate::try_from(s1.clone()).unwrap(),
                        Indeterminate::try_from(s2.clone()).unwrap(),
                    ],
                })
                .unwrap(),
            ),
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 1, s1.clone()),
                    rhs: se1_rhs,
                    tags: vec![Atom::num(1)],
                    args: vec![Indeterminate::try_from(s1.clone()).unwrap()],
                })
                .unwrap(),
            ),
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 2, s2.clone()),
                    rhs: se2_rhs,
                    tags: vec![Atom::num(2)],
                    args: vec![Indeterminate::try_from(s2.clone()).unwrap()],
                })
                .unwrap(),
            ),
        ];
        let mut root = Atom::Zero;
        for a in [-1i64, 1] {
            for b in [-1i64, 1] {
                root +=
                    function!(family, 0, a, b) * function!(family, 1, a) * function!(family, 2, b);
            }
        }
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[root],
            &builder,
            &definitions,
            &settings,
            symbol!("evaluator_test::split_4bis_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        // Splitting avoids materializing a 256-component outer product; each
        // diagonal 4x4 block has 4 nonzero entries (1 unique body after dedup).
        assert!(
            prepared.reps.len() <= 24,
            "expected split 4x4 blocks with minimal reps, got {}",
            prepared.reps.len()
        );
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let xv = 0.5f64;
        let actual = scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(
            &mut evaluator,
        )(&[Complex::new_re(F(xv))]));
        let pad_v: f64 = (1..=40).map(|k| xv.powi(k)).sum();
        let mut expected = 0.0;
        for a in [-1.0, 1.0] {
            for b in [-1.0, 1.0] {
                // Tr(g12 * g12) = 4, Tr(g34 * g34) = 4 => 16
                expected +=
                    16.0 * (a + pad_v) * (a * xv + 1.0) * (b + 2.0 * pad_v) * (b * xv + 3.0);
            }
        }
        assert!(
            (actual.re.0 - expected).abs() <= 1e-10 * expected.abs().max(1.0),
            "actual={}, expected={}",
            actual.re.0,
            expected
        );
    }

    #[test]
    fn formal_dependent_aliases_are_inlined_transitively_within_budget() {
        test_initialise().unwrap();
        let alias = |index: usize| function!(cache_alias_symbol(), index);
        let formal = Atom::var(cache_formal_var(0));
        let x = Atom::var(symbol!("evaluator_test::inlined_alias_x"));
        let index = Atom::num(0);
        // Alias 0 is free of formals; 1 depends on the formal, and 2 only
        // through 1; 3 depends on it but has no accessible body.
        let aliases = vec![
            (x.pow(2) + 1, vec![], false),
            (&formal * alias(0) + 1, vec![0], false),
            (alias(1) * &x, vec![0], false),
            (alias(3), vec![0], false),
        ];
        let entries = vec![(index.clone(), alias(0) + alias(2))];
        let inlined = inline_formal_dependent_aliases(&entries, &aliases, 4096).unwrap();
        assert_eq!(
            inlined.as_ref(),
            &[(index.clone(), alias(0) + (&formal * alias(0) + 1) * &x)]
        );
        assert!(inline_formal_dependent_aliases(&entries, &aliases, 16).is_none());
        assert!(
            inline_formal_dependent_aliases(&[(index.clone(), alias(3))], &aliases, 4096).is_none()
        );
        // Without formal-dependent aliases the entries are used as they are.
        let free = vec![(index, alias(0) * &formal)];
        assert!(matches!(
            inline_formal_dependent_aliases(&free, &aliases[..1], 4096),
            Some(Cow::Borrowed(_))
        ));
    }

    /// Closed family `(s1 p0 + p1)(s2 p2 + p3)(s3 p4 + p5) g_{mu nu} g^{nu mu}`
    /// called on `rows`, evaluated at `x`.
    fn evaluate_three_sign_family(
        name: &str,
        polynomials: &[Atom; 6],
        x: &Atom,
        rows: &[[i64; 3]],
        xv: f64,
    ) -> (ParamBuilder, f64) {
        let family = symbol!(format!("evaluator_test::{name}_family").as_str());
        let formals = [1, 2, 3]
            .map(|index| Atom::var(symbol!(format!("evaluator_test::{name}_s{index}").as_str())));
        let metric = spenso::network::library::symbolic::ETS.metric;
        let [mu, nu] = [331, 332].map(|id| function!(symbol!("spenso::mink"), 4, id));
        let body = formals
            .iter()
            .zip(polynomials.chunks(2))
            .fold(Atom::num(1), |body, (formal, pair)| {
                body * (formal * &pair[0] + &pair[1])
            });
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(
                    family,
                    0,
                    formals[0].clone(),
                    formals[1].clone(),
                    formals[2].clone()
                ),
                rhs: body * function!(metric, &mu, &nu) * function!(metric, &nu, &mu),
                tags: vec![Atom::num(0)],
                args: formals
                    .iter()
                    .map(|formal| Indeterminate::try_from(formal.clone()).unwrap())
                    .collect(),
            })
            .unwrap(),
        );
        let root = rows
            .iter()
            .zip(1i64..)
            .fold(Atom::Zero, |root, (row, weight)| {
                root + Atom::num(weight)
                    * x.pow(weight)
                    * function!(family, 0, row[0], row[1], row[2])
            });
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x.clone()].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[root],
            &builder,
            &[definition],
            &settings,
            symbol!(format!("evaluator_test::{name}_scalar").as_str()),
            InliningPolicy::Always,
        )
        .unwrap();
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let value = <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[
            Complex::new_re(F(xv)),
        ])
        .re
        .0;
        (prepared, value)
    }

    /// Value of the root built by [`evaluate_three_sign_family`].
    fn three_sign_family_value(polynomials: [f64; 6], rows: &[[i64; 3]], xv: f64) -> f64 {
        rows.iter()
            .zip(1i32..)
            .map(|(row, weight)| {
                let body = row
                    .iter()
                    .zip(polynomials.chunks(2))
                    .map(|(&sign, pair)| sign as f64 * pair[0] + pair[1])
                    .product::<f64>();
                4.0 * weight as f64 * xv.powi(weight) * body
            })
            .sum()
    }

    #[test]
    fn monomial_basis_may_have_more_elements_than_the_family_has_calls() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("evaluator_test::wide_basis_x"));
        let polynomials = [1, 2, 3, 5, 7, 11].map(|c| (&x + c).pow(2) + c);
        let rows = [[1, 1, -1], [1, -1, 1], [-1, 1, 1], [-1, -1, -1]];
        let xv = 0.3;
        let (prepared, actual) =
            evaluate_three_sign_family("wide_basis", &polynomials, &x, &rows, xv);
        // Four calls share the eight coefficients of `s1^a s2^b s3^c`, which
        // take no arguments, instead of evaluating the body four times.
        assert_eq!(prepared.reps.len(), 8);
        assert!(prepared.reps.iter().all(|entry| entry.args.is_empty()));
        let expected = three_sign_family_value(
            [1.0, 2.0, 3.0, 5.0, 7.0, 11.0].map(|c: f64| (xv + c).powi(2) + c),
            &rows,
            xv,
        );
        assert!(
            (actual - expected).abs() <= 1e-12 * expected.abs(),
            "actual={actual}, expected={expected}"
        );
    }

    #[test]
    fn monomial_basis_keeps_formal_free_aliases_and_inlines_the_others() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("evaluator_test::aliased_basis_x"));
        // Each scalar factor is large enough to be aliased by the network.
        let polynomials = [1, 2, 3, 5, 7, 11]
            .map(|c| (1..=400).fold(Atom::num(c), |sum, k| sum + Atom::num(c + k) * x.pow(k)));
        assert!(
            polynomials[0].as_view().get_byte_size() >= NETWORK_SCALAR_ALIAS_MIN_BYTES,
            "bytes = {}",
            polynomials[0].as_view().get_byte_size()
        );
        let rows = [[1, 1, -1], [1, -1, 1], [-1, 1, 1], [-1, -1, -1]];
        let xv = 0.3;
        let (prepared, actual) =
            evaluate_three_sign_family("aliased_basis", &polynomials, &x, &rows, xv);
        let components = prepared
            .reps
            .iter()
            .filter(|entry| entry.tags.len() == 3 && entry.tags[1] >= Atom::num(1_000_000))
            .collect::<Vec<_>>();
        assert_eq!(
            components.len(),
            8,
            "{:?}",
            prepared
                .reps
                .iter()
                .map(|entry| (&entry.tags, entry.args.len()))
                .collect::<Vec<_>>()
        );
        assert!(components.iter().all(|entry| entry.args.is_empty()));
        let expected = three_sign_family_value(
            [1.0, 2.0, 3.0, 5.0, 7.0, 11.0]
                .map(|c: f64| c + (1..=400).map(|k| (c + k as f64) * xv.powi(k)).sum::<f64>()),
            &rows,
            xv,
        );
        assert!(
            (actual - expected).abs() <= 1e-10 * expected.abs(),
            "actual={actual}, expected={expected}"
        );
    }

    #[test]
    fn large_scalar_polynomial_family_decomposes_into_zero_arg_monomial_slices() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::large_scalar_mono_family");
        let s1 = Atom::var(symbol!("evaluator_test::large_scalar_s1"));
        let s2 = Atom::var(symbol!("evaluator_test::large_scalar_s2"));
        let s3 = Atom::var(symbol!("evaluator_test::large_scalar_s3"));
        let xs = [
            Atom::var(symbol!("evaluator_test::large_scalar_x0")),
            Atom::var(symbol!("evaluator_test::large_scalar_x1")),
            Atom::var(symbol!("evaluator_test::large_scalar_x2")),
            Atom::var(symbol!("evaluator_test::large_scalar_x3")),
        ];
        // Build a contracted scalar tensor whose individual scalar inputs stay
        // below `NETWORK_SCALAR_ALIAS_MIN_BYTES` (no scalar aliases) while the
        // contracted scalar body exceeds `MONOMIAL_BASIS_MAX_COMPONENT_BYTES`
        // (64 KiB) and fits `MONOMIAL_BASIS_MAX_SCALAR_BYTES`.
        let metric = spenso::network::library::symbolic::ETS.metric;
        let mut rhs_terms = Vec::with_capacity(28);
        let mut expected_scalar_poly = Atom::Zero;
        for k in 0..28i64 {
            let mut p_terms = Vec::with_capacity(36);
            for b in 0..6i64 {
                for c in 0..6i64 {
                    let coeff = 1 + k + 2 * b + 3 * c;
                    p_terms.push(Atom::num(coeff) * xs[0].pow(k) * xs[1].pow(b) * xs[2].pow(c));
                }
            }
            let pk = Atom::add_many(p_terms);
            let chunk_raw: Atom =
                &s1 * &pk + &s2 * (&pk + xs[3].pow(k + 1)) + &s3 * (&pk + 2 * xs[3].pow(k + 1));
            let chunk = chunk_raw.expand();
            assert!(
                chunk.as_view().get_byte_size() < NETWORK_SCALAR_ALIAS_MIN_BYTES,
                "chunk {k} bytes = {}",
                chunk.as_view().get_byte_size()
            );
            expected_scalar_poly += 4 * &chunk;
            let mu_k = function!(symbol!("spenso::mink"), 4, 200 + 2 * k);
            let nu_k = function!(symbol!("spenso::mink"), 4, 201 + 2 * k);
            rhs_terms
                .push(chunk * function!(metric, &mu_k, &nu_k) * function!(metric, &nu_k, &mu_k));
        }
        assert!(
            expected_scalar_poly.as_view().get_byte_size() > MONOMIAL_BASIS_MAX_COMPONENT_BYTES,
            "contracted scalar bytes = {}",
            expected_scalar_poly.as_view().get_byte_size()
        );
        let rhs = Atom::add_many(rhs_terms);
        let def = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0, s1.clone(), s2.clone(), s3.clone()),
                rhs,
                tags: vec![Atom::num(0)],
                args: vec![
                    Indeterminate::try_from(s1).unwrap(),
                    Indeterminate::try_from(s2).unwrap(),
                    Indeterminate::try_from(s3).unwrap(),
                ],
            })
            .unwrap(),
        );
        let mut root = Atom::Zero;
        for a in [-1i64, 1] {
            for b in [-1i64, 1] {
                for c in [-1i64, 1] {
                    root += Atom::num(a + 2 * b + 3 * c + 7) * function!(family, 0, a, b, c);
                }
            }
        }
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = xs.into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[root],
            &builder,
            &[def],
            &settings,
            symbol!("evaluator_test::large_scalar_mono_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        // Should decompose into 3 zero-argument monomial slices (s1, s2, s3), all inlined.
        assert_eq!(prepared.reps.len(), 3);
        assert!(prepared.reps.iter().all(|e| e.args.is_empty()));
        assert!(
            prepared
                .reps
                .iter()
                .all(|e| e.inlining == InliningPolicy::Always)
        );
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let xvs = [0.2f64, 0.3, 0.4, 0.5];
        let actual = scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(
            &mut evaluator,
        )(&xvs.map(|v| Complex::new_re(F(v)))));
        let mut expected = 0.0;
        for a in [-1.0, 1.0] {
            for b in [-1.0, 1.0] {
                for c in [-1.0, 1.0] {
                    let mut sum_k = 0.0;
                    for k in 0..28i32 {
                        let mut pk_v = 0.0;
                        for bi in 0..6i32 {
                            for ci in 0..6i32 {
                                pk_v += (1 + k + 2 * bi + 3 * ci) as f64
                                    * xvs[0].powi(k)
                                    * xvs[1].powi(bi)
                                    * xvs[2].powi(ci);
                            }
                        }
                        let shift = xvs[3].powi(k + 1);
                        sum_k += 4.0 * (a * pk_v + b * (pk_v + shift) + c * (pk_v + 2.0 * shift));
                    }
                    expected += (a + 2.0 * b + 3.0 * c + 7.0) * sum_k;
                }
            }
        }
        assert!(
            (actual.re.0 - expected).abs() <= 1e-10 * expected.abs().max(1.0),
            "actual={}, expected={}",
            actual.re.0,
            expected
        );
    }

    #[test]
    fn dual_program_is_optimized_after_vectorization() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("evaluator_test::dual_optimized_x"));
        let y = Atom::var(symbol!("evaluator_test::dual_optimized_y"));
        let params = [x.clone(), y.clone()];
        let terms = (1..=12i64)
            .map(|k| (&x + k) * (&y + k) / (&x * &y + k))
            .collect::<Vec<_>>();
        let expr = Atom::add_many(&terms) + Atom::mul_many(&terms[..4]);
        let shape = crate::utils::hyperdual_utils::simple_n_deriv_shape(2);
        let mut evaluator = GenericEvaluator::new_from_raw_params(
            [expr.clone()],
            &params,
            &FunctionMap::default(),
            vec![],
            OptimizationSettings::default(),
            Some((shape.clone(), Vec::new())),
            &EvaluatorSettings::default(),
        )
        .unwrap();

        // The same program without the passes that follow vectorization.
        let vectorized = expr
            .evaluator(&params)
            .build()
            .unwrap()
            .vectorize(&Dualizer::new(
                HyperDual::<SymComplex<Rational>>::new(shape.clone()),
                Vec::new(),
            ))
            .unwrap();
        let optimized = evaluator.rational.as_ref().unwrap();
        assert_eq!(optimized.get_input_len(), vectorized.get_input_len());
        assert_eq!(optimized.get_output_len(), vectorized.get_output_len());
        let count = |program: &ExpressionEvaluator<SymComplex<Rational>>| {
            program.export_instructions().instructions.len()
        };
        assert!(
            10 * count(optimized) < 9 * count(&vectorized),
            "optimized={}, vectorized={}",
            count(optimized),
            count(&vectorized)
        );

        let inputs = [0.7, 1.0, 0.5, 1.3, -2.0, 0.25];
        let mut reference =
            vectorized.map_coeff(&|r| Complex::new(F::<f64>::from(&r.re), F::from(&r.im)));
        let mut expected = vec![Complex::new_re(F(0.0)); shape.len()];
        let values = inputs.map(|value| Complex::new_re(F(value)));
        reference.evaluate(&values, &mut expected);
        let check = |actual: &[DualOrNot<Complex<F<f64>>>]| {
            let [DualOrNot::Dual(actual)] = actual else {
                panic!("expected one dual result");
            };
            for (actual, expected) in actual.values.iter().zip(&expected) {
                assert!(
                    (actual.re.0 - expected.re.0).abs() <= 1e-12 * expected.re.0.abs(),
                    "actual={actual}, expected={expected}"
                );
            }
        };
        check(&<f64 as GenericEvaluatorFloat>::get_evaluator(
            &mut evaluator,
        )(&values));
    }

    #[test]
    fn pi_eval() {
        let mut evaluator = GenericEvaluator::new_from_raw_params(
            [Atom::var(Symbol::PI)],
            &[],
            &FunctionMap::default(),
            vec![],
            OptimizationSettings::default(),
            None,
            &EvaluatorSettings::default(),
        )
        .unwrap();
        // The built-in constant must be created in the active numeric domain;
        // otherwise precision escalation merely pads an f64 approximation.
        let actual = <ArbPrec as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[]);
        let zero = F(ArbPrec::default());
        let expected = Complex::new_re(zero.PI());
        assert!((actual - expected).norm().re <= zero.epsilon());
    }
}
