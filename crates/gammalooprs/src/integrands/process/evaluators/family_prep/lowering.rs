//! Lowering of referenced families to generated scalar component functions.

use std::collections::{HashMap, HashSet};
use std::iter;
use std::mem;
use std::sync::Arc;
use std::time::Instant;

use color_eyre::Result;
use eyre::eyre;
use idenso::color::ColorSimplifier;
use spenso::network::parsing::{AtomStructureExt, ShadowedStructure};
use spenso::structure::abstract_index::AIND_SYMBOLS;
use spenso::structure::concrete_index::{DualConciousIndex, FlatIndex};
use spenso::structure::slot::IsAbstractSlot;
use spenso::tensors::data::{DataTensor, SparseTensor, StorageTensor};
use spenso::tensors::parametric::ParamTensor;
use symbolica::atom::representation::FunView;
use symbolica::evaluate::InliningPolicy;
use symbolica::prelude::*;

use crate::debug_tags;
use crate::integrands::process::param_builder::{FnMapEntry, NumeratorDefinition};
use crate::numerator::aind::Aind;

use super::super::EvaluatorStack;
use super::catalog::{
    self, CallSurvey, FamilyCatalog, FamilyShadowInfo, FormalBinding, PrivateIndexAllocator,
};
use super::family_cache::{
    self, AliasScope, CachedFamilyBody, CanonicalFamilyKey, CollectionStats, ComponentAxis,
    FamilyAlias, PreparedFamilyCacheKey, PreparedNumeratorFamilyCache, TensorFamilyBody,
};
use super::monomial_basis::{
    self, CachedMonomialDecomp, CachedMonomialEntry, CachedMonomialSlice, FormalArgDomain,
    MONOMIAL_BASIS_MAX_COMPONENT_BYTES, MONOMIAL_BASIS_MAX_SCALAR_BYTES,
    MONOMIAL_BASIS_MIN_UNIQUE_CALLS, ShadowCalls,
};
use super::{CacheFormals, FamilyPrepContext, FamilySymbols, MAX_OPEN_FAMILY_INTERFACE_COMPONENTS};

/// Term tag of the components and aliases of a family's own body.
const FAMILY_TERM: usize = 0;
/// Term tag of the first monomial-basis slice, above every family term.
const FIRST_MONOMIAL_SLICE_TERM: usize = 1_000_000;
/// Smallest component count of an ineligible family whose skipped monomial
/// decomposition is logged.
const MONOMIAL_SKIP_LOG_MIN_ENTRIES: usize = 64;

/// Family and term tags of generated component functions.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(super) struct ComponentFamilyId {
    pub(super) family: usize,
    pub(super) term: usize,
}

/// Generated component function of one populated component index.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct PopulatedComponent {
    /// Index of the component whose generated function has the same body.
    pub(super) canonical_index: Atom,
    /// Sorted formal positions the generated function takes.
    pub(super) formal_positions: Vec<usize>,
}

/// Component catalog of one lowered family term.
///
/// An omitted sparse component is zero only for a known family and a valid
/// component index. Each populated component keeps only its required backend
/// arguments; incoming physical family calls retain their complete signature.
#[derive(Clone, Debug)]
pub(super) struct FamilyComponents {
    pub(super) axes: Vec<ComponentAxis>,
    pub(super) populated: HashMap<Atom, PopulatedComponent>,
    /// Formal arguments of the shadow calls of this term.
    pub(super) argument_count: usize,
}

impl FamilyComponents {
    /// Lower the shadow call `call` of term `id` to its generated component
    /// call, or to zero for an omitted sparse component.
    fn lower_call(
        &self,
        id: ComponentFamilyId,
        call: FunView<'_>,
        component_symbol: Symbol,
        down_symbol: Symbol,
    ) -> Result<Atom> {
        if call.get_nargs() != self.argument_count + 3 {
            return Err(eyre!("invalid numerator tensor component argument count"));
        }
        let AtomView::Fun(index) = call.get(self.argument_count + 2) else {
            return Err(eyre!("invalid numerator tensor component index"));
        };
        let valid_index = index.get_symbol() == AIND_SYMBOLS.cind
            && index.get_nargs() == self.axes.len()
            && index
                .iter()
                .zip(&self.axes)
                .all(|(index, axis)| axis.admits(index, down_symbol));
        if !valid_index {
            return Err(eyre!("invalid numerator tensor component index"));
        }
        let index = AtomView::Fun(index);
        let Some(PopulatedComponent {
            canonical_index,
            formal_positions,
        }) = self.populated.get(index.get_data())
        else {
            return Ok(Atom::Zero);
        };
        let mut lowered = FunctionBuilder::new(component_symbol)
            .add_arg(id.family)
            .add_arg(id.term)
            .add_arg(canonical_index);
        // Argument positions are sorted, so a single pass through the
        // original call binds the selected formals without copying others.
        let mut arguments = call.iter().skip(2);
        let mut next_argument = 0;
        for &position in formal_positions {
            let argument = arguments
                .nth(position - next_argument)
                .expect("a populated component uses its validated formal signature");
            lowered = lowered.add_arg(argument);
            next_argument = position + 1;
        }
        Ok(lowered.finish())
    }
}

/// Lowered shadow of a family, still over the family's formal arguments.
#[derive(Clone, Debug)]
pub(super) struct FamilyShadow {
    pub(super) shadow: Atom,
    pub(super) formals: FormalBinding,
}

/// Oversized open-index family inlined directly into the outer network.
#[derive(Clone, Debug)]
pub(super) struct RawInlineFamily {
    pub(super) body: Atom,
    pub(super) interface: Vec<Atom>,
    pub(super) formals: FormalBinding,
}

/// Result of lowering every referenced family of one preparation.
#[derive(Default)]
pub(super) struct LoweredFamilies {
    pub(super) shadows: HashMap<usize, FamilyShadow>,
    pub(super) raw_inline: HashMap<usize, RawInlineFamily>,
    pub(super) components: HashMap<ComponentFamilyId, FamilyComponents>,
    pub(super) monomial_slices: HashSet<ComponentFamilyId>,
    /// Generated functions, in emission order.
    pub(super) generated: Vec<FnMapEntry>,
}

/// Position of a positional cache variable among the first `formal_count`.
fn cache_formal_position(
    view: AtomView<'_>,
    cache_formals: &CacheFormals,
    formal_count: usize,
) -> Option<usize> {
    let AtomView::Var(var) = view else {
        return None;
    };
    cache_formals.position(var.get_symbol(), formal_count)
}

/// Position of a cached alias handle `alias_symbol(position)`.
fn alias_handle_position(view: AtomView<'_>, alias_symbol: Symbol) -> Option<usize> {
    let AtomView::Fun(call) = view else {
        return None;
    };
    if call.get_symbol() != alias_symbol || call.get_nargs() != 1 {
        return None;
    }
    usize::try_from(call.get(0)).ok()
}

/// Facts of one referenced family shared by its lowering phases.
struct FamilySignature<'d> {
    index: usize,
    definition: &'d NumeratorDefinition,
    formal_args: Vec<Atom>,
    formals: FormalBinding,
    arg_domains: Vec<FormalArgDomain>,
    /// Formals captured by existing parameter aliases.
    captured_arguments: HashSet<usize>,
    /// Distinct call argument tuples of the family.
    unique_calls: usize,
    inlining: InliningPolicy,
}

impl FamilySignature<'_> {
    /// Family and term tags of the generated functions of `term`.
    fn tags(&self, term: usize) -> Vec<Atom> {
        vec![Atom::num(self.index), Atom::num(term)]
    }

    /// Formal arguments at `positions`.
    fn formal_arguments<'s>(&'s self, positions: &'s [usize]) -> impl Iterator<Item = &'s Atom> {
        positions
            .iter()
            .map(|position| &self.formal_args[*position])
    }

    /// Formal symbols at `positions`, the arguments of a generated function.
    fn formal_symbols(&self, positions: &[usize]) -> Vec<Indeterminate> {
        positions
            .iter()
            .map(|position| self.definition.args[*position].clone())
            .collect()
    }

    /// Whether the family is inlined raw into the outer network instead of
    /// materializing its dense open components up front: it captures no
    /// formal, its open interface is too large or unknown, and its body nests
    /// like a chain.
    fn inlines_raw(&self) -> bool {
        let rhs = &self.definition.rhs;
        self.captured_arguments.is_empty()
            && catalog::open_interface_component_count(rhs)
                .is_none_or(|count| count > MAX_OPEN_FAMILY_INTERFACE_COMPONENTS)
            && rhs.expression().validate_chain_like_nesting().is_ok()
    }
}

/// Calls of one family that shares a canonical shadow.
#[derive(Clone, Copy)]
struct ShadowMember<'a> {
    /// Distinct argument tuples, absent for a family without formals.
    call_args: Option<&'a HashSet<Vec<Atom>>>,
    /// Number of call sites.
    sites: usize,
}

/// Monomial-basis limits of the families that share one canonical shadow.
#[derive(Clone, Copy)]
struct ShadowGroup {
    /// Largest accepted basis, bounding both each member and the combined
    /// weighted elements of the group. Members count their calls separately,
    /// since each member expands its own call sites.
    max_monomials: usize,
    /// Calls of the group; members called at equal arguments evaluate the
    /// shared body there only once.
    calls: ShadowCalls,
}

impl ShadowGroup {
    fn new(members: &[ShadowMember<'_>]) -> Self {
        let distinct_args = members
            .iter()
            .filter_map(|member| member.call_args)
            .flatten()
            .collect::<HashSet<_>>();
        Self {
            max_monomials: monomial_basis::group_max_monomials(
                members
                    .iter()
                    .map(|member| member.call_args.map_or(0, HashSet::len)),
            ),
            calls: ShadowCalls {
                unique: distinct_args.len(),
                sites: members.iter().map(|member| member.sites).sum(),
            },
        }
    }
}

/// Generated call replacing one positional alias handle.
struct AliasCall {
    tags: Vec<Atom>,
    call: Atom,
}

/// Rebinds cached bodies from positional cache variables and alias handles to
/// the formals and generated alias calls of one family.
struct BodyRebinder<'a> {
    formal_args: &'a [Atom],
    cache_formals: &'a CacheFormals,
    alias_symbol: Symbol,
    alias_calls: Vec<AliasCall>,
}

impl<'a> BodyRebinder<'a> {
    fn new(
        lowerer: &'a FamilyLowerer<'_, '_>,
        signature: &'a FamilySignature<'_>,
        aliases: &[FamilyAlias],
    ) -> Self {
        let coefficient_symbol = lowerer.ctx.symbols.coefficient;
        let family_tags = signature.tags(FAMILY_TERM);
        let alias_calls = aliases
            .iter()
            .enumerate()
            .map(|(index, alias)| {
                let tags = [family_tags.clone(), vec![Atom::num(index)]].concat();
                let call = FunctionBuilder::new(coefficient_symbol)
                    .add_args(&tags)
                    .add_args(signature.formal_arguments(alias.emitted_formal_positions()))
                    .finish();
                AliasCall { tags, call }
            })
            .collect();
        Self {
            formal_args: &signature.formal_args,
            cache_formals: &lowerer.cache_formals,
            alias_symbol: lowerer.alias_symbol,
            alias_calls,
        }
    }

    fn rebind(&self, atom: &Atom) -> Atom {
        if self.formal_args.is_empty() && self.alias_calls.is_empty() {
            return atom.clone();
        }
        atom.replace_map(|view, _, out| {
            if let Some(position) =
                cache_formal_position(view, self.cache_formals, self.formal_args.len())
            {
                out.set_from_view(&self.formal_args[position].as_view());
            } else if !self.alias_calls.is_empty()
                && let Some(alias) = alias_handle_position(view, self.alias_symbol)
                    .and_then(|position| self.alias_calls.get(position))
            {
                out.set_from_view(&alias.call.as_view());
            }
        })
    }
}

/// Products of lowering the referenced families, accumulated across families.
struct LoweringOutput {
    lowered: LoweredFamilies,
    /// Canonical shadows that equal families rebind instead of lowering again.
    canonical_families: HashMap<CanonicalFamilyKey, Atom>,
    stats: CollectionStats,
    next_slice_term: usize,
}

impl LoweringOutput {
    fn new() -> Self {
        Self {
            lowered: LoweredFamilies::default(),
            canonical_families: HashMap::new(),
            stats: CollectionStats::default(),
            next_slice_term: FIRST_MONOMIAL_SLICE_TERM,
        }
    }

    fn insert_shadow(&mut self, family: usize, shadow: Atom, formals: FormalBinding) {
        self.lowered
            .shadows
            .insert(family, FamilyShadow { shadow, formals });
    }

    /// Emit the generated alias functions of a family body.
    fn emit_aliases(
        &mut self,
        signature: &FamilySignature<'_>,
        aliases: &[FamilyAlias],
        rebinder: &BodyRebinder<'_>,
    ) {
        for (alias, AliasCall { tags, call }) in aliases.iter().zip(&rebinder.alias_calls) {
            let (inlining, is_alias) = match alias.scope {
                AliasScope::Family => (signature.inlining, false),
                AliasScope::Caller => (InliningPolicy::Always, true),
            };
            self.lowered.generated.push(FnMapEntry {
                inlining,
                is_alias,
                lhs: call.clone(),
                rhs: rebinder.rebind(&alias.body),
                tags: tags.clone(),
                args: signature.formal_symbols(alias.emitted_formal_positions()),
            });
        }
    }

    /// Emit one zero-argument component family per monomial slice and return
    /// the family shadow, the sum of each monomial times its slice basis.
    ///
    /// Every slice enters `monomial_slices`. Only open-index slices enter
    /// `components`; a scalar slice basis is already a component call.
    fn emit_monomial_slices(
        &mut self,
        signature: &FamilySignature<'_>,
        decomp: &CachedMonomialDecomp,
        axes: &[ComponentAxis],
        logical_slots: &[Atom],
        rebinder: &BodyRebinder<'_>,
        symbols: &FamilySymbols,
    ) -> Atom {
        let rebound_slots = logical_slots
            .iter()
            .map(|slot| rebinder.rebind(slot))
            .collect::<Vec<_>>();
        let mut slice_terms = Vec::with_capacity(decomp.slices.len());
        for slice in &decomp.slices {
            let id = ComponentFamilyId {
                family: signature.index,
                term: self.next_slice_term,
            };
            self.next_slice_term += 1;
            let slice_tags = signature.tags(id.term);
            let populated =
                self.emit_slice_components(signature, &slice_tags, slice, rebinder, symbols);
            let basis = if axes.is_empty() {
                let PopulatedComponent {
                    canonical_index, ..
                } = populated
                    .get(&function!(AIND_SYMBOLS.cind))
                    .expect("a scalar slice populates its only component");
                FunctionBuilder::new(symbols.component)
                    .add_args(&slice_tags)
                    .add_arg(canonical_index)
                    .finish()
            } else {
                self.lowered.components.insert(
                    id,
                    FamilyComponents {
                        axes: axes.to_vec(),
                        populated,
                        argument_count: 0,
                    },
                );
                FunctionBuilder::new(symbols.shadow)
                    .add_args(&slice_tags)
                    .add_args(&rebound_slots)
                    .finish()
            };
            self.lowered.monomial_slices.insert(id);
            slice_terms.push(rebinder.rebind(&slice.monomial) * basis);
        }
        Atom::sum(slice_terms)
    }

    /// Emit the zero-argument component functions of one monomial slice,
    /// sharing one function across equal coefficients.
    fn emit_slice_components(
        &mut self,
        signature: &FamilySignature<'_>,
        slice_tags: &[Atom],
        slice: &CachedMonomialSlice,
        rebinder: &BodyRebinder<'_>,
        symbols: &FamilySymbols,
    ) -> HashMap<Atom, PopulatedComponent> {
        let mut populated = HashMap::new();
        let mut canonical_indices = HashMap::<&Atom, &Atom>::new();
        for (index, coeff) in &slice.comp_coeffs {
            let canonical_index = match canonical_indices.get(coeff) {
                Some(existing) => (*existing).clone(),
                None => {
                    canonical_indices.insert(coeff, index);
                    self.lowered.generated.push(FnMapEntry {
                        inlining: signature.inlining,
                        is_alias: false,
                        lhs: FunctionBuilder::new(symbols.component)
                            .add_args(slice_tags)
                            .add_arg(index)
                            .finish(),
                        rhs: rebinder.rebind(coeff),
                        tags: [slice_tags.to_vec(), vec![index.clone()]].concat(),
                        args: Vec::new(),
                    });
                    index.clone()
                }
            };
            populated.insert(
                index.clone(),
                PopulatedComponent {
                    canonical_index,
                    formal_positions: Vec::new(),
                },
            );
        }
        populated
    }
}

/// Read-only inputs of lowering the referenced families of one preparation.
struct FamilyLowerer<'a, 'c> {
    ctx: &'a FamilyPrepContext<'c>,
    survey: &'a CallSurvey,
    cache_formals: CacheFormals,
    /// Families whose joint-component lowering keeps their mutual
    /// cancellations exact.
    shared_factor_families: HashSet<usize>,
    /// Families reusing each canonical shadow.
    canonical_groups: HashMap<CanonicalFamilyKey, ShadowGroup>,
    alias_symbol: Symbol,
}

impl<'a, 'c> FamilyLowerer<'a, 'c> {
    fn new(
        ctx: &'a FamilyPrepContext<'c>,
        definitions: &[Arc<NumeratorDefinition>],
        survey: &'a CallSurvey,
    ) -> Self {
        let cache_formals = CacheFormals::for_definitions(definitions);
        Self {
            ctx,
            survey,
            cache_formals,
            shared_factor_families: HashSet::new(),
            canonical_groups: HashMap::new(),
            alias_symbol: family_cache::cache_alias_symbol(),
        }
    }

    fn signature<'d>(
        &self,
        index: usize,
        definition: &'d NumeratorDefinition,
    ) -> FamilySignature<'d> {
        // Formal-support classes are inlined so the caller-scope CSE shares
        // their components across all call rows instead of calling opaque
        // per-component functions.
        let inlining = if definition
            .lhs
            .as_fun_view()
            .is_some_and(|call| call.get_symbol() == self.ctx.symbols.formal_support)
        {
            InliningPolicy::Always
        } else {
            self.ctx.inlining
        };
        let formal_args = definition
            .args
            .iter()
            .cloned()
            .map(Atom::from)
            .collect::<Vec<_>>();
        let formals = FormalBinding::new(&formal_args);
        let call_args = self.survey.unique_call_args.get(&index);
        let arg_domains = monomial_basis::infer_formal_domains(formal_args.len(), call_args);
        // An existing zero-argument parameter alias can capture a formal
        // without mentioning it in the family body. Keep such formals
        // conservatively; generated scalar aliases are analyzed exactly below.
        let capture_started = Instant::now();
        let captured_arguments = formal_args
            .iter()
            .enumerate()
            .filter_map(|(position, formal)| {
                self.ctx
                    .param_builder
                    .reps
                    .iter()
                    .any(|entry| entry.rhs.contains(formal))
                    .then_some(position)
            })
            .collect::<HashSet<_>>();
        debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_family_captured_arguments",
            family_index = index,
            formal_count = formal_args.len(),
            captured_count = captured_arguments.len(),
            elapsed_ms = capture_started.elapsed().as_secs_f64() * 1000.0,
            "Resolved captured numerator arguments"
        );
        FamilySignature {
            index,
            definition,
            formal_args,
            formals,
            arg_domains,
            captured_arguments,
            unique_calls: call_args.map_or(0, HashSet::len),
            inlining,
        }
    }

    /// Calls of one family alone.
    fn shadow_member(&self, signature: &FamilySignature<'_>) -> ShadowMember<'a> {
        ShadowMember {
            call_args: self.survey.unique_call_args.get(&signature.index),
            sites: self
                .survey
                .call_sites
                .get(&signature.index)
                .copied()
                .unwrap_or(0),
        }
    }

    /// Raw body and interface of a family inlined into the outer network.
    fn raw_inline_family(
        &self,
        definition: &NumeratorDefinition,
        formals: FormalBinding,
    ) -> RawInlineFamily {
        let interface = definition
            .rhs
            .structure()
            .logical_slots()
            .into_iter()
            .map(|slot| slot.to_atom())
            .collect::<Vec<_>>();
        let body = if self.ctx.settings.do_algebra {
            definition.rhs.expression().clone()
        } else {
            definition.rhs.expression().to_cof_dimension_invariants()
        };
        RawInlineFamily {
            body,
            interface,
            formals,
        }
    }

    /// Key under which an uncaptured family shares its lowered shadow.
    fn canonical_key(&self, signature: &FamilySignature<'_>) -> Option<CanonicalFamilyKey> {
        signature.captured_arguments.is_empty().then(|| {
            let formal_count = signature.formal_args.len();
            let cache_vars = self.cache_formals.vars(formal_count);
            let rhs = &signature.definition.rhs;
            let slots = rhs
                .structure()
                .logical_slots()
                .into_iter()
                .map(|slot| signature.formals.normalize(&slot.to_atom(), cache_vars))
                .collect::<Vec<_>>();
            let domains = if signature.unique_calls >= MONOMIAL_BASIS_MIN_UNIQUE_CALLS {
                signature.arg_domains.clone()
            } else {
                vec![FormalArgDomain::General; formal_count]
            };
            CanonicalFamilyKey {
                formal_count,
                rhs: signature.formals.normalize(rhs.expression(), cache_vars),
                slots,
                domains,
                inlining: signature.inlining,
            }
        })
    }

    /// Bind the positional cache variables of a canonical shadow to `formal_args`.
    fn rebind_canonical_shadow(&self, canonical_shadow: &Atom, formal_args: &[Atom]) -> Atom {
        if formal_args.is_empty() {
            return canonical_shadow.clone();
        }
        canonical_shadow.replace_map(|view, _, out| {
            if let Some(position) =
                cache_formal_position(view, &self.cache_formals, formal_args.len())
            {
                out.set_from_view(&formal_args[position].as_view());
            }
        })
    }

    fn lower_family(
        &self,
        signature: FamilySignature<'_>,
        canonical_key: Option<CanonicalFamilyKey>,
        family_cache: &mut PreparedNumeratorFamilyCache,
        output: &mut LoweringOutput,
    ) -> Result<()> {
        let family_index = signature.index;
        // Oversized open-index families (e.g. an 8-slot disjoint-wood cograph
        // `resnum`) are inlined directly into the outer Spenso network instead
        // of materializing all of their dense open components up front.
        if signature.inlines_raw() {
            let raw = self.raw_inline_family(signature.definition, signature.formals);
            output.lowered.raw_inline.insert(family_index, raw);
            return Ok(());
        }
        if let Some(key) = &canonical_key
            && let Some(canonical_shadow) = output.canonical_families.get(key)
        {
            let shadow = self.rebind_canonical_shadow(canonical_shadow, &signature.formal_args);
            output.insert_shadow(family_index, shadow, signature.formals);
            return Ok(());
        }

        // Build or fetch the contracted tensor body in the cross-evaluator cache
        // when no formal arguments are captured by ambient parameter aliases.
        let cache_vars = self.cache_formals.vars(signature.formal_args.len());
        let use_cross_eval_cache =
            signature.captured_arguments.is_empty() && self.ctx.collection_cache_enabled;
        let mut uncached_body;
        let cached_body: &mut CachedFamilyBody = if use_cross_eval_cache {
            let canonical = canonical_key
                .as_ref()
                .expect("an uncaptured family always has a canonical key");
            let cache_key =
                PreparedFamilyCacheKey::new(canonical, self.ctx.settings, self.ctx.compact_budget);
            family_cache.get_or_try_insert_with(cache_key, || {
                family_cache::build_family_body(
                    signature.definition,
                    family_index,
                    self.ctx,
                    &HashSet::new(),
                    &signature.formals,
                    cache_vars,
                )
            })?
        } else {
            uncached_body = family_cache::build_family_body(
                signature.definition,
                family_index,
                self.ctx,
                &signature.captured_arguments,
                &signature.formals,
                cache_vars,
            )?;
            &mut uncached_body
        };

        let group = canonical_key
            .as_ref()
            .and_then(|key| self.canonical_groups.get(key).copied())
            .unwrap_or_else(|| ShadowGroup::new(&[self.shadow_member(&signature)]));
        let shadow = match cached_body {
            CachedFamilyBody::ScalarConst(value) => value.clone(),
            CachedFamilyBody::Tensor(body) => {
                self.lower_tensor_body(&signature, body, group, output)
            }
        };
        if let Some(key) = canonical_key {
            let canonical_shadow = signature.formals.normalize(&shadow, cache_vars);
            output.canonical_families.insert(key, canonical_shadow);
        }
        output.insert_shadow(family_index, shadow, signature.formals);
        Ok(())
    }

    /// Emit the generated functions of a contracted family body and return its
    /// shadow, decomposed over monomial slices when profitable.
    fn lower_tensor_body(
        &self,
        signature: &FamilySignature<'_>,
        body: &mut TensorFamilyBody,
        group: ShadowGroup,
        output: &mut LoweringOutput,
    ) -> Atom {
        let rebinder = BodyRebinder::new(self, signature, &body.aliases);
        output.emit_aliases(signature, &body.aliases, &rebinder);
        // Try monomial-basis decomposition directly on raw entries BEFORE
        // spending time running `collect_compact_factors()` on undecomposed bodies.
        if let Some(shadow) = self.lower_monomial_basis(signature, body, group, &rebinder, output) {
            return shadow;
        }
        self.lower_standard_components(signature, body, &rebinder, output)
    }

    /// Cached monomial decomposition of `raw_entries` over the formal domains
    /// of `signature`, recomputed when a cached overflow may now fit.
    fn cached_monomial_decomposition<'m>(
        &self,
        signature: &FamilySignature<'_>,
        raw_entries: &[(Atom, Atom)],
        max_monomials: usize,
        decomps: &'m mut HashMap<Vec<FormalArgDomain>, CachedMonomialEntry>,
    ) -> &'m CachedMonomialEntry {
        let stale = decomps
            .get(&signature.arg_domains)
            .is_none_or(|entry| !entry.covers(max_monomials));
        if stale {
            let outcome = monomial_basis::compute_cached_monomial_decomp(
                raw_entries,
                signature.formal_args.len(),
                &signature.arg_domains,
                max_monomials,
                self.ctx.compact_budget,
                &self.cache_formals,
            );
            decomps.insert(signature.arg_domains.clone(), outcome);
        }
        decomps
            .get(&signature.arg_domains)
            .expect("the decomposition of these domains was cached above")
    }

    /// Shadow of the family as monomial slices, or `None` when it is
    /// ineligible or the decomposition does not pay off.
    fn lower_monomial_basis(
        &self,
        signature: &FamilySignature<'_>,
        body: &mut TensorFamilyBody,
        group: ShadowGroup,
        rebinder: &BodyRebinder<'_>,
        output: &mut LoweringOutput,
    ) -> Option<Atom> {
        let ShadowGroup {
            max_monomials,
            calls,
        } = group;
        let family_index = signature.index;
        let formal_count = signature.formal_args.len();
        let unique_calls = signature.unique_calls;
        let entries = body.raw_entries.len();
        let open_interface = !body.axes.is_empty();
        let max_raw_bytes = body
            .raw_entries
            .iter()
            .map(|(_, raw)| raw.as_view().get_byte_size())
            .max()
            .unwrap_or(0);
        let shares_factor = self.shared_factor_families.contains(&family_index);
        let eligible = body.aliases.is_empty()
            && signature.captured_arguments.is_empty()
            && formal_count > 0
            && unique_calls >= MONOMIAL_BASIS_MIN_UNIQUE_CALLS
            && max_monomials > 0
            && !shares_factor
            && entries > 0;
        if !eligible {
            if entries >= MONOMIAL_SKIP_LOG_MIN_ENTRIES && formal_count > 0 {
                debug_tags!(#generation, #profile, #compile, #summary;
                    stage = "evaluator_family_monomial_basis_skipped",
                    reason = if unique_calls < MONOMIAL_BASIS_MIN_UNIQUE_CALLS {
                        "too_few_calls"
                    } else if max_monomials == 0 {
                        "expanded_term_budget_exceeded"
                    } else if shares_factor {
                        "shared_factor_family"
                    } else {
                        "ineligible"
                    },
                    family_index,
                    formal_count,
                    unique_calls,
                    entries,
                    max_raw_bytes,
                    open_interface,
                    "Skipped monomial-basis decomposition"
                );
            }
            return None;
        }
        let raw_monomial_budget = if open_interface {
            MONOMIAL_BASIS_MAX_COMPONENT_BYTES.saturating_mul(2)
        } else {
            MONOMIAL_BASIS_MAX_SCALAR_BYTES
        };
        if max_raw_bytes > raw_monomial_budget {
            debug_tags!(#generation, #profile, #compile, #summary;
                stage = "evaluator_family_monomial_basis_skipped",
                reason = "raw_budget_exceeded",
                family_index,
                formal_count,
                unique_calls,
                entries,
                max_raw_bytes,
                open_interface,
                "Skipped monomial-basis decomposition"
            );
            return None;
        }
        match self.cached_monomial_decomposition(
            signature,
            &body.raw_entries,
            max_monomials,
            &mut body.monomial_decomps,
        ) {
            CachedMonomialEntry::Ready(decomp) => {
                let num_monomials = decomp.slices.len();
                let max_footprint_mult = if open_interface {
                    unique_calls.clamp(2, 8)
                } else {
                    unique_calls.clamp(2, 16)
                };
                if num_monomials > 0
                    && num_monomials <= max_monomials
                    && decomp.total_coeff_bytes
                        <= decomp.raw_unique_bytes.saturating_mul(max_footprint_mult)
                    && decomp.reduces_work(calls, entries)
                {
                    let shadow = output.emit_monomial_slices(
                        signature,
                        decomp,
                        &body.axes,
                        &body.logical_slots,
                        rebinder,
                        &self.ctx.symbols,
                    );
                    debug_tags!(#generation, #profile, #compile, #summary;
                        stage = "evaluator_family_monomial_basis_decomposed",
                        family_index,
                        unique_calls,
                        call_sites = calls.sites,
                        monomials = num_monomials,
                        entries,
                        raw_unique_bytes = decomp.raw_unique_bytes,
                        total_coeff_bytes = decomp.total_coeff_bytes,
                        open_interface,
                        "Decomposed repeated polynomial numerator family into zero-argument monomial slices"
                    );
                    Some(shadow)
                } else {
                    debug_tags!(#generation, #profile, #compile, #summary;
                        stage = "evaluator_family_monomial_basis_skipped",
                        reason = "unprofitable",
                        family_index,
                        formal_count,
                        unique_calls,
                        call_sites = calls.sites,
                        monomials = num_monomials,
                        entries,
                        max_raw_bytes,
                        raw_unique_bytes = decomp.raw_unique_bytes,
                        total_coeff_bytes = decomp.total_coeff_bytes,
                        open_interface,
                        "Skipped monomial-basis decomposition"
                    );
                    None
                }
            }
            CachedMonomialEntry::TooManyMonomials(num_monomials) => {
                debug_tags!(#generation, #profile, #compile, #summary;
                    stage = "evaluator_family_monomial_basis_skipped",
                    reason = "too_many_monomials",
                    family_index,
                    formal_count,
                    unique_calls,
                    monomials = *num_monomials,
                    entries,
                    max_raw_bytes,
                    open_interface,
                    "Skipped monomial-basis decomposition"
                );
                None
            }
            CachedMonomialEntry::TooManyIntermediateTerms(terms) => {
                debug_tags!(#generation, #profile, #compile, #summary;
                    stage = "evaluator_family_monomial_basis_skipped",
                    reason = "too_many_intermediate_terms",
                    family_index,
                    formal_count,
                    unique_calls,
                    monomials = *terms,
                    entries,
                    max_raw_bytes,
                    open_interface,
                    "Skipped monomial-basis decomposition"
                );
                None
            }
            CachedMonomialEntry::NotPolynomial => {
                debug_tags!(#generation, #profile, #compile, #summary;
                    stage = "evaluator_family_monomial_basis_skipped",
                    reason = "not_polynomial",
                    family_index,
                    formal_count,
                    unique_calls,
                    entries,
                    max_raw_bytes,
                    open_interface,
                    "Skipped monomial-basis decomposition"
                );
                None
            }
        }
    }

    /// Sorted formal positions a component body requires: the captured
    /// formals, those it mentions and those of the aliases it references.
    fn required_formal_positions(
        &self,
        signature: &FamilySignature<'_>,
        aliases: &[FamilyAlias],
        body: &Atom,
    ) -> Vec<usize> {
        let formal_count = signature.formal_args.len();
        let mut required = signature.captured_arguments.clone();
        let mut referenced_aliases = HashSet::new();
        body.visitor(&mut |view| {
            if let Some(position) = cache_formal_position(view, &self.cache_formals, formal_count) {
                required.insert(position);
                false
            } else if !aliases.is_empty()
                && let Some(alias) = alias_handle_position(view, self.alias_symbol)
            {
                referenced_aliases.insert(alias);
                false
            } else {
                true
            }
        });
        for alias in referenced_aliases {
            if let Some(alias) = aliases.get(alias) {
                required.extend(alias.formal_positions.iter().copied());
            }
        }
        let mut required = required.into_iter().collect::<Vec<_>>();
        required.sort_unstable();
        required
    }

    /// Emit one generated function per distinct collected component body and
    /// return the family shadow over them.
    fn lower_standard_components(
        &self,
        signature: &FamilySignature<'_>,
        body: &mut TensorFamilyBody,
        rebinder: &BodyRebinder<'_>,
        output: &mut LoweringOutput,
    ) -> Atom {
        let ctx = self.ctx;
        let symbols = &ctx.symbols;
        let collected = &*body.collected_entries.get_or_insert_with(|| {
            family_cache::compute_cached_collected_entries(
                &body.raw_entries,
                ctx.collection_cache_enabled,
                signature.index,
                ctx.compact_budget,
            )
        });
        output.stats.record(collected);

        let tags = signature.tags(FAMILY_TERM);
        let mut populated = HashMap::new();
        // Share one generated component function across identical
        // collected bodies (e.g. diagonal color-metric copies).
        let mut canonical_bodies = HashMap::<&Atom, PopulatedComponent>::new();
        for (index, component_body) in &collected.entries {
            let component = match canonical_bodies.get(component_body) {
                Some(component) => component.clone(),
                None => {
                    let formal_positions =
                        self.required_formal_positions(signature, &body.aliases, component_body);
                    // Each component keeps the family inlining policy, so an
                    // inlined body shares its work through caller-scope CSE
                    // rather than becoming an opaque per-component call.
                    output.lowered.generated.push(FnMapEntry {
                        inlining: signature.inlining,
                        is_alias: false,
                        lhs: FunctionBuilder::new(symbols.component)
                            .add_args(&tags)
                            .add_arg(index)
                            .add_args(signature.formal_arguments(&formal_positions))
                            .finish(),
                        rhs: rebinder.rebind(component_body),
                        tags: [tags.clone(), vec![index.clone()]].concat(),
                        args: signature.formal_symbols(&formal_positions),
                    });
                    let component = PopulatedComponent {
                        canonical_index: index.clone(),
                        formal_positions,
                    };
                    canonical_bodies.insert(component_body, component.clone());
                    component
                }
            };
            populated.insert(index.clone(), component);
        }

        if body.axes.is_empty() {
            if populated.is_empty() {
                return Atom::Zero;
            }
            let PopulatedComponent {
                canonical_index,
                formal_positions,
            } = populated
                .get(&function!(AIND_SYMBOLS.cind))
                .expect("a scalar family populates only its single component");
            return FunctionBuilder::new(symbols.component)
                .add_args(&tags)
                .add_arg(canonical_index)
                .add_args(signature.formal_arguments(formal_positions))
                .finish();
        }
        let shadow = FunctionBuilder::new(symbols.shadow)
            .add_args(&tags)
            .add_args(&signature.formal_args)
            .add_args(body.logical_slots.iter().map(|slot| rebinder.rebind(slot)))
            .finish();
        output.lowered.components.insert(
            ComponentFamilyId {
                family: signature.index,
                term: FAMILY_TERM,
            },
            FamilyComponents {
                axes: body.axes.clone(),
                populated,
                argument_count: signature.formal_args.len(),
            },
        );
        shadow
    }
}

/// Lower each referenced family, in ascending family index, to a shadow over
/// generated scalar component functions.
pub(super) fn lower_families(
    ctx: &FamilyPrepContext<'_>,
    catalog: &FamilyCatalog,
    survey: &CallSurvey,
    family_cache: &mut PreparedNumeratorFamilyCache,
    started: Instant,
) -> Result<LoweredFamilies> {
    let definitions = catalog.definitions();
    let mut lowerer = FamilyLowerer::new(ctx, definitions, survey);
    let signatures = definitions
        .iter()
        .enumerate()
        .filter(|(family_index, _)| survey.referenced.contains(family_index))
        .map(|(family_index, definition)| lowerer.signature(family_index, definition))
        .collect::<Vec<_>>();
    let canonical_keys = signatures
        .iter()
        .map(|signature| lowerer.canonical_key(signature))
        .collect::<Vec<_>>();
    let mut group_members = HashMap::<CanonicalFamilyKey, Vec<ShadowMember<'_>>>::new();
    let mut shadow_index = HashMap::<usize, usize>::with_capacity(signatures.len());
    for (position, (signature, key)) in signatures.iter().zip(&canonical_keys).enumerate() {
        shadow_index.insert(signature.index, position);
        if !signature.inlines_raw()
            && let Some(key) = key
        {
            group_members
                .entry(key.clone())
                .or_default()
                .push(lowerer.shadow_member(signature));
        }
    }
    lowerer.canonical_groups = group_members
        .into_iter()
        .map(|(key, members)| (key, ShadowGroup::new(&members)))
        .collect();
    lowerer.shared_factor_families = catalog::shared_factor_families(
        definitions,
        &survey.referenced,
        &lowerer.cache_formals,
        |family_index| {
            let position = shadow_index[&family_index];
            FamilyShadowInfo {
                canonical_key: canonical_keys[position].as_ref(),
                inlining: signatures[position].inlining,
                unique_call_args: survey.unique_call_args.get(&family_index),
            }
        },
    );
    let cache_hits_before = family_cache.hits();
    let cache_misses_before = family_cache.misses();
    let mut output = LoweringOutput::new();
    for (signature, canonical_key) in signatures.into_iter().zip(canonical_keys) {
        lowerer.lower_family(signature, canonical_key, family_cache, &mut output)?;
    }
    let LoweringOutput { lowered, stats, .. } = output;
    stats.record_for_tests();
    debug_tags!(#generation, #profile, #summary;
        stage = "evaluator_stack_numerator_families_prepared",
        elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
        referenced_families = survey.referenced.len(),
        generated_definitions = lowered.generated.len(),
        component_collection_requests = stats.requests,
        component_collection_cache_hits = stats.cache_hits,
        component_collection_unique_inputs = stats.unique_inputs,
        family_cache_hits = family_cache.hits() - cache_hits_before,
        family_cache_misses = family_cache.misses() - cache_misses_before,
        "Prepared shared numerator scalar components"
    );
    Ok(lowered)
}

/// Bind the family calls of the outer atoms to their lowered shadows or raw
/// inline bodies, contract each outer tensor network, and lower the remaining
/// shadow components to generated component calls.
pub(super) fn lower_outer_atoms(
    ctx: &FamilyPrepContext<'_>,
    catalog: &FamilyCatalog,
    lowered: &LoweredFamilies,
    atoms: &[Atom],
) -> Result<Vec<AliasedAtom>> {
    let settings = ctx.settings;
    let alias_symbol = ctx.alias_symbol;
    let shadow_symbol = ctx.symbols.shadow;
    let component_symbol = ctx.symbols.component;
    let components = &lowered.components;
    let down_symbol = Atom::from(DualConciousIndex::Down(0))
        .as_fun_view()
        .expect("a dual concrete index is a function")
        .get_symbol();
    let lower_component_call = |call: FunView<'_>| -> Result<Atom> {
        let mut tags = call.iter();
        let family = tags.next().and_then(|family| usize::try_from(family).ok());
        let term = tags.next().and_then(|term| usize::try_from(term).ok());
        let (Some(family), Some(term)) = (family, term) else {
            return Err(eyre!("invalid numerator tensor component family tags"));
        };
        let id = ComponentFamilyId { family, term };
        components
            .get(&id)
            .ok_or_else(|| eyre!("unknown numerator tensor component family"))?
            .lower_call(id, call, component_symbol, down_symbol)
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
    let mut raw_inline_indices = PrivateIndexAllocator::new(&ctx.symbols.inline_private_prefix);
    atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| {
            let lowering_started = Instant::now();
            let mut lowered_calls = 0usize;
            let shadowed = atom.replace_map(|view, _, out| {
                let AtomView::Fun(call) = view else {
                    return;
                };
                let Some(tag_count) = catalog.tag_count(call.get_symbol()) else {
                    return;
                };
                let family = catalog
                    .lookup(call)
                    .expect("the reference survey validated every family call");
                let arguments = call.iter().skip(tag_count).collect::<Vec<_>>();
                if let Some(raw) = lowered.raw_inline.get(&family) {
                    let freshened = raw_inline_indices.freshen(&raw.body, &raw.interface);
                    let bound = if raw.formals.is_empty() {
                        freshened
                    } else {
                        raw.formals.bind(&freshened, &arguments)
                    };
                    out.set_from_view(&bound.as_view());
                    lowered_calls += 1;
                    return;
                }
                let FamilyShadow { shadow, formals } = &lowered.shadows[&family];
                // Calls and signatures were validated above. Dispatch by their
                // catalog key, then bind exact formals simultaneously: inserted
                // arguments must not be visited or substituted a second time.
                let bound = formals.bind(shadow, &arguments);
                out.set_from_view(&bound.as_view());
                lowered_calls += 1;
            });
            let shadowed = monomial_basis::collect_monomial_basis_sums(
                shadowed.as_view(),
                &lowered.monomial_slices,
                shadow_symbol,
                component_symbol,
            );
            debug_tags!(#generation, #profile, #summary;
                stage = "evaluator_stack_numerator_calls_lowered",
                atom_index = index, lowered_calls,
                input_bytes = atom.as_view().get_byte_size(),
                output_bytes = shadowed.as_view().get_byte_size(),
                elapsed_ms = lowering_started.elapsed().as_secs_f64() * 1000.0,
                "Lowered shared numerator calls by their catalog keys"
            );
            let (root, aliases) = EvaluatorStack::preprocess_atom(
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
        .collect::<Result<Vec<_>>>()
}

/// Keep only the generated functions reached by the final roots and retained
/// aliases, in emission order.
///
/// Outer projectors can discard populated tensor components. Every original
/// parameter function remains in the caller's builder.
pub(super) fn retain_reachable_generated(
    symbols: &FamilySymbols,
    generated: Vec<FnMapEntry>,
    atoms: &[AliasedAtom],
) -> Result<Vec<FnMapEntry>> {
    let component_symbol = symbols.component;
    let coefficient_symbol = symbols.coefficient;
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
        .flat_map(|atom| iter::once(atom.get_root()).chain(atom.get_aliases().values()))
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
    Ok(generated
        .into_iter()
        .enumerate()
        .filter_map(|(index, entry)| reachable.contains(&index).then_some(entry))
        .collect())
}

#[cfg(test)]
mod tests {
    use std::ops::Range;

    use super::*;

    #[test]
    fn canonical_families_share_evaluations_but_not_expansion_budget() {
        let calls = |range: Range<usize>| {
            range
                .map(|argument| vec![Atom::num(argument)])
                .collect::<HashSet<_>>()
        };
        let group = |members: [&HashSet<Vec<Atom>>; 2]| {
            ShadowGroup::new(&members.map(|call_args| ShadowMember {
                call_args: Some(call_args),
                sites: call_args.len(),
            }))
        };

        let shared = group([&calls(0..4), &calls(0..4)]);
        assert_eq!(
            shared.calls,
            ShadowCalls {
                unique: 4,
                sites: 8,
            }
        );
        let disjoint = group([&calls(0..4), &calls(4..8)]);
        assert_eq!(
            disjoint.calls,
            ShadowCalls {
                unique: 8,
                sites: 8,
            }
        );
        // Slicing pays off for eight distinct evaluations of this body, but not
        // for four evaluations shared by both families.
        let decomp = CachedMonomialDecomp {
            raw_unique_bytes: 2_000,
            total_coeff_bytes: 0,
            slices: (0..2)
                .map(|power| CachedMonomialSlice {
                    monomial: Atom::num(power),
                    comp_coeffs: Vec::new(),
                })
                .collect(),
        };
        assert!(!decomp.reduces_work(shared.calls, 36));
        assert!(decomp.reduces_work(disjoint.calls, 36));

        // Both families still expand their own calls into the outer root.
        let call_args = calls(0..1024);
        assert_eq!(
            group([&call_args, &call_args]).max_monomials,
            monomial_basis::group_max_monomials([1024, 1024])
        );
        assert_eq!(group([&call_args, &call_args]).max_monomials, 8);
    }
}
