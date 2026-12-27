//! Contract a metric or tagged vector by replacing one compatible tensor slot.

mod components;
use super::SchoonschipWithSettings;
use super::projection::{self, ProjectionProduct};
pub(crate) use components::{FactorizedContraction, ReductionStatus};

use crate::shorthands::bracket::{BracketNormalizer, FreshenedLeaf};
use crate::tensor::composition::{self, WrittenIndexUses};
use crate::tensor::inference::{InterfaceInference, TensorInferenceError};
use crate::tensor::planning::PlanningNetwork;
use crate::tensor::simplification::observation::DomainObservations;
use crate::tensor::{SymbolicTensor, TensorProofs};
use spenso::network::library::function_lib::INBUILTS;
use spenso::network::library::symbolic::ETS;
use spenso::network::parsing::{LeafInterfaceCache, ParseState};
use spenso::network::tags::{SPENSO_TAG, SpensoTags};
use spenso::shadowing;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::{PartialIndex, PartialStructure, PartialStructureExt};
use spenso::structure::representation::{LibraryRep, RepName};
use spenso::structure::slot::{IsAbstractSlot, Slot, SlotMatch, SlotMatcher};
use std::cell::{OnceCell, RefCell};
use std::collections::HashMap;
use std::mem;
use std::sync::Arc;
use symbolica::atom::representation::{FunView, MulView};
use symbolica::atom::{Atom, AtomCore, AtomOrView, AtomView, FunctionBuilder, Symbol};

#[derive(Clone, Copy)]
struct Endpoint<'a> {
    representation: LibraryRep,
    dimension: AtomView<'a>,
    index: AtomView<'a>,
    // Origin gates lazy replacement, independently of slot compatibility.
    metric_source: bool,
}

impl<'a> Endpoint<'a> {
    fn parse(value: AtomView<'a>, slots: &mut SlotMatcher) -> Option<Self> {
        let SlotMatch::Explicit(view) = slots.classify(value) else {
            return None;
        };
        Some(Self {
            representation: slots.representation(view).ok()?,
            dimension: view.dimension(),
            index: view.index(),
            metric_source: false,
        })
    }

    fn matches(&self, other: &Self) -> bool {
        self.index == other.index && self.compatible(other)
    }

    fn compatible(&self, other: &Self) -> bool {
        self.dimension == other.dimension && self.representation.matches(&other.representation)
    }

    fn same_index(&self, other: &Self) -> bool {
        self.index == other.index
            && self.dimension == other.dimension
            && self.representation.base() == other.representation.base()
    }
}

enum SlotReplacement {
    Absent,
    Replaced(Atom),
    Ambiguous,
}

// Chosen source and partner positions and their replacement.
type ContractionCandidate = (usize, usize, Atom);

struct ContractionRole {
    source: bool,
    partner: bool,
}

#[derive(Clone)]
struct PlannedScope {
    graph: Arc<PlanningNetwork<Atom>>,
    // A selected or unadmitted scope may have no exact root among its graph's facts.
    fallback_root: Option<Atom>,
}

impl PlannedScope {
    fn matches(&self, source: AtomView<'_>) -> bool {
        match &self.fallback_root {
            Some(root) => root.as_view() == source,
            None => self
                .graph
                .admission
                .as_ref()
                .is_some_and(|facts| facts.owns_expression(source)),
        }
    }
}

/// Construction witnesses emitted during one `SlotContraction` pass.
///
/// Per-leaf port witnesses coalesce into `leaves`, while composite rewrites
/// retain full `TensorProofs` in `subtrees`. Lookup checks `leaves` before
/// reverse-chronological `subtrees` and the admitted source; publication
/// projects only entries whose exact expression bytes survive in the output.
#[derive(Clone, Default)]
pub(super) struct GeneratedFacts {
    leaves: TensorProofs,
    has_leaves: bool,
    subtrees: Vec<TensorProofs>,
}

impl GeneratedFacts {
    pub(super) fn clear(&mut self) {
        *self = Self::default();
    }

    pub(super) fn retain_leaf_ports(
        &mut self,
        expression: AtomView<'_>,
        ports: Vec<Atom>,
    ) -> Result<(), TensorInferenceError> {
        if self.has_leaves
            && matches!(expression, AtomView::Fun(_))
            && self
                .leaves
                .leaf_interfaces
                .with_fact(expression, |positive, existing| {
                    positive && existing.eq(ports.iter().map(Atom::as_view))
                })
                == Some(true)
        {
            return Ok(());
        }
        self.leaves.retain_leaf_ports(expression, ports)?;
        self.has_leaves = true;
        Ok(())
    }

    pub(super) fn push_proofs(&mut self, proofs: TensorProofs) {
        self.subtrees.push(proofs);
    }

    fn leaf_fact(
        &self,
        expression: AtomView<'_>,
        source: Option<&TensorProofs>,
    ) -> Option<(bool, Vec<Atom>)> {
        if self.has_leaves
            && let Some(fact) = self.leaves.leaf_interfaces.fact(expression)
        {
            return Some(fact);
        }
        self.subtrees
            .iter()
            .rev()
            .chain(source)
            .find_map(|proofs| proofs.leaf_interfaces.fact(expression))
    }

    fn leaf_caches(&self) -> impl Iterator<Item = LeafInterfaceCache> + '_ {
        self.leaves
            .leaf_interfaces
            .read_cache()
            .filter(|_| self.has_leaves)
            .into_iter()
            .chain(
                self.subtrees
                    .iter()
                    .filter_map(|proofs| proofs.leaf_interfaces.read_cache()),
            )
    }

    fn into_sources(mut self) -> Vec<TensorProofs> {
        if self.has_leaves {
            self.subtrees.insert(0, self.leaves);
        }
        self.subtrees
    }
}

#[derive(Clone)]
pub(crate) struct SlotContraction {
    metric: Symbol,
    proj: Symbol,
    metrics: bool,
    expand: bool,
    expand_scalars: bool,
    dot_notation: bool,
    representations: Option<Vec<LibraryRep>>,
    observations: Option<Arc<DomainObservations>>,
    graph: Option<PlannedScope>,
    interfaces: Option<LeafInterfaceCache>,
    source_interfaces: OnceCell<Option<LeafInterfaceCache>>,
    proofs: Option<TensorProofs>,
    // Per-operation construction witnesses. Publication drains and filters
    // these records; input proof owners are never mutated with output syntax.
    generated: RefCell<GeneratedFacts>,
    indices: OnceCell<ParseState<AbstractIndex>>,
    // The admitted source, whose written spellings reserve observed indices
    // with normalization callbacks without serializing their identities.
    reservation_source: Option<Atom>,
    tags: &'static SpensoTags,
    projectors: [Symbol; 3],
}

impl SlotContraction {
    pub(crate) fn new() -> Self {
        Self {
            metric: ETS.metric,
            proj: ETS.proj,
            metrics: true,
            expand: true,
            expand_scalars: false,
            dot_notation: false,
            representations: None,
            observations: None,
            proofs: None,
            generated: RefCell::default(),
            graph: None,
            interfaces: None,
            source_interfaces: OnceCell::new(),
            indices: Default::default(),
            reservation_source: None,
            tags: &SPENSO_TAG,
            projectors: [*shadowing::CYCLIC, *shadowing::ORDERED, *shadowing::SYM],
        }
    }

    pub(crate) fn configured(metrics: bool, representations: Option<&[LibraryRep]>) -> Self {
        Self {
            metrics,
            representations: representations.map(<[LibraryRep]>::to_vec),
            ..Self::new()
        }
    }

    pub(crate) fn observed(mut self, observations: &Arc<DomainObservations>) -> Self {
        self.observations = Some(Arc::clone(observations));
        self
    }

    /// Carry admitted regional boundaries into every local contraction; emitted factors never need another admission pass.
    pub(crate) fn admitted(mut self, source: &SymbolicTensor<PartialStructure>) -> Self {
        self.generated.get_mut().clear();
        self.graph = None;
        self.interfaces = None;
        self.source_interfaces = OnceCell::new();
        self.proofs = Some(source.proofs.clone());
        let observations = source.reduction_observations();
        self.reservation_source = observations
            .reserved_indices
            .iter()
            .any(AbstractIndex::has_normalization_callback)
            .then(|| source.expression.clone());
        self.observed(observations)
    }

    pub(crate) fn normalization_matcher(&self) -> SlotMatcher {
        if self.proofs.is_none() && self.interfaces.is_none() {
            return SlotMatcher::default();
        }
        let source = self
            .source_interfaces
            .get_or_init(|| {
                self.interfaces.clone().or_else(|| {
                    self.proofs
                        .as_ref()
                        .and_then(|proofs| proofs.leaf_interfaces.read_cache())
                })
            })
            .clone();
        let generated = self.generated.borrow();
        SlotMatcher::with_leaf_interfaces(source.into_iter().chain(generated.leaf_caches()))
    }

    /// Open the bracket scopes of `expression`, drawing the dummies that
    /// [`BracketNormalizer`] freshens from this operation's allocator. Each
    /// tensor with a freshened dummy keeps the port witness of its source
    /// leaf with that dummy renamed alike, as `T(d, d)` keeps the paired ports
    /// of `T(y, y)`, so later stages read it as they read its source.
    pub(super) fn normalize_brackets(&self, expression: AtomView<'_>) -> Atom {
        let (normalized, freshened) = BracketNormalizer::with_matcher_and_dummies(
            expression,
            self.normalization_matcher(),
            self.dummy_state(),
        );
        if !freshened.is_empty() {
            self.retain_freshened_leaves(normalized.as_view(), &freshened);
        }
        normalized
    }

    /// Multiply independently contracted factors, freshening a dummy that one
    /// of them closes and another uses with this operation's allocator, see
    /// [`BracketNormalizer::join_with_dummies`]. Freshened leaves keep their
    /// port witnesses as in [`Self::normalize_brackets`].
    pub(super) fn join_factors(&self, factors: Vec<Atom>) -> Atom {
        let (joined, freshened) = BracketNormalizer::join_with_dummies(
            factors,
            self.normalization_matcher(),
            self.dummy_state(),
        );
        if !freshened.is_empty() {
            self.retain_freshened_leaves(joined.as_view(), &freshened);
        }
        joined
    }

    /// Freshen each dummy of `colliding` that the independently reduced
    /// factor `value` closes, with this operation's allocator: a sibling
    /// writes that name again, as `k(y)` beside the reduced sum `2 T(y, y)`.
    /// Freshened leaves keep their port witnesses as in
    /// [`Self::normalize_brackets`]. Returns `None` if a bare reservation
    /// writes a colliding dummy.
    pub(super) fn freshen_closed(
        &self,
        value: AtomView<'_>,
        colliding: &[Slot<LibraryRep, AbstractIndex>],
    ) -> Option<Atom> {
        let (freshened, leaves) = BracketNormalizer::freshen_closed_with_dummies(
            value,
            colliding,
            self.normalization_matcher(),
            self.dummy_state(),
        )?;
        if !leaves.is_empty() {
            self.retain_freshened_leaves(freshened.as_view(), &leaves);
        }
        Some(freshened)
    }

    /// Retain the port witness of each freshened leaf in `value`: the facts of
    /// its exact source leaf, as freshening recorded it, with each freshened
    /// dummy renamed alike. The source is never rebuilt from its slots, which
    /// would replay index callbacks and respell `label(7, 0)` as `label(7)`.
    /// Each freshened dummy keeps its base representation and dimension: a
    /// port of another representation or dimension that writes the same name,
    /// as the color port `cof(3, i)` beside the Lorentz pair `mink(4, i)`,
    /// keeps that name in the expression and in the retained witness.
    /// A symmetry normalizer may permute the renamed arguments and factor
    /// out a sign, as `T(d, d, a)` becomes `T(a, d, d)`: the witness follows
    /// that permutation, see [`TensorProofs::raw_ports_after_argument_permutation`].
    fn retain_freshened_leaves(&self, value: AtomView<'_>, freshened: &[FreshenedLeaf]) {
        let mut generated = self.generated.borrow_mut();
        value.visitor(&mut |node| {
            if !matches!(node, AtomView::Fun(_)) {
                return true;
            }
            // One dummy may have been freshened apart in several factors:
            // each renamed leaf keeps the renaming of its own source.
            let Some(leaf) = freshened
                .iter()
                .rev()
                .find(|leaf| leaf.renamed_leaf() == Some(node))
            else {
                return true;
            };
            if let AtomView::Fun(source) = leaf.source.as_view()
                && let Some((true, ports)) =
                    generated.leaf_fact(leaf.source.as_view(), self.proofs.as_ref())
            {
                let rename = |value: AtomView<'_>| {
                    if let Ok(mut slot) = Slot::<LibraryRep, AbstractIndex>::try_from(value)
                        && let Some(&(_, fresh)) = leaf.dummies.iter().find(|(dummy, _)| {
                            slot.rep().base() == dummy.rep().base() && slot.aind() == dummy.aind()
                        })
                    {
                        slot.aind = fresh;
                        slot.to_atom()
                    } else {
                        value.to_owned()
                    }
                };
                let ports = ports
                    .iter()
                    .map(|port| rename(port.as_view()))
                    .collect::<Vec<_>>();
                // The renamed arguments in source order, before normalization.
                let supplied = source.iter().map(rename).collect::<Vec<_>>();
                let supplied = supplied.iter().map(Atom::as_view).collect::<Vec<_>>();
                // A witness that matches no permutation, or that is rejected,
                // leaves the leaf to ordinary inference.
                if let Some((target, ports)) =
                    TensorProofs::raw_ports_after_argument_permutation(&supplied, node, &ports)
                    && target.get_symbol() == source.get_symbol()
                {
                    let _ = generated.retain_leaf_ports(node, ports);
                }
            }
            false
        });
    }

    fn take_generated(
        &self,
        expression: AtomView<'_>,
        interface: PartialStructure,
    ) -> TensorProofs {
        let generated = self.generated.take().into_sources();
        let mut proofs = self.proofs.clone().unwrap_or_default();
        if generated.is_empty() && proofs.owns_published_interface(expression, &interface) {
            return proofs;
        }
        proofs.publish_interfaces(expression, interface, generated.iter());
        proofs
    }

    /// Publish an ordered rewrite using its source boundary and generated leaves.
    pub(crate) fn finish_tensor(
        &self,
        source: &SymbolicTensor<PartialStructure>,
        expression: Atom,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorInferenceError> {
        let generated = self.generated.take().into_sources();
        let proofs = self.proofs.as_ref().ok_or_else(|| {
            TensorInferenceError::invalid("slot contraction requires an admitted source")
        })?;
        source
            .borrowed_with_proofs(proofs)
            .with_generated_expression("slot contraction", expression, &generated)
    }

    pub(crate) fn expanding(mut self, expand: bool) -> Self {
        self.expand = expand;
        self
    }

    /// Expand small composite scalar spectators over their base variables
    /// inside factorized frontiers (see `ContractSettings::expand_scalar_spectators`).
    pub(crate) fn expanding_scalars(mut self, expand: bool) -> Self {
        self.expand_scalars = expand;
        self
    }

    /// Emit closed scalar products of factorized frontiers in dot notation
    /// (see `ContractSettings::dot_notation`).
    pub(crate) fn emitting_dots(mut self, dots: bool) -> Self {
        self.dot_notation = dots;
        self
    }

    pub(crate) fn planned(
        mut self,
        source: AtomView<'_>,
        graph: Arc<PlanningNetwork<Atom>>,
        interfaces: Option<LeafInterfaceCache>,
    ) -> Self {
        let owns_root = graph
            .admission
            .as_ref()
            .is_some_and(|facts| facts.owns_expression(source));
        self.graph = Some(PlannedScope {
            graph,
            fallback_root: (!owns_root).then(|| source.to_owned()),
        });
        self.source_interfaces = OnceCell::new();
        self.interfaces = interfaces;
        self
    }

    fn permits(&self, representation: LibraryRep) -> bool {
        self.representations.as_ref().is_none_or(|allowed| {
            allowed
                .iter()
                .any(|candidate| candidate.base() == representation.base())
        })
    }

    /// The operation's dummy allocator, reserving every observed index.
    ///
    /// Serializing an observed index whose head carries a normalization
    /// callback would replay that callback and could respell its identity,
    /// as `label(7, 0)` becomes `label(7)`. As in
    /// [`SymbolicTensor::reserve_indices`](crate::tensor::SymbolicTensor),
    /// such indices are reserved by their written spellings in the admitted
    /// source instead. Without an admitted source, as for bare observations,
    /// the serialized identity remains the only available reservation.
    fn dummy_state(&self) -> &ParseState<AbstractIndex> {
        self.indices.get_or_init(|| {
            let state = ParseState::default();
            if let Some(observed) = &self.observations {
                let mut written_callback = false;
                for &index in &observed.reserved_indices {
                    if self.reservation_source.is_some() && index.has_normalization_callback() {
                        written_callback = true;
                    } else {
                        state.reserve_index(index);
                    }
                }
                if written_callback && let Some(source) = &self.reservation_source {
                    state.reserve_indices(source.as_view());
                }
            }
            state
        })
    }

    /// Expand admitted scalar sums without constructing or reducing tensor ports.
    pub(crate) fn expand_scalar_sum(view: AtomView<'_>) -> Option<Atom> {
        if !matches!(view, AtomView::Add(_)) {
            return None;
        }
        let mut slots = SlotMatcher::default();
        Self::new().materialize_scalar_sum(view, &mut slots)
    }

    /// Contract explicit metrics and optional vectors while preserving scalar factors.
    /// Dot normalization, including metric traces and powers, remains a
    /// prerequisite stage owned by the caller.
    pub(crate) fn run(&self, view: AtomView<'_>, chain_like: bool, rank_one: bool) -> Atom {
        if rank_one && self.observations.is_none() && view.contains_symbol(self.tags.chain) {
            self.dummy_state().reserve_indices(view);
        }
        let mut current = view.to_owned();
        let mut slots = SlotMatcher::default();
        // SlotMatcher has already initialized these predefined bundles. Retain
        // their handles instead of probing Symbolica's state on every candidate.
        let contractor = self;
        loop {
            if let AtomView::Mul(product) = current.as_view()
                && let Some(next) =
                    contractor.contract_product(product, chain_like, rank_one, &mut slots, None)
            {
                if next == current {
                    return next;
                }
                current = next;
                // A tensor normalizer can expose another factor, for example
                // the sign of a reordered epsilon. Recheck the normalized
                // product before pruning the root from the nested walk.
                continue;
            }
            // The root product was already checked. A visitor can prune slot
            // payloads without causing replace_map to rebuild their ancestors.
            let mut root = true;
            let mut found = false;
            current.visitor(&mut |atom| {
                let is_root = mem::replace(&mut root, false);
                if found {
                    return false;
                }
                match atom {
                    AtomView::Mul(product) if !is_root => {
                        found = contractor
                            .find_contraction(
                                product.iter(),
                                chain_like,
                                rank_one,
                                &mut slots,
                                None,
                            )
                            .is_some();
                    }
                    AtomView::Fun(_) if !matches!(slots.classify(atom), SlotMatch::Other) => {
                        return false;
                    }
                    _ => {}
                }
                !found
            });
            if !found {
                return current;
            }
            let next =
                contractor.contract_nested(current.as_view(), chain_like, rank_one, &mut slots);
            if next == current {
                return next;
            }
            current = next;
        }
    }

    /// Contract every product nested in `value`. A power contracts its base
    /// and its exponent as independent scopes. Rebuilding it distributes the
    /// power over the factors of its base; the base therefore keeps indexed
    /// factors which sum an index in one bracket scope. A sum contracts its
    /// summands as well; one that collapses into a single term keeps that
    /// scope in the same way.
    fn contract_nested(
        &self,
        value: AtomView<'_>,
        chain_like: bool,
        rank_one: bool,
        slots: &mut SlotMatcher,
    ) -> Atom {
        value.replace_map(|atom, _, out| match atom {
            AtomView::Mul(product) => {
                if let Some(contracted) =
                    self.contract_product(product, chain_like, rank_one, slots, None)
                {
                    **out = contracted;
                }
            }
            AtomView::Add(sum) => {
                // A sum is the dummy scope of its summands. Contracted
                // summands can collapse it into one term, as 2 T(y, y) from
                // g(x, y) T(x, y) + g(w, y) T(w, y), which would otherwise
                // join the enclosing product: the next pass then absorbs a
                // sibling such as k(y) into the trace. The collapsed term
                // keeps its scope, which bracket normalization reopens,
                // freshening a closed dummy that a sibling reuses.
                let summands = sum
                    .iter()
                    .map(|summand| self.contract_nested(summand, chain_like, rank_one, slots))
                    .collect::<Vec<_>>();
                if sum
                    .iter()
                    .zip(&summands)
                    .all(|(summand, contracted)| summand == contracted.as_view())
                {
                    out.set_from_view(&atom);
                    return;
                }
                let contracted = Atom::sum(summands);
                **out = if matches!(contracted.as_view(), AtomView::Add(_)) {
                    contracted
                } else {
                    BracketNormalizer::power_base(contracted)
                };
            }
            AtomView::Pow(power) => {
                // Setting the output prunes the traversal of both children,
                // so the exponent is contracted here as well as the base.
                let (base, exponent) = power.get_base_exp();
                let contracted_base = self.contract_nested(base, chain_like, rank_one, slots);
                let contracted_exponent =
                    self.contract_nested(exponent, chain_like, rank_one, slots);
                if contracted_base.as_view() == base && contracted_exponent.as_view() == exponent {
                    out.set_from_view(&atom);
                } else {
                    // An exponent that contracts to one, such as
                    // 1 + p.q - p.q, leaves its base without a power. A base
                    // that closes a dummy keeps its scope here: the enclosing
                    // product may reuse that dummy, as k(y) beside T(y, y)
                    // does. Bracket normalization reopens that scope and
                    // freshens a dummy which a sibling reuses.
                    **out = BracketNormalizer::scoped_power(
                        contracted_base,
                        contracted_exponent.as_view(),
                    );
                }
            }
            AtomView::Fun(_) if !matches!(slots.classify(atom), SlotMatch::Other) => {
                out.set_from_view(&atom);
            }
            _ => {}
        })
    }

    /// Finish scalar metadata in its original tensor constructor. The written
    /// port positions survive this local rewrite even when its enclosing leaf
    /// acquires a new key. User-normalized terms retain their ordered schedule.
    fn contract_leaf_metadata<'a>(
        &self,
        view: AtomView<'a>,
        rewrite: &SchoonschipWithSettings<'_>,
    ) -> AtomOrView<'a> {
        let Some(proofs) = &self.proofs else {
            return AtomOrView::View(view);
        };
        if !self
            .observations
            .as_ref()
            .is_some_and(|facts| facts.candidates.intrinsic)
        {
            return AtomOrView::View(view);
        }
        let mut matcher = SlotMatcher::default();
        let mut has_work = false;
        view.visitor(&mut |node| {
            if has_work {
                return false;
            }
            let AtomView::Fun(function) = node else {
                return true;
            };
            if !matches!(matcher.classify(node), SlotMatch::Other) {
                return false;
            }
            if function.get_symbol().has_tag(&self.tags.tensor)
                && !function.get_symbol().has_tag(&self.tags.rank1)
                && proofs
                    .leaf_interfaces
                    .with_fact(node, |tensorial, ports| {
                        tensorial
                            && function.iter().any(|argument| {
                                !matches!(argument, AtomView::Num(_) | AtomView::Var(_))
                                    && !ports.clone().any(|port| port == argument)
                                    && InterfaceInference::has_structured_syntax(argument)
                            })
                    })
                    .unwrap_or(false)
            {
                has_work = true;
                return false;
            }
            true
        });
        if !has_work {
            return AtomOrView::View(view);
        }
        AtomOrView::Atom(view.replace_map(|node, _, out| {
            let AtomView::Fun(function) = node else {
                return;
            };
            if !matches!(matcher.classify(node), SlotMatch::Other) {
                out.set_from_view(&node);
                return;
            }
            if !function.get_symbol().has_tag(&self.tags.tensor)
                || function.get_symbol().has_tag(&self.tags.rank1)
            {
                return;
            }
            let Some((true, ports)) = proofs.leaf_interfaces.fact(node) else {
                return;
            };
            let mut changed = false;
            let arguments = function
                .iter()
                .map(|argument| {
                    if !matches!(argument, AtomView::Num(_) | AtomView::Var(_))
                        && !ports.iter().any(|port| port.as_view() == argument)
                        && InterfaceInference::has_structured_syntax(argument)
                    {
                        let updated = rewrite.run_observed::<0>(argument, None, self);
                        changed |= updated.as_view() != argument;
                        updated
                    } else {
                        argument.to_owned()
                    }
                })
                .collect::<Vec<_>>();
            if !changed {
                return;
            }
            let result = FunctionBuilder::new(function.get_symbol())
                .add_args(&arguments)
                .finish();
            let supplied = arguments.iter().map(Atom::as_view).collect::<Vec<_>>();
            if let Some((target, ports)) = TensorProofs::raw_ports_after_argument_permutation(
                &supplied,
                result.as_view(),
                &ports,
            ) && target.get_symbol() == function.get_symbol()
            {
                let _ = self
                    .generated
                    .borrow_mut()
                    .retain_leaf_ports(target.as_view(), ports);
            }
            **out = result;
        }))
    }

    /// A flat product of explicit ports needs only slot substitution. Sums,
    /// powers, compact notation and scalar function payloads retain the general
    /// scope planner. The caller must separately establish intrinsic admission.
    pub(crate) fn explicit_product(view: AtomView<'_>) -> Option<MulView<'_>> {
        let AtomView::Mul(product) = view else {
            return None;
        };
        let mut slots = SlotMatcher::default();
        product
            .iter()
            .all(|factor| match factor {
                AtomView::Num(_) | AtomView::Var(_) => true,
                AtomView::Fun(function) => function
                    .iter()
                    .all(|arg| matches!(slots.classify(arg), SlotMatch::Explicit(_))),
                _ => false,
            })
            .then_some(product)
    }

    /// Absorb only sources incident to selected identity factors. As a metric
    /// moves a selected port, the next metric on its path becomes incident;
    /// disconnected sources and foreign tensors are never rewritten.
    pub(crate) fn prerequisite_product(
        &self,
        source: AtomView<'_>,
        selected: &mut dyn FnMut(AtomView<'_>) -> bool,
        allowed_vector: &dyn Fn(LibraryRep) -> bool,
        rank_one: bool,
    ) -> Option<Atom> {
        let product = Self::explicit_product(source)?;
        let mut slots = SlotMatcher::default();
        // Each entry records source eligibility and selected partner status.
        let selection = product
            .iter()
            .map(|factor| {
                let eligible = match factor {
                    AtomView::Fun(function) => {
                        function.get_symbol() == self.metric
                            || self.rank_one_endpoint(function, &mut slots).is_some_and(
                                |(_, endpoint)| allowed_vector(endpoint.representation),
                            )
                    }
                    _ => false,
                };
                ContractionRole {
                    source: eligible,
                    partner: selected(factor),
                }
            })
            .collect();
        Some(
            self.contract_product(product, true, rank_one, &mut slots, Some(selection))
                .unwrap_or_else(|| source.to_owned()),
        )
    }

    // Normalize each changed tensor immediately, but rebuild the surrounding
    // product only after its contractions finish. Unchanged factors remain
    // borrowed, including potentially large scalar spectators.
    fn contract_product(
        &self,
        product: MulView<'_>,
        chain_like: bool,
        rank_one: bool,
        slots: &mut SlotMatcher,
        mut selection: Option<Vec<ContractionRole>>,
    ) -> Option<Atom> {
        let mut contraction = self.find_contraction(
            product.iter(),
            chain_like,
            rank_one,
            slots,
            selection.as_deref(),
        )?;
        let mut factors: Vec<_> = product.iter().map(AtomOrView::View).collect();
        loop {
            let (source, partner, replacement) = contraction;
            if replacement.is_zero() {
                return Some(Atom::Zero);
            }
            factors[partner] = AtomOrView::Atom(replacement);
            factors.remove(source);
            if let Some(selection) = &mut selection {
                selection.remove(source);
            }
            let Some(next) = self.find_contraction(
                factors.iter().map(AtomCore::as_atom_view),
                chain_like,
                rank_one,
                slots,
                selection.as_deref(),
            ) else {
                let result = Atom::product(factors);
                return Some(result);
            };
            contraction = next;
        }
    }

    /// Pass a compact vector through the unique open port of a dot operand.
    /// The operand can contain matrix connections hidden by its scalar dot scope.
    /// Reuse the positional interface rewriter: no dummy indices or distribution
    /// are needed, and callbacks retain their normal handling.
    pub(crate) fn contract_inner_products(&self, source: AtomView<'_>) -> Atom {
        if !source.contains_symbol(self.tags.dot) {
            return source.to_owned();
        }
        let mut slots = SlotMatcher::default();
        source.replace_map(|value, _, output| {
            let AtomView::Fun(dot) = value else { return };
            if dot.get_symbol() != self.tags.dot || dot.get_nargs() != 2 { return }
            let arguments = dot.iter().collect::<Vec<_>>();
            for (vector, operand) in [(arguments[0], arguments[1]), (arguments[1], arguments[0])] {
                let AtomView::Fun(vector_function) = vector else { continue };
                if !vector_function.get_symbol().has_tag(&self.tags.rank1)
                    || matches!(operand, AtomView::Fun(f) if f.get_symbol().has_tag(&self.tags.rank1))
                { continue }
                let Some(port) = slots.vector_argument(vector_function) else { continue };
                let Ok(representation) = slots.parse_representation::<LibraryRep>(port) else { continue };
                if !self.permits(representation.rep) { continue }
                let Some(proofs) = self.proofs.as_ref() else { continue };
                let Some(interface) = proofs.admitted_interface(operand) else { continue };
                let ports = interface.logical_slots();
                let [target] = ports.as_slice() else { continue };
                if matches!(target.aind, PartialIndex::Explicit(_)) || !target.rep().matches(&representation) { continue }
                let Some(operand) = proofs.region_with_interface(operand, interface) else { continue };
                if let Ok((result, produced)) = composition::rewrite_interface_parts(
                    &operand,
                    &HashMap::from([(0, vector.to_owned())]),
                    Some(self.dummy_state()),
                ) {
                    self.generated.borrow_mut().push_proofs(produced);
                    **output = result;
                    return;
                }
            }
        })
    }

    fn find_contraction<'a>(
        &self,
        factors: impl Iterator<Item = AtomView<'a>> + Clone,
        chain_like: bool,
        rank_one: bool,
        slots: &mut SlotMatcher,
        selection: Option<&[ContractionRole]>,
    ) -> Option<ContractionCandidate> {
        // Preserve metric-first contraction. Canonical products already expose
        // their factors, so finding a source needs no commutative pattern search.
        for (position, factor) in factors.clone().enumerate() {
            let AtomView::Fun(function) = factor else {
                continue;
            };
            if !self.metrics
                || function.get_symbol() != self.metric
                || selection.is_some_and(|selection| !selection[position].source)
            {
                continue;
            }
            let mut arguments = function.iter();
            if arguments.len() != 2 {
                continue;
            }
            let first = arguments.next().unwrap();
            let second = arguments.next().unwrap();
            let first_slot = Endpoint::parse(first, slots);
            let second_slot = Endpoint::parse(second, slots);
            if let (Some(first), Some(second)) = (first_slot, second_slot)
                && (!first.compatible(&second) || first.matches(&second))
            {
                continue;
            }
            if first_slot.is_none() && second_slot.is_none() {
                continue;
            }
            for (source, replacement) in [(first_slot, second), (second_slot, first)] {
                if let Some(source) = source
                    && self.permits(source.representation)
                    && let Some(replaced) = self.replace_partner(
                        factors.clone().enumerate().filter(|(partner, _)| {
                            selection.is_none_or(|selection| selection[*partner].partner)
                        }),
                        position,
                        Endpoint {
                            metric_source: true,
                            ..source
                        },
                        &|| replacement.to_owned(),
                        chain_like,
                        slots,
                    )
                {
                    return Some(replaced);
                }
            }
        }
        if self.metrics
            && let Some(contraction) = self.find_projection(factors.clone(), slots, selection)
        {
            return Some(contraction);
        }
        if rank_one {
            for (position, factor) in factors.clone().enumerate() {
                let AtomView::Fun(function) = factor else {
                    continue;
                };
                let Some((slot_position, source)) = self.rank_one_endpoint(function, slots) else {
                    continue;
                };
                if !self.permits(source.representation)
                    || selection.is_some_and(|selection| !selection[position].source)
                {
                    continue;
                }
                // Construct the compact vector only after finding a partner.
                if let Some(replaced) = self.replace_partner(
                    factors.clone().enumerate().filter(|(partner, _)| {
                        selection.is_none_or(|selection| selection[*partner].partner)
                    }),
                    position,
                    source,
                    &|| {
                        let stripped = source.representation.base().to_symbolic([source.dimension]);
                        self.replace_argument(function, slot_position, stripped)
                    },
                    chain_like,
                    slots,
                ) {
                    return Some(replaced);
                }
            }
        }
        // Substitution can leave a metric inside a factored sum while its
        // tensor partner sits outside, for example (g(a,b)*g(c,d) -
        // g(a,d)*g(c,b))*epsilon(a,e,f,h). Pass only that partner through the
        // sum; unrelated products retain their factorization. A normalized
        // metric with a compact vector becomes a rank-one source instead.
        // When distribution is permitted, the partner can itself be a sum
        // exposing the slot in every term, as in
        // (p(a)+q(a))*(r(a)+epsilon(a,b,c,d)), whose antisymmetric tensor the
        // component planner declines. Each source term then substitutes into
        // its own copy of that sum.
        for (source, factor) in factors.clone().enumerate() {
            if !matches!(factor, AtomView::Add(_)) {
                continue;
            }
            for (partner, tensor) in factors.clone().enumerate() {
                let admitted = match tensor {
                    AtomView::Fun(function) => function.get_symbol() != self.metric,
                    AtomView::Add(_) => self.expand && partner != source,
                    _ => false,
                };
                if admitted
                    && let Some(replacement) =
                        self.contract_linear_source(factor, tensor, chain_like, rank_one, slots)
                {
                    return Some((partner, source, replacement));
                }
            }
        }
        None
    }

    fn contract_linear_source(
        &self,
        expression: AtomView<'_>,
        partner: AtomView<'_>,
        chain_like: bool,
        rank_one: bool,
        slots: &mut SlotMatcher,
    ) -> Option<Atom> {
        match expression {
            AtomView::Fun(function)
                if function.get_symbol() == self.metric
                    || function.get_symbol() == self.proj
                    || ((rank_one || self.is_projection(partner))
                        && function.get_symbol().has_tag(&self.tags.rank1)) =>
            {
                self.find_contraction(
                    [expression, partner].into_iter(),
                    chain_like,
                    rank_one,
                    slots,
                    None,
                )
                .map(|(_, _, result)| result)
            }
            AtomView::Add(sum) => {
                // Every branch must absorb the partner before it can be
                // removed from the surrounding product. A refused sum leaves
                // every branch and the external partner unchanged.
                let mut terms = Vec::new();
                for term in sum.iter() {
                    let term =
                        self.contract_linear_source(term, partner, chain_like, rank_one, slots)?;
                    terms.push(term);
                }
                Some(Atom::sum(terms))
            }
            AtomView::Mul(product) => {
                if Self::closes_partner_index(expression, partner, slots) {
                    return None;
                }
                for (position, factor) in product.iter().enumerate() {
                    if let Some(replaced) =
                        self.contract_linear_source(factor, partner, chain_like, rank_one, slots)
                    {
                        return Some(Atom::product(product.iter().enumerate().map(
                            |(i, factor)| {
                                if i == position {
                                    replaced.as_view()
                                } else {
                                    factor
                                }
                            },
                        )));
                    }
                }
                None
            }
            _ => None,
        }
    }

    /// Whether `product` itself closes an index of `partner`: two of its
    /// factors, or one self-loop factor, use it. That index is then a dummy of
    /// the product, while the partner's equal name belongs to an outer scope.
    /// Absorbing the partner moves every one of its indices into the product,
    /// so even an index other than the contracted one would be captured, as
    /// [`Self::replace_linear`] refuses for a metric. An index that a nested sum
    /// or power closes stays in that scope and does not block the partner.
    /// The written slots of both decide this; no interface is inferred. Scalar
    /// metadata of the partner, such as `meta(mink(4, x))`, writes no port.
    fn closes_partner_index(
        product: AtomView<'_>,
        partner: AtomView<'_>,
        slots: &mut SlotMatcher,
    ) -> bool {
        WrittenIndexUses::term(product, slots).closes_any(&WrittenIndexUses::term(partner, slots))
    }

    /// Whether a metric substitution captured its replacement index: the
    /// rewritten scope uses one index a third time, as `p(x) q(x) p(y)` does
    /// when `y` becomes `x`. Its own `x` was a dummy that the scope closed.
    fn captures(value: AtomView<'_>, slots: &mut SlotMatcher) -> bool {
        WrittenIndexUses::term(value, slots).most() > 2
    }

    fn is_projection(&self, value: AtomView<'_>) -> bool {
        matches!(value, AtomView::Fun(function)
            if function.get_symbol() == self.proj && function.get_nargs() == 2)
    }

    /// Find a projection whose summed index disappears against another
    /// projection or a vector. Unlike a metric, a projection never renames a
    /// slot of a general tensor, whose components may extend past its target.
    fn find_projection<'a>(
        &self,
        factors: impl Iterator<Item = AtomView<'a>> + Clone,
        slots: &mut SlotMatcher,
        selection: Option<&[ContractionRole]>,
    ) -> Option<ContractionCandidate> {
        for (position, factor) in factors.clone().enumerate() {
            if !self.is_projection(factor)
                || selection.is_some_and(|selection| !selection[position].source)
            {
                continue;
            }
            for (partner, tensor) in factors.clone().enumerate() {
                if partner == position || selection.is_some_and(|roles| !roles[partner].partner) {
                    continue;
                }
                let (AtomView::Fun(projection), AtomView::Fun(tensor)) = (factor, tensor) else {
                    continue;
                };
                if let Some(result) = self.contract_projection(projection, tensor, slots) {
                    return Some((position, partner, result));
                }
            }
        }
        None
    }

    /// Sum the index that a projection shares with another projection or with a
    /// vector, if the result has no summed index. `Π(a, m) v(m)` restricts the
    /// vector onto a smaller space `a`; its inclusion into a larger one stays.
    fn contract_projection(
        &self,
        projection: FunView<'_>,
        partner: FunView<'_>,
        slots: &mut SlotMatcher,
    ) -> Option<Atom> {
        for middle in 0..2 {
            let SlotMatch::Explicit(slot) = slots.classify(projection.get(middle)) else {
                continue;
            };
            if slot.is_concrete_index() {
                continue;
            }
            let source = Endpoint::parse(projection.get(middle), slots)?;
            if !self.permits(source.representation) {
                continue;
            }
            let outer = projection.get(1 - middle);
            if let Some((position, endpoint)) = self.rank_one_endpoint(partner, slots) {
                if !source.matches(&endpoint) {
                    continue;
                }
                let compact = source.representation.base().to_symbolic([source.dimension]);
                let vector = self.replace_argument(partner, position, compact);
                let result = ETS.proj_literal(outer, &vector);
                if !self.is_projection(result.as_view()) {
                    self.retain_pairing_ports(result.as_view(), slots);
                    return Some(result);
                }
                continue;
            }
            if !self.is_projection(partner.as_view()) {
                return None;
            }
            for other in 0..2 {
                if !Endpoint::parse(partner.get(other), slots)
                    .is_some_and(|endpoint| source.matches(&endpoint))
                {
                    continue;
                }
                let other_outer = partner.get(1 - other);
                let (_, first) = slots.port_representation(outer)?;
                let (_, second) = slots.port_representation(other_outer)?;
                match ProjectionProduct::new(first, source.dimension, second) {
                    Some(ProjectionProduct::Zero) => return Some(Atom::Zero),
                    Some(ProjectionProduct::Outer) => {
                        let result = ETS.proj_literal(outer, other_outer);
                        self.retain_pairing_ports(result.as_view(), slots);
                        return Some(result);
                    }
                    None => {}
                }
            }
        }
        None
    }

    /// Whether [`Self::contract_projection`] can sum an index shared by these
    /// factors, judged from their spaces without building the result.
    fn projection_composes(&self, projection: FunView<'_>, partner: FunView<'_>) -> bool {
        let mut slots = SlotMatcher::default();
        let vector = self.rank_one_endpoint(partner, &mut slots);
        if vector.is_none() && !self.is_projection(partner.as_view()) {
            return false;
        }
        (0..2).any(|middle| {
            let outer = projection.get(1 - middle);
            let Some((source, (_, first))) = Endpoint::parse(projection.get(middle), &mut slots)
                .zip(slots.port_representation(outer))
            else {
                return false;
            };
            if !self.permits(source.representation) {
                return false;
            }
            if let Some((_, endpoint)) = &vector {
                return source.matches(endpoint)
                    && projection::is_subspace(first, source.dimension);
            }
            (0..2).any(|other| {
                Endpoint::parse(partner.get(other), &mut slots)
                    .is_some_and(|endpoint| source.matches(&endpoint))
                    && slots
                        .port_representation(partner.get(1 - other))
                        .is_some_and(|(_, second)| {
                            ProjectionProduct::new(first, source.dimension, second).is_some()
                        })
            })
        })
    }

    /// Record the ports of a metric, projection or vector that a projection
    /// normalized to: its explicit slots, and those of its compact vectors.
    fn retain_pairing_ports(&self, value: AtomView<'_>, slots: &mut SlotMatcher) {
        let AtomView::Fun(function) = value else {
            return;
        };
        let head = function.get_symbol();
        let mut generated = self.generated.borrow_mut();
        let mut retain = |leaf: AtomView<'_>, ports: Vec<Atom>| {
            generated
                .retain_leaf_ports(leaf, ports)
                .expect("a normalized projection retains its constructor ports");
        };
        if head.has_tag(&self.tags.rank1) {
            if let Some(port) = slots.vector_argument(function) {
                retain(value, vec![port.to_owned()]);
            }
        } else if head == self.metric || head == self.proj {
            let mut ports = Vec::new();
            for argument in function.iter() {
                if matches!(slots.classify(argument), SlotMatch::Explicit(_)) {
                    ports.push(argument.to_owned());
                } else if let AtomView::Fun(vector) = argument
                    && vector.get_symbol().has_tag(&self.tags.rank1)
                    && let Some(port) = slots.vector_argument(vector)
                {
                    retain(argument, vec![port.to_owned()]);
                }
            }
            retain(value, ports);
        }
    }

    /// Tagged vectors have exactly one slot, in their final argument. Earlier
    /// arguments are scalar parameters; do not search inside their payloads.
    fn rank_one_endpoint<'a>(
        &self,
        function: FunView<'a>,
        slots: &mut SlotMatcher,
    ) -> Option<(usize, Endpoint<'a>)> {
        if !function.get_symbol().has_tag(&self.tags.rank1) {
            return None;
        }
        let argument = slots.vector_argument(function)?;
        Endpoint::parse(argument, slots).map(|endpoint| (function.get_nargs() - 1, endpoint))
    }

    fn replace_partner<'a>(
        &self,
        factors: impl Iterator<Item = (usize, AtomView<'a>)>,
        source_position: usize,
        source: Endpoint<'_>,
        replacement: &(impl Fn() -> Atom + ?Sized),
        chain_like: bool,
        slots: &mut SlotMatcher,
    ) -> Option<ContractionCandidate> {
        for (position, factor) in factors {
            if position == source_position {
                continue;
            }
            let result = match factor {
                AtomView::Fun(function) => {
                    self.replace_function(function, source, replacement, chain_like, false, slots)
                }
                AtomView::Add(_) => {
                    self.replace_linear(factor, source, replacement, chain_like, slots)
                }
                _ => SlotReplacement::Absent,
            };
            if let SlotReplacement::Replaced(replaced) = result {
                return Some((source_position, position, replaced));
            }
        }
        None
    }

    /// A sum exposes a slot only when every term contains it exactly once.
    /// Products pass it through one factor; all other factors remain borrowed.
    /// Powers and function metadata retain their independent scopes. Construct
    /// replacements inside this linear syntax without distributing products.
    /// A metric's replacement index must not name a dummy that a term closes.
    fn replace_linear(
        &self,
        expression: AtomView<'_>,
        source: Endpoint<'_>,
        replacement: &(impl Fn() -> Atom + ?Sized),
        chain_like: bool,
        slots: &mut SlotMatcher,
    ) -> SlotReplacement {
        match expression {
            AtomView::Fun(function) => {
                match self.replace_function(function, source, replacement, chain_like, true, slots)
                {
                    SlotReplacement::Replaced(value)
                        if source.metric_source && Self::captures(value.as_view(), slots) =>
                    {
                        SlotReplacement::Ambiguous
                    }
                    result => result,
                }
            }
            AtomView::Add(sum) => {
                let mut replaced = Vec::new();
                let mut absent = false;
                for term in sum.iter() {
                    match self.replace_linear(term, source, replacement, chain_like, slots) {
                        SlotReplacement::Replaced(term) if !absent => {
                            replaced.push(term);
                        }
                        SlotReplacement::Absent if replaced.is_empty() => absent = true,
                        _ => return SlotReplacement::Ambiguous,
                    }
                }
                if absent {
                    SlotReplacement::Absent
                } else {
                    SlotReplacement::Replaced(Atom::sum(replaced))
                }
            }
            AtomView::Mul(product) => {
                let mut changed = None;
                for (position, factor) in product.iter().enumerate() {
                    match self.replace_linear(factor, source, replacement, chain_like, slots) {
                        SlotReplacement::Replaced(factor) if changed.is_none() => {
                            changed = Some((position, factor));
                        }
                        SlotReplacement::Absent => {}
                        _ => return SlotReplacement::Ambiguous,
                    }
                }
                let Some((position, replacement)) = changed else {
                    return SlotReplacement::Absent;
                };
                let replaced = Atom::product(product.iter().enumerate().map(|(i, factor)| {
                    if i == position {
                        replacement.as_view()
                    } else {
                        factor
                    }
                }));
                if source.metric_source && Self::captures(replaced.as_view(), slots) {
                    return SlotReplacement::Ambiguous;
                }
                SlotReplacement::Replaced(replaced)
            }
            AtomView::Pow(power) => {
                // A tensor power can expose a nonlinear occurrence. It cannot
                // be ignored when another factor offers the same index. Only
                // a source-free power is an opaque scalar spectator here.
                match self.replace_linear(
                    power.get_base_exp().0,
                    source,
                    replacement,
                    chain_like,
                    slots,
                ) {
                    SlotReplacement::Absent => SlotReplacement::Absent,
                    _ => SlotReplacement::Ambiguous,
                }
            }
            _ => SlotReplacement::Absent,
        }
    }

    fn replace_function(
        &self,
        function: FunView<'_>,
        source: Endpoint<'_>,
        replacement: &(impl Fn() -> Atom + ?Sized),
        chain_like: bool,
        linear: bool,
        slots: &mut SlotMatcher,
    ) -> SlotReplacement {
        let head = function.get_symbol();
        // A compact argument of an ordinary tensor retains the established
        // Schoonschip slot convention. An actual metric/vector pair instead
        // carries two rank-one operands: keep the source vector's own variance
        // so those complete operands still form a valid dual contraction.
        let oriented_replacement = || {
            let value = replacement();
            if source.representation.is_dual()
                && (head == self.metric || head.has_tag(&self.tags.rank1))
                && let AtomView::Fun(vector) = value.as_view()
                && vector.get_symbol().has_tag(&self.tags.rank1)
            {
                return self.replace_argument(
                    vector,
                    vector.get_nargs() - 1,
                    source.representation.to_symbolic([source.dimension]),
                );
            }
            value
        };
        if head.is_scalar() || !matches!(slots.classify(function.as_view()), SlotMatch::Other) {
            return SlotReplacement::Absent;
        }
        if head == INBUILTS.conj && function.get_nargs() == 1 {
            if !source.metric_source {
                return SlotReplacement::Absent;
            }
            let replacement = replacement();
            // Only rename an explicit metric port. Substituting a vector or
            // scalar weight through conjugation would require an antilinear policy.
            if Endpoint::parse(replacement.as_view(), slots).is_none() {
                return SlotReplacement::Absent;
            }
            return match self.replace_linear(
                function
                    .iter()
                    .next()
                    .expect("unary conjugation has one argument"),
                source,
                &(|| replacement.clone()) as &dyn Fn() -> Atom,
                chain_like,
                slots,
            ) {
                SlotReplacement::Replaced(value) => {
                    SlotReplacement::Replaced(self.replace_argument(function, 0, value))
                }
                result => result,
            };
        }
        if head.has_tag(&self.tags.rank1) {
            let Some((position, endpoint)) = self.rank_one_endpoint(function, slots) else {
                return SlotReplacement::Absent;
            };
            return if source.matches(&endpoint) {
                let result = self.replace_argument(function, position, oriented_replacement());
                SlotReplacement::Replaced(result)
            } else if linear && source.same_index(&endpoint) {
                SlotReplacement::Ambiguous
            } else {
                SlotReplacement::Absent
            };
        }
        let mut changed = None;
        for (position, argument) in function.iter().enumerate() {
            let replaced = if let Some(endpoint) = Endpoint::parse(argument, slots) {
                if source.matches(&endpoint) {
                    let replacement = oriented_replacement();
                    if head == self.tags.chain
                        && position < 2
                        && matches!(replacement.as_view(), AtomView::Fun(vector)
                            if vector.get_symbol().has_tag(&self.tags.rank1))
                    {
                        // Chain endpoints describe its channel. Put a contracted
                        // vector into the actual end matrix port, preserving order.
                        let state = self.dummy_state();
                        state.reserve_indices(function.as_view());
                        let Ok(indexed) = state.materialize_indexed_chain(function) else {
                            return SlotReplacement::Absent;
                        };
                        return self.replace_linear(
                            indexed.as_view(),
                            source,
                            &(|| replacement.clone()) as &dyn Fn() -> Atom,
                            chain_like,
                            slots,
                        );
                    }
                    SlotReplacement::Replaced(replacement)
                } else if linear && source.same_index(&endpoint) {
                    // A same-variance occurrence cannot hide an internal pair
                    // while another occurrence consumes the external metric.
                    SlotReplacement::Ambiguous
                } else {
                    SlotReplacement::Absent
                }
            } else if chain_like && head == self.tags.chain && position >= 2 {
                if let AtomView::Fun(factor) = argument {
                    self.replace_function(factor, source, replacement, false, linear, slots)
                } else {
                    SlotReplacement::Absent
                }
            } else if chain_like && head == self.tags.trace && position == 1 {
                if let AtomView::Fun(projector) = argument
                    && self.projectors.contains(&projector.get_symbol())
                {
                    self.replace_projector(projector, source, replacement, linear, slots)
                } else {
                    SlotReplacement::Absent
                }
            } else {
                SlotReplacement::Absent
            };
            match replaced {
                SlotReplacement::Replaced(replaced) if !linear => {
                    let result = self.replace_argument(function, position, replaced);
                    return SlotReplacement::Replaced(result);
                }
                SlotReplacement::Replaced(replaced) if changed.is_none() => {
                    changed = Some((position, replaced));
                }
                SlotReplacement::Absent => {}
                _ => return SlotReplacement::Ambiguous,
            }
        }
        match changed {
            Some((position, replacement)) => {
                let result = self.replace_argument(function, position, replacement);
                SlotReplacement::Replaced(result)
            }
            None => SlotReplacement::Absent,
        }
    }

    fn replace_projector(
        &self,
        projector: FunView<'_>,
        source: Endpoint<'_>,
        replacement: &(impl Fn() -> Atom + ?Sized),
        linear: bool,
        slots: &mut SlotMatcher,
    ) -> SlotReplacement {
        let mut changed = None;
        for (position, factor) in projector.iter().enumerate() {
            let AtomView::Fun(function) = factor else {
                continue;
            };
            match self.replace_function(function, source, replacement, false, linear, slots) {
                SlotReplacement::Replaced(replaced) if !linear => {
                    let result = self.replace_argument(projector, position, replaced);
                    return SlotReplacement::Replaced(result);
                }
                SlotReplacement::Replaced(replaced) if changed.is_none() => {
                    changed = Some((position, replaced));
                }
                SlotReplacement::Absent => {}
                _ => return SlotReplacement::Ambiguous,
            }
        }
        match changed {
            Some((position, replacement)) => {
                let result = self.replace_argument(projector, position, replacement);
                SlotReplacement::Replaced(result)
            }
            None => SlotReplacement::Absent,
        }
    }

    fn replace_argument(&self, function: FunView<'_>, position: usize, replacement: Atom) -> Atom {
        let arguments = function
            .iter()
            .enumerate()
            .map(|(i, argument)| {
                if i == position {
                    replacement.as_view()
                } else {
                    argument
                }
            })
            .collect::<Vec<_>>();
        let result = FunctionBuilder::new(function.get_symbol())
            .add_args(&arguments)
            .finish();
        if !result.is_zero() {
            let mut generated = self.generated.borrow_mut();
            let previous = generated.leaf_fact(function.as_view(), self.proofs.as_ref());
            if let Some((true, mut ports)) = previous {
                let original = function
                    .iter()
                    .nth(position)
                    .expect("the replaced argument exists");
                if let Some(port) = ports.iter().position(|port| port.as_view() == original) {
                    let compact = match replacement.as_view() {
                        AtomView::Fun(vector) if vector.get_symbol().has_tag(&self.tags.rank1) => {
                            let mut matcher = SlotMatcher::default();
                            matcher.vector_argument(vector).filter(|&port| {
                                matcher.parse_representation::<LibraryRep>(port).is_ok()
                            })
                        }
                        _ => None,
                    };
                    if let Some(compact) = compact {
                        let _ = ports.remove(port);
                        generated
                            .retain_leaf_ports(replacement.as_view(), vec![compact.to_owned()])
                            .expect("a compact vector retains its constructor port");
                    } else {
                        ports[port] = replacement.clone();
                    }
                    if let Some((target, ports)) =
                        TensorProofs::raw_ports_after_argument_permutation(
                            &arguments,
                            result.as_view(),
                            &ports,
                        )
                        && target.get_symbol() == function.get_symbol()
                    {
                        let _ = generated.retain_leaf_ports(target.as_view(), ports);
                    }
                }
            }
            drop(generated);
            if function.get_symbol() == self.proj && !self.is_projection(result.as_view()) {
                self.retain_pairing_ports(result.as_view(), &mut SlotMatcher::default());
            }
        }
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::shorthands::schoonschip::{Schoonschip, SchoonschipSettings};
    use crate::test_support;
    use spenso::structure::representation::Minkowski;
    use spenso::{mink, tensor_symbol};
    use symbolica::{function, symbol};

    fn initialize_vectors() {
        crate::representations::initialize();
        SPENSO_TAG.rank_one_tensor_symbol("spenso::slot_contraction_p");
        SPENSO_TAG.rank_one_tensor_symbol("spenso::slot_contraction_q");
        symbolica::symbol!("spenso::slot_contraction_scalar"; Scalar);
    }

    fn parse(source: &str) -> Atom {
        Atom::parse(
            source,
            "spenso",
            symbolica::parser::ParseSettings::symbolica(),
        )
        .unwrap()
    }

    #[test]
    fn ordered_tensor_substitutions_preserve_discovery_and_refused_branches() {
        crate::representations::initialize();
        let a = spenso::mink!(4, 97101);
        let b = spenso::mink!(4, 97103);
        let head = spenso::tensor_symbol!("ordered_tensor_substitution");
        let source = FunctionBuilder::new(head)
            .add_arg(97101)
            .add_arg(&a)
            .finish();
        let target = FunctionBuilder::new(head)
            .add_arg(97101)
            .add_arg(&b)
            .finish();
        let input = ETS.metric(&a, &b) * &source;
        let wrapper = spenso::tensor_symbol!("ordered_tensor_substitution_wrapper");
        for (input, expected) in [
            (input.clone(), target.clone()),
            (
                FunctionBuilder::new(wrapper).add_arg(&input).finish(),
                FunctionBuilder::new(wrapper).add_arg(&target).finish(),
            ),
        ] {
            assert_eq!(
                SlotContraction::new().run(input.as_view(), false, false),
                expected
            );
        }
        let refused = ETS.metric(&a, &b) * (&source + Atom::num(1));
        assert_eq!(
            SlotContraction::new().run(refused.as_view(), false, false),
            refused
        );
    }

    #[test]
    fn metric_first_substitution_is_oriented_and_slot_aware() {
        crate::representations::initialize();
        for (input, expected) in [
            ("g(mink(4,a),mink(4,b))*T(mink(4,b))", "T(mink(4,a))"),
            (
                "g(mink(4,a),mink(4,b))*T(mink(4,a))*U(mink(4,b))",
                "T(mink(4,b))*U(mink(4,b))",
            ),
            ("g(lor(4,a),dind(lor(4,b)))*T(lor(4,b))", "T(lor(4,a))"),
            (
                "g(mink(4,a),metric_slot_P(mink(4)))*T(mink(4,a))",
                "T(metric_slot_P(mink(4)))",
            ),
        ] {
            let expression = parse(input);
            let result = SlotContraction::new().run(expression.as_view(), false, false);
            assert_eq!(result, parse(expected), "{input}");
            assert_eq!(
                SlotContraction::new().run(result.as_view(), false, false),
                result
            );
        }
    }

    #[test]
    fn cached_handles_preserve_candidate_and_parent_normalizer_calls() {
        use std::sync::{Arc, Mutex};

        crate::representations::initialize();
        let calls = Arc::new(Mutex::new(Vec::new()));
        let observed = Arc::clone(&calls);
        let leaf = spenso::tensor_symbol!(
            "slot_contraction_callback_leaf",
            norm = move |value, _| observed.lock().unwrap().push(value.to_owned())
        );
        let observed = Arc::clone(&calls);
        let wrapper = spenso::tensor_symbol!(
            "slot_contraction_callback_wrapper",
            norm = move |value, _| observed.lock().unwrap().push(value.to_owned())
        );
        let first = parse("mink(4,a)");
        let second = parse("mink(4,b)");
        let input =
            ETS.metric(&first, &second) * FunctionBuilder::new(leaf).add_arg(&first).finish();
        let output = FunctionBuilder::new(leaf).add_arg(&second).finish();
        let nested_input = FunctionBuilder::new(wrapper).add_arg(&input).finish();
        let nested_output = FunctionBuilder::new(wrapper).add_arg(&output).finish();
        for (input, output, expected_calls) in [
            (input, output.clone(), vec![output.clone()]),
            (
                nested_input,
                nested_output.clone(),
                // Nested discovery builds a candidate before the replacement
                // walk invokes the leaf and then its enclosing normalizer.
                vec![output.clone(), output, nested_output],
            ),
        ] {
            calls.lock().unwrap().clear();
            let result = SlotContraction::new().run(input.as_view(), false, false);
            assert_eq!(result, output);
            assert_eq!(*calls.lock().unwrap(), expected_calls);
            calls.lock().unwrap().clear();
            assert_eq!(
                SlotContraction::new().run(result.as_view(), false, false),
                result
            );
            assert!(calls.lock().unwrap().is_empty());
        }
    }

    #[test]
    fn independent_contractions_inside_powers_and_functions_are_preserved() {
        crate::representations::initialize();
        for (input, expected) in [
            (
                "(1+g(mink(4,a),mink(4,b))*T(mink(4,a))*U(mink(4,b)))^2",
                "(1+T(mink(4,b))*U(mink(4,b)))^2",
            ),
            (
                "f(g(mink(4,a),mink(4,b))*T(mink(4,a))*U(mink(4,b)))",
                "f(T(mink(4,b))*U(mink(4,b)))",
            ),
        ] {
            let expression = parse(input);
            assert_eq!(
                SlotContraction::new().run(expression.as_view(), false, false),
                parse(expected),
                "{input}"
            );
        }
    }

    #[test]
    fn product_contractions_finish_inside_independent_scopes() {
        initialize_vectors();
        for (input, expected) in [
            (
                "g(mink(4,a),mink(4,b))*g(mink(4,b),mink(4,c))*T(mink(4,c))+g(mink(4,d),mink(4,e))*g(mink(4,e),mink(4,f))*U(mink(4,f))",
                "T(mink(4,a))+U(mink(4,d))",
            ),
            (
                "f(g(mink(4,a),mink(4,b))*g(mink(4,b),mink(4,c))*T(mink(4,c)))",
                "f(T(mink(4,a)))",
            ),
            (
                "(x+g(mink(4,a),mink(4,b))*g(mink(4,b),mink(4,c))*T(mink(4,c)))^2",
                "(x+T(mink(4,a)))^2",
            ),
            (
                "g(mink(4,a),mink(4,b))*slot_contraction_p(mink(4,b))*T(mink(4,a))",
                "T(slot_contraction_p(mink(4)))",
            ),
        ] {
            let result = SlotContraction::new().run(parse(input).as_view(), false, true);
            assert_eq!(result, parse(expected), "{input}");
            assert_eq!(
                SlotContraction::new().run(result.as_view(), false, true),
                result
            );
        }
    }

    #[test]
    fn linear_sum_partners_preserve_factorization_and_substitute_each_term() {
        initialize_vectors();
        for (input, expected) in [
            (
                "g(mink(D,a),mink(D,b))*(T(mink(D,b))+U(mink(D,b)))",
                "T(mink(D,a))+U(mink(D,a))",
            ),
            (
                "(x+y)^6*g(mink(4,a),mink(4,b))*(z*T(mink(4,b))+(x+y)*(U(mink(4,b))+V(mink(4,b))))",
                "(x+y)^6*(z*T(mink(4,a))+(x+y)*(U(mink(4,a))+V(mink(4,a))))",
            ),
            (
                "g(lor(D,a),dind(lor(D,b)))*(T(lor(D,b))+U(lor(D,b)))",
                "T(lor(D,a))+U(lor(D,a))",
            ),
            (
                "g(dind(lor(D,a)),lor(D,b))*(T(dind(lor(D,b)))+U(dind(lor(D,b))))",
                "T(dind(lor(D,a)))+U(dind(lor(D,a)))",
            ),
            (
                "slot_contraction_p(mink(4,a))*(T(mink(4,a))+U(mink(4,a)))",
                "T(slot_contraction_p(mink(4)))+U(slot_contraction_p(mink(4)))",
            ),
            (
                "g(mink(4,a),slot_contraction_p(label,mink(4)))*(T(mink(4,a))+U(mink(4,a)))",
                "T(slot_contraction_p(label,mink(4)))+U(slot_contraction_p(label,mink(4)))",
            ),
            (
                "g(mink(4,a),mink(4,b))*(chain(bis(4,i),bis(4,j),T(in,out,mink(4,b)))+chain(bis(4,i),bis(4,j),U(in,out,mink(4,b))))",
                "chain(bis(4,i),bis(4,j),T(in,out,mink(4,a)))+chain(bis(4,i),bis(4,j),U(in,out,mink(4,a)))",
            ),
            (
                "g(mink(4,a),mink(4,b))*(trace(bis(4),cyclic(T(in,out,mink(4,b))))+trace(bis(4),cyclic(U(in,out,mink(4,b)))))",
                "trace(bis(4),cyclic(T(in,out,mink(4,a))))+trace(bis(4),cyclic(U(in,out,mink(4,a))))",
            ),
            (
                "g(mink(4,4294967297),mink(4,f(x)))*(T(mink(4,f(x)))+U(mink(4,f(x))))",
                "T(mink(4,4294967297))+U(mink(4,4294967297))",
            ),
        ] {
            let expression = parse(input);
            let result = SlotContraction::new().run(expression.as_view(), true, true);
            assert_eq!(result, parse(expected), "{input}");
            assert_eq!(
                SlotContraction::new().run(result.as_view(), true, true),
                result
            );
        }
    }

    #[test]
    fn linear_metric_sums_contract_external_tensors_without_expanding_spectators() {
        initialize_vectors();
        let determinant = parse(
            "(g(mink(4,a),mink(4,b))*g(mink(4,c),mink(4,d))-g(mink(4,a),mink(4,d))*g(mink(4,c),mink(4,b)))*epsilon(mink(4,a),mink(4,e),mink(4,f),mink(4,h))",
        );
        let expected = parse(
            "g(mink(4,c),mink(4,d))*epsilon(mink(4,b),mink(4,e),mink(4,f),mink(4,h))-g(mink(4,c),mink(4,b))*epsilon(mink(4,d),mink(4,e),mink(4,f),mink(4,h))",
        );
        let result = SlotContraction::new().run(determinant.as_view(), false, false);
        // Epsilon normalization can move a common minus sign outside the
        // two-term tensor polynomial. There are no scalar spectators here.
        assert_eq!(result.expand(), expected.expand());
        assert_eq!(
            SlotContraction::new().run(result.as_view(), false, false),
            result
        );
        for (input, expected, rank_one) in [
            (
                "(x+y)^6*(z*g(mink(D,a),mink(D,b))+(u+v)*(g(mink(D,a),mink(D,c))+g(mink(D,a),mink(D,d))))*T(mink(D,a))",
                "(x+y)^6*(z*T(mink(D,b))+(u+v)*(T(mink(D,c))+T(mink(D,d))))",
                false,
            ),
            (
                "(g(lor(D,a),dind(lor(D,b)))+g(lor(D,c),dind(lor(D,b))))*T(lor(D,b))",
                "T(lor(D,a))+T(lor(D,c))",
                false,
            ),
            (
                "(g(mink(4,a),slot_contraction_p(mink(4)))+g(mink(4,a),slot_contraction_q(mink(4))))*T(mink(4,a))",
                "T(slot_contraction_p(mink(4)))+T(slot_contraction_q(mink(4)))",
                true,
            ),
        ] {
            let expression = parse(input);
            if rank_one {
                assert_eq!(
                    SlotContraction::new().run(expression.as_view(), false, false),
                    expression
                );
            }
            let result = SlotContraction::new().run(expression.as_view(), false, rank_one);
            assert_eq!(result, parse(expected), "{input}");
            assert_eq!(
                SlotContraction::new().run(result.as_view(), false, rank_one),
                result
            );
        }
        for input in [
            "(g(mink(4,a),mink(4,b))+g(mink(4,c),mink(4,d)))*T(mink(4,a))",
            "(g(mink(4,a),mink(4,b))+g(mink(5,a),mink(5,b)))*T(mink(4,a))",
            "(g(mink(4,a),mink(4,b))^3+g(mink(4,a),mink(4,c)))*T(mink(4,a))",
            "(g(mink(4,a),mink(4,b))+g(mink(4,a),mink(4,c)))*f(T(mink(4,a)))",
        ] {
            let expression = parse(input);
            assert_eq!(
                SlotContraction::new().run(expression.as_view(), false, false),
                expression
            );
        }
    }

    #[test]
    fn linear_source_sums_pass_through_partner_sums_when_distribution_is_permitted() {
        initialize_vectors();
        for (input, expected, rank_one) in [
            (
                "(x*slot_contraction_p(mink(4,a))+y*slot_contraction_q(mink(4,a)))*(z*T(mink(4,a))+epsilon(mink(4,a),mink(4,b),mink(4,c),mink(4,d)))",
                "x*(z*T(slot_contraction_p(mink(4)))+epsilon(slot_contraction_p(mink(4)),mink(4,b),mink(4,c),mink(4,d)))+y*(z*T(slot_contraction_q(mink(4)))+epsilon(slot_contraction_q(mink(4)),mink(4,b),mink(4,c),mink(4,d)))",
                true,
            ),
            (
                "(g(mink(4,a),mink(4,e))+g(mink(4,a),mink(4,f)))*(T(mink(4,a))+epsilon(mink(4,a),mink(4,b),mink(4,c),mink(4,d)))",
                "T(mink(4,e))+T(mink(4,f))+epsilon(mink(4,e),mink(4,b),mink(4,c),mink(4,d))+epsilon(mink(4,f),mink(4,b),mink(4,c),mink(4,d))",
                false,
            ),
        ] {
            let expression = parse(input);
            let result = SlotContraction::new().run(expression.as_view(), false, rank_one);
            assert_eq!(result, parse(expected), "{input}");
            assert_eq!(
                SlotContraction::new().run(result.as_view(), false, rank_one),
                result
            );
            assert_eq!(
                SlotContraction::new()
                    .expanding(false)
                    .run(expression.as_view(), false, rank_one),
                expression,
                "{input}"
            );
        }
        // Every source term needs a substitutable port, and the partner sum
        // must expose the slot exactly once in every term.
        for input in [
            "(T(mink(4,a))+slot_contraction_p(mink(4,a)))*(U(mink(4,a))+epsilon(mink(4,a),mink(4,b),mink(4,c),mink(4,d)))",
            "(slot_contraction_p(mink(4,a))+slot_contraction_q(mink(4,a)))*(U(mink(4,a))+V(mink(4,b)))",
            "(slot_contraction_p(mink(4,a))+slot_contraction_q(mink(4,a)))*(U(mink(4,a))*V(mink(4,a))+W(mink(4,a)))",
        ] {
            let expression = parse(input);
            assert_eq!(
                SlotContraction::new().run(expression.as_view(), false, true),
                expression,
                "{input}"
            );
        }
    }

    #[test]
    fn declined_epsilon_components_contract_vector_sums_through_partner_sums() {
        use crate::tensor::SymbolicTensor;
        use spenso::{network::parsing::AtomStructureExt, structure::partial::PartialStructure};

        crate::test_support::test_initialize();
        initialize_vectors();
        // The component planner declines the antisymmetric epsilon head, so
        // the literal fallback contracts this closed product of two sums.
        let source = parse(
            "(x*slot_contraction_p(1,mink(4,a))+y*slot_contraction_p(2,mink(4,a)))*(z*slot_contraction_p(0,mink(4,a))*epsilon(slot_contraction_q(0,mink(4)),slot_contraction_p(0,mink(4)),slot_contraction_q(1,mink(4)),slot_contraction_q(2,mink(4)))+epsilon(mink(4,a),slot_contraction_p(0,mink(4)),slot_contraction_q(1,mink(4)),slot_contraction_q(2,mink(4))))",
        );
        let dots = |expression: Atom| {
            SymbolicTensor::<PartialStructure>::infer(expression)
                .unwrap()
                .contract(Default::default())
                .unwrap()
                .to_dots()
                .unwrap()
                .into_expression()
        };
        let result = dots(source.clone());
        assert!(!result.has_repeated_explicit_indices(), "{result}");
        assert_eq!(result.expand(), dots(source.expand()).expand());
    }

    #[test]
    fn partner_sums_are_copied_when_expansion_is_enabled() {
        test_support::test_initialize();
        initialize_vectors();
        symbol!("spenso::slot_contraction_antisymmetric"; Antisymmetric);
        // When expansion is enabled, every partner sum exposing the contracted
        // slot in each term is copied for each source term; disabling expansion
        // leaves both sums factorized.
        for (input, expected, rank_one) in [
            // The slot sits on a vector in one partner term and on epsilon in
            // the other, as in the e+ e- -> Z a numerators of NinjaRS.
            (
                "(x*slot_contraction_p(mink(4,a))+y*slot_contraction_q(mink(4,a)))*(z*slot_contraction_q(mink(4,a))*epsilon(slot_contraction_p(mink(4)),mink(4,c),mink(4,d),mink(4,e))+epsilon(mink(4,a),mink(4,c),mink(4,d),mink(4,e)))",
                "x*(z*slot_contraction_q(slot_contraction_p(mink(4)))*epsilon(slot_contraction_p(mink(4)),mink(4,c),mink(4,d),mink(4,e))+epsilon(slot_contraction_p(mink(4)),mink(4,c),mink(4,d),mink(4,e)))+y*(z*slot_contraction_q(slot_contraction_q(mink(4)))*epsilon(slot_contraction_p(mink(4)),mink(4,c),mink(4,d),mink(4,e))+epsilon(slot_contraction_q(mink(4)),mink(4,c),mink(4,d),mink(4,e)))",
                true,
            ),
            // Antisymmetric tensor outside the colour algebra.
            (
                "(g(mink(4,a),mink(4,x))+g(mink(4,a),mink(4,y)))*(T(mink(4,a))+slot_contraction_antisymmetric(mink(4,a),mink(4,b)))",
                "T(mink(4,x))+T(mink(4,y))+slot_contraction_antisymmetric(mink(4,x),mink(4,b))+slot_contraction_antisymmetric(mink(4,y),mink(4,b))",
                false,
            ),
            // Plain tensors.
            (
                "(x*slot_contraction_p(mink(4,a))+y*slot_contraction_q(mink(4,a)))*(z*U(mink(4,a))+V(mink(4,a)))",
                "x*(z*U(slot_contraction_p(mink(4)))+V(slot_contraction_p(mink(4))))+y*(z*U(slot_contraction_q(mink(4)))+V(slot_contraction_q(mink(4))))",
                true,
            ),
            // Gluon-vertex-like sums sharing Lorentz slots on metrics and vectors.
            (
                "(f(coad(8,a),coad(8,b),coad(8,e))*g(mink(4,m),mink(4,n))+f(coad(8,a),coad(8,b),coad(8,e))*slot_contraction_p(mink(4,m))*slot_contraction_q(mink(4,n)))*(f(coad(8,e),coad(8,b),coad(8,c))*g(mink(4,m),mink(4,r))-f(coad(8,e),coad(8,b),coad(8,c))*slot_contraction_p(mink(4,m))*slot_contraction_q(mink(4,r)))",
                "f(coad(8,a),coad(8,b),coad(8,e))*(f(coad(8,e),coad(8,b),coad(8,c))*g(mink(4,n),mink(4,r))-f(coad(8,e),coad(8,b),coad(8,c))*slot_contraction_p(mink(4,n))*slot_contraction_q(mink(4,r)))+f(coad(8,a),coad(8,b),coad(8,e))*slot_contraction_q(mink(4,n))*(f(coad(8,e),coad(8,b),coad(8,c))*slot_contraction_p(mink(4,r))-f(coad(8,e),coad(8,b),coad(8,c))*slot_contraction_p(slot_contraction_p(mink(4)))*slot_contraction_q(mink(4,r)))",
                true,
            ),
            // Unbound epsilon beside plain tensors.
            (
                "(x*slot_contraction_p(mink(4,a))+y*slot_contraction_q(mink(4,a)))*(z*U(mink(4,a))*epsilon(mink(4,b),mink(4,c),mink(4,d),mink(4,e))+V(mink(4,a))*epsilon(mink(4,b),mink(4,c),mink(4,d),mink(4,e)))",
                "x*(z*U(slot_contraction_p(mink(4)))*epsilon(mink(4,b),mink(4,c),mink(4,d),mink(4,e))+V(slot_contraction_p(mink(4)))*epsilon(mink(4,b),mink(4,c),mink(4,d),mink(4,e)))+y*(z*U(slot_contraction_q(mink(4)))*epsilon(mink(4,b),mink(4,c),mink(4,d),mink(4,e))+V(slot_contraction_q(mink(4)))*epsilon(mink(4,b),mink(4,c),mink(4,d),mink(4,e)))",
                true,
            ),
            // Colour metric binding a structure constant.
            (
                "(g(coad(8,a),coad(8,x))+g(coad(8,a),coad(8,y)))*(T(coad(8,a))+f(coad(8,a),coad(8,b),coad(8,c)))",
                "T(coad(8,x))+T(coad(8,y))+f(coad(8,x),coad(8,b),coad(8,c))+f(coad(8,y),coad(8,b),coad(8,c))",
                false,
            ),
        ] {
            let expression = parse(input);
            let result = SlotContraction::new().run(expression.as_view(), false, rank_one);
            assert_eq!(result, parse(expected), "{input}");
            assert_eq!(
                SlotContraction::new()
                    .expanding(false)
                    .run(expression.as_view(), false, rank_one),
                expression,
                "{input}"
            );
        }
    }

    #[test]
    fn sum_substitution_rejects_missing_repeated_and_incompatible_slots() {
        initialize_vectors();
        for input in [
            "g(mink(4,a),mink(4,b))*(T(mink(4,b))+U(mink(4,c)))",
            "g(mink(4,a),mink(4,b))*(T(mink(4,b))+U(mink(5,b)))",
            "g(mink(4,a),mink(4,b))*(T(mink(4,b))+U(euc(4,b)))",
            "g(mink(4,a),mink(4,b))*(T(mink(4,b),mink(4,b))+U(mink(4,b)))",
            "g(mink(4,a),mink(4,b))*(T(mink(4,b))*V(mink(4,b))+U(mink(4,b)))",
            "g(lor(D,a),dind(lor(D,b)))*(T(lor(D,b))+U(dind(lor(D,b))))",
            "g(lor(D,a),dind(lor(D,b)))*(T(lor(D,b))*V(dind(lor(D,b)))+U(lor(D,b)))",
            "g(mink(4,a),mink(4,b))*(T(f(mink(4,b)))+U(f(mink(4,b))))",
            "g(mink(4,a),mink(4,b))*(T(mink(4,b))^3+U(mink(4,b)))",
            "g(mink(4,a),mink(4,b))*(T(mink(4,b))^3*U(mink(4,b))+V(mink(4,b)))",
            "g(mink(4,a),mink(4,b))*(slot_contraction_scalar(mink(4,b))+U(mink(4,b)))",
            "g(mink(4,a),mink(4,b))*(trace(bis(4),cyclic(T(in,out,mink(4,b)),U(in,out,mink(4,b))))+V(mink(4,b)))",
        ] {
            let expression = parse(input);
            assert_eq!(
                SlotContraction::new().run(expression.as_view(), true, true),
                expression,
                "{input}"
            );
        }
    }

    #[test]
    fn metric_components_transport_boundaries_and_close_loops() {
        crate::representations::initialize();
        for (input, expected) in [
            (
                "g(mink(D,a),mink(D,b))*g(mink(D,b),mink(D,c))*g(mink(D,c),mink(D,d))*g(mink(D,d),mink(D,e))*T(mink(D,e))",
                "T(mink(D,a))",
            ),
            (
                "g(mink(D,a),mink(D,b))*g(mink(D,b),mink(D,c))*g(mink(D,c),mink(D,d))*g(mink(D,d),mink(D,a))",
                "D",
            ),
            (
                "g(lor(D,a),dind(lor(D,b)))*g(lor(D,b),dind(lor(D,c)))*g(lor(D,c),dind(lor(D,d)))*g(lor(D,d),dind(lor(D,e)))*T(lor(D,e))",
                "T(lor(D,a))",
            ),
            (
                "g(dind(lor(D,a)),lor(D,b))*g(dind(lor(D,b)),lor(D,c))*g(dind(lor(D,c)),lor(D,d))*g(dind(lor(D,d)),lor(D,a))",
                "D",
            ),
            (
                "g(mink(4,a),mink(4,b))*g(mink(4,b),mink(4,c))*g(mink(5,a),mink(5,b))*g(mink(5,b),mink(5,c))",
                "g(mink(4,a),mink(4,c))*g(mink(5,a),mink(5,c))",
            ),
            (
                "g(mink(D,z),mink(D,b))*g(mink(D,b),mink(D,a))*g(mink(D,a),mink(D,c))*g(mink(D,c),mink(D,y))*T(mink(D,y))",
                "T(mink(D,z))",
            ),
            (
                "g(mink(D,a),mink(D,b))*g(mink(D,b),mink(D,c))*g(mink(D,c),mink(D,a))*g(lor(Nc,a),dind(lor(Nc,b)))*g(lor(Nc,b),dind(lor(Nc,c)))*g(lor(Nc,c),dind(lor(Nc,a)))",
                "D*Nc",
            ),
        ] {
            let result = SlotContraction::new().run(parse(input).as_view(), false, false);
            assert_eq!(result, parse(expected), "{input}");
            assert_eq!(
                SlotContraction::new().run(result.as_view(), false, false),
                result
            );
        }
    }

    #[test]
    fn ambiguous_metric_incidence_keeps_ordered_substitution() {
        crate::representations::initialize();
        for source in [
            "g(mink(4,a),mink(4,b))*g(mink(4,a),mink(4,c))*g(mink(4,a),mink(4,d))*g(mink(4,x),mink(4,y))",
            "g(mink(4,a),mink(4,b))*g(mink(4,b),mink(4,c))*g(mink(4,c),mink(4,d))*T(mink(4,b))",
        ] {
            let expression = parse(source);
            assert!(
                crate::tensor::SymbolicTensor::infer(expression.clone()).is_err(),
                "ambiguous incidence must be rejected before graph planning"
            );
            let ordered = SlotContraction::new().run(expression.as_view(), false, false);
            assert_eq!(
                SlotContraction::new().run(ordered.as_view(), false, false),
                ordered
            );
        }
    }

    #[test]
    fn contraction_probe_prunes_root_slot_payloads() {
        crate::representations::initialize();
        for input in [
            "mink(g(mink(4,a),mink(4,b))*T(mink(4,b)),index)",
            "mink(4,g(mink(4,a),mink(4,b))*T(mink(4,b)))",
            "dind(cof(N,index),g(mink(4,a),mink(4,b))*T(mink(4,b)))",
        ] {
            let expression = parse(input);
            assert_eq!(
                SlotContraction::new().run(expression.as_view(), true, true),
                expression
            );
        }
    }

    #[test]
    fn exact_large_index_payloads_do_not_alias_narrowed_integers() {
        crate::representations::initialize();
        let distinct =
            parse("g(mink(4,1),mink(4,2))*T(mink(4,4294967297))*U(mink(4,k))*V(mink(4,k))");
        assert_eq!(
            SlotContraction::new().run(distinct.as_view(), false, false),
            distinct
        );
        for (input, expected) in [
            (
                "g(mink(4,1),mink(4,4294967297))*T(mink(4,4294967297))",
                "T(mink(4,1))",
            ),
            (
                "g(mink(4,4294967297),mink(4,2))*T(mink(4,4294967297))",
                "T(mink(4,2))",
            ),
        ] {
            assert_eq!(
                SlotContraction::new().run(parse(input).as_view(), false, false),
                parse(expected)
            );
        }
    }

    #[test]
    fn symbolic_dimension_and_index_payloads_remain_exact() {
        crate::representations::initialize();
        for (input, expected) in [
            (
                "g(coad(Nc^2-1,a),coad(Nc^2-1,b))*T(coad(Nc^2-1,b))",
                "T(coad(Nc^2-1,a))",
            ),
            ("g(mink(4,f(a)),mink(4,b))*T(mink(4,f(a)))", "T(mink(4,b))"),
            (
                "g(mink(4,f(a)),mink(4,b))*T(mink(4,f(c)))",
                "g(mink(4,f(a)),mink(4,b))*T(mink(4,f(c)))",
            ),
        ] {
            assert_eq!(
                SlotContraction::new().run(parse(input).as_view(), false, false),
                parse(expected)
            );
        }
    }

    #[test]
    fn vectors_enter_endpoint_matrix_ports_instead_of_chain_channels() {
        initialize_vectors();
        let input = parse(
            "slot_contraction_p(bis(4,a))*chain(bis(4,a),bis(4,b),F(in,out))*slot_contraction_q(bis(4,b))",
        );
        assert_eq!(
            SlotContraction::new().run(input.as_view(), true, true),
            parse("F(slot_contraction_p(bis(4)),slot_contraction_q(bis(4)))")
        );
    }

    #[test]
    fn chain_endpoints_are_direct_slots_and_bodies_are_opt_in() {
        crate::representations::initialize();
        let endpoint = parse("g(bis(4,a),bis(4,b))*chain(bis(4,b),bis(4,c),F(in,out))");
        assert_eq!(
            SlotContraction::new().run(endpoint.as_view(), false, false),
            parse("chain(bis(4,a),bis(4,c),F(in,out))")
        );
        for (input, expected) in [
            (
                "g(mink(4,a),mink(4,b))*chain(bis(4,i),bis(4,j),F(in,out,mink(4,b)))",
                "chain(bis(4,i),bis(4,j),F(in,out,mink(4,a)))",
            ),
            (
                "g(mink(4,a),mink(4,b))*trace(bis(4),cyclic(F(in,out,mink(4,b))))",
                "trace(bis(4),cyclic(F(in,out,mink(4,a))))",
            ),
            (
                "g(mink(4,a),mink(4,b))*trace(bis(4),sym(F(in,out,mink(4,b))))",
                "trace(bis(4),sym(F(in,out,mink(4,a))))",
            ),
        ] {
            let expression = parse(input);
            assert_eq!(
                SlotContraction::new().run(expression.as_view(), false, false),
                expression,
                "{input}"
            );
            assert_eq!(
                SlotContraction::new().run(expression.as_view(), true, false),
                parse(expected),
                "{input}"
            );
        }
    }

    #[test]
    fn metric_candidates_continue_after_a_noncontracting_metric() {
        crate::representations::initialize();
        let expression = parse("g(mink(4,a),mink(4,b))*g(mink(4,c),mink(4,d))*T(mink(4,d))");
        assert_eq!(
            SlotContraction::new().run(expression.as_view(), false, false),
            parse("g(mink(4,a),mink(4,b))*T(mink(4,c))")
        );
    }

    #[test]
    fn metric_first_substitution_preserves_opaque_scopes() {
        crate::representations::initialize();
        for input in [
            "g(mink(4,a),mink(4,b))*T(mink(5,b))",
            "g(mink(4,a),lor(4,b))*T(lor(4,b))",
            "g(lor(4,a),lor(4,b))*T(lor(4,b))",
            "g(lor(4,a),lor(4,b))*T(dind(lor(4,b)))",
            "g(mink(4,a),mink(4,a))*T(mink(4,a))",
            "g(mink(4,a),mink(4,b))*f(T(mink(4,b)))",
            "g(mink(4,a),mink(4,b))*T(mink(4,f(mink(4,b))))",
            "g(mink(4,a),mink(4,b))*T(mink(4,b))^2",
            "g(P(mink(4)),Q(mink(4)))*T(P(mink(4)))",
        ] {
            let expression = parse(input);
            assert_eq!(
                SlotContraction::new().run(expression.as_view(), false, false),
                expression,
                "{input}"
            );
        }
    }

    #[test]
    fn vectors_and_compact_metrics_share_slot_substitution() {
        initialize_vectors();
        for (input, expected) in [
            (
                "slot_contraction_p(label,mink(4,a))*T(mink(4,a))",
                "T(slot_contraction_p(label,mink(4)))",
            ),
            (
                "g(mink(4,a),slot_contraction_p(label,mink(4)))*T(mink(4,a))",
                "T(slot_contraction_p(label,mink(4)))",
            ),
            (
                "slot_contraction_p(label,mink(4,a))*slot_contraction_q(other,mink(4,a))",
                "g(slot_contraction_p(label,mink(4)),slot_contraction_q(other,mink(4)))",
            ),
            (
                "slot_contraction_p(label,dind(cof(N,a)))*T(cof(N,a))",
                "T(slot_contraction_p(label,cof(N)))",
            ),
            (
                "slot_contraction_p(label,cof(N,a))*T(dind(cof(N,a)))",
                "T(slot_contraction_p(label,cof(N)))",
            ),
            (
                "slot_contraction_p(coad(Nc^2-1,f(a)))*T(coad(Nc^2-1,f(a)))",
                "T(slot_contraction_p(coad(Nc^2-1)))",
            ),
        ] {
            let result = parse(input).schoonschip();
            assert_eq!(result, parse(expected), "{input}");
            assert_eq!(result.schoonschip(), result, "{input}");
        }
    }

    #[test]
    fn vector_parameters_and_contraction_scopes_remain_opaque() {
        initialize_vectors();
        for input in [
            "slot_contraction_p(mink(4,4294967297))*T(mink(4,1))",
            "slot_contraction_p(mink(4,a))*T(mink(5,a))",
            "slot_contraction_p(cof(N,a))*T(cof(N,a))",
            "slot_contraction_p(mink(4,a))*slot_contraction_scalar(mink(4,a))",
            "slot_contraction_p(mink(4,a))*T(f(mink(4,a)))",
            "slot_contraction_p(mink(4,a))*T(mink(4,f(mink(4,a))))",
            "slot_contraction_p(mink(4,a))*T(mink(4,a))^2",
            "slot_contraction_p(mink(4,a),mink(4,b))*T(mink(4,b))",
            "slot_contraction_p(mink(4,a,extra))*T(mink(4,a))",
            "slot_contraction_p(dind(cof(N,a),extra))*T(cof(N,a))",
        ] {
            let expression = parse(input);
            assert_eq!(expression.schoonschip(), expression, "{input}");
        }
        for (input, expected) in [
            (
                "slot_contraction_p(slot_contraction_scalar(mink(4,a)),mink(4,a))*T(mink(4,a))",
                "T(slot_contraction_p(slot_contraction_scalar(mink(4,a)),mink(4)))",
            ),
            (
                "slot_contraction_p(mink(4,a))*T(slot_contraction_scalar(mink(4,a)),mink(4,a))",
                "T(slot_contraction_scalar(mink(4,a)),slot_contraction_p(mink(4)))",
            ),
            (
                "(1+slot_contraction_p(mink(4,a))*T(mink(4,a)))^2",
                "(1+T(slot_contraction_p(mink(4))))^2",
            ),
        ] {
            assert_eq!(parse(input).schoonschip(), parse(expected), "{input}");
        }
    }

    #[test]
    fn vector_contraction_obeys_rank_one_and_chain_settings() {
        initialize_vectors();
        let expression = parse("slot_contraction_p(mink(4,a))*T(mink(4,a))");
        assert_eq!(
            expression.schoonschip_with_settings(
                &SchoonschipSettings::default().without_rank1_tensors(),
            ),
            expression,
        );
        for (input, expected) in [
            (
                "slot_contraction_p(mink(4,a))*chain(bis(4,i),bis(4,j),F(in,out,mink(4,a)))",
                "chain(bis(4,i),bis(4,j),F(in,out,slot_contraction_p(mink(4))))",
            ),
            (
                "slot_contraction_p(mink(4,a))*trace(bis(4),cyclic(F(in,out,mink(4,a))))",
                "trace(bis(4),cyclic(F(in,out,slot_contraction_p(mink(4)))))",
            ),
            (
                "slot_contraction_p(mink(4,a))*trace(bis(4),sym(F(in,out,mink(4,a))))",
                "trace(bis(4),sym(F(in,out,slot_contraction_p(mink(4)))))",
            ),
        ] {
            let expression = parse(input);
            assert_eq!(expression.schoonschip(), expression, "{input}");
            assert_eq!(
                expression.schoonschip_with_settings(
                    &SchoonschipSettings::default().with_chain_like_functions(),
                ),
                parse(expected),
                "{input}",
            );
            assert_eq!(
                expression.schoonschip_with_settings(
                    &SchoonschipSettings::default()
                        .with_chain_like_functions()
                        .without_rank1_tensors(),
                ),
                expression,
                "{input}",
            );
        }
        let input = parse("g(mink(4,a),mink(4,b))*slot_contraction_p(mink(4,b))");
        assert_eq!(
            input
                .schoonschip_with_settings(&SchoonschipSettings::default().without_rank1_tensors()),
            parse("slot_contraction_p(mink(4,a))"),
        );
    }

    #[test]
    fn dual_vector_metric_reduction_preserves_native_components_and_admission() {
        use crate::{
            dirac::GammaSimplifySettings,
            tensor::{AlgebraSettings, SymbolicTensor},
        };
        use spenso::{
            network::{
                ExecutionResult, Network, Sequential, SmallestDegree,
                library::{
                    function_lib::Wrap,
                    symbolic::{ExplicitKey, TensorLibrary},
                },
                parsing::{ParseSettings, ShadowedStructure},
                store::NetworkStore,
            },
            structure::{
                abstract_index::{AIND_SYMBOLS, AbstractIndex},
                representation::RepName,
            },
            tensors::{data::DenseTensor, parametric::ParamTensor},
        };
        use symbolica::{atom::Symbol, function};

        type Net = Network<
            NetworkStore<ParamTensor<ShadowedStructure<AbstractIndex>>, Atom>,
            ExplicitKey<AbstractIndex>,
            Symbol,
            AbstractIndex,
        >;
        crate::test_support::test_initialize();
        let base = crate::representations::ColorFundamental {}
            .new_rep(3)
            .to_lib();
        let dual = base.dual();
        let p = SPENSO_TAG.rank_one_tensor_symbol("dual_metric_component_regression::p");
        let q = SPENSO_TAG.rank_one_tensor_symbol("dual_metric_component_regression::q");
        let entries = [
            vec![
                Atom::one() + Atom::i(),
                Atom::num(2) - Atom::i(),
                Atom::num(3) + Atom::num(2) * Atom::i(),
            ],
            vec![
                Atom::num(7) + Atom::num(2) * Atom::i(),
                Atom::num(-3) + Atom::i(),
                Atom::num(5) - Atom::num(4) * Atom::i(),
            ],
            vec![
                Atom::num(-2) + Atom::num(5) * Atom::i(),
                Atom::num(3) + Atom::num(2) * Atom::i(),
                Atom::one() - Atom::i(),
            ],
            vec![
                Atom::num(4) - Atom::i(),
                Atom::num(-2) + Atom::i(),
                Atom::num(2) - Atom::num(3) * Atom::i(),
            ],
        ];
        let mut library =
            TensorLibrary::<ParamTensor<ExplicitKey<AbstractIndex>>, AbstractIndex>::new();
        library.update_ids_from::<ParamTensor<ExplicitKey<AbstractIndex>>>();
        for (head, representation, data) in [
            (p, base, entries[0].clone()),
            (p, dual, entries[1].clone()),
            (q, base, entries[2].clone()),
            (q, dual, entries[3].clone()),
        ] {
            let key = ExplicitKey::<AbstractIndex>::from_iter([representation], head, None);
            library.insert_explicit(key.map_canonical(|structure| {
                ParamTensor::param(
                    DenseTensor::from_storage_data(data, structure)
                        .unwrap()
                        .into(),
                )
            }));
        }
        let functions = Wrap::new_lib();
        let component = |atom: &Atom| {
            let mut network =
                Net::try_from_view(atom.as_view(), &library, &ParseSettings::default()).unwrap();
            network
                .execute::<Sequential, SmallestDegree, _, _, _>(&library, &functions)
                .unwrap();
            match network.result_scalar().unwrap() {
                ExecutionResult::Zero => Atom::Zero,
                ExecutionResult::One => Atom::one(),
                ExecutionResult::Val(value) => value.into_owned(),
            }
        };
        let a = AbstractIndex::Normal(927101);
        let b = AbstractIndex::Normal(927102);
        let algebra = AlgebraSettings {
            gamma: Some(GammaSimplifySettings::canonical()),
            epsilon: true,
            ..Default::default()
        };
        for (rp, rq, vp, vq) in [
            (base, dual, &entries[0], &entries[3]),
            (dual, base, &entries[1], &entries[2]),
        ] {
            let metric = function!(
                ETS.metric,
                rp.dual().to_symbolic([Atom::from(a)]),
                rq.dual().to_symbolic([Atom::from(b)])
            );
            let left = function!(p, rp.to_symbolic([Atom::from(a)]));
            let right = function!(q, rq.to_symbolic([Atom::from(b)]));
            let expected = Atom::sum(vp.iter().zip(vq).map(|(p, q)| p * q));
            let wrong_partner = if rp == base { &entries[2] } else { &entries[3] };
            assert_ne!(
                expected,
                Atom::sum(vp.iter().zip(wrong_partner).map(|(p, q)| p * q))
            );
            let factors = [&metric, &left, &right]
                .map(|factor| SymbolicTensor::infer_indexed(factor.clone()).unwrap());
            for order in [
                [0, 1, 2],
                [0, 2, 1],
                [1, 0, 2],
                [1, 2, 0],
                [2, 0, 1],
                [2, 1, 0],
            ] {
                let product = factors[order[0]]
                    .try_mul(&factors[order[1]])
                    .unwrap()
                    .try_mul(&factors[order[2]])
                    .unwrap();
                assert!(product.is_scalar());
                assert_eq!(component(product.expression()), expected);
                let reused = SymbolicTensor::infer_indexed(Atom::Zero)
                    .unwrap()
                    .with_checked_expression(product.expression().clone())
                    .unwrap();
                for input in [product, reused] {
                    let reduced = input.simplify_algebra(&algebra).unwrap();
                    assert!(
                        SymbolicTensor::infer_indexed(reduced.expression().clone())
                            .unwrap()
                            .is_scalar()
                    );
                    assert_eq!(component(reduced.expression()), expected);
                    let dotted = reduced.to_dots().unwrap();
                    assert!(
                        SymbolicTensor::infer_indexed(dotted.expression().clone())
                            .unwrap()
                            .is_scalar()
                    );
                    assert_eq!(component(dotted.expression()), expected);
                    assert!(
                        dotted
                            .simplify_algebra(&algebra)
                            .unwrap()
                            .same_value(&dotted)
                    );
                }
            }
        }
        // The exact fixed selectors that occur when a native quark matrix is
        // closed use the same reducer, with no selector-specific value rule.
        for coordinate in 0..3 {
            let selectors = function!(
                ETS.metric,
                dual.to_symbolic([Atom::from(a)]),
                base.to_symbolic([Atom::from(b)])
            ) * function!(
                ETS.delta,
                function!(AIND_SYMBOLS.cind, coordinate),
                base.to_symbolic([Atom::from(a)])
            ) * function!(
                ETS.delta,
                function!(AIND_SYMBOLS.cind, coordinate),
                dual.to_symbolic([Atom::from(b)])
            );
            let input = SymbolicTensor::infer_indexed(selectors).unwrap();
            assert_eq!(component(input.expression()), Atom::one());
            let reduced = input.simplify_algebra(&algebra).unwrap().to_dots().unwrap();
            assert!(
                SymbolicTensor::infer_indexed(reduced.expression().clone())
                    .unwrap()
                    .is_scalar()
            );
            assert_eq!(component(reduced.expression()), Atom::one());
        }
        let same_variance = function!(
            SPENSO_TAG.dot,
            function!(p, base.to_symbolic([])),
            function!(q, base.to_symbolic([]))
        );
        assert!(SymbolicTensor::infer_indexed(same_variance).is_err());
        let wrong_dimension = function!(
            SPENSO_TAG.dot,
            function!(p, base.to_symbolic([])),
            function!(
                q,
                crate::representations::ColorFundamental {}
                    .new_rep(4)
                    .to_lib()
                    .dual()
                    .to_symbolic([])
            )
        );
        assert!(SymbolicTensor::infer_indexed(wrong_dimension).is_err());
    }

    #[test]
    fn ordered_contraction_coalesces_generated_leaf_witnesses_across_terms() {
        initialize_vectors();
        let denom = symbol!("spenso::slot_contraction_denom"; Scalar);
        let p = SPENSO_TAG.rank_one_tensor_symbol("spenso::slot_contraction_p");
        let q = SPENSO_TAG.rank_one_tensor_symbol("spenso::slot_contraction_q");
        let terms = (0..128)
            .map(|k| {
                let a = mink!(4, 980_000 + 2 * k);
                let b = mink!(4, 980_001 + 2 * k);
                ETS.metric(&a, &b)
                    * function!(p, k % 4, &a)
                    * function!(q, k % 3, &b)
                    * function!(denom, k).pow(-2)
            })
            .collect::<Vec<_>>();
        let sum = SymbolicTensor::infer(Atom::sum(terms)).unwrap();
        let contractor = SlotContraction::new().admitted(&sum);
        let rewritten = contractor.contract_ordered(
            sum.expression().as_view(),
            true,
            Some(&sum.reduction_observations().candidates),
        );
        {
            let generated = contractor.generated.borrow();
            assert!(generated.has_leaves);
            assert!(generated.subtrees.is_empty());
            assert_eq!(generated.leaf_caches().count(), 1);
            let cache = generated.leaves.leaf_interfaces.read_cache().unwrap();
            // Four p owners + three q owners + twelve p.q pairings + 128 intermediate q(b)/p(b)
            // slots stay bounded by distinct leaves, rather than one table per replacement.
            assert!(cache.lock().unwrap().len() <= 200);
        }
        let finished = contractor.finish_tensor(&sum, rewritten).unwrap();
        assert!(finished.is_scalar());
        assert!(finished.to_dots().unwrap().is_scalar());
    }

    #[test]
    fn a_freshened_leaf_permuted_by_its_symmetry_retains_its_permuted_witness() {
        initialize_vectors();
        tensor_symbol!("spenso::slot_contraction_sym"; Symmetric);
        tensor_symbol!("spenso::slot_contraction_asym"; Antisymmetric);
        SPENSO_TAG.tensor_symbol("spenso::slot_contraction_x");
        // The dummy y sorts before the open index a, which sorts before any
        // fresh dummy: the symmetry normalizer moves a in front of it.
        let _ = parse("slot_contraction_fy*slot_contraction_fa*slot_contraction_fb");
        let [y, a, b] = ["fy", "fa", "fb"].map(|name| format!("mink(4,slot_contraction_{name})"));
        for (closing, head) in [
            // T(y, y, a) freshens to T(d, d, a), which sorts to T(a, d, d).
            (
                format!("slot_contraction_sym({y},{y},{a})"),
                "spenso::slot_contraction_sym",
            ),
            // A(y, a) freshens to A(d, a), which sorts to -A(a, d).
            (
                format!("slot_contraction_asym({y},{a})*slot_contraction_x({y},{b})"),
                "spenso::slot_contraction_asym",
            ),
        ] {
            // A sibling writes the closed dummy y again, which freshens it.
            let source = parse(&closing);
            let admitted = SymbolicTensor::infer(source.clone()).unwrap();
            let contractor = SlotContraction::new().admitted(&admitted);
            let colliding =
                Slot::<LibraryRep, AbstractIndex>::try_from(parse(&y).as_view()).unwrap();
            let normalized = contractor
                .freshen_closed(source.as_view(), &[colliding])
                .unwrap();
            let a = parse(&a);
            let generated = contractor.generated.borrow();
            let mut retained = false;
            normalized.visitor(&mut |node| {
                if let AtomView::Fun(function) = node
                    && function.get_symbol() == symbol!(head)
                {
                    assert_eq!(
                        function.iter().next(),
                        Some(a.as_view()),
                        "{source} -> {normalized}: {node} is not permuted"
                    );
                    let (positive, ports) = generated
                        .leaves
                        .leaf_interfaces
                        .fact(node)
                        .unwrap_or_else(|| panic!("{source} -> {normalized}: {node} unretained"));
                    assert!(positive, "{source} -> {normalized}: {node}");
                    assert!(
                        function.iter().eq(ports.iter().map(Atom::as_view)),
                        "{source} -> {normalized}: {node} -> {ports:?}"
                    );
                    retained = true;
                    return false;
                }
                true
            });
            assert!(retained, "{source} -> {normalized}");
        }
    }

    #[test]
    fn admitted_matcher_without_leaf_cache_keeps_untagged_coefficients_scalar() {
        initialize_vectors();
        let p = SPENSO_TAG.rank_one_tensor_symbol("spenso::slot_contraction_p");
        let q = SPENSO_TAG.rank_one_tensor_symbol("spenso::slot_contraction_q");
        let untagged = symbol!("spenso::slot_contraction_untagged_coeff");
        let rep = Minkowski {}.new_rep(4).to_symbolic([]);
        let coeff = function!(untagged, mink!(4, 981_000));
        let left_vec = function!(p, &rep);
        let right_vec = function!(q, &rep);
        let weighted_dot = function!(SPENSO_TAG.dot, &coeff * &left_vec, &right_vec);
        let plain_dot = function!(SPENSO_TAG.dot, &left_vec, &right_vec);
        let plain_metric = ETS.metric(&left_vec, &right_vec);
        let input = &weighted_dot + function!(p, &right_vec);
        let admitted = SymbolicTensor::from_validated_parts(
            input.clone(),
            PartialStructure::from_logical_slots([]),
        );
        let contractor = SlotContraction::new().admitted(&admitted);
        assert!(admitted.proofs.leaf_interfaces.read_cache().is_none());

        let factors = [coeff.as_view(), left_vec.as_view()];
        assert!(
            contractor
                .normalization_matcher()
                .compact_vector_sequence::<AbstractIndex>(factors.into_iter().enumerate(), false)
                .is_some()
        );
        assert!(
            SlotMatcher::default()
                .compact_vector_sequence::<AbstractIndex>(factors.into_iter().enumerate(), false)
                .is_none()
        );
        assert_eq!(input.normalize_dots(), &weighted_dot + &plain_metric);
        assert_eq!(
            contractor.contract_ordered(
                admitted.expression().as_view(),
                true,
                Some(&admitted.reduction_observations().candidates),
            ),
            &coeff * &plain_dot + &plain_metric,
        );
        assert!(admitted.proofs.leaf_interfaces.read_cache().is_none());
        let generated = contractor.generated.borrow();
        assert!(!generated.has_leaves);
        assert!(generated.subtrees.is_empty());
    }
}
