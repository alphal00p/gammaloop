//! Owned physical preparation, explicit numerator construction, selection and grouping.

mod counting;
#[cfg(test)]
mod routed_tests;
mod routing;
mod selection;
pub use routing::RoutedSet;

use self::counting::Counter;
use self::selection::Selectors;
use super::{
    Arc, BTreeMap, BTreeSet, BeamFrame, BigInt, BigRational, BigUint, CompactDiagram, ControlFlow,
    DiagramCut, DiagramGroup, DiagramInput, DiagramPair, DiagramThresholdCandidate, EdgeId,
    EngineRun, ExternalLabel, ExternalNode, FermionSigns, FeynmanDiagram, GeneratedEdge,
    GenerationError, GenerationReport, GenerationType, Generator, Grouping, Hash, HashMap,
    HedgeGraph, Model, Mutex, Naming, NumeratorOptions, OmittedCounterterms, ParticleId,
    PreparedEdge, PreparedSearch, Request, Run, Selection, SkeletonSnapshot, SourceIdentity, Stage,
    VertexRuleId, unresolved_cut_content,
};
use crate::grouping;
use crate::grouping::DiagramLabels;
use crate::{Classes, CutAmplitude, Range, Restrict, Symmetrize};
use feynkit_amplitude::{Amplitude, AmplitudeOptions, SquaredPairing};
use linnet::half_edge::canon::CanonicalForm;
use linnet::half_edge::generate::batch::{Event, Output};
use linnet::half_edge::generate::{GenerationError as EnumerationError, PlanReport};
use linnet::half_edge::generate::{PlanCriterion, PlanRole, PlanStage};
#[cfg(not(target_arch = "wasm32"))]
use rayon::prelude::{
    IndexedParallelIterator, IntoParallelIterator, IntoParallelRefIterator, ParallelIterator,
    ParallelSliceMut,
};
use std::collections::HashSet;
use std::fmt::{Debug, Formatter, Result as FmtResult};
use std::mem;
use std::slice::Iter;

#[cfg(test)]
use super::cp_merge_diagnostic;

/// Exact physical totals at one loop order, before numerator construction.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct LoopCounts {
    pub skeletons: BigUint,
    pub dressings: BigUint,
    pub diagrams: BigUint,
    pub sum_inv_aut: BigRational,
    pub physical_weight: BigRational,
}

/// Exact totals for the observed search. An interrupted prefix is never a complete result.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    pub skeletons: BigUint,
    pub dressings: BigUint,
    pub diagrams: BigUint,
    pub sum_inv_aut: BigRational,
    pub physical_weight: BigRational,
    pub per_loop: BTreeMap<usize, LoopCounts>,
    /// See [`GenerationReport::omitted_counterterms`].
    pub omitted_counterterms: Option<OmittedCounterterms>,
    pub complete: bool,
}

/// A physically prepared assignment, with cuts and signs but no diagram numerator or ID.
#[derive(Clone)]
pub struct PreparedDiagram {
    input: Arc<DiagramInput>,
    compact: Arc<CompactDiagram<ParticleId, ExternalLabel>>,
    skeleton: SkeletonSnapshot<ParticleId, ExternalLabel>,
    orders: BTreeMap<String, usize>,
}

impl Debug for PreparedDiagram {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        f.debug_struct("PreparedDiagram")
            .field("loops", &self.loops())
            .field("aut", &self.aut())
            .field("orders", &self.orders)
            .finish_non_exhaustive()
    }
}

impl PreparedDiagram {
    pub fn rules(&self) -> impl ExactSizeIterator<Item = VertexRuleId> + '_ {
        self.input.representative.graph.vertices()
    }
    pub fn edges(&self) -> impl ExactSizeIterator<Item = PreparedEdge> + '_ {
        self.input.representative.graph.edges()
    }
    pub fn legs(&self) -> impl Iterator<Item = (usize, ExternalNode, usize)> + '_ {
        self.input.representative.graph.externals()
    }
    pub fn loops(&self) -> usize {
        self.compact.loops
    }
    pub fn aut(&self) -> u128 {
        self.input.representative.symmetry
    }
    pub fn skeleton(&self) -> &SkeletonSnapshot<ParticleId, ExternalLabel> {
        &self.skeleton
    }
    /// An owned graph of the physical representative, built on demand: prepared diagrams
    /// share their skeleton's incidence and keep no graph of their own.
    pub fn to_graph(&self) -> HedgeGraph<ParticleId, VertexRuleId, Option<ExternalNode>> {
        self.input.representative.graph.to_hedge_graph()
    }
    pub fn cuts(&self) -> &[DiagramCut] {
        &self.input.representative.cut_partitions
    }
    pub fn orders(&self) -> &BTreeMap<String, usize> {
        &self.orders
    }
}

/// The one resolved relation survives selection, color filtering and grouping, including empty
/// partner classes. It never changes an absent partner into unrestricted interference.
#[derive(Clone, Debug)]
struct OrderClasses {
    orders: Vec<BTreeMap<String, usize>>,
    allowed: BTreeSet<(usize, usize)>,
}

impl OrderClasses {
    /// Whether `request` relates the coupling-order classes of its diagrams.
    fn classifies(request: &Request) -> bool {
        request.kind == GenerationType::Amplitude && !request.orders.squared.is_empty()
    }
    fn resolve(
        request: &Request,
        orders: impl IntoIterator<Item = BTreeMap<String, usize>>,
    ) -> Option<Self> {
        if !Self::classifies(request) {
            return None;
        }
        let orders: Vec<_> = orders
            .into_iter()
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let mut allowed = BTreeSet::new();
        for (a, left) in orders.iter().enumerate() {
            for (b, right) in orders.iter().enumerate() {
                // A single partner must satisfy every order constraint simultaneously.
                if request.orders.squared.iter().all(|(name, range)| {
                    left.get(name)
                        .copied()
                        .unwrap_or(0)
                        .checked_add(right.get(name).copied().unwrap_or(0))
                        .is_some_and(|sum| range.contains(sum))
                }) {
                    allowed.insert((a, b));
                }
            }
        }
        Some(Self { orders, allowed })
    }
    fn class(&self, orders: &BTreeMap<String, usize>) -> usize {
        self.orders
            .binary_search(orders)
            .expect("observed order class")
    }
    fn retained(&self, class: usize) -> bool {
        self.allowed.iter().any(|&(a, _)| a == class)
    }
    fn pairing(
        &self,
        classes: impl IntoIterator<Item = usize>,
    ) -> Result<SquaredPairing, GenerationError> {
        SquaredPairing::new(self.orders.len(), classes, self.allowed.iter().copied())
            .map_err(|error| GenerationError::Amplitude(Box::new(error)))
    }
}

struct SetContext {
    generator: Generator,
    search: PreparedSearch,
}

/// Compact physical outputs. Cloning a set shares its immutable prepared assignments.
#[derive(Clone)]
pub struct DiagramSet {
    context: Arc<SetContext>,
    // Shared Vec owners retain the discovery buffers without moving their elements into
    // new Arc slice allocations. Routing and construction keep the canonical inventory.
    diagrams: Arc<Vec<PreparedDiagram>>,
    skeletons: Arc<Vec<SkeletonSnapshot<ParticleId, ExternalLabel>>>,
    report: GenerationReport,
    classes: Option<OrderClasses>,
}
impl Debug for DiagramSet {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        f.debug_struct("DiagramSet")
            .field("diagrams", &self.diagrams)
            .field("report", &self.report)
            .finish_non_exhaustive()
    }
}
impl DiagramSet {
    pub fn len(&self) -> usize {
        self.diagrams.len()
    }
    pub fn is_empty(&self) -> bool {
        self.diagrams.is_empty()
    }
    pub fn get(&self, index: usize) -> Option<&PreparedDiagram> {
        self.diagrams.get(index)
    }
    pub fn iter(&self) -> Iter<'_, PreparedDiagram> {
        self.diagrams.iter()
    }
    pub fn report(&self) -> &GenerationReport {
        &self.report
    }
    pub fn skeletons(&self) -> &[SkeletonSnapshot<ParticleId, ExternalLabel>] {
        &self.skeletons
    }
    /// Reusable Feynman-rule evaluator sharing this discovery set's warm rule caches.
    pub fn feynman_rules(&self) -> super::FeynmanRules {
        super::FeynmanRules {
            generator: self.context.generator.clone(),
        }
    }
}

/// Built physical diagrams and their source provenance. Selection and grouping keep the
/// resolved squared-order relation; raw lists passed to `Amplitude::new` remain unrestricted.
#[derive(Clone)]
pub struct BuiltDiagramSet {
    diagrams: Vec<FeynmanDiagram>,
    groups: Vec<DiagramGroup>,
    report: GenerationReport,
    /// Only complete enumeration fixes canonical name positions. Keep this fact after
    /// grouping releases the preparations, independently of later-stage cancellation.
    canonical_names: bool,
    /// The physical preparations that grouping rebuilds its comparison frames from; released
    /// once the set is grouped.
    prepared: Option<Arc<DiagramSet>>,
    relation: Option<OrderClasses>,
    options: NumeratorOptions,
    sources: Vec<usize>,
    // Prepared-source indices whose explicit basis was resolved before cut selection.
    explicit_bases: BTreeSet<usize>,
    /// Diagrams of different classes are never grouped. The class is that of [`Self::relation`].
    /// Without a relation, it is the power of the order that counts the loops of counterterms: a
    /// diagram with a counterterm would else become a factor of one without it.
    classes: Vec<usize>,
}
impl Debug for BuiltDiagramSet {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        f.debug_struct("BuiltDiagramSet")
            .field("diagrams", &self.diagrams)
            .field("groups", &self.groups)
            .field("report", &self.report)
            .finish_non_exhaustive()
    }
}
impl BuiltDiagramSet {
    pub fn len(&self) -> usize {
        self.diagrams.len()
    }
    pub fn is_empty(&self) -> bool {
        self.diagrams.is_empty()
    }
    pub fn get(&self, index: usize) -> Option<&FeynmanDiagram> {
        self.diagrams.get(index)
    }
    pub fn iter(&self) -> Iter<'_, FeynmanDiagram> {
        self.diagrams.iter()
    }
    pub fn diagrams(&self) -> &[FeynmanDiagram] {
        &self.diagrams
    }
    pub fn groups(&self) -> &[DiagramGroup] {
        &self.groups
    }
    pub fn report(&self) -> &GenerationReport {
        &self.report
    }
    /// Originating compact discovery set, while it is still retained.
    ///
    /// Constructed sets keep it so that grouping can rebuild comparison frames. A
    /// collapsing [`Self::group`] releases it, so this returns `None` on every grouped
    /// set, while [`Grouping::None`] keeps it. Clone the `Arc` from
    /// [`RoutedSet::prepared`] or from here before grouping to keep provenance.
    pub fn prepared(&self) -> Option<&Arc<DiagramSet>> {
        self.prepared.as_ref()
    }
    /// Indices into [`Self::prepared`] for each retained diagram in order.
    ///
    /// After a collapsing [`Self::group`] these are the preparation indices of the group
    /// masters, while [`Self::prepared`] itself is released: keep the routed set's
    /// [`RoutedSet::prepared`] `Arc` to resolve them. Member provenance lives in
    /// [`Self::groups`].
    pub fn sources(&self) -> &[usize] {
        &self.sources
    }
    /// Convert a completed diagram set into a symbolic [`Amplitude`], retaining its
    /// squared-amplitude pairing policy.
    ///
    /// Completion, model consistency, sewn/selection-only guards, external states, and
    /// the first diagram's operator are validated eagerly. Remaining diagrams' symbolic
    /// operators are constructed lazily on demand through [`Amplitude::term`],
    /// [`Amplitude::try_terms`], [`Amplitude::expression`], or [`Amplitude::squared`].
    ///
    /// # Errors
    /// Returns [`GenerationError::IncompleteAmplitude`] if discovery or construction did
    /// not complete, or an amplitude error for empty, cross-model, sewn, selection-only,
    /// or externally mismatched sets.
    pub fn into_amplitude(self, options: AmplitudeOptions) -> Result<Amplitude, GenerationError> {
        if !self.report.completed {
            return Err(GenerationError::IncompleteAmplitude);
        }
        let pairing = self
            .relation
            .as_ref()
            .map(|relation| relation.pairing(self.classes.iter().copied()))
            .transpose()?;
        let amplitude = Amplitude::new_deferred(self.diagrams.into_iter().map(Arc::new), options)
            .map_err(Box::new)?;
        Ok(match pairing {
            Some(pairing) => amplitude.with_pairing(pairing).map_err(Box::new)?,
            None => amplitude,
        })
    }
    fn singleton_groups(&mut self) -> Result<(), GenerationError> {
        self.groups = self
            .diagrams
            .iter()
            .zip(&self.sources)
            .enumerate()
            .map(|(i, (diagram, &source))| {
                Ok(DiagramGroup::singleton(
                    i,
                    source,
                    source_identity(diagram)?,
                    diagram.overall_factor().clone(),
                ))
            })
            .collect::<Result<_, GenerationError>>()?;
        self.validate_groups()
    }
    /// Whether grouping collapsed this set, which then no longer retains its preparations.
    fn grouped(&self) -> bool {
        self.prepared.is_none()
    }
    /// Finish a stage: report it done and keep its interruption state.
    fn done(mut self, run: &Run) -> Self {
        run.report_progress_with_zero_count(
            Stage::Done,
            self.len(),
            Some(self.len()),
            self.report.zero_numerator_count.clone(),
        );
        self.report.completed &= !run.cancellation_requested();
        self
    }
    /// Select a subset while reporting scanned inputs and retaining interruption state.
    pub fn select(&self, selection: &Selection, run: &Run) -> Result<Self, GenerationError> {
        if matches!(self.options.naming, Naming::None)
            && (selection
                .selected_diagram_names
                .as_ref()
                .is_some_and(|names| !names.is_empty())
                || !selection.vetoed_diagram_names.is_empty())
        {
            return Err(GenerationError::NamesRequireNamedOutput);
        }
        if self.grouped() && !selection.forced_cuts.is_empty() {
            return Err(GenerationError::InvalidRequest(
                "forced cuts must be selected before grouping".into(),
            ));
        }
        let mut result = Self {
            diagrams: Vec::new(),
            groups: Vec::new(),
            report: self.report.clone(),
            canonical_names: self.canonical_names,
            prepared: self.prepared.clone(),
            relation: self.relation.clone(),
            options: self.options.clone(),
            sources: Vec::new(),
            explicit_bases: self.explicit_bases.clone(),
            classes: Vec::new(),
        };
        let mut matched = vec![false; selection.forced_cuts.len()];
        run.report_progress_with_zero_count(
            Stage::Selection,
            0usize,
            Some(self.len()),
            result.report.zero_numerator_count.clone(),
        );
        if run.cancellation_requested() {
            result.report.retained_count = 0usize.into();
            return Ok(result.done(run));
        }
        let (selected, vetoed) = Selectors::new(
            self.diagrams.iter(),
            self.report.completed,
            self.canonical_names,
        )
        .resolve_selection(selection)?;
        run.in_pool(|| -> Result<(), GenerationError> {
            for (index, diagram) in self.diagrams.iter().enumerate() {
                if run.cancellation_requested() {
                    break;
                }
                'candidate: {
                    selection.match_forced_cuts(diagram, &mut matched);
                    if selected
                        .as_ref()
                        .is_some_and(|indices| !indices.contains(&index))
                        || vetoed.contains(&index)
                    {
                        break 'candidate;
                    }
                    let mut diagram = diagram.clone();
                    if !selection.forced_cuts.is_empty() {
                        let Some(selected) = selection.retain_cuts(diagram, &mut matched)? else {
                            break 'candidate;
                        };
                        diagram = selected;
                    }
                    let output = result.len();
                    let mut group = self.groups[index].clone();
                    group.master = output;
                    for member in &mut group.members {
                        member.diagram = output
                    }
                    result.diagrams.push(diagram);
                    result.sources.push(self.sources[index]);
                    result.classes.push(self.classes[index]);
                    result.groups.push(group);
                }
                run.report_progress_with_zero_count(
                    Stage::Selection,
                    index + 1,
                    Some(self.len()),
                    result.report.zero_numerator_count.clone(),
                );
            }
            Ok(())
        })??;
        result.report.completed &= !run.cancellation_requested();
        if result.report.completed
            && let Some((_, cut)) = selection
                .forced_cuts
                .iter()
                .enumerate()
                .find(|(i, _)| !matched[*i])
        {
            return Err(GenerationError::UnknownForcedCut {
                edges: cut.iter().map(|e| e.0).collect(),
            });
        }
        result.report.retained_count = result.len().into();
        result.validate_groups()?;
        Ok(result.done(run))
    }
}

/// The identity a group member records for its named source diagram.
fn source_identity(diagram: &FeynmanDiagram) -> Result<Option<SourceIdentity>, GenerationError> {
    diagram
        .name()
        .map(|name| {
            Ok(SourceIdentity {
                id: diagram.id()?,
                name: name.to_owned(),
            })
        })
        .transpose()
}

/// Enumerated assignments awaiting physical preparation. A pool with several threads prepares
/// them in bounded batches; one thread prepares each assignment as it is found.
struct Batches<A> {
    pending: Vec<CompactDiagram<ParticleId, ExternalLabel>>,
    size: usize,
    accept: A,
}

impl<A> Batches<A>
where
    A: FnMut(Vec<CompactDiagram<ParticleId, ExternalLabel>>) -> Result<(), GenerationError>,
{
    /// Batches for the run's pool.
    fn new(run: &Run, accept: A) -> Self {
        let threads = if run.on_caller() || cfg!(target_arch = "wasm32") {
            1
        } else {
            rayon::current_num_threads()
        };
        let size = if threads == 1 { 1 } else { 8 * threads };
        Self {
            pending: Vec::with_capacity(size),
            size,
            accept,
        }
    }

    fn push(
        &mut self,
        diagram: CompactDiagram<ParticleId, ExternalLabel>,
    ) -> Result<(), GenerationError> {
        self.pending.push(diagram);
        if self.pending.len() < self.size {
            return Ok(());
        }
        self.flush()
    }

    fn flush(&mut self) -> Result<(), GenerationError> {
        if self.pending.is_empty() {
            return Ok(());
        }
        (self.accept)(std::mem::replace(
            &mut self.pending,
            Vec::with_capacity(self.size),
        ))
    }
}

impl Run {
    /// Whether an explicit single thread runs every stage serially on the caller, without
    /// creating a Rayon pool.
    fn on_caller(&self) -> bool {
        self.threads == Some(1)
    }

    /// Map `items` in their order: in parallel on the current Rayon pool, serially on the caller
    /// for a single thread and on WebAssembly. The output order never depends on the thread
    /// count. Every item is mapped, so callers read failures in item order and report the first
    /// one, as a serial loop would.
    ///
    /// Items are diagrams, whose costs differ by orders of magnitude while neighbours, such as the
    /// flavours of one graph, cost alike. Each one is therefore a job of its own, so that no
    /// worker is left with a run of expensive ones.
    pub(crate) fn map_ordered<T: Send, U: Send>(
        &self,
        items: Vec<T>,
        map: impl Fn(T) -> U + Send + Sync,
    ) -> Vec<U> {
        #[cfg(not(target_arch = "wasm32"))]
        if !self.on_caller() {
            return items.into_par_iter().with_max_len(1).map(map).collect();
        }
        items.into_iter().map(map).collect()
    }
}

impl PreparedSearch {
    /// Prepare one enumerated assignment physically, or reject it.
    fn prepare(
        &self,
        generator: &Generator,
        compact: CompactDiagram<ParticleId, ExternalLabel>,
    ) -> Result<Option<PreparedDiagram>, GenerationError> {
        // Hooks have already accepted this member. Its transformed images may have been
        // rejected, so only the later fold over accepted members may assign multiplicity.
        let sewn_pair_orbit = if self.request.has_pruning_hooks() {
            1
        } else if let Some(multiplicity) = self.externals.sewn_pair_orbit(&compact) {
            multiplicity
        } else {
            return Ok(None);
        };
        // Symmetrized amplitude legs are interchangeable in the query and in the views that
        // hooks see, so this one member stands for every labelling of its orbit.
        let multiplicity = sewn_pair_orbit
            .checked_mul(self.externals.interchangeable_leg_permutations()?)
            .ok_or(GenerationError::ArithmeticOverflow("orbit multiplicity"))?;
        let aut = compact.symmetry_factor()?;
        let graph = self.externals.graph(&compact, &self.signatures);
        let Some(input) = generator.diagram_input(
            &self.resolved,
            graph,
            aut,
            multiplicity,
            &self.request,
            &Grouping::None,
        )?
        else {
            return Ok(None);
        };
        let mut orders = BTreeMap::<String, usize>::new();
        for rule in input.representative.graph.vertices() {
            for (name, &power) in &self.rule_orders[rule.index()] {
                let entry = orders.entry(name.clone()).or_default();
                *entry = entry
                    .checked_add(power)
                    .ok_or(GenerationError::ArithmeticOverflow("coupling order"))?
            }
        }
        let skeleton = compact.skeleton_snapshot();
        Ok(Some(PreparedDiagram {
            input: Arc::new(input),
            compact: Arc::new(compact),
            skeleton,
            orders,
        }))
    }

    fn aggregation_key(&self, diagram: &PreparedDiagram) -> Option<AggregationKey> {
        if self.resolved.identifies_mirror_images() {
            Some(AggregationKey::Physical(OrbitKey::of(&diagram.input)))
        } else if self.request.has_pruning_hooks() {
            self.externals
                .sewn_pair_key(&diagram.compact)
                .map(AggregationKey::Beam)
        } else {
            None
        }
    }

    /// Visit the prepared assignments in enumeration order; batches are prepared in parallel.
    /// Count uses this same physical preparation boundary and retains only exact orbit
    /// keys/class accumulators, never all prepared graphs or numerators.
    fn visit(
        &self,
        generator: &Generator,
        run: &Run,
        mut accept: impl FnMut(PreparedDiagram) -> Result<(), GenerationError> + Send,
    ) -> Result<(GenerationReport, BTreeMap<usize, LoopCounts>), GenerationError> {
        let mut prepared = BigUint::default();
        self.enumerate(run, |batch| {
            if run.cancellation_requested() {
                return Ok(());
            }
            // Accept in order, stopping where a serial run would: at the first failure, or
            // once cancellation follows a report.
            for diagram in run.map_ordered(batch, |compact| self.prepare(generator, compact)) {
                if let Some(diagram) = diagram? {
                    accept(diagram)?;
                }
                prepared += 1u8;
                if run.has_progress() {
                    run.report_progress(Stage::Prepare, prepared.clone(), None);
                }
                if run.cancellation_requested() {
                    break;
                }
            }
            Ok(())
        })
    }

    /// Enumerate assignments in their deterministic order, in batches for the run's pool.
    pub(super) fn enumerate(
        &self,
        run: &Run,
        accept: impl FnMut(
            Vec<CompactDiagram<ParticleId, ExternalLabel>>,
        ) -> Result<(), GenerationError>
        + Send,
    ) -> Result<(GenerationReport, BTreeMap<usize, LoopCounts>), GenerationError> {
        let progress = Mutex::new((BigUint::default(), BTreeMap::<usize, LoopCounts>::new()));
        let engine = EngineRun::default()
            .parallel(run.parallel && !run.on_caller())
            .check_heredity(run.check_heredity)
            .progress(|update| {
                let mut progress = progress.lock().unwrap();
                let delta = &update.topologies - &progress.0;
                progress.0 = update.topologies.clone();
                progress.1.entry(update.loops).or_default().skeletons += delta;
                if run.has_progress() {
                    run.report_progress(Stage::Skeletons, update.topologies.clone(), None);
                }
                if run.cancellation_requested() {
                    ControlFlow::Break(())
                } else {
                    ControlFlow::Continue(())
                }
            })
            .abort_check(|| run.cancellation_requested());
        let mut dressings = BigUint::default();
        let mut visit = |batches: &mut Batches<_>,
                         compact: CompactDiagram<ParticleId, ExternalLabel>|
         -> Result<(), GenerationError> {
            dressings += 1u8;
            progress
                .lock()
                .unwrap()
                .1
                .entry(compact.loops)
                .or_default()
                .dressings += 1u8;
            if run.cancellation_requested() {
                return Ok(());
            }
            if run.has_progress() {
                run.report_progress(Stage::Dressing, dressings.clone(), None);
            }
            if run.cancellation_requested() {
                return Ok(());
            }
            batches.push(compact)
        };
        let enumerate = || -> Result<(), GenerationError> {
            if self.externals.vetoed(&self.restrictions) {
                return Ok(());
            }
            let Some(plan) = &self.plan else {
                return Ok(());
            };
            let mut batches = Batches::new(run, accept);
            if let Some((_, dispatch)) = &self.request.deferred_hooks {
                let mut driver = plan.batched(&engine, Output::Diagrams)?;
                loop {
                    match driver.poll()? {
                        Event::Batch(mut requests) => {
                            let batch_len = requests.len();
                            let mut skipped = Vec::new();
                            if !self.request.class_dressings {
                                let mut index = 0;
                                requests.retain(|request| {
                                    let skip = request
                                        .dressing()
                                        .is_some_and(|view| view.has_class_edges());
                                    if skip {
                                        skipped.push((index, request.reply(true)));
                                    }
                                    index += 1;
                                    !skip
                                });
                            }
                            if requests.is_empty() {
                                let replies = skipped
                                    .into_iter()
                                    .map(|(_, reply)| reply)
                                    .collect::<Vec<_>>();
                                driver.resolve(&replies)?;
                                continue;
                            }
                            match dispatch(requests) {
                                ControlFlow::Continue(mut replies) => {
                                    if replies.len() != batch_len - skipped.len() {
                                        driver.abort();
                                        return Err(GenerationError::Enumeration(
                                            EnumerationError::InvalidReply,
                                        ));
                                    }
                                    // Linnet validates the original ticket order. Keep callback
                                    // replies in their supplied order so malformed batches still fail.
                                    for (index, reply) in skipped {
                                        replies.insert(index, reply);
                                    }
                                    driver.resolve(&replies)?;
                                }
                                ControlFlow::Break(()) => {
                                    run.cancellation.cancel();
                                    driver.abort();
                                }
                            }
                        }
                        Event::Diagram(diagram) => visit(&mut batches, *diagram)?,
                        Event::Yield | Event::Progress(_) => {
                            if run.cancellation_requested() {
                                driver.abort()
                            }
                        }
                        Event::Done => break,
                        Event::Skeleton(_) => unreachable!("diagram output requested"),
                    }
                }
            } else {
                for diagram in plan.diagrams(&engine)? {
                    visit(&mut batches, diagram)?;
                }
            }
            batches.flush()
        };
        run.in_pool(enumerate)??;
        drop(engine);
        let (topology_count, per_loop) = progress.into_inner().unwrap();
        Ok((
            GenerationReport {
                topology_count,
                interaction_assignment_count: dressings,
                omitted_counterterms: self.signatures.omitted.clone(),
                completed: !run.cancellation_requested(),
                ..Default::default()
            },
            per_loop,
        ))
    }
}

#[derive(PartialEq, Eq, Hash)]
enum AggregationKey {
    Physical(OrbitKey),
    Beam(CanonicalForm<usize, ParticleId, Option<ExternalLabel>>),
}

/// A collision-free compact equality key used only when the requested mirror quotient requires
/// merging physical representatives. It owns no graph, rule table, numerator or canonical ID.
#[derive(PartialEq, Eq, Hash)]
struct OrbitKey {
    rules: Vec<VertexRuleId>,
    edges: Vec<GeneratedEdge>,
    cuts: Vec<DiagramCut>,
    thresholds: Vec<DiagramThresholdCandidate>,
    spectator_cuts: Vec<feynkit_graph::DiagramSpectatorCut>,
    aut: u128,
    signs: FermionSigns,
}
impl OrbitKey {
    fn of(input: &DiagramInput) -> Self {
        let graph = &input.representative;
        Self {
            rules: graph.graph.vertices().collect(),
            edges: graph.graph.edges().collect(),
            cuts: graph.cut_partitions.clone(),
            thresholds: graph.topology_threshold_candidates.clone(),
            spectator_cuts: graph.spectator_cuts.clone(),
            aut: graph.symmetry,
            signs: input.signs,
        }
    }
}

impl Request {
    pub fn explain(&self, model: &Model) -> Result<PlanReport, GenerationError> {
        let search = Generator::new(Arc::new(model.clone())).search(self, Classes::Auto)?;
        let pruner = super::enumeration::Pruner::new(model, self, search.externals.legs().count());
        let mut report = search.report;
        let mut criterion = |name: &str, effective: String, stage, hereditary, role| {
            report.criteria.push(PlanCriterion {
                criterion: name.into(),
                effective,
                stage,
                hereditary,
                role,
            });
        };
        if self.restrictions != Restrict::default() {
            criterion(
                "physical restrictions",
                format!(
                    "resolved before theory compilation: {:?}; external legs checked before enumeration",
                    search.restrictions
                ),
                PlanStage::Planning,
                false,
                PlanRole::Restriction,
            );
            if search.resolved.identifies_mirror_images()
                && (search.restrictions.vertices.is_some()
                    || !search.restrictions.vertex_veto.is_empty())
            {
                criterion(
                    "interaction restriction after CP repair",
                    format!(
                        "allow={:?}, exclude={:?}",
                        search.restrictions.vertices, search.restrictions.vertex_veto
                    ),
                    PlanStage::Preparation,
                    false,
                    PlanRole::FinalCheck,
                );
            }
        }
        if let Some(omitted) = &search.signatures.omitted {
            criterion(
                "counterterm rules",
                omitted.to_string(),
                PlanStage::Planning,
                false,
                PlanRole::Restriction,
            );
        }
        let topology = &self.topology;
        if topology.self_energies.enabled()
            || topology.leg_insertions.enabled()
            || topology.tadpoles.enabled()
            || topology.snails.enabled()
            || topology.factorized_loops != Range::Unrestricted
        {
            if pruner.prunes_insertion_bridges() {
                criterion(
                    "hereditary insertion-bridge veto",
                    "partial skeletons: finalized bridges with a loop and at most one external leg"
                        .into(),
                    PlanStage::Skeletons,
                    true,
                    PlanRole::Propagator,
                );
            }
            criterion(
                "physical topology vetoes",
                format!(
                    "complete states only; self_energies={:?}, leg_insertions={:?}, tadpoles={:?}, snails={:?}, factorized_loops={:?}; unknown mass vetoed only when both masses are excluded",
                    topology.self_energies,
                    topology.leg_insertions,
                    topology.tadpoles,
                    topology.snails,
                    topology.factorized_loops
                ),
                PlanStage::Skeletons,
                false,
                PlanRole::FinalCheck,
            );
            if pruner.needs_dressing_check() {
                criterion(
                    "physical topology vetoes",
                    format!(
                        "complete states only; mass-selective check with self_energies={:?}, leg_insertions={:?}, tadpoles={:?}, snails={:?}, factorized_loops={:?}",
                        topology.self_energies,
                        topology.leg_insertions,
                        topology.tadpoles,
                        topology.snails,
                        topology.factorized_loops
                    ),
                    PlanStage::Dressing,
                    false,
                    PlanRole::FinalCheck,
                );
            }
        }
        if self.symmetrization != Symmetrize::default() {
            criterion(
                "external symmetrization",
                format!(
                    "{:?}; interchangeable leg classes in the native query, sewn-pair orbit representatives and multiplicities during preparation",
                    self.symmetrization
                ),
                PlanStage::Planning,
                false,
                PlanRole::Restriction,
            );
            if self.kind == GenerationType::CrossSection && self.symmetrization.initial {
                criterion(
                    "sewn-pair orbit",
                    "canonical orbit representative with exact orbit multiplicity".into(),
                    PlanStage::Preparation,
                    false,
                    PlanRole::FinalCheck,
                );
            }
        }
        if self.kind == GenerationType::CrossSection {
            criterion(
                "physical cuts",
                format!(
                    "resolved final states={:?}; covariant partners included; blobs={:?}, spectators={:?}; retain a candidate only with a matching physical cut",
                    search
                        .resolved
                        .outgoing
                        .iter()
                        .map(|state| state
                            .iter()
                            .map(|particle| particle.pdg_code)
                            .collect::<Vec<_>>())
                        .collect::<Vec<_>>(),
                    self.cuts.blobs,
                    self.cuts.spectators
                ),
                PlanStage::Preparation,
                false,
                PlanRole::FinalCheck,
            );
            if self.cuts.amplitude != CutAmplitude::default() {
                criterion(
                    "cut amplitude",
                    format!(
                        "sum(left loops, right loops)={:?}; each side's coupling orders={:?}",
                        self.cuts.amplitude.loops, self.cuts.amplitude.orders.plain
                    ),
                    PlanStage::Preparation,
                    false,
                    PlanRole::FinalCheck,
                );
            }
            if let Some(unresolved) = unresolved_cut_content(model, self)? {
                criterion(
                    "perturbative unresolved cut content",
                    format!(
                        "orders={:?}; additional massless particles={:?}; maximum multiplicity={}",
                        self.orders.perturbative,
                        unresolved.particles,
                        unresolved.maximum_multiplicity
                    ),
                    PlanStage::Preparation,
                    false,
                    PlanRole::FinalCheck,
                );
            }
            if self.cuts.sewn_tadpoles {
                criterion(
                    "sewn tadpoles",
                    "exclude tadpole creation under initial-state sewing".into(),
                    PlanStage::Preparation,
                    false,
                    PlanRole::FinalCheck,
                );
            }
            if self.cuts.symmetrize_left_right {
                criterion(
                    "left/right quotient",
                    "one global exchange of every sewn initial pair; canonical representatives merge with summed multiplicities".into(),
                    PlanStage::Preparation,
                    false,
                    PlanRole::FinalCheck,
                );
            }
        } else if !self.orders.squared.is_empty() {
            criterion(
                "squared-order partner relation",
                format!(
                    "{:?}; whole-class final check after physical preparation: one common observed partner must satisfy every summed-order bound; retain the symmetric ordered relation through selection and grouping",
                    self.orders.squared
                ),
                PlanStage::Preparation,
                false,
                PlanRole::FinalCheck,
            );
        }
        criterion(
            "physical preparation",
            "cross-section assignments first need the species of some expanded physical-cut target; possible assignments still require canonicalization, CP-rule validation and fermion-flow/sign preparation; no numerator or final diagram is constructed by explain".into(),
            PlanStage::Preparation,
            false,
            PlanRole::FinalCheck,
        );
        Ok(report)
    }
    /// Prepare physical assignments without constructing numerators.
    ///
    /// Cross-section assignments missing the particle/antiparticle species of
    /// every expanded final-state alternative are rejected before CP-rule
    /// validation. This is only a necessary bound: exact cut multiplicity,
    /// connectivity and the remaining physical filters are still checked.
    /// Assignments passing the bound retain their ordinary validation errors.
    pub fn generate(&self, model: Arc<Model>, run: &Run) -> Result<DiagramSet, GenerationError> {
        let generator = Generator::new(model);
        let mut search = generator.search(self, run.classes)?;
        let mut diagrams: Vec<PreparedDiagram> = Vec::new();
        let mut firsts = HashMap::new();
        let (mut report, _) = search.visit(&generator, run, |diagram| {
            if let Some(key) = search.aggregation_key(&diagram) {
                let index = diagrams.len();
                let first = *firsts.entry(key).or_insert(index);
                if first != index {
                    let multiplicity = diagrams[first]
                        .input
                        .multiplicity
                        .checked_add(diagram.input.multiplicity)
                        .ok_or(GenerationError::ArithmeticOverflow("orbit multiplicity"))?;
                    // An accepted symmetry orbit can contain several compact assignments.
                    // Keep its least canonical source, independently of Classes' visit order.
                    if diagram.compact.canonical_form() < diagrams[first].compact.canonical_form() {
                        diagrams[first] = diagram;
                    }
                    Arc::make_mut(&mut diagrams[first].input).multiplicity = multiplicity;
                    return Ok(());
                }
            }
            diagrams.push(diagram);
            Ok(())
        })?;
        report.spectator_only_count = search
            .resolved
            .spectator_only
            .load(std::sync::atomic::Ordering::Relaxed)
            .into();
        let classes = OrderClasses::resolve(self, diagrams.iter().map(|d| d.orders.clone()));
        if let Some(classes) = &classes {
            diagrams.retain(|diagram| classes.retained(classes.class(&diagram.orders)));
        }
        // Canonical positions own GL names, independently of search, Classes and grouping.
        // Warm the cached forms in parallel before sorting; numerator construction preserves
        // this order. Prefixes remain an explicit build demand. A stable sort of positions is
        // the stable sort of the diagrams, which then move once instead of at every swap.
        let order = run.in_pool(|| {
            let canonical = |&left: &usize, &right: &usize| {
                diagrams[left]
                    .compact
                    .canonical_form()
                    .cmp(diagrams[right].compact.canonical_form())
            };
            let mut order = (0..diagrams.len()).collect::<Vec<_>>();
            #[cfg(not(target_arch = "wasm32"))]
            if run.parallel && run.threads != Some(1) {
                diagrams.par_iter().for_each(|diagram| {
                    diagram.compact.canonical_form();
                });
                order.par_sort_by(canonical);
                return order;
            }
            order.sort_by(canonical);
            order
        })?;
        let mut unsorted = diagrams.into_iter().map(Some).collect::<Vec<_>>();
        let diagrams = order
            .into_iter()
            .map(|position| {
                unsorted[position]
                    .take()
                    .expect("positions are a permutation")
            })
            .collect::<Vec<_>>();
        let mut skeletons = Vec::new();
        let mut seen = HashSet::new();
        for diagram in &diagrams {
            if seen.insert(diagram.skeleton.storage_id()) {
                skeletons.push(diagram.skeleton.clone());
            }
        }
        report.retained_count = diagrams.len().into();
        run.report_progress(Stage::Done, diagrams.len(), Some(diagrams.len()));
        report.completed &= !run.cancellation_requested();
        // Results retain physical tables and model ownership, never an executable plan or
        // callback closure (which may itself own Python objects and execution-local state).
        search.plan = None;
        search.request.prune_skeletons = None;
        search.request.prune_dressings = None;
        search.request.select = None;
        search.request.deferred_hooks = None;
        Ok(DiagramSet {
            context: Arc::new(SetContext { generator, search }),
            diagrams: Arc::new(diagrams),
            skeletons: Arc::new(skeletons),
            report,
            classes,
        })
    }
    /// Compose [`Self::generate`] and [`DiagramSet::build`] under one [`Run`].
    ///
    /// Both stage boundaries stay explicit: this returns the built set, not an amplitude, so
    /// completion checks and squared-order interference pairs are still resolved by
    /// [`BuiltDiagramSet::into_amplitude`]. Hooks, cancellation and heredity checks apply to
    /// discovery exactly as in [`Self::generate`]. When this call returns `Ok` (including an
    /// incomplete result after cancellation), the progress callback receives one terminal
    /// [`Stage::Done`] from numerator construction; errors returned as `Err` stop before emitting
    /// `Stage::Done`. Cancellation observed during discovery or routing yields an incomplete
    /// result with zero built diagrams, whereas cancellation during numerator construction can
    /// retain already-built diagrams; in every cancelled case `into_amplitude` rejects the
    /// incomplete result.
    ///
    /// # Errors
    /// Propagates discovery, routing and numerator-construction errors from the two stages.
    ///
    /// ```no_run
    /// # use std::sync::Arc;
    /// # use feynkit_amplitude::AmplitudeOptions;
    /// # use feynkit_generator::{
    /// #     GenerationError, Loops, Naming, NumeratorOptions, Process, Run, TopologyRules,
    /// # };
    /// # use feynkit_model::Model;
    /// # fn example(model: Arc<Model>) -> Result<(), GenerationError> {
    /// let request = Process::new(["g", "g"], ["H", "g"])
    ///     .amplitude(Loops::total(1..=1))
    ///     .with_topology(TopologyRules::amputated());
    /// let options = NumeratorOptions::default().with_naming(Naming::prefix("D"));
    /// let built = request.build(model, &options, &Run::default())?;
    /// let amplitude = built.into_amplitude(AmplitudeOptions::default())?;
    /// # Ok(()) }
    /// ```
    pub fn build(
        &self,
        model: Arc<Model>,
        options: &NumeratorOptions,
        run: &Run,
    ) -> Result<BuiltDiagramSet, GenerationError> {
        self.generate(model, &run.intermediate_stage())?
            .build(options, run)
    }
    /// Exact totals of the diagrams that [`Self::generate`] retains, without retaining them.
    ///
    /// Amplitudes without pruning hooks whose anticommuting lines cannot branch are counted
    /// from their enumerated assignments; other requests count through physical preparation.
    /// Both give the same totals and progress.
    pub fn count(&self, model: Arc<Model>, run: &Run) -> Result<Counts, GenerationError> {
        let generator = Generator::new(model);
        let search = generator.search(self, run.classes)?;
        if let Some(counter) = Counter::new(&search, &generator.model)? {
            return counter.count(self, run);
        }
        self.count_prepared(&generator, &search, run)
    }

    /// [`Self::count`] through physical preparation.
    fn count_prepared(
        &self,
        generator: &Generator,
        search: &PreparedSearch,
        run: &Run,
    ) -> Result<Counts, GenerationError> {
        let mut by_class = BTreeMap::<BTreeMap<String, usize>, BTreeMap<usize, LoopCounts>>::new();
        let mut seen = HashSet::new();
        let (report, mut per_loop) = search.visit(generator, run, |diagram| {
            let input = &diagram.input;
            let first = search
                .aggregation_key(&diagram)
                .is_none_or(|key| seen.insert(key));
            let row = by_class
                .entry(diagram.orders.clone())
                .or_default()
                .entry(diagram.loops())
                .or_default();
            if first {
                row.diagrams += 1u8;
                row.sum_inv_aut += BigRational::new(BigInt::from(1), BigInt::from(diagram.aut()));
            }
            let negative = input.signs.internal_loop_negative
                ^ (input.signs.include_external_ordering && input.signs.external_ordering_negative)
                ^ (input.signs.include_antifermion_spin_sum
                    && input.signs.antifermion_spin_sum_negative);
            let numerator = BigInt::from(input.multiplicity) * if negative { -1 } else { 1 };
            row.physical_weight += BigRational::new(numerator, BigInt::from(diagram.aut()));
            Ok(())
        })?;
        let classes = OrderClasses::resolve(self, by_class.keys().cloned());
        for (orders, counts) in by_class {
            if classes
                .as_ref()
                .is_some_and(|classes| !classes.retained(classes.class(&orders)))
            {
                continue;
            }
            for (loops, row) in counts {
                let total = per_loop.entry(loops).or_default();
                total.diagrams += row.diagrams;
                total.sum_inv_aut += row.sum_inv_aut;
                total.physical_weight += row.physical_weight;
            }
        }
        Ok(Counts::of(report, per_loop, run))
    }
}

impl BuiltDiagramSet {
    /// Validate collapsed group provenance against the finalized master list.
    pub fn validate_groups(&self) -> Result<(), GenerationError> {
        if self.groups.len() != self.diagrams.len() {
            return Err(GenerationError::InvalidGroups(format!(
                "{} groups do not cover {} collapsed diagrams",
                self.groups.len(),
                self.diagrams.len()
            )));
        }
        let mut masters = BTreeSet::new();
        for (group_index, group) in self.groups.iter().enumerate() {
            if group.master >= self.diagrams.len() || !masters.insert(group.master) {
                return Err(GenerationError::InvalidGroups(format!(
                    "group {group_index} has invalid or duplicate master {}",
                    group.master
                )));
            }
            if group.members.is_empty()
                || group
                    .members
                    .iter()
                    .any(|member| member.diagram != group.master)
            {
                return Err(GenerationError::InvalidGroups(format!(
                    "group {group_index} has no members or a member assigned to another master"
                )));
            }
            self.diagrams[group.master].validate()?;
        }
        if masters != (0..self.diagrams.len()).collect::<BTreeSet<_>>() {
            return Err(GenerationError::InvalidGroups(
                "collapsed diagram masters are not covered exactly once".to_owned(),
            ));
        }
        Ok(())
    }
}

impl BuiltDiagramSet {
    /// Compare numerators only within a resolved squared-order class. Rebuild the requested
    /// comparison frame through the original canonical owner, then transport selected cuts and
    /// explicitly chosen loop edges through its actual edge permutation.
    ///
    /// Grouping consumes the set: [`Grouping::None`] returns it as it is, and a collapsed set
    /// moves the masters' owners and releases the physical preparations it was grouped from.
    ///
    /// # Errors
    /// Returns errors for already-grouped input, invalid grouping options, frame or routing
    /// transport, numerator comparison, or invalid group provenance.
    pub fn group(mut self, grouping: &Grouping, run: &Run) -> Result<Self, GenerationError> {
        if matches!(grouping, Grouping::None) {
            return Ok(self.done(run));
        }
        let Some(prepared) = self.prepared.clone() else {
            return Err(GenerationError::InvalidRequest("group an ungrouped built set; grouping a collapsed set would lose its source terms".into()));
        };
        // Canonical comparison alone is an exact grouping mode without samples; scalar
        // rescaling compares sample ratios, so it never decides from one sample.
        grouping.validate_sample_count()?;
        let context = &prepared.context;
        let mut order = (0..self.len()).collect::<Vec<_>>();
        // This is the former pre-preparation ordering boundary, demanded only by grouping.
        order.sort_by(|&a, &b| {
            prepared.diagrams[self.sources[a]]
                .compact
                .canonical_form()
                .cmp(prepared.diagrams[self.sources[b]].compact.canonical_form())
        });
        let prepare = |&index: &usize| -> Result<Option<PreparedGroupingEntry>, GenerationError> {
            if run.cancellation_requested() {
                return Ok(None);
            }
            let source = &prepared.diagrams[self.sources[index]];
            let raw = context
                .search
                .externals
                .graph(&source.compact, &context.search.signatures);
            // A cross section with exchangeable beams also compares each source in the
            // beam-exchanged frame of its orbit, prepared like any other source.
            let has_beam_image = context
                .search
                .externals
                .sewn_pair_images(&raw)
                .next()
                .is_some();
            let image_raw = has_beam_image.then(|| raw.clone());
            let input = context
                .generator
                .diagram_input(
                    &context.search.resolved,
                    raw,
                    source.aut(),
                    source.input.multiplicity,
                    &context.search.request,
                    grouping,
                )?
                .ok_or_else(|| {
                    GenerationError::InvalidGroups(
                        "grouping changed physical preparation acceptance".into(),
                    )
                })?;
            // Both preparations reframe the same assignment: move the requested factors from
            // the ungrouped physical frame into the comparison and representative frames.
            let ungrouped = &source.input.representative.graph;
            let comparison_options = ungrouped
                .frame_map(&input.comparison.graph)
                .options(&self.options)?;
            let representative_frame = ungrouped.frame_map(&input.representative.graph);
            let representative_options = representative_frame.options(&self.options)?;
            let new_internal = input
                .representative
                .graph
                .edges()
                .enumerate()
                .filter_map(|(edge, data)| (!data.is_external()).then_some(edge))
                .collect::<Vec<_>>();
            let mut pair = context.generator.diagram_pair(
                self.diagrams[index].name().map(str::to_owned),
                context.search.request.kind,
                input,
                (&comparison_options, &representative_options),
            )?;
            let old_internal = ungrouped
                .edges()
                .enumerate()
                .filter_map(|(edge, data)| (!data.is_external()).then_some(edge));
            let old_final = self.diagrams[index]
                .edges()
                .filter_map(|(edge, _, data)| data.external.is_none().then_some(edge));
            let new_final = pair
                .representative()
                .edges()
                .filter_map(|(edge, _, data)| data.external.is_none().then_some(edge))
                .collect::<Vec<_>>();
            let new_ids = new_internal
                .into_iter()
                .zip(new_final)
                .collect::<BTreeMap<_, _>>();
            let map = old_internal
                .zip(old_final)
                .map(|(edge, final_edge)| {
                    (final_edge, new_ids[&representative_frame.edges[edge].0])
                })
                .collect::<BTreeMap<_, _>>();
            let map_edge = |edge: &EdgeId| {
                map.get(edge).copied().ok_or_else(|| {
                    GenerationError::InvalidGroups(format!(
                        "cut or loop edge {} is not internal",
                        edge.0
                    ))
                })
            };
            let selected = self.diagrams[index]
                .cuts()
                .iter()
                .map(|cut| {
                    cut.cut
                        .iter()
                        .map(|half_edge| map_edge(&half_edge.edge))
                        .collect::<Result<BTreeSet<_>, _>>()
                })
                .collect::<Result<BTreeSet<_>, _>>()?;
            let cuts = pair
                .representative()
                .cuts()
                .iter()
                .filter(|cut| {
                    selected.contains(&cut.cut.iter().map(|h| h.edge).collect::<BTreeSet<_>>())
                })
                .cloned()
                .collect::<Vec<_>>();
            let found = cuts
                .iter()
                .map(|cut| cut.cut.iter().map(|h| h.edge).collect::<BTreeSet<_>>())
                .collect::<BTreeSet<_>>();
            if found != selected {
                return Err(GenerationError::InvalidGroups(
                    "canonical frame lost a selected physical cut".into(),
                ));
            }
            let complete_cuts = cuts == pair.representative().cuts();
            if !complete_cuts {
                pair = pair.with_cuts(cuts)?;
            }
            let explicit_basis = if self.explicit_bases.contains(&self.sources[index]) {
                let edges = self.diagrams[index]
                    .loop_momentum_basis()
                    .loop_edges
                    .iter()
                    .map(map_edge)
                    .collect::<Result<Vec<_>, _>>()?;
                let overrides_default =
                    edges != pair.representative().loop_momentum_basis().loop_edges;
                Some(ExplicitBasis {
                    edges,
                    overrides_default,
                })
            } else {
                None
            };
            // Selected cuts are not transported to the image, so sources with
            // restricted cuts are compared in their own frame only. Explicit
            // loop bases are applied to the grouped representative after
            // grouping so they never alter comparison buckets or beam-exchange
            // orbits.
            let beam_image = match image_raw {
                Some(image) if complete_cuts => context
                    .generator
                    .diagram_input_in(
                        &context.search.resolved,
                        image,
                        source.aut(),
                        source.input.multiplicity,
                        &context.search.request,
                        grouping,
                        BeamFrame::Exchanged,
                    )?
                    .map(|input| {
                        let comparison = ungrouped
                            .frame_map(&input.comparison.graph)
                            .options(&self.options)?;
                        let representative = ungrouped
                            .frame_map(&input.representative.graph)
                            .options(&self.options)?;
                        context.generator.diagram_pair(
                            self.diagrams[index].name().map(str::to_owned),
                            context.search.request.kind,
                            input,
                            (&comparison, &representative),
                        )
                    })
                    .transpose()?,
                _ => None,
            };
            Ok(Some(PreparedGroupingEntry {
                pair,
                beam_image,
                explicit_basis,
            }))
        };
        let pairs = run
            .in_pool(|| run.map_ordered(order.iter().collect(), prepare))?
            .into_iter()
            .collect::<Result<Vec<_>, _>>()?;
        if run.cancellation_requested() {
            self.report.completed = false;
            return Ok(self.done(run));
        }
        let classes = order.iter().map(|&i| self.classes[i]).collect::<Vec<_>>();
        let source_indices = order
            .iter()
            .map(|&index| self.sources[index])
            .collect::<Vec<_>>();
        let source_lookup = source_indices
            .iter()
            .copied()
            .enumerate()
            .map(|(local, source)| (source, local))
            .collect::<BTreeMap<_, _>>();
        let prepared_entries = pairs
            .into_iter()
            .collect::<Option<Vec<_>>>()
            .expect("an uncancelled preparation builds every pair");
        let mut pairs = Vec::with_capacity(prepared_entries.len());
        let mut explicit_bases_by_local = Vec::with_capacity(prepared_entries.len());
        for entry in prepared_entries {
            pairs.push((entry.pair, entry.beam_image));
            explicit_bases_by_local.push(entry.explicit_basis);
        }
        let diagram_labels = if self.explicit_bases.is_empty() {
            Vec::new()
        } else {
            self.diagrams
                .iter()
                .enumerate()
                .map(|(i, diagram)| {
                    diagram
                        .name()
                        .map(str::to_owned)
                        .unwrap_or_else(|| format!("#{}", self.sources[i]))
                })
                .collect()
        };
        // Release the replaced inventory before grouping. Provenance belongs to the original
        // singleton members, whose identities can differ from the selected cut geometry.
        drop(mem::take(&mut self.diagrams));
        let mut identities = mem::take(&mut self.groups)
            .into_iter()
            .map(|mut group| {
                group
                    .members
                    .pop()
                    .expect("ungrouped sources have singleton groups")
                    .source_identity
            })
            .collect::<Vec<_>>();
        let grouped = run.in_pool(|| {
            grouping::group_diagrams_with_beam_images(
                pairs,
                &context.generator.model,
                grouping,
                context.search.resolved.identifies_mirror_images(),
                run,
                false,
                DiagramLabels {
                    classes: Some(classes.as_slice()),
                    source_indices: Some(&source_indices),
                },
            )
        })??;
        let (ungrouped_sources, ungrouped_classes) =
            (mem::take(&mut self.sources), mem::take(&mut self.classes));
        self.groups = grouped.groups;
        self.prepared = None;
        self.report.zero_numerator_count += BigUint::from(grouped.zero_numerator_count);
        // Grouping moved each master's physical owner to its output, carrying the merged
        // partitions, routing and factor of its comparison frame. Apply any explicit
        // loop-momentum basis onto the merged group representative afterwards.
        let explicit_bases = GroupingExplicitBases {
            source_lookup: &source_lookup,
            order: &order,
            by_local: &explicit_bases_by_local,
            diagram_labels: &diagram_labels,
        };
        for (output, (representative, group)) in grouped
            .diagrams
            .into_iter()
            .zip(&mut self.groups)
            .enumerate()
        {
            let first = group
                .members
                .first()
                .ok_or_else(|| {
                    GenerationError::InvalidGroups("group has no representative".into())
                })?
                .source_diagram;
            let master_local = source_lookup[&first];
            let original = order[master_local];
            let representative =
                explicit_bases.apply(representative, group, master_local, original)?;
            self.diagrams.push(representative);
            self.sources.push(ungrouped_sources[original]);
            self.classes.push(ungrouped_classes[original]);
            group.master = output;
            for member in &mut group.members {
                let original = order[source_lookup[&member.source_diagram]];
                member.source_identity = identities[original].take();
                member.source_diagram = ungrouped_sources[original];
                member.diagram = output;
            }
        }
        self.report.retained_count = self.len().into();
        let result = self.done(run);
        result.validate_groups()?;
        Ok(result)
    }
}

impl Selection {
    /// Mark the forced cuts that `diagram` carries. Forced cuts are resolved against the whole
    /// set before selection, as names and ids are, so a selection or veto that leaves out
    /// every diagram carrying a forced cut does not make that cut unknown.
    fn match_forced_cuts(&self, diagram: &FeynmanDiagram, matched: &mut [bool]) {
        for cut in diagram.cuts() {
            let edges = cut.cut.iter().map(|h| h.edge).collect::<BTreeSet<_>>();
            for (i, requested) in self.forced_cuts.iter().enumerate() {
                matched[i] |= *requested == edges;
            }
        }
    }

    fn retain_cuts(
        &self,
        diagram: FeynmanDiagram,
        matched: &mut [bool],
    ) -> Result<Option<FeynmanDiagram>, GenerationError> {
        let cuts = diagram
            .cuts()
            .iter()
            .filter(|cut| {
                let edges = cut.cut.iter().map(|h| h.edge).collect::<BTreeSet<_>>();
                let mut keep = false;
                for (i, requested) in self.forced_cuts.iter().enumerate() {
                    if *requested == edges {
                        matched[i] = true;
                        keep = true;
                    }
                }
                keep
            })
            .cloned()
            .collect::<Vec<_>>();
        if cuts.is_empty() {
            Ok(None)
        } else {
            Ok(Some(diagram.with_cuts(cuts)?))
        }
    }
}

struct ExplicitBasis {
    edges: Vec<EdgeId>,
    overrides_default: bool,
}

struct PreparedGroupingEntry {
    pair: DiagramPair,
    beam_image: Option<DiagramPair>,
    explicit_basis: Option<ExplicitBasis>,
}

struct MemberBasisOverride<'a> {
    is_master: bool,
    original_index: usize,
    edges: &'a [EdgeId],
}

struct GroupingExplicitBases<'a> {
    source_lookup: &'a BTreeMap<usize, usize>,
    order: &'a [usize],
    by_local: &'a [Option<ExplicitBasis>],
    diagram_labels: &'a [String],
}

impl GroupingExplicitBases<'_> {
    fn apply(
        &self,
        representative: FeynmanDiagram,
        group: &DiagramGroup,
        master_local: usize,
        master_original: usize,
    ) -> Result<FeynmanDiagram, GenerationError> {
        let overrides = group
            .members
            .iter()
            .enumerate()
            .filter_map(|(pos, member)| {
                let local = self.source_lookup[&member.source_diagram];
                self.by_local[local]
                    .as_ref()
                    .filter(|basis| basis.overrides_default)
                    .map(|basis| MemberBasisOverride {
                        is_master: pos == 0,
                        original_index: self.order[local],
                        edges: basis.edges.as_slice(),
                    })
            })
            .collect::<Vec<_>>();
        match overrides.as_slice() {
            [] => {
                if let Some(basis) = self.by_local[master_local].as_ref()
                    && representative.loop_momentum_basis().loop_edges != basis.edges
                {
                    return Ok(representative.with_loop_momentum_edges(&basis.edges)?);
                }
                Ok(representative)
            }
            [master, rest @ ..]
                if master.is_master && rest.iter().all(|other| other.edges == master.edges) =>
            {
                Ok(representative.with_loop_momentum_edges(master.edges)?)
            }
            [single] => Err(GenerationError::InvalidRequest(format!(
                "explicit loop-momentum basis on '{}' cannot be applied after grouping into master '{}'; specify the loop-momentum basis on '{}' instead",
                self.diagram_labels[single.original_index],
                self.diagram_labels[master_original],
                self.diagram_labels[master_original],
            ))),
            many => {
                let names = many
                    .iter()
                    .map(|member| format!("'{}'", self.diagram_labels[member.original_index]))
                    .collect::<Vec<_>>()
                    .join(", ");
                Err(GenerationError::InvalidRequest(format!(
                    "conflicting explicit loop-momentum bases on grouped diagrams {names} (master '{}')",
                    self.diagram_labels[master_original],
                )))
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::cases::Case;
    use super::super::cp_merge_diagnostic;
    use super::super::{InteractionStars, ResolvedProcess};
    use super::*;
    use crate::Classes;
    use crate::generation::graph::{Endpoint, GeneratedGraph};
    use crate::{Cuts, GenerationControl, GraphGroupingOptions};
    use crate::{Loops, Orders, Process, Restrict, TopologyRules, Veto};
    use feynkit_graph::symbols;
    use feynkit_graph::{DiagramEndpoint, DiagramId, ExternalState};
    use feynkit_kinematics::symbols as kinematics_symbols;
    use linnet::half_edge::generate::batch::HookMask;
    use serde_json::Value;
    use serde_json::json;
    use std::env;
    use std::fs;
    use std::mem;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicUsize, Ordering as AtomicOrdering};
    use symbolica::atom::Atom;
    use symbolica::atom::AtomCore;

    /// Four independently sewn tree/one-loop QED sources (domain 0, 78, 132, 155).
    /// The external photons attach to vertices 0..4 in exact label order. Neither
    /// these arrows nor the B/M actions below use the preparation canonicalizer.
    fn beam_cp_sources(model: &Model) -> [GeneratedGraph; 4] {
        let photon = model.particle_id_by_pdg(22).unwrap();
        let electron = model.particle_id_by_pdg(11).unwrap();
        let rule = model.vertex_rule_id("V_98").unwrap();
        [
            [(0, 2), (1, 0), (2, 4), (3, 1), (4, 5), (5, 3)],
            [(0, 1), (1, 3), (2, 0), (3, 4), (4, 5), (5, 2)],
            [(0, 2), (1, 4), (2, 3), (3, 1), (4, 5), (5, 0)],
            [(0, 4), (1, 3), (2, 0), (3, 2), (4, 5), (5, 1)],
        ]
        .map(|arrows| {
            GeneratedGraph::new(
                [rule; 6],
                [GeneratedEdge {
                    source: Endpoint::Vertex(4),
                    sink: Endpoint::Vertex(5),
                    particle: photon,
                    directed: false,
                }]
                .into_iter()
                .chain(arrows.map(|(source, sink)| GeneratedEdge {
                    source: Endpoint::Vertex(source),
                    sink: Endpoint::Vertex(sink),
                    particle: electron,
                    directed: true,
                }))
                .chain((0..4).map(|index| GeneratedEdge {
                    source: Endpoint::External(ExternalNode {
                        index,
                        state: if index < 2 {
                            ExternalState::Incoming
                        } else {
                            ExternalState::Outgoing
                        },
                        particle: photon,
                    }),
                    sink: Endpoint::Vertex(index),
                    particle: photon,
                    directed: false,
                })),
            )
        })
    }

    #[test]
    fn selected_beam_members_quotient_only_accepted_sources() {
        let model = Arc::new(Model::qed());
        let generator = Generator::new(Arc::clone(&model));
        let graphs = beam_cp_sources(&model);
        let physical = |graph: &GeneratedGraph| {
            // A storage reversal with charge conjugation preserves a directed line.
            // This comparison retains physical arrows, exact external states and rules.
            graph
                .reframed(
                    &(0..graph.n_vertices()).collect::<Vec<_>>(),
                    graph.edges().enumerate().map(|(edge, data)| {
                        let particle = model.particle_by_id(data.particle).unwrap();
                        let reverse = data.directed && particle.is_antiparticle();
                        (
                            edge,
                            reverse,
                            if reverse {
                                particle.antiparticle
                            } else {
                                data.particle
                            },
                        )
                    }),
                    |external| external,
                )
                .to_hedge_graph()
                .canonical_form_by(|&rule| rule, |&particle| particle, |&external| external)
        };
        let run = Run::default().threads(1);
        for classes in [Classes::None, Classes::Auto] {
            let request = Process::new(["a", "a"], ["e+", "e-"])
                .cross_section(Loops::forward(2..=2))
                .with_topology(TopologyRules::default().with_self_loops(false))
                .with_symmetrize(Symmetrize {
                    initial: true,
                    final_state: false,
                    external_fermions: false,
                    left_right: false,
                })
                .with_cuts(
                    Cuts::new()
                        .with_blobs(1..=1)
                        .with_spectators(0..=0)
                        .with_symmetrize_left_right(false),
                );
            let search = generator.search(&request, classes).unwrap();
            let mut members = Vec::new();
            search
                .enumerate(&run, |batch| {
                    for compact in batch {
                        let raw = search.externals.graph(&compact, &search.signatures);
                        if graphs.iter().any(|graph| physical(graph) == physical(&raw)) {
                            members.push(compact);
                        }
                    }
                    Ok(())
                })
                .unwrap();
            members.sort_by(|a, b| a.canonical_form().cmp(b.canonical_form()));
            assert_eq!(members.len(), 4);
            let lo = &members[0];
            let hi = members
                .iter()
                .find(|member| {
                    member.canonical_form() != lo.canonical_form()
                        && search.externals.sewn_pair_key(member)
                            == search.externals.sewn_pair_key(lo)
                })
                .unwrap();
            // Counterfactual admission witnesses both inherited failures without a baseline build.
            assert_eq!(search.externals.sewn_pair_orbit(lo), Some(2));
            assert_eq!(search.externals.sewn_pair_orbit(hi), None);
            for (selected, mirror, expected) in [
                (vec![lo.canonical_form().clone()], false, 1usize),
                (vec![hi.canonical_form().clone()], false, 1),
                (
                    members.iter().map(|m| m.canonical_form().clone()).collect(),
                    false,
                    2,
                ),
                (
                    members
                        .iter()
                        .skip(1)
                        .map(|m| m.canonical_form().clone())
                        .collect(),
                    true,
                    1,
                ),
            ] {
                let selected = Arc::new(selected);
                for hook in 0..3 {
                    let selected = Arc::clone(&selected);
                    let calls = Arc::new(AtomicUsize::new(0));
                    let accepted = Arc::clone(&calls);
                    let selected_count = selected.len();
                    let least = selected.iter().min().unwrap().clone();
                    let mut filtered = request
                        .clone()
                        .with_cuts(request.cuts.clone().with_symmetrize_left_right(mirror));
                    if hook == 1 {
                        filtered = filtered.deferred_hooks(
                            HookMask {
                                select: true,
                                ..Default::default()
                            },
                            move |requests| {
                                ControlFlow::Continue(
                                    requests
                                        .iter()
                                        .map(|request| {
                                            let view = request.diagram().unwrap();
                                            let form = view
                                                .complete_graph()
                                                .unwrap()
                                                .canonical_form_by(|&r| r, |&p| p, |&l| l);
                                            let keep = selected.contains(&form);
                                            if keep {
                                                accepted.fetch_add(1, AtomicOrdering::Relaxed);
                                            }
                                            request.reply(keep)
                                        })
                                        .collect(),
                                )
                            },
                        );
                    } else if hook == 2 {
                        filtered = filtered.prune_dressings(move |view| {
                            if !view.is_complete() {
                                return true;
                            }
                            let form = view.complete_graph().unwrap().canonical_form_by(
                                |&r| r,
                                |&p| p,
                                |&l| l,
                            );
                            let keep = selected.contains(&form);
                            if keep {
                                accepted.fetch_add(1, AtomicOrdering::Relaxed);
                            }
                            keep
                        });
                    } else {
                        filtered = filtered.select(move |view| {
                            let form = view.complete_graph().unwrap().canonical_form_by(
                                |&r| r,
                                |&p| p,
                                |&l| l,
                            );
                            let keep = selected.contains(&form);
                            if keep {
                                accepted.fetch_add(1, AtomicOrdering::Relaxed);
                            }
                            keep
                        });
                    }
                    let run = Run::default().threads(1).classes(classes);
                    let set = filtered.generate(Arc::clone(&model), &run).unwrap();
                    assert_eq!(calls.swap(0, AtomicOrdering::Relaxed), selected_count);
                    let counts = filtered.count(Arc::clone(&model), &run).unwrap();
                    assert_eq!(calls.load(AtomicOrdering::Relaxed), selected_count);
                    assert_eq!(set.len(), expected);
                    assert_eq!(counts.diagrams, BigUint::from(expected));
                    assert_eq!(
                        counts.sum_inv_aut,
                        BigRational::from_integer(expected.into())
                    );
                    assert!(set.diagrams.iter().all(|d| d.aut() == 1
                        && d.input.signs.internal_loop_negative
                        && !d.input.signs.external_ordering_negative
                        && !d.input.signs.antifermion_spin_sum_negative));
                    assert_eq!(
                        counts.physical_weight,
                        BigRational::from_integer(-BigInt::from(selected_count))
                    );
                    assert_eq!(
                        set.diagrams
                            .iter()
                            .map(|d| d.input.multiplicity)
                            .sum::<u64>(),
                        selected_count as u64
                    );
                    assert_eq!(set.diagrams[0].compact.canonical_form(), &least);
                    assert!(counts.complete && set.report.completed);
                }
            }
        }
    }

    #[test]
    fn joint_beam_cp_orbit_preserves_complete_preparation_and_source_coverage() {
        let model = Arc::new(Model::qed());
        let generator = Generator::new(Arc::clone(&model));
        let graphs = beam_cp_sources(&model);
        let physical = |graph: &GeneratedGraph| {
            // A storage reversal with charge conjugation preserves a directed line.
            // This comparison retains physical arrows, exact external states and rules.
            graph
                .reframed(
                    &(0..graph.n_vertices()).collect::<Vec<_>>(),
                    graph.edges().enumerate().map(|(edge, data)| {
                        let particle = model.particle_by_id(data.particle).unwrap();
                        let reverse = data.directed && particle.is_antiparticle();
                        (
                            edge,
                            reverse,
                            if reverse {
                                particle.antiparticle
                            } else {
                                data.particle
                            },
                        )
                    }),
                    |external| external,
                )
                .to_hedge_graph()
                .canonical_form_by(|&rule| rule, |&particle| particle, |&external| external)
        };
        // Explicit independent B=(01)(23), M=CP, BM maps. CP conjugates a
        // charged line; storing it again as an electron reverses its endpoints.
        for (images, vertices, beam, mirror) in [
            ([1, 0, 3, 2], [1, 0, 3, 2, 4, 5], true, false),
            ([2, 3, 0, 1], [2, 3, 0, 1, 5, 4], false, true),
            ([3, 2, 1, 0], [3, 2, 1, 0, 5, 4], true, true),
        ] {
            for (source, &image) in images.iter().enumerate() {
                let transformed = graphs[source].reframed(
                    &vertices,
                    graphs[source]
                        .edges()
                        .enumerate()
                        .map(|(edge, data)| (edge, mirror && data.directed, data.particle)),
                    |mut external| {
                        if beam {
                            external.index ^= 1;
                        }
                        if mirror {
                            external.index = (external.index + 2) % 4;
                            external.state = match external.state {
                                ExternalState::Incoming => ExternalState::Outgoing,
                                ExternalState::Outgoing => ExternalState::Incoming,
                            };
                        }
                        external
                    },
                );
                assert_eq!(physical(&transformed), physical(&graphs[image]));
            }
        }
        let process = Process::new(["a", "a"], ["e+", "e-"]);
        let run = Run::default().threads(1);
        for classes in [Classes::None, Classes::Auto] {
            for (beam, mirror, partition) in [
                (false, false, [0, 1, 2, 3]),
                (true, false, [0, 0, 2, 2]),
                (false, true, [0, 1, 0, 1]),
                (true, true, [0, 0, 0, 0]),
            ] {
                let request = process
                    .clone()
                    .cross_section(Loops::forward(2..=2))
                    .with_topology(TopologyRules::default().with_self_loops(false))
                    .with_symmetrize(Symmetrize {
                        initial: beam,
                        final_state: false,
                        external_fermions: false,
                        left_right: false,
                    })
                    .with_cuts(
                        Cuts::new()
                            .with_blobs(1..=1)
                            .with_spectators(0..=0)
                            .with_symmetrize_left_right(mirror),
                    );
                let search = generator.search(&request, classes).unwrap();
                let mut members = Vec::new();
                search
                    .enumerate(&run, |batch| {
                        for compact in batch {
                            let raw = search.externals.graph(&compact, &search.signatures);
                            if let Some(source) = graphs
                                .iter()
                                .position(|graph| physical(graph) == physical(&raw))
                            {
                                members.push((source, compact));
                            }
                        }
                        Ok(())
                    })
                    .unwrap();
                members.sort_by_key(|(source, _)| *source);
                assert_eq!(
                    members
                        .iter()
                        .map(|(source, _)| *source)
                        .collect::<Vec<_>>(),
                    [0, 1, 2, 3]
                );
                let selected = members
                    .iter()
                    .map(|(_, compact)| compact.canonical_form().clone())
                    .collect::<Vec<_>>();
                let request = request.select(move |view| {
                    selected.contains(&view.complete_graph().unwrap().canonical_form_by(
                        |&rule| rule,
                        |&particle| particle,
                        |&label| label,
                    ))
                });
                let mut inputs = Vec::new();
                let mut events = Vec::new();
                for (source, compact) in members {
                    cp_merge_diagnostic::start();
                    let prepared = search.prepare(&generator, compact).unwrap();
                    events.push(json!({"source": source, "events": cp_merge_diagnostic::finish()}));
                    if let Some(prepared) = prepared {
                        let input = prepared.input;
                        assert_eq!(input.representative.symmetry, 1);
                        assert_eq!(input.representative.cut_partitions.len(), 1);
                        assert_eq!(input.representative.topology_threshold_candidates.len(), 1);
                        assert!(input.signs.internal_loop_negative);
                        assert!(input.signs.include_external_ordering);
                        assert!(!input.signs.external_ordering_negative);
                        assert!(input.signs.include_antifermion_spin_sum);
                        assert!(!input.signs.antifermion_spin_sum_negative);
                        assert_eq!(input.comparison, input.representative);
                        assert!(input.reversed_edges.is_empty());
                        let graph = &input.representative.graph;
                        let canonical = search
                            .resolved
                            .canonicalize_numerator_graph(
                                graph,
                                &model,
                                &generator.cache.stars,
                                &Grouping::None,
                            )
                            .unwrap();
                        assert_eq!(
                            canonical,
                            search
                                .resolved
                                .canonicalize_numerator_graph(
                                    &canonical,
                                    &model,
                                    &generator.cache.stars,
                                    &Grouping::None
                                )
                                .unwrap()
                        );
                        let repeated = generator
                            .diagram_input(
                                &search.resolved,
                                graph.clone(),
                                1,
                                input.multiplicity,
                                &request,
                                &Grouping::None,
                            )
                            .unwrap()
                            .unwrap();
                        assert_eq!(input.representative, repeated.representative);
                        assert_eq!(input.signs, repeated.signs);
                        inputs.push((source, input));
                    }
                }
                assert_eq!(inputs.len(), if beam { 2 } else { 4 });
                assert_eq!(
                    inputs
                        .iter()
                        .map(|(_, input)| input.multiplicity)
                        .sum::<u64>(),
                    4
                );
                // Admission must cover each B pair once, with its complete multiplicity.
                for pair in [[0, 1], [2, 3]] {
                    assert_eq!(
                        inputs
                            .iter()
                            .filter(|(source, _)| pair.contains(source))
                            .count(),
                        if beam { 1 } else { 2 }
                    );
                }
                eprintln!(
                    "joint preparation beam={beam} cp={mirror} classes={classes:?}: {}",
                    json!(events)
                );
                for (a, left) in &inputs {
                    for (b, right) in &inputs {
                        assert_eq!(
                            OrbitKey::of(left) == OrbitKey::of(right),
                            partition[*a] == partition[*b],
                            "complete joint key: beam={beam} cp={mirror} classes={classes:?}, sources {a}/{b}"
                        );
                    }
                }
                let set = request.generate(Arc::clone(&model), &run).unwrap();
                let counts = request.count(Arc::clone(&model), &run).unwrap();
                let expected = if beam && mirror {
                    1
                } else if beam || mirror {
                    2
                } else {
                    4
                };
                assert_eq!(set.len(), expected);
                assert_eq!(counts.diagrams, BigUint::from(expected));
                assert!(set.report.completed && counts.complete);
                assert_eq!(
                    counts.sum_inv_aut,
                    BigRational::from_integer(expected.into())
                );
                assert_eq!(
                    counts.physical_weight,
                    BigRational::from_integer((-4).into())
                );
                assert_eq!(
                    set.diagrams
                        .iter()
                        .map(|diagram| diagram.input.multiplicity)
                        .sum::<u64>(),
                    4
                );
                for diagram in set.iter() {
                    assert!(
                        inputs
                            .iter()
                            .any(|(_, input)| OrbitKey::of(input) == OrbitKey::of(&diagram.input))
                    );
                }
            }
        }
    }

    #[test]
    fn cp_merge_preserves_complete_preparation_and_counts_each_graph_once() {
        let model = Arc::new(Model::qed());
        let photon = model.particle_id_by_pdg(22).unwrap();
        let electron = model.particle_id_by_pdg(11).unwrap();
        let rule = model.vertex_rule_id("V_98").unwrap();
        // Two charged triangles joined by a photon. The four labelled photon legs
        // are the unsewn form of the witnessed aaee forward graph.
        let graph = GeneratedGraph::new(
            [rule; 6],
            [
                (0, 1, photon),
                (3, 0, electron),
                (0, 5, electron),
                (1, 2, electron),
                (4, 1, electron),
                (2, 4, electron),
                (5, 3, electron),
            ]
            .into_iter()
            .map(|(source, sink, particle)| GeneratedEdge {
                source: Endpoint::Vertex(source),
                sink: Endpoint::Vertex(sink),
                particle,
                directed: particle == electron,
            })
            .chain(
                [(0, 5), (1, 3), (2, 2), (3, 4)].map(|(index, vertex)| GeneratedEdge {
                    source: Endpoint::External(ExternalNode {
                        index,
                        state: if index < 2 {
                            ExternalState::Incoming
                        } else {
                            ExternalState::Outgoing
                        },
                        particle: photon,
                    }),
                    sink: Endpoint::Vertex(vertex),
                    particle: photon,
                    directed: false,
                }),
            ),
        );
        // Explicit CP, independent of the canonicalizer: exchange all sewn legs,
        // conjugate charged fields, and apply the certified vertex permutation.
        let cp = |graph: &GeneratedGraph| {
            let endpoint = |endpoint| match endpoint {
                Endpoint::Vertex(vertex) => Endpoint::Vertex([1, 0, 5, 4, 3, 2][vertex]),
                Endpoint::External(external) => Endpoint::External(ExternalNode {
                    index: (external.index + 2) % 4,
                    state: if external.index < 2 {
                        ExternalState::Outgoing
                    } else {
                        ExternalState::Incoming
                    },
                    ..external
                }),
            };
            GeneratedGraph::new(
                graph.vertices(),
                graph.edges().map(|edge| GeneratedEdge {
                    source: endpoint(edge.source),
                    sink: endpoint(edge.sink),
                    particle: if edge.directed {
                        model.particle_by_id(edge.particle).unwrap().antiparticle
                    } else {
                        edge.particle
                    },
                    ..edge
                }),
            )
        };
        let mirror = cp(&graph);
        assert_eq!(cp(&mirror), graph);
        let process = Process::new(["a", "a"], ["e+", "e-"]);
        let generator = Generator::new(Arc::clone(&model));
        let request = |enabled| {
            process
                .clone()
                .cross_section(Loops::forward(2..=2))
                .with_topology(TopologyRules::new().with_self_loops(false))
                .with_cuts(
                    Cuts::new()
                        .with_blobs(1..=1)
                        .with_spectators(0..=0)
                        .with_symmetrize_left_right(enabled),
                )
        };
        let off = request(false);
        let resolved =
            ResolvedProcess::new(&model, &process, GenerationType::CrossSection, &off).unwrap();
        let mut inventory = resolved.cut_partitions(&graph, &model, &off).unwrap();
        let mut other = resolved.cut_partitions(&mirror, &model, &off).unwrap();
        assert_eq!(inventory.physical.len(), 2);
        assert_eq!(inventory.topology_threshold_candidates.len(), 2);
        // CP interchanges the complete sides, including orders and loop counts.
        // The selected cut end becomes its complement; storage itself is unchanged.
        let complement = |endpoint| match endpoint {
            DiagramEndpoint::Source => DiagramEndpoint::Target,
            DiagramEndpoint::Target => DiagramEndpoint::Source,
        };
        for cut in &mut inventory.physical {
            mem::swap(&mut cut.left, &mut cut.right);
            for hedge in &mut cut.cut {
                hedge.endpoint = complement(hedge.endpoint);
            }
            cut.cut.sort();
        }
        for threshold in &mut inventory.topology_threshold_candidates {
            mem::swap(&mut threshold.left, &mut threshold.right);
            for hedge in &mut threshold.cut {
                hedge.endpoint = complement(hedge.endpoint);
            }
            threshold.cut.sort();
        }
        inventory.physical.sort();
        inventory.topology_threshold_candidates.sort();
        other.physical.sort();
        other.topology_threshold_candidates.sort();
        assert_eq!(inventory.physical, other.physical);
        assert_eq!(
            inventory.topology_threshold_candidates,
            other.topology_threshold_candidates
        );

        for classes in [Classes::None, Classes::Auto] {
            for enabled in [false, true] {
                let request = request(enabled);
                let resolved =
                    ResolvedProcess::new(&model, &process, GenerationType::CrossSection, &request)
                        .unwrap();
                let prepared = [&graph, &mirror].map(|graph| {
                    let canonical = resolved
                        .canonicalize_numerator_graph(
                            graph,
                            &model,
                            &InteractionStars::new(&model),
                            &Grouping::None,
                        )
                        .unwrap();
                    assert_eq!(
                        canonical,
                        resolved
                            .canonicalize_numerator_graph(
                                &canonical,
                                &model,
                                &InteractionStars::new(&model),
                                &Grouping::None
                            )
                            .unwrap()
                    );
                    let input = generator
                        .diagram_input(&resolved, graph.clone(), 1, 1, &request, &Grouping::None)
                        .unwrap()
                        .unwrap();
                    assert_eq!(input.representative.cut_partitions.len(), 2);
                    assert_eq!(input.representative.topology_threshold_candidates.len(), 2);
                    assert_eq!(input.representative.symmetry, 1);
                    assert_eq!(
                        input.signs,
                        FermionSigns {
                            internal_loop_negative: false,
                            include_external_ordering: true,
                            external_ordering_negative: false,
                            include_antifermion_spin_sum: true,
                            antifermion_spin_sum_negative: false,
                        }
                    );
                    let repeated = generator
                        .diagram_input(
                            &resolved,
                            input.representative.graph.clone(),
                            1,
                            1,
                            &request,
                            &Grouping::None,
                        )
                        .unwrap()
                        .unwrap();
                    assert_eq!(input.representative, repeated.representative);
                    assert_eq!(input.signs, repeated.signs);
                    assert!(input.reversed_edges.is_empty());
                    assert_eq!(input.comparison, input.representative);
                    input
                });
                assert_eq!(
                    OrbitKey::of(&prepared[0]) == OrbitKey::of(&prepared[1]),
                    enabled,
                    "CP={enabled}, classes={classes:?}: compare every ordered OrbitKey field"
                );
                if enabled {
                    assert_eq!(prepared[0].representative, prepared[1].representative);
                }
                let set = request
                    .generate(
                        Arc::clone(&model),
                        &Run::default().threads(1).classes(classes),
                    )
                    .unwrap();
                let witnesses = set
                    .diagrams
                    .iter()
                    .filter(|diagram| {
                        prepared
                            .iter()
                            .any(|input| OrbitKey::of(&diagram.input) == OrbitKey::of(input))
                    })
                    .collect::<Vec<_>>();
                assert_eq!(witnesses.len(), if enabled { 1 } else { 2 });
                assert_eq!(
                    witnesses
                        .iter()
                        .map(|diagram| diagram.input.multiplicity)
                        .sum::<u64>(),
                    2,
                    "two physical cuts must not multiply the number of source graphs"
                );
            }
        }
    }

    #[test]
    fn cp_rule_colors_are_repaired_before_frame_selection() {
        let model = Arc::new(Model::standard_model());
        let rules = ["V_82", "V_117", "V_133", "V_133", "V_71"]
            .map(|name| model.vertex_rule_id(name).unwrap());
        // Two flavour-changing quark pentagons. The two labelled charm-photon
        // attachments in each pentagon distinguish its two physical orientations.
        // Goldstones join the conjugate weak vertices; the remaining photons join
        // the down-quark vertices. All stars are actual Standard Model rules.
        let graph = GeneratedGraph::new(
            rules.into_iter().chain(rules),
            [
                (0, 2, 4),
                (2, 3, 4),
                (3, 1, 4),
                (1, 4, 1),
                (4, 0, 1),
                (5, 7, 4),
                (7, 8, 4),
                (8, 6, 4),
                (6, 9, 1),
                (9, 5, 1),
                (6, 0, 251),
                (1, 5, 251),
                (4, 9, 22),
            ]
            .map(|(source, sink, pdg)| GeneratedEdge {
                source: Endpoint::Vertex(source),
                sink: Endpoint::Vertex(sink),
                particle: model.particle_id_by_pdg(pdg).unwrap(),
                directed: pdg != 22,
            })
            .into_iter()
            .chain(
                [(0, 2), (1, 3), (2, 7), (3, 8)].map(|(index, vertex)| GeneratedEdge {
                    source: Endpoint::External(ExternalNode {
                        index,
                        state: if index < 2 {
                            ExternalState::Incoming
                        } else {
                            ExternalState::Outgoing
                        },
                        particle: model.particle_id_by_pdg(22).unwrap(),
                    }),
                    sink: Endpoint::Vertex(vertex),
                    particle: model.particle_id_by_pdg(22).unwrap(),
                    directed: false,
                }),
            ),
        );
        // An explicit full CP map: exchange pentagons and sewn partners,
        // conjugate every charged field AND its interaction rule.
        let cp = |graph: &GeneratedGraph| {
            let mut cp_rules = vec![rules[0]; 10];
            for (vertex, rule) in graph.vertices().enumerate() {
                cp_rules[(vertex + 5) % 10] = if rule == rules[0] {
                    rules[1]
                } else if rule == rules[1] {
                    rules[0]
                } else {
                    rule
                };
            }
            let endpoint = |endpoint| match endpoint {
                Endpoint::Vertex(vertex) => Endpoint::Vertex((vertex + 5) % 10),
                Endpoint::External(external) => Endpoint::External(ExternalNode {
                    index: (external.index + 2) % 4,
                    state: if external.index < 2 {
                        ExternalState::Outgoing
                    } else {
                        ExternalState::Incoming
                    },
                    ..external
                }),
            };
            GeneratedGraph::new(
                cp_rules,
                graph.edges().map(|edge| GeneratedEdge {
                    source: endpoint(edge.source),
                    sink: endpoint(edge.sink),
                    particle: model.particle_by_id(edge.particle).unwrap().antiparticle,
                    ..edge
                }),
            )
        };
        let mirror = cp(&graph);
        assert_eq!(cp(&mirror), graph);
        let generator = Generator::new(Arc::clone(&model));
        for graph in [&graph, &mirror] {
            assert_eq!(
                *graph,
                generator
                    .repair_cp_interaction_rules(graph.clone())
                    .unwrap()
            );
            for (vertex, rule) in graph.vertices().enumerate() {
                generator
                    .interaction_half_edges(graph, vertex, model.vertex_rule_by_id(rule).unwrap())
                    .unwrap();
            }
        }
        let process = Process::new(["a", "a"], ["c", "c~"]);
        let request = process.clone().cross_section(Loops::forward(0..=6));
        let resolved =
            ResolvedProcess::new(&model, &process, GenerationType::CrossSection, &request).unwrap();
        let mut inventory = resolved.cut_partitions(&graph, &model, &request).unwrap();
        let mut other = resolved.cut_partitions(&mirror, &model, &request).unwrap();
        let complement = |endpoint| match endpoint {
            DiagramEndpoint::Source => DiagramEndpoint::Target,
            DiagramEndpoint::Target => DiagramEndpoint::Source,
        };
        for cut in &mut inventory.physical {
            mem::swap(&mut cut.left, &mut cut.right);
            for hedge in &mut cut.cut {
                hedge.endpoint = complement(hedge.endpoint);
            }
            cut.cut.sort();
        }
        for threshold in &mut inventory.topology_threshold_candidates {
            mem::swap(&mut threshold.left, &mut threshold.right);
            for hedge in &mut threshold.cut {
                hedge.endpoint = complement(hedge.endpoint);
            }
            threshold.cut.sort();
        }
        inventory.physical.sort();
        inventory.topology_threshold_candidates.sort();
        other.physical.sort();
        other.topology_threshold_candidates.sort();
        assert_eq!(inventory.physical, other.physical);
        assert_eq!(
            inventory.topology_threshold_candidates,
            other.topology_threshold_candidates
        );
        for enabled in [false, true] {
            if enabled {
                cp_merge_diagnostic::start();
            }
            let request = process
                .clone()
                .cross_section(Loops::forward(0..=6))
                .with_cuts(Cuts::new().with_symmetrize_left_right(enabled));
            let resolved =
                ResolvedProcess::new(&model, &process, GenerationType::CrossSection, &request)
                    .unwrap();
            let prepared = [&graph, &mirror].map(|graph| {
                let canonical = resolved
                    .canonicalize_numerator_graph(
                        graph,
                        &model,
                        &InteractionStars::new(&model),
                        &Grouping::None,
                    )
                    .unwrap();
                assert_eq!(
                    canonical,
                    generator
                        .repair_cp_interaction_rules(canonical.clone())
                        .unwrap(),
                    "CP frame selection must expose actual repaired rule colors"
                );
                assert_eq!(
                    canonical,
                    resolved
                        .canonicalize_numerator_graph(
                            &canonical,
                            &model,
                            &InteractionStars::new(&model),
                            &Grouping::None
                        )
                        .unwrap()
                );
                let input = generator
                    .diagram_input(&resolved, graph.clone(), 1, 1, &request, &Grouping::None)
                    .unwrap()
                    .unwrap();
                assert!(!input.representative.cut_partitions.is_empty());
                assert!(
                    !input
                        .representative
                        .topology_threshold_candidates
                        .is_empty()
                );
                assert_eq!(
                    input.representative.graph,
                    generator
                        .repair_cp_interaction_rules(input.representative.graph.clone())
                        .unwrap()
                );
                let repeated = generator
                    .diagram_input(
                        &resolved,
                        input.representative.graph.clone(),
                        1,
                        1,
                        &request,
                        &Grouping::None,
                    )
                    .unwrap()
                    .unwrap();
                assert_eq!(input.representative, repeated.representative);
                assert_eq!(input.signs, repeated.signs);
                input
            });
            assert_eq!(
                OrbitKey::of(&prepared[0]) == OrbitKey::of(&prepared[1]),
                enabled
            );
            if enabled {
                let events = cp_merge_diagnostic::finish();
                let choices = events
                    .iter()
                    .filter(|event| event["stage"] == "frame_choice" && event["remapping"] == true)
                    .collect::<Vec<_>>();
                assert!(!choices.is_empty());
                assert!(choices.iter().all(|event| event["tie"] == true));
            }
        }
    }

    /// Classes of a symmetrized `2 -> X` cross section whose numerators agree only after the
    /// beam exchange form one group, like the beam orbits merged during preparation, with and
    /// without the left/right mirror identification.
    #[test]
    fn beam_exchanged_classes_group_in_symmetrized_cross_sections() {
        let model = Arc::new(Model::standard_model());
        let run = Run::default().threads(1);
        // Twenty nonzero beam orbits: four pairs share numerators in a common frame and two
        // further pairs only after one member's beams are exchanged. With the mirror, fourteen
        // nonzero orbits leave ten classes, one of them joined only through the exchange.
        for (left_right, groups, members) in [(false, 14, 20), (true, 10, 14)] {
            let request = Request::parse(
                &model,
                GenerationType::CrossSection,
                "a a > t t~ | a t g b ghG QED^2==4 [{{2}} QCD=1]",
                None,
            )
            .unwrap();
            let cuts = request
                .cuts()
                .clone()
                .with_blobs(1..=1)
                .with_spectators(0..=0)
                .with_symmetrize_left_right(left_right);
            let grouped = request
                .with_topology(TopologyRules {
                    self_energies: Veto::all(),
                    tadpoles: Veto::all(),
                    snails: Veto::massless(),
                    ..TopologyRules::default()
                })
                .with_cuts(cuts)
                .with_symmetrize(Symmetrize::INITIAL)
                .generate(Arc::clone(&model), &run)
                .unwrap()
                .build(
                    &NumeratorOptions::default().with_naming(Naming::prefix("GL")),
                    &run,
                )
                .unwrap()
                .group(&Grouping::UpToScalar(GraphGroupingOptions::default()), &run)
                .unwrap();
            assert_eq!(grouped.diagrams().len(), groups, "left/right {left_right}");
            assert_eq!(
                grouped
                    .groups()
                    .iter()
                    .map(|group| group.members.len())
                    .sum::<usize>(),
                members
            );
            assert_eq!(
                Atom::sum(grouped.diagrams().iter().map(|diagram| {
                    feynkit_graph::expressions::evaluate_overall_factor(
                        diagram.overall_factor().as_view(),
                    )
                })),
                Atom::num(-40)
            );
        }
    }

    /// Every physical sewn graph and its global CP image must share one orbit key.
    #[test]
    fn mirror_images_of_qed_pair_production_share_orbit_keys() {
        let model = Arc::new(Model::qed());
        let process = Process::new(["e-", "e+"], ["mu-", "mu+"]);
        let request = |left_right| {
            process
                .clone()
                .cross_section(Loops::forward(2..=2))
                .with_topology(TopologyRules::new().with_self_loops(false))
                .with_cuts(
                    Cuts::new()
                        .with_blobs(1..=1)
                        .with_spectators(0..=0)
                        .with_symmetrize_left_right(left_right),
                )
        };
        let run = Run::default().threads(1);
        let exact = request(false).generate(Arc::clone(&model), &run).unwrap();
        let mirrored = request(true);
        let resolved =
            ResolvedProcess::new(&model, &process, GenerationType::CrossSection, &mirrored)
                .unwrap();
        let stars = InteractionStars::new(&model);
        let generator = Generator::new(Arc::clone(&model));
        let context = &exact.context;
        let mut failures = Vec::new();
        for (index, diagram) in exact.diagrams.iter().enumerate() {
            let raw = context
                .search
                .externals
                .graph(&diagram.compact, &context.search.signatures);
            let externals: BTreeMap<usize, ExternalNode> = raw
                .externals()
                .map(|(_, external, _)| (external.index, external))
                .collect();
            let n = externals.len() / 2;
            let partner = |external: ExternalNode| {
                externals[&if external.index < n {
                    external.index + n
                } else {
                    external.index - n
                }]
            };
            let positions = (0..raw.n_vertices()).collect::<Vec<_>>();
            let image = stars
                .repair_graph(
                    raw.reframed(
                        &positions,
                        raw.edges().enumerate().map(|(edge_id, edge)| {
                            let particle = if edge.directed {
                                stars.cp_particle(edge.particle).unwrap()
                            } else {
                                edge.particle
                            };
                            (edge_id, false, particle)
                        }),
                        partner,
                    ),
                    &model,
                )
                .unwrap();
            let aut = diagram.compact.symmetry_factor().unwrap();
            let input = |graph: GeneratedGraph| {
                generator
                    .diagram_input(&resolved, graph, aut, 1, &mirrored, &Grouping::None)
                    .unwrap()
                    .unwrap()
            };
            let (left, right) = (input(raw.clone()), input(image.clone()));
            if OrbitKey::of(&left) != OrbitKey::of(&right) {
                let canonical = |graph: &GeneratedGraph| {
                    resolved
                        .canonicalize_numerator_graph(graph, &model, &stars, &Grouping::None)
                        .unwrap()
                };
                failures.push(json!({
                    "index": index,
                    "raw": cp_merge_diagnostic::graph(&raw),
                    "image": cp_merge_diagnostic::graph(&image),
                    "canonical_raw": cp_merge_diagnostic::graph(&canonical(&raw)),
                    "canonical_image": cp_merge_diagnostic::graph(&canonical(&image)),
                    "same_canonical": canonical(&raw) == canonical(&image),
                    "same_representative": left.representative.graph == right.representative.graph,
                    "same_cuts": left.representative.cut_partitions == right.representative.cut_partitions,
                    "same_signs": left.signs == right.signs,
                }));
            }
        }
        assert!(
            failures.is_empty(),
            "{} of {} graphs differ from their mirror image: {}",
            failures.len(),
            exact.diagrams.len(),
            serde_json::to_string_pretty(&failures).unwrap()
        );
    }

    #[test]
    #[ignore = "one focused scalar observation; requires a new FEYNKIT_ORACLE_DUMP directory"]
    fn scalar_preparation_and_group_components() {
        let directory = PathBuf::from(env::var("FEYNKIT_ORACLE_DUMP").unwrap());
        assert!(!directory.exists(), "diagnostic output must be new");
        let case = Case::named("xs_qcdqed_addx_canonical_scalar_lr_L3");
        let model = Arc::new(case.model());
        let request = case.request(&model);
        let run = Run::default().threads(1).classes(Classes::None);
        cp_merge_diagnostic::start();
        let prepared = request.generate(Arc::clone(&model), &run).unwrap();
        let prepared_sources = prepared.diagrams.iter().enumerate().map(|(index, diagram)| {
            let context = &prepared.context;
            let raw = context.search.externals.graph(&diagram.compact, &context.search.signatures);
            json!({"index": index, "raw": cp_merge_diagnostic::graph(&raw), "input": cp_merge_diagnostic::input(&diagram.input)})
        }).collect::<Vec<_>>();
        let options = case.numerators().with_naming(Naming::prefix("D"));
        let built = prepared.build(&options, &run).unwrap();
        // Operator observations occur at each actual owner before zero admission;
        // the final grouping records carry indices, factors and ratios only.
        let sources = built.sources.clone();
        let grouped = built.group(&case.grouping(), &run).unwrap();
        let groups = grouped.groups().iter().map(|group| json!({
            "master": group.master,
            "members": group.members.iter().map(|member| json!({
                "source": member.source_diagram, "ratio": member.ratio.to_canonical_string(),
                "factor": member.overall_factor.to_canonical_string(),
            })).collect::<Vec<_>>(),
            "factor": grouped.diagrams()[group.master].overall_factor().to_canonical_string(),
        })).collect::<Vec<_>>();
        let events = cp_merge_diagnostic::finish();
        fs::create_dir_all(&directory).unwrap();
        fs::write(
            directory.join("diagnostic.json"),
            serde_json::to_vec(&json!({
                "case": case.name, "classes": "None", "pool": 1,
                "events": events, "prepared_sources": prepared_sources,
                "sources": sources, "groups": groups,
            }))
            .unwrap(),
        )
        .unwrap();
    }

    fn model() -> Arc<Model> {
        Arc::new(
            Model::from_json(include_str!(
                "../../../feynkit-model/tests/fixtures/scalars_2p_3p.json"
            ))
            .unwrap(),
        )
    }
    fn request() -> Request {
        Process::new(["scalar_0", "scalar_0"], ["scalar_0", "scalar_0"])
            .amplitude(Loops::total(0..=0))
            .with_restrict(Restrict::new().only_vertices(["V_3_SCALAR_000"]))
            .with_topology(TopologyRules::default().with_self_loops(false))
    }

    #[test]
    fn compact_generation_and_count_share_physical_preparation_without_numerators() {
        let model = model();
        let run = Run::default().threads(1);
        let request = request();
        let counts = request.count(model.clone(), &run).unwrap();
        let set = request.generate(model, &run).unwrap();
        assert!(counts.complete && set.report().completed);
        assert_eq!(counts.diagrams, BigUint::from(set.len()));
        assert_eq!(counts.dressings, set.report().interaction_assignment_count);
        assert_eq!(counts.skeletons, set.report().topology_count);
        assert_eq!(set.len(), 3);
        assert_eq!(counts.sum_inv_aut, BigRational::from_integer(3.into()));
        assert_eq!(counts.physical_weight, counts.sum_inv_aut);
        let cache = &set.context.generator.cache;
        let numerators = &set.context.generator.numerators;
        assert!(numerators.interactions.is_empty());
        assert!(numerators.propagators.is_empty());
        assert!(numerators.interaction_templates.read().unwrap().is_empty());
        assert!(numerators.propagator_templates.read().unwrap().is_empty());
        assert!(cache.projectors.is_empty());
        let cloned = set.clone();
        assert!(Arc::ptr_eq(
            &set.diagrams[0].input,
            &cloned.diagrams[0].input
        ));
        for diagram in set.iter() {
            assert!(
                set.skeletons()
                    .iter()
                    .any(|s| s.storage_id() == diagram.skeleton().storage_id())
            );
        }
        let built = set.build(&NumeratorOptions::default(), &run).unwrap();
        assert_eq!(built.len(), set.len());
        assert!(built.iter().all(|d| d.name().is_none()));
        built.validate_groups().unwrap();
    }

    #[test]
    fn amputated_topology_preset_vetoes_only_insertions() {
        let unrestricted = TopologyRules::default();
        assert!(
            !unrestricted.self_energies.enabled()
                && !unrestricted.tadpoles.enabled()
                && !unrestricted.snails.enabled()
        );
        assert_eq!(
            TopologyRules::amputated(),
            unrestricted
                .with_self_energies(Veto::all())
                .with_tadpoles(Veto::all())
                .with_snails(Veto::all())
        );
        // Explicit overrides replace the preset's vetoes field by field.
        let relaxed = TopologyRules::amputated().with_snails(Veto::default());
        assert!(!relaxed.snails.enabled() && relaxed.tadpoles == Veto::all());

        // The unrestricted default keeps one-loop gg -> Hg diagrams with self-energy, tadpole
        // or snail insertions on external legs; the preset removes them.
        let model = Arc::new(Model::standard_model());
        let run = Run::default().threads(1);
        let request = |topology| {
            Process::new(["g", "g"], ["H", "g"])
                .amplitude(Loops::total(1..=1))
                .with_orders(Orders::new().exact("QCD", 3))
                .with_topology(topology)
        };
        let all = request(TopologyRules::default())
            .generate(Arc::clone(&model), &run)
            .unwrap();
        let amputated = request(TopologyRules::amputated())
            .generate(model, &run)
            .unwrap();
        assert!(all.report().completed && amputated.report().completed);
        assert!(!amputated.is_empty() && amputated.len() < all.len());
    }

    #[test]
    fn qgraf_options_reproduce_qgraf_counts() {
        // Diagram counts from QGRAF 3.6.10 (model, incoming, outgoing, loops, options, count).
        // QGRAF keeps zero-momentum tadpole stems, so the comparison enables zero_flow_edges.
        // One-point functions check only 'onshell' and 'onepi': their snail and tadpole
        // classification differs from QGRAF's (see TopologyRules::from_qgraf).
        type QgrafCount = (
            &'static str,
            usize,
            usize,
            usize,
            &'static [&'static str],
            u32,
        );
        let run = Run::default().threads(1);
        let cases: &[QgrafCount] = &[
            ("phi4", 1, 3, 1, &[], 7),
            ("phi4", 1, 3, 1, &["onshell"], 3),
            ("phi4", 1, 3, 2, &[], 42),
            ("phi4", 1, 3, 2, &["onshell"], 12),
            ("phi4", 1, 3, 2, &["onshell", "notadpole"], 12),
            ("phi4", 1, 3, 2, &["onshell", "nosnail"], 9),
            ("phi4", 1, 3, 2, &["notadpole"], 42),
            ("phi4", 1, 3, 2, &["nosnail"], 13),
            ("phi4", 1, 1, 1, &[], 1),
            ("phi4", 1, 1, 1, &["notadpole"], 1),
            ("phi4", 1, 1, 1, &["nosnail"], 0),
            ("phi4", 1, 1, 1, &["onshell"], 1),
            ("phi4", 1, 1, 2, &[], 3),
            ("phi4", 1, 1, 2, &["onshell"], 2),
            ("phi4", 1, 1, 3, &[], 10),
            ("phi4", 1, 1, 3, &["onshell"], 5),
            ("phi4", 1, 1, 3, &["nosnail"], 1),
            ("phi4", 1, 1, 3, &["notadpole"], 10),
            ("phi4", 2, 2, 1, &[], 7),
            ("phi4", 2, 2, 1, &["onshell"], 3),
            ("phi4", 2, 2, 2, &[], 42),
            ("phi4", 2, 2, 2, &["onshell"], 12),
            ("phi4", 2, 2, 2, &["nosnail"], 13),
            ("phi4", 2, 2, 2, &["onshell", "nosnail"], 9),
            ("phi4", 2, 2, 2, &["onepi"], 12),
            ("phi4", 2, 2, 2, &["notadpole"], 42),
            ("phi3", 1, 1, 1, &[], 2),
            ("phi3", 1, 1, 1, &["nosnail"], 1),
            ("phi3", 1, 1, 1, &["notadpole"], 1),
            ("phi3", 1, 1, 1, &["onshell"], 2),
            ("phi3", 1, 1, 2, &[], 10),
            ("phi3", 1, 1, 2, &["onshell"], 6),
            ("phi3", 1, 1, 2, &["notadpole"], 3),
            ("phi3", 1, 1, 2, &["nosnail"], 3),
            ("phi3", 1, 1, 2, &["onepi"], 2),
            ("phi3", 1, 1, 2, &["onshell", "nosnail"], 2),
            ("phi3", 1, 1, 3, &[], 66),
            ("phi3", 1, 1, 3, &["onshell"], 34),
            ("phi3", 1, 1, 3, &["nosnail"], 15),
            ("phi3", 1, 1, 3, &["notadpole"], 15),
            ("phi3", 1, 1, 3, &["onshell", "nosnail"], 10),
            ("phi3", 1, 2, 1, &[], 7),
            ("phi3", 1, 2, 1, &["onshell"], 1),
            ("phi3", 1, 2, 1, &["notadpole"], 4),
            ("phi3", 1, 2, 1, &["onshell", "notadpole"], 1),
            ("phi3", 1, 2, 2, &[], 58),
            ("phi3", 1, 2, 2, &["onshell"], 10),
            ("phi3", 1, 2, 2, &["nosnail"], 22),
            ("phi3", 1, 2, 2, &["notadpole"], 22),
            ("phi3", 1, 2, 2, &["onshell", "nosnail"], 7),
            ("phi3", 1, 3, 2, &[], 465),
            ("phi3", 1, 3, 2, &["onshell"], 153),
            ("phi3", 1, 0, 1, &[], 1),
            ("phi3", 1, 0, 1, &["onshell"], 1),
            ("phi3", 1, 0, 2, &[], 3),
            ("phi3", 1, 0, 2, &["onshell"], 1),
            ("phi3", 1, 0, 2, &["onepi"], 1),
            ("phi3", 1, 0, 3, &[], 12),
            ("phi3", 1, 0, 3, &["onshell"], 3),
            ("phi3", 1, 0, 3, &["onepi"], 3),
            ("phi34", 1, 2, 1, &[], 14),
            ("phi34", 1, 2, 1, &["onshell"], 5),
            ("phi34", 1, 2, 1, &["nosnail"], 7),
            ("phi34", 1, 2, 1, &["notadpole"], 10),
            ("phi34", 1, 2, 1, &["onshell", "nosnail"], 4),
            ("phi34", 1, 2, 2, &[], 217),
            ("phi34", 1, 2, 2, &["onshell"], 58),
            ("phi34", 1, 2, 2, &["nosnail"], 70),
            ("phi34", 1, 2, 2, &["notadpole"], 115),
            ("phi34", 1, 2, 2, &["onshell", "nosnail"], 34),
            ("phi34", 1, 1, 2, &[], 29),
            ("phi34", 1, 1, 2, &["onshell"], 20),
            ("phi34", 1, 1, 2, &["nosnail"], 7),
            ("phi34", 1, 1, 2, &["notadpole"], 13),
            ("phi34", 1, 1, 2, &["onshell", "nosnail"], 6),
            ("phi34", 1, 1, 3, &[], 351),
            ("phi34", 1, 1, 3, &["onshell"], 204),
        ];
        for &(name, incoming, outgoing, loops, options, expected) in cases {
            let model = Arc::new(match name {
                "phi3" => Model::phi3(),
                "phi4" => Model::phi4(),
                _ => Model::phi_3_4(),
            });
            let topology = TopologyRules::default()
                .with_zero_flow_edges(true)
                .with_qgraf(options.iter().copied())
                .unwrap();
            let counts = Process::new(vec!["phi"; incoming], vec!["phi"; outgoing])
                .amplitude(Loops::total(loops..=loops))
                .with_topology(topology)
                .count(model, &run)
                .unwrap();
            assert_eq!(
                counts.diagrams,
                BigUint::from(expected),
                "{name} {incoming}->{outgoing} at {loops} loops with {options:?}"
            );
        }
    }

    #[test]
    fn request_build_composes_discovery_and_numerators() {
        let model = model();
        let options = NumeratorOptions::default().with_naming(Naming::prefix("D"));
        let stages = Arc::new(Mutex::new(Vec::new()));
        let captured = Arc::clone(&stages);
        let run = Run::default().threads(1).progress(move |p| {
            captured.lock().unwrap().push(p.stage);
            GenerationControl::Continue
        });
        let built = request().build(Arc::clone(&model), &options, &run).unwrap();
        // Discovery's Done is intermediate; only numerator construction terminates.
        let stages = stages.lock().unwrap().clone();
        assert_eq!(stages.iter().filter(|&&s| s == Stage::Done).count(), 1);
        assert_eq!(stages.last(), Some(&Stage::Done));
        assert!(stages.contains(&Stage::Dressing) && stages.contains(&Stage::Numerators));

        let staged = request()
            .generate(Arc::clone(&model), &Run::default().threads(1))
            .unwrap()
            .build(&options, &Run::default().threads(1))
            .unwrap();
        assert!(built.report().completed && built.len() == 3);
        let summary = |set: &BuiltDiagramSet| {
            set.iter()
                .map(|d| {
                    (
                        d.name().map(str::to_owned),
                        d.id().unwrap(),
                        d.to_dot().unwrap(),
                    )
                })
                .collect::<Vec<_>>()
        };
        assert_eq!(summary(&built), summary(&staged));
        assert!(built.iter().all(|d| d.name().unwrap().starts_with('D')));
        built.into_amplitude(Default::default()).unwrap();

        // Discovery hooks run inside the composed operation.
        let visited = Arc::new(AtomicUsize::new(0));
        let seen = Arc::clone(&visited);
        let none = request()
            .select(move |_| {
                seen.fetch_add(1, AtomicOrdering::Relaxed);
                false
            })
            .build(Arc::clone(&model), &options, &Run::default().threads(1))
            .unwrap();
        assert!(none.is_empty() && none.report().completed);
        assert!(visited.load(AtomicOrdering::Relaxed) > 0);

        // Cancellation before discovery leaves an empty incomplete result that cannot become an
        // amplitude.
        let run = Run::default().threads(1);
        run.cancellation().cancel();
        let cancelled = request().build(Arc::clone(&model), &options, &run).unwrap();
        assert!(cancelled.is_empty() && !cancelled.report().completed);
        assert!(matches!(
            cancelled.into_amplitude(Default::default()),
            Err(GenerationError::IncompleteAmplitude)
        ));

        // Cancellation during numerator construction retains already-built diagrams, still emits
        // one terminal Done on Ok, and is rejected by into_amplitude.
        let partial_stages = Arc::new(Mutex::new(Vec::new()));
        let captured = Arc::clone(&partial_stages);
        let run = Run::default().threads(1).progress(move |p| {
            captured.lock().unwrap().push(p.stage);
            if p.stage == Stage::Numerators && p.completed >= BigUint::from(1u8) {
                GenerationControl::Cancel
            } else {
                GenerationControl::Continue
            }
        });
        let partial = request().build(Arc::clone(&model), &options, &run).unwrap();
        let partial_stages = partial_stages.lock().unwrap().clone();
        assert_eq!(partial.len(), 1);
        assert!(!partial.report().completed);
        assert_eq!(
            partial_stages.iter().filter(|&&s| s == Stage::Done).count(),
            1
        );
        assert_eq!(partial_stages.last(), Some(&Stage::Done));
        assert!(matches!(
            partial.into_amplitude(Default::default()),
            Err(GenerationError::IncompleteAmplitude)
        ));

        // Errors return before emitting Stage::Done.
        let error_stages = Arc::new(Mutex::new(Vec::new()));
        let captured = Arc::clone(&error_stages);
        let run = Run::default().threads(0).progress(move |p| {
            captured.lock().unwrap().push(p.stage);
            GenerationControl::Continue
        });
        assert!(request().build(model, &options, &run).is_err());
        assert!(!error_stages.lock().unwrap().contains(&Stage::Done));
    }

    #[test]
    fn empty_and_cancelled_results_report_completion_honestly() {
        let model = model();
        let empty =
            request().with_restrict(Restrict::new().only_particles(std::iter::empty::<&str>()));
        let stages = Arc::new(Mutex::new(Vec::new()));
        let captured = stages.clone();
        let run = Run::default().threads(1).progress(move |p| {
            captured.lock().unwrap().push(p.stage);
            GenerationControl::Continue
        });
        let count = empty.count(model.clone(), &run).unwrap();
        assert!(count.complete);
        assert_eq!(count.diagrams, BigUint::default());
        assert_eq!(stages.lock().unwrap().last(), Some(&Stage::Done));
        let run = Run::default().threads(1);
        run.cancellation().cancel();
        let cancelled = request().generate(model, &run).unwrap();
        assert!(!cancelled.report().completed);
        assert!(cancelled.is_empty());
        let built = cancelled.build(&NumeratorOptions::default(), &run).unwrap();
        assert!(built.into_amplitude(Default::default()).is_err());
    }

    #[test]
    fn dressing_progress_precedes_preparation_and_can_cancel_it() {
        for parallel in [false, true] {
            for count_only in [false, true] {
                for cancel in [false, true] {
                    let updates = Arc::new(Mutex::new(Vec::new()));
                    let captured = updates.clone();
                    let run = Run::default()
                        .threads(2)
                        .parallel(parallel)
                        .progress(move |p| {
                            let stop = cancel && p.stage == Stage::Dressing;
                            captured.lock().unwrap().push(p);
                            if stop {
                                GenerationControl::Cancel
                            } else {
                                GenerationControl::Continue
                            }
                        });
                    let (diagrams, completed) = if count_only {
                        let result = request().count(model(), &run).unwrap();
                        (result.diagrams, result.complete)
                    } else {
                        let result = request().generate(model(), &run).unwrap();
                        (BigUint::from(result.len()), result.report.completed)
                    };
                    assert_eq!(completed, !cancel);
                    assert_eq!(diagrams, BigUint::from(if cancel { 0usize } else { 3 }));
                    let updates = updates.lock().unwrap();
                    let visits = updates
                        .iter()
                        .filter(|p| matches!(p.stage, Stage::Dressing | Stage::Prepare))
                        .map(|p| (p.stage, p.completed.clone()))
                        .collect::<Vec<_>>();
                    if cancel {
                        assert_eq!(visits, [(Stage::Dressing, BigUint::from(1usize))]);
                    } else {
                        // Two workers prepare the dressed assignments in batches: each stage
                        // counts in order, and an assignment is dressed before it is prepared.
                        for stage in [Stage::Dressing, Stage::Prepare] {
                            assert_eq!(
                                visits
                                    .iter()
                                    .filter(|(s, _)| *s == stage)
                                    .map(|(_, n)| n.clone())
                                    .collect::<Vec<_>>(),
                                (1usize..=3).map(BigUint::from).collect::<Vec<_>>()
                            );
                        }
                        let position = |visit: (Stage, usize)| {
                            visits
                                .iter()
                                .position(|v| *v == (visit.0, BigUint::from(visit.1)))
                                .unwrap()
                        };
                        for n in 1..=3 {
                            assert!(position((Stage::Dressing, n)) < position((Stage::Prepare, n)));
                        }
                    }
                    assert_eq!(updates.last().unwrap().stage, Stage::Done);
                    assert_eq!(updates.last().unwrap().completed, diagrams);
                }
            }
        }
    }

    #[test]
    fn preparation_progress_cancels_the_rest_of_its_batch() {
        for threads in [1, 8] {
            for count_only in [false, true] {
                let prepared = Arc::new(Mutex::new(Vec::new()));
                let captured = prepared.clone();
                let run = Run::default().threads(threads).progress(move |p| {
                    if p.stage != Stage::Prepare {
                        return GenerationControl::Continue;
                    }
                    captured.lock().unwrap().push(p.completed);
                    GenerationControl::Cancel
                });
                // All three assignments share one batch with eight threads.
                let (diagrams, completed) = if count_only {
                    let result = request().count(model(), &run).unwrap();
                    (result.diagrams, result.complete)
                } else {
                    let result = request().generate(model(), &run).unwrap();
                    (BigUint::from(result.len()), result.report.completed)
                };
                assert_eq!((diagrams, completed), (BigUint::from(1usize), false));
                assert_eq!(*prepared.lock().unwrap(), [BigUint::from(1usize)]);
            }
        }
    }

    #[test]
    fn ordered_maps_report_the_first_failure_in_item_order() {
        let run = Run::default().threads(8);
        for _ in 0..20 {
            let failure = run
                .in_pool(|| {
                    run.map_ordered((0..1000).collect(), |item: usize| {
                        if item % 100 == 37 {
                            Err(GenerationError::InvalidRequest(item.to_string()))
                        } else {
                            Ok(item)
                        }
                    })
                })
                .unwrap()
                .into_iter()
                .collect::<Result<Vec<_>, _>>();
            assert!(matches!(failure, Err(GenerationError::InvalidRequest(item)) if item == "37"));
        }
    }

    #[test]
    fn selection_reports_scanned_inputs_and_preserves_cancelled_prefixes() {
        let normal = Run::default().threads(1);
        let built = request()
            .generate(model(), &normal)
            .unwrap()
            .build(&NumeratorOptions::default(), &normal)
            .unwrap();
        assert_eq!(built.len(), 3);
        for stop in [None, Some(0usize), Some(1)] {
            let updates = Arc::new(Mutex::new(Vec::new()));
            let captured = updates.clone();
            let run = Run::default().threads(2).progress(move |p| {
                let cancel = p.stage == Stage::Selection
                    && stop.is_some_and(|n| p.completed == BigUint::from(n));
                captured.lock().unwrap().push(p);
                if cancel {
                    GenerationControl::Cancel
                } else {
                    GenerationControl::Continue
                }
            });
            let selected = built.select(&Selection::default(), &run).unwrap();
            assert_eq!(selected.len(), stop.unwrap_or(3));
            assert_eq!(selected.report.completed, stop.is_none());
            assert_eq!(selected.sources, built.sources[..selected.len()]);
            assert_eq!(selected.classes, built.classes[..selected.len()]);
            selected.validate_groups().unwrap();
            let updates = updates.lock().unwrap();
            assert_eq!(updates.first().unwrap().stage, Stage::Selection);
            assert_eq!(updates.first().unwrap().completed, BigUint::default());
            assert_eq!(updates.first().unwrap().total, Some(BigUint::from(3usize)));
            assert_eq!(updates.last().unwrap().stage, Stage::Done);
            assert_eq!(
                updates.last().unwrap().completed,
                BigUint::from(selected.len())
            );
            if stop.is_some() {
                let again = selected.select(&Selection::default(), &normal).unwrap();
                assert!(!again.report.completed);
                assert!(matches!(
                    again.into_amplitude(Default::default()),
                    Err(GenerationError::IncompleteAmplitude)
                ));
            }
        }
        let updates = Arc::new(Mutex::new(Vec::new()));
        let captured = updates.clone();
        let run = Run::default().threads(1).progress(move |p| {
            captured.lock().unwrap().push(p);
            GenerationControl::Continue
        });
        let empty = built
            .select(&Selection::default().select_ids([]), &run)
            .unwrap();
        assert!(empty.is_empty() && empty.report.completed);
        assert_eq!(
            updates
                .lock()
                .unwrap()
                .iter()
                .filter(|p| p.stage == Stage::Selection)
                .map(|p| p.completed.clone())
                .collect::<Vec<_>>(),
            (0usize..=3).map(BigUint::from).collect::<Vec<_>>()
        );
        updates.lock().unwrap().clear();
        assert!(
            empty
                .select(&Selection::default(), &run)
                .unwrap()
                .report
                .completed
        );
        assert_eq!(updates.lock().unwrap().len(), 2);
        assert!(matches!(
            built.select(&Selection::default(), &Run::default().threads(0)),
            Err(GenerationError::InvalidThreadCount(0))
        ));
        let run = Run::default().threads(1).progress(|p| {
            if p.stage == Stage::Done {
                GenerationControl::Cancel
            } else {
                GenerationControl::Continue
            }
        });
        assert!(
            !built
                .select(&Selection::default(), &run)
                .unwrap()
                .report
                .completed
        );
        let forced = Selection::default().with_forced_cuts([[EdgeId(usize::MAX)]]);
        assert!(matches!(
            built.select(&forced, &normal),
            Err(GenerationError::UnknownForcedCut { .. })
        ));
        let run = Run::default()
            .threads(1)
            .progress(|_| GenerationControl::Cancel);
        let cancelled = built.select(&forced, &run).unwrap();
        assert!(cancelled.is_empty() && !cancelled.report.completed);
        // An incomplete input cannot prove that a requested cut is globally absent.
        assert!(!cancelled.select(&forced, &normal).unwrap().report.completed);
    }

    #[test]
    fn explain_separates_native_search_from_physical_and_partner_checks() {
        let model = model();
        let amplitude = request().with_orders(Orders::new().squared_exact("QCD", 4));
        let report = amplitude.explain(&model).unwrap();
        let partner = report
            .criteria
            .iter()
            .find(|c| c.criterion == "squared-order partner relation")
            .unwrap();
        assert_eq!(partner.stage, PlanStage::Preparation);
        assert_eq!(partner.role, PlanRole::FinalCheck);
        assert!(!partner.hereditary);
        assert!(partner.effective.contains("one common observed partner"));
        let cross = Process::new(["scalar_0", "scalar_0"], ["scalar_0", "scalar_0"])
            .cross_section(Loops::forward(1..=1))
            // This fixture includes two-point vertices, so its search needs a vertex bound.
            .with_topology(TopologyRules::default().with_max_vertices(4))
            .with_cuts(Cuts::default().with_cut_amplitude(CutAmplitude {
                loops: Range::exact(0),
                orders: Orders::new().exact("QCD", 2),
            }));
        let report = cross.explain(&model).unwrap();
        let cut = report
            .criteria
            .iter()
            .find(|c| c.criterion == "cut amplitude")
            .unwrap();
        assert_eq!(cut.stage, PlanStage::Preparation);
        assert_eq!(cut.role, PlanRole::FinalCheck);
        assert!(!cut.hereditary);
        assert_eq!(
            cut.effective,
            "sum(left loops, right loops)=Inclusive { min: 0, max: Some(0) }; each side's coupling orders={\"QCD\": Inclusive { min: 2, max: Some(2) }}"
        );
        assert!(
            !report
                .criteria
                .iter()
                .any(|c| c.criterion == "squared-order partner relation")
        );
    }

    #[test]
    fn squared_constraints_require_one_common_partner() {
        let request = request().with_orders(
            Orders::new()
                .squared_exact("QCD", 2)
                .squared_exact("QED", 2),
        );
        let a = BTreeMap::from([("QCD".into(), 1), ("QED".into(), 1)]);
        let b = BTreeMap::from([("QCD".into(), 1), ("QED".into(), 3)]);
        let c = BTreeMap::from([("QCD".into(), 3), ("QED".into(), 1)]);
        // a would incorrectly pass by taking QCD from b and QED from c; remove its self-pair.
        let isolated = BTreeMap::from([("QCD".into(), 0), ("QED".into(), 0)]);
        let classes = OrderClasses::resolve(
            &request,
            [
                isolated.clone(),
                BTreeMap::from([("QCD".into(), 2), ("QED".into(), 4)]),
                BTreeMap::from([("QCD".into(), 4), ("QED".into(), 2)]),
            ],
        )
        .unwrap();
        assert!(!classes.retained(classes.class(&isolated)));
        let classes = OrderClasses::resolve(&request, [a.clone(), b, c]).unwrap();
        assert_eq!(
            classes.allowed,
            BTreeSet::from([(classes.class(&a), classes.class(&a))])
        );
        let pairing = classes.pairing([]).unwrap();
        assert!(pairing.term_classes().is_empty());
        assert_eq!(pairing.allowed_pairs(), &classes.allowed);
    }

    #[test]
    fn selection_and_grouping_retain_squared_relation_and_source_terms() {
        let model = model();
        let run = Run::default().threads(1);
        let plain = request().generate(model.clone(), &run).unwrap();
        let orders = plain.get(0).unwrap().orders();
        let (name, power) = orders.iter().next().unwrap();
        let constrained = request().with_orders(Orders::new().squared_exact(name, 2 * power));
        let built = constrained
            .generate(model, &run)
            .unwrap()
            .build(
                &NumeratorOptions::default().with_naming(Naming::named()),
                &run,
            )
            .unwrap();
        let selected = built
            .select(
                &Selection::default().select_names([built.get(1).unwrap().name().unwrap()]),
                &run,
            )
            .unwrap();
        assert_eq!(selected.len(), 1);
        let grouping = Grouping::Identical(GraphGroupingOptions {
            check_canonical_numerator: true,
            ..Default::default()
        });
        let grouped = selected.group(&grouping, &run).unwrap();
        grouped.validate_groups().unwrap();
        assert_eq!(grouped.groups[0].members[0].source_diagram, 1);
        let amplitude = grouped.into_amplitude(Default::default()).unwrap();
        assert!(amplitude.pairing().is_some());
        assert_eq!(amplitude.pairing().unwrap().term_classes().len(), 1);
        let empty = built
            .select(
                &Selection::default().select_ids(std::iter::empty::<DiagramId>()),
                &run,
            )
            .unwrap();
        assert!(empty.is_empty());
        assert!(empty.into_amplitude(Default::default()).is_err());
    }

    #[test]
    fn distinct_order_classes_keep_only_oriented_interference_after_selection_and_grouping() {
        let mut definition: Value = serde_json::from_str(include_str!(
            "../../../feynkit-model/tests/fixtures/scalars_2p_3p.json"
        ))
        .unwrap();
        let low = definition["vertex_rules"]
            .as_array()
            .unwrap()
            .iter()
            .find(|rule| rule["name"] == "V_3_SCALAR_000")
            .unwrap()
            .clone();
        let mut high = low.clone();
        high["name"] = "V_3_HIGH".into();
        high["couplings"] = json!([["HIGH"]]);
        definition["vertex_rules"] = json!([low, high]);
        let mut coupling = definition["couplings"][0].clone();
        coupling["name"] = "HIGH".into();
        coupling["orders"] = json!([["QCD", 2]]);
        definition["couplings"]
            .as_array_mut()
            .unwrap()
            .push(coupling);
        let model = Arc::new(Model::from_json(&definition.to_string()).unwrap());
        let run = Run::default().threads(1);
        let request = Process::new(["scalar_0"], ["scalar_0", "scalar_0"])
            .amplitude(Loops::total(0..=0))
            .with_orders(Orders::new().squared_exact("QCD", 3));
        let prepared = request.generate(model, &run).unwrap();
        assert_eq!(prepared.len(), 2);
        let built = prepared
            .build(
                &NumeratorOptions::default().with_naming(Naming::named()),
                &run,
            )
            .unwrap();
        let stop = Run::default().threads(1).progress(|p| {
            if p.stage == Stage::Selection && p.completed == BigUint::from(1usize) {
                GenerationControl::Cancel
            } else {
                GenerationControl::Continue
            }
        });
        let prefix = built.select(&Selection::default(), &stop).unwrap();
        assert_eq!(prefix.len(), 1);
        assert!(!prefix.report.completed);
        assert!(Arc::ptr_eq(
            prefix.prepared.as_ref().unwrap(),
            built.prepared.as_ref().unwrap()
        ));
        assert_eq!(prefix.classes, built.classes[..1]);
        let relation = prefix.relation.as_ref().unwrap();
        assert_eq!(relation.allowed.len(), 2);
        assert_eq!(
            relation
                .pairing(prefix.classes.iter().copied())
                .unwrap()
                .term_classes()
                .len(),
            1
        );
        prefix.validate_groups().unwrap();
        let grouping = Grouping::Identical(GraphGroupingOptions {
            check_canonical_numerator: true,
            ..Default::default()
        });
        let grouped = built.clone().group(&grouping, &run).unwrap();
        assert_eq!(
            grouped.len(),
            2,
            "equal numerators of different classes must not collapse"
        );
        assert!(
            grouped.prepared.is_none(),
            "grouping releases the preparations"
        );
        let amplitude = grouped.into_amplitude(Default::default()).unwrap();
        let pairing = amplitude.pairing().unwrap();
        assert_eq!(pairing.allowed_pairs(), &BTreeSet::from([(0, 1), (1, 0)]));
        let unrestricted =
            Amplitude::new(amplitude.diagrams().iter().cloned(), Default::default()).unwrap();
        assert_eq!(
            amplitude.squared().unwrap().expression().expression() * 2,
            unrestricted
                .squared()
                .unwrap()
                .expression()
                .expression()
                .clone()
        );
        let selected = built
            .select(
                &Selection::default().select_names([built.get(0).unwrap().name().unwrap()]),
                &run,
            )
            .unwrap();
        let selected = selected
            .group(&grouping, &run)
            .unwrap()
            .into_amplitude(Default::default())
            .unwrap();
        assert_eq!(
            selected.pairing().unwrap().allowed_pairs(),
            pairing.allowed_pairs()
        );
        assert!(
            selected.squared().unwrap().expression().is_zero(),
            "the missing partner remains zero, not unrestricted"
        );
    }

    #[test]
    fn signed_frame_transport_composes_without_rewriting_twice() {
        let particle = ParticleId::from_index(0);
        let edge = |source, sink| GeneratedEdge {
            source: Endpoint::Vertex(source),
            sink: Endpoint::Vertex(sink),
            particle,
            directed: true,
        };
        let raw = GeneratedGraph::new(
            [0, 1].map(VertexRuleId::from_index),
            [edge(0, 1), edge(1, 0)],
        );
        let reframe = |graph: &GeneratedGraph, edges: [(usize, bool); 2]| {
            graph.reframed(
                &[1, 0],
                edges.map(|(edge, reversed)| (edge, reversed, particle)),
                |leg| leg,
            )
        };
        let first_graph = reframe(&raw, [(1, false), (0, true)]);
        let second_graph = reframe(&first_graph, [(1, true), (0, true)]);
        let first = raw.frame_map(&first_graph);
        assert_eq!(first.vertices, vec![1, 0]);
        assert_eq!(first.edges, vec![(1, true), (0, false)]);
        let second = first_graph.frame_map(&second_graph);
        assert_eq!(second.vertices, vec![1, 0]);
        assert_eq!(second.edges, vec![(1, true), (0, true)]);
        // Each frame is kept relative to the base assignment, so maps compose without
        // rewriting an intermediate frame.
        let composed = raw.frame_map(&second_graph);
        assert_eq!(composed.vertices, vec![0, 1]);
        assert_eq!(composed.edges, vec![(0, false), (1, true)]);
        let q = kinematics_symbols::momentum().call(0);
        let h = symbols::hedge_index().call(0);
        let v = symbols::vertex_index().call(0);
        let options = NumeratorOptions::default()
            .with_prefactor(q.clone() * h.clone())
            .with_projector(q * v);
        let moved = first.options(&options).unwrap();
        assert_eq!(
            moved.prefactor,
            -kinematics_symbols::momentum().call(1) * symbols::hedge_index().call(3)
        );
        assert_eq!(
            moved.projector.unwrap(),
            -kinematics_symbols::momentum().call(1) * symbols::vertex_index().call(1)
        );
        assert_eq!(
            composed.options(&options).unwrap(),
            second.options(&first.options(&options).unwrap()).unwrap()
        );
        // The spatial momentum `Q3` moves and changes sign with `Q`.
        let spatial =
            NumeratorOptions::default().with_projector(symbols::spatial_momentum().call(0));
        assert_eq!(
            first.options(&spatial).unwrap().projector.unwrap(),
            -symbols::spatial_momentum().call(1)
        );
    }

    #[test]
    fn into_amplitude_defers_remaining_terms_and_explain_matches_pruner() {
        let model = Arc::new(Model::qed());
        let request = Process::new(["e-", "e+"], ["a", "a"])
            .amplitude(Loops::total(0..=0))
            .with_topology(TopologyRules::amputated());
        let report = request.explain(&model).unwrap();
        assert!(
            report
                .criteria
                .iter()
                .any(|c| c.criterion == "hereditary insertion-bridge veto" && c.hereditary)
        );
        assert!(
            !report.criteria.iter().any(
                |c| c.criterion == "physical topology vetoes" && c.stage == PlanStage::Dressing
            )
        );

        let built = request
            .build(
                model,
                &NumeratorOptions::default(),
                &Run::default().threads(1),
            )
            .unwrap();
        assert_eq!(built.len(), 2);
        let amplitude = built.into_amplitude(AmplitudeOptions::default()).unwrap();
        // Only diagram 0 is materialized eagerly to establish external legs.
        assert!(format!("{amplitude:?}").contains("materialized: 1"));
        let eager = Amplitude::new(
            amplitude.diagrams().iter().cloned(),
            AmplitudeOptions::default(),
        )
        .unwrap();
        assert_eq!(
            amplitude.term(1).unwrap().unwrap().expression(),
            eager.terms()[1].expression()
        );
        assert_eq!(
            amplitude.expression().unwrap().expression(),
            eager.expression().unwrap().expression()
        );
    }
}
