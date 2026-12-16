//! Signed routing and deferred numerator construction after complete discovery.

#[cfg(test)]
use super::cp_merge_diagnostic;
use super::selection::Selectors;
use super::{BuiltDiagramSet, DiagramSet, PreparedDiagram, SourceIdentity};
use crate::generation::signed_routing::SignedRoutedDiagram;
use crate::generation::staged;
use crate::generation::{DiagramPair, GenerationError, GenerationReport};
use crate::grouping;
use crate::grouping::DiagramLabels;
use crate::{Grouping, Naming, NumeratorOptions, Run, Selection, Stage};
use feynkit_graph::FeynmanDiagram;
#[cfg(test)]
use serde_json::json;
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::mem;
use std::slice::Iter;
use std::sync::{Arc, Mutex};
use thiserror::Error;

/// One built diagram emitted by streaming construction, paired with its canonical
/// position in the originating [`DiagramSet`].
#[derive(Clone, Debug)]
pub struct BuiltDiagram {
    pub source: usize,
    pub diagram: FeynmanDiagram,
}

/// Error from streaming diagram construction: either generation failed or the caller's
/// batch sink returned its own error.
#[derive(Debug, Error)]
pub enum StreamBuildError<E> {
    #[error(transparent)]
    Generation(#[from] GenerationError),
    #[error(transparent)]
    Sink(E),
}

impl DiagramSet {
    /// Finalize signed geometry and resolve loop-momentum bases before constructing any
    /// local rules or external projectors. Numerator settings are retained for the next stage.
    ///
    /// # Errors
    /// Returns an error for invalid geometry or routing, unknown or ambiguous LMB keys,
    /// mismatched pins, conflicting bases, or named LMB keys with unnamed output.
    ///
    /// ```no_run
    /// # use feynkit_generator::{DiagramSet, GenerationError, NumeratorOptions, Run, Selection};
    /// # fn example(discovered: &DiagramSet) -> Result<(), GenerationError> {
    /// let run = Run::default();
    /// let routed = discovered.route(&NumeratorOptions::default(), &run)?;
    /// let id = routed.get(0).expect("nonempty discovery").id()?;
    /// let chosen = routed.select(&Selection::new().select_ids([id]), &run)?;
    /// let built = chosen.numerators(&run)?;
    /// assert_eq!(built.len(), 1);
    /// # Ok(()) }
    /// ```
    pub fn route(
        &self,
        options: &NumeratorOptions,
        run: &Run,
    ) -> Result<RoutedSet, GenerationError> {
        if matches!(options.naming, Naming::None) && !options.named_loop_momentum_bases.is_empty() {
            return Err(GenerationError::NamesRequireNamedOutput);
        }
        run.report_progress(Stage::Routing, 0usize, Some(self.len()));
        let completed = Mutex::new(0usize);
        let route = |(index, input): (usize, &PreparedDiagram)| -> Result<_, GenerationError> {
            if run.cancellation_requested() {
                return Ok(None);
            }
            let diagram = self.context.generator.routed_diagram(
                options.naming.name(index, self.len()),
                self.context.search.request.kind,
                &input.input,
            )?;
            if run.has_progress() {
                let mut completed = completed.lock().expect("routing progress lock");
                *completed += 1;
                run.report_progress(Stage::Routing, *completed, Some(self.len()));
            }
            Ok(Some((diagram, index)))
        };
        let (diagrams, sources) = retained(
            run.in_pool(|| run.map_ordered(self.diagrams.iter().enumerate().collect(), route))?,
        )?;
        let mut report = self.report.clone();
        report.completed &= !run.cancellation_requested();
        let mut result = RoutedSet {
            identities: BTreeMap::new(),
            explicit_bases: BTreeSet::new(),
            diagrams,
            sources,
            report,
            canonical_names: self.report.completed,
            prepared: Arc::new(self.clone()),
            options: options.clone(),
        };
        // Resolve every key against the original finalized identities before rerouting or
        // color filtering can remove a requested source. Pins protect this exact edge frame.
        result.apply_loop_momentum_bases()?;
        Ok(result.done(run))
    }

    /// Compose [`Self::route`] and [`RoutedSet::numerators`] with the same owners.
    /// Cancellation during routing leaves this composed operation with no built diagrams;
    /// cancellation during numerator construction retains the diagrams already completed.
    ///
    /// # Errors
    /// Propagates routing and numerator-construction errors from the two stages.
    pub fn build(
        &self,
        options: &NumeratorOptions,
        run: &Run,
    ) -> Result<BuiltDiagramSet, GenerationError> {
        // The composed operation has one terminal notification; route's intermediate Done
        // must not finish the caller's progress display or trigger terminal cancellation.
        self.route(options, &run.intermediate_stage())?
            .numerators(run)
    }

    /// Stream built diagrams in canonical prepared order through `sink` in bounded
    /// parallel batches, without materializing all routed or built diagrams in memory at
    /// once.
    ///
    /// Each non-empty batch passed to `sink` preserves canonical order, naming
    /// (`D0..DN`), zero-color filtering, and `source` provenance identically to
    /// [`Self::build`]. Explicit loop-momentum basis overrides resolve against the full
    /// routed inventory before streaming numerator construction. Returning `Err` from
    /// `sink` stops immediately without starting further batches.
    ///
    /// # Errors
    /// Returns [`StreamBuildError::Generation`] if `batch_size` is zero or routing,
    /// numerator construction, or color filtering fails, or [`StreamBuildError::Sink`]
    /// if `sink` returns an error.
    pub fn build_batches<E>(
        &self,
        options: &NumeratorOptions,
        run: &Run,
        batch_size: usize,
        sink: impl FnMut(Vec<BuiltDiagram>) -> Result<(), E>,
    ) -> Result<GenerationReport, StreamBuildError<E>> {
        if batch_size == 0 {
            return Err(GenerationError::InvalidRequest(
                "streaming batch size must be at least 1".into(),
            )
            .into());
        }
        if matches!(options.naming, Naming::None) && !options.named_loop_momentum_bases.is_empty() {
            return Err(GenerationError::NamesRequireNamedOutput.into());
        }
        // Explicit basis overrides validate selectors and pins against the full routed
        // inventory before any diagram is emitted, then stream numerator construction.
        if !options.loop_momentum_bases.is_empty() || !options.named_loop_momentum_bases.is_empty()
        {
            return self
                .route(options, &run.intermediate_stage())?
                .numerators_batches(run, batch_size, sink);
        }

        let total = self.len();
        let kind = self.context.search.request.kind;
        let mut next = 0usize;
        stream_routed_batches(
            total,
            self.report.clone(),
            options,
            &self.context.generator.model,
            run,
            batch_size,
            |take| {
                let start = next;
                let end = (start + take).min(total);
                next = end;
                self.diagrams[start..end]
                    .iter()
                    .enumerate()
                    .map(|(offset, prepared)| (prepared, start + offset))
                    .collect()
            },
            |input, index| {
                let routed = self.context.generator.routed_diagram(
                    options.naming.name(index, total),
                    kind,
                    &input.input,
                )?;
                self.context.generator.routed_numerators(routed, options)
            },
            sink,
        )
    }
}

/// Finalized signed diagrams before local numerators and external projectors.
/// See [`DiagramSet::route`] for routing, selection and construction of a subset.
#[derive(Clone, Debug)]
pub struct RoutedSet {
    // Cutting a source can change its structural ID; provenance still identifies the
    // original finalized source, exactly as selection after full construction does.
    pub(super) identities: BTreeMap<usize, SourceIdentity>,
    pub(super) diagrams: Vec<SignedRoutedDiagram>,
    pub(super) sources: Vec<usize>,
    pub(super) explicit_bases: BTreeSet<usize>,
    pub(super) report: GenerationReport,
    pub(super) canonical_names: bool,
    pub(super) prepared: Arc<DiagramSet>,
    pub(super) options: NumeratorOptions,
}

impl RoutedSet {
    /// Number of finalized geometries. See [`DiagramSet::route`] for an example.
    pub fn len(&self) -> usize {
        self.diagrams.len()
    }
    /// Whether routing retained no geometries. See [`DiagramSet::route`] for an example.
    pub fn is_empty(&self) -> bool {
        self.diagrams.is_empty()
    }
    /// Borrow a finalized geometry by its retained position. See [`DiagramSet::route`] for an example.
    pub fn get(&self, index: usize) -> Option<&SignedRoutedDiagram> {
        self.diagrams.get(index)
    }
    /// Iterate finalized geometries in canonical prepared order. See [`DiagramSet::route`] for an example.
    pub fn iter(&self) -> Iter<'_, SignedRoutedDiagram> {
        self.diagrams.iter()
    }
    /// Completion, discovery totals and retained count for this stage. See [`DiagramSet::route`] for an example.
    pub fn report(&self) -> &GenerationReport {
        &self.report
    }
    /// Originating compact discovery set backing these routed geometries.
    ///
    /// A routed set always retains it. [`Self::numerators`] hands it on to the built
    /// set, whose grouping releases it (see [`BuiltDiagramSet::prepared`]); keep this
    /// `Arc` before grouping when later stages need to look back at the preparations.
    pub fn prepared(&self) -> &Arc<DiagramSet> {
        &self.prepared
    }
    /// Indices into [`Self::prepared`] for each retained routed diagram in order.
    ///
    /// Always one index per routed diagram; unlike [`BuiltDiagramSet::sources`], no
    /// later stage clears them on this set.
    pub fn sources(&self) -> &[usize] {
        &self.sources
    }

    fn done(mut self, run: &Run) -> Self {
        self.report.retained_count = self.len().into();
        run.report_progress(Stage::Done, self.len(), Some(self.len()));
        self.report.completed &= !run.cancellation_requested();
        self
    }

    /// Construct only this set's retained diagrams, consuming their finalized geometry.
    /// See [`DiagramSet::route`] for an example. The original preparations remain available
    /// to grouping, which owns comparison-frame reconstruction and full-result caches.
    /// Zero-color filtering runs here, after any routed selection. A valid selected source
    /// or forced cut may therefore leave no built diagrams. The report's zero count covers
    /// only constructed sources examined by filtering, excluding sources rejected by selection.
    ///
    /// # Errors
    /// Returns errors from local Feynman rules, supplied or generated projectors, tensor
    /// interfaces, deferred prefactor transport, color filtering, or group validation.
    pub fn numerators(mut self, run: &Run) -> Result<BuiltDiagramSet, GenerationError> {
        let items = mem::take(&mut self.diagrams)
            .into_iter()
            .zip(self.sources.iter().copied())
            .collect();
        self.construct(items, |routed| routed, run)
    }

    /// [`Self::numerators`] without consuming this set: each retained geometry is copied only
    /// when its own numerators are constructed, so the set itself is never cloned whole.
    ///
    /// # Errors
    /// As [`Self::numerators`].
    pub fn numerators_ref(&self, run: &Run) -> Result<BuiltDiagramSet, GenerationError> {
        let items = self
            .diagrams
            .iter()
            .zip(self.sources.iter().copied())
            .collect();
        self.construct(items, SignedRoutedDiagram::clone, run)
    }

    /// Stream numerator construction of this routed set through `sink` in bounded
    /// parallel batches, releasing each routed geometry as its batch is constructed.
    ///
    /// Produces the same retained diagrams, canonical order, zero-color filtering, and
    /// `source` indices as [`Self::numerators`].
    ///
    /// # Errors
    /// Returns [`StreamBuildError::Generation`] if `batch_size` is zero or numerator
    /// construction or color filtering fails, or [`StreamBuildError::Sink`] if `sink`
    /// returns an error.
    pub fn numerators_batches<E>(
        self,
        run: &Run,
        batch_size: usize,
        sink: impl FnMut(Vec<BuiltDiagram>) -> Result<(), E>,
    ) -> Result<GenerationReport, StreamBuildError<E>> {
        if batch_size == 0 {
            return Err(GenerationError::InvalidRequest(
                "streaming batch size must be at least 1".into(),
            )
            .into());
        }
        let total = self.diagrams.len();
        let options = &self.options;
        let mut pending_diagrams = VecDeque::from(self.diagrams);
        let mut pending_sources = VecDeque::from(self.sources);
        stream_routed_batches(
            total,
            self.report,
            options,
            &self.prepared.context.generator.model,
            run,
            batch_size,
            |take| {
                let count = take.min(pending_diagrams.len());
                pending_diagrams
                    .drain(..count)
                    .zip(pending_sources.drain(..count))
                    .collect()
            },
            |routed, _| {
                self.prepared
                    .context
                    .generator
                    .routed_numerators(routed, options)
            },
            sink,
        )
    }

    /// Construct the numerators of the geometries `items`, each with its prepared source,
    /// with this set's options and provenance.
    fn construct<T: Send>(
        &self,
        items: Vec<(T, usize)>,
        geometry: impl Fn(T) -> SignedRoutedDiagram + Sync,
        run: &Run,
    ) -> Result<BuiltDiagramSet, GenerationError> {
        let count = items.len();
        let options = &self.options;
        run.report_progress(Stage::Numerators, 0usize, Some(count));
        let completed = Mutex::new(0usize);
        let build = |(item, index)| -> Result<_, GenerationError> {
            if run.cancellation_requested() {
                return Ok(None);
            }
            let diagram = self
                .prepared
                .context
                .generator
                .routed_numerators(geometry(item), options)?;
            #[cfg(test)]
            cp_merge_diagnostic::record(
                || json!({"stage": "built_source", "prepared_source": index, "diagram": cp_merge_diagnostic::operator(&diagram)}),
            );
            if run.has_progress() {
                let mut completed = completed.lock().expect("numerator progress lock");
                *completed += 1;
                run.report_progress(Stage::Numerators, *completed, Some(count));
            }
            Ok(Some((diagram, index)))
        };
        // A cancelled numerator stage keeps completed diagrams in their routed order.
        // An already-cancelled Run (including cancellation in build's routing phase)
        // starts no numerator work and therefore produces an empty, incomplete built set.
        let (diagrams, sources) = retained(run.in_pool(|| run.map_ordered(items, build))?)?;
        let mut report = self.report.clone();
        report.completed &= !run.cancellation_requested();
        let classes = sources
            .iter()
            .map(|&source| {
                self.prepared.classes.as_ref().map_or(0, |classes| {
                    classes.class(&self.prepared.diagrams[source].orders)
                })
            })
            .collect();
        let mut result = BuiltDiagramSet {
            diagrams,
            groups: Vec::new(),
            report,
            canonical_names: self.canonical_names,
            prepared: Some(Arc::clone(&self.prepared)),
            relation: self.prepared.classes.clone(),
            options: options.clone(),
            sources,
            explicit_bases: self.explicit_bases.clone(),
            classes,
        };
        if options.filter_zero_color {
            let (diagrams, sources, zeros) = filter_zero_color_batch(
                mem::take(&mut result.diagrams),
                mem::take(&mut result.sources),
                &self.prepared.context.generator.model,
                run,
            )?;
            result.classes = sources
                .iter()
                .map(|&source| {
                    self.prepared.classes.as_ref().map_or(0, |classes| {
                        classes.class(&self.prepared.diagrams[source].orders)
                    })
                })
                .collect();
            result.diagrams = diagrams;
            result.sources = sources;
            result.report.zero_numerator_count = zeros.into();
        }
        result.singleton_groups()?;
        for group in &mut result.groups {
            let member = &mut group.members[0];
            if let Some(identity) = self.identities.get(&member.source_diagram) {
                member.source_identity = Some(identity.clone());
            }
        }
        result.report.retained_count = result.len().into();
        Ok(result.done(run))
    }
}

/// Shared bounded-batch driver for [`DiagramSet::build_batches`] and
/// [`RoutedSet::numerators_batches`].
#[allow(clippy::too_many_arguments)]
fn stream_routed_batches<T: Send, E>(
    total: usize,
    mut report: GenerationReport,
    options: &NumeratorOptions,
    model: &feynkit_model::Model,
    run: &Run,
    batch_size: usize,
    mut next_chunk: impl FnMut(usize) -> Vec<(T, usize)>,
    build_item: impl Fn(T, usize) -> Result<FeynmanDiagram, GenerationError> + Sync,
    mut sink: impl FnMut(Vec<BuiltDiagram>) -> Result<(), E>,
) -> Result<GenerationReport, StreamBuildError<E>> {
    let mut retained_count = 0usize;
    let mut zero_count = 0usize;
    run.report_progress_with_zero_count(Stage::Numerators, 0usize, Some(total), 0usize);
    let completed = Mutex::new(0usize);
    let filter_run = run.without_progress();

    loop {
        if run.cancellation_requested() {
            break;
        }
        let chunk = next_chunk(batch_size);
        if chunk.is_empty() {
            break;
        }
        let build = |(item, index)| -> Result<_, GenerationError> {
            if run.cancellation_requested() {
                return Ok(None);
            }
            let diagram = build_item(item, index)?;
            if run.has_progress() {
                let mut done = completed.lock().expect("streaming numerator progress lock");
                *done += 1;
                run.report_progress_with_zero_count(
                    Stage::Numerators,
                    *done,
                    Some(total),
                    zero_count,
                );
            }
            Ok(Some((diagram, index)))
        };
        let (mut diagrams, mut sources) = retained(run.in_pool(|| run.map_ordered(chunk, build))?)?;
        if options.filter_zero_color && !diagrams.is_empty() {
            if run.cancellation_requested() {
                break;
            }
            let (filtered_diagrams, filtered_sources, zeros) =
                filter_zero_color_batch(diagrams, sources, model, &filter_run)?;
            if run.cancellation_requested() {
                break;
            }
            diagrams = filtered_diagrams;
            sources = filtered_sources;
            zero_count += zeros;
        }
        if !diagrams.is_empty() {
            let batch: Vec<BuiltDiagram> = diagrams
                .into_iter()
                .zip(sources)
                .map(|(diagram, source)| BuiltDiagram { source, diagram })
                .collect();
            retained_count += batch.len();
            sink(batch).map_err(StreamBuildError::Sink)?;
        }
    }

    report.completed &= !run.cancellation_requested();
    report.retained_count = retained_count.into();
    report.zero_numerator_count = zero_count.into();
    run.report_progress_with_zero_count(
        Stage::Done,
        retained_count,
        Some(retained_count),
        report.zero_numerator_count.clone(),
    );
    report.completed &= !run.cancellation_requested();
    Ok(report)
}

/// Filter diagrams whose color factor vanishes identically, preserving input order and
/// source indices.
fn filter_zero_color_batch(
    diagrams: Vec<FeynmanDiagram>,
    sources: Vec<usize>,
    model: &feynkit_model::Model,
    run: &Run,
) -> Result<(Vec<FeynmanDiagram>, Vec<usize>, usize), GenerationError> {
    let filtered = run.in_pool(|| {
        grouping::group_diagrams(
            diagrams.into_iter().map(DiagramPair::Shared).collect(),
            model,
            &Grouping::None,
            false,
            run,
            true,
            DiagramLabels::default(),
        )
    })??;
    let retained_sources = filtered
        .groups
        .iter()
        .map(|group| sources[group.members[0].source_diagram])
        .collect();
    Ok((
        filtered.diagrams,
        retained_sources,
        filtered.zero_numerator_count,
    ))
}

/// The retained outputs of an ordered stage map with their sources, in item order. The first
/// failure in item order is returned, as a serial loop would.
fn retained<T>(
    results: Vec<Result<Option<(T, usize)>, GenerationError>>,
) -> Result<(Vec<T>, Vec<usize>), GenerationError> {
    let mut outputs = Vec::with_capacity(results.len());
    let mut sources = Vec::with_capacity(results.len());
    for result in results {
        if let Some((output, source)) = result? {
            outputs.push(output);
            sources.push(source);
        }
    }
    Ok((outputs, sources))
}

impl RoutedSet {
    /// Select finalized identities and cuts before any numerator work. Uses the same strict
    /// names, pins and interruption semantics as [`BuiltDiagramSet::select`].
    /// Keys and forced cuts are resolved against this routed set before zero-color filtering.
    /// Matching sources may later be removed by [`Self::numerators`] without a selection error;
    /// unknown keys and stale pins still fail here. Vetoed sources need no numerator construction.
    /// See [`DiagramSet::route`] for an example.
    ///
    /// # Errors
    /// Returns errors for invalid or ambiguous selectors, unknown names or IDs on a complete
    /// set, stale pins, named selection on unnamed output, or forced cuts with no matching source.
    /// Cut updates can also fail geometry validation.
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
        let mut result = Self {
            identities: self.identities.clone(),
            explicit_bases: self.explicit_bases.clone(),
            diagrams: Vec::new(),
            sources: Vec::new(),
            report: self.report.clone(),
            canonical_names: self.canonical_names,
            prepared: Arc::clone(&self.prepared),
            options: self.options.clone(),
        };
        run.report_progress(Stage::Selection, 0usize, Some(self.len()));
        if run.cancellation_requested() {
            return Ok(result.done(run));
        }
        let (selected, vetoed) = Selectors::new(
            self.diagrams.iter().map(|d| &d.geometry),
            self.report.completed,
            self.canonical_names,
        )
        .resolve_selection(selection)?;
        let mut matched = vec![false; selection.forced_cuts.len()];
        for (index, diagram) in self.diagrams.iter().enumerate() {
            if run.cancellation_requested() {
                break;
            }
            'candidate: {
                selection.match_forced_cuts(&diagram.geometry, &mut matched);
                if selected
                    .as_ref()
                    .is_some_and(|indices| !indices.contains(&index))
                    || vetoed.contains(&index)
                {
                    break 'candidate;
                }
                let mut diagram = diagram.clone();
                if !selection.forced_cuts.is_empty() {
                    if let Some(identity) = staged::source_identity(&diagram.geometry)? {
                        result
                            .identities
                            .entry(self.sources[index])
                            .or_insert(identity);
                    }
                    let Some(geometry) = selection.retain_cuts(diagram.geometry, &mut matched)?
                    else {
                        break 'candidate;
                    };
                    diagram.geometry = geometry;
                }
                result.diagrams.push(diagram);
                result.sources.push(self.sources[index]);
            }
            run.report_progress(Stage::Selection, index + 1, Some(self.len()));
        }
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
        Ok(result.done(run))
    }
}
