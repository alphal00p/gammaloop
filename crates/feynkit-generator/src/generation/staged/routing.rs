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
#[cfg(test)]
use serde_json::json;
use std::collections::{BTreeMap, BTreeSet};
use std::mem;
use std::slice::Iter;
use std::sync::{Arc, Mutex};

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
        let model = &self.prepared.context.generator.model;
        let counterterms = model.loop_counterterm_order().map(|order| &order.name);
        let classes = sources
            .iter()
            .map(|&source| {
                let orders = &self.prepared.diagrams[source].orders;
                match &self.prepared.classes {
                    Some(classes) => classes.class(orders),
                    None => counterterms.map_or(0, |name| orders.get(name).copied().unwrap_or(0)),
                }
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
            let filtered = run.in_pool(|| {
                grouping::group_diagrams(
                    mem::take(&mut result.diagrams)
                        .into_iter()
                        .map(DiagramPair::Shared)
                        .collect(),
                    &self.prepared.context.generator.model,
                    &Grouping::None,
                    false,
                    run,
                    true,
                    DiagramLabels::default(),
                )
            })??;
            let indices = filtered
                .groups
                .iter()
                .map(|group| group.members[0].source_diagram)
                .collect::<Vec<_>>();
            result.sources = indices.iter().map(|&i| result.sources[i]).collect();
            result.classes = indices.iter().map(|&i| result.classes[i]).collect();
            result.diagrams = filtered.diagrams;
            result.report.zero_numerator_count = filtered.zero_numerator_count.into();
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
