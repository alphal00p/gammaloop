//! Worker-local evaluation with adaptive pending storage and sparse batch transport.

use crate::definition::PROTOCOL_VERSION;
use crate::events::{PreparedEvent, PreparedEventGroupList};
use crate::processing::HistogramScratch;
use crate::sparse::DeltaBuilder;
use crate::{
    DirectHistogramFill, Event, EventClassifier, EventGroup, EventProcessingSettings,
    HistogramProcessInfo, ObservableAccumulationError, ObservableAccumulatorBundle,
    ObservableBatchDelta, ObservableBundleDefinition, ObservableError, ObservableSample,
    ObservableScalar, ObservableSnapshotBundle, ObservableStorageUsage, Result,
};
use std::borrow::Cow;
use std::result::Result as StdResult;
use std::sync::Arc;

/// Evaluate complete samples into sparse contributions or batch deltas. Workers
/// share only immutable definitions and committed checkpoints; new statistics and
/// scratch buffers are local. See [`ObservableBundleDefinition`] for usage.
///
/// ```
/// use feynkit_kinematics::FourMomentum;
/// use feynkit_observables::{Event, EventMetadata, EventProcessingRuntime, EventProcessingSettings};
/// use spenso::algebra::complex::Complex;
/// let settings: EventProcessingSettings = serde_json::from_str(r#"{
///   "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
///   "selectors": {"positive": {"quantity": "x", "selector": "value_range", "min": 0.0}},
///   "observables": {"x": {"quantity": "x", "x_min": 0.0, "x_max": 2.0, "n_bins": 2}}
/// }"#)?;
/// let mut worker = EventProcessingRuntime::from_settings(&settings)?;
/// let event = Event::new(vec![], vec![FourMomentum::from_args(1.0, 1.0, 0.0, 0.0)],
///     vec![], vec![1], Complex::new(1.0, 0.0), EventMetadata::default())?;
/// assert!(worker.has_selectors());
/// assert!(worker.process_event(&event));
/// worker.accumulate_sample(&[vec![event]], &1.0)?;
/// let mut receiver = worker.definition().worker();
/// receiver.drain_pending_from(&mut worker)?;
/// assert_eq!(worker.pending_sample_count(), 0);
/// let checkpoint = receiver.snapshot_bundle()?;
/// worker.restore_snapshot_bundle(&checkpoint)?;
/// receiver.update_results()?;
/// worker.merge_snapshot(&receiver.snapshot_bundle()?)?;
/// assert_eq!(worker.snapshot_bundle()?.histograms["x"].sample_count, 2);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Default)]
pub struct EventProcessingRuntime {
    definition: ObservableBundleDefinition,
    scratch: Vec<HistogramScratch>,
    pending: DeltaBuilder,
    committed: Option<Arc<ObservableAccumulatorBundle>>,
}

impl EventProcessingRuntime {
    pub(crate) fn from_definition(definition: ObservableBundleDefinition) -> Self {
        let scratch = vec![HistogramScratch::default(); definition.compiled.histograms.len()];
        Self {
            definition,
            scratch,
            pending: DeltaBuilder::default(),
            committed: None,
        }
    }

    /// Compile independent worker state from settings. See the type-level example.
    ///
    /// # Errors
    /// Rejects inconsistent settings and quantities requiring missing producer context.
    pub fn from_settings(settings: &EventProcessingSettings) -> Result<Self> {
        Ok(ObservableBundleDefinition::new(settings)?.worker())
    }

    /// Compile with constituent PDG defaults and producer catalogues.
    /// See [`ObservableBundleDefinition::with_context`].
    ///
    /// # Errors
    /// Rejects inconsistent settings or unresolved categorical domains.
    pub fn from_settings_with_context(
        settings: &EventProcessingSettings,
        default_clustered_pdgs: Option<&[isize]>,
        process_info: Option<&HistogramProcessInfo>,
    ) -> Result<Self> {
        Ok(ObservableBundleDefinition::with_context(
            settings,
            default_clustered_pdgs,
            process_info,
        )?
        .worker())
    }

    /// Borrow the immutable definition to instantiate receivers or independent workers.
    /// See [`ObservableBundleDefinition`] for an example.
    pub fn definition(&self) -> &ObservableBundleDefinition {
        &self.definition
    }

    /// Whether global event selectors are configured. See the type-level example.
    pub fn has_selectors(&self) -> bool {
        !self.definition.compiled.selectors.is_empty()
    }
    /// Whether any histograms are configured, without materializing statistics.
    /// See [`EventProcessingSettings`].
    pub fn has_observables(&self) -> bool {
        !self.definition.compiled.histograms.is_empty()
    }

    /// Apply global selectors before retaining an event. See the type-level example.
    pub fn process_event<Scalar: ObservableScalar>(&mut self, event: &Event<Scalar>) -> bool {
        self.event_classifier(event).passes_global_selectors()
    }

    /// Prepare a weight-independent classifier sharing clustering across named observables.
    /// The event may carry a placeholder weight; classification never uses its value.
    /// No statistics are changed. See [`EventClassifier::classify`] for a complete example.
    pub fn event_classifier<'event, Scalar: ObservableScalar>(
        &'event self,
        event: &'event Event<Scalar>,
    ) -> EventClassifier<'event, Scalar> {
        EventClassifier::new(&self.definition.compiled, event)
    }

    /// Finalize one retained independent draw without committing statistics. Apply
    /// global selectors when collecting events, as with [`Self::process_event`].
    /// Weights include the complete outer coefficient; a zero coefficient produces
    /// an empty contribution which still represents one attempted sample.
    /// For distributed draws, prepare complete-group parts separately and use
    /// [`ObservableBundleDefinition::combine_same_draw`] before accumulation.
    /// See [`ObservableSample`] for a worker-to-receiver example.
    ///
    /// # Errors
    /// Rejects nonfinite coefficients and invalid numerical contributions.
    pub fn prepare_sample<Scalar: ObservableScalar>(
        &mut self,
        event_groups: &[EventGroup<Scalar>],
        coefficient: &Scalar,
    ) -> StdResult<ObservableSample, ObservableAccumulationError> {
        self.prepare_sample_with_direct_fills(event_groups, &[], coefficient)
    }

    /// Finalize one draw like [`Self::prepare_sample`], except that each histogram
    /// named by a direct fill takes its bins from that fill instead of the events.
    /// Other histograms are filled from the events as usual, so no contribution
    /// is counted twice.
    ///
    /// ```
    /// use feynkit_observables::{DirectHistogramFill, EventProcessingRuntime,
    ///     EventProcessingSettings, HistogramBinPosition};
    /// use spenso::algebra::complex::Complex;
    /// let settings: EventProcessingSettings = serde_json::from_str(r#"{
    ///   "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
    ///   "observables": {"x": {"quantity": "x", "x_min": 0.0, "x_max": 2.0, "n_bins": 2}}
    /// }"#)?;
    /// let mut worker = EventProcessingRuntime::from_settings(&settings)?;
    /// let fill = DirectHistogramFill {
    ///     observable: "x".to_owned(),
    ///     bins: vec![(HistogramBinPosition::InRange(1), Complex::new(0.5, 3.0))],
    /// };
    /// let sample = worker.prepare_sample_with_direct_fills::<f64>(&[], &[fill], &2.0)?;
    /// assert_eq!(sample.histograms[0].bins[0].index, 1);
    /// assert_eq!(sample.histograms[0].bins[0].weight, 1.0);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Rejects nonfinite coefficients, unknown or repeated observables, bins
    /// outside the histogram, histograms with misbinning mitigation, and invalid
    /// numerical contributions.
    pub fn prepare_sample_with_direct_fills<Scalar: ObservableScalar>(
        &mut self,
        event_groups: &[EventGroup<Scalar>],
        direct_fills: &[DirectHistogramFill<Scalar>],
        coefficient: &Scalar,
    ) -> StdResult<ObservableSample, ObservableAccumulationError> {
        if !coefficient.is_finite() {
            return Err(ObservableAccumulationError::NonFiniteCoefficient);
        }
        let compiled = &self.definition.compiled;
        let mut direct = vec![None; compiled.histograms.len()];
        for fill in direct_fills {
            let index = compiled
                .histograms
                .keys()
                .position(|name| name == &fill.observable)
                .ok_or_else(|| ObservableError::UnknownObservable(fill.observable.clone()))?;
            if direct[index].replace(fill).is_some() {
                return Err(ObservableError::InvalidContribution(format!(
                    "observable '{}' has more than one direct fill",
                    fill.observable
                ))
                .into());
            }
        }
        let prepared_groups: PreparedEventGroupList<'_, Scalar> = if coefficient
            == &coefficient.zero()
        {
            Vec::new()
        } else {
            event_groups
                .iter()
                .map(|group| {
                    group
                        .iter()
                        .map(|event| {
                            let mut prepared = PreparedEvent::new(event, compiled.clustering.len());
                            for &handle in &compiled.handles {
                                compiled.clustering.prepare_event(&mut prepared, handle);
                            }
                            prepared
                        })
                        .collect()
                })
                .collect()
        };
        let histograms = compiled
            .histograms
            .values()
            .zip(&mut self.scratch)
            .zip(direct)
            .enumerate()
            .map(|(index, ((observable, scratch), direct))| match direct {
                Some(fill) => {
                    HistogramScratch::process_direct(observable, fill, coefficient, index)
                }
                None => Ok(scratch.process(observable, &prepared_groups, coefficient, index)),
            })
            .filter(|histogram| match histogram {
                Ok(histogram) => {
                    !histogram.bins.is_empty()
                        || histogram.statistics.nan_value_count != 0
                        || histogram.statistics.mitigated_cluster_count != 0
                }
                Err(_) => true,
            })
            .collect::<Result<Vec<_>>>()?;
        if histograms
            .iter()
            .flat_map(|histogram| &histogram.bins)
            .any(|bin| !bin.weight.is_finite())
        {
            return Err(ObservableError::InvalidMoments.into());
        }
        Ok(ObservableSample {
            version: PROTOCOL_VERSION,
            definition_id: self.definition.id(),
            histograms,
        })
    }

    /// Accumulate a draw into worker-local sparse sufficient statistics.
    /// See [`ObservableBundleDefinition`] for draining and merging a batch.
    ///
    /// # Errors
    /// Propagates invalid coefficients, contributions and statistical overflow.
    pub fn accumulate_sample<Scalar: ObservableScalar>(
        &mut self,
        event_groups: &[EventGroup<Scalar>],
        coefficient: &Scalar,
    ) -> StdResult<(), ObservableAccumulationError> {
        let sample = self.prepare_sample(event_groups, coefficient)?;
        self.accumulate_contribution(&sample)?;
        Ok(())
    }

    /// Reduce an already prepared sample without recalculating quantities or mitigation.
    /// See [`ObservableSample`] for preparing such a sample.
    ///
    /// # Errors
    /// Rejects incompatible definitions and invalid contribution data.
    pub fn accumulate_contribution(&mut self, sample: &ObservableSample) -> Result<()> {
        let delta = self.definition.sample_delta(sample)?;
        self.merge_delta(&delta)
    }

    /// Transfer only new sparse moments and reset the worker's pending batch.
    /// Committed checkpoints are never included. See [`ObservableBundleDefinition`].
    pub fn take_delta(&mut self) -> ObservableBatchDelta {
        self.pending.take(self.definition.id())
    }

    /// Pending attempts, allowing callers to choose batch/flush boundaries explicitly.
    /// See [`Self::take_delta`].
    pub fn pending_sample_count(&self) -> usize {
        self.pending.sample_count
    }

    /// Number of occupied bin/cross/dyadic entries, for caller-controlled flush limits.
    /// It excludes small histogram-level counters and unused adaptive-storage slots.
    /// See [`Self::take_delta`].
    pub fn pending_moment_count(&self) -> usize {
        self.pending.moment_count()
    }

    /// Inspect moment payload storage, including dense spare capacity, only on
    /// request. Definitions, event scratch and tree allocator overhead are excluded.
    ///
    /// ```
    /// use feynkit_observables::ObservableBundleDefinition;
    /// let worker = ObservableBundleDefinition::default().worker();
    /// assert_eq!(worker.pending_storage_usage().occupied_moments, 0);
    /// ```
    pub fn pending_storage_usage(&self) -> ObservableStorageUsage {
        self.pending.storage_usage()
    }

    /// Reduce a compatible independent batch; retry deduplication belongs to the caller.
    /// See [`ObservableBatchDelta`] for the transport contract.
    ///
    /// # Errors
    /// Rejects incompatible or malformed deltas before changing statistics.
    pub fn merge_delta(&mut self, delta: &ObservableBatchDelta) -> Result<()> {
        self.pending
            .merge(delta, &self.definition, self.committed.as_deref())
    }

    /// Transfer another worker's pending draws, excluding its committed history.
    /// See the type-level example, or [`Self::take_delta`] for explicit transport.
    ///
    /// # Errors
    /// Rejects incompatible definitions or invalid statistics without changing
    /// either worker. Source committed history is never transferred or cleared.
    pub fn drain_pending_from(&mut self, other: &mut Self) -> Result<()> {
        if self.definition != other.definition {
            return Err(ObservableError::IncompatibleDefinition);
        }
        let delta = other.pending.snapshot(other.definition.id());
        self.merge_delta(&delta)?;
        other.pending = DeltaBuilder::default();
        Ok(())
    }

    /// Commit pending draws to the worker's retained checkpoint. See the type-level example.
    ///
    /// # Errors
    /// Rejects counter overflow or invalid merged moments, retaining both pending
    /// draws and committed statistics unchanged.
    pub fn update_results(&mut self) -> Result<()> {
        let delta = self.pending.snapshot(self.definition.id());
        if let Some(committed) = &mut self.committed {
            let accumulator = Arc::make_mut(committed);
            accumulator.merge_delta(&delta)?;
            accumulator.update_results();
        } else {
            let mut accumulator = self.definition.accumulator();
            accumulator.merge_delta(&delta)?;
            accumulator.update_results();
            self.committed = Some(Arc::new(accumulator));
        }
        self.pending = DeltaBuilder::default();
        Ok(())
    }

    /// Borrow committed statistics when no draws are pending, otherwise materialize
    /// one independent receiver containing both committed and pending moments.
    /// This never flushes or drains the worker. Use its `snapshot_view()` to serialize
    /// without constructing another owned histogram snapshot.
    ///
    /// ```
    /// use feynkit_observables::ObservableBundleDefinition;
    /// let mut worker = ObservableBundleDefinition::default().worker();
    /// worker.update_results()?;
    /// let receiver = worker.accumulator_view()?;
    /// assert_eq!(serde_json::to_value(receiver.snapshot_view())?,
    ///     serde_json::to_value(worker.snapshot_bundle()?)?);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Reports counter overflow or invalid combined moments without changing the worker.
    pub fn accumulator_view(&self) -> Result<Cow<'_, ObservableAccumulatorBundle>> {
        if self.pending.sample_count == 0
            && let Some(committed) = self.committed.as_deref()
        {
            return Ok(Cow::Borrowed(committed));
        }
        let mut accumulator = self
            .committed
            .as_deref()
            .cloned()
            .unwrap_or_else(|| self.definition.accumulator());
        accumulator.merge_delta(&self.pending.snapshot(self.definition.id()))?;
        Ok(Cow::Owned(accumulator))
    }

    /// Materialize all committed and pending moments without changing either.
    /// See [`Self::accumulator_view`] for borrowed publication.
    ///
    /// # Errors
    /// Reports counter overflow or invalid combined moments without changing the worker.
    pub fn snapshot_bundle(&self) -> Result<ObservableSnapshotBundle> {
        Ok(self.accumulator_view()?.snapshot_bundle())
    }

    /// Replace retained and pending statistics with a validated full checkpoint.
    /// See the type-level example for checkpoint creation and restoration.
    ///
    /// # Errors
    /// Rejects incompatible definitions or malformed statistics without changing the worker.
    pub fn restore_snapshot_bundle(&mut self, bundle: &ObservableSnapshotBundle) -> Result<()> {
        if bundle.definition.as_ref() != Some(&self.definition) {
            return Err(ObservableError::IncompatibleDefinition);
        }
        let restored = bundle.clone().into_accumulator_bundle()?;
        self.committed = Some(Arc::new(restored));
        self.pending = DeltaBuilder::default();
        Ok(())
    }

    /// Add independent snapshot draws to retained and pending statistics.
    /// See the type-level example for snapshot reduction.
    ///
    /// # Errors
    /// Rejects incompatible or invalid snapshots without changing the worker.
    pub fn merge_snapshot(
        &mut self,
        other: &ObservableSnapshotBundle,
    ) -> StdResult<(), ObservableAccumulationError> {
        let mut combined = self
            .committed
            .as_deref()
            .cloned()
            .unwrap_or_else(|| self.definition.accumulator());
        combined.merge_delta(&self.pending.snapshot(self.definition.id()))?;
        combined.prepare_merge_snapshot(other)?.commit();
        self.committed = Some(Arc::new(combined));
        self.pending = DeltaBuilder::default();
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::HistogramBinPosition;
    use spenso::algebra::complex::Complex;

    #[test]
    fn rejected_commit_preserves_pending_draws_and_committed_statistics() {
        let settings: EventProcessingSettings = serde_json::from_str(
            r#"{
            "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
            "observables": {"x": {"quantity": "x", "x_min": 0.0, "x_max": 1.0, "n_bins": 1}}
        }"#,
        )
        .unwrap();
        let mut worker = EventProcessingRuntime::from_settings(&settings).unwrap();
        worker.accumulate_sample::<f64>(&[], &1.0).unwrap();
        worker.update_results().unwrap();
        let before_committed = worker.committed.as_ref().unwrap().snapshot_bundle();
        worker.pending.sample_count = usize::MAX;
        let before_pending = worker.pending.snapshot(worker.definition.id());
        assert!(matches!(
            worker.accumulator_view(),
            Err(ObservableError::InvalidContribution(message)) if message == "sample count overflow"
        ));
        assert!(matches!(
            worker.snapshot_bundle(),
            Err(ObservableError::InvalidContribution(message)) if message == "sample count overflow"
        ));
        assert!(matches!(
            worker.update_results(),
            Err(ObservableError::InvalidContribution(message)) if message == "sample count overflow"
        ));
        assert_eq!(
            worker.pending.snapshot(worker.definition.id()),
            before_pending
        );
        assert_eq!(
            worker.committed.as_ref().unwrap().snapshot_bundle(),
            before_committed
        );
    }

    /// Direct fill bins are validated even when a zero coefficient fills nothing.
    #[test]
    fn direct_fill_bins_are_validated_at_a_zero_coefficient() {
        let settings: EventProcessingSettings = serde_json::from_str(
            r#"{
            "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
            "observables": {"x": {"quantity": "x", "x_min": 0.0, "x_max": 2.0, "n_bins": 2}}
        }"#,
        )
        .unwrap();
        let mut worker = EventProcessingRuntime::from_settings(&settings).unwrap();
        let fill = |index| DirectHistogramFill {
            observable: "x".to_owned(),
            bins: vec![(HistogramBinPosition::InRange(index), Complex::new(0.5, 0.0))],
        };
        for coefficient in [0.0, 1.0] {
            let error = worker
                .prepare_sample_with_direct_fills::<f64>(&[], &[fill(2)], &coefficient)
                .unwrap_err();
            assert!(error.to_string().contains("targets bin 2 of 2"), "{error}");
            let sample = worker
                .prepare_sample_with_direct_fills::<f64>(&[], &[fill(1)], &coefficient)
                .unwrap();
            let filled = sample
                .histograms
                .first()
                .map_or(0, |histogram| histogram.bins.len());
            assert_eq!(filled, usize::from(coefficient != 0.0));
        }
    }
}
