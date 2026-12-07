//! Worker-local evaluation with adaptive pending storage and sparse batch transport.

use crate::definition::PROTOCOL_VERSION;
use crate::events::{PreparedEvent, PreparedEventGroupList};
use crate::processing::HistogramScratch;
use crate::sparse::DeltaBuilder;
use crate::{
    Event, EventGroupList, EventProcessingSettings, HistogramProcessInfo,
    ObservableAccumulationError, ObservableAccumulatorBundle, ObservableBatchDelta,
    ObservableBundleDefinition, ObservableError, ObservableSample, ObservableScalar,
    ObservableSnapshotBundle, ObservableStorageUsage, Result,
};
use std::borrow::Cow;
use std::result::Result as StdResult;
use std::sync::Arc;

/// Evaluate complete samples into sparse contributions or batch deltas. Workers
/// share only immutable definitions and committed checkpoints; new statistics and
/// scratch buffers are local. See [`ObservableBundleDefinition`] for usage.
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

    pub fn from_settings(settings: &EventProcessingSettings) -> Result<Self> {
        Ok(ObservableBundleDefinition::new(settings)?.worker())
    }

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

    pub fn has_selectors(&self) -> bool {
        !self.definition.compiled.selectors.is_empty()
    }
    pub fn has_observables(&self) -> bool {
        !self.definition.compiled.histograms.is_empty()
    }

    /// Apply global selectors before retaining an event. See [`Self::prepare_sample`].
    pub fn process_event<Scalar: ObservableScalar>(&mut self, event: &Event<Scalar>) -> bool {
        let compiled = &self.definition.compiled;
        let mut prepared = PreparedEvent::new(event, compiled.clustering.len());
        compiled
            .selectors
            .iter()
            .all(|selector| selector.passes_event(&mut prepared, &compiled.clustering))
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
        event_groups: &EventGroupList<Scalar>,
        coefficient: &Scalar,
    ) -> StdResult<ObservableSample, ObservableAccumulationError> {
        if !coefficient.is_finite() {
            return Err(ObservableAccumulationError::NonFiniteCoefficient);
        }
        let compiled = &self.definition.compiled;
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
            .enumerate()
            .map(|(index, (observable, scratch))| {
                scratch.process(
                    observable,
                    &prepared_groups,
                    coefficient,
                    &compiled.clustering,
                    index,
                )
            })
            .filter(|histogram| {
                !histogram.bins.is_empty()
                    || histogram.statistics.nan_value_count != 0
                    || histogram.statistics.mitigated_pair_count != 0
            })
            .collect::<Vec<_>>();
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
        event_groups: &EventGroupList<Scalar>,
        coefficient: &Scalar,
    ) -> StdResult<(), ObservableAccumulationError> {
        let sample = self.prepare_sample(event_groups, coefficient)?;
        self.accumulate_contribution(&sample)?;
        Ok(())
    }

    /// Reduce an already prepared sample without recalculating quantities or smoothing.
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

    pub fn merge_samples(&mut self, other: &mut Self) -> Result<()> {
        if self.definition != other.definition {
            return Err(ObservableError::IncompatibleDefinition);
        }
        let delta = other.take_delta();
        if let Err(error) = self.merge_delta(&delta) {
            other.merge_delta(&delta)?;
            return Err(error);
        }
        Ok(())
    }

    pub fn update_results(&mut self, _iteration: usize) {
        let delta = self.take_delta();
        let committed = self
            .committed
            .get_or_insert_with(|| Arc::new(self.definition.accumulator()));
        let accumulator = Arc::make_mut(committed);
        accumulator
            .merge_delta(&delta)
            .expect("internally generated statistics match their immutable definition");
        accumulator.update_results();
    }

    pub fn cleared_observable_clone(&self) -> Self {
        self.definition.worker()
    }

    /// Borrow committed statistics when no draws are pending, otherwise materialize
    /// one independent receiver containing both committed and pending moments.
    /// This never flushes or drains the worker. Use its `snapshot_view()` to serialize
    /// without constructing another owned histogram snapshot.
    ///
    /// ```
    /// use feynkit_observables::ObservableBundleDefinition;
    /// let mut worker = ObservableBundleDefinition::default().worker();
    /// worker.update_results(0);
    /// let receiver = worker.accumulator_view();
    /// assert_eq!(serde_json::to_value(receiver.snapshot_view())?,
    ///     serde_json::to_value(worker.snapshot_bundle())?);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn accumulator_view(&self) -> Cow<'_, ObservableAccumulatorBundle> {
        if self.pending.sample_count == 0
            && let Some(committed) = self.committed.as_deref()
        {
            return Cow::Borrowed(committed);
        }
        let mut accumulator = self
            .committed
            .as_deref()
            .cloned()
            .unwrap_or_else(|| self.definition.accumulator());
        accumulator
            .merge_delta(&self.pending.snapshot(self.definition.id()))
            .expect("internally generated statistics match their immutable definition");
        Cow::Owned(accumulator)
    }

    pub fn snapshot_bundle(&self) -> ObservableSnapshotBundle {
        self.accumulator_view().snapshot_bundle()
    }

    pub fn restore_snapshot_bundle(&mut self, bundle: &ObservableSnapshotBundle) -> Result<()> {
        if bundle.definition.as_ref() != Some(&self.definition) {
            return Err(ObservableError::IncompatibleDefinition);
        }
        let restored = bundle.clone().into_accumulator_bundle()?;
        self.committed = Some(Arc::new(restored));
        self.pending = DeltaBuilder::default();
        Ok(())
    }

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
