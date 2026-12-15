//! GammaLoop event provenance and adapters for standalone observable processing.

use crate::model::{Model, ParticleGammaLoopExt};
use crate::settings::RuntimeSettings;
use crate::utils::{F, FloatLike};
use eyre::Result;
use feynkit_observables::Event as ObservableEvent;
use feynkit_observables::EventProcessingRuntime as ObservableRuntime;
use std::borrow::Cow;
use std::result::Result as StdResult;

pub mod events;
mod native;
pub use events::{
    AdditionalWeightKey, CutInfo, Event, EventGroup, EventGroupList, GenericAdditionalWeightInfo,
    GenericEvent, GenericEventGroup, GenericEventGroupList,
    GenericThresholdCountertermComponentWeight, GenericThresholdCountertermEventInfo,
    ThresholdCountertermComponentOccurrence,
};
pub use feynkit_observables::{
    CenteredMoment, ContinuousHistogramConfig, ContinuousHistogramSettings,
    CountRangeSelectorSettings, CovarianceMode, DirectHistogramFill, DiscreteBinDomainSettings,
    DiscreteBinLabelsSettings, DiscreteBinOrdering, DiscreteHistogramSettings,
    DiscreteRangeSelectorSettings, EntrySelection, EventClassifier, EventProcessingSettings,
    FilterQuantity, HistogramAccumulatorState, HistogramBinPosition, HistogramBinSnapshot,
    HistogramDefinition, HistogramEstimator, HistogramMedianPosition, HistogramProcessInfo,
    HistogramSettings, HistogramSnapshot, HistogramSnapshotKind, HistogramStatisticalStatus,
    HistogramStatisticsSnapshot, IndependentEstimate, IndependentEstimateAccumulator,
    IndependentEstimateContribution, IndependentEstimateLayout, JetAlgorithm, JetClustering,
    JetClusteringSettings, JetQuantitySettings, MomentBasisSettings, ObservableAccumulationError,
    ObservableAccumulatorBundle, ObservableBatchDelta, ObservableBinAccumulator,
    ObservableBinEntry, ObservableBundleDefinition, ObservableDefinitionId, ObservableError,
    ObservableFileFormat, ObservableHistogramStatistics, ObservableMemoryEstimate, ObservablePhase,
    ObservableSample, ObservableSettings, ObservableSnapshotBundle, ObservableValueTransform,
    ObservablesSettings, PairQuantity, PairingMode, ParticleQuantitySettings,
    PreparedObservableMerge, QuantitiesSettings, QuantityComputation, QuantityComputationSettings,
    QuantityOrder, QuantityOrdering, QuantitySettings, RebinningDescriptor,
    SelectorDefinitionSettings, SelectorReduction, SelectorSettings, SelectorsSettings,
    UncertaintyStatus, ValueRangeSelectorSettings,
};
pub use native::SmoothObservableBins;
pub(crate) use native::{NativeObservableInputs, RetainNativeObservables};

/// Application adapter: resolves model defaults and translates diagnostic events.
///
/// ```
/// use gammalooprs::observables::{EventProcessingRuntime, GenericEvent};
/// use gammalooprs::settings::RuntimeSettings;
/// use gammalooprs::utils::F;
/// let mut worker = EventProcessingRuntime::from_settings(&RuntimeSettings::default())?;
/// assert!(worker.process_event(&GenericEvent::<f64>::default())?);
/// worker.accumulate_sample::<f64>(&[], &F(1.0))?;
/// let mut other = EventProcessingRuntime::from(worker.definition());
/// other.accumulate_sample::<f64>(&[], &F(1.0))?;
/// worker.drain_pending_from(&mut other)?;
/// worker.update_results()?;
/// let snapshot = worker.snapshot_bundle()?;
/// let mut restored = EventProcessingRuntime::from(worker.definition());
/// restored.restore_snapshot_bundle(&snapshot)?;
/// assert_eq!(restored.snapshot_bundle()?, snapshot);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, Default)]
pub struct EventProcessingRuntime {
    inner: ObservableRuntime,
}

impl From<&ObservableBundleDefinition> for EventProcessingRuntime {
    fn from(definition: &ObservableBundleDefinition) -> Self {
        Self {
            inner: definition.worker(),
        }
    }
}

impl EventProcessingRuntime {
    /// Resolve settings without model-dependent defaults; see the type-level example.
    ///
    /// # Errors
    /// Rejects invalid quantities, selectors, or histogram definitions.
    pub fn from_settings(settings: &RuntimeSettings) -> Result<Self> {
        Self::from_settings_inner(settings, None, None)
    }

    /// Resolve model-dependent jet defaults; see the type-level worker example.
    ///
    /// # Errors
    /// Propagates model resolution and observable definition errors.
    pub fn from_settings_with_model(settings: &RuntimeSettings, model: &Model) -> Result<Self> {
        Self::from_settings_inner(settings, Some(model), None)
    }

    /// Resolve definitions and process-dependent discrete domains.
    /// See the type-level example for subsequent worker operations.
    ///
    /// # Errors
    /// Propagates model resolution, domain and observable definition errors.
    pub fn from_settings_with_model_and_process_info(
        settings: &RuntimeSettings,
        model: &Model,
        process_info: &HistogramProcessInfo,
    ) -> Result<Self> {
        Self::from_settings_inner(settings, Some(model), Some(process_info))
    }

    fn from_settings_inner(
        settings: &RuntimeSettings,
        model: Option<&Model>,
        process_info: Option<&HistogramProcessInfo>,
    ) -> Result<Self> {
        let needs_default_pdgs = settings.selectors.values().map(|selector| &selector.quantity)
            .chain(settings.observables.values().map(|observable| &observable.quantity))
            .any(|name| matches!(settings.quantities.get(name), Some(QuantitySettings::Jet(quantity)) if quantity.clustering.clustered_pdgs.is_none()));
        let default_pdgs = model
            .filter(|_| needs_default_pdgs)
            .map(default_clustered_pdgs)
            .transpose()?;
        let definitions = EventProcessingSettings {
            quantities: settings.quantities.clone(),
            selectors: settings.selectors.clone(),
            observables: settings.observables.clone(),
        };
        Ok(Self {
            inner: ObservableRuntime::from_settings_with_context(
                &definitions,
                default_pdgs.as_deref(),
                process_info,
            )?,
        })
    }

    /// Apply configured selectors without changing the diagnostic event.
    /// See [`Self::prepare_sample`] for the independent observable accumulation path.
    ///
    /// # Errors
    /// When selectors are configured, rejects events with mismatched momentum
    /// and particle-identity lengths.
    pub fn process_event<Scalar: FloatLike>(
        &mut self,
        event: &GenericEvent<Scalar>,
    ) -> StdResult<bool, ObservableError> {
        Ok(!self.inner.has_selectors() || self.inner.process_event(&event.to_observable_event()?))
    }

    /// Classify a converted event before its final weight is known, reusing clustering
    /// across named observables without changing accumulated statistics.
    ///
    /// ```
    /// use gammalooprs::observables::{EventProcessingRuntime, GenericEvent, ObservableError};
    /// use gammalooprs::settings::RuntimeSettings;
    /// let runtime = EventProcessingRuntime::from_settings(&RuntimeSettings::default())?;
    /// let event = GenericEvent::<f64>::default().to_observable_event()?;
    /// let mut classifier = runtime.event_classifier(&event);
    /// assert!(matches!(classifier.classify("missing"), Err(ObservableError::UnknownObservable(_))));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn event_classifier<'event, Scalar: FloatLike>(
        &'event self,
        event: &'event ObservableEvent<F<Scalar>>,
    ) -> EventClassifier<'event, F<Scalar>> {
        self.inner.event_classifier(event)
    }

    /// Accumulate the full retained graph-group list as one statistical sample.
    /// See the type-level example for independent worker reduction.
    ///
    /// # Errors
    /// Rejects malformed events, nonfinite coefficients, and invalid moments.
    pub fn accumulate_sample<Scalar: FloatLike>(
        &mut self,
        event_groups: &[GenericEventGroup<Scalar>],
        coefficient: &F<Scalar>,
    ) -> StdResult<(), ObservableAccumulationError> {
        let sample = self.prepare_sample(event_groups, coefficient)?;
        Ok(self.inner.accumulate_contribution(&sample)?)
    }

    /// Convert retained diagnostic events into a sparse contribution without
    /// forming moments. Combine disjoint complete groups from one draw with
    /// `definition().combine_same_draw(...)` before accumulating the result.
    ///
    /// # Errors
    /// Rejects nonfinite coefficients and invalid observable contributions.
    pub fn prepare_sample<Scalar: FloatLike>(
        &mut self,
        event_groups: &[GenericEventGroup<Scalar>],
        coefficient: &F<Scalar>,
    ) -> StdResult<ObservableSample, ObservableAccumulationError> {
        self.prepare_sample_with_direct_fills(event_groups, &[], coefficient)
    }

    /// Convert events like [`Self::prepare_sample`], except that each histogram
    /// named by a direct fill takes its bins from that fill instead of the events.
    ///
    /// ```
    /// use gammalooprs::observables::{DirectHistogramFill, EventProcessingRuntime,
    ///     HistogramBinPosition};
    /// use gammalooprs::settings::RuntimeSettings;
    /// use gammalooprs::utils::F;
    /// use spenso::algebra::complex::Complex;
    /// let mut worker = EventProcessingRuntime::from_settings(&RuntimeSettings::default())?;
    /// let fill = DirectHistogramFill {
    ///     observable: "missing".to_owned(),
    ///     bins: vec![(HistogramBinPosition::InRange(0), Complex::new(F(1.0), F(0.0)))],
    /// };
    /// assert!(worker.prepare_sample_with_direct_fills::<f64>(&[], &[fill], &F(1.0)).is_err());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Rejects nonfinite coefficients, malformed events, unknown or repeated
    /// direct fills, and invalid observable contributions.
    pub fn prepare_sample_with_direct_fills<Scalar: FloatLike>(
        &mut self,
        event_groups: &[GenericEventGroup<Scalar>],
        direct_fills: &[DirectHistogramFill<F<Scalar>>],
        coefficient: &F<Scalar>,
    ) -> StdResult<ObservableSample, ObservableAccumulationError> {
        if !coefficient.0.is_finite() {
            return Err(ObservableAccumulationError::NonFiniteCoefficient);
        }
        let groups = if !self.inner.has_observables() || coefficient == &coefficient.zero() {
            Vec::new()
        } else {
            event_groups
                .iter()
                .map(|group| {
                    group
                        .iter()
                        .map(GenericEvent::to_observable_event)
                        .collect::<StdResult<Vec<_>, _>>()
                })
                .collect::<StdResult<Vec<_>, _>>()?
        };
        self.inner
            .prepare_sample_with_direct_fills(&groups, direct_fills, coefficient)
    }

    /// Borrow the immutable program; see [`Self::prepare_sample`] for its use.
    pub fn definition(&self) -> &ObservableBundleDefinition {
        self.inner.definition()
    }

    /// Whether selector processing is configured; see [`Self::process_event`].
    pub fn has_selectors(&self) -> bool {
        self.inner.has_selectors()
    }

    /// Whether histogram processing is configured; see [`Self::accumulate_sample`].
    pub fn has_observables(&self) -> bool {
        self.inner.has_observables()
    }

    /// Drain pending draws for independent receiving; see [`Self::accumulate_sample`].
    pub fn take_delta(&mut self) -> ObservableBatchDelta {
        self.inner.take_delta()
    }

    pub(crate) fn pending_sample_count(&self) -> usize {
        self.inner.pending_sample_count()
    }

    /// Accumulate a validated same-draw contribution; see [`Self::prepare_sample`].
    ///
    /// # Errors
    /// Rejects incompatible definitions, invalid moments, and counter overflow.
    pub fn accumulate_contribution(
        &mut self,
        sample: &ObservableSample,
    ) -> StdResult<(), ObservableError> {
        self.inner.accumulate_contribution(sample)
    }

    /// Receive an independent batch; see [`Self::take_delta`] for production.
    ///
    /// # Errors
    /// Rejects incompatible definitions, invalid moments, and counter overflow.
    pub fn merge_delta(&mut self, delta: &ObservableBatchDelta) -> StdResult<(), ObservableError> {
        self.inner.merge_delta(delta)
    }

    /// Merge independent pending draws, leaving committed history untouched.
    /// See [`Self::take_delta`] for the equivalent transport boundary.
    ///
    /// # Errors
    /// Rejects incompatible definitions or invalid moments.
    pub fn drain_pending_from(&mut self, other: &mut Self) -> StdResult<(), ObservableError> {
        self.inner.drain_pending_from(&mut other.inner)
    }

    /// Commit pending draws; see [`Self::snapshot_bundle`] for inspecting results.
    ///
    /// # Errors
    /// Rejects invalid moments or counter overflow without draining pending draws.
    pub fn update_results(&mut self) -> StdResult<(), ObservableError> {
        self.inner.update_results()
    }

    /// Borrow committed statistics, materializing only when draws remain pending.
    /// See [`ObservableRuntime::accumulator_view`] for an example.
    ///
    /// # Errors
    /// Rejects invalid pending moments or counter overflow without changing the worker.
    pub fn accumulator_view(
        &self,
    ) -> StdResult<Cow<'_, ObservableAccumulatorBundle>, ObservableError> {
        self.inner.accumulator_view()
    }

    /// Publish all completed and pending draws; see [`ObservableRuntime::snapshot_bundle`].
    ///
    /// # Errors
    /// Rejects invalid pending moments or counter overflow without changing the worker.
    pub fn snapshot_bundle(&self) -> StdResult<ObservableSnapshotBundle, ObservableError> {
        self.inner.snapshot_bundle()
    }

    /// Replace statistics from a compatible checkpoint.
    /// See [`ObservableRuntime::restore_snapshot_bundle`] for the restore contract.
    ///
    /// # Errors
    /// Rejects incompatible definitions and malformed moments.
    pub fn restore_snapshot_bundle(
        &mut self,
        bundle: &ObservableSnapshotBundle,
    ) -> StdResult<(), ObservableError> {
        self.inner.restore_snapshot_bundle(bundle)
    }

    /// Merge independent checkpoint draws; see [`ObservableRuntime::merge_snapshot`].
    ///
    /// # Errors
    /// Rejects incompatible definitions and malformed moments.
    pub fn merge_snapshot(
        &mut self,
        bundle: &ObservableSnapshotBundle,
    ) -> StdResult<(), ObservableAccumulationError> {
        self.inner.merge_snapshot(bundle)
    }
}

/// Resolve model-dependent jet defaults without evaluating an event.
/// Saved metadata records these defaults so observable definitions can be changed
/// without loading the model. See [`EventProcessingRuntime::from_settings_with_model`].
///
/// # Errors
/// Propagates failures to resolve particle masses in the effective model.
pub fn default_clustered_pdgs(model: &Model) -> Result<Vec<isize>> {
    Ok(model
        .particles()
        .iter()
        .filter(|particle| particle.is_qcd_charged())
        .map(|particle| {
            particle.has_zero_resolved_mass(model).map(|has_zero_mass| {
                has_zero_mass.then(|| {
                    particle
                        .pdg_code
                        .try_into()
                        .expect("PDG code must fit in an isize")
                })
            })
        })
        .collect::<Result<Vec<_>>>()?
        .into_iter()
        .flatten()
        .collect())
}
