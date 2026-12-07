//! GammaLoop event provenance and adapters for standalone observable processing.

use crate::model::{Model, ParticleGammaLoopExt};
use crate::settings::RuntimeSettings;
use crate::utils::{F, FloatLike};
use eyre::Result;
use feynkit_observables::EventProcessingRuntime as ObservableRuntime;
use feynkit_observables::EventProcessingSettings;
use std::ops::{Deref, DerefMut};
use std::result::Result as StdResult;

pub mod events;
pub use events::{
    AdditionalWeightKey, CutInfo, Event, EventGroup, EventGroupList, GenericAdditionalWeightInfo,
    GenericEvent, GenericEventGroup, GenericEventGroupList,
    GenericThresholdCountertermComponentWeight, GenericThresholdCountertermEventInfo,
    ThresholdCountertermComponentOccurrence,
};
pub use feynkit_observables::{
    ContinuousHistogramSettings, CountRangeSelectorSettings, CovarianceMode,
    DiscreteBinDomainSettings, DiscreteBinLabelsSettings, DiscreteBinOrdering,
    DiscreteHistogramSettings, DiscreteRangeSelectorSettings, EntrySelection, FilterQuantity,
    HistogramAccumulatorState, HistogramBinSnapshot, HistogramEstimator, HistogramMedianPosition,
    HistogramProcessInfo, HistogramSettings, HistogramSnapshot, HistogramSnapshotKind,
    HistogramStatisticalStatus, HistogramStatisticsSnapshot, IndependentEstimate,
    IndependentEstimateAccumulator, IndependentEstimateContribution, IndependentEstimateLayout,
    JetAlgorithm, JetClustering, JetClusteringSettings, JetQuantitySettings, LocalSmoothing,
    ObservableAccumulationError, ObservableAccumulatorBundle, ObservableBatchDelta,
    ObservableBinAccumulator, ObservableBundleDefinition, ObservableError, ObservableFileFormat,
    ObservableHistogramStatistics, ObservableMemoryEstimate, ObservablePhase, ObservableSample,
    ObservableSettings, ObservableSnapshotBundle, ObservableValueTransform, ObservablesSettings,
    PairQuantity, PairingMode, ParticleQuantitySettings, PreparedObservableMerge,
    QuantitiesSettings, QuantityComputation, QuantityComputationSettings, QuantityOrder,
    QuantityOrdering, QuantitySettings, RebinningDescriptor, SelectorDefinitionSettings,
    SelectorReduction, SelectorSettings, SelectorsSettings, UncertaintyStatus,
    ValueRangeSelectorSettings,
};

/// Application adapter: resolves model defaults and translates diagnostic events.
#[derive(Clone, Default)]
pub struct EventProcessingRuntime {
    inner: ObservableRuntime,
}

impl Deref for EventProcessingRuntime {
    type Target = ObservableRuntime;
    fn deref(&self) -> &Self::Target {
        &self.inner
    }
}

impl DerefMut for EventProcessingRuntime {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.inner
    }
}

impl EventProcessingRuntime {
    pub fn from_settings(settings: &RuntimeSettings) -> Result<Self> {
        Self::from_settings_inner(settings, None, None)
    }

    pub fn from_settings_with_model(settings: &RuntimeSettings, model: &Model) -> Result<Self> {
        Self::from_settings_inner(settings, Some(model), None)
    }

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

    pub fn process_event<Scalar: FloatLike>(&mut self, event: &mut GenericEvent<Scalar>) -> bool {
        !self.inner.has_selectors() || self.inner.process_event(&event.to_observable_event())
    }

    pub(crate) fn process_event_for_selectors<Scalar: FloatLike>(
        &mut self,
        event: &mut GenericEvent<Scalar>,
    ) -> bool {
        self.process_event(event)
    }

    /// Accumulate the full retained graph-group list as one statistical sample.
    pub fn accumulate_sample<Scalar: FloatLike>(
        &mut self,
        event_groups: &GenericEventGroupList<Scalar>,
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
        event_groups: &GenericEventGroupList<Scalar>,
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
                        .collect()
                })
                .collect()
        };
        self.inner.prepare_sample(&groups, coefficient)
    }

    pub fn cleared_observable_clone(&self) -> Self {
        Self {
            inner: self.inner.cleared_observable_clone(),
        }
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
