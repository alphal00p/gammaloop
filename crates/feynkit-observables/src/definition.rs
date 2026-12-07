//! Immutable compiled definitions shared by sparse workers and dense accumulators.

use crate::clustering_registry::CompiledClusteringRegistry;
use crate::correlations::HistogramCorrelations;
use crate::processing::HistogramObservable;
use crate::selectors::ConfiguredSelector;
use crate::{
    CovarianceMode, DiscreteBinOrdering, EventProcessingRuntime, EventProcessingSettings,
    HistogramAccumulatorState, HistogramEstimator, HistogramProcessInfo, HistogramSnapshot,
    HistogramSnapshotKind, LocalSmoothing, ObservableAccumulatorBundle, ObservableError,
    ObservablePhase, ObservableValueTransform, Result,
};
use bincode::config;
use bincode::serde as bincode_serde;
use schemars::{JsonSchema, Schema, SchemaGenerator};
use serde::de::Error as DeserializeError;
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use std::borrow::Cow;
use std::collections::BTreeMap;
use std::result::Result as StdResult;
use std::sync::Arc;

pub(crate) const PROTOCOL_VERSION: u32 = 1;

/// Stable identity of the resolved observable program and its statistical policy.
/// See [`ObservableBundleDefinition::worker`] for the worker/accumulator boundary.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct ObservableDefinitionId(pub(crate) [u8; 32]);

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub(crate) struct DefinitionSource {
    pub(crate) version: u32,
    pub(crate) settings: EventProcessingSettings,
    pub(crate) default_clustered_pdgs: Option<Vec<isize>>,
    pub(crate) process_info: Option<HistogramProcessInfo>,
}

#[derive(Debug, Serialize)]
pub(crate) struct CompiledBundle {
    pub(crate) clustering: CompiledClusteringRegistry,
    pub(crate) handles: Vec<usize>,
    pub(crate) selectors: Vec<ConfiguredSelector>,
    pub(crate) histograms: BTreeMap<String, HistogramObservable>,
}

/// A serializable definition, without bin statistics or covariance allocations.
/// Clones share the immutable compiled program. Serialization carries the source
/// definitions and resolved application context; deserialization recompiles it.
///
/// ```
/// use feynkit_observables::{EventProcessingSettings, ObservableBundleDefinition};
/// let definition = ObservableBundleDefinition::new(&EventProcessingSettings::default())?;
/// let mut worker = definition.worker();
/// let mut accumulator = definition.accumulator();
/// worker.accumulate_sample(&Vec::new(), &1.0_f64)?;
/// accumulator.merge_delta(&worker.take_delta())?;
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone)]
pub struct ObservableBundleDefinition {
    pub(crate) compiled: Arc<CompiledBundle>,
    pub(crate) source: Arc<DefinitionSource>,
    pub(crate) id: ObservableDefinitionId,
}

impl ObservableBundleDefinition {
    /// Compile producer-independent definitions. See the type-level example.
    ///
    /// # Errors
    /// Rejects invalid quantities, selectors, histogram layouts, or unresolved defaults.
    pub fn new(settings: &EventProcessingSettings) -> Result<Self> {
        Self::with_context(settings, None, None)
    }

    /// Compile with explicit jet defaults and process-dependent categorical domains.
    /// See [`Self::new`] for the context-free counterpart.
    ///
    /// # Errors
    /// Returns definition validation errors before any statistical storage is allocated.
    pub fn with_context(
        settings: &EventProcessingSettings,
        default_clustered_pdgs: Option<&[isize]>,
        process_info: Option<&HistogramProcessInfo>,
    ) -> Result<Self> {
        let mut clustering = CompiledClusteringRegistry::default();
        let selectors_by_name = settings
            .selectors
            .iter()
            .map(|(name, selector)| {
                Ok((
                    name.clone(),
                    ConfiguredSelector::new(
                        selector,
                        &settings.quantities,
                        &mut clustering,
                        default_clustered_pdgs,
                    )?,
                ))
            })
            .collect::<Result<BTreeMap<_, _>>>()?;
        let selectors = settings
            .selectors
            .iter()
            .filter(|(_, selector)| selector.active)
            .map(|(name, _)| selectors_by_name[name].clone())
            .collect();
        let mut handles = Vec::new();
        let histograms = settings
            .observables
            .iter()
            .map(|(name, observable)| {
                let histogram = HistogramObservable::from_settings(
                    name,
                    observable,
                    &settings.quantities,
                    &settings.selectors,
                    &selectors_by_name,
                    process_info,
                    &mut clustering,
                    default_clustered_pdgs,
                )?;
                for handle in histogram.required_clustering_handles() {
                    if !handles.contains(&handle) {
                        handles.push(handle);
                    }
                }
                Ok((name.clone(), histogram))
            })
            .collect::<Result<_>>()?;
        let compiled = CompiledBundle {
            clustering,
            handles,
            selectors,
            histograms,
        };
        let bytes =
            bincode_serde::encode_to_vec((PROTOCOL_VERSION, &compiled), config::standard())?;
        let id = ObservableDefinitionId(*blake3::hash(&bytes).as_bytes());
        Ok(Self {
            id,
            compiled: Arc::new(compiled),
            source: Arc::new(DefinitionSource {
                version: PROTOCOL_VERSION,
                settings: settings.clone(),
                default_clustered_pdgs: default_clustered_pdgs.map(<[isize]>::to_vec),
                process_info: process_info.cloned(),
            }),
        })
    }

    /// Identity used to reject contributions from a different resolved program.
    /// See [`Self::worker`] for usage of the associated definition.
    pub fn id(&self) -> ObservableDefinitionId {
        self.id
    }

    /// Inspect resolved layouts without allocating statistics. Enumeration order is
    /// exactly the observable-index order used by sparse payloads.
    /// See the type-level example for constructing this definition.
    pub fn histograms(&self) -> impl ExactSizeIterator<Item = (&str, &HistogramDefinition)> {
        self.compiled
            .histograms
            .iter()
            .map(|(name, histogram)| (name.as_str(), &histogram.histogram))
    }

    /// Create a worker with empty sparse statistics and independent scratch buffers.
    /// No full bin or covariance arrays are allocated. See the type-level example.
    pub fn worker(&self) -> EventProcessingRuntime {
        EventProcessingRuntime::from_definition(self.clone())
    }

    /// Instantiate the persistent receiving accumulator. See the type-level example.
    pub fn accumulator(&self) -> ObservableAccumulatorBundle {
        ObservableAccumulatorBundle {
            definition: Some(self.clone()),
            histograms: self
                .compiled
                .histograms
                .iter()
                .map(|(name, histogram)| (name.clone(), histogram.histogram.accumulator()))
                .collect(),
        }
    }
}

impl Default for ObservableBundleDefinition {
    fn default() -> Self {
        Self::new(&EventProcessingSettings::default())
            .expect("empty observable definitions are valid")
    }
}

impl PartialEq for ObservableBundleDefinition {
    fn eq(&self, other: &Self) -> bool {
        self.id == other.id
    }
}
impl Eq for ObservableBundleDefinition {}

impl Serialize for ObservableBundleDefinition {
    fn serialize<Output: Serializer>(
        &self,
        serializer: Output,
    ) -> StdResult<Output::Ok, Output::Error> {
        self.source.serialize(serializer)
    }
}
impl<'de> Deserialize<'de> for ObservableBundleDefinition {
    fn deserialize<Input: Deserializer<'de>>(deserializer: Input) -> StdResult<Self, Input::Error> {
        let source = DefinitionSource::deserialize(deserializer)?;
        if source.version != PROTOCOL_VERSION {
            return Err(Input::Error::custom(
                "unsupported observable definition version",
            ));
        }
        Self::with_context(
            &source.settings,
            source.default_clustered_pdgs.as_deref(),
            source.process_info.as_ref(),
        )
        .map_err(Input::Error::custom)
    }
}

impl JsonSchema for ObservableBundleDefinition {
    fn schema_name() -> Cow<'static, str> {
        "ObservableBundleDefinition".into()
    }
    fn json_schema(generator: &mut SchemaGenerator) -> Schema {
        DefinitionSource::json_schema(generator)
    }
}

/// Resolved histogram layout and policy, borrowed through
/// [`ObservableBundleDefinition::histograms`]. Cloning or editing this metadata
/// does not change the compiled program; change settings and recompile instead.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct HistogramDefinition {
    pub kind: HistogramSnapshotKind,
    pub title: String,
    pub type_description: String,
    pub phase: ObservablePhase,
    pub value_transform: ObservableValueTransform,
    pub supports_misbinning_mitigation: bool,
    pub x_min: f64,
    pub x_max: f64,
    pub n_bins: usize,
    pub log_x_axis: bool,
    pub log_y_axis: bool,
    pub discrete_min_bin_id: Option<isize>,
    pub discrete_ordering: Option<DiscreteBinOrdering>,
    pub bin_labels: Vec<Option<String>>,
    pub covariance: CovarianceMode,
    pub estimator: HistogramEstimator,
}

impl HistogramDefinition {
    pub(crate) fn matches_snapshot(&self, snapshot: &HistogramSnapshot) -> bool {
        if self.kind != snapshot.kind
            || self.n_bins != snapshot.bins.len()
            || self.phase != snapshot.phase
            || self.value_transform != snapshot.value_transform
            || self.discrete_min_bin_id != snapshot.discrete_min_bin_id
            || self.covariance != snapshot.correlations.mode
            || !self
                .estimator
                .same_definition(snapshot.correlations.estimator)
            || snapshot.correlations.rebinned
            || snapshot.correlations.original_bin_count != self.n_bins
        {
            return false;
        }
        match self.kind {
            HistogramSnapshotKind::Continuous => {
                snapshot.x_min == Some(self.x_min)
                    && snapshot.x_max == Some(self.x_max)
                    && snapshot.bins.iter().enumerate().all(|(index, bin)| {
                        let min = (self.x_max - self.x_min) * index as f64 / self.n_bins as f64
                            + self.x_min;
                        let max = (self.x_max - self.x_min) * (index + 1) as f64
                            / self.n_bins as f64
                            + self.x_min;
                        bin.x_min == Some(min) && bin.x_max == Some(max) && bin.bin_id.is_none()
                    })
            }
            HistogramSnapshotKind::Discrete => {
                let Some(minimum) = self.discrete_min_bin_id else {
                    return false;
                };
                let mut seen = vec![false; self.n_bins];
                for bin in &snapshot.bins {
                    let Some(index) = bin
                        .bin_id
                        .and_then(|id| id.checked_sub(minimum))
                        .and_then(|index| usize::try_from(index).ok())
                    else {
                        return false;
                    };
                    let Some(slot) = seen.get_mut(index) else {
                        return false;
                    };
                    if *slot {
                        return false;
                    }
                    *slot = true;
                }
                true
            }
        }
    }

    pub(crate) fn matches(&self, state: &HistogramAccumulatorState) -> bool {
        self.kind == state.kind
            && self.n_bins == state.bins.len()
            && (self.kind == HistogramSnapshotKind::Discrete
                || (self.x_min == state.x_min && self.x_max == state.x_max))
            && self.phase == state.phase
            && self.value_transform == state.value_transform
            && self.discrete_min_bin_id == state.discrete_min_bin_id
            && self.covariance == state.correlations.mode
            && self.estimator.same_definition(state.correlations.estimator)
            && !state.correlations.rebinned
            && state.correlations.original_bin_count == self.n_bins
    }
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn continuous(
        title: String,
        type_description: String,
        phase: ObservablePhase,
        value_transform: ObservableValueTransform,
        supports_misbinning_mitigation: bool,
        x_min: f64,
        x_max: f64,
        log_x_axis: bool,
        log_y_axis: bool,
        n_bins: usize,
    ) -> Self {
        Self {
            kind: HistogramSnapshotKind::Continuous,
            title,
            type_description,
            phase,
            value_transform,
            supports_misbinning_mitigation,
            x_min,
            x_max,
            n_bins,
            log_x_axis,
            log_y_axis,
            discrete_min_bin_id: None,
            discrete_ordering: None,
            bin_labels: Vec::new(),
            covariance: CovarianceMode::None,
            estimator: HistogramEstimator::Unmodified,
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn discrete(
        title: String,
        type_description: String,
        phase: ObservablePhase,
        value_transform: ObservableValueTransform,
        min: isize,
        max: isize,
        ordering: DiscreteBinOrdering,
        log_y_axis: bool,
        bin_labels: Vec<Option<String>>,
    ) -> Result<Self> {
        let n_bins = max
            .checked_sub(min)
            .and_then(|distance| usize::try_from(distance).ok())
            .and_then(|distance| distance.checked_add(1))
            .ok_or_else(|| {
                ObservableError::InvalidDefinition("invalid discrete bin range".into())
            })?;
        Ok(Self {
            kind: HistogramSnapshotKind::Discrete,
            title,
            type_description,
            phase,
            value_transform,
            supports_misbinning_mitigation: false,
            x_min: min as f64,
            x_max: max as f64 + 1.0,
            n_bins,
            log_x_axis: false,
            log_y_axis,
            discrete_min_bin_id: Some(min),
            discrete_ordering: Some(ordering),
            bin_labels,
            covariance: CovarianceMode::None,
            estimator: HistogramEstimator::Unmodified,
        })
    }

    pub(crate) fn configure(
        &mut self,
        covariance: CovarianceMode,
        smoothing: Option<LocalSmoothing>,
        legacy: Option<f64>,
    ) -> Result<()> {
        if self.n_bins == 0
            || self.n_bins.checked_next_power_of_two().is_none()
            || (self.kind == HistogramSnapshotKind::Continuous
                && (!self.x_min.is_finite() || !self.x_max.is_finite() || self.x_max <= self.x_min))
        {
            return Err(ObservableError::InvalidDefinition(
                "histograms require a finite increasing range and positive supported bin count"
                    .into(),
            ));
        }
        if let Some(smoothing) = smoothing {
            smoothing.validate()?;
            if self.kind == HistogramSnapshotKind::Discrete || legacy.is_some() {
                return Err(ObservableError::InvalidDefinition(
                    "local smoothing requires continuous bins without legacy mitigation".into(),
                ));
            }
        }
        self.covariance = covariance;
        self.estimator = match (smoothing, legacy) {
            (Some(smoothing), _) => HistogramEstimator::LocalSmoothing {
                lambda: smoothing.lambda,
            },
            (_, Some(max_normalized_distance)) => HistogramEstimator::LegacyMisbinning {
                max_normalized_distance,
            },
            _ => HistogramEstimator::Unmodified,
        };
        Ok(())
    }

    pub(crate) fn accumulator(&self) -> HistogramAccumulatorState {
        let mut state = match self.kind {
            HistogramSnapshotKind::Continuous => HistogramAccumulatorState::new_continuous(
                self.title.clone(),
                self.type_description.clone(),
                self.phase,
                self.value_transform,
                self.supports_misbinning_mitigation,
                self.x_min,
                self.x_max,
                self.log_x_axis,
                self.log_y_axis,
                self.n_bins,
            ),
            HistogramSnapshotKind::Discrete => HistogramAccumulatorState::new_discrete(
                self.title.clone(),
                self.type_description.clone(),
                self.phase,
                self.value_transform,
                self.discrete_min_bin_id
                    .expect("validated discrete minimum"),
                self.discrete_min_bin_id
                    .expect("validated discrete minimum")
                    + self.n_bins as isize
                    - 1,
                self.discrete_ordering.expect("validated discrete ordering"),
                self.log_y_axis,
                self.bin_labels.clone(),
            )
            .expect("validated discrete definition"),
        };
        state.correlations = HistogramCorrelations::new(self.n_bins, self.covariance);
        state.correlations.estimator = self.estimator;
        state
    }
}
