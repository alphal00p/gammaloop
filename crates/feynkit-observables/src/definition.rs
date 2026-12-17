//! Immutable compiled definitions shared by sparse workers and dense accumulators.

use crate::binning;
use crate::binning::{ContinuousBinning, HistogramBinPosition, HistogramGeometry};
use crate::clustering_registry::CompiledClusteringRegistry;
use crate::correlations::HistogramCorrelations;
use crate::processing::HistogramObservable;
use crate::selectors::ConfiguredSelector;
use crate::{
    ContinuousHistogramConfig, ContinuousHistogramSettings, CovarianceMode, DiscreteBinOrdering,
    DiscreteHistogramSettings, EventProcessingRuntime, EventProcessingSettings,
    HistogramAccumulatorState, HistogramEstimator, HistogramProcessInfo, HistogramSnapshot,
    HistogramSnapshotKind, ObservableAccumulatorBundle, ObservablePhase, ObservableValueTransform,
    Result, SmoothDualError, SmoothDualSpec,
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

pub(crate) const PROTOCOL_VERSION: u32 = 5;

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
/// Equality compares compiled-program identities, not unused source settings or context.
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
    ///
    /// ```
    /// use feynkit_observables::{EventProcessingSettings, HistogramProcessInfo, ObservableBundleDefinition};
    /// let context = HistogramProcessInfo {
    ///     graph_group_master_names: vec!["group".into()],
    ///     ..HistogramProcessInfo::default()
    /// };
    /// let definition = ObservableBundleDefinition::with_context(
    ///     &EventProcessingSettings::default(), Some(&[1, 2]), Some(&context),
    /// )?;
    /// assert_eq!(definition.process_info().unwrap().graph_group_master_names, ["group"]);
    /// assert_eq!(definition.default_clustered_pdgs(), Some([1, 2].as_slice()));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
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
                    settings,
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

    /// Source quantities, selectors, and observable settings used to compile this definition.
    /// See [`Self::rebuild`] for a typed settings update.
    pub fn settings(&self) -> &EventProcessingSettings {
        &self.source.settings
    }

    /// Application-provided jet defaults, retained across [`Self::rebuild`] calls.
    /// See [`Self::with_context`] for construction with these defaults.
    pub fn default_clustered_pdgs(&self) -> Option<&[isize]> {
        self.source.default_clustered_pdgs.as_deref()
    }

    /// Process-dependent categorical metadata used by this definition.
    /// See [`Self::rebuild`] for replacing the process context.
    pub fn process_info(&self) -> Option<&HistogramProcessInfo> {
        self.source.process_info.as_ref()
    }

    /// Compile replacement settings and process context while retaining jet defaults.
    /// The original definition and any workers or accumulators remain unchanged.
    ///
    /// # Errors
    /// Rejects invalid settings or categorical layouts, as [`Self::with_context`] does.
    ///
    /// ```
    /// use feynkit_observables::{EventProcessingSettings, ObservableBundleDefinition};
    /// let original = ObservableBundleDefinition::new(&EventProcessingSettings::default())?;
    /// let rebuilt = original.rebuild(original.settings(), original.process_info())?;
    /// assert_eq!(original.id(), rebuilt.id());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn rebuild(
        &self,
        settings: &EventProcessingSettings,
        process_info: Option<&HistogramProcessInfo>,
    ) -> Result<Self> {
        Self::with_context(settings, self.default_clustered_pdgs(), process_info)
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

    /// Whether every entry of histogram `name` is unchanged when all outgoing spatial
    /// momenta are multiplied by one common positive factor, with on-shell energies
    /// and fixed incoming momenta, or `None` for an unknown histogram. Producers use
    /// it to certify that an observable is constant along a uniform rescaling of the
    /// final state. The certificate is conservative: only direction-only quantities
    /// (`CosTheta` against a beam, pseudorapidity, `DeltaR`), counts, integrals and
    /// metadata without histogram selections are certified.
    ///
    /// ```
    /// use feynkit_observables::{EventProcessingSettings, ObservableBundleDefinition};
    /// let settings: EventProcessingSettings = serde_json::from_str(r#"{
    ///   "quantities": {
    ///     "angle": {"type": "particle", "pdgs": [6], "quantity": "CosTheta",
    ///               "computation": "moments", "moments": {"basis": "legendre", "degree": 2}},
    ///     "pt": {"type": "particle", "pdgs": [6], "quantity": "PT"}
    ///   },
    ///   "observables": {
    ///     "angle": {"quantity": "angle", "domain": {"type": "moments"}},
    ///     "pt": {"quantity": "pt", "x_min": 0.0, "x_max": 1.0, "n_bins": 2}
    ///   }
    /// }"#)?;
    /// let definition = ObservableBundleDefinition::new(&settings)?;
    /// assert_eq!(definition.histogram_is_outgoing_scale_invariant("angle"), Some(true));
    /// assert_eq!(definition.histogram_is_outgoing_scale_invariant("pt"), Some(false));
    /// assert_eq!(definition.histogram_is_outgoing_scale_invariant("missing"), None);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn histogram_is_outgoing_scale_invariant(&self, name: &str) -> Option<bool> {
        self.compiled
            .histograms
            .get(name)
            .map(HistogramObservable::is_outgoing_scale_invariant)
    }

    /// Histogram `name` as a smooth function of the outgoing momenta, for producers
    /// that need its derivatives along a path in phase space. Integrals, metadata and
    /// particle counts are [`SmoothDualSpec::Constant`]; moments of a particle
    /// quantity with every entry selected are [`SmoothDualSpec::ParticleMoments`].
    ///
    /// # Errors
    /// Returns [`SmoothDualError`] for an unknown histogram, one with selections, one
    /// that reads jets, a continuous quantity, or an ordered entry selection.
    ///
    /// ```
    /// use feynkit_observables::{
    ///     EventProcessingSettings, FilterQuantity, HistogramBinPosition,
    ///     ObservableBundleDefinition, SmoothDualError, SmoothDualSpec,
    /// };
    /// let settings: EventProcessingSettings = serde_json::from_str(r#"{
    ///   "quantities": {
    ///     "energy": {"type": "particle", "pdgs": [6], "quantity": "E",
    ///                "computation": "moments", "moments": {"basis": "monomial", "degree": 1}},
    ///     "count": {"type": "particle", "pdgs": [6], "computation": "count"},
    ///     "pt": {"type": "particle", "pdgs": [6], "quantity": "PT"}
    ///   },
    ///   "observables": {
    ///     "energy": {"quantity": "energy", "domain": {"type": "moments"}},
    ///     "count": {"quantity": "count", "domain": {"type": "explicit_range", "min": 0, "max": 2}},
    ///     "pt": {"quantity": "pt", "x_min": 0.0, "x_max": 1.0, "n_bins": 2}
    ///   }
    /// }"#)?;
    /// let definition = ObservableBundleDefinition::new(&settings)?;
    /// let SmoothDualSpec::ParticleMoments(energy) = definition.smooth_dual_spec("energy")? else {
    ///     unreachable!("moments of a particle quantity are smooth");
    /// };
    /// assert_eq!(energy.quantity, FilterQuantity::Energy);
    /// assert_eq!(
    ///     energy.positions,
    ///     [HistogramBinPosition::InRange(0), HistogramBinPosition::InRange(1)]
    /// );
    /// assert_eq!(definition.smooth_dual_spec("count")?, SmoothDualSpec::Constant);
    /// assert!(matches!(
    ///     definition.smooth_dual_spec("pt"),
    ///     Err(SmoothDualError::ValueDependentBins(_))
    /// ));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn smooth_dual_spec(&self, name: &str) -> StdResult<SmoothDualSpec, SmoothDualError> {
        self.compiled
            .histograms
            .get(name)
            .ok_or_else(|| SmoothDualError::UnknownObservable(name.to_owned()))?
            .smooth_dual_spec(name)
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
/// See [`ObservableBundleDefinition::rebuild`] for updating a compiled definition.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct HistogramDefinition {
    /// Continuous intervals or integer-valued categories.
    pub kind: HistogramSnapshotKind,
    /// Human-readable title, independent of the observable's identifying key.
    pub title: String,
    /// Histogram type description used by text exporters.
    pub type_description: String,
    /// Component of the complex event weight accumulated in this histogram.
    pub phase: ObservablePhase,
    /// Transformation applied to continuous observable coordinates.
    pub value_transform: ObservableValueTransform,
    /// Whether the quantity supports group-local clustering of continuous fills.
    pub supports_misbinning_mitigation: bool,
    /// Lower continuous boundary, or approximate floating representation of the first category.
    pub x_min: f64,
    /// Upper continuous boundary, exclusive unless `include_upper_edge` is set; integer
    /// domains use approximate display bounds only.
    pub x_max: f64,
    /// Number of in-range bins, excluding underflow and overflow.
    pub n_bins: usize,
    /// Whether a continuous coordinate equal to `x_max` belongs to the last bin.
    #[serde(default)]
    pub include_upper_edge: bool,
    /// Whether exporters should display the horizontal axis logarithmically.
    pub log_x_axis: bool,
    /// Whether exporters should display the vertical axis logarithmically.
    pub log_y_axis: bool,
    /// Exact first discrete identifier, absent for continuous histograms.
    pub discrete_min_bin_id: Option<isize>,
    /// Display ordering for discrete bins; statistical indices remain canonical.
    pub discrete_ordering: Option<DiscreteBinOrdering>,
    /// Optional category labels in ascending identifier order.
    pub bin_labels: Vec<Option<String>>,
    /// Cross-bin statistical information retained during sampling.
    pub covariance: CovarianceMode,
    /// Original or group-mitigated estimator.
    pub estimator: HistogramEstimator,
}

impl HistogramDefinition {
    /// Continuous lookup for a configured definition; discrete layouts never use it.
    pub(crate) fn continuous_binning(&self) -> ContinuousBinning {
        ContinuousBinning::new(self.x_min, self.x_max, self.n_bins)
            .including_upper_edge(self.include_upper_edge)
    }

    pub(crate) fn matches_snapshot(&self, snapshot: &HistogramSnapshot) -> bool {
        if self.kind != snapshot.kind
            || self.n_bins != snapshot.bins.len()
            || self.include_upper_edge != snapshot.include_upper_edge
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
        let Ok(geometry) = HistogramGeometry::new(
            self.kind,
            self.x_min,
            self.x_max,
            self.n_bins,
            self.discrete_min_bin_id,
        ) else {
            return false;
        };
        match self.kind {
            HistogramSnapshotKind::Continuous => {
                (snapshot.x_min, snapshot.x_max) == geometry.continuous_bounds()
                    && snapshot.bins.iter().enumerate().all(|(index, bin)| {
                        geometry
                            .bin(HistogramBinPosition::InRange(index))
                            .matches(bin)
                    })
            }
            HistogramSnapshotKind::Discrete => {
                let mut seen = vec![false; self.n_bins];
                for bin in &snapshot.bins {
                    let Some(index) = bin.bin_id.and_then(|id| geometry.canonical_index(id)) else {
                        return false;
                    };
                    let Some(slot) = seen.get_mut(index.index()) else {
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
            && self.include_upper_edge == state.include_upper_edge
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
    pub(crate) fn continuous(
        title: String,
        settings: &ContinuousHistogramSettings,
        phase: ObservablePhase,
        value_transform: ObservableValueTransform,
        supports_misbinning_mitigation: bool,
    ) -> Self {
        Self {
            kind: HistogramSnapshotKind::Continuous,
            title,
            type_description: settings.type_description.clone(),
            phase,
            value_transform,
            supports_misbinning_mitigation,
            x_min: settings.x_min,
            x_max: settings.x_max,
            n_bins: settings.n_bins,
            include_upper_edge: settings.include_upper_edge,
            log_x_axis: settings.log_x_axis,
            log_y_axis: settings.log_y_axis,
            discrete_min_bin_id: None,
            discrete_ordering: None,
            bin_labels: Vec::new(),
            covariance: CovarianceMode::None,
            estimator: HistogramEstimator::Unmodified,
        }
    }

    pub(crate) fn discrete(
        title: String,
        settings: &DiscreteHistogramSettings,
        phase: ObservablePhase,
        min: isize,
        max: isize,
        bin_labels: Vec<Option<String>>,
    ) -> Result<Self> {
        let n_bins = binning::discrete_bin_count(min, max)?;
        Ok(Self {
            kind: HistogramSnapshotKind::Discrete,
            title,
            type_description: settings.type_description.clone(),
            phase,
            value_transform: ObservableValueTransform::Identity,
            supports_misbinning_mitigation: false,
            x_min: min as f64,
            x_max: max as f64 + 1.0,
            n_bins,
            include_upper_edge: false,
            log_x_axis: false,
            log_y_axis: settings.log_y_axis,
            discrete_min_bin_id: Some(min),
            discrete_ordering: Some(settings.ordering),
            bin_labels,
            covariance: CovarianceMode::None,
            estimator: HistogramEstimator::Unmodified,
        })
    }

    pub(crate) fn configure(
        &mut self,
        covariance: CovarianceMode,
        estimator: HistogramEstimator,
    ) -> Result<()> {
        HistogramGeometry::new(
            self.kind,
            self.x_min,
            self.x_max,
            self.n_bins,
            self.discrete_min_bin_id,
        )?;
        HistogramCorrelations::validate_storage(self.n_bins, covariance)?;
        self.covariance = covariance;
        self.estimator = estimator;
        Ok(())
    }

    pub(crate) fn accumulator(&self) -> HistogramAccumulatorState {
        let mut state = match self.kind {
            HistogramSnapshotKind::Continuous => HistogramAccumulatorState::new_continuous(
                ContinuousHistogramConfig {
                    title: self.title.clone(),
                    type_description: self.type_description.clone(),
                    phase: self.phase,
                    value_transform: self.value_transform,
                    x_min: self.x_min,
                    x_max: self.x_max,
                    log_x_axis: self.log_x_axis,
                    log_y_axis: self.log_y_axis,
                    n_bins: self.n_bins,
                    include_upper_edge: self.include_upper_edge,
                },
                self.supports_misbinning_mitigation,
            )
            .expect("validated continuous definition"),
            HistogramSnapshotKind::Discrete => HistogramAccumulatorState::new_discrete(
                self.title.clone(),
                self.type_description.clone(),
                self.phase,
                self.value_transform,
                self.discrete_min_bin_id
                    .expect("validated discrete minimum"),
                binning::discrete_max_bin_id(
                    self.discrete_min_bin_id
                        .expect("validated discrete minimum"),
                    self.n_bins,
                )
                .expect("validated discrete range"),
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        DiscreteBinDomainSettings, EntrySelection, HistogramSettings, ObservableSettings,
        QuantitySettings,
    };

    #[test]
    fn rebuild_preserves_defaults_without_mutating_original() {
        let original = ObservableBundleDefinition::with_context(
            &EventProcessingSettings::default(),
            Some(&[1, 2]),
            None,
        )
        .unwrap();
        let context = HistogramProcessInfo {
            graph_names: vec!["graph".into()],
            ..HistogramProcessInfo::default()
        };
        let rebuilt = original
            .rebuild(original.settings(), Some(&context))
            .unwrap();
        assert_eq!(rebuilt.default_clustered_pdgs(), Some([1, 2].as_slice()));
        assert_eq!(rebuilt.process_info().unwrap().graph_names, ["graph"]);
        assert!(original.process_info().is_none());
    }

    #[test]
    fn matching_definition_geometry_preserves_presentation_independence() {
        let settings: EventProcessingSettings = serde_json::from_str(r#"{
            "quantities":{"category":{"type":"integral"}},
            "observables":{"category":{"quantity":"category","kind":"discrete","domain":{"type":"explicit_range","min":-1,"max":1}}}
        }"#).unwrap();
        let definition = ObservableBundleDefinition::new(&settings).unwrap();
        let receiver = definition.accumulator();
        let expected = definition.histograms().next().unwrap().1;
        let mut snapshot = receiver.histograms["category"].snapshot();
        snapshot.title = "presentation only".into();
        snapshot.discrete_ordering = Some(DiscreteBinOrdering::ValueDescending);
        snapshot.bins.reverse();
        snapshot.bins[0].label = Some("display label".into());
        assert!(expected.matches_snapshot(&snapshot));
        let other = snapshot.clone().into_accumulator_state().unwrap();
        assert!(!receiver.histograms["category"].has_compatible_layout(&other));
        snapshot.bins[0].bin_id = snapshot.bins[1].bin_id;
        assert!(!expected.matches_snapshot(&snapshot));
    }

    #[test]
    fn extreme_single_bin_definition_constructs_accumulator() {
        for minimum in [isize::MIN, isize::MAX] {
            let settings = EventProcessingSettings {
                quantities: BTreeMap::from([("total".into(), QuantitySettings::Integral {})]),
                observables: BTreeMap::from([(
                    "total".into(),
                    ObservableSettings {
                        quantity: "total".into(),
                        covariance: CovarianceMode::None,
                        selections: Vec::new(),
                        entry_selection: EntrySelection::All,
                        entry_index: 0,
                        value_transform: ObservableValueTransform::Identity,
                        phase: ObservablePhase::Real,
                        misbinning_max_normalized_distance: None,
                        histogram: HistogramSettings::Discrete(DiscreteHistogramSettings {
                            domain: DiscreteBinDomainSettings::ExplicitRange {
                                min: minimum,
                                max: minimum,
                            },
                            ..DiscreteHistogramSettings::default()
                        }),
                    },
                )]),
                ..EventProcessingSettings::default()
            };
            let definition = ObservableBundleDefinition::new(&settings).unwrap();
            let snapshot = definition.accumulator().snapshot_bundle();
            assert_eq!(snapshot.histograms["total"].bins[0].bin_id, Some(minimum));
        }
    }
}
