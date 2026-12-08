//! Data-only saved and resolved descriptions. Settings are serialized data, not executable state.

use gammalooprs::integrands::process::sampling::{SamplingCatalogueInputs, SamplingSelectionError};
use gammalooprs::observables::{
    HistogramDefinition, ObservableBundleDefinition, ObservableDefinitionId,
};
use gammalooprs::settings::global::RepresentationMode;
use serde::{Deserialize, Serialize};
use serde_json::{Error as JsonError, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::error::Error as StdError;
use std::io::Error as IoError;
use thiserror::Error;

/// Failures do not trigger implicit preparation or state repair.
/// See [`super::StateMetadataReader`] for a fallible reader example.
#[derive(Debug, Error)]
pub enum MetadataError {
    #[error("state metadata is missing; explicitly load and save the state to create it")]
    Missing,
    #[error("this platform requires the state_metadata.lock file for saved-state read leases; preserve that file when copying a state")]
    ReadLeaseUnavailable,
    #[error("state save is incomplete; metadata cannot describe a committed revision")]
    IncompleteSave,
    #[error("unsupported metadata schema version {0}")]
    UnsupportedSchema(u32),
    #[error("state revision changed or metadata is corrupt")]
    RevisionMismatch,
    #[error("invalid selection: {0}")]
    Selection(String),
    #[error("invalid selection: {0}")]
    SelectionResolution(#[source] Box<dyn StdError + Send + Sync>),
    #[error("invalid configuration: {0}")]
    Configuration(String),
    #[error("invalid configuration: {0}")]
    ConfigurationResolution(#[source] Box<dyn StdError + Send + Sync>),
    #[error("full preparation is required: {reasons:?}")]
    RequiresPreparation { reasons: Vec<String> },
    #[error("artifact path must be a relative path contained in the saved state: {0}")]
    ArtifactPath(String),
    #[error("artifact is missing or its content changed: {0}")]
    ArtifactChanged(String),
    #[error(transparent)]
    Io(#[from] IoError),
    #[error(transparent)]
    Json(#[from] JsonError),
    #[error(transparent)]
    Sampling(#[from] SamplingSelectionError),
}

/// Immutable revision inventory. State artifact paths are relative; external library
/// references retain the paths stored by the evaluator backend.
/// Obtain one through [`super::StateMetadataReader::open`].
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct StateMetadata {
    pub schema_version: u32,
    pub state_format_version: u32,
    pub revision: String,
    pub model: ModelReference,
    pub processes: Vec<ProcessMetadata>,
    pub artifacts: BTreeMap<String, ArtifactMetadata>,
    pub external_artifacts: BTreeMap<String, ArtifactMetadata>,
    pub producer_os: String,
    pub producer_arch: String,
}

/// Lazy references; reading the raw model does not construct a symbolic Model.
/// See [`super::StateMetadataReader::read_json_artifact`].
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct ModelReference {
    pub name: String,
    pub definition: String,
    pub parameters: String,
    pub structure_id: String,
}

/// Content fingerprints describe saved artifacts, not a promise that a host can load them.
/// See [`super::StateMetadataReader::verify_integrity`].
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct ArtifactMetadata {
    pub content_id: String,
    pub bytes: u64,
    pub kind: ArtifactKind,
}

/// Artifact format classification. Unknown extensions remain inspectable.
/// See [`ArtifactMetadata::kind`] in a saved state's inventory.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(from = "String", into = "String")]
pub enum ArtifactKind {
    Json,
    Toml,
    Binary,
    ExternalLibrary,
    Other(String),
}

impl From<String> for ArtifactKind {
    fn from(value: String) -> Self {
        match value.as_str() {
            "json" => Self::Json,
            "toml" => Self::Toml,
            "bin" => Self::Binary,
            "external_library" => Self::ExternalLibrary,
            _ => Self::Other(value),
        }
    }
}

impl From<&str> for ArtifactKind {
    fn from(value: &str) -> Self {
        value.to_owned().into()
    }
}

impl From<ArtifactKind> for String {
    fn from(value: ArtifactKind) -> Self {
        match value {
            ArtifactKind::Json => "json".into(),
            ArtifactKind::Toml => "toml".into(),
            ArtifactKind::Binary => "bin".into(),
            ArtifactKind::ExternalLibrary => "external_library".into(),
            ArtifactKind::Other(extension) => extension,
        }
    }
}

/// Generated process category, as recorded in [`ProcessMetadata`].
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, Hash)]
#[serde(rename_all = "snake_case")]
pub enum ProcessKind {
    Amplitude,
    CrossSection,
}

/// Numeric output components available from an integrand evaluation.
/// See [`OutputCapabilities::components`].
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, Hash)]
#[serde(rename_all = "snake_case")]
pub enum OutputComponent {
    Real,
    Imag,
    AbsoluteReal,
    AbsoluteImag,
}

/// Ordered categorical axes of a validated [`SamplingDomain`].
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, Hash)]
#[serde(rename_all = "snake_case")]
pub enum SamplingAxis {
    GraphGroup,
    Orientation,
    Channel,
}

/// Index in the selected sampler-domain branch order.
/// See [`DomainBranch::local_group`] for the mapping to other group spaces.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[serde(transparent)]
pub struct LocalGroupIndex(pub usize);

/// Index in the named-filtered integrand's evaluation group order.
/// See [`DomainBranch::evaluation_group`].
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[serde(transparent)]
pub struct EvaluationGroupIndex(pub usize);

/// Index in the original saved group catalogue, before selections.
/// See [`GroupMetadata::original_id`].
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[serde(transparent)]
pub struct OriginalGroupIndex(pub usize);

/// Saved IDs are retained even when selection creates a compact local index space.
/// See [`super::StateMetadataReader::describe_integrand`] for selection examples.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ProcessMetadata {
    pub id: usize,
    pub name: String,
    pub kind: ProcessKind,
    pub integrands: Vec<IntegrandMetadata>,
}

/// A persisted program description. Ungenerated entries remain visible in the catalogue.
/// See [`super::StateMetadataReader`] for catalogue access.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct IntegrandMetadata {
    pub name: String,
    pub integrand_id: String,
    pub physics_id: String,
    pub program_file: String,
    pub generated: bool,
    pub baseline_loop_momenta: usize,
    pub settings: Value,
    pub groups: Vec<GroupMetadata>,
    pub observables: Option<ObservableMetadata>,
    pub output: OutputCapabilities,
    pub representations: Vec<RepresentationMode>,
    pub compilation: Value,
    pub external_artifact_paths: Vec<Option<String>>,
    pub external_compilation_required: bool,
    pub explicit_orientation_sum_only: bool,
    pub generation_constraint: Option<GenerationConstraint>,
    /// Saved provenance and saved runtime flags; resolved descriptions replace overridable
    /// runtime fields with their effective values.
    pub physical_context: Value,
    pub preparation_requirements: Vec<String>,
}

/// Ordered group facts, including the exact catalogue inputs used in evaluation.
/// See [`super::StateMetadataReader::describe_integrand`] for a resolved description.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct GroupMetadata {
    pub original_id: OriginalGroupIndex,
    pub master_name: String,
    pub graph_ids: Vec<usize>,
    pub graph_names: Vec<String>,
    pub loop_momenta: usize,
    pub loop_edges: usize,
    pub tropical_available: bool,
    pub orientation_labels: Vec<String>,
    pub orientation_sampling_supported: bool,
    pub channels: SamplingCatalogueInputs,
}

/// Values frozen by value-dependent generation are validity constraints, not just provenance.
/// These appear in the description returned in [`super::StateMetadataReader`]'s example.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct GenerationConstraint {
    pub depends_on_model_values: bool,
    pub recorded_point: Value,
}

/// FeynKit owns the definition and schemas; names, not titles, identify histograms.
/// Access through the description in [`super::StateMetadataReader`]'s example.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ObservableMetadata {
    pub definition: ObservableBundleDefinition,
    pub definition_id: ObservableDefinitionId,
    pub histograms: BTreeMap<String, HistogramDefinition>,
}

/// Engine support is distinct from configured output. Numeric values exclude the outer
/// sampler weight; observable contributions include it exactly once.
/// See [`super::StateMetadataReader::describe_integrand`] for access.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct OutputCapabilities {
    pub components: Vec<OutputComponent>,
    pub supports_observable_accumulation: bool,
    pub has_observables_configured: bool,
    pub supports_details: bool,
    pub supports_diagnostics: bool,
    pub numeric_weighting: String,
    pub observable_weighting: String,
}

/// Coordinate interpretation is independent of the configured x-space parameterization.
/// Set this in the [`DescribeRequest`] passed in [`super::StateMetadataReader`]'s example.
#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum CoordinateSpace {
    #[default]
    XSpace,
    MomentumSpace,
}

/// Pure description options. Runtime overrides are a JSON object using the runtime
/// settings schema; unsupported changes explicitly require preparation.
/// See [`super::StateMetadataReader::describe_integrand`].
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq)]
#[serde(default, deny_unknown_fields)]
pub struct DescribeRequest {
    pub process_id: Option<usize>,
    pub process_name: Option<String>,
    pub integrand_name: Option<String>,
    pub graph_groups: Option<Vec<usize>>,
    pub coordinate_space: CoordinateSpace,
    pub overrides: Value,
    pub preprocessing_commands: Vec<String>,
}

/// A conditional domain represented once per group, not expanded across the Cartesian
/// product of orientations and channels. Indices follow `axes` in order.
/// See [`super::StateMetadataReader::describe_integrand`] and [`Self::dimension`].
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(try_from = "SamplingDomainSource")]
pub struct SamplingDomain {
    coordinate_space: CoordinateSpace,
    axes: Vec<SamplingAxis>,
    branches: Vec<DomainBranch>,
    continuous_bounds: String,
    component_order: String,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SamplingDomainSource {
    coordinate_space: CoordinateSpace,
    axes: Vec<SamplingAxis>,
    branches: Vec<DomainBranch>,
    continuous_bounds: String,
    component_order: String,
}

impl TryFrom<SamplingDomainSource> for SamplingDomain {
    type Error = MetadataError;
    fn try_from(source: SamplingDomainSource) -> Result<Self, Self::Error> {
        Self::new(
            source.coordinate_space,
            source.axes,
            source.branches,
            source.continuous_bounds,
            source.component_order,
        )
    }
}

impl SamplingDomain {
    /// Construct a domain with canonical axis order and consistent branch cardinalities.
    /// Use [`super::StateMetadataReader::describe_integrand`] for saved integrands.
    /// # Errors
    /// Rejects empty domains, duplicate or unordered axes, and inconsistent group indices.
    pub fn new(
        coordinate_space: CoordinateSpace,
        axes: Vec<SamplingAxis>,
        branches: Vec<DomainBranch>,
        continuous_bounds: String,
        component_order: String,
    ) -> Result<Self, MetadataError> {
        let canonical = [
            SamplingAxis::GraphGroup,
            SamplingAxis::Orientation,
            SamplingAxis::Channel,
        ];
        if branches.is_empty()
            || (!axes.is_empty() && axes.first() != Some(&SamplingAxis::GraphGroup))
            || axes
                .iter()
                .copied()
                .ne(canonical.into_iter().filter(|axis| axes.contains(axis)))
        {
            return Err(MetadataError::Configuration("sampling domain requires nonempty branches and canonical graph/orientation/channel axis order".into()));
        }
        let discrete = !axes.is_empty();
        let mut evaluation_groups = BTreeSet::new();
        let mut original_groups = BTreeSet::new();
        if !discrete && branches.len() != 1 {
            return Err(MetadataError::Configuration(
                "summed sampling domain requires exactly one branch".into(),
            ));
        }
        for (index, branch) in branches.iter().enumerate() {
            if branch.local_group != discrete.then_some(LocalGroupIndex(index))
                || branch.evaluation_group.is_some() != discrete
                || branch.original_group.is_some() != discrete
                || branch.orientation_count.is_some() != axes.contains(&SamplingAxis::Orientation)
                || branch.channel_count.is_some() != axes.contains(&SamplingAxis::Channel)
                || branch.orientation_count == Some(0)
                || branch.channel_count == Some(0)
                || branch
                    .evaluation_group
                    .is_some_and(|group| !evaluation_groups.insert(group))
                || branch
                    .original_group
                    .is_some_and(|group| !original_groups.insert(group))
            {
                return Err(MetadataError::Configuration(
                    "sampling domain branch indices or cardinalities are inconsistent".into(),
                ));
            }
        }
        Ok(Self {
            coordinate_space,
            axes,
            branches,
            continuous_bounds,
            component_order,
        })
    }

    /// Coordinate interpretation of all branches; see [`Self::dimension`].
    pub fn coordinate_space(&self) -> CoordinateSpace {
        self.coordinate_space
    }
    /// Canonical order required by [`Self::dimension`].
    pub fn axes(&self) -> &[SamplingAxis] {
        &self.axes
    }
    /// Validated conditional branch families, indexed by local group.
    pub fn branches(&self) -> &[DomainBranch] {
        &self.branches
    }
    /// Human-readable input-boundary contract, independent of dimensionality.
    pub fn continuous_bounds(&self) -> &str {
        &self.continuous_bounds
    }
    /// Interpretation of the ordered continuous coordinates.
    pub fn component_order(&self) -> &str {
        &self.component_order
    }
}

/// One conditional leaf family. `local_group` indexes the sampler domain;
/// `evaluation_group` indexes the named-filtered integrand, and `original_group`
/// indexes the saved catalogue. Orientation and channel indices are unchanged.
/// See [`SamplingDomain::dimension`] for selection validation.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct DomainBranch {
    pub local_group: Option<LocalGroupIndex>,
    pub evaluation_group: Option<EvaluationGroupIndex>,
    pub original_group: Option<OriginalGroupIndex>,
    pub continuous_dimensions: usize,
    pub orientation_count: Option<usize>,
    pub channel_count: Option<usize>,
}

/// Effective metadata for one selection, with separate compatibility identities.
/// See [`super::StateMetadataReader::describe_integrand`] for an example.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct IntegrandDescription {
    pub saved_revision: String,
    pub process_id: usize,
    pub process_name: String,
    pub integrand_name: String,
    pub kind: ProcessKind,
    pub integrand_id: String,
    pub physics_id: String,
    pub domain_id: String,
    pub configuration_id: String,
    pub domain: SamplingDomain,
    pub groups: Vec<GroupMetadata>,
    pub sampling_channels: Vec<Value>,
    pub effective_settings: Value,
    pub observables: Option<ObservableMetadata>,
    pub output: OutputCapabilities,
    pub requirements: Value,
    /// Provenance with kinematics, general flags, and subtraction taken from
    /// `effective_settings`, including supported request overrides.
    pub physical_context: Value,
    pub generation_constraint: Option<GenerationConstraint>,
}
