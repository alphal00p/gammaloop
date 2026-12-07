//! Data-only saved and resolved descriptions. Settings are serialized data, not executable state.

use gammalooprs::integrands::process::sampling::{SamplingCatalogueInputs, SamplingSelectionError};
use serde::{Deserialize, Serialize};
use serde_json::{Error as JsonError, Value};
use std::collections::BTreeMap;
use std::error::Error as StdError;
use std::io::Error as IoError;
use thiserror::Error;

/// Failures do not trigger implicit preparation or state repair.
/// See [`super::StateMetadataReader`] for a fallible reader example.
#[derive(Debug, Error)]
pub enum MetadataError {
    #[error("state metadata or its read-lease file is missing; explicitly load and save the state to create them")]
    Missing,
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
#[derive(Debug, Clone, Serialize, Deserialize)]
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
    pub kind: String,
}

/// Saved IDs are retained even when selection creates a compact local index space.
/// See [`super::StateMetadataReader::describe_integrand`] for selection examples.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProcessMetadata {
    pub id: usize,
    pub name: String,
    pub kind: String,
    pub integrands: Vec<IntegrandMetadata>,
}

/// A persisted program description. Ungenerated entries remain visible in the catalogue.
/// See [`super::StateMetadataReader`] for catalogue access.
#[derive(Debug, Clone, Serialize, Deserialize)]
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
    pub representations: Vec<String>,
    pub compilation: Value,
    pub external_artifact_paths: Vec<Option<String>>,
    pub external_compilation_required: bool,
    pub explicit_orientation_sum_only: bool,
    pub generation_constraint: Option<GenerationConstraint>,
    pub physical_context: Value,
    pub preparation_requirements: Vec<String>,
}

/// Ordered group facts, including the exact catalogue inputs used in evaluation.
/// See [`super::StateMetadataReader::describe_integrand`] for a resolved description.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GroupMetadata {
    pub original_id: usize,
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
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GenerationConstraint {
    pub depends_on_model_values: bool,
    pub recorded_point: Value,
}

/// FeynKit owns the definition and schemas; names, not titles, identify histograms.
/// Access through the description in [`super::StateMetadataReader`]'s example.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ObservableMetadata {
    pub definition: Value,
    pub definition_id: Value,
    pub histograms: BTreeMap<String, Value>,
}

/// Engine support is distinct from configured output. Numeric values exclude the outer
/// sampler weight; observable contributions include it exactly once.
/// See [`super::StateMetadataReader::describe_integrand`] for access.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct OutputCapabilities {
    pub components: Vec<String>,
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
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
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
pub struct SamplingDomain {
    pub coordinate_space: CoordinateSpace,
    pub axes: Vec<String>,
    pub branches: Vec<DomainBranch>,
    pub continuous_bounds: String,
    pub component_order: String,
}

/// One conditional leaf family. `local_group` indexes the sampler domain;
/// `evaluation_group` indexes the named-filtered integrand, and `original_group`
/// indexes the saved catalogue. Orientation and channel indices are unchanged.
/// See [`SamplingDomain::dimension`] for selection validation.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct DomainBranch {
    pub local_group: Option<usize>,
    pub evaluation_group: Option<usize>,
    pub original_group: Option<usize>,
    pub continuous_dimensions: usize,
    pub orientation_count: Option<usize>,
    pub channel_count: Option<usize>,
}

/// Effective metadata for one selection, with separate compatibility identities.
/// See [`super::StateMetadataReader::describe_integrand`] for an example.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct IntegrandDescription {
    pub saved_revision: String,
    pub process_id: usize,
    pub process_name: String,
    pub integrand_name: String,
    pub kind: String,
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
    pub physical_context: Value,
    pub generation_constraint: Option<GenerationConstraint>,
}
