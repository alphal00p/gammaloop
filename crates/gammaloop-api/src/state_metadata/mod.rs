//! Saved-state introspection without loading a State, importing symbolic archives,
//! activating libraries, or warming evaluators. See [`StateMetadataReader`].

mod describe;
mod export;
mod schema;
mod storage;
#[cfg(test)]
mod tests;

pub use schema::{
    ArtifactKind, ArtifactMetadata, CoordinateSpace, DescribeRequest, DomainBranch,
    EvaluationGroupIndex, GenerationConstraint, GroupMetadata, IntegrandDescription,
    IntegrandMetadata, LocalGroupIndex, MetadataError, ModelReference, ObservableMetadata,
    OriginalGroupIndex, OutputCapabilities, OutputComponent, ProcessKind, ProcessMetadata,
    SamplingAxis, SamplingDomain, StateMetadata,
};
pub use storage::StateMetadataReader;
pub(crate) use storage::{StateReadGuard, StateWriteGuard};

/// Sidecar schema version, independent of the binary state format. Inspect it through
/// [`StateMetadataReader::metadata`] as in the reader's example. Sidecars embed observable
/// definitions, which reject other observable protocols, so a protocol change also
/// changes this version and old sidecars report an unsupported schema.
pub const METADATA_SCHEMA_VERSION: u32 = 6;
