//! Event quantities, selectors, and sparse correlated histogram statistics.
//!
//! Each event-group list is one independent sample. Misbinning mitigation is confined
//! to complete groups; statistical moments combine all groups in the draw.
//! See [`ObservableBundleDefinition`] for sparse workers and receiving bundles.
//! Quantities retain input scalar precision; histogram storage and persisted
//! numeric settings are deliberate binary64 boundaries.

#![forbid(unsafe_code)]

use std::result::Result as StdResult;
type Result<Value> = StdResult<Value, ObservableError>;

mod binning;
mod boundaries;
mod classification;
pub mod clustering;
mod clustering_registry;
mod compensated;
mod correlations;
mod definition;
mod error;
mod estimates;
pub mod events;
mod independent;
mod memory;
mod pending;
mod processing;
mod projections;
mod quantities;
mod raw_updates;
mod rebinning;
mod rebinning_descriptor;
mod runtime;
mod sample;
mod selectors;
mod settings;
mod sparse;
mod statistics;
mod transport;
mod views;

pub use binning::{CanonicalBinIndex, DisplayBinIndex, HistogramBinPosition};
pub use boundaries::{BoundaryDistanceDescriptor, BoundaryQuantity};
pub use classification::{
    EventClassifier, ObservableBinEntry, ObservableClassificationWithMargin,
    PartitionClassification,
};
pub use clustering::JetClustering;
pub use correlations::{
    CenteredMoment, CovarianceMode, HistogramEstimator, HistogramStatisticalStatus,
    UncertaintyStatus,
};
pub use definition::{HistogramDefinition, ObservableBundleDefinition, ObservableDefinitionId};
pub use error::{FloatEnvironment, MomentCheck, MomentLocation, MomentMismatch, ObservableError};
pub use estimates::IndependentEstimate;
pub use events::{Event, EventGroup, EventGroupList, EventMetadata};
pub use feynkit_kinematics::{ClusteringResult, Jet, JetAlgorithm};
pub use independent::{
    EstimateAvailability, EstimateBin, EstimateHistogramLayout, EstimateStatistic, EstimateValue,
    IndependentEstimateAccumulator, IndependentEstimateContribution, IndependentEstimateLayout,
    IndependentHistogram, NormalizedHistogram, PreparedEstimateUpdate,
};
pub use memory::{ObservableMemoryEstimate, ObservableStorageUsage};
pub use quantities::{ObservableCoordinate, ObservableEntry, ObservableScalar, QuantityEvaluator};
pub use raw_updates::{PreparedRawMerge, PreparedRawRemoval};
pub use rebinning_descriptor::RebinningDescriptor;
pub use runtime::EventProcessingRuntime;
pub use sample::ObservableAccumulationError;
pub use settings::EventProcessingSettings;
pub use settings::{
    ContinuousHistogramSettings, CountRangeSelectorSettings, DiscreteBinDomainSettings,
    DiscreteBinLabelsSettings, DiscreteBinOrdering, DiscreteHistogramSettings,
    DiscreteRangeSelectorSettings, EntrySelection, FilterQuantity, HistogramProcessInfo,
    HistogramSettings, JetClusteringSettings, JetQuantitySettings, MomentBasisSettings,
    ObservableFileFormat, ObservablePhase, ObservableSettings, ObservableValueTransform,
    ObservablesSettings, PairQuantity, PairingMode, ParticleQuantitySettings, QuantitiesSettings,
    QuantityComputation, QuantityComputationSettings, QuantityOrder, QuantityOrdering,
    QuantitySettings, SelectorDefinitionSettings, SelectorReduction, SelectorSettings,
    SelectorsSettings, ValueRangeSelectorSettings,
};
pub use sparse::{
    BinContribution, BinMomentDelta, CrossMomentDelta, DyadicMomentDelta, HistogramDelta,
    HistogramSample, ObservableBatchDelta, ObservableSample, PreparedObservableMerge,
};
pub use statistics::{
    ContinuousHistogramConfig, HistogramAccumulatorState, HistogramBinSnapshot,
    HistogramMedianPosition, HistogramSnapshot, HistogramSnapshotKind, HistogramStatisticsSnapshot,
    ObservableAccumulatorBundle, ObservableBinAccumulator, ObservableHistogramStatistics,
    ObservableSnapshotBundle,
};
pub use views::{
    HistogramSnapshotView, ObservableSnapshotView, ObservableStatisticsSnapshot,
    ObservableStatisticsView, SelectedObservableView,
};

#[cfg(test)]
mod tests;
