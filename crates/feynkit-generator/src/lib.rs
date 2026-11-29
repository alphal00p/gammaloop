//! Model-driven Feynman-diagram generation without GammaLoop application state.

#![forbid(unsafe_code)]

mod generation;
mod grouping;
mod options;
mod process;

use feynkit_graph::momentum_symbol;

pub use generation::{
    DiagramGroup, EdgeColor, ExternalNode, FeynmanDiagramRulesExt, GenerationError,
    GenerationReport, GenerationResult, GroupMember, NodeColor, OrientationSumVerdict,
    UnresolvedCutContent, unresolved_cut_content,
};
pub use grouping::GroupingError;
pub use options::{
    CancellationToken, FilterScope, GenerationControl, GenerationFilter, GenerationFilterKind,
    GenerationOptions, GenerationProgress, GraphGroupingOptions, GrassmannSignMode, LorentzSpaces,
    NumeratorGrouping, SelfEnergyFilterOptions, SewnFilterOptions, SnailFilterOptions,
    TadpoleFilterOptions, UnknownGrassmannSignMode, UnknownLorentzSpaces,
};
pub use process::{
    GenerationType, ModelProcessExt, ParticleSelector, Process, ProcessError, SelectorError,
    VertexSelector,
};
