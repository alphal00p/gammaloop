//! Lightweight, application-independent Feynman diagrams.
//!
//! This crate owns the structural and symbolic diagram layer, including the
//! physical cut partitions selected during canonical cross-section generation.
//! Runtime cut evaluators, subtraction data, parametrizations, and caches belong
//! to applications consuming these diagrams.

#![forbid(unsafe_code)]

mod compact_dot;
mod display;
pub mod expressions;
mod finalization;
mod forward_partition;
mod integrals;
mod numerator_interface;
mod power_counting;
pub mod routing;
#[cfg(feature = "svg")]
mod scene;
mod subgraph;
pub mod symbols;
pub mod thresholds;
mod uv;

pub use forward_partition::{ForwardGraph, ForwardGraphError, ForwardPartition, LegSeededCut};
pub use integrals::{
    IntegralFamily, IntegralFamilyError, IntegralMapping, PropagatorMapping, QuadraticMomentum,
};
pub use numerator_interface::{NumeratorInterface, NumeratorSourceLabels};
pub use power_counting::DOD;
#[cfg(feature = "svg")]
pub use scene::SceneOptions;

// Symbolica does not permit adding tags after a bare symbol with the same name
// has been registered. Claim momentum, index and Lorentz heads during global state
// initialization so parsing and generation always agree on their tensor types.
// Use Spenso's canonical tag names and shared printer so FeynKit interoperates
// with the Spenso instance embedded by the host.
symbolica::initialize!(|| spenso::symbolica_init::in_symbolica_initializer(|| {
    let _ = Minkowski {}.to_symbolic([Atom::Zero]);
    symbols::momentum();
    symbols::spatial_momentum();
    symbols::loop_momentum();
    symbols::external_momentum();
    symbols::edge_index();
    symbols::vertex_index();
    symbols::hedge_index();
    symbols::dimension();
    symbols::denominator();
    symbols::u();
    symbols::ubar();
    symbols::v();
    symbols::vbar();
    symbols::epsilon();
    symbols::epsilonbar();
}));

pub fn momentum_symbol() -> symbolica::atom::Symbol {
    symbols::momentum()
}

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::fmt::Write;
use std::ptr;
use std::str::FromStr;
use std::sync::{Arc, OnceLock};

pub use feynkit_kinematics::MomentumSignature;
use feynkit_kinematics::Signature;
use feynkit_model::{Model, ModelError, ModelFingerprint, Particle, ParticleId, VertexRuleId};
use idenso::cook::CookingError;
use idenso::tensor::SymbolicTensor;
use idenso::tensor::composition::TensorCompositionError;
use idenso::tensor::inference::{InterfaceInference, TensorInferenceError};
use linnet::half_edge::builder::HedgeGraphBuilder;
use linnet::half_edge::involution::{EdgeIndex, Flow, HedgePair, Orientation};
use linnet::half_edge::subgraph::{Inclusion, SuBitGraph, SubSetLike, SubSetOps};
use linnet::half_edge::tree::SimpleTraversalTree;
use linnet::half_edge::{HedgeGraph, NodeIndex};
use linnet::parser::DotGraph;
use linnet::parser::set::DotGraphSet;
use serde::{Deserialize, Serialize};
use spenso::shadowing::TensorCollectFilter;
use spenso::structure::abstract_index::AbstractIndexError;
use spenso::structure::partial::PartialStructure;
#[cfg(test)]
use spenso::structure::partial::PartialStructureExt;
use spenso::structure::representation::{Minkowski, RepName};
use spenso::structure::slot::SlotError;
use symbolica::atom::{Atom, AtomCore, AtomView, ZeroTestSettings};
use symbolica::graph::Graph as CanonicalGraph;
use symbolica::id::ConditionResult;
use thiserror::Error;

/// Stable vertex identifier in a [`FeynmanDiagram`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(transparent)]
pub struct VertexId(pub usize);

/// Stable edge identifier in a [`FeynmanDiagram`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(transparent)]
pub struct EdgeId(pub usize);

/// Stable interaction-leg position of one edge endpoint.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(transparent)]
pub struct VertexSlot(pub usize);

/// Stable content-derived identifier for a finalized diagram topology.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(transparent)]
pub struct DiagramId(pub u128);

impl DiagramId {
    fn from_key(model: ModelFingerprint, key: &CanonicalDiagramKey) -> Result<Self, DiagramError> {
        let bytes = serde_json::to_vec(&(model, key))?;
        fn fnv(bytes: &[u8], offset: u64) -> u64 {
            bytes.iter().fold(offset, |hash, byte| {
                (hash ^ u64::from(*byte)).wrapping_mul(0x0000_0100_0000_01b3)
            })
        }
        let high = fnv(&bytes, 0xcbf2_9ce4_8422_2325);
        let low = fnv(&bytes, 0x8422_2325_cbf2_9ce4);
        Ok(Self((u128::from(high) << 64) | u128::from(low)))
    }
}

impl fmt::Display for DiagramId {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{:032x}", self.0)
    }
}

impl FromStr for DiagramId {
    type Err = std::num::ParseIntError;

    fn from_str(value: &str) -> Result<Self, Self::Err> {
        u128::from_str_radix(value, 16).map(Self)
    }
}

/// Whether an external momentum carrier belongs to the initial or final state.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ExternalState {
    Incoming,
    Outgoing,
}

impl ExternalState {
    fn as_str(self) -> &'static str {
        match self {
            Self::Incoming => "incoming",
            Self::Outgoing => "outgoing",
        }
    }
}

/// Metadata carried by an external edge, including sewn initial-state connections.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct ExternalLeg {
    pub name: String,
    /// Unique momentum label of this external leg.
    pub index: usize,
    pub state: ExternalState,
    /// Sewing identity. Amplitude legs use distinct values; the incoming and
    /// outgoing copies of a cross-section initial state share one value.
    pub connection: usize,
}

/// Structural and symbolic information associated with a vertex.
#[derive(Debug, Clone)]
pub struct DiagramVertex {
    pub name: String,
    pub interaction: Option<VertexRuleId>,
    pub numerator: SymbolicTensor<PartialStructure>,
}

impl DiagramVertex {
    pub fn interaction(name: impl Into<String>, rule: VertexRuleId) -> Self {
        Self {
            name: name.into(),
            interaction: Some(rule),
            numerator: SymbolicTensor::infer(Atom::one()).expect("literal one is scalar"),
        }
    }

    /// The numerator of this vertex at `node`, with the contractions it closes
    /// owned by [`symbols::vertex_numerator_scope`]. Every product of graph
    /// numerator pieces multiplies these scoped fragments; the external
    /// interface and the retained [`Self::numerator`] are unchanged.
    ///
    /// # Errors
    ///
    /// Returns [`DiagramError::Tensor`] if the index occurrences of the
    /// numerator are invalid.
    pub fn scoped_numerator(
        &self,
        node: NodeIndex,
    ) -> Result<SymbolicTensor<PartialStructure>, DiagramError> {
        if matches!(
            self.numerator.expression().as_view(),
            AtomView::Num(_) | AtomView::Var(_)
        ) && self.numerator.explicit_indices()?.next().is_none()
        {
            return Ok(self.numerator.clone().finish_parts()?);
        }
        Ok(self
            .numerator
            .wrap_indices(symbols::vertex_numerator_scope(node), true)?)
    }
}

/// Structural and symbolic information associated with an edge.
#[derive(Debug, Clone)]
pub struct DiagramEdge {
    pub external: Option<ExternalLeg>,
    pub is_dummy: bool,
    pub particle: ParticleId,
    pub directed: bool,
    pub numerator: SymbolicTensor<PartialStructure>,
    source_slot: VertexSlot,
    target_slot: VertexSlot,
}

impl DiagramEdge {
    pub fn new(particle: ParticleId, directed: bool) -> Self {
        Self {
            external: None,
            is_dummy: false,
            particle,
            directed,
            numerator: SymbolicTensor::infer(Atom::one()).expect("literal one is scalar"),
            source_slot: VertexSlot(0),
            target_slot: VertexSlot(0),
        }
    }

    pub fn source_slot(&self) -> VertexSlot {
        self.source_slot
    }

    pub fn target_slot(&self) -> VertexSlot {
        self.target_slot
    }

    pub fn with_slots(mut self, source: VertexSlot, target: VertexSlot) -> Self {
        self.source_slot = source;
        self.target_slot = target;
        self
    }

    /// The numerator of this edge at `edge`, with the contractions it closes
    /// owned by [`symbols::edge_numerator_scope`]; see
    /// [`DiagramVertex::scoped_numerator`].
    ///
    /// # Errors
    ///
    /// Returns [`DiagramError::Tensor`] if the index occurrences of the
    /// numerator are invalid.
    pub fn scoped_numerator(
        &self,
        edge: EdgeIndex,
    ) -> Result<SymbolicTensor<PartialStructure>, DiagramError> {
        if matches!(
            self.numerator.expression().as_view(),
            AtomView::Num(_) | AtomView::Var(_)
        ) && self.numerator.explicit_indices()?.next().is_none()
        {
            return Ok(self.numerator.clone().finish_parts()?);
        }
        Ok(self
            .numerator
            .wrap_indices(symbols::edge_numerator_scope(edge), true)?)
    }
}

/// Source and target in the canonical orientation of an edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct EdgeEndpoints {
    pub source: Option<VertexId>,
    pub target: Option<VertexId>,
}

/// One stable half-edge endpoint in a finalized diagram.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DiagramEndpoint {
    Source,
    Target,
}

/// A stable half-edge reference used by canonical cut metadata.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct DiagramHalfEdge {
    pub edge: EdgeId,
    pub endpoint: DiagramEndpoint,
}

/// One amplitude side retained for a physical cross-section cut.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct DiagramCutSide {
    pub half_edges: Vec<DiagramHalfEdge>,
    pub coupling_orders: BTreeMap<String, usize>,
    pub loop_count: usize,
}

/// A physical cross-section cut selected by canonical FeynKit generation.
///
/// `cut` contains the half-edge on the left side of every oriented cut edge;
/// the opposite endpoints are implied. `left` and `right` preserve the exact
/// amplitude partitions used by generation filters.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct DiagramCut {
    pub cut: Vec<DiagramHalfEdge>,
    pub left: DiagramCutSide,
    pub right: DiagramCutSide,
}

/// A cut that selected a sewn cross-section diagram for a spectator range.
///
/// Before sewing, a spectator is an initial-state leg crossed by the cut: the
/// incoming leg of a connection is a spectator of the left amplitude, its
/// outgoing copy one of the right amplitude. Sewing merges both legs into one
/// paired external edge, so spectators are recorded by external connection and
/// side. `cut` holds the left half-edge of every crossed edge that is not a
/// paired external edge. Such a cut is not an s-t cut of the sewn graph, so it
/// is never a [`DiagramCut`] or a threshold candidate, and it carries no
/// physical-cut finalization.
///
/// Like any cut, it separates vertices: with the near vertices those holding
/// the stored half-edges and the far vertices their opposite endpoints, the
/// two sets are disjoint and `cut` crosses every edge, other than a paired
/// external edge, that joins them. Crossing only one of two parallel edges
/// would put their shared endpoints on both sides, so such a record is
/// invalid. The vertex sets and the spectator connections therefore determine
/// the record, which is what the canonical diagram key encodes.
///
/// See [`FeynmanDiagram::spectator_cuts`] for the diagram invariant.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct DiagramSpectatorCut {
    pub cut: Vec<DiagramHalfEdge>,
    /// External connections whose incoming leg crosses the cut.
    pub left_spectators: Vec<usize>,
    /// External connections whose outgoing leg crosses the cut.
    pub right_spectators: Vec<usize>,
}

impl DiagramSpectatorCut {
    fn normalize(&mut self) {
        self.cut.sort();
        self.cut.dedup();
        self.left_spectators.sort();
        self.left_spectators.dedup();
        self.right_spectators.sort();
        self.right_spectators.dedup();
    }
}

/// One topology-only threshold candidate retained during cross-section finalization.
///
/// Unlike [`DiagramCut`], this partition is not required to match the requested
/// physical final state. It records the complete, process-independent s-channel
/// cut inventory used to construct threshold counterterms downstream. Keeping
/// this metadata separate prevents topology candidates from being mistaken for
/// physical Cutkosky cuts.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct DiagramThresholdCandidate {
    /// The half-edge on the left side of every oriented crossing edge.
    pub cut: Vec<DiagramHalfEdge>,
    /// Every half-edge belonging to the source side of the partition.
    pub left: Vec<DiagramHalfEdge>,
    /// Every half-edge belonging to the target side of the partition.
    pub right: Vec<DiagramHalfEdge>,
}

/// Side label used by the auxiliary cut-incidence graph in a canonical key.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CanonicalCutSide {
    Left,
    Right,
}

/// Vertex color retained by [`CanonicalDiagramKey`].
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CanonicalDiagramVertex {
    Diagram {
        interaction: Option<VertexRuleId>,
        external: Option<ExternalLeg>,
    },
    CutSide {
        side: CanonicalCutSide,
        coupling_orders: BTreeMap<String, usize>,
        loop_count: usize,
    },
    TopologyThresholdSide {
        side: CanonicalCutSide,
    },
    SpectatorCutSide {
        side: CanonicalCutSide,
        spectators: Vec<usize>,
    },
}

/// Canonically labeled edge retained by [`CanonicalDiagramKey`].
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CanonicalDiagramEdge {
    Diagram {
        endpoints: EdgeEndpoints,
        particle: ParticleId,
        external: Option<ExternalLeg>,
        is_dummy: bool,
        directed: bool,
        source_slot: VertexSlot,
        target_slot: VertexSlot,
    },
    CutPair {
        endpoints: EdgeEndpoints,
    },
    CutMembership {
        endpoints: EdgeEndpoints,
    },
}

/// Deterministic colored-topology key for diagram grouping and parity checks.
///
/// Vertex names, numerators, symmetry factors, and overall factors are payload
/// rather than graph colors and are intentionally excluded.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct CanonicalDiagramKey {
    pub vertices: Vec<CanonicalDiagramVertex>,
    pub edges: Vec<CanonicalDiagramEdge>,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum CanonicalEdgeColor {
    Diagram {
        particle: ParticleId,
        external: Option<ExternalLeg>,
        is_dummy: bool,
        source_slot: VertexSlot,
        target_slot: VertexSlot,
    },
    CutPair,
    CutMembership,
}

/// A spanning-forest-induced loop momentum basis.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct LoopMomentumBasis {
    pub tree_edges: Vec<EdgeId>,
    pub loop_edges: Vec<EdgeId>,
    pub external_edges: Vec<EdgeId>,
    /// One dependent external momentum is chosen for each connected component.
    pub dependent_externals: Vec<EdgeId>,
    pub edge_signatures: BTreeMap<EdgeId, MomentumSignature>,
}

impl LoopMomentumBasis {
    /// Validate that this basis is a complete routing of `diagram`.
    ///
    /// Every edge must occur in exactly one structural role, the selected tree
    /// must be a spanning forest, and every stored signature must agree with
    /// the routing induced by that forest and the requested loop-edge order.
    pub fn validate(&self, diagram: &FeynmanDiagram) -> Result<(), DiagramError> {
        let expected = diagram
            .basis_from_tree(&self.tree_edges)?
            .with_loop_edge_order(&self.loop_edges)?;
        if *self != expected {
            return Err(DiagramError::InvalidLoopMomentumBasis(
                "stored signatures or edge roles do not match the shared graph routing".into(),
            ));
        }
        Ok(())
    }

    /// Return the same routing with its independent loop momenta ordered by edge.
    pub fn with_loop_edge_order(mut self, requested: &[EdgeId]) -> Result<Self, DiagramError> {
        let current: BTreeSet<_> = self.loop_edges.iter().copied().collect();
        let requested_set: BTreeSet<_> = requested.iter().copied().collect();
        if requested.len() != requested_set.len() || requested_set != current {
            return Err(DiagramError::InvalidLoopMomentumEdges {
                requested: requested.to_vec(),
                available: self.loop_edges,
            });
        }

        let positions = requested
            .iter()
            .map(|edge| {
                self.loop_edges
                    .iter()
                    .position(|candidate| candidate == edge)
                    .ok_or_else(|| {
                        DiagramError::InvalidLoopMomentumBasis(format!(
                            "requested loop edge {} is not present in the stored basis",
                            edge.0
                        ))
                    })
            })
            .collect::<Result<Vec<_>, _>>()?;
        for signature in self.edge_signatures.values_mut() {
            let loops = positions
                .iter()
                .map(|position| {
                    signature.loops.get(*position).ok_or_else(|| {
                        DiagramError::InvalidLoopMomentumBasis(format!(
                            "a momentum signature has {} loop entries, expected {}",
                            signature.loops.len(),
                            self.loop_edges.len()
                        ))
                    })
                })
                .collect::<Result<Vec<_>, _>>()?;
            signature.loops = Signature::new(loops);
        }
        self.loop_edges = requested.to_vec();
        Ok(self)
    }
}

/// Errors produced while constructing or transforming diagrams.
/// See [`NumeratorInterface`] for fallible source admission and a complete round trip.
#[derive(Debug, Error)]
pub enum DiagramError {
    #[error(transparent)]
    IntegralFamily(#[from] IntegralFamilyError),
    #[error("cannot expand UV counterterm: {0}")]
    UvExpansion(String),
    #[error("cannot determine superficial UV degree: {0}")]
    UvPowerCounting(String),
    #[error(transparent)]
    Model(#[from] ModelError),
    #[error("vertex {vertex} is outside a diagram with {vertices} vertices")]
    UnknownVertex { vertex: usize, vertices: usize },
    #[error("edge {edge} is outside a diagram with {edges} edges")]
    UnknownEdge { edge: usize, edges: usize },
    #[error("diagram contains duplicate external index {0}")]
    DuplicateExternalIndex(usize),
    #[error("diagram contains no external leg with index {0}")]
    UnknownExternalIndex(usize),
    #[error("external connection {connection} contains {legs} legs, expected one or two")]
    InvalidExternalConnectionSize { connection: usize, legs: usize },
    #[error("external connection {connection} contains two {state} legs")]
    InvalidExternalConnectionStates {
        connection: usize,
        state: &'static str,
    },
    #[error("invalid external state '{0}'")]
    InvalidExternalState(String),
    #[error("missing required DOT attribute '{attribute}' on {target}")]
    MissingDotAttribute {
        target: String,
        attribute: &'static str,
    },
    #[error("invalid DOT attribute '{attribute}' on {target}: {value}")]
    InvalidDotAttribute {
        target: String,
        attribute: &'static str,
        value: String,
    },
    #[error("external index {0} cannot be incremented while importing DOT")]
    DotExternalIndexOverflow(usize),
    #[error("failed to parse DOT: {0}")]
    DotParse(String),
    #[error(
        "diagram DOT model fingerprint {serialized} does not match supplied model structure {actual}; a legacy full fingerprint matches only an unchanged model"
    )]
    DotModelFingerprintMismatch {
        serialized: String,
        actual: ModelFingerprint,
    },
    #[error("failed to serialize or parse diagram JSON: {0}")]
    Json(#[from] serde_json::Error),
    #[error("failed to parse diagram {field} '{expression}': {message}")]
    SymbolicParse {
        field: &'static str,
        expression: String,
        message: String,
    },
    #[error("diagram model fingerprint {serialized} does not match supplied model {actual}")]
    ModelFingerprintMismatch {
        serialized: ModelFingerprint,
        actual: ModelFingerprint,
    },
    #[error(
        "vertex {vertex} interaction {interaction:?} has incident signature {actual:?}, expected {expected:?}"
    )]
    InteractionSignatureMismatch {
        vertex: usize,
        interaction: VertexRuleId,
        actual: Vec<(i64, Option<bool>)>,
        expected: Vec<(i64, Option<bool>)>,
    },
    #[error("external vertex {vertex} has degree {degree}, expected one")]
    InvalidExternalDegree { vertex: usize, degree: usize },
    #[error("edge {edge} connects two external vertices")]
    ExternalToExternalEdge { edge: usize },
    #[error("vertex {vertex} uses endpoint slot {slot} more than once")]
    DuplicateVertexSlot { vertex: usize, slot: usize },
    #[error("vertex {vertex} endpoint slots are {actual:?}, expected {expected:?}")]
    InvalidVertexSlots {
        vertex: usize,
        actual: Vec<usize>,
        expected: Vec<usize>,
    },
    #[error("external vertex {vertex} must have unit numerator")]
    ExternalVertexNumerator { vertex: usize },
    #[error("edge {edge} incident to an external vertex must have unit numerator")]
    ExternalEdgeNumerator { edge: usize },
    #[error(
        "cross-section external connections require at least one finalized physical cut or, for a selection-only diagram, the spectator cuts that selected it"
    )]
    MissingCrossSectionCuts,
    #[error("invalid spectator cut {cut}: {message}")]
    InvalidSpectatorCut { cut: usize, message: String },
    #[error("invalid physical cut {cut}: {message}")]
    InvalidCut { cut: usize, message: String },
    #[error("invalid topology threshold candidate {candidate}: {message}")]
    InvalidThresholdCandidate { candidate: usize, message: String },
    #[error(
        "diagram-wide numerator differs from the product of the vertex and edge numerator fragments"
    )]
    NumeratorFragmentMismatch,
    /// Source notation could not be encoded during tensor admission or transport.
    #[error("{operation}: {source}")]
    TensorCooking {
        operation: &'static str,
        #[source]
        source: Box<CookingError>,
    },
    /// A declared source port is not a supported tensor slot.
    #[error("{operation}: {source}")]
    TensorSlot {
        operation: &'static str,
        #[source]
        source: Box<SlotError>,
    },
    /// A transported tensor label is not a valid abstract index.
    #[error("{operation}: {source}")]
    TensorIndex {
        operation: &'static str,
        #[source]
        source: Box<AbstractIndexError>,
    },
    #[error("invalid diagram tensor: {0}")]
    Tensor(#[from] TensorInferenceError),
    #[error("incompatible diagram tensor product: {0}")]
    TensorComposition(#[from] TensorCompositionError),
    #[error("cannot replace the numerator of a diagram without an interaction vertex")]
    MissingNumeratorAnchor,
    #[error("diagram invariant failed while {operation}: {message}")]
    Invariant {
        operation: &'static str,
        message: String,
    },
    /// Native drawing settings were rejected by the scene configuration owner.
    #[error("invalid scene configuration: {0}")]
    SceneConfiguration(String),
    #[error("failed to format DOT")]
    Formatting(#[from] std::fmt::Error),
    #[error("the diagram has no loop-momentum basis")]
    MissingLoopMomentumBasis,
    #[error("invalid loop-momentum basis: {0}")]
    InvalidLoopMomentumBasis(String),
    #[error("serialized diagram ID {serialized} does not match its content-derived ID {actual}")]
    DiagramIdMismatch {
        serialized: DiagramId,
        actual: DiagramId,
    },
    #[error(
        "requested loop-momentum edges {requested:?} do not select the available basis {available:?}"
    )]
    InvalidLoopMomentumEdges {
        requested: Vec<EdgeId>,
        available: Vec<EdgeId>,
    },
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct DiagramSerde {
    id: DiagramId,
    model: ModelFingerprint,
    name: String,
    vertices: Vec<DiagramVertexSerde>,
    edges: Vec<(EdgeEndpoints, DiagramEdgeSerde)>,
    half_edge_order: Vec<DiagramHalfEdge>,
    symmetry_factor: u64,
    overall_factor: String,
    numerator: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    num_interface: Option<Vec<String>>,
    numerator_prefactor: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    numerator_prefactor_interface: Option<Vec<String>>,
    projector: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    projector_interface: Option<Vec<String>>,
    loop_momentum_basis: LoopMomentumBasis,
    cuts: Vec<DiagramCut>,
    topology_threshold_candidates: Vec<DiagramThresholdCandidate>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    spectator_cuts: Vec<DiagramSpectatorCut>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct DiagramVertexSerde {
    name: String,
    interaction: Option<VertexRuleId>,
    numerator: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    num_interface: Option<Vec<String>>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct DiagramEdgeSerde {
    external: Option<ExternalLeg>,
    is_dummy: bool,
    orientation: Orientation,
    particle: ParticleId,
    directed: bool,
    numerator: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    num_interface: Option<Vec<String>>,
    source_slot: VertexSlot,
    target_slot: VertexSlot,
}

/// Model-aware Feynman-diagram IR backed by Linnet's half-edge graph.
#[derive(Debug, Clone)]
pub struct FeynmanDiagram {
    model: Arc<Model>,
    id: DiagramId,
    name: String,
    graph: HedgeGraph<DiagramEdge, DiagramVertex>,
    symmetry_factor: u64,
    overall_factor: Atom,
    numerator: SymbolicTensor<PartialStructure>,
    numerator_prefactor: SymbolicTensor<PartialStructure>,
    projector: SymbolicTensor<PartialStructure>,
    loop_momentum_basis: LoopMomentumBasis,
    cuts: Vec<DiagramCut>,
    topology_threshold_candidates: Vec<DiagramThresholdCandidate>,
    spectator_cuts: Vec<DiagramSpectatorCut>,
    // Structural, routing, or numerator edits must invalidate this certificate.
    validation: OnceLock<()>,
    // Numerator and cut edits preserve the routing of the unchanged graph.
    routing_validation: OnceLock<()>,
}

impl Serialize for FeynmanDiagram {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        self.serde_view().serialize(serializer)
    }
}

impl FeynmanDiagram {
    pub fn builder(model: impl Into<Arc<Model>>, name: impl Into<String>) -> FeynmanDiagramBuilder {
        FeynmanDiagramBuilder::new(model, name)
    }

    pub fn model(&self) -> &Model {
        &self.model
    }

    pub fn model_arc(&self) -> Arc<Model> {
        Arc::clone(&self.model)
    }

    pub fn id(&self) -> DiagramId {
        self.id
    }

    pub fn name(&self) -> &str {
        &self.name
    }

    /// Return the raw automorphism order retained as generation provenance.
    ///
    /// This value is diagnostic only. [`Self::overall_factor`] is the
    /// authoritative symbolic weight and may also include grouping or fermion
    /// signs, so runtime consumers must not apply the symmetry factor again.
    pub fn symmetry_factor(&self) -> u64 {
        self.symmetry_factor
    }

    pub fn overall_factor(&self) -> &Atom {
        &self.overall_factor
    }

    /// The product of the local vertex and edge numerator fragments, each
    /// owning the contractions it closes; see [`DiagramVertex::scoped_numerator`].
    pub fn numerator(&self) -> &SymbolicTensor<PartialStructure> {
        &self.numerator
    }

    fn fragment_numerator(
        graph: &HedgeGraph<DiagramEdge, DiagramVertex>,
    ) -> Result<SymbolicTensor<PartialStructure>, DiagramError> {
        let fragments = graph
            .iter_edges()
            .map(|(_, edge, data)| data.data.scoped_numerator(edge))
            .chain(
                graph
                    .iter_nodes()
                    .map(|(node, _, vertex)| vertex.scoped_numerator(node)),
            )
            .collect::<Result<Vec<_>, _>>()?;
        Ok(SymbolicTensor::multiply_many(&fragments)?)
    }

    /// The product of the fragments as retained, in their shared source frame.
    /// Aggregates written before fragments owned their contractions use this
    /// frame. Fragments closing the same private label have no such product.
    fn unscoped_fragment_numerator(
        graph: &HedgeGraph<DiagramEdge, DiagramVertex>,
    ) -> Result<SymbolicTensor<PartialStructure>, DiagramError> {
        Ok(SymbolicTensor::multiply_many(
            graph
                .iter_edges()
                .map(|(_, _, edge)| &edge.data.numerator)
                .chain(graph.iter_nodes().map(|(_, _, vertex)| &vertex.numerator)),
        )?)
    }

    /// Whether `numerator` has the value of the fragment product `fragments`:
    /// identically, or with matching interfaces and exactly cancelling scalar
    /// coefficients of every tensor factor. Differently named private
    /// contractions are distinct factors, and incompatible interfaces return
    /// `Ok(false)`.
    ///
    /// # Errors
    ///
    /// Returns the tensor error if the operand occurrences are invalid or their
    /// difference cannot be collected by tensor factor.
    fn numerators_agree(
        fragments: &SymbolicTensor<PartialStructure>,
        numerator: &SymbolicTensor<PartialStructure>,
    ) -> Result<bool, DiagramError> {
        if ptr::eq(fragments, numerator) || fragments.same_value(numerator) {
            return Ok(true);
        }
        if !InterfaceInference::additive_interfaces_match(
            fragments.structure(),
            numerator.structure(),
        ) {
            return Ok(false);
        }
        // Artifact validation must also accept exact polynomial identities
        // in scalar coefficients. The conservative grouping proof leaves
        // those inconclusive; collect tensor factors first, then use the
        // existing exact-only scalar owner without expanding the numerator.
        let difference = fragments.try_sub(numerator)?;
        if difference.is_zero() {
            return Ok(true);
        }
        let coefficients = difference.coefficient_list(TensorCollectFilter::<0>::Tensors)?;
        let zero_settings = ZeroTestSettings::default()
            .finite_field_samples(0)
            .numerical_samples(0)
            .exact_fallback(true);
        Ok(coefficients.into_iter().all(|(tensor, coefficient)| {
            tensor.is_zero()
                || coefficient.is_zero()
                || coefficient.is_scalar()
                    && coefficient.expression().check_zero_with(&zero_settings)
                        == ConditionResult::True
        }))
    }

    /// Replace local numerator fragments in the finalized index frame and
    /// rebuild their product. Fragment edits preserve topology and routing.
    pub fn with_numerator_fragments(
        self,
        vertices: impl IntoIterator<Item = (VertexId, SymbolicTensor<PartialStructure>)>,
        edges: impl IntoIterator<Item = (EdgeId, SymbolicTensor<PartialStructure>)>,
    ) -> Result<Self, DiagramError> {
        self.replace_numerator_fragments(
            vertices
                .into_iter()
                .map(|(vertex, numerator)| (vertex, numerator, None)),
            edges
                .into_iter()
                .map(|(edge, numerator)| (edge, numerator, None)),
        )
    }

    /// Replace local numerator fragments when the caller has already cached each
    /// fragment's owner-scoped counterpart (see [`DiagramVertex::scoped_numerator`]
    /// and [`DiagramEdge::scoped_numerator`]).
    pub fn with_prescoped_numerator_fragments(
        self,
        vertices: impl IntoIterator<
            Item = (
                VertexId,
                SymbolicTensor<PartialStructure>,
                SymbolicTensor<PartialStructure>,
            ),
        >,
        edges: impl IntoIterator<
            Item = (
                EdgeId,
                SymbolicTensor<PartialStructure>,
                SymbolicTensor<PartialStructure>,
            ),
        >,
    ) -> Result<Self, DiagramError> {
        self.replace_numerator_fragments(
            vertices
                .into_iter()
                .map(|(vertex, numerator, scoped)| (vertex, numerator, Some(scoped))),
            edges
                .into_iter()
                .map(|(edge, numerator, scoped)| (edge, numerator, Some(scoped))),
        )
    }

    fn replace_numerator_fragments(
        mut self,
        vertices: impl IntoIterator<
            Item = (
                VertexId,
                SymbolicTensor<PartialStructure>,
                Option<SymbolicTensor<PartialStructure>>,
            ),
        >,
        edges: impl IntoIterator<
            Item = (
                EdgeId,
                SymbolicTensor<PartialStructure>,
                Option<SymbolicTensor<PartialStructure>>,
            ),
        >,
    ) -> Result<Self, DiagramError> {
        self.validation.take();
        let mut scoped_vertices = vec![None; self.graph.n_nodes()];
        for (vertex, numerator, scoped) in vertices {
            if vertex.0 >= self.graph.n_nodes() {
                return Err(DiagramError::UnknownVertex {
                    vertex: vertex.0,
                    vertices: self.graph.n_nodes(),
                });
            }
            self.graph[NodeIndex(vertex.0)].numerator = numerator;
            scoped_vertices[vertex.0] = scoped;
        }
        let mut scoped_edges = vec![None; self.graph.n_edges()];
        for (edge, numerator, scoped) in edges {
            if edge.0 >= self.graph.n_edges() {
                return Err(DiagramError::UnknownEdge {
                    edge: edge.0,
                    edges: self.graph.n_edges(),
                });
            }
            self.graph[EdgeIndex(edge.0)].numerator = numerator;
            scoped_edges[edge.0] = scoped;
        }
        for (_, edge, data) in self.graph.iter_edges() {
            if scoped_edges[edge.0].is_none() {
                scoped_edges[edge.0] = Some(data.data.scoped_numerator(edge)?);
            }
        }
        for (node, _, vertex) in self.graph.iter_nodes() {
            if scoped_vertices[node.0].is_none() {
                scoped_vertices[node.0] = Some(vertex.scoped_numerator(node)?);
            }
        }
        self.numerator = SymbolicTensor::multiply_many(
            scoped_edges
                .iter()
                .chain(&scoped_vertices)
                .map(|entry| entry.as_ref().expect("every fragment slot is populated")),
        )?;
        self.validate_with_fragment_numerator(Some(&self.numerator))?;
        Ok(self)
    }

    /// Product of internal quadratic propagators in GammaLoop's tagged form.
    ///
    /// Each `denom(edge, Q(edge), mass², Q(edge)² - mass²)` uses the symbolic
    /// dimension `gammalooprs::dim` and the same momenta as the numerator. Masses
    /// remain symbolic except the UFO `ZERO` parameter. External carriers,
    /// widths, and an imaginary prescription are excluded. Custom UFO
    /// propagator denominators are not instantiated here.
    pub fn denominator_expression(&self) -> Result<Atom, DiagramError> {
        self.denominator_of(&self.internal_subgraph(), &BTreeMap::new())
    }

    /// Global numerator multiplier supplied by the generation request.
    pub fn numerator_prefactor(&self) -> &SymbolicTensor<PartialStructure> {
        &self.numerator_prefactor
    }

    /// External-state projector applied to the generated numerator.
    pub fn projector(&self) -> &SymbolicTensor<PartialStructure> {
        &self.projector
    }

    /// The routing selected during diagram finalization.
    pub fn loop_momentum_basis(&self) -> &LoopMomentumBasis {
        &self.loop_momentum_basis
    }

    /// Physical cut partitions retained by cross-section generation.
    pub fn cuts(&self) -> &[DiagramCut] {
        &self.cuts
    }

    /// Physical final-state particles in the stored order of a finalized cut.
    ///
    /// The native left side contains the incoming endpoint of each sewn initial
    /// state. A source endpoint on that side carries the stored species into
    /// the final state; a target endpoint carries its antiparticle. The same
    /// orientation determines the positive-energy cut momentum routing.
    pub fn cut_particles(&self, cut: &DiagramCut) -> Result<Vec<ParticleId>, DiagramError> {
        cut.cut
            .iter()
            .map(|half| {
                if self.half_edge_id(*half).is_none() {
                    return Err(DiagramError::Invariant {
                        operation: "reading cut particles",
                        message: format!("cut references missing half-edge {half:?}"),
                    });
                }
                let particle = self.graph[EdgeIndex(half.edge.0)].particle;
                Ok(match half.endpoint {
                    DiagramEndpoint::Source => particle,
                    DiagramEndpoint::Target => self.model.particle_by_id(particle)?.antiparticle,
                })
            })
            .collect()
    }

    /// Complete topology-only s-channel inventory used for threshold construction.
    pub fn topology_threshold_candidates(&self) -> &[DiagramThresholdCandidate] {
        &self.topology_threshold_candidates
    }

    /// Spectator cuts that selected a selection-only cross-section diagram.
    ///
    /// Invariant, enforced by [`Self::validate`]: a diagram with paired
    /// external connections has either at least one physical cut, or is
    /// selection-only, with a non-empty list of the spectator cuts that
    /// selected it; never neither. A selection-only diagram has no physical
    /// cuts and no threshold candidates, and a diagram without paired external
    /// connections has no spectator cuts. Selection-only diagrams support
    /// listing, display, export and re-import; amplitude and integrand
    /// construction refuse them, since physical-cut finalization for spectators
    /// does not exist.
    pub fn spectator_cuts(&self) -> &[DiagramSpectatorCut] {
        &self.spectator_cuts
    }

    /// Whether only spectator cuts selected this cross-section diagram.
    pub fn is_selection_only(&self) -> bool {
        !self.spectator_cuts.is_empty()
    }

    /// Replace the spectator cuts of a selection-only diagram and refresh its ID.
    pub fn with_spectator_cuts(
        mut self,
        mut spectator_cuts: Vec<DiagramSpectatorCut>,
    ) -> Result<Self, DiagramError> {
        for cut in &mut spectator_cuts {
            cut.normalize();
        }
        spectator_cuts.sort();
        spectator_cuts.dedup();
        self.spectator_cuts = spectator_cuts;
        self.validation.take();
        self.validate()?;
        self.id = DiagramId::from_key(self.model.fingerprint(), &self.structural_key()?)?;
        Ok(self)
    }

    pub fn underlying(&self) -> &HedgeGraph<DiagramEdge, DiagramVertex> {
        &self.graph
    }

    pub fn vertices(&self) -> impl Iterator<Item = (VertexId, &DiagramVertex)> {
        self.graph
            .iter_nodes()
            .map(|(id, _, vertex)| (VertexId(id.0), vertex))
    }

    pub fn edges(&self) -> impl Iterator<Item = (EdgeId, EdgeEndpoints, &DiagramEdge)> {
        self.graph.iter_edges().map(|(pair, id, data)| {
            let endpoints = match pair {
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                    EdgeEndpoints {
                        source: Some(VertexId(self.graph.node_id(source).0)),
                        target: Some(VertexId(self.graph.node_id(sink).0)),
                    }
                }
                HedgePair::Unpaired { hedge, flow } => {
                    let vertex = Some(VertexId(self.graph.node_id(hedge).0));
                    match flow {
                        Flow::Source => EdgeEndpoints {
                            source: vertex,
                            target: None,
                        },
                        Flow::Sink => EdgeEndpoints {
                            source: None,
                            target: vertex,
                        },
                    }
                }
            };
            (EdgeId(id.0), endpoints, data.data)
        })
    }

    pub fn vertex(&self, id: impl Into<Option<VertexId>>) -> Option<&DiagramVertex> {
        id.into()
            .and_then(|id| (id.0 < self.graph.n_nodes()).then(|| &self.graph[NodeIndex(id.0)]))
    }

    /// Transform vertex and edge metadata without changing the diagram
    /// topology or stable identifiers.
    pub fn map_data<V, E>(&self, mut map_vertex: V, mut map_edge: E) -> Result<Self, DiagramError>
    where
        V: FnMut(VertexId, &DiagramVertex) -> DiagramVertex,
        E: FnMut(EdgeId, EdgeEndpoints, &DiagramEdge) -> DiagramEdge,
    {
        let mut diagram = self.clone();
        diagram.validation.take();
        diagram.routing_validation.take();
        let endpoints = self
            .edges()
            .map(|(id, endpoints, _)| (id, endpoints))
            .collect::<BTreeMap<_, _>>();
        diagram.graph = self.graph.clone().map(
            |_, id, vertex| map_vertex(VertexId(id.0), &vertex),
            |_, _, _, id, edge| {
                edge.map(|edge| map_edge(EdgeId(id.0), endpoints[&EdgeId(id.0)], &edge))
            },
            |_, data| data,
        );
        diagram.id = DiagramId::from_key(diagram.model.fingerprint(), &diagram.structural_key()?)?;
        Ok(diagram)
    }

    /// Build a deterministic key for the model-resolved colored topology.
    ///
    /// Canonical labeling is delegated to Symbolica's graph implementation.
    /// Particle/antiparticle edge representations are normalized so reversing
    /// a directed edge with [`Self::reverse_edge`] does not change the key.
    pub fn canonical_key(&self) -> Result<CanonicalDiagramKey, DiagramError> {
        self.validate()?;
        self.canonical_key_impl(true)
    }

    fn structural_key(&self) -> Result<CanonicalDiagramKey, DiagramError> {
        self.canonical_key_impl(false)
    }

    fn canonical_key_impl(
        &self,
        normalize_particle_orientation: bool,
    ) -> Result<CanonicalDiagramKey, DiagramError> {
        let mut graph = CanonicalGraph::new();
        for (_, vertex) in self.vertices() {
            graph.add_node(CanonicalDiagramVertex::Diagram {
                interaction: vertex.interaction,
                external: None,
            });
        }
        let endpoints = self
            .edges()
            .map(|(edge, endpoints, _)| (edge, endpoints))
            .collect::<BTreeMap<_, _>>();
        for cut in &self.cuts {
            let left = graph.add_node(CanonicalDiagramVertex::CutSide {
                side: CanonicalCutSide::Left,
                coupling_orders: cut.left.coupling_orders.clone(),
                loop_count: cut.left.loop_count,
            });
            let right = graph.add_node(CanonicalDiagramVertex::CutSide {
                side: CanonicalCutSide::Right,
                coupling_orders: cut.right.coupling_orders.clone(),
                loop_count: cut.right.loop_count,
            });
            graph
                .add_edge(left, right, false, CanonicalEdgeColor::CutPair)
                .map_err(|error| DiagramError::Invariant {
                    operation: "deriving the diagram ID",
                    message: error.to_string(),
                })?;
            for (side, half_edges) in [(left, &cut.left.half_edges), (right, &cut.right.half_edges)]
            {
                let vertices = half_edges
                    .iter()
                    .filter_map(|half_edge| {
                        endpoints.get(&half_edge.edge).and_then(|endpoints| {
                            match half_edge.endpoint {
                                DiagramEndpoint::Source => endpoints.source,
                                DiagramEndpoint::Target => endpoints.target,
                            }
                        })
                    })
                    .collect::<BTreeSet<_>>();
                for vertex in vertices {
                    graph
                        .add_edge(side, vertex.0, false, CanonicalEdgeColor::CutMembership)
                        .map_err(|error| DiagramError::Invariant {
                            operation: "encoding canonical cut membership",
                            message: error.to_string(),
                        })?;
                }
            }
        }
        for candidate in &self.topology_threshold_candidates {
            let left = graph.add_node(CanonicalDiagramVertex::TopologyThresholdSide {
                side: CanonicalCutSide::Left,
            });
            let right = graph.add_node(CanonicalDiagramVertex::TopologyThresholdSide {
                side: CanonicalCutSide::Right,
            });
            graph
                .add_edge(left, right, false, CanonicalEdgeColor::CutPair)
                .map_err(|error| DiagramError::Invariant {
                    operation: "deriving the diagram ID",
                    message: error.to_string(),
                })?;
            for (side, half_edges) in [(left, &candidate.left), (right, &candidate.right)] {
                let vertices = half_edges
                    .iter()
                    .filter_map(|half_edge| {
                        endpoints.get(&half_edge.edge).and_then(|endpoints| {
                            match half_edge.endpoint {
                                DiagramEndpoint::Source => endpoints.source,
                                DiagramEndpoint::Target => endpoints.target,
                            }
                        })
                    })
                    .collect::<BTreeSet<_>>();
                for vertex in vertices {
                    graph
                        .add_edge(side, vertex.0, false, CanonicalEdgeColor::CutMembership)
                        .map_err(|error| DiagramError::Invariant {
                            operation: "encoding canonical topology-threshold membership",
                            message: error.to_string(),
                        })?;
                }
            }
        }
        // Spectators are labelled by external connection, which edge colors
        // already carry; crossed edges join each side to its endpoint vertex.
        // Validation requires a record to cross every edge between its near
        // and far vertices, so these memberships determine its crossed edges.
        for spectator_cut in &self.spectator_cuts {
            let left = graph.add_node(CanonicalDiagramVertex::SpectatorCutSide {
                side: CanonicalCutSide::Left,
                spectators: spectator_cut.left_spectators.clone(),
            });
            let right = graph.add_node(CanonicalDiagramVertex::SpectatorCutSide {
                side: CanonicalCutSide::Right,
                spectators: spectator_cut.right_spectators.clone(),
            });
            graph
                .add_edge(left, right, false, CanonicalEdgeColor::CutPair)
                .map_err(|error| DiagramError::Invariant {
                    operation: "deriving the diagram ID",
                    message: error.to_string(),
                })?;
            let mut memberships = BTreeSet::new();
            for half_edge in &spectator_cut.cut {
                let Some(endpoints) = endpoints.get(&half_edge.edge) else {
                    continue;
                };
                let (near, far) = match half_edge.endpoint {
                    DiagramEndpoint::Source => (endpoints.source, endpoints.target),
                    DiagramEndpoint::Target => (endpoints.target, endpoints.source),
                };
                memberships.extend(near.map(|vertex| (left, vertex.0)));
                memberships.extend(far.map(|vertex| (right, vertex.0)));
            }
            for (side, vertex) in memberships {
                graph
                    .add_edge(side, vertex, false, CanonicalEdgeColor::CutMembership)
                    .map_err(|error| DiagramError::Invariant {
                        operation: "encoding canonical spectator-cut membership",
                        message: error.to_string(),
                    })?;
            }
        }
        for (edge_id, endpoints, edge) in self.edges() {
            let mut particle = edge.particle;
            let mut external = edge.external.clone();
            if let Some(leg) = &mut external {
                leg.name.clear();
            }
            let mut terminal = || {
                graph.add_node(CanonicalDiagramVertex::Diagram {
                    interaction: None,
                    external: external.clone(),
                })
            };
            let (mut source, mut target) = (
                endpoints.source.map_or_else(&mut terminal, |v| v.0),
                endpoints.target.map_or_else(&mut terminal, |v| v.0),
            );
            let (mut source_slot, mut target_slot) = (edge.source_slot, edge.target_slot);
            if normalize_particle_orientation {
                let (resolved, base) = self.resolve_particle(edge_id, edge)?;
                particle = base;
                if edge.directed && resolved.is_antiparticle() {
                    std::mem::swap(&mut source, &mut target);
                    std::mem::swap(&mut source_slot, &mut target_slot);
                }
            }
            graph
                .add_edge(
                    source,
                    target,
                    edge.directed,
                    CanonicalEdgeColor::Diagram {
                        particle,
                        external,
                        is_dummy: edge.is_dummy,
                        source_slot,
                        target_slot,
                    },
                )
                .map_err(|error| DiagramError::Invariant {
                    operation: "canonicalizing the diagram",
                    message: error.to_string(),
                })?;
        }
        let graph = graph.canonize().graph;
        Ok(CanonicalDiagramKey {
            vertices: graph.nodes().iter().map(|node| node.data.clone()).collect(),
            edges: graph
                .edges()
                .iter()
                .map(|edge| {
                    let endpoints = EdgeEndpoints {
                        source: Some(VertexId(edge.vertices.0)),
                        target: Some(VertexId(edge.vertices.1)),
                    };
                    match &edge.data {
                        CanonicalEdgeColor::Diagram {
                            particle,
                            external,
                            is_dummy,
                            source_slot,
                            target_slot,
                        } => CanonicalDiagramEdge::Diagram {
                            endpoints,
                            particle: *particle,
                            external: external.clone(),
                            is_dummy: *is_dummy,
                            directed: edge.directed,
                            source_slot: *source_slot,
                            target_slot: *target_slot,
                        },
                        CanonicalEdgeColor::CutPair => CanonicalDiagramEdge::CutPair { endpoints },
                        CanonicalEdgeColor::CutMembership => {
                            CanonicalDiagramEdge::CutMembership { endpoints }
                        }
                    }
                })
                .collect(),
        })
    }

    /// Reverse a directed edge while preserving its physical particle flow.
    ///
    /// Reversal swaps the endpoints and replaces the referenced particle with
    /// its antiparticle. Undirected edges are unchanged. The returned diagram
    /// is fully model-validated and retains all stable identifiers.
    pub fn reverse_edge(&self, edge_id: EdgeId) -> Result<Self, DiagramError> {
        self.validate()?;
        let Some((_, _, selected)) = self.edges().find(|(id, _, _)| *id == edge_id) else {
            return Err(DiagramError::UnknownEdge {
                edge: edge_id.0,
                edges: self.graph.n_edges(),
            });
        };
        if !selected.directed {
            return Ok(self.clone());
        }

        let (particle, _) = self.resolve_particle(edge_id, selected)?;
        let antiparticle = self.model.antiparticle(particle)?;
        let antiparticle = self.model.particle_id(&antiparticle.name)?;
        let reverse_half_edge = |half_edge: &mut DiagramHalfEdge| {
            if half_edge.edge == edge_id {
                half_edge.endpoint = match half_edge.endpoint {
                    DiagramEndpoint::Source => DiagramEndpoint::Target,
                    DiagramEndpoint::Target => DiagramEndpoint::Source,
                };
            }
        };
        let mut cuts = self.cuts.clone();
        for cut in &mut cuts {
            for half_edge in &mut cut.cut {
                reverse_half_edge(half_edge);
            }
            for half_edge in &mut cut.left.half_edges {
                reverse_half_edge(half_edge);
            }
            for half_edge in &mut cut.right.half_edges {
                reverse_half_edge(half_edge);
            }
        }
        let mut topology_threshold_candidates = self.topology_threshold_candidates.clone();
        for candidate in &mut topology_threshold_candidates {
            for half_edge in &mut candidate.cut {
                reverse_half_edge(half_edge);
            }
            for half_edge in &mut candidate.left {
                reverse_half_edge(half_edge);
            }
            for half_edge in &mut candidate.right {
                reverse_half_edge(half_edge);
            }
        }
        let mut spectator_cuts = self.spectator_cuts.clone();
        for spectator_cut in &mut spectator_cuts {
            for half_edge in &mut spectator_cut.cut {
                reverse_half_edge(half_edge);
            }
        }
        let mut builder = Self::builder(Arc::clone(&self.model), &self.name)
            .symmetry_factor(self.symmetry_factor)
            .overall_factor(self.overall_factor.clone())
            .numerator(self.numerator.clone())
            .numerator_prefactor(self.numerator_prefactor.clone())
            .projector(self.projector.clone())
            .cuts(cuts)
            .topology_threshold_candidates(topology_threshold_candidates)
            .spectator_cuts(spectator_cuts);
        for (_, vertex) in self.vertices() {
            builder.add_vertex(vertex.clone());
        }
        for (id, endpoints, edge) in self.edges() {
            if id == edge_id {
                let mut reversed = edge.clone();
                reversed.particle = antiparticle;
                builder.add_edge_with_slots(
                    endpoints.target,
                    endpoints.source,
                    reversed,
                    edge.target_slot,
                    edge.source_slot,
                )?;
            } else {
                builder.add_edge_with_slots(
                    endpoints.source,
                    endpoints.target,
                    edge.clone(),
                    edge.source_slot,
                    edge.target_slot,
                )?;
            }
        }
        let reversed = builder
            .build()?
            .with_loop_momentum_edges(&self.loop_momentum_basis.loop_edges)?;
        reversed.validate()?;
        Ok(reversed)
    }

    /// Atomically relabel external indices, leaving unspecified legs unchanged.
    pub fn relabel_external_legs(
        &self,
        relabeling: &BTreeMap<usize, usize>,
    ) -> Result<Self, DiagramError> {
        let external_indices: BTreeSet<_> = self
            .edges()
            .filter_map(|(_, _, edge)| edge.external.as_ref().map(|leg| leg.index))
            .collect();
        if let Some(index) = relabeling
            .keys()
            .find(|index| !external_indices.contains(index))
        {
            return Err(DiagramError::UnknownExternalIndex(*index));
        }

        let diagram = self.map_data(
            |_, vertex| vertex.clone(),
            |_, _, edge| {
                let mut edge = edge.clone();
                if let Some(external) = &mut edge.external
                    && let Some(index) = relabeling.get(&external.index)
                {
                    external.index = *index;
                }
                edge
            },
        )?;
        diagram.validate()?;
        Ok(diagram)
    }

    /// Return this diagram with a finalized deterministic name.
    pub fn with_name(mut self, name: impl Into<String>) -> Self {
        self.name = name.into();
        self
    }

    /// Return this diagram with a finalized numerator-independent multiplier.
    pub fn with_overall_factor(mut self, factor: Atom) -> Self {
        self.overall_factor = factor;
        self
    }

    /// Return this diagram with a replacement scalar or tensor numerator.
    ///
    /// The replacement becomes the numerator fragment of the first
    /// interaction vertex; every other vertex and edge fragment becomes one.
    /// This keeps the aggregate numerator authoritative while preserving the
    /// interaction and particle assignments needed to interpret the topology.
    /// A diagram without an interaction vertex cannot own such a replacement.
    /// Diagram IDs identify the model-resolved topology and remain unchanged.
    pub fn with_numerator(
        self,
        numerator: SymbolicTensor<PartialStructure>,
    ) -> Result<Self, DiagramError> {
        let one = SymbolicTensor::infer(Atom::one())?;
        let anchor = self
            .vertices()
            .map(|(id, _)| id)
            .next()
            .ok_or(DiagramError::MissingNumeratorAnchor)?;
        let vertices = self
            .vertices()
            .map(|(id, _)| {
                (
                    id,
                    if id == anchor {
                        numerator.clone()
                    } else {
                        one.clone()
                    },
                )
            })
            .collect::<Vec<_>>();
        let edges = self
            .edges()
            .map(|(id, _, _)| (id, one.clone()))
            .collect::<Vec<_>>();
        self.with_numerator_fragments(vertices, edges)
    }

    /// Replace the global numerator multiplier in the finalized index frame.
    ///
    /// Local numerator fragments, their aggregate, topology and routing remain
    /// unchanged. This replaces the previous multiplier without multiplying it
    /// into the local fragments or re-inferring its logical ports and proofs.
    pub fn with_numerator_prefactor(mut self, prefactor: SymbolicTensor<PartialStructure>) -> Self {
        self.numerator_prefactor = prefactor;
        self
    }

    /// Return this diagram with a replacement external-state projector.
    ///
    /// The projector is numerator payload and therefore does not alter the
    /// topology-derived diagram ID.
    pub fn with_projector(mut self, projector: SymbolicTensor<PartialStructure>) -> Self {
        self.projector = projector;
        self
    }

    /// Replace the finalized physical cuts and refresh the content-derived ID.
    ///
    /// Installing physical cuts supersedes a selection-only state, so any
    /// spectator cuts are dropped when `cuts` is non-empty.
    pub fn with_cuts(mut self, mut cuts: Vec<DiagramCut>) -> Result<Self, DiagramError> {
        if !cuts.is_empty() {
            self.spectator_cuts.clear();
        }
        for cut in &mut cuts {
            cut.cut.sort();
            cut.cut.dedup();
            cut.left.half_edges.sort();
            cut.left.half_edges.dedup();
            cut.right.half_edges.sort();
            cut.right.half_edges.dedup();
        }
        cuts.sort_by_cached_key(|cut| self.cut_order_key(&cut.cut));
        cuts.dedup();
        self.cuts = cuts;
        self.validation.take();
        self.validate()?;
        self.id = DiagramId::from_key(self.model.fingerprint(), &self.structural_key()?)?;
        Ok(self)
    }

    /// Replace the complete topology-only threshold inventory.
    pub fn with_topology_threshold_candidates(
        mut self,
        mut candidates: Vec<DiagramThresholdCandidate>,
    ) -> Result<Self, DiagramError> {
        for candidate in &mut candidates {
            candidate.cut.sort();
            candidate.cut.dedup();
            candidate.left.sort();
            candidate.left.dedup();
            candidate.right.sort();
            candidate.right.dedup();
        }
        let ignored = self.initial_state_tree().0;
        for candidate in &mut candidates {
            candidate.left.retain(|half_edge| {
                self.half_edge_id(*half_edge)
                    .is_none_or(|hedge| !ignored.includes(&hedge))
            });
            candidate.right.retain(|half_edge| {
                self.half_edge_id(*half_edge)
                    .is_none_or(|hedge| !ignored.includes(&hedge))
            });
        }
        candidates.sort_by_cached_key(|candidate| self.cut_order_key(&candidate.cut));
        candidates.dedup();
        self.topology_threshold_candidates = candidates;
        self.validation.take();
        self.validate()?;
        self.id = DiagramId::from_key(self.model.fingerprint(), &self.structural_key()?)?;
        Ok(self)
    }

    /// Install topology-only threshold candidates from complete half-edge partitions.
    pub fn with_topology_threshold_partitions(
        self,
        partitions: Vec<(Vec<DiagramHalfEdge>, Vec<DiagramHalfEdge>)>,
    ) -> Result<Self, DiagramError> {
        let vertex_half_edges = self.vertex_half_edges();
        let ignored = self.initial_state_tree().0;
        let retained = |half_edge: &DiagramHalfEdge| {
            self.half_edge_id(*half_edge)
                .is_none_or(|hedge| !ignored.includes(&hedge))
        };
        let candidates = partitions
            .into_iter()
            .enumerate()
            .map(|(candidate, (mut left, mut right))| {
                left.retain(retained);
                right.retain(retained);
                self.cut_from_partitions(
                    candidate,
                    &left,
                    &right,
                    &vertex_half_edges,
                    Some(&ignored),
                )
                .map(|cut| DiagramThresholdCandidate {
                    cut: cut.cut,
                    left: cut.left.half_edges,
                    right: cut.right.half_edges,
                })
                .map_err(|error| match error {
                    DiagramError::InvalidCut { message, .. } => {
                        DiagramError::InvalidThresholdCandidate { candidate, message }
                    }
                    error => error,
                })
            })
            .collect::<Result<Vec<_>, _>>()?;
        self.with_topology_threshold_candidates(candidates)
    }

    /// Install physical cuts from authoritative left/right half-edge partitions.
    ///
    /// The oriented crossing endpoints, coupling-order summaries, and loop
    /// counts are derived from this diagram's finalized topology. This is the
    /// appropriate constructor when a valid partition is transported onto an
    /// isomorphic representative whose interaction assignment may differ.
    /// Supplied half-edge IDs must already use this diagram's edge-ID frame.
    pub fn with_cut_partitions(
        self,
        partitions: Vec<(Vec<DiagramHalfEdge>, Vec<DiagramHalfEdge>)>,
    ) -> Result<Self, DiagramError> {
        let vertex_half_edges = self.vertex_half_edges();
        let cuts = partitions
            .into_iter()
            .enumerate()
            .map(|(cut, (left, right))| {
                self.cut_from_partitions(cut, &left, &right, &vertex_half_edges, None)
            })
            .collect::<Result<Vec<_>, _>>()?;
        self.with_cuts(cuts)
    }

    /// Resolve a stable endpoint reference to its native Linnet half-edge.
    pub fn half_edge_id(
        &self,
        half_edge: DiagramHalfEdge,
    ) -> Option<linnet::half_edge::involution::Hedge> {
        if half_edge.edge.0 >= self.graph.n_edges() {
            return None;
        }
        let pair = self.graph[&EdgeIndex(half_edge.edge.0)].1;
        match (pair, half_edge.endpoint) {
            (
                HedgePair::Paired { source, .. } | HedgePair::Split { source, .. },
                DiagramEndpoint::Source,
            ) => Some(source),
            (
                HedgePair::Paired { sink, .. } | HedgePair::Split { sink, .. },
                DiagramEndpoint::Target,
            ) => Some(sink),
            (
                HedgePair::Unpaired {
                    hedge,
                    flow: Flow::Source,
                },
                DiagramEndpoint::Source,
            )
            | (
                HedgePair::Unpaired {
                    hedge,
                    flow: Flow::Sink,
                },
                DiagramEndpoint::Target,
            ) => Some(hedge),
            _ => None,
        }
    }

    /// Enumerate existing half-edges, in their native channel order.
    pub fn half_edges(&self) -> impl Iterator<Item = DiagramHalfEdge> + '_ {
        self.graph.iter_hedges().map(|(hedge, _)| DiagramHalfEdge {
            edge: EdgeId(self.graph[&hedge].0),
            endpoint: if self.graph.flow(hedge) == Flow::Source {
                DiagramEndpoint::Source
            } else {
                DiagramEndpoint::Target
            },
        })
    }

    fn vertex_half_edges(&self) -> Vec<Vec<DiagramHalfEdge>> {
        let mut result = vec![Vec::new(); self.graph.n_nodes()];
        for half_edge in self.half_edges() {
            let hedge = self.half_edge_id(half_edge).expect("existing half-edge");
            result[self.graph.node_id(hedge).0].push(half_edge);
        }
        result
    }

    fn summarize_cut_side(
        &self,
        half_edges: &BTreeSet<DiagramHalfEdge>,
        vertex_half_edges: &[Vec<DiagramHalfEdge>],
    ) -> Result<DiagramCutSide, DiagramError> {
        use linnet::half_edge::subgraph::ModifySubSet;
        let mut selected = self.graph.empty_subgraph::<SuBitGraph>();
        for half_edge in half_edges {
            if let Some(hedge) = self.half_edge_id(*half_edge) {
                selected.add(hedge);
            }
        }
        let mut coupling_orders = BTreeMap::new();
        for (vertex, incident) in vertex_half_edges.iter().enumerate() {
            if incident.iter().any(|edge| half_edges.contains(edge))
                && let Some(rule) = self.vertex(VertexId(vertex)).and_then(|v| v.interaction)
            {
                for (name, order) in self
                    .model
                    .vertex_rule_by_id(rule)?
                    .coupling_orders(&self.model)
                {
                    *coupling_orders.entry(name).or_insert(0) += order;
                }
            }
        }
        Ok(DiagramCutSide {
            half_edges: half_edges.iter().copied().collect(),
            coupling_orders,
            loop_count: self.graph.cyclotomatic_number(&selected),
        })
    }

    fn cut_from_partitions(
        &self,
        cut: usize,
        left_half_edges: &[DiagramHalfEdge],
        right_half_edges: &[DiagramHalfEdge],
        vertex_half_edges: &[Vec<DiagramHalfEdge>],
        ignored: Option<&SuBitGraph>,
    ) -> Result<DiagramCut, DiagramError> {
        let left = left_half_edges.iter().copied().collect::<BTreeSet<_>>();
        let right = right_half_edges.iter().copied().collect::<BTreeSet<_>>();
        if left.len() != left_half_edges.len() || right.len() != right_half_edges.len() {
            return Err(DiagramError::InvalidCut {
                cut,
                message: "half-edge sets contain duplicates".to_owned(),
            });
        }
        let is_ignored = |half_edge: &DiagramHalfEdge| {
            ignored.is_some_and(|ignored| {
                self.half_edge_id(*half_edge)
                    .is_some_and(|hedge| ignored.includes(&hedge))
            })
        };
        let universe = self
            .half_edges()
            .filter(|half_edge| !is_ignored(half_edge))
            .collect::<BTreeSet<_>>();
        if !left.is_disjoint(&right)
            || left.union(&right).copied().collect::<BTreeSet<_>>() != universe
        {
            return Err(DiagramError::InvalidCut {
                cut,
                message: format!(
                    "left and right half-edge partitions are not disjoint and complementary (missing {:?}, overlap {:?}, outside {:?})",
                    universe
                        .difference(&left.union(&right).copied().collect())
                        .collect::<Vec<_>>(),
                    left.intersection(&right).collect::<Vec<_>>(),
                    left.union(&right)
                        .filter(|half| !universe.contains(half))
                        .collect::<Vec<_>>()
                ),
            });
        }

        // Threshold normalization removes complete initial-state attachment
        // crowns from the side sets, but their internal bridge crossings remain.
        // Recover their side from the surviving paired initial endpoints. A
        // generated candidate uses incoming/target on the left; a globally
        // mirrored partition uses the opposite convention.
        let mut ignored_left = BTreeSet::new();
        let mut ignored_right = BTreeSet::new();
        if ignored.is_some() {
            let mut crown_anchors = BTreeMap::new();
            let mut incoming_on_left = None;
            for (edge, endpoints, data) in self.edges() {
                if data.external.is_none() {
                    continue;
                }
                let (Some(source), Some(target)) = (endpoints.source, endpoints.target) else {
                    continue;
                };
                for (vertex, endpoint) in [
                    (source, DiagramEndpoint::Source),
                    (target, DiagramEndpoint::Target),
                ] {
                    let half_edge = DiagramHalfEdge { edge, endpoint };
                    let side = if left.contains(&half_edge) {
                        Some(endpoint == DiagramEndpoint::Target)
                    } else if right.contains(&half_edge) {
                        Some(endpoint == DiagramEndpoint::Source)
                    } else {
                        None
                    };
                    if let Some(side) = side
                        && incoming_on_left
                            .replace(side)
                            .is_some_and(|old| old != side)
                    {
                        return Err(DiagramError::InvalidCut {
                            cut,
                            message:
                                "paired initial endpoints disagree about the threshold orientation"
                                    .into(),
                        });
                    }
                    if is_ignored(&half_edge)
                        && crown_anchors
                            .insert(vertex.0, endpoint)
                            .is_some_and(|old| old != endpoint)
                    {
                        return Err(DiagramError::InvalidCut {
                            cut,
                            message: format!(
                                "removed initial-state vertex {} belongs to both sides",
                                vertex.0
                            ),
                        });
                    }
                }
            }
            // If normalization removed every initial endpoint, use the
            // canonical incoming-left convention of generated candidates.
            let incoming_on_left = incoming_on_left.unwrap_or(true);
            for (vertex, incident) in vertex_half_edges.iter().enumerate() {
                if !incident.iter().any(&is_ignored) {
                    continue;
                }
                if !incident.iter().all(&is_ignored) {
                    return Err(DiagramError::Invariant {
                        operation: "recovering threshold attachment sides",
                        message: format!(
                            "initial-state selection contains only part of vertex {vertex}"
                        ),
                    });
                }
                let anchor = crown_anchors
                    .get(&vertex)
                    .ok_or_else(|| DiagramError::Invariant {
                        operation: "recovering threshold attachment sides",
                        message: format!(
                            "removed vertex {vertex} has no paired initial-state endpoint"
                        ),
                    })?;
                if (*anchor == DiagramEndpoint::Target) == incoming_on_left {
                    ignored_left.extend(incident.iter().copied());
                } else {
                    ignored_right.extend(incident.iter().copied());
                }
            }
        }

        let mut oriented = BTreeSet::new();
        for (edge, endpoints, data) in self.edges() {
            if data.external.is_some() || endpoints.source.is_none() || endpoints.target.is_none() {
                continue;
            }
            let source = DiagramHalfEdge {
                edge,
                endpoint: DiagramEndpoint::Source,
            };
            let target = DiagramHalfEdge {
                edge,
                endpoint: DiagramEndpoint::Target,
            };
            let source_to_target = (left.contains(&source) || ignored_left.contains(&source))
                && (right.contains(&target) || ignored_right.contains(&target));
            let target_to_source = (left.contains(&target) || ignored_left.contains(&target))
                && (right.contains(&source) || ignored_right.contains(&source));
            match (source_to_target, target_to_source) {
                (true, false) => {
                    oriented.insert(source);
                }
                (false, true) => {
                    oriented.insert(target);
                }
                _ => {}
            }
        }
        for (vertex, incident) in vertex_half_edges.iter().enumerate() {
            if incident.iter().any(|edge| left.contains(edge))
                && incident.iter().any(|edge| right.contains(edge))
            {
                return Err(DiagramError::InvalidCut {
                    cut,
                    message: format!("vertex {vertex} is split between the two sides"),
                });
            }
        }

        Ok(DiagramCut {
            cut: oriented.into_iter().collect(),
            left: self.summarize_cut_side(&left, vertex_half_edges)?,
            right: self.summarize_cut_side(&right, vertex_half_edges)?,
        })
    }

    /// Select a spanning-forest routing by its ordered independent edges.
    pub fn with_loop_momentum_edges(mut self, requested: &[EdgeId]) -> Result<Self, DiagramError> {
        self.validation.take();
        self.routing_validation.take();
        let requested_set: BTreeSet<_> = requested.iter().copied().collect();
        let internal = self.internal_subgraph();
        let tree_edges = self
            .graph
            .iter_edges_of(&internal)
            .filter_map(|(_, edge, _)| {
                (!requested_set.contains(&EdgeId(edge.0))).then_some(EdgeId(edge.0))
            })
            .collect::<Vec<_>>();
        self.loop_momentum_basis = self
            .basis_from_tree(&tree_edges)?
            .with_loop_edge_order(requested)?;
        let _ = self.routing_validation.set(());
        Ok(self)
    }

    /// Select a spanning-forest routing by its ordered tree edges.
    ///
    /// The requested edges are validated and materialized directly. This is
    /// useful when a generator already chose a deterministic spanning forest:
    /// it does not enumerate the other spanning forests of the diagram.
    pub fn with_loop_momentum_tree_edges(
        mut self,
        requested: &[EdgeId],
    ) -> Result<Self, DiagramError> {
        self.validation.take();
        self.routing_validation.take();
        self.loop_momentum_basis = self.basis_from_tree(requested)?;
        let _ = self.routing_validation.set(());
        Ok(self)
    }

    /// Select the first spanning-forest routing in the canonical topology
    /// order historically used by GammaLoop's `sorted_g` graphs.
    ///
    /// Stable FeynKit edge IDs remain the momentum labels. Only the ordering
    /// used to choose the default tree is changed, so the coordinate convention
    /// is fixed before downstream transport.
    pub fn with_canonical_loop_momentum_basis(self) -> Result<Self, DiagramError> {
        let mut ordered_internal_edges = self
            .edges()
            .filter(|(_, _, edge)| edge.external.is_none() && !edge.is_dummy)
            .map(|(edge_id, endpoints, edge)| {
                edge.canonical_order_key(&self.model, edge_id, endpoints)
                    .map(|key| (key, edge_id))
            })
            .collect::<Result<Vec<_>, DiagramError>>()?;
        ordered_internal_edges.sort_by_key(|(key, _)| *key);
        let ordered_internal_edges = ordered_internal_edges
            .into_iter()
            .map(|(_, edge)| edge)
            .collect::<Vec<_>>();
        self.with_first_loop_momentum_basis_in_edge_order(&ordered_internal_edges)
    }

    /// Select the first depth-first basis for an explicit internal-edge order.
    ///
    /// Paired cross-section connections root the traversal at the attachment
    /// retained as hedge zero by legacy sewing (the outgoing side), in
    /// connection order. One-sided amplitude connections use their only
    /// attachment. No other spanning forests are enumerated. Generators can
    /// therefore reproduce a pre-existing half-edge insertion convention
    /// without moving topology or routing ownership into a downstream runtime.
    pub fn with_first_loop_momentum_basis_in_edge_order(
        self,
        ordered: &[EdgeId],
    ) -> Result<Self, DiagramError> {
        let internal = self
            .graph
            .iter_edges_of(&self.internal_subgraph())
            .map(|(_, edge, _)| EdgeId(edge.0))
            .collect::<BTreeSet<_>>();
        let ordered_set = ordered.iter().copied().collect::<BTreeSet<_>>();
        if ordered.len() != ordered_set.len() || ordered_set != internal {
            return Err(DiagramError::InvalidLoopMomentumBasis(format!(
                "ordered internal edges {ordered:?} do not match the diagram topology"
            )));
        }
        if ordered.is_empty() {
            return self.with_loop_momentum_tree_edges(&[]);
        }

        let mut builder = HedgeGraphBuilder::<EdgeId, ()>::new();
        let nodes = self
            .vertices()
            .map(|(vertex, _)| (vertex, builder.add_node(())))
            .collect::<BTreeMap<_, _>>();
        let endpoints = self
            .edges()
            .map(|(edge, endpoints, _)| (edge, endpoints))
            .collect::<BTreeMap<_, _>>();
        let mut external_attachments =
            BTreeMap::<usize, (Option<VertexId>, Option<VertexId>)>::new();
        for (_, endpoints, edge) in self.edges() {
            if let Some(external) = &edge.external {
                external_attachments
                    .insert(external.connection, (endpoints.source, endpoints.target));
            }
        }
        for edge in ordered {
            let endpoints = endpoints.get(edge).ok_or_else(|| DiagramError::Invariant {
                operation: "selecting the first ordered loop-momentum basis",
                message: format!("missing internal edge {}", edge.0),
            })?;
            builder.add_edge(
                nodes[&endpoints.source.expect("internal edge source")],
                nodes[&endpoints.target.expect("internal edge target")],
                *edge,
                Orientation::Undirected,
            );
        }
        let ordered_graph: HedgeGraph<EdgeId, ()> = builder.into();
        let full = ordered_graph.full_filter();
        let roots = external_attachments
            .values()
            .filter_map(|(source, target)| (*source).or(*target))
            .collect::<Vec<_>>();
        let mut remaining = full.clone();
        let mut forest: SuBitGraph = ordered_graph.empty_subgraph();
        let mut root_nodes = roots
            .into_iter()
            .filter_map(|vertex| nodes.get(&vertex).copied())
            .collect::<Vec<_>>();
        while !remaining.is_empty() {
            let root = root_nodes
                .iter()
                .position(|node| {
                    ordered_graph
                        .iter_crown(*node)
                        .any(|hedge| remaining.includes(&hedge))
                })
                .map(|position| root_nodes.remove(position))
                .unwrap_or_else(|| {
                    let hedge = remaining
                        .included_iter()
                        .next()
                        .expect("a non-empty subgraph has an included half-edge");
                    ordered_graph.node_id(hedge)
                });
            let tree =
                SimpleTraversalTree::depth_first_traverse(&ordered_graph, &full, &root, None)
                    .map_err(|error| {
                        DiagramError::InvalidLoopMomentumBasis(format!(
                            "ordered depth-first traversal failed: {error:?}"
                        ))
                    })?;
            forest.union_with(&tree.tree_subgraph);
            remaining.subtract_with(&tree.covers(&full));
        }
        let tree_edges = ordered_graph
            .iter_edges_of(&forest)
            .map(|(_, _, edge)| *edge.data)
            .collect::<Vec<_>>();
        self.with_loop_momentum_tree_edges(&tree_edges)
    }

    pub fn to_json(&self) -> Result<String, DiagramError> {
        Ok(serde_json::to_string_pretty(&self.serde_view())?)
    }

    pub fn from_json(model: impl Into<Arc<Model>>, input: &str) -> Result<Self, DiagramError> {
        Self::from_serde(model.into(), serde_json::from_str(input)?)
    }

    /// Check model references and the structural invariants expected of a
    /// generated Feynman diagram.
    pub fn validate(&self) -> Result<(), DiagramError> {
        if self.validation.get().is_some() {
            return Ok(());
        }
        self.validate_with_fragment_numerator(None)
    }

    /// Enforce the selection-only invariant documented on [`Self::spectator_cuts`].
    fn validate_spectator_cuts(
        &self,
        paired_external_edges: &BTreeSet<EdgeId>,
    ) -> Result<(), DiagramError> {
        if self.spectator_cuts.is_empty() {
            return Ok(());
        }
        let invalid = |cut: usize, message: &str| DiagramError::InvalidSpectatorCut {
            cut,
            message: message.to_owned(),
        };
        if paired_external_edges.is_empty() {
            return Err(invalid(
                0,
                "spectator cuts require paired incoming/outgoing external connections",
            ));
        }
        if !self.cuts.is_empty() || !self.topology_threshold_candidates.is_empty() {
            return Err(invalid(
                0,
                "a selection-only diagram has no physical cuts and no threshold candidates",
            ));
        }
        let connections = self
            .edges()
            .filter(|(id, _, _)| paired_external_edges.contains(id))
            .filter_map(|(_, _, edge)| edge.external.as_ref().map(|leg| leg.connection))
            .collect::<BTreeSet<_>>();
        let endpoints = self
            .edges()
            .map(|(edge, endpoints, _)| (edge, endpoints))
            .collect::<BTreeMap<_, _>>();
        for (index, cut) in self.spectator_cuts.iter().enumerate() {
            let mut normalized = cut.clone();
            normalized.normalize();
            if normalized != *cut {
                return Err(invalid(
                    index,
                    "half-edges and spectators must be sorted and unique",
                ));
            }
            if cut.left_spectators.is_empty() && cut.right_spectators.is_empty() {
                return Err(invalid(
                    index,
                    "a spectator cut crosses at least one initial-state leg",
                ));
            }
            if !cut
                .left_spectators
                .iter()
                .chain(&cut.right_spectators)
                .all(|connection| connections.contains(connection))
            {
                return Err(invalid(
                    index,
                    "spectators must name paired external connections",
                ));
            }
            if cut.cut.iter().any(|half_edge| {
                self.half_edge_id(*half_edge).is_none()
                    || paired_external_edges.contains(&half_edge.edge)
            }) {
                return Err(invalid(
                    index,
                    "crossed half-edges must be existing internal half-edges",
                ));
            }
            // A cut separates vertices, so it crosses every edge joining a near
            // vertex to a far vertex. The canonical key encodes exactly these
            // vertex sets, which therefore determine the crossed edges.
            let mut near = BTreeSet::new();
            let mut far = BTreeSet::new();
            for half_edge in &cut.cut {
                let ends = endpoints
                    .get(&half_edge.edge)
                    .ok_or_else(|| invalid(index, "a crossed edge does not exist"))?;
                let (near_vertex, far_vertex) = match half_edge.endpoint {
                    DiagramEndpoint::Source => (ends.source, ends.target),
                    DiagramEndpoint::Target => (ends.target, ends.source),
                };
                let (Some(near_vertex), Some(far_vertex)) = (near_vertex, far_vertex) else {
                    return Err(invalid(index, "a crossed edge must join two vertices"));
                };
                near.insert(near_vertex);
                far.insert(far_vertex);
            }
            if !near.is_disjoint(&far) {
                return Err(invalid(
                    index,
                    "a vertex cannot lie on both sides of a spectator cut",
                ));
            }
            let separated = endpoints
                .iter()
                .filter(|(edge, _)| !paired_external_edges.contains(edge))
                .filter_map(|(edge, ends)| match (ends.source, ends.target) {
                    (Some(source), Some(target))
                        if near.contains(&source) && far.contains(&target) =>
                    {
                        Some(DiagramHalfEdge {
                            edge: *edge,
                            endpoint: DiagramEndpoint::Source,
                        })
                    }
                    (Some(source), Some(target))
                        if near.contains(&target) && far.contains(&source) =>
                    {
                        Some(DiagramHalfEdge {
                            edge: *edge,
                            endpoint: DiagramEndpoint::Target,
                        })
                    }
                    _ => None,
                })
                .collect::<Vec<_>>();
            if separated != cut.cut {
                return Err(invalid(
                    index,
                    "a spectator cut must cross every edge joining its near and far vertices",
                ));
            }
        }
        if !self.spectator_cuts.is_sorted_by(|left, right| left < right) {
            return Err(invalid(0, "spectator cuts must be sorted and unique"));
        }
        Ok(())
    }

    // Fragment edits already rebuild this product. Reuse it while checking all
    // other invariants; public validation derives it independently from the graph.
    fn validate_with_fragment_numerator(
        &self,
        fragment_numerator: Option<&SymbolicTensor<PartialStructure>>,
    ) -> Result<(), DiagramError> {
        let mut degrees = vec![0_usize; self.graph.n_nodes()];
        let mut external_indices = BTreeSet::new();
        let mut external_connections = BTreeSet::new();
        let mut paired_external_edges = BTreeSet::new();
        let mut vertex_slots = vec![BTreeSet::new(); self.graph.n_nodes()];
        let vertex_half_edges = self.vertex_half_edges();
        for (edge_id, endpoints, edge) in self.edges() {
            self.resolve_particle(edge_id, edge)?;
            if let Some(external) = &edge.external {
                if !external_indices.insert(external.index) {
                    return Err(DiagramError::DuplicateExternalIndex(external.index));
                }
                if !external_connections.insert(external.connection) {
                    return Err(DiagramError::InvalidExternalConnectionSize {
                        connection: external.connection,
                        legs: 2,
                    });
                }
                if !edge.numerator.is_scalar() || edge.numerator.expression() != &Atom::one() {
                    return Err(DiagramError::ExternalEdgeNumerator { edge: edge_id.0 });
                }
                if endpoints.source.is_some() && endpoints.target.is_some() {
                    if external.state != ExternalState::Incoming {
                        return Err(DiagramError::Invariant {
                            operation: "validating sewn external flow",
                            message: format!(
                                "edge {} must carry the incoming external momentum convention",
                                edge_id.0
                            ),
                        });
                    }
                    paired_external_edges.insert(edge_id);
                } else if (external.state == ExternalState::Incoming) != endpoints.source.is_none()
                {
                    return Err(DiagramError::Invariant {
                        operation: "validating external flow",
                        message: format!("edge {} disagrees with its process state", edge_id.0),
                    });
                }
            } else if !edge.is_dummy && (endpoints.source.is_none() || endpoints.target.is_none()) {
                return Err(DiagramError::Invariant {
                    operation: "validating dangling external metadata",
                    message: format!("edge {} has no external-leg metadata", edge_id.0),
                });
            }
            for (vertex, slot) in [
                (endpoints.source, edge.source_slot),
                (endpoints.target, edge.target_slot),
            ] {
                if let Some(vertex) = vertex {
                    degrees[vertex.0] += 1;
                    if !vertex_slots[vertex.0].insert(slot.0) {
                        return Err(DiagramError::DuplicateVertexSlot {
                            vertex: vertex.0,
                            slot: slot.0,
                        });
                    }
                }
            }
        }
        for (vertex_id, vertex) in self.vertices() {
            let actual = vertex_slots[vertex_id.0]
                .iter()
                .copied()
                .collect::<Vec<_>>();
            let expected = (0..degrees[vertex_id.0]).collect::<Vec<_>>();
            if actual != expected {
                return Err(DiagramError::InvalidVertexSlots {
                    vertex: vertex_id.0,
                    actual,
                    expected,
                });
            }
            if let Some(interaction) = vertex.interaction {
                let rule = self.model.vertex_rule_by_id(interaction)?;
                let mut actual = vec![None; degrees[vertex_id.0]];
                for (edge_id, endpoints, edge) in self.edges() {
                    let (particle, base_id) = self.resolve_particle(edge_id, edge)?;
                    let base = self.model.particle_by_id(base_id)?;
                    if endpoints.source == Some(vertex_id) {
                        actual[edge.source_slot.0] = Some((
                            base.pdg_code,
                            edge.directed.then_some(!particle.is_antiparticle()),
                        ));
                    }
                    if endpoints.target == Some(vertex_id) {
                        actual[edge.target_slot.0] = Some((
                            base.pdg_code,
                            edge.directed.then_some(particle.is_antiparticle()),
                        ));
                    }
                }
                let actual = actual.into_iter().flatten().collect::<Vec<_>>();
                let expected = rule
                    .particles
                    .iter()
                    .map(|particle_id| {
                        let particle = self.model.particle_by_id(*particle_id)?;
                        let base = if particle.is_antiparticle() {
                            self.model.antiparticle(particle)?
                        } else {
                            particle
                        };
                        Ok((
                            base.pdg_code,
                            (particle.antiparticle != *particle_id)
                                .then_some(particle.is_antiparticle()),
                        ))
                    })
                    .collect::<Result<Vec<_>, feynkit_model::ModelError>>()?;
                if actual != expected {
                    return Err(DiagramError::InteractionSignatureMismatch {
                        vertex: vertex_id.0,
                        interaction,
                        actual,
                        expected,
                    });
                }
            }
        }
        let has_paired_external_connection = !paired_external_edges.is_empty();
        if has_paired_external_connection && self.cuts.is_empty() && self.spectator_cuts.is_empty()
        {
            return Err(DiagramError::MissingCrossSectionCuts);
        }
        self.validate_spectator_cuts(&paired_external_edges)?;
        if !has_paired_external_connection && !self.cuts.is_empty() {
            return Err(DiagramError::InvalidCut {
                cut: 0,
                message: "physical cuts require paired incoming/outgoing external connections"
                    .to_owned(),
            });
        }
        if !has_paired_external_connection && !self.topology_threshold_candidates.is_empty() {
            return Err(DiagramError::InvalidThresholdCandidate {
                candidate: 0,
                message: "topology threshold candidates require paired incoming/outgoing external connections"
                    .to_owned(),
            });
        }

        for (cut_index, cut) in self.cuts.iter().enumerate() {
            let oriented = cut.cut.iter().copied().collect::<BTreeSet<_>>();
            if oriented.len() != cut.cut.len() {
                return Err(DiagramError::InvalidCut {
                    cut: cut_index,
                    message: "half-edge sets contain duplicates".to_owned(),
                });
            }
            let normalized = self.cut_from_partitions(
                cut_index,
                &cut.left.half_edges,
                &cut.right.half_edges,
                &vertex_half_edges,
                None,
            )?;
            if oriented != normalized.cut.iter().copied().collect::<BTreeSet<_>>() {
                return Err(DiagramError::InvalidCut {
                    cut: cut_index,
                    message: "oriented cut endpoints do not equal the crossing edges".to_owned(),
                });
            }
            if (normalized.left.coupling_orders, normalized.left.loop_count)
                != (cut.left.coupling_orders.clone(), cut.left.loop_count)
                || (
                    normalized.right.coupling_orders,
                    normalized.right.loop_count,
                ) != (cut.right.coupling_orders.clone(), cut.right.loop_count)
            {
                return Err(DiagramError::InvalidCut {
                    cut: cut_index,
                    message: "stored side coupling orders or loop counts do not match the finalized topology"
                        .to_owned(),
                });
            }
        }
        for (candidate_index, candidate) in self.topology_threshold_candidates.iter().enumerate() {
            let oriented = candidate.cut.iter().copied().collect::<BTreeSet<_>>();
            if oriented.len() != candidate.cut.len() {
                return Err(DiagramError::InvalidThresholdCandidate {
                    candidate: candidate_index,
                    message: "half-edge sets contain duplicates".to_owned(),
                });
            }
            let normalized = self
                .cut_from_partitions(
                    candidate_index,
                    &candidate.left,
                    &candidate.right,
                    &vertex_half_edges,
                    Some(&self.initial_state_tree().0),
                )
                .map_err(|error| match error {
                    DiagramError::InvalidCut { message, .. } => {
                        DiagramError::InvalidThresholdCandidate {
                            candidate: candidate_index,
                            message,
                        }
                    }
                    error => error,
                })?;
            if candidate
                .cut
                .iter()
                .filter(|half_edge| !paired_external_edges.contains(&half_edge.edge))
                .count()
                <= 1
            {
                return Err(DiagramError::InvalidThresholdCandidate {
                    candidate: candidate_index,
                    message: "threshold candidates must cross at least two non-initial-state edges"
                        .to_owned(),
                });
            }
            if oriented != normalized.cut.iter().copied().collect::<BTreeSet<_>>() {
                return Err(DiagramError::InvalidThresholdCandidate {
                    candidate: candidate_index,
                    message: "oriented cut endpoints do not equal the crossing edges".to_owned(),
                });
            }
        }
        let reconstructed;
        let fragment_numerator = match fragment_numerator {
            Some(numerator) => numerator,
            None => {
                reconstructed = Self::fragment_numerator(&self.graph)?;
                &reconstructed
            }
        };
        if !Self::numerators_agree(fragment_numerator, &self.numerator)? {
            return Err(DiagramError::NumeratorFragmentMismatch);
        }
        if self.routing_validation.get().is_none() {
            self.loop_momentum_basis.validate(self)?;
            let _ = self.routing_validation.set(());
        }
        let _ = self.validation.set(());
        Ok(())
    }

    /// Serialize to a stable DOT dialect that can be parsed by [`Self::from_dot`].
    pub fn to_dot(&self) -> Result<String, DiagramError> {
        let mut output = String::new();
        let snapshot = self.serde_view();
        let loop_momentum_edges = self
            .loop_momentum_basis
            .loop_edges
            .iter()
            .map(|edge| edge.0.to_string())
            .collect::<Vec<_>>()
            .join(",");
        writeln!(output, "digraph feynkit {{")?;
        let mut interfaces = String::new();
        for (key, interface) in [
            ("num_interface", &snapshot.num_interface),
            (
                "numerator_prefactor_interface",
                &snapshot.numerator_prefactor_interface,
            ),
            ("projector_interface", &snapshot.projector_interface),
        ] {
            if let Some(interface) = interface {
                write!(
                    interfaces,
                    ", {key}={}",
                    Self::dot_string(&serde_json::to_string(interface)?)?
                )?;
            }
        }
        // Only selection-only diagrams carry this attribute.
        if !self.spectator_cuts.is_empty() {
            write!(
                interfaces,
                ", spectator_cuts={}",
                Self::dot_string(&serde_json::to_string(&self.spectator_cuts)?)?
            )?;
        }
        writeln!(
            output,
            "  graph [feynkit_name={}, model_fingerprint={}, symmetry_factor={}, overall_factor={}, numerator={}, numerator_prefactor={}, projector={}, loop_momentum_edges={}, loop_momentum_basis={}, half_edge_order={}, cuts={}, topology_threshold_candidates={}{}];",
            Self::dot_string(&self.name)?,
            Self::dot_string(&self.model.structure_fingerprint().to_string())?,
            self.symmetry_factor,
            Self::dot_string(&snapshot.overall_factor)?,
            Self::dot_string(&snapshot.numerator)?,
            Self::dot_string(&snapshot.numerator_prefactor)?,
            Self::dot_string(&snapshot.projector)?,
            Self::dot_string(&loop_momentum_edges)?,
            Self::dot_string(&serde_json::to_string(&self.loop_momentum_basis)?)?,
            Self::dot_string(&serde_json::to_string(&snapshot.half_edge_order)?)?,
            Self::dot_string(&serde_json::to_string(&self.cuts)?)?,
            Self::dot_string(&serde_json::to_string(&self.topology_threshold_candidates)?)?,
            interfaces,
        )?;
        for (id, vertex) in self.vertices() {
            write!(
                output,
                "  v{} [id={}, feynkit_name={}",
                id.0,
                id.0,
                Self::dot_string(&vertex.name)?
            )?;
            if let Some(rule) = vertex.interaction {
                write!(
                    output,
                    ", interaction_id={}, interaction={}",
                    rule.index(),
                    Self::dot_string(&self.model.vertex_rule_by_id(rule)?.name)?
                )?;
            }
            let (numerator, interface) = NumeratorInterface::export(&vertex.numerator);
            if let Some(interface) = interface {
                write!(
                    output,
                    ", num_interface={}",
                    Self::dot_string(&interface.to_json())?
                )?;
            }
            writeln!(
                output,
                ", numerator={}];",
                Self::dot_string(&numerator.to_canonical_string())?
            )?;
        }
        for (id, endpoints, edge) in self.edges() {
            let source = endpoints
                .source
                .map(|vertex| format!("v{}", vertex.0))
                .unwrap_or_else(|| format!("ext{}", id.0));
            let target = endpoints
                .target
                .map(|vertex| format!("v{}", vertex.0))
                .unwrap_or_else(|| format!("ext{}", id.0));
            if endpoints.source.is_none() || endpoints.target.is_none() {
                // Linnet consumes invisible DOT endpoints as dangling half-edges,
                // never as interaction vertices in the imported graph.
                writeln!(output, "  ext{} [style=invis];", id.0)?;
            }
            let particle = self.model.particle_by_id(edge.particle)?;
            let orientation =
                linnet::half_edge::EdgeAccessors::orientation(&self.graph, EdgeIndex(id.0));
            let direction = match orientation {
                Orientation::Default => "forward",
                Orientation::Reversed => "back",
                Orientation::Undirected => "none",
            };
            let (numerator, interface) = NumeratorInterface::export(&edge.numerator);
            let interface = interface
                .map(|interface| {
                    Self::dot_string(&interface.to_json())
                        .map(|value| format!(", num_interface={value}"))
                })
                .transpose()?
                .unwrap_or_default();
            writeln!(
                output,
                "  {source} -> {target} [id={}, particle_id={}, pdg={}, particle={}, directed={}, source_slot={}, target_slot={}, dir={}, external={}, is_dummy={}, numerator={}{}];",
                id.0,
                edge.particle.index(),
                particle.pdg_code,
                Self::dot_string(&particle.name)?,
                edge.directed,
                edge.source_slot.0,
                edge.target_slot.0,
                direction,
                Self::dot_string(&serde_json::to_string(&edge.external)?)?,
                edge.is_dummy,
                Self::dot_string(&numerator.to_canonical_string())?,
                interface,
            )?;
        }
        writeln!(output, "}}")?;
        Ok(output)
    }

    /// Parse compact model-aware DOT or the stable dialect emitted by [`Self::to_dot`].
    pub fn from_dot(model: impl Into<Arc<Model>>, input: &str) -> Result<Self, DiagramError> {
        let model = model.into();
        let parsed: DotGraph = DotGraph::from_string(input)
            .map_err(|error| DiagramError::DotParse(error.to_string()))?;
        if ![
            "model_fingerprint",
            "feynkit_name",
            "half_edge_order",
            "loop_momentum_basis",
            "cuts",
            "topology_threshold_candidates",
        ]
        .iter()
        .any(|key| parsed.global_data.statements.contains_key(*key))
            && !parsed
                .iter_edges()
                .any(|(_, _, edge)| edge.data.statements.contains_key("particle_id"))
            // Vertex bindings also identify partial annotated exports.
            && !parsed.iter_nodes().any(|(_, _, node)| {
                [
                    "interaction_id",
                    "feynkit_name",
                    "numerator",
                    "external_state",
                    "external_index",
                    "external_connection",
                ]
                .iter()
                .any(|key| node.statements.contains_key(*key))
            })
        {
            return Self::from_compact_dot(model, parsed).map(|(diagram, _)| diagram);
        }
        let serialized_fingerprint = parsed
            .global_data
            .statements
            .get("model_fingerprint")
            .ok_or_else(|| DiagramError::MissingDotAttribute {
                target: "graph".to_owned(),
                attribute: "model_fingerprint",
            })?;
        let actual_fingerprint = model.structure_fingerprint();
        // DOT written before structure fingerprints carries the full model fingerprint,
        // which identifies only the unchanged model. Export upgrades it.
        if serialized_fingerprint != &actual_fingerprint.to_string()
            && serialized_fingerprint != &model.fingerprint().to_string()
        {
            return Err(DiagramError::DotModelFingerprintMismatch {
                serialized: serialized_fingerprint.clone(),
                actual: actual_fingerprint,
            });
        }
        let name = parsed
            .global_data
            .statements
            .get("feynkit_name")
            .cloned()
            .unwrap_or_else(|| parsed.global_data.name.clone());
        let symmetry_factor = parsed
            .global_data
            .statements
            .get("symmetry_factor")
            .map_or(Ok(1), |value| {
                value
                    .parse()
                    .map_err(|_| DiagramError::InvalidDotAttribute {
                        target: "graph".to_owned(),
                        attribute: "symmetry_factor",
                        value: value.clone(),
                    })
            })?;
        let overall_factor = parsed
            .global_data
            .statements
            .get("overall_factor")
            .cloned()
            .unwrap_or_else(|| "1".to_owned());
        let numerator = parsed
            .global_data
            .statements
            .get("numerator")
            .cloned()
            .unwrap_or_else(|| "1".to_owned());
        let numerator_prefactor = parsed
            .global_data
            .statements
            .get("numerator_prefactor")
            .cloned()
            .unwrap_or_else(|| "1".to_owned());
        let projector = parsed
            .global_data
            .statements
            .get("projector")
            .cloned()
            .unwrap_or_else(|| "1".to_owned());
        let loop_momentum_edges = parsed
            .global_data
            .statements
            .get("loop_momentum_edges")
            .map(|edges| {
                edges
                    .split(',')
                    .filter(|edge| !edge.is_empty())
                    .map(|edge| {
                        edge.parse()
                            .map(EdgeId)
                            .map_err(|_| DiagramError::InvalidDotAttribute {
                                target: "graph".to_owned(),
                                attribute: "loop_momentum_edges",
                                value: edges.clone(),
                            })
                    })
                    .collect::<Result<Vec<_>, _>>()
            })
            .transpose()?;
        let cuts = parsed
            .global_data
            .statements
            .get("cuts")
            .ok_or_else(|| DiagramError::MissingDotAttribute {
                target: "graph".to_owned(),
                attribute: "cuts",
            })
            .and_then(|cuts| {
                serde_json::from_str::<Vec<DiagramCut>>(cuts).map_err(|_| {
                    DiagramError::InvalidDotAttribute {
                        target: "graph".to_owned(),
                        attribute: "cuts",
                        value: cuts.clone(),
                    }
                })
            })?;
        let topology_threshold_candidates = parsed
            .global_data
            .statements
            .get("topology_threshold_candidates")
            .ok_or_else(|| DiagramError::MissingDotAttribute {
                target: "graph".to_owned(),
                attribute: "topology_threshold_candidates",
            })
            .and_then(|candidates| {
                serde_json::from_str::<Vec<DiagramThresholdCandidate>>(candidates).map_err(|_| {
                    DiagramError::InvalidDotAttribute {
                        target: "graph".to_owned(),
                        attribute: "topology_threshold_candidates",
                        value: candidates.clone(),
                    }
                })
            })?;
        let spectator_cuts = parsed
            .global_data
            .statements
            .get("spectator_cuts")
            .map(|spectator_cuts| {
                serde_json::from_str::<Vec<DiagramSpectatorCut>>(spectator_cuts).map_err(|_| {
                    DiagramError::InvalidDotAttribute {
                        target: "graph".to_owned(),
                        attribute: "spectator_cuts",
                        value: spectator_cuts.clone(),
                    }
                })
            })
            .transpose()?
            .unwrap_or_default();

        let mut builder = Self::builder(Arc::clone(&model), name)
            .symmetry_factor(symmetry_factor)
            .overall_factor(Self::parse_expression(
                Some(&model),
                "overall factor",
                overall_factor,
            )?)
            .numerator(NumeratorInterface::admit(
                Self::parse_expression(Some(&model), "numerator", numerator)?,
                parsed
                    .global_data
                    .statements
                    .get("num_interface")
                    .map(|value| NumeratorInterface::parse_with_model(value, &model))
                    .transpose()?,
            )?)
            .numerator_prefactor(NumeratorInterface::admit(
                Self::parse_expression(Some(&model), "numerator prefactor", numerator_prefactor)?,
                parsed
                    .global_data
                    .statements
                    .get("numerator_prefactor_interface")
                    .map(|value| NumeratorInterface::parse_with_model(value, &model))
                    .transpose()?,
            )?)
            .projector(NumeratorInterface::admit(
                Self::parse_expression(Some(&model), "projector", projector)?,
                parsed
                    .global_data
                    .statements
                    .get("projector_interface")
                    .map(|value| NumeratorInterface::parse_with_model(value, &model))
                    .transpose()?,
            )?)
            .cuts(cuts)
            .topology_threshold_candidates(topology_threshold_candidates)
            .spectator_cuts(spectator_cuts);
        let mut node_map = BTreeMap::new();
        for (node, _, data) in parsed.iter_nodes() {
            let target = format!("vertex {}", node.0);
            let vertex_name = data
                .statements
                .get("feynkit_name")
                .cloned()
                .or_else(|| data.name.clone())
                .unwrap_or_else(|| format!("v{}", node.0));
            let interaction = data
                .statements
                .get("interaction_id")
                .map(|id| {
                    id.parse::<usize>()
                        .map_err(|_| DiagramError::InvalidDotAttribute {
                            target: target.clone(),
                            attribute: "interaction_id",
                            value: id.clone(),
                        })
                        .and_then(|id| model.vertex_rule_id_at(id).map_err(Into::into))
                })
                .transpose()?;
            if data.statements.contains_key("external_state") {
                return Err(DiagramError::Invariant {
                    operation: "reading finalized DOT vertices",
                    message: "external states must be represented by dangling or sewn edges, not vertices".into(),
                });
            }
            let vertex = DiagramVertex {
                name: vertex_name,
                interaction,
                numerator: NumeratorInterface::admit(
                    Self::parse_expression(
                        Some(&model),
                        "vertex numerator",
                        data.statements
                            .get("numerator")
                            .cloned()
                            .unwrap_or_else(|| "1".to_owned()),
                    )?,
                    data.statements
                        .get("num_interface")
                        .map(|value| NumeratorInterface::parse_with_model(value, &model))
                        .transpose()?,
                )?,
            };
            node_map.insert(node, builder.add_vertex(vertex));
        }

        let mut next_external = 0;
        for (_, _, data) in parsed.iter_edges() {
            if let Some(value) = data.data.statements.get("external")
                && let Some(external) = serde_json::from_str::<Option<ExternalLeg>>(value)?
            {
                next_external = next_external.max(
                    external
                        .index
                        .checked_add(1)
                        .ok_or(DiagramError::DotExternalIndexOverflow(external.index))?,
                );
            }
        }
        for (pair, edge_id, data) in parsed.iter_edges() {
            let target = format!("edge {}", edge_id.0);
            let _pdg: i64 = data
                .data
                .statements
                .get("pdg")
                .ok_or_else(|| DiagramError::MissingDotAttribute {
                    target: target.clone(),
                    attribute: "pdg",
                })?
                .parse()
                .map_err(|_| DiagramError::InvalidDotAttribute {
                    target: target.clone(),
                    attribute: "pdg",
                    value: data.data.statements["pdg"].clone(),
                })?;
            let _particle_name =
                data.data
                    .statements
                    .get("particle")
                    .cloned()
                    .ok_or_else(|| DiagramError::MissingDotAttribute {
                        target: target.clone(),
                        attribute: "particle",
                    })?;
            let particle_id = data
                .data
                .statements
                .get("particle_id")
                .ok_or_else(|| DiagramError::MissingDotAttribute {
                    target: target.clone(),
                    attribute: "particle_id",
                })?
                .parse::<usize>()
                .map_err(|_| DiagramError::InvalidDotAttribute {
                    target: target.clone(),
                    attribute: "particle_id",
                    value: data.data.statements["particle_id"].clone(),
                })?;
            let mut edge = DiagramEdge {
                external: data
                    .data
                    .statements
                    .get("external")
                    .map(|value| serde_json::from_str::<Option<ExternalLeg>>(value))
                    .transpose()?
                    .flatten(),
                is_dummy: data
                    .data
                    .statements
                    .get("is_dummy")
                    .map(|value| {
                        value
                            .parse::<bool>()
                            .map_err(|_| DiagramError::InvalidDotAttribute {
                                target: target.clone(),
                                attribute: "is_dummy",
                                value: value.clone(),
                            })
                    })
                    .transpose()?
                    .unwrap_or(false),
                particle: model.particle_id_at(particle_id)?,
                directed: data.orientation != Orientation::Undirected,
                numerator: NumeratorInterface::admit(
                    Self::parse_expression(
                        Some(&model),
                        "edge numerator",
                        data.data
                            .statements
                            .get("numerator")
                            .cloned()
                            .unwrap_or_else(|| "1".to_owned()),
                    )?,
                    data.data
                        .statements
                        .get("num_interface")
                        .map(|value| NumeratorInterface::parse_with_model(value, &model))
                        .transpose()?,
                )?,
                source_slot: VertexSlot(0),
                target_slot: VertexSlot(0),
            };
            let source_slot = data
                .data
                .statements
                .get("source_slot")
                .ok_or_else(|| DiagramError::MissingDotAttribute {
                    target: target.clone(),
                    attribute: "source_slot",
                })?
                .parse()
                .map(VertexSlot)
                .map_err(|_| DiagramError::InvalidDotAttribute {
                    target: target.clone(),
                    attribute: "source_slot",
                    value: data.data.statements["source_slot"].clone(),
                })?;
            let target_slot = data
                .data
                .statements
                .get("target_slot")
                .ok_or_else(|| DiagramError::MissingDotAttribute {
                    target: target.clone(),
                    attribute: "target_slot",
                })?
                .parse()
                .map(VertexSlot)
                .map_err(|_| DiagramError::InvalidDotAttribute {
                    target: target.clone(),
                    attribute: "target_slot",
                    value: data.data.statements["target_slot"].clone(),
                })?;
            if let Some(directed) = data.data.statements.get("directed") {
                edge.directed =
                    directed
                        .parse()
                        .map_err(|_| DiagramError::InvalidDotAttribute {
                            target: target.clone(),
                            attribute: "directed",
                            value: directed.clone(),
                        })?;
            }

            match pair {
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                    let source_id = parsed.node_id(source);
                    let sink_id = parsed.node_id(sink);
                    let source = *node_map
                        .get(&source_id)
                        .ok_or(DiagramError::UnknownVertex {
                            vertex: source_id.0,
                            vertices: node_map.len(),
                        })?;
                    let sink = *node_map.get(&sink_id).ok_or(DiagramError::UnknownVertex {
                        vertex: sink_id.0,
                        vertices: node_map.len(),
                    })?;
                    builder.add_edge_with_slots(source, sink, edge, source_slot, target_slot)?;
                }
                HedgePair::Unpaired { hedge, flow } => {
                    let internal_id = parsed.node_id(hedge);
                    let internal =
                        *node_map
                            .get(&internal_id)
                            .ok_or(DiagramError::UnknownVertex {
                                vertex: internal_id.0,
                                vertices: node_map.len(),
                            })?;
                    if edge.external.is_none() && !edge.is_dummy {
                        let index = next_external;
                        next_external = next_external
                            .checked_add(1)
                            .ok_or(DiagramError::DotExternalIndexOverflow(next_external))?;
                        edge.external = Some(ExternalLeg {
                            name: format!("ext{index}"),
                            index,
                            connection: index,
                            state: match flow {
                                Flow::Sink => ExternalState::Incoming,
                                Flow::Source => ExternalState::Outgoing,
                            },
                        });
                    }
                    let (source, target) = match flow {
                        Flow::Source => (Some(internal), None),
                        Flow::Sink => (None, Some(internal)),
                    };
                    builder.add_edge_with_slots(source, target, edge, source_slot, target_slot)?;
                }
            }
        }
        builder.edge_orientations = Some(
            parsed
                .iter_edges()
                .map(|(_, _, edge)| edge.orientation)
                .collect(),
        );
        builder.half_edge_order =
            Some(match parsed.global_data.statements.get("half_edge_order") {
                Some(order) => serde_json::from_str(order)?,
                None => parsed
                    .iter_hedges()
                    .map(|(hedge, _)| DiagramHalfEdge {
                        edge: EdgeId(parsed[&hedge].0),
                        endpoint: match parsed.flow(hedge) {
                            Flow::Source => DiagramEndpoint::Source,
                            Flow::Sink => DiagramEndpoint::Target,
                        },
                    })
                    .collect(),
            });
        if let Some(basis) = parsed.global_data.statements.get("loop_momentum_basis") {
            builder.loop_momentum_basis = Some(serde_json::from_str(basis)?);
        }
        let stored_basis = builder.loop_momentum_basis.is_some();
        let diagram = builder.build()?;
        let diagram = match loop_momentum_edges.filter(|_| !stored_basis) {
            Some(edges) => diagram.with_loop_momentum_edges(&edges),
            None => Ok(diagram),
        }?;
        diagram.validate()?;
        Ok(diagram)
    }

    /// Parse one or more model-aware FeynKit DOT diagrams from a single document.
    ///
    /// Each graph accepts the same compact or annotated dialect as [`Self::from_dot`].
    /// Annotated exports must carry the structure fingerprint of `model`; numeric
    /// parameter values may differ. A legacy full model fingerprint is accepted
    /// only for the unchanged model.
    /// This is the canonical
    /// import path for a set of finalized cross-section diagrams because their
    /// typed physical cuts are retained graph by graph.
    pub fn from_dot_set(
        model: impl Into<Arc<Model>>,
        input: &str,
    ) -> Result<Vec<Self>, DiagramError> {
        let model = model.into();
        let parsed = DotGraphSet::from_string(input)
            .map_err(|error| DiagramError::DotParse(error.to_string()))?;
        parsed
            .set
            .into_iter()
            .zip(parsed.global_data)
            .map(|(graph, global_data)| {
                let graph = DotGraph { graph, global_data };
                Self::from_dot(Arc::clone(&model), &graph.debug_dot())
            })
            .collect()
    }

    pub fn loop_count(&self) -> usize {
        self.loop_momentum_basis.loop_edges.len()
    }

    /// Return the local superficial UV degree in `dimension` spacetime dimensions.
    ///
    /// This is `dimension * loops + sum(vertex degrees) + sum(edge degrees - 2)`.
    /// Degrees come from the stored local numerators; each internal propagator
    /// contributes its quadratic denominator. External legs, the projector, and
    /// diagram-wide prefactors are excluded, as in GammaLoop's local UV counting.
    /// All momenta at a vertex scale together. This is a superficial bound, not
    /// a test of cancellations in the contracted numerator or of subdivergences.
    /// Zero means logarithmic, positive means power divergent, and negative means
    /// superficially convergent.
    pub fn superficial_degree_of_divergence(&self, dimension: i32) -> Result<i32, DiagramError> {
        self.superficial_degree_of_divergence_of(&self.momentum_subgraph(), dimension)
    }

    /// Enumerate every spanning-forest-induced loop momentum basis.
    pub fn loop_momentum_bases(&self) -> Result<Vec<LoopMomentumBasis>, DiagramError> {
        self.loop_momentum_bases_with_limit(usize::MAX)
    }

    /// Enumerate at most `limit` loop momentum bases.
    pub fn loop_momentum_bases_with_limit(
        &self,
        limit: usize,
    ) -> Result<Vec<LoopMomentumBasis>, DiagramError> {
        self.loop_momentum_bases_of(&self.graph.full_filter(), limit)
    }

    fn resolve_particle(
        &self,
        _edge_id: EdgeId,
        edge: &DiagramEdge,
    ) -> Result<(&Particle, ParticleId), DiagramError> {
        let particle = self.model.particle_by_id(edge.particle)?;
        let base = if particle.is_antiparticle() {
            let antiparticle = self.model.antiparticle(particle)?;
            self.model.particle_id(&antiparticle.name)?
        } else {
            edge.particle
        };
        Ok((particle, base))
    }

    fn serde_view(&self) -> DiagramSerde {
        let (numerator, num_interface) = NumeratorInterface::export(&self.numerator);
        let (numerator_prefactor, numerator_prefactor_interface) =
            NumeratorInterface::export(&self.numerator_prefactor);
        let (projector, projector_interface) = NumeratorInterface::export(&self.projector);
        DiagramSerde {
            id: self.id,
            model: self.model.fingerprint(),
            name: self.name.clone(),
            vertices: self
                .vertices()
                .map(|(_, vertex)| {
                    let (numerator, num_interface) = NumeratorInterface::export(&vertex.numerator);
                    DiagramVertexSerde {
                        name: vertex.name.clone(),
                        interaction: vertex.interaction,
                        numerator: numerator.to_canonical_string(),
                        num_interface: num_interface.map(|interface| interface.canonical_ports()),
                    }
                })
                .collect(),
            edges: self
                .edges()
                .map(|(id, endpoints, edge)| {
                    let (numerator, num_interface) = NumeratorInterface::export(&edge.numerator);
                    (
                        endpoints,
                        DiagramEdgeSerde {
                            external: edge.external.clone(),
                            is_dummy: edge.is_dummy,
                            orientation: linnet::half_edge::EdgeAccessors::orientation(
                                &self.graph,
                                EdgeIndex(id.0),
                            ),
                            particle: edge.particle,
                            directed: edge.directed,
                            numerator: numerator.to_canonical_string(),
                            num_interface: num_interface
                                .map(|interface| interface.canonical_ports()),
                            source_slot: edge.source_slot,
                            target_slot: edge.target_slot,
                        },
                    )
                })
                .collect(),
            half_edge_order: self.half_edges().collect(),
            symmetry_factor: self.symmetry_factor,
            overall_factor: self.overall_factor.to_canonical_string(),
            numerator: numerator.to_canonical_string(),
            num_interface: num_interface.map(|interface| interface.canonical_ports()),
            numerator_prefactor: numerator_prefactor.to_canonical_string(),
            numerator_prefactor_interface: numerator_prefactor_interface
                .map(|interface| interface.canonical_ports()),
            projector: projector.to_canonical_string(),
            projector_interface: projector_interface.map(|interface| interface.canonical_ports()),
            loop_momentum_basis: self.loop_momentum_basis.clone(),
            cuts: self.cuts.clone(),
            topology_threshold_candidates: self.topology_threshold_candidates.clone(),
            spectator_cuts: self.spectator_cuts.clone(),
        }
    }

    fn from_serde(model: Arc<Model>, data: DiagramSerde) -> Result<Self, DiagramError> {
        let actual_fingerprint = model.fingerprint();
        if data.model != actual_fingerprint {
            return Err(DiagramError::ModelFingerprintMismatch {
                serialized: data.model,
                actual: actual_fingerprint,
            });
        }
        let parse_interface = |ports: Option<Vec<String>>| {
            ports
                .map(|ports| {
                    NumeratorInterface::from_ports(ports, "feynkit_graph", Some(&model), &[])
                })
                .transpose()
        };
        let serialized_id = data.id;
        let mut builder = Self::builder(Arc::clone(&model), data.name)
            .symmetry_factor(data.symmetry_factor)
            .overall_factor(Self::parse_expression(
                Some(&model),
                "overall factor",
                data.overall_factor,
            )?)
            .numerator(NumeratorInterface::admit(
                Self::parse_expression(Some(&model), "numerator", data.numerator)?,
                parse_interface(data.num_interface)?,
            )?)
            .numerator_prefactor(NumeratorInterface::admit(
                Self::parse_expression(
                    Some(&model),
                    "numerator prefactor",
                    data.numerator_prefactor,
                )?,
                parse_interface(data.numerator_prefactor_interface)?,
            )?)
            .projector(NumeratorInterface::admit(
                Self::parse_expression(Some(&model), "projector", data.projector)?,
                parse_interface(data.projector_interface)?,
            )?)
            .loop_momentum_basis(data.loop_momentum_basis)
            .cuts(data.cuts)
            .topology_threshold_candidates(data.topology_threshold_candidates)
            .spectator_cuts(data.spectator_cuts);
        builder.half_edge_order = Some(data.half_edge_order);
        builder.edge_orientations = Some(
            data.edges
                .iter()
                .map(|(_, edge)| edge.orientation)
                .collect(),
        );
        for vertex in data.vertices {
            builder.add_vertex(DiagramVertex {
                name: vertex.name,
                interaction: vertex.interaction,
                numerator: NumeratorInterface::admit(
                    Self::parse_expression(Some(&model), "vertex numerator", vertex.numerator)?,
                    parse_interface(vertex.num_interface)?,
                )?,
            });
        }
        for (endpoints, edge) in data.edges {
            builder.add_edge_with_slots(
                endpoints.source,
                endpoints.target,
                DiagramEdge {
                    external: edge.external,
                    is_dummy: edge.is_dummy,
                    particle: edge.particle,
                    directed: edge.directed,
                    numerator: NumeratorInterface::admit(
                        Self::parse_expression(Some(&model), "edge numerator", edge.numerator)?,
                        parse_interface(edge.num_interface)?,
                    )?,
                    source_slot: edge.source_slot,
                    target_slot: edge.target_slot,
                },
                edge.source_slot,
                edge.target_slot,
            )?;
        }
        let diagram = builder.build()?;
        if diagram.id != serialized_id {
            return Err(DiagramError::DiagramIdMismatch {
                serialized: serialized_id,
                actual: diagram.id,
            });
        }
        diagram.validate()?;
        Ok(diagram)
    }

    fn dot_string(value: &str) -> Result<String, DiagramError> {
        serde_json::to_string(value).map_err(DiagramError::from)
    }

    fn parse_expression(
        model: Option<&Model>,
        field: &'static str,
        expression: String,
    ) -> Result<Atom, DiagramError> {
        Self::parse_expression_in_scope("feynkit_graph", model, &[], field, expression)
    }

    pub(crate) fn parse_expression_in_scope(
        default_namespace: &str,
        model: Option<&Model>,
        local_scalars: &[&str],
        field: &'static str,
        expression: String,
    ) -> Result<Atom, DiagramError> {
        symbols::parse_expression_in_scope(&expression, default_namespace, model, local_scalars)
            .map_err(|error| DiagramError::SymbolicParse {
                field,
                expression,
                message: error.to_string(),
            })
    }
}

/// Incremental owner for enforcing diagram-construction invariants.
pub struct FeynmanDiagramBuilder {
    model: Arc<Model>,
    name: String,
    vertices: Vec<DiagramVertex>,
    generation_externals: BTreeMap<VertexId, ExternalLeg>,
    edges: Vec<(EdgeEndpoints, DiagramEdge)>,
    half_edge_order: Option<Vec<DiagramHalfEdge>>,
    edge_orientations: Option<Vec<Orientation>>,
    symmetry_factor: u64,
    overall_factor: Atom,
    numerator: Option<SymbolicTensor<PartialStructure>>,
    numerator_prefactor: SymbolicTensor<PartialStructure>,
    projector: SymbolicTensor<PartialStructure>,
    loop_momentum_basis: Option<LoopMomentumBasis>,
    canonical_loop_momentum_basis: bool,
    cuts: Vec<DiagramCut>,
    topology_threshold_candidates: Vec<DiagramThresholdCandidate>,
    spectator_cuts: Vec<DiagramSpectatorCut>,
}

impl FeynmanDiagramBuilder {
    pub fn new(model: impl Into<Arc<Model>>, name: impl Into<String>) -> Self {
        Self {
            model: model.into(),
            name: name.into(),
            vertices: Vec::new(),
            generation_externals: BTreeMap::new(),
            edges: Vec::new(),
            half_edge_order: None,
            edge_orientations: None,
            symmetry_factor: 1,
            overall_factor: Atom::one(),
            numerator: None,
            numerator_prefactor: SymbolicTensor::infer(Atom::one()).expect("literal one is scalar"),
            projector: SymbolicTensor::infer(Atom::one()).expect("literal one is scalar"),
            loop_momentum_basis: None,
            canonical_loop_momentum_basis: false,
            cuts: Vec::new(),
            topology_threshold_candidates: Vec::new(),
            spectator_cuts: Vec::new(),
        }
    }

    /// Record the raw automorphism order as diagnostic provenance.
    ///
    /// The builder does not fold it into the authoritative `overall_factor`.
    pub fn symmetry_factor(mut self, symmetry_factor: u64) -> Self {
        self.symmetry_factor = symmetry_factor;
        self
    }

    pub fn overall_factor(mut self, overall_factor: Atom) -> Self {
        self.overall_factor = overall_factor;
        self
    }

    /// Supply an explicit aggregate numerator. By default, the builder multiplies
    /// the local vertex and edge fragments after finalizing their indices, each
    /// owning the contractions it closes; see [`DiagramVertex::scoped_numerator`].
    ///
    /// An explicit aggregate that agrees with that product is kept as supplied.
    /// One that instead agrees with the product of the fragments as retained,
    /// whose private contractions share one source frame as in artifacts
    /// serialized before fragments owned them, is replaced by the scoped product
    /// in its declared logical port order. Any other aggregate is kept as
    /// supplied for [`FeynmanDiagram::validate`] to reject.
    pub fn numerator(mut self, numerator: SymbolicTensor<PartialStructure>) -> Self {
        self.numerator = Some(numerator);
        self
    }

    pub fn numerator_prefactor(
        mut self,
        numerator_prefactor: SymbolicTensor<PartialStructure>,
    ) -> Self {
        self.numerator_prefactor = numerator_prefactor;
        self
    }

    pub fn projector(mut self, projector: SymbolicTensor<PartialStructure>) -> Self {
        self.projector = projector;
        self
    }

    /// Retain an already finalized half-edge frame. Build validates that every
    /// attached endpoint occurs exactly once; symbolic payloads keep this frame.
    pub fn half_edge_order(mut self, order: Vec<DiagramHalfEdge>) -> Self {
        self.half_edge_order = Some(order);
        self
    }

    /// Retain the orientation attached to each stable edge ID during transport.
    pub fn edge_orientations(mut self, orientations: Vec<Orientation>) -> Self {
        self.edge_orientations = Some(orientations);
        self
    }

    /// Choose canonical topology order when no explicit basis is supplied.
    pub fn canonical_loop_momentum_basis(mut self) -> Self {
        self.canonical_loop_momentum_basis = true;
        self
    }

    pub fn loop_momentum_basis(mut self, basis: LoopMomentumBasis) -> Self {
        self.loop_momentum_basis = Some(basis);
        self
    }

    pub fn cuts(mut self, cuts: Vec<DiagramCut>) -> Self {
        self.cuts = cuts;
        self
    }

    pub fn topology_threshold_candidates(
        mut self,
        candidates: Vec<DiagramThresholdCandidate>,
    ) -> Self {
        self.topology_threshold_candidates = candidates;
        self
    }

    /// Mark the diagram selection-only through the spectator cuts that selected it.
    pub fn spectator_cuts(mut self, spectator_cuts: Vec<DiagramSpectatorCut>) -> Self {
        self.spectator_cuts = spectator_cuts;
        self
    }

    pub fn add_vertex(&mut self, vertex: DiagramVertex) -> VertexId {
        let id = VertexId(self.vertices.len());
        self.vertices.push(vertex);
        id
    }

    /// Reserve a temporary Symbolica-generation endpoint, removed during finalization.
    /// Public diagrams carry this metadata on the resulting external edge.
    #[doc(hidden)]
    pub fn add_generation_external(
        &mut self,
        name: impl Into<String>,
        index: usize,
        state: ExternalState,
        connection: usize,
    ) -> VertexId {
        let name = name.into();
        let vertex = self.add_vertex(DiagramVertex {
            name: name.clone(),
            interaction: None,
            numerator: SymbolicTensor::infer(Atom::one()).expect("literal one is scalar"),
        });
        self.generation_externals.insert(
            vertex,
            ExternalLeg {
                name,
                index,
                state,
                connection,
            },
        );
        vertex
    }

    pub fn add_edge(
        &mut self,
        source: impl Into<Option<VertexId>>,
        target: impl Into<Option<VertexId>>,
        mut edge: DiagramEdge,
    ) -> Result<EdgeId, DiagramError> {
        let (source, target) = (source.into(), target.into());
        let degree = |vertex: Option<VertexId>| {
            self.edges
                .iter()
                .map(|(endpoints, _)| {
                    usize::from(vertex.is_some() && endpoints.source == vertex)
                        + usize::from(vertex.is_some() && endpoints.target == vertex)
                })
                .sum()
        };
        let source_slot = VertexSlot(degree(source));
        let target_slot =
            VertexSlot(degree(target) + usize::from(source.is_some() && source == target));
        edge.source_slot = source_slot;
        edge.target_slot = target_slot;
        self.add_edge_with_slots(source, target, edge, source_slot, target_slot)
    }

    pub fn add_edge_with_slots(
        &mut self,
        source: impl Into<Option<VertexId>>,
        target: impl Into<Option<VertexId>>,
        mut edge: DiagramEdge,
        source_slot: VertexSlot,
        target_slot: VertexSlot,
    ) -> Result<EdgeId, DiagramError> {
        let (source, target) = (source.into(), target.into());
        if source.is_none() && target.is_none() {
            return Err(DiagramError::Invariant {
                operation: "adding an edge",
                message: "an edge must have an attached half-edge".into(),
            });
        }
        for vertex in [source, target].into_iter().flatten() {
            if vertex.0 >= self.vertices.len() {
                return Err(DiagramError::UnknownVertex {
                    vertex: vertex.0,
                    vertices: self.vertices.len(),
                });
            }
        }
        edge.source_slot = source_slot;
        edge.target_slot = target_slot;
        let id = EdgeId(self.edges.len());
        self.edges.push((EdgeEndpoints { source, target }, edge));
        Ok(id)
    }

    pub fn build(self) -> Result<FeynmanDiagram, DiagramError> {
        self.finalize().map(|(diagram, _)| diagram)
    }
}

/// Exact source ownership recorded by diagram finalization. Sewing maps two
/// source legs to one final edge; removed generation vertices have no image.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DiagramSourceMap {
    edges: Vec<EdgeId>,
    vertices: Vec<Option<VertexId>>,
}

impl DiagramSourceMap {
    pub fn edges(&self) -> &[EdgeId] {
        &self.edges
    }

    pub fn vertices(&self) -> &[Option<VertexId>] {
        &self.vertices
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use feynkit_model::{ComplexValue, ParameterCard};
    use idenso::representations::ColorFundamental;
    use idenso::tensor::SymbolicNetParse;
    use linnet::half_edge::subgraph::{InternalSubGraph, ModifySubSet};
    use spenso::network::parsing::ParseSettings as TensorParseSettings;
    use spenso::structure::abstract_index::AbstractIndex;
    use spenso::structure::representation::Euclidean;
    use spenso::{mink, tensor_symbol};
    use std::slice;
    use std::sync::Arc;
    use symbolica::parser::ParseSettings;
    use symbolica::{function, symbol};

    fn scalar_model() -> Arc<Model> {
        Arc::new(Model::from_json(
            r#"{
                "name":"phi3","restriction":null,"orders":[],
                "parameters":[
                    {"name":"ZERO","lhablock":null,"lhacode":null,"nature":"internal","parameter_type":"real","value":[0.0,0.0],"expression":null},
                    {"name":"M","lhablock":"MASS","lhacode":[25],"nature":"external","parameter_type":"real","value":[1.0,0.0],"expression":null}
                ],
                "particles":[{"pdg_code":25,"name":"phi","antiname":"phi","spin":1,"color":1,"mass":"M","width":"ZERO","texname":"phi","antitexname":"phi","charge":0.0,"ghost_number":0,"lepton_number":0,"y_charge":0}],
                "propagators":[{"name":"phi_prop","particle":"phi","numerator":"1","denominator":"P^2-M^2"}],
                "lorentz_structures":[{"name":"L1","spins":[1,1,1],"structure":"1"}],
                "couplings":[],
                "vertex_rules":[{"name":"V_1","particles":["phi","phi","phi"],"color_structures":["1"],"lorentz_structures":["L1"],"couplings":[[null]]}]
            }"#,
        )
        .unwrap())
    }

    #[test]
    fn compact_dot_resolves_particles_slots_numerators_ports_and_routing() {
        let model = scalar_model();
        let dot = r#"digraph triangle {
            graph [num="5"];
            ext [style=invis];
            a [num="2"];
            ext -> a:4 [id=0, pdg=25];
            b -> ext [id=1, particle="phi"];
            c -> ext [id=2, particle="phi"];
            a -> b [id=3, particle="phi", num="3", lmb_id=0];
            b -> c [id=4, particle="phi"];
            c -> a [id=5, particle="phi"];
        }"#;
        let diagram = FeynmanDiagram::from_dot(model.clone(), dot).unwrap();
        diagram.validate().unwrap();
        assert_eq!(diagram.loop_count(), 1);
        assert_eq!(diagram.numerator().expression(), &Atom::num(6));
        assert_eq!(diagram.numerator_prefactor().expression(), &Atom::num(5));
        assert_eq!(diagram.loop_momentum_basis().loop_edges, vec![EdgeId(3)]);
        assert!(
            diagram
                .vertices()
                .all(|(_, vertex)| vertex.interaction.is_some())
        );
        assert_eq!(
            diagram
                .half_edge_id(DiagramHalfEdge {
                    edge: EdgeId(0),
                    endpoint: DiagramEndpoint::Target
                })
                .unwrap()
                .0,
            4
        );
        assert_eq!(
            FeynmanDiagram::from_dot(model, &diagram.to_dot().unwrap())
                .unwrap()
                .to_json()
                .unwrap(),
            diagram.to_json().unwrap()
        );
    }

    #[test]
    fn compact_dot_sews_initial_states_and_selects_physical_cuts() {
        let model = scalar_model();
        let dot = r#"digraph bubble {
            graph [final_state="phi,phi"];
            ext [style=invis];
            ext -> a [particle="phi", is_cut=9];
            b -> ext [particle="phi", is_cut=9];
            a -> b [particle="phi", lmb_id=0];
            b -> a [particle="phi"];
        }"#;
        let diagram = FeynmanDiagram::from_dot(model.clone(), dot).unwrap();
        diagram.validate().unwrap();
        assert_eq!(diagram.loop_count(), 1);
        assert_eq!(diagram.cuts().len(), 1);
        assert_eq!(diagram.cuts()[0].cut.len(), 2);
        assert_eq!(diagram.cuts()[0].left.loop_count, 0);
        assert_eq!(diagram.cuts()[0].right.loop_count, 0);
        assert_eq!(diagram.topology_threshold_candidates().len(), 1);
        assert_eq!(
            diagram
                .edges()
                .filter(|(_, _, edge)| edge.external.is_some())
                .count(),
            1
        );
        assert_eq!(
            FeynmanDiagram::from_dot(model.clone(), &diagram.to_dot().unwrap())
                .unwrap()
                .to_json()
                .unwrap(),
            diagram.to_json().unwrap()
        );
        assert!(FeynmanDiagram::from_dot(model.clone(), &dot.replace("phi,phi", "phi")).is_err());
        assert!(
            FeynmanDiagram::from_dot(
                model.clone(),
                &dot.replace("graph [final_state=\"phi,phi\"];", "")
            )
            .is_err()
        );
        assert!(FeynmanDiagram::from_dot(model, &dot.replace("b -> ext", "ext -> b")).is_err());
    }

    #[test]
    fn compact_dot_rejects_inconsistent_model_data_and_loop_slots() {
        let model = scalar_model();
        for dot in [
            r#"digraph { ext [style=invis]; ext -> a [particle="missing"]; a -> ext [particle="phi"]; a -> ext [particle="phi"]; }"#,
            r#"digraph { ext [style=invis]; ext -> a [particle="phi"]; a -> ext [particle="phi"]; }"#,
            r#"digraph { ext [style=invis]; ext -> a [particle="phi", lmb_id=0]; a -> ext [particle="phi"]; a -> ext [particle="phi"]; }"#,
            r#"digraph { ext [style=invis]; ext -> a [particle="phi", pdg=999]; a -> ext [particle="phi"]; a -> ext [particle="phi"]; }"#,
        ] {
            assert!(
                FeynmanDiagram::from_dot(model.clone(), dot).is_err(),
                "{dot}"
            );
        }
    }

    #[test]
    fn native_vertex_metadata_does_not_become_compact() {
        let model = scalar_model();
        let input = r#"digraph sunset {
            a [ATTRIBUTES];
            a -> b [particle="phi"];
            a -> b [particle="phi"];
            a -> b [particle="phi"];
        }"#;
        let compact = input.replace("ATTRIBUTES", "label=\"a\"");
        assert_eq!(
            FeynmanDiagram::from_dot(model.clone(), &compact)
                .unwrap()
                .loop_count(),
            2
        );
        let compact = input.replace("ATTRIBUTES", "num=\"2\", label=\"a\"");
        assert_eq!(
            FeynmanDiagram::from_dot(model.clone(), &compact)
                .unwrap()
                .numerator()
                .expression(),
            &Atom::num(2)
        );
        let mut accepted = Vec::new();
        for metadata in [
            "interaction_id=9999",
            "feynkit_name=\"native-vertex\"",
            "numerator=\"2\"",
            "external_state=\"incoming\"",
            "external_index=0",
            "external_connection=3",
        ] {
            let annotated = input.replace("ATTRIBUTES", metadata);
            for result in [
                FeynmanDiagram::from_dot(model.clone(), &annotated).map(|_| ()),
                FeynmanDiagram::from_dot_set(model.clone(), &annotated).map(|_| ()),
            ] {
                match result {
                    Err(DiagramError::MissingDotAttribute {
                        attribute: "model_fingerprint",
                        ..
                    }) => {}
                    Ok(_) => accepted.push(metadata),
                    Err(error) => panic!("unexpected error for {metadata}: {error}"),
                }
            }
        }
        assert!(
            accepted.is_empty(),
            "native vertex metadata was silently accepted as compact: {accepted:?}"
        );
    }

    #[test]
    fn canonical_dot_missing_fingerprint_does_not_become_compact() {
        let model = scalar_model();
        let diagram = FeynmanDiagram::from_dot(model.clone(), r#"digraph { ext [style=invis]; ext -> a [particle="phi"]; a -> ext [particle="phi"]; a -> ext [particle="phi"]; }"#).unwrap();
        let dot = diagram.to_dot().unwrap().replace(
            &format!("model_fingerprint=\"{}\", ", model.structure_fingerprint()),
            "",
        );
        assert!(matches!(
            FeynmanDiagram::from_dot(model, &dot),
            Err(DiagramError::MissingDotAttribute {
                attribute: "model_fingerprint",
                ..
            })
        ));
    }

    fn external_edge(
        particle: ParticleId,
        name: &str,
        index: usize,
        state: ExternalState,
    ) -> DiagramEdge {
        let mut edge = DiagramEdge::new(particle, false);
        edge.external = Some(ExternalLeg {
            name: name.into(),
            index,
            state,
            connection: index,
        });
        edge
    }

    fn one_loop() -> FeynmanDiagram {
        let model = scalar_model();
        let rule = model.vertex_rule_id("V_1").unwrap();
        let particle = model.particle_id("phi").unwrap();
        let mut builder = FeynmanDiagram::builder(Arc::clone(&model), "bubble");
        let left = builder.add_vertex(DiagramVertex::interaction("v0", rule));
        let right = builder.add_vertex(DiagramVertex::interaction("v1", rule));
        builder
            .add_edge(
                None,
                left,
                external_edge(particle, "p1", 0, ExternalState::Incoming),
            )
            .unwrap();
        builder
            .add_edge(left, right, DiagramEdge::new(particle, false))
            .unwrap();
        builder
            .add_edge(left, right, DiagramEdge::new(particle, false))
            .unwrap();
        builder
            .add_edge(
                right,
                None,
                external_edge(particle, "p2", 1, ExternalState::Outgoing),
            )
            .unwrap();
        builder.build().unwrap()
    }

    fn sewn_box() -> FeynmanDiagram {
        let model = scalar_model();
        let particle = model.particle_id("phi").unwrap();
        let rule = model.vertex_rule_id("V_1").unwrap();
        let mut builder = FeynmanDiagram::builder(model, "sewn-box");
        let [a, b, c, d] = ["a", "b", "c", "d"]
            .map(|name| builder.add_vertex(DiagramVertex::interaction(name, rule)));
        for (source, target) in [(b, a), (a, d), (c, b), (d, c)] {
            builder
                .add_edge(source, target, DiagramEdge::new(particle, false))
                .unwrap();
        }
        for (connection, incoming, outgoing) in [(0, a, c), (1, b, d)] {
            let source = builder.add_generation_external(
                format!("in{connection}"),
                connection,
                ExternalState::Incoming,
                connection,
            );
            let target = builder.add_generation_external(
                format!("out{connection}"),
                connection + 2,
                ExternalState::Outgoing,
                connection,
            );
            builder
                .add_edge(source, incoming, DiagramEdge::new(particle, false))
                .unwrap();
            builder
                .add_edge(outgoing, target, DiagramEdge::new(particle, false))
                .unwrap();
        }
        builder.build().unwrap()
    }

    #[test]
    fn sewn_box_default_routing_roots_at_the_outgoing_attachment() {
        let original = sewn_box();
        let (left, right) = original.half_edges().partition(|half_edge| {
            let hedge = original.half_edge_id(*half_edge).unwrap();
            matches!(
                original.graph[original.graph.node_id(hedge)].name.as_str(),
                "a" | "b"
            )
        });
        let original = original.with_cut_partitions(vec![(left, right)]).unwrap();
        let routed = original
            .clone()
            .with_first_loop_momentum_basis_in_edge_order(&[
                EdgeId(2),
                EdgeId(3),
                EdgeId(4),
                EdgeId(5),
            ])
            .unwrap();
        // With the outgoing root, the independent loop is a physical cut
        // momentum. Both cut momenta vanish spatially at K=0 in the centre-of-
        // mass frame P0=-P1. An incoming root instead selects the t-channel
        // edge, putting K=0 outside the massive two-particle LU cut surface.
        assert_eq!(routed.loop_momentum_basis().loop_edges, [EdgeId(4)]);
        for cut_edge in [EdgeId(3), EdgeId(4)] {
            let shift = &routed.loop_momentum_basis().edge_signatures[&cut_edge].external;
            assert_eq!(shift.len(), 2);
            assert_eq!(shift.get(0), shift.get(1));
        }
        assert_eq!(
            routed.canonical_key().unwrap(),
            original.canonical_key().unwrap()
        );
        assert_eq!(routed.numerator(), original.numerator());
    }

    fn one_loop_reordered() -> FeynmanDiagram {
        let model = scalar_model();
        let rule = model.vertex_rule_id("V_1").unwrap();
        let particle = model.particle_id("phi").unwrap();
        let mut builder = FeynmanDiagram::builder(Arc::clone(&model), "renamed");
        let right = builder.add_vertex(DiagramVertex::interaction("right", rule));
        let left = builder.add_vertex(DiagramVertex::interaction("left", rule));
        builder
            .add_edge_with_slots(
                right,
                None,
                external_edge(particle, "out", 1, ExternalState::Outgoing),
                VertexSlot(2),
                VertexSlot(0),
            )
            .unwrap();
        builder
            .add_edge_with_slots(
                left,
                right,
                DiagramEdge::new(particle, false),
                VertexSlot(1),
                VertexSlot(0),
            )
            .unwrap();
        builder
            .add_edge_with_slots(
                None,
                left,
                external_edge(particle, "in", 0, ExternalState::Incoming),
                VertexSlot(0),
                VertexSlot(0),
            )
            .unwrap();
        builder
            .add_edge_with_slots(
                left,
                right,
                DiagramEdge::new(particle, false),
                VertexSlot(2),
                VertexSlot(1),
            )
            .unwrap();
        builder.build().unwrap()
    }

    fn cut_scalar_line() -> FeynmanDiagram {
        let model = scalar_model();
        let particle = model.particle_id("phi").unwrap();
        let mut builder = FeynmanDiagram::builder(model, "cut-scalar-line");
        let left = builder.add_vertex(DiagramVertex {
            name: "left".into(),
            interaction: None,
            numerator: SymbolicTensor::infer(Atom::one()).unwrap(),
        });
        let right = builder.add_vertex(DiagramVertex {
            name: "right".into(),
            interaction: None,
            numerator: SymbolicTensor::infer(Atom::one()).unwrap(),
        });
        let initial = builder
            .add_edge(
                left,
                right,
                external_edge(particle, "p", 0, ExternalState::Incoming),
            )
            .unwrap();
        let crossing = builder
            .add_edge(left, right, DiagramEdge::new(particle, false))
            .unwrap();
        let source = |edge| DiagramHalfEdge {
            edge,
            endpoint: DiagramEndpoint::Source,
        };
        let target = |edge| DiagramHalfEdge {
            edge,
            endpoint: DiagramEndpoint::Target,
        };
        let side = |half_edges| DiagramCutSide {
            half_edges,
            coupling_orders: BTreeMap::new(),
            loop_count: 0,
        };
        builder
            .cuts(vec![DiagramCut {
                cut: vec![target(crossing)],
                left: side(vec![target(initial), target(crossing)]),
                right: side(vec![source(initial), source(crossing)]),
            }])
            .build()
            .unwrap()
    }

    fn cut_scalar_bubble() -> FeynmanDiagram {
        let model = scalar_model();
        let rule = model.vertex_rule_id("V_1").unwrap();
        let particle = model.particle_id("phi").unwrap();
        let mut builder = FeynmanDiagram::builder(model, "cut-scalar-bubble");
        let a = builder.add_vertex(DiagramVertex::interaction("left", rule));
        let b = builder.add_vertex(DiagramVertex::interaction("right", rule));
        let initial = builder
            .add_edge(
                a,
                b,
                external_edge(particle, "p", 0, ExternalState::Incoming),
            )
            .unwrap();
        let first = builder
            .add_edge(a, b, DiagramEdge::new(particle, false))
            .unwrap();
        let second = builder
            .add_edge(a, b, DiagramEdge::new(particle, false))
            .unwrap();
        let source = |edge| DiagramHalfEdge {
            edge,
            endpoint: DiagramEndpoint::Source,
        };
        let target = |edge| DiagramHalfEdge {
            edge,
            endpoint: DiagramEndpoint::Target,
        };
        let left = vec![target(initial), target(first), target(second)];
        let right = vec![source(initial), source(first), source(second)];
        let cut = vec![target(first), target(second)];
        let side = |half_edges| DiagramCutSide {
            half_edges,
            coupling_orders: BTreeMap::new(),
            loop_count: 0,
        };
        let diagram = builder
            .cuts(vec![DiagramCut {
                cut: cut.clone(),
                left: side(left.clone()),
                right: side(right.clone()),
            }])
            .topology_threshold_candidates(vec![DiagramThresholdCandidate { cut, left, right }])
            .build()
            .unwrap();
        diagram.validate().unwrap();
        diagram
    }

    /// The sewn scalar bubble without physical cuts, and its edges
    /// `[initial, first, second]`.
    fn uncut_scalar_bubble() -> (FeynmanDiagramBuilder, [EdgeId; 3]) {
        let model = scalar_model();
        let rule = model.vertex_rule_id("V_1").unwrap();
        let particle = model.particle_id("phi").unwrap();
        let mut builder = FeynmanDiagram::builder(model, "selection-only-bubble");
        let a = builder.add_vertex(DiagramVertex::interaction("left", rule));
        let b = builder.add_vertex(DiagramVertex::interaction("right", rule));
        let initial = builder
            .add_edge(
                a,
                b,
                external_edge(particle, "p", 0, ExternalState::Incoming),
            )
            .unwrap();
        let first = builder
            .add_edge(a, b, DiagramEdge::new(particle, false))
            .unwrap();
        let second = builder
            .add_edge(a, b, DiagramEdge::new(particle, false))
            .unwrap();
        (builder, [initial, first, second])
    }

    /// A spectator record crossing `edges` at their target endpoints.
    fn spectator_cut(edges: &[EdgeId], left: &[usize], right: &[usize]) -> DiagramSpectatorCut {
        DiagramSpectatorCut {
            cut: edges
                .iter()
                .map(|&edge| DiagramHalfEdge {
                    edge,
                    endpoint: DiagramEndpoint::Target,
                })
                .collect(),
            left_spectators: left.to_vec(),
            right_spectators: right.to_vec(),
        }
    }

    fn selection_only_scalar_bubble() -> FeynmanDiagram {
        let (builder, [_, first, second]) = uncut_scalar_bubble();
        let diagram = builder
            .spectator_cuts(vec![spectator_cut(&[first, second], &[0], &[])])
            .build()
            .unwrap();
        diagram.validate().unwrap();
        diagram
    }

    #[test]
    fn selection_only_state_is_exactly_the_documented_invariant() {
        // An unmarked cut-less sewn diagram is still rejected.
        let (builder, [initial, first, second]) = uncut_scalar_bubble();
        assert!(matches!(
            builder.build().and_then(|diagram| diagram.validate()),
            Err(DiagramError::MissingCrossSectionCuts)
        ));

        let diagram = selection_only_scalar_bubble();
        assert!(diagram.is_selection_only());
        assert!(diagram.cuts().is_empty());
        assert!(diagram.topology_threshold_candidates().is_empty());
        for invalid in [
            vec![spectator_cut(&[first, second], &[], &[])],
            vec![spectator_cut(&[first, second], &[7], &[])],
            vec![spectator_cut(&[initial], &[0], &[])],
            // Crossing one of two parallel edges does not separate their vertices.
            vec![spectator_cut(&[first], &[0], &[])],
        ] {
            assert!(matches!(
                diagram.clone().with_spectator_cuts(invalid),
                Err(DiagramError::InvalidSpectatorCut { .. })
            ));
        }
        // A diagram with physical cuts cannot also be selection-only.
        assert!(matches!(
            cut_scalar_bubble().with_spectator_cuts(vec![spectator_cut(
                &[first, second],
                &[0],
                &[]
            )]),
            Err(DiagramError::InvalidSpectatorCut { .. })
        ));
        // Installing physical cuts supersedes the selection-only state.
        let promoted = diagram
            .clone()
            .with_cuts(cut_scalar_bubble().cuts().to_vec())
            .unwrap();
        assert!(!promoted.is_selection_only());
        assert_eq!(promoted.cuts(), cut_scalar_bubble().cuts());
    }

    #[test]
    fn partial_parallel_spectator_cuts_are_rejected_on_every_path() {
        // Two records with the same sides: one crosses `first` only, the other
        // both parallel edges. Only the second is a cut; the first would share
        // a canonical key with it, so it is rejected wherever it can enter.
        let (builder, [_, first, second]) = uncut_scalar_bubble();
        let partial = builder
            .spectator_cuts(vec![spectator_cut(&[first], &[0], &[])])
            .build()
            .unwrap();
        let complete = selection_only_scalar_bubble();
        assert_eq!(
            complete.spectator_cuts(),
            [spectator_cut(&[first, second], &[0], &[])]
        );
        assert!(matches!(
            partial.validate(),
            Err(DiagramError::InvalidSpectatorCut { .. })
        ));
        let model = partial.model_arc();
        assert!(matches!(
            FeynmanDiagram::from_json(Arc::clone(&model), &partial.to_json().unwrap()),
            Err(DiagramError::InvalidSpectatorCut { .. })
        ));
        assert!(matches!(
            FeynmanDiagram::from_dot(Arc::clone(&model), &partial.to_dot().unwrap()),
            Err(DiagramError::InvalidSpectatorCut { .. })
        ));
        assert!(matches!(
            complete
                .clone()
                .with_spectator_cuts(vec![spectator_cut(&[first], &[0], &[])]),
            Err(DiagramError::InvalidSpectatorCut { .. })
        ));
    }

    #[test]
    fn spectator_cuts_cross_oppositely_oriented_parallel_edges_together() {
        // Parallel fermion lines `a -> b` and `b -> a` differ in orientation.
        // A record crossing only one of them is invalid; crossing both is a
        // cut whose half-edges keep each line's own endpoint at `b`.
        let model = fermion_model();
        let particle = model.particle_id("f").unwrap();
        let mut builder = FeynmanDiagram::builder(model, "oriented-parallel-lines");
        let vertex = |name: &str| DiagramVertex {
            name: name.into(),
            interaction: None,
            numerator: SymbolicTensor::infer(Atom::one()).unwrap(),
        };
        let a = builder.add_vertex(vertex("a"));
        let b = builder.add_vertex(vertex("b"));
        let mut initial = external_edge(particle, "p", 0, ExternalState::Incoming);
        initial.directed = true;
        builder.add_edge(a, b, initial).unwrap();
        let forward = builder
            .add_edge(a, b, DiagramEdge::new(particle, true))
            .unwrap();
        let backward = builder
            .add_edge(b, a, DiagramEdge::new(particle, true))
            .unwrap();
        let at_b = [
            DiagramHalfEdge {
                edge: forward,
                endpoint: DiagramEndpoint::Target,
            },
            DiagramHalfEdge {
                edge: backward,
                endpoint: DiagramEndpoint::Source,
            },
        ];
        let record = |cut: Vec<DiagramHalfEdge>| DiagramSpectatorCut {
            cut,
            left_spectators: vec![0],
            right_spectators: Vec::new(),
        };
        let diagram = builder
            .spectator_cuts(vec![record(at_b.to_vec())])
            .build()
            .unwrap();
        diagram.validate().unwrap();
        for single in at_b {
            assert!(matches!(
                diagram
                    .clone()
                    .with_spectator_cuts(vec![record(vec![single])]),
                Err(DiagramError::InvalidSpectatorCut { .. })
            ));
        }
        let model = diagram.model_arc();
        let from_json =
            FeynmanDiagram::from_json(Arc::clone(&model), &diagram.to_json().unwrap()).unwrap();
        assert_eq!(from_json.spectator_cuts(), diagram.spectator_cuts());
        let from_dot =
            FeynmanDiagram::from_dot(Arc::clone(&model), &diagram.to_dot().unwrap()).unwrap();
        assert_eq!(from_dot.spectator_cuts(), diagram.spectator_cuts());
        assert_eq!(from_dot.id(), diagram.id());
    }

    #[test]
    fn selection_only_diagrams_round_trip_and_enter_the_diagram_id() {
        let model = selection_only_scalar_bubble().model_arc();
        let (_, [_, first, second]) = uncut_scalar_bubble();
        // Parallel edges, and the same connection named on both sides.
        for record in [
            spectator_cut(&[first, second], &[0], &[]),
            spectator_cut(&[first, second], &[0], &[0]),
        ] {
            let diagram = selection_only_scalar_bubble()
                .with_spectator_cuts(vec![record.clone()])
                .unwrap();
            assert_eq!(diagram.spectator_cuts(), [record]);
            let json = diagram.to_json().unwrap();
            let from_json = FeynmanDiagram::from_json(Arc::clone(&model), &json).unwrap();
            assert_eq!(from_json.spectator_cuts(), diagram.spectator_cuts());
            assert_eq!(from_json.id(), diagram.id());
            let from_dot =
                FeynmanDiagram::from_dot(Arc::clone(&model), &diagram.to_dot().unwrap()).unwrap();
            assert_eq!(from_dot.spectator_cuts(), diagram.spectator_cuts());
            assert_eq!(from_dot.to_json().unwrap(), json);
        }
        let diagram = selection_only_scalar_bubble();
        // Diagrams with physical cuts keep their exports unchanged.
        let physical = cut_scalar_bubble();
        assert!(!physical.to_json().unwrap().contains("spectator_cuts"));
        assert!(!physical.to_dot().unwrap().contains("spectator_cuts"));
        // The record is part of the canonical key and the content-derived ID.
        let ids = [&[0][..], &[], &[0]]
            .into_iter()
            .zip([&[][..], &[0], &[0]])
            .map(|(left, right)| {
                diagram
                    .clone()
                    .with_spectator_cuts(vec![spectator_cut(&[first, second], left, right)])
                    .unwrap()
                    .id()
            })
            .collect::<BTreeSet<_>>();
        assert_eq!(ids.len(), 3);
        // A selection-only diagram is displayed as a cross-section graph.
        assert!(
            diagram
                .to_linnest(None, &BTreeSet::new(), None, "(:)")
                .unwrap()
                .contains("cross-section")
        );
    }

    #[test]
    fn excision_keeps_the_selection_only_state_only_for_the_full_region() {
        let diagram = selection_only_scalar_bubble();
        let full = diagram.excise(&diagram.graph.full_filter(), &[]).unwrap();
        assert_eq!(full.spectator_cuts(), diagram.spectator_cuts());
        assert_eq!(full.id(), diagram.id());
        // A proper region opens the sewn carrier and inherits no cuts at all.
        let (_, [_, first, second]) = uncut_scalar_bubble();
        let mut internal: SuBitGraph = diagram.graph.empty_subgraph();
        for edge in [first, second] {
            internal.add(diagram.graph[&EdgeIndex(edge.0)].1);
        }
        let region = diagram.excise(&internal, &[]).unwrap();
        region.validate().unwrap();
        assert!(!region.is_selection_only());
        assert!(region.cuts().is_empty());
    }

    fn fermion_model() -> Arc<Model> {
        Arc::new(Model::from_json(
            r#"{
                "name":"fermion","restriction":null,"orders":[],
                "parameters":[
                    {"name":"ZERO","lhablock":null,"lhacode":null,"nature":"internal","parameter_type":"real","value":[0.0,0.0],"expression":null},
                    {"name":"M","lhablock":"MASS","lhacode":[1],"nature":"external","parameter_type":"real","value":[1.0,0.0],"expression":null}
                ],
                "particles":[
                    {"pdg_code":1,"name":"f","antiname":"f~","spin":2,"color":1,"mass":"M","width":"ZERO","texname":"f","antitexname":"fbar","charge":0.0,"ghost_number":0,"lepton_number":1,"y_charge":0},
                    {"pdg_code":-1,"name":"f~","antiname":"f","spin":2,"color":1,"mass":"M","width":"ZERO","texname":"fbar","antitexname":"f","charge":0.0,"ghost_number":0,"lepton_number":-1,"y_charge":0}
                ],
                "propagators":[{"name":"f_prop","particle":"f","numerator":"1","denominator":"P-M"}],
                "lorentz_structures":[{"name":"L_f","spins":[2],"structure":"1"}],
                "couplings":[],
                "vertex_rules":[
                    {"name":"V_f","particles":["f"],"color_structures":["1"],"lorentz_structures":["L_f"],"couplings":[[null]]},
                    {"name":"V_af","particles":["f~"],"color_structures":["1"],"lorentz_structures":["L_f"],"couplings":[[null]]}
                ]
            }"#,
        )
        .unwrap())
    }

    fn directed_fermion_line() -> FeynmanDiagram {
        let model = fermion_model();
        let anti_rule = model.vertex_rule_id("V_af").unwrap();
        let particle_rule = model.vertex_rule_id("V_f").unwrap();
        let fermion = model.particle_id("f").unwrap();
        let mut builder = FeynmanDiagram::builder(Arc::clone(&model), "fermion-line");
        let anti = builder.add_vertex(DiagramVertex::interaction("anti", anti_rule));
        let particle = builder.add_vertex(DiagramVertex::interaction("particle", particle_rule));
        builder
            .add_edge(anti, particle, DiagramEdge::new(fermion, true))
            .unwrap();
        builder.build().unwrap()
    }

    #[test]
    fn finalization_remaps_indices_inside_momentum_arguments() {
        let model = scalar_model();
        let particle = model.particle_id("phi").unwrap();
        let rule = model.vertex_rule_id("V_1").unwrap();
        let mut builder = FeynmanDiagram::builder(model, "nested-momentum-indices");
        let external = builder.add_generation_external("in", 0, ExternalState::Incoming, 0);
        let vertex = builder.add_vertex(DiagramVertex::interaction("vertex", rule));
        builder
            .add_edge(vertex, vertex, DiagramEdge::new(particle, false))
            .unwrap();
        builder
            .add_edge(external, vertex, DiagramEdge::new(particle, false))
            .unwrap();
        let numerator = Atom::parse(
            "gammalooprs::Q(0,spenso::mink(4,gammalooprs::edge(0,1)))\
             *spenso::g(spenso::mink(4,gammalooprs::edge(0,1)),\
             spenso::mink(4,gammalooprs::hedge(0,1)))\
             +gammalooprs::Q(0,spenso::mink(4,gammalooprs::hedge(0,1)))",
            "feynkit_graph",
            ParseSettings::default(),
        )
        .unwrap();
        let diagram = builder
            .numerator(NumeratorInterface::admit(numerator, None).unwrap())
            .build()
            .unwrap();
        let (edge, _, _) = diagram
            .edges()
            .find(|(_, _, edge)| edge.external.is_none())
            .unwrap();
        let hedge = diagram
            .half_edge_id(DiagramHalfEdge {
                edge,
                endpoint: DiagramEndpoint::Source,
            })
            .unwrap();
        assert_ne!(edge.0, 0);
        assert_ne!(hedge.0, 0);
        let expected = Atom::parse(
            format!(
                "gammalooprs::Q({e},spenso::mink(4,gammalooprs::edge({e},1)))\
                 *spenso::g(spenso::mink(4,gammalooprs::edge({e},1)),\
                 spenso::mink(4,gammalooprs::hedge({h},1)))\
                 +gammalooprs::Q({e},spenso::mink(4,gammalooprs::hedge({h},1)))",
                e = edge.0,
                h = hedge.0,
            ),
            "feynkit_graph",
            ParseSettings::default(),
        )
        .unwrap();
        assert_eq!(NumeratorInterface::export(diagram.numerator()).0, expected);
    }

    #[test]
    fn finalization_transports_signed_momentum_sums_once() {
        for (coefficient, explicit) in [(1, false), (1, true), (2, false), (2, true)] {
            let model = scalar_model();
            let particle = model.particle_id("phi").unwrap();
            let rule = model.vertex_rule_id("V_1").unwrap();
            let mut builder = FeynmanDiagram::builder(model, "signed-momentum-sum");
            let incoming = builder.add_generation_external("in", 0, ExternalState::Incoming, 0);
            let outgoing_1 = builder.add_generation_external("out1", 1, ExternalState::Outgoing, 1);
            let outgoing_2 = builder.add_generation_external("out2", 2, ExternalState::Outgoing, 2);
            let vertex = builder.add_vertex(DiagramVertex::interaction("vertex", rule));
            // All edge IDs change; the incoming edge also reverses its flow.
            builder
                .add_edge(vertex, outgoing_2, DiagramEdge::new(particle, false))
                .unwrap();
            builder
                .add_edge(vertex, incoming, DiagramEdge::new(particle, false))
                .unwrap();
            builder
                .add_edge(vertex, outgoing_1, DiagramEdge::new(particle, false))
                .unwrap();
            // Each transported vector contributes to one common output port.
            // Different free labels cannot be added as a typed tensor sum.
            let numerator = Atom::parse(
                format!(
                    "-{coefficient}*gammalooprs::Q(1,spenso::mink(4,gammalooprs::hedge(2,1)))*spenso::g(spenso::mink(4,gammalooprs::hedge(2,1)),spenso::mink(4,991))\
                     -gammalooprs::Q(0,spenso::mink(4,gammalooprs::edge(0,1)))*spenso::g(spenso::mink(4,gammalooprs::edge(0,1)),spenso::mink(4,991))\
                     +gammalooprs::Q(2,spenso::mink(4,gammalooprs::vertex(3,1)))*spenso::g(spenso::mink(4,gammalooprs::vertex(3,1)),spenso::mink(4,991))"
                ),
                "feynkit_graph",
                ParseSettings::default(),
            )
            .unwrap();
            let numerator = NumeratorInterface::admit(numerator, None).unwrap();
            builder.vertices[vertex.0].numerator = numerator.clone();
            if explicit {
                builder = builder.numerator(numerator);
            }
            let diagram = builder.build().unwrap();
            let expected = Atom::parse(
                format!(
                    "{coefficient}*gammalooprs::Q(0,spenso::mink(4,gammalooprs::hedge(0,1)))*spenso::g(spenso::mink(4,gammalooprs::hedge(0,1)),spenso::mink(4,991))\
                     -gammalooprs::Q(2,spenso::mink(4,gammalooprs::edge(2,1)))*spenso::g(spenso::mink(4,gammalooprs::edge(2,1)),spenso::mink(4,991))\
                     +gammalooprs::Q(1,spenso::mink(4,gammalooprs::vertex(0,1)))*spenso::g(spenso::mink(4,gammalooprs::vertex(0,1)),spenso::mink(4,991))"
                ),
                "feynkit_graph",
                ParseSettings::default(),
            )
            .unwrap();
            // The fragment, and an explicit aggregate, are each transported
            // once. Either way, the aggregate is the fragment owning its
            // contractions, as selected, validated and serialized.
            let (vertex, fragment) = diagram.vertices().next().unwrap();
            assert_eq!(
                NumeratorInterface::export(&fragment.numerator).0,
                expected,
                "coefficient {coefficient}"
            );
            assert!(
                diagram
                    .numerator()
                    .same_value(&fragment.scoped_numerator(NodeIndex(vertex.0)).unwrap()),
                "coefficient {coefficient}, explicit {explicit}"
            );
            diagram.validate().unwrap();
            let graph = diagram.underlying();
            assert!(
                diagram
                    .numerator_of(&graph.full_filter(), &graph.empty_subgraph())
                    .unwrap()
                    .same_value(diagram.numerator())
            );
            let restored =
                FeynmanDiagram::from_dot(diagram.model_arc(), &diagram.to_dot().unwrap()).unwrap();
            assert!(restored.numerator().same_value(diagram.numerator()));
        }
    }

    #[test]
    fn routing_collects_numeric_signs_without_distributing_products() {
        use symbolica::atom::AtomView;

        let diagram = one_loop();
        let basis = diagram.loop_momentum_basis();
        let q = symbols::momentum().call(basis.tree_edges[0].0);
        let routed = basis.route_expression(&q);
        assert!(matches!(routed.as_view(), AtomView::Add(_)));
        let a = Atom::var(symbolica::symbol!("routing_test::a"));
        let b = Atom::var(symbolica::symbol!("routing_test::b"));
        let c = Atom::var(symbolica::symbol!("routing_test::c"));
        let factors = (&a + &b) * (&a + &c);

        // Substitution exposes a negated momentum sum. Cancel its components
        // while leaving the other numerator factors as a product of sums.
        let expression = (-&q + &routed + &c) * &factors;
        let expected = &c * factors;
        assert_eq!(basis.route_expression(&expression), expected);
        assert_eq!(basis.route_expression(&(-q + routed)), Atom::Zero);
        assert_eq!(basis.route_expression(&expected), expected);
    }

    #[test]
    fn uv_expansion_preserves_boundary_momenta() {
        let bubble = one_loop();
        let full = bubble
            .momentum_basis_of(&bubble.graph.full_filter())
            .unwrap();
        let selected = bubble
            .momentum_basis_of(&bubble.internal_subgraph())
            .unwrap();
        assert_eq!(selected.external_edges, full.external_edges);
        assert_eq!(selected.dependent_externals, full.dependent_externals);
        for edge in selected.external_edges {
            assert_eq!(selected.edge_signatures[&edge], full.edge_signatures[&edge]);
        }
    }

    #[test]
    fn sub_region_routing_lists_one_dependent_external_per_component() {
        // p1 -> a = b -> c, with c emitting p2 and p3; only the bubble is selected.
        let model = scalar_model();
        let rule = model.vertex_rule_id("V_1").unwrap();
        let particle = model.particle_id("phi").unwrap();
        let mut builder = FeynmanDiagram::builder(Arc::clone(&model), "bubble-tree");
        let [a, b, c] =
            ["a", "b", "c"].map(|name| builder.add_vertex(DiagramVertex::interaction(name, rule)));
        builder
            .add_edge(
                None,
                a,
                external_edge(particle, "p1", 0, ExternalState::Incoming),
            )
            .unwrap();
        for (source, target) in [(a, b), (a, b), (b, c)] {
            builder
                .add_edge(source, target, DiagramEdge::new(particle, false))
                .unwrap();
        }
        for (name, index) in [("p2", 1), ("p3", 2)] {
            builder
                .add_edge(
                    c,
                    None,
                    external_edge(particle, name, index, ExternalState::Outgoing),
                )
                .unwrap();
        }
        let diagram = builder.build().unwrap();
        let mut selected: SuBitGraph = diagram.graph.empty_subgraph();
        for edge in [1, 2] {
            selected.add(diagram.graph[&EdgeIndex(edge)].1);
        }
        let basis = diagram.momentum_basis_of(&selected).unwrap();
        assert_eq!(basis.loop_edges.len(), 1);
        assert_eq!(basis.dependent_externals.len(), 1, "{basis:?}");
    }

    #[test]
    fn uv_expansion_treats_an_omitted_chord_as_soft() {
        use linnet::half_edge::subgraph::ModifySubSet;
        let model = scalar_model();
        let particle = model.particle_id("phi").unwrap();
        let rule = model.vertex_rule_id("V_1").unwrap();
        let mut builder = FeynmanDiagram::builder(model, "sunset");
        let left = builder.add_vertex(DiagramVertex::interaction("left", rule));
        let right = builder.add_vertex(DiagramVertex::interaction("right", rule));
        for _ in 0..3 {
            builder
                .add_edge(left, right, DiagramEdge::new(particle, false))
                .unwrap();
        }
        let diagram = builder.build().unwrap();
        let mut selected = diagram.internal_subgraph();
        selected.sub(diagram.graph[&EdgeIndex(2)].1);
        let basis = diagram.momentum_basis_of(&selected).unwrap();
        assert_eq!(basis.loop_edges.len(), 1);
        assert_eq!(basis.external_edges, vec![EdgeId(2)]);
        assert!(basis.dependent_externals.is_empty());
        let mass = Atom::var(symbolica::symbol!("feynkit_graph::test_mUV"));
        let soft = symbolica::function!(symbols::momentum(), 2, 0);
        let scalar = diagram
            .uv_expansion_of(&selected, &mass, 4, None, &BTreeMap::new())
            .unwrap();
        let tensor = diagram
            .uv_expansion_of(&selected, &mass, 4, Some(&soft), &BTreeMap::new())
            .unwrap();
        assert_eq!(tensor, &soft * scalar);
        let momenta = (0..3)
            .map(|edge| basis.route_expression(&symbols::momentum().call(edge)))
            .fold(Atom::Zero, |a, b| a + b);
        assert_eq!(momenta.expand(), Atom::Zero);
    }

    #[test]
    fn uv_expansion_retains_logarithmic_bubble_and_quadratic_mass_correction() {
        let bubble = one_loop();
        let mass = Atom::var(symbolica::symbol!("feynkit_graph::test_mUV"));
        let selected = bubble.internal_subgraph();
        let loop_edge = bubble.momentum_basis_of(&selected).unwrap().loop_edges[0];
        let q = symbols::momentum().call(loop_edge.0);
        let q2 = Minkowski {}
            .new_rep(symbols::dimension())
            .inner_product(&q, &q);
        let a = symbolica::symbol!("feynkit_graph::uv_a_");
        let b = symbolica::symbol!("feynkit_graph::uv_b_");
        let c = symbolica::symbol!("feynkit_graph::uv_c_");
        let d = symbolica::symbol!("feynkit_graph::uv_d_");
        let explicit = |atom: Atom| {
            atom.replace(symbolica::function!(symbols::denominator(), a, b, c, d))
                .with(d)
        };
        let expansion = bubble
            .uv_expansion_of(&selected, &mass, 4, None, &BTreeMap::new())
            .unwrap();
        assert_eq!(
            (explicit(expansion) - (&q2 - mass.pow(2)).pow(-2))
                .expand()
                .cancel(),
            Atom::Zero
        );
        assert_eq!(
            bubble
                .uv_expansion_of(&selected, &mass, 2, None, &BTreeMap::new())
                .unwrap(),
            Atom::Zero
        );
        assert_eq!(
            bubble
                .uv_expansion_of(&selected, &mass, 4, Some(&Atom::Zero), &BTreeMap::new())
                .unwrap(),
            Atom::Zero
        );

        // With all soft momenta set to zero, the six-dimensional bubble keeps
        // the quadratic leading term and the logarithmic physical-mass term.
        let expansion = bubble
            .uv_expansion_of(&selected, &mass, 6, None, &BTreeMap::new())
            .unwrap();
        let basis = bubble.momentum_basis_of(&selected).unwrap();
        // Before setting external momenta to zero, the subtraction must remove
        // every divergent coefficient of the original, undeformed integrand.
        let bare = Atom::one() / bubble.denominator_of(&selected, &BTreeMap::new()).unwrap();
        let scale = symbolica::symbol!("feynkit_graph::uv_test_scale"; Scalar);
        let args = symbolica::symbol!("feynkit_graph::uv_test_args___");
        let loop_momentum = symbolica::function!(symbols::loop_momentum(), args);
        let remainder = basis
            .route_expression(&explicit(bare - &expansion))
            .replace(loop_momentum.to_pattern())
            .with(&loop_momentum / scale)
            * Atom::var(scale).pow(-6);
        assert_eq!(
            remainder
                .series(scale, Atom::Zero, 0)
                .unwrap()
                .to_atom()
                .expand()
                .cancel(),
            Atom::Zero
        );
        let mut expansion = explicit(expansion);
        for edge in basis.external_edges {
            expansion = expansion
                .replace(symbolica::function!(symbols::momentum(), edge.0, args))
                .with(Atom::Zero);
        }
        let vacuum = &q2 - mass.pow(2);
        let expected = vacuum.pow(-2)
            + Atom::num(2)
                * (Atom::var(symbolica::symbol!("UFO::M")).pow(2) - mass.pow(2))
                * vacuum.pow(-3);
        assert_eq!((expansion - expected).expand().cancel(), Atom::Zero);
    }

    #[test]
    fn uv_expansion_matches_taylor_coefficients_for_signed_edge_powers() {
        let bubble = one_loop();
        let selected = bubble.internal_subgraph();
        let basis = bubble.momentum_basis_of(&selected).unwrap();
        let loop_edge = basis.loop_edges[0];
        let shifted_edge = basis.tree_edges[0];
        let external_edge = basis.external_edges[0];
        let k = symbols::momentum().call(loop_edge.0);
        let p = symbols::momentum().call(external_edge.0);
        assert_eq!(
            basis.route_expression(&symbols::momentum().call(shifted_edge.0)),
            basis.route_expression(&(&p - &k))
        );
        let metric = Minkowski {}.new_rep(symbols::dimension());
        let k2 = metric.inner_product(&k, &k);
        let kp = metric.inner_product(&k, &p);
        let p2 = metric.inner_product(&p, &p);
        let mass = Atom::var(symbolica::symbol!("feynkit_graph::test_mUV"));
        let mass_difference = Atom::var(symbolica::symbol!("UFO::M")).pow(2) - mass.pow(2);
        let vacuum = &k2 - mass.pow(2);
        let a = symbolica::symbol!("feynkit_graph::uv_a_");
        let b = symbolica::symbol!("feynkit_graph::uv_b_");
        let c = symbolica::symbol!("feynkit_graph::uv_c_");
        let d = symbolica::symbol!("feynkit_graph::uv_d_");
        for (hard_power, shifted_power, dimension) in [(1, 2, 8), (1, 0, 4), (2, -1, 4)] {
            let powers = BTreeMap::from([(loop_edge, hard_power), (shifted_edge, shifted_power)]);
            let expanded = bubble
                .uv_expansion_of(&selected, &mass, dimension, None, &powers)
                .unwrap()
                .replace(symbolica::function!(symbols::denominator(), a, b, c, d))
                .with(d);
            // Taylor-expand (V + mUV² - m²)^-a [V - 2 k.p + p² + mUV² - m²]^-b
            // through degree two. Keep the odd term before tensor integration.
            let n = (hard_power + shifted_power) as i64;
            let shifted_power = shifted_power as i64;
            let expected = vacuum.pow(-n)
                + Atom::num(2 * shifted_power) * &kp * vacuum.pow(-n - 1)
                + (Atom::num(n) * &mass_difference - Atom::num(shifted_power) * &p2)
                    * vacuum.pow(-n - 1)
                + Atom::num(2 * shifted_power * (shifted_power + 1))
                    * kp.pow(2)
                    * vacuum.pow(-n - 2);
            // Compare rational functions over a common denominator. `cancel`
            // alone simplifies each summand and cannot certify this identity
            // when the series and oracle factor their denominators differently.
            assert_eq!((expanded - expected).together().cancel(), Atom::Zero);
        }
        let powers = BTreeMap::from([(shifted_edge, 2)]);
        assert_eq!(
            bubble
                .uv_expansion_of(&selected, &mass, 4, None, &powers)
                .unwrap(),
            Atom::Zero
        );
        let logarithmic = bubble
            .uv_expansion_of(&selected, &mass, 6, None, &powers)
            .unwrap();
        assert_eq!(
            (logarithmic
                .clone()
                .replace(symbolica::function!(symbols::denominator(), a, b, c, d))
                .with(d)
                - vacuum.pow(-3))
            .expand()
            .cancel(),
            Atom::Zero
        );
        // As for denominator_of, powers for non-selected or unknown edges are ignored.
        let mut unused_powers = powers.clone();
        unused_powers.insert(external_edge, -2);
        unused_powers.insert(EdgeId(usize::MAX), 3);
        assert_eq!(
            bubble.denominator_of(&selected, &unused_powers).unwrap(),
            bubble.denominator_of(&selected, &powers).unwrap()
        );
        assert_eq!(
            bubble
                .uv_expansion_of(&selected, &mass, 6, None, &unused_powers)
                .unwrap(),
            logarithmic
        );
    }

    #[test]
    fn uv_expansion_uses_only_selected_loops_and_preserves_tensor_numerators() {
        use linnet::half_edge::subgraph::ModifySubSet;
        let model = scalar_model();
        let particle = model.particle_id("phi").unwrap();
        let rule = model.vertex_rule_id("V_1").unwrap();
        let mut builder = FeynmanDiagram::builder(model, "two-tadpoles");
        let left = builder.add_vertex(DiagramVertex::interaction("left", rule));
        let right = builder.add_vertex(DiagramVertex::interaction("right", rule));
        builder
            .add_edge(left, left, DiagramEdge::new(particle, false))
            .unwrap();
        builder
            .add_edge(left, right, DiagramEdge::new(particle, false))
            .unwrap();
        builder
            .add_edge(right, right, DiagramEdge::new(particle, false))
            .unwrap();
        let diagram = builder.build().unwrap();
        let loop_edge = diagram
            .edges()
            .find(|(_, ends, _)| ends.source == ends.target)
            .unwrap()
            .0;
        let mut selected = diagram.graph.empty_subgraph::<SuBitGraph>();
        selected.add(diagram.graph[&EdgeIndex(loop_edge.0)].1);
        assert_eq!(
            diagram
                .momentum_basis_of(&selected)
                .unwrap()
                .loop_edges
                .len(),
            1
        );
        let mass = Atom::var(symbolica::symbol!("feynkit_graph::test_mUV"));
        let mass2 = mass.pow(2);
        let vacuum = expressions::PropagatorSymbols {
            momentum: symbols::momentum(),
            denominator: symbols::denominator(),
        }
        .denominator(EdgeIndex(loop_edge.0), &mass2, symbols::dimension());
        let expected = vacuum.pow(-1)
            + (Atom::var(symbolica::symbol!("UFO::M")).pow(2) - mass2) * vacuum.pow(-2);
        assert_eq!(
            (diagram
                .uv_expansion_of(&selected, &mass, 4, None, &BTreeMap::new())
                .unwrap()
                - expected)
                .expand(),
            Atom::Zero
        );
        let index = symbolica::symbol!("feynkit_graph::uv_test_mu");
        let tensor = symbolica::function!(
            symbols::momentum(),
            loop_edge.0,
            symbolica::function!(symbolica::symbol!("spenso::mink"), 4, index)
        );
        assert_eq!(
            diagram
                .uv_expansion_of(&selected, &mass, 2, Some(&tensor), &BTreeMap::new())
                .unwrap(),
            &tensor / &vacuum
        );
        assert_eq!(
            diagram
                .uv_expansion_of(
                    &diagram.graph.empty_subgraph(),
                    &mass,
                    4,
                    None,
                    &BTreeMap::new()
                )
                .unwrap(),
            Atom::Zero
        );
        assert!(
            diagram
                .uv_expansion_of(&selected, &mass, 0, None, &BTreeMap::new())
                .is_err()
        );
    }

    #[test]
    fn typed_uv_expansion_retains_momentum_and_generic_tensor_ports() {
        let diagram = one_loop();
        let selected = diagram.internal_subgraph();
        let basis = diagram.momentum_basis_of(&selected).unwrap();
        let edge = basis.loop_edges[0];
        let port = mink!(4, 71461);
        let momentum = function!(symbols::momentum(), edge.0, &port);
        let generic = function!(tensor_symbol!("uv_retained_generic"), &port);
        let source = SymbolicTensor::infer(momentum * generic).unwrap();
        let mass = Atom::var(symbol!("feynkit_graph::typed_uv_mass"));
        let expanded = diagram
            .uv_expansion_tensor_of(&selected, &mass, 4, Some(&source), &BTreeMap::new())
            .unwrap();
        assert!(!expanded.is_zero());
        assert!(expanded.is_scalar());
        let network = expanded
            .parse_to_symbolic_net::<AbstractIndex>(&TensorParseSettings::default())
            .unwrap();
        assert!(network.graph.dangling_indices().is_empty());
        let scalar = SymbolicTensor::infer(Atom::one()).unwrap();
        let typed_scalar = diagram
            .uv_expansion_tensor_of(&selected, &mass, 6, Some(&scalar), &BTreeMap::new())
            .unwrap();
        let raw_scalar = diagram
            .uv_expansion_of(
                &selected,
                &mass,
                6,
                Some(scalar.expression()),
                &BTreeMap::new(),
            )
            .unwrap();
        assert_eq!(typed_scalar.expression(), &raw_scalar);
        typed_scalar
            .parse_to_symbolic_net::<AbstractIndex>(&TensorParseSettings::default())
            .unwrap();
    }

    #[test]
    fn typed_uv_expansion_reports_unsupported_tensor_metadata_derivatives() {
        let diagram = one_loop();
        let selected = diagram.internal_subgraph();
        let edge = diagram.momentum_basis_of(&selected).unwrap().loop_edges[0];
        let port = mink!(4, 71463);
        let source = SymbolicTensor::infer(function!(
            tensor_symbol!("uv_metadata_derivative"),
            function!(
                symbol!("uv_owner"; Scalar),
                function!(symbols::momentum(), edge.0)
            ),
            &port
        ))
        .unwrap();
        let mass = Atom::var(symbol!("feynkit_graph::typed_uv_mass"));
        let error = diagram
            .uv_expansion_tensor_of(&selected, &mass, 4, Some(&source), &BTreeMap::new())
            .unwrap_err();
        assert!(
            matches!(error, DiagramError::UvExpansion(message) if message.contains("derivatives of tensor metadata are unsupported"))
        );
    }

    #[test]
    fn typed_uv_expansion_preserves_open_local_numerator_interface_on_tree_regions() {
        let bubble = one_loop();
        let internal_edge = bubble
            .underlying()
            .iter_edges_of(&bubble.internal_subgraph())
            .map(|(_, edge, _)| EdgeId(edge.0))
            .next()
            .unwrap();
        let port = mink!(4, 71467);
        let open_leaf = function!(tensor_symbol!("uv_tree_open_port"), &port);
        let diagram = bubble
            .map_data(
                |_, vertex| vertex.clone(),
                |id, _, edge| {
                    let mut edge = edge.clone();
                    if id == internal_edge {
                        edge.numerator =
                            NumeratorInterface::admit(open_leaf.clone(), None).unwrap();
                    }
                    edge
                },
            )
            .unwrap();
        let mut tree_region = diagram.underlying().empty_subgraph::<SuBitGraph>();
        for (hedge, candidate, _) in diagram
            .underlying()
            .iter_edges_of(&diagram.internal_subgraph())
        {
            if EdgeId(candidate.0) == internal_edge {
                tree_region.add(hedge);
            }
        }
        let empty = diagram.underlying().empty_subgraph::<SuBitGraph>();
        let local = diagram.numerator_of(&tree_region, &empty).unwrap();
        assert!(!local.structure().logical_slots().is_empty());
        let mass = Atom::var(symbol!("feynkit_graph::typed_uv_mass"));
        let implicit = diagram
            .uv_expansion_tensor_of(&tree_region, &mass, 4, None, &BTreeMap::new())
            .unwrap();
        let explicit = diagram
            .uv_expansion_tensor_of(&tree_region, &mass, 4, Some(&local), &BTreeMap::new())
            .unwrap();
        assert!(implicit.is_zero() && explicit.is_zero());
        assert_eq!(
            implicit.structure().logical_slots(),
            local.structure().logical_slots()
        );
        assert_eq!(implicit, explicit);
    }

    #[test]
    fn superficial_uv_degree_counts_local_numerators_and_internal_edges() {
        let bubble = one_loop();
        assert_eq!(bubble.superficial_degree_of_divergence(4).unwrap(), 0);
        assert_eq!(bubble.superficial_degree_of_divergence(6).unwrap(), 2);
        assert_eq!(bubble.superficial_degree_of_divergence(2).unwrap(), -2);
        let internal_edges = bubble
            .underlying()
            .iter_edges_of(&bubble.internal_subgraph())
            .map(|(_, edge, _)| EdgeId(edge.0))
            .collect::<Vec<_>>();
        let mut with_momenta = bubble
            .map_data(
                |_, vertex| {
                    let mut vertex = vertex.clone();
                    vertex.numerator = NumeratorInterface::admit(
                        symbolica::function!(
                            momentum_symbol(),
                            internal_edges[0].0,
                            symbolica::function!(
                                spenso::structure::abstract_index::AIND_SYMBOLS.cind,
                                0
                            )
                        ) + symbolica::symbol!("feynkit_graph::uv_test_mass"),
                        None,
                    )
                    .unwrap();
                    vertex
                },
                |id, _, edge| {
                    let mut edge = edge.clone();
                    if internal_edges.contains(&id) {
                        edge.numerator = NumeratorInterface::admit(
                            symbolica::function!(
                                momentum_symbol(),
                                id.0,
                                symbolica::function!(
                                    spenso::structure::abstract_index::AIND_SYMBOLS.cind,
                                    0
                                )
                            ) + symbolica::symbol!("feynkit_graph::uv_test_mass"),
                            None,
                        )
                        .unwrap();
                    }
                    edge
                },
            )
            .unwrap();
        with_momenta.numerator = FeynmanDiagram::fragment_numerator(&with_momenta.graph).unwrap();
        assert_eq!(with_momenta.superficial_degree_of_divergence(4).unwrap(), 4);
        let restored =
            FeynmanDiagram::from_json(with_momenta.model_arc(), &with_momenta.to_json().unwrap())
                .unwrap();
        assert_eq!(restored.superficial_degree_of_divergence(4).unwrap(), 4);
    }

    #[test]
    fn diagram_integral_family_matches_bubble_for_every_routing() {
        let bubble = one_loop();
        let generic = bubble
            .integral_family(&feynkit_kinematics::Kinematics::new(), &[])
            .unwrap();
        assert_eq!(generic.loop_momenta().len(), 1);
        assert_eq!(generic.external_momenta().len(), 1);
        assert_eq!(generic.denominators().len(), 2);
        let kin = generic
            .kinematics()
            .clone()
            .with_mass_squared(&generic.external_momenta()[0], symbolica::parse!("s"))
            .unwrap();
        let reference = bubble.integral_family(&kin, &[]).unwrap();
        for basis in bubble.loop_momentum_bases().unwrap() {
            let diagram = bubble
                .clone()
                .with_loop_momentum_edges(&basis.loop_edges)
                .unwrap();
            let family = diagram.integral_family(&kin, &[]).unwrap();
            assert!(family.is_complete() && family.is_independent());
            let (u, f) = family
                .symanzik(&[symbolica::parse!("x"), symbolica::parse!("y")])
                .unwrap();
            assert_eq!(u, symbolica::parse!("x+y"));
            assert!(
                (f - symbolica::parse!("UFO::M^2*(x+y)^2-s*x*y"))
                    .expand()
                    .is_zero()
            );
            assert!(family.find_mapping(&reference, 100).unwrap().is_some());
        }
        assert!(matches!(
            directed_fermion_line().integral_family(&kin, &[]),
            Err(DiagramError::IntegralFamily(IntegralFamilyError::NoLoops))
        ));
    }

    #[test]
    fn denominator_uses_only_internal_edges_and_symbolic_masses() {
        let bubble = one_loop();
        let q1 = symbolica::function!(momentum_symbol(), 1);
        let q2 = symbolica::function!(momentum_symbol(), 2);
        let mass2 = Atom::var(symbolica::symbol!("UFO::M")).pow(2);
        let metric = Minkowski {}.new_rep(symbols::dimension());
        let expected = symbolica::function!(
            symbols::denominator(),
            1,
            &q1,
            &mass2,
            metric.inner_product(&q1, &q1) - &mass2
        ) * symbolica::function!(
            symbols::denominator(),
            2,
            &q2,
            &mass2,
            metric.inner_product(&q2, &q2) - &mass2
        );
        assert_eq!(
            bubble
                .underlying()
                .iter_edges_of(&bubble.internal_subgraph())
                .map(|(_, edge, _)| EdgeId(edge.0))
                .collect::<Vec<_>>()
                .len(),
            2
        );
        assert_eq!(bubble.denominator_expression().unwrap(), expected);
        let restored =
            FeynmanDiagram::from_json(bubble.model_arc(), &bubble.to_json().unwrap()).unwrap();
        assert_eq!(restored.denominator_expression().unwrap(), expected);
        let contact = FeynmanDiagram::builder(scalar_model(), "empty")
            .build()
            .unwrap();
        assert_eq!(contact.denominator_expression().unwrap(), Atom::num(1));
    }

    #[test]
    fn json_and_dot_round_trip() {
        let diagram = one_loop();
        let from_json =
            FeynmanDiagram::from_json(diagram.model_arc(), &diagram.to_json().unwrap()).unwrap();
        assert_eq!(from_json.loop_count(), 1);
        assert_eq!(from_json.vertices().count(), 2);

        let dot = diagram.to_dot().unwrap();
        assert!(
            dot.lines().all(|line| line.trim_end() == line),
            "canonical DOT must not contain trailing whitespace"
        );
        let from_dot = FeynmanDiagram::from_dot(diagram.model_arc(), &dot).unwrap();
        assert_eq!(from_dot.name(), "bubble");
        assert_eq!(from_dot.loop_count(), 1);
        assert_eq!(from_dot.edges().count(), 4);
    }

    #[test]
    fn dot_set_round_trip() {
        let first = cut_scalar_line().with_name("first");
        let second = cut_scalar_line().with_name("second");
        let input = format!("{}\n{}", first.to_dot().unwrap(), second.to_dot().unwrap());
        let diagrams = FeynmanDiagram::from_dot_set(first.model_arc(), &input).unwrap();

        assert_eq!(
            diagrams
                .iter()
                .map(|diagram| diagram.name())
                .collect::<Vec<_>>(),
            ["first", "second"]
        );
        assert!(
            diagrams
                .iter()
                .all(|diagram| diagram.cuts() == first.cuts())
        );
        assert_eq!(
            FeynmanDiagram::from_dot_set(
                first.model_arc(),
                &format!("{input}\n// trailing comment\n")
            )
            .unwrap()
            .len(),
            2
        );
        for suffix in [
            "digraph broken {",
            "trailing garbage",
            "/* unclosed comment",
        ] {
            assert!(
                FeynmanDiagram::from_dot_set(first.model_arc(), &format!("{input}\n{suffix}"))
                    .is_err(),
                "accepted a valid prefix and discarded {suffix:?}"
            );
        }
    }

    #[test]
    fn diagram_source_roundtrips_keep_ranked_zero_and_logical_ports() {
        let ports = [
            Minkowski {}.new_rep(4).to_symbolic([]),
            spenso::structure::representation::Euclidean {}
                .new_rep(2)
                .to_symbolic([]),
        ];
        let matrix = NumeratorInterface::admit(
            symbolica::function!(
                spenso::tensor_symbol!("feynkit_graph::roundtrip_matrix"),
                &ports[0],
                &ports[1]
            ),
            None,
        )
        .unwrap();
        let zero = matrix.with_checked_expression(Atom::Zero).unwrap();
        let diagram = one_loop()
            .with_numerator(zero.clone())
            .unwrap()
            .with_projector(matrix.clone());
        for restored in [
            FeynmanDiagram::from_json(diagram.model_arc(), &diagram.to_json().unwrap()).unwrap(),
            FeynmanDiagram::from_dot(diagram.model_arc(), &diagram.to_dot().unwrap()).unwrap(),
        ] {
            assert!(restored.numerator().same_value(&zero));
            assert!(restored.projector().same_value(&matrix));
            assert_eq!(
                restored.numerator().structure().logical_slots(),
                zero.structure().logical_slots()
            );
            restored.validate().unwrap();
        }
        assert!(diagram.to_json().unwrap().contains("num_interface"));
        assert!(diagram.to_dot().unwrap().contains("num_interface"));
    }

    #[test]
    fn validates_factored_and_expanded_numerators_and_rejects_mismatches() {
        let factored =
            Atom::parse("(x+y)*(x-y)", "validation_test", ParseSettings::default()).unwrap();
        let mut diagram = one_loop()
            .with_numerator(NumeratorInterface::admit(factored.clone(), None).unwrap())
            .unwrap();
        diagram.validate().unwrap();
        diagram.validation.take();
        diagram.numerator = diagram
            .numerator
            .with_algebra_result(factored.expand())
            .unwrap();
        diagram.validate().unwrap();
        assert_eq!(
            diagram.vertices().next().unwrap().1.numerator.expression(),
            &factored,
            "exact coefficient validation must preserve the factored source fragment"
        );
        diagram.validation.take();
        diagram.numerator = diagram
            .numerator
            .try_add(&SymbolicTensor::infer(Atom::one()).unwrap())
            .unwrap();
        assert!(matches!(
            diagram.validate(),
            Err(DiagramError::NumeratorFragmentMismatch)
        ));
    }

    #[test]
    fn imports_upgrade_unscoped_aggregates_and_reject_mismatches() {
        let [x, y, mu] =
            ["x", "y", "mu"].map(|name| Atom::var(symbol!(&format!("legacy_aggregate::{name}"))));
        let slot = Minkowski {}.new_rep(4).to_symbolic([mu]);
        // The vertex closes a private contraction of its incident momenta.
        let contraction =
            function!(symbols::momentum(), 1, &slot) * function!(symbols::momentum(), 2, &slot);
        let factored = (&x + &y) * (&x - &y);
        let diagram = one_loop()
            .with_numerator(NumeratorInterface::admit(&factored * &contraction, None).unwrap())
            .unwrap();
        let scoped = diagram.serde_view();
        let dot = diagram.to_dot().unwrap();
        // Every export declares the aggregate's ports alongside its expression.
        let source = |aggregate: Atom| {
            let (expression, interface) =
                NumeratorInterface::export(&NumeratorInterface::admit(aggregate, None).unwrap());
            (
                expression.to_canonical_string(),
                interface.map(|interface| interface.canonical_ports()),
            )
        };
        let declared = |interface: &Option<Vec<String>>| {
            let ports = serde_json::to_string(interface.as_ref().unwrap()).unwrap();
            format!(
                "num_interface={}",
                FeynmanDiagram::dot_string(&ports).unwrap()
            )
        };
        // Serialize the diagram with a replacement graph-level aggregate. The
        // graph attributes precede every fragment's own declaration.
        let import = |(aggregate, interface): &(String, Option<Vec<String>>)| {
            let mut data = diagram.serde_view();
            data.numerator = aggregate.clone();
            data.num_interface = interface.clone();
            let replaced = dot
                .replacen(
                    &format!(
                        "numerator={}",
                        FeynmanDiagram::dot_string(&scoped.numerator).unwrap()
                    ),
                    &format!(
                        "numerator={}",
                        FeynmanDiagram::dot_string(aggregate).unwrap()
                    ),
                    1,
                )
                .replacen(&declared(&scoped.num_interface), &declared(interface), 1);
            assert_ne!(replaced, dot);
            [
                FeynmanDiagram::from_json(
                    diagram.model_arc(),
                    &serde_json::to_string(&data).unwrap(),
                ),
                FeynmanDiagram::from_dot(diagram.model_arc(), &replaced),
            ]
        };
        // An aggregate written with the fragment's own contraction label is the
        // unscoped product, whether its scalar coefficient is factored or not.
        for legacy in [&factored * &contraction, factored.expand() * &contraction] {
            let legacy = source(legacy);
            assert_ne!(legacy.0, scoped.numerator);
            // A scalar aggregate declares its empty port list explicitly.
            assert_eq!(legacy.1, Some(Vec::new()));
            assert_eq!(legacy.1, scoped.num_interface);
            for restored in import(&legacy) {
                let restored = restored.unwrap();
                restored.validate().unwrap();
                assert!(restored.numerator().same_value(diagram.numerator()));
                let graph = restored.underlying();
                assert!(
                    restored
                        .numerator_of(&graph.full_filter(), &graph.empty_subgraph())
                        .unwrap()
                        .same_value(restored.numerator())
                );
            }
        }
        for mismatched in [
            source((factored.expand() + Atom::one()) * &contraction),
            source(function!(symbols::momentum(), 1, &slot)),
        ] {
            for restored in import(&mismatched) {
                assert!(matches!(
                    restored,
                    Err(DiagramError::NumeratorFragmentMismatch)
                ));
            }
        }

        // Upgrading a legacy unscoped aggregate also permutes repeated
        // same-oriented public ports in a non-self-dual representation without
        // reusing the first matched source axis.
        let fundamental = ColorFundamental {}.new_rep(3);
        let port_a = fundamental.to_symbolic([Atom::num(11)]);
        let port_b = fundamental.to_symbolic([Atom::num(12)]);
        let [carrier_0, carrier_1, carrier_2] =
            [0, 1, 2].map(|index| tensor_symbol!(&format!("legacy_aggregate::carrier_{index}")));
        let base = one_loop();
        let vertices = base.vertices().map(|(id, _)| id).collect::<Vec<_>>();
        let fragment_0 = NumeratorInterface::admit(
            &factored * function!(carrier_0, &port_a) * &contraction,
            None,
        )
        .unwrap();
        let fragment_1 = NumeratorInterface::admit(
            function!(carrier_1, &port_a) * function!(carrier_2, &port_b),
            None,
        )
        .unwrap();
        let repeated = base
            .with_numerator_fragments([(vertices[0], fragment_0), (vertices[1], fragment_1)], [])
            .unwrap();
        let repeated_scoped = repeated.serde_view();
        let repeated_dot = repeated.to_dot().unwrap();
        let reordered_ports = vec![
            port_b.to_canonical_string(),
            port_a.to_canonical_string(),
            port_a.to_canonical_string(),
        ];
        assert_ne!(
            repeated_scoped.num_interface.as_ref(),
            Some(&reordered_ports)
        );
        for scalar in [factored.clone(), factored.expand()] {
            let legacy_repeated = (scalar
                * function!(carrier_0, &port_a)
                * function!(carrier_1, &port_a)
                * function!(carrier_2, &port_b)
                * &contraction)
                .to_canonical_string();
            let mut repeated_json = repeated.serde_view();
            repeated_json.numerator = legacy_repeated.clone();
            repeated_json.num_interface = Some(reordered_ports.clone());
            let repeated_dot_replaced = repeated_dot
                .replacen(
                    &format!(
                        "numerator={}",
                        FeynmanDiagram::dot_string(&repeated_scoped.numerator).unwrap()
                    ),
                    &format!(
                        "numerator={}",
                        FeynmanDiagram::dot_string(&legacy_repeated).unwrap()
                    ),
                    1,
                )
                .replacen(
                    &declared(&repeated_scoped.num_interface),
                    &declared(&Some(reordered_ports.clone())),
                    1,
                );
            assert_ne!(repeated_dot_replaced, repeated_dot);
            for restored in [
                FeynmanDiagram::from_json(
                    repeated.model_arc(),
                    &serde_json::to_string(&repeated_json).unwrap(),
                ),
                FeynmanDiagram::from_dot(repeated.model_arc(), &repeated_dot_replaced),
            ] {
                let restored = restored.unwrap();
                restored.validate().unwrap();
                assert_eq!(
                    NumeratorInterface::export(restored.numerator())
                        .1
                        .map(|interface| interface.canonical_ports()),
                    Some(reordered_ports.clone())
                );
                assert!(
                    restored
                        .numerator()
                        .same_value(&repeated.numerator().permuted(&[2, 0, 1]).unwrap())
                );
            }
        }
    }

    #[test]
    fn fragment_updates_preserve_routing_and_invalidate_validation() {
        let original = one_loop();
        original.validate().unwrap();
        let vertex = original.vertices().next().unwrap().0;
        let edge = original
            .edges()
            .find(|(_, _, data)| data.external.is_none())
            .unwrap()
            .0;
        let updated = original
            .clone()
            .with_numerator_fragments(
                [(vertex, SymbolicTensor::infer(Atom::num(2)).unwrap())],
                [(edge, SymbolicTensor::infer(Atom::num(3)).unwrap())],
            )
            .unwrap();
        assert_eq!(updated.numerator().expression(), &Atom::num(6));
        assert_eq!(updated.id(), original.id());
        assert_eq!(
            updated.loop_momentum_basis(),
            original.loop_momentum_basis()
        );
        updated.validate().unwrap();

        let inconsistent = updated
            .map_data(
                |_, data| data.clone(),
                |id, _, data| {
                    let mut data = data.clone();
                    if id == edge {
                        data.numerator = SymbolicTensor::infer(Atom::num(5)).unwrap();
                    }
                    data
                },
            )
            .unwrap();
        assert!(matches!(
            inconsistent.validate(),
            Err(DiagramError::NumeratorFragmentMismatch)
        ));
        let repaired = inconsistent.with_numerator_fragments([], []).unwrap();
        assert_eq!(repaired.numerator().expression(), &Atom::num(10));

        let external = original
            .edges()
            .find(|(_, _, data)| data.external.is_some())
            .unwrap()
            .0;
        assert!(matches!(
            original
                .clone()
                .with_numerator_fragments([], [(external, SymbolicTensor::infer(Atom::num(2)).unwrap())]),
            Err(DiagramError::ExternalEdgeNumerator { edge }) if edge == external.0
        ));
        updated.validate().unwrap();
        original.validate().unwrap();
    }

    #[test]
    fn numerator_prefactor_replacement_preserves_native_diagram() {
        let original = one_loop()
            .with_numerator(SymbolicTensor::infer(Atom::num(7)).unwrap())
            .unwrap()
            .with_projector(SymbolicTensor::infer(Atom::num(11)).unwrap())
            .with_overall_factor(Atom::num(13));
        original.validate().unwrap();
        let prefactor = SymbolicTensor::infer(
            Atom::parse("g*(a+b)", "prefactor_test", ParseSettings::default()).unwrap(),
        )
        .unwrap();
        let replacement = original
            .clone()
            .with_numerator_prefactor(SymbolicTensor::infer(Atom::num(3)).unwrap())
            .with_numerator_prefactor(prefactor.clone());
        replacement.validate().unwrap();
        assert!(replacement.numerator_prefactor().same_value(&prefactor));
        assert!(
            replacement
                .numerator_prefactor()
                .same_reduction_state(&prefactor)
        );
        assert_eq!(original.numerator_prefactor().expression(), &Atom::one());
        assert!(Arc::ptr_eq(&replacement.model_arc(), &original.model_arc()));
        assert_eq!(
            replacement.loop_momentum_basis(),
            original.loop_momentum_basis()
        );
        // Native serialization inventories fragments, aggregate, global weights,
        // stable IDs and physical cuts. Only the requested field may change.
        let mut expected = original.serde_view();
        let (expression, interface) = NumeratorInterface::export(&prefactor);
        expected.numerator_prefactor = expression.to_canonical_string();
        expected.numerator_prefactor_interface =
            interface.map(|interface| interface.canonical_ports());
        assert_eq!(
            replacement.to_json().unwrap(),
            serde_json::to_string_pretty(&expected).unwrap()
        );
        let restored =
            FeynmanDiagram::from_json(original.model_arc(), &replacement.to_json().unwrap())
                .unwrap();
        assert!(restored.numerator_prefactor().same_value(&prefactor));
    }

    #[test]
    fn numerator_prefactor_keeps_zero_and_native_precision() {
        let original = one_loop();
        let high = SymbolicTensor::infer(Atom::num(
            symbolica::domains::float::Float::parse(
                "0.1000000000000000000000000000000000000001",
                Some(192),
            )
            .unwrap(),
        ))
        .unwrap();
        let replacement = original.clone().with_numerator_prefactor(high.clone());
        assert!(replacement.numerator_prefactor().same_value(&high));
        let zero = SymbolicTensor::infer(Atom::zero()).unwrap();
        let replacement = replacement.with_numerator_prefactor(zero.clone());
        assert!(replacement.numerator_prefactor().same_value(&zero));
        assert!(replacement.numerator().same_value(original.numerator()));
        replacement.validate().unwrap();
    }

    #[test]
    fn numerator_prefactor_preserves_ranked_zero_and_logical_ports() {
        let matrix = NumeratorInterface::admit(
            symbolica::function!(
                spenso::tensor_symbol!("feynkit_graph::prefactor_matrix"),
                Minkowski {}.new_rep(4).to_symbolic([]),
                spenso::structure::representation::Euclidean {}
                    .new_rep(2)
                    .to_symbolic([])
            ),
            None,
        )
        .unwrap();
        let zero = matrix.with_checked_expression(Atom::zero()).unwrap();
        assert_eq!(zero.rank(), 2);
        let diagram = one_loop().with_numerator_prefactor(zero.clone());
        assert!(diagram.numerator_prefactor().same_value(&zero));
        assert!(diagram.numerator_prefactor().same_reduction_state(&zero));
        for restored in [
            FeynmanDiagram::from_json(diagram.model_arc(), &diagram.to_json().unwrap()).unwrap(),
            FeynmanDiagram::from_dot(diagram.model_arc(), &diagram.to_dot().unwrap()).unwrap(),
        ] {
            assert!(restored.numerator_prefactor().same_value(&zero));
            assert_eq!(
                restored.numerator_prefactor().structure().logical_slots(),
                zero.structure().logical_slots()
            );
            restored.validate().unwrap();
        }
    }

    #[test]
    fn replacing_a_numerator_preserves_identity_and_fragment_invariants() {
        let diagram = one_loop();
        let topology_id = diagram.id();
        let replaced = diagram
            .with_numerator(SymbolicTensor::infer(Atom::num(7)).unwrap())
            .unwrap();

        assert_eq!(replaced.id(), topology_id);
        assert_eq!(replaced.numerator().expression(), &Atom::num(7));
        assert_eq!(
            replaced
                .vertices()
                .filter(|(_, vertex)| vertex.numerator.expression() != &Atom::one())
                .count(),
            1
        );
        assert!(
            replaced
                .edges()
                .all(|(_, _, edge)| edge.numerator.expression() == &Atom::one())
        );
        replaced.validate().unwrap();
        let from_json =
            FeynmanDiagram::from_json(replaced.model_arc(), &replaced.to_json().unwrap()).unwrap();
        let from_dot =
            FeynmanDiagram::from_dot(replaced.model_arc(), &replaced.to_dot().unwrap()).unwrap();
        assert_eq!(from_json.numerator().expression(), &Atom::num(7));
        assert_eq!(from_dot.numerator().expression(), &Atom::num(7));
    }

    #[test]
    fn replacing_a_numerator_requires_a_non_external_anchor() {
        let diagram = FeynmanDiagram::builder(scalar_model(), "empty")
            .build()
            .unwrap();
        assert!(matches!(
            diagram.with_numerator(SymbolicTensor::infer(Atom::num(7)).unwrap()),
            Err(DiagramError::MissingNumeratorAnchor)
        ));
    }

    #[test]
    fn fragment_products_reconstruct_positional_interfaces_and_ranked_zero() {
        let original = one_loop();
        let vertex = original.vertices().next().unwrap().0;
        let edge = original
            .edges()
            .find(|(_, _, data)| data.external.is_none())
            .unwrap()
            .0;
        let matrix = NumeratorInterface::admit(
            function!(
                tensor_symbol!("feynkit_graph::fragment_positional_matrix"),
                Minkowski {}.new_rep(4).to_symbolic([]),
                Euclidean {}.new_rep(2).to_symbolic([])
            ),
            None,
        )
        .unwrap()
        .permuted(&[1, 0])
        .unwrap();
        let zero = matrix.with_checked_expression(Atom::Zero).unwrap();
        for fragment in [matrix, zero] {
            let diagram = original
                .clone()
                .with_numerator_fragments(
                    [(vertex, fragment)],
                    [(edge, SymbolicTensor::infer(Atom::num(3)).unwrap())],
                )
                .unwrap();
            let expected = diagram
                .graph
                .iter_edges()
                .map(|(_, _, edge)| &edge.data.numerator)
                .chain(
                    diagram
                        .graph
                        .iter_nodes()
                        .map(|(_, _, vertex)| &vertex.numerator),
                )
                .try_fold(
                    SymbolicTensor::infer(Atom::one()).unwrap(),
                    |product, factor| product.multiply(factor),
                )
                .unwrap();
            assert!(diagram.numerator().same_value(&expected));
            assert_eq!(diagram.numerator().rank(), 2);
            for reconstructed in [
                diagram.clone().with_numerator_fragments([], []).unwrap(),
                FeynmanDiagram::from_json(diagram.model_arc(), &diagram.to_json().unwrap())
                    .unwrap(),
                FeynmanDiagram::from_dot(diagram.model_arc(), &diagram.to_dot().unwrap()).unwrap(),
            ] {
                assert!(reconstructed.numerator().same_value(&expected));
                assert_eq!(
                    reconstructed.numerator().structure().logical_slots(),
                    expected.structure().logical_slots()
                );
                reconstructed.validate().unwrap();
            }
        }
    }

    #[test]
    fn validates_and_round_trips_typed_cuts() {
        let diagram = cut_scalar_line();
        diagram.validate().unwrap();

        let from_json =
            FeynmanDiagram::from_json(diagram.model_arc(), &diagram.to_json().unwrap()).unwrap();
        assert_eq!(from_json.cuts(), diagram.cuts());

        let from_dot =
            FeynmanDiagram::from_dot(diagram.model_arc(), &diagram.to_dot().unwrap()).unwrap();
        assert_eq!(from_dot.cuts(), diagram.cuts());

        let source = diagram
            .to_linnest(None, &Default::default(), None, "(:)")
            .unwrap();
        assert!(source.contains("mode: \"cross-section\""));
        assert_eq!(source.matches("is_cut: 0").count(), 1);

        let mut invalid_cut = diagram.cuts()[0].clone();
        invalid_cut.cut.clear();
        assert!(matches!(
            diagram.with_cuts(vec![invalid_cut]),
            Err(DiagramError::InvalidCut { cut: 0, message })
                if message.contains("crossing edges")
        ));
    }

    fn initial_crown_bridge(reverse_bridge: bool, same_side: bool) -> FeynmanDiagram {
        let model = scalar_model();
        let particle = model.particle_id("phi").unwrap();
        let mut builder =
            FeynmanDiagram::builder(model, "initial-crown-bridge").canonical_loop_momentum_basis();
        let vertices = (0..6)
            .map(|index| {
                builder.add_vertex(DiagramVertex {
                    name: format!("v{index}"),
                    interaction: None,
                    numerator: SymbolicTensor::infer(Atom::one()).unwrap(),
                })
            })
            .collect::<Vec<_>>();
        // Three sewn initial lines and a five-edge loop with one fixed bridge.
        // Vertex 4 is the outgoing attachment crown removed from threshold sides.
        let mut endpoints = [
            (4, 1),
            (4, 2),
            (5, 3),
            (2, 0),
            (0, 4),
            (0, 5),
            (1, 2),
            (1, 3),
            (3, 5),
        ];
        if reverse_bridge {
            endpoints[4] = (4, 0);
        }
        let mut cut = Vec::new();
        let mut left = Vec::new();
        let mut right = Vec::new();
        let on_left = |vertex| (1..=3).contains(&vertex) || vertex == 0 && !same_side;
        for (index, (source, target)) in endpoints.into_iter().enumerate() {
            let edge = if index < 3 {
                external_edge(
                    particle,
                    &format!("p{index}"),
                    index,
                    ExternalState::Incoming,
                )
            } else {
                DiagramEdge::new(particle, false)
            };
            let id = builder
                .add_edge(vertices[source], vertices[target], edge)
                .unwrap();
            let source_half = DiagramHalfEdge {
                edge: id,
                endpoint: DiagramEndpoint::Source,
            };
            let target_half = DiagramHalfEdge {
                edge: id,
                endpoint: DiagramEndpoint::Target,
            };
            for (vertex, half) in [(source, source_half), (target, target_half)] {
                if on_left(vertex) {
                    left.push(half);
                } else {
                    right.push(half);
                }
            }
            if index >= 3 && on_left(source) != on_left(target) {
                cut.push(if on_left(source) {
                    source_half
                } else {
                    target_half
                });
            }
        }
        let side = |half_edges| DiagramCutSide {
            half_edges,
            coupling_orders: BTreeMap::new(),
            loop_count: 0,
        };
        builder
            .cuts(vec![DiagramCut {
                cut: cut.clone(),
                left: side(left.clone()),
                right: side(right.clone()),
            }])
            .build()
            .unwrap()
            .with_topology_threshold_candidates(vec![DiagramThresholdCandidate {
                cut,
                left,
                right,
            }])
            .unwrap()
    }

    #[test]
    fn threshold_crossings_recover_fixed_bridges_to_initial_crowns() {
        for reverse_bridge in [false, true] {
            let diagram = initial_crown_bridge(reverse_bridge, false);
            let expected = diagram.topology_threshold_candidates()[0].clone();
            let bridge = DiagramHalfEdge {
                edge: EdgeId(4),
                endpoint: if reverse_bridge {
                    DiagramEndpoint::Target
                } else {
                    DiagramEndpoint::Source
                },
            };
            assert_eq!(expected.cut.len(), 3);
            assert!(expected.cut.contains(&bridge));
            assert!(
                diagram.loop_momentum_basis.edge_signatures[&EdgeId(4)]
                    .loops
                    .iter()
                    .all(|sign| sign.is_zero())
            );
            for basis in diagram.loop_momentum_bases_with_limit(16).unwrap() {
                let routed = diagram
                    .clone()
                    .with_loop_momentum_edges(&basis.loop_edges)
                    .unwrap();
                assert_eq!(
                    routed.topology_threshold_candidates(),
                    slice::from_ref(&expected)
                );
                let rebuilt = routed
                    .with_topology_threshold_partitions(vec![(
                        expected.left.clone(),
                        expected.right.clone(),
                    )])
                    .unwrap();
                assert_eq!(
                    rebuilt.topology_threshold_candidates(),
                    slice::from_ref(&expected)
                );
            }
            let mut mirrored_crossings = expected
                .cut
                .iter()
                .map(|half| DiagramHalfEdge {
                    edge: half.edge,
                    endpoint: match half.endpoint {
                        DiagramEndpoint::Source => DiagramEndpoint::Target,
                        DiagramEndpoint::Target => DiagramEndpoint::Source,
                    },
                })
                .collect::<Vec<_>>();
            mirrored_crossings.sort();
            let mirrored = diagram
                .clone()
                .with_topology_threshold_partitions(vec![(
                    expected.right.clone(),
                    expected.left.clone(),
                )])
                .unwrap();
            assert_eq!(
                mirrored.topology_threshold_candidates()[0].cut,
                mirrored_crossings
            );
            for missing in 0..expected.cut.len() {
                let mut wrong = expected.clone();
                wrong.cut.remove(missing);
                assert!(
                    matches!(diagram.clone().with_topology_threshold_candidates(vec![wrong]),
                    Err(DiagramError::InvalidThresholdCandidate { message, .. }) if message.contains("crossing edges"))
                );
            }
            let mut wrong = expected;
            let half = wrong
                .cut
                .iter_mut()
                .find(|half| half.edge == EdgeId(4))
                .unwrap();
            half.endpoint = if reverse_bridge {
                DiagramEndpoint::Source
            } else {
                DiagramEndpoint::Target
            };
            assert!(
                matches!(diagram.with_topology_threshold_candidates(vec![wrong]),
                Err(DiagramError::InvalidThresholdCandidate { message, .. }) if message.contains("crossing edges"))
            );

            let same_side = initial_crown_bridge(reverse_bridge, true);
            assert!(
                same_side.topology_threshold_candidates()[0]
                    .cut
                    .iter()
                    .all(|half| half.edge != EdgeId(4))
            );
            let candidate = same_side.topology_threshold_candidates()[0].clone();
            let mirrored = same_side
                .with_topology_threshold_partitions(vec![(candidate.right, candidate.left)])
                .unwrap();
            assert_eq!(mirrored.topology_threshold_candidates()[0].cut.len(), 2);
            assert!(
                mirrored.topology_threshold_candidates()[0]
                    .cut
                    .iter()
                    .all(|half| half.edge != EdgeId(4))
            );
        }
    }

    #[test]
    fn validates_and_round_trips_topology_threshold_candidates() {
        let diagram = cut_scalar_bubble();
        let expected = diagram.topology_threshold_candidates().to_vec();
        assert_eq!(expected.len(), 1);
        assert_eq!(expected[0].cut.len(), 2);

        let from_json =
            FeynmanDiagram::from_json(diagram.model_arc(), &diagram.to_json().unwrap()).unwrap();
        assert_eq!(from_json.topology_threshold_candidates(), expected);

        let from_dot =
            FeynmanDiagram::from_dot(diagram.model_arc(), &diagram.to_dot().unwrap()).unwrap();
        assert_eq!(from_dot.topology_threshold_candidates(), expected);

        let rebuilt = diagram
            .clone()
            .with_topology_threshold_partitions(vec![(
                expected[0].left.clone(),
                expected[0].right.clone(),
            )])
            .unwrap();
        assert_eq!(rebuilt.topology_threshold_candidates(), expected);

        let without_candidates = diagram
            .clone()
            .with_topology_threshold_candidates(Vec::new())
            .unwrap();
        assert_ne!(diagram.id(), without_candidates.id());
        assert_ne!(
            diagram.canonical_key().unwrap(),
            without_candidates.canonical_key().unwrap()
        );
    }

    #[test]
    fn rejects_invalid_topology_threshold_candidates() {
        let diagram = cut_scalar_bubble();
        let source = diagram.topology_threshold_candidates()[0].clone();

        let mut incomplete = source.clone();
        incomplete.right.pop();
        assert!(matches!(
            diagram
                .clone()
                .with_topology_threshold_candidates(vec![incomplete]),
            Err(DiagramError::InvalidThresholdCandidate {
                candidate: 0,
                message
            }) if message.contains("disjoint and complementary")
        ));

        let mut wrong_crossing = source.clone();
        wrong_crossing.cut.pop();
        assert!(matches!(
            diagram
                .clone()
                .with_topology_threshold_candidates(vec![wrong_crossing]),
            Err(DiagramError::InvalidThresholdCandidate {
                candidate: 0,
                message
            }) if message.contains("at least two non-initial-state edges")
        ));

        let mut split = source;
        let moved = split.left.pop().unwrap();
        split.right.push(moved);
        assert!(matches!(
            diagram
                .clone()
                .with_topology_threshold_candidates(vec![split]),
            Err(DiagramError::InvalidThresholdCandidate {
                candidate: 0,
                message
            }) if message.contains("is split")
        ));

        let candidate = diagram.topology_threshold_candidates()[0].clone();
        assert!(matches!(
            one_loop().with_topology_threshold_candidates(vec![candidate]),
            Err(DiagramError::InvalidThresholdCandidate {
                candidate: 0,
                message
            }) if message.contains("paired incoming/outgoing")
        ));

        let line = cut_scalar_line();
        let source = |edge| DiagramHalfEdge {
            edge: EdgeId(edge),
            endpoint: DiagramEndpoint::Source,
        };
        let target = |edge| DiagramHalfEdge {
            edge: EdgeId(edge),
            endpoint: DiagramEndpoint::Target,
        };
        assert!(matches!(
            line.with_topology_threshold_candidates(vec![DiagramThresholdCandidate {
                cut: vec![target(1)],
                left: vec![target(0), target(1)],
                right: vec![source(0), source(1)],
            }]),
            Err(DiagramError::InvalidThresholdCandidate {
                candidate: 0,
                message
            }) if message.contains("non-initial-state")
        ));
    }

    #[test]
    fn cut_partitions_recompute_crossings_and_side_summaries() {
        let diagram = cut_scalar_line();
        let source = diagram.cuts()[0].clone();
        let rebuilt = diagram
            .clone()
            .with_cut_partitions(vec![(
                source.left.half_edges.clone(),
                source.right.half_edges.clone(),
            )])
            .unwrap();
        assert_eq!(rebuilt.cuts(), diagram.cuts());
        rebuilt.validate().unwrap();

        let mirrored = diagram
            .with_cut_partitions(vec![(
                source.right.half_edges.clone(),
                source.left.half_edges.clone(),
            )])
            .unwrap();
        assert_eq!(mirrored.cuts()[0].cut.len(), source.cut.len());
        assert_ne!(mirrored.cuts()[0].cut, source.cut);
        assert!(mirrored.cuts()[0].left.coupling_orders.is_empty());
        assert_eq!(mirrored.cuts()[0].left.loop_count, 0);
        mirrored.validate().unwrap();
    }

    #[test]
    fn cut_partitions_reject_incomplete_and_split_vertices() {
        let diagram = cut_scalar_line();
        let source = diagram.cuts()[0].clone();
        let mut incomplete_right = source.right.half_edges.clone();
        incomplete_right.pop();
        assert!(matches!(
            diagram.clone().with_cut_partitions(vec![(
                source.left.half_edges.clone(),
                incomplete_right,
            )]),
            Err(DiagramError::InvalidCut { cut: 0, message })
                if message.contains("disjoint and complementary")
        ));

        let mut split_left = source.left.half_edges.clone();
        let moved = split_left.remove(1);
        let mut split_right = source.right.half_edges.clone();
        split_right.push(moved);
        assert!(matches!(
            diagram.with_cut_partitions(vec![(split_left, split_right)]),
            Err(DiagramError::InvalidCut { cut: 0, message })
                if message.contains("is split")
        ));
    }

    #[test]
    fn json_import_rejects_invalid_external_structure() {
        let diagram = one_loop();
        let mut missing_edge = diagram.serde_view();
        missing_edge.edges.remove(0);
        assert!(matches!(
            FeynmanDiagram::from_json(
                diagram.model_arc(),
                &serde_json::to_string(&missing_edge).unwrap()
            ),
            Err(DiagramError::UnknownEdge { .. } | DiagramError::Invariant { .. })
        ));

        let mut external_edge = diagram.serde_view();
        external_edge.edges[0].0.target = None;
        assert!(matches!(
            FeynmanDiagram::from_json(
                diagram.model_arc(),
                &serde_json::to_string(&external_edge).unwrap()
            ),
            Err(error) if error.to_string().contains("attached half-edge")
        ));
    }

    #[test]
    fn native_external_metadata_matches_dangling_and_sewn_roles() {
        let amplitude = one_loop()
            .map_data(
                |_, vertex| vertex.clone(),
                |_, _, edge| {
                    let mut edge = edge.clone();
                    edge.external = None;
                    edge
                },
            )
            .unwrap();
        assert!(matches!(
            amplitude.validate(),
            Err(DiagramError::Invariant {
                operation: "validating dangling external metadata",
                ..
            })
        ));

        let sewn = cut_scalar_line()
            .map_data(
                |_, vertex| vertex.clone(),
                |_, _, edge| {
                    let mut edge = edge.clone();
                    if let Some(external) = &mut edge.external {
                        external.state = ExternalState::Outgoing;
                    }
                    edge
                },
            )
            .unwrap();
        assert!(matches!(
            sewn.validate(),
            Err(DiagramError::Invariant {
                operation: "validating sewn external flow",
                ..
            })
        ));
    }

    #[test]
    fn json_import_rejects_a_different_model_fingerprint() {
        let diagram = one_loop();
        let wrong_model = Arc::new(Model::empty("different-model"));

        assert!(matches!(
            FeynmanDiagram::from_json(wrong_model, &diagram.to_json().unwrap()),
            Err(DiagramError::ModelFingerprintMismatch { .. })
        ));
    }

    fn with_mass(diagram: &FeynmanDiagram, mass: f64) -> Arc<Model> {
        let mut model = diagram.model().clone();
        model
            .apply_parameter_card(&ParameterCard::from_iter([(
                "M".to_owned(),
                ComplexValue::new(mass, 0.0),
            )]))
            .unwrap();
        Arc::new(model)
    }

    #[test]
    fn canonical_dot_import_accepts_the_same_model_after_parameter_value_updates() {
        let diagram = one_loop();
        let model = with_mass(&diagram, 2.0);

        let dot = diagram.to_dot().unwrap();
        let imported = FeynmanDiagram::from_dot(Arc::clone(&model), &dot)
            .expect("parameter values must not invalidate canonical DOT");
        assert_eq!(imported.to_dot().unwrap(), dot);
        // Diagram identity still follows the full model, values included.
        assert_ne!(imported.id(), diagram.id());
        assert!(matches!(
            FeynmanDiagram::from_dot(Arc::new(Model::empty("different-model")), &dot),
            Err(DiagramError::DotModelFingerprintMismatch { .. })
        ));
        // Native JSON keeps the exact, value-sensitive model identity.
        assert!(matches!(
            FeynmanDiagram::from_json(model, &diagram.to_json().unwrap()),
            Err(DiagramError::ModelFingerprintMismatch { .. })
        ));
    }

    #[test]
    fn canonical_dot_with_a_legacy_full_fingerprint_binds_only_the_unchanged_model() {
        let diagram = one_loop();
        let model = Arc::new(diagram.model().clone());
        let dot = diagram.to_dot().unwrap();
        let legacy = dot.replace(
            &format!("model_fingerprint=\"{}\"", model.structure_fingerprint()),
            &format!("model_fingerprint=\"{}\"", model.fingerprint()),
        );
        assert_ne!(legacy, dot);

        let imported = FeynmanDiagram::from_dot(Arc::clone(&model), &legacy).unwrap();
        assert_eq!(imported.to_dot().unwrap(), dot);
        assert_eq!(imported.id(), diagram.id());

        let error = FeynmanDiagram::from_dot(with_mass(&diagram, 2.0), &legacy).unwrap_err();
        assert!(matches!(
            error,
            DiagramError::DotModelFingerprintMismatch { .. }
        ));
        assert!(error.to_string().contains("only an unchanged model"));
        for header in [&dot, &legacy] {
            assert!(matches!(
                FeynmanDiagram::from_dot(Arc::new(Model::empty("different-model")), header),
                Err(DiagramError::DotModelFingerprintMismatch { .. })
            ));
        }
    }

    #[test]
    fn dot_import_rejects_external_index_overflow() {
        let diagram = one_loop();
        let metadata = diagram.edges().next().unwrap().2.external.clone();
        let mut overflow = metadata.clone();
        overflow.as_mut().unwrap().index = usize::MAX;
        let dot = diagram.to_dot().unwrap().replacen(
            &FeynmanDiagram::dot_string(&serde_json::to_string(&metadata).unwrap()).unwrap(),
            &FeynmanDiagram::dot_string(&serde_json::to_string(&overflow).unwrap()).unwrap(),
            1,
        );
        assert!(matches!(
            FeynmanDiagram::from_dot(diagram.model_arc(), &dot),
            Err(DiagramError::DotExternalIndexOverflow(index)) if index == usize::MAX
        ));
    }

    #[test]
    fn dot_import_requires_canonical_particle_attribute() {
        let diagram = one_loop();
        let dot = diagram
            .to_dot()
            .unwrap()
            .replacen("particle=\"phi\", ", "", 1);
        assert!(matches!(
            FeynmanDiagram::from_dot(diagram.model_arc(), &dot),
            Err(DiagramError::MissingDotAttribute {
                target,
                attribute: "particle"
            }) if target == "edge 0"
        ));
    }

    #[test]
    fn validates_particle_identity_and_interaction_signature() {
        let diagram = one_loop();
        diagram.validate().unwrap();

        let unknown_particle = diagram
            .map_data(
                |_, vertex| vertex.clone(),
                |id, _, edge| {
                    let mut edge = edge.clone();
                    if id == EdgeId(0) {
                        edge.particle = ParticleId::from_index(usize::MAX);
                    }
                    edge
                },
            )
            .unwrap();
        assert!(matches!(
            unknown_particle.validate(),
            Err(DiagramError::Model(ModelError::NotFound {
                kind: feynkit_model::EntityKind::Particle,
                ..
            }))
        ));

        let wrong_flow = diagram
            .map_data(
                |_, vertex| vertex.clone(),
                |id, _, edge| {
                    let mut edge = edge.clone();
                    if id == EdgeId(0) {
                        edge.directed = true;
                    }
                    edge
                },
            )
            .unwrap();
        assert!(matches!(
            wrong_flow.validate(),
            Err(DiagramError::InteractionSignatureMismatch { .. })
        ));
    }

    #[test]
    fn enumerates_parallel_edge_bases() {
        let diagram = one_loop();
        let bases = diagram.loop_momentum_bases().unwrap();
        assert_eq!(bases.len(), 2);
        assert!(bases.iter().all(|basis| basis.loop_edges.len() == 1));
        assert!(
            bases
                .iter()
                .all(|basis| basis.dependent_externals.len() == 1)
        );
        assert!(bases.iter().all(|basis| {
            basis
                .edge_signatures
                .values()
                .all(|signature| signature.loops.len() == 1 && signature.external.len() == 2)
        }));
    }

    #[test]
    fn requested_forests_match_enumerated_bases() {
        let model = scalar_model();
        let particle = model.particle_id("phi").unwrap();
        let mut builder = FeynmanDiagram::builder(model, "disconnected_cycles");
        let vertices = (0..5)
            .map(|i| {
                builder.add_vertex(DiagramVertex {
                    name: format!("v{i}"),
                    interaction: None,
                    numerator: SymbolicTensor::infer(Atom::one()).unwrap(),
                })
            })
            .collect::<Vec<_>>();
        // Parallel edges, a separate component with a self-loop, and an
        // isolated vertex exercise both acyclicity and component coverage.
        for (source, target) in [(0, 1), (0, 1), (2, 3), (2, 2)] {
            builder
                .add_edge(
                    vertices[source],
                    vertices[target],
                    DiagramEdge::new(particle, false),
                )
                .unwrap();
        }
        for diagram in [one_loop(), builder.build().unwrap()] {
            let expected = diagram
                .loop_momentum_bases()
                .unwrap()
                .into_iter()
                .map(|basis| (basis.tree_edges.clone(), basis))
                .collect::<BTreeMap<_, _>>();
            assert_eq!(expected.len(), 2);
            let edges = diagram.edges().count();
            for mask in 0..(1 << edges) {
                let requested = (0..edges)
                    .filter(|edge| mask & (1 << edge) != 0)
                    .map(EdgeId)
                    .collect::<Vec<_>>();
                match diagram.basis_from_tree(&requested) {
                    Ok(basis) => assert_eq!(Some(&basis), expected.get(&requested)),
                    Err(_) => assert!(!expected.contains_key(&requested)),
                }
            }
            assert!(diagram.basis_from_tree(&[EdgeId(edges)]).is_err());
            let edge = expected.keys().next().unwrap()[0];
            assert!(diagram.basis_from_tree(&[edge, edge]).is_err());
        }
    }

    fn scalar_tree() -> FeynmanDiagram {
        let model = scalar_model();
        let rule = model.vertex_rule_id("V_1").unwrap();
        let particle = model.particle_id("phi").unwrap();
        let mut builder = FeynmanDiagram::builder(Arc::clone(&model), "tree");
        let left = builder.add_vertex(DiagramVertex::interaction("v0", rule));
        let right = builder.add_vertex(DiagramVertex::interaction("v1", rule));
        for (name, index) in [("p1", 0), ("p2", 1)] {
            builder
                .add_edge(
                    None,
                    left,
                    external_edge(particle, name, index, ExternalState::Incoming),
                )
                .unwrap();
        }
        builder
            .add_edge(left, right, DiagramEdge::new(particle, false))
            .unwrap();
        for (name, index) in [("p3", 2), ("p4", 3)] {
            builder
                .add_edge(
                    right,
                    None,
                    external_edge(particle, name, index, ExternalState::Outgoing),
                )
                .unwrap();
        }
        builder.build().unwrap()
    }

    #[test]
    fn compatible_routing_of_a_tree_routes_external_momenta() {
        let tree = scalar_tree();
        let full = tree.graph.full_filter();
        let expected = tree.momentum_basis_of(&full).unwrap();
        assert_eq!(expected.dependent_externals.len(), 1);
        let compatible = tree
            .compatible_momentum_basis_of(&full, tree.loop_momentum_basis())
            .unwrap();
        assert_eq!(compatible, expected);
        let (_, propagator, _) = tree
            .graph
            .iter_edges()
            .find(|(_, _, edge)| edge.data.external.is_none())
            .unwrap();
        let propagator = symbols::momentum().call(propagator.0);
        assert_ne!(compatible.route_expression(&propagator), Atom::Zero);
    }

    #[test]
    fn compatible_routing_of_a_sewn_diagram_reuses_its_own_basis() {
        for diagram in [cut_scalar_bubble(), sewn_box()] {
            let full = diagram.graph.full_filter();
            let own = diagram.loop_momentum_basis();
            let compatible = diagram.compatible_momentum_basis_of(&full, own).unwrap();
            assert_eq!(compatible.loop_edges, own.loop_edges);
            assert_eq!(&compatible, own);
        }
    }

    /// Propagators of [`sewn_box`] with whether each endpoint lies on the
    /// `a`/`b` side.
    fn sewn_box_propagators(diagram: &FeynmanDiagram) -> Vec<(HedgePair, bool, bool)> {
        let left = |hedge| {
            matches!(
                diagram.graph[diagram.graph.node_id(hedge)].name.as_str(),
                "a" | "b"
            )
        };
        diagram
            .graph
            .iter_edges()
            .filter_map(|(pair, _, edge)| match pair {
                HedgePair::Paired { source, sink } if edge.data.external.is_none() => {
                    Some((pair, left(source), left(sink)))
                }
                _ => None,
            })
            .collect()
    }

    #[test]
    fn contracted_routing_keeps_sewn_carriers_external() {
        for diagram in [cut_scalar_bubble(), sewn_box()] {
            let full = diagram.graph.full_filter();
            let expected = diagram.momentum_basis_of(&full).unwrap();
            let empty =
                InternalSubGraph::try_new(diagram.graph.empty_subgraph(), &diagram.graph).unwrap();
            let contracted = diagram.contracted_momentum_basis_of(&full, &empty).unwrap();
            assert_eq!(contracted.loop_edges, expected.loop_edges);
            assert_eq!(contracted.external_edges, expected.external_edges);
            assert_eq!(contracted, expected);
        }
        // Shrinking the a-b propagator leaves one loop among the remaining
        // propagators; the sewn carriers stay external.
        let diagram = sewn_box();
        let full = diagram.graph.full_filter();
        let mut shrunken: SuBitGraph = diagram.graph.empty_subgraph();
        for (pair, source, sink) in sewn_box_propagators(&diagram) {
            if source && sink {
                shrunken.add(pair);
            }
        }
        let shrunken = InternalSubGraph::try_new(shrunken, &diagram.graph).unwrap();
        let contracted = diagram
            .contracted_momentum_basis_of(&full, &shrunken)
            .unwrap();
        assert_eq!(contracted.loop_edges.len(), 1);
        assert_eq!(
            contracted.external_edges,
            diagram.momentum_basis_of(&full).unwrap().external_edges
        );
    }

    #[test]
    fn routing_of_a_region_joined_only_by_sewn_carriers_is_an_error() {
        let diagram = sewn_box();
        // Dropping the propagators that cross between the two sides leaves
        // them joined only through the sewn initial states.
        let mut selected = diagram.momentum_subgraph();
        for (pair, source, sink) in sewn_box_propagators(&diagram) {
            if source != sink {
                selected.sub(pair);
            }
        }
        assert!(matches!(
            diagram.momentum_basis_of(&selected),
            Err(DiagramError::InvalidLoopMomentumBasis(_))
        ));
    }

    #[test]
    fn routing_validation_survives_numerator_edits_and_checks_metadata_edits() {
        use feynkit_kinematics::SignOrZero;

        let diagram = one_loop();
        diagram.validate().unwrap();
        let updated = diagram
            .with_numerator_fragments(
                [(VertexId(0), SymbolicTensor::infer(Atom::num(7)).unwrap())],
                [],
            )
            .unwrap();
        updated.loop_momentum_basis().validate(&updated).unwrap();
        let tree_edge = updated.loop_momentum_basis().tree_edges[0];
        let changed = updated
            .map_data(
                |_, vertex| vertex.clone(),
                |edge, _, data| {
                    let mut data = data.clone();
                    data.is_dummy |= edge == tree_edge;
                    data
                },
            )
            .unwrap();
        let error = changed.validate().unwrap_err();
        assert!(
            matches!(error, DiagramError::InvalidLoopMomentumBasis(_)),
            "{error}"
        );

        let mut basis = updated.loop_momentum_basis().clone();
        let loop_edge = basis.loop_edges[0];
        basis.edge_signatures.get_mut(&loop_edge).unwrap().loops =
            Signature::new([SignOrZero::Zero]);
        assert!(basis.validate(&updated).is_err());
        let json = updated.to_json().unwrap();
        let mut serialized: serde_json::Value = serde_json::from_str(&json).unwrap();
        serialized["loop_momentum_basis"] = serde_json::to_value(basis).unwrap();
        assert!(
            FeynmanDiagram::from_json(updated.model().clone(), &serialized.to_string()).is_err()
        );
    }

    #[test]
    fn basis_limit_counts_spanning_forests_instead_of_candidates() {
        let model = scalar_model();
        let rule = model.vertex_rule_id("V_1").unwrap();
        let particle = model.particle_id("phi").unwrap();
        let mut builder = FeynmanDiagram::builder(model, "triangle_with_tail");
        let vertices: Vec<_> = (0..4)
            .map(|index| builder.add_vertex(DiagramVertex::interaction(format!("v{index}"), rule)))
            .collect();
        let scalar = || DiagramEdge::new(particle, false);
        // The lexicographically first three-edge candidate is the triangle and
        // leaves vertex 3 disconnected. A limit of one must still find the
        // next candidate, which is a valid spanning tree.
        builder
            .add_edge(vertices[0], vertices[1], scalar())
            .unwrap();
        builder
            .add_edge(vertices[1], vertices[2], scalar())
            .unwrap();
        builder
            .add_edge(vertices[2], vertices[0], scalar())
            .unwrap();
        builder
            .add_edge(vertices[2], vertices[3], scalar())
            .unwrap();
        let diagram = builder.build().unwrap();

        let bases = diagram.loop_momentum_bases_with_limit(1).unwrap();
        assert_eq!(bases.len(), 1);
        assert_eq!(bases[0].tree_edges.len(), 3);
        assert_eq!(bases[0].loop_edges.len(), 1);

        let direct = diagram
            .with_loop_momentum_tree_edges(&[EdgeId(0), EdgeId(1), EdgeId(3)])
            .unwrap();
        assert_eq!(
            direct.loop_momentum_basis().tree_edges,
            vec![EdgeId(0), EdgeId(1), EdgeId(3)]
        );
        assert_eq!(direct.loop_momentum_basis().loop_edges, vec![EdgeId(2)]);
    }

    #[test]
    fn maps_symbolic_data_without_changing_topology() {
        let diagram = one_loop();
        let mapped = diagram
            .map_data(
                |id, vertex| {
                    let mut vertex = vertex.clone();
                    vertex.name = format!("mapped_{}_{id:?}", vertex.name);
                    vertex
                },
                |id, _, edge| {
                    let mut edge = edge.clone();
                    edge.numerator = NumeratorInterface::admit(
                        Atom::parse(
                            format!("N({})", id.0),
                            "feynkit_graph_test",
                            ParseSettings::default(),
                        )
                        .unwrap(),
                        None,
                    )
                    .unwrap();
                    edge
                },
            )
            .unwrap();

        assert_eq!(mapped.loop_count(), diagram.loop_count());
        assert_eq!(mapped.vertices().count(), diagram.vertices().count());
        assert_eq!(mapped.edges().count(), diagram.edges().count());
        assert!(
            mapped
                .vertices()
                .all(|(_, vertex)| vertex.name.starts_with("mapped_"))
        );
        assert!(
            mapped
                .edges()
                .all(|(_, _, edge)| !edge.numerator.expression().is_one())
        );
    }

    #[test]
    fn canonical_key_is_insertion_order_invariant_and_color_sensitive() {
        let diagram = one_loop();
        let key = diagram.canonical_key().unwrap();
        assert_eq!(key, one_loop_reordered().canonical_key().unwrap());

        let changed_state = diagram
            .map_data(
                |_, vertex| vertex.clone(),
                |_, _, edge| {
                    let mut edge = edge.clone();
                    if let Some(external) = &mut edge.external
                        && external.index == 0
                    {
                        external.connection = 2;
                    }
                    edge
                },
            )
            .unwrap();
        assert_ne!(key, changed_state.canonical_key().unwrap());

        let changed_interaction = diagram
            .map_data(
                |id, vertex| {
                    let mut vertex = vertex.clone();
                    if id == VertexId(0) {
                        vertex.interaction = None;
                    }
                    vertex
                },
                |_, _, edge| edge.clone(),
            )
            .unwrap();
        assert_ne!(key, changed_interaction.canonical_key().unwrap());
    }

    #[test]
    fn reverses_particle_flow_with_antiparticle_semantics() {
        let diagram = directed_fermion_line();
        diagram.validate().unwrap();
        let original_json = diagram.to_json().unwrap();
        let original_key = diagram.canonical_key().unwrap();

        let reversed = diagram.reverse_edge(EdgeId(0)).unwrap();
        let (_, endpoints, edge) = reversed.edges().next().unwrap();
        assert_eq!(endpoints.source, Some(VertexId(1)));
        assert_eq!(endpoints.target, Some(VertexId(0)));
        assert_eq!(edge.particle, reversed.model().particle_id("f~").unwrap());
        assert_eq!(reversed.canonical_key().unwrap(), original_key);

        let restored = reversed.reverse_edge(EdgeId(0)).unwrap();
        assert_eq!(restored.to_json().unwrap(), original_json);
        assert!(matches!(
            diagram.reverse_edge(EdgeId(1)),
            Err(DiagramError::UnknownEdge { edge: 1, edges: 1 })
        ));
    }

    #[test]
    fn relabels_external_legs_atomically_and_round_trips() {
        let diagram = one_loop();
        let swap = BTreeMap::from([(0, 1), (1, 0)]);
        let relabeled = diagram.relabel_external_legs(&swap).unwrap();
        let indices = relabeled
            .edges()
            .filter_map(|(_, _, edge)| edge.external.as_ref().map(|leg| leg.index))
            .collect::<Vec<_>>();
        assert_eq!(indices, vec![1, 0]);
        assert_eq!(
            relabeled
                .relabel_external_legs(&swap)
                .unwrap()
                .to_json()
                .unwrap(),
            diagram.to_json().unwrap()
        );

        assert!(matches!(
            diagram.relabel_external_legs(&BTreeMap::from([(2, 3)])),
            Err(DiagramError::UnknownExternalIndex(2))
        ));
        assert!(matches!(
            diagram.relabel_external_legs(&BTreeMap::from([(0, 1)])),
            Err(DiagramError::DuplicateExternalIndex(1))
        ));
    }

    #[test]
    fn rejects_duplicate_external_indices() {
        let model = scalar_model();
        let particle = model.particle_id("phi").unwrap();
        let mut builder = FeynmanDiagram::builder(model, "invalid");
        let vertex = builder.add_vertex(DiagramVertex {
            name: "v".into(),
            interaction: None,
            numerator: SymbolicTensor::infer(Atom::one()).unwrap(),
        });
        builder
            .add_edge(
                None,
                vertex,
                external_edge(particle, "p1", 0, ExternalState::Incoming),
            )
            .unwrap();
        builder
            .add_edge(
                vertex,
                None,
                external_edge(particle, "p2", 0, ExternalState::Outgoing),
            )
            .unwrap();
        assert!(matches!(
            builder.build().and_then(|diagram| diagram.validate()),
            Err(DiagramError::DuplicateExternalIndex(0))
        ));
    }
}
