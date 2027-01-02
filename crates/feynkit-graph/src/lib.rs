//! Lightweight, application-independent Feynman diagrams.
//!
//! This crate owns the structural and symbolic diagram layer, including the
//! physical cut partitions selected during canonical cross-section generation.
//! Runtime cut evaluators, subtraction data, parametrizations, and caches belong
//! to applications consuming these diagrams.
//!
//! JSON and annotated DOT carry `numerator_source = derived | explicit`, and both
//! require it together with the aggregate numerator. Unknown modes are rejected. A Derived
//! aggregate is reconstructed from checked local edges followed by vertices;
//! its expression/interface is an independently checked value summary. Export
//! certifies whole-product alias injectivity and exact collision history.
//! Explicit aggregates and every local/global factor still require independent
//! source reconstruction. No numerator expansion or trusted archive is used.
//!
//! Artifacts without `numerator_source` are rejected. Derived artifacts require updated
//! readers: old readers ignore unknown fields/attributes and can silently lose
//! derived history, so reading new Derived artifacts with them is unsupported.

#![forbid(unsafe_code)]

use linnet::half_edge::subgraph::ModifySubSet;
mod canonical_form;
mod color;
mod compact_dot;
mod compact_dot_writer;
mod display;
mod dot;
pub mod expressions;
mod finalization;
pub use finalization::DiagramFinalizationMap;
mod half_edge_labels;
mod integrals;
#[cfg(test)]
mod lazy_tests;
mod numerator_interface;
mod partition_check;
mod power_counting;
pub mod routing;
#[cfg(feature = "svg")]
mod scene;
mod subgraph;
pub mod symbols;
pub mod thresholds;
mod uv;

pub use color::ColorRepresentation;
pub use dot::{
    DotAttributes, DotDiagram, DotDialect, DotEntity, DotKey, DotKeyInference, DotKeys,
    DotNumerator, DotSetWriter, DotSpelling, ExplicitFactors,
};
pub use integrals::{
    IntegralFamily, IntegralFamilyError, IntegralMapping, PropagatorMapping, QuadraticMomentum,
};
use numerator_interface::SourceNotation;
pub use numerator_interface::{NumeratorInterface, NumeratorSourceLabels, SourceNotationCache};
pub use power_counting::DOD;
#[cfg(feature = "svg")]
pub use scene::{SceneOptions, paint_theme, themed_svg, with_svg_style};

// Symbolica does not permit adding tags after a bare symbol with the same name
// has been registered. Claim graph index, wavefunction and Lorentz heads during global state
// initialization so parsing and generation always agree on their tensor types.
// Use Spenso's canonical tag names and shared printer so FeynKit interoperates
// with the Spenso instance embedded by the host.
symbolica::initialize!(|| spenso::symbolica_init::in_symbolica_initializer(|| {
    let _ = Minkowski {}.to_symbolic([Atom::Zero]);
    symbols::edge_index();
    symbols::vertex_index();
    symbols::hedge_index();
    symbols::dimension();
    symbols::hat_dimension();
    symbols::spatial_momentum();
    symbols::denominator();
    symbols::u();
    symbols::ubar();
    symbols::v();
    symbols::vbar();
    symbols::epsilon();
    symbols::epsilonbar();
}));

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::io::Write as IoWrite;
use std::ptr;
use std::str::FromStr;
use std::sync::LazyLock;
use std::sync::{Arc, OnceLock};

pub use feynkit_kinematics::MomentumSignature;
use feynkit_kinematics::Signature;
use feynkit_model::{Model, ModelError, ModelFingerprint, Particle, ParticleId, VertexRuleId};
use idenso::cook::CookingError;
use idenso::display::DisplaySettingsError;
use idenso::tensor::SymbolicTensor;
use idenso::tensor::composition::TensorCompositionError;
use idenso::tensor::inference::{InterfaceInference, TensorInferenceError};
use linnet::half_edge::builder::HedgeGraphBuilder;
use linnet::half_edge::involution::{EdgeData, EdgeIndex, Flow, HedgePair, Orientation};
use linnet::half_edge::subgraph::{Inclusion, SuBitGraph, SubSetLike, SubSetOps};
use linnet::half_edge::tree::SimpleTraversalTree;
use linnet::half_edge::{HedgeGraph, NodeIndex};
use linnet::parser::set::DotGraphSet;
use linnet::parser::{DotEdgeData, DotGraph, DotHedgeData, DotVertexData, GlobalData};
use once_cell::sync::OnceCell;
use serde::{Deserialize, Serialize};
use spenso::network::tags::mathml::ExportError;
use spenso::shadowing::TensorCollectFilter;
use spenso::structure::abstract_index::AbstractIndexError;
use spenso::structure::dimension::DIMENSION_SYMBOLS;
use spenso::structure::partial::{PartialStructure, PartialStructureExt};
use spenso::structure::representation::{Minkowski, RepName};
use spenso::structure::slot::SlotError;
use symbolica::atom::{Atom, AtomCore, ZeroTestSettings};
use symbolica::id::ConditionResult;
use symbolica::symbol;
use thiserror::Error;

/// The scalar one, built once for unset numerator fragments and products.
pub(crate) static ONE: LazyLock<Arc<SymbolicTensor<PartialStructure>>> =
    LazyLock::new(|| Arc::new(SymbolicTensor::infer(Atom::one()).expect("literal one is scalar")));

/// Whether a numerator fragment is the scalar one, as unset fragments are.
pub(crate) fn is_unit(fragment: &SymbolicTensor<PartialStructure>) -> bool {
    fragment.is_scalar() && fragment.expression().is_one()
}

/// Whether two admitted fragments carry the same live explicit indices, the index
/// frame that [`NumeratorInterface::check_source_history`] compares.
pub(crate) fn same_explicit_indices(
    left: &SymbolicTensor<PartialStructure>,
    right: &SymbolicTensor<PartialStructure>,
) -> Result<bool, DiagramError> {
    Ok(left.explicit_indices()?.eq(right.explicit_indices()?))
}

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
///
/// The id hashes the diagram's structural canonical form: the canonical form of its colored
/// topology with particle orientations as stored (the [`CanonicalDiagramKey`] layout, without
/// the normalization of [`FeynmanDiagram::canonical_key`]). It is the first 128 bits of the
/// BLAKE3 hash of a prefix-free encoding of the form's words and key tables, in which particles
/// and vertex rules appear as their model index and name. Distinct forms are encoded by distinct
/// bytes, so structurally distinct diagrams get distinct ids barring a BLAKE3 collision.
///
/// Ids depend on nothing but the form and those model names: not on the model's parameters, on
/// numerators or names, on the order in which Symbolica registered its symbols, or on the number
/// of generation threads. Canonical forms, and therefore ids, are comparable only between
/// diagrams canonized by the same version of Linnet.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(transparent)]
pub struct DiagramId(pub u128);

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
    pub fn as_str(self) -> &'static str {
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
    /// Immutable local fragment. Clones share its storage; replace the whole
    /// handle to edit it. See [`FeynmanDiagram::with_numerator_fragments`].
    pub numerator: Arc<SymbolicTensor<PartialStructure>>,
}

impl DiagramVertex {
    pub fn interaction(name: impl Into<String>, rule: VertexRuleId) -> Self {
        Self {
            name: name.into(),
            interaction: Some(rule),
            numerator: Arc::clone(&ONE),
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
        Ok(self
            .numerator
            .claim_private_indices(symbols::vertex_numerator_scope(node))?)
    }
}

/// Structural and symbolic information associated with an edge.
#[derive(Debug, Clone)]
pub struct DiagramEdge {
    pub external: Option<ExternalLeg>,
    pub is_dummy: bool,
    pub particle: ParticleId,
    /// Optional symbolic mass overriding the model particle's default mass in both
    /// propagator denominators and model-generated propagator numerators.
    pub mass: Option<Atom>,
    pub directed: bool,
    /// Immutable local fragment. Clones share its storage; replace the whole
    /// handle to edit it. See [`FeynmanDiagram::with_numerator_fragments`].
    pub numerator: Arc<SymbolicTensor<PartialStructure>>,
    source_slot: VertexSlot,
    target_slot: VertexSlot,
}

impl DiagramEdge {
    pub fn new(particle: ParticleId, directed: bool) -> Self {
        Self {
            external: None,
            is_dummy: false,
            particle,
            mass: None,
            directed,
            numerator: Arc::clone(&ONE),
            source_slot: VertexSlot(0),
            target_slot: VertexSlot(0),
        }
    }

    /// The mass override with the model's `ZERO` parameter written as `0`, as
    /// [`Particle::symbolic_mass`] writes a massless particle's mass, so that both
    /// spellings of a zero override behave alike.
    ///
    /// ```
    /// use feynkit_graph::DiagramEdge;
    /// use feynkit_model::ParticleId;
    /// use symbolica::atom::Atom;
    /// use symbolica::parse;
    /// let mut edge = DiagramEdge::new(ParticleId::from_index(0), true);
    /// assert_eq!(edge.mass_override(), None);
    /// edge.mass = Some(parse!("UFO::ZERO"));
    /// assert_eq!(edge.mass_override(), Some(Atom::Zero));
    /// ```
    pub fn mass_override(&self) -> Option<Atom> {
        self.mass
            .as_ref()
            .map(|mass| mass.replace(symbol!("UFO::ZERO")).with(Atom::Zero))
    }

    /// The symbolic mass carried by this edge: its [`Self::mass_override`] when set,
    /// otherwise the model particle's [`Particle::symbolic_mass`], which writes a
    /// massless particle's mass as `0`.
    ///
    /// ```
    /// use feynkit_graph::DiagramEdge;
    /// use feynkit_model::Model;
    /// use symbolica::atom::Atom;
    /// use symbolica::parse;
    /// let model = Model::standard_model();
    /// let top = model.particle_id("t").unwrap();
    /// let mut edge = DiagramEdge::new(top, true);
    /// assert_eq!(edge.effective_mass(&model).unwrap(), parse!("UFO::MT"));
    /// edge.mass = Some(parse!("UFO::ZERO"));
    /// assert_eq!(edge.effective_mass(&model).unwrap(), Atom::Zero);
    /// ```
    ///
    /// # Errors
    /// Returns [`ModelError`] when `self.particle` is not present in `model`.
    pub fn effective_mass(&self, model: &Model) -> Result<Atom, ModelError> {
        match self.mass_override() {
            Some(mass) => Ok(mass),
            None => Ok(model.particle_by_id(self.particle)?.symbolic_mass(model)),
        }
    }

    /// Whether this edge carries zero effective mass: either an explicit zero
    /// [`Self::mass_override`] or a model particle declared massless.
    ///
    /// ```
    /// use feynkit_graph::DiagramEdge;
    /// use feynkit_model::Model;
    /// use symbolica::parse;
    /// let model = Model::standard_model();
    /// let gluon = model.particle_id("g").unwrap();
    /// let top = model.particle_id("t").unwrap();
    /// assert!(DiagramEdge::new(gluon, false).is_massless(&model).unwrap());
    /// let mut edge = DiagramEdge::new(top, true);
    /// assert!(!edge.is_massless(&model).unwrap());
    /// edge.mass = Some(parse!("UFO::ZERO"));
    /// assert!(edge.is_massless(&model).unwrap());
    /// ```
    ///
    /// # Errors
    /// Returns [`ModelError`] when `self.particle` is not present in `model`.
    pub fn is_massless(&self, model: &Model) -> Result<bool, ModelError> {
        match self.mass_override() {
            Some(mass) => Ok(mass.is_zero()),
            None => Ok(model.particle_by_id(self.particle)?.is_massless(model)),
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
        Ok(self
            .numerator
            .claim_private_indices(symbols::edge_numerator_scope(edge))?)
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

/// A checked partition of the half-edges into two sides, with the oriented
/// endpoints of the internal edges crossing from left to right.
struct Partition {
    left: BTreeSet<DiagramHalfEdge>,
    right: BTreeSet<DiagramHalfEdge>,
    crossing: BTreeSet<DiagramHalfEdge>,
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

/// A cut that selected a sewn cross-section diagram for a spectator range.
///
/// Before sewing, a spectator is an initial-state leg crossed by the cut: the incoming leg of a
/// connection is a spectator of the left amplitude, its outgoing copy one of the right amplitude.
/// Sewing merges both legs into one paired external edge, so spectators are recorded by external
/// connection and side. `cut` holds the left half-edge of every crossed edge that is not a paired
/// external edge. Such a cut is not an s-t cut of the sewn graph, so it is never a [`DiagramCut`]
/// or a threshold candidate, and it carries no physical-cut finalization.
///
/// Like any cut, it separates vertices: with the near vertices those holding the stored
/// half-edges and the far vertices their opposite endpoints, the two sets are disjoint and `cut`
/// crosses every edge, other than a paired external edge, that joins them. The vertex sets and the
/// spectator connections therefore determine the record, which is what the canonical form encodes.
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
    },
    CutSide {
        side: CanonicalCutSide,
        coupling_orders: BTreeMap<String, usize>,
        loop_count: usize,
    },
    TopologyThresholdSide {
        side: CanonicalCutSide,
    },
    /// A side of a selection-only diagram's spectator cut with its spectator connections.
    SpectatorCutSide {
        side: CanonicalCutSide,
        spectators: Vec<usize>,
    },
}

/// Edge color retained by [`CanonicalDiagramKey`]. Diagram edges keep their orientation and
/// interaction slots in the canonical structure.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CanonicalDiagramEdge {
    Diagram {
        particle: ParticleId,
        external: Option<ExternalLeg>,
        is_dummy: bool,
    },
    CutPair,
    CutMembership,
}

/// Deterministic colored-topology key for diagram grouping and parity checks.
///
/// Vertex names, numerators, symmetry factors, and overall factors are payload
/// rather than graph colors and are intentionally excluded.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct CanonicalDiagramKey {
    /// The canonically relabelled structure of Linnet's canonizer; its colors rank into the
    /// sorted distinct keys below.
    pub words: Vec<u32>,
    pub vertices: Vec<CanonicalDiagramVertex>,
    pub edges: Vec<CanonicalDiagramEdge>,
    /// Interaction slots of diagram half-edges; `None` on the auxiliary cut edges.
    pub half_edges: Vec<Option<VertexSlot>>,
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
    #[error(
        "tensor source notation cannot preserve explicit-index collision history; use trusted native tensor persistence"
    )]
    LossyTensorSourceHistory,
    #[error(transparent)]
    IntegralFamily(#[from] IntegralFamilyError),
    #[error("cannot expand UV counterterm: {0}")]
    UvExpansion(String),
    #[error("cannot determine superficial UV degree: {0}")]
    UvPowerCounting(String),
    #[error(transparent)]
    Model(#[from] ModelError),
    /// See [`FeynmanDiagram::validate_denominators`].
    #[error(
        "edge {edge} of diagram '{diagram}' is written over P^2 - M^2, and its line in the model file is not recognised as this: {source}. If the mass is zero, state it as `ZERO` or set it to zero with a restriction card"
    )]
    Denominator {
        diagram: String,
        edge: usize,
        #[source]
        source: Box<ModelError>,
    },
    #[error("vertex {vertex} is outside a diagram with {vertices} vertices")]
    UnknownVertex { vertex: usize, vertices: usize },
    #[error("edge {edge} is outside a diagram with {edges} edges")]
    UnknownEdge { edge: usize, edges: usize },
    #[error("cut {cut} is outside a diagram with {cuts} cuts")]
    UnknownCut { cut: usize, cuts: usize },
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
    #[error(
        "external connection {connection} has incompatible normalized particles {incoming:?} and {outgoing:?}"
    )]
    ExternalConnectionParticleMismatch {
        connection: usize,
        incoming: ParticleId,
        outgoing: ParticleId,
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
    /// A DOT attribute whose value FeynKit could derive from the graph, but which states a
    /// different value.
    #[error("DOT attribute '{attribute}' on {target} contradicts the graph: {reason}")]
    ContradictoryDotAttribute {
        target: String,
        attribute: &'static str,
        reason: String,
    },
    #[error("external index {0} cannot be incremented while importing DOT")]
    DotExternalIndexOverflow(usize),
    #[error("failed to parse DOT: {0}")]
    DotParse(String),
    #[error(
        "diagram DOT model fingerprint {serialized} does not match supplied model structure {actual}"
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
    #[error("vertex {vertex} uses endpoint slot {slot} more than once")]
    DuplicateVertexSlot { vertex: usize, slot: usize },
    #[error("vertex {vertex} endpoint slots are {actual:?}, expected {expected:?}")]
    InvalidVertexSlots {
        vertex: usize,
        actual: Vec<usize>,
        expected: Vec<usize>,
    },
    #[error("generated external edge {edge} must have unit numerator")]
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
    /// See [`FeynmanDiagram::refuse_split_indices`].
    #[error("{step} has no value for the split dimension in {place} of diagram '{diagram}'")]
    SplitIndices {
        diagram: String,
        place: String,
        step: &'static str,
    },
    #[error("diagram invariant failed while {operation}: {message}")]
    Invariant {
        operation: &'static str,
        message: String,
    },
    /// Native drawing settings were rejected by the scene configuration owner.
    #[error("invalid scene configuration: {0}")]
    SceneConfiguration(String),
    /// The tensor display settings of index labels hold an undocumented value.
    #[error(transparent)]
    TensorDisplay(#[from] DisplaySettingsError),
    /// A tensor index label could not be exported as complete MathML.
    #[error(transparent)]
    IndexLabel(#[from] ExportError),
    #[error("failed to format DOT")]
    Formatting(#[from] std::fmt::Error),
    #[error("failed to write diagram: {0}")]
    Io(#[from] std::io::Error),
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
    /// The short (compact) DOT of a diagram reads back as a different diagram.
    #[error("compact DOT cannot represent this diagram: {reason}")]
    CompactUnrepresentable { reason: String },
    /// The short (compact) DOT of a diagram does not read back.
    #[error("compact DOT of this diagram does not read back: {source}")]
    CompactReread {
        #[source]
        source: Box<DiagramError>,
    },
}

/// How a diagram obtains its aggregate numerator.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NumeratorSource {
    /// The aggregate is the product of the diagram's local fragments.
    Derived,
    /// The aggregate was supplied independently of the local fragments.
    #[default]
    Explicit,
}

/// The `numerator_source` spelling of DOT: `derived` or `explicit`.
///
/// ```
/// # use feynkit_graph::NumeratorSource;
/// assert_eq!("derived".parse::<NumeratorSource>().unwrap(), NumeratorSource::Derived);
/// assert!("summed".parse::<NumeratorSource>().is_err());
/// ```
impl FromStr for NumeratorSource {
    type Err = DiagramError;

    fn from_str(value: &str) -> Result<Self, Self::Err> {
        match value {
            "derived" => Ok(Self::Derived),
            "explicit" => Ok(Self::Explicit),
            _ => Err(DiagramError::InvalidDotAttribute {
                target: "graph".to_owned(),
                attribute: DotKeys::NUMERATOR_SOURCE,
                value: value.to_owned(),
            }),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct DiagramSerde {
    id: DiagramId,
    model: ModelFingerprint,
    name: Option<String>,
    vertices: Vec<DiagramVertexSerde>,
    edges: Vec<(EdgeEndpoints, DiagramEdgeSerde)>,
    half_edge_order: Vec<DiagramHalfEdge>,
    symmetry_factor: u128,
    overall_factor: String,
    numerator: String,
    numerator_source: NumeratorSource,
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

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct DiagramVertexSerde {
    name: String,
    interaction: Option<VertexRuleId>,
    numerator: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    num_interface: Option<Vec<String>>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct DiagramEdgeSerde {
    external: Option<ExternalLeg>,
    is_dummy: bool,
    orientation: Orientation,
    particle: ParticleId,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    mass: Option<String>,
    directed: bool,
    numerator: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    num_interface: Option<Vec<String>>,
    source_slot: VertexSlot,
    target_slot: VertexSlot,
}

/// A factor beside the numerators of a diagram that a step may not read; see
/// [`FeynmanDiagram::refuse_split_indices`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DiagramFactor {
    /// The external-state projector.
    Projector,
    /// The overall factor.
    Overall,
}

/// A derived aggregate is computed only at an explicit expression boundary.
/// An imported or explicitly supplied aggregate remains independently checked.
#[derive(Debug, Clone)]
enum DiagramNumerator {
    Derived(OnceCell<SymbolicTensor<PartialStructure>>),
    Explicit(SymbolicTensor<PartialStructure>),
}

impl Default for DiagramNumerator {
    fn default() -> Self {
        Self::Derived(OnceCell::new())
    }
}

/// Model-aware Feynman-diagram IR backed by Linnet's half-edge graph.
#[derive(Debug, Clone)]
pub struct FeynmanDiagram {
    model: Arc<Model>,
    id: OnceCell<DiagramId>,
    name: Option<String>,
    // Shared so cloning a built diagram does not copy its graph; edits go
    // through `Arc::make_mut`, which copies only while the graph is shared.
    graph: Arc<HedgeGraph<DiagramEdge, DiagramVertex>>,
    symmetry_factor: u128,
    overall_factor: Atom,
    numerator: DiagramNumerator,
    numerator_prefactor: SymbolicTensor<PartialStructure>,
    projector: SymbolicTensor<PartialStructure>,
    loop_momentum_basis: Arc<LoopMomentumBasis>,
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
        self.serde_view()
            .map_err(serde::ser::Error::custom)?
            .serialize(serializer)
    }
}

impl FeynmanDiagram {
    pub fn builder(model: impl Into<Arc<Model>>, name: impl Into<String>) -> FeynmanDiagramBuilder {
        FeynmanDiagramBuilder::new(model, Some(name.into()))
    }

    pub fn model(&self) -> &Model {
        &self.model
    }

    pub fn model_arc(&self) -> Arc<Model> {
        Arc::clone(&self.model)
    }

    /// Compute the structural identity on first successful demand.
    pub fn id(&self) -> Result<DiagramId, DiagramError> {
        self.id.get_or_try_init(|| self.structural_id()).copied()
    }

    /// The requested display name, absent for minimal generated output.
    pub fn name(&self) -> Option<&str> {
        self.name.as_deref()
    }

    /// Return the raw automorphism order retained as generation provenance.
    ///
    /// This value is diagnostic only. [`Self::overall_factor`] is the
    /// authoritative symbolic weight and may also include grouping or fermion
    /// signs, so runtime consumers must not apply the symmetry factor again.
    pub fn symmetry_factor(&self) -> u128 {
        self.symmetry_factor
    }

    pub fn overall_factor(&self) -> &Atom {
        &self.overall_factor
    }

    /// Return the aggregate numerator's provenance without evaluating it.
    pub fn numerator_source(&self) -> NumeratorSource {
        match &self.numerator {
            DiagramNumerator::Derived(_) => NumeratorSource::Derived,
            DiagramNumerator::Explicit(_) => NumeratorSource::Explicit,
        }
    }

    /// The aggregate numerator. A derived aggregate is the product of the local
    /// vertex and edge numerator fragments, each owning the contractions it
    /// closes (see [`DiagramVertex::scoped_numerator`]), formed on first demand;
    /// the fragments may fail to compose.
    pub fn numerator(&self) -> Result<&SymbolicTensor<PartialStructure>, DiagramError> {
        match &self.numerator {
            DiagramNumerator::Derived(value) => {
                value.get_or_try_init(|| Self::fragment_numerator(&self.graph))
            }
            DiagramNumerator::Explicit(value) => Ok(value),
        }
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
        Self::compose_fragments(&fragments)
    }

    /// The product of the fragments as retained, in their shared source frame.
    /// Aggregates written before fragments owned their contractions use this
    /// frame. Fragments closing the same private label have no such product.
    fn unscoped_fragment_numerator(
        graph: &HedgeGraph<DiagramEdge, DiagramVertex>,
    ) -> Result<SymbolicTensor<PartialStructure>, DiagramError> {
        Self::compose_fragments(
            graph
                .iter_edges()
                .map(|(_, _, edge)| edge.data.numerator.as_ref())
                .chain(
                    graph
                        .iter_nodes()
                        .map(|(_, _, vertex)| vertex.numerator.as_ref()),
                ),
        )
    }

    fn compose_fragments<'a>(
        factors: impl IntoIterator<Item = &'a SymbolicTensor<PartialStructure>>,
    ) -> Result<SymbolicTensor<PartialStructure>, DiagramError> {
        NumeratorInterface::canonical_ports(SymbolicTensor::try_mul_many(factors)?)
    }

    /// The derived aggregate of edge and vertex fragments as a source artifact rebuilds
    /// it, each fragment with its private indices claimed by its own scope.
    fn compose_scoped_fragments<'a>(
        edges: impl IntoIterator<Item = (EdgeIndex, &'a SymbolicTensor<PartialStructure>)>,
        vertices: impl IntoIterator<Item = (NodeIndex, &'a SymbolicTensor<PartialStructure>)>,
    ) -> Result<SymbolicTensor<PartialStructure>, DiagramError> {
        let scoped = edges
            .into_iter()
            .map(|(edge, fragment)| {
                fragment.claim_private_indices(symbols::edge_numerator_scope(edge))
            })
            .chain(vertices.into_iter().map(|(node, fragment)| {
                fragment.claim_private_indices(symbols::vertex_numerator_scope(node))
            }))
            .collect::<Result<Vec<_>, _>>()?;
        Self::compose_fragments(&scoped)
    }

    /// The checked source of the derived aggregate that a source artifact rebuilds from
    /// the fragments `edges` and `vertices`, each as it reads back.
    ///
    /// When the fragments read back as the live ones, as `fragments_match_live` states,
    /// they rebuild the live aggregate, and an already composed one is reused. Otherwise
    /// the rebuilt aggregate must keep the live aggregate's indices. Either way the
    /// aggregate must be admitted as a source artifact.
    fn derived_aggregate_source<'a>(
        &self,
        edges: impl IntoIterator<Item = (EdgeIndex, &'a SymbolicTensor<PartialStructure>)>,
        vertices: impl IntoIterator<Item = (NodeIndex, &'a SymbolicTensor<PartialStructure>)>,
        fragments_match_live: bool,
    ) -> Result<SourceNotation, DiagramError> {
        let existing_derived = match &self.numerator {
            DiagramNumerator::Derived(cell) => cell.get(),
            DiagramNumerator::Explicit(_) => None,
        };
        let owned_reconstructed;
        let reconstructed = if fragments_match_live && let Some(existing) = existing_derived {
            existing
        } else {
            owned_reconstructed = Self::compose_scoped_fragments(edges, vertices)?;
            if !fragments_match_live {
                NumeratorInterface::check_source_history(self.numerator()?, &owned_reconstructed)?;
            }
            &owned_reconstructed
        };
        let summary = NumeratorInterface::admitted_source(reconstructed)?;
        Self::validate_numerator_summary(
            reconstructed,
            summary
                .reconstructed
                .as_deref()
                .expect("summary admission completed"),
        )?;
        Ok(summary)
    }

    /// Whether the checked source reconstruction `restored` of a local fragment is the
    /// live fragment `live`: the same value and live explicit indices, without open ports.
    /// A derived aggregate rebuilt from matching fragments is the live aggregate.
    fn source_matches_live(
        live: &SymbolicTensor<PartialStructure>,
        restored: &SymbolicTensor<PartialStructure>,
    ) -> Result<bool, DiagramError> {
        Ok(live.same_value(restored)
            && live.structure().open_positions().is_empty()
            && restored.structure().open_positions().is_empty()
            && same_explicit_indices(live, restored)?)
    }

    /// The product with every fragment's private dummies eagerly wrapped,
    /// matching artifacts written before collision-only fragment scoping.
    fn eagerly_scoped_fragment_numerator(
        graph: &HedgeGraph<DiagramEdge, DiagramVertex>,
    ) -> Result<SymbolicTensor<PartialStructure>, DiagramError> {
        let fragments = graph
            .iter_edges()
            .map(|(_, edge, data)| {
                data.data
                    .numerator
                    .wrap_indices(symbols::edge_numerator_scope(edge), true)
            })
            .chain(graph.iter_nodes().map(|(node, _, vertex)| {
                vertex
                    .numerator
                    .wrap_indices(symbols::vertex_numerator_scope(node), true)
            }))
            .collect::<Result<Vec<_>, _>>()?;
        Self::compose_fragments(&fragments)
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
    /// derive their product on demand. Fragment edits preserve topology and routing.
    /// Handles may be shared with other diagrams or a generator cache; replacing
    /// them changes only this diagram and invalidates its validation and product.
    /// Fragments must already use this diagram's actual indices and port order.
    ///
    /// ```ignore
    /// let sibling = diagram.clone();
    /// let edited = diagram.with_numerator_fragments(
    ///     [(vertex, Arc::new(replacement))], [],
    /// )?;
    /// // `sibling` retains its original fragment and derived product.
    /// ```
    pub fn with_numerator_fragments(
        mut self,
        vertices: impl IntoIterator<Item = (VertexId, Arc<SymbolicTensor<PartialStructure>>)>,
        edges: impl IntoIterator<Item = (EdgeId, Arc<SymbolicTensor<PartialStructure>>)>,
    ) -> Result<Self, DiagramError> {
        let validated = self.validation.take().is_some();
        for (vertex, numerator) in vertices {
            let node = self.vertex_node(vertex)?;
            Arc::make_mut(&mut self.graph)[node].numerator = numerator;
        }
        for (edge, numerator) in edges {
            if edge.0 >= self.graph.n_edges() {
                return Err(DiagramError::UnknownEdge {
                    edge: edge.0,
                    edges: self.graph.n_edges(),
                });
            }
            Arc::make_mut(&mut self.graph)[EdgeIndex(edge.0)].numerator = numerator;
        }
        self.numerator = DiagramNumerator::default();
        if validated {
            // Every other check of `validate` passed and ignores the fragments.
            self.validate_fragments()?;
            let _ = self.validation.set(());
        } else {
            self.validate()?;
        }
        Ok(self)
    }

    /// The checks of [`Self::validate`] that read the fragments of a diagram
    /// with a derived aggregate: external edges carry no numerator.
    fn validate_fragments(&self) -> Result<(), DiagramError> {
        debug_assert!(matches!(self.numerator, DiagramNumerator::Derived(_)));
        match self
            .edges()
            .find(|(_, _, edge)| edge.external.is_some() && !is_unit(&edge.numerator))
        {
            Some((edge, _, _)) => Err(DiagramError::ExternalEdgeNumerator { edge: edge.0 }),
            None => Ok(()),
        }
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

    /// Refuse the diagram for `step` if a stored numerator or the overall factor has a slot in a
    /// subspace of its dimension, such as `mink(slice(dim, 4, dim - 4), i)`.
    ///
    /// Diagrams store, export and simplify numerators with barred and hatted indices, which stand
    /// for the first four and for the other Lorentz components. A step that gives every Lorentz
    /// index the same number of components has no value for them and calls this function first.
    /// It leaves out the factor `unread` that the step does not read or keeps as a weight.
    ///
    /// ```
    /// # use feynkit_graph::{DiagramError, DiagramFactor, FeynmanDiagram, NumeratorInterface};
    /// # use feynkit_model::Model;
    /// # use symbolica::parse;
    /// # fn main() -> Result<(), DiagramError> {
    /// let diagram = FeynmanDiagram::from_dot(
    ///     Model::phi3(),
    ///     "digraph { ext [style=invis]; ext -> a [particle=phi]; a -> b [particle=phi]; \
    ///      b -> a [particle=phi]; b -> ext [particle=phi]; }",
    /// )?;
    /// diagram.refuse_split_indices("my step", None)?;
    /// let metric = parse!("spenso::g(spenso::mink(spenso::slice(8,0,4),1),spenso::mink(spenso::slice(8,0,4),2))");
    /// let split = diagram.with_projector(NumeratorInterface::admit(metric, None)?);
    /// assert!(split.refuse_split_indices("my step", None).is_err());
    /// split.refuse_split_indices("my step", Some(DiagramFactor::Projector))?;
    /// # Ok(()) }
    /// ```
    ///
    /// # Errors
    /// [`DiagramError::SplitIndices`] names the first such expression and `step`.
    pub fn refuse_split_indices(
        &self,
        step: &'static str,
        unread: Option<DiagramFactor>,
    ) -> Result<(), DiagramError> {
        let split = |numerator: &SymbolicTensor<PartialStructure>| {
            NumeratorInterface::has_slice(numerator, |_| true)
        };
        let refuse = |place: String| Err(self.split_indices(place, step));
        for (_, vertex) in self.vertices() {
            if split(&vertex.numerator)? {
                let rule = match vertex.interaction {
                    Some(rule) => {
                        format!(" with rule '{}'", self.model.vertex_rule_by_id(rule)?.name)
                    }
                    None => String::new(),
                };
                return refuse(format!("the numerator of vertex '{}'{rule}", vertex.name));
            }
        }
        for (id, _, edge) in self.edges() {
            if split(&edge.numerator)? {
                return refuse(format!("the numerator of edge {}", id.0));
            }
        }
        if split(&self.numerator_prefactor)? {
            return refuse("the numerator prefactor".to_owned());
        }
        if let DiagramNumerator::Explicit(numerator) = &self.numerator
            && split(numerator)?
        {
            return refuse("the aggregate numerator".to_owned());
        }
        if unread != Some(DiagramFactor::Projector) && split(&self.projector)? {
            return refuse("the projector".to_owned());
        }
        if unread != Some(DiagramFactor::Overall) {
            let factor = expressions::evaluate_overall_factor(self.overall_factor.as_view());
            // A factor without a slice need not be a tensor expression.
            if factor.contains_symbol(DIMENSION_SYMBOLS.slice)
                && split(&SymbolicTensor::infer(factor)?)?
            {
                return refuse("the overall factor".to_owned());
            }
        }
        Ok(())
    }

    /// Refuse the diagram for `step` if `expanded`, a product of its factors with the couplings of
    /// the model written out, has a slot in a subspace of its dimension.
    ///
    /// Stored numerators name their couplings, so [`Self::refuse_split_indices`] does not see a
    /// scalar product of barred or hatted momenta in the definition of one. A step that expands
    /// couplings calls this function afterwards.
    ///
    /// ```
    /// # use feynkit_graph::{DiagramError, FeynmanDiagram, NumeratorInterface};
    /// # use feynkit_model::Model;
    /// # use symbolica::parse;
    /// # fn main() -> Result<(), DiagramError> {
    /// # let diagram = FeynmanDiagram::from_dot(
    /// #     Model::phi3(),
    /// #     "digraph { ext [style=invis]; ext -> a [particle=phi]; a -> b [particle=phi]; \
    /// #      b -> a [particle=phi]; b -> ext [particle=phi]; }",
    /// # )?;
    /// let numerator = diagram.numerator()?;
    /// let expanded = diagram.model().expand_couplings(numerator.expression());
    /// let expanded = numerator.with_checked_expression(expanded)?;
    /// diagram.refuse_split_couplings(&expanded, "my step")?;
    /// let momentum = "gammalooprs::Q(0,spenso::mink(spenso::slice(8,0,4)))";
    /// let square = parse!(format!("spenso::dot({momentum},{momentum})"));
    /// let split = NumeratorInterface::admit(square, None)?;
    /// assert!(diagram.refuse_split_couplings(&split, "my step").is_err());
    /// # Ok(()) }
    /// ```
    ///
    /// # Errors
    /// [`DiagramError::SplitIndices`] names `step`.
    pub fn refuse_split_couplings(
        &self,
        expanded: &SymbolicTensor<PartialStructure>,
        step: &'static str,
    ) -> Result<(), DiagramError> {
        if NumeratorInterface::has_slice(expanded, |_| true)? {
            return Err(self.split_indices("the expanded couplings".to_owned(), step));
        }
        Ok(())
    }

    fn split_indices(&self, place: String, step: &'static str) -> DiagramError {
        DiagramError::SplitIndices {
            diagram: self.name().unwrap_or("<unnamed>").to_owned(),
            place,
            step,
        }
    }

    /// The routing selected during diagram finalization.
    pub fn loop_momentum_basis(&self) -> &LoopMomentumBasis {
        &self.loop_momentum_basis
    }

    /// Physical cut partitions retained by cross-section generation.
    pub fn cuts(&self) -> &[DiagramCut] {
        &self.cuts
    }

    /// Internal edges crossed by any physical cut.
    pub(crate) fn cut_edges(&self) -> BTreeSet<EdgeId> {
        self.cuts
            .iter()
            .flat_map(|cut| cut.cut.iter().map(|half_edge| half_edge.edge))
            .collect()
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
    /// Invariant, enforced by [`Self::validate`]: a diagram with paired external connections has
    /// either at least one physical cut, or is selection-only, with a non-empty list of the
    /// spectator cuts that selected it; never neither. A selection-only diagram has no physical
    /// cuts and no threshold candidates, and a diagram without paired external connections has no
    /// spectator cuts. Selection-only diagrams support listing, display, export, re-import and
    /// grouping; amplitude and integrand construction refuse them, since physical-cut finalization
    /// for spectators does not exist.
    pub fn spectator_cuts(&self) -> &[DiagramSpectatorCut] {
        &self.spectator_cuts
    }

    /// Whether only spectator cuts selected this cross-section diagram.
    pub fn is_selection_only(&self) -> bool {
        !self.spectator_cuts.is_empty()
    }

    /// Replace the spectator cuts of a selection-only diagram and invalidate its cached ID.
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
        self.id.take();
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

    pub(crate) fn edge_endpoints(&self, edge: EdgeId) -> Option<EdgeEndpoints> {
        if edge.0 >= self.graph.n_edges() {
            return None;
        }
        Some(self.pair_endpoints(self.graph[&EdgeIndex(edge.0)].1))
    }

    fn pair_endpoints(&self, pair: HedgePair) -> EdgeEndpoints {
        match pair {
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
        }
    }

    pub fn edges(&self) -> impl Iterator<Item = (EdgeId, EdgeEndpoints, &DiagramEdge)> {
        self.graph
            .iter_edges()
            .map(|(pair, id, data)| (EdgeId(id.0), self.pair_endpoints(pair), data.data))
    }

    pub fn vertex(&self, id: impl Into<Option<VertexId>>) -> Option<&DiagramVertex> {
        let node = self.vertex_node(id.into()?).ok()?;
        Some(&self.graph[node])
    }

    /// Resolve a stable vertex id to its native Linnet node. Nodes absorbed by
    /// a pending identification are no vertices.
    fn vertex_node(&self, vertex: VertexId) -> Result<NodeIndex, DiagramError> {
        let node = NodeIndex(vertex.0);
        if vertex.0 < self.graph.node_bound() && self.graph.node_store.is_live(node) {
            Ok(node)
        } else {
            Err(DiagramError::UnknownVertex {
                vertex: vertex.0,
                vertices: self.graph.node_bound(),
            })
        }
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
        let mut vertex_structure_changed = false;
        let mut edge_structure_changed = false;
        let mut vertex_numerator_changed = false;
        let mut edge_numerator_changed = false;
        let mut vertex_handle_replaced = false;
        let mut edge_handle_replaced = false;
        diagram.graph = Arc::new(Arc::unwrap_or_clone(diagram.graph).map_result(
            |_, id, vertex| {
                let mapped = map_vertex(VertexId(id.0), &vertex);
                if let Some(interaction) = mapped.interaction {
                    self.model.vertex_rule_by_id(interaction)?;
                }
                vertex_structure_changed |= !vertex.same_structure(&mapped);
                vertex_numerator_changed |= vertex.numerator != mapped.numerator;
                vertex_handle_replaced |= !Arc::ptr_eq(&vertex.numerator, &mapped.numerator);
                Ok::<_, DiagramError>(mapped)
            },
            |_, _, _, id, edge| {
                let mapped = map_edge(EdgeId(id.0), endpoints[&EdgeId(id.0)], &edge.data);
                self.model.particle_by_id(mapped.particle)?;
                edge_structure_changed |= !edge.data.same_structure(&mapped);
                edge_numerator_changed |= edge.data.numerator != mapped.numerator;
                edge_handle_replaced |= !Arc::ptr_eq(&edge.data.numerator, &mapped.numerator);
                Ok(edge.map(|_| mapped))
            },
            |_, data| Ok(data),
        )?);
        if vertex_structure_changed || edge_structure_changed {
            diagram.id.take();
        }
        if matches!(self.numerator, DiagramNumerator::Derived(_)) {
            if vertex_numerator_changed || edge_numerator_changed {
                // Mapping is not an aggregate replacement: preserve the old value
                // so validation still detects inconsistent fragment edits.
                diagram.numerator = DiagramNumerator::Explicit(self.numerator()?.clone());
            } else if vertex_handle_replaced || edge_handle_replaced {
                // Equal-valued replacement handles can carry different contracted-index
                // collision history; recompose the derived aggregate from the new fragments.
                diagram.numerator = DiagramNumerator::default();
            }
        }
        Ok(diagram)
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
        let mut builder = FeynmanDiagramBuilder::new(Arc::clone(&self.model), self.name.clone())
            .symmetry_factor(self.symmetry_factor)
            .overall_factor(self.overall_factor.clone())
            .numerator_prefactor(self.numerator_prefactor.clone())
            .projector(self.projector.clone())
            .cuts(cuts)
            .topology_threshold_candidates(topology_threshold_candidates)
            .spectator_cuts(spectator_cuts);
        if let DiagramNumerator::Explicit(numerator) = &self.numerator {
            builder = builder.numerator(numerator.clone());
        }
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
        self.name = Some(name.into());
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
        let one = Arc::new(SymbolicTensor::infer(Atom::one())?);
        let numerator = Arc::new(numerator);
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

    /// Replace the finalized physical cuts and invalidate the cached structural ID.
    ///
    /// Installing physical cuts supersedes a selection-only state, so any spectator cuts are
    /// dropped when `cuts` is non-empty.
    pub(crate) fn normalize_cuts(&self, cuts: &mut Vec<DiagramCut>) {
        for cut in cuts.iter_mut() {
            cut.cut.sort();
            cut.cut.dedup();
            cut.left.half_edges.sort();
            cut.left.half_edges.dedup();
            cut.right.half_edges.sort();
            cut.right.half_edges.dedup();
        }
        cuts.sort_by_cached_key(|cut| self.cut_order_key(&cut.cut));
        cuts.dedup();
    }

    pub fn with_cuts(mut self, mut cuts: Vec<DiagramCut>) -> Result<Self, DiagramError> {
        if !cuts.is_empty() {
            self.spectator_cuts.clear();
        }
        self.normalize_cuts(&mut cuts);
        self.cuts = cuts;
        self.validation.take();
        self.validate()?;
        self.id.take();
        Ok(self)
    }

    pub(crate) fn normalize_threshold_candidates(
        &self,
        candidates: &mut Vec<DiagramThresholdCandidate>,
    ) {
        for candidate in candidates.iter_mut() {
            candidate.cut.sort();
            candidate.cut.dedup();
            candidate.left.sort();
            candidate.left.dedup();
            candidate.right.sort();
            candidate.right.dedup();
        }
        let ignored = self.initial_state_tree().0;
        for candidate in candidates.iter_mut() {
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
    }

    /// Replace the complete topology-only threshold inventory.
    pub fn with_topology_threshold_candidates(
        mut self,
        mut candidates: Vec<DiagramThresholdCandidate>,
    ) -> Result<Self, DiagramError> {
        self.normalize_threshold_candidates(&mut candidates);
        self.topology_threshold_candidates = candidates;
        self.validation.take();
        self.validate()?;
        self.id.take();
        Ok(self)
    }

    pub(crate) fn threshold_candidates_from_partitions(
        &self,
        partitions: Vec<(Vec<DiagramHalfEdge>, Vec<DiagramHalfEdge>)>,
    ) -> Result<Vec<DiagramThresholdCandidate>, DiagramError> {
        let vertex_half_edges = self.vertex_half_edges();
        let ignored = self.initial_state_tree().0;
        let retained = |half_edge: &DiagramHalfEdge| {
            self.half_edge_id(*half_edge)
                .is_none_or(|hedge| !ignored.includes(&hedge))
        };
        let mut candidates = partitions
            .into_iter()
            .enumerate()
            .map(|(candidate, (mut left, mut right))| {
                left.retain(retained);
                right.retain(retained);
                self.partition_crossing(
                    candidate,
                    &left,
                    &right,
                    &vertex_half_edges,
                    Some(&ignored),
                )
                .map(|partition| DiagramThresholdCandidate {
                    cut: partition.crossing.into_iter().collect(),
                    left: partition.left.into_iter().collect(),
                    right: partition.right.into_iter().collect(),
                })
                .map_err(|error| match error {
                    DiagramError::InvalidCut { message, .. } => {
                        DiagramError::InvalidThresholdCandidate { candidate, message }
                    }
                    error => error,
                })
            })
            .collect::<Result<Vec<_>, _>>()?;
        self.normalize_threshold_candidates(&mut candidates);
        Ok(candidates)
    }

    /// Install topology-only threshold candidates from complete half-edge partitions.
    pub fn with_topology_threshold_partitions(
        self,
        partitions: Vec<(Vec<DiagramHalfEdge>, Vec<DiagramHalfEdge>)>,
    ) -> Result<Self, DiagramError> {
        let candidates = self.threshold_candidates_from_partitions(partitions)?;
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
                self.cut_from_partitions(cut, &left, &right, &vertex_half_edges)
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
        let mut result = vec![Vec::new(); self.graph.node_bound()];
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
    ) -> Result<DiagramCut, DiagramError> {
        let partition = self.partition_crossing(
            cut,
            left_half_edges,
            right_half_edges,
            vertex_half_edges,
            None,
        )?;
        Ok(DiagramCut {
            cut: partition.crossing.into_iter().collect(),
            left: self.summarize_cut_side(&partition.left, vertex_half_edges)?,
            right: self.summarize_cut_side(&partition.right, vertex_half_edges)?,
        })
    }

    /// Check that the two sides partition the half-edges outside `ignored`
    /// without splitting a vertex, and orient the internal edges crossing them.
    fn partition_crossing(
        &self,
        cut: usize,
        left_half_edges: &[DiagramHalfEdge],
        right_half_edges: &[DiagramHalfEdge],
        vertex_half_edges: &[Vec<DiagramHalfEdge>],
        ignored: Option<&SuBitGraph>,
    ) -> Result<Partition, DiagramError> {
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
        // crowns from the side sets. Recover their side from the paired initial
        // endpoints that anchor them, so that only edges into a crown on the
        // opposite side can cross. A generated candidate uses incoming/target on
        // the left; a globally mirrored partition uses the opposite convention.
        // `partition_check::PartitionCheck::crossing` applies the same rule.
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
            // A fixed-momentum edge into a removed crown contributes no crossing. A
            // loop-carrying one crosses when the crown's recovered side is opposite.
            if (is_ignored(&source) || is_ignored(&target))
                && self.loop_momentum_basis.edge_signatures[&edge]
                    .loops
                    .iter()
                    .all(|sign| sign.is_zero())
            {
                continue;
            }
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

        Ok(Partition {
            left,
            right,
            crossing: oriented,
        })
    }

    /// Select a spanning-forest routing by its ordered independent edges.
    pub(crate) fn basis_from_loop_edges(
        &self,
        requested: &[EdgeId],
    ) -> Result<LoopMomentumBasis, DiagramError> {
        let requested_set: BTreeSet<_> = requested.iter().copied().collect();
        let internal = self.internal_subgraph();
        let tree_edges = self
            .graph
            .iter_edges_of(&internal)
            .filter_map(|(_, edge, _)| {
                (!requested_set.contains(&EdgeId(edge.0))).then_some(EdgeId(edge.0))
            })
            .collect::<Vec<_>>();
        self.basis_from_tree(&tree_edges)?
            .with_loop_edge_order(requested)
    }

    pub fn with_loop_momentum_edges(self, requested: &[EdgeId]) -> Result<Self, DiagramError> {
        let basis = self.basis_from_loop_edges(requested)?;
        Ok(self.with_routing(basis))
    }

    /// Select a spanning-forest routing by its ordered tree edges.
    ///
    /// The requested edges are validated and materialized directly. This is
    /// useful when a generator already chose a deterministic spanning forest:
    /// it does not enumerate the other spanning forests of the diagram.
    pub fn with_loop_momentum_tree_edges(self, requested: &[EdgeId]) -> Result<Self, DiagramError> {
        let basis = self.basis_from_tree(requested)?;
        Ok(self.with_routing(basis))
    }

    /// Store a routing materialized from one of this diagram's spanning forests.
    fn with_routing(mut self, basis: impl Into<Arc<LoopMomentumBasis>>) -> Self {
        self.validation.take();
        self.loop_momentum_basis = basis.into();
        let _ = self.routing_validation.set(());
        self
    }

    /// Select the default routing: the first depth-first spanning forest in the
    /// canonical topology order historically used by GammaLoop's `sorted_g`
    /// graphs, unless a physical cut edge would carry a partial beam momentum.
    ///
    /// Stable FeynKit edge IDs remain the momentum labels. Only the ordering
    /// used to choose the default tree is changed, so the coordinate convention
    /// is fixed before downstream transport.
    ///
    /// Cross-section integrands rescale the loop momenta about the origin of
    /// this basis, which must lie inside the energy surface of every physical
    /// cut. At that origin a cut edge carries only its external shift. A shift
    /// of zero or of the total incoming momentum has no spatial part in the
    /// centre-of-mass frame, so the cut energies there add up to the final-state
    /// masses, below the collision energy. A partial beam momentum such as
    /// `K + P1` can instead put the origin outside the cut surface: with the
    /// cut edges at `K + P1` and `K - P0` it does so whenever the beams carry
    /// more spatial momentum than the final state. Diagrams with physical cuts
    /// therefore keep the depth-first forest only if none of their cut edges
    /// carries a partial beam momentum, and otherwise take the forest of
    /// `cut_aligned_loop_momentum_basis` when it has strictly fewer such edges;
    /// a tie keeps the depth-first forest. Amplitudes and vacuum graphs have no
    /// cuts, and a single beam has no partial momentum, so these and decays
    /// keep the depth-first forest.
    pub(crate) fn canonical_loop_momentum_basis(&self) -> Result<LoopMomentumBasis, DiagramError> {
        let ordered = self.canonical_internal_edge_order()?;
        let depth_first = self.basis_from_tree(&self.first_depth_first_forest(&ordered)?)?;
        self.cut_aware_loop_momentum_basis(&ordered, depth_first)
    }

    pub fn with_canonical_loop_momentum_basis(self) -> Result<Self, DiagramError> {
        let basis = self.canonical_loop_momentum_basis()?;
        Ok(self.with_routing(basis))
    }

    /// Select between the initial DFS basis and the cut-aligned basis, then
    /// prefer massless edges in parallel bubbles and uncut virtual loops. Both
    /// general and freshly finalized routing keep the initial basis on a
    /// partial-beam tie.
    fn cut_aware_loop_momentum_basis(
        &self,
        ordered: &[EdgeId],
        depth_first: LoopMomentumBasis,
    ) -> Result<LoopMomentumBasis, DiagramError> {
        let cut_edges = self.cut_edges();
        let partial = depth_first.partial_beam_momenta(&cut_edges);
        let basis = if partial == 0 {
            depth_first
        } else {
            match self.cut_aligned_loop_momentum_basis(ordered, &cut_edges)? {
                (aligned_partial, aligned) if aligned_partial < partial => aligned,
                _ => depth_first,
            }
        };
        self.prefer_massless_loop_edges(ordered, &cut_edges, basis)
    }

    /// Install the basis selected by [`Self::cut_aware_loop_momentum_basis`].
    fn with_cut_aware_loop_momentum_basis(
        self,
        ordered: &[EdgeId],
        depth_first: LoopMomentumBasis,
    ) -> Result<Self, DiagramError> {
        let basis = self.cut_aware_loop_momentum_basis(ordered, depth_first)?;
        Ok(self.with_routing(basis))
    }

    /// Internal edges in the canonical topology order of the default routing.
    fn canonical_internal_edge_order(&self) -> Result<Vec<EdgeId>, DiagramError> {
        let mut ordered = self
            .edges()
            .filter(|(_, _, edge)| edge.external.is_none() && !edge.is_dummy)
            .map(|(edge_id, endpoints, edge)| {
                edge.canonical_order_key(&self.model, edge_id, endpoints)
                    .map(|key| (key, edge_id))
            })
            .collect::<Result<Vec<_>, DiagramError>>()?;
        ordered.sort_by_key(|(key, _)| *key);
        Ok(ordered.into_iter().map(|(_, edge)| edge).collect())
    }

    /// Tree edges of the first depth-first spanning forest for the `ordered`
    /// internal edges.
    ///
    /// Each connected component is traversed from the attachment of its first
    /// external connection: the source of a sewn cross-section connection,
    /// which is the outgoing-side attachment of that beam, or the only
    /// attachment of a one-sided amplitude connection. Rooting a forward graph
    /// there makes its independent loop a physical cut momentum. No other
    /// spanning forests are enumerated.
    fn first_depth_first_forest(&self, ordered: &[EdgeId]) -> Result<Vec<EdgeId>, DiagramError> {
        if ordered.is_empty() {
            return Ok(Vec::new());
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
        Ok(ordered_graph
            .iter_edges_of(&forest)
            .map(|(_, _, edge)| *edge.data)
            .collect())
    }

    pub fn to_json(&self) -> Result<String, DiagramError> {
        Ok(serde_json::to_string_pretty(&self.serde_view()?)?)
    }

    /// Serialize one row while sharing repeatable fragment exports across a batch.
    /// The aggregate retains its uncached export. See [`SourceNotationCache`].
    ///
    /// # Errors
    /// Returns the same diagram and JSON errors as [`Self::to_json`].
    pub fn to_json_with(&self, cache: &mut SourceNotationCache) -> Result<String, DiagramError> {
        Ok(serde_json::to_string_pretty(
            &self.serde_view_with(Some(cache))?,
        )?)
    }

    /// Write one compact JSON row using the batch fragment cache.
    ///
    /// # Errors
    /// Returns diagram validation, serialization, or writer errors.
    pub fn write_json_with(
        &self,
        writer: impl IoWrite,
        cache: &mut SourceNotationCache,
    ) -> Result<(), DiagramError> {
        Ok(serde_json::to_writer(
            writer,
            &self.serde_view_with(Some(cache))?,
        )?)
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
        let node_bound = self.graph.node_bound();
        let mut external_indices = BTreeSet::new();
        let mut external_connections = BTreeSet::new();
        let mut paired_external_edges = BTreeSet::new();
        // The endpoint signatures of vertex `v` occupy `offsets[v]..offsets[v + 1]`,
        // indexed by slot. A vertex with `degree` distinct slots has exactly the
        // slots `0..degree` when none of them is out of range.
        let mut offsets = vec![0_usize; node_bound + 1];
        for (_, endpoints, _) in self.edges() {
            for vertex in [endpoints.source, endpoints.target].into_iter().flatten() {
                offsets[vertex.0 + 1] += 1;
            }
        }
        for vertex in 0..node_bound {
            offsets[vertex + 1] += offsets[vertex];
        }
        let mut signatures = vec![None::<(i64, Option<bool>)>; offsets[node_bound]];
        let mut dummy_slots = vec![false; offsets[node_bound]];
        let mut out_of_range_slots = BTreeSet::<(usize, usize)>::new();
        let mut base_particle_error = None;
        for (edge_id, endpoints, edge) in self.edges() {
            let (particle, base_id) = self.resolve_particle(edge_id, edge)?;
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
                if !is_unit(&edge.numerator) {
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
            // The first failed base lookup is reported by the first interaction
            // vertex, after its slot checks.
            let pdg_code = match self.model.particle_by_id(base_id) {
                Ok(base) => base.pdg_code,
                Err(error) => {
                    base_particle_error.get_or_insert(error);
                    0
                }
            };
            for (vertex, slot, direction) in [
                (
                    endpoints.source,
                    edge.source_slot,
                    !particle.is_antiparticle(),
                ),
                (
                    endpoints.target,
                    edge.target_slot,
                    particle.is_antiparticle(),
                ),
            ] {
                if let Some(vertex) = vertex {
                    let start = offsets[vertex.0];
                    let fresh = if slot.0 < offsets[vertex.0 + 1] - start {
                        dummy_slots[start + slot.0] = edge.is_dummy;
                        signatures[start + slot.0]
                            .replace((pdg_code, edge.directed.then_some(direction)))
                            .is_none()
                    } else {
                        out_of_range_slots.insert((vertex.0, slot.0))
                    };
                    if !fresh {
                        return Err(DiagramError::DuplicateVertexSlot {
                            vertex: vertex.0,
                            slot: slot.0,
                        });
                    }
                }
            }
        }
        for (vertex_id, vertex) in self.vertices() {
            let (start, end) = (offsets[vertex_id.0], offsets[vertex_id.0 + 1]);
            let degree = end - start;
            let mut out_of_range = out_of_range_slots
                .range((vertex_id.0, 0)..(vertex_id.0 + 1, 0))
                .map(|(_, slot)| *slot)
                .peekable();
            if out_of_range.peek().is_some() {
                return Err(DiagramError::InvalidVertexSlots {
                    vertex: vertex_id.0,
                    actual: (0..degree)
                        .filter(|slot| signatures[start + slot].is_some())
                        .chain(out_of_range)
                        .collect(),
                    expected: (0..degree).collect(),
                });
            }
            if let Some(interaction) = vertex.interaction {
                let rule = self.model.vertex_rule_by_id(interaction)?;
                if let Some(error) = base_particle_error.take() {
                    return Err(error.into());
                }
                // Dummy edges take slots after the interaction's legs, and do not
                // contribute to its signature. Keep their occupancy for slot checks.
                let legs = rule.particles.len().min(degree);
                let dummy_takes_a_leg = dummy_slots[start..start + legs].iter().any(|dummy| *dummy);
                let actual = || {
                    signatures[start..end]
                        .iter()
                        .zip(&dummy_slots[start..end])
                        .filter_map(|(signature, dummy)| (!*dummy).then_some(*signature).flatten())
                };
                let expected_entry = |particle_id: &ParticleId| {
                    let particle = self.model.particle_by_id(*particle_id)?;
                    let base = if particle.is_antiparticle() {
                        self.model.antiparticle(particle)?
                    } else {
                        particle
                    };
                    Ok::<_, ModelError>((
                        base.pdg_code,
                        (particle.antiparticle != *particle_id)
                            .then_some(particle.is_antiparticle()),
                    ))
                };
                // Materialize both ordered signatures before comparing them.
                let actual = if dummy_takes_a_leg {
                    // Report the gap instead of a shifted signature that could match.
                    Vec::new()
                } else {
                    actual().collect::<Vec<_>>()
                };
                let expected = rule
                    .particles
                    .iter()
                    .map(expected_entry)
                    .collect::<Result<Vec<_>, _>>()?;
                if dummy_takes_a_leg || actual != expected {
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
        self.validate_partitions(&paired_external_edges)?;
        if let DiagramNumerator::Explicit(numerator) = &self.numerator {
            let fragments = Self::fragment_numerator(&self.graph)?;
            Self::validate_numerator_summary(&fragments, numerator)?;
        }
        if self.routing_validation.get().is_none() {
            self.loop_momentum_basis.validate(self)?;
            let _ = self.routing_validation.set(());
        }
        let _ = self.validation.set(());
        Ok(())
    }

    fn validate_numerator_summary(
        fragments: &SymbolicTensor<PartialStructure>,
        numerator: &SymbolicTensor<PartialStructure>,
    ) -> Result<(), DiagramError> {
        if !Self::numerators_agree(fragments, numerator)? {
            return Err(DiagramError::NumeratorFragmentMismatch);
        }
        Ok(())
    }

    /// The annotated DOT of this diagram as a linnet [`DotGraph`], which
    /// [`DotDiagram::from_dot_graph`] reads back as this diagram.
    ///
    /// The graph keeps the diagram's indices: DOT node `n`, edge `e` and half-edge `h` are
    /// [`VertexId`] `n`, [`EdgeId`] `e` and the `h`-th entry of [`Self::half_edges`], so the
    /// ports of the written DOT carry the half-edge order. Nodes are named `v{id}` and carry
    /// the vertex name in [`DotKeys::FEYNKIT_NAME`]; edge orientation is the graph's own.
    /// Statement values are raw strings, which linnet quotes when writing, and every key is
    /// one of [`DotDiagram::ANNOTATED_KEYS`]. The graph's [`DotKeys::FEYNKIT_NAME`] is a
    /// JSON optional string, so an absent name remains distinct from an explicitly empty
    /// one. An application adds its own statements by the same indices.
    ///
    /// ```
    /// # use feynkit_graph::{DiagramError, DotKeys, FeynmanDiagram, VertexId};
    /// # use feynkit_model::Model;
    /// # use linnet::half_edge::NodeIndex;
    /// # fn main() -> Result<(), DiagramError> {
    /// let diagram = FeynmanDiagram::from_dot(
    ///     Model::phi3(),
    ///     "digraph { ext [style=invis]; ext -> a [particle=phi]; a -> b [particle=phi]; \
    ///      b -> a [particle=phi]; b -> ext [particle=phi]; }",
    /// )?;
    /// let dot = diagram.to_dot_graph()?;
    /// let node = &dot.graph[NodeIndex(1)];
    /// assert_eq!(node.name.as_deref(), Some("v1"));
    /// let vertex = diagram.vertex(VertexId(1)).unwrap();
    /// assert_eq!(node.statements[DotKeys::FEYNKIT_NAME], vertex.name);
    /// # Ok(()) }
    /// ```
    ///
    /// # Errors
    /// Returns an error when a numerator cannot be written or when a vertex rule or particle
    /// is missing from the model.
    pub fn to_dot_graph(&self) -> Result<DotGraph, DiagramError> {
        self.to_dot_graph_internal(None)
    }

    /// Annotated DOT of this diagram as a linnet [`DotGraph`], reusing repeatable
    /// fragment exports across a batch through `cache`.
    ///
    /// # Errors
    /// Returns the errors of [`Self::to_dot_graph`].
    pub fn to_dot_graph_with(
        &self,
        cache: &mut SourceNotationCache,
    ) -> Result<DotGraph, DiagramError> {
        self.to_dot_graph_internal(Some(cache))
    }

    fn to_dot_graph_internal(
        &self,
        cache: Option<&mut SourceNotationCache>,
    ) -> Result<DotGraph, DiagramError> {
        let snapshot = self.serde_view_with(cache)?;
        let loop_momentum_edges = self
            .loop_momentum_basis
            .loop_edges
            .iter()
            .map(|edge| edge.0.to_string())
            .collect::<Vec<_>>()
            .join(",");
        let mut statements = vec![
            (DotKeys::FEYNKIT_NAME, serde_json::to_string(&self.name)?),
            (
                DotKeys::MODEL_FINGERPRINT,
                self.model.structure_fingerprint().to_string(),
            ),
            (DotKeys::SYMMETRY_FACTOR, self.symmetry_factor.to_string()),
            (DotKeys::OVERALL_FACTOR, snapshot.overall_factor),
            (DotKeys::NUMERATOR, snapshot.numerator),
            (DotKeys::NUMERATOR_PREFACTOR, snapshot.numerator_prefactor),
            (DotKeys::PROJECTOR, snapshot.projector),
            (DotKeys::LOOP_MOMENTUM_EDGES, loop_momentum_edges),
            (
                DotKeys::LOOP_MOMENTUM_BASIS,
                serde_json::to_string(self.loop_momentum_basis())?,
            ),
            (DotKeys::CUTS, serde_json::to_string(&self.cuts)?),
            (
                DotKeys::TOPOLOGY_THRESHOLD_CANDIDATES,
                serde_json::to_string(&self.topology_threshold_candidates)?,
            ),
            (
                DotKeys::NUMERATOR_SOURCE,
                match snapshot.numerator_source {
                    NumeratorSource::Derived => "derived",
                    NumeratorSource::Explicit => "explicit",
                }
                .to_owned(),
            ),
        ];
        for (key, interface) in [
            (DotKeys::NUM_INTERFACE, &snapshot.num_interface),
            (
                DotKeys::NUMERATOR_PREFACTOR_INTERFACE,
                &snapshot.numerator_prefactor_interface,
            ),
            (DotKeys::PROJECTOR_INTERFACE, &snapshot.projector_interface),
        ] {
            if let Some(interface) = interface {
                statements.push((key, serde_json::to_string(interface)?));
            }
        }
        // Only selection-only diagrams carry this attribute.
        if !self.spectator_cuts.is_empty() {
            statements.push((
                DotKeys::SPECTATOR_CUTS,
                serde_json::to_string(&self.spectator_cuts)?,
            ));
        }
        let global_data = GlobalData {
            name: "feynkit".to_owned(),
            statements: statements
                .into_iter()
                .map(|(key, value)| (key.to_owned(), value))
                .collect(),
            ..GlobalData::from(())
        };
        let mut graph = self.graph.map_data_ref_result(
            |_, _, _| Ok(DotVertexData::empty()),
            |_, id, _, edge| {
                Ok::<_, DiagramError>(EdgeData {
                    orientation: edge.orientation,
                    data: self.edge_dot_data(edge.data, &snapshot.edges[id.0].1)?,
                })
            },
            |_| Ok(DotHedgeData::default()),
        )?;
        // serde_view collects these same immutable iterators in order. Reuse its
        // checked notation rather than reconstructing the local carriers again.
        for ((id, vertex), serialized) in self.vertices().zip(&snapshot.vertices) {
            graph[NodeIndex(id.0)] = self.vertex_dot_data(id, vertex, serialized)?;
        }
        let dot = DotGraph { global_data, graph };
        debug_assert!(
            Self::dot_half_edges(&dot).eq(self.half_edges()),
            "mapping the diagram graph keeps its half-edge order"
        );
        Ok(dot)
    }

    /// The annotated DOT node of vertex `id`.
    fn vertex_dot_data(
        &self,
        id: VertexId,
        vertex: &DiagramVertex,
        serialized: &DiagramVertexSerde,
    ) -> Result<DotVertexData, DiagramError> {
        let mut data = DotVertexData::empty();
        data.name = Some(format!("v{}", id.0));
        data.add_statement(DotKeys::FEYNKIT_NAME, &vertex.name);
        if let Some(rule) = vertex.interaction {
            data.add_statement(DotKeys::INTERACTION_ID, rule.index());
            data.add_statement(
                DotKeys::INTERACTION,
                &self.model.vertex_rule_by_id(rule)?.name,
            );
        }
        if let Some(interface) = &serialized.num_interface {
            data.add_statement(DotKeys::NUM_INTERFACE, serde_json::to_string(interface)?);
        }
        data.add_statement(DotKeys::NUMERATOR, &serialized.numerator);
        Ok(data)
    }

    /// The annotated DOT statements of `edge`.
    fn edge_dot_data(
        &self,
        edge: &DiagramEdge,
        serialized: &DiagramEdgeSerde,
    ) -> Result<DotEdgeData, DiagramError> {
        let particle = self.model.particle_by_id(edge.particle)?;
        let mut data = DotEdgeData::empty();
        data.add_statement(DotKeys::PARTICLE_ID, edge.particle.index());
        data.add_statement(DotKeys::PDG, particle.pdg_code);
        data.add_statement(DotKeys::PARTICLE, &particle.name);
        if let Some(mass) = &serialized.mass {
            data.add_statement(DotKeys::MASS, mass);
        }
        data.add_statement(DotKeys::DIRECTED, edge.directed);
        data.add_statement(DotKeys::SOURCE_SLOT, edge.source_slot.0);
        data.add_statement(DotKeys::TARGET_SLOT, edge.target_slot.0);
        data.add_statement(DotKeys::EXTERNAL, serde_json::to_string(&edge.external)?);
        data.add_statement(DotKeys::IS_DUMMY, edge.is_dummy);
        data.add_statement(DotKeys::NUMERATOR, &serialized.numerator);
        if let Some(interface) = &serialized.num_interface {
            data.add_statement(DotKeys::NUM_INTERFACE, serde_json::to_string(interface)?);
        }
        Ok(data)
    }

    /// The half-edges of `dot` in its half-edge order, listed as [`Self::half_edges`]
    /// lists those of a diagram. Annotated DOT carries this order in its ports.
    fn dot_half_edges(dot: &DotGraph) -> impl Iterator<Item = DiagramHalfEdge> + '_ {
        dot.iter_hedges().map(|(hedge, _)| DiagramHalfEdge {
            edge: EdgeId(dot[&hedge].0),
            endpoint: match dot.flow(hedge) {
                Flow::Source => DiagramEndpoint::Source,
                Flow::Sink => DiagramEndpoint::Target,
            },
        })
    }

    /// The half-edge order of annotated `dot`, which its half-edge indices (the ports of
    /// the text) carry. A stated [`DotKeys::HALF_EDGE_ORDER`] must state that same order.
    ///
    /// # Errors
    /// Returns [`DiagramError::ContradictoryDotAttribute`] when a stated order differs
    /// from the ports', and [`DiagramError::InvalidDotAttribute`] when it is not a JSON
    /// list of half-edges.
    fn annotated_half_edge_order(dot: &DotGraph) -> Result<Vec<DiagramHalfEdge>, DiagramError> {
        let stated: Option<Vec<DiagramHalfEdge>> = Self::json_attribute(
            &dot.global_data.statements,
            "graph",
            DotKeys::HALF_EDGE_ORDER,
        )?;
        let order = Self::dot_half_edges(dot).collect::<Vec<_>>();
        if stated.is_some_and(|stated| stated != order) {
            return Err(DiagramError::ContradictoryDotAttribute {
                target: "graph".to_owned(),
                attribute: DotKeys::HALF_EDGE_ORDER,
                reason: "the stated half-edge order differs from the order of the ports, \
                         which now carry it"
                    .to_owned(),
            });
        }
        Ok(order)
    }

    /// The annotated DOT text of this diagram: [`Self::to_dot_graph`] written by linnet.
    ///
    /// [`Self::from_dot`] reads it back as this diagram, so writing the result again gives
    /// the same text.
    ///
    /// ```
    /// # use feynkit_graph::{DiagramError, FeynmanDiagram};
    /// # use feynkit_model::Model;
    /// # fn main() -> Result<(), DiagramError> {
    /// let diagram = FeynmanDiagram::from_dot(
    ///     Model::phi3(),
    ///     "digraph { ext [style=invis]; ext -> a [particle=phi]; a -> b [particle=phi]; \
    ///      b -> a [particle=phi]; b -> ext [particle=phi]; }",
    /// )?;
    /// let dot = diagram.to_dot()?;
    /// let restored = FeynmanDiagram::from_dot(diagram.model_arc(), &dot)?;
    /// assert_eq!(restored.to_dot()?, dot);
    /// # Ok(()) }
    /// ```
    ///
    /// # Errors
    /// Returns the errors of [`Self::to_dot_graph`].
    pub fn to_dot(&self) -> Result<String, DiagramError> {
        Ok(self.to_dot_graph()?.debug_dot())
    }

    /// Annotated DOT text of this diagram, reusing repeatable fragment exports across a
    /// batch through `cache`.
    ///
    /// # Errors
    /// Returns the errors of [`Self::to_dot_graph`].
    pub fn to_dot_with(&self, cache: &mut SourceNotationCache) -> Result<String, DiagramError> {
        Ok(self.to_dot_graph_with(cache)?.debug_dot())
    }

    /// Stream the annotated DOT text of this diagram to `writer`, reusing `cache`.
    ///
    /// # Errors
    /// Returns diagram export errors or writer I/O errors.
    pub fn write_dot_with(
        &self,
        writer: &mut impl IoWrite,
        cache: &mut SourceNotationCache,
    ) -> Result<(), DiagramError> {
        self.to_dot_graph_with(cache)?.write_io(writer)?;
        Ok(())
    }

    /// Parse compact model-aware DOT or the stable dialect emitted by [`Self::to_dot`].
    ///
    /// The diagram is as read: the model's Feynman rules do not fill in the fragments a
    /// compact input leaves out (see [`DotDiagram::into_diagram`]). [`DotDiagram::from_dot`]
    /// also returns the input's attributes and explicit factors.
    pub fn from_dot(model: impl Into<Arc<Model>>, input: &str) -> Result<Self, DiagramError> {
        DotDiagram::from_dot(model, input)?.into_diagram()
    }

    /// Parse the stable dialect emitted by [`Self::to_dot`]. All of its factors are explicit.
    fn from_annotated_dot(model: Arc<Model>, parsed: DotGraph) -> Result<DotDiagram, DiagramError> {
        // The full writer states every key read below as required; none has a default,
        // and a key FeynKit could derive must agree with the derived value.
        let statements = &parsed.global_data.statements;
        let graph = "graph";
        let contradiction =
            |target: &str, attribute, reason: String| DiagramError::ContradictoryDotAttribute {
                target: target.to_owned(),
                attribute,
                reason,
            };
        let serialized_fingerprint =
            Self::required_attribute(statements, graph, DotKeys::MODEL_FINGERPRINT)?;
        let actual_fingerprint = model.structure_fingerprint();
        if serialized_fingerprint != &actual_fingerprint.to_string() {
            return Err(DiagramError::DotModelFingerprintMismatch {
                serialized: serialized_fingerprint.clone(),
                actual: actual_fingerprint,
            });
        }
        Self::required_attribute(statements, graph, DotKeys::NUMERATOR)?;
        Self::required_attribute(statements, graph, DotKeys::NUMERATOR_SOURCE)?;
        let numerator = Self::dot_numerator(&model, statements)?.expect("the numerator is stated");
        let expression = |key| {
            let value = Self::required_attribute(statements, graph, key)?.clone();
            Self::parse_expression(Some(&model), key, value)
        };
        let basis: LoopMomentumBasis =
            Self::required_json(statements, graph, DotKeys::LOOP_MOMENTUM_BASIS)?;
        let loop_edges =
            Self::listed_edges(statements, DotKeys::LOOP_MOMENTUM_EDGES)?.ok_or_else(|| {
                DiagramError::MissingDotAttribute {
                    target: graph.to_owned(),
                    attribute: DotKeys::LOOP_MOMENTUM_EDGES,
                }
            })?;
        if !loop_edges
            .iter()
            .map(|&edge| EdgeId(edge))
            .eq(basis.loop_edges.iter().copied())
        {
            return Err(contradiction(
                graph,
                DotKeys::LOOP_MOMENTUM_EDGES,
                format!(
                    "the loop edges of {} are {:?}",
                    DotKeys::LOOP_MOMENTUM_BASIS,
                    basis.loop_edges
                ),
            ));
        }
        let spectator_cuts: Option<Vec<DiagramSpectatorCut>> =
            Self::json_attribute(statements, graph, DotKeys::SPECTATOR_CUTS)?;
        let mut derived_summary = None;
        let mut builder = FeynmanDiagramBuilder::new(
            Arc::clone(&model),
            Self::required_json(statements, graph, DotKeys::FEYNKIT_NAME)?,
        )
        .symmetry_factor(Self::parsed_attribute(
            statements,
            graph,
            DotKeys::SYMMETRY_FACTOR,
        )?)
        .overall_factor(expression(DotKeys::OVERALL_FACTOR)?)
        .numerator_prefactor(Self::ported_expression(
            &model,
            statements,
            expression(DotKeys::NUMERATOR_PREFACTOR)?,
            DotKeys::NUMERATOR_PREFACTOR_INTERFACE,
        )?)
        .projector(Self::ported_expression(
            &model,
            statements,
            expression(DotKeys::PROJECTOR)?,
            DotKeys::PROJECTOR_INTERFACE,
        )?)
        .loop_momentum_basis(basis)
        .cuts(Self::required_json(statements, graph, DotKeys::CUTS)?)
        .topology_threshold_candidates(Self::required_json(
            statements,
            graph,
            DotKeys::TOPOLOGY_THRESHOLD_CANDIDATES,
        )?)
        .spectator_cuts(spectator_cuts.unwrap_or_default());
        match numerator {
            DotNumerator::Explicit(summary) => builder = builder.numerator(summary),
            DotNumerator::Derived(summary) => derived_summary = Some(summary),
        }
        // A vertex or edge numerator with the tensor ports it declares.
        let fragment = |statements: &BTreeMap<String, String>, target: &str, field| {
            let value = Self::required_attribute(statements, target, DotKeys::NUMERATOR)?;
            let expression = Self::parse_expression(Some(&model), field, value.clone())?;
            Self::ported_expression(&model, statements, expression, DotKeys::NUM_INTERFACE)
        };

        let mut node_map = BTreeMap::new();
        for (node, _, data) in parsed.iter_nodes() {
            let target = format!("vertex {}", node.0);
            let statements = &data.statements;
            if statements.contains_key(DotKeys::EXTERNAL_STATE) {
                return Err(DiagramError::Invariant {
                    operation: "reading finalized DOT vertices",
                    message: "external states must be represented by dangling or sewn edges, not vertices".into(),
                });
            }
            let interaction = if statements.contains_key(DotKeys::INTERACTION)
                || statements.contains_key(DotKeys::INTERACTION_ID)
            {
                let rule = model.vertex_rule_id_at(Self::parsed_attribute(
                    statements,
                    &target,
                    DotKeys::INTERACTION_ID,
                )?)?;
                let name = Self::required_attribute(statements, &target, DotKeys::INTERACTION)?;
                let expected = &model.vertex_rule_by_id(rule)?.name;
                if name != expected {
                    return Err(contradiction(
                        &target,
                        DotKeys::INTERACTION,
                        format!("interaction {} is {expected}", rule.index()),
                    ));
                }
                Some(rule)
            } else {
                None
            };
            let vertex = DiagramVertex {
                name: Self::required_attribute(statements, &target, DotKeys::FEYNKIT_NAME)?.clone(),
                interaction,
                numerator: fragment(statements, &target, "vertex numerator")?.into(),
            };
            node_map.insert(node, builder.add_vertex(vertex));
        }

        let externals = parsed
            .iter_edges()
            .map(|(_, edge, data)| {
                let target = format!("edge {}", edge.0);
                Self::required_json::<Option<ExternalLeg>>(
                    &data.data.statements,
                    &target,
                    DotKeys::EXTERNAL,
                )
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut next_external = 0;
        for leg in externals.iter().flatten() {
            let after = (leg.index.checked_add(1))
                .ok_or(DiagramError::DotExternalIndexOverflow(leg.index))?;
            next_external = next_external.max(after);
        }
        for ((pair, edge_id, data), external) in parsed.iter_edges().zip(externals) {
            let target = format!("edge {}", edge_id.0);
            let statements = &data.data.statements;
            let particle = model.particle_id_at(Self::parsed_attribute(
                statements,
                &target,
                DotKeys::PARTICLE_ID,
            )?)?;
            let resolved = model.particle_by_id(particle)?;
            let pdg: i64 = Self::parsed_attribute(statements, &target, DotKeys::PDG)?;
            if pdg != resolved.pdg_code {
                return Err(contradiction(
                    &target,
                    DotKeys::PDG,
                    format!(
                        "particle {} has PDG code {}",
                        resolved.name, resolved.pdg_code
                    ),
                ));
            }
            if Self::required_attribute(statements, &target, DotKeys::PARTICLE)? != &resolved.name {
                return Err(contradiction(
                    &target,
                    DotKeys::PARTICLE,
                    format!("particle {} is {}", particle.index(), resolved.name),
                ));
            }
            let mass = statements
                .get(DotKeys::MASS)
                .map(|value| Self::parse_expression(Some(&model), DotKeys::MASS, value.clone()))
                .transpose()?;
            let mut edge = DiagramEdge {
                external,
                is_dummy: Self::parsed_attribute(statements, &target, DotKeys::IS_DUMMY)?,
                particle,
                mass,
                directed: Self::parsed_attribute(statements, &target, DotKeys::DIRECTED)?,
                numerator: fragment(statements, &target, "edge numerator")?.into(),
                source_slot: VertexSlot(0),
                target_slot: VertexSlot(0),
            };
            let source_slot = VertexSlot(Self::parsed_attribute(
                statements,
                &target,
                DotKeys::SOURCE_SLOT,
            )?);
            let target_slot = VertexSlot(Self::parsed_attribute(
                statements,
                &target,
                DotKeys::TARGET_SLOT,
            )?);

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
        builder.half_edge_order = Some(Self::annotated_half_edge_order(&parsed)?);
        let diagram = builder.build()?;
        if let Some(summary) = derived_summary {
            Self::validate_numerator_summary(diagram.numerator()?, &summary)?;
        }
        diagram.validate()?;
        // The annotated dialect keeps every edge and vertex ID of the finalized diagram.
        // FeynKit consumed its own keys; the application reads the rest.
        let attributes = DotAttributes::unconsumed(&parsed, &DotDiagram::ANNOTATED_KEYS);
        let explicit = ExplicitFactors {
            vertices: diagram.vertices().map(|(id, _)| id).collect(),
            edges: diagram.edges().map(|(id, _, _)| id).collect(),
            projector: true,
            ..ExplicitFactors::default()
        };
        // The annotated dialect is already in the finalized frame.
        let source_map = DiagramSourceMap {
            edges: diagram.edges().map(|(id, ..)| id).collect(),
            vertices: (0..diagram.graph.node_bound())
                .map(|vertex| Some(VertexId(vertex)))
                .collect(),
        };
        Ok(DotDiagram {
            diagram,
            dialect: DotDialect::Annotated,
            attributes,
            explicit,
            numerator: None,
            source_map,
        })
    }

    /// Parse one or more model-aware FeynKit DOT diagrams from a single document.
    ///
    /// Each graph accepts the same compact or annotated dialect as [`Self::from_dot`].
    /// Annotated exports must carry the structure fingerprint of `model`; numeric
    /// parameter values may differ.
    /// This is the canonical
    /// import path for a set of finalized cross-section diagrams because their
    /// typed physical cuts are retained graph by graph.
    pub fn from_dot_set(
        model: impl Into<Arc<Model>>,
        input: &str,
    ) -> Result<Vec<Self>, DiagramError> {
        DotDiagram::from_dot_set(model, input)
            .and_then(|diagrams| diagrams.into_iter().map(DotDiagram::into_diagram).collect())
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

    fn serde_view(&self) -> Result<DiagramSerde, DiagramError> {
        self.serde_view_with(None)
    }

    fn serde_view_with(
        &self,
        mut cache: Option<&mut SourceNotationCache>,
    ) -> Result<DiagramSerde, DiagramError> {
        let mut checked_fragment =
            |tensor: &SymbolicTensor<PartialStructure>| match cache.as_deref_mut() {
                Some(cache) => cache.checked_fragment(tensor),
                None => NumeratorInterface::checked_source(tensor),
            };
        // JSON and annotated DOT share this checked source-artifact boundary.
        let numerator_source = self.numerator_source();
        let edges = self
            .edges()
            .map(|(id, _, edge)| {
                Ok::<_, DiagramError>((EdgeIndex(id.0), checked_fragment(&edge.numerator)?))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let vertices = self
            .vertices()
            .map(|(id, vertex)| {
                Ok::<_, DiagramError>((NodeIndex(id.0), checked_fragment(&vertex.numerator)?))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let source = match numerator_source {
            NumeratorSource::Explicit => NumeratorInterface::checked_source(self.numerator()?)?,
            NumeratorSource::Derived => {
                fn restored(source: &SourceNotation) -> &SymbolicTensor<PartialStructure> {
                    source
                        .reconstructed
                        .as_deref()
                        .expect("checked source admission completed")
                }
                let mut all_fragments_match_live = true;
                for (live, source) in self
                    .edges()
                    .map(|(_, _, edge)| &*edge.numerator)
                    .zip(edges.iter().map(|(_, source)| source))
                    .chain(
                        self.vertices()
                            .map(|(_, vertex)| &*vertex.numerator)
                            .zip(vertices.iter().map(|(_, source)| source)),
                    )
                {
                    if !Self::source_matches_live(live, restored(source))? {
                        all_fragments_match_live = false;
                        break;
                    }
                }

                self.derived_aggregate_source(
                    edges.iter().map(|(edge, source)| (*edge, restored(source))),
                    vertices
                        .iter()
                        .map(|(node, source)| (*node, restored(source))),
                    all_fragments_match_live,
                )?
            }
        };
        let numerator = source.expression;
        let num_interface = source.interface;
        let prefactor_source = checked_fragment(&self.numerator_prefactor)?;
        let projector_source = checked_fragment(&self.projector)?;
        let mut fragment_text = |expression: Atom| match cache.as_deref_mut() {
            Some(cache) => cache.fragment_text(expression),
            None => expression.to_canonical_string(),
        };
        let numerator_prefactor = fragment_text(prefactor_source.expression);
        let numerator_prefactor_interface = prefactor_source
            .interface
            .map(|interface| interface.canonical_port_strings());
        let projector = fragment_text(projector_source.expression);
        let projector_interface = projector_source
            .interface
            .map(|interface| interface.canonical_port_strings());
        Ok(DiagramSerde {
            id: self.id()?,
            model: self.model.fingerprint(),
            name: self.name.clone(),
            vertices: self
                .vertices()
                .zip(vertices)
                .map(|((_, vertex), (_, source))| {
                    let numerator = fragment_text(source.expression);
                    let num_interface = source.interface;
                    DiagramVertexSerde {
                        name: vertex.name.clone(),
                        interaction: vertex.interaction,
                        numerator,
                        num_interface: num_interface
                            .map(|interface| interface.canonical_port_strings()),
                    }
                })
                .collect(),
            edges: self
                .edges()
                .zip(edges)
                .map(|((id, endpoints, edge), (_, source))| {
                    let numerator = fragment_text(source.expression);
                    let num_interface = source.interface;
                    (
                        endpoints,
                        DiagramEdgeSerde {
                            external: edge.external.clone(),
                            is_dummy: edge.is_dummy,
                            orientation: linnet::half_edge::EdgeAccessors::orientation(
                                &*self.graph,
                                EdgeIndex(id.0),
                            ),
                            particle: edge.particle,
                            mass: edge.mass.as_ref().map(AtomCore::to_canonical_string),
                            directed: edge.directed,
                            numerator,
                            num_interface: num_interface
                                .map(|interface| interface.canonical_port_strings()),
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
            numerator_source,
            num_interface: num_interface.map(|interface| interface.canonical_port_strings()),
            numerator_prefactor,
            numerator_prefactor_interface,
            projector,
            projector_interface,
            loop_momentum_basis: self.loop_momentum_basis().clone(),
            cuts: self.cuts.clone(),
            topology_threshold_candidates: self.topology_threshold_candidates.clone(),
            spectator_cuts: self.spectator_cuts.clone(),
        })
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
        let numerator_source = data.numerator_source;
        let summary = NumeratorInterface::admit(
            Self::parse_expression(Some(&model), "numerator", data.numerator)?,
            parse_interface(data.num_interface)?,
        )?;
        let mut derived_summary = None;
        let mut builder = FeynmanDiagramBuilder::new(Arc::clone(&model), data.name)
            .symmetry_factor(data.symmetry_factor)
            .overall_factor(Self::parse_expression(
                Some(&model),
                "overall factor",
                data.overall_factor,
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
        match numerator_source {
            NumeratorSource::Explicit => builder = builder.numerator(summary),
            NumeratorSource::Derived => derived_summary = Some(summary),
        }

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
                )?
                .into(),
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
                    mass: edge
                        .mass
                        .map(|mass| Self::parse_expression(Some(&model), "edge mass", mass))
                        .transpose()?,
                    directed: edge.directed,
                    numerator: NumeratorInterface::admit(
                        Self::parse_expression(Some(&model), "edge numerator", edge.numerator)?,
                        parse_interface(edge.num_interface)?,
                    )?
                    .into(),
                    source_slot: edge.source_slot,
                    target_slot: edge.target_slot,
                },
                edge.source_slot,
                edge.target_slot,
            )?;
        }
        let diagram = builder.build()?;
        let actual = diagram.id()?;
        if actual != serialized_id {
            return Err(DiagramError::DiagramIdMismatch {
                serialized: serialized_id,
                actual,
            });
        }
        if let Some(summary) = derived_summary {
            Self::validate_numerator_summary(diagram.numerator()?, &summary)?;
        }
        diagram.validate()?;
        Ok(diagram)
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
    name: Option<String>,
    vertices: Vec<DiagramVertex>,
    /// Generated external legs, by their provisional dangling edge.
    generation_externals: BTreeMap<EdgeId, ExternalLeg>,
    edges: Vec<(EdgeEndpoints, DiagramEdge)>,
    half_edge_order: Option<Vec<DiagramHalfEdge>>,
    edge_orientations: Option<Vec<Orientation>>,
    symmetry_factor: u128,
    overall_factor: Atom,
    numerator: Option<SymbolicTensor<PartialStructure>>,
    numerator_prefactor: SymbolicTensor<PartialStructure>,
    projector: SymbolicTensor<PartialStructure>,
    loop_momentum_basis: Option<LoopMomentumBasis>,
    canonical_loop_momentum_basis: bool,
    canonical_routing_cache: Option<Arc<routing::CanonicalRoutingCache>>,
    cuts: Vec<DiagramCut>,
    topology_threshold_candidates: Vec<DiagramThresholdCandidate>,
    spectator_cuts: Vec<DiagramSpectatorCut>,
}

impl FeynmanDiagram {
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
            // A cut separates vertices, so it crosses every edge joining a near vertex to a
            // far vertex. The canonical form encodes exactly these vertex sets, which therefore
            // determine the crossed edges.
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
}

impl FeynmanDiagramBuilder {
    /// Start a diagram with an optional display name; `None` requests no name.
    pub fn new(model: impl Into<Arc<Model>>, name: Option<String>) -> Self {
        Self {
            model: model.into(),
            name,
            vertices: Vec::new(),
            generation_externals: BTreeMap::new(),
            edges: Vec::new(),
            half_edge_order: None,
            edge_orientations: None,
            symmetry_factor: 1,
            overall_factor: Atom::one(),
            numerator: None,
            numerator_prefactor: (**ONE).clone(),
            projector: (**ONE).clone(),
            loop_momentum_basis: None,
            canonical_loop_momentum_basis: false,
            canonical_routing_cache: None,
            cuts: Vec::new(),
            topology_threshold_candidates: Vec::new(),
            spectator_cuts: Vec::new(),
        }
    }

    /// Record the raw automorphism order as diagnostic provenance.
    ///
    /// The builder does not fold it into the authoritative `overall_factor`.
    pub fn symmetry_factor(mut self, symmetry_factor: u128) -> Self {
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

    /// Reuse canonical amplitude routing across decorations in this request.
    /// This preserves the edge and half-edge frame chosen during finalization.
    pub fn canonical_routing_cache(mut self, cache: Arc<routing::CanonicalRoutingCache>) -> Self {
        self.canonical_routing_cache = Some(cache);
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

    /// Attach a generated external leg to `vertex` as a dangling edge whose end at `vertex`
    /// has `flow` and `slot`.
    ///
    /// Finalization orders the generated legs by connection, sews the incoming and outgoing
    /// copies of each cross-section initial state, and orients every leg along its process
    /// flow (conjugating the particle of a reversed directed leg). Expression indices of the
    /// leg refer to the provisional edge. Every other edge of a diagram with generated legs
    /// must be attached at both ends and carry no leg.
    pub fn add_generation_external(
        &mut self,
        vertex: VertexId,
        flow: Flow,
        edge: DiagramEdge,
        slot: VertexSlot,
        leg: ExternalLeg,
    ) -> Result<EdgeId, DiagramError> {
        let (source, target, source_slot, target_slot) = match flow {
            Flow::Source => (Some(vertex), None, slot, VertexSlot(0)),
            Flow::Sink => (None, Some(vertex), VertexSlot(0), slot),
        };
        let id = self.add_edge_with_slots(source, target, edge, source_slot, target_slot)?;
        self.generation_externals.insert(id, leg);
        Ok(id)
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

    /// Finalize geometry while retaining the transport for deferred symbolic payloads.
    ///
    /// # Errors
    /// Returns an error if the builder has invalid geometry, slots, external states, cuts,
    /// tensor interfaces or loop-momentum routing.
    ///
    /// ```no_run
    /// # use feynkit_graph::{DiagramError, FeynmanDiagramBuilder, NumeratorInterface};
    /// # use symbolica::atom::Atom;
    /// # fn example(builder: FeynmanDiagramBuilder, prefactor: Atom) -> Result<(), DiagramError> {
    /// let (geometry, frame) = builder.build_with_finalization_map()?;
    /// let tensor = NumeratorInterface::admit(prefactor, None)?;
    /// let diagram = geometry.with_numerator_prefactor(frame.transport_tensor(&tensor)?);
    /// # Ok(()) }
    /// ```
    pub fn build_with_finalization_map(
        self,
    ) -> Result<(FeynmanDiagram, DiagramFinalizationMap), DiagramError> {
        self.finalize().map(|output| (output.diagram, output.frame))
    }

    pub fn build(self) -> Result<FeynmanDiagram, DiagramError> {
        self.finalize().map(|output| output.diagram)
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
    use feynkit_kinematics::SignOrZero;
    use feynkit_kinematics::symbols as kinematics_symbols;
    use feynkit_model::{ComplexValue, ParameterCard};
    use idenso::color_cas;
    use idenso::representations::{ColorAdjoint, ColorFundamental};
    use idenso::tensor::SymbolicNetParse;
    use linnet::half_edge::remap::HedgeRemap;
    use linnet::half_edge::subgraph::{InternalSubGraph, ModifySubSet};
    use linnet::permutation::Permutation;
    use serde_json::json;
    use spenso::network::library::symbolic::ETS;
    use spenso::network::parsing::ParseSettings as TensorParseSettings;
    use spenso::network::tags::SPENSO_TAG;
    use spenso::structure::abstract_index::AbstractIndex;
    use spenso::structure::dimension::Dimension;
    use spenso::structure::representation::{Euclidean, Representation};
    use spenso::{mink, tensor_symbol};
    use std::iter;
    use std::slice;
    use std::sync::Arc;
    use symbolica::atom::AtomView;
    use symbolica::parser::ParseSettings;
    use symbolica::{function, symbol};

    const PHI3: &str = r#"{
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
    }"#;

    pub(crate) fn scalar_model() -> Arc<Model> {
        Arc::new(Model::from_json(PHI3).unwrap())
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
        assert_eq!(diagram.numerator().unwrap().expression(), &Atom::num(6));
        assert_eq!(diagram.numerator_prefactor().expression(), &Atom::num(5));
        assert_eq!(diagram.loop_momentum_basis().loop_edges, vec![EdgeId(3)]);
        // `a` gives its numerator without naming an interaction, so it records none; the
        // others take the interaction their particles match.
        assert_eq!(
            diagram
                .vertices()
                .map(|(_, vertex)| (vertex.name.as_str(), vertex.interaction.is_some()))
                .collect::<BTreeMap<_, _>>(),
            BTreeMap::from([("a", false), ("b", true), ("c", true)])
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
        // Without a final state every separating cut is physical; here there is one.
        let all_cuts = FeynmanDiagram::from_dot(
            model.clone(),
            &dot.replace("graph [final_state=\"phi,phi\"];", ""),
        )
        .unwrap();
        assert_eq!(all_cuts.cuts(), diagram.cuts());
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
            // Loop slots must be contiguous from zero and form a basis.
            r#"digraph { ext [style=invis]; ext -> a [particle="phi"]; a -> b [particle="phi", lmb_id=1]; a -> b [particle="phi"]; b -> ext [particle="phi"]; }"#,
            r#"digraph { ext [style=invis]; ext -> a [particle="phi"]; a -> b [particle="phi", lmb_id=0]; a -> b [particle="phi", lmb_id=1]; b -> ext [particle="phi"]; }"#,
        ] {
            assert!(
                FeynmanDiagram::from_dot(model.clone(), dot).is_err(),
                "{dot}"
            );
        }
    }

    #[test]
    fn compact_dot_rejects_mass_only_edges_including_defaults() {
        for dot in [
            "digraph { a -> b [mass=1]; }",
            "digraph { edge [mass=1]; a -> b; }",
        ] {
            let error = FeynmanDiagram::from_dot(scalar_model(), dot).unwrap_err();
            assert!(matches!(
                &error,
                DiagramError::InvalidDotAttribute {
                    attribute: "mass",
                    ..
                }
            ));
            let message = error.to_string();
            assert!(
                message.contains("mass-only edges are unsupported"),
                "{message}"
            );
            assert!(message.contains("`particle` or `pdg`"), "{message}");
        }
        assert!(matches!(
            FeynmanDiagram::from_dot(scalar_model(), "digraph { a -> b; }"),
            Err(DiagramError::MissingDotAttribute {
                attribute: "particle or pdg",
                ..
            })
        ));
    }

    #[test]
    fn compact_dot_keeps_mass_metadata_with_explicit_particle_or_pdg() {
        let model = scalar_model();
        let baseline = FeynmanDiagram::from_dot(
            model.clone(),
            r#"digraph mass_metadata {
            edge [particle="phi"]; ext [style=invis]; ext -> a; a -> ext; a -> ext;
        }"#,
        )
        .unwrap();
        for identifier in [r#"particle="phi""#, "pdg=25"] {
            for (defaults, local) in [("edge [mass=123];", ""), ("", ", mass=123")] {
                let input = format!(
                    "digraph mass_metadata {{ {defaults} ext [style=invis]; ext -> a [{identifier}{local}]; a -> ext [{identifier}]; a -> ext [{identifier}]; }}"
                );
                let imported = DotDiagram::from_dot(model.clone(), &input).unwrap();
                imported.diagram.validate().unwrap();
                let incoming = imported
                    .diagram
                    .edges()
                    .filter_map(|(id, _, edge)| {
                        edge.external
                            .as_ref()
                            .is_some_and(|leg| leg.state == ExternalState::Incoming)
                            .then_some(id)
                    })
                    .collect::<Vec<_>>();
                assert_eq!(incoming.len(), 1);
                assert_eq!(imported.attributes.edges[incoming[0].0]["mass"], "123");
                assert_eq!(
                    imported
                        .diagram
                        .edges()
                        .find(|(id, ..)| *id == incoming[0])
                        .unwrap()
                        .2
                        .mass,
                    Some(Atom::num(123))
                );
                let without_mass = imported
                    .diagram
                    .map_data(
                        |_, vertex| vertex.clone(),
                        |_, _, edge| {
                            let mut cleared = edge.clone();
                            cleared.mass = None;
                            cleared
                        },
                    )
                    .unwrap();
                assert_eq!(without_mass.to_json().unwrap(), baseline.to_json().unwrap());
            }
        }
    }

    #[test]
    fn compact_dot_records_attributes_and_explicit_factors() {
        let model = scalar_model();
        let triangle = |leg: &str| {
            DotDiagram::from_dot(
                Arc::clone(&model),
                &format!(
                    r#"digraph triangle {{
                        graph [num="5", tool="x"];
                        ext [style=invis];
                        a [num="2", tag=left];
                        ext -> a:4 [id=0, particle="phi"];
                        b -> ext [id=1, particle="phi"{leg}];
                        c -> ext [id=2, particle="phi"];
                        a -> b [id=3, particle="phi", num="3", lmb_id=0, label=q];
                        b -> c [id=4, particle="phi"];
                        c -> a [id=5, particle="phi"];
                    }}"#
                ),
            )
        };
        // External legs carry no numerator fragment: a leg `num` other than one, or a leg
        // `num_interface` with ports, is refused.
        for (leg, key) in [
            (r#", num="7""#, DotKeys::NUM),
            (r#", num_interface="[\"x\"]""#, DotKeys::NUM_INTERFACE),
        ] {
            assert!(matches!(
                triangle(leg),
                Err(DiagramError::InvalidDotAttribute { attribute, .. }) if attribute == key
            ));
        }
        let dot = triangle(r#", num="1", num_interface="[]""#).unwrap();
        assert_eq!(dot.explicit.vertices, BTreeSet::from([VertexId(0)]));
        assert_eq!(dot.explicit.edges, BTreeSet::from([EdgeId(3)]));
        assert!(!dot.explicit.projector);
        assert_eq!(dot.attributes.graph["tool"], "x");
        assert_eq!(dot.attributes.vertices[0]["tag"], "left");
        assert_eq!(dot.attributes.edges[3]["label"], "q");
        assert_eq!(dot.diagram.numerator().unwrap().expression(), &Atom::num(6));
        assert_eq!(
            dot.diagram.numerator_prefactor().expression(),
            &Atom::num(5)
        );
    }

    #[test]
    fn compact_dot_sewn_initial_state_takes_the_incoming_leg_attributes() {
        let dot = DotDiagram::from_dot(
            scalar_model(),
            r#"digraph bubble {
                ext [style=invis];
                b -> ext [particle="phi", is_cut=0, name=out, mass=7, tag=out];
                ext -> a [particle="phi", is_cut=0, name=in, colour=red];
                a -> b [particle="phi"];
                b -> a [particle="phi"];
            }"#,
        )
        .unwrap();
        let (sewn, _, data) = dot.diagram.edges().next().unwrap();
        assert!(data.external.is_some());
        let attributes = &dot.attributes.edges[sewn.0];
        assert_eq!(attributes["name"], "in");
        assert_eq!(attributes["colour"], "red");
        // The outgoing leg completes what the incoming one leaves out.
        assert_eq!(attributes["mass"], "7");
        assert_eq!(attributes["tag"], "out");
        // So does it complete the typed mass override, which the incoming leg's precedes.
        assert_eq!(data.mass, Some(Atom::num(7)));
        let both = DotDiagram::from_dot(
            scalar_model(),
            r#"digraph bubble {
                ext [style=invis];
                b -> ext [particle="phi", is_cut=0, mass=7];
                ext -> a [particle="phi", is_cut=0, mass=5];
                a -> b [particle="phi"];
                b -> a [particle="phi"];
            }"#,
        )
        .unwrap();
        let (sewn, _, data) = both.diagram.edges().next().unwrap();
        assert_eq!(data.mass, Some(Atom::num(5)));
        assert_eq!(both.attributes.edges[sewn.0]["mass"], "5");
    }

    #[test]
    fn compact_dot_short_export_states_recorded_empty_edge_interfaces() {
        let input = |interface: &str| {
            format!(
                r#"digraph bubble {{
                    ext [style=invis];
                    ext -> a [particle="phi"];
                    a -> b [particle="phi", num="2"{interface}];
                    a -> b [particle="phi"];
                    b -> ext [particle="phi"];
                }}"#
            )
        };
        let stated =
            DotDiagram::from_dot(scalar_model(), &input(r#", num_interface="[]""#)).unwrap();
        let unstated = DotDiagram::from_dot(scalar_model(), &input("")).unwrap();
        assert_eq!(stated.explicit.edges, unstated.explicit.edges);
        assert_eq!(
            stated.explicit.stated_edge_interfaces,
            stated.explicit.edges
        );
        assert!(unstated.explicit.stated_edge_interfaces.is_empty());
        for (dot, count) in [(stated, 1), (unstated, 0)] {
            let short = dot
                .diagram
                .to_compact_dot_graph(&dot.explicit)
                .unwrap()
                .debug_dot();
            assert_eq!(
                short.matches(r#"num_interface="[]""#).count(),
                count,
                "{short}"
            );
            let reread = DotDiagram::from_dot(scalar_model(), &short).unwrap();
            assert_eq!(reread.explicit, dot.explicit);
            assert_eq!(
                reread.diagram.to_dot().unwrap(),
                dot.diagram.to_dot().unwrap()
            );
        }
    }

    #[test]
    fn compact_dot_rejects_particle_indices_without_a_model_fingerprint() {
        // Earlier GammaLoop exports named particles by model index.
        assert!(matches!(
            FeynmanDiagram::from_dot(
                scalar_model(),
                r#"digraph { ext [style=invis]; ext -> a [particle_id=0]; a -> ext [particle_id=0]; a -> ext [particle_id=0]; }"#,
            ),
            Err(DiagramError::InvalidDotAttribute {
                attribute: "particle_id",
                ..
            })
        ));
    }

    #[test]
    fn compact_dot_cut_internal_edge_is_a_sewn_initial_state() {
        let model = scalar_model();
        let split = FeynmanDiagram::from_dot(
            model.clone(),
            r#"digraph bubble {
                ext [style=invis];
                ext -> a [id=0, particle="phi", is_cut=3];
                b -> ext [id=1, particle="phi", is_cut=3];
                a -> b [id=2, particle="phi", lmb_id=0];
                b -> a [id=3, particle="phi"];
            }"#,
        )
        .unwrap();
        // The sewn form keeps its DOT edge and half-edge indices, here those that
        // sewing gives the split form.
        let parsed: DotGraph = DotGraph::from_string(
            r#"digraph bubble {
                b:5 -> a:0 [id=0, particle="phi", is_cut=3];
                a:1 -> b:2 [id=1, particle="phi", lmb_id=0];
                b:3 -> a:4 [id=2, particle="phi"];
            }"#,
        )
        .unwrap();
        let internal = FeynmanDiagram::from_compact_dot(model, parsed.clone()).unwrap();
        assert_eq!(
            internal.source_map.edges(),
            [EdgeId(0), EdgeId(1), EdgeId(2)]
        );
        assert!(
            internal
                .diagram
                .half_edges()
                .eq(parsed.iter_hedges().map(|(hedge, _)| DiagramHalfEdge {
                    edge: EdgeId(parsed[&hedge].0),
                    endpoint: match parsed.flow(hedge) {
                        Flow::Source => DiagramEndpoint::Source,
                        Flow::Sink => DiagramEndpoint::Target,
                    },
                }))
        );
        assert_eq!(
            internal.diagram.to_json().unwrap(),
            split.to_json().unwrap()
        );
    }

    #[test]
    fn compact_dot_selects_cuts_by_final_state_or_keeps_them_all() {
        let model = scalar_model();
        let dot = |final_state: &str| {
            format!(
                r#"digraph two_loop {{
                    {final_state}
                    ext [style=invis];
                    ext -> a [particle="phi", is_cut=0];
                    d -> ext [particle="phi", is_cut=0];
                    a -> b [particle="phi"];
                    a -> c [particle="phi"];
                    b -> c [particle="phi"];
                    b -> d [particle="phi"];
                    c -> d [particle="phi"];
                }}"#
            )
        };
        let cuts = |final_state: &str| {
            FeynmanDiagram::from_dot(model.clone(), &dot(final_state))
                .unwrap()
                .cuts()
                .iter()
                .map(|cut| cut.cut.len())
                .collect::<Vec<_>>()
        };
        let mut all = cuts("");
        all.sort();
        assert_eq!(all, [2, 2, 3, 3]);
        assert_eq!(cuts(r#"graph [final_state="phi,phi"];"#), [2, 2]);
        assert_eq!(cuts(r#"graph [final_state="phi,phi,phi"];"#), [3, 3]);
        assert!(
            FeynmanDiagram::from_dot(model, &dot(r#"graph [final_state="phi,phi,phi,phi"];"#))
                .is_err()
        );
    }

    #[test]
    fn compact_dot_transports_cross_section_expressions_to_the_sewn_frame() {
        let model = scalar_model();
        let diagram = FeynmanDiagram::from_dot(
            model,
            r#"digraph bubble {
                graph [projector="hedge(1)", overall_factor="edge(3)"];
                ext [style=invis];
                a [num="hedge(0)*hedge(2)"];
                ext -> a:0 [id=0, particle="phi", is_cut=0];
                b:1 -> ext [id=1, particle="phi", is_cut=0];
                a:2 -> b:3 [id=2, particle="phi", lmb_id=0];
                a:4 -> b:5 [id=3, particle="phi", num="Q(eid,spenso::mink(4,1))*source"];
            }"#,
        )
        .unwrap();
        diagram.validate().unwrap();
        // The legs sew into edge 0; the internal edges follow in DOT order.
        let hedge = |edge, endpoint| {
            diagram
                .half_edge_id(DiagramHalfEdge {
                    edge: EdgeId(edge),
                    endpoint,
                })
                .unwrap()
                .0
        };
        let index = |hedge: usize| symbols::hedge_index().call((hedge,));
        let (_, vertex) = diagram.vertices().next().unwrap();
        assert_eq!(
            NumeratorInterface::export(&vertex.numerator).0,
            index(hedge(0, DiagramEndpoint::Target)) * index(hedge(1, DiagramEndpoint::Source))
        );
        let (_, _, edge) = diagram.edges().nth(2).unwrap();
        let momentum = kinematics_symbols::momentum()
            .call((2, Minkowski {}.new_rep(4).to_symbolic([Atom::num(1)])));
        assert_eq!(
            NumeratorInterface::export(&edge.numerator).0,
            momentum * Atom::num(hedge(2, DiagramEndpoint::Source) as i64)
        );
        assert_eq!(
            NumeratorInterface::export(diagram.projector()).0,
            index(hedge(0, DiagramEndpoint::Source))
        );
        assert_eq!(diagram.overall_factor(), &symbols::edge_index().call((2,)));
    }

    #[test]
    fn compact_dot_resolves_unqualified_heads_and_edge_shorthand() {
        let model = scalar_model();
        let diagram = FeynmanDiagram::from_dot(
            model,
            r#"digraph bubble {
                ext [style=invis];
                a [num="hedge(1)*Q(2,spenso::mink(4,1))"];
                ext -> a:0 [id=0, particle="phi"];
                b:1 -> ext [id=1, particle="phi"];
                a:2 -> b:3 [id=2, particle="phi", lmb_id=0, num="eid*source(1)*sink(0)*eid(2)"];
                a:4 -> b:5 [id=3, particle="phi"];
            }"#,
        )
        .unwrap();
        let (_, vertex) = diagram.vertices().next().unwrap();
        let momentum = kinematics_symbols::momentum()
            .call((2, Minkowski {}.new_rep(4).to_symbolic([Atom::num(1)])));
        assert_eq!(
            NumeratorInterface::export(&vertex.numerator).0,
            symbols::hedge_index().call((1,)) * momentum
        );
        let (_, _, edge) = diagram.edges().nth(2).unwrap();
        assert_eq!(
            NumeratorInterface::export(&edge.numerator).0,
            Atom::num(2)
                * symbols::hedge_index().call((2, 1))
                * symbols::hedge_index().call((3,))
                * symbols::edge_index().call((2, 2))
        );
    }

    #[test]
    fn compact_dot_dummy_edges_and_vertices_without_interactions() {
        let model = scalar_model();
        let dot = DotDiagram::from_dot(
            model.clone(),
            r#"digraph dummy {
                ext [style=invis];
                c [num="4"];
                ext -> a [particle="phi"];
                ext -> a [particle="phi", is_dummy=true];
                a -> b [particle="phi", lmb_id=0];
                a -> c [particle="phi"];
                c -> b [particle="phi"];
                b -> ext [particle="phi"];
            }"#,
        )
        .unwrap();
        let diagram = &dot.diagram;
        diagram.validate().unwrap();
        let rule = model.vertex_rule_id("V_1").unwrap();
        let interactions = diagram
            .vertices()
            .map(|(_, vertex)| (vertex.name.as_str(), vertex.interaction))
            .collect::<BTreeMap<_, _>>();
        // `c` joins two lines: no interaction, so its numerator must be given.
        assert_eq!(
            interactions,
            BTreeMap::from([("a", Some(rule)), ("b", Some(rule)), ("c", None)])
        );
        let (dummy_id, dummy_ends, dummy) =
            diagram.edges().find(|(_, _, edge)| edge.is_dummy).unwrap();
        assert!(dummy.external.is_none());
        assert_eq!(dummy.target_slot(), VertexSlot(3));
        let (leg_id, _, leg) = diagram
            .edges()
            .find(|(_, ends, edge)| ends.target == dummy_ends.target && edge.external.is_some())
            .unwrap();
        // Contiguous slots alone do not suffice: a dummy cannot displace a rule leg.
        let misplaced = reslotted(
            diagram,
            &[
                (dummy_id.0, dummy.source_slot(), leg.target_slot()),
                (leg_id.0, leg.source_slot(), dummy.target_slot()),
            ],
        );
        assert!(matches!(
            misplaced.validate(),
            Err(DiagramError::InteractionSignatureMismatch { vertex, actual, .. })
                if Some(VertexId(vertex)) == dummy_ends.target && actual.is_empty()
        ));
        assert!(
            FeynmanDiagram::from_dot(model, &diagram_without(r#"c [num="4"];"#)).is_err(),
            "a vertex without interaction needs a numerator"
        );

        fn diagram_without(statement: &str) -> String {
            r#"digraph dummy {
                ext [style=invis];
                c [num="4"];
                ext -> a [particle="phi"];
                a -> b [particle="phi", lmb_id=0];
                a -> c [particle="phi"];
                c -> b [particle="phi"];
                b -> ext [particle="phi"];
            }"#
            .replace(statement, "")
        }
    }

    #[test]
    fn compact_dot_checks_only_explicit_edge_directions() {
        let model = scalar_model();
        let bubble = |direction: &str| {
            format!(
                r#"digraph bubble {{
                    ext [style=invis];
                    {direction}
                    ext -> a [particle="phi"];
                    a -> b [particle="phi"];
                    a -> b [particle="phi"];
                    b -> ext [particle="phi"];
                }}"#
            )
        };
        assert!(FeynmanDiagram::from_dot(model.clone(), &bubble("edge [dir=forward];")).is_ok());
        assert!(
            FeynmanDiagram::from_dot(
                model,
                &bubble("").replace(
                    r#"a -> b [particle="phi"];"#,
                    r#"a -> b [particle="phi", dir=forward];"#
                )
            )
            .is_err()
        );
    }

    #[test]
    fn compact_dot_int_id_selects_among_matching_interactions() {
        let model = Arc::new(
            Model::from_json(&PHI3.replace(
                r#""vertex_rules":["#,
                r#""vertex_rules":[{"name":"V_2","particles":["phi","phi","phi"],"color_structures":["1"],"lorentz_structures":["L1"],"couplings":[[null]]},"#,
            ))
            .unwrap(),
        );
        let bubble = |rule: &str| {
            format!(
                r#"digraph bubble {{
                    ext [style=invis];
                    node [{rule}];
                    ext -> a [particle="phi"];
                    a -> b [particle="phi"];
                    a -> b [particle="phi"];
                    b -> ext [particle="phi"];
                }}"#
            )
        };
        let diagram = FeynmanDiagram::from_dot(model.clone(), &bubble("int_id=V_1")).unwrap();
        let rule = model.vertex_rule_id("V_1").unwrap();
        assert!(
            diagram
                .vertices()
                .all(|(_, vertex)| vertex.interaction == Some(rule))
        );
        for ambiguous_or_unknown in ["", "int_id=V_3"] {
            assert!(
                FeynmanDiagram::from_dot(model.clone(), &bubble(ambiguous_or_unknown)).is_err(),
                "{ambiguous_or_unknown}"
            );
        }
    }

    #[test]
    fn compact_dot_without_loop_slots_routes_canonically() {
        let model = scalar_model();
        let diagram = FeynmanDiagram::from_dot(
            model,
            r#"digraph bubble {
                ext [style=invis];
                ext -> a [particle="phi", is_cut=0];
                b -> ext [particle="phi", is_cut=0];
                a -> b [particle="phi"];
                b -> a [particle="phi"];
            }"#,
        )
        .unwrap();
        let canonical = diagram
            .clone()
            .with_canonical_loop_momentum_basis()
            .unwrap();
        assert_eq!(
            diagram.loop_momentum_basis(),
            canonical.loop_momentum_basis()
        );
    }

    #[test]
    fn annotated_vertex_keys_are_honoured_in_compact_dot() {
        let model = scalar_model();
        let input = r#"digraph sunset {
            a [ATTRIBUTES];
            a -> b [particle="phi"];
            a -> b [particle="phi"];
            a -> b [particle="phi"];
        }"#;
        let import = |attributes: &str| {
            let input = input.replace("ATTRIBUTES", attributes);
            let set =
                FeynmanDiagram::from_dot_set(model.clone(), &input).map(|mut set| set.remove(0));
            let single = FeynmanDiagram::from_dot(model.clone(), &input);
            if let (Ok(set), Ok(single)) = (&set, &single) {
                assert_eq!(set.to_json().unwrap(), single.to_json().unwrap());
            }
            single
        };
        let vertex_a = |diagram: &FeynmanDiagram| diagram.vertex(VertexId(0)).unwrap().clone();
        let rule = model.vertex_rule_id("V_1").unwrap();
        // A vertex `numerator` is the vertex's numerator, like `num`.
        let numerator = import(r#"numerator="2""#).unwrap();
        assert_eq!(numerator.numerator().unwrap().expression(), &Atom::num(2));
        // As for `num`, the interaction is then recorded only when the vertex names it,
        // by `int_id`, `interaction` or `interaction_id`.
        assert_eq!(vertex_a(&numerator).interaction, None);
        for named in [
            r#"int_id="V_1""#,
            r#"interaction="V_1""#,
            "interaction_id=0",
        ] {
            let diagram = import(&format!(r#"numerator="2", {named}"#)).unwrap();
            assert_eq!(vertex_a(&diagram).interaction, Some(rule));
        }
        assert_eq!(
            vertex_a(&import(r#"feynkit_name="native-vertex""#).unwrap()).name,
            "native-vertex"
        );
        // Values that contradict the graph or each other are errors naming their key.
        for (attributes, key) in [
            ("interaction_id=9999", "interaction_id"),
            (r#"int_id="V_1", interaction_id=7"#, "interaction_id"),
            (r#"num="3", numerator="2""#, "numerator"),
            (r#"external_state="incoming""#, "external_state"),
            ("external_index=0", "external_index"),
            ("external_connection=3", "external_connection"),
        ] {
            match import(attributes) {
                Err(DiagramError::InvalidDotAttribute { attribute, .. }) if attribute == key => {}
                other => panic!("{attributes}: expected an error naming {key}, got {other:?}"),
            }
        }
    }

    #[test]
    fn annotated_dot_without_its_fingerprint_reads_as_compact() {
        let model = scalar_model();
        let amplitude = FeynmanDiagram::from_dot(model.clone(), r#"digraph { ext [style=invis]; ext -> a [particle="phi"]; a -> ext [particle="phi"]; a -> ext [particle="phi"]; }"#).unwrap();
        // Every key of the annotated export, including cuts, threshold candidates,
        // spectator cuts, sewn legs without `is_cut`, slots and the loop basis, is read
        // as an explicit value of the compact dialect.
        for diagram in [
            amplitude,
            cut_scalar_bubble(),
            selection_only_scalar_bubble(),
        ] {
            let mut dot = diagram.to_dot_graph().unwrap();
            dot.global_data
                .statements
                .remove(DotKeys::MODEL_FINGERPRINT)
                .unwrap();
            let restored = DotDiagram::from_dot_graph(model.clone(), dot).unwrap();
            assert_eq!(restored.dialect, DotDialect::Compact);
            assert_eq!(
                restored.diagram.to_json().unwrap(),
                diagram.to_json().unwrap()
            );
        }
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

    pub(crate) fn one_loop() -> FeynmanDiagram {
        one_loop_in(scalar_model())
    }

    /// The scalar bubble of [`one_loop`] in `model`, a variant of the scalar model: its first
    /// vertex rule and particle.
    pub(crate) fn one_loop_in(model: Arc<Model>) -> FeynmanDiagram {
        let rule = model.vertex_rule_id_at(0).unwrap();
        let particle = model.particle_id_at(0).unwrap();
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

    /// A twelve-point scalar ring with an external leg at every vertex. Vertex `i` is
    /// named `n{11 - i}`, so neither the vertex names nor the DOT node names `v{i}` sort
    /// in index order. `half_edge_order` replaces the order of the half-edges as added.
    fn twelve_point_ring(half_edge_order: Option<Vec<DiagramHalfEdge>>) -> FeynmanDiagram {
        let model = scalar_model();
        let rule = model.vertex_rule_id_at(0).unwrap();
        let particle = model.particle_id_at(0).unwrap();
        let mut builder = FeynmanDiagram::builder(Arc::clone(&model), "ring");
        let vertices = (0..12)
            .map(|index| {
                builder.add_vertex(DiagramVertex::interaction(format!("n{}", 11 - index), rule))
            })
            .collect::<Vec<_>>();
        for (index, &vertex) in vertices.iter().enumerate() {
            let name = format!("p{index}");
            if index % 2 == 0 {
                let leg = external_edge(particle, &name, index, ExternalState::Incoming);
                builder.add_edge(None, vertex, leg).unwrap();
            } else {
                let leg = external_edge(particle, &name, index, ExternalState::Outgoing);
                builder.add_edge(vertex, None, leg).unwrap();
            }
        }
        for (index, &vertex) in vertices.iter().enumerate() {
            let next = vertices[(index + 1) % vertices.len()];
            builder
                .add_edge(vertex, next, DiagramEdge::new(particle, false))
                .unwrap();
        }
        match half_edge_order {
            Some(order) => builder.half_edge_order(order),
            None => builder,
        }
        .build()
        .unwrap()
    }

    /// Annotated DOT keeps the diagram's vertex, edge and half-edge indices through
    /// linnet, so it reads back as the same diagram without a `half_edge_order` key,
    /// even when names sort unlike indices and half-edges are not in insertion order.
    #[test]
    fn annotated_dot_round_trips_the_diagram_frame() {
        let mut order = twelve_point_ring(None).half_edges().collect::<Vec<_>>();
        order.reverse();
        let diagram = twelve_point_ring(Some(order.clone()));
        assert_eq!(diagram.half_edges().collect::<Vec<_>>(), order);

        let graph = diagram.to_dot_graph().unwrap();
        for (node, _, data) in graph.iter_nodes() {
            assert_eq!(data.name, Some(format!("v{}", node.0)));
            assert_eq!(
                data.statements[DotKeys::FEYNKIT_NAME],
                format!("n{}", 11 - node.0)
            );
        }
        for (_, edge, data) in graph.iter_edges() {
            let (_, _, expected) = diagram.edges().nth(edge.0).unwrap();
            assert_eq!(
                data.data.statements[DotKeys::EXTERNAL],
                serde_json::to_string(&expected.external).unwrap()
            );
        }

        let dot = diagram.to_dot().unwrap();
        let restored = FeynmanDiagram::from_dot(diagram.model_arc(), &dot).unwrap();
        assert_eq!(restored.half_edges().collect::<Vec<_>>(), order);
        assert_eq!(restored.to_json().unwrap(), diagram.to_json().unwrap());
        assert_eq!(restored.to_dot().unwrap(), dot);
    }

    /// A stated `half_edge_order` is consumed when it is the graph's own order and refused
    /// otherwise, so a port-less file from before ports carried the order fails loudly.
    #[test]
    fn stated_half_edge_order_must_match_the_graph() {
        let mut order = twelve_point_ring(None).half_edges().collect::<Vec<_>>();
        order.reverse();
        let diagram = twelve_point_ring(Some(order.clone()));
        let read = |stated: String| {
            let mut dot = diagram.to_dot_graph().unwrap();
            (dot.global_data.statements).insert(DotKeys::HALF_EDGE_ORDER.into(), stated);
            DotDiagram::from_dot_graph(diagram.model_arc(), dot)
        };
        let json = |order: &[DiagramHalfEdge]| serde_json::to_string(order).unwrap();
        let read_back = read(json(&order)).unwrap();
        assert!(read_back.attributes.graph.is_empty());
        order.reverse();
        assert!(matches!(
            read(json(&order)),
            Err(DiagramError::ContradictoryDotAttribute {
                attribute: DotKeys::HALF_EDGE_ORDER,
                ..
            })
        ));
        assert!(matches!(
            read("[0".into()),
            Err(DiagramError::InvalidDotAttribute {
                attribute: DotKeys::HALF_EDGE_ORDER,
                ..
            })
        ));
    }

    /// The annotated reader requires every key the writer always states, and refuses a
    /// derivable key that disagrees with the value it reads elsewhere.
    #[test]
    fn annotated_reader_requires_written_keys_and_checks_derivable_ones() {
        let diagram = one_loop();
        let written = diagram.to_dot_graph().unwrap();
        let read = |edit: &dyn Fn(&mut DotGraph)| {
            let mut dot = written.clone();
            edit(&mut dot);
            DotDiagram::from_dot_graph(diagram.model_arc(), dot)
        };
        let (vertex, edge) = (NodeIndex(0), EdgeIndex(0));
        // Interfaces and spectator cuts are written only when present; without
        // `model_fingerprint` the graph is compact.
        let optional = [
            DotKeys::MODEL_FINGERPRINT,
            DotKeys::NUM_INTERFACE,
            DotKeys::NUMERATOR_PREFACTOR_INTERFACE,
            DotKeys::PROJECTOR_INTERFACE,
            DotKeys::SPECTATOR_CUTS,
        ];
        let keys = |statements: &BTreeMap<String, String>| {
            (statements.keys())
                .filter(|key| !optional.contains(&key.as_str()))
                .cloned()
                .collect::<Vec<_>>()
        };
        let mut checked = 0;
        for (entity, keys) in [
            (DotEntity::Graph, keys(&written.global_data.statements)),
            (DotEntity::Vertex, keys(&written[vertex].statements)),
            (DotEntity::Edge, keys(&written[edge].statements)),
        ] {
            for key in keys {
                let missing = read(&|dot| {
                    match entity {
                        DotEntity::Graph => dot.global_data.statements.remove(&key),
                        DotEntity::Vertex => dot.graph[vertex].statements.remove(&key),
                        DotEntity::Edge => dot.graph[edge].statements.remove(&key),
                    }
                    .unwrap();
                });
                match missing {
                    Err(DiagramError::MissingDotAttribute { attribute, .. })
                        if attribute == key => {}
                    other => panic!("{entity:?} without {key}: {other:?}"),
                }
                checked += 1;
            }
        }
        assert!(checked > 20, "only {checked} keys checked");

        for (key, edit) in [
            (
                DotKeys::LOOP_MOMENTUM_EDGES,
                &(|dot: &mut DotGraph| {
                    (dot.global_data.statements)
                        .insert(DotKeys::LOOP_MOMENTUM_EDGES.into(), "".into());
                }) as &dyn Fn(&mut DotGraph),
            ),
            (DotKeys::INTERACTION, &|dot| {
                dot.graph[vertex].add_statement(DotKeys::INTERACTION, "not_a_rule");
            }),
            (DotKeys::PDG, &|dot| {
                dot.graph[edge].add_statement(DotKeys::PDG, 99999);
            }),
            (DotKeys::PARTICLE, &|dot| {
                dot.graph[edge].add_statement(DotKeys::PARTICLE, "not_a_particle");
            }),
        ] {
            match read(edit) {
                Err(DiagramError::ContradictoryDotAttribute { attribute, .. })
                    if attribute == key => {}
                other => panic!("contradictory {key}: {other:?}"),
            }
        }
    }

    /// The sewn scalar box: beam i enters at a or b and leaves at c or d, and the
    /// physical cut separates {a, b} from {c, d}.
    fn sewn_box() -> FeynmanDiagram {
        let dot = r#"digraph sewn_box {
            graph [final_state="phi,phi"];
            ext [style=invis];
            ext -> a [particle="phi", is_cut=0];
            ext -> b [particle="phi", is_cut=1];
            c -> ext [particle="phi", is_cut=0];
            d -> ext [particle="phi", is_cut=1];
            b -> a [particle="phi"];
            a -> d [particle="phi"];
            c -> b [particle="phi"];
            d -> c [particle="phi"];
        }"#;
        FeynmanDiagram::from_dot(scalar_model(), dot).unwrap()
    }

    #[test]
    fn sewn_box_default_routing_roots_at_the_outgoing_attachment() {
        // Beam i enters at a or b and leaves at c or d; the physical cut
        // separates {a, b} from {c, d}.
        let dot = r#"digraph sewn_box {
            graph [final_state="phi,phi"];
            ext [style=invis];
            ext -> a [particle="phi", is_cut=0];
            ext -> b [particle="phi", is_cut=1];
            c -> ext [particle="phi", is_cut=0];
            d -> ext [particle="phi", is_cut=1];
            b -> a [particle="phi"];
            a -> d [particle="phi"];
            c -> b [particle="phi"];
            d -> c [particle="phi"];
        }"#;
        let diagram = FeynmanDiagram::from_dot(scalar_model(), dot).unwrap();
        let edge = |source, target| internal_edge(&diagram, source, target);
        let cut = diagram.cut_edges();
        assert_eq!(cut, BTreeSet::from([edge("a", "d"), edge("c", "b")]));
        let ordered = [
            edge("b", "a"),
            edge("a", "d"),
            edge("c", "b"),
            edge("d", "c"),
        ];
        let depth_first = diagram
            .basis_from_tree(&diagram.first_depth_first_forest(&ordered).unwrap())
            .unwrap();
        // With the outgoing root, the independent loop is a physical cut
        // momentum. Both cut momenta vanish spatially at K=0 in the centre-of-
        // mass frame P0=-P1. An incoming root instead selects the t-channel
        // edge, putting K=0 outside the massive two-particle LU cut surface.
        assert_eq!(depth_first.loop_edges, [edge("c", "b")]);
        for cut_edge in &cut {
            let shift = &depth_first.edge_signatures[cut_edge].external;
            assert_eq!(shift.len(), 2);
            assert_eq!(shift.get(0), shift.get(1));
        }
        assert_eq!(depth_first.partial_beam_momenta(&cut), 0);
    }

    pub(crate) fn one_loop_reordered() -> FeynmanDiagram {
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

    pub(crate) fn cut_scalar_line() -> FeynmanDiagram {
        let model = scalar_model();
        let particle = model.particle_id("phi").unwrap();
        let mut builder = FeynmanDiagram::builder(model, "cut-scalar-line");
        let left = builder.add_vertex(DiagramVertex {
            name: "left".into(),
            interaction: None,
            numerator: SymbolicTensor::infer(Atom::one()).unwrap().into(),
        });
        let right = builder.add_vertex(DiagramVertex {
            name: "right".into(),
            interaction: None,
            numerator: SymbolicTensor::infer(Atom::one()).unwrap().into(),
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

    pub(crate) fn cut_scalar_bubble() -> FeynmanDiagram {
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
            numerator: SymbolicTensor::infer(Atom::one()).unwrap().into(),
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
        assert_eq!(from_dot.id().unwrap(), diagram.id().unwrap());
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
            assert_eq!(from_json.id().unwrap(), diagram.id().unwrap());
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
                    .unwrap()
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
        assert_eq!(full.id().unwrap(), diagram.id().unwrap());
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

    pub(crate) fn fermion_model() -> Arc<Model> {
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

    pub(crate) fn directed_fermion_line() -> FeynmanDiagram {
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
        let vertex = builder.add_vertex(DiagramVertex::interaction("vertex", rule));
        builder
            .add_edge(vertex, vertex, DiagramEdge::new(particle, false))
            .unwrap();
        builder
            .add_generation_external(
                vertex,
                Flow::Sink,
                DiagramEdge::new(particle, false),
                VertexSlot(2),
                ExternalLeg {
                    name: "in".into(),
                    index: 0,
                    state: ExternalState::Incoming,
                    connection: 0,
                },
            )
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
        assert_eq!(
            NumeratorInterface::export(diagram.numerator().unwrap()).0,
            expected
        );
    }

    #[test]
    fn finalization_transports_signed_momentum_sums_once() {
        for (coefficient, explicit) in [(1, false), (1, true), (2, false), (2, true)] {
            let model = scalar_model();
            let particle = model.particle_id("phi").unwrap();
            let rule = model.vertex_rule_id("V_1").unwrap();
            let mut builder = FeynmanDiagram::builder(model, "signed-momentum-sum");
            let vertex = builder.add_vertex(DiagramVertex::interaction("vertex", rule));
            // All edge IDs change; the incoming edge also reverses its flow.
            for (slot, (name, index, state)) in [
                ("out2", 2, ExternalState::Outgoing),
                ("in", 0, ExternalState::Incoming),
                ("out1", 1, ExternalState::Outgoing),
            ]
            .into_iter()
            .enumerate()
            {
                builder
                    .add_generation_external(
                        vertex,
                        Flow::Source,
                        DiagramEdge::new(particle, false),
                        VertexSlot(slot),
                        ExternalLeg {
                            name: name.into(),
                            index,
                            state,
                            connection: index,
                        },
                    )
                    .unwrap();
            }
            // Each transported vector contributes to one common output port.
            // Different free labels cannot be added as a typed tensor sum.
            let numerator = Atom::parse(
                format!(
                    "-{coefficient}*gammalooprs::Q(1,spenso::mink(4,gammalooprs::hedge(2,1)))*spenso::g(spenso::mink(4,gammalooprs::hedge(2,1)),spenso::mink(4,991))\
                     -gammalooprs::Q(0,spenso::mink(4,gammalooprs::edge(0,1)))*spenso::g(spenso::mink(4,gammalooprs::edge(0,1)),spenso::mink(4,991))\
                     +gammalooprs::Q(2,spenso::mink(4,gammalooprs::vertex(0,1)))*spenso::g(spenso::mink(4,gammalooprs::vertex(0,1)),spenso::mink(4,991))"
                ),
                "feynkit_graph",
                ParseSettings::default(),
            )
            .unwrap();
            let numerator = NumeratorInterface::admit(numerator, None).unwrap();
            builder.vertices[vertex.0].numerator = numerator.clone().into();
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
                    .unwrap()
                    .same_value(&fragment.scoped_numerator(NodeIndex(vertex.0)).unwrap()),
                "coefficient {coefficient}, explicit {explicit}"
            );
            diagram.validate().unwrap();
            let graph = diagram.underlying();
            assert!(
                diagram
                    .numerator_of(&graph.full_filter(), &graph.empty_subgraph())
                    .unwrap()
                    .same_value(diagram.numerator().unwrap())
            );
            let restored =
                FeynmanDiagram::from_dot(diagram.model_arc(), &diagram.to_dot().unwrap()).unwrap();
            assert!(
                restored
                    .numerator()
                    .unwrap()
                    .same_value(diagram.numerator().unwrap())
            );
        }
    }

    #[test]
    fn routing_collects_numeric_signs_without_distributing_products() {
        let diagram = one_loop();
        let basis = diagram.loop_momentum_basis();
        let q = kinematics_symbols::momentum().call(basis.tree_edges[0].0);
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
        let soft = symbolica::function!(kinematics_symbols::momentum(), 2, 0);
        let scalar = diagram
            .uv_expansion_of(&selected, &mass, 4, None, &BTreeMap::new())
            .unwrap();
        let tensor = diagram
            .uv_expansion_of(&selected, &mass, 4, Some(&soft), &BTreeMap::new())
            .unwrap();
        assert_eq!(tensor, &soft * scalar);
        let momenta = (0..3)
            .map(|edge| basis.route_expression(&kinematics_symbols::momentum().call(edge)))
            .fold(Atom::Zero, |a, b| a + b);
        assert_eq!(momenta.expand(), Atom::Zero);
    }

    #[test]
    fn uv_expansion_retains_logarithmic_bubble_and_quadratic_mass_correction() {
        let bubble = one_loop();
        let mass = Atom::var(symbolica::symbol!("feynkit_graph::test_mUV"));
        let selected = bubble.internal_subgraph();
        let loop_edge = bubble.momentum_basis_of(&selected).unwrap().loop_edges[0];
        let q = kinematics_symbols::momentum().call(loop_edge.0);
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
        let loop_momentum = symbolica::function!(kinematics_symbols::loop_momentum(), args);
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
                .replace(symbolica::function!(
                    kinematics_symbols::momentum(),
                    edge.0,
                    args
                ))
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
        let k = kinematics_symbols::momentum().call(loop_edge.0);
        let p = kinematics_symbols::momentum().call(external_edge.0);
        assert_eq!(
            basis.route_expression(&kinematics_symbols::momentum().call(shifted_edge.0)),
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

    /// Without a numerator of the caller, the expansion takes the one that belongs over the
    /// denominator of the model file.
    #[test]
    fn uv_expansion_needs_the_power_of_a_line_with_another_denominator() {
        let bubble = |denominator: Option<&str>| {
            let mut model = serde_json::from_str::<serde_json::Value>(PHI3).unwrap();
            match denominator {
                Some(denominator) => model["propagators"][0]["denominator"] = denominator.into(),
                None => model["propagators"] = serde_json::json!([]),
            }
            one_loop_in(Arc::new(Model::from_json(&model.to_string()).unwrap()))
        };
        let mass = Atom::var(symbol!("feynkit_graph::test_mUV"));
        let expand = |bubble: &FeynmanDiagram, numerator: Option<&Atom>, power: Option<isize>| {
            let region = bubble.internal_subgraph();
            let lines = bubble.graph.iter_edges_of(&region);
            let powers = lines
                .filter_map(|(_, edge, _)| Some((EdgeId(edge.0), power?)))
                .collect();
            bubble.uv_expansion_of(&region, &mass, 6, numerator, &powers)
        };
        let standard = one_loop();
        for (denominator, reason) in [
            (
                Some("(P^2-M^2)^2"),
                "propagator 'phi_prop' for the line of particle 'phi' has the denominator",
            ),
            (
                None,
                "neither particle 'phi' nor its antiparticle has a propagator",
            ),
        ] {
            let other = bubble(denominator);
            let error = expand(&other, None, None).unwrap_err().to_string();
            assert!(error.contains(reason), "{error}");
            // the denominator is stated
            assert_eq!(
                expand(&other, None, Some(2)).unwrap(),
                expand(&standard, None, Some(2)).unwrap()
            );
            // the numerator is the one of the caller
            assert_eq!(
                expand(&other, Some(&Atom::one()), None).unwrap(),
                expand(&standard, None, None).unwrap()
            );
        }
    }

    /// All half-edges at a vertex hold one half of a line to another vertex. It enters neither the
    /// numerator nor the denominator of this region. A sewn external line has no denominator.
    #[test]
    fn uv_expansion_does_not_ask_half_lines_and_external_lines() {
        let mass = Atom::var(symbol!("feynkit_graph::test_mUV"));
        for bridge in ["P^2-M^2", "(P^2-M^2)^2"] {
            let mut model = serde_json::from_str::<serde_json::Value>(PHI3).unwrap();
            let mut chi = model["particles"][0].clone();
            chi["pdg_code"] = 35.into();
            for name in ["name", "antiname", "texname", "antitexname"] {
                chi[name] = "chi".into();
            }
            model["particles"].as_array_mut().unwrap().push(chi);
            model["propagators"]
                .as_array_mut()
                .unwrap()
                .push(serde_json::json!(
                    {"name": "chi_prop", "particle": "chi", "numerator": "1", "denominator": bridge}
                ));
            model["vertex_rules"][0]["particles"][2] = "chi".into();
            let model = Arc::new(Model::from_json(&model.to_string()).unwrap());
            let dot = r#"digraph two_tadpoles {
                a -> a [id=0, particle="phi"];
                a -> b [id=1, particle="chi"];
                b -> b [id=2, particle="phi"];
            }"#;
            let forward = r#"digraph forward {
                ext [style=invis];
                ext -> a [id=0, particle="chi", is_cut=0];
                a -> b [id=1, particle="phi"];
                a -> b [id=2, particle="phi"];
                b -> ext [id=3, particle="chi", is_cut=0];
            }"#;
            let forward = FeynmanDiagram::from_dot(model.clone(), forward).unwrap();
            let [all, internal] = [forward.graph.full_filter(), forward.internal_subgraph()];
            assert_eq!((all.n_included(), internal.n_included()), (6, 4));
            let [all, internal] = [all, internal].map(|region| {
                (forward.uv_expansion_of(&region, &mass, 4, None, &BTreeMap::new())).unwrap()
            });
            assert_ne!(internal, Atom::Zero, "{bridge}");
            assert_eq!(all, internal, "{bridge}");
            let diagram = FeynmanDiagram::from_dot(model, dot).unwrap();
            let expand = |region: &SuBitGraph| {
                diagram.uv_expansion_of(region, &mass, 4, None, &BTreeMap::new())
            };
            let pair = diagram.graph[&EdgeIndex(0)].1;
            let HedgePair::Paired { source, .. } = pair else {
                panic!("{pair:?}");
            };
            let mut line = diagram.graph.empty_subgraph::<SuBitGraph>();
            line.add(pair);
            let mut vertex = diagram.graph.empty_subgraph::<SuBitGraph>();
            for half in diagram.graph.iter_crown(diagram.graph.node_id(source)) {
                vertex.add(half);
            }
            assert_eq!((line.n_included(), vertex.n_included()), (2, 3));
            assert_ne!(expand(&line).unwrap(), Atom::Zero, "{bridge}");
            assert_eq!(expand(&vertex).unwrap(), expand(&line).unwrap(), "{bridge}");
            let whole = expand(&diagram.internal_subgraph());
            assert_eq!(whole.is_ok(), bridge == "P^2-M^2", "{bridge}");
            if let Err(error) = whole {
                let start = "edge 1 of diagram 'two_tadpoles' is written over P^2 - M^2";
                assert!(error.to_string().starts_with(start), "{error}");
            }
        }
    }

    #[test]
    fn uv_expansion_uses_only_selected_loops_and_preserves_tensor_numerators() {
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
            momentum: kinematics_symbols::momentum(),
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
            kinematics_symbols::momentum(),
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
        let momentum = function!(kinematics_symbols::momentum(), edge.0, &port);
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
                function!(kinematics_symbols::momentum(), edge.0)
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
                        edge.numerator = NumeratorInterface::admit(open_leaf.clone(), None)
                            .unwrap()
                            .into();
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
                            kinematics_symbols::momentum(),
                            internal_edges[0].0,
                            symbolica::function!(
                                spenso::structure::abstract_index::AIND_SYMBOLS.cind,
                                0
                            )
                        ) + symbolica::symbol!("feynkit_graph::uv_test_mass"),
                        None,
                    )
                    .unwrap()
                    .into();
                    vertex
                },
                |id, _, edge| {
                    let mut edge = edge.clone();
                    if internal_edges.contains(&id) {
                        edge.numerator = NumeratorInterface::admit(
                            symbolica::function!(
                                kinematics_symbols::momentum(),
                                id.0,
                                symbolica::function!(
                                    spenso::structure::abstract_index::AIND_SYMBOLS.cind,
                                    0
                                )
                            ) + symbolica::symbol!("feynkit_graph::uv_test_mass"),
                            None,
                        )
                        .unwrap()
                        .into();
                    }
                    edge
                },
            )
            .unwrap();
        with_momenta.numerator = DiagramNumerator::default();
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
        let q1 = symbolica::function!(kinematics_symbols::momentum(), 1);
        let q2 = symbolica::function!(kinematics_symbols::momentum(), 2);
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
        let json = diagram.to_json().unwrap();
        let from_json = FeynmanDiagram::from_json(diagram.model_arc(), &json).unwrap();
        assert_eq!(from_json.to_json().unwrap(), json);

        let dot = diagram.to_dot().unwrap();
        assert!(
            dot.lines().all(|line| line.trim_end() == line),
            "canonical DOT must not contain trailing whitespace"
        );
        let from_dot = FeynmanDiagram::from_dot(diagram.model_arc(), &dot).unwrap();
        assert_eq!(from_dot.to_json().unwrap(), json);
    }

    /// Numerators with barred and hatted indices are stored as they are, and a step without
    /// a value for them is told where they stand.
    #[test]
    fn split_indices_round_trip_and_are_found_in_every_numerator() {
        let dimension = Dimension::from(symbols::dimension());
        let hat_dimension = symbol!("split_indices_test::dim_hat");
        let [bar, hat] = [dimension.slice(0, 4), dimension.slice(4, hat_dimension)]
            .map(|subspace| Minkowski {}.new_rep(subspace.unwrap()));
        let momentum = kinematics_symbols::momentum();
        let split = |space: Representation<Minkowski>| {
            let slot = space.to_symbolic([Atom::num(1)]);
            momentum.call((0, slot.clone())) * momentum.call((1, slot))
        };
        let numerator = split(bar) + split(hat) * 2;
        let numerator = NumeratorInterface::admit(numerator, None).unwrap();
        // A zero whose only trace of the hatted space is its declared port.
        let port = hat.to_symbolic([Atom::num(1)]);
        let zero = NumeratorInterface::admit(Atom::Zero, Some(NumeratorInterface(vec![port])));
        let zero = zero.unwrap();
        let diagram = one_loop();
        diagram.refuse_split_indices("a test", None).unwrap();
        // A slice that is the argument of a scalar is no index, but a slot in one is.
        let label = symbol!("slice_label"; Scalar);
        let subspace = Dimension::Concrete(8).slice(1, 2).unwrap();
        let scalar = |value| NumeratorInterface::admit(value, None).unwrap();
        let labelled = diagram.clone();
        let labelled = labelled.with_projector(scalar(function!(label, subspace.to_symbolic())));
        labelled.refuse_split_indices("a test", None).unwrap();
        let label = scalar(function!(label, hat.to_symbolic([Atom::num(1)])));
        let subspace = ColorAdjoint {}.new_rep(subspace).to_symbolic([]);
        let casimir = scalar(color_cas!(2, subspace));
        let hatted = |edge: i64| momentum.call((edge, hat.to_symbolic([])));
        let product = scalar(function!(SPENSO_TAG.dot, hatted(0), hatted(1)));
        let (vertex, _) = diagram.vertices().nth(1).unwrap();
        let (edge, ..) = (diagram.edges())
            .find(|(_, _, edge)| edge.external.is_none())
            .unwrap();
        let shared = || Arc::new(numerator.clone());
        let on_vertex = diagram
            .clone()
            .with_numerator_fragments([(vertex, shared())], []);
        let on_edge = diagram
            .clone()
            .with_numerator_fragments([], [(edge, shared())]);
        for (place, split) in [
            (
                "the numerator of vertex 'v1' with rule 'V_1'",
                on_vertex.unwrap(),
            ),
            (
                &*format!("the numerator of edge {}", edge.0),
                on_edge.unwrap(),
            ),
            (
                "the numerator prefactor",
                diagram.clone().with_numerator_prefactor(numerator.clone()),
            ),
            (
                "the projector",
                diagram.clone().with_projector(numerator.clone()),
            ),
            ("the projector", diagram.clone().with_projector(zero)),
            ("the projector", diagram.clone().with_projector(label)),
            ("the projector", diagram.clone().with_projector(casimir)),
            (
                "the numerator prefactor",
                diagram.clone().with_numerator_prefactor(product),
            ),
            (
                "the overall factor",
                (diagram.clone()).with_overall_factor(split(hat)),
            ),
        ] {
            let json = split.to_json().unwrap();
            let dot = split.to_dot().unwrap();
            for restored in [
                FeynmanDiagram::from_json(split.model_arc(), &json).unwrap(),
                FeynmanDiagram::from_dot(split.model_arc(), &dot).unwrap(),
            ] {
                assert_eq!(restored.to_json().unwrap(), json);
                assert_eq!(
                    restored
                        .refuse_split_indices("a test", None)
                        .unwrap_err()
                        .to_string(),
                    format!(
                        "a test has no value for the split dimension in {place} of diagram 'bubble'"
                    )
                );
                // A step that does not read this factor takes the diagram.
                for (unread, name) in [
                    (DiagramFactor::Projector, "the projector"),
                    (DiagramFactor::Overall, "the overall factor"),
                ] {
                    let outcome = restored.refuse_split_indices("a test", Some(unread));
                    assert_eq!(outcome.is_ok(), place == name, "{place}: {unread:?}");
                }
            }
        }
        let mut explicit = diagram;
        explicit.numerator = DiagramNumerator::Explicit(numerator);
        let error = explicit.refuse_split_indices("a test", None).unwrap_err();
        assert!(error.to_string().contains("in the aggregate numerator of"));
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
            [Some("first"), Some("second")]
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

    /// Every key the annotated writer emits, by entity, over diagrams that exercise its
    /// optional keys: ports, cuts and spectator cuts.
    fn emitted_annotated_keys() -> BTreeMap<DotEntity, BTreeSet<String>> {
        let ports = [
            Minkowski {}.new_rep(4).to_symbolic([]),
            Euclidean {}.new_rep(2).to_symbolic([]),
        ];
        let matrix = NumeratorInterface::admit(
            function!(
                tensor_symbol!("feynkit_graph::registry_matrix"),
                &ports[0],
                &ports[1]
            ),
            None,
        )
        .unwrap();
        let ported = one_loop()
            .with_numerator(matrix.with_checked_expression(Atom::Zero).unwrap())
            .unwrap()
            .with_numerator_prefactor(matrix.clone())
            .with_projector(matrix);
        let with_mass = one_loop()
            .map_data(
                |_, vertex| vertex.clone(),
                |edge_id, _, edge| {
                    let mut updated = edge.clone();
                    if edge_id == EdgeId(0) {
                        updated.mass = Some(Atom::num(7));
                    }
                    updated
                },
            )
            .unwrap();
        let mut emitted = BTreeMap::<_, BTreeSet<_>>::new();
        for diagram in [
            ported,
            with_mass,
            cut_scalar_line(),
            selection_only_scalar_bubble(),
        ] {
            let parsed: DotGraph = DotGraph::from_string(diagram.to_dot().unwrap()).unwrap();
            let entities = iter::once((DotEntity::Graph, &parsed.global_data.statements))
                .chain(
                    parsed
                        .iter_nodes()
                        .map(|(_, _, vertex)| (DotEntity::Vertex, &vertex.statements)),
                )
                .chain(
                    parsed
                        .iter_edges()
                        .map(|(_, _, edge)| (DotEntity::Edge, &edge.data.statements)),
                );
            for (entity, statements) in entities {
                emitted
                    .entry(entity)
                    .or_default()
                    .extend(statements.keys().cloned());
            }
        }
        emitted
    }

    #[test]
    fn annotated_dot_registry_lists_exactly_the_written_keys() {
        let registry = DotDiagram::ANNOTATED_KEYS;
        for (entity, emitted) in emitted_annotated_keys() {
            // The ports carry the half-edge order; the reader only checks a stated one.
            let registered = registry
                .for_entity(entity)
                .iter()
                .map(|key| key.name)
                .filter(|&name| name != DotKeys::HALF_EDGE_ORDER)
                .collect::<BTreeSet<_>>();
            assert_eq!(
                emitted.iter().map(String::as_str).collect::<BTreeSet<_>>(),
                registered,
                "{entity:?} keys"
            );
        }
    }

    #[test]
    fn annotated_dot_attributes_hold_only_unconsumed_statements() {
        let diagram = cut_scalar_line();
        let mut parsed: DotGraph = DotGraph::from_string(diagram.to_dot().unwrap()).unwrap();
        parsed
            .global_data
            .statements
            .insert("tool".into(), "x".into());
        let vertex = parsed.iter_nodes().next().unwrap().0;
        parsed.graph[vertex]
            .statements
            .insert("dod".into(), "2".into());
        let edge = parsed.iter_edges().next().unwrap().1;
        parsed.graph[edge]
            .statements
            .insert("label".into(), "q".into());
        let dot = DotDiagram::from_dot_graph(diagram.model_arc(), parsed).unwrap();
        assert_eq!(dot.dialect, DotDialect::Annotated);
        let only = |key: &str, value: &str| BTreeMap::from([(key.to_owned(), value.to_owned())]);
        assert_eq!(dot.attributes.graph, only("tool", "x"));
        assert_eq!(dot.attributes.vertices[vertex.0], only("dod", "2"));
        assert_eq!(dot.attributes.edges[edge.0], only("label", "q"));
        // The written vertices and edges carry no other statement.
        assert_eq!(
            dot.attributes
                .vertices
                .iter()
                .chain(&dot.attributes.edges)
                .filter(|statements| !statements.is_empty())
                .count(),
            2
        );
    }

    /// FeynKit's own export reads as annotated; compact input using every compact graph
    /// and vertex key reads as compact.
    #[test]
    fn dot_dialect_separates_annotated_exports_from_compact_input() {
        let annotated: DotGraph =
            DotGraph::from_string(cut_scalar_line().to_dot().unwrap()).unwrap();
        assert_eq!(DotDialect::of(&annotated), DotDialect::Annotated);

        // Only the model fingerprint selects the annotated dialect, since the compact
        // reader reads every other annotated key, directly or as a compact spelling.
        let others = |entity| {
            (DotDiagram::ANNOTATED_KEYS.for_entity(entity).iter())
                .filter(|key| key.name != DotKeys::MODEL_FINGERPRINT)
        };
        for entity in [DotEntity::Graph, DotEntity::Vertex, DotEntity::Edge] {
            for key in others(entity) {
                assert!(
                    DotDiagram::COMPACT_KEYS.get(entity, key.name).is_some()
                        || DotDiagram::COMPACT_SPELLINGS.iter().any(|spelling| {
                            spelling.entity == entity && spelling.annotated == key.name
                        }),
                    "{entity:?} key {} is not read from compact DOT",
                    key.name
                );
            }
        }
        let statements = |entity| {
            others(entity)
                .map(|key| format!("{}=\"1\"", key.name))
                .collect::<Vec<_>>()
                .join(", ")
        };
        let compact: DotGraph = DotGraph::from_string(format!(
            "digraph {{ graph [{}]; a [{}]; a -> b; }}",
            statements(DotEntity::Graph),
            statements(DotEntity::Vertex)
        ))
        .unwrap();
        assert_eq!(DotDialect::of(&compact), DotDialect::Compact);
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
            assert!(restored.numerator().unwrap().same_value(&zero));
            assert!(restored.projector().same_value(&matrix));
            assert_eq!(
                restored.numerator().unwrap().structure().logical_slots(),
                zero.structure().logical_slots()
            );
            restored.validate().unwrap();
        }
        assert!(diagram.to_json().unwrap().contains("num_interface"));
        assert!(diagram.to_dot().unwrap().contains("num_interface"));
    }

    #[test]
    fn fragment_products_export_their_ports_without_metadata() {
        let original = one_loop();
        let [left, right] = [0, 1].map(|position| original.vertices().nth(position).unwrap().0);
        // Concatenation puts the left port first. Canonical order and, with the
        // right head registered first, Symbolica's term order both put it last.
        let right_head = tensor_symbol!("feynkit_graph::fragment_port_right");
        let left_head = tensor_symbol!("feynkit_graph::fragment_port_left");
        let vector = |head, owner: usize| {
            let index = function!(symbols::hedge_index(), owner, 1);
            NumeratorInterface::admit(
                function!(head, Minkowski {}.new_rep(4).to_symbolic([index])),
                None,
            )
            .unwrap()
        };
        let diagram = original
            .with_numerator_fragments(
                [
                    (left, vector(left_head, 2).into()),
                    (right, vector(right_head, 1).into()),
                ],
                [],
            )
            .unwrap();
        let (exported, interface) = NumeratorInterface::export(diagram.numerator().unwrap());
        assert!(interface.is_some());
        let inferred = NumeratorInterface::admit(exported, None).unwrap();
        assert_eq!(
            inferred.structure().logical_slots(),
            diagram.numerator().unwrap().structure().logical_slots()
        );
        for restored in [
            FeynmanDiagram::from_json(diagram.model_arc(), &diagram.to_json().unwrap()).unwrap(),
            FeynmanDiagram::from_dot(diagram.model_arc(), &diagram.to_dot().unwrap()).unwrap(),
        ] {
            assert!(
                restored
                    .numerator()
                    .unwrap()
                    .same_value(diagram.numerator().unwrap())
            );
        }
    }

    #[test]
    fn imports_aggregates_that_declare_their_ports_in_another_order() {
        let original = one_loop();
        let [left, right] = [0, 1].map(|position| original.vertices().nth(position).unwrap().0);
        let head = tensor_symbol!("feynkit_graph::declared_port_order");
        let port = |owner: usize| {
            let index = function!(symbols::hedge_index(), owner, 1);
            Minkowski {}.new_rep(4).to_symbolic([index])
        };
        let vector = |owner| NumeratorInterface::admit(function!(head, port(owner)), None).unwrap();
        let diagram = original
            .with_numerator_fragments([(left, vector(1).into()), (right, vector(2).into())], [])
            .unwrap();
        let (expression, _) = NumeratorInterface::export(diagram.numerator().unwrap());
        // Artifacts written by other processes or versions may list the
        // aggregate's ports in either order; both describe the same numerator.
        for owners in [[1, 2], [2, 1]] {
            let interface = NumeratorInterface(owners.map(port).to_vec());
            let declared =
                NumeratorInterface::admit(expression.clone(), Some(interface.clone())).unwrap();
            let mut source = diagram.serde_view().unwrap();
            source.numerator_source = NumeratorSource::Explicit;
            source.num_interface = Some(interface.canonical_port_strings());
            let source = serde_json::to_string(&source).unwrap();
            let restored = FeynmanDiagram::from_json(diagram.model_arc(), &source).unwrap();
            assert!(restored.numerator().unwrap().same_value(&declared));
        }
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
        diagram.numerator = DiagramNumerator::Explicit(
            diagram
                .numerator()
                .unwrap()
                .with_algebra_result(factored.expand())
                .unwrap(),
        );
        diagram.validate().unwrap();
        assert_eq!(
            diagram.vertices().next().unwrap().1.numerator.expression(),
            &factored,
            "exact coefficient validation must preserve the factored source fragment"
        );
        diagram.validation.take();
        diagram.numerator = DiagramNumerator::Explicit(
            diagram
                .numerator()
                .unwrap()
                .try_add(&SymbolicTensor::infer(Atom::one()).unwrap())
                .unwrap(),
        );
        assert!(matches!(
            diagram.validate(),
            Err(DiagramError::NumeratorFragmentMismatch)
        ));
    }

    /// `diagram` read back from its annotated DOT with the explicit graph numerator
    /// `aggregate` on `ports` in place of its derived one.
    fn with_explicit_graph_numerator(
        diagram: &FeynmanDiagram,
        aggregate: &str,
        ports: &[String],
    ) -> Result<FeynmanDiagram, DiagramError> {
        let mut dot = diagram.to_dot_graph()?;
        let graph = &mut dot.global_data.statements;
        graph.insert(DotKeys::NUMERATOR_SOURCE.into(), "explicit".into());
        graph.insert(DotKeys::NUMERATOR.into(), aggregate.into());
        graph.insert(DotKeys::NUM_INTERFACE.into(), serde_json::to_string(ports)?);
        DotDiagram::from_dot_graph(diagram.model_arc(), dot).map(|dot| dot.diagram)
    }

    #[test]
    fn imports_upgrade_unscoped_aggregates_and_reject_mismatches() {
        let [x, y, mu] =
            ["x", "y", "mu"].map(|name| Atom::var(symbol!(&format!("legacy_aggregate::{name}"))));
        let slot = Minkowski {}.new_rep(4).to_symbolic([mu]);
        // The vertex closes a private contraction of its incident momenta.
        let contraction = function!(kinematics_symbols::momentum(), 1, &slot)
            * function!(kinematics_symbols::momentum(), 2, &slot);
        let factored = (&x + &y) * (&x - &y);
        let diagram = one_loop()
            .with_numerator(NumeratorInterface::admit(&factored * &contraction, None).unwrap())
            .unwrap();
        let scoped = diagram.serde_view().unwrap();
        // Every export declares the aggregate's ports alongside its expression.
        let source = |aggregate: Atom| {
            let (expression, interface) =
                NumeratorInterface::export(&NumeratorInterface::admit(aggregate, None).unwrap());
            (
                expression.to_canonical_string(),
                interface.map(|interface| interface.canonical_port_strings()),
            )
        };
        // Serialize the diagram with a replacement explicit graph-level aggregate.
        let import = |(aggregate, interface): &(String, Option<Vec<String>>)| {
            let mut data = diagram.serde_view().unwrap();
            data.numerator_source = NumeratorSource::Explicit;
            data.numerator = aggregate.clone();
            data.num_interface = interface.clone();
            [
                FeynmanDiagram::from_json(
                    diagram.model_arc(),
                    &serde_json::to_string(&data).unwrap(),
                ),
                with_explicit_graph_numerator(&diagram, aggregate, interface.as_deref().unwrap()),
            ]
        };
        // Under collision-only scoping, an expanded unscoped aggregate already
        // agrees with the non-colliding fragment product and keeps its written
        // form, while legacy eagerly-scoped aggregates upgrade to the canonical
        // collision-scoped fragment product on import.
        let expanded_unscoped = source(factored.expand() * &contraction);
        assert_ne!(expanded_unscoped.0, scoped.numerator);
        assert_eq!(expanded_unscoped.1, Some(Vec::new()));
        for restored in import(&expanded_unscoped) {
            let restored = restored.unwrap();
            restored.validate().unwrap();
            assert!(
                FeynmanDiagram::numerators_agree(
                    restored.numerator().unwrap(),
                    diagram.numerator().unwrap(),
                )
                .unwrap()
            );
        }
        let eager_contraction = NumeratorInterface::export(
            &NumeratorInterface::admit(contraction.clone(), None)
                .unwrap()
                .wrap_indices(symbols::vertex_numerator_scope(NodeIndex(0)), true)
                .unwrap(),
        )
        .0;
        for legacy in [
            &factored * &eager_contraction,
            factored.expand() * &eager_contraction,
        ] {
            let legacy = source(legacy);
            assert_ne!(legacy.0, scoped.numerator);
            // A scalar aggregate declares its empty port list explicitly.
            assert_eq!(legacy.1, Some(Vec::new()));
            assert_eq!(legacy.1, scoped.num_interface);
            for restored in import(&legacy) {
                let restored = restored.unwrap();
                restored.validate().unwrap();
                assert!(
                    restored
                        .numerator()
                        .unwrap()
                        .same_value(diagram.numerator().unwrap())
                );
                let graph = restored.underlying();
                assert!(
                    restored
                        .numerator_of(&graph.full_filter(), &graph.empty_subgraph())
                        .unwrap()
                        .same_value(restored.numerator().unwrap())
                );
            }
        }
        for mismatched in [
            source((factored.expand() + Atom::one()) * &contraction),
            source(function!(kinematics_symbols::momentum(), 1, &slot)),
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
            .with_numerator_fragments(
                [
                    (vertices[0], Arc::new(fragment_0)),
                    (vertices[1], Arc::new(fragment_1)),
                ],
                [],
            )
            .unwrap();
        let repeated_scoped = repeated.serde_view().unwrap();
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
                * &eager_contraction)
                .to_canonical_string();
            let mut repeated_json = repeated.serde_view().unwrap();
            repeated_json.numerator_source = NumeratorSource::Explicit;
            repeated_json.numerator = legacy_repeated.clone();
            repeated_json.num_interface = Some(reordered_ports.clone());
            for restored in [
                FeynmanDiagram::from_json(
                    repeated.model_arc(),
                    &serde_json::to_string(&repeated_json).unwrap(),
                ),
                with_explicit_graph_numerator(&repeated, &legacy_repeated, &reordered_ports),
            ] {
                let restored = restored.unwrap();
                restored.validate().unwrap();
                assert_eq!(
                    NumeratorInterface::export(restored.numerator().unwrap())
                        .1
                        .map(|interface| interface.canonical_port_strings()),
                    Some(reordered_ports.clone())
                );
                assert!(
                    restored
                        .numerator()
                        .unwrap()
                        .same_value(&repeated.numerator().unwrap().permuted(&[2, 0, 1]).unwrap())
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
                [(vertex, SymbolicTensor::infer(Atom::num(2)).unwrap().into())],
                [(edge, SymbolicTensor::infer(Atom::num(3)).unwrap().into())],
            )
            .unwrap();
        assert_eq!(updated.numerator().unwrap().expression(), &Atom::num(6));
        assert_eq!(updated.id().unwrap(), original.id().unwrap());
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
                        data.numerator = SymbolicTensor::infer(Atom::num(5)).unwrap().into();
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
        assert_eq!(repaired.numerator().unwrap().expression(), &Atom::num(10));

        let external = original
            .edges()
            .find(|(_, _, data)| data.external.is_some())
            .unwrap()
            .0;
        assert!(matches!(
            original
                .clone()
                .with_numerator_fragments([], [(external, SymbolicTensor::infer(Atom::num(2)).unwrap().into())]),
            Err(DiagramError::ExternalEdgeNumerator { edge }) if edge == external.0
        ));
        updated.validate().unwrap();
        original.validate().unwrap();
    }

    /// Nodes absorbed by a pending identification are no vertices: vertex ids
    /// name the live nodes, which the compacted copy renumbers.
    #[test]
    fn vertex_ids_name_live_nodes_only() {
        let model = scalar_model();
        let rule = model.vertex_rule_id("V_1").unwrap();
        let particle = model.particle_id("phi").unwrap();
        let mut builder = FeynmanDiagram::builder(Arc::clone(&model), "triangle");
        let vertices = ["v0", "v1", "v2"]
            .map(|name| builder.add_vertex(DiagramVertex::interaction(name, rule)));
        for (index, &vertex) in vertices.iter().enumerate() {
            let leg = external_edge(particle, "p", index, ExternalState::Incoming);
            builder.add_edge(None, vertex, leg).unwrap();
            let next = vertices[(index + 1) % vertices.len()];
            builder
                .add_edge(vertex, next, DiagramEdge::new(particle, false))
                .unwrap();
        }
        let mut pending = builder.build().unwrap();
        let merged = pending.graph[NodeIndex(0)].clone();
        // Ties keep the first node, so `v1` is absorbed and `v2` fills its slot.
        Arc::make_mut(&mut pending.graph).identify_nodes(&[NodeIndex(0), NodeIndex(1)], merged);
        let mut compacted = pending.clone();
        let remap = Arc::make_mut(&mut compacted.graph).compact();

        let name = |diagram: &FeynmanDiagram, vertex| {
            diagram.vertex(VertexId(vertex)).map(|v| v.name.clone())
        };
        assert_eq!(name(&pending, 1), None);
        assert_eq!(name(&compacted, 1).as_deref(), Some("v2"));
        for live in [0, 2] {
            let moved = remap.get(NodeIndex(live)).unwrap().0;
            assert_eq!(name(&pending, live), name(&compacted, moved));
        }
        assert_eq!(pending.vertices().count(), compacted.vertices().count());
        assert!(matches!(
            pending.with_numerator_fragments(
                [(
                    VertexId(1),
                    SymbolicTensor::infer(Atom::num(2)).unwrap().into()
                )],
                []
            ),
            Err(DiagramError::UnknownVertex {
                vertex: 1,
                vertices: 3
            })
        ));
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
        let mut expected = original.serde_view().unwrap();
        let (expression, interface) = NumeratorInterface::export(&prefactor);
        expected.numerator_prefactor = expression.to_canonical_string();
        expected.numerator_prefactor_interface =
            interface.map(|interface| interface.canonical_port_strings());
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
        assert!(
            replacement
                .numerator()
                .unwrap()
                .same_value(original.numerator().unwrap())
        );
        replacement.validate().unwrap();
    }

    #[test]
    fn source_exports_reject_hidden_scalar_collision_history() {
        let port = Minkowski {}
            .new_rep(4)
            .to_symbolic([function!(symbols::edge_index(), 0, 1)]);
        let carrier = NumeratorInterface::admit(
            function!(kinematics_symbols::momentum(), 0, &port)
                * function!(kinematics_symbols::momentum(), 0, &port),
            None,
        )
        .unwrap();
        let probe =
            NumeratorInterface::admit(function!(kinematics_symbols::momentum(), 1, &port), None)
                .unwrap();
        // Checked and algebraic constants carry no dead collision history, so
        // they have the same empty live index set as a fresh constant and
        // export cleanly to source notation.
        for expression in [Atom::zero(), Atom::one(), Atom::num(3)] {
            for rewritten in [
                carrier.with_checked_expression(expression.clone()).unwrap(),
                carrier.with_algebra_result(expression.clone()).unwrap(),
            ] {
                let fresh = NumeratorInterface::admit(expression.clone(), None).unwrap();
                assert!(rewritten.same_value(&fresh));
                assert_eq!(rewritten.explicit_indices().unwrap().count(), 0);
                assert!(rewritten.try_mul(&probe).is_ok());
                assert!(fresh.try_mul(&probe).is_ok());
                let mut cache = SourceNotationCache::default();
                cache.checked_fragment(&fresh).unwrap();
                cache.checked_fragment(&rewritten).unwrap();
                assert_eq!(cache.len(), 1);
                for projector in [false, true] {
                    let diagram = if projector {
                        one_loop().with_projector(rewritten.clone())
                    } else {
                        one_loop().with_numerator_prefactor(rewritten.clone())
                    };
                    diagram.validate().unwrap();
                    let _ = diagram.to_json().unwrap();
                    let _ = diagram.to_dot().unwrap();
                }
            }
        }
        // Visible contracted pairs and ordinary free explicit ports round-trip cleanly.
        for tensor in [carrier, probe] {
            let diagram = one_loop().with_numerator_prefactor(tensor);
            for restored in [
                FeynmanDiagram::from_json(diagram.model_arc(), &diagram.to_json().unwrap())
                    .unwrap(),
                FeynmanDiagram::from_dot(diagram.model_arc(), &diagram.to_dot().unwrap()).unwrap(),
            ] {
                assert!(
                    diagram
                        .numerator_prefactor()
                        .same_value(restored.numerator_prefactor())
                );
                assert_eq!(
                    diagram
                        .numerator_prefactor()
                        .explicit_indices()
                        .unwrap()
                        .collect::<Vec<_>>(),
                    restored
                        .numerator_prefactor()
                        .explicit_indices()
                        .unwrap()
                        .collect::<Vec<_>>()
                );
            }
        }
    }

    #[test]
    fn source_exports_accept_both_orientations_of_visible_contractions() {
        let representation = ColorFundamental {}.new_rep(3);
        let index = function!(symbols::edge_index(), 0, 7);
        let left = NumeratorInterface::admit(
            function!(
                tensor_symbol!("feynkit_graph::source_history_color_left"),
                representation.to_symbolic([index.clone()])
            ),
            None,
        )
        .unwrap();
        let right = NumeratorInterface::admit(
            function!(
                tensor_symbol!("feynkit_graph::source_history_color_right"),
                representation.dual().to_symbolic([index])
            ),
            None,
        )
        .unwrap();
        let forward = left.try_mul(&right).unwrap();
        let reversed = right.try_mul(&left).unwrap();
        assert_eq!(forward.expression(), reversed.expression());
        assert!(forward.is_scalar());
        assert!(reversed.is_scalar());
        assert_eq!(
            forward.explicit_indices().unwrap().collect::<Vec<_>>(),
            reversed.explicit_indices().unwrap().collect::<Vec<_>>()
        );
        for tensor in [forward, reversed] {
            let diagram = one_loop().with_numerator_prefactor(tensor);
            for restored in [
                FeynmanDiagram::from_json(diagram.model_arc(), &diagram.to_json().unwrap())
                    .unwrap(),
                FeynmanDiagram::from_dot(diagram.model_arc(), &diagram.to_dot().unwrap()).unwrap(),
            ] {
                let original = diagram.numerator_prefactor();
                let recovered = restored.numerator_prefactor();
                assert!(original.same_value(recovered));
                assert_eq!(
                    original.explicit_indices().unwrap().collect::<Vec<_>>(),
                    recovered.explicit_indices().unwrap().collect::<Vec<_>>()
                );
                // Both keep the pair recorded, so a third, free use of its name
                // is renamed apart instead of written beside it.
                for probe in [&left, &right] {
                    for pair in [original, recovered] {
                        let product = pair.try_mul(probe).unwrap();
                        assert_eq!(product.rank(), probe.rank());
                        assert!(SymbolicTensor::infer(product.expression().clone()).is_ok());
                    }
                }
                restored.validate().unwrap();
            }
        }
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
        let topology_id = diagram.id().unwrap();
        let replaced = diagram
            .with_numerator(SymbolicTensor::infer(Atom::num(7)).unwrap())
            .unwrap();

        assert_eq!(replaced.id().unwrap(), topology_id);
        assert_eq!(replaced.numerator().unwrap().expression(), &Atom::num(7));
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
        assert_eq!(from_json.numerator().unwrap().expression(), &Atom::num(7));
        assert_eq!(from_dot.numerator().unwrap().expression(), &Atom::num(7));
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
    fn derived_closed_ranked_zero_source_roundtrips_retire_dead_history() {
        let original = one_loop();
        let vertex = original.vertices().next().unwrap().0;
        let edge = original
            .edges()
            .find(|(_, _, data)| data.external.is_none())
            .unwrap()
            .0;
        let port = |index| Minkowski {}.new_rep(4).to_symbolic([Atom::num(index)]);
        let metric =
            NumeratorInterface::admit(function!(ETS.metric, port(37), port(41)), None).unwrap();
        let zero = metric
            .with_checked_expression(Atom::Zero)
            .unwrap()
            .permuted(&[1, 0])
            .unwrap();
        let _ = NumeratorInterface::export_source(&metric).unwrap();
        let _ = NumeratorInterface::export_source(&zero).unwrap();
        let diagram = original
            .with_numerator_fragments(
                [(vertex, zero.clone().into())],
                [(edge, metric.clone().into())],
            )
            .unwrap();
        let aggregate = diagram.numerator().unwrap();
        assert!(aggregate.is_scalar() && aggregate.is_zero());
        // The pairs closed into the zero died with it, so the aggregate has the
        // history of a fresh zero and is written as source.
        let fresh = SymbolicTensor::infer(Atom::Zero).unwrap();
        assert!(aggregate.same_value(&fresh));
        assert_eq!(aggregate.explicit_indices().unwrap().count(), 0);
        let _ = NumeratorInterface::export_source(aggregate).unwrap();
        for index in [37, 41] {
            let probe = NumeratorInterface::admit(
                function!(
                    tensor_symbol!("feynkit_graph::closed_zero_probe"),
                    port(index)
                ),
                None,
            )
            .unwrap();
            assert_eq!(aggregate.try_mul(&probe).unwrap().rank(), 1);
            assert!(fresh.try_mul(&probe).is_ok());
        }
        for dot in [false, true] {
            let mut restored = diagram.clone();
            for _ in 0..2 {
                restored = if dot {
                    FeynmanDiagram::from_dot(diagram.model_arc(), &restored.to_dot().unwrap())
                        .unwrap()
                } else {
                    FeynmanDiagram::from_json(diagram.model_arc(), &restored.to_json().unwrap())
                        .unwrap()
                };
                assert!(matches!(restored.numerator, DiagramNumerator::Derived(_)));
                let reconstructed = restored.numerator().unwrap();
                assert!(reconstructed.is_scalar() && reconstructed.is_zero());
                assert!(aggregate.same_value(reconstructed));
                assert_eq!(reconstructed.explicit_indices().unwrap().count(), 0);
                for index in [37, 41] {
                    let probe = NumeratorInterface::admit(
                        function!(
                            tensor_symbol!("feynkit_graph::closed_zero_probe"),
                            port(index)
                        ),
                        None,
                    )
                    .unwrap();
                    assert_eq!(reconstructed.try_mul(&probe).unwrap().rank(), 1);
                }
                assert_eq!(
                    restored
                        .vertex(vertex)
                        .unwrap()
                        .numerator
                        .structure()
                        .logical_slots(),
                    zero.structure().logical_slots()
                );
                assert_eq!(
                    restored.graph[EdgeIndex(edge.0)]
                        .numerator
                        .structure()
                        .logical_slots(),
                    metric.structure().logical_slots()
                );
                assert_eq!(restored.id().unwrap(), diagram.id().unwrap());
                assert_eq!(
                    restored.loop_momentum_basis(),
                    diagram.loop_momentum_basis()
                );
                assert_eq!(restored.name, diagram.name);
            }
        }
        let mut source = diagram.serde_view().unwrap();
        source.numerator = "1".into();
        assert!(FeynmanDiagram::from_serde(diagram.model_arc(), source).is_err());
        let mut source = diagram.serde_view().unwrap();
        source.num_interface = Some(NumeratorInterface(vec![port(37)]).canonical_port_strings());
        assert!(FeynmanDiagram::from_serde(diagram.model_arc(), source).is_err());
        let mut dot = diagram.to_dot_graph().unwrap();
        let numerator = dot
            .global_data
            .statements
            .get_mut(DotKeys::NUMERATOR)
            .unwrap();
        assert_eq!(numerator, "0");
        *numerator = "1".into();
        assert!(DotDiagram::from_dot_graph(diagram.model_arc(), dot).is_err());
        let mut source = diagram.serde_view().unwrap();
        let other = diagram.vertices().find(|(id, _)| *id != vertex).unwrap().0;
        source.vertices[other.0].numerator =
            function!(tensor_symbol!("feynkit_graph::closed_zero_probe"), port(37))
                .to_canonical_string();
        assert!(FeynmanDiagram::from_serde(diagram.model_arc(), source).is_err());
    }

    /// JSON and annotated DOT always state the graph numerator's source, and import requires
    /// it; annotated DOT also requires the numerator.
    #[test]
    fn numerator_source_is_required_in_json_and_dot() {
        let diagram = one_loop();
        let source = diagram.to_json().unwrap();
        let missing = source.replace("  \"numerator_source\": \"derived\",\n", "");
        assert_ne!(missing, source);
        let error = FeynmanDiagram::from_json(diagram.model_arc(), &missing).unwrap_err();
        assert!(error.to_string().contains("numerator_source"), "{error}");
        let unknown = source.replace(
            "\"numerator_source\": \"derived\"",
            "\"numerator_source\": \"unknown\"",
        );
        assert_ne!(unknown, source);
        assert!(FeynmanDiagram::from_json(diagram.model_arc(), &unknown).is_err());
        // The annotated graph statements of `diagram` after `edit`.
        let import = |edit: &dyn Fn(&mut BTreeMap<String, String>)| {
            let mut dot = diagram.to_dot_graph().unwrap();
            assert_eq!(
                dot.global_data.statements[DotKeys::NUMERATOR_SOURCE],
                "derived"
            );
            edit(&mut dot.global_data.statements);
            DotDiagram::from_dot_graph(diagram.model_arc(), dot).map(|dot| dot.diagram)
        };
        for key in [DotKeys::NUMERATOR, DotKeys::NUMERATOR_SOURCE] {
            assert!(matches!(
                import(&|graph| {
                    graph.remove(key).unwrap();
                }),
                Err(DiagramError::MissingDotAttribute { attribute, .. }) if attribute == key
            ));
        }
        assert!(
            import(&|graph| {
                graph.insert(DotKeys::NUMERATOR_SOURCE.into(), "unknown".into());
            })
            .is_err()
        );
    }

    #[test]
    fn source_export_accepts_erased_pairs_in_explicit_and_local_factors() {
        let diagram = one_loop();
        let vertex = diagram.vertices().next().unwrap().0;
        let edge = diagram
            .edges()
            .find(|(_, _, edge)| edge.external.is_none())
            .unwrap()
            .0;
        let port = Minkowski {}.new_rep(4).to_symbolic([Atom::num(37)]);
        let contracted = NumeratorInterface::admit(
            function!(tensor_symbol!("feynkit_graph::hidden_source_a"), &port)
                * function!(tensor_symbol!("feynkit_graph::hidden_source_b"), &port),
            None,
        )
        .unwrap();
        // Erased pairs carry no dead history, so constant algebra results
        // export cleanly to JSON and DOT.
        for expression in [Atom::one(), Atom::num(3)] {
            let simplified = contracted.with_algebra_result(expression).unwrap();
            for candidate in [
                {
                    let mut explicit = diagram
                        .clone()
                        .with_numerator_fragments([(vertex, simplified.clone().into())], [])
                        .unwrap();
                    explicit.numerator = DiagramNumerator::Explicit(simplified.clone());
                    explicit
                },
                diagram
                    .clone()
                    .with_numerator_fragments([(vertex, simplified.clone().into())], [])
                    .unwrap(),
                diagram
                    .clone()
                    .with_numerator_fragments([], [(edge, simplified.into())])
                    .unwrap(),
            ] {
                let from_json =
                    FeynmanDiagram::from_json(candidate.model_arc(), &candidate.to_json().unwrap())
                        .unwrap();
                let from_dot =
                    FeynmanDiagram::from_dot(candidate.model_arc(), &candidate.to_dot().unwrap())
                        .unwrap();
                assert!(
                    from_json
                        .numerator()
                        .unwrap()
                        .same_value(candidate.numerator().unwrap())
                );
                assert!(
                    from_dot
                        .numerator()
                        .unwrap()
                        .same_value(candidate.numerator().unwrap())
                );
            }
        }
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
                    [(vertex, fragment.into())],
                    [(edge, SymbolicTensor::infer(Atom::num(3)).unwrap().into())],
                )
                .unwrap();
            let expected = diagram
                .graph
                .iter_edges()
                .map(|(_, _, edge)| edge.data.numerator.as_ref())
                .chain(
                    diagram
                        .graph
                        .iter_nodes()
                        .map(|(_, _, vertex)| vertex.numerator.as_ref()),
                )
                .try_fold(
                    SymbolicTensor::infer(Atom::one()).unwrap(),
                    |product, factor| product.try_mul(factor),
                )
                .unwrap();
            assert!(diagram.numerator().unwrap().same_value(&expected));
            assert_eq!(diagram.numerator().unwrap().rank(), 2);
            for reconstructed in [
                diagram.clone().with_numerator_fragments([], []).unwrap(),
                FeynmanDiagram::from_json(diagram.model_arc(), &diagram.to_json().unwrap())
                    .unwrap(),
                FeynmanDiagram::from_dot(diagram.model_arc(), &diagram.to_dot().unwrap()).unwrap(),
            ] {
                assert!(reconstructed.numerator().unwrap().same_value(&expected));
                assert_eq!(
                    reconstructed
                        .numerator()
                        .unwrap()
                        .structure()
                        .logical_slots(),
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
                    numerator: Arc::new(SymbolicTensor::infer(Atom::one()).unwrap()),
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
        let mut threshold_cut = Vec::new();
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
                let crossing = if on_left(source) {
                    source_half
                } else {
                    target_half
                };
                cut.push(crossing);
                // The fixed bridge (index 4) into the removed crown crosses the physical
                // cut but is no threshold crossing.
                if index != 4 {
                    threshold_cut.push(crossing);
                }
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
                cut: threshold_cut,
                left,
                right,
            }])
            .unwrap()
    }

    /// Removed crowns take the side of their initial endpoints, and a
    /// fixed bridge into a removed crown contributes no crossing (the port's convention).
    #[test]
    fn threshold_crossings_recover_crown_sides_and_exclude_fixed_bridges() {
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
            assert_eq!(expected.cut.len(), 2);
            assert!(expected.cut.iter().all(|half| half.edge != EdgeId(4)));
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
            // With two crossings left, a missing one also falls below the two-edge minimum.
            for missing in 0..expected.cut.len() {
                let mut wrong = expected.clone();
                wrong.cut.remove(missing);
                assert!(
                    matches!(diagram.clone().with_topology_threshold_candidates(vec![wrong]),
                    Err(DiagramError::InvalidThresholdCandidate { message, .. })
                        if message.contains("crossing edges") || message.contains("at least two"))
                );
            }
            // The fixed bridge is rejected as a crossing in either orientation.
            for endpoint in [DiagramEndpoint::Source, DiagramEndpoint::Target] {
                let mut wrong = expected.clone();
                wrong.cut.push(DiagramHalfEdge { endpoint, ..bridge });
                wrong.cut.sort();
                assert!(
                    matches!(diagram.clone().with_topology_threshold_candidates(vec![wrong]),
                    Err(DiagramError::InvalidThresholdCandidate { message, .. }) if message.contains("crossing edges"))
                );
            }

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
        assert_ne!(diagram.id().unwrap(), without_candidates.id().unwrap());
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
        let mut missing_edge = diagram.serde_view().unwrap();
        missing_edge.edges.remove(0);
        assert!(matches!(
            FeynmanDiagram::from_json(
                diagram.model_arc(),
                &serde_json::to_string(&missing_edge).unwrap()
            ),
            Err(DiagramError::UnknownEdge { .. } | DiagramError::Invariant { .. })
        ));

        let mut external_edge = diagram.serde_view().unwrap();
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
        // Diagram ids depend on the canonical form and model names only, not on parameter
        // values (see `DiagramId`), so pinned ids survive a parameter-card update.
        assert_eq!(imported.id().unwrap(), diagram.id().unwrap());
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

    /// The full model fingerprint that earlier annotated files carried is refused: only the
    /// structure fingerprint binds a file.
    #[test]
    fn annotated_dot_refuses_a_full_model_fingerprint() {
        let diagram = one_loop();
        let model = diagram.model_arc();
        let mut full = diagram.to_dot_graph().unwrap();
        full.global_data.statements.insert(
            DotKeys::MODEL_FINGERPRINT.into(),
            model.fingerprint().to_string(),
        );
        assert!(matches!(
            DotDiagram::from_dot_graph(model, full),
            Err(DiagramError::DotModelFingerprintMismatch { .. })
        ));
    }

    #[test]
    fn dot_import_rejects_a_different_model_fingerprint() {
        let diagram = one_loop();
        let wrong_model = Arc::new(Model::empty("different-model"));

        assert!(matches!(
            FeynmanDiagram::from_dot(wrong_model, &diagram.to_dot().unwrap()),
            Err(DiagramError::DotModelFingerprintMismatch { .. })
        ));
    }

    #[test]
    fn dot_import_rejects_external_index_overflow() {
        let diagram = one_loop();
        let metadata = diagram.edges().next().unwrap().2.external.clone();
        let mut overflow = metadata.clone();
        overflow.as_mut().unwrap().index = usize::MAX;
        let mut dot = diagram.to_dot_graph().unwrap();
        let external = dot.graph[EdgeIndex(0)]
            .statements
            .get_mut(DotKeys::EXTERNAL)
            .unwrap();
        assert_eq!(*external, serde_json::to_string(&metadata).unwrap());
        *external = serde_json::to_string(&overflow).unwrap();
        assert!(matches!(
            DotDiagram::from_dot_graph(diagram.model_arc(), dot),
            Err(DiagramError::DotExternalIndexOverflow(index)) if index == usize::MAX
        ));
    }

    #[test]
    fn dot_import_requires_canonical_particle_attribute() {
        let diagram = one_loop();
        let mut dot = diagram.to_dot_graph().unwrap();
        dot.graph[EdgeIndex(0)]
            .statements
            .remove(DotKeys::PARTICLE)
            .unwrap();
        assert!(matches!(
            DotDiagram::from_dot_graph(diagram.model_arc(), dot),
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

        // The diagram id names the particle, so the unknown particle fails before validation.
        let unknown_particle = diagram.map_data(
            |_, vertex| vertex.clone(),
            |id, _, edge| {
                let mut edge = edge.clone();
                if id == EdgeId(0) {
                    edge.particle = ParticleId::from_index(usize::MAX);
                }
                edge
            },
        );
        assert!(matches!(
            unknown_particle,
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
        // Edge 0 enters slot 0 of vertex 0; a directed self-conjugate scalar
        // reads as a particle there.
        assert!(matches!(
            wrong_flow.validate(),
            Err(DiagramError::InteractionSignatureMismatch { vertex: 0, actual, expected, .. })
                if actual == [(25, Some(false)), (25, None), (25, None)]
                    && expected == [(25, None); 3]
        ));
    }

    /// `diagram` with new slots for the given edges.
    fn reslotted(
        diagram: &FeynmanDiagram,
        slots: &[(usize, VertexSlot, VertexSlot)],
    ) -> FeynmanDiagram {
        diagram
            .map_data(
                |_, vertex| vertex.clone(),
                |id, _, edge| match slots.iter().find(|(edge, _, _)| *edge == id.0) {
                    Some(&(_, source, target)) => edge.clone().with_slots(source, target),
                    None => edge.clone(),
                },
            )
            .unwrap()
    }

    #[test]
    fn vertex_slot_errors_name_the_first_bad_vertex_and_its_sorted_slots() {
        // Vertex 0 holds edge 0 (target slot 0) and edges 1 and 2 (source slots
        // 1 and 2); vertex 1 holds edges 1 and 2 (target slots 0 and 1) and edge
        // 3 (source slot 2).
        let diagram = one_loop();
        let slot = VertexSlot;
        for (slots, expected) in [
            (vec![(2, slot(1), slot(1))], (0, 1)),
            (vec![(1, slot(7), slot(0)), (2, slot(7), slot(1))], (0, 7)),
            (vec![(1, slot(0), slot(0))], (0, 0)),
        ] {
            assert!(
                matches!(
                    reslotted(&diagram, &slots).validate(),
                    Err(DiagramError::DuplicateVertexSlot { vertex, slot })
                        if (vertex, slot) == expected
                ),
                "{slots:?}"
            );
        }
        for (slots, expected) in [
            (vec![(2, slot(5), slot(1))], (0, vec![0, 1, 5])),
            (
                vec![(1, slot(6), slot(0)), (2, slot(4), slot(1))],
                (0, vec![0, 4, 6]),
            ),
            (vec![(3, slot(4), slot(0))], (1, vec![0, 1, 4])),
            (
                vec![(2, slot(9), slot(1)), (3, slot(4), slot(0))],
                (0, vec![0, 1, 9]),
            ),
        ] {
            assert!(
                matches!(
                    reslotted(&diagram, &slots).validate(),
                    Err(DiagramError::InvalidVertexSlots { vertex, actual, expected: all })
                        if vertex == expected.0 && actual == expected.1 && all == [0, 1, 2]
                ),
                "{slots:?}"
            );
        }
        // Vertices of any degree and without an interaction are checked too:
        // vertex 0 of the fermion line holds only edge 0 (source slot 0), and
        // the untyped vertex 0 of the cut scalar line holds edges 0 and 1
        // (source slots 0 and 1).
        for (diagram, slots, expected) in [
            (
                directed_fermion_line(),
                vec![(0, slot(3), slot(0))],
                (vec![3], vec![0]),
            ),
            (
                cut_scalar_line(),
                vec![(1, slot(4), slot(1))],
                (vec![0, 4], vec![0, 1]),
            ),
        ] {
            assert!(
                matches!(
                    reslotted(&diagram, &slots).validate(),
                    Err(DiagramError::InvalidVertexSlots { vertex: 0, actual, expected: all })
                        if actual == expected.0 && all == expected.1
                ),
                "{}: {slots:?}",
                diagram.name().unwrap_or("<unnamed>")
            );
        }
        // A permutation of the slots of one vertex is valid.
        reslotted(&diagram, &[(1, slot(2), slot(0)), (2, slot(1), slot(1))])
            .validate()
            .unwrap();
    }

    #[test]
    fn interaction_signature_errors_list_both_signatures() {
        // The rules of the two fermion-line vertices swapped: the antiparticle
        // end now carries `V_f`, whose fermion points into the vertex.
        let line = directed_fermion_line();
        let rules = line
            .vertices()
            .map(|(_, vertex)| vertex.interaction.unwrap())
            .collect::<Vec<_>>();
        let swapped = line
            .map_data(
                |id, vertex| {
                    let mut vertex = vertex.clone();
                    vertex.interaction = Some(rules[1 - id.0]);
                    vertex
                },
                |_, _, edge| edge.clone(),
            )
            .unwrap();
        assert!(matches!(
            swapped.validate(),
            Err(DiagramError::InteractionSignatureMismatch { vertex: 0, actual, expected, .. })
                if actual == [(1, Some(true))] && expected == [(1, Some(false))]
        ));

        // A cubic vertex given the quartic rule: the signatures differ in length.
        let mut definition = serde_json::to_value(&*scalar_model()).unwrap();
        definition["lorentz_structures"]
            .as_array_mut()
            .unwrap()
            .push(json!({"name":"L2","spins":[1,1,1,1],"structure":"1"}));
        definition["vertex_rules"]
            .as_array_mut()
            .unwrap()
            .push(json!({
                "name":"V_2","particles":["phi","phi","phi","phi"],"color_structures":["1"],
                "lorentz_structures":["L2"],"couplings":[[null]]
            }));
        let model = Arc::new(Model::from_json(&definition.to_string()).unwrap());
        let quartic = model.vertex_rule_id("V_2").unwrap();
        let bubble = one_loop_in(model)
            .map_data(
                |id, vertex| {
                    let mut vertex = vertex.clone();
                    if id.0 == 1 {
                        vertex.interaction = Some(quartic);
                    }
                    vertex
                },
                |_, _, edge| edge.clone(),
            )
            .unwrap();
        assert!(matches!(
            bubble.validate(),
            Err(DiagramError::InteractionSignatureMismatch { vertex: 1, actual, expected, .. })
                if actual == [(25, None); 3] && expected == [(25, None); 4]
        ));
    }

    #[test]
    fn external_legs_need_unit_numerators_and_distinct_connections() {
        let diagram = one_loop();
        let with_leg = |change: &dyn Fn(&mut DiagramEdge)| {
            diagram
                .map_data(
                    |_, vertex| vertex.clone(),
                    |id, _, edge| {
                        let mut edge = edge.clone();
                        if id.0 == 3 {
                            change(&mut edge);
                        }
                        edge
                    },
                )
                .unwrap()
                .validate()
        };
        // One is compared by value, however it was built.
        with_leg(&|edge| {
            edge.numerator = SymbolicTensor::infer(Atom::num(3) / Atom::num(3))
                .unwrap()
                .into()
        })
        .unwrap();
        assert!(matches!(
            with_leg(&|edge| edge.numerator = SymbolicTensor::infer(Atom::num(2)).unwrap().into()),
            Err(DiagramError::ExternalEdgeNumerator { edge: 3 })
        ));
        assert!(matches!(
            with_leg(&|edge| edge.external.as_mut().unwrap().connection = 0),
            Err(DiagramError::InvalidExternalConnectionSize {
                connection: 0,
                legs: 2
            })
        ));
        assert!(matches!(
            cut_scalar_line().with_cuts(Vec::new()),
            Err(DiagramError::MissingCrossSectionCuts)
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
                    numerator: SymbolicTensor::infer(Atom::one()).unwrap().into(),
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
        let propagator = kinematics_symbols::momentum().call(propagator.0);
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

    /// The internal edge from the vertex named `source` to the one named `target`.
    fn internal_edge(diagram: &FeynmanDiagram, source: &str, target: &str) -> EdgeId {
        let vertex = |name| {
            diagram
                .vertices()
                .find(|(_, vertex)| vertex.name == name)
                .unwrap()
                .0
        };
        let ends = (Some(vertex(source)), Some(vertex(target)));
        diagram
            .edges()
            .find(|(_, endpoints, edge)| {
                edge.external.is_none() && (endpoints.source, endpoints.target) == ends
            })
            .unwrap()
            .0
    }

    fn assert_finalized_cut_routing_matches_reference(diagram: &FeynmanDiagram) {
        // These scalar cut fixtures have no half-edge-indexed numerator data.
        // Put their internal half-edges in finalization's insertion order while
        // retaining the stable edge IDs used by cuts and momentum labels.
        let mut diagram = diagram.clone();
        let ordered = diagram.canonical_internal_edge_order().unwrap();
        let hedges = ordered
            .iter()
            .flat_map(|edge| match diagram.graph[&EdgeIndex(edge.0)].1 {
                HedgePair::Paired { source, sink } => [source, sink],
                _ => unreachable!("internal edges are paired"),
            })
            .collect::<Vec<_>>();
        let mut positions = hedges.clone();
        positions.sort_unstable();
        let permutation = Permutation::from_mappings(
            hedges
                .iter()
                .zip(positions)
                .map(|(old, new)| (old.0, new.0)),
            diagram.graph.n_hedges(),
        )
        .unwrap();
        Arc::make_mut(&mut diagram.graph)
            .permute_hedges(&HedgeRemap::from_permutation(&permutation))
            .unwrap();
        let reference = diagram
            .clone()
            .with_canonical_loop_momentum_basis()
            .unwrap();
        let finalized = diagram
            .with_canonical_loop_momentum_basis_finalized(&ordered)
            .unwrap();
        finalized.validate().unwrap();
        assert_eq!(
            finalized.loop_momentum_basis(),
            reference.loop_momentum_basis()
        );
    }

    #[test]
    fn canonical_routing_keeps_partial_beam_momenta_off_cut_edges() {
        // Forward scattering through a t-channel exchange: beam i enters at ai
        // and leaves at bi, and a0 -> b0, a1 -> b1 form the cut.
        let dot = r#"digraph forward_box {
            graph [final_state="phi,phi"];
            ext [style=invis];
            ext -> a0 [particle="phi", is_cut=0];
            ext -> a1 [particle="phi", is_cut=1];
            b0 -> ext [particle="phi", is_cut=0];
            b1 -> ext [particle="phi", is_cut=1];
            a0 -> a1 [particle="phi"];
            a0 -> b0 [particle="phi"];
            a1 -> b1 [particle="phi"];
            b0 -> b1 [particle="phi"];
        }"#;
        let diagram = FeynmanDiagram::from_dot(scalar_model(), dot).unwrap();
        let edge = |source, target| internal_edge(&diagram, source, target);
        let cut = diagram.cut_edges();
        assert_eq!(cut, BTreeSet::from([edge("a0", "b0"), edge("a1", "b1")]));

        // Rooted at the outgoing attachment b0, the depth-first tree leaves the
        // cut edge a0 -> b0 as the loop edge. An incoming root would leave
        // a0 -> a1, putting K - P0 and K + P1 on the cut edges.
        let ordered = diagram.canonical_internal_edge_order().unwrap();
        let depth_first = diagram
            .basis_from_tree(&diagram.first_depth_first_forest(&ordered).unwrap())
            .unwrap();
        assert_eq!(depth_first.loop_edges, [edge("a0", "b0")]);
        assert_eq!(depth_first.partial_beam_momenta(&cut), 0);

        let routed = diagram
            .clone()
            .with_canonical_loop_momentum_basis()
            .unwrap();
        routed.validate().unwrap();
        let basis = routed.loop_momentum_basis();
        assert_eq!(basis, &depth_first);
        // The remaining cut edge carries the total incoming momentum.
        assert!(
            basis.edge_signatures[&edge("a1", "b1")]
                .external
                .iter()
                .all(|sign| !sign.is_zero())
        );
        assert_finalized_cut_routing_matches_reference(&diagram);
    }

    /// Two loops whose three-particle cuts {i0, i1, m0 | m1, f0, f1} and
    /// {i0, i1, m1 | m0, f0, f1} cut every edge except f0 -> f1, so each beam
    /// enters its own uncut component. Beam k enters at vertex `{incoming}k`
    /// and leaves at `{outgoing}k`; these names fix the canonical edge order.
    fn crossed_cuts(incoming: &str, outgoing: &str) -> FeynmanDiagram {
        let dot = format!(
            r#"digraph crossed_cuts {{
            graph [final_state="phi,phi,phi"];
            ext [style=invis];
            ext -> {incoming}0 [particle="phi", is_cut=0];
            ext -> {incoming}1 [particle="phi", is_cut=1];
            {outgoing}0 -> ext [particle="phi", is_cut=0];
            {outgoing}1 -> ext [particle="phi", is_cut=1];
            {incoming}0 -> m0 [particle="phi"];
            {incoming}1 -> m0 [particle="phi"];
            {incoming}0 -> m1 [particle="phi"];
            {incoming}1 -> m1 [particle="phi"];
            m0 -> {outgoing}0 [particle="phi"];
            m1 -> {outgoing}1 [particle="phi"];
            {outgoing}0 -> {outgoing}1 [particle="phi"];
        }}"#
        );
        let diagram = FeynmanDiagram::from_dot(scalar_model(), &dot).unwrap();
        assert_eq!(diagram.cuts().len(), 2);
        assert_eq!(diagram.cut_edges().len(), 6);
        diagram
    }

    #[test]
    fn cut_aligned_routing_searches_bridges_when_beams_enter_separate_components() {
        let diagram = crossed_cuts("a", "b");
        let edge = |source, target| internal_edge(&diagram, source, target);
        let cut = diagram.cut_edges();

        // In this order Kruskal's bridges form the path a0 m0 b m1 a1, on which
        // every cut edge separates the two beams.
        let ordered = [
            ("b0", "b1"),
            ("a0", "m0"),
            ("m0", "b0"),
            ("m1", "b1"),
            ("a1", "m1"),
            ("a0", "m1"),
            ("a1", "m0"),
        ]
        .map(|(source, target)| edge(source, target));
        let kruskal = diagram.basis_from_tree(&ordered[..5]).unwrap();
        assert_eq!(kruskal.partial_beam_momenta(&cut), 4);

        // The search joins both beams at m0 with the earliest such bridges.
        let (partial, basis) = diagram
            .cut_aligned_loop_momentum_basis(&ordered, &cut)
            .unwrap();
        assert_eq!(partial, 2);
        assert_eq!(basis.partial_beam_momenta(&cut), 2);
        assert_eq!(
            BTreeSet::from_iter(basis.loop_edges),
            BTreeSet::from([edge("a0", "m1"), edge("a1", "m1")])
        );
    }

    #[test]
    fn canonical_routing_replaces_the_depth_first_forest_only_with_fewer_partial_beam_momenta() {
        // Naming the beam vertices a/b orders the edges so that the depth-first
        // forest routes 5 partial beam momenta and the cut-aligned one 2;
        // naming them i/o, after the middle vertices, gives both forests 2 on
        // different loop edges.
        for (incoming, outgoing, depth_first_partial, routed_by_search) in
            [("a", "b", 5, true), ("i", "o", 2, false)]
        {
            let diagram = crossed_cuts(incoming, outgoing);
            let cut = diagram.cut_edges();
            let ordered = diagram.canonical_internal_edge_order().unwrap();
            let depth_first = diagram
                .basis_from_tree(&diagram.first_depth_first_forest(&ordered).unwrap())
                .unwrap();
            let (aligned_partial, aligned) = diagram
                .cut_aligned_loop_momentum_basis(&ordered, &cut)
                .unwrap();
            assert_eq!(depth_first.partial_beam_momenta(&cut), depth_first_partial);
            assert_eq!(aligned_partial, 2);
            assert_ne!(
                BTreeSet::from_iter(&depth_first.loop_edges),
                BTreeSet::from_iter(&aligned.loop_edges)
            );

            assert_finalized_cut_routing_matches_reference(&diagram);
            let routed = diagram.with_canonical_loop_momentum_basis().unwrap();
            let expected = if routed_by_search {
                &aligned
            } else {
                &depth_first
            };
            assert_eq!(routed.loop_momentum_basis(), expected);
        }
    }

    #[test]
    fn canonical_routing_prefers_massless_edges_in_massive_self_energy_and_nested_loops() {
        let sm = Arc::new(Model::standard_model());
        let gluon_particle = sm.particle_id("g").unwrap();
        let top_particle = sm.particle_id("t").unwrap();
        // 1-loop massive top + massless gluon self-energy bubble: PDG(t)=6 < PDG(g)=21
        // puts the gluon in the DFS tree and the top in the DFS chord, so canonical
        // routing must swap the bubble to route the loop through the massless gluon.
        let bubble = FeynmanDiagram::from_dot(
            Arc::clone(&sm),
            r#"digraph top_self_energy {
                ext [style=invis];
                ext -> v0 [particle="t"];
                v0 -> v1 [particle="t"];
                v0 -> v1 [particle="g"];
                v1 -> ext [particle="t"];
            }"#,
        )
        .unwrap();
        let gluon = bubble
            .edges()
            .find_map(|(id, _, edge)| {
                (edge.external.is_none() && edge.particle == gluon_particle).then_some(id)
            })
            .unwrap();
        let top = bubble
            .edges()
            .find_map(|(id, _, edge)| {
                (edge.external.is_none() && edge.particle == top_particle).then_some(id)
            })
            .unwrap();
        let ordered = bubble.canonical_internal_edge_order().unwrap();
        let depth_first = bubble
            .basis_from_tree(&bubble.first_depth_first_forest(&ordered).unwrap())
            .unwrap();
        assert_eq!(depth_first.loop_edges, vec![top]);
        let routed = bubble.clone().with_canonical_loop_momentum_basis().unwrap();
        assert_eq!(routed.loop_momentum_basis().loop_edges, vec![gluon]);
        assert_finalized_cut_routing_matches_reference(&bubble);

        // 2-loop rainbow top self-energy: inner parallel {t, g} bubble plus outer
        // non-parallel gluon spanning the full self-energy. Both loops must route
        // through the two massless gluons.
        let rainbow = FeynmanDiagram::from_dot(
            sm,
            r#"digraph rainbow_top_self_energy {
                ext [style=invis];
                ext -> v0 [particle="t"];
                v0 -> v1 [particle="t"];
                v1 -> v2 [particle="t"];
                v1 -> v2 [particle="g"];
                v2 -> v3 [particle="t"];
                v0 -> v3 [particle="g"];
                v3 -> ext [particle="t"];
            }"#,
        )
        .unwrap();
        let gluons = rainbow
            .edges()
            .filter_map(|(id, _, edge)| {
                (edge.external.is_none() && edge.particle == gluon_particle).then_some(id)
            })
            .collect::<BTreeSet<_>>();
        assert_eq!(gluons.len(), 2);
        let routed_rainbow = rainbow
            .clone()
            .with_canonical_loop_momentum_basis()
            .unwrap();
        assert_eq!(
            routed_rainbow
                .loop_momentum_basis()
                .loop_edges
                .iter()
                .copied()
                .collect::<BTreeSet<_>>(),
            gluons
        );
        assert_finalized_cut_routing_matches_reference(&rainbow);

        // A parallel {t, g} bubble that is also cut by a real-emission cut must
        // still route through the massless gluon without altering partial_beam_momenta.
        let cut_bubble = FeynmanDiagram::from_dot(
            Arc::new(Model::standard_model()),
            r#"digraph cut_top_gluon_bubble {
                graph [final_state="t,g,t~"];
                ext [style=invis];
                ext -> v0 [particle="a", is_cut=0];
                v1 -> ext [particle="a", is_cut=0];
                v0 -> v2 [particle="t"];
                v2 -> v3 [particle="t"];
                v2 -> v3 [particle="g"];
                v3 -> v1 [particle="t"];
                v1 -> v0 [particle="t"];
            }"#,
        )
        .unwrap();
        let sm_cut = cut_bubble.model();
        let gluon_cut = sm_cut.particle_id("g").unwrap();
        let gluon_edge = cut_bubble
            .edges()
            .find_map(|(id, _, edge)| {
                (edge.external.is_none() && edge.particle == gluon_cut).then_some(id)
            })
            .unwrap();
        assert!(cut_bubble.cut_edges().contains(&gluon_edge));
        let ordered_cut = cut_bubble.canonical_internal_edge_order().unwrap();
        let depth_first_cut = cut_bubble
            .basis_from_tree(&cut_bubble.first_depth_first_forest(&ordered_cut).unwrap())
            .unwrap();
        let routed_cut = cut_bubble
            .clone()
            .with_canonical_loop_momentum_basis()
            .unwrap();
        assert!(
            routed_cut
                .loop_momentum_basis()
                .loop_edges
                .contains(&gluon_edge)
        );
        assert_eq!(
            routed_cut
                .loop_momentum_basis()
                .partial_beam_momenta(&cut_bubble.cut_edges()),
            depth_first_cut.partial_beam_momenta(&cut_bubble.cut_edges())
        );
        assert_finalized_cut_routing_matches_reference(&cut_bubble);
    }

    #[test]
    fn routing_validation_survives_numerator_edits_and_checks_metadata_edits() {
        let diagram = one_loop();
        diagram.validate().unwrap();
        let updated = diagram
            .with_numerator_fragments(
                [(
                    VertexId(0),
                    SymbolicTensor::infer(Atom::num(7)).unwrap().into(),
                )],
                [],
            )
            .unwrap();
        updated.loop_momentum_basis().validate(&updated).unwrap();
        let tree_edge = updated.loop_momentum_basis().tree_edges[0];
        // A dummy edge is no interaction leg, so drop the interactions to isolate the routing.
        let changed = updated
            .map_data(
                |_, vertex| DiagramVertex {
                    interaction: None,
                    ..vertex.clone()
                },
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
                    .unwrap()
                    .into();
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
    fn routed_edge_momenta_match_route_expression() {
        for diagram in [one_loop(), sewn_box()] {
            let basis = diagram.loop_momentum_basis();
            let routed = basis.routed_edge_momenta().collect::<Vec<_>>();
            assert_eq!(
                routed.iter().map(|(edge, _)| *edge).collect::<Vec<_>>(),
                basis.edge_signatures.keys().copied().collect::<Vec<_>>()
            );
            for (edge, momentum) in routed {
                assert_eq!(
                    momentum,
                    basis.route_expression(&kinematics_symbols::momentum().call(edge.0))
                );
            }
        }
    }

    #[test]
    fn kinematics_heads_survive_routing_and_external_relabeling() {
        let diagram = one_loop();
        let swap = BTreeMap::from([(0, 1), (1, 0)]);
        let relabeled = diagram.relabel_external_legs(&swap).unwrap();
        for current in [&diagram, &relabeled] {
            let basis = current.loop_momentum_basis();
            let edge = basis.loop_edges[0];
            let routed = basis.route_expression(&kinematics_symbols::momentum().call(edge.0));
            assert_eq!(routed, kinematics_symbols::loop_momentum().call(0));
            let external = basis
                .external_edges
                .iter()
                .enumerate()
                .find(|(_, edge)| !basis.dependent_externals.contains(edge))
                .unwrap();
            let routed = basis.route_expression(&kinematics_symbols::momentum().call(external.1.0));
            assert_eq!(
                routed,
                kinematics_symbols::external_momentum().call(external.0)
            );
        }
        assert_eq!(
            relabeled
                .relabel_external_legs(&swap)
                .unwrap()
                .to_json()
                .unwrap(),
            diagram.to_json().unwrap()
        );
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
            numerator: SymbolicTensor::infer(Atom::one()).unwrap().into(),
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
