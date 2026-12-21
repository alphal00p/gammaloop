//! The owned structural endpoint of generation, before symbolic Feynman rules.
//!
//! Obtained through [`super::DiagramSet::route`]; see that method for an example.

use feynkit_graph::{
    DiagramError, DiagramFinalizationMap, DiagramId, EdgeEndpoints, EdgeId, ExternalLeg,
    FeynmanDiagram, LoopMomentumBasis, VertexId, VertexSlot,
};
use feynkit_model::{ParticleId, VertexRuleId};
use linnet::half_edge::EdgeAccessors;
use linnet::half_edge::involution::{EdgeIndex, Flow, HedgePair, Orientation};

use super::{ExternalStatePosition, FermionSigns};

#[derive(Debug, Clone, Copy)]
pub(super) struct DiagramWeight {
    pub(super) signs: FermionSigns,
    pub(super) sign: i8,
    pub(super) multiplicity: u64,
}

impl DiagramWeight {
    pub(super) fn new(signs: FermionSigns, multiplicity: u64) -> Self {
        let negative = signs.internal_loop_negative
            ^ (signs.include_external_ordering && signs.external_ordering_negative)
            ^ (signs.include_antifermion_spin_sum && signs.antifermion_spin_sum_negative);
        Self {
            signs,
            sign: if negative { -1 } else { 1 },
            multiplicity,
        }
    }
}

/// A finalized physical topology, including its Grassmann sign and momentum basis.
///
/// The exact diagram weight is `sign * multiplicity / automorphism_order`.
/// Local Lorentz/color numerators and external-state projectors have not been
/// constructed. The private geometry owner shares finalization and validation
/// with full Feynman diagrams without exposing unset fragments as physical data.
/// See [`super::DiagramSet::route`] for routing and selection.
#[derive(Debug, Clone)]
pub struct SignedRoutedDiagram {
    pub(super) geometry: FeynmanDiagram,
    pub(super) weight: DiagramWeight,
    pub(super) positions: Vec<ExternalStatePosition>,
    pub(super) frame: DiagramFinalizationMap,
}

/// Structural metadata of one interaction vertex.
#[derive(Debug, Clone, Copy)]
pub struct RoutedVertex<'a> {
    pub name: &'a str,
    pub interaction: Option<VertexRuleId>,
}

/// Structural metadata of one edge in its stored source-to-target orientation.
#[derive(Debug, Clone, Copy)]
pub struct RoutedEdge<'a> {
    pub particle: ParticleId,
    pub directed: bool,
    /// Finalized fermion-flow orientation relative to the stored source-to-target
    /// direction: undirected, or reversed on antiparticle edges so that a drawn
    /// arrow follows the particle line, exactly as in the full Feynman diagram.
    pub orientation: Orientation,
    pub external: Option<&'a ExternalLeg>,
    pub source_slot: VertexSlot,
    pub target_slot: VertexSlot,
    /// Native finalized half-edge at the source end; `None` on an incoming leg.
    pub source_hedge: Option<usize>,
    /// Native finalized half-edge at the target end; `None` on an outgoing leg.
    pub target_hedge: Option<usize>,
}

impl SignedRoutedDiagram {
    pub(super) fn new(
        geometry: FeynmanDiagram,
        weight: DiagramWeight,
        positions: Vec<ExternalStatePosition>,
        frame: DiagramFinalizationMap,
    ) -> Self {
        Self {
            geometry,
            weight,
            positions,
            frame,
        }
    }

    /// Canonical name, if naming was requested. See [`super::DiagramSet::route`].
    pub fn name(&self) -> Option<&str> {
        self.geometry.name()
    }

    /// Compute or reuse the lazy finalized structural ID, independently of naming. See [`super::DiagramSet::route`].
    ///
    /// # Errors
    /// Returns an error if the geometry cannot produce a canonical structural identity.
    pub fn id(&self) -> Result<DiagramId, DiagramError> {
        self.geometry.id()
    }

    /// Grassmann sign of the finalized physical representative. See [`super::DiagramSet::route`].
    pub fn sign(&self) -> i8 {
        self.weight.sign
    }

    /// Exact positive orbit multiplicity. See [`super::DiagramSet::route`].
    pub fn multiplicity(&self) -> u64 {
        self.weight.multiplicity
    }

    /// The denominator of the native diagram's exact symmetry weight.
    pub fn automorphism_order(&self) -> u128 {
        self.geometry.symmetry_factor()
    }

    /// Interaction rules and names in finalized vertex order. See [`super::DiagramSet::route`].
    pub fn vertices(&self) -> impl Iterator<Item = (VertexId, RoutedVertex<'_>)> {
        self.geometry.vertices().map(|(id, data)| {
            (
                id,
                RoutedVertex {
                    name: &data.name,
                    interaction: data.interaction,
                },
            )
        })
    }

    /// Particles, slots and external states in the finalized edge frame. See [`super::DiagramSet::route`].
    pub fn edges(&self) -> impl Iterator<Item = (EdgeId, EdgeEndpoints, RoutedEdge<'_>)> {
        let graph = self.geometry.underlying();
        self.geometry.edges().map(move |(id, ends, data)| {
            let index = EdgeIndex(id.0);
            let (source_hedge, target_hedge) = match graph[&index].1 {
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                    (Some(source.0), Some(sink.0))
                }
                HedgePair::Unpaired {
                    hedge,
                    flow: Flow::Source,
                } => (Some(hedge.0), None),
                HedgePair::Unpaired {
                    hedge,
                    flow: Flow::Sink,
                } => (None, Some(hedge.0)),
            };
            (
                id,
                ends,
                RoutedEdge {
                    particle: data.particle,
                    directed: data.directed,
                    orientation: graph.orientation(index),
                    external: data.external.as_ref(),
                    source_slot: data.source_slot(),
                    target_slot: data.target_slot(),
                    source_hedge,
                    target_hedge,
                },
            )
        })
    }

    /// Independent loop and external carriers, dependent external momenta, and
    /// exact signed coefficients for every edge in its source-to-target frame.
    pub fn loop_momentum_basis(&self) -> &LoopMomentumBasis {
        self.geometry.loop_momentum_basis()
    }

    /// Validate finalized geometry and signed momentum routing. See [`super::DiagramSet::route`].
    ///
    /// # Errors
    /// Returns an error for inconsistent geometry, rule slots, external states, cuts or routing.
    pub fn validate(&self) -> Result<(), DiagramError> {
        self.geometry.validate()
    }
}
