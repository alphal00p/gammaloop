//! Short (compact) DOT: what the compact reader cannot rebuild for one diagram.
//!
//! The writer starts from the keys every diagram needs and those a structural test
//! selects, reads its own graph back with [`FeynmanDiagram::from_compact_dot`], and adds
//! the keys whose value the read did not reproduce, until the read-back diagram equals
//! the written one.

use super::{
    Arc, BTreeMap, BTreeSet, DiagramError, DiagramSerde, DotDiagram, DotGraph, DotKeys, EdgeId,
    ExplicitFactors, ExternalLeg, FeynmanDiagram, NodeIndex, NumeratorSource, ParticleId, VertexId,
    is_unit,
};
use linnet::half_edge::involution::EdgeData;
use linnet::parser::{DotEdgeData, DotHedgeData, DotVertexData, GlobalData};
use std::fmt::Result as FmtResult;
use std::fmt::{Display, Formatter};

/// The conditional keys a short export of one diagram writes beyond the keys every
/// diagram needs: the particles, cut tags, dummy flags, non-unit factors, explicit
/// fragments and spectator cuts.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct CompactKeys {
    graph_name: bool,
    final_state: Option<String>,
    cuts: bool,
    thresholds: bool,
    loop_slots: bool,
    half_edge_order: bool,
    vertex_names: BTreeSet<VertexId>,
    interactions: BTreeSet<VertexId>,
    legs: BTreeSet<EdgeId>,
    leg_names: BTreeSet<EdgeId>,
    directed: BTreeSet<EdgeId>,
    source_slots: BTreeSet<EdgeId>,
    target_slots: BTreeSet<EdgeId>,
    /// The explicit edge numerators whose ports the compact reader would order
    /// differently. Only these and [`ExplicitFactors::stated_edge_interfaces`] state their
    /// interface, since a stated interface opts out of the colour completion of
    /// FeynKit's generator.
    edge_interfaces: BTreeSet<EdgeId>,
}

/// The ports of a serialized interface, unless it declares none: the compact reader
/// infers the empty interface of a scalar.
fn declared_ports(interface: &Option<Vec<String>>) -> Option<&Vec<String>> {
    interface.as_ref().filter(|ports| !ports.is_empty())
}

/// A value the compact reader rebuilt differently from the written diagram.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CompactDifference {
    Name,
    SymmetryFactor,
    OverallFactor,
    Numerator,
    NumeratorPrefactor,
    Projector,
    HalfEdgeOrder,
    LoopMomentumBasis,
    Cuts,
    ThresholdCandidates,
    SpectatorCuts,
    /// Only the structural identity, which follows from the other values.
    Id,
    VertexName(VertexId),
    Interaction(VertexId),
    VertexNumerator(VertexId),
    Endpoints(EdgeId),
    Particle(EdgeId),
    Mass(EdgeId),
    Dummy(EdgeId),
    /// The external leg differs only in its name.
    LegName(EdgeId),
    Leg(EdgeId),
    Directed(EdgeId),
    SourceSlot(EdgeId),
    TargetSlot(EdgeId),
    EdgeNumerator(EdgeId),
}

impl CompactKeys {
    /// The keys a structural test selects: the name of an unnamed diagram, the
    /// interaction of a vertex that its particles do not determine or whose numerator
    /// replaces the rule, and the direction of an edge that differs from its particle's.
    fn initial(diagram: &FeynmanDiagram, explicit: &ExplicitFactors) -> Result<Self, DiagramError> {
        let model = diagram.model();
        let mut keys = Self {
            graph_name: diagram.name.is_none(),
            ..Self::default()
        };
        for (vertex, data) in diagram.vertices() {
            let Some(rule) = data.interaction else {
                continue;
            };
            if explicit.vertices.contains(&vertex)
                || FeynmanDiagram::compact_interaction_matches(
                    model,
                    &diagram.vertex_signature(vertex)?,
                    None,
                ) != [rule.index()]
            {
                keys.interactions.insert(vertex);
            }
        }
        keys.directed = diagram
            .edges()
            .filter(|(_, _, edge)| edge.directed == model.particle_is_self_conjugate(edge.particle))
            .map(|(edge, ..)| edge)
            .collect();
        Ok(keys)
    }

    /// Add every key that states a value the compact reader would otherwise infer.
    fn state_everything(&mut self, diagram: &FeynmanDiagram) {
        let vertices = || diagram.vertices().map(|(vertex, _)| vertex);
        let edges = || diagram.edges().map(|(edge, ..)| edge);
        self.graph_name = true;
        self.final_state = None;
        self.cuts = true;
        self.thresholds = true;
        self.loop_slots = true;
        self.half_edge_order = true;
        self.vertex_names.extend(vertices());
        self.interactions.extend(
            diagram
                .vertices()
                .filter(|(_, vertex)| vertex.interaction.is_some())
                .map(|(vertex, _)| vertex),
        );
        self.legs.extend(
            diagram
                .edges()
                .filter(|(_, _, edge)| edge.external.is_some())
                .map(|(edge, ..)| edge),
        );
        self.directed.extend(edges());
        self.source_slots.extend(edges());
        self.target_slots.extend(edges());
    }

    /// Add the key that carries `difference`, if a key can.
    fn add(
        &mut self,
        diagram: &FeynmanDiagram,
        difference: CompactDifference,
    ) -> Result<(), DiagramError> {
        match difference {
            CompactDifference::Name => self.graph_name = true,
            // A loop momentum basis is the routing its ordered loop edges determine.
            CompactDifference::LoopMomentumBasis => self.loop_slots = true,
            CompactDifference::Cuts if self.final_state.is_none() && !self.cuts => {
                self.final_state = Some(diagram.compact_final_state()?);
            }
            CompactDifference::Cuts => {
                self.final_state = None;
                self.cuts = true;
            }
            CompactDifference::ThresholdCandidates => self.thresholds = true,
            CompactDifference::HalfEdgeOrder => self.half_edge_order = true,
            CompactDifference::VertexName(vertex) => {
                self.vertex_names.insert(vertex);
            }
            CompactDifference::Interaction(vertex) => {
                self.interactions.insert(vertex);
            }
            CompactDifference::LegName(edge) => {
                self.leg_names.insert(edge);
            }
            CompactDifference::Leg(edge) => {
                self.legs.insert(edge);
            }
            CompactDifference::Directed(edge) => {
                self.directed.insert(edge);
            }
            CompactDifference::SourceSlot(edge) => {
                self.source_slots.insert(edge);
            }
            CompactDifference::TargetSlot(edge) => {
                self.target_slots.insert(edge);
            }
            CompactDifference::EdgeNumerator(edge) => {
                self.edge_interfaces.insert(edge);
            }
            // Written whenever they matter, or carried by the DOT structure, so no
            // further key corrects them.
            CompactDifference::SymmetryFactor
            | CompactDifference::OverallFactor
            | CompactDifference::Numerator
            | CompactDifference::NumeratorPrefactor
            | CompactDifference::Projector
            | CompactDifference::SpectatorCuts
            | CompactDifference::Id
            | CompactDifference::VertexNumerator(_)
            | CompactDifference::Endpoints(_)
            | CompactDifference::Particle(_)
            | CompactDifference::Mass(_)
            | CompactDifference::Dummy(_) => {}
        }
        Ok(())
    }
}

impl Display for CompactDifference {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> FmtResult {
        match self {
            Self::Name => write!(formatter, "the diagram name"),
            Self::SymmetryFactor => write!(formatter, "the symmetry factor"),
            Self::OverallFactor => write!(formatter, "the overall factor"),
            Self::Numerator => write!(formatter, "the aggregate numerator"),
            Self::NumeratorPrefactor => write!(formatter, "the numerator prefactor"),
            Self::Projector => write!(formatter, "the projector"),
            Self::HalfEdgeOrder => write!(formatter, "the half-edge order"),
            Self::LoopMomentumBasis => write!(formatter, "the loop momentum basis"),
            Self::Cuts => write!(formatter, "the physical cuts"),
            Self::ThresholdCandidates => write!(formatter, "the threshold candidates"),
            Self::SpectatorCuts => write!(formatter, "the spectator cuts"),
            Self::Id => write!(formatter, "the diagram id"),
            Self::VertexName(vertex) => write!(formatter, "the name of vertex {}", vertex.0),
            Self::Interaction(vertex) => {
                write!(formatter, "the interaction of vertex {}", vertex.0)
            }
            Self::VertexNumerator(vertex) => {
                write!(formatter, "the numerator of vertex {}", vertex.0)
            }
            Self::Endpoints(edge) => write!(formatter, "the endpoints of edge {}", edge.0),
            Self::Particle(edge) => write!(formatter, "the particle of edge {}", edge.0),
            Self::Mass(edge) => write!(formatter, "the mass of edge {}", edge.0),
            Self::Dummy(edge) => write!(formatter, "whether edge {} is a dummy", edge.0),
            Self::LegName(edge) => write!(formatter, "the leg name of edge {}", edge.0),
            Self::Leg(edge) => write!(formatter, "the external leg of edge {}", edge.0),
            Self::Directed(edge) => write!(formatter, "the direction of edge {}", edge.0),
            Self::SourceSlot(edge) => write!(formatter, "the source slot of edge {}", edge.0),
            Self::TargetSlot(edge) => write!(formatter, "the target slot of edge {}", edge.0),
            Self::EdgeNumerator(edge) => write!(formatter, "the numerator of edge {}", edge.0),
        }
    }
}

impl CompactDifference {
    /// The values in `differences`, for an error message.
    fn describe(differences: &[Self]) -> String {
        let values = differences.iter().map(Self::to_string).collect::<Vec<_>>();
        format!(
            "the compact reader rebuilds {} differently",
            values.join(", ")
        )
    }

    /// Every value of `expected` that `actual` does not reproduce.
    fn between(expected: &DiagramSerde, actual: &DiagramSerde) -> Vec<Self> {
        let mut differences = [
            (Self::Name, expected.name != actual.name),
            (
                Self::SymmetryFactor,
                expected.symmetry_factor != actual.symmetry_factor,
            ),
            (
                Self::OverallFactor,
                expected.overall_factor != actual.overall_factor,
            ),
            (
                Self::Numerator,
                (
                    &expected.numerator,
                    expected.numerator_source,
                    &expected.num_interface,
                ) != (
                    &actual.numerator,
                    actual.numerator_source,
                    &actual.num_interface,
                ),
            ),
            (
                Self::NumeratorPrefactor,
                (
                    &expected.numerator_prefactor,
                    &expected.numerator_prefactor_interface,
                ) != (
                    &actual.numerator_prefactor,
                    &actual.numerator_prefactor_interface,
                ),
            ),
            (
                Self::Projector,
                (&expected.projector, &expected.projector_interface)
                    != (&actual.projector, &actual.projector_interface),
            ),
            (
                Self::HalfEdgeOrder,
                expected.half_edge_order != actual.half_edge_order,
            ),
            (
                Self::LoopMomentumBasis,
                expected.loop_momentum_basis != actual.loop_momentum_basis,
            ),
            (Self::Cuts, expected.cuts != actual.cuts),
            (
                Self::ThresholdCandidates,
                expected.topology_threshold_candidates != actual.topology_threshold_candidates,
            ),
            (
                Self::SpectatorCuts,
                expected.spectator_cuts != actual.spectator_cuts,
            ),
        ]
        .into_iter()
        .filter_map(|(difference, differs)| differs.then_some(difference))
        .collect::<Vec<_>>();
        for (vertex, (want, got)) in expected.vertices.iter().zip(&actual.vertices).enumerate() {
            let vertex = VertexId(vertex);
            differences.extend(
                [
                    (Self::VertexName(vertex), want.name != got.name),
                    (
                        Self::Interaction(vertex),
                        want.interaction != got.interaction,
                    ),
                    (
                        Self::VertexNumerator(vertex),
                        (&want.numerator, &want.num_interface)
                            != (&got.numerator, &got.num_interface),
                    ),
                ]
                .into_iter()
                .filter_map(|(difference, differs)| differs.then_some(difference)),
            );
        }
        for (edge, ((want_ends, want), (got_ends, got))) in
            expected.edges.iter().zip(&actual.edges).enumerate()
        {
            let edge = EdgeId(edge);
            let leg = match (&want.external, &got.external) {
                (Some(want), Some(got))
                    if *got
                        == (ExternalLeg {
                            name: got.name.clone(),
                            ..want.clone()
                        }) =>
                {
                    Self::LegName(edge)
                }
                _ => Self::Leg(edge),
            };
            differences.extend(
                [
                    (Self::Endpoints(edge), want_ends != got_ends),
                    (Self::Particle(edge), want.particle != got.particle),
                    (Self::Mass(edge), want.mass != got.mass),
                    (Self::Dummy(edge), want.is_dummy != got.is_dummy),
                    (leg, want.external != got.external),
                    (
                        Self::Directed(edge),
                        (want.directed, want.orientation) != (got.directed, got.orientation),
                    ),
                    (Self::SourceSlot(edge), want.source_slot != got.source_slot),
                    (Self::TargetSlot(edge), want.target_slot != got.target_slot),
                    (
                        Self::EdgeNumerator(edge),
                        (&want.numerator, &want.num_interface)
                            != (&got.numerator, &got.num_interface),
                    ),
                ]
                .into_iter()
                .filter_map(|(difference, differs)| differs.then_some(difference)),
            );
        }
        if differences.is_empty() && expected != actual {
            differences.push(Self::Id);
        }
        differences
    }
}

impl FeynmanDiagram {
    /// Short (compact) DOT of this diagram, for [`DotDiagram::from_dot`] to read back.
    ///
    /// `explicit` names the numerator fragments and the projector the model's Feynman
    /// rules would not rebuild, for example as FeynKit's generator computes them; they
    /// are written, and every other fragment and an unnamed projector are left to the
    /// rules. Fragments the rules never fill, those of a vertex without an interaction
    /// and the non-unit ones of dummy edges, are always written.
    ///
    /// Every other key is written when the compact reader would not rebuild its value
    /// for this diagram, which the writer checks by reading its text back: with the
    /// omitted fragments filled in, the read diagram equals this one in every value,
    /// including its edge and half-edge indices. So `to_dot()` of the diagram read back
    /// and completed by the model's rules equals this diagram's. Some of these values
    /// carry no physics but are part of the diagram, for example the slot FeynKit's
    /// generator leaves on the missing endpoint of an external leg. A cross section is
    /// written sewn, with `is_cut` on each initial-state edge.
    ///
    /// The returned graph is indexed like this diagram: node `n` is vertex `n` and edge
    /// `e` is edge `e`, so an application can add its own statements by index. Nodes
    /// are named after their vertices, or `v{index}` with [`DotKeys::FEYNKIT_NAME`]
    /// when the name is shared or reserved for a dangling endpoint. The application
    /// must not write FeynKit's keys ([`DotDiagram::COMPACT_KEYS`]). The one exception is
    /// the shared [`DotKeys::NAME`], which on an external leg names the leg: this writer
    /// omits it when the leg has FeynKit's default name `ext{k}`, and an application
    /// whose own default differs may then write it, with that same value.
    ///
    /// ```
    /// # use std::sync::Arc;
    /// # use feynkit_graph::{DiagramError, DotDiagram, ExplicitFactors, FeynmanDiagram};
    /// # use feynkit_model::Model;
    /// # fn main() -> Result<(), DiagramError> {
    /// let model = Arc::new(Model::from_json(include_str!(
    ///     "../../feynkit-model/tests/fixtures/scalars_2p_3p.json"
    /// ))?);
    /// let input = r#"digraph bubble { ext [style=invis];
    ///     ext -> a [particle=scalar_1]; a -> b [particle=scalar_1];
    ///     a -> b [particle=scalar_1]; b -> ext [particle=scalar_1]; }"#;
    /// let diagram = FeynmanDiagram::from_dot(Arc::clone(&model), input)?;
    /// let short = diagram.to_compact_dot_graph(&ExplicitFactors::default())?.debug_dot();
    /// // Every value follows from the particles.
    /// assert!(!short.contains("lmb_id") && !short.contains("int_id"));
    /// let restored = DotDiagram::from_dot(model, &short)?.diagram;
    /// assert_eq!(restored.to_dot()?, diagram.to_dot()?);
    /// # Ok(()) }
    /// ```
    ///
    /// # Errors
    /// Returns [`DiagramError::CompactReread`] when the written graph does not read back,
    /// and [`DiagramError::CompactUnrepresentable`] when it reads back as another
    /// diagram that no further key corrects, besides the errors of serializing the
    /// diagram's expressions.
    pub fn to_compact_dot_graph(
        &self,
        explicit: &ExplicitFactors,
    ) -> Result<DotGraph, DiagramError> {
        let expected = self.serde_view()?;
        let explicit = self.compact_explicit_factors(explicit);
        let mut keys = CompactKeys::initial(self, &explicit)?;
        // Every round either returns or adds keys, and there are finitely many.
        loop {
            let dot = self.compact_dot_graph(&expected, &explicit, &keys)?;
            // Read the written text back, so that the check covers what a file holds.
            let parsed = DotGraph::from_string(dot.debug_dot()).map_err(|error| {
                DiagramError::CompactReread {
                    source: Box::new(DiagramError::DotParse(error.to_string())),
                }
            })?;
            let previous = keys.clone();
            match Self::from_compact_dot(self.model_arc(), parsed) {
                Ok(reread) => {
                    let differences = self.reread_differences(reread, &explicit, &expected)?;
                    if differences.is_empty() {
                        return Ok(dot);
                    }
                    for difference in &differences {
                        keys.add(self, *difference)?;
                    }
                    if keys == previous {
                        return Err(DiagramError::CompactUnrepresentable {
                            reason: CompactDifference::describe(&differences),
                        });
                    }
                }
                // A value the reader infers differently can also make it refuse the
                // graph, for example a final state that selects no cut: state every
                // value it would otherwise infer before giving up.
                Err(source) => {
                    keys.state_everything(self);
                    if keys == previous {
                        return Err(DiagramError::CompactReread {
                            source: Box::new(source),
                        });
                    }
                }
            }
        }
    }

    /// `explicit` with the fragments the model's rules never fill: those of vertices
    /// without an interaction and the non-unit ones of dummy edges.
    fn compact_explicit_factors(&self, explicit: &ExplicitFactors) -> ExplicitFactors {
        let mut explicit = explicit.clone();
        explicit.vertices.extend(
            self.vertices()
                .filter(|(_, vertex)| vertex.interaction.is_none())
                .map(|(vertex, _)| vertex),
        );
        explicit.edges.extend(
            self.edges()
                .filter(|(_, _, edge)| edge.is_dummy && !is_unit(&edge.numerator))
                .map(|(edge, ..)| edge),
        );
        explicit
    }

    /// The particles of the non-dummy endpoints at `vertex` as the compact reader matches
    /// them against interactions, sorted: an edge's particle at its target, its
    /// antiparticle at its source.
    fn vertex_signature(&self, vertex: VertexId) -> Result<Vec<ParticleId>, DiagramError> {
        let mut signature = Vec::new();
        for (_, endpoints, edge) in self.edges().filter(|(_, _, edge)| !edge.is_dummy) {
            if endpoints.source == Some(vertex) {
                signature.push(self.model.particle_by_id(edge.particle)?.antiparticle);
            }
            if endpoints.target == Some(vertex) {
                signature.push(edge.particle);
            }
        }
        signature.sort();
        Ok(signature)
    }

    /// The `final_state` alternatives that select exactly the particle contents of this
    /// diagram's cuts.
    fn compact_final_state(&self) -> Result<String, DiagramError> {
        let alternatives = self
            .cuts
            .iter()
            .map(|cut| {
                let mut particles = self.cut_particles(cut)?;
                particles.sort();
                particles
                    .into_iter()
                    .map(|particle| Ok(self.model.particle_by_id(particle)?.name.clone()))
                    .collect::<Result<Vec<_>, DiagramError>>()
                    .map(|names| names.join(","))
            })
            .collect::<Result<BTreeSet<_>, _>>()?;
        Ok(alternatives.into_iter().collect::<Vec<_>>().join("|"))
    }

    /// The DOT node identifier of every vertex: its name, unless another vertex shares
    /// it or it names the invisible endpoint of a dangling edge, and `v{index}` then.
    fn compact_vertex_identifiers(&self) -> BTreeMap<VertexId, String> {
        let reserved = self
            .edges()
            .filter(|(_, endpoints, _)| endpoints.source.is_none() || endpoints.target.is_none())
            .map(|(edge, ..)| format!("ext{}", edge.0))
            .collect::<BTreeSet<_>>();
        let mut uses = BTreeMap::<&str, usize>::new();
        for (_, vertex) in self.vertices() {
            *uses.entry(&vertex.name).or_default() += 1;
        }
        let own = |name: &str| uses[name] == 1 && !reserved.contains(name);
        let mut taken = (self.vertices())
            .filter(|(_, vertex)| own(&vertex.name))
            .map(|(_, vertex)| vertex.name.clone())
            .collect::<BTreeSet<_>>();
        self.vertices()
            .map(|(id, vertex)| {
                if own(&vertex.name) {
                    return (id, vertex.name.clone());
                }
                let mut identifier = format!("v{}", id.0);
                while taken.contains(&identifier) || reserved.contains(&identifier) {
                    identifier.push('_');
                }
                taken.insert(identifier.clone());
                (id, identifier)
            })
            .collect()
    }

    /// The compact DOT graph of this diagram with the keys of `keys`.
    fn compact_dot_graph(
        &self,
        expected: &DiagramSerde,
        explicit: &ExplicitFactors,
        keys: &CompactKeys,
    ) -> Result<DotGraph, DiagramError> {
        let mut statements = BTreeMap::new();
        let mut graph_key = |key: &str, value: String| {
            statements.insert(key.to_owned(), value);
        };
        if expected.overall_factor != "1" {
            graph_key(DotKeys::OVERALL_FACTOR, expected.overall_factor.clone());
        }
        if expected.numerator_prefactor != "1"
            || declared_ports(&expected.numerator_prefactor_interface).is_some()
        {
            graph_key(DotKeys::NUM, expected.numerator_prefactor.clone());
            if let Some(interface) = declared_ports(&expected.numerator_prefactor_interface) {
                graph_key(
                    DotKeys::NUMERATOR_PREFACTOR_INTERFACE,
                    serde_json::to_string(interface)?,
                );
            }
        }
        if explicit.projector {
            graph_key(DotKeys::PROJECTOR, expected.projector.clone());
            if let Some(interface) = declared_ports(&expected.projector_interface) {
                graph_key(
                    DotKeys::PROJECTOR_INTERFACE,
                    serde_json::to_string(interface)?,
                );
            }
        }
        if expected.symmetry_factor != 1 {
            graph_key(
                DotKeys::SYMMETRY_FACTOR,
                expected.symmetry_factor.to_string(),
            );
        }
        if keys.graph_name {
            graph_key(DotKeys::FEYNKIT_NAME, serde_json::to_string(&self.name)?);
        }
        if expected.numerator_source == NumeratorSource::Explicit {
            graph_key(DotKeys::NUMERATOR, expected.numerator.clone());
            if let Some(interface) = declared_ports(&expected.num_interface) {
                graph_key(DotKeys::NUM_INTERFACE, serde_json::to_string(interface)?);
            }
        }
        if let Some(final_state) = &keys.final_state {
            graph_key(DotKeys::FINAL_STATE, final_state.clone());
        }
        if keys.half_edge_order {
            let order = self.half_edges().collect::<Vec<_>>();
            graph_key(DotKeys::HALF_EDGE_ORDER, serde_json::to_string(&order)?);
        }
        if keys.cuts {
            graph_key(DotKeys::CUTS, serde_json::to_string(&self.cuts)?);
        }
        if keys.thresholds {
            graph_key(
                DotKeys::TOPOLOGY_THRESHOLD_CANDIDATES,
                serde_json::to_string(&self.topology_threshold_candidates)?,
            );
        }
        if !self.spectator_cuts.is_empty() {
            graph_key(
                DotKeys::SPECTATOR_CUTS,
                serde_json::to_string(&self.spectator_cuts)?,
            );
        }
        let global_data = GlobalData {
            name: self.name.clone().unwrap_or_default(),
            payload: None,
            statements,
            edge_statements: BTreeMap::new(),
            node_statements: BTreeMap::new(),
        };
        let loop_slots = if keys.loop_slots {
            (self.loop_momentum_basis.loop_edges.iter())
                .enumerate()
                .map(|(slot, edge)| (*edge, slot))
                .collect()
        } else {
            BTreeMap::new()
        };
        let mut graph = self.graph.map_data_ref_result(
            |_, _, _| Ok(DotVertexData::empty()),
            |_, index, _, edge| {
                let id = EdgeId(index.0);
                let (endpoints, serialized) = &expected.edges[id.0];
                let mut data = DotEdgeData::empty();
                let edge_data = edge.data;
                data.add_statement(
                    DotKeys::PARTICLE,
                    &self.model.particle_by_id(edge_data.particle)?.name,
                );
                if let Some(mass) = &serialized.mass {
                    data.add_statement(DotKeys::MASS, mass);
                }
                let internal = endpoints.source.is_some() && endpoints.target.is_some();
                if let Some(leg) = edge_data.external.as_ref().filter(|_| internal) {
                    data.add_statement(DotKeys::IS_CUT, leg.connection);
                }
                if edge_data.is_dummy {
                    data.add_statement(DotKeys::IS_DUMMY, true);
                }
                if let Some(slot) = loop_slots.get(&id) {
                    data.add_statement(DotKeys::LMB_ID, slot);
                }
                if let Some(leg) = &edge_data.external
                    && keys.leg_names.contains(&id)
                {
                    data.add_statement(DotKeys::NAME, &leg.name);
                }
                if keys.legs.contains(&id) {
                    data.add_statement(
                        DotKeys::EXTERNAL,
                        serde_json::to_string(&edge_data.external)?,
                    );
                }
                if keys.directed.contains(&id) {
                    data.add_statement(DotKeys::DIRECTED, edge_data.directed);
                }
                if keys.source_slots.contains(&id) {
                    data.add_statement(DotKeys::SOURCE_SLOT, edge_data.source_slot.0);
                }
                if keys.target_slots.contains(&id) {
                    data.add_statement(DotKeys::TARGET_SLOT, edge_data.target_slot.0);
                }
                if internal && edge_data.external.is_none() && explicit.edges.contains(&id) {
                    data.add_statement(DotKeys::NUM, &serialized.numerator);
                    let interface = declared_ports(&serialized.num_interface);
                    if explicit.stated_edge_interfaces.contains(&id)
                        || keys.edge_interfaces.contains(&id)
                    {
                        data.add_statement(
                            DotKeys::NUM_INTERFACE,
                            serde_json::to_string(interface.map_or(&[][..], Vec::as_slice))?,
                        );
                    }
                }
                Ok::<_, DiagramError>(EdgeData {
                    orientation: edge.orientation,
                    data,
                })
            },
            |_| Ok(DotHedgeData::default()),
        )?;
        for (id, identifier) in self.compact_vertex_identifiers() {
            let vertex = &self.graph[NodeIndex(id.0)];
            let serialized = &expected.vertices[id.0];
            let data = &mut graph[NodeIndex(id.0)];
            if identifier != vertex.name || keys.vertex_names.contains(&id) {
                data.add_statement(DotKeys::FEYNKIT_NAME, &vertex.name);
            }
            data.name = Some(identifier);
            if explicit.vertices.contains(&id) {
                data.add_statement(DotKeys::NUM, &serialized.numerator);
                if let Some(interface) = declared_ports(&serialized.num_interface) {
                    data.add_statement(DotKeys::NUM_INTERFACE, serde_json::to_string(interface)?);
                }
            }
            if let Some(rule) = vertex.interaction
                && keys.interactions.contains(&id)
            {
                data.add_statement(DotKeys::INT_ID, &self.model.vertex_rule_by_id(rule)?.name);
            }
        }
        Ok(DotGraph { global_data, graph })
    }

    /// The values of this diagram that `reread`, the read-back of its compact DOT, does
    /// not reproduce once completed as the model's rules would: with this diagram's
    /// fragments where `explicit` leaves them to the rules, its projector unless
    /// explicit, and the aggregate numerator its input stated.
    fn reread_differences(
        &self,
        reread: DotDiagram,
        explicit: &ExplicitFactors,
        expected: &DiagramSerde,
    ) -> Result<Vec<CompactDifference>, DiagramError> {
        let DotDiagram {
            diagram,
            numerator,
            source_map,
            ..
        } = reread;
        let renumbered = source_map
            .edges()
            .iter()
            .enumerate()
            .any(|(index, edge)| edge.0 != index)
            || (source_map.vertices().iter().enumerate())
                .any(|(index, vertex)| *vertex != Some(VertexId(index)))
            || !(diagram.edges().map(|(_, endpoints, _)| endpoints))
                .eq(expected.edges.iter().map(|(endpoints, _)| *endpoints));
        if renumbered {
            return Err(DiagramError::CompactUnrepresentable {
                reason: "the compact reader renumbers its vertices or edges".into(),
            });
        }
        // Fragments of another half-edge frame do not compare.
        if !(diagram.half_edges()).eq(expected.half_edge_order.iter().copied()) {
            return Ok(vec![CompactDifference::HalfEdgeOrder]);
        }
        let vertices = self
            .vertices()
            .filter(|(vertex, _)| !explicit.vertices.contains(vertex))
            .map(|(vertex, data)| (vertex, Arc::clone(&data.numerator)))
            .collect::<Vec<_>>();
        let edges = self
            .edges()
            .filter(|(edge, _, data)| {
                !explicit.edges.contains(edge) && data.external.is_none() && !data.is_dummy
            })
            .map(|(edge, _, data)| (edge, Arc::clone(&data.numerator)))
            .collect::<Vec<_>>();
        let mut diagram = diagram.with_numerator_fragments(vertices, edges)?;
        if !explicit.projector {
            diagram = diagram.with_projector(self.projector.clone());
        }
        if let Some(numerator) = numerator {
            diagram = numerator.apply(diagram)?;
        }
        Ok(CompactDifference::between(expected, &diagram.serde_view()?))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::{cut_scalar_bubble, one_loop, one_loop_reordered, scalar_model};
    use crate::{Atom, DiagramEdge, DiagramVertex, ExternalLeg, ExternalState, NumeratorInterface};

    /// The short DOT text of `diagram`, after checking that it reads back to `diagram`
    /// with unchanged indices.
    fn short(diagram: &FeynmanDiagram) -> String {
        let text = diagram
            .to_compact_dot_graph(&ExplicitFactors::default())
            .unwrap()
            .debug_dot();
        let restored = DotDiagram::from_dot(diagram.model_arc(), &text).unwrap();
        assert!(
            (restored.source_map.edges().iter().enumerate()).all(|(index, edge)| edge.0 == index)
        );
        assert_eq!(
            restored.diagram.to_dot().unwrap(),
            diagram.to_dot().unwrap()
        );
        text
    }

    /// An external leg named after its index, with its own connection.
    fn leg(particle: ParticleId, index: usize, state: ExternalState) -> DiagramEdge {
        let mut edge = DiagramEdge::new(particle, false);
        edge.external = Some(ExternalLeg {
            name: format!("ext{index}"),
            index,
            state,
            connection: index,
        });
        edge
    }

    /// The FeynKit keys written in `text`, beside the particles every edge carries.
    fn keys(text: &str) -> BTreeSet<String> {
        let parsed: DotGraph = DotGraph::from_string(text).unwrap();
        let statements = (parsed.iter_nodes().map(|(_, _, node)| &node.statements))
            .chain(
                parsed
                    .iter_edges()
                    .map(|(_, _, edge)| &edge.data.statements),
            )
            .chain([&parsed.global_data.statements]);
        statements
            .flat_map(|statements| statements.keys())
            .filter(|key| *key != DotKeys::PARTICLE)
            .cloned()
            .collect()
    }

    #[test]
    fn short_dot_writes_only_what_the_compact_reader_cannot_rebuild() {
        // Every value of the scalar bubble follows from its particles, but its legs
        // have names of their own.
        assert_eq!(
            keys(&short(&one_loop())),
            BTreeSet::from([DotKeys::NAME.to_owned()])
        );
        // Legs whose momentum labels differ from the reader's choice are written whole,
        // as are interaction slots that differ from it. A cross section is sewn, with
        // `is_cut` on its initial state.
        assert_eq!(
            keys(&short(&one_loop_reordered())),
            BTreeSet::from(
                [
                    DotKeys::EXTERNAL,
                    DotKeys::SOURCE_SLOT,
                    DotKeys::TARGET_SLOT
                ]
                .map(str::to_owned)
            )
        );
        let cross_section = short(&cut_scalar_bubble());
        assert!(keys(&cross_section).contains(DotKeys::IS_CUT));
        assert!(!cross_section.contains("style=invis"));
    }

    #[test]
    fn short_dot_states_cuts_and_thresholds_the_enumeration_would_not_rebuild() {
        let two_loop = FeynmanDiagram::from_dot(
            scalar_model(),
            r#"digraph two_loop {
                ext [style=invis];
                ext -> a [particle="phi", is_cut=0];
                d -> ext [particle="phi", is_cut=0];
                a -> b [particle="phi"];
                a -> c [particle="phi"];
                b -> c [particle="phi"];
                b -> d [particle="phi"];
                c -> d [particle="phi"];
            }"#,
        )
        .unwrap();
        let two_particle = (two_loop.cuts().iter())
            .filter(|cut| cut.cut.len() == 2)
            .cloned()
            .collect::<Vec<_>>();
        // The two-particle cuts are those of a final state.
        let selected = two_loop.clone().with_cuts(two_particle.clone()).unwrap();
        let written = keys(&short(&selected));
        assert!(written.contains(DotKeys::FINAL_STATE) && !written.contains(DotKeys::CUTS));
        // One of them is not, nor is an emptied threshold inventory.
        let stated = two_loop
            .with_cuts(two_particle[..1].to_vec())
            .unwrap()
            .with_topology_threshold_candidates(Vec::new())
            .unwrap();
        let written = keys(&short(&stated));
        assert!(written.contains(DotKeys::CUTS) && !written.contains(DotKeys::FINAL_STATE));
        assert!(written.contains(DotKeys::TOPOLOGY_THRESHOLD_CANDIDATES));
    }

    #[test]
    fn short_dot_names_vertices_apart_from_dangling_endpoints() {
        // Linnet writes the missing endpoint of edge `n` as node `ext{n}`.
        let model = scalar_model();
        let rule = model.vertex_rule_id("V_1").unwrap();
        let particle = model.particle_id("phi").unwrap();
        let mut builder = FeynmanDiagram::builder(Arc::clone(&model), "clash");
        let left = builder.add_vertex(DiagramVertex::interaction("ext0", rule));
        let right = builder.add_vertex(DiagramVertex::interaction("ext3", rule));
        builder
            .add_edge(None, left, leg(particle, 0, ExternalState::Incoming))
            .unwrap();
        builder
            .add_edge(left, right, DiagramEdge::new(particle, false))
            .unwrap();
        builder
            .add_edge(left, right, DiagramEdge::new(particle, false))
            .unwrap();
        builder
            .add_edge(right, None, leg(particle, 1, ExternalState::Outgoing))
            .unwrap();
        let diagram = builder.build().unwrap();
        assert!(keys(&short(&diagram)).contains(DotKeys::FEYNKIT_NAME));
    }

    #[test]
    fn short_dot_refuses_what_compact_dot_cannot_state() {
        let model = scalar_model();
        let rule = model.vertex_rule_id("V_1").unwrap();
        let particle = model.particle_id("phi").unwrap();
        let dummy = |numerator: i64| {
            let mut edge = DiagramEdge::new(particle, false);
            edge.is_dummy = true;
            edge.numerator =
                Arc::new(NumeratorInterface::admit(Atom::num(numerator), None).unwrap());
            edge
        };
        // The compact reader takes no numerator for a dangling edge.
        let mut builder = FeynmanDiagram::builder(Arc::clone(&model), "dummy");
        let left = builder.add_vertex(DiagramVertex::interaction("left", rule));
        let right = builder.add_vertex(DiagramVertex::interaction("right", rule));
        builder
            .add_edge(None, left, leg(particle, 0, ExternalState::Incoming))
            .unwrap();
        for _ in 0..2 {
            builder
                .add_edge(left, right, DiagramEdge::new(particle, false))
                .unwrap();
        }
        builder
            .add_edge(right, None, leg(particle, 1, ExternalState::Outgoing))
            .unwrap();
        builder.add_edge(left, None, dummy(3)).unwrap();
        match builder
            .build()
            .unwrap()
            .to_compact_dot_graph(&ExplicitFactors::default())
        {
            Err(DiagramError::CompactUnrepresentable { reason })
                if reason.contains("the numerator of edge 4") => {}
            other => panic!("expected the dangling numerator to be refused: {other:?}"),
        }
        // Nor does it match an interaction with more legs than a vertex's other edges.
        let mut builder = FeynmanDiagram::builder(Arc::clone(&model), "short");
        let vertex = builder.add_vertex(DiagramVertex::interaction("v", rule));
        builder
            .add_edge(None, vertex, leg(particle, 0, ExternalState::Incoming))
            .unwrap();
        builder
            .add_edge(vertex, None, leg(particle, 1, ExternalState::Outgoing))
            .unwrap();
        builder.add_edge(vertex, None, dummy(1)).unwrap();
        assert!(matches!(
            builder
                .build()
                .unwrap()
                .to_compact_dot_graph(&ExplicitFactors::default()),
            Err(DiagramError::CompactReread { .. })
        ));
    }

    #[test]
    fn short_dot_states_loop_edges_the_canonical_basis_does_not_choose() {
        let bubble = one_loop();
        let [canonical] = bubble.loop_momentum_basis().loop_edges[..] else {
            panic!("the bubble has one loop");
        };
        let other = EdgeId(3 - canonical.0);
        let rerouted = bubble.with_loop_momentum_edges(&[other]).unwrap();
        assert!(keys(&short(&rerouted)).contains(DotKeys::LMB_ID));
    }

    #[test]
    fn short_dot_states_an_initial_state_order_its_tags_do_not_give() {
        // Two beams whose incoming half-edges come in the order of their tags...
        let beams = FeynmanDiagram::from_dot(
            scalar_model(),
            r#"digraph beams {
                b -> a [id=0, particle="phi", is_cut=1];
                d -> c [id=1, particle="phi", is_cut=0];
                a -> c [id=2, particle="phi"];
                a -> d [id=3, particle="phi"];
                c -> b [id=4, particle="phi"];
                d -> b [id=5, particle="phi"];
            }"#,
        )
        .unwrap();
        // ... relabelled by edge order, as an application's export may number them.
        let relabelled = beams
            .map_data(
                |_, vertex| vertex.clone(),
                |edge, _, data| {
                    let mut data = data.clone();
                    if let Some(leg) = &mut data.external {
                        leg.index = edge.0;
                        leg.connection = edge.0;
                        leg.name = format!("ext{}", edge.0);
                    }
                    data
                },
            )
            .unwrap();
        relabelled.validate().unwrap();
        assert!(keys(&short(&relabelled)).contains(DotKeys::HALF_EDGE_ORDER));
    }
}
