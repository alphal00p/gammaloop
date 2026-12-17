//! Short (compact) DOT: what the compact reader cannot rebuild for one diagram.
//!
//! Rather than exporting the full diagram and reparsing text in a loop, the writer runs
//! the compact reader's own shared inference rules directly on the diagram and emits
//! exactly the keys whose values the reader would not reproduce (including explicit
//! factors, non-default slots/legs/cuts/half-edge order, and non-canonical loop bases).
//! Derived aggregate numerators are never composed or serialized because compact DOT
//! omits them.

use super::{
    Atom, AtomCore, BTreeMap, BTreeSet, DiagramEndpoint, DiagramError, DotGraph, DotKeys, EdgeId,
    ExplicitFactors, ExternalState, FeynmanDiagram, IoWrite, NodeIndex, NumeratorInterface,
    NumeratorSource, ParticleId, SourceNotationCache, SymbolicTensor, VertexId, VertexSlot,
    is_unit,
};
use linnet::half_edge::involution::{EdgeData, EdgeIndex, Orientation};
use linnet::parser::{DotEdgeData, DotHedgeData, DotVertexData, GlobalData};
use spenso::structure::partial::PartialStructure;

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

/// Exported canonical text and optional port list for one symbolic fragment that compact
/// DOT actually writes.
struct ExportedFactor {
    text: String,
    interface: Option<Vec<String>>,
}

/// Only the symbolic factors compact DOT writes (never a derived aggregate or rule-filled
/// local fragments).
struct CompactFactors {
    overall_factor: Option<String>,
    numerator_prefactor: Option<ExportedFactor>,
    projector: Option<ExportedFactor>,
    explicit_numerator: Option<ExportedFactor>,
    vertices: BTreeMap<VertexId, ExportedFactor>,
    edges: BTreeMap<EdgeId, ExportedFactor>,
}

/// The ports of a serialized interface, unless it declares none: the compact reader
/// infers the empty interface of a scalar.
fn declared_ports(interface: &Option<Vec<String>>) -> Option<&Vec<String>> {
    interface.as_ref().filter(|ports| !ports.is_empty())
}

fn next_free(next: &mut usize, taken: &BTreeSet<usize>) -> usize {
    while taken.contains(next) {
        *next += 1;
    }
    *next += 1;
    *next - 1
}

fn export_checked_factor(
    tensor: &SymbolicTensor<PartialStructure>,
    cache: &mut Option<&mut SourceNotationCache>,
) -> Result<(Atom, ExportedFactor), DiagramError> {
    let source = match cache.as_deref_mut() {
        Some(cache) => cache.checked_fragment(tensor)?,
        None => NumeratorInterface::checked_source(tensor)?,
    };
    let expr = source.expression.clone();
    let text = match cache.as_deref_mut() {
        Some(cache) => cache.fragment_text(source.expression),
        None => source.expression.to_canonical_string(),
    };
    let interface = source
        .interface
        .map(|interface| interface.canonical_port_strings());
    Ok((expr, ExportedFactor { text, interface }))
}

impl FeynmanDiagram {
    /// Short (compact) DOT of this diagram, for [`crate::DotDiagram::from_dot`] to read back.
    ///
    /// `explicit` names the numerator fragments and the projector the model's Feynman
    /// rules would not rebuild, for example as FeynKit's generator computes them; they
    /// are written, and every other fragment and an unnamed projector are left to the
    /// rules. Fragments the rules never fill, those of a vertex without an interaction
    /// and the non-unit ones of dummy edges, are always written.
    ///
    /// Every other key is written when the compact reader would not rebuild its value
    /// for this diagram: with the omitted fragments filled in, the read diagram equals
    /// this one in every value, including its edge and half-edge indices. So `to_dot()`
    /// of the diagram read back and completed by the model's rules equals this diagram's.
    /// Some of these values carry no physics but are part of the diagram, for example
    /// the slot FeynKit's generator leaves on the missing endpoint of an external leg.
    /// A cross section is written sewn, with `is_cut` on each initial-state edge.
    ///
    /// The returned graph is indexed like this diagram: node `n` is vertex `n` and edge
    /// `e` is edge `e`, so an application can add its own statements by index. Nodes
    /// are named after their vertices, or `v{index}` with [`DotKeys::FEYNKIT_NAME`]
    /// when the name is shared or reserved for a dangling endpoint. The application
    /// must not write FeynKit's keys ([`crate::DotDiagram::COMPACT_KEYS`]). The one exception is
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
        self.to_compact_dot_graph_internal(explicit, None)
    }

    /// Short (compact) DOT of this diagram as a linnet [`DotGraph`], reusing repeatable
    /// explicit fragment exports across a batch through `cache`.
    ///
    /// # Errors
    /// Returns the same errors as [`Self::to_compact_dot_graph`].
    pub fn to_compact_dot_graph_with(
        &self,
        explicit: &ExplicitFactors,
        cache: &mut SourceNotationCache,
    ) -> Result<DotGraph, DiagramError> {
        self.to_compact_dot_graph_internal(explicit, Some(cache))
    }

    /// Short (compact) DOT text of this diagram, reusing `cache`.
    ///
    /// # Errors
    /// Returns the same errors as [`Self::to_compact_dot_graph`].
    pub fn to_compact_dot_with(
        &self,
        explicit: &ExplicitFactors,
        cache: &mut SourceNotationCache,
    ) -> Result<String, DiagramError> {
        Ok(self.to_compact_dot_graph_with(explicit, cache)?.debug_dot())
    }

    /// Stream the short (compact) DOT text of this diagram to `writer`, reusing `cache`.
    ///
    /// # Errors
    /// Returns diagram export errors or writer I/O errors.
    pub fn write_compact_dot_with(
        &self,
        writer: &mut impl IoWrite,
        explicit: &ExplicitFactors,
        cache: &mut SourceNotationCache,
    ) -> Result<(), DiagramError> {
        self.to_compact_dot_graph_with(explicit, cache)?
            .write_io(writer)?;
        Ok(())
    }

    fn to_compact_dot_graph_internal(
        &self,
        explicit: &ExplicitFactors,
        mut cache: Option<&mut SourceNotationCache>,
    ) -> Result<DotGraph, DiagramError> {
        let explicit = self.compact_explicit_factors(explicit);
        let (keys, factors) = self.resolve_compact_keys_and_factors(&explicit, &mut cache)?;
        self.compact_dot_graph(&factors, &explicit, &keys)
    }

    /// Compute the exact minimal [`CompactKeys`] and export only the symbolic factors
    /// compact DOT actually writes, using the compact reader's own shared inference rules.
    fn resolve_compact_keys_and_factors(
        &self,
        explicit: &ExplicitFactors,
        cache: &mut Option<&mut SourceNotationCache>,
    ) -> Result<(CompactKeys, CompactFactors), DiagramError> {
        let mut keys = CompactKeys {
            graph_name: self.name.is_none(),
            ..CompactKeys::default()
        };

        // 1. Validate edges against compact DOT's structural limits and collect per-vertex
        //    incidence + sewn cut tags in one O(E) pass.
        let n_vertices = self.graph.node_bound();
        let n_edges = self.graph.n_edges();
        let mut incident_by_vertex: Vec<Vec<(usize, bool, ParticleId, bool)>> =
            vec![Vec::new(); n_vertices];
        let mut cut_tags = BTreeMap::<usize, usize>::new();
        let mut sewn_edges = Vec::new();
        let mut dangling_edges = Vec::new();

        for (id, endpoints, edge) in self.edges() {
            let internal = endpoints.source.is_some() && endpoints.target.is_some();
            if (!internal || edge.external.is_some()) && !is_unit(&edge.numerator) {
                return Err(DiagramError::CompactUnrepresentable {
                    reason: format!(
                        "the compact reader rebuilds the numerator of edge {} differently",
                        id.0
                    ),
                });
            }
            let particle = self.model.particle_by_id(edge.particle)?;
            let self_conjugate = particle.antiparticle == edge.particle;
            if edge.directed && self_conjugate {
                return Err(DiagramError::CompactReread {
                    source: Box::new(DiagramError::InvalidDotAttribute {
                        target: format!("edge {}", id.0),
                        attribute: DotKeys::DIRECTED,
                        value: "a particle that is its own antiparticle has no direction".into(),
                    }),
                });
            }
            let expected_orientation = if !edge.directed {
                Orientation::Undirected
            } else if particle.is_antiparticle() {
                Orientation::Reversed
            } else {
                Orientation::Default
            };
            let actual_orientation =
                linnet::half_edge::EdgeAccessors::orientation(&*self.graph, EdgeIndex(id.0));
            if actual_orientation != expected_orientation {
                if actual_orientation != Orientation::Default {
                    return Err(DiagramError::CompactReread {
                        source: Box::new(DiagramError::InvalidDotAttribute {
                            target: format!("edge {}", id.0),
                            attribute: "dir",
                            value: "explicit orientation disagrees with the model particle".into(),
                        }),
                    });
                }
                return Err(DiagramError::CompactUnrepresentable {
                    reason: format!(
                        "the compact reader rebuilds the direction of edge {} differently",
                        id.0
                    ),
                });
            }
            if edge.directed == self_conjugate {
                keys.directed.insert(id);
            }

            if let Some(source) = endpoints.source {
                incident_by_vertex[source.0].push((
                    id.0,
                    true,
                    particle.antiparticle,
                    edge.is_dummy,
                ));
            }
            if let Some(target) = endpoints.target {
                incident_by_vertex[target.0].push((id.0, false, edge.particle, edge.is_dummy));
            }

            if internal {
                if let Some(leg) = &edge.external {
                    cut_tags.insert(leg.connection, 0);
                    sewn_edges.push((id, leg));
                }
            } else {
                dangling_edges.push((id, endpoints, edge));
            }
        }

        // 2. Vertex names, interactions, and default endpoint slots (shared with reader).
        let mut inferred_source_slots = vec![VertexSlot(0); n_edges];
        let mut inferred_target_slots = vec![VertexSlot(0); n_edges];
        for (vertex_id, vertex) in self.vertices() {
            if vertex.name.is_empty() {
                keys.vertex_names.insert(vertex_id);
            }
            let incident = &incident_by_vertex[vertex_id.0];
            let explicit_vertex = explicit.vertices.contains(&vertex_id);
            let requested = if let Some(rule) = vertex.interaction {
                let mut signature = incident
                    .iter()
                    .filter(|(_, _, _, is_dummy)| !*is_dummy)
                    .map(|(_, _, particle, _)| *particle)
                    .collect::<Vec<_>>();
                signature.sort();
                let matches = self.model.vertex_rules_matching_signature(&signature);
                if !matches.contains(&rule) {
                    return Err(DiagramError::CompactReread {
                        source: Box::new(DiagramError::InvalidDotAttribute {
                            target: format!("vertex {}", vertex.name),
                            attribute: DotKeys::INT_ID,
                            value: "incident particles match 0 model interactions; specify a matching int_id".into(),
                        }),
                    });
                }
                if explicit_vertex || matches != [rule] {
                    keys.interactions.insert(vertex_id);
                    Some(rule)
                } else {
                    None
                }
            } else {
                None
            };
            let target = format!("vertex {}", vertex.name);
            let (_, slots) = Self::match_compact_vertex(
                &self.model,
                &target,
                incident.iter().copied(),
                requested,
                explicit_vertex,
            )
            .map_err(|source| DiagramError::CompactReread {
                source: Box::new(source),
            })?;
            for (slot, (edge, is_source)) in slots.into_iter().enumerate() {
                if is_source {
                    inferred_source_slots[edge] = VertexSlot(slot);
                } else {
                    inferred_target_slots[edge] = VertexSlot(slot);
                }
            }
        }
        for (id, _, edge) in self.edges() {
            if edge.source_slot != inferred_source_slots[id.0] {
                keys.source_slots.insert(id);
            }
            if edge.target_slot != inferred_target_slots[id.0] {
                keys.target_slots.insert(id);
            }
        }

        // 3. External leg metadata and names (exact mirror of from_compact_dot).
        for (rank, value) in cut_tags.values_mut().enumerate() {
            *value = rank;
        }
        for &(id, leg) in &sewn_edges {
            let rank = cut_tags[&leg.connection];
            if leg.connection != rank {
                return Err(DiagramError::CompactReread {
                    source: Box::new(DiagramError::InvalidDotAttribute {
                        target: format!("edge {}", id.0),
                        attribute: DotKeys::IS_CUT,
                        value: format!(
                            "the tag ranks as connection {rank}, the external leg has connection {}",
                            leg.connection
                        ),
                    }),
                });
            }
            if leg.index != rank || leg.state != ExternalState::Incoming {
                keys.legs.insert(id);
            } else if leg.name != format!("ext{rank}") {
                keys.leg_names.insert(id);
            }
        }
        if !dangling_edges.is_empty() {
            loop {
                let mut taken_indices = BTreeSet::new();
                let mut taken_connections = BTreeSet::new();
                for &id in &keys.legs {
                    if let Some(leg) = &self.graph[EdgeIndex(id.0)].external {
                        taken_indices.insert(leg.index);
                        taken_connections.insert(leg.connection);
                    }
                }
                let mut next_external = 0usize;
                let mut next_connection = cut_tags.len();
                let mut changed = false;
                let mut dangling_leg_names = BTreeSet::new();
                for &(id, endpoints, edge) in &dangling_edges {
                    if keys.legs.contains(&id) {
                        continue;
                    }
                    match &edge.external {
                        None => {
                            if !edge.is_dummy {
                                keys.legs.insert(id);
                                changed = true;
                            }
                        }
                        Some(leg) => {
                            let expected_state = if endpoints.source.is_none() {
                                ExternalState::Incoming
                            } else {
                                ExternalState::Outgoing
                            };
                            let expected_index = next_free(&mut next_external, &taken_indices);
                            let expected_connection =
                                next_free(&mut next_connection, &taken_connections);
                            if leg.index != expected_index
                                || leg.connection != expected_connection
                                || leg.state != expected_state
                            {
                                keys.legs.insert(id);
                                changed = true;
                            } else if leg.name != format!("ext{expected_index}") {
                                dangling_leg_names.insert(id);
                            }
                        }
                    }
                }
                if !changed {
                    keys.leg_names.extend(dangling_leg_names);
                    break;
                }
            }
        }

        // 4. Half-edge order: only sewn initial-state incoming half-edges are reordered.
        let sewn = !sewn_edges.is_empty();
        if sewn {
            let actual_order = self.half_edges().collect::<Vec<_>>();
            let inferred_order = Self::compact_reorder_half_edges(&actual_order, |half| {
                let endpoints = self.edge_endpoints(half.edge)?;
                let is_sewn = endpoints.source.is_some() && endpoints.target.is_some();
                (self.graph[EdgeIndex(half.edge.0)].external.as_ref())
                    .filter(|_| is_sewn && half.endpoint == DiagramEndpoint::Target)
                    .map(|leg| leg.connection)
            });
            keys.half_edge_order = inferred_order != actual_order;
        }

        // 5. Cuts, final_state, and threshold candidates (no work for amplitudes).
        if !sewn || !self.spectator_cuts.is_empty() {
            keys.cuts = !self.cuts.is_empty();
            keys.thresholds = !self.topology_threshold_candidates.is_empty();
        } else {
            let (mut all_cuts, threshold_partitions) =
                self.enumerate_compact_cuts()
                    .map_err(|source| DiagramError::CompactReread {
                        source: Box::new(source),
                    })?;
            self.normalize_cuts(&mut all_cuts);
            if all_cuts == self.cuts && !all_cuts.is_empty() {
                // Default enumeration reproduces all cuts directly.
            } else if !self.cuts.is_empty() {
                let wanted_states = self
                    .cuts
                    .iter()
                    .map(|cut| {
                        let mut particles = self.cut_particles(cut)?;
                        particles.sort();
                        Ok::<_, DiagramError>(particles)
                    })
                    .collect::<Result<BTreeSet<_>, _>>()?;
                let mut filtered = Vec::new();
                for cut in &all_cuts {
                    let mut particles = self.cut_particles(cut)?;
                    particles.sort();
                    if wanted_states.contains(&particles) {
                        filtered.push(cut.clone());
                    }
                }
                self.normalize_cuts(&mut filtered);
                if filtered == self.cuts {
                    keys.final_state = Some(self.compact_final_state()?);
                } else {
                    keys.cuts = true;
                }
            } else {
                keys.cuts = true;
            }
            let inferred_thresholds =
                self.threshold_candidates_from_partitions(threshold_partitions)?;
            keys.thresholds = inferred_thresholds != self.topology_threshold_candidates;
        }

        // 6. Loop momentum basis: omit `lmb_id` when the canonical basis matches.
        let canonical_basis = self.canonical_loop_momentum_basis()?;
        if *self.loop_momentum_basis != canonical_basis {
            if !self.loop_momentum_basis.loop_edges.is_empty()
                && self.basis_from_loop_edges(&self.loop_momentum_basis.loop_edges)?
                    == *self.loop_momentum_basis
            {
                keys.loop_slots = true;
            } else {
                return Err(DiagramError::CompactUnrepresentable {
                    reason: "the compact reader rebuilds the loop momentum basis differently"
                        .into(),
                });
            }
        }

        // 7. Catch any remaining structural invariant failure on unvalidated diagrams.
        if self.validation.get().is_none() {
            self.validate()
                .map_err(|source| DiagramError::CompactReread {
                    source: Box::new(source),
                })?;
        }

        // 8. Export only the symbolic factors compact DOT actually writes.
        let overall_factor = if self.overall_factor.is_one() {
            None
        } else {
            let text = self.overall_factor.to_canonical_string();
            (text != "1").then_some(text)
        };
        let numerator_prefactor = if is_unit(&self.numerator_prefactor)
            && self
                .numerator_prefactor
                .same_collision_history(&super::ONE)?
        {
            None
        } else {
            let (_, exported) = export_checked_factor(&self.numerator_prefactor, cache)?;
            (exported.text != "1" || declared_ports(&exported.interface).is_some())
                .then_some(exported)
        };
        let projector = if explicit.projector {
            Some(export_checked_factor(&self.projector, cache)?.1)
        } else {
            None
        };
        let explicit_numerator = match self.numerator_source() {
            NumeratorSource::Derived => None,
            NumeratorSource::Explicit => {
                let source = NumeratorInterface::checked_source(self.numerator()?)?;
                Some(ExportedFactor {
                    text: source.expression.to_canonical_string(),
                    interface: source
                        .interface
                        .map(|interface| interface.canonical_port_strings()),
                })
            }
        };
        let mut vertex_factors = BTreeMap::new();
        for &vertex_id in &explicit.vertices {
            let vertex = &self.graph[NodeIndex(vertex_id.0)];
            let (_, exported) = export_checked_factor(&vertex.numerator, cache)?;
            vertex_factors.insert(vertex_id, exported);
        }
        let mut edge_factors = BTreeMap::new();
        for &edge_id in &explicit.edges {
            let Some(endpoints) = self.edge_endpoints(edge_id) else {
                continue;
            };
            let edge = &self.graph[EdgeIndex(edge_id.0)];
            if endpoints.source.is_none() || endpoints.target.is_none() || edge.external.is_some() {
                continue;
            }
            let (expr, exported) = export_checked_factor(&edge.numerator, cache)?;
            if !explicit.stated_edge_interfaces.contains(&edge_id) {
                let inferred =
                    NumeratorInterface::admit(expr, None)?.canonicalize_named_interface();
                if !inferred.same_value(&edge.numerator) {
                    keys.edge_interfaces.insert(edge_id);
                }
            }
            edge_factors.insert(edge_id, exported);
        }

        Ok((
            keys,
            CompactFactors {
                overall_factor,
                numerator_prefactor,
                projector,
                explicit_numerator,
                vertices: vertex_factors,
                edges: edge_factors,
            },
        ))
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
        factors: &CompactFactors,
        explicit: &ExplicitFactors,
        keys: &CompactKeys,
    ) -> Result<DotGraph, DiagramError> {
        let mut statements = BTreeMap::new();
        let mut graph_key = |key: &str, value: String| {
            statements.insert(key.to_owned(), value);
        };
        if let Some(overall_factor) = &factors.overall_factor {
            graph_key(DotKeys::OVERALL_FACTOR, overall_factor.clone());
        }
        if let Some(prefactor) = &factors.numerator_prefactor {
            graph_key(DotKeys::NUM, prefactor.text.clone());
            if let Some(interface) = declared_ports(&prefactor.interface) {
                graph_key(
                    DotKeys::NUMERATOR_PREFACTOR_INTERFACE,
                    serde_json::to_string(interface)?,
                );
            }
        }
        if let Some(projector) = &factors.projector {
            graph_key(DotKeys::PROJECTOR, projector.text.clone());
            if let Some(interface) = declared_ports(&projector.interface) {
                graph_key(
                    DotKeys::PROJECTOR_INTERFACE,
                    serde_json::to_string(interface)?,
                );
            }
        }
        if self.symmetry_factor != 1 {
            graph_key(DotKeys::SYMMETRY_FACTOR, self.symmetry_factor.to_string());
        }
        if keys.graph_name {
            graph_key(DotKeys::FEYNKIT_NAME, serde_json::to_string(&self.name)?);
        }
        if let Some(numerator) = &factors.explicit_numerator {
            graph_key(DotKeys::NUMERATOR, numerator.text.clone());
            if let Some(interface) = declared_ports(&numerator.interface) {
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
                let endpoints = self.edge_endpoints(id).expect("existing edge");
                let mut data = DotEdgeData::empty();
                let edge_data = edge.data;
                data.add_statement(
                    DotKeys::PARTICLE,
                    &self.model.particle_by_id(edge_data.particle)?.name,
                );
                if let Some(mass) = &edge_data.mass {
                    data.add_statement(DotKeys::MASS, mass.to_canonical_string());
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
                if let Some(exported) = factors.edges.get(&id) {
                    data.add_statement(DotKeys::NUM, &exported.text);
                    let interface = declared_ports(&exported.interface);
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
            let data = &mut graph[NodeIndex(id.0)];
            if identifier != vertex.name || keys.vertex_names.contains(&id) {
                data.add_statement(DotKeys::FEYNKIT_NAME, &vertex.name);
            }
            data.name = Some(identifier);
            if let Some(exported) = factors.vertices.get(&id) {
                data.add_statement(DotKeys::NUM, &exported.text);
                if let Some(interface) = declared_ports(&exported.interface) {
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
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::{cut_scalar_bubble, one_loop, one_loop_reordered, scalar_model};
    use crate::{
        Atom, DiagramEdge, DiagramVertex, DotDiagram, DotSetWriter, ExternalLeg, ExternalState,
        NumeratorInterface,
    };
    use std::sync::Arc;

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

    #[test]
    fn dot_set_writer_streams_annotated_and_compact_sets_round_trip() {
        let diagrams = [one_loop(), one_loop_reordered(), cut_scalar_bubble()];
        let model = scalar_model();

        // Annotated multi-graph stream matches single-diagram export and round-trips via from_dot_set.
        let mut annotated_buf = Vec::new();
        {
            let mut writer = DotSetWriter::new(&mut annotated_buf);
            for diagram in &diagrams {
                writer.write_annotated(diagram).unwrap();
            }
            assert_eq!(writer.count(), diagrams.len());
            assert!(!writer.cache().is_empty());
            writer.finish().unwrap();
        }
        let annotated_text = String::from_utf8(annotated_buf).unwrap();
        let restored = FeynmanDiagram::from_dot_set(Arc::clone(&model), &annotated_text).unwrap();
        assert_eq!(restored.len(), diagrams.len());
        for (got, want) in restored.iter().zip(&diagrams) {
            assert_eq!(got.to_dot().unwrap(), want.to_dot().unwrap());
        }

        // Compact multi-graph stream round-trips cleanly via DotDiagram::from_dot_set.
        let mut compact_buf = Vec::new();
        let mut cache = SourceNotationCache::default();
        {
            let mut writer = DotSetWriter::new(&mut compact_buf);
            for diagram in &diagrams {
                let explicit = ExplicitFactors::default();
                assert_eq!(
                    diagram.to_compact_dot_with(&explicit, &mut cache).unwrap(),
                    diagram.to_compact_dot_graph(&explicit).unwrap().debug_dot()
                );
                writer.write_compact(diagram, &explicit).unwrap();
            }
            writer.finish().unwrap();
        }
        let compact_text = String::from_utf8(compact_buf).unwrap();
        let restored = DotDiagram::from_dot_set(model, &compact_text).unwrap();
        assert_eq!(restored.len(), diagrams.len());
        for (got, want) in restored.into_iter().zip(&diagrams) {
            assert_eq!(got.diagram.to_dot().unwrap(), want.to_dot().unwrap());
        }
    }
}
