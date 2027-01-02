//! Short (compact) DOT: what the compact reader cannot rebuild for one diagram.
//!
//! Rather than exporting the full diagram and reparsing text in a loop, the writer runs
//! the compact reader's own shared inference rules directly on the diagram and emits
//! exactly the keys whose values the reader would not reproduce (including explicit
//! factors, non-default slots/legs/cuts/half-edge order, and non-canonical loop bases).
//! Derived aggregate numerators are never composed or serialized because compact DOT
//! omits them.

use super::numerator_interface::SourceNotation;
use super::{
    AtomCore, BTreeMap, BTreeSet, DiagramEndpoint, DiagramError, DotGraph, DotKeys, EdgeId,
    ExplicitFactors, ExternalState, FeynmanDiagram, IoWrite, NodeIndex, NumeratorInterface,
    NumeratorSource, ParticleId, SourceNotationCache, SymbolicTensor, VertexId, VertexSlot,
    is_unit, same_explicit_indices,
};
use linnet::half_edge::involution::{EdgeData, EdgeIndex, Orientation};
use linnet::parser::{DotEdgeData, DotHedgeData, DotVertexData, GlobalData};
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::{PartialIndex, PartialStructure, PartialStructureExt};
use spenso::structure::representation::{LibraryRep, Representation};
use spenso::structure::slot::{IsAbstractSlot, Slot, SlotMatch, SlotMatcher};
use std::collections::{HashMap, HashSet};
use std::sync::Arc;
use symbolica::atom::AtomView;
use symbolica::coefficient::CoefficientView;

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

/// The ports compact DOT writes for `source`: none for an empty interface that the
/// compact reader infers for the same carrier. Inference finishes the expression, so a
/// declared scalar such as `S + bracket(S)` would read back as `2 S`.
fn written_interface(source: &SourceNotation) -> Result<Option<Vec<String>>, DiagramError> {
    let Some(interface) = &source.interface else {
        return Ok(None);
    };
    if interface.0.is_empty()
        && let Ok(inferred) = NumeratorInterface::admit(source.expression.clone(), None)
        && FeynmanDiagram::source_matches_live(
            source
                .reconstructed
                .as_deref()
                .expect("checked source admission completed"),
            &inferred,
        )?
    {
        return Ok(None);
    }
    Ok(Some(interface.canonical_port_strings()))
}

fn next_free(next: &mut usize, taken: &BTreeSet<usize>) -> usize {
    while taken.contains(next) {
        *next += 1;
    }
    *next += 1;
    *next - 1
}

/// The checked source of `tensor` and the text and ports compact DOT writes for it.
fn export_checked_factor(
    tensor: &SymbolicTensor<PartialStructure>,
    cache: &mut Option<&mut SourceNotationCache>,
) -> Result<(SourceNotation, ExportedFactor), DiagramError> {
    let source = match cache.as_deref_mut() {
        Some(cache) => cache.checked_fragment(tensor)?,
        None => NumeratorInterface::checked_source(tensor)?,
    };
    let text = match cache.as_deref_mut() {
        Some(cache) => cache.fragment_text(source.expression.clone()),
        None => source.expression.to_canonical_string(),
    };
    let interface = written_interface(&source)?;
    Ok((source, ExportedFactor { text, interface }))
}

/// How one fragment holds an explicit index, for
/// [`FeynmanDiagram::fragments_contract_pairwise`].
enum IndexHolder {
    /// The fragment's single public port in this representation, written once in every
    /// term.
    Port(Representation<LibraryRep>),
    /// A private pair, written twice or not at all in every term.
    Pair,
    /// Any other use, which only the composed product can check.
    Unchecked,
}

/// The numbers of times an index can be written in one term of an expression: bit `n`
/// for `n` times, and the last bit for that many or more.
#[derive(Clone, Copy, PartialEq, Eq)]
struct Occurrences(u8);

impl Occurrences {
    const MANY: u32 = u8::BITS - 1;
    const ABSENT: Self = Self(1);
    const ONCE: Self = Self(1 << 1);
    const PAIR_OR_ABSENT: Self = Self(1 | 1 << 2);

    fn counts(self) -> impl Iterator<Item = u32> {
        (0..u8::BITS).filter(move |count| self.0 >> count & 1 == 1)
    }

    /// The occurrences in a product of a term of each.
    fn times(self, other: Self) -> Self {
        let mut product = 0;
        for left in self.counts() {
            for right in other.counts() {
                product |= 1 << (left + right).min(Self::MANY);
            }
        }
        Self(product)
    }

    fn is_within(self, allowed: Self) -> bool {
        self.0 & !allowed.0 == 0
    }
}

/// An explicit index in the base of its representation, as products key their
/// collisions: `cof(3, i)` meets `dind(cof(3, i))` but not `mink(4, i)`.
type SlotKey = Slot<LibraryRep, AbstractIndex>;

fn slot_key(representation: Representation<LibraryRep>, index: AbstractIndex) -> SlotKey {
    representation.base().slot(index)
}

/// The occurrences of each explicit index an expression writes.
type TermOccurrences = HashMap<SlotKey, Occurrences>;

/// Multiply `factor` into the occurrences of a product.
fn multiply_occurrences(product: &mut TermOccurrences, factor: TermOccurrences) {
    for (index, occurrences) in factor {
        product
            .entry(index)
            .and_modify(|product| *product = product.times(occurrences))
            .or_insert(occurrences);
    }
}

/// The occurrences of the explicit indices in each term of `expression`, or `None` when
/// finishing or a hidden binding could change them, as in a bracket, an inner product,
/// a chain or trace, scalar metadata or an exponent with an index, a power of indices
/// other than a small positive integer one, a slot without a readable index, and a
/// coefficient that is not finite.
///
/// A recognized slot, such as `dind(cof(3, i))`, counts once and is not entered.
fn term_occurrences(expression: AtomView<'_>, slots: &mut SlotMatcher) -> Option<TermOccurrences> {
    match expression {
        // A product with an indeterminate or infinite coefficient collapses to it, and
        // drops the indices of its other factors.
        AtomView::Num(number) => match number.get_coeff_view() {
            CoefficientView::Indeterminate | CoefficientView::Infinity(_) => None,
            CoefficientView::Float(real, imaginary)
                if !real.is_finite() || !imaginary.is_finite() =>
            {
                None
            }
            _ => Some(TermOccurrences::new()),
        },
        AtomView::Var(_) => Some(TermOccurrences::new()),
        AtomView::Fun(function) => {
            let symbol = function.get_symbol();
            let tags = &*SPENSO_TAG;
            if [tags.bracket, tags.dot, tags.chain, tags.chain_in]
                .into_iter()
                .chain([tags.chain_out, tags.trace])
                .any(|special| special == symbol)
            {
                return None;
            }
            match slots.classify(expression) {
                SlotMatch::Explicit(_) => {
                    let slot = slots.parse::<LibraryRep, AbstractIndex>(expression).ok()?;
                    Some(TermOccurrences::from([(
                        slot_key(slot.rep(), slot.aind()),
                        Occurrences::ONCE,
                    )]))
                }
                SlotMatch::Opaque => None,
                SlotMatch::Other => {
                    let mut occurrences = TermOccurrences::new();
                    for argument in function.iter() {
                        multiply_occurrences(&mut occurrences, term_occurrences(argument, slots)?);
                    }
                    // Scalar metadata binds none of its index-shaped arguments.
                    (occurrences.is_empty() || !tags.is_scalar_metadata(symbol))
                        .then_some(occurrences)
                }
            }
        }
        AtomView::Mul(product) => {
            let mut occurrences = TermOccurrences::new();
            for factor in product.iter() {
                multiply_occurrences(&mut occurrences, term_occurrences(factor, slots)?);
            }
            Some(occurrences)
        }
        AtomView::Add(sum) => {
            let terms = sum
                .iter()
                .map(|term| term_occurrences(term, slots))
                .collect::<Option<Vec<_>>>()?;
            let mut occurrences = TermOccurrences::new();
            for &index in terms.iter().flat_map(HashMap::keys) {
                occurrences.entry(index).or_insert_with(|| {
                    let absent = Occurrences::ABSENT;
                    Occurrences(terms.iter().fold(0, |either, term| {
                        either | term.get(&index).unwrap_or(&absent).0
                    }))
                });
            }
            Some(occurrences)
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            if !term_occurrences(exponent, slots)?.is_empty() {
                return None;
            }
            let base = term_occurrences(base, slots)?;
            if base.is_empty() {
                return Some(base);
            }
            let AtomView::Num(exponent) = exponent else {
                return None;
            };
            let CoefficientView::Natural(exponent @ 1.., 1, 0, 1) = exponent.get_coeff_view()
            else {
                return None;
            };
            let mut occurrences = TermOccurrences::new();
            for _ in 0..exponent.min(i64::from(Occurrences::MANY)) {
                multiply_occurrences(&mut occurrences, base.clone());
            }
            Some(occurrences)
        }
    }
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
        // 0. Refuse structurally invalid diagrams first: the inference below, such as
        //    the canonical routing, relies on validated endpoints and external legs.
        self.validate()
            .map_err(|source| DiagramError::CompactReread {
                source: Box::new(source),
            })?;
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
                let unnamed = Self::compact_interaction_matches(&self.model, &signature, None);
                if explicit_vertex || unnamed != [rule.index()] {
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
                        // The compact reader infers no leg for a dummy edge, so a dummy
                        // edge's leg is always stated.
                        Some(_) if edge.is_dummy => {
                            keys.legs.insert(id);
                            changed = true;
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

        // 7. Export only the symbolic factors compact DOT actually writes.
        let overall_factor = if self.overall_factor.is_one() {
            None
        } else {
            let text = self.overall_factor.to_canonical_string();
            (text != "1").then_some(text)
        };
        let numerator_prefactor = if is_unit(&self.numerator_prefactor)
            && same_explicit_indices(&self.numerator_prefactor, &super::ONE)?
        {
            None
        } else {
            let (_, exported) = export_checked_factor(&self.numerator_prefactor, cache)?;
            (exported.text != "1" || exported.interface.is_some()).then_some(exported)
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
                    interface: written_interface(&source)?,
                    text: source.expression.to_canonical_string(),
                })
            }
        };
        let mut vertex_factors = BTreeMap::new();
        let mut restored_vertices = BTreeMap::new();
        for &vertex_id in &explicit.vertices {
            let vertex = &self.graph[self.vertex_node(vertex_id)?];
            let (source, exported) = export_checked_factor(&vertex.numerator, cache)?;
            vertex_factors.insert(vertex_id, exported);
            restored_vertices.insert(
                vertex_id,
                source
                    .reconstructed
                    .expect("checked source admission completed"),
            );
        }
        let mut edge_factors = BTreeMap::new();
        let mut restored_edges = BTreeMap::new();
        for &edge_id in &explicit.edges {
            let endpoints = self
                .edge_endpoints(edge_id)
                .ok_or(DiagramError::UnknownEdge {
                    edge: edge_id.0,
                    edges: n_edges,
                })?;
            let edge = &self.graph[EdgeIndex(edge_id.0)];
            if endpoints.source.is_none() || endpoints.target.is_none() || edge.external.is_some() {
                continue;
            }
            let (source, exported) = export_checked_factor(&edge.numerator, cache)?;
            let restored = source
                .reconstructed
                .expect("checked source admission completed");
            // The reader resolves `eid`, `source` and `sink` in an edge numerator, also
            // when a symbol encodes them reversibly, so a numerator that spells one of them
            // reads back as another.
            let resolved = self.resolve_local_edge_numerator(&restored, edge_id)?;
            if !resolved.same_value(&restored) || !same_explicit_indices(&resolved, &restored)? {
                return Err(DiagramError::CompactUnrepresentable {
                    reason: format!(
                        "the compact reader resolves the local index shorthand in the numerator \
                         of edge {}",
                        edge_id.0
                    ),
                });
            }
            if !explicit.stated_edge_interfaces.contains(&edge_id) {
                // An interface that inference does not rebuild, or that inference refuses,
                // is stated.
                let inferred = NumeratorInterface::admit(source.expression, None)
                    .map(SymbolicTensor::canonicalize_named_interface);
                if !inferred.is_ok_and(|inferred| inferred.same_value(&edge.numerator)) {
                    keys.edge_interfaces.insert(edge_id);
                }
            }
            edge_factors.insert(edge_id, exported);
            restored_edges.insert(edge_id, restored);
        }
        if self.numerator_source() == NumeratorSource::Derived {
            self.check_derived_aggregate(&restored_vertices, &restored_edges)?;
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

    /// Refuse a derived aggregate that the compact reader cannot rebuild from the written
    /// fragments and the rules, as the annotated export refuses it.
    ///
    /// A written fragment can read back with other explicit indices than its live
    /// carrier, for example with a reversibly encoded index decoded to its native alias,
    /// which then meets that alias written by another fragment. Fragments that read back
    /// as their live carriers rebuild the live aggregate, which must itself compose and be
    /// admitted, for example without an index shared by three fragments. Both are checked
    /// as in [`Self::derived_aggregate_source`], unless the fragments read back as the
    /// live ones and [`Self::fragments_contract_pairwise`] shows that they compose.
    fn check_derived_aggregate(
        &self,
        restored_vertices: &BTreeMap<VertexId, Arc<SymbolicTensor<PartialStructure>>>,
        restored_edges: &BTreeMap<EdgeId, Arc<SymbolicTensor<PartialStructure>>>,
    ) -> Result<(), DiagramError> {
        let mut all_fragments_match_live = true;
        for (live, restored) in
            restored_edges
                .iter()
                .map(|(edge, restored)| (&*self.graph[EdgeIndex(edge.0)].numerator, restored))
                .chain(restored_vertices.iter().map(|(vertex, restored)| {
                    (&*self.graph[NodeIndex(vertex.0)].numerator, restored)
                }))
        {
            if !Self::source_matches_live(live, restored)? {
                all_fragments_match_live = false;
                break;
            }
        }
        let live_fragments = self
            .edges()
            .map(|(_, _, edge)| &*edge.numerator)
            .chain(self.vertices().map(|(_, vertex)| &*vertex.numerator));
        if all_fragments_match_live && Self::fragments_contract_pairwise(live_fragments) {
            return Ok(());
        }
        // Fragments left to the rules read back as their live carriers.
        self.derived_aggregate_source(
            self.edges().map(|(edge, _, data)| {
                let fragment = restored_edges.get(&edge).unwrap_or(&data.numerator);
                (EdgeIndex(edge.0), &**fragment)
            }),
            self.vertices().map(|(vertex, data)| {
                let fragment = restored_vertices.get(&vertex).unwrap_or(&data.numerator);
                (NodeIndex(vertex.0), &**fragment)
            }),
            all_fragments_match_live,
        )?;
        Ok(())
    }

    /// Whether the product of `fragments` certainly composes and is admitted without a
    /// check. Each explicit index is either
    ///
    /// - held by one fragment, as its single public port written once in every term, or
    ///   as a private pair written twice or not at all in every term, or
    /// - held by exactly two fragments, as their single public ports written once in
    ///   every term, in dual representations, so that the ports contract,
    ///
    /// and no fragment has an anonymous port, which contracts by position, and no two
    /// fragments share a factor with indices, which their product would merge into a
    /// power.
    ///
    /// A `false` asks for the product itself. It is returned for indices with more uses,
    /// privately held beside another fragment, declared but not written, or in
    /// representations that do not contract, such as two same-oriented colour ports
    /// whose product is a power. It is also returned for any fragment that finishing or
    /// a hidden binding could change: one with a bracket, an inner product, a chain, a
    /// trace, an index in scalar metadata or an exponent, a power of indices other than a
    /// small positive integer one, a slot without a readable index, or a coefficient that
    /// is not finite, which absorbs the indices of the other factors. So a fragment that
    /// privately repeats its port, as `(S + bracket(S)) V_i` with `S = P_i Q^i` does, and
    /// only fails to compose once finished, is checked.
    fn fragments_contract_pairwise<'a>(
        fragments: impl IntoIterator<Item = &'a SymbolicTensor<PartialStructure>>,
    ) -> bool {
        let mut holders = HashMap::<SlotKey, Vec<IndexHolder>>::new();
        let mut indexed_factors = HashSet::<AtomView<'a>>::new();
        let mut ports = HashMap::<SlotKey, (usize, Representation<LibraryRep>)>::new();
        let mut slots = SlotMatcher::default();
        for fragment in fragments {
            let expression = fragment.expression().as_view();
            let factors = match expression {
                AtomView::Mul(product) => product.iter().collect(),
                _ => vec![expression],
            };
            let mut occurrences = TermOccurrences::new();
            for factor in factors {
                let Some(factor_occurrences) = term_occurrences(factor, &mut slots) else {
                    return false;
                };
                if !factor_occurrences.is_empty() {
                    let base = match factor {
                        AtomView::Pow(power) => power.get_base(),
                        _ => factor,
                    };
                    // Fragments are multiplied in one product, which merges equal factors.
                    if !indexed_factors.insert(base) {
                        return false;
                    }
                }
                multiply_occurrences(&mut occurrences, factor_occurrences);
            }
            ports.clear();
            for slot in fragment.structure().logical_slots() {
                // An anonymous port contracts by position, which only the product decides.
                let PartialIndex::Explicit(index) = slot.aind else {
                    return false;
                };
                ports
                    .entry(slot_key(slot.rep(), index))
                    .or_insert((0, slot.rep()))
                    .0 += 1;
            }
            for index in occurrences
                .keys()
                .chain(ports.keys())
                .collect::<HashSet<_>>()
            {
                let written = occurrences
                    .get(index)
                    .copied()
                    .unwrap_or(Occurrences::ABSENT);
                let holder = match ports.get(index) {
                    Some(&(1, representation)) if written == Occurrences::ONCE => {
                        IndexHolder::Port(representation)
                    }
                    None if written.is_within(Occurrences::PAIR_OR_ABSENT) => IndexHolder::Pair,
                    _ => IndexHolder::Unchecked,
                };
                holders.entry(*index).or_default().push(holder);
            }
        }
        holders.values().all(|holders| match holders.as_slice() {
            [IndexHolder::Port(_) | IndexHolder::Pair] => true,
            [IndexHolder::Port(left), IndexHolder::Port(right)] => *left == right.dual(),
            _ => false,
        })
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
            if let Some(interface) = prefactor.interface.as_ref() {
                graph_key(
                    DotKeys::NUMERATOR_PREFACTOR_INTERFACE,
                    serde_json::to_string(interface)?,
                );
            }
        }
        if let Some(projector) = &factors.projector {
            graph_key(DotKeys::PROJECTOR, projector.text.clone());
            if let Some(interface) = projector.interface.as_ref() {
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
            if let Some(interface) = numerator.interface.as_ref() {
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
                    if explicit.stated_edge_interfaces.contains(&id)
                        || keys.edge_interfaces.contains(&id)
                    {
                        data.add_statement(
                            DotKeys::NUM_INTERFACE,
                            serde_json::to_string(
                                exported.interface.as_deref().unwrap_or_default(),
                            )?,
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
                if let Some(interface) = exported.interface.as_ref() {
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
        NumeratorInterface, symbols,
    };
    use idenso::representations::{ColorAdjoint, ColorFundamental};
    use idenso::{CookMode, CookSettings};
    use spenso::network::tags::SPENSO_TAG;
    use spenso::structure::abstract_index::AbstractIndex;
    use spenso::structure::dimension::Dimension;
    use spenso::structure::representation::{Minkowski, RepName};
    use spenso::structure::slot::{IsAbstractSlot, ParseableAind};
    use spenso::tensor_symbol;
    use symbolica::atom::Symbol;
    use symbolica::coefficient::Coefficient;
    use symbolica::{function, parse, symbol};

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

    #[test]
    fn short_dot_states_the_leg_of_a_dummy_edge() {
        // A dummy dangling edge whose leg has the index and connection the reader would
        // give a non-dummy leg: the reader infers no leg for a dummy edge.
        let model = scalar_model();
        let rule = model.vertex_rule_id("V_1").unwrap();
        let particle = model.particle_id("phi").unwrap();
        let mut builder = FeynmanDiagram::builder(Arc::clone(&model), "dummy_leg");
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
        let mut dummy = leg(particle, 2, ExternalState::Outgoing);
        dummy.is_dummy = true;
        builder.add_edge(right, None, dummy).unwrap();
        let diagram = builder.build().unwrap();
        assert!(keys(&short(&diagram)).contains(DotKeys::EXTERNAL));
    }

    #[test]
    fn short_dot_refuses_an_edge_numerator_spelling_the_local_shorthand() {
        let bubble = one_loop();
        let edge = EdgeId(1);
        let explicit = ExplicitFactors {
            edges: BTreeSet::from([edge]),
            ..ExplicitFactors::default()
        };
        let with_edge_numerator = |numerator: Atom| {
            let numerator = Arc::new(NumeratorInterface::admit(numerator, None).unwrap());
            bubble
                .clone()
                .with_numerator_fragments([], [(edge, numerator)])
                .unwrap()
        };
        let other = Atom::var(symbol!("feynkit_graph::not_local_shorthand"));
        for shorthand in [
            Atom::var(symbol!("feynkit_graph::eid")),
            Atom::var(symbol!("gammalooprs::eid")),
            function!(symbol!("feynkit_graph::sink"), 0),
        ] {
            match with_edge_numerator(shorthand + &other).to_compact_dot_graph(&explicit) {
                Err(DiagramError::CompactUnrepresentable { reason })
                    if reason.contains("shorthand in the numerator of edge 1") => {}
                other => panic!("expected the literal shorthand to be refused: {other:?}"),
            }
        }
        // Any other symbol reads back as written.
        let diagram = with_edge_numerator(other);
        let text = diagram.to_compact_dot_graph(&explicit).unwrap().debug_dot();
        let restored = DotDiagram::from_dot(diagram.model_arc(), &text).unwrap();
        assert_eq!(
            restored.diagram.to_dot().unwrap(),
            diagram.to_dot().unwrap()
        );
    }

    #[test]
    fn short_dot_refuses_fragments_whose_indices_alias_once_read_back() {
        // A reversibly encoded index on one vertex reads back as the native index that
        // another vertex writes, which the derived aggregate would then contract.
        let label = function!(symbols::hedge_index(), 37, 1);
        let encoded = CookSettings::reversible()
            .cook_function(label.as_fun_view().unwrap())
            .unwrap();
        let encoded = AbstractIndex::try_from(encoded.as_view()).unwrap();
        let native = AbstractIndex::try_from(label.as_view()).unwrap();
        let [head_a, head_b] = [
            tensor_symbol!("feynkit_graph::compact_alias_a"),
            tensor_symbol!("feynkit_graph::compact_alias_b"),
        ];
        let fragment = |head: Symbol, index: AbstractIndex| {
            Arc::new(
                SymbolicTensor::infer(function!(
                    head,
                    Minkowski {}.new_rep(4).to_symbolic([index.to_atom()])
                ))
                .unwrap(),
            )
        };
        let bubble = one_loop();
        let [left, right] = [VertexId(0), VertexId(1)];
        let explicit = ExplicitFactors {
            vertices: BTreeSet::from([left, right]),
            ..ExplicitFactors::default()
        };
        let diagram = bubble
            .clone()
            .with_numerator_fragments(
                [
                    (left, fragment(head_a, encoded)),
                    (right, fragment(head_b, native)),
                ],
                [],
            )
            .unwrap();
        assert!(diagram.to_dot().is_err());
        assert!(matches!(
            diagram.to_compact_dot_graph(&explicit),
            Err(DiagramError::LossyTensorSourceHistory)
        ));
        // Distinct native indices read back as written.
        let other =
            AbstractIndex::try_from(function!(symbols::hedge_index(), 38, 1).as_view()).unwrap();
        let diagram = bubble
            .with_numerator_fragments(
                [
                    (left, fragment(head_a, other)),
                    (right, fragment(head_b, native)),
                ],
                [],
            )
            .unwrap();
        let text = diagram.to_compact_dot_graph(&explicit).unwrap().debug_dot();
        let restored = DotDiagram::from_dot(diagram.model_arc(), &text).unwrap();
        assert_eq!(
            restored.diagram.to_dot().unwrap(),
            diagram.to_dot().unwrap()
        );
    }

    #[test]
    fn short_dot_refuses_an_invalid_diagram_before_routing_it() {
        // Clearing the leg of a dangling non-dummy edge leaves it without an endpoint
        // that the canonical routing could take as internal.
        let cleared = one_loop()
            .map_data(
                |_, vertex| vertex.clone(),
                |edge, _, data| {
                    let mut data = data.clone();
                    if edge == EdgeId(0) {
                        data.external = None;
                    }
                    data
                },
            )
            .unwrap();
        assert!(cleared.validate().is_err());
        assert!(matches!(
            cleared.to_compact_dot_graph(&ExplicitFactors::default()),
            Err(DiagramError::CompactReread { .. })
        ));
    }

    #[test]
    fn short_dot_refuses_fragments_whose_product_does_not_compose() {
        // Three fragments each exposing the port `i` read back as written, but their
        // product is ambiguous; two of them contract.
        let index =
            AbstractIndex::try_from(function!(symbols::hedge_index(), 39, 1).as_view()).unwrap();
        let fragment = |head: Symbol| {
            Arc::new(
                SymbolicTensor::infer(function!(
                    head,
                    Minkowski {}.new_rep(4).to_symbolic([index.to_atom()])
                ))
                .unwrap(),
            )
        };
        let [head_a, head_b, head_c] = [
            tensor_symbol!("feynkit_graph::compact_triple_a"),
            tensor_symbol!("feynkit_graph::compact_triple_b"),
            tensor_symbol!("feynkit_graph::compact_triple_c"),
        ];
        let [left, right] = [VertexId(0), VertexId(1)];
        let edge = EdgeId(1);
        let explicit = ExplicitFactors {
            vertices: BTreeSet::from([left, right]),
            edges: BTreeSet::from([edge]),
            ..ExplicitFactors::default()
        };
        let triple = one_loop()
            .with_numerator_fragments(
                [(left, fragment(head_a)), (right, fragment(head_b))],
                [(edge, fragment(head_c))],
            )
            .unwrap();
        assert!(triple.to_dot().is_err());
        assert!(triple.to_compact_dot_graph(&explicit).is_err());
        let pair = one_loop()
            .with_numerator_fragments([(left, fragment(head_a)), (right, fragment(head_b))], [])
            .unwrap();
        let explicit = ExplicitFactors {
            vertices: BTreeSet::from([left, right]),
            ..ExplicitFactors::default()
        };
        let text = pair.to_compact_dot_graph(&explicit).unwrap().debug_dot();
        let restored = DotDiagram::from_dot(pair.model_arc(), &text).unwrap();
        assert_eq!(restored.diagram.to_dot().unwrap(), pair.to_dot().unwrap());
    }

    #[test]
    fn short_dot_refuses_an_edge_numerator_encoding_the_local_shorthand() {
        // Uncooking keeps a reversibly encoded `eid(0)` inside scalar-tagged metadata, so the
        // export writes the encoded symbol, which the reader decodes and resolves to the
        // edge's own index.
        let encoded = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .cook_function(
                function!(symbol!("feynkit_graph::eid"), 0)
                    .as_fun_view()
                    .unwrap(),
            )
            .unwrap();
        let numerator = function!(
            symbol!("feynkit_graph::compact_scalar_metadata"; Scalar),
            encoded
        );
        let edge = EdgeId(1);
        let diagram = one_loop()
            .with_numerator_fragments(
                [],
                [(
                    edge,
                    Arc::new(NumeratorInterface::admit(numerator, None).unwrap()),
                )],
            )
            .unwrap();
        let explicit = ExplicitFactors {
            edges: BTreeSet::from([edge]),
            ..ExplicitFactors::default()
        };
        match diagram.to_compact_dot_graph(&explicit) {
            Err(DiagramError::CompactUnrepresentable { reason })
                if reason.contains("shorthand in the numerator of edge 1") => {}
            other => panic!("expected the encoded shorthand to be refused: {other:?}"),
        }
    }

    #[test]
    fn short_dot_refuses_explicit_fragments_of_unknown_vertices_and_edges() {
        let bubble = one_loop();
        let vertices = ExplicitFactors {
            vertices: BTreeSet::from([VertexId(2)]),
            ..ExplicitFactors::default()
        };
        assert!(matches!(
            bubble.to_compact_dot_graph(&vertices),
            Err(DiagramError::UnknownVertex { vertex: 2, .. })
        ));
        let edges = ExplicitFactors {
            edges: BTreeSet::from([EdgeId(4)]),
            ..ExplicitFactors::default()
        };
        assert!(matches!(
            bubble.to_compact_dot_graph(&edges),
            Err(DiagramError::UnknownEdge { edge: 4, .. })
        ));
    }

    #[test]
    fn short_dot_refuses_a_port_that_its_fragment_also_writes_bare() {
        // `mink(4, i) * A_i` exposes `i` once but writes it twice, so beside `B_i` the
        // product uses `i` three times.
        let slot = Minkowski {}
            .new_rep(4)
            .to_symbolic([AbstractIndex::try_from(
                function!(symbols::hedge_index(), 40, 1).as_view(),
            )
            .unwrap()
            .to_atom()]);
        let [head_a, head_b] = [
            tensor_symbol!("feynkit_graph::compact_bare_a"),
            tensor_symbol!("feynkit_graph::compact_bare_b"),
        ];
        let fragment = |expression: Atom| Arc::new(SymbolicTensor::infer(expression).unwrap());
        let [left, right] = [VertexId(0), VertexId(1)];
        let diagram = one_loop()
            .with_numerator_fragments(
                [
                    (left, fragment(&slot * function!(head_a, &slot))),
                    (right, fragment(function!(head_b, &slot))),
                ],
                [],
            )
            .unwrap();
        let explicit = ExplicitFactors {
            vertices: BTreeSet::from([left, right]),
            ..ExplicitFactors::default()
        };
        assert!(diagram.to_dot().is_err());
        assert!(diagram.to_compact_dot_graph(&explicit).is_err());
    }

    #[test]
    fn short_dot_refuses_same_oriented_colour_ports_whose_product_is_a_power() {
        // Two equal fundamental colour fragments `A_i` multiply to `A_i^2`, which keeps
        // both ports but is not admitted as a source artifact, composed or not.
        let slot = ColorFundamental {}
            .new_rep(3)
            .to_symbolic([AbstractIndex::try_from(
                function!(symbols::hedge_index(), 41, 1).as_view(),
            )
            .unwrap()
            .to_atom()]);
        let fragment = Arc::new(
            SymbolicTensor::infer(function!(
                tensor_symbol!("feynkit_graph::compact_colour_power"),
                &slot
            ))
            .unwrap(),
        );
        let [left, right] = [VertexId(0), VertexId(1)];
        let diagram = one_loop()
            .with_numerator_fragments([(left, Arc::clone(&fragment)), (right, fragment)], [])
            .unwrap();
        let explicit = ExplicitFactors {
            vertices: BTreeSet::from([left, right]),
            ..ExplicitFactors::default()
        };
        assert!(diagram.to_compact_dot_graph(&explicit).is_err());
        assert!(diagram.to_dot().is_err());
        // An already composed aggregate is admitted all the same.
        assert!(diagram.numerator().is_ok());
        assert!(diagram.to_compact_dot_graph(&explicit).is_err());
        assert!(diagram.to_dot().is_err());
    }

    #[test]
    fn short_dot_round_trips_composite_and_slice_dimensions() {
        let root = Dimension::from(symbol!("feynkit_graph::compact_dimension_d"));
        let [regulated, adjoint] = [
            parse!("4 - 2*feynkit_graph::compact_dimension_eps"),
            parse!("feynkit_graph::compact_dimension_nc^2 - 1"),
        ]
        .map(|dimension| Dimension::try_from(dimension.as_view()).unwrap());
        let physical = root.slice(0, 4).unwrap();
        assert!(matches!(
            [regulated, adjoint, physical],
            [Dimension::Expr(_), Dimension::Expr(_), Dimension::Slice(_)]
        ));
        let index = |id: i64| function!(symbols::hedge_index(), id, 1);
        let lorentz =
            |dimension: Dimension, id| Minkowski {}.new_rep(dimension).to_symbolic([index(id)]);
        // Vertices joined by a regulated Lorentz, a composite colour and a physical index.
        let fragment = |head: Symbol, physical: Dimension| {
            let expression = function!(
                head,
                lorentz(regulated, 50),
                ColorAdjoint {}.new_rep(adjoint).to_symbolic([index(51)]),
                lorentz(physical, 52)
            );
            Arc::new(NumeratorInterface::admit(expression, None).unwrap())
        };
        let [head_a, head_b, head_c] = [
            tensor_symbol!("feynkit_graph::compact_dimension_a"),
            tensor_symbol!("feynkit_graph::compact_dimension_b"),
            tensor_symbol!("feynkit_graph::compact_dimension_c"),
        ];
        let [left, right] = [VertexId(0), VertexId(1)];
        let edge = EdgeId(1);
        // A private pair in the same subspace.
        let pair = function!(head_c, lorentz(physical, 53)).pow(Atom::num(2));
        let pair = Arc::new(NumeratorInterface::admit(pair, None).unwrap());
        let explicit = ExplicitFactors {
            vertices: BTreeSet::from([left, right]),
            edges: BTreeSet::from([edge]),
            projector: true,
            ..ExplicitFactors::default()
        };
        // The cache is shared by diagrams that differ only in a dimension. An index of the
        // subspace and one of its root are two indices, as in the product of the fragments.
        let mut cache = SourceNotationCache::default();
        for (other, open_ports) in [(physical, 0), (root, 2)] {
            let projector = function!(head_c, lorentz(other, 54)).pow(Atom::num(2));
            let diagram = one_loop()
                .with_numerator_fragments(
                    [
                        (left, fragment(head_a, physical)),
                        (right, fragment(head_b, other)),
                    ],
                    [(edge, Arc::clone(&pair))],
                )
                .unwrap()
                .with_projector(NumeratorInterface::admit(projector, None).unwrap());
            assert!(FeynmanDiagram::fragments_contract_pairwise(live_fragments(
                &diagram
            )));
            assert_eq!(
                diagram
                    .numerator()
                    .unwrap()
                    .structure()
                    .logical_slots()
                    .len(),
                open_ports
            );
            let text = diagram.to_compact_dot_with(&explicit, &mut cache).unwrap();
            assert_eq!(
                text,
                diagram.to_compact_dot_graph(&explicit).unwrap().debug_dot()
            );
            assert!(!text.contains("cooked"), "{text}");
            let restored = DotDiagram::from_dot(diagram.model_arc(), &text).unwrap();
            assert_eq!(
                restored.diagram.to_dot().unwrap(),
                diagram.to_dot_with(&mut cache).unwrap()
            );
            assert!(matches!(
                restored.diagram.refuse_split_indices("a test", None),
                Err(DiagramError::SplitIndices { .. })
            ));
        }
    }

    /// The colour triplet slot `cof(3, name)`, or its dual `dind(cof(3, name))`.
    fn colour_slot(name: &str, dual: bool) -> Atom {
        let triplet = ColorFundamental {}.new_rep(3).to_lib();
        let representation = if dual { triplet.dual() } else { triplet };
        representation
            .slot::<AbstractIndex, _>(AbstractIndex::Symbol(
                symbol!(&format!("feynkit_graph::compact_{name}")).into(),
            ))
            .to_atom()
    }

    fn colour_leaf(head: &str, name: &str, dual: bool) -> Atom {
        function!(
            tensor_symbol!(&format!("feynkit_graph::compact_{head}")),
            colour_slot(name, dual)
        )
    }

    /// `S + bracket(S)` of the closed scalar `S = P_i Q^i`, which finishing merges into
    /// `2 S`.
    fn unfinished_double() -> Atom {
        let closed = colour_leaf("p", "i", false) * colour_leaf("q", "i", true);
        &closed + function!(SPENSO_TAG.bracket, closed)
    }

    fn declared(expression: Atom, ports: &[Atom]) -> Arc<SymbolicTensor<PartialStructure>> {
        let ports = ports.iter().map(|port| {
            let slot = SlotMatcher::default()
                .parse::<LibraryRep, AbstractIndex>(port.as_view())
                .unwrap();
            slot.rep().slot(PartialIndex::Explicit(slot.aind()))
        });
        Arc::new(
            SymbolicTensor::from_declared_parts(
                expression,
                PartialStructure::from_logical_slots(ports),
            )
            .unwrap(),
        )
    }

    #[test]
    fn dual_colour_ports_contract_pairwise() {
        let fragments = [colour_leaf("a", "i", false), colour_leaf("b", "i", true)]
            .map(|expression| SymbolicTensor::infer(expression).unwrap());
        assert!(FeynmanDiagram::fragments_contract_pairwise(&fragments));
        // Either fragment alone keeps its single written port open.
        assert!(FeynmanDiagram::fragments_contract_pairwise(&fragments[1..]));
        // Two triplet ports of the same orientation do not contract.
        let same_oriented = [colour_leaf("a", "i", false), colour_leaf("b", "i", false)]
            .map(|expression| SymbolicTensor::infer(expression).unwrap());
        assert!(!FeynmanDiagram::fragments_contract_pairwise(&same_oriented));
    }

    fn live_fragments(
        diagram: &FeynmanDiagram,
    ) -> impl Iterator<Item = &SymbolicTensor<PartialStructure>> {
        diagram
            .edges()
            .map(|(_, _, edge)| &*edge.numerator)
            .chain(diagram.vertices().map(|(_, vertex)| &*vertex.numerator))
    }

    #[test]
    fn standard_model_rule_fragments_take_the_pairwise_shortcut() {
        // A quark-gluon vertex correction as the standard model's rules complete it: the
        // quark propagator `MD g(b_1, b_2) + Q_e gamma(b_2, b_1, e)` writes its spinor
        // ports once in each term and its Lorentz index `e` as a private pair, and the
        // three-gluon vertex writes each port once in each of its six terms.
        let diagram = FeynmanDiagram::from_dot(
            Arc::new(feynkit_model::Model::standard_model()),
            include_str!("../tests/fixtures/sm_quark_gluon_vertex.dot"),
        )
        .unwrap();
        assert!(FeynmanDiagram::fragments_contract_pairwise(live_fragments(
            &diagram
        )));
        let quark = &diagram.graph[EdgeIndex(1)].numerator;
        let three_gluon = &diagram.graph[NodeIndex(2)].numerator;
        assert!(matches!(quark.expression().as_view(), AtomView::Mul(_)));
        assert!(matches!(
            three_gluon.expression().as_view(),
            AtomView::Mul(_)
        ));
        for fragment in [quark, three_gluon] {
            assert!(FeynmanDiagram::fragments_contract_pairwise([&**fragment]));
        }
        let explicit = ExplicitFactors {
            vertices: diagram.vertices().map(|(vertex, _)| vertex).collect(),
            edges: diagram
                .edges()
                .filter(|(_, _, edge)| edge.external.is_none())
                .map(|(edge, ..)| edge)
                .collect(),
            projector: true,
            ..ExplicitFactors::default()
        };
        let text = diagram.to_compact_dot_graph(&explicit).unwrap().debug_dot();
        let restored = DotDiagram::from_dot(diagram.model_arc(), &text).unwrap();
        assert_eq!(
            restored.diagram.to_dot().unwrap(),
            diagram.to_dot().unwrap()
        );
    }

    #[test]
    fn pairwise_shortcut_refuses_uses_that_only_the_product_checks() {
        let closed = || colour_leaf("p", "i", false) * colour_leaf("q", "i", true);
        // A port missing from a term is neither a port written once in every term nor a
        // pair, and neither is the square of a pair, which writes its index four times.
        // Admission refuses both, so only their counts are checked.
        for (expression, written) in [
            (Atom::num(1) + colour_leaf("v", "i", false), 0b11),
            (closed().pow(Atom::num(2)), 1 << 4),
        ] {
            let occurrences =
                term_occurrences(expression.as_view(), &mut SlotMatcher::default()).unwrap();
            assert!(
                occurrences.len() == 1
                    && occurrences
                        .values()
                        .all(|&count| count == Occurrences(written)),
                "{expression}"
            );
        }
        // A bracket, which finishing can merge with an equal term.
        let bracketed = declared(function!(SPENSO_TAG.bracket, closed()), &[]);
        assert!(!FeynmanDiagram::fragments_contract_pairwise([&*bracketed]));
        // The pair alone is private.
        let pair = SymbolicTensor::infer(closed()).unwrap();
        assert!(FeynmanDiagram::fragments_contract_pairwise([&pair]));
        // Equal factors with indices in two fragments merge into a power in their product.
        let vector = SymbolicTensor::infer(function!(
            tensor_symbol!("feynkit_graph::compact_vector"),
            lorentz_slot("mu")
        ))
        .unwrap();
        assert!(!FeynmanDiagram::fragments_contract_pairwise([
            &vector, &vector
        ]));
    }

    #[test]
    fn rule_shaped_colour_flow_takes_the_pairwise_shortcut() {
        // The colour flow of a quark self-energy as the rules write it: each vertex and
        // the quark propagator take a triplet and give its dual.
        let flow = |head: &str, from: &str, to: &str| {
            Arc::new(
                SymbolicTensor::infer(function!(
                    tensor_symbol!(&format!("feynkit_graph::compact_{head}")),
                    colour_slot(from, false),
                    colour_slot(to, true)
                ))
                .unwrap(),
            )
        };
        let [left, right] = [VertexId(0), VertexId(1)];
        let quark = EdgeId(1);
        let diagram = one_loop()
            .with_numerator_fragments(
                [
                    (left, flow("t", "h0", "h1")),
                    (right, flow("t", "h2", "h5")),
                ],
                [(quark, flow("propagator", "h1", "h2"))],
            )
            .unwrap();
        let live = diagram
            .edges()
            .map(|(_, _, edge)| &*edge.numerator)
            .chain(diagram.vertices().map(|(_, vertex)| &*vertex.numerator));
        assert!(FeynmanDiagram::fragments_contract_pairwise(live));
        let explicit = ExplicitFactors {
            vertices: BTreeSet::from([left, right]),
            edges: BTreeSet::from([quark]),
            ..ExplicitFactors::default()
        };
        let text = diagram.to_compact_dot_graph(&explicit).unwrap().debug_dot();
        let restored = DotDiagram::from_dot(diagram.model_arc(), &text).unwrap();
        assert_eq!(
            restored.diagram.to_dot().unwrap(),
            diagram.to_dot().unwrap()
        );
    }

    #[test]
    fn short_dot_refuses_a_port_that_its_fragment_repeats_once_finished() {
        // `(S + bracket(S)) V_i` is admitted as declared, but finishing it gives
        // `2 P_i Q^i V_i`, which writes `i` three times.
        let port = colour_slot("i", false);
        let fragment = declared(unfinished_double() * colour_leaf("v", "i", false), &[port]);
        let vertex = VertexId(0);
        let diagram = one_loop()
            .with_numerator_fragments([(vertex, fragment)], [])
            .unwrap();
        let explicit = ExplicitFactors {
            vertices: BTreeSet::from([vertex]),
            ..ExplicitFactors::default()
        };
        assert!(diagram.to_dot().is_err());
        assert!(diagram.to_compact_dot_graph(&explicit).is_err());
    }

    #[test]
    fn short_dot_agrees_with_annotated_export_on_a_lone_unwritten_port() {
        let port = colour_slot("i", false);
        let vertex = VertexId(0);
        let diagram = one_loop()
            .with_numerator_fragments([(vertex, declared(Atom::num(0), &[port]))], [])
            .unwrap();
        let explicit = ExplicitFactors {
            vertices: BTreeSet::from([vertex]),
            ..ExplicitFactors::default()
        };
        // The zero's nominal port is the aggregate's, which both exports admit.
        let text = diagram.to_compact_dot_graph(&explicit).unwrap().debug_dot();
        let restored = DotDiagram::from_dot(diagram.model_arc(), &text).unwrap();
        assert_eq!(
            restored.diagram.to_dot().unwrap(),
            diagram.to_dot().unwrap()
        );
    }

    #[test]
    fn short_dot_states_an_empty_interface_that_inference_would_finish() {
        let vertex = VertexId(0);
        let diagram = one_loop()
            .with_numerator_fragments([(vertex, declared(unfinished_double(), &[]))], [])
            .unwrap();
        let explicit = ExplicitFactors {
            vertices: BTreeSet::from([vertex]),
            ..ExplicitFactors::default()
        };
        let text = diagram.to_compact_dot_graph(&explicit).unwrap().debug_dot();
        assert_eq!(text.matches(r#"num_interface="[]""#).count(), 1, "{text}");
        let restored = DotDiagram::from_dot(diagram.model_arc(), &text).unwrap();
        assert_eq!(
            restored.diagram.to_dot().unwrap(),
            diagram.to_dot().unwrap()
        );
        // A scalar that inference reads back alike states no interface.
        let plain = one_loop()
            .with_numerator_fragments(
                [(
                    vertex,
                    declared(
                        colour_leaf("p", "i", false) * colour_leaf("q", "i", true),
                        &[],
                    ),
                )],
                [],
            )
            .unwrap();
        let text = plain.to_compact_dot_graph(&explicit).unwrap().debug_dot();
        assert!(!text.contains(DotKeys::NUM_INTERFACE), "{text}");
    }

    fn lorentz_slot(name: &str) -> Atom {
        Minkowski {}.new_rep(4).to_symbolic([AbstractIndex::Symbol(
            symbol!(&format!("feynkit_graph::compact_{name}")).into(),
        )
        .to_atom()])
    }

    /// Both exports of `diagram` with the fragments of `vertices` written refuse it.
    fn assert_both_exports_refuse(diagram: &FeynmanDiagram, vertices: [VertexId; 2]) {
        let explicit = ExplicitFactors {
            vertices: BTreeSet::from(vertices),
            ..ExplicitFactors::default()
        };
        assert!(diagram.to_dot().is_err());
        assert!(diagram.to_compact_dot_graph(&explicit).is_err());
    }

    #[test]
    fn short_dot_refuses_an_indeterminate_fragment_beside_a_port() {
        // The product collapses to the indeterminate coefficient and drops `V_i`, whose
        // port the aggregate still declares.
        let indeterminate = SymbolicTensor::infer(Atom::num(Coefficient::indeterminate())).unwrap();
        let port = SymbolicTensor::infer(colour_leaf("v", "i", false)).unwrap();
        assert!(!FeynmanDiagram::fragments_contract_pairwise([
            &indeterminate,
            &port
        ]));
        let vertices = [VertexId(0), VertexId(1)];
        let diagram = one_loop()
            .with_numerator_fragments(
                [
                    (vertices[0], Arc::new(indeterminate)),
                    (vertices[1], Arc::new(port)),
                ],
                [],
            )
            .unwrap();
        assert_both_exports_refuse(&diagram, vertices);
    }

    #[test]
    fn short_dot_refuses_an_anonymous_port_beside_named_ones() {
        // A zero with one anonymous Lorentz port beside `T_ij`, which the product cannot
        // contract by position unambiguously.
        let anonymous = NumeratorInterface::admit(
            Atom::num(0),
            Some(NumeratorInterface(vec![
                Minkowski {}.new_rep(4).to_symbolic([]),
            ])),
        )
        .unwrap();
        let named = SymbolicTensor::infer(function!(
            tensor_symbol!("feynkit_graph::compact_t"),
            lorentz_slot("i"),
            lorentz_slot("j")
        ))
        .unwrap();
        assert!(!FeynmanDiagram::fragments_contract_pairwise([
            &anonymous, &named
        ]));
        let vertices = [VertexId(0), VertexId(1)];
        let diagram = one_loop()
            .with_numerator_fragments(
                [
                    (vertices[0], Arc::new(anonymous)),
                    (vertices[1], Arc::new(named)),
                ],
                [],
            )
            .unwrap();
        assert_both_exports_refuse(&diagram, vertices);
    }

    #[test]
    fn short_dot_states_an_empty_edge_interface_that_inference_refuses() {
        // A declared scalar square of anonymous axes, which inference refuses to multiply.
        let anonymous = Minkowski {}.new_rep(4).to_symbolic([]);
        let square = function!(
            tensor_symbol!("feynkit_graph::compact_t"),
            &anonymous,
            &anonymous,
            &anonymous
        )
        .pow(Atom::num(2));
        assert!(NumeratorInterface::admit(square.clone(), None).is_err());
        let edge = EdgeId(1);
        let numerator =
            NumeratorInterface::admit(square, Some(NumeratorInterface(Vec::new()))).unwrap();
        let diagram = one_loop()
            .with_numerator_fragments([], [(edge, Arc::new(numerator))])
            .unwrap();
        let explicit = ExplicitFactors {
            edges: BTreeSet::from([edge]),
            ..ExplicitFactors::default()
        };
        let text = diagram.to_compact_dot_graph(&explicit).unwrap().debug_dot();
        assert_eq!(text.matches(r#"num_interface="[]""#).count(), 1, "{text}");
        let restored = DotDiagram::from_dot(diagram.model_arc(), &text).unwrap();
        assert_eq!(
            restored.diagram.to_dot().unwrap(),
            diagram.to_dot().unwrap()
        );
    }
}
