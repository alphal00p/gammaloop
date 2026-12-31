//! Resolve compact physics DOT against a model before ordinary diagram finalization.

use super::finalization::{IndexOwner, IndexOwners};
use super::{
    Arc, Atom, BTreeMap, BTreeSet, DiagramCut, DiagramEdge, DiagramEndpoint, DiagramError,
    DiagramHalfEdge, DiagramSourceMap, DiagramSpectatorCut, DiagramThresholdCandidate,
    DiagramVertex, DotAttributes, DotDiagram, DotDialect, DotGraph, DotKeys, EdgeId,
    ExplicitFactors, ExternalLeg, ExternalState, FeynmanDiagram, FeynmanDiagramBuilder, Flow,
    HedgePair, LoopMomentumBasis, Model, ModelError, NodeIndex, NumeratorInterface, ONE,
    Orientation, PartialStructure, ParticleId, SuBitGraph, SymbolicTensor, VertexId, VertexRuleId,
    VertexSlot, is_unit, symbols,
};
use feynkit_model::VertexRole;
use linnet::half_edge::subgraph::Inclusion;
use std::sync::LazyLock;
use symbolica::atom::AtomCore;
use symbolica::atom::{AtomView, FunctionBuilder, Symbol};
use symbolica::symbol;

/// Edge-numerator shorthand for the edge index and its endpoint half-edge indices.
static LOCAL_EDGE: LazyLock<Symbol> = LazyLock::new(|| symbol!("gammalooprs::eid"));
static LOCAL_SOURCE: LazyLock<Symbol> = LazyLock::new(|| symbol!("gammalooprs::source"));
static LOCAL_SINK: LazyLock<Symbol> = LazyLock::new(|| symbol!("gammalooprs::sink"));
static LOCAL_EDGE_GRAPH: LazyLock<Symbol> = LazyLock::new(|| symbol!("feynkit_graph::eid"));
static LOCAL_SOURCE_GRAPH: LazyLock<Symbol> = LazyLock::new(|| symbol!("feynkit_graph::source"));
static LOCAL_SINK_GRAPH: LazyLock<Symbol> = LazyLock::new(|| symbol!("feynkit_graph::sink"));

/// Graph keys that refer to the diagram's edges and half-edges by index.
const GRAPH_FRAME_KEYS: [&str; 7] = [
    DotKeys::CUTS,
    DotKeys::TOPOLOGY_THRESHOLD_CANDIDATES,
    DotKeys::SPECTATOR_CUTS,
    DotKeys::LOOP_MOMENTUM_BASIS,
    DotKeys::HALF_EDGE_ORDER,
    DotKeys::NUMERATOR,
    DotKeys::NUM_INTERFACE,
];

/// Edge keys that refer to the diagram's edges and half-edges by index.
const EDGE_FRAME_KEYS: [&str; 3] = [
    DotKeys::EXTERNAL,
    DotKeys::SOURCE_SLOT,
    DotKeys::TARGET_SLOT,
];

/// Resolved compact vertex interaction and endpoint slot order `(edge_index, is_source)`.
pub(crate) type CompactVertexMatch = (Option<VertexRuleId>, Vec<(usize, bool)>);

/// Enumerated separating cuts and `>= 2`-edge threshold `(left, right)` half-edge partitions.
pub(crate) type CompactCutEnumeration = (
    Vec<DiagramCut>,
    Vec<(Vec<DiagramHalfEdge>, Vec<DiagramHalfEdge>)>,
);

/// The cut data a compact input states instead of leaving it to the enumeration.
struct CompactCuts {
    cuts: Option<Vec<DiagramCut>>,
    thresholds: Option<Vec<DiagramThresholdCandidate>>,
    spectators: Option<Vec<DiagramSpectatorCut>>,
}

impl CompactCuts {
    fn read(attributes: &BTreeMap<String, String>) -> Result<Self, DiagramError> {
        Ok(Self {
            cuts: FeynmanDiagram::json_attribute(attributes, "graph", DotKeys::CUTS)?,
            thresholds: FeynmanDiagram::json_attribute(
                attributes,
                "graph",
                DotKeys::TOPOLOGY_THRESHOLD_CANDIDATES,
            )?,
            // No spectator cuts, as full exports write for ordinary graphs, mark nothing.
            spectators: FeynmanDiagram::json_attribute::<Vec<_>>(
                attributes,
                "graph",
                DotKeys::SPECTATOR_CUTS,
            )?
            .filter(|spectators| !spectators.is_empty()),
        })
    }
}

impl FeynmanDiagram {
    /// Read compact DOT: particles by name or PDG code, optional numerators, cut tags
    /// and loop slots, with interactions and slots matched against the model.
    ///
    /// An `is_cut` tag on one internal edge, or matching tags on an incoming and an
    /// outgoing dangling leg, mark a cross-section initial state. Such a diagram keeps
    /// every separating cut as a physical cut, or only those whose particles are one of
    /// the graph's `final_state` alternatives: comma-separated particles, with `|`
    /// joining alternatives.
    ///
    /// A graph whose initial states are all tagged internal edges keeps its DOT edge
    /// indices and, as does an amplitude, its DOT half-edge order, except that the
    /// incoming half-edges of the initial states are ordered among themselves by
    /// connection: the rank of the tag, which also numbers the leg. Dangling tagged legs are instead
    /// sewn, which renumbers edges and half-edges and transports the expressions, which
    /// refer to the DOT indices. The returned source map records where each DOT vertex
    /// and edge went.
    ///
    /// Every other key of the annotated dialect is read too, as an explicit value of
    /// what the compact reader would otherwise rebuild: see
    /// [`DotDiagram::COMPACT_KEYS`] and [`DotDiagram::COMPACT_SPELLINGS`]. A value that
    /// contradicts the rest of the graph is an error naming its key.
    pub fn from_compact_dot(
        model: Arc<Model>,
        parsed: DotGraph,
    ) -> Result<DotDiagram, DiagramError> {
        let split = Self::check_compact_keys(&parsed)?;
        let attributes = &parsed.global_data.statements;
        let name = match Self::json_attribute(attributes, "graph", DotKeys::FEYNKIT_NAME)? {
            Some(name) => name,
            None => Some(parsed.global_data.name.clone()),
        };
        let mut builder = FeynmanDiagramBuilder::new(Arc::clone(&model), name);
        if let Some(value) = attributes.get(DotKeys::SYMMETRY_FACTOR) {
            builder.symmetry_factor =
                value
                    .parse()
                    .map_err(|_| DiagramError::InvalidDotAttribute {
                        target: "graph".into(),
                        attribute: DotKeys::SYMMETRY_FACTOR,
                        value: value.clone(),
                    })?;
        }
        if let Some(value) = attributes.get(DotKeys::OVERALL_FACTOR) {
            builder.overall_factor =
                Self::parse_expression(Some(&model), DotKeys::OVERALL_FACTOR, value.clone())?;
        }
        let parse = |field, value| Self::parse_expression(Some(&model), field, value);
        let prefactor = Self::spelled(
            attributes,
            "graph",
            [DotKeys::NUM, DotKeys::NUMERATOR_PREFACTOR],
            parse,
        )?;
        let projector = (attributes.get(DotKeys::PROJECTOR))
            .map(|value| parse(DotKeys::PROJECTOR, value.clone()))
            .transpose()?;
        for (expression, keys, metadata, destination) in [
            (
                prefactor,
                &[DotKeys::NUM, DotKeys::NUMERATOR_PREFACTOR][..],
                DotKeys::NUMERATOR_PREFACTOR_INTERFACE,
                &mut builder.numerator_prefactor,
            ),
            (
                projector,
                &[DotKeys::PROJECTOR][..],
                DotKeys::PROJECTOR_INTERFACE,
                &mut builder.projector,
            ),
        ] {
            Self::refuse_lonely_interface(attributes, "graph", metadata, keys)?;
            if let Some(expression) = expression {
                *destination = Self::ported_expression(&model, attributes, expression, metadata)?;
            }
        }
        let numerator = Self::dot_numerator(&model, attributes)?;
        let mut explicit = ExplicitFactors {
            projector: attributes.contains_key(DotKeys::PROJECTOR),
            ..ExplicitFactors::default()
        };
        let mut vertex_attributes = Vec::new();
        let mut nodes = BTreeMap::new();
        for (node, _, data) in parsed.iter_nodes() {
            let name = (data.statements.get(DotKeys::FEYNKIT_NAME))
                .or(data.name.as_ref())
                .cloned()
                .unwrap_or_else(|| format!("v{}", node.0));
            let target = format!("vertex {name}");
            Self::refuse_lonely_interface(
                &data.statements,
                &target,
                DotKeys::NUM_INTERFACE,
                &[DotKeys::NUM, DotKeys::NUMERATOR],
            )?;
            let numerator = Self::spelled(
                &data.statements,
                &target,
                [DotKeys::NUM, DotKeys::NUMERATOR],
                |_, value| Self::parse_expression(Some(&model), "vertex numerator", value),
            )?
            .map(|num| {
                Self::ported_expression(&model, &data.statements, num, DotKeys::NUM_INTERFACE)
            })
            .transpose()?;
            let given = numerator.is_some();
            let vertex = builder.add_vertex(DiagramVertex {
                name,
                interaction: None,
                numerator: numerator.map(Arc::new).unwrap_or_else(|| Arc::clone(&ONE)),
            });
            if given {
                explicit.vertices.insert(vertex);
            }
            nodes.insert(node, vertex);
            vertex_attributes.push(data.statements.clone());
        }
        let mut cut_tags = BTreeMap::new();
        let mut legs = Vec::new();
        for (_, edge_id, data) in parsed.iter_edges() {
            let target = format!("edge {}", edge_id.0);
            if let Some(value) = data.data.statements.get(DotKeys::IS_CUT) {
                let tag =
                    value
                        .parse::<usize>()
                        .map_err(|_| DiagramError::InvalidDotAttribute {
                            target: target.clone(),
                            attribute: DotKeys::IS_CUT,
                            value: value.clone(),
                        })?;
                cut_tags.insert(tag, 0);
            }
            legs.push(Self::json_attribute::<Option<ExternalLeg>>(
                &data.data.statements,
                &target,
                DotKeys::EXTERNAL,
            )?);
        }
        for (connection, value) in cut_tags.values_mut().enumerate() {
            *value = connection;
        }
        // An internal edge with an explicit external leg is a sewn initial state too.
        let sewn = !cut_tags.is_empty()
            || parsed.iter_edges().any(|(pair, edge_id, _)| {
                !matches!(pair, HedgePair::Unpaired { .. })
                    && matches!(legs[edge_id.0], Some(Some(_)))
            });
        // Inferred legs take the indices and connections explicit legs leave free.
        let explicit_legs = legs.iter().flatten().flatten();
        let taken_indices = explicit_legs
            .clone()
            .map(|leg| leg.index)
            .collect::<BTreeSet<_>>();
        let taken_connections = explicit_legs
            .map(|leg| leg.connection)
            .collect::<BTreeSet<_>>();
        let mut next_connection = cut_tags.len();
        let mut next_external = 0;
        let mut loop_edges = BTreeMap::new();
        let mut internal = Vec::new();
        let mut explicit_edges = BTreeSet::new();
        let mut explicit_slots = Vec::new();
        let mut tagged_legs = BTreeMap::<usize, Vec<(Flow, ParticleId)>>::new();
        // Builder edges and half-edges of every DOT edge and half-edge, to transport
        // cross-section expressions and to index the edge attributes.
        let mut builder_edges = BTreeMap::new();
        let mut builder_half_edges = BTreeMap::new();
        let half_edge = |edge, endpoint| DiagramHalfEdge { edge, endpoint };
        let mut edge_attributes = Vec::new();
        for (pair, edge_id, data) in parsed.iter_edges() {
            let attributes = &data.data.statements;
            let target = format!("edge {}", edge_id.0);
            let particle = Self::compact_particle(&model, attributes, &target)?;
            let directed = match attributes.get(DotKeys::DIRECTED) {
                Some(value) => {
                    value
                        .parse::<bool>()
                        .map_err(|_| DiagramError::InvalidDotAttribute {
                            target: target.clone(),
                            attribute: DotKeys::DIRECTED,
                            value: value.clone(),
                        })?
                }
                None => !model.particle_is_self_conjugate(particle),
            };
            if directed && model.particle_is_self_conjugate(particle) {
                return Err(DiagramError::InvalidDotAttribute {
                    target,
                    attribute: DotKeys::DIRECTED,
                    value: "a particle that is its own antiparticle has no direction".into(),
                });
            }
            let expected_orientation = if !directed {
                Orientation::Undirected
            } else if model.particle_by_id(particle)?.is_antiparticle() {
                Orientation::Reversed
            } else {
                Orientation::Default
            };
            // Only an edge's own `dir` is checked; a default `edge [dir=...]` is drawing style.
            if data.data.local_statements.contains_key("dir")
                && data.orientation != expected_orientation
            {
                return Err(DiagramError::InvalidDotAttribute {
                    target,
                    attribute: "dir",
                    value: "explicit orientation disagrees with the model particle".into(),
                });
            }
            let mut edge = DiagramEdge::new(particle, directed);
            if let Some(value) = attributes.get(DotKeys::MASS) {
                edge.mass = Some(Self::parse_expression(
                    Some(&model),
                    DotKeys::MASS,
                    value.clone(),
                )?);
            }
            if let Some(value) = attributes.get(DotKeys::IS_DUMMY) {
                edge.is_dummy =
                    value
                        .parse::<bool>()
                        .map_err(|_| DiagramError::InvalidDotAttribute {
                            target: target.clone(),
                            attribute: DotKeys::IS_DUMMY,
                            value: value.clone(),
                        })?;
            }
            let [source_slot, target_slot] =
                [DotKeys::SOURCE_SLOT, DotKeys::TARGET_SLOT].map(|key| {
                    attributes
                        .get(key)
                        .map(|value| {
                            value.parse().map(VertexSlot).map_err(|_| {
                                DiagramError::InvalidDotAttribute {
                                    target: target.clone(),
                                    attribute: key,
                                    value: value.clone(),
                                }
                            })
                        })
                        .transpose()
                });
            let (source_slot, target_slot) = (source_slot?, target_slot?);
            let tag = attributes
                .get(DotKeys::IS_CUT)
                .map(|value| value.parse::<usize>().expect("validated cut tag"));
            let explicit_leg = legs[edge_id.0].clone();
            let free = |next: &mut usize, taken: &BTreeSet<usize>| {
                while taken.contains(next) {
                    *next += 1;
                }
                *next += 1;
                *next - 1
            };
            let leg = |state, next_external: &mut usize, next_connection: &mut usize| {
                let index = free(next_external, &taken_indices);
                let connection = tag
                    .map(|tag| cut_tags[&tag])
                    .unwrap_or_else(|| free(next_connection, &taken_connections));
                ExternalLeg {
                    name: attributes
                        .get(DotKeys::NAME)
                        .cloned()
                        .unwrap_or_else(|| format!("ext{index}")),
                    index,
                    state,
                    connection,
                }
            };
            let initial_state = tag.is_some() || matches!(explicit_leg, Some(Some(_)));
            let added = match pair {
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. }
                    if initial_state && split =>
                {
                    // A cut internal edge is a sewn initial state: its target receives the
                    // incoming copy and its source emits the outgoing one.
                    Self::check_leg_numerator(&model, attributes, &target)?;
                    let incoming = builder.add_generation_external(
                        nodes[&parsed.node_id(sink)],
                        Flow::Sink,
                        edge.clone(),
                        VertexSlot(0),
                        leg(
                            ExternalState::Incoming,
                            &mut next_external,
                            &mut next_connection,
                        ),
                    )?;
                    let outgoing = builder.add_generation_external(
                        nodes[&parsed.node_id(source)],
                        Flow::Source,
                        edge,
                        VertexSlot(0),
                        leg(
                            ExternalState::Outgoing,
                            &mut next_external,
                            &mut next_connection,
                        ),
                    )?;
                    tagged_legs
                        .entry(tag.expect("split legs come from cut tags"))
                        .or_default()
                        .extend([(Flow::Sink, particle), (Flow::Source, particle)]);
                    builder_half_edges.insert(sink.0, half_edge(incoming, DiagramEndpoint::Target));
                    builder_half_edges
                        .insert(source.0, half_edge(outgoing, DiagramEndpoint::Source));
                    vec![incoming, outgoing]
                }
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. }
                    if initial_state =>
                {
                    // The sewn edge keeps its DOT index. Its leg is the incoming copy,
                    // numbered by its connection, the rank of its tag.
                    Self::check_leg_numerator(&model, attributes, &target)?;
                    let connection = tag.map(|tag| cut_tags[&tag]);
                    edge.external = Some(match (explicit_leg, connection) {
                        (Some(Some(leg)), Some(connection)) if leg.connection != connection => {
                            return Err(DiagramError::InvalidDotAttribute {
                                target,
                                attribute: DotKeys::IS_CUT,
                                value: format!(
                                    "the tag ranks as connection {connection}, the external leg \
                                     has connection {}",
                                    leg.connection
                                ),
                            });
                        }
                        (Some(Some(leg)), _) => leg,
                        (Some(None), _) => {
                            return Err(DiagramError::InvalidDotAttribute {
                                target,
                                attribute: DotKeys::EXTERNAL,
                                value: "an is_cut edge is an initial state and has a leg".into(),
                            });
                        }
                        (None, connection) => {
                            let connection =
                                connection.expect("an initial state without a leg has a cut tag");
                            ExternalLeg {
                                name: (attributes.get(DotKeys::NAME).cloned())
                                    .unwrap_or_else(|| format!("ext{connection}")),
                                index: connection,
                                state: ExternalState::Incoming,
                                connection,
                            }
                        }
                    });
                    let added = builder.add_edge(
                        nodes[&parsed.node_id(source)],
                        nodes[&parsed.node_id(sink)],
                        edge,
                    )?;
                    vec![added]
                }
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                    Self::refuse_lonely_interface(
                        attributes,
                        &target,
                        DotKeys::NUM_INTERFACE,
                        &[DotKeys::NUM, DotKeys::NUMERATOR],
                    )?;
                    let numerator = Self::spelled(
                        attributes,
                        &target,
                        [DotKeys::NUM, DotKeys::NUMERATOR],
                        |_, value| {
                            Self::parse_expression_in_scope(
                                "feynkit_graph",
                                Some(&model),
                                &["eid", "source", "sink"],
                                "edge numerator",
                                value,
                            )
                        },
                    )?
                    .map(|num| {
                        NumeratorInterface::admit(
                            num,
                            attributes
                                .get(DotKeys::NUM_INTERFACE)
                                .map(|value| {
                                    NumeratorInterface::parse_in_scope(
                                        value,
                                        "feynkit_graph",
                                        Some(&model),
                                        &["eid", "source", "sink"],
                                    )
                                })
                                .transpose()?,
                        )
                    })
                    .transpose()?;
                    let numerator_given = numerator.is_some();
                    if let Some(numerator) = numerator {
                        edge.numerator = numerator.into();
                    }
                    let added = builder.add_edge(
                        nodes[&parsed.node_id(source)],
                        nodes[&parsed.node_id(sink)],
                        edge,
                    )?;
                    if numerator_given {
                        explicit_edges.insert(added);
                    }
                    internal.push(added);
                    builder_half_edges.insert(source.0, half_edge(added, DiagramEndpoint::Source));
                    builder_half_edges.insert(sink.0, half_edge(added, DiagramEndpoint::Target));
                    vec![added]
                }
                HedgePair::Unpaired { hedge, flow } => {
                    // Only propagators carry a numerator fragment: the `num` or
                    // `numerator` of an external leg or a sewn initial state must be one.
                    Self::check_leg_numerator(&model, attributes, &target)?;
                    if let Some(tag) = tag {
                        tagged_legs.entry(tag).or_default().push((flow, particle));
                    }
                    let state = match flow {
                        Flow::Sink => ExternalState::Incoming,
                        Flow::Source => ExternalState::Outgoing,
                    };
                    let internal_vertex = nodes[&parsed.node_id(hedge)];
                    let added = if split {
                        builder.add_generation_external(
                            internal_vertex,
                            flow,
                            edge,
                            VertexSlot(0),
                            leg(state, &mut next_external, &mut next_connection),
                        )?
                    } else {
                        if let Some(leg) = explicit_leg {
                            edge.external = leg;
                        } else if !edge.is_dummy {
                            edge.external =
                                Some(leg(state, &mut next_external, &mut next_connection));
                        }
                        let (source, target) = match flow {
                            Flow::Source => (Some(internal_vertex), None),
                            Flow::Sink => (None, Some(internal_vertex)),
                        };
                        builder.add_edge(source, target, edge)?
                    };
                    let endpoint = match flow {
                        Flow::Source => DiagramEndpoint::Source,
                        Flow::Sink => DiagramEndpoint::Target,
                    };
                    builder_half_edges.insert(hedge.0, half_edge(added, endpoint));
                    vec![added]
                }
            };
            builder_edges.insert(edge_id.0, added[0]);
            if source_slot.is_some() || target_slot.is_some() {
                explicit_slots.push((added[0], source_slot, target_slot));
            }
            for added in &added {
                edge_attributes.push((*added, attributes.clone()));
            }
            if let Some(value) = attributes.get(DotKeys::LMB_ID) {
                let slot =
                    value
                        .parse::<usize>()
                        .map_err(|_| DiagramError::InvalidDotAttribute {
                            target: target.clone(),
                            attribute: DotKeys::LMB_ID,
                            value: value.clone(),
                        })?;
                if !internal.contains(&added[0]) || loop_edges.insert(slot, added[0]).is_some() {
                    return Err(DiagramError::InvalidDotAttribute {
                        target,
                        attribute: DotKeys::LMB_ID,
                        value: "loop slots must be unique and belong to uncut internal edges"
                            .into(),
                    });
                }
            }
        }
        if let Some(listed) = Self::listed_edges(attributes, DotKeys::LOOP_MOMENTUM_EDGES)? {
            let invalid = |message: &str| DiagramError::InvalidDotAttribute {
                target: "graph".into(),
                attribute: DotKeys::LOOP_MOMENTUM_EDGES,
                value: format!("{}: {message}", attributes[DotKeys::LOOP_MOMENTUM_EDGES]),
            };
            let edges = listed
                .into_iter()
                .map(|edge| {
                    (builder_edges.get(&edge).copied())
                        .filter(|edge| internal.contains(edge))
                        .ok_or_else(|| invalid("not an uncut internal edge"))
                })
                .collect::<Result<Vec<_>, _>>()?;
            let edges = edges.into_iter().enumerate().collect::<BTreeMap<_, _>>();
            if !loop_edges.is_empty() && loop_edges != edges {
                return Err(invalid("disagrees with lmb_id"));
            }
            loop_edges = edges;
        }
        for (tag, legs) in &tagged_legs {
            if legs.len() != 2 || legs[0].0 == legs[1].0 || legs[0].1 != legs[1].1 {
                return Err(DiagramError::InvalidDotAttribute {
                    target: "external legs".into(),
                    attribute: DotKeys::IS_CUT,
                    value: format!(
                        "tag {tag} must pair one incoming and one outgoing leg of the same particle"
                    ),
                });
            }
        }
        Self::assign_compact_interactions(&model, &parsed, &nodes, &mut builder, &explicit)?;
        for (edge, source_slot, target_slot) in &explicit_slots {
            let data = &mut builder.edges[edge.0].1;
            data.source_slot = source_slot.unwrap_or(data.source_slot);
            data.target_slot = target_slot.unwrap_or(data.target_slot);
        }
        Self::check_stated_slots(&model, &builder, &explicit_slots)?;
        if split {
            // Finalization relabels the expressions of a sewn diagram from their
            // provisional indices, so move the DOT indices to those first.
            let owners = IndexOwners::new();
            let transport = |atom: &Atom| -> Result<Atom, DiagramError> {
                owners
                    .relabel(atom, |owner, index| {
                        match owner {
                            IndexOwner::HalfEdge => builder_half_edges
                                .get(&index)
                                .map(|half_edge| half_edge.provisional_index()),
                            IndexOwner::Vertex => {
                                nodes.get(&NodeIndex(index)).map(|vertex| vertex.0)
                            }
                            IndexOwner::Edge | IndexOwner::Momentum | IndexOwner::ExternalState => {
                                builder_edges.get(&index).map(|edge| edge.0)
                            }
                        }
                        .map(|index| (index, false))
                    })
                    .map_err(|message| DiagramError::Invariant {
                        operation: "transporting DOT expression indices",
                        message,
                    })
            };
            // Tensor payloads keep their indices encoded; transport decodes each
            // index once and carries the logical ports, including a zero's.
            let transport_tensor = |tensor: &mut SymbolicTensor<PartialStructure>| {
                if !is_unit(tensor) {
                    *tensor = NumeratorInterface::translate(tensor, transport)?;
                }
                Ok::<_, DiagramError>(())
            };
            for vertex in &mut builder.vertices {
                if !is_unit(&vertex.numerator) {
                    vertex.numerator =
                        NumeratorInterface::translate(&vertex.numerator, transport)?.into();
                }
            }
            for (_, edge) in &mut builder.edges {
                if !is_unit(&edge.numerator) {
                    edge.numerator =
                        NumeratorInterface::translate(&edge.numerator, transport)?.into();
                }
            }
            transport_tensor(&mut builder.numerator_prefactor)?;
            transport_tensor(&mut builder.projector)?;
            builder.overall_factor = transport(&builder.overall_factor)?;
        } else {
            let ported = Self::compact_half_edge_order(&parsed, &builder);
            let stated: Option<Vec<DiagramHalfEdge>> =
                Self::json_attribute(attributes, "graph", DotKeys::HALF_EDGE_ORDER)?;
            builder.half_edge_order = Some(match stated {
                Some(order) => {
                    // A stated order must list every half-edge of the graph once.
                    let sorted = |order: &[DiagramHalfEdge]| {
                        let mut sorted = order.to_vec();
                        sorted.sort();
                        sorted
                    };
                    if sorted(&order) != sorted(&ported) {
                        return Err(DiagramError::InvalidDotAttribute {
                            target: "graph".into(),
                            attribute: DotKeys::HALF_EDGE_ORDER,
                            value: format!(
                                "{}: not an order of the graph's half-edges",
                                attributes[DotKeys::HALF_EDGE_ORDER]
                            ),
                        });
                    }
                    order
                }
                None => ported,
            });
        }
        // The two legs of a sewn initial state merge into one edge, whose attributes
        // are those of the incoming leg, completed by the outgoing one's.
        edge_attributes.sort_by_key(|(edge, _)| {
            builder
                .generation_externals
                .get(edge)
                .is_some_and(|leg| leg.state == ExternalState::Outgoing)
        });
        let finalized = builder.finalize()?;
        let mut diagram = finalized.diagram;
        let finalized = finalized.source_map;
        let finalized = finalized.edges;
        if attributes.contains_key(DotKeys::PROJECTOR)
            && !attributes.contains_key(DotKeys::PROJECTOR_INTERFACE)
        {
            // Without a declared order, use the named algebra order after checked transport.
            diagram.projector = diagram.projector.canonicalize_named_interface();
        }
        let mut edges = vec![BTreeMap::new(); diagram.graph.n_edges()];
        for (edge, attributes) in edge_attributes {
            let merged: &mut BTreeMap<String, String> = &mut edges[finalized[edge.0].0];
            for (key, value) in attributes {
                merged.entry(key).or_insert(value);
            }
        }
        explicit.edges = explicit_edges
            .into_iter()
            .map(|edge| finalized[edge.0])
            .collect();
        explicit.stated_edge_interfaces = (explicit.edges.iter())
            .filter(|edge| edges[edge.0].contains_key(DotKeys::NUM_INTERFACE))
            .copied()
            .collect();
        let requested = loop_edges
            .values()
            .map(|edge| finalized[edge.0])
            .collect::<Vec<_>>();
        if !loop_edges.is_empty() {
            if loop_edges.keys().copied().ne(0..loop_edges.len()) {
                return Err(DiagramError::InvalidLoopMomentumBasis(
                    "lmb_id slots must be contiguous from zero".into(),
                ));
            }
            diagram = diagram.with_loop_momentum_edges(&requested)?;
        }
        let given = CompactCuts::read(attributes)?;
        diagram = if sewn {
            diagram.with_compact_cuts(attributes.get(DotKeys::FINAL_STATE), given)?
        } else if attributes.contains_key(DotKeys::FINAL_STATE) {
            return Err(DiagramError::InvalidDotAttribute {
                target: "graph".into(),
                attribute: DotKeys::FINAL_STATE,
                value: "final_state requires paired is_cut external legs".into(),
            });
        } else {
            diagram.with_given_cuts(given)?
        };
        // Edge shorthand refers to the finalized frame, like transported expressions.
        // Without a declared order, an edge numerator then takes the named algebra order,
        // as the projector does, which its shorthand spelling does not change.
        let local = diagram
            .edges()
            .filter(|(edge, ..)| explicit.edges.contains(edge))
            .map(|(edge, _, data)| {
                let mut resolved = diagram.resolve_local_edge_numerator(&data.numerator, edge)?;
                if !explicit.stated_edge_interfaces.contains(&edge) {
                    resolved = resolved.canonicalize_named_interface();
                }
                Ok((!resolved.same_value(&data.numerator)).then_some((edge, resolved.into())))
            })
            .filter_map(Result::transpose)
            .collect::<Result<Vec<_>, DiagramError>>()?;
        if !local.is_empty() {
            diagram = diagram.with_numerator_fragments([], local)?;
        }
        match Self::json_attribute::<LoopMomentumBasis>(
            attributes,
            "graph",
            DotKeys::LOOP_MOMENTUM_BASIS,
        )? {
            Some(basis) => {
                if !requested.is_empty() && basis.loop_edges != requested {
                    return Err(DiagramError::InvalidDotAttribute {
                        target: "graph".into(),
                        attribute: DotKeys::LOOP_MOMENTUM_BASIS,
                        value: "its loop edges disagree with lmb_id".into(),
                    });
                }
                basis.validate(&diagram)?;
                diagram = diagram.with_routing(basis);
            }
            // Without explicit slots, route with generation's canonical basis for the
            // cuts kept here, which keeps beam momenta off cut edges where possible.
            None if loop_edges.is_empty() => {
                diagram = diagram.with_canonical_loop_momentum_basis()?;
            }
            None => {}
        }
        diagram.validate()?;
        // Each DOT edge maps to the finalized edge of its builder edge; both legs
        // of a cut internal edge map to the one sewn edge. Vertices keep their ids.
        let source_map = DiagramSourceMap {
            edges: (0..parsed.n_edges())
                .map(|edge| finalized[builder_edges[&edge].0])
                .collect(),
            vertices: parsed
                .iter_nodes()
                .map(|(node, ..)| Some(nodes[&node]))
                .collect(),
        };
        Ok(DotDiagram {
            diagram,
            dialect: DotDialect::Compact,
            attributes: DotAttributes {
                graph: attributes.clone(),
                vertices: vertex_attributes,
                edges,
            },
            explicit,
            numerator,
            source_map,
        })
    }

    /// Reorder `order` so that the incoming half-edges of sewn initial-state edges appear
    /// in ascending `connection` order among the positions they occupy. Shared by compact
    /// reading and compact writing.
    pub(crate) fn compact_reorder_half_edges(
        order: &[DiagramHalfEdge],
        incoming_connection: impl Fn(&DiagramHalfEdge) -> Option<usize>,
    ) -> Vec<DiagramHalfEdge> {
        let mut initial = order
            .iter()
            .filter_map(|half| incoming_connection(half).map(|connection| (connection, *half)))
            .collect::<Vec<_>>();
        initial.sort();
        let mut initial = initial.into_iter().map(|(_, half)| half);
        order
            .iter()
            .map(|half| match incoming_connection(half) {
                Some(_) => initial.next().expect("one position per initial state"),
                None => *half,
            })
            .collect()
    }

    /// The half-edge order of a compact graph read without sewing: the DOT order, except
    /// that the incoming half-edges of its initial-state edges follow their connections.
    /// Applications order the initial-state momenta by these half-edges, so the tags, not
    /// the DOT order, decide which initial state is which.
    fn compact_half_edge_order(
        parsed: &DotGraph,
        builder: &FeynmanDiagramBuilder,
    ) -> Vec<DiagramHalfEdge> {
        let order = Self::dot_half_edges(parsed).collect::<Vec<_>>();
        Self::compact_reorder_half_edges(&order, |half| {
            let (endpoints, edge) = &builder.edges[half.edge.0];
            let sewn = endpoints.source.is_some() && endpoints.target.is_some();
            (edge.external.as_ref())
                .filter(|_| sewn && half.endpoint == DiagramEndpoint::Target)
                .map(|leg| leg.connection)
        })
    }

    /// Refuse a stated slot that does not fit its vertex, which takes each of the slots
    /// `0..degree` once: first the legs of its interaction, each with that leg's particle,
    /// then its dummy edges.
    fn check_stated_slots(
        model: &Model,
        builder: &FeynmanDiagramBuilder,
        stated: &[(EdgeId, Option<VertexSlot>, Option<VertexSlot>)],
    ) -> Result<(), DiagramError> {
        let endpoints_at = |vertex| {
            builder.edges.iter().flat_map(move |(endpoints, edge)| {
                [
                    (endpoints.source, edge.source_slot),
                    (endpoints.target, edge.target_slot),
                ]
                .into_iter()
                .filter(move |(attached, _)| *attached == Some(vertex))
                .map(|(_, slot)| slot)
            })
        };
        for (edge, source_slot, target_slot) in stated {
            let (endpoints, data) = &builder.edges[edge.0];
            let antiparticle = model.particle_by_id(data.particle)?.antiparticle;
            for (attribute, slot, vertex, particle) in [
                (
                    DotKeys::SOURCE_SLOT,
                    source_slot,
                    endpoints.source,
                    antiparticle,
                ),
                (
                    DotKeys::TARGET_SLOT,
                    target_slot,
                    endpoints.target,
                    data.particle,
                ),
            ] {
                // The slot of a missing endpoint names no leg.
                let (Some(slot), Some(vertex)) = (slot, vertex) else {
                    continue;
                };
                let degree = endpoints_at(vertex).count();
                let unique = endpoints_at(vertex).filter(|other| other == slot).count() == 1;
                let leg = match builder.vertices[vertex.0].interaction {
                    Some(rule) => {
                        let legs = &model.vertex_rule_by_id(rule)?.particles;
                        match legs.get(slot.0) {
                            Some(expected) => !data.is_dummy && *expected == particle,
                            None => data.is_dummy,
                        }
                    }
                    None => true,
                };
                if slot.0 >= degree || !unique || !leg {
                    return Err(DiagramError::InvalidDotAttribute {
                        target: format!("edge {}", edge.0),
                        attribute,
                        value: format!(
                            "slot {} does not fit vertex {}",
                            slot.0, builder.vertices[vertex.0].name
                        ),
                    });
                }
            }
        }
        Ok(())
    }

    /// Refuse keys a compact graph cannot carry, and report whether its initial states
    /// are written as dangling `is_cut` legs, whose sewing renumbers the diagram.
    fn check_compact_keys(parsed: &DotGraph) -> Result<bool, DiagramError> {
        for (_, edge, data) in parsed.iter_edges() {
            let statements = &data.data.statements;
            // A model particle index is meaningful only under the model fingerprint of
            // the annotated dialect, or beside the particle it must name. Older
            // GammaLoop exports wrote one alone.
            if statements.contains_key(DotKeys::PARTICLE_ID)
                && !statements.contains_key(DotKeys::PARTICLE)
                && !statements.contains_key(DotKeys::PDG)
            {
                return Err(DiagramError::InvalidDotAttribute {
                    target: format!("edge {}", edge.0),
                    attribute: DotKeys::PARTICLE_ID,
                    value: "a model particle index needs the model_fingerprint of FeynKit's \
                            annotated DOT. To convert an older GammaLoop export to compact DOT, \
                            replace each `particle_id` by `particle` (the particle's name) or `pdg` \
                            and delete `vertex_rule_id`, `ufo_order`, `initial_state_connection` \
                            and `gammaloop_runtime`; keep `lmb_id`"
                        .into(),
                });
            }
        }
        for (node, _, data) in parsed.iter_nodes() {
            if let Some(key) = [
                DotKeys::EXTERNAL_STATE,
                DotKeys::EXTERNAL_INDEX,
                DotKeys::EXTERNAL_CONNECTION,
            ]
            .into_iter()
            .find(|key| data.statements.contains_key(*key))
            {
                return Err(DiagramError::InvalidDotAttribute {
                    target: format!("vertex {}", node.0),
                    attribute: key,
                    value: "external states are dangling or is_cut edges, not vertices".into(),
                });
            }
        }
        let split = parsed.iter_edges().any(|(pair, _, data)| {
            matches!(pair, HedgePair::Unpaired { .. })
                && data.data.statements.contains_key(DotKeys::IS_CUT)
        });
        if split {
            let refused = |target: String, attribute| DiagramError::InvalidDotAttribute {
                target,
                attribute,
                value: "it refers to the diagram's indices, which sewing dangling is_cut legs \
                        renumbers; put is_cut on one internal edge per initial state instead"
                    .into(),
            };
            if let Some(key) = GRAPH_FRAME_KEYS
                .into_iter()
                .find(|key| parsed.global_data.statements.contains_key(*key))
            {
                return Err(refused("graph".into(), key));
            }
            for (_, edge, data) in parsed.iter_edges() {
                if let Some(key) = EDGE_FRAME_KEYS
                    .into_iter()
                    .find(|key| data.data.statements.contains_key(*key))
                {
                    return Err(refused(format!("edge {}", edge.0), key));
                }
            }
        }
        Ok(split)
    }

    /// The parsed value of the compact `key`, or of its annotated spelling `alias`. A
    /// graph that gives both must give the same value.
    fn spelled(
        statements: &BTreeMap<String, String>,
        target: &str,
        [key, alias]: [&'static str; 2],
        parse: impl Fn(&'static str, String) -> Result<Atom, DiagramError>,
    ) -> Result<Option<Atom>, DiagramError> {
        let read = |key| statements.get(key).map(|value| parse(key, value.clone()));
        match (read(key).transpose()?, read(alias).transpose()?) {
            (Some(value), Some(other)) if value != other => {
                Err(DiagramError::InvalidDotAttribute {
                    target: target.to_owned(),
                    attribute: alias,
                    value: format!(
                        "{} differs from {key}={}",
                        statements[alias], statements[key]
                    ),
                })
            }
            (value, other) => Ok(value.or(other)),
        }
    }

    /// Refuse the tensor ports `interface` of an expression that `statements` does not
    /// give under any of the keys `expression`.
    fn refuse_lonely_interface(
        statements: &BTreeMap<String, String>,
        target: &str,
        interface: &'static str,
        expression: &[&str],
    ) -> Result<(), DiagramError> {
        if statements.contains_key(interface)
            && !expression.iter().any(|key| statements.contains_key(*key))
        {
            return Err(DiagramError::InvalidDotAttribute {
                target: target.to_owned(),
                attribute: interface,
                value: format!(
                    "declares the ports of a missing {}",
                    expression.join(" or ")
                ),
            });
        }
        Ok(())
    }

    /// The particle of a compact edge, named by `particle`, `pdg`, or both, and checked
    /// against a `particle_id` beside them.
    fn compact_particle(
        model: &Model,
        attributes: &BTreeMap<String, String>,
        target: &str,
    ) -> Result<ParticleId, DiagramError> {
        let index = |key: &'static str| {
            attributes
                .get(key)
                .map(|value| {
                    value
                        .parse()
                        .map_err(|_| DiagramError::InvalidDotAttribute {
                            target: target.to_owned(),
                            attribute: key,
                            value: value.clone(),
                        })
                })
                .transpose()
        };
        let by_name = attributes
            .get(DotKeys::PARTICLE)
            .map(|name| model.particle_id(name))
            .transpose()?;
        let by_pdg = index(DotKeys::PDG)?
            .map(|pdg| model.particle_id_by_pdg(pdg))
            .transpose()?;
        let by_index = index(DotKeys::PARTICLE_ID)?
            .map(|index: i64| {
                usize::try_from(index)
                    .ok()
                    .and_then(|index| model.particle_id_at(index).ok())
                    .ok_or_else(|| DiagramError::InvalidDotAttribute {
                        target: target.to_owned(),
                        attribute: DotKeys::PARTICLE_ID,
                        value: index.to_string(),
                    })
            })
            .transpose()?;
        let particle = by_name.or(by_pdg).ok_or_else(|| {
            if attributes.contains_key(DotKeys::MASS) {
                DiagramError::InvalidDotAttribute {
                    target: target.to_owned(),
                    attribute: DotKeys::MASS,
                    value: "mass-only edges are unsupported; specify a model particle with \
                            `particle` or `pdg`"
                        .into(),
                }
            } else {
                DiagramError::MissingDotAttribute {
                    target: target.to_owned(),
                    attribute: "particle or pdg",
                }
            }
        })?;
        for (attribute, other) in [(DotKeys::PDG, by_pdg), (DotKeys::PARTICLE_ID, by_index)] {
            if other.is_some_and(|other| other != particle) {
                return Err(DiagramError::InvalidDotAttribute {
                    target: target.to_owned(),
                    attribute,
                    value: format!("{attribute} and particle refer to different model particles"),
                });
            }
        }
        Ok(particle)
    }

    /// Refuse a `num` or `numerator` on an external leg unless it is one, and a
    /// `num_interface` unless it is empty: legs carry no numerator fragment.
    fn check_leg_numerator(
        model: &Model,
        attributes: &BTreeMap<String, String>,
        target: &str,
    ) -> Result<(), DiagramError> {
        for key in [DotKeys::NUM, DotKeys::NUMERATOR] {
            if let Some(value) = attributes.get(key)
                && !Self::parse_expression(Some(model), "edge numerator", value.clone())?.is_one()
            {
                return Err(DiagramError::InvalidDotAttribute {
                    target: target.to_owned(),
                    attribute: key,
                    value: format!("{value}: external legs carry no numerator fragment"),
                });
            }
        }
        // Without a fragment, a leg declares no tensor ports.
        if let Some(value) = attributes.get(DotKeys::NUM_INTERFACE)
            && !serde_json::from_str::<Vec<String>>(value).is_ok_and(|ports| ports.is_empty())
        {
            return Err(DiagramError::InvalidDotAttribute {
                target: target.to_owned(),
                attribute: DotKeys::NUM_INTERFACE,
                value: format!("{value}: external legs carry no numerator fragment"),
            });
        }
        Ok(())
    }

    /// The interaction a compact vertex requests by `int_id`, `interaction` or
    /// `interaction_id`; all that it gives must name the same one.
    fn requested_interaction(
        model: &Model,
        statements: &BTreeMap<String, String>,
        target: &str,
    ) -> Result<Option<VertexRuleId>, DiagramError> {
        let unknown = |key, value: &String, error: String| DiagramError::InvalidDotAttribute {
            target: target.to_owned(),
            attribute: key,
            value: format!("{value}: {error}"),
        };
        let by_index = statements
            .get(DotKeys::INTERACTION_ID)
            .map(|index| {
                index
                    .parse::<usize>()
                    .map_err(|error| error.to_string())
                    .and_then(|position| {
                        model
                            .vertex_rule_id_at(position)
                            .map_err(|error| error.to_string())
                    })
                    .map_err(|error| unknown(DotKeys::INTERACTION_ID, index, error))
            })
            .transpose()?;
        let by_name = statements
            .get(DotKeys::INTERACTION)
            .map(|name| {
                model
                    .vertex_rule_id(name)
                    .map_err(|error| unknown(DotKeys::INTERACTION, name, error.to_string()))
            })
            .transpose()?;
        let mut requested = None;
        for (key, rule) in [
            (
                DotKeys::INT_ID,
                (statements.get(DotKeys::INT_ID))
                    .map(|name| model.vertex_rule_id(name))
                    .transpose()?,
            ),
            (DotKeys::INTERACTION, by_name),
            (DotKeys::INTERACTION_ID, by_index),
        ] {
            match (requested, rule) {
                (Some((first, previous)), Some(rule)) if previous != rule => {
                    return Err(DiagramError::InvalidDotAttribute {
                        target: target.to_owned(),
                        attribute: key,
                        value: format!("names another interaction than {first}"),
                    });
                }
                (None, Some(rule)) => requested = Some((key, rule)),
                _ => {}
            }
        }
        Ok(requested.map(|(_, rule)| rule))
    }

    /// The model interactions, by index, whose particles are `signature`, sorted, and
    /// that `requested` allows. A counterterm is never meant unless it is requested.
    pub(crate) fn compact_interaction_matches(
        model: &Model,
        signature: &[ParticleId],
        requested: Option<VertexRuleId>,
    ) -> Vec<usize> {
        model
            .vertex_rules_matching_signature(signature)
            .iter()
            .filter(|&&rule| match requested {
                Some(requested) => requested == rule,
                None => model.vertex_rules()[rule.index()].role == VertexRole::Tree,
            })
            .map(|rule| rule.index())
            .collect()
    }

    /// Resolve one vertex's compact interaction and default endpoint slot order from its
    /// incident `(edge_index, is_source, particle_at_vertex, is_dummy)` list in edge-ID
    /// order (source before target). Shared by compact reading and compact writing.
    pub(crate) fn match_compact_vertex(
        model: &Model,
        target: &str,
        incident_edges: impl IntoIterator<Item = (usize, bool, ParticleId, bool)>,
        requested: Option<VertexRuleId>,
        explicit_numerator: bool,
    ) -> Result<CompactVertexMatch, DiagramError> {
        let mut incident = Vec::new();
        let mut dummies = Vec::new();
        for (edge, source, particle, is_dummy) in incident_edges {
            if is_dummy {
                dummies.push((edge, source));
            } else {
                incident.push((edge, source, particle));
            }
        }
        let mut signature = incident
            .iter()
            .map(|(_, _, particle)| *particle)
            .collect::<Vec<_>>();
        signature.sort();
        let matches = Self::compact_interaction_matches(model, &signature, requested);
        let mut slots = Vec::with_capacity(incident.len() + dummies.len());
        let interaction = match matches.as_slice() {
            [rule] => {
                let interaction = if requested.is_some() || !explicit_numerator {
                    Some(model.vertex_rule_id_at(*rule)?)
                } else {
                    None
                };
                for particle in &model.vertex_rules()[*rule].particles {
                    let index = incident
                        .iter()
                        .position(|(_, _, candidate)| candidate == particle)
                        .expect("matched particle signature");
                    let (edge, source, _) = incident.remove(index);
                    slots.push((edge, source));
                }
                interaction
            }
            _ if requested.is_none() && explicit_numerator => {
                slots.extend(incident.into_iter().map(|(edge, source, _)| (edge, source)));
                None
            }
            _ => {
                // The rules without a request that are no match are counterterms.
                let counterterms = if matches.is_empty() && requested.is_none() {
                    model.vertex_rules_matching_signature(&signature)
                } else {
                    &[]
                };
                let found = if counterterms.is_empty() {
                    format!("match {} model interactions", matches.len())
                } else {
                    let names: Vec<_> = (counterterms.iter())
                        .map(|rule| format!("'{}'", model.vertex_rules()[rule.index()].name))
                        .collect();
                    let names = names.join(", ");
                    format!("match no tree interaction (matching counterterms: {names})")
                };
                return Err(DiagramError::InvalidDotAttribute {
                    target: target.to_owned(),
                    attribute: DotKeys::INT_ID,
                    value: format!(
                        "incident particles {found}; specify a matching int_id{}",
                        if matches.is_empty() {
                            " or the vertex numerator"
                        } else {
                            ""
                        }
                    ),
                });
            }
        };
        slots.extend(dummies);
        Ok((interaction, slots))
    }

    /// Match every vertex to a model interaction and assign its endpoint slots in the
    /// interaction's leg order. Dummy edges take the slots after the legs. A vertex
    /// with an explicit numerator may match no interaction or several; its slots then
    /// follow the incident half-edges. An explicit numerator replaces the interaction's
    /// Feynman rule, so a matched interaction is recorded for such a vertex only when
    /// `int_id` names it; otherwise it orders the slots alone, and nothing downstream
    /// reads a rule that the numerator does not come from.
    fn assign_compact_interactions(
        model: &Model,
        parsed: &DotGraph,
        nodes: &BTreeMap<NodeIndex, VertexId>,
        builder: &mut FeynmanDiagramBuilder,
        explicit: &ExplicitFactors,
    ) -> Result<(), DiagramError> {
        let mut incident_by_vertex = vec![Vec::new(); builder.vertices.len()];
        for (edge, (endpoints, data)) in builder.edges.iter().enumerate() {
            if let Some(vertex) = endpoints.source {
                let antiparticle = model.particle_by_id(data.particle)?.antiparticle;
                incident_by_vertex[vertex.0].push((edge, true, antiparticle, data.is_dummy));
            }
            if let Some(vertex) = endpoints.target {
                incident_by_vertex[vertex.0].push((edge, false, data.particle, data.is_dummy));
            }
        }
        for (node, _, data) in parsed.iter_nodes() {
            let vertex = nodes[&node];
            let target = format!("vertex {}", builder.vertices[vertex.0].name);
            let requested = Self::requested_interaction(model, &data.statements, &target)?;
            let (interaction, slots) = Self::match_compact_vertex(
                model,
                &target,
                incident_by_vertex[vertex.0].iter().copied(),
                requested,
                explicit.vertices.contains(&vertex),
            )?;
            if let Some(rule) = interaction {
                builder.vertices[vertex.0].interaction = Some(rule);
            }
            for (slot, (edge, source)) in slots.into_iter().enumerate() {
                let data = &mut builder.edges[edge].1;
                if source {
                    data.source_slot = VertexSlot(slot);
                } else {
                    data.target_slot = VertexSlot(slot);
                }
            }
        }
        Ok(())
    }

    /// `numerator` of `edge` with its shorthand resolved as the compact reader resolves an
    /// explicit edge numerator: through [`NumeratorInterface::translate`], which also
    /// decodes reversibly encoded symbols, such as an encoded `eid(0)` in scalar metadata.
    pub(crate) fn resolve_local_edge_numerator(
        &self,
        numerator: &SymbolicTensor<PartialStructure>,
        edge: EdgeId,
    ) -> Result<SymbolicTensor<PartialStructure>, DiagramError> {
        NumeratorInterface::translate(numerator, |atom| {
            Ok::<_, DiagramError>(self.resolve_local_edge_indices(atom, edge))
        })
    }

    /// Resolve an edge numerator's shorthand: `eid`, `source` and `sink` are the index
    /// of `edge` and of its endpoint half-edges in this diagram, and `eid(i)`,
    /// `source(i)` and `sink(i)` the corresponding tensor-index identities.
    fn resolve_local_edge_indices(&self, numerator: &Atom, edge: EdgeId) -> Atom {
        let endpoint = |endpoint| {
            self.half_edge_id(DiagramHalfEdge { edge, endpoint })
                .map(|hedge| hedge.0)
        };
        let shorthand = [
            (*LOCAL_EDGE, Some(edge.0), symbols::edge_index()),
            (*LOCAL_EDGE_GRAPH, Some(edge.0), symbols::edge_index()),
            (
                *LOCAL_SOURCE,
                endpoint(DiagramEndpoint::Source),
                symbols::hedge_index(),
            ),
            (
                *LOCAL_SOURCE_GRAPH,
                endpoint(DiagramEndpoint::Source),
                symbols::hedge_index(),
            ),
            (
                *LOCAL_SINK,
                endpoint(DiagramEndpoint::Target),
                symbols::hedge_index(),
            ),
            (
                *LOCAL_SINK_GRAPH,
                endpoint(DiagramEndpoint::Target),
                symbols::hedge_index(),
            ),
        ];
        numerator.replace_map(|term, _, out| {
            let (symbol, local) = match term {
                AtomView::Var(var) => (var.get_symbol(), None),
                AtomView::Fun(function) if function.get_nargs() == 1 => (
                    function.get_symbol(),
                    Some(function.iter().next().expect("one argument")),
                ),
                _ => return,
            };
            let Some((_, Some(index), head)) = shorthand.iter().find(|(name, ..)| *name == symbol)
            else {
                return;
            };
            **out = match local {
                None => Atom::num(*index as i64),
                Some(local) if local.is_zero() => {
                    FunctionBuilder::new(*head).add_arg(*index).finish()
                }
                Some(local) => FunctionBuilder::new(*head)
                    .add_arg(*index)
                    .add_arg(local)
                    .finish(),
            };
        })
    }

    /// Enumerate all separating cuts and >=2-edge threshold partitions of a sewn diagram
    /// using the compact reader's exact enumeration rule. Shared by compact reading and
    /// compact writing.
    pub(crate) fn enumerate_compact_cuts(&self) -> Result<CompactCutEnumeration, DiagramError> {
        let mut left_nodes = BTreeSet::new();
        let mut right_nodes = BTreeSet::new();
        for (_, endpoints, edge) in self.edges() {
            if edge.external.is_some() {
                match (endpoints.source, endpoints.target) {
                    (Some(source), Some(target)) => {
                        left_nodes.insert(NodeIndex(target.0));
                        right_nodes.insert(NodeIndex(source.0));
                    }
                    _ => {
                        return Err(DiagramError::InvalidDotAttribute {
                            target: "external legs".into(),
                            attribute: DotKeys::IS_CUT,
                            value: "all cross-section external legs must have a matching cut tag"
                                .into(),
                        });
                    }
                }
            }
        }
        if !left_nodes.is_disjoint(&right_nodes) {
            return Err(DiagramError::InvalidCut {
                cut: 0,
                message: "incoming and outgoing attachments must lie on separate vertices".into(),
            });
        }
        let vertex_half_edges = self.vertex_half_edges();
        let mut cuts = Vec::new();
        let mut thresholds = Vec::new();
        for (left, _, right) in self.graph.all_cuts_from_ids(
            &left_nodes.into_iter().collect::<Vec<_>>(),
            &right_nodes.into_iter().collect::<Vec<_>>(),
        ) {
            let side = |selected: &SuBitGraph| {
                self.half_edges()
                    .filter(|half| {
                        selected.includes(&self.half_edge_id(*half).expect("existing half-edge"))
                    })
                    .collect::<Vec<_>>()
            };
            let (left, right) = (side(&left), side(&right));
            let cut = self.cut_from_partitions(cuts.len(), &left, &right, &vertex_half_edges)?;
            if cut.cut.len() >= 2 {
                thresholds.push((left, right));
            }
            cuts.push(cut);
        }
        Ok((cuts, thresholds))
    }

    /// Install the cuts of a sewn compact diagram. Without stated `cuts`, they are the
    /// separating cuts whose particles are one of the `final_state` alternatives, if
    /// given, or else all of them. Without stated `topology_threshold_candidates`, every
    /// separating cut through at least two edges is one. Stated `spectator_cuts` make
    /// the diagram selection-only, with nothing to enumerate.
    fn with_compact_cuts(
        self,
        final_state: Option<&String>,
        given: CompactCuts,
    ) -> Result<Self, DiagramError> {
        if given.spectators.is_some() {
            return self.with_given_cuts(given);
        }
        let final_states = final_state
            .map(|final_state| {
                final_state
                    .split('|')
                    .map(|alternative| {
                        let mut particles = alternative
                            .split(',')
                            .map(str::trim)
                            .map(|name| self.model.particle_id(name))
                            .collect::<Result<Vec<_>, _>>()?;
                        particles.sort();
                        Ok::<_, ModelError>(particles)
                    })
                    .collect::<Result<BTreeSet<_>, _>>()
            })
            .transpose()?;
        let (all_cuts, thresholds) = self.enumerate_compact_cuts()?;
        let mut cuts = Vec::new();
        for cut in all_cuts {
            let selected = match &final_states {
                Some(final_states) => {
                    let mut content = self.cut_particles(&cut)?;
                    content.sort();
                    final_states.contains(&content)
                }
                None => true,
            };
            if selected {
                cuts.push(cut);
            }
        }
        let diagram = match given.cuts {
            Some(stated) => {
                let diagram = self.clone().with_cuts(stated)?;
                if final_states.is_some() && self.with_cuts(cuts)?.cuts() != diagram.cuts() {
                    return Err(DiagramError::InvalidDotAttribute {
                        target: "graph".into(),
                        attribute: DotKeys::CUTS,
                        value: "the stated cuts are not those of final_state".into(),
                    });
                }
                diagram
            }
            None if cuts.is_empty() => {
                return Err(DiagramError::InvalidDotAttribute {
                    target: "graph".into(),
                    attribute: DotKeys::FINAL_STATE,
                    value: format!(
                        "no separating cut has final state {}",
                        final_state.map_or("of any particles", String::as_str)
                    ),
                });
            }
            None => self.with_cuts(cuts)?,
        };
        match given.thresholds {
            Some(stated) => diagram.with_topology_threshold_candidates(stated),
            None => diagram.with_topology_threshold_partitions(thresholds),
        }
    }

    /// Install the cut data a compact graph states: spectator cuts first, since a sewn
    /// diagram needs them or physical cuts to be valid.
    fn with_given_cuts(self, given: CompactCuts) -> Result<Self, DiagramError> {
        let mut diagram = self;
        if let Some(spectators) = given.spectators {
            diagram = diagram.with_spectator_cuts(spectators)?;
        }
        if let Some(cuts) = given.cuts {
            diagram = diagram.with_cuts(cuts)?;
        }
        if let Some(thresholds) = given.thresholds {
            diagram = diagram.with_topology_threshold_candidates(thresholds)?;
        }
        Ok(diagram)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use idenso::color::CS;
    use idenso::representations::ColorAdjoint;
    use linnet::half_edge::involution::EdgeIndex;
    use spenso::structure::abstract_index::{AIND_SYMBOLS, AbstractIndex};
    use spenso::structure::dimension::Dimension;
    use spenso::structure::partial::{PartialIndex, PartialStructureExt};
    use spenso::structure::representation::{LibraryRep, Minkowski, RepName};
    use spenso::structure::slot::IsAbstractSlot;
    use spenso::tensor_symbol;
    use symbolica::atom::Symbol;
    use symbolica::{function, parse, symbol};

    #[test]
    fn compact_dot_resolves_short_names_in_numerators() {
        let model = Arc::new(
            Model::from_json(include_str!(
                "../../feynkit-model/tests/fixtures/scalars_2p_3p.json"
            ))
            .unwrap(),
        );
        let dot = r#"digraph scalar_propagator {
            graph [num="SCALAR_COUPLING*(lam+example::lam)"];
            ext [style=invis];
            a [num="Q(0,cind(0))"];
            ext -> a [particle="scalar_1"];
            a -> ext [particle="scalar_1"];
        }"#;
        let diagram = FeynmanDiagram::from_dot(Arc::clone(&model), dot).unwrap();
        assert_eq!(
            diagram.numerator().unwrap().expression(),
            &function!(
                feynkit_kinematics::symbols::momentum(),
                0,
                function!(AIND_SYMBOLS.cind, 0)
            )
        );
        assert_eq!(
            diagram.numerator_prefactor().expression(),
            &parse!("UFO::SCALAR_COUPLING*(UFO::lam+example::lam)")
        );
        let restored =
            FeynmanDiagram::from_dot(Arc::clone(&model), &diagram.to_dot().unwrap()).unwrap();
        assert_eq!(restored.to_json().unwrap(), diagram.to_json().unwrap());

        let mut snapshot = diagram.serde_view().unwrap();
        snapshot.projector = "0".into();
        snapshot.projector_interface = Some(vec!["mink(lam)".into()]);
        let restored =
            FeynmanDiagram::from_json(model, &serde_json::to_string(&snapshot).unwrap()).unwrap();
        let expected = NumeratorInterface::admit(
            Atom::Zero,
            Some(NumeratorInterface(vec![parse!("spenso::mink(UFO::lam)")])),
        )
        .unwrap();
        assert!(restored.projector().same_value(&expected));
    }

    #[test]
    fn compact_short_names_keep_composite_private_contractions_apart() {
        let model = Arc::new(
            Model::from_json(include_str!(
                "../../feynkit-model/tests/fixtures/scalars_2p_3p.json"
            ))
            .unwrap(),
        );
        // Short names resolve model scalars, `dim`, `Nc` and tensor heads. Each
        // independently written piece closes the label 7 in composite
        // dimensions, so every piece overlaps another one.
        let closed = |slot: &str| format!("P(0, {slot}) * P(1, {slot})");
        let lorentz_source = closed("mink(dim - 2*eps, 7)");
        let adjoint_source = closed("coad(Nc^2 - 1, 7)");
        let prefactor_source = format!("SCALAR_COUPLING * {lorentz_source} * {adjoint_source}");
        let projector_source =
            format!("{lorentz_source} * {adjoint_source} * P(2, coad(Nc^2 - 1, 8))");
        let port_source = r#"[\"coad(Nc^2 - 1, 8)\"]"#;
        let input = format!(
            r#"digraph composite_private {{
            graph [num="{prefactor_source}" projector="{projector_source}" projector_interface="{port_source}"];
            ext [style=invis];
            a [num="{lorentz_source}"];
            b [num="{adjoint_source}"];
            ext -> a [id=0 particle=scalar_1];
            a -> b [id=1 particle=scalar_1 num="lam * {lorentz_source} * {adjoint_source}"];
            b -> ext [id=2 particle=scalar_1];
        }}"#
        );
        let DotDiagram {
            diagram,
            source_map,
            ..
        } = FeynmanDiagram::from_compact_dot(
            Arc::clone(&model),
            DotGraph::from_string(&input).unwrap(),
        )
        .unwrap();

        let eps = Atom::var(symbol!("feynkit_graph::eps"));
        let lorentz = Minkowski {}.new_rep(
            Dimension::try_from((Atom::var(symbols::dimension()) - Atom::num(2) * &eps).as_view())
                .unwrap(),
        );
        let adjoint = ColorAdjoint {}.new_rep(
            Dimension::try_from((Atom::var(CS.nc).pow(Atom::num(2)) - Atom::num(1)).as_view())
                .unwrap(),
        );
        assert!(matches!(lorentz.dim, Dimension::Expr(_)));
        assert!(matches!(adjoint.dim, Dimension::Expr(_)));
        let private = |owner: Option<Symbol>| {
            owner.map_or_else(
                || Atom::num(7),
                |scope| function!(AbstractIndex::scope_symbol(), Atom::var(scope), 7),
            )
        };
        let pair = |slot: Atom| {
            function!(feynkit_kinematics::symbols::external_momentum(), 0, &slot)
                * function!(feynkit_kinematics::symbols::external_momentum(), 1, &slot)
        };
        let lorentz_pair = |owner| pair(lorentz.to_symbolic([private(owner)]));
        let adjoint_pair = |owner| pair(adjoint.to_symbolic([private(owner)]));
        let lam = Atom::var(symbol!("UFO::lam"));
        let coupling = Atom::var(symbol!("UFO::SCALAR_COUPLING"));
        let port = function!(
            feynkit_kinematics::symbols::external_momentum(),
            2,
            adjoint.to_symbolic([Atom::num(8)])
        );

        // Every piece is retained as written, and composite dimensions remain
        // native slot dimensions. Compare source notation, which restores
        // index aliases, and admitted ports.
        let source_of =
            |tensor: &SymbolicTensor<PartialStructure>| NumeratorInterface::export(tensor).0;
        let vertex = |name: &str| {
            let (id, vertex) = diagram
                .vertices()
                .find(|(_, vertex)| vertex.name == name)
                .unwrap();
            (NodeIndex(id.0), vertex)
        };
        let (a, vertex_a) = vertex("a");
        let (b, vertex_b) = vertex("b");
        let edge = EdgeIndex(source_map.edges()[1].0);
        let edge_ab = &diagram.underlying()[edge].numerator;
        assert_eq!(source_of(&vertex_a.numerator), lorentz_pair(None));
        assert_eq!(source_of(&vertex_b.numerator), adjoint_pair(None));
        assert_eq!(
            source_of(edge_ab),
            &lam * lorentz_pair(None) * adjoint_pair(None)
        );
        assert_eq!(
            source_of(diagram.numerator_prefactor()),
            &coupling * lorentz_pair(None) * adjoint_pair(None)
        );
        assert_eq!(
            source_of(diagram.projector()),
            lorentz_pair(None) * adjoint_pair(None) * &port
        );
        let ports = NumeratorInterface::admit(port.clone(), None)
            .unwrap()
            .structure()
            .logical_slots();
        assert_eq!(diagram.projector().structure().logical_slots(), ports);
        // Raw typed composition renames the repeated short names apart, while
        // the diagram's producers scope the contractions they close below.
        assert!(vertex_a.numerator.try_mul(edge_ab).unwrap().is_scalar());
        assert_eq!(
            diagram
                .numerator_prefactor()
                .try_mul(diagram.projector())
                .unwrap()
                .structure()
                .logical_slots(),
            ports
        );

        // Each producer owns the contractions it closes.
        let [scope_a, scope_b, scope_edge] = [
            symbols::vertex_numerator_scope(a),
            symbols::vertex_numerator_scope(b),
            symbols::edge_numerator_scope(edge),
        ];
        let aggregate = lorentz_pair(Some(scope_a))
            * adjoint_pair(Some(scope_b))
            * &lam
            * lorentz_pair(Some(scope_edge))
            * adjoint_pair(Some(scope_edge));
        let diagram_numerator = diagram.numerator().unwrap();
        assert!(diagram_numerator.is_scalar());
        assert_eq!(source_of(diagram_numerator), aggregate);
        let [prefactor, projector] = [
            (
                diagram.numerator_prefactor(),
                symbols::numerator_prefactor_scope(),
            ),
            (diagram.projector(), symbols::projector_scope()),
        ]
        .map(|(tensor, scope)| tensor.claim_private_indices(scope).unwrap());
        let complete = diagram_numerator
            .try_mul(&prefactor)
            .unwrap()
            .try_mul(&projector)
            .unwrap();
        assert_eq!(complete.structure().logical_slots(), ports);
        assert_eq!(
            source_of(&complete),
            &aggregate
                * &coupling
                * lorentz_pair(Some(symbols::numerator_prefactor_scope()))
                * adjoint_pair(Some(symbols::numerator_prefactor_scope()))
                * lorentz_pair(Some(symbols::projector_scope()))
                * adjoint_pair(Some(symbols::projector_scope()))
                * &port
        );

        // DOT and JSON exports, and short-name JSON input, restore the diagram.
        let json = diagram.to_json().unwrap();
        let mut snapshot = diagram.serde_view().unwrap();
        snapshot.numerator_prefactor = prefactor_source;
        snapshot.projector = projector_source;
        snapshot.projector_interface = Some(vec!["coad(Nc^2 - 1, 8)".into()]);
        for restored in [
            FeynmanDiagram::from_dot(Arc::clone(&model), &diagram.to_dot().unwrap()),
            FeynmanDiagram::from_json(Arc::clone(&model), &json),
            FeynmanDiagram::from_json(model, &serde_json::to_string(&snapshot).unwrap()),
        ] {
            let restored = restored.unwrap();
            assert_eq!(restored.to_json().unwrap(), json);
            assert_eq!(source_of(restored.numerator().unwrap()), aggregate);
            assert_eq!(restored.projector().structure().logical_slots(), ports);
        }
    }

    #[test]
    fn explicit_numerators_record_their_interaction_only_when_int_id_names_it() {
        let model = Arc::new(
            Model::from_json(include_str!(
                "../../feynkit-model/tests/fixtures/scalars_2p_3p.json"
            ))
            .unwrap(),
        );
        let import = |vertices: &str| {
            let input = format!(
                r#"digraph explicit_vertices {{
                    in0 [style=invis]; out0 [style=invis];
                    {vertices}
                    in0 -> a [id=0 particle=scalar_1];
                    a -> b [id=1 particle=scalar_1];
                    a -> b [id=2 particle=scalar_1];
                    b -> out0 [id=3 particle=scalar_1];
                }}"#
            );
            let DotDiagram { diagram, .. } = FeynmanDiagram::from_compact_dot(
                Arc::clone(&model),
                DotGraph::from_string(&input).unwrap(),
            )
            .unwrap();
            diagram
                .vertices()
                .map(|(_, vertex)| (vertex.name.clone(), vertex.interaction))
                .collect::<BTreeMap<_, _>>()
        };
        let rule = model.vertex_rule_id("V_3_SCALAR_111").unwrap();
        // Without a numerator, a vertex takes the interaction its particles match.
        assert_eq!(
            import(""),
            BTreeMap::from([("a".to_owned(), Some(rule)), ("b".to_owned(), Some(rule))])
        );
        // An explicit numerator replaces the interaction's Feynman rule: the matched
        // interaction is recorded only when `int_id` names it.
        assert_eq!(
            import(r#"a [num="2"]; b [num="3", int_id="V_3_SCALAR_111"];"#),
            BTreeMap::from([("a".to_owned(), None), ("b".to_owned(), Some(rule))])
        );
    }

    #[test]
    fn compact_projector_layout_distinguishes_inference_from_declaration() {
        let model = Arc::new(
            Model::from_json(include_str!(
                "../../feynkit-model/tests/fixtures/scalars_2p_3p.json"
            ))
            .unwrap(),
        );
        let input = r#"digraph projector_bubble {
            final_state="scalar_1,scalar_1"
            ext [style=invis]
            ext -> a:5 [id=0 particle=scalar_1 is_cut=7]
            a:1 -> b:2 [id=1 particle=scalar_1 lmb_id=0]
            b:0 -> ext [id=2 particle=scalar_1 is_cut=7]
            a:3 -> b:4 [id=3 particle=scalar_1]
        }"#;
        let rep = Minkowski {}.new_rep(4).cast::<LibraryRep>();
        let index = |owner| AbstractIndex::Named(symbols::hedge_index().into(), owner, 1);
        let slot = |owner| rep.slot(PartialIndex::Explicit(index(owner)));
        let slot_atom = |owner| rep.slot::<AbstractIndex, _>(index(owner)).to_atom();
        let head = tensor_symbol!("compact_projector_order");
        let source_owners = [0, 5];
        let payload = function!(head, slot_atom(0), slot_atom(5));
        for declaration in [None, Some([0, 1]), Some([1, 0])] {
            let mut parsed = DotGraph::from_string(input).unwrap();
            parsed
                .global_data
                .statements
                .insert("projector".into(), payload.to_canonical_string());
            if let Some(order) = declaration {
                let interface = NumeratorInterface(
                    order
                        .into_iter()
                        .map(|position| slot_atom(source_owners[position]))
                        .collect(),
                );
                parsed
                    .global_data
                    .statements
                    .insert("projector_interface".into(), interface.to_json());
            }
            let DotDiagram {
                diagram,
                source_map,
                ..
            } = FeynmanDiagram::from_compact_dot(Arc::clone(&model), parsed.clone()).unwrap();
            // Source h0 belongs to the outgoing leg, h5 to the incoming leg.
            // Resolve their finalized endpoints independently of tensor transport.
            let target_owners = [
                DiagramHalfEdge {
                    edge: source_map.edges()[2],
                    endpoint: DiagramEndpoint::Source,
                },
                DiagramHalfEdge {
                    edge: source_map.edges()[0],
                    endpoint: DiagramEndpoint::Target,
                },
            ]
            .map(|half| diagram.half_edge_id(half).unwrap().0);
            assert_eq!(target_owners, [5, 0]);
            let target_ports = target_owners.map(slot);
            let expected_payload = function!(
                head,
                slot_atom(target_owners[0]),
                slot_atom(target_owners[1])
            );
            let expected_order = declaration.unwrap_or([1, 0]);
            let expected_ports = expected_order.map(|position| target_ports[position]);
            assert_eq!(diagram.projector().expression(), &expected_payload);
            assert_eq!(
                diagram.projector().structure().logical_slots(),
                expected_ports
            );
            if declaration.is_none() {
                assert_eq!(diagram.projector().presentation_atom(), expected_payload);
            }
            let (exported, interface) = NumeratorInterface::export(diagram.projector());
            let interface =
                interface.expect("export carries the authoritative logical port declaration");
            let inferred = NumeratorInterface::admit(exported.clone(), None).unwrap();
            assert_eq!(
                inferred.structure().logical_slots() != expected_ports,
                declaration == Some([0, 1]),
                "the declaration reversing the inferred axes disagrees with bare inference"
            );
            let restored = NumeratorInterface::admit(exported, Some(interface)).unwrap();
            assert!(restored.same_value(diagram.projector()));

            if declaration.is_some() {
                // A declared ranked zero has no payload from which to recover order.
                parsed
                    .global_data
                    .statements
                    .insert("projector".into(), "0".into());
                let zero = FeynmanDiagram::from_compact_dot(Arc::clone(&model), parsed)
                    .unwrap()
                    .diagram;
                assert!(zero.projector().is_zero());
                assert_eq!(zero.projector().structure().logical_slots(), expected_ports);
            }
        }

        // An undeclared positional interface must bypass named-axis sorting.
        let mut parsed = DotGraph::from_string(input).unwrap();
        let payload = function!(head, rep.to_symbolic([]), slot_atom(0));
        let source = NumeratorInterface::admit(payload.clone(), None).unwrap();
        parsed
            .global_data
            .statements
            .insert("projector".into(), payload.to_canonical_string());
        let DotDiagram {
            diagram,
            source_map,
            ..
        } = FeynmanDiagram::from_compact_dot(model, parsed).unwrap();
        let target_owner = diagram
            .half_edge_id(DiagramHalfEdge {
                edge: source_map.edges()[2],
                endpoint: DiagramEndpoint::Source,
            })
            .unwrap()
            .0;
        let mut expected_ports = source.structure().logical_slots();
        expected_ports[1] = slot(target_owner);
        let expected_payload = source
            .expression()
            .replace(slot_atom(0).to_pattern())
            .with(slot_atom(target_owner));
        assert_eq!(
            diagram.projector().structure().logical_slots(),
            expected_ports
        );
        assert_eq!(diagram.projector().structure().open_positions(), [0]);
        assert_eq!(diagram.projector().expression(), &expected_payload);
    }

    #[test]
    fn compact_final_state_alternatives_preserve_the_union_of_physical_cuts() {
        let model = Arc::new(
            Model::from_json(include_str!(
                "../../feynkit-model/tests/fixtures/scalars_2p_3p.json"
            ))
            .unwrap(),
        );
        let input = r#"digraph alternatives {
            final_state="FINAL_STATE";
            ext_in [style=invis]; ext_out [style=invis];
            ext_in -> a [id=0 particle=scalar_1 is_cut=7];
            a -> b [id=1 particle=scalar_1];
            a -> d [id=2 particle=scalar_1];
            b -> c [id=3 particle=scalar_1];
            b -> c [id=4 particle=scalar_2];
            c -> d [id=5 particle=scalar_1];
            d -> ext_out [id=6 particle=scalar_1 is_cut=7];
        }"#;
        let load = |states: &str| {
            FeynmanDiagram::from_compact_dot(
                Arc::clone(&model),
                DotGraph::from_string(input.replace("FINAL_STATE", states)).unwrap(),
            )
            .map(|dot| dot.diagram)
        };
        let two = load("scalar_1,scalar_1").unwrap();
        let three = load("scalar_1,scalar_1,scalar_2").unwrap();
        let both =
            load("scalar_1,scalar_1 | scalar_1,scalar_2,scalar_1 | scalar_1,scalar_1").unwrap();
        assert_eq!(two.cuts().len(), 2);
        assert_eq!(three.cuts().len(), 1);
        assert_eq!(
            both.cuts().iter().cloned().collect::<BTreeSet<_>>(),
            two.cuts()
                .iter()
                .chain(three.cuts())
                .cloned()
                .collect::<BTreeSet<_>>(),
        );
        assert_eq!(both.loop_momentum_basis(), two.loop_momentum_basis());
        assert_eq!(both.loop_momentum_basis(), three.loop_momentum_basis());
        assert_eq!(
            both.topology_threshold_candidates(),
            two.topology_threshold_candidates()
        );
        assert_eq!(
            both.topology_threshold_candidates(),
            three.topology_threshold_candidates()
        );
        assert_eq!(both.numerator().unwrap(), two.numerator().unwrap());
        assert!(load("scalar_1,scalar_1|").is_err());
    }

    #[test]
    fn compact_dot_source_map_records_sewing_and_loop_ownership() {
        let model = Arc::new(
            Model::from_json(include_str!(
                "../../feynkit-model/tests/fixtures/scalars_2p_3p.json"
            ))
            .unwrap(),
        );
        let input = r#"digraph mapped_bubble {
            final_state="scalar_1,scalar_1"
            ext [style=invis]
            ext -> a [id=0 particle=scalar_1 is_cut=7]
            a -> b [id=1 particle=scalar_1 lmb_id=0]
            b -> ext [id=2 particle=scalar_1 is_cut=7]
            a -> b [id=3 particle=scalar_1]
        }"#;
        let parsed = DotGraph::from_string(input).unwrap();
        let DotDiagram {
            diagram,
            source_map: source,
            ..
        } = FeynmanDiagram::from_compact_dot(model, parsed).unwrap();
        assert_eq!(
            source.edges(),
            &[EdgeId(0), EdgeId(1), EdgeId(0), EdgeId(2)]
        );
        assert_eq!(
            &source.vertices()[..2],
            &[Some(VertexId(0)), Some(VertexId(1))]
        );
        assert_eq!(
            diagram.loop_momentum_basis().loop_edges,
            [source.edges()[1]]
        );
        assert_eq!(diagram.edges().count(), 3);
        assert!(!diagram.cuts().is_empty());
        for cut in diagram.cuts() {
            let edges = cut
                .cut
                .iter()
                .map(|half| half.edge)
                .collect::<BTreeSet<_>>();
            assert_eq!(
                edges,
                BTreeSet::from([source.edges()[1], source.edges()[3]])
            );
        }
    }

    fn scalars() -> Arc<Model> {
        Arc::new(
            Model::from_json(include_str!(
                "../../feynkit-model/tests/fixtures/scalars_2p_3p.json"
            ))
            .unwrap(),
        )
    }

    #[test]
    fn sewn_initial_states_are_numbered_and_ordered_by_their_tags() {
        // The DOT order lists the second initial state first.
        let input = r#"digraph beams {
            b -> a [id=0, particle=scalar_1, is_cut=1];
            d -> c [id=1, particle=scalar_1, is_cut=0];
            a -> c [id=2, particle=scalar_1];
            a -> d [id=3, particle=scalar_1];
            c -> b [id=4, particle=scalar_1];
            d -> b [id=5, particle=scalar_1];
        }"#;
        let dot =
            FeynmanDiagram::from_compact_dot(scalars(), DotGraph::from_string(input).unwrap())
                .unwrap();
        // Edges keep their DOT ids; each leg is numbered by its connection, the rank
        // of its tag, and the incoming half-edges follow that order.
        assert_eq!(
            dot.source_map.edges(),
            (0..6).map(EdgeId).collect::<Vec<_>>()
        );
        let leg = |edge: usize| {
            let (_, _, data) = dot.diagram.edges().nth(edge).unwrap();
            let leg = data.external.as_ref().unwrap();
            (leg.index, leg.connection, leg.name.clone())
        };
        assert_eq!(leg(0), (1, 1, "ext1".to_owned()));
        assert_eq!(leg(1), (0, 0, "ext0".to_owned()));
        let incoming = |edge| DiagramHalfEdge {
            edge: EdgeId(edge),
            endpoint: DiagramEndpoint::Target,
        };
        let initial = (dot.diagram.half_edges())
            .filter(|half| half.edge.0 < 2 && half.endpoint == DiagramEndpoint::Target)
            .collect::<Vec<_>>();
        assert_eq!(initial, [incoming(1), incoming(0)]);
        // A stated leg must belong to the connection its tag names.
        let contradicting = input.replace(
            "is_cut=0]",
            r#"is_cut=0, external="{\"name\":\"ext0\",\"index\":0,\"state\":\"incoming\",\"connection\":1}"]"#,
        );
        assert!(matches!(
            FeynmanDiagram::from_dot(scalars(), &contradicting),
            Err(DiagramError::InvalidDotAttribute {
                attribute: "is_cut",
                ..
            })
        ));
    }

    #[test]
    fn inferred_legs_skip_the_indices_of_stated_legs() {
        let input = r#"digraph legs {
            ext [style=invis];
            ext -> a [id=0, particle=scalar_1];
            ext -> a [id=1, particle=scalar_1, external="{\"name\":\"p\",\"index\":0,\"state\":\"incoming\",\"connection\":0}"];
            a -> ext [id=2, particle=scalar_1];
        }"#;
        let diagram = FeynmanDiagram::from_dot(scalars(), input).unwrap();
        let indices = diagram
            .edges()
            .map(|(_, _, edge)| {
                edge.external
                    .as_ref()
                    .map(|leg| (leg.index, leg.connection))
            })
            .collect::<Vec<_>>();
        assert_eq!(indices, [Some((1, 1)), Some((0, 0)), Some((2, 2))]);
        // The short export states the leg whose label the reader would not choose.
        let short = (diagram.to_compact_dot_graph(&ExplicitFactors::default()))
            .unwrap()
            .debug_dot();
        let restored = FeynmanDiagram::from_dot(scalars(), &short).unwrap();
        assert_eq!(restored.to_dot().unwrap(), diagram.to_dot().unwrap());
    }

    #[test]
    fn compact_dot_honours_or_refuses_hand_added_values() {
        let model = scalars();
        let bubble = |graph: &str, vertex: &str, edge: &str| {
            format!(
                r#"digraph bubble {{
                    {graph}
                    ext [style=invis];
                    a [{vertex}];
                    ext -> a [particle=scalar_1];
                    a -> b [particle=scalar_1 {edge}];
                    a -> b [particle=scalar_1];
                    b -> ext [particle=scalar_1];
                }}"#
            )
        };
        let read_edge = |graph: &str, vertex: &str, edge: &str| {
            FeynmanDiagram::from_dot(Arc::clone(&model), &bubble(graph, vertex, edge))
        };
        let read = |graph: &str, vertex: &str| read_edge(graph, vertex, "");
        // A stated slot equal to the inferred one is consistent.
        read_edge("", "", "source_slot=0").unwrap();
        // Spellings agree by value, not by text.
        let numerator = read("", r#"num="1+1", numerator="2""#).unwrap();
        assert_eq!(numerator.numerator().unwrap().expression(), &Atom::num(2));
        // The empty spectator list of a full export marks nothing.
        read(r#"spectator_cuts="[]";"#, "").unwrap();
        // A stated aggregate numerator is checked, not dropped.
        assert!(matches!(
            read(r#"numerator="7";"#, r#"num="2""#),
            Err(DiagramError::NumeratorFragmentMismatch)
        ));
        // Ports without their expression, slots that do not fit their vertex, a
        // direction for a particle without one, and an unreadable order or one that does
        // not list every half-edge name the key.
        for (graph, vertex, edge, key) in [
            ("", r#"num_interface="[]""#, "", "num_interface"),
            (
                r#"projector_interface="[]";"#,
                "",
                "",
                "projector_interface",
            ),
            (
                r#"numerator_prefactor_interface="[]";"#,
                "",
                "",
                "numerator_prefactor_interface",
            ),
            ("", "", "target_slot=7", "target_slot"),
            ("", "", "source_slot=1", "source_slot"),
            ("", "", "directed=true", "directed"),
            (r#"half_edge_order="[0";"#, "", "", "half_edge_order"),
            (
                r#"half_edge_order="[{\"edge\":0,\"endpoint\":\"source\"}]";"#,
                "",
                "",
                "half_edge_order",
            ),
        ] {
            match read_edge(graph, vertex, edge) {
                Err(DiagramError::InvalidDotAttribute { attribute, .. }) if attribute == key => {}
                other => panic!("expected an error naming {key}, got {other:?}"),
            }
        }
    }

    #[test]
    fn split_initial_states_refuse_keys_that_name_diagram_indices() {
        let input = r#"digraph split {
            cuts="[]";
            ext [style=invis];
            ext -> a [particle=scalar_1, is_cut=0];
            b -> ext [particle=scalar_1, is_cut=0];
            a -> b [particle=scalar_1];
            a -> b [particle=scalar_1];
        }"#;
        assert!(matches!(
            FeynmanDiagram::from_dot(scalars(), input),
            Err(DiagramError::InvalidDotAttribute {
                attribute: "cuts",
                ..
            })
        ));
    }
}
