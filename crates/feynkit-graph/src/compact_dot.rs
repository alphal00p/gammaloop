//! Resolve compact physics DOT against a model before ordinary diagram finalization.

use super::finalization::{IndexOwner, IndexOwners};
use super::{
    Arc, Atom, BTreeMap, BTreeSet, DiagramEdge, DiagramEndpoint, DiagramError, DiagramHalfEdge,
    DiagramSourceMap, DiagramVertex, DotAttributes, DotDiagram, DotDialect, DotGraph, DotKeys,
    EdgeId, ExplicitFactors, ExternalLeg, ExternalState, FeynmanDiagram, FeynmanDiagramBuilder,
    Flow, HedgePair, Model, ModelError, NodeIndex, NumeratorInterface, ONE, Orientation,
    PartialStructure, ParticleId, SuBitGraph, SymbolicTensor, VertexId, VertexSlot, is_unit,
    symbols,
};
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

impl FeynmanDiagram {
    /// Read compact DOT: particles by name or PDG code, optional numerators, cut tags
    /// and loop slots, with interactions and slots matched against the model.
    ///
    /// Matching `is_cut` tags on an incoming and an outgoing dangling leg, or on one
    /// internal edge, mark a cross-section initial state. Such a diagram keeps every
    /// separating cut as a physical cut, or only those whose particles are one of the
    /// graph's `final_state` alternatives: comma-separated particles, with `|` joining
    /// alternatives. Expressions of a cross section refer to the DOT edge and
    /// half-edge indices; sewing renumbers both and transports the expressions. The
    /// returned source map records where each DOT vertex and edge went.
    pub fn from_compact_dot(
        model: Arc<Model>,
        parsed: DotGraph,
    ) -> Result<DotDiagram, DiagramError> {
        // A model particle index is meaningful only under the model fingerprint of the
        // annotated dialect. Older GammaLoop exports wrote one without it.
        if let Some((_, edge, _)) = parsed
            .iter_edges()
            .find(|(_, _, edge)| edge.data.statements.contains_key(DotKeys::PARTICLE_ID))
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
        let attributes = &parsed.global_data.statements;
        let mut builder = Self::builder(Arc::clone(&model), parsed.global_data.name.clone());
        if let Some(value) = attributes.get(DotKeys::OVERALL_FACTOR) {
            builder.overall_factor =
                Self::parse_expression(Some(&model), DotKeys::OVERALL_FACTOR, value.clone())?;
        }
        for (attribute, metadata, destination) in [
            (
                DotKeys::NUM,
                DotKeys::NUMERATOR_PREFACTOR_INTERFACE,
                &mut builder.numerator_prefactor,
            ),
            (
                DotKeys::PROJECTOR,
                DotKeys::PROJECTOR_INTERFACE,
                &mut builder.projector,
            ),
        ] {
            if let Some(value) = attributes.get(attribute) {
                *destination = NumeratorInterface::admit(
                    Self::parse_expression(Some(&model), attribute, value.clone())?,
                    attributes
                        .get(metadata)
                        .map(|value| NumeratorInterface::parse_with_model(value, &model))
                        .transpose()?,
                )?;
            }
        }
        let mut explicit = ExplicitFactors {
            projector: attributes.contains_key(DotKeys::PROJECTOR),
            ..ExplicitFactors::default()
        };
        let mut vertex_attributes = Vec::new();
        let mut nodes = BTreeMap::new();
        for (node, _, data) in parsed.iter_nodes() {
            let numerator = data
                .statements
                .get(DotKeys::NUM)
                .map(|num| {
                    NumeratorInterface::admit(
                        Self::parse_expression(Some(&model), "vertex numerator", num.clone())?,
                        data.statements
                            .get(DotKeys::NUM_INTERFACE)
                            .map(|value| NumeratorInterface::parse_with_model(value, &model))
                            .transpose()?,
                    )
                })
                .transpose()?;
            let given = numerator.is_some();
            let vertex = builder.add_vertex(DiagramVertex {
                name: data.name.clone().unwrap_or_else(|| format!("v{}", node.0)),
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
        for (_, edge_id, data) in parsed.iter_edges() {
            if let Some(value) = data.data.statements.get(DotKeys::IS_CUT) {
                let tag =
                    value
                        .parse::<usize>()
                        .map_err(|_| DiagramError::InvalidDotAttribute {
                            target: format!("edge {}", edge_id.0),
                            attribute: DotKeys::IS_CUT,
                            value: value.clone(),
                        })?;
                cut_tags.insert(tag, 0);
            }
        }
        for (connection, value) in cut_tags.values_mut().enumerate() {
            *value = connection;
        }
        let sewn = !cut_tags.is_empty();
        let mut next_connection = cut_tags.len();
        let mut next_external = 0;
        let mut loop_edges = BTreeMap::new();
        let mut internal = Vec::new();
        let mut explicit_edges = BTreeSet::new();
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
            let by_name = attributes
                .get(DotKeys::PARTICLE)
                .map(|name| model.particle_id(name))
                .transpose()?;
            let by_pdg = attributes
                .get(DotKeys::PDG)
                .map(|value| {
                    let pdg =
                        value
                            .parse::<i64>()
                            .map_err(|_| DiagramError::InvalidDotAttribute {
                                target: target.clone(),
                                attribute: DotKeys::PDG,
                                value: value.clone(),
                            })?;
                    model.particle_id_by_pdg(pdg).map_err(DiagramError::from)
                })
                .transpose()?;
            if by_name.is_some() && by_pdg.is_some() && by_name != by_pdg {
                return Err(DiagramError::InvalidDotAttribute {
                    target,
                    attribute: DotKeys::PDG,
                    value: "particle and pdg refer to different model particles".into(),
                });
            }
            let particle = by_name
                .or(by_pdg)
                .ok_or_else(|| {
                    if attributes.contains_key(DotKeys::MASS) {
                        DiagramError::InvalidDotAttribute {
                            target: target.clone(),
                            attribute: DotKeys::MASS,
                            value: "mass-only edges are unsupported; specify a model particle with `particle` or `pdg`".into(),
                        }
                    } else {
                        DiagramError::MissingDotAttribute {
                            target: target.clone(),
                            attribute: "particle or pdg",
                        }
                    }
                })?;
            let expected_orientation = if model.particle_is_self_conjugate(particle) {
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
            let mut edge = DiagramEdge::new(particle, !model.particle_is_self_conjugate(particle));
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
            let tag = attributes
                .get(DotKeys::IS_CUT)
                .map(|value| value.parse::<usize>().expect("validated cut tag"));
            let leg = |state, next_external: &mut usize, next_connection: &mut usize| {
                let index = *next_external;
                *next_external += 1;
                let connection = tag.map(|tag| cut_tags[&tag]).unwrap_or_else(|| {
                    *next_connection += 1;
                    *next_connection - 1
                });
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
            let added = match (pair, tag) {
                (
                    HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. },
                    Some(tag),
                ) => {
                    // A cut internal edge is a sewn initial state: its target receives the
                    // incoming copy and its source emits the outgoing one.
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
                        .entry(tag)
                        .or_default()
                        .extend([(Flow::Sink, particle), (Flow::Source, particle)]);
                    builder_half_edges.insert(sink.0, half_edge(incoming, DiagramEndpoint::Target));
                    builder_half_edges
                        .insert(source.0, half_edge(outgoing, DiagramEndpoint::Source));
                    vec![incoming, outgoing]
                }
                (
                    HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. },
                    None,
                ) => {
                    // Only propagators carry a numerator fragment: the `num` of an
                    // external leg or a sewn initial state is ignored like any other
                    // attribute FeynKit does not use.
                    let numerator = attributes
                        .get(DotKeys::NUM)
                        .map(|num| {
                            NumeratorInterface::admit(
                                Self::parse_expression_in_scope(
                                    "feynkit_graph",
                                    Some(&model),
                                    &["eid", "source", "sink"],
                                    "edge numerator",
                                    num.clone(),
                                )?,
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
                    let mut edge = edge;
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
                (HedgePair::Unpaired { hedge, flow }, _) => {
                    if let Some(tag) = tag {
                        tagged_legs.entry(tag).or_default().push((flow, particle));
                    }
                    let state = match flow {
                        Flow::Sink => ExternalState::Incoming,
                        Flow::Source => ExternalState::Outgoing,
                    };
                    let internal_vertex = nodes[&parsed.node_id(hedge)];
                    let added = if sewn {
                        builder.add_generation_external(
                            internal_vertex,
                            flow,
                            edge,
                            VertexSlot(0),
                            leg(state, &mut next_external, &mut next_connection),
                        )?
                    } else {
                        if !edge.is_dummy {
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
        if sewn {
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
            builder.half_edge_order = Some(
                parsed
                    .iter_hedges()
                    .map(|(hedge, _)| DiagramHalfEdge {
                        edge: EdgeId(parsed[&hedge].0),
                        endpoint: match parsed.flow(hedge) {
                            Flow::Source => DiagramEndpoint::Source,
                            Flow::Sink => DiagramEndpoint::Target,
                        },
                    })
                    .collect(),
            );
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
        if sewn {
            diagram = diagram.with_compact_cuts(attributes.get(DotKeys::FINAL_STATE))?;
        } else if attributes.contains_key(DotKeys::FINAL_STATE) {
            return Err(DiagramError::InvalidDotAttribute {
                target: "graph".into(),
                attribute: DotKeys::FINAL_STATE,
                value: "final_state requires paired is_cut external legs".into(),
            });
        }
        // Edge shorthand refers to the finalized frame, like transported expressions.
        let local = diagram
            .edges()
            .filter(|(edge, ..)| explicit.edges.contains(edge))
            .map(|(edge, _, data)| {
                let resolved = NumeratorInterface::translate(&data.numerator, |atom| {
                    Ok::<_, DiagramError>(diagram.resolve_local_edge_indices(atom, edge))
                })?;
                Ok((!resolved.same_value(&data.numerator)).then_some((edge, resolved.into())))
            })
            .filter_map(Result::transpose)
            .collect::<Result<Vec<_>, DiagramError>>()?;
        if !local.is_empty() {
            diagram = diagram.with_numerator_fragments([], local)?;
        }
        if loop_edges.is_empty() {
            // Without explicit slots, route with generation's canonical basis for the
            // cuts kept here, which keeps beam momenta off cut edges where possible.
            diagram = diagram.with_canonical_loop_momentum_basis()?;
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
            source_map,
        })
    }

    /// Match every vertex to a model interaction and assign its endpoint slots in the
    /// interaction's leg order. Dummy edges take the slots after the legs. A vertex
    /// with an explicit numerator may match no interaction; its slots then follow
    /// the incident half-edges. An explicit numerator replaces the interaction's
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
        for (node, _, data) in parsed.iter_nodes() {
            let vertex = nodes[&node];
            let mut incident = Vec::new();
            let mut dummies = Vec::new();
            for (edge, (endpoints, data)) in builder.edges.iter().enumerate() {
                for (attached, source, particle) in [
                    (
                        endpoints.source,
                        true,
                        model.particle_by_id(data.particle)?.antiparticle,
                    ),
                    (endpoints.target, false, data.particle),
                ] {
                    if attached == Some(vertex) {
                        if data.is_dummy {
                            dummies.push((edge, source));
                        } else {
                            incident.push((edge, source, particle));
                        }
                    }
                }
            }
            let mut signature = incident
                .iter()
                .map(|(_, _, particle)| *particle)
                .collect::<Vec<_>>();
            signature.sort();
            let requested = data
                .statements
                .get(DotKeys::INT_ID)
                .map(|name| model.vertex_rule_id(name))
                .transpose()?;
            let matches = model
                .vertex_rules()
                .iter()
                .enumerate()
                .filter_map(|(id, rule)| {
                    let mut particles = rule.particles.clone();
                    particles.sort();
                    (particles == signature
                        && requested.is_none_or(|requested| requested.index() == id))
                    .then_some(id)
                })
                .collect::<Vec<_>>();
            let mut slots = Vec::new();
            match matches.as_slice() {
                [rule] => {
                    if requested.is_some() || !explicit.vertices.contains(&vertex) {
                        builder.vertices[vertex.0].interaction =
                            Some(model.vertex_rule_id_at(*rule)?);
                    }
                    for particle in &model.vertex_rules()[*rule].particles {
                        let index = incident
                            .iter()
                            .position(|(_, _, candidate)| candidate == particle)
                            .expect("matched particle signature");
                        let (edge, source, _) = incident.remove(index);
                        slots.push((edge, source));
                    }
                }
                [] if requested.is_none() && explicit.vertices.contains(&vertex) => {
                    slots.extend(incident.into_iter().map(|(edge, source, _)| (edge, source)));
                }
                _ => {
                    return Err(DiagramError::InvalidDotAttribute {
                        target: format!("vertex {}", builder.vertices[vertex.0].name),
                        attribute: DotKeys::INT_ID,
                        value: format!(
                            "incident particles match {} model interactions; specify a matching int_id{}",
                            matches.len(),
                            if matches.is_empty() {
                                " or the vertex numerator"
                            } else {
                                ""
                            }
                        ),
                    });
                }
            }
            for (slot, (edge, source)) in slots.into_iter().chain(dummies).enumerate() {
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

    /// Install the separating cuts of a sewn compact diagram: those whose particles
    /// are one of the `final_state` alternatives, if given, or else all of them.
    /// Every cut through at least two edges is also a topology threshold candidate.
    fn with_compact_cuts(self, final_state: Option<&String>) -> Result<Self, DiagramError> {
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
            let selected = match &final_states {
                Some(final_states) => {
                    let mut content = self.cut_particles(&cut)?;
                    content.sort();
                    final_states.contains(&content)
                }
                None => true,
            };
            if cut.cut.len() >= 2 {
                thresholds.push((left, right));
            }
            if selected {
                cuts.push(cut);
            }
        }
        if cuts.is_empty() {
            return Err(DiagramError::InvalidDotAttribute {
                target: "graph".into(),
                attribute: DotKeys::FINAL_STATE,
                value: format!(
                    "no separating cut has final state {}",
                    final_state.map_or("of any particles", String::as_str)
                ),
            });
        }
        self.with_cuts(cuts)?
            .with_topology_threshold_partitions(thresholds)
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

        // Every piece is retained as written. Admission encodes composite
        // dimensions portably, so compare source notation and admitted ports.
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
        assert!(vertex_a.numerator.multiply(edge_ab).is_err());
        assert!(
            diagram
                .numerator_prefactor()
                .multiply(diagram.projector())
                .is_err()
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
            .multiply(&prefactor)
            .unwrap()
            .multiply(&projector)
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
}
