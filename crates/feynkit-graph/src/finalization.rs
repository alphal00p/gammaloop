//! Finalize generated topology once, in GammaLoop's native half-edge convention.
use super::*;
use linnet::{
    half_edge::{
        EdgeAccessors,
        involution::Hedge,
        subgraph::{ModifySubSet, OrientedCut},
        swap::Swap,
    },
    permutation::Permutation,
};
use spenso::structure::partial::PartialStructureExt;
use std::cell::LazyCell;
use symbolica::atom::{AtomView, FunctionBuilder};

#[derive(Clone)]
struct PendingEdge {
    original: EdgeId,
    data: DiagramEdge,
}

impl FeynmanDiagramBuilder {
    pub(super) fn finalize(self) -> Result<(FeynmanDiagram, DiagramSourceMap), DiagramError> {
        let generated = !self.generation_externals.is_empty();
        let mut external_indices = BTreeSet::new();
        for (vertex, external) in &self.generation_externals {
            if !external_indices.insert(external.index) {
                return Err(DiagramError::DuplicateExternalIndex(external.index));
            }
            let degree = self
                .edges
                .iter()
                .map(|(ends, _)| {
                    usize::from(ends.source == Some(*vertex))
                        + usize::from(ends.target == Some(*vertex))
                })
                .sum();
            if degree != 1 {
                return Err(DiagramError::InvalidExternalDegree {
                    vertex: vertex.0,
                    degree,
                });
            }
            if !self.vertices[vertex.0].numerator.is_scalar()
                || self.vertices[vertex.0].numerator.expression() != &Atom::one()
            {
                return Err(DiagramError::ExternalVertexNumerator { vertex: vertex.0 });
            }
        }
        let mut builder = HedgeGraphBuilder::new();
        let mut vertices = BTreeMap::new();
        for (id, vertex) in self.vertices.iter().enumerate() {
            if !self.generation_externals.contains_key(&VertexId(id)) {
                vertices.insert(VertexId(id), builder.add_node(vertex.clone()));
            }
        }
        let mut connections = BTreeMap::<usize, (Option<usize>, Option<usize>)>::new();
        let mut externals = BTreeMap::new();
        let mut internal = Vec::new();
        for (id, (endpoints, edge)) in self.edges.iter().enumerate() {
            let external = endpoints
                .source
                .and_then(|v| self.generation_externals.get(&v))
                .map(|leg| (leg.clone(), endpoints.target, Flow::Sink, edge.target_slot))
                .or_else(|| {
                    endpoints
                        .target
                        .and_then(|v| self.generation_externals.get(&v))
                        .map(|leg| {
                            (
                                leg.clone(),
                                endpoints.source,
                                Flow::Source,
                                edge.source_slot,
                            )
                        })
                });
            if let Some((leg, attachment, old_flow, slot)) = external {
                if !edge.numerator.is_scalar() || edge.numerator.expression() != &Atom::one() {
                    return Err(DiagramError::ExternalEdgeNumerator { edge: id });
                }
                let attachment = attachment
                    .filter(|v| vertices.contains_key(v))
                    .ok_or(DiagramError::ExternalToExternalEdge { edge: id })?;
                let entry = connections.entry(leg.connection).or_default();
                let target = match leg.state {
                    ExternalState::Incoming => &mut entry.0,
                    ExternalState::Outgoing => &mut entry.1,
                };
                if target.replace(id).is_some() {
                    return Err(DiagramError::InvalidExternalConnectionStates {
                        connection: leg.connection,
                        state: leg.state.as_str(),
                    });
                }
                externals.insert(id, (leg, attachment, old_flow, slot));
            } else {
                internal.push(id);
            }
        }
        let orientation = |edge: &DiagramEdge| -> Result<Orientation, DiagramError> {
            Ok(if !edge.directed {
                Orientation::Undirected
            } else if self.model.particle_by_id(edge.particle)?.is_antiparticle() {
                Orientation::Reversed
            } else {
                Orientation::Default
            })
        };
        let mut logical = BTreeMap::new();
        let mut next_edge = 0;
        let add_external = |id: usize,
                            flow: Flow,
                            builder: &mut HedgeGraphBuilder<PendingEdge, DiagramVertex>|
         -> Result<(), DiagramError> {
            let (leg, vertex, old_flow, slot) = &externals[&id];
            let mut edge = self.edges[id].1.clone();
            edge.external = Some(leg.clone());
            if old_flow != &flow {
                edge.particle = self.model.particle_by_id(edge.particle)?.antiparticle;
            }
            match flow {
                Flow::Source => edge.source_slot = *slot,
                Flow::Sink => edge.target_slot = *slot,
            }
            let direction = orientation(&edge)?;
            builder.add_external_edge(
                vertices[vertex],
                PendingEdge {
                    original: EdgeId(id),
                    data: edge,
                },
                direction,
                flow,
            );
            Ok(())
        };
        // Half-edge insertion order controls channel coordinates. Logical edge
        // identity is assigned separately, as in GammaLoop's finalization.
        if generated {
            for (incoming, _) in connections.values() {
                if let Some(id) = incoming {
                    logical.insert(EdgeId(*id), next_edge);
                    next_edge += 1;
                    add_external(*id, Flow::Sink, &mut builder)?;
                }
            }
            for (incoming, outgoing) in connections.values() {
                if incoming.is_none()
                    && let Some(id) = outgoing
                {
                    logical.insert(EdgeId(*id), next_edge);
                    next_edge += 1;
                    add_external(*id, Flow::Source, &mut builder)?;
                }
            }
            for id in &internal {
                logical.insert(EdgeId(*id), next_edge);
                next_edge += 1;
            }
            internal.sort_by_key(|id| {
                let (endpoints, edge) = &self.edges[*id];
                let (source, target, particle) = if endpoints.source <= endpoints.target {
                    (endpoints.source, endpoints.target, edge.particle)
                } else {
                    (
                        endpoints.target,
                        endpoints.source,
                        self.model
                            .particle_by_id(edge.particle)
                            .expect("resolved particle")
                            .antiparticle,
                    )
                };
                (
                    source,
                    target,
                    self.model
                        .particle_by_id(particle)
                        .expect("resolved particle")
                        .pdg_code,
                    *id,
                )
            });
        }
        for id in internal {
            let (endpoints, edge) = &self.edges[id];
            let data = PendingEdge {
                original: EdgeId(id),
                data: edge.clone(),
            };
            let direction = orientation(edge)?;
            match (endpoints.source, endpoints.target) {
                (Some(source), Some(target)) => {
                    builder.add_edge(vertices[&source], vertices[&target], data, direction);
                }
                (Some(vertex), None) => {
                    builder.add_external_edge(vertices[&vertex], data, direction, Flow::Source);
                }
                (None, Some(vertex)) => {
                    builder.add_external_edge(vertices[&vertex], data, direction, Flow::Sink);
                }
                (None, None) => unreachable!("builder validates attached endpoints"),
            }
            if !generated {
                logical.insert(EdgeId(id), id);
            }
        }
        for (incoming, outgoing) in connections.values() {
            if let (Some(incoming), Some(outgoing)) = (incoming, outgoing) {
                logical.insert(EdgeId(*outgoing), logical[&EdgeId(*incoming)]);
                add_external(*outgoing, Flow::Source, &mut builder)?;
            }
        }
        let mut pending: HedgeGraph<PendingEdge, DiagramVertex> = builder.into();
        if generated {
            pending
                .sew(
                    |_, left, _, right| match (&left.data.data.external, &right.data.data.external)
                    {
                        (Some(left), Some(right)) => {
                            left.connection == right.connection && left.state != right.state
                        }
                        _ => false,
                    },
                    |left_flow, mut left, right_flow, right| match (left_flow, right_flow) {
                        (Flow::Sink, Flow::Source) => {
                            left.data.data.source_slot = right.data.data.source_slot;
                            (Flow::Sink, left)
                        }
                        (Flow::Source, Flow::Sink) => {
                            let mut incoming = right;
                            incoming.data.data.source_slot = left.data.data.source_slot;
                            (Flow::Source, incoming)
                        }
                        _ => unreachable!("external connections have opposite process flows"),
                    },
                )
                .map_err(|error| DiagramError::Invariant {
                    operation: "sewing initial-state edges",
                    message: format!("{error:?}"),
                })?;
            let cut_hedges = pending
                .iter_edges()
                .filter_map(|(pair, _, edge)| {
                    if let HedgePair::Paired { sink, .. } = pair {
                        edge.data
                            .data
                            .external
                            .as_ref()
                            .map(|external| (external.connection, sink))
                    } else {
                        None
                    }
                })
                .collect::<BTreeMap<_, _>>();
            let permutation = Permutation::from_mappings(
                cut_hedges
                    .values()
                    .enumerate()
                    .map(|(target, hedge)| (hedge.0, target)),
                pending.n_hedges(),
            )
            .map_err(|error| DiagramError::Invariant {
                operation: "ordering initial-state half-edges",
                message: error.to_string(),
            })?;
            <HedgeGraph<_, _> as Swap<Hedge>>::permute(&mut pending, &permutation);
        }
        let permutation = Permutation::from_mappings(
            pending
                .iter_edges()
                .map(|(_, id, edge)| (id.0, logical[&edge.data.original])),
            pending.n_edges(),
        )
        .map_err(|error| DiagramError::Invariant {
            operation: "ordering logical edges",
            message: error.to_string(),
        })?;
        <HedgeGraph<_, _> as Swap<EdgeIndex>>::permute(&mut pending, &permutation);
        let mut graph = pending.map_data_ref(
            |_, _, vertex| vertex.clone(),
            |_, _, _, edge| edge.map(|edge| edge.data.clone()),
            |_, data| *data,
        );
        if let Some(orientations) = &self.edge_orientations {
            if orientations.len() != graph.n_edges() {
                return Err(DiagramError::Invariant {
                    operation: "restoring edge orientations",
                    message: "orientation count differs from edge count".into(),
                });
            }
            for (edge, orientation) in orientations.iter().enumerate() {
                graph.set_orientation(EdgeIndex(edge), *orientation);
            }
        }
        if let Some(order) = &self.half_edge_order {
            let mut mappings = Vec::new();
            for (target, half_edge) in order.iter().enumerate() {
                let Some(pair) = (half_edge.edge.0 < graph.n_edges())
                    .then(|| graph[&EdgeIndex(half_edge.edge.0)].1)
                else {
                    return Err(DiagramError::UnknownEdge {
                        edge: half_edge.edge.0,
                        edges: graph.n_edges(),
                    });
                };
                let hedge = match (pair, half_edge.endpoint) {
                    (HedgePair::Paired { source, .. }, DiagramEndpoint::Source)
                    | (
                        HedgePair::Unpaired {
                            hedge: source,
                            flow: Flow::Source,
                        },
                        DiagramEndpoint::Source,
                    ) => source,
                    (HedgePair::Paired { sink, .. }, DiagramEndpoint::Target)
                    | (
                        HedgePair::Unpaired {
                            hedge: sink,
                            flow: Flow::Sink,
                        },
                        DiagramEndpoint::Target,
                    ) => sink,
                    _ => {
                        return Err(DiagramError::Invariant {
                            operation: "restoring half-edge order",
                            message: "serialized endpoint does not exist".into(),
                        });
                    }
                };
                mappings.push((hedge.0, target));
            }
            if order.len() != graph.n_hedges()
                || order.iter().collect::<BTreeSet<_>>().len() != order.len()
            {
                return Err(DiagramError::Invariant {
                    operation: "restoring half-edge order",
                    message: "serialized order must contain every half-edge exactly once".into(),
                });
            }
            let permutation =
                Permutation::from_mappings(mappings, graph.n_hedges()).map_err(|error| {
                    DiagramError::Invariant {
                        operation: "restoring half-edge order",
                        message: error.to_string(),
                    }
                })?;
            <HedgeGraph<_, _> as Swap<Hedge>>::permute(&mut graph, &permutation);
        }
        let mut half_edges = BTreeMap::new();
        let mut signs = BTreeMap::new();
        for (old, (endpoints, _)) in self.edges.iter().enumerate() {
            let edge = EdgeId(old);
            let pair = graph[&EdgeIndex(logical[&edge])].1;
            let candidates = match pair {
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                    vec![source, sink]
                }
                HedgePair::Unpaired { hedge, .. } => vec![hedge],
            };
            for (vertex, endpoint, flow) in [
                (endpoints.source, DiagramEndpoint::Source, Flow::Source),
                (endpoints.target, DiagramEndpoint::Target, Flow::Sink),
            ] {
                let attached = candidates
                    .iter()
                    .copied()
                    .filter(|hedge| {
                        vertex
                            .and_then(|v| vertices.get(&v))
                            .is_none_or(|v| graph.node_id(*hedge) == *v)
                    })
                    .collect::<Vec<_>>();
                let hedge = attached
                    .iter()
                    .copied()
                    .find(|h| graph.flow(*h) == flow)
                    .or_else(|| attached.first().copied())
                    .or_else(|| candidates.iter().copied().find(|h| graph.flow(*h) == flow))
                    .unwrap_or(candidates[0]);
                half_edges.insert(DiagramHalfEdge { edge, endpoint }, hedge);
            }
            let original_flow = if endpoints.source.is_some_and(|v| vertices.contains_key(&v)) {
                Flow::Source
            } else {
                Flow::Sink
            };
            let endpoint = if original_flow == Flow::Source {
                DiagramEndpoint::Source
            } else {
                DiagramEndpoint::Target
            };
            signs.insert(
                edge,
                if graph.flow(half_edges[&DiagramHalfEdge { edge, endpoint }]) == original_flow {
                    1
                } else {
                    -1
                },
            );
        }
        // Resolve heads once per generated diagram. Imported diagrams bypass
        // transport and should not initialize its symbols.
        let translated_heads = LazyCell::new(|| {
            [
                (symbols::hedge_index(), 0),
                (symbols::edge_index(), 2),
                (symbols::vertex_index(), 3),
                (momentum_symbol(), 4),
                (symbols::spatial_momentum(), 4),
                (symbols::u(), 5),
                (symbols::ubar(), 5),
                (symbols::v(), 5),
                (symbols::vbar(), 5),
                (symbols::epsilon(), 5),
                (symbols::epsilonbar(), 5),
            ]
        });
        let translate_node = |term: AtomView<'_>,
                              carriers: Option<bool>|
         -> Result<Option<Atom>, DiagramError> {
            let AtomView::Fun(function) = term else {
                return Ok(None);
            };
            let symbol = function.get_symbol();
            let Some(kind) = translated_heads
                .iter()
                .find_map(|&(head, kind)| (head == symbol).then_some(kind))
            else {
                return Ok(None);
            };
            if let Some(expected_carriers) = carriers
                && (kind >= 4) != expected_carriers
            {
                return Ok(None);
            }
            let arguments = function.iter().collect::<Vec<_>>();
            let Some(raw_owner) = arguments
                .first()
                .and_then(|owner| usize::try_from(*owner).ok())
            else {
                return Ok(None);
            };
            let owner = if kind == 0 { raw_owner / 2 } else { raw_owner };
            let mapped = if kind == 3 {
                vertices.get(&VertexId(owner)).map(|v| v.0)
            } else {
                logical.get(&EdgeId(owner)).copied()
            };
            let Some(mapped) = mapped else {
                return Err(DiagramError::Invariant {
                    operation: "finalizing symbolic indices",
                    message: format!("unknown expression index owner {owner}"),
                });
            };
            let index = if kind == 0 {
                half_edges[&DiagramHalfEdge {
                    edge: EdgeId(owner),
                    endpoint: if raw_owner % 2 == 0 {
                        DiagramEndpoint::Source
                    } else {
                        DiagramEndpoint::Target
                    },
                }]
                    .0
            } else {
                mapped
            };
            let local_arguments = if kind <= 3 && arguments.len() == 2 && arguments[1].is_zero() {
                &arguments[2..]
            } else {
                &arguments[1..]
            };
            let value = FunctionBuilder::new(symbol)
                .add_arg(index)
                .add_args(local_arguments.iter().copied())
                .finish();
            Ok(Some(if kind == 4 && signs[&EdgeId(owner)] < 0 {
                -value
            } else {
                value
            }))
        };
        let translate = |atom: &Atom| -> Result<Atom, DiagramError> {
            if !generated || matches!(atom.as_view(), AtomView::Num(_) | AtomView::Var(_)) {
                return Ok(atom.clone());
            }
            let mut failure = None;
            let mut translated = atom.clone();
            // Remap indices inside momentum arguments before their carriers.
            // Pass 1 (index heads, no sign flips) runs bottom-up so nested
            // labels like `edge_index(0, hedge_index(0, 1))` remap inner owners
            // first. Pass 2 (carriers) stays top-down so a signed replacement
            // collapsing `-Q` to `Q` cannot transport that carrier twice.
            for carriers in [false, true] {
                if carriers {
                    translated = translated.replace_map(|term, _, out| {
                        if failure.is_some() {
                            return;
                        }
                        match translate_node(term, Some(true)) {
                            Ok(Some(replacement)) => **out = replacement,
                            Ok(None) => {}
                            Err(error) => failure = Some(error),
                        }
                    });
                } else {
                    translated = translated.replace_map_bottom_up(|term, _, out| {
                        if failure.is_some() {
                            return;
                        }
                        match translate_node(term, Some(false)) {
                            Ok(Some(replacement)) => **out = replacement,
                            Ok(None) => {}
                            Err(error) => failure = Some(error),
                        }
                    });
                }
            }
            if let Some(error) = failure {
                return Err(error);
            }
            Ok(translated)
        };
        let translate_tensor = |tensor: &SymbolicTensor<PartialStructure>| {
            if !generated
                || (tensor.is_scalar()
                    && matches!(tensor.expression().as_view(), AtomView::Num(_))
                    && tensor.explicit_indices()?.next().is_none())
            {
                return Ok(tensor.clone());
            }
            if !tensor.structure().open_positions().is_empty() {
                return NumeratorInterface::translate(tensor, translate);
            }
            let labels = NumeratorInterface::source_labels(tensor)?;
            if labels.has_symbolic_dimension() {
                return NumeratorInterface::translate(tensor, translate);
            }
            NumeratorInterface::translate_produced_with_labels(
                tensor,
                &labels,
                |atom| match atom.as_view() {
                    AtomView::Num(_) | AtomView::Var(_) => Ok(atom.clone()),
                    AtomView::Fun(function)
                        if function
                            .iter()
                            .skip(1)
                            .all(|arg| matches!(arg, AtomView::Num(_) | AtomView::Var(_))) =>
                    {
                        match translate_node(atom.as_view(), None)? {
                            Some(mapped) => Ok(mapped),
                            None => translate(atom),
                        }
                    }
                    _ => translate(atom),
                },
                |node| translate_node(node, None),
            )
        };
        graph = graph.map_data_ref_result(
            |_, _, vertex| {
                let mut vertex = vertex.clone();
                vertex.numerator = translate_tensor(&vertex.numerator)?;
                Ok::<_, DiagramError>(vertex)
            },
            |_, _, _, edge| {
                let numerator = translate_tensor(&edge.data.numerator)?;
                Ok(edge.map(|edge| {
                    let mut edge = edge.clone();
                    edge.numerator = numerator;
                    edge
                }))
            },
            |(_, data)| Ok(*data),
        )?;
        let numerator = match &self.numerator {
            Some(numerator) => {
                let translated = translate_tensor(numerator)?;
                let scoped = FeynmanDiagram::fragment_numerator(&graph)?;
                // Aggregates that cannot be compared, or that differ, are kept
                // as supplied for validation to reject.
                let agrees = |fragments: &SymbolicTensor<PartialStructure>| {
                    matches!(
                        FeynmanDiagram::numerators_agree(fragments, &translated),
                        Ok(true)
                    )
                };
                if !agrees(&scoped)
                    && (FeynmanDiagram::unscoped_fragment_numerator(&graph)
                        .is_ok_and(|unscoped| agrees(&unscoped))
                        || FeynmanDiagram::eagerly_scoped_fragment_numerator(&graph)
                            .is_ok_and(|eager| agrees(&eager)))
                {
                    // The aggregate shares the source frame of the fragments, as
                    // serialized before fragments owned their contractions.
                    // Publish their scoped product in its declared port order,
                    // permuting its admitted axes instead of re-admitting it.
                    let slots = translated.structure().logical_slots();
                    let order = scoped.structure().logical_slots();
                    if order == slots {
                        scoped
                    } else {
                        let mut used = vec![false; order.len()];
                        let axes = slots
                            .iter()
                            .map(|slot| {
                                order
                                    .iter()
                                    .enumerate()
                                    .find(|(index, candidate)| !used[*index] && *candidate == slot)
                                    .map(|(index, _)| {
                                        used[index] = true;
                                        index
                                    })
                            })
                            .collect::<Option<Vec<_>>>()
                            .filter(|axes| axes.len() == order.len())
                            .ok_or(DiagramError::NumeratorFragmentMismatch)?;
                        scoped.permuted(&axes)?
                    }
                } else {
                    translated
                }
            }
            None => FeynmanDiagram::fragment_numerator(&graph)?,
        };
        let mut diagram = FeynmanDiagram {
            model: self.model.clone(),
            id: DiagramId(0),
            name: self.name,
            graph,
            symmetry_factor: self.symmetry_factor,
            overall_factor: translate(&self.overall_factor)?,
            numerator,
            numerator_prefactor: translate_tensor(&self.numerator_prefactor)?,
            projector: translate_tensor(&self.projector)?,
            loop_momentum_basis: LoopMomentumBasis {
                tree_edges: vec![],
                loop_edges: vec![],
                external_edges: vec![],
                dependent_externals: vec![],
                edge_signatures: BTreeMap::new(),
            },
            cuts: self.cuts.clone(),
            topology_threshold_candidates: self.topology_threshold_candidates.clone(),
            spectator_cuts: self.spectator_cuts.clone(),
            validation: OnceLock::new(),
            routing_validation: OnceLock::new(),
        };
        if generated {
            let mut incoming = BTreeSet::new();
            let mut outgoing = BTreeSet::new();
            for (edge, (endpoints, _)) in self.edges.iter().enumerate() {
                for (vertex, endpoint) in [
                    (endpoints.source, DiagramEndpoint::Source),
                    (endpoints.target, DiagramEndpoint::Target),
                ] {
                    if let Some(external) =
                        vertex.and_then(|vertex| self.generation_externals.get(&vertex))
                    {
                        let half_edge = DiagramHalfEdge {
                            edge: EdgeId(edge),
                            endpoint,
                        };
                        match external.state {
                            ExternalState::Incoming => incoming.insert(half_edge),
                            ExternalState::Outgoing => outgoing.insert(half_edge),
                        };
                    }
                }
            }
            diagram.finalize_cut_indices(&half_edges, &incoming, &outgoing)?;
        }
        diagram = if let Some(basis) = self.loop_momentum_basis {
            if generated {
                let requested = basis
                    .loop_edges
                    .iter()
                    .map(|id| {
                        logical
                            .get(id)
                            .copied()
                            .map(EdgeId)
                            .ok_or(DiagramError::UnknownEdge {
                                edge: id.0,
                                edges: self.edges.len(),
                            })
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                diagram.with_loop_momentum_edges(&requested)?
            } else {
                basis.validate(&diagram)?;
                diagram.loop_momentum_basis = basis;
                diagram
            }
        } else if self.canonical_loop_momentum_basis {
            diagram.with_canonical_loop_momentum_basis()?
        } else {
            let basis = diagram
                .loop_momentum_bases_with_limit(1)?
                .into_iter()
                .next()
                .ok_or(DiagramError::MissingLoopMomentumBasis)?;
            diagram.loop_momentum_basis = basis;
            diagram
        };
        // Each branch above either constructs a routing from a spanning forest
        // or validates an imported routing against that same construction.
        let _ = diagram.routing_validation.set(());
        if generated {
            let ignored = diagram.initial_state_tree().0;
            let excluded = diagram
                .half_edges()
                .filter(|half_edge| {
                    ignored.includes(
                        &diagram
                            .half_edge_id(*half_edge)
                            .expect("existing half-edge"),
                    )
                })
                .collect::<BTreeSet<_>>();
            for candidate in &mut diagram.topology_threshold_candidates {
                // The loop-independent initial-state attachment tree belongs
                // to neither threshold side, as in GammaLoop finalization.
                candidate
                    .left
                    .retain(|half_edge| !excluded.contains(half_edge));
                candidate
                    .right
                    .retain(|half_edge| !excluded.contains(half_edge));
            }
        }
        let mut cuts = std::mem::take(&mut diagram.cuts);
        cuts.sort_by_cached_key(|cut| diagram.cut_order_key(&cut.cut));
        diagram.cuts = cuts;
        let mut thresholds = std::mem::take(&mut diagram.topology_threshold_candidates);
        thresholds.sort_by_cached_key(|candidate| diagram.cut_order_key(&candidate.cut));
        diagram.topology_threshold_candidates = thresholds;
        for spectator_cut in &mut diagram.spectator_cuts {
            spectator_cut.normalize();
        }
        diagram.spectator_cuts.sort();
        diagram.spectator_cuts.dedup();
        diagram.id = DiagramId::from_key(diagram.model.fingerprint(), &diagram.structural_key()?)?;
        let source_map = DiagramSourceMap {
            edges: (0..self.edges.len())
                .map(|source| EdgeId(logical[&EdgeId(source)]))
                .collect(),
            vertices: (0..self.vertices.len())
                .map(|source| {
                    vertices
                        .get(&VertexId(source))
                        .map(|target| VertexId(target.0))
                })
                .collect(),
        };
        Ok((diagram, source_map))
    }
}

impl FeynmanDiagram {
    pub(super) fn cut_order_key(&self, half_edges: &[DiagramHalfEdge]) -> OrientedCut {
        let mut left = self.graph.empty_subgraph::<SuBitGraph>();
        let mut right = self.graph.empty_subgraph::<SuBitGraph>();
        for half_edge in half_edges {
            if let Some(hedge) = self.half_edge_id(*half_edge) {
                left.add(hedge);
                right.add(self.graph.inv(hedge));
            }
        }
        OrientedCut { left, right }
    }

    fn finalize_cut_indices(
        &mut self,
        mapping: &BTreeMap<DiagramHalfEdge, Hedge>,
        incoming: &BTreeSet<DiagramHalfEdge>,
        outgoing: &BTreeSet<DiagramHalfEdge>,
    ) -> Result<(), DiagramError> {
        // Decide the process side before sewing: the two provisional external
        // edges become aliases, so their original membership is not recoverable
        // from the sewn half-edge sets. GammaLoop retains the incoming sink on
        // the physical left side and the positive external momentum frame.
        let requires_swap = |left: &[DiagramHalfEdge],
                             right: &[DiagramHalfEdge]|
         -> Result<bool, DiagramError> {
            let left = left.iter().copied().collect::<BTreeSet<_>>();
            let right = right.iter().copied().collect::<BTreeSet<_>>();
            match (incoming.is_subset(&left) && outgoing.is_subset(&right), incoming.is_subset(&right) && outgoing.is_subset(&left)) {
                (true, false) => Ok(false),
                (false, true) => Ok(true),
                _ => Err(DiagramError::Invariant { operation: "normalizing cut sides", message: "the provisional partition does not have an unambiguous incoming/outgoing side".into() }),
            }
        };
        let native = |half_edge: &DiagramHalfEdge| -> Result<DiagramHalfEdge, DiagramError> {
            let hedge = *mapping
                .get(half_edge)
                .ok_or_else(|| DiagramError::Invariant {
                    operation: "finalizing cut endpoints",
                    message: format!("unknown provisional endpoint {half_edge:?}"),
                })?;
            Ok(DiagramHalfEdge {
                edge: EdgeId(self.graph[&hedge].0),
                endpoint: if self.graph.flow(hedge) == Flow::Source {
                    DiagramEndpoint::Source
                } else {
                    DiagramEndpoint::Target
                },
            })
        };
        let initial_left = self
            .graph
            .iter_edges()
            .filter_map(|(pair, id, edge)| {
                (edge.data.external.is_some() && pair.is_paired()).then_some(DiagramHalfEdge {
                    edge: EdgeId(id.0),
                    endpoint: DiagramEndpoint::Target,
                })
            })
            .collect::<BTreeSet<_>>();
        let initial_right = initial_left
            .iter()
            .map(|h| DiagramHalfEdge {
                edge: h.edge,
                endpoint: DiagramEndpoint::Source,
            })
            .collect::<BTreeSet<_>>();
        for cut in &mut self.cuts {
            // GammaLoop's physical left side contains the sewn incoming endpoint.
            let reversed = requires_swap(&cut.left.half_edges, &cut.right.half_edges)?;
            let mut left = cut
                .left
                .half_edges
                .iter()
                .map(native)
                .collect::<Result<BTreeSet<_>, _>>()?;
            let mut right = cut
                .right
                .half_edges
                .iter()
                .map(native)
                .collect::<Result<BTreeSet<_>, _>>()?;
            if reversed {
                std::mem::swap(&mut left, &mut right);
                std::mem::swap(
                    &mut cut.left.coupling_orders,
                    &mut cut.right.coupling_orders,
                );
                std::mem::swap(&mut cut.left.loop_count, &mut cut.right.loop_count);
            }
            cut.cut = cut
                .cut
                .iter()
                .map(native)
                .collect::<Result<Vec<_>, _>>()?
                .into_iter()
                .map(|mut h| {
                    if reversed {
                        h.endpoint = match h.endpoint {
                            DiagramEndpoint::Source => DiagramEndpoint::Target,
                            DiagramEndpoint::Target => DiagramEndpoint::Source,
                        };
                    }
                    h
                })
                .collect();
            cut.left.half_edges = left.difference(&initial_right).copied().collect();
            cut.right.half_edges = right.difference(&initial_left).copied().collect();
            cut.cut.sort();
            cut.cut.dedup();
        }
        for candidate in &mut self.topology_threshold_candidates {
            let reversed = requires_swap(&candidate.left, &candidate.right)?;
            let mut left = candidate
                .left
                .iter()
                .map(native)
                .collect::<Result<BTreeSet<_>, _>>()?;
            let mut right = candidate
                .right
                .iter()
                .map(native)
                .collect::<Result<BTreeSet<_>, _>>()?;
            if reversed {
                std::mem::swap(&mut left, &mut right);
            }
            candidate.cut = candidate
                .cut
                .iter()
                .map(native)
                .collect::<Result<Vec<_>, _>>()?
                .into_iter()
                .map(|mut h| {
                    if reversed {
                        h.endpoint = match h.endpoint {
                            DiagramEndpoint::Source => DiagramEndpoint::Target,
                            DiagramEndpoint::Target => DiagramEndpoint::Source,
                        };
                    }
                    h
                })
                .filter(|h| !initial_right.contains(h) && !initial_left.contains(h))
                .collect();
            candidate.left = left.difference(&initial_right).copied().collect();
            candidate.right = right.difference(&initial_left).copied().collect();
            candidate.cut.sort();
            candidate.cut.dedup();
        }
        // Generation records the crossed internal half-edges of a spectator cut
        // in the provisional frame, oriented from the side holding the incoming
        // legs; spectators are named by connection and need no transport.
        for spectator_cut in &mut self.spectator_cuts {
            spectator_cut.cut = spectator_cut
                .cut
                .iter()
                .map(native)
                .collect::<Result<Vec<_>, _>>()?;
        }
        self.cuts.sort();
        self.cuts.dedup();
        self.topology_threshold_candidates.sort();
        self.topology_threshold_candidates.dedup();
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use feynkit_model::Model;
    use idenso::{CookMode, CookSettings};
    use spenso::structure::representation::{Minkowski, RepName};
    use symbolica::atom::AtomCore;
    use symbolica::{function, symbol};

    fn test_builder(name: &str) -> FeynmanDiagramBuilder {
        let model = Model::qcd();
        let particle = model.particle_id("g").unwrap();
        let rule = model.vertex_rule_id_at(0).unwrap();
        let mut builder = FeynmanDiagram::builder(model, name);
        let external = builder.add_generation_external("in", 0, ExternalState::Incoming, 0);
        let vertex = builder.add_vertex(DiagramVertex::interaction("vertex", rule));
        builder
            .add_edge(vertex, vertex, DiagramEdge::new(particle, false))
            .unwrap();
        builder
            .add_edge(external, vertex, DiagramEdge::new(particle, false))
            .unwrap();
        builder
    }

    #[test]
    fn finalization_rejects_reversible_dimension_rewrites_that_disagree_with_interface() {
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let raw_dim = function!(
            symbol!("feynkit_graph::test_reversible_dim"),
            function!(symbols::hedge_index(), 0, 1)
        );
        let cooked_dim = cooking
            .cook_function(raw_dim.as_fun_view().unwrap())
            .unwrap();
        let dim_symbol = cooked_dim.as_var_view().unwrap().get_symbol();
        let slot =
            Minkowski {}
                .new_rep(dim_symbol)
                .to_symbolic([function!(symbols::hedge_index(), 0, 1)]);
        let numerator = function!(symbols::momentum(), 0, slot);
        let admitted = NumeratorInterface::admit(numerator, None).unwrap();
        assert!(
            NumeratorInterface::source_labels(&admitted)
                .unwrap()
                .has_symbolic_dimension()
        );
        let builder = test_builder("reversible-symbolic-dim");
        let error = builder.numerator(admitted).build().unwrap_err();
        assert!(
            matches!(error, DiagramError::Tensor(_)),
            "expected tensor interface mismatch error, got {error:?}"
        );
    }

    #[test]
    fn finalization_remaps_nested_half_edges_inside_compound_decoded_labels() {
        let rep = Minkowski {}.new_rep(4);
        // Case 1: carrier enclosing a nested index head (cross-pass).
        let cross_pass_label = function!(
            symbols::epsilon(),
            0,
            rep.to_symbolic([function!(symbols::hedge_index(), 0, 1)])
        );
        // Case 2: two index heads nested in the same pass.
        let same_pass_label = function!(
            symbols::edge_index(),
            0,
            function!(symbols::hedge_index(), 0, 1)
        );
        for (name, label, same_pass) in [
            ("compound-cross-pass-label", cross_pass_label, false),
            ("compound-same-pass-label", same_pass_label, true),
        ] {
            let builder = test_builder(name);
            let numerator = function!(symbols::momentum(), 0, rep.to_symbolic([label]));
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
            let expected_label = if same_pass {
                function!(
                    symbols::edge_index(),
                    edge.0 as i64,
                    function!(symbols::hedge_index(), hedge.0 as i64, 1)
                )
            } else {
                function!(
                    symbols::epsilon(),
                    edge.0 as i64,
                    rep.to_symbolic([function!(symbols::hedge_index(), hedge.0 as i64, 1)])
                )
            };
            let expected = function!(
                symbols::momentum(),
                edge.0 as i64,
                rep.to_symbolic([expected_label])
            );
            assert_eq!(NumeratorInterface::export(diagram.numerator()).0, expected);
        }
    }
}
