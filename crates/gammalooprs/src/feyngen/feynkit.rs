//! GammaLoop runtime enrichment for canonical FeynKit generation.
//!
//! FeynKit owns the complete deterministic physics pipeline. GammaLoop only
//! attaches its downstream runtime caches to finalized FeynKit diagrams.

use std::sync::Arc;

use feynkit_generator::{BuiltDiagramSet, GenerationControl, GenerationReport, Run};
use feynkit_graph::FeynmanDiagram;
use thiserror::Error;
use tracing::warn;

use super::FeynGenError;
use crate::graph::{Graph, GroupId};
use crate::model::Model;
use crate::processes::ProcessDefinition;
use crate::settings::GlobalSettings;

/// Errors raised while enriching canonical FeynKit diagrams for GammaLoop.
#[derive(Debug, Error)]
pub enum FeynkitRuntimeError {
    #[error("generation interrupted by user")]
    Interrupted,
    #[error(transparent)]
    Generation(#[from] feynkit_generator::GenerationError),
    #[error("failed to convert FeynKit diagram '{diagram}' into a GammaLoop graph: {source}")]
    GraphConversion {
        diagram: String,
        #[source]
        source: color_eyre::Report,
    },
}

/// Downstream GammaLoop behavior for the canonical FeynKit diagram type.
///
/// This is intentionally an extension trait: GammaLoop does not wrap or
/// duplicate FeynKit's graph representation.
pub trait FeynmanDiagramGammaLoopExt {
    fn to_gamma_loop_graph(
        &self,
        group_id: Option<GroupId>,
        is_group_master: bool,
    ) -> Result<Graph, FeynkitRuntimeError>;
}

impl FeynmanDiagramGammaLoopExt for FeynmanDiagram {
    fn to_gamma_loop_graph(
        &self,
        group_id: Option<GroupId>,
        is_group_master: bool,
    ) -> Result<Graph, FeynkitRuntimeError> {
        Graph::from_feynkit(self, group_id, is_group_master).map_err(|source| {
            FeynkitRuntimeError::GraphConversion {
                diagram: self.name().unwrap_or("<unnamed>").to_owned(),
                source,
            }
        })
    }
}

/// Atomic GammaLoop enrichment for a canonical collapsed generation result.
pub trait BuiltDiagramSetGammaLoopExt {
    fn to_gamma_loop_graphs(&self) -> Result<Vec<Graph>, FeynkitRuntimeError>;
}

impl BuiltDiagramSetGammaLoopExt for BuiltDiagramSet {
    fn to_gamma_loop_graphs(&self) -> Result<Vec<Graph>, FeynkitRuntimeError> {
        self.validate_groups()?;
        let mut group_ids = vec![None; self.diagrams().len()];
        for (group_index, group) in self.groups().iter().enumerate() {
            group_ids[group.master] = Some(GroupId(group_index));
        }
        self.diagrams()
            .iter()
            .enumerate()
            .map(|(index, diagram)| diagram.to_gamma_loop_graph(group_ids[index], true))
            .collect()
    }
}

impl ProcessDefinition {
    /// Run canonical FeynKit generation and attach GammaLoop runtime caches.
    #[tracing::instrument(skip_all)]
    pub fn generate_with_report(
        &self,
        model: &Model,
        settings: &GlobalSettings,
    ) -> Result<(Vec<Graph>, GenerationReport), FeynkitRuntimeError> {
        // Refuse an uncertifiable grouping before generating the diagrams it would group.
        self.grouping.validate_sample_count()?;
        if let Some(warning) = self.grouping.single_sample_warning() {
            warn!("{warning}");
        }
        let result = (|| {
            let run = Run::default()
                .threads(settings.n_cores.feyngen)
                .cancellation_check(crate::is_interrupt_requested)
                .progress(|_| {
                    if crate::is_interrupt_requested() {
                        GenerationControl::Cancel
                    } else {
                        GenerationControl::Continue
                    }
                });
            let generated = self
                .request
                .generate(Arc::new(model.clone()), &run)?
                .route(&self.numerators, &run)?
                // The global force_cuts setting selects Cutkosky cuts only when integrands are
                // built; generated diagrams keep their complete cut inventories.
                .select(&self.selection, &run)?
                .numerators(&run)?
                .group(&self.grouping, &run)?;
            if !generated.report().completed || crate::is_interrupt_requested() {
                return Err(FeynkitRuntimeError::Interrupted);
            }
            if let Some(omitted) = &generated.report().omitted_counterterms {
                warn!("{omitted}");
            }
            let graphs = generated.to_gamma_loop_graphs()?;
            Ok((graphs, generated.report().clone()))
        })();
        crate::clear_interrupt_request();
        result
    }

    /// Generate GammaLoop runtime graphs through the canonical FeynKit engine.
    pub fn generate(
        &self,
        model: &Model,
        settings: &GlobalSettings,
    ) -> Result<Vec<Graph>, FeynGenError> {
        self.generate_with_report(model, settings)
            .map(|(graphs, _)| graphs)
            .map_err(Into::into)
    }
}

#[cfg(test)]
mod tests {
    use feynkit_generator::{
        Cuts, Loops, Naming, NumeratorOptions, Orders, Process, Request, TopologyRules,
    };
    use feynkit_graph::{
        DiagramCut, DiagramCutSide, DiagramEdge, DiagramEndpoint, DiagramHalfEdge, DiagramVertex,
        EdgeId, ExternalLeg, ExternalState, FeynmanDiagram, LoopMomentumBasis, NumeratorInterface,
        VertexSlot,
    };
    use linnet::half_edge::involution::{EdgeIndex, Flow, Hedge, HedgePair, Orientation};
    use linnet::half_edge::subgraph::{Inclusion, SuBitGraph, SubGraphLike, SubSetLike, SubSetOps};
    use serde_json::{Value, json};
    use symbolica::atom::{Atom, AtomCore};
    use symbolica::parser::ParseSettings;

    use super::*;
    use crate::graph::LMBext;
    use crate::momentum::SignOrZero;
    use crate::momentum::sample::ExternalIndex;
    use crate::numerator::aind::NewAind;
    use crate::processes::{CrossSectionGraph, ProcessDefinition};
    use crate::settings::global::GenerationSettings;
    use crate::uv::UltravioletGraph;

    fn atom(expression: &str) -> Atom {
        Atom::parse(expression, "feynkit_runtime_test", ParseSettings::default()).unwrap()
    }

    fn model() -> Arc<Model> {
        Arc::new(
            Model::from_json(
                r#"{
                    "name":"direct_runtime",
                    "restriction":null,
                    "orders":[],
                    "parameters":[
                        {"name":"ZERO","lhablock":null,"lhacode":null,"nature":"internal","parameter_type":"real","value":[0.0,0.0],"expression":null}
                    ],
                    "particles":[
                        {"pdg_code":25,"name":"phi","antiname":"phi","spin":1,"color":1,"mass":"ZERO","width":"ZERO","texname":"phi","antitexname":"phi","charge":0.0,"ghost_number":0,"lepton_number":0,"y_charge":0}
                    ],
                    "propagators":[
                        {"name":"phi_prop","particle":"phi","numerator":"model_edge_rule","denominator":"P^2"}
                    ],
                    "lorentz_structures":[
                        {"name":"L","spins":[1,1,1],"structure":"model_vertex_rule"}
                    ],
                    "couplings":[
                        {"name":"GC","expression":"model_coupling","orders":[],"value":null}
                    ],
                    "vertex_rules":[
                        {"name":"V","particles":["phi","phi","phi"],"color_structures":["1"],"lorentz_structures":["L"],"couplings":[["GC"]]}
                    ],
                    "functions":[],
                    "form_factors":[]
                }"#,
            )
            .unwrap(),
        )
    }

    fn diagram(model: &Arc<Model>, basis: Option<LoopMomentumBasis>) -> FeynmanDiagram {
        diagram_with_vertex_dummy(model, basis, false)
    }

    fn diagram_with_vertex_dummy(
        model: &Arc<Model>,
        basis: Option<LoopMomentumBasis>,
        vertex_dummy: bool,
    ) -> FeynmanDiagram {
        let particle = model.particle_id("phi").unwrap();
        let interaction = model.vertex_rule_id("V").unwrap();
        let left_numerator = if vertex_dummy {
            atom("gammalooprs::vertex(0,0)")
        } else {
            atom("kept_vertex_fragment")
        };
        let numerator = if vertex_dummy {
            atom("gammalooprs::vertex(0,0)*kept_vertex_fragment*kept_edge_fragment^2")
        } else {
            atom("kept_vertex_fragment^2*kept_edge_fragment^2")
        };
        let mut builder = FeynmanDiagram::builder(Arc::clone(model), "direct")
            .symmetry_factor(7)
            .overall_factor(atom("kept_overall"))
            .numerator(NumeratorInterface::admit(numerator, None).unwrap())
            .numerator_prefactor(NumeratorInterface::admit(atom("kept_prefactor"), None).unwrap())
            .projector(NumeratorInterface::admit(atom("kept_projector"), None).unwrap());
        let left = builder.add_vertex(DiagramVertex {
            numerator: NumeratorInterface::admit(left_numerator, None)
                .unwrap()
                .into(),
            ..DiagramVertex::interaction("left", interaction)
        });
        let right = builder.add_vertex(DiagramVertex {
            numerator: NumeratorInterface::admit(atom("kept_vertex_fragment"), None)
                .unwrap()
                .into(),
            ..DiagramVertex::interaction("right", interaction)
        });
        builder
            .add_generation_external(
                left,
                Flow::Sink,
                DiagramEdge::new(particle, false),
                VertexSlot(0),
                leg("incoming", 0, ExternalState::Incoming, 0),
            )
            .unwrap();
        for _ in 0..2 {
            let mut edge = DiagramEdge::new(particle, false);
            edge.numerator = NumeratorInterface::admit(atom("kept_edge_fragment"), None)
                .unwrap()
                .into();
            builder.add_edge(left, right, edge).unwrap();
        }
        builder
            .add_generation_external(
                right,
                Flow::Source,
                DiagramEdge::new(particle, false),
                VertexSlot(2),
                leg("outgoing", 1, ExternalState::Outgoing, 1),
            )
            .unwrap();
        let diagram = builder.build().unwrap();
        if let Some(basis) = basis {
            diagram.with_loop_momentum_edges(&basis.loop_edges).unwrap()
        } else {
            diagram
        }
    }

    fn leg(name: &str, index: usize, state: ExternalState, connection: usize) -> ExternalLeg {
        ExternalLeg {
            name: name.to_owned(),
            index,
            state,
            connection,
        }
    }

    fn legacy_order_bubble(model: &Arc<Model>, basis: Option<LoopMomentumBasis>) -> FeynmanDiagram {
        let particle = model.particle_id("phi").unwrap();
        let interaction = model.vertex_rule_id("V").unwrap();
        let mut builder = FeynmanDiagram::builder(Arc::clone(model), "legacy_order_bubble")
            .numerator(NumeratorInterface::admit(atom("kept_vertex_fragment^4"), None).unwrap());
        let interaction_vertex = |name| DiagramVertex {
            numerator: NumeratorInterface::admit(atom("kept_vertex_fragment"), None)
                .unwrap()
                .into(),
            ..DiagramVertex::interaction(name, interaction)
        };
        let first = builder.add_vertex(interaction_vertex("first"));
        let second = builder.add_vertex(interaction_vertex("second"));
        let third = builder.add_vertex(interaction_vertex("third"));
        let fourth = builder.add_vertex(interaction_vertex("fourth"));
        builder
            .add_generation_external(
                first,
                Flow::Sink,
                DiagramEdge::new(particle, false),
                VertexSlot(0),
                leg("incoming", 0, ExternalState::Incoming, 0),
            )
            .unwrap();
        for (expected, source, target) in [
            (1, first, second),
            (2, second, third),
            (3, second, third),
            (4, third, fourth),
            (5, first, fourth),
        ] {
            assert_eq!(
                builder
                    .add_edge(source, target, DiagramEdge::new(particle, false))
                    .unwrap(),
                EdgeId(expected)
            );
        }
        builder
            .add_generation_external(
                fourth,
                Flow::Source,
                DiagramEdge::new(particle, false),
                VertexSlot(2),
                leg("outgoing", 1, ExternalState::Outgoing, 0),
            )
            .unwrap();
        let diagram = builder.build().unwrap();
        let diagram = if let Some(basis) = basis {
            diagram.with_loop_momentum_edges(&basis.loop_edges).unwrap()
        } else {
            diagram
        };
        let half_edge = |edge, endpoint| DiagramHalfEdge {
            edge: EdgeId(edge),
            endpoint,
        };
        let left = vec![
            half_edge(0, DiagramEndpoint::Target),
            half_edge(1, DiagramEndpoint::Source),
            half_edge(5, DiagramEndpoint::Source),
        ];
        let right = (0..6)
            .flat_map(|edge| {
                [
                    half_edge(edge, DiagramEndpoint::Source),
                    half_edge(edge, DiagramEndpoint::Target),
                ]
            })
            .filter(|half_edge| !left.contains(half_edge))
            .collect::<Vec<_>>();
        diagram
            .with_cut_partitions(vec![(left.clone(), right.clone())])
            .unwrap()
            .with_topology_threshold_partitions(vec![(left, right)])
            .unwrap()
    }

    fn two_connection_cross_section(model: &Arc<Model>) -> FeynmanDiagram {
        let particle = model.particle_id("phi").unwrap();
        let interaction = model.vertex_rule_id("V").unwrap();
        let mut builder = FeynmanDiagram::builder(Arc::clone(model), "two_connections");
        let internal = (0..4)
            .map(|index| {
                builder.add_vertex(DiagramVertex::interaction(format!("v{index}"), interaction))
            })
            .collect::<Vec<_>>();
        let scalar = || DiagramEdge::new(particle, false);

        // The second incoming edge points from its interaction vertex toward
        // the incoming external vertex. The sewing bridge must nevertheless
        // expose that connection as +P1 in the runtime coordinate frame.
        for (vertex, flow, leg) in [
            (
                0,
                Flow::Sink,
                leg("incoming_0", 0, ExternalState::Incoming, 0),
            ),
            (
                1,
                Flow::Source,
                leg("incoming_1", 1, ExternalState::Incoming, 1),
            ),
            (
                2,
                Flow::Source,
                leg("outgoing_0", 2, ExternalState::Outgoing, 0),
            ),
            (
                3,
                Flow::Source,
                leg("outgoing_1", 3, ExternalState::Outgoing, 1),
            ),
        ] {
            builder
                .add_generation_external(internal[vertex], flow, scalar(), VertexSlot(0), leg)
                .unwrap();
        }
        builder
            .add_edge(internal[0], internal[1], scalar())
            .unwrap();
        builder
            .add_edge(internal[1], internal[2], scalar())
            .unwrap();
        builder
            .add_edge(internal[2], internal[3], scalar())
            .unwrap();
        builder
            .add_edge(internal[3], internal[0], scalar())
            .unwrap();

        let half_edge = |edge, endpoint| DiagramHalfEdge {
            edge: EdgeId(edge),
            endpoint,
        };
        let left = vec![
            half_edge(0, DiagramEndpoint::Source),
            half_edge(0, DiagramEndpoint::Target),
            half_edge(1, DiagramEndpoint::Source),
            half_edge(1, DiagramEndpoint::Target),
            half_edge(4, DiagramEndpoint::Source),
            half_edge(4, DiagramEndpoint::Target),
            half_edge(5, DiagramEndpoint::Source),
            half_edge(7, DiagramEndpoint::Target),
        ];
        let right = (0..8)
            .flat_map(|edge| {
                [
                    half_edge(edge, DiagramEndpoint::Source),
                    half_edge(edge, DiagramEndpoint::Target),
                ]
            })
            .filter(|half_edge| !left.contains(half_edge))
            .collect::<Vec<_>>();
        let side = |half_edges| DiagramCutSide {
            half_edges,
            coupling_orders: Default::default(),
            loop_count: 0,
        };
        builder
            .cuts(vec![DiagramCut {
                cut: vec![
                    half_edge(5, DiagramEndpoint::Source),
                    half_edge(7, DiagramEndpoint::Target),
                ],
                left: side(left),
                right: side(right),
            }])
            .build()
            .unwrap()
    }

    #[test]
    fn direct_conversion_rejects_anonymous_projector_ports() {
        use idenso::tensor::SymbolicTensor;
        use spenso::structure::partial::{
            OpenPortId, PartialIndex, PartialStructure, PartialStructureExt,
        };
        use spenso::structure::representation::{Minkowski, RepName};
        let model = model();
        let rep = Minkowski {}.new_rep(4).to_lib();
        let zero = SymbolicTensor::from_declared_parts(
            Atom::Zero,
            PartialStructure::from_logical_slots([
                rep.slot(PartialIndex::Open(OpenPortId(0))),
                rep.slot(PartialIndex::Open(OpenPortId(1))),
            ]),
        )
        .unwrap();
        let diagram = diagram(&model, None).with_projector(zero);
        assert_eq!(diagram.projector().rank(), 2);
        let error = diagram
            .to_gamma_loop_graph(None, true)
            .err()
            .expect("GammaLoop must not assign indices to a finalized projector");
        assert!(
            format!("{error:?}").contains("requires an explicit index"),
            "{error:?}"
        );
    }

    #[test]
    fn direct_conversion_preserves_finalized_physics_and_routing() {
        let model = model();
        let draft = diagram(&model, None);
        let basis = draft
            .loop_momentum_bases()
            .unwrap()
            .into_iter()
            .find(|basis| basis.loop_edges == vec![EdgeId(2)])
            .expect("the bubble topology exposes edge 2 as a loop basis");
        let selected_loop_edge = basis.loop_edges[0];
        let diagram = diagram(&model, Some(basis));

        let runtime = diagram.to_gamma_loop_graph(None, true).unwrap();

        assert_eq!(diagram.symmetry_factor(), 7);
        assert_eq!(runtime.overall_factor, atom("kept_overall"));
        assert_eq!(
            runtime.global_prefactor.num.expression(),
            &atom("kept_prefactor")
        );
        assert_eq!(
            runtime.global_prefactor.projector.expression(),
            &atom("kept_projector")
        );
        assert!(runtime.underlying.iter_nodes().any(|(_, _, vertex)| {
            crate::graph::parse::NumeratorInterface::export(&vertex.num.value).0
                == atom("kept_vertex_fragment")
        }));
        assert!(runtime.underlying.iter_edges().any(|(_, _, edge)| {
            crate::graph::parse::NumeratorInterface::export(&edge.data.num.value).0
                == atom("kept_edge_fragment")
        }));
        assert_eq!(
            runtime
                .numerator(&runtime.full_filter(), &runtime.empty_subgraph())
                .unwrap()
                .get_single_atom()
                .unwrap()
                .expand(),
            NumeratorInterface::export(diagram.numerator().unwrap())
                .0
                .expand()
        );

        let routed_edge = runtime
            .edge_name_to_index(&format!("e{}", selected_loop_edge.0))
            .unwrap();
        assert_eq!(
            runtime
                .loop_momentum_basis
                .loop_edges
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![routed_edge]
        );
    }

    #[test]
    fn direct_conversion_preserves_legacy_hedges_and_stable_edge_ids_separately() {
        let model = model();
        let draft = legacy_order_bubble(&model, None);
        let basis = draft
            .loop_momentum_bases()
            .unwrap()
            .into_iter()
            .find(|basis| basis.loop_edges == vec![EdgeId(1), EdgeId(2)])
            .expect("the two-loop bubble exposes the requested legacy basis");
        let runtime = legacy_order_bubble(&model, Some(basis))
            .to_gamma_loop_graph(None, true)
            .unwrap();

        for edge in 0..6 {
            assert_eq!(
                runtime.edge_name_to_index(&format!("e{edge}")).unwrap(),
                EdgeIndex(edge),
                "logical EdgeIndex must remain the stable FeynKit edge ID"
            );
        }
        let expected_pairs = [
            HedgePair::Paired {
                source: Hedge(11),
                sink: Hedge(0),
            },
            HedgePair::Paired {
                source: Hedge(1),
                sink: Hedge(2),
            },
            HedgePair::Paired {
                source: Hedge(5),
                sink: Hedge(6),
            },
            HedgePair::Paired {
                source: Hedge(7),
                sink: Hedge(8),
            },
            HedgePair::Paired {
                source: Hedge(9),
                sink: Hedge(10),
            },
            HedgePair::Paired {
                source: Hedge(3),
                sink: Hedge(4),
            },
        ];
        for (edge, expected) in expected_pairs.into_iter().enumerate() {
            assert_eq!(runtime.underlying[&EdgeIndex(edge)].1, expected);
        }
        assert_eq!(
            runtime
                .loop_momentum_basis
                .tree
                .included_iter()
                .collect::<Vec<_>>(),
            [3, 4, 7, 8, 9, 10].map(Hedge).to_vec()
        );
        assert_eq!(
            runtime
                .loop_momentum_basis
                .loop_edges
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![EdgeIndex(1), EdgeIndex(2)]
        );

        // Cross-section channel lookup keys each generated LMB by its sorted
        // loop-edge set but preserves the first basis's internal loop order.
        // The legacy topology order must therefore keep channel {e3, e5} in
        // coordinates (e5, e3), not (e3, e5).
        let full_filter = runtime.full_filter();
        let cut_graph = full_filter.subtract(&runtime.initial_state_cut.right);
        let externals: SuBitGraph = runtime.empty_subgraph();
        let channel_lmb = runtime
            .all_spanning_forests_of(&cut_graph)
            .into_iter()
            .map(|forest| {
                let mut lmb = runtime
                    .lmb_impl(&full_filter, &forest, externals.clone())
                    .unwrap();
                let mut external_loop_edges = lmb
                    .loop_edges
                    .iter()
                    .copied()
                    .filter(|edge| runtime.initial_state_cut.intersects(&runtime[edge].1))
                    .collect::<Vec<_>>();
                external_loop_edges.sort();
                for edge in external_loop_edges {
                    let loop_index = lmb.edge_signatures[edge]
                        .internal
                        .iter_enumerated()
                        .find_map(|(loop_index, sign)| {
                            (*sign != crate::momentum::SignOrZero::Zero).then_some(loop_index)
                        })
                        .expect("an initial-state basis edge carries one loop coordinate");
                    lmb.put_loop_to_ext(loop_index);
                }
                runtime.canonicalize_lmb_external_order(&mut lmb);
                lmb
            })
            .find(|lmb| {
                let mut loop_edges = lmb.loop_edges.iter().copied().collect::<Vec<_>>();
                loop_edges.sort();
                loop_edges == vec![EdgeIndex(3), EdgeIndex(5)]
            })
            .expect("the bubble exposes the legacy {e3, e5} channel");
        assert_eq!(channel_lmb.loop_edges.raw, vec![EdgeIndex(5), EdgeIndex(3)]);
    }

    #[test]
    fn sewn_initial_state_routing_uses_positive_external_momenta() {
        let model = model();
        let runtime = two_connection_cross_section(&model)
            .to_gamma_loop_graph(None, true)
            .unwrap();

        assert_eq!(
            runtime.loop_momentum_basis.ext_edges.raw,
            vec![EdgeIndex(0), EdgeIndex(1)]
        );
        assert_eq!(
            runtime.loop_momentum_basis.edge_signatures[EdgeIndex(0)]
                .external
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![SignOrZero::Plus, SignOrZero::Zero]
        );
        assert_eq!(
            runtime.loop_momentum_basis.edge_signatures[EdgeIndex(1)]
                .external
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![SignOrZero::Zero, SignOrZero::Plus]
        );

        let node = |name: &str| {
            runtime
                .underlying
                .iter_nodes()
                .find(|(_, _, vertex)| vertex.name.value == name)
                .map(|(node, _, _)| node)
                .unwrap_or_else(|| panic!("missing runtime vertex {name}"))
        };
        for (edge, incoming, outgoing) in [
            (EdgeIndex(0), node("v0"), node("v2")),
            (EdgeIndex(1), node("v1"), node("v3")),
        ] {
            let HedgePair::Paired { source, sink } = runtime.underlying[&edge].1 else {
                panic!("sewn connection {edge} is not paired");
            };
            // Canonical initial-state connections point out of the RHS into the LHS.
            assert_eq!(runtime.underlying.node_id(source), outgoing);
            assert_eq!(runtime.underlying.node_id(sink), incoming);
        }
    }

    #[test]
    fn direct_conversion_translates_vertex_dummy_by_typed_vertex_identity() {
        let model = model();
        let diagram = diagram_with_vertex_dummy(&model, None, true);
        let runtime = diagram.to_gamma_loop_graph(None, true).unwrap();

        let (left_node, _, left) = runtime
            .underlying
            .iter_nodes()
            .find(|(_, _, vertex)| vertex.name.value == "left")
            .expect("the left FeynKit vertex must survive runtime enrichment");
        assert_eq!(
            crate::graph::parse::NumeratorInterface::export(&left.num.value).0,
            Atom::from(left_node.aind(0))
        );
    }

    #[test]
    fn direct_conversion_rejects_inconsistent_diagram_numerator() {
        let model = model();
        let diagram = diagram(&model, None);
        let mut builder = feynkit_graph::FeynmanDiagramBuilder::new(
            Arc::clone(&model),
            diagram.name().map(str::to_owned),
        )
        .symmetry_factor(diagram.symmetry_factor())
        .overall_factor(diagram.overall_factor().clone())
        .numerator(NumeratorInterface::admit(atom("different_numerator"), None).unwrap())
        .numerator_prefactor(diagram.numerator_prefactor().clone())
        .projector(diagram.projector().clone())
        .loop_momentum_basis(diagram.loop_momentum_basis().clone())
        .cuts(diagram.cuts().to_vec());
        for (_, vertex) in diagram.vertices() {
            builder.add_vertex(vertex.clone());
        }
        for (_, endpoints, edge) in diagram.edges() {
            builder
                .add_edge_with_slots(
                    endpoints.source,
                    endpoints.target,
                    edge.clone(),
                    edge.source_slot(),
                    edge.target_slot(),
                )
                .unwrap();
        }
        let inconsistent = builder.build().unwrap();
        let error = match inconsistent.to_gamma_loop_graph(None, true) {
            Ok(_) => panic!("an inconsistent numerator must be rejected"),
            Err(error) => error,
        };
        let FeynkitRuntimeError::GraphConversion { source, .. } = error else {
            panic!("unexpected conversion error variant: {error}");
        };
        let message = format!("{source:?}");
        assert!(
            message.contains("diagram-wide numerator differs"),
            "unexpected conversion error: {message}"
        );
    }

    /// The entry of the report decides whether there is a warning, and is its text.
    #[test]
    fn the_report_names_the_counterterms_left_out() {
        let mut file: Value = serde_json::from_str(&model().to_json().unwrap()).unwrap();
        file["schema_version"] = json!(2);
        // Version 2 has no undeclared names.
        file["lorentz_structures"][0]["structure"] = json!("1");
        file["couplings"][0]["expression"] = json!("1");
        file["orders"] = json!([
            {"name": "CT", "expansion_order": 99, "hierarchy": 1, "kind": "loop_counterterm"}
        ]);
        let mut coupling = file["couplings"][0].clone();
        coupling["name"] = json!("GC_CT");
        coupling["orders"] = json!([["CT", 1]]);
        file["couplings"].as_array_mut().unwrap().push(coupling);
        let mut rule = file["vertex_rules"][0].clone();
        rule["name"] = json!("V_CT");
        rule["couplings"] = json!([["GC_CT"]]);
        rule["role"] = json!("ct_finite");
        rule["loop_order"] = json!(1);
        file["vertex_rules"].as_array_mut().unwrap().push(rule);
        let model = Model::from_json(&file.to_string()).unwrap();

        let process = Process::new(["phi"], ["phi", "phi"]);
        let request = Request::amplitude(process, Loops::total(0..=0));
        for (orders, omitted) in [
            (Orders::new(), Some(vec!["V_CT".to_owned()])),
            (Orders::new().exact("CT", 0), None),
            (Orders::new().exact("CT", 1), None),
        ] {
            let definition = ProcessDefinition::new(request.clone().with_orders(orders));
            let (graphs, report) = definition
                .generate_with_report(&model, &GlobalSettings::default())
                .unwrap();
            assert_eq!(graphs.len(), 1);
            let found = report.omitted_counterterms.map(|omitted| omitted.rules);
            assert_eq!(found, omitted);
        }
    }

    #[test]
    fn canonical_cross_section_generation_survives_runtime_enrichment_and_consumption() {
        let model = model();
        let process = Process::new(["phi"], ["phi", "phi"]);
        let request = Request::cross_section(process, Loops::forward(1..=1))
            .with_topology(
                TopologyRules::default()
                    .with_self_loops(false)
                    .with_max_vertices(2),
            )
            .with_cuts(Cuts::default().with_blobs(1..=1).with_spectators(0..=0));
        let numerators = NumeratorOptions::default().with_naming(Naming::prefix("D"));
        let run = Run::default().threads(1);
        let generated = request
            .generate(Arc::clone(&model), &run)
            .unwrap()
            .build(&numerators, &run)
            .unwrap();

        assert!(generated.report().completed);
        assert!(!generated.diagrams().is_empty());
        assert!(
            generated
                .diagrams()
                .iter()
                .all(|diagram| !diagram.cuts().is_empty())
        );
        assert!(
            generated
                .diagrams()
                .iter()
                .all(|diagram| !diagram.topology_threshold_candidates().is_empty())
        );

        let runtime_graphs = generated.to_gamma_loop_graphs().unwrap();
        assert_eq!(runtime_graphs.len(), generated.diagrams().len());
        let mut process_definition = ProcessDefinition::new(request);
        process_definition.numerators = numerators;
        process_definition.folder_name = "canonical_cross_section_bridge".into();
        let settings = GenerationSettings::default();

        for (diagram, runtime) in generated.diagrams().iter().zip(runtime_graphs) {
            assert_eq!(runtime.finalized_cuts.len(), diagram.cuts().len());
            assert_eq!(
                runtime.finalized_topology_threshold_candidates.len(),
                diagram.topology_threshold_candidates().len()
            );

            let connections = diagram
                .edges()
                .filter_map(|(_, _, edge)| edge.external.as_ref())
                .map(|external| external.connection)
                .collect::<std::collections::BTreeSet<_>>();
            assert_eq!(
                runtime.loop_momentum_basis.ext_edges.len(),
                connections.len()
            );
            assert_eq!(
                runtime.initial_state_cut.left.n_included(),
                connections.len()
            );
            for connection in connections {
                let runtime_external =
                    runtime.loop_momentum_basis.ext_edges[ExternalIndex(connection)];
                assert!(
                    runtime
                        .initial_state_cut
                        .as_subgraph()
                        .includes(&runtime.underlying[&runtime_external].1)
                );
            }

            assert!(
                runtime
                    .finalized_cuts
                    .windows(2)
                    .all(|cuts| cuts[0].cut <= cuts[1].cut),
                "runtime cuts must use the legacy canonical oriented-cut order"
            );
            for canonical in diagram.cuts() {
                let canonical_edges = canonical
                    .cut
                    .iter()
                    .map(|half_edge| {
                        runtime
                            .edge_name_to_index(&format!("e{}", half_edge.edge.0))
                            .unwrap()
                    })
                    .collect::<std::collections::BTreeSet<_>>();
                let finalized = runtime
                    .finalized_cuts
                    .iter()
                    .find(|finalized| {
                        finalized
                            .cut
                            .left
                            .included_iter()
                            .map(|hedge| runtime.underlying[&hedge])
                            .collect::<std::collections::BTreeSet<_>>()
                            == canonical_edges
                    })
                    .expect("each canonical crossing edge set survives runtime enrichment");
                assert!(!finalized.left.intersects(&runtime.initial_state_cut.right));
                assert!(!finalized.right.intersects(&runtime.initial_state_cut.left));
                assert!(finalized.left.intersects(&runtime.initial_state_cut.left));
                assert!(finalized.right.intersects(&runtime.initial_state_cut.right));
                assert_eq!(
                    finalized.cut.left.n_included(),
                    canonical.cut.len(),
                    "each canonical crossing endpoint must remain one oriented runtime cut edge"
                );
                let mut globally_reversed = None;
                for half_edge in &canonical.cut {
                    let runtime_edge = runtime
                        .edge_name_to_index(&format!("e{}", half_edge.edge.0))
                        .unwrap();
                    let expected = match half_edge.endpoint {
                        DiagramEndpoint::Source => Orientation::Default,
                        DiagramEndpoint::Target => Orientation::Reversed,
                    };
                    let actual = finalized
                        .cut
                        .get_from_pair(runtime.underlying[&runtime_edge].1);
                    let reversed = match (expected, actual) {
                        (Orientation::Default, Orientation::Default)
                        | (Orientation::Reversed, Orientation::Reversed) => false,
                        (Orientation::Default, Orientation::Reversed)
                        | (Orientation::Reversed, Orientation::Default) => true,
                        _ => panic!("a physical cut edge became unoriented"),
                    };
                    assert_eq!(
                        *globally_reversed.get_or_insert(reversed),
                        reversed,
                        "initial-state alignment must reverse every crossing edge together"
                    );
                }
            }

            for canonical_loop_edge in &diagram.loop_momentum_basis().loop_edges {
                let runtime_loop_edge = runtime
                    .edge_name_to_index(&format!("e{}", canonical_loop_edge.0))
                    .unwrap();
                assert!(
                    runtime
                        .loop_momentum_basis
                        .loop_edges
                        .iter()
                        .any(|edge| *edge == runtime_loop_edge)
                );
            }

            for candidate in &runtime.finalized_topology_threshold_candidates {
                assert!(
                    !candidate
                        .cut
                        .left
                        .intersects(&runtime.initial_state_cut.left)
                );
                assert!(
                    !candidate
                        .cut
                        .left
                        .intersects(&runtime.initial_state_cut.right)
                );
                assert!(
                    !candidate
                        .cut
                        .right
                        .intersects(&runtime.initial_state_cut.left)
                );
                assert!(
                    !candidate
                        .cut
                        .right
                        .intersects(&runtime.initial_state_cut.right)
                );
                assert!(!candidate.left.intersects(&runtime.initial_state_cut.right));
                assert!(!candidate.right.intersects(&runtime.initial_state_cut.left));
                assert!(candidate.cut.nedges(&runtime.underlying) > 1);
            }

            let cross_section = CrossSectionGraph::new(runtime);
            assert!(cross_section.graph.finalized_cuts.is_empty());
            assert!(
                cross_section
                    .graph
                    .finalized_topology_threshold_candidates
                    .is_empty()
            );
            assert_eq!(cross_section.cuts.len(), diagram.cuts().len());
            assert_eq!(
                cross_section.topology_threshold_candidates.len(),
                diagram.topology_threshold_candidates().len()
            );
            assert_eq!(
                cross_section
                    .process_valid_cuts(&model, &process_definition, &settings)
                    .unwrap()
                    .len(),
                diagram.cuts().len()
            );
        }
    }
}
