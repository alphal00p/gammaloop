use crate::numerator::aind::Aind;
use feynkit_amplitude::ColorSum;
use idenso::representations::{Bispinor, ColorAdjoint};
use linnet::half_edge::involution::Flow;
use std::collections::{BTreeMap, BTreeSet};
use symbolica::function;

use feynkit_graph::{
    DiagramEdge, EdgeEndpoints, EdgeId, FeynmanDiagram, NumeratorInterface, VertexId, symbols,
};
use idenso::tensor::SymbolicTensor;
use linnet::half_edge::NodeIndex;
use linnet::half_edge::involution::{EdgeIndex, HedgePair};
use linnet::half_edge::subgraph::{ModifySubSet, SuBitGraph, SubSetLike};
use linnet::parser::DotGraph;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::IndexedStructure;
use spenso::structure::abstract_index::{AIND_SYMBOLS, AbstractIndex};
use spenso::structure::dimension::Dimension;
use spenso::structure::representation::{LibrarySlot, Minkowski, RepName};
use spenso::structure::slot::IsAbstractSlot;
use std::sync::Arc;
use symbolica::{
    atom::{Atom, AtomCore, FunctionBuilder, Symbol},
    symbol,
};
use typed_index_collections::ti_vec;

use super::Graph;
use crate::initialisation;
use crate::utils;
use crate::{
    finalized_runtime_dot,
    graph::{
        FeynmanGraph, GraphGroup,
        parse::{IntoFinalizedRuntimeGraph, complete_group_parsing},
    },
    initialisation::test_initialise,
    model::{InputParamCard, Model, ModelGammaLoopExt},
    momentum::sample::LoopIndex,
    numerator::GlobalPrefactor,
    processes::DotExportSettings,
    utils::{GS, load_generic_model},
    uv::{UltravioletGraph, uv_graph::UVE},
};

fn triangle_fixture(loop_edge: usize, loop_edge_mass: Option<i64>) -> String {
    let mass = loop_edge_mass.map_or_else(String::new, |mass| format!(" mass={mass}"));
    let loop_attribute = |edge| {
        if edge == loop_edge { " lmb_id=0" } else { "" }
    };
    format!(
        r#"digraph triangle {{
            graph [projector="1"]
            node [num="1"]
            edge [pdg=1000 num="1" dir=none]
            ext [style=invis]
            ext -> v4 [id=0 sink="{{ufo_order:0}}"]
            v5 -> ext [id=1 source="{{ufo_order:0}}"]
            v6 -> ext [id=2 source="{{ufo_order:0}}"]
            v4 -> v5 [id=3{}{} source="{{ufo_order:1}}" sink="{{ufo_order:1}}"]
            v5 -> v6 [id=4{} source="{{ufo_order:2}}" sink="{{ufo_order:1}}"]
            v6 -> v4 [id=5{} source="{{ufo_order:2}}" sink="{{ufo_order:2}}"]
        }}"#,
        loop_attribute(3),
        if loop_edge == 3 { mass.as_str() } else { "" },
        loop_attribute(4),
        loop_attribute(5),
    )
}

fn parse_triangle_fixture(loop_edge: usize, loop_edge_mass: Option<i64>) -> Graph {
    triangle_fixture(loop_edge, loop_edge_mass)
        .into_finalized_runtime_graph(&crate::utils::load_generic_model("scalars"))
        .unwrap()
}

#[test]
fn runtime_dot_resolves_model_names_and_preserves_explicit_local_names() {
    test_initialise().unwrap();
    let model = utils::load_generic_model("scalars");
    let source = triangle_fixture(3, None)
        .replace("node [num=\"1\"]", "node [num=\"lam\"]")
        .replace(
            "graph [projector=\"1\"]",
            "graph [projector=\"1\" overall_factor=\"lam + gammalooprs::lam\"]",
        );
    let graph = Graph::import_dot(&source, &model).unwrap().remove(0);
    let coupling = Atom::var(symbol!("UFO::lam"));
    assert_eq!(graph.underlying[NodeIndex(0)].num.expression(), &coupling);
    assert_eq!(
        graph.overall_factor,
        coupling + Atom::var(symbol!("gammalooprs::lam"))
    );
    let exported = graph.dot_serialize(&DotExportSettings::default());
    let restored = Graph::import_dot(&exported, &model).unwrap().remove(0);
    assert_eq!(restored.overall_factor, graph.overall_factor);
}

#[test]
fn dot_local_parameters_and_edge_shorthands_shadow_model_scalars() {
    test_initialise().unwrap();
    let sm = utils::load_generic_model("sm");
    let compact = r#"digraph local_mt_compact {
        graph [params="MT" overall_factor="MT + UFO::MT" num="MT" projector="Q(0, mink(4, MT))" projector_interface="[\"mink(4, MT)\"]"]
        ext [style=invis]
        ext -> a [id=0 particle=a]
        a -> b [id=1 particle=t lmb_id=0 mass="MT" num="Q(eid, cind(0)) * g(bis(4, source(0)), bis(4, sink(0))) * g(cof(3, source(1)), dind(cof(3, sink(1))))"]
        b -> a [id=2 particle=t]
        b -> ext [id=3 particle=a]
    }"#;
    let compact_graph = Graph::import_dot(compact, &sm).unwrap().remove(0);
    let local_mt = Atom::var(symbol!("gammalooprs::MT"));
    let model_mt = Atom::var(symbol!("UFO::MT"));
    assert_eq!(
        compact_graph.param_builder.pairs.additional_params.params,
        vec![local_mt.clone()],
    );
    assert_eq!(compact_graph.overall_factor, &local_mt + &model_mt);
    assert_eq!(compact_graph.global_prefactor.num.expression(), &local_mt);
    assert!(
        compact_graph
            .global_prefactor
            .projector
            .expression()
            .contains(&local_mt)
    );
    assert!(
        !compact_graph
            .global_prefactor
            .projector
            .expression()
            .contains(&model_mt)
    );

    let compound_compact = r#"digraph compound_param_compact {
        graph [params="weight(MT)" overall_factor="weight(MT)"]
        ext [style=invis]
        ext -> a [id=0 particle=a]
        a -> b [id=1 particle=t lmb_id=0 mass="weight(MT)"]
        b -> a [id=2 particle=t]
        b -> ext [id=3 particle=a]
    }"#;
    let compound_graph = Graph::import_dot(compound_compact, &sm).unwrap().remove(0);
    let expected_compound = function!(symbol!("gammalooprs::weight"), model_mt.clone());
    assert_eq!(
        compound_graph.param_builder.pairs.additional_params.params,
        vec![expected_compound.clone()],
    );
    assert_eq!(compound_graph.overall_factor, expected_compound);

    let custom_model = Model::from_json(
        r#"{
            "name":"edge_local_shadow_test","restriction":null,"orders":[],
            "parameters":[
                {"name":"ZERO","lhablock":null,"lhacode":null,"nature":"internal","parameter_type":"real","value":[0.0,0.0],"expression":null},
                {"name":"eid","lhablock":"EXT","lhacode":[1],"nature":"external","parameter_type":"real","value":[7.0,0.0],"expression":null},
                {"name":"source","lhablock":"EXT","lhacode":[2],"nature":"external","parameter_type":"real","value":[11.0,0.0],"expression":null},
                {"name":"sink","lhablock":"EXT","lhacode":[3],"nature":"external","parameter_type":"real","value":[13.0,0.0],"expression":null},
                {"name":"lam","lhablock":"EXT","lhacode":[4],"nature":"external","parameter_type":"real","value":[17.0,0.0],"expression":null}
            ],
            "particles":[{"pdg_code":1000,"name":"phi","antiname":"phi","spin":1,"color":1,"mass":"ZERO","width":"ZERO","texname":"phi","antitexname":"phi","charge":0.0,"ghost_number":0,"lepton_number":0,"y_charge":0}],
            "propagators":[{"name":"phi_prop","particle":"phi","numerator":"1","denominator":"P^2"}],
            "lorentz_structures":[{"name":"L1","spins":[1,1,1],"structure":"1"}],
            "couplings":[],
            "vertex_rules":[{"name":"V_1","particles":["phi","phi","phi"],"color_structures":["1"],"lorentz_structures":["L1"],"couplings":[[null]]}]
        }"#,
    )
    .unwrap();
    let runtime = triangle_fixture(3, None)
        .replace(
            "graph [projector=\"1\"]",
            "graph [params=\"lam\" projector=\"1\" overall_factor=\"lam + UFO::lam\"]",
        )
        .replace("node [num=\"1\"]", "node [num=\"lam + UFO::eid\"]")
        .replace(
            "v4 -> v5 [id=3 lmb_id=0 source=\"{ufo_order:1}\" sink=\"{ufo_order:1}\"]",
            "v4 -> v5 [id=3 lmb_id=0 source=\"{ufo_order:1}\" sink=\"{ufo_order:1}\" num=\"(eid + source + sink + lam + UFO::eid) * Q(3, mink(4, source(0)))\" num_interface=\"[\\\"mink(4, source(0))\\\"]\"]",
        );
    let graph = Graph::import_dot(&runtime, &custom_model)
        .unwrap()
        .remove(0);
    let local_lam = Atom::var(symbol!("gammalooprs::lam"));
    let model_lam = Atom::var(symbol!("UFO::lam"));
    let model_eid = Atom::var(symbol!("UFO::eid"));
    assert_eq!(graph.overall_factor, &local_lam + &model_lam);
    assert_eq!(
        graph.underlying[NodeIndex(0)].num.expression(),
        &(&local_lam + &model_eid)
    );
    let (pair, _, edge) = graph
        .underlying
        .iter_edges()
        .find(|(_, id, _)| *id == EdgeIndex(3))
        .unwrap();
    let HedgePair::Paired { source, sink } = pair else {
        panic!("internal loop edge must be paired");
    };
    let port = Minkowski {}
        .new_rep(4)
        .to_symbolic([Atom::from(Aind::Hedge(source.0 as u16, 0))]);
    let expected_edge_num =
        (Atom::num(3 + source.0 as i64 + sink.0 as i64) + &local_lam + &model_eid)
            * GS.emr_mom(EdgeIndex(3), port.clone());
    assert_eq!(edge.data.num.expression(), &expected_edge_num);
    assert_eq!(
        super::NumeratorInterface::export(&edge.data.num)
            .1
            .map(|ports| ports.0),
        Some(vec![port.clone()])
    );

    let exported = graph.dot_serialize(&DotExportSettings::default());
    let restored = Graph::import_dot(&exported, &custom_model)
        .unwrap()
        .remove(0);
    assert_eq!(restored.overall_factor, graph.overall_factor);
    assert_eq!(
        restored.underlying[EdgeIndex(3)].num.expression(),
        edge.data.num.expression()
    );
}

#[test]
fn numerator_interface_source_roundtrip_keeps_two_identical_open_axes() {
    use super::NumeratorInterface;
    use idenso::tensor::SymbolicTensor;
    use spenso::structure::partial::{
        OpenPortId, PartialIndex, PartialStructure, PartialStructureExt,
    };
    test_initialise().unwrap();
    let representation = Minkowski {}.new_rep(4).to_lib();
    let interface = PartialStructure::from_logical_slots([
        representation.slot(PartialIndex::Open(OpenPortId(0))),
        representation.slot(PartialIndex::Open(OpenPortId(1))),
    ]);
    let zero = SymbolicTensor::from_declared_parts(Atom::Zero, interface).unwrap();
    let (expression, metadata) = NumeratorInterface::export(&zero);
    let metadata = metadata.expect("a ranked zero requires interface metadata");
    let restored = NumeratorInterface::admit(
        expression,
        Some(NumeratorInterface::parse(&metadata.to_json()).unwrap()),
    )
    .unwrap();
    assert!(restored.same_value(&zero));
    let slots = restored.structure().logical_slots();
    assert_eq!(slots.len(), 2);
    assert_eq!(slots[0].aind, PartialIndex::Open(OpenPortId(0)));
    assert_eq!(slots[1].aind, PartialIndex::Open(OpenPortId(1)));
    assert!(
        NumeratorInterface::admit(Atom::one(), None)
            .unwrap()
            .is_scalar()
    );
    assert!(
        NumeratorInterface::admit(Atom::Zero, None)
            .unwrap()
            .is_scalar()
    );
    assert!(NumeratorInterface::admit(Atom::one(), Some(metadata)).is_err());
}

#[test]
fn runtime_graph_rejects_anonymous_ports_without_assigning_indices() {
    use super::NumeratorInterface;
    use spenso::structure::{abstract_index::AbstractIndex, slot::IsAbstractSlot};

    test_initialise().unwrap();
    let model = crate::utils::load_generic_model("scalars");
    let rep = Minkowski {}.new_rep(4).to_lib();
    let anonymous = AbstractIndex::Open {
        owner: 801,
        axis: 0,
    };
    for port in [
        rep.to_symbolic([]),
        rep.slot::<AbstractIndex, _>(anonymous).to_atom(),
        rep.slot::<AbstractIndex, _>(anonymous.scoped(symbol!("runtime_open_scope")))
            .to_atom(),
    ] {
        let interface = NumeratorInterface(vec![port]);
        let metadata = serde_json::to_string(&interface.to_json()).unwrap();
        // A portable ranked zero is valid source data. GammaLoop requires an
        // explicit graph interface even when its expression vanishes.
        assert_eq!(
            NumeratorInterface::admit(Atom::Zero, Some(interface))
                .unwrap()
                .rank(),
            1
        );
        for source in [
            triangle_fixture(3, None).replace(
                "graph [projector=\"1\"]",
                &format!(
                    "graph [projector=\"1\" num=\"0\" numerator_prefactor_interface={metadata}]"
                ),
            ),
            triangle_fixture(3, None).replace(
                "node [num=\"1\"]",
                &format!("node [num=\"0\" num_interface={metadata}]"),
            ),
            triangle_fixture(3, None).replace(
                "edge [pdg=1000 num=\"1\" dir=none]",
                &format!("edge [pdg=1000 num=\"0\" num_interface={metadata} dir=none]"),
            ),
        ] {
            let result: color_eyre::Result<Graph> = source.into_finalized_runtime_graph(&model);
            let error = result
                .err()
                .expect("anonymous runtime ports must be rejected");
            assert!(
                format!("{error:#}").contains("requires an explicit index"),
                "{error:?}"
            );
        }
    }
    // Compact internal contractions are scalar; fully indexed interfaces do
    // not require expanding tensor shorthand or changing the source expression.
    let vector = GS.emr_vec(EdgeIndex(3), rep.to_symbolic([]));
    let scalar = SPENSO_TAG.dot.call_args([vector.clone(), vector]);
    let source = triangle_fixture(3, None).replace(
        "graph [projector=\"1\"]",
        &format!(
            "graph [projector=\"1\" num={}]",
            serde_json::to_string(&scalar.to_canonical_string()).unwrap()
        ),
    );
    let graph: Graph = source.into_finalized_runtime_graph(&model).unwrap();
    assert!(graph.global_prefactor.num.is_scalar());
    assert_eq!(
        NumeratorInterface::export(&graph.global_prefactor.num).0,
        scalar
    );
}

#[test]
fn runtime_and_canonical_dot_preserve_ranked_zero_fragments() {
    use super::NumeratorInterface;
    test_initialise().unwrap();
    let model = crate::utils::load_generic_model("scalars");
    let canonical = Graph::import_dot(
        include_str!("../../../../../tests/resources/graphs/ir_safe_thresholds/no_directive_cross_section.dot"),
        &model,
    ).unwrap().remove(0);
    let metric = symbolica::function!(
        spenso::network::library::symbolic::ETS.metric,
        Minkowski {}.new_rep(4).to_symbolic([Atom::num(37)]),
        Minkowski {}.new_rep(4).to_symbolic([Atom::num(41)])
    );
    let metric = NumeratorInterface::admit(metric, None)
        .unwrap()
        .try_into_indexed()
        .unwrap();
    let zero = metric.with_algebra_result(Atom::Zero).unwrap();
    for (mut graph, edge) in [
        (parse_triangle_fixture(3, None), EdgeIndex(3)),
        (canonical, EdgeIndex(2)),
    ] {
        let initial = graph.dot_serialize(&DotExportSettings::default());
        assert!(initial.contains("num_interface=\"[]\""));
        assert!(!initial.contains("37"));
        let vertex = graph.underlying.iter_nodes().next().unwrap().0;
        graph.underlying[vertex].num.value = zero.clone();
        let vertex_only = graph.dot_serialize(&DotExportSettings::default());
        assert!(vertex_only.contains("37"));
        assert!(vertex_only.contains("41"));
        graph.underlying[edge].num.value = metric.clone();
        let serialized = graph.dot_serialize(&DotExportSettings::default());
        let restored = Graph::import_dot(&serialized, &model).unwrap().remove(0);
        assert!(restored.underlying[vertex].num.value.same_value(&zero));
        assert!(restored.underlying[edge].num.value.same_value(&metric));
        assert_eq!(restored.finalized_cuts.len(), graph.finalized_cuts.len());
        assert_eq!(restored.overall_factor, graph.overall_factor);
        let numerator = restored
            .numerator(&restored.full_filter(), &restored.empty_subgraph())
            .unwrap()
            .state
            .expr;
        assert!(numerator.is_zero());
        assert!(
            numerator.is_scalar(),
            "the zero fragment must still close its paired ports"
        );
    }
}

#[test]
fn graph_pieces_keep_their_private_contractions_apart() {
    initialisation::test_initialise().unwrap();
    let mink = |index: &Atom| Minkowski {}.new_rep(4).to_symbolic([index.clone()]);
    let dot = |head: Symbol, left: i64, right: i64, index: &Atom| {
        function!(head, left, mink(index)) * function!(head, right, mink(index))
    };
    let admit = |atom: Atom| SymbolicTensor::infer_indexed(atom).unwrap();
    // Every vertex, edge and prefactor piece closes a contraction on the same
    // private name, as independently written numerators do.
    let private = Atom::from(Aind::Dummy(0));
    let owned =
        |owner: Symbol| function!(AbstractIndex::scope_symbol(), Atom::var(owner), &private);
    let prefactor_scope = symbols::numerator_prefactor_scope();
    let projector_scope = symbols::projector_scope();
    let global = dot(GS.emr_mom, 4, 4, &owned(prefactor_scope))
        * dot(GS.emr_mom, 5, 5, &owned(projector_scope));
    let edge = EdgeIndex(3);
    let cross_section = Graph::import_dot(
        include_str!(
            "../../../../../tests/resources/graphs/ir_safe_thresholds/no_directive_cross_section.dot"
        ),
        &utils::load_generic_model("scalars"),
    )
    .unwrap()
    .remove(0);
    // The triangle amplitude keeps its runtime export. The cross section has
    // finalized cuts, so its export is a canonical FeynKit diagram.
    for mut graph in [parse_triangle_fixture(3, None), cross_section] {
        let nodes = graph
            .underlying
            .iter_nodes()
            .map(|(node, _, _)| node)
            .collect::<Vec<_>>();
        // The remaining fragments close no contraction.
        let spectators = graph
            .underlying
            .iter_nodes()
            .filter(|(node, _, _)| !nodes[..2].contains(node))
            .map(|(_, _, vertex)| vertex.num.value.expression().clone())
            .chain(
                graph
                    .underlying
                    .iter_edges()
                    .filter(|(_, id, _)| *id != edge)
                    .map(|(_, _, data)| data.data.num.value.expression().clone()),
            )
            .fold(Atom::one(), |product, factor| product * factor);
        graph.underlying[nodes[0]].num.value = admit(dot(GS.emr_mom, 3, 4, &private));
        // Scoped Q3 slots must remain indexed tensor images for validation.
        graph.underlying[nodes[1]].num.value = admit(dot(GS.emr_vec, 4, 5, &private));
        graph.underlying[edge].num.value = admit(dot(GS.emr_mom, 3, 5, &private));
        graph.global_prefactor.num = admit(dot(GS.emr_mom, 4, 4, &private));
        graph.global_prefactor.projector = admit(dot(GS.emr_mom, 5, 5, &private));
        assert!(
            graph.underlying[nodes[0]]
                .num
                .value
                .clone()
                .multiply(graph.underlying[edge].num.value.clone())
                .is_err(),
            "unscoped pieces would contract unrelated slots"
        );

        let first_vertex = dot(
            GS.emr_mom,
            3,
            4,
            &owned(symbols::vertex_numerator_scope(nodes[0])),
        );
        let edge_piece = dot(
            GS.emr_mom,
            3,
            5,
            &owned(symbols::edge_numerator_scope(edge)),
        );
        let local = &first_vertex
            * dot(
                GS.emr_vec,
                4,
                5,
                &owned(symbols::vertex_numerator_scope(nodes[1])),
            )
            * &edge_piece
            * spectators;
        let numerator = graph
            .numerator(&graph.full_filter(), &graph.empty_subgraph())
            .unwrap()
            .state
            .expr;
        assert!(numerator.is_scalar());
        assert_eq!(numerator.expression(), &local);
        assert_eq!(graph.global_numerator().unwrap().expression(), &global);
        assert_eq!(
            graph.production_numerator_atom_for_full_3d_expression(),
            &local * &global * &graph.overall_factor
        );
        assert_eq!(
            graph.full_numerator_atom(),
            &local * &global * &graph.overall_factor
        );
        graph.validate_full_numerator_tensor_network().unwrap();
        let exported = graph
            .to_dot_graph_with_settings(&DotExportSettings {
                output_full_numerator: true,
                ..DotExportSettings::default()
            })
            .unwrap()
            .debug_dot();
        // The retained pieces keep their contractions as written.
        assert_eq!(
            graph.underlying[edge].num.value.expression(),
            &dot(GS.emr_mom, 3, 5, &private)
        );
        if graph.finalized_cuts.is_empty() {
            continue;
        }

        // FeynKit owns the same scopes. The canonical diagram stores the
        // product of its scoped fragments, and its runtime conversion and
        // subgraph selections agree with the exported graph.
        let diagram = FeynmanDiagram::from_dot(Arc::clone(&graph.model), &exported).unwrap();
        assert_eq!(diagram.numerator().expression(), &local);
        assert_native_runtime_parity(&diagram);
        let restored = Graph::from_feynkit(&diagram, None, true).unwrap();
        assert_eq!(
            restored
                .numerator(&restored.full_filter(), &restored.empty_subgraph())
                .unwrap()
                .state
                .expr
                .expression(),
            &local
        );
        assert_eq!(restored.global_numerator().unwrap().expression(), &global);
        // The selected edge joins the first vertex to a unit vertex, so its
        // selection multiplies two pieces that close the same private name.
        let source = diagram.underlying();
        let HedgePair::Paired { source: tail, sink } = source[&edge].1 else {
            panic!("the selected edge is internal");
        };
        assert_eq!(source.node_id(tail), nodes[0]);
        assert!(source[source.node_id(sink)].numerator.expression().is_one());
        let mut selected: SuBitGraph = source.empty_subgraph();
        selected.add(source[&edge].1);
        let selection = diagram
            .numerator_of(&selected, &source.empty_subgraph())
            .unwrap();
        assert!(selection.is_scalar());
        assert_eq!(selection.expression(), &(&first_vertex * &edge_piece));
    }

    // Polarization discovery reads the same scoped prefactor.
    let polarization = |head: Symbol, edge: i64, index: &Atom| function!(head, edge, mink(index));
    let prefactor = GlobalPrefactor {
        projector: admit(
            polarization(GS.epsilon, 0, &private) * function!(GS.emr_mom, 0, mink(&private)),
        ),
        num: admit(
            polarization(GS.epsilonbar, 1, &private) * function!(GS.emr_mom, 1, mink(&private)),
        ),
    };
    let discovered = prefactor
        .polarizations()
        .unwrap()
        .into_iter()
        .map(|(_, atom)| atom)
        .collect::<Vec<_>>();
    assert_eq!(
        discovered,
        [
            polarization(GS.epsilon, 0, &owned(projector_scope)),
            polarization(GS.epsilonbar, 1, &owned(prefactor_scope)),
        ]
    );
}

#[test]
fn compact_short_names_keep_composite_slots_and_private_contractions_apart() {
    initialisation::test_initialise().unwrap();
    let model = Arc::new(utils::load_generic_model("scalars"));
    let scalar_weight = symbol!("gammalooprs::compact_scalar_weight"; Scalar);
    // `params` shadows the color count. Vertex `a`, the internal edge, the
    // prefactor and the projector each close `dummy(0)` in composite
    // dimensions; vertex `a` and the projector share the composite port of the
    // incoming half-edge 0, while `compact_scalar_weight(...)` carries that
    // same composite slot expression as opaque scalar data.
    let closed = |slot: &str| format!("P(0, {slot}) * P(1, {slot})");
    let lorentz_source = closed("mink(dim - 1, dummy(0))");
    let adjoint_source = closed("coad(Nc^2 - 1, dummy(0))");
    let port_source = "mink(dim - 1, hedge(0))";
    let source = format!(
        r#"digraph composite_private_compact {{
        params="Nc"
        num="{lorentz_source} * {adjoint_source}"
        projector="compact_scalar_weight({port_source}) * P(1, {port_source}) * {lorentz_source}"
        projector_interface="[\"{port_source}\"]"
        ext [style=invis]
        a [num="P(0, {port_source}) * {lorentz_source}"]
        ext -> a:0 [id=0 particle=scalar_1]
        a:1 -> b:2 [id=1 particle=scalar_1 lmb_id=0 num="{lorentz_source} * {adjoint_source}"]
        b:3 -> ext [id=2 particle=scalar_1]
        a:4 -> b:5 [id=3 particle=scalar_1]
    }}"#
    );
    let parsed = DotGraph::from_string(&source).unwrap();
    assert!(parsed.iter_edges().any(|(hedges, _, _)| matches!(
        hedges,
        HedgePair::Unpaired { hedge, flow: Flow::Sink } if hedge.0 == 0
    )));
    let graph = Graph::from_compact_model_dot(parsed, &model).unwrap();

    let dimension = |atom: Atom| Dimension::try_from(atom.as_view()).unwrap();
    let lorentz = Minkowski {}.new_rep(dimension(Atom::var(symbols::dimension()) - Atom::num(1)));
    let local_nc = Atom::var(symbol!("gammalooprs::Nc"));
    let adjoint = ColorAdjoint {}.new_rep(dimension(local_nc.pow(Atom::num(2)) - Atom::num(1)));
    let private = Atom::from(Aind::Dummy(0));
    let owned =
        |owner: Symbol| function!(AbstractIndex::scope_symbol(), Atom::var(owner), &private);
    let pair = |slot: Atom| {
        function!(symbols::external_momentum(), 0, &slot)
            * function!(symbols::external_momentum(), 1, &slot)
    };
    let lorentz_pair = |index: &Atom| pair(lorentz.to_symbolic([index.clone()]));
    let adjoint_pair = |index: &Atom| pair(adjoint.to_symbolic([index.clone()]));
    let (incoming, a) = graph
        .underlying
        .iter_edges()
        .find_map(|(hedges, _, _)| match hedges {
            HedgePair::Unpaired {
                hedge,
                flow: Flow::Sink,
            } => Some((hedge, graph.underlying.node_id(hedge))),
            _ => None,
        })
        .unwrap();
    // Only the momentum port shifted to the one-based frame; the scalar
    // function argument kept its zero-based local index.
    let opaque_weight = function!(
        scalar_weight,
        lorentz.to_symbolic([Atom::from(Aind::Hedge(incoming.0 as u16, 0))])
    );
    let port = lorentz.to_symbolic([Atom::from(Aind::Hedge(incoming.0 as u16, 1))]);
    let native = LibrarySlot::<Aind>::try_from(port.as_view()).unwrap();
    assert!(matches!(native.rep().dim, Dimension::Expr(_)));
    let ported = |edge: i64| function!(symbols::external_momentum(), edge, &port);

    // Every piece is retained as written. Admission encodes composite
    // dimensions portably, so compare source notation.
    let source_of =
        |tensor: &SymbolicTensor<IndexedStructure>| NumeratorInterface::export(tensor).0;
    let (edge, edge_num) = graph
        .underlying
        .iter_edges()
        .find(|(_, _, data)| !data.data.num.value.expression().is_one())
        .map(|(_, edge, data)| (edge, data.data.num.value.clone()))
        .unwrap();
    let vertex_num = &graph.underlying[a].num.value;
    let prefactor = &graph.global_prefactor;
    assert_eq!(source_of(vertex_num), ported(0) * lorentz_pair(&private));
    let both_pairs = lorentz_pair(&private) * adjoint_pair(&private);
    assert_eq!(source_of(&edge_num), both_pairs);
    assert_eq!(source_of(&prefactor.num), both_pairs);
    assert_eq!(
        source_of(&prefactor.projector),
        &opaque_weight * ported(1) * lorentz_pair(&private)
    );
    assert!(vertex_num.clone().multiply(edge_num.clone()).is_err());
    assert!(
        prefactor
            .num
            .clone()
            .multiply(prefactor.projector.clone())
            .is_err()
    );

    // Each producer owns its contractions; only the shared port closes across
    // pieces.
    let [scope_a, scope_edge] = [
        symbols::vertex_numerator_scope(a),
        symbols::edge_numerator_scope(edge),
    ];
    let spectators = graph
        .underlying
        .iter_nodes()
        .filter(|(node, _, _)| *node != a)
        .map(|(_, _, vertex)| source_of(&vertex.num.value))
        .chain(
            graph
                .underlying
                .iter_edges()
                .filter(|(_, id, _)| *id != edge)
                .map(|(_, _, data)| source_of(&data.data.num.value)),
        )
        .fold(Atom::one(), |product, factor| product * factor);
    let local = ported(0)
        * lorentz_pair(&owned(scope_a))
        * lorentz_pair(&owned(scope_edge))
        * adjoint_pair(&private)
        * &spectators;
    let global = lorentz_pair(&owned(symbols::numerator_prefactor_scope()))
        * adjoint_pair(&private)
        * &opaque_weight
        * ported(1)
        * lorentz_pair(&owned(symbols::projector_scope()));
    let full = ported(0)
        * lorentz_pair(&owned(scope_a))
        * lorentz_pair(&owned(scope_edge))
        * adjoint_pair(&owned(scope_edge))
        * &spectators
        * lorentz_pair(&owned(symbols::numerator_prefactor_scope()))
        * adjoint_pair(&owned(symbols::numerator_prefactor_scope()))
        * &opaque_weight
        * ported(1)
        * lorentz_pair(&owned(symbols::projector_scope()));
    let numerator = |graph: &Graph| {
        graph
            .numerator(&graph.full_filter(), &graph.empty_subgraph())
            .unwrap()
            .state
            .expr
    };
    assert_eq!(source_of(&numerator(&graph)), local);
    assert_eq!(source_of(&prefactor.scoped_product().unwrap()), global);
    assert_eq!(
        source_of(
            &numerator(&graph)
                .multiply(prefactor.scoped_product().unwrap())
                .unwrap()
        ),
        full
    );
    graph.validate_full_numerator_tensor_network().unwrap();

    // Runtime DOT keeps the composite slots, shadowed names and owners.
    let exported = graph.dot_serialize(&DotExportSettings::default());
    let restored = Graph::import_dot(&exported, &model).unwrap().remove(0);
    assert!(restored.global_prefactor.num.same_value(&prefactor.num));
    assert!(
        restored
            .global_prefactor
            .projector
            .same_value(&prefactor.projector)
    );
    assert_eq!(source_of(&numerator(&restored)), local);
    restored.validate_full_numerator_tensor_network().unwrap();
}

#[test]
fn global_tensor_json_and_dot_roundtrips_preserve_zero_ports_and_logical_order() {
    use super::NumeratorInterface;
    use crate::numerator::GlobalPrefactor;
    use crate::uv::UltravioletGraph;
    use idenso::tensor::SymbolicTensor;
    use spenso::structure::{IndexedStructure, abstract_index::AbstractIndex};
    test_initialise().unwrap();
    let representation = Minkowski {}.new_rep(4).to_lib();
    let interface: IndexedStructure = [41, 37]
        .map(|index| representation.slot(AbstractIndex::Normal(index)))
        .into_iter()
        .collect();
    let zero = SymbolicTensor::from_indexed_parts(Atom::Zero, interface.clone()).unwrap();
    let metric = NumeratorInterface::admit(
        symbolica::function!(
            spenso::network::library::symbolic::ETS.metric,
            representation.to_symbolic([Atom::num(37)]),
            representation.to_symbolic([Atom::num(41)])
        ),
        None,
    )
    .unwrap();
    let metric =
        SymbolicTensor::from_indexed_parts(metric.expression().clone(), interface.clone()).unwrap();
    let model = crate::utils::load_generic_model("scalars");
    let canonical = Graph::import_dot(
        include_str!("../../../../../tests/resources/graphs/ir_safe_thresholds/no_directive_cross_section.dot"),
        &model,
    ).unwrap().remove(0);
    for mut graph in [parse_triangle_fixture(3, None), canonical] {
        graph.global_prefactor.num = zero.clone();
        graph.global_prefactor.projector = metric.clone();
        let json = serde_json::to_value(&graph.global_prefactor).unwrap();
        assert!(json.get("num_interface").is_some());
        assert_eq!(
            symbolica::try_parse!(json["projector"].as_str().unwrap()).unwrap(),
            NumeratorInterface::export(&metric).0,
            "serialized tensor payloads must retain source syntax independently of display printers"
        );
        assert_eq!(
            symbolica::try_parse!(json["num"].as_str().unwrap()).unwrap(),
            Atom::Zero
        );
        let restored_global: GlobalPrefactor = serde_json::from_value(json).unwrap();
        assert!(restored_global.num.same_value(&zero));
        assert!(restored_global.projector.same_value(&metric));
        let product = restored_global
            .num
            .multiply(restored_global.projector)
            .unwrap();
        assert!(product.is_zero() && product.is_scalar());

        let dot = graph.dot_serialize(&DotExportSettings::default());
        assert!(dot.contains("numerator_prefactor_interface"));
        let restored = Graph::import_dot(&dot, &model).unwrap().remove(0);
        assert!(restored.global_prefactor.num.same_value(&zero));
        assert!(restored.global_prefactor.projector.same_value(&metric));
        assert_eq!(restored.global_prefactor.num.rank(), 2);
        assert_eq!(
            restored.global_prefactor.num.structure().logical_slots(),
            interface.logical_slots()
        );
        assert_eq!(
            restored
                .global_prefactor
                .projector
                .structure()
                .logical_slots(),
            interface.logical_slots()
        );
        assert_eq!(restored.finalized_cuts.len(), graph.finalized_cuts.len());
        let full = restored
            .numerator(&restored.full_filter(), &restored.empty_subgraph())
            .unwrap()
            .state
            .expr
            .multiply(restored.global_numerator().unwrap())
            .unwrap();
        assert!(full.is_zero() && full.is_scalar());
        restored.validate_full_numerator_tensor_network().unwrap();
    }
}

#[test]
fn legacy_internal_order_key_recovers_pre_normalized_fermion_flow() {
    let model = crate::utils::load_generic_model("sm");
    let forward = DiagramEdge::new(model.particle_id("u").unwrap(), true);
    let reversed = DiagramEdge::new(model.particle_id("u~").unwrap(), true);

    let forward_key = forward
        .canonical_order_key(
            &model,
            EdgeId(7),
            EdgeEndpoints {
                source: Some(VertexId(2)),
                target: Some(VertexId(5)),
            },
        )
        .unwrap();
    let reversed_key = reversed
        .canonical_order_key(
            &model,
            EdgeId(7),
            EdgeEndpoints {
                source: Some(VertexId(5)),
                target: Some(VertexId(2)),
            },
        )
        .unwrap();

    assert_eq!(reversed_key, forward_key);
    assert_eq!(forward_key.2, 2);
}

fn split_forward_fixture(outgoing_momentum: &str, explicit_connection: bool) -> String {
    let connection = if explicit_connection {
        r#" is_cut="0" initial_state_connection="true""#
    } else {
        ""
    };
    format!(
        r#"digraph split_forward {{
            graph [projector="1"]
            node [num="1"]
            edge [pdg=1000 num="1" dir=none]
            ext_in [style=invis]
            ext_out [style=invis]
            ext_in -> A [id=0 lmb_rep="P(0,a___)" sink="{{ufo_order:0}}"{connection}]
            A -> B [id=1 lmb_id=0 lmb_rep="K(0,a___)" source="{{ufo_order:1}}" sink="{{ufo_order:0}}"]
            A -> B [id=2 lmb_rep="-K(0,a___)+P(0,a___)" source="{{ufo_order:2}}" sink="{{ufo_order:1}}"]
            B -> ext_out [id=3 lmb_rep="{outgoing_momentum}" source="{{ufo_order:2}}"{connection}]
        }}"#
    )
}

fn two_split_forward_connections_fixture() -> &'static str {
    r#"digraph two_split_forward_connections {
        graph [projector="1"]
        node [num="1"]
        edge [pdg=1000 num="1" dir=none]
        in0 [style=invis]
        out0 [style=invis]
        in1 [style=invis]
        out1 [style=invis]
        in0 -> A [id=0 lmb_rep="P(0,a___)" sink="{ufo_order:0}" is_cut="0" initial_state_connection="true"]
        in1 -> A [id=1 lmb_rep="P(1,a___)" sink="{ufo_order:1}" is_cut="1" initial_state_connection="true"]
        A -> B [id=2 lmb_rep="P(0,a___)+P(1,a___)" source="{ufo_order:2}" sink="{ufo_order:0}"]
        B -> out0 [id=3 lmb_rep="P(0,a___)" source="{ufo_order:1}" is_cut="0" initial_state_connection="true"]
        B -> out1 [id=4 lmb_rep="P(1,a___)" source="{ufo_order:2}" is_cut="1" initial_state_connection="true"]
    }"#
}

#[test]
fn explicitly_marked_split_forward_endpoints_are_one_connection() {
    test_initialise().unwrap();
    let model = crate::utils::load_generic_model("scalars");
    let graph: Graph = split_forward_fixture("P(0,a___)", true)
        .into_finalized_runtime_graph(&model)
        .unwrap();

    assert!(graph.get_external_signature().is_empty());
    assert_eq!(graph.loop_momentum_basis.ext_edges.len(), 1);
    assert_eq!(graph.loop_momentum_basis.loop_edges.len(), 1);

    let serialized = graph.dot_serialize(&DotExportSettings {
        split_xs_by_initial_states: true,
        ..DotExportSettings::default()
    });
    assert_eq!(serialized.matches("is_cut=").count(), 2, "{serialized}");

    let round_trip: Graph = serialized.into_finalized_runtime_graph(&model).unwrap();
    assert!(round_trip.get_external_signature().is_empty());
    assert_eq!(round_trip.loop_momentum_basis.ext_edges.len(), 1);
}

#[test]
fn equal_external_momenta_without_explicit_markers_remain_distinct_legs() {
    test_initialise().unwrap();
    let graph: Graph = split_forward_fixture("P(0,a___)", false)
        .into_finalized_runtime_graph(&crate::utils::load_generic_model("scalars"))
        .unwrap();

    assert_eq!(graph.get_external_signature().len(), 2);
    assert_eq!(graph.loop_momentum_basis.ext_edges.len(), 2);
    assert!(graph.initial_state_cut.is_empty());
}

#[test]
fn multiple_undirected_forward_connections_survive_split_round_trip() {
    test_initialise().unwrap();
    let model = crate::utils::load_generic_model("scalars");
    let graph: Graph = two_split_forward_connections_fixture()
        .into_finalized_runtime_graph(&model)
        .unwrap();
    assert!(graph.get_external_signature().is_empty());
    assert_eq!(graph.loop_momentum_basis.ext_edges.len(), 2);

    let serialized = graph.dot_serialize(&DotExportSettings {
        split_xs_by_initial_states: true,
        ..DotExportSettings::default()
    });
    assert_eq!(serialized.matches("is_cut=").count(), 4, "{serialized}");

    let round_trip: Graph = serialized.into_finalized_runtime_graph(&model).unwrap();
    assert!(round_trip.get_external_signature().is_empty());
    assert_eq!(round_trip.loop_momentum_basis.ext_edges.len(), 2);
}

#[test]
fn test_loop_momentum_basis() {
    test_initialise().unwrap();
    let g = parse_triangle_fixture(3, None);

    assert_eq!(g.loop_momentum_basis.loop_edges.len(), 1);
    assert_eq!(
        g.loop_momentum_basis.loop_edges[LoopIndex::from(0)],
        EdgeIndex::from(3)
    );
    assert_eq!(g.loop_momentum_basis.ext_edges.len(), 3);
}

#[test]
fn dod_rescales_only_internal_edge_qs() {
    test_initialise().unwrap();
    let g: Graph = finalized_runtime_dot!(
        digraph G {
            graph [projector="1"]
            edge [pdg=1000 num="1" dir=none]
            node [num="1"]
            ext0 [style=invis]
            ext1 [style=invis]
            ext0 -> A [id=0 sink="{ufo_order:0}"]
            B -> ext1 [id=1 source="{ufo_order:0}"]
            A -> B [id=2, lmb_id=0, source="{ufo_order:1}", sink="{ufo_order:1}", num="Q(2,spenso::mink(4,edge(2,1)))*Q(0,spenso::mink(4,edge(2,1)))"]
            A -> B [id=3, source="{ufo_order:2}", sink="{ufo_order:2}"]
        },
        "scalars"
    )
    .unwrap();

    assert_eq!(g.underlying[EdgeIndex::from(2)].dod.value, -1);
}

#[test]
fn parse_and_build_edgevec() {
    test_initialise().unwrap();
    let graph_1 = parse_triangle_fixture(3, None);
    let graph_2 = parse_triangle_fixture(3, None);

    let graph_1 = &graph_1.underlying;
    let graph_2 = &graph_2.underlying;

    let test_data = vec![true, true, true];

    let graph_1_test = graph_1.new_edgevec(|_, _, p| p.is_paired());

    let graph_2_test = graph_2.new_edgevec(|_, _, p| p.is_paired());

    let mut graph_1_iter = test_data.clone().into_iter();
    let mut graph_2_iter = test_data.clone().into_iter();

    let graph_1_test_2 = graph_1
        .new_edgevec_from_iter(graph_1.iter_edges().map(|(pair, _, _)| {
            if matches!(pair, HedgePair::Paired { .. }) {
                graph_1_iter.next().unwrap()
            } else {
                false
            }
        }))
        .unwrap();

    let graph_2_test_2 = graph_2
        .new_edgevec_from_iter(graph_2.iter_edges().map(|(pair, _, _)| {
            if matches!(pair, HedgePair::Paired { .. }) {
                graph_2_iter.next().unwrap()
            } else {
                false
            }
        }))
        .unwrap();

    assert_eq!(graph_1_test, graph_1_test_2);
    assert_eq!(graph_2_test, graph_2_test_2);
}

fn grouped_graph_fixture(name: &str, group_id: Option<usize>, master: Option<bool>) -> String {
    let group_id = group_id.map_or_else(String::new, |id| format!(" group_id={id}"));
    let master = master.map_or_else(String::new, |value| format!(" is_group_master={value}"));
    format!(
        r#"digraph {name} {{
            graph [projector="1"{group_id}{master}]
            node [num="1"]
            edge [pdg=1000 num="1" dir=none]
            ext [style=invis]
            ext -> A [sink="{{ufo_order:0}}"]
            A -> B [lmb_id=0 source="{{ufo_order:1}}" sink="{{ufo_order:0}}"]
            A -> B [source="{{ufo_order:2}}" sink="{{ufo_order:1}}"]
            B -> ext [source="{{ufo_order:2}}"]
        }}"#
    )
}

fn parse_grouped_graphs(specs: &[(&str, Option<usize>, Option<bool>)]) -> Vec<Graph> {
    let input = specs
        .iter()
        .map(|(name, group_id, master)| grouped_graph_fixture(name, *group_id, *master))
        .collect::<Vec<_>>()
        .join("\n");
    input
        .into_finalized_runtime_graph(&crate::utils::load_generic_model("scalars"))
        .unwrap()
}

#[test]
fn test_group_parsing_1() {
    test_initialise().unwrap();
    let mut graphs = parse_grouped_graphs(&[
        ("G1", Some(0), Some(true)),
        ("G2", Some(0), Some(false)),
        ("G3", Some(1), Some(true)),
        ("G4", Some(1), Some(false)),
    ]);

    let groups = complete_group_parsing(&mut graphs).unwrap();
    let expected_result = ti_vec![
        GraphGroup {
            master: 0,
            remaining: vec![1],
        },
        GraphGroup {
            master: 2,
            remaining: vec![3],
        },
    ];

    assert_eq!(groups, expected_result);
}

#[test]
fn test_group_parsing_2() {
    test_initialise().unwrap();
    let mut graphs = parse_grouped_graphs(&[
        ("G1", Some(0), Some(true)),
        ("G2", Some(0), None),
        ("G3", Some(1), None),
        ("G4", Some(1), None),
    ]);

    let groups = complete_group_parsing(&mut graphs).unwrap();
    let expected_result = ti_vec![
        GraphGroup {
            master: 0,
            remaining: vec![1],
        },
        GraphGroup {
            master: 2,
            remaining: vec![3],
        },
    ];

    assert_eq!(groups, expected_result);
}

#[test]
fn test_group_parsing_3() {
    test_initialise().unwrap();
    let mut graphs = parse_grouped_graphs(&[
        ("G1", Some(0), Some(true)),
        ("G2", Some(0), Some(false)),
        ("G3", None, None),
        ("G4", None, None),
    ]);

    let groups = complete_group_parsing(&mut graphs).unwrap();
    let expected_result = ti_vec![
        GraphGroup {
            master: 0,
            remaining: vec![1],
        },
        GraphGroup {
            master: 2,
            remaining: vec![],
        },
        GraphGroup {
            master: 3,
            remaining: vec![],
        },
    ];

    assert_eq!(groups, expected_result);
}

#[test]
fn test_group_parsing_4() {
    test_initialise().unwrap();
    let mut graphs = parse_grouped_graphs(&[
        ("G1", Some(0), Some(true)),
        ("G2", Some(0), Some(true)),
        ("G3", None, None),
        ("G4", None, None),
    ]);

    let groups = complete_group_parsing(&mut graphs);
    assert!(groups.is_err());
}

#[test]
fn test_group_parsing_5() {
    test_initialise().unwrap();
    let mut graphs = parse_grouped_graphs(&[
        ("G1", Some(1), Some(true)),
        ("G2", Some(1), Some(false)),
        ("G3", Some(2), Some(true)),
        ("G4", Some(2), Some(false)),
    ]);

    assert!(complete_group_parsing(&mut graphs).is_err());
}

#[test]
fn parse_triangle_lmb() {
    test_initialise().unwrap();

    for edge in 3..=5 {
        let g = parse_triangle_fixture(edge, None);
        assert_eq!(
            g.loop_momentum_basis.loop_edges[LoopIndex::from(0)],
            EdgeIndex::from(edge)
        );
    }
}

#[test]
fn edge_mass_attribute_drives_evaluated_edge_mass() {
    test_initialise().unwrap();

    let g = parse_triangle_fixture(3, Some(7));

    let model = crate::utils::load_generic_model("scalars");
    assert_eq!(
        g.underlying[EdgeIndex::from(3)]
            .mass_atom(&model)
            .to_string(),
        "7"
    );

    let evaluated_mass = g.underlying[EdgeIndex::from(3)]
        .mass_value::<f64>(&model, &g.param_builder)
        .unwrap();
    assert_eq!(evaluated_mass.re.0, 7.0);
    assert_eq!(evaluated_mass.im.0, 0.0);
}

#[test]
fn explicit_hedge_payload_round_trips_in_dot_export() {
    test_initialise().unwrap();
    let g: Graph = finalized_runtime_dot!(
        digraph payload_graph{
            graph [projector="1"]
            ext_in [style=invis]
            ext_out [style=invis]
            A [num=1 dod=0]
            ext_in -> A [name=e_in num=1 dod=-2 sink="{ufo_order:0,dod:-2}"]
            A -> ext_out [name=e_out num=1 dod=-2 source="{ufo_order:1,dod:-2}"]
        }
    )
    .unwrap();

    let serialized = g.dot_serialize(&DotExportSettings::default());
    assert!(serialized.contains("ufo_order"));
    assert!(serialized.contains("dod"));
    assert!(serialized.contains("source=") || serialized.contains("sink="));
}

fn assert_native_runtime_parity(diagram: &FeynmanDiagram) {
    use crate::uv::UltravioletGraph;
    use linnet::half_edge::{
        EdgeAccessors,
        involution::{Flow, Hedge},
    };
    use symbolica::atom::AtomCore;

    let runtime = Graph::from_feynkit(diagram, None, true).unwrap();
    let source = diagram.underlying();
    assert_eq!(runtime.underlying.n_nodes(), source.n_nodes());
    assert_eq!(runtime.underlying.n_edges(), source.n_edges());
    assert_eq!(runtime.underlying.n_hedges(), source.n_hedges());
    for (pair, edge, data) in source.iter_edges() {
        let (runtime_data, runtime_pair) = &runtime.underlying[&edge];
        assert_eq!(*runtime_pair, pair);
        assert_eq!(runtime.underlying.orientation(edge), data.orientation);
        assert_eq!(
            runtime_data.num.value,
            data.data.numerator.clone().try_into_indexed().unwrap()
        );
        assert_eq!(runtime_data.is_dummy, data.data.is_dummy);
    }
    for index in 0..source.n_hedges() {
        let hedge = Hedge(index);
        assert_eq!(runtime.underlying.node_id(hedge), source.node_id(hedge));
        assert_eq!(runtime.underlying.flow(hedge), source.flow(hedge));
        assert_eq!(runtime.underlying[&hedge], source[&hedge]);
    }
    assert_eq!(runtime.overall_factor, *diagram.overall_factor());
    assert_eq!(
        runtime.global_prefactor.num,
        diagram
            .numerator_prefactor()
            .clone()
            .try_into_indexed()
            .unwrap()
    );
    assert_eq!(
        runtime.global_prefactor.projector,
        diagram.projector().clone().try_into_indexed().unwrap()
    );
    let transported: feynkit_graph::routing::MomentumBasis = (&runtime.loop_momentum_basis).into();
    assert_eq!(
        transported,
        diagram.loop_momentum_basis().to_routing(source)
    );
    let full = source.full_filter();
    let empty = source.empty_subgraph();
    assert_eq!(
        runtime
            .numerator(&full, &empty)
            .unwrap()
            .get_single_atom()
            .unwrap()
            .expand(),
        super::NumeratorInterface::export(diagram.numerator())
            .0
            .expand()
    );
    for (_, edge, _) in source.iter_edges() {
        let mut selected: SuBitGraph = source.empty_subgraph();
        selected.add(source[&edge].1);
        assert_eq!(
            runtime
                .numerator(&selected, &empty)
                .unwrap()
                .get_single_atom()
                .unwrap(),
            super::NumeratorInterface::export(&diagram.numerator_of(&selected, &empty).unwrap()).0
        );
        assert_eq!(
            runtime.denominator(&selected, diagram.model(), |_| -2),
            diagram
                .denominator_of(
                    &selected,
                    &std::collections::BTreeMap::from([(EdgeId(edge.0), -2)])
                )
                .unwrap()
        );
    }
    let half_edges = |filter: &SuBitGraph| {
        filter
            .included_iter()
            .map(|hedge| feynkit_graph::DiagramHalfEdge {
                edge: EdgeId(source[&hedge].0),
                endpoint: if source.flow(hedge) == Flow::Source {
                    feynkit_graph::DiagramEndpoint::Source
                } else {
                    feynkit_graph::DiagramEndpoint::Target
                },
            })
            .collect::<std::collections::BTreeSet<_>>()
    };
    assert_eq!(runtime.finalized_cuts.len(), diagram.cuts().len());
    for (runtime, source) in runtime.finalized_cuts.iter().zip(diagram.cuts()) {
        assert_eq!(
            half_edges(&runtime.left),
            source
                .left
                .half_edges
                .iter()
                .copied()
                .collect::<std::collections::BTreeSet<_>>()
        );
        assert_eq!(
            half_edges(&runtime.right),
            source
                .right
                .half_edges
                .iter()
                .copied()
                .collect::<std::collections::BTreeSet<_>>()
        );
        assert_eq!(
            half_edges(&runtime.cut.left),
            source
                .cut
                .iter()
                .copied()
                .collect::<std::collections::BTreeSet<_>>()
        );
    }
    assert_eq!(
        runtime.finalized_topology_threshold_candidates.len(),
        diagram.topology_threshold_candidates().len()
    );
    for (runtime, source) in runtime
        .finalized_topology_threshold_candidates
        .iter()
        .zip(diagram.topology_threshold_candidates())
    {
        assert_eq!(
            half_edges(&runtime.left),
            source
                .left
                .iter()
                .copied()
                .collect::<std::collections::BTreeSet<_>>()
        );
        assert_eq!(
            half_edges(&runtime.right),
            source
                .right
                .iter()
                .copied()
                .collect::<std::collections::BTreeSet<_>>()
        );
        assert_eq!(
            half_edges(&runtime.cut.left),
            source
                .cut
                .iter()
                .copied()
                .collect::<std::collections::BTreeSet<_>>()
        );
    }
}

#[test]
fn native_amplitude_runtime_enrichment_preserves_every_graph_coordinate() {
    use feynkit_generator::{GenerationOptions, Process};
    test_initialise().unwrap();
    let model = std::sync::Arc::new(crate::utils::load_generic_model("scalars"));
    let generated = Process::new(["scalar_1"], ["scalar_1"])
        .generate_diagrams(
            model,
            &GenerationOptions::default()
                .with_loop_count(1, 1)
                .unwrap()
                .threads(1)
                .max_vertices(2),
        )
        .unwrap();
    assert!(!generated.diagrams.is_empty());
    for diagram in generated.diagrams {
        assert_native_runtime_parity(&diagram);
    }
}

#[test]
fn native_cross_section_runtime_enrichment_preserves_cuts_and_positive_external_flow() {
    use feynkit_generator::{GenerationOptions, Process};
    test_initialise().unwrap();
    let model = std::sync::Arc::new(crate::utils::load_generic_model("scalars"));
    let generated = Process::new(["scalar_1"], ["scalar_1", "scalar_1"])
        .generate_cross_section(
            model,
            &GenerationOptions::default()
                .with_loop_count(1, 1)
                .unwrap()
                .threads(1)
                .max_vertices(2),
        )
        .unwrap();
    assert!(!generated.diagrams.is_empty());
    for diagram in generated.diagrams {
        assert!(!diagram.cuts().is_empty());
        for (slot, edge) in diagram
            .loop_momentum_basis()
            .external_edges
            .iter()
            .enumerate()
        {
            assert_eq!(
                diagram.loop_momentum_basis().edge_signatures[edge]
                    .external
                    .get(slot),
                Some(feynkit_kinematics::SignOrZero::Plus)
            );
        }
        assert_native_runtime_parity(&diagram);
    }
}

#[test]
fn native_compton_runtime_enrichment_preserves_sewn_fermions() {
    use feynkit_generator::{GenerationFilter, GenerationOptions, Process};
    test_initialise().unwrap();
    let model = std::sync::Arc::new(
        feynkit_model::Model::from_json(include_str!(
            "../../../../feynkit-model/tests/fixtures/sm.json"
        ))
        .unwrap(),
    );

    for pdg in [11_i64, -11] {
        let generated = Process::new([pdg, 22], [pdg, 22])
            .generate_cross_section(
                model.clone(),
                &GenerationOptions::default()
                    .with_loop_count(1, 1)
                    .unwrap()
                    .threads(1)
                    .max_vertices(4)
                    .with_graph_filter(GenerationFilter::VertexAllow(vec!["V_98".into()])),
            )
            .unwrap();
        assert_eq!(generated.diagrams.len(), 4);
        for diagram in generated.diagrams {
            assert_native_runtime_parity(&diagram);
        }
    }
}

#[test]
fn native_runtime_enrichment_preserves_explicit_loop_order() {
    use feynkit_graph::{DiagramVertex, ExternalState, FeynmanDiagram};
    use symbolica::atom::Atom;
    test_initialise().unwrap();
    let model = std::sync::Arc::new(crate::utils::load_generic_model("scalars"));
    let particle = model.particle_id("scalar_1").unwrap();
    let mut builder = FeynmanDiagram::builder(model, "ordered_self_loops");
    let node = builder.add_vertex(DiagramVertex {
        name: "vertex".into(),
        interaction: None,
        numerator: super::NumeratorInterface::admit(Atom::one(), None).unwrap(),
    });
    let mut incoming = DiagramEdge::new(particle, false);
    incoming.external = Some(feynkit_graph::ExternalLeg {
        name: "incoming".into(),
        index: 0,
        state: ExternalState::Incoming,
        connection: 0,
    });
    let mut outgoing = DiagramEdge::new(particle, false);
    outgoing.external = Some(feynkit_graph::ExternalLeg {
        name: "outgoing".into(),
        index: 1,
        state: ExternalState::Outgoing,
        connection: 1,
    });
    builder.add_edge(None, Some(node), incoming).unwrap();
    builder.add_edge(Some(node), None, outgoing).unwrap();
    builder
        .add_edge(node, node, DiagramEdge::new(particle, false))
        .unwrap();
    builder
        .add_edge(node, node, DiagramEdge::new(particle, false))
        .unwrap();
    let diagram = builder.build().unwrap();
    let mut selected = diagram.loop_momentum_basis().loop_edges.clone();
    assert_eq!(selected.len(), 2);
    selected.reverse();
    let diagram = diagram.with_loop_momentum_edges(&selected).unwrap();
    assert_eq!(diagram.loop_momentum_basis().loop_edges, selected);
    assert_native_runtime_parity(&diagram);
}

#[test]
fn native_subgraph_routing_matches_runtime_for_empty_and_disconnected_selections() {
    use crate::graph::LMBext;
    use feynkit_graph::{DiagramVertex, FeynmanDiagram};
    use linnet::half_edge::subgraph::{ModifySubSet, SuBitGraph};
    use symbolica::atom::Atom;
    test_initialise().unwrap();
    let model = std::sync::Arc::new(crate::utils::load_generic_model("scalars"));
    let particle = model.particle_id("scalar_1").unwrap();
    let mut builder = FeynmanDiagram::builder(model, "disconnected_selections");
    let nodes = (0..4)
        .map(|index| {
            builder.add_vertex(DiagramVertex {
                name: format!("v{index}"),
                interaction: None,
                numerator: super::NumeratorInterface::admit(Atom::one(), None).unwrap(),
            })
        })
        .collect::<Vec<_>>();
    for (index, state, source, target) in [
        (
            0,
            feynkit_graph::ExternalState::Incoming,
            None,
            Some(nodes[0]),
        ),
        (
            1,
            feynkit_graph::ExternalState::Outgoing,
            Some(nodes[3]),
            None,
        ),
    ] {
        let mut edge = DiagramEdge::new(particle, false);
        edge.external = Some(feynkit_graph::ExternalLeg {
            name: format!("external{index}"),
            index,
            state,
            connection: index,
        });
        builder.add_edge(source, target, edge).unwrap();
    }
    for (source, target) in [(0, 1), (0, 1), (1, 2), (2, 3), (2, 3)] {
        builder
            .add_edge(
                nodes[source],
                nodes[target],
                DiagramEdge::new(particle, false),
            )
            .unwrap();
    }
    let diagram = builder.build().unwrap();
    let runtime = Graph::from_feynkit(&diagram, None, true).unwrap();
    let empty: SuBitGraph = diagram.underlying().empty_subgraph();
    let mut disconnected = empty.clone();
    for edge in [2, 3, 5, 6] {
        disconnected.add(diagram.underlying()[&EdgeIndex(edge)].1);
    }
    let mut partial = empty.clone();
    for edge in [2, 3] {
        partial.add(diagram.underlying()[&EdgeIndex(edge)].1);
    }
    for selected in [empty, partial, disconnected] {
        let native = diagram
            .momentum_basis_of(&selected)
            .unwrap()
            .to_routing(diagram.underlying());
        let reference: feynkit_graph::routing::MomentumBasis = (&runtime.lmb_of(&selected)).into();
        assert_eq!(
            native.tree.included_iter().collect::<Vec<_>>(),
            reference.tree.included_iter().collect::<Vec<_>>()
        );
        assert_eq!(native.loop_edges, reference.loop_edges);
        assert_eq!(native.ext_edges, reference.ext_edges);
        assert_eq!(native.edge_signatures, reference.edge_signatures);
    }
}

#[path = "finalized_reference.rs"]
mod finalized_reference;

#[test]
fn native_self_energy_tensor_ports_match_runtime_component_interfaces() {
    use crate::numerator::{aind::Aind, symbolica_ext::NumeratorAtomExt};
    use idenso::{dirac::AGS, representations::Bispinor};
    use spenso::{
        network::library::symbolic::ETS,
        structure::{TensorStructure, slot::IsAbstractSlot},
    };
    use symbolica::function;

    test_initialise().unwrap();
    let model = crate::utils::load_generic_model("sm");
    let source = r#"digraph port_self_energy {
        projector=1
        ext[style=invis]
        ext -> a[id=0 particle=t]
        a -> b[id=1 particle=t lmb_id=0]
        a -> b[id=2 particle=g]
        b -> ext[id=3 particle=t]
    }"#;
    let graph = Graph::import_dot(source, &model).unwrap().remove(0);
    let numerator = graph
        .numerator(&graph.full_filter(), &graph.empty_subgraph())
        .unwrap()
        .get_single_atom()
        .unwrap();
    let mut source_ports = numerator.parse_into_net().unwrap().graph.dangling_indices();
    source_ports.sort();
    let external = graph.external_filter::<linnet::half_edge::subgraph::SuBitGraph>();
    let mut runtime_ports = Vec::new();
    for hedge in external.included_iter() {
        let data = &graph.underlying[hedge];
        runtime_ports.extend(
            data.num_indices
                .spin_indices
                .vertex_indices
                .external_structure_iter(),
        );
        runtime_ports.extend(
            data.num_indices
                .color_indices
                .vertex_indices
                .external_structure_iter(),
        );
        let spin = data
            .edge_spin_slots()
            .next()
            .expect("a top boundary has one spin port");
        assert_eq!(spin.aind, Aind::Hedge(hedge.0 as u16, 1));
        assert!(
            numerator.contains(spin.to_atom()),
            "the component port must occur in its source factor"
        );
        let dummy = Bispinor {}
            .new_rep(4)
            .to_symbolic([Atom::var(symbol!("port_interface::dummy"))]);
        let port = spin.to_atom();
        let projector = (function!(ETS.metric, &port, &dummy)
            + function!(AGS.gamma0, &port, &dummy))
            / Atom::num(2);
        let projected = projector
            * numerator
                .replace(port.to_pattern())
                .with(dummy.to_pattern());
        let mut projected_ports = projected.parse_into_net().unwrap().graph.dangling_indices();
        projected_ports.sort();
        assert_eq!(
            projected_ports, source_ports,
            "ordered projector insertion cannot create a phantom port"
        );
    }
    runtime_ports.sort();
    assert_eq!(
        runtime_ports, source_ports,
        "spin and oriented color interfaces must both agree"
    );

    // A literal artifact owns its supplied labels, including the zero-based
    // labels of hand-authored numerators. Reindex complete local factors only.
    let reindex = |atom: &Atom| {
        (0..graph.underlying.n_hedges()).fold(atom.clone(), |atom, hedge| {
            atom.replace(Atom::from(Aind::Hedge(hedge as u16, 1)).to_pattern())
                .with(Atom::from(Aind::Hedge(hedge as u16, 0)).to_pattern())
        })
    };
    let mut literal = graph.clone();
    literal.underlying = graph.underlying.map_data_ref(
        |_, _, vertex| {
            let mut vertex = vertex.clone();
            vertex.num.value = super::NumeratorInterface::admit(
                reindex(&super::NumeratorInterface::export(&vertex.num.value).0),
                None,
            )
            .unwrap()
            .try_into_indexed()
            .unwrap();
            vertex
        },
        |_, _, _, edge| {
            edge.map(|edge| {
                let mut edge = edge.clone();
                edge.num.value = super::NumeratorInterface::admit(
                    reindex(&super::NumeratorInterface::export(&edge.num.value).0),
                    None,
                )
                .unwrap()
                .try_into_indexed()
                .unwrap();
                edge
            })
        },
        |_, data| data.clone(),
    );
    let restored = Graph::import_dot(
        &literal.dot_serialize(&DotExportSettings::default()),
        &model,
    )
    .unwrap()
    .remove(0);
    for hedge in external.included_iter() {
        let port = restored.underlying[hedge].edge_spin_slots().next().unwrap();
        assert_eq!(port.aind, Aind::Hedge(hedge.0 as u16, 0));
        assert!(
            restored
                .numerator(&restored.full_filter(), &restored.empty_subgraph())
                .unwrap()
                .get_single_atom()
                .unwrap()
                .contains(port.to_atom())
        );
    }

    let hedge = external.included_iter().next().unwrap();
    let [first, second] = [0, 1].map(|local| {
        Bispinor {}
            .new_rep(4)
            .to_symbolic([Atom::from(Aind::Hedge(hedge.0 as u16, local))])
    });
    literal.global_prefactor.num = literal
        .global_prefactor
        .num
        .multiply(
            super::NumeratorInterface::admit(function!(ETS.metric, first, second), None)
                .unwrap()
                .try_into_indexed()
                .unwrap(),
        )
        .unwrap();
    let error = Graph::import_dot(
        &literal.dot_serialize(&DotExportSettings::default()),
        &model,
    )
    .err()
    .expect("conflicting literal labels must not select a guessed port");
    assert!(
        error
            .to_string()
            .contains("ambiguous literal tensor interface"),
        "{error:?}"
    );

    literal.global_prefactor.num = super::NumeratorInterface::admit(Atom::one(), None)
        .unwrap()
        .try_into_indexed()
        .unwrap();
    literal.underlying = literal.underlying.map_data_ref(
        |_, _, vertex| {
            let mut vertex = vertex.clone();
            vertex.num.value = super::NumeratorInterface::admit(Atom::one(), None)
                .unwrap()
                .try_into_indexed()
                .unwrap();
            vertex
        },
        |_, _, _, edge| {
            edge.map(|edge| {
                let mut edge = edge.clone();
                edge.num.value = super::NumeratorInterface::admit(Atom::one(), None)
                    .unwrap()
                    .try_into_indexed()
                    .unwrap();
                edge
            })
        },
        |_, data| data.clone(),
    );
    let scalar = Graph::import_dot(
        &literal.dot_serialize(&DotExportSettings::default()),
        &model,
    )
    .unwrap()
    .remove(0);
    for hedge in external.included_iter() {
        assert!(
            scalar.underlying[hedge].edge_spin_slots().next().is_none(),
            "literal scalar fragments cannot manufacture a component spin port"
        );
    }
}

#[test]
fn compact_model_import_preserves_metadata_in_the_finalized_frame() {
    test_initialise().unwrap();
    let model = Arc::new(crate::utils::load_generic_model("scalars"));
    let mut parsed = linnet::parser::DotGraph::from_string(
        r#"digraph mapped_bubble {
        final_state="scalar_1,scalar_1"
        group_id=0
        is_group_master=true
        params="source_weight;source_mass"
        ext [style=invis]
        ext -> a [id=0 particle=scalar_1 is_cut=7]
        a -> b [id=1 particle=scalar_1 lmb_id=0]
        b -> ext [id=2 particle=scalar_1 is_cut=7]
        a -> b [id=3 particle=scalar_1 mass="source_mass"]
    }"#,
    )
    .unwrap();
    parsed.global_data.statements.insert(
        "threshold_counterterms".into(),
        r#"
schema_version = 1
[[cuts]]
edges = [1, 3]
[[cuts.thresholds]]
edges = [1, 3]
[[cuts.thresholds.counterterms]]
subspace = [3]
parent_lmb = [3]
"#
        .into(),
    );
    let imported = Graph::from_compact_model_dot(parsed, &model).unwrap();
    assert_eq!(imported.group_id, Some(crate::graph::GroupId(0)));
    assert!(imported.is_group_master);
    assert_eq!(
        imported.param_builder.pairs.additional_params.params.len(),
        2
    );
    let mass = symbol!("gammalooprs::source_mass").to_atom();
    assert_eq!(imported.underlying[EdgeIndex(2)].mass_atom(&model), mass);
    let energy = imported
        .param_builder
        .reps
        .iter()
        .find(|entry| entry.lhs == GS.ose(EdgeIndex(2)))
        .expect("the remapped loop edge has a registered energy");
    let spatial_square = Atom::add_many(
        (1..4).map(|axis| symbolica::function!(GS.emr_mom, 2, GS.cind(axis)).pow(2)),
    );
    assert_eq!(energy.rhs, (mass.pow(2) + spatial_square).pow((1, 2)));
    let cut = &imported.threshold_counterterms.cuts[0];
    assert_eq!(cut.edges, [EdgeIndex(1), EdgeIndex(2)]);
    assert_eq!(cut.thresholds[0].edges, [EdgeIndex(1), EdgeIndex(2)]);
    let variant = &cut.thresholds[0].counterterms[0];
    assert_eq!(variant.subspace.as_ref().unwrap(), &[EdgeIndex(2)]);
    assert_eq!(variant.parent_lmb.as_ref().unwrap(), &[EdgeIndex(2)]);
    assert!(!imported.finalized_cuts.is_empty());
}

#[test]
fn compact_qcd_import_instantiates_rules_and_retains_explicit_fragments() {
    use feynkit_generator::FeynmanDiagramRulesExt;
    test_initialise().unwrap();
    let model = crate::utils::load_generic_model("sm");
    let source = r#"digraph physical_top_self_energy {
        ext [style=invis]
        ext -> a [id=0 particle=t]
        a -> b [id=1 particle=t lmb_id=0]
        a -> b [id=2 particle=g]
        b -> ext [id=3 particle=t]
    }"#;
    let topology =
        feynkit_graph::FeynmanDiagram::from_dot(std::sync::Arc::new(model.clone()), source)
            .unwrap();
    assert_eq!(topology.numerator().expression(), &Atom::one());
    let reference = topology.apply_feynman_rules().unwrap();
    let imported = Graph::import_dot(source, &model).unwrap().remove(0);
    assert_ne!(reference.numerator().expression(), &Atom::one());
    assert_eq!(
        imported
            .numerator(&imported.full_filter(), &imported.empty_subgraph())
            .unwrap()
            .get_single_atom()
            .unwrap(),
        super::NumeratorInterface::export(reference.numerator()).0
    );
    assert_eq!(
        imported.global_prefactor.projector,
        reference
            .external_state_projector()
            .unwrap()
            .try_into_indexed()
            .unwrap()
    );
    assert!(!imported.global_prefactor.projector.expression().is_one());
    let supplied = source.replace(
        "ext [style=invis]",
        "projector=1; a[num=7]; ext [style=invis]",
    );
    let explicit = Graph::import_dot(&supplied, &model).unwrap().remove(0);
    assert!(explicit.global_prefactor.projector.expression().is_one());
    assert_eq!(
        explicit.underlying[linnet::half_edge::NodeIndex(0)]
            .num
            .value
            .expression(),
        &Atom::num(7)
    );
    assert!(
        !explicit.underlying[EdgeIndex(1)]
            .num
            .value
            .expression()
            .is_one()
    );
}

#[test]
fn compact_gamma_loop_indices_bind_to_native_rule_ports() {
    test_initialise().unwrap();
    let model = crate::utils::load_generic_model("sm");
    let source =
        include_str!("../../../../../tests/resources/graphs/local_ir_gluon_self_energy.dot");
    let qualified = Graph::import_dot(source, &model).unwrap().remove(0);
    let shorthand = source.replace("gammalooprs::", "").replace("spenso::", "");
    let unqualified = Graph::import_dot(&shorthand, &model).unwrap().remove(0);
    // This explicitly supplied gluon projector closes the independently
    // instantiated color and Lorentz ports; disconnected copies of either
    // interface would fail exact network closure.
    qualified.validate_full_numerator_tensor_network().unwrap();
    unqualified
        .validate_full_numerator_tensor_network()
        .unwrap();
    assert_eq!(qualified.global_prefactor, unqualified.global_prefactor);
    let projector = super::NumeratorInterface::export(&qualified.global_prefactor.projector).0;
    for hedge in qualified
        .external_filter::<linnet::half_edge::subgraph::SuBitGraph>()
        .included_iter()
    {
        let native = Atom::from(crate::numerator::aind::Aind::Hedge(hedge.0 as u16, 1));
        let source = Atom::from(crate::numerator::aind::Aind::Hedge(hedge.0 as u16, 0));
        assert!(projector.contains(&native));
        assert!(!projector.contains(&source));
    }
}

#[test]
fn compact_sewn_projector_uses_the_source_half_edge_chart() {
    test_initialise().unwrap();
    let model = Arc::new(crate::utils::load_generic_model("sm"));
    let mut source = linnet::parser::DotGraph::from_string(
        r#"digraph sewn_top_self_energy {
        final_state="t,g"
        ext[style=invis]
        ext -> a[id=0 particle=t is_cut=7]
        a -> b[id=1 particle=t lmb_id=0]
        b -> ext[id=2 particle=t is_cut=7]
        a -> b[id=3 particle=g]
    }"#,
    )
    .unwrap();
    let automatic = Graph::from_compact_model_dot(source.clone(), &model).unwrap();
    let mut projector = Atom::one();
    let mut color_indices = [None, None];
    for (pair, edge, _) in source.iter_edges() {
        if let HedgePair::Unpaired { hedge, flow } = pair {
            let side = usize::from(flow == Flow::Sink);
            color_indices[side] = Some(Atom::from(Aind::Hedge(hedge.0 as u16, 0)));
            let slot = Bispinor {}
                .new_rep(4)
                .to_symbolic([Atom::from(Aind::Hedge(hedge.0 as u16, 0))]);
            projector *= function!(
                if flow == Flow::Sink { GS.u } else { GS.ubar },
                edge.0,
                slot
            );
        }
    }
    // Explicit overrides stay spin-only unless they supply color completeness.
    let mut spin_only_source = source.clone();
    spin_only_source
        .global_data
        .statements
        .insert("projector".into(), projector.to_canonical_string());
    let spin_only = Graph::from_compact_model_dot(spin_only_source, &model).unwrap();
    assert_eq!(spin_only.global_prefactor.projector.rank(), 2);
    assert_eq!(automatic.global_prefactor.projector.rank(), 4);
    assert_ne!(
        spin_only.global_prefactor.projector,
        automatic.global_prefactor.projector
    );

    // Match the automatic projector using the original source half-edge owners,
    // before the importer transports them into the sewn graph.
    projector *= ColorSum::new(model.particle("t").unwrap())
        .unwrap()
        .expression(color_indices.map(|index| index.expect("both source color owners")));
    source
        .global_data
        .statements
        .insert("projector".into(), projector.to_canonical_string());
    let explicit = Graph::from_compact_model_dot(source, &model).unwrap();
    assert_eq!(
        explicit.global_prefactor.projector, automatic.global_prefactor.projector,
        "supplied wavefunctions and color identity must follow source incidence through sewing"
    );
    assert_eq!(explicit.loop_momentum_basis, automatic.loop_momentum_basis);
    assert_eq!(
        explicit
            .numerator(&explicit.full_filter(), &explicit.empty_subgraph())
            .unwrap()
            .get_single_atom()
            .unwrap(),
        automatic
            .numerator(&automatic.full_filter(), &automatic.empty_subgraph())
            .unwrap()
            .get_single_atom()
            .unwrap()
    );
}

#[test]
fn full_numerator_requires_one_q3_structure_argument() {
    test_initialise().unwrap();
    let mut graph: Graph = crate::graph::Graph::import_dot(
        stringify!(
        digraph q3_validation {
            edge [pdg=1000]
            ext [style=invis]
            ext -> v4
            ext -> v5
            v6 -> ext
            v5 -> v4 [lmb_id=0]
            v6 -> v5
            v4 -> v6
        }),
        &crate::utils::load_generic_model("scalars"),
    )
    .map(|mut graphs| {
        assert_eq!(graphs.len(), 1);
        graphs.remove(0)
    })
    .unwrap();

    graph.overall_factor = GS.emr_vec.call_args([Atom::num(3)]);
    let error = graph.validate_full_numerator_tensor_network().unwrap_err();
    assert!(
        error
            .to_string()
            .contains("Q3 in graph 'q3_validation' must have exactly two arguments"),
        "unexpected Q3 arity error: {error:?}"
    );

    graph.overall_factor = GS
        .emr_vec
        .call_args([Atom::var(symbol!("invalid_q3_edge")), GS.cind(1)]);
    let error = graph.validate_full_numerator_tensor_network().unwrap_err();
    assert!(
        error
            .to_string()
            .contains("found non-canonical edge argument invalid_q3_edge"),
        "unexpected Q3 edge error: {error:?}"
    );

    graph.overall_factor = GS.emr_vec(EdgeIndex(3), Atom::var(symbol!("invalid_q3_structure")));
    let error = graph.validate_full_numerator_tensor_network().unwrap_err();
    assert!(
        error
            .to_string()
            .contains("found non-canonical second argument invalid_q3_structure"),
        "unexpected Q3 structure error: {error:?}"
    );

    graph.overall_factor = GS.emr_vec(EdgeIndex(3), Minkowski {}.new_rep(3).to_symbolic([]));
    let error = graph.validate_full_numerator_tensor_network().unwrap_err();
    assert!(
        error
            .to_string()
            .contains("found non-canonical second argument"),
        "unexpected Q3 dimension error: {error:?}"
    );

    let out_of_range_edge = EdgeIndex(graph.underlying.n_edges());
    graph.overall_factor = GS.emr_vec(out_of_range_edge, Minkowski {}.new_rep(4).to_symbolic([]));
    let error = graph.validate_full_numerator_tensor_network().unwrap_err();
    assert!(
        error.to_string().contains(&format!(
            "found edge ID {} outside the valid range 0..{}",
            out_of_range_edge.0,
            graph.underlying.n_edges(),
        )),
        "unexpected out-of-range Q3 edge error: {error:?}"
    );

    graph.overall_factor = GS.emr_mom(out_of_range_edge, GS.cind(1));
    let error = graph.validate_full_numerator_tensor_network().unwrap_err();
    assert!(
        error.to_string().contains(&format!(
            "found edge ID {} outside the valid range 0..{}",
            out_of_range_edge.0,
            graph.underlying.n_edges(),
        )),
        "unexpected out-of-range Q edge error: {error:?}"
    );

    let minkowski = Minkowski {}.new_rep(4).to_symbolic([]);
    let represented = GS.emr_vec(EdgeIndex(3), minkowski);
    graph.overall_factor = SPENSO_TAG.dot.call_args([represented.clone(), represented]);
    graph.validate_full_numerator_tensor_network().unwrap();

    let indexed_minkowski = Minkowski {}
        .new_rep(4)
        .to_symbolic([Atom::var(symbol!("q3_validator_mu"))]);
    let indexed = GS.emr_vec(EdgeIndex(3), indexed_minkowski);
    graph.overall_factor = &indexed * &indexed;
    graph.validate_full_numerator_tensor_network().unwrap();

    graph.overall_factor = GS.emr_vec(EdgeIndex(3), GS.cind(1));
    assert_eq!(
        graph.overall_factor,
        GS.emr_mom(EdgeIndex(3), GS.cind(1)),
        "a transient tensor-network Q3 component must normalize immediately",
    );

    let abstract_slot = Minkowski {}.new_rep(4).to_symbolic([Atom::num(1)]);
    graph.overall_factor = Atom::one();
    graph.global_prefactor.num =
        super::NumeratorInterface::admit(GS.emr_vec(EdgeIndex(3), abstract_slot), None)
            .unwrap()
            .try_into_indexed()
            .unwrap();
    let error = graph.validate_full_numerator_tensor_network().unwrap_err();
    assert!(
        error
            .to_string()
            .contains("Full numerator still has dangling tensor indices"),
        "a numeric Minkowski index must be validated as an abstract index: {error:?}",
    );
    assert!(
        graph
            .global_prefactor
            .num
            .expression()
            .contains_symbol(GS.emr_vec)
            && !graph
                .global_prefactor
                .num
                .expression()
                .contains_symbol(GS.emr_mom),
        "a numeric Minkowski index must remain an abstract Q3 label, not normalize to a Q component",
    );

    graph.global_prefactor.num = super::NumeratorInterface::admit(Atom::one(), None)
        .unwrap()
        .try_into_indexed()
        .unwrap();

    for malformed_component in [
        AIND_SYMBOLS.cind.call_args([Atom::num(-1)]),
        AIND_SYMBOLS.cind.call_args([Atom::num(4)]),
        AIND_SYMBOLS.cind.call_args([Atom::num(1), Atom::num(2)]),
    ] {
        graph.overall_factor = GS.emr_vec(EdgeIndex(3), malformed_component);
        let error = graph.validate_full_numerator_tensor_network().unwrap_err();
        assert!(
            error
                .to_string()
                .contains("found non-canonical second argument"),
            "unexpected malformed Q3 component error: {error:?}",
        );
    }

    let wrapper = symbol!("q3_validation_wrapper");
    let scalar = Atom::var(symbol!("q3_validation_scalar"));
    let malformed_q3 = GS.emr_vec.call_args([Atom::num(3)]);
    for nested in [
        wrapper.call_args([malformed_q3.clone()]),
        wrapper.call_args([malformed_q3.pow(2)]),
        wrapper.call_args([&malformed_q3 + &scalar]),
        wrapper.call_args([&malformed_q3 * &scalar]),
    ] {
        graph.overall_factor = nested;
        let error = graph.validate_spatial_momentum_convention().unwrap_err();
        assert!(
            error.to_string().contains("Q3 in graph 'q3_validation'"),
            "nested factorized payload must retain Q3 validation: {error:?}",
        );
    }

    let malformed_q = FunctionBuilder::new(GS.emr_mom).finish();
    graph.overall_factor = wrapper.call_args([&malformed_q3 + &malformed_q.pow(2)]);
    let error = graph.validate_spatial_momentum_convention().unwrap_err();
    assert!(
        error.to_string().contains("Spatial momentum Q3"),
        "the Q3 pass must retain priority over malformed Q: {error:?}",
    );

    graph.global_prefactor.num =
        super::NumeratorInterface::admit(GS.emr_mom(out_of_range_edge, GS.cind(1)), None)
            .unwrap()
            .try_into_indexed()
            .unwrap();
    graph.overall_factor = malformed_q3.clone();
    let error = graph.validate_spatial_momentum_convention().unwrap_err();
    assert!(
        error.to_string().contains("Spatial momentum Q3"),
        "Q3 source validation must precede Q bounds in a retained tensor: {error:?}",
    );
    graph.global_prefactor.num = super::NumeratorInterface::admit(Atom::one(), None)
        .unwrap()
        .try_into_indexed()
        .unwrap();

    let nested_q = wrapper.call_args([scalar.pow(malformed_q)]);
    graph.overall_factor = nested_q.clone();
    let error = graph.validate_spatial_momentum_convention().unwrap_err();
    assert!(
        error.to_string().contains("found no edge argument"),
        "a malformed Q in a power exponent must remain visible: {error:?}",
    );

    graph.overall_factor = Atom::one();
    for attribute in ["num", "projector"] {
        let mut source =
            linnet::parser::DotGraph::from_string(graph.dot_serialize(&Default::default()))
                .unwrap();
        source
            .global_data
            .statements
            .insert(attribute.into(), nested_q.to_canonical_string());
        let error = Graph::from_finalized_runtime_dot(source, &graph.model)
            .err()
            .expect("malformed raw global momentum must be rejected");
        assert!(
            error.to_string().contains("found no edge argument"),
            "malformed raw global {attribute} must retain source validation: {error:?}"
        );
    }

    // Component normalization happens before either traversal sees the atom.
    let component = GS.emr_vec(out_of_range_edge, GS.cind(1));
    assert_eq!(component, GS.emr_mom(out_of_range_edge, GS.cind(1)));
    graph.overall_factor = wrapper.call_args([component]);
    let error = graph.validate_spatial_momentum_convention().unwrap_err();
    assert!(
        error.to_string().contains("Momentum Q in graph"),
        "a normalized Q3 component must be checked as Q: {error:?}",
    );

    // Validate the normalized product, including cancellation and annihilation.
    graph.overall_factor = &malformed_q3 - &malformed_q3;
    graph.validate_spatial_momentum_convention().unwrap();
    graph.overall_factor = malformed_q3;
    graph.global_prefactor.num = super::NumeratorInterface::admit(Atom::Zero, None)
        .unwrap()
        .try_into_indexed()
        .unwrap();
    graph.validate_spatial_momentum_convention().unwrap();
}

#[test]
fn graph_set_import_enforces_the_q3_convention_without_tensor_closure() {
    test_initialise().unwrap();
    for numerator in [
        r#"num = "gammalooprs::Q3(0)""#,
        r#"edge [num = "gammalooprs::Q3(0)"]"#,
        r#"node [num = "gammalooprs::Q3(0)"]"#,
    ] {
        let malformed = format!(
            r#"
            digraph q3_graph_set_validation {{
                {numerator}
                edge [pdg=1000]
                ext [style=invis num=1]
                ext -> v4 [num=1]
                ext -> v5 [num=1]
                v6 -> ext [num=1]
                v5 -> v4 [lmb_id=0]
                v6 -> v5
                v4 -> v6
            }}
            "#
        );

        let error = crate::graph::Graph::import_dot(
            &malformed,
            &crate::utils::load_generic_model("scalars"),
        )
        .err()
        .expect("multi-graph imports must reject the obsolete one-argument Q3 form");
        assert!(
            format!("{error:#}")
                .contains("Q3 in graph 'q3_graph_set_validation' must have exactly two arguments"),
            "unexpected graph-set Q3 validation error: {error:?}"
        );
    }
}

#[test]
fn hedge_payload_does_not_require_dod() {
    test_initialise().unwrap();
    let graph: Graph = crate::finalized_runtime_dot!(digraph missing_hedge_dod{
    graph [projector=1]
                   ext_in [style=invis]
                   ext_out [style=invis]
                   A [num=1 dod=0]
                   ext_in -> A [name=e_in num=1 dod=-2 sink="{ufo_order:0}"]
                   A -> ext_out [name=e_out num=1 dod=-2 source="{ufo_order:1}"]
               })
    .unwrap();

    let mut orders = graph
        .underlying
        .iter_hedges()
        .map(|(_, hedge)| {
            assert!(!hedge.ufo_order.autogenerated);
            hedge.ufo_order.value
        })
        .collect::<Vec<_>>();
    orders.sort();
    assert_eq!(orders, vec![0, 1]);
    assert_eq!(graph.underlying[NodeIndex(0)].dod.value, 0);
    assert!(!graph.underlying[NodeIndex(0)].dod.autogenerated);
    for edge in [EdgeIndex(0), EdgeIndex(1)] {
        assert_eq!(graph.underlying[edge].dod.value, -2);
        assert!(!graph.underlying[edge].dod.autogenerated);
    }
}

#[test]
fn initial_state_cut_permutation_preserves_specified_loop_edges() {
    test_initialise().unwrap();
    let graph = Graph::import_dot(
        stringify!(digraph cut_lmb_permutation {
            graph [projector=1 final_state="scalar_1,scalar_1,scalar_1"]
            edge [num=1 particle=scalar_1]
            node [num=1]
            a -> b [id=0 name=first_loop lmb_id=0]
            a -> b [id=1 name=second_loop lmb_id=1]
            a -> b [id=2]
            ext [style=invis]
            ext -> a [id=3 is_cut=0]
            b -> ext [id=4 is_cut=0]
            ext -> a [id=5 is_cut=1]
            b -> ext [id=6 is_cut=1]
        }),
        &crate::utils::load_generic_model("scalars"),
    )
    .unwrap()
    .remove(0);

    assert_eq!(
        graph.loop_momentum_basis.ext_edges.raw,
        [EdgeIndex(0), EdgeIndex(1)]
    );
    for (loop_id, name) in ["first_loop", "second_loop"].into_iter().enumerate() {
        assert_eq!(
            graph.loop_momentum_basis.loop_edges[LoopIndex(loop_id)],
            graph.edge_name_to_index(name).unwrap()
        );
    }
}

#[test]
fn missing_vertex_dod_is_autogenerated() {
    test_initialise().unwrap();
    let graph: Graph = crate::finalized_runtime_dot!(digraph missing_vertex_dod{
    graph [projector=1]
                   ext_in [style=invis]
                   ext_out [style=invis]
                   A [num=1]
                   ext_in -> A [name=e_in num=1 dod=-2 sink="{ufo_order:0,dod:-2}"]
                   A -> ext_out [name=e_out num=1 dod=-2 source="{ufo_order:1,dod:-2}"]
               })
    .unwrap();

    let dod = &graph.underlying[NodeIndex(0)].dod;
    assert_eq!(dod.value, 0);
    assert!(dod.autogenerated);
}

#[test]
fn open_fundamental_color_requires_an_explicit_projector() {
    test_initialise().unwrap();
    let mut graph: Graph = crate::graph::Graph::import_dot(stringify!(
        digraph open_fundamental_color {
            num = "1/3*spenso::g(spenso::dind(spenso::cof(3,gammalooprs::hedge(0))),spenso::cof(3,gammalooprs::hedge(1)))"
            ext [style=invis]

            ext -> v1:0 [id=0 particle=d]
            v2:1 -> ext [id=1 particle=d]
            v1:2 -> v2:3 [id=2 particle=d lmb_id=0]
            v1:4 -> v2:5 [id=3 particle=g]
        }
    ), &crate::utils::load_generic_model("sm")).map(|mut graphs| { assert_eq!(graphs.len(),1); graphs.remove(0) })
    .unwrap();

    graph.validate_full_numerator_tensor_network().unwrap();
    graph.global_prefactor.num = super::NumeratorInterface::admit(Atom::one(), None)
        .unwrap()
        .try_into_indexed()
        .unwrap();
    let error = graph.validate_full_numerator_tensor_network().unwrap_err();
    assert!(
        error
            .to_string()
            .contains("Full numerator still has dangling tensor indices"),
        "removing delta_i^j/N_c must expose the open fundamental color string: {error:?}"
    );
}

#[test]
fn vacuum_loop_edges_must_leave_a_spanning_forest() {
    test_initialise().unwrap();
    let graph: eyre::Result<Graph> = crate::finalized_runtime_dot!(digraph invalid_vacuum_basis {
 graph [projector=1]
        edge [num=1 mass=2]
        node [num=1]
        a -> b [id=0 lmb_id=0 source="{ufo_order:0}" sink="{ufo_order:0}"]
        b -> a [id=1 lmb_id=1 source="{ufo_order:1}" sink="{ufo_order:1}"]
    }, &crate::utils::load_generic_model("sm"));
    let error = graph
        .err()
        .expect("an overcomplete loop basis must be rejected");
    assert!(
        format!("{error:?}").contains("must label exactly 1 loop edges"),
        "unexpected basis-validation error: {error:?}"
    );
}

#[test]
fn vacuum_tadpoles_keep_all_loop_generators_without_external_legs() {
    use linnet::half_edge::subgraph::SubSetLike;

    test_initialise().unwrap();
    let graphs: Vec<Graph> = crate::finalized_runtime_dot!(
        digraph canonical_vacuum {
 graph [projector=1]
            edge [num=1 mass=2]
            node [num=1]
            a -> a [id=0 lmb_id=0 source="{ufo_order:0}" sink="{ufo_order:1}"]
            a -> a [id=1 lmb_id=1 source="{ufo_order:2}" sink="{ufo_order:3}"]
        }
        digraph specified_vacuum {
 graph [projector=1]
            edge [num=1 mass=2]
            node [num=1]
            a -> a [id=0 lmb_id=1 source="{ufo_order:4}" sink="{ufo_order:5}"]
            a -> a [id=1 lmb_id=0 source="{ufo_order:6}" sink="{ufo_order:7}"]
        }
        digraph disconnected_vacuum {
 graph [projector=1]
            edge [num=1 mass=2]
            node [num=1]
            a -> a [id=0 lmb_id=1 source="{ufo_order:8}" sink="{ufo_order:9}"]
            b -> b [id=1 lmb_id=0 source="{ufo_order:0}" sink="{ufo_order:1}"]
        }
    , &crate::utils::load_generic_model("sm"))
    .unwrap();

    for (graph, expected_edges) in graphs.iter().zip([[0, 1], [1, 0], [1, 0]]) {
        let lmb = &graph.loop_momentum_basis;
        assert!(graph.initial_state_cut.is_empty());
        assert!(lmb.tree.is_empty());
        assert!(lmb.ext_edges.is_empty());
        assert_eq!(lmb.loop_edges.raw, expected_edges.map(EdgeIndex));
        for (loop_id, edge) in lmb.loop_edges.iter().enumerate() {
            let signature = &lmb.edge_signatures[*edge];
            assert!(signature.external.is_empty());
            assert_eq!(
                signature
                    .internal
                    .iter()
                    .map(|sign| *sign * 1_i32)
                    .collect::<Vec<_>>(),
                (0..2)
                    .map(|index| i32::from(index == loop_id))
                    .collect::<Vec<_>>()
            );
        }
        let exported = graph.dot_serialize(&DotExportSettings::default());
        let reparsed: Graph = exported
            .into_finalized_runtime_graph(&crate::utils::load_generic_model("sm"))
            .unwrap();
        assert_eq!(reparsed.loop_momentum_basis, *lmb);
    }
}

#[derive(Debug, PartialEq, Eq)]
struct RuntimeModelBindings {
    vertices: BTreeMap<String, (String, Atom)>,
    edges: BTreeMap<String, (String, i64)>,
}

fn runtime_identity_fixture() -> (Model, Graph, String) {
    runtime_amplitude_export(
        r#"digraph tree {
            ext [style=invis];
            ext -> v1:1 [particle="d"];
            ext -> v3:2 [particle="d~"];
            v1:3 -> ext [particle="a"];
            v2:4 -> ext [particle="a"];
            v3:0 -> ext [particle="a"];
            v1 -> v2 [particle="d"];
            v2 -> v3 [particle="d"];
        }"#,
    )
}

/// A Standard Model amplitude whose vertices each bind a different rule:
/// QCD, electroweak gauge, Yukawa, Higgs-gauge, charged- and neutral-current.
const MANY_RULE_AMPLITUDE: &str = r#"digraph many_rules {
    ext [style=invis];
    ext -> v1:0 [particle="u"];
    ext -> v3:1 [particle="u~"];
    v4:2 -> ext [particle="W-"];
    v5:3 -> ext [particle="b~"];
    v6:4 -> ext [particle="t"];
    v7:5 -> ext [particle="Z"];
    v8:6 -> ext [particle="g"];
    v8:7 -> ext [particle="g"];
    v9:8 -> ext [particle="W+"];
    v9:9 -> ext [particle="W-"];
    v10:10 -> ext [particle="e-"];
    v10:11 -> ext [particle="e+"];
    v1 -> v2 [particle="u"];
    v1 -> v8 [particle="g"];
    v2 -> v3 [particle="u"];
    v2 -> v9 [particle="a"];
    v3 -> v4 [particle="Z"];
    v4 -> v5 [particle="W+"];
    v5 -> v6 [particle="t"];
    v6 -> v7 [particle="H"];
    v7 -> v10 [particle="Z"];
}"#;

/// Import an amplitude and export it as runtime DOT, with the generated
/// vertex numerators and names that a runtime export carries.
fn runtime_amplitude_export(dot: &str) -> (Model, Graph, String) {
    test_initialise().unwrap();
    let model = load_generic_model("sm");
    let graph = Graph::import_dot(dot, &model).unwrap().remove(0);
    assert!(graph.initial_state_cut.is_empty());
    assert!(graph.finalized_cuts.is_empty());
    assert!(graph.finalized_topology_threshold_candidates.is_empty());
    let exported = graph.dot_serialize(&DotExportSettings {
        include_autogenerated_fields: true,
        ..DotExportSettings::default()
    });
    assert!(!exported.contains("model_fingerprint"));
    (model, graph, exported)
}

fn runtime_model_bindings(model: &Model, graph: &Graph) -> RuntimeModelBindings {
    let vertices = graph
        .underlying
        .iter_nodes()
        .map(|(_, _, vertex)| {
            let rule = vertex
                .vertex_rule
                .expect("each fixture vertex has its rule");
            (
                vertex.name.value.clone(),
                (
                    model.vertex_rule_by_id(rule).unwrap().name.clone(),
                    vertex.num.value.expression().clone(),
                ),
            )
        })
        .collect::<BTreeMap<_, _>>();
    let edges = graph
        .underlying
        .iter_edges()
        .map(|(_, _, edge)| {
            let particle = edge
                .data
                .particle()
                .expect("each fixture edge has a particle");
            let particle = model.particle_by_id(particle).unwrap();
            (
                edge.data.name.value.clone(),
                (particle.name.clone(), particle.pdg_code),
            )
        })
        .collect::<BTreeMap<_, _>>();
    assert_eq!(vertices.len(), graph.underlying.iter_nodes().count());
    assert_eq!(edges.len(), graph.underlying.iter_edges().count());
    RuntimeModelBindings { vertices, edges }
}

#[test]
fn runtime_dot_round_trip_keeps_vertex_rules_and_particles_by_name() {
    let (model, graph, exported) = runtime_identity_fixture();
    assert!(
        !exported.contains("particle_id") && !exported.contains("vertex_rule_id"),
        "runtime DOT must identify model entities by name"
    );
    let restored = Graph::import_dot(&exported, &model).unwrap().remove(0);
    assert_eq!(
        runtime_model_bindings(&model, &restored),
        runtime_model_bindings(&model, &graph),
    );
}

#[test]
fn named_runtime_dot_binds_correctly_after_model_record_reordering() {
    let (model, graph, exported) = runtime_identity_fixture();
    let expected = runtime_model_bindings(&model, &graph);
    let reordered = reversed_model_records(&model);
    let restored = Graph::import_dot(&exported, &reordered).unwrap().remove(0);
    assert_eq!(runtime_model_bindings(&reordered, &restored), expected);
}

/// The same model with its particle and vertex-rule records in reverse order,
/// so that every positional ID names a different entity.
fn reversed_model_records(model: &Model) -> Model {
    let mut definition = serde_json::to_value(model).unwrap();
    definition["particles"].as_array_mut().unwrap().reverse();
    definition["vertex_rules"].as_array_mut().unwrap().reverse();
    let reordered = Model::from_json(&definition.to_string()).unwrap();
    assert_ne!(model.fingerprint(), reordered.fingerprint());
    reordered
}

#[test]
fn runtime_dot_round_trip_keeps_many_distinct_standard_model_rules() {
    let (model, graph, exported) = runtime_amplitude_export(MANY_RULE_AMPLITUDE);
    let expected = runtime_model_bindings(&model, &graph);
    let rules = expected
        .vertices
        .values()
        .map(|(rule, _)| rule.as_str())
        .collect::<BTreeSet<_>>();
    assert_eq!(
        rules.len(),
        10,
        "each vertex must bind a distinct rule: {rules:?}"
    );
    assert!(
        !exported.contains("particle_id") && !exported.contains("vertex_rule_id"),
        "runtime DOT must identify model entities by name"
    );

    let restored = Graph::import_dot(&exported, &model).unwrap().remove(0);
    assert_eq!(runtime_model_bindings(&model, &restored), expected);
    let reordered = reversed_model_records(&model);
    let restored = Graph::import_dot(&exported, &reordered).unwrap().remove(0);
    assert_eq!(runtime_model_bindings(&reordered, &restored), expected);
}

#[test]
fn legacy_runtime_dot_ids_resolve_against_the_original_model() {
    let (model, graph, exported) = runtime_identity_fixture();
    let mut legacy: DotGraph = DotGraph::from_string(exported).unwrap();
    let particles = legacy
        .iter_edges()
        .map(|(_, edge, data)| (edge, data.data.statements["particle"].clone()))
        .collect::<Vec<_>>();
    for (edge, particle) in particles {
        let attributes = &mut legacy.graph[edge].statements;
        attributes.remove("particle");
        attributes.remove("pdg");
        attributes.insert(
            "particle_id".into(),
            model.particle_id(&particle).unwrap().index().to_string(),
        );
    }
    let rules = legacy
        .iter_nodes()
        .map(|(vertex, _, data)| (vertex, data.statements["int_id"].clone()))
        .collect::<Vec<_>>();
    for (vertex, rule) in rules {
        let attributes = &mut legacy.graph[vertex].statements;
        attributes.remove("int_id");
        attributes.insert(
            "vertex_rule_id".into(),
            model.vertex_rule_id(&rule).unwrap().index().to_string(),
        );
    }
    let restored = Graph::import_dot(&legacy.debug_dot(), &model)
        .unwrap()
        .remove(0);
    assert_eq!(
        runtime_model_bindings(&model, &restored),
        runtime_model_bindings(&model, &graph),
    );
}

#[test]
fn runtime_dot_import_rejects_disagreeing_model_identities() {
    let (model, _, exported) = runtime_identity_fixture();
    for (attribute, value) in [
        (
            "particle_id",
            model.particle_id("H").unwrap().index().to_string(),
        ),
        ("pdg", model.particle("H").unwrap().pdg_code.to_string()),
        ("particle", "H".to_owned()),
    ] {
        let mut stale_particle: DotGraph = DotGraph::from_string(&exported).unwrap();
        let edge = stale_particle.iter_edges().next().unwrap().1;
        stale_particle.graph[edge]
            .statements
            .insert(attribute.into(), value);
        let error = Graph::import_dot(&stale_particle.debug_dot(), &model)
            .err()
            .expect("inconsistent model identities must be rejected");
        assert!(
            format!("{error:?}").contains("conflicting particle attributes"),
            "{attribute}: {error:?}"
        );
    }

    let mut stale_rule: DotGraph = DotGraph::from_string(&exported).unwrap();
    let (vertex, rule) = stale_rule
        .iter_nodes()
        .map(|(vertex, _, data)| (vertex, data.statements["int_id"].clone()))
        .next()
        .unwrap();
    let other = if rule == "V_141" { "V_134" } else { "V_141" };
    stale_rule.graph[vertex].statements.insert(
        "vertex_rule_id".into(),
        model.vertex_rule_id(other).unwrap().index().to_string(),
    );
    let error = Graph::import_dot(&stale_rule.debug_dot(), &model)
        .err()
        .expect("inconsistent model identities must be rejected");
    assert!(
        format!("{error:?}").contains("conflicting vertex rule attributes"),
        "{error:?}"
    );

    let mut unknown_rule: DotGraph = DotGraph::from_string(exported).unwrap();
    unknown_rule.graph[vertex]
        .statements
        .insert("int_id".into(), "nonexistent_runtime_rule".into());
    let error = Graph::import_dot(&unknown_rule.debug_dot(), &model)
        .err()
        .expect("inconsistent model identities must be rejected");
    assert!(
        format!("{error:?}").contains("nonexistent_runtime_rule"),
        "{error:?}"
    );
}

#[test]
fn checked_in_canonical_fixtures_carry_their_model_structure_fingerprints() {
    test_initialise().unwrap();
    // The fixture models, as `regenerate_canonical_fixtures` and the run cards build them.
    let mut sm = Model::from_json(include_str!("../../../../../assets/models/json/sm/sm.json"))
        .unwrap()
        .with_restriction(Some("default".to_owned()))
        .unwrap();
    let mut card = InputParamCard::from_str(
        include_str!("../../../../../assets/models/json/sm/restrict_default.json").to_owned(),
        "json",
    )
    .unwrap();
    sm.simplify(&mut card).unwrap();
    let scalars_2p_3p = Model::from_json(include_str!(
        "../../../../../assets/models/json/scalars/scalars_2p_3p.json"
    ))
    .unwrap();
    let scalars = crate::utils::load_generic_model("scalars");
    macro_rules! fixture {
        ($path:literal, $model:expr) => {
            (
                $path,
                include_str!(concat!("../../../../../tests/resources/graphs/", $path)),
                $model,
            )
        };
    }
    let fixtures = [
        fixture!("addbar.dot", &sm),
        fixture!("epemttbar.dot", &sm),
        fixture!("bubble_dot_1t1b.dot", &scalars_2p_3p),
        fixture!("bubble_dot_2t0b.dot", &scalars_2p_3p),
        fixture!("dotted_bubble.dot", &scalars_2p_3p),
        fixture!("dotted_double_triangle.dot", &scalars_2p_3p),
        fixture!("double_dotted_double_triangle.dot", &scalars_2p_3p),
        fixture!("mass_approach_scalar_self_energy.dot", &scalars_2p_3p),
        fixture!(
            "ir_safe_thresholds/triple_dotted_bubble.dot",
            &scalars_2p_3p
        ),
        fixture!(
            "ir_safe_thresholds/no_directive_cross_section.dot",
            &scalars
        ),
    ];
    let mut failures = Vec::new();
    for (path, dot, model) in fixtures {
        let expected = model.structure_fingerprint().to_string();
        let headers = dot
            .split("model_fingerprint=\"")
            .skip(1)
            .map(|rest| rest.split('"').next().unwrap())
            .collect::<Vec<_>>();
        if headers.is_empty() || headers.iter().any(|header| *header != expected) {
            failures.push(format!("{path}: headers {headers:?}, expected {expected}"));
        }
        if let Err(error) = Graph::import_dot(dot, model) {
            failures.push(format!("{path}: import failed: {error}"));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// A compact DOT graph whose external edge ids (2: incoming d, 3: incoming g,
/// 7: outgoing d) do not follow the external half-edge order. FeynKit orders a
/// basis's externals by edge id, while momenta, helicities and polarizations are
/// indexed in half-edge order; the imported basis must use the latter, or the
/// projector spinor of edge 7 is built from the gluon's momentum.
#[test]
fn compact_import_orders_basis_externals_like_runtime_externals() {
    use crate::momentum::{
        FourMomentum, Helicity, PolType, SignOrZero, sample::ExternalFourMomenta,
    };
    use crate::utils::F;
    test_initialise().unwrap();
    let model = load_generic_model("sm");
    let source = r#"digraph se {
projector = "spenso::g(spenso::dind(spenso::cof(3,hedge(0))),spenso::cof(3,hedge(100)))*spenso::g(spenso::dind(spenso::cof(3,hedge(101))),spenso::cof(3,hedge(1)))*spenso::t(spenso::coad(8,hedge(2)),spenso::cof(3,hedge(101)),spenso::dind(spenso::cof(3,hedge(100))))*u(2,spenso::bis(4,hedge(0)))*ubar(7,spenso::bis(4,hedge(1)))*Q(3,spenso::mink(4,hedge(2)))"
ext    [style=invis]
ext -> v1:0 [particle=d];
ext -> v5:2 [particle=g];
v4:1 -> ext [particle=d];
v1 -> v2[ id=0 particle=d];
v2 -> v3[particle=d];
v3 ->v4 [ id=1 particle=d];
v1 -> v5 -> v4 [particle=g];
v2 -> v3  [particle=g];
}"#;
    let graph = Graph::import_dot(source, &model).unwrap().remove(0);
    let order = graph.external_momentum_edge_order();
    assert_eq!(
        graph.loop_momentum_basis.ext_edges.raw, order,
        "the imported basis must index externals in runtime (half-edge) order"
    );

    // Physical momenta of the legs, in runtime order (incoming d, outgoing d, gluon).
    let by_edge = |edge: usize| -> [f64; 4] {
        match edge {
            2 => [0.2, 0.0, 0.0, 0.2],
            7 => [0.3, 0.1, 0.0, -0.282842712474619],
            3 => [0.1, 0.1, 0.0, -0.482842712474619],
            _ => unreachable!("dgse has three external edges"),
        }
    };
    let ext: ExternalFourMomenta<F<f64>> = order
        .iter()
        .map(|edge| {
            let [e, x, y, z] = by_edge(edge.0);
            FourMomentum::from_args(F(e), F(x), F(y), F(z))
        })
        .collect::<Vec<_>>()
        .into();

    type C = (f64, f64);
    let mul = |a: C, b: C| (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0);
    let add = |a: C, b: C| (a.0 + b.0, a.1 + b.1);
    // GammaLoop's chiral basis: gamma^mu = [[0, sigma^mu], [sigmabar^mu, 0]].
    let pslash = |p: [f64; 4]| -> [[C; 4]; 4] {
        let (e, x, y, z) = (p[0], p[1], p[2], p[3]);
        // p_mu sigma^mu and p_mu sigmabar^mu with metric (+,-,-,-).
        let s = [[(e - z, 0.0), (-x, y)], [(-x, -y), (e + z, 0.0)]];
        let sb = [[(e + z, 0.0), (x, -y)], [(x, y), (e - z, 0.0)]];
        let mut m = [[(0.0, 0.0); 4]; 4];
        for i in 0..2 {
            for j in 0..2 {
                m[i][j + 2] = s[i][j];
                m[i + 2][j] = sb[i][j];
            }
        }
        m
    };
    let spinors = |helicity: SignOrZero| -> (Vec<C>, Vec<C>) {
        let helicities = vec![Helicity::Signed(helicity); order.len()];
        let values = graph
            .param_builder
            .pairs
            .polarizations_values(&graph, &ext, &[], &helicities)
            .unwrap();
        let mut offset = 0;
        let (mut u2, mut ubar7) = (vec![], vec![]);
        for (pol, _) in &graph.polarizations {
            if pol.pol_type == PolType::Scalar {
                continue;
            }
            let data: Vec<C> = values[offset..offset + 4]
                .iter()
                .map(|c| (c.re.0, c.im.0))
                .collect();
            match (pol.pol_type, pol.eid.0) {
                (PolType::U, 2) => u2 = data,
                (PolType::UBar, 7) => ubar7 = data,
                _ => {}
            }
            offset += 4;
        }
        assert_eq!((u2.len(), ubar7.len()), (4, 4));
        (u2, ubar7)
    };
    let close = |a: C, b: C, what: &str| {
        assert!(
            (a.0 - b.0).abs() < 1e-12 && (a.1 - b.1).abs() < 1e-12,
            "{what}: {a:?} != {b:?}"
        )
    };
    let (p2, p7) = (pslash(by_edge(2)), pslash(by_edge(7)));
    let mut completeness = [[(0.0, 0.0); 4]; 4];
    for helicity in [SignOrZero::Plus, SignOrZero::Minus] {
        let (u2, ubar7) = spinors(helicity);
        for row in 0..4 {
            // Dirac equations of the massless legs: pslash u(p) = 0, ubar(p) pslash = 0.
            let lhs = (0..4).fold((0.0, 0.0), |acc, k| add(acc, mul(p2[row][k], u2[k])));
            close(lhs, (0.0, 0.0), "pslash_2 u(2)");
            let rhs = (0..4).fold((0.0, 0.0), |acc, k| add(acc, mul(ubar7[k], p7[k][row])));
            close(rhs, (0.0, 0.0), "ubar(7) pslash_7");
        }
        // u = gamma^0 ubar^dagger in this basis: swap the Weyl blocks and conjugate.
        let u7: Vec<C> = [2, 3, 0, 1]
            .iter()
            .map(|&k| (ubar7[k].0, -ubar7[k].1))
            .collect();
        for row in 0..4 {
            for column in 0..4 {
                completeness[row][column] =
                    add(completeness[row][column], mul(u7[row], ubar7[column]));
            }
        }
    }
    for row in 0..4 {
        for column in 0..4 {
            close(
                completeness[row][column],
                p7[row][column],
                "sum_lambda u(7) ubar(7) = pslash_7",
            );
        }
    }

    // A basis in any other order would pair legs with other legs' momenta; the
    // graph boundary rejects it instead.
    graph.validate_external_order().unwrap();
    let mut reversed = order.clone();
    reversed.reverse();
    let mut reordered = graph.clone();
    reordered
        .loop_momentum_basis
        .canonicalize_external_order(&reversed);
    let error = reordered.validate_external_order().unwrap_err().to_string();
    assert!(error.contains("runtime externals"), "{error}");
}
