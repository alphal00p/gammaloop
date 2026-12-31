use crate::numerator::aind::Aind;
use color_eyre::Result;
use feynkit_generator::FeynmanDiagramRulesExt;
use feynkit_graph::routing::MomentumBasis;
use feynkit_graph::{
    DiagramEdge, DiagramError, DotDiagram, DotDialect, DotKeys, EdgeEndpoints, EdgeId,
    FeynmanDiagram, NumeratorInterface, VertexId, symbols,
};
use idenso::representations::{Bispinor, ColorAdjoint};
use idenso::tensor::SymbolicTensor;
use idenso::tensor::inference::TensorInferenceError;
use linnet::half_edge::NodeIndex;
use linnet::half_edge::involution::{EdgeIndex, Flow, HedgePair};
use linnet::half_edge::subgraph::{ModifySubSet, SuBitGraph, SubSetLike};
use linnet::num_traits::SignOrZero;
use linnet::parser::DotGraph;
use serde_json::Error as JsonError;
use serde_json::ser;
use spenso::algebra::complex::Complex;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::IndexedStructure;
use spenso::structure::abstract_index::{AIND_SYMBOLS, AbstractIndex};
use spenso::structure::dimension::Dimension;
use spenso::structure::representation::{LibrarySlot, Minkowski, RepName};
use spenso::structure::slot::IsAbstractSlot;
use spenso::tensor_symbol;
use std::sync::Arc;
use symbolica::atom::{Atom, AtomCore, FunctionBuilder, Symbol};
use symbolica::function;
use symbolica::parse;
use symbolica::symbol;
use typed_index_collections::ti_vec;

use super::Graph;
// The round-trip helper lives in the serialization tests, whose module name `tests`
// this module shares.
use super::serialization::tests as serialization;
use crate::dot;
use crate::graph::dot_keys::RuntimeDotKeys;
use crate::graph::edge::{EdgeMass, PossibleParticle};
use crate::graph::parse::{IntoGraph, complete_group_parsing};
use crate::graph::{FeynmanGraph, GraphGroup, GroupId};
use crate::initialisation::{self, test_initialise};
use crate::model::{Model, ModelGammaLoopExt, UFOSymbol};
use crate::momentum::Helicity;
use crate::momentum::sample::LoopIndex;
use crate::numerator::GlobalPrefactor;
use crate::processes::DotExportSettings;
use crate::processes::cross_section::CrossSectionGraph;
use crate::settings::RuntimeSettings;
use crate::settings::global::{GenerationSettings, VectorPolarizationSumGauge};
use crate::settings::runtime::LockedRuntimeSettings;
use crate::settings::runtime::kinematic::Externals;
use crate::utils::{self, F, GS};
use crate::uv::UltravioletGraph;
use crate::uv::lorentz::LorentzCtx;
use crate::uv::uv_graph::UVE;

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
            ext -> v4 [id=0 num="1" num_interface="[]"]
            v5 -> ext [id=1 num="1" num_interface="[]"]
            v6 -> ext [id=2 num="1" num_interface="[]"]
            v4 -> v5 [id=3{}{}]
            v5 -> v6 [id=4{}]
            v6 -> v4 [id=5{}]
        }}"#,
        loop_attribute(3),
        if loop_edge == 3 { mass.as_str() } else { "" },
        loop_attribute(4),
        loop_attribute(5),
    )
}

fn parse_triangle_fixture(loop_edge: usize, loop_edge_mass: Option<i64>) -> Graph {
    triangle_fixture(loop_edge, loop_edge_mass)
        .into_graph(&crate::utils::load_generic_model("scalars"))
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
    let graph = Graph::from_dot(&source, &model).unwrap().remove(0);
    let coupling = Atom::var(symbol!("UFO::lam"));
    assert_eq!(graph.underlying[NodeIndex(0)].num.expression(), &coupling);
    assert_eq!(
        graph.overall_factor,
        coupling + Atom::var(symbol!("gammalooprs::lam"))
    );
    let exported = graph.dot_serialize(&DotExportSettings::default()).unwrap();
    let restored = Graph::from_dot(&exported, &model).unwrap().remove(0);
    assert_eq!(restored.overall_factor, graph.overall_factor);
}

#[test]
fn dot_local_parameters_and_edge_shorthands_shadow_model_scalars() {
    test_initialise().unwrap();
    let sm = utils::load_generic_model("sm");
    let compact = r#"digraph local_mt_compact {
        graph [params="MT" overall_factor="MT + UFO::MT" num="MT * Q(0, mink(4, MT))" projector="Q(0, mink(4, MT)) * g(mink(4, hedge(4, 1)), mink(4, hedge(5, 1)))" projector_interface="[\"mink(4, MT)\", \"mink(4, hedge(4, 1))\", \"mink(4, hedge(5, 1))\"]"]
        ext [style=invis]
        ext -> a [id=0 particle=a]
        a -> b [id=1 particle=t lmb_id=0 mass="MT" num="Q(eid, cind(0)) * g(bis(4, source(1)), bis(4, sink(1))) * g(cof(3, source(1)), dind(cof(3, sink(1))))"]
        b -> a [id=2 particle=t]
        b -> ext [id=3 particle=a]
    }"#;
    let compact_graph = Graph::from_dot(compact, &sm).unwrap().remove(0);
    let local_mt = Atom::var(symbol!("gammalooprs::MT"));
    let model_mt = Atom::var(symbol!("UFO::MT"));
    assert_eq!(
        compact_graph.param_builder.pairs.additional_params.params,
        vec![local_mt.clone()],
    );
    assert_eq!(compact_graph.overall_factor, &local_mt + &model_mt);
    assert!(
        compact_graph
            .global_prefactor
            .num
            .expression()
            .contains(&local_mt)
    );
    assert!(
        !compact_graph
            .global_prefactor
            .num
            .expression()
            .contains(&model_mt)
    );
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
    let compound_graph = Graph::from_dot(compound_compact, &sm).unwrap().remove(0);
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
            "v4 -> v5 [id=3 lmb_id=0]",
            "v4 -> v5 [id=3 lmb_id=0 num=\"(eid + source + sink + lam + UFO::eid) * Q(eid, mink(4, source(1))) * Q(eid, mink(4, source(1)))\"]",
        );
    let graph = Graph::from_dot(&runtime, &custom_model).unwrap().remove(0);
    let local_lam = Atom::var(symbol!("gammalooprs::lam"));
    let model_lam = Atom::var(symbol!("UFO::lam"));
    let model_eid = Atom::var(symbol!("UFO::eid"));
    assert_eq!(graph.overall_factor, &local_lam + &model_lam);
    assert_eq!(
        graph.underlying[NodeIndex(0)].num.expression(),
        &(&local_lam + &model_eid)
    );
    let loop_edge = graph.loop_momentum_basis.loop_edges[LoopIndex(0)];
    let (pair, _, edge) = graph
        .underlying
        .iter_edges()
        .find(|(_, id, _)| *id == loop_edge)
        .unwrap();
    let HedgePair::Paired { source, sink } = pair else {
        panic!("internal loop edge must be paired");
    };
    let port = Minkowski {}
        .new_rep(4)
        .to_symbolic([Atom::from(Aind::Hedge(source.0 as u16, 1))]);
    let expected_edge_num =
        (Atom::num(loop_edge.0 as i64 + source.0 as i64 + sink.0 as i64) + &local_lam + &model_eid)
            * GS.emr_mom(loop_edge, port.clone())
            * GS.emr_mom(loop_edge, port.clone());
    assert_eq!(edge.data.num.expression(), &expected_edge_num);
    assert_eq!(
        super::NumeratorInterface::export(&edge.data.num)
            .1
            .map(|ports| ports.0),
        Some(Vec::new())
    );

    let exported = graph.dot_serialize(&DotExportSettings::default()).unwrap();
    let restored = Graph::from_dot(&exported, &custom_model).unwrap().remove(0);
    assert_eq!(restored.overall_factor, graph.overall_factor);
    assert_eq!(
        restored.underlying[loop_edge].num.expression(),
        edge.data.num.expression()
    );
}

#[test]
fn numerator_interface_source_roundtrip_keeps_two_identical_open_axes() {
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
    test_initialise().unwrap();
    let model = utils::load_generic_model("scalars");
    let rep = Minkowski {}.new_rep(4).to_lib();
    let anonymous = AbstractIndex::Open {
        owner: 801,
        axis: 0,
    };
    let vector_head = tensor_symbol!("gammalooprs::runtime_anonymous_vector");
    for port in [
        rep.to_symbolic([]),
        rep.slot::<AbstractIndex, _>(anonymous).to_atom(),
        rep.slot::<AbstractIndex, _>(anonymous.scoped(symbol!("runtime_open_scope")))
            .to_atom(),
    ] {
        let vector = function!(vector_head, &port);
        let interface = NumeratorInterface(vec![port]);
        let metadata = ser::to_string(&interface.to_json()).unwrap();
        // A portable ranked zero is valid source data. GammaLoop requires an
        // explicit graph interface even when its expression vanishes.
        assert_eq!(
            NumeratorInterface::admit(Atom::Zero, Some(interface))
                .unwrap()
                .rank(),
            1
        );
        for expression in [Atom::Zero, vector] {
            let ranked_zero = expression.is_zero();
            let expression = ser::to_string(&expression.to_canonical_string()).unwrap();
            for source in [
                triangle_fixture(3, None).replace(
                    "graph [projector=\"1\"]",
                    &format!("graph [projector={expression} projector_interface={metadata}]"),
                ),
                triangle_fixture(3, None).replace(
                    "graph [projector=\"1\"]",
                    &format!(
                        "graph [projector=\"1\" num={expression} \
                         numerator_prefactor_interface={metadata}]"
                    ),
                ),
                triangle_fixture(3, None).replace(
                    "node [num=\"1\"]",
                    &format!("node [num={expression} num_interface={metadata}]"),
                ),
                triangle_fixture(3, None).replace(
                    "edge [pdg=1000 num=\"1\" dir=none]",
                    &format!("edge [pdg=1000 num={expression} num_interface={metadata} dir=none]"),
                ),
            ] {
                let result: Result<Graph> = source.into_graph(&model);
                let error = result
                    .err()
                    .expect("anonymous runtime ports must be rejected");
                let diagnostic = format!("{error:#}");
                let runtime_refusal = diagnostic.contains("requires an explicit index");
                // An authored open index in a nonzero payload can already fail
                // native interface transport. Preserve that typed source error;
                // ranked zeros must reach the runtime explicit-index boundary.
                let native_refusal = !ranked_zero
                    && error
                        .chain()
                        .any(|cause| cause.is::<TensorInferenceError>());
                assert!(runtime_refusal || native_refusal, "{error:?}");
            }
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
            ser::to_string(&scalar.to_canonical_string()).unwrap()
        ),
    );
    let graph: Graph = source.into_graph(&model).unwrap();
    assert!(graph.global_prefactor.num.is_scalar());
    assert_eq!(
        NumeratorInterface::export(&graph.global_prefactor.num).0,
        scalar
    );
}

#[test]
fn runtime_interface_validation_preserves_native_source_errors() {
    test_initialise().unwrap();
    let model = utils::load_generic_model("scalars");
    let interface = NumeratorInterface(vec![Minkowski {}.new_rep(4).to_symbolic([])]);
    let metadata = ser::to_string(&interface.to_json()).unwrap();
    let source = triangle_fixture(3, None)
        .replace(
            "graph [projector=\"1\"]",
            &format!("graph [projector=\"1\" num=\"0\" numerator_prefactor_interface={metadata}]"),
        )
        .replace(
            "edge [pdg=1000 num=\"1\" dir=none]",
            "edge [pdg=1000 num=\"1\" num_interface=\"not-json\" dir=none]",
        );
    // Source admission must finish before the runtime-only interface policy.
    let error = Graph::from_dot(&source, &model)
        .err()
        .expect("malformed edge interface metadata must fail native admission");
    assert!(
        error.chain().any(|cause| cause.is::<JsonError>()),
        "{error:?}"
    );
}

#[test]
fn runtime_and_canonical_dot_preserve_ranked_zero_fragments() {
    test_initialise().unwrap();
    let model = crate::utils::load_generic_model("scalars");
    let canonical = Graph::from_dot(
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
    let levels = [false, true].map(|include_autogenerated_fields| DotExportSettings {
        include_autogenerated_fields,
        ..DotExportSettings::default()
    });
    for ((mut graph, edge), settings) in [
        (parse_triangle_fixture(3, None), EdgeIndex(3)),
        (canonical, EdgeIndex(2)),
    ]
    .into_iter()
    .flat_map(|case| levels.iter().map(move |settings| (case.clone(), settings)))
    {
        let initial = graph.dot_serialize(settings).unwrap();
        // The full level states every interface, the short level only explicit ones.
        assert_eq!(
            initial.contains("num_interface=\"[]\""),
            settings.include_autogenerated_fields
        );
        assert!(!initial.contains("37"));
        let vertex = graph.underlying.iter_nodes().next().unwrap().0;
        graph.underlying[vertex].num.value = zero.clone();
        let vertex_only = graph.dot_serialize(settings).unwrap();
        assert!(vertex_only.contains("37"));
        assert!(vertex_only.contains("41"));
        graph.underlying[edge].num.value = metric.clone();
        let serialized = graph.dot_serialize(settings).unwrap();
        let restored = Graph::from_dot(&serialized, &model).unwrap().remove(0);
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
    let cross_section = Graph::from_dot(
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
        // Admitted pieces own their private pairs: a direct product renames
        // the later pair apart instead of contracting unrelated slots.
        let direct = graph.underlying[nodes[0]]
            .num
            .value
            .clone()
            .try_mul(&graph.underlying[edge].num.value)
            .unwrap();
        assert!(direct.is_scalar());
        assert!(SymbolicTensor::infer(direct.expression().clone()).is_ok());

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
        // The full level writes the canonical diagram with every fragment.
        let exported = graph
            .to_dot_graph_with_settings(&DotExportSettings {
                output_full_numerator: true,
                include_autogenerated_fields: true,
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
        assert_eq!(diagram.numerator().unwrap().expression(), &local);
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
    let parsed: DotGraph = DotGraph::from_string(&source).unwrap();
    assert!(parsed.iter_edges().any(|(hedges, _, _)| matches!(
        hedges,
        HedgePair::Unpaired { hedge, flow: Flow::Sink } if hedge.0 == 0
    )));
    let graph = Graph::from_dot(&source, &model).unwrap().remove(0);

    let dimension = |atom: Atom| Dimension::try_from(atom.as_view()).unwrap();
    let lorentz = Minkowski {}.new_rep(dimension(Atom::var(symbols::dimension()) - Atom::num(1)));
    let local_nc = Atom::var(symbol!("gammalooprs::Nc"));
    let adjoint = ColorAdjoint {}.new_rep(dimension(local_nc.pow(Atom::num(2)) - Atom::num(1)));
    let private = Atom::from(Aind::Dummy(0));
    let owned =
        |owner: Symbol| function!(AbstractIndex::scope_symbol(), Atom::var(owner), &private);
    let pair = |slot: Atom| {
        function!(feynkit_kinematics::symbols::external_momentum(), 0, &slot)
            * function!(feynkit_kinematics::symbols::external_momentum(), 1, &slot)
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
    let ported = |edge: i64| {
        function!(
            feynkit_kinematics::symbols::external_momentum(),
            edge,
            &port
        )
    };

    // Every piece is retained as written. Admission keeps the native composite
    // dimension but may encode non-native index labels, so compare source notation.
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
    // Direct products rename the later private pairs apart and keep every
    // port.
    for (left, right) in [
        (vertex_num, &edge_num),
        (&prefactor.num, &prefactor.projector),
    ] {
        let product = left.try_mul(right).unwrap();
        assert_eq!(product.rank(), left.rank() + right.rank());
        assert!(SymbolicTensor::infer(product.expression().clone()).is_ok());
    }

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
                .try_mul(&prefactor.scoped_product().unwrap())
                .unwrap()
        ),
        full
    );
    graph.validate_full_numerator_tensor_network().unwrap();

    // The default DOT export keeps the composite slots, shadowed names and owners.
    let exported = graph.dot_serialize(&DotExportSettings::default()).unwrap();
    let restored = Graph::from_dot(&exported, &model).unwrap().remove(0);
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
    use crate::numerator::GlobalPrefactor;
    use crate::uv::UltravioletGraph;
    use idenso::tensor::SymbolicTensor;
    use spenso::structure::IndexedStructure;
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
    let canonical = Graph::from_dot(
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
            .try_mul(&restored_global.projector)
            .unwrap();
        assert!(product.is_zero() && product.is_scalar());

        let dot = graph.dot_serialize(&DotExportSettings::default()).unwrap();
        assert!(dot.contains("numerator_prefactor_interface"));
        let restored = Graph::from_dot(&dot, &model).unwrap().remove(0);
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
            .try_mul(&restored.global_numerator().unwrap())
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
        r#" is_cut="0""#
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
            ext_in -> A [id=0 lmb_rep="P(0,a___)"{connection}]
            A -> B [id=1 lmb_id=0 lmb_rep="K(0,a___)"]
            A -> B [id=2 lmb_rep="-K(0,a___)+P(0,a___)"]
            B -> ext_out [id=3 lmb_rep="{outgoing_momentum}"{connection}]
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
        in0 -> A [id=0 lmb_rep="P(0,a___)" is_cut="0"]
        in1 -> A [id=1 lmb_rep="P(1,a___)" is_cut="1"]
        A -> B [id=2 lmb_rep="P(0,a___)+P(1,a___)"]
        B -> out0 [id=3 lmb_rep="P(0,a___)" is_cut="0"]
        B -> out1 [id=4 lmb_rep="P(1,a___)" is_cut="1"]
    }"#
}

#[test]
fn explicitly_marked_split_forward_endpoints_are_one_connection() {
    test_initialise().unwrap();
    let model = crate::utils::load_generic_model("scalars");
    let graph: Graph = split_forward_fixture("P(0,a___)", true)
        .into_graph(&model)
        .unwrap();

    assert!(graph.get_external_signature().is_empty());
    assert_eq!(graph.loop_momentum_basis.ext_edges.len(), 1);
    assert_eq!(graph.loop_momentum_basis.loop_edges.len(), 1);

    // The default level writes the sewn graph, which keeps each connection.
    let serialized = graph.dot_serialize(&DotExportSettings::default()).unwrap();
    let round_trip: Graph = serialized.into_graph(&model).unwrap();
    assert!(round_trip.get_external_signature().is_empty());
    assert_eq!(round_trip.loop_momentum_basis.ext_edges.len(), 1);
}

#[test]
fn equal_external_momenta_without_explicit_markers_remain_distinct_legs() {
    test_initialise().unwrap();
    let graph: Graph = split_forward_fixture("P(0,a___)", false)
        .into_graph(&crate::utils::load_generic_model("scalars"))
        .unwrap();

    assert_eq!(graph.get_external_signature().len(), 2);
    assert_eq!(graph.loop_momentum_basis.ext_edges.len(), 2);
    assert!(graph.initial_state_cut.is_empty());
}

#[test]
fn multiple_undirected_forward_connections_survive_a_round_trip() {
    test_initialise().unwrap();
    let model = crate::utils::load_generic_model("scalars");
    let graph: Graph = two_split_forward_connections_fixture()
        .into_graph(&model)
        .unwrap();
    assert!(graph.get_external_signature().is_empty());
    assert_eq!(graph.loop_momentum_basis.ext_edges.len(), 2);

    // The default level writes the sewn graph, which keeps each connection.
    let serialized = graph.dot_serialize(&DotExportSettings::default()).unwrap();
    let round_trip: Graph = serialized.into_graph(&model).unwrap();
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
    let g: Graph = dot!(
        digraph G {
            graph [projector="1"]
            edge [pdg=1000 num="1" dir=none]
            node [num="1"]
            ext0 [style=invis]
            ext1 [style=invis]
            ext0 -> A [id=0]
            B -> ext1 [id=1]
            A -> B [id=2, lmb_id=0 num="Q(2,spenso::mink(4,edge(2,1)))*Q(0,spenso::mink(4,edge(2,1)))"]
            A -> B [id=3]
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
            ext -> A
            A -> B [lmb_id=0]
            A -> B
            B -> ext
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
        .into_graph(&crate::utils::load_generic_model("scalars"))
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
fn gammaloop_attributes_round_trip_through_dot_export() {
    test_initialise().unwrap();
    let model = crate::utils::load_generic_model("sm");
    let g: Graph = dot!(
        digraph attribute_graph {
            graph [projector="1" params="x;y"]
            ext_in [style=invis]
            ext_out [style=invis]
            A [num=1 dod=1]
            ext_in -> A [id=0 particle=H mass=0 name=e_in dod=-3 vakint_edge_power=2]
            A -> ext_out [id=1 particle=H mass=0 name=e_out momtrop_edge_power="1/2"]
        }
    )
    .unwrap();

    let serialized = g.dot_serialize(&DotExportSettings::default()).unwrap();
    let round_trip: Graph = serialized.as_str().into_graph(&model).unwrap();
    for graph in [&g, &round_trip] {
        let edges = graph
            .underlying
            .iter_edges()
            .map(|(_, _, edge)| edge.data)
            .collect::<Vec<_>>();
        assert_eq!(edges[0].name.value, "e_in");
        assert_eq!(edges[1].name.value, "e_out");
        assert!(edges.iter().all(|edge| edge.mass_atom(&model).is_zero()));
        assert_eq!(edges[0].dod.value, -3);
        assert_eq!(edges[0].extra_data.vakint_edge_power, Some(2));
        assert_eq!(edges[1].extra_data.momtrop_edge_power, Some(parse!("1/2")));
        assert_eq!(
            graph.underlying[linnet::half_edge::NodeIndex(0)].dod.value,
            1
        );
        assert_eq!(graph.param_builder.pairs.additional_params.params.len(), 2);
    }
}

fn assert_native_runtime_parity(diagram: &FeynmanDiagram) {
    use crate::uv::UltravioletGraph;
    use linnet::half_edge::EdgeAccessors;
    use linnet::half_edge::involution::{Flow, Hedge};
    use symbolica::atom::AtomCore;

    let runtime = Graph::from_feynkit(diagram, None, true).unwrap();
    let source = diagram.underlying();
    assert_eq!(runtime.underlying.n_live(), source.n_live());
    assert_eq!(runtime.underlying.n_edges(), source.n_edges());
    assert_eq!(runtime.underlying.n_hedges(), source.n_hedges());
    for (pair, edge, data) in source.iter_edges() {
        let (runtime_data, runtime_pair) = &runtime.underlying[&edge];
        assert_eq!(*runtime_pair, pair);
        assert_eq!(runtime.underlying.orientation(edge), data.orientation);
        assert_eq!(
            runtime_data.num.value,
            data.data
                .numerator
                .as_ref()
                .clone()
                .try_into_indexed()
                .unwrap()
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
        super::NumeratorInterface::export(diagram.numerator().unwrap())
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

fn native_fragment_fixture(
    vertex_numerator: symbolica::atom::Atom,
    dangling: &[symbolica::atom::Atom],
    paired: bool,
) -> feynkit_graph::FeynmanDiagram {
    use feynkit_graph::{DiagramVertex, FeynmanDiagram};
    let model = std::sync::Arc::new(crate::utils::load_generic_model("scalars"));
    let particle = model.particle_id("scalar_1").unwrap();
    let mut builder = FeynmanDiagram::builder(model, "native_fragments");
    let vertex = builder.add_vertex(DiagramVertex {
        name: "v".into(),
        interaction: None,
        numerator: super::NumeratorInterface::admit(vertex_numerator, None)
            .unwrap()
            .into(),
    });
    if paired {
        builder
            .add_edge(vertex, vertex, DiagramEdge::new(particle, false))
            .unwrap();
    }
    for numerator in dangling {
        let mut edge = DiagramEdge::new(particle, false);
        edge.is_dummy = true;
        edge.numerator = super::NumeratorInterface::admit(numerator.clone(), None)
            .unwrap()
            .into();
        builder.add_edge(Some(vertex), None, edge).unwrap();
    }
    let diagram = builder.build().unwrap();
    diagram.validate().unwrap();
    diagram
}

#[test]
fn native_runtime_conversion_refuses_split_indices() {
    test_initialise().unwrap();
    let slot = LorentzCtx::bmhv_spaces()
        .hat_rep()
        .to_symbolic([Atom::num(1)]);
    let diagram = native_fragment_fixture(function!(GS.emr_mom, 0, slot).pow(2), &[], true);
    let error = Graph::from_feynkit(&diagram, None, true).err().unwrap();
    let expected = "a GammaLoop graph has no value for the split dimension in the numerator of";
    assert!(error.to_string().starts_with(expected), "{error}");
}

#[test]
fn native_runtime_conversion_rejects_changed_frame_before_cut_indexing() {
    use linnet::half_edge::EdgeAccessors;
    use linnet::half_edge::involution::Orientation;
    use symbolica::atom::Atom;
    test_initialise().unwrap();
    let diagram = native_fragment_fixture(Atom::one(), &[], true);
    let parsed = super::ParseGraph::from_feynkit_diagram(&diagram).unwrap();
    let mut changed = parsed.clone();
    let vertex = changed.graph.iter_nodes().next().unwrap().2.clone();
    changed.graph.add_node(vertex);
    assert!(
        Graph::from_feynkit_parse_graph(&diagram, changed)
            .err()
            .expect("runtime conversion must reject the changed diagram")
            .to_string()
            .contains("changed its finalized topology")
    );
    let mut changed = parsed;
    changed
        .graph
        .set_orientation(EdgeIndex(0), Orientation::Default);
    assert!(
        Graph::from_feynkit_parse_graph(&diagram, changed)
            .err()
            .expect("runtime conversion must reject the changed diagram")
            .to_string()
            .contains("changed its finalized topology")
    );
}

#[test]
fn native_runtime_conversion_preserves_dangling_dummy_product_acceptance() {
    use symbolica::atom::Atom;
    test_initialise().unwrap();
    for paired in [false, true] {
        for (vertex, omitted, accepted) in [
            (Atom::one(), vec![Atom::one()], true),
            (Atom::one(), vec![Atom::num(2)], false),
            (Atom::one(), vec![Atom::num(2), Atom::one() / 2], true),
            (Atom::Zero, vec![Atom::num(2)], true),
        ] {
            let diagram = native_fragment_fixture(vertex, &omitted, paired);
            let runtime = Graph::from_feynkit(&diagram, None, true);
            assert_eq!(
                runtime.is_ok(),
                accepted,
                "paired={paired}, omitted={omitted:?}, error={:?}",
                runtime.as_ref().err()
            );
        }
    }
}

#[test]
fn native_amplitude_runtime_enrichment_preserves_every_graph_coordinate() {
    use feynkit_generator::{Loops, Naming, NumeratorOptions, Process, Run, TopologyRules};
    test_initialise().unwrap();
    let model = std::sync::Arc::new(crate::utils::load_generic_model("scalars"));
    let run = Run::default().threads(1);
    let generated = Process::new(["scalar_1"], ["scalar_1"])
        .amplitude(Loops::total(1..=1))
        .with_topology(
            TopologyRules::new()
                .with_self_loops(false)
                .with_max_vertices(2),
        )
        .generate(model, &run)
        .unwrap()
        .build(
            &NumeratorOptions::default().with_naming(Naming::prefix("D")),
            &run,
        )
        .unwrap();
    assert!(!generated.is_empty());
    for diagram in generated.iter() {
        assert_native_runtime_parity(diagram);
    }
}

#[test]
fn native_cross_section_runtime_enrichment_preserves_cuts_and_positive_external_flow() {
    use feynkit_generator::{Cuts, Loops, Naming, NumeratorOptions, Process, Run, TopologyRules};
    test_initialise().unwrap();
    let model = std::sync::Arc::new(crate::utils::load_generic_model("scalars"));
    let run = Run::default().threads(1);
    let generated = Process::new(["scalar_1"], ["scalar_1", "scalar_1"])
        .cross_section(Loops::forward(1..=1))
        .with_cuts(Cuts::new().with_blobs(1..=1).with_spectators(0..=0))
        .with_topology(
            TopologyRules::new()
                .with_self_loops(false)
                .with_max_vertices(2),
        )
        .generate(model, &run)
        .unwrap()
        .build(
            &NumeratorOptions::default().with_naming(Naming::prefix("D")),
            &run,
        )
        .unwrap();
    assert!(!generated.is_empty());
    for diagram in generated.iter() {
        assert!(!diagram.cuts().is_empty());
        let mut changed = super::ParseGraph::from_feynkit_diagram(diagram).unwrap();
        let vertex = changed.graph.iter_nodes().next().unwrap().2.clone();
        changed.graph.add_node(vertex);
        assert!(
            Graph::from_feynkit_parse_graph(diagram, changed)
                .err()
                .expect("runtime conversion must reject the changed diagram")
                .to_string()
                .contains("changed its finalized topology")
        );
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
        assert_native_runtime_parity(diagram);
    }
}

#[test]
fn native_compton_runtime_enrichment_preserves_sewn_fermions() {
    use feynkit_generator::{
        Cuts, Loops, Naming, NumeratorOptions, Process, Restrict, Run, TopologyRules,
    };
    test_initialise().unwrap();
    let model = std::sync::Arc::new(
        feynkit_model::Model::from_json(include_str!(
            "../../../../feynkit-model/tests/fixtures/sm.json"
        ))
        .unwrap(),
    );

    let run = Run::default().threads(1);
    for pdg in [11_i64, -11] {
        let generated = Process::new([pdg, 22], [pdg, 22])
            .cross_section(Loops::forward(1..=1))
            .with_cuts(Cuts::new().with_blobs(1..=1).with_spectators(0..=0))
            .with_topology(
                TopologyRules::new()
                    .with_self_loops(false)
                    .with_max_vertices(4),
            )
            .with_restrict(Restrict::new().only_vertices(["V_98"]))
            .generate(model.clone(), &run)
            .unwrap()
            .build(
                &NumeratorOptions::default().with_naming(Naming::prefix("D")),
                &run,
            )
            .unwrap();
        assert_eq!(generated.len(), 4);
        for diagram in generated.iter() {
            assert_native_runtime_parity(diagram);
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
        numerator: super::NumeratorInterface::admit(Atom::one(), None)
            .unwrap()
            .into(),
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
                numerator: super::NumeratorInterface::admit(Atom::one(), None)
                    .unwrap()
                    .into(),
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
    use crate::numerator::aind::Aind;
    use crate::numerator::symbolica_ext::NumeratorAtomExt;
    use idenso::dirac::AGS;
    use idenso::representations::Bispinor;
    use spenso::network::library::symbolic::ETS;
    use spenso::structure::TensorStructure;
    use symbolica::function;

    test_initialise().unwrap();
    let model = crate::utils::load_generic_model("sm");
    // The model's projector closes the external spinors; the numerator keeps them open.
    let source = r#"digraph port_self_energy {
        ext[style=invis]
        ext -> a[id=0 particle=t]
        a -> b[id=1 particle=t lmb_id=0]
        a -> b[id=2 particle=g]
        b -> ext[id=3 particle=t]
    }"#;
    let graph = Graph::from_dot(source, &model).unwrap().remove(0);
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
}

#[test]
fn compact_model_import_preserves_metadata_in_the_finalized_frame() {
    test_initialise().unwrap();
    let model = crate::utils::load_generic_model("scalars");
    let mut parsed: linnet::parser::DotGraph = linnet::parser::DotGraph::from_string(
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
    let imported = Graph::from_dot(&parsed.debug_dot(), &model)
        .unwrap()
        .remove(0);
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
    let spatial_square =
        Atom::sum((1..4).map(|axis| symbolica::function!(GS.emr_mom, 2, GS.cind(axis)).pow(2)));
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
    assert_eq!(topology.numerator().unwrap().expression(), &Atom::one());
    let reference = topology.apply_feynman_rules().unwrap();
    let imported = Graph::from_dot(source, &model).unwrap().remove(0);
    assert_ne!(reference.numerator().unwrap().expression(), &Atom::one());
    assert_eq!(
        imported
            .numerator(&imported.full_filter(), &imported.empty_subgraph())
            .unwrap()
            .get_single_atom()
            .unwrap(),
        super::NumeratorInterface::export(reference.numerator().unwrap()).0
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
    // Explicit factors override the model's. Import requires a contracted network,
    // so supply the model's projector and seven times the model's factor of `a`.
    let vertex = super::NumeratorInterface::export(
        &imported.underlying[linnet::half_edge::NodeIndex(0)]
            .num
            .value,
    )
    .0;
    let projector = super::NumeratorInterface::export(&imported.global_prefactor.projector).0;
    let supplied = source.replace(
        "ext [style=invis]",
        &format!(
            r#"projector="{}"; a[num="7*({})"]; ext [style=invis]"#,
            projector.to_canonical_string(),
            vertex.to_canonical_string()
        ),
    );
    let explicit = Graph::from_dot(&supplied, &model).unwrap().remove(0);
    assert!(
        explicit
            .global_prefactor
            .projector
            .same_value(&imported.global_prefactor.projector)
    );
    assert_eq!(
        super::NumeratorInterface::export(
            &explicit.underlying[linnet::half_edge::NodeIndex(0)]
                .num
                .value
        )
        .0,
        vertex * 7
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
fn native_qqx_aaa_projectors_close_actual_runtime_ports() {
    test_initialise().unwrap();
    let model = utils::load_generic_model("sm");
    let source = include_str!("../../../../../tests/resources/graphs/qqx_aaa_subtracted.dot");
    let graphs = Graph::from_dot(source, &model).unwrap();
    assert_eq!(graphs.len(), 19);
    assert!(
        graphs
            .iter()
            .all(|graph| graph.group_id == Some(GroupId(0)))
    );
    assert!(graphs[0].is_group_master);
    assert!(graphs[1..].iter().all(|graph| !graph.is_group_master));
    for graph in graphs {
        // Compose the retained factors only to inspect their actual native port
        // metadata. No algebraic expansion or component contraction is needed.
        let numerator = graph
            .numerator(&graph.full_filter(), &graph.empty_subgraph())
            .unwrap()
            .state
            .expr;
        let complete = numerator
            .try_mul(&graph.global_numerator().unwrap())
            .unwrap();
        assert!(
            complete.structure().logical_slots().is_empty(),
            "{} retains unmatched native ports: {:?}",
            graph.name,
            complete.structure().logical_slots()
        );
    }
}

#[test]
fn compact_gamma_loop_indices_bind_to_native_rule_ports() {
    test_initialise().unwrap();
    let model = crate::utils::load_generic_model("sm");
    let source =
        include_str!("../../../../../tests/resources/graphs/local_ir_gluon_self_energy.dot");
    let qualified = Graph::from_dot(source, &model).unwrap().remove(0);
    let shorthand = source.replace("gammalooprs::", "").replace("spenso::", "");
    let unqualified = Graph::from_dot(&shorthand, &model).unwrap().remove(0);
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
    let model = utils::load_generic_model("sm");
    let mut source: DotGraph = DotGraph::from_string(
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
    let automatic = Graph::from_dot(&source.debug_dot(), &model)
        .unwrap()
        .remove(0);
    let mut projector = Atom::one();
    let mut sewn = [None, None];
    for (pair, edge, _) in source.iter_edges() {
        if let HedgePair::Unpaired { hedge, flow } = pair {
            let index = Atom::from(Aind::Hedge(u16::try_from(hedge.0).unwrap(), 0));
            let slot = Bispinor {}.new_rep(4).to_symbolic([index.clone()]);
            projector *= function!(
                if flow == Flow::Sink { GS.u } else { GS.ubar },
                edge.0,
                slot
            );
            // The outgoing copy is the source of the sewn edge, the incoming one its target.
            sewn[usize::from(flow == Flow::Sink)] = Some(index);
        }
    }
    // The automatic projector closes the colors of the sewn initial state.
    let top = model
        .particle_by_id(model.particle_id("t").unwrap())
        .unwrap();
    projector *= feynkit_amplitude::ColorSum::new(top)
        .unwrap()
        .expression(sewn.map(Option::unwrap));
    let projector = Aind::compact_to_model_hedge_slots(&projector).unwrap();
    source
        .global_data
        .statements
        .insert("projector".into(), projector.to_canonical_string());
    let explicit = Graph::from_dot(&source.debug_dot(), &model)
        .unwrap()
        .remove(0);
    // Source-authored and automatic tensors may retain different logical axis
    // orders. Incidence is the exact indexed expression and its named ports;
    // certify the complete value in its physical numerator context below.
    assert_eq!(
        explicit.global_prefactor.projector.expression(),
        automatic.global_prefactor.projector.expression(),
        "supplied wavefunctions must follow actual source incidence through sewing"
    );
    assert_eq!(
        explicit.global_prefactor.projector.structure().canonical(),
        automatic.global_prefactor.projector.structure().canonical(),
        "supplied projectors must retain native index labels, dimensions and variance"
    );
    assert_eq!(explicit.loop_momentum_basis, automatic.loop_momentum_basis);
    let explicit_numerator = explicit
        .numerator(&explicit.full_filter(), &explicit.empty_subgraph())
        .unwrap();
    let automatic_numerator = automatic
        .numerator(&automatic.full_filter(), &automatic.empty_subgraph())
        .unwrap();
    assert_eq!(
        explicit_numerator.get_single_atom().unwrap(),
        automatic_numerator.get_single_atom().unwrap()
    );
    let explicit_value = explicit_numerator
        .state
        .expr
        .try_mul(&explicit.global_numerator().unwrap())
        .unwrap();
    let automatic_value = automatic_numerator
        .state
        .expr
        .try_mul(&automatic.global_numerator().unwrap())
        .unwrap();
    assert!(
        explicit_value.same_value(&automatic_value),
        "sewn numerator/projector values and all residual logical ports must agree exactly"
    );
}

/// The projector of the sewn cross section `source` after summing every external spin
/// with `helicity` in `gauge`.
fn sewn_spin_sum(
    source: &str,
    model: &Model,
    helicity: Helicity,
    gauge: VectorPolarizationSumGauge,
) -> Atom {
    let graph = Graph::from_dot(source, model).unwrap().remove(0);
    let mut cross_section = CrossSectionGraph::new(graph);
    let mut runtime = RuntimeSettings::default();
    let Externals::Constant { helicities, .. } = &mut runtime.kinematics.externals;
    *helicities = vec![helicity; cross_section.graph.loop_momentum_basis.ext_edges.len()];
    let generation = GenerationSettings {
        vector_polarization_sum_gauge: gauge,
        ..Default::default()
    };
    cross_section
        .apply_spin_sum(model, &generation, &LockedRuntimeSettings::from(&runtime))
        .unwrap();
    cross_section
        .graph
        .global_prefactor
        .projector
        .expression()
        .expand()
}

#[test]
fn sewn_cross_section_spin_sums_use_the_edge_mass_override() {
    test_initialise().unwrap();
    let model = utils::load_generic_model("sm");
    let top = |mass: &str| {
        format!(
            r#"digraph sewn_top_self_energy {{
            final_state="t,g"
            ext[style=invis]
            ext -> a[id=0 particle=t is_cut=7{mass}]
            a -> b[id=1 particle=t lmb_id=0]
            b -> ext[id=2 particle=t is_cut=7{mass}]
            a -> b[id=3 particle=g]
        }}"#
        )
    };
    // A massless top's spin sum loses its mass term.
    let top_mass = Atom::var(symbol!("UFO::MT"));
    let gauge = VectorPolarizationSumGauge::LightLikeAxial;
    let massive = sewn_spin_sum(&top(""), &model, Helicity::Summed, gauge);
    let massless = sewn_spin_sum(&top(" mass=0"), &model, Helicity::Summed, gauge);
    assert!(massive.contains(&top_mass), "{massive}");
    assert!(!massless.contains(&top_mass), "{massless}");
    // Each sum contracts its slashed momentum through its own fresh Lorentz dummy.
    let lorentz_dummy = |sum: Atom| {
        sum.replace(parse!("spenso::mink(4, x_)").to_pattern())
            .with(parse!("spenso::mink(4, gammalooprs::sewn_mu)").to_pattern())
    };
    assert_eq!(
        lorentz_dummy(massless),
        lorentz_dummy(
            massive
                .replace(top_mass.to_pattern())
                .with(Atom::Zero)
                .expand()
        )
    );

    let z = |mass: &str| {
        format!(
            r#"digraph sewn_z_self_energy {{
            final_state="e-,e+"
            ext[style=invis]
            ext -> a[id=0 particle=Z is_cut=7{mass}]
            a -> b[id=1 particle="e-" lmb_id=0]
            b -> a[id=2 particle="e-"]
            b -> ext[id=3 particle=Z is_cut=7{mass}]
        }}"#
        )
    };
    // A massless Z boson takes the light-like axial sum instead of the Proca sum.
    let z_mass = Atom::var(symbol!("UFO::MZ"));
    let massive = sewn_spin_sum(&z(""), &model, Helicity::Summed, gauge);
    let massless = sewn_spin_sum(&z(" mass=0"), &model, Helicity::Summed, gauge);
    assert!(massive.contains(&z_mass), "{massive}");
    assert!(!massless.contains(&z_mass), "{massless}");
    assert_ne!(
        massless,
        massive
            .replace(parse!("UFO::MZ^-2").to_pattern())
            .with(Atom::Zero)
            .expand(),
        "the massless sum adds the axial terms to `-g`"
    );
    // The covariant sum averages a massless Z boson over two instead of three states.
    let feynman = VectorPolarizationSumGauge::Feynman;
    let averaged = |mass| sewn_spin_sum(&z(mass), &model, Helicity::SummedAveraged, feynman);
    assert_eq!(
        (averaged(" mass=0") * Atom::num(2) - averaged("") * Atom::num(3)).expand(),
        Atom::Zero
    );
}

#[test]
fn full_numerator_requires_one_q3_structure_argument() {
    test_initialise().unwrap();
    let mut graph: Graph = crate::graph::Graph::from_dot(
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
        let mut source: linnet::parser::DotGraph = linnet::parser::DotGraph::from_string(
            graph.dot_serialize(&Default::default()).unwrap(),
        )
        .unwrap();
        source
            .global_data
            .statements
            .insert(attribute.into(), nested_q.to_canonical_string());
        let error = Graph::from_dot(&source.debug_dot(), &graph.model)
            .err()
            .expect("malformed raw global momentum must be rejected");
        assert!(
            error.to_string().contains("found no edge argument"),
            "malformed raw global {attribute} must be rejected: {error:?}"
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

        let error =
            crate::graph::Graph::from_dot(&malformed, &crate::utils::load_generic_model("scalars"))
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
    let graph: Graph = dot!(digraph missing_hedge_dod{
    graph [projector=1]
                   ext_in [style=invis]
                   ext_out [style=invis]
                   A [num=1 dod=0]
                   ext_in -> A [particle=H mass=0 name=e_in num=1 dod=-2]
                   A -> ext_out [particle=H mass=0 name=e_out num=1 dod=-2]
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
    let graph = Graph::from_dot(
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
    let graph: Graph = dot!(digraph missing_vertex_dod{
    graph [projector=1]
                   ext_in [style=invis]
                   ext_out [style=invis]
                   A [num=1]
                   ext_in -> A [particle=H mass=0 name=e_in num=1 dod=-2]
                   A -> ext_out [particle=H mass=0 name=e_out num=1 dod=-2]
               })
    .unwrap();

    let dod = &graph.underlying[NodeIndex(0)].dod;
    assert_eq!(dod.value, 0);
    assert!(dod.autogenerated);
}

#[test]
fn open_fundamental_color_requires_an_explicit_projector() {
    test_initialise().unwrap();
    let mut graph: Graph = crate::graph::Graph::from_dot(stringify!(
        digraph open_fundamental_color {
            num = "1/3*spenso::g(spenso::dind(spenso::cof(3,gammalooprs::hedge(0,1))),spenso::cof(3,gammalooprs::hedge(1,1)))"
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
    let graph: eyre::Result<Graph> = dot!(digraph invalid_vacuum_basis {
 graph [projector=1]
        edge [num=1 mass=2]
        node [num=1]
        a -> b [particle=H id=0 lmb_id=0]
        b -> a [particle=H id=1 lmb_id=1]
    }, &crate::utils::load_generic_model("sm"));
    let error = graph
        .err()
        .expect("an overcomplete loop basis must be rejected");
    assert!(
        format!("{error:?}").contains("do not form a spanning forest"),
        "unexpected basis-validation error: {error:?}"
    );
}

#[test]
fn vacuum_tadpoles_keep_all_loop_generators_without_external_legs() {
    use linnet::half_edge::subgraph::SubSetLike;

    test_initialise().unwrap();
    let graphs: Vec<Graph> = dot!(
        digraph canonical_vacuum {
 graph [projector=1]
            edge [num=1 mass=2]
            node [num=1]
            a -> a [particle=H id=0 lmb_id=0]
            a -> a [particle=H id=1 lmb_id=1]
        }
        digraph specified_vacuum {
 graph [projector=1]
            edge [num=1 mass=2]
            node [num=1]
            a -> a [particle=H id=0 lmb_id=1]
            a -> a [particle=H id=1 lmb_id=0]
        }
        digraph disconnected_vacuum {
 graph [projector=1]
            edge [num=1 mass=2]
            node [num=1]
            a -> a [particle=H id=0 lmb_id=1]
            b -> b [particle=H id=1 lmb_id=0]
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
        let exported = graph.dot_serialize(&DotExportSettings::default()).unwrap();
        let reparsed: Graph = exported
            .into_graph(&crate::utils::load_generic_model("sm"))
            .unwrap();
        assert_eq!(reparsed.loop_momentum_basis, *lmb);
    }
}

#[test]
fn rqft_ghost_explicit_bases_preserve_signed_native_routing() {
    test_initialise().unwrap();
    let model = Arc::new(utils::load_generic_model("sm"));
    let source = include_str!("../../../../../tests/resources/graphs/uv_tests/rqft_ghG_3l.dot");
    let diagrams = DotDiagram::from_dot_set(Arc::clone(&model), source).unwrap();
    assert_eq!(diagrams.len(), 78);
    // Linnet's edge chart is not DOT statement order. Identify the original
    // pinned directions by their endpoints and particle, with the authored
    // lmb_id distinguishing the first of the two parallel gluons in d43/d46.
    for (name, expected) in [
        (
            "d37",
            [("v3", "v1", "g"), ("v4", "v3", "g"), ("v5", "v6", "ghG")],
        ),
        (
            "d42",
            [("v3", "v1", "ghG"), ("v4", "v3", "g"), ("v5", "v6", "d")],
        ),
        (
            "d43",
            [("v3", "v1", "ghG"), ("v4", "v3", "g"), ("v6", "v5", "g")],
        ),
        (
            "d44",
            [("v3", "v1", "ghG"), ("v4", "v3", "g"), ("v5", "v6", "ghG")],
        ),
        (
            "d45",
            [("v1", "v4", "ghG"), ("v3", "v2", "g"), ("v5", "v6", "d")],
        ),
        (
            "d46",
            [("v1", "v4", "ghG"), ("v3", "v2", "g"), ("v6", "v5", "g")],
        ),
        (
            "d47",
            [("v1", "v4", "ghG"), ("v3", "v2", "g"), ("v5", "v6", "ghG")],
        ),
    ] {
        let dot = diagrams
            .iter()
            .find(|dot| dot.diagram.name() == Some(name))
            .unwrap();
        let diagram = dot.apply_feynman_rules().unwrap();
        let selected = &diagram.loop_momentum_basis().loop_edges;
        assert_eq!(selected.len(), 3, "{name}");
        for (local, (edge, (source, target, particle))) in selected.iter().zip(expected).enumerate()
        {
            let (_, endpoints, data) = diagram.edges().find(|(id, _, _)| id == edge).unwrap();
            assert_eq!(
                diagram.vertex(endpoints.source).unwrap().name,
                source,
                "{name}: loop {local}"
            );
            assert_eq!(
                diagram.vertex(endpoints.target).unwrap().name,
                target,
                "{name}: loop {local}"
            );
            assert_eq!(
                diagram.model().particle_by_id(data.particle).unwrap().name,
                particle,
                "{name}: loop {local}"
            );
            assert_eq!(
                dot.attributes.edges[edge.0].get("lmb_id"),
                Some(&local.to_string()),
                "{name}: the selected edge must carry its original explicit loop slot"
            );
            assert!(dot.source_map.edges().contains(edge));
            if local == 2 && matches!(name, "d43" | "d46") {
                assert_eq!(
                    diagram
                        .edges()
                        .filter(|(_, ends, other)| *ends == endpoints
                            && other.particle == data.particle)
                        .count(),
                    2,
                    "{name}: preserve the parallel-edge distinction"
                );
            }
            let signature = &diagram.loop_momentum_basis().edge_signatures[edge];
            assert_eq!(signature.loops.len(), 3);
            for column in 0..3 {
                assert_eq!(
                    signature.loops.get(column),
                    Some(if local == column {
                        SignOrZero::Plus
                    } else {
                        SignOrZero::Zero
                    }),
                    "{name}: {edge:?}"
                );
            }
            assert!(
                signature
                    .external
                    .iter()
                    .all(|sign| sign == SignOrZero::Zero)
            );
        }
        // Exercise the runtime boundary and the fingerprinted native export,
        // retaining every signed row, factor and graph incidence.
        let runtime = Graph::from_dot_diagram(dot).unwrap();
        let transported: MomentumBasis = (&runtime.loop_momentum_basis).into();
        assert_eq!(
            transported,
            diagram
                .loop_momentum_basis()
                .to_routing(diagram.underlying())
        );
        let exported = diagram.to_dot().unwrap();
        let imported = FeynmanDiagram::from_dot(Arc::clone(&model), &exported).unwrap();
        assert_eq!(
            imported.loop_momentum_basis(),
            diagram.loop_momentum_basis()
        );
        assert_eq!(imported.overall_factor(), diagram.overall_factor());
        assert_eq!(
            imported.numerator_prefactor(),
            diagram.numerator_prefactor()
        );
        assert_eq!(imported.projector(), diagram.projector());
        assert_eq!(imported.to_dot().unwrap(), exported);
    }
}

#[test]
fn legacy_dot_names_the_explicit_conversion() {
    test_initialise().unwrap();
    let model = Arc::new(utils::load_generic_model("sm"));
    let input = r#"digraph { ext [style=invis]; ext -> a [particle_id=0]; a -> ext [particle_id=0]; a -> ext [particle_id=0]; }"#;
    let Err(DiagramError::InvalidDotAttribute {
        attribute: "particle_id",
        value,
        ..
    }) = FeynmanDiagram::from_dot(Arc::clone(&model), input)
    else {
        panic!("legacy model indices must be rejected with conversion guidance")
    };
    assert!(value.contains("replace each `particle_id` by `particle`"));
    assert!(value.contains("delete `vertex_rule_id`"));
    assert!(value.contains("keep `lmb_id`"));
    assert!(matches!(
        FeynmanDiagram::from_compact_dot(Arc::clone(&model), DotGraph::from_string(input).unwrap()),
        Err(DiagramError::InvalidDotAttribute {
            attribute: "particle_id",
            ..
        })
    ));
    let converted = input.replace("particle_id=0", "particle=g");
    FeynmanDiagram::from_dot(Arc::clone(&model), &converted)
        .unwrap()
        .validate()
        .unwrap();
}

/// A Standard Model amplitude whose vertices each bind a different rule: QCD, electroweak
/// gauge, Yukawa, Higgs-gauge, charged- and neutral-current.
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

type ModelBindings = (
    std::collections::BTreeMap<String, String>,
    std::collections::BTreeMap<String, String>,
);

/// Vertex names with their rule names, and edge names with their particle names.
fn many_rule_bindings(model: &crate::model::Model, graph: &Graph) -> ModelBindings {
    let vertices = graph
        .underlying
        .iter_nodes()
        .filter_map(|(_, _, vertex)| {
            let rule = vertex.vertex_rule?;
            Some((
                vertex.name.value.clone(),
                model.vertex_rule_by_id(rule).unwrap().name.clone(),
            ))
        })
        .collect();
    let edges = graph
        .underlying
        .iter_edges()
        .map(|(_, _, edge)| {
            (
                edge.data.name.value.clone(),
                model
                    .particle_by_id(edge.data.particle.particle())
                    .unwrap()
                    .name
                    .clone(),
            )
        })
        .collect();
    (vertices, edges)
}

/// The published stack's `runtime_dot_round_trip_keeps_many_distinct_standard_model_rules`,
/// through the port's `from_dot` and default DOT export: model entities are written by name and
/// bind to the same rules and particles in a model whose records are reordered.
#[test]
fn runtime_dot_round_trip_keeps_many_distinct_standard_model_rules() {
    test_initialise().unwrap();
    let model = crate::utils::load_generic_model("sm");
    let graph = Graph::from_dot(MANY_RULE_AMPLITUDE, &model)
        .unwrap()
        .remove(0);
    let expected = many_rule_bindings(&model, &graph);
    let rules = expected
        .0
        .values()
        .map(String::as_str)
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(
        rules.len(),
        10,
        "each vertex must bind a distinct rule: {rules:?}"
    );
    let exported = graph
        .dot_serialize(&crate::processes::DotExportSettings::default())
        .unwrap();
    assert!(
        !exported.contains("particle_id") && !exported.contains("vertex_rule_id"),
        "exported DOT must identify model entities by name"
    );
    let restored = Graph::from_dot(&exported, &model).unwrap().remove(0);
    assert_eq!(many_rule_bindings(&model, &restored), expected);

    let mut definition = serde_json::to_value(&model).unwrap();
    definition["particles"].as_array_mut().unwrap().reverse();
    definition["vertex_rules"].as_array_mut().unwrap().reverse();
    let reordered = crate::model::Model::from_json(&definition.to_string()).unwrap();
    assert_ne!(model.fingerprint(), reordered.fingerprint());
    let restored = Graph::from_dot(&exported, &reordered).unwrap().remove(0);
    assert_eq!(many_rule_bindings(&reordered, &restored), expected);
}

#[test]
fn edge_mass_and_numerator_shorthand_round_trip_and_match_full_numerator() {
    test_initialise().unwrap();
    let model = utils::load_generic_model("sm");
    let by_mass = Graph::from_dot(&haa_top_loop("mass=0"), &model)
        .unwrap()
        .remove(0);
    let by_slashed = Graph::from_dot(
        &haa_top_loop(r#"mass=0, num="𝑖*gamma(bis(4,sink(1)),bis(4,source(1)),Q(eid,mink(4)))""#),
        &model,
    )
    .unwrap()
    .remove(0);
    let by_chain = Graph::from_dot(
        &haa_top_loop(
            r#"mass=0, num="𝑖*chain(bis(4,sink(1)),bis(4,source(1)),gamma(in,out,Q(eid,mink(4))))""#,
        ),
        &model,
    )
    .unwrap()
    .remove(0);
    let by_named_dummy = Graph::from_dot(
        &haa_top_loop(
            r#"mass=0, num="𝑖*Q(eid,mink(4,mu))*gamma(bis(4,sink(1)),bis(4,source(1)),mink(4,mu))""#,
        ),
        &model,
    )
    .unwrap()
    .remove(0);

    // Every variant computes UV dod cleanly and simplifies to the same full numerator.
    let full_num = |graph: &Graph, do_gamma_algebra: bool| -> String {
        let dot = graph
            .to_dot_graph_with_settings(&DotExportSettings {
                output_full_numerator: true,
                do_gamma_algebra,
                ..Default::default()
            })
            .unwrap();
        dot.global_data.statements["full_num"].clone()
    };
    let reference_num = full_num(&by_mass, false);
    assert!(!reference_num.is_empty());
    assert_eq!(full_num(&by_slashed, false), reference_num);
    assert_eq!(full_num(&by_named_dummy, false), reference_num);
    let gamma_simplified_ref = full_num(&by_mass, true);
    assert_eq!(full_num(&by_slashed, true), gamma_simplified_ref);
    assert_eq!(full_num(&by_chain, true), gamma_simplified_ref);
    assert_eq!(full_num(&by_named_dummy, true), gamma_simplified_ref);
    // Short export of the `mass=0` graph omits `num`, and both levels round-trip.
    let short_mass = by_mass
        .dot_serialize(&DotExportSettings::default())
        .unwrap();
    assert!(
        !short_mass.contains("num="),
        "short export of mass=0 top must not write an explicit num:\n{short_mass}"
    );
    for graph in [&by_mass, &by_slashed, &by_chain, &by_named_dummy] {
        serialization::assert_levels_round_trip(graph, &model);
    }
}

/// A top-loop `H -> a a` graph whose first top edge carries `top_attrs`.
fn haa_top_loop(top_attrs: &str) -> String {
    format!(
        r#"digraph haa {{
            ext [style=invis];
            ext -> v0 [particle="H"];
            v0 -> v1 [particle="t", {top_attrs}];
            v1 -> v2 [particle="t"];
            v2 -> v0 [particle="t"];
            v1 -> ext [particle="a"];
            v2 -> ext [particle="a"];
        }}"#
    )
}

#[test]
fn zero_edge_mass_overrides_are_massless_at_runtime() {
    test_initialise().unwrap();
    let model = utils::load_generic_model("sm");
    for mass in ["0", "ZERO"] {
        let graph = Graph::from_dot(&haa_top_loop(&format!("mass={mass}")), &model)
            .unwrap()
            .remove(0);
        let (_, _, top) = graph
            .underlying
            .iter_edges()
            .find(|(_, _, edge)| {
                matches!(
                    edge.data.particle,
                    PossibleParticle::MassOverriddenParticle { .. }
                )
            })
            .expect("the overridden top edge");
        assert!(
            top.data.particle.is_massless(&model),
            "mass={mass} must classify the top edge as massless"
        );
        assert!(!top.data.is_massive(&model), "mass={mass}");
        assert!(matches!(top.data.mass, EdgeMass::Zero), "mass={mass}");
    }
}

/// A top bubble whose first top edge has the graph-local mass `MT`.
const LOCAL_MT_MASS: &str = r#"digraph local_mt_mass {
        graph [params="MT"]
        ext [style=invis]
        ext -> a [id=0 particle=a]
        a -> b [id=1 particle=t lmb_id=0 mass="MT"]
        b -> a [id=2 particle=t]
        b -> ext [id=3 particle=a]
    }"#;

#[test]
fn graph_local_edge_mass_drives_both_numerator_and_mass_value() {
    test_initialise().unwrap();
    let model = utils::load_generic_model("sm");
    let mut graph = Graph::from_dot(LOCAL_MT_MASS, &model).unwrap().remove(0);
    let local_mt = Atom::var(symbol!("gammalooprs::MT"));
    let model_mt = Atom::var(symbol!("UFO::MT"));
    let local_value = Complex::new_re(F(3.0));
    let local_position = graph
        .param_builder
        .pairs
        .additional_params
        .value_range
        .start;
    graph.param_builder.values[0][local_position] = local_value;
    let model_value = model
        .get_symbol_value(UFOSymbol(symbol!("UFO::MT")))
        .unwrap();
    assert_ne!(model_value, local_value);

    let mut saw_local = false;
    let mut saw_model = false;
    for (_, _, edge) in graph.underlying.iter_edges() {
        if !edge.data.particle.is_fermion(&model) {
            continue;
        }
        let numerator = edge.data.num.expression();
        let mass = edge.data.mass_value::<f64>(&model, &graph.param_builder);
        if let PossibleParticle::MassOverriddenParticle { .. } = edge.data.particle {
            assert!(
                numerator.contains(&local_mt) && !numerator.contains(&model_mt),
                "the local mass must enter the generated numerator: {numerator}"
            );
            assert!(matches!(edge.data.mass, EdgeMass::Evaluator(_)));
            assert_eq!(mass, Some(local_value));
            saw_local = true;
        } else {
            assert!(numerator.contains(&model_mt), "{numerator}");
            assert_eq!(mass, Some(model_value));
            saw_model = true;
        }
    }
    assert!(saw_local && saw_model);
}

/// The overridden edges of `graph` carry the graph-local scalar `local` as their
/// symbolic mass, and its graph-local value as their numeric mass, which differs from
/// the model's top mass.
fn assert_graph_local_edge_mass(mut graph: Graph, model: &Model, local: &Atom) {
    let local_value = Complex::new_re(F(3.0));
    let local_params = &graph.param_builder.pairs.additional_params;
    let local_position = local_params.value_range.start
        + local_params
            .params
            .iter()
            .position(|param| param == local)
            .expect("the local mass is a graph parameter");
    graph.param_builder.values[0][local_position] = local_value;
    let model_value = model
        .get_symbol_value(UFOSymbol(symbol!("UFO::MT")))
        .unwrap();
    assert_ne!(model_value, local_value);
    let overridden = graph
        .underlying
        .iter_edges()
        .filter(|(_, _, edge)| {
            matches!(
                edge.data.particle,
                PossibleParticle::MassOverriddenParticle { .. }
            )
        })
        .map(|(_, _, edge)| {
            assert_eq!(&edge.data.particle.mass_atom(model), local);
            assert!(matches!(edge.data.mass, EdgeMass::Evaluator(_)));
            assert_eq!(
                edge.data.mass_value::<f64>(model, &graph.param_builder),
                Some(local_value)
            );
        })
        .count();
    assert_eq!(overridden, 1);
}

#[test]
fn annotated_edge_mass_resolves_in_the_graph_local_scope() {
    test_initialise().unwrap();
    let model = utils::load_generic_model("sm");
    let graph = Graph::from_dot(LOCAL_MT_MASS, &model).unwrap().remove(0);
    let full = DotExportSettings {
        include_autogenerated_fields: true,
        ..Default::default()
    };
    let annotated = graph.to_dot_graph_with_settings(&full).unwrap();
    assert_eq!(DotDialect::of(&annotated), DotDialect::Annotated);
    let params = annotated.global_data.statements[RuntimeDotKeys::PARAMS].clone();
    // An unqualified graph-local mass, and one the model does not define, keep their
    // graph-local scope in the annotated dialect, beside its explicit numerators.
    for (local, params) in [("MT", params.clone()), ("MLOC", format!("{params};MLOC"))] {
        let mut dot = annotated.clone();
        dot.global_data
            .statements
            .insert(RuntimeDotKeys::PARAMS.to_owned(), params);
        let edges = dot
            .iter_edges()
            .map(|(_, edge, _)| edge)
            .collect::<Vec<_>>();
        let mut masses = 0;
        for edge in edges {
            let statements = &mut dot.graph[edge].statements;
            let explicit = statements.contains_key(DotKeys::NUMERATOR);
            if let Some(mass) = statements.get_mut(DotKeys::MASS) {
                assert!(explicit);
                *mass = local.to_owned();
                masses += 1;
            }
        }
        assert_eq!(masses, 1);
        let text = dot.debug_dot();
        let imported = Graph::from_dot(&text, &model).unwrap().remove(0);
        let symbol = Atom::var(symbol!(&format!("gammalooprs::{local}")));
        assert_graph_local_edge_mass(imported, &model, &symbol);
    }
}

#[test]
fn edge_numerator_error_with_local_eid_is_not_masked_by_momentum_diagnostics() {
    test_initialise().unwrap();
    let model = utils::load_generic_model("sm");
    let bad = r#"digraph haa_bad_gamma {
        ext [style=invis];
        ext -> v0 [particle="H"];
        v0 -> v1 [particle="t", num="𝑖*Q(eid,mink(4,mu))*gamma(bis(4,sink(1)),bis(4,source(1)))"];
        v1 -> v2 [particle="t"];
        v2 -> v0 [particle="t"];
        v1 -> ext [particle="a"];
        v2 -> ext [particle="a"];
    }"#;
    let err = Graph::from_dot(bad, &model)
        .err()
        .expect("bad gamma arity must fail");
    let message = format!("{err:#}");
    assert!(
        message.contains("gamma") && !message.contains("non-canonical edge argument"),
        "expected gamma arity error rather than masked eid error, got: {message}"
    );
}

#[test]
fn triangle_with_flat_compact_contraction_supports_uv_dod_energy_check_and_feynkit_expansion() {
    test_initialise().unwrap();
    let model = utils::load_generic_model("scalars");
    let dot_with_edge3_num = |num: &str| {
        triangle_fixture(3, None).replace(
            "v4 -> v5 [id=3 lmb_id=0]",
            &format!(r#"v4 -> v5 [id=3 lmb_id=0 num="{num}"]"#),
        )
    };
    let compact_source = dot_with_edge3_num("♭(Q(eid,mink(4)),Q(eid,mink(4)))");
    let explicit_source =
        dot_with_edge3_num("Q(eid,mink(4,mu))*Q(eid,mink(4,nu))*♭(mink(4,mu),mink(4,nu))");

    let compact = Graph::from_dot(&compact_source, &model).unwrap().remove(0);
    let explicit = Graph::from_dot(&explicit_source, &model).unwrap().remove(0);
    let full = compact.full_filter();

    // 1 loop in 4D with 3 scalar propagators (-6) and quadratic `♭(Q, Q)` (+2):
    // four-dimensional degree is 4 - 6 + 2 = 0, and energy degree is 0 - 3*1 = -3.
    let four_d_dod = compact.compute_dod(&full);
    assert_eq!(four_d_dod, 0);
    assert_eq!(four_d_dod, explicit.compute_dod(&explicit.full_filter()));
    let energy_dod = four_d_dod - 3 * compact.n_loops(&full) as i32;
    assert_eq!(energy_dod, -3);
    compact
        .ensure_energy_convergent_cycles(&full)
        .expect("energy degree -3 must pass cycle convergence check");

    // FeynKit's local UV Taylor expansion materializes the compact contraction before
    // routing and rescaling, matching the explicitly indexed numerator.
    let feynkit_model = Arc::new(model.clone());
    let feynkit_compact = DotDiagram::from_dot(Arc::clone(&feynkit_model), &compact_source)
        .unwrap()
        .diagram;
    let feynkit_explicit = DotDiagram::from_dot(Arc::clone(&feynkit_model), &explicit_source)
        .unwrap()
        .diagram;
    let uv_mass = Atom::var(symbol!("gammalooprs::mUV"));
    let empty_powers = std::collections::BTreeMap::new();
    let compact_uv = feynkit_compact
        .uv_expansion_tensor_of(
            &feynkit_compact.internal_subgraph(),
            &uv_mass,
            4,
            None,
            &empty_powers,
        )
        .expect("FeynKit UV expansion must materialize compact ♭(Q, Q)");
    let explicit_uv = feynkit_explicit
        .uv_expansion_tensor_of(
            &feynkit_explicit.internal_subgraph(),
            &uv_mass,
            4,
            None,
            &empty_powers,
        )
        .unwrap();
    assert_eq!(
        compact_uv
            .contract(Default::default())
            .unwrap()
            .expression(),
        explicit_uv
            .contract(Default::default())
            .unwrap()
            .expression()
    );
}
