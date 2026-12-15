//! Regression snapshot for the finalized FeynKit/GammaLoop graph boundary.
//! It covers scalar and vector loops, fermions and antifermions, amplitude
//! dangling edges and sewn cross-section initial states. The reference includes
//! current main's Standard Model corrections and the native initial-state and
//! ghost-loop conventions. Every coordinate and symbolic fragment is compared
//! exactly, without reimporting or rewriting the stored reference.
//! The staged frame migration is certified against the preserved approved input
//! in docs/architecture/evidence/generation-integration/runtime-admission.json.

use std::iter;
use std::sync::Arc;

use crate::debug_tags;
use crate::graph::Graph;
use crate::graph::autogen::Autogen;
use crate::graph::parse::serialization::tests::assert_levels_round_trip;
use crate::model::Model;
use crate::uv::UltravioletGraph;
use feynkit_generator::{
    Bridges, BuiltDiagramSet, Cuts, GenerationType, Loops, Naming, NumeratorOptions, Process,
    Request, Restrict, Run, Symmetrize, TopologyRules,
};
use feynkit_graph::DiagramSpectatorCut;
use linnet::half_edge::involution::Hedge;
use linnet::half_edge::subgraph::{SuBitGraph, SubSetLike};
use serde_json::ser;
use serde_json::{Value, json};
use symbolica::atom::AtomCore;

fn selection(selected: &SuBitGraph) -> Vec<usize> {
    selected.included_iter().map(|hedge| hedge.0).collect()
}

/// The runtime frame of `graph`. A selection-only graph also records its spectator cuts; the
/// stored reference has none, so the key is omitted for every other graph.
fn snapshot(graph: &Graph, model: &Model) -> Value {
    let mut snapshot = physical_snapshot(graph, model);
    if !graph.finalized_spectator_cuts.is_empty() {
        snapshot["spectator_cuts"] = serde_json::to_value(&graph.finalized_spectator_cuts).unwrap();
    }
    snapshot
}

fn physical_snapshot(graph: &Graph, model: &Model) -> Value {
    let edges = graph.underlying.iter_edges().map(|(pair, edge, data)| {
        let signature = &graph.loop_momentum_basis.edge_signatures[edge];
        json!({
            "id":edge.0,"pair":format!("{pair:?}"),"orientation":format!("{:?}",data.orientation),
            "particle":data.data.particle.particle().index(),
            "num":crate::graph::parse::NumeratorInterface::export(&data.data.num.value).0.to_canonical_string(),"dummy":data.data.is_dummy,
            "mass":data.data.particle.mass_atom(model).to_canonical_string(),
            "internal":signature.internal.iter().map(|x|format!("{x:?}")).collect::<Vec<_>>(),
            "external":signature.external.iter().map(|x|format!("{x:?}")).collect::<Vec<_>>()
        })
    }).collect::<Vec<_>>();
    let vertices=graph.underlying.iter_nodes().map(|(node,_,data)| json!({
        "id":node.0,"rule":data.vertex_rule.map(|rule|rule.index()),"num":crate::graph::parse::NumeratorInterface::export(&data.num.value).0.to_canonical_string()
    })).collect::<Vec<_>>();
    let hedges=(0..graph.underlying.n_hedges()).map(|index| {
        let hedge=Hedge(index);
        json!({"id":index,"node":graph.underlying.node_id(hedge).0,"edge":graph.underlying[&hedge].0,
            "flow":format!("{:?}",graph.underlying.flow(hedge)),"ufo_order":graph.underlying[hedge].ufo_order.value})
    }).collect::<Vec<_>>();
    json!({"edges":edges,"vertices":vertices,"hedges":hedges,
        "tree":selection(&graph.loop_momentum_basis.tree),
        "loop_edges":graph.loop_momentum_basis.loop_edges.iter().map(|edge|edge.0).collect::<Vec<_>>(),
        "external_edges":graph.loop_momentum_basis.ext_edges.iter().map(|edge|edge.0).collect::<Vec<_>>(),
        "initial_left":selection(&graph.initial_state_cut.left),"initial_right":selection(&graph.initial_state_cut.right),
        "num":graph.numerator(&graph.full_filter(),&graph.empty_subgraph()).unwrap().get_single_atom().unwrap().to_canonical_string(),
        "overall":graph.overall_factor.to_canonical_string(),"prefactor":crate::graph::parse::NumeratorInterface::export(&graph.global_prefactor.num).0.to_canonical_string(),
        "projector":crate::graph::parse::NumeratorInterface::export(&graph.global_prefactor.projector).0.to_canonical_string(),
        "cuts":graph.finalized_cuts.iter().map(|cut|json!({"cut":selection(&cut.cut.left),"opposite":selection(&cut.cut.right),"left":selection(&cut.left),"right":selection(&cut.right)})).collect::<Vec<_>>(),
        "thresholds":graph.finalized_topology_threshold_candidates.iter().map(|cut|json!({"cut":selection(&cut.cut.left),"opposite":selection(&cut.cut.right),"left":selection(&cut.left),"right":selection(&cut.right)})).collect::<Vec<_>>()
    })
}

#[test]
fn finalized_graph_matches_gammaloop_reference() {
    crate::initialisation::test_initialise().unwrap();
    let cases = [
        (
            "scalar_amplitude",
            "scalars",
            GenerationType::Amplitude,
            Process::new(["scalar_1"], ["scalar_1"]),
            1,
        ),
        (
            "scalar_cross_section",
            "scalars",
            GenerationType::CrossSection,
            Process::new(["scalar_1"], ["scalar_1", "scalar_1"]),
            1,
        ),
        (
            "fermion_amplitude",
            "sm",
            GenerationType::Amplitude,
            Process::new(["e-", "e+"], ["mu-", "mu+"]),
            0,
        ),
        (
            "vector_amplitude",
            "sm",
            GenerationType::Amplitude,
            Process::new(["g"], ["g"]),
            1,
        ),
        (
            "fermion_cross_section",
            "sm",
            GenerationType::CrossSection,
            Process::new(["e-", "e+"], ["a"]),
            0,
        ),
    ];
    let mut result = serde_json::Map::new();
    for (name, model, generation_type, process, loops) in cases {
        let model = Arc::new(crate::utils::load_generic_model(model));
        let request = match generation_type {
            GenerationType::Amplitude => Request::amplitude(process, Loops::total(loops..=loops)),
            GenerationType::CrossSection => {
                Request::cross_section(process, Loops::forward(loops..=loops))
                    .with_cuts(Cuts::new().with_blobs(1..=1).with_spectators(0..=0))
            }
        }
        .with_topology(
            TopologyRules::new()
                .with_self_loops(false)
                .with_max_vertices(2),
        );
        let generated = generate(request, &model);
        assert!(!generated.is_empty(), "{name}");
        let snapshots = generated
            .iter()
            .map(|diagram| {
                let snapshot = snapshot(&Graph::from_feynkit(diagram, None, true).unwrap(), &model);
                debug_tags!(#generation, #graph, #inspect, #dump;
                    stage = "finalized_reference_boundary",
                    case = name,
                    file.native = %diagram.to_json().unwrap(),
                    file.denominator = %diagram.denominator_expression().unwrap().to_canonical_string(),
                    file.public_routing = ?diagram.clone().with_canonical_loop_momentum_basis().unwrap().loop_momentum_basis(),
                    file.runtime = %snapshot,
                    "Finalized native and runtime reference frames"
                );
                snapshot
            })
            .collect::<Vec<_>>();
        result.insert(name.into(), json!(snapshots));
    }
    let expected: serde_json::Map<String, Value> =
        serde_json::from_str(include_str!("finalized_reference.json")).unwrap();
    assert_eq!(
        result.keys().collect::<Vec<_>>(),
        expected.keys().collect::<Vec<_>>()
    );
    let mut differences = Vec::new();
    for (name, diagrams) in &result {
        let diagrams = diagrams.as_array().unwrap();
        let reference = expected[name].as_array().unwrap();
        assert_eq!(diagrams.len(), reference.len(), "diagram inventory: {name}");
        // Canonical naming owns enumeration order; this boundary pins complete frames.
        let mut diagrams = diagrams.iter().collect::<Vec<_>>();
        let mut reference = reference.iter().collect::<Vec<_>>();
        diagrams.sort_by_cached_key(|diagram| diagram.to_string());
        reference.sort_by_cached_key(|diagram| diagram.to_string());
        for (index, (actual, expected)) in diagrams.into_iter().zip(reference).enumerate() {
            for (field, expected) in expected.as_object().unwrap() {
                if &actual[field] != expected {
                    differences.push(json!({
                        "case": name, "diagram": index, "field": field,
                        "actual": actual[field], "expected": expected,
                    }));
                }
            }
        }
    }
    assert!(
        differences.is_empty(),
        "{}",
        ser::to_string_pretty(&differences).unwrap()
    );
}

#[test]
fn finalized_snapshot_round_trips_selection_only_spectator_cuts() {
    use crate::GammaLoopContextContainer;
    use crate::processes::DotExportSettings;
    use std::io::Cursor;
    use symbolica::state::State;

    crate::initialisation::test_initialise().unwrap();
    let model = Arc::new(crate::utils::load_generic_model("scalars"));
    // A one-loop forward graph with three final-state scalars has no spectator-free cut, so a
    // spectator range selects it only through a spectator cut and it is finalized as a
    // selection-only diagram.
    let generated = generate(
        Request::cross_section(
            Process::new(
                ["scalar_0", "scalar_0"],
                ["scalar_0", "scalar_0", "scalar_0"],
            ),
            Loops::forward(1..=1),
        )
        .with_cuts(Cuts::new().with_blobs(1..=1).with_spectators(0..=1))
        .with_topology(TopologyRules::new().with_max_vertices(4))
        .with_restrict(Restrict::new().only_vertices(["V_3_SCALAR_000"])),
        &model,
    );
    let selection_only = generated
        .iter()
        .filter(|diagram| diagram.is_selection_only())
        .collect::<Vec<_>>();
    assert!(!selection_only.is_empty());
    let mut symbols = Vec::new();
    State::export(&mut symbols).unwrap();
    let state_map = State::import(&mut Cursor::new(symbols), None).unwrap();
    for diagram in selection_only {
        let graph = Graph::from_feynkit(diagram, None, true).unwrap();
        assert!(graph.finalized_cuts.is_empty());
        assert!(graph.finalized_topology_threshold_candidates.is_empty());
        assert_eq!(
            graph.finalized_spectator_cuts.len(),
            diagram.spectator_cuts().len()
        );
        let stored = snapshot(&graph, &model)["spectator_cuts"].clone();
        let restored: Vec<DiagramSpectatorCut> = serde_json::from_value(stored).unwrap();
        assert_eq!(restored, graph.finalized_spectator_cuts);

        // `save dot` writes the canonical form, and `import graphs` restores the state.
        let dot = graph.dot_serialize(&DotExportSettings::default()).unwrap();
        assert!(dot.contains("spectator_cuts"), "{dot}");
        let imported = Graph::from_dot(&dot, &model).unwrap().remove(0);
        assert!(imported.finalized_cuts.is_empty());
        assert_eq!(
            imported.finalized_spectator_cuts,
            graph.finalized_spectator_cuts
        );
        assert_eq!(
            imported
                .dot_serialize(&DotExportSettings::default())
                .unwrap(),
            dot
        );

        // Saved states keep it too.
        let bytes = bincode::encode_to_vec(&graph, bincode::config::standard()).unwrap();
        let context = GammaLoopContextContainer {
            model: &model,
            state_map: &state_map,
        };
        let (decoded, consumed): (Graph, usize) =
            bincode::decode_from_slice_with_context(&bytes, bincode::config::standard(), context)
                .unwrap();
        assert_eq!(consumed, bytes.len());
        assert_eq!(
            decoded.finalized_spectator_cuts,
            graph.finalized_spectator_cuts
        );
    }
}

/// The finalized diagrams of `request`, built as the reference builds them: on one thread,
/// with diagrams named `D...`.
fn generate(request: Request, model: &Arc<Model>) -> BuiltDiagramSet {
    let run = Run::default().threads(1);
    request
        .generate(Arc::clone(model), &run)
        .unwrap()
        .build(
            &NumeratorOptions::default().with_naming(Naming::prefix("D")),
            &run,
        )
        .unwrap()
}

/// The four `save dot` level identities on generated graphs: an export at either level
/// imports to a graph whose full and short exports are unchanged. Vertex names that sort
/// unlike the vertex indices (`v10 < v2` from eleven vertices on, or production names starting
/// at `v4`) once paired one vertex's runtime attributes with another's.
#[test]
fn generated_graphs_keep_their_dot_exports_at_both_levels() {
    crate::initialisation::test_initialise().unwrap();
    let model = Arc::new(crate::utils::load_generic_model("scalars"));
    // A `scalar_1` loop emitting nine `scalar_0`, on its single one-particle-irreducible
    // diagram with these vertices once the emissions are symmetrized.
    let polygon = Process::new(
        ["scalar_1"],
        iter::once("scalar_1").chain(iter::repeat_n("scalar_0", 9)),
    )
    .amplitude(Loops::total(1..=1))
    .with_restrict(Restrict::new().only_vertices(["V_3_SCALAR_011"]))
    .with_topology(TopologyRules::new().with_bridges(Bridges::OnePI))
    .with_symmetrize(Symmetrize::FINAL);
    let phi_3_4 = Restrict::new().only_vertices(["V_3_SCALAR_111", "V_4_SCALAR_1111"]);
    let two_loop = [
        Process::new(["scalar_1"], ["scalar_1"])
            .amplitude(Loops::total(2..=2))
            .with_restrict(phi_3_4.clone()),
        Process::new(["scalar_1"], ["scalar_1", "scalar_1"])
            .cross_section(Loops::forward(2..=2))
            .with_cuts(Cuts::new().with_blobs(1..=1).with_spectators(0..=0))
            .with_restrict(phi_3_4),
    ];
    for request in two_loop {
        let generated = generate(request, &model);
        assert!(!generated.is_empty());
        for diagram in generated.iter() {
            assert_levels_round_trip(&Graph::from_feynkit(diagram, None, true).unwrap(), &model);
        }
    }

    let generated = generate(polygon, &model);
    let [diagram] = generated.iter().collect::<Vec<_>>()[..] else {
        panic!("the polygon has one diagram");
    };
    let mut graph = Graph::from_feynkit(diagram, None, true).unwrap();
    assert_eq!(graph.underlying.iter_nodes().count(), 11);
    assert_levels_round_trip(&graph, &model);
    // Production exports named their vertices from `v4`.
    for (node, _, vertex) in graph.underlying.iter_nodes_mut() {
        vertex.name = Autogen::explicit(format!("v{}", node.0 + 4));
    }
    assert_levels_round_trip(&graph, &model);
}
