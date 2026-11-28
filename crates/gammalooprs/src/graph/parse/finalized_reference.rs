//! Regression snapshot for the finalized FeynKit/GammaLoop graph boundary.
//! It covers scalar and vector loops, fermions and antifermions, amplitude
//! dangling edges and sewn cross-section initial states. The reference includes
//! current main's Standard Model corrections and the native initial-state and
//! ghost-loop conventions. Every coordinate and symbolic fragment is compared
//! exactly, without reimporting or rewriting the stored reference.
//! The staged frame migration is certified against the preserved approved input
//! in docs/architecture/evidence/generation-integration/runtime-admission.json.

use crate::debug_tags;
use crate::graph::Graph;
use crate::uv::UltravioletGraph;
use feynkit_generator::{
    Cuts, GenerationType, Loops, Naming, NumeratorOptions, Process, Request, Run, TopologyRules,
};
use linnet::half_edge::involution::Hedge;
use linnet::half_edge::subgraph::{SuBitGraph, SubSetLike};
use serde_json::ser;
use serde_json::{Value, json};
use symbolica::atom::AtomCore;

fn selection(selected: &SuBitGraph) -> Vec<usize> {
    selected.included_iter().map(|hedge| hedge.0).collect()
}

fn snapshot(graph: &Graph, model: &crate::model::Model) -> Value {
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
        let model = std::sync::Arc::new(crate::utils::load_generic_model(model));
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
        let run = Run::default().threads(1);
        let generated = request
            .generate(model.clone(), &run)
            .unwrap()
            .build(
                &NumeratorOptions::default().with_naming(Naming::prefix("D")),
                &run,
            )
            .unwrap();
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
