//! Short (compact) DOT keeps every value: `full(import(short(d))) == full(d)`.

use feynkit_generator::{
    Cuts, FeynmanDiagramRulesExt, Loops, Naming, NumeratorOptions, Process, Request, Restrict, Run,
    TopologyRules,
};
use feynkit_graph::{DotDiagram, DotDialect, DotKeys, FeynmanDiagram, NumeratorSource};
use feynkit_model::Model;
use std::fmt::Write;
use std::fs;
use std::sync::Arc;

fn model(fixture: &str) -> Arc<Model> {
    let path = format!(
        "{}/../feynkit-model/tests/fixtures/{fixture}",
        env!("CARGO_MANIFEST_DIR")
    );
    Arc::new(Model::from_json(&fs::read_to_string(path).unwrap()).unwrap())
}

fn generate(model: &Arc<Model>, request: Request) -> Vec<FeynmanDiagram> {
    let run = Run::default().threads(1);
    let generated = request
        .generate(Arc::clone(model), &run)
        .unwrap()
        .build(
            &NumeratorOptions::default().with_naming(Naming::prefix("D")),
            &run,
        )
        .unwrap();
    assert!(!generated.diagrams().is_empty());
    generated.diagrams().to_vec()
}

/// Write `diagram` at the short level, read it back with the model's rules, and compare
/// the full (annotated) exports.
fn assert_short_round_trip(diagram: &FeynmanDiagram) -> String {
    let short = diagram
        .to_compact_dot_graph(&diagram.explicit_factors().unwrap())
        .unwrap()
        .debug_dot();
    let dot = DotDiagram::from_dot(diagram.model_arc(), &short).unwrap();
    assert_eq!(dot.dialect, DotDialect::Compact);
    let restored = dot.apply_feynman_rules().unwrap();
    assert_eq!(
        restored.to_dot().unwrap(),
        diagram.to_dot().unwrap(),
        "short DOT:\n{short}"
    );
    short
}

#[test]
fn short_dot_round_trips_generated_amplitudes_and_cross_sections() {
    let sm = model("sm.json");
    let qed = ["e-", "e+", "a"];
    let amplitudes = generate(
        &sm,
        Process::new(["e-", "e+"], ["a", "a"])
            .amplitude(Loops::total(1..=1))
            .with_topology(TopologyRules::new().with_self_loops(false))
            .with_restrict(Restrict::new().only_particles(qed)),
    );
    let cross_sections = generate(
        &sm,
        Process::new(["e+", "e-"], ["a", "a"])
            .cross_section(Loops::forward(2..=2))
            .with_topology(TopologyRules::new().with_self_loops(false))
            .with_restrict(Restrict::new().only_particles(qed))
            .with_cuts(Cuts::new().with_blobs(1..=1).with_spectators(0..=0)),
    );
    for diagram in amplitudes.iter().chain(&cross_sections) {
        let short = assert_short_round_trip(diagram);
        // Cross sections are written sewn, never as dangling legs, and their legs are
        // numbered by connection as the compact reader numbers them.
        if !diagram.cuts().is_empty() {
            assert!(
                !short.contains("style=invis") && !short.contains("external"),
                "{short}"
            );
        }
    }
}

#[test]
fn short_dot_round_trips_selection_only_and_explicit_numerators() {
    let scalars = model("scalars_2p_3p.json");
    // A one-loop forward graph with three final-state scalars has no spectator-free cut,
    // so a spectator range selects it only through a spectator cut.
    let generated = generate(
        &scalars,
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
    );
    let selection_only = generated
        .iter()
        .find(|diagram| diagram.is_selection_only())
        .unwrap();
    assert!(assert_short_round_trip(selection_only).contains("spectator_cuts"));

    // An explicit aggregate numerator is written and stays explicit.
    let mut annotated = generated[0].to_dot_graph().unwrap();
    let source = (annotated.global_data.statements)
        .get_mut(DotKeys::NUMERATOR_SOURCE)
        .unwrap();
    assert_eq!(source, "derived");
    *source = "explicit".into();
    let annotated = annotated.debug_dot();
    let explicit = FeynmanDiagram::from_dot(Arc::clone(&scalars), &annotated).unwrap();
    assert_eq!(explicit.numerator_source(), NumeratorSource::Explicit);
    // Completing an annotated input keeps its aggregate explicit.
    let completed = DotDiagram::from_dot(Arc::clone(&scalars), &annotated)
        .unwrap()
        .apply_feynman_rules()
        .unwrap();
    assert_eq!(completed.numerator_source(), NumeratorSource::Explicit);
    assert_short_round_trip(&explicit);
}

#[test]
fn short_dot_round_trips_twelve_vertices() {
    let scalars = model("scalars_2p_3p.json");
    // A one-loop twelve-gon: its node names sort unlike its vertex indices.
    let mut input = String::from("digraph polygon {\n ext [style=invis];\n");
    for vertex in 0..12 {
        let next = (vertex + 1) % 12;
        writeln!(input, " v{vertex} -> v{next} [particle=scalar_1];").unwrap();
        writeln!(input, " ext -> v{vertex} [particle=scalar_1];").unwrap();
    }
    input.push('}');
    let polygon = DotDiagram::from_dot(Arc::clone(&scalars), &input)
        .unwrap()
        .apply_feynman_rules()
        .unwrap();
    assert_eq!(polygon.vertices().count(), 12);
    assert_short_round_trip(&polygon);
}
