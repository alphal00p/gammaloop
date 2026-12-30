//! Short (compact) DOT keeps every value: `full(import(short(d))) == full(d)`.

use feynkit_generator::{
    Cuts, FeynmanDiagramRulesExt, Loops, Naming, NumeratorOptions, Orders, Process, Request,
    Restrict, Run, TopologyRules,
};
use feynkit_graph::{
    DotDiagram, DotDialect, DotKeys, DotSetWriter, FeynmanDiagram, NumeratorSource,
    SourceNotationCache,
};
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
fn short_dot_round_trips_quark_and_gluon_amplitudes() {
    // Quark propagators write their spinor ports in each of their terms and hold a
    // private Lorentz pair, and three-gluon vertices are sums of six terms.
    let sm = model("sm.json");
    for diagram in generate(
        &sm,
        Process::new(["d", "d~"], ["g", "g"])
            .amplitude(Loops::total(1..=1))
            .with_topology(TopologyRules::new().with_self_loops(false))
            .with_restrict(Restrict::new().only_particles(["d", "d~", "g"])),
    ) {
        assert_short_round_trip(&diagram);
    }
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

#[test]
fn feynman_rules_and_dot_set_writer_round_trip_sm_qcd_higgs() {
    let sm = Arc::new(Model::standard_model());
    let run = Run::default().threads(2);
    let request = Process::new(["g", "g"], ["H", "g"])
        .amplitude(Loops::total(1..=1))
        .with_orders(Orders::new().exact("QCD", 3))
        .with_topology(TopologyRules::amputated());
    let prepared = request.generate(Arc::clone(&sm), &run).unwrap();
    let options = NumeratorOptions::default().with_naming(Naming::prefix("D"));
    let expected = prepared.build(&options, &run).unwrap();
    assert!(!expected.is_empty());

    let rules = prepared.feynman_rules();
    let mut compact_bytes = Vec::new();
    let mut dot_writer = DotSetWriter::new(&mut compact_bytes);
    for diagram in expected.iter() {
        let explicit = rules.explicit_factors(diagram).unwrap();
        dot_writer.write_compact(diagram, &explicit).unwrap();
    }
    dot_writer.finish().unwrap();

    let text = String::from_utf8(compact_bytes).unwrap();
    let imported = DotDiagram::from_dot_set(Arc::clone(&sm), &text).unwrap();
    assert_eq!(imported.len(), expected.len());
    let mut cache = SourceNotationCache::default();
    for (dot, want) in imported.iter().zip(expected.iter()) {
        assert_eq!(dot.dialect, DotDialect::Compact);
        let restored = rules.apply_feynman_rules_to_dot(dot).unwrap();
        assert_eq!(
            restored.to_dot_with(&mut cache).unwrap(),
            want.to_dot_with(&mut cache).unwrap()
        );
    }
}
