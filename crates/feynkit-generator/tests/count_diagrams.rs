//! `Process::count_diagrams` through the public API, with the options of
//! regularized generations: anticommuting ghosts and BRST sources with the
//! Wick sign and explicit leg orders (one-family BMHV model), and split
//! Lorentz spaces with role counts and total loop orders (version-2 example
//! model). The count must equal the number of collected diagrams.

use std::collections::BTreeMap;

use feynkit_generator::{
    GenerationError, GenerationFilter, GenerationOptions, GrassmannSignMode, LorentzSpaces, Process,
};
use feynkit_model::{Model, VertexRole};

fn bmhv_model() -> Model {
    Model::from_json(include_str!("fixtures/bmhv_native_v2.json")).unwrap()
}

fn example_model() -> Model {
    Model::from_json(include_str!(
        "../../feynkit-model/tests/fixtures/schema_v2_example.json"
    ))
    .unwrap()
}

fn orders(entries: &[(&str, usize)]) -> GenerationFilter {
    GenerationFilter::CouplingOrders(
        entries
            .iter()
            .map(|(name, value)| ((*name).to_owned(), (*value, Some(*value))))
            .collect::<BTreeMap<_, _>>(),
    )
}

fn one_particle_irreducible(loops: usize) -> GenerationOptions {
    let options = GenerationOptions::default()
        .with_loop_count(loops, loops)
        .unwrap();
    if loops > 0 {
        options.with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
    } else {
        options
    }
}

fn split() -> GenerationOptions {
    GenerationOptions::default().lorentz_spaces(LorentzSpaces::Split)
}

/// Compare the count with the collected diagrams at one and three threads.
fn check(model: &Model, cases: Vec<(&[&str], &[&str], GenerationOptions)>) -> usize {
    let mut total = 0;
    for (incoming, outgoing, options) in cases {
        let label = format!("{incoming:?} -> {outgoing:?}");
        let process = Process::new(incoming.iter().copied(), outgoing.iter().copied());
        for threads in [1, 3] {
            let options = options.clone().threads(threads);
            let collected = process.generate_diagrams(model.clone(), &options).unwrap();
            assert!(collected.report.completed, "{label}");
            let count = process.count_diagrams(model.clone(), &options).unwrap();
            assert_eq!(
                count,
                collected.diagrams.len(),
                "{label}, {threads} threads"
            );
            total += count;
        }
    }
    total
}

#[test]
fn bmhv_counts_equal_the_collected_counts() {
    let model = bmhv_model();
    let delta = |value| orders(&[("DELTA", value)]);
    let source = |delta| orders(&[("SRC", 1), ("DELTA", delta)]);
    #[rustfmt::skip]
    let cases: Vec<(&[&str], &[&str], GenerationOptions)> = vec![
        (&["ghG", "Q1"], &["Q1"], one_particle_irreducible(1).with_graph_filter(delta(1)).grassmann_leg_order([0, 2, 1])),
        (&["ghG"], &["G"], one_particle_irreducible(1).with_graph_filter(delta(1)).grassmann_leg_order([0, 1])),
        (&["rhoG", "ghG"], &[], one_particle_irreducible(1).with_graph_filter(source(0)).grassmann_leg_order([0, 1])),
        (&["ghG", "ghG", "Q1"], &["RQ1"], one_particle_irreducible(1).with_graph_filter(delta(1))),
        (&["G"], &["G"], one_particle_irreducible(1)),
        (&["Q1"], &["Q1"], one_particle_irreducible(1)),
        (&["ghG", "ghG"], &["ghG", "ghG"], one_particle_irreducible(1).max_vertices(4)),
        (&["Q1", "Q1~"], &["Q1", "Q1~"], one_particle_irreducible(1).max_vertices(4).with_graph_filter(orders(&[("QCD", 4), ("GW", 0), ("GY", 0), ("YUK", 0)])).grassmann_signs(GrassmannSignMode::Wick)),
    ];
    assert!(check(&model, cases) > 0);
}

#[test]
fn split_lorentz_counts_equal_the_collected_counts() {
    let model = example_model();
    let breaking = GenerationFilter::RoleCounts([(VertexRole::Breaking, (1, Some(1)))].into());
    #[rustfmt::skip]
    let cases: Vec<(&[&str], &[&str], GenerationOptions)> = vec![
        (&["G"], &["G"], split().with_loop_count(1, 1).unwrap().with_graph_filter(orders(&[("QCD", 2), ("CT", 0)]))),
        (&["G"], &["G"], split().with_graph_filter(orders(&[("CT", 1), ("CTPOLE", 1)]))),
        (&["ghG", "Q"], &["Q"], split().with_loop_count(0, 1).unwrap().with_graph_filter(breaking).with_graph_filter(orders(&[("QCD", 3), ("CT", 0)]))),
        (&["G"], &["G"], split().with_loop_count(0, 1).unwrap().with_graph_filter(GenerationFilter::LoopOneParticleIrreducible).with_graph_filter(GenerationFilter::TotalLoopOrderRange((1, 1))).with_graph_filter(orders(&[("QCD", 2), ("SRC", 0), ("DELTA", 0)]))),
    ];
    assert!(check(&model, cases) > 0);
}

#[test]
fn invalid_options_are_refused_by_the_count_too() {
    let model = example_model();
    let invalid = split().with_graph_filter(GenerationFilter::RoleCounts(
        [(VertexRole::Source, (2, Some(1)))].into(),
    ));
    let process = Process::new(["G"], ["G"]);
    assert!(matches!(
        process.count_diagrams(model, &invalid),
        Err(GenerationError::InvalidFilterRange { .. })
    ));
}
