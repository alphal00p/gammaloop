//! Short (compact) DOT keeps every value: `full(import(short(d))) == full(d)`.

use feynkit_generator::{
    Cuts, FeynmanDiagramRulesExt, Loops, Naming, NumeratorOptions, Orders, Process, Request,
    Restrict, Run, TopologyRules,
};
use feynkit_graph::{
    DotDiagram, DotDialect, DotKeys, DotSetWriter, FeynmanDiagram, NumeratorInterface,
    NumeratorSource, SourceNotationCache, symbols,
};
use feynkit_kinematics::symbols as kinematics;
use feynkit_model::Model;
use idenso::dirac::{AGS, BmhvSpaces, GammaScheme, GammaSimplifySettings};
use idenso::tensor::AlgebraSettings;
use idenso::{bis, cof};
use spenso::network::library::symbolic::ETS;
use spenso::structure::representation::{Minkowski, Representation};
use spenso::{dind, mink};
use std::fmt::Write;
use std::fs;
use std::sync::Arc;
use symbolica::atom::{Atom, AtomCore};
use symbolica::{function, symbol};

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

/// A quark self-energy from the hatted components of a photon with an axial coupling at one end,
/// `gamma^mu (k + m) gamma_mu gamma5` with a hatted `mu`, is stored and simplified.
///
/// By hand: `gamma^mu gamma_mu = dh`, the hatted dimension, so
/// `gamma^mu k gamma_mu = (2 - dh) hat(k) - dh bar(k)`. `gamma5` commutes with hatted matrices and
/// anticommutes with barred ones, so the trace with `p gamma5` is
/// `4 ((2 - dh) hat(p).hat(k) + dh bar(p).bar(k))`.
#[test]
fn split_indices_are_stored_and_simplified() {
    let self_energy = DotDiagram::from_dot(
        model("sm.json"),
        r#"digraph self_energy {
            ext [style=invis];
            ext -> a:0 [particle="d"];
            a -> b [particle="d"];
            a -> b [particle="a"];
            b:1 -> ext [particle="d"];
        }"#,
    )
    .unwrap()
    .apply_feynman_rules()
    .unwrap();

    // Hatted slots at both ends of the photon. Its hedges are 4 and 5, those of the legs 0 and 1.
    let hat_dimension = symbol!("split_indices_test::dim_hat");
    let spaces = BmhvSpaces::new(symbols::dimension(), hat_dimension).unwrap();
    let hedge = |id: i64| symbols::hedge_index().call((id, 1));
    let [i, j, mu, s, nu] = ["i__", "j__", "mu__", "s", "nu"].map(|name| Atom::var(symbol!(name)));
    let hatted = |numerator: &Atom, chiral: bool| {
        let mut numerator = numerator.clone();
        for end in [4, 5].map(hedge) {
            numerator = numerator
                .replace(mink!(4, &end))
                .with(spaces.hat_rep().to_symbolic([end]));
        }
        if chiral {
            numerator = numerator.replace(function!(AGS.gamma, &i, &j, &mu)).with(
                function!(AGS.gamma, &i, bis!(4, &s), &mu) * function!(AGS.gamma5, bis!(4, &s), &j),
            );
        }
        Arc::new(NumeratorInterface::admit(numerator, None).unwrap())
    };
    let vertices = (self_energy.vertices().enumerate())
        .map(|(position, (id, vertex))| (id, hatted(vertex.numerator.expression(), position == 0)))
        .collect::<Vec<_>>();
    let edges = (self_energy.edges())
        .filter(|(_, _, edge)| edge.external.is_none())
        .map(|(id, _, edge)| (id, hatted(edge.numerator.expression(), false)))
        .collect::<Vec<_>>();
    let [p, k] = [2, 0].map(|edge| move |slot: Atom| kinematics::momentum().call((edge, slot)));
    let projector = p(mink!(4, &nu))
        * function!(AGS.gamma, bis!(4, hedge(0)), bis!(4, &s), mink!(4, &nu))
        * function!(AGS.gamma5, bis!(4, &s), bis!(4, hedge(1)))
        * function!(ETS.metric, cof!(3, hedge(1)), dind!(cof!(3, hedge(0))));
    let split = self_energy
        .with_numerator_fragments(vertices, edges)
        .unwrap()
        .with_projector(NumeratorInterface::admit(projector, None).unwrap());

    // Stored and read back in every format.
    split.validate().unwrap();
    let json = split.to_json().unwrap();
    let restored = FeynmanDiagram::from_json(split.model_arc(), &json).unwrap();
    assert_eq!(restored.to_json().unwrap(), json);
    assert_short_round_trip(&split);

    let settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(spaces))),
        ..AlgebraSettings::hep()
    };
    let value = (restored.numerator().unwrap().try_mul(restored.projector()))
        .and_then(|value| value.with_lorentz_dimension(spaces.full_dim()))
        .unwrap()
        .simplify_algebra(&settings)
        .unwrap();
    let product = |space: Representation<Minkowski>| {
        function!(
            ETS.metric,
            k(space.to_symbolic([])),
            p(space.to_symbolic([]))
        )
    };
    let dh = Atom::var(spaces.hat());
    let by_hand = (product(spaces.hat_rep()) * (Atom::num(2) - &dh) + product(spaces.bar_rep()) * dh)
        * 4
        * 3 // The trace of the color matrix.
        * Atom::var(symbol!("UFO::GC_1")).pow(2);
    assert!((value.expression() - by_hand).expand().is_zero());
}
