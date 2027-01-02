//! The amplitude boundary consumes finalized diagrams, not generator state.

use feynkit_amplitude::{Amplitude, AmplitudeError, AmplitudeOptions};
use feynkit_generator::{
    Cuts, FeynmanDiagramRulesExt, Loops, Naming, NumeratorOptions, Process, Restrict, Run,
    TopologyRules,
};
use feynkit_graph::{DotDiagram, FeynmanDiagram};
use feynkit_model::Model;
use idenso::IndexTooling;
use idenso::tensor::{ContractSettings, SymbolicTensor};
use serde_json::{Value, json};
use spenso::shadowing::TensorCollectFilter;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::PartialStructure;
use std::collections::BTreeMap;
use std::sync::Arc;
use symbolica::atom::{Atom, AtomCore};
use symbolica::id::{ConditionResult, Pattern, Replacement};
use symbolica::{parse, symbol};

fn canonical_tensor(source: SymbolicTensor<PartialStructure>) -> SymbolicTensor<PartialStructure> {
    let contracted = source
        .contract(ContractSettings::default().without_rank_one_tensors())
        .unwrap()
        .simplify_algebra(&idenso::tensor::AlgebraSettings {
            gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
            epsilon: true,
            ..Default::default()
        })
        .unwrap()
        .contract(idenso::tensor::ContractSettings {
            collect_chains: false,
            collect_traces: false,
            ..Default::default()
        })
        .unwrap();
    let canonical = contracted
        .expression()
        .canonize::<AbstractIndex>(AbstractIndex::from)
        .unwrap();
    SymbolicTensor::infer(canonical).unwrap()
}

fn photons() -> Vec<Arc<feynkit_graph::FeynmanDiagram>> {
    let model =
        Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap();
    let process = Process::new(["e-", "e+"], ["a", "a"]);
    let run = Run::default().threads(1);
    let generated = process
        .amplitude(Loops::total(0..=0))
        .with_topology(
            TopologyRules::new()
                .with_self_loops(false)
                .with_max_vertices(2),
        )
        .with_restrict(Restrict::new().only_vertices(["V_98"]))
        .generate(model.into(), &run)
        .unwrap()
        .build(
            &NumeratorOptions::default().with_naming(Naming::prefix("D")),
            &run,
        )
        .unwrap();
    assert_eq!(generated.len(), 2);
    generated.iter().cloned().map(Arc::new).collect()
}

#[test]
fn generated_amplitude_aligns_ports_and_conjugates_involutively() {
    let amplitude = Amplitude::from_diagrams(photons()).unwrap();
    assert_eq!(amplitude.legs().len(), 4);
    for term in amplitude.terms() {
        assert_eq!(term.structure(), &amplitude.structure());
    }
    assert_eq!(
        amplitude
            .expression()
            .unwrap()
            .expression()
            .list_dangling::<AbstractIndex>()
            .unwrap()
            .len(),
        4
    );
    let adjoint = amplitude.conjugate().unwrap();
    assert!(adjoint.is_conjugated());
    assert!(
        !adjoint
            .expression()
            .unwrap()
            .expression()
            .to_plain_string()
            .contains("conj")
    );
    let roundtrip = adjoint.conjugate().unwrap();
    assert_eq!(
        canonical_tensor(roundtrip.expression().unwrap())
            .coefficients_equal(
                &canonical_tensor(amplitude.expression().unwrap()),
                TensorCollectFilter::<0>::Tensors,
            )
            .unwrap(),
        ConditionResult::True,
        "conjugation must be involutive by exact coefficient proof"
    );
}

#[test]
fn zero_amplitude_keeps_physical_leg_order_through_adjoint_and_state_sums() {
    let diagrams = photons();
    let original = Amplitude::from_diagram(diagrams[0].clone()).unwrap();
    let zero = diagrams[0]
        .numerator()
        .unwrap()
        .with_checked_expression(Atom::Zero)
        .unwrap();
    let diagram = diagrams[0].as_ref().clone().with_numerator(zero).unwrap();
    let amplitude = Amplitude::from_diagram(diagram).unwrap();
    assert_eq!(amplitude.legs(), original.legs());
    let expression = amplitude.expression().unwrap();
    assert!(expression.is_zero());
    assert_eq!(expression.structure(), &original.structure());
    let adjoint = amplitude.conjugate().unwrap();
    assert!(adjoint.expression().unwrap().is_zero());
    assert_eq!(
        adjoint.expression().unwrap().structure(),
        &adjoint.structure()
    );
    let squared = amplitude.squared().unwrap();
    assert!(squared.expression().is_zero());
    assert_eq!(squared.expression().rank(), 8);
    let summed = squared
        .sum_spins(&[0, 1, 2, 3], true, &BTreeMap::new(), &BTreeMap::new())
        .unwrap();
    assert!(summed.expression().is_zero());
    assert_eq!(summed.expression().rank(), 0);
}

#[test]
fn squared_ports_remain_open_until_explicit_state_sums() {
    let amplitude = Amplitude::from_diagrams(photons()).unwrap();
    let squared = amplitude.squared().unwrap();
    assert_eq!(
        squared
            .expression()
            .expression()
            .list_dangling::<AbstractIndex>()
            .unwrap()
            .len(),
        8
    );
    let fermions = squared
        .sum_spins(&[0, 1], true, &BTreeMap::new(), &BTreeMap::new())
        .unwrap();
    assert_eq!(
        fermions
            .expression()
            .expression()
            .list_dangling::<AbstractIndex>()
            .unwrap()
            .len(),
        4
    );
    let all = fermions
        .sum_spins(&[2, 3], false, &BTreeMap::new(), &BTreeMap::new())
        .unwrap();
    assert!(
        all.expression()
            .expression()
            .list_dangling::<AbstractIndex>()
            .unwrap()
            .is_empty()
    );
    assert!(matches!(
        all.sum_spins(&[0], true, &BTreeMap::new(), &BTreeMap::new()),
        Err(AmplitudeError::AlreadySummed { .. })
    ));
    assert!(squared.spin_summed().is_empty());
}

#[test]
fn coherent_square_includes_cross_diagram_interference() {
    let diagrams = photons();
    let one = Amplitude::from_diagram(diagrams[0].clone()).unwrap();
    let doubled = Amplitude::from_diagrams([diagrams[0].clone(), diagrams[0].clone()]).unwrap();
    let normalize = |a: &Amplitude| {
        a.squared()
            .unwrap()
            .sum_spins(&[0, 1, 2, 3], true, &BTreeMap::new(), &BTreeMap::new())
            .unwrap()
            .expression()
            .clone()
    };
    let single = normalize(&one);
    let expected = single
        .with_checked_expression(single.expression() * Atom::num(4))
        .unwrap();
    // Two identical diagrams give |2 A|² = 4 |A|², not the diagonal-only 2 |A|².
    assert_eq!(
        canonical_tensor(normalize(&doubled))
            .coefficients_equal(
                &canonical_tensor(expected),
                TensorCollectFilter::<0>::Tensors,
            )
            .unwrap(),
        ConditionResult::True,
        "the coherent square must include every interference term"
    );
}

#[test]
fn rejects_mixed_external_states_and_unknown_sum_labels() {
    assert!(matches!(
        Amplitude::from_diagrams([]),
        Err(AmplitudeError::Empty)
    ));
    let diagrams = photons();
    let changed = diagrams[0]
        .map_data(
            |_, v| v.clone(),
            |_, _, e| {
                let mut e = e.clone();
                if let Some(leg) = &mut e.external {
                    leg.index += 10;
                }
                e
            },
        )
        .unwrap();
    assert!(matches!(
        Amplitude::from_diagrams([diagrams[0].clone(), Arc::new(changed)]),
        Err(AmplitudeError::DifferentExternals(_))
    ));
    let squared = Amplitude::from_diagrams(diagrams)
        .unwrap()
        .squared()
        .unwrap();
    assert!(matches!(
        squared.sum_colors(&[99], false),
        Err(AmplitudeError::UnknownLeg(99))
    ));
}

#[test]
fn scalar_couplings_are_conjugated_without_assuming_they_are_real() {
    let model = Arc::new(
        Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap(),
    );
    let diagram = feynkit_graph::FeynmanDiagram::from_dot(
        model,
        r#"digraph {
        a [num="amplitude_test::z"];
        ext [style=invis];
        ext -> a [particle="H"];
        a -> ext [particle="H"];
        a -> ext [particle="H"];
    }"#,
    )
    .unwrap();
    let amplitude = Amplitude::from_diagram(diagram).unwrap();
    assert_eq!(
        amplitude
            .conjugate()
            .unwrap()
            .expression()
            .unwrap()
            .expression()
            .clone(),
        parse!("spenso::conj(amplitude_test::z)")
    );
    assert_eq!(
        amplitude.squared().unwrap().expression().expression(),
        &parse!("amplitude_test::z*spenso::conj(amplitude_test::z)")
    );
}

#[test]
fn real_parameter_preserves_complex_scalar_norms() {
    let mut definition: Value = serde_json::from_str(&Model::phi4().to_json().unwrap()).unwrap();
    definition["parameters"].as_array_mut().unwrap().extend([
        json!({
            "name": "g_real", "nature": "external", "parameter_type": "real",
            "value": [1.0, 0.0], "expression": null
        }),
        json!({
            "name": "h", "nature": "external", "parameter_type": "complex",
            "value": [1.0, 2.0], "expression": null
        }),
    ]);
    definition["couplings"][0]["expression"] = "g_real*h".into();
    let model = Model::from_json(&definition.to_string()).unwrap();
    let run = Run::default().threads(1);
    let diagrams = Process::new(["phi", "phi"], ["phi", "phi"])
        .amplitude(Loops::total(0..=0))
        .with_topology(TopologyRules::new().with_max_vertices(1))
        .generate(model.into(), &run)
        .unwrap()
        .build(&NumeratorOptions::default(), &run)
        .unwrap();
    let amplitude = Amplitude::from_diagrams(diagrams.iter().cloned().map(Arc::new)).unwrap();
    assert_eq!(amplitude.diagrams().len(), 1);
    let squared = amplitude
        .squared()
        .unwrap()
        .sum_spins(&[0, 1, 2, 3], true, &BTreeMap::new(), &BTreeMap::new())
        .unwrap()
        .sum_colors(&[0, 1, 2, 3], true)
        .unwrap();
    let g = Atom::var(symbol!("UFO::g_real"));
    let h = Atom::var(symbol!("UFO::h"));
    let conjugate_h = symbol!("spenso::conj").call(&h);
    let expected = g.pow(2) * &h * &conjugate_h;
    assert!(
        (squared.expression().expression() - expected)
            .expand()
            .is_zero(),
        "{}",
        squared.expression().expression()
    );
    let norm = squared.expression().expression().replace_multiple([
        Replacement::new(
            Pattern::Literal(conjugate_h),
            Pattern::Literal(Atom::one() - 2 * Atom::i()),
        ),
        Replacement::new(
            Pattern::Literal(h),
            Pattern::Literal(Atom::one() + 2 * Atom::i()),
        ),
        Replacement::new(Pattern::Literal(g), Pattern::Literal(Atom::one())),
    ]);
    assert_eq!(norm.expand(), Atom::num(5));
}

#[test]
fn explicit_reality_assumptions_are_literal_expressions() {
    let real = parse!("amplitude_reality_test::r_");
    let diagram = FeynmanDiagram::from_dot(
        Arc::new(Model::phi3()),
        r#"digraph {
        a [num="amplitude_reality_test::D_*amplitude_reality_test::r_*amplitude_reality_test::h"];
        ext [style=invis];
        ext -> a [particle="phi"];
        a -> ext [particle="phi"];
        a -> ext [particle="phi"];
    }"#,
    )
    .unwrap();
    let diagram = Arc::new(diagram);
    for (dimension, expected) in [
        (
            AmplitudeOptions::default().dimension,
            parse!(
                "amplitude_reality_test::r_*spenso::conj(amplitude_reality_test::D_)*spenso::conj(amplitude_reality_test::h)"
            ),
        ),
        (
            symbol!("amplitude_reality_test::D_").into(),
            parse!(
                "amplitude_reality_test::D_*amplitude_reality_test::r_*spenso::conj(amplitude_reality_test::h)"
            ),
        ),
    ] {
        let amplitude = Amplitude::new(
            [diagram.clone()],
            AmplitudeOptions {
                dimension,
                real: vec![real.clone()],
            },
        )
        .unwrap();
        assert_eq!(
            amplitude
                .conjugate()
                .unwrap()
                .expression()
                .unwrap()
                .expression(),
            &expected
        );
    }
}

#[test]
fn colored_fermion_interference_preserves_physical_leg_pairings() {
    let model =
        Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap();
    let mut species = [
        model.particle_id("b").unwrap(),
        model.particle_id("b~").unwrap(),
        model.particle_id("g").unwrap(),
    ];
    species.sort();
    let vertices = model
        .vertex_rules()
        .iter()
        .filter(|rule| {
            let mut particles = rule.particles.clone();
            particles.sort();
            particles == species
        })
        .map(|rule| rule.name.clone())
        .collect::<Vec<_>>();
    let process = Process::new(["b", "b"], ["b", "b"]);
    let run = Run::default().threads(1);
    let generated = process
        .amplitude(Loops::total(0..=0))
        .with_topology(
            TopologyRules::new()
                .with_self_loops(false)
                .with_max_vertices(2),
        )
        .with_restrict(Restrict::new().only_vertices(vertices))
        .generate(model.into(), &run)
        .unwrap()
        .build(
            &NumeratorOptions::default().with_naming(Naming::prefix("D")),
            &run,
        )
        .unwrap();
    assert_eq!(generated.len(), 2);
    let amplitude = generated
        .into_amplitude(AmplitudeOptions::default())
        .unwrap();
    assert!(amplitude.legs().iter().all(|leg| leg.slots.len() == 2));
    let squared = amplitude.squared().unwrap();
    assert_eq!(
        squared
            .expression()
            .expression()
            .list_dangling::<AbstractIndex>()
            .unwrap()
            .len(),
        16
    );
    let colors = squared.sum_colors(&[0, 1, 2, 3], true).unwrap();
    assert_eq!(
        colors
            .expression()
            .expression()
            .list_dangling::<AbstractIndex>()
            .unwrap()
            .len(),
        8
    );
    let summed = colors
        .sum_spins(&[0, 1, 2, 3], true, &BTreeMap::new(), &BTreeMap::new())
        .unwrap();
    assert!(
        summed
            .expression()
            .expression()
            .list_dangling::<AbstractIndex>()
            .unwrap()
            .is_empty()
    );
}

#[test]
fn loop_square_keeps_independent_integration_momenta() {
    let model = Arc::new(
        Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap(),
    );
    let diagram = feynkit_graph::FeynmanDiagram::from_dot(
        model,
        r#"digraph triangle {
        ext [style=invis];
        ext -> a [id=0, particle="H"];
        b -> ext [id=1, particle="H"];
        c -> ext [id=2, particle="H"];
        a -> b [id=3, particle="H", lmb_id=0];
        b -> c [id=4, particle="H"];
        c -> a [id=5, particle="H"];
    }"#,
    )
    .unwrap();
    let squared = Amplitude::from_diagram(diagram).unwrap().squared().unwrap();
    assert!(
        squared
            .expression()
            .expression()
            .contains(parse!("gammalooprs::K(0,spenso::mink(4))"))
    );
    assert!(squared.expression().expression().contains(parse!(
        "gammalooprs::K(feynkit_amplitude::bra(0),spenso::mink(4))"
    )));
}

#[test]
fn one_process_generates_diagrams_amplitudes_and_cross_sections() {
    let model = Arc::new(
        Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap(),
    );
    let process = Process::new(["e-", "e+"], ["a", "a"]);
    let request = process
        .clone()
        .amplitude(Loops::total(0..=0))
        .with_topology(
            TopologyRules::new()
                .with_self_loops(false)
                .with_max_vertices(4),
        );
    let run = Run::default().threads(1);
    let numerators = NumeratorOptions::default().with_naming(Naming::prefix("D"));
    let diagrams = request
        .generate(model.clone(), &run)
        .unwrap()
        .build(&numerators, &run)
        .unwrap();
    assert_eq!(diagrams.len(), 2);
    let amplitude = request
        .generate(model.clone(), &run)
        .unwrap()
        .build(&numerators, &run)
        .unwrap()
        .into_amplitude(AmplitudeOptions::default())
        .unwrap();
    assert_eq!(amplitude.diagrams().len(), diagrams.len());
    assert_eq!(
        amplitude.expression().unwrap(),
        Amplitude::from_diagrams(diagrams.iter().cloned().map(Arc::new))
            .unwrap()
            .expression()
            .unwrap()
    );
    let forward = process
        .cross_section(Loops::forward(1..=1))
        .with_cuts(Cuts::new().with_blobs(1..=1).with_spectators(0..=0))
        .with_topology(
            TopologyRules::new()
                .with_self_loops(false)
                .with_max_vertices(4),
        )
        .generate(model.clone(), &run)
        .unwrap()
        .build(&numerators, &run)
        .unwrap();
    assert!(!forward.is_empty());
    assert!(
        forward
            .iter()
            .all(|diagram| diagram.loop_count() == 1 && !diagram.cuts().is_empty())
    );
    assert_eq!(request.loops().range(), 0..=0);
    let token = feynkit_generator::CancellationToken::new();
    token.cancel();
    let cancelled = run.cancellation_token(token);
    assert!(matches!(
        request
            .generate(model, &cancelled)
            .unwrap()
            .build(&numerators, &cancelled)
            .unwrap()
            .into_amplitude(AmplitudeOptions::default()),
        Err(feynkit_generator::GenerationError::IncompleteAmplitude)
    ));
}

#[test]
fn external_leg_mass_overrides_reach_the_spin_sums() {
    let model = Arc::new(
        Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap(),
    );
    let top_mass = Atom::var(symbol!("UFO::MT"));
    let summed = |mass: &str| {
        let dot = format!(
            r#"digraph htt {{
                ext [style=invis];
                ext -> a [particle="H"];
                a -> ext [particle="t"{mass}];
                a -> ext [particle="t~"{mass}];
            }}"#
        );
        let diagram = DotDiagram::from_dot(Arc::clone(&model), &dot)
            .unwrap()
            .apply_feynman_rules()
            .unwrap();
        let squared = Amplitude::from_diagram(diagram).unwrap().squared().unwrap();
        let tops = (squared.amplitude().legs().iter())
            .filter(|leg| model.particle_by_id(leg.particle).unwrap().spin == 2)
            .collect::<Vec<_>>();
        assert_eq!(tops.len(), 2);
        let overridden = (tops.iter()).filter(|leg| leg.mass.is_zero()).count();
        let tops = tops.iter().map(|leg| leg.index).collect::<Vec<_>>();
        let expression = squared
            .sum_spins(&tops, false, &BTreeMap::new(), &BTreeMap::new())
            .unwrap()
            .expression()
            .expression()
            .expand();
        (overridden, expression)
    };
    let (none, massive) = summed("");
    let (both, massless) = summed(", mass=0");
    assert_eq!((none, both), (0, 2));
    assert!(massive.contains(&top_mass), "{massive}");
    assert!(!massless.contains(&top_mass), "{massless}");
    assert_eq!(
        massless,
        massive
            .replace(top_mass.to_pattern())
            .with(Atom::Zero)
            .expand()
    );
}

/// The tree `initial -> first second` from compact DOT, each leg written as its attributes.
fn decay(
    model: &Arc<Model>,
    name: &str,
    [initial, first, second]: [&str; 3],
) -> Arc<FeynmanDiagram> {
    let dot = format!(
        r#"digraph {name} {{
            ext [style=invis];
            ext -> a [{initial}];
            a -> ext [{first}];
            a -> ext [{second}];
        }}"#
    );
    Arc::new(
        DotDiagram::from_dot(Arc::clone(model), &dot)
            .unwrap()
            .apply_feynman_rules()
            .unwrap(),
    )
}

#[test]
fn implicit_and_stated_equal_external_masses_describe_the_same_legs() {
    let model = Arc::new(
        Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap(),
    );
    let higgs = r#"particle="H""#;
    let implicit_tops = decay(
        &model,
        "implicit",
        [higgs, r#"particle="t""#, r#"particle="t~""#],
    );
    for (name, top, antitop) in [
        (
            "stated",
            r#"particle="t", mass=MT"#,
            r#"particle="t~", mass="UFO::MT""#,
        ),
        ("mixed", r#"particle="t", mass=MT"#, r#"particle="t~""#),
    ] {
        let stated = decay(&model, name, [higgs, top, antitop]);
        let amplitude = Amplitude::from_diagrams([Arc::clone(&implicit_tops), stated])
            .unwrap_or_else(|error| panic!("`{name}` tops must combine: {error}"));
        assert!(
            (amplitude.legs().iter())
                .filter(|leg| model.particle_by_id(leg.particle).unwrap().spin == 2)
                .all(|leg| leg.mass == Atom::var(symbol!("UFO::MT")))
        );
    }
    // A different effective mass is a different external state.
    let massless_tops = decay(
        &model,
        "massless",
        [higgs, r#"particle="t", mass=0"#, r#"particle="t~", mass=0"#],
    );
    assert!(matches!(
        Amplitude::from_diagrams([Arc::clone(&implicit_tops), massless_tops]),
        Err(AmplitudeError::DifferentExternals(name)) if name == "massless"
    ));

    let leptons = [r#"particle="e-""#, r#"particle="e+""#];
    let implicit_photon = decay(
        &model,
        "implicit",
        [r#"particle="a""#, leptons[0], leptons[1]],
    );
    for (name, photon) in [
        ("zero", r#"particle="a", mass=0"#),
        ("model_zero", r#"particle="a", mass=ZERO"#),
    ] {
        let stated = decay(&model, name, [photon, leptons[0], leptons[1]]);
        Amplitude::from_diagrams([Arc::clone(&implicit_photon), stated])
            .unwrap_or_else(|error| panic!("`{name}` photon must combine: {error}"));
    }
}

#[test]
fn massless_and_massive_external_overrides_reach_vector_and_fermion_spin_sums() {
    let model = Arc::new(
        Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap(),
    );
    let summed = |diagram: Arc<FeynmanDiagram>, spin: i64, average: bool| {
        let squared = Amplitude::from_diagram(diagram).unwrap().squared().unwrap();
        let legs = (squared.amplitude().legs().iter())
            .filter(|leg| model.particle_by_id(leg.particle).unwrap().spin == spin)
            .map(|leg| leg.index)
            .collect::<Vec<_>>();
        squared
            .sum_spins(&legs, average, &BTreeMap::new(), &BTreeMap::new())
            .unwrap()
            .expression()
            .expression()
            .expand()
    };

    // A massless override of an incoming Z boson selects the covariant massless sum,
    // without the Proca term, averaged over two instead of three states.
    let leptons = [r#"particle="e-""#, r#"particle="e+""#];
    let z_mass = Atom::var(symbol!("UFO::MZ"));
    let massive_z = || {
        decay(
            &model,
            "massive_z",
            [r#"particle="Z""#, leptons[0], leptons[1]],
        )
    };
    let massless_z = || {
        decay(
            &model,
            "massless_z",
            [r#"particle="Z", mass=0"#, leptons[0], leptons[1]],
        )
    };
    let [massive, massless] = [massive_z(), massless_z()].map(|z| summed(z, 3, false));
    assert!(massive.contains(&z_mass), "{massive}");
    assert!(!massless.contains(&z_mass), "{massless}");
    assert_eq!(
        massless,
        massive
            .replace(parse!("UFO::MZ^-2").to_pattern())
            .with(Atom::Zero)
            .expand()
    );
    for (diagram, states, sum) in [(massive_z(), 3, massive), (massless_z(), 2, massless)] {
        let averaged = summed(diagram, 3, true);
        assert!((averaged * Atom::num(states) - sum).expand().is_zero());
    }

    // A massive override of massless neutrinos adds the mass terms of their sums.
    let neutrino_mass = Atom::var(symbol!("UFO::MT"));
    let neutrinos = |name, mass| {
        decay(
            &model,
            name,
            [
                r#"particle="Z""#,
                &format!(r#"particle="ve"{mass}"#),
                &format!(r#"particle="ve~"{mass}"#),
            ],
        )
    };
    let massless = summed(neutrinos("massless_ve", ""), 2, false);
    let massive = summed(neutrinos("massive_ve", ", mass=MT"), 2, false);
    assert!(!massless.contains(&neutrino_mass), "{massless}");
    assert!(massive.contains(&neutrino_mass), "{massive}");
    assert_eq!(
        massless,
        massive
            .replace(neutrino_mass.to_pattern())
            .with(Atom::Zero)
            .expand()
    );
}

/// A ghost leg has a color port but, like a scalar leg, no spin port, unless the ghost is a
/// vector. The amplitude can be neither conjugated nor squared.
#[test]
fn external_ghosts_have_no_spin_port() {
    let ghosts =
        Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap();
    // The same interactions with commuting scalars in place of the ghosts.
    let mut definition = serde_json::to_value(&ghosts).unwrap();
    for particle in definition["particles"].as_array_mut().unwrap() {
        if particle["spin"] == json!(-1) {
            particle["spin"] = json!(1);
            particle["ghost_number"] = json!(0);
        }
    }
    for structure in definition["lorentz_structures"].as_array_mut().unwrap() {
        for spin in structure["spins"].as_array_mut().unwrap() {
            if *spin == json!(-1) {
                *spin = json!(1);
            }
        }
    }
    definition["covariant_cut_multiplets"] = json!({});
    let scalars: Model = serde_json::from_value(definition).unwrap();

    let run = Run::default().threads(1);
    let amplitude = |model: &Model, incoming: &[&str], outgoing: [&str; 2], vertices: &[&str]| {
        Process::new(incoming.to_vec(), outgoing)
            .amplitude(Loops::total(0..=0))
            .with_restrict(Restrict::new().only_vertices(vertices.to_vec()))
            .generate(model.clone().into(), &run)
            .unwrap()
            .build(
                &NumeratorOptions::default().with_naming(Naming::prefix("D")),
                &run,
            )
            .unwrap()
            .into_amplitude(AmplitudeOptions::default())
            .unwrap()
    };
    // Relative to commuting scalars with the same leg assignment, the ordering sign changes from
    // +1 to -1.
    for (outgoing, sign) in [(["ghG", "ghG~"], 1), (["ghG~", "ghG"], -1)] {
        let quarks = |model| amplitude(model, &["d", "d~"], outgoing, &["V_74", "V_35"]);
        let ghost = quarks(&ghosts);
        assert_eq!(ghost.diagrams().len(), 1);
        for leg in &ghost.legs()[2..] {
            assert_eq!(leg.slots.len(), 1, "a color port only");
        }
        let expression = ghost.expression().unwrap();
        let scalar = quarks(&scalars).expression().unwrap();
        assert!(
            (expression.expression() - scalar.expression() * Atom::num(sign))
                .expand()
                .is_zero()
        );
        for refused in [ghost.conjugate().err(), ghost.squared().err()] {
            let refused = refused.expect("a refusal").to_string();
            let leg = format!("external leg 2 is the ghost '{}'", outgoing[0]);
            assert!(refused.starts_with(&leg), "{refused}");
        }
    }

    // A vector ghost (spin code -3) has a Lorentz port: the W bosons as ghosts, at the vertex
    // with the photon.
    let mut definition = serde_json::to_value(&ghosts).unwrap();
    let vertices = definition["vertex_rules"].as_array_mut().unwrap();
    vertices.retain(|vertex| vertex["name"] == "V_43");
    for structure in definition["lorentz_structures"].as_array_mut().unwrap() {
        if structure["name"] == "VVV1" {
            structure["spins"] = json!([3, -3, -3]);
        }
    }
    for particle in definition["particles"].as_array_mut().unwrap() {
        if let Some(number) = [("W+", 1), ("W-", -1)]
            .iter()
            .find_map(|(name, number)| (particle["name"] == *name).then_some(*number))
        {
            particle["spin"] = json!(-3);
            particle["ghost_number"] = json!(number);
        }
    }
    definition["covariant_cut_multiplets"] = json!({});
    let vectors: Model = serde_json::from_value(definition).unwrap();
    let ghost = amplitude(&vectors, &["a"], ["W+", "W-"], &["V_43"]);
    assert!(ghost.legs().iter().all(|leg| leg.slots.len() == 1));
    let refused = ghost.conjugate().unwrap_err().to_string();
    assert!(
        refused.starts_with("external leg 1 is the ghost 'W+'"),
        "{refused}"
    );

    // Without a ghost number, a leg with one of these spin codes needs a spin port.
    for spin in [-1, i64::MIN] {
        let mut definition = serde_json::to_value(Model::phi3()).unwrap();
        for particle in definition["particles"].as_array_mut().unwrap() {
            particle["spin"] = json!(spin);
        }
        for structure in definition["lorentz_structures"].as_array_mut().unwrap() {
            for leg in structure["spins"].as_array_mut().unwrap() {
                *leg = json!(spin);
            }
        }
        let model: Model = serde_json::from_value(definition).unwrap();
        let diagram = FeynmanDiagram::from_dot(
            Arc::new(model),
            r#"digraph {
                ext [style=invis];
                ext -> a [particle="phi"];
                a -> ext [particle="phi"];
                a -> ext [particle="phi"];
            }"#,
        );
        assert!(matches!(
            Amplitude::from_diagram(diagram.unwrap()),
            Err(AmplitudeError::ExternalPorts(..))
        ));
    }
}
