//! Regressions retained when the generator moved to FeynKit.
use crate::initialisation::test_initialise;
use crate::model::ModelGammaLoopExt;
use crate::processes::ProcessDefinition;
use crate::settings::GlobalSettings;
use crate::settings::global::Parallelisation;
use crate::utils::load_generic_model;
use feynkit_generator::{
    Cuts, GenerationType, Loops, Naming, Process as GenerationProcess, Restrict, TopologyRules,
};
use symbolica::atom::{Atom, AtomCore};

#[test]
fn complex_ckm_generation_preserves_named_and_inline_couplings() -> color_eyre::Result<()> {
    use crate::model::{InputParamCard, ParameterType};
    use crate::utils::F;

    for inline in [false, true] {
        let mut model = load_generic_model("sm");
        // UFO-real inputs remain real. Their derived CKM value can nevertheless
        // be complex; ordinary Feynman i factors are not intrinsic parameters.
        // The JSON defaults to diagonal CKM, so set every independent input.
        model.apply_param_card(&InputParamCard::<F<f64>>::from_str(
            "lamWS = [0.2253, 0.0]\nAWS = [0.808, 0.0]\nrhoWS = [0.132, 0.0]\netaWS = [0.341, 0.0]"
                .into(),
            "toml",
        )?)?;
        let ckm = model.get_parameter("CKM1x3");
        assert_eq!(ckm.parameter_type, ParameterType::Complex);
        assert!(ckm.value.unwrap().re > 0.0);
        assert!(ckm.value.unwrap().im < 0.0);
        if inline {
            let symbol = Atom::from(crate::model::UFOSymbol::from(ckm.name.as_str()));
            let expression = ckm.expression.as_ref().unwrap().clone();
            let mut definition = serde_json::to_value(&model)?;
            for name in ["GC_43", "GC_102"] {
                let expression = model
                    .get_coupling(name)
                    .expression
                    .replace(symbol.to_pattern())
                    .with(expression.to_pattern());
                let coupling = definition["couplings"]
                    .as_array_mut()
                    .unwrap()
                    .iter_mut()
                    .find(|coupling| coupling["name"] == name)
                    .unwrap();
                coupling["expression"] = serde_json::to_value(expression.to_canonical_string())?;
            }
            model = serde_json::from_value(definition)?;
            // Coupling aliases and inline expressions retain their full physical
            // values. No CP decision is inferred from a scalar coefficient.
            model.recompute_dependents()?;
        }
        // The unrelated leptonic coupling retains its ordinary imaginary factor.
        assert_ne!(model.get_coupling("GC_40").value.unwrap().im, 0.0);
        let mut process = ProcessDefinition::new(
            GenerationProcess::new([24_i64], [2_i64, -5])
                .cross_section(Loops::forward(1..=1))
                .with_topology(TopologyRules::new().with_self_loops(false))
                .with_restrict(Restrict::new().only_vertices(["V_95", "V_125"])),
        );
        process.numerators.naming = Naming::prefix("D");
        let settings = GlobalSettings {
            n_cores: Parallelisation {
                feyngen: 1,
                ..Default::default()
            },
            ..Default::default()
        };
        for symmetrize in [false, true] {
            // Acceptance certifies the opt-in contract, not CP validity of
            // this complex coupling point or a physical optimized rate.
            process.request = process.request.clone().with_cuts(
                Cuts::new()
                    .with_blobs(1..=1)
                    .with_spectators(0..=0)
                    .with_symmetrize_left_right(symmetrize),
            );
            assert_eq!(process.generate(&model, &settings)?.len(), 1);
        }
        let left = model.get_coupling("GC_43").value.unwrap();
        let right = model.get_coupling("GC_102").value.unwrap();
        assert_ne!(left.re, 0.0);
        assert_eq!(left.re, -right.re);
        assert_eq!(left.im, right.im);
    }
    Ok(())
}

#[test]
fn complex_ckm_updates_preserve_direct_integrand_warm_up() -> color_eyre::Result<()> {
    use crate::integrands::process::ProcessIntegrand;
    use crate::model::InputParamCard;
    use crate::processes::Process;
    use crate::settings::RuntimeSettings;
    use crate::utils::F;

    test_initialise()?;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build()?;
    for (inline, symmetrize) in [(false, false), (false, true), (true, false), (true, true)] {
        let mut model = load_generic_model("sm");
        model.apply_param_card(&InputParamCard::<F<f64>>::from_str(
            "lamWS = [0.2253, 0.0]\nAWS = [0.808, 0.0]\nrhoWS = [0.132, 0.0]\netaWS = [0.0, 0.0]"
                .into(),
            "toml",
        )?)?;
        assert!(model.get_parameter("CKM1x3").value.unwrap().re > 0.0);
        assert_eq!(model.get_parameter("CKM1x3").value.unwrap().im, 0.0);
        if inline {
            let ckm = model.get_parameter("CKM1x3");
            let symbol = Atom::from(crate::model::UFOSymbol::from(ckm.name.as_str()));
            let expression = ckm.expression.as_ref().unwrap().clone();
            let mut definition = serde_json::to_value(&model)?;
            for name in ["GC_43", "GC_102"] {
                let expression = model
                    .get_coupling(name)
                    .expression
                    .replace(symbol.to_pattern())
                    .with(expression.to_pattern());
                let coupling = definition["couplings"]
                    .as_array_mut()
                    .unwrap()
                    .iter_mut()
                    .find(|coupling| coupling["name"] == name)
                    .unwrap();
                coupling["expression"] = serde_json::to_value(expression.to_canonical_string())?;
            }
            model = serde_json::from_value(definition)?;
            model.recompute_dependents()?;
        }

        let mut definition = ProcessDefinition::new(
            GenerationProcess::new([24_i64], [2_i64, -5])
                .cross_section(Loops::forward(1..=1))
                .with_topology(TopologyRules::new().with_self_loops(false))
                .with_restrict(Restrict::new().only_vertices(["V_95", "V_125"]))
                .with_cuts(
                    Cuts::new()
                        .with_blobs(1..=1)
                        .with_spectators(0..=0)
                        .with_symmetrize_left_right(symmetrize),
                ),
        );
        definition.numerators.naming = Naming::prefix("D");
        let mut settings = GlobalSettings::default();
        settings.n_cores.feyngen = 1;
        settings.generation.evaluator.compile = false;
        settings.generation.uv.subtract_uv = false;
        settings.generation.uv.generate_integrated = false;
        settings.generation.threshold_subtraction.enable_thresholds = false;
        let mass = model.get_parameter("MW").value.unwrap().re;
        // Longitudinal helicity needs a spatial direction. A fixed on-shell
        // boost exercises CKM warm-up with finite polarizations; the old rest
        // input divided by zero in the inherited helicity convention.
        let energy = mass * 1.25;
        let longitudinal = mass * 0.75;
        let runtime: RuntimeSettings = toml::from_str(&format!(
            r#"
            [kinematics]
            e_cm = {mass}
            [kinematics.externals]
            type = "constant"
            [kinematics.externals.data]
            momenta = [[{energy}, 0.0, 0.0, {longitudinal}]]
            helicities = [0]
        "#
        ))?;
        let graphs = definition.generate(&model, &settings)?;
        assert_eq!(graphs.len(), 1);
        let mut process = Process::from_graph_list(
            "runtime_complex_ckm".into(),
            "default".into(),
            graphs,
            GenerationType::CrossSection,
            Some(definition),
            None,
            &model,
        )?;
        process.preprocess(&model, &settings, &(&runtime).into(), &pool)?;
        process.generate_integrands(&model, &settings, (&runtime).into(), &pool)?;
        let integrand = process.get_integrand_mut("default")?;
        let ProcessIntegrand::CrossSection(cross_section) = &*integrand else {
            unreachable!();
        };
        assert_eq!(cross_section.data.symmetrize_left_right_states, symmetrize);
        integrand.warm_up(&model)?;
        model.apply_param_card(&InputParamCard::<F<f64>>::from_str(
            "etaWS = [0.341, 0.0]".into(),
            "toml",
        )?)?;
        assert!(model.get_parameter("CKM1x3").value.unwrap().im < 0.0);
        assert_ne!(model.get_coupling("GC_43").value.unwrap().re, 0.0);
        // Updating the coupling point must not turn the user's CP assumption
        // into an automatic rejection. No CP-violating rate is certified here.
        integrand.warm_up(&model)?;
    }
    Ok(())
}

/// Main's `sm_dis`: the SM restricted to massless light quarks, whose electron-photon vertex
/// alone carries the extra `LT` coupling order.
fn sm_dis() -> color_eyre::Result<crate::model::Model> {
    use crate::model::{InputParamCard, Model};
    use crate::utils::F;

    let mut model = load_generic_model("sm");
    let mut restriction = InputParamCard::<F<f64>>::from_str(
        include_str!("../../../../assets/models/json/sm/restrict_light_quarks_massless.json")
            .to_owned(),
        "json",
    )?;
    model.simplify(&mut restriction)?;
    let mut definition = serde_json::to_value(&model)?;
    definition["name"] = serde_json::json!("sm_dis");
    definition["orders"]
        .as_array_mut()
        .unwrap()
        .push(serde_json::json!({"name": "LT", "expansion_order": 99, "hierarchy": 3}));
    let couplings = definition["couplings"].as_array_mut().unwrap();
    let mut lepton_tag = couplings
        .iter()
        .find(|coupling| coupling["name"] == "GC_3")
        .unwrap()
        .clone();
    lepton_tag["name"] = serde_json::json!("DIS");
    lepton_tag["orders"]
        .as_array_mut()
        .unwrap()
        .push(serde_json::json!(["LT", 1]));
    couplings.push(lepton_tag);
    definition["vertex_rules"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|vertex| vertex["name"] == "V_98")
        .unwrap()["couplings"] = serde_json::json!([["DIS"]]);
    let mut model: Model = serde_json::from_value(definition)?;
    model.recompute_dependents()?;
    Ok(model)
}

/// The published stack's `nlo_dis_cross_section_counts_match_main`:
/// main's `nlo_fs_dis`, e- p > e- X at NLO in QCD for every one- and two-parton initial state,
/// with `X` a single parton, through the staged request. Also checks that no two diagrams share
/// one payload, the defect the stack fixed by combining them.
///
/// Main's request admits one spectator per cut side (`--n-cut-spectators 0 1`). The graphs that
/// only such a cut selects are generated as selection-only diagrams, as on main; GammaLoop's
/// default range `0 0` excludes them and leaves the physical diagrams unchanged.
#[test]
fn nlo_dis_cross_section_counts_match_main() -> color_eyre::Result<()> {
    use feynkit_generator::{CutAmplitude, NumeratorOptions, Orders, Range, Run, Symmetrize, Veto};
    use std::collections::{BTreeMap, BTreeSet};
    use std::ops::RangeInclusive;
    use std::sync::Arc;

    let model = sm_dis()?;
    let vetoed = [
        23_i64, 24, 9000001, 9000002, 9000003, 9000004, 9000005, -9000005, 12, 14, 16, 2, 4, 6, 3,
        5, 25, 250, 251, 13, 15,
    ];
    let partons = [-1_i64, 1, 21];
    let mut initial_states = partons.map(|parton| vec![parton]).to_vec();
    for (position, first) in partons.iter().enumerate() {
        for second in &partons[position..] {
            initial_states.push(vec![*first, *second]);
        }
    }
    let run = Run::default().threads(1);
    let numerators = NumeratorOptions::default()
        .with_naming(Naming::prefix("DIS"))
        .with_zero_color_filter(true);
    let mut counts = BTreeMap::new();
    let mut refused = BTreeMap::new();
    let mut duplicates = Vec::new();
    let mut fallbacks = BTreeMap::new();
    let mut spectator_only = BTreeMap::new();
    let mut selection_only = BTreeMap::new();
    let mut physical_ids = BTreeMap::new();
    for initial in initial_states {
        let loops = 3 - initial.len();
        let request = |symmetrize: Symmetrize, spectators: RangeInclusive<usize>| {
            Ok::<_, color_eyre::Report>(
                GenerationProcess::new(initial.iter().copied().chain([11]), [11_i64, -1])
                    .with_final_state_alternatives(partons.map(|parton| [11, parton]))?
                    .cross_section(Loops::forward(loops..=loops))
                    // Main also set symmetrize_final_states, which does not apply to cross
                    // sections; the staged request rejects it.
                    .with_symmetrize(symmetrize)
                    .with_restrict(Restrict::new().exclude_particles(vetoed))
                    .with_topology(
                        TopologyRules::new()
                            .with_self_loops(false)
                            .with_tadpoles(Veto::all())
                            .with_snails(Veto {
                                massive: false,
                                massless: true,
                            }),
                    )
                    .with_orders(Orders::new().exact("QCD", 2).perturbative("QCD", 1))
                    .with_cuts(
                        Cuts::new()
                            .with_blobs(1..=1)
                            .with_spectators(spectators)
                            .with_sewn_tadpoles(true)
                            // Main's cut checks read only the amplitude coupling orders.
                            .with_cut_amplitude(CutAmplitude {
                                orders: Orders::new().exact("QED", 2).exact("LT", 1),
                                loops: Range::Unrestricted,
                            }),
                    ),
            )
        };
        let name = initial
            .iter()
            .chain(&[11])
            .map(|pdg| Ok(model.particle_by_pdg(*pdg)?.name.clone()))
            .collect::<color_eyre::Result<Vec<_>>>()?
            .join(",");
        // Main's request first. A refused process is still checked for duplicate payloads
        // without the refused option: unsymmetrized, and/or without spectator cuts.
        let mut built = None;
        for (index, (label, symmetrize, spectators)) in [
            ("main", Symmetrize::INITIAL, 0..=1),
            ("unsymmetrized", Symmetrize::default(), 0..=1),
            ("spectator-free", Symmetrize::INITIAL, 0..=0),
            (
                "unsymmetrized, spectator-free",
                Symmetrize::default(),
                0..=0,
            ),
        ]
        .into_iter()
        .enumerate()
        {
            match request(symmetrize, spectators)?.generate(Arc::new(model.clone()), &run) {
                Ok(generated) => {
                    built = Some((index, label, generated.build(&numerators, &run)?));
                    break;
                }
                Err(error) if index == 0 => {
                    refused.insert(name.clone(), error.to_string());
                }
                Err(_) => {}
            }
        }
        let Some((index, label, built)) = built else {
            continue;
        };
        let mut seen = BTreeMap::new();
        for diagram in built.diagrams() {
            let payload = (
                diagram
                    .numerator()
                    .unwrap()
                    .expression()
                    .to_canonical_string(),
                diagram.projector().expression().to_canonical_string(),
                format!("{:?}", diagram.canonical_key()?),
            );
            if let Some(previous) = seen.insert(payload, diagram.name().unwrap().to_owned()) {
                duplicates.push(format!(
                    "{name} ({label}): {previous} = {}",
                    diagram.name().unwrap()
                ));
            }
        }
        if index == 0 {
            spectator_only.insert(
                name.clone(),
                built.report().spectator_only_count.to_string(),
            );
            selection_only.insert(
                name.clone(),
                built
                    .diagrams()
                    .iter()
                    .filter(|diagram| diagram.is_selection_only())
                    .count(),
            );
            physical_ids.insert(
                name.clone(),
                built
                    .diagrams()
                    .iter()
                    .filter(|diagram| !diagram.is_selection_only())
                    .map(|diagram| diagram.id())
                    .collect::<Result<BTreeSet<_>, _>>()?,
            );
            counts.insert(name, built.len());
        } else {
            fallbacks.insert(format!("{name} ({label})"), built.len());
        }
    }
    eprintln!(
        "DIS fallback counts: {fallbacks:?}\nDIS spectator-only (generated as selection-only): {spectator_only:?}\nDIS selection-only diagrams: {selection_only:?}"
    );
    eprintln!("DIS counts: {counts:?}\nrefused: {refused:?}\nduplicate payloads: {duplicates:?}");
    let main = BTreeMap::<String, usize>::from(
        [
            ("d,e-", 6),
            ("d~,e-", 6),
            ("g,e-", 4),
            ("d,d,e-", 12),
            ("d~,d,e-", 12),
            ("d~,d~,e-", 12),
            ("d,g,e-", 11),
            ("d~,g,e-", 11),
            ("g,g,e-", 0),
        ]
        .map(|(name, count)| (name.to_owned(), count)),
    );
    // Every generated count is main's, with one documented gap recorded rather than failed: a
    // refused beam exchange of identical incoming species beyond 2 -> X.
    let mut mismatches = Vec::new();
    for (name, count) in &main {
        match (counts.get(name), refused.get(name)) {
            (Some(generated), None) if generated == count => {}
            (None, Some(error)) if error.contains("which no Lorentz transformation permutes") => {}
            other => mismatches.push(format!("{name}: main {count}, port {other:?}")),
        }
    }
    assert!(mismatches.is_empty(), "{mismatches:#?}");
    assert!(duplicates.is_empty(), "{duplicates:?}");

    // Main with GammaLoop's default cut-shape ranges (`--n-cut-blobs 1 1 --n-cut-spectators
    // 0 0`), measured on main 227e3534: the seven d g e- graphs that only a spectator cut
    // selects are excluded, and d e- has none. The physical diagrams are those of main's
    // request.
    for (name, initial, expected_default, expected_selection_only) in
        [("d,e-", vec![1_i64], 6, 0), ("d,g,e-", vec![1, 21], 4, 7)]
    {
        assert_eq!(
            selection_only.get(name),
            Some(&expected_selection_only),
            "{name}: selection-only diagrams under main's spectator range"
        );
        let loops = 3 - initial.len();
        let defaults = GenerationProcess::new(initial.iter().copied().chain([11]), [11_i64, -1])
            .with_final_state_alternatives(partons.map(|parton| [11, parton]))?
            .cross_section(Loops::forward(loops..=loops))
            .with_symmetrize(Symmetrize::INITIAL)
            .with_restrict(Restrict::new().exclude_particles(vetoed))
            .with_topology(
                TopologyRules::new()
                    .with_self_loops(false)
                    .with_tadpoles(Veto::all())
                    .with_snails(Veto {
                        massive: false,
                        massless: true,
                    }),
            )
            .with_orders(Orders::new().exact("QCD", 2).perturbative("QCD", 1))
            .with_cuts(
                Cuts::new()
                    .with_blobs(1..=1)
                    .with_spectators(0..=0)
                    .with_sewn_tadpoles(true)
                    .with_cut_amplitude(CutAmplitude {
                        orders: Orders::new().exact("QED", 2).exact("LT", 1),
                        loops: Range::Unrestricted,
                    }),
            )
            .generate(Arc::new(model.clone()), &run)?
            .build(&numerators, &run)?;
        assert_eq!(
            defaults.len(),
            expected_default,
            "{name} with default ranges"
        );
        assert_eq!(defaults.report().spectator_only_count.to_string(), "0");
        assert!(
            defaults
                .diagrams()
                .iter()
                .all(|diagram| !diagram.is_selection_only())
        );
        assert_eq!(
            defaults
                .diagrams()
                .iter()
                .map(|diagram| diagram.id())
                .collect::<Result<BTreeSet<_>, _>>()?,
            physical_ids[name],
            "{name}: the default range keeps exactly main's physical diagrams"
        );
    }
    Ok(())
}

/// An automatically projected cross section with a coloured
/// initial state must reach GammaLoop with its paired initial colours contracted.
#[test]
fn generated_cross_section_numerators_close_initial_colours() -> color_eyre::Result<()> {
    test_initialise()?;
    let model = load_generic_model("sm");
    let settings = GlobalSettings {
        n_cores: Parallelisation {
            feyngen: 1,
            ..Default::default()
        },
        ..Default::default()
    };
    // A quark, an antiquark and a gluon beam.
    for (incoming, outgoing) in [(1_i64, [1_i64, 21]), (-1, [-1, 21]), (21, [1, -1])] {
        let mut process = ProcessDefinition::new(
            GenerationProcess::new([incoming], outgoing)
                .cross_section(Loops::forward(1..=1))
                .with_topology(TopologyRules::new().with_max_vertices(2))
                .with_restrict(Restrict::new().only_vertices(["V_74"])),
        );
        process.numerators.naming = Naming::prefix("D");
        let graphs = process.generate(&model, &settings)?;
        assert!(!graphs.is_empty(), "beam {incoming}");
        for graph in &graphs {
            eprintln!(
                "beam {incoming} {}: projector {}",
                graph.name,
                graph.global_prefactor.projector.expression()
            );
            graph.validate_full_numerator_tensor_network()?;
        }
    }
    Ok(())
}
