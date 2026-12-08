use super::utils::*;
use super::*;
use std::fs;

use gammaloop_api::commands::Commands;
use gammalooprs::integrands::process::ProcessIntegrand;
use gammalooprs::integrands::process::evaluators::EvaluatorMethod;
use gammalooprs::settings::global::RepresentationMode;
use gammalooprs::settings::runtime::{
    RotationSetting, StabilityLevelSetting, StabilityRecordingSettings,
};
use gammalooprs::uv::profile::UVLimitSelection;

// Targets include the loop-dependent CFF normalization phase i^L.
fn assert_inspect(
    cli: &mut gammaloop_integration_tests::CLIState,
    process_id: usize,
    graph_id: usize,
    point: &[f64],
    target: Complex<f64>,
    context: &str,
) -> Result<()> {
    for use_arb_prec in [false, true] {
        let value = momentum_space_value(cli, process_id, graph_id, point, use_arb_prec)?;
        if use_arb_prec {
            assert_complex_approx_eq(value, target, format!("{context}, arb=true"));
        } else {
            // Some four-loop orientation bodies lose digits in Double, while Quad
            // agrees with Arb. Check Double's declared accuracy without relaxing
            // the existing Arb reference checks.
            let accuracy = StabilityLevelSetting::default_double();
            let tolerance = accuracy
                .required_precision_for_re
                .min(accuracy.required_precision_for_im);
            let scale = target.re.hypot(target.im);
            assert!(
                complex_distance(value, target) <= tolerance * scale,
                "{context}, arb=false: actual={value}, expected={target}, tolerance={tolerance}"
            );
        }
    }
    Ok(())
}

#[test]
fn inverse_propagators_effectively_cancel_denominators() -> Result<()> {
    let mut failures = Vec::new();
    for (medium_mode, sampling_mode) in
        itertools::iproduct!(["vacuum", "thermodynamic_equilibrium"], ["none", "all"],)
    {
        let test_root = get_tests_workspace_path().join(format!(
            "inverse_propagators_cancel_denominators_{medium_mode}_{sampling_mode}"
        ));
        let mut cli = get_test_cli(
            None,
            &test_root,
            Some(format!("inverse_propagators_{medium_mode}_{sampling_mode}")),
            true,
        )?;
        run_commands(
            &mut cli,
            &[
                "import model ./assets/models/json/scalars/scalars.json",
                "set model mass_scalar_1=0.5",
                &format!(
                    "set global kv global.generation.medium.mode={medium_mode} global.generation.uniform_numerator_sampling_scale={sampling_mode} global.generation.medium.vacuum_subtraction=false global.generation.evaluator.iterative_orientation_optimization=false global.generation.evaluator.compile=false global.generation.evaluator.store_atom=true global.generation.threshold_subtraction.enable_thresholds=false global.generation.uv.subtract_uv=false"
                ),
            ],
        )?;

        for (case, process_name, fixture, point, external_momenta, external_helicities) in [
            (
                "bubble_1",
                "bubble_inverse_propagator_1",
                "bubble_inverse_prop_1_cancellation",
                vec![1.1, 0.7, -0.4],
                r#"[
                    [3.0, 0.0, 0.0, 3.0],
                    "dependent"
                ]"#,
                "[0, 0]",
            ),
            (
                "box",
                "box_inverse_propagator",
                "box_inverse_prop_cancellation",
                vec![1.1, 0.7, -0.4],
                r#"[
                    [3.0, 0.0, 0.0, 3.0],
                    [3.0, 0.0, 0.0, -3.0],
                    [3.0, 0.0, 3.0, 0.0],
                    "dependent"
                ]"#,
                "[0, 0, 0, 0]",
            ),
            (
                "hexagon_cubed",
                "hexagon_cubed_inverse_propagator",
                "hexagon_cubed_inverse_prop_cancellation",
                vec![1.1, 0.7, -0.4],
                r#"[
                    [3.0, 0.0, 0.0, 3.0],
                    [1.5, 0.0, -1.5, 0.0],
                    "dependent"
                ]"#,
                "[0, 0, 0]",
            ),
            (
                "pentagon_two_distinct",
                "pentagon_two_distinct_inverse_propagators",
                "pentagon_two_distinct_inverse_prop_cancellation",
                vec![1.1, 0.7, -0.4],
                r#"[
                    [3.0, 0.0, 0.0, 3.0],
                    [3.0, 0.0, 0.0, -3.0],
                    [1.5, 0.0, 1.5, 0.0],
                    [1.5, 0.0, 1.5, 0.0],
                    "dependent"
                ]"#,
                "[0, 0, 0, 0, 0]",
            ),
            (
                "double_box_two_distinct",
                "double_box_two_distinct_inverse_propagators",
                "double_box_inverse_prop_cancellation",
                vec![1.1, 0.7, -0.4, -0.6, 0.8, 0.5],
                r#"[
                    [3.0, 0.0, 0.0, 3.0],
                    [3.0, 0.0, 0.0, -3.0],
                    [1.5, 0.0, 1.5, 0.0],
                    "dependent"
                ]"#,
                "[0, 0, 0, 0]",
            ),
        ] {
            // Exercise active sampling on the small bubble. Higher degrees and
            // BeyondQuadratic are covered by the shared 3D tests.
            if sampling_mode != "none" && case != "bubble_1" {
                continue;
            }
            let runtime = format!(
                r#"set default-runtime string '
                [general]
                integral_unit = "none"
                disable_flux_factor = true
                inverse_temperature = 1.0

                [kinematics.externals]
                type = "constant"

                [kinematics.externals.data]
                momenta = {external_momenta}
                helicities = {external_helicities}

                [sampling]
                graphs = "summed"
                orientations = "summed"
                lmb_multichanneling = false
                lmb_channels = "summed"

                [subtraction]
                disable_threshold_subtraction = true
            '"#
            );
            run_commands(
                &mut cli,
                &[
                    &format!(
                        "import graphs ./tests/resources/graphs/{fixture}.dot -p {process_name} -i cancellation"
                    ),
                    &runtime,
                    &format!("generate existing -p {process_name} -i cancellation"),
                ],
            )?;

            let process = ProcessRef::Unqualified(process_name.to_string());
            let integrand_name = "cancellation".to_string();
            let (process_id, integrand_name) = cli
                .state
                .find_integrand_ref(Some(&process), Some(&integrand_name))?;
            let ProcessIntegrand::Amplitude(integrand) = cli
                .state
                .process_list
                .get_integrand(process_id, &integrand_name)?
                .require_generated()?
            else {
                panic!("the {case} fixture must generate an amplitude integrand")
            };
            assert_eq!(integrand.data.graph_group_structure.len(), 1);
            let group = integrand
                .data
                .graph_group_structure
                .iter()
                .next()
                .expect("the cancellation graph group must exist");
            assert_eq!(
                group.into_iter().count(),
                2,
                "the {case} diagrams must be evaluated in the same graph group in {medium_mode} mode"
            );

            // None ignores M, so repeating its scale does not add coverage.
            let sampling_scales: &[f64] = if sampling_mode == "none" {
                &[0.75]
            } else {
                &[0.75, 2.25]
            };
            for (&sampling_scale, use_arb_prec) in
                itertools::iproduct!(sampling_scales, [false, true])
            {
                cli.run_command(&format!(
                    "set process -p {process_name} -i cancellation kv general.numerator_sampling_scale={sampling_scale}"
                ))?;
                let precision = if use_arb_prec { "arb" } else { "f64" };
                let tolerance = if use_arb_prec { 1.0e-295 } else { 1.0e-12 };
                let (_, target) = Inspect {
                    process: Some(process.clone()),
                    integrand_name: Some(integrand_name.clone()),
                    point: point.clone(),
                    momentum_space: true,
                    graph_id: Some(0),
                    use_arb_prec,
                    ..Default::default()
                }
                .run(&mut cli)?;
                let (_, result) = Inspect {
                    process: Some(process.clone()),
                    integrand_name: Some(integrand_name.clone()),
                    point: point.clone(),
                    momentum_space: true,
                    graph_id: Some(1),
                    use_arb_prec,
                    ..Default::default()
                }
                .run(&mut cli)?;
                let (_, combined_result) = Inspect {
                    process: Some(process.clone()),
                    integrand_name: Some(integrand_name.clone()),
                    point: point.clone(),
                    momentum_space: true,
                    use_arb_prec,
                    ..Default::default()
                }
                .run(&mut cli)?;
                let scale = target.re.hypot(target.im).max(result.re.hypot(result.im));
                if scale <= 1.0e-16 {
                    failures.push(format!(
                        "the {case} {medium_mode} {sampling_mode} M={sampling_scale} {precision} cancellation oracle is trivial"
                    ));
                    continue;
                }
                if combined_result.re.hypot(combined_result.im) > tolerance * scale {
                    failures.push(format!(
                    "the {case} {medium_mode} {sampling_mode} M={sampling_scale} {precision} grouped diagrams did not cancel: combined_result={combined_result:e}, scale={scale:e}, tolerance={tolerance:e}, target={target:e}, result={result:e}"
                ));
                }
            }
        }

        clean_test(test_root);
    }
    assert!(
        failures.is_empty(),
        "inverse-propagator cancellation failures:\n{}",
        failures.join("\n")
    );
    Ok(())
}

#[test]
fn raised_cut_numerator_cancels_one_propagator_in_both_orientation_modes() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let routes = [
        ("localized_local_3d", false, false, RepresentationMode::Cff),
        ("explicit_local_3d", true, false, RepresentationMode::Cff),
        ("projected_local_4d", true, true, RepresentationMode::Cff),
        ("ltd_local_4d", false, true, RepresentationMode::Ltd),
    ];
    let points = [[0.11, 0.23, 0.37], [0.71, 0.43, 0.19]];
    let mut route_results = Vec::new();

    for (mode, explicit_orientation_sum_only, project_local_4d, representation) in routes {
        let test_root =
            get_tests_workspace_path().join(format!("raised_cut_numerator_cancellation_{mode}"));
        let mut cli = get_test_cli(None, &test_root, Some(mode.to_string()), true)?;
        cli.cli_settings
            .global
            .generation
            .three_dimensional_representations = vec![representation];
        cli.cli_settings
            .global
            .generation
            .uv
            .local_uv_cts_from_expanded_4d_integrands = project_local_4d;
        if project_local_4d {
            cli.cli_settings
                .global
                .generation
                .evaluator
                .summed_function_map = true;
        }
        run_commands(
            &mut cli,
            &[
                "import model ./assets/models/json/scalars/scalars_2p_3p.json",
                "import graphs ./tests/resources/graphs/raised_cut_numerator_cancellation.dot -p raised_cut_cancellation -i compare",
                &format!(
                    "set global kv global.generation.explicit_orientation_sum_only={explicit_orientation_sum_only} global.generation.tropical_subgraph_table.disable_tropical_generation=true global.generation.evaluator.iterative_orientation_optimization=false global.generation.evaluator.compile=false global.generation.evaluator.store_atom=true global.generation.uv.softct=false global.generation.uv.generate_integrated=false global.generation.uv.local_uv_cts_from_expanded_4d_integrands={project_local_4d} global.generation.threshold_subtraction.enable_thresholds=false"
                ),
                r#"set default-runtime string '
                    [general]
                    integral_unit = "none"
                    disable_flux_factor = true

                    [kinematics.externals]
                    type = "constant"

                    [kinematics.externals.data]
                    momenta = [[4.0, 0.0, 0.0, 0.0]]
                    helicities = [1]

                    [sampling]
                    graphs = "summed"
                    orientations = "summed"
                    lmb_multichanneling = true
                    lmb_channel_weight = "ose"
                    lmb_channels = "summed"

                    [subtraction]
                    disable_threshold_subtraction = true
                '"#,
                "generate existing -p raised_cut_cancellation -i compare",
                "select -p raised_cut_cancellation -i compare --with-only-graph-names powered_cancel --output_process raised_cut_powered --output_integrand compare",
                "select -p raised_cut_cancellation -i compare --with-only-graph-names lower_bubble --output_process raised_cut_lower --output_integrand compare",
                "generate existing -p raised_cut_powered -i compare",
                "generate existing -p raised_cut_lower -i compare",
            ],
        )?;

        let methods: &[&str] = if project_local_4d {
            &["SingleParametric", "SummedFunctionMap"]
        } else {
            &["SingleParametric"]
        };
        for method in methods {
            for process in [
                "raised_cut_powered",
                "raised_cut_lower",
                "raised_cut_cancellation",
            ] {
                cli.run_command(&format!(
                    "set process -p {process} -i compare kv general.evaluator_method={method}"
                ))?;
            }
            let mut results = Vec::new();
            for point in points {
                let powered =
                    inspect_xspace_process(&mut cli, "raised_cut_powered", "compare", &point)?;
                let lower =
                    inspect_xspace_process(&mut cli, "raised_cut_lower", "compare", &point)?;
                let combined =
                    inspect_xspace_process(&mut cli, "raised_cut_cancellation", "compare", &point)?;
                let scale = powered.re.hypot(powered.im).max(lower.re.hypot(lower.im));
                let direct_difference = powered + lower;

                assert!(
                    scale > 0.0,
                    "the raised-cut cancellation oracle is trivial at {point:?} in {mode} mode"
                );
                assert!(
                    direct_difference.re.hypot(direct_difference.im) <= 1.0e-12 * scale,
                    "the q^2-m^2 numerator did not cancel one raised propagator at {point:?} in {mode} mode: powered={powered:e}, lower={lower:e}"
                );
                assert!(
                    combined.re.hypot(combined.im) <= 1.0e-12 * scale,
                    "the summed LU graph did not preserve the raised-propagator cancellation at {point:?} in {mode} mode: combined={combined:e}, scale={scale:e}"
                );
                results.push([powered, lower, combined]);
            }

            route_results.push((format!("{mode}/{method}"), results));
        }
        clean_test(test_root);
    }

    let explicit_reference = &route_results[1].1;
    for (index, (mode, results)) in route_results.iter().enumerate() {
        if index == 1 {
            continue;
        }
        for (point, (actual, expected)) in points
            .iter()
            .zip(results.iter().zip(explicit_reference.iter()))
        {
            for (term_index, term) in ["powered", "lower", "combined"].iter().enumerate() {
                let actual_term = actual[term_index];
                let expected_term = expected[term_index];
                // The combined value is an algebraic cancellation. Scale its
                // roundoff by the powered/lower terms being cancelled rather
                // than comparing two near-zero residuals relatively.
                let scale = if term_index == 2 {
                    actual[..2]
                        .iter()
                        .chain(&expected[..2])
                        .map(|value| value.re.hypot(value.im))
                        .fold(f64::MIN_POSITIVE, f64::max)
                } else {
                    actual_term
                        .re
                        .hypot(actual_term.im)
                        .max(expected_term.re.hypot(expected_term.im))
                        .max(f64::MIN_POSITIVE)
                };
                assert!(
                    complex_distance(actual_term, expected_term) <= 1.0e-10 * scale,
                    "raised-cut {term} term differs between {mode} and explicit local-3D at {point:?}: actual={actual_term:e}, expected={expected_term:e}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn raised_scalar_self_energy_uv_matches_across_local_uv_routes() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let routes = [
        ("localized_local_3d", false, false, RepresentationMode::Cff),
        ("explicit_local_3d", true, false, RepresentationMode::Cff),
        ("projected_local_4d", true, true, RepresentationMode::Cff),
        ("ltd_local_4d", false, true, RepresentationMode::Ltd),
    ];
    let points = [
        [0.11, 0.23, 0.37, 0.41, 0.29, 0.53],
        [0.71, 0.43, 0.19, 0.31, 0.47, 0.59],
    ];
    let mut route_results = Vec::new();
    let mut route_events = Vec::new();

    for (mode, explicit_orientation_sum_only, project_local_4d, representation) in routes {
        let test_root =
            get_tests_workspace_path().join(format!("raised_scalar_self_energy_uv_{mode}"));
        let mut cli = get_test_cli(None, &test_root, Some(mode.to_string()), true)?;
        cli.cli_settings
            .global
            .generation
            .three_dimensional_representations = vec![representation];
        cli.cli_settings
            .global
            .generation
            .uv
            .local_uv_cts_from_expanded_4d_integrands = project_local_4d;
        run_commands(
            &mut cli,
            &[
                "import model ./assets/models/json/scalars/scalars_2p_3p.json",
                "import graphs ./tests/resources/graphs/uv_tests/scalar_raised_self_energy.dot -p raised_scalar_self_energy -i compare",
                &format!(
                    "set global kv global.generation.explicit_orientation_sum_only={explicit_orientation_sum_only} global.generation.tropical_subgraph_table.disable_tropical_generation=true global.generation.evaluator.iterative_orientation_optimization=false global.generation.evaluator.compile=false global.generation.evaluator.store_atom=true global.generation.uv.softct=false global.generation.uv.generate_integrated=false global.generation.uv.local_uv_cts_from_expanded_4d_integrands={project_local_4d} global.generation.threshold_subtraction.enable_thresholds=false"
                ),
                r#"set default-runtime string '
                    [general]
                    integral_unit = "none"
                    disable_flux_factor = true
                    m_uv = 20.0
                    mu_r = 3.0
                    generate_events = true
                    store_additional_weights_in_event = true

                    [kinematics.externals]
                    type = "constant"

                    [kinematics.externals.data]
                    momenta = [[4.0, 0.0, 0.0, 0.0]]
                    helicities = [1]

                    [sampling]
                    graphs = "summed"
                    orientations = "summed"
                    lmb_multichanneling = true
                    lmb_channel_weight = "ose"
                    lmb_channels = "summed"

                    [subtraction]
                    disable_threshold_subtraction = true
                '"#,
                "generate existing -p raised_scalar_self_energy -i compare",
            ],
        )?;

        let events = points
            .iter()
            .map(|point| {
                evaluate_xspace_process_with_events(
                    &mut cli,
                    "raised_scalar_self_energy",
                    "compare",
                    point,
                    &[],
                )
            })
            .collect::<Result<Vec<_>>>()?;
        let results = events
            .iter()
            .map(|result| complex_ff64(&result.sample.evaluation.integrand_result))
            .collect_vec();
        route_events.push(events);
        assert!(
            results
                .iter()
                .all(|value| value.re.is_finite() && value.im.is_finite()),
            "the raised scalar self-energy route {mode} produced a non-finite result: {results:?}",
        );
        let profile = Profile::UltraViolet(UltraVioletProfile {
            process: Some(ProcessRef::Unqualified(
                "raised_scalar_self_energy".to_string(),
            )),
            integrand_name: Some("compare".to_string()),
            graph: Some("scalar_raised_self_energy".to_string()),
            n_points: 6,
            seed: Some(9300),
            uv_ray_directions: vec![1.0, 0.3, -0.2],
            uv_ray_norms: vec![3.0],
            ..Default::default()
        })
        .run(&mut cli.state, &cli.cli_settings)?
        .unwrap_uv();
        route_results.push((mode, results, profile));
        clean_test(test_root);
    }

    let explicit_reference = &route_results[1].1;
    for (mode, results, _) in [&route_results[0], &route_results[2], &route_results[3]] {
        for (point, (actual, expected)) in points.iter().zip(results.iter().zip(explicit_reference))
        {
            let scale = actual
                .re
                .hypot(actual.im)
                .max(expected.re.hypot(expected.im))
                .max(f64::MIN_POSITIVE);
            assert!(
                complex_distance(*actual, *expected) <= 1.0e-10 * scale,
                "raised scalar self-energy differs between {mode} and explicit local-3D at {point:?}: actual={actual:e}, expected={expected:e}, relative delta={:e}",
                complex_distance(*actual, *expected) / scale,
            );
        }
    }
    for route_index in [2, 3] {
        for (sample_index, (actual, expected)) in route_events[route_index]
            .iter()
            .zip(&route_events[1])
            .enumerate()
        {
            assert_evaluation_outputs_match(
                &actual.sample.evaluation,
                &expected.sample.evaluation,
                &format!(
                    "raised scalar self-energy {} sample {sample_index} cut parity",
                    route_results[route_index].0
                ),
                if route_index == 3 {
                    EventWeightComparison::PhysicalResidues
                } else {
                    EventWeightComparison::IndividualOrders
                },
            );
        }
    }
    let mut profile_failures = Vec::new();
    for (mode, _, analysis) in &route_results {
        let profile = analysis.pass_fail(-0.9);
        if profile.failed != 0 {
            profile_failures.push(format!("{mode}:\n{profile}"));
        }
    }
    assert!(
        profile_failures.is_empty(),
        "raised scalar self-energy UV-profile failures:\n{}",
        profile_failures.join("\n\n"),
    );
    Ok(())
}

#[test]
fn bare_raised_scalar_self_energy_has_the_reported_uv_degree() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let test_root = get_tests_workspace_path().join("bare_raised_scalar_self_energy_uv_degree");
    let mut cli = get_test_cli(None, &test_root, Some("bare_uv_degree".to_string()), true)?;
    run_commands(
        &mut cli,
        &[
            "import model ./assets/models/json/scalars/scalars_2p_3p.json",
            "import graphs ./tests/resources/graphs/uv_tests/scalar_raised_self_energy_profile_variants.dot -p bare_raised_scalar_self_energy -i compare",
            "set global kv global.generation.explicit_orientation_sum_only=true global.generation.tropical_subgraph_table.disable_tropical_generation=true global.generation.evaluator.iterative_orientation_optimization=false global.generation.evaluator.compile=false global.generation.evaluator.store_atom=true global.generation.uv.subtract_uv=false global.generation.threshold_subtraction.enable_thresholds=false",
            r#"set default-runtime string '
                [general]
                integral_unit = "none"
                disable_flux_factor = true

                [kinematics.externals]
                type = "constant"

                [kinematics.externals.data]
                momenta = [[4.0, 0.0, 0.0, 0.0]]
                helicities = [1]

                [sampling]
                graphs = "summed"
                orientations = "summed"
                lmb_multichanneling = true
                lmb_channel_weight = "ose"
                lmb_channels = "summed"

                [subtraction]
                disable_threshold_subtraction = true
            '"#,
            "generate existing -p bare_raised_scalar_self_energy -i compare",
        ],
    )?;
    let mut failures = Vec::new();
    let mut expected_uv_failures = Vec::new();
    for (graph_name, expected_dod) in [
        ("raised_se_unit", 0),
        ("raised_se_q3_temporal", 0),
        ("raised_se_q4_temporal", 0),
        ("raised_se_q5_temporal", 0),
        ("raised_se_q1_temporal", 1),
        ("raised_se_q1_dot_q3", 1),
        ("raised_se_q1_dot_q3_q4e", 1),
        ("raised_se_q1_dot_q3_q3e", 1),
        ("raised_se_q1_dot_q3_q3e_q4e", 1),
        ("raised_se_q1_dot_q3_q3e_q4e_q5e", 1),
    ] {
        let analysis = Profile::UltraViolet(UltraVioletProfile {
            process: Some(ProcessRef::Unqualified(
                "bare_raised_scalar_self_energy".to_string(),
            )),
            integrand_name: Some("compare".to_string()),
            graph: Some(graph_name.to_string()),
            n_points: 6,
            seed: Some(9300),
            uv_ray_directions: vec![1.0, 0.3, -0.2],
            uv_ray_norms: vec![3.0],
            ..Default::default()
        })
        .run(&mut cli.state, &cli.cli_settings)?
        .unwrap_uv();
        let subsets = analysis
            .graphs
            .iter()
            .flat_map(|graph| &graph.lmbs)
            .flat_map(|lmb| &lmb.subsets)
            .collect_vec();
        expected_uv_failures.extend(analysis.pass_fail(-0.9).failures);
        assert_eq!(subsets.len(), 1);
        assert_eq!(subsets[0].initial_dod, expected_dod);
        // The leading odd-energy term cancels in the complete temporal pole sum.
        // Its superficial graph bound stays one; the observed degree is zero.
        let expected_observed_dod = if graph_name == "raised_se_q1_temporal" {
            0
        } else {
            expected_dod
        };
        if subsets[0].estimated_dod() != Some(i64::from(expected_observed_dod)) {
            failures.push(format!(
                "{graph_name}: graph DOD {expected_dod}, expected observed {expected_observed_dod}, observed {:?}",
                subsets[0].estimated_dod()
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "bare raised-self-energy UV-degree mismatches:\n{}",
        failures.join("\n"),
    );
    assert_eq!(expected_uv_failures.len(), 10);

    // Reuse the generated bare graphs: a direct API call retains the failing
    // analysis, while fail-fast samples only the first complete failing limit.
    let stopped = Profile::UltraViolet(UltraVioletProfile {
        process: Some(ProcessRef::Unqualified(
            "bare_raised_scalar_self_energy".into(),
        )),
        integrand_name: Some("compare".into()),
        fail_fast: true,
        n_points: 6,
        seed: Some(9300),
        uv_ray_directions: vec![1.0, 0.3, -0.2],
        uv_ray_norms: vec![3.0],
        ..Default::default()
    })
    .run(&mut cli.state, &cli.cli_settings)?
    .unwrap_uv();
    assert!(stopped.stopped_early);
    let stopped_report = stopped.pass_fail(-0.9);
    assert_eq!((stopped_report.total, stopped_report.failed), (1, 1));
    let expected_uv_failures = expected_uv_failures
        .iter()
        .map(serde_json::to_value)
        .collect::<serde_json::Result<Vec<_>>>()?;
    assert!(
        expected_uv_failures.contains(&serde_json::to_value(&stopped_report.failures[0])?),
        "fail-fast must retain one complete failing limit from the exhaustive report"
    );

    // Command execution must fail in both modes, after writing the complete
    // or partial JSON report. The emitted run-card fragment must parse back.
    let output = test_root.with_extension("uv-profile-reports");
    clean_test(&output);
    for fail_fast in [false, true] {
        let report_path = output.join(if fail_fast { "fast" } else { "full" });
        let command = Commands::Profile(Profile::UltraViolet(UltraVioletProfile {
            process: Some(ProcessRef::Unqualified(
                "bare_raised_scalar_self_energy".into(),
            )),
            integrand_name: Some("compare".into()),
            fail_fast,
            n_points: 6,
            uv_ray_directions: vec![1.0, 0.3, -0.2],
            output_file: Some(report_path.clone()),
            ..Default::default()
        }));
        let error = command
            .run(
                &mut cli.state,
                &mut cli.run_history,
                &mut cli.cli_settings,
                &mut cli.default_runtime_settings,
            )
            .unwrap_err()
            .to_string();
        assert!(error.contains("UV limit tests:") && error.contains("FAIL"));
        // A constant bare limit can fail the fit-quality check before the DOD
        // threshold. Both are valid failures of an unsubtracted integrand.
        assert!(
            error.contains("unstable_fit") || error.contains("dod_exceeds_threshold"),
            "missing the bare integrand's UV failure reason: {error}"
        );
        let fragment = error.split_once("run-card fragment:\n").unwrap().1;
        let history: gammaloop_api::state::RunHistory = toml::from_str(fragment)?;
        let Commands::Profile(Profile::UltraViolet(reproduction)) = &history.commands[0].command
        else {
            panic!("expected the failing UV profile reproduction command");
        };
        assert_eq!(reproduction.fail_fast, fail_fast);
        assert_eq!(reproduction.seed, Some(42));
        assert!(matches!(reproduction.process, Some(ProcessRef::Id(_))));
        assert_eq!(reproduction.integrand_name.as_deref(), Some("compare"));
        assert_eq!(reproduction.uv_ray_directions, [1.0, 0.3, -0.2]);
        assert_eq!(reproduction.uv_ray_norms.len(), 1);
        assert!(reproduction.uv_ray_norms[0] > 0.0);
        let written: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(report_path.join("uv_profile.json"))?)?;
        assert_eq!(
            written["stopped_early"].as_bool().unwrap_or(false),
            fail_fast
        );
        assert_eq!(
            written["graphs"].as_array().unwrap().len(),
            if fail_fast { 1 } else { 10 }
        );
    }
    clean_test(output);
    clean_test(test_root);
    Ok(())
}

#[test]
fn uv_profile_all_limits_profiles_finite_amplitude_cycles() -> Result<()> {
    let test_name = "uv_profile_all_limits_profiles_finite_amplitude_cycles";
    let mut cli = setup_scalar_topologies_cli(test_name)?;

    let analysis = Profile::UltraViolet(UltraVioletProfile {
        process: Some(ProcessRef::Unqualified("triangle".to_string())),
        integrand_name: Some("scalar_tri".to_string()),
        selected_limits: UVLimitSelection::All,
        n_points: 5,
        uv_ray_directions: vec![1.0, 0.3, -0.2],
        uv_ray_norms: vec![3.0],
        ..Default::default()
    })
    .run(&mut cli.state, &cli.cli_settings)?
    .unwrap_uv();

    let subsets = analysis
        .graphs
        .iter()
        .flat_map(|graph| &graph.lmbs)
        .flat_map(|lmb| &lmb.subsets)
        .collect_vec();
    assert!(
        subsets.iter().any(|subset| subset.initial_dod < 0),
        "the opt-in all-limits mode must retain the finite scalar-triangle UV cycle"
    );
    let report = analysis.pass_fail(-0.9);
    assert_eq!(report.total, subsets.len());
    assert_eq!(report.failed, 0, "{report}");
    assert!(!analysis.stopped_early);
    cli.run_command("profile ultra-violet -p triangle -i scalar_tri --selected-limits all --n-points 5 --uv-ray-directions=1.0,0.3,-0.2 --uv-ray-norms 3.0 --fail-fast")?;

    clean_test(&cli.cli_settings.state.folder);
    Ok(())
}

#[test]
fn uv_profile_selects_lu_graph_and_cut() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let test_root = get_tests_workspace_path().join("uv_profile_selects_lu_graph_and_cut");
    let mut cli = get_test_cli(None, &test_root, Some("uv_profile_cut".to_string()), true)?;
    run_commands(
        &mut cli,
        &[
            "import model ./assets/models/json/scalars/scalars_2p_3p.json",
            "import graphs ./tests/resources/graphs/mass_approach_scalar_self_energy.dot -p scalar_self_energy -i compare",
            "set global kv global.generation.tropical_subgraph_table.disable_tropical_generation=true global.generation.evaluator.iterative_orientation_optimization=false global.generation.evaluator.compile=false global.generation.evaluator.store_atom=true global.generation.threshold_subtraction.enable_thresholds=false",
            r#"set default-runtime string '
                [general]
                integral_unit = "none"
                disable_flux_factor = true

                [kinematics.externals]
                type = "constant"

                [kinematics.externals.data]
                momenta = [[4.0, 0.0, 0.0, 0.0]]
                helicities = [1]

                [sampling]
                graphs = "summed"
                orientations = "summed"
                lmb_multichanneling = true
                lmb_channel_weight = "ose"
                lmb_channels = "summed"

                [subtraction]
                disable_threshold_subtraction = true
            '"#,
            "generate existing -p scalar_self_energy -i compare",
        ],
    )?;

    // The fixture's cuts [1, 5] and [4, 5] cross the same massive line
    // before and after its self-energy insertion. Select their public edge
    // IDs directly, independently of residue-group storage and ordering.
    let incoming_cut_edges = vec![1, 5];
    let outgoing_cut_edges = vec![4, 5];

    let outgoing_analysis = Profile::UltraViolet(UltraVioletProfile {
        process: Some(ProcessRef::Unqualified("scalar_self_energy".to_string())),
        integrand_name: Some("compare".to_string()),
        graph: Some("dotted_bubble".to_string()),
        cutkosky_cut: outgoing_cut_edges.clone(),
        n_points: 6,
        uv_ray_directions: vec![1.0, 0.3, -0.2],
        uv_ray_norms: vec![3.0],
        ..Default::default()
    })
    .run(&mut cli.state, &cli.cli_settings)?
    .unwrap_uv();

    assert_eq!(outgoing_analysis.graphs.len(), 1);
    let graph = &outgoing_analysis.graphs[0];
    assert_eq!(graph.graph_name, "dotted_bubble");
    assert_eq!(
        graph
            .cutkosky_cut
            .as_ref()
            .expect("selected cut identity must be preserved")
            .iter()
            .copied()
            .map(usize::from)
            .collect_vec(),
        outgoing_cut_edges
    );

    let incoming_projection = Profile::UltraViolet(UltraVioletProfile {
        process: Some(ProcessRef::Unqualified("scalar_self_energy".to_string())),
        integrand_name: Some("compare".to_string()),
        graph: Some("dotted_bubble".to_string()),
        cutkosky_cut: incoming_cut_edges.clone(),
        n_points: 6,
        uv_ray_directions: vec![1.0, 0.3, -0.2],
        uv_ray_norms: vec![3.0],
        ..Default::default()
    })
    .run(&mut cli.state, &cli.cli_settings)?
    .unwrap_uv();
    assert_eq!(
        incoming_projection.graphs[0]
            .cutkosky_cut
            .as_ref()
            .expect("incoming cut identity must be preserved")
            .iter()
            .copied()
            .map(usize::from)
            .collect_vec(),
        incoming_cut_edges
    );

    let all_physical_cuts = Profile::UltraViolet(UltraVioletProfile {
        process: Some(ProcessRef::Unqualified("scalar_self_energy".to_string())),
        integrand_name: Some("compare".to_string()),
        graph: Some("dotted_bubble".to_string()),
        n_points: 6,
        uv_ray_directions: vec![1.0, 0.3, -0.2],
        uv_ray_norms: vec![3.0],
        ..Default::default()
    })
    .run(&mut cli.state, &cli.cli_settings)?
    .unwrap_uv();
    let all_physical_cuts_report = all_physical_cuts.pass_fail(-0.9);
    assert!(
        all_physical_cuts_report.total > 0,
        "the default all-cut LU profile must test at least one UV limit"
    );
    assert_eq!(
        all_physical_cuts_report.failed, 0,
        "the default LU profile must sum only the cut groups compatible with each UV limit:\n{all_physical_cuts_report}"
    );

    let exhaustive_projection = Profile::UltraViolet(UltraVioletProfile {
        process: Some(ProcessRef::Unqualified("scalar_self_energy".to_string())),
        integrand_name: Some("compare".to_string()),
        graph: Some("dotted_bubble".to_string()),
        cutkosky_cut: outgoing_cut_edges.clone(),
        selected_limits: UVLimitSelection::All,
        n_points: 6,
        uv_ray_directions: vec![1.0, 0.3, -0.2],
        uv_ray_norms: vec![3.0],
        ..Default::default()
    })
    .run(&mut cli.state, &cli.cli_settings)?
    .unwrap_uv();

    let fitted_limits = outgoing_analysis
        .graphs
        .iter()
        .flat_map(|graph| &graph.lmbs)
        .flat_map(|lmb| &lmb.subsets)
        .filter(|subset| subset.estimated_dod().is_some())
        .count();
    let report = outgoing_analysis.pass_fail(-0.9);
    assert!(
        report.total > 0,
        "the selected UV profile must be nonvacuous"
    );
    assert!(
        fitted_limits > 0,
        "the selected UV profile must fit at least one nonvanishing limit"
    );
    assert_eq!(report.failed, 0, "{report}");

    let exhaustive_limit_count = exhaustive_projection.graphs[0]
        .lmbs
        .iter()
        .map(|lmb| lmb.subsets.len())
        .sum::<usize>();
    assert!(
        exhaustive_limit_count > fitted_limits,
        "the opt-in all-limits mode must evaluate strictly more limits than the divergent-only default: all={exhaustive_limit_count}, default={fitted_limits}",
    );

    let mut outgoing_rows = std::collections::BTreeMap::new();
    for lmb in &outgoing_analysis.graphs[0].lmbs {
        for subset in &lmb.subsets {
            let key = (
                lmb.lmb_label.clone(),
                subset.fixed.iter().copied().map(usize::from).collect_vec(),
                subset.free.iter().copied().map(usize::from).collect_vec(),
            );
            let mut numerical_analysis = serde_json::to_value(&subset.analysis)?;
            if let Some(result) = numerical_analysis
                .pointer_mut("/inspect_level/result")
                .and_then(serde_json::Value::as_object_mut)
            {
                result.remove("points_detail");
            }
            outgoing_rows.insert(key, numerical_analysis);
        }
    }
    let mut incoming_rows = std::collections::BTreeMap::new();
    for lmb in &incoming_projection.graphs[0].lmbs {
        for subset in &lmb.subsets {
            let key = (
                lmb.lmb_label.clone(),
                subset.fixed.iter().copied().map(usize::from).collect_vec(),
                subset.free.iter().copied().map(usize::from).collect_vec(),
            );
            let mut numerical_analysis = serde_json::to_value(&subset.analysis)?;
            if let Some(result) = numerical_analysis
                .pointer_mut("/inspect_level/result")
                .and_then(serde_json::Value::as_object_mut)
            {
                result.remove("points_detail");
            }
            incoming_rows.insert(key, numerical_analysis);
        }
    }
    let mut all_cut_rows = std::collections::BTreeSet::new();
    for lmb in &all_physical_cuts.graphs[0].lmbs {
        for subset in &lmb.subsets {
            all_cut_rows.insert((
                lmb.lmb_label.clone(),
                subset.fixed.iter().copied().map(usize::from).collect_vec(),
                subset.free.iter().copied().map(usize::from).collect_vec(),
            ));
        }
    }

    assert!(
        outgoing_rows.keys().all(|key| all_cut_rows.contains(key)),
        "all-cut profiling must contain every limit compatible with the selected physical cut"
    );
    let shared_rows = outgoing_rows
        .iter()
        .filter_map(|(key, value)| incoming_rows.get(key).map(|other| (value, other)))
        .collect_vec();
    assert!(
        !shared_rows.is_empty(),
        "the physical cuts before and after the self-energy insertion must share a profiled UV limit"
    );
    assert!(
        shared_rows
            .iter()
            .all(|(actual, expected)| actual == expected),
        "the physical cuts before and after the self-energy insertion must give the same complete numerical analysis on every common UV limit"
    );

    clean_test(test_root);
    Ok(())
}

#[test]
fn inspect_x_space_reports_invalid_coordinate_count_cleanly() -> Result<()> {
    let mut cli = get_test_cli(
        Some("z_decay_test.toml".into()),
        get_tests_workspace_path().join("z_decay_invalid_inspect_point"),
        None,
        true,
    )?;

    let error = Inspect {
        process: Some(ProcessRef::Id(0)),
        integrand_name: Some("default".to_string()),
        point: vec![0.1, 0.2],
        momentum_space: false,
        discrete_dim: vec![0, 0],
        ..Default::default()
    }
    .run(&mut cli)
    .expect_err("inspect should reject an invalid x-space point length");

    let rendered = format!("{error:#}");
    assert!(
        rendered.contains("Expected 3 x-space coordinates for this integrand selection, got 2."),
        "{rendered}"
    );

    clean_test(&cli.cli_settings.state.folder);
    Ok(())
}

#[test]
fn inspect_momentum_space_reports_incomplete_triplet_cleanly() -> Result<()> {
    let mut cli = setup_scalar_topologies_cli("scalar_box_invalid_momentum_inspect")?;

    let error = Inspect {
        process: Some(ProcessRef::Unqualified("box".to_string())),
        integrand_name: Some("scalar_box".to_string()),
        point: vec![0.1, 0.2, 0.3, 0.4],
        momentum_space: true,
        graph_id: Some(0),
        ..Default::default()
    }
    .run(&mut cli)
    .expect_err("inspect should reject an incomplete loop-momentum triplet");

    let rendered = format!("{error:#}");
    assert!(
        rendered.contains(
            "Momentum-space evaluation expects flattened (px, py, pz) triplets, so the coordinate count must be a multiple of 3; got 4."
        ),
        "{rendered}"
    );

    clean_test(&cli.cli_settings.state.folder);
    Ok(())
}

#[test]
fn inspect_json_preserves_retained_events_and_additional_weights() -> Result<()> {
    let mut cli = setup_gg_hhh_threshold_amplitude_cli("inspect_json_additional_weights", None)?;
    let output_path = cli.cli_settings.state.folder.join("inspection.json");
    let mut reference_value = None;
    for store_weights in [false, true] {
        cli.run_command(&format!(
            "set process -p gg_hhh -i 1L kv general.generate_events=true general.store_additional_weights_in_event={store_weights} stability.rotation_axis=[]"
        ))?;
        let expected = evaluate_xspace_process_with_events(
            &mut cli,
            "gg_hhh",
            "1L",
            &[0.23, 0.41, 0.67],
            &[0, 0, 0],
        )?;
        cli.run_command(&format!(
            "inspect -p gg_hhh -i 1L -x 0.23 0.41 0.67 -d 0 0 0 --json-output {}",
            output_path.display()
        ))?;
        let json: serde_json::Value = serde_json::from_slice(&fs::read(&output_path)?)?;
        let evaluation = &json["evaluation"];
        let actual = gammalooprs::integrands::evaluation::EvaluationResultOutput {
            integrand_result: serde_json::from_value(evaluation["integrand_result"].clone())?,
            absolute_integrand_result: serde_json::from_value(
                evaluation["absolute_integrand_result"].clone(),
            )?,
            parameterization_jacobian: serde_json::from_value(
                evaluation["parameterization_jacobian"].clone(),
            )?,
            integrator_weight: serde_json::from_value(evaluation["integrator_weight"].clone())?,
            event_groups: serde_json::from_value(evaluation["event_groups"].clone())?,
            evaluation_metadata: None,
        };
        assert_evaluation_outputs_match(
            &actual,
            &expected.sample.evaluation,
            "inspect JSON",
            EventWeightComparison::IndividualOrders,
        );
        assert!(!actual.event_groups.is_empty());
        let has_counterterm = actual.event_groups.iter().flat_map(|group| group.iter()).any(|event| {
            event.additional_weights.weights.keys().any(|key| {
                matches!(
                    key,
                    gammalooprs::observables::AdditionalWeightKey::AmplitudeThresholdCounterterm { .. }
                )
            })
        });
        assert_eq!(has_counterterm, store_weights);
        let value = complex_ff64(&actual.integrand_result);
        if let Some(reference) = reference_value {
            assert_complex_approx_eq(value, reference, "retaining additional weights");
        }
        reference_value = Some(value);
    }
    clean_test(&cli.cli_settings.state.folder);
    Ok(())
}

#[test]
fn bench_cli_profiles_fixed_scalar_triangle_point_and_restores_settings() -> Result<()> {
    let mut cli = setup_scalar_topologies_cli("bench_cli_fixed_scalar_triangle")?;
    let point = default_xspace_point_for(&cli, "triangle", "scalar_tri")?;
    let point_arg = point.iter().map(|entry| format!("{entry:.17e}")).join(" ");
    let normal_json_path = cli.cli_settings.state.folder.join("inspect_normal.json");
    let bench_json_path = cli.cli_settings.state.folder.join("bench.json");

    cli.run_command(&format!(
        "inspect -p triangle -i scalar_tri -x {point_arg} --json-output {}",
        normal_json_path.display()
    ))?;
    let normal_json: serde_json::Value = serde_json::from_slice(&fs::read(&normal_json_path)?)?;
    assert!(normal_json.get("evaluation").is_some(), "{normal_json:#}");

    let process_ref = ProcessRef::Unqualified("triangle".to_string());
    let integrand_ref = "scalar_tri".to_string();
    let (process_id, integrand_name) =
        cli.find_integrand_ref(Some(&process_ref), Some(&integrand_ref))?;
    let original_settings = {
        let integrand = cli
            .process_list
            .get_integrand_mut(process_id, &integrand_name)?;
        let settings = integrand.get_mut_settings();
        settings.general.enable_cache = true;
        settings.general.debug_cache = true;
        settings.general.generate_events = true;
        settings.general.store_additional_weights_in_event = true;
        settings.stability.rotation_axis = vec![RotationSetting::Pi2X {}];
        settings.stability.levels = vec![
            StabilityLevelSetting::default_double(),
            StabilityLevelSetting::default_quad(),
            StabilityLevelSetting::default_arb(),
        ];
        settings.stability.recording = Some(StabilityRecordingSettings {
            record_rotated_results: true,
            record_all_stability_levels: true,
            record_loop_momenta_escalation: true,
        });
        settings.clone()
    };

    let before = inspect_xspace_process(&mut cli, "triangle", "scalar_tri", &point)?;
    cli.run_command(&format!(
        "bench -p triangle -i scalar_tri -x {point_arg} --duration 0.001 --n-batches 2 --minimal-integrand --json-output {}",
        bench_json_path.display()
    ))?;
    let bench_json: serde_json::Value = serde_json::from_slice(&fs::read(&bench_json_path)?)?;
    let benchmark_value: Complex<f64> =
        serde_json::from_value(bench_json["displayed_result"].clone())?;
    assert_complex_approx_eq(
        benchmark_value,
        before,
        "minimal benchmark must evaluate the same integrand",
    );
    assert_eq!(bench_json["n_batches"], 2);
    assert_eq!(bench_json["minimal_integrand"], true);
    let summary = bench_json["summary"]
        .as_array()
        .expect("bench JSON should contain summary rows");
    assert!(
        summary
            .iter()
            .any(|row| row["category"].as_str() == Some("Total")),
        "{bench_json:#}"
    );
    let restored_settings = cli
        .process_list
        .get_integrand_mut(process_id, &integrand_name)?
        .get_settings()
        .clone();
    assert_eq!(restored_settings, original_settings);

    let value = inspect_xspace_process(&mut cli, "triangle", "scalar_tri", &point)?;
    assert_complex_approx_eq(value, before, "benchmark must preserve evaluated values");

    // An output error occurs after benchmark evaluation and must restore runtime behavior too.
    let error = cli.run_command(&format!(
        "bench -p triangle -i scalar_tri -x {point_arg} --duration 0.001 --n-batches 1 --minimal-integrand --json-output {}",
        cli.cli_settings.state.folder.display(),
    )).expect_err("writing benchmark JSON onto a directory must fail");
    assert!(!error.to_string().is_empty());
    assert_eq!(
        cli.process_list
            .get_integrand_mut(process_id, &integrand_name)?
            .get_settings(),
        &original_settings
    );
    let after_error = inspect_xspace_process(&mut cli, "triangle", "scalar_tri", &point)?;
    assert_complex_approx_eq(
        after_error,
        before,
        "failed benchmark must preserve evaluated values",
    );

    clean_test(&cli.cli_settings.state.folder);
    Ok(())
}

#[test]
fn integrate_writes_numerical_stability_histograms_for_scalar_triangle() -> Result<()> {
    let mut cli = setup_scalar_topologies_cli("integrate_numerical_stability_histograms")?;
    cli.run_command(
        "set process -p triangle -i scalar_tri kv integrator.n_start=2 integrator.min_samples_for_update=2 integrator.n_max=2 integrator.n_increase=0",
    )?;

    let workspace = get_tests_workspace_path()
        .join("integrate_numerical_stability_histograms")
        .join("integration_workspace");
    Integrate {
        process: vec![ProcessRef::Unqualified("triangle".to_string())],
        integrand_name: vec!["scalar_tri".to_string()],
        workspace_path: Some(workspace.clone()),
        target: vec![],
        n_cores: Some(1),
        restart: true,
        ..Default::default()
    }
    .run(&mut cli.state, &cli.cli_settings)?;

    let stability_dir = workspace.join("numerical_stability");
    assert!(stability_dir.join("global.json").exists());
    assert!(stability_dir.join("global.hwu").exists());
    assert!(stability_dir.join("triangle@scalar_tri.json").exists());
    assert!(stability_dir.join("triangle@scalar_tri.hwu").exists());

    let global_bundle = gammalooprs::observables::ObservableSnapshotBundle::from_json_file(
        stability_dir.join("global.json"),
    )?;
    for key in ["Double", "Quad", "ArbPrec"] {
        assert!(
            global_bundle.histograms.contains_key(key),
            "missing numerical stability histogram {key}"
        );
    }

    clean_test(&cli.cli_settings.state.folder);
    Ok(())
}

#[test]
fn inspect_x_space_reports_missing_discrete_dimensions_cleanly() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let mut cli =
        setup_gg_hhh_threshold_amplitude_cli("gg_hhh_inspect_missing_discrete_dimensions", None)?;

    let error = Inspect {
        process: Some(ProcessRef::Unqualified("gg_hhh".to_string())),
        integrand_name: Some("1L".to_string()),
        point: vec![0.1, 0.2, 0.3],
        momentum_space: false,
        ..Default::default()
    }
    .run(&mut cli)
    .expect_err("inspect should reject x-space points that omit required discrete dimensions");

    let rendered = format!("{error:#}");
    assert!(
        rendered.contains("This integrand uses discrete graph sampling")
            && rendered.contains("sample_orientations = true")
            && rendered.contains("sampling_type = sampling_multi_channeling")
            && rendered.contains(
                "requires 3 discrete dimensions [graph group, orientation, channel], but got 0."
            ),
        "{rendered}"
    );

    clean_test(&cli.cli_settings.state.folder);
    Ok(())
}

#[test]
fn inspect_momentum_space_graph_id_is_sampling_agnostic() -> Result<()> {
    let mut cli = setup_scalar_topologies_cli("scalar_box_graph_id_inspect")?;

    cli.run_command(
        r#"set process -p box -i scalar_box string '
[sampling]
graphs = "monte_carlo"
orientations = "summed"
lmb_multichanneling = false
lmb_channels = "summed"
'"#,
    )?;

    let (_, graph_selected) = Inspect {
        process: Some(ProcessRef::Unqualified("box".to_string())),
        integrand_name: Some("scalar_box".to_string()),
        point: vec![0.1, 0.2, 0.3],
        momentum_space: true,
        graph_id: Some(0),
        ..Default::default()
    }
    .run(&mut cli)?;

    let (_, discrete_selected) = Inspect {
        process: Some(ProcessRef::Unqualified("box".to_string())),
        integrand_name: Some("scalar_box".to_string()),
        point: vec![0.1, 0.2, 0.3],
        momentum_space: true,
        discrete_dim: vec![0],
        ..Default::default()
    }
    .run(&mut cli)?;

    assert_eq!(graph_selected, discrete_selected);

    clean_test(&cli.cli_settings.state.folder);
    Ok(())
}

#[test]
fn test_mass_approach_scalar_self_energy() -> Result<()> {
    let mut cli = get_test_cli(
        Some("mass_approach_scalar_self_energy.toml".into()),
        get_tests_workspace_path().join("mass_approach_scalar_self_energy"),
        None,
        true,
    )?;

    let mass_values = [1.1, 1.05, 1.01, 1.001, 1.0001];
    let mut inspect_magnitudes = Vec::with_capacity(mass_values.len());

    for mass in mass_values {
        cli.run_command(&format!("set model mass_scalar_2={mass}"))?;

        let (_, inspect) = Inspect {
            process: None,
            integrand_name: Some("default".to_string()),
            point: vec![0.1, 0.2, 0.3, 0.3, 0.4, 0.5],
            momentum_space: false,
            use_arb_prec: true,
            ..Default::default()
        }
        .run(&mut cli.state)?;

        let magnitude = (inspect.re * inspect.re + inspect.im * inspect.im).sqrt();
        inspect_magnitudes.push(magnitude);
    }

    assert!(
        inspect_magnitudes.windows(2).all(|pair| pair[1] <= pair[0]),
        "Inspect magnitude is not monotonically decreasing as mass_scalar_2 approaches 1: {inspect_magnitudes:?}"
    );
    assert!(
        inspect_magnitudes.last().copied().unwrap_or(f64::INFINITY) < 2.0e-10,
        "Inspect did not approach zero closely enough near mass_scalar_2=1: {inspect_magnitudes:?}"
    );

    Ok(())
}

#[test]
fn test_mass_approach_threshold_subtraction() -> Result<()> {
    let mut cli = get_test_cli(
        Some("generate_threshold_subtraction_mass_approach.toml".into()),
        get_tests_workspace_path().join("threshold_subtraction_mass_approach"),
        None,
        true,
    )?;

    let mass_values = [2.1, 2.05, 2.01, 2.001, 2.0001];
    let mut inspect_magnitudes = Vec::with_capacity(mass_values.len());

    for mass in mass_values {
        cli.run_command(&format!("set model mass_scalar_2={mass}"))?;

        let (_, inspect) = Inspect {
            process: None,
            integrand_name: Some("default".to_string()),
            point: vec![0.1, 0.2, 0.3, 0.3, 0.4, 0.5],
            momentum_space: false,
            use_arb_prec: true,
            ..Default::default()
        }
        .run(&mut cli.state)?;

        let magnitude = (inspect.re * inspect.re + inspect.im * inspect.im).sqrt();
        inspect_magnitudes.push(magnitude);
    }

    assert!(
        inspect_magnitudes.windows(2).all(|pair| pair[1] <= pair[0]),
        "Inspect magnitude is not monotonically decreasing as mass_scalar_2 approaches 2: {inspect_magnitudes:?}"
    );
    assert!(
        inspect_magnitudes.last().copied().unwrap_or(f64::INFINITY) < 4.0e-10,
        "Inspect did not approach zero closely enough near mass_scalar_2=2  : {inspect_magnitudes:?}"
    );

    Ok(())
}

#[test]
fn test_mass_approach_threshold_subtraction_reversed() -> Result<()> {
    let mut cli = get_test_cli(
        Some("generate_threshold_subtraction_mass_approach_rev.toml".into()),
        get_tests_workspace_path().join("threshold_subtraction_mass_approach_rev"),
        None,
        true,
    )?;

    let mass_values = [2.1, 2.05, 2.01, 2.001, 2.0001];
    let mut inspect_magnitudes = Vec::with_capacity(mass_values.len());

    for mass in mass_values {
        cli.run_command(&format!("set model mass_scalar_2={mass}"))?;

        let (_, inspect) = Inspect {
            process: None,
            integrand_name: Some("default".to_string()),
            point: vec![0.1, 0.2, 0.3, 0.3, 0.4, 0.5],
            momentum_space: false,
            use_arb_prec: true,
            ..Default::default()
        }
        .run(&mut cli)?;

        let magnitude = (inspect.re * inspect.re + inspect.im * inspect.im).sqrt();
        inspect_magnitudes.push(magnitude);
    }

    assert!(
        inspect_magnitudes.windows(2).all(|pair| pair[1] <= pair[0]),
        "Inspect magnitude is not monotonically decreasing as mass_scalar_2 approaches 2: {inspect_magnitudes:?}"
    );
    assert!(
        inspect_magnitudes.last().copied().unwrap_or(f64::INFINITY) < 4.0e-10,
        "Inspect did not approach zero closely enough near mass_scalar_2=2: {inspect_magnitudes:?}"
    );

    Ok(())
}

#[derive(Debug)]
struct OrientationMassApproachOutcome {
    orientation_id: usize,
    pattern: String,
    magnitudes: Vec<f64>,
    monotonic: bool,
    all_small: bool,
    final_small: bool,
}

impl OrientationMassApproachOutcome {
    fn passed(&self) -> bool {
        (self.monotonic || self.all_small) && self.final_small
    }
}

fn orientation_pattern_from_signature(signature: &[i8]) -> Result<String> {
    let entries = signature
        .iter()
        .map(|sign| match sign {
            1 => Ok("+"),
            -1 => Ok("-"),
            0 => Ok("0"),
            other => Err(eyre::eyre!(
                "Unexpected orientation signature entry {other}; expected one of -1, 0, 1"
            )),
        })
        .collect::<Result<Vec<_>>>()?;

    Ok(format!("({})", entries.join(",")))
}

fn inspect_magnitudes_for_mass_values(
    cli: &mut gammaloop_integration_tests::CLIState,
    mass_values: &[f64],
) -> Result<Vec<f64>> {
    let mut inspect_magnitudes = Vec::with_capacity(mass_values.len());

    for &mass in mass_values {
        cli.run_command(&format!("set model mass_scalar_2={mass}"))?;

        let (_, inspect) = Inspect {
            process: None,
            integrand_name: Some("default".to_string()),
            point: vec![0.1, 0.2, 0.3, 0.3, 0.4, 0.5],
            momentum_space: false,
            use_arb_prec: true,
            ..Default::default()
        }
        .run(&mut cli.state)?;

        let magnitude = (inspect.re * inspect.re + inspect.im * inspect.im).sqrt();
        inspect_magnitudes.push(magnitude);
    }

    Ok(inspect_magnitudes)
}

#[test]
fn test_mass_approach_threshold_subtraction_dotted() -> Result<()> {
    let mut cli = get_test_cli(
        Some("generate_threshold_subtraction_mass_approach_dotted.toml".into()),
        get_tests_workspace_path().join("threshold_subtraction_mass_approach_dotted"),
        None,
        true,
    )?;

    let mass_values = [2.1, 2.05, 2.01, 2.001, 2.0001];
    let info = cli.state.get_integrand_info(None, None)?;
    let canonical_group = info
        .graph_groups
        .first()
        .ok_or_else(|| eyre::eyre!("Generated integrand has no graph groups to classify"))?;
    let canonical_signature_set = canonical_group
        .orientations
        .iter()
        .map(|orientation| orientation.signature.clone())
        .collect::<std::collections::BTreeSet<_>>();

    for group in info.graph_groups.iter().skip(1) {
        let signature_set = group
            .orientations
            .iter()
            .map(|orientation| orientation.signature.clone())
            .collect::<std::collections::BTreeSet<_>>();
        if signature_set != canonical_signature_set {
            return Err(eyre::eyre!(
                "Per-orientation dotted threshold test requires all graph groups to share the same orientation signatures; group {} has {:?}, canonical group {} has {:?}",
                group.group_id,
                signature_set,
                canonical_group.group_id,
                canonical_signature_set,
            ));
        }
    }

    let mut outcomes = Vec::with_capacity(canonical_group.orientations.len());
    let small_threshold = 4.0e-10;
    for orientation in &canonical_group.orientations {
        let pattern = orientation_pattern_from_signature(&orientation.signature)?;
        cli.run_command(&format!(
            "set process -p {} -i {} string '\n[general.orientation_pat]\npat = \"{}\"\n'",
            info.process_id, info.integrand_name, pattern
        ))?;

        let magnitudes = inspect_magnitudes_for_mass_values(&mut cli, &mass_values)?;
        let monotonic = magnitudes.windows(2).all(|pair| pair[1] <= pair[0]);
        let all_small = magnitudes
            .iter()
            .all(|magnitude| *magnitude < small_threshold);
        let final_small = magnitudes.last().copied().unwrap_or(f64::INFINITY) < small_threshold;

        outcomes.push(OrientationMassApproachOutcome {
            orientation_id: orientation.orientation_id,
            pattern,
            magnitudes,
            monotonic,
            all_small,
            final_small,
        });
    }

    let passed = outcomes
        .iter()
        .filter(|outcome| outcome.passed())
        .map(|outcome| format!("#{} {}", outcome.orientation_id, outcome.pattern))
        .collect_vec();
    let failed = outcomes
        .iter()
        .filter(|outcome| !outcome.passed())
        .collect_vec();

    let mut report = String::new();
    writeln!(
        &mut report,
        "Per-orientation threshold-subtraction mass-approach summary for {}:{}",
        info.process_name, info.integrand_name
    )
    .unwrap();
    writeln!(
        &mut report,
        "Passed orientations: {}",
        if passed.is_empty() {
            "<none>".to_string()
        } else {
            passed.join(", ")
        }
    )
    .unwrap();
    writeln!(
        &mut report,
        "Failed orientations: {}",
        if failed.is_empty() {
            "<none>".to_string()
        } else {
            failed
                .iter()
                .map(|outcome| format!("#{} {}", outcome.orientation_id, outcome.pattern))
                .join(", ")
        }
    )
    .unwrap();
    for outcome in &failed {
        writeln!(
            &mut report,
            "  #{} {} monotonic={} all_small={} final_small={} magnitudes={:?}",
            outcome.orientation_id,
            outcome.pattern,
            outcome.monotonic,
            outcome.all_small,
            outcome.final_small,
            outcome.magnitudes,
        )
        .unwrap();
    }

    println!("{report}");
    assert!(failed.is_empty(), "{report}");

    Ok(())
}

#[test]
fn thermal_chemical_potential_agrees_across_evaluators() -> Result<()> {
    for (direct_translation, explicit_orientation_sum_only) in
        itertools::iproduct!([false, true], [false, true])
    {
        let name = format!(
            "thermal_evaluators_direct_{direct_translation}_explicit_{explicit_orientation_sum_only}"
        );
        let mut cli = get_test_cli(
            None,
            get_tests_workspace_path().join(&name),
            Some(name),
            true,
        )?;
        run_commands(
            &mut cli,
            &[
                "import model sm-thermal.json",
                "import graphs ./tests/resources/graphs/sunrise_qcd_vacuum.dot -p thermal_sunrise",
                "set model aS=1.0",
                "set model muB=3.0",
                &format!(
                    "set global kv global.generation.medium.mode=thermodynamic_equilibrium global.generation.explicit_orientation_sum_only={explicit_orientation_sum_only} global.generation.evaluator.direct_translation={direct_translation} global.generation.evaluator.iterative_orientation_optimization=true global.generation.evaluator.summed=true global.generation.evaluator.summed_function_map=true global.generation.evaluator.compile=false global.generation.uv.subtract_uv=false global.generation.uv.generate_integrated=false global.generation.uv.softct=false global.generation.threshold_subtraction.enable_thresholds=false global.generation.tropical_subgraph_table.disable_tropical_generation=true"
                ),
                r#"set default-runtime kv general.inverse_temperature=1.0 general.enable_cache=false sampling.orientations="summed" subtraction.disable_threshold_subtraction=true"#,
                "generate",
            ],
        )?;
        let methods: &[&str] = if explicit_orientation_sum_only {
            &["SingleParametric"]
        } else {
            &[
                "Iterative",
                "Summed",
                "SummedFunctionMap",
                "SingleParametric",
            ]
        };
        for method in methods {
            // Keep orientation slots pristine: SingleParametric fills them at runtime.
            let mut method_cli = cli.clone();
            method_cli.run_command(&format!(
                "set process -p thermal_sunrise kv general.evaluator_method=\"{method}\""
            ))?;
            for (mu, expected) in [
                (3.0, 2.337_015_373_956_359e-3),
                (0.0, 2.888_597_299_939_403e-3),
            ] {
                method_cli.run_command(&format!("set model muB={mu}"))?;
                for use_arb_prec in [false, true] {
                    let (_, value) = Inspect {
                        process: Some(ProcessRef::Id(0)),
                        graph_id: Some(0),
                        integrand_name: Some("default".to_string()),
                        point: vec![0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
                        momentum_space: true,
                        use_arb_prec,
                        ..Default::default()
                    }
                    .run(&mut method_cli)?;
                    assert_complex_approx_eq(
                        value,
                        Complex::new(0.0, expected),
                        format!(
                            "thermal sunrise {method}, muB={mu}, direct={direct_translation}, explicit={explicit_orientation_sum_only}, arb={use_arb_prec}"
                        ),
                    );
                }
            }
        }
        clean_test(&cli.cli_settings.state.folder);
    }
    Ok(())
}

/// Momentum-space value of the selected graph, with the evaluated precision
/// checked to be the requested one.
fn momentum_space_value(
    cli: &mut gammaloop_integration_tests::CLIState,
    process_id: usize,
    graph_id: usize,
    point: &[f64],
    use_arb_prec: bool,
) -> Result<Complex<f64>> {
    let graph_name = cli
        .state
        .process_list
        .get_integrand_mut(process_id, "default")?
        .graph_name_by_id(graph_id)
        .expect("requested graph must exist")
        .to_string();
    let points = ndarray::Array2::from_shape_vec((1, point.len()), point.to_vec())?;
    let discrete_dims = ndarray::Array2::<usize>::from_shape_vec((1, 0), vec![])?;
    let evaluation = evaluate_sample(
        &mut cli.state,
        &EvaluateSamples {
            process_id: Some(process_id),
            integrand_name: Some("default".to_string()),
            use_arb_prec,
            minimal_output: false,
            return_generated_events: Some(false),
            momentum_space: true,
            points: points.view(),
            integrator_weights: None,
            discrete_dims: Some(discrete_dims.view()),
            graph_names: Some(vec![Some(graph_name)]),
            orientations: None,
        },
    )?
    .sample
    .evaluation;
    let precisions = evaluation
        .evaluation_metadata
        .as_ref()
        .unwrap()
        .stability_results
        .iter()
        .map(|level| level.precision)
        .collect_vec();
    let expected = if use_arb_prec {
        gammalooprs::settings::runtime::Precision::Arb
    } else {
        gammalooprs::settings::runtime::Precision::Double
    };
    assert_eq!(
        precisions,
        [expected],
        "process={process_id}, graph={graph_id}, point={point:?}"
    );
    Ok(evaluation.integrand_result.map(|value| value.0))
}

/// Raw f64 evaluations of the vacuum-subtracted thermal quark sunrise keep the
/// exponentially small UV tail at finite temperature, where the old hyperbolic
/// bodies and numerical vacuum cancellation returned zeros or wrong signs. At zero
/// temperature and density every occupation is an exact zero, so no rounding
/// residue of the vacuum weight may survive anywhere.
#[test]
fn thermal_sunrise_f64_keeps_uv_tails_and_exact_zeros() -> Result<()> {
    let direction = [0.3, -0.5, 0.8, -0.6, 0.2, 0.75];
    for (mode, mu_b) in [
        ("thermodynamic_equilibrium", 3.0),
        ("zero_temperature_equilibrium", 0.0),
    ] {
        let name = format!("thermal_sunrise_f64_{mode}");
        let mut cli = get_test_cli(
            None,
            get_tests_workspace_path().join(&name),
            Some(name),
            true,
        )?;
        run_commands(
            &mut cli,
            &[
                "import model sm-thermal.json",
                "import graphs ./tests/resources/graphs/sunrise_qcd_vacuum.dot -p thermal_sunrise",
                "set model aS=1.0",
                &format!("set model muB={mu_b}"),
                &format!(
                    "set global kv global.generation.medium.mode={mode} global.generation.medium.vacuum_subtraction=true global.generation.uv.subtract_uv=true global.generation.uv.generate_integrated=false global.generation.uv.softct=false global.generation.threshold_subtraction.enable_thresholds=false global.generation.tropical_subgraph_table.disable_tropical_generation=true global.generation.evaluator.compile=true global.generation.compile.compilation_mode=\"assembly\" global.generation.compile.optimization_level=\"O0\" global.generation.compile.fast_math=false global.generation.compile.unsafe_math=false"
                ),
                r#"set default-runtime kv general.inverse_temperature=1.0 general.enable_cache=false sampling.orientations="summed" subtraction.disable_threshold_subtraction=true stability.rotation_axis=[] stability.escalate_if_exact_zero=false"#,
                "generate",
            ],
        )?;
        let mut points = [1.0, 10.0, 20.0, 40.0, 80.0, 160.0, 320.0]
            .map(|scale| direction.map(|component| scale * component))
            .to_vec();
        points.extend([
            [0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
            [1.1, 0.2, 0.3, 0.4, 1.5, 0.6],
        ]);
        for point in points {
            let double = momentum_space_value(&mut cli, 0, 0, &point, false)?;
            let arb = momentum_space_value(&mut cli, 0, 0, &point, true)?;
            if mode == "zero_temperature_equilibrium" {
                assert_eq!(double, Complex::new(0.0, 0.0), "f64 at {point:?}");
                assert_eq!(arb, Complex::new(0.0, 0.0), "Arb at {point:?}");
                continue;
            }
            assert!(arb.im != 0.0, "Arb at {point:?}");
            for (actual, reference) in [(double.re, arb.re), (double.im, arb.im)] {
                assert!(
                    (actual - reference).abs() <= 1e-12 * arb.im.abs(),
                    "f64 {double:?} != Arb {arb:?} at {point:?}"
                );
            }
        }
        clean_test(&cli.cli_settings.state.folder);
    }
    Ok(())
}

#[test]
fn thermal_vacuum_2l_3l_inspect() -> Result<()> {
    let mut cli = get_test_cli(
        Some("thermal_vacuum_2l_3l_inspect.toml".into()),
        get_tests_workspace_path().join("thermal_vacuum_2l_3l_inspect"),
        None,
        true,
    )?;

    cli.run_command("set model muB=0.0")?;

    assert_inspect(
        &mut cli,
        0,
        0,
        &[0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
        Complex::new(0.0, 2.888_597_299_939_403e-3),
        "thermal sunrise inspect benchmark at point 0 at muB=0.0",
    )?;

    assert_inspect(
        &mut cli,
        0,
        0,
        &[1.1, 0.2, 0.3, 0.4, 1.5, 0.6],
        Complex::new(0.0, 2.906_724_274_545_281e-4),
        "thermal sunrise inspect benchmark at point 1 at muB=0.0",
    )?;

    assert_inspect(
        &mut cli,
        1,
        0,
        &[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9],
        Complex::new(0.0, 1.750_719_959_696_99e-5),
        "thermal mercedes inspect benchmark at point 0 at muB=0.0",
    )?;

    assert_inspect(
        &mut cli,
        1,
        0,
        &[1.1, 0.2, 0.3, 0.4, 1.5, 0.6, 0.7, 0.8, 1.9],
        Complex::new(0.0, 6.126_647_366_322_035e-7),
        "thermal mercedes inspect benchmark at point 1 at muB=0.0",
    )?;

    assert_inspect(
        &mut cli,
        2,
        0,
        &[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9],
        Complex::new(0.0, -2.403_408_249_730_896e-5),
        "thermal tennis ball inspect benchmark at point 0 at muB=0.0",
    )?;

    assert_inspect(
        &mut cli,
        2,
        0,
        &[1.1, 0.2, 0.3, 0.4, 1.5, 0.6, 0.7, 0.8, 1.9],
        Complex::new(0.0, -5.482_474_260_313_583e-7),
        "thermal tennis ball inspect benchmark at point 1 at muB=0.0",
    )?;

    cli.run_command("set model muB=3.0")?;

    assert_inspect(
        &mut cli,
        0,
        0,
        &[0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
        Complex::new(0.0, 2.337_015_373_956_359e-3),
        "thermal sunrise inspect benchmark at point 0 at muB=3.0",
    )?;

    assert_inspect(
        &mut cli,
        0,
        0,
        &[1.1, 0.2, 0.3, 0.4, 1.5, 0.6],
        Complex::new(0.0, 2.573_385_490_044_703e-4),
        "thermal sunrise inspect benchmark at point 1 at muB=3.0",
    )?;

    assert_inspect(
        &mut cli,
        1,
        0,
        &[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9],
        Complex::new(0.0, 6.558_647_319_025_115e-6),
        "thermal mercedes inspect benchmark at point 0 at muB=3.0",
    )?;

    assert_inspect(
        &mut cli,
        1,
        0,
        &[1.1, 0.2, 0.3, 0.4, 1.5, 0.6, 0.7, 0.8, 1.9],
        Complex::new(0.0, 3.520_118_714_871_738e-7),
        "thermal mercedes inspect benchmark at point 1 at muB=3.0",
    )?;

    assert_inspect(
        &mut cli,
        2,
        0,
        &[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9],
        Complex::new(0.0, -9.425_414_745_613_589e-6),
        "thermal tennis ball inspect benchmark at point 0 at muB=3.0",
    )?;

    assert_inspect(
        &mut cli,
        2,
        0,
        &[1.1, 0.2, 0.3, 0.4, 1.5, 0.6, 0.7, 0.8, 1.9],
        Complex::new(0.0, -3.494_310_883_292_893e-7),
        "thermal tennis ball inspect benchmark at point 1 at muB=3.0",
    )?;

    Ok(())
}

#[test]
fn thermal_vacuum_4l_inspect() -> Result<()> {
    let mut cli = get_test_cli(
        Some("thermal_vacuum_4l_inspect.toml".into()),
        get_tests_workspace_path().join("thermal_vacuum_4l_inspect"),
        None,
        true,
    )?;

    cli.run_command("set model muB=0.0")?;

    assert_inspect(
        &mut cli,
        0,
        0,
        &[0.1, 0.2, 0.3, 0.5, 0.4, 0.6, 0.9, 0.8, 0.7, 1.1, 1.2, 1.3],
        Complex::new(0.0, -2.838_254_343_652_266e-8),
        "thermal bugblatter 1 inspect benchmark at point 0 at muB=0.0",
    )?;

    assert_inspect(
        &mut cli,
        0,
        0,
        &[1.1, 0.2, 0.3, 0.5, 1.4, 0.6, 0.9, 1.8, 0.7, 1.1, 2.2, 1.3],
        Complex::new(0.0, -1.179_354_762_459_854e-9),
        "thermal bugblatter 1 inspect benchmark at point 1 at muB=0.0",
    )?;

    assert_inspect(
        &mut cli,
        0,
        1,
        &[0.1, 0.2, 0.3, 0.5, 0.4, 0.6, 0.9, 0.8, 0.7, 1.1, 1.2, 1.3],
        Complex::new(0.0, 2.085_535_988_771_055e-10),
        "thermal bugblatter 2 inspect benchmark at point 0 at muB=0.0",
    )?;

    assert_inspect(
        &mut cli,
        0,
        1,
        &[1.1, 0.2, 0.3, 0.5, 1.4, 0.6, 0.9, 1.8, 0.7, 1.1, 2.2, 1.3],
        Complex::new(0.0, 1.124_548_090_968_172e-11),
        "thermal bugblatter 2 inspect benchmark at point 1 at muB=0.0",
    )?;

    cli.run_command("set model muB=3.0")?;

    assert_inspect(
        &mut cli,
        0,
        0,
        &[0.1, 0.2, 0.3, 0.5, 0.4, 0.6, 0.9, 0.8, 0.7, 1.1, 1.2, 1.3],
        Complex::new(0.0, -3.470_645_264_375_66e-10),
        "thermal bugblatter 1 inspect benchmark at point 0 at muB=3.0",
    )?;

    assert_inspect(
        &mut cli,
        0,
        0,
        &[1.1, 0.2, 0.3, 0.5, 1.4, 0.6, 0.9, 1.8, 0.7, 1.1, 2.2, 1.3],
        Complex::new(0.0, -5.666_712_273_246_035e-10),
        "thermal bugblatter 1 inspect benchmark at point 1 at muB=3.0",
    )?;

    assert_inspect(
        &mut cli,
        0,
        1,
        &[0.1, 0.2, 0.3, 0.5, 0.4, 0.6, 0.9, 0.8, 0.7, 1.1, 1.2, 1.3],
        Complex::new(0.0, 3.469_482_008_367_54e-10),
        "thermal bugblatter 2 inspect benchmark at point 0 at muB=3.0",
    )?;

    assert_inspect(
        &mut cli,
        0,
        1,
        &[1.1, 0.2, 0.3, 0.5, 1.4, 0.6, 0.9, 1.8, 0.7, 1.1, 2.2, 1.3],
        Complex::new(0.0, 1.637_733_030_600_185e-11),
        "thermal bugblatter 2 inspect benchmark at point 1 at muB=3.0",
    )?;

    Ok(())
}

/// The phase-quenched gluon self-energy must equal the average of the ordinary
/// integrand over independent loop chemical-potential signs, minus the
/// original. Its u and d triangles have independent potentials through `muB`
/// and `muQ`, so the ordinary integrand gives a reference that never uses the
/// phase-quench code, at points where the difference is not small.
#[test]
fn phase_quenched_gluon_self_energy_matches_flipped_loop_potentials() -> Result<()> {
    check_phase_quenched_gluon_self_energy(RepresentationMode::Cff)
}

/// LTD residues carry the same thermal weights, so the difference reaches them too.
#[test]
fn phase_quenched_gluon_self_energy_ltd_matches_flipped_loop_potentials() -> Result<()> {
    check_phase_quenched_gluon_self_energy(RepresentationMode::Ltd)
}

fn check_phase_quenched_gluon_self_energy(representation: RepresentationMode) -> Result<()> {
    // (mu_u, mu_d) = (1, 0.8) with sign pairs (+,+), (-,+), (+,-), (-,-),
    // using muB = mu_u + 2 mu_d and muQ = mu_u - mu_d.
    const POTENTIALS: [&str; 4] = [
        "set model muB=2.6 muQ=0.2",
        "set model muB=0.6 muQ=-1.8",
        "set model muB=-0.6 muQ=1.8",
        "set model muB=-2.6 muQ=-0.2",
    ];
    let points = [
        [0.31, -0.52, 0.74, -0.43, 0.27, 0.66, 0.18, 0.35, -0.29],
        [1.1, 0.2, -0.3, 0.5, -0.9, 0.4, -0.6, 0.8, 0.7],
    ];
    for mode in ["thermodynamic_equilibrium", "zero_temperature_equilibrium"] {
        let name = format!("phase_quenched_gluon_self_energy_{representation}_{mode}");
        let mut cli = get_test_cli(
            Some("phase_quenched_gluon_self_energy_inspect.toml".into()),
            get_tests_workspace_path().join(&name),
            Some(name),
            true,
        )?;
        if representation == RepresentationMode::Ltd {
            // LTD requires projected local-4D UV and summed residues, even
            // with UV subtraction off.
            let generation = &mut cli.cli_settings.global.generation;
            generation.three_dimensional_representations = vec![representation];
            generation.explicit_orientation_sum_only = true;
            generation.uv.local_uv_cts_from_expanded_4d_integrands = true;
        }
        run_commands(
            &mut cli,
            &[
                &format!(
                    "set global kv global.generation.medium.mode={mode} global.generation.medium.phase_quenched_difference=false"
                ),
                "generate existing -p qcd",
                "set global kv global.generation.medium.phase_quenched_difference=true",
                "generate existing -p phase_quenched",
            ],
        )?;
        for process in ["qcd", "phase_quenched"] {
            let info = cli
                .state
                .get_integrand_info(Some(&ProcessRef::Unqualified(process.to_string())), None)?;
            assert_eq!(info.generated_representations, [representation]);
        }
        for (point_id, point) in points.iter().enumerate() {
            for use_arb_prec in [false, true] {
                let context = format!("{mode}, point {point_id}, arb={use_arb_prec}");
                cli.run_command(POTENTIALS[0])?;
                let actual = momentum_space_value(&mut cli, 1, 0, point, use_arb_prec)?;
                let mut ordinary = Vec::new();
                for potentials in POTENTIALS {
                    cli.run_command(potentials)?;
                    ordinary.push(momentum_space_value(&mut cli, 0, 0, point, use_arb_prec)?);
                }
                let average = |part: fn(&Complex<f64>) -> f64| {
                    ordinary.iter().map(part).sum::<f64>() / 4.0 - part(&ordinary[0])
                };
                let expected = Complex::new(average(|value| value.re), average(|value| value.im));
                assert_complex_approx_eq(actual, expected, &context);
                assert!(
                    actual.re.hypot(actual.im) > 0.1 * ordinary[0].re.hypot(ordinary[0].im),
                    "{context}: the difference {actual} must not be small next to {}",
                    ordinary[0]
                );
            }
        }
        clean_test(&cli.cli_settings.state.folder);
    }
    Ok(())
}

#[test]
fn cold_dense_vacuum_2l_3l_inspect() -> Result<()> {
    let mut cli = get_test_cli(
        Some("cold_dense_vacuum_2l_3l_inspect.toml".into()),
        get_tests_workspace_path().join("cold_dense_vacuum_2l_3l_inspect"),
        None,
        true,
    )?;

    assert_inspect(
        &mut cli,
        0,
        0,
        &[1.1, 0.2, 0.3, 0.4, 0.5, 0.6],
        Complex::new(0.0, 4.310_928_789_772_213e-4),
        "cold dense sunrise inspect benchmark at point 0 at muB=3.0",
    )?;

    assert_inspect(
        &mut cli,
        0,
        0,
        &[1.1, 0.2, 0.3, 0.4, 1.5, 0.6],
        Complex::new(0.0, 1.850_837_097_150_558e-4),
        "cold dense sunrise inspect benchmark at point 1 at muB=3.0",
    )?;

    assert_inspect(
        &mut cli,
        1,
        0,
        &[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9],
        Complex::new(0.0, -9.891_479_783_716_468e-6),
        "cold dense mercedes inspect benchmark at point 0 at muB=3.0",
    )?;

    assert_inspect(
        &mut cli,
        1,
        0,
        &[1.1, 0.2, 0.3, 0.4, 1.5, 0.6, 0.7, 0.8, 1.9],
        Complex::new(0.0, 2.452_375_990_392_057e-7),
        "cold dense mercedes inspect benchmark at point 1 at muB=3.0",
    )?;

    // The repeated massless quark momentum is k0 (edges 0 and 5).
    // Its double pole produces an ordinary delta at |k0| = mu_u = muB/3 = 1.
    // With UV subtraction disabled this is the only Fermi surface, so at a
    // fixed point the localized result is B(k) + A(k) h(1/|k0|). Check this
    // profile dependence without assigning a profile-independent local target.
    for point in [
        [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9],
        [1.1, 0.2, 0.3, 0.4, 1.5, 0.6, 0.7, 0.8, 1.9],
    ] {
        let t = 1.0 / point[..3].iter().map(|x| x * x).sum::<f64>().sqrt();
        for use_arb_prec in [false, true] {
            let mut probes = Vec::new();
            for sigma in [0.7, 1.0, 1.4] {
                cli.run_command(&format!("set process -p 2 kv h_function.sigma={sigma}"))?;
                let value = momentum_space_value(&mut cli, 2, 0, &point, use_arb_prec)?;
                // Normalized power-zero poly-exponential, pinned in the run card.
                let h = 2.0 / (std::f64::consts::PI.sqrt() * sigma)
                    * (2.0 - (t / sigma).powi(2) - (sigma / t).powi(2)).exp();
                assert!(value.re.is_finite() && value.im.is_finite());
                probes.push((h, value));
            }
            let [(h0, value0), (h1, value1), (h2, value2)] = probes.as_slice() else {
                unreachable!()
            };
            assert!(
                (value1.im - value0.im).abs() > 1e-8 * value0.im.abs().max(value1.im.abs()),
                "tennis-ball Fermi contribution must respond to h(t), arb={use_arb_prec}: {probes:?}"
            );
            let expected = *value0 + (*value1 - *value0) * ((h2 - h0) / (h1 - h0));
            assert_complex_approx_eq(
                *value2,
                expected,
                format!(
                    "cold dense tennis ball profile dependence at {point:?}, arb={use_arb_prec}"
                ),
            );
        }
    }

    Ok(())
}

#[test]
fn test_qqx_aaa_ir_tree_unprocessed_inspect() -> Result<()> {
    let mut cli = get_test_cli(
        Some("generate_qqx_aaa_tree_unprocessed.toml".into()),
        get_tests_workspace_path().join("qqx_aaa_tree_unprocessed"),
        None,
        true,
    )
    .unwrap();

    let (_, inspect) = Inspect {
        process: None,
        integrand_name: None,
        point: vec![],
        momentum_space: false,
        ..Default::default()
    }
    .run(&mut cli)
    .unwrap();

    // Independent Weyl-matrix reference for i*GC_1^3*i^2 times the
    // spinor chain. The two propagator phases are also checked exactly
    // by numerator::graph::test::user_numerator_tree_fixtures_match_ufo_tree_algebra.
    let target = Complex::new(-0.00014727604164105617, 0.0011503139369130225);
    assert_complex_approx_eq(inspect, target, "UFO tree reference");
    Ok(())
}

#[test]
fn test_qqx_aaa_ir_tree_user_numerator_unprocessed_with_momtrop_table_inspect() -> Result<()> {
    let mut cli = get_test_cli(
        Some("generate_qqx_aaa_tree_user_numerator_unprocessed_with_momtrop_table.toml".into()),
        get_tests_workspace_path()
            .join("qqx_aaa_tree_user_numerator_unprocessed_with_momtrop_table"),
        None,
        true,
    )
    .unwrap();

    let (_, inspect) = Inspect {
        process: None,
        integrand_name: None,
        point: vec![],
        momentum_space: false,
        ..Default::default()
    }
    .run(&mut cli)
    .unwrap();

    // Independent Weyl-matrix reference for i*GC_1^3*i^2 times the
    // spinor chain. The two propagator phases are also checked exactly
    // by numerator::graph::test::user_numerator_tree_fixtures_match_ufo_tree_algebra.
    let target = Complex::new(-0.00014727604164105617, 0.0011503139369130225);
    assert_complex_approx_eq(inspect, target, "UFO tree reference");
    Ok(())
}

#[test]
fn test_qqx_aaa_ir_tree_user_numerator_inspect() -> Result<()> {
    let mut cli = get_test_cli(
        Some("generate_qqx_aaa_tree_user_numerator.toml".into()),
        get_tests_workspace_path().join("qqx_aaa_tree_user_numerator"),
        None,
        true,
    )
    .unwrap();

    let (_, inspect) = Inspect {
        process: None,
        integrand_name: None,
        point: vec![],
        momentum_space: false,
        ..Default::default()
    }
    .run(&mut cli)
    .unwrap();

    // Independent Weyl-matrix reference for i*GC_1^3*i^2 times the
    // spinor chain. The two propagator phases are also checked exactly
    // by numerator::graph::test::user_numerator_tree_fixtures_match_ufo_tree_algebra.
    let target = Complex::new(-0.00014727604164105617, 0.0011503139369130225);
    assert_complex_approx_eq(inspect, target, "UFO tree reference");
    Ok(())
}

#[test]
fn scalar_sunrise_inspect() -> Result<()> {
    symbolica::GLOBAL_SETTINGS
        .initialize_tracing
        .store(false, std::sync::atomic::Ordering::Relaxed);
    let mut cli = get_test_cli(
        Some("scalar_sunrise.toml".into()),
        get_tests_workspace_path().join("scalar_sunrise"),
        Some("scalar_sunrise".to_string()),
        true,
    )?;

    // Audit the generated roots and numerator definitions before evaluating:
    // the local-only run card must bind every retained CT marker.
    {
        use gammalooprs::{processes::process::ProcessCollection, utils::GS};
        use symbolica::atom::{AtomCore, AtomView};

        let ProcessCollection::Amplitudes(amplitudes) =
            &cli.state.process_list.processes[0].collection
        else {
            panic!("expected the scalar Sunrise amplitude")
        };
        let amplitude = &amplitudes["default"];
        let [amplitude_graph] = amplitude.graphs.as_slice() else {
            panic!("expected one scalar Sunrise graph")
        };
        let parameters = &amplitude_graph
            .graph
            .param_builder
            .pairs
            .additional_params
            .params;
        assert_eq!(parameters.len(), 21);
        assert_eq!(
            amplitude
                .integrand
                .as_ref()
                .unwrap()
                .get_settings()
                .general
                .additional_param_values
                .len(),
            parameters.len()
        );
        let mut markers = std::collections::HashSet::new();
        for expression in amplitude_graph
            .derived_data
            .representations
            .values()
            .flat_map(|data| data.all_mighty_integrand.expressions())
        {
            assert!(!expression.contains_symbol(GS.uv_integrate));
            let _ = expression.replace_map(|view, _, _| {
                if let AtomView::Fun(function) = view
                    && function.get_symbol() == GS.ct_marker
                {
                    markers.insert(view.to_owned());
                }
            });
        }
        assert_eq!(markers.len(), 8);
        assert_eq!(
            markers,
            parameters[..8]
                .iter()
                .cloned()
                .collect::<std::collections::HashSet<_>>()
        );
        assert!(
            parameters[8..]
                .iter()
                .all(|marker| marker.contains_symbol(GS.uv_integrate))
        );
        for marker in &markers {
            assert!(
                parameters.contains(marker),
                "unbound generated CT marker: {marker}"
            );
        }
        println!(
            "All {} generated local CT markers have runtime bindings",
            markers.len()
        );
    }

    let point = [1., 1., 1., 2., 3., 4.];

    let point = [1., 1., 1., -3., -4., -5.];

    let point = vec![2., 3., 4., 1., 1., 1.];
    let mut ins = Inspect {
        point: point.clone(),
        momentum_space: true,
        ..Default::default()
    };

    // from Kaapo: m=1 muv=5 4.37688e-03 m=2 muv=5 	2.48100e-03	 m=3 muv=5 1.07231e-03
    cli.run_command("set model mass_scalar_1=1.0")?;

    let select_local_marker =
        |cli: &mut gammaloop_integration_tests::CLIState, index: usize| -> Result<()> {
            assert!(index < 8);
            let mut values = [0.0; 21];
            values[index] = 1.0;
            let values = serde_json::to_string(&values)?;
            cli.run_command(&format!(
                "set process -p 0 -i default kv general.additional_param_values={values}"
            ))?;
            Ok(())
        };

    fn string_with_prefactor(rs: &[Complex<f64>]) -> String {
        let mut out = String::new();
        // The complete literal numerator is one: L=2 and P=3 give
        // i^L*(-1)^P=+1. Strip only the positive spatial measure.
        let prefactor = (2. * std::f64::consts::PI).powi(6);
        for r in rs {
            let re = r.re * prefactor;
            let im = r.im * prefactor;
            writeln!(&mut out, "{re:.5e}+i{im:.5e}").unwrap();
        }
        out
    }

    let (jac, rall_1) = ins.run(&mut cli.state)?;
    ins.point = ins.point.iter().map(|a| a * 10.).collect_vec();
    let (jac, rall_10) = ins.run(&mut cli.state)?;
    ins.point = ins.point.iter().map(|a| a * 10.).collect_vec();
    let (jac, rall_100) = ins.run(&mut cli.state)?;
    ins.point = point.clone();
    select_local_marker(&mut cli, 0)?;
    let (jac, r1_1) = ins.run(&mut cli.state)?;
    ins.point = ins.point.iter().map(|a| a * 10.).collect_vec();
    let (jac, r1_10) = ins.run(&mut cli.state)?;
    ins.point = ins.point.iter().map(|a| a * 10.).collect_vec();
    let (jac, r1_100) = ins.run(&mut cli.state)?;
    ins.point = point.clone();
    select_local_marker(&mut cli, 1)?;
    let (jac, r2_1) = ins.run(&mut cli.state)?;
    ins.point = ins.point.iter().map(|a| a * 10.).collect_vec();
    let (jac, r2_10) = ins.run(&mut cli.state)?;
    ins.point = ins.point.iter().map(|a| a * 10.).collect_vec();
    let (jac, r2_100) = ins.run(&mut cli.state)?;
    ins.point = point.clone();
    select_local_marker(&mut cli, 2)?;
    let (jac, r3_1) = ins.run(&mut cli.state)?;
    ins.point = ins.point.iter().map(|a| a * 10.).collect_vec();
    let (jac, r3_10) = ins.run(&mut cli.state)?;
    ins.point = ins.point.iter().map(|a| a * 10.).collect_vec();
    let (jac, r3_100) = ins.run(&mut cli.state)?;
    ins.point = point.clone();
    select_local_marker(&mut cli, 3)?;
    let (jac, r4_1) = ins.run(&mut cli.state)?;
    ins.point = ins.point.iter().map(|a| a * 10.).collect_vec();
    let (jac, r4_10) = ins.run(&mut cli.state)?;
    ins.point = ins.point.iter().map(|a| a * 10.).collect_vec();
    let (jac, r4_100) = ins.run(&mut cli.state)?;
    ins.point = point.clone();
    select_local_marker(&mut cli, 4)?;
    let (jac, r5_1) = ins.run(&mut cli.state)?;
    ins.point = ins.point.iter().map(|a| a * 10.).collect_vec();
    let (jac, r5_10) = ins.run(&mut cli.state)?;
    ins.point = ins.point.iter().map(|a| a * 10.).collect_vec();
    let (jac, r5_100) = ins.run(&mut cli.state)?;
    ins.point = point.clone();
    select_local_marker(&mut cli, 5)?;
    let (jac, r6_1) = ins.run(&mut cli.state)?;
    ins.point = ins.point.iter().map(|a| a * 10.).collect_vec();
    let (jac, r6_10) = ins.run(&mut cli.state)?;
    ins.point = ins.point.iter().map(|a| a * 10.).collect_vec();
    let (jac, r6_100) = ins.run(&mut cli.state)?;

    ins.point = point.clone();
    select_local_marker(&mut cli, 6)?;
    let (jac, r7_1) = ins.run(&mut cli.state)?;
    ins.point = ins.point.iter().map(|a| a * 10.).collect_vec();
    let (jac, r7_10) = ins.run(&mut cli.state)?;
    ins.point = ins.point.iter().map(|a| a * 10.).collect_vec();
    let (jac, r7_100) = ins.run(&mut cli.state)?;
    ins.point = point.clone();
    select_local_marker(&mut cli, 7)?;
    let (jac, r8_1) = ins.run(&mut cli.state)?;
    ins.point = ins.point.iter().map(|a| a * 10.).collect_vec();
    let (jac, r8_10) = ins.run(&mut cli.state)?;
    ins.point = ins.point.iter().map(|a| a * 10.).collect_vec();
    let (jac, r8_100) = ins.run(&mut cli.state)?;

    insta::assert_snapshot!(string_with_prefactor(&[r1_1,r2_1,r3_1,r4_1,r5_1,r6_1,r7_1,r8_1,rall_1]),@"
        2.18603e-4+i0.00000e0
        -4.41097e-5+i0.00000e0
        -1.54032e-4+i0.00000e0
        -1.57503e-4+i0.00000e0
        -7.17631e-5+i0.00000e0
        4.21936e-5+i0.00000e0
        1.40322e-4+i0.00000e0
        8.50437e-5+i0.00000e0
        5.87544e-5+i0.00000e0
        ");
    insta::assert_snapshot!(string_with_prefactor(&[r1_10,r2_10,r3_10,r4_10,r5_10,r6_10,r7_10,r8_10,rall_10]),@"
        2.66555e-8+i0.00000e0
        -1.11736e-8+i0.00000e0
        -3.96106e-7+i0.00000e0
        -4.55447e-8+i0.00000e0
        -2.65802e-8+i0.00000e0
        1.11735e-8+i0.00000e0
        3.96096e-7+i0.00000e0
        4.54492e-8+i0.00000e0
        -3.03929e-11+i0.00000e0
        ");
    insta::assert_snapshot!(string_with_prefactor(&[r1_100,r2_100,r3_100,r4_100,r5_100,r6_100,r7_100,r8_100,rall_100]),@"
        2.67150e-12+i0.00000e0
        -1.13180e-12+i0.00000e0
        -4.46155e-11+i0.00000e0
        -4.62050e-12+i0.00000e0
        -2.67150e-12+i0.00000e0
        1.13180e-12+i0.00000e0
        4.46155e-11+i0.00000e0
        4.62050e-12+i0.00000e0
        -3.63173e-19+i0.00000e0
        ");
    // clean_test(&cli.cli_settings.state.folder);

    Ok(())
}

mod failing {
    use super::*;

    #[test]
    fn test_epem_tth_inspect_nlo_gl18() -> Result<()> {
        let mut cli = get_test_cli(
            Some("test_epem_tth_inspect_nlo_gl18.toml".into()),
            get_tests_workspace_path().join("test_epem_tth_inspect_nlo_gl18"),
            None,
            true,
        )
        .unwrap();

        let (_, inspect) = Inspect {
            process: None,
            integrand_name: None,
            point: vec![0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.823, 0.214],
            momentum_space: false,
            ..Default::default()
        }
        .run(&mut cli)
        .unwrap();

        let target = Complex::new(-9.487984855932107e-6, 3.610476200052732e-5);
        assert_eq!(inspect, target);
        Ok(())
    }
}

mod slow {
    use super::*;

    #[test]
    fn test_qqx_aaa_ir_subtracted_inspect() -> Result<()> {
        let mut cli = get_test_cli(
            Some("generate_qqx_aaa_ir_subtracted_physical.toml".into()),
            get_tests_workspace_path().join("qqx_aaa_ir_subtracted_physical"),
            None,
            true,
        )
        .unwrap();

        let (_, inspect) = Inspect {
            process: None,
            integrand_name: None,
            point: vec![0.0, 0.10001, 0.10001],
            momentum_space: true,
            ..Default::default()
        }
        .run(&mut cli)
        .unwrap();

        // The certified value. Evaluator reorderings, such as common-pair elimination,
        // can move its last bits, so each component is compared to 1e-12 relative.
        let target = Complex::new(1.8036497844904425e-4, 2.316023958267956e-1);
        assert!(
            (inspect.re - target.re).abs() <= 1e-12 * target.re.abs()
                && (inspect.im - target.im).abs() <= 1e-12 * target.im.abs(),
            "{inspect:?} differs from the certified {target:?}"
        );
        Ok(())
    }
}

#[test]
fn mass_approach_threshold_cut_weights_match_cff_and_ltd() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    for (fixture, card) in [
        (
            "ordinary",
            "generate_threshold_subtraction_mass_approach.toml",
        ),
        (
            "reversed",
            "generate_threshold_subtraction_mass_approach_rev.toml",
        ),
        (
            "dotted",
            "generate_threshold_subtraction_mass_approach_dotted.toml",
        ),
    ] {
        let history = gammaloop_integration_tests::run_card(card)?;
        let commands = history
            .commands
            .iter()
            .map(|command| {
                command
                    .raw_string
                    .as_deref()
                    .expect("run-card fixture commands retain their source")
            })
            .collect_vec();
        // Explicit default variants retain the detailed registry on these
        // existing graphs. Autogenerated defaults intentionally omit it, which
        // would leave the order-resolved component comparison unexercised.
        let (cuts, thresholds, parent_lmb) = match fixture {
            "ordinary" => (vec![vec![4, 6], vec![5, 6]], vec![vec![1, 2]], vec![1, 6]),
            "reversed" => (vec![vec![1, 2]], vec![vec![4, 6], vec![5, 6]], vec![1, 6]),
            "dotted" => (
                vec![vec![5, 7], vec![6, 7]],
                vec![vec![1, 3], vec![2, 3]],
                vec![1, 5],
            ),
            _ => unreachable!(),
        };
        let mut directives = "schema_version = 1\n".to_owned();
        for cut in cuts {
            directives.push_str(&format!("\n[[cuts]]\nedges = {cut:?}\n"));
            for threshold in &thresholds {
                directives.push_str(&format!(
                    "\n[[cuts.thresholds]]\nedges = {threshold:?}\n[[cuts.thresholds.counterterms]]\nname = \"default\"\nparent_lmb = {parent_lmb:?}\n"
                ));
            }
        }
        let source_path = commands
            .iter()
            .find_map(|command| command.strip_prefix("import graphs "))
            .expect("threshold fixture imports its graph from a DOT file");
        let dot = fs::read_to_string(source_path.trim())?
            .lines()
            .map(|line| {
                if line.trim_start().starts_with("digraph ") {
                    format!(
                        "{line}\nthreshold_counterterms = \"{}\";\n",
                        directives.replace('"', "\\\"")
                    )
                } else {
                    format!("{line}\n")
                }
            })
            .collect::<String>();
        let mut route_results = Vec::new();
        let mut saw_nonzero_threshold = false;
        for local_4d in [false, true] {
            let state_path = get_tests_workspace_path()
                .join(format!("threshold_{fixture}_ltd_parity_4d_{local_4d}"));
            let mut cli = get_test_cli(None, &state_path, None, true)?;
            cli.cli_settings = history.cli_settings.clone();
            cli.cli_settings.state.folder = state_path.clone();
            cli.cli_settings
                .global
                .generation
                .explicit_orientation_sum_only = true;
            cli.cli_settings
                .global
                .generation
                .three_dimensional_representations = if local_4d {
                vec![RepresentationMode::Cff, RepresentationMode::Ltd]
            } else {
                vec![RepresentationMode::Cff]
            };
            cli.cli_settings
                .global
                .generation
                .uv
                .local_uv_cts_from_expanded_4d_integrands = local_4d;
            if local_4d {
                cli.cli_settings
                    .global
                    .generation
                    .evaluator
                    .summed_function_map = true;
            }
            cli.cli_settings.sync_settings()?;
            cli.default_runtime_settings = history.default_runtime_settings.clone();
            cli.run_command(r#"set default-runtime string '
[general]
generate_events = true
store_additional_weights_in_event = true
[stability]
rotation_axis = []
levels = [{ precision = "Quad", required_precision_for_re = 1e-12, required_precision_for_im = 1e-12, escalate_for_large_weight_threshold = -1.0 }]
[sampling]
graphs = "summed"
orientations = "summed"
lmb_channels = "summed"
'"#)?;
            let dot_path = state_path.join("threshold_components.dot");
            fs::write(&dot_path, &dot)?;
            for command in &commands {
                if command.starts_with("import graphs ") {
                    cli.run_command(&format!("import graphs {}", dot_path.display()))?;
                } else {
                    cli.run_command(command)?;
                }
            }
            let info = cli.state.get_integrand_info(None, None)?;
            for representation in if local_4d {
                vec!["cff", "ltd"]
            } else {
                vec!["cff"]
            } {
                cli.run_command(&format!(r#"set process string '
[stability]
levels = [{{ precision = "Quad", three_dimensional_representation = "{representation}", required_precision_for_re = 1e-12, required_precision_for_im = 1e-12, escalate_for_large_weight_threshold = -1.0 }}]
'"#))?;
                let default_method = cli
                    .state
                    .process_list
                    .get_integrand_mut(info.process_id, &info.integrand_name)?
                    .get_settings()
                    .general
                    .evaluator_method
                    .clone();
                let methods = if local_4d {
                    vec![
                        EvaluatorMethod::SingleParametric,
                        EvaluatorMethod::SummedFunctionMap,
                    ]
                } else {
                    vec![default_method]
                };
                for method in methods {
                    cli.state
                        .process_list
                        .get_integrand_mut(info.process_id, &info.integrand_name)?
                        .get_mut_settings()
                        .general
                        .evaluator_method = method.clone();
                    let mut results = Vec::new();
                    for mass in [2.1, 2.01, 2.0001] {
                        cli.run_command(&format!("set model mass_scalar_2={mass}"))?;
                        for point in [
                            [0.1, 0.2, 0.3, 0.3, 0.4, 0.5],
                            [0.17, 0.29, 0.41, 0.37, 0.23, 0.61],
                        ] {
                            let result = evaluate_xspace_process_with_events(
                                &mut cli,
                                &info.process_name,
                                &info.integrand_name,
                                &point,
                                &[],
                            )?;
                            assert!(
                                !result.sample.evaluation.event_groups.is_empty(),
                                "{fixture} parity requires physical cut events"
                            );
                            assert!(
                                result
                                    .sample
                                    .evaluation
                                    .event_groups
                                    .iter()
                                    .flat_map(|group| group.iter())
                                    .any(|event| {
                                        event
                                            .additional_weights
                                            .threshold_counterterms
                                            .as_ref()
                                            .is_some_and(|decomposition| {
                                                !decomposition.components.is_empty()
                                            })
                                    }),
                                "{fixture} parity requires detailed threshold components"
                            );
                            saw_nonzero_threshold |= result.sample.evaluation.event_groups.iter().flat_map(|group| group.iter()).any(|event| {
                                event.additional_weights.weights.iter().any(|(key, value)| {
                                    matches!(key, gammalooprs::observables::events::AdditionalWeightKey::ThresholdCounterterm { .. })
                                        && (value.re.0 != 0.0 || value.im.0 != 0.0)
                                })
                            });
                            results.push(result);
                        }
                    }
                    route_results.push((local_4d, representation, method, results));
                }
            }
            clean_test(&state_path);
        }
        assert!(
            saw_nonzero_threshold,
            "{fixture} parity must exercise threshold subtraction"
        );
        for (local_4d, representation, method, results) in &route_results[1..] {
            for (sample, (actual, expected)) in results.iter().zip(&route_results[0].3).enumerate()
            {
                assert_evaluation_outputs_match(
                    &actual.sample.evaluation,
                    &expected.sample.evaluation,
                    &format!(
                        "{fixture} threshold {representation} local4d={local_4d} {method:?} sample {sample}"
                    ),
                    if *representation == "ltd" {
                        EventWeightComparison::PhysicalResidues
                    } else {
                        EventWeightComparison::IndividualOrders
                    },
                );
            }
        }
        for methods in route_results
            .windows(2)
            .filter(|pair| pair[0].0 == pair[1].0 && pair[0].1 == pair[1].1)
        {
            for (sample, (actual, expected)) in methods[1].3.iter().zip(&methods[0].3).enumerate() {
                assert_evaluation_outputs_match(
                    &actual.sample.evaluation,
                    &expected.sample.evaluation,
                    &format!(
                        "{fixture} {} evaluator methods sample {sample}",
                        methods[0].1
                    ),
                    EventWeightComparison::IndividualOrders,
                );
            }
        }
    }
    Ok(())
}

#[test]
fn raised_iterated_threshold_components_match_cff_and_ltd() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    use gammalooprs::observables::ThresholdCountertermComponentOccurrence;

    // Reuse the generated three-loop fixture from the raised cross-section
    // round-trip test. Its middle cut has an order-two threshold on each side.
    let mut directives = "schema_version = 1\n".to_owned();
    for cut in [[4, 6], [5, 6]] {
        directives.push_str(&format!("\n[[cuts]]\nedges = {cut:?}\n"));
        for threshold in [[1, 3], [2, 3], [7, 9], [8, 9]] {
            directives.push_str(&format!(
                "\n[[cuts.thresholds]]\nedges = {threshold:?}\n\
                 [[cuts.thresholds.counterterms]]\nname = \"raised_order_two\"\n\
                 parent_lmb = [1, 4, 7]\n\
                 [cuts.thresholds.counterterms.multiplier]\nexpression = \"2\"\n"
            ));
        }
    }
    let dot = fs::read_to_string(
        gammaloop_integration_tests::workspace_root()
            .join("tests/resources/graphs/ir_safe_thresholds/triple_dotted_bubble.dot"),
    )?
    .lines()
    .map(|line| {
        if line.trim_start().starts_with("digraph ") {
            format!(
                "{line}\nthreshold_counterterms = \"{}\";\n",
                directives.replace('"', "\\\"")
            )
        } else {
            format!("{line}\n")
        }
    })
    .collect::<String>();
    let mut route_results = Vec::new();
    for (route, local_4d, representation) in [
        ("cff3d", false, RepresentationMode::Cff),
        ("cff4d", true, RepresentationMode::Cff),
        ("ltd4d", true, RepresentationMode::Ltd),
    ] {
        let state_path = get_tests_workspace_path().join(format!("iterated_threshold_{route}"));
        let mut cli = get_test_cli(None, &state_path, None, true)?;
        cli.cli_settings
            .global
            .generation
            .three_dimensional_representations = vec![representation];
        cli.cli_settings
            .global
            .generation
            .explicit_orientation_sum_only = true;
        cli.cli_settings
            .global
            .generation
            .uv
            .local_uv_cts_from_expanded_4d_integrands = local_4d;
        cli.cli_settings.sync_settings()?;
        let dot_path = state_path.join("iterated_threshold.dot");
        fs::write(&dot_path, &dot)?;
        run_commands(
            &mut cli,
            &[
                "import model assets/models/json/scalars/scalars_2p_3p.json",
                "set model mass_scalar_1=1.0",
                "set global kv global.generation.evaluator.compile=false global.generation.evaluator.store_atom=false global.generation.evaluator.summed=false global.generation.evaluator.summed_function_map=true global.generation.evaluator.iterative_orientation_optimization=false global.generation.uv.softct=false global.generation.uv.subtract_uv=false global.generation.threshold_subtraction.enable_thresholds=true global.generation.threshold_subtraction.check_esurface_at_generation=false global.generation.threshold_subtraction.skip_thresholds_that_are_cuts=false global.generation.threshold_subtraction.assume_positive_external_energies=false global.generation.tropical_subgraph_table.disable_tropical_generation=true",
                r#"set default-runtime string '
[general]
evaluator_method = "SummedFunctionMap"
enable_cache = false
generate_events = true
store_additional_weights_in_event = true
[kinematics]
e_cm = 5.0
[kinematics.externals]
type = "constant"
[kinematics.externals.data]
momenta = [[5.0, 0.0, 0.0, 0.0]]
helicities = ["summed_averaged"]
[stability]
rotation_axis = []
levels = [{ precision = "Quad", required_precision_for_re = 1e-12, required_precision_for_im = 1e-12, escalate_for_large_weight_threshold = -1.0 }]
[sampling]
graphs = "summed"
orientations = "summed"
lmb_channels = "summed"
'"#,
                &format!("import graphs {}", dot_path.display()),
                "generate",
            ],
        )?;
        let info = cli.state.get_integrand_info(None, None)?;
        let methods: &[&str] = if local_4d {
            &["SingleParametric", "SummedFunctionMap"]
        } else {
            &["SummedFunctionMap"]
        };
        for method in methods {
            cli.run_command(&format!("set process kv general.evaluator_method={method}"))?;
            let mut results = Vec::new();
            for sample_index in 0..2 {
                let point = (0..9)
                    .map(|axis| 0.12 + ((axis * 7 + sample_index * 5) % 17) as f64 * 0.043)
                    .collect_vec();
                let result = evaluate_xspace_process_with_events(
                    &mut cli,
                    &info.process_name,
                    &info.integrand_name,
                    &point,
                    &[],
                )?;
                let mut orders = std::collections::BTreeSet::new();
                let mut nonzero_iterated = false;
                for component in result
                    .sample
                    .evaluation
                    .event_groups
                    .iter()
                    .flat_map(|group| group.iter())
                    .filter_map(|event| event.additional_weights.threshold_counterterms.as_ref())
                    .flat_map(|decomposition| &decomposition.components)
                {
                    if let ThresholdCountertermComponentOccurrence::LocalUnitarity {
                        left_threshold_order: Some(left),
                        right_threshold_order: Some(right),
                        lu_cut_order: Some(lu),
                        ..
                    } = component.occurrence
                    {
                        orders.insert((left, right, lu));
                        assert!(!component.evaluation_skipped);
                        assert_eq!(component.effective_multiplier.0, 4.0);
                        nonzero_iterated |=
                            component.weighted.re.0 != 0.0 || component.weighted.im.0 != 0.0;
                    }
                }
                if representation == RepresentationMode::Cff {
                    assert_eq!(
                        orders,
                        (1..=2)
                            .cartesian_product(1..=2)
                            .cartesian_product(1..=2)
                            .map(|((left, right), lu)| (left, right, lu))
                            .collect::<std::collections::BTreeSet<(usize, usize, usize)>>()
                    );
                } else {
                    assert!(
                        !orders.is_empty(),
                        "LTD must retain the iterated physical residue"
                    );
                }
                assert!(
                    nonzero_iterated,
                    "{route} must exercise nonzero iterated subtraction"
                );
                results.push(result);
            }
            route_results.push((route, method, results));
        }
        clean_test(&state_path);
    }
    for (route, method, results) in &route_results[1..] {
        for (sample, (actual, expected)) in results.iter().zip(&route_results[0].2).enumerate() {
            assert_evaluation_outputs_match(
                &actual.sample.evaluation,
                &expected.sample.evaluation,
                &format!("raised iterated thresholds {route} {method} sample {sample}"),
                if *route == "ltd4d" {
                    EventWeightComparison::PhysicalResidues
                } else {
                    EventWeightComparison::IndividualOrders
                },
            );
        }
    }
    for methods in route_results
        .windows(2)
        .filter(|pair| pair[0].0 == pair[1].0)
    {
        for (sample, (actual, expected)) in methods[1].2.iter().zip(&methods[0].2).enumerate() {
            assert_evaluation_outputs_match(
                &actual.sample.evaluation,
                &expected.sample.evaluation,
                &format!(
                    "iterated {} evaluator methods sample {sample}",
                    methods[0].0
                ),
                EventWeightComparison::IndividualOrders,
            );
        }
    }
    Ok(())
}

/// `dgse.dot` is a hand-written graph whose external edge ids (2: incoming d,
/// 3: off-shell gluon, 7: outgoing d) are not in external half-edge order, with
/// explicit spinors u(2) and ubar(7) at fixed helicities. Importing it must
/// build each spinor from its own leg; the reference is main 227e3534's value
/// at this point (the stack regression gave -1.6869e-3 + 5.4931e-3i).
#[test]
fn dgse_imported_spinors_reproduce_reference_value() -> Result<()> {
    let mut cli = get_test_cli(
        Some("dgse.toml".into()),
        get_tests_workspace_path().join("dgse_imported_spinors_reference_value"),
        Some("dgse_imported_spinors_reference_value".to_string()),
        true,
    )?;
    let (_, value) = Inspect {
        point: vec![0.31, 0.17, 0.43, 0.26, 0.52, 0.11],
        momentum_space: false,
        ..Default::default()
    }
    .run(&mut cli)?;
    let target = Complex::new(-1.6809817166776307e-3, 3.7926314283267845e-3);
    // Each component is compared at its own scale.
    for (part, actual, expected) in [("re", value.re, target.re), ("im", value.im, target.im)] {
        assert!(
            (actual - expected).abs() <= 1e-10 * expected.abs(),
            "dgse {part}: actual={actual:e}, expected={expected:e}"
        );
    }
    Ok(())
}

#[test]
fn scalar_box_thresholds_are_independent_of_external_edge_ids() -> Result<()> {
    let state_path = get_tests_workspace_path().join("scalar_box_threshold_external_order");
    let mut cli = get_test_cli(None, state_path, None, true)?;
    run_commands(
        &mut cli,
        &[
            "import model scalars-default.json",
            "set global kv global.generation.evaluator.compile=false global.generation.threshold_subtraction.enable_thresholds=true global.generation.threshold_subtraction.check_esurface_at_generation=false",
            r#"set default-runtime string '
[kinematics]
e_cm = 4.0
[kinematics.externals]
type = "constant"
[kinematics.externals.data]
momenta = [[2.0, 0.0, 0.0, 1.0], [2.0, 0.0, 0.0, -1.0], [2.0, 1.2, 0.5, 0.3], "dependent"]
helicities = [0, 0, 0, 0]
[subtraction]
disable_threshold_subtraction = false
[sampling]
graphs = "monte_carlo"
orientations = "summed"
lmb_multichanneling = false
'"#,
        ],
    )?;
    // Keep the internal loop basis fixed so the inspect point denotes the same momentum.
    let mut inspect = |process: &str, [a, b, c, d]: [u8; 4]| -> Result<Complex<f64>> {
        let path = cli.cli_settings.state.folder.join(format!("{process}.dot"));
        fs::write(
            &path,
            format!(
                r#"digraph scalar_box {{
                    num=1; overall_factor=1; node [num=1]; ext [style=invis];
                    ext -> A:1 [particle="scalar_0" id={a}];
                    ext -> B:2 [particle="scalar_0" id={b}];
                    C:3 -> ext [particle="scalar_0" id={c}];
                    D:0 -> ext [particle="scalar_0" id={d}];
                    A -> B [particle="scalar_1" id=4 lmb_id=0];
                    B -> C [particle="scalar_1" id=5];
                    C -> D [particle="scalar_1" id=6];
                    D -> A [particle="scalar_1" id=7];
                }}"#
            ),
        )?;
        cli.run_command(&format!(
            r#"import graphs "{}" -p {process}"#,
            path.display()
        ))?;
        cli.run_command(&format!("generate existing -p {process}"))?;
        let (_, value) = Inspect {
            process: Some(ProcessRef::Unqualified(process.to_owned())),
            point: vec![0.0623, 0.0341, -0.0862],
            momentum_space: true,
            graph_id: Some(0),
            ..Default::default()
        }
        .run(&mut cli)?;
        Ok(value)
    };
    let compact = inspect("compact", [0, 1, 2, 3])?;
    let control = inspect("port_order", [1, 2, 3, 0])?;
    // At this point the box generated without threshold counterterms is -0.00017762245i.
    assert_complex_approx_eq(
        control,
        Complex::new(0.0, 0.006622086709323197),
        "port-ordered scalar box above threshold",
    );
    assert_complex_approx_eq(compact, control, "scalar box above threshold");
    clean_test(&cli.cli_settings.state.folder);
    Ok(())
}
