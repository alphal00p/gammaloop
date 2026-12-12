use feynkit_observables::ObservableBundleDefinition;
use gammaloop_api::commands::evaluate_samples;
use gammaloop_api::commands::observables::ObservableBundleRequest;
use gammaloop_integration_tests::SERIAL_TEST_LOCK;
use gammalooprs::integrands::HasIntegrand;
use gammalooprs::integrands::evaluation::{
    BatchSampleEvaluationResult, PreciseEvaluationResultOutput,
};
use gammalooprs::integrands::process::{EvaluationTarget, GaussianReferenceFunction};
use gammalooprs::observables::{EventProcessingRuntime, ObservableSnapshotBundle};
use gammalooprs::settings::runtime::StabilityLevelSetting;
use gammalooprs::utils::F;
use spenso::algebra::algebraic_traits::IsZero;
use spenso::algebra::complex::Complex;
use std::slice;
use std::{
    collections::{BTreeMap, BTreeSet},
    time::Duration,
};
use symbolica::numerical_integration::Sample;

use color_eyre::Result;
use feynkit_model::Model;
use gammaloop_api::commands::evaluate_samples::{EvaluateSamples, EvaluateSamplesPrecise};
use gammaloop_api::integrand_info::{
    IntegrandEsurfaceClassification, IntegrandKind, IntegrandThresholdStatus,
};
use gammaloop_integration_tests::{
    CLIState, clean_test, default_momentum_space_point, default_xspace_point, get_test_cli,
    get_tests_workspace_path, setup_sm_differential_lu_cli,
};
use gammalooprs::graph::edge::PossibleParticle;
use gammalooprs::graph::{Graph, LMBext};
use gammalooprs::model::VertexRuleIdGammaLoopExt;
use ndarray::{Array1, Array2};

fn is_multichannel_fixture_topology(graph: &Graph, model: &Model) -> bool {
    let vertex_classes = ["V_141", "V_134", "V_137", "V_98"];
    let mut vertex_groups = Vec::with_capacity(vertex_classes.len());
    for vertex_class in vertex_classes {
        let nodes = graph
            .underlying
            .iter_nodes()
            .filter_map(|(node, _, vertex)| {
                vertex
                    .vertex_rule
                    .is_some_and(|rule| rule.resolve(model).name == vertex_class)
                    .then_some(node)
            })
            .collect::<Vec<_>>();
        if nodes.len() != 2 {
            return false;
        }
        vertex_groups.push(nodes);
    }

    // Colored, undirected connectivity of the historical multichannel graph.
    // The swaps make this independent of native node and edge numbering.
    let mut expected_edges = vec![
        (6, 7, 11),
        (6, 7, 11),
        (0, 1, 25),
        (0, 3, 6),
        (0, 5, 6),
        (1, 2, 6),
        (1, 5, 6),
        (2, 4, 6),
        (2, 7, 22),
        (3, 4, 6),
        (3, 6, 22),
        (4, 5, 21),
    ];
    expected_edges.sort_unstable();

    for swaps in 0..(1 << vertex_groups.len()) {
        let mut node_map = BTreeMap::new();
        for (class, nodes) in vertex_groups.iter().enumerate() {
            let swap = (swaps >> class) & 1;
            node_map.insert(nodes[swap], class * 2);
            node_map.insert(nodes[1 - swap], class * 2 + 1);
        }

        let mut actual_edges = Vec::with_capacity(expected_edges.len());
        for (pair, _, edge) in graph.underlying.iter_edges() {
            if !pair.is_paired() {
                return false;
            }
            let source = pair.any_hedge();
            let sink = graph.underlying.inv(source);
            let Some(&source_node) = node_map.get(&graph.underlying.node_id(source)) else {
                return false;
            };
            let Some(&sink_node) = node_map.get(&graph.underlying.node_id(sink)) else {
                return false;
            };
            let particle = match &edge.data.particle {
                PossibleParticle::Particle(particle)
                | PossibleParticle::MassOverriddenParticle { particle, .. } => *particle,
            };
            let Ok(particle) = model.particle_by_id(particle) else {
                return false;
            };
            actual_edges.push((
                source_node.min(sink_node),
                source_node.max(sink_node),
                particle.pdg_code.abs(),
            ));
        }
        actual_edges.sort_unstable();
        if actual_edges == expected_edges {
            return true;
        }
    }

    false
}

fn observable_accumulator(cli: &mut CLIState) -> Result<EventProcessingRuntime> {
    let (process_id, name) = cli.state.find_integrand_ref(None, None)?;
    Ok(cli
        .state
        .process_list
        .get_integrand_mut(process_id, &name)?
        .new_observable_accumulator()?)
}

fn accumulate_results(
    cli: &mut CLIState,
    results: &BatchSampleEvaluationResult,
) -> Result<ObservableSnapshotBundle> {
    let (process_id, name) = cli.state.find_integrand_ref(None, None)?;
    let integrand = cli
        .state
        .process_list
        .get_integrand_mut(process_id, &name)?;
    assert!(
        integrand
            .observable_snapshot_bundle()?
            .is_none_or(|bundle| {
                bundle
                    .histograms
                    .values()
                    .all(|histogram| histogram.sample_count == 0)
            }),
        "evaluation must not commit observable statistics"
    );
    let mut accumulator = observable_accumulator(cli)?;
    for sample in &results.samples {
        accumulator.accumulate_sample(
            &sample.evaluation.event_groups,
            &sample.evaluation.integrator_weight,
        )?;
    }
    Ok(accumulator.snapshot_bundle()?)
}

fn configure_jet_quantities(cli: &mut CLIState) -> Result<()> {
    configure_jet_quantities_with_clustered_pdgs(cli, None)
}

fn configure_jet_quantities_with_clustered_pdgs(
    cli: &mut CLIState,
    clustered_pdgs: Option<&str>,
) -> Result<()> {
    let clustered_pdgs = clustered_pdgs
        .map(|clustered_pdgs| format!("clustered_pdgs = {clustered_pdgs}\n"))
        .unwrap_or_default();
    cli.run_command(&format!(
        r#"set process string '
[quantities.leading_jet_pt]
type = "jet"
quantity = "PT"
dR = 0.4
{clustered_pdgs}

[quantities.jet_count]
type = "jet"
computation = "count"
dR = 0.4
{clustered_pdgs}
'"#,
    ))
}

fn add_jet_observables(cli: &mut CLIState) -> Result<()> {
    cli.run_command(
        r#"set process string '
[observables.leading_jet_pt_hist]
quantity = "leading_jet_pt"
entry_selection = "leading_only"
x_min = 0.0
x_max = 1000.0
n_bins = 8

[observables.jet_count_hist]
quantity = "jet_count"
entry_selection = "all"
kind = "discrete"
domain = { type = "explicit_range", min = 0, max = 5 }
'"#,
    )
}

fn add_leading_jet_selector(cli: &mut CLIState, min: f64) -> Result<()> {
    cli.run_command(&format!(
        "set process string '\n[selectors.leading_jet_pt_cut]\nquantity = \"leading_jet_pt\"\nselector = \"value_range\"\nentry_selection = \"leading_only\"\nmin = {min}\n'"
    ))
}

fn update_leading_jet_selector(cli: &mut CLIState, min: f64) -> Result<()> {
    cli.run_command(&format!(
        "set process kv selectors.leading_jet_pt_cut.min={min}"
    ))
}

fn evaluate_x_samples(
    cli: &mut CLIState,
    points: &[Vec<f64>],
) -> Result<gammalooprs::integrands::evaluation::BatchSampleEvaluationResult> {
    evaluate_x_samples_with_weights(cli, points, None)
}

fn evaluate_x_samples_with_weights(
    cli: &mut CLIState,
    points: &[Vec<f64>],
    integrator_weights: Option<&[f64]>,
) -> Result<gammalooprs::integrands::evaluation::BatchSampleEvaluationResult> {
    evaluate_x_samples_with_weights_and_discrete_dims(cli, points, integrator_weights, None)
}

fn evaluate_x_samples_with_discrete_dims(
    cli: &mut CLIState,
    points: &[Vec<f64>],
    discrete_dims: &[Vec<usize>],
) -> Result<gammalooprs::integrands::evaluation::BatchSampleEvaluationResult> {
    evaluate_x_samples_with_weights_and_discrete_dims(cli, points, None, Some(discrete_dims))
}

fn evaluate_x_samples_with_weights_and_discrete_dims(
    cli: &mut CLIState,
    points: &[Vec<f64>],
    integrator_weights: Option<&[f64]>,
    discrete_dims: Option<&[Vec<usize>]>,
) -> Result<gammalooprs::integrands::evaluation::BatchSampleEvaluationResult> {
    let ncols = points.first().map(Vec::len).unwrap_or(0);
    let flat = points
        .iter()
        .flat_map(|point| point.iter().copied())
        .collect::<Vec<_>>();
    let array = Array2::from_shape_vec((points.len(), ncols), flat)?;
    let integrator_weights = integrator_weights.map(|weights| Array1::from_vec(weights.to_vec()));
    let discrete_dims = discrete_dims
        .map(|dims| {
            let ncols = dims.first().map(Vec::len).unwrap_or(0);
            let flat = dims
                .iter()
                .flat_map(|dim| dim.iter().copied())
                .collect::<Vec<_>>();
            Array2::from_shape_vec((dims.len(), ncols), flat)
        })
        .transpose()?;
    EvaluateSamples {
        process_id: None,
        integrand_name: None,
        use_arb_prec: false,
        minimal_output: false,
        return_generated_events: None,
        momentum_space: false,
        points: array.view(),
        integrator_weights: integrator_weights.as_ref().map(|weights| weights.view()),
        discrete_dims: discrete_dims.as_ref().map(|dims| dims.view()),
        graph_names: None,
        orientations: None,
    }
    .run(&mut cli.state)
}

fn evaluate_momentum_sample(
    cli: &mut CLIState,
    point: &[f64],
) -> Result<gammalooprs::integrands::evaluation::SingleSampleEvaluationResult> {
    evaluate_momentum_sample_with_weight(cli, point, None)
}

fn evaluate_momentum_sample_with_weight(
    cli: &mut CLIState,
    point: &[f64],
    integrator_weight: Option<f64>,
) -> Result<gammalooprs::integrands::evaluation::SingleSampleEvaluationResult> {
    let array = Array2::from_shape_vec((1, point.len()), point.to_vec())?;
    let integrator_weights = integrator_weight.map(|weight| Array1::from_vec(vec![weight]));
    let results = EvaluateSamples {
        process_id: None,
        integrand_name: None,
        use_arb_prec: false,
        minimal_output: false,
        return_generated_events: None,
        momentum_space: true,
        points: array.view(),
        integrator_weights: integrator_weights.as_ref().map(|weights| weights.view()),
        discrete_dims: None,
        graph_names: None,
        orientations: None,
    }
    .run(&mut cli.state)?;
    let mut samples = results.samples;
    Ok(
        gammalooprs::integrands::evaluation::SingleSampleEvaluationResult {
            sample: samples.remove(0),
        },
    )
}

fn evaluate_x_samples_minimal(
    cli: &mut CLIState,
    points: &[Vec<f64>],
) -> Result<gammalooprs::integrands::evaluation::BatchSampleEvaluationResult> {
    let ncols = points.first().map(Vec::len).unwrap_or(0);
    let flat = points
        .iter()
        .flat_map(|point| point.iter().copied())
        .collect::<Vec<_>>();
    let array = Array2::from_shape_vec((points.len(), ncols), flat)?;
    EvaluateSamples {
        process_id: None,
        integrand_name: None,
        use_arb_prec: false,
        minimal_output: true,
        return_generated_events: None,
        momentum_space: false,
        points: array.view(),
        integrator_weights: None,
        discrete_dims: None,
        graph_names: None,
        orientations: None,
    }
    .run(&mut cli.state)
}

fn evaluate_x_samples_precise(
    cli: &mut CLIState,
    points: &[Vec<f64>],
) -> Result<gammalooprs::integrands::evaluation::PreciseBatchSampleEvaluationResult> {
    let ncols = points.first().map(Vec::len).unwrap_or(0);
    let flat = points
        .iter()
        .flat_map(|point| point.iter().copied())
        .collect::<Vec<_>>();
    let array = Array2::from_shape_vec((points.len(), ncols), flat)?;
    EvaluateSamplesPrecise {
        process_id: None,
        integrand_name: None,
        use_arb_prec: true,
        minimal_output: false,
        return_generated_events: None,
        momentum_space: false,
        points: array.view(),
        integrator_weights: None,
        discrete_dims: None,
        graph_names: None,
        orientations: None,
    }
    .run(&mut cli.state)
}

fn assert_complex_scaled(
    scaled: &spenso::algebra::complex::Complex<gammalooprs::utils::F<f64>>,
    baseline: &spenso::algebra::complex::Complex<gammalooprs::utils::F<f64>>,
    factor: f64,
) {
    let expected_re = baseline.re.0 * factor;
    let expected_im = baseline.im.0 * factor;
    let re_scale = expected_re.abs().max(1.0);
    let im_scale = expected_im.abs().max(1.0);
    assert!(
        (scaled.re.0 - expected_re).abs() <= 1.0e-12 * re_scale,
        "real part mismatch: got {}, expected {}",
        scaled.re.0,
        expected_re
    );
    assert!(
        (scaled.im.0 - expected_im).abs() <= 1.0e-12 * im_scale,
        "imaginary part mismatch: got {}, expected {}",
        scaled.im.0,
        expected_im
    );
}

fn histogram_total_sum_weights(histogram: &gammalooprs::observables::HistogramSnapshot) -> f64 {
    histogram
        .bins
        .iter()
        .map(|bin| bin.sum_weights)
        .sum::<f64>()
        + histogram.underflow_bin.sum_weights
        + histogram.overflow_bin.sum_weights
}

fn metadata(
    result: &gammalooprs::integrands::evaluation::SampleEvaluationResult,
) -> &gammalooprs::integrands::evaluation::EvaluationMetaData {
    result
        .evaluation
        .evaluation_metadata
        .as_ref()
        .expect("full evaluate_sample(s) output should include evaluation metadata")
}

fn some_additional_weights_are_present(
    result: &gammalooprs::integrands::evaluation::SampleEvaluationResult,
) -> bool {
    result
        .evaluation
        .event_groups
        .iter()
        .flat_map(|group| group.iter())
        .any(|event| !event.additional_weights.weights.is_empty())
}

fn momentum_signature(
    momentum: &gammalooprs::momentum::FourMomentum<gammalooprs::utils::F<f64>>,
) -> String {
    format!(
        "{:.17e},{:.17e},{:.17e},{:.17e}",
        momentum.temporal.value.0,
        momentum.spatial.px.0,
        momentum.spatial.py.0,
        momentum.spatial.pz.0
    )
}

fn event_signature(event: &gammalooprs::observables::Event) -> String {
    let incoming = event
        .kinematic_configuration
        .0
        .iter()
        .map(momentum_signature)
        .collect::<Vec<_>>()
        .join("|");
    let outgoing = event
        .kinematic_configuration
        .1
        .iter()
        .map(momentum_signature)
        .collect::<Vec<_>>()
        .join("|");
    let lmb_channel = event
        .cut_info
        .sampling_channel_edge_ids
        .as_ref()
        .map(|edge_ids| {
            edge_ids
                .iter()
                .map(|edge_id| edge_id.to_string())
                .collect::<Vec<_>>()
                .join(",")
        })
        .unwrap_or_else(|| "none".to_string());

    format!(
        "graph={} cut={} lmb={} weight={:.17e},{:.17e} in={} out={}",
        event.cut_info.graph_id,
        event.cut_info.cut_id,
        lmb_channel,
        event.weight.re.0,
        event.weight.im.0,
        incoming,
        outgoing
    )
}

fn event_multiset(events: impl IntoIterator<Item = String>) -> BTreeMap<String, usize> {
    let mut counts = BTreeMap::new();
    for event in events {
        *counts.entry(event).or_insert(0) += 1;
    }
    counts
}

#[test]
fn lu_rust_get_integrand_info_reports_groups_orientations_lmbs_and_cuts() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let cli = setup_sm_differential_lu_cli("lu_rust_get_integrand_info")?;
    let (process_id, integrand_name) = cli.state.find_integrand_ref(None, None)?;
    let info = cli.state.get_integrand_info(None, None)?;
    let process = &cli.state.process_list.processes[process_id];

    assert_eq!(info.process_id, process.definition.process_id);
    assert_eq!(info.process_name, process.definition.folder_name);
    assert_eq!(info.integrand_name, integrand_name);
    assert_eq!(info.kind, IntegrandKind::CrossSection);
    assert_eq!(info.graph_group_count, info.graph_groups.len());
    assert!(info.graph_count >= info.graph_group_count);
    assert!(info.record_size_bytes > 0);

    for group in &info.graph_groups {
        let master_graph_id = group
            .graphs
            .iter()
            .find(|graph| graph.is_master)
            .expect("expected one cross-section master graph")
            .graph_id;
        assert_eq!(
            group.graphs.iter().filter(|graph| graph.is_master).count(),
            1
        );
        assert!(!group.graphs.is_empty());

        assert!(!group.orientation_edge_ids.is_empty());

        for (expected_id, orientation) in group.orientations.iter().enumerate() {
            assert_eq!(orientation.orientation_id, expected_id);
            assert_eq!(
                orientation.signature.len(),
                group.orientation_edge_ids.len()
            );
            assert!(
                orientation
                    .signature
                    .iter()
                    .all(|sign| matches!(*sign, -1..=1))
            );
        }

        let mut seen_channel_ids = std::collections::BTreeSet::new();
        for (expected_id, basis) in group.loop_momentum_bases.iter().enumerate() {
            assert_eq!(basis.basis_id, expected_id);
            assert!(!basis.edge_ids.is_empty());
            if let Some(channel_id) = basis.channel_id {
                assert!(seen_channel_ids.insert(channel_id));
            }
        }
        assert_eq!(
            group
                .loop_momentum_bases
                .iter()
                .filter(|basis| basis.matches_generation_basis)
                .count(),
            1
        );

        for (expected_id, cut) in group.cuts.iter().enumerate() {
            assert_eq!(cut.cut_id, expected_id);
            assert!(!cut.edge_ids.is_empty());
            assert!(cut.raising_power >= 1);

            for threshold in cut
                .left_thresholds
                .iter()
                .chain(cut.right_thresholds.iter())
            {
                assert!(
                    group
                        .threshold_esurface_ids
                        .contains(&threshold.esurface_id)
                );
                if threshold.invariant_bound_is_applicable {
                    assert!(!threshold.cut_boundary_edge_ids.is_empty());
                    assert!(!threshold.threshold_boundary_edge_ids.is_empty());
                }
            }
        }

        assert_eq!(
            group.threshold_esurface_ids,
            group
                .threshold_esurfaces
                .iter()
                .map(|threshold| threshold.esurface_id)
                .collect::<Vec<_>>()
        );
        assert_eq!(
            group
                .threshold_esurface_ids
                .iter()
                .collect::<std::collections::BTreeSet<_>>()
                .len(),
            group.threshold_esurface_ids.len(),
            "threshold IDs must uniquely identify the exported thresholds"
        );
        for threshold in &group.threshold_esurfaces {
            assert_eq!(threshold.representative_graph_id, master_graph_id);
            assert_eq!(threshold.classification, None);
            for active_cut in &threshold.active_cuts {
                let cut = &group.cuts[active_cut.cut_id];
                let matching_statuses = cut
                    .left_thresholds
                    .iter()
                    .chain(cut.right_thresholds.iter())
                    .filter(|candidate| candidate.esurface_id == threshold.esurface_id)
                    .map(|candidate| candidate.status)
                    .collect::<Vec<_>>();
                assert!(matching_statuses.iter().any(|status| matches!(
                    status,
                    IntegrandThresholdStatus::CanBecomePinched
                        | IntegrandThresholdStatus::PotentiallyExisting
                )));
                assert_eq!(
                    active_cut.can_become_pinched,
                    matching_statuses.contains(&IntegrandThresholdStatus::CanBecomePinched)
                );
            }
        }
    }

    Ok(())
}

#[test]
fn skip_thresholds_that_are_cuts_excludes_every_physical_cut_association() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let cli = get_test_cli(
        Some("test_epem_tth_inspect_nlo_gl18.toml".into()),
        get_tests_workspace_path()
            .join("skip_thresholds_that_are_cuts_excludes_every_physical_cut_association"),
        None,
        true,
    )?;
    let info = cli.state.get_integrand_info(None, None)?;
    assert!(!info.graph_groups.is_empty());

    for group in &info.graph_groups {
        let physical_cut_edge_sets = group
            .cuts
            .iter()
            .map(|cut| cut.edge_ids.iter().copied().collect::<BTreeSet<_>>())
            .collect::<Vec<_>>();
        let physical_cut_esurface_ids = group
            .threshold_esurfaces
            .iter()
            .filter(|esurface| {
                let edge_set = esurface.edge_ids.iter().copied().collect::<BTreeSet<_>>();
                physical_cut_edge_sets.contains(&edge_set)
            })
            .map(|esurface| esurface.esurface_id)
            .collect::<BTreeSet<_>>();

        assert!(
            !physical_cut_esurface_ids.is_empty(),
            "the regression fixture must retain topology-discovered E-surfaces that coincide with physical cuts"
        );
        for cut in &group.cuts {
            for threshold in cut
                .left_thresholds
                .iter()
                .chain(cut.right_thresholds.iter())
            {
                assert!(
                    !physical_cut_esurface_ids.contains(&threshold.esurface_id),
                    "physical-cut E-surface {} was generated as a threshold CT association for cut {}",
                    threshold.esurface_id,
                    cut.cut_id,
                );
            }
        }
    }

    clean_test(&cli.cli_settings.state.folder);
    Ok(())
}

#[test]
fn gl20_multichannel_local_inspect_event_snapshot() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let test_name = "gl20_multichannel_local_inspect_event_snapshot";
    let mut cli = get_test_cli(
        Some("test_epem_tth_multichannel_gl20.toml".into()),
        get_tests_workspace_path().join(test_name),
        Some(test_name.to_string()),
        true,
    )?;

    // Select the historical multichannel topology by interaction names,
    // particle content, and colored connectivity rather than a GL number.
    let selected_master = {
        let process = cli
            .state
            .process_list
            .processes
            .iter()
            .find(|process| process.definition.folder_name == "epem_a_tth")
            .expect("the ttH process should have been generated");
        let cross_section = match &process.collection {
            gammalooprs::processes::ProcessCollection::CrossSections(cross_sections) => {
                cross_sections
                    .get("NLO")
                    .expect("the NLO cross section should have been generated")
            }
            gammalooprs::processes::ProcessCollection::Amplitudes(_) => {
                panic!("the ttH fixture must be a cross section")
            }
        };
        let candidates = cross_section
            .supergraphs
            .iter()
            .filter_map(|supergraph| {
                let graph = &supergraph.graph;
                (is_multichannel_fixture_topology(graph, &cli.state.model)
                    && graph.loop_momentum_basis.loop_edges.len() == 3
                    && graph.underlying.generate_loop_momentum_bases().len() == 255
                    && supergraph.cuts.len() == 4)
                    .then(|| graph.name.clone())
            })
            .collect::<Vec<_>>();
        assert_eq!(
            candidates.len(),
            1,
            "the colored multichannel topology must have a unique native master"
        );
        candidates.into_iter().next().unwrap()
    };
    cli.run_command(&format!(
        "select -p epem_a_tth -i NLO --with-graph-names {selected_master}"
    ))?;
    cli.run_command("generate existing -p epem_a_tth -i NLO")?;

    let info = cli.state.get_integrand_info(None, None)?;
    assert_eq!(info.graph_groups.len(), 1);
    let group = &info.graph_groups[0];
    assert_eq!(
        group
            .graphs
            .iter()
            .find(|graph| graph.is_master)
            .map(|graph| graph.name.as_str()),
        Some(selected_master.as_str()),
    );
    let native_channel_bases = group
        .loop_momentum_bases
        .iter()
        .filter(|basis| basis.channel_id.is_some())
        .map(|basis| basis.edge_ids.clone())
        .collect::<BTreeSet<_>>();
    assert_eq!(native_channel_bases.len(), 4);

    // The event oracle owns a directed edge and loop frame. Native grouping
    // can choose the reversed closed-fermion-loop representative, whose local
    // absorptive contributions differ at this fixed point. Retain the native
    // topology and channel checks above, then evaluate the original frame.
    cli.run_command("remove processes")?;
    cli.run_command(
        "import graphs tests/resources/graphs/epem_tth_gl20_reference.dot --process-spec 'e+ e- > t t~ h | e+ e- g t t~ h ghG ghG~ a QCD^2==2 QED^2==6 [{{3}} QCD=1]' -p epem_a_tth -i NLO",
    )?;
    cli.run_command("generate existing -p epem_a_tth -i NLO")?;
    let info = cli.state.get_integrand_info(None, None)?;
    assert_eq!(info.graph_groups.len(), 1);
    let group = &info.graph_groups[0];
    assert_eq!(
        group
            .graphs
            .iter()
            .find(|graph| graph.is_master)
            .map(|graph| graph.name.as_str()),
        Some("GL38"),
    );
    let active_channel_bases = group
        .loop_momentum_bases
        .iter()
        .filter(|basis| basis.channel_id.is_some())
        .map(|basis| basis.edge_ids.clone())
        .collect::<BTreeSet<_>>();
    assert_eq!(active_channel_bases.len(), 4);

    // This is the former GL20 high-weight point, now on the same topology labeled GL38.
    // The edge relabeling preserves all directed momenta. It exercises every summed LMB channel and all
    // generated cuts while remaining finite after physical Cutkosky surfaces are excluded from
    // threshold subtraction.
    let point = vec![
        0.16580369091616945,
        0.526_257_890_741_737_3,
        0.13405592891503063,
        0.42630767453517626,
        0.483_232_064_156_230_6,
        0.28439282574429803,
        0.033_834_598_952_534_74,
        0.984_751_664_239_553_8,
        0.722_895_411_958_026_5,
    ];
    let mut results = evaluate_x_samples_with_discrete_dims(
        &mut cli,
        std::slice::from_ref(&point),
        &[vec![group.group_id]],
    )?;
    let result = results.samples.remove(0);
    let evaluation = &result.evaluation;
    let metadata = evaluation
        .evaluation_metadata
        .as_ref()
        .expect("local inspect snapshot must retain evaluation metadata");

    let mut represented_channels = BTreeSet::new();
    let event_groups = evaluation
        .event_groups
        .iter()
        .enumerate()
        .map(|(event_group_index, event_group)| {
            event_group
                .iter()
                .enumerate()
                .map(|(event_index, event)| {
                    let channel_edges = event
                        .cut_info
                        .sampling_channel_edge_ids
                        .as_ref()
                        .expect("summed LMB events must carry their effective channel basis")
                        .iter()
                        .copied()
                        .collect::<Vec<_>>();
                    represented_channels.insert(channel_edges);

                    let additional_weights = event
                        .additional_weights
                        .weights
                        .iter()
                        .map(|(key, value)| (key.to_string(), serde_json::json!(value)))
                        .collect::<serde_json::Map<_, _>>();

                    serde_json::json!({
                        "event_group_index": event_group_index,
                        "event_index": event_index,
                        "cut_info": &event.cut_info,
                        "incoming_momenta": &event.kinematic_configuration.0,
                        "outgoing_momenta": &event.kinematic_configuration.1,
                        "weight": &event.weight,
                        "additional_weights": additional_weights,
                    })
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();

    assert_eq!(
        represented_channels, active_channel_bases,
        "the snapshot must include events from every active reference-frame LMB channel"
    );
    assert_eq!(
        metadata.generated_event_count,
        metadata.accepted_event_count
    );
    assert_eq!(
        metadata.generated_event_count,
        event_groups.iter().map(Vec::len).sum::<usize>(),
    );
    assert!(!metadata.is_nan);

    let mut snapshot = serde_json::json!({
        "process": info.process_name,
        "integrand": info.integrand_name,
        "graph": "GL38",
        "point": point,
        "integrand_result": evaluation.integrand_result,
        "parameterization_jacobian": evaluation.parameterization_jacobian,
        "integrator_weight": evaluation.integrator_weight,
        "metadata": {
            "generated_event_count": metadata.generated_event_count,
            "accepted_event_count": metadata.accepted_event_count,
            "is_nan": metadata.is_nan,
        },
        "event_groups": event_groups,
    });
    // The public x-space result includes its sampling Jacobian; event weights are
    // also complete. This reference uses the common-point OSE partition and the
    // per-surface SOCP constraints. Their redundant cones shift approximate centers
    // slightly; main and this route agree below 3e-12 with identical forced centers.
    // Retain signed absorptive weights: the corrected left/right threshold prescription
    // flips cut 2 imaginary parts while the three-loop graph normalization stays fixed.
    // Edge relabeling can change CFF discovery and event enumeration; physical cut IDs
    // and every numerical event payload retain their meaning. Compare the saved
    // payload by channel basis and cut, allowing enumeration and roundoff to vary.
    let mut expected: serde_json::Value = serde_json::from_str(
        include_str!("snapshots/test_evaluation_api__gl20_multichannel_local_inspect_events.snap")
            .splitn(3, "---\n")
            .nth(2)
            .expect("the reference snapshot must contain a JSON payload"),
    )?;
    for payload in [&mut snapshot, &mut expected] {
        for group in payload["event_groups"].as_array_mut().unwrap() {
            let events = group.as_array_mut().unwrap();
            for event in events.iter_mut() {
                let event = event.as_object_mut().unwrap();
                event.remove("event_index");
                event.remove("event_group_index");
                event["cut_info"]
                    .as_object_mut()
                    .unwrap()
                    .remove("sampling_channel_id");
            }
            events.sort_by_cached_key(|event| {
                (
                    event["cut_info"]["sampling_channel_edge_ids"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .map(|edge| edge.as_u64().unwrap())
                        .collect::<Vec<_>>(),
                    event["cut_info"]["cut_id"].as_u64().unwrap(),
                )
            });
        }
    }
    let mut remaining = vec![(&snapshot, &expected, String::from("event snapshot"))];
    while let Some((actual, expected, context)) = remaining.pop() {
        match (actual, expected) {
            (serde_json::Value::Object(actual), serde_json::Value::Object(expected)) => {
                assert!(
                    actual.keys().eq(expected.keys()),
                    "{context}: fields differ"
                );
                if actual.len() == 2 && actual.contains_key("re") && actual.contains_key("im") {
                    let actual_re = actual["re"].as_f64().unwrap();
                    let actual_im = actual["im"].as_f64().unwrap();
                    let expected_re = expected["re"].as_f64().unwrap();
                    let expected_im = expected["im"].as_f64().unwrap();
                    let distance = (actual_re - expected_re).hypot(actual_im - expected_im);
                    let scale = actual_re
                        .hypot(actual_im)
                        .max(expected_re.hypot(expected_im));
                    // A residual component is judged at the complete complex scale;
                    // an absorptive sign reversal must still fail this comparison.
                    assert!(
                        actual_re.is_finite()
                            && actual_im.is_finite()
                            && expected_re.is_finite()
                            && expected_im.is_finite()
                            && distance <= 1.0e-10 * scale,
                        "{context}: actual={actual:?}, expected={expected:?}",
                    );
                } else {
                    remaining.extend(
                        actual.iter().map(|(key, value)| {
                            (value, &expected[key], format!("{context}.{key}"))
                        }),
                    );
                }
            }
            (serde_json::Value::Array(actual), serde_json::Value::Array(expected)) => {
                assert_eq!(actual.len(), expected.len(), "{context}: length differs");
                remaining.extend(
                    actual
                        .iter()
                        .zip(expected)
                        .enumerate()
                        .map(|(index, (a, e))| (a, e, format!("{context}[{index}]"))),
                );
            }
            (serde_json::Value::Number(actual), serde_json::Value::Number(expected))
                if actual.is_f64() || expected.is_f64() =>
            {
                let actual = actual.as_f64().unwrap();
                let expected = expected.as_f64().unwrap();
                assert!(
                    actual.is_finite()
                        && expected.is_finite()
                        && (actual - expected).abs()
                            <= 1.0e-10 * actual.abs().max(expected.abs()).max(1.0),
                    "{context}: actual={actual}, expected={expected}",
                );
            }
            _ => assert_eq!(actual, expected, "{context}"),
        }
    }

    clean_test(&cli.cli_settings.state.folder);
    Ok(())
}

#[test]
fn lu_rust_generated_events_follow_graph_grouping_and_cut_ids() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let mut cli = setup_sm_differential_lu_cli("lu_rust_generated_event_grouping")?;
    cli.run_command(
        "set process kv general.generate_events=true general.store_additional_weights_in_event=true",
    )?;

    let point = default_xspace_point(&cli)?;
    let mut results = evaluate_x_samples(&mut cli, std::slice::from_ref(&point))?;
    let result = results.samples.remove(0);
    let event_groups = &result.evaluation.event_groups;

    assert_eq!(metadata(&result).generated_event_count, 3);
    assert_eq!(metadata(&result).accepted_event_count, 3);
    let mut group_sizes = event_groups
        .iter()
        .map(|event_group| event_group.0.len())
        .collect::<Vec<_>>();
    group_sizes.sort_unstable();
    assert_eq!(group_sizes, vec![1, 2]);

    let events = event_groups
        .iter()
        .flat_map(|event_group| event_group.0.iter())
        .collect::<Vec<_>>();
    let mut graph_ids = BTreeSet::new();
    for event_group in event_groups.iter() {
        let graph_id = event_group
            .0
            .first()
            .expect("generated event groups must not be empty")
            .cut_info
            .graph_id;
        graph_ids.insert(graph_id);
        let cut_ids = event_group
            .0
            .iter()
            .map(|event| {
                assert_eq!(event.cut_info.graph_id, graph_id);
                event.cut_info.cut_id
            })
            .collect::<BTreeSet<_>>();
        assert_eq!(cut_ids, BTreeSet::from_iter(0..event_group.0.len()));
    }
    assert_eq!(graph_ids, BTreeSet::from([0, 1]));
    for event in events {
        assert_eq!(
            event
                .cut_info
                .particle_pdgs
                .0
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![-11, 11]
        );
    }
    let formatted = result.to_string();
    assert!(formatted.contains("Kinematics"));
    assert!(formatted.contains("PDG"));
    assert!(formatted.contains("state"));
    assert!(!formatted.contains("incoming PDGs"));
    assert!(formatted.contains("Stability results"));

    Ok(())
}

#[test]
fn lu_rust_out_of_range_samples_are_zero_without_events() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    let mut cli = setup_sm_differential_lu_cli("lu_rust_out_of_range_samples")?;
    configure_jet_quantities(&mut cli)?;
    add_jet_observables(&mut cli)?;
    cli.run_command(
        "set process kv general.generate_events=true stability.escalate_if_exact_zero=true",
    )?;
    let point = default_xspace_point(&cli)?;
    let baseline =
        evaluate_x_samples_with_weights(&mut cli, slice::from_ref(&point), Some(&[3.0]))?;
    let mut points = vec![point.clone()];
    for coordinate_index in 0..point.len() {
        for value in [-1.0, -0.0, 0.0, 1.0, 2.0] {
            let mut outside = point.clone();
            outside[coordinate_index] = value;
            points.push(outside);
        }
    }
    points.push(point.clone());
    let weights = vec![3.0; points.len()];
    let results = evaluate_x_samples_with_weights(&mut cli, &points, Some(&weights))?;
    assert_eq!(results.samples.len(), points.len());
    for (index, sample) in results.samples.iter().enumerate() {
        assert_eq!(sample.evaluation.integrator_weight, F(3.0));
        if index == 0 || index == points.len() - 1 {
            assert_eq!(
                sample.evaluation.integrand_result,
                baseline.samples[0].evaluation.integrand_result
            );
            assert!(!sample.evaluation.event_groups.is_empty());
        } else {
            assert_eq!(sample.evaluation.integrand_result, Complex::new_zero());
            assert_eq!(
                sample.evaluation.absolute_integrand_result,
                Some(Complex::new_zero())
            );
            assert_eq!(sample.evaluation.parameterization_jacobian, Some(F(1.0)));
            assert!(sample.evaluation.event_groups.is_empty());
            let metadata = metadata(sample);
            assert!(!metadata.is_nan);
            assert!(metadata.stability_results.is_empty());
            assert_eq!(metadata.parameterization_time, Duration::ZERO);
            assert_eq!(metadata.integrand_evaluation_time, Duration::ZERO);
            assert_eq!(metadata.event_processing_time, Duration::ZERO);
            assert_eq!(metadata.generated_event_count, 0);
            assert_eq!(metadata.accepted_event_count, 0);
        }
    }
    let observables = accumulate_results(&mut cli, &results)?;
    let baseline_observables = accumulate_results(&mut cli, &baseline)?;
    for (name, histogram) in &observables.histograms {
        assert_eq!(histogram.sample_count, points.len());
        let expected = 2.0 * histogram_total_sum_weights(&baseline_observables.histograms[name]);
        let actual = histogram_total_sum_weights(histogram);
        assert!((actual - expected).abs() <= 1.0e-12 * expected.abs().max(1.0));
    }

    let array = Array2::from_shape_vec((1, point.len()), points[1].clone())?;
    let request = EvaluateSamples {
        process_id: None,
        integrand_name: None,
        use_arb_prec: false,
        minimal_output: false,
        return_generated_events: None,
        momentum_space: false,
        points: array.view(),
        integrator_weights: None,
        discrete_dims: None,
        graph_names: None,
        orientations: None,
    };
    let single = evaluate_samples::evaluate_sample(&mut cli.state, &request)?;
    assert_eq!(
        single.sample.evaluation.integrand_result,
        Complex::new_zero()
    );
    assert_eq!(
        single.sample.evaluation.absolute_integrand_result,
        Some(Complex::new_zero())
    );
    let precise = evaluate_x_samples_precise(&mut cli, &points[1..3])?;
    assert_eq!(precise.samples.len(), 2);
    for sample in precise.samples {
        let PreciseEvaluationResultOutput::Arb(result) = sample.evaluation else {
            panic!("forced Arb zero must preserve the precision contract");
        };
        assert!(result.integrand_result.is_zero());
        assert_eq!(
            result.absolute_integrand_result.as_ref(),
            Some(&result.integrand_result)
        );
        assert!(result.event_groups.is_empty());
        assert!(
            result
                .evaluation_metadata
                .unwrap()
                .stability_results
                .is_empty()
        );
    }
    for value in [f64::NAN, f64::NEG_INFINITY, f64::INFINITY] {
        for coordinate_index in [0, point.len() - 1] {
            let mut invalid = points[1].clone();
            invalid[coordinate_index] = value;
            let error = evaluate_x_samples(&mut cli, slice::from_ref(&invalid)).unwrap_err();
            assert!(error.to_string().contains("must be finite"));
            let mixed = [points[1].clone(), point.clone(), invalid];
            assert!(evaluate_x_samples(&mut cli, &mixed).is_err());
            assert!(evaluate_x_samples_precise(&mut cli, &mixed).is_err());
            let invalid_points = Array2::from_shape_vec(
                (mixed.len(), point.len()),
                mixed.into_iter().flatten().collect(),
            )?;
            let invalid_request = EvaluateSamples {
                points: invalid_points.view(),
                ..request.clone()
            };
            assert!(invalid_request.run_observables(&mut cli.state).is_err());
        }
    }
    let reference = GaussianReferenceFunction::centered(1.0, point.len() / 3)?;
    let (process_id, name) = cli.state.find_integrand_ref(None, None)?;
    let model = cli.state.resolve_model_for_integrand(process_id, &name)?;
    let integrand = cli
        .state
        .process_list
        .get_integrand_mut(process_id, &name)?;
    integrand.get_mut_settings().stability.levels = vec![StabilityLevelSetting::default_quad()];
    integrand.warm_up(&model)?;
    let outside = Sample::Continuous(F(3.0), points[1].iter().copied().map(F).collect());
    let precise =
        integrand.evaluate_sample_precise(&outside, &model, F(3.0), false, Complex::new_zero())?;
    let PreciseEvaluationResultOutput::Quad(result) = precise.into_output(false) else {
        panic!("zero must preserve the configured Quad precision");
    };
    assert!(result.integrand_result.is_zero());
    assert_eq!(
        result.absolute_integrand_result.as_ref(),
        Some(&result.integrand_result)
    );
    let single =
        integrand.evaluate_sample(&outside, &model, F(3.0), 1, false, Complex::new_zero())?;
    assert_eq!(single.integrand_result, Complex::new_zero());
    let report =
        integrand.evaluate_reference_coordinates(&points[1..points.len() - 1], &reference)?;
    assert_eq!(report.finite_sample_count, points.len() - 2);
    assert_eq!(report.normalization, 0.0);
    assert_eq!(report.second_moment, 0.0);
    for value in [f64::NAN, f64::NEG_INFINITY, f64::INFINITY] {
        let mut invalid = points[1].clone();
        invalid[point.len() - 1] = value;
        assert!(
            integrand
                .evaluate_reference_coordinates(slice::from_ref(&invalid), &reference)
                .is_err()
        );
        assert!(
            integrand
                .evaluate_reference_discrete_coordinates(&[], slice::from_ref(&invalid), &reference)
                .is_err()
        );
    }
    let reference_batch = integrand.evaluate_samples_raw(
        EvaluationTarget::Reference(&reference),
        slice::from_ref(&outside),
        1,
        false,
        false,
        Complex::new_zero(),
    )?;
    assert_eq!(
        reference_batch.samples[0].integrand_result,
        Complex::new_zero()
    );
    assert_eq!(
        reference_batch.samples[0].absolute_integrand_result,
        Some(Complex::new_zero())
    );
    let unexpected_discrete = Sample::Discrete(F(3.0), 0, Some(Box::new(outside)));
    assert!(
        integrand
            .evaluate_sample(
                &unexpected_discrete,
                &model,
                F(3.0),
                1,
                false,
                Complex::new_zero()
            )
            .is_err()
    );
    Ok(())
}

#[test]
fn lu_rust_out_of_range_samples_reject_invalid_discrete_input() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    let mut cli = setup_sm_differential_lu_cli("lu_rust_out_of_range_discrete_input")?;
    cli.run_command(
        r#"set process string '
[sampling]
graphs = "monte_carlo"
orientations = "monte_carlo"
sampling_multichanneling = true
sampling_channels = "monte_carlo"
'"#,
    )?;
    let mut point = default_xspace_point(&cli)?;
    point[0] = 0.0;
    let invalid_selections = [
        vec![],
        vec![0],
        vec![0, 0],
        vec![0, 0, 0, 0],
        vec![usize::MAX, 0, 0],
        vec![0, usize::MAX, 0],
        vec![0, 0, usize::MAX],
    ];
    for selection in &invalid_selections {
        assert!(
            evaluate_x_samples_with_discrete_dims(
                &mut cli,
                slice::from_ref(&point),
                slice::from_ref(selection)
            )
            .is_err()
        );
        let points = Array2::from_shape_vec((1, point.len()), point.clone())?;
        let discrete_dims = Array2::from_shape_vec((1, selection.len()), selection.clone())?;
        assert!(
            EvaluateSamples {
                process_id: None,
                integrand_name: None,
                use_arb_prec: false,
                minimal_output: true,
                return_generated_events: None,
                momentum_space: false,
                points: points.view(),
                integrator_weights: None,
                discrete_dims: Some(discrete_dims.view()),
                graph_names: None,
                orientations: None,
            }
            .run_observables(&mut cli.state)
            .is_err()
        );
    }
    let (process_id, name) = cli.state.find_integrand_ref(None, None)?;
    let model = cli.state.resolve_model_for_integrand(process_id, &name)?;
    let integrand = cli
        .state
        .process_list
        .get_integrand_mut(process_id, &name)?;
    integrand.warm_up(&model)?;
    let coordinates = point.iter().copied().map(F).collect::<Vec<_>>();
    let valid = Sample::Uniform(F(2.0), vec![0, 0, 0], coordinates.clone());
    let result =
        integrand.evaluate_sample(&valid, &model, F(2.0), 1, false, Complex::new_zero())?;
    assert_eq!(result.integrand_result, Complex::new_zero());
    assert_eq!(result.integrator_weight, F(2.0));
    for selection in invalid_selections {
        let uniform = Sample::Uniform(F(2.0), selection.clone(), coordinates.clone());
        let mut nested = Sample::Continuous(F(2.0), coordinates.clone());
        for index in selection.into_iter().rev() {
            nested = Sample::Discrete(F(2.0), index, Some(Box::new(nested)));
        }
        for invalid in [uniform, nested] {
            assert!(
                integrand
                    .evaluate_sample(&invalid, &model, F(2.0), 1, false, Complex::new_zero())
                    .is_err()
            );
            assert!(
                integrand
                    .evaluate_samples_raw(
                        EvaluationTarget::Physical(&model),
                        slice::from_ref(&invalid),
                        1,
                        false,
                        false,
                        Complex::new_zero()
                    )
                    .is_err()
            );
            assert!(
                integrand
                    .evaluate_samples_precise_raw(
                        &model,
                        slice::from_ref(&invalid),
                        true,
                        Complex::new_zero()
                    )
                    .is_err()
            );
        }
    }
    for invalid in [
        Sample::Discrete(F(1.0), 0, None),
        Sample::Uniform(F(1.0), vec![0, 0, 0], vec![F(0.0)]),
        Sample::Discrete(F(1.0), usize::MAX, Some(Box::new(valid))),
    ] {
        assert!(
            integrand
                .evaluate_sample(&invalid, &model, F(1.0), 1, false, Complex::new_zero())
                .is_err()
        );
    }
    Ok(())
}

#[test]
fn lu_rust_precise_evaluate_samples_returns_precision_tagged_results() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let mut cli = setup_sm_differential_lu_cli("lu_rust_precise_evaluate_samples")?;
    configure_jet_quantities(&mut cli)?;
    add_jet_observables(&mut cli)?;

    let point = default_xspace_point(&cli)?;
    let results = evaluate_x_samples_precise(&mut cli, &[point])?;
    assert_eq!(results.samples.len(), 1);
    let mut accumulator = observable_accumulator(&mut cli)?;
    for sample in &results.samples {
        match &sample.evaluation {
            PreciseEvaluationResultOutput::Double(result) => {
                accumulator.accumulate_sample(&result.event_groups, &result.integrator_weight)?
            }
            PreciseEvaluationResultOutput::Quad(result) => {
                accumulator.accumulate_sample(&result.event_groups, &result.integrator_weight)?
            }
            PreciseEvaluationResultOutput::Arb(result) => {
                accumulator.accumulate_sample(&result.event_groups, &result.integrator_weight)?
            }
        }
    }
    assert_eq!(accumulator.snapshot_bundle()?.histograms.len(), 2);
    match &results.samples[0].evaluation {
        gammalooprs::integrands::evaluation::PreciseEvaluationResultOutput::Double(result) => {
            assert!(result.evaluation_metadata.is_some());
        }
        gammalooprs::integrands::evaluation::PreciseEvaluationResultOutput::Quad(result) => {
            assert!(result.evaluation_metadata.is_some());
        }
        gammalooprs::integrands::evaluation::PreciseEvaluationResultOutput::Arb(result) => {
            assert!(result.evaluation_metadata.is_some());
        }
    }

    Ok(())
}

#[test]
fn lu_rust_evaluate_samples_respect_event_generation_and_observables() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let mut cli = setup_sm_differential_lu_cli("lu_rust_evaluate_samples_end_to_end")?;
    let point = default_xspace_point(&cli)?;

    let mut results = evaluate_x_samples(&mut cli, std::slice::from_ref(&point))?;
    let result = results.samples.remove(0);
    assert!(result.evaluation.event_groups.is_empty());
    assert!(
        observable_accumulator(&mut cli)?
            .snapshot_bundle()?
            .histograms
            .is_empty()
    );
    assert_eq!(metadata(&result).generated_event_count, 0);
    assert_eq!(metadata(&result).accepted_event_count, 0);
    assert!(result.evaluation.parameterization_jacobian.is_some());

    cli.run_command(
        "set process kv general.generate_events=true general.store_additional_weights_in_event=true",
    )?;
    let mut results = evaluate_x_samples(&mut cli, std::slice::from_ref(&point))?;
    let result = results.samples.remove(0);
    assert!(!result.evaluation.event_groups.is_empty());
    assert!(
        metadata(&result).generated_event_count > 0,
        "expected generated events with general.generate_events=true"
    );
    assert_eq!(
        metadata(&result).accepted_event_count,
        metadata(&result).generated_event_count
    );
    assert!(some_additional_weights_are_present(&result));

    cli.run_command(
        "set process kv general.generate_events=false general.store_additional_weights_in_event=false",
    )?;
    configure_jet_quantities(&mut cli)?;
    add_leading_jet_selector(&mut cli, 1_000_000.0)?;
    let mut results = evaluate_x_samples(&mut cli, std::slice::from_ref(&point))?;
    let result = results.samples.remove(0);
    assert!(result.evaluation.event_groups.is_empty());
    assert!(
        observable_accumulator(&mut cli)?
            .snapshot_bundle()?
            .histograms
            .is_empty()
    );
    assert!(
        metadata(&result).generated_event_count > 0,
        "selector-only mode should still generate temporary events"
    );
    assert_eq!(metadata(&result).accepted_event_count, 0);

    update_leading_jet_selector(&mut cli, 0.0)?;
    let mut results = evaluate_x_samples(&mut cli, std::slice::from_ref(&point))?;
    let result = results.samples.remove(0);
    assert!(result.evaluation.event_groups.is_empty());
    assert!(
        observable_accumulator(&mut cli)?
            .snapshot_bundle()?
            .histograms
            .is_empty()
    );
    assert!(
        metadata(&result).generated_event_count > 0,
        "selector-only mode should still generate temporary events"
    );
    assert!(
        metadata(&result).accepted_event_count > 0,
        "accepted selector-only events should be counted even when not buffered"
    );
    assert_eq!(
        metadata(&result).accepted_event_count,
        metadata(&result).generated_event_count
    );

    add_jet_observables(&mut cli)?;
    let batch = vec![point.clone(), point];
    let results = evaluate_x_samples(&mut cli, &batch)?;
    assert_eq!(results.samples.len(), 2);
    for result in &results.samples {
        assert!(
            !result.evaluation.event_groups.is_empty(),
            "configured observables retain their sample payload"
        );
        assert!(
            metadata(result).generated_event_count > 0,
            "selector+observable mode should generate temporary events"
        );
        assert!(
            metadata(result).accepted_event_count > 0,
            "permissive selector should keep at least one event"
        );
        assert!(metadata(result).accepted_event_count <= metadata(result).generated_event_count);
        assert!(metadata(result).event_processing_time.as_nanos() > 0);
    }
    let observables = accumulate_results(&mut cli, &results)?;
    let histogram = observables
        .histograms
        .get("leading_jet_pt_hist")
        .expect("missing leading-jet histogram");
    assert_eq!(histogram.bins.len(), 8);
    assert_eq!(histogram.sample_count, 2);
    let jet_count_histogram = observables
        .histograms
        .get("jet_count_hist")
        .expect("missing jet-count histogram");
    assert_eq!(jet_count_histogram.bins.len(), 6);
    assert_eq!(jet_count_histogram.sample_count, 2);
    assert!(!jet_count_histogram.supports_misbinning_mitigation);

    Ok(())
}

#[test]
fn lu_rust_evaluate_samples_can_override_returned_events_without_forcing_internal_generation()
-> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let mut cli = setup_sm_differential_lu_cli(
        "lu_rust_evaluate_samples_can_override_returned_events_without_forcing_internal_generation",
    )?;
    let point = default_xspace_point(&cli)?;
    let array = Array2::from_shape_vec((1, point.len()), point.clone())?;

    cli.run_command("set process kv general.generate_events=false")?;
    let mut results = EvaluateSamples {
        process_id: None,
        integrand_name: None,
        use_arb_prec: false,
        minimal_output: false,
        return_generated_events: Some(true),
        momentum_space: false,
        points: array.view(),
        integrator_weights: None,
        discrete_dims: None,
        graph_names: None,
        orientations: None,
    }
    .run(&mut cli.state)?;
    let result = results.samples.remove(0);
    assert!(
        !result.evaluation.event_groups.is_empty(),
        "return_generated_events=Some(true) should surface events even when the stored setting is false",
    );
    assert!(metadata(&result).generated_event_count > 0);
    assert_eq!(
        metadata(&result).accepted_event_count,
        metadata(&result).generated_event_count
    );

    cli.run_command("set process kv general.generate_events=true")?;
    let mut results = EvaluateSamples {
        process_id: None,
        integrand_name: None,
        use_arb_prec: false,
        minimal_output: false,
        return_generated_events: Some(false),
        momentum_space: false,
        points: array.view(),
        integrator_weights: None,
        discrete_dims: None,
        graph_names: None,
        orientations: None,
    }
    .run(&mut cli.state)?;
    let result = results.samples.remove(0);
    assert!(
        result.evaluation.event_groups.is_empty(),
        "return_generated_events=Some(false) should suppress surfaced events for this call",
    );
    assert_eq!(metadata(&result).generated_event_count, 0);
    assert_eq!(metadata(&result).accepted_event_count, 0);

    Ok(())
}

#[test]
fn lu_rust_xspace_integrator_weights_align_per_sample_without_scaling_events() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let mut cli = setup_sm_differential_lu_cli("lu_rust_xspace_integrator_weights_per_sample")?;
    cli.run_command(
        "set process kv general.generate_events=true general.store_additional_weights_in_event=true",
    )?;

    let point = default_xspace_point(&cli)?;
    let mut results =
        evaluate_x_samples_with_weights(&mut cli, &[point.clone(), point], Some(&[1.0, 3.0]))?;

    assert_eq!(results.samples.len(), 2);
    let first = results.samples.remove(0);
    let second = results.samples.remove(0);

    assert_eq!(first.evaluation.integrator_weight.0, 1.0);
    assert_eq!(second.evaluation.integrator_weight.0, 3.0);
    assert_eq!(
        first.evaluation.parameterization_jacobian,
        second.evaluation.parameterization_jacobian
    );
    assert_eq!(
        first.evaluation.integrand_result,
        second.evaluation.integrand_result
    );
    assert_eq!(
        first
            .evaluation
            .event_groups
            .iter()
            .map(|group| group.len())
            .collect::<Vec<_>>(),
        second
            .evaluation
            .event_groups
            .iter()
            .map(|group| group.len())
            .collect::<Vec<_>>()
    );

    for (first_group, second_group) in first
        .evaluation
        .event_groups
        .iter()
        .zip(second.evaluation.event_groups.iter())
    {
        for (first_event, second_event) in first_group.iter().zip(second_group.iter()) {
            assert_complex_scaled(&second_event.weight, &first_event.weight, 1.0);
        }
    }

    Ok(())
}

#[test]
fn lu_rust_xspace_integrator_weights_scale_observable_histograms() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let mut unit_cli = setup_sm_differential_lu_cli("lu_rust_xspace_integrator_weights_unit")?;
    unit_cli.run_command("set process kv general.generate_events=true")?;
    configure_jet_quantities(&mut unit_cli)?;
    add_jet_observables(&mut unit_cli)?;

    let point = default_xspace_point(&unit_cli)?;
    let unit_results =
        evaluate_x_samples_with_weights(&mut unit_cli, std::slice::from_ref(&point), Some(&[1.0]))?;
    let unit_observables = accumulate_results(&mut unit_cli, &unit_results)?;
    let unit_histogram = unit_observables
        .histograms
        .get("leading_jet_pt_hist")
        .expect("missing leading-jet histogram for unit-weight evaluation");

    let mut weighted_cli =
        setup_sm_differential_lu_cli("lu_rust_xspace_integrator_weights_weighted")?;
    weighted_cli.run_command("set process kv general.generate_events=true")?;
    configure_jet_quantities(&mut weighted_cli)?;
    add_jet_observables(&mut weighted_cli)?;

    let weighted_results = evaluate_x_samples_with_weights(
        &mut weighted_cli,
        std::slice::from_ref(&point),
        Some(&[3.0]),
    )?;
    let weighted_observables = accumulate_results(&mut weighted_cli, &weighted_results)?;
    let weighted_histogram = weighted_observables
        .histograms
        .get("leading_jet_pt_hist")
        .expect("missing leading-jet histogram for weighted evaluation");

    assert_eq!(unit_histogram.sample_count, 1);
    assert_eq!(weighted_histogram.sample_count, 1);
    assert_eq!(unit_histogram.statistics, weighted_histogram.statistics);
    let unit_total = histogram_total_sum_weights(unit_histogram);
    let weighted_total = histogram_total_sum_weights(weighted_histogram);
    let scale = unit_total.abs().max(1.0);
    assert!(
        (weighted_total - 3.0 * unit_total).abs() <= 1.0e-12 * scale,
        "histogram total weight mismatch: got {}, expected {}",
        weighted_total,
        3.0 * unit_total
    );

    let definition_request = ObservableBundleRequest::default();
    let definition = definition_request.definition(&mut weighted_cli.state)?;
    let mut receiver = definition_request.instantiate(&mut weighted_cli.state)?;
    let mut expected = observable_accumulator(&mut weighted_cli)?;
    let (process_id, integrand_name) = weighted_cli.state.find_integrand_ref(None, None)?;
    weighted_cli
        .state
        .process_list
        .get_integrand_mut(process_id, &integrand_name)?
        .restore_observable_snapshot_bundle(&weighted_observables)?;
    let assert_preserved = |cli: &mut CLIState| -> Result<()> {
        let integrand = cli
            .state
            .process_list
            .get_integrand_mut(process_id, &integrand_name)?;
        assert!(integrand.get_settings().general.generate_events);
        let current = integrand.observable_snapshot_bundle()?;
        assert_eq!(current.as_ref(), Some(&weighted_observables));
        Ok(())
    };
    assert_preserved(&mut weighted_cli)?;
    definition_request.definition(&mut weighted_cli.state)?;
    assert_preserved(&mut weighted_cli)?;
    definition_request.instantiate(&mut weighted_cli.state)?;
    assert_preserved(&mut weighted_cli)?;
    assert!(
        receiver
            .snapshot_bundle()
            .histograms
            .values()
            .all(|histogram| histogram.sample_count == 0)
    );
    let mut sparse_points = point.clone();
    sparse_points.extend(vec![0.0; point.len()]);
    let sparse_points = Array2::from_shape_vec((2, point.len()), sparse_points)?;
    let sparse_weights = Array1::from_vec(vec![3.0, 2.0]);
    let mut sparse_request = EvaluateSamples {
        process_id: None,
        integrand_name: None,
        use_arb_prec: false,
        minimal_output: true,
        return_generated_events: Some(false),
        momentum_space: false,
        points: sparse_points.view(),
        integrator_weights: Some(sparse_weights.view()),
        discrete_dims: None,
        graph_names: None,
        orientations: None,
    };
    let sparse = sparse_request.run_with_observables(&mut weighted_cli.state)?;
    assert_preserved(&mut weighted_cli)?;
    let delta = sparse_request.run_observables(&mut weighted_cli.state)?;
    assert_preserved(&mut weighted_cli)?;
    assert_eq!(
        serde_json::to_value(&delta)?,
        serde_json::to_value(&sparse.observables)?
    );
    assert_eq!(sparse.observables.sample_count(), 2);
    assert!(
        sparse
            .evaluation
            .samples
            .iter()
            .all(|sample| sample.evaluation.event_groups.is_empty())
    );
    assert_eq!(
        sparse.evaluation.samples[1].evaluation.integrand_result,
        Complex::new_zero()
    );
    receiver.merge_delta(&sparse.observables)?;
    for sample in &weighted_results.samples {
        expected.accumulate_sample(
            &sample.evaluation.event_groups,
            &sample.evaluation.integrator_weight,
        )?;
    }
    expected.accumulate_sample(&[], &F(2.0))?;
    assert_eq!(receiver.snapshot_bundle(), expected.snapshot_bundle()?);
    let exported = serde_json::to_string(&definition)?;
    let imported: ObservableBundleDefinition = serde_json::from_str(&exported)?;
    assert_eq!(definition.id(), imported.id());

    let single_points = Array2::from_shape_vec((1, point.len()), point)?;
    sparse_request.points = single_points.view();
    sparse_request.integrator_weights = None;
    assert_eq!(
        sparse_request
            .run_observables(&mut weighted_cli.state)?
            .sample_count(),
        1
    );
    let zero_weights = Array1::from_vec(vec![0.0]);
    sparse_request.integrator_weights = Some(zero_weights.view());
    let zero = sparse_request.run_observables(&mut weighted_cli.state)?;
    let mut zero_receiver = definition.accumulator();
    zero_receiver.merge_delta(&zero)?;
    for histogram in zero_receiver.snapshot_bundle().histograms.values() {
        assert_eq!(histogram.sample_count, 1);
        assert_eq!(histogram_total_sum_weights(histogram), 0.0);
    }
    let empty_points = Array2::zeros((0, single_points.ncols()));
    sparse_request.points = empty_points.view();
    sparse_request.integrator_weights = None;
    assert_eq!(
        sparse_request
            .run_observables(&mut weighted_cli.state)?
            .sample_count(),
        0
    );
    assert_preserved(&mut weighted_cli)?;
    assert_eq!(
        sparse_request
            .run_with_observables(&mut weighted_cli.state)?
            .observables
            .sample_count(),
        0
    );
    assert_preserved(&mut weighted_cli)?;
    definition_request.definition(&mut weighted_cli.state)?;
    assert_preserved(&mut weighted_cli)?;
    sparse_request.return_generated_events = Some(true);
    assert!(
        sparse_request
            .run_observables(&mut weighted_cli.state)
            .is_err()
    );

    let momentum_point = default_momentum_space_point(&weighted_cli)?;
    let momentum_points = Array2::from_shape_vec((1, momentum_point.len()), momentum_point)?;
    sparse_request.points = momentum_points.view();
    sparse_request.momentum_space = true;
    sparse_request.return_generated_events = Some(false);
    let combined = sparse_request.run_with_observables(&mut weighted_cli.state)?;
    let delta = sparse_request.run_observables(&mut weighted_cli.state)?;
    assert_preserved(&mut weighted_cli)?;
    assert_eq!(
        serde_json::to_value(&delta)?,
        serde_json::to_value(&combined.observables)?
    );

    Ok(())
}

#[test]
fn lu_rust_default_clustered_pdgs_match_explicit_massless_qcd_list() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let mut default_cli = setup_sm_differential_lu_cli("lu_rust_default_clustered_pdgs")?;
    default_cli.run_command("set process kv general.generate_events=true")?;
    configure_jet_quantities(&mut default_cli)?;
    add_jet_observables(&mut default_cli)?;

    let point = default_xspace_point(&default_cli)?;
    let default_results = evaluate_x_samples(&mut default_cli, std::slice::from_ref(&point))?;

    let mut explicit_cli =
        setup_sm_differential_lu_cli("lu_rust_explicit_clustered_pdgs_default_match")?;
    explicit_cli.run_command("set process kv general.generate_events=true")?;
    configure_jet_quantities_with_clustered_pdgs(
        &mut explicit_cli,
        Some("[-9000005, -4, -3, -2, -1, 1, 2, 3, 4, 21, 9000005]"),
    )?;
    add_jet_observables(&mut explicit_cli)?;

    let explicit_results = evaluate_x_samples(&mut explicit_cli, std::slice::from_ref(&point))?;

    assert_eq!(
        accumulate_results(&mut default_cli, &default_results)?,
        accumulate_results(&mut explicit_cli, &explicit_results)?
    );

    Ok(())
}

#[test]
fn lu_rust_momentum_space_rejects_nonfinite_inputs_before_preparation() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    let mut cli = setup_sm_differential_lu_cli("lu_rust_momentum_space_nonfinite_inputs")?;
    let point = default_momentum_space_point(&cli)?;
    for disable_subtraction in [false, true] {
        cli.run_command(&format!(
            "set process kv subtraction.disable_threshold_subtraction={disable_subtraction}"
        ))?;
        for coordinate_index in 0..point.len() {
            for value in [f64::NAN, f64::NEG_INFINITY, f64::INFINITY] {
                let mut invalid = point.clone();
                invalid[coordinate_index] = value;
                let error = evaluate_momentum_sample(&mut cli, &invalid).unwrap_err();
                assert!(
                    error
                        .to_string()
                        .contains("Momentum-space coordinates must be finite")
                );
                let batch = Array2::from_shape_vec(
                    (2, point.len()),
                    invalid.into_iter().chain(point.iter().copied()).collect(),
                )?;
                let request = EvaluateSamples {
                    process_id: None,
                    integrand_name: None,
                    use_arb_prec: false,
                    minimal_output: false,
                    return_generated_events: None,
                    momentum_space: true,
                    points: batch.view(),
                    integrator_weights: None,
                    discrete_dims: None,
                    graph_names: None,
                    orientations: None,
                };
                let error =
                    evaluate_samples::evaluate_samples(&mut cli.state, &request).unwrap_err();
                assert!(
                    error
                        .to_string()
                        .contains("Momentum-space coordinates must be finite")
                );
                assert!(request.run_observables(&mut cli.state).is_err());
                let precise = EvaluateSamplesPrecise {
                    process_id: None,
                    integrand_name: None,
                    use_arb_prec: true,
                    minimal_output: false,
                    return_generated_events: None,
                    momentum_space: true,
                    points: batch.view(),
                    integrator_weights: None,
                    discrete_dims: None,
                    graph_names: None,
                    orientations: None,
                };
                let error = evaluate_samples::evaluate_samples_precise(&mut cli.state, &precise)
                    .unwrap_err();
                assert!(
                    error
                        .to_string()
                        .contains("Momentum-space coordinates must be finite")
                );
            }
        }
    }
    Ok(())
}

#[test]
fn lu_rust_momentum_space_evaluate_sample_reports_no_parameterization_jacobian() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let mut cli = setup_sm_differential_lu_cli("lu_rust_momentum_space_evaluate_sample")?;
    cli.run_command("set process kv general.generate_events=true")?;
    let point = default_momentum_space_point(&cli)?;
    let result = evaluate_momentum_sample(&mut cli, &point)?;

    assert!(result.sample.evaluation.parameterization_jacobian.is_none());
    assert!(metadata(&result.sample).event_processing_time >= Duration::ZERO);
    assert!(
        result.sample.evaluation.event_groups.len()
            <= metadata(&result.sample).generated_event_count
    );
    let formatted = result.to_string();
    assert!(formatted.contains("parameterization jacobian"));
    assert!(formatted.contains("None"));

    Ok(())
}

#[test]
fn lu_rust_momentum_space_keeps_outer_weight_separate_from_events() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let mut cli =
        setup_sm_differential_lu_cli("lu_rust_momentum_space_integrator_weights_scale_events")?;
    cli.run_command("set process kv general.generate_events=true")?;
    let point = default_momentum_space_point(&cli)?;

    let unit = evaluate_momentum_sample_with_weight(&mut cli, &point, Some(1.0))?;
    let weighted = evaluate_momentum_sample_with_weight(&mut cli, &point, Some(2.5))?;

    assert!(unit.sample.evaluation.parameterization_jacobian.is_none());
    assert!(
        weighted
            .sample
            .evaluation
            .parameterization_jacobian
            .is_none()
    );
    assert_eq!(unit.sample.evaluation.integrator_weight.0, 1.0);
    assert_eq!(weighted.sample.evaluation.integrator_weight.0, 2.5);
    assert_eq!(
        unit.sample.evaluation.integrand_result,
        weighted.sample.evaluation.integrand_result
    );
    assert_eq!(
        unit.sample
            .evaluation
            .event_groups
            .iter()
            .map(|group| group.len())
            .collect::<Vec<_>>(),
        weighted
            .sample
            .evaluation
            .event_groups
            .iter()
            .map(|group| group.len())
            .collect::<Vec<_>>()
    );

    for (unit_group, weighted_group) in unit
        .sample
        .evaluation
        .event_groups
        .iter()
        .zip(weighted.sample.evaluation.event_groups.iter())
    {
        for (unit_event, weighted_event) in unit_group.iter().zip(weighted_group.iter()) {
            assert_complex_scaled(&weighted_event.weight, &unit_event.weight, 1.0);
        }
    }

    Ok(())
}

#[test]
fn lu_rust_explicit_lmb_multichanneling_groups_channel_events_and_tags_metadata() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let point_group_label = "lu_rust_explicit_lmb_multichanneling_explicit";
    let mut explicit_cli = setup_sm_differential_lu_cli(point_group_label)?;
    explicit_cli.run_command(
        "set process kv general.generate_events=true general.store_additional_weights_in_event=true",
    )?;
    explicit_cli.run_command(
        r#"set process string '
[sampling]
graphs = "monte_carlo"
orientations = "summed"
sampling_multichanneling = true
sampling_channels = "summed"
'"#,
    )?;

    let (process_id, integrand_name) = explicit_cli.state.find_integrand_ref(None, None)?;
    let integrand = explicit_cli
        .state
        .process_list
        .get_integrand(process_id, &integrand_name)?
        .require_generated()?;
    let (group_id, master_graph_name) = (0..integrand.graph_count())
        .filter_map(|graph_id| integrand.graph_name_by_id(graph_id))
        .filter_map(|graph_name| {
            let group_id = integrand.resolve_group_id_by_master_name(graph_name).ok()?;
            (integrand.group_channel_count(group_id).unwrap_or(0) > 1)
                .then(|| (group_id, graph_name.to_string()))
        })
        .next()
        .expect("expected at least one graph group with more than one LMB channel");
    let channel_count = integrand.group_channel_count(group_id).unwrap();
    let point = default_xspace_point(&explicit_cli)?;

    let mut explicit_results = evaluate_x_samples_with_discrete_dims(
        &mut explicit_cli,
        std::slice::from_ref(&point),
        &[vec![group_id.0]],
    )?;
    let explicit = explicit_results.samples.remove(0);
    assert_eq!(explicit.evaluation.event_groups.len(), 1);
    let explicit_events = &explicit.evaluation.event_groups[0];
    assert_eq!(
        metadata(&explicit).generated_event_count,
        metadata(&explicit).accepted_event_count
    );
    assert_eq!(
        metadata(&explicit).generated_event_count,
        explicit_events.len(),
        "expected one retained event per generated accepted event for explicit LMB summation"
    );
    let explicit_channel_tags = explicit_events
        .iter()
        .map(|event| {
            event
                .cut_info
                .sampling_channel_edge_ids
                .as_ref()
                .expect("explicit multi-channeling events should carry LMB channel metadata")
                .iter()
                .copied()
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let unique_channels = explicit_channel_tags
        .iter()
        .cloned()
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(
        unique_channels.len(),
        channel_count,
        "explicit multi-channeling should contribute events from every LMB channel into the same event group"
    );

    let mut per_channel_cli =
        setup_sm_differential_lu_cli("lu_rust_explicit_lmb_multichanneling_discrete_channels")?;
    per_channel_cli.run_command(
        "set process kv general.generate_events=true general.store_additional_weights_in_event=true",
    )?;
    per_channel_cli.run_command(
        r#"set process string '
[sampling]
graphs = "monte_carlo"
orientations = "summed"
sampling_multichanneling = true
sampling_channels = "monte_carlo"
'"#,
    )?;

    let mut discrete_event_signatures = Vec::new();
    for channel in 0..channel_count {
        let mut results = evaluate_x_samples_with_discrete_dims(
            &mut per_channel_cli,
            std::slice::from_ref(&point),
            &[vec![group_id.0, channel]],
        )?;
        let result = results.samples.remove(0);
        for group in result.evaluation.event_groups.iter() {
            for event in group.iter() {
                let lmb_channel_edge_ids = event
                    .cut_info
                    .sampling_channel_edge_ids
                    .as_ref()
                    .expect("discrete multi-channeling events should carry LMB channel metadata")
                    .iter()
                    .copied()
                    .collect::<Vec<_>>();
                assert!(
                    unique_channels.contains(&lmb_channel_edge_ids),
                    "channel tag should correspond to one explicit-sum LMB basis"
                );
                discrete_event_signatures.push(event_signature(event));
            }
        }
    }

    assert_eq!(
        event_multiset(explicit_events.iter().map(event_signature)),
        event_multiset(discrete_event_signatures),
        "explicit multi-channeling should return the union of the per-channel event sets, grouped into one graph-group event group"
    );

    let mut override_cli =
        setup_sm_differential_lu_cli("lu_rust_explicit_lmb_multichanneling_lmb_basis_ids")?;
    override_cli.run_command(
        "set process kv general.generate_events=true general.store_additional_weights_in_event=true",
    )?;
    override_cli.run_command(&format!(
        r#"set process string '
[sampling]
graphs = "monte_carlo"
orientations = "summed"
sampling_multichanneling = true
sampling_channels = "monte_carlo"
lmb_basis_ids = {{ {master_graph_name} = [1, 0] }}
'"#,
    ))?;

    let (process_id, integrand_name) = override_cli.state.find_integrand_ref(None, None)?;
    let overridden_integrand = override_cli
        .state
        .process_list
        .get_integrand(process_id, &integrand_name)?
        .require_generated()?;
    assert_eq!(
        overridden_integrand.group_channel_count(group_id).unwrap(),
        2,
        "lmb_basis_ids should define the active LMB-channel list for the named graph group"
    );

    let mut override_channel_tags = Vec::new();
    for channel in 0..2 {
        let mut results = evaluate_x_samples_with_discrete_dims(
            &mut override_cli,
            std::slice::from_ref(&point),
            &[vec![group_id.0, channel]],
        )?;
        let result = results.samples.remove(0);
        let lmb_channel_edge_ids = result.evaluation.event_groups[0][0]
            .cut_info
            .sampling_channel_edge_ids
            .as_ref()
            .expect("overridden discrete LMB channel events should carry channel metadata")
            .iter()
            .copied()
            .collect::<Vec<_>>();
        override_channel_tags.push(lmb_channel_edge_ids);
    }
    assert_eq!(override_channel_tags.len(), 2);
    assert_ne!(
        override_channel_tags[0], override_channel_tags[1],
        "overridden discrete channel ids should resolve to distinct requested generated LMB bases"
    );

    Ok(())
}

#[test]
fn amplitude_group_members_resolve_lmb_overrides_through_the_master() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let test_name = "amplitude_group_members_resolve_lmb_overrides_through_the_master";
    let mut cli = get_test_cli(
        None,
        get_tests_workspace_path().join(test_name),
        Some(test_name.to_string()),
        true,
    )?;
    cli.run_command("import model scalars-default")?;
    cli.run_command(
        r#"set default-runtime kv kinematics.e_cm=2.0 general.m_uv=1.0 general.mu_r=91.188 subtraction.disable_threshold_subtraction=true kinematics.externals='{"type":"constant","data":{"momenta":["dependent",[-0.29166666667,0.0,0.0,-0.4061164310337068],[0.70833333333,0.0,0.0,0.4061164310337068],[0.32,0.0,0.0,0.64]],"helicities":[1,1,1,1]}}'"#,
    )?;
    cli.run_command("import graphs ./tests/resources/graphs/grouped_subtraction/group.dot")?;
    cli.run_command("generate")?;
    cli.run_command(
        "set process kv general.generate_events=true general.store_additional_weights_in_event=true",
    )?;

    let info = cli.state.get_integrand_info(None, None)?;
    assert_eq!(info.kind, IntegrandKind::Amplitude);
    let group = info
        .graph_groups
        .iter()
        .find(|group| group.graphs.len() > 1 && group.loop_momentum_bases.len() > 1)
        .expect("expected a multi-member amplitude group with multiple generated LMBs");
    assert_eq!(
        group
            .loop_momentum_bases
            .iter()
            .filter(|basis| basis.matches_generation_basis)
            .count(),
        1,
        "exactly one generated LMB must be identified independent of loop-edge ordering"
    );
    for threshold in &group.threshold_esurfaces {
        assert!(
            group
                .graphs
                .iter()
                .any(|graph| graph.graph_id == threshold.representative_graph_id),
            "the displayed E-surface representative must belong to its graph group"
        );
        assert!(matches!(
            threshold.classification,
            Some(
                IntegrandEsurfaceClassification::NonExisting
                    | IntegrandEsurfaceClassification::Pinched
                    | IntegrandEsurfaceClassification::Existing
            )
        ));
        assert!(threshold.active_cuts.is_empty());
    }
    let master_name = group
        .graphs
        .iter()
        .find(|graph| graph.is_master)
        .expect("expected a grouped master graph")
        .name
        .clone();
    let override_basis = group
        .loop_momentum_bases
        .iter()
        .find(|basis| basis.channel_id != Some(0))
        .expect("expected a non-default generated LMB channel");
    let group_id = group.group_id;
    let override_basis_id = override_basis.basis_id;
    let override_basis_edges = override_basis.edge_ids.clone();
    let grouped_graph_ids = group
        .graphs
        .iter()
        .map(|graph| graph.graph_id)
        .collect::<std::collections::BTreeSet<_>>();

    cli.run_command(&format!(
        r#"set process string '
[sampling]
graphs = "monte_carlo"
orientations = "summed"
sampling_multichanneling = true
sampling_channels = "monte_carlo"
lmb_basis_ids = {{ "{master_name}" = [{override_basis_id}] }}
'"#,
    ))?;

    let generated = cli
        .state
        .process_list
        .get_integrand(info.process_id, &info.integrand_name)?
        .require_generated()?;
    let parameterization_settings = generated
        .get_settings()
        .sampling
        .get_parameterization_settings()
        .unwrap_or_default();
    for graph_id in &grouped_graph_ids {
        assert_eq!(
            generated.lmb_sample_id_for_channel(*graph_id, 0, &parameterization_settings)?,
            Some(override_basis_id),
            "grouped member metadata must resolve lmb_basis_ids through the master graph name"
        );
    }

    let point = default_xspace_point(&cli)?;
    let mut results = evaluate_x_samples_with_discrete_dims(
        &mut cli,
        std::slice::from_ref(&point),
        &[vec![group_id, 0]],
    )?;
    let result = results.samples.remove(0);
    let events = result
        .evaluation
        .event_groups
        .iter()
        .flat_map(|group| group.iter())
        .collect::<Vec<_>>();
    assert!(!events.is_empty());
    let represented_graph_ids = events
        .iter()
        .map(|event| event.cut_info.graph_id)
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(
        represented_graph_ids, grouped_graph_ids,
        "the grouped override regression must exercise every graph term in the group"
    );
    for event in events {
        assert_eq!(
            event
                .cut_info
                .sampling_channel_edge_ids
                .as_ref()
                .expect("grouped LMB events should carry channel metadata")
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            override_basis_edges,
            "grouped member terms must resolve lmb_basis_ids through the master graph name"
        );
    }

    Ok(())
}

#[test]
fn lu_threshold_counterterms_follow_lmb_channel_normalization() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let test_name = "lu_threshold_counterterms_follow_lmb_channel_normalization";
    let mut cli = get_test_cli(
        Some("generate_threshold_subtraction_mass_approach_dotted.toml".into()),
        get_tests_workspace_path().join(test_name),
        Some(test_name.to_string()),
        true,
    )?;
    cli.run_command(
        "set process kv general.generate_events=true general.store_additional_weights_in_event=true stability.rotation_axis=[]",
    )?;

    let info = cli.state.get_integrand_info(None, None)?;
    assert_eq!(info.kind, IntegrandKind::CrossSection);
    let group =
        info.graph_groups
            .iter()
            .find(|group| {
                !group.loop_momentum_bases.is_empty()
                    && group.cuts.iter().any(|cut| cut.raising_power > 1)
                    && group.cuts.iter().any(|cut| {
                        !cut.left_thresholds.is_empty() || !cut.right_thresholds.is_empty()
                    })
            })
            .expect(
                "expected a raised cross-section graph group with generated threshold counterterms",
            );
    let group_id = group.group_id;
    let graph_name = group
        .graphs
        .iter()
        .find(|graph| graph.is_master)
        .expect("expected a master graph")
        .name
        .clone();
    let basis_ids = group
        .loop_momentum_bases
        .iter()
        .map(|basis| basis.basis_id)
        .take(2)
        .collect::<Vec<_>>();
    assert_eq!(
        basis_ids.len(),
        2,
        "regression fixture must provide two distinct LMBs"
    );
    let point = default_xspace_point(&cli)?;

    let summarize_events =
        |result: &gammalooprs::integrands::evaluation::SampleEvaluationResult| {
            let mut event_weight = (0.0, 0.0);
            let mut original_weight = (0.0, 0.0);
            let mut threshold_weight = (0.0, 0.0);
            let mut threshold_magnitude = 0.0;
            for event in result
                .evaluation
                .event_groups
                .iter()
                .flat_map(|group| group.iter())
            {
                event_weight.0 += event.weight.re.0;
                event_weight.1 += event.weight.im.0;
                // Auxiliary terms remain factorized; compare their complete event
                // contributions, including the common flux/Jacobian/partition factor.
                let factor = &event.additional_weights.weights[
                    &gammalooprs::observables::events::AdditionalWeightKey::FullMultiplicativeFactor
                ];
                for (key, value) in &event.additional_weights.weights {
                    let value = value * factor;
                    match key {
                        gammalooprs::observables::events::AdditionalWeightKey::Original => {
                            original_weight.0 += value.re.0;
                            original_weight.1 += value.im.0;
                        }
                        gammalooprs::observables::events::AdditionalWeightKey::ThresholdCounterterm {
                            ..
                        } => {
                            threshold_weight.0 += value.re.0;
                            threshold_weight.1 += value.im.0;
                            threshold_magnitude += value.re.0.abs() + value.im.0.abs();
                        }
                        _ => {}
                    }
                }
            }
            (
                (
                    result.evaluation.integrand_result.re.0,
                    result.evaluation.integrand_result.im.0,
                ),
                event_weight,
                original_weight,
                threshold_weight,
                threshold_magnitude,
            )
        };
    let assert_pair_close = |actual: (f64, f64), expected: (f64, f64), label: &str| {
        let re_scale = expected.0.abs().max(actual.0.abs()).max(1.0e-30);
        let im_scale = expected.1.abs().max(actual.1.abs()).max(1.0e-30);
        assert!(
            (actual.0 - expected.0).abs() <= 1.0e-9 * re_scale,
            "{label} real mismatch: got {}, expected {}",
            actual.0,
            expected.0,
        );
        assert!(
            (actual.1 - expected.1).abs() <= 1.0e-9 * im_scale,
            "{label} imaginary mismatch: got {}, expected {}",
            actual.1,
            expected.1,
        );
    };

    let mut baseline_summaries = Vec::new();
    for basis_id in &basis_ids {
        cli.run_command(&format!(
            r#"set process string '
[sampling]
graphs = "monte_carlo"
orientations = "summed"
sampling_multichanneling = false
sampling_channels = "summed"
lmb_basis_ids = {{ "{graph_name}" = [{basis_id}] }}
'"#,
        ))?;
        let mut baseline_results = evaluate_x_samples_with_discrete_dims(
            &mut cli,
            std::slice::from_ref(&point),
            &[vec![group_id]],
        )?;
        baseline_summaries.push(summarize_events(&baseline_results.samples.remove(0)));
    }
    assert!(
        baseline_summaries.iter().any(|summary| summary.4 > 0.0),
        "regression fixture must evaluate at least one nonzero threshold counterterm"
    );

    for channel_weight in ["ose", "inverse_jacobian"] {
        cli.run_command(&format!(
            r#"set process string '
[sampling]
graphs = "monte_carlo"
orientations = "summed"
sampling_multichanneling = true
sampling_channels = "monte_carlo"
sampling_channel_weight = "{channel_weight}"
lmb_basis_ids = {{ "{graph_name}" = [{}, {}] }}
'"#,
            basis_ids[0], basis_ids[1],
        ))?;
        let mut monte_carlo_sum = ((0.0, 0.0), (0.0, 0.0), (0.0, 0.0), (0.0, 0.0));
        for (channel_id, baseline_summary) in baseline_summaries.iter().copied().enumerate() {
            let mut channel_results = evaluate_x_samples_with_discrete_dims(
                &mut cli,
                std::slice::from_ref(&point),
                &[vec![group_id, channel_id]],
            )?;
            let channel = channel_results.samples.remove(0);
            let channel_summary = summarize_events(&channel);
            let factor = if baseline_summary.2.0.abs() >= baseline_summary.2.1.abs() {
                assert!(baseline_summary.2.0.abs() > 1.0e-30);
                channel_summary.2.0 / baseline_summary.2.0
            } else {
                assert!(baseline_summary.2.1.abs() > 1.0e-30);
                channel_summary.2.1 / baseline_summary.2.1
            };
            assert!(
                factor.is_finite() && factor > 0.0 && factor < 1.0,
                "{channel_weight} channel {channel_id} produced invalid LMB weight {factor}"
            );
            let scale_pair = |pair: (f64, f64)| (pair.0 * factor, pair.1 * factor);
            assert_pair_close(
                channel_summary.0,
                scale_pair(baseline_summary.0),
                "channel integrand",
            );
            assert_pair_close(
                channel_summary.1,
                scale_pair(baseline_summary.1),
                "channel event weight",
            );
            assert_pair_close(
                channel_summary.2,
                scale_pair(baseline_summary.2),
                "channel original weight",
            );
            assert_pair_close(
                channel_summary.3,
                scale_pair(baseline_summary.3),
                "channel threshold-counterterm weight",
            );
            let expected_threshold_magnitude = baseline_summary.4 * factor;
            let threshold_scale = expected_threshold_magnitude
                .abs()
                .max(channel_summary.4.abs())
                .max(1.0e-30);
            assert!(
                (channel_summary.4 - expected_threshold_magnitude).abs()
                    <= 1.0e-9 * threshold_scale,
                "{channel_weight} channel {channel_id} threshold-counterterm magnitudes were not scaled by the LMB weight"
            );
            monte_carlo_sum.0.0 += channel_summary.0.0;
            monte_carlo_sum.0.1 += channel_summary.0.1;
            monte_carlo_sum.1.0 += channel_summary.1.0;
            monte_carlo_sum.1.1 += channel_summary.1.1;
            monte_carlo_sum.2.0 += channel_summary.2.0;
            monte_carlo_sum.2.1 += channel_summary.2.1;
            monte_carlo_sum.3.0 += channel_summary.3.0;
            monte_carlo_sum.3.1 += channel_summary.3.1;
        }

        cli.run_command(&format!(
            r#"set process string '
[sampling]
graphs = "monte_carlo"
orientations = "summed"
sampling_multichanneling = true
sampling_channels = "summed"
sampling_channel_weight = "{channel_weight}"
lmb_basis_ids = {{ "{graph_name}" = [{}, {}] }}
'"#,
            basis_ids[0], basis_ids[1],
        ))?;
        let mut summed_results = evaluate_x_samples_with_discrete_dims(
            &mut cli,
            std::slice::from_ref(&point),
            &[vec![group_id]],
        )?;
        let summed_summary = summarize_events(&summed_results.samples.remove(0));
        assert_pair_close(
            summed_summary.0,
            monte_carlo_sum.0,
            "summed versus Monte Carlo channel integrand",
        );
        assert_pair_close(
            summed_summary.1,
            monte_carlo_sum.1,
            "summed versus Monte Carlo channel event weight",
        );
        assert_pair_close(
            summed_summary.2,
            monte_carlo_sum.2,
            "summed versus Monte Carlo channel original weight",
        );
        assert_pair_close(
            summed_summary.3,
            monte_carlo_sum.3,
            "summed versus Monte Carlo channel threshold-counterterm weight",
        );

        let mut all_group_sum = [(0.0, 0.0); 4];
        for graph_group in &info.graph_groups {
            let mut group_results = evaluate_x_samples_with_discrete_dims(
                &mut cli,
                std::slice::from_ref(&point),
                &[vec![graph_group.group_id]],
            )?;
            let group_summary = summarize_events(&group_results.samples.remove(0));
            for (sum, contribution) in all_group_sum.iter_mut().zip([
                group_summary.0,
                group_summary.1,
                group_summary.2,
                group_summary.3,
            ]) {
                sum.0 += contribution.0;
                sum.1 += contribution.1;
            }
        }

        cli.run_command(&format!(
            r#"set process string '
[sampling]
graphs = "summed"
orientations = "summed"
sampling_multichanneling = true
sampling_channels = "summed"
sampling_channel_weight = "{channel_weight}"
lmb_basis_ids = {{ "{graph_name}" = [{}, {}] }}
'"#,
            basis_ids[0], basis_ids[1],
        ))?;
        let mut top_level_results = evaluate_x_samples(&mut cli, std::slice::from_ref(&point))?;
        let top_level_summary = summarize_events(&top_level_results.samples.remove(0));
        assert_pair_close(
            top_level_summary.0,
            all_group_sum[0],
            "top-level summed graph integrand",
        );
        assert_pair_close(
            top_level_summary.1,
            all_group_sum[1],
            "top-level summed graph event weight",
        );
        assert_pair_close(
            top_level_summary.2,
            all_group_sum[2],
            "top-level summed graph original weight",
        );
        assert_pair_close(
            top_level_summary.3,
            all_group_sum[3],
            "top-level summed graph threshold-counterterm weight",
        );
    }

    Ok(())
}

#[test]
fn lu_rust_minimal_output_keeps_events_and_observables() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let mut cli = setup_sm_differential_lu_cli("lu_rust_minimal_output")?;
    cli.run_command(
        "set process kv general.generate_events=true general.store_additional_weights_in_event=true",
    )?;
    configure_jet_quantities(&mut cli)?;
    add_jet_observables(&mut cli)?;

    let point = default_xspace_point(&cli)?;
    let mut results = evaluate_x_samples_minimal(&mut cli, std::slice::from_ref(&point))?;
    let observables = accumulate_results(&mut cli, &results)?;
    let result = results.samples.remove(0);

    assert!(result.evaluation.evaluation_metadata.is_none());
    assert!(!result.evaluation.event_groups.is_empty());
    assert!(observables.histograms.contains_key("leading_jet_pt_hist"));
    assert!(observables.histograms.contains_key("jet_count_hist"));

    let formatted =
        gammalooprs::integrands::evaluation::SingleSampleEvaluationResult { sample: result }
            .to_string();
    assert!(!formatted.contains("Evaluation metadata"));
    assert!(!formatted.contains("Stability results"));
    assert!(!formatted.contains("Observable snapshots"));

    Ok(())
}
