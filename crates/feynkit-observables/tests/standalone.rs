use feynkit_kinematics::{FourMomentum, JetAlgorithm};
use feynkit_observables::{
    ContinuousHistogramSettings, CovarianceMode, EntrySelection, Event, EventMetadata,
    EventProcessingRuntime, EventProcessingSettings, FilterQuantity, HistogramSettings,
    HistogramSnapshot, JetClustering, JetClusteringSettings, JetQuantitySettings, LocalSmoothing,
    ObservableCoordinate, ObservablePhase, ObservableSettings, ObservableSnapshotBundle,
    ObservableValueTransform, ParticleQuantitySettings, QuantityComputationSettings,
    QuantityEvaluator, QuantitySettings,
};
use numerica::domains::float::{Float, FloatLike};
use serde_json::json;
use spenso::algebra::complex::Complex;
use std::collections::BTreeMap;
use symbolica_utils::serde_defaults::ShowDefaultsGuard;

#[test]
fn event_construction_and_decoding_reject_mismatched_particle_counts() {
    let momentum = FourMomentum::from_args(1.0, 1.0, 0.0, 0.0);
    for incoming in [false, true] {
        let (incoming_momenta, outgoing_momenta) = if incoming {
            (vec![momentum], vec![])
        } else {
            (vec![], vec![momentum])
        };
        assert!(
            Event::new(
                incoming_momenta,
                outgoing_momenta,
                vec![],
                vec![],
                Complex::new(1.0, 0.0),
                EventMetadata::default()
            )
            .is_err()
        );
        let mut encoded = serde_json::to_value(event(1.0, 1.0)).unwrap();
        if incoming {
            encoded["incoming_pdgs"] = json!([11]);
        } else {
            encoded["outgoing_pdgs"] = json!([]);
        }
        assert!(serde_json::from_value::<Event<f64>>(encoded).is_err());
    }
    let original = event(1.0, 1.0);
    let decoded: Event<f64> =
        serde_json::from_value(serde_json::to_value(&original).unwrap()).unwrap();
    assert_eq!(decoded, original);
}

#[test]
fn unsorted_duplicate_clustering_pdgs_do_not_drop_constituents() {
    let unsorted = JetClustering::new(JetAlgorithm::AntiKt, 0.4, 0.0, vec![21, 1, 21]);
    let sorted = JetClustering::new(JetAlgorithm::AntiKt, 0.4, 0.0, vec![1, 21]);
    assert_eq!(unsorted, sorted);
    assert_eq!(unsorted.process_event(&event(1.0, 1.0)).jets.len(), 1);
}

#[test]
fn pseudorapidity_is_scale_independent_and_tiny_collinear_delta_r_is_finite() {
    let eta: QuantitySettings = serde_json::from_value(json!({
        "type": "particle", "pdgs": [1], "quantity": "eta"
    }))
    .unwrap();
    let quantity = QuantityEvaluator::new(&eta, None).unwrap();
    let entries = quantity.evaluate(&event(1.0e-20, 1.0));
    let ObservableCoordinate::Continuous(value) = entries[0].coordinate else {
        panic!("expected continuous eta");
    };
    assert!(value.abs() < 1.0e-14);
    let pair: QuantitySettings = serde_json::from_value(json!({
        "type": "particle", "pdgs": [1], "computation": "pair", "pair_quantity": "DeltaR"
    }))
    .unwrap();
    let event = Event::new(
        vec![],
        vec![
            FourMomentum::from_args(1.0, 1.0e-163, 2.3e-162, 0.0),
            FourMomentum::from_args(1.0, 8.0e-163, 1.84e-161, 0.0),
        ],
        vec![],
        vec![1, 1],
        Complex::new(1.0, 0.0),
        EventMetadata::default(),
    )
    .unwrap();
    let entries = QuantityEvaluator::new(&pair, None)
        .unwrap()
        .evaluate(&event);
    assert!(!entries.is_empty());
    for entry in entries {
        let ObservableCoordinate::Continuous(value) = entry.coordinate else {
            panic!("expected continuous separation");
        };
        assert!(value.is_finite());
        assert!(value.abs() < 1.0e-14);
    }
}

#[test]
fn selectors_reject_nan_and_preserve_arbitrary_precision_bounds() {
    for reduction in ["any_in_range", "all_in_range"] {
        let settings: EventProcessingSettings = serde_json::from_value(json!({
            "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
            "selectors": {"cut": {"quantity": "x", "selector": "value_range", "min": 0.0,
                "max": 1.0, "reduction": reduction}}
        }))
        .unwrap();
        let mut worker = EventProcessingRuntime::from_settings(&settings).unwrap();
        assert!(!worker.process_event(&event(f64::NAN, 1.0)));
        let one = Float::with_val(192, 1);
        let above = one.clone() + one.from_usize(2).pow(60).inv();
        let event = Event::new(
            vec![],
            vec![FourMomentum::from_args(
                one.clone(),
                above,
                one.zero(),
                one.zero(),
            )],
            vec![],
            vec![1],
            Complex::new(one.clone(), one.zero()),
            EventMetadata::default(),
        )
        .unwrap();
        assert!(!worker.process_event(&event));
    }
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
        "selectors": {"cut": {"quantity": "x", "selector": "value_range", "min": 0.0}}
    }))
    .unwrap();
    assert!(
        !EventProcessingRuntime::from_settings(&settings)
            .unwrap()
            .process_event(&event(f64::NAN, 1.0))
    );
}

#[test]
fn show_defaults_preserves_empty_observable_selections() {
    let _guard = ShowDefaultsGuard::new(true);
    let value = serde_json::to_value(settings(None)).unwrap();
    assert_eq!(value["observables"]["x"]["selections"], json!([]));
}

#[test]
fn invalid_pair_ordering_returns_normalization_error() {
    let quantity: QuantitySettings = serde_json::from_value(json!({
        "type": "particle", "pdgs": [1], "computation": "pair", "ordering": "PT"
    }))
    .unwrap();
    assert!(quantity.try_normalized().is_err());
    assert!(QuantityEvaluator::new(&quantity, None).is_err());
}

fn settings(distance: Option<f64>) -> EventProcessingSettings {
    EventProcessingSettings {
        quantities: BTreeMap::from([(
            "x".into(),
            QuantitySettings::Particle(ParticleQuantitySettings {
                pdgs: vec![1],
                computation: QuantityComputationSettings::scalar(FilterQuantity::Px),
            }),
        )]),
        observables: BTreeMap::from([(
            "x".into(),
            ObservableSettings {
                quantity: "x".into(),
                selections: Vec::new(),
                entry_selection: EntrySelection::All,
                entry_index: 0,
                value_transform: ObservableValueTransform::Identity,
                phase: ObservablePhase::Real,
                misbinning_max_normalized_distance: distance,
                covariance: Default::default(),
                local_smoothing: None,
                histogram: HistogramSettings::Continuous(ContinuousHistogramSettings {
                    x_min: 0.0,
                    x_max: 3.0,
                    n_bins: 3,
                    ..ContinuousHistogramSettings::default()
                }),
            },
        )]),
        selectors: BTreeMap::new(),
    }
}

fn event(value: f64, weight: f64) -> Event<f64> {
    Event::new(
        Vec::new(),
        vec![FourMomentum::from_args(4.0, value, 0.0, 0.0)],
        Vec::new(),
        vec![1],
        Complex::new(weight, 0.0),
        EventMetadata::default(),
    )
    .unwrap()
}

fn histogram(distance: Option<f64>, groups: &[&[(f64, f64)]]) -> HistogramSnapshot {
    let mut runtime = EventProcessingRuntime::from_settings(&settings(distance)).unwrap();
    let events = groups
        .iter()
        .map(|group| {
            group
                .iter()
                .map(|&(value, weight)| event(value, weight))
                .collect()
        })
        .collect::<Vec<_>>();
    runtime.accumulate_sample(&events, &1.0).unwrap();
    runtime
        .snapshot_bundle()
        .unwrap()
        .histograms
        .remove("x")
        .unwrap()
}

fn weights(histogram: &HistogramSnapshot) -> Vec<f64> {
    histogram.bins.iter().map(|bin| bin.sum_weights).collect()
}

#[test]
fn misbinning_averages_opposite_sign_adjacent_fills_at_inclusive_threshold() {
    let snapshot = histogram(Some(0.5), &[&[(0.75, 10.0), (1.25, -6.0)]]);
    assert_eq!(weights(&snapshot), [2.0, 2.0, 0.0]);
    assert_eq!(snapshot.sample_count, 1);
    assert_eq!(snapshot.statistics.in_range_entry_count, 2);
    assert_eq!(snapshot.statistics.mitigated_pair_count, 1);
    for bin in &snapshot.bins[..2] {
        assert_eq!(bin.sum_weights_squared, 4.0);
        assert_eq!(bin.entry_count, 1);
        assert_eq!(bin.mitigated_fill_count, 1);
    }
    assert_eq!(
        weights(&histogram(Some(0.499), &[&[(0.75, 10.0), (1.25, -6.0)]])),
        [10.0, -6.0, 0.0]
    );
}

#[test]
fn misbinning_is_group_local_but_moments_are_sample_local() {
    let snapshot = histogram(Some(1.0), &[&[(0.75, 10.0)], &[(1.25, -6.0), (0.5, 2.0)]]);
    assert_eq!(weights(&snapshot), [8.0, -2.0, 0.0]);
    assert_eq!(snapshot.bins[0].sum_weights_squared, 64.0);
    assert_eq!(snapshot.sample_count, 1);
    assert_eq!(snapshot.statistics.mitigated_pair_count, 1);
    let separate = histogram(Some(1.0), &[&[(0.75, 10.0)], &[(1.25, -6.0)]]);
    assert_eq!(weights(&separate), [10.0, -6.0, 0.0]);
    assert_eq!(separate.statistics.mitigated_pair_count, 0);
}

#[test]
fn misbinning_uses_nearest_pair_once_and_preserves_equal_distance_order() {
    let nearest = histogram(Some(1.0), &[&[(0.5, 10.0), (1.25, -6.0), (0.875, 2.0)]]);
    assert_eq!(weights(&nearest), [8.0, -2.0, 0.0]);
    assert_eq!(nearest.statistics.mitigated_pair_count, 1);
    let tied = histogram(Some(1.0), &[&[(0.75, 10.0), (1.25, -6.0), (0.75, 2.0)]]);
    assert_eq!(weights(&tied), [4.0, 2.0, 0.0]);
    assert_eq!(tied.statistics.mitigated_pair_count, 1);
}

#[test]
fn misbinning_keeps_existing_disabled_and_ineligible_cases() {
    for distance in [None, Some(0.0), Some(-1.0), Some(f64::NAN)] {
        assert_eq!(
            weights(&histogram(distance, &[&[(0.75, 10.0), (1.25, -6.0)]])),
            [10.0, -6.0, 0.0]
        );
    }
    for entries in [
        vec![(0.75, 10.0), (1.25, 6.0)],
        vec![(0.75, 10.0), (1.25, 0.0)],
        vec![(0.75, 10.0), (0.875, -6.0)],
        vec![(0.75, 10.0), (2.25, -6.0)],
        vec![(-0.25, 10.0), (0.25, -6.0)],
        vec![(2.75, 10.0), (3.25, -6.0)],
    ] {
        assert_eq!(
            histogram(Some(f64::INFINITY), &[&entries])
                .statistics
                .mitigated_pair_count,
            0
        );
    }
    assert_eq!(
        weights(&histogram(
            Some(f64::INFINITY),
            &[&[(0.25, 10.0), (1.75, -6.0)]]
        )),
        [2.0, 2.0, 0.0]
    );
}

#[test]
fn mitigated_statistics_survive_snapshot_merge_rebin_and_resume() {
    let definitions = settings(Some(0.5));
    let mut runtime = EventProcessingRuntime::from_settings(&definitions).unwrap();
    let groups = vec![vec![event(0.75, 10.0), event(1.25, -6.0)]];
    runtime.accumulate_sample(&groups, &1.0).unwrap();
    runtime.accumulate_sample(&groups, &0.0).unwrap();
    let original = runtime.snapshot_bundle().unwrap();
    let restored: ObservableSnapshotBundle =
        serde_json::from_str(&serde_json::to_string(&original).unwrap()).unwrap();
    let mut resumed = EventProcessingRuntime::from_settings(&definitions).unwrap();
    resumed.restore_snapshot_bundle(&restored).unwrap();
    resumed.accumulate_sample(&groups, &-2.0).unwrap();
    runtime.accumulate_sample(&groups, &-2.0).unwrap();
    assert_eq!(
        resumed.snapshot_bundle().unwrap(),
        runtime.snapshot_bundle().unwrap()
    );
    let snapshot = resumed.snapshot_bundle().unwrap();
    let histogram = &snapshot.histograms["x"];
    assert_eq!(histogram.sample_count, 3);
    assert_eq!(histogram.statistics.mitigated_pair_count, 2);
    assert_eq!(histogram.bins[0].sum_weights_squared, 20.0);
    let mut merged = original.clone();
    merged.merge_in_place(&original).unwrap();
    assert_eq!(merged.histograms["x"].statistics.mitigated_pair_count, 2);
    assert_eq!(merged.histograms["x"].bins[0].mitigated_fill_count, 2);
    assert_eq!(
        histogram.rebin(3).unwrap().statistics.mitigated_pair_count,
        2
    );
}

#[test]
fn deserialized_events_need_no_generator_preparation_or_shared_cache() {
    let event: Event<f64> =
        serde_json::from_str(&serde_json::to_string(&event(0.75, 1.0)).unwrap()).unwrap();
    for pdgs in [vec![1], vec![2], vec![1]] {
        let quantity = QuantitySettings::Jet(JetQuantitySettings {
            clustering: JetClusteringSettings {
                clustered_pdgs: Some(pdgs.clone()),
                ..JetClusteringSettings::default()
            },
            computation: QuantityComputationSettings::scalar(FilterQuantity::PT),
        });
        let evaluator = QuantityEvaluator::new(&quantity, None).unwrap();
        let entries = evaluator.evaluate(&event);
        if pdgs == [1] {
            assert!(matches!(
                entries[0].coordinate,
                ObservableCoordinate::Continuous(0.75)
            ));
        } else {
            assert!(entries.is_empty());
        }
    }
}

#[test]
fn settings_round_trip_preserves_misbinning_and_shared_default_policy() {
    let definitions = settings(Some(0.5));
    let encoded = serde_json::to_string(&definitions).unwrap();
    assert!(encoded.contains("misbinning_max_normalized_distance"));
    let decoded = serde_json::from_str(&encoded).unwrap();
    let mut runtime = EventProcessingRuntime::from_settings(&decoded).unwrap();
    runtime
        .accumulate_sample(&[vec![event(0.75, 10.0), event(1.25, -6.0)]], &1.0)
        .unwrap();
    assert_eq!(
        runtime.snapshot_bundle().unwrap().histograms["x"]
            .statistics
            .mitigated_pair_count,
        1
    );
}

#[test]
fn quantity_and_weight_scaling_retain_arbitrary_precision_until_histogramming() {
    let one = Float::with_val(192, 1);
    let two = one.from_usize(2);
    let value = one.clone() + two.pow(100).inv();
    let coefficient = two.pow(2000);
    let event = Event::new(
        Vec::new(),
        vec![FourMomentum::from_args(
            one.clone(),
            value.clone(),
            one.zero(),
            one.zero(),
        )],
        Vec::new(),
        vec![1],
        Complex::new(coefficient.inv(), one.zero()),
        EventMetadata::default(),
    )
    .unwrap();
    let definitions = settings(None);
    let quantity = QuantityEvaluator::new(&definitions.quantities["x"], None).unwrap();
    let entries = quantity.evaluate(&event);
    let ObservableCoordinate::Continuous(projected) = &entries[0].coordinate else {
        panic!("continuous quantity")
    };
    assert_eq!(projected, &value);
    assert_eq!(projected.get_precision(), 192);
    assert_ne!(projected, &one);
    let mut runtime = EventProcessingRuntime::from_settings(&definitions).unwrap();
    runtime
        .accumulate_sample(&[vec![event]], &coefficient)
        .unwrap();
    assert_eq!(
        runtime.snapshot_bundle().unwrap().histograms["x"].bins[1].sum_weights,
        1.0
    );
}

#[test]
fn misbinning_audit_can_amplify_sample_bin_errors() {
    let contributions = [
        (127.0 / 128.0, 1024.0),
        (129.0 / 128.0, -1024.0),
        (0.5, -1023.0),
        (1.5, 1025.0),
    ];
    for group_size in [2, 4] {
        let groups = contributions
            .chunks(group_size)
            .map(|group| {
                group
                    .iter()
                    .map(|&(value, weight)| event(value, weight))
                    .collect()
            })
            .collect::<Vec<_>>();
        let [(plain_first, plain), (mitigated_first, mitigated)] =
            [None, Some(1.0 / 32.0)].map(|distance| {
                let mut runtime =
                    EventProcessingRuntime::from_settings(&settings(distance)).unwrap();
                runtime.accumulate_sample(&groups, &1.0).unwrap();
                let first = runtime
                    .snapshot_bundle()
                    .unwrap()
                    .histograms
                    .remove("x")
                    .unwrap();
                runtime.accumulate_sample(&groups, &-1.0).unwrap();
                (
                    first,
                    runtime
                        .snapshot_bundle()
                        .unwrap()
                        .histograms
                        .remove("x")
                        .unwrap(),
                )
            });
        assert_eq!(weights(&plain_first), [1.0, 1.0, 0.0]);
        assert_eq!(weights(&mitigated_first), [-1023.0, 1025.0, 0.0]);
        assert_eq!(weights(&plain_first).iter().sum::<f64>(), 2.0);
        assert_eq!(weights(&mitigated_first).iter().sum::<f64>(), 2.0);
        assert_eq!(plain.sample_count, 2);
        assert_eq!(mitigated.sample_count, 2);
        assert_eq!(weights(&plain), [0.0, 0.0, 0.0]);
        assert_eq!(weights(&mitigated), [0.0, 0.0, 0.0]);
        assert_eq!(plain.bins[0].error(2), 1.0);
        assert_eq!(plain.bins[1].error(2), 1.0);
        assert_eq!(mitigated.bins[0].error(2), 1023.0);
        assert_eq!(mitigated.bins[1].error(2), 1025.0);
        println!(
            "group_size={group_size}: sample {:?} -> {:?}; two-draw standard errors [1, 1] -> [1023, 1025]",
            weights(&plain_first),
            weights(&mitigated_first)
        );
    }
}

#[test]
fn misbinning_audit_bias_survives_more_samples() {
    let groups = vec![vec![event(127.0 / 128.0, 2.0), event(129.0 / 128.0, -2.0)]];
    for sample_count in [2, 1024] {
        let [plain, mitigated] = [None, Some(1.0 / 32.0)].map(|distance| {
            let mut runtime = EventProcessingRuntime::from_settings(&settings(distance)).unwrap();
            for _ in 0..sample_count {
                runtime.accumulate_sample(&groups, &1.0).unwrap();
            }
            runtime
                .snapshot_bundle()
                .unwrap()
                .histograms
                .remove("x")
                .unwrap()
        });
        assert_eq!(plain.bins[0].average(sample_count), 2.0);
        assert_eq!(plain.bins[1].average(sample_count), -2.0);
        assert_eq!(mitigated.bins[0].average(sample_count), 0.0);
        assert_eq!(mitigated.bins[1].average(sample_count), 0.0);
        assert_eq!(plain.bins[0].error(sample_count), 0.0);
        assert_eq!(mitigated.bins[0].error(sample_count), 0.0);
        println!("samples={sample_count}: bin means [2, -2] -> [0, 0], with zero reported error");
    }
}

#[test]
fn misbinning_audit_can_enlarge_and_reverse_the_smaller_weight() {
    let contributions = [(127.0 / 128.0, 1024.0), (129.0 / 128.0, -1.0)];
    let plain = histogram(None, &[&contributions]);
    let mitigated = histogram(Some(1.0 / 32.0), &[&contributions]);
    assert_eq!(weights(&plain), [1024.0, -1.0, 0.0]);
    assert_eq!(weights(&mitigated), [511.5, 511.5, 0.0]);
    println!("unequal weights: [1024, -1] -> [511.5, 511.5]");
}

#[test]
fn misbinning_audit_depends_on_event_order_for_equal_distances() {
    let first_order = [
        (127.0 / 128.0, 10.0),
        (129.0 / 128.0, -6.0),
        (127.0 / 128.0, 2.0),
    ];
    let second_order = [first_order[2], first_order[1], first_order[0]];
    let plain_first = histogram(None, &[&first_order]);
    let plain_second = histogram(None, &[&second_order]);
    assert_eq!(weights(&plain_first), weights(&plain_second));
    let mitigated_first = histogram(Some(1.0 / 32.0), &[&first_order]);
    let mitigated_second = histogram(Some(1.0 / 32.0), &[&second_order]);
    assert_eq!(weights(&mitigated_first), [4.0, 2.0, 0.0]);
    assert_eq!(weights(&mitigated_second), [8.0, -2.0, 0.0]);
    println!("reordered identical events: [4, 2] -> [8, -2]");
}

#[test]
fn misbinning_audit_depends_on_splitting_an_identical_event() {
    let original = [(127.0 / 128.0, 10.0), (129.0 / 128.0, -10.0)];
    let split = [
        (127.0 / 128.0, 5.0),
        (127.0 / 128.0, 5.0),
        (129.0 / 128.0, -10.0),
    ];
    assert_eq!(
        weights(&histogram(None, &[&original])),
        weights(&histogram(None, &[&split]))
    );
    let mitigated_original = histogram(Some(1.0 / 32.0), &[&original]);
    let mitigated_split = histogram(Some(1.0 / 32.0), &[&split]);
    assert_eq!(weights(&mitigated_original), [0.0, 0.0, 0.0]);
    assert_eq!(weights(&mitigated_split), [2.5, -2.5, 0.0]);
    println!("splitting +10 into two identical +5 events: [0, 0] -> [2.5, -2.5]");
}

#[test]
fn misbinning_rebin_retains_inclusive_sample_moments() {
    let groups = vec![vec![event(127.0 / 128.0, 10.0), event(129.0 / 128.0, -6.0)]];
    for distance in [None, Some(1.0 / 32.0)] {
        let mut fine = EventProcessingRuntime::from_settings(&settings(distance)).unwrap();
        let mut coarse_settings = settings(distance);
        let HistogramSettings::Continuous(histogram) =
            &mut coarse_settings.observables.get_mut("x").unwrap().histogram
        else {
            panic!("continuous histogram expected");
        };
        histogram.n_bins = 1;
        let mut coarse = EventProcessingRuntime::from_settings(&coarse_settings).unwrap();
        for coefficient in [1.0, -1.0] {
            fine.accumulate_sample(&groups, &coefficient).unwrap();
            coarse.accumulate_sample(&groups, &coefficient).unwrap();
        }
        let rebinned = fine.snapshot_bundle().unwrap().histograms["x"]
            .rebin(3)
            .unwrap();
        let direct = coarse
            .snapshot_bundle()
            .unwrap()
            .histograms
            .remove("x")
            .unwrap();
        assert_eq!(weights(&rebinned), weights(&direct));
        assert_eq!(rebinned.bins[0].sum_weights_squared, 32.0);
        assert_eq!(direct.bins[0].sum_weights_squared, 32.0);
        assert_eq!(direct.bins[0].error(2), 4.0);
        println!(
            "distance={distance:?}: rebinned error={} versus directly accumulated error={}",
            rebinned.bins[0].error(2),
            direct.bins[0].error(2)
        );
    }
}

#[test]
fn local_smoothing_is_sample_local_and_independent_of_event_splitting() {
    let mut definitions = settings(None);
    let observable = definitions.observables.get_mut("x").unwrap();
    observable.covariance = CovarianceMode::Full;
    observable.local_smoothing = Some(LocalSmoothing { lambda: 0.25 });
    let mut unsplit = EventProcessingRuntime::from_settings(&definitions).unwrap();
    let mut split = EventProcessingRuntime::from_settings(&definitions).unwrap();
    let mut worker = unsplit.cleared_observable_clone();
    let unsplit_groups = vec![vec![event(0.75, 10.0), event(1.25, -6.0)]];
    let split_groups = vec![
        vec![event(1.25, -6.0)],
        vec![event(0.75, 5.0), event(0.75, 5.0)],
    ];
    for coefficient in [1.0, -1.0, 0.0] {
        unsplit
            .accumulate_sample(&unsplit_groups, &coefficient)
            .unwrap();
        split
            .accumulate_sample(&split_groups, &coefficient)
            .unwrap();
    }
    let left = &unsplit.snapshot_bundle().unwrap().histograms["x"];
    let right = &split.snapshot_bundle().unwrap().histograms["x"];
    for left_index in 0..3 {
        assert_eq!(
            left.bins[left_index].sum_weights_squared,
            right.bins[left_index].sum_weights_squared
        );
        for right_index in 0..3 {
            assert_eq!(
                left.covariance(left_index, right_index).unwrap(),
                right.covariance(left_index, right_index).unwrap()
            );
        }
    }
    worker.accumulate_sample(&unsplit_groups, &2.0).unwrap();
    let mut reference = EventProcessingRuntime::from_settings(&definitions).unwrap();
    reference
        .restore_snapshot_bundle(&unsplit.snapshot_bundle().unwrap())
        .unwrap();
    reference.accumulate_sample(&unsplit_groups, &2.0).unwrap();
    let bundle = worker.take_delta();
    unsplit.merge_delta(&bundle).unwrap();
    unsplit.update_results(0).unwrap();
    assert_eq!(
        unsplit.snapshot_bundle().unwrap(),
        reference.snapshot_bundle().unwrap()
    );
    let rebinned = unsplit.snapshot_bundle().unwrap().histograms["x"]
        .rebin(3)
        .unwrap();
    assert_eq!(rebinned.bins[0].sum_weights_squared, 96.0);
    definitions
        .observables
        .get_mut("x")
        .unwrap()
        .misbinning_max_normalized_distance = Some(0.1);
    assert!(EventProcessingRuntime::from_settings(&definitions).is_err());
}
