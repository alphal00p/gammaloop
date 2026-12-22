use bincode::{config, serde as bincode_serde};
use feynkit_kinematics::FourMomentum;
use feynkit_observables::{
    Event, EventMetadata, EventProcessingSettings, HistogramEstimator, HistogramSnapshot,
    ObservableBundleDefinition, ObservableError, ObservableSettings, ObservableValueTransform,
};
use serde_json::json;
use spenso::algebra::complex::Complex;
use std::slice;

fn event(parity: f64, weight: f64) -> Event<f64> {
    let transverse = parity * (1.0_f64 - 0.01_f64.powi(2)).sqrt();
    let longitudinal = parity * 0.01;
    Event::new(
        vec![
            FourMomentum::from_args(1.0, 0.0, 0.0, -1.0),
            FourMomentum::from_args(1.0, 0.0, 0.0, 1.0),
        ],
        vec![
            FourMomentum::from_args(1.0, transverse, 0.0, longitudinal),
            FourMomentum::from_args(1.0, -transverse, 0.0, -longitudinal),
        ],
        vec![-11, 11],
        vec![5, -5],
        Complex::new(weight, 0.0),
        EventMetadata::default(),
    )
    .unwrap()
}

#[test]
fn separate_groups_preserve_draw_covariance_without_cross_group_clustering() {
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities": {
            "cos_theta": {"type": "particle", "pdgs": [5], "quantity": "CosTheta"}
        },
        "observables": {
            "cos_theta": {
                "quantity": "cos_theta",
                "x_min": -1.0,
                "x_max": 1.0,
                "n_bins": 2,
                "misbinning_max_normalized_distance": 0.1,
                "covariance": {"type": "full"}
            }
        }
    }))
    .unwrap();
    let definition = ObservableBundleDefinition::new(&settings).unwrap();
    let groups = vec![
        vec![event(-1.0, 6.0), event(-1.0, -2.0)],
        vec![event(1.0, -3.0), event(1.0, 1.0)],
    ];
    let mut worker = definition.worker();
    worker.accumulate_sample(&groups, &1.0).unwrap();
    let delta = worker.take_delta();
    assert_eq!(delta.sample_count(), 1);
    let cross = &delta.histograms()[0].cross_moments;
    assert_eq!(cross.len(), 1);
    assert_eq!((cross[0].left, cross[0].right), (0, 1));
    assert_eq!(cross[0].sum_products, -8.0);
    assert_eq!(cross[0].centered.count(), 1);

    let mut receiver = definition.accumulator();
    receiver.merge_delta(&delta).unwrap();
    let snapshot = receiver.snapshot_bundle();
    let histogram = &snapshot.histograms["cos_theta"];
    assert_eq!(histogram.sample_count, 1);
    assert_eq!(histogram.statistics.in_range_entry_count, 4.0);
    assert_eq!(histogram.statistics.mitigated_cluster_count, 2);
    for (bin, expected_weight) in histogram.bins.iter().zip([4.0, -2.0]) {
        assert_eq!(bin.sum_weights, expected_weight);
        assert_eq!(bin.sum_weights_squared, expected_weight * expected_weight);
        assert_eq!(bin.entry_count, 2.0);
        assert_eq!(bin.mitigated_fill_count, 2);
    }
    assert!(matches!(
        histogram.covariance(0, 1),
        Err(ObservableError::InsufficientSamples { samples: 1 })
    ));

    worker.accumulate_sample(&[], &1.0).unwrap();
    receiver.merge_delta(&worker.take_delta()).unwrap();
    let snapshot = receiver.snapshot_bundle();
    let histogram = &snapshot.histograms["cos_theta"];
    assert_eq!(histogram.sample_count, 2);
    assert_eq!(histogram.variance(0).unwrap(), 4.0);
    assert_eq!(histogram.variance(1).unwrap(), 1.0);
    assert_eq!(histogram.covariance(0, 1).unwrap(), -2.0);
    assert_eq!(histogram.integral(0..2).unwrap().error, Some(1.0));

    let flattened = groups.into_iter().flatten().collect();
    let mut control = definition.worker();
    control.accumulate_sample(&[flattened], &1.0).unwrap();
    let snapshot = control.snapshot_bundle().unwrap();
    let histogram = &snapshot.histograms["cos_theta"];
    assert_eq!(histogram.sample_count, 1);
    assert_eq!(histogram.statistics.mitigated_cluster_count, 1);
    assert!(
        histogram
            .bins
            .iter()
            .all(|bin| bin.mitigated_fill_count == 2)
    );
    assert_eq!(histogram.bins[0].sum_weights, 1.0);
    assert_eq!(histogram.bins[1].sum_weights, 1.0);
}

fn cluster_settings() -> EventProcessingSettings {
    serde_json::from_value(json!({
        "quantities": {"x": {"type": "particle", "pdgs": [5], "quantity": "Px"}},
        "observables": {"x": {"quantity": "x", "x_min": 0.0, "x_max": 4.0, "n_bins": 2,
            "misbinning_max_normalized_distance": 0.5,
            "covariance": {"type":"full"}}}
    }))
    .unwrap()
}

fn weighted_entry(coordinate: f64, weight: f64) -> Event<f64> {
    Event::new(
        vec![],
        vec![FourMomentum::from_args(8.0, coordinate, 0., 0.)],
        vec![],
        vec![5],
        Complex::new(weight, 0.),
        EventMetadata::default(),
    )
    .unwrap()
}

#[test]
fn clusters_use_strict_transitive_links_multiplicities_and_flow_bins() {
    let definition = ObservableBundleDefinition::new(&cluster_settings()).unwrap();
    let mut group: Vec<_> = [
        (3.5, 8.),
        (0.25, 0.),
        (-0.5, 3.),
        (2.5, 4.),
        (4.25, 4.),
        (1., 8.),
        (1.75, -5.),
    ]
    .map(|(value, weight)| weighted_entry(value, weight))
    .into();
    let mut worker = definition.worker();
    let sample = worker.prepare_sample(slice::from_ref(&group), &1.).unwrap();
    group.reverse();
    assert_eq!(sample, worker.prepare_sample(&[group], &1.).unwrap());
    worker.accumulate_contribution(&sample).unwrap();
    worker.accumulate_sample(&[], &1.).unwrap();
    let snapshot = worker.snapshot_bundle().unwrap();
    let hist = &snapshot.histograms["x"];
    assert_eq!(hist.sample_count, 2);
    assert_eq!(hist.statistics.mitigated_cluster_count, 2);
    assert_eq!(hist.statistics.in_range_entry_count, 5.0);
    for (bin, weight, count) in [
        (&hist.underflow_bin, 2., 1),
        (&hist.bins[0], 6., 3),
        (&hist.bins[1], 8., 2),
        (&hist.overflow_bin, 6., 1),
    ] {
        assert_eq!(bin.sum_weights, weight);
        assert_eq!(bin.sum_weights_squared, weight * weight);
        assert_eq!(bin.entry_count, count as f64);
        assert_eq!(bin.mitigated_fill_count, count);
    }
    assert_eq!(hist.covariance(0, 1).unwrap(), 12.);
    assert_eq!(hist.integral_including_flows().unwrap().mean, Some(11.));
    let estimator = HistogramEstimator::ClusterMisbinning {
        max_normalized_distance: 0.5,
    };
    assert_eq!(
        hist.rebin(2).unwrap().statistical_status().estimator,
        estimator
    );
    let bytes = bincode_serde::encode_to_vec(hist, config::standard()).unwrap();
    let (restored, consumed): (HistogramSnapshot, _) =
        bincode_serde::decode_from_slice(&bytes, config::standard()).unwrap();
    assert_eq!(consumed, bytes.len());
    assert_eq!(restored, *hist);
}

#[test]
fn clusters_preserve_a_small_residual_and_keep_equal_cutoff_links_separate() {
    let definition = ObservableBundleDefinition::new(&cluster_settings()).unwrap();
    let mut worker = definition.worker();
    worker
        .accumulate_sample(
            &[vec![
                weighted_entry(1.75, 1e16),
                weighted_entry(2., 1.),
                weighted_entry(2.25, -1e16),
                weighted_entry(3.25, -3.),
            ]],
            &1.,
        )
        .unwrap();
    let hist = &worker.snapshot_bundle().unwrap().histograms["x"];
    assert_eq!(hist.bins[0].sum_weights, 1. / 3.);
    assert_eq!(hist.bins[1].sum_weights, 2. / 3. - 3.);
    assert_eq!(hist.bins[1].mitigated_fill_count, 2);
}

#[test]
fn cluster_links_use_transformed_coordinates() {
    let mut settings = cluster_settings();
    let observable = settings.observables.get_mut("x").unwrap();
    observable.value_transform = ObservableValueTransform::Log10;
    let definition = ObservableBundleDefinition::new(&settings).unwrap();
    let mut worker = definition.worker();
    worker
        .accumulate_sample(
            &[vec![weighted_entry(80., 5.), weighted_entry(120., -1.)]],
            &1.,
        )
        .unwrap();
    let hist = &worker.snapshot_bundle().unwrap().histograms["x"];
    assert_eq!(hist.bins[0].sum_weights, 2.);
    assert_eq!(hist.bins[1].sum_weights, 2.);
}

#[test]
fn cluster_settings_check_the_distance_and_keep_distinct_estimator_identities() {
    let mut settings = cluster_settings();
    for distance in [
        Some(-1.),
        Some(f64::NEG_INFINITY),
        Some(f64::INFINITY),
        Some(f64::NAN),
    ] {
        settings
            .observables
            .get_mut("x")
            .unwrap()
            .misbinning_max_normalized_distance = distance;
        assert!(ObservableBundleDefinition::new(&settings).is_err());
        assert!(settings.observables["x"].estimate_memory(None).is_err());
    }
    settings
        .observables
        .get_mut("x")
        .unwrap()
        .misbinning_max_normalized_distance = Some(0.);
    let mut disabled = ObservableBundleDefinition::new(&settings).unwrap().worker();
    disabled
        .accumulate_sample(
            &[vec![weighted_entry(1.875, 5.), weighted_entry(2.125, -1.)]],
            &1.,
        )
        .unwrap();
    let hist = &disabled.snapshot_bundle().unwrap().histograms["x"];
    assert_eq!(hist.bins[0].sum_weights, 5.);
    assert_eq!(hist.bins[1].sum_weights, -1.);
    let mut cluster = cluster_settings();
    let mut disabled = cluster.clone();
    disabled
        .observables
        .get_mut("x")
        .unwrap()
        .misbinning_max_normalized_distance = None;
    assert_eq!(
        ObservableBundleDefinition::new(&settings).unwrap().id(),
        ObservableBundleDefinition::new(&disabled).unwrap().id()
    );
    let schema = serde_json::to_value(schemars::schema_for!(ObservableSettings)).unwrap();
    assert!(schema["properties"].get("misbinning_mode").is_none());
    assert!(
        schema["properties"]
            .get("misbinning_max_normalized_distance")
            .is_some()
    );
    let absent = serde_json::json!({"quantity": "x", "n_bins": 2});
    for value in [json!("legacy"), json!("cluster"), json!(null)] {
        let mut retired = absent.clone();
        retired["misbinning_mode"] = value;
        let error = serde_json::from_value::<ObservableSettings>(retired).unwrap_err();
        assert!(
            error
                .to_string()
                .contains("unknown field `misbinning_mode`")
        );
    }
    for invalid in ["-0.01", "nan", "inf", "-inf"] {
        assert!(
            toml::from_str::<ObservableSettings>(&format!(
                "quantity='x'\nmisbinning_max_normalized_distance={invalid}"
            ))
            .is_err()
        );
    }
    let mut json = serde_json::to_value(&cluster).unwrap();
    json["observables"]["x"]["local_smoothing"] = json!(null);
    assert!(serde_json::from_value::<EventProcessingSettings>(json.clone()).is_err());
    json["observables"]["x"]["local_smoothing"] = json!({"lambda":0.125});
    assert!(serde_json::from_value::<EventProcessingSettings>(json).is_err());
    cluster.observables.get_mut("x").unwrap().histogram =
        serde_json::from_value(json!({"quantity":"x","kind":"discrete","domain":{"type":"explicit_range","min":0,"max":1}}))
            .map(|settings: ObservableSettings| settings.histogram).unwrap();
    assert!(cluster.observables["x"].estimate_memory(None).is_err());
}

#[test]
fn cluster_mean_recovers_from_overflowing_intermediate_cut_sums() {
    let mut worker = ObservableBundleDefinition::new(&cluster_settings())
        .unwrap()
        .worker();
    let group = [
        (1.5, 1e308),
        (1.75, 1e308),
        (2., -1e308),
        (2.25, -1e308),
        (2.5, 10.),
    ]
    .map(|(position, weight)| weighted_entry(position, weight))
    .into();
    worker.accumulate_sample(&[group], &1.).unwrap();
    let hist = &worker.snapshot_bundle().unwrap().histograms["x"];
    assert_eq!(hist.bins[0].sum_weights, 4.);
    assert_eq!(hist.bins[1].sum_weights, 6.);
}
