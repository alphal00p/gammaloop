use feynkit_kinematics::FourMomentum;
use feynkit_observables::{
    Event, EventMetadata, EventProcessingSettings, ObservableBundleDefinition, ObservableError,
};
use serde_json::json;
use spenso::algebra::complex::Complex;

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
fn antithetic_groups_preserve_draw_covariance_without_cross_group_pairing() {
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
    assert_eq!(histogram.statistics.in_range_entry_count, 4);
    assert_eq!(histogram.statistics.mitigated_pair_count, 0);
    for (bin, expected_weight) in histogram.bins.iter().zip([4.0, -2.0]) {
        assert_eq!(bin.sum_weights, expected_weight);
        assert_eq!(bin.sum_weights_squared, expected_weight * expected_weight);
        assert_eq!(bin.entry_count, 2);
        assert_eq!(bin.mitigated_fill_count, 0);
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
    assert_eq!(histogram.statistics.mitigated_pair_count, 2);
    assert_eq!(histogram.bins[0].sum_weights, 1.0);
    assert_eq!(histogram.bins[1].sum_weights, 1.0);
}
