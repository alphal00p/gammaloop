use bincode::config;
use bincode::serde as bincode_serde;
use feynkit_observables::{
    ContinuousHistogramConfig, CovarianceMode, DiscreteBinOrdering, EventProcessingSettings,
    HistogramAccumulatorState, HistogramEstimator, HistogramSnapshot, LocalSmoothing,
    ObservableBundleDefinition, ObservableError, ObservablePhase, ObservableSettings,
    ObservableValueTransform, UncertaintyStatus,
};
use serde_json::json;
use support::{RawSecondMoments, assert_statistics_close};

pub mod support;

fn histogram(
    bins: usize,
    mode: CovarianceMode,
    smoothing: Option<LocalSmoothing>,
) -> HistogramAccumulatorState {
    let mut histogram = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
        title: "test".into(),
        type_description: "AL".into(),
        phase: ObservablePhase::Real,
        value_transform: ObservableValueTransform::Identity,
        x_min: 0.0,
        x_max: bins as f64,
        log_x_axis: false,
        log_y_axis: false,
        n_bins: bins,
    })
    .unwrap();
    histogram.configure_statistics(mode, smoothing).unwrap();
    histogram
}

fn fill(histogram: &mut HistogramAccumulatorState, weights: &[f64]) {
    histogram
        .fill_continuous_sample(
            &weights
                .iter()
                .enumerate()
                .map(|(index, weight)| (index as f64 + 0.5, *weight))
                .collect::<Vec<_>>(),
        )
        .unwrap();
}

fn close(left: f64, right: f64) {
    assert!(
        (left - right).abs() < 1e-10 * left.abs().max(right.abs()).max(1.0),
        "{left} != {right}"
    );
}

fn samples() -> [[f64; 4]; 4] {
    [
        [2.0, -3.0, 1.0, 5.0],
        [-1.0, 4.0, 2.0, -6.0],
        [0.0; 4],
        [3.0, -1.0, -2.0, 4.0],
    ]
}

#[test]
fn full_covariance_matches_sample_oracle_and_includes_empty_samples_and_flows() {
    let mut state = histogram(4, CovarianceMode::Full, None);
    let samples = samples();
    for weights in samples {
        state
            .fill_continuous_sample(&[
                (0.25, weights[0] + 100.0),
                (0.75, -100.0),
                (1.5, weights[1]),
                (2.5, weights[2]),
                (3.5, weights[3]),
                (-1.0, weights[0]),
                (5.0, -weights[1]),
            ])
            .unwrap();
    }
    state.fill_continuous_sample(&[]).unwrap();
    let snapshot = state.snapshot();
    for left in 0..6 {
        for right in 0..6 {
            let sample_weight = |weights: &[f64; 4], index| match index {
                4 => weights[0],
                5 => -weights[1],
                _ => weights[index],
            };
            let left_sum = samples
                .iter()
                .map(|sample| sample_weight(sample, left))
                .sum::<f64>();
            let right_sum = samples
                .iter()
                .map(|sample| sample_weight(sample, right))
                .sum::<f64>();
            let products = samples
                .iter()
                .map(|sample| sample_weight(sample, left) * sample_weight(sample, right))
                .sum::<f64>();
            close(
                snapshot.covariance(left, right).unwrap(),
                (products - left_sum * right_sum / 5.0) / 20.0,
            );
        }
    }
    let all = snapshot.integral_including_flows().unwrap();
    let coarse = snapshot.rebin(2).unwrap();
    close(
        coarse.covariance(2, 3).unwrap(),
        snapshot.covariance(4, 5).unwrap(),
    );
    close(
        coarse.covariance(0, 2).unwrap(),
        snapshot.covariance(0, 4).unwrap() + snapshot.covariance(1, 4).unwrap(),
    );
    let mut direct = histogram(1, CovarianceMode::None, None);
    for weights in samples {
        fill(
            &mut direct,
            &[weights.iter().sum::<f64>() + weights[0] - weights[1]],
        );
    }
    fill(&mut direct, &[0.0]);
    close(all.error.unwrap(), direct.snapshot().bins[0].error(5));
}

#[test]
fn rebin_propagates_covariance_and_preserves_source_and_repeated_operations() {
    let mut state = histogram(4, CovarianceMode::Full, None);
    let mut direct = histogram(2, CovarianceMode::Full, None);
    for weights in samples() {
        fill(&mut state, &weights);
        fill(
            &mut direct,
            &[weights[0] + weights[1], weights[2] + weights[3]],
        );
    }
    let source = state.snapshot();
    let original = source.clone();
    let coarse = source.rebin(2).unwrap();
    assert_eq!(source, original);
    for left in 0..2 {
        assert_eq!(
            coarse.bins[left].sum_weights_squared,
            direct.snapshot().bins[left].sum_weights_squared
        );
        for right in 0..2 {
            close(
                coarse.covariance(left, right).unwrap(),
                direct.snapshot().covariance(left, right).unwrap(),
            );
        }
    }
    assert_eq!(coarse.rebin(2).unwrap().bins, source.rebin(4).unwrap().bins);
    assert!(matches!(
        coarse.into_accumulator_state(),
        Err(ObservableError::DerivedObservable)
    ));
    let uneven = source.rebin_to_edges(&[0.0, 1.0, 4.0]).unwrap();
    assert_eq!(uneven.bins[1].x_min, Some(1.0));
    assert_eq!(uneven.bins[1].x_max, Some(4.0));
    assert_eq!(uneven.rebin(2).unwrap().bins, source.rebin(4).unwrap().bins);
    assert!(source.rebin_to_edges(&[0.0, 1.5, 4.0]).is_err());
}

#[test]
fn banded_coverage_is_not_reset_after_rebinning() {
    let mut banded = histogram(
        8,
        CovarianceMode::Banded {
            max_bin_distance: 1,
        },
        None,
    );
    for sign in [1.0, -1.0] {
        fill(&mut banded, &[sign; 8]);
    }
    let source = banded.snapshot();
    let coarse = source.rebin(2).unwrap();
    assert_eq!(coarse.variance(0).unwrap(), 4.0);
    assert!(matches!(
        source.covariance(0, 2),
        Err(ObservableError::MissingCovariance { .. })
    ));
    assert!(matches!(
        coarse.covariance(0, 1),
        Err(ObservableError::MissingCovariance { .. })
    ));
    assert!(matches!(
        coarse.rebin(2),
        Err(ObservableError::UnsupportedRebinning { .. })
    ));
    assert_eq!(coarse.rebin(4).unwrap().variance(0).unwrap(), 64.0);
}

#[test]
fn dyadic_moments_support_aligned_repeated_merges_not_arbitrary_unions() {
    for count in [5, 8] {
        let mut dyadic = histogram(count, CovarianceMode::Dyadic, None);
        let mut full = histogram(count, CovarianceMode::Full, None);
        for sign in [1.0, -1.0, 2.0] {
            let values = (0..count)
                .map(|index| sign * (index as f64 - 2.0))
                .collect::<Vec<_>>();
            fill(&mut dyadic, &values);
            fill(&mut full, &values);
        }
        let edges = if count == 5 {
            vec![0, 2, 4, 5]
        } else {
            vec![0, 2, 4, 6, 8]
        };
        let coarse = dyadic.snapshot().rebin_at(&edges).unwrap();
        assert_statistics_close(
            &coarse.bins,
            &full.snapshot().rebin_at(&edges).unwrap().bins,
            Some(coarse.sample_count),
            RawSecondMoments::Reconstructed,
        );
        assert_statistics_close(
            &coarse.rebin_at(&[0, 2, edges.len() - 1]).unwrap().bins,
            &full.snapshot().rebin_at(&[0, 4, count]).unwrap().bins,
            Some(coarse.sample_count),
            RawSecondMoments::Reconstructed,
        );
        assert!(matches!(
            dyadic.snapshot().rebin_at(&[0, 1, 3, count]),
            Err(ObservableError::UnsupportedRebinning { .. })
        ));
    }
}

#[test]
fn covariance_disabled_retains_marginal_errors_and_inclusive_integral() {
    let mut state = histogram(4, CovarianceMode::None, None);
    for weights in samples() {
        fill(&mut state, &weights);
    }
    let snapshot = state.snapshot();
    assert_eq!(
        snapshot.statistical_status().marginal_uncertainties,
        UncertaintyStatus::Available
    );
    assert!(snapshot.rebin(2).is_err());
    assert!(snapshot.covariance(0, 1).is_err());
    assert!(snapshot.rebin(4).is_ok());
    assert_eq!(
        snapshot.integral(0..4).unwrap().error,
        Some(snapshot.rebin(4).unwrap().bins[0].error(4))
    );
}

#[test]
fn smoothing_uses_complete_samples_and_preserves_sum_and_flow_bins() {
    let mut state = histogram(
        4,
        CovarianceMode::Full,
        Some(LocalSmoothing { lambda: 0.25 }),
    );
    let mut direct = histogram(4, CovarianceMode::Full, None);
    for weights in samples() {
        let smoothed = [
            0.75 * weights[0] + 0.25 * weights[1],
            0.25 * weights[0] + 0.5 * weights[1] + 0.25 * weights[2],
            0.25 * weights[1] + 0.5 * weights[2] + 0.25 * weights[3],
            0.25 * weights[2] + 0.75 * weights[3],
        ];
        fill(&mut state, &weights);
        fill(&mut direct, &smoothed);
    }
    let snapshot = state.snapshot();
    for left in 0..4 {
        close(
            snapshot.bins[left].sum_weights,
            direct.snapshot().bins[left].sum_weights,
        );
        for right in 0..4 {
            close(
                snapshot.covariance(left, right).unwrap(),
                direct.snapshot().covariance(left, right).unwrap(),
            );
        }
    }
    assert_eq!(
        snapshot.statistical_status().estimator,
        HistogramEstimator::LocalSmoothing { lambda: 0.25 }
    );
    let raw_variance_sum = (0..4)
        .map(|index| {
            let mut raw = histogram(4, CovarianceMode::None, None);
            for weights in samples() {
                fill(&mut raw, &weights);
            }
            raw.snapshot().variance(index).unwrap()
        })
        .sum::<f64>();
    assert!(
        (0..4)
            .map(|index| snapshot.variance(index).unwrap())
            .sum::<f64>()
            <= raw_variance_sum
    );
    let mut flows = histogram(
        1,
        CovarianceMode::None,
        Some(LocalSmoothing { lambda: 0.25 }),
    );
    flows
        .fill_continuous_sample(&[(-1.0, 4.0), (0.5, 8.0), (2.0, -2.0)])
        .unwrap();
    assert_eq!(flows.snapshot().underflow_bin.sum_weights, 4.0);
    assert_eq!(flows.snapshot().overflow_bin.sum_weights, -2.0);
    assert_eq!(flows.snapshot().bins[0].sum_weights, 8.0);
}

#[test]
fn moments_survive_serialization_resume_merge_commit_and_scaling() {
    for mode in [
        CovarianceMode::None,
        CovarianceMode::Full,
        CovarianceMode::Banded {
            max_bin_distance: 2,
        },
        CovarianceMode::Dyadic,
    ] {
        let mut combined = histogram(4, mode, Some(LocalSmoothing { lambda: 0.125 }));
        let mut left = histogram(4, mode, Some(LocalSmoothing { lambda: 0.125 }));
        let mut right = histogram(4, mode, Some(LocalSmoothing { lambda: 0.125 }));
        for (index, weights) in samples().iter().enumerate() {
            fill(&mut combined, weights);
            fill(if index < 2 { &mut left } else { &mut right }, weights);
        }
        left.update_results();
        right.update_results();
        let restored: HistogramSnapshot =
            serde_json::from_str(&serde_json::to_string(&right.snapshot()).unwrap()).unwrap();
        let mut restored = restored.into_accumulator_state().unwrap();
        left.merge_in_place(&mut restored).unwrap();
        assert_statistics_close(
            &left.snapshot(),
            &combined.snapshot(),
            None,
            RawSecondMoments::Exact,
        );
        assert_eq!(restored.snapshot().sample_count, 0);
        let mut resumed = left.snapshot().into_accumulator_state().unwrap();
        fill(&mut resumed, &[1.0, 2.0, -3.0, 4.0]);
        fill(&mut combined, &[1.0, 2.0, -3.0, 4.0]);
        assert_statistics_close(
            &resumed.snapshot(),
            &combined.snapshot(),
            None,
            RawSecondMoments::Exact,
        );
        let scaled = combined.snapshot().rescaled(-3.0).unwrap();
        close(
            scaled.integral(0..4).unwrap().error.unwrap(),
            3.0 * combined.snapshot().integral(0..4).unwrap().error.unwrap(),
        );
    }
}

#[test]
fn binary_checkpoints_preserve_pending_histogram_statistics() {
    for mode in [
        CovarianceMode::None,
        CovarianceMode::Full,
        CovarianceMode::Banded {
            max_bin_distance: 2,
        },
        CovarianceMode::Dyadic,
    ] {
        for smoothing in [None, Some(LocalSmoothing { lambda: 0.125 })] {
            let mut original = histogram(4, mode, smoothing);
            for weights in samples() {
                fill(&mut original, &weights);
            }
            original
                .fill_continuous_sample(&[(-1.0, 2.0), (5.0, -3.0)])
                .unwrap();
            let encoded = bincode_serde::encode_to_vec(&original, config::standard()).unwrap();
            let (mut restored, consumed): (HistogramAccumulatorState, usize) =
                bincode_serde::decode_from_slice(&encoded, config::standard()).unwrap();
            assert_eq!(consumed, encoded.len());
            assert_eq!(
                serde_json::to_value(&original).unwrap(),
                serde_json::to_value(&restored).unwrap()
            );
            fill(&mut original, &[2.0, -1.0, 3.0, -4.0]);
            fill(&mut restored, &[2.0, -1.0, 3.0, -4.0]);
            original.update_results();
            restored.update_results();
            assert_eq!(original.snapshot(), restored.snapshot());

            let snapshot = restored.snapshot();
            let json = serde_json::to_value(&snapshot).unwrap();
            assert!(json["correlations"]["mode"].get("type").is_some());
            assert!(json["correlations"]["estimator"].get("type").is_some());
            let encoded = bincode_serde::encode_to_vec(&snapshot, config::standard()).unwrap();
            let (decoded, consumed): (HistogramSnapshot, usize) =
                bincode_serde::decode_from_slice(&encoded, config::standard()).unwrap();
            assert_eq!(consumed, encoded.len());
            assert_eq!(snapshot, decoded);
        }
    }
}

#[test]
fn binary_checkpoints_preserve_legacy_estimator() {
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities": {"energy": {
            "type": "particle", "computation": "scalar", "pdgs": [6], "quantity": "E"
        }},
        "observables": {"total": {
            "quantity": "energy", "x_min": 0.0, "x_max": 1.0, "n_bins": 2,
            "misbinning_max_normalized_distance": 0.1
        }}
    }))
    .unwrap();
    let definition = ObservableBundleDefinition::new(&settings).unwrap();
    let mut worker = definition.worker();
    worker.accumulate_sample(&Vec::new(), &1.0_f64).unwrap();
    let mut receiver = definition.accumulator();
    receiver.merge_delta(&worker.take_delta()).unwrap();
    let snapshot = receiver.histograms["total"].snapshot();
    assert_eq!(
        snapshot.statistical_status().estimator,
        HistogramEstimator::LegacyMisbinning {
            max_normalized_distance: 0.1
        }
    );
    let encoded = bincode_serde::encode_to_vec(&snapshot, config::standard()).unwrap();
    let (decoded, consumed): (HistogramSnapshot, usize) =
        bincode_serde::decode_from_slice(&encoded, config::standard()).unwrap();
    assert_eq!(consumed, encoded.len());
    assert_eq!(snapshot, decoded);
}

#[test]
fn statuses_and_definition_validation_are_explicit() {
    let mut state = histogram(2, CovarianceMode::Full, None);
    assert_eq!(
        state.snapshot().statistical_status().marginal_uncertainties,
        UncertaintyStatus::InsufficientSamples
    );
    assert!(matches!(
        state.snapshot().variance(0),
        Err(ObservableError::InsufficientSamples { samples: 0 })
    ));
    for lambda in [f64::NAN, f64::INFINITY, -0.1, 0.3] {
        assert!(
            state
                .configure_statistics(CovarianceMode::Full, Some(LocalSmoothing { lambda }))
                .is_err()
        );
    }
    fill(&mut state, &[1.0, 2.0]);
    assert!(
        state
            .configure_statistics(CovarianceMode::None, None)
            .is_err()
    );
    fill(&mut state, &[1.0, 2.0]);
    let mut invalid = state.snapshot();
    invalid.bins[0].sum_weights_squared = -1.0;
    assert_eq!(
        invalid.statistical_status().marginal_uncertainties,
        UncertaintyStatus::InvalidMoments
    );
    assert!(invalid.bins[0].error(2).is_nan());
}

#[test]
fn memory_estimation_is_explicit_and_allocation_free() {
    let mut definition: ObservableSettings =
        serde_json::from_str(r#"{"quantity":"x","x_min":0,"x_max":1,"n_bins":100}"#).unwrap();
    let baseline = definition.estimate_memory(None).unwrap();
    definition.covariance = CovarianceMode::Banded {
        max_bin_distance: 2,
    };
    let banded = definition.estimate_memory(None).unwrap();
    definition.covariance = CovarianceMode::Full;
    let full = definition.estimate_memory(None).unwrap();
    assert!(baseline.estimated_bytes < banded.estimated_bytes);
    assert!(banded.estimated_bytes < full.estimated_bytes);
    let serialized = serde_json::to_string(&definition).unwrap();
    assert_eq!(
        serde_json::from_str::<ObservableSettings>(&serialized).unwrap(),
        definition
    );
    let huge: ObservableSettings = serde_json::from_str(&format!(
        r#"{{"quantity":"x","n_bins":{},"covariance":{{"type":"full"}}}}"#,
        usize::MAX
    ))
    .unwrap();
    assert!(huge.estimate_memory(None).is_err());
}

#[test]
fn discrete_covariance_tracks_identifiers_not_display_positions() {
    let mut state = HistogramAccumulatorState::discrete(
        "categories".into(),
        "AL".into(),
        ObservablePhase::Real,
        10,
        12,
        DiscreteBinOrdering::ValueDescending,
        false,
        vec![],
    )
    .unwrap();
    assert!(
        state
            .configure_statistics(CovarianceMode::Full, Some(LocalSmoothing { lambda: 0.1 }))
            .is_err()
    );
    state
        .configure_statistics(CovarianceMode::Full, None)
        .unwrap();
    state
        .fill_discrete_sample(&[(10, 1.0), (11, 4.0), (12, -2.0)])
        .unwrap();
    state.fill_discrete_sample(&[]).unwrap();
    let snapshot = state.snapshot();
    assert_eq!(snapshot.bins[0].bin_id, Some(11));
    assert_eq!(snapshot.covariance(0, 1).unwrap(), 1.0);
    assert_eq!(snapshot.covariance(0, 2).unwrap(), -2.0);
    assert_eq!(snapshot.integral(0..2).unwrap().error, Some(2.5));
    assert_eq!(snapshot.integral(0..3).unwrap().error, Some(1.5));
    let restored = snapshot
        .clone()
        .into_accumulator_state()
        .unwrap()
        .snapshot();
    assert_eq!(snapshot, restored);
    assert!(snapshot.rebin(3).is_err());
}

#[test]
fn malformed_recording_layout_cannot_be_resumed() {
    let state = histogram(4, CovarianceMode::Full, None);
    let mut json = serde_json::to_value(state.snapshot()).unwrap();
    json["correlations"]["rows"] = serde_json::json!([]);
    let invalid: HistogramSnapshot = serde_json::from_value(json).unwrap();
    assert!(invalid.into_accumulator_state().is_err());
}

#[test]
fn rebin_preserves_smoothing_grid_provenance() {
    let mut left = histogram(
        4,
        CovarianceMode::Full,
        Some(LocalSmoothing { lambda: 0.25 }),
    );
    let mut right = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
        title: "test".into(),
        type_description: "AL".into(),
        phase: ObservablePhase::Real,
        value_transform: ObservableValueTransform::Identity,
        x_min: 0.0,
        x_max: 4.0,
        log_x_axis: false,
        log_y_axis: false,
        n_bins: 8,
    })
    .unwrap();
    right
        .configure_statistics(CovarianceMode::Full, Some(LocalSmoothing { lambda: 0.25 }))
        .unwrap();
    for state in [&mut left, &mut right] {
        state
            .fill_continuous_sample(&[(0.5, 1.0), (3.5, -1.0)])
            .unwrap();
        state.fill_continuous_sample(&[]).unwrap();
    }
    let left = left.snapshot().rebin(2).unwrap();
    let right = right.snapshot().rebin(4).unwrap();
    assert_eq!(left.statistical_status().original_bin_count, 4);
    assert_eq!(right.statistical_status().original_bin_count, 8);
    assert!(left.merge(&right).is_err());
}
