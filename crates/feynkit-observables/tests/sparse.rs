use bincode::config;
use bincode::serde as bincode_serde;
use feynkit_kinematics::FourMomentum;
use feynkit_observables::{
    CenteredMoment, CovarianceMode, Event, EventMetadata, EventProcessingSettings,
    ObservableBatchDelta, ObservableBundleDefinition, ObservableSample,
};
use serde_json::json;
use spenso::algebra::complex::Complex;
use std::time::Instant;
use support::{RawSecondMoments, assert_statistics_close};

pub mod support;

fn definition(
    bins: usize,
    covariance: CovarianceMode,
    cluster: bool,
) -> ObservableBundleDefinition {
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
        "observables": {"x": {"quantity": "x", "x_min": 0.0, "x_max": bins as f64, "n_bins": bins,
            "covariance": covariance,
            "misbinning_max_normalized_distance": cluster.then_some(0.75)}}
    }))
    .unwrap();
    ObservableBundleDefinition::new(&settings).unwrap()
}

fn event(value: f64, weight: f64) -> Event<f64> {
    Event::new(
        vec![],
        vec![FourMomentum::from_args(4.0, value, 0.0, 0.0)],
        vec![],
        vec![1],
        Complex::new(weight, 0.0),
        EventMetadata::default(),
    )
    .unwrap()
}

#[test]
fn same_draw_combination_preserves_cancellations_cross_products_and_groups() {
    for covariance in [
        CovarianceMode::None,
        CovarianceMode::Full,
        CovarianceMode::Banded {
            max_bin_distance: 1,
        },
        CovarianceMode::Dyadic,
    ] {
        for cluster in [false, true] {
            let definition = definition(8, covariance, cluster);
            let mut worker = definition.worker();
            let left_groups = vec![vec![event(0.75, 10.0), event(1.25, -6.0)]];
            let right_groups = vec![vec![event(0.75, -9.0), event(1.25, 7.0), event(-1.0, 2.0)]];
            let left = worker.prepare_sample(&left_groups, &2.0).unwrap();
            let right = worker.prepare_sample(&right_groups, &2.0).unwrap();
            let combined = definition.combine_same_draw([&left, &right]).unwrap();
            let all_groups = left_groups
                .into_iter()
                .chain(right_groups)
                .collect::<Vec<_>>();
            let complete = worker.prepare_sample(&all_groups, &2.0).unwrap();
            assert_eq!(combined, complete);
            worker.accumulate_contribution(&combined).unwrap();
            let combined_delta = worker.take_delta();
            worker.accumulate_contribution(&complete).unwrap();
            assert_eq!(combined_delta, worker.take_delta());
            assert_eq!(combined_delta.sample_count(), 1);
            let empty = definition.combine_same_draw([]).unwrap();
            worker.accumulate_contribution(&empty).unwrap();
            assert_eq!(worker.take_delta().sample_count(), 1);
        }
    }
}

#[test]
fn same_draw_combination_never_squares_partial_weights() {
    let wrong = definition(5, CovarianceMode::Full, false);
    let definition = definition(4, CovarianceMode::Full, false);
    let mut worker = definition.worker();
    let left = worker
        .prepare_sample(&[vec![event(0.5, 1.0e200)]], &1.0)
        .unwrap();
    let right = worker
        .prepare_sample(&[vec![event(0.5, -1.0e200)]], &1.0)
        .unwrap();
    assert!(worker.accumulate_contribution(&left).is_err());
    let combined = definition.combine_same_draw([&left, &right]).unwrap();
    worker.accumulate_contribution(&combined).unwrap();
    let delta = worker.take_delta();
    assert_eq!(delta.sample_count(), 1);
    assert_eq!(delta.histograms()[0].bins[0].sum_weights_squared, 0.0);
    assert_eq!(delta.histograms()[0].bins[0].entry_count, 2);
    let mut invalid = serde_json::to_value(&left).unwrap();
    invalid["histograms"][0]["bins"][0]["entry_count"] = json!(usize::MAX);
    let invalid: ObservableSample = serde_json::from_value(invalid).unwrap();
    assert!(definition.combine_same_draw([&invalid, &right]).is_err());
    assert!(wrong.combine_same_draw([&left]).is_err());
}

#[test]
fn binary_payloads_are_versioned_typed_and_exactly_framed() {
    let definition = definition(4, CovarianceMode::Full, false);
    let mut worker = definition.worker();
    let sample = worker
        .prepare_sample(&[vec![event(0.5, 2.0)]], &1.0)
        .unwrap();
    worker.accumulate_contribution(&sample).unwrap();
    let delta = worker.take_delta();
    let bytes = delta.to_bytes().unwrap();
    assert_eq!(ObservableBatchDelta::from_bytes(&bytes).unwrap(), delta);
    let sample_bytes = sample.to_bytes().unwrap();
    assert_eq!(ObservableSample::from_bytes(&sample_bytes).unwrap(), sample);
    assert!(ObservableBatchDelta::from_bytes(&sample_bytes).is_err());
    assert!(ObservableSample::from_bytes(&bytes).is_err());
    for size in 0..bytes.len() {
        assert!(ObservableBatchDelta::from_bytes(&bytes[..size]).is_err());
    }
    let mut trailing = bytes.clone();
    trailing.push(0);
    assert!(ObservableBatchDelta::from_bytes(&trailing).is_err());
    for unsupported in [1, 2, 3] {
        for offset in [7, 8] {
            let mut wrong_version = bytes.clone();
            wrong_version[offset] = unsupported;
            assert!(ObservableBatchDelta::from_bytes(&wrong_version).is_err());
            let mut wrong_sample_version = sample_bytes.clone();
            wrong_sample_version[offset] = unsupported;
            assert!(ObservableSample::from_bytes(&wrong_sample_version).is_err());
        }
    }
}

#[test]
fn sample_batch_tree_and_serial_accumulation_share_all_statistics() {
    for mode in [
        CovarianceMode::None,
        CovarianceMode::Full,
        CovarianceMode::Banded {
            max_bin_distance: 1,
        },
        CovarianceMode::Dyadic,
    ] {
        for cluster in [false, true] {
            let definition = definition(8, mode, cluster);
            let mut serial = definition.worker();
            let mut left = definition.worker();
            let mut right = definition.worker();
            let mut direct = definition.accumulator();
            let groups = vec![
                vec![event(0.75, 10.0), event(1.25, -6.0)],
                vec![event(0.5, -2.0), event(-1.0, 3.0), event(9.0, -1.0)],
            ];
            for (index, coefficient) in [1.0, -2.0, 0.0, 0.5].iter().enumerate() {
                serial.accumulate_sample(&groups, coefficient).unwrap();
                let sample = left.prepare_sample(&groups, coefficient).unwrap();
                let sample: ObservableSample =
                    serde_json::from_str(&serde_json::to_string(&sample).unwrap()).unwrap();
                direct.accumulate_sample(&sample).unwrap();
                if index % 2 == 0 {
                    left.accumulate_contribution(&sample).unwrap();
                } else {
                    right.accumulate_contribution(&sample).unwrap();
                }
            }
            let right_delta = right.take_delta();
            let encoded = bincode_serde::encode_to_vec(&right_delta, config::standard()).unwrap();
            let (decoded, count): (ObservableBatchDelta, _) =
                bincode_serde::decode_from_slice(&encoded, config::standard()).unwrap();
            assert_eq!(count, encoded.len());
            left.merge_delta(&decoded).unwrap();
            let mut receiver = definition.accumulator();
            receiver.merge_delta(&left.take_delta()).unwrap();
            assert_statistics_close(
                &receiver.snapshot_bundle(),
                &serial.snapshot_bundle().unwrap(),
                None,
                RawSecondMoments::Exact,
            );
            assert_statistics_close(
                &receiver.snapshot_bundle(),
                &direct.snapshot_bundle(),
                None,
                RawSecondMoments::Exact,
            );
            assert_eq!(left.take_delta().sample_count(), 0);
            assert_eq!(right.take_delta().sample_count(), 0);
        }
    }
}

#[test]
fn million_bin_full_covariance_worker_does_not_allocate_a_matrix() {
    let start = Instant::now();
    let definition = definition(1_000_000, CovarianceMode::Full, true);
    let mut worker = definition.worker();
    worker
        .accumulate_sample(
            &[vec![
                event(50.875, 2.0),
                event(51.5, -1.0),
                event(52.125, 5.0),
            ]],
            &1.0,
        )
        .unwrap();
    worker.accumulate_sample(&Vec::new(), &1.0).unwrap();
    let delta = worker.take_delta();
    assert_eq!(delta.sample_count(), 2);
    assert_eq!(delta.histograms()[0].bins.len(), 3);
    assert_eq!(delta.histograms()[0].cross_moments.len(), 3);
    let bytes = bincode_serde::encode_to_vec(delta, config::standard()).unwrap();
    assert!(bytes.len() < 512);
    println!(
        "million-bin full-mode worker: {} bytes, {:?}",
        bytes.len(),
        start.elapsed()
    );
}

#[test]
fn omitted_cross_products_are_not_zero_centered_covariance() {
    let definition = definition(4, CovarianceMode::Full, false);
    let mut worker = definition.worker();
    worker
        .accumulate_sample(&[vec![event(0.5, 1.0)]], &1.0)
        .unwrap();
    worker
        .accumulate_sample(&[vec![event(1.5, 1.0)]], &1.0)
        .unwrap();
    let delta = worker.take_delta();
    assert!(delta.histograms()[0].cross_moments.is_empty());
    let mut receiver = definition.accumulator();
    receiver.merge_delta(&delta).unwrap();
    assert_eq!(
        receiver.snapshot_bundle().histograms["x"]
            .covariance(0, 1)
            .unwrap(),
        -0.25
    );
}

#[test]
fn definitions_round_trip_without_statistics_and_reject_different_programs() {
    let definition = definition(8, CovarianceMode::Dyadic, true);
    let bytes = serde_json::to_string(&definition).unwrap();
    let restored: ObservableBundleDefinition = serde_json::from_str(&bytes).unwrap();
    assert_eq!(definition.id(), restored.id());
    let mut changed = serde_json::to_value(&definition).unwrap();
    changed["settings"]["quantities"]["x"]["quantity"] = json!("Py");
    let changed: ObservableBundleDefinition = serde_json::from_value(changed).unwrap();
    assert_ne!(definition.id(), changed.id());
    let mut worker = definition.worker();
    worker.accumulate_sample(&Vec::new(), &1.0).unwrap();
    let mut receiver = changed.accumulator();
    let before = receiver.snapshot_bundle();
    assert!(receiver.merge_delta(&worker.take_delta()).is_err());
    assert_eq!(receiver.snapshot_bundle(), before);
}

#[test]
fn malformed_batch_rejection_is_atomic() {
    let definition = definition(8, CovarianceMode::Full, false);
    let mut worker = definition.worker();
    worker
        .accumulate_sample(&[vec![event(0.5, 1.0), event(1.5, 2.0)]], &1.0)
        .unwrap();
    let delta = worker.take_delta();
    let mut receiver = definition.accumulator();
    for mutation in 0..4 {
        let mut value = serde_json::to_value(&delta).unwrap();
        match mutation {
            0 => value["histograms"][0]["bins"][0]["index"] = json!(100),
            1 => value["histograms"][0]["cross_moments"][0]["right"] = json!(100),
            2 => value["histograms"][0]["bins"][1]["index"] = json!(0),
            _ => value["sample_count"] = json!(0),
        }
        let malformed: ObservableBatchDelta = serde_json::from_value(value).unwrap();
        assert!(malformed.validate(&definition).is_err());
        let before = receiver.snapshot_bundle();
        assert!(receiver.merge_delta(&malformed).is_err());
        assert_eq!(receiver.snapshot_bundle(), before);
        assert!(worker.merge_delta(&malformed).is_err());
        assert_eq!(worker.pending_sample_count(), 0);
    }
}

#[test]
fn checkpoints_are_not_resent_and_workers_remain_independent() {
    let definition = definition(8, CovarianceMode::Full, false);
    let mut runtime = definition.worker();
    runtime
        .accumulate_sample(&[vec![event(0.5, 1.0)]], &1.0)
        .unwrap();
    runtime.update_results().unwrap();
    let mut cloned = runtime.clone();
    cloned
        .accumulate_sample(&[vec![event(1.5, 2.0)]], &1.0)
        .unwrap();
    runtime.merge_delta(&cloned.take_delta()).unwrap();
    assert_eq!(
        runtime.snapshot_bundle().unwrap().histograms["x"].sample_count,
        2
    );
    assert_eq!(
        cloned.snapshot_bundle().unwrap().histograms["x"].sample_count,
        1
    );
    let checkpoint = runtime.snapshot_bundle().unwrap();
    let mut resumed = definition.worker();
    resumed.restore_snapshot_bundle(&checkpoint).unwrap();
    assert_eq!(resumed.take_delta().sample_count(), 0);
    resumed.accumulate_sample(&Vec::new(), &1.0).unwrap();
    assert_eq!(resumed.take_delta().sample_count(), 1);
}

#[test]
fn moment_overflow_rejects_updates_without_losing_previous_samples() {
    let definition = definition(4, CovarianceMode::Full, false);
    let groups = vec![vec![event(0.5, 1.0e154)]];
    let mut worker = definition.worker();
    worker.accumulate_sample(&groups, &1.0).unwrap();
    let delta = worker.take_delta();
    let mut receiver = definition.accumulator();
    receiver.merge_delta(&delta).unwrap();
    let before = receiver.snapshot_bundle();
    assert!(receiver.merge_delta(&delta).is_err());
    assert_eq!(receiver.snapshot_bundle(), before);
    worker.merge_delta(&delta).unwrap();
    worker.update_results().unwrap();
    let checkpoint = worker.snapshot_bundle().unwrap();
    assert!(worker.accumulate_sample(&groups, &1.0).is_err());
    assert_eq!(worker.pending_sample_count(), 0);
    assert_eq!(worker.snapshot_bundle().unwrap(), checkpoint);
}

#[test]
fn occupied_workers_match_receivers_across_promotion_drain_and_clone() {
    for bins in [1, 5, 8, 33] {
        for mode in [
            CovarianceMode::None,
            CovarianceMode::Full,
            CovarianceMode::Banded {
                max_bin_distance: 0,
            },
            CovarianceMode::Banded {
                max_bin_distance: 1,
            },
            CovarianceMode::Banded {
                max_bin_distance: 4,
            },
            CovarianceMode::Banded {
                max_bin_distance: usize::MAX,
            },
            CovarianceMode::Dyadic,
        ] {
            let definition = definition(bins, mode, false);
            let mut worker = definition.worker();
            let mut receiver = definition.accumulator();
            for attempt in 0..12 {
                let groups = vec![
                    (0..bins + 2)
                        .filter(|index| (index + attempt) % 5 != 0)
                        .map(|index| {
                            event(
                                index as f64 - 0.5,
                                if (attempt + index) % 2 == 0 {
                                    1.0
                                } else {
                                    -2.0
                                },
                            )
                        })
                        .collect(),
                ];
                let sample = worker.prepare_sample(&groups, &1.0).unwrap();
                worker.accumulate_contribution(&sample).unwrap();
                receiver.accumulate_sample(&sample).unwrap();
                let pending = worker.clone().take_delta();
                assert!(
                    pending.validate(&definition).is_ok(),
                    "invalid pending delta: bins={bins}, mode={mode:?}, attempt={attempt}: {pending:#?}"
                );
                assert_statistics_close(
                    &worker.snapshot_bundle().unwrap(),
                    &receiver.snapshot_bundle(),
                    None,
                    RawSecondMoments::Exact,
                );
            }
            let before = worker.clone().take_delta();
            let mut reduced = definition.worker();
            reduced.merge_delta(&before).unwrap();
            assert_eq!(reduced.take_delta(), before);
            assert_eq!(worker.take_delta(), before);
            assert_eq!(worker.pending_moment_count(), 0);
            worker.merge_delta(&before).unwrap();
            assert_eq!(worker.take_delta(), before);
        }
    }
}

#[test]
fn dense_pending_moments_reject_overflow_atomically() {
    for mode in [CovarianceMode::Full, CovarianceMode::Dyadic] {
        let definition = definition(8, mode, false);
        let mut worker = definition.worker();
        let groups = vec![
            (0..10)
                .map(|index| event(index as f64 - 0.5, 1.0))
                .collect(),
        ];
        worker.accumulate_sample(&groups, &1.0).unwrap();
        let delta = worker.take_delta();
        delta.validate(&definition).unwrap();
        for mutation in 0..3 {
            let mut value = serde_json::to_value(&delta).unwrap();
            match mutation {
                0 => {
                    for bin in value["histograms"][0]["bins"].as_array_mut().unwrap() {
                        bin["entry_count"] = json!(usize::MAX / 10);
                    }
                    value["histograms"][0]["statistics"]["in_range_entry_count"] =
                        json!(8 * (usize::MAX / 10));
                }
                1 => {
                    let mut weighted = definition.worker();
                    weighted.accumulate_sample(&groups, &1e153).unwrap();
                    value = serde_json::to_value(weighted.take_delta()).unwrap();
                }
                _ => {
                    value["sample_count"] = json!(usize::MAX);
                    for family in ["bins", "dyadic_moments"] {
                        for entry in value["histograms"][0][family].as_array_mut().unwrap() {
                            let centered: CenteredMoment =
                                serde_json::from_value(entry["centered"].clone()).unwrap();
                            entry["centered"] =
                                serde_json::to_value(centered.padded(usize::MAX).unwrap()).unwrap();
                        }
                    }
                    for field in ["in_range_centered", "including_flows_centered"] {
                        let centered: CenteredMoment =
                            serde_json::from_value(value["histograms"][0][field].clone()).unwrap();
                        value["histograms"][0][field] =
                            serde_json::to_value(centered.padded(usize::MAX).unwrap()).unwrap();
                    }
                }
            }
            let incoming: ObservableBatchDelta = serde_json::from_value(value).unwrap();
            incoming.validate(&definition).unwrap();
            worker.merge_delta(&incoming).unwrap();
            let before = worker.clone().take_delta();
            assert!(worker.merge_delta(&incoming).is_err());
            assert_eq!(worker.take_delta(), before);
        }
    }
}

#[test]
fn prepared_merge_only_changes_the_receiver_on_commit() {
    let definition = definition(8, CovarianceMode::Full, false);
    let mut worker = definition.worker();
    worker
        .accumulate_sample(&[vec![event(0.5, 2.0)]], &1.0)
        .unwrap();
    worker.accumulate_sample(&Vec::new(), &1.0).unwrap();
    let delta = worker.take_delta();
    let mut receiver = definition.accumulator();
    let before = receiver.snapshot_bundle();
    {
        let _merge = receiver.prepare_merge_delta(&delta).unwrap();
    }
    assert_eq!(receiver.snapshot_bundle(), before);
    receiver.prepare_merge_delta(&delta).unwrap().commit();
    let mut direct = definition.accumulator();
    direct.merge_delta(&delta).unwrap();
    assert_eq!(receiver.snapshot_bundle(), direct.snapshot_bundle());
    assert_eq!(receiver.snapshot_bundle().histograms["x"].sample_count, 2);
}

#[test]
fn sparse_histogram_indices_can_skip_untouched_definitions() {
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
        "observables": {
            "a": {"quantity": "x", "x_min": 0.0, "x_max": 1.0, "n_bins": 4},
            "b": {"quantity": "x", "x_min": 0.0, "x_max": 1.0, "n_bins": 4},
            "c": {"quantity": "x", "x_min": 0.0, "x_max": 1.0, "n_bins": 4}
        }
    }))
    .unwrap();
    let definition = ObservableBundleDefinition::new(&settings).unwrap();
    let mut worker = definition.worker();
    let sample = worker
        .prepare_sample(&[vec![event(0.5, 2.0)]], &1.0)
        .unwrap();
    let mut receiver = definition.accumulator();
    for indices in [vec![1], vec![0, 2], vec![]] {
        let mut value = serde_json::to_value(&sample).unwrap();
        value["histograms"]
            .as_array_mut()
            .unwrap()
            .retain(|histogram| indices.contains(&histogram["observable_index"].as_u64().unwrap()));
        let contribution: ObservableSample = serde_json::from_value(value).unwrap();
        worker.accumulate_contribution(&contribution).unwrap();
        receiver.accumulate_sample(&contribution).unwrap();
    }
    let delta = worker.take_delta();
    delta.validate(&definition).unwrap();
    let mut reduced = definition.worker();
    reduced.merge_delta(&delta).unwrap();
    assert_statistics_close(
        &reduced.snapshot_bundle().unwrap(),
        &receiver.snapshot_bundle(),
        None,
        RawSecondMoments::Exact,
    );
    for histogram in receiver.snapshot_bundle().histograms.values() {
        assert_eq!(histogram.sample_count, 3);
        assert_eq!(histogram.bins[2].sum_weights, 2.0);
    }
}

#[test]
fn filled_marginals_do_not_populate_unobserved_cross_moments() {
    let definition = definition(4096, CovarianceMode::Full, false);
    let mut worker = definition.worker();
    for index in 0..4096 {
        worker
            .accumulate_sample(&[vec![event(index as f64 + 0.5, 1.0)]], &1.0)
            .unwrap();
    }
    assert_eq!(worker.pending_moment_count(), 4096);
    let delta = worker.take_delta();
    assert_eq!(delta.sample_count(), 4096);
    assert_eq!(delta.histograms()[0].bins.len(), 4096);
    assert!(delta.histograms()[0].cross_moments.is_empty());
    delta.validate(&definition).unwrap();
}

#[test]
fn full_covariance_totals_must_match_the_recorded_matrix() {
    let definition = definition(8, CovarianceMode::Full, false);
    let mut worker = definition.worker();
    for weight in [1.0, -1.0] {
        worker
            .accumulate_sample(&[vec![event(0.5, weight), event(1.5, -weight)]], &1.0)
            .unwrap();
    }
    let delta = worker.take_delta();
    delta.validate(&definition).unwrap();
    let mut value = serde_json::to_value(&delta).unwrap();
    let pair = &mut value["histograms"][0]["cross_moments"][0];
    assert_eq!(pair["centered"]["co_moment"], json!(-2.0));
    pair["centered"]["co_moment"] = json!(2.0);
    pair["sum_products"] = json!(2.0);
    let contradictory: ObservableBatchDelta = serde_json::from_value(value).unwrap();
    assert!(contradictory.validate(&definition).is_err());
    let mut receiver = definition.accumulator();
    let before = receiver.snapshot_bundle();
    assert!(receiver.merge_delta(&contradictory).is_err());
    assert_eq!(receiver.snapshot_bundle(), before);
}

#[test]
fn banded_deltas_require_constrained_pairs_only_inside_the_band() {
    let definition = definition(
        8,
        CovarianceMode::Banded {
            max_bin_distance: 1,
        },
        false,
    );
    let mut worker = definition.worker();
    let events = [-0.5, 0.5, 1.5, 3.5].map(|value| event(value, 1.0));
    worker.accumulate_sample(&[events.to_vec()], &1.0).unwrap();
    let delta = worker.take_delta();
    delta.validate(&definition).unwrap();
    let pairs = delta.histograms()[0]
        .cross_moments
        .iter()
        .map(|moment| (moment.left, moment.right))
        .collect::<Vec<_>>();
    assert_eq!(pairs, [(0, 1)]);
    let mut value = serde_json::to_value(&delta).unwrap();
    value["histograms"][0]["cross_moments"] = json!([]);
    let missing: ObservableBatchDelta = serde_json::from_value(value).unwrap();
    assert!(missing.validate(&definition).is_err());
}
