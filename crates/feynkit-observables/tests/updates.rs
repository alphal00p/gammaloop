use bincode::config;
use bincode::serde as bincode_serde;
use feynkit_observables::{
    BinContribution, CovarianceMode, DiscreteBinOrdering, EventProcessingSettings,
    HistogramAccumulatorState, HistogramSample, HistogramStatisticsSnapshot,
    IndependentEstimateLayout, ObservableAccumulatorBundle, ObservableBundleDefinition,
    ObservablePhase, ObservableSample, ObservableSnapshotBundle, ObservableStatisticsSnapshot,
};
use serde_json::json;
use std::borrow::Cow;
use std::collections::BTreeMap;
use std::io::{Error as IoError, Result as IoResult, Write};
use support::{RawSecondMoments, assert_statistics_close};

pub mod support;

#[test]
fn protocol_two_afb_snapshot_is_rejected_before_reinterpreting_its_definition() {
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities": {"angle": {"type": "afb"}},
        "observables": {"angle": {"quantity": "angle", "x_min": -1.0, "x_max": 1.0, "n_bins": 2}}
    }))
    .unwrap();
    let definition = ObservableBundleDefinition::new(&settings).unwrap();
    let mut document = serde_json::to_value(definition.accumulator().snapshot_bundle()).unwrap();
    document["definition"]["version"] = json!(2);
    document["definition"]["settings"]["quantities"]["angle"] = json!({"type":"a_f_b"});
    let error = serde_json::from_value::<ObservableSnapshotBundle>(document).unwrap_err();
    assert!(
        error
            .to_string()
            .contains("unsupported observable definition version")
    );
}

#[test]
fn protocol_two_statistics_only_recovery_is_rejected() {
    let definition = definition(CovarianceMode::None);
    let receiver = definition.accumulator();
    let mut document = serde_json::to_value(receiver.statistics_view().unwrap()).unwrap();
    document["version"] = json!(2);
    let snapshot: ObservableStatisticsSnapshot = serde_json::from_value(document).unwrap();
    assert!(snapshot.restore(&definition).is_err());
}

fn definition(mode: CovarianceMode) -> ObservableBundleDefinition {
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
        "observables": {
            "a": {"quantity": "x", "x_min": 0.0, "x_max": 4.0, "n_bins": 4, "covariance": mode},
            "z": {"quantity": "x", "x_min": 0.0, "x_max": 4.0, "n_bins": 4, "covariance": mode}
        }
    }))
    .unwrap();
    ObservableBundleDefinition::new(&settings).unwrap()
}

fn sample(definition: &ObservableBundleDefinition, weight: f64) -> ObservableSample {
    ObservableSample::new(
        definition,
        (0..2)
            .map(|observable_index| HistogramSample {
                observable_index,
                bins: [0, 1, 3, 4, 5]
                    .into_iter()
                    .map(|index| BinContribution {
                        index,
                        weight: weight * (index as f64 - 2.0),
                        entry_count: 1,
                        mitigated_fill_count: 0,
                    })
                    .collect(),
                statistics: HistogramStatisticsSnapshot {
                    in_range_entry_count: 3,
                    nan_value_count: 1,
                    mitigated_pair_count: 0,
                },
            })
            .collect(),
    )
    .unwrap()
}

#[test]
fn typed_samples_reject_invalid_inputs_without_squaring() {
    let definition = definition(CovarianceMode::Full);
    let prepared = sample(&definition, 1e200);
    prepared.validate(&definition).unwrap();
    assert!(
        definition
            .worker()
            .accumulate_contribution(&prepared)
            .is_err()
    );
    let original = prepared.histograms().to_vec();
    for case in 0..6 {
        let mut invalid = original.clone();
        match case {
            0 => invalid[0].bins[0].weight = f64::NAN,
            1 => invalid[0].bins[0].index = 6,
            2 => invalid[0].bins.swap(0, 1),
            3 => invalid[0].bins[0].mitigated_fill_count = 2,
            4 => invalid[0].statistics.in_range_entry_count = 99,
            _ => invalid.swap(0, 1),
        }
        assert!(ObservableSample::new(&definition, invalid).is_err());
    }
}

#[test]
fn raw_removal_scaled_merges_and_direct_merges_agree_across_policies() {
    for mode in [
        CovarianceMode::None,
        CovarianceMode::Full,
        CovarianceMode::Banded {
            max_bin_distance: 1,
        },
        CovarianceMode::Dyadic,
    ] {
        let definition = definition(mode);
        let mut worker = definition.worker();
        worker
            .accumulate_contribution(&sample(&definition, 1.0))
            .unwrap();
        worker
            .accumulate_contribution(&ObservableSample::new(&definition, vec![]).unwrap())
            .unwrap();
        let first = worker.take_delta();
        worker
            .accumulate_contribution(&sample(&definition, -2.0))
            .unwrap();
        worker
            .accumulate_contribution(&sample(&definition, 3.0))
            .unwrap();
        let second = worker.take_delta();
        for flush in [false, true] {
            let mut receiver = definition.accumulator();
            receiver.merge_delta(&first).unwrap();
            if flush {
                receiver.update_results();
            }
            let original = receiver.snapshot_bundle();
            receiver.merge_delta(&second).unwrap();
            receiver.remove_delta(&second).unwrap();
            assert_statistics_close(
                &receiver.snapshot_bundle(),
                &original,
                None,
                RawSecondMoments::Exact,
            );
            receiver.remove_delta(&first).unwrap();
            assert_statistics_close(
                &receiver.snapshot_bundle(),
                &definition.accumulator().snapshot_bundle(),
                None,
                RawSecondMoments::Exact,
            );
            let before = receiver.snapshot_bundle();
            assert!(receiver.remove_delta(&first).is_err());
            assert_eq!(receiver.snapshot_bundle(), before);
        }
        let mut left = definition.accumulator();
        left.merge_delta(&first).unwrap();
        let mut right = definition.accumulator();
        right.merge_delta(&second).unwrap();
        let mut via_snapshot = left.clone();
        via_snapshot
            .prepare_merge_snapshot(&right.snapshot_bundle())
            .unwrap()
            .commit();
        left.prepare_merge_accumulator(&right).unwrap().commit();
        assert_statistics_close(
            &left.snapshot_bundle(),
            &via_snapshot.snapshot_bundle(),
            None,
            RawSecondMoments::Exact,
        );
        let mut scaled = definition.accumulator();
        scaled.merge_scaled_delta(&first, -3.0).unwrap();
        let mut reference = definition.accumulator();
        reference
            .accumulate_sample(&sample(&definition, -3.0))
            .unwrap();
        reference
            .accumulate_sample(&ObservableSample::new(&definition, vec![]).unwrap())
            .unwrap();
        assert_statistics_close(
            &scaled.snapshot_bundle(),
            &reference.snapshot_bundle(),
            None,
            RawSecondMoments::Exact,
        );
    }
}

#[test]
fn publication_views_match_owned_output_and_reuse_definitions() {
    for mode in [
        CovarianceMode::None,
        CovarianceMode::Full,
        CovarianceMode::Dyadic,
    ] {
        let definition = definition(mode);
        let mut receiver = definition.accumulator();
        receiver
            .accumulate_sample(&sample(&definition, 2.0))
            .unwrap();
        receiver.update_results();
        receiver
            .accumulate_sample(&sample(&definition, -1.0))
            .unwrap();
        assert_eq!(
            serde_json::to_value(receiver.snapshot_view()).unwrap(),
            serde_json::to_value(receiver.snapshot_bundle()).unwrap()
        );
        assert_eq!(
            bincode_serde::encode_to_vec(
                receiver.histograms["a"].snapshot_view(),
                config::standard()
            )
            .unwrap(),
            bincode_serde::encode_to_vec(receiver.histograms["a"].snapshot(), config::standard())
                .unwrap()
        );
        let encoded =
            bincode_serde::encode_to_vec(receiver.statistics_view().unwrap(), config::standard())
                .unwrap();
        let (decoded, consumed): (ObservableStatisticsSnapshot, _) =
            bincode_serde::decode_from_slice(&encoded, config::standard()).unwrap();
        assert_eq!(consumed, encoded.len());
        assert_eq!(
            decoded.restore(&definition).unwrap().snapshot_bundle(),
            receiver.snapshot_bundle()
        );
        let selected =
            serde_json::to_value(receiver.selected_snapshot_view(&["a"]).unwrap()).unwrap();
        assert_eq!(selected["complete"], false);
        assert_eq!(selected["histograms"].as_object().unwrap().len(), 1);
        assert!(serde_json::from_value::<ObservableSnapshotBundle>(selected).is_err());
        assert!(receiver.selected_snapshot_view(&["missing"]).is_err());
    }
}

#[test]
fn later_histogram_failure_does_not_mutate_any_raw_receiver() {
    let definition = definition(CovarianceMode::Full);
    let mut receiver = definition.accumulator();
    receiver
        .accumulate_sample(&sample(&definition, 1.0))
        .unwrap();
    let before = receiver.snapshot_bundle();
    let mut invalid = before.clone();
    invalid.histograms.get_mut("z").unwrap().bins[0].sum_weights = f64::INFINITY;
    assert!(receiver.prepare_merge_snapshot(&invalid).is_err());
    assert_eq!(receiver.snapshot_bundle(), before);
    let mut worker = definition.worker();
    worker
        .accumulate_contribution(&sample(&definition, 1.0))
        .unwrap();
    let delta = worker.take_delta();
    assert!(receiver.merge_scaled_delta(&delta, f64::MAX).is_err());
    assert_eq!(receiver.snapshot_bundle(), before);
    drop(receiver.prepare_remove_delta(&delta).unwrap());
    assert_eq!(receiver.snapshot_bundle(), before);
}

struct FailingWriter;
impl Write for FailingWriter {
    fn write(&mut self, _bytes: &[u8]) -> IoResult<usize> {
        Err(IoError::other("injected writer failure"))
    }
    fn flush(&mut self) -> IoResult<()> {
        Ok(())
    }
}

#[test]
fn streaming_binary_encoding_reuses_capacity_and_propagates_writer_errors() {
    let definition = definition(CovarianceMode::Full);
    let sample = sample(&definition, 1.0);
    let mut worker = definition.worker();
    worker.accumulate_contribution(&sample).unwrap();
    let delta = worker.take_delta();
    let mut bytes = Vec::with_capacity(4096);
    let pointer = bytes.as_ptr();
    for _ in 0..3 {
        bytes.clear();
        delta.write_to(&mut bytes).unwrap();
        assert_eq!(bytes, delta.to_bytes().unwrap());
        assert_eq!(pointer, bytes.as_ptr());
    }
    assert!(delta.write_to(FailingWriter).is_err());
    assert!(sample.write_to(FailingWriter).is_err());
}

#[test]
fn bound_estimate_layout_checks_quantities_but_not_covariance_or_titles() {
    let first = definition(CovarianceMode::Full);
    let second = definition(CovarianceMode::Dyadic);
    let mut left = first.accumulator();
    let mut right = second.accumulator();
    for coefficient in [1.0, 2.0] {
        left.accumulate_sample(&sample(&first, coefficient))
            .unwrap();
        right
            .accumulate_sample(&sample(&second, coefficient))
            .unwrap();
    }
    let left = left.snapshot_bundle();
    let mut right = right.snapshot_bundle();
    right.histograms.get_mut("a").unwrap().title = "new presentation".into();
    let layout = IndependentEstimateLayout::from_snapshots([&left, &right]).unwrap();
    layout.contribution(&right, 1.0).unwrap();
    let mut source = serde_json::to_value(&second).unwrap();
    source["settings"]["quantities"]["x"]["quantity"] = "Py".into();
    let changed: ObservableBundleDefinition = serde_json::from_value(source).unwrap();
    right.definition = Some(changed);
    assert!(layout.contribution(&right, 1.0).is_err());
    right.definition = None;
    assert!(layout.contribution(&right, 1.0).is_err());
}

#[test]
fn dynamic_pending_storage_is_explicit_and_drain_resets_it() {
    let definition = definition(CovarianceMode::Full);
    let mut worker = definition.worker();
    worker
        .accumulate_contribution(&sample(&definition, 1.0))
        .unwrap();
    let usage = worker.pending_storage_usage();
    assert_eq!(usage.occupied_moments, worker.pending_moment_count());
    assert!(usage.dense_capacity_bytes + usage.sparse_entry_bytes > 0);
    worker.take_delta();
    assert_eq!(worker.pending_storage_usage().occupied_moments, 0);
    let bytes = serde_json::to_vec(&definition).unwrap();
    let decoded: ObservableBundleDefinition = serde_json::from_slice(&bytes).unwrap();
    assert_eq!(decoded.id(), definition.id());
    assert_eq!(serde_json::to_vec(&decoded).unwrap(), bytes);
}

#[test]
fn runtime_publication_borrows_committed_state_and_preserves_pending_draws() {
    for mode in [
        CovarianceMode::None,
        CovarianceMode::Full,
        CovarianceMode::Dyadic,
    ] {
        let definition = definition(mode);
        let mut worker = definition.worker();
        worker
            .accumulate_contribution(&sample(&definition, 1.0))
            .unwrap();
        let snapshot = worker.snapshot_bundle().unwrap();
        {
            let view = worker.accumulator_view().unwrap();
            assert!(matches!(view, Cow::Owned(_)));
            assert_eq!(
                serde_json::to_value(view.snapshot_view()).unwrap(),
                serde_json::to_value(&snapshot).unwrap()
            );
        }
        assert_eq!(worker.pending_sample_count(), 1);
        worker.update_results(0).unwrap();
        assert!(matches!(
            worker.accumulator_view().unwrap(),
            Cow::Borrowed(_)
        ));
        assert_eq!(worker.snapshot_bundle().unwrap(), snapshot);
        worker
            .accumulate_contribution(&sample(&definition, -2.0))
            .unwrap();
        {
            let view = worker.accumulator_view().unwrap();
            assert!(matches!(view, Cow::Owned(_)));
            assert_eq!(view.histograms["a"].total_sample_count(), 2);
        }
        assert_eq!(worker.pending_sample_count(), 1);
        worker.take_delta();
        assert_eq!(worker.snapshot_bundle().unwrap(), snapshot);
    }
}

#[test]
fn moving_worker_owner_before_commit_reuses_history_without_changing_reduction() {
    let definition = definition(CovarianceMode::Full);
    let mut initial = definition.worker();
    initial
        .accumulate_contribution(&sample(&definition, 1.0))
        .unwrap();
    initial.update_results(0).unwrap();
    let checkpoint = initial.snapshot_bundle().unwrap();
    let mut aborted = initial.clone();
    aborted
        .accumulate_contribution(&sample(&definition, 17.0))
        .unwrap();
    drop(aborted);
    assert_eq!(initial.snapshot_bundle().unwrap(), checkpoint);
    let original_bins = initial.accumulator_view().unwrap().histograms["a"]
        .bins()
        .as_ptr();
    let mut workers = [initial.clone(), initial.clone()];
    drop(initial);
    for (worker, weight) in workers.iter_mut().zip([2.0, -3.0]) {
        worker
            .accumulate_contribution(&sample(&definition, weight))
            .unwrap();
    }
    let mut workers = workers.into_iter();
    let mut owner = workers.next().unwrap();
    for mut worker in workers {
        owner.merge_samples(&mut worker).unwrap();
    }
    owner.update_results(1).unwrap();
    assert_eq!(
        owner.accumulator_view().unwrap().histograms["a"]
            .bins()
            .as_ptr(),
        original_bins
    );
    let mut serial = definition.worker();
    for weight in [1.0, 2.0, -3.0] {
        serial
            .accumulate_contribution(&sample(&definition, weight))
            .unwrap();
    }
    assert_statistics_close(
        &owner.snapshot_bundle().unwrap(),
        &serial.snapshot_bundle().unwrap(),
        None,
        RawSecondMoments::Exact,
    );
}

#[test]
fn live_medians_match_snapshots_without_flushing() {
    let definition = definition(CovarianceMode::Full);
    let mut receiver = definition.accumulator();
    for weight in [0.0, 1.0, -2.0, 4.0, -0.5] {
        receiver
            .accumulate_sample(&sample(&definition, weight))
            .unwrap();
        for histogram in receiver.histograms.values() {
            assert_eq!(
                histogram.approximate_weighted_median_position(),
                histogram.snapshot().approximate_weighted_median_position()
            );
            assert_eq!(
                histogram.total_sample_count(),
                histogram.snapshot().sample_count
            );
        }
        receiver.update_results();
    }
}

#[test]
fn discrete_publication_views_preserve_order_labels_and_pending_moments() {
    for ordering in [
        DiscreteBinOrdering::AscendingBinId,
        DiscreteBinOrdering::ValueDescending,
        DiscreteBinOrdering::AbsValueDescending,
    ] {
        let mut histogram = HistogramAccumulatorState::discrete(
            "categories".into(),
            "AL".into(),
            ObservablePhase::Real,
            -2,
            1,
            ordering,
            false,
            vec![Some("left".into()), None, Some("right".into()), None],
        )
        .unwrap();
        histogram
            .configure_statistics(CovarianceMode::Full, None)
            .unwrap();
        histogram
            .fill_discrete_sample(&[(-2, -2.0), (0, 1.0), (3, 5.0)])
            .unwrap();
        histogram.update_results();
        histogram
            .fill_discrete_sample(&[(-1, 3.0), (1, 0.5)])
            .unwrap();
        assert_eq!(histogram.approximate_weighted_median_position(), None);
        let bundle = ObservableAccumulatorBundle {
            definition: None,
            histograms: BTreeMap::from([("category".into(), histogram)]),
        };
        assert_eq!(
            serde_json::to_vec_pretty(&bundle.snapshot_view()).unwrap(),
            serde_json::to_vec_pretty(&bundle.snapshot_bundle()).unwrap()
        );
        assert_eq!(
            bincode_serde::encode_to_vec(bundle.snapshot_view(), config::standard()).unwrap(),
            bincode_serde::encode_to_vec(bundle.snapshot_bundle(), config::standard()).unwrap()
        );
    }
}
