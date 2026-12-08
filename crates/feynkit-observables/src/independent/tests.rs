use super::*;
use crate::{
    ContinuousHistogramConfig, CovarianceMode, HistogramAccumulatorState, ObservablePhase,
    ObservableSnapshotBundle,
};
use crate::{DiscreteBinOrdering, ObservableError};
use bincode::config;
use bincode::serde as bincode_serde;
use std::collections::BTreeMap;

fn snapshot(mode: CovarianceMode, weights: &[f64]) -> ObservableSnapshotBundle {
    let mut histogram = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
        title: "duplicate title".into(),
        x_max: 4.0,
        n_bins: 4,
        ..ContinuousHistogramConfig::default()
    })
    .unwrap();
    histogram.configure_statistics(mode, None).unwrap();
    for &weight in weights {
        histogram
            .fill_continuous_sample(&[(0.5, weight), (1.5, -weight * 0.5), (3.5, weight * 0.25)])
            .unwrap();
    }
    ObservableSnapshotBundle {
        definition: None,
        histograms: BTreeMap::from([("x".into(), histogram.snapshot())]),
    }
}

#[test]
fn independent_unequal_populations_replace_restore_and_rebin() {
    for mode in [
        CovarianceMode::None,
        CovarianceMode::Full,
        CovarianceMode::Banded {
            max_bin_distance: 1,
        },
        CovarianceMode::Dyadic,
    ] {
        let left = snapshot(mode, &[1.0, 3.0]);
        let right = snapshot(mode, &[2.0, 4.0, 6.0]);
        let layout = IndependentEstimateLayout::from_snapshots([&left, &right]).unwrap();
        let old = layout.contribution(&left, -2.0).unwrap();
        let new = layout.contribution(&right, 3.0).unwrap();
        let mut aggregate = layout.clone().into_accumulator().unwrap();
        aggregate.add_contribution(&old).unwrap();
        aggregate.add_contribution(&new).unwrap();
        let estimate = aggregate.histograms()["x"].bin(0).unwrap();
        assert_eq!(estimate.mean, Some(8.0));
        assert!((estimate.error.unwrap().powi(2) - 16.0).abs() < 1e-12);
        let json = serde_json::to_vec(&aggregate).unwrap();
        let mut restored: IndependentEstimateAccumulator = serde_json::from_slice(&json).unwrap();
        assert_eq!(restored, aggregate);
        restored.remove_contribution(&old).unwrap();
        let mut reference = layout.into_accumulator().unwrap();
        reference.add_contribution(&new).unwrap();
        assert_eq!(
            restored.histograms()["x"].bin(0).unwrap(),
            reference.histograms()["x"].bin(0).unwrap()
        );
        let rebinned = restored.histograms()["x"].rebin_at(&[0, 4]).unwrap();
        assert_eq!(
            rebinned.bin(0).unwrap(),
            restored.histograms()["x"].integral(0..4).unwrap()
        );
        restored.replace_contribution(&new, &old).unwrap();
        restored.remove_contribution(&old).unwrap();
        assert_eq!(restored.histograms()["x"].bin(0).unwrap().mean, None);
    }
}

#[test]
fn availability_recovers_after_removing_missing_and_low_count_sources() {
    let full = snapshot(CovarianceMode::Full, &[1.0, 3.0]);
    let none = snapshot(CovarianceMode::None, &[1.0, 3.0]);
    let single = snapshot(CovarianceMode::Full, &[1.0]);
    let missing = ObservableSnapshotBundle::default();
    let layout = IndependentEstimateLayout::from_snapshots([&full]).unwrap();
    let good = layout.contribution(&full, 1.0).unwrap();
    for source in [&none, &single, &missing] {
        let bad = layout.contribution(source, 1.0).unwrap();
        let mut aggregate = layout.clone().into_accumulator().unwrap();
        aggregate.add_contribution(&good).unwrap();
        aggregate.add_contribution(&bad).unwrap();
        assert!(
            aggregate.histograms()["x"]
                .covariance(0, 2)
                .unwrap()
                .value
                .is_none()
        );
        aggregate.remove_contribution(&bad).unwrap();
        assert!(
            aggregate.histograms()["x"]
                .covariance(0, 2)
                .unwrap()
                .value
                .is_some()
        );
        assert!(aggregate.histograms()["x"].rebin_at(&[0, 2, 4]).is_ok());
    }
    let zero = layout.contribution(&missing, 0.0).unwrap();
    let mut aggregate = layout.into_accumulator().unwrap();
    aggregate.add_contribution(&zero).unwrap();
    assert_eq!(aggregate.histograms()["x"].bin(0).unwrap().mean, Some(0.0));
    assert_eq!(aggregate.histograms()["x"].present_contributors(), 0);
}

#[test]
fn errors_are_atomic_and_preparations_can_be_abandoned() {
    let source = snapshot(CovarianceMode::Full, &[1.0, 3.0]);
    let layout = IndependentEstimateLayout::from_snapshots([&source]).unwrap();
    let good = layout.contribution(&source, 1.0).unwrap();
    let mut aggregate = layout.into_accumulator().unwrap();
    let before = aggregate.clone();
    assert!(aggregate.remove_contribution(&good).is_err());
    assert_eq!(aggregate, before);
    drop(aggregate.prepare_update(None, Some(&good)).unwrap());
    assert_eq!(aggregate, before);
    aggregate.add_contribution(&good).unwrap();
    let before = aggregate.clone();
    let mut invalid = good.clone();
    invalid.histograms.get_mut("x").unwrap().statistics[0] = Some(f64::NAN);
    assert!(aggregate.replace_contribution(&good, &invalid).is_err());
    assert_eq!(aggregate, before);
    let mut checkpoint = serde_json::to_value(&aggregate).unwrap();
    checkpoint["version"] = 99.into();
    assert!(serde_json::from_value::<IndependentEstimateAccumulator>(checkpoint).is_err());
}

#[test]
fn full_and_dyadic_union_preserves_exact_rebinning_and_binary_recovery() {
    let full = snapshot(CovarianceMode::Full, &[1.0, 3.0, -2.0]);
    let dyadic = snapshot(CovarianceMode::Dyadic, &[4.0, -1.0]);
    let layout = IndependentEstimateLayout::from_snapshots([&full, &dyadic]).unwrap();
    let first = layout.contribution(&full, -2.0).unwrap();
    let second = layout.contribution(&dyadic, 0.5).unwrap();
    let mut aggregate = layout.into_accumulator().unwrap();
    aggregate.add_contribution(&first).unwrap();
    aggregate.add_contribution(&second).unwrap();
    let coarse = aggregate.histograms()["x"].rebin_at(&[0, 2, 4]).unwrap();
    assert!(coarse.covariance(0, 1).unwrap().value.is_some());
    let rebinned = [&full, &dyadic].map(|source| ObservableSnapshotBundle {
        definition: None,
        histograms: BTreeMap::from([(
            "x".into(),
            source.histograms["x"].rebin_at(&[0, 2, 4]).unwrap(),
        )]),
    });
    let layout = IndependentEstimateLayout::from_snapshots(&rebinned).unwrap();
    let mut reference = layout.into_accumulator().unwrap();
    for (source, coefficient) in rebinned.iter().zip([-2.0, 0.5]) {
        reference
            .add_contribution(
                &reference
                    .layout()
                    .contribution(source, coefficient)
                    .unwrap(),
            )
            .unwrap();
    }
    for index in 0..2 {
        let actual = coarse.bin(index).unwrap();
        let expected = reference.histograms()["x"].bin(index).unwrap();
        assert_eq!(actual.mean, expected.mean);
        assert!((actual.error.unwrap() - expected.error.unwrap()).abs() < 1e-12);
    }
    let encoded = bincode_serde::encode_to_vec(&aggregate, config::standard()).unwrap();
    let (mut restored, consumed): (IndependentEstimateAccumulator, _) =
        bincode_serde::decode_from_slice(&encoded, config::standard()).unwrap();
    assert_eq!(consumed, encoded.len());
    assert_eq!(restored, aggregate);
    restored.remove_contribution(&second).unwrap();
    assert!(
        restored.histograms()["x"]
            .covariance(0, 2)
            .unwrap()
            .value
            .is_some()
    );
}

#[test]
fn discrete_full_and_dyadic_union_uses_canonical_range_statistics() {
    let sources = [CovarianceMode::Full, CovarianceMode::Dyadic].map(|mode| {
        let mut histogram = HistogramAccumulatorState::discrete(
            "categories".into(),
            "AL".into(),
            ObservablePhase::Real,
            10,
            13,
            DiscreteBinOrdering::ValueDescending,
            false,
            vec![],
        )
        .unwrap();
        histogram.configure_statistics(mode, None).unwrap();
        for weight in [1.0, 3.0] {
            histogram
                .fill_discrete_sample(&[
                    (10, weight),
                    (11, 2.0 * weight),
                    (12, -weight),
                    (13, 4.0 * weight),
                ])
                .unwrap();
        }
        ObservableSnapshotBundle {
            definition: None,
            histograms: BTreeMap::from([("categories".into(), histogram.snapshot())]),
        }
    });
    let layout = IndependentEstimateLayout::from_snapshots(&sources).unwrap();
    let contributions = sources
        .iter()
        .map(|source| layout.contribution(source, 1.0).unwrap())
        .collect::<Vec<_>>();
    let mut aggregate = layout.into_accumulator().unwrap();
    for contribution in &contributions {
        aggregate.add_contribution(contribution).unwrap();
    }
    let histogram = &aggregate.histograms()["categories"];
    let first_pair = histogram.integral(0..2).unwrap();
    assert_eq!(first_pair.mean, Some(12.0));
    assert!((first_pair.error.unwrap().powi(2) - 18.0).abs() < 1e-12);
    assert_eq!(histogram.covariance(0, 1).unwrap().value, Some(4.0));
    assert_eq!(histogram.covariance(0, 2).unwrap().value, None);
    assert!(histogram.rebin_at(&[0, 2, 4]).is_err());
}

#[test]
fn discrete_dyadic_integrals_preserve_display_order_and_inferred_pairs() {
    for ordering in [
        DiscreteBinOrdering::AscendingBinId,
        DiscreteBinOrdering::ValueDescending,
    ] {
        let mut histogram = HistogramAccumulatorState::discrete(
            "categories".into(),
            "AL".into(),
            ObservablePhase::Real,
            10,
            13,
            ordering,
            false,
            vec![],
        )
        .unwrap();
        histogram
            .configure_statistics(CovarianceMode::Dyadic, None)
            .unwrap();
        for weight in [1.0, 3.0] {
            histogram
                .fill_discrete_sample(&[
                    (10, 3.0 * weight),
                    (11, 4.0 * weight),
                    (12, -weight),
                    (13, -2.0 * weight),
                ])
                .unwrap();
        }
        let snapshot = histogram.snapshot();
        let pair = snapshot.integral(0..2).unwrap();
        assert_eq!(pair.mean, Some(14.0));
        assert_eq!(pair.error, Some(7.0));
        assert_eq!(snapshot.covariance(0, 1).unwrap(), 12.0);
        let pair = snapshot.integral(2..4).unwrap();
        assert_eq!(pair.mean, Some(-6.0));
        assert_eq!(pair.error, Some(3.0));
        assert!(snapshot.integral(1..3).is_err());
        assert!(snapshot.rebin(2).is_err());
    }
}

#[test]
fn identity_rebin_preserves_exact_state_and_unknown_statistics() {
    for weights in [&[][..], &[1.0][..], &[1.0, 3.0][..]] {
        let source = snapshot(CovarianceMode::None, weights);
        let layout = IndependentEstimateLayout::from_snapshots([&source]).unwrap();
        let contribution = layout.contribution(&source, 1.0).unwrap();
        let mut aggregate = layout.into_accumulator().unwrap();
        aggregate.add_contribution(&contribution).unwrap();
        let histogram = &aggregate.histograms()["x"];
        assert_eq!(histogram.rebin_at(&[0, 1, 2, 3, 4]).unwrap(), *histogram);
        assert!(histogram.rebin_at(&[0, 1, 1, 3, 4]).is_err());
    }
}

#[test]
fn sparse_rebin_does_not_invent_partially_recorded_cross_statistics() {
    let source = snapshot(
        CovarianceMode::Banded {
            max_bin_distance: 1,
        },
        &[1.0, 3.0],
    );
    let layout = IndependentEstimateLayout::from_snapshots([&source]).unwrap();
    let contribution = layout.contribution(&source, 1.0).unwrap();
    let mut aggregate = layout.into_accumulator().unwrap();
    aggregate.add_contribution(&contribution).unwrap();
    let histogram = &aggregate.histograms()["x"];
    let rebinned = histogram.rebin_at(&[0, 2, 3, 4]).unwrap();
    assert!(matches!(
        rebinned.covariance(0, 1),
        Err(ObservableError::MissingCovariance { .. })
    ));
    assert_eq!(
        rebinned.covariance(1, 2).unwrap().value,
        histogram.covariance(2, 3).unwrap().value
    );
    assert_eq!(rebinned.bin(0).unwrap(), histogram.integral(0..2).unwrap());
}

#[test]
fn large_sparse_rebin_retains_linear_statistical_storage() {
    let bin_count = 4096;
    let mut histogram = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
        title: "large sparse".into(),
        x_max: bin_count as f64,
        n_bins: bin_count,
        ..ContinuousHistogramConfig::default()
    })
    .unwrap();
    histogram
        .configure_statistics(
            CovarianceMode::Banded {
                max_bin_distance: 1,
            },
            None,
        )
        .unwrap();
    histogram
        .fill_continuous_sample(&[(0.5, 1.0), (1.5, 2.0), (2.5, 3.0)])
        .unwrap();
    histogram.fill_continuous_sample(&[]).unwrap();
    let source = ObservableSnapshotBundle {
        definition: None,
        histograms: BTreeMap::from([("x".into(), histogram.snapshot())]),
    };
    let layout = IndependentEstimateLayout::from_snapshots([&source]).unwrap();
    let contribution = layout.contribution(&source, 1.0).unwrap();
    let mut aggregate = layout.into_accumulator().unwrap();
    aggregate.add_contribution(&contribution).unwrap();
    let histogram = &aggregate.histograms()["x"];
    assert_eq!(
        histogram
            .rebin_at(&(0..=bin_count).collect::<Vec<_>>())
            .unwrap(),
        *histogram
    );
    let boundaries = (0..=bin_count)
        .filter(|&index| index != 1)
        .collect::<Vec<_>>();
    let rebinned = histogram.rebin_at(&boundaries).unwrap();
    assert_eq!(rebinned.bin(0).unwrap().mean, Some(1.5));
    assert_eq!(rebinned.bin(0).unwrap().error, Some(1.5));
    assert!(rebinned.layout().statistics().len() < 3 * bin_count);
}

#[test]
fn rebin_reconstructs_consistent_reporting_sums_from_centered_statistics() {
    for mode in [CovarianceMode::Full, CovarianceMode::Dyadic] {
        let mut histogram = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
            x_max: 4.0,
            n_bins: 4,
            ..ContinuousHistogramConfig::default()
        })
        .unwrap();
        histogram.configure_statistics(mode, None).unwrap();
        for value in [1e8, 1e8 + 1.0] {
            histogram
                .fill_continuous_sample(&[(0.5, value), (1.5, -1e8 + 1.0)])
                .unwrap();
        }
        let rebinned = histogram.snapshot().rebin_at(&[0, 2, 4]).unwrap();
        rebinned.validate().unwrap();
        assert_eq!(rebinned.bins[0].sum_weights, 3.0);
        assert_eq!(rebinned.bins[0].sum_weights_squared, 5.0);
        assert_eq!(rebinned.variance(0).unwrap(), 0.25);
        assert_eq!(rebinned.integral(0..1).unwrap().mean, Some(1.5));
    }
}

#[test]
fn compensated_churn_recovers_small_population_after_large_cancellation() {
    let small = snapshot(CovarianceMode::Full, &[1.0, 2.0, 3.0]);
    let layout = IndependentEstimateLayout::from_snapshots([&small]).unwrap();
    let tiny = layout.contribution(&small, 1e-12).unwrap();
    let huge = layout.contribution(&small, 1e12).unwrap();
    let mut aggregate = layout.into_accumulator().unwrap();
    aggregate.add_contribution(&tiny).unwrap();
    for _ in 0..1000 {
        aggregate.add_contribution(&huge).unwrap();
        aggregate.remove_contribution(&huge).unwrap();
    }
    let mean = aggregate.histograms()["x"].mean(0).unwrap();
    assert!((mean.value.unwrap() - 2e-12).abs() < 1e-25);
    let variance = aggregate.histograms()["x"].covariance(0, 0).unwrap();
    assert!((variance.value.unwrap() - 1e-24 / 3.0).abs() < 1e-37);
    assert!(mean.absolute_roundoff > 0.0);
}

#[test]
fn discrete_order_is_not_identity_and_titles_are_not_keys() {
    let mut histogram = HistogramAccumulatorState::discrete(
        "same".into(),
        "AL".into(),
        ObservablePhase::Real,
        -2,
        1,
        DiscreteBinOrdering::AscendingBinId,
        false,
        vec![],
    )
    .unwrap();
    histogram
        .configure_statistics(CovarianceMode::Full, None)
        .unwrap();
    histogram
        .fill_discrete_sample(&[(-2, 3.0), (1, -2.0)])
        .unwrap();
    histogram.fill_discrete_sample(&[]).unwrap();
    let source = ObservableSnapshotBundle {
        definition: None,
        histograms: BTreeMap::from([
            ("a".into(), histogram.snapshot()),
            ("b".into(), histogram.snapshot()),
        ]),
    };
    let mut reordered = source.clone();
    for histogram in reordered.histograms.values_mut() {
        histogram.bins.reverse();
        histogram.title = "new display title".into();
    }
    let layout = IndependentEstimateLayout::from_snapshots([&source, &reordered]).unwrap();
    let first = layout.contribution(&source, 1.0).unwrap();
    let second = layout.contribution(&reordered, 1.0).unwrap();
    assert_eq!(first, second);
    let mut aggregate = layout.into_accumulator().unwrap();
    aggregate.add_contribution(&first).unwrap();
    assert_eq!(aggregate.histograms().len(), 2);
    assert_eq!(aggregate.histograms()["a"].bin(0).unwrap().mean, Some(1.5));
    assert!(aggregate.histograms()["a"].rebin_at(&[0, 4]).is_err());
    let before = aggregate.clone();
    let mut bad = second.clone();
    bad.histograms.get_mut("b").unwrap().means[0] = Some(f64::INFINITY);
    assert!(aggregate.replace_contribution(&first, &bad).is_err());
    assert_eq!(aggregate, before);
    let mut wrong = first.clone();
    wrong.histograms.get_mut("b").unwrap().statistics[0] = Some(100.0);
    assert!(matches!(
        aggregate.remove_contribution(&wrong),
        Err(ObservableError::RebuildRequired)
    ));
    assert_eq!(aggregate, before);
}

#[test]
fn normalized_external_estimates_are_not_renormalized_by_fictitious_counts() {
    let source = snapshot(CovarianceMode::Full, &[1.0, 3.0]);
    let layout = IndependentEstimateLayout::from_snapshots([&source]).unwrap();
    let histogram = &layout.histograms()["x"];
    let normalized = NormalizedHistogram {
        present: true,
        means: vec![Some(2.0); 6],
        statistics: histogram
            .statistics()
            .iter()
            .map(|key| {
                Some(match key {
                    EstimateStatistic::Covariance { left, right } if left != right => -0.125,
                    EstimateStatistic::Covariance { .. } => 1.0,
                    EstimateStatistic::RangeVariance { start, end } => {
                        let count = (end - start) as f64;
                        count - 0.125 * count * (count - 1.0)
                    }
                    EstimateStatistic::IncludingFlowsVariance => 2.25,
                })
            })
            .collect(),
    };
    let contribution = layout
        .contribution_from_estimates(BTreeMap::from([("x".into(), normalized.clone())]), -3.0)
        .unwrap();
    let mut aggregate = layout.clone().into_accumulator().unwrap();
    aggregate.add_contribution(&contribution).unwrap();
    assert_eq!(aggregate.histograms()["x"].bin(0).unwrap().mean, Some(-6.0));
    assert_eq!(aggregate.histograms()["x"].bin(0).unwrap().error, Some(3.0));
    assert_eq!(
        aggregate.histograms()["x"].covariance(0, 1).unwrap().value,
        Some(-1.125)
    );
    let mut invalid = normalized.clone();
    invalid.statistics[0] = Some(-1.0);
    assert!(
        layout
            .contribution_from_estimates(BTreeMap::from([("x".into(), invalid)]), 1.0)
            .is_err()
    );
    let mut zero = normalized;
    zero.means.fill(Some(0.0));
    zero.statistics.fill(Some(0.0));
    layout
        .contribution_from_estimates(BTreeMap::from([("x".into(), zero)]), f64::MAX)
        .unwrap();
}
