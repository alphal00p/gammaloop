use feynkit_observables::{
    ContinuousHistogramConfig, CovarianceMode, DiscreteBinOrdering, HistogramAccumulatorState,
    HistogramSnapshot, ObservablePhase, ObservableValueTransform,
};
use serde_json::json;

fn snapshot(bins: usize, mode: CovarianceMode) -> HistogramSnapshot {
    let mut histogram = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
        title: "x".into(),
        type_description: "AL".into(),
        phase: ObservablePhase::Real,
        value_transform: ObservableValueTransform::Identity,
        x_min: 0.0,
        x_max: bins as f64,
        include_upper_edge: false,
        log_x_axis: false,
        log_y_axis: false,
        n_bins: bins,
    })
    .unwrap();
    histogram.configure_statistics(mode).unwrap();
    histogram.snapshot()
}

fn partitions(bins: usize) -> impl Iterator<Item = Vec<usize>> {
    (0..1usize << (bins - 1)).map(move |mask| {
        let mut boundaries = vec![0];
        boundaries.extend((1..bins).filter(|boundary| mask & (1 << (boundary - 1)) != 0));
        boundaries.push(bins);
        boundaries
    })
}

#[test]
fn descriptor_matches_all_small_partitions_and_repeated_rebinnings() {
    for bins in 1..=8 {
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
                max_bin_distance: 3,
            },
            CovarianceMode::Dyadic,
        ] {
            let histogram = snapshot(bins, mode);
            let descriptor = histogram.rebinning_descriptor();
            for boundaries in partitions(bins) {
                let expected = boundaries.windows(2).all(|range| {
                    let width = range[1] - range[0];
                    width == 1
                        || range == [0, bins]
                        || match mode {
                            CovarianceMode::None => false,
                            CovarianceMode::Full => true,
                            CovarianceMode::Banded { max_bin_distance } => {
                                width <= max_bin_distance + 1
                            }
                            CovarianceMode::Dyadic => (1..=bins.next_power_of_two().ilog2())
                                .map(|level| 1usize << level)
                                .any(|size| {
                                    range[0].is_multiple_of(size)
                                        && range[1] == (range[0] + size).min(bins)
                                }),
                        }
                });
                assert_eq!(descriptor.check_boundaries(&boundaries).is_ok(), expected);
                let result = histogram.rebin_at(&boundaries);
                assert_eq!(result.is_ok(), expected);
                if let Ok(coarse) = result {
                    let remaining = coarse.rebinning_descriptor();
                    for next in partitions(coarse.bins.len()) {
                        let original = next
                            .iter()
                            .map(|&boundary| boundaries[boundary])
                            .collect::<Vec<_>>();
                        assert_eq!(
                            remaining.check_boundaries(&next).is_ok(),
                            descriptor.check_boundaries(&original).is_ok()
                        );
                        assert_eq!(
                            remaining.check_boundaries(&next).is_ok(),
                            coarse.rebin_at(&next).is_ok()
                        );
                    }
                }
            }
            let expected = (1..=bins)
                .filter(|&factor| histogram.rebin(factor).is_ok())
                .collect::<Vec<_>>();
            assert_eq!(descriptor.uniform_factors().collect::<Vec<_>>(), expected);
        }
    }
}

#[test]
fn descriptor_is_compact_and_does_not_depend_on_sample_values() {
    assert_eq!(
        snapshot(2, CovarianceMode::None).rebinning_descriptor(),
        snapshot(2, CovarianceMode::Full).rebinning_descriptor()
    );
    let full = snapshot(1024, CovarianceMode::Full);
    let descriptor = full.rebinning_descriptor();
    assert_eq!(descriptor.contiguous_end_limits().len(), 1024);
    assert!(
        descriptor
            .contiguous_end_limits()
            .iter()
            .all(|end| *end == 1024)
    );
    assert!(descriptor.aggregate_ranges().is_empty());
    let none = snapshot(8, CovarianceMode::None).rebinning_descriptor();
    assert_eq!(none.uniform_factors().collect::<Vec<_>>(), [1, 8]);
    assert_eq!(none.aggregate_ranges().len(), 1);
    assert_eq!(none.aggregate_ranges()[0], 0..8);
    let banded = snapshot(
        8,
        CovarianceMode::Banded {
            max_bin_distance: 1,
        },
    );
    assert_eq!(
        banded
            .rebinning_descriptor()
            .uniform_factors()
            .collect::<Vec<_>>(),
        [1, 2, 8]
    );
    assert_eq!(
        banded
            .rebin(2)
            .unwrap()
            .rebinning_descriptor()
            .uniform_factors()
            .collect::<Vec<_>>(),
        [1, 4]
    );
    for invalid in [
        vec![],
        vec![0],
        vec![1, 8],
        vec![0, 0, 8],
        vec![0, 9, 8],
        vec![0, 7],
    ] {
        assert!(none.check_boundaries(&invalid).is_err());
    }
    let mut filled = full.clone().into_accumulator_state().unwrap();
    filled.fill_continuous_sample(&[(0.5, 3.0)]).unwrap();
    assert_eq!(filled.snapshot().rebinning_descriptor(), descriptor);
    let mut numerically_invalid = filled.snapshot();
    numerically_invalid.bins[0].sum_weights_squared = f64::NAN;
    assert_eq!(numerically_invalid.rebinning_descriptor(), descriptor);
    let mut malformed = serde_json::to_value(&full).unwrap();
    malformed["correlations"]["rows"] = json!([]);
    let malformed: HistogramSnapshot = serde_json::from_value(malformed).unwrap();
    assert!(!malformed.rebinning_descriptor().is_supported());
    assert!(malformed.rebin_at(&[0, 1024]).is_err());
}

#[test]
fn discrete_descriptor_explicitly_reports_unsupported() {
    let histogram = HistogramAccumulatorState::discrete(
        "category".into(),
        "AL".into(),
        ObservablePhase::Real,
        0,
        1,
        DiscreteBinOrdering::AscendingBinId,
        false,
        vec![None; 2],
    )
    .unwrap();
    let descriptor = histogram.snapshot().rebinning_descriptor();
    assert!(!descriptor.is_supported());
    assert!(descriptor.uniform_factors().next().is_none());
    assert!(descriptor.check_boundaries(&[0, 1, 2]).is_err());
}
