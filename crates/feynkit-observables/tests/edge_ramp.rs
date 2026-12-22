use bincode::{config, serde as bincode_serde};
use feynkit_kinematics::FourMomentum;
use feynkit_observables::{
    Event, EventMetadata, EventProcessingSettings, HistogramEstimator, HistogramSettings,
    HistogramSnapshot, ObservableBatchDelta, ObservableBundleDefinition, ObservableSettings,
    ObservableSnapshotBundle, ObservableValueTransform,
};
use serde_json::json;
use spenso::algebra::complex::Complex;
use std::slice;

/// Four unit-width bins on `[0, 4]`, so coordinates are positions in bin widths.
fn ramp_settings(width: f64) -> EventProcessingSettings {
    serde_json::from_value(json!({
        "quantities": {"x": {"type": "particle", "pdgs": [5], "quantity": "Px"}},
        "observables": {"x": {"quantity": "x", "x_min": 0.0, "x_max": 4.0, "n_bins": 4,
            "edge_ramp_width": width,
            "covariance": {"type":"full"}}}
    }))
    .unwrap()
}

fn weighted_entry(coordinate: f64, weight: f64) -> Event<f64> {
    Event::new(
        vec![],
        vec![FourMomentum::from_args(1024.0, coordinate, 0., 0.)],
        vec![],
        vec![5],
        Complex::new(weight, 0.),
        EventMetadata::default(),
    )
    .unwrap()
}

fn filled(settings: &EventProcessingSettings, entries: &[(f64, f64)]) -> HistogramSnapshot {
    let mut worker = ObservableBundleDefinition::new(settings).unwrap().worker();
    let group: Vec<_> = entries
        .iter()
        .map(|&(value, weight)| weighted_entry(value, weight))
        .collect();
    worker.accumulate_sample(&[group], &1.).unwrap();
    worker.snapshot_bundle().unwrap().histograms["x"].clone()
}

#[test]
fn unit_ramps_share_entries_between_adjacent_in_range_bins() {
    let definition = ObservableBundleDefinition::new(&ramp_settings(1.)).unwrap();
    let mut group: Vec<_> = [(1.5, 8.), (2.25, 4.), (0.25, -8.), (3.75, 16.), (4.75, 2.)]
        .map(|(value, weight)| weighted_entry(value, weight))
        .into();
    let mut worker = definition.worker();
    let sample = worker.prepare_sample(slice::from_ref(&group), &1.).unwrap();
    group.reverse();
    assert_eq!(sample, worker.prepare_sample(&[group], &1.).unwrap());
    worker.accumulate_contribution(&sample).unwrap();
    let snapshot = worker.snapshot_bundle().unwrap();
    let hist = &snapshot.histograms["x"];
    // The shares of the four in-range entries add up to four.
    assert_eq!(hist.statistics.in_range_entry_count, 4.);
    assert_eq!(hist.statistics.mitigated_cluster_count, 0);
    // Only the entry at 2.25 straddles a ramp, and each bin counts its share. The entries
    // at 0.25 and 3.75 lie within half a width of the outermost edges, which stay sharp,
    // and the flow entry fills the overflow alone. Ramps form no clusters.
    for (bin, weight, entries) in [
        (&hist.underflow_bin, 0., 0.),
        (&hist.bins[0], -8., 1.),
        (&hist.bins[1], 9., 1.25),
        (&hist.bins[2], 3., 0.75),
        (&hist.bins[3], 16., 1.),
        (&hist.overflow_bin, 2., 1.),
    ] {
        assert_eq!(bin.sum_weights, weight);
        assert_eq!(bin.entry_count, entries);
        assert_eq!(bin.mitigated_fill_count, 0);
    }
    assert_eq!(hist.integral_including_flows().unwrap().mean, Some(22.));
    let coarse = hist.rebin(2).unwrap();
    assert_eq!(
        coarse.statistical_status().estimator,
        HistogramEstimator::EdgeRamp { width: 1. }
    );
    assert_eq!(
        coarse
            .bins
            .iter()
            .map(|bin| bin.entry_count)
            .collect::<Vec<_>>(),
        [2.25, 1.75]
    );
    assert_eq!(coarse.statistics, hist.statistics);
    let bytes = bincode_serde::encode_to_vec(hist, config::standard()).unwrap();
    let (restored, consumed): (HistogramSnapshot, _) =
        bincode_serde::decode_from_slice(&bytes, config::standard()).unwrap();
    assert_eq!(consumed, bytes.len());
    assert_eq!(restored, *hist);
}

#[test]
fn ramp_width_sets_the_shared_range_and_the_plateau() {
    for (width, value, shares) in [
        // Inside a half-width ramp, and exactly at its end.
        (0.5, 2.125, [0., 0.25, 0.75, 0.]),
        (0.5, 2.25, [0., 0., 1., 0.]),
        // Wider than a bin: the plateau drops to 1 / width.
        (2., 1.5, [0.25, 0.5, 0.25, 0.]),
        (2., 2., [0., 0.5, 0.5, 0.]),
    ] {
        let hist = filled(&ramp_settings(width), &[(value, 16.)]);
        for (bin, share) in hist.bins.iter().zip(shares) {
            assert_eq!(bin.sum_weights, 16. * share, "width {width}, value {value}");
            assert_eq!(bin.entry_count, share);
            assert_eq!(bin.mitigated_fill_count, 0);
        }
        assert_eq!(
            hist.underflow_bin.entry_count + hist.overflow_bin.entry_count,
            0.0
        );
    }
}

#[test]
fn outermost_edges_stay_sharp() {
    // A ramp two bin widths wide reaches one bin beyond each outermost edge. In range,
    // the first and last bins keep that part; outside, an entry fills its flow bin alone.
    let settings = |include_upper_edge| {
        let mut settings = ramp_settings(2.);
        let HistogramSettings::Continuous(histogram) =
            &mut settings.observables.get_mut("x").unwrap().histogram
        else {
            unreachable!("the ramp settings are continuous");
        };
        histogram.include_upper_edge = include_upper_edge;
        settings
    };
    for (closed, value, underflow, shares, overflow) in [
        (false, -0.25, 1., [0.; 4], 0.),
        (false, 0., 0., [1., 0., 0., 0.], 0.),
        (false, 0.5, 0., [0.75, 0.25, 0., 0.], 0.),
        (false, 3.5, 0., [0., 0., 0.25, 0.75], 0.),
        (false, 4., 0., [0.; 4], 1.),
        (true, 4., 0., [0., 0., 0., 1.], 0.),
        (false, 4.25, 0., [0.; 4], 1.),
    ] {
        let hist = filled(&settings(closed), &[(value, 16.)]);
        let context = format!("value {value}, closed upper edge {closed}");
        assert_eq!(hist.underflow_bin.sum_weights, 16. * underflow, "{context}");
        assert_eq!(hist.overflow_bin.sum_weights, 16. * overflow, "{context}");
        for (bin, share) in hist.bins.iter().zip(shares) {
            assert_eq!(bin.sum_weights, 16. * share, "{context}");
        }
    }
}

#[test]
fn ramps_bound_the_effect_of_cancelling_entries_across_an_edge() {
    let entries = [(1.999, 1e12), (2.001, 1. - 1e12)];
    let sharp = filled(&ramp_settings(0.), &entries);
    assert_eq!(sharp.bins[1].sum_weights, 1e12);
    let hist = filled(&ramp_settings(1.), &entries);
    // Each bin's share changes by 0.002 between the two entries.
    assert!((hist.bins[1].sum_weights - (2e9 + 0.499)).abs() < 1.);
    assert!((hist.bins[2].sum_weights - (-2e9 + 0.501)).abs() < 1.);
    assert!((hist.bins[1].sum_weights + hist.bins[2].sum_weights - 1.).abs() < 1e-3);
}

#[test]
fn ramps_use_transformed_coordinates() {
    let mut settings = ramp_settings(1.);
    settings.observables.get_mut("x").unwrap().value_transform = ObservableValueTransform::Log10;
    // log10(100) = 2 lies on an edge and is shared equally.
    let hist = filled(&settings, &[(100., 8.)]);
    assert_eq!(hist.bins[1].sum_weights, 4.);
    assert_eq!(hist.bins[2].sum_weights, 4.);
}

#[test]
fn ramp_settings_check_the_width_and_keep_distinct_estimator_identities() {
    let sharp = ObservableBundleDefinition::new(&ramp_settings(0.)).unwrap();
    let mut settings = ramp_settings(0.);
    settings.observables.get_mut("x").unwrap().edge_ramp_width = None;
    let omitted = ObservableBundleDefinition::new(&settings).unwrap();
    assert_eq!(sharp.id(), omitted.id());
    assert_eq!(
        filled(&ramp_settings(0.), &[(2., 1.)])
            .statistical_status()
            .estimator,
        HistogramEstimator::Unmodified
    );
    let unit = ObservableBundleDefinition::new(&ramp_settings(1.)).unwrap();
    let half = ObservableBundleDefinition::new(&ramp_settings(0.5)).unwrap();
    assert_ne!(unit.id(), sharp.id());
    assert_ne!(unit.id(), half.id());

    for width in [-1., f64::NEG_INFINITY, f64::INFINITY, f64::NAN] {
        settings.observables.get_mut("x").unwrap().edge_ramp_width = Some(width);
        assert!(ObservableBundleDefinition::new(&settings).is_err());
    }
    for invalid in ["-0.01", "nan", "inf", "-inf"] {
        assert!(
            toml::from_str::<ObservableSettings>(&format!(
                "quantity='x'\nedge_ramp_width={invalid}"
            ))
            .is_err()
        );
    }
    let both = "quantity='x'\nedge_ramp_width=1.0\nmisbinning_max_normalized_distance=0.5";
    assert!(
        toml::from_str::<ObservableSettings>(both)
            .unwrap_err()
            .to_string()
            .contains("mutually exclusive")
    );
    let discrete = "quantity='x'\nkind='discrete'\nedge_ramp_width=1.0\n\
        domain={type='explicit_range',min=0,max=1}";
    assert!(toml::from_str::<ObservableSettings>(discrete).is_err());

    let parsed: ObservableSettings = toml::from_str("quantity='x'\nedge_ramp_width=0.5").unwrap();
    assert_eq!(parsed.edge_ramp_width, Some(0.5));
    assert!(
        toml::to_string(&parsed)
            .unwrap()
            .contains("edge_ramp_width = 0.5")
    );
    let plain: ObservableSettings = toml::from_str("quantity='x'").unwrap();
    assert!(!toml::to_string(&plain).unwrap().contains("edge_ramp_width"));
}

/// Entry counts of the bins, then the underflow and the overflow.
fn entry_counts(hist: &HistogramSnapshot) -> Vec<f64> {
    hist.bins
        .iter()
        .chain([&hist.underflow_bin, &hist.overflow_bin])
        .map(|bin| bin.entry_count)
        .collect()
}

#[test]
fn sharp_and_cluster_fills_count_whole_entries() {
    let entries = [
        (-1., 1.),
        (0.25, 1.),
        (0.5, 2.),
        (1.5, -1.),
        (2.875, 4.),
        (3.125, 1.),
        (5., 2.),
    ];
    let mut cluster = ramp_settings(0.);
    let observable = cluster.observables.get_mut("x").unwrap();
    observable.edge_ramp_width = None;
    observable.misbinning_max_normalized_distance = Some(0.5);
    for (settings, mitigated) in [(ramp_settings(0.), 0), (cluster, 4)] {
        let hist = filled(&settings, &entries);
        let counts = entry_counts(&hist);
        assert!(counts.iter().all(|count| count.fract() == 0.), "{counts:?}");
        assert_eq!(counts.iter().sum::<f64>(), 7.);
        let bins = || {
            hist.bins
                .iter()
                .chain([&hist.underflow_bin, &hist.overflow_bin])
        };
        // Mitigated fills are whole entries, so no bin has more of them than entries.
        assert!(bins().all(|bin| bin.mitigated_fill_count as f64 <= bin.entry_count));
        assert_eq!(
            bins().map(|bin| bin.mitigated_fill_count).sum::<usize>(),
            mitigated
        );
    }
}

#[test]
fn share_sums_survive_deltas_merges_removal_and_checkpoints() {
    let definition = ObservableBundleDefinition::new(&ramp_settings(1.)).unwrap();
    let mut worker = definition.worker();
    let group: Vec<_> = [(1.5, 8.), (2.25, 4.), (0.25, -8.), (3.75, 16.)]
        .map(|(value, weight)| weighted_entry(value, weight))
        .into();
    worker.accumulate_sample(&[group], &1.).unwrap();
    let once = worker.snapshot_bundle().unwrap().histograms["x"].clone();
    assert_eq!(entry_counts(&once), [1., 1.25, 0.75, 1., 0., 0.]);

    let delta = worker.take_delta();
    let bytes = bincode_serde::encode_to_vec(&delta, config::standard()).unwrap();
    let (decoded, consumed): (ObservableBatchDelta, _) =
        bincode_serde::decode_from_slice(&bytes, config::standard()).unwrap();
    assert_eq!(consumed, bytes.len());
    assert_eq!(decoded, delta);

    let mut receiver = definition.accumulator();
    receiver.merge_delta(&decoded).unwrap();
    receiver.merge_delta(&decoded).unwrap();
    let twice = receiver.snapshot_bundle();
    let doubled = entry_counts(&once)
        .iter()
        .map(|count| 2. * count)
        .collect::<Vec<_>>();
    assert_eq!(entry_counts(&twice.histograms["x"]), doubled);
    assert_eq!(twice.histograms["x"].statistics.in_range_entry_count, 8.);

    let json = serde_json::to_string(&twice).unwrap();
    let restored: ObservableSnapshotBundle = serde_json::from_str(&json).unwrap();
    assert_eq!(restored, twice);
    let mut snapshot_merged = definition.accumulator();
    snapshot_merged
        .prepare_merge_snapshot(&restored)
        .unwrap()
        .commit();
    assert_eq!(snapshot_merged.snapshot_bundle(), twice);

    receiver.remove_delta(&decoded).unwrap();
    assert_eq!(
        entry_counts(&receiver.snapshot_bundle().histograms["x"]),
        entry_counts(&once)
    );
}

#[test]
fn removing_every_draw_empties_bins_whose_shares_rounded() {
    // None of these shares is a dyadic fraction, so their sums round.
    let definition = ObservableBundleDefinition::new(&ramp_settings(1.)).unwrap();
    let deltas = [1.6, 2.3, 2.45, 1.85].map(|value| {
        let mut worker = definition.worker();
        worker
            .accumulate_sample(&[vec![weighted_entry(value, 0.1)]], &1.)
            .unwrap();
        worker.take_delta()
    });
    let mut receiver = definition.accumulator();
    for delta in &deltas {
        receiver.merge_delta(delta).unwrap();
    }
    for delta in &deltas {
        receiver.remove_delta(delta).unwrap();
    }
    assert_eq!(
        receiver.snapshot_bundle(),
        definition.accumulator().snapshot_bundle()
    );
}
