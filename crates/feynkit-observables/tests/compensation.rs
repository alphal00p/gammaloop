//! Correlated fills of one draw can cancel far below their binary64 rounding
//! error. Each bin's draw value must keep their net across cuts, event groups,
//! same-draw parts and flow bins, and no correction may leak into the next draw.

use feynkit_kinematics::FourMomentum;
use feynkit_observables::{
    ContinuousHistogramConfig, DiscreteBinOrdering, Event, EventGroup, EventMetadata,
    EventProcessingRuntime, EventProcessingSettings, HistogramAccumulatorState,
    ObservableBundleDefinition, ObservablePhase, ObservableSample, ObservableSnapshotBundle,
};
use serde_json::json;
use spenso::algebra::complex::Complex;

fn unit_interval() -> HistogramAccumulatorState {
    HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
        title: "test".into(),
        x_min: 0.0,
        x_max: 1.0,
        n_bins: 1,
        ..ContinuousHistogramConfig::default()
    })
    .unwrap()
}

#[test]
fn cancelling_fills_keep_the_net_of_each_sample_including_flow_bins() {
    // Every surviving net lies below the binary64 spacing at 2^53, so recursive
    // summation returns zero in every bin.
    let big = 2.0_f64.powi(53);
    let mut discrete = HistogramAccumulatorState::discrete(
        "discrete".into(),
        "AL".into(),
        ObservablePhase::Real,
        -1,
        1,
        DiscreteBinOrdering::AscendingBinId,
        false,
        vec![],
    )
    .unwrap();
    discrete
        .fill_discrete_sample(&[
            (1, big),
            (0, big),
            (1, 1.0),
            (0, 1.0),
            (1, -big),
            (0, -big),
            (-1, big),
            (0, -big),
            (-1, 0.5),
            (0, -0.5),
            (-1, -big),
            (0, big),
        ])
        .unwrap();
    let bins = discrete
        .snapshot()
        .bins
        .iter()
        .map(|bin| {
            (
                bin.bin_id,
                bin.sum_weights,
                bin.sum_weights_squared,
                bin.entry_count,
            )
        })
        .collect::<Vec<_>>();
    assert_eq!(
        bins,
        [
            (Some(-1), 0.5, 0.25, 3),
            (Some(0), 0.5, 0.25, 6),
            (Some(1), 1.0, 1.0, 3)
        ]
    );

    let mut continuous = unit_interval();
    let fills = [-1.0, 0.5, 2.0]
        .into_iter()
        .flat_map(|value| [(value, big), (value, 1.0), (value, -big)])
        .collect::<Vec<_>>();
    continuous.fill_continuous_sample(&fills).unwrap();
    continuous.fill_continuous_sample(&[]).unwrap();
    continuous.fill_continuous_sample(&[(0.5, -2.0)]).unwrap();
    let snapshot = continuous.snapshot();
    assert_eq!(snapshot.sample_count, 3);
    for (bin, sum, sum_squared, entries) in [
        (&snapshot.underflow_bin, 1.0, 1.0, 3),
        (&snapshot.bins[0], -1.0, 5.0, 4),
        (&snapshot.overflow_bin, 1.0, 1.0, 3),
    ] {
        assert_eq!(bin.sum_weights, sum);
        assert_eq!(bin.sum_weights_squared, sum_squared);
        assert_eq!(bin.entry_count, entries);
    }

    // Parts of one draw cancel across `combine_same_draw` as well, in flow bins too.
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
        "observables": {"x": {"quantity": "x", "x_min": 0.0, "x_max": 1.0, "n_bins": 1}}
    }))
    .unwrap();
    let definition = ObservableBundleDefinition::new(&settings).unwrap();
    let event = |px: f64, weight: f64| {
        Event::new(
            vec![],
            vec![FourMomentum::from_args(3.0, px, 0.0, 0.0)],
            vec![],
            vec![1],
            Complex::new(weight, 0.0),
            EventMetadata::default(),
        )
        .unwrap()
    };
    let mut worker = definition.worker();
    let parts = [big, 1.0, -big]
        .into_iter()
        .map(|weight| {
            let groups = [-1.0, 0.5, 2.0].map(|px| vec![event(px, weight)]);
            worker.prepare_sample(&groups, &1.0).unwrap()
        })
        .collect::<Vec<ObservableSample>>();
    let combined = definition.combine_same_draw(&parts).unwrap();
    for bin in &combined.histograms()[0].bins {
        assert_eq!((bin.weight, bin.entry_count), (1.0, 3));
    }
    worker.accumulate_contribution(&combined).unwrap();
    let mut receiver = definition.accumulator();
    receiver.merge_delta(&worker.take_delta()).unwrap();
    let snapshot = receiver.snapshot_bundle();
    let histogram = &snapshot.histograms["x"];
    for bin in [
        &histogram.underflow_bin,
        &histogram.bins[0],
        &histogram.overflow_bin,
    ] {
        assert_eq!((bin.sum_weights, bin.sum_weights_squared), (1.0, 1.0));
    }
}

#[test]
fn cancelling_fills_keep_their_rounded_sample_net_across_groups_and_draws() {
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities": {"integral": {"type": "integral"}},
        "observables": {"integral": {"quantity": "integral", "domain": {"type": "single_bin"}}}
    }))
    .unwrap();
    let definition = ObservableBundleDefinition::new(&settings).unwrap();
    let weights = [
        10560.969711714162,
        -30608.709132364937,
        -30608.709132364937,
        -10583.729356286982,
        -0.22199162392535346,
        0.28733034171004934,
        -0.22199162392535346,
        0.28733034171004934,
        61240.047233308156,
    ];
    let multiplier = 8.34867561773159;
    // The exact sum of the fills fl(weight * multiplier), rounded once. Recursive
    // binary64 summation keeps only five digits of it: 1.2030592188239098e-5.
    let net = 1.2030688947728407e-5;
    let event = |weight: f64| {
        Event::new(
            vec![],
            vec![],
            vec![],
            vec![],
            Complex::new(weight, 0.0),
            EventMetadata::default(),
        )
        .unwrap()
    };
    let one_group = vec![weights.map(event).to_vec()];
    let (head, tail) = weights.split_at(4);
    let two_groups = vec![
        head.iter().copied().map(event).collect::<EventGroup<f64>>(),
        tail.iter().copied().map(event).collect(),
    ];
    let draws = [
        (&one_group, multiplier),
        (&two_groups, 0.0),
        (&two_groups, -multiplier),
        (&one_group, multiplier),
    ];

    let mut runtime = EventProcessingRuntime::from_settings(&settings).unwrap();
    // Distributed workers deliver each single-event group as its own part, whose
    // weight fl(weight * coefficient) is exact, and combine them per draw.
    let mut distributed = definition.worker();
    for (groups, coefficient) in draws {
        runtime.accumulate_sample(groups, &coefficient).unwrap();
        let mut part = definition.worker();
        let parts = groups
            .iter()
            .flatten()
            .map(|event| {
                part.prepare_sample(&[vec![event.clone()]], &coefficient)
                    .unwrap()
            })
            .collect::<Vec<_>>();
        distributed
            .accumulate_contribution(&definition.combine_same_draw(&parts).unwrap())
            .unwrap();
    }
    let snapshots: [ObservableSnapshotBundle; 2] =
        [runtime, distributed].map(|runtime| runtime.snapshot_bundle().unwrap());
    for snapshot in &snapshots {
        let histogram = &snapshot.histograms["integral"];
        assert_eq!(histogram.sample_count, 4);
        let bin = &histogram.bins[0];
        assert_eq!(bin.entry_count, 3 * weights.len());
        assert_eq!(bin.sum_weights, net);
        assert_eq!(bin.sum_weights_squared, 3.0 * (net * net));
    }
    assert_eq!(snapshots[0], snapshots[1]);
}
