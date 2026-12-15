//! Correlated fills of one draw can cancel far below their binary64 rounding
//! error. Each bin's draw value must keep their net across cuts, event groups,
//! same-draw parts and flow bins, and no correction may leak into the next draw.
//! Events above binary64 precision keep their net until the draw is rounded once.

use feynkit_kinematics::FourMomentum;
use feynkit_observables::{
    ContinuousHistogramConfig, DirectHistogramFill, DiscreteBinOrdering, Event, EventGroup,
    EventMetadata, EventProcessingRuntime, EventProcessingSettings, HistogramAccumulatorState,
    HistogramBinPosition, ObservableBundleDefinition, ObservableError, ObservablePhase,
    ObservableSample, ObservableScalar, ObservableSnapshotBundle,
};
use numerica::domains::float::{DoubleFloat, Float};
use serde_json::json;
use spenso::algebra::complex::Complex;
use std::slice;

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

/// One continuous `Px` bin on `[0, 1)`, optionally averaging nearby fills.
fn px_definition(misbinning_distance: f64) -> ObservableBundleDefinition {
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
        "observables": {"x": {"quantity": "x", "x_min": 0.0, "x_max": 1.0, "n_bins": 1,
            "misbinning_max_normalized_distance": misbinning_distance}}
    }))
    .unwrap();
    ObservableBundleDefinition::new(&settings).unwrap()
}

/// One object at `px` in units of one half, so that `-1`, `1` and `2` select the
/// underflow, the bin and the overflow of [`px_definition`].
fn px_event<Scalar: ObservableScalar>(half_px: i64, weight: Scalar) -> Event<Scalar> {
    let zero = weight.zero();
    let px = weight.from_i64(half_px) / weight.from_usize(2);
    Event::new(
        vec![],
        vec![FourMomentum::from_args(
            weight.from_usize(3),
            px,
            zero.clone(),
            zero.clone(),
        )],
        vec![],
        vec![1],
        Complex::new(weight, zero),
        EventMetadata::default(),
    )
    .unwrap()
}

fn prepare<Scalar: ObservableScalar>(
    definition: &ObservableBundleDefinition,
    groups: &[EventGroup<Scalar>],
    coefficient: &Scalar,
) -> ObservableSample {
    definition
        .worker()
        .prepare_sample(groups, coefficient)
        .unwrap()
}

/// Weights and entry counts of the bin, underflow and overflow that were filled.
fn weights(sample: &ObservableSample) -> Vec<(f64, usize)> {
    sample.histograms()[0]
        .bins
        .iter()
        .map(|bin| (bin.weight, bin.entry_count))
        .collect()
}

/// `10^14 + 1 + 1/256` is not representable in binary64, where the spacing at
/// `10^14` is `1/64`, so fills rounded before their sum would leave a net of one.
fn assert_native_net_survives<Scalar: ObservableScalar>(one: Scalar) {
    const NET: f64 = 1.003_906_25;
    let big = one.from_usize(10).pow(14);
    let bare = big.clone() + &one + one.clone() / one.from_usize(256);
    let counterterm = -big;
    assert_eq!(bare.to_f64() + counterterm.to_f64(), 1.0);

    let definition = px_definition(0.0);
    let positions = [-1, 1, 2];
    let fills = |weight: &Scalar| positions.map(|half_px| px_event(half_px, weight.clone()));
    let one_group = vec![[fills(&bare), fills(&counterterm)].concat()];
    let two_groups = vec![fills(&bare).to_vec(), fills(&counterterm).to_vec()];
    for groups in [&one_group, &two_groups] {
        assert_eq!(weights(&prepare(&definition, groups, &one)), [(NET, 2); 3]);
        let coefficient = -one.from_usize(4);
        assert_eq!(
            weights(&prepare(&definition, groups, &coefficient)),
            [(-4.0 * NET, 2); 3]
        );
    }

    // Cluster averaging shares the native net equally between its members.
    let clustered = px_definition(0.5);
    let group = vec![px_event(1, bare.clone()), px_event(1, counterterm.clone())];
    let sample = prepare(&clustered, &[group], &one);
    assert_eq!(weights(&sample), [(NET, 2)]);
    assert_eq!(sample.histograms()[0].bins[0].mitigated_fill_count, 2);

    // Parts are rounded to binary64 before they are combined.
    let parts = [&bare, &counterterm]
        .map(|weight| prepare(&definition, &[vec![px_event(1, weight.clone())]], &one));
    assert_eq!(
        weights(&definition.combine_same_draw(&parts).unwrap()),
        [(1.0, 2)]
    );
}

#[test]
fn event_precision_cancellations_survive_until_the_draw_is_rounded() {
    assert_native_net_survives(DoubleFloat::from(1.0));
    for precision in [113, 192] {
        assert_native_net_survives(Float::with_val(precision, 1));
    }
}

#[test]
fn same_draw_parts_keep_only_the_residuals_of_their_rounded_weights() {
    let big = 2.0_f64.powi(53);
    let definition = px_definition(0.0);
    let part = |weights: &[f64]| {
        let group = weights.iter().map(|&weight| px_event(1, weight)).collect();
        prepare(&definition, &[group], &1.0)
    };
    let combine = |parts: &[&[f64]]| {
        let parts = parts
            .iter()
            .map(|weights| part(weights))
            .collect::<Vec<_>>();
        weights(&definition.combine_same_draw(&parts).unwrap())
    };
    // One draw, or parts whose own weights are exact, keep the net of one.
    assert_eq!(weights(&part(&[big, 1.0, -big])), [(1.0, 3)]);
    assert_eq!(combine(&[&[big, 1.0, -big]]), [(1.0, 3)]);
    assert_eq!(combine(&[&[big], &[1.0], &[-big]]), [(1.0, 3)]);
    assert_eq!(combine(&[&[big, -big], &[1.0]]), [(1.0, 3)]);
    // The part [2^53, 1] rounds to 2^53, so its residual is lost before combination.
    assert_eq!(weights(&part(&[big, 1.0])), [(big, 2)]);
    assert_eq!(combine(&[&[big, 1.0], &[-big]]), [(0.0, 3)]);
}

#[test]
fn same_draw_combination_rejects_a_correction_that_overflows() {
    let step = 2.0_f64.powi(969);
    assert_eq!(f64::MAX + step + step, f64::MAX);
    let definition = px_definition(0.0);
    let parts = [f64::MAX, step, step]
        .map(|weight| prepare(&definition, &[vec![px_event(1, weight)]], &1.0));
    assert!(definition.combine_same_draw(&parts[..2]).is_ok());
    assert!(matches!(
        definition.combine_same_draw(&parts),
        Err(ObservableError::InvalidMoments)
    ));
}

#[test]
fn fill_products_keep_representable_weights_with_extreme_factors() {
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities": {"x": {"type": "particle", "pdgs": [1], "computation": "moments",
            "quantity": "Px", "moments": {"basis": "monomial", "degree": 1}}},
        "observables": {"x": {"quantity": "x", "domain": {"type": "moments"}}}
    }))
    .unwrap();
    let definition = ObservableBundleDefinition::new(&settings).unwrap();
    let power = |exponent: i32| 2.0_f64.powi(exponent);
    for (weight, modifier, coefficient, first_moment) in [
        (-600, -500, 1000, power(-100)),
        (600, 500, -1000, power(100)),
    ] {
        let event = Event::new(
            vec![],
            vec![FourMomentum::from_args(1.0, power(modifier), 0.0, 0.0)],
            vec![],
            vec![1],
            Complex::new(power(weight), 0.0),
            EventMetadata::default(),
        )
        .unwrap();
        let sample = prepare(&definition, &[vec![event]], &power(coefficient));
        assert_eq!(
            weights(&sample),
            [(power(weight + coefficient), 1), (first_moment, 1)]
        );
        assert_eq!(sample.histograms()[0].statistics.nan_value_count, 0);
    }
}

/// Direct fills replace the events of their histogram only, sum at their own
/// precision and validate their target.
fn assert_direct_fills_keep_native_nets<Scalar: ObservableScalar>(one: Scalar) {
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities": {
            "x": {"type": "particle", "pdgs": [1], "quantity": "Px"},
            "m": {"type": "particle", "pdgs": [1], "computation": "moments",
                "quantity": "Px", "moments": {"basis": "monomial", "degree": 1}}
        },
        "observables": {
            "m": {"quantity": "m", "domain": {"type": "moments"}},
            "x": {"quantity": "x", "x_min": 0.0, "x_max": 1.0, "n_bins": 1}
        }
    }))
    .unwrap();
    let definition = ObservableBundleDefinition::new(&settings).unwrap();
    let mut worker = definition.worker();
    let big = one.from_usize(10).pow(14);
    let bare = big.clone() + &one + one.clone() / one.from_usize(256);
    let complex = |re: Scalar| Complex::new(re, one.zero());
    let fill = DirectHistogramFill {
        observable: "m".to_owned(),
        bins: vec![
            (HistogramBinPosition::InRange(1), complex(bare)),
            (HistogramBinPosition::InRange(1), complex(-big)),
            (HistogramBinPosition::Overflow, complex(one.clone())),
        ],
    };
    let events = [vec![px_event(1, one.clone())]];
    let sample = worker
        .prepare_sample_with_direct_fills(&events, slice::from_ref(&fill), &one)
        .unwrap();
    let bins = |index: usize| {
        sample.histograms()[index]
            .bins
            .iter()
            .map(|bin| (bin.index, bin.weight, bin.entry_count))
            .collect::<Vec<_>>()
    };
    // Observables are indexed by sorted name: `m` is direct, `x` is event-driven.
    assert_eq!(bins(0), [(1, 1.003_906_25, 2), (3, 1.0, 1)]);
    assert_eq!(bins(1), [(0, 1.0, 1)]);

    let out_of_range = DirectHistogramFill {
        observable: "m".to_owned(),
        bins: vec![(HistogramBinPosition::InRange(2), complex(one.clone()))],
    };
    assert!(
        worker
            .prepare_sample_with_direct_fills(&events, &[out_of_range], &one)
            .is_err()
    );
    let unknown = DirectHistogramFill {
        observable: "missing".to_owned(),
        bins: vec![],
    };
    assert!(
        worker
            .prepare_sample_with_direct_fills(&events, &[unknown], &one)
            .is_err()
    );
    assert!(
        worker
            .prepare_sample_with_direct_fills(&events, &[fill.clone(), fill], &one)
            .is_err()
    );
}

#[test]
fn direct_fills_replace_their_histogram_and_keep_native_nets() {
    assert_direct_fills_keep_native_nets(DoubleFloat::from(1.0));
    for precision in [113, 192] {
        assert_direct_fills_keep_native_nets(Float::with_val(precision, 1));
    }
}
