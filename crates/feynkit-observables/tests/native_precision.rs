//! Per-draw bin sums keep the precision of their events and compensate their rounding, so
//! fills cancelling beyond binary64 precision keep their net in every histogram.

use feynkit_kinematics::FourMomentum;
use feynkit_observables::{
    Event, EventGroup, EventMetadata, EventProcessingRuntime, EventProcessingSettings,
    ObservableBundleDefinition, ObservableScalar,
};
use numerica::domains::float::{DoubleFloat, Float, FloatLike};
use numerica::domains::rational::Rational;
use serde_json::json;
use spenso::algebra::complex::Complex;

/// Sharp hemispheres of the top quark about the electron beam, `B = [-1, 0)` and `F = [0, 1]`,
/// the integral `F + B` filled independently from the same events, and the backward events
/// passing a cut.
fn settings(misbinning_distance: Option<f64>) -> EventProcessingSettings {
    let mut hemispheres = json!({"quantity": "cos_theta", "x_min": -1.0, "x_max": 1.0,
        "n_bins": 2, "include_upper_edge": true});
    if let Some(distance) = misbinning_distance {
        hemispheres["misbinning_max_normalized_distance"] = json!(distance);
    }
    serde_json::from_value(json!({
        "quantities": {
            "cos_theta": {"type": "particle", "pdgs": [6], "quantity": "CosTheta", "beam_pdg": 11},
            "integral": {"type": "integral"}
        },
        "selectors": {
            "is_backward": {"quantity": "cos_theta", "selector": "value_range", "max": 0.0,
                "active": false}
        },
        "observables": {
            "hemispheres": hemispheres,
            "integral": {"quantity": "integral", "domain": {"type": "single_bin"}},
            "backward": {"quantity": "integral", "selections": ["is_backward"],
                "domain": {"type": "single_bin"}}
        }
    }))
    .unwrap()
}

/// One accepted top quark at `cos θ` about the electron, which moves along `+z`.
fn event<Scalar: ObservableScalar>(cos_theta: f64, weight: Scalar) -> Event<Scalar> {
    let lift = |value: f64| weight.from_rational(&Rational::try_from(value).unwrap());
    let momentum =
        |energy, px, pz| FourMomentum::from_args(lift(energy), lift(px), lift(0.0), lift(pz));
    let sine = (1.0 - cos_theta * cos_theta).sqrt();
    Event::new(
        vec![momentum(1.0, 0.0, -1.0), momentum(1.0, 0.0, 1.0)],
        vec![momentum(2.0, sine, cos_theta)],
        vec![-11, 11],
        vec![6],
        Complex::new(weight.clone(), weight.zero()),
        EventMetadata::default(),
    )
    .unwrap()
}

/// Two event groups whose hemisphere nets `F = 1` and `B = -3` survive only beyond binary64
/// precision: each event weight is `±big` plus at most a net of order one.
fn cancelling_groups<Scalar: ObservableScalar>(big: &Scalar) -> Vec<EventGroup<Scalar>> {
    let shifted = |net: i64| big.clone() + &big.from_i64(net);
    vec![
        vec![event(0.5, shifted(1)), event(-0.25, shifted(-3))],
        vec![event(-0.75, -big.clone()), event(0.03, -big.clone())],
    ]
}

fn assert_close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-12 * expected.abs(),
        "{actual:e} differs from {expected:e}"
    );
}

/// Accumulate the cancelling groups with outer weights `1` and `-1/2`, and a zero-weight miss.
fn assert_cancelling_groups_keep_their_nets<Scalar: ObservableScalar>(big: Scalar) {
    let mut runtime = EventProcessingRuntime::from_settings(&settings(None)).unwrap();
    let groups = cancelling_groups(&big);
    for coefficient in [big.one(), -(big.one() / big.from_usize(2)), big.zero()] {
        runtime.accumulate_sample(&groups, &coefficient).unwrap();
    }
    let snapshot = runtime.snapshot_bundle().unwrap();
    let hemispheres = &snapshot.histograms["hemispheres"];
    assert_eq!(hemispheres.sample_count, 3);
    let [backward, forward] = [0, 1].map(|bin| hemispheres.bins[bin].sum_weights);
    // Samples (F, B) = (1, -3) and (-1/2, 3/2).
    assert_close(forward, 0.5);
    assert_close(backward, -1.5);
    assert_close(forward + backward, -1.0);
    assert_close(forward - backward, 2.0);
    assert_close(hemispheres.bins[1].sum_weights_squared, 1.25);
    assert_close(hemispheres.bins[0].sum_weights_squared, 11.25);
    assert_eq!(
        hemispheres
            .bins
            .iter()
            .map(|bin| bin.entry_count)
            .sum::<f64>(),
        8.0
    );
    let integral = &snapshot.histograms["integral"].bins[0];
    assert_close(integral.sum_weights, -1.0);
    assert_close(integral.sum_weights_squared, 4.0 + 1.0);
    let selected = &snapshot.histograms["backward"].bins[0];
    assert_close(selected.sum_weights, -1.5);
    assert_close(selected.sum_weights_squared, 11.25);
}

#[test]
fn quad_draws_keep_hemisphere_nets_cancelling_beyond_f64_precision() {
    assert_cancelling_groups_keep_their_nets(DoubleFloat::from(1e18));
}

#[test]
fn arbitrary_precision_draws_keep_hemisphere_nets_cancelling_beyond_f64_precision() {
    let ten = Float::with_val(256, 10);
    assert_cancelling_groups_keep_their_nets(ten.pow(30));
}

#[test]
fn binary64_draws_lose_nets_that_their_events_cannot_represent() {
    // The same groups in binary64 round `big + net` before any summation.
    let mut runtime = EventProcessingRuntime::from_settings(&settings(None)).unwrap();
    runtime
        .accumulate_sample(&cancelling_groups(&1e18_f64), &1.0)
        .unwrap();
    let snapshot = runtime.snapshot_bundle().unwrap();
    let hemispheres = &snapshot.histograms["hemispheres"];
    assert_eq!(
        [0, 1].map(|bin| hemispheres.bins[bin].sum_weights),
        [0.0, 0.0]
    );
}

#[test]
fn misbinning_clusters_average_native_weights() {
    // Both hemisphere events of each group lie within one bin width of their common edge, so
    // each group forms one cluster whose mean keeps the native net of the group.
    let mut runtime = EventProcessingRuntime::from_settings(&settings(Some(1.0))).unwrap();
    let big = Float::with_val(256, 10).pow(30);
    runtime
        .accumulate_sample(&cancelling_groups(&big), &big.one())
        .unwrap();
    let snapshot = runtime.snapshot_bundle().unwrap();
    let hemispheres = &snapshot.histograms["hemispheres"];
    assert_eq!(hemispheres.statistics.mitigated_cluster_count, 2);
    // The group means `big - 1` and `-big` fill each hemisphere once.
    assert_close(hemispheres.bins[0].sum_weights, -1.0);
    assert_close(hemispheres.bins[1].sum_weights, -1.0);
    assert_eq!(hemispheres.bins[0].mitigated_fill_count, 2);
}

#[test]
fn cancelling_fills_keep_their_rounded_sample_net_across_groups_and_draws() {
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities": {"integral": {"type": "integral"}},
        "observables": {"integral": {"quantity": "integral", "domain": {"type": "single_bin"}}}
    }))
    .unwrap();
    let mut runtime = EventProcessingRuntime::from_settings(&settings).unwrap();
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
    // The exact sum of the fills fl(weight * multiplier), rounded once. Recursive f64
    // summation keeps only five digits of it: 1.2030592188239098e-5.
    let net = 1.2030688947728407e-5;
    let one_group = vec![weights.map(|weight| event(0.5, weight)).to_vec()];
    let (head, tail) = weights.split_at(4);
    let two_groups = [head, tail]
        .map(|part| part.iter().map(|&weight| event(0.5, weight)).collect())
        .to_vec();
    for (groups, coefficient) in [
        (&one_group, multiplier),
        (&two_groups, 0.0),
        (&two_groups, -multiplier),
        (&one_group, multiplier),
    ] {
        runtime.accumulate_sample(groups, &coefficient).unwrap();
    }
    let snapshot = runtime.snapshot_bundle().unwrap();
    let histogram = &snapshot.histograms["integral"];
    assert_eq!(histogram.sample_count, 4);
    let bin = &histogram.bins[0];
    assert_eq!(bin.entry_count, 3.0 * weights.len() as f64);
    assert_eq!(bin.sum_weights, net);
    assert_eq!(bin.sum_weights_squared, 3.0 * (net * net));
}

#[test]
fn same_draw_parts_are_combined_with_compensation() {
    // Each worker prepares one complete group; their bin nets cancel beyond binary64 spacing.
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities": {"integral": {"type": "integral"}},
        "observables": {"integral": {"quantity": "integral", "domain": {"type": "single_bin"}}}
    }))
    .unwrap();
    let mut worker = EventProcessingRuntime::from_settings(&settings).unwrap();
    let big = 2.0_f64.powi(53);
    let parts = [big, 1.0, -big].map(|weight| {
        worker
            .prepare_sample(&[vec![event(0.5, weight)]], &1.0)
            .unwrap()
    });
    let combined = worker.definition().combine_same_draw(&parts).unwrap();
    assert_eq!(combined.histograms()[0].bins[0].weight, 1.0);
    assert_eq!(combined.histograms()[0].bins[0].entry_count, 3.0);
}

#[test]
fn combine_same_draw_rejects_compensated_overflow() {
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities": {"integral": {"type": "integral"}},
        "observables": {"integral": {"quantity": "integral", "domain": {"type": "single_bin"}}}
    }))
    .unwrap();
    let mut worker = EventProcessingRuntime::from_settings(&settings).unwrap();
    // Each intermediate uncompensated pair fits in f64, yet the compensated total overflows.
    let step = 2.0_f64.powi(969);
    let parts = [f64::MAX, step, step].map(|weight| {
        worker
            .prepare_sample(&[vec![event(0.5, weight)]], &1.0)
            .unwrap()
    });
    assert!(worker.definition().combine_same_draw(&parts).is_err());
}

#[test]
fn per_draw_integral_and_dyadic_totals_use_compensated_summation() {
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities": {"cos": {"type": "particle", "pdgs": [6], "quantity": "CosTheta", "beam_pdg": 11}},
        "observables": {
            "cos": {
                "quantity": "cos",
                "x_min": -1.0,
                "x_max": 1.0,
                "n_bins": 4,
                "include_upper_edge": true,
                "covariance": {"type": "dyadic"}
            }
        }
    }))
    .unwrap();
    let definition = ObservableBundleDefinition::new(&settings).unwrap();
    let mut worker = definition.worker();
    let big = 2.0_f64.powi(53);
    // Three distinct bins carrying [2^53, 1, -2^53] sum to 1 under compensated summation.
    let draw = vec![vec![
        event(-0.75, big),
        event(-0.25, 1.0),
        event(0.25, -big),
    ]];
    worker.accumulate_sample(&draw, &1.0).unwrap();
    let delta = worker.take_delta();
    let hist = &delta.histograms()[0];
    assert_eq!(hist.in_range_sum_squared, 1.0);
    assert_eq!(hist.including_flows_sum_squared, 1.0);
    assert_eq!(hist.in_range_centered.mean_left(), 1.0);
    assert_eq!(hist.including_flows_centered.mean_left(), 1.0);
    // Root dyadic node (index 1) covers all 4 bins and must keep the compensated sum 1.0.
    let root = hist
        .dyadic_moments
        .iter()
        .find(|node| node.node == 1)
        .unwrap();
    assert_eq!(root.centered.mean_left(), 1.0);
    assert_eq!(root.sum_weights_squared, 1.0);
}
