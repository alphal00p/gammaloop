use feynkit_kinematics::FourMomentum;
use feynkit_observables::{
    Event, EventMetadata, EventProcessingRuntime, EventProcessingSettings, HistogramBinPosition,
    HistogramSettings, ObservableCoordinate, ObservableValueTransform, QuantityEvaluator,
    QuantitySettings,
};
use serde_json::{Value, json};
use spenso::algebra::complex::Complex;

/// The `b_hemispheres` card that replaces the retired `afb` quantity.
fn settings() -> EventProcessingSettings {
    serde_json::from_value(json!({
        "quantities": {"b_cos": {"type": "particle", "pdgs": [5], "quantity": "CosTheta",
            "beam_pdg": 11}},
        "observables": {"b_hemispheres": {"quantity": "b_cos", "x_min": -1.0, "x_max": 1.0,
            "n_bins": 2, "include_upper_edge": true, "covariance": {"type": "full"}}}
    }))
    .unwrap()
}

fn quantity_settings(settings: Value) -> QuantitySettings {
    serde_json::from_value(settings).unwrap()
}

fn event(reverse_beams: bool, outgoing: &[(isize, [f64; 3])]) -> Event<f64> {
    let mut incoming = vec![
        FourMomentum::from_args(1.0, 0.0, 0.0, -1.0),
        FourMomentum::from_args(1.0, 0.0, 0.0, 1.0),
    ];
    let mut incoming_pdgs = vec![-11, 11];
    if reverse_beams {
        incoming.reverse();
        incoming_pdgs.reverse();
    }
    Event::new(
        incoming,
        outgoing
            .iter()
            .map(|(_, [px, py, pz])| FourMomentum::from_args(2.0, *px, *py, *pz))
            .collect(),
        incoming_pdgs,
        outgoing.iter().map(|(pdg, _)| *pdg).collect(),
        Complex::new(1.0, 0.0),
        EventMetadata::default(),
    )
    .unwrap()
}

fn coordinates(quantity: &QuantityEvaluator, event: &Event<f64>) -> Vec<f64> {
    quantity
        .evaluate(event)
        .into_iter()
        .map(|entry| {
            assert_eq!(entry.weight_modifier, Complex::new(1.0, 0.0));
            match entry.coordinate {
                ObservableCoordinate::Continuous(value) => value,
                ObservableCoordinate::Discrete(_) => panic!("CosTheta must be continuous"),
            }
        })
        .collect()
}

fn hemisphere_positions(
    settings: &EventProcessingSettings,
    event: &Event<f64>,
) -> Vec<HistogramBinPosition> {
    let runtime = EventProcessingRuntime::from_settings(settings).unwrap();
    let mut positions = runtime
        .event_classifier(event)
        .classify("b_hemispheres")
        .unwrap()
        .unwrap()
        .iter()
        .map(|entry| entry.position)
        .collect::<Vec<_>>();
    positions.sort_unstable();
    positions
}

#[test]
fn beam_pdg_is_serialized_only_when_set_and_afb_is_retired() {
    let default_beam =
        quantity_settings(json!({"type": "particle", "pdgs": [5], "quantity": "CosTheta"}));
    assert!(
        serde_json::to_value(&default_beam).unwrap()["beam_pdg"].is_null(),
        "an omitted beam must not be serialized"
    );
    let explicit = settings().quantities["b_cos"].clone();
    assert_eq!(serde_json::to_value(&explicit).unwrap()["beam_pdg"], 11);
    let QuantitySettings::Particle(normalized) = explicit.try_normalized().unwrap() else {
        panic!("particle settings stay particle settings");
    };
    assert_eq!(normalized.computation.beam_pdg, Some(11));
    for retired in ["afb", "a_f_b"] {
        assert!(serde_json::from_value::<QuantitySettings>(json!({"type": retired})).is_err());
    }
}

#[test]
fn beam_pdg_is_rejected_outside_scalar_cos_theta() {
    for settings in [
        json!({"type": "particle", "pdgs": [5], "quantity": "PT", "beam_pdg": 11}),
        json!({"type": "particle", "pdgs": [5], "beam_pdg": 11}),
        json!({"type": "particle", "pdgs": [5], "computation": "count", "beam_pdg": 11}),
        json!({"type": "particle", "pdgs": [5], "computation": "pair", "beam_pdg": 11}),
    ] {
        let settings = quantity_settings(settings);
        assert!(QuantityEvaluator::new(&settings, None).is_err());
        assert!(settings.try_normalized().is_err());
    }
    let jets = quantity_settings(
        json!({"type": "jet", "dR": 0.4, "quantity": "CosTheta", "beam_pdg": 11}),
    );
    assert!(QuantityEvaluator::new(&jets, Some(&[1, 5])).is_ok());
}

#[test]
fn cos_theta_selects_every_matching_particle_and_looks_up_beam_by_pdg() {
    let settings = settings();
    let quantity = QuantityEvaluator::new(&settings.quantities["b_cos"], None).unwrap();
    let outgoing = [
        (1, [0.0, 0.0, 1.0]),
        (5, [0.0, 0.0, -1.0]),
        (-5, [0.0, 0.0, 1.0]),
        (5, [1.0, 0.0, 0.0]),
        (5, [0.0, 0.0, 1.0]),
    ];
    for reverse_beams in [false, true] {
        let event = event(reverse_beams, &outgoing);
        assert_eq!(coordinates(&quantity, &event), [1.0, 0.0, -1.0]);
        assert_eq!(
            hemisphere_positions(&settings, &event),
            [
                HistogramBinPosition::InRange(0),
                HistogramBinPosition::InRange(1),
                HistogramBinPosition::InRange(1),
            ]
        );
        let mut runtime = EventProcessingRuntime::from_settings(&settings).unwrap();
        runtime.accumulate_sample(&[vec![event]], &1.0).unwrap();
        let snapshot = runtime.snapshot_bundle().unwrap();
        let histogram = &snapshot.histograms["b_hemispheres"];
        assert!(histogram.include_upper_edge);
        assert_eq!(histogram.bins[0].sum_weights, 1.0);
        assert_eq!(histogram.bins[1].sum_weights, 2.0);
        assert_eq!(histogram.underflow_bin.entry_count, 0.0);
        assert_eq!(histogram.overflow_bin.entry_count, 0.0);
        assert_eq!(histogram.statistics.in_range_entry_count, 3.0);
    }
    let forward = [(5, [0.0, 0.0, 1.0])];
    let opposite = quantity_settings(
        json!({"type": "particle", "pdgs": [5], "quantity": "CosTheta",
        "beam_pdg": -11}),
    );
    let opposite = QuantityEvaluator::new(&opposite, None).unwrap();
    assert_eq!(coordinates(&opposite, &event(false, &forward)), [-1.0]);
    assert_eq!(coordinates(&opposite, &event(true, &forward)), [-1.0]);
}

#[test]
fn omitted_beam_keeps_the_second_incoming_particle() {
    let default_beam =
        quantity_settings(json!({"type": "particle", "pdgs": [5], "quantity": "CosTheta"}));
    let quantity = QuantityEvaluator::new(&default_beam, None).unwrap();
    let forward = [(1, [0.0, 0.0, -1.0]), (5, [0.0, 0.0, 1.0])];
    assert_eq!(coordinates(&quantity, &event(false, &forward)), [1.0]);
    assert_eq!(coordinates(&quantity, &event(true, &forward)), [-1.0]);
}

#[test]
fn missing_matches_or_beams_are_empty_and_invalid_directions_are_not_accepted() {
    let settings = settings();
    let quantity = QuantityEvaluator::new(&settings.quantities["b_cos"], None).unwrap();
    assert!(coordinates(&quantity, &event(false, &[(1, [0.0, 0.0, 1.0])])).is_empty());
    let missing_beam = quantity_with_beam(13);
    assert!(coordinates(&missing_beam, &event(false, &[(5, [0.0, 0.0, 1.0])])).is_empty());
    for direction in [[0.0; 3], [f64::NAN, 0.0, 1.0], [f64::INFINITY, 0.0, 1.0]] {
        let event = event(false, &[(5, direction)]);
        assert!(!coordinates(&quantity, &event)[0].is_finite());
        let mut runtime = EventProcessingRuntime::from_settings(&settings).unwrap();
        runtime.accumulate_sample(&[vec![event]], &1.0).unwrap();
        let snapshot = runtime.snapshot_bundle().unwrap();
        let histogram = &snapshot.histograms["b_hemispheres"];
        assert_eq!(histogram.statistics.nan_value_count, 1);
        assert_eq!(histogram.statistics.in_range_entry_count, 0.0);
        assert_eq!(histogram.overflow_bin.entry_count, 0.0);
    }
}

fn quantity_with_beam(beam_pdg: isize) -> QuantityEvaluator {
    let settings = quantity_settings(
        json!({"type": "particle", "pdgs": [5], "quantity": "CosTheta",
        "beam_pdg": beam_pdg}),
    );
    QuantityEvaluator::new(&settings, None).unwrap()
}

#[test]
fn cosines_are_scale_independent_at_extreme_finite_magnitudes() {
    let quantity = quantity_with_beam(11);
    for scale in [2f64.powi(-990), 1.0, 2f64.powi(990)] {
        assert_eq!(
            coordinates(&quantity, &event(false, &[(5, [0.0, 0.0, scale])])),
            [1.0]
        );
        assert_eq!(
            coordinates(&quantity, &event(false, &[(5, [0.0, 0.0, -scale])])),
            [-1.0]
        );
        assert_eq!(
            coordinates(
                &quantity,
                &event(false, &[(5, [0.0, 3.0 * scale, 4.0 * scale])])
            ),
            [0.8]
        );
    }
}

#[test]
fn only_an_included_upper_edge_keeps_the_endpoint_in_range() {
    let forward = event(false, &[(5, [0.0, 0.0, 1.0])]);
    for (include_upper_edge, maximum, minimum, transform, expected) in [
        (
            true,
            1.0,
            -1.0,
            ObservableValueTransform::Identity,
            HistogramBinPosition::InRange(1),
        ),
        (
            false,
            1.0,
            -1.0,
            ObservableValueTransform::Identity,
            HistogramBinPosition::Overflow,
        ),
        (
            true,
            0.5,
            -1.0,
            ObservableValueTransform::Identity,
            HistogramBinPosition::Overflow,
        ),
        (
            true,
            0.0,
            -1.0,
            ObservableValueTransform::Log10,
            HistogramBinPosition::InRange(1),
        ),
        (
            false,
            0.0,
            -1.0,
            ObservableValueTransform::Log10,
            HistogramBinPosition::Overflow,
        ),
    ] {
        let mut settings = settings();
        let observable = settings.observables.get_mut("b_hemispheres").unwrap();
        observable.value_transform = transform;
        let HistogramSettings::Continuous(histogram) = &mut observable.histogram else {
            panic!("b_hemispheres is continuous");
        };
        histogram.include_upper_edge = include_upper_edge;
        histogram.x_min = minimum;
        histogram.x_max = maximum;
        assert_eq!(hemisphere_positions(&settings, &forward), [expected]);
        let mut runtime = EventProcessingRuntime::from_settings(&settings).unwrap();
        runtime
            .accumulate_sample(&[vec![forward.clone()]], &1.0)
            .unwrap();
        let snapshot = runtime.snapshot_bundle().unwrap();
        let histogram = &snapshot.histograms["b_hemispheres"];
        let in_range = if expected == HistogramBinPosition::Overflow {
            0.0
        } else {
            1.0
        };
        assert_eq!(histogram.statistics.in_range_entry_count, in_range);
        assert_eq!(histogram.overflow_bin.entry_count, 1.0 - in_range);
    }
}

#[test]
fn discrete_histograms_reject_an_upper_edge() {
    let error = serde_json::from_value::<EventProcessingSettings>(json!({
        "quantities": {"graph": {"type": "graph_id"}},
        "observables": {"graph": {"quantity": "graph", "domain": {"type": "single_bin"},
            "include_upper_edge": true}}
    }))
    .unwrap_err();
    assert!(error.to_string().contains("continuous histogram fields"));
}

#[test]
fn full_covariance_gives_the_forward_backward_difference_variance() {
    let settings = settings();
    let mut runtime = EventProcessingRuntime::from_settings(&settings).unwrap();
    let draws = [
        (vec![(5, [0.0, 0.0, 1.0])], 2.0),
        (vec![(5, [0.0, 0.0, -1.0])], 1.0),
        (vec![(5, [0.0, 0.3, 0.4]), (5, [0.0, 0.0, -1.0])], 3.0),
        (vec![], 1.0),
    ];
    let mut differences = Vec::new();
    for (outgoing, weight) in &draws {
        let event = event(false, outgoing);
        let forward_minus_backward = hemisphere_positions(&settings, &event)
            .into_iter()
            .map(|position| match position {
                HistogramBinPosition::InRange(1) => *weight,
                HistogramBinPosition::InRange(0) => -*weight,
                position => panic!("unexpected position {position:?}"),
            })
            .sum::<f64>();
        differences.push(forward_minus_backward);
        runtime.accumulate_sample(&[vec![event]], weight).unwrap();
    }
    let samples = differences.len() as f64;
    let mean = differences.iter().sum::<f64>() / samples;
    let expected = differences
        .iter()
        .map(|difference| (difference - mean).powi(2))
        .sum::<f64>()
        / (samples * (samples - 1.0));
    let snapshot = runtime.snapshot_bundle().unwrap();
    let histogram = &snapshot.histograms["b_hemispheres"];
    // λᵀ Σ λ with λ = (-1, 1) over (backward, forward).
    let variance = histogram.variance(0).unwrap() + histogram.variance(1).unwrap()
        - 2.0 * histogram.covariance(0, 1).unwrap();
    assert!((variance - expected).abs() <= 1e-14 * expected);
}
