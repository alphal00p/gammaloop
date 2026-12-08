use feynkit_kinematics::FourMomentum;
use feynkit_observables::{
    Event, EventMetadata, EventProcessingRuntime, EventProcessingSettings, HistogramBinPosition,
    HistogramSettings, ObservableCoordinate, ObservableValueTransform, QuantityEvaluator,
    QuantitySettings,
};
use serde_json::json;
use spenso::algebra::complex::Complex;
use symbolica_utils::serde_defaults::ShowDefaultsGuard;

fn settings() -> EventProcessingSettings {
    serde_json::from_value(json!({
        "quantities": {"afb": {"type": "afb", "pdgs": [5], "beam_pdg": 11}},
        "observables": {"afb": {"quantity": "afb", "x_min": -1.0, "x_max": 1.0, "n_bins": 2}}
    }))
    .unwrap()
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
                ObservableCoordinate::Discrete(_) => panic!("AFB must produce continuous cosines"),
            }
        })
        .collect()
}

#[test]
fn afb_serde_tag_and_selection_defaults_are_explicit() {
    let quantity: QuantitySettings = serde_json::from_value(json!({"type": "afb"})).unwrap();
    assert_eq!(
        quantity,
        QuantitySettings::AFB {
            pdgs: vec![1, 2, 3, 4, 5, 6],
            beam_pdg: 11
        }
    );
    assert_eq!(serde_json::to_value(&quantity).unwrap()["type"], "afb");
    let legacy: QuantitySettings = serde_json::from_value(json!({"type": "a_f_b"})).unwrap();
    assert_eq!(legacy, quantity);
    let guard = ShowDefaultsGuard::new(true);
    let defaults = serde_json::to_value(&quantity).unwrap();
    assert_eq!(defaults["pdgs"], json!([1, 2, 3, 4, 5, 6]));
    assert_eq!(defaults["beam_pdg"], 11);
    drop(guard);
    let requested = QuantitySettings::AFB {
        pdgs: vec![5, 5],
        beam_pdg: -11,
    };
    assert_eq!(
        requested.try_normalized().unwrap(),
        QuantitySettings::AFB {
            pdgs: vec![5],
            beam_pdg: -11
        }
    );
}

#[test]
fn afb_selects_every_matching_particle_and_looks_up_beam_by_pdg() {
    let settings = settings();
    let quantity = QuantityEvaluator::new(&settings.quantities["afb"], None).unwrap();
    let outgoing = [
        (1, [0.0, 0.0, 1.0]),
        (5, [0.0, 0.0, -1.0]),
        (-5, [0.0, 0.0, 1.0]),
        (5, [1.0, 0.0, 0.0]),
        (5, [0.0, 0.0, 1.0]),
    ];
    for reverse_beams in [false, true] {
        let event = event(reverse_beams, &outgoing);
        assert_eq!(coordinates(&quantity, &event), [-1.0, 0.0, 1.0]);
        let mut runtime = EventProcessingRuntime::from_settings(&settings).unwrap();
        let classified = runtime
            .event_classifier(&event)
            .classify("afb")
            .unwrap()
            .unwrap();
        assert_eq!(
            classified
                .iter()
                .map(|entry| entry.position)
                .collect::<Vec<_>>(),
            [
                HistogramBinPosition::InRange(0),
                HistogramBinPosition::InRange(1),
                HistogramBinPosition::InRange(1),
            ]
        );
        runtime.accumulate_sample(&[vec![event]], &1.0).unwrap();
        let snapshot = runtime.snapshot_bundle().unwrap();
        let histogram = &snapshot.histograms["afb"];
        assert_eq!(histogram.bins[0].sum_weights, 1.0);
        assert_eq!(histogram.bins[1].sum_weights, 2.0);
        assert_eq!(histogram.underflow_bin.entry_count, 0);
        assert_eq!(histogram.overflow_bin.entry_count, 0);
        assert_eq!(histogram.statistics.in_range_entry_count, 3);
    }
    let opposite = QuantityEvaluator::new(
        &QuantitySettings::AFB {
            pdgs: vec![5],
            beam_pdg: -11,
        },
        None,
    )
    .unwrap();
    assert_eq!(
        coordinates(&opposite, &event(false, &outgoing)),
        [1.0, 0.0, -1.0]
    );
}

#[test]
fn afb_missing_matches_are_empty_and_invalid_directions_are_not_accepted() {
    let settings = settings();
    let quantity = QuantityEvaluator::new(&settings.quantities["afb"], None).unwrap();
    assert!(coordinates(&quantity, &event(false, &[(1, [0.0, 0.0, 1.0])])).is_empty());
    let missing_beam = QuantityEvaluator::new(
        &QuantitySettings::AFB {
            pdgs: vec![5],
            beam_pdg: 13,
        },
        None,
    )
    .unwrap();
    assert!(coordinates(&missing_beam, &event(false, &[(5, [0.0, 0.0, 1.0])])).is_empty());
    for direction in [[0.0; 3], [f64::NAN, 0.0, 1.0], [f64::INFINITY, 0.0, 1.0]] {
        let event = event(false, &[(5, direction)]);
        assert!(!coordinates(&quantity, &event)[0].is_finite());
        let mut runtime = EventProcessingRuntime::from_settings(&settings).unwrap();
        runtime.accumulate_sample(&[vec![event]], &1.0).unwrap();
        let snapshot = runtime.snapshot_bundle().unwrap();
        let histogram = &snapshot.histograms["afb"];
        assert_eq!(histogram.statistics.nan_value_count, 1);
        assert_eq!(histogram.statistics.in_range_entry_count, 0);
        assert_eq!(histogram.overflow_bin.entry_count, 0);
    }
}

#[test]
fn afb_cosines_are_scale_independent_at_extreme_finite_magnitudes() {
    let settings = settings();
    let quantity = QuantityEvaluator::new(&settings.quantities["afb"], None).unwrap();
    for scale in [1e-300, 1.0, 1e300] {
        assert_eq!(
            coordinates(&quantity, &event(false, &[(5, [0.0, 0.0, scale])])),
            [1.0]
        );
        assert_eq!(
            coordinates(&quantity, &event(false, &[(5, [0.0, 0.0, -scale])])),
            [-1.0]
        );
    }
}

#[test]
fn afb_endpoint_exception_does_not_change_narrowed_or_transformed_bins() {
    for (maximum, transform) in [
        (0.5, ObservableValueTransform::Identity),
        (0.0, ObservableValueTransform::Log10),
    ] {
        let mut settings = settings();
        let observable = settings.observables.get_mut("afb").unwrap();
        observable.value_transform = transform;
        let HistogramSettings::Continuous(histogram) = &mut observable.histogram else {
            panic!("AFB test uses a continuous histogram");
        };
        histogram.x_max = maximum;
        let event = event(false, &[(5, [0.0, 0.0, 1.0])]);
        let mut runtime = EventProcessingRuntime::from_settings(&settings).unwrap();
        let classified = runtime
            .event_classifier(&event)
            .classify("afb")
            .unwrap()
            .unwrap();
        assert_eq!(classified.len(), 1);
        assert_eq!(classified[0].position, HistogramBinPosition::Overflow);
        runtime.accumulate_sample(&[vec![event]], &1.0).unwrap();
        let snapshot = runtime.snapshot_bundle().unwrap();
        let histogram = &snapshot.histograms["afb"];
        assert_eq!(histogram.overflow_bin.entry_count, 1);
        assert_eq!(histogram.overflow_bin.sum_weights, 1.0);
        assert_eq!(histogram.statistics.in_range_entry_count, 0);
    }
}
