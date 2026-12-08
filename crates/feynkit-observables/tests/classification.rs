use feynkit_kinematics::FourMomentum;
use feynkit_observables::{
    Event, EventMetadata, EventProcessingRuntime, EventProcessingSettings, HistogramBinPosition,
    MisbinningMode, ObservableBundleDefinition, ObservableError,
};
use numerica::domains::float::{Float, FloatLike};
use serde_json::json;
use spenso::algebra::complex::Complex;

fn event(values: &[f64], weight: f64) -> Event<f64> {
    Event::new(
        vec![],
        values
            .iter()
            .map(|value| FourMomentum::from_args(4.0, *value, 0.0, 0.0))
            .collect(),
        vec![],
        vec![1; values.len()],
        Complex::new(weight, 0.0),
        EventMetadata::default(),
    )
    .unwrap()
}

fn settings() -> EventProcessingSettings {
    serde_json::from_value(json!({
        "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
        "observables": {"x": {"quantity": "x", "x_min": -1.0, "x_max": 1.0, "n_bins": 2}}
    }))
    .unwrap()
}

#[test]
fn named_classification_preserves_repeats_flows_and_ignores_event_weight() {
    let mut worker = EventProcessingRuntime::from_settings(&settings()).unwrap();
    let before = worker.snapshot_bundle().unwrap();
    let positions = [
        HistogramBinPosition::Underflow,
        HistogramBinPosition::InRange(0),
        HistogramBinPosition::InRange(1),
        HistogramBinPosition::InRange(1),
        HistogramBinPosition::InRange(1),
        HistogramBinPosition::Overflow,
    ];
    for weight in [0.0, -3.0, f64::NAN] {
        let event = event(&[2.0, 0.2, -2.0, 0.3, -0.5, 0.3], weight);
        let mut classifier = worker.event_classifier(&event);
        assert!(classifier.passes_global_selectors());
        let entries = classifier.classify("x").unwrap().unwrap();
        assert_eq!(
            entries
                .iter()
                .map(|entry| entry.position)
                .collect::<Vec<_>>(),
            positions
        );
        assert!(
            entries
                .iter()
                .all(|entry| entry.weight_modifier == Complex::new(1.0, 0.0))
        );
    }
    assert_eq!(worker.snapshot_bundle().unwrap(), before);
    assert_eq!(worker.pending_sample_count(), 0);
    worker
        .accumulate_sample(
            &[vec![event(&[2.0, 0.2, -2.0, 0.3, -0.5, 0.3], -3.0)]],
            &2.0,
        )
        .unwrap();
    let snapshot = worker.snapshot_bundle().unwrap();
    let histogram = &snapshot.histograms["x"];
    assert_eq!(histogram.underflow_bin.sum_weights, -6.0);
    assert_eq!(histogram.bins[0].sum_weights, -6.0);
    assert_eq!(histogram.bins[1].sum_weights, -18.0);
    assert_eq!(histogram.overflow_bin.sum_weights, -6.0);
}

#[test]
fn unknown_names_global_rejection_local_rejection_and_empty_selection_are_distinct() {
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
        "selectors": {
            "global": {"quantity": "x", "selector": "value_range", "min": -1.0},
            "positive": {"quantity": "x", "selector": "value_range", "min": 0.0, "active": false}
        },
        "observables": {"x": {"quantity": "x", "selections": ["positive"],
            "x_min": -1.0, "x_max": 1.0, "n_bins": 2}}
    }))
    .unwrap();
    let worker = EventProcessingRuntime::from_settings(&settings).unwrap();
    for (coordinate, passes_global) in [(-2.0, false), (-0.5, true)] {
        let event = event(&[coordinate], 0.0);
        let mut classifier = worker.event_classifier(&event);
        assert_eq!(classifier.passes_global_selectors(), passes_global);
        assert!(classifier.classify("x").unwrap().is_none());
        assert!(
            matches!(classifier.classify("missing"), Err(ObservableError::UnknownObservable(name)) if name == "missing")
        );
    }
    let mut no_cuts = settings;
    no_cuts.selectors.clear();
    no_cuts.observables.get_mut("x").unwrap().selections.clear();
    let worker = EventProcessingRuntime::from_settings(&no_cuts).unwrap();
    let empty = event(&[], 0.0);
    assert!(
        worker
            .event_classifier(&empty)
            .classify("x")
            .unwrap()
            .unwrap()
            .is_empty()
    );
}

#[test]
fn transformations_entry_selection_and_invalid_coordinates_match_accumulation() {
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
        "observables": {
            "all": {"quantity": "x", "value_transform": "log10", "x_min": 0.0, "x_max": 2.0, "n_bins": 2},
            "leading": {"quantity": "x", "entry_selection": "leading_only", "value_transform": "log10", "x_min": 0.0, "x_max": 2.0, "n_bins": 2},
            "second": {"quantity": "x", "entry_selection": "nth_only", "entry_index": 1, "value_transform": "log10", "x_min": 0.0, "x_max": 2.0, "n_bins": 2}
        }
    })).unwrap();
    let mut worker = EventProcessingRuntime::from_settings(&settings).unwrap();
    let event = event(&[-1.0, 0.0, 0.1, 1.0, 10.0, 100.0], 1.0);
    {
        let mut classifier = worker.event_classifier(&event);
        let all = classifier.classify("all").unwrap().unwrap();
        assert_eq!(
            all.iter().map(|entry| entry.position).collect::<Vec<_>>(),
            [
                HistogramBinPosition::Underflow,
                HistogramBinPosition::InRange(0),
                HistogramBinPosition::InRange(1),
                HistogramBinPosition::Overflow,
            ]
        );
        assert_eq!(
            classifier.classify("leading").unwrap().unwrap()[0].position,
            HistogramBinPosition::Overflow
        );
        assert_eq!(
            classifier.classify("second").unwrap().unwrap()[0].position,
            HistogramBinPosition::InRange(1)
        );
    }
    worker.accumulate_sample(&[vec![event]], &1.0).unwrap();
    let snapshot = worker.snapshot_bundle().unwrap();
    let histogram = &snapshot.histograms["all"];
    assert_eq!(histogram.statistics.nan_value_count, 2);
    assert_eq!(
        histogram
            .bins
            .iter()
            .map(|bin| bin.sum_weights)
            .collect::<Vec<_>>(),
        [1.0, 1.0]
    );
    assert_eq!(histogram.underflow_bin.sum_weights, 1.0);
    assert_eq!(histogram.overflow_bin.sum_weights, 1.0);
}

#[test]
fn classifiers_keep_scalar_precision_before_cluster_mitigation() {
    let mut settings = settings();
    let observable = settings.observables.get_mut("x").unwrap();
    observable.misbinning_mode = MisbinningMode::Cluster;
    observable.misbinning_max_normalized_distance = Some(0.25);
    let definition = ObservableBundleDefinition::new(&settings).unwrap();
    let worker = definition.worker();
    let one = Float::with_val(192, 1);
    let event = Event::new(
        vec![],
        vec![FourMomentum::from_args(
            one.clone(),
            one.clone() / one.from_usize(2),
            one.zero(),
            one.zero(),
        )],
        vec![],
        vec![1],
        Complex::new(-one.clone(), one.zero()),
        EventMetadata::default(),
    )
    .unwrap();
    let entries = worker
        .event_classifier(&event)
        .classify("x")
        .unwrap()
        .unwrap();
    assert_eq!(entries.len(), 1);
    assert_eq!(entries[0].position, HistogramBinPosition::InRange(1));
    assert_eq!(entries[0].weight_modifier.re, one);
    assert_eq!(entries[0].weight_modifier.re.get_precision(), 192);
    assert_eq!(entries[0].weight_modifier.im.get_precision(), 192);
}

#[test]
fn discrete_bins_use_canonical_indices_and_include_flows() {
    let settings: EventProcessingSettings = serde_json::from_value(json!({
        "quantities": {"id": {"type": "graph_id"}},
        "observables": {"id": {"quantity": "id", "kind": "discrete",
            "domain": {"type": "explicit_range", "min": 3, "max": 4},
            "ordering": "value_descending", "title": "display title"}}
    }))
    .unwrap();
    let mut worker = EventProcessingRuntime::from_settings(&settings).unwrap();
    for (identifier, expected) in [
        (2, HistogramBinPosition::Underflow),
        (3, HistogramBinPosition::InRange(0)),
        (4, HistogramBinPosition::InRange(1)),
        (5, HistogramBinPosition::Overflow),
    ] {
        let event = Event::new(
            vec![],
            vec![],
            vec![],
            vec![],
            Complex::new(1.0, 0.0),
            EventMetadata {
                graph_id: Some(identifier),
                ..EventMetadata::default()
            },
        )
        .unwrap();
        assert_eq!(
            worker
                .event_classifier(&event)
                .classify("id")
                .unwrap()
                .unwrap()[0]
                .position,
            expected
        );
        assert!(matches!(
            worker.event_classifier(&event).classify("display title"),
            Err(ObservableError::UnknownObservable(_))
        ));
        worker.accumulate_sample(&[vec![event]], &1.0).unwrap();
    }
    let snapshot = worker.snapshot_bundle().unwrap();
    let histogram = &snapshot.histograms["id"];
    assert_eq!(histogram.underflow_bin.sum_weights, 1.0);
    assert_eq!(histogram.overflow_bin.sum_weights, 1.0);
    assert!(histogram.bins.iter().all(|bin| bin.sum_weights == 1.0));
}
