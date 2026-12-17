use super::{
    ContinuousHistogramSettings, DiscreteBinDomainSettings, DiscreteBinOrdering,
    DiscreteRangeSelectorSettings, EntrySelection, HistogramAccumulatorState, HistogramBinSnapshot,
    HistogramProcessInfo, HistogramSettings, HistogramSnapshot, HistogramSnapshotKind,
    HistogramStatisticsSnapshot, JetClusteringSettings, ObservablePhase, ObservableSettings,
    ObservableValueTransform, QuantitySettings, SelectorDefinitionSettings, SelectorSettings,
};
use crate::binning;
use crate::correlations::{HistogramCorrelations, Moment};
use crate::{CenteredMoment, ContinuousHistogramConfig, CovarianceMode};
use schemars::schema_for;
use serde_json::Value as JsonValue;
use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::process;
use std::time::{SystemTime, UNIX_EPOCH};

fn sample_histogram_snapshot() -> HistogramSnapshot {
    let mut correlations = HistogramCorrelations::new(1, CovarianceMode::None);
    let in_range = CenteredMoment::from_parts(3, 1.25, 1.25, 0.9375).unwrap();
    let total_mean = 5.75 / 3.0;
    let including_flows =
        CenteredMoment::from_parts(3, total_mean, total_mean, 15.0 - total_mean * 5.75).unwrap();
    correlations.in_range_total = Moment::with_centered(5.625, in_range);
    correlations.including_flows_total = Moment::with_centered(15.0, including_flows);
    HistogramSnapshot {
        correlations,
        kind: HistogramSnapshotKind::Continuous,
        title: "top_pt".to_string(),
        type_description: "AL".to_string(),
        phase: ObservablePhase::Real,
        value_transform: ObservableValueTransform::Identity,
        supports_misbinning_mitigation: true,
        x_min: Some(0.0),
        x_max: Some(10.0),
        include_upper_edge: false,
        sample_count: 3,
        log_x_axis: false,
        log_y_axis: true,
        discrete_min_bin_id: None,
        discrete_ordering: None,
        bins: vec![HistogramBinSnapshot {
            x_min: Some(0.0),
            x_max: Some(10.0),
            bin_id: None,
            label: None,
            entry_count: 3,
            sum_weights: 3.75,
            sum_weights_squared: 5.625,
            centered: in_range,
            mitigated_fill_count: 2,
            weighted_count: 3.0,
        }],
        underflow_bin: HistogramBinSnapshot {
            x_min: None,
            x_max: Some(0.0),
            bin_id: None,
            label: None,
            entry_count: 1,
            sum_weights: 1.5,
            sum_weights_squared: 2.25,
            centered: CenteredMoment::from_parts(3, 0.5, 0.5, 1.5).unwrap(),
            mitigated_fill_count: 0,
            weighted_count: 1.0,
        },
        overflow_bin: HistogramBinSnapshot {
            x_min: Some(10.0),
            x_max: None,
            bin_id: None,
            label: None,
            entry_count: 2,
            sum_weights: 0.5,
            sum_weights_squared: 0.25,
            centered: CenteredMoment::from_parts(3, 1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0).unwrap(),
            mitigated_fill_count: 1,
            weighted_count: 2.0,
        },
        statistics: HistogramStatisticsSnapshot {
            in_range_entry_count: 3,
            nan_value_count: 3,
            mitigated_cluster_count: 4,
        },
    }
}

#[test]
fn jet_clustering_settings_normalize_explicit_clustered_pdgs() {
    let settings = JetClusteringSettings {
        clustered_pdgs: Some(vec![21, -1, 21, 1, -1]),
        ..JetClusteringSettings::default()
    };
    let resolved = settings
        .resolve(None)
        .expect("explicit clustered_pdgs should not require a default_clustered_pdgs");
    assert_eq!(resolved.clustered_pdgs, vec![-1, 1, 21]);
}

#[test]
fn jet_clustering_settings_require_defaults_for_implicit_clustered_pdgs() {
    let error = JetClusteringSettings::default()
        .resolve(None)
        .expect_err("implicit clustered_pdgs should require caller-supplied defaults");
    assert!(
        error
            .to_string()
            .contains("Cannot resolve default clustered_pdgs without defaults")
    );
}

#[test]
fn jet_clustering_settings_reject_invalid_minimum_pt() {
    for min_jpt in [-1.0, f64::NAN, f64::INFINITY] {
        let error = JetClusteringSettings {
            min_jpt,
            clustered_pdgs: Some(Vec::new()),
            ..JetClusteringSettings::default()
        }
        .resolve(None)
        .expect_err("invalid minimum jet transverse momentum must be rejected");
        assert!(error.to_string().contains("finite and nonnegative"));
    }
}

#[test]
fn histogram_snapshot_json_round_trip() {
    let snapshot = sample_histogram_snapshot();

    let file_path = env::temp_dir().join(format!(
        "gammaloop_histogram_snapshot_{}_{}.json",
        process::id(),
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));

    snapshot.to_json_file(&file_path).unwrap();
    let loaded = HistogramSnapshot::from_json_file(&file_path).unwrap();
    let _ = fs::remove_file(&file_path);

    assert_eq!(loaded, snapshot);
}

#[test]
fn continuous_histogram_checkpoint_resumes_worker_merges() {
    let mut uninterrupted = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
        title: "leading_jet_pt_hist".to_string(),
        x_max: 1000.0,
        log_y_axis: true,
        n_bins: 8,
        ..ContinuousHistogramConfig::default()
    })
    .unwrap();
    let mut worker = uninterrupted.clone();
    for sample in [
        &[
            (5.0, 1.5),
            (145.0, 0.5),
            (-1.0, -0.75),
            (1000.0, 2.0),
            (f64::NAN, 1.0),
        ][..],
        &[(5.0, -0.5), (145.0, 1.25)][..],
    ] {
        uninterrupted.fill_continuous_sample(sample).unwrap();
    }
    uninterrupted.update_results();
    let checkpoint = uninterrupted.snapshot();
    let loaded: HistogramSnapshot =
        serde_json::from_slice(&serde_json::to_vec(&checkpoint).unwrap()).unwrap();
    let mut resumed = loaded.into_accumulator_state().unwrap();
    assert_eq!(resumed.snapshot(), checkpoint);

    worker
        .fill_continuous_sample(&[(260.0, 2.0), (145.0, -0.5), (-2.0, 0.25)])
        .unwrap();
    uninterrupted = uninterrupted.merged_with(&worker).unwrap();
    resumed.drain_from(&mut worker).unwrap();
    uninterrupted.update_results();
    resumed.update_results();
    assert_eq!(resumed.snapshot(), uninterrupted.snapshot());
}

#[test]
fn continuous_histogram_checkpoint_preserves_explicit_label_guard() {
    let mut checkpoint = sample_histogram_snapshot();
    let mut unlabeled = checkpoint.clone().into_accumulator_state().unwrap();
    checkpoint.bins[0].label = Some("region".to_string());
    let loaded: HistogramSnapshot =
        serde_json::from_slice(&serde_json::to_vec(&checkpoint).unwrap()).unwrap();
    let mut labeled = loaded.into_accumulator_state().unwrap();
    assert_eq!(labeled.bin_labels, vec![Some("region".to_string())]);
    assert!(unlabeled.drain_from(&mut labeled).is_err());
}

#[test]
fn discrete_histogram_checkpoint_retains_ordering_and_labels() {
    let mut uninterrupted = HistogramAccumulatorState::discrete(
        "jet_count".to_string(),
        "AL".to_string(),
        ObservablePhase::Real,
        0,
        2,
        DiscreteBinOrdering::ValueDescending,
        true,
        vec![Some("zero".to_string()), None, Some("two".to_string())],
    )
    .unwrap();
    let mut worker = uninterrupted.clone();
    for sample in [
        &[(0, 1.0), (1, 3.0), (2, 2.0), (-1, -0.5), (3, 0.25)][..],
        &[(0, 0.5), (2, -1.0)][..],
    ] {
        uninterrupted.fill_discrete_sample(sample).unwrap();
    }
    uninterrupted.update_results();
    let checkpoint = uninterrupted.snapshot();
    assert_eq!(checkpoint.bins[0].bin_id, Some(1));
    let loaded: HistogramSnapshot =
        serde_json::from_slice(&serde_json::to_vec(&checkpoint).unwrap()).unwrap();
    let mut resumed = loaded.into_accumulator_state().unwrap();
    assert_eq!(resumed.snapshot(), checkpoint);
    assert_eq!(resumed.bin_labels, uninterrupted.bin_labels);
    assert_eq!(resumed.discrete_ordering, uninterrupted.discrete_ordering);

    worker.fill_discrete_sample(&[(2, 4.0), (0, -0.5)]).unwrap();
    uninterrupted = uninterrupted.merged_with(&worker).unwrap();
    resumed.drain_from(&mut worker).unwrap();
    uninterrupted.update_results();
    resumed.update_results();
    assert_eq!(resumed.snapshot(), uninterrupted.snapshot());
}

#[test]
fn histogram_snapshot_rescale_scales_weight_sums_only() {
    let snapshot = sample_histogram_snapshot();
    let scaled = snapshot.rescaled(2.0).unwrap();

    assert_eq!(scaled.sample_count, snapshot.sample_count);
    assert_eq!(scaled.statistics, snapshot.statistics);
    assert_eq!(scaled.bins[0].entry_count, snapshot.bins[0].entry_count);
    assert_eq!(
        scaled.bins[0].mitigated_fill_count,
        snapshot.bins[0].mitigated_fill_count
    );
    assert_eq!(
        scaled.bins[0].weighted_count,
        snapshot.bins[0].weighted_count
    );
    assert_eq!(scaled.bins[0].sum_weights, 7.5);
    assert_eq!(scaled.bins[0].sum_weights_squared, 22.5);
    assert_eq!(scaled.underflow_bin.sum_weights, 3.0);
    assert_eq!(scaled.underflow_bin.sum_weights_squared, 9.0);
    assert_eq!(scaled.overflow_bin.sum_weights, 1.0);
    assert_eq!(scaled.overflow_bin.sum_weights_squared, 1.0);
    assert_eq!(
        scaled.bins[0].average(scaled.sample_count),
        snapshot.bins[0].average(snapshot.sample_count) * 2.0
    );
    assert_eq!(
        scaled.variance(0).unwrap().sqrt(),
        snapshot.variance(0).unwrap().sqrt() * 2.0
    );
}

#[test]
fn histogram_snapshot_hwu_header_uses_type_description() {
    let mut snapshot = sample_histogram_snapshot();
    snapshot.type_description = "SB".to_string();

    let mut output = Vec::new();
    snapshot.write_hwu_block(&mut output).unwrap();
    let output = String::from_utf8(output).unwrap();

    assert!(output.contains("|TYPE@SB\""), "{output}");
}

#[test]
fn observable_settings_infer_discrete_histogram_from_domain() {
    let settings: ObservableSettings = toml::from_str(
        r#"
quantity = "integral"
domain = { type = "single_bin" }
"#,
    )
    .unwrap();

    let HistogramSettings::Discrete(histogram) = settings.histogram else {
        panic!("expected discrete histogram");
    };
    assert_eq!(histogram.domain, DiscreteBinDomainSettings::SingleBin {});
}

#[test]
fn discrete_bin_domains_reject_unknown_fields() {
    let valid = [
        (
            r#"{ type = "explicit_range", min = -1, max = 2 }"#,
            DiscreteBinDomainSettings::ExplicitRange { min: -1, max: 2 },
        ),
        (
            r#"{ type = "single_bin" }"#,
            DiscreteBinDomainSettings::SingleBin {},
        ),
        (
            r#"{ type = "graph_ids" }"#,
            DiscreteBinDomainSettings::GraphIds {},
        ),
        (
            r#"{ type = "graph_group_ids" }"#,
            DiscreteBinDomainSettings::GraphGroupIds {},
        ),
        (
            r#"{ type = "orientation_ids" }"#,
            DiscreteBinDomainSettings::OrientationIds {},
        ),
        (
            r#"{ type = "sampling_channel_ids" }"#,
            DiscreteBinDomainSettings::SamplingChannelIds {},
        ),
        (
            r#"{ type = "moments" }"#,
            DiscreteBinDomainSettings::Moments {},
        ),
    ];
    for (domain, expected) in valid {
        let settings: ObservableSettings =
            toml::from_str(&format!("quantity = \"integral\"\ndomain = {domain}\n"))
                .unwrap_or_else(|error| panic!("{domain}: {error}"));
        let HistogramSettings::Discrete(histogram) = settings.histogram else {
            panic!("expected discrete histogram for {domain}");
        };
        assert_eq!(histogram.domain, expected);
        let reparsed: DiscreteBinDomainSettings =
            toml::from_str(&toml::to_string(&expected).unwrap()).unwrap();
        assert_eq!(reparsed, expected);

        let with_unknown = format!("{}, extra = 1 }}", domain.trim_end_matches(" }"));
        let error = toml::from_str::<ObservableSettings>(&format!(
            "quantity = \"integral\"\ndomain = {with_unknown}\n"
        ))
        .expect_err(&format!("unknown field accepted in {with_unknown}"));
        assert!(error.to_string().contains("extra"), "{error}");
    }
}

#[test]
fn observable_settings_serialize_flat_histogram_fields() {
    let settings = ObservableSettings {
        quantity: "integral".to_string(),
        selections: vec!["graph_cut".to_string()],
        entry_selection: EntrySelection::All,
        entry_index: 0,
        value_transform: ObservableValueTransform::Identity,
        phase: ObservablePhase::Real,
        misbinning_max_normalized_distance: None,
        edge_ramp_width: None,
        covariance: Default::default(),
        histogram: HistogramSettings::Continuous(ContinuousHistogramSettings {
            x_min: 0.0,
            x_max: 1.0,
            n_bins: 1,
            include_upper_edge: false,
            log_x_axis: false,
            log_y_axis: true,
            title: Some("xs".to_string()),
            type_description: "AL".to_string(),
        }),
    };

    let serialized = toml::to_string(&settings).unwrap();
    assert!(serialized.contains("kind = \"continuous\""));
    assert!(serialized.contains("quantity = \"integral\""));
    assert!(serialized.contains("n_bins = 1"));
    assert!(!serialized.contains("histogram"));
}

#[test]
fn observable_settings_schema_is_flat() {
    let schema = serde_json::to_value(schema_for!(ObservableSettings)).unwrap();
    let properties = schema
        .get("properties")
        .and_then(JsonValue::as_object)
        .expect("observable schema properties");
    assert!(properties.contains_key("kind"));
    assert!(properties.contains_key("quantity"));
    assert!(properties.contains_key("domain"));
    assert!(!properties.contains_key("histogram"));
}

#[test]
fn selector_settings_schema_is_flat() {
    let schema = serde_json::to_string(&schema_for!(SelectorSettings)).unwrap();
    assert!(schema.contains("\"selector\""));
    assert!(schema.contains("\"quantity\""));
    assert!(!schema.contains("\"histogram\""));
}

#[test]
fn selector_settings_serialize_flat_discrete_range() {
    let settings = SelectorSettings {
        quantity: "graph_id".to_string(),
        active: false,
        entry_selection: EntrySelection::All,
        entry_index: 0,
        selector: SelectorDefinitionSettings::DiscreteRange(DiscreteRangeSelectorSettings {
            min: Some(3),
            max: Some(3),
        }),
    };

    let serialized = toml::to_string(&settings).unwrap();
    assert!(serialized.contains("selector = \"discrete_range\""));
    assert!(serialized.contains("active = false"));
    assert!(serialized.contains("min = 3"));
    assert!(!serialized.contains("selector = {"));
}

#[test]
fn selector_settings_deserialize_flat_discrete_range() {
    let settings: SelectorSettings = toml::from_str(
        r#"
quantity = "graph_id"
active = false
selector = "discrete_range"
min = 0
max = 0
"#,
    )
    .unwrap();

    assert_eq!(settings.quantity, "graph_id");
    assert!(!settings.active);
    match settings.selector {
        SelectorDefinitionSettings::DiscreteRange(selector) => {
            assert_eq!(selector.min, Some(0));
            assert_eq!(selector.max, Some(0));
        }
        other => panic!("expected discrete-range selector, got {other:?}"),
    }
}

#[test]
fn discrete_histogram_ordering_changes_presentation_only() {
    let mut histogram = HistogramAccumulatorState::discrete(
        "jet_count".to_string(),
        "AL".to_string(),
        ObservablePhase::Real,
        0,
        1,
        DiscreteBinOrdering::AscendingBinId,
        true,
        vec![Some("zero".to_string()), Some("one".to_string())],
    )
    .unwrap();
    histogram
        .fill_discrete_sample(&[(0, 1.0), (1, 3.0)])
        .unwrap();
    histogram.update_results();

    let ascending = histogram.snapshot();
    assert_eq!(ascending.bins[0].bin_id, Some(0));
    assert_eq!(ascending.bins[1].bin_id, Some(1));
    assert_eq!(ascending.discrete_min_bin_id, Some(0));

    histogram
        .change_bin_ordering(DiscreteBinOrdering::ValueDescending)
        .unwrap();
    let reordered = histogram.snapshot();
    assert_eq!(reordered.bins[0].bin_id, Some(1));
    assert_eq!(reordered.bins[1].bin_id, Some(0));
    assert_eq!(reordered.bins[0].label.as_deref(), Some("one"));
    assert_eq!(reordered.bins[1].label.as_deref(), Some("zero"));
    assert!(reordered.rebin(99).is_err());
}

#[test]
fn discrete_histogram_constructor_rejects_invalid_range() {
    let err = HistogramAccumulatorState::discrete(
        "bad_range".to_string(),
        "AL".to_string(),
        ObservablePhase::Real,
        3,
        1,
        DiscreteBinOrdering::AscendingBinId,
        true,
        Vec::new(),
    )
    .unwrap_err();

    assert!(err.to_string().contains("invalid discrete bin range"));
}

#[test]
fn resolve_graph_group_context_uses_selector_quantity_type() {
    let quantities = BTreeMap::from([("my_graph".to_string(), QuantitySettings::GraphId {})]);
    let selectors = BTreeMap::from([(
        "graph_only".to_string(),
        SelectorSettings {
            quantity: "my_graph".to_string(),
            active: false,
            entry_selection: EntrySelection::All,
            entry_index: 0,
            selector: SelectorDefinitionSettings::DiscreteRange(DiscreteRangeSelectorSettings {
                min: Some(1),
                max: Some(1),
            }),
        },
    )]);
    let process_info = HistogramProcessInfo {
        graph_names: vec!["g0".to_string(), "g1".to_string()],
        graph_to_group_id: vec![0, 2],
        graph_group_master_names: vec![
            "group0".to_string(),
            "group1".to_string(),
            "group2".to_string(),
        ],
        orientation_labels_by_group: vec![Vec::new(), Vec::new(), Vec::new()],
        sampling_channel_labels_by_group: vec![Vec::new(), Vec::new(), Vec::new()],
    };

    let resolved = binning::resolve_graph_group_context(
        "obs",
        &["graph_only".to_string()],
        &selectors,
        &quantities,
        Some(&process_info),
    )
    .unwrap();

    assert_eq!(resolved, Some(2));
}

#[test]
fn resolve_graph_group_context_rejects_negative_singleton_values() {
    let quantities = BTreeMap::from([("my_group".to_string(), QuantitySettings::GraphGroupId {})]);
    let selectors = BTreeMap::from([(
        "negative_group".to_string(),
        SelectorSettings {
            quantity: "my_group".to_string(),
            active: false,
            entry_selection: EntrySelection::All,
            entry_index: 0,
            selector: SelectorDefinitionSettings::DiscreteRange(DiscreteRangeSelectorSettings {
                min: Some(-1),
                max: Some(-1),
            }),
        },
    )]);
    let process_info = HistogramProcessInfo {
        graph_names: Vec::new(),
        graph_to_group_id: Vec::new(),
        graph_group_master_names: vec!["group0".to_string()],
        orientation_labels_by_group: vec![Vec::new()],
        sampling_channel_labels_by_group: vec![Vec::new()],
    };

    let err = binning::resolve_graph_group_context(
        "obs",
        &["negative_group".to_string()],
        &selectors,
        &quantities,
        Some(&process_info),
    )
    .unwrap_err();

    assert!(err.to_string().contains("must be non-negative"));
}
