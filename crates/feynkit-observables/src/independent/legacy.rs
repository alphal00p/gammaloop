//! Explicit analysis-only import of pre-correlation GammaLoop JSON snapshots.

use super::accumulator::IndependentEstimateAccumulator;
use super::layout::{
    EstimateBin, EstimateHistogramLayout, EstimateStatistic, IndependentEstimateLayout,
    NormalizedHistogram,
};
use crate::{
    CenteredMoment, DiscreteBinOrdering, HistogramEstimator, HistogramSnapshotKind,
    ObservableError, ObservablePhase, ObservableValueTransform, Result,
};
use serde::Deserialize;
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufReader, Read};
use std::path::Path;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct LegacyBundle {
    histograms: BTreeMap<String, LegacyHistogram>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct LegacyHistogram {
    kind: HistogramSnapshotKind,
    title: String,
    #[serde(rename = "type_description")]
    _type_description: String,
    phase: ObservablePhase,
    value_transform: ObservableValueTransform,
    supports_misbinning_mitigation: bool,
    x_min: Option<f64>,
    x_max: Option<f64>,
    sample_count: usize,
    #[serde(rename = "log_x_axis")]
    _log_x_axis: bool,
    #[serde(rename = "log_y_axis")]
    _log_y_axis: bool,
    discrete_min_bin_id: Option<isize>,
    discrete_ordering: Option<DiscreteBinOrdering>,
    bins: Vec<LegacyBin>,
    underflow_bin: LegacyBin,
    overflow_bin: LegacyBin,
    statistics: LegacyStatistics,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct LegacyStatistics {
    in_range_entry_count: usize,
    nan_value_count: usize,
    mitigated_pair_count: usize,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct LegacyBin {
    x_min: Option<f64>,
    x_max: Option<f64>,
    bin_id: Option<isize>,
    label: Option<String>,
    entry_count: usize,
    sum_weights: f64,
    sum_weights_squared: f64,
    mitigated_fill_count: usize,
}

impl LegacyBin {
    fn mean(&self, samples: usize) -> Result<Option<f64>> {
        if !self.sum_weights.is_finite()
            || !self.sum_weights_squared.is_finite()
            || self.sum_weights_squared < 0.0
            || self.mitigated_fill_count > self.entry_count
            || (self.entry_count == 0
                && (self.sum_weights != 0.0 || self.sum_weights_squared != 0.0))
            || self.x_min.is_some_and(|value| !value.is_finite())
            || self.x_max.is_some_and(|value| !value.is_finite())
        {
            return Err(ObservableError::InvalidMoments);
        }
        if samples == 0 {
            if self.sum_weights != 0.0 || self.sum_weights_squared != 0.0 || self.entry_count != 0 {
                return Err(ObservableError::InvalidMoments);
            }
            return Ok(None);
        }
        let minimum_norm = self.sum_weights.abs() / (samples as f64).sqrt();
        let recorded_norm =
            (self.sum_weights_squared + CenteredMoment::subnormal_roundoff(samples)).sqrt();
        if minimum_norm > recorded_norm * (1.0 + 64.0 * f64::EPSILON * samples as f64) {
            return Err(ObservableError::InvalidMoments);
        }
        Ok(Some(self.sum_weights / samples as f64))
    }

    fn into_geometry(self) -> EstimateBin {
        EstimateBin {
            x_min: self.x_min,
            x_max: self.x_max,
            bin_id: self.bin_id,
            label: self.label,
        }
    }
}

impl LegacyHistogram {
    fn normalize(
        mut self,
        estimator: HistogramEstimator,
    ) -> Result<(EstimateHistogramLayout, NormalizedHistogram)> {
        let count = self.bins.len();
        if count == 0 || count.checked_add(2).is_none() {
            return Err(ObservableError::InvalidDefinition(
                "legacy histogram has an invalid bin count".into(),
            ));
        }
        let paired = self.statistics.mitigated_pair_count != 0
            || self
                .bins
                .iter()
                .chain([&self.underflow_bin, &self.overflow_bin])
                .any(|bin| bin.mitigated_fill_count != 0);
        if paired && !matches!(estimator, HistogramEstimator::LegacyMisbinning { .. }) {
            return Err(ObservableError::InvalidDefinition(
                "asserted estimator contradicts recorded legacy mitigation".into(),
            ));
        }
        match estimator {
            HistogramEstimator::Unmodified => {}
            HistogramEstimator::LegacyMisbinning {
                max_normalized_distance,
            } => {
                if !max_normalized_distance.is_finite()
                    || max_normalized_distance < 0.0
                    || !self.supports_misbinning_mitigation
                {
                    return Err(ObservableError::InvalidDefinition(
                        "invalid asserted legacy mitigation provenance".into(),
                    ));
                }
            }
            HistogramEstimator::ClusterMisbinning { .. } | HistogramEstimator::EdgeRamp { .. } => {
                return Err(ObservableError::InvalidDefinition(
                    "pre-correlation snapshots predate cluster misbinning and edge ramps".into(),
                ));
            }
        }
        match self.kind {
            HistogramSnapshotKind::Continuous => {
                if !self
                    .x_min
                    .zip(self.x_max)
                    .is_some_and(|(min, max)| min.is_finite() && max.is_finite() && min < max)
                    || self.discrete_min_bin_id.is_some()
                    || self.discrete_ordering.is_some()
                    || self.bins.first().and_then(|bin| bin.x_min) != self.x_min
                    || self.bins.last().and_then(|bin| bin.x_max) != self.x_max
                    || self.bins.iter().any(|bin| bin.bin_id.is_some())
                    || self.underflow_bin.x_min.is_some()
                    || self.underflow_bin.x_max != self.x_min
                    || self.overflow_bin.x_min != self.x_max
                    || self.overflow_bin.x_max.is_some()
                {
                    return Err(ObservableError::InvalidDefinition(
                        "invalid legacy continuous geometry".into(),
                    ));
                }
            }
            HistogramSnapshotKind::Discrete => {
                self.bins.sort_by_key(|bin| bin.bin_id);
                if self.x_min.is_some()
                    || self.x_max.is_some()
                    || self.discrete_ordering.is_none()
                    || self.discrete_min_bin_id.is_none()
                    || self.bins.first().and_then(|bin| bin.bin_id) != self.discrete_min_bin_id
                    || self.bins.iter().enumerate().any(|(index, bin)| {
                        self.discrete_min_bin_id
                            .and_then(|minimum| minimum.checked_add_unsigned(index))
                            != bin.bin_id
                    })
                    || self
                        .bins
                        .iter()
                        .any(|bin| bin.x_min.is_some() || bin.x_max.is_some())
                    || self.underflow_bin.x_min.is_some()
                    || self.underflow_bin.x_max.is_some()
                    || self.overflow_bin.x_min.is_some()
                    || self.overflow_bin.x_max.is_some()
                {
                    return Err(ObservableError::InvalidDefinition(
                        "invalid legacy discrete geometry".into(),
                    ));
                }
            }
        }
        if self.underflow_bin.bin_id.is_some() || self.overflow_bin.bin_id.is_some() {
            return Err(ObservableError::InvalidDefinition(
                "legacy flow bins cannot have discrete identifiers".into(),
            ));
        }
        let entries = self.bins.iter().try_fold(0usize, |count, bin| {
            count
                .checked_add(bin.entry_count)
                .ok_or(ObservableError::InvalidCount)
        })?;
        if entries != self.statistics.in_range_entry_count
            || (self.sample_count == 0
                && (self.statistics.nan_value_count != 0
                    || self.statistics.mitigated_pair_count != 0))
        {
            return Err(ObservableError::InvalidCount);
        }
        let means = self
            .bins
            .iter()
            .chain([&self.underflow_bin, &self.overflow_bin])
            .map(|bin| bin.mean(self.sample_count))
            .collect::<Result<Vec<_>>>()?;
        let statistics = (0..count + 2)
            .map(|index| EstimateStatistic::Covariance {
                left: index,
                right: index,
            })
            .chain([
                EstimateStatistic::RangeVariance {
                    start: 0,
                    end: count,
                },
                EstimateStatistic::IncludingFlowsVariance,
            ])
            .collect::<Vec<_>>();
        let normalized = NormalizedHistogram {
            present: true,
            means,
            statistics: vec![None; statistics.len()],
        };
        let layout = EstimateHistogramLayout {
            kind: self.kind,
            title: self.title,
            semantic_id: None,
            original_bin_count: count,
            phase: self.phase,
            value_transform: self.value_transform,
            include_upper_edge: false,
            estimator,
            bins: self
                .bins
                .into_iter()
                .map(LegacyBin::into_geometry)
                .collect(),
            statistics,
        };
        layout.validate()?;
        Ok((layout, normalized))
    }
}

impl IndependentEstimateAccumulator {
    /// Explicitly import pre-correlation GammaLoop snapshot JSON for analysis.
    /// Every legacy histogram must have an exact-name entry in `estimators`;
    /// these are caller assertions because the old format did not record which
    /// mitigation was applied. Quantity semantics and physical units
    /// likewise remain caller assertions, as for other unbound estimates.
    ///
    /// Means are normalized by each histogram's original sample count. Names,
    /// titles, phase, transform, canonical bin coordinates and in-range labels are retained.
    /// Raw counters, display flags and definitions are not analysis statistics and
    /// are not retained. All uncertainties and integral variances are unavailable,
    /// even when raw second moments exist. Zero-sample means are also unavailable.
    /// The resulting independent analysis cannot restore a live raw accumulator.
    /// Ordinary snapshot deserialization remains strict and never invokes this path.
    ///
    /// ```no_run
    /// use feynkit_observables::{HistogramEstimator, IndependentEstimateAccumulator};
    /// use std::collections::BTreeMap;
    /// use std::fs::File;
    /// let provenance = BTreeMap::from([("top_pt".to_owned(), HistogramEstimator::Unmodified)]);
    /// let imported = IndependentEstimateAccumulator::import_legacy_json(
    ///     File::open("old-observables.json")?, &provenance)?;
    /// assert_eq!(imported.histograms()["top_pt"].bin(0)?.error, None);
    /// assert_eq!(imported.histograms()["top_pt"].covariance(0, 0)?.availability.known_contributors, 0);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Rejects missing/extra provenance names, invalid geometry/counters/moments,
    /// malformed JSON and non-legacy fields. In particular, correlation metadata,
    /// centered moments and definition-bearing snapshots cannot be downgraded.
    pub fn import_legacy_json(
        reader: impl Read,
        estimators: &BTreeMap<String, HistogramEstimator>,
    ) -> Result<Self> {
        let legacy: LegacyBundle = serde_json::from_reader(reader)?;
        if legacy.histograms.keys().ne(estimators.keys()) {
            return Err(ObservableError::IncompatibleDefinition);
        }
        let mut layouts = BTreeMap::new();
        let mut histograms = BTreeMap::new();
        for (name, histogram) in legacy.histograms {
            let (layout, normalized) = histogram.normalize(estimators[&name])?;
            layouts.insert(name.clone(), layout);
            histograms.insert(name, normalized);
        }
        let layout = IndependentEstimateLayout::from_histograms(layouts)?;
        let contribution = layout.contribution_from_estimates(histograms, 1.0)?;
        let mut imported = layout.into_accumulator()?;
        imported.add_contribution(&contribution)?;
        Ok(imported)
    }

    /// Read an explicitly selected legacy JSON file; see [`Self::import_legacy_json`].
    ///
    /// # Errors
    /// Propagates file I/O, legacy format and provenance validation failures.
    pub fn import_legacy_json_file(
        path: impl AsRef<Path>,
        estimators: &BTreeMap<String, HistogramEstimator>,
    ) -> Result<Self> {
        Self::import_legacy_json(BufReader::new(File::open(path)?), estimators)
    }
}

#[cfg(test)]
mod tests {
    use super::IndependentEstimateAccumulator;
    use crate::{HistogramEstimator, ObservableSnapshotBundle, Result};
    use serde_json::{Value, json};
    use std::collections::BTreeMap;

    fn legacy() -> Value {
        json!({"histograms": {"x": {
            "kind": "continuous", "title": "Legacy distribution", "type_description": "AL",
            "phase": "real", "value_transform": "identity", "supports_misbinning_mitigation": true,
            "x_min": 0.0, "x_max": 2.0, "sample_count": 4, "log_x_axis": false, "log_y_axis": true,
            "discrete_min_bin_id": null, "discrete_ordering": null,
            "bins": [
                {"x_min": 0.0, "x_max": 1.0, "bin_id": null, "label": "low", "entry_count": 4,
                    "sum_weights": 8.0, "sum_weights_squared": 20.0, "mitigated_fill_count": 0},
                {"x_min": 1.0, "x_max": 2.0, "bin_id": null, "label": "high", "entry_count": 4,
                    "sum_weights": -4.0, "sum_weights_squared": 8.0, "mitigated_fill_count": 0}
            ],
            "underflow_bin": {"x_min": null, "x_max": 0.0, "bin_id": null, "label": null,
                "entry_count": 1, "sum_weights": 2.0, "sum_weights_squared": 4.0, "mitigated_fill_count": 0},
            "overflow_bin": {"x_min": 2.0, "x_max": null, "bin_id": null, "label": null,
                "entry_count": 0, "sum_weights": 0.0, "sum_weights_squared": 0.0, "mitigated_fill_count": 0},
            "statistics": {"in_range_entry_count": 8, "nan_value_count": 0, "mitigated_pair_count": 0}
        }}})
    }

    fn provenance() -> BTreeMap<String, HistogramEstimator> {
        BTreeMap::from([("x".to_owned(), HistogramEstimator::Unmodified)])
    }

    fn import(value: &Value) -> Result<IndependentEstimateAccumulator> {
        IndependentEstimateAccumulator::import_legacy_json(
            serde_json::to_vec(value)?.as_slice(),
            &provenance(),
        )
    }

    #[test]
    fn explicit_import_retains_analysis_metadata_and_marks_every_error_unavailable() {
        let value = legacy();
        assert!(serde_json::from_value::<ObservableSnapshotBundle>(value.clone()).is_err());
        let imported = import(&value).unwrap();
        let histogram = &imported.histograms()["x"];
        assert_eq!(imported.contributor_count(), 1);
        assert_eq!(histogram.present_contributors(), 1);
        assert_eq!(histogram.layout().title(), "Legacy distribution");
        assert_eq!(histogram.layout().bins()[0].label.as_deref(), Some("low"));
        assert_eq!(histogram.bin(0).unwrap().mean, Some(2.0));
        assert_eq!(histogram.bin(1).unwrap().mean, Some(-1.0));
        assert_eq!(histogram.bin(2).unwrap().mean, Some(0.5));
        assert_eq!(histogram.bin(3).unwrap().mean, Some(0.0));
        for index in 0..4 {
            let variance = histogram.covariance(index, index).unwrap();
            assert_eq!(variance.value, None);
            assert_eq!(variance.availability.known_contributors, 0);
            assert_eq!(variance.availability.contributors, 1);
            assert_eq!(histogram.bin(index).unwrap().error, None);
        }
        assert_eq!(histogram.integral(0..2).unwrap().mean, Some(1.0));
        assert_eq!(histogram.integral(0..2).unwrap().error, None);
        assert_eq!(histogram.integral_including_flows().unwrap().error, None);
        let bytes = serde_json::to_vec(&imported).unwrap();
        let restored: IndependentEstimateAccumulator = serde_json::from_slice(&bytes).unwrap();
        assert_eq!(restored, imported);
        assert!(serde_json::from_slice::<ObservableSnapshotBundle>(&bytes).is_err());
    }

    #[test]
    fn zero_attempts_preserve_unknown_means_instead_of_inventing_zeros() {
        let mut value = legacy();
        let histogram = &mut value["histograms"]["x"];
        histogram["sample_count"] = json!(0);
        histogram["statistics"]["in_range_entry_count"] = json!(0);
        for bin in histogram["bins"].as_array_mut().unwrap() {
            bin["entry_count"] = json!(0);
            bin["sum_weights"] = json!(0.0);
            bin["sum_weights_squared"] = json!(0.0);
        }
        histogram["underflow_bin"]["entry_count"] = json!(0);
        histogram["underflow_bin"]["sum_weights"] = json!(0.0);
        histogram["underflow_bin"]["sum_weights_squared"] = json!(0.0);
        let imported = import(&value).unwrap();
        assert_eq!(imported.histograms()["x"].bin(0).unwrap().mean, None);
        assert_eq!(imported.histograms()["x"].bin(0).unwrap().error, None);
    }

    #[test]
    fn single_subnormal_draw_imports_despite_rounded_square() {
        let weight = 2.6e-162;
        let mut value = legacy();
        let histogram = &mut value["histograms"]["x"];
        histogram["sample_count"] = json!(1);
        histogram["statistics"]["in_range_entry_count"] = json!(1);
        for (index, bin) in histogram["bins"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .enumerate()
        {
            let sum = if index == 0 { weight } else { 0.0 };
            bin["entry_count"] = json!(usize::from(index == 0));
            bin["sum_weights"] = json!(sum);
            bin["sum_weights_squared"] = json!(sum * sum);
        }
        histogram["underflow_bin"]["entry_count"] = json!(0);
        histogram["underflow_bin"]["sum_weights"] = json!(0.0);
        histogram["underflow_bin"]["sum_weights_squared"] = json!(0.0);
        let imported = import(&value).unwrap();
        assert_eq!(
            imported.histograms()["x"].bin(0).unwrap().mean,
            Some(weight)
        );
    }
    #[test]
    fn categorical_import_preserves_identity_despite_display_order() {
        let mut value = legacy();
        let histogram = &mut value["histograms"]["x"];
        histogram["kind"] = json!("discrete");
        histogram["x_min"] = Value::Null;
        histogram["x_max"] = Value::Null;
        histogram["discrete_min_bin_id"] = json!(-1);
        histogram["discrete_ordering"] = json!("value_descending");
        for (index, bin) in histogram["bins"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .enumerate()
        {
            bin["x_min"] = Value::Null;
            bin["x_max"] = Value::Null;
            bin["bin_id"] = json!(index as isize - 1);
        }
        histogram["bins"].as_array_mut().unwrap().reverse();
        histogram["underflow_bin"]["x_max"] = Value::Null;
        histogram["overflow_bin"]["x_min"] = Value::Null;
        let imported = import(&value).unwrap();
        let histogram = &imported.histograms()["x"];
        assert_eq!(histogram.layout().bins()[0].bin_id, Some(-1));
        assert_eq!(histogram.bin(0).unwrap().mean, Some(2.0));
        let mut invalid = value;
        invalid["histograms"]["x"]["bins"][0]["bin_id"] = Value::Null;
        assert!(import(&invalid).is_err());
    }

    #[test]
    fn legacy_import_rejects_current_mixed_and_malformed_payloads() {
        for field in ["correlations", "centered"] {
            let mut invalid = legacy();
            if field == "correlations" {
                invalid["histograms"]["x"][field] = json!({});
            } else {
                invalid["histograms"]["x"]["bins"][0][field] = json!({});
            }
            assert!(import(&invalid).is_err());
        }
        let mut invalid = legacy();
        invalid["definition"] = Value::Null;
        assert!(import(&invalid).is_err());
        for mutation in 0..5 {
            let mut invalid = legacy();
            match mutation {
                0 => {
                    invalid["histograms"]["x"]["bins"][0]["entry_count"] = json!(0);
                    invalid["histograms"]["x"]["statistics"]["in_range_entry_count"] = json!(4);
                }
                1 => invalid["histograms"]["x"]["bins"][0]["sum_weights_squared"] = json!(-1.0),
                2 => invalid["histograms"]["x"]["bins"][1]["x_min"] = json!(0.5),
                3 => invalid["histograms"]["x"]["statistics"]["in_range_entry_count"] = json!(0),
                _ => invalid["histograms"]["x"]["bins"][0]["sum_weights_squared"] = json!(0.0),
            }
            assert!(import(&invalid).is_err());
        }
    }

    #[test]
    fn provenance_is_exact_by_name_and_cannot_contradict_mitigation_evidence() {
        let value = legacy();
        let bytes = serde_json::to_vec(&value).unwrap();
        assert!(
            IndependentEstimateAccumulator::import_legacy_json(bytes.as_slice(), &BTreeMap::new())
                .is_err()
        );
        let mut invalid_names = provenance();
        invalid_names.insert("extra".into(), HistogramEstimator::Unmodified);
        assert!(
            IndependentEstimateAccumulator::import_legacy_json(bytes.as_slice(), &invalid_names)
                .is_err()
        );
        let mut mitigated = value.clone();
        mitigated["histograms"]["x"]["bins"][0]["mitigated_fill_count"] = json!(1);
        mitigated["histograms"]["x"]["statistics"]["mitigated_pair_count"] = json!(1);
        assert!(import(&mitigated).is_err());
        let estimator = HistogramEstimator::LegacyMisbinning {
            max_normalized_distance: 0.1,
        };
        let imported = IndependentEstimateAccumulator::import_legacy_json(
            serde_json::to_vec(&mitigated).unwrap().as_slice(),
            &BTreeMap::from([("x".into(), estimator)]),
        )
        .unwrap();
        assert_eq!(imported.histograms()["x"].layout().estimator(), estimator);
        let mut duplicate_title = value;
        duplicate_title["histograms"]["y"] = duplicate_title["histograms"]["x"].clone();
        let names = BTreeMap::from([
            ("x".into(), HistogramEstimator::Unmodified),
            ("y".into(), HistogramEstimator::Unmodified),
        ]);
        let imported = IndependentEstimateAccumulator::import_legacy_json(
            serde_json::to_vec(&duplicate_title).unwrap().as_slice(),
            &names,
        )
        .unwrap();
        assert_eq!(imported.histograms().len(), 2);
    }
}
