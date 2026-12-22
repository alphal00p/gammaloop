//! Sparse raw statistical state, snapshot transport, and reconstruction.

use crate::binning;
use crate::binning::{
    ContinuousBinning, HistogramBinGeometry, HistogramBinPosition, HistogramGeometry,
};
use crate::correlations::{CenteredMoment, HistogramCorrelations};
use crate::{
    CovarianceMode, DiscreteBinOrdering, ObservableBundleDefinition, ObservableError,
    ObservablePhase, ObservableValueTransform, Result,
};
use bincode_trait_derive::{Decode, Encode};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufReader, BufWriter, Write};
use std::path::Path;

/// One bin's committed and pending raw sums, with centered sampling moments.
/// See [`HistogramAccumulatorState::snapshot`] for publication.
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq)]
pub struct ObservableBinAccumulator {
    pub(crate) centered: CenteredMoment,
    pub sum_weights: f64,
    pub(crate) new_sum_weights: f64,
    pub sum_weights_squared: f64,
    pub(crate) new_sum_weights_squared: f64,
    /// Committed share sum; see [`HistogramBinSnapshot::entry_count`].
    pub entry_count: f64,
    pub(crate) new_entry_count: f64,
    /// Committed cluster fills; see [`HistogramBinSnapshot::mitigated_fill_count`].
    pub mitigated_fill_count: usize,
    pub(crate) new_mitigated_fill_count: usize,
}

impl ObservableBinAccumulator {
    /// Sum including pending draws; see [`HistogramAccumulatorState::total_sample_count`].
    pub fn total_sum_weights(&self) -> f64 {
        self.sum_weights + self.new_sum_weights
    }

    /// Second moment including pending draws; see [`Self::total_sum_weights`].
    pub fn total_sum_weights_squared(&self) -> f64 {
        self.sum_weights_squared + self.new_sum_weights_squared
    }

    /// Entry shares including pending draws; see [`Self::total_sum_weights`].
    pub fn total_entry_count(&self) -> f64 {
        self.entry_count + self.new_entry_count
    }

    /// Mitigated fills including pending draws; see [`Self::total_sum_weights`].
    pub fn total_mitigated_fill_count(&self) -> usize {
        self.mitigated_fill_count + self.new_mitigated_fill_count
    }

    pub(crate) fn average(&self, sample_count: usize) -> f64 {
        if sample_count == 0 {
            0.0
        } else {
            self.total_sum_weights() / sample_count as f64
        }
    }

    pub(crate) fn update_iter(&mut self) {
        self.sum_weights += self.new_sum_weights;
        self.sum_weights_squared += self.new_sum_weights_squared;
        self.entry_count += self.new_entry_count;
        self.mitigated_fill_count += self.new_mitigated_fill_count;

        self.new_sum_weights = 0.0;
        self.new_sum_weights_squared = 0.0;
        self.new_entry_count = 0.0;
        self.new_mitigated_fill_count = 0;
    }

    /// Committed and pending second moments of `samples` draws after scaling weights by
    /// `factor`; see [`CenteredMoment::rederived_second_moment`].
    pub(crate) fn rescaled_squares(&self, factor: f64, samples: usize) -> Result<(f64, f64)> {
        let total = self.total_sum_weights_squared();
        Ok(
            match self
                .centered
                .rederived_second_moment(total, factor, samples)?
            {
                Some(square) => (square, 0.0),
                None => (
                    (self.sum_weights_squared * factor) * factor,
                    (self.new_sum_weights_squared * factor) * factor,
                ),
            },
        )
    }

    /// Scale weights of `samples` draws after [`Self::rescaled_squares`] was validated.
    pub(crate) fn rescale(&mut self, factor: f64, samples: usize) {
        (self.sum_weights_squared, self.new_sum_weights_squared) = self
            .rescaled_squares(factor, samples)
            .expect("rescale preflight validates bin population counts");
        self.sum_weights *= factor;
        self.new_sum_weights *= factor;
        self.centered = self
            .centered
            .padded_rescaled(factor, samples)
            .expect("rescale preflight validates bin population counts");
    }

    pub(crate) fn from_snapshot(snapshot: &HistogramBinSnapshot) -> Self {
        Self {
            centered: snapshot.centered,
            sum_weights: snapshot.sum_weights,
            new_sum_weights: 0.0,
            sum_weights_squared: snapshot.sum_weights_squared,
            new_sum_weights_squared: 0.0,
            entry_count: snapshot.entry_count,
            new_entry_count: 0.0,
            mitigated_fill_count: snapshot.mitigated_fill_count,
            new_mitigated_fill_count: 0,
        }
    }
}

/// Fill counters that the bins do not record, separate from the number of independent
/// draws. See [`HistogramAccumulatorState::statistics`].
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq)]
pub struct ObservableHistogramStatistics {
    pub nan_value_count: usize,
    pub mitigated_cluster_count: usize,
    pub(crate) new_nan_value_count: usize,
    pub(crate) new_mitigated_cluster_count: usize,
}

impl ObservableHistogramStatistics {
    /// Counters including pending draws.
    pub(crate) fn total(&self) -> HistogramFillCounters {
        HistogramFillCounters {
            nan_value_count: self.nan_value_count + self.new_nan_value_count,
            mitigated_cluster_count: self.mitigated_cluster_count
                + self.new_mitigated_cluster_count,
        }
    }

    pub(crate) fn update_iter(&mut self) {
        self.nan_value_count += self.new_nan_value_count;
        self.mitigated_cluster_count += self.new_mitigated_cluster_count;

        self.new_nan_value_count = 0;
        self.new_mitigated_cluster_count = 0;
    }
}

/// Published bin geometry, raw sums, and stable centered sampling moments.
/// See [`HistogramSnapshot::variance`] for uncertainty queries.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, JsonSchema)]
pub struct HistogramBinSnapshot {
    pub(crate) centered: CenteredMoment,
    pub x_min: Option<f64>,
    pub x_max: Option<f64>,
    pub bin_id: Option<isize>,
    pub label: Option<String>,
    /// Sum of the shares of the entries filling this bin; event weights never enter it.
    /// Sharp and cluster filling give every fill a share of one, so this is a whole
    /// number there. An edge ramp splits an in-range entry near an interior edge into
    /// shares that sum to one up to rounding.
    pub entry_count: f64,
    pub sum_weights: f64,
    pub sum_weights_squared: f64,
    /// Fills of entries in non-singleton misbinning clusters; zero for other estimators.
    pub mitigated_fill_count: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub(crate) struct HistogramBinSnapshotView<'state> {
    centered: CenteredMoment,
    x_min: Option<f64>,
    x_max: Option<f64>,
    bin_id: Option<isize>,
    label: Option<&'state str>,
    entry_count: f64,
    sum_weights: f64,
    sum_weights_squared: f64,
    mitigated_fill_count: usize,
}

impl<'state> HistogramBinSnapshotView<'state> {
    fn new(
        bin: &ObservableBinAccumulator,
        sample_count: usize,
        geometry: HistogramBinGeometry,
        label: Option<&'state str>,
    ) -> Self {
        Self {
            centered: bin
                .centered
                .padded(sample_count)
                .expect("validated histogram bins have at most the population draw count"),
            x_min: geometry.x_min,
            x_max: geometry.x_max,
            bin_id: geometry.bin_id,
            label,
            entry_count: bin.total_entry_count(),
            sum_weights: bin.total_sum_weights(),
            sum_weights_squared: bin.total_sum_weights_squared(),
            mitigated_fill_count: bin.total_mitigated_fill_count(),
        }
    }

    fn into_owned(self) -> HistogramBinSnapshot {
        HistogramBinSnapshot {
            centered: self.centered,
            x_min: self.x_min,
            x_max: self.x_max,
            bin_id: self.bin_id,
            label: self.label.map(str::to_owned),
            entry_count: self.entry_count,
            sum_weights: self.sum_weights,
            sum_weights_squared: self.sum_weights_squared,
            mitigated_fill_count: self.mitigated_fill_count,
        }
    }
}

impl HistogramBinSnapshot {
    /// Mean contribution per independent draw; see [`HistogramSnapshot::integral`].
    pub fn average(&self, sample_count: usize) -> f64 {
        if sample_count == 0 {
            0.0
        } else {
            self.sum_weights / sample_count as f64
        }
    }

    pub(crate) fn merge_in_place(
        &mut self,
        other: &HistogramBinSnapshot,
        left_samples: usize,
        right_samples: usize,
    ) {
        self.centered = self
            .centered
            .padded(left_samples)
            .and_then(|left| {
                other
                    .centered
                    .padded(right_samples)
                    .and_then(|right| left.merged(right))
            })
            .expect("histogram merge preflight validates centered moments");
        self.entry_count += other.entry_count;
        self.sum_weights += other.sum_weights;
        self.sum_weights_squared += other.sum_weights_squared;
        self.mitigated_fill_count += other.mitigated_fill_count;
    }

    /// Second moment of `samples` draws after scaling weights by `factor`; see
    /// [`CenteredMoment::rederived_second_moment`].
    pub(crate) fn rescaled_square(&self, factor: f64, samples: usize) -> Result<f64> {
        Ok(self
            .centered
            .rederived_second_moment(self.sum_weights_squared, factor, samples)?
            .unwrap_or((self.sum_weights_squared * factor) * factor))
    }

    /// Scale weights of `samples` draws after [`Self::rescaled_square`] was validated.
    pub(crate) fn rescale_in_place(&mut self, factor: f64, samples: usize) {
        self.sum_weights_squared = self
            .rescaled_square(factor, samples)
            .expect("rescale preflight validates bin population counts");
        self.sum_weights *= factor;
        self.centered = self
            .centered
            .padded_rescaled(factor, samples)
            .expect("rescale preflight validates bin population counts");
    }
}

/// Fill counters of a draw or population that its bins do not record. Samples and deltas
/// carry them; see [`HistogramStatisticsSnapshot`] for the published counters.
#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize, PartialEq, Eq, Hash, JsonSchema)]
pub struct HistogramFillCounters {
    /// Selected entries skipped for a nonfinite coordinate or weight.
    pub nan_value_count: usize,
    /// Non-singleton clusters whose weights were averaged, counted once per complete group component.
    pub mitigated_cluster_count: usize,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq, JsonSchema)]
/// Published fill counters; see [`HistogramSnapshot::statistics`].
pub struct HistogramStatisticsSnapshot {
    /// Sum of the in-range bins' `entry_count`, derived from them whenever a snapshot is
    /// built. Snapshot validation rejects any other value.
    pub in_range_entry_count: f64,
    /// See [`HistogramFillCounters::nan_value_count`].
    pub nan_value_count: usize,
    /// See [`HistogramFillCounters::mitigated_cluster_count`].
    pub mitigated_cluster_count: usize,
}

impl HistogramStatisticsSnapshot {
    /// Publish `counters` next to the entry count of the in-range bins, summed in order.
    pub(crate) fn new(
        in_range_entry_counts: impl Iterator<Item = f64>,
        counters: HistogramFillCounters,
    ) -> Self {
        Self {
            in_range_entry_count: in_range_entry_counts.fold(0.0, |sum, count| sum + count),
            nan_value_count: counters.nan_value_count,
            mitigated_cluster_count: counters.mitigated_cluster_count,
        }
    }

    /// The counters that the bins do not record.
    pub(crate) fn counters(&self) -> HistogramFillCounters {
        HistogramFillCounters {
            nan_value_count: self.nan_value_count,
            mitigated_cluster_count: self.mitigated_cluster_count,
        }
    }
}

#[derive(
    Debug, Clone, Copy, Default, Serialize, Deserialize, Encode, Decode, PartialEq, Eq, JsonSchema,
)]
#[serde(rename_all = "snake_case")]
/// Continuous intervals or categorical identifiers; see [`HistogramSnapshot`].
pub enum HistogramSnapshotKind {
    #[default]
    Continuous,
    Discrete,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, JsonSchema)]
/// Owned analysis/transport snapshot, including covariance availability.
/// See [`HistogramAccumulatorState::snapshot`] for an example.
pub struct HistogramSnapshot {
    pub(crate) correlations: HistogramCorrelations,
    /// Determines whether bins represent continuous ranges or discrete identifiers.
    pub kind: HistogramSnapshotKind,
    /// Human-readable histogram title used by JSON and HwU output.
    pub title: String,
    /// HwU `TYPE@` description retained with the histogram metadata.
    pub type_description: String,
    /// Real or imaginary component of the complex event weight accumulated in this histogram.
    pub phase: ObservablePhase,
    /// Transformation applied to observable coordinates before continuous binning.
    pub value_transform: ObservableValueTransform,
    /// Whether the observable supports group-local misbinning mitigation.
    pub supports_misbinning_mitigation: bool,
    /// Lower bound of a continuous histogram, or `None` for a discrete histogram.
    pub x_min: Option<f64>,
    /// Upper bound of a continuous histogram, or `None` for a discrete histogram.
    pub x_max: Option<f64>,
    /// Whether a coordinate equal to `x_max` was assigned to the last bin; always
    /// `false` for a discrete histogram.
    pub include_upper_edge: bool,
    /// Number of statistically independent Monte Carlo samples represented by the snapshot.
    pub sample_count: usize,
    /// Whether compatible renderers should display the horizontal axis logarithmically.
    pub log_x_axis: bool,
    /// Whether compatible renderers should display the vertical axis logarithmically.
    pub log_y_axis: bool,
    /// Smallest discrete bin identifier, or `None` for a continuous histogram.
    pub discrete_min_bin_id: Option<isize>,
    /// Display ordering for discrete bins, or `None` for a continuous histogram.
    pub discrete_ordering: Option<DiscreteBinOrdering>,
    /// Raw statistics for every in-range bin.
    pub bins: Vec<HistogramBinSnapshot>,
    /// Raw statistics for entries below the configured histogram range.
    pub underflow_bin: HistogramBinSnapshot,
    /// Raw statistics for entries above the configured histogram range.
    pub overflow_bin: HistogramBinSnapshot,
    /// Histogram-wide entry, non-finite-value, and mitigation counters.
    pub statistics: HistogramStatisticsSnapshot,
}

#[derive(Clone, Copy, Debug, PartialEq)]
/// Approximate positive-weight median, including explicit flow positions.
/// See [`HistogramAccumulatorState::approximate_weighted_median_position`].
pub enum HistogramMedianPosition {
    Underflow,
    InRange(f64),
    Overflow,
}

impl HistogramMedianPosition {
    fn locate(
        weights: impl Iterator<Item = f64> + Clone,
        underflow: f64,
        overflow: f64,
    ) -> Option<HistogramBinPosition> {
        let underflow = underflow.max(0.0);
        let total = underflow
            + weights.clone().map(|weight| weight.max(0.0)).sum::<f64>()
            + overflow.max(0.0);
        if total <= 0.0 {
            return None;
        }
        let target = 0.5 * total;
        let mut cumulative = underflow;
        if cumulative >= target {
            return Some(HistogramBinPosition::Underflow);
        }
        for (index, weight) in weights.enumerate() {
            cumulative += weight.max(0.0);
            if cumulative >= target {
                return Some(HistogramBinPosition::InRange(index));
            }
        }
        Some(HistogramBinPosition::Overflow)
    }
}

impl HistogramSnapshot {
    /// Check transported geometry and moment feasibility before analysis or export.
    /// See [`Self::from_json_file`] for validated file ingress.
    ///
    /// # Errors
    /// Rejects malformed layouts, invalid counters and inconsistent moments.
    pub fn validate(&self) -> Result<()> {
        binning::validate_bin_count(self.bins.len())?;
        let geometry = match self.kind {
            HistogramSnapshotKind::Continuous => {
                let minimum = self.x_min.ok_or_else(|| {
                    ObservableError::InvalidDefinition(
                        "continuous histogram is missing its lower bound".into(),
                    )
                })?;
                let maximum = self.x_max.ok_or_else(|| {
                    ObservableError::InvalidDefinition(
                        "continuous histogram is missing its upper bound".into(),
                    )
                })?;
                let geometry =
                    HistogramGeometry::new(self.kind, minimum, maximum, self.bins.len(), None)?;
                if self.discrete_min_bin_id.is_some() || self.discrete_ordering.is_some() {
                    return Err(ObservableError::InvalidDefinition(
                        "invalid continuous histogram geometry".into(),
                    ));
                }
                let mut previous = minimum;
                for (index, bin) in self.bins.iter().enumerate() {
                    let end = bin.x_max.ok_or_else(|| {
                        ObservableError::InvalidDefinition(
                            "continuous bin is missing its upper bound".into(),
                        )
                    })?;
                    if bin.x_min != Some(previous)
                        || !end.is_finite()
                        || end < previous
                        || bin.bin_id.is_some()
                        || (!self.correlations.rebinned
                            && !geometry
                                .bin(HistogramBinPosition::InRange(index))
                                .matches(bin))
                    {
                        return Err(ObservableError::InvalidDefinition(
                            "invalid continuous bin geometry".into(),
                        ));
                    }
                    previous = end;
                }
                if previous != maximum {
                    return Err(ObservableError::InvalidDefinition(
                        "continuous bins do not cover the configured range".into(),
                    ));
                }
                geometry
            }
            HistogramSnapshotKind::Discrete => {
                let minimum = self.discrete_min_bin_id.ok_or_else(|| {
                    ObservableError::InvalidDefinition(
                        "discrete histogram is missing its minimum identifier".into(),
                    )
                })?;
                let geometry =
                    HistogramGeometry::new(self.kind, 0.0, 0.0, self.bins.len(), Some(minimum))?;
                let mut identifiers = BTreeSet::new();
                for bin in &self.bins {
                    let identifier = bin.bin_id.ok_or_else(|| {
                        ObservableError::InvalidDefinition(
                            "discrete bin is missing its identifier".into(),
                        )
                    })?;
                    if geometry.canonical_index(identifier).is_none()
                        || !identifiers.insert(identifier)
                        || bin.x_min.is_some()
                        || bin.x_max.is_some()
                    {
                        return Err(ObservableError::InvalidDefinition(
                            "invalid discrete bin geometry".into(),
                        ));
                    }
                }
                if self.discrete_ordering.is_none()
                    || self.x_min.is_some()
                    || self.x_max.is_some()
                    || self.include_upper_edge
                {
                    return Err(ObservableError::InvalidDefinition(
                        "invalid discrete histogram geometry".into(),
                    ));
                }
                geometry
            }
        };
        if !self.correlations.rebinned {
            if !geometry
                .bin(HistogramBinPosition::Underflow)
                .matches(&self.underflow_bin)
                || !geometry
                    .bin(HistogramBinPosition::Overflow)
                    .matches(&self.overflow_bin)
            {
                return Err(ObservableError::InvalidDefinition(
                    "invalid histogram flow geometry".into(),
                ));
            }
            self.correlations
                .validate_original_layout(self.bins.len())?;
        } else if self.correlations.rows.len() != self.bins.len() + 2
            || self
                .correlations
                .rows
                .iter()
                .enumerate()
                .any(|(index, row)| row.len() > self.bins.len() + 1 - index)
            || self
                .correlations
                .aggregates
                .iter()
                .any(|aggregate| aggregate.start > aggregate.end || aggregate.end > self.bins.len())
        {
            return Err(ObservableError::IncompatibleState(
                "invalid rebinned covariance layout".into(),
            ));
        }
        self.validate_snapshot_moments()
    }

    /// Require the published in-range entry count to be the one the bins derive.
    pub(crate) fn validate_derived_statistics(&self) -> Result<()> {
        let derived = HistogramStatisticsSnapshot::new(
            self.bins.iter().map(|bin| bin.entry_count),
            self.statistics.counters(),
        );
        if self.statistics != derived {
            return Err(ObservableError::InvalidCount);
        }
        Ok(())
    }

    /// Write validated JSON and flush buffered output; see [`Self::from_json_file`].
    ///
    /// # Errors
    /// Returns validation, encoding, creation, write and final flush errors.
    pub fn to_json_file<P: AsRef<Path>>(&self, path: P) -> Result<()> {
        self.validate()?;
        let mut writer = BufWriter::new(File::create(path.as_ref())?);
        serde_json::to_writer_pretty(&mut writer, self)?;
        writer.flush()?;
        Ok(())
    }

    /// Read and validate a histogram; see [`ObservableSnapshotBundle::from_json_file`].
    ///
    /// # Errors
    /// Returns I/O, JSON and invalid-statistics/layout errors.
    pub fn from_json_file<P: AsRef<Path>>(path: P) -> Result<Self> {
        let reader = BufReader::new(File::open(path.as_ref())?);
        let snapshot: Self = serde_json::from_reader(reader)?;
        snapshot.validate()?;
        Ok(snapshot)
    }

    pub(crate) fn write_hwu_block<W: Write>(&self, writer: &mut W) -> Result<()> {
        self.validate()?;
        let x_axis_mode = if self.log_x_axis { "LOG" } else { "LIN" };
        let y_axis_mode = if self.log_y_axis { "LOG" } else { "LIN" };

        writeln!(writer, "##& xmin & xmax & central value & dy &\n")?;
        writeln!(
            writer,
            "<histogram> {} \"{} |X_AXIS@{} |Y_AXIS@{} |TYPE@{}\"",
            self.bins.len(),
            self.title,
            x_axis_mode,
            y_axis_mode,
            self.type_description,
        )?;

        for (index, bin) in self.bins.iter().enumerate() {
            let (x_min, x_max) = match self.kind {
                HistogramSnapshotKind::Continuous => (
                    bin.x_min.unwrap_or(self.x_min.unwrap_or_default()),
                    bin.x_max.unwrap_or(self.x_max.unwrap_or_default()),
                ),
                HistogramSnapshotKind::Discrete => {
                    let bin_id = bin.bin_id.ok_or_else(|| {
                        ObservableError::IncompatibleState(
                            "discrete histogram bin missing bin id".into(),
                        )
                    })?;
                    (bin_id as f64, bin_id as f64 + 1.0)
                }
            };
            let error = match self.variance(index) {
                Ok(variance) => variance.sqrt(),
                Err(ObservableError::InsufficientSamples { .. }) => f64::NAN,
                Err(error) => return Err(error),
            };
            writeln!(
                writer,
                "  {:.8e}   {:.8e}   {:.8e}   {:.8e}",
                x_min,
                x_max,
                bin.average(self.sample_count),
                error,
            )?;
        }

        writeln!(writer, "<\\histogram>")?;
        Ok(())
    }

    /// Pool independent draw populations without modifying either source.
    /// See [`Self::merge_in_place`].
    ///
    /// # Errors
    /// Rejects incompatible layouts, invalid moments and overflow.
    pub fn merge(&self, other: &HistogramSnapshot) -> Result<Self> {
        let mut merged = self.clone();
        merged.merge_in_place(other)?;
        Ok(merged)
    }

    pub(crate) fn has_compatible_layout(&self, other: &Self) -> bool {
        if !self.correlations.compatible(&other.correlations)
            || self.title != other.title
            || self.type_description != other.type_description
            || self.phase != other.phase
            || self.value_transform != other.value_transform
            || self.supports_misbinning_mitigation != other.supports_misbinning_mitigation
            || self.kind != other.kind
            || self.x_min != other.x_min
            || self.x_max != other.x_max
            || self.include_upper_edge != other.include_upper_edge
            || self.log_x_axis != other.log_x_axis
            || self.log_y_axis != other.log_y_axis
            || self.discrete_min_bin_id != other.discrete_min_bin_id
            || self.bins.len() != other.bins.len()
        {
            return false;
        }
        match self.kind {
            HistogramSnapshotKind::Continuous => self
                .bins
                .iter()
                .zip(&other.bins)
                .all(|(left, right)| left.x_min == right.x_min && left.x_max == right.x_max),
            HistogramSnapshotKind::Discrete => {
                let left = self
                    .bins
                    .iter()
                    .filter_map(|bin| bin.bin_id)
                    .collect::<BTreeSet<_>>();
                let right = other
                    .bins
                    .iter()
                    .filter_map(|bin| bin.bin_id)
                    .collect::<BTreeSet<_>>();
                left.len() == self.bins.len() && right.len() == other.bins.len() && left == right
            }
        }
    }

    /// Pool independent draws atomically; use independent-estimate aggregation
    /// instead for separately normalized results. See [`Self::merge`].
    ///
    /// # Errors
    /// Rejects incompatible layouts, invalid moments and overflow before mutation.
    pub fn merge_in_place(&mut self, other: &HistogramSnapshot) -> Result<()> {
        self.validate_raw_merge(other)?;
        self.merge_prevalidated(other);
        Ok(())
    }

    fn merge_prevalidated(&mut self, other: &HistogramSnapshot) {
        let left_samples = self.sample_count;
        let right_samples = other.sample_count;
        self.sample_count += right_samples;
        self.correlations
            .merge(&other.correlations, left_samples, right_samples)
            .expect("histogram merge preflight validates all centered correlations");
        if self.kind == HistogramSnapshotKind::Continuous {
            for (bin, other_bin) in self.bins.iter_mut().zip(other.bins.iter()) {
                bin.merge_in_place(other_bin, left_samples, right_samples);
            }
        } else {
            let other_by_id = other
                .bins
                .iter()
                .filter_map(|bin| bin.bin_id.map(|bin_id| (bin_id, bin)))
                .collect::<BTreeMap<_, _>>();
            for bin in &mut self.bins {
                let bin_id = bin
                    .bin_id
                    .expect("preflight validates discrete bin identifiers");
                let other_bin = other_by_id
                    .get(&bin_id)
                    .expect("preflight validates matching discrete bin identities");
                bin.merge_in_place(other_bin, left_samples, right_samples);
            }
        }
        self.underflow_bin
            .merge_in_place(&other.underflow_bin, left_samples, right_samples);
        self.overflow_bin
            .merge_in_place(&other.overflow_bin, left_samples, right_samples);
        self.statistics = HistogramStatisticsSnapshot::new(
            self.bins.iter().map(|bin| bin.entry_count),
            HistogramFillCounters {
                nan_value_count: self.statistics.nan_value_count + other.statistics.nan_value_count,
                mitigated_cluster_count: self.statistics.mitigated_cluster_count
                    + other.statistics.mitigated_cluster_count,
            },
        );
    }

    /// Multiply weights by `factor` and second moments by its square.
    /// See [`Self::rescaled`]. Failure leaves the complete snapshot unchanged.
    ///
    /// # Errors
    /// Rejects malformed input, non-finite factors, non-finite scaled moments and joint
    /// moments that the scaled bins cannot support. An expanding factor can cause the last
    /// when spread lost to underflow matters, which needs the root mean square of the
    /// histogram's per-draw totals to be below about 2e-62.
    pub fn rescale(&mut self, factor: f64) -> Result<()> {
        self.validate()?;
        if !factor.is_finite() {
            return Err(ObservableError::InvalidMoments);
        }
        self.validate_snapshot_rescale(factor)?;
        let resolution = self
            .correlations
            .resolution(self.sample_count)
            .rescaled(factor);
        for bin in self
            .bins
            .iter()
            .chain([&self.underflow_bin, &self.overflow_bin])
        {
            bin.centered
                .padded_rescaled(factor, self.sample_count)?
                .validate_raw_with(
                    bin.sum_weights * factor,
                    bin.rescaled_square(factor, self.sample_count)?,
                    self.sample_count,
                    resolution,
                )?;
        }
        let samples = self.sample_count;
        self.correlations.rescale(factor, samples);
        for bin in &mut self.bins {
            bin.rescale_in_place(factor, samples);
        }
        self.underflow_bin.rescale_in_place(factor, samples);
        self.overflow_bin.rescale_in_place(factor, samples);
        Ok(())
    }

    /// Return an independently owned scaled snapshot; see [`Self::rescale`].
    ///
    /// # Errors
    /// Propagates validation and numerical failures from [`Self::rescale`].
    pub fn rescaled(&self, factor: f64) -> Result<Self> {
        let mut scaled = self.clone();
        scaled.rescale(factor)?;
        Ok(scaled)
    }

    /// Median of positive bin weights, absent for discrete or zero-positive-weight data.
    /// See [`HistogramAccumulatorState::approximate_weighted_median_position`].
    pub fn approximate_weighted_median_position(&self) -> Option<HistogramMedianPosition> {
        if self.kind != HistogramSnapshotKind::Continuous {
            return None;
        }

        match HistogramMedianPosition::locate(
            self.bins.iter().map(|bin| bin.sum_weights),
            self.underflow_bin.sum_weights,
            self.overflow_bin.sum_weights,
        )? {
            HistogramBinPosition::Underflow => Some(HistogramMedianPosition::Underflow),
            HistogramBinPosition::Overflow => Some(HistogramMedianPosition::Overflow),
            HistogramBinPosition::InRange(index) => {
                let bin = &self.bins[index];
                let x_min = bin.x_min.or(self.x_min)?;
                let x_max = bin.x_max.or(self.x_max)?;
                Some(HistogramMedianPosition::InRange(0.5 * (x_min + x_max)))
            }
        }
    }

    /// Change discrete display order without changing canonical covariance indices.
    /// See [`Self::changed_bin_ordering`].
    ///
    /// # Errors
    /// Rejects continuous histograms.
    pub fn change_bin_ordering(&mut self, ordering: DiscreteBinOrdering) -> Result<()> {
        if self.kind != HistogramSnapshotKind::Discrete {
            return Err(ObservableError::InvalidDefinition(format!(
                "Cannot change bin ordering on continuous histogram '{}'",
                self.title
            )));
        }
        self.discrete_ordering = Some(ordering);
        binning::sort_discrete_snapshot_bins(&mut self.bins, ordering, self.sample_count);
        Ok(())
    }

    /// Copy with another discrete display order; see [`Self::change_bin_ordering`].
    ///
    /// # Errors
    /// Rejects continuous histograms.
    pub fn changed_bin_ordering(&self, ordering: DiscreteBinOrdering) -> Result<Self> {
        let mut reordered = self.clone();
        reordered.change_bin_ordering(ordering)?;
        Ok(reordered)
    }

    /// Resume raw, unrebinned statistics. See [`Self::statistical_status`] for
    /// inspecting provenance before attempting restoration.
    ///
    /// # Errors
    /// Rejects derived histograms, whose original fill pipeline is no longer present.
    pub fn into_accumulator_state(self) -> Result<HistogramAccumulatorState> {
        self.validate()?;
        if self.correlations.rebinned {
            return Err(ObservableError::DerivedObservable);
        }
        self.correlations
            .validate_original_layout(self.bins.len())?;
        Ok(HistogramAccumulatorState::from_snapshot(&self))
    }
}

/// Settings for a validated uniform continuous histogram.
///
/// ```
/// use feynkit_observables::{ContinuousHistogramConfig, HistogramAccumulatorState};
/// let histogram = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
///     title: "energy".into(), x_max: 100.0, n_bins: 20, ..Default::default()
/// })?;
/// assert_eq!(histogram.bins().len(), 20);
/// # Ok::<(), feynkit_observables::ObservableError>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct ContinuousHistogramConfig {
    /// Human-readable display title, independent of a bundle's stable key.
    pub title: String,
    /// HwU `TYPE@` label.
    pub type_description: String,
    /// Real or imaginary event-weight component.
    pub phase: ObservablePhase,
    /// Coordinate transformation before binning.
    pub value_transform: ObservableValueTransform,
    /// Inclusive lower finite bound in transformed coordinates.
    pub x_min: f64,
    /// Upper finite bound in transformed coordinates, exclusive unless
    /// [`Self::include_upper_edge`] is set.
    pub x_max: f64,
    /// Assign a coordinate equal to `x_max` to the last bin instead of the overflow.
    pub include_upper_edge: bool,
    /// Request logarithmic horizontal-axis display, without changing binning.
    pub log_x_axis: bool,
    /// Request logarithmic vertical-axis display.
    pub log_y_axis: bool,
    /// Positive number of equal-width in-range bins.
    pub n_bins: usize,
}

impl Default for ContinuousHistogramConfig {
    fn default() -> Self {
        Self {
            title: String::new(),
            type_description: "AL".into(),
            phase: ObservablePhase::Real,
            value_transform: ObservableValueTransform::Identity,
            x_min: 0.0,
            x_max: 1.0,
            include_upper_edge: false,
            log_x_axis: false,
            log_y_axis: false,
            n_bins: 1,
        }
    }
}

/// Validated mutable histogram state. Geometry can only change through checked APIs.
/// See [`ContinuousHistogramConfig`] for construction and [`Self::snapshot`] for export.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(try_from = "HistogramAccumulatorWire")]
pub struct HistogramAccumulatorState {
    pub(crate) correlations: HistogramCorrelations,
    /// Determines whether bins represent continuous ranges or discrete identifiers.
    pub(crate) kind: HistogramSnapshotKind,
    /// Human-readable histogram title used by snapshots and exported output.
    pub(crate) title: String,
    /// HwU `TYPE@` description retained in generated snapshots.
    pub(crate) type_description: String,
    /// Real or imaginary component of the complex event weight accumulated in this histogram.
    pub(crate) phase: ObservablePhase,
    /// Transformation applied to observable coordinates before continuous binning.
    pub(crate) value_transform: ObservableValueTransform,
    /// Whether the observable supports group-local misbinning mitigation.
    pub(crate) supports_misbinning_mitigation: bool,
    /// Lower continuous bound, or the smallest discrete bin identifier as an `f64`.
    pub(crate) x_min: f64,
    /// Upper continuous bound, or one past the largest discrete bin identifier as an `f64`.
    pub(crate) x_max: f64,
    /// Whether a continuous coordinate equal to `x_max` belongs to the last bin.
    pub(crate) include_upper_edge: bool,
    /// Number of committed statistically independent Monte Carlo samples.
    pub(crate) sample_count: usize,
    pub(crate) new_sample_count: usize,
    /// Whether compatible renderers should display the horizontal axis logarithmically.
    pub(crate) log_x_axis: bool,
    /// Whether compatible renderers should display the vertical axis logarithmically.
    pub(crate) log_y_axis: bool,
    /// Smallest discrete bin identifier, or `None` for a continuous histogram.
    pub(crate) discrete_min_bin_id: Option<isize>,
    /// Display ordering for discrete bins, or `None` for a continuous histogram.
    pub(crate) discrete_ordering: Option<DiscreteBinOrdering>,
    /// Optional labels indexed by bin offset, primarily used by discrete histograms.
    pub(crate) bin_labels: Vec<Option<String>>,
    /// Per-bin raw-stat accumulators in continuous or ascending discrete-bin order.
    pub(crate) bins: Vec<ObservableBinAccumulator>,
    /// Raw-stat accumulator for entries below the configured histogram range.
    pub(crate) underflow_bin: ObservableBinAccumulator,
    /// Raw-stat accumulator for entries above the configured histogram range.
    pub(crate) overflow_bin: ObservableBinAccumulator,
    /// Histogram-wide entry, non-finite-value, and mitigation counters.
    pub(crate) statistics: ObservableHistogramStatistics,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct HistogramAccumulatorWire {
    correlations: HistogramCorrelations,
    kind: HistogramSnapshotKind,
    title: String,
    type_description: String,
    phase: ObservablePhase,
    value_transform: ObservableValueTransform,
    supports_misbinning_mitigation: bool,
    x_min: f64,
    x_max: f64,
    include_upper_edge: bool,
    sample_count: usize,
    new_sample_count: usize,
    log_x_axis: bool,
    log_y_axis: bool,
    discrete_min_bin_id: Option<isize>,
    discrete_ordering: Option<DiscreteBinOrdering>,
    bin_labels: Vec<Option<String>>,
    bins: Vec<ObservableBinAccumulator>,
    underflow_bin: ObservableBinAccumulator,
    overflow_bin: ObservableBinAccumulator,
    statistics: ObservableHistogramStatistics,
}

impl TryFrom<HistogramAccumulatorWire> for HistogramAccumulatorState {
    type Error = ObservableError;

    fn try_from(wire: HistogramAccumulatorWire) -> Result<Self> {
        let state = Self {
            correlations: wire.correlations,
            kind: wire.kind,
            title: wire.title,
            type_description: wire.type_description,
            phase: wire.phase,
            value_transform: wire.value_transform,
            supports_misbinning_mitigation: wire.supports_misbinning_mitigation,
            x_min: wire.x_min,
            x_max: wire.x_max,
            include_upper_edge: wire.include_upper_edge,
            sample_count: wire.sample_count,
            new_sample_count: wire.new_sample_count,
            log_x_axis: wire.log_x_axis,
            log_y_axis: wire.log_y_axis,
            discrete_min_bin_id: wire.discrete_min_bin_id,
            discrete_ordering: wire.discrete_ordering,
            bin_labels: wire.bin_labels,
            bins: wire.bins,
            underflow_bin: wire.underflow_bin,
            overflow_bin: wire.overflow_bin,
            statistics: wire.statistics,
        };
        state.validate_layout()?;
        state.validate_raw_moments()?;
        Ok(state)
    }
}

impl HistogramAccumulatorState {
    /// Geometry category; see [`ContinuousHistogramConfig`].
    pub fn kind(&self) -> HistogramSnapshotKind {
        self.kind
    }

    /// Display title; see [`ContinuousHistogramConfig`].
    pub fn title(&self) -> &str {
        &self.title
    }

    /// HwU type label; see [`ContinuousHistogramConfig`].
    pub fn type_description(&self) -> &str {
        &self.type_description
    }

    /// Accumulated weight component; see [`ContinuousHistogramConfig`].
    pub fn phase(&self) -> ObservablePhase {
        self.phase
    }

    /// Coordinate transform; see [`ContinuousHistogramConfig`].
    pub fn value_transform(&self) -> ObservableValueTransform {
        self.value_transform
    }

    /// Whether this quantity supports group-local misbinning mitigation.
    pub fn supports_misbinning_mitigation(&self) -> bool {
        self.supports_misbinning_mitigation
    }

    /// Lower coordinate bound; see [`ContinuousHistogramConfig`].
    pub fn x_min(&self) -> f64 {
        self.x_min
    }

    /// Upper coordinate bound; see [`ContinuousHistogramConfig`].
    pub fn x_max(&self) -> f64 {
        self.x_max
    }

    /// Whether `x_max` belongs to the last bin; see [`ContinuousHistogramConfig`].
    pub fn include_upper_edge(&self) -> bool {
        self.include_upper_edge
    }

    /// Committed draws only; see [`Self::total_sample_count`] for pending-inclusive counts.
    pub fn sample_count(&self) -> usize {
        self.sample_count
    }

    /// Horizontal display scale; see [`ContinuousHistogramConfig`].
    pub fn log_x_axis(&self) -> bool {
        self.log_x_axis
    }

    /// Vertical display scale; see [`ContinuousHistogramConfig`].
    pub fn log_y_axis(&self) -> bool {
        self.log_y_axis
    }

    /// First discrete identifier, absent for continuous bins; see [`Self::discrete`].
    pub fn discrete_min_bin_id(&self) -> Option<isize> {
        self.discrete_min_bin_id
    }

    /// Discrete display order, absent for continuous bins; see [`Self::discrete`].
    pub fn discrete_ordering(&self) -> Option<DiscreteBinOrdering> {
        self.discrete_ordering
    }

    /// Optional labels in canonical bin order; see [`Self::discrete`].
    pub fn bin_labels(&self) -> &[Option<String>] {
        &self.bin_labels
    }

    /// Read-only in-range accumulators in canonical order; see [`Self::snapshot`].
    pub fn bins(&self) -> &[ObservableBinAccumulator] {
        &self.bins
    }

    /// Read-only underflow accumulator; see [`Self::snapshot`].
    pub fn underflow_bin(&self) -> &ObservableBinAccumulator {
        &self.underflow_bin
    }

    /// Read-only overflow accumulator; see [`Self::snapshot`].
    pub fn overflow_bin(&self) -> &ObservableBinAccumulator {
        &self.overflow_bin
    }

    /// Fill counters, independent of draw counts; see [`Self::total_sample_count`].
    pub fn statistics(&self) -> &ObservableHistogramStatistics {
        &self.statistics
    }

    /// Check whether two receivers accept the same raw statistical layout.
    /// Unlike [`Self::merge_in_place`], this does not inspect or modify moments.
    pub fn has_compatible_layout(&self, other: &Self) -> bool {
        self.ensure_compatible(other).is_ok()
    }

    fn validate_layout(&self) -> Result<()> {
        let geometry = self.geometry()?;
        match self.kind {
            HistogramSnapshotKind::Continuous => {
                if self.discrete_min_bin_id.is_some()
                    || self.discrete_ordering.is_some()
                    || (!self.bin_labels.is_empty() && self.bin_labels.len() != self.bins.len())
                {
                    return Err(ObservableError::InvalidDefinition(
                        "invalid continuous histogram layout".into(),
                    ));
                }
            }
            HistogramSnapshotKind::Discrete => {
                if self.discrete_ordering.is_none()
                    || self.include_upper_edge
                    || self.bin_labels.len() != self.bins.len()
                    || (self.x_min, self.x_max) != geometry.numeric_bounds()
                {
                    return Err(ObservableError::InvalidDefinition(
                        "invalid discrete histogram layout".into(),
                    ));
                }
            }
        }
        self.correlations.validate_original_layout(self.bins.len())
    }

    pub(crate) fn geometry(&self) -> Result<HistogramGeometry> {
        HistogramGeometry::new(
            self.kind,
            self.x_min,
            self.x_max,
            self.bins.len(),
            self.discrete_min_bin_id,
        )
    }

    /// Continuous lookup and edges; discrete accumulators never use it.
    pub(crate) fn continuous_binning(&self) -> ContinuousBinning {
        ContinuousBinning::new(self.x_min, self.x_max, self.bins.len())
            .including_upper_edge(self.include_upper_edge)
    }

    pub(crate) fn snapshot_bins(
        &self,
    ) -> impl ExactSizeIterator<Item = HistogramBinSnapshotView<'_>> {
        let geometry = self.geometry().expect("validated histogram geometry");
        let sample_count = self.total_sample_count();
        let display_indices =
            (self.kind == HistogramSnapshotKind::Discrete).then(|| self.discrete_display_indices());
        (0..self.bins.len()).map(move |display_index| {
            let index = display_indices
                .as_ref()
                .map_or(display_index, |indices| indices[display_index]);
            self.project_bin(geometry, sample_count, HistogramBinPosition::InRange(index))
        })
    }

    pub(crate) fn snapshot_bin(
        &self,
        position: HistogramBinPosition,
    ) -> HistogramBinSnapshotView<'_> {
        let geometry = self.geometry().expect("validated histogram geometry");
        self.project_bin(geometry, self.total_sample_count(), position)
    }

    #[inline]
    fn project_bin(
        &self,
        geometry: HistogramGeometry,
        sample_count: usize,
        position: HistogramBinPosition,
    ) -> HistogramBinSnapshotView<'_> {
        let (bin, label) = match position {
            HistogramBinPosition::Underflow => (&self.underflow_bin, None),
            HistogramBinPosition::Overflow => (&self.overflow_bin, None),
            HistogramBinPosition::InRange(index) => (
                &self.bins[index],
                if self.kind == HistogramSnapshotKind::Discrete {
                    self.bin_labels.get(index).and_then(Option::as_deref)
                } else {
                    None
                },
            ),
        };
        HistogramBinSnapshotView::new(bin, sample_count, geometry.bin(position), label)
    }

    /// Inspect the positive-weight median, including pending draws, without
    /// allocating a snapshot. Discrete histograms and zero positive weight return
    /// `None`; flows retain their existing median-position interpretation.
    ///
    /// ```
    /// use feynkit_observables::{ContinuousHistogramConfig, HistogramAccumulatorState, HistogramMedianPosition};
    /// let mut histogram = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
    ///     title: "x".into(), x_max: 2.0, n_bins: 2, ..Default::default()
    /// })?;
    /// histogram.fill_continuous_sample(&[(1.5, 1.0)])?;
    /// assert_eq!(histogram.approximate_weighted_median_position(),
    ///     Some(HistogramMedianPosition::InRange(1.5)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn approximate_weighted_median_position(&self) -> Option<HistogramMedianPosition> {
        if self.kind != HistogramSnapshotKind::Continuous {
            return None;
        }
        match HistogramMedianPosition::locate(
            self.bins
                .iter()
                .map(ObservableBinAccumulator::total_sum_weights),
            self.underflow_bin.total_sum_weights(),
            self.overflow_bin.total_sum_weights(),
        )? {
            HistogramBinPosition::Underflow => Some(HistogramMedianPosition::Underflow),
            HistogramBinPosition::Overflow => Some(HistogramMedianPosition::Overflow),
            HistogramBinPosition::InRange(index) => {
                let binning = self.continuous_binning();
                Some(HistogramMedianPosition::InRange(
                    0.5 * (binning.edge(index) + binning.edge(index + 1)),
                ))
            }
        }
    }

    /// Number of draws including pending additions, without flushing or allocating.
    ///
    /// ```
    /// use feynkit_observables::{ContinuousHistogramConfig, HistogramAccumulatorState};
    /// let mut histogram = HistogramAccumulatorState::continuous(ContinuousHistogramConfig::default())?;
    /// histogram.fill_continuous_sample(&[])?;
    /// assert_eq!(histogram.total_sample_count(), 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn total_sample_count(&self) -> usize {
        self.sample_count + self.new_sample_count
    }
    /// Configure cross-bin moment recording before the first sample.
    ///
    /// ```
    /// use feynkit_observables::{ContinuousHistogramConfig, CovarianceMode, HistogramAccumulatorState};
    /// let mut histogram = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
    ///     title: "x".into(), x_max: 2.0, n_bins: 2, ..Default::default()
    /// })?;
    /// histogram.configure_statistics(CovarianceMode::Full)?;
    /// histogram.fill_continuous_sample(&[(0.5, 1.0), (1.5, -1.0)])?;
    /// histogram.fill_continuous_sample(&[])?;
    /// assert_eq!(histogram.snapshot().covariance(0, 1)?, -0.25);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Rejects changes after sampling or an unrepresentable recording layout.
    pub fn configure_statistics(&mut self, mode: CovarianceMode) -> Result<()> {
        if self.sample_count + self.new_sample_count != 0 {
            return Err(ObservableError::IncompatibleState(
                "configure statistics before accumulating samples".into(),
            ));
        }
        HistogramCorrelations::validate_storage(self.bins.len(), mode)?;
        let estimator = self.correlations.estimator;
        self.correlations = HistogramCorrelations::new(self.bins.len(), mode);
        self.correlations.estimator = estimator;
        Ok(())
    }
    /// Create a validated uniform histogram; see [`ContinuousHistogramConfig`].
    ///
    /// # Errors
    /// Rejects non-finite or reversed bounds, zero bins and unrepresentable storage.
    pub fn continuous(config: ContinuousHistogramConfig) -> Result<Self> {
        Self::new_continuous(config, true)
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "categorical constructor retains its established explicit metadata arguments"
    )]
    /// Create a categorical histogram with consecutive identifiers.
    /// Empty labels become one missing label per bin.
    ///
    /// ```
    /// use feynkit_observables::{DiscreteBinOrdering, HistogramAccumulatorState, ObservablePhase};
    /// let histogram = HistogramAccumulatorState::discrete("channel".into(), "AL".into(),
    ///     ObservablePhase::Real, 1, 3, DiscreteBinOrdering::AscendingBinId, false, vec![])?;
    /// assert_eq!(histogram.bin_labels(), &[None, None, None]);
    /// # Ok::<(), feynkit_observables::ObservableError>(())
    /// ```
    ///
    /// # Errors
    /// Rejects reversed/unrepresentable ranges, incorrect labels and allocation failure.
    pub fn discrete(
        title: String,
        type_description: String,
        phase: ObservablePhase,
        min_bin_id: isize,
        max_bin_id: isize,
        ordering: DiscreteBinOrdering,
        log_y_axis: bool,
        bin_labels: Vec<Option<String>>,
    ) -> Result<Self> {
        Self::new_discrete(
            title,
            type_description,
            phase,
            ObservableValueTransform::Identity,
            min_bin_id,
            max_bin_id,
            ordering,
            log_y_axis,
            bin_labels,
        )
    }

    pub(crate) fn new_continuous(
        config: ContinuousHistogramConfig,
        supports_misbinning_mitigation: bool,
    ) -> Result<Self> {
        let ContinuousHistogramConfig {
            title,
            type_description,
            phase,
            value_transform,
            x_min,
            x_max,
            include_upper_edge,
            log_x_axis,
            log_y_axis,
            n_bins,
        } = config;
        HistogramGeometry::new(
            HistogramSnapshotKind::Continuous,
            x_min,
            x_max,
            n_bins,
            None,
        )?;
        let mut bins = Vec::new();
        bins.try_reserve_exact(n_bins).map_err(|error| {
            ObservableError::InvalidDefinition(format!("cannot allocate histogram bins: {error}"))
        })?;
        bins.resize(n_bins, ObservableBinAccumulator::default());
        Ok(Self {
            kind: HistogramSnapshotKind::Continuous,
            correlations: HistogramCorrelations::new(n_bins, CovarianceMode::None),
            title,
            type_description,
            phase,
            value_transform,
            supports_misbinning_mitigation,
            x_min,
            x_max,
            include_upper_edge,
            sample_count: 0,
            new_sample_count: 0,
            log_x_axis,
            log_y_axis,
            discrete_min_bin_id: None,
            discrete_ordering: None,
            bin_labels: Vec::new(),
            bins,
            underflow_bin: ObservableBinAccumulator::default(),
            overflow_bin: ObservableBinAccumulator::default(),
            statistics: ObservableHistogramStatistics::default(),
        })
    }

    #[allow(
        clippy::too_many_arguments,
        reason = "categorical constructor retains its established explicit metadata arguments"
    )]
    pub(crate) fn new_discrete(
        title: String,
        type_description: String,
        phase: ObservablePhase,
        value_transform: ObservableValueTransform,
        min_bin_id: isize,
        max_bin_id: isize,
        ordering: DiscreteBinOrdering,
        log_y_axis: bool,
        mut bin_labels: Vec<Option<String>>,
    ) -> Result<Self> {
        let n_bins = binning::discrete_bin_count(min_bin_id, max_bin_id)?;
        if bin_labels.is_empty() {
            bin_labels.try_reserve_exact(n_bins).map_err(|error| {
                ObservableError::InvalidDefinition(format!(
                    "cannot allocate histogram labels: {error}"
                ))
            })?;
            bin_labels.resize(n_bins, None);
        } else if bin_labels.len() != n_bins {
            return Err(ObservableError::InvalidDefinition(
                "discrete label count must match bin count".into(),
            ));
        }
        let mut bins = Vec::new();
        bins.try_reserve_exact(n_bins).map_err(|error| {
            ObservableError::InvalidDefinition(format!("cannot allocate histogram bins: {error}"))
        })?;
        bins.resize(n_bins, ObservableBinAccumulator::default());
        Ok(Self {
            kind: HistogramSnapshotKind::Discrete,
            correlations: HistogramCorrelations::new(n_bins, CovarianceMode::None),
            title,
            type_description,
            phase,
            value_transform,
            supports_misbinning_mitigation: false,
            x_min: min_bin_id as f64,
            x_max: max_bin_id as f64 + 1.0,
            include_upper_edge: false,
            sample_count: 0,
            new_sample_count: 0,
            log_x_axis: false,
            log_y_axis,
            discrete_min_bin_id: Some(min_bin_id),
            discrete_ordering: Some(ordering),
            bin_labels,
            bins,
            underflow_bin: ObservableBinAccumulator::default(),
            overflow_bin: ObservableBinAccumulator::default(),
            statistics: ObservableHistogramStatistics::default(),
        })
    }

    pub(crate) fn discrete_display_indices(&self) -> Vec<usize> {
        let mut indices: Vec<_> = (0..self.bins.len()).collect();
        let ordering = self
            .discrete_ordering
            .expect("discrete histogram missing ordering");
        let sample_count = self.sample_count + self.new_sample_count;
        indices.sort_by(|lhs, rhs| {
            let lhs_bin = &self.bins[*lhs];
            let rhs_bin = &self.bins[*rhs];
            let base = match ordering {
                DiscreteBinOrdering::AscendingBinId => Ordering::Equal,
                DiscreteBinOrdering::ValueDescending => rhs_bin
                    .average(sample_count)
                    .partial_cmp(&lhs_bin.average(sample_count))
                    .unwrap_or(Ordering::Equal),
                DiscreteBinOrdering::AbsValueDescending => rhs_bin
                    .average(sample_count)
                    .abs()
                    .partial_cmp(&lhs_bin.average(sample_count).abs())
                    .unwrap_or(Ordering::Equal),
            };
            if base == Ordering::Equal {
                lhs.cmp(rhs)
            } else {
                base
            }
        });
        indices
    }

    /// Materialize committed and pending statistics without draining either.
    /// Scalar centered moments include all implicit zero draws in the population;
    /// cross-bin centered moments retain their jointly observed draw counts.
    ///
    /// ```
    /// use feynkit_observables::{ContinuousHistogramConfig, HistogramAccumulatorState};
    /// let mut histogram = HistogramAccumulatorState::continuous(ContinuousHistogramConfig::default())?;
    /// histogram.fill_continuous_sample(&[(0.5, 2.0)])?;
    /// histogram.fill_continuous_sample(&[])?;
    /// let snapshot = histogram.snapshot();
    /// assert_eq!(snapshot.bins[0].average(snapshot.sample_count), 1.0);
    /// assert_eq!(snapshot.variance(0)?, 1.0);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn snapshot(&self) -> HistogramSnapshot {
        let sample_count = self.total_sample_count();
        let bins: Vec<HistogramBinSnapshot> = self
            .snapshot_bins()
            .map(HistogramBinSnapshotView::into_owned)
            .collect();
        let statistics = HistogramStatisticsSnapshot::new(
            bins.iter().map(|bin| bin.entry_count),
            self.statistics.total(),
        );
        let (x_min, x_max) = self
            .geometry()
            .expect("validated histogram geometry")
            .continuous_bounds();

        HistogramSnapshot {
            correlations: self.correlations.snapshot(sample_count),
            kind: self.kind,
            title: self.title.clone(),
            type_description: self.type_description.clone(),
            phase: self.phase,
            value_transform: self.value_transform,
            supports_misbinning_mitigation: self.supports_misbinning_mitigation,
            x_min,
            x_max,
            include_upper_edge: self.include_upper_edge,
            sample_count,
            log_x_axis: self.log_x_axis,
            log_y_axis: self.log_y_axis,
            discrete_min_bin_id: self.discrete_min_bin_id,
            discrete_ordering: self.discrete_ordering,
            bins,
            underflow_bin: self
                .snapshot_bin(HistogramBinPosition::Underflow)
                .into_owned(),
            overflow_bin: self
                .snapshot_bin(HistogramBinPosition::Overflow)
                .into_owned(),
            statistics,
        }
    }

    /// Pool all committed and pending independent draws without changing the source.
    /// This is raw population pooling, not addition of independently normalized
    /// estimates. See [`Self::drain_from`] for explicit source consumption.
    ///
    /// # Errors
    /// Rejects incompatible layouts, count overflow and invalid moments without
    /// changing either population.
    pub fn merge_in_place(&mut self, other: &HistogramAccumulatorState) -> Result<()> {
        self.validate_accumulator_merge(other)?;
        self.merge_accumulator_prevalidated(other);
        Ok(())
    }

    /// Transfer all committed and pending draws, clearing the source only after
    /// successful preflight. Both layouts and their storage allocations are retained.
    ///
    /// ```
    /// use feynkit_observables::{ContinuousHistogramConfig, HistogramAccumulatorState};
    /// let mut source = HistogramAccumulatorState::continuous(ContinuousHistogramConfig::default())?;
    /// source.fill_continuous_sample(&[(0.5, 2.0)])?;
    /// let mut target = HistogramAccumulatorState::continuous(ContinuousHistogramConfig::default())?;
    /// target.drain_from(&mut source)?;
    /// assert_eq!(target.total_sample_count(), 1);
    /// assert_eq!(source.total_sample_count(), 0);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Reports the same failures as [`Self::merge_in_place`], preserving both inputs.
    pub fn drain_from(&mut self, source: &mut HistogramAccumulatorState) -> Result<()> {
        self.merge_in_place(source)?;
        source.sample_count = 0;
        source.new_sample_count = 0;
        source.correlations.clear();
        for bin in source
            .bins
            .iter_mut()
            .chain([&mut source.underflow_bin, &mut source.overflow_bin])
        {
            *bin = ObservableBinAccumulator::default();
        }
        source.statistics = ObservableHistogramStatistics::default();
        Ok(())
    }

    /// Produce an owned pooled population, preserving both inputs.
    /// See [`HistogramSnapshot::merge`] for snapshot-based pooling.
    ///
    /// # Errors
    /// Propagates layout, counter and moment failures from [`Self::merge_in_place`].
    pub fn merged_with(&self, other: &HistogramAccumulatorState) -> Result<Self> {
        let mut merged = self.clone();
        merged.merge_in_place(other)?;
        Ok(merged)
    }

    pub(crate) fn update_result(&mut self) {
        self.correlations.commit();
        self.sample_count += self.new_sample_count;
        self.new_sample_count = 0;
        for bin in &mut self.bins {
            bin.update_iter();
        }
        self.underflow_bin.update_iter();
        self.overflow_bin.update_iter();
        self.statistics.update_iter();
    }

    /// Commit pending sums/counters without changing represented draws.
    /// See [`Self::snapshot`] for pending-inclusive publication.
    pub fn update_results(&mut self) {
        self.update_result();
    }

    pub(crate) fn from_snapshot(snapshot: &HistogramSnapshot) -> Self {
        let mut bins = snapshot.bins.clone();
        if snapshot.kind == HistogramSnapshotKind::Discrete {
            bins.sort_by_key(|bin| bin.bin_id.unwrap_or_default());
        }
        let discrete_min_bin_id = if snapshot.kind == HistogramSnapshotKind::Discrete {
            Some(
                bins.first()
                    .and_then(|bin| bin.bin_id)
                    .or(snapshot.discrete_min_bin_id)
                    .unwrap_or(0),
            )
        } else {
            None
        };
        let x_min = snapshot
            .x_min
            .unwrap_or_else(|| discrete_min_bin_id.unwrap_or_default() as f64);
        let x_max = snapshot.x_max.unwrap_or_else(|| {
            bins.last().and_then(|bin| bin.bin_id).unwrap_or_default() as f64 + 1.0
        });
        Self {
            kind: snapshot.kind,
            correlations: snapshot.correlations.clone(),
            title: snapshot.title.clone(),
            type_description: snapshot.type_description.clone(),
            phase: snapshot.phase,
            value_transform: snapshot.value_transform,
            supports_misbinning_mitigation: snapshot.supports_misbinning_mitigation,
            x_min,
            x_max,
            include_upper_edge: snapshot.include_upper_edge,
            sample_count: snapshot.sample_count,
            new_sample_count: 0,
            log_x_axis: snapshot.log_x_axis,
            log_y_axis: snapshot.log_y_axis,
            discrete_min_bin_id,
            discrete_ordering: snapshot.discrete_ordering,
            bin_labels: if snapshot.kind == HistogramSnapshotKind::Discrete
                || bins.iter().any(|bin| bin.label.is_some())
            {
                bins.iter().map(|bin| bin.label.clone()).collect()
            } else {
                Vec::new()
            },
            bins: bins
                .iter()
                .map(ObservableBinAccumulator::from_snapshot)
                .collect(),
            underflow_bin: ObservableBinAccumulator::from_snapshot(&snapshot.underflow_bin),
            overflow_bin: ObservableBinAccumulator::from_snapshot(&snapshot.overflow_bin),
            statistics: ObservableHistogramStatistics {
                nan_value_count: snapshot.statistics.nan_value_count,
                mitigated_cluster_count: snapshot.statistics.mitigated_cluster_count,
                new_nan_value_count: 0,
                new_mitigated_cluster_count: 0,
            },
        }
    }

    /// Return a derived analysis snapshot; see [`HistogramSnapshot::rebin`].
    ///
    /// # Errors
    /// Propagates invalid-factor and missing-statistics errors from snapshot rebinning.
    pub fn rebin(&self, contiguous_bins: usize) -> Result<HistogramSnapshot> {
        self.snapshot().rebin(contiguous_bins)
    }

    /// Scale committed and pending weights atomically; see [`HistogramSnapshot::rescale`].
    ///
    /// # Errors
    /// Rejects, without mutation, non-finite factors, non-finite scaled moments and joint
    /// moments that the scaled bins cannot support; see [`HistogramSnapshot::rescale`].
    pub fn rescale(&mut self, factor: f64) -> Result<()> {
        self.validate_raw_moments()?;
        if !factor.is_finite() {
            return Err(ObservableError::InvalidMoments);
        }
        let sample_count = self.total_sample_count();
        self.validate_accumulator_rescale(factor)?;
        let resolution = self.correlations.resolution(sample_count).rescaled(factor);
        for bin in self
            .bins
            .iter()
            .chain([&self.underflow_bin, &self.overflow_bin])
        {
            let committed_sum = bin.sum_weights * factor;
            let pending_sum = bin.new_sum_weights * factor;
            let (committed_square, pending_square) = bin.rescaled_squares(factor, sample_count)?;
            if !committed_sum.is_finite()
                || !pending_sum.is_finite()
                || !committed_square.is_finite()
                || !pending_square.is_finite()
            {
                return Err(ObservableError::InvalidMoments);
            }
            bin.centered
                .padded_rescaled(factor, sample_count)?
                .validate_raw_with(
                    committed_sum + pending_sum,
                    committed_square + pending_square,
                    sample_count,
                    resolution,
                )?;
        }
        self.correlations.rescale(factor, sample_count);
        for bin in &mut self.bins {
            bin.rescale(factor, sample_count);
        }
        self.underflow_bin.rescale(factor, sample_count);
        self.overflow_bin.rescale(factor, sample_count);
        Ok(())
    }

    /// Return an independently owned scaled receiver; see [`Self::rescale`].
    ///
    /// # Errors
    /// Propagates validation and numerical failures from [`Self::rescale`].
    pub fn rescaled(&self, factor: f64) -> Result<Self> {
        let mut scaled = self.clone();
        scaled.rescale(factor)?;
        Ok(scaled)
    }

    /// Select the discrete snapshot display ordering; see [`Self::discrete`].
    ///
    /// # Errors
    /// Rejects continuous histograms.
    pub fn change_bin_ordering(&mut self, ordering: DiscreteBinOrdering) -> Result<()> {
        if self.kind != HistogramSnapshotKind::Discrete {
            return Err(ObservableError::InvalidDefinition(format!(
                "Cannot change bin ordering on continuous histogram '{}'",
                self.title
            )));
        }
        self.discrete_ordering = Some(ordering);
        Ok(())
    }

    /// Copy with another discrete snapshot ordering; see [`Self::discrete`].
    ///
    /// # Errors
    /// Rejects continuous histograms.
    pub fn changed_bin_ordering(&self, ordering: DiscreteBinOrdering) -> Result<Self> {
        let mut reordered = self.clone();
        reordered.change_bin_ordering(ordering)?;
        Ok(reordered)
    }

    pub(crate) fn ensure_compatible(&self, other: &HistogramAccumulatorState) -> Result<()> {
        if !self.correlations.compatible(&other.correlations)
            || self.title != other.title
            || self.type_description != other.type_description
            || self.phase != other.phase
            || self.value_transform != other.value_transform
            || self.supports_misbinning_mitigation != other.supports_misbinning_mitigation
            || self.kind != other.kind
            || self.x_min != other.x_min
            || self.x_max != other.x_max
            || self.include_upper_edge != other.include_upper_edge
            || self.log_x_axis != other.log_x_axis
            || self.log_y_axis != other.log_y_axis
            || self.discrete_min_bin_id != other.discrete_min_bin_id
            || self.bin_labels != other.bin_labels
            || self.bins.len() != other.bins.len()
        {
            return Err(ObservableError::IncompatibleState(format!(
                "Cannot merge incompatible histogram accumulators '{}'",
                self.title
            )));
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
/// Named independent-draw receivers sharing an optional compiled definition.
/// See [`ObservableBundleDefinition::accumulator`] for construction.
pub struct ObservableAccumulatorBundle {
    pub definition: Option<ObservableBundleDefinition>,
    pub histograms: BTreeMap<String, HistogramAccumulatorState>,
}

impl ObservableAccumulatorBundle {
    /// Commit all pending sums; see [`Self::snapshot_bundle`] for non-draining output.
    pub fn update_results(&mut self) {
        for histogram in self.histograms.values_mut() {
            histogram.update_result();
        }
    }

    /// Materialize all histograms; see [`Self::snapshot_view`] for borrowed publication.
    pub fn snapshot_bundle(&self) -> ObservableSnapshotBundle {
        ObservableSnapshotBundle {
            definition: self.definition.clone(),
            histograms: self
                .histograms
                .iter()
                .map(|(name, histogram)| (name.clone(), histogram.snapshot()))
                .collect(),
        }
    }
}

#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq, JsonSchema)]
#[serde(deny_unknown_fields)]
/// Named complete snapshots for analysis and validated checkpoint restoration.
///
/// ```
/// use feynkit_observables::ObservableBundleDefinition;
/// let receiver = ObservableBundleDefinition::default().accumulator();
/// let snapshot = receiver.snapshot_bundle();
/// snapshot.validate()?;
/// let restored = snapshot.into_accumulator_bundle()?;
/// assert_eq!(restored.snapshot_bundle(), receiver.snapshot_bundle());
/// # Ok::<(), feynkit_observables::ObservableError>(())
/// ```
pub struct ObservableSnapshotBundle {
    pub definition: Option<ObservableBundleDefinition>,
    pub histograms: BTreeMap<String, HistogramSnapshot>,
}

impl ObservableSnapshotBundle {
    /// Validate all histogram geometry and raw statistics before consuming transport.
    /// See [`Self::from_json_file`] for the file-ingress counterpart.
    ///
    /// # Errors
    /// Rejects malformed histograms or a definition that does not match their names/layouts.
    pub fn validate(&self) -> Result<()> {
        for (name, histogram) in &self.histograms {
            histogram
                .validate()
                .map_err(|error| error.in_histogram(name))?;
        }
        if let Some(definition) = &self.definition
            && (definition
                .compiled
                .histograms
                .keys()
                .ne(self.histograms.keys())
                || self.histograms.iter().any(|(name, histogram)| {
                    !histogram.correlations.rebinned
                        && !definition.compiled.histograms[name]
                            .histogram
                            .matches_snapshot(histogram)
                }))
        {
            return Err(ObservableError::IncompatibleDefinition);
        }
        Ok(())
    }

    /// Validate and write JSON, explicitly flushing the buffered file.
    /// See the type-level example for snapshot creation.
    ///
    /// # Errors
    /// Returns invalid-layout/statistics, encoding, file and final flush errors.
    pub fn to_json_file<P: AsRef<Path>>(&self, path: P) -> Result<()> {
        self.validate()?;
        let mut writer = BufWriter::new(File::create(path.as_ref())?);
        serde_json::to_writer_pretty(&mut writer, self)?;
        writer.flush()?;
        Ok(())
    }

    /// Read JSON and validate every histogram before exposing it to callers.
    /// See the type-level example for restoration after ingress.
    ///
    /// # Errors
    /// Returns file, decoding, layout and moment-validation errors.
    pub fn from_json_file<P: AsRef<Path>>(path: P) -> Result<Self> {
        let reader = BufReader::new(File::open(path.as_ref())?);
        let snapshot: Self = serde_json::from_reader(reader)?;
        snapshot.validate()?;
        Ok(snapshot)
    }

    /// Validate and export all histograms in HwU format; see the type-level example.
    ///
    /// # Errors
    /// Returns malformed-snapshot, creation, write and final flush errors.
    pub fn write_hwu_file<P: AsRef<Path>>(&self, path: P) -> Result<()> {
        self.validate()?;
        let mut writer = BufWriter::new(File::create(path.as_ref())?);
        for histogram in self.histograms.values() {
            histogram.write_hwu_block(&mut writer)?;
        }
        writer.flush()?;
        Ok(())
    }

    /// Restore raw unrebinned statistics; see the type-level example.
    ///
    /// # Errors
    /// Rejects malformed statistics, derived snapshots and mismatched definitions.
    pub fn into_accumulator_bundle(self) -> Result<ObservableAccumulatorBundle> {
        self.validate()?;
        let bundle = ObservableAccumulatorBundle {
            definition: self.definition,
            histograms: self
                .histograms
                .into_iter()
                .map(|(name, histogram)| Ok((name, histogram.into_accumulator_state()?)))
                .collect::<Result<_>>()?,
        };
        if let Some(definition) = &bundle.definition {
            if definition
                .compiled
                .histograms
                .keys()
                .ne(bundle.histograms.keys())
            {
                return Err(ObservableError::IncompatibleDefinition);
            }
            for (name, histogram) in &bundle.histograms {
                if !definition.compiled.histograms[name]
                    .histogram
                    .matches(histogram)
                {
                    return Err(ObservableError::IncompatibleDefinition);
                }
            }
        }
        Ok(bundle)
    }

    /// Pool independent draws atomically across all named histograms.
    /// See [`HistogramSnapshot::merge`] for the single-histogram operation.
    ///
    /// # Errors
    /// Rejects mismatched definitions/layouts, counter overflow and invalid moments.
    pub fn merge_in_place(&mut self, other: &ObservableSnapshotBundle) -> Result<()> {
        if self.definition != other.definition {
            return Err(ObservableError::IncompatibleDefinition);
        }
        if !self.histograms.keys().eq(other.histograms.keys()) {
            return Err(ObservableError::IncompatibleState(
                "Cannot merge observable snapshots with different histogram names".to_string(),
            ));
        }
        for (name, histogram) in &self.histograms {
            if !histogram.has_compatible_layout(&other.histograms[name]) {
                return Err(ObservableError::IncompatibleState(format!(
                    "incompatible histogram layout for '{name}'"
                )));
            }
            histogram
                .validate_raw_merge(&other.histograms[name])
                .map_err(|error| error.in_histogram(name))?;
        }
        for (name, other_histogram) in &other.histograms {
            let histogram = self
                .histograms
                .get_mut(name)
                .expect("preflight validates all histogram names");
            histogram.merge_prevalidated(other_histogram);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use bincode::config;
    use bincode::serde as bincode_serde;
    use serde_json::Value;
    use std::env;
    use std::fs;
    use std::process;

    fn continuous() -> HistogramAccumulatorState {
        HistogramAccumulatorState::continuous(ContinuousHistogramConfig::default()).unwrap()
    }

    #[test]
    fn owned_and_borrowed_uniform_geometry_include_flows_and_pending_draws() {
        for bins in [1, 3] {
            let mut histogram = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
                x_min: -1.0,
                x_max: 1.0,
                n_bins: bins,
                ..ContinuousHistogramConfig::default()
            })
            .unwrap();
            histogram
                .configure_statistics(CovarianceMode::Full)
                .unwrap();
            for stage in 0..3 {
                if stage > 0 {
                    histogram
                        .fill_continuous_sample(&[(-2.0, 2.0), (0.0, -1.0), (1.0, 3.0)])
                        .unwrap();
                }
                let before = bincode_serde::encode_to_vec(&histogram, config::standard()).unwrap();
                let snapshot = histogram.snapshot();
                assert_eq!(snapshot.sample_count, stage);
                assert_eq!(snapshot.underflow_bin.x_min, None);
                assert_eq!(snapshot.underflow_bin.x_max, Some(-1.0));
                assert_eq!(snapshot.overflow_bin.x_min, Some(1.0));
                assert_eq!(snapshot.overflow_bin.x_max, None);
                assert_eq!(snapshot.bins.first().unwrap().x_min, Some(-1.0));
                assert_eq!(snapshot.bins.last().unwrap().x_max, Some(1.0));
                snapshot.validate().unwrap();
                assert_eq!(
                    serde_json::to_vec_pretty(&snapshot).unwrap(),
                    serde_json::to_vec_pretty(&histogram.snapshot_view()).unwrap()
                );
                assert_eq!(
                    bincode_serde::encode_to_vec(&snapshot, config::standard()).unwrap(),
                    bincode_serde::encode_to_vec(histogram.snapshot_view(), config::standard())
                        .unwrap()
                );
                assert_eq!(
                    before,
                    bincode_serde::encode_to_vec(&histogram, config::standard()).unwrap()
                );
                if stage == 1 {
                    histogram.update_results();
                }
            }
        }
    }

    #[test]
    fn raw_restore_rejects_relabelled_bins_and_flows_but_analysis_keeps_nonuniform_rebins() {
        let histogram = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
            x_max: 2.0,
            n_bins: 2,
            ..ContinuousHistogramConfig::default()
        })
        .unwrap();
        let original = histogram.snapshot();
        let mut changed = original.clone();
        changed.bins[0].x_max = Some(0.5);
        changed.bins[1].x_min = Some(0.5);
        assert!(changed.validate().is_err());
        assert!(changed.into_accumulator_state().is_err());
        for underflow in [false, true] {
            let mut changed = original.clone();
            if underflow {
                changed.underflow_bin.x_max = None;
            } else {
                changed.overflow_bin.x_min = Some(1.0);
            }
            assert!(changed.validate().is_err());
            assert!(changed.into_accumulator_state().is_err());
        }
        let mut source = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
            x_max: 4.0,
            n_bins: 4,
            ..ContinuousHistogramConfig::default()
        })
        .unwrap();
        source.configure_statistics(CovarianceMode::Full).unwrap();
        let derived = source.snapshot().rebin_at(&[0, 1, 4]).unwrap();
        assert_eq!(derived.bins[0].x_max, Some(1.0));
        assert_eq!(derived.bins[1].x_min, Some(1.0));
        assert_eq!(derived.bins[1].x_max, Some(4.0));
        derived.validate().unwrap();
        assert!(matches!(
            derived.into_accumulator_state(),
            Err(ObservableError::DerivedObservable)
        ));
    }

    fn discrete() -> HistogramAccumulatorState {
        HistogramAccumulatorState::discrete(
            "category".into(),
            "AL".into(),
            ObservablePhase::Real,
            0,
            1,
            DiscreteBinOrdering::AscendingBinId,
            false,
            vec![],
        )
        .unwrap()
    }

    #[test]
    fn continuous_configuration_rejects_invalid_geometry() {
        for config in [
            ContinuousHistogramConfig {
                n_bins: 0,
                ..Default::default()
            },
            ContinuousHistogramConfig {
                n_bins: usize::MAX,
                ..Default::default()
            },
            ContinuousHistogramConfig {
                x_min: f64::NAN,
                ..Default::default()
            },
            ContinuousHistogramConfig {
                x_max: f64::INFINITY,
                ..Default::default()
            },
            ContinuousHistogramConfig {
                x_min: 1.0,
                ..Default::default()
            },
        ] {
            assert!(HistogramAccumulatorState::continuous(config).is_err());
        }
    }

    #[test]
    fn unlabeled_discrete_receivers_support_repeated_merges() {
        let mut receiver = discrete();
        let mut source = discrete();
        receiver.fill_discrete_sample(&[(0, 1.0)]).unwrap();
        for _ in 0..2 {
            source.fill_discrete_sample(&[(1, 2.0)]).unwrap();
            receiver.drain_from(&mut source).unwrap();
            assert_eq!(source.total_sample_count(), 0);
        }
        assert_eq!(receiver.total_sample_count(), 3);
        assert_eq!(receiver.bin_labels(), &[None, None]);
        assert_eq!(receiver.bins()[1].total_sum_weights(), 4.0);
    }

    #[test]
    fn malformed_discrete_snapshot_is_rejected_at_file_and_export_boundaries() {
        let mut snapshot = discrete().snapshot();
        snapshot.bins[0].bin_id = None;
        assert!(snapshot.write_hwu_block(&mut Vec::new()).is_err());
        let bundle = ObservableSnapshotBundle {
            definition: None,
            histograms: BTreeMap::from([("category".into(), snapshot)]),
        };
        let path = env::temp_dir().join(format!("feynkit-invalid-bin-{}.json", process::id()));
        fs::write(&path, serde_json::to_vec(&bundle).unwrap()).unwrap();
        let loaded = ObservableSnapshotBundle::from_json_file(&path);
        fs::remove_file(path).unwrap();
        assert!(loaded.is_err());
    }

    #[test]
    fn accumulator_deserialization_rejects_missing_discrete_ordering() {
        let mut wire = serde_json::to_value(discrete()).unwrap();
        wire["discrete_ordering"] = Value::Null;
        assert!(serde_json::from_value::<HistogramAccumulatorState>(wire).is_err());
    }

    #[test]
    fn bundle_merge_layout_rejection_is_atomic() {
        let mut histogram = continuous();
        histogram.fill_continuous_sample(&[(0.5, 1.0)]).unwrap();
        let mut receiver = ObservableSnapshotBundle {
            definition: None,
            histograms: BTreeMap::from([
                ("first".into(), histogram.snapshot()),
                ("second".into(), histogram.snapshot()),
            ]),
        };
        let before = receiver.clone();
        let mut source = before.clone();
        source.histograms.get_mut("second").unwrap().title = "different".into();
        assert!(receiver.merge_in_place(&source).is_err());
        assert_eq!(receiver, before);
    }

    #[test]
    fn scaling_preserves_zero_and_small_representable_second_moments() {
        let zero = continuous().rescaled(1e200).unwrap().snapshot();
        assert_eq!(zero.bins[0].sum_weights_squared, 0.0);
        zero.validate().unwrap();
        let mut histogram = continuous();
        histogram.fill_continuous_sample(&[(0.5, 1e150)]).unwrap();
        let scaled = histogram.rescaled(1e-200).unwrap().snapshot();
        assert!((scaled.bins[0].sum_weights_squared / 1e-100 - 1.0).abs() < 1e-14);
        scaled.validate().unwrap();
    }

    #[test]
    fn invalid_scaling_preserves_receiver_and_snapshot() {
        let mut histogram = continuous();
        histogram
            .configure_statistics(CovarianceMode::Full)
            .unwrap();
        histogram.fill_continuous_sample(&[(0.5, 1.0)]).unwrap();
        histogram.update_results();
        histogram.fill_continuous_sample(&[(0.5, 2.0)]).unwrap();
        let before = serde_json::to_vec(&histogram).unwrap();
        let mut snapshot = histogram.snapshot();
        let snapshot_before = snapshot.clone();
        for factor in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 1e200] {
            assert!(matches!(
                histogram.rescale(factor),
                Err(ObservableError::InvalidMoments)
            ));
            assert_eq!(serde_json::to_vec(&histogram).unwrap(), before);
            assert!(matches!(
                snapshot.rescale(factor),
                Err(ObservableError::InvalidMoments)
            ));
            assert_eq!(snapshot, snapshot_before);
            assert!(histogram.rescaled(factor).is_err());
            assert!(snapshot.rescaled(factor).is_err());
        }
        assert_eq!(histogram.snapshot(), snapshot_before);
        histogram.rescale(-2.0).unwrap();
        histogram.snapshot().validate().unwrap();
    }

    #[test]
    fn published_centered_scalars_include_implicit_zeros_without_mutating_receiver() {
        for mode in [
            CovarianceMode::None,
            CovarianceMode::Full,
            CovarianceMode::Banded {
                max_bin_distance: 1,
            },
            CovarianceMode::Dyadic,
        ] {
            let mut histogram = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
                x_max: 4.0,
                n_bins: 4,
                ..Default::default()
            })
            .unwrap();
            histogram.configure_statistics(mode).unwrap();
            histogram
                .fill_continuous_sample(&[(0.5, 2.0), (1.5, 3.0)])
                .unwrap();
            for _ in 0..3 {
                histogram.fill_continuous_sample(&[]).unwrap();
            }
            for commit_pending in [false, true] {
                if commit_pending {
                    histogram.update_results();
                }
                let before = serde_json::to_vec(&histogram).unwrap();
                let snapshot = histogram.snapshot();
                snapshot.validate().unwrap();
                for bin in snapshot
                    .bins
                    .iter()
                    .chain([&snapshot.underflow_bin, &snapshot.overflow_bin])
                {
                    assert_eq!(bin.centered.count(), 4);
                }
                assert_eq!(snapshot.correlations.in_range_total.centered.count(), 4);
                assert_eq!(
                    snapshot.correlations.including_flows_total.centered.count(),
                    4
                );
                for aggregate in &snapshot.correlations.aggregates {
                    assert_eq!(aggregate.moment.centered.count(), 4);
                }
                for (published, source) in snapshot
                    .correlations
                    .rows
                    .iter()
                    .flatten()
                    .zip(histogram.correlations.rows.iter().flatten())
                {
                    assert_eq!(published.centered, source.centered);
                }
                assert_eq!(
                    serde_json::to_vec(&snapshot).unwrap(),
                    serde_json::to_vec(&histogram.snapshot_view()).unwrap()
                );
                assert_eq!(serde_json::to_vec(&histogram).unwrap(), before);
                if mode == CovarianceMode::Full {
                    assert_eq!(snapshot.covariance(0, 1).unwrap(), 0.375);
                }
            }
        }
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn json_file_export_propagates_final_flush_failure() {
        let histogram = continuous().snapshot();
        assert!(matches!(
            histogram.to_json_file("/dev/full"),
            Err(ObservableError::Io(_))
        ));
        let bundle = ObservableSnapshotBundle {
            definition: None,
            histograms: BTreeMap::from([("histogram".into(), histogram)]),
        };
        assert!(matches!(
            bundle.to_json_file("/dev/full"),
            Err(ObservableError::Io(_))
        ));
    }
}
