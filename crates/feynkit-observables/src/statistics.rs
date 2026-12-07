//! Sparse raw statistical state, snapshot transport, and reconstruction.

use crate::binning;
use crate::binning::HistogramBinPosition;
use crate::correlations::{HistogramCorrelations, Moment};
use crate::{
    CovarianceMode, DiscreteBinOrdering, LocalSmoothing, ObservableAccumulationError,
    ObservableBundleDefinition, ObservableError, ObservablePhase, ObservableValueTransform, Result,
};
use bincode_trait_derive::{Decode, Encode};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufReader, BufWriter, Result as IoResult, Write};
use std::path::Path;
use std::result::Result as StdResult;

#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq)]
pub struct ObservableBinAccumulator {
    pub sum_weights: f64,
    pub(crate) new_sum_weights: f64,
    pub sum_weights_squared: f64,
    pub(crate) new_sum_weights_squared: f64,
    pub entry_count: usize,
    pub(crate) new_entry_count: usize,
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

    /// Entries including pending draws; see [`Self::total_sum_weights`].
    pub fn total_entry_count(&self) -> usize {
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
        self.new_entry_count = 0;
        self.new_mitigated_fill_count = 0;
    }

    pub(crate) fn rescale(&mut self, factor: f64) {
        self.sum_weights *= factor;
        self.new_sum_weights *= factor;
        self.sum_weights_squared *= factor * factor;
        self.new_sum_weights_squared *= factor * factor;
    }

    pub(crate) fn from_snapshot(snapshot: &HistogramBinSnapshot) -> Self {
        Self {
            sum_weights: snapshot.sum_weights,
            new_sum_weights: 0.0,
            sum_weights_squared: snapshot.sum_weights_squared,
            new_sum_weights_squared: 0.0,
            entry_count: snapshot.entry_count,
            new_entry_count: 0,
            mitigated_fill_count: snapshot.mitigated_fill_count,
            new_mitigated_fill_count: 0,
        }
    }
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct ObservableHistogramStatistics {
    pub in_range_entry_count: usize,
    pub nan_value_count: usize,
    pub mitigated_pair_count: usize,
    pub(crate) new_in_range_entry_count: usize,
    pub(crate) new_nan_value_count: usize,
    pub(crate) new_mitigated_pair_count: usize,
}

impl ObservableHistogramStatistics {
    pub(crate) fn update_iter(&mut self) {
        self.in_range_entry_count += self.new_in_range_entry_count;
        self.nan_value_count += self.new_nan_value_count;
        self.mitigated_pair_count += self.new_mitigated_pair_count;

        self.new_in_range_entry_count = 0;
        self.new_nan_value_count = 0;
        self.new_mitigated_pair_count = 0;
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, JsonSchema)]
pub struct HistogramBinSnapshot {
    pub x_min: Option<f64>,
    pub x_max: Option<f64>,
    pub bin_id: Option<isize>,
    pub label: Option<String>,
    pub entry_count: usize,
    pub sum_weights: f64,
    pub sum_weights_squared: f64,
    pub mitigated_fill_count: usize,
}

impl HistogramBinSnapshot {
    pub fn average(&self, sample_count: usize) -> f64 {
        if sample_count == 0 {
            0.0
        } else {
            self.sum_weights / sample_count as f64
        }
    }

    pub fn error(&self, sample_count: usize) -> f64 {
        Moment::variance(self.sum_weights, self.sum_weights_squared, sample_count)
            .map(f64::sqrt)
            .unwrap_or(f64::NAN)
    }

    pub(crate) fn merge_in_place(&mut self, other: &HistogramBinSnapshot) {
        self.entry_count += other.entry_count;
        self.sum_weights += other.sum_weights;
        self.sum_weights_squared += other.sum_weights_squared;
        self.mitigated_fill_count += other.mitigated_fill_count;
    }

    pub(crate) fn rescale_in_place(&mut self, factor: f64) {
        self.sum_weights *= factor;
        self.sum_weights_squared *= factor * factor;
    }
}

#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq, JsonSchema)]
pub struct HistogramStatisticsSnapshot {
    pub in_range_entry_count: usize,
    pub nan_value_count: usize,
    pub mitigated_pair_count: usize,
}

#[derive(
    Debug, Clone, Copy, Default, Serialize, Deserialize, Encode, Decode, PartialEq, Eq, JsonSchema,
)]
#[serde(rename_all = "snake_case")]
pub enum HistogramSnapshotKind {
    #[default]
    Continuous,
    Discrete,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, JsonSchema)]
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
    /// Whether the observable supports paired fills that mitigate boundary misbinning.
    pub supports_misbinning_mitigation: bool,
    /// Lower bound of a continuous histogram, or `None` for a discrete histogram.
    pub x_min: Option<f64>,
    /// Upper bound of a continuous histogram, or `None` for a discrete histogram.
    pub x_max: Option<f64>,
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
    pub fn to_json_file<P: AsRef<Path>>(&self, path: P) -> Result<()> {
        let writer = BufWriter::new(File::create(path.as_ref())?);
        serde_json::to_writer_pretty(writer, self)?;
        Ok(())
    }

    pub fn from_json_file<P: AsRef<Path>>(path: P) -> Result<Self> {
        let reader = BufReader::new(File::open(path.as_ref())?);
        Ok(serde_json::from_reader(reader)?)
    }

    pub(crate) fn write_hwu_block<W: Write>(&self, writer: &mut W) -> IoResult<()> {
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

        for bin in &self.bins {
            let (x_min, x_max) = match self.kind {
                HistogramSnapshotKind::Continuous => (
                    bin.x_min.unwrap_or(self.x_min.unwrap_or_default()),
                    bin.x_max.unwrap_or(self.x_max.unwrap_or_default()),
                ),
                HistogramSnapshotKind::Discrete => {
                    let bin_id = bin.bin_id.expect("discrete histogram bin missing bin id");
                    (bin_id as f64, (bin_id + 1) as f64)
                }
            };
            writeln!(
                writer,
                "  {:.8e}   {:.8e}   {:.8e}   {:.8e}",
                x_min,
                x_max,
                bin.average(self.sample_count),
                bin.error(self.sample_count),
            )?;
        }

        writeln!(writer, "<\\histogram>")?;
        Ok(())
    }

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

    pub fn merge_in_place(&mut self, other: &HistogramSnapshot) -> Result<()> {
        self.validate_raw_merge(other)?;
        if !self.has_compatible_layout(other) {
            return Err(ObservableError::IncompatibleState(format!(
                "Cannot merge incompatible histogram snapshots '{}'",
                self.title
            )));
        }

        self.sample_count += other.sample_count;
        self.correlations.merge(&other.correlations);
        if self.kind == HistogramSnapshotKind::Continuous {
            for (bin, other_bin) in self.bins.iter_mut().zip(other.bins.iter()) {
                bin.merge_in_place(other_bin);
            }
        } else {
            let other_by_id = other
                .bins
                .iter()
                .filter_map(|bin| bin.bin_id.map(|bin_id| (bin_id, bin)))
                .collect::<BTreeMap<_, _>>();
            for bin in &mut self.bins {
                let bin_id = bin.bin_id.ok_or_else(|| {
                    ObservableError::IncompatibleState(format!(
                        "Discrete histogram snapshot '{}' contains a bin without bin_id",
                        self.title
                    ))
                })?;
                let other_bin = other_by_id.get(&bin_id).ok_or_else(|| {
                    ObservableError::IncompatibleState(format!(
                        "Cannot merge discrete histogram snapshot '{}' because bin_id {} is missing",
                        self.title,
                        bin_id
                    ))
                })?;
                bin.merge_in_place(other_bin);
            }
        }
        self.underflow_bin.merge_in_place(&other.underflow_bin);
        self.overflow_bin.merge_in_place(&other.overflow_bin);
        self.statistics.in_range_entry_count += other.statistics.in_range_entry_count;
        self.statistics.nan_value_count += other.statistics.nan_value_count;
        self.statistics.mitigated_pair_count += other.statistics.mitigated_pair_count;
        Ok(())
    }

    pub fn rescale(&mut self, factor: f64) {
        self.correlations.rescale(factor);
        for bin in &mut self.bins {
            bin.rescale_in_place(factor);
        }
        self.underflow_bin.rescale_in_place(factor);
        self.overflow_bin.rescale_in_place(factor);
    }

    pub fn rescaled(&self, factor: f64) -> Self {
        let mut scaled = self.clone();
        scaled.rescale(factor);
        scaled
    }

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
        if self.correlations.rebinned {
            return Err(ObservableError::DerivedObservable);
        }
        self.correlations
            .validate_original_layout(self.bins.len())?;
        Ok(HistogramAccumulatorState::from_snapshot(&self))
    }
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct HistogramAccumulatorState {
    pub(crate) correlations: HistogramCorrelations,
    /// Determines whether bins represent continuous ranges or discrete identifiers.
    pub kind: HistogramSnapshotKind,
    /// Human-readable histogram title used by snapshots and exported output.
    pub title: String,
    /// HwU `TYPE@` description retained in generated snapshots.
    pub type_description: String,
    /// Real or imaginary component of the complex event weight accumulated in this histogram.
    pub phase: ObservablePhase,
    /// Transformation applied to observable coordinates before continuous binning.
    pub value_transform: ObservableValueTransform,
    /// Whether the observable supports paired fills that mitigate boundary misbinning.
    pub supports_misbinning_mitigation: bool,
    /// Lower continuous bound, or the smallest discrete bin identifier as an `f64`.
    pub x_min: f64,
    /// Upper continuous bound, or one past the largest discrete bin identifier as an `f64`.
    pub x_max: f64,
    /// Number of committed statistically independent Monte Carlo samples.
    pub sample_count: usize,
    pub(crate) new_sample_count: usize,
    /// Whether compatible renderers should display the horizontal axis logarithmically.
    pub log_x_axis: bool,
    /// Whether compatible renderers should display the vertical axis logarithmically.
    pub log_y_axis: bool,
    /// Smallest discrete bin identifier, or `None` for a continuous histogram.
    pub discrete_min_bin_id: Option<isize>,
    /// Display ordering for discrete bins, or `None` for a continuous histogram.
    pub discrete_ordering: Option<DiscreteBinOrdering>,
    /// Optional labels indexed by bin offset, primarily used by discrete histograms.
    pub bin_labels: Vec<Option<String>>,
    /// Per-bin raw-stat accumulators in continuous or ascending discrete-bin order.
    pub bins: Vec<ObservableBinAccumulator>,
    /// Raw-stat accumulator for entries below the configured histogram range.
    pub underflow_bin: ObservableBinAccumulator,
    /// Raw-stat accumulator for entries above the configured histogram range.
    pub overflow_bin: ObservableBinAccumulator,
    /// Histogram-wide entry, non-finite-value, and mitigation counters.
    pub statistics: ObservableHistogramStatistics,
}

impl HistogramAccumulatorState {
    /// Inspect the positive-weight median, including pending draws, without
    /// allocating a snapshot. Discrete histograms and zero positive weight return
    /// `None`; flows retain their existing median-position interpretation.
    ///
    /// ```
    /// use feynkit_observables::{HistogramAccumulatorState, HistogramMedianPosition,
    ///     ObservablePhase, ObservableValueTransform};
    /// let mut histogram = HistogramAccumulatorState::continuous("x".into(), "AL".into(),
    ///     ObservablePhase::Real, ObservableValueTransform::Identity, 0.0, 2.0, false, false, 2);
    /// histogram.fill_continuous_sample(&[(1.5, 1.0)])?;
    /// assert_eq!(histogram.approximate_weighted_median_position(),
    ///     Some(HistogramMedianPosition::InRange(1.5)));
    /// # Ok::<(), feynkit_observables::ObservableAccumulationError>(())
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
                let min =
                    (self.x_max - self.x_min) * index as f64 / self.bins.len() as f64 + self.x_min;
                let max = (self.x_max - self.x_min) * (index + 1) as f64 / self.bins.len() as f64
                    + self.x_min;
                Some(HistogramMedianPosition::InRange(0.5 * (min + max)))
            }
        }
    }

    /// Number of draws including pending additions, without flushing or allocating.
    ///
    /// ```
    /// use feynkit_observables::{HistogramAccumulatorState, ObservablePhase, ObservableValueTransform};
    /// let mut histogram = HistogramAccumulatorState::continuous("x".into(), "AL".into(),
    ///     ObservablePhase::Real, ObservableValueTransform::Identity, 0.0, 1.0, false, false, 1);
    /// histogram.fill_continuous_sample(&[])?;
    /// assert_eq!(histogram.total_sample_count(), 1);
    /// # Ok::<(), feynkit_observables::ObservableAccumulationError>(())
    /// ```
    pub fn total_sample_count(&self) -> usize {
        self.sample_count + self.new_sample_count
    }
    /// Configure optional cross moments and smoothing before the first sample.
    ///
    /// ```
    /// use feynkit_observables::{CovarianceMode, HistogramAccumulatorState, ObservablePhase, ObservableValueTransform};
    /// let mut histogram = HistogramAccumulatorState::continuous(
    ///     "x".into(), "AL".into(), ObservablePhase::Real,
    ///     ObservableValueTransform::Identity, 0.0, 2.0, false, false, 2);
    /// histogram.configure_statistics(CovarianceMode::Full, None)?;
    /// histogram.fill_continuous_sample(&[(0.5, 1.0), (1.5, -1.0)])?;
    /// histogram.fill_continuous_sample(&[])?;
    /// assert_eq!(histogram.snapshot().covariance(0, 1)?, -0.25);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Rejects changes after sampling and invalid or discrete smoothing.
    pub fn configure_statistics(
        &mut self,
        mode: CovarianceMode,
        smoothing: Option<LocalSmoothing>,
    ) -> Result<()> {
        if self.sample_count + self.new_sample_count != 0 {
            return Err(ObservableError::IncompatibleState(
                "configure statistics before accumulating samples".into(),
            ));
        }
        self.correlations
            .configure(self.bins.len(), self.kind, mode, smoothing, None)
    }
    #[allow(clippy::too_many_arguments)]
    pub fn continuous(
        title: String,
        type_description: String,
        phase: ObservablePhase,
        value_transform: ObservableValueTransform,
        x_min: f64,
        x_max: f64,
        log_x_axis: bool,
        log_y_axis: bool,
        n_bins: usize,
    ) -> Self {
        Self::new_continuous(
            title,
            type_description,
            phase,
            value_transform,
            true,
            x_min,
            x_max,
            log_x_axis,
            log_y_axis,
            n_bins,
        )
    }

    #[allow(clippy::too_many_arguments)]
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

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn new_continuous(
        title: String,
        type_description: String,
        phase: ObservablePhase,
        value_transform: ObservableValueTransform,
        supports_misbinning_mitigation: bool,
        x_min: f64,
        x_max: f64,
        log_x_axis: bool,
        log_y_axis: bool,
        n_bins: usize,
    ) -> Self {
        Self {
            kind: HistogramSnapshotKind::Continuous,
            correlations: HistogramCorrelations::new(n_bins, CovarianceMode::None),
            title,
            type_description,
            phase,
            value_transform,
            supports_misbinning_mitigation,
            x_min,
            x_max,
            sample_count: 0,
            new_sample_count: 0,
            log_x_axis,
            log_y_axis,
            discrete_min_bin_id: None,
            discrete_ordering: None,
            bin_labels: Vec::new(),
            bins: vec![ObservableBinAccumulator::default(); n_bins],
            underflow_bin: ObservableBinAccumulator::default(),
            overflow_bin: ObservableBinAccumulator::default(),
            statistics: ObservableHistogramStatistics::default(),
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn new_discrete(
        title: String,
        type_description: String,
        phase: ObservablePhase,
        value_transform: ObservableValueTransform,
        min_bin_id: isize,
        max_bin_id: isize,
        ordering: DiscreteBinOrdering,
        log_y_axis: bool,
        bin_labels: Vec<Option<String>>,
    ) -> Result<Self> {
        if max_bin_id < min_bin_id {
            return Err(ObservableError::InvalidDefinition(format!(
                "invalid discrete histogram range: max_bin_id ({max_bin_id}) must be >= min_bin_id ({min_bin_id})"
            )));
        }
        let n_bins = max_bin_id.saturating_sub(min_bin_id) as usize + 1;
        Ok(Self {
            kind: HistogramSnapshotKind::Discrete,
            correlations: HistogramCorrelations::new(n_bins, CovarianceMode::None),
            title,
            type_description,
            phase,
            value_transform,
            supports_misbinning_mitigation: false,
            x_min: min_bin_id as f64,
            x_max: (max_bin_id + 1) as f64,
            sample_count: 0,
            new_sample_count: 0,
            log_x_axis: false,
            log_y_axis,
            discrete_min_bin_id: Some(min_bin_id),
            discrete_ordering: Some(ordering),
            bin_labels,
            bins: vec![ObservableBinAccumulator::default(); n_bins],
            underflow_bin: ObservableBinAccumulator::default(),
            overflow_bin: ObservableBinAccumulator::default(),
            statistics: ObservableHistogramStatistics::default(),
        })
    }

    pub(crate) fn cleared_clone(&self) -> Self {
        let mut cleared = match self.kind {
            HistogramSnapshotKind::Continuous => Self::new_continuous(
                self.title.clone(),
                self.type_description.clone(),
                self.phase,
                self.value_transform,
                self.supports_misbinning_mitigation,
                self.x_min,
                self.x_max,
                self.log_x_axis,
                self.log_y_axis,
                self.bins.len(),
            ),
            HistogramSnapshotKind::Discrete => Self::new_discrete(
                self.title.clone(),
                self.type_description.clone(),
                self.phase,
                self.value_transform,
                self.discrete_min_bin_id
                    .expect("discrete histogram missing min bin id"),
                self.discrete_min_bin_id
                    .expect("discrete histogram missing min bin id")
                    + self.bins.len() as isize
                    - 1,
                self.discrete_ordering
                    .expect("discrete histogram missing ordering"),
                self.log_y_axis,
                self.bin_labels.clone(),
            )
            .expect("cleared_clone should preserve a valid discrete histogram range"),
        };
        cleared.correlations = self.correlations.clone();
        cleared.correlations.clear();
        cleared
    }

    pub(crate) fn discrete_bin_id(&self, index: usize) -> isize {
        self.discrete_min_bin_id
            .expect("discrete histogram missing min bin id")
            + index as isize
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
                self.discrete_bin_id(*lhs).cmp(&self.discrete_bin_id(*rhs))
            } else {
                base
            }
        });
        indices
    }

    pub fn snapshot(&self) -> HistogramSnapshot {
        let bins = match self.kind {
            HistogramSnapshotKind::Continuous => self
                .bins
                .iter()
                .enumerate()
                .map(|(index, bin)| {
                    let x_min = (self.x_max - self.x_min) * index as f64 / self.bins.len() as f64
                        + self.x_min;
                    let x_max = (self.x_max - self.x_min) * (index + 1) as f64
                        / self.bins.len() as f64
                        + self.x_min;
                    HistogramBinSnapshot {
                        x_min: Some(x_min),
                        x_max: Some(x_max),
                        bin_id: None,
                        label: None,
                        entry_count: bin.total_entry_count(),
                        sum_weights: bin.total_sum_weights(),
                        sum_weights_squared: bin.total_sum_weights_squared(),
                        mitigated_fill_count: bin.total_mitigated_fill_count(),
                    }
                })
                .collect(),
            HistogramSnapshotKind::Discrete => self
                .discrete_display_indices()
                .into_iter()
                .map(|index| {
                    let bin = &self.bins[index];
                    HistogramBinSnapshot {
                        x_min: None,
                        x_max: None,
                        bin_id: Some(self.discrete_bin_id(index)),
                        label: self.bin_labels.get(index).cloned().flatten(),
                        entry_count: bin.total_entry_count(),
                        sum_weights: bin.total_sum_weights(),
                        sum_weights_squared: bin.total_sum_weights_squared(),
                        mitigated_fill_count: bin.total_mitigated_fill_count(),
                    }
                })
                .collect(),
        };

        HistogramSnapshot {
            correlations: self.correlations.snapshot(),
            kind: self.kind,
            title: self.title.clone(),
            type_description: self.type_description.clone(),
            phase: self.phase,
            value_transform: self.value_transform,
            supports_misbinning_mitigation: self.supports_misbinning_mitigation,
            x_min: (self.kind == HistogramSnapshotKind::Continuous).then_some(self.x_min),
            x_max: (self.kind == HistogramSnapshotKind::Continuous).then_some(self.x_max),
            sample_count: self.sample_count + self.new_sample_count,
            log_x_axis: self.log_x_axis,
            log_y_axis: self.log_y_axis,
            discrete_min_bin_id: self.discrete_min_bin_id,
            discrete_ordering: self.discrete_ordering,
            bins,
            underflow_bin: HistogramBinSnapshot {
                x_min: None,
                x_max: (self.kind == HistogramSnapshotKind::Continuous).then_some(self.x_min),
                bin_id: None,
                label: None,
                entry_count: self.underflow_bin.total_entry_count(),
                sum_weights: self.underflow_bin.total_sum_weights(),
                sum_weights_squared: self.underflow_bin.total_sum_weights_squared(),
                mitigated_fill_count: self.underflow_bin.total_mitigated_fill_count(),
            },
            overflow_bin: HistogramBinSnapshot {
                x_min: (self.kind == HistogramSnapshotKind::Continuous).then_some(self.x_max),
                x_max: None,
                bin_id: None,
                label: None,
                entry_count: self.overflow_bin.total_entry_count(),
                sum_weights: self.overflow_bin.total_sum_weights(),
                sum_weights_squared: self.overflow_bin.total_sum_weights_squared(),
                mitigated_fill_count: self.overflow_bin.total_mitigated_fill_count(),
            },
            statistics: HistogramStatisticsSnapshot {
                in_range_entry_count: self.statistics.in_range_entry_count
                    + self.statistics.new_in_range_entry_count,
                nan_value_count: self.statistics.nan_value_count
                    + self.statistics.new_nan_value_count,
                mitigated_pair_count: self.statistics.mitigated_pair_count
                    + self.statistics.new_mitigated_pair_count,
            },
        }
    }

    pub fn merge_in_place(
        &mut self,
        other: &mut HistogramAccumulatorState,
    ) -> StdResult<(), ObservableAccumulationError> {
        self.ensure_compatible(other)?;
        let mut merged = self.snapshot();
        merged.merge_in_place(&other.snapshot())?;
        *self = merged.into_accumulator_state()?;
        *other = other.cleared_clone();
        Ok(())
    }

    pub fn merged_with(
        &self,
        other: &HistogramAccumulatorState,
    ) -> StdResult<Self, ObservableAccumulationError> {
        let mut merged = self.clone();
        let mut other_clone = other.clone();
        merged.merge_in_place(&mut other_clone)?;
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
            let min = discrete_min_bin_id.unwrap_or_default();
            (min + bins.len() as isize) as f64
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
                in_range_entry_count: snapshot.statistics.in_range_entry_count,
                nan_value_count: snapshot.statistics.nan_value_count,
                mitigated_pair_count: snapshot.statistics.mitigated_pair_count,
                new_in_range_entry_count: 0,
                new_nan_value_count: 0,
                new_mitigated_pair_count: 0,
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

    pub fn rescale(&mut self, factor: f64) {
        self.correlations.rescale(factor);
        for bin in &mut self.bins {
            bin.rescale(factor);
        }
        self.underflow_bin.rescale(factor);
        self.overflow_bin.rescale(factor);
    }

    pub fn rescaled(&self, factor: f64) -> Self {
        let mut scaled = self.clone();
        scaled.rescale(factor);
        scaled
    }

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
pub struct ObservableAccumulatorBundle {
    pub definition: Option<ObservableBundleDefinition>,
    pub histograms: BTreeMap<String, HistogramAccumulatorState>,
}

impl ObservableAccumulatorBundle {
    pub fn update_results(&mut self) {
        for histogram in self.histograms.values_mut() {
            histogram.update_result();
        }
    }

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
pub struct ObservableSnapshotBundle {
    pub definition: Option<ObservableBundleDefinition>,
    pub histograms: BTreeMap<String, HistogramSnapshot>,
}

impl ObservableSnapshotBundle {
    pub fn to_json_file<P: AsRef<Path>>(&self, path: P) -> Result<()> {
        let writer = BufWriter::new(File::create(path.as_ref())?);
        serde_json::to_writer_pretty(writer, self)?;
        Ok(())
    }

    pub fn from_json_file<P: AsRef<Path>>(path: P) -> Result<Self> {
        let reader = BufReader::new(File::open(path.as_ref())?);
        Ok(serde_json::from_reader(reader)?)
    }

    pub fn write_hwu_file<P: AsRef<Path>>(&self, path: P) -> Result<()> {
        let mut writer = BufWriter::new(File::create(path.as_ref())?);
        for histogram in self.histograms.values() {
            histogram.write_hwu_block(&mut writer)?;
        }
        writer.flush()?;
        Ok(())
    }

    pub fn into_accumulator_bundle(self) -> Result<ObservableAccumulatorBundle> {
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
            histogram.validate_raw_merge(&other.histograms[name])?;
        }
        for (name, other_histogram) in other.histograms.iter() {
            let histogram = self.histograms.get_mut(name).ok_or_else(|| {
                ObservableError::IncompatibleState(format!(
                    "Cannot merge unknown histogram snapshot '{}'",
                    name
                ))
            })?;
            histogram.merge_in_place(other_histogram)?;
        }
        Ok(())
    }
}
