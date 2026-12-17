//! Checked raw population operations. Removing draws is not negative weighting.

use crate::binning::HistogramBinPosition;
use crate::correlations::{CenteredMoment, CovarianceMatrixSum, Moment, Resolution};
use crate::statistics::weighted_count_is_consistent;
use crate::{
    CovarianceMode, HistogramAccumulatorState, HistogramBinSnapshot, HistogramDelta,
    HistogramSnapshot, HistogramSnapshotKind, HistogramStatisticsSnapshot, MomentLocation,
    ObservableAccumulatorBundle, ObservableBatchDelta, ObservableBinAccumulator,
    ObservableBundleDefinition, ObservableError, ObservableSnapshotBundle, Result,
};
use std::collections::BTreeMap;
use std::ops::Range;

#[derive(Debug, Clone, Copy)]
struct BinTotals {
    sum: f64,
    square: f64,
    centered: CenteredMoment,
    entries: usize,
    mitigated: usize,
    weighted: f64,
}

impl From<&ObservableBinAccumulator> for BinTotals {
    fn from(bin: &ObservableBinAccumulator) -> Self {
        Self {
            sum: bin.total_sum_weights(),
            square: bin.total_sum_weights_squared(),
            centered: bin.centered,
            entries: bin.total_entry_count(),
            mitigated: bin.total_mitigated_fill_count(),
            weighted: bin.total_weighted_count(),
        }
    }
}
impl From<&HistogramBinSnapshot> for BinTotals {
    fn from(bin: &HistogramBinSnapshot) -> Self {
        Self {
            sum: bin.sum_weights,
            square: bin.sum_weights_squared,
            centered: bin.centered,
            entries: bin.entry_count,
            mitigated: bin.mitigated_fill_count,
            weighted: bin.weighted_count,
        }
    }
}

impl BinTotals {
    fn add(self, other: Self, left_samples: usize, right_samples: usize) -> Result<Self> {
        Ok(Self {
            sum: Arithmetic::sum(self.sum, other.sum)?,
            square: Arithmetic::sum(self.square, other.square)?,
            centered: self
                .centered
                .padded(left_samples)?
                .merged(other.centered.padded(right_samples)?)?,
            entries: self
                .entries
                .checked_add(other.entries)
                .ok_or(ObservableError::InvalidCount)?,
            mitigated: self
                .mitigated
                .checked_add(other.mitigated)
                .ok_or(ObservableError::InvalidCount)?,
            weighted: Arithmetic::sum(self.weighted, other.weighted)?,
        })
    }

    /// Residual of removing `other`, validated by the caller; see
    /// [`HistogramAccumulatorState::prepared_removal`].
    fn remove(self, other: Self, total_samples: usize, removed_samples: usize) -> Result<Self> {
        let entries = self
            .entries
            .checked_sub(other.entries)
            .ok_or(ObservableError::InvalidCount)?;
        let mitigated = self
            .mitigated
            .checked_sub(other.mitigated)
            .ok_or(ObservableError::InvalidCount)?;
        let weighted = Arithmetic::remove_weighted_count(
            self.weighted,
            other.weighted,
            self.entries,
            entries,
        )?;
        let total = self.centered.padded(total_samples)?;
        let removed = other.centered.padded(removed_samples)?;
        // Every fill counts an entry, so a bin without remaining entries holds only zero
        // draws. Restore that exact state rather than a cancelled residual.
        Ok(if entries == 0 {
            Arithmetic::require_cancelled(self.sum, other.sum, total_samples)?;
            Arithmetic::require_cancelled(self.square, other.square, total_samples)?;
            Self {
                sum: 0.0,
                square: 0.0,
                centered: total.removed_leaving_zeros(removed)?,
                entries,
                mitigated,
                weighted,
            }
        } else {
            Self {
                sum: Arithmetic::sum(self.sum, -other.sum)?,
                square: Arithmetic::subtract_nonnegative(self.square, other.square)?,
                centered: total.removed_scalar(removed)?,
                entries,
                mitigated,
                weighted,
            }
        })
    }

    fn validate(self, samples: usize, resolution: Resolution) -> Result<()> {
        if !self.sum.is_finite()
            || !self.square.is_finite()
            || self.square < 0.0
            || self.mitigated > self.entries
            || !weighted_count_is_consistent(self.weighted, self.entries)
            || (self.entries == 0
                && (self.sum != 0.0 || self.square != 0.0 || !self.centered.holds_only_zeros()))
        {
            return Err(ObservableError::InvalidMoments);
        }
        if samples == 0
            && (self.sum != 0.0
                || self.square != 0.0
                || self.entries != 0
                || self.mitigated != 0
                || self.weighted != 0.0)
        {
            return Err(ObservableError::RebuildRequired);
        }
        self.centered
            .validate_raw_with(self.sum, self.square, samples, resolution)?;
        Ok(())
    }

    fn store(self, bin: &mut ObservableBinAccumulator) {
        *bin = ObservableBinAccumulator {
            sum_weights: self.sum,
            sum_weights_squared: self.square,
            centered: self.centered,
            entry_count: self.entries,
            mitigated_fill_count: self.mitigated,
            weighted_count: self.weighted,
            ..ObservableBinAccumulator::default()
        };
    }
}

struct Arithmetic;
impl Arithmetic {
    fn sum(left: f64, right: f64) -> Result<f64> {
        let result = left + right;
        if !left.is_finite() || !right.is_finite() || !result.is_finite() {
            return Err(ObservableError::InvalidMoments);
        }
        Ok(result)
    }
    fn subtract_nonnegative(left: f64, right: f64) -> Result<f64> {
        let result = Self::sum(left, -right)?;
        let tolerance = 32.0 * f64::EPSILON * left.abs().max(right.abs());
        if left < 0.0 || right < 0.0 || result < -tolerance {
            return Err(ObservableError::RebuildRequired);
        }
        Ok(result.max(0.0))
    }

    /// Require two sums of the same `samples` draws to agree to their accumulated rounding,
    /// because removing them leaves exactly zero.
    fn require_cancelled(left: f64, right: f64, samples: usize) -> Result<()> {
        let residual = Self::sum(left, -right)?;
        let tolerance = 64.0 * f64::EPSILON * samples.max(1) as f64 * left.abs().max(right.abs());
        if residual.abs() > tolerance {
            return Err(ObservableError::RebuildRequired);
        }
        Ok(())
    }

    /// Remove a share sum of `entries` fills, leaving `remaining` fills. Unlike sums, a
    /// difference of rounded share sums can leave the exact bounds `[0, remaining]` of
    /// [`weighted_count_is_consistent`]. A residual within the rounding of `entries`
    /// summed shares is clamped into them, so no remaining fill means exactly zero.
    fn remove_weighted_count(
        left: f64,
        right: f64,
        entries: usize,
        remaining: usize,
    ) -> Result<f64> {
        let residual = Self::sum(left, -right)?;
        let tolerance = 64.0 * f64::EPSILON * entries.max(1) as f64 * left.abs().max(right.abs());
        let remaining = remaining as f64;
        if residual < -tolerance || residual > remaining + tolerance {
            return Err(ObservableError::RebuildRequired);
        }
        Ok(residual.clamp(0.0, remaining))
    }

    /// Remove a scalar sum over bins. Without remaining entries in those bins every
    /// remaining draw contributes zero, so the remainder is restored exactly.
    fn remove_scalar_moment(
        left: Moment,
        right: Moment,
        left_samples: usize,
        right_samples: usize,
        remaining_entries: usize,
    ) -> Result<Moment> {
        let total = left.centered.padded(left_samples)?;
        let removed = right.centered.padded(right_samples)?;
        if remaining_entries == 0 {
            Self::require_cancelled(left.total(), right.total(), left_samples)?;
            return Ok(Moment::with_centered(
                0.0,
                total.removed_leaving_zeros(removed)?,
            ));
        }
        Ok(Moment::with_centered(
            Self::subtract_nonnegative(left.total(), right.total())?,
            total.removed_scalar(removed)?,
        ))
    }

    /// Remove the joint draws of a bin pair. Without remaining joint draws the pair has
    /// no product left, so the row is restored exactly rather than as a cancelled residual.
    fn remove_joint_moment(left: Moment, right: Moment) -> Result<Moment> {
        let value = left.removed_joint(right)?;
        if value.centered.count() > 0 {
            return Ok(value);
        }
        Self::require_cancelled(left.total(), right.total(), left.centered.count())?;
        Ok(Moment::default())
    }
}

#[derive(Debug, Clone, Copy)]
enum Source<'source> {
    Accumulator(&'source ObservableAccumulatorBundle),
    Snapshot(&'source ObservableSnapshotBundle),
}

#[derive(Clone, Copy)]
enum HistogramSource<'source> {
    Accumulator(&'source HistogramAccumulatorState),
    Snapshot(&'source HistogramSnapshot),
}

impl<'source> Source<'source> {
    fn definition(self) -> Option<&'source ObservableBundleDefinition> {
        match self {
            Self::Accumulator(source) => source.definition.as_ref(),
            Self::Snapshot(source) => source.definition.as_ref(),
        }
    }
    fn len(self) -> usize {
        match self {
            Self::Accumulator(source) => source.histograms.len(),
            Self::Snapshot(source) => source.histograms.len(),
        }
    }
    fn histogram(self, name: &str) -> Option<HistogramSource<'source>> {
        match self {
            Self::Accumulator(source) => source
                .histograms
                .get(name)
                .map(HistogramSource::Accumulator),
            Self::Snapshot(source) => source.histograms.get(name).map(HistogramSource::Snapshot),
        }
    }
}

impl<'source> HistogramSource<'source> {
    fn samples(self) -> usize {
        match self {
            Self::Accumulator(source) => source.total_sample_count(),
            Self::Snapshot(source) => source.sample_count,
        }
    }
    /// Validation floor of this histogram; see [`Resolution`].
    fn resolution(self) -> Resolution {
        let correlations = match self {
            Self::Accumulator(source) => &source.correlations,
            Self::Snapshot(source) => &source.correlations,
        };
        correlations.resolution(self.samples())
    }
    fn bin(self, index: usize) -> BinTotals {
        match self {
            Self::Accumulator(source) => {
                if index < source.bins.len() {
                    (&source.bins[index]).into()
                } else if index == source.bins.len() {
                    (&source.underflow_bin).into()
                } else {
                    (&source.overflow_bin).into()
                }
            }
            Self::Snapshot(source) => {
                if index < source.bins.len() {
                    (&source.bins[index]).into()
                } else if index == source.bins.len() {
                    (&source.underflow_bin).into()
                } else {
                    (&source.overflow_bin).into()
                }
            }
        }
    }
    fn bins(self) -> impl Iterator<Item = (usize, BinTotals)> {
        let count = match self {
            Self::Accumulator(source) => source.bins.len(),
            Self::Snapshot(source) => source.bins.len(),
        };
        (0..count + 2).map(move |index| {
            let canonical = match self {
                Self::Snapshot(source)
                    if source.kind == HistogramSnapshotKind::Discrete && index < count =>
                {
                    usize::try_from(
                        source.bins[index]
                            .bin_id
                            .expect("validated discrete identifier")
                            - source.discrete_min_bin_id.expect("validated minimum"),
                    )
                    .expect("validated discrete offset")
                }
                _ => index,
            };
            (canonical, self.bin(index))
        })
    }
    fn compatible(self, target: &HistogramAccumulatorState) -> Result<()> {
        target
            .correlations
            .validate_original_layout(target.bins.len())?;
        match self {
            Self::Accumulator(source) => source
                .correlations
                .validate_original_layout(source.bins.len())?,
            Self::Snapshot(source) => source
                .correlations
                .validate_original_layout(source.bins.len())?,
        }
        match self {
            Self::Accumulator(source) => target.ensure_compatible(source),
            Self::Snapshot(source) => {
                let compatible = target.correlations.compatible(&source.correlations)
                    && target.kind == source.kind
                    && target.title == source.title
                    && target.type_description == source.type_description
                    && target.phase == source.phase
                    && target.value_transform == source.value_transform
                    && target.bins.len() == source.bins.len()
                    && target.discrete_min_bin_id == source.discrete_min_bin_id;
                if !compatible {
                    return Err(ObservableError::IncompatibleDefinition);
                }
                let geometry = target.geometry()?;
                if source.kind == HistogramSnapshotKind::Continuous {
                    for (index, bin) in source.bins.iter().enumerate() {
                        let expected = geometry.bin(HistogramBinPosition::InRange(index));
                        if bin.x_min != expected.x_min || bin.x_max != expected.x_max {
                            return Err(ObservableError::IncompatibleDefinition);
                        }
                    }
                } else {
                    let mut seen = vec![false; source.bins.len()];
                    for bin in &source.bins {
                        let index = bin
                            .bin_id
                            .and_then(|id| geometry.canonical_index(id))
                            .ok_or(ObservableError::IncompatibleDefinition)?;
                        let slot = seen
                            .get_mut(index.index())
                            .ok_or(ObservableError::IncompatibleDefinition)?;
                        if *slot {
                            return Err(ObservableError::IncompatibleDefinition);
                        }
                        *slot = true;
                    }
                }
                Ok(())
            }
        }
    }

    fn cross_moments(self) -> impl Iterator<Item = Moment> {
        let correlations = match self {
            Self::Accumulator(source) => &source.correlations,
            Self::Snapshot(source) => &source.correlations,
        };
        correlations.rows.iter().flatten().copied()
    }

    /// Locations of [`Self::scalar_moments`], in the same order.
    fn scalar_locations(self) -> impl Iterator<Item = MomentLocation> {
        let correlations = match self {
            Self::Accumulator(source) => &source.correlations,
            Self::Snapshot(source) => &source.correlations,
        };
        correlations
            .aggregates
            .iter()
            .map(|aggregate| MomentLocation::Aggregate {
                start: aggregate.start,
                end: aggregate.end,
            })
            .chain([
                MomentLocation::InRangeTotal,
                MomentLocation::IncludingFlowsTotal,
            ])
    }

    fn scalar_moments(self) -> impl Iterator<Item = Moment> {
        let correlations = match self {
            Self::Accumulator(source) => &source.correlations,
            Self::Snapshot(source) => &source.correlations,
        };
        correlations
            .aggregates
            .iter()
            .map(|aggregate| &aggregate.moment)
            .chain([
                &correlations.in_range_total,
                &correlations.including_flows_total,
            ])
            .copied()
    }
    fn counters(self) -> [usize; 3] {
        match self {
            Self::Accumulator(source) => [
                source.statistics.in_range_entry_count + source.statistics.new_in_range_entry_count,
                source.statistics.nan_value_count + source.statistics.new_nan_value_count,
                source.statistics.mitigated_cluster_count
                    + source.statistics.new_mitigated_cluster_count,
            ],
            Self::Snapshot(source) => [
                source.statistics.in_range_entry_count,
                source.statistics.nan_value_count,
                source.statistics.mitigated_cluster_count,
            ],
        }
    }

    fn ordered_snapshot_bins(self) -> Option<Vec<&'source HistogramBinSnapshot>> {
        match self {
            Self::Snapshot(source) if source.kind == HistogramSnapshotKind::Discrete => {
                let mut bins = source.bins.iter().collect::<Vec<_>>();
                bins.sort_by_key(|bin| bin.bin_id);
                Some(bins)
            }
            _ => None,
        }
    }

    fn centered_at(
        self,
        index: usize,
        ordered_bins: Option<&[&HistogramBinSnapshot]>,
    ) -> CenteredMoment {
        ordered_bins
            .and_then(|bins| bins.get(index))
            .map_or_else(|| self.bin(index).centered, |bin| bin.centered)
    }

    /// See [`crate::correlations::HistogramCorrelations::validate_rescale`].
    fn validate_rescale(self, factor: f64) -> Result<()> {
        let correlations = match self {
            Self::Accumulator(source) => &source.correlations,
            Self::Snapshot(source) => &source.correlations,
        };
        let ordered = self.ordered_snapshot_bins();
        correlations.validate_rescale(factor, self.samples(), |index| {
            self.centered_at(index, ordered.as_deref())
        })
    }

    fn validate_merged_moments(self, other: Self) -> Result<()> {
        let samples = self
            .samples()
            .checked_add(other.samples())
            .ok_or(ObservableError::InvalidCount)?;
        let resolution = self.resolution().max(other.resolution());
        let ordered_left = self.ordered_snapshot_bins();
        let ordered_right = other.ordered_snapshot_bins();
        let merged_bin = |index| {
            self.centered_at(index, ordered_left.as_deref())
                .padded(self.samples())?
                .merged(
                    other
                        .centered_at(index, ordered_right.as_deref())
                        .padded(other.samples())?,
                )
        };
        let correlations = match self {
            Self::Accumulator(source) => &source.correlations,
            Self::Snapshot(source) => &source.correlations,
        };
        let indexed = correlations
            .rows
            .iter()
            .enumerate()
            .flat_map(|(left, row)| {
                row.iter()
                    .enumerate()
                    .map(move |(offset, moment)| (left, left + offset + 1, moment))
            });
        for ((left, right, moment), incoming) in indexed.zip(other.cross_moments()) {
            let merged = moment.merged_joint(incoming)?;
            merged
                .centered
                .validate_product_with(merged.total(), merged.centered.count(), resolution)
                .and_then(|()| {
                    merged.centered.validate_marginals(
                        merged_bin(left)?,
                        merged_bin(right)?,
                        samples,
                        resolution,
                    )
                })
                .map_err(|error| error.at(MomentLocation::BinPair { left, right }))?;
        }
        for ((left, right), location) in self
            .scalar_moments()
            .zip(other.scalar_moments())
            .zip(self.scalar_locations())
        {
            let merged = left.merged(right, self.samples(), other.samples())?;
            merged
                .centered
                .validate_raw_with(merged.first_sum(), merged.total(), samples, resolution)
                .map_err(|error| error.at(location))?;
        }
        Ok(())
    }

    fn validate_moments(self) -> Result<()> {
        let samples = self.samples();
        let resolution = self.resolution();
        let bin_count = match self {
            Self::Accumulator(source) => source.bins.len(),
            Self::Snapshot(source) => source.bins.len(),
        };
        for index in 0..bin_count + 2 {
            let bin = self.bin(index);
            bin.validate(samples, resolution).map_err(|error| {
                error
                    .at(MomentLocation::canonical_bin(index, bin_count))
                    .with_entries(bin.entries)
            })?;
        }
        let correlations = match self {
            Self::Accumulator(source) => &source.correlations,
            Self::Snapshot(source) => &source.correlations,
        };
        let discrete_bins = self.ordered_snapshot_bins();
        let canonical_bin = |index: usize| -> Result<BinTotals> {
            if index >= bin_count + 2 {
                return Err(ObservableError::InvalidMoments);
            }
            if index < bin_count
                && let Some(bins) = &discrete_bins
            {
                return Ok(bins[index].into());
            }
            Ok(self.bin(index))
        };
        for (left, row) in correlations.rows.iter().enumerate() {
            for (offset, moment) in row.iter().enumerate() {
                let right = left + offset + 1;
                moment
                    .centered
                    .validate_product_with(moment.total(), moment.centered.count(), resolution)
                    .and_then(|()| {
                        moment.centered.validate_marginals(
                            canonical_bin(left)?.centered,
                            canonical_bin(right)?.centered,
                            samples,
                            resolution,
                        )
                    })
                    .map_err(|error| error.at(MomentLocation::BinPair { left, right }))?;
            }
        }
        for (moment, location) in self.scalar_moments().zip(self.scalar_locations()) {
            moment
                .centered
                .validate_raw_with(moment.first_sum(), moment.total(), samples, resolution)
                .map_err(|error| error.at(location))?;
        }
        for aggregate in &correlations.aggregates {
            if aggregate.start > aggregate.end || aggregate.end > bin_count {
                return Err(ObservableError::InvalidMoments);
            }
            aggregate
                .moment
                .centered
                .validate_sum(
                    (aggregate.start..aggregate.end).map(|index| {
                        canonical_bin(index)
                            .expect("aggregate range was checked against the bins")
                            .centered
                    }),
                    samples,
                    resolution,
                )
                .map_err(|error| {
                    error.at(MomentLocation::Aggregate {
                        start: aggregate.start,
                        end: aggregate.end,
                    })
                })?;
        }
        correlations
            .in_range_total
            .centered
            .validate_sum(
                (0..bin_count).map(|index| self.bin(index).centered),
                samples,
                resolution,
            )
            .map_err(|error| error.at(MomentLocation::InRangeTotal))?;
        correlations
            .including_flows_total
            .centered
            .validate_sum(
                (0..bin_count + 2).map(|index| self.bin(index).centered),
                samples,
                resolution,
            )
            .map_err(|error| error.at(MomentLocation::IncludingFlowsTotal))?;
        let validate_covariance_sum = |total: Moment, end: usize| -> Result<()> {
            let mut sum = CovarianceMatrixSum::new(samples);
            for index in 0..end {
                sum.add_marginal(canonical_bin(index)?.centered)?;
            }
            for (left, row) in correlations.rows.iter().enumerate() {
                for moment in row.iter().take(end.saturating_sub(left + 1)) {
                    sum.add_pair(moment.centered);
                }
            }
            sum.validate_total(total.centered, resolution)
        };
        if correlations.mode.records_every_in_range_pair(bin_count) {
            validate_covariance_sum(correlations.in_range_total, bin_count)
                .map_err(|error| error.at(MomentLocation::InRangeTotal))?;
        }
        if correlations.mode == CovarianceMode::Full {
            validate_covariance_sum(correlations.including_flows_total, bin_count + 2)
                .map_err(|error| error.at(MomentLocation::IncludingFlowsTotal))?;
        }
        if samples == 0 && self.counters().iter().any(|count| *count != 0) {
            return Err(ObservableError::InvalidCount);
        }
        let entries = (0..bin_count).try_fold(0usize, |count, index| {
            count
                .checked_add(self.bin(index).entries)
                .ok_or(ObservableError::InvalidCount)
        })?;
        if entries != self.counters()[0] {
            return Err(ObservableError::InvalidCount);
        }
        Ok(())
    }

    fn validate_merge(self, target: &HistogramAccumulatorState) -> Result<()> {
        self.compatible(target)?;
        self.validate_moments()?;
        let target_samples = target.total_sample_count();
        let source_samples = self.samples();
        let samples = target_samples
            .checked_add(source_samples)
            .ok_or(ObservableError::InvalidCount)?;
        let bin_count = target.bins.len();
        let source_resolution = self.resolution();
        let resolution = HistogramSource::Accumulator(target)
            .resolution()
            .max(source_resolution);
        for (index, incoming) in self.bins() {
            let location = MomentLocation::canonical_bin(index, bin_count);
            incoming
                .validate(source_samples, source_resolution)
                .map_err(|error| error.at(location).with_entries(incoming.entries))?;
            let merged = HistogramSource::Accumulator(target).bin(index).add(
                incoming,
                target_samples,
                source_samples,
            )?;
            merged
                .validate(samples, resolution)
                .map_err(|error| error.at(location).with_entries(merged.entries))?;
        }
        HistogramSource::Accumulator(target).validate_merged_moments(self)?;
        for (left, right) in HistogramSource::Accumulator(target)
            .counters()
            .into_iter()
            .zip(self.counters())
        {
            left.checked_add(right)
                .ok_or(ObservableError::InvalidCount)?;
        }
        Ok(())
    }

    fn merge_into(self, target: &mut HistogramAccumulatorState) {
        let target_samples = target.total_sample_count();
        let source_samples = self.samples();
        target.sample_count = target_samples + source_samples;
        target.new_sample_count = 0;
        for (index, incoming) in self.bins() {
            let bin = if index < target.bins.len() {
                &mut target.bins[index]
            } else if index == target.bins.len() {
                &mut target.underflow_bin
            } else {
                &mut target.overflow_bin
            };
            BinTotals::from(&*bin)
                .add(incoming, target_samples, source_samples)
                .expect("preflighted bin")
                .store(bin);
        }
        for (target, source) in target
            .correlations
            .rows
            .iter_mut()
            .flatten()
            .zip(self.cross_moments())
        {
            *target = target
                .merged_joint(source)
                .expect("preflighted cross moment");
        }
        let moments = target
            .correlations
            .aggregates
            .iter_mut()
            .map(|aggregate| &mut aggregate.moment)
            .chain([
                &mut target.correlations.in_range_total,
                &mut target.correlations.including_flows_total,
            ]);
        for (target, source) in moments.zip(self.scalar_moments()) {
            *target = target
                .merged(source, target_samples, source_samples)
                .expect("preflighted moment");
        }
        let counters = self.counters();
        target.statistics.update_iter();
        target.statistics.in_range_entry_count += counters[0];
        target.statistics.nan_value_count += counters[1];
        target.statistics.mitigated_cluster_count += counters[2];
    }
}

/// Prepared raw-draw merge from a receiver or snapshot. No histogram arrays are
/// copied; source statistics remain unchanged. See [`ObservableAccumulatorBundle::prepare_merge_accumulator`].
#[derive(Debug)]
#[must_use = "commit the merge or drop it without mutation"]
pub struct PreparedRawMerge<'merge> {
    receiver: &'merge mut ObservableAccumulatorBundle,
    source: Source<'merge>,
}

impl PreparedRawMerge<'_> {
    /// Commit a fully checked merge without further allocations. See the type contract.
    pub fn commit(self) {
        for (name, target) in &mut self.receiver.histograms {
            let source = self
                .source
                .histogram(name)
                .expect("preflighted histogram names");
            source.merge_into(target);
        }
    }
}

impl ObservableAccumulatorBundle {
    pub(crate) fn validate_raw_state(&self) -> Result<()> {
        for (name, histogram) in &self.histograms {
            histogram
                .validate_raw_moments()
                .map_err(|error| error.in_histogram(name))?;
        }
        Ok(())
    }

    fn prepare_raw_merge<'merge>(
        &'merge mut self,
        source: Source<'merge>,
    ) -> Result<PreparedRawMerge<'merge>> {
        self.validate_raw_state()?;
        if let Source::Accumulator(source) = source {
            source.validate_raw_state()?;
        }
        if self.definition.as_ref() != source.definition() || self.histograms.len() != source.len()
        {
            return Err(ObservableError::IncompatibleDefinition);
        }
        if let Some(definition) = &self.definition
            && (self
                .histograms
                .keys()
                .ne(definition.compiled.histograms.keys())
                || self.histograms.iter().any(|(name, histogram)| {
                    !definition.compiled.histograms[name]
                        .histogram
                        .matches(histogram)
                }))
        {
            return Err(ObservableError::IncompatibleDefinition);
        }
        for (name, target) in &self.histograms {
            let source = source
                .histogram(name)
                .ok_or(ObservableError::IncompatibleDefinition)?;
            source
                .validate_merge(target)
                .map_err(|error| error.in_histogram(name))?;
        }
        Ok(PreparedRawMerge {
            receiver: self,
            source,
        })
    }

    /// Merge independent raw draws without a source snapshot conversion. This is
    /// pooling, not an independent-estimate campaign sum. Failure is bundle-atomic.
    ///
    /// ```
    /// use feynkit_observables::ObservableBundleDefinition;
    /// let definition = ObservableBundleDefinition::default();
    /// let mut left = definition.accumulator();
    /// let right = definition.accumulator();
    /// left.prepare_merge_accumulator(&right)?.commit();
    /// # Ok::<(), feynkit_observables::ObservableError>(())
    /// ```
    ///
    /// # Errors
    /// Rejects incompatible layouts, counter overflow and invalid moments.
    pub fn prepare_merge_accumulator<'merge>(
        &'merge mut self,
        source: &'merge Self,
    ) -> Result<PreparedRawMerge<'merge>> {
        self.prepare_raw_merge(Source::Accumulator(source))
    }

    /// Merge a borrowed raw snapshot without copying its arrays. See
    /// [`Self::prepare_merge_accumulator`] for the statistical and atomicity contract.
    ///
    /// # Errors
    /// Rejects incompatible layouts, counter overflow and invalid moments.
    pub fn prepare_merge_snapshot<'merge>(
        &'merge mut self,
        source: &'merge ObservableSnapshotBundle,
    ) -> Result<PreparedRawMerge<'merge>> {
        self.prepare_raw_merge(Source::Snapshot(source))
    }

    /// Weight a batch by a finite coefficient and merge atomically. Counts are
    /// unchanged; first moments scale by c, all second moments by c². This is NOT
    /// removal. Only the sparse delta is copied, never dense receiver arrays.
    /// See [`Self::merge_delta`] for a worker/receiver example.
    ///
    /// # Errors
    /// Rejects nonfinite scaling, numerical overflow and incompatible deltas.
    pub fn merge_scaled_delta(
        &mut self,
        delta: &ObservableBatchDelta,
        coefficient: f64,
    ) -> Result<()> {
        self.validate_raw_state()?;
        if !coefficient.is_finite() {
            return Err(ObservableError::InvalidMoments);
        }
        delta.validate(
            self.definition
                .as_ref()
                .ok_or(ObservableError::IncompatibleDefinition)?,
        )?;
        let samples = delta.sample_count;
        // See `CenteredMoment::rederived_second_moment`.
        let scale_second = |raw: f64, centered: CenteredMoment, samples: usize| {
            Ok::<_, ObservableError>(
                centered
                    .rederived_second_moment(raw, coefficient, samples)?
                    .unwrap_or((raw * coefficient) * coefficient),
            )
        };
        let mut scaled = delta.clone();
        for histogram in &mut scaled.histograms {
            for bin in &mut histogram.bins {
                bin.sum_weights *= coefficient;
                bin.sum_weights_squared =
                    scale_second(bin.sum_weights_squared, bin.centered, samples)?;
                bin.centered = bin.centered.padded_rescaled(coefficient, samples)?;
            }
            for cross in &mut histogram.cross_moments {
                cross.sum_products =
                    scale_second(cross.sum_products, cross.centered, cross.centered.count())?;
                cross.centered = if coefficient == 0.0 {
                    CenteredMoment::default()
                } else {
                    cross.centered.rescaled(coefficient)
                };
            }
            for dyadic in &mut histogram.dyadic_moments {
                dyadic.sum_weights_squared =
                    scale_second(dyadic.sum_weights_squared, dyadic.centered, samples)?;
                dyadic.centered = dyadic.centered.padded_rescaled(coefficient, samples)?;
            }
            histogram.in_range_sum_squared = scale_second(
                histogram.in_range_sum_squared,
                histogram.in_range_centered,
                samples,
            )?;
            histogram.including_flows_sum_squared = scale_second(
                histogram.including_flows_sum_squared,
                histogram.including_flows_centered,
                samples,
            )?;
            histogram.in_range_centered = histogram
                .in_range_centered
                .padded_rescaled(coefficient, samples)?;
            histogram.including_flows_centered = histogram
                .including_flows_centered
                .padded_rescaled(coefficient, samples)?;
        }
        self.merge_delta(&scaled)
    }

    /// Remove exactly the batch previously merged once, including empty attempts.
    /// Caller-owned membership is required. Pending and committed contributions are
    /// treated identically. Tiny negative second-moment residuals are clamped only
    /// within 32 epsilon times the larger operand; material inconsistency errors.
    /// This is not a guarantee of bitwise inversion or unlimited cancellation churn.
    /// See [`Self::prepare_remove_delta`] to stage a removal.
    ///
    /// # Errors
    /// Rejects incompatibility, count underflow and invalid residual statistics before
    /// modifying any histogram. Residuals that cancellation, or removing draws that were
    /// never merged, leaves invalid are reported as [`ObservableError::RebuildRequired`]:
    /// rebuild from retained draws.
    pub fn remove_delta(&mut self, delta: &ObservableBatchDelta) -> Result<()> {
        self.prepare_remove_delta(delta)?.commit();
        Ok(())
    }

    /// Stage checked subtraction. Dropping leaves the receiver unchanged.
    /// Scratch storage holds residual sufficient statistics, including implicit
    /// zero draws, without cloning definitions or display metadata. See
    /// [`Self::remove_delta`] for ownership and numerical guarantees.
    ///
    /// # Errors
    /// Reports the same errors as [`Self::remove_delta`].
    pub fn prepare_remove_delta<'remove>(
        &'remove mut self,
        delta: &ObservableBatchDelta,
    ) -> Result<PreparedRawRemoval<'remove>> {
        self.validate_raw_state()?;
        let definition = self
            .definition
            .as_ref()
            .ok_or(ObservableError::IncompatibleDefinition)?;
        delta.validate(definition)?;
        if self
            .histograms
            .keys()
            .ne(definition.compiled.histograms.keys())
        {
            return Err(ObservableError::IncompatibleDefinition);
        }
        let mut prepared = Vec::new();
        let mut updates = delta.histograms.iter().peekable();
        for (index, (name, state)) in self.histograms.iter().enumerate() {
            if !definition.compiled.histograms[name]
                .histogram
                .matches(state)
            {
                return Err(ObservableError::IncompatibleDefinition);
            }
            let update = if updates
                .peek()
                .is_some_and(|update| update.observable_index == index)
            {
                updates.next()
            } else {
                None
            };
            prepared.push(state.prepared_removal(update, delta.sample_count)?);
        }
        Ok(PreparedRawRemoval {
            receiver: self,
            histograms: prepared,
        })
    }
}

impl HistogramAccumulatorState {
    /// Residual statistics after removing `update`, a delta of `removed_samples` draws;
    /// see [`ObservableAccumulatorBundle::prepare_remove_delta`]. Residuals are checked
    /// at the resolution of the residual histogram, as its later validation is, so an
    /// accepted removal never leaves a state that fails validation.
    fn prepared_removal(
        &self,
        update: Option<&HistogramDelta>,
        removed_samples: usize,
    ) -> Result<HistogramRemoval> {
        let total_samples = self.total_sample_count();
        let samples = total_samples
            .checked_sub(removed_samples)
            .ok_or(ObservableError::InvalidCount)?;
        let bin_count = self.bins.len();
        let mut bins = BTreeMap::new();
        for (index, bin) in self
            .bins
            .iter()
            .chain([&self.underflow_bin, &self.overflow_bin])
            .enumerate()
        {
            let incoming = update
                .and_then(|update| {
                    update
                        .bins
                        .binary_search_by_key(&index, |bin| bin.index)
                        .ok()
                        .map(|position| &update.bins[position])
                })
                .map_or(
                    BinTotals {
                        sum: 0.0,
                        square: 0.0,
                        centered: CenteredMoment::default(),
                        entries: 0,
                        mitigated: 0,
                        weighted: 0.0,
                    },
                    |incoming| BinTotals {
                        sum: incoming.sum_weights,
                        square: incoming.sum_weights_squared,
                        centered: incoming.centered,
                        entries: incoming.entry_count,
                        mitigated: incoming.mitigated_fill_count,
                        weighted: incoming.weighted_count,
                    },
                );
            bins.insert(
                index,
                BinTotals::from(bin).remove(incoming, total_samples, removed_samples)?,
            );
        }
        let remaining_entries =
            |indices: Range<usize>| -> usize { indices.map(|index| bins[&index].entries).sum() };
        let in_range = Arithmetic::remove_scalar_moment(
            self.correlations.in_range_total,
            update.map_or(Moment::default(), |update| {
                Moment::with_centered(update.in_range_sum_squared, update.in_range_centered)
            }),
            total_samples,
            removed_samples,
            remaining_entries(0..bin_count),
        )?;
        let including_flows = Arithmetic::remove_scalar_moment(
            self.correlations.including_flows_total,
            update.map_or(Moment::default(), |update| {
                Moment::with_centered(
                    update.including_flows_sum_squared,
                    update.including_flows_centered,
                )
            }),
            total_samples,
            removed_samples,
            remaining_entries(0..bin_count + 2),
        )?;
        let resolution = Resolution::of_total(including_flows.centered, samples);
        // Residuals fail validation only after cancellation lost precision or after
        // removing draws that were never merged; either way only a rebuild recovers.
        let rebuild = |_| ObservableError::RebuildRequired;
        for value in bins.values() {
            value.validate(samples, resolution).map_err(rebuild)?;
        }
        let mut cross = Vec::new();
        for (left, row) in self.correlations.rows.iter().enumerate() {
            for (offset, moment) in row.iter().enumerate() {
                let right = left + offset + 1;
                let incoming = update
                    .and_then(|update| {
                        update
                            .cross_moments
                            .binary_search_by_key(&(left, right), |moment| {
                                (moment.left, moment.right)
                            })
                            .ok()
                            .map(|position| &update.cross_moments[position])
                    })
                    .map_or(Moment::default(), |incoming| {
                        Moment::with_centered(incoming.sum_products, incoming.centered)
                    });
                let value = Arithmetic::remove_joint_moment(*moment, incoming)?;
                value
                    .centered
                    .validate_product_with(value.total(), value.centered.count(), resolution)
                    .and_then(|()| {
                        value.centered.validate_marginals(
                            bins[&left].centered,
                            bins[&right].centered,
                            samples,
                            resolution,
                        )
                    })
                    .map_err(rebuild)?;
                cross.push((left, right, value));
            }
        }
        let validate_scalar = |moment: Moment, parts: Range<usize>| {
            moment
                .centered
                .validate_raw_with(moment.first_sum(), moment.total(), samples, resolution)
                .and_then(|()| {
                    moment.centered.validate_sum(
                        parts.map(|index| bins[&index].centered),
                        samples,
                        resolution,
                    )
                })
                .map_err(rebuild)
        };
        let dyadic = self
            .correlations
            .aggregates
            .iter()
            .enumerate()
            .map(|(index, aggregate)| {
                let node = index + 1;
                let incoming = update
                    .and_then(|update| {
                        update
                            .dyadic_moments
                            .binary_search_by_key(&node, |moment| moment.node)
                            .ok()
                            .map(|position| &update.dyadic_moments[position])
                    })
                    .map_or(Moment::default(), |incoming| {
                        Moment::with_centered(incoming.sum_weights_squared, incoming.centered)
                    });
                let value = Arithmetic::remove_scalar_moment(
                    aggregate.moment,
                    incoming,
                    total_samples,
                    removed_samples,
                    remaining_entries(aggregate.start..aggregate.end),
                )?;
                validate_scalar(value, aggregate.start..aggregate.end)?;
                Ok((node, value))
            })
            .collect::<Result<Vec<_>>>()?;
        validate_scalar(in_range, 0..bin_count)?;
        validate_scalar(including_flows, 0..bin_count + 2)?;
        let old_counts = HistogramSource::Accumulator(self).counters();
        let new_counts = update.map_or([0; 3], |update| {
            [
                update.statistics.in_range_entry_count,
                update.statistics.nan_value_count,
                update.statistics.mitigated_cluster_count,
            ]
        });
        let mut counts = [0; 3];
        for index in 0..3 {
            counts[index] = old_counts[index]
                .checked_sub(new_counts[index])
                .ok_or(ObservableError::InvalidCount)?;
        }
        if samples == 0 && counts.iter().any(|&count| count != 0) {
            return Err(ObservableError::InvalidCount);
        }
        Ok(HistogramRemoval {
            samples,
            bins,
            cross,
            dyadic,
            in_range,
            including_flows,
            statistics: HistogramStatisticsSnapshot {
                in_range_entry_count: counts[0],
                nan_value_count: counts[1],
                mitigated_cluster_count: counts[2],
            },
        })
    }

    pub(crate) fn validate_accumulator_merge(&self, other: &Self) -> Result<()> {
        self.validate_raw_moments()?;
        other.validate_raw_moments()?;
        HistogramSource::Accumulator(other).validate_merge(self)
    }

    pub(crate) fn merge_accumulator_prevalidated(&mut self, other: &Self) {
        HistogramSource::Accumulator(other).merge_into(self);
    }

    pub(crate) fn validate_raw_moments(&self) -> Result<()> {
        self.sample_count
            .checked_add(self.new_sample_count)
            .ok_or(ObservableError::InvalidCount)?;
        self.correlations
            .validate_original_layout(self.bins.len())?;
        for bin in self
            .bins
            .iter()
            .chain([&self.underflow_bin, &self.overflow_bin])
        {
            bin.entry_count
                .checked_add(bin.new_entry_count)
                .ok_or(ObservableError::InvalidCount)?;
            bin.mitigated_fill_count
                .checked_add(bin.new_mitigated_fill_count)
                .ok_or(ObservableError::InvalidCount)?;
        }
        for (committed, pending) in [
            (
                self.statistics.in_range_entry_count,
                self.statistics.new_in_range_entry_count,
            ),
            (
                self.statistics.nan_value_count,
                self.statistics.new_nan_value_count,
            ),
            (
                self.statistics.mitigated_cluster_count,
                self.statistics.new_mitigated_cluster_count,
            ),
        ] {
            committed
                .checked_add(pending)
                .ok_or(ObservableError::InvalidCount)?;
        }
        HistogramSource::Accumulator(self).validate_moments()
    }

    pub(crate) fn validate_accumulator_rescale(&self, factor: f64) -> Result<()> {
        HistogramSource::Accumulator(self).validate_rescale(factor)
    }
}

impl HistogramSnapshot {
    pub(crate) fn validate_snapshot_moments(&self) -> Result<()> {
        HistogramSource::Snapshot(self).validate_moments()
    }

    pub(crate) fn validate_snapshot_rescale(&self, factor: f64) -> Result<()> {
        HistogramSource::Snapshot(self).validate_rescale(factor)
    }

    pub(crate) fn validate_raw_merge(&self, other: &Self) -> Result<()> {
        if !self.has_compatible_layout(other) {
            return Err(ObservableError::IncompatibleState(
                "incompatible raw histogram snapshots".into(),
            ));
        }
        let samples = self
            .sample_count
            .checked_add(other.sample_count)
            .ok_or(ObservableError::InvalidCount)?;
        self.validate()?;
        other.validate()?;
        let mut left = self.bins.iter().collect::<Vec<_>>();
        let mut right = other.bins.iter().collect::<Vec<_>>();
        if self.kind == HistogramSnapshotKind::Discrete {
            left.sort_by_key(|bin| bin.bin_id);
            right.sort_by_key(|bin| bin.bin_id);
        }
        let bin_count = self.bins.len();
        let left_resolution = HistogramSource::Snapshot(self).resolution();
        let right_resolution = HistogramSource::Snapshot(other).resolution();
        for (index, (left, right)) in left
            .into_iter()
            .chain([&self.underflow_bin, &self.overflow_bin])
            .zip(
                right
                    .into_iter()
                    .chain([&other.underflow_bin, &other.overflow_bin]),
            )
            .enumerate()
        {
            let location = MomentLocation::canonical_bin(index, bin_count);
            let validate = |totals: BinTotals, samples, resolution| {
                totals
                    .validate(samples, resolution)
                    .map_err(|error| error.at(location).with_entries(totals.entries))
            };
            let (left, right) = (BinTotals::from(left), BinTotals::from(right));
            validate(left, self.sample_count, left_resolution)?;
            validate(right, other.sample_count, right_resolution)?;
            validate(
                left.add(right, self.sample_count, other.sample_count)?,
                samples,
                left_resolution.max(right_resolution),
            )?;
        }
        HistogramSource::Snapshot(self)
            .validate_merged_moments(HistogramSource::Snapshot(other))?;
        for (left, right) in HistogramSource::Snapshot(self)
            .counters()
            .into_iter()
            .zip(HistogramSource::Snapshot(other).counters())
        {
            left.checked_add(right)
                .ok_or(ObservableError::InvalidCount)?;
        }
        Ok(())
    }
}

#[derive(Debug)]
struct HistogramRemoval {
    samples: usize,
    bins: BTreeMap<usize, BinTotals>,
    cross: Vec<(usize, usize, Moment)>,
    dyadic: Vec<(usize, Moment)>,
    in_range: Moment,
    including_flows: Moment,
    statistics: HistogramStatisticsSnapshot,
}

/// Preflighted raw subtraction; see [`ObservableAccumulatorBundle::prepare_remove_delta`].
#[derive(Debug)]
#[must_use = "commit the removal or drop it without mutation"]
pub struct PreparedRawRemoval<'remove> {
    receiver: &'remove mut ObservableAccumulatorBundle,
    histograms: Vec<HistogramRemoval>,
}

impl PreparedRawRemoval<'_> {
    /// Apply the validated removal without further allocation or validation.
    /// See [`ObservableAccumulatorBundle::prepare_remove_delta`].
    pub fn commit(self) {
        for (state, update) in self.receiver.histograms.values_mut().zip(self.histograms) {
            state.sample_count = update.samples;
            state.new_sample_count = 0;
            for (index, value) in update.bins {
                if index < state.bins.len() {
                    value.store(&mut state.bins[index]);
                } else if index == state.bins.len() {
                    value.store(&mut state.underflow_bin);
                } else {
                    value.store(&mut state.overflow_bin);
                }
            }
            for (left, right, value) in update.cross {
                state.correlations.rows[left][right - left - 1] = value;
            }
            for (node, value) in update.dyadic {
                state.correlations.aggregates[node - 1].moment = value;
            }
            state.correlations.in_range_total = update.in_range;
            state.correlations.including_flows_total = update.including_flows;
            state.statistics.update_iter();
            state.statistics.in_range_entry_count = update.statistics.in_range_entry_count;
            state.statistics.nan_value_count = update.statistics.nan_value_count;
            state.statistics.mitigated_cluster_count = update.statistics.mitigated_cluster_count;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BinContribution, EventProcessingSettings, HistogramSample, ObservableSample};
    use serde_json::json;

    fn definition() -> ObservableBundleDefinition {
        let settings: EventProcessingSettings = serde_json::from_value(json!({
            "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
            "observables": {"x": {"quantity": "x", "x_min": 0.0, "x_max": 2.0,
                "n_bins": 2, "covariance": {"type": "full"}}}
        }))
        .unwrap();
        ObservableBundleDefinition::new(&settings).unwrap()
    }

    /// One draw filling each in-range bin `index` with `weight`.
    fn sample(definition: &ObservableBundleDefinition, bins: &[(usize, f64)]) -> ObservableSample {
        ObservableSample::new(
            definition,
            vec![HistogramSample {
                observable_index: 0,
                bins: bins
                    .iter()
                    .map(|&(index, weight)| BinContribution {
                        index,
                        weight,
                        entry_count: 1,
                        mitigated_fill_count: 0,
                        weighted_count: 1.0,
                    })
                    .collect(),
                statistics: HistogramStatisticsSnapshot {
                    in_range_entry_count: bins.len(),
                    ..HistogramStatisticsSnapshot::default()
                },
            }],
        )
        .unwrap()
    }

    fn draw(definition: &ObservableBundleDefinition, weight: f64) -> ObservableSample {
        sample(definition, &[(0, weight)])
    }

    fn batch(definition: &ObservableBundleDefinition, weights: &[f64]) -> ObservableBatchDelta {
        let mut worker = definition.worker();
        for weight in weights {
            worker
                .accumulate_contribution(&draw(definition, *weight))
                .unwrap();
        }
        worker.take_delta()
    }

    /// A batch of `draws`, each filling its in-range bins; see [`sample`].
    fn batch_of(
        definition: &ObservableBundleDefinition,
        draws: &[&[(usize, f64)]],
    ) -> ObservableBatchDelta {
        let mut worker = definition.worker();
        for bins in draws {
            worker
                .accumulate_contribution(&sample(definition, bins))
                .unwrap();
        }
        worker.take_delta()
    }

    #[test]
    fn removing_every_joint_draw_restores_an_empty_pair_exactly() {
        let definition = definition();
        let first = batch_of(
            &definition,
            &[&[(0, 0.1), (1, 0.3)], &[(0, 0.7), (1, 0.11)]],
        );
        let second = batch_of(&definition, &[&[(0, 0.13), (1, 0.17)]]);
        let product =
            |delta: &ObservableBatchDelta| delta.histograms[0].cross_moments[0].sum_products;
        // Removing both batches leaves a raw product residual, not zero.
        let (left, right) = (product(&first), product(&second));
        assert_ne!(((left + right) - left) - right, 0.0);
        let mut receiver = definition.accumulator();
        receiver.merge_delta(&first).unwrap();
        receiver.merge_delta(&second).unwrap();
        receiver.remove_delta(&first).unwrap();
        receiver.remove_delta(&second).unwrap();
        assert_eq!(
            receiver.histograms["x"].correlations.rows[0][0],
            Moment::default()
        );
        receiver.validate_raw_state().unwrap();
    }

    #[test]
    fn removal_is_checked_at_the_resolution_of_its_residual() {
        // Removing the normal draw cancels the total to zero, while bin 1 keeps its tiny
        // draw: consistent beside the removed draw, not on its own.
        let definition = definition();
        let normal = batch_of(&definition, &[&[(0, 1.0)]]);
        let mut receiver = definition.accumulator();
        receiver.merge_delta(&normal).unwrap();
        receiver
            .merge_delta(&batch_of(&definition, &[&[(1, 1e-163)]]))
            .unwrap();
        let before = receiver.snapshot_bundle();
        // An accepted removal leaves a valid state; a rejected one changes nothing.
        match receiver.remove_delta(&normal) {
            Ok(()) => receiver.validate_raw_state().unwrap(),
            Err(error) => {
                assert!(matches!(error, ObservableError::RebuildRequired), "{error}");
                assert_eq!(receiver.snapshot_bundle(), before);
            }
        }
    }

    #[test]
    fn removal_cancellation_requires_a_rebuild() {
        // Removing 1e8 cancels the square of the remaining draw 1.0 to zero, checked in
        // its bin, or in the totals when the draws fill different bins.
        let definition = definition();
        let large = batch_of(&definition, &[&[(0, 1e8)]]);
        for bin in [0, 1] {
            let mut receiver = definition.accumulator();
            receiver.merge_delta(&large).unwrap();
            receiver
                .merge_delta(&batch_of(&definition, &[&[(bin, 1.0)]]))
                .unwrap();
            let before = receiver.snapshot_bundle();
            let error = receiver.remove_delta(&large).unwrap_err();
            assert!(matches!(error, ObservableError::RebuildRequired), "{error}");
            assert_eq!(receiver.snapshot_bundle(), before);
        }
    }

    #[test]
    fn large_offset_raw_merges_keep_centered_uncertainty() {
        let definition = definition();
        let mut first = definition.accumulator();
        let mut second = definition.accumulator();
        first.merge_delta(&batch(&definition, &[1e8])).unwrap();
        second
            .merge_delta(&batch(&definition, &[1e8 + 1.0]))
            .unwrap();
        let mut from_snapshot = first.clone();
        from_snapshot
            .prepare_merge_snapshot(&second.snapshot_bundle())
            .unwrap()
            .commit();
        first.prepare_merge_accumulator(&second).unwrap().commit();
        assert_eq!(first.snapshot_bundle(), from_snapshot.snapshot_bundle());
        assert_eq!(
            first.histograms["x"].bins[0].centered.variance(2).unwrap(),
            0.25
        );
    }

    #[test]
    fn large_offset_removal_and_scaling_keep_centered_uncertainty() {
        let definition = definition();
        let delta = batch(&definition, &[1e8, 1e8 + 1.0]);
        let mut receiver = definition.accumulator();
        receiver.merge_scaled_delta(&delta, -3.0).unwrap();
        assert_eq!(
            receiver.histograms["x"].bins[0]
                .centered
                .variance(2)
                .unwrap(),
            2.25
        );

        let mut receiver = definition.accumulator();
        receiver.merge_delta(&delta).unwrap();
        receiver
            .remove_delta(&batch(&definition, &[1e8 + 1.0]))
            .unwrap();
        let bin = &receiver.histograms["x"].bins[0];
        assert_eq!(bin.centered.count(), 1);
        assert_eq!(bin.centered.mean_left(), 1e8);
        assert_eq!(bin.centered.co_moment(), 0.0);
        receiver.validate_raw_state().unwrap();
    }

    #[test]
    fn zero_scaling_clears_joint_support_without_removing_draws_or_entries() {
        let definition = definition();
        let make_sample = |weight| {
            ObservableSample::new(
                &definition,
                vec![HistogramSample {
                    observable_index: 0,
                    bins: (0..2)
                        .map(|index| BinContribution {
                            index,
                            weight,
                            entry_count: 1,
                            mitigated_fill_count: 0,
                            weighted_count: 1.0,
                        })
                        .collect(),
                    statistics: HistogramStatisticsSnapshot {
                        in_range_entry_count: 2,
                        ..HistogramStatisticsSnapshot::default()
                    },
                }],
            )
            .unwrap()
        };
        let mut worker = definition.worker();
        worker.accumulate_contribution(&make_sample(2.0)).unwrap();
        let delta = worker.take_delta();
        let mut scaled = definition.accumulator();
        scaled.merge_scaled_delta(&delta, 0.0).unwrap();
        let mut direct = definition.accumulator();
        direct.accumulate_sample(&make_sample(0.0)).unwrap();
        assert_eq!(scaled.snapshot_bundle(), direct.snapshot_bundle());
        assert_eq!(scaled.histograms["x"].total_sample_count(), 1);
        assert_eq!(scaled.histograms["x"].bins[0].total_entry_count(), 1);
        assert_eq!(
            scaled.histograms["x"].correlations.rows[0][0]
                .centered
                .count(),
            0
        );
    }

    #[test]
    fn removal_includes_implicit_zero_draws() {
        let definition = definition();
        let delta = batch(&definition, &[2.0, 4.0]);
        let mut worker = definition.worker();
        worker
            .accumulate_contribution(&ObservableSample::new(&definition, Vec::new()).unwrap())
            .unwrap();
        let empty = worker.take_delta();
        let mut receiver = definition.accumulator();
        receiver.merge_delta(&delta).unwrap();
        receiver.merge_delta(&empty).unwrap();
        receiver.remove_delta(&empty).unwrap();
        assert_eq!(
            receiver.histograms["x"].bins[0]
                .centered
                .variance(2)
                .unwrap(),
            1.0
        );
        receiver.validate_raw_state().unwrap();
    }

    #[test]
    fn removing_every_bin_entry_restores_the_exact_empty_bin() {
        let definition = definition();
        let filled = batch(&definition, &[0.1, 0.7, 1e8 + 0.3]);
        let mut worker = definition.worker();
        for _ in 0..2 {
            worker
                .accumulate_contribution(&ObservableSample::new(&definition, Vec::new()).unwrap())
                .unwrap();
        }
        let empty = worker.take_delta();
        let mut receiver = definition.accumulator();
        receiver.merge_delta(&empty).unwrap();
        receiver.merge_delta(&filled).unwrap();
        receiver.remove_delta(&filled).unwrap();
        receiver.validate_raw_state().unwrap();
        let mut expected = definition.accumulator();
        expected.merge_delta(&empty).unwrap();
        assert_eq!(receiver.snapshot_bundle(), expected.snapshot_bundle());
    }

    #[test]
    fn removed_share_sums_are_clamped_only_within_their_rounding() {
        let remove = Arithmetic::remove_weighted_count;
        assert_eq!(remove(1.0 + f64::EPSILON, 0.0, 2, 1).unwrap(), 1.0);
        assert_eq!(remove(0.3, 0.3 + f64::EPSILON, 2, 1).unwrap(), 0.0);
        assert_eq!(remove(0.1 + 0.2, 0.3, 2, 0).unwrap(), 0.0);
        assert_eq!(remove(1.75, 0.5, 3, 2).unwrap(), 1.25);
        for (left, right, remaining) in [(2.0, 0.0, 1), (0.25, 0.5, 1), (0.5, 0.25, 0)] {
            assert!(matches!(
                remove(left, right, 3, remaining),
                Err(ObservableError::RebuildRequired)
            ));
        }
    }

    #[test]
    fn snapshot_totals_reject_spread_contradicting_the_covariance_matrix() {
        let definition = definition();
        let make_sample = |weight: f64| {
            ObservableSample::new(
                &definition,
                vec![HistogramSample {
                    observable_index: 0,
                    bins: [(0, weight), (1, -weight)]
                        .into_iter()
                        .map(|(index, weight)| BinContribution {
                            index,
                            weight,
                            entry_count: 1,
                            mitigated_fill_count: 0,
                            weighted_count: 1.0,
                        })
                        .collect(),
                    statistics: HistogramStatisticsSnapshot {
                        in_range_entry_count: 2,
                        ..HistogramStatisticsSnapshot::default()
                    },
                }],
            )
            .unwrap()
        };
        let mut receiver = definition.accumulator();
        for weight in [1.0, -1.0] {
            receiver.accumulate_sample(&make_sample(weight)).unwrap();
        }
        let original = receiver.snapshot_bundle();
        original.validate().unwrap();
        let mut contradictory = original.clone();
        contradictory
            .histograms
            .get_mut("x")
            .unwrap()
            .correlations
            .rows[0][0] =
            Moment::with_centered(2.0, CenteredMoment::from_parts(2, 0.0, 0.0, 2.0).unwrap());
        assert!(contradictory.validate().is_err());
        assert!(receiver.prepare_merge_snapshot(&contradictory).is_err());
        assert_eq!(receiver.snapshot_bundle(), original);
    }
    #[test]
    fn snapshot_totals_reject_spread_inconsistent_with_marginal_bins_atomically() {
        let definition = definition();
        for (weights, spread) in [([1.0, 1.0], 1.0), ([1.0, 3.0], 0.0)] {
            let mut receiver = definition.accumulator();
            receiver.merge_delta(&batch(&definition, &weights)).unwrap();
            let original = receiver.snapshot_bundle();
            original.validate().unwrap();
            let mean = (weights[0] + weights[1]) / 2.0;
            let inconsistent = Moment::with_centered(
                spread + 2.0 * mean * mean,
                CenteredMoment::from_parts(2, mean, mean, spread).unwrap(),
            );
            for including_flows in [false, true] {
                let mut invalid = original.clone();
                let correlations = &mut invalid.histograms.get_mut("x").unwrap().correlations;
                if including_flows {
                    correlations.including_flows_total = inconsistent;
                } else {
                    correlations.in_range_total = inconsistent;
                }
                assert!(invalid.validate().is_err());
                assert!(receiver.prepare_merge_snapshot(&invalid).is_err());
                assert_eq!(receiver.snapshot_bundle(), original);
            }
        }
    }

    #[test]
    fn signed_total_keeps_the_recorded_draw_sum_during_raw_operations() {
        let definition = definition();
        let sample = ObservableSample::new(
            &definition,
            vec![HistogramSample {
                observable_index: 0,
                bins: [(0, 1e16), (2, -1e16), (3, 1.0)]
                    .into_iter()
                    .map(|(index, weight)| BinContribution {
                        index,
                        weight,
                        entry_count: 1,
                        mitigated_fill_count: 0,
                        weighted_count: 1.0,
                    })
                    .collect(),
                statistics: HistogramStatisticsSnapshot {
                    in_range_entry_count: 1,
                    ..HistogramStatisticsSnapshot::default()
                },
            }],
        )
        .unwrap();
        let mut worker = definition.worker();
        worker.accumulate_contribution(&sample).unwrap();
        let delta = worker.take_delta();
        let mut receiver = definition.accumulator();
        receiver.merge_delta(&delta).unwrap();
        receiver.validate_raw_state().unwrap();
        let mut merged = definition.accumulator();
        merged
            .prepare_merge_accumulator(&receiver)
            .unwrap()
            .commit();
        assert_eq!(
            merged.histograms["x"]
                .correlations
                .including_flows_total
                .first_sum(),
            1.0
        );
        merged.remove_delta(&delta).unwrap();
        assert_eq!(
            merged.snapshot_bundle(),
            definition.accumulator().snapshot_bundle()
        );
    }
}
