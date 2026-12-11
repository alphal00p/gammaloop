//! Checked raw population operations. Removing draws is not negative weighting.

use crate::binning::HistogramBinPosition;
use crate::correlations::{CenteredMoment, CovarianceMatrixSum, Moment};
use crate::{
    CovarianceMode, HistogramAccumulatorState, HistogramBinSnapshot, HistogramSnapshot,
    HistogramSnapshotKind, HistogramStatisticsSnapshot, MomentLocation,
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
}

impl From<&ObservableBinAccumulator> for BinTotals {
    fn from(bin: &ObservableBinAccumulator) -> Self {
        Self {
            sum: bin.total_sum_weights(),
            square: bin.total_sum_weights_squared(),
            centered: bin.centered,
            entries: bin.total_entry_count(),
            mitigated: bin.total_mitigated_fill_count(),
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
        })
    }

    fn remove(self, other: Self, total_samples: usize, removed_samples: usize) -> Result<Self> {
        let samples = total_samples
            .checked_sub(removed_samples)
            .ok_or(ObservableError::InvalidCount)?;
        let entries = self
            .entries
            .checked_sub(other.entries)
            .ok_or(ObservableError::InvalidCount)?;
        let mitigated = self
            .mitigated
            .checked_sub(other.mitigated)
            .ok_or(ObservableError::InvalidCount)?;
        let total = self.centered.padded(total_samples)?;
        let removed = other.centered.padded(removed_samples)?;
        // Every fill counts an entry, so a bin without remaining entries holds only zero
        // draws. Restore that exact state rather than a cancelled residual.
        let value = if entries == 0 {
            Arithmetic::require_cancelled(self.sum, other.sum, total_samples)?;
            Arithmetic::require_cancelled(self.square, other.square, total_samples)?;
            Self {
                sum: 0.0,
                square: 0.0,
                centered: total.removed_leaving_zeros(removed)?,
                entries,
                mitigated,
            }
        } else {
            Self {
                sum: Arithmetic::sum(self.sum, -other.sum)?,
                square: Arithmetic::subtract_nonnegative(self.square, other.square)?,
                centered: total.removed_scalar(removed)?,
                entries,
                mitigated,
            }
        };
        value.validate(samples)?;
        Ok(value)
    }

    fn validate(self, samples: usize) -> Result<()> {
        if !self.sum.is_finite()
            || !self.square.is_finite()
            || self.square < 0.0
            || self.mitigated > self.entries
            || (self.entries == 0
                && (self.sum != 0.0 || self.square != 0.0 || !self.centered.holds_only_zeros()))
        {
            return Err(ObservableError::InvalidMoments);
        }
        if samples == 0
            && (self.sum != 0.0 || self.square != 0.0 || self.entries != 0 || self.mitigated != 0)
        {
            return Err(ObservableError::RebuildRequired);
        }
        self.centered.validate_raw(self.sum, self.square, samples)?;
        Ok(())
    }

    fn store(self, bin: &mut ObservableBinAccumulator) {
        *bin = ObservableBinAccumulator {
            sum_weights: self.sum,
            sum_weights_squared: self.square,
            centered: self.centered,
            entry_count: self.entries,
            mitigated_fill_count: self.mitigated,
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

    fn validate_merged_moments(self, other: Self) -> Result<()> {
        let samples = self
            .samples()
            .checked_add(other.samples())
            .ok_or(ObservableError::InvalidCount)?;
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
                .validate_product(merged.total(), merged.centered.count())
                .and_then(|()| {
                    merged.centered.validate_marginals(
                        merged_bin(left)?,
                        merged_bin(right)?,
                        samples,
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
                .validate_raw(merged.first_sum(), merged.total(), samples)
                .map_err(|error| error.at(location))?;
        }
        Ok(())
    }

    fn validate_moments(self) -> Result<()> {
        let samples = self.samples();
        let bin_count = match self {
            Self::Accumulator(source) => source.bins.len(),
            Self::Snapshot(source) => source.bins.len(),
        };
        for index in 0..bin_count + 2 {
            let bin = self.bin(index);
            bin.validate(samples).map_err(|error| {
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
                    .validate_product(moment.total(), moment.centered.count())
                    .and_then(|()| {
                        moment.centered.validate_marginals(
                            canonical_bin(left)?.centered,
                            canonical_bin(right)?.centered,
                            samples,
                        )
                    })
                    .map_err(|error| error.at(MomentLocation::BinPair { left, right }))?;
            }
        }
        for (moment, location) in self.scalar_moments().zip(self.scalar_locations()) {
            moment
                .centered
                .validate_raw(moment.first_sum(), moment.total(), samples)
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
            )
            .map_err(|error| error.at(MomentLocation::InRangeTotal))?;
        correlations
            .including_flows_total
            .centered
            .validate_sum(
                (0..bin_count + 2).map(|index| self.bin(index).centered),
                samples,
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
            sum.validate_total(total.centered)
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
        for (index, incoming) in self.bins() {
            let location = MomentLocation::canonical_bin(index, bin_count);
            incoming
                .validate(source_samples)
                .map_err(|error| error.at(location).with_entries(incoming.entries))?;
            let merged = HistogramSource::Accumulator(target).bin(index).add(
                incoming,
                target_samples,
                source_samples,
            )?;
            merged
                .validate(samples)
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
        let mut scaled = delta.clone();
        for histogram in &mut scaled.histograms {
            for bin in &mut histogram.bins {
                bin.sum_weights *= coefficient;
                bin.sum_weights_squared = (bin.sum_weights_squared * coefficient) * coefficient;
                bin.centered = bin.centered.rescaled(coefficient);
            }
            for cross in &mut histogram.cross_moments {
                cross.sum_products = (cross.sum_products * coefficient) * coefficient;
                cross.centered = if coefficient == 0.0 {
                    CenteredMoment::default()
                } else {
                    cross.centered.rescaled(coefficient)
                };
            }
            for dyadic in &mut histogram.dyadic_moments {
                dyadic.sum_weights_squared =
                    (dyadic.sum_weights_squared * coefficient) * coefficient;
                dyadic.centered = dyadic.centered.rescaled(coefficient);
            }
            histogram.in_range_sum_squared =
                (histogram.in_range_sum_squared * coefficient) * coefficient;
            histogram.including_flows_sum_squared =
                (histogram.including_flows_sum_squared * coefficient) * coefficient;
            histogram.in_range_centered = histogram.in_range_centered.rescaled(coefficient);
            histogram.including_flows_centered =
                histogram.including_flows_centered.rescaled(coefficient);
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
    /// Rejects incompatibility, count underflow and inconsistent residual statistics
    /// before modifying any histogram. Rebuild from retained draws on precision loss.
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
            let samples = state
                .total_sample_count()
                .checked_sub(delta.sample_count)
                .ok_or(ObservableError::InvalidCount)?;
            let update = if updates
                .peek()
                .is_some_and(|update| update.observable_index == index)
            {
                updates.next()
            } else {
                None
            };
            let mut bins = BTreeMap::new();
            for (index, bin) in state
                .bins
                .iter()
                .chain([&state.underflow_bin, &state.overflow_bin])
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
                        },
                        |incoming| BinTotals {
                            sum: incoming.sum_weights,
                            square: incoming.sum_weights_squared,
                            centered: incoming.centered,
                            entries: incoming.entry_count,
                            mitigated: incoming.mitigated_fill_count,
                        },
                    );
                bins.insert(
                    index,
                    BinTotals::from(bin).remove(
                        incoming,
                        state.total_sample_count(),
                        delta.sample_count,
                    )?,
                );
            }
            let mut cross = Vec::new();
            for (left, row) in state.correlations.rows.iter().enumerate() {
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
                    let value = moment.removed_joint(incoming)?;
                    let left_bin = bins[&left];
                    let right_bin = bins[&right];
                    value
                        .centered
                        .validate_product(value.total(), value.centered.count())?;
                    value
                        .centered
                        .validate_marginals(left_bin.centered, right_bin.centered, samples)
                        .map_err(|_| ObservableError::RebuildRequired)?;
                    cross.push((left, right, value));
                }
            }
            let remaining_entries = |indices: Range<usize>| -> usize {
                indices.map(|index| bins[&index].entries).sum()
            };
            let dyadic = state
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
                        state.total_sample_count(),
                        delta.sample_count,
                        remaining_entries(aggregate.start..aggregate.end),
                    )?;
                    value
                        .centered
                        .validate_raw(value.first_sum(), value.total(), samples)?;
                    value.centered.validate_sum(
                        (aggregate.start..aggregate.end).map(|index| bins[&index].centered),
                        samples,
                    )?;
                    Ok((node, value))
                })
                .collect::<Result<Vec<_>>>()?;
            let in_range = Arithmetic::remove_scalar_moment(
                state.correlations.in_range_total,
                update.map_or(Moment::default(), |update| {
                    Moment::with_centered(update.in_range_sum_squared, update.in_range_centered)
                }),
                state.total_sample_count(),
                delta.sample_count,
                remaining_entries(0..state.bins.len()),
            )?;
            let including_flows = Arithmetic::remove_scalar_moment(
                state.correlations.including_flows_total,
                update.map_or(Moment::default(), |update| {
                    Moment::with_centered(
                        update.including_flows_sum_squared,
                        update.including_flows_centered,
                    )
                }),
                state.total_sample_count(),
                delta.sample_count,
                remaining_entries(0..state.bins.len() + 2),
            )?;
            for moment in [in_range, including_flows] {
                moment
                    .centered
                    .validate_raw(moment.first_sum(), moment.total(), samples)?;
            }
            in_range.centered.validate_sum(
                (0..state.bins.len()).map(|index| bins[&index].centered),
                samples,
            )?;
            including_flows.centered.validate_sum(
                (0..state.bins.len() + 2).map(|index| bins[&index].centered),
                samples,
            )?;
            let old_counts = HistogramSource::Accumulator(state).counters();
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
            prepared.push(HistogramRemoval {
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
            });
        }
        Ok(PreparedRawRemoval {
            receiver: self,
            histograms: prepared,
        })
    }
}

impl HistogramAccumulatorState {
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
}

impl HistogramSnapshot {
    pub(crate) fn validate_snapshot_moments(&self) -> Result<()> {
        HistogramSource::Snapshot(self).validate_moments()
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
            let validate = |totals: BinTotals, samples| {
                totals
                    .validate(samples)
                    .map_err(|error| error.at(location).with_entries(totals.entries))
            };
            let (left, right) = (BinTotals::from(left), BinTotals::from(right));
            validate(left, self.sample_count)?;
            validate(right, other.sample_count)?;
            validate(
                left.add(right, self.sample_count, other.sample_count)?,
                samples,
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

    fn draw(definition: &ObservableBundleDefinition, weight: f64) -> ObservableSample {
        ObservableSample::new(
            definition,
            vec![HistogramSample {
                observable_index: 0,
                bins: vec![BinContribution {
                    index: 0,
                    weight,
                    entry_count: 1,
                    mitigated_fill_count: 0,
                }],
                statistics: HistogramStatisticsSnapshot {
                    in_range_entry_count: 1,
                    ..HistogramStatisticsSnapshot::default()
                },
            }],
        )
        .unwrap()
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
