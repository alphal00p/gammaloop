//! Checked raw population operations. Removing draws is not negative weighting.

use crate::correlations::Moment;
use crate::{
    HistogramAccumulatorState, HistogramBinSnapshot, HistogramSnapshot, HistogramSnapshotKind,
    HistogramStatisticsSnapshot, ObservableAccumulatorBundle, ObservableBatchDelta,
    ObservableBinAccumulator, ObservableBundleDefinition, ObservableError,
    ObservableSnapshotBundle, Result,
};
use std::collections::BTreeMap;

#[derive(Debug, Clone, Copy)]
struct BinTotals {
    sum: f64,
    square: f64,
    entries: usize,
    mitigated: usize,
}

impl From<&ObservableBinAccumulator> for BinTotals {
    fn from(bin: &ObservableBinAccumulator) -> Self {
        Self {
            sum: bin.total_sum_weights(),
            square: bin.total_sum_weights_squared(),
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
            entries: bin.entry_count,
            mitigated: bin.mitigated_fill_count,
        }
    }
}

impl BinTotals {
    fn add(self, other: Self) -> Result<Self> {
        Ok(Self {
            sum: Arithmetic::sum(self.sum, other.sum)?,
            square: Arithmetic::sum(self.square, other.square)?,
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

    fn remove(self, other: Self, samples: usize) -> Result<Self> {
        let value = Self {
            sum: Arithmetic::sum(self.sum, -other.sum)?,
            square: Arithmetic::subtract_nonnegative(self.square, other.square)?,
            entries: self
                .entries
                .checked_sub(other.entries)
                .ok_or(ObservableError::InvalidCount)?,
            mitigated: self
                .mitigated
                .checked_sub(other.mitigated)
                .ok_or(ObservableError::InvalidCount)?,
        };
        value.validate(samples)?;
        Ok(value)
    }

    fn validate(self, samples: usize) -> Result<()> {
        if !self.sum.is_finite()
            || !self.square.is_finite()
            || self.square < 0.0
            || self.mitigated > self.entries
        {
            return Err(ObservableError::InvalidMoments);
        }
        if samples == 0 {
            if self.sum != 0.0 || self.square != 0.0 || self.entries != 0 || self.mitigated != 0 {
                return Err(ObservableError::RebuildRequired);
            }
        } else if samples == 1 {
            let expected = self.sum * self.sum;
            let tolerance = 32.0 * f64::EPSILON * self.square.max(expected);
            if !expected.is_finite() || (self.square - expected).abs() > tolerance {
                return Err(ObservableError::InvalidMoments);
            }
        } else {
            Moment::variance(self.sum, self.square, samples)?;
        }
        Ok(())
    }

    fn store(self, bin: &mut ObservableBinAccumulator) {
        *bin = ObservableBinAccumulator {
            sum_weights: self.sum,
            sum_weights_squared: self.square,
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

impl HistogramSource<'_> {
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
                if source.kind == HistogramSnapshotKind::Continuous {
                    for (index, bin) in source.bins.iter().enumerate() {
                        let min = (target.x_max - target.x_min) * index as f64
                            / target.bins.len() as f64
                            + target.x_min;
                        let max = (target.x_max - target.x_min) * (index + 1) as f64
                            / target.bins.len() as f64
                            + target.x_min;
                        if bin.x_min != Some(min) || bin.x_max != Some(max) {
                            return Err(ObservableError::IncompatibleDefinition);
                        }
                    }
                } else {
                    let minimum = source
                        .discrete_min_bin_id
                        .ok_or(ObservableError::IncompatibleDefinition)?;
                    let mut seen = vec![false; source.bins.len()];
                    for bin in &source.bins {
                        let index = bin
                            .bin_id
                            .and_then(|id| id.checked_sub(minimum))
                            .and_then(|index| usize::try_from(index).ok())
                            .ok_or(ObservableError::IncompatibleDefinition)?;
                        let slot = seen
                            .get_mut(index)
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

    fn moments(self) -> impl Iterator<Item = f64> {
        let correlations = match self {
            Self::Accumulator(source) => &source.correlations,
            Self::Snapshot(source) => &source.correlations,
        };
        correlations
            .rows
            .iter()
            .flatten()
            .chain(
                correlations
                    .aggregates
                    .iter()
                    .map(|aggregate| &aggregate.moment),
            )
            .chain([
                &correlations.in_range_total,
                &correlations.including_flows_total,
            ])
            .map(|moment| moment.total())
    }
    fn counters(self) -> [usize; 3] {
        match self {
            Self::Accumulator(source) => [
                source.statistics.in_range_entry_count + source.statistics.new_in_range_entry_count,
                source.statistics.nan_value_count + source.statistics.new_nan_value_count,
                source.statistics.mitigated_pair_count + source.statistics.new_mitigated_pair_count,
            ],
            Self::Snapshot(source) => [
                source.statistics.in_range_entry_count,
                source.statistics.nan_value_count,
                source.statistics.mitigated_pair_count,
            ],
        }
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
            target.sample_count = target.total_sample_count() + source.samples();
            target.new_sample_count = 0;
            for (index, incoming) in source.bins() {
                let bin = if index < target.bins.len() {
                    &mut target.bins[index]
                } else if index == target.bins.len() {
                    &mut target.underflow_bin
                } else {
                    &mut target.overflow_bin
                };
                BinTotals::from(&*bin)
                    .add(incoming)
                    .expect("preflighted bin")
                    .store(bin);
            }
            let moments = target
                .correlations
                .rows
                .iter_mut()
                .flatten()
                .chain(
                    target
                        .correlations
                        .aggregates
                        .iter_mut()
                        .map(|aggregate| &mut aggregate.moment),
                )
                .chain([
                    &mut target.correlations.in_range_total,
                    &mut target.correlations.including_flows_total,
                ]);
            for (target, source) in moments.zip(source.moments()) {
                *target = Moment::new(target.total() + source);
            }
            let counters = source.counters();
            target.statistics.update_iter();
            target.statistics.in_range_entry_count += counters[0];
            target.statistics.nan_value_count += counters[1];
            target.statistics.mitigated_pair_count += counters[2];
        }
    }
}

impl ObservableAccumulatorBundle {
    pub(crate) fn validate_raw_state(&self) -> Result<()> {
        for histogram in self.histograms.values() {
            let samples = histogram
                .sample_count
                .checked_add(histogram.new_sample_count)
                .ok_or(ObservableError::InvalidCount)?;
            histogram
                .correlations
                .validate_original_layout(histogram.bins.len())?;
            for bin in histogram
                .bins
                .iter()
                .chain([&histogram.underflow_bin, &histogram.overflow_bin])
            {
                bin.entry_count
                    .checked_add(bin.new_entry_count)
                    .ok_or(ObservableError::InvalidCount)?;
                bin.mitigated_fill_count
                    .checked_add(bin.new_mitigated_fill_count)
                    .ok_or(ObservableError::InvalidCount)?;
                BinTotals::from(bin).validate(samples)?;
            }
            for (committed, pending) in [
                (
                    histogram.statistics.in_range_entry_count,
                    histogram.statistics.new_in_range_entry_count,
                ),
                (
                    histogram.statistics.nan_value_count,
                    histogram.statistics.new_nan_value_count,
                ),
                (
                    histogram.statistics.mitigated_pair_count,
                    histogram.statistics.new_mitigated_pair_count,
                ),
            ] {
                let count = committed
                    .checked_add(pending)
                    .ok_or(ObservableError::InvalidCount)?;
                if samples == 0 && count != 0 {
                    return Err(ObservableError::InvalidCount);
                }
            }
            if HistogramSource::Accumulator(histogram)
                .moments()
                .any(|value| !value.is_finite() || (samples == 0 && value != 0.0))
            {
                return Err(ObservableError::InvalidMoments);
            }
            for node in &histogram.correlations.aggregates {
                let sum = histogram.bins[node.start..node.end]
                    .iter()
                    .map(ObservableBinAccumulator::total_sum_weights)
                    .sum();
                BinTotals {
                    sum,
                    square: node.moment.total(),
                    entries: 0,
                    mitigated: 0,
                }
                .validate(samples)?;
            }
            let in_range_sum = histogram
                .bins
                .iter()
                .map(ObservableBinAccumulator::total_sum_weights)
                .sum::<f64>();
            let flow_sum = histogram.underflow_bin.total_sum_weights()
                + histogram.overflow_bin.total_sum_weights();
            for (sum, square) in [
                (in_range_sum, histogram.correlations.in_range_total.total()),
                (
                    in_range_sum + flow_sum,
                    histogram.correlations.including_flows_total.total(),
                ),
            ] {
                BinTotals {
                    sum,
                    square,
                    entries: 0,
                    mitigated: 0,
                }
                .validate(samples)?;
            }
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
            source.compatible(target)?;
            let samples = target
                .total_sample_count()
                .checked_add(source.samples())
                .ok_or(ObservableError::InvalidCount)?;
            for (index, incoming) in source.bins() {
                incoming.validate(source.samples())?;
                HistogramSource::Accumulator(target)
                    .bin(index)
                    .add(incoming)?
                    .validate(samples)?;
            }
            for (left, right) in HistogramSource::Accumulator(target)
                .moments()
                .zip(source.moments())
            {
                Arithmetic::sum(left, right)?;
            }
            for (left, right) in HistogramSource::Accumulator(target)
                .counters()
                .into_iter()
                .zip(source.counters())
            {
                left.checked_add(right)
                    .ok_or(ObservableError::InvalidCount)?;
            }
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
            }
            for cross in &mut histogram.cross_moments {
                cross.sum_products = (cross.sum_products * coefficient) * coefficient;
            }
            for dyadic in &mut histogram.dyadic_moments {
                dyadic.sum_weights_squared =
                    (dyadic.sum_weights_squared * coefficient) * coefficient;
            }
            histogram.in_range_sum_squared =
                (histogram.in_range_sum_squared * coefficient) * coefficient;
            histogram.including_flows_sum_squared =
                (histogram.including_flows_sum_squared * coefficient) * coefficient;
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
    /// The scratch storage contains only touched sparse statistics, not a receiver
    /// clone. See [`Self::remove_delta`] for ownership and numerical guarantees.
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
            if let Some(update) = update {
                for incoming in &update.bins {
                    let old = HistogramSource::Accumulator(state).bin(incoming.index);
                    bins.insert(
                        incoming.index,
                        old.remove(
                            BinTotals {
                                sum: incoming.sum_weights,
                                square: incoming.sum_weights_squared,
                                entries: incoming.entry_count,
                                mitigated: incoming.mitigated_fill_count,
                            },
                            samples,
                        )?,
                    );
                }
            }
            for (index, bin) in state
                .bins
                .iter()
                .chain([&state.underflow_bin, &state.overflow_bin])
                .enumerate()
            {
                bins.get(&index)
                    .copied()
                    .unwrap_or_else(|| bin.into())
                    .validate(samples)?;
            }
            let cross = update
                .into_iter()
                .flat_map(|update| &update.cross_moments)
                .map(|moment| {
                    let value = Arithmetic::sum(
                        state.correlations.rows[moment.left][moment.right - moment.left - 1]
                            .total(),
                        -moment.sum_products,
                    )?;
                    if samples == 0 && value != 0.0 {
                        return Err(ObservableError::RebuildRequired);
                    }
                    Ok((moment.left, moment.right, value))
                })
                .collect::<Result<Vec<_>>>()?;
            let dyadic = update
                .into_iter()
                .flat_map(|update| &update.dyadic_moments)
                .map(|moment| {
                    let value = Arithmetic::subtract_nonnegative(
                        state.correlations.aggregates[moment.node - 1]
                            .moment
                            .total(),
                        moment.sum_weights_squared,
                    )?;
                    Ok((moment.node, value))
                })
                .collect::<Result<Vec<_>>>()?;
            for (index, aggregate) in state.correlations.aggregates.iter().enumerate() {
                let square = dyadic
                    .binary_search_by_key(&(index + 1), |(node, _)| *node)
                    .map_or_else(|_| aggregate.moment.total(), |position| dyadic[position].1);
                let sum = (aggregate.start..aggregate.end)
                    .map(|index| {
                        bins.get(&index)
                            .copied()
                            .unwrap_or_else(|| HistogramSource::Accumulator(state).bin(index))
                            .sum
                    })
                    .sum();
                BinTotals {
                    sum,
                    square,
                    entries: 0,
                    mitigated: 0,
                }
                .validate(samples)?;
            }
            for (left, row) in state.correlations.rows.iter().enumerate() {
                for (offset, moment) in row.iter().enumerate() {
                    let right = left + offset + 1;
                    let value = cross
                        .binary_search_by_key(&(left, right), |(left, right, _)| (*left, *right))
                        .map_or_else(|_| moment.total(), |position| cross[position].2);
                    let left_bin = bins
                        .get(&left)
                        .copied()
                        .unwrap_or_else(|| HistogramSource::Accumulator(state).bin(left));
                    let right_bin = bins
                        .get(&right)
                        .copied()
                        .unwrap_or_else(|| HistogramSource::Accumulator(state).bin(right));
                    let bound = left_bin.square.sqrt() * right_bin.square.sqrt();
                    let tolerance = 32.0 * f64::EPSILON * bound.max(value.abs());
                    if !value.is_finite()
                        || value.abs() > bound + tolerance
                        || (samples == 0 && value != 0.0)
                    {
                        return Err(ObservableError::RebuildRequired);
                    }
                }
            }
            let in_range = Arithmetic::subtract_nonnegative(
                state.correlations.in_range_total.total(),
                update.map_or(0.0, |update| update.in_range_sum_squared),
            )?;
            let including_flows = Arithmetic::subtract_nonnegative(
                state.correlations.including_flows_total.total(),
                update.map_or(0.0, |update| update.including_flows_sum_squared),
            )?;
            let remaining_sum = (0..state.bins.len())
                .map(|index| {
                    bins.get(&index)
                        .copied()
                        .unwrap_or_else(|| HistogramSource::Accumulator(state).bin(index))
                        .sum
                })
                .sum::<f64>();
            let flow_sum = (state.bins.len()..state.bins.len() + 2)
                .map(|index| {
                    bins.get(&index)
                        .copied()
                        .unwrap_or_else(|| HistogramSource::Accumulator(state).bin(index))
                        .sum
                })
                .sum::<f64>();
            BinTotals {
                sum: remaining_sum,
                square: in_range,
                entries: 0,
                mitigated: 0,
            }
            .validate(samples)?;
            BinTotals {
                sum: remaining_sum + flow_sum,
                square: including_flows,
                entries: 0,
                mitigated: 0,
            }
            .validate(samples)?;
            let old_counts = HistogramSource::Accumulator(state).counters();
            let new_counts = update.map_or([0; 3], |update| {
                [
                    update.statistics.in_range_entry_count,
                    update.statistics.nan_value_count,
                    update.statistics.mitigated_pair_count,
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
                    mitigated_pair_count: counts[2],
                },
            });
        }
        Ok(PreparedRawRemoval {
            receiver: self,
            histograms: prepared,
        })
    }
}

impl HistogramSnapshot {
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
        let mut left = self.bins.iter().collect::<Vec<_>>();
        let mut right = other.bins.iter().collect::<Vec<_>>();
        if self.kind == HistogramSnapshotKind::Discrete {
            left.sort_by_key(|bin| bin.bin_id);
            right.sort_by_key(|bin| bin.bin_id);
        }
        for (left, right) in left
            .into_iter()
            .chain([&self.underflow_bin, &self.overflow_bin])
            .zip(
                right
                    .into_iter()
                    .chain([&other.underflow_bin, &other.overflow_bin]),
            )
        {
            BinTotals::from(left).validate(self.sample_count)?;
            BinTotals::from(right).validate(other.sample_count)?;
            BinTotals::from(left).add(right.into())?.validate(samples)?;
        }
        for (left, right) in HistogramSource::Snapshot(self)
            .moments()
            .zip(HistogramSource::Snapshot(other).moments())
        {
            Arithmetic::sum(left, right)?;
        }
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
    cross: Vec<(usize, usize, f64)>,
    dyadic: Vec<(usize, f64)>,
    in_range: f64,
    including_flows: f64,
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
                state.correlations.rows[left][right - left - 1] = Moment::new(value);
            }
            for (node, value) in update.dyadic {
                state.correlations.aggregates[node - 1].moment = Moment::new(value);
            }
            state.correlations.in_range_total = Moment::new(update.in_range);
            state.correlations.including_flows_total = Moment::new(update.including_flows);
            state.statistics.update_iter();
            state.statistics.in_range_entry_count = update.statistics.in_range_entry_count;
            state.statistics.nan_value_count = update.statistics.nan_value_count;
            state.statistics.mitigated_pair_count = update.statistics.mitigated_pair_count;
        }
    }
}
