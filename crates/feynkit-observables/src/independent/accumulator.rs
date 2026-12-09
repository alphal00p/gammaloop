use super::layout::{
    EstimateHistogramLayout, EstimateStatistic, IndependentEstimateContribution,
    IndependentEstimateLayout, NormalizedHistogram, VERSION,
};
use super::numbers::{EstimateValue, Sum};
use crate::{
    HistogramSnapshotKind, IndependentEstimate, ObservableError, RebinningDescriptor, Result,
};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::collections::btree_map::Entry;
use std::ops::Range;

/// Mutable sum of independent population estimates, using compensated arithmetic.
/// Storage scales with the fixed statistical layout, never with the child count.
/// For coefficient c, means scale by c and estimate covariances by c². There is
/// deliberately no pooled sample count. Independence is the caller's assertion.
///
/// Removal requires the exact contribution previously included once, including
/// its coefficient. Numerical moments cannot prove membership. Rebuild sequentially
/// when an old snapshot is unavailable or numerical cancellation is unacceptable.
/// The reported roundoff bound excludes errors already present in source estimates.
///
/// ```
/// use feynkit_observables::{IndependentEstimateLayout, ObservableSnapshotBundle};
/// let child = ObservableSnapshotBundle::default();
/// let layout = IndependentEstimateLayout::from_snapshots([&child])?;
/// let old = layout.contribution(&child, -2.0)?;
/// let new = layout.contribution(&child, 3.0)?;
/// let mut baseline = layout.into_accumulator()?;
/// baseline.add_contribution(&old)?;
/// baseline.replace_contribution(&old, &new)?;
/// let complete = baseline.clone();
/// assert_eq!(complete.contributor_count(), 1);
/// baseline.remove_contribution(&new)?;
/// assert_eq!(baseline.contributor_count(), 0);
/// # Ok::<(), feynkit_observables::ObservableError>(())
/// ```
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "Checkpoint")]
pub struct IndependentEstimateAccumulator {
    version: u32,
    layout: IndependentEstimateLayout,
    layout_id: [u8; 32],
    contributors: usize,
    histograms: BTreeMap<String, IndependentHistogram>,
}

#[derive(Deserialize)]
struct Checkpoint {
    version: u32,
    layout: IndependentEstimateLayout,
    layout_id: [u8; 32],
    contributors: usize,
    histograms: BTreeMap<String, IndependentHistogram>,
}

impl TryFrom<Checkpoint> for IndependentEstimateAccumulator {
    type Error = ObservableError;
    fn try_from(checkpoint: Checkpoint) -> Result<Self> {
        let accumulator = Self {
            version: checkpoint.version,
            layout: checkpoint.layout,
            layout_id: checkpoint.layout_id,
            contributors: checkpoint.contributors,
            histograms: checkpoint.histograms,
        };
        accumulator.validate()?;
        Ok(accumulator)
    }
}

impl IndependentEstimateAccumulator {
    pub(super) fn new(layout: IndependentEstimateLayout) -> Result<Self> {
        for histogram in layout.histograms.values() {
            histogram.validate()?;
        }
        let histograms = layout
            .histograms
            .iter()
            .map(|(name, layout)| {
                (
                    name.clone(),
                    IndependentHistogram {
                        layout: layout.clone(),
                        contributors: 0,
                        present: 0,
                        means: vec![Sum::default(); layout.bins.len() + 2],
                        statistics: vec![Sum::default(); layout.statistics.len()],
                    },
                )
            })
            .collect();
        Ok(Self {
            version: VERSION,
            layout_id: layout.id()?,
            layout,
            contributors: 0,
            histograms,
        })
    }

    /// Fixed input layout, usable to normalize subsequent children; see the type example.
    pub fn layout(&self) -> &IndependentEstimateLayout {
        &self.layout
    }
    /// Number of independent populations, not draws; see the type example.
    pub fn contributor_count(&self) -> usize {
        self.contributors
    }
    /// Borrow numerical histograms by stable observable name; see [`IndependentHistogram::bin`].
    pub fn histograms(&self) -> &BTreeMap<String, IndependentHistogram> {
        &self.histograms
    }

    fn validate(&self) -> Result<()> {
        if self.version != VERSION
            || self.layout_id != self.layout.id()?
            || self.histograms.keys().ne(self.layout.histograms.keys())
        {
            return Err(ObservableError::IncompatibleDefinition);
        }
        for (name, histogram) in &self.histograms {
            if histogram.layout != self.layout.histograms[name]
                || histogram.contributors != self.contributors
            {
                return Err(ObservableError::IncompatibleDefinition);
            }
            histogram.validate()?;
        }
        Ok(())
    }

    /// Add an independent normalized population. See the type-level workflow.
    ///
    /// # Errors
    /// Rejects incompatible input, overflow or invalid statistics without mutation.
    pub fn add_contribution(
        &mut self,
        contribution: &IndependentEstimateContribution,
    ) -> Result<()> {
        self.prepare_update(None, Some(contribution))?.commit();
        Ok(())
    }

    /// Remove an exact old contribution, not its negative-weight counterpart.
    /// Caller-owned membership is required; see the type-level contract.
    ///
    /// # Errors
    /// Failure, including underflow or material negative variance, is atomic.
    pub fn remove_contribution(
        &mut self,
        contribution: &IndependentEstimateContribution,
    ) -> Result<()> {
        self.prepare_update(Some(contribution), None)?.commit();
        Ok(())
    }

    /// Atomically remove old and add new, with no partially updated state on error.
    /// See the type-level workflow. New and old must share the fixed target layout.
    ///
    /// # Errors
    /// Reports all input, counter and numerical failures before mutation.
    pub fn replace_contribution(
        &mut self,
        old: &IndependentEstimateContribution,
        new: &IndependentEstimateContribution,
    ) -> Result<()> {
        self.prepare_update(Some(old), Some(new))?.commit();
        Ok(())
    }

    /// Preflight an add, remove or replacement. Dropping the preparation is a no-op.
    /// Use this to coordinate other application updates without copying histograms.
    /// See [`Self::replace_contribution`] for the immediate form.
    ///
    /// # Errors
    /// Rejects empty updates, invalid input and numerical/counter failures atomically.
    pub fn prepare_update<'update>(
        &'update mut self,
        remove: Option<&'update IndependentEstimateContribution>,
        add: Option<&'update IndependentEstimateContribution>,
    ) -> Result<PreparedEstimateUpdate<'update>> {
        if remove.is_none() && add.is_none() {
            return Err(ObservableError::InvalidContribution(
                "empty estimate update".into(),
            ));
        }
        for contribution in remove.into_iter().chain(add) {
            contribution.validate(&self.layout, self.layout_id)?;
        }
        let contributors = self
            .contributors
            .checked_sub(usize::from(remove.is_some()))
            .and_then(|count| count.checked_add(usize::from(add.is_some())))
            .ok_or(ObservableError::InvalidCount)?;
        for (name, histogram) in &self.histograms {
            histogram.check_update(
                remove.map(|contribution| &contribution.histograms[name]),
                add.map(|contribution| &contribution.histograms[name]),
                contributors,
            )?;
        }
        Ok(PreparedEstimateUpdate {
            receiver: self,
            remove,
            add,
            contributors,
        })
    }
}

/// An exclusive, preflighted numerical transaction. See
/// [`IndependentEstimateAccumulator::prepare_update`]. It contains no child copies.
#[derive(Debug)]
#[must_use = "commit the update or drop it without changing the aggregate"]
pub struct PreparedEstimateUpdate<'update> {
    receiver: &'update mut IndependentEstimateAccumulator,
    remove: Option<&'update IndependentEstimateContribution>,
    add: Option<&'update IndependentEstimateContribution>,
    contributors: usize,
}

impl PreparedEstimateUpdate<'_> {
    /// Commit without allocation or further fallible input validation.
    /// See [`IndependentEstimateAccumulator::prepare_update`].
    pub fn commit(self) {
        for (name, histogram) in &mut self.receiver.histograms {
            let remove = self
                .remove
                .map(|contribution| &contribution.histograms[name]);
            let add = self.add.map(|contribution| &contribution.histograms[name]);
            histogram.present = histogram
                .updated_present(remove, add)
                .expect("preflighted presence counters");
            for (index, mean) in histogram.means.iter_mut().enumerate() {
                *mean = mean
                    .updated(
                        remove.and_then(|histogram| histogram.means[index]),
                        add.and_then(|histogram| histogram.means[index]),
                        self.contributors,
                        false,
                    )
                    .expect("preflighted mean");
            }
            for (index, statistic) in histogram.statistics.iter_mut().enumerate() {
                *statistic = statistic
                    .updated(
                        remove.and_then(|histogram| histogram.statistics[index]),
                        add.and_then(|histogram| histogram.statistics[index]),
                        self.contributors,
                        histogram.layout.statistics[index].nonnegative(),
                    )
                    .expect("preflighted covariance");
            }
            histogram.contributors = self.contributors;
        }
        self.receiver.contributors = self.contributors;
    }
}

/// Normalized aggregate histogram, with no raw-sample denominator. Rebinning
/// returns a fresh analysis object; it cannot be resumed as a raw accumulator.
/// Query indices follow canonical bin order, with B/B+1 for flow bins.
/// See [`IndependentEstimateAccumulator`] for construction.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IndependentHistogram {
    layout: EstimateHistogramLayout,
    contributors: usize,
    present: usize,
    means: Vec<Sum>,
    statistics: Vec<Sum>,
}

impl IndependentHistogram {
    /// Inspect the retained bin semantics and estimator; see [`Self::bin`].
    pub fn layout(&self) -> &EstimateHistogramLayout {
        &self.layout
    }
    /// Source histograms present, distinct from known means/errors; see [`Self::bin`].
    pub fn present_contributors(&self) -> usize {
        self.present
    }

    fn validate(&self) -> Result<()> {
        self.layout.validate()?;
        if self.present > self.contributors
            || self.means.len() != self.layout.bins.len() + 2
            || self.statistics.len() != self.layout.statistics.len()
        {
            return Err(ObservableError::InvalidCount);
        }
        for mean in &self.means {
            mean.validate(self.contributors, false)?;
        }
        for (statistic, key) in self.statistics.iter().zip(&self.layout.statistics) {
            statistic.validate(self.contributors, key.nonnegative())?;
        }
        Ok(())
    }

    fn updated_present(
        &self,
        remove: Option<&NormalizedHistogram>,
        add: Option<&NormalizedHistogram>,
    ) -> Result<usize> {
        self.present
            .checked_sub(usize::from(
                remove.is_some_and(|histogram| histogram.present),
            ))
            .and_then(|count| {
                count.checked_add(usize::from(add.is_some_and(|histogram| histogram.present)))
            })
            .ok_or(ObservableError::InvalidCount)
    }

    fn check_update(
        &self,
        remove: Option<&NormalizedHistogram>,
        add: Option<&NormalizedHistogram>,
        contributors: usize,
    ) -> Result<()> {
        if self.updated_present(remove, add)? > contributors {
            return Err(ObservableError::InvalidCount);
        }
        for (index, mean) in self.means.iter().enumerate() {
            mean.updated(
                remove.and_then(|histogram| histogram.means[index]),
                add.and_then(|histogram| histogram.means[index]),
                contributors,
                false,
            )?;
        }
        for (index, statistic) in self.statistics.iter().enumerate() {
            statistic.updated(
                remove.and_then(|histogram| histogram.statistics[index]),
                add.and_then(|histogram| histogram.statistics[index]),
                contributors,
                self.layout.statistics[index].nonnegative(),
            )?;
        }
        Ok(())
    }

    fn statistic(&self, key: &EstimateStatistic) -> Option<Sum> {
        self.layout
            .statistics
            .binary_search(key)
            .ok()
            .and_then(|index| self.statistics.get(index).copied())
    }

    /// Mean plus marginal standard error, with unknown values preserved.
    /// See [`IndependentEstimateAccumulator`] for constructing a campaign.
    ///
    /// # Errors
    /// Rejects out-of-range indices and malformed deserialized state.
    pub fn bin(&self, index: usize) -> Result<IndependentEstimate> {
        let mean = self.mean(index)?;
        let variance = self.covariance(index, index)?;
        Ok(IndependentEstimate {
            mean: mean.value,
            error: variance.value.map(f64::sqrt),
        })
    }

    /// Mean with coverage and roundoff accounting; see [`Self::bin`].
    ///
    /// # Errors
    /// Rejects out-of-range indices or invalid stored arithmetic.
    pub fn mean(&self, index: usize) -> Result<EstimateValue> {
        let mean = self.means.get(index).ok_or_else(|| {
            ObservableError::InvalidDefinition("bin index outside histogram".into())
        })?;
        mean.validate(self.contributors, false)?;
        Ok(mean.value(self.contributors, false))
    }

    /// Estimate covariance, never silently zero when unrecorded. Availability is
    /// reversible when unknown contributors are removed. See [`Self::bin`].
    ///
    /// # Errors
    /// Rejects invalid indices and covariance outside the target layout.
    pub fn covariance(&self, left: usize, right: usize) -> Result<EstimateValue> {
        let statistic = self.covariance_sum(left, right)?;
        statistic.validate(self.contributors, left == right)?;
        Ok(statistic.value(self.contributors, left == right))
    }

    fn covariance_sum(&self, left: usize, right: usize) -> Result<Sum> {
        if left >= self.means.len() || right >= self.means.len() {
            return Err(ObservableError::InvalidDefinition(
                "bin index outside histogram".into(),
            ));
        }
        let (left, right) = (left.min(right), left.max(right));
        let recorded = self.statistic(&EstimateStatistic::Covariance { left, right });
        if let Some(value) = recorded
            && value
                .value(self.contributors, left == right)
                .value
                .is_some()
        {
            return Ok(value);
        }
        if right == left + 1
            && right < self.layout.bins.len()
            && let Some(range) = self.statistic(&EstimateStatistic::RangeVariance {
                start: left,
                end: right + 1,
            })
        {
            let inferred = Sum::combined(
                [
                    (range, 0.5),
                    (self.diagonal(left)?, -0.5),
                    (self.diagonal(right)?, -0.5),
                ],
                self.contributors,
                false,
            )?;
            if inferred.value(self.contributors, false).value.is_some() || recorded.is_none() {
                return Ok(inferred);
            }
        }
        recorded.ok_or(ObservableError::MissingCovariance { left, right })
    }

    fn diagonal(&self, index: usize) -> Result<Sum> {
        self.statistic(&EstimateStatistic::Covariance {
            left: index,
            right: index,
        })
        .ok_or(ObservableError::InvalidMoments)
    }

    fn range_variance(&self, range: Range<usize>) -> Result<Sum> {
        if range.is_empty() || range.end > self.layout.bins.len() {
            return Err(ObservableError::InvalidDefinition(
                "invalid integral range".into(),
            ));
        }
        if range.len() == 1 {
            return self.diagonal(range.start);
        }
        if let Some(value) = self.statistic(&EstimateStatistic::RangeVariance {
            start: range.start,
            end: range.end,
        }) && value.value(self.contributors, true).value.is_some()
        {
            return Ok(value);
        }
        let mut values = Vec::new();
        for left in range.clone() {
            values.push((self.diagonal(left)?, 1.0));
            for right in left + 1..range.end {
                let Ok(cross) = self.covariance_sum(left, right) else {
                    return self
                        .statistic(&EstimateStatistic::RangeVariance {
                            start: range.start,
                            end: range.end,
                        })
                        .ok_or(ObservableError::UnsupportedRebinning {
                            start: range.start,
                            end: range.end,
                        });
                };
                values.push((cross, 2.0));
            }
        }
        Sum::combined(values, self.contributors, true)
    }

    /// Integral of canonical in-range bins, retaining available range variances
    /// even when individual cross-bin covariances were not recorded.
    /// See [`Self::rebin_at`].
    ///
    /// # Errors
    /// Rejects invalid ranges, missing coverage and invalid numerical state.
    pub fn integral(&self, range: Range<usize>) -> Result<IndependentEstimate> {
        self.validate()?;
        let variance = self
            .range_variance(range.clone())?
            .value(self.contributors, true);
        let mean = Sum::combined(
            self.means[range].iter().map(|mean| (*mean, 1.0)),
            self.contributors,
            false,
        )?
        .value(self.contributors, false);
        Ok(IndependentEstimate {
            mean: mean.value,
            error: variance.value.map(f64::sqrt),
        })
    }

    /// Integral including flows; see [`Self::integral`].
    ///
    /// # Errors
    /// Rejects invalid state or absent integral coverage.
    pub fn integral_including_flows(&self) -> Result<IndependentEstimate> {
        self.validate()?;
        let variance = self
            .statistic(&EstimateStatistic::IncludingFlowsVariance)
            .ok_or(ObservableError::InvalidMoments)?;
        let mean = Sum::combined(
            self.means.iter().map(|mean| (*mean, 1.0)),
            self.contributors,
            false,
        )?;
        Ok(IndependentEstimate {
            mean: mean.value(self.contributors, false).value,
            error: variance.value(self.contributors, true).value.map(f64::sqrt),
        })
    }

    /// Describe currently available exact rebinning, not merely target coverage.
    /// Unknown contributors can reduce it; removing them can restore it.
    /// See [`Self::rebin_at`].
    pub fn rebinning_descriptor(&self) -> RebinningDescriptor {
        let bins = self.layout.bins.len();
        let rows = (0..bins + 2)
            .map(|left| {
                (left + 1..bins + 2)
                    .take_while(|&right| {
                        self.covariance(left, right)
                            .is_ok_and(|statistic| statistic.value.is_some())
                    })
                    .count()
            })
            .collect::<Vec<_>>();
        let ranges = self
            .layout
            .statistics
            .iter()
            .zip(&self.statistics)
            .filter_map(|(key, value)| match key {
                EstimateStatistic::RangeVariance { start, end }
                    if value.value(self.contributors, true).value.is_some() =>
                {
                    Some(*start..*end)
                }
                _ => None,
            })
            .collect();
        let known_diagonals = (0..bins)
            .map(|index| {
                self.covariance(index, index)
                    .is_ok_and(|value| value.value.is_some())
            })
            .collect::<Vec<_>>();
        RebinningDescriptor::from_coverage(
            self.layout.kind,
            bins,
            &rows,
            ranges,
            Some(&known_diagonals),
        )
    }

    /// Return a fresh normalized histogram on a coarser continuous grid, preserving
    /// all supported cross/range/flow statistics. Coarsening requires known exact
    /// variances; the identity partition preserves uncertainty availability unchanged.
    /// The source is unchanged; display/rebin objects are not campaign memberships.
    /// See [`Self::rebinning_descriptor`] to discover valid partitions.
    ///
    /// # Errors
    /// Rejects invalid partitions, discrete grouping and unavailable exact errors.
    pub fn rebin_at(&self, boundaries: &[usize]) -> Result<Self> {
        self.validate()?;
        let old_count = self.layout.bins.len();
        if self.layout.kind == HistogramSnapshotKind::Continuous
            && boundaries.iter().copied().eq(0..=old_count)
        {
            return Ok(self.clone());
        }
        self.rebinning_descriptor().check_boundaries(boundaries)?;
        let new_count = boundaries.len() - 1;
        let ranges = boundaries
            .windows(2)
            .map(|pair| pair[0]..pair[1])
            .chain([old_count..old_count + 1, old_count + 1..old_count + 2])
            .collect::<Vec<_>>();
        let means = ranges
            .iter()
            .map(|range| {
                Sum::combined(
                    self.means[range.clone()].iter().map(|mean| (*mean, 1.0)),
                    self.contributors,
                    false,
                )
            })
            .collect::<Result<_>>()?;
        let mut moments = BTreeMap::new();
        for (index, range) in ranges.iter().enumerate() {
            let variance = if index < new_count {
                self.range_variance(range.clone())?
            } else {
                self.diagonal(range.start)?
            };
            if index < new_count && variance.value(self.contributors, true).value.is_none() {
                return Err(ObservableError::UnsupportedRebinning {
                    start: range.start,
                    end: range.end,
                });
            }
            moments.insert(
                EstimateStatistic::Covariance {
                    left: index,
                    right: index,
                },
                variance,
            );
        }
        let mut destinations = vec![0; old_count + 2];
        for (index, range) in ranges.iter().enumerate() {
            destinations[range.clone()].fill(index);
        }
        let mut pairs = BTreeMap::<(usize, usize), (Sum, usize)>::new();
        for (key, value) in self.layout.statistics.iter().zip(&self.statistics) {
            if let EstimateStatistic::Covariance { left, right } = key {
                let destination = (destinations[*left], destinations[*right]);
                if destination.0 != destination.1 {
                    match pairs.entry(destination) {
                        Entry::Vacant(entry) => {
                            entry.insert((*value, 1));
                        }
                        Entry::Occupied(mut entry) => {
                            let (sum, count) = entry.get_mut();
                            *sum = Sum::combined(
                                [(*sum, 1.0), (*value, 1.0)],
                                self.contributors,
                                false,
                            )?;
                            *count += 1;
                        }
                    }
                }
            }
        }
        for ((left, right), (value, count)) in pairs {
            let required = ranges[left]
                .len()
                .checked_mul(ranges[right].len())
                .ok_or(ObservableError::InvalidCount)?;
            if count == required {
                moments.insert(EstimateStatistic::Covariance { left, right }, value);
            }
        }
        for (key, value) in self.layout.statistics.iter().zip(&self.statistics) {
            match key {
                EstimateStatistic::RangeVariance { start, end } => {
                    if let (Ok(start), Ok(end)) = (
                        boundaries.binary_search(start),
                        boundaries.binary_search(end),
                    ) {
                        moments.insert(EstimateStatistic::RangeVariance { start, end }, *value);
                    }
                }
                EstimateStatistic::IncludingFlowsVariance => {
                    moments.insert(key.clone(), *value);
                }
                _ => {}
            }
        }
        let bins = boundaries
            .windows(2)
            .map(|pair| {
                let mut bin = self.layout.bins[pair[0]].clone();
                bin.x_max = self.layout.bins[pair[1] - 1].x_max;
                bin
            })
            .collect();
        let (statistics_keys, statistics) = moments.into_iter().unzip();
        Ok(Self {
            layout: EstimateHistogramLayout {
                bins,
                statistics: statistics_keys,
                kind: self.layout.kind,
                title: self.layout.title.clone(),
                phase: self.layout.phase,
                value_transform: self.layout.value_transform,
                include_upper_edge: self.layout.include_upper_edge,
                estimator: self.layout.estimator,
                semantic_id: self.layout.semantic_id,
                original_bin_count: self.layout.original_bin_count,
            },
            means,
            statistics,
            contributors: self.contributors,
            present: self.present,
        })
    }
}
