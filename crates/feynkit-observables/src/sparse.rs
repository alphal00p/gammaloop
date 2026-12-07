//! Sparse sample contributions and addable batch sufficient statistics.

use crate::definition::PROTOCOL_VERSION;
use crate::pending::PendingMoments;
use crate::processing::GroupBinContribution;
use crate::{
    CovarianceMode, HistogramAccumulatorState, HistogramDefinition, HistogramEstimator,
    HistogramStatisticsSnapshot, ObservableAccumulatorBundle, ObservableBundleDefinition,
    ObservableDefinitionId, ObservableError, ObservableStorageUsage, Result,
};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::mem;

/// One bin's complete sample contribution, after weighting and transformations.
/// Flow bins use indices B and B+1. See [`ObservableSample`] for usage.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct BinContribution {
    pub index: usize,
    pub weight: f64,
    pub entry_count: usize,
    pub mitigated_fill_count: usize,
}

impl BinContribution {
    pub(crate) fn new(index: usize, contribution: &GroupBinContribution) -> Self {
        Self {
            index,
            weight: contribution.projected_weight,
            entry_count: contribution.entry_count,
            mitigated_fill_count: contribution.mitigated_fill_count,
        }
    }
}

/// Sparse entries and diagnostics for one observable in one independent draw.
/// Observable indices follow the definition's sorted names, never display ordering.
/// See [`ObservableSample`] for a complete sample example.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct HistogramSample {
    pub observable_index: usize,
    pub bins: Vec<BinContribution>,
    pub statistics: HistogramStatisticsSnapshot,
}

impl HistogramSample {
    fn validate(&self, bin_count: usize) -> Result<()> {
        if self
            .bins
            .windows(2)
            .any(|pair| pair[0].index >= pair[1].index)
            || self.bins.iter().any(|bin| {
                bin.index >= bin_count + 2
                    || !bin.weight.is_finite()
                    || bin.mitigated_fill_count > bin.entry_count
            })
        {
            return Err(ObservableError::InvalidContribution(
                "sample bins must be finite, unique, sorted, in range, and have consistent counters".into(),
            ));
        }
        let entries = self
            .bins
            .iter()
            .filter(|bin| bin.index < bin_count)
            .try_fold(0usize, |count, bin| {
                count
                    .checked_add(bin.entry_count)
                    .ok_or(ObservableError::InvalidCount)
            })?;
        if entries != self.statistics.in_range_entry_count {
            return Err(ObservableError::InvalidContribution(
                "in-range entry count does not match sample bins".into(),
            ));
        }
        Ok(())
    }

    pub(crate) fn smooth(&mut self, bin_count: usize, estimator: HistogramEstimator) {
        let HistogramEstimator::LocalSmoothing { lambda } = estimator else {
            return;
        };
        let mut expanded = Vec::with_capacity(self.bins.len().saturating_mul(3));
        for bin in self.bins.drain(..) {
            if bin.index >= bin_count {
                expanded.push(bin);
                continue;
            }
            let left = bin.index > 0;
            let right = bin.index + 1 < bin_count;
            if left {
                expanded.push(BinContribution {
                    index: bin.index - 1,
                    weight: lambda * bin.weight,
                    ..BinContribution::default()
                });
            }
            if right {
                expanded.push(BinContribution {
                    index: bin.index + 1,
                    weight: lambda * bin.weight,
                    ..BinContribution::default()
                });
            }
            expanded.push(BinContribution {
                weight: (1.0 - lambda * (usize::from(left) + usize::from(right)) as f64)
                    * bin.weight,
                ..bin
            });
        }
        expanded.sort_by_key(|bin| bin.index);
        for bin in expanded {
            if let Some(previous) = self.bins.last_mut()
                && previous.index == bin.index
            {
                previous.weight += bin.weight;
                previous.entry_count += bin.entry_count;
                previous.mitigated_fill_count += bin.mitigated_fill_count;
            } else {
                self.bins.push(bin);
            }
        }
        self.bins.retain(|bin| {
            bin.weight != 0.0 || bin.entry_count != 0 || bin.mitigated_fill_count != 0
        });
    }
}

/// Prepared sparse contributions, counted as one independent draw on accumulation.
/// Complete-group fragments of the same draw must first be assembled with
/// [`ObservableBundleDefinition::combine_same_draw`]. Empty histograms still count
/// as one sample. Group boundaries have already served legacy mitigation and
/// cannot be reconstructed here.
///
/// ```
/// use feynkit_observables::{EventProcessingSettings, ObservableBundleDefinition};
/// let definition = ObservableBundleDefinition::new(&EventProcessingSettings::default())?;
/// let mut worker = definition.worker();
/// let sample = worker.prepare_sample(&Vec::new(), &1.0_f64)?;
/// let mut accumulator = definition.accumulator();
/// accumulator.accumulate_sample(&sample)?;
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ObservableSample {
    pub(crate) version: u32,
    pub(crate) definition_id: ObservableDefinitionId,
    pub(crate) histograms: Vec<HistogramSample>,
}

impl ObservableSample {
    /// Bind already weighted, sorted contributions to a definition, without copying
    /// their vectors or applying event processing again. Empty input is one draw.
    ///
    /// ```
    /// use feynkit_observables::{ObservableBundleDefinition, ObservableSample};
    /// let definition = ObservableBundleDefinition::default();
    /// let sample = ObservableSample::new(&definition, Vec::new())?;
    /// sample.validate(&definition)?;
    /// # Ok::<(), feynkit_observables::ObservableError>(())
    /// ```
    ///
    /// # Errors
    /// Rejects unordered/duplicate indices, nonfinite weights and invalid counters.
    pub fn new(
        definition: &ObservableBundleDefinition,
        histograms: Vec<HistogramSample>,
    ) -> Result<Self> {
        let sample = Self {
            version: PROTOCOL_VERSION,
            definition_id: definition.id(),
            histograms,
        };
        sample.validate(definition)?;
        Ok(sample)
    }

    /// Check a prepared draw without allocations or formation of second moments.
    /// See [`Self::new`]. Accumulation additionally checks numerical overflow.
    ///
    /// # Errors
    /// Rejects another definition, malformed indices, nonfinite weights or counters.
    pub fn validate(&self, definition: &ObservableBundleDefinition) -> Result<()> {
        self.validate_header(definition)?;
        let mut layouts = definition.histograms().enumerate();
        for histogram in &self.histograms {
            let (_, (_, layout)) = layouts
                .find(|(index, _)| *index == histogram.observable_index)
                .ok_or_else(|| {
                    ObservableError::InvalidContribution("unknown observable index".into())
                })?;
            histogram.validate(layout.n_bins)?;
        }
        Ok(())
    }

    fn validate_header(&self, definition: &ObservableBundleDefinition) -> Result<()> {
        if self.version != PROTOCOL_VERSION || self.definition_id != definition.id() {
            return Err(ObservableError::IncompatibleDefinition);
        }
        if self
            .histograms
            .windows(2)
            .any(|pair| pair[0].observable_index >= pair[1].observable_index)
        {
            return Err(ObservableError::InvalidContribution(
                "sample observable indices must be unique and sorted".into(),
            ));
        }
        Ok(())
    }

    /// Identify the resolved program for routing; see [`ObservableBundleDefinition::id`].
    pub fn definition_id(&self) -> ObservableDefinitionId {
        self.definition_id
    }
    /// Inspect complete per-observable contributions; see the type-level example.
    pub fn histograms(&self) -> &[HistogramSample] {
        &self.histograms
    }
}

/// Addable moments for one touched bin. A zero weight sum does not imply a zero
/// second moment. See [`ObservableBatchDelta`] for the transport contract.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct BinMomentDelta {
    pub index: usize,
    pub sum_weights: f64,
    pub sum_weights_squared: f64,
    pub entry_count: usize,
    pub mitigated_fill_count: usize,
}

/// A recorded raw cross-product sum, not a centered covariance.
/// See [`ObservableBatchDelta`] for the sparse omission convention.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CrossMomentDelta {
    pub left: usize,
    pub right: usize,
    pub sum_products: f64,
}

/// A squared sample-sum at an internal node of the fixed dyadic tree.
/// See [`ObservableBatchDelta`] for usage.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DyadicMomentDelta {
    pub node: usize,
    pub sum_weights_squared: f64,
}

/// Sparse sufficient statistics for one histogram. See [`ObservableBatchDelta`].
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct HistogramDelta {
    pub observable_index: usize,
    pub bins: Vec<BinMomentDelta>,
    pub cross_moments: Vec<CrossMomentDelta>,
    pub dyadic_moments: Vec<DyadicMomentDelta>,
    pub in_range_sum_squared: f64,
    pub including_flows_sum_squared: f64,
    pub statistics: HistogramStatisticsSnapshot,
}

impl HistogramDelta {
    pub(crate) fn validate_add_to(&self, state: &HistogramAccumulatorState) -> Result<()> {
        self.validate(state.bins.len(), state.correlations.mode)?;
        HistogramDeltaBuilder::default().check_add(self, Some(state))
    }
    pub(crate) fn from_sample(
        sample: &HistogramSample,
        bin_count: usize,
        covariance: CovarianceMode,
    ) -> Result<Self> {
        sample.validate(bin_count)?;
        let bins = sample
            .bins
            .iter()
            .map(|bin| BinMomentDelta {
                index: bin.index,
                sum_weights: bin.weight,
                sum_weights_squared: bin.weight * bin.weight,
                entry_count: bin.entry_count,
                mitigated_fill_count: bin.mitigated_fill_count,
            })
            .collect();
        let in_range = sample
            .bins
            .iter()
            .filter(|bin| bin.index < bin_count)
            .map(|bin| bin.weight)
            .sum::<f64>();
        let total = sample.bins.iter().map(|bin| bin.weight).sum::<f64>();
        let mut cross_moments = Vec::new();
        for (position, left) in sample.bins.iter().enumerate() {
            if left.weight == 0.0 {
                continue;
            }
            match covariance {
                CovarianceMode::None | CovarianceMode::Dyadic => break,
                CovarianceMode::Banded { .. } if left.index >= bin_count => break,
                _ => {}
            }
            for right in &sample.bins[position + 1..] {
                if let CovarianceMode::Banded { max_bin_distance } = covariance
                    && (right.index >= bin_count || right.index - left.index > max_bin_distance)
                {
                    break;
                }
                let product = left.weight * right.weight;
                if product != 0.0 {
                    cross_moments.push(CrossMomentDelta {
                        left: left.index,
                        right: right.index,
                        sum_products: product,
                    });
                }
            }
        }
        let mut node_sums = BTreeMap::<usize, f64>::new();
        if covariance == CovarianceMode::Dyadic {
            let leaves = bin_count.next_power_of_two();
            for bin in sample
                .bins
                .iter()
                .filter(|bin| bin.index < bin_count && bin.weight != 0.0)
            {
                let mut node = (leaves + bin.index) / 2;
                while node != 0 {
                    *node_sums.entry(node).or_default() += bin.weight;
                    node /= 2;
                }
            }
        }
        let delta = Self {
            observable_index: sample.observable_index,
            bins,
            cross_moments,
            dyadic_moments: node_sums
                .into_iter()
                .filter(|(_, sum)| *sum != 0.0)
                .map(|(node, sum)| DyadicMomentDelta {
                    node,
                    sum_weights_squared: sum * sum,
                })
                .collect(),
            in_range_sum_squared: in_range * in_range,
            including_flows_sum_squared: total * total,
            statistics: sample.statistics.clone(),
        };
        delta.validate(bin_count, covariance)?;
        Ok(delta)
    }

    pub(crate) fn validate(&self, bins: usize, covariance: CovarianceMode) -> Result<()> {
        let invalid = || {
            ObservableError::InvalidContribution(
                "invalid, duplicate, unsorted, or unrecorded moment entry".into(),
            )
        };
        if self
            .bins
            .windows(2)
            .any(|pair| pair[0].index >= pair[1].index)
            || self.bins.iter().any(|bin| {
                bin.index >= bins + 2
                    || !bin.sum_weights.is_finite()
                    || !bin.sum_weights_squared.is_finite()
                    || bin.sum_weights_squared < 0.0
                    || bin.mitigated_fill_count > bin.entry_count
            })
            || !self.in_range_sum_squared.is_finite()
            || self.in_range_sum_squared < 0.0
            || !self.including_flows_sum_squared.is_finite()
            || self.including_flows_sum_squared < 0.0
        {
            return Err(invalid());
        }
        if self
            .cross_moments
            .windows(2)
            .any(|pair| (pair[0].left, pair[0].right) >= (pair[1].left, pair[1].right))
            || self.cross_moments.iter().any(|moment| {
                moment.left >= moment.right
                    || moment.right >= bins + 2
                    || !moment.sum_products.is_finite()
                    || match covariance {
                        CovarianceMode::Full => false,
                        CovarianceMode::Banded { max_bin_distance } => {
                            moment.right >= bins || moment.right - moment.left > max_bin_distance
                        }
                        _ => true,
                    }
            })
        {
            return Err(invalid());
        }
        if self
            .dyadic_moments
            .windows(2)
            .any(|pair| pair[0].node >= pair[1].node)
            || self.dyadic_moments.iter().any(|moment| {
                covariance != CovarianceMode::Dyadic
                    || moment.node == 0
                    || moment.node >= bins.next_power_of_two()
                    || !moment.sum_weights_squared.is_finite()
                    || moment.sum_weights_squared < 0.0
            })
        {
            return Err(invalid());
        }
        Ok(())
    }

    pub(crate) fn apply(&self, state: &mut HistogramAccumulatorState) {
        for delta in &self.bins {
            let bin = if delta.index < state.bins.len() {
                &mut state.bins[delta.index]
            } else if delta.index == state.bins.len() {
                &mut state.underflow_bin
            } else {
                &mut state.overflow_bin
            };
            bin.new_sum_weights += delta.sum_weights;
            bin.new_sum_weights_squared += delta.sum_weights_squared;
            bin.new_entry_count += delta.entry_count;
            bin.new_mitigated_fill_count += delta.mitigated_fill_count;
        }
        for moment in &self.cross_moments {
            state.correlations.rows[moment.left][moment.right - moment.left - 1]
                .add(moment.sum_products);
        }
        for moment in &self.dyadic_moments {
            state.correlations.aggregates[moment.node - 1]
                .moment
                .add(moment.sum_weights_squared);
        }
        state
            .correlations
            .in_range_total
            .add(self.in_range_sum_squared);
        state
            .correlations
            .including_flows_total
            .add(self.including_flows_sum_squared);
        state.statistics.new_in_range_entry_count += self.statistics.in_range_entry_count;
        state.statistics.new_nan_value_count += self.statistics.nan_value_count;
        state.statistics.new_mitigated_pair_count += self.statistics.mitigated_pair_count;
    }
}

/// A versioned, mergeable batch of sufficient statistics, not a full snapshot.
/// Missing entries mean zero raw moments inside the definition's recording policy;
/// outside that policy covariance is unknown. Scheduling, retry deduplication and
/// stratum/iteration envelopes remain the caller's responsibility.
/// See [`ObservableBundleDefinition`] for a complete worker-to-accumulator example.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ObservableBatchDelta {
    pub(crate) version: u32,
    pub(crate) definition_id: ObservableDefinitionId,
    pub(crate) sample_count: usize,
    pub(crate) histograms: Vec<HistogramDelta>,
}

impl ObservableBatchDelta {
    /// Identify the receiver's resolved program; see [`ObservableBundleDefinition::id`].
    pub fn definition_id(&self) -> ObservableDefinitionId {
        self.definition_id
    }
    /// Count all independent attempts, including empty ones. See the type documentation.
    pub fn sample_count(&self) -> usize {
        self.sample_count
    }
    /// Inspect only touched histogram moments. See the type documentation.
    pub fn histograms(&self) -> &[HistogramDelta] {
        &self.histograms
    }

    /// Validate wire contents against a definition without allocating an accumulator
    /// or inserting moments into a worker. Receivers additionally check overflow
    /// against their existing statistics when merging.
    ///
    /// ```
    /// use feynkit_observables::{ObservableBundleDefinition, ObservableError};
    /// let definition = ObservableBundleDefinition::default();
    /// let delta = definition.worker().take_delta();
    /// delta.validate(&definition)?;
    /// # Ok::<(), ObservableError>(())
    /// ```
    ///
    /// # Errors
    /// Rejects incompatible definitions, malformed entries and unsupported versions.
    pub fn validate(&self, definition: &ObservableBundleDefinition) -> Result<()> {
        if self.version != PROTOCOL_VERSION || self.definition_id != definition.id() {
            return Err(ObservableError::IncompatibleDefinition);
        }
        if (self.sample_count == 0 && !self.histograms.is_empty())
            || self
                .histograms
                .windows(2)
                .any(|pair| pair[0].observable_index >= pair[1].observable_index)
        {
            return Err(ObservableError::InvalidContribution(
                "invalid histogram order or empty batch".into(),
            ));
        }
        let mut layouts = definition.compiled.histograms.values().enumerate();
        for histogram in &self.histograms {
            let (_, observable) = layouts
                .find(|(index, _)| *index == histogram.observable_index)
                .ok_or_else(|| {
                    ObservableError::InvalidContribution("unknown observable index".into())
                })?;
            let layout = &observable.histogram;
            histogram.validate(layout.n_bins, layout.covariance)?;
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Default)]
struct HistogramDeltaBuilder {
    bins: PendingMoments<usize, BinMomentDelta>,
    cross: PendingMoments<(usize, usize), f64>,
    dyadic: PendingMoments<usize, f64>,
    cross_rows: usize,
    cross_width: usize,
    in_range: f64,
    including_flows: f64,
    statistics: HistogramStatisticsSnapshot,
}

impl HistogramDeltaBuilder {
    fn new(layout: &HistogramDefinition) -> Self {
        let (cross_rows, cross_width) = match layout.covariance {
            CovarianceMode::Full => (layout.n_bins + 2, layout.n_bins + 1),
            CovarianceMode::Banded { max_bin_distance } => {
                (layout.n_bins, max_bin_distance.min(layout.n_bins - 1))
            }
            _ => (0, 0),
        };
        Self {
            cross_rows,
            cross_width,
            ..Self::default()
        }
    }

    fn cross_index(rows: usize, width: usize, &(left, right): &(usize, usize)) -> usize {
        let short_rows = left.saturating_sub(rows - width) as u128;
        let offset = left as u128 * width as u128 - short_rows * (short_rows + 1) / 2;
        usize::try_from(offset + (right - left - 1) as u128)
            .expect("promoted covariance storage has addressable indices")
    }

    fn promote(&mut self, layout: &HistogramDefinition, incoming: &HistogramDelta) {
        self.bins
            .promote(layout.n_bins.checked_add(2), incoming.bins.len(), |index| {
                *index
            });
        let rows = self.cross_rows;
        let width = self.cross_width;
        let slots = rows as u128 * width as u128 - width as u128 * (width as u128 + 1) / 2;
        self.cross.promote(
            usize::try_from(slots).ok(),
            incoming.cross_moments.len(),
            |pair| Self::cross_index(rows, width, pair),
        );
        if layout.covariance == CovarianceMode::Dyadic {
            self.dyadic.promote(
                layout
                    .n_bins
                    .checked_next_power_of_two()
                    .map(|leaves| leaves - 1),
                incoming.dyadic_moments.len(),
                |node| node - 1,
            );
        }
    }

    fn check_sum(base: f64, pending: f64, incoming: f64) -> Result<()> {
        let combined = pending + incoming;
        if !combined.is_finite() || !(base + combined).is_finite() {
            return Err(ObservableError::InvalidMoments);
        }
        Ok(())
    }

    fn check_count(base: usize, pending: usize, incoming: usize) -> Result<()> {
        pending
            .checked_add(incoming)
            .and_then(|count| base.checked_add(count))
            .ok_or_else(|| {
                ObservableError::InvalidContribution("statistical counter overflow".into())
            })?;
        Ok(())
    }

    fn check_add(
        &self,
        delta: &HistogramDelta,
        base: Option<&HistogramAccumulatorState>,
    ) -> Result<()> {
        for bin in &delta.bins {
            let pending = self.bins.get(&bin.index, |index| *index);
            let current = base.and_then(|state| {
                if bin.index < state.bins.len() {
                    state.bins.get(bin.index)
                } else if bin.index == state.bins.len() {
                    Some(&state.underflow_bin)
                } else if bin.index == state.bins.len() + 1 {
                    Some(&state.overflow_bin)
                } else {
                    None
                }
            });
            if base.is_some() && current.is_none() {
                return Err(ObservableError::IncompatibleDefinition);
            }
            Self::check_sum(
                current.map_or(0.0, |value| value.total_sum_weights()),
                pending.map_or(0.0, |value| value.sum_weights),
                bin.sum_weights,
            )?;
            Self::check_sum(
                current.map_or(0.0, |value| value.total_sum_weights_squared()),
                pending.map_or(0.0, |value| value.sum_weights_squared),
                bin.sum_weights_squared,
            )?;
            Self::check_count(
                current.map_or(0, |value| value.total_entry_count()),
                pending.map_or(0, |value| value.entry_count),
                bin.entry_count,
            )?;
            Self::check_count(
                current.map_or(0, |value| value.total_mitigated_fill_count()),
                pending.map_or(0, |value| value.mitigated_fill_count),
                bin.mitigated_fill_count,
            )?;
        }
        for moment in &delta.cross_moments {
            let current = base
                .map(|state| {
                    state
                        .correlations
                        .cross_product(moment.left, moment.right)
                        .ok_or(ObservableError::IncompatibleDefinition)
                })
                .transpose()?
                .unwrap_or(0.0);
            Self::check_sum(
                current,
                self.cross
                    .get(&(moment.left, moment.right), |pair| {
                        Self::cross_index(self.cross_rows, self.cross_width, pair)
                    })
                    .copied()
                    .unwrap_or(0.0),
                moment.sum_products,
            )?;
        }
        for moment in &delta.dyadic_moments {
            let current = base
                .map(|state| {
                    state
                        .correlations
                        .aggregates
                        .get(moment.node - 1)
                        .map(|aggregate| aggregate.moment.total())
                        .ok_or(ObservableError::IncompatibleDefinition)
                })
                .transpose()?
                .unwrap_or(0.0);
            Self::check_sum(
                current,
                self.dyadic
                    .get(&moment.node, |node| node - 1)
                    .copied()
                    .unwrap_or(0.0),
                moment.sum_weights_squared,
            )?;
        }
        Self::check_sum(
            base.map_or(0.0, |state| state.correlations.in_range_total.total()),
            self.in_range,
            delta.in_range_sum_squared,
        )?;
        Self::check_sum(
            base.map_or(0.0, |state| {
                state.correlations.including_flows_total.total()
            }),
            self.including_flows,
            delta.including_flows_sum_squared,
        )?;
        Self::check_count(
            base.map_or(0, |state| {
                state.statistics.in_range_entry_count + state.statistics.new_in_range_entry_count
            }),
            self.statistics.in_range_entry_count,
            delta.statistics.in_range_entry_count,
        )?;
        Self::check_count(
            base.map_or(0, |state| {
                state.statistics.nan_value_count + state.statistics.new_nan_value_count
            }),
            self.statistics.nan_value_count,
            delta.statistics.nan_value_count,
        )?;
        Self::check_count(
            base.map_or(0, |state| {
                state.statistics.mitigated_pair_count + state.statistics.new_mitigated_pair_count
            }),
            self.statistics.mitigated_pair_count,
            delta.statistics.mitigated_pair_count,
        )?;
        Ok(())
    }

    fn add(&mut self, delta: &HistogramDelta) {
        for bin in &delta.bins {
            let target = self.bins.get_or_insert_with(
                bin.index,
                |index| *index,
                || BinMomentDelta {
                    index: bin.index,
                    ..BinMomentDelta::default()
                },
            );
            target.sum_weights += bin.sum_weights;
            target.sum_weights_squared += bin.sum_weights_squared;
            target.entry_count += bin.entry_count;
            target.mitigated_fill_count += bin.mitigated_fill_count;
        }
        for moment in &delta.cross_moments {
            let target = self.cross.get_or_insert_with(
                (moment.left, moment.right),
                |pair| Self::cross_index(self.cross_rows, self.cross_width, pair),
                || 0.0,
            );
            *target += moment.sum_products;
        }
        for moment in &delta.dyadic_moments {
            let target = self
                .dyadic
                .get_or_insert_with(moment.node, |node| node - 1, || 0.0);
            *target += moment.sum_weights_squared;
        }
        self.in_range += delta.in_range_sum_squared;
        self.including_flows += delta.including_flows_sum_squared;
        self.statistics.in_range_entry_count += delta.statistics.in_range_entry_count;
        self.statistics.nan_value_count += delta.statistics.nan_value_count;
        self.statistics.mitigated_pair_count += delta.statistics.mitigated_pair_count;
    }

    fn finish(self, observable_index: usize) -> HistogramDelta {
        let rows = self.cross_rows;
        let width = self.cross_width;
        let pairs = (0..rows).flat_map(|left| {
            (left + 1..rows.min(left.saturating_add(width).saturating_add(1)))
                .map(move |right| (left, right))
        });
        let mut cross_moments = self
            .cross
            .into_mapped(pairs, |(left, right), sum_products| CrossMomentDelta {
                left,
                right,
                sum_products,
            });
        cross_moments.retain(|moment| moment.sum_products != 0.0);
        HistogramDelta {
            observable_index,
            bins: self.bins.into_mapped(0.., |_, bin| bin),
            cross_moments,
            dyadic_moments: self.dyadic.into_mapped(1.., |node, sum_weights_squared| {
                DyadicMomentDelta {
                    node,
                    sum_weights_squared,
                }
            }),
            in_range_sum_squared: self.in_range,
            including_flows_sum_squared: self.including_flows,
            statistics: self.statistics,
        }
    }
}

#[derive(Debug, Clone, Default)]
pub(crate) struct DeltaBuilder {
    pub(crate) sample_count: usize,
    histograms: BTreeMap<usize, HistogramDeltaBuilder>,
}

impl DeltaBuilder {
    pub(crate) fn storage_usage(&self) -> ObservableStorageUsage {
        let mut usage = ObservableStorageUsage::default();
        for histogram in self.histograms.values() {
            usage.include(histogram.bins.storage_usage());
            usage.include(histogram.cross.storage_usage());
            usage.include(histogram.dyadic.storage_usage());
        }
        usage
    }

    pub(crate) fn moment_count(&self) -> usize {
        self.histograms
            .values()
            .map(|histogram| histogram.bins.len() + histogram.cross.len() + histogram.dyadic.len())
            .sum()
    }
    pub(crate) fn merge(
        &mut self,
        delta: &ObservableBatchDelta,
        definition: &ObservableBundleDefinition,
        committed: Option<&ObservableAccumulatorBundle>,
    ) -> Result<()> {
        delta.validate(definition)?;
        let sample_count = self
            .sample_count
            .checked_add(delta.sample_count)
            .ok_or_else(|| ObservableError::InvalidContribution("sample count overflow".into()))?;
        if let Some(committed) = committed {
            for state in committed.histograms.values() {
                Self::check_samples(state.total_sample_count(), sample_count)?;
            }
        }
        let mut layouts = definition.compiled.histograms.iter().enumerate();
        for histogram in &delta.histograms {
            let (_, (name, _)) = layouts
                .find(|(index, _)| *index == histogram.observable_index)
                .expect("validated sparse histogram index");
            let empty = HistogramDeltaBuilder::default();
            let builder = self
                .histograms
                .get(&histogram.observable_index)
                .unwrap_or(&empty);
            let base = committed.and_then(|bundle| bundle.histograms.get(name));
            builder.check_add(histogram, base)?;
        }
        let mut layouts = definition.compiled.histograms.values().enumerate();
        for histogram in &delta.histograms {
            let (_, observable) = layouts
                .find(|(index, _)| *index == histogram.observable_index)
                .expect("validated sparse histogram index");
            let layout = &observable.histogram;
            let builder = self
                .histograms
                .entry(histogram.observable_index)
                .or_insert_with(|| HistogramDeltaBuilder::new(layout));
            builder.promote(layout, histogram);
            builder.add(histogram);
            builder.promote(layout, histogram);
        }
        self.sample_count = sample_count;
        Ok(())
    }

    fn check_samples(base: usize, additional: usize) -> Result<()> {
        base.checked_add(additional)
            .ok_or_else(|| ObservableError::InvalidContribution("sample count overflow".into()))?;
        Ok(())
    }

    pub(crate) fn take(&mut self, definition_id: ObservableDefinitionId) -> ObservableBatchDelta {
        ObservableBatchDelta {
            version: PROTOCOL_VERSION,
            definition_id,
            sample_count: mem::take(&mut self.sample_count),
            histograms: mem::take(&mut self.histograms)
                .into_iter()
                .map(|(index, histogram)| histogram.finish(index))
                .collect(),
        }
    }

    pub(crate) fn snapshot(&self, definition_id: ObservableDefinitionId) -> ObservableBatchDelta {
        self.clone().take(definition_id)
    }
}

impl ObservableBundleDefinition {
    /// Assemble disjoint contributions from the same Monte Carlo draw before
    /// forming moments. Inputs already contain their complete weights and any
    /// smoothing: neither is applied again. The output counts as exactly one
    /// draw when accumulated, even for an empty iterator.
    ///
    /// The caller must guarantee that inputs belong to the same draw and are
    /// delivered once. Each input must contain complete legacy-mitigation groups;
    /// splitting a group loses pairing information and cannot be repaired here.
    /// Fixed linear smoothing commutes with this sum, up to floating-point rounding.
    /// Inputs and definition are unchanged on failure. No second moments are formed.
    ///
    /// ```
    /// use feynkit_observables::{EventProcessingSettings, ObservableBundleDefinition};
    /// let definition = ObservableBundleDefinition::new(&EventProcessingSettings::default())?;
    /// let mut worker = definition.worker();
    /// let left = worker.prepare_sample(&Vec::new(), &1.0_f64)?;
    /// let right = worker.prepare_sample(&Vec::new(), &1.0_f64)?;
    /// let complete = definition.combine_same_draw([&left, &right])?;
    /// worker.accumulate_contribution(&complete)?;
    /// assert_eq!(worker.take_delta().sample_count(), 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Rejects mismatched definitions, malformed samples, and sum/counter overflow.
    pub fn combine_same_draw<'sample>(
        &self,
        parts: impl IntoIterator<Item = &'sample ObservableSample>,
    ) -> Result<ObservableSample> {
        let layouts = self.compiled.histograms.values().collect::<Vec<_>>();
        let mut combined = BTreeMap::<usize, HistogramSampleBuilder>::new();
        for part in parts {
            part.validate_header(self)?;
            for histogram in &part.histograms {
                let layout = layouts.get(histogram.observable_index).ok_or_else(|| {
                    ObservableError::InvalidContribution("unknown observable index".into())
                })?;
                histogram.validate(layout.histogram.n_bins)?;
                combined
                    .entry(histogram.observable_index)
                    .or_default()
                    .add(histogram)?;
            }
        }
        Ok(ObservableSample {
            version: PROTOCOL_VERSION,
            definition_id: self.id(),
            histograms: combined
                .into_iter()
                .map(|(observable_index, histogram)| HistogramSample {
                    observable_index,
                    bins: histogram.bins.into_values().collect(),
                    statistics: histogram.statistics,
                })
                .collect(),
        })
    }

    pub(crate) fn sample_delta(&self, sample: &ObservableSample) -> Result<ObservableBatchDelta> {
        sample.validate_header(self)?;
        let mut layouts = self.compiled.histograms.values().enumerate();
        let histograms = sample
            .histograms
            .iter()
            .map(|sample| {
                let (_, observable) = layouts
                    .find(|(index, _)| *index == sample.observable_index)
                    .ok_or_else(|| {
                        ObservableError::InvalidContribution("unknown observable index".into())
                    })?;
                let layout = &observable.histogram;
                HistogramDelta::from_sample(sample, layout.n_bins, layout.covariance)
            })
            .collect::<Result<_>>()?;
        Ok(ObservableBatchDelta {
            version: PROTOCOL_VERSION,
            definition_id: self.id(),
            sample_count: 1,
            histograms,
        })
    }
}

#[derive(Debug, Default)]
struct HistogramSampleBuilder {
    bins: BTreeMap<usize, BinContribution>,
    statistics: HistogramStatisticsSnapshot,
}

impl HistogramSampleBuilder {
    fn add(&mut self, sample: &HistogramSample) -> Result<()> {
        for incoming in &sample.bins {
            let bin = self
                .bins
                .entry(incoming.index)
                .or_insert_with(|| BinContribution {
                    index: incoming.index,
                    ..BinContribution::default()
                });
            HistogramDeltaBuilder::check_sum(0.0, bin.weight, incoming.weight)?;
            HistogramDeltaBuilder::check_count(0, bin.entry_count, incoming.entry_count)?;
            HistogramDeltaBuilder::check_count(
                0,
                bin.mitigated_fill_count,
                incoming.mitigated_fill_count,
            )?;
            bin.weight += incoming.weight;
            bin.entry_count += incoming.entry_count;
            bin.mitigated_fill_count += incoming.mitigated_fill_count;
        }
        for (current, incoming) in [
            (
                &mut self.statistics.in_range_entry_count,
                sample.statistics.in_range_entry_count,
            ),
            (
                &mut self.statistics.nan_value_count,
                sample.statistics.nan_value_count,
            ),
            (
                &mut self.statistics.mitigated_pair_count,
                sample.statistics.mitigated_pair_count,
            ),
        ] {
            HistogramDeltaBuilder::check_count(0, *current, incoming)?;
            *current += incoming;
        }
        Ok(())
    }
}

impl ObservableAccumulatorBundle {
    /// Accumulate one finalized sparse sample using the same moment kernel as workers.
    /// See [`ObservableSample`] for an example.
    ///
    /// # Errors
    /// Rejects unbound accumulators, incompatible definitions and invalid contributions.
    pub fn accumulate_sample(&mut self, sample: &ObservableSample) -> Result<()> {
        let definition = self
            .definition
            .as_ref()
            .ok_or(ObservableError::IncompatibleDefinition)?;
        let delta = definition.sample_delta(sample)?;
        self.merge_delta(&delta)
    }

    /// Add a validated batch without copying full histogram state. The source is
    /// unchanged; callers must prevent replaying the same batch twice.
    /// See [`ObservableBundleDefinition`] for a complete example.
    ///
    /// # Errors
    /// Rejects incompatible definitions, malformed entries and sample-count overflow
    /// before modifying the destination.
    pub fn merge_delta(&mut self, delta: &ObservableBatchDelta) -> Result<()> {
        self.prepare_merge_delta(delta)?.commit();
        Ok(())
    }

    /// Preflight a merge once, retaining exclusive access until it is committed
    /// or abandoned. This lets a pooled aggregator validate other result components
    /// without cloning its histogram state or validating the delta twice.
    /// No moments are copied, and dropping the preparation leaves the receiver unchanged.
    ///
    /// ```
    /// use feynkit_observables::{ObservableBundleDefinition, ObservableError};
    /// let definition = ObservableBundleDefinition::default();
    /// let mut receiver = definition.accumulator();
    /// let delta = definition.worker().take_delta();
    /// let merge = receiver.prepare_merge_delta(&delta)?;
    /// merge.commit();
    /// # Ok::<(), ObservableError>(())
    /// ```
    ///
    /// # Errors
    /// Reports the same incompatibility, malformed-data and overflow errors as merging.
    pub fn prepare_merge_delta<'merge>(
        &'merge mut self,
        delta: &'merge ObservableBatchDelta,
    ) -> Result<PreparedObservableMerge<'merge>> {
        self.validate_delta(delta)?;
        Ok(PreparedObservableMerge {
            receiver: self,
            delta,
        })
    }

    /// Preflight a batch without mutation, for callers coordinating other result updates.
    /// See [`Self::merge_delta`] for the matching accumulation operation.
    ///
    /// # Errors
    /// Reports the same incompatibility, malformed-data and overflow errors as merging.
    pub fn validate_delta(&self, delta: &ObservableBatchDelta) -> Result<()> {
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
        for (name, histogram) in &self.histograms {
            if !definition.compiled.histograms[name]
                .histogram
                .matches(histogram)
            {
                return Err(ObservableError::IncompatibleDefinition);
            }
            histogram
                .total_sample_count()
                .checked_add(delta.sample_count)
                .ok_or_else(|| {
                    ObservableError::InvalidContribution("sample count overflow".into())
                })?;
        }
        let mut updates = delta.histograms.iter().peekable();
        for (index, state) in self.histograms.values().enumerate() {
            if updates
                .peek()
                .is_some_and(|update| update.observable_index == index)
            {
                HistogramDeltaBuilder::default().check_add(
                    updates.next().expect("validated sparse histogram index"),
                    Some(state),
                )?;
            }
        }
        Ok(())
    }
}

/// A checked, allocation-free merge borrowing both its receiver and input.
/// Use [`ObservableAccumulatorBundle::prepare_merge_delta`] to create one.
/// Neither can change while this preparation exists. Dropping it does not commit.
#[derive(Debug)]
#[must_use = "commit the prepared observable merge, or drop it to leave the receiver unchanged"]
pub struct PreparedObservableMerge<'merge> {
    receiver: &'merge mut ObservableAccumulatorBundle,
    delta: &'merge ObservableBatchDelta,
}

impl PreparedObservableMerge<'_> {
    /// Apply the preflighted additions without further allocation or validation.
    /// See [`ObservableAccumulatorBundle::prepare_merge_delta`] for an example.
    pub fn commit(self) {
        let mut updates = self.delta.histograms.iter().peekable();
        for (index, histogram) in self.receiver.histograms.values_mut().enumerate() {
            histogram.new_sample_count += self.delta.sample_count;
            if updates
                .peek()
                .is_some_and(|update| update.observable_index == index)
            {
                updates
                    .next()
                    .expect("validated sparse histogram index")
                    .apply(histogram);
            }
        }
    }
}
