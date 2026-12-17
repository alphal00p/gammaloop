//! Sparse sample contributions and addable batch sufficient statistics.

use crate::compensated::{CompensatedSum, SampleBins};
use crate::correlations::{CenteredMoment, CovarianceMatrixSum, Moment, Resolution};
use crate::definition::PROTOCOL_VERSION;
use crate::pending::PendingMoments;
use crate::statistics::weighted_count_is_consistent;
use crate::{
    CovarianceMode, HistogramAccumulatorState, HistogramDefinition, HistogramStatisticsSnapshot,
    MomentLocation, ObservableAccumulatorBundle, ObservableBundleDefinition,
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
    /// Sum of the entries' shares; see [`crate::HistogramBinSnapshot::weighted_count`].
    pub weighted_count: f64,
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
                    || (bin.entry_count == 0 && bin.weight != 0.0)
                    || !weighted_count_is_consistent(bin.weighted_count, bin.entry_count)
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
}

/// Prepared sparse contributions, counted as one independent draw on accumulation.
/// Complete-group fragments of the same draw must first be assembled with
/// [`ObservableBundleDefinition::combine_same_draw`]. Empty histograms still count
/// as one sample. Group boundaries have already served mitigation and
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
    pub centered: CenteredMoment,
    pub entry_count: usize,
    pub mitigated_fill_count: usize,
    pub weighted_count: f64,
}

/// A raw cross-product sum with centered moments of the jointly nonzero subset.
/// Omitted pairs have an empty joint subset, not zero centered covariance.
/// Full-population covariance also uses the two marginal populations.
/// See [`ObservableBatchDelta`] for the sparse omission convention.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CrossMomentDelta {
    pub left: usize,
    pub right: usize,
    pub sum_products: f64,
    pub centered: CenteredMoment,
}

/// A squared sample-sum at an internal node of the fixed dyadic tree.
/// See [`ObservableBatchDelta`] for usage.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DyadicMomentDelta {
    pub node: usize,
    pub sum_weights_squared: f64,
    pub centered: CenteredMoment,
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
    pub in_range_centered: CenteredMoment,
    pub including_flows_centered: CenteredMoment,
    pub statistics: HistogramStatisticsSnapshot,
}

impl HistogramDelta {
    pub(crate) fn validate_add_to(&self, state: &HistogramAccumulatorState) -> Result<()> {
        self.validate(state.bins.len(), state.correlations.mode, 1)?;
        HistogramDeltaBuilder::default().check_add(self, Some(state), 0, 1)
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
                centered: CenteredMoment::from_value(bin.weight),
                entry_count: bin.entry_count,
                mitigated_fill_count: bin.mitigated_fill_count,
                weighted_count: bin.weighted_count,
            })
            .collect();
        let mut in_range = CompensatedSum::<f64>::default();
        let mut total = CompensatedSum::<f64>::default();
        for bin in &sample.bins {
            total.add(&bin.weight);
            if bin.index < bin_count {
                in_range.add(&bin.weight);
            }
        }
        let [in_range, total] = [in_range, total].map(|sum| sum.value());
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
                if right.weight != 0.0 {
                    cross_moments.push(CrossMomentDelta {
                        left: left.index,
                        right: right.index,
                        sum_products: left.weight * right.weight,
                        centered: CenteredMoment::from_pair(left.weight, right.weight),
                    });
                }
            }
        }
        let mut node_sums = BTreeMap::<usize, CompensatedSum<f64>>::new();
        if covariance == CovarianceMode::Dyadic {
            let leaves = bin_count.next_power_of_two();
            for bin in sample
                .bins
                .iter()
                .filter(|bin| bin.index < bin_count && bin.weight != 0.0)
            {
                let mut node = (leaves + bin.index) / 2;
                while node != 0 {
                    node_sums.entry(node).or_default().add(&bin.weight);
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
                .map(|(node, sum)| (node, sum.value()))
                .filter(|(_, sum)| *sum != 0.0)
                .map(|(node, sum)| DyadicMomentDelta {
                    node,
                    sum_weights_squared: sum * sum,
                    centered: CenteredMoment::from_value(sum),
                })
                .collect(),
            in_range_sum_squared: in_range * in_range,
            including_flows_sum_squared: total * total,
            in_range_centered: CenteredMoment::from_value(in_range),
            including_flows_centered: CenteredMoment::from_value(total),
            statistics: sample.statistics.clone(),
        };
        delta.validate(bin_count, covariance, 1)?;
        Ok(delta)
    }

    pub(crate) fn validate(
        &self,
        bins: usize,
        covariance: CovarianceMode,
        samples: usize,
    ) -> Result<()> {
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
                    || !weighted_count_is_consistent(bin.weighted_count, bin.entry_count)
                    || (bin.entry_count == 0
                        && (bin.sum_weights != 0.0
                            || bin.sum_weights_squared != 0.0
                            || !bin.centered.holds_only_zeros()))
            })
            || !self.in_range_sum_squared.is_finite()
            || self.in_range_sum_squared < 0.0
            || !self.including_flows_sum_squared.is_finite()
            || self.including_flows_sum_squared < 0.0
        {
            return Err(invalid());
        }
        let mut in_range_entries = 0usize;
        let resolution = Resolution::of_total(self.including_flows_centered, samples);
        for bin in &self.bins {
            bin.centered
                .validate_raw_with(
                    bin.sum_weights,
                    bin.sum_weights_squared,
                    samples,
                    resolution,
                )
                .map_err(|error| {
                    error
                        .at(MomentLocation::canonical_bin(bin.index, bins))
                        .with_entries(bin.entry_count)
                })?;
            if bin.index < bins {
                in_range_entries = in_range_entries
                    .checked_add(bin.entry_count)
                    .ok_or(ObservableError::InvalidCount)?;
            }
        }
        if in_range_entries != self.statistics.in_range_entry_count {
            return Err(invalid());
        }
        self.in_range_centered
            .validate_raw_with(
                self.in_range_centered.mean_left() * self.in_range_centered.count() as f64,
                self.in_range_sum_squared,
                samples,
                resolution,
            )
            .and_then(|()| {
                self.in_range_centered.validate_sum(
                    self.bins
                        .iter()
                        .filter(|bin| bin.index < bins)
                        .map(|bin| bin.centered),
                    samples,
                    resolution,
                )
            })
            .map_err(|error| error.at(MomentLocation::InRangeTotal))?;
        self.including_flows_centered
            .validate_raw_with(
                self.including_flows_centered.mean_left()
                    * self.including_flows_centered.count() as f64,
                self.including_flows_sum_squared,
                samples,
                resolution,
            )
            .and_then(|()| {
                self.including_flows_centered.validate_sum(
                    self.bins.iter().map(|bin| bin.centered),
                    samples,
                    resolution,
                )
            })
            .map_err(|error| error.at(MomentLocation::IncludingFlowsTotal))?;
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
        for moment in &self.cross_moments {
            let marginal = |index| {
                self.bins
                    .binary_search_by_key(&index, |bin| bin.index)
                    .map_or(CenteredMoment::default(), |position| {
                        self.bins[position].centered
                    })
                    .padded(samples)
            };
            moment
                .centered
                .validate_product_with(moment.sum_products, moment.centered.count(), resolution)
                .and_then(|()| {
                    moment.centered.validate_marginals(
                        marginal(moment.left)?,
                        marginal(moment.right)?,
                        samples,
                        resolution,
                    )
                })
                .map_err(|error| {
                    error.at(MomentLocation::BinPair {
                        left: moment.left,
                        right: moment.right,
                    })
                })?;
        }
        self.validate_missing_pairs(covariance, bins, samples, resolution)?;
        if covariance.records_every_in_range_pair(bins) {
            self.validate_covariance_sum(self.in_range_centered, bins, samples, resolution)
                .map_err(|error| error.at(MomentLocation::InRangeTotal))?;
        }
        if covariance == CovarianceMode::Full {
            self.validate_covariance_sum(
                self.including_flows_centered,
                bins + 2,
                samples,
                resolution,
            )
            .map_err(|error| error.at(MomentLocation::IncludingFlowsTotal))?;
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
        for moment in &self.dyadic_moments {
            moment
                .centered
                .validate_raw_with(
                    moment.centered.mean_left() * moment.centered.count() as f64,
                    moment.sum_weights_squared,
                    samples,
                    resolution,
                )
                .map_err(|error| error.at(MomentLocation::DyadicNode(moment.node)))?;
        }
        if covariance == CovarianceMode::Dyadic {
            let mut node_bins = self
                .dyadic_moments
                .iter()
                .map(|moment| (moment.node, Vec::<&BinMomentDelta>::new()))
                .collect::<BTreeMap<_, _>>();
            let leaves = bins.next_power_of_two();
            for bin in self.bins.iter().filter(|bin| bin.index < bins) {
                let mut node = (leaves + bin.index) / 2;
                while node != 0 {
                    node_bins.entry(node).or_default().push(bin);
                    node /= 2;
                }
            }
            for (node, parts) in node_bins {
                let centered = self
                    .dyadic_moments
                    .binary_search_by_key(&node, |moment| moment.node)
                    .map_or(CenteredMoment::default(), |index| {
                        self.dyadic_moments[index].centered
                    });
                centered
                    .validate_sum(
                        parts.into_iter().map(|bin| bin.centered),
                        samples,
                        resolution,
                    )
                    .map_err(|error| error.at(MomentLocation::DyadicNode(node)))?;
            }
        }
        Ok(())
    }

    /// Check a total against the covariance matrix of the bins below `end`.
    /// Omitted pairs have no joint support. See [`CovarianceMatrixSum`].
    fn validate_covariance_sum(
        &self,
        total: CenteredMoment,
        end: usize,
        samples: usize,
        resolution: Resolution,
    ) -> Result<()> {
        let mut sum = CovarianceMatrixSum::new(samples);
        for bin in self.bins.iter().take_while(|bin| bin.index < end) {
            sum.add_marginal(bin.centered)?;
        }
        for moment in self
            .cross_moments
            .iter()
            .filter(|moment| moment.right < end)
        {
            sum.add_pair(moment.centered);
        }
        sum.validate_total(total, resolution)
    }

    fn validate_missing_pairs(
        &self,
        covariance: CovarianceMode,
        bins: usize,
        samples: usize,
        resolution: Resolution,
    ) -> Result<()> {
        let band = match covariance {
            CovarianceMode::Full => None,
            CovarianceMode::Banded { max_bin_distance } => Some(max_bin_distance),
            CovarianceMode::None | CovarianceMode::Dyadic => return Ok(()),
        };
        let mut candidates = Vec::new();
        for bin in &self.bins {
            if band.is_some() && bin.index >= bins {
                break;
            }
            let centered = bin.centered.padded(samples)?;
            if centered.mean_left() != 0.0 {
                let deviation =
                    centered.spread_upper_bound(resolution).sqrt() / (samples.max(1) as f64).sqrt();
                candidates.push((bin.index, centered.mean_left().abs() / deviation));
            }
        }
        let limit = 1.0 + 128.0 * f64::EPSILON * samples.max(1) as f64;
        let require = |left: usize, right: usize| {
            let pair = (left.min(right), left.max(right));
            self.cross_moments
                .binary_search_by_key(&pair, |moment| (moment.left, moment.right))
                .map(drop)
                .map_err(|_| ObservableError::InvalidMoments)
        };
        if let Some(max_bin_distance) = band {
            // Bins are in index order: stop each scan at the band edge.
            for (position, &(left, left_ratio)) in candidates.iter().enumerate() {
                for &(right, right_ratio) in &candidates[position + 1..] {
                    if right - left > max_bin_distance {
                        break;
                    }
                    if left_ratio * right_ratio > limit {
                        require(left, right)?;
                    }
                }
            }
            return Ok(());
        }
        // Visit the most constrained pairs first and stop once none can remain.
        candidates.sort_by(|left, right| right.1.total_cmp(&left.1));
        for (position, &(left, left_ratio)) in candidates.iter().enumerate() {
            for &(right, right_ratio) in &candidates[position + 1..] {
                if left_ratio * right_ratio <= limit {
                    break;
                }
                require(left, right)?;
            }
        }
        Ok(())
    }

    pub(crate) fn apply(&self, state: &mut HistogramAccumulatorState, samples: usize) {
        let previous_samples = state.total_sample_count();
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
            bin.new_weighted_count += delta.weighted_count;
            bin.centered = bin
                .centered
                .padded(previous_samples)
                .and_then(|current| current.merged(delta.centered.padded(samples)?))
                .expect("preflighted centered bin merge");
        }
        for moment in &self.cross_moments {
            let target = &mut state.correlations.rows[moment.left][moment.right - moment.left - 1];
            *target = target
                .merged_joint(Moment::with_centered(moment.sum_products, moment.centered))
                .expect("preflighted centered cross merge");
        }
        for moment in &self.dyadic_moments {
            let target = &mut state.correlations.aggregates[moment.node - 1].moment;
            *target = target
                .merged(
                    Moment::with_centered(moment.sum_weights_squared, moment.centered),
                    previous_samples,
                    samples,
                )
                .expect("preflighted centered dyadic merge");
        }
        for (target, raw, centered) in [
            (
                &mut state.correlations.in_range_total,
                self.in_range_sum_squared,
                self.in_range_centered,
            ),
            (
                &mut state.correlations.including_flows_total,
                self.including_flows_sum_squared,
                self.including_flows_centered,
            ),
        ] {
            *target = target
                .merged(
                    Moment::with_centered(raw, centered),
                    previous_samples,
                    samples,
                )
                .expect("preflighted centered total merge");
        }
        state.statistics.new_in_range_entry_count += self.statistics.in_range_entry_count;
        state.statistics.new_nan_value_count += self.statistics.nan_value_count;
        state.statistics.new_mitigated_cluster_count += self.statistics.mitigated_cluster_count;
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
        let mut layouts = definition.compiled.histograms.iter().enumerate();
        for histogram in &self.histograms {
            let (_, (name, observable)) = layouts
                .find(|(index, _)| *index == histogram.observable_index)
                .ok_or_else(|| {
                    ObservableError::InvalidContribution("unknown observable index".into())
                })?;
            let layout = &observable.histogram;
            histogram
                .validate(layout.n_bins, layout.covariance, self.sample_count)
                .map_err(|error| error.in_histogram(name))?;
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Default)]
struct HistogramDeltaBuilder {
    bins: PendingMoments<usize, BinMomentDelta>,
    cross: PendingMoments<(usize, usize), Moment>,
    dyadic: PendingMoments<usize, Moment>,
    cross_rows: usize,
    cross_width: usize,
    in_range: Moment,
    including_flows: Moment,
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
        pending_samples: usize,
        incoming_samples: usize,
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
            let combined = pending
                .map_or(CenteredMoment::default(), |value| value.centered)
                .padded(pending_samples)?
                .merged(bin.centered.padded(incoming_samples)?)?;
            if let Some(state) = base {
                current
                    .map_or(CenteredMoment::default(), |value| value.centered)
                    .padded(state.total_sample_count())?
                    .merged(combined)?;
            }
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
                    .map_or(0.0, |value| value.total()),
                moment.sum_products,
            )?;
            let pending = self
                .cross
                .get(&(moment.left, moment.right), |pair| {
                    Self::cross_index(self.cross_rows, self.cross_width, pair)
                })
                .copied()
                .unwrap_or_default();
            let combined = pending
                .merged_joint(Moment::with_centered(moment.sum_products, moment.centered))?;
            if let Some(state) = base {
                state.correlations.rows[moment.left][moment.right - moment.left - 1]
                    .merged_joint(combined)?;
            }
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
                    .map_or(0.0, |value| value.total()),
                moment.sum_weights_squared,
            )?;
            let pending = self
                .dyadic
                .get(&moment.node, |node| node - 1)
                .copied()
                .unwrap_or_default();
            let combined = pending.merged(
                Moment::with_centered(moment.sum_weights_squared, moment.centered),
                pending_samples,
                incoming_samples,
            )?;
            if let Some(state) = base {
                state.correlations.aggregates[moment.node - 1]
                    .moment
                    .merged(
                        combined,
                        state.total_sample_count(),
                        pending_samples + incoming_samples,
                    )?;
            }
        }
        Self::check_sum(
            base.map_or(0.0, |state| state.correlations.in_range_total.total()),
            self.in_range.total(),
            delta.in_range_sum_squared,
        )?;
        Self::check_sum(
            base.map_or(0.0, |state| {
                state.correlations.including_flows_total.total()
            }),
            self.including_flows.total(),
            delta.including_flows_sum_squared,
        )?;
        for (pending, raw, centered, current) in [
            (
                self.in_range,
                delta.in_range_sum_squared,
                delta.in_range_centered,
                base.map(|state| state.correlations.in_range_total),
            ),
            (
                self.including_flows,
                delta.including_flows_sum_squared,
                delta.including_flows_centered,
                base.map(|state| state.correlations.including_flows_total),
            ),
        ] {
            let combined = pending.merged(
                Moment::with_centered(raw, centered),
                pending_samples,
                incoming_samples,
            )?;
            if let (Some(current), Some(state)) = (current, base) {
                current.merged(
                    combined,
                    state.total_sample_count(),
                    pending_samples + incoming_samples,
                )?;
            }
        }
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
                state.statistics.mitigated_cluster_count
                    + state.statistics.new_mitigated_cluster_count
            }),
            self.statistics.mitigated_cluster_count,
            delta.statistics.mitigated_cluster_count,
        )?;
        Ok(())
    }

    fn add(&mut self, delta: &HistogramDelta, previous_samples: usize, samples: usize) {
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
            target.weighted_count += bin.weighted_count;
            target.centered = target
                .centered
                .padded(previous_samples)
                .and_then(|current| current.merged(bin.centered.padded(samples)?))
                .expect("preflighted centered bin merge");
        }
        for moment in &delta.cross_moments {
            let target = self.cross.get_or_insert_with(
                (moment.left, moment.right),
                |pair| Self::cross_index(self.cross_rows, self.cross_width, pair),
                Moment::default,
            );
            *target = target
                .merged_joint(Moment::with_centered(moment.sum_products, moment.centered))
                .expect("preflighted centered cross merge");
        }
        for moment in &delta.dyadic_moments {
            let target =
                self.dyadic
                    .get_or_insert_with(moment.node, |node| node - 1, Moment::default);
            *target = target
                .merged(
                    Moment::with_centered(moment.sum_weights_squared, moment.centered),
                    previous_samples,
                    samples,
                )
                .expect("preflighted centered dyadic merge");
        }
        self.in_range = self
            .in_range
            .merged(
                Moment::with_centered(delta.in_range_sum_squared, delta.in_range_centered),
                previous_samples,
                samples,
            )
            .expect("preflighted centered total merge");
        self.including_flows = self
            .including_flows
            .merged(
                Moment::with_centered(
                    delta.including_flows_sum_squared,
                    delta.including_flows_centered,
                ),
                previous_samples,
                samples,
            )
            .expect("preflighted centered total merge");
        self.statistics.in_range_entry_count += delta.statistics.in_range_entry_count;
        self.statistics.nan_value_count += delta.statistics.nan_value_count;
        self.statistics.mitigated_cluster_count += delta.statistics.mitigated_cluster_count;
    }

    fn finish(self, observable_index: usize, samples: usize) -> HistogramDelta {
        let rows = self.cross_rows;
        let width = self.cross_width;
        let pairs = (0..rows).flat_map(|left| {
            (left + 1..rows.min(left.saturating_add(width).saturating_add(1)))
                .map(move |right| (left, right))
        });
        let cross_moments =
            self.cross
                .into_mapped(pairs, |(left, right), moment| CrossMomentDelta {
                    left,
                    right,
                    sum_products: moment.total(),
                    centered: moment.centered,
                });
        HistogramDelta {
            observable_index,
            bins: self.bins.into_mapped(0.., |_, mut bin| {
                bin.centered = bin
                    .centered
                    .padded(samples)
                    .expect("validated implicit zero draws");
                bin
            }),
            cross_moments,
            dyadic_moments: self
                .dyadic
                .into_mapped(1.., |node, moment| DyadicMomentDelta {
                    node,
                    sum_weights_squared: moment.total(),
                    centered: moment
                        .centered
                        .padded(samples)
                        .expect("validated implicit zero draws"),
                }),
            in_range_sum_squared: self.in_range.total(),
            including_flows_sum_squared: self.including_flows.total(),
            in_range_centered: self
                .in_range
                .centered
                .padded(samples)
                .expect("validated implicit zero draws"),
            including_flows_centered: self
                .including_flows
                .centered
                .padded(samples)
                .expect("validated implicit zero draws"),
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
            builder.check_add(histogram, base, self.sample_count, delta.sample_count)?;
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
            builder.add(histogram, self.sample_count, delta.sample_count);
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
        let sample_count = mem::take(&mut self.sample_count);
        ObservableBatchDelta {
            version: PROTOCOL_VERSION,
            definition_id,
            sample_count,
            histograms: mem::take(&mut self.histograms)
                .into_iter()
                .map(|(index, histogram)| histogram.finish(index, sample_count))
                .collect(),
        }
    }

    pub(crate) fn snapshot(&self, definition_id: ObservableDefinitionId) -> ObservableBatchDelta {
        self.clone().take(definition_id)
    }
}

impl ObservableBundleDefinition {
    /// Assemble disjoint contributions from the same Monte Carlo draw before
    /// forming moments. Inputs already contain their complete, group-mitigated weights. The output counts as exactly one
    /// draw when accumulated, even for an empty iterator.
    ///
    /// The caller must guarantee that inputs belong to the same draw and are
    /// delivered once. Each input must contain complete mitigation groups;
    /// splitting a group loses proximity information and cannot be repaired here.
    ///
    /// Each part carries one binary64 weight per bin, already rounded from its
    /// event-precision sum. Combination sums these rounded weights with compensation,
    /// so cancellation between parts keeps their net, but it cannot recover what each
    /// part lost when it was rounded: `[2^53, 1]` and `[-2^53]` give one as a single
    /// draw and zero as two parts. Prepare fills that cancel, such as a bare weight
    /// and its counterterm, in one [`EventProcessingRuntime::prepare_sample`] call.
    ///
    /// [`EventProcessingRuntime::prepare_sample`]: crate::EventProcessingRuntime::prepare_sample
    ///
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
                    bins: histogram.bins.to_contributions(),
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

/// The parts of one draw for one histogram. Their bin weights are summed with the same
/// compensation as the fills within each part.
#[derive(Debug, Default)]
struct HistogramSampleBuilder {
    bins: SampleBins<f64>,
    statistics: HistogramStatisticsSnapshot,
}

impl HistogramSampleBuilder {
    fn add(&mut self, sample: &HistogramSample) -> Result<()> {
        for incoming in &sample.bins {
            let bin = self.bins.bin_mut(incoming.index, &incoming.weight);
            HistogramDeltaBuilder::check_count(0, bin.entry_count, incoming.entry_count)?;
            HistogramDeltaBuilder::check_count(
                0,
                bin.mitigated_fill_count,
                incoming.mitigated_fill_count,
            )?;
            bin.projected_weight.add(&incoming.weight);
            // The recursive sum can stay finite while its correction rounds it to infinity.
            if !bin.projected_weight.value().is_finite() {
                return Err(ObservableError::InvalidMoments);
            }
            bin.entry_count += incoming.entry_count;
            bin.mitigated_fill_count += incoming.mitigated_fill_count;
            bin.weighted_count += incoming.weighted_count;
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
                &mut self.statistics.mitigated_cluster_count,
                sample.statistics.mitigated_cluster_count,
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
                    0,
                    delta.sample_count,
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
            if updates
                .peek()
                .is_some_and(|update| update.observable_index == index)
            {
                updates
                    .next()
                    .expect("validated sparse histogram index")
                    .apply(histogram, self.delta.sample_count);
            }
            histogram.new_sample_count += self.delta.sample_count;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{BinContribution, HistogramDelta, HistogramSample, ObservableSample};
    use crate::correlations::CenteredMoment;
    use crate::{
        CovarianceMode, EventProcessingSettings, HistogramStatisticsSnapshot, MomentCheck,
        MomentLocation, ObservableBatchDelta, ObservableBundleDefinition, ObservableError,
    };
    use serde_json::json;

    fn definition(mode: CovarianceMode) -> ObservableBundleDefinition {
        let settings: EventProcessingSettings = serde_json::from_value(json!({
            "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
            "observables": {"x": {"quantity": "x", "x_min": 0.0, "x_max": 2.0,
                "n_bins": 2, "covariance": mode}}
        }))
        .unwrap();
        ObservableBundleDefinition::new(&settings).unwrap()
    }

    fn sample(
        definition: &ObservableBundleDefinition,
        entries: &[(usize, f64)],
    ) -> ObservableSample {
        ObservableSample::new(
            definition,
            vec![HistogramSample {
                observable_index: 0,
                bins: entries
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
                    in_range_entry_count: entries.iter().filter(|(index, _)| *index < 2).count(),
                    ..HistogramStatisticsSnapshot::default()
                },
            }],
        )
        .unwrap()
    }

    #[test]
    fn inconsistent_delta_names_its_histogram_and_entry() {
        let definition = definition(CovarianceMode::Full);
        let delta = || {
            let mut worker = definition.worker();
            for entries in [[(0, 3.0), (1, 5.0)], [(0, 1.0), (1, 2.0)]] {
                worker
                    .accumulate_contribution(&sample(&definition, &entries))
                    .unwrap();
            }
            worker.take_delta()
        };
        delta().validate(&definition).unwrap();
        let located = |tamper: fn(&mut HistogramDelta)| {
            let mut delta = delta();
            tamper(&mut delta.histograms[0]);
            let Err(ObservableError::InconsistentMoments(mismatch)) = delta.validate(&definition)
            else {
                panic!("tampered moments must be located");
            };
            assert_eq!(mismatch.histogram.as_deref(), Some("x"));
            (mismatch.location, mismatch.check)
        };
        assert_eq!(
            located(|histogram| histogram.bins[1].sum_weights_squared *= 1.5),
            (MomentLocation::Bin(1), MomentCheck::Square)
        );
        assert_eq!(
            located(|histogram| histogram.in_range_sum_squared *= 1.5),
            (MomentLocation::InRangeTotal, MomentCheck::Square)
        );
        assert_eq!(
            located(|histogram| histogram.cross_moments[0].sum_products *= 1.5),
            (
                MomentLocation::BinPair { left: 0, right: 1 },
                MomentCheck::Product
            )
        );
    }

    #[test]
    fn worker_receiver_and_checkpoint_keep_large_offset_uncertainty() {
        for mode in [
            CovarianceMode::None,
            CovarianceMode::Full,
            CovarianceMode::Banded {
                max_bin_distance: 1,
            },
            CovarianceMode::Dyadic,
        ] {
            let definition = definition(mode);
            let mut worker = definition.worker();
            for weight in [1e8, 1e8 + 1.0] {
                worker
                    .accumulate_contribution(&sample(&definition, &[(0, weight), (1, -weight)]))
                    .unwrap();
            }
            let bytes = worker.take_delta().to_bytes().unwrap();
            let delta = ObservableBatchDelta::from_bytes(&bytes).unwrap();
            delta.validate(&definition).unwrap();
            let mut receiver = definition.accumulator();
            receiver.merge_delta(&delta).unwrap();
            let snapshot = receiver.snapshot_bundle();
            let histogram = &snapshot.histograms["x"];
            assert_eq!(histogram.variance(0).unwrap(), 0.25);
            assert_eq!(histogram.integral(0..2).unwrap().error, Some(0.0));
            if mode != CovarianceMode::None {
                assert_eq!(histogram.covariance(0, 1).unwrap(), -0.25);
            }
            let restored = snapshot.clone().into_accumulator_bundle().unwrap();
            assert_eq!(restored.snapshot_bundle(), snapshot);
        }
    }

    #[test]
    fn constant_long_run_and_sparse_zeros_validate() {
        let definition = definition(CovarianceMode::Full);
        let mut worker = definition.worker();
        let draw = sample(&definition, &[(0, 0.1)]);
        for _ in 0..10_000 {
            worker.accumulate_contribution(&draw).unwrap();
        }
        let delta = worker.take_delta();
        delta.validate(&definition).unwrap();
        let mut receiver = definition.accumulator();
        receiver.merge_delta(&delta).unwrap();
        assert_eq!(
            receiver.snapshot_bundle().histograms["x"]
                .variance(0)
                .unwrap(),
            0.0
        );
        let empty = ObservableSample::new(&definition, vec![]).unwrap();
        worker.accumulate_contribution(&empty).unwrap();
        receiver.merge_delta(&worker.take_delta()).unwrap();
        assert!(
            receiver.snapshot_bundle().histograms["x"]
                .variance(0)
                .unwrap()
                > 0.0
        );
    }

    #[test]
    fn signed_flow_total_preserves_its_own_first_moment() {
        let definition = definition(CovarianceMode::Full);
        let mut worker = definition.worker();
        worker
            .accumulate_contribution(&sample(&definition, &[(0, 1e16), (2, -1e16), (3, 1.0)]))
            .unwrap();
        let delta = worker.take_delta();
        delta.validate(&definition).unwrap();
        let mut receiver = definition.accumulator();
        receiver.merge_delta(&delta).unwrap();
        let snapshot = receiver.snapshot_bundle();
        snapshot.validate().unwrap();
        assert_eq!(
            snapshot.histograms["x"]
                .integral_including_flows()
                .unwrap()
                .mean,
            Some(1.0)
        );
    }

    #[test]
    fn impossible_transported_moments_and_counts_leave_receiver_unchanged() {
        let definition = definition(CovarianceMode::Full);
        let mut worker = definition.worker();
        let draw = sample(&definition, &[(0, 1.0), (1, 1.0)]);
        worker.accumulate_contribution(&draw).unwrap();
        worker.accumulate_contribution(&draw).unwrap();
        let valid = worker.take_delta();
        let mut receiver = definition.accumulator();
        receiver.merge_delta(&valid).unwrap();
        let before = receiver.snapshot_bundle();
        let mut invalid = valid.clone();
        invalid.histograms[0].bins[0].sum_weights_squared = 0.0;
        assert!(invalid.validate(&definition).is_err());
        assert!(receiver.merge_delta(&invalid).is_err());
        assert_eq!(receiver.snapshot_bundle(), before);
        let mut invalid = valid.clone();
        invalid.histograms[0].statistics.in_range_entry_count += 1;
        assert!(receiver.merge_delta(&invalid).is_err());
        assert_eq!(receiver.snapshot_bundle(), before);
        let mut invalid = valid.clone();
        invalid.histograms[0].in_range_centered = CenteredMoment::from_value(100.0)
            .merged(CenteredMoment::from_value(100.0))
            .unwrap();
        invalid.histograms[0].in_range_sum_squared = 20_000.0;
        assert!(receiver.merge_delta(&invalid).is_err());
        assert_eq!(receiver.snapshot_bundle(), before);
        let mut invalid = valid.clone();
        invalid.histograms[0].cross_moments[0].centered = CenteredMoment::from_pair(100.0, 1.0);
        invalid.histograms[0].cross_moments[0].sum_products = 100.0;
        assert!(receiver.merge_delta(&invalid).is_err());
        assert_eq!(receiver.snapshot_bundle(), before);
        let mut invalid = valid;
        invalid.histograms[0].cross_moments.clear();
        assert!(receiver.merge_delta(&invalid).is_err());
        assert_eq!(receiver.snapshot_bundle(), before);
    }

    #[test]
    fn sparse_joint_and_disjoint_batches_match_full_pair_and_remove_exact_draws() {
        let definition = definition(CovarianceMode::Full);
        let draws = [
            (1e8, 1e8),
            (1e8 + 1.0, 1e8 + 1.0),
            (0.0, 1.0),
            (1.0, 0.0),
            (0.0, 0.0),
        ];
        let mut direct = CenteredMoment::default();
        let mut receiver = definition.accumulator();
        let mut serial = definition.worker();
        let mut removed = None;
        for (index, &(left, right)) in draws.iter().enumerate() {
            direct = direct
                .merged(CenteredMoment::from_pair(left, right))
                .unwrap();
            let entries = [(0, left), (1, right)]
                .into_iter()
                .filter(|(_, value)| *value != 0.0)
                .collect::<Vec<_>>();
            let draw = sample(&definition, &entries);
            serial.accumulate_contribution(&draw).unwrap();
            let mut worker = definition.worker();
            worker.accumulate_contribution(&draw).unwrap();
            let delta = worker.take_delta();
            if index == 2 {
                removed = Some(delta.clone());
            }
            receiver.merge_delta(&delta).unwrap();
        }
        for snapshot in [
            receiver.snapshot_bundle(),
            serial.snapshot_bundle().unwrap(),
        ] {
            snapshot.validate().unwrap();
            let measured = snapshot.histograms["x"].covariance(0, 1).unwrap();
            let expected = direct.covariance(draws.len()).unwrap();
            assert!((measured / expected - 1.0).abs() < 1e-13);
        }
        receiver.remove_delta(&removed.unwrap()).unwrap();
        let expected = draws
            .iter()
            .enumerate()
            .filter(|(index, _)| *index != 2)
            .try_fold(CenteredMoment::default(), |total, (_, &(left, right))| {
                total.merged(CenteredMoment::from_pair(left, right))
            })
            .unwrap();
        let snapshot = receiver.snapshot_bundle();
        snapshot.validate().unwrap();
        let restored = snapshot.into_accumulator_bundle().unwrap();
        let measured = restored.snapshot_bundle().histograms["x"]
            .covariance(0, 1)
            .unwrap();
        assert!((measured / expected.covariance(draws.len() - 1).unwrap() - 1.0).abs() < 1e-13);
    }

    #[test]
    fn representable_cross_covariance_survives_underflowed_marginal_spread() {
        let definition = definition(CovarianceMode::Full);
        let mut worker = definition.worker();
        for sign in [1.0, -1.0] {
            worker
                .accumulate_contribution(&sample(
                    &definition,
                    &[(0, sign * 1e-200), (1, sign * 1e150)],
                ))
                .unwrap();
        }
        let delta = worker.take_delta();
        delta.validate(&definition).unwrap();
        let mut receiver = definition.accumulator();
        receiver.merge_delta(&delta).unwrap();
        let snapshot = receiver.snapshot_bundle();
        snapshot.validate().unwrap();
        assert_eq!(snapshot.histograms["x"].variance(0).unwrap(), 0.0);
        let covariance = snapshot.histograms["x"].covariance(0, 1).unwrap();
        assert!((covariance / 1e-50 - 1.0).abs() < 1e-14);
    }

    #[test]
    fn impossible_total_and_dyadic_spreads_are_rejected_atomically() {
        for mode in [CovarianceMode::None, CovarianceMode::Dyadic] {
            let definition = definition(mode);
            let mut worker = definition.worker();
            for _ in 0..2 {
                worker
                    .accumulate_contribution(&sample(&definition, &[(0, 1.0)]))
                    .unwrap();
            }
            let valid = worker.take_delta();
            let mut receiver = definition.accumulator();
            receiver.merge_delta(&valid).unwrap();
            let before = receiver.snapshot_bundle();
            let impossible = CenteredMoment::from_parts(2, 1.0, 1.0, 2.0).unwrap();
            for inclusive in [false, true] {
                let mut invalid = valid.clone();
                if inclusive {
                    invalid.histograms[0].including_flows_centered = impossible;
                    invalid.histograms[0].including_flows_sum_squared = 4.0;
                } else {
                    invalid.histograms[0].in_range_centered = impossible;
                    invalid.histograms[0].in_range_sum_squared = 4.0;
                }
                assert!(invalid.validate(&definition).is_err());
                assert!(receiver.merge_delta(&invalid).is_err());
                assert_eq!(receiver.snapshot_bundle(), before);
            }
            if mode == CovarianceMode::Dyadic {
                let mut invalid = valid;
                invalid.histograms[0].dyadic_moments[0].centered = impossible;
                invalid.histograms[0].dyadic_moments[0].sum_weights_squared = 4.0;
                assert!(receiver.merge_delta(&invalid).is_err());
                assert_eq!(receiver.snapshot_bundle(), before);
            }
        }
    }

    #[test]
    fn zero_entry_bins_cannot_carry_weight() {
        let definition = definition(CovarianceMode::Full);
        let weighted_without_entries = HistogramSample {
            observable_index: 0,
            bins: vec![BinContribution {
                index: 0,
                weight: 1.0,
                entry_count: 0,
                mitigated_fill_count: 0,
                weighted_count: 0.0,
            }],
            statistics: HistogramStatisticsSnapshot::default(),
        };
        assert!(ObservableSample::new(&definition, vec![weighted_without_entries]).is_err());

        let mut worker = definition.worker();
        worker
            .accumulate_contribution(&sample(&definition, &[(0, 1.0)]))
            .unwrap();
        let valid = worker.take_delta();
        let mut invalid = valid.clone();
        invalid.histograms[0].bins[0].entry_count = 0;
        invalid.histograms[0].bins[0].weighted_count = 0.0;
        invalid.histograms[0].statistics.in_range_entry_count = 0;
        assert!(invalid.validate(&definition).is_err());
        let mut receiver = definition.accumulator();
        let before = receiver.snapshot_bundle();
        assert!(receiver.merge_delta(&invalid).is_err());
        assert_eq!(receiver.snapshot_bundle(), before);

        receiver.merge_delta(&valid).unwrap();
        let mut snapshot = receiver.snapshot_bundle();
        let histogram = snapshot.histograms.get_mut("x").unwrap();
        histogram.bins[0].entry_count = 0;
        histogram.bins[0].weighted_count = 0.0;
        histogram.statistics.in_range_entry_count = 0;
        assert!(snapshot.validate().is_err());
        assert!(receiver.prepare_merge_snapshot(&snapshot).is_err());
    }

    #[test]
    fn share_sums_must_be_finite_nonnegative_and_bounded_by_entries() {
        let definition = definition(CovarianceMode::Full);
        let mut worker = definition.worker();
        worker
            .accumulate_contribution(&sample(&definition, &[(0, 1.0)]))
            .unwrap();
        let valid = worker.take_delta();
        let mut receiver = definition.accumulator();
        receiver.merge_delta(&valid).unwrap();
        for weighted_count in [f64::NAN, f64::INFINITY, -0.5, 1.5] {
            let contribution = HistogramSample {
                observable_index: 0,
                bins: vec![BinContribution {
                    index: 0,
                    weight: 1.0,
                    entry_count: 1,
                    mitigated_fill_count: 0,
                    weighted_count,
                }],
                statistics: HistogramStatisticsSnapshot {
                    in_range_entry_count: 1,
                    ..HistogramStatisticsSnapshot::default()
                },
            };
            assert!(ObservableSample::new(&definition, vec![contribution]).is_err());

            let mut invalid = valid.clone();
            invalid.histograms[0].bins[0].weighted_count = weighted_count;
            assert!(invalid.validate(&definition).is_err());

            let mut snapshot = receiver.snapshot_bundle();
            snapshot.histograms.get_mut("x").unwrap().bins[0].weighted_count = weighted_count;
            assert!(snapshot.validate().is_err());
            assert!(receiver.prepare_merge_snapshot(&snapshot).is_err());
        }
        // A zero-entry bin carries no share either.
        let mut snapshot = receiver.snapshot_bundle();
        snapshot.histograms.get_mut("x").unwrap().bins[1].weighted_count = 0.5;
        assert!(snapshot.validate().is_err());
    }

    #[test]
    fn missing_total_spread_cannot_hide_a_single_varying_bin() {
        let definition = definition(CovarianceMode::None);
        let mut worker = definition.worker();
        for weight in [-1.0, 1.0] {
            worker
                .accumulate_contribution(&sample(&definition, &[(0, weight)]))
                .unwrap();
        }
        let mut invalid = worker.take_delta();
        invalid.histograms[0].in_range_centered = CenteredMoment::default().padded(2).unwrap();
        invalid.histograms[0].in_range_sum_squared = 0.0;
        let mut receiver = definition.accumulator();
        let before = receiver.snapshot_bundle();
        assert!(receiver.merge_delta(&invalid).is_err());
        assert_eq!(receiver.snapshot_bundle(), before);
    }
}
