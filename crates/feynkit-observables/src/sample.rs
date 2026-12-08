//! Errors at the boundary between one evaluated sample and observable statistics.

use super::{HistogramAccumulatorState, HistogramSnapshotKind};
use crate::binning;
use crate::binning::HistogramBinPosition;
use crate::processing::GroupBinContribution;
use crate::{
    BinContribution, HistogramDelta, HistogramEstimator, HistogramSample,
    HistogramStatisticsSnapshot, ObservableError,
};
use std::collections::BTreeMap;
use thiserror::Error;

/// A sample cannot be accumulated with an invalid outer integration weight.
///
/// See [`super::EventProcessingRuntime::accumulate_sample`] for a usage example.
#[derive(Debug, Error)]
pub enum ObservableAccumulationError {
    /// NaN and infinite coefficients cannot define observable moments.
    #[error("observable sample coefficient must be finite")]
    NonFiniteCoefficient,
    /// The caller has not yet compiled the observable definitions.
    #[error("initialize observable definitions before creating an accumulator")]
    NotInitialized,
    /// A fill operation does not match the histogram's coordinate kind.
    #[error("histogram '{title}' requires {expected:?} coordinates")]
    HistogramKind {
        title: String,
        expected: HistogramSnapshotKind,
    },
    /// Definition, contribution, statistics, or snapshot validation failed.
    #[error("observable processing failed: {source}")]
    Processing {
        #[source]
        source: ObservableError,
    },
}

impl From<ObservableError> for ObservableAccumulationError {
    fn from(source: ObservableError) -> Self {
        Self::Processing { source }
    }
}

impl HistogramAccumulatorState {
    /// Add all entries of one independent sample, summing correlated bin fills.
    /// Empty entries still advance the histogram's sample count.
    /// See [`Self::fill_discrete_sample`] for the discrete counterpart.
    ///
    /// # Errors
    /// Rejects a discrete histogram, legacy mitigation, invalid moments, or counter overflow.
    ///
    /// # Examples
    /// ```
    /// use feynkit_observables::{ContinuousHistogramConfig, HistogramAccumulatorState, ObservablePhase, ObservableValueTransform};
    /// let mut histogram = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
    ///     title: "x".into(), type_description: "AL".into(), phase: ObservablePhase::Real,
    ///     value_transform: ObservableValueTransform::Identity, x_min: 0.0, x_max: 1.0,
    ///     log_x_axis: false, log_y_axis: false, n_bins: 1,
    /// })?;
    /// histogram.fill_continuous_sample(&[(0.2, 10.0), (0.3, -9.0)])?;
    /// assert_eq!(histogram.snapshot().bins[0].sum_weights_squared, 1.0);
    /// # Ok::<(), feynkit_observables::ObservableAccumulationError>(())
    /// ```
    pub fn fill_continuous_sample(
        &mut self,
        entries: &[(f64, f64)],
    ) -> Result<(), ObservableAccumulationError> {
        if self.kind != HistogramSnapshotKind::Continuous {
            return Err(ObservableAccumulationError::HistogramKind {
                title: self.title.clone(),
                expected: self.kind,
            });
        }
        let (min, max, bins) = (self.x_min, self.x_max, self.bins.len());
        if matches!(
            self.correlations.estimator,
            HistogramEstimator::LegacyMisbinning { .. }
        ) {
            return Err(ObservableError::IncompatibleState(
                "legacy mitigation must be resumed through event-group processing".into(),
            )
            .into());
        }
        self.fill_sample_bins(entries.iter().map(|&(value, weight)| {
            let position = if value.is_finite() {
                binning::histogram_bin_position(value, min, max, bins)
            } else {
                None
            };
            (position, weight)
        }))?;
        Ok(())
    }

    /// Add one sample's correlated entries to a discrete histogram.
    /// Empty entries still count as one attempted sample.
    /// See [`Self::fill_continuous_sample`] for an example of sample-level grouping.
    ///
    /// # Errors
    /// Rejects a continuous histogram, invalid moments, or counter overflow.
    pub fn fill_discrete_sample(
        &mut self,
        entries: &[(isize, f64)],
    ) -> Result<(), ObservableAccumulationError> {
        if self.kind != HistogramSnapshotKind::Discrete {
            return Err(ObservableAccumulationError::HistogramKind {
                title: self.title.clone(),
                expected: self.kind,
            });
        }
        let min = self
            .discrete_min_bin_id
            .expect("discrete histogram missing min bin id");
        let bins = self.bins.len();
        self.fill_sample_bins(entries.iter().map(|&(bin, weight)| {
            (
                Some(binning::histogram_bin_position_discrete(bin, min, bins)),
                weight,
            )
        }))?;
        Ok(())
    }

    fn fill_sample_bins(
        &mut self,
        entries: impl IntoIterator<Item = (Option<HistogramBinPosition>, f64)>,
    ) -> Result<(), ObservableAccumulationError> {
        let mut statistics = HistogramStatisticsSnapshot::default();
        let mut grouped = BTreeMap::<usize, GroupBinContribution>::new();
        for (position, weight) in entries {
            let Some(position) = position.filter(|_| weight.is_finite()) else {
                statistics.nan_value_count += 1;
                continue;
            };
            let index = match position {
                HistogramBinPosition::Underflow => self.bins.len(),
                HistogramBinPosition::Overflow => self.bins.len() + 1,
                HistogramBinPosition::InRange(index) => {
                    statistics.in_range_entry_count += 1;
                    index
                }
            };
            let contribution = grouped.entry(index).or_default();
            contribution.projected_weight += weight;
            contribution.entry_count += 1;
        }
        let mut sample = HistogramSample {
            observable_index: 0,
            bins: grouped
                .iter()
                .map(|(&index, contribution)| BinContribution::new(index, contribution))
                .collect(),
            statistics,
        };
        sample.smooth(self.bins.len(), self.correlations.estimator);
        let delta = HistogramDelta::from_sample(&sample, self.bins.len(), self.correlations.mode)?;
        delta.validate_add_to(self)?;
        self.total_sample_count()
            .checked_add(1)
            .ok_or_else(|| ObservableError::InvalidContribution("sample count overflow".into()))?;
        let new_sample_count = self
            .new_sample_count
            .checked_add(1)
            .ok_or_else(|| ObservableError::InvalidContribution("sample count overflow".into()))?;
        delta.apply(self, 1);
        self.new_sample_count = new_sample_count;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use crate::{
        ContinuousHistogramConfig, DiscreteBinOrdering, HistogramAccumulatorState,
        IndependentEstimateLayout, ObservablePhase, ObservableSnapshotBundle,
        ObservableValueTransform,
    };
    use std::collections::BTreeMap;

    fn histogram() -> HistogramAccumulatorState {
        HistogramAccumulatorState::new_continuous(
            ContinuousHistogramConfig {
                title: "test".into(),
                type_description: "AL".into(),
                phase: ObservablePhase::Real,
                value_transform: ObservableValueTransform::Identity,
                x_min: 0.0,
                x_max: 1.0,
                log_x_axis: false,
                log_y_axis: false,
                n_bins: 1,
            },
            false,
        )
        .unwrap()
    }

    #[test]
    fn correlated_fills_are_summed_before_squaring_including_flow_bins() {
        let mut state = histogram();
        state
            .fill_continuous_sample(&[
                (-1.0, 10.0),
                (-1.0, -9.0),
                (0.25, 10.0),
                (0.25, -9.0),
                (2.0, 5.0),
                (2.0, -4.0),
            ])
            .unwrap();
        state.fill_continuous_sample(&[]).unwrap();
        let snapshot = state.snapshot();
        assert_eq!(snapshot.sample_count, 2);
        for bin in [
            &snapshot.bins[0],
            &snapshot.underflow_bin,
            &snapshot.overflow_bin,
        ] {
            assert_eq!(bin.entry_count, 2);
            assert_eq!(bin.sum_weights, 1.0);
            assert_eq!(bin.sum_weights_squared, 1.0);
            assert_eq!(bin.average(2), 0.5);
            assert_eq!(bin.error(2), 0.5);
        }
        let mut discrete = HistogramAccumulatorState::new_discrete(
            "discrete".into(),
            "AL".into(),
            ObservablePhase::Real,
            ObservableValueTransform::Identity,
            0,
            0,
            DiscreteBinOrdering::AscendingBinId,
            false,
            vec![],
        )
        .unwrap();
        discrete
            .fill_discrete_sample(&[(0, 10.0), (0, -9.0)])
            .unwrap();
        assert_eq!(discrete.snapshot().bins[0].sum_weights_squared, 1.0);
    }

    #[test]
    fn independent_strata_sum_estimates_instead_of_pooling_sample_counts() {
        let mut positive = histogram();
        positive.fill_continuous_sample(&[(0.25, 2.0)]).unwrap();
        positive.fill_continuous_sample(&[(0.25, 4.0)]).unwrap();
        let mut negative = histogram();
        for _ in 0..3 {
            negative.fill_continuous_sample(&[(0.25, -3.0)]).unwrap();
        }
        let strata = [positive, negative].map(|state| ObservableSnapshotBundle {
            definition: None,
            histograms: BTreeMap::from([("test".into(), state.snapshot())]),
        });
        let mut result = IndependentEstimateLayout::from_snapshots(&strata)
            .unwrap()
            .into_accumulator()
            .unwrap();
        for stratum in &strata {
            let contribution = result.layout().contribution(stratum, 1.0).unwrap();
            result.add_contribution(&contribution).unwrap();
        }
        assert_eq!(result.contributor_count(), 2);
        assert_eq!(result.histograms()["test"].bin(0).unwrap().mean, Some(0.0));
        assert_eq!(result.histograms()["test"].bin(0).unwrap().error, Some(1.0));
        let incomplete = ObservableSnapshotBundle {
            definition: None,
            histograms: BTreeMap::from([("test".into(), histogram().snapshot())]),
        };
        let old = result.layout().contribution(&strata[1], 1.0).unwrap();
        let unknown = result.layout().contribution(&incomplete, 1.0).unwrap();
        result.replace_contribution(&old, &unknown).unwrap();
        assert_eq!(result.histograms()["test"].bin(0).unwrap().mean, None);
        assert_eq!(result.histograms()["test"].bin(0).unwrap().error, None);
    }

    #[test]
    fn finalized_histograms_merge_all_samples_without_losing_checkpointed_counts() {
        let mut left = histogram();
        left.fill_continuous_sample(&[(0.25, 2.0)]).unwrap();
        left.update_results();
        let mut right = histogram();
        right.fill_continuous_sample(&[(0.25, 4.0)]).unwrap();
        right.update_results();
        let mut restored = right.snapshot().into_accumulator_state().unwrap();
        left.merge_in_place(&mut restored).unwrap();
        let snapshot = left.snapshot();
        assert_eq!(snapshot.sample_count, 2);
        assert_eq!(snapshot.bins[0].sum_weights, 6.0);
        assert_eq!(snapshot.bins[0].sum_weights_squared, 20.0);
        assert_eq!(restored.snapshot().sample_count, 0);
    }
}
