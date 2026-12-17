//! Errors at the boundary between one evaluated sample and observable statistics.

use super::{HistogramAccumulatorState, HistogramSnapshotKind};
use crate::binning;
use crate::binning::HistogramBinPosition;
use crate::compensated::SampleBins;
use crate::{
    HistogramDelta, HistogramEstimator, HistogramSample, HistogramStatisticsSnapshot,
    ObservableError,
};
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
    /// Rejects a discrete histogram, group-based mitigation, invalid moments, or counter overflow.
    ///
    /// # Examples
    /// ```
    /// use feynkit_observables::{ContinuousHistogramConfig, HistogramAccumulatorState, ObservablePhase, ObservableValueTransform};
    /// let mut histogram = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
    ///     title: "x".into(), type_description: "AL".into(), phase: ObservablePhase::Real,
    ///     value_transform: ObservableValueTransform::Identity, x_min: 0.0, x_max: 1.0,
    ///     include_upper_edge: false,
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
        let binning = self.continuous_binning();
        if self.correlations.estimator != HistogramEstimator::Unmodified {
            return Err(ObservableError::IncompatibleState(
                "misbinning mitigation must be resumed through event-group processing".into(),
            )
            .into());
        }
        self.fill_sample_bins(
            entries
                .iter()
                .map(|&(value, weight)| (binning.position(value), weight)),
        )?;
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
        let mut bins = SampleBins::default();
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
            bins.add_fill(index, &weight, false);
        }
        let sample = HistogramSample {
            observable_index: 0,
            bins: bins.to_contributions(),
            statistics,
        };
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
        IndependentEstimateLayout, ObservableAccumulationError, ObservableError, ObservablePhase,
        ObservableSnapshotBundle, ObservableValueTransform,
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
                include_upper_edge: false,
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
        for (index, bin) in [
            (0, &snapshot.bins[0]),
            (snapshot.bins.len(), &snapshot.underflow_bin),
            (snapshot.bins.len() + 1, &snapshot.overflow_bin),
        ] {
            assert_eq!(bin.entry_count, 2);
            assert_eq!(bin.weighted_count, 2.0);
            assert_eq!(bin.sum_weights, 1.0);
            assert_eq!(bin.sum_weights_squared, 1.0);
            assert_eq!(bin.average(2), 0.5);
            assert_eq!(snapshot.variance(index).unwrap().sqrt(), 0.5);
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
        assert_eq!(discrete.snapshot().bins[0].weighted_count, 2.0);
    }

    #[test]
    fn subnormal_weights_fill_and_snapshot_with_gradual_underflow() {
        // One subnormal weight among empty samples, as in GammaBoard instance 5 run 8.
        let mut lone = histogram();
        lone.fill_continuous_sample(&[(0.25, -3.0348152704287e-311)])
            .unwrap();
        for _ in 1..2824 {
            lone.fill_continuous_sample(&[]).unwrap();
        }
        lone.snapshot().validate().unwrap();
        // Stratified estimates rescale by p and 1/p, which scales the mean's lattice
        // rounding; contracting first adds rounding that expanding then amplifies.
        for factor in [1e-6, 0.5, 2.0, 1e3, 1e6] {
            let mut rescaled = lone.snapshot();
            rescaled.rescale(factor).unwrap();
            rescaled.validate().unwrap();
            rescaled.rescale(1.0 / factor).unwrap();
            rescaled.validate().unwrap();
            let mut accumulator = lone.clone();
            accumulator.rescale(factor).unwrap();
            accumulator.rescale(1.0 / factor).unwrap();
            accumulator.snapshot().validate().unwrap();
        }
        // A per-sample weight whose square underflowed, scaled by a sampling weight until
        // its square is representable, as GammaBoard scales each evaluated sample.
        let mut draw = histogram();
        draw.fill_continuous_sample(&[(0.25, 1e-163), (0.75, -2e-164)])
            .unwrap();
        draw.fill_continuous_sample(&[]).unwrap();
        for factor in [1e3, 1e6] {
            let snapshot = draw.snapshot().rescaled(factor).unwrap();
            snapshot.validate().unwrap();
            assert!(snapshot.bins[0].sum_weights_squared > 0.0);
            draw.rescaled(factor)
                .unwrap()
                .snapshot()
                .validate()
                .unwrap();
        }
        // Many subnormal weights of both signs, interleaved with empty samples.
        let mut many = histogram();
        let mut bits = 0x0000_1234_5678_9abc_u64;
        for sample in 0..20_000 {
            bits = bits
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let weight = f64::from_bits(bits >> 12) * if sample % 2 == 0 { 1.0 } else { -1.0 };
            if sample % 3 == 0 {
                many.fill_continuous_sample(&[(0.25, weight)]).unwrap();
            } else {
                many.fill_continuous_sample(&[]).unwrap();
            }
        }
        many.snapshot().validate().unwrap();
    }

    #[test]
    fn an_overflowing_sample_sum_is_rejected_without_counting_the_sample() {
        // The running sum stays infinite instead of becoming NaN through its correction.
        let mut overflowing = histogram();
        assert!(matches!(
            overflowing.fill_continuous_sample(&[
                (0.5, f64::MAX),
                (0.5, f64::MAX),
                (0.5, -f64::MAX)
            ]),
            Err(ObservableAccumulationError::Processing {
                source: ObservableError::InvalidContribution(_)
            })
        ));
        assert_eq!(overflowing.snapshot(), histogram().snapshot());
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
        left.drain_from(&mut restored).unwrap();
        let snapshot = left.snapshot();
        assert_eq!(snapshot.sample_count, 2);
        assert_eq!(snapshot.bins[0].sum_weights, 6.0);
        assert_eq!(snapshot.bins[0].sum_weights_squared, 20.0);
        assert_eq!(restored.snapshot().sample_count, 0);
    }
}
