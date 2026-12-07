//! Strict uncertainty queries and information-preserving histogram coarsening.

use crate::correlations::Moment;
use crate::{
    HistogramBinSnapshot, HistogramSnapshot, HistogramSnapshotKind, HistogramStatisticalStatus,
    IndependentEstimate, ObservableError, Result, UncertaintyStatus,
};
use std::ops::Range;

impl HistogramSnapshot {
    /// Report marginal uncertainty availability separately from recording policy
    /// and smoothing provenance. Availability does not establish convergence.
    ///
    /// ```
    /// use feynkit_observables::{HistogramAccumulatorState, ObservablePhase, ObservableValueTransform, UncertaintyStatus};
    /// let mut histogram = HistogramAccumulatorState::continuous(
    ///     "x".into(), "AL".into(), ObservablePhase::Real,
    ///     ObservableValueTransform::Identity, 0.0, 2.0, false, false, 2);
    /// histogram.fill_continuous_sample(&[(0.5, 1.0)])?;
    /// histogram.fill_continuous_sample(&[])?;
    /// let snapshot = histogram.snapshot();
    /// assert_eq!(snapshot.statistical_status().marginal_uncertainties, UncertaintyStatus::Available);
    /// assert_eq!(snapshot.variance(0)?, 0.25);
    /// assert_eq!(snapshot.integral(0..2)?.error, Some(0.5));
    /// assert_eq!(snapshot.rebin(2)?.bins.len(), 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn statistical_status(&self) -> HistogramStatisticalStatus {
        let marginal_uncertainties = if self.sample_count < 2 {
            UncertaintyStatus::InsufficientSamples
        } else if (0..self.bins.len() + 2).any(|index| self.variance(index).is_err()) {
            UncertaintyStatus::InvalidMoments
        } else {
            UncertaintyStatus::Available
        };
        HistogramStatisticalStatus {
            marginal_uncertainties,
            recording: self.correlations.mode,
            estimator: self.correlations.estimator,
            original_bin_count: self.correlations.original_bin_count,
            rebinned: self.correlations.rebinned,
        }
    }

    fn bin_with_moment_index(&self, index: usize) -> Result<(&HistogramBinSnapshot, usize)> {
        if let Some(bin) = self.bins.get(index) {
            let canonical = if self.kind == HistogramSnapshotKind::Discrete {
                bin.bin_id
                    .zip(self.discrete_min_bin_id)
                    .and_then(|(identifier, minimum)| identifier.checked_sub(minimum))
                    .and_then(|offset| usize::try_from(offset).ok())
                    .filter(|&offset| offset < self.bins.len())
                    .ok_or_else(|| {
                        ObservableError::IncompatibleState("invalid discrete bin identifier".into())
                    })?
            } else {
                index
            };
            return Ok((bin, canonical));
        }
        if index == self.bins.len() {
            return Ok((&self.underflow_bin, index));
        }
        if index == self.bins.len() + 1 {
            return Ok((&self.overflow_bin, index));
        }
        Err(ObservableError::InvalidDefinition(
            "bin index outside histogram".into(),
        ))
    }

    /// Variance of a bin's estimated mean. Indices follow snapshot display order;
    /// indices B and B+1 denote underflow and overflow. See [`Self::statistical_status`].
    ///
    /// # Errors
    /// Fails for invalid indices, fewer than two samples, or invalid moments.
    pub fn variance(&self, index: usize) -> Result<f64> {
        let (bin, _) = self.bin_with_moment_index(index)?;
        Moment::variance(bin.sum_weights, bin.sum_weights_squared, self.sample_count)
    }

    /// Covariance of two estimated means, using the indexing of [`Self::variance`].
    /// Unknown covariance is an error, never an implicit zero.
    /// See [`crate::HistogramAccumulatorState::configure_statistics`] for an example.
    ///
    /// # Errors
    /// Fails for invalid indices, missing cross moments, insufficient samples,
    /// or non-finite moments.
    pub fn covariance(&self, left: usize, right: usize) -> Result<f64> {
        if left == right {
            return self.variance(left);
        }
        let (left_bin, left_index) = self.bin_with_moment_index(left)?;
        let (right_bin, right_index) = self.bin_with_moment_index(right)?;
        if self.sample_count < 2 {
            return Err(ObservableError::InsufficientSamples {
                samples: self.sample_count,
            });
        }
        let product = self
            .correlations
            .inferred_cross_product(
                left_index,
                right_index,
                left_bin.sum_weights_squared,
                right_bin.sum_weights_squared,
            )
            .ok_or(ObservableError::MissingCovariance { left, right })?;
        let count = self.sample_count as f64;
        let covariance = ((product - (left_bin.sum_weights / count) * right_bin.sum_weights)
            / count)
            / (count - 1.0);
        if !covariance.is_finite() {
            return Err(ObservableError::InvalidMoments);
        }
        Ok(covariance)
    }

    /// Mean and standard error for a range of in-range bins in display order.
    /// The complete in-range integral is recorded even with covariance disabled.
    /// See [`Self::statistical_status`] for usage.
    ///
    /// # Errors
    /// Fails for empty/out-of-bounds ranges, missing moments or invalid statistics.
    pub fn integral(&self, range: Range<usize>) -> Result<IndependentEstimate> {
        if range.is_empty() || range.end > self.bins.len() {
            return Err(ObservableError::InvalidDefinition(
                "invalid integral bin range".into(),
            ));
        }
        let sum = self.bins[range.clone()]
            .iter()
            .map(|bin| bin.sum_weights)
            .sum();
        let square = if range.start == 0 && range.end == self.bins.len() {
            self.correlations.in_range_total.total()
        } else if self.kind == HistogramSnapshotKind::Continuous {
            let diagonals = self
                .bins
                .iter()
                .map(|bin| bin.sum_weights_squared)
                .collect::<Vec<_>>();
            self.correlations
                .range_square(range, &diagonals, &self.rebinning_descriptor())?
        } else {
            let mut square = self.bins[range.clone()]
                .iter()
                .map(|bin| bin.sum_weights_squared)
                .sum::<f64>();
            for left in range.clone() {
                for right in left + 1..range.end {
                    let (_, left_index) = self.bin_with_moment_index(left)?;
                    let (_, right_index) = self.bin_with_moment_index(right)?;
                    square += 2.0
                        * self
                            .correlations
                            .cross_product(left_index, right_index)
                            .ok_or(ObservableError::MissingCovariance { left, right })?;
                }
            }
            square
        };
        self.estimate(sum, square)
    }

    /// Integral including both flow bins, recorded in every covariance mode.
    /// Uses the same estimate convention as [`Self::integral`].
    ///
    /// # Errors
    /// Fails for invalid moments. Insufficient samples produce absent estimates.
    pub fn integral_including_flows(&self) -> Result<IndependentEstimate> {
        let sum = self.bins.iter().map(|bin| bin.sum_weights).sum::<f64>()
            + self.underflow_bin.sum_weights
            + self.overflow_bin.sum_weights;
        self.estimate(sum, self.correlations.including_flows_total.total())
    }

    fn estimate(&self, sum: f64, square: f64) -> Result<IndependentEstimate> {
        Ok(IndependentEstimate {
            mean: (self.sample_count > 0).then(|| sum / self.sample_count as f64),
            error: if self.sample_count > 1 {
                Some(Moment::variance(sum, square, self.sample_count)?.sqrt())
            } else {
                None
            },
        })
    }

    /// Return a fresh histogram by merging equal-sized consecutive groups.
    /// The source is unchanged; errors include all required cross moments.
    /// See [`Self::statistical_status`] for an example.
    ///
    /// # Errors
    /// Rejects discrete histograms, zero/non-dividing factors and missing covariance.
    pub fn rebin(&self, contiguous_bins: usize) -> Result<Self> {
        if contiguous_bins == 0
            || self.bins.is_empty()
            || !self.bins.len().is_multiple_of(contiguous_bins)
        {
            return Err(ObservableError::InvalidDefinition(
                "rebinning factor must be positive and divide the bin count".into(),
            ));
        }
        self.rebin_at(
            &(0..=self.bins.len())
                .step_by(contiguous_bins)
                .collect::<Vec<_>>(),
        )
    }

    /// Coarsen at existing bin-boundary indices, including 0 and the bin count.
    /// For example, `[0, 1, 4]` keeps bin 0 and merges bins 1 through 3.
    /// Unequal widths are supported. Subsequent rebinning retains known moments.
    /// See [`Self::rebin`] for the uniform-factor counterpart.
    ///
    /// # Errors
    /// Rejects discrete histograms, invalid boundaries and unavailable cross moments.
    pub fn rebin_at(&self, boundaries: &[usize]) -> Result<Self> {
        let coverage = self.rebinning_descriptor();
        coverage.check_boundaries(boundaries)?;
        if boundaries.len() == self.bins.len() + 1 {
            return Ok(self.clone());
        }
        let diagonals = self
            .bins
            .iter()
            .map(|bin| bin.sum_weights_squared)
            .collect::<Vec<_>>();
        let bins = boundaries
            .windows(2)
            .map(|ends| {
                let chunk = &self.bins[ends[0]..ends[1]];
                let square =
                    self.correlations
                        .range_square(ends[0]..ends[1], &diagonals, &coverage)?;
                let mut bin = chunk[0].clone();
                bin.x_max = chunk.last().and_then(|bin| bin.x_max);
                for other in &chunk[1..] {
                    bin.merge_in_place(other);
                }
                bin.sum_weights_squared = square;
                Ok(bin)
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(Self {
            correlations: self.correlations.rebin(boundaries, &diagonals),
            kind: self.kind,
            title: self.title.clone(),
            type_description: self.type_description.clone(),
            phase: self.phase,
            value_transform: self.value_transform,
            supports_misbinning_mitigation: self.supports_misbinning_mitigation,
            x_min: self.x_min,
            x_max: self.x_max,
            sample_count: self.sample_count,
            log_x_axis: self.log_x_axis,
            log_y_axis: self.log_y_axis,
            discrete_min_bin_id: self.discrete_min_bin_id,
            discrete_ordering: self.discrete_ordering,
            bins,
            underflow_bin: self.underflow_bin.clone(),
            overflow_bin: self.overflow_bin.clone(),
            statistics: self.statistics.clone(),
        })
    }

    /// Coarsen using coordinates exactly matching existing edges, preserving the
    /// full range. For example, edges `[0.0, 2.0, 4.0]` group a unit-width grid.
    /// See [`Self::rebin_at`] to avoid floating-point edge matching.
    ///
    /// # Errors
    /// Rejects edges that split bins and all failures of [`Self::rebin_at`].
    pub fn rebin_to_edges(&self, edges: &[f64]) -> Result<Self> {
        let existing = self
            .bins
            .iter()
            .map(|bin| bin.x_min)
            .chain([self.bins.last().and_then(|bin| bin.x_max)])
            .collect::<Vec<_>>();
        let boundaries = edges
            .iter()
            .map(|edge| {
                existing
                    .iter()
                    .position(|existing| *existing == Some(*edge))
                    .ok_or_else(|| {
                        ObservableError::InvalidDefinition(
                            "rebin edges must match existing bin boundaries".into(),
                        )
                    })
            })
            .collect::<Result<Vec<_>>>()?;
        self.rebin_at(&boundaries)
    }
}
