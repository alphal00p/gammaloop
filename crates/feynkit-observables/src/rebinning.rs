//! Strict uncertainty queries and information-preserving histogram coarsening.

use crate::correlations::CenteredMoment;
use crate::{
    CanonicalBinIndex, DisplayBinIndex, HistogramBinSnapshot, HistogramSnapshot,
    HistogramSnapshotKind, HistogramStatisticalStatus, IndependentEstimate, ObservableError,
    Result, UncertaintyStatus,
};
use std::ops::Range;

impl HistogramSnapshot {
    /// Report marginal uncertainty availability separately from recording policy
    /// and mitigation provenance. Availability does not establish convergence.
    ///
    /// ```
    /// use feynkit_observables::{ContinuousHistogramConfig, HistogramAccumulatorState, UncertaintyStatus};
    /// let mut histogram = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
    ///     title: "x".into(), x_max: 2.0, n_bins: 2,
    ///     ..ContinuousHistogramConfig::default()
    /// })?;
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

    fn bin_with_moment_index(
        &self,
        display_index: DisplayBinIndex,
    ) -> Result<(&HistogramBinSnapshot, CanonicalBinIndex)> {
        let index = display_index.index();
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
            return Ok((bin, CanonicalBinIndex::new(canonical)));
        }
        if index == self.bins.len() {
            return Ok((&self.underflow_bin, CanonicalBinIndex::new(index)));
        }
        if index == self.bins.len() + 1 {
            return Ok((&self.overflow_bin, CanonicalBinIndex::new(index)));
        }
        Err(ObservableError::InvalidDefinition(
            "bin index outside histogram".into(),
        ))
    }

    /// Copy a validated centered bin moment including all of this histogram's draws.
    /// Indices follow display order; B and B+1 denote underflow and overflow.
    /// Ordinary uncertainty queries should use [`Self::variance`]. This scalar view
    /// also supports explicit larger sample counts by appending implicit zero draws.
    ///
    /// ```
    /// use feynkit_observables::{ContinuousHistogramConfig, HistogramAccumulatorState};
    /// let mut histogram = HistogramAccumulatorState::continuous(ContinuousHistogramConfig::default())?;
    /// histogram.fill_continuous_sample(&[(0.5, 2.0)])?;
    /// let moment = histogram.snapshot().bin_moment(0)?;
    /// assert_eq!(moment.variance(2)?, 1.0);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Rejects invalid bin indices, inconsistent raw moments, and invalid sample counts.
    pub fn bin_moment(&self, index: usize) -> Result<CenteredMoment> {
        let (bin, _) = self.bin_with_moment_index(DisplayBinIndex::new(index))?;
        bin.centered.validate_raw_with(
            bin.sum_weights,
            bin.sum_weights_squared,
            self.sample_count,
            self.correlations.resolution(self.sample_count),
        )?;
        bin.centered.padded(self.sample_count)
    }

    /// Variance of a bin's estimated mean. Indices follow snapshot display order;
    /// indices B and B+1 denote underflow and overflow. See [`Self::statistical_status`].
    /// This convenience interface accepts `usize`; internal identity conversion
    /// distinguishes [`DisplayBinIndex`] from [`CanonicalBinIndex`].
    ///
    /// # Errors
    /// Fails for invalid indices, fewer than two samples, or invalid moments.
    pub fn variance(&self, index: usize) -> Result<f64> {
        self.bin_moment(index)?.variance(self.sample_count)
    }

    /// Covariance of two estimated means, using the indexing of [`Self::variance`].
    /// Unknown covariance is an error, never an implicit zero.
    ///
    /// With full covariance, a linear combination `λᵀμ` of bins has variance `λᵀΣλ`.
    /// For example, the forward-backward difference over closed cosine hemispheres:
    ///
    /// ```
    /// use feynkit_observables::{ContinuousHistogramConfig, CovarianceMode, HistogramAccumulatorState};
    /// let mut hemispheres = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
    ///     title: "b_hemispheres".into(), x_min: -1.0, x_max: 1.0, n_bins: 2,
    ///     include_upper_edge: true, ..Default::default()
    /// })?;
    /// hemispheres.configure_statistics(CovarianceMode::Full)?;
    /// // Per-draw differences F - B are 2, -1 and 0.
    /// for draw in [&[(1.0, 2.0)][..], &[(-0.5, 1.0)], &[(0.8, 3.0), (-1.0, 3.0)]] {
    ///     hemispheres.fill_continuous_sample(draw)?;
    /// }
    /// let snapshot = hemispheres.snapshot();
    /// // λ = (-1, 1) over (backward, forward).
    /// let variance = snapshot.variance(0)? + snapshot.variance(1)? - 2.0 * snapshot.covariance(0, 1)?;
    /// // Variance of the mean of (2, -1, 0): (14/3) / (3 · 2).
    /// assert!((variance - 7.0 / 9.0).abs() < 1e-15);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Fails for invalid indices, missing cross moments, insufficient samples,
    /// or non-finite moments.
    pub fn covariance(&self, left: usize, right: usize) -> Result<f64> {
        if left == right {
            return self.variance(left);
        }
        let (left_bin, left_index) = self.bin_with_moment_index(DisplayBinIndex::new(left))?;
        let (right_bin, right_index) = self.bin_with_moment_index(DisplayBinIndex::new(right))?;
        if self.sample_count < 2 {
            return Err(ObservableError::InsufficientSamples {
                samples: self.sample_count,
            });
        }
        let centered = self
            .correlations
            .inferred_cross_centered(
                left_index.index(),
                right_index.index(),
                left_bin.centered,
                right_bin.centered,
                self.sample_count,
            )
            .ok_or(ObservableError::MissingCovariance { left, right })??;
        let count = self.sample_count as f64;
        let covariance = (centered / count) / (count - 1.0);
        if !covariance.is_finite() {
            return Err(ObservableError::InvalidMoments);
        }
        Ok(covariance)
    }

    /// Mean and standard error for a range of in-range bins in display order.
    /// The complete in-range integral is recorded even with covariance disabled.
    /// Discrete ranges can use recorded dyadic sums when the selected categories
    /// form a canonical range, independently of their display ordering.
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
        if range.len() == 1 {
            return self.estimate(self.bins[range.start].centered);
        }
        if range.start == 0 && range.end == self.bins.len() {
            return self.estimate(self.correlations.in_range_total.centered);
        }
        let mut indices = range
            .clone()
            .map(|index| {
                self.bin_with_moment_index(DisplayBinIndex::new(index))
                    .map(|(_, canonical)| canonical.index())
            })
            .collect::<Result<Vec<_>>>()?;
        indices.sort_unstable();
        let canonical_range = indices[0]..indices[indices.len() - 1] + 1;
        let mean = self.bins[range.clone()].iter().try_fold(0.0, |sum, bin| {
            Ok::<_, ObservableError>(sum + bin.centered.padded(self.sample_count)?.mean_left())
        })?;
        let centered = if canonical_range.len() == indices.len() {
            if let Some(aggregate) =
                self.correlations.aggregates.iter().find(|node| {
                    node.start == canonical_range.start && node.end == canonical_range.end
                })
            {
                return self.estimate(aggregate.moment.centered);
            }
            let mut diagonals = vec![CenteredMoment::default(); self.bins.len()];
            for index in 0..self.bins.len() {
                let (bin, canonical) = self.bin_with_moment_index(DisplayBinIndex::new(index))?;
                diagonals[canonical.index()] = bin.centered;
            }
            self.correlations.range_centered(
                canonical_range,
                &diagonals,
                &self.rebinning_descriptor(),
                self.sample_count,
            )?
        } else {
            let mut centered = self.bins[range.clone()].iter().try_fold(0.0, |sum, bin| {
                Ok::<_, ObservableError>(sum + bin.centered.padded(self.sample_count)?.co_moment())
            })?;
            for left in range.clone() {
                for right in left + 1..range.end {
                    let (left_bin, left_index) =
                        self.bin_with_moment_index(DisplayBinIndex::new(left))?;
                    let (right_bin, right_index) =
                        self.bin_with_moment_index(DisplayBinIndex::new(right))?;
                    centered += 2.0
                        * self
                            .correlations
                            .inferred_cross_centered(
                                left_index.index(),
                                right_index.index(),
                                left_bin.centered,
                                right_bin.centered,
                                self.sample_count,
                            )
                            .ok_or(ObservableError::MissingCovariance { left, right })??;
                }
            }
            centered
        };
        self.estimate(CenteredMoment::from_parts(
            self.sample_count,
            mean,
            mean,
            centered,
        )?)
    }

    /// Integral including both flow bins, recorded in every covariance mode.
    /// Uses the same estimate convention as [`Self::integral`].
    ///
    /// # Errors
    /// Fails for invalid moments. Insufficient samples produce absent estimates.
    pub fn integral_including_flows(&self) -> Result<IndependentEstimate> {
        self.estimate(self.correlations.including_flows_total.centered)
    }

    fn estimate(&self, moment: CenteredMoment) -> Result<IndependentEstimate> {
        let moment = moment.padded(self.sample_count)?;
        Ok(IndependentEstimate {
            mean: (self.sample_count > 0).then(|| moment.mean_left()),
            error: if self.sample_count > 1 {
                Some(moment.variance(self.sample_count)?.sqrt())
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
        self.validate()?;
        let coverage = self.rebinning_descriptor();
        let resolution = self.correlations.resolution(self.sample_count);
        coverage.check_boundaries(boundaries)?;
        if boundaries.len() == self.bins.len() + 1 {
            return Ok(self.clone());
        }
        let centered_diagonals = self
            .bins
            .iter()
            .chain([&self.underflow_bin, &self.overflow_bin])
            .map(|bin| bin.centered.padded(self.sample_count))
            .collect::<Result<Vec<_>>>()?;
        let bins = boundaries
            .windows(2)
            .map(|ends| {
                let chunk = &self.bins[ends[0]..ends[1]];
                let mut bin = chunk[0].clone();
                bin.x_max = chunk.last().and_then(|bin| bin.x_max);
                for other in &chunk[1..] {
                    bin.entry_count = bin
                        .entry_count
                        .checked_add(other.entry_count)
                        .ok_or(ObservableError::InvalidCount)?;
                    bin.mitigated_fill_count = bin
                        .mitigated_fill_count
                        .checked_add(other.mitigated_fill_count)
                        .ok_or(ObservableError::InvalidCount)?;
                    bin.weighted_count += other.weighted_count;
                }
                bin.centered = if ends[0] == 0 && ends[1] == self.bins.len() {
                    self.correlations
                        .in_range_total
                        .centered
                        .padded(self.sample_count)?
                } else if let Some(aggregate) = self
                    .correlations
                    .aggregates
                    .iter()
                    .find(|node| node.start == ends[0] && node.end == ends[1])
                {
                    aggregate.moment.centered.padded(self.sample_count)?
                } else {
                    let mean = centered_diagonals[ends[0]..ends[1]]
                        .iter()
                        .map(|moment| moment.mean_left())
                        .sum();
                    let centered = self.correlations.range_centered(
                        ends[0]..ends[1],
                        &centered_diagonals,
                        &coverage,
                        self.sample_count,
                    )?;
                    CenteredMoment::from_parts(self.sample_count, mean, mean, centered)?
                };
                bin.sum_weights = bin.centered.mean_left() * self.sample_count as f64;
                bin.sum_weights_squared =
                    bin.centered.co_moment() + bin.sum_weights * bin.centered.mean_left();
                bin.centered.validate_raw_with(
                    bin.sum_weights,
                    bin.sum_weights_squared,
                    self.sample_count,
                    resolution,
                )?;
                Ok(bin)
            })
            .collect::<Result<Vec<_>>>()?;
        let rebinned_means = bins
            .iter()
            .chain([&self.underflow_bin, &self.overflow_bin])
            .map(|bin| {
                bin.centered
                    .padded(self.sample_count)
                    .map(|moment| moment.mean_left())
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(Self {
            correlations: self.correlations.rebin(
                boundaries,
                &centered_diagonals,
                &rebinned_means,
                self.sample_count,
            )?,
            kind: self.kind,
            title: self.title.clone(),
            type_description: self.type_description.clone(),
            phase: self.phase,
            value_transform: self.value_transform,
            supports_misbinning_mitigation: self.supports_misbinning_mitigation,
            x_min: self.x_min,
            x_max: self.x_max,
            include_upper_edge: self.include_upper_edge,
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
