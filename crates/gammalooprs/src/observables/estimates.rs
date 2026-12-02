//! Final estimates from independent populations, keeping their raw sample counts separate.

use super::{
    HemisphereBin, HistogramBinSnapshot, HistogramSnapshot, HistogramSnapshotKind,
    ObservableSnapshotBundle,
};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use thiserror::Error;

/// A sum of independent estimates; no fictitious pooled sample count is assigned.
/// See [`ObservableSnapshotBundle::sum_independent_estimates`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct IndependentEstimate {
    pub mean: Option<f64>,
    pub error: Option<f64>,
}

impl IndependentEstimate {
    fn from_bins<'a>(bins: impl IntoIterator<Item = (&'a HistogramBinSnapshot, usize)>) -> Self {
        let mut mean = Some(0.0);
        let mut error = Some(0.0_f64);
        for (bin, count) in bins {
            mean = mean.and_then(|sum| (count > 0).then(|| sum + bin.average(count)));
            error = error.and_then(|sum| (count > 1).then(|| sum.hypot(bin.error(count))));
        }
        Self { mean, error }
    }
}

/// Bin estimates in the first input snapshot's order, with counts for each population.
/// Coordinates and labels are supplied by that compatible raw snapshot.
/// See [`ObservableSnapshotBundle::sum_independent_estimates`].
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct HistogramEstimates {
    pub sample_counts: Vec<usize>,
    pub bins: Vec<IndependentEstimate>,
    pub underflow: IndependentEstimate,
    pub overflow: IndependentEstimate,
}

impl HistogramEstimates {
    fn from_histograms(histograms: &[&HistogramSnapshot]) -> Self {
        let first = histograms[0];
        let discrete_bins = histograms
            .iter()
            .map(|histogram| {
                histogram
                    .bins
                    .iter()
                    .filter_map(|bin| bin.bin_id.map(|id| (id, bin)))
                    .collect::<BTreeMap<_, _>>()
            })
            .collect::<Vec<_>>();
        let bins = first
            .bins
            .iter()
            .enumerate()
            .map(|(index, bin)| {
                IndependentEstimate::from_bins(histograms.iter().enumerate().map(
                    |(population, histogram)| {
                        let other = match first.kind {
                            HistogramSnapshotKind::Discrete => {
                                let id = bin
                                    .bin_id
                                    .expect("validated discrete histogram has bin identifiers");
                                discrete_bins[population][&id]
                            }
                            HistogramSnapshotKind::Continuous => &histogram.bins[index],
                        };
                        (other, histogram.sample_count)
                    },
                ))
            })
            .collect();
        Self {
            sample_counts: histograms
                .iter()
                .map(|histogram| histogram.sample_count)
                .collect(),
            bins,
            underflow: IndependentEstimate::from_bins(
                histograms
                    .iter()
                    .map(|histogram| (&histogram.underflow_bin, histogram.sample_count)),
            ),
            overflow: IndependentEstimate::from_bins(
                histograms
                    .iter()
                    .map(|histogram| (&histogram.overflow_bin, histogram.sample_count)),
            ),
        }
    }
}

/// Presentation estimates, distinct from mergeable/reconstructible raw snapshots.
/// See [`ObservableSnapshotBundle::sum_independent_estimates`].
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct ObservableEstimates {
    pub histograms: BTreeMap<String, HistogramEstimates>,
}

/// Independent estimates must describe the same observables and bins.
/// See [`ObservableSnapshotBundle::sum_independent_estimates`].
#[derive(Clone, Debug, Eq, Error, PartialEq)]
pub enum ObservableEstimateError {
    #[error("independent estimates have different observable names")]
    ObservableNames,
    #[error("independent estimates have incompatible histogram '{0}'")]
    HistogramLayout(String),
    #[error("histogram '{0}' is not a forward-backward layout: it needs discrete bins -1, 0 and 1")]
    ForwardBackwardLayout(String),
    #[error("histogram '{title}' has {sample_count} samples; a covariance needs at least two")]
    TooFewSamples { title: String, sample_count: usize },
}

/// Correlated estimate of a forward-backward asymmetry `A = N / D`.
///
/// `N = F - B` and `D = F + B` are means over the same Monte Carlo samples, so
/// they are correlated; the covariance of their means is retained and enters
/// [`Self::asymmetry_error`]. Build one with
/// [`HistogramSnapshot::forward_backward_estimate`].
///
/// ```
/// use gammalooprs::observables::ForwardBackwardEstimate;
///
/// let lo = ForwardBackwardEstimate {
///     numerator: 0.25,
///     denominator: 1.0,
///     numerator_variance: 1.0e-6,
///     denominator_variance: 4.0e-6,
///     covariance: 1.0e-6,
/// };
/// assert_eq!(lo.asymmetry(), 0.25);
/// // Positive correlation reduces the uncertainty of the ratio.
/// let uncorrelated = ForwardBackwardEstimate { covariance: 0.0, ..lo };
/// assert!(lo.asymmetry_error() < uncorrelated.asymmetry_error());
/// // Independent LO and NLO runs add without a cross covariance.
/// let total = ForwardBackwardEstimate::sum_independent([&lo, &lo]);
/// assert_eq!((total.numerator, total.covariance), (0.5, 2.0e-6));
/// ```
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct ForwardBackwardEstimate {
    /// Mean of the signed numerator `N = F - B`.
    pub numerator: f64,
    /// Mean of the denominator `D = F + B`.
    pub denominator: f64,
    /// Variance of the mean of `N`.
    pub numerator_variance: f64,
    /// Variance of the mean of `D`.
    pub denominator_variance: f64,
    /// Covariance of the means of `N` and `D`.
    pub covariance: f64,
}

impl ForwardBackwardEstimate {
    /// The asymmetry `N / D`.
    pub fn asymmetry(&self) -> f64 {
        self.numerator / self.denominator
    }

    /// The first-order (delta-method) standard error of `N / D`,
    /// `sqrt(var N - 2 A cov(N, D) + A^2 var D) / |D|`.
    pub fn asymmetry_error(&self) -> f64 {
        let asymmetry = self.asymmetry();
        (self.numerator_variance - 2.0 * asymmetry * self.covariance
            + asymmetry * asymmetry * self.denominator_variance)
            .max(0.0)
            .sqrt()
            / self.denominator.abs()
    }

    /// The standard error of the mean of `N`.
    pub fn numerator_error(&self) -> f64 {
        self.numerator_variance.max(0.0).sqrt()
    }

    /// The standard error of the mean of `D`.
    pub fn denominator_error(&self) -> f64 {
        self.denominator_variance.max(0.0).sqrt()
    }

    /// The sum of statistically independent estimates, such as separate LO and
    /// NLO integrations: means, variances and covariances add.
    pub fn sum_independent<'a>(estimates: impl IntoIterator<Item = &'a Self>) -> Self {
        estimates
            .into_iter()
            .fold(Self::default(), |sum, estimate| Self {
                numerator: sum.numerator + estimate.numerator,
                denominator: sum.denominator + estimate.denominator,
                numerator_variance: sum.numerator_variance + estimate.numerator_variance,
                denominator_variance: sum.denominator_variance + estimate.denominator_variance,
                covariance: sum.covariance + estimate.covariance,
            })
    }
}

impl HistogramSnapshot {
    /// The correlated forward-backward estimate of a histogram filled by the
    /// `afb` quantity ([`QuantitySettings::ForwardBackward`]).
    ///
    /// Per sample, the signed bin holds `N = F - B`, so the bins' second
    /// moments give every cross moment: `sum D^2 = 2 sum F^2 + 2 sum B^2 - sum N^2`
    /// and `sum N D = sum F^2 - sum B^2`.
    ///
    /// # Errors
    ///
    /// [`ObservableEstimateError::ForwardBackwardLayout`] without discrete bins
    /// `-1`, `0` and `1`; [`ObservableEstimateError::TooFewSamples`] with fewer
    /// than two samples.
    ///
    /// [`QuantitySettings::ForwardBackward`]: super::QuantitySettings::ForwardBackward
    ///
    /// # Examples
    ///
    /// See the `afb` quantity tests in `tests/tests/test_differential.rs`.
    pub fn forward_backward_estimate(
        &self,
    ) -> Result<ForwardBackwardEstimate, ObservableEstimateError> {
        let bin = |component: HemisphereBin| {
            self.bins
                .iter()
                .find(|bin| bin.bin_id == Some(component.bin_id()))
                .filter(|_| self.kind == HistogramSnapshotKind::Discrete)
                .ok_or_else(|| ObservableEstimateError::ForwardBackwardLayout(self.title.clone()))
        };
        let (backward, signed, forward) = (
            bin(HemisphereBin::Backward)?,
            bin(HemisphereBin::Signed)?,
            bin(HemisphereBin::Forward)?,
        );
        if self.sample_count < 2 {
            return Err(ObservableEstimateError::TooFewSamples {
                title: self.title.clone(),
                sample_count: self.sample_count,
            });
        }
        let n = self.sample_count as f64;
        let sum_n = signed.sum_weights;
        let sum_d = forward.sum_weights + backward.sum_weights;
        let sum_n2 = signed.sum_weights_squared;
        let sum_d2 = 2.0 * (forward.sum_weights_squared + backward.sum_weights_squared) - sum_n2;
        let sum_nd = forward.sum_weights_squared - backward.sum_weights_squared;
        let normalization = n * (n - 1.0);
        Ok(ForwardBackwardEstimate {
            numerator: sum_n / n,
            denominator: sum_d / n,
            numerator_variance: (sum_n2 - sum_n * sum_n / n) / normalization,
            denominator_variance: (sum_d2 - sum_d * sum_d / n) / normalization,
            covariance: (sum_nd - sum_n * sum_d / n) / normalization,
        })
    }
}

impl ObservableSnapshotBundle {
    /// Sum independent population means and variances, without pooling their counts.
    ///
    /// For stratification, each input is one stratum's conditional-weight statistics.
    /// Merge worker batches within each stratum before calling this operation.
    /// A population with no attempts makes the mean unavailable; fewer than two
    /// attempts makes the error unavailable. Covariances between bins are not implied.
    ///
    /// # Errors
    /// Returns an error for different observable names or incompatible bin layouts.
    ///
    /// # Examples
    /// ```
    /// use gammalooprs::observables::ObservableSnapshotBundle;
    /// let strata = [ObservableSnapshotBundle::default(), ObservableSnapshotBundle::default()];
    /// let estimates = ObservableSnapshotBundle::sum_independent_estimates(&strata)?;
    /// assert!(estimates.histograms.is_empty());
    /// # Ok::<(), gammalooprs::observables::ObservableEstimateError>(())
    /// ```
    pub fn sum_independent_estimates<'a>(
        populations: impl IntoIterator<Item = &'a Self>,
    ) -> Result<ObservableEstimates, ObservableEstimateError> {
        let populations = populations.into_iter().collect::<Vec<_>>();
        let Some(first) = populations.first() else {
            return Ok(ObservableEstimates::default());
        };
        if populations
            .iter()
            .any(|population| !population.histograms.keys().eq(first.histograms.keys()))
        {
            return Err(ObservableEstimateError::ObservableNames);
        }
        let mut histograms = BTreeMap::new();
        for (name, reference) in &first.histograms {
            let inputs = populations
                .iter()
                .map(|population| &population.histograms[name])
                .collect::<Vec<_>>();
            if inputs
                .iter()
                .any(|histogram| !reference.has_compatible_layout(histogram))
            {
                return Err(ObservableEstimateError::HistogramLayout(name.clone()));
            }
            histograms.insert(name.clone(), HistogramEstimates::from_histograms(&inputs));
        }
        Ok(ObservableEstimates { histograms })
    }
}
