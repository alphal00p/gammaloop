//! Centered sample moments and histogram estimator provenance.
//! Cross rows retain the jointly nonzero subset; full-population queries combine
//! it with the marginal populations and the zero-product remainder. This keeps
//! sparse workers independent of the number of untouched histogram bins.

use crate::{
    FloatEnvironment, MomentCheck, MomentLocation, MomentMismatch, ObservableError,
    RebinningDescriptor, Result,
};
use bincode_trait_derive::{Decode, Encode};
use schemars::JsonSchema;
use serde::de::Error as DeserializeError;
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use std::alloc::Layout;
use std::ops::Range;
use std::result::Result as StdResult;

/// Which additional sample moments to record. Full mode includes both flow bins;
/// banded distance and dyadic alignment refer to ascending in-range bin indices.
/// See [`crate::HistogramAccumulatorState::configure_statistics`] for an example.
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, Encode, Decode, JsonSchema,
)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum CovarianceMode {
    #[default]
    None,
    Full,
    Banded {
        max_bin_distance: usize,
    },
    Dyadic,
}

#[derive(Serialize, Deserialize)]
#[serde(remote = "CovarianceMode")]
enum CovarianceCheckpoint {
    None,
    Full,
    Banded { max_bin_distance: usize },
    Dyadic,
}

impl CovarianceMode {
    /// Whether every pair of in-range bins has recorded joint moments, so the in-range
    /// total must equal the sum of its covariance matrix. Only [`Self::Full`] also
    /// covers both flow bins. See [`CovarianceMatrixSum`].
    pub(crate) fn records_every_in_range_pair(self, bins: usize) -> bool {
        match self {
            Self::Full => true,
            Self::Banded { max_bin_distance } => max_bin_distance >= bins.saturating_sub(1),
            Self::None | Self::Dyadic => false,
        }
    }

    pub(crate) fn serialize_checkpoint<Output: Serializer>(
        &self,
        serializer: Output,
    ) -> StdResult<Output::Ok, Output::Error> {
        if serializer.is_human_readable() {
            self.serialize(serializer)
        } else {
            CovarianceCheckpoint::serialize(self, serializer)
        }
    }

    pub(crate) fn deserialize_checkpoint<'de, Input: Deserializer<'de>>(
        deserializer: Input,
    ) -> StdResult<Self, Input::Error> {
        if deserializer.is_human_readable() {
            Self::deserialize(deserializer)
        } else {
            CovarianceCheckpoint::deserialize(deserializer)
        }
    }
}

/// The estimator whose Monte Carlo errors are represented, not a claim of
/// accuracy relative to the original histogram.
/// Inspect this through [`crate::HistogramSnapshot::statistical_status`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum HistogramEstimator {
    #[default]
    Unmodified,
    /// Historical estimator provenance for explicit analysis-only imports.
    LegacyMisbinning {
        max_normalized_distance: f64,
    },
    ClusterMisbinning {
        max_normalized_distance: f64,
    },
    /// Every interior bin edge is a linear ramp `width` bin widths wide, so an entry near
    /// one is shared between the adjacent bins. In range, the histogram is the unmodified
    /// one convolved with a box of that width. The outermost edges stay sharp: the first
    /// and last bins keep what the box carries beyond the range, and the flow bins fill as
    /// without a ramp.
    EdgeRamp {
        width: f64,
    },
}

#[derive(Serialize, Deserialize)]
enum EstimatorCheckpoint {
    Unmodified,
    LegacyMisbinning {
        max_normalized_distance: f64,
    },
    /// Binary discriminant 2 belonged to the retired linear estimator.
    Retired,
    ClusterMisbinning {
        max_normalized_distance: f64,
    },
    EdgeRamp {
        width: f64,
    },
}

impl HistogramEstimator {
    pub(crate) fn edge_ramp(width: f64) -> Result<Self> {
        if width.is_finite() && width > 0.0 {
            Ok(Self::EdgeRamp { width })
        } else {
            Err(ObservableError::InvalidDefinition(
                "active edge ramp width must be finite and positive".into(),
            ))
        }
    }

    pub(crate) fn cluster(max_normalized_distance: f64) -> Result<Self> {
        if max_normalized_distance.is_finite() && max_normalized_distance > 0.0 {
            Ok(Self::ClusterMisbinning {
                max_normalized_distance,
            })
        } else {
            Err(ObservableError::InvalidDefinition(
                "active cluster misbinning distance must be finite and positive".into(),
            ))
        }
    }

    pub(crate) fn serialize_checkpoint<Output: Serializer>(
        &self,
        serializer: Output,
    ) -> StdResult<Output::Ok, Output::Error> {
        if serializer.is_human_readable() {
            self.serialize(serializer)
        } else {
            match *self {
                Self::EdgeRamp { width } => EstimatorCheckpoint::EdgeRamp { width },
                Self::Unmodified => EstimatorCheckpoint::Unmodified,
                Self::LegacyMisbinning {
                    max_normalized_distance,
                } => EstimatorCheckpoint::LegacyMisbinning {
                    max_normalized_distance,
                },
                Self::ClusterMisbinning {
                    max_normalized_distance,
                } => EstimatorCheckpoint::ClusterMisbinning {
                    max_normalized_distance,
                },
            }
            .serialize(serializer)
        }
    }

    pub(crate) fn deserialize_checkpoint<'de, Input: Deserializer<'de>>(
        deserializer: Input,
    ) -> StdResult<Self, Input::Error> {
        if deserializer.is_human_readable() {
            match Self::deserialize(deserializer)? {
                Self::ClusterMisbinning {
                    max_normalized_distance,
                } => Self::cluster(max_normalized_distance).map_err(Input::Error::custom),
                Self::EdgeRamp { width } => Self::edge_ramp(width).map_err(Input::Error::custom),
                estimator => Ok(estimator),
            }
        } else {
            match EstimatorCheckpoint::deserialize(deserializer)? {
                EstimatorCheckpoint::Unmodified => Ok(Self::Unmodified),
                EstimatorCheckpoint::LegacyMisbinning {
                    max_normalized_distance,
                } => Ok(Self::LegacyMisbinning {
                    max_normalized_distance,
                }),
                EstimatorCheckpoint::ClusterMisbinning {
                    max_normalized_distance,
                } => Self::cluster(max_normalized_distance).map_err(Input::Error::custom),
                EstimatorCheckpoint::EdgeRamp { width } => {
                    Self::edge_ramp(width).map_err(Input::Error::custom)
                }
                EstimatorCheckpoint::Retired => {
                    Err(Input::Error::custom("retired linear histogram estimator"))
                }
            }
        }
    }

    fn deserialize_raw_checkpoint<'de, Input: Deserializer<'de>>(
        deserializer: Input,
    ) -> StdResult<Self, Input::Error> {
        let estimator = Self::deserialize_checkpoint(deserializer)?;
        if matches!(estimator, Self::LegacyMisbinning { .. }) {
            return Err(Input::Error::custom(
                "legacy-paired raw histogram statistics cannot be restored",
            ));
        }
        Ok(estimator)
    }

    pub(crate) fn same_definition(self, other: Self) -> bool {
        match (self, other) {
            (Self::Unmodified, Self::Unmodified) => true,
            (
                Self::ClusterMisbinning {
                    max_normalized_distance: left,
                },
                Self::ClusterMisbinning {
                    max_normalized_distance: right,
                },
            )
            | (
                Self::LegacyMisbinning {
                    max_normalized_distance: left,
                },
                Self::LegacyMisbinning {
                    max_normalized_distance: right,
                },
            )
            | (Self::EdgeRamp { width: left }, Self::EdgeRamp { width: right }) => {
                left.to_bits() == right.to_bits()
            }
            _ => false,
        }
    }
}

/// Availability of marginal Monte Carlo uncertainties, separate from covariance
/// coverage and estimator bias. See [`crate::HistogramSnapshot::statistical_status`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum UncertaintyStatus {
    Available,
    InsufficientSamples,
    InvalidMoments,
}

/// Query result describing a histogram's statistical capabilities and provenance.
/// See [`crate::HistogramSnapshot::statistical_status`] for an example.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct HistogramStatisticalStatus {
    pub marginal_uncertainties: UncertaintyStatus,
    pub recording: CovarianceMode,
    pub estimator: HistogramEstimator,
    pub original_bin_count: usize,
    pub rebinned: bool,
}

/// Mergeable centered moments of a scalar or a pair of scalar observations.
/// Missing scalar draws are zero observations, incorporated by [`Self::padded`].
/// Sparse cross rows instead describe a conditional joint subset; histogram
/// queries combine it with both complete marginal populations.
/// Raw sums remain available elsewhere for reporting; uncertainty is determined
/// by this centered state, never by subtracting two large raw moments.
///
/// ```
/// use feynkit_observables::CenteredMoment;
/// let moments = CenteredMoment::from_value(1e8)
///     .merged(CenteredMoment::from_value(1e8 + 1.0))?;
/// assert_eq!(moments.variance(2)?, 0.25);
/// # Ok::<(), feynkit_observables::ObservableError>(())
/// ```
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CenteredMoment {
    count: usize,
    mean_left: f64,
    mean_right: f64,
    co_moment: f64,
}

/// Histogram-relative validation floor. Consistency checks tolerate discrepancies below
/// [`Self::RELATIVE`] times the root sum of squares of a histogram's per-draw totals,
/// and treat the spread of draws that small as unresolved. Such draws cannot matter next
/// to the rest of the histogram, while their moments may have lost precision to
/// underflow, notably spread lost before an expanding rescale, or to flush-to-zero; see
/// [`crate::FloatEnvironment`]. Reported moments are unchanged. A histogram whose draws
/// are all that small gets a floor that underflows to zero, so its checks rely on the
/// subnormal allowances of [`CenteredMoment`] alone.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(crate) struct Resolution {
    /// Floor for a sum of weights.
    sum: f64,
}

impl Resolution {
    /// The relative floor η. Spread lost to underflow is at most one subnormal spacing
    /// per draw, which the floor covers whenever typical per-draw totals exceed about
    /// 2e-62, in any units and after any rescale. A 1% discrepancy remains detectable in
    /// every bin above 1e-98 of the totals; physical distributions span far fewer orders
    /// of magnitude.
    pub(crate) const RELATIVE: f64 = 1e-100;

    /// No floor, for a population checked without its histogram.
    pub(crate) const NONE: Self = Self { sum: 0.0 };

    /// The floor of a histogram whose per-draw totals over `samples` draws are `total`.
    /// An invalid total yields no floor; its own checks reject it.
    pub(crate) fn of_total(total: CenteredMoment, samples: usize) -> Self {
        let Ok(total) = total.padded(samples) else {
            return Self::NONE;
        };
        // The root sum of squared totals, sqrt(co + N·mean²), within a factor of √2
        // and without overflow. A negative co-moment yields NaN, which `max` skips.
        let scale = total
            .co_moment
            .sqrt()
            .max((samples as f64).sqrt() * total.mean_left.abs());
        if scale.is_finite() {
            Self {
                sum: Self::RELATIVE * scale,
            }
        } else {
            Self::NONE
        }
    }

    /// The floor after scaling every draw by `factor`.
    #[must_use]
    pub(crate) fn rescaled(self, factor: f64) -> Self {
        Self {
            sum: self.sum * factor.abs(),
        }
    }

    /// The larger floor, for populations combining two histograms.
    #[must_use]
    pub(crate) fn max(self, other: Self) -> Self {
        Self {
            sum: self.sum.max(other.sum),
        }
    }

    /// Floor for a sum of weights, or for a root sum of squares.
    fn sum(self) -> f64 {
        self.sum
    }

    /// Floor for a mean over `count` draws.
    fn mean(self, count: usize) -> f64 {
        self.sum / count.max(1) as f64
    }

    /// Floor for a spread or a raw sum of squares or products: that of draws at the floor.
    fn square(self) -> f64 {
        self.sum * self.sum
    }
}

impl CenteredMoment {
    /// One observation of a scalar. See the type example; ingestion validates finiteness.
    pub fn from_value(value: f64) -> Self {
        Self::from_pair(value, value)
    }

    /// One paired observation. See [`Self::covariance`]; ingestion validates finiteness.
    pub fn from_pair(left: f64, right: f64) -> Self {
        Self {
            count: 1,
            mean_left: left,
            mean_right: right,
            co_moment: 0.0,
        }
    }

    /// Construct a centered population, for example after summing correlated bins.
    /// See the type example for ordinary observation accumulation.
    ///
    /// # Errors
    /// Rejects nonfinite moments and nonzero centered spread with fewer than two draws.
    pub fn from_parts(
        count: usize,
        mean_left: f64,
        mean_right: f64,
        co_moment: f64,
    ) -> Result<Self> {
        let moments = Self {
            count,
            mean_left,
            mean_right,
            co_moment,
        };
        moments.validate()?;
        Ok(moments)
    }

    /// Represented observations before implicit-zero padding. See [`Self::padded`].
    pub fn count(self) -> usize {
        self.count
    }
    /// Left population mean, not an independently normalized contribution. See [`Self::merged`].
    pub fn mean_left(self) -> f64 {
        self.mean_left
    }
    /// Right population mean. Scalar populations have equal means. See [`Self::from_value`].
    pub fn mean_right(self) -> f64 {
        self.mean_right
    }
    /// Sum of centered products, before division by sample counts. See [`Self::covariance`].
    pub fn co_moment(self) -> f64 {
        self.co_moment
    }

    /// Validate stored centered coordinates. See the type example.
    ///
    /// # Errors
    /// Rejects nonfinite values and inconsistent empty/single-observation populations.
    pub fn validate(self) -> Result<()> {
        if !self.mean_left.is_finite()
            || !self.mean_right.is_finite()
            || !self.co_moment.is_finite()
            || (self.count == 0 && (self.mean_left != 0.0 || self.mean_right != 0.0))
            || (self.count < 2 && self.co_moment != 0.0)
        {
            return Err(ObservableError::InvalidMoments);
        }
        Ok(())
    }

    /// Whether every represented draw is zero, as for a bin without entries.
    pub(crate) fn holds_only_zeros(self) -> bool {
        self.mean_left == 0.0 && self.mean_right == 0.0 && self.co_moment == 0.0
    }

    /// Include zero-valued draws omitted by sparse storage. See the type example.
    ///
    /// # Errors
    /// Rejects a smaller target count or nonfinite centered arithmetic.
    pub fn padded(self, samples: usize) -> Result<Self> {
        let missing = samples
            .checked_sub(self.count)
            .ok_or(ObservableError::InvalidCount)?;
        self.merged(Self {
            count: missing,
            ..Self::default()
        })
    }

    /// Pool independent raw draws using the parallel centered-moment formula.
    /// This is not addition of independently normalized estimates. See the type example.
    ///
    /// # Errors
    /// Rejects invalid moments, count overflow, or nonfinite arithmetic.
    pub fn merged(self, other: Self) -> Result<Self> {
        self.validate()?;
        other.validate()?;
        let count = self
            .count
            .checked_add(other.count)
            .ok_or(ObservableError::InvalidCount)?;
        if self.count == 0 {
            return Ok(other);
        }
        if other.count == 0 {
            return Ok(self);
        }
        let fraction = other.count as f64 / count as f64;
        let left_difference = other.mean_left - self.mean_left;
        let right_difference = other.mean_right - self.mean_right;
        let correction = (left_difference * fraction) * (right_difference * self.count as f64);
        let (mean_left, mean_right) = if self.count < other.count {
            let fraction = self.count as f64 / count as f64;
            (
                (-left_difference).mul_add(fraction, other.mean_left),
                (-right_difference).mul_add(fraction, other.mean_right),
            )
        } else {
            (
                left_difference.mul_add(fraction, self.mean_left),
                right_difference.mul_add(fraction, self.mean_right),
            )
        };
        Self::from_parts(
            count,
            mean_left,
            mean_right,
            self.co_moment + other.co_moment + correction,
        )
    }

    /// Remove an exact previously included raw population using centered moments.
    /// Callers must retain that population and enforce membership themselves.
    /// See [`Self::merged`] for the inverse operation.
    ///
    /// # Errors
    /// Rejects invalid counts, impossible residual moments, or cancellation requiring a rebuild.
    pub fn removed(self, other: Self) -> Result<Self> {
        self.remove_population(other, false)
    }

    /// Remove a scalar population, checking nonnegative residual spread.
    /// See [`Self::removed`] for ownership and reconstruction requirements.
    ///
    /// # Errors
    /// Rejects non-scalar moments and impossible residual variance.
    pub fn removed_scalar(self, other: Self) -> Result<Self> {
        if self.mean_left != self.mean_right
            || other.mean_left != other.mean_right
            || self.co_moment < 0.0
            || other.co_moment < 0.0
        {
            return Err(ObservableError::InvalidMoments);
        }
        self.remove_population(other, true)
    }

    fn remove_population(self, other: Self, scalar: bool) -> Result<Self> {
        self.validate()?;
        other.validate()?;
        let count = self
            .count
            .checked_sub(other.count)
            .ok_or(ObservableError::InvalidCount)?;
        if other.count == 0 {
            return Ok(self);
        }
        if count == 0 {
            return self.removed_leaving_zeros(other);
        }
        let ratio = other.count as f64 / count as f64;
        let mean_left = (self.mean_left - other.mean_left).mul_add(ratio, self.mean_left);
        let mean_right = (self.mean_right - other.mean_right).mul_add(ratio, self.mean_right);
        let correction = ((other.mean_left - mean_left) * (other.count as f64 / self.count as f64))
            * ((other.mean_right - mean_right) * count as f64);
        let mut co_moment = self.co_moment - other.co_moment - correction;
        let tolerance =
            64.0 * f64::EPSILON * (self.co_moment.abs() + other.co_moment.abs() + correction.abs());
        if scalar {
            // A residual spread within rounding of the cancelled terms has lost its
            // information; reporting it would turn a nonzero uncertainty into zero. A truly
            // constant population cancels exactly, with zero tolerance.
            if co_moment < -tolerance || (count >= 2 && tolerance > 0.0 && co_moment <= tolerance) {
                return Err(ObservableError::RebuildRequired);
            }
            co_moment = co_moment.max(0.0);
        }
        if count == 1 {
            if co_moment.abs() > tolerance {
                return Err(ObservableError::RebuildRequired);
            }
            co_moment = 0.0;
        }
        Self::from_parts(count, mean_left, mean_right, co_moment)
    }

    /// Remove a population containing every nonzero draw, leaving only zero draws.
    /// The remainder is known exactly, so cancellation cannot lose information: only
    /// agreement between both padded populations is checked. See [`Self::removed`].
    ///
    /// # Errors
    /// Rejects a larger removed population, and reports material disagreement as
    /// cancellation requiring a rebuild.
    pub(crate) fn removed_leaving_zeros(self, other: Self) -> Result<Self> {
        self.validate()?;
        let count = self
            .count
            .checked_sub(other.count)
            .ok_or(ObservableError::InvalidCount)?;
        let other = other.padded(self.count)?;
        let spread =
            Self::square_bound(self.co_moment.abs().max(other.co_moment.abs()), self.count);
        let spread_scale = (spread / self.count.max(1) as f64).sqrt();
        let co_moment_tolerance = Self::tolerance(
            self.co_moment,
            other.co_moment,
            0.0,
            self.count,
            Self::subnormal_roundoff(self.count),
        );
        if !Self::agrees(
            self.mean_left,
            other.mean_left,
            spread_scale,
            self.count,
            0.0,
        ) || !Self::agrees(
            self.mean_right,
            other.mean_right,
            spread_scale,
            self.count,
            0.0,
        ) || !Self::agrees_within(self.co_moment, other.co_moment, co_moment_tolerance)
        {
            return Err(ObservableError::RebuildRequired);
        }
        Ok(Self {
            count,
            ..Self::default()
        })
    }

    /// Scale both coordinates without prematurely squaring the coefficient.
    /// See [`Self::merged`]. Ingestion validates the resulting finite values.
    #[must_use]
    pub fn rescaled(self, factor: f64) -> Self {
        Self {
            count: self.count,
            mean_left: self.mean_left * factor,
            mean_right: self.mean_right * factor,
            co_moment: (self.co_moment * factor) * factor,
        }
    }

    /// Scale the draws of this state after including the zero draws of `samples`.
    /// Zero padding then rounds at the magnitude the moments were validated at, for every
    /// moment of the same draws, so a spread that underflowed is lost consistently instead
    /// of being resolved for some moments after an expanding factor. See [`Self::rescaled`].
    ///
    /// # Errors
    /// Rejects a state with more draws than `samples`.
    pub(crate) fn padded_rescaled(self, factor: f64, samples: usize) -> Result<Self> {
        Ok(self.padded(samples)?.rescaled(factor))
    }

    /// Re-derive a raw second moment `Σ xᵢyᵢ` of this state's draws, padded to `samples`,
    /// when scaling by `factor` cannot scale it faithfully. Products that underflowed
    /// before scaling cannot be restored: each lost at most half a subnormal spacing,
    /// which an expanding factor would raise above the subnormal allowance of
    /// [`Self::validate_raw`] and [`Self::validate_product`]. A raw moment that such
    /// losses can dominate is replaced by the value implied by the scaled centered
    /// state. Validation before scaling bounds the replacement by `samples` subnormal
    /// spacings times `factor²`. `None` means plain scaling by `factor²` is faithful.
    pub(crate) fn rederived_second_moment(
        self,
        raw: f64,
        factor: f64,
        samples: usize,
    ) -> Result<Option<f64>> {
        // Below this magnitude half a spacing per product exceeds the 64ε relative
        // allowance per product of the raw moment.
        let underflow_dominated = f64::from_bits(1) / (128.0 * f64::EPSILON);
        if factor.abs() <= 1.0 || raw.abs() >= underflow_dominated {
            return Ok(None);
        }
        let centered = self.padded_rescaled(factor, samples)?;
        Ok(Some(
            centered.co_moment + (centered.mean_left * samples as f64) * centered.mean_right,
        ))
    }

    fn agrees(actual: f64, expected: f64, scale: f64, count: usize, floor: f64) -> bool {
        Self::agrees_within(
            actual,
            expected,
            Self::tolerance(actual, expected, scale, count, floor),
        )
    }

    /// Relative rounding allowance for `count` accumulated terms, at least `absolute_floor`.
    fn tolerance(actual: f64, expected: f64, scale: f64, count: usize, absolute_floor: f64) -> f64 {
        ((64.0 * f64::EPSILON * count.max(1) as f64) * actual.abs().max(expected.abs()).max(scale))
            .max(absolute_floor)
    }

    fn agrees_within(actual: f64, expected: f64, tolerance: f64) -> bool {
        actual.is_finite() && expected.is_finite() && (actual - expected).abs() <= tolerance
    }

    /// Report a failed consistency check of this state, padded to `samples` draws.
    /// Callers add the location and entry count.
    fn mismatch(
        self,
        samples: usize,
        check: MomentCheck,
        actual: f64,
        expected: f64,
        tolerance: f64,
    ) -> ObservableError {
        ObservableError::InconsistentMoments(Box::new(MomentMismatch {
            histogram: None,
            location: MomentLocation::Unknown,
            check,
            samples,
            entries: None,
            mean: self.mean_left,
            co_moment: self.co_moment,
            actual,
            expected,
            tolerance,
            float_environment: FloatEnvironment::current(),
        }))
    }

    /// Rounding allowance for comparing two accumulations of `products` products in
    /// the subnormal range. A rounded product can differ from its exact value by half a
    /// subnormal spacing, and subnormal sums lie exactly on that uniform lattice. For N
    /// draws the raw path rounds up to N products; the centered path rounds up to N−1
    /// merge corrections (including zero padding) and the final mean-product term.
    /// One spacing per product therefore covers both paths. The same allowance bounds
    /// what `products` squares lose to underflow; see [`Self::square_bound`].
    pub(crate) fn subnormal_roundoff(products: usize) -> f64 {
        products as f64 * f64::from_bits(1)
    }

    /// Validation-only upper bound on the exact sum of `terms` squares from their rounded
    /// sum. Squares below half a subnormal spacing round to zero, so draws smaller than
    /// about `sqrt(f64::from_bits(1))` ≈ 2.2e-162 leave no trace in `square`. Rounding
    /// that scales with such draws is bounded through this allowance, never by an
    /// underflowed zero. Reported moments are unchanged.
    fn square_bound(square: f64, terms: usize) -> f64 {
        square + Self::subnormal_roundoff(terms)
    }

    /// Check raw reporting sums against the authoritative scalar centered state.
    /// See the type example. This does not obtain variance by raw subtraction.
    /// Subnormal squares are compared within one subnormal spacing per accumulated product,
    /// so both sums must be accumulated with gradual underflow. Under flush-to-zero the
    /// dropped subnormal products are reported, not tolerated; see [`crate::FloatEnvironment`].
    ///
    /// The sum is compared within rounding proportional to `samples · Σ|w|`, which covers
    /// the subnormal lattice rounding of a padded mean as well. `Σ|w|` is bounded by
    /// `sqrt(samples · Σw²)`, allowing one subnormal spacing per draw for squares lost to
    /// underflow: when every square underflowed, the draws are unresolved below about
    /// 2.2e-162, and the sum check cannot detect discrepancies below roughly
    /// `3e-176 · samples²`.
    ///
    /// # Errors
    /// Rejects malformed counters and nonfinite/negative squares as
    /// [`ObservableError::InvalidMoments`], and inconsistent reporting sums as
    /// [`ObservableError::InconsistentMoments`].
    pub fn validate_raw(self, sum: f64, square: f64, samples: usize) -> Result<()> {
        self.validate_raw_with(sum, square, samples, Resolution::NONE)
    }

    /// [`Self::validate_raw`] for a population of a histogram with `resolution`, below
    /// which discrepancies, including flushed subnormal products, are tolerated.
    pub(crate) fn validate_raw_with(
        self,
        sum: f64,
        square: f64,
        samples: usize,
        resolution: Resolution,
    ) -> Result<()> {
        let centered = self.padded(samples)?;
        if centered.mean_left != centered.mean_right || centered.co_moment < 0.0 || square < 0.0 {
            return Err(ObservableError::InvalidMoments);
        }
        let expected_sum = centered.mean_left * samples as f64;
        let expected_square = centered.co_moment + expected_sum * centered.mean_left;
        if ![sum, square, expected_sum, expected_square]
            .iter()
            .all(|value| value.is_finite())
        {
            return Err(ObservableError::InvalidMoments);
        }
        // Merging rounds each mean by at most half its spacing plus ε times its operands,
        // so both paths differ by at most about ε·samples·Σ|w| plus samples² subnormal
        // spacings, which the 64ε slack absorbs.
        let cancellation_scale =
            Self::square_bound(square, samples).sqrt() * (samples as f64).sqrt();
        let sum_tolerance = Self::tolerance(
            sum,
            expected_sum,
            cancellation_scale,
            samples,
            resolution.sum(),
        );
        if !Self::agrees_within(sum, expected_sum, sum_tolerance) {
            return Err(centered.mismatch(
                samples,
                MomentCheck::Sum,
                sum,
                expected_sum,
                sum_tolerance,
            ));
        }
        let square_tolerance = Self::tolerance(
            square,
            expected_square,
            0.0,
            samples,
            Self::subnormal_roundoff(samples).max(resolution.square()),
        );
        if !Self::agrees_within(square, expected_square, square_tolerance) {
            return Err(centered.mismatch(
                samples,
                MomentCheck::Square,
                square,
                expected_square,
                square_tolerance,
            ));
        }
        Ok(())
    }

    /// Check a raw cross-product sum against its centered pair. See [`Self::validate_raw`].
    ///
    /// # Errors
    /// Rejects malformed counts and nonfinite products as [`ObservableError::InvalidMoments`],
    /// and inconsistent raw reporting state as [`ObservableError::InconsistentMoments`].
    pub fn validate_product(self, product: f64, samples: usize) -> Result<()> {
        self.validate_product_with(product, samples, Resolution::NONE)
    }

    /// [`Self::validate_product`] for a joint population of a histogram with `resolution`,
    /// below which discrepancies are tolerated.
    pub(crate) fn validate_product_with(
        self,
        product: f64,
        samples: usize,
        resolution: Resolution,
    ) -> Result<()> {
        let centered = self.padded(samples)?;
        let centering = (centered.mean_left * samples as f64) * centered.mean_right;
        let expected = centered.co_moment + centering;
        if !product.is_finite() || !expected.is_finite() {
            return Err(ObservableError::InvalidMoments);
        }
        // A subnormal mean is exact only to the lattice, within a spacing per merge, and
        // the centering multiplies that error by `samples` times the other mean.
        let largest_mean = centered.mean_left.abs().max(centered.mean_right.abs());
        let lattice =
            Self::subnormal_roundoff(samples) * (samples as f64).mul_add(largest_mean, 1.0);
        let tolerance = Self::tolerance(
            product,
            expected,
            centered.co_moment.abs().max(centering.abs()),
            samples,
            lattice.max(resolution.square()),
        );
        if !Self::agrees_within(product, expected, tolerance) {
            return Err(centered.mismatch(
                samples,
                MomentCheck::Product,
                product,
                expected,
                tolerance,
            ));
        }
        Ok(())
    }

    pub(crate) fn validate_marginals(
        self,
        left: Self,
        right: Self,
        samples: usize,
        resolution: Resolution,
    ) -> Result<()> {
        let pair = self.population(left, right, samples, resolution)?;
        let left = left.padded(samples)?;
        let right = right.padded(samples)?;
        if left.co_moment < 0.0 || right.co_moment < 0.0 {
            return Err(ObservableError::InvalidMoments);
        }
        let scale_left = (left.co_moment / samples.max(1) as f64).sqrt();
        let scale_right = (right.co_moment / samples.max(1) as f64).sqrt();
        let bound = left.spread_upper_bound(resolution).sqrt()
            * right.spread_upper_bound(resolution).sqrt();
        let tolerance = 128.0 * f64::EPSILON * samples.max(1) as f64 * bound;
        for (actual, expected, scale) in [
            (pair.mean_left, left.mean_left, scale_left),
            (pair.mean_right, right.mean_left, scale_right),
        ] {
            let mean_tolerance =
                Self::tolerance(actual, expected, scale, samples, resolution.mean(samples));
            if !Self::agrees_within(actual, expected, mean_tolerance) {
                return Err(pair.mismatch(
                    samples,
                    MomentCheck::MarginalMean,
                    actual,
                    expected,
                    mean_tolerance,
                ));
            }
        }
        if pair.co_moment.abs() > bound + tolerance {
            return Err(pair.mismatch(
                samples,
                MomentCheck::MarginalBound,
                pair.co_moment.abs(),
                bound,
                tolerance,
            ));
        }
        Ok(())
    }

    /// Validation-only upper bound on the spread of this padded population, whose
    /// squared deviations can have underflowed whether or not some spread remains; see
    /// [`Self::square_bound`]. The spread of draws below `resolution` is unresolved.
    /// The reported scalar variance remains unchanged. A mean whose representable
    /// spacing has a nonzero square distinguishes a resolved constant, which loses
    /// nothing, from a potentially underflowed fluctuating population.
    pub(crate) fn spread_upper_bound(self, resolution: Resolution) -> f64 {
        let spread = if self.is_resolved_constant() {
            self.co_moment
        } else {
            Self::square_bound(self.co_moment, self.count)
        };
        spread + resolution.square()
    }

    fn is_resolved_constant(self) -> bool {
        let magnitude = self.mean_left.abs();
        let spacing = magnitude.next_up() - magnitude;
        self.co_moment == 0.0 && spacing * spacing > 2.0 * f64::from_bits(1)
    }

    /// Check the linear mean identity and the triangle bounds on centered spread.
    /// Magnitude/RMS bounds allow floating-point summation under cancellation;
    /// they validate compatibility without changing the reported variance.
    pub(crate) fn validate_sum(
        self,
        parts: impl Iterator<Item = Self>,
        samples: usize,
        resolution: Resolution,
    ) -> Result<()> {
        let total = self.padded(samples)?;
        let mut expected = 0.0;
        let mut scale = 0.0;
        let mut components = 0usize;
        let mut sum_spreads = 0.0;
        let mut largest_spread = 0.0_f64;
        let mut varying = false;
        for part in parts {
            let part = part.padded(samples)?;
            if part.co_moment < 0.0 {
                return Err(ObservableError::InvalidMoments);
            }
            let spread = part.spread_upper_bound(resolution).sqrt();
            expected += part.mean_left;
            scale += part.mean_left.abs() + spread / (samples.max(1) as f64).sqrt();
            sum_spreads += spread;
            largest_spread = largest_spread.max(part.co_moment.sqrt());
            varying |= part.co_moment > 0.0;
            components += 1;
        }
        let tolerance = (64.0 * f64::EPSILON * (samples as f64 + components as f64))
            .mul_add(scale, resolution.mean(samples));
        if !expected.is_finite() || !scale.is_finite() {
            return Err(ObservableError::InvalidMoments);
        }
        if (total.mean_left - expected).abs() > tolerance {
            return Err(total.mismatch(
                samples,
                MomentCheck::PartMean,
                total.mean_left,
                expected,
                tolerance,
            ));
        }
        if total.co_moment < 0.0 || !sum_spreads.is_finite() {
            return Err(ObservableError::InvalidMoments);
        }
        let total_spread = total.co_moment.sqrt();
        let arithmetic_scale = if varying {
            sum_spreads + (samples as f64).sqrt() * scale
        } else {
            sum_spreads
        };
        let spread_tolerance =
            64.0 * f64::EPSILON * (samples as f64 + components as f64) * arithmetic_scale
                + f64::from_bits(1).sqrt() * (components as f64 + 1.0)
                + resolution.sum();
        let minimum_spread = (largest_spread - (sum_spreads - largest_spread)).max(0.0);
        for (violated, bound) in [
            (total_spread > sum_spreads + spread_tolerance, sum_spreads),
            (
                total_spread + spread_tolerance < minimum_spread,
                minimum_spread,
            ),
        ] {
            if violated {
                return Err(total.mismatch(
                    samples,
                    MomentCheck::PartSpread,
                    total_spread,
                    bound,
                    spread_tolerance,
                ));
            }
        }
        Ok(())
    }

    /// Complete a conditional joint population using both full marginals. All
    /// nonzero sample products are represented in the joint subset; the omitted
    /// complement has zero raw product. Its centered product is consequently
    /// determined by its two inverse-weighted means, without subtracting large
    /// raw moments. Between-group and within-group variance budgets validate
    /// this decomposition. Ambiguous cancellation is reported, not set to zero.
    pub(crate) fn population(
        self,
        left: Self,
        right: Self,
        samples: usize,
        resolution: Resolution,
    ) -> Result<Self> {
        self.validate()?;
        let left = left.padded(samples)?;
        let right = right.padded(samples)?;
        let remaining = samples
            .checked_sub(self.count)
            .ok_or(ObservableError::InvalidCount)?;
        let left_available = self.subset_spread(left, self.mean_left, samples, resolution)?;
        let right_available = self.subset_spread(right, self.mean_right, samples, resolution)?;
        let bound = left_available.sqrt() * right_available.sqrt();
        let tolerance = 128.0 * f64::EPSILON * samples.max(1) as f64 * bound;
        if self.co_moment.abs() > bound + tolerance {
            return Err(ObservableError::InvalidMoments);
        }
        if remaining == 0 {
            let floor = resolution.mean(samples);
            let agrees_with = |joint_mean: f64, marginal: Self| {
                let spread = marginal.spread_upper_bound(resolution);
                let scale = (spread / samples.max(1) as f64).sqrt();
                Self::agrees(joint_mean, marginal.mean_left, scale, samples, floor)
            };
            if !agrees_with(self.mean_left, left) || !agrees_with(self.mean_right, right) {
                return Err(ObservableError::InvalidMoments);
            }
            return Ok(Self {
                mean_left: left.mean_left,
                mean_right: right.mean_left,
                ..self
            });
        }
        let ratio = self.count as f64 / remaining as f64;
        let mut mean_left = (left.mean_left - self.mean_left).mul_add(ratio, left.mean_left);
        let mut mean_right = (right.mean_left - self.mean_right).mul_add(ratio, right.mean_left);
        // Reconstruction error of a complement mean, given an upper bound on its spread.
        let mean_error = |marginal: Self, joint_mean: f64, spread: f64| {
            64.0 * f64::EPSILON
                * (1.0 + ratio)
                * (marginal.mean_left.abs()
                    + joint_mean.abs()
                    + spread.sqrt() / (samples.max(1) as f64).sqrt())
        };
        let error_left = mean_error(left, self.mean_left, left.spread_upper_bound(resolution));
        let error_right = mean_error(right, self.mean_right, right.spread_upper_bound(resolution));
        if left.is_resolved_constant() || right.is_resolved_constant() {
            if (left.is_resolved_constant()
                && left.mean_left != 0.0
                && mean_right.abs() > error_right)
                || (right.is_resolved_constant()
                    && right.mean_left != 0.0
                    && mean_left.abs() > error_left)
            {
                return Err(ObservableError::InvalidMoments);
            }
            return Self::from_parts(samples, left.mean_left, right.mean_left, 0.0);
        }
        let mut ambiguous_singleton = false;
        if remaining == 1 {
            match (mean_left.abs() > error_left, mean_right.abs() > error_right) {
                (true, true) => return Err(ObservableError::InvalidMoments),
                (true, false) => mean_right = 0.0,
                (false, true) => mean_left = 0.0,
                (false, false) => ambiguous_singleton = mean_left != 0.0 || mean_right != 0.0,
            }
        }
        let remainder_cross = -(mean_left * remaining as f64) * mean_right;
        if self.co_moment.abs() + remainder_cross.abs() > bound + tolerance {
            return Err(ObservableError::InvalidMoments);
        }
        let correction = ((mean_left - self.mean_left) * (remaining as f64 / samples as f64))
            * ((mean_right - self.mean_right) * self.count as f64);
        let co_moment = self.co_moment + remainder_cross + correction;
        if ambiguous_singleton {
            // Only the represented spreads enter: the allowances of `spread_upper_bound`
            // mark draws below about 2.2e-162 or below the histogram resolution, whose
            // effect on the covariance is underflow rather than resolvable ambiguity.
            let error_left = mean_error(left, self.mean_left, left.co_moment);
            let error_right = mean_error(right, self.mean_right, right.co_moment);
            let uncertainty = remaining as f64
                * (mean_left.abs() * error_right
                    + mean_right.abs() * error_left
                    + error_left * error_right)
                + (remaining as f64 * (self.count as f64 / samples as f64))
                    * ((mean_left - self.mean_left).abs() * error_right
                        + (mean_right - self.mean_right).abs() * error_left
                        + error_left * error_right);
            // An ambiguity within the subnormal lattice, including one whose products
            // underflowed to zero, or below the histogram resolution, cannot move the
            // covariance beyond the floor of the product check, so it does not require
            // a rebuild.
            let irrelevant = Self::subnormal_roundoff(samples).max(resolution.square());
            if co_moment.abs() <= uncertainty && uncertainty > irrelevant {
                return Err(ObservableError::RebuildRequired);
            }
        }
        Self::from_parts(samples, left.mean_left, right.mean_left, co_moment)
    }

    /// Upper bound on the spread available within the joint/complement partition
    /// after removing its between-group spread. Mean-reconstruction roundoff is
    /// propagated into this validation bound, never into stored moments.
    fn subset_spread(
        self,
        marginal: Self,
        joint_mean: f64,
        samples: usize,
        resolution: Resolution,
    ) -> Result<f64> {
        if marginal.co_moment < 0.0 {
            return Err(ObservableError::InvalidMoments);
        }
        let remaining = samples
            .checked_sub(self.count)
            .ok_or(ObservableError::InvalidCount)?;
        let spread = marginal.spread_upper_bound(resolution);
        if remaining == 0 || self.count == 0 {
            return Ok(spread);
        }
        let difference = joint_mean - marginal.mean_left;
        let between =
            (difference * self.count as f64) * (difference * (samples as f64 / remaining as f64));
        let mean_error = 64.0 * f64::EPSILON * (joint_mean.abs() + marginal.mean_left.abs());
        let tolerance =
            128.0 * f64::EPSILON * samples.max(1) as f64 * marginal.co_moment.max(between)
                + (self.count as f64 * (samples as f64 / remaining as f64))
                    * (2.0 * difference.abs() * mean_error + mean_error * mean_error);
        // The between-group spread is computed from means, which survive where the
        // squared deviations of the marginal underflowed: compare it with the bound.
        if !between.is_finite() || between > spread + tolerance {
            return Err(ObservableError::InvalidMoments);
        }
        Ok((spread - between).max(0.0) + tolerance)
    }

    /// Variance of the estimated scalar mean, including implicit zero draws.
    /// See the type example.
    ///
    /// # Errors
    /// Rejects fewer than two draws, paired non-scalar moments or invalid spread.
    pub fn variance(self, samples: usize) -> Result<f64> {
        let centered = self.padded(samples)?;
        if centered.mean_left != centered.mean_right || centered.co_moment < 0.0 {
            return Err(ObservableError::InvalidMoments);
        }
        centered.covariance(samples)
    }

    /// Covariance of the estimated paired means. See the type example and [`Self::from_pair`].
    ///
    /// # Errors
    /// Rejects fewer than two draws and invalid centered state.
    pub fn covariance(self, samples: usize) -> Result<f64> {
        if samples < 2 {
            return Err(ObservableError::InsufficientSamples { samples });
        }
        let centered = self.padded(samples)?;
        Ok((centered.co_moment / samples as f64) / (samples - 1) as f64)
    }
}

/// Centered spread of a bin total implied by its covariance matrix,
/// `Σᵢ Cᵢᵢ + 2 Σᵢ<ⱼ Cᵢⱼ`, when every relevant pair is recorded. A pair enters
/// through its raw product `Cᵢⱼ + N μᵢ μⱼ`, so a pair without joint support
/// contributes nothing and the centering `N Σᵢ<ⱼ μᵢ μⱼ` is applied once from the
/// marginal means. Unlike the triangle bounds of [`CenteredMoment::validate_sum`],
/// this identity detects a total that contradicts its recorded covariances.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct CovarianceMatrixSum {
    samples: usize,
    diagonal: f64,
    products: f64,
    mean_sum: f64,
    mean_pairs: f64,
    absolute_mean_sum: f64,
    magnitude: f64,
    terms: usize,
}

impl CovarianceMatrixSum {
    pub(crate) fn new(samples: usize) -> Self {
        Self {
            samples,
            ..Self::default()
        }
    }

    /// Add a complete marginal population, padded with its implicit zero draws.
    ///
    /// # Errors
    /// Rejects a marginal population larger than the sample count.
    pub(crate) fn add_marginal(&mut self, marginal: CenteredMoment) -> Result<()> {
        let marginal = marginal.padded(self.samples)?;
        self.mean_pairs += marginal.mean_left * self.mean_sum;
        self.mean_sum += marginal.mean_left;
        self.absolute_mean_sum += marginal.mean_left.abs();
        self.diagonal += marginal.co_moment;
        self.magnitude += marginal.co_moment.abs();
        self.terms += 1;
        Ok(())
    }

    /// Add the jointly nonzero subset of one recorded off-diagonal pair.
    pub(crate) fn add_pair(&mut self, joint: CenteredMoment) {
        let centering = (joint.mean_left * joint.count as f64) * joint.mean_right;
        self.products += joint.co_moment + centering;
        self.magnitude += 2.0 * (joint.co_moment.abs() + centering.abs());
        self.terms += 1;
    }

    /// Compare the recorded total with the matrix sum, allowing accumulated rounding
    /// of every term, of the per-draw totals, and of subnormal products, and the
    /// unresolved spread below `resolution` of every term and of the total.
    ///
    /// # Errors
    /// Rejects a malformed total or one contradicting the recorded covariance matrix.
    pub(crate) fn validate_total(
        self,
        total: CenteredMoment,
        resolution: Resolution,
    ) -> Result<()> {
        let total = total.padded(self.samples)?;
        let samples = self.samples as f64;
        let expected = 2.0f64.mul_add(
            samples.mul_add(-self.mean_pairs, self.products),
            self.diagonal,
        );
        let scale = self.magnitude
            + total.co_moment.abs()
            + (samples * self.absolute_mean_sum) * self.absolute_mean_sum;
        let tolerance = 64.0 * f64::EPSILON * (samples + self.terms as f64) * scale
            + CenteredMoment::subnormal_roundoff(self.samples.saturating_mul(self.terms + 1))
            + (self.terms as f64 + 1.0) * resolution.square();
        if !expected.is_finite() {
            return Err(ObservableError::InvalidMoments);
        }
        if (total.co_moment - expected).abs() > tolerance {
            return Err(total.mismatch(
                self.samples,
                MomentCheck::CovarianceSum,
                total.co_moment,
                expected,
                tolerance,
            ));
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub(crate) struct Moment {
    sum: f64,
    pending: f64,
    pub(crate) centered: CenteredMoment,
}

impl Moment {
    pub(crate) fn with_centered(sum: f64, centered: CenteredMoment) -> Self {
        Self {
            sum,
            pending: 0.0,
            centered,
        }
    }

    pub(crate) fn total(self) -> f64 {
        self.sum + self.pending
    }

    pub(crate) fn first_sum(self) -> f64 {
        self.centered.mean_left() * self.centered.count() as f64
    }

    pub(crate) fn merged_joint(self, other: Self) -> Result<Self> {
        let total = self.total() + other.total();
        if !total.is_finite() {
            return Err(ObservableError::InvalidMoments);
        }
        Ok(Self::with_centered(
            total,
            self.centered.merged(other.centered)?,
        ))
    }

    pub(crate) fn removed_joint(self, other: Self) -> Result<Self> {
        let total = self.total() - other.total();
        if !total.is_finite() {
            return Err(ObservableError::InvalidMoments);
        }
        Ok(Self::with_centered(
            total,
            self.centered.removed(other.centered)?,
        ))
    }

    pub(crate) fn merged(
        self,
        other: Self,
        left_samples: usize,
        right_samples: usize,
    ) -> Result<Self> {
        let total = self.total() + other.total();
        if !total.is_finite() {
            return Err(ObservableError::InvalidMoments);
        }
        Ok(Self::with_centered(
            total,
            self.centered
                .padded(left_samples)?
                .merged(other.centered.padded(right_samples)?)?,
        ))
    }

    fn commit(&mut self) {
        self.sum += self.pending;
        self.pending = 0.0;
    }

    /// Scale this moment of `samples` draws; see [`CenteredMoment::rederived_second_moment`].
    fn rescale(&mut self, factor: f64, samples: usize) -> Result<()> {
        if let Some(total) = self
            .centered
            .rederived_second_moment(self.total(), factor, samples)?
        {
            self.sum = total;
            self.pending = 0.0;
        } else {
            self.sum = (self.sum * factor) * factor;
            self.pending = (self.pending * factor) * factor;
        }
        self.centered = self.centered.padded_rescaled(factor, samples)?;
        Ok(())
    }

    fn try_rescaled(mut self, factor: f64, samples: usize) -> Result<Self> {
        if !factor.is_finite() {
            return Err(ObservableError::InvalidMoments);
        }
        self.rescale(factor, samples)?;
        if !self.sum.is_finite() || !self.pending.is_finite() || !self.total().is_finite() {
            return Err(ObservableError::InvalidMoments);
        }
        self.centered.validate()?;
        Ok(self)
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub(crate) struct AggregateMoment {
    pub(crate) start: usize,
    pub(crate) end: usize,
    pub(crate) moment: Moment,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub(crate) struct HistogramCorrelations {
    pub(crate) original_bin_count: usize,
    #[serde(
        serialize_with = "CovarianceMode::serialize_checkpoint",
        deserialize_with = "CovarianceMode::deserialize_checkpoint"
    )]
    pub(crate) mode: CovarianceMode,
    #[serde(
        serialize_with = "HistogramEstimator::serialize_checkpoint",
        deserialize_with = "HistogramEstimator::deserialize_raw_checkpoint"
    )]
    pub(crate) estimator: HistogramEstimator,
    pub(crate) rebinned: bool,
    pub(crate) rows: Vec<Vec<Moment>>,
    pub(crate) aggregates: Vec<AggregateMoment>,
    pub(crate) in_range_total: Moment,
    pub(crate) including_flows_total: Moment,
}

impl HistogramCorrelations {
    pub(crate) fn validate_storage(bins: usize, mode: CovarianceMode) -> Result<()> {
        let invalid =
            || ObservableError::InvalidDefinition("covariance storage is not addressable".into());
        if bins == 0 {
            return Err(invalid());
        }
        let rows = bins.checked_add(2).ok_or_else(invalid)?;
        Layout::array::<Vec<Moment>>(rows).map_err(|_| invalid())?;
        let pairs = match mode {
            CovarianceMode::Full => rows as u128 * (rows - 1) as u128 / 2,
            CovarianceMode::Banded { max_bin_distance } => {
                let width = max_bin_distance.min(bins - 1) as u128;
                bins as u128 * width - width * (width + 1) / 2
            }
            _ => 0,
        };
        Layout::array::<Moment>(usize::try_from(pairs).map_err(|_| invalid())?)
            .map_err(|_| invalid())?;
        if mode == CovarianceMode::Dyadic {
            let count = bins.checked_next_power_of_two().ok_or_else(invalid)? - 1;
            Layout::array::<AggregateMoment>(count).map_err(|_| invalid())?;
        }
        Ok(())
    }
    pub(crate) fn validate_original_layout(&self, bins: usize) -> Result<()> {
        let valid_rows = self.original_bin_count == bins
            && bins.checked_add(2) == Some(self.rows.len())
            && self.rows.iter().enumerate().all(|(index, row)| {
                let expected = match self.mode {
                    CovarianceMode::Full => bins + 1 - index,
                    CovarianceMode::Banded { max_bin_distance } if index < bins => {
                        max_bin_distance.min(bins - index - 1)
                    }
                    _ => 0,
                };
                row.len() == expected
            });
        let leaves = if self.mode == CovarianceMode::Dyadic {
            bins.checked_next_power_of_two()
        } else {
            Some(1)
        };
        let valid_aggregates = leaves.and_then(|count| count.checked_sub(1))
            == Some(self.aggregates.len())
            && self
                .aggregates
                .iter()
                .enumerate()
                .all(|(index, aggregate)| {
                    let node = index + 1;
                    let level_start = 1usize << node.ilog2();
                    let width = (self.aggregates.len() + 1) / level_start;
                    let start = ((node - level_start) * width).min(bins);
                    aggregate.start == start
                        && aggregate.end == start.saturating_add(width).min(bins)
                });
        if !valid_rows || !valid_aggregates {
            return Err(ObservableError::IncompatibleState(
                "invalid covariance storage layout".into(),
            ));
        }
        Ok(())
    }

    pub(crate) fn new(bins: usize, mode: CovarianceMode) -> Self {
        let rows = (0..bins + 2)
            .map(|index| {
                let count = match mode {
                    CovarianceMode::Full => bins + 1 - index,
                    CovarianceMode::Banded { max_bin_distance } if index < bins => {
                        max_bin_distance.min(bins - 1 - index)
                    }
                    _ => 0,
                };
                vec![Moment::default(); count]
            })
            .collect();
        let mut aggregates = Vec::new();
        if mode == CovarianceMode::Dyadic && bins > 1 {
            let leaves = bins.next_power_of_two();
            for node in 1..leaves {
                let level_start = 1usize << node.ilog2();
                let width = leaves / level_start;
                let start = ((node - level_start) * width).min(bins);
                aggregates.push(AggregateMoment {
                    start,
                    end: start.saturating_add(width).min(bins),
                    moment: Moment::default(),
                });
            }
        }
        Self {
            original_bin_count: bins,
            mode,
            rows,
            aggregates,
            ..Self::default()
        }
    }

    /// Validation floor of this histogram over `samples` draws, from its per-draw totals.
    pub(crate) fn resolution(&self, samples: usize) -> Resolution {
        Resolution::of_total(self.including_flows_total.centered, samples)
    }

    pub(crate) fn cross_product(&self, left: usize, right: usize) -> Option<f64> {
        let (left, right) = (left.min(right), left.max(right));
        self.rows
            .get(left)?
            .get(right.checked_sub(left + 1)?)
            .map(|moment| moment.total())
    }

    pub(crate) fn cross_centered(
        &self,
        left: usize,
        right: usize,
        left_centered: CenteredMoment,
        right_centered: CenteredMoment,
        samples: usize,
    ) -> Option<Result<f64>> {
        let (left, right, left_centered, right_centered) = if left < right {
            (left, right, left_centered, right_centered)
        } else {
            (right, left, right_centered, left_centered)
        };
        self.rows
            .get(left)?
            .get(right.checked_sub(left + 1)?)
            .map(|moment| {
                Ok(moment
                    .centered
                    .population(
                        left_centered,
                        right_centered,
                        samples,
                        self.resolution(samples),
                    )?
                    .co_moment())
            })
    }

    pub(crate) fn inferred_cross_centered(
        &self,
        left: usize,
        right: usize,
        left_centered: CenteredMoment,
        right_centered: CenteredMoment,
        samples: usize,
    ) -> Option<Result<f64>> {
        if let Some(value) =
            self.cross_centered(left, right, left_centered, right_centered, samples)
        {
            return Some(value);
        }
        let (start, end) = (left.min(right), left.max(right) + 1);
        if end != start + 2 || end + 2 > self.rows.len() {
            return None;
        }
        let combined = if start == 0 && end + 2 == self.rows.len() {
            self.in_range_total.centered
        } else {
            self.aggregates
                .iter()
                .find(|node| node.start == start && node.end == end)?
                .moment
                .centered
        };
        Some(combined.padded(samples).and_then(|moment| {
            Ok(0.5
                * (moment.co_moment()
                    - left_centered.padded(samples)?.co_moment()
                    - right_centered.padded(samples)?.co_moment()))
        }))
    }

    pub(crate) fn range_centered(
        &self,
        range: Range<usize>,
        diagonals: &[CenteredMoment],
        coverage: &RebinningDescriptor,
        samples: usize,
    ) -> Result<f64> {
        coverage.check_statistical_range(range.clone())?;
        if range.len() == 1 {
            return Ok(diagonals[range.start].padded(samples)?.co_moment());
        }
        if range.start == 0 && range.end + 2 == self.rows.len() {
            return Ok(self.in_range_total.centered.padded(samples)?.co_moment());
        }
        if let Some(aggregate) = self
            .aggregates
            .iter()
            .find(|node| node.start == range.start && node.end == range.end)
        {
            return Ok(aggregate.moment.centered.padded(samples)?.co_moment());
        }
        let mut centered = diagonals[range.clone()]
            .iter()
            .try_fold(0.0, |sum, diagonal| {
                Ok::<_, ObservableError>(sum + diagonal.padded(samples)?.co_moment())
            })?;
        for left in range.clone() {
            for right in left + 1..range.end {
                centered += 2.0
                    * self
                        .cross_centered(left, right, diagonals[left], diagonals[right], samples)
                        .ok_or(ObservableError::MissingCovariance { left, right })??;
            }
        }
        Ok(centered)
    }

    pub(crate) fn rebin(
        &self,
        boundaries: &[usize],
        old_marginals: &[CenteredMoment],
        means: &[f64],
        samples: usize,
    ) -> Result<Self> {
        let old_bins = self.rows.len() - 2;
        let new_bins = boundaries.len() - 1;
        let ranges = boundaries
            .windows(2)
            .map(|ends| ends[0]..ends[1])
            .chain([old_bins..old_bins + 1, old_bins + 1..old_bins + 2])
            .collect::<Vec<_>>();
        let rows = ranges
            .iter()
            .enumerate()
            .map(|(left_index, left)| {
                ranges
                    .iter()
                    .enumerate()
                    .skip(left_index + 1)
                    .map_while(|(right_index, right)| {
                        let mut centered = 0.0;
                        for left_bin in left.clone() {
                            for right_bin in right.clone() {
                                match self.cross_centered(
                                    left_bin,
                                    right_bin,
                                    old_marginals[left_bin],
                                    old_marginals[right_bin],
                                    samples,
                                )? {
                                    Ok(value) => centered += value,
                                    Err(error) => return Some(Err(error)),
                                }
                            }
                        }
                        let mean_left = means[left_index];
                        let mean_right = means[right_index];
                        let total = centered + (mean_left * samples as f64) * mean_right;
                        Some(
                            CenteredMoment::from_parts(samples, mean_left, mean_right, centered)
                                .map(|centered| Moment::with_centered(total, centered)),
                        )
                    })
                    .collect::<Result<Vec<_>>>()
            })
            .collect::<Result<Vec<_>>>()?;
        let aggregates = self
            .aggregates
            .iter()
            .filter_map(|node| {
                let start = boundaries.binary_search(&node.start).ok()?;
                let end = boundaries.binary_search(&node.end).ok()?;
                (end > start + 1).then_some(AggregateMoment {
                    start,
                    end,
                    moment: node.moment,
                })
            })
            .collect();
        debug_assert_eq!(ranges.len(), new_bins + 2);
        Ok(Self {
            original_bin_count: self.original_bin_count,
            mode: self.mode,
            estimator: self.estimator,
            rebinned: true,
            rows,
            aggregates,
            in_range_total: self.in_range_total,
            including_flows_total: self.including_flows_total,
        })
    }

    pub(crate) fn compatible(&self, other: &Self) -> bool {
        self.original_bin_count == other.original_bin_count
            && self.mode == other.mode
            && self.estimator.same_definition(other.estimator)
            && self.rebinned == other.rebinned
            && self.rows.len() == other.rows.len()
            && self
                .rows
                .iter()
                .zip(&other.rows)
                .all(|(left, right)| left.len() == right.len())
            && self.aggregates.len() == other.aggregates.len()
            && self
                .aggregates
                .iter()
                .zip(&other.aggregates)
                .all(|(left, right)| left.start == right.start && left.end == right.end)
    }

    fn moments_mut(&mut self) -> impl Iterator<Item = &mut Moment> {
        self.rows
            .iter_mut()
            .flatten()
            .chain(self.aggregates.iter_mut().map(|node| &mut node.moment))
            .chain([&mut self.in_range_total, &mut self.including_flows_total])
    }

    pub(crate) fn commit(&mut self) {
        self.moments_mut().for_each(Moment::commit);
    }

    pub(crate) fn snapshot(&self, samples: usize) -> Self {
        let mut snapshot = self.clone();
        snapshot.commit();
        for moment in snapshot
            .aggregates
            .iter_mut()
            .map(|node| &mut node.moment)
            .chain([
                &mut snapshot.in_range_total,
                &mut snapshot.including_flows_total,
            ])
        {
            moment.centered = moment
                .centered
                .padded(samples)
                .expect("validated scalar population count");
        }
        snapshot
    }

    pub(crate) fn clear(&mut self) {
        self.moments_mut()
            .for_each(|moment| *moment = Moment::default());
    }

    pub(crate) fn merge(
        &mut self,
        other: &Self,
        left_samples: usize,
        right_samples: usize,
    ) -> Result<()> {
        for (left, right) in self
            .rows
            .iter_mut()
            .flatten()
            .zip(other.rows.iter().flatten())
        {
            *left = left.merged_joint(*right)?;
        }
        let other_moments = other
            .aggregates
            .iter()
            .map(|node| &node.moment)
            .chain([&other.in_range_total, &other.including_flows_total]);
        let moments = self
            .aggregates
            .iter_mut()
            .map(|node| &mut node.moment)
            .chain([&mut self.in_range_total, &mut self.including_flows_total]);
        for (left, right) in moments.zip(other_moments) {
            *left = left.merged(*right, left_samples, right_samples)?;
        }
        Ok(())
    }

    /// Scale all moments of `samples` draws after [`Self::validate_rescale`] accepted them.
    pub(crate) fn rescale(&mut self, factor: f64, samples: usize) {
        for moment in self.rows.iter_mut().flatten() {
            let count = moment.centered.count();
            moment
                .rescale(factor, count)
                .expect("rescale preflight validates joint counts");
            if factor == 0.0 {
                moment.centered = CenteredMoment::default();
            }
        }
        for moment in self
            .aggregates
            .iter_mut()
            .map(|node| &mut node.moment)
            .chain([&mut self.in_range_total, &mut self.including_flows_total])
        {
            moment
                .rescale(factor, samples)
                .expect("rescale preflight validates scalar population counts");
        }
    }

    /// Check that scaling all moments of `samples` draws by `factor` keeps them valid, with
    /// each joint row checked against its scaled bins, whose moments `marginal` returns by
    /// canonical index. Spread that underflowed before an expanding factor can leave a row
    /// that its scaled bins no longer support; see [`Resolution`] for when that matters.
    pub(crate) fn validate_rescale(
        &self,
        factor: f64,
        samples: usize,
        marginal: impl Fn(usize) -> CenteredMoment,
    ) -> Result<()> {
        if !factor.is_finite() {
            return Err(ObservableError::InvalidMoments);
        }
        let resolution = self.resolution(samples).rescaled(factor);
        let scaled_marginal = |index| marginal(index).padded_rescaled(factor, samples);
        for (left, row) in self.rows.iter().enumerate() {
            for (offset, moment) in row.iter().enumerate() {
                let right = left + offset + 1;
                let scaled = moment.try_rescaled(factor, moment.centered.count())?;
                scaled
                    .centered
                    .validate_product_with(scaled.total(), scaled.centered.count(), resolution)
                    .and_then(|()| {
                        scaled.centered.validate_marginals(
                            scaled_marginal(left)?,
                            scaled_marginal(right)?,
                            samples,
                            resolution,
                        )
                    })
                    .map_err(|error| error.at(MomentLocation::BinPair { left, right }))?;
            }
        }
        for moment in self
            .aggregates
            .iter()
            .map(|node| node.moment)
            .chain([self.in_range_total, self.including_flows_total])
        {
            let scaled = moment.try_rescaled(factor, samples)?;
            scaled.centered.validate_raw_with(
                scaled.first_sum(),
                scaled.total(),
                samples,
                resolution,
            )?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::{CenteredMoment, HistogramEstimator, Resolution};
    use crate::{FloatEnvironment, MomentCheck, MomentLocation, ObservableError};
    use bincode::{config, serde as bincode_serde};
    use serde::{Deserialize, Serialize};

    #[test]
    fn subnormal_bin_square_survives_zero_padding() {
        for weight in [2.0462967423353958e-160_f64, -8.066829013360955e-157] {
            let moments = CenteredMoment::from_value(weight).padded(16).unwrap();
            let square = weight * weight;
            assert!(square.is_subnormal());
            moments.validate_raw(weight, square, 16).unwrap();
            for inconsistent in [
                f64::from_bits(square.to_bits() - 128),
                f64::from_bits(square.to_bits() + 128),
            ] {
                assert!(matches!(
                    moments.validate_raw(weight, inconsistent, 16),
                    Err(ObservableError::InconsistentMoments(_))
                ));
            }
            assert!(matches!(
                moments.validate_raw(weight * 1.01, square, 16),
                Err(ObservableError::InconsistentMoments(_))
            ));
            assert!(matches!(
                moments.validate_raw(weight, square, 15),
                Err(ObservableError::InvalidCount)
            ));
        }
    }

    #[test]
    fn subnormal_bin_sum_survives_zero_padding() {
        // GammaBoard instance 5, run 8 batch 7538249847565722626: one entry of a subnormal
        // weight in 2824 samples. Its padded mean holds about 31 bits, so mean * samples
        // misses the raw sum by 442 subnormal spacings.
        let weight = -3.0348152704287e-311_f64;
        assert!(weight.is_subnormal() && weight * weight == 0.0);
        let moments = CenteredMoment::from_value(weight);
        moments.validate_raw(weight, 0.0, 2824).unwrap();
        // Draws whose squares underflowed are unresolved below about 2.2e-162, so the sum
        // allowance is about 3e-176 · 2824² ≈ 2.5e-169. A larger discrepancy is reported.
        let Err(ObservableError::InconsistentMoments(mismatch)) =
            moments.validate_raw(weight + 1e-168, 0.0, 2824)
        else {
            panic!("a discrepancy above the unresolved allowance must be reported");
        };
        assert_eq!(mismatch.check, MomentCheck::Sum);
        assert!(mismatch.tolerance > 2e-169 && mismatch.tolerance < 3e-169);
        // A resolved square restores relative resolution: a 1% discrepancy is reported.
        let resolved = 1e-150;
        assert!(matches!(
            CenteredMoment::from_value(resolved).validate_raw(
                resolved * 1.01,
                resolved * resolved,
                2824
            ),
            Err(ObservableError::InconsistentMoments(_))
        ));
        // Every lone subnormal weight validates, whatever its padding rounds to.
        for bits in (1_u64..(1 << 52)).step_by((1 << 52) / 4099) {
            let weight = f64::from_bits(bits);
            for samples in [1, 2, 3, 2824, 65_536, 400_000_000] {
                CenteredMoment::from_value(weight)
                    .validate_raw(weight, weight * weight, samples)
                    .unwrap_or_else(|error| panic!("{weight:e} in {samples}: {error}"));
            }
        }
    }

    #[test]
    fn cancelling_draws_with_underflowed_squares_validate() {
        // Normal weights below about 1.5e-162 have squares that underflow to zero. When
        // they nearly cancel, the merge rounds at the scale of the weights, not of their
        // sum, so the cancellation scale must not vanish with the squares.
        for step in 1..=64 {
            let first = 1e-170 * (1.0 + step as f64 / 7.0);
            let second = -first * (1.0 - 1e-12 * step as f64);
            assert_eq!(first * first + second * second, 0.0);
            CenteredMoment::from_value(first)
                .merged(CenteredMoment::from_value(second))
                .unwrap()
                .validate_raw(first + second, 0.0, 2)
                .unwrap_or_else(|error| panic!("{first:e} and {second:e}: {error}"));
        }
    }

    #[test]
    fn removing_every_subnormal_draw_accepts_lattice_roundoff() {
        // The receiver padded the draw in two merges, the removed batch pads it once; for
        // some intermediate counts the padded means differ on the subnormal lattice.
        let weight = -3.0348152704287e-311_f64;
        let samples = 2824;
        let removed = CenteredMoment::from_value(weight).padded(samples).unwrap();
        let mut differing = 0;
        for intermediate in 2..samples {
            let total = CenteredMoment::from_value(weight)
                .padded(intermediate)
                .unwrap()
                .padded(samples)
                .unwrap();
            if total.mean_left() != removed.mean_left() {
                differing += 1;
            }
            assert_eq!(
                total.removed_leaving_zeros(removed).unwrap(),
                CenteredMoment::default(),
                "padded through {intermediate}"
            );
        }
        assert!(differing > 0);
        assert!(matches!(
            removed
                .removed_leaving_zeros(CenteredMoment::from_value(1e-150).padded(samples).unwrap()),
            Err(ObservableError::RebuildRequired)
        ));
    }

    #[test]
    fn subnormal_joint_populations_validate_against_their_marginals() {
        let values = [
            f64::from_bits(0x0000_0123_4567_89ab),
            -f64::from_bits(0x0000_0fed_cba9_8765),
            f64::from_bits(0x0000_0000_0000_0007),
        ];
        // Every draw fills both bins: the joint mean and the marginal means round in a
        // different order, and both are subnormal.
        let joint = values
            .iter()
            .map(|&value| CenteredMoment::from_pair(value, -value))
            .reduce(|left, right| left.merged(right).unwrap())
            .unwrap();
        let marginal = |sign: f64| {
            CenteredMoment::from_value(sign * values[0])
                .merged(
                    CenteredMoment::from_value(sign * values[1])
                        .merged(CenteredMoment::from_value(sign * values[2]))
                        .unwrap(),
                )
                .unwrap()
        };
        joint
            .validate_marginals(marginal(1.0), marginal(-1.0), 3, Resolution::NONE)
            .unwrap();
        // One draw fills both bins, the other neither: the empty draw's reconstructed
        // values sit on the subnormal lattice, and the covariance underflows to zero.
        let odd = f64::from_bits(0x0000_0000_0123_4567);
        for (left, right) in [(odd, odd), (1.0, odd)] {
            CenteredMoment::from_pair(left, right)
                .validate_marginals(
                    CenteredMoment::from_value(left),
                    CenteredMoment::from_value(right),
                    2,
                    Resolution::NONE,
                )
                .unwrap_or_else(|error| panic!("{left:e} and {right:e}: {error}"));
        }
    }

    #[test]
    fn expanding_rescale_rederives_underflowed_second_moments() {
        // A single draw whose square underflowed, scaled until its square is representable.
        let weight = 1e-163;
        let moments = CenteredMoment::from_value(weight);
        assert_eq!(weight * weight, 0.0);
        let square = moments
            .rederived_second_moment(0.0, 1e3, 1)
            .unwrap()
            .unwrap();
        assert_eq!(square, (weight * 1e3) * (weight * 1e3));
        let scaled = moments.rescaled(1e3);
        scaled.validate_raw(weight * 1e3, square, 1).unwrap();
        // Plain scaling would have kept the underflowed zero.
        assert!(scaled.validate_raw(weight * 1e3, 0.0, 1).is_err());
        // Contracting factors and resolved moments are scaled as before.
        assert_eq!(moments.rederived_second_moment(0.0, 0.5, 1).unwrap(), None);
        assert_eq!(
            CenteredMoment::from_value(1.0)
                .rederived_second_moment(1.0, 1e3, 1)
                .unwrap(),
            None
        );
    }

    #[test]
    fn subnormal_cross_products_validate_within_lattice_roundoff() {
        let weight = 2.6e-162;
        let pair = CenteredMoment::from_pair(weight, weight);
        let merged = pair.merged(pair).unwrap();
        merged.validate_product(2.0 * (weight * weight), 2).unwrap();
        assert!(merged.validate_product(6.0 * (weight * weight), 2).is_err());
    }

    /// Deterministic draws in `[scale, 2 scale)`.
    fn draws(count: usize, scale: f64) -> impl Iterator<Item = f64> {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        (0..count).map(move |_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            scale * (1.0 + (state >> 11) as f64 / (1_u64 << 53) as f64)
        })
    }

    #[test]
    fn products_of_normal_and_subnormal_means_allow_the_lattice_error() {
        // Every joint draw pairs 1 with a subnormal: the raw product is their exact sum,
        // while the centering multiplies the lattice-rounded mean by the draw count.
        let count = 1000;
        let mut product = 0.0;
        let mut joint = CenteredMoment::default();
        for value in draws(count, 1e-312) {
            product += value;
            joint = joint.merged(CenteredMoment::from_pair(1.0, value)).unwrap();
        }
        let expected = joint.co_moment() + (joint.mean_left() * count as f64) * joint.mean_right();
        assert!((product - expected).abs() > CenteredMoment::subnormal_roundoff(count));
        joint.validate_product(product, count).unwrap();
        assert!(joint.validate_product(1.5 * product, count).is_err());
    }

    #[test]
    fn subnormal_spreads_bound_their_lattice_losses() {
        // Squared deviations near the subnormal spacing leave a nonzero co-moment that has
        // lost a few spacings, while the between-group spread from the means has not.
        let right = CenteredMoment::from_value(1.0)
            .merged(CenteredMoment::from_value(1.0))
            .unwrap();
        let mut values = draws(4096, 1e-162);
        while let (Some(first), Some(second)) = (values.next(), values.next()) {
            let joint = CenteredMoment::from_pair(first, 1.0)
                .merged(CenteredMoment::from_pair(second, 1.0))
                .unwrap();
            let left = CenteredMoment::from_value(first)
                .merged(CenteredMoment::from_value(second))
                .unwrap();
            joint
                .validate_marginals(left, right, 3, Resolution::NONE)
                .unwrap_or_else(|error| panic!("{first:e} and {second:e}: {error}"));
        }
    }

    #[test]
    fn histogram_resolution_scales_with_its_totals() {
        let total = CenteredMoment::from_value(3.0)
            .merged(CenteredMoment::from_value(-4.0))
            .unwrap();
        let resolution = Resolution::of_total(total, 2);
        // sqrt(9 + 16) = 5, within the documented factor of √2.
        assert!(resolution.sum() >= 5.0 * Resolution::RELATIVE / 2.0_f64.sqrt());
        assert!(resolution.sum() <= 5.0 * Resolution::RELATIVE);
        assert_eq!(resolution.rescaled(-1e3).sum(), resolution.sum() * 1e3);
        assert_eq!(resolution.mean(2), resolution.sum() / 2.0);
        assert_eq!(resolution.square(), resolution.sum() * resolution.sum());
        // Invalid or empty totals yield no floor.
        assert_eq!(Resolution::of_total(total, 1), Resolution::NONE);
        assert_eq!(
            Resolution::of_total(CenteredMoment::default(), 0),
            Resolution::NONE
        );
        // A histogram of draws near 1e-163 has a floor that underflows to zero.
        let tiny = Resolution::of_total(CenteredMoment::from_value(1e-163), 1);
        assert_eq!(tiny.square(), 0.0);
    }

    #[test]
    fn square_roundoff_preserves_scalar_validation_guards() {
        let moments = CenteredMoment::from_value(1.0).padded(16).unwrap();
        moments.validate_raw(1.0, 1.0, 16).unwrap();
        for square in [f64::NAN, f64::INFINITY, -f64::from_bits(1)] {
            assert!(matches!(
                moments.validate_raw(1.0, square, 16),
                Err(ObservableError::InvalidMoments)
            ));
        }
        for sum in [f64::NAN, f64::INFINITY] {
            assert!(matches!(
                moments.validate_raw(sum, 1.0, 16),
                Err(ObservableError::InvalidMoments)
            ));
        }
        for (sum, square) in [(1.0, 1.01), (1.01, 1.0)] {
            assert!(matches!(
                moments.validate_raw(sum, square, 16),
                Err(ObservableError::InconsistentMoments(_))
            ));
        }
        assert!(matches!(
            CenteredMoment::default().validate_raw(0.0, f64::from_bits(1), 0),
            Err(ObservableError::InconsistentMoments(_))
        ));
    }

    #[test]
    fn inconsistent_square_reports_the_compared_numbers() {
        let moments = CenteredMoment::from_value(3.0)
            .merged(CenteredMoment::from_value(5.0))
            .unwrap();
        let centered = moments.padded(4).unwrap();
        let expected = centered.co_moment() + (centered.mean_left() * 4.0) * centered.mean_left();
        let square = expected + 10.0 * (64.0 * f64::EPSILON * 4.0 * expected);
        let Err(ObservableError::InconsistentMoments(mismatch)) =
            moments.validate_raw(8.0, square, 4)
        else {
            panic!("an inconsistent square must report its numbers");
        };
        assert_eq!(mismatch.check, MomentCheck::Square);
        assert_eq!(mismatch.location, MomentLocation::Unknown);
        assert_eq!(mismatch.histogram, None);
        assert_eq!((mismatch.entries, mismatch.samples), (None, 4));
        assert_eq!(
            (mismatch.mean, mismatch.co_moment),
            (2.0, centered.co_moment())
        );
        assert_eq!((mismatch.actual, mismatch.expected), (square, expected));
        assert_eq!(mismatch.tolerance, 64.0 * f64::EPSILON * 4.0 * square);
        assert_eq!(mismatch.float_environment, FloatEnvironment::current());
        // The innermost location, entry count and name are kept.
        let message = ObservableError::InconsistentMoments(mismatch)
            .at(MomentLocation::Bin(3))
            .with_entries(2.0)
            .at(MomentLocation::Overflow)
            .with_entries(7.0)
            .in_histogram("pt")
            .in_histogram("outer")
            .to_string();
        assert!(
            message.starts_with(
                "inconsistent histogram moments: histogram 'pt' bin 3 (2 entries in 4 samples"
            ) && message.contains("raw sum of squares")
                && message.contains("validating thread: "),
            "{message}"
        );
    }

    #[test]
    fn binary_estimator_tags_preserve_legacy_and_reject_retired_smoothing() {
        #[derive(Deserialize, Serialize)]
        struct Checkpoint(
            #[serde(
                serialize_with = "HistogramEstimator::serialize_checkpoint",
                deserialize_with = "HistogramEstimator::deserialize_checkpoint"
            )]
            HistogramEstimator,
        );
        let mut retired = vec![2];
        retired.extend(0.125_f64.to_le_bytes());
        assert!(
            bincode_serde::decode_from_slice::<Checkpoint, _>(&retired, config::standard())
                .is_err()
        );
        for (tag, estimator) in [
            (0, HistogramEstimator::Unmodified),
            (
                1,
                HistogramEstimator::LegacyMisbinning {
                    max_normalized_distance: 0.125,
                },
            ),
            (
                3,
                HistogramEstimator::ClusterMisbinning {
                    max_normalized_distance: 0.125,
                },
            ),
            (4, HistogramEstimator::EdgeRamp { width: 0.125 }),
        ] {
            let bytes =
                bincode_serde::encode_to_vec(Checkpoint(estimator), config::standard()).unwrap();
            assert_eq!(bytes[0], tag);
            let (restored, consumed): (Checkpoint, usize) =
                bincode_serde::decode_from_slice(&bytes, config::standard()).unwrap();
            assert_eq!(consumed, bytes.len());
            assert_eq!(restored.0, estimator);
        }
    }

    #[test]
    fn centered_spread_survives_large_offsets_and_population_merges() {
        let first = CenteredMoment::from_value(1e8);
        let second = CenteredMoment::from_value(1e8 + 1.0);
        let combined = first.merged(second).unwrap();
        assert_eq!(combined.variance(2).unwrap(), 0.25);
        assert_eq!(combined.removed_scalar(first).unwrap(), second);
        assert!(combined.padded(3).unwrap().variance(3).unwrap() > 1e14);
    }

    #[test]
    fn constant_populations_have_exact_zero_centered_spread() {
        let mut combined = CenteredMoment::default();
        let mut raw_sum = 0.0;
        let mut raw_square = 0.0;
        for _ in 0..10_000 {
            combined = combined.merged(CenteredMoment::from_value(0.1)).unwrap();
            raw_sum += 0.1;
            raw_square += 0.1 * 0.1;
        }
        assert_eq!(combined.variance(10_000).unwrap(), 0.0);
        combined.validate_raw(raw_sum, raw_square, 10_000).unwrap();
    }

    #[test]
    fn cross_removal_keeps_negative_covariance_despite_equal_means() {
        let first = CenteredMoment::from_pair(1.0, -1.0);
        let second = CenteredMoment::from_pair(-1.0, 1.0);
        let anticorrelated = first.merged(second).unwrap();
        let independent = CenteredMoment::from_pair(0.0, 0.0);
        let total = anticorrelated.merged(independent).unwrap();
        assert_eq!(total.removed(independent).unwrap(), anticorrelated);
        assert_eq!(anticorrelated.covariance(2).unwrap(), -1.0);
    }

    #[test]
    fn rescaling_preserves_representable_second_moments() {
        assert_eq!(
            CenteredMoment::from_value(0.0).rescaled(1e200).co_moment(),
            0.0
        );
        let centered = CenteredMoment::from_parts(2, 0.0, 0.0, 1e300).unwrap();
        let scaled = centered.rescaled(1e-200);
        assert!((scaled.co_moment() / 1e-100 - 1.0).abs() < 1e-14);
    }

    #[test]
    fn sparse_joint_population_preserves_centered_cancellation() {
        let joint = CenteredMoment::from_pair(1e8, -1e8)
            .merged(CenteredMoment::from_pair(1e8 + 1.0, -1e8 - 1.0))
            .unwrap();
        let left = CenteredMoment::from_value(1e8)
            .merged(CenteredMoment::from_value(1e8 + 1.0))
            .unwrap();
        let right = left.rescaled(-1.0);
        assert_eq!(
            joint
                .population(left, right, 2, Resolution::NONE)
                .unwrap()
                .covariance(2)
                .unwrap(),
            -0.25
        );
        joint
            .validate_marginals(left, right, 3, Resolution::NONE)
            .unwrap();
        let population = joint.population(left, right, 3, Resolution::NONE).unwrap();
        assert!(
            (population.covariance(3).unwrap() / -left.variance(3).unwrap() - 1.0).abs() < 1e-14
        );
        assert!(
            CenteredMoment::from_pair(100.0, 0.0)
                .validate_marginals(
                    CenteredMoment::default(),
                    CenteredMoment::default(),
                    2,
                    Resolution::NONE
                )
                .is_err()
        );
    }

    #[test]
    fn disjoint_nonzero_populations_have_negative_covariance_without_rows() {
        let left = CenteredMoment::from_value(1.0).padded(2).unwrap();
        let right = left;
        let conditional = CenteredMoment::default();
        conditional
            .validate_marginals(left, right, 2, Resolution::NONE)
            .unwrap();
        assert_eq!(
            conditional
                .population(left, right, 2, Resolution::NONE)
                .unwrap()
                .covariance(2)
                .unwrap(),
            -0.25
        );
    }

    #[test]
    fn very_sparse_population_preserves_mean_when_zero_fraction_rounds_to_one() {
        let count = usize::MAX / 2;
        let moments = CenteredMoment::from_value(1.0).padded(count).unwrap();
        assert_eq!(moments.mean_left(), 1.0 / count as f64);
        moments.validate_raw(1.0, 1.0, count).unwrap();
    }

    #[test]
    fn impossible_joint_and_disjoint_covariances_are_rejected() {
        let marginal = CenteredMoment::from_value(-1.0)
            .merged(CenteredMoment::from_value(1.0))
            .unwrap()
            .merged(CenteredMoment::from_value(1.0))
            .unwrap();
        let joint = CenteredMoment::from_pair(-1.0, -1.0)
            .merged(CenteredMoment::from_pair(1.0, 1.0))
            .unwrap();
        assert!(
            joint
                .validate_marginals(marginal, marginal, 3, Resolution::NONE)
                .is_err()
        );
    }

    #[test]
    fn a_constant_marginal_has_exact_zero_covariance_after_sparse_reconstruction() {
        let joint = CenteredMoment::from_pair(0.1, 0.1)
            .merged(CenteredMoment::from_pair(0.1, 0.2))
            .unwrap();
        let left = CenteredMoment::from_value(0.1)
            .merged(CenteredMoment::from_value(0.1))
            .unwrap()
            .merged(CenteredMoment::from_value(0.1))
            .unwrap();
        let right = CenteredMoment::from_value(0.1)
            .merged(CenteredMoment::from_value(0.2))
            .unwrap()
            .padded(3)
            .unwrap();
        joint
            .validate_marginals(left, right, 3, Resolution::NONE)
            .unwrap();
        assert_eq!(
            joint
                .population(left, right, 3, Resolution::NONE)
                .unwrap()
                .covariance(3)
                .unwrap(),
            0.0
        );
    }

    #[test]
    fn removing_all_remaining_draws_accepts_inverse_mean_roundoff() {
        let first = CenteredMoment::from_pair(-2.0, -1.0);
        let second = CenteredMoment::from_pair(4.0, 2.0)
            .merged(CenteredMoment::from_pair(-6.0, -3.0))
            .unwrap();
        let remaining = first.merged(second).unwrap().removed(second).unwrap();
        assert_eq!(remaining.removed(first).unwrap(), CenteredMoment::default());
        assert!(
            remaining
                .removed(CenteredMoment::from_pair(-2.1, -1.0))
                .is_err()
        );
        let fluctuating = CenteredMoment::from_value(1e8)
            .merged(CenteredMoment::from_value(1e8 + 1.0))
            .unwrap();
        let constant = CenteredMoment::from_value(1e8 + 0.5)
            .merged(CenteredMoment::from_value(1e8 + 0.5))
            .unwrap();
        assert!(fluctuating.removed_scalar(constant).is_err());
    }

    #[test]
    fn near_constant_joint_subsets_allow_inverse_mean_roundoff() {
        for count in [3, 10] {
            let joint = CenteredMoment::from_pair(0.1, 0.1)
                .merged(CenteredMoment::from_pair(0.1 + 1e-15, 0.2))
                .unwrap();
            let mut left = CenteredMoment::from_value(0.1)
                .merged(CenteredMoment::from_value(0.1 + 1e-15))
                .unwrap();
            for _ in 2..count {
                left = left.merged(CenteredMoment::from_value(0.1)).unwrap();
            }
            let right = CenteredMoment::from_value(0.1)
                .merged(CenteredMoment::from_value(0.2))
                .unwrap()
                .padded(count)
                .unwrap();
            joint
                .validate_marginals(left, right, count, Resolution::NONE)
                .unwrap();
            assert!(
                joint
                    .population(left, right, count, Resolution::NONE)
                    .unwrap()
                    .covariance(count)
                    .unwrap()
                    .is_finite()
            );
        }
    }

    #[test]
    fn inverse_mean_roundoff_uses_population_scale_when_means_cancel() {
        let mut left = CenteredMoment::default();
        let mut right = CenteredMoment::default();
        let mut joint = CenteredMoment::default();
        for (left_value, right_value) in [(-2.0, 1.0), (1.0, -2.0), (-2.0, 1.0), (1.0, 0.0)] {
            left = left.merged(CenteredMoment::from_value(left_value)).unwrap();
            right = right
                .merged(CenteredMoment::from_value(right_value))
                .unwrap();
            if right_value != 0.0 {
                joint = joint
                    .merged(CenteredMoment::from_pair(left_value, right_value))
                    .unwrap();
            }
        }
        joint
            .validate_marginals(left, right, 4, Resolution::NONE)
            .unwrap();
        assert!(
            (joint
                .population(left, right, 4, Resolution::NONE)
                .unwrap()
                .covariance(4)
                .unwrap()
                + 0.5)
                .abs()
                < 1e-15
        );
    }

    #[test]
    fn dominant_draw_removal_requires_rebuild_instead_of_zero_spread() {
        let dominant = CenteredMoment::from_value(3.0 * 2f64.powi(52));
        let merged = CenteredMoment::from_value(1.0)
            .merged(CenteredMoment::from_value(-1.0))
            .unwrap()
            .merged(dominant)
            .unwrap();
        assert!(matches!(
            merged.removed_scalar(dominant),
            Err(ObservableError::RebuildRequired)
        ));
    }

    #[test]
    fn constant_population_removal_keeps_exact_zero_spread() {
        let value = CenteredMoment::from_value(0.1);
        let merged = value.merged(value).unwrap().merged(value).unwrap();
        let remaining = merged.removed_scalar(value).unwrap();
        assert_eq!(remaining.count(), 2);
        assert_eq!(remaining.mean_left(), 0.1);
        assert_eq!(remaining.co_moment(), 0.0);
    }

    #[test]
    fn total_spread_validation_allows_pointwise_summation_rounding() {
        let constant = CenteredMoment::from_value(1e16)
            .merged(CenteredMoment::from_value(1e16))
            .unwrap();
        let varying = CenteredMoment::from_value(1.0)
            .merged(CenteredMoment::from_value(3.0))
            .unwrap();
        let total = CenteredMoment::from_value(1e16 + 1.0)
            .merged(CenteredMoment::from_value(1e16 + 3.0))
            .unwrap();
        assert!(total.co_moment() > varying.co_moment());
        total
            .validate_sum([constant, varying].into_iter(), 2, Resolution::NONE)
            .unwrap();
    }
}
