//! Sample-level cross moments and fixed, conservative histogram smoothing.
//! Histogram checkpoints retain tagged JSON metadata but use enum discriminants
//! in non-self-describing binary formats. Compiled-definition fingerprints are unchanged.

use crate::{HistogramSnapshotKind, ObservableError, RebinningDescriptor, Result};
use bincode_trait_derive::{Decode, Encode};
use schemars::JsonSchema;
use serde::{Deserialize, Deserializer, Serialize, Serializer};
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

/// Fixed nearest-neighbour diffusion with reflecting boundaries. The coefficient
/// must lie in [0, 1/4]. Flows are untouched and original entry counts are retained.
/// See [`crate::HistogramAccumulatorState::configure_statistics`] for usage.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, Encode, Decode, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct LocalSmoothing {
    pub lambda: f64,
}

impl LocalSmoothing {
    pub(crate) fn validate(self) -> Result<()> {
        if !self.lambda.is_finite() || !(0.0..=0.25).contains(&self.lambda) {
            return Err(ObservableError::InvalidDefinition(
                "local smoothing lambda must be finite and in [0, 0.25]".into(),
            ));
        }
        Ok(())
    }
}

/// The estimator whose Monte Carlo errors are represented, not a claim of
/// accuracy relative to the original unsmoothed histogram.
/// Inspect this through [`crate::HistogramSnapshot::statistical_status`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum HistogramEstimator {
    #[default]
    Unmodified,
    LegacyMisbinning {
        max_normalized_distance: f64,
    },
    LocalSmoothing {
        lambda: f64,
    },
}

#[derive(Serialize, Deserialize)]
#[serde(remote = "HistogramEstimator")]
enum EstimatorCheckpoint {
    Unmodified,
    LegacyMisbinning { max_normalized_distance: f64 },
    LocalSmoothing { lambda: f64 },
}

impl HistogramEstimator {
    pub(crate) fn serialize_checkpoint<Output: Serializer>(
        &self,
        serializer: Output,
    ) -> StdResult<Output::Ok, Output::Error> {
        if serializer.is_human_readable() {
            self.serialize(serializer)
        } else {
            EstimatorCheckpoint::serialize(self, serializer)
        }
    }

    pub(crate) fn deserialize_checkpoint<'de, Input: Deserializer<'de>>(
        deserializer: Input,
    ) -> StdResult<Self, Input::Error> {
        if deserializer.is_human_readable() {
            Self::deserialize(deserializer)
        } else {
            EstimatorCheckpoint::deserialize(deserializer)
        }
    }

    pub(crate) fn same_definition(self, other: Self) -> bool {
        match (self, other) {
            (Self::Unmodified, Self::Unmodified) => true,
            (Self::LocalSmoothing { lambda: left }, Self::LocalSmoothing { lambda: right }) => {
                left.to_bits() == right.to_bits()
            }
            (
                Self::LegacyMisbinning {
                    max_normalized_distance: left,
                },
                Self::LegacyMisbinning {
                    max_normalized_distance: right,
                },
            ) => left.to_bits() == right.to_bits(),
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

#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub(crate) struct Moment {
    sum: f64,
    pending: f64,
}

impl Moment {
    pub(crate) fn new(sum: f64) -> Self {
        Self { sum, pending: 0.0 }
    }

    pub(crate) fn total(self) -> f64 {
        self.sum + self.pending
    }

    pub(crate) fn add(&mut self, value: f64) {
        self.pending += value;
    }

    fn commit(&mut self) {
        self.sum += self.pending;
        self.pending = 0.0;
    }

    fn rescale(&mut self, factor: f64) {
        self.sum *= factor * factor;
        self.pending *= factor * factor;
    }

    pub(crate) fn variance(sum: f64, square_sum: f64, samples: usize) -> Result<f64> {
        if samples < 2 {
            return Err(ObservableError::InsufficientSamples { samples });
        }
        let count = samples as f64;
        let centering = (sum / count) * sum;
        let numerator = square_sum - centering;
        let tolerance = 32.0 * f64::EPSILON * square_sum.abs().max(centering.abs());
        if !numerator.is_finite() || square_sum < 0.0 || numerator < -tolerance {
            return Err(ObservableError::InvalidMoments);
        }
        Ok((numerator.max(0.0) / count) / (count - 1.0))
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
        deserialize_with = "HistogramEstimator::deserialize_checkpoint"
    )]
    pub(crate) estimator: HistogramEstimator,
    pub(crate) rebinned: bool,
    pub(crate) rows: Vec<Vec<Moment>>,
    pub(crate) aggregates: Vec<AggregateMoment>,
    pub(crate) in_range_total: Moment,
    pub(crate) including_flows_total: Moment,
}

impl HistogramCorrelations {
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

    pub(crate) fn configure(
        &mut self,
        bins: usize,
        kind: HistogramSnapshotKind,
        mode: CovarianceMode,
        smoothing: Option<LocalSmoothing>,
        legacy_distance: Option<f64>,
    ) -> Result<()> {
        if let Some(smoothing) = smoothing {
            smoothing.validate()?;
            if kind == HistogramSnapshotKind::Discrete || legacy_distance.is_some() {
                return Err(ObservableError::InvalidDefinition(
                    "local smoothing requires continuous bins and cannot accompany legacy mitigation".into(),
                ));
            }
        }
        *self = Self::new(bins, mode);
        self.estimator = if let Some(smoothing) = smoothing {
            HistogramEstimator::LocalSmoothing {
                lambda: smoothing.lambda,
            }
        } else if let Some(max_normalized_distance) = legacy_distance {
            HistogramEstimator::LegacyMisbinning {
                max_normalized_distance,
            }
        } else {
            HistogramEstimator::Unmodified
        };
        Ok(())
    }

    pub(crate) fn cross_product(&self, left: usize, right: usize) -> Option<f64> {
        let (left, right) = (left.min(right), left.max(right));
        self.rows
            .get(left)?
            .get(right.checked_sub(left + 1)?)
            .map(|moment| moment.total())
    }

    pub(crate) fn inferred_cross_product(
        &self,
        left: usize,
        right: usize,
        left_square: f64,
        right_square: f64,
    ) -> Option<f64> {
        if let Some(product) = self.cross_product(left, right) {
            return Some(product);
        }
        let (start, end) = (left.min(right), left.max(right) + 1);
        if end != start + 2 || end + 2 > self.rows.len() {
            return None;
        }
        let combined = if start == 0 && end + 2 == self.rows.len() {
            self.in_range_total.total()
        } else {
            self.aggregates
                .iter()
                .find(|node| node.start == start && node.end == end)?
                .moment
                .total()
        };
        Some(0.5 * (combined - left_square - right_square))
    }

    pub(crate) fn range_square(
        &self,
        range: Range<usize>,
        diagonals: &[f64],
        coverage: &RebinningDescriptor,
    ) -> Result<f64> {
        coverage.check_range(range.clone())?;
        if range.len() == 1 {
            return Ok(diagonals[range.start]);
        }
        if range.start == 0 && range.end + 2 == self.rows.len() {
            return Ok(self.in_range_total.total());
        }
        if let Some(aggregate) = self
            .aggregates
            .iter()
            .find(|node| node.start == range.start && node.end == range.end)
        {
            return Ok(aggregate.moment.total());
        }
        let mut square = diagonals[range.clone()].iter().sum::<f64>();
        for left in range.clone() {
            for right in left + 1..range.end {
                square += 2.0
                    * self
                        .cross_product(left, right)
                        .ok_or(ObservableError::MissingCovariance { left, right })?;
            }
        }
        Ok(square)
    }

    pub(crate) fn rebin(&self, boundaries: &[usize], diagonals: &[f64]) -> Self {
        let old_bins = diagonals.len();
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
                    .skip(left_index + 1)
                    .map_while(|right| {
                        let mut total = 0.0;
                        for left_bin in left.clone() {
                            for right_bin in right.clone() {
                                total += self.cross_product(left_bin, right_bin)?;
                            }
                        }
                        Some(Moment::new(total))
                    })
                    .collect()
            })
            .collect();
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
        Self {
            original_bin_count: self.original_bin_count,
            mode: self.mode,
            estimator: self.estimator,
            rebinned: true,
            rows,
            aggregates,
            in_range_total: self.in_range_total,
            including_flows_total: self.including_flows_total,
        }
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

    pub(crate) fn snapshot(&self) -> Self {
        let mut snapshot = self.clone();
        snapshot.commit();
        snapshot
    }

    pub(crate) fn clear(&mut self) {
        self.moments_mut()
            .for_each(|moment| *moment = Moment::default());
    }

    pub(crate) fn merge(&mut self, other: &Self) {
        let other_moments = other
            .rows
            .iter()
            .flatten()
            .chain(other.aggregates.iter().map(|node| &node.moment))
            .chain([&other.in_range_total, &other.including_flows_total]);
        for (left, right) in self.moments_mut().zip(other_moments) {
            left.sum += right.total();
        }
    }

    pub(crate) fn rescale(&mut self, factor: f64) {
        self.moments_mut().for_each(|moment| moment.rescale(factor));
    }
}
