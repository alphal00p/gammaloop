//! Structural rebinning capabilities, independent of observed numerical values.

use crate::correlations::HistogramCorrelations;
use crate::{HistogramSnapshot, HistogramSnapshotKind, ObservableError, Result};
use serde::Serialize;
use std::iter;
use std::ops::Range;

/// Compact description of supported contiguous merges on the current grid.
/// For each start boundary, all ends up to `contiguous_end_limits[start]` are
/// supported. Additional, isolated ranges appear in `aggregate_ranges`.
/// A full rebinning is a partition into supported ranges, not an arbitrary
/// selection of individually permitted boundaries. Flow bins remain unchanged.
///
/// Coverage is structural: it does not certify convergence, sufficient sample
/// counts, finite moments, or absence of mitigation bias. No moments are inspected
/// and no partitions are enumerated. See [`HistogramSnapshot::rebinning_descriptor`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct RebinningDescriptor {
    kind: HistogramSnapshotKind,
    bin_count: usize,
    storage_valid: bool,
    contiguous_end_limits: Vec<usize>,
    aggregate_ranges: Vec<Range<usize>>,
}

impl RebinningDescriptor {
    pub(crate) fn from_coverage(
        kind: HistogramSnapshotKind,
        bin_count: usize,
        rows: &[usize],
        mut aggregate_ranges: Vec<Range<usize>>,
        known_diagonals: Option<&[bool]>,
    ) -> Self {
        let mut contiguous_end_limits = vec![bin_count; bin_count];
        let mut limit = bin_count;
        for start in (0..bin_count).rev() {
            if known_diagonals.is_some_and(|known| !known.get(start).copied().unwrap_or(false)) {
                limit = start;
            }
            limit = limit.min(
                start
                    + 1
                    + rows
                        .get(start)
                        .copied()
                        .unwrap_or(0)
                        .min(bin_count - start - 1),
            );
            contiguous_end_limits[start] = limit;
        }
        aggregate_ranges.sort_unstable_by_key(|range| (range.start, range.end));
        aggregate_ranges.dedup();
        aggregate_ranges.retain(|range| {
            if range.start >= range.end || range.end > bin_count {
                return false;
            }
            let limit = &mut contiguous_end_limits[range.start];
            if range.end == *limit + 1 {
                *limit = range.end;
                false
            } else {
                range.end > *limit
            }
        });
        Self {
            kind,
            bin_count,
            storage_valid: rows.len() == bin_count + 2,
            contiguous_end_limits,
            aggregate_ranges,
        }
    }

    pub(crate) fn new(
        kind: HistogramSnapshotKind,
        bin_count: usize,
        correlations: &HistogramCorrelations,
    ) -> Self {
        let storage_valid = correlations.rows.len() == bin_count + 2
            && correlations
                .rows
                .iter()
                .enumerate()
                .all(|(index, row)| row.len() < bin_count + 2 - index)
            && correlations
                .aggregates
                .iter()
                .all(|range| range.start <= range.end && range.end <= bin_count);
        let aggregate_ranges = correlations
            .aggregates
            .iter()
            .map(|aggregate| aggregate.start..aggregate.end)
            .chain(iter::once(0..bin_count))
            .collect::<Vec<_>>();
        let rows = correlations.rows.iter().map(Vec::len).collect::<Vec<_>>();
        let mut descriptor = Self::from_coverage(kind, bin_count, &rows, aggregate_ranges, None);
        descriptor.storage_valid = storage_valid;
        descriptor
    }

    /// Current number of in-range bins. See the type-level contract.
    pub fn bin_count(&self) -> usize {
        self.bin_count
    }

    /// Whether the histogram supports contiguous rebinning at all.
    /// Discrete category grouping is not implemented. See the type-level contract.
    pub fn is_supported(&self) -> bool {
        self.storage_valid && self.kind == HistogramSnapshotKind::Continuous && self.bin_count > 0
    }

    /// Maximum exclusive end such that every shorter merge from the start is supported.
    /// Applies only when [`Self::is_supported`] is true.
    pub fn contiguous_end_limits(&self) -> &[usize] {
        &self.contiguous_end_limits
    }

    /// Sorted, unique extra ranges supported by stored aggregate moments.
    /// Ranges already covered by [`Self::contiguous_end_limits`] are omitted.
    pub fn aggregate_ranges(&self) -> &[Range<usize>] {
        &self.aggregate_ranges
    }

    /// Check one merged bin without constructing any new statistics.
    /// See [`Self::check_boundaries`] for checking an entire partition.
    ///
    /// # Errors
    /// Rejects unsupported histogram kinds, invalid ranges, and missing moments.
    pub fn check_range(&self, range: Range<usize>) -> Result<()> {
        if self.kind != HistogramSnapshotKind::Continuous {
            return Err(ObservableError::InvalidDefinition(
                "rebinning requires a nonempty continuous histogram".into(),
            ));
        }
        self.check_statistical_range(range)
    }

    pub(crate) fn check_statistical_range(&self, range: Range<usize>) -> Result<()> {
        if !self.storage_valid {
            return Err(ObservableError::IncompatibleState(
                "inconsistent covariance storage layout".into(),
            ));
        }
        if range.start >= range.end || range.end > self.bin_count {
            return Err(ObservableError::InvalidDefinition(
                "rebin range must be nonempty and within the current grid".into(),
            ));
        }
        if range.end <= self.contiguous_end_limits[range.start]
            || self
                .aggregate_ranges
                .binary_search_by_key(&(range.start, range.end), |entry| (entry.start, entry.end))
                .is_ok()
        {
            Ok(())
        } else {
            Err(ObservableError::UnsupportedRebinning {
                start: range.start,
                end: range.end,
            })
        }
    }

    /// Check increasing boundary indices covering the whole current grid.
    /// See [`HistogramSnapshot::rebinning_descriptor`] for an example.
    ///
    /// # Errors
    /// Reports malformed partitions, unsupported kinds, or the first unsupported range.
    pub fn check_boundaries(&self, boundaries: &[usize]) -> Result<()> {
        if boundaries.len() < 2
            || boundaries.first() != Some(&0)
            || boundaries.last() != Some(&self.bin_count)
            || boundaries.windows(2).any(|ends| ends[0] >= ends[1])
        {
            return Err(ObservableError::InvalidDefinition(
                "rebin boundaries must increase from 0 to the bin count".into(),
            ));
        }
        for ends in boundaries.windows(2) {
            self.check_range(ends[0]..ends[1])?;
        }
        Ok(())
    }

    /// Discover supported uniform factors, in ascending order, without building
    /// rebinned histograms. See [`HistogramSnapshot::rebinning_descriptor`].
    pub fn uniform_factors(&self) -> impl Iterator<Item = usize> + '_ {
        (1..=self.bin_count).filter(|&factor| {
            self.is_supported()
                && self.bin_count.is_multiple_of(factor)
                && (0..self.bin_count)
                    .step_by(factor)
                    .all(|start| self.check_range(start..start + factor).is_ok())
        })
    }
}

impl HistogramSnapshot {
    /// Describe valid merges using actual retained coverage, including after
    /// previous rebinnings. Existing bin coordinates supply the physical edges.
    ///
    /// ```
    /// use feynkit_observables::{ContinuousHistogramConfig, HistogramAccumulatorState};
    /// let histogram = HistogramAccumulatorState::continuous(ContinuousHistogramConfig {
    ///     title: "x".into(), x_max: 8.0, n_bins: 8,
    ///     ..ContinuousHistogramConfig::default()
    /// })?.snapshot();
    /// let options = histogram.rebinning_descriptor();
    /// assert_eq!(options.uniform_factors().collect::<Vec<_>>(), [1, 8]);
    /// options.check_boundaries(&[0, 8])?;
    /// assert!(options.check_boundaries(&[0, 2, 8]).is_err());
    /// # Ok::<(), feynkit_observables::ObservableError>(())
    /// ```
    #[must_use]
    pub fn rebinning_descriptor(&self) -> RebinningDescriptor {
        RebinningDescriptor::new(self.kind, self.bins.len(), &self.correlations)
    }
}
