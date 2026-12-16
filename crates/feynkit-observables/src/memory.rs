//! Explicit, allocation-free estimates of histogram statistical storage.

use crate::correlations::{AggregateMoment, Moment};
use crate::{
    CovarianceMode, DiscreteBinDomainSettings, HistogramAccumulatorState, HistogramSettings,
    ObservableBinAccumulator, ObservableError, ObservableSettings, Result,
};
use serde::{Deserialize, Serialize};
use std::mem;

/// Per-accumulator storage estimate, excluding event-dependent buffers, labels,
/// quantity/clustering state, data-dependent sparse worker storage, allocator overhead,
/// and spare vector capacity.
/// It is never computed or printed automatically.
/// See [`ObservableSettings::estimate_memory`] for an example.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct ObservableMemoryEstimate {
    pub bin_count: usize,
    pub bin_statistics_bytes: usize,
    pub correlation_bytes: usize,
    pub sample_scratch_bytes: usize,
    pub estimated_bytes: usize,
}

/// Explicit runtime accounting for moment payloads, including unused dense vector
/// capacity. Sparse bytes exclude B-tree nodes/allocator overhead; neither count
/// includes definitions, labels, event scratch, or application envelopes.
/// It is not an RSS estimate. See [`crate::EventProcessingRuntime::pending_storage_usage`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct ObservableStorageUsage {
    pub occupied_moments: usize,
    pub dense_capacity_bytes: usize,
    pub sparse_entry_bytes: usize,
}

impl ObservableStorageUsage {
    pub(crate) fn include(&mut self, other: Self) {
        self.occupied_moments += other.occupied_moments;
        self.dense_capacity_bytes += other.dense_capacity_bytes;
        self.sparse_entry_bytes += other.sparse_entry_bytes;
    }
}

impl ObservableSettings {
    /// Estimate statistical storage without allocating the observable. A resolved
    /// bin count is needed only for process-dependent discrete domains and for the
    /// moments domain, whose bin count is the moment count of its referenced quantity.
    ///
    /// ```
    /// use feynkit_observables::ObservableSettings;
    /// let definition: ObservableSettings = serde_json::from_str(
    ///     r#"{"quantity":"x","x_min":0,"x_max":10,"n_bins":100,"covariance":{"type":"full"}}"#)?;
    /// let estimate = definition.estimate_memory(None)?;
    /// assert_eq!(estimate.bin_count, 100);
    /// assert!(estimate.correlation_bytes > estimate.bin_statistics_bytes);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Rejects unresolved/invalid bin counts, invalid mitigation settings or address-space overflow.
    pub fn estimate_memory(
        &self,
        resolved_discrete_bins: Option<usize>,
    ) -> Result<ObservableMemoryEstimate> {
        let bins = match &self.histogram {
            HistogramSettings::Continuous(histogram) => histogram.n_bins,
            HistogramSettings::Discrete(histogram) => match histogram.domain {
                DiscreteBinDomainSettings::SingleBin {} => 1,
                DiscreteBinDomainSettings::ExplicitRange { min, max } => max
                    .checked_sub(min)
                    .and_then(|distance| usize::try_from(distance).ok())
                    .and_then(|distance| distance.checked_add(1))
                    .ok_or_else(|| {
                        ObservableError::InvalidDefinition("invalid discrete bin range".into())
                    })?,
                DiscreteBinDomainSettings::Moments {} => {
                    resolved_discrete_bins.ok_or_else(|| {
                        ObservableError::InvalidDefinition(
                            "provide the resolved bin count for this moments domain: it is the \
                             moment count of the referenced moments quantity"
                                .into(),
                        )
                    })?
                }
                _ => resolved_discrete_bins.ok_or_else(|| {
                    ObservableError::InvalidDefinition(
                        "provide the resolved bin count for this process-dependent discrete domain"
                            .into(),
                    )
                })?,
            },
        };
        if bins == 0 {
            return Err(ObservableError::InvalidDefinition(
                "bin count must be positive".into(),
            ));
        }
        self.estimator()?;
        let count = bins as u128;
        let pairs = match self.covariance {
            CovarianceMode::None | CovarianceMode::Dyadic => 0,
            CovarianceMode::Full => {
                (count + 2).checked_mul(count + 1).ok_or_else(|| {
                    ObservableError::InvalidDefinition(
                        "memory estimate overflows address space".into(),
                    )
                })? / 2
            }
            CovarianceMode::Banded { max_bin_distance } => {
                let distance = max_bin_distance.min(bins - 1) as u128;
                distance * count - distance * (distance + 1) / 2
            }
        };
        let leaves = if self.covariance == CovarianceMode::Dyadic {
            count.next_power_of_two()
        } else {
            1
        };
        let bin_bytes = (count + 2) * mem::size_of::<ObservableBinAccumulator>() as u128;
        let correlation_bytes = pairs
            .checked_mul(mem::size_of::<Moment>() as u128)
            .and_then(|bytes| {
                bytes.checked_add((count + 2) * mem::size_of::<Vec<Moment>>() as u128)
            })
            .and_then(|bytes| {
                bytes.checked_add((leaves - 1) * mem::size_of::<AggregateMoment>() as u128)
            })
            .ok_or_else(|| {
                ObservableError::InvalidDefinition("memory estimate overflows address space".into())
            })?;
        let scratch_bytes = 0;
        let convert = |bytes| {
            usize::try_from(bytes).map_err(|_| {
                ObservableError::InvalidDefinition("memory estimate overflows address space".into())
            })
        };
        Ok(ObservableMemoryEstimate {
            bin_count: bins,
            bin_statistics_bytes: convert(bin_bytes)?,
            correlation_bytes: convert(correlation_bytes)?,
            sample_scratch_bytes: convert(scratch_bytes)?,
            estimated_bytes: convert(
                bin_bytes
                    + correlation_bytes
                    + scratch_bytes
                    + mem::size_of::<HistogramAccumulatorState>() as u128,
            )?,
        })
    }
}
