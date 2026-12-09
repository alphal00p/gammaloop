use super::accumulator::IndependentEstimateAccumulator;
use crate::correlations::CenteredMoment;
use crate::{
    HistogramEstimator, HistogramSnapshot, HistogramSnapshotKind, ObservableError, ObservablePhase,
    ObservableSnapshotBundle, ObservableValueTransform, Result,
};
use bincode::config;
use bincode::serde as bincode_serde;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::OnceLock;

pub(super) const VERSION: u32 = 3;

/// Canonical in-range bin identity. Discrete bins are sorted by identifier, not
/// display order. See [`IndependentEstimateLayout::from_snapshots`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EstimateBin {
    pub x_min: Option<f64>,
    pub x_max: Option<f64>,
    pub bin_id: Option<isize>,
    pub label: Option<String>,
}

/// Covariance of estimated means, or variance of an integral. Flow indices are
/// B and B+1. These are normalized statistics, never raw second moments.
/// See [`IndependentEstimateLayout::contribution_from_estimates`].
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum EstimateStatistic {
    Covariance { left: usize, right: usize },
    RangeVariance { start: usize, end: usize },
    IncludingFlowsVariance,
}

impl EstimateStatistic {
    pub(super) fn nonnegative(&self) -> bool {
        !matches!(self, Self::Covariance { left, right } if left != right)
    }
}

/// Fixed statistical layout for one observable, independent of its population.
/// Titles/labels are presentation; phase, transform, estimator and bin identities
/// must match. The caller additionally asserts physical units and quantity semantics
/// for unbound raw snapshots, which do not carry a complete quantity program.
/// See [`IndependentEstimateLayout`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EstimateHistogramLayout {
    pub(super) kind: HistogramSnapshotKind,
    pub(super) title: String,
    pub(super) semantic_id: Option<[u8; 32]>,
    pub(super) original_bin_count: usize,
    pub(super) phase: ObservablePhase,
    pub(super) value_transform: ObservableValueTransform,
    pub(super) include_upper_edge: bool,
    #[serde(
        serialize_with = "HistogramEstimator::serialize_checkpoint",
        deserialize_with = "HistogramEstimator::deserialize_checkpoint"
    )]
    pub(super) estimator: HistogramEstimator,
    pub(super) bins: Vec<EstimateBin>,
    pub(super) statistics: Vec<EstimateStatistic>,
}

impl EstimateHistogramLayout {
    /// Canonical bin coordinates; see [`EstimateBin`].
    pub fn bins(&self) -> &[EstimateBin] {
        &self.bins
    }
    /// Covariance/integral vector ordering for normalized inputs; see
    /// [`IndependentEstimateLayout::contribution_from_estimates`].
    pub fn statistics(&self) -> &[EstimateStatistic] {
        &self.statistics
    }
    /// Presentation title, not an observable identity; see [`IndependentEstimateLayout`].
    pub fn title(&self) -> &str {
        &self.title
    }
    /// Whether the last continuous bin includes its upper edge; see [`EstimateBin`].
    pub fn include_upper_edge(&self) -> bool {
        self.include_upper_edge
    }
    /// Estimator provenance, including mitigation bias; see [`IndependentEstimateLayout`].
    pub fn estimator(&self) -> HistogramEstimator {
        self.estimator
    }

    fn from_snapshot(snapshot: &HistogramSnapshot, semantic_id: Option<[u8; 32]>) -> Result<Self> {
        let mut bins = snapshot
            .bins
            .iter()
            .map(|bin| EstimateBin {
                x_min: bin.x_min,
                x_max: bin.x_max,
                bin_id: bin.bin_id,
                label: bin.label.clone(),
            })
            .collect::<Vec<_>>();
        if snapshot.kind == HistogramSnapshotKind::Discrete {
            bins.sort_by_key(|bin| bin.bin_id);
        }
        let count = bins.len();
        let mut statistics = (0..count + 2)
            .map(|index| EstimateStatistic::Covariance {
                left: index,
                right: index,
            })
            .collect::<BTreeSet<_>>();
        for (left, row) in snapshot.correlations.rows.iter().enumerate() {
            for offset in 0..row.len() {
                statistics.insert(EstimateStatistic::Covariance {
                    left,
                    right: left + offset + 1,
                });
            }
        }
        for node in &snapshot.correlations.aggregates {
            if node.end > node.start + 1 {
                statistics.insert(EstimateStatistic::RangeVariance {
                    start: node.start,
                    end: node.end,
                });
            }
        }
        statistics.insert(EstimateStatistic::RangeVariance {
            start: 0,
            end: count,
        });
        statistics.insert(EstimateStatistic::IncludingFlowsVariance);
        let layout = Self {
            kind: snapshot.kind,
            title: snapshot.title.clone(),
            semantic_id,
            original_bin_count: snapshot.correlations.original_bin_count,
            phase: snapshot.phase,
            value_transform: snapshot.value_transform,
            include_upper_edge: snapshot.include_upper_edge,
            estimator: snapshot.correlations.estimator,
            bins,
            statistics: statistics.into_iter().collect(),
        };
        layout.validate()?;
        Ok(layout)
    }

    pub(super) fn validate(&self) -> Result<()> {
        let count = self.bins.len();
        let valid_bins = count > 0
            && self.bins.iter().all(|bin| match self.kind {
                HistogramSnapshotKind::Continuous => bin
                    .x_min
                    .zip(bin.x_max)
                    .is_some_and(|(min, max)| min.is_finite() && max.is_finite() && min < max),
                HistogramSnapshotKind::Discrete => bin.bin_id.is_some(),
            })
            && self.bins.windows(2).all(|pair| match self.kind {
                HistogramSnapshotKind::Continuous => pair[0].x_max == pair[1].x_min,
                HistogramSnapshotKind::Discrete => pair[0].bin_id < pair[1].bin_id,
            })
            && !(self.include_upper_edge && self.kind == HistogramSnapshotKind::Discrete);
        let valid_statistics = self.statistics.windows(2).all(|pair| pair[0] < pair[1])
            && self.statistics.iter().all(|statistic| match statistic {
                EstimateStatistic::Covariance { left, right } => {
                    left <= right && *right < count + 2
                }
                EstimateStatistic::RangeVariance { start, end } => start < end && *end <= count,
                EstimateStatistic::IncludingFlowsVariance => true,
            })
            && (0..count + 2).all(|index| {
                self.statistics
                    .binary_search(&EstimateStatistic::Covariance {
                        left: index,
                        right: index,
                    })
                    .is_ok()
            });
        if !valid_bins || !valid_statistics {
            return Err(ObservableError::InvalidDefinition(
                "invalid independent-estimate layout".into(),
            ));
        }
        Ok(())
    }

    pub(super) fn compatible(&self, other: &Self) -> bool {
        self.original_bin_count == other.original_bin_count
            && self.semantic_id == other.semantic_id
            && self.kind == other.kind
            && self.phase == other.phase
            && self.value_transform == other.value_transform
            && self.include_upper_edge == other.include_upper_edge
            && self.estimator.same_definition(other.estimator)
            && self.bins.len() == other.bins.len()
            && self.bins.iter().zip(&other.bins).all(|(left, right)| {
                left.x_min == right.x_min
                    && left.x_max == right.x_max
                    && left.bin_id == right.bin_id
            })
    }

    fn normalize(
        &self,
        snapshot: &HistogramSnapshot,
        semantic_id: Option<[u8; 32]>,
    ) -> Result<NormalizedHistogram> {
        snapshot.validate()?;
        let mut order = (0..snapshot.bins.len()).collect::<Vec<_>>();
        if self.kind == HistogramSnapshotKind::Discrete {
            order.sort_by_key(|&index| snapshot.bins[index].bin_id);
        }
        if self.semantic_id != semantic_id
            || self.kind != snapshot.kind
            || self.phase != snapshot.phase
            || self.value_transform != snapshot.value_transform
            || self.include_upper_edge != snapshot.include_upper_edge
            || !self
                .estimator
                .same_definition(snapshot.correlations.estimator)
            || self.original_bin_count != snapshot.correlations.original_bin_count
            || self.bins.len() != snapshot.bins.len()
            || self.bins.iter().zip(&order).any(|(bin, &index)| {
                let source = &snapshot.bins[index];
                bin.x_min != source.x_min
                    || bin.x_max != source.x_max
                    || bin.bin_id != source.bin_id
            })
        {
            return Err(ObservableError::IncompatibleState(
                "incompatible independent histogram".into(),
            ));
        }
        let means = order
            .iter()
            .map(|&index| &snapshot.bins[index])
            .chain([&snapshot.underflow_bin, &snapshot.overflow_bin])
            .map(|bin| {
                bin.centered
                    .padded(snapshot.sample_count)
                    .map(|moment| (snapshot.sample_count > 0).then(|| moment.mean_left()))
            })
            .collect::<Result<_>>()?;
        order.extend([snapshot.bins.len(), snapshot.bins.len() + 1]);
        let diagonals = order[..snapshot.bins.len()]
            .iter()
            .map(|&index| snapshot.bins[index].centered.padded(snapshot.sample_count))
            .collect::<Result<Vec<_>>>()?;
        let coverage = snapshot.rebinning_descriptor();
        let aggregate_moments = snapshot
            .correlations
            .aggregates
            .iter()
            .map(|node| ((node.start, node.end), node.moment.centered))
            .collect::<BTreeMap<_, _>>();
        let statistics = self
            .statistics
            .iter()
            .map(|statistic| {
                if snapshot.sample_count < 2 {
                    return Ok(None);
                }
                let result = match statistic {
                    EstimateStatistic::Covariance { left, right } => {
                        snapshot.covariance(order[*left], order[*right]).map(Some)
                    }
                    EstimateStatistic::RangeVariance { start, end } => {
                        let moment = if *start == 0 && *end == self.bins.len() {
                            Ok(snapshot.correlations.in_range_total.centered)
                        } else if let Some(moment) = aggregate_moments.get(&(*start, *end)) {
                            Ok(*moment)
                        } else {
                            snapshot
                                .correlations
                                .range_centered(
                                    *start..*end,
                                    &diagonals,
                                    &coverage,
                                    snapshot.sample_count,
                                )
                                .and_then(|centered| {
                                    CenteredMoment::from_parts(
                                        snapshot.sample_count,
                                        0.0,
                                        0.0,
                                        centered,
                                    )
                                })
                        };
                        moment
                            .and_then(|moment| moment.variance(snapshot.sample_count))
                            .map(Some)
                    }
                    EstimateStatistic::IncludingFlowsVariance => snapshot
                        .correlations
                        .including_flows_total
                        .centered
                        .variance(snapshot.sample_count)
                        .map(Some),
                };
                match result {
                    Err(
                        ObservableError::MissingCovariance { .. }
                        | ObservableError::UnsupportedRebinning { .. },
                    ) => Ok(None),
                    other => other,
                }
            })
            .collect::<Result<_>>()?;
        Ok(NormalizedHistogram {
            present: true,
            means,
            statistics,
        })
    }
}

/// Fixed union of requested statistical coverage. Construct before ingestion;
/// adding coverage later requires rebuilding from retained source snapshots.
/// Observable names identify entries; duplicate display titles are valid.
/// See [`IndependentEstimateAccumulator`] for the complete workflow.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct IndependentEstimateLayout {
    pub(super) histograms: BTreeMap<String, EstimateHistogramLayout>,
    #[serde(skip)]
    id: OnceLock<[u8; 32]>,
}

impl PartialEq for IndependentEstimateLayout {
    fn eq(&self, other: &Self) -> bool {
        self.histograms == other.histograms
    }
}

impl IndependentEstimateLayout {
    pub(super) fn from_histograms(
        histograms: BTreeMap<String, EstimateHistogramLayout>,
    ) -> Result<Self> {
        for histogram in histograms.values() {
            histogram.validate()?;
        }
        Ok(Self {
            histograms,
            id: OnceLock::new(),
        })
    }

    fn semantic_id(snapshot: &ObservableSnapshotBundle, name: &str) -> Result<Option<[u8; 32]>> {
        snapshot
            .definition
            .as_ref()
            .map(|definition| {
                let histogram = definition
                    .compiled
                    .histograms
                    .get(name)
                    .ok_or(ObservableError::IncompatibleDefinition)?;
                let bytes = bincode_serde::encode_to_vec(
                    (
                        histogram.estimate_semantics(),
                        &definition.compiled.clustering,
                        &definition.compiled.selectors,
                    ),
                    config::standard(),
                )?;
                Ok(*blake3::hash(&bytes).as_bytes())
            })
            .transpose()
    }

    /// Union the supported recording layouts, checking common bin semantics.
    /// No sample values are retained. Missing observables in a later contribution
    /// remain unknown rather than contributing measured zeros.
    /// See [`IndependentEstimateAccumulator`] for an example.
    ///
    /// # Errors
    /// Rejects inconsistent grids, estimators and malformed layouts.
    pub fn from_snapshots<'snapshot>(
        snapshots: impl IntoIterator<Item = &'snapshot ObservableSnapshotBundle>,
    ) -> Result<Self> {
        let mut histograms: BTreeMap<String, EstimateHistogramLayout> = BTreeMap::new();
        for snapshot in snapshots {
            for (name, histogram) in &snapshot.histograms {
                let layout = EstimateHistogramLayout::from_snapshot(
                    histogram,
                    Self::semantic_id(snapshot, name)?,
                )?;
                if let Some(existing) = histograms.get_mut(name) {
                    if !existing.compatible(&layout) {
                        return Err(ObservableError::IncompatibleState(format!(
                            "incompatible independent histogram '{name}'"
                        )));
                    }
                    let mut statistics =
                        existing.statistics.iter().cloned().collect::<BTreeSet<_>>();
                    statistics.extend(layout.statistics);
                    existing.statistics = statistics.into_iter().collect();
                } else {
                    histograms.insert(name.clone(), layout);
                }
            }
        }
        Ok(Self {
            histograms,
            id: OnceLock::new(),
        })
    }

    /// Inspect canonical input layouts; see [`Self::contribution_from_estimates`].
    pub fn histograms(&self) -> &BTreeMap<String, EstimateHistogramLayout> {
        &self.histograms
    }

    pub(super) fn id(&self) -> Result<[u8; 32]> {
        if let Some(id) = self.id.get() {
            return Ok(*id);
        }
        for histogram in self.histograms.values() {
            histogram.validate()?;
        }
        let id = *blake3::hash(&bincode_serde::encode_to_vec(
            (VERSION, self),
            config::standard(),
        )?)
        .as_bytes();
        let _ = self.id.set(id);
        Ok(id)
    }

    /// Allocate an empty mutable aggregate. See [`IndependentEstimateAccumulator`].
    ///
    /// # Errors
    /// Rejects malformed deserialized layouts.
    pub fn into_accumulator(self) -> Result<IndependentEstimateAccumulator> {
        IndependentEstimateAccumulator::new(self)
    }

    /// Normalize each child's centered sampling moments by its own draw count, then apply a
    /// signed coefficient to means and its square to estimate covariances.
    /// A zero coefficient produces exact numerical zeros, without inventing draws
    /// or marking a missing histogram as present. See [`IndependentEstimateAccumulator`].
    ///
    /// # Errors
    /// Rejects incompatible layouts, unexpected names, invalid moments or overflow.
    pub fn contribution(
        &self,
        snapshot: &ObservableSnapshotBundle,
        coefficient: f64,
    ) -> Result<IndependentEstimateContribution> {
        self.id()?;
        if snapshot
            .histograms
            .keys()
            .any(|name| !self.histograms.contains_key(name))
        {
            return Err(ObservableError::IncompatibleDefinition);
        }
        let histograms = self
            .histograms
            .iter()
            .map(|(name, layout)| {
                let normalized = snapshot
                    .histograms
                    .get(name)
                    .map(|histogram| {
                        layout.normalize(histogram, Self::semantic_id(snapshot, name)?)
                    })
                    .transpose()?
                    .unwrap_or_else(|| NormalizedHistogram {
                        present: false,
                        means: vec![None; layout.bins.len() + 2],
                        statistics: vec![None; layout.statistics.len()],
                    });
                Ok((name.clone(), normalized))
            })
            .collect::<Result<_>>()?;
        self.contribution_from_estimates(histograms, coefficient)
    }

    /// Bind already-normalized estimates (for example a stratified estimator).
    /// Vectors follow [`EstimateHistogramLayout::bins`] plus flows and
    /// [`EstimateHistogramLayout::statistics`]. Unknown values use `None`.
    /// Do not substitute pooled raw moments for a stratified estimate.
    /// Missing map entries are unknown histograms. See the type-level workflow.
    ///
    /// # Errors
    /// Rejects wrong shapes, invalid names, nonfinite values/coefficients and
    /// negative variances. Signed off-diagonal covariances are valid.
    pub fn contribution_from_estimates(
        &self,
        mut histograms: BTreeMap<String, NormalizedHistogram>,
        coefficient: f64,
    ) -> Result<IndependentEstimateContribution> {
        let layout_id = self.id()?;
        if !coefficient.is_finite() {
            return Err(ObservableError::InvalidMoments);
        }
        if histograms
            .keys()
            .any(|name| !self.histograms.contains_key(name))
        {
            return Err(ObservableError::IncompatibleDefinition);
        }
        for (name, layout) in &self.histograms {
            let histogram = histograms
                .entry(name.clone())
                .or_insert_with(|| NormalizedHistogram {
                    present: false,
                    means: vec![None; layout.bins.len() + 2],
                    statistics: vec![None; layout.statistics.len()],
                });
            histogram.validate(layout)?;
            for mean in &mut histogram.means {
                *mean = Self::scale(*mean, coefficient, false)?;
            }
            for statistic in &mut histogram.statistics {
                *statistic = Self::scale(*statistic, coefficient, true)?;
            }
        }
        Ok(IndependentEstimateContribution {
            version: VERSION,
            layout_id,
            histograms,
        })
    }

    fn scale(value: Option<f64>, coefficient: f64, squared: bool) -> Result<Option<f64>> {
        if coefficient == 0.0 {
            return Ok(Some(0.0));
        }
        let result = value.map(|value| {
            if squared {
                (value * coefficient) * coefficient
            } else {
                value * coefficient
            }
        });
        if result.is_some_and(|value| !value.is_finite()) {
            return Err(ObservableError::InvalidMoments);
        }
        Ok(result)
    }
}

/// A normalized histogram supplied by an external estimator. `present` records
/// source membership, not precision. See [`IndependentEstimateLayout::contribution_from_estimates`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NormalizedHistogram {
    pub present: bool,
    pub means: Vec<Option<f64>>,
    pub statistics: Vec<Option<f64>>,
}

impl NormalizedHistogram {
    pub(super) fn validate(&self, layout: &EstimateHistogramLayout) -> Result<()> {
        if self.means.len() != layout.bins.len() + 2
            || self.statistics.len() != layout.statistics.len()
            || self.means.iter().flatten().any(|value| !value.is_finite())
            || self
                .statistics
                .iter()
                .zip(&layout.statistics)
                .any(|(value, key)| {
                    value.is_some_and(|value| {
                        !value.is_finite() || (key.nonnegative() && value < 0.0)
                    })
                })
        {
            return Err(ObservableError::InvalidMoments);
        }
        Ok(())
    }
}

/// Immutable, coefficient-scaled independent population. The caller owns exact
/// old-snapshot retention and exactly-once membership. See [`IndependentEstimateAccumulator`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IndependentEstimateContribution {
    pub(super) version: u32,
    pub(super) layout_id: [u8; 32],
    pub(super) histograms: BTreeMap<String, NormalizedHistogram>,
}

impl IndependentEstimateContribution {
    pub(super) fn validate(&self, layout: &IndependentEstimateLayout, id: [u8; 32]) -> Result<()> {
        if self.version != VERSION
            || self.layout_id != id
            || self.histograms.keys().ne(layout.histograms.keys())
        {
            return Err(ObservableError::IncompatibleDefinition);
        }
        for (name, histogram) in &self.histograms {
            histogram.validate(&layout.histograms[name])?;
        }
        Ok(())
    }
}
