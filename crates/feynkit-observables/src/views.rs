//! Borrowed publication and definition-reusing recovery formats.

use crate::binning::HistogramBinPosition;
use crate::correlations::{AggregateMoment, HistogramCorrelations, Moment};
use crate::definition::PROTOCOL_VERSION;
use crate::{
    CovarianceMode, HistogramAccumulatorState, HistogramEstimator, HistogramSnapshot,
    HistogramStatisticsSnapshot, ObservableAccumulatorBundle, ObservableBinAccumulator,
    ObservableBundleDefinition, ObservableDefinitionId, ObservableError, ObservableSnapshotBundle,
    Result,
};
use serde::ser::{SerializeMap, SerializeSeq, SerializeStruct};
use serde::{Deserialize, Serialize, Serializer};
use std::collections::BTreeMap;
use std::result::Result as StdResult;

/// Complete borrowed snapshot. Its Serde representation equals the owned
/// [`ObservableSnapshotBundle`], including all pending moments. Serialization
/// does not allocate bin/covariance arrays. Discrete display sorting uses O(B)
/// indices. The receiver cannot mutate while this view is borrowed.
/// Scalar moments include implicit zero draws exactly as in owned snapshots;
/// cross-bin moments retain their jointly observed draw counts.
/// See [`ObservableAccumulatorBundle::snapshot_view`].
#[derive(Debug, Clone, Copy)]
pub struct ObservableSnapshotView<'state>(&'state ObservableAccumulatorBundle);

impl Serialize for ObservableSnapshotView<'_> {
    fn serialize<Output: Serializer>(
        &self,
        serializer: Output,
    ) -> StdResult<Output::Ok, Output::Error> {
        let mut state = serializer.serialize_struct("ObservableSnapshotBundle", 2)?;
        state.serialize_field("definition", &self.0.definition)?;
        state.serialize_field("histograms", &HistogramMap(&self.0.histograms))?;
        state.end()
    }
}

#[derive(Debug, Clone, Copy)]
struct HistogramMap<'state>(&'state BTreeMap<String, HistogramAccumulatorState>);

impl Serialize for HistogramMap<'_> {
    fn serialize<Output: Serializer>(
        &self,
        serializer: Output,
    ) -> StdResult<Output::Ok, Output::Error> {
        let mut map = serializer.serialize_map(Some(self.0.len()))?;
        for (name, histogram) in self.0 {
            map.serialize_entry(name, &histogram.snapshot_view())?;
        }
        map.end()
    }
}

/// Partial display-only publication. `complete: false` is explicit; this type
/// cannot be decoded as a recovery checkpoint. Only named histograms are visited.
/// See [`ObservableAccumulatorBundle::selected_snapshot_view`].
#[derive(Debug, Clone, Copy)]
pub struct SelectedObservableView<'state> {
    state: &'state ObservableAccumulatorBundle,
    names: &'state [&'state str],
}

impl Serialize for SelectedObservableView<'_> {
    fn serialize<Output: Serializer>(
        &self,
        serializer: Output,
    ) -> StdResult<Output::Ok, Output::Error> {
        let mut state = serializer.serialize_struct("SelectedObservableView", 2)?;
        state.serialize_field("complete", &false)?;
        state.serialize_field("histograms", &SelectedHistograms(self))?;
        state.end()
    }
}

struct SelectedHistograms<'state>(&'state SelectedObservableView<'state>);
impl Serialize for SelectedHistograms<'_> {
    fn serialize<Output: Serializer>(
        &self,
        serializer: Output,
    ) -> StdResult<Output::Ok, Output::Error> {
        let mut map = serializer.serialize_map(Some(self.0.names.len()))?;
        for name in self.0.names {
            map.serialize_entry(name, &self.0.state.histograms[*name].snapshot_view())?;
        }
        map.end()
    }
}

/// Complete statistical checkpoint without a compiled/source definition. Decode
/// this type cheaply, then supply an existing shared definition to [`Self::restore`].
/// See [`ObservableAccumulatorBundle::statistics_view`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ObservableStatisticsSnapshot {
    version: u32,
    definition_id: ObservableDefinitionId,
    histograms: BTreeMap<String, HistogramSnapshot>,
}

impl ObservableStatisticsSnapshot {
    /// Restore without compiling quantities, selectors or jet definitions.
    /// The supplied definition is shared with the receiver, not recompiled.
    /// See [`ObservableAccumulatorBundle::statistics_view`].
    ///
    /// # Errors
    /// Rejects incompatible versions, definitions and histogram layouts.
    pub fn restore(
        self,
        definition: &ObservableBundleDefinition,
    ) -> Result<ObservableAccumulatorBundle> {
        if self.version != PROTOCOL_VERSION || self.definition_id != definition.id() {
            return Err(ObservableError::IncompatibleDefinition);
        }
        if self
            .histograms
            .keys()
            .ne(definition.compiled.histograms.keys())
            || self.histograms.iter().any(|(name, histogram)| {
                !definition.compiled.histograms[name]
                    .histogram
                    .matches_snapshot(histogram)
            })
        {
            return Err(ObservableError::IncompatibleDefinition);
        }
        let receiver = ObservableSnapshotBundle {
            definition: Some(definition.clone()),
            histograms: self.histograms,
        }
        .into_accumulator_bundle()?;
        receiver.validate_raw_state()?;
        Ok(receiver)
    }
}

/// Borrowed counterpart of [`ObservableStatisticsSnapshot`], containing no
/// repeated source definition. See [`ObservableAccumulatorBundle::statistics_view`].
#[derive(Debug, Clone, Copy, Serialize)]
pub struct ObservableStatisticsView<'state> {
    version: u32,
    definition_id: ObservableDefinitionId,
    histograms: HistogramMap<'state>,
}

impl ObservableAccumulatorBundle {
    /// Borrow complete raw statistics for synchronous serialization, with pending
    /// additions included. This avoids materializing an owned snapshot.
    /// For asynchronous publication, encode before releasing the borrow or pin an
    /// immutable application-owned generation; a borrow does not freeze a worker.
    ///
    /// ```
    /// use feynkit_observables::ObservableBundleDefinition;
    /// let receiver = ObservableBundleDefinition::default().accumulator();
    /// assert_eq!(serde_json::to_value(receiver.snapshot_view())?,
    ///     serde_json::to_value(receiver.snapshot_bundle())?);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn snapshot_view(&self) -> ObservableSnapshotView<'_> {
        ObservableSnapshotView(self)
    }

    /// Select sorted unique names without scanning unrequested arrays. The result
    /// is explicitly display-only. See [`Self::snapshot_view`] for full recovery.
    ///
    /// # Errors
    /// Rejects missing, duplicate or unsorted names.
    pub fn selected_snapshot_view<'state>(
        &'state self,
        names: &'state [&'state str],
    ) -> Result<SelectedObservableView<'state>> {
        if names.windows(2).any(|pair| pair[0] >= pair[1])
            || names
                .iter()
                .any(|name| !self.histograms.contains_key(*name))
        {
            return Err(ObservableError::InvalidDefinition(
                "selected names must exist, be unique and sorted".into(),
            ));
        }
        Ok(SelectedObservableView { state: self, names })
    }

    /// Borrow recovery data while referring to, rather than repeating, the shared
    /// definition. Serialization works with JSON and non-human-readable Serde codecs.
    ///
    /// ```
    /// use feynkit_observables::{ObservableBundleDefinition, ObservableStatisticsSnapshot};
    /// let definition = ObservableBundleDefinition::default();
    /// let receiver = definition.accumulator();
    /// let bytes = serde_json::to_vec(&receiver.statistics_view()?)?;
    /// let decoded: ObservableStatisticsSnapshot = serde_json::from_slice(&bytes)?;
    /// let restored = decoded.restore(&definition)?;
    /// assert_eq!(restored.snapshot_bundle(), receiver.snapshot_bundle());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Requires a definition-bound receiver.
    pub fn statistics_view(&self) -> Result<ObservableStatisticsView<'_>> {
        Ok(ObservableStatisticsView {
            version: PROTOCOL_VERSION,
            definition_id: self
                .definition
                .as_ref()
                .ok_or(ObservableError::IncompatibleDefinition)?
                .id(),
            histograms: HistogramMap(&self.histograms),
        })
    }
}

/// Borrowed pending-inclusive histogram serialization. See
/// [`HistogramAccumulatorState::snapshot_view`] and [`ObservableSnapshotView`].
#[derive(Debug, Clone, Copy)]
pub struct HistogramSnapshotView<'state>(&'state HistogramAccumulatorState);

impl HistogramAccumulatorState {
    /// Serialize one histogram without copying its bin or covariance arrays.
    /// See [`ObservableAccumulatorBundle::snapshot_view`] for a complete example.
    pub fn snapshot_view(&self) -> HistogramSnapshotView<'_> {
        HistogramSnapshotView(self)
    }
}

impl Serialize for HistogramSnapshotView<'_> {
    fn serialize<Output: Serializer>(
        &self,
        serializer: Output,
    ) -> StdResult<Output::Ok, Output::Error> {
        let histogram = self.0;
        let (x_min, x_max) = histogram
            .geometry()
            .expect("validated histogram geometry")
            .continuous_bounds();
        let mut state = serializer.serialize_struct("HistogramSnapshot", 19)?;
        state.serialize_field(
            "correlations",
            &CorrelationView {
                correlations: &histogram.correlations,
                sample_count: histogram.total_sample_count(),
            },
        )?;
        state.serialize_field("kind", &histogram.kind)?;
        state.serialize_field("title", &histogram.title)?;
        state.serialize_field("type_description", &histogram.type_description)?;
        state.serialize_field("phase", &histogram.phase)?;
        state.serialize_field("value_transform", &histogram.value_transform)?;
        state.serialize_field(
            "supports_misbinning_mitigation",
            &histogram.supports_misbinning_mitigation,
        )?;
        state.serialize_field("x_min", &x_min)?;
        state.serialize_field("x_max", &x_max)?;
        state.serialize_field("include_upper_edge", &histogram.include_upper_edge)?;
        state.serialize_field("sample_count", &histogram.total_sample_count())?;
        state.serialize_field("log_x_axis", &histogram.log_x_axis)?;
        state.serialize_field("log_y_axis", &histogram.log_y_axis)?;
        state.serialize_field("discrete_min_bin_id", &histogram.discrete_min_bin_id)?;
        state.serialize_field("discrete_ordering", &histogram.discrete_ordering)?;
        state.serialize_field("bins", &BinsView(histogram))?;
        state.serialize_field(
            "underflow_bin",
            &histogram.snapshot_bin(HistogramBinPosition::Underflow),
        )?;
        state.serialize_field(
            "overflow_bin",
            &histogram.snapshot_bin(HistogramBinPosition::Overflow),
        )?;
        state.serialize_field(
            "statistics",
            &HistogramStatisticsSnapshot::new(
                histogram
                    .bins
                    .iter()
                    .map(ObservableBinAccumulator::total_entry_count),
                histogram.statistics.total(),
            ),
        )?;
        state.end()
    }
}

struct BinsView<'state>(&'state HistogramAccumulatorState);
impl Serialize for BinsView<'_> {
    fn serialize<Output: Serializer>(
        &self,
        serializer: Output,
    ) -> StdResult<Output::Ok, Output::Error> {
        let histogram = self.0;
        let mut sequence = serializer.serialize_seq(Some(histogram.bins.len()))?;
        for bin in histogram.snapshot_bins() {
            sequence.serialize_element(&bin)?;
        }
        sequence.end()
    }
}

struct CorrelationView<'state> {
    correlations: &'state HistogramCorrelations,
    sample_count: usize,
}
impl Serialize for CorrelationView<'_> {
    fn serialize<Output: Serializer>(
        &self,
        serializer: Output,
    ) -> StdResult<Output::Ok, Output::Error> {
        let correlations = self.correlations;
        let mut state = serializer.serialize_struct("HistogramCorrelations", 8)?;
        state.serialize_field("original_bin_count", &correlations.original_bin_count)?;
        state.serialize_field("mode", &CovarianceView(correlations.mode))?;
        state.serialize_field("estimator", &EstimatorView(correlations.estimator))?;
        state.serialize_field("rebinned", &correlations.rebinned)?;
        state.serialize_field("rows", &RowsView(&correlations.rows))?;
        state.serialize_field(
            "aggregates",
            &AggregatesView {
                aggregates: &correlations.aggregates,
                sample_count: self.sample_count,
            },
        )?;
        state.serialize_field(
            "in_range_total",
            &Moment::with_centered(
                correlations.in_range_total.total(),
                correlations
                    .in_range_total
                    .centered
                    .padded(self.sample_count)
                    .expect("validated scalar totals have at most the population draw count"),
            ),
        )?;
        state.serialize_field(
            "including_flows_total",
            &Moment::with_centered(
                correlations.including_flows_total.total(),
                correlations
                    .including_flows_total
                    .centered
                    .padded(self.sample_count)
                    .expect("validated scalar totals have at most the population draw count"),
            ),
        )?;
        state.end()
    }
}

struct CovarianceView(CovarianceMode);
impl Serialize for CovarianceView {
    fn serialize<Output: Serializer>(
        &self,
        serializer: Output,
    ) -> StdResult<Output::Ok, Output::Error> {
        self.0.serialize_checkpoint(serializer)
    }
}
struct EstimatorView(HistogramEstimator);
impl Serialize for EstimatorView {
    fn serialize<Output: Serializer>(
        &self,
        serializer: Output,
    ) -> StdResult<Output::Ok, Output::Error> {
        self.0.serialize_checkpoint(serializer)
    }
}
struct RowsView<'state>(&'state [Vec<Moment>]);
impl Serialize for RowsView<'_> {
    fn serialize<Output: Serializer>(
        &self,
        serializer: Output,
    ) -> StdResult<Output::Ok, Output::Error> {
        let mut sequence = serializer.serialize_seq(Some(self.0.len()))?;
        for row in self.0 {
            sequence.serialize_element(&RowView(row))?;
        }
        sequence.end()
    }
}
struct RowView<'state>(&'state [Moment]);
impl Serialize for RowView<'_> {
    fn serialize<Output: Serializer>(
        &self,
        serializer: Output,
    ) -> StdResult<Output::Ok, Output::Error> {
        let mut sequence = serializer.serialize_seq(Some(self.0.len()))?;
        for moment in self.0 {
            sequence.serialize_element(&Moment::with_centered(moment.total(), moment.centered))?;
        }
        sequence.end()
    }
}
struct AggregatesView<'state> {
    aggregates: &'state [AggregateMoment],
    sample_count: usize,
}
impl Serialize for AggregatesView<'_> {
    fn serialize<Output: Serializer>(
        &self,
        serializer: Output,
    ) -> StdResult<Output::Ok, Output::Error> {
        let mut sequence = serializer.serialize_seq(Some(self.aggregates.len()))?;
        for aggregate in self.aggregates {
            sequence.serialize_element(&AggregateMoment {
                start: aggregate.start,
                end: aggregate.end,
                moment: Moment::with_centered(
                    aggregate.moment.total(),
                    aggregate
                        .moment
                        .centered
                        .padded(self.sample_count)
                        .expect("validated dyadic totals have at most the population draw count"),
                ),
            })?;
        }
        sequence.end()
    }
}
