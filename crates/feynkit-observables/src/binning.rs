//! Histogram domains, bin lookup, and categorical layout resolution.

use crate::classification::BoundaryMargin;
use crate::quantities::ValueDomain;
use crate::{
    DiscreteBinDomainSettings, DiscreteBinLabelsSettings, DiscreteBinOrdering,
    DiscreteHistogramSettings, DiscreteRangeSelectorSettings, HistogramBinSnapshot,
    HistogramProcessInfo, HistogramSnapshotKind, ObservableBinAccumulator, ObservableError,
    ObservableScalar, QuantitiesSettings, QuantitySettings, Result, SelectorDefinitionSettings,
    SelectorSettings, SelectorsSettings,
};
use numerica::domains::rational::Rational;
use std::alloc::Layout;
use std::cmp::Ordering;

pub(crate) fn validate_bin_count(count: usize) -> Result<()> {
    if count == 0
        || count.checked_add(2).is_none()
        || count.checked_next_power_of_two().is_none()
        || Layout::array::<ObservableBinAccumulator>(count).is_err()
        || Layout::array::<Option<String>>(count).is_err()
    {
        return Err(ObservableError::InvalidDefinition(
            "histogram bin count exceeds the supported allocation size or is zero".into(),
        ));
    }
    Ok(())
}

pub(crate) fn discrete_bin_count(minimum: isize, maximum: isize) -> Result<usize> {
    let count = maximum
        .checked_sub(minimum)
        .and_then(|distance| usize::try_from(distance).ok())
        .and_then(|distance| distance.checked_add(1))
        .ok_or_else(|| ObservableError::InvalidDefinition("invalid discrete bin range".into()))?;
    validate_bin_count(count)?;
    Ok(count)
}

pub(crate) fn discrete_max_bin_id(minimum: isize, count: usize) -> Result<isize> {
    count
        .checked_sub(1)
        .and_then(|offset| isize::try_from(offset).ok())
        .and_then(|offset| minimum.checked_add(offset))
        .ok_or_else(|| ObservableError::InvalidDefinition("invalid discrete bin range".into()))
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct HistogramGeometry(HistogramDomain);

#[derive(Debug, Clone, Copy, PartialEq)]
enum HistogramDomain {
    Continuous(ContinuousBinning),
    Discrete { minimum: isize, count: usize },
}

/// Uniform continuous bins `[edge(i), edge(i + 1))` between finite bounds.
///
/// Published edges are `(maximum - minimum) * (i / count) + minimum`, with exact endpoints.
/// Lookup assigns a value to the bin whose published edges enclose it, so classification
/// agrees with every reported bin boundary even where a direct index computation rounds.
/// With an included upper edge the last bin is closed, so `maximum` itself is in range.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct ContinuousBinning {
    minimum: f64,
    maximum: f64,
    count: usize,
    include_upper_edge: bool,
}

impl ContinuousBinning {
    /// Bounds are validated by [`HistogramGeometry::new`] or by the owning definition.
    pub(crate) fn new(minimum: f64, maximum: f64, count: usize) -> Self {
        Self {
            minimum,
            maximum,
            count,
            include_upper_edge: false,
        }
    }

    /// Assign `maximum` itself to the last bin instead of the overflow.
    pub(crate) fn including_upper_edge(self, include_upper_edge: bool) -> Self {
        Self {
            include_upper_edge,
            ..self
        }
    }

    pub(crate) fn edge(self, index: usize) -> f64 {
        if index == 0 {
            self.minimum
        } else if index == self.count {
            self.maximum
        } else {
            (self.maximum - self.minimum) * (index as f64 / self.count as f64) + self.minimum
        }
    }

    /// Shares of an in-range entry at `value` when every interior edge is a linear ramp
    /// `width` bin widths wide, as `(bin, share)` pairs.
    ///
    /// The part of the entry right of an interior edge `e` is
    /// `clamp((value - e) / (width * bin_width) + 1/2, 0, 1)`, and a bin receives the
    /// difference between its two edges. The outermost edges stay sharp: the entry lies
    /// wholly right of `minimum` and left of `maximum`, so the first and last bins keep what
    /// a ramp would carry beyond the range. Shares are positive and sum to one up to
    /// rounding. An entry further than half a width from every interior edge keeps a single
    /// share of exactly one in the bin [`Self::position`] assigns.
    ///
    /// Return `None`, so that the caller fills the entry sharply, where [`Self::position`]
    /// does or places `value` outside the range, for a nonpositive or nonfinite width, and
    /// when the bin width or the entry's offset is not a normal binary64 number.
    pub(crate) fn ramp_shares(
        self,
        value: f64,
        width: f64,
    ) -> Option<impl Iterator<Item = (usize, f64)>> {
        let HistogramBinPosition::InRange(_) = self.position(value)? else {
            return None;
        };
        let count = self.count;
        let bin_width = (self.maximum - self.minimum) / count as f64;
        let offset = (value - self.minimum) / bin_width;
        if !bin_width.is_normal() || !offset.is_finite() || !width.is_finite() || width <= 0.0 {
            return None;
        }
        let right_of = move |edge: usize| match edge {
            0 => 1.0,
            edge if edge == count => 0.0,
            edge => (((value - self.edge(edge)) / bin_width) / width + 0.5).clamp(0.0, 1.0),
        };
        // One extra bin on each side absorbs rounding in `offset`; untouched bins have
        // zero share and are dropped below.
        let limit = count as f64;
        let first = ((offset - width / 2.0).floor() - 1.0).clamp(0.0, limit) as usize;
        let end = ((offset + width / 2.0).ceil() + 1.0).clamp(0.0, limit) as usize;
        Some(
            (first..end)
                .map(move |bin| (bin, right_of(bin) - right_of(bin + 1)))
                .filter(|&(_, share)| share > 0.0),
        )
    }

    /// Return `None` for nonfinite values or an invalid layout.
    pub(crate) fn position(self, value: f64) -> Option<HistogramBinPosition> {
        let Self {
            minimum,
            maximum,
            count,
            include_upper_edge,
        } = self;
        if count == 0
            || maximum <= minimum
            || !minimum.is_finite()
            || !maximum.is_finite()
            || !(maximum - minimum).is_finite()
            || !value.is_finite()
        {
            return None;
        }
        if value < minimum {
            return Some(HistogramBinPosition::Underflow);
        }
        if value >= maximum {
            return Some(if value == maximum && include_upper_edge {
                HistogramBinPosition::InRange(count - 1)
            } else {
                HistogramBinPosition::Overflow
            });
        }
        // The direct estimate can round across a published edge, for example when
        // `value - minimum` cancels. Move to the bin whose edges enclose the value;
        // `edge(0) <= value < edge(count)` bounds both searches.
        let mut index =
            (((value - minimum) / (maximum - minimum) * count as f64) as usize).min(count - 1);
        while value < self.edge(index) {
            index -= 1;
        }
        while value >= self.edge(index + 1) {
            index += 1;
        }
        Some(HistogramBinPosition::InRange(index))
    }

    /// Record the normalized distances from `value`, classified at `position`, to every edge of
    /// its bin that separates values attainable in `domain`, in units of the uniform bin width.
    /// Flow bins have the single edge `minimum` or `maximum`.
    ///
    /// Classification compares the binary64 rounding of `value` with the published edges;
    /// the distances use `value` itself, the exact published edges and the exact width.
    /// A nonfinite `value` has no distance.
    pub(crate) fn record_boundary_distances<Scalar: ObservableScalar>(
        self,
        value: &Scalar,
        position: HistogramBinPosition,
        domain: ValueDomain,
        margin: &mut BoundaryMargin<Scalar>,
    ) {
        if !value.is_finite() {
            return;
        }
        let edges = match position {
            HistogramBinPosition::Underflow => 0..=0,
            HistogramBinPosition::InRange(index) => index..=index + 1,
            HistogramBinPosition::Overflow => self.count..=self.count,
        };
        // Edges are finite binary64 settings, so their rational values are exact.
        let exact = |edge: f64| Rational::try_from(edge).expect("histogram edges are finite");
        let width = (exact(self.maximum) - exact(self.minimum)) / &Rational::from(self.count);
        margin.include(
            edges
                .map(|index| (index, self.edge(index)))
                .filter(|&(index, edge)| {
                    // Only a closed upper edge classifies its own value with the bin below it.
                    domain.separates(edge, index == self.count && self.include_upper_edge)
                })
                .map(|(_, edge)| BoundaryMargin::distance(value, &exact(edge), &width)),
        );
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct HistogramBinGeometry {
    pub(crate) x_min: Option<f64>,
    pub(crate) x_max: Option<f64>,
    pub(crate) bin_id: Option<isize>,
}

impl HistogramGeometry {
    pub(crate) fn new(
        kind: HistogramSnapshotKind,
        minimum: f64,
        maximum: f64,
        count: usize,
        discrete_minimum: Option<isize>,
    ) -> Result<Self> {
        validate_bin_count(count)?;
        match kind {
            HistogramSnapshotKind::Continuous => {
                if !minimum.is_finite()
                    || !maximum.is_finite()
                    || minimum >= maximum
                    || !(maximum - minimum).is_finite()
                {
                    return Err(ObservableError::InvalidDefinition(
                        "invalid continuous histogram geometry".into(),
                    ));
                }
                Ok(Self(HistogramDomain::Continuous(ContinuousBinning::new(
                    minimum, maximum, count,
                ))))
            }
            HistogramSnapshotKind::Discrete => {
                let minimum = discrete_minimum.ok_or_else(|| {
                    ObservableError::InvalidDefinition(
                        "discrete histogram has no minimum identifier".into(),
                    )
                })?;
                discrete_max_bin_id(minimum, count)?;
                Ok(Self(HistogramDomain::Discrete { minimum, count }))
            }
        }
    }

    pub(crate) fn numeric_bounds(self) -> (f64, f64) {
        match self.0 {
            HistogramDomain::Continuous(binning) => (binning.minimum, binning.maximum),
            HistogramDomain::Discrete { minimum, count } => (
                minimum as f64,
                discrete_max_bin_id(minimum, count).expect("validated discrete geometry") as f64
                    + 1.0,
            ),
        }
    }

    pub(crate) fn continuous_bounds(self) -> (Option<f64>, Option<f64>) {
        match self.0 {
            HistogramDomain::Continuous(binning) => (Some(binning.minimum), Some(binning.maximum)),
            HistogramDomain::Discrete { .. } => (None, None),
        }
    }

    pub(crate) fn canonical_index(self, identifier: isize) -> Option<CanonicalBinIndex> {
        let HistogramDomain::Discrete { minimum, count } = self.0 else {
            return None;
        };
        let index = identifier.abs_diff(minimum);
        (identifier >= minimum && index < count).then_some(CanonicalBinIndex::new(index))
    }

    #[inline]
    pub(crate) fn bin(self, position: HistogramBinPosition) -> HistogramBinGeometry {
        let (x_min, x_max, bin_id) = match (self.0, position) {
            (HistogramDomain::Continuous(binning), HistogramBinPosition::InRange(index)) => (
                Some(binning.edge(index)),
                Some(binning.edge(index + 1)),
                None,
            ),
            (HistogramDomain::Continuous(binning), HistogramBinPosition::Underflow) => {
                (None, Some(binning.minimum), None)
            }
            (HistogramDomain::Continuous(binning), HistogramBinPosition::Overflow) => {
                (Some(binning.maximum), None, None)
            }
            (HistogramDomain::Discrete { minimum, .. }, HistogramBinPosition::InRange(index)) => {
                (None, None, Some(minimum + index as isize))
            }
            (
                HistogramDomain::Discrete { .. },
                HistogramBinPosition::Underflow | HistogramBinPosition::Overflow,
            ) => (None, None, None),
        };
        HistogramBinGeometry {
            x_min,
            x_max,
            bin_id,
        }
    }
}

impl HistogramBinGeometry {
    pub(crate) fn matches(self, bin: &HistogramBinSnapshot) -> bool {
        self.x_min == bin.x_min && self.x_max == bin.x_max && self.bin_id == bin.bin_id
    }
}

/// Position in a snapshot's displayed bin order, which may be value-sorted.
/// Bounds are checked by the histogram receiving the index.
///
/// ```
/// use feynkit_observables::{CanonicalBinIndex, DisplayBinIndex};
/// let display = DisplayBinIndex::new(2);
/// let canonical = CanonicalBinIndex::new(0);
/// assert_eq!(display.index(), 2);
/// assert_eq!(canonical.index(), 0);
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct DisplayBinIndex(usize);

impl DisplayBinIndex {
    /// Label a display position; see the type-level example.
    pub const fn new(index: usize) -> Self {
        Self(index)
    }

    /// Return the display position; see the type-level example.
    pub const fn index(self) -> usize {
        self.0
    }
}

/// Position in ascending canonical bin order, independent of display sorting.
/// Bounds are checked by the histogram receiving the index.
/// See [`DisplayBinIndex`] for an example distinguishing both index domains.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct CanonicalBinIndex(usize);

impl CanonicalBinIndex {
    /// Label a canonical position; see [`DisplayBinIndex`] for an example.
    pub const fn new(index: usize) -> Self {
        Self(index)
    }

    /// Return the canonical position; see [`DisplayBinIndex`] for an example.
    pub const fn index(self) -> usize {
        self.0
    }
}

pub(crate) fn resolve_discrete_histogram_layout(
    quantities: &QuantitiesSettings,
    quantity_settings: &QuantitySettings,
    observable_name: &str,
    histogram: &DiscreteHistogramSettings,
    selection_names: &[String],
    selector_settings: &SelectorsSettings,
    process_info: Option<&HistogramProcessInfo>,
) -> Result<(isize, isize, Vec<Option<String>>)> {
    let graph_group_context = resolve_graph_group_context(
        observable_name,
        selection_names,
        selector_settings,
        quantities,
        process_info,
    )?;
    let (min_bin_id, max_bin_id) = match histogram.domain {
        DiscreteBinDomainSettings::ExplicitRange { min, max } => (min, max),
        DiscreteBinDomainSettings::SingleBin {} => (0, 0),
        DiscreteBinDomainSettings::GraphIds {} => {
            let info = process_info.ok_or_else(|| {
                ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses GraphIds but no process information is available.",
                    observable_name
                ))
            })?;
            if info.graph_names.is_empty() {
                return Err(ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses GraphIds but the process exposes no graphs.",
                    observable_name
                )));
            }
            (0, info.graph_names.len() as isize - 1)
        }
        DiscreteBinDomainSettings::GraphGroupIds {} => {
            let info = process_info.ok_or_else(|| {
                ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses GraphGroupIds but no process information is available.",
                    observable_name
                ))
            })?;
            if info.graph_group_master_names.is_empty() {
                return Err(ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses GraphGroupIds but the process exposes no graph groups.",
                    observable_name
                )));
            }
            (0, info.graph_group_master_names.len() as isize - 1)
        }
        DiscreteBinDomainSettings::OrientationIds {} => {
            let info = process_info.ok_or_else(|| {
                ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses OrientationIds but no process information is available.",
                    observable_name
                ))
            })?;
            let group_id = graph_group_context.ok_or_else(|| {
                ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses OrientationIds but no singleton graph-group context could be resolved from its selections.",
                    observable_name
                ))
            })?;
            let labels = info.orientation_labels_by_group.get(group_id).ok_or_else(|| {
                ObservableError::InvalidDefinition(format!(
                    "Observable '{}' resolved graph-group {} for OrientationIds, but no orientation metadata is available.",
                    observable_name,
                    group_id
                ))
            })?;
            (0, labels.len() as isize - 1)
        }
        DiscreteBinDomainSettings::SamplingChannelIds {} => {
            let info = process_info.ok_or_else(|| {
                ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses SamplingChannelIds but no process information is available.",
                    observable_name
                ))
            })?;
            let group_id = graph_group_context.ok_or_else(|| {
                ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses SamplingChannelIds but no singleton graph-group context could be resolved from its selections.",
                    observable_name
                ))
            })?;
            let labels = info.sampling_channel_labels_by_group.get(group_id).ok_or_else(|| {
                ObservableError::InvalidDefinition(format!(
                    "Observable '{}' resolved graph-group {} for SamplingChannelIds, but no sampling-channel metadata is available.",
                    observable_name,
                    group_id
                ))
            })?;
            (0, labels.len() as isize - 1)
        }
        DiscreteBinDomainSettings::Moments {} => {
            let basis = quantity_settings.moment_basis().ok_or_else(|| {
                ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses the moments domain, but its quantity does not compute moments.",
                    observable_name
                ))
            })?;
            let max_bin_id = isize::try_from(basis.moment_count()).map_err(|_| {
                ObservableError::InvalidDefinition(format!(
                    "Observable '{}' has more moments than representable bin identifiers.",
                    observable_name
                ))
            })? - 1;
            (0, max_bin_id)
        }
    };
    if max_bin_id < min_bin_id {
        return Err(ObservableError::InvalidDefinition(format!(
            "Observable '{}' has an invalid discrete histogram range [{}, {}].",
            observable_name, min_bin_id, max_bin_id
        )));
    }
    let n_bins = discrete_bin_count(min_bin_id, max_bin_id)?;
    let bin_labels = match histogram.labels.as_ref() {
        None => {
            if matches!(quantity_settings, QuantitySettings::Integral {}) && n_bins == 1 {
                vec![Some("total integral".to_string())]
            } else {
                let mut labels = Vec::new();
                labels.try_reserve_exact(n_bins).map_err(|error| {
                    ObservableError::InvalidDefinition(format!(
                        "cannot allocate discrete labels: {error}"
                    ))
                })?;
                labels.resize(n_bins, None);
                labels
            }
        }
        Some(DiscreteBinLabelsSettings::Custom { labels }) => {
            if labels.len() != n_bins {
                return Err(ObservableError::InvalidDefinition(format!(
                    "Observable '{}' defines {} discrete labels for {} bins.",
                    observable_name,
                    labels.len(),
                    n_bins
                )));
            }
            labels.iter().cloned().map(Some).collect()
        }
        Some(DiscreteBinLabelsSettings::BinId) => {
            let mut labels = Vec::new();
            labels.try_reserve_exact(n_bins).map_err(|error| {
                ObservableError::InvalidDefinition(format!(
                    "cannot allocate discrete labels: {error}"
                ))
            })?;
            labels.extend((min_bin_id..=max_bin_id).map(|bin_id| Some(format!("#{bin_id}"))));
            labels
        }
        Some(DiscreteBinLabelsSettings::GraphName) => {
            if !matches!(quantity_settings, QuantitySettings::GraphId {}) {
                return Err(ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses GraphName labels, but its quantity is not graph_id.",
                    observable_name
                )));
            }
            let info = process_info.ok_or_else(|| {
                ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses GraphName labels but no process information is available.",
                    observable_name
                ))
            })?;
            info.graph_names.iter().cloned().map(Some).collect()
        }
        Some(DiscreteBinLabelsSettings::GraphGroupMasterName) => {
            if !matches!(quantity_settings, QuantitySettings::GraphGroupId {}) {
                return Err(ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses GraphGroupMasterName labels, but its quantity is not graph_group_id.",
                    observable_name
                )));
            }
            let info = process_info.ok_or_else(|| {
                ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses GraphGroupMasterName labels but no process information is available.",
                    observable_name
                ))
            })?;
            info.graph_group_master_names
                .iter()
                .cloned()
                .map(Some)
                .collect()
        }
        Some(DiscreteBinLabelsSettings::Orientation) => {
            if !matches!(quantity_settings, QuantitySettings::OrientationId {}) {
                return Err(ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses Orientation labels, but its quantity is not orientation_id.",
                    observable_name
                )));
            }
            let info = process_info.ok_or_else(|| {
                ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses Orientation labels but no process information is available.",
                    observable_name
                ))
            })?;
            let group_id = graph_group_context.ok_or_else(|| {
                ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses Orientation labels but no singleton graph-group context could be resolved from its selections.",
                    observable_name
                ))
            })?;
            info.orientation_labels_by_group
                .get(group_id)
                .ok_or_else(|| {
                    ObservableError::InvalidDefinition(format!(
                        "Observable '{}' resolved graph group {} for Orientation labels, but the process only exposes {} graph groups.",
                        observable_name,
                        group_id,
                        info.orientation_labels_by_group.len()
                    ))
                })?
                .iter()
                .cloned()
                .map(Some)
                .collect()
        }
        Some(DiscreteBinLabelsSettings::SamplingChannelEdgeIds) => {
            if !matches!(quantity_settings, QuantitySettings::SamplingChannelId {}) {
                return Err(ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses SamplingChannelEdgeIds labels, but its quantity is not sampling_channel_id.",
                    observable_name
                )));
            }
            let info = process_info.ok_or_else(|| {
                ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses SamplingChannelEdgeIds labels but no process information is available.",
                    observable_name
                ))
            })?;
            let group_id = graph_group_context.ok_or_else(|| {
                ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses SamplingChannelEdgeIds labels but no singleton graph-group context could be resolved from its selections.",
                    observable_name
                ))
            })?;
            info.sampling_channel_labels_by_group
                .get(group_id)
                .ok_or_else(|| {
                    ObservableError::InvalidDefinition(format!(
                        "Observable '{}' resolved graph group {} for SamplingChannelEdgeIds labels, but the process only exposes {} graph groups.",
                        observable_name,
                        group_id,
                        info.sampling_channel_labels_by_group.len()
                    ))
                })?
                .iter()
                .cloned()
                .map(Some)
                .collect()
        }
    };
    if bin_labels.len() != n_bins {
        return Err(ObservableError::InvalidDefinition(format!(
            "Observable '{}' resolved {} labels for {} discrete bins.",
            observable_name,
            bin_labels.len(),
            n_bins
        )));
    }
    Ok((min_bin_id, max_bin_id, bin_labels))
}

pub(crate) fn resolve_graph_group_context(
    observable_name: &str,
    selection_names: &[String],
    selector_settings: &SelectorsSettings,
    quantities: &QuantitiesSettings,
    process_info: Option<&HistogramProcessInfo>,
) -> Result<Option<usize>> {
    let mut resolved = None;
    for selection_name in selection_names {
        let Some(selector) = selector_settings.get(selection_name) else {
            return Err(ObservableError::InvalidDefinition(format!(
                "Observable '{}' references unknown selector '{}'",
                observable_name, selection_name
            )));
        };
        let quantity = quantities.get(&selector.quantity).ok_or_else(|| {
            ObservableError::InvalidDefinition(format!(
                "Observable '{}' selection '{}' references unknown quantity '{}'",
                observable_name, selection_name, selector.quantity
            ))
        })?;
        let candidate = graph_group_context_candidate(
            observable_name,
            selection_name,
            selector,
            quantity,
            process_info,
        )?;
        if let Some(candidate) = candidate {
            if let Some(existing) = resolved
                && existing != candidate
            {
                return Err(ObservableError::InvalidDefinition(format!(
                    "Observable '{}' resolves conflicting graph-group contexts {} and {} from its selections.",
                    observable_name, existing, candidate
                )));
            }
            resolved = Some(candidate);
        }
    }

    if resolved.is_none()
        && let Some(info) = process_info
        && info.graph_group_master_names.len() == 1
    {
        resolved = Some(0);
    }

    Ok(resolved)
}

fn graph_group_context_candidate(
    observable_name: &str,
    selection_name: &str,
    selector: &SelectorSettings,
    quantity: &QuantitySettings,
    process_info: Option<&HistogramProcessInfo>,
) -> Result<Option<usize>> {
    let SelectorDefinitionSettings::DiscreteRange(DiscreteRangeSelectorSettings {
        min: Some(min),
        max: Some(max),
    }) = &selector.selector
    else {
        return Ok(None);
    };
    if min != max {
        return Ok(None);
    }

    match quantity {
        QuantitySettings::GraphGroupId {} => {
            let group_id = singleton_selector_index(
                observable_name,
                selection_name,
                "graph_group_id",
                *min,
                process_info.map(|info| info.graph_group_master_names.len()),
            )?;
            Ok(Some(group_id))
        }
        QuantitySettings::GraphId {} => {
            let info = process_info.ok_or_else(|| {
                ObservableError::InvalidDefinition(format!(
                    "Observable '{}' needs process information to map selector '{}' graph_id={} to a graph group.",
                    observable_name,
                    selection_name,
                    min
                ))
            })?;
            let graph_id = singleton_selector_index(
                observable_name,
                selection_name,
                "graph_id",
                *min,
                Some(info.graph_to_group_id.len()),
            )?;
            Ok(info.graph_to_group_id.get(graph_id).copied())
        }
        _ => Ok(None),
    }
}

fn singleton_selector_index(
    observable_name: &str,
    selection_name: &str,
    quantity_label: &str,
    value: isize,
    upper_bound: Option<usize>,
) -> Result<usize> {
    let index = usize::try_from(value).map_err(|_| {
        ObservableError::InvalidDefinition(format!(
            "Observable '{}' resolves selector '{}' {}={} as graph-group context, but the value must be non-negative.",
            observable_name,
            selection_name,
            quantity_label,
            value
        ))
    })?;
    if let Some(upper_bound) = upper_bound
        && index >= upper_bound
    {
        return Err(ObservableError::InvalidDefinition(format!(
            "Observable '{}' resolves selector '{}' {}={} as graph-group context, but the process only exposes {} valid values.",
            observable_name, selection_name, quantity_label, value, upper_bound
        )));
    }
    Ok(index)
}

/// Canonical bin position, ordered from underflow through in-range bins to overflow.
/// In-range indices are zero-based and independent of any display sorting.
/// See [`crate::EventClassifier::classify`] for event classification.
#[derive(Debug, Clone, Copy, Eq, Ord, PartialEq, PartialOrd, Hash)]
pub enum HistogramBinPosition {
    Underflow,
    InRange(usize),
    Overflow,
}

impl HistogramBinPosition {
    /// Return the typed canonical index, or `None` for flow bins.
    ///
    /// ```
    /// use feynkit_observables::{CanonicalBinIndex, HistogramBinPosition};
    /// assert_eq!(HistogramBinPosition::InRange(2).canonical_index(), Some(CanonicalBinIndex::new(2)));
    /// assert_eq!(HistogramBinPosition::Underflow.canonical_index(), None);
    /// ```
    pub fn canonical_index(self) -> Option<CanonicalBinIndex> {
        match self {
            Self::InRange(index) => Some(CanonicalBinIndex::new(index)),
            Self::Underflow | Self::Overflow => None,
        }
    }
}

pub(crate) fn histogram_bin_position_discrete(
    value: isize,
    min_bin_id: isize,
    num_bins: usize,
) -> HistogramBinPosition {
    if value < min_bin_id {
        HistogramBinPosition::Underflow
    } else {
        let index = value.abs_diff(min_bin_id);
        if index < num_bins {
            HistogramBinPosition::InRange(index)
        } else {
            HistogramBinPosition::Overflow
        }
    }
}

pub(crate) fn sort_discrete_snapshot_bins(
    bins: &mut [HistogramBinSnapshot],
    ordering: DiscreteBinOrdering,
    sample_count: usize,
) {
    bins.sort_by(|lhs, rhs| {
        let base = match ordering {
            DiscreteBinOrdering::AscendingBinId => Ordering::Equal,
            DiscreteBinOrdering::ValueDescending => rhs
                .average(sample_count)
                .partial_cmp(&lhs.average(sample_count))
                .unwrap_or(Ordering::Equal),
            DiscreteBinOrdering::AbsValueDescending => rhs
                .average(sample_count)
                .abs()
                .partial_cmp(&lhs.average(sample_count).abs())
                .unwrap_or(Ordering::Equal),
        };
        if base == Ordering::Equal {
            lhs.bin_id
                .unwrap_or_default()
                .cmp(&rhs.bin_id.unwrap_or_default())
        } else {
            base
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shared_geometry_projects_single_bin_flows_and_extreme_categories() {
        assert!(
            HistogramGeometry::new(HistogramSnapshotKind::Continuous, -1.0, 1.0, 0, None).is_err()
        );
        let continuous =
            HistogramGeometry::new(HistogramSnapshotKind::Continuous, -1.0, 1.0, 1, None).unwrap();
        assert_eq!(
            continuous.bin(HistogramBinPosition::InRange(0)),
            HistogramBinGeometry {
                x_min: Some(-1.0),
                x_max: Some(1.0),
                bin_id: None
            }
        );
        assert_eq!(
            continuous.bin(HistogramBinPosition::Underflow),
            HistogramBinGeometry {
                x_min: None,
                x_max: Some(-1.0),
                bin_id: None
            }
        );
        assert_eq!(
            continuous.bin(HistogramBinPosition::Overflow),
            HistogramBinGeometry {
                x_min: Some(1.0),
                x_max: None,
                bin_id: None
            }
        );
        for identifier in [isize::MIN, isize::MAX] {
            let discrete = HistogramGeometry::new(
                HistogramSnapshotKind::Discrete,
                0.0,
                0.0,
                1,
                Some(identifier),
            )
            .unwrap();
            assert_eq!(
                discrete.canonical_index(identifier),
                Some(CanonicalBinIndex::new(0))
            );
            assert_eq!(
                discrete.bin(HistogramBinPosition::InRange(0)),
                HistogramBinGeometry {
                    x_min: None,
                    x_max: None,
                    bin_id: Some(identifier)
                }
            );
            for flow in [
                HistogramBinPosition::Underflow,
                HistogramBinPosition::Overflow,
            ] {
                assert_eq!(
                    discrete.bin(flow),
                    HistogramBinGeometry {
                        x_min: None,
                        x_max: None,
                        bin_id: None
                    }
                );
            }
        }
    }

    #[test]
    fn continuous_predecessor_of_upper_edge_stays_in_range() {
        let binning = ContinuousBinning::new(-1.0, 1.0, 2);
        assert_eq!(
            binning.position(1.0_f64.next_down()),
            Some(HistogramBinPosition::InRange(1))
        );
        assert_eq!(binning.position(1.0), Some(HistogramBinPosition::Overflow));
    }

    #[test]
    fn continuous_edges_preserve_endpoints_without_overflow() {
        let binning = ContinuousBinning::new(-1e308, 0.0, 3);
        assert_eq!(binning.edge(0), -1e308);
        assert_eq!(binning.edge(3), 0.0);
        assert!(binning.edge(2).is_finite());
    }

    #[test]
    fn continuous_lookup_agrees_with_published_interior_edges() {
        // `value - minimum` rounds to the full half-width, but the value is backward.
        let symmetric = ContinuousBinning::new(-1.0, 1.0, 2);
        assert_eq!(
            symmetric.position(-(2.0_f64.powi(-55))),
            Some(HistogramBinPosition::InRange(0))
        );
        assert_eq!(
            symmetric.position(0.0),
            Some(HistogramBinPosition::InRange(1))
        );
        assert_eq!(
            symmetric.position(-0.0),
            Some(HistogramBinPosition::InRange(1))
        );
        // The direct estimate of the published edge `15 / 22` is 14.999999999999998.
        let unit = ContinuousBinning::new(0.0, 1.0, 22);
        assert_eq!(unit.edge(15), 15.0 / 22.0);
        assert_eq!(
            unit.position(15.0 / 22.0),
            Some(HistogramBinPosition::InRange(15))
        );

        for (minimum, maximum, count) in [
            (-1.0, 1.0, 2),
            (0.0, 1.0, 22),
            (-3.0, 7.0, 17),
            (0.1, 0.7, 1000),
            (-8e307, 8e307, 9),
            (-1e308, 0.0, 3),
            (1e16, 1e16 + 64.0, 8),
            (-5e-324, 5e-324, 2),
        ] {
            let binning = ContinuousBinning::new(minimum, maximum, count);
            for index in 0..count {
                let lower = binning.edge(index);
                let upper = binning.edge(index + 1);
                if lower == upper {
                    continue;
                }
                assert_eq!(
                    binning.position(lower),
                    Some(HistogramBinPosition::InRange(index)),
                    "edge {index} of [{minimum}, {maximum}) / {count}"
                );
                assert_eq!(
                    binning.position(upper.next_down()),
                    Some(HistogramBinPosition::InRange(index)),
                    "predecessor of edge {} of [{minimum}, {maximum}) / {count}",
                    index + 1
                );
            }
        }
    }

    #[test]
    fn discrete_extreme_ids_do_not_overflow() {
        for minimum in [isize::MIN, isize::MAX] {
            assert_eq!(discrete_bin_count(minimum, minimum).unwrap(), 1);
            assert_eq!(discrete_max_bin_id(minimum, 1).unwrap(), minimum);
            assert_eq!(
                histogram_bin_position_discrete(minimum, minimum, 1),
                HistogramBinPosition::InRange(0)
            );
        }
        assert_eq!(
            histogram_bin_position_discrete(isize::MAX, isize::MIN, 1),
            HistogramBinPosition::Overflow
        );
        assert_eq!(
            histogram_bin_position_discrete(isize::MIN, isize::MAX, 1),
            HistogramBinPosition::Underflow
        );
        assert!(discrete_max_bin_id(isize::MAX, 2).is_err());
        assert!(discrete_max_bin_id(0, 0).is_err());
    }

    #[test]
    fn unsupported_counts_and_ranges_fail_before_allocation() {
        for count in [0, usize::MAX, isize::MAX as usize] {
            assert!(validate_bin_count(count).is_err());
        }
        for (minimum, maximum) in [(1, 0), (isize::MIN, isize::MAX), (0, isize::MAX)] {
            let histogram = DiscreteHistogramSettings {
                domain: DiscreteBinDomainSettings::ExplicitRange {
                    min: minimum,
                    max: maximum,
                },
                ..DiscreteHistogramSettings::default()
            };
            assert!(
                resolve_discrete_histogram_layout(
                    &QuantitiesSettings::new(),
                    &QuantitySettings::Integral {},
                    "extreme",
                    &histogram,
                    &[],
                    &SelectorsSettings::new(),
                    None,
                )
                .is_err()
            );
        }
    }
}
