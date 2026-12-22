//! Compiled per-observable programs and sparse sample-local scratch space.

use crate::ObservableValueTransform;
use crate::binning;
use crate::binning::HistogramBinPosition;
use crate::boundaries::BoundaryMargin;
use crate::clustering_registry::{ClusteringHandle, CompiledClusteringRegistry};
use crate::compensated::{CompensatedSum, SampleBins};
use crate::definition::HistogramDefinition;
use crate::events::{PreparedEvent, PreparedEventGroup, PreparedEventGroupList};
use crate::quantities;
use crate::quantities::{
    EntrySource, ObservableCoordinateKind, ObservableDefinition, ObservableEntries,
};
use crate::selectors::ConfiguredSelector;
use crate::sparse::HistogramSample;
use crate::{
    EntrySelection, EventProcessingSettings, HistogramEstimator, HistogramProcessInfo,
    HistogramSettings, HistogramStatisticsSnapshot, ObservableBinEntry, ObservableCoordinate,
    ObservableEntry, ObservableError, ObservableScalar, ObservableSettings, QuantitiesSettings,
    Result, SelectorsSettings,
};
use serde::Serialize;
use std::collections::BTreeMap;
use std::mem;

use crate::QuantitySettings;

/// One weighted fill awaiting group-local misbinning mitigation. The coordinate is the
/// binary64 value used for binning; the weight keeps the precision of its event.
#[derive(Debug, Clone)]
struct PendingBinContribution<Scalar> {
    value: f64,
    bin_index: usize,
    projected_weight: Scalar,
    mitigated: bool,
}

impl<Scalar: ObservableScalar> PendingBinContribution<Scalar> {
    /// Mean weight of a nonempty cluster at event precision.
    /// Compensated sum preserves the small remainder of cancelling cut weights.
    /// If partial sums overflow, a power-of-two divisor leaves room for every term.
    /// Every member, the count and the divisor take the widest member precision, which a
    /// coarser member would otherwise round the mean to.
    fn cluster_mean(entries: &[Self], members: &[usize]) -> Scalar {
        let reference = members
            .iter()
            .map(|&index| &entries[index].projected_weight)
            .max_by_key(|weight| weight.get_precision())
            .expect("clusters are nonempty");
        let precision = reference.get_precision();
        let sum = |divisor: &Scalar| {
            let mut sum = CompensatedSum::new(reference.zero());
            for &index in members {
                let mut weight = entries[index].projected_weight.clone();
                weight.set_precision(precision);
                sum.add(&(weight / divisor));
            }
            sum.value()
        };
        let count = reference.from_usize(members.len());
        let total = sum(&reference.one());
        if total.is_finite() {
            total / count
        } else {
            let divisor = reference.from_usize(members.len().next_power_of_two());
            sum(&divisor) * (divisor / count)
        }
    }
}

struct HistogramObservableConfig<'a> {
    definition: ObservableDefinition,
    selections: Vec<ConfiguredSelector>,
    selection_names: Vec<String>,
    quantities: &'a QuantitiesSettings,
    quantity_settings: &'a QuantitySettings,
    observable_name: &'a str,
    settings: &'a ObservableSettings,
    selector_settings: &'a SelectorsSettings,
    process_info: Option<&'a HistogramProcessInfo>,
}

#[derive(Debug, Clone, Serialize)]
pub(crate) struct HistogramObservable {
    definition: ObservableDefinition,
    selections: Vec<ConfiguredSelector>,
    /// Configured names of `selections`, in the same order.
    #[serde(skip)]
    selection_names: Vec<String>,
    entry_selection: EntrySelection,
    entry_index: usize,
    pub(crate) histogram: HistogramDefinition,
}

impl HistogramObservable {
    pub(crate) fn estimate_semantics(&self) -> impl Serialize + '_ {
        (
            &self.definition,
            &self.selections,
            self.entry_selection,
            self.entry_index,
            self.histogram.estimator,
        )
    }

    pub(crate) fn from_settings(
        name: &str,
        settings: &ObservableSettings,
        processing_settings: &EventProcessingSettings,
        selector_registry: &BTreeMap<String, ConfiguredSelector>,
        process_info: Option<&HistogramProcessInfo>,
        clustering_registry: &mut CompiledClusteringRegistry,
        default_clustered_pdgs: Option<&[isize]>,
    ) -> Result<Self> {
        let quantity = processing_settings
            .quantities
            .get(&settings.quantity)
            .ok_or_else(|| {
                ObservableError::InvalidDefinition(format!(
                    "Observable '{}' references unknown quantity '{}'",
                    name, settings.quantity
                ))
            })?;
        let selections = settings
            .selections
            .iter()
            .map(|selector_name| {
                selector_registry
                    .get(selector_name)
                    .cloned()
                    .ok_or_else(|| {
                        ObservableError::InvalidDefinition(format!(
                            "Observable '{}' references unknown selector '{}'",
                            name, selector_name
                        ))
                    })
            })
            .collect::<Result<Vec<_>>>()?;

        Self::new(HistogramObservableConfig {
            definition: ObservableDefinition::from_settings(
                quantity,
                clustering_registry,
                default_clustered_pdgs,
            )?,
            selections,
            selection_names: settings.selections.clone(),
            quantities: &processing_settings.quantities,
            quantity_settings: quantity,
            observable_name: name,
            settings,
            selector_settings: &processing_settings.selectors,
            process_info,
        })
    }

    fn new(config: HistogramObservableConfig<'_>) -> Result<Self> {
        let HistogramObservableConfig {
            definition,
            selections,
            selection_names,
            quantities,
            quantity_settings,
            observable_name,
            settings,
            selector_settings,
            process_info,
        } = config;
        let estimator = settings.estimator()?;
        let mut histogram = match (&settings.histogram, definition.coordinate_kind()) {
            (HistogramSettings::Continuous(histogram), ObservableCoordinateKind::Continuous) => {
                let supports_misbinning_mitigation = definition.supports_misbinning_mitigation();
                if estimator != HistogramEstimator::Unmodified && !supports_misbinning_mitigation {
                    return Err(ObservableError::InvalidDefinition(format!(
                        "Observable '{}' does not support misbinning mitigation.",
                        observable_name
                    )));
                }
                HistogramDefinition::continuous(
                    histogram
                        .title
                        .clone()
                        .unwrap_or_else(|| observable_name.to_string()),
                    histogram,
                    settings.phase,
                    settings.value_transform,
                    supports_misbinning_mitigation,
                )
            }
            (HistogramSettings::Discrete(histogram), ObservableCoordinateKind::Discrete) => {
                if settings.value_transform != ObservableValueTransform::Identity {
                    return Err(ObservableError::InvalidDefinition(format!(
                        "Observable '{}' uses a discrete histogram, so value_transform must stay identity.",
                        observable_name
                    )));
                }
                if quantity_settings.moment_basis().is_some()
                    && settings.entry_selection != EntrySelection::All
                {
                    return Err(ObservableError::InvalidDefinition(format!(
                        "Observable '{}' fills every moment of each selected object, so entry_selection must stay all.",
                        observable_name
                    )));
                }
                let (min_bin_id, max_bin_id, bin_labels) =
                    binning::resolve_discrete_histogram_layout(
                        quantities,
                        quantity_settings,
                        observable_name,
                        histogram,
                        &settings.selections,
                        selector_settings,
                        process_info,
                    )?;
                HistogramDefinition::discrete(
                    histogram
                        .title
                        .clone()
                        .unwrap_or_else(|| observable_name.to_string()),
                    histogram,
                    settings.phase,
                    min_bin_id,
                    max_bin_id,
                    bin_labels,
                )?
            }
            (HistogramSettings::Continuous(_), ObservableCoordinateKind::Discrete) => {
                return Err(ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses a discrete quantity and therefore requires a discrete histogram definition.",
                    observable_name
                )));
            }
            (HistogramSettings::Discrete(_), ObservableCoordinateKind::Continuous) => {
                return Err(ObservableError::InvalidDefinition(format!(
                    "Observable '{}' uses a continuous quantity and therefore requires a continuous histogram definition.",
                    observable_name
                )));
            }
        };
        histogram.configure(settings.covariance, estimator)?;
        Ok(Self {
            definition,
            selections,
            selection_names,
            entry_selection: settings.entry_selection,
            entry_index: settings.entry_index,
            histogram,
        })
    }

    pub(crate) fn required_clustering_handles(
        &self,
    ) -> impl Iterator<Item = ClusteringHandle> + '_ {
        self.definition
            .required_clustering_handle()
            .into_iter()
            .chain(
                self.selections
                    .iter()
                    .filter_map(ConfiguredSelector::required_clustering_handle),
            )
    }

    fn selected_event_entries<Scalar: ObservableScalar>(
        &self,
        event: &PreparedEvent<'_, Scalar>,
    ) -> Option<ObservableEntries<Scalar>> {
        if self
            .selections
            .iter()
            .any(|selector| !selector.passes_prepared_event(event))
        {
            return None;
        }
        Some(self.definition.process_event(event))
    }

    /// The binned coordinate of an entry, or `None` for a nonfinite transformed
    /// coordinate or weight modifier. Weighted accumulation counts such entries
    /// in `nan_value_count`; classification omits them.
    fn bin_entry<Scalar: ObservableScalar>(
        &self,
        entry: &ObservableEntry<Scalar>,
    ) -> Option<(f64, HistogramBinPosition)> {
        if !entry.has_finite_weight_modifier() {
            return None;
        }
        match &entry.coordinate {
            ObservableCoordinate::Continuous(entry_value) => {
                let transformed =
                    quantities::transform_value(entry_value, self.histogram.value_transform);
                let value = transformed.to_f64();
                if !value.is_finite() {
                    return None;
                }
                self.histogram
                    .continuous_binning()
                    .position(value)
                    .map(|position| (value, position))
            }
            ObservableCoordinate::Discrete(bin_id) => Some((
                *bin_id as f64,
                binning::histogram_bin_position_discrete(
                    *bin_id,
                    self.histogram
                        .discrete_min_bin_id
                        .expect("compiled discrete histogram has a minimum bin identifier"),
                    self.histogram.n_bins,
                ),
            )),
        }
    }

    pub(crate) fn classify_event<Scalar: ObservableScalar>(
        &self,
        event: &PreparedEvent<'_, Scalar>,
    ) -> Option<Vec<ObservableBinEntry<Scalar>>> {
        let entries = self.selected_event_entries(event)?;
        Some(self.classify_entries(entries, |_, _| {}))
    }

    /// As [`Self::classify_event`] for an event with the given global selection, adding to
    /// `margin` the distances to the bounds of every local selector not yet in
    /// `recorded_selectors`, which it joins, and, for a selected event, to every sharp edge of
    /// every classified bin.
    pub(crate) fn classify_event_with_margin<'observable, Scalar: ObservableScalar>(
        &'observable self,
        event: &PreparedEvent<'_, Scalar>,
        passes_global_selectors: bool,
        recorded_selectors: &mut Vec<&'observable str>,
        margin: &mut BoundaryMargin<Scalar>,
    ) -> Option<Vec<ObservableBinEntry<Scalar>>> {
        let mut selected = passes_global_selectors;
        for (selector, name) in self.selections.iter().zip(&self.selection_names) {
            if recorded_selectors.contains(&name.as_str()) {
                selected &= selector.passes_prepared_event(event);
            } else {
                recorded_selectors.push(name);
                selected &= selector.passes_with_margin(event, margin);
            }
        }
        if !selected {
            return None;
        }
        let evaluated = self.definition.process_event_with_sources(event);
        if evaluated.entries.iter().any(|entry| {
            matches!(&entry.coordinate, ObservableCoordinate::Continuous(value)
                if !value.is_finite())
        }) {
            margin.flag_nonfinite_coordinate();
        }
        let selected_start = quantities::entry_selection_range(
            evaluated.entries.len(),
            self.entry_selection,
            self.entry_index,
        )
        .start;
        let sources = &evaluated.sources[selected_start..];
        Some(
            self.classify_entries(evaluated.entries, |offset, entry| match entry {
                Some((coordinate, position)) => {
                    self.record_edge_distances(
                        event,
                        coordinate,
                        sources[offset],
                        position,
                        margin,
                    );
                }
                None => margin.flag_nonfinite_coordinate(),
            }),
        )
    }

    /// The selected entries with a bin, in canonical bin order. `inspect` sees every selected
    /// entry by its offset among them, with its coordinate and bin, or `None` without a finite
    /// transformed coordinate.
    fn classify_entries<Scalar: ObservableScalar>(
        &self,
        entries: ObservableEntries<Scalar>,
        mut inspect: impl FnMut(usize, Option<(&ObservableCoordinate<Scalar>, HistogramBinPosition)>),
    ) -> Vec<ObservableBinEntry<Scalar>> {
        let selected = quantities::entry_selection_range(
            entries.len(),
            self.entry_selection,
            self.entry_index,
        );
        let mut classified = Vec::with_capacity(selected.len());
        for (offset, entry) in entries
            .into_iter()
            .skip(selected.start)
            .take(selected.len())
            .enumerate()
        {
            let Some((_, position)) = self.bin_entry(&entry) else {
                inspect(offset, None);
                continue;
            };
            inspect(offset, Some((&entry.coordinate, position)));
            classified.push(ObservableBinEntry {
                position,
                weight_modifier: entry.weight_modifier,
            });
        }
        classified.sort_by_key(|entry| entry.position);
        classified
    }

    /// Record the distances of a classified coordinate to every sharp edge of its bin. Discrete
    /// categories have no continuous edges.
    fn record_edge_distances<Scalar: ObservableScalar>(
        &self,
        event: &PreparedEvent<'_, Scalar>,
        coordinate: &ObservableCoordinate<Scalar>,
        source: EntrySource,
        position: HistogramBinPosition,
        margin: &mut BoundaryMargin<Scalar>,
    ) {
        if let ObservableCoordinate::Continuous(value) = coordinate
            && let Some(quantity) = self.definition.boundary_quantity(event, source)
        {
            let value_transform = self.histogram.value_transform;
            self.histogram
                .continuous_binning()
                .record_boundary_distances(
                    &quantities::transform_value(value, value_transform),
                    position,
                    &quantity,
                    value_transform,
                    self.definition.value_domain().transformed(value_transform),
                    margin,
                );
        }
    }
}

/// One draw's fills of one histogram, summed per bin at event precision.
struct DrawFills<Scalar> {
    pending_contributions: Vec<PendingBinContribution<Scalar>>,
    bins: SampleBins<Scalar>,
    statistics: HistogramStatisticsSnapshot,
}

impl<Scalar: ObservableScalar> DrawFills<Scalar> {
    fn new() -> Self {
        Self {
            pending_contributions: Vec::new(),
            bins: SampleBins::default(),
            statistics: HistogramStatisticsSnapshot::default(),
        }
    }

    /// Fill one complete event group. With cluster mitigation its fills stay
    /// pending until [`Self::commit_clusters`].
    fn add_event_group(
        &mut self,
        observable: &HistogramObservable,
        event_group: &PreparedEventGroup<'_, Scalar>,
        coefficient: &Scalar,
    ) {
        let cluster = matches!(
            observable.histogram.estimator,
            HistogramEstimator::ClusterMisbinning { .. }
        );
        if cluster {
            self.pending_contributions.reserve(event_group.len());
        }

        for event in event_group.iter() {
            let Some(entries) = observable.selected_event_entries(event) else {
                continue;
            };
            for entry in quantities::apply_entry_selection(
                &entries,
                observable.entry_selection,
                observable.entry_index,
            ) {
                let Some((value, bin_position)) = observable.bin_entry(entry) else {
                    self.statistics.nan_value_count += 1;
                    continue;
                };

                let projected_weight = observable.histogram.phase.project_product(
                    event.weight(),
                    &entry.weight_modifier,
                    coefficient,
                );
                if !projected_weight.is_finite() {
                    self.statistics.nan_value_count += 1;
                    continue;
                }

                let bin_index = match bin_position {
                    HistogramBinPosition::Underflow => observable.histogram.n_bins,
                    HistogramBinPosition::Overflow => observable.histogram.n_bins + 1,
                    HistogramBinPosition::InRange(index) => {
                        self.statistics.in_range_entry_count += 1;
                        index
                    }
                };
                if !cluster {
                    self.bins.add_fill(bin_index, &projected_weight, false);
                } else {
                    self.pending_contributions.push(PendingBinContribution {
                        value,
                        bin_index,
                        projected_weight,
                        mitigated: false,
                    });
                }
            }
        }
    }

    /// Average the clusters of the pending event group and fill their bins.
    fn commit_clusters(
        &mut self,
        span: f64,
        bin_count: f64,
        max_distance: f64,
        sorted_entries: &mut Vec<usize>,
    ) {
        let bin_width = span / bin_count;
        let mut entries = mem::take(&mut self.pending_contributions);
        sorted_entries.clear();
        sorted_entries.extend(0..entries.len());
        sorted_entries.sort_unstable_by(|&left, &right| {
            entries[left]
                .value
                .total_cmp(&entries[right].value)
                .then(left.cmp(&right))
        });

        let mut start = 0;
        while start < entries.len() {
            let mut end = start + 1;
            while end < entries.len() {
                let left = entries[sorted_entries[end - 1]].value;
                let right = entries[sorted_entries[end]].value;
                let gap = right - left;
                let normalized_gap = if !gap.is_finite() {
                    (right / span - left / span) * bin_count
                } else if bin_width.is_normal() {
                    gap / bin_width
                } else {
                    (gap / span) * bin_count
                };
                if normalized_gap >= max_distance {
                    break;
                }
                end += 1;
            }
            let members = &sorted_entries[start..end];
            if members.len() > 1 {
                self.statistics.mitigated_cluster_count += 1;
                let mean = PendingBinContribution::cluster_mean(&entries, members);
                for &index in members {
                    entries[index].projected_weight = mean.clone();
                    entries[index].mitigated = true;
                }
            }
            start = end;
        }
        for entry in &entries {
            self.bins
                .add_fill(entry.bin_index, &entry.projected_weight, entry.mitigated);
        }
        entries.clear();
        self.pending_contributions = entries;
    }

    /// Round every bin's event-precision sum to binary64 once.
    fn into_sample(self, observable_index: usize) -> HistogramSample {
        HistogramSample {
            observable_index,
            bins: self.bins.to_contributions(),
            statistics: self.statistics,
        }
    }
}

/// Worker-local buffers that do not depend on the event precision of a draw.
#[derive(Debug, Clone, Default)]
pub(crate) struct HistogramScratch {
    sorted_entries: Vec<usize>,
}

impl HistogramScratch {
    pub(crate) fn process<Scalar: ObservableScalar>(
        &mut self,
        observable: &HistogramObservable,
        event_groups: &PreparedEventGroupList<'_, Scalar>,
        coefficient: &Scalar,
        observable_index: usize,
    ) -> HistogramSample {
        let mut fills = DrawFills::new();
        if coefficient != &coefficient.zero() {
            for event_group in event_groups {
                fills.add_event_group(observable, event_group, coefficient);
                if let HistogramEstimator::ClusterMisbinning {
                    max_normalized_distance,
                } = observable.histogram.estimator
                {
                    fills.commit_clusters(
                        observable.histogram.x_max - observable.histogram.x_min,
                        observable.histogram.n_bins as f64,
                        max_normalized_distance,
                        &mut self.sorted_entries,
                    );
                }
            }
        }
        fills.into_sample(observable_index)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{ObservableBundleDefinition, ObservableEntry};
    use numerica::domains::float::{Float, FloatLike};
    use serde_json::json;
    use spenso::algebra::complex::Complex;

    #[test]
    fn classified_entries_preserve_exact_signed_modifiers_and_stable_repeats() {
        let settings: EventProcessingSettings = serde_json::from_value(json!({
            "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
            "observables": {"x": {"quantity": "x", "x_min": 0.0, "x_max": 2.0, "n_bins": 2}}
        }))
        .unwrap();
        let definition = ObservableBundleDefinition::new(&settings).unwrap();
        let observable = &definition.compiled.histograms["x"];
        let one = Float::with_val(192, 1);
        let signed = -(one.clone() + one.from_usize(2).pow(100).inv());
        let entries = [
            (one.clone(), Complex::new(signed.clone(), one.clone())),
            (one.zero(), Complex::new(one.clone(), one.zero())),
            (one.clone(), Complex::new(one.clone(), -one.clone())),
        ]
        .into_iter()
        .map(|(coordinate, weight_modifier)| ObservableEntry {
            coordinate: ObservableCoordinate::Continuous(coordinate),
            weight_modifier,
        })
        .collect();
        let classified = observable.classify_entries(entries, |_, _| {});
        assert_eq!(
            classified
                .iter()
                .map(|entry| entry.position)
                .collect::<Vec<_>>(),
            [
                HistogramBinPosition::InRange(0),
                HistogramBinPosition::InRange(1),
                HistogramBinPosition::InRange(1),
            ]
        );
        assert_eq!(classified[1].weight_modifier.re, signed);
        assert_eq!(classified[1].weight_modifier.im, one);
        assert_eq!(classified[2].weight_modifier.re, one);
        assert_eq!(classified[2].weight_modifier.im, -one);
        assert_eq!(classified[1].weight_modifier.re.get_precision(), 192);
    }
}
