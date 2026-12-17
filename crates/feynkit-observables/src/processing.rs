//! Compiled per-observable programs and sparse sample-local scratch space.

use crate::ObservableValueTransform;
use crate::binning;
use crate::binning::HistogramBinPosition;
use crate::clustering_registry::{ClusteringHandle, CompiledClusteringRegistry};
use crate::definition::HistogramDefinition;
use crate::events::{PreparedEvent, PreparedEventGroup, PreparedEventGroupList};
use crate::quantities;
use crate::quantities::{ObservableCoordinateKind, ObservableDefinition, ObservableEntries};
use crate::selectors::ConfiguredSelector;
use crate::sparse::{BinContribution, HistogramSample};
use crate::{
    EntrySelection, EventProcessingSettings, HistogramEstimator, HistogramProcessInfo,
    HistogramSettings, HistogramStatisticsSnapshot, ObservableBinEntry, ObservableCoordinate,
    ObservableError, ObservableScalar, ObservableSettings, QuantitiesSettings, Result,
    SelectorsSettings,
};
use serde::Serialize;
use std::collections::BTreeMap;

use crate::QuantitySettings;
#[derive(Debug, Clone)]
struct PendingBinContribution {
    value: f64,
    bin_index: usize,
    projected_weight: f64,
    mitigated: bool,
}

impl PendingBinContribution {
    /// Compensated sum preserves the small remainder of cancelling cut weights.
    /// If partial sums overflow, a power-of-two divisor leaves room for every term.
    fn cluster_mean(entries: &[Self], members: &[usize]) -> f64 {
        let sum = |divisor: f64| {
            let mut total = 0.0_f64;
            let mut correction = 0.0;
            for &index in members {
                let weight = entries[index].projected_weight / divisor;
                let next = total + weight;
                correction += if total.abs() >= weight.abs() {
                    (total - next) + weight
                } else {
                    (weight - next) + total
                };
                total = next;
            }
            total + correction
        };
        let count = members.len() as f64;
        let total = sum(1.0);
        if total.is_finite() {
            total / count
        } else {
            let divisor = members.len().next_power_of_two() as f64;
            sum(divisor) * (divisor / count)
        }
    }
}

#[derive(Debug, Clone, Default)]
pub(crate) struct GroupBinContribution {
    pub(crate) projected_weight: f64,
    pub(crate) entry_count: usize,
    pub(crate) mitigated_fill_count: usize,
    pub(crate) weighted_count: f64,
}

struct HistogramObservableConfig<'a> {
    definition: ObservableDefinition,
    selections: Vec<ConfiguredSelector>,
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
                // An edge ramp acts on single entries and needs no group-local clustering.
                if matches!(estimator, HistogramEstimator::ClusterMisbinning { .. })
                    && !supports_misbinning_mitigation
                {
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

    fn bin_coordinate<Scalar: ObservableScalar>(
        &self,
        coordinate: &ObservableCoordinate<Scalar>,
    ) -> Option<(f64, HistogramBinPosition)> {
        match coordinate {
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
        Some(self.classify_entries(entries))
    }

    fn classify_entries<Scalar: ObservableScalar>(
        &self,
        entries: ObservableEntries<Scalar>,
    ) -> Vec<ObservableBinEntry<Scalar>> {
        let selected = quantities::entry_selection_range(
            entries.len(),
            self.entry_selection,
            self.entry_index,
        );
        let mut classified = entries
            .into_iter()
            .skip(selected.start)
            .take(selected.len())
            .filter_map(|entry| {
                self.bin_coordinate(&entry.coordinate)
                    .map(|(_, position)| ObservableBinEntry {
                        position,
                        weight_modifier: entry.weight_modifier,
                    })
            })
            .collect::<Vec<_>>();
        classified.sort_by_key(|entry| entry.position);
        classified
    }
}

#[derive(Debug, Clone, Default)]
pub(crate) struct HistogramScratch {
    pending_contributions: Vec<PendingBinContribution>,
    grouped_contributions: BTreeMap<usize, GroupBinContribution>,
    sorted_entries: Vec<usize>,
    statistics: HistogramStatisticsSnapshot,
}

impl HistogramScratch {
    fn build_group_contributions<Scalar: ObservableScalar>(
        &mut self,
        observable: &HistogramObservable,
        event_group: &PreparedEventGroup<'_, Scalar>,
        coefficient: &Scalar,
    ) {
        self.pending_contributions.clear();
        let cluster = matches!(
            observable.histogram.estimator,
            HistogramEstimator::ClusterMisbinning { .. }
        );
        if cluster {
            self.pending_contributions.reserve(event_group.len());
        }
        let ramp = match observable.histogram.estimator {
            HistogramEstimator::EdgeRamp { width } => {
                Some((observable.histogram.continuous_binning(), width))
            }
            _ => None,
        };

        for event in event_group.iter() {
            let Some(entries) = observable.selected_event_entries(event) else {
                continue;
            };
            for entry in quantities::apply_entry_selection(
                &entries,
                observable.entry_selection,
                observable.entry_index,
            ) {
                let Some((value, bin_position)) = observable.bin_coordinate(&entry.coordinate)
                else {
                    self.statistics.nan_value_count += 1;
                    continue;
                };

                let projected_weight = (observable
                    .histogram
                    .phase
                    .project(&quantities::combined_entry_weight(event, entry))
                    * coefficient)
                    .to_f64();
                if !projected_weight.is_finite() {
                    self.statistics.nan_value_count += 1;
                    continue;
                }

                // An entry shared by a ramp counts once in every bin it reaches, so the
                // in-range count stays the sum of the in-range bins' entry counts.
                if let Some((binning, width)) = ramp
                    && let Some(shares) = binning.ramp_shares(value, width)
                {
                    for (index, share) in shares {
                        if index < observable.histogram.n_bins {
                            self.statistics.in_range_entry_count += 1;
                        }
                        let bin = self.grouped_contributions.entry(index).or_default();
                        bin.entry_count += 1;
                        bin.projected_weight += projected_weight * share;
                        bin.mitigated_fill_count += usize::from(share < 1.0);
                        bin.weighted_count += share;
                    }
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
                    let bin = self.grouped_contributions.entry(bin_index).or_default();
                    bin.entry_count += 1;
                    bin.weighted_count += 1.0;
                    bin.projected_weight += projected_weight;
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

    fn average_clusters(&mut self, span: f64, bin_count: f64, max_distance: f64) {
        let bin_width = span / bin_count;
        let entries = &mut self.pending_contributions;
        self.sorted_entries.clear();
        self.sorted_entries.extend(0..entries.len());
        self.sorted_entries.sort_unstable_by(|&left, &right| {
            entries[left]
                .value
                .total_cmp(&entries[right].value)
                .then(left.cmp(&right))
        });

        let mut start = 0;
        while start < entries.len() {
            let mut end = start + 1;
            while end < entries.len() {
                let left = entries[self.sorted_entries[end - 1]].value;
                let right = entries[self.sorted_entries[end]].value;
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
            let members = &self.sorted_entries[start..end];
            if members.len() > 1 {
                self.statistics.mitigated_cluster_count += 1;
                let mean = PendingBinContribution::cluster_mean(entries, members);
                for &index in members {
                    entries[index].projected_weight = mean;
                    entries[index].mitigated = true;
                }
            }
            start = end;
        }
    }

    pub(crate) fn process<Scalar: ObservableScalar>(
        &mut self,
        observable: &HistogramObservable,
        event_groups: &PreparedEventGroupList<'_, Scalar>,
        coefficient: &Scalar,
        observable_index: usize,
    ) -> HistogramSample {
        self.statistics = HistogramStatisticsSnapshot::default();
        self.grouped_contributions.clear();
        if coefficient != &coefficient.zero() {
            for event_group in event_groups {
                self.build_group_contributions(observable, event_group, coefficient);
                if let HistogramEstimator::ClusterMisbinning {
                    max_normalized_distance,
                } = observable.histogram.estimator
                    && self.pending_contributions.len() > 1
                {
                    self.average_clusters(
                        observable.histogram.x_max - observable.histogram.x_min,
                        observable.histogram.n_bins as f64,
                        max_normalized_distance,
                    );
                }
                for contribution in &self.pending_contributions {
                    let grouped = self
                        .grouped_contributions
                        .entry(contribution.bin_index)
                        .or_default();
                    grouped.projected_weight += contribution.projected_weight;
                    grouped.entry_count += 1;
                    grouped.mitigated_fill_count += usize::from(contribution.mitigated);
                    // Cluster averaging moves weight, not entries: each keeps a share of one.
                    grouped.weighted_count += 1.0;
                }
            }
        }
        let bins = self
            .grouped_contributions
            .iter()
            .map(|(&index, contribution)| BinContribution::new(index, contribution))
            .collect::<Vec<_>>();
        HistogramSample {
            observable_index,
            bins,
            statistics: self.statistics.clone(),
        }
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
        let classified = observable.classify_entries(entries);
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
