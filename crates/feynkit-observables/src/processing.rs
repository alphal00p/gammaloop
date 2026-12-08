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
    EntrySelection, EventProcessingSettings, HistogramProcessInfo, HistogramSettings,
    HistogramSnapshotKind, HistogramStatisticsSnapshot, ObservableBinEntry, ObservableCoordinate,
    ObservableError, ObservableScalar, ObservableSettings, QuantitiesSettings, Result,
    SelectorsSettings,
};
use serde::Serialize;
use std::cmp::Ordering;
use std::collections::BTreeMap;

use crate::QuantitySettings;
#[derive(Debug, Clone)]
struct PendingBinContribution {
    value: f64,
    bin_index: usize,
    projected_weight: f64,
    mitigated: bool,
}

#[derive(Debug, Clone, Default)]
pub(crate) struct GroupBinContribution {
    pub(crate) projected_weight: f64,
    pub(crate) entry_count: usize,
    pub(crate) mitigated_fill_count: usize,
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
    misbinning_max_normalized_distance: Option<f64>,
    pub(crate) histogram: HistogramDefinition,
}

impl HistogramObservable {
    pub(crate) fn estimate_semantics(&self) -> impl Serialize + '_ {
        (
            &self.definition,
            &self.selections,
            self.entry_selection,
            self.entry_index,
            self.misbinning_max_normalized_distance,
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
        let mut histogram = match (&settings.histogram, definition.coordinate_kind()) {
            (HistogramSettings::Continuous(histogram), ObservableCoordinateKind::Continuous) => {
                let supports_misbinning_mitigation = definition.supports_misbinning_mitigation();
                if settings.misbinning_max_normalized_distance.is_some()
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
                if settings.misbinning_max_normalized_distance.is_some() {
                    return Err(ObservableError::InvalidDefinition(format!(
                        "Observable '{}' uses a discrete histogram, so misbinning mitigation is not supported.",
                        observable_name
                    )));
                }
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
        histogram.configure(
            settings.covariance,
            settings.local_smoothing,
            settings.misbinning_max_normalized_distance,
        )?;
        Ok(Self {
            definition,
            selections,
            entry_selection: settings.entry_selection,
            entry_index: settings.entry_index,
            misbinning_max_normalized_distance: settings.misbinning_max_normalized_distance,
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
                if self.histogram.value_transform == ObservableValueTransform::Identity
                    && self.definition.continuous_closed_upper_endpoint()
                        == Some(self.histogram.x_max)
                    && value == self.histogram.x_max
                {
                    return Some((
                        value,
                        HistogramBinPosition::InRange(self.histogram.n_bins - 1),
                    ));
                }
                binning::histogram_bin_position(
                    value,
                    self.histogram.x_min,
                    self.histogram.x_max,
                    self.histogram.n_bins,
                )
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
    candidate_pairs: Vec<(f64, usize, usize)>,
    used_contributions: Vec<bool>,
    grouped_contributions: BTreeMap<usize, GroupBinContribution>,
    grouped_underflow: GroupBinContribution,
    grouped_overflow: GroupBinContribution,
    statistics: HistogramStatisticsSnapshot,
}

impl HistogramScratch {
    fn build_group_contributions<Scalar: ObservableScalar>(
        &mut self,
        observable: &HistogramObservable,
        event_group: &PreparedEventGroup<'_, Scalar>,
        coefficient: &Scalar,
        _clustering_registry: &CompiledClusteringRegistry,
    ) {
        self.pending_contributions.clear();
        self.pending_contributions
            .reserve(event_group.len().saturating_mul(4));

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

                match bin_position {
                    HistogramBinPosition::Underflow => {
                        self.grouped_underflow.projected_weight += projected_weight;
                        self.grouped_underflow.entry_count += 1;
                    }
                    HistogramBinPosition::Overflow => {
                        self.grouped_overflow.projected_weight += projected_weight;
                        self.grouped_overflow.entry_count += 1;
                    }
                    HistogramBinPosition::InRange(bin_index) => {
                        self.statistics.in_range_entry_count += 1;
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
    }

    fn mitigate_group_misbinning(&mut self, observable: &HistogramObservable) {
        if observable.histogram.kind == HistogramSnapshotKind::Discrete {
            return;
        }
        let Some(max_distance) = observable.misbinning_max_normalized_distance else {
            return;
        };

        if self.pending_contributions.len() < 2
            || observable.histogram.n_bins < 2
            || max_distance <= 0.0
        {
            return;
        }

        let bin_width = (observable.histogram.x_max - observable.histogram.x_min)
            / observable.histogram.n_bins as f64;
        if !bin_width.is_finite() || bin_width <= 0.0 {
            return;
        }

        self.candidate_pairs.clear();
        for left_index in 0..self.pending_contributions.len() {
            for right_index in (left_index + 1)..self.pending_contributions.len() {
                if self.pending_contributions[left_index].projected_weight == 0.0
                    || self.pending_contributions[right_index].projected_weight == 0.0
                {
                    continue;
                }
                if self.pending_contributions[left_index]
                    .projected_weight
                    .signum()
                    == self.pending_contributions[right_index]
                        .projected_weight
                        .signum()
                {
                    continue;
                }
                if self.pending_contributions[left_index]
                    .bin_index
                    .abs_diff(self.pending_contributions[right_index].bin_index)
                    != 1
                {
                    continue;
                }

                let normalized_distance = (self.pending_contributions[left_index].value
                    - self.pending_contributions[right_index].value)
                    .abs()
                    / bin_width;
                if normalized_distance <= max_distance {
                    self.candidate_pairs
                        .push((normalized_distance, left_index, right_index));
                }
            }
        }

        self.candidate_pairs
            .sort_by(|lhs, rhs| match lhs.0.partial_cmp(&rhs.0) {
                Some(ordering) => ordering,
                None => Ordering::Greater,
            });

        self.used_contributions.clear();
        self.used_contributions
            .resize(self.pending_contributions.len(), false);
        for (_, left_index, right_index) in self.candidate_pairs.iter().copied() {
            if self.used_contributions[left_index] || self.used_contributions[right_index] {
                continue;
            }

            let averaged_weight = 0.5
                * (self.pending_contributions[left_index].projected_weight
                    + self.pending_contributions[right_index].projected_weight);
            self.pending_contributions[left_index].projected_weight = averaged_weight;
            self.pending_contributions[right_index].projected_weight = averaged_weight;
            self.pending_contributions[left_index].mitigated = true;
            self.pending_contributions[right_index].mitigated = true;
            self.used_contributions[left_index] = true;
            self.used_contributions[right_index] = true;
            self.statistics.mitigated_pair_count += 1;
        }
    }

    pub(crate) fn process<Scalar: ObservableScalar>(
        &mut self,
        observable: &HistogramObservable,
        event_groups: &PreparedEventGroupList<'_, Scalar>,
        coefficient: &Scalar,
        clustering_registry: &CompiledClusteringRegistry,
        observable_index: usize,
    ) -> HistogramSample {
        self.statistics = HistogramStatisticsSnapshot::default();
        self.grouped_underflow = GroupBinContribution::default();
        self.grouped_overflow = GroupBinContribution::default();
        self.grouped_contributions.clear();
        if coefficient != &coefficient.zero() {
            for event_group in event_groups {
                self.build_group_contributions(
                    observable,
                    event_group,
                    coefficient,
                    clustering_registry,
                );
                self.mitigate_group_misbinning(observable);
                for contribution in &self.pending_contributions {
                    let grouped = self
                        .grouped_contributions
                        .entry(contribution.bin_index)
                        .or_default();
                    grouped.projected_weight += contribution.projected_weight;
                    grouped.entry_count += 1;
                    grouped.mitigated_fill_count += usize::from(contribution.mitigated);
                }
            }
        }
        let mut bins = self
            .grouped_contributions
            .iter()
            .map(|(&index, contribution)| BinContribution::new(index, contribution))
            .collect::<Vec<_>>();
        for (index, contribution) in [
            (observable.histogram.n_bins, &self.grouped_underflow),
            (observable.histogram.n_bins + 1, &self.grouped_overflow),
        ] {
            if contribution.projected_weight != 0.0 || contribution.entry_count != 0 {
                bins.push(BinContribution::new(index, contribution));
            }
        }
        let mut sample = HistogramSample {
            observable_index,
            bins,
            statistics: self.statistics.clone(),
        };
        sample.smooth(observable.histogram.n_bins, observable.histogram.estimator);
        sample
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
