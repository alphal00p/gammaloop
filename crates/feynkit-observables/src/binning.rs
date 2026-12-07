//! Histogram domains, bin lookup, and categorical layout resolution.

use crate::{
    DiscreteBinDomainSettings, DiscreteBinLabelsSettings, DiscreteBinOrdering,
    DiscreteHistogramSettings, DiscreteRangeSelectorSettings, HistogramBinSnapshot,
    HistogramProcessInfo, ObservableError, QuantitiesSettings, QuantitySettings, Result,
    SelectorDefinitionSettings, SelectorSettings, SelectorsSettings,
};
use std::cmp::Ordering;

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
        DiscreteBinDomainSettings::SingleBin => (0, 0),
        DiscreteBinDomainSettings::GraphIds => {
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
        DiscreteBinDomainSettings::GraphGroupIds => {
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
        DiscreteBinDomainSettings::OrientationIds => {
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
        DiscreteBinDomainSettings::SamplingChannelIds => {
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
    };
    if max_bin_id < min_bin_id {
        return Err(ObservableError::InvalidDefinition(format!(
            "Observable '{}' has an invalid discrete histogram range [{}, {}].",
            observable_name, min_bin_id, max_bin_id
        )));
    }
    let n_bins = max_bin_id.saturating_sub(min_bin_id) as usize + 1;
    let bin_labels = match histogram.labels.as_ref() {
        None => {
            if matches!(quantity_settings, QuantitySettings::Integral {}) && n_bins == 1 {
                vec![Some("total integral".to_string())]
            } else {
                vec![None; n_bins]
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
        Some(DiscreteBinLabelsSettings::BinId) => (0..n_bins)
            .map(|offset| Some(format!("#{}", min_bin_id + offset as isize)))
            .collect(),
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

#[derive(Debug, Clone, Copy, Eq, Ord, PartialEq, PartialOrd)]
pub(crate) enum HistogramBinPosition {
    Underflow,
    Overflow,
    InRange(usize),
}

pub(crate) fn histogram_bin_position(
    value: f64,
    x_min: f64,
    x_max: f64,
    num_bins: usize,
) -> Option<HistogramBinPosition> {
    if num_bins == 0 || x_max <= x_min || !value.is_finite() {
        return None;
    }

    if value < x_min {
        return Some(HistogramBinPosition::Underflow);
    }
    if value >= x_max {
        return Some(HistogramBinPosition::Overflow);
    }

    let index = ((value - x_min) / (x_max - x_min) * num_bins as f64) as usize;
    if index < num_bins {
        Some(HistogramBinPosition::InRange(index))
    } else {
        Some(HistogramBinPosition::Overflow)
    }
}

pub(crate) fn histogram_bin_position_discrete(
    value: isize,
    min_bin_id: isize,
    num_bins: usize,
) -> HistogramBinPosition {
    let max_bin_id = min_bin_id + num_bins as isize - 1;
    if value < min_bin_id {
        HistogramBinPosition::Underflow
    } else if value > max_bin_id {
        HistogramBinPosition::Overflow
    } else {
        HistogramBinPosition::InRange((value - min_bin_id) as usize)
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
