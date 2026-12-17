use std::{collections::BTreeMap, sync::OnceLock};

use color_eyre::Result;
use gammalooprs::{
    observables::{
        ContinuousHistogramSettings, CountRangeSelectorSettings, DiscreteRangeSelectorSettings,
        EntrySelection, FilterQuantity, HistogramSettings, JetClusteringSettings,
        JetQuantitySettings, ObservablePhase, ObservableSettings, ObservableValueTransform,
        PairQuantity, ParticleQuantitySettings, QuantityComputation, QuantityComputationSettings,
        QuantityOrdering, QuantitySettings, SelectorDefinitionSettings, SelectorReduction,
        SelectorSettings, ValueRangeSelectorSettings,
    },
    settings::RuntimeSettings,
};
use serde::Serialize;
use serde_json::Value as JsonValue;

#[cfg(feature = "cli")]
use crate::settings_tree::serialize_schema;
use crate::settings_tree::serialize_settings_with_defaults;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum NamedProcessSettingKind {
    Quantity,
    Observable,
    Selector,
}

impl NamedProcessSettingKind {
    pub(crate) fn singular(self) -> &'static str {
        match self {
            NamedProcessSettingKind::Quantity => "quantity",
            NamedProcessSettingKind::Observable => "observable",
            NamedProcessSettingKind::Selector => "selector",
        }
    }

    pub(crate) fn plural(self) -> &'static str {
        match self {
            NamedProcessSettingKind::Quantity => "quantities",
            NamedProcessSettingKind::Observable => "observables",
            NamedProcessSettingKind::Selector => "selectors",
        }
    }
}

#[cfg(feature = "cli")]
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ProcessSettingsCompletionEntry {
    pub process_id: usize,
    pub process_name: String,
    pub integrand_name: String,
    pub quantities: BTreeMap<String, JsonValue>,
    pub observables: BTreeMap<String, JsonValue>,
    pub selectors: BTreeMap<String, JsonValue>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct SerializedRuntimeNamedSettings {
    pub quantities: BTreeMap<String, JsonValue>,
    pub observables: BTreeMap<String, JsonValue>,
    pub selectors: BTreeMap<String, JsonValue>,
}

#[derive(Debug, Clone)]
struct KindedTemplate<T> {
    kind: String,
    settings: T,
    #[cfg(feature = "cli")]
    root: JsonValue,
}

fn build_kinded_template<T>(settings: T, tag_key: &str, context: &str) -> KindedTemplate<T>
where
    T: Clone + Serialize,
{
    let root = serialize_settings_with_defaults(&settings, context)
        .expect("template settings must serialize with defaults");
    let kind = root
        .get(tag_key)
        .and_then(JsonValue::as_str)
        .unwrap_or_else(|| panic!("missing tag '{tag_key}' in {context}"))
        .to_string();
    KindedTemplate {
        kind,
        settings,
        #[cfg(feature = "cli")]
        root,
    }
}

fn quantity_templates() -> &'static [KindedTemplate<QuantitySettings>] {
    static TEMPLATES: OnceLock<Vec<KindedTemplate<QuantitySettings>>> = OnceLock::new();
    TEMPLATES.get_or_init(|| {
        vec![
            build_kinded_template(
                QuantitySettings::Particle(ParticleQuantitySettings {
                    pdgs: Vec::new(),
                    computation: QuantityComputationSettings::scalar(FilterQuantity::PT),
                }),
                "type",
                "particle quantity template",
            ),
            build_kinded_template(
                QuantitySettings::Jet(JetQuantitySettings {
                    clustering: JetClusteringSettings::default(),
                    computation: QuantityComputationSettings::scalar(FilterQuantity::PT),
                }),
                "type",
                "jet quantity template",
            ),
            build_kinded_template(
                QuantitySettings::Integral {},
                "type",
                "integral quantity template",
            ),
            build_kinded_template(
                QuantitySettings::GraphId {},
                "type",
                "graph-id quantity template",
            ),
            build_kinded_template(
                QuantitySettings::GraphGroupId {},
                "type",
                "graph-group-id quantity template",
            ),
            build_kinded_template(
                QuantitySettings::OrientationId {},
                "type",
                "orientation-id quantity template",
            ),
            build_kinded_template(
                QuantitySettings::SamplingChannelId {},
                "type",
                "lmb-channel-id quantity template",
            ),
        ]
    })
}

fn selector_templates() -> &'static [KindedTemplate<SelectorSettings>] {
    static TEMPLATES: OnceLock<Vec<KindedTemplate<SelectorSettings>>> = OnceLock::new();
    TEMPLATES.get_or_init(|| {
        vec![
            build_kinded_template(
                SelectorSettings {
                    quantity: String::new(),
                    active: true,
                    entry_selection: EntrySelection::All,
                    entry_index: 0,
                    selector: SelectorDefinitionSettings::ValueRange(ValueRangeSelectorSettings {
                        min: None,
                        max: None,
                        reduction: SelectorReduction::AnyInRange,
                    }),
                },
                "selector",
                "value-range selector template",
            ),
            build_kinded_template(
                SelectorSettings {
                    quantity: String::new(),
                    active: true,
                    entry_selection: EntrySelection::All,
                    entry_index: 0,
                    selector: SelectorDefinitionSettings::DiscreteRange(
                        DiscreteRangeSelectorSettings {
                            min: None,
                            max: None,
                        },
                    ),
                },
                "selector",
                "discrete-range selector template",
            ),
            build_kinded_template(
                SelectorSettings {
                    quantity: String::new(),
                    active: true,
                    entry_selection: EntrySelection::All,
                    entry_index: 0,
                    selector: SelectorDefinitionSettings::CountRange(CountRangeSelectorSettings {
                        min_count: 0,
                        max_count: None,
                    }),
                },
                "selector",
                "count-range selector template",
            ),
        ]
    })
}

pub(crate) fn observable_template() -> ObservableSettings {
    ObservableSettings {
        quantity: String::new(),
        selections: Vec::new(),
        entry_selection: EntrySelection::All,
        entry_index: 0,
        value_transform: ObservableValueTransform::Identity,
        phase: ObservablePhase::Real,
        misbinning_max_normalized_distance: None,
        edge_ramp_width: None,
        covariance: Default::default(),
        histogram: HistogramSettings::Continuous(ContinuousHistogramSettings::default()),
    }
}

pub(crate) fn quantity_kind_names() -> Vec<String> {
    quantity_templates()
        .iter()
        .map(|entry| entry.kind.clone())
        .collect()
}

pub(crate) fn selector_kind_names() -> Vec<String> {
    selector_templates()
        .iter()
        .map(|entry| entry.kind.clone())
        .collect()
}

pub(crate) fn parse_quantity_kind(raw: &str) -> std::result::Result<String, String> {
    if quantity_templates().iter().any(|entry| entry.kind == raw) {
        Ok(raw.to_string())
    } else {
        Err(format!(
            "Unknown quantity kind '{raw}', expected one of: {}",
            quantity_kind_names().join(", ")
        ))
    }
}

pub(crate) fn parse_selector_kind(raw: &str) -> std::result::Result<String, String> {
    if selector_templates().iter().any(|entry| entry.kind == raw) {
        Ok(raw.to_string())
    } else {
        Err(format!(
            "Unknown selector kind '{raw}', expected one of: {}",
            selector_kind_names().join(", ")
        ))
    }
}

pub(crate) fn quantity_template(kind: &str) -> Option<QuantitySettings> {
    quantity_templates()
        .iter()
        .find(|entry| entry.kind == kind)
        .map(|entry| entry.settings.clone())
}

pub(crate) fn selector_template(kind: &str) -> Option<SelectorSettings> {
    selector_templates()
        .iter()
        .find(|entry| entry.kind == kind)
        .map(|entry| entry.settings.clone())
}

#[cfg(feature = "cli")]
pub(crate) fn quantity_completion_root_for_kind(kind: &str) -> Option<&'static JsonValue> {
    quantity_templates()
        .iter()
        .find(|entry| entry.kind == kind)
        .map(|entry| &entry.root)
}

#[cfg(feature = "cli")]
pub(crate) fn selector_completion_root_for_kind(kind: &str) -> Option<&'static JsonValue> {
    selector_templates()
        .iter()
        .find(|entry| entry.kind == kind)
        .map(|entry| &entry.root)
}

#[cfg(feature = "cli")]
pub(crate) fn observable_completion_root() -> &'static JsonValue {
    static ROOT: OnceLock<JsonValue> = OnceLock::new();
    ROOT.get_or_init(|| {
        serialize_settings_with_defaults(&observable_template(), "observable settings template")
            .expect("observable settings template must serialize with defaults")
    })
}

#[cfg(feature = "cli")]
pub(crate) fn quantity_schema() -> &'static JsonValue {
    static ROOT: OnceLock<JsonValue> = OnceLock::new();
    ROOT.get_or_init(|| {
        serialize_schema::<QuantitySettings>("quantity settings completion")
            .expect("quantity settings schema must serialize")
    })
}

#[cfg(feature = "cli")]
pub(crate) fn selector_schema() -> &'static JsonValue {
    static ROOT: OnceLock<JsonValue> = OnceLock::new();
    ROOT.get_or_init(|| {
        serialize_schema::<SelectorSettings>("selector settings completion")
            .expect("selector settings schema must serialize")
    })
}

#[cfg(feature = "cli")]
pub(crate) fn observable_schema() -> &'static JsonValue {
    static ROOT: OnceLock<JsonValue> = OnceLock::new();
    ROOT.get_or_init(|| {
        serialize_schema::<ObservableSettings>("observable settings completion")
            .expect("observable settings schema must serialize")
    })
}

pub(crate) fn serialize_runtime_named_settings(
    settings: &RuntimeSettings,
) -> Result<SerializedRuntimeNamedSettings> {
    Ok(SerializedRuntimeNamedSettings {
        quantities: serialize_named_settings_map(&settings.quantities, "quantity settings")?,
        observables: serialize_named_settings_map(&settings.observables, "observable settings")?,
        selectors: serialize_named_settings_map(&settings.selectors, "selector settings")?,
    })
}

fn serialize_named_settings_map<T>(
    map: &BTreeMap<String, T>,
    context: &str,
) -> Result<BTreeMap<String, JsonValue>>
where
    T: Serialize,
{
    map.iter()
        .map(|(name, settings)| {
            serialize_settings_with_defaults(settings, context).map(|root| (name.clone(), root))
        })
        .collect()
}

pub(crate) fn quantity_kind(settings: &QuantitySettings) -> &'static str {
    match settings {
        QuantitySettings::Particle(_) => "particle",
        QuantitySettings::Jet(_) => "jet",
        QuantitySettings::Integral {} => "integral",
        QuantitySettings::GraphId {} => "graph_id",
        QuantitySettings::GraphGroupId {} => "graph_group_id",
        QuantitySettings::OrientationId {} => "orientation_id",
        QuantitySettings::SamplingChannelId {} => "sampling_channel_id",
    }
}

pub(crate) fn selector_kind(settings: &SelectorSettings) -> &'static str {
    match &settings.selector {
        SelectorDefinitionSettings::ValueRange(_) => "value_range",
        SelectorDefinitionSettings::DiscreteRange(_) => "discrete_range",
        SelectorDefinitionSettings::CountRange(_) => "count_range",
    }
}

pub(crate) fn observable_kind(_settings: &ObservableSettings) -> &'static str {
    "histogram"
}

pub(crate) fn summarize_quantity(settings: &QuantitySettings) -> String {
    match settings {
        QuantitySettings::Particle(settings) => summarize_particle_quantity(settings),
        QuantitySettings::Jet(settings) => summarize_jet_quantity(settings),
        QuantitySettings::Integral {} => "integral weight".to_string(),
        QuantitySettings::GraphId {} => "graph id metadata".to_string(),
        QuantitySettings::GraphGroupId {} => "graph-group id metadata".to_string(),
        QuantitySettings::OrientationId {} => "orientation id metadata".to_string(),
        QuantitySettings::SamplingChannelId {} => "Sampling channel id metadata".to_string(),
    }
}

fn summarize_particle_quantity(settings: &ParticleQuantitySettings) -> String {
    let normalized = match QuantitySettings::Particle(settings.clone()).try_normalized() {
        Ok(normalized) => normalized,
        Err(error) => return format!("invalid quantity: {error}"),
    };
    let QuantitySettings::Particle(settings) = normalized else {
        return "invalid particle quantity normalization".to_string();
    };
    format!(
        "{} pdgs={}",
        summarize_quantity_computation(&settings.computation),
        format_integer_list(&settings.pdgs)
    )
}

fn summarize_jet_quantity(settings: &JetQuantitySettings) -> String {
    let normalized = match QuantitySettings::Jet(settings.clone()).try_normalized() {
        Ok(normalized) => normalized,
        Err(error) => return format!("invalid quantity: {error}"),
    };
    let QuantitySettings::Jet(settings) = normalized else {
        return "invalid jet quantity normalization".to_string();
    };
    format!(
        "{} algorithm={:?} dR={} min_jpt={} clustered_pdgs={}",
        summarize_quantity_computation(&settings.computation),
        settings.clustering.algorithm,
        settings.clustering.dR,
        settings.clustering.min_jpt,
        settings
            .clustering
            .clustered_pdgs
            .as_ref()
            .map(|pdgs| format!("{pdgs:?}"))
            .unwrap_or_else(|| "None (model default)".to_string())
    )
}

fn summarize_quantity_computation(settings: &QuantityComputationSettings) -> String {
    let scalar_projection = || {
        format!(
            "quantity={} ordering={} order={}{}",
            settings.quantity.unwrap_or(FilterQuantity::PT),
            settings.ordering.unwrap_or(QuantityOrdering::Quantity),
            settings.order,
            settings
                .beam_pdg
                .map(|pdg| format!(" beam_pdg={pdg}"))
                .unwrap_or_default()
        )
    };
    match settings.computation {
        QuantityComputation::Scalar => format!("computation=scalar {}", scalar_projection()),
        QuantityComputation::Moments => format!(
            "computation=moments {} moments={}",
            scalar_projection(),
            settings
                .moments
                .as_ref()
                .map_or_else(|| "missing".to_string(), ToString::to_string)
        ),
        QuantityComputation::Count => "computation=count".to_string(),
        QuantityComputation::Pair => format!(
            "computation=pair pair_quantity={} pairing={} ordering={} order={}",
            settings.pair_quantity.unwrap_or(PairQuantity::DeltaR),
            settings.pairing.unwrap_or_default(),
            settings.ordering.unwrap_or(QuantityOrdering::Quantity),
            settings.order
        ),
    }
}

pub(crate) fn summarize_observable(settings: &ObservableSettings) -> String {
    let selection_summary = if settings.selections.is_empty() {
        "observable_selections=[]".to_string()
    } else {
        format!("observable_selections={:?}", settings.selections)
    };
    let histogram_summary = match &settings.histogram {
        HistogramSettings::Continuous(histogram) => format!(
            "continuous bins={} range=[{}, {}{} log_x_axis={} title={} type_description={}",
            histogram.n_bins,
            histogram.x_min,
            histogram.x_max,
            if histogram.include_upper_edge {
                "]"
            } else {
                ")"
            },
            histogram.log_x_axis,
            histogram
                .title
                .clone()
                .unwrap_or_else(|| "<observable name>".to_string()),
            histogram.type_description,
        ),
        HistogramSettings::Discrete(histogram) => format!(
            "discrete domain={:?} ordering={:?} labels={:?} title={} type_description={}",
            histogram.domain,
            histogram.ordering,
            histogram.labels,
            histogram
                .title
                .clone()
                .unwrap_or_else(|| "<observable name>".to_string()),
            histogram.type_description,
        ),
    };
    format!(
        "quantity={} selection={} {} transform={:?} phase={:?} {}",
        format_reference(&settings.quantity),
        format_entry_selection(settings.entry_selection, settings.entry_index),
        selection_summary,
        settings.value_transform,
        settings.phase,
        histogram_summary,
    )
}

pub(crate) fn summarize_selector(settings: &SelectorSettings) -> String {
    let selector_summary = match &settings.selector {
        SelectorDefinitionSettings::ValueRange(selector) => format!(
            "range=[{}, {}] reduction={:?}",
            selector
                .min
                .map(|value| value.to_string())
                .unwrap_or_else(|| "-inf".to_string()),
            selector
                .max
                .map(|value| value.to_string())
                .unwrap_or_else(|| "inf".to_string()),
            selector.reduction
        ),
        SelectorDefinitionSettings::DiscreteRange(selector) => format!(
            "discrete_range=[{}, {}]",
            selector
                .min
                .map(|value| value.to_string())
                .unwrap_or_else(|| "-inf".to_string()),
            selector
                .max
                .map(|value| value.to_string())
                .unwrap_or_else(|| "inf".to_string()),
        ),
        SelectorDefinitionSettings::CountRange(selector) => format!(
            "count=[{}, {}]",
            selector.min_count,
            selector
                .max_count
                .map(|value| value.to_string())
                .unwrap_or_else(|| "inf".to_string())
        ),
    };

    format!(
        "quantity={} active={} selection={} {selector_summary}",
        format_reference(&settings.quantity),
        settings.active,
        format_entry_selection(settings.entry_selection, settings.entry_index),
    )
}

fn format_entry_selection(selection: EntrySelection, entry_index: usize) -> String {
    match selection {
        EntrySelection::All => "all".to_string(),
        EntrySelection::LeadingOnly => "leading_only".to_string(),
        EntrySelection::NthOnly => format!("nth_only[{entry_index}]"),
    }
}

fn format_reference(name: &str) -> String {
    if name.is_empty() {
        "<unset>".to_string()
    } else {
        name.to_string()
    }
}

fn format_integer_list(values: &[isize]) -> String {
    if values.is_empty() {
        "[]".to_string()
    } else {
        format!(
            "[{}]",
            values
                .iter()
                .map(|value| value.to_string())
                .collect::<Vec<_>>()
                .join(",")
        )
    }
}
