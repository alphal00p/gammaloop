use std::collections::BTreeMap;
use std::fs;
use std::path::PathBuf;
use std::str::FromStr;

use clap::Subcommand;
use color_eyre::{Result, Section};
use eyre::{eyre, Context, Report};
use figment::providers::{Format, Serialized};
use figment::value::{Dict, Value as FigmentValue};
use figment::Figment;
use gammalooprs::model::{ModelGammaLoopExt, ParameterNature, UFOSymbol};
use gammalooprs::processes::ProcessCollection;
use gammalooprs::settings::runtime::SamplingSettingsParser;
use gammalooprs::settings::RuntimeSettings;
use gammalooprs::utils::F;
use schemars::JsonSchema;
use serde::de::DeserializeOwned;
use serde::{Deserialize, Serialize};
use serde_json::Value as JsonValue;
use spenso::algebra::complex::Complex;
use tracing::warn;

use crate::commands::generate::ProcessArgs;
use crate::commands::process_settings::{
    observable_template, parse_quantity_kind, parse_selector_kind, quantity_template,
    selector_template,
};
use crate::commands::Commands;
use crate::model_parameters::{
    external_model_parameter_type, parse_model_parameter_value, validate_model_parameter_type,
};
use crate::state::{State, SyncSettings};
use crate::tracing::{
    clear_file_log_filter_override_on_settings_change, file_log_boot_disabled_reason,
};
use crate::CLISettings;

// Keep Figment's source metadata and profile handling while sharing the TOML
// parser used by the rest of the API.
struct Toml;

impl Format for Toml {
    type Error = toml::de::Error;

    const NAME: &'static str = "TOML";

    fn from_str<T: DeserializeOwned>(string: &str) -> Result<T, Self::Error> {
        toml::from_str(string)
    }
}

impl FromStr for Set {
    type Err = Report;
    fn from_str(s: &str) -> std::result::Result<Self, Self::Err> {
        if let Commands::Set(cmd) = Commands::from_str(s)? {
            Ok(cmd)
        } else {
            Err(eyre!("Not a 'set' command"))
        }
    }
}

#[derive(Subcommand, Debug, Serialize, Deserialize, Clone, JsonSchema, PartialEq)]
pub enum Set {
    /// Set the base directory for gammaloop state and logs
    BaseDir {
        /// Directory used to resolve relative state and log paths.
        #[arg(value_hint = clap::ValueHint::DirPath)]
        path: PathBuf,
    },
    /// Change global generation, logging, and parallelism settings.
    Global {
        #[command(subcommand)]
        input: SetArgs,
    },

    /// Change the runtime settings inherited by newly generated integrands.
    DefaultRuntime {
        #[command(subcommand)]
        input: SetArgs,
    },

    /// Assign model parameters in the selected context or reset them to defaults.
    Model {
        #[command(flatten)]
        target: ProcessArgs,
        /// Any number of PARAM=COMPLEX pairs, or 'defaults' for process-targeted resets
        #[arg(
            value_name = "defaults|PARAM=COMPLEX",
            num_args = 1..,
            value_parser = ModelSetValue::from_str
        )]
        values: Vec<ModelSetValue>,
    },

    /// Change runtime settings or named analysis objects for one process or integrand.
    Process {
        #[command(subcommand)]
        input: ProcessSetArgs,
        #[command(flatten)]
        process: ProcessArgs,
    },
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema, PartialEq)]
pub enum ModelSetValue {
    Defaults,
    Assignment(KvPair),
}

impl FromStr for ModelSetValue {
    type Err = String;

    fn from_str(value: &str) -> std::result::Result<Self, Self::Err> {
        if value.trim() == "defaults" {
            return Ok(Self::Defaults);
        }
        KvPair::from_str(value).map(Self::Assignment)
    }
}

fn resolve_generated_model_targets(
    state: &State,
    target: &ProcessArgs,
) -> Result<Option<Vec<(usize, String)>>> {
    match (&target.process, &target.integrand_name) {
        (None, None) => Ok(None),
        (None, Some(integrand_name)) => Ok(Some(vec![
            state.find_generated_integrand_ref_by_name(integrand_name)?
        ])),
        (Some(process), None) => {
            let process_id = state.resolve_process_ref(Some(process))?;
            let process = &state.process_list.processes[process_id];
            let generated = match &process.collection {
                ProcessCollection::Amplitudes(amplitudes) => amplitudes
                    .iter()
                    .filter(|(_, amplitude)| amplitude.integrand.is_some())
                    .map(|(name, _)| (process_id, name.clone()))
                    .collect::<Vec<_>>(),
                ProcessCollection::CrossSections(cross_sections) => cross_sections
                    .iter()
                    .filter(|(_, cross_section)| cross_section.integrand.is_some())
                    .map(|(name, _)| (process_id, name.clone()))
                    .collect::<Vec<_>>(),
            };
            if generated.is_empty() {
                return Err(eyre!(
                    "Process '{}' has no generated integrands. Per-integrand model parameters are only supported for generated integrands.",
                    process.definition.folder_name
                ));
            }
            Ok(Some(generated))
        }
        (Some(process), Some(integrand_name)) => {
            let process_id = state.resolve_process_ref(Some(process))?;
            let canonical_name = state.process_list.processes[process_id]
                .collection
                .find_integrand(Some(integrand_name.clone()))?;
            state
                .process_list
                .get_integrand(process_id, &canonical_name)
                .and_then(|resolved| resolved.require_generated().map(|_| resolved))
                .with_context(|| {
                    "Per-integrand model parameters are only supported for generated integrands"
                })?;
            Ok(Some(vec![(process_id, canonical_name)]))
        }
    }
}

fn generated_process_setting_targets_for_process(
    state: &State,
    process_id: usize,
) -> Vec<(usize, String)> {
    let process = &state.process_list.processes[process_id];
    match &process.collection {
        ProcessCollection::Amplitudes(amplitudes) => amplitudes
            .iter()
            .filter(|(_, amplitude)| amplitude.integrand.is_some())
            .map(|(name, _)| (process_id, name.clone()))
            .collect(),
        ProcessCollection::CrossSections(cross_sections) => cross_sections
            .iter()
            .filter(|(_, cross_section)| cross_section.integrand.is_some())
            .map(|(name, _)| (process_id, name.clone()))
            .collect(),
    }
}

fn resolve_process_settings_targets(
    state: &State,
    target: &ProcessArgs,
) -> Result<Vec<(usize, String)>> {
    match (&target.process, &target.integrand_name) {
        (None, Some(_)) => Err(eyre!(
            "--integrand-name requires --process for `set process`"
        )),
        (None, None) => Ok(state
            .process_list
            .processes
            .iter()
            .enumerate()
            .flat_map(|(process_id, _)| {
                generated_process_setting_targets_for_process(state, process_id)
            })
            .collect()),
        (Some(process), None) => {
            let process_id = state.resolve_process_ref(Some(process))?;
            Ok(generated_process_setting_targets_for_process(
                state, process_id,
            ))
        }
        (Some(process), Some(integrand_name)) => {
            let process_id = state.resolve_process_ref(Some(process))?;
            let resolved = state
                .process_list
                .get_integrand(process_id, integrand_name)?;
            resolved.require_generated()?;
            Ok(vec![(process_id, resolved.canonical_name)])
        }
    }
}

fn apply_process_settings_transactionally(
    state: &mut State,
    input: &ProcessSetArgs,
    target: &ProcessArgs,
    default_runtime_settings: &RuntimeSettings,
    runtime_model_validation: &RuntimeModelValidationContext,
) -> Result<()> {
    let targets = resolve_process_settings_targets(state, target)?;
    let mut updated_settings = Vec::with_capacity(targets.len());

    for (process_id, integrand_name) in &targets {
        let mut settings = state
            .process_list
            .get_integrand(*process_id, integrand_name)?
            .require_generated()?
            .get_settings()
            .clone();
        apply_process_set_args(
            input,
            &mut settings,
            default_runtime_settings,
            Some(runtime_model_validation),
        )?;
        // Kinematic and model-overlay edits must keep a value-dependent
        // integrand at its generation point.
        state.ensure_generation_point_kept(
            *process_id,
            integrand_name,
            &state.model,
            &state.model_parameters,
            &settings,
        )?;
        updated_settings.push(settings);
    }

    for ((process_id, integrand_name), settings) in targets.into_iter().zip(updated_settings) {
        *state
            .process_list
            .get_integrand_mut(process_id, &integrand_name)?
            .get_mut_settings() = settings;
    }

    Ok(())
}

#[allow(clippy::type_complexity)]
fn parse_model_assignments(
    state: &State,
    values: &[ModelSetValue],
) -> Result<Option<Vec<(String, Complex<F<f64>>)>>> {
    if values
        .iter()
        .any(|value| matches!(value, ModelSetValue::Defaults))
    {
        if values.len() != 1 {
            return Err(eyre!(
                "Model parameter updates cannot mix 'defaults' with explicit PARAM=VALUE assignments"
            ));
        }
        return Ok(None);
    }

    let assignments = values
        .iter()
        .map(|value| match value {
            ModelSetValue::Assignment(KvPair { key, value }) => {
                let parameter = state
                    .model
                    .get_parameter_opt(key)
                    .filter(|parameter| parameter.nature == ParameterNature::External);
                if parameter.is_none() {
                    let possibilities = state
                        .model_parameters
                        .keys()
                        .map(|s| s.to_string())
                        .collect::<Vec<_>>();
                    return Err(eyre!("No model parameter named '{key}'")).with_context(|| {
                        format!(
                            "Possible model parameters are: {}",
                            possibilities.join(", ")
                        )
                    });
                }
                let parameter_type = parameter.unwrap().parameter_type.clone();
                let value = parse_model_parameter_value(value).with_context(|| {
                    format!("While parsing model parameter value {value} for key '{key}'")
                })?;
                validate_model_parameter_type(key, parameter_type, &value)?;
                Ok((key.clone(), value))
            }
            ModelSetValue::Defaults => unreachable!("defaults handled above"),
        })
        .collect::<Result<Vec<_>>>()?;

    Ok(Some(assignments))
}

fn apply_model_assignments(
    settings: &mut RuntimeSettings,
    default_model_parameters: &gammalooprs::model::InputParamCard<F<f64>>,
    assignments: &[(String, Complex<F<f64>>)],
) -> Result<()> {
    for (parameter_name, value) in assignments {
        let symbol = UFOSymbol::from(parameter_name.as_str());
        let default_value = default_model_parameters.get(&symbol).ok_or_else(|| {
            eyre!(
                "Model parameter '{parameter_name}' cannot be overridden because it is not present in the shared top-level model_parameters.json"
            )
        })?;

        if default_value == value {
            settings.model.external_parameters.remove(parameter_name);
        } else {
            settings
                .model
                .external_parameters
                .insert(parameter_name.clone(), (value.re, value.im));
        }
    }

    Ok(())
}

impl Set {
    pub fn run(
        &self,
        state: &mut State,
        global_settings: &mut CLISettings,
        default_runtime_settings: &mut RuntimeSettings,
    ) -> Result<()> {
        let runtime_model_validation = RuntimeModelValidationContext::from_state(state);
        match self {
            Set::Model { target, values } => {
                let targets = resolve_generated_model_targets(state, target)?;
                let assignments = parse_model_assignments(state, values)?;

                if let Some(targets) = targets {
                    // Resolve every target's new settings and check them before
                    // committing any, so a refused target leaves all unchanged.
                    let mut updated_settings = Vec::with_capacity(targets.len());
                    for (process_id, integrand_name) in &targets {
                        let mut settings = state
                            .process_list
                            .get_integrand(*process_id, integrand_name)?
                            .require_generated()?
                            .get_settings()
                            .clone();
                        if let Some(assignments) = assignments.as_ref() {
                            apply_model_assignments(
                                &mut settings,
                                &state.model_parameters,
                                assignments,
                            )?;
                        } else {
                            settings.model = default_runtime_settings.model.clone();
                        }
                        state.ensure_generation_point_kept(
                            *process_id,
                            integrand_name,
                            &state.model,
                            &state.model_parameters,
                            &settings,
                        )?;
                        updated_settings.push(settings);
                    }
                    for ((process_id, integrand_name), settings) in
                        targets.into_iter().zip(updated_settings)
                    {
                        *state
                            .process_list
                            .get_integrand_mut(process_id, &integrand_name)?
                            .get_mut_settings() = settings;
                    }
                } else {
                    let Some(assignments) = assignments else {
                        return Err(eyre!(
                            "The 'defaults' shortcut for set model requires a process or integrand target"
                        ));
                    };

                    let mut card = state.model_parameters.clone();
                    for (parameter_name, value) in assignments {
                        if let Some(parameter) =
                            card.get_mut(&UFOSymbol::from(parameter_name.as_str()))
                        {
                            *parameter = value;
                            continue;
                        }
                        let possibilities = state
                            .model_parameters
                            .keys()
                            .map(|s| s.to_string())
                            .collect::<Vec<_>>();
                        return Err(eyre!("No model parameter named '{parameter_name}'"))
                            .with_context(|| {
                                format!(
                                    "Possible model parameters are: {}",
                                    possibilities.join(", ")
                                )
                            });
                    }
                    // Applies the card to the session model and to the graphs sharing it.
                    state.replace_model(state.model.clone(), card)?;
                }
            }
            Set::BaseDir { path } => {
                warn!(
                    "Ignoring base-dir change request to '{}': state folder is fixed for the current session ('{}')",
                    path.display(),
                    global_settings.state.folder.display()
                );
            }
            Self::Global { input } => {
                let fig = Figment::from(Serialized::defaults(&global_settings));
                let updates_display_directive = input.updates_global_display_directive()?;
                let updates_logfile_directive = input.updates_global_logfile_directive()?;

                if updates_logfile_directive {
                    if let Some(reason) = file_log_boot_disabled_reason() {
                        return Err(eyre!(
                            "Cannot change global.logfile_directive because this session was started with the logfile logger disabled ({reason})"
                        ));
                    }
                }

                *global_settings = input.merge_figment(fig)?.extract()?;
                if updates_display_directive {
                    crate::tracing::set_stderr_log_filter_override(None)?;
                }
                if updates_logfile_directive {
                    clear_file_log_filter_override_on_settings_change()?;
                }
                global_settings.sync_settings()?;
            }
            Self::DefaultRuntime { input } => {
                let merged = merge_runtime_settings_input(default_runtime_settings, input)?;
                runtime_model_validation.validate(&merged)?;
                *default_runtime_settings = merged;
            }
            Self::Process { input, process } => {
                apply_process_settings_transactionally(
                    state,
                    input,
                    process,
                    default_runtime_settings,
                    &runtime_model_validation,
                )?;
            }
        }
        Ok(())
    }
}

// Shared input forms for set commands
#[derive(Subcommand, Debug, Clone, Serialize, Deserialize, JsonSchema, PartialEq)]
pub enum SetArgs {
    /// Merge a TOML file into the current global or default-runtime settings.
    File {
        /// TOML settings file merged into the current global or default-runtime settings.
        #[arg(value_hint = clap::ValueHint::FilePath)]
        file: PathBuf,
    },

    /// Load settings from TOML content passed as a CLI string
    String {
        /// Inline TOML document merged into the current global or default-runtime settings.
        #[arg(value_name = "TOML")]
        string: String,
    },

    /// Merge one or more dotted `KEY=VALUE` assignments into the current settings.
    Kv {
        /// Any number of KEY=VALUE pairs
        #[arg(value_name = "KEY=VALUE", num_args = 1.., value_parser = KvPair::from_str)]
        pairs: Vec<KvPair>,
    },

    /// Sync process runtime settings from the current default runtime settings
    Defaults,

    /// Reload the corresponding settings from the active state's stored file.
    Stored,
}

#[derive(Subcommand, Debug, Clone, Serialize, Deserialize, JsonSchema, PartialEq)]
pub enum ProcessSetArgs {
    /// Merge a TOML file into the selected process or integrand settings.
    File {
        /// TOML settings file merged into the selected process or integrand settings.
        #[arg(value_hint = clap::ValueHint::FilePath)]
        file: PathBuf,
    },

    /// Load settings from TOML content passed as a CLI string
    String {
        /// Inline TOML document merged into the selected process or integrand settings.
        #[arg(value_name = "TOML")]
        string: String,
    },

    /// Merge one or more dotted `KEY=VALUE` assignments into the selected settings.
    Kv {
        /// Any number of KEY=VALUE pairs
        #[arg(value_name = "KEY=VALUE", num_args = 1.., value_parser = KvPair::from_str)]
        pairs: Vec<KvPair>,
    },

    /// Sync process runtime settings from the current default runtime settings
    Defaults,

    /// Reload the selected process or integrand settings from its stored file.
    Stored,

    /// Add a named quantity/observable/selector
    Add {
        #[command(subcommand)]
        target: ProcessAddTarget,
    },

    /// Update a named quantity/observable/selector
    Update {
        #[command(subcommand)]
        target: ProcessUpdateTarget,
    },

    /// Remove a named quantity/observable/selector
    Remove {
        #[command(subcommand)]
        target: ProcessRemoveTarget,
    },
}

#[derive(Subcommand, Debug, Clone, Serialize, Deserialize, JsonSchema, PartialEq)]
pub enum ProcessAddTarget {
    /// Add a named derived quantity to the selected process settings.
    Quantity {
        /// Unique name used to reference the quantity from expressions and observables.
        name: String,
        /// Registered quantity implementation to instantiate.
        #[arg(value_parser = parse_quantity_kind)]
        kind: String,
        /// Initial quantity settings as dotted `KEY=VALUE` assignments.
        #[arg(value_name = "KEY=VALUE", num_args = 0.., value_parser = KvPair::from_str)]
        pairs: Vec<KvPair>,
    },
    /// Add a named observable to the selected process settings.
    Observable {
        /// Unique name used for the observable and its output files.
        name: String,
        /// Initial observable settings as dotted `KEY=VALUE` assignments, including its type.
        #[arg(value_name = "KEY=VALUE", num_args = 0.., value_parser = KvPair::from_str)]
        pairs: Vec<KvPair>,
    },
    /// Add a named event selector to the selected process settings.
    Selector {
        /// Unique name used to identify the selector in diagnostics.
        name: String,
        /// Registered selector implementation to instantiate.
        #[arg(value_parser = parse_selector_kind)]
        kind: String,
        /// Initial selector settings as dotted `KEY=VALUE` assignments.
        #[arg(value_name = "KEY=VALUE", num_args = 0.., value_parser = KvPair::from_str)]
        pairs: Vec<KvPair>,
    },
}

#[derive(Subcommand, Debug, Clone, Serialize, Deserialize, JsonSchema, PartialEq)]
pub enum ProcessUpdateTarget {
    /// Update fields of an existing named quantity.
    Quantity {
        /// Name of the quantity to update.
        name: String,
        /// One or more dotted quantity-setting assignments.
        #[arg(value_name = "KEY=VALUE", num_args = 1.., value_parser = KvPair::from_str)]
        pairs: Vec<KvPair>,
    },
    /// Update fields of an existing named observable.
    Observable {
        /// Name of the observable to update.
        name: String,
        /// One or more dotted observable-setting assignments.
        #[arg(value_name = "KEY=VALUE", num_args = 1.., value_parser = KvPair::from_str)]
        pairs: Vec<KvPair>,
    },
    /// Update fields of an existing named selector.
    Selector {
        /// Name of the selector to update.
        name: String,
        /// One or more dotted selector-setting assignments.
        #[arg(value_name = "KEY=VALUE", num_args = 1.., value_parser = KvPair::from_str)]
        pairs: Vec<KvPair>,
    },
}

#[derive(Subcommand, Debug, Clone, Serialize, Deserialize, JsonSchema, PartialEq)]
pub enum ProcessRemoveTarget {
    /// Remove a named quantity from the selected process settings.
    Quantity {
        /// Name of the quantity to remove.
        name: String,
    },
    /// Remove a named observable from the selected process settings.
    Observable {
        /// Name of the observable to remove.
        name: String,
    },
    /// Remove a named selector from the selected process settings.
    Selector {
        /// Name of the selector to remove.
        name: String,
    },
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema, PartialEq)]
pub struct KvPair {
    pub key: String,
    pub value: String,
}

impl FromStr for KvPair {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let (k, v) = s.split_once('=').ok_or("Expected KEY=VALUE")?;
        if k.trim().is_empty() {
            return Err("Empty KEY".into());
        }
        Ok(KvPair {
            key: k.trim().into(),
            value: v.trim().into(),
        })
    }
}
impl SetArgs {
    pub fn updates_global_display_directive(&self) -> Result<bool> {
        self.updates_global_path(&["global", "display_directive"], "global.display_directive")
    }

    pub fn updates_global_logfile_directive(&self) -> Result<bool> {
        self.updates_global_path(&["global", "logfile_directive"], "global.logfile_directive")
    }

    fn updates_global_path(&self, path: &[&str], label: &str) -> Result<bool> {
        let dotted_path = path.join(".");
        match self {
            SetArgs::Kv { pairs } => Ok(pairs.iter().any(|pair| pair.key == dotted_path)),
            SetArgs::String { string } => {
                let value: toml::Value = toml::from_str(string).with_context(|| {
                    format!("Failed parsing TOML payload while checking for {label}")
                })?;
                Ok(toml_contains_path(&value, path))
            }
            SetArgs::File { file } => {
                let ext = file
                    .extension()
                    .and_then(|s| s.to_str())
                    .unwrap_or("")
                    .to_ascii_lowercase();
                let contents = fs::read_to_string(file).with_context(|| {
                    format!("Failed reading settings file '{}'", file.display())
                })?;
                match ext.as_str() {
                    "toml" => {
                        let value: toml::Value = toml::from_str(&contents).with_context(|| {
                            format!(
                                "Failed parsing TOML settings file '{}' while checking for {label}",
                                file.display()
                            )
                        })?;
                        Ok(toml_contains_path(&value, path))
                    }
                    "json" => {
                        let value: JsonValue =
                            serde_json::from_str(&contents).with_context(|| {
                                format!(
                                "Failed parsing JSON settings file '{}' while checking for {label}",
                                file.display()
                            )
                            })?;
                        Ok(json_contains_path(&value, path))
                    }
                    _ => Ok(false),
                }
            }
            SetArgs::Stored | SetArgs::Defaults => Ok(false),
        }
    }

    pub fn merge_figment(&self, fig: Figment) -> Result<Figment> {
        match self {
            SetArgs::File { file } => {
                let ext = file
                    .extension()
                    .and_then(|s| s.to_str())
                    .unwrap_or("")
                    .to_ascii_lowercase();
                match ext.as_str() {
                    "toml" => Ok(fig.merge(Toml::file_exact(file))),
                    // "yaml" | "yml" => Ok(fig.merge(figment::providers::Yaml::file(file))),
                    "json" => Ok(fig.merge(figment::providers::Json::file_exact(file))),
                    _ => Err(color_eyre::eyre::eyre!(
                        "Unsupported settings file extension: {}",
                        ext
                    )),
                }
            }
            SetArgs::String { string } => Ok(fig.merge(Toml::string(string))),
            SetArgs::Kv { pairs } => {
                let mut figment = Figment::new();

                for KvPair { key, value } in pairs.iter() {
                    figment = figment.adjoin((key.clone(), infer_cli_value(value)?));
                }

                Ok(fig.merge(figment))
            }
            SetArgs::Stored => Ok(fig),
            SetArgs::Defaults => Err(eyre!("'defaults' is only supported for 'set process'")),
        }
    }
}

impl ProcessSetArgs {
    fn as_set_args(&self) -> Option<SetArgs> {
        match self {
            ProcessSetArgs::File { file } => Some(SetArgs::File { file: file.clone() }),
            ProcessSetArgs::String { string } => Some(SetArgs::String {
                string: string.clone(),
            }),
            ProcessSetArgs::Kv { pairs } => Some(SetArgs::Kv {
                pairs: pairs.clone(),
            }),
            ProcessSetArgs::Defaults => Some(SetArgs::Defaults),
            ProcessSetArgs::Stored => Some(SetArgs::Stored),
            ProcessSetArgs::Add { .. }
            | ProcessSetArgs::Update { .. }
            | ProcessSetArgs::Remove { .. } => None,
        }
    }
}

fn apply_process_set_args(
    input: &ProcessSetArgs,
    settings: &mut RuntimeSettings,
    default_runtime_settings: &RuntimeSettings,
    validation_context: Option<&RuntimeModelValidationContext>,
) -> Result<()> {
    match input {
        ProcessSetArgs::Add { target } => apply_process_add_target(settings, target),
        ProcessSetArgs::Update { target } => apply_process_update_target(settings, target),
        ProcessSetArgs::Remove { target } => apply_process_remove_target(settings, target),
        ProcessSetArgs::Defaults => {
            *settings = default_runtime_settings.clone();
            Ok(())
        }
        _ => {
            let input = input
                .as_set_args()
                .expect("non-mutation process set args should convert to SetArgs");
            *settings = merge_runtime_settings_input(settings, &input)?;
            if let Some(validation_context) = validation_context {
                validation_context.validate(settings)?;
            }
            Ok(())
        }
    }?;

    normalize_runtime_quantities(settings)?;
    Ok(())
}

fn apply_process_add_target(
    settings: &mut RuntimeSettings,
    target: &ProcessAddTarget,
) -> Result<()> {
    match target {
        ProcessAddTarget::Quantity { name, kind, pairs } => {
            let entry = merge_named_settings(
                &quantity_template(kind).ok_or_else(|| eyre!("Unknown quantity kind '{kind}'"))?,
                pairs,
                &format!("new quantity '{name}'"),
            )?;
            add_named_map_entry(&mut settings.quantities, name, entry, "quantity")
        }
        ProcessAddTarget::Observable { name, pairs } => {
            let entry = merge_named_settings(
                &observable_template(),
                pairs,
                &format!("new observable '{name}'"),
            )?;
            add_named_map_entry(&mut settings.observables, name, entry, "observable")
        }
        ProcessAddTarget::Selector { name, kind, pairs } => {
            let entry = merge_named_settings(
                &selector_template(kind).ok_or_else(|| eyre!("Unknown selector kind '{kind}'"))?,
                pairs,
                &format!("new selector '{name}'"),
            )?;
            add_named_map_entry(&mut settings.selectors, name, entry, "selector")
        }
    }
}

fn apply_process_update_target(
    settings: &mut RuntimeSettings,
    target: &ProcessUpdateTarget,
) -> Result<()> {
    match target {
        ProcessUpdateTarget::Quantity { name, pairs } => {
            update_named_map_entry(&mut settings.quantities, name, pairs, "quantity")
        }
        ProcessUpdateTarget::Observable { name, pairs } => {
            update_named_map_entry(&mut settings.observables, name, pairs, "observable")
        }
        ProcessUpdateTarget::Selector { name, pairs } => {
            update_named_map_entry(&mut settings.selectors, name, pairs, "selector")
        }
    }
}

fn apply_process_remove_target(
    settings: &mut RuntimeSettings,
    target: &ProcessRemoveTarget,
) -> Result<()> {
    match target {
        ProcessRemoveTarget::Quantity { name } => {
            remove_named_map_entry(&mut settings.quantities, name, "quantity")
        }
        ProcessRemoveTarget::Observable { name } => {
            remove_named_map_entry(&mut settings.observables, name, "observable")
        }
        ProcessRemoveTarget::Selector { name } => {
            remove_named_map_entry(&mut settings.selectors, name, "selector")
        }
    }
}

fn merge_named_settings<T>(base: &T, pairs: &[KvPair], label: &str) -> Result<T>
where
    T: Serialize + DeserializeOwned,
{
    let fig = Figment::from(Serialized::defaults(base));
    SetArgs::Kv {
        pairs: pairs.to_vec(),
    }
    .merge_figment(fig)?
    .extract()
    .with_context(|| format!("While building {label}"))
}

fn add_named_map_entry<T>(
    map: &mut BTreeMap<String, T>,
    name: &str,
    entry: T,
    label: &str,
) -> Result<()> {
    if map.contains_key(name) {
        return Err(eyre!("A {label} named '{name}' already exists"));
    }
    map.insert(name.to_string(), entry);
    Ok(())
}

fn update_named_map_entry<T>(
    map: &mut BTreeMap<String, T>,
    name: &str,
    pairs: &[KvPair],
    label: &str,
) -> Result<()>
where
    T: Clone + Serialize + DeserializeOwned,
{
    let current = map
        .get(name)
        .cloned()
        .ok_or_else(|| eyre!("No {label} named '{name}'"))?;
    let updated = merge_named_settings(&current, pairs, &format!("{label} '{name}'"))?;
    map.insert(name.to_string(), updated);
    Ok(())
}

fn remove_named_map_entry<T>(map: &mut BTreeMap<String, T>, name: &str, label: &str) -> Result<()> {
    if map.remove(name).is_none() {
        return Err(eyre!("No {label} named '{name}'"));
    }
    Ok(())
}

use serde_json::Value as J;
use serde_yaml::Value as Y;

fn toml_contains_path(value: &toml::Value, path: &[&str]) -> bool {
    match path.split_first() {
        None => true,
        Some((head, tail)) => value
            .as_table()
            .and_then(|table| table.get(*head))
            .is_some_and(|next| toml_contains_path(next, tail)),
    }
}

fn json_contains_path(value: &JsonValue, path: &[&str]) -> bool {
    match path.split_first() {
        None => true,
        Some((head, tail)) => value
            .as_object()
            .and_then(|table| table.get(*head))
            .is_some_and(|next| json_contains_path(next, tail)),
    }
}

fn infer_cli_value(raw: &str) -> Result<J> {
    // 1) Try strict JSON (numbers/bools work; strings need quotes)
    if let Ok(v) = json5::from_str::<J>(raw) {
        return Ok(v);
    }
    // 2) YAML scalars: true/false, 42, 3.14, and bare words -> string
    if let Ok(v) = serde_yaml::from_str::<Y>(raw) {
        return yaml_to_json(v).with_context(|| format!("While trying yaml on :{raw}"));
    }
    // 3) Fallback: plain string
    Ok(J::String(raw.to_string()))
}

fn json_number_to_f64(value: &serde_json::Number) -> Result<f64> {
    value
        .as_f64()
        .ok_or_else(|| eyre!("Could not represent JSON number '{value}' as f64"))
}

fn parse_runtime_model_setting_value(value: &J) -> Result<(F<f64>, F<f64>)> {
    match value {
        J::Number(number) => Ok((F(json_number_to_f64(number)?), F(0.0))),
        J::String(string) => {
            let parsed = parse_model_parameter_value(string)?;
            Ok((parsed.re, parsed.im))
        }
        J::Array(entries) if entries.len() == 2 => {
            let parse_component = |entry: &J| -> Result<F<f64>> {
                match entry {
                    J::Number(number) => Ok(F(json_number_to_f64(number)?)),
                    other => Err(eyre!(
                        "Runtime model setting components must be numeric, found {other:?}"
                    )),
                }
            };
            Ok((parse_component(&entries[0])?, parse_component(&entries[1])?))
        }
        other => Err(eyre!(
            "Runtime model settings must be specified as a number, a complex string, or a two-element numeric array, found {other:?}"
        )),
    }
}

#[allow(clippy::type_complexity)]
fn extract_runtime_model_updates(value: &mut Dict) -> Result<BTreeMap<String, (F<f64>, F<f64>)>> {
    let Some(model_value) = value.remove("model") else {
        return Ok(BTreeMap::new());
    };

    let FigmentValue::Dict(_, model_object) = model_value else {
        return Err(eyre!(
            "The runtime settings 'model' block must be a table/object"
        ));
    };

    model_object
        .into_iter()
        .map(|(parameter_name, value)| {
            parse_runtime_model_setting_value(&value.deserialize()?)
                .map(|parsed| (parameter_name.clone(), parsed))
                .with_context(|| format!("While parsing runtime model setting '{parameter_name}'"))
        })
        .collect()
}

#[derive(Clone)]
struct RuntimeModelValidationContext {
    model: gammalooprs::model::Model,
    model_parameters: gammalooprs::model::InputParamCard<F<f64>>,
}

impl RuntimeModelValidationContext {
    fn from_state(state: &State) -> Self {
        Self {
            model: state.model.clone(),
            model_parameters: state.model_parameters.clone(),
        }
    }

    fn validate(&self, settings: &RuntimeSettings) -> Result<()> {
        let mut possibilities = self
            .model_parameters
            .keys()
            .map(|symbol| symbol.to_string())
            .collect::<Vec<_>>();
        possibilities.sort();

        for (parameter_name, value) in &settings.model.external_parameters {
            let parameter_type = external_model_parameter_type(&self.model, parameter_name)
                .ok_or_else(|| eyre!("No model parameter named '{parameter_name}'"))
                .with_note(|| {
                    format!(
                        "Possible model parameters are: {}",
                        possibilities.join(", ")
                    )
                })?;

            let symbol = UFOSymbol::from(parameter_name.as_str());
            if !self.model_parameters.contains_key(&symbol) {
                return Err(eyre!(
                    "Model parameter '{parameter_name}' cannot be overridden because it is not present in the shared top-level model_parameters.json"
                ))
                .with_note(|| format!("Possible model parameters are: {}", possibilities.join(", ")));
            }

            validate_model_parameter_type(
                parameter_name,
                parameter_type,
                &Complex::new(value.0, value.1),
            )?;
        }

        Ok(())
    }
}

fn merge_runtime_settings_input(
    settings: &RuntimeSettings,
    input: &SetArgs,
) -> Result<RuntimeSettings> {
    let mut settings_without_model = settings.clone();
    let preserved_model = settings_without_model.model.clone();
    settings_without_model.model = Default::default();

    let mut updates: Dict = input.merge_figment(Figment::new())?.extract()?;
    let model_updates = extract_runtime_model_updates(&mut updates)?;
    // Normalize aliases before merging with serialized settings: Serde only sees
    // one spelling per field, even when the stored value uses the canonical name.
    if let Some(FigmentValue::Dict(_, sampling)) = updates.get_mut("sampling") {
        for (alias, canonical) in SamplingSettingsParser::FIELD_ALIASES {
            if let Some(value) = sampling.remove(alias) {
                if sampling.contains_key(canonical) {
                    return Err(eyre!(
                        "Runtime settings update specifies both 'sampling.{alias}' and 'sampling.{canonical}'"
                    ));
                }
                sampling.insert(canonical.to_string(), value);
            }
        }
    }
    // Switching general.loop_rotation between its legacy single-axis table
    // (`axis`, `images`) and multi-axis table (`axes`, `deduplicate`) would
    // otherwise merge keys from both forms and fail untagged deserialization.
    if let (Some(FigmentValue::Dict(_, general)), Some(existing)) = (
        updates.get("general"),
        &settings_without_model.general.loop_rotation,
    ) {
        if let Some(FigmentValue::Dict(_, loop_rotation)) = general.get("loop_rotation") {
            let existing_is_single = existing.axes.len() == 1 && !existing.deduplicate;
            let update_has_single_keys =
                loop_rotation.contains_key("axis") || loop_rotation.contains_key("images");
            let update_has_multi_keys =
                loop_rotation.contains_key("axes") || loop_rotation.contains_key("deduplicate");
            if (existing_is_single && update_has_multi_keys && !update_has_single_keys)
                || (!existing_is_single && update_has_single_keys && !update_has_multi_keys)
            {
                settings_without_model.general.loop_rotation = None;
            }
        }
    }
    let mut merged_settings: RuntimeSettings = if updates.is_empty() {
        settings.clone()
    } else {
        Figment::from(Serialized::defaults(&settings_without_model))
            .merge(Serialized::defaults(updates))
            .extract()?
    };
    merged_settings.model = preserved_model;
    for (parameter_name, value) in model_updates {
        merged_settings
            .model
            .external_parameters
            .insert(parameter_name, value);
    }

    normalize_runtime_quantities(&mut merged_settings)?;
    Ok(merged_settings)
}

fn normalize_runtime_quantities(settings: &mut RuntimeSettings) -> Result<()> {
    settings.quantities = std::mem::take(&mut settings.quantities)
        .into_iter()
        .map(|(name, quantity)| quantity.try_normalized().map(|quantity| (name, quantity)))
        .collect::<Result<_, _>>()?;
    Ok(())
}

fn yaml_to_json(v: Y) -> Result<J> {
    match v {
        Y::Null => Ok(J::Null),
        Y::Bool(b) => Ok(J::Bool(b)),
        Y::Number(n) => {
            if let Some(i) = n.as_i64() {
                Ok(J::Number(i.into()))
            } else if let Some(f) = n.as_f64() {
                Ok(J::Number(serde_json::Number::from_f64(f).unwrap()))
            } else {
                Ok(J::String(n.to_string()))
            }
        }
        Y::String(s) => Ok(J::String(s)),
        Y::Sequence(values) => values
            .into_iter()
            .map(yaml_to_json)
            .collect::<Result<Vec<_>>>()
            .map(J::Array),
        Y::Mapping(entries) => {
            let mut object = serde_json::Map::with_capacity(entries.len());
            for (key, value) in entries {
                let key = match key {
                    Y::String(s) => s,
                    Y::Bool(b) => b.to_string(),
                    Y::Number(n) => n.to_string(),
                    Y::Null => "null".to_string(),
                    other => {
                        return Err(eyre!(
                            "Unsupported YAML mapping key in CLI key-value: {:?}",
                            other
                        ));
                    }
                };
                object.insert(key, yaml_to_json(value)?);
            }
            Ok(J::Object(object))
        }
        other => Err(eyre!(
            "Unsupported YAML value in CLI key-value: {:?}",
            other
        )),
    }
}

#[cfg(test)]
mod test {
    use std::str::FromStr;

    use clap::Parser;
    use figment::providers::Serialized;
    use figment::Figment;
    use gammalooprs::graph::Graph;
    use gammalooprs::initialisation::test_initialise;
    use gammalooprs::model::{ModelGammaLoopExt, ParameterNature, ParameterType, UFOSymbol};
    use gammalooprs::observables::{
        FilterQuantity, PairQuantity, QuantityComputation, QuantityOrder, QuantityOrdering,
        QuantitySettings, SelectorDefinitionSettings,
    };
    use gammalooprs::settings::global::OrientationPattern;
    use gammalooprs::settings::RuntimeSettings;
    use gammalooprs::utils::{load_generic_model, F};
    use serde::{Deserialize, Serialize};
    use spenso::algebra::complex::Complex;

    use crate::model_parameters::{
        model_value_format_hint, parse_model_parameter_value, MODEL_COMPLEX_VALUE_FORMAT_HINT,
        MODEL_REAL_VALUE_FORMAT_HINT,
    };
    use crate::state::{ProcessRef, State};
    use crate::tracing::{
        get_stderr_log_filter, set_stderr_log_filter, set_stderr_log_filter_override,
    };
    use crate::{CLISettings, Repl};

    use super::super::Commands;
    use super::{
        apply_process_set_args, validate_model_parameter_type, KvPair, ModelSetValue,
        ProcessAddTarget, ProcessArgs, ProcessRemoveTarget, ProcessSetArgs, ProcessUpdateTarget,
        Set, SetArgs,
    };

    fn build_generated_scalar_bubble_state(process_names: &[&str]) -> State {
        test_initialise().expect("test initialisation should succeed");
        let mut state = State::new_test();
        state.model = load_generic_model("scalars");
        state.model_parameters = state.model.default_param_card();
        let graph_path =
            crate::test_workspace_root().join("tests/resources/graphs/scalar_bubble.dot");
        let graphs = Graph::from_dot_path(&graph_path, &state.model)
            .expect("scalar bubble graph fixture should load");

        for process_name in process_names {
            state
                .import_graphs(
                    graphs.clone(),
                    crate::state::GraphImportOptions {
                        process_name: Some((*process_name).to_string()),
                        process_id: None,
                        process_definition: None,
                        integrand_name: Some("default".to_string()),
                        overwrite: false,
                        append: false,
                    },
                )
                .expect("graph import should succeed");
        }

        let runtime_defaults = RuntimeSettings::default();
        state
            .generate_integrands(&CLISettings::default().global, (&runtime_defaults).into())
            .expect("integrand generation should succeed");
        state
    }

    fn first_integrand_name(state: &State, process_id: usize) -> String {
        state.process_list.processes[process_id]
            .get_integrand_names()
            .into_iter()
            .next()
            .expect("fixture process should expose one integrand")
            .to_string()
    }

    #[test]
    fn serialize_complex() {
        let s = Complex::new(F(1.), F(-2.));
        let j = serde_json::to_string(&s).unwrap();
        assert_eq!(j, r#"{"re":1.0,"im":-2.0}"#.to_string());
    }

    #[test]
    fn parse_model_parameter_value_supports_real_literals() {
        let parsed = parse_model_parameter_value("-1.0e12").unwrap();
        assert_eq!(parsed, Complex::new(F(-1.0e12), F(0.0)));
    }

    #[test]
    fn parse_model_parameter_value_supports_i_and_j_suffixes() {
        let with_i = parse_model_parameter_value("-1.0e13-33.0e12i").unwrap();
        let with_j = parse_model_parameter_value("-1.0e13+33.0e12j").unwrap();
        let pure_imag = parse_model_parameter_value("-2.5j").unwrap();

        assert_eq!(with_i, Complex::new(F(-1.0e13), F(-33.0e12)));
        assert_eq!(with_j, Complex::new(F(-1.0e13), F(33.0e12)));
        assert_eq!(pure_imag, Complex::new(F(0.0), F(-2.5)));
    }

    #[test]
    fn parse_model_parameter_value_rejects_legacy_json_style() {
        let err = parse_model_parameter_value("{re:1.0,im:0.0}").unwrap_err();
        assert!(err.to_string().contains(MODEL_COMPLEX_VALUE_FORMAT_HINT));

        let err = parse_model_parameter_value("[1.0,0.0]").unwrap_err();
        assert!(err.to_string().contains(MODEL_COMPLEX_VALUE_FORMAT_HINT));
    }

    #[test]
    fn model_value_format_hint_depends_on_parameter_type() {
        assert_eq!(
            model_value_format_hint(Some(ParameterType::Real)),
            MODEL_REAL_VALUE_FORMAT_HINT
        );
        assert_eq!(
            model_value_format_hint(Some(ParameterType::Complex)),
            MODEL_COMPLEX_VALUE_FORMAT_HINT
        );
        assert_eq!(
            model_value_format_hint(None),
            MODEL_COMPLEX_VALUE_FORMAT_HINT
        );
    }

    #[test]
    fn validate_model_parameter_type_rejects_imaginary_part_for_real_parameters() {
        let err = validate_model_parameter_type(
            "alpha",
            ParameterType::Real,
            &Complex::new(F(1.0), F(2.0)),
        )
        .unwrap_err();
        assert!(err
            .to_string()
            .contains("cannot be assigned an imaginary component"));
        assert!(err.to_string().contains(MODEL_REAL_VALUE_FORMAT_HINT));
    }

    #[test]
    fn validate_model_parameter_type_accepts_complex_values_for_imaginary_parameters() {
        validate_model_parameter_type(
            "alpha",
            ParameterType::Complex,
            &Complex::new(F(1.0), F(2.0)),
        )
        .unwrap();
    }

    #[test]
    fn merge_runtime_settings_input_preserves_existing_model_overrides() {
        let mut settings = RuntimeSettings::default();
        settings
            .model
            .external_parameters
            .insert("mass_scalar_2".to_string(), (F(2.0), F(0.0)));

        let merged = super::merge_runtime_settings_input(
            &settings,
            &SetArgs::Kv {
                pairs: vec![KvPair {
                    key: "integrator.n_start".to_string(),
                    value: "123".to_string(),
                }],
            },
        )
        .unwrap();

        assert_eq!(merged.integrator.n_start, 123);
        assert_eq!(
            merged.model.external_parameters.get("mass_scalar_2"),
            Some(&(F(2.0), F(0.0)))
        );
    }

    #[test]
    fn merge_runtime_settings_input_accepts_model_block_updates() {
        let merged = super::merge_runtime_settings_input(
            &RuntimeSettings::default(),
            &SetArgs::String {
                string: "[model]\nmass_scalar_2 = [1.0, 0.0]\n".to_string(),
            },
        )
        .unwrap();

        assert_eq!(
            merged.model.external_parameters.get("mass_scalar_2"),
            Some(&(F(1.0), F(0.0)))
        );
    }

    #[test]
    fn merge_runtime_settings_input_normalizes_sampling_aliases() {
        let settings: RuntimeSettings = toml::from_str(
            r#"
[sampling]
graphs = "monte_carlo"
sampling_multichanneling = true
sampling_channels = "monte_carlo"
sampling_channel_weight = "ose"
default_channel_selection = ["auto:lmb"]
alpha = 2.0
[integrator]
n_start = 321
"#,
        )
        .unwrap();
        let string = r#"
[sampling]
lmb_multichanneling = false
lmb_channels = "summed"
lmb_channel_weight = "map_density"
"#;
        let mut expected = settings.clone();
        expected.sampling = toml::from_str(
            "graphs = 'monte_carlo'\nsampling_multichanneling = false\nalpha = 2.0\ndefault_channel_selection = ['auto:lmb']",
        )
        .unwrap();
        for input in [
            SetArgs::String {
                string: string.to_string(),
            },
            SetArgs::Kv {
                pairs: [
                    "sampling.lmb_multichanneling=false",
                    "sampling.lmb_channels=summed",
                    "sampling.lmb_channel_weight=map_density",
                ]
                .map(|pair| pair.parse().unwrap())
                .to_vec(),
            },
        ] {
            let merged = super::merge_runtime_settings_input(&settings, &input).unwrap();
            assert_eq!(merged, expected);
        }
        assert_eq!(
            super::merge_runtime_settings_input(&settings, &SetArgs::Stored).unwrap(),
            settings
        );
    }

    #[test]
    fn merge_runtime_settings_input_rejects_conflicting_sampling_aliases() {
        for (alias, canonical, value) in [
            ("lmb_multichanneling", "sampling_multichanneling", "true"),
            ("lmb_channels", "sampling_channels", "'summed'"),
            ("lmb_channel_weight", "sampling_channel_weight", "'ose'"),
        ] {
            for input in [
                SetArgs::String {
                    string: format!("[sampling]\n{alias} = {value}\n{canonical} = {value}"),
                },
                SetArgs::Kv {
                    pairs: [alias, canonical]
                        .map(|key| KvPair {
                            key: format!("sampling.{key}"),
                            value: value.to_string(),
                        })
                        .to_vec(),
                },
            ] {
                let error =
                    super::merge_runtime_settings_input(&RuntimeSettings::default(), &input)
                        .unwrap_err();
                assert!(error.to_string().contains(&format!(
                    "specifies both 'sampling.{alias}' and 'sampling.{canonical}'"
                )));
            }
        }
    }

    #[test]
    fn merge_runtime_settings_input_accepts_file_model_and_sampling_updates() {
        let mut settings = RuntimeSettings::default();
        settings
            .model
            .external_parameters
            .insert("mass_scalar_1".to_string(), (F(2.0), F(0.0)));
        settings.sampling = toml::from_str(
            "sampling_multichanneling = true\nsampling_channel_weight = 'ose'\ndefault_channel_selection = ['auto:lmb']",
        )
        .unwrap();
        settings.integrator.n_start = 321;
        for (extension, contents) in [
            (
                "toml",
                "[model]\nmass_scalar_2 = [3.0, 1.0]\n[sampling]\nlmb_multichanneling = false\nlmb_channel_weight = 'map_density'",
            ),
            (
                "json",
                r#"{"model":{"mass_scalar_2":[3.0,1.0]},"sampling":{"lmb_multichanneling":false,"lmb_channel_weight":"map_density"}}"#,
            ),
        ] {
            let file = std::env::temp_dir().join(format!(
                "gammaloop_runtime_sampling_aliases_{}.{extension}",
                std::process::id()
            ));
            std::fs::write(&file, contents).unwrap();
            let result = super::merge_runtime_settings_input(
                &settings,
                &SetArgs::File { file: file.clone() },
            );
            std::fs::remove_file(&file).unwrap();
            let mut expected = settings.clone();
            expected.sampling = toml::from_str("default_channel_selection = ['auto:lmb']").unwrap();
            expected
                .model
                .external_parameters
                .insert("mass_scalar_2".to_string(), (F(3.0), F(1.0)));
            assert_eq!(result.unwrap(), expected);
            assert!(
                super::merge_runtime_settings_input(&settings, &SetArgs::File { file }).is_err()
            );
        }
    }

    #[test]
    fn process_settings_reject_non_overridable_model_parameters() {
        let mut state = State::new_test();
        state.model = load_generic_model("sm");
        state.model_parameters = state.model.default_param_card();
        let removable_parameter = state
            .model
            .parameters()
            .iter()
            .find(|parameter| {
                parameter.nature == ParameterNature::External
                    && state
                        .model_parameters
                        .contains_key(&UFOSymbol::from(parameter.name.as_str()))
            })
            .expect("SM model must contain at least one overridable external parameter")
            .name
            .to_string();
        state
            .model_parameters
            .remove(&UFOSymbol::from(removable_parameter.as_str()));
        let validation_context = super::RuntimeModelValidationContext::from_state(&state);
        let mut settings = RuntimeSettings::default();

        let err = super::apply_process_set_args(
            &ProcessSetArgs::Kv {
                pairs: vec![KvPair {
                    key: format!("model.{removable_parameter}"),
                    value: "1.0".to_string(),
                }],
            },
            &mut settings,
            &RuntimeSettings::default(),
            Some(&validation_context),
        )
        .unwrap_err();

        assert!(err
            .to_string()
            .contains("cannot be overridden because it is not present"));
    }

    #[test]
    fn process_settings_reject_invalid_model_value_types() {
        let mut state = State::new_test();
        state.model = load_generic_model("sm");
        state.model_parameters = state.model.default_param_card();
        let parameter = state
            .model
            .parameters()
            .iter()
            .find(|parameter| {
                parameter.nature == ParameterNature::External
                    && parameter.parameter_type == ParameterType::Real
            })
            .expect("expected at least one external real model parameter")
            .name
            .to_string();
        let validation_context = super::RuntimeModelValidationContext::from_state(&state);
        let mut settings = RuntimeSettings::default();

        let err = super::apply_process_set_args(
            &ProcessSetArgs::Kv {
                pairs: vec![KvPair {
                    key: format!("model.{parameter}"),
                    value: "1.0+2.0i".to_string(),
                }],
            },
            &mut settings,
            &RuntimeSettings::default(),
            Some(&validation_context),
        )
        .unwrap_err();

        assert!(err
            .to_string()
            .contains("cannot be assigned an imaginary component"));
    }

    #[test]
    fn parse_set_process_defaults() {
        let cmd = Set::from_str("set process -p epem_a_tth -i LO defaults").unwrap();

        match cmd {
            Set::Process { input, process } => {
                assert_eq!(input, ProcessSetArgs::Defaults);
                assert_eq!(
                    process.process,
                    Some(ProcessRef::Unqualified("epem_a_tth".to_string()))
                );
                assert_eq!(process.integrand_name, Some("LO".to_string()));
            }
            other => panic!("Expected set process command, got {other:?}"),
        }
    }

    #[test]
    fn parse_set_model_targeted_defaults() {
        let cmd = Set::from_str("set model -p epem_a_tth -i LO defaults").unwrap();

        match cmd {
            Set::Model { target, values } => {
                assert_eq!(
                    target.process,
                    Some(ProcessRef::Unqualified("epem_a_tth".to_string()))
                );
                assert_eq!(target.integrand_name, Some("LO".to_string()));
                assert_eq!(values, vec![ModelSetValue::Defaults]);
            }
            other => panic!("Expected set model command, got {other:?}"),
        }
    }

    #[test]
    fn parse_set_model_targeted_assignment() {
        let cmd = Set::from_str("set model -i LO alpha=1.0+2.0i").unwrap();

        match cmd {
            Set::Model { target, values } => {
                assert_eq!(target.process, None);
                assert_eq!(target.integrand_name, Some("LO".to_string()));
                assert_eq!(
                    values,
                    vec![ModelSetValue::Assignment(KvPair {
                        key: "alpha".to_string(),
                        value: "1.0+2.0i".to_string(),
                    })]
                );
            }
            other => panic!("Expected set model command, got {other:?}"),
        }
    }

    #[test]
    fn defaults_is_rejected_outside_set_process() {
        let err = SetArgs::Defaults.merge_figment(Figment::new()).unwrap_err();
        assert!(err
            .to_string()
            .contains("'defaults' is only supported for 'set process'"));
    }

    #[test]
    fn parse_set_process_string() {
        let repl = Repl::try_parse_from([
            "gammaloop",
            "set",
            "process",
            "-p",
            "epem_a_tth",
            "-i",
            "LO",
            "string",
            "alpha = 2",
        ])
        .unwrap();

        let cmd = match repl.command {
            Commands::Set(set) => set,
            other => panic!("Expected set command, got {other:?}"),
        };

        match cmd {
            Set::Process { input, process } => {
                assert_eq!(
                    input,
                    ProcessSetArgs::String {
                        string: "alpha = 2".to_string()
                    }
                );
                assert_eq!(
                    process.process,
                    Some(ProcessRef::Unqualified("epem_a_tth".to_string()))
                );
                assert_eq!(process.integrand_name, Some("LO".to_string()));
            }
            other => panic!("Expected set process command, got {other:?}"),
        }
    }

    #[test]
    fn parse_set_process_string_multiline() {
        let multiline = "alpha = 2\nbeta = true\n";
        let repl = Repl::try_parse_from([
            "gammaloop",
            "set",
            "process",
            "-p",
            "epem_a_tth",
            "-i",
            "LO",
            "string",
            multiline,
        ])
        .unwrap();

        let cmd = match repl.command {
            Commands::Set(set) => set,
            other => panic!("Expected set command, got {other:?}"),
        };

        match cmd {
            Set::Process { input, .. } => {
                assert_eq!(
                    input,
                    ProcessSetArgs::String {
                        string: multiline.to_string()
                    }
                );
            }
            other => panic!("Expected set process command, got {other:?}"),
        }
    }

    #[test]
    fn parse_set_process_add_quantity() {
        let cmd = Set::from_str(
            "set process -p epem_a_tth -i LO add quantity top_pt particle quantity=PT",
        )
        .unwrap();

        match cmd {
            Set::Process { input, process } => {
                assert_eq!(
                    input,
                    ProcessSetArgs::Add {
                        target: ProcessAddTarget::Quantity {
                            name: "top_pt".to_string(),
                            kind: "particle".to_string(),
                            pairs: vec![KvPair {
                                key: "quantity".to_string(),
                                value: "PT".to_string(),
                            }],
                        }
                    }
                );
                assert_eq!(
                    process.process,
                    Some(ProcessRef::Unqualified("epem_a_tth".to_string()))
                );
                assert_eq!(process.integrand_name, Some("LO".to_string()));
            }
            other => panic!("Expected set process command, got {other:?}"),
        }
    }

    #[test]
    fn parse_set_process_add_quantity_with_negative_integer_list() {
        let cmd = Set::from_str(
            "set process -p epem_a_tth -i LO add quantity jets jet quantity=PT clustered_pdgs=[-1,1,21,82]",
        )
        .unwrap();

        match cmd {
            Set::Process { input, .. } => {
                assert_eq!(
                    input,
                    ProcessSetArgs::Add {
                        target: ProcessAddTarget::Quantity {
                            name: "jets".to_string(),
                            kind: "jet".to_string(),
                            pairs: vec![
                                KvPair {
                                    key: "quantity".to_string(),
                                    value: "PT".to_string(),
                                },
                                KvPair {
                                    key: "clustered_pdgs".to_string(),
                                    value: "[-1,1,21,82]".to_string(),
                                },
                            ],
                        }
                    }
                );
            }
            other => panic!("Expected set process command, got {other:?}"),
        }
    }

    #[test]
    fn parse_set_process_update_observable() {
        let cmd = Set::from_str(
            "set process -p epem_a_tth -i LO update observable top_pt_hist n_bins=100",
        )
        .unwrap();

        match cmd {
            Set::Process { input, .. } => {
                assert_eq!(
                    input,
                    ProcessSetArgs::Update {
                        target: ProcessUpdateTarget::Observable {
                            name: "top_pt_hist".to_string(),
                            pairs: vec![KvPair {
                                key: "n_bins".to_string(),
                                value: "100".to_string(),
                            }],
                        }
                    }
                );
            }
            other => panic!("Expected set process command, got {other:?}"),
        }
    }

    #[test]
    fn parse_set_process_remove_selector() {
        let cmd = Set::from_str("set process -p epem_a_tth -i LO remove selector top_cut").unwrap();

        match cmd {
            Set::Process { input, .. } => {
                assert_eq!(
                    input,
                    ProcessSetArgs::Remove {
                        target: ProcessRemoveTarget::Selector {
                            name: "top_cut".to_string(),
                        }
                    }
                );
            }
            other => panic!("Expected set process command, got {other:?}"),
        }
    }

    #[test]
    fn set_process_without_targets_applies_to_all_generated_integrands() {
        let mut state =
            build_generated_scalar_bubble_state(&["scalar_bubble", "scalar_bubble_copy"]);
        let mut cli_settings = CLISettings::default();
        let mut default_runtime_settings = RuntimeSettings::default();

        Set::Process {
            input: ProcessSetArgs::Kv {
                pairs: vec![KvPair {
                    key: "integrator.n_start".to_string(),
                    value: "321".to_string(),
                }],
            },
            process: ProcessArgs {
                process: None,
                integrand_name: None,
            },
        }
        .run(&mut state, &mut cli_settings, &mut default_runtime_settings)
        .expect("set process should apply to every generated integrand");

        for process_id in 0..state.process_list.processes.len() {
            let integrand_name = first_integrand_name(&state, process_id);
            let settings = state
                .process_list
                .get_integrand(process_id, &integrand_name)
                .expect("integrand should exist")
                .get_settings()
                .expect("fixture integrand should be generated");
            assert_eq!(settings.integrator.n_start, 321);
        }
    }

    #[test]
    fn set_process_without_integrand_applies_to_all_generated_integrands_in_one_process() {
        let mut state =
            build_generated_scalar_bubble_state(&["scalar_bubble", "scalar_bubble_copy"]);
        let mut cli_settings = CLISettings::default();
        let mut default_runtime_settings = RuntimeSettings::default();

        Set::Process {
            input: ProcessSetArgs::Kv {
                pairs: vec![KvPair {
                    key: "integrator.n_start".to_string(),
                    value: "654".to_string(),
                }],
            },
            process: ProcessArgs {
                process: Some(ProcessRef::Id(0)),
                integrand_name: None,
            },
        }
        .run(&mut state, &mut cli_settings, &mut default_runtime_settings)
        .expect("set process should apply to every generated integrand in the selected process");

        let first_integrand = first_integrand_name(&state, 0);
        let first_settings = state
            .process_list
            .get_integrand(0, &first_integrand)
            .expect("first integrand should exist")
            .get_settings()
            .expect("first integrand should be generated");
        assert_eq!(first_settings.integrator.n_start, 654);

        let second_integrand = first_integrand_name(&state, 1);
        let second_settings = state
            .process_list
            .get_integrand(1, &second_integrand)
            .expect("second integrand should exist")
            .get_settings()
            .expect("second integrand should be generated");
        assert_eq!(
            second_settings.integrator.n_start,
            RuntimeSettings::default().integrator.n_start
        );
    }

    #[test]
    fn set_process_rejects_integrand_without_process_target() {
        let mut state = build_generated_scalar_bubble_state(&["scalar_bubble"]);
        let mut cli_settings = CLISettings::default();
        let mut default_runtime_settings = RuntimeSettings::default();

        let err = Set::Process {
            input: ProcessSetArgs::Kv {
                pairs: vec![KvPair {
                    key: "integrator.n_start".to_string(),
                    value: "321".to_string(),
                }],
            },
            process: ProcessArgs {
                process: None,
                integrand_name: Some("default".to_string()),
            },
        }
        .run(&mut state, &mut cli_settings, &mut default_runtime_settings)
        .unwrap_err();

        assert!(err
            .to_string()
            .contains("--integrand-name requires --process for `set process`"));
    }

    #[test]
    fn set_process_updates_are_transactional_across_multiple_targets() {
        let mut state =
            build_generated_scalar_bubble_state(&["scalar_bubble", "scalar_bubble_copy"]);
        let mut cli_settings = CLISettings::default();
        let mut default_runtime_settings = RuntimeSettings::default();

        Set::Process {
            input: ProcessSetArgs::Add {
                target: ProcessAddTarget::Quantity {
                    name: "top_pt".to_string(),
                    kind: "particle".to_string(),
                    pairs: vec![
                        KvPair {
                            key: "pdgs".to_string(),
                            value: "[6,-6]".to_string(),
                        },
                        KvPair {
                            key: "quantity".to_string(),
                            value: "PT".to_string(),
                        },
                    ],
                },
            },
            process: ProcessArgs {
                process: Some(ProcessRef::Id(0)),
                integrand_name: Some(first_integrand_name(&state, 0)),
            },
        }
        .run(&mut state, &mut cli_settings, &mut default_runtime_settings)
        .expect("preparing the first target should succeed");

        let err = Set::Process {
            input: ProcessSetArgs::Update {
                target: ProcessUpdateTarget::Quantity {
                    name: "top_pt".to_string(),
                    pairs: vec![KvPair {
                        key: "quantity".to_string(),
                        value: "E".to_string(),
                    }],
                },
            },
            process: ProcessArgs {
                process: None,
                integrand_name: None,
            },
        }
        .run(&mut state, &mut cli_settings, &mut default_runtime_settings)
        .unwrap_err();

        assert!(err.to_string().contains("No quantity named 'top_pt'"));

        let first_integrand_name = first_integrand_name(&state, 0);
        let first_settings = state
            .process_list
            .get_integrand(0, &first_integrand_name)
            .expect("first integrand should exist")
            .get_settings()
            .expect("first integrand should stay generated");
        let QuantitySettings::Particle(quantity) = first_settings
            .quantities
            .get("top_pt")
            .expect("first integrand quantity should remain present")
        else {
            panic!("expected particle quantity");
        };
        assert_eq!(quantity.computation.quantity, Some(FilterQuantity::PT));
    }

    #[test]
    fn process_named_settings_mutations_update_runtime_maps() {
        let defaults = RuntimeSettings::default();
        let mut settings = RuntimeSettings::default();

        apply_process_set_args(
            &ProcessSetArgs::Add {
                target: ProcessAddTarget::Quantity {
                    name: "top_pt".to_string(),
                    kind: "particle".to_string(),
                    pairs: vec![
                        KvPair {
                            key: "pdgs".to_string(),
                            value: "[6,-6]".to_string(),
                        },
                        KvPair {
                            key: "quantity".to_string(),
                            value: "PT".to_string(),
                        },
                    ],
                },
            },
            &mut settings,
            &defaults,
            None,
        )
        .unwrap();

        let quantity = settings
            .quantities
            .get("top_pt")
            .expect("quantity should have been inserted");
        match quantity {
            QuantitySettings::Particle(particle) => {
                assert_eq!(particle.pdgs, vec![6, -6]);
                assert_eq!(
                    particle.computation.computation,
                    QuantityComputation::Scalar
                );
                assert_eq!(particle.computation.quantity, Some(FilterQuantity::PT));
                assert_eq!(
                    particle.computation.ordering,
                    Some(QuantityOrdering::Quantity)
                );
                assert_eq!(particle.computation.order, QuantityOrder::Descending);
            }
            other => panic!("Expected particle quantity, got {other:?}"),
        }

        apply_process_set_args(
            &ProcessSetArgs::Add {
                target: ProcessAddTarget::Observable {
                    name: "top_pt_hist".to_string(),
                    pairs: vec![
                        KvPair {
                            key: "quantity".to_string(),
                            value: "top_pt".to_string(),
                        },
                        KvPair {
                            key: "x_max".to_string(),
                            value: "500.0".to_string(),
                        },
                        KvPair {
                            key: "n_bins".to_string(),
                            value: "50".to_string(),
                        },
                    ],
                },
            },
            &mut settings,
            &defaults,
            None,
        )
        .unwrap();
        let observable = settings
            .observables
            .get("top_pt_hist")
            .expect("observable should have been inserted");
        let gammalooprs::observables::HistogramSettings::Continuous(histogram) =
            &observable.histogram
        else {
            panic!("expected continuous histogram");
        };
        assert_eq!(histogram.n_bins, 50);

        apply_process_set_args(
            &ProcessSetArgs::String {
                string: r#"
[selectors.top_pt_cut]
quantity = "top_pt"
selector = "value_range"
entry_selection = "leading_only"
min = 10.0
max = 500.0
"#
                .to_string(),
            },
            &mut settings,
            &defaults,
            None,
        )
        .unwrap();
        let selector = settings
            .selectors
            .get("top_pt_cut")
            .expect("selector should have been inserted");
        assert_eq!(selector.quantity, "top_pt");
        match &selector.selector {
            SelectorDefinitionSettings::ValueRange(selector) => {
                assert_eq!(selector.min, Some(10.0));
                assert_eq!(selector.max, Some(500.0));
            }
            other => panic!("Expected value-range selector, got {other:?}"),
        }

        apply_process_set_args(
            &ProcessSetArgs::Update {
                target: ProcessUpdateTarget::Observable {
                    name: "top_pt_hist".to_string(),
                    pairs: vec![KvPair {
                        key: "n_bins".to_string(),
                        value: "80".to_string(),
                    }],
                },
            },
            &mut settings,
            &defaults,
            None,
        )
        .unwrap();
        let observable = settings
            .observables
            .get("top_pt_hist")
            .expect("observable should still exist");
        let gammalooprs::observables::HistogramSettings::Continuous(histogram) =
            &observable.histogram
        else {
            panic!("expected continuous histogram");
        };
        assert_eq!(histogram.n_bins, 80);

        apply_process_set_args(
            &ProcessSetArgs::Update {
                target: ProcessUpdateTarget::Selector {
                    name: "top_pt_cut".to_string(),
                    pairs: vec![KvPair {
                        key: "max".to_string(),
                        value: "250.0".to_string(),
                    }],
                },
            },
            &mut settings,
            &defaults,
            None,
        )
        .unwrap();
        match &settings
            .selectors
            .get("top_pt_cut")
            .expect("selector should still exist")
            .selector
        {
            SelectorDefinitionSettings::ValueRange(selector) => {
                assert_eq!(selector.max, Some(250.0));
            }
            other => panic!("Expected value-range selector, got {other:?}"),
        }

        apply_process_set_args(
            &ProcessSetArgs::Remove {
                target: ProcessRemoveTarget::Quantity {
                    name: "top_pt".to_string(),
                },
            },
            &mut settings,
            &defaults,
            None,
        )
        .unwrap();
        assert!(!settings.quantities.contains_key("top_pt"));
    }

    #[test]
    fn process_quantity_normalization_clears_irrelevant_scalar_fields_for_counts() {
        let defaults = RuntimeSettings::default();
        let mut settings = RuntimeSettings::default();

        apply_process_set_args(
            &ProcessSetArgs::Add {
                target: ProcessAddTarget::Quantity {
                    name: "jet_count".to_string(),
                    kind: "jet".to_string(),
                    pairs: vec![
                        KvPair {
                            key: "computation".to_string(),
                            value: "count".to_string(),
                        },
                        KvPair {
                            key: "quantity".to_string(),
                            value: "PT".to_string(),
                        },
                    ],
                },
            },
            &mut settings,
            &defaults,
            None,
        )
        .unwrap();

        let QuantitySettings::Jet(jet) = settings.quantities["jet_count"].clone() else {
            panic!("expected jet quantity");
        };
        assert_eq!(jet.computation.computation, QuantityComputation::Count);
        assert_eq!(jet.computation.quantity, None);
        assert_eq!(jet.computation.pair_quantity, None);
        assert_eq!(jet.computation.ordering, None);
        assert_eq!(jet.computation.order, QuantityOrder::Descending);
    }

    #[test]
    fn process_quantity_normalization_defaults_pair_settings() {
        let defaults = RuntimeSettings::default();
        let mut settings = RuntimeSettings::default();

        apply_process_set_args(
            &ProcessSetArgs::Add {
                target: ProcessAddTarget::Quantity {
                    name: "jet_delta_r".to_string(),
                    kind: "jet".to_string(),
                    pairs: vec![KvPair {
                        key: "computation".to_string(),
                        value: "pair".to_string(),
                    }],
                },
            },
            &mut settings,
            &defaults,
            None,
        )
        .unwrap();

        let QuantitySettings::Jet(jet) = settings.quantities["jet_delta_r"].clone() else {
            panic!("expected jet quantity");
        };
        assert_eq!(jet.computation.computation, QuantityComputation::Pair);
        assert_eq!(jet.computation.pair_quantity, Some(PairQuantity::DeltaR));
        assert!(jet.computation.quantity.is_none());
        assert_eq!(jet.computation.ordering, Some(QuantityOrdering::Quantity));
        assert_eq!(jet.computation.order, QuantityOrder::Descending);
    }

    #[test]
    fn process_quantity_normalization_defaults_scalar_ordering_by_source_family() {
        let defaults = RuntimeSettings::default();
        let mut settings = RuntimeSettings::default();

        apply_process_set_args(
            &ProcessSetArgs::Add {
                target: ProcessAddTarget::Quantity {
                    name: "particle_energy".to_string(),
                    kind: "particle".to_string(),
                    pairs: vec![
                        KvPair {
                            key: "pdgs".to_string(),
                            value: "[6,-6]".to_string(),
                        },
                        KvPair {
                            key: "quantity".to_string(),
                            value: "E".to_string(),
                        },
                    ],
                },
            },
            &mut settings,
            &defaults,
            None,
        )
        .unwrap();

        apply_process_set_args(
            &ProcessSetArgs::Add {
                target: ProcessAddTarget::Quantity {
                    name: "jet_energy".to_string(),
                    kind: "jet".to_string(),
                    pairs: vec![KvPair {
                        key: "quantity".to_string(),
                        value: "E".to_string(),
                    }],
                },
            },
            &mut settings,
            &defaults,
            None,
        )
        .unwrap();

        let QuantitySettings::Particle(particle) = settings.quantities["particle_energy"].clone()
        else {
            panic!("expected particle quantity");
        };
        let QuantitySettings::Jet(jet) = settings.quantities["jet_energy"].clone() else {
            panic!("expected jet quantity");
        };

        assert_eq!(
            particle.computation.ordering,
            Some(QuantityOrdering::Quantity)
        );
        assert_eq!(jet.computation.ordering, Some(QuantityOrdering::PT));
    }

    #[test]
    fn process_quantity_normalization_rejects_non_quantity_pair_ordering() {
        let defaults = RuntimeSettings::default();
        let mut settings = RuntimeSettings::default();

        let err = apply_process_set_args(
            &ProcessSetArgs::Add {
                target: ProcessAddTarget::Quantity {
                    name: "jet_delta_r".to_string(),
                    kind: "jet".to_string(),
                    pairs: vec![
                        KvPair {
                            key: "computation".to_string(),
                            value: "pair".to_string(),
                        },
                        KvPair {
                            key: "ordering".to_string(),
                            value: "PT".to_string(),
                        },
                    ],
                },
            },
            &mut settings,
            &defaults,
            None,
        )
        .unwrap_err();

        assert!(err
            .to_string()
            .contains("Pair quantities only support ordering=Quantity"));
    }

    #[test]
    fn process_selector_allows_missing_value_range_minimum() {
        let defaults = RuntimeSettings::default();
        let mut settings = RuntimeSettings::default();

        apply_process_set_args(
            &ProcessSetArgs::String {
                string: r#"
[selectors.top_pt_cut]
quantity = "top_pt"
selector = "value_range"
max = 250.0
"#
                .to_string(),
            },
            &mut settings,
            &defaults,
            None,
        )
        .unwrap();

        let selector = settings.selectors.get("top_pt_cut").unwrap();
        let SelectorDefinitionSettings::ValueRange(selector) = &selector.selector else {
            panic!("expected value-range selector");
        };
        assert_eq!(selector.min, None);
        assert_eq!(selector.max, Some(250.0));
    }

    #[test]
    fn process_observable_accepts_histogram_title_and_type_description() {
        let defaults = RuntimeSettings::default();
        let mut settings = RuntimeSettings::default();

        apply_process_set_args(
            &ProcessSetArgs::Add {
                target: ProcessAddTarget::Observable {
                    name: "top_pt_hist".to_string(),
                    pairs: vec![
                        KvPair {
                            key: "quantity".to_string(),
                            value: "top_pt".to_string(),
                        },
                        KvPair {
                            key: "title".to_string(),
                            value: "\"Leading top pT\"".to_string(),
                        },
                        KvPair {
                            key: "type_description".to_string(),
                            value: "SB".to_string(),
                        },
                    ],
                },
            },
            &mut settings,
            &defaults,
            None,
        )
        .unwrap();

        let observable = settings.observables.get("top_pt_hist").unwrap();
        let gammalooprs::observables::HistogramSettings::Continuous(histogram) =
            &observable.histogram
        else {
            panic!("expected continuous histogram");
        };
        assert_eq!(histogram.title.as_deref(), Some("Leading top pT"));
        assert_eq!(histogram.type_description, "SB");
    }

    #[test]
    fn infer_cli_value_accepts_yaml_sequences() {
        let parsed = super::infer_cli_value("[alphaloop, matad]").unwrap();
        assert_eq!(parsed, serde_json::json!(["alphaloop", "matad"]));
    }

    #[test]
    fn infer_cli_value_accepts_negative_integer_sequences() {
        let parsed = super::infer_cli_value("[-1,1,21,82]").unwrap();
        assert_eq!(parsed, serde_json::json!([-1, 1, 21, 82]));
    }

    #[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
    struct MergeFixture {
        alpha: u64,
        beta: bool,
    }

    #[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
    struct CompileSettingsFixture {
        compilation_mode: String,
        optimization_level: String,
        fast_math: bool,
        unsafe_math: bool,
        custom: Vec<String>,
    }

    #[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
    struct NCoresFixture {
        feyngen: u64,
        generate: u64,
        compile: u64,
        integrate: u64,
    }

    #[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
    struct GenerationFixture {
        compile: CompileSettingsFixture,
    }

    #[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
    struct GlobalFixture {
        generation: GenerationFixture,
        n_cores: NCoresFixture,
    }

    #[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
    struct CliSettingsFixture {
        global: GlobalFixture,
    }

    #[derive(Clone, Debug, Deserialize, PartialEq, Serialize)]
    struct RunLikeFixture {
        cli_settings: CliSettingsFixture,
    }

    #[test]
    fn string_toml_merges_like_file_toml() {
        let defaults = MergeFixture {
            alpha: 1,
            beta: false,
        };
        let toml = "alpha = 123\nbeta = true\n";

        let tmp_name = format!(
            "gammaloop_set_args_test_{}_{}.toml",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        );
        let file_path = std::env::temp_dir().join(tmp_name);
        std::fs::write(&file_path, toml).unwrap();

        let base_a = Figment::from(Serialized::defaults(&defaults));
        let via_file: MergeFixture = SetArgs::File {
            file: file_path.clone(),
        }
        .merge_figment(base_a)
        .unwrap()
        .extract()
        .unwrap();

        let base_b = Figment::from(Serialized::defaults(&defaults));
        let via_string: MergeFixture = SetArgs::String {
            string: toml.to_string(),
        }
        .merge_figment(base_b)
        .unwrap()
        .extract()
        .unwrap();

        let _ = std::fs::remove_file(file_path);
        assert_eq!(via_string, via_file);
        assert_eq!(
            via_string,
            MergeFixture {
                alpha: 123,
                beta: true,
            }
        );
    }

    #[test]
    fn string_toml_preserves_selected_profile_and_source_metadata() {
        let defaults = MergeFixture {
            alpha: 1,
            beta: false,
        };
        let base = Figment::from(Serialized::defaults(&defaults))
            .merge(Serialized::from(
                std::collections::BTreeMap::from([("alpha", 9)]),
                "production",
            ))
            .select("production");
        let merged = SetArgs::String {
            string: "alpha = 123\nbeta = true".to_string(),
        }
        .merge_figment(base)
        .unwrap();

        assert_eq!(merged.profile(), &figment::Profile::new("production"));
        assert_eq!(
            merged.extract::<MergeFixture>().unwrap(),
            MergeFixture {
                alpha: 9,
                beta: true,
            }
        );
        assert_eq!(
            merged.find_metadata("beta").unwrap().name,
            "TOML source string"
        );
    }

    #[test]
    fn toml_file_errors_preserve_source_and_field_metadata() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("settings.toml");
        std::fs::write(&path, "alpha = 'not a number'\nbeta = true").unwrap();
        let error = SetArgs::File { file: path.clone() }
            .merge_figment(Figment::new())
            .unwrap()
            .extract::<MergeFixture>()
            .unwrap_err();

        assert_eq!(error.path, ["alpha"]);
        let metadata = error.metadata.unwrap();
        assert_eq!(metadata.name, "TOML file");
        assert_eq!(metadata.source.unwrap().file_path(), Some(path.as_path()));

        std::fs::remove_file(&path).unwrap();
        let error = SetArgs::File { file: path.clone() }
            .merge_figment(Figment::new())
            .unwrap()
            .extract::<MergeFixture>()
            .unwrap_err();
        assert_eq!(
            error.metadata.unwrap().source.unwrap().file_path(),
            Some(path.as_path())
        );
    }

    #[test]
    fn invalid_toml_strings_report_parser_errors() {
        for string in ["alpha = [", "alpha = 1\nalpha = 2"] {
            let error = SetArgs::String {
                string: string.to_string(),
            }
            .merge_figment(Figment::new())
            .unwrap()
            .extract::<MergeFixture>()
            .unwrap_err();

            assert!(matches!(error.kind, figment::error::Kind::Message(_)));
            assert_eq!(error.metadata.unwrap().name, "TOML source string");
        }
    }

    #[test]
    fn string_toml_supports_multiline_nested_tables() {
        let defaults = RunLikeFixture {
            cli_settings: CliSettingsFixture {
                global: GlobalFixture {
                    generation: GenerationFixture {
                        compile: CompileSettingsFixture {
                            compilation_mode: "c++".to_string(),
                            optimization_level: "O0".to_string(),
                            fast_math: false,
                            unsafe_math: false,
                            custom: vec!["-g".to_string()],
                        },
                    },
                    n_cores: NCoresFixture {
                        feyngen: 1,
                        generate: 1,
                        compile: 1,
                        integrate: 1,
                    },
                },
            },
        };

        let multiline = r#"
[cli_settings.global.generation.compile]
compilation_mode = "assembly"
optimization_level = "O3"
fast_math = true
unsafe_math = true
custom = []

[cli_settings.global.n_cores]
feyngen = 10
generate = 1
compile = 10
integrate = 10
"#;

        let base = Figment::from(Serialized::defaults(&defaults));
        let merged: RunLikeFixture = SetArgs::String {
            string: multiline.to_string(),
        }
        .merge_figment(base)
        .unwrap()
        .extract()
        .unwrap();

        assert_eq!(
            merged
                .cli_settings
                .global
                .generation
                .compile
                .compilation_mode,
            "assembly"
        );
        assert_eq!(
            merged
                .cli_settings
                .global
                .generation
                .compile
                .optimization_level,
            "O3"
        );
        assert_eq!(merged.cli_settings.global.n_cores.feyngen, 10);
        assert_eq!(merged.cli_settings.global.n_cores.generate, 1);
        assert_eq!(merged.cli_settings.global.n_cores.compile, 10);
        assert_eq!(merged.cli_settings.global.n_cores.integrate, 10);
    }

    #[test]
    fn set_model_rejects_internal_parameters() {
        let model = load_generic_model("sm");
        let internal_param = model
            .parameters()
            .iter()
            .find(|param| param.nature == ParameterNature::Internal)
            .expect("SM model must contain internal parameters")
            .name
            .to_string();

        let mut state = State::new_test();
        state.model = model;
        state.model_parameters = state.model.default_param_card();
        assert!(!state
            .model_parameters
            .contains_key(&UFOSymbol::from(internal_param.as_str())));

        let err = Set::Model {
            target: ProcessArgs {
                process: None,
                integrand_name: None,
            },
            values: vec![ModelSetValue::Assignment(KvPair {
                key: internal_param.clone(),
                value: "1.0".to_string(),
            })],
        }
        .run(
            &mut state,
            &mut CLISettings::default(),
            &mut RuntimeSettings::default(),
        )
        .unwrap_err();

        let err_text = format!("{err:?}");
        assert!(!err_text.is_empty());
    }

    #[test]
    fn set_model_rejects_imaginary_component_for_real_parameters() {
        let mut state = State::new_test();
        state.model = load_generic_model("sm");
        state.model_parameters = state.model.default_param_card();
        let parameter = state
            .model
            .parameters()
            .iter()
            .find(|parameter| {
                parameter.nature == ParameterNature::External
                    && parameter.parameter_type == ParameterType::Real
            })
            .expect("expected at least one external real model parameter")
            .name
            .to_string();

        let err = Set::Model {
            target: ProcessArgs {
                process: None,
                integrand_name: None,
            },
            values: vec![ModelSetValue::Assignment(KvPair {
                key: parameter,
                value: "1.0+2.0i".to_string(),
            })],
        }
        .run(
            &mut state,
            &mut CLISettings::default(),
            &mut RuntimeSettings::default(),
        )
        .unwrap_err();

        assert!(err
            .to_string()
            .contains("cannot be assigned an imaginary component"));
    }

    #[test]
    fn updates_global_display_directive_detects_kv_string_and_file_inputs() {
        let tmp_name = format!(
            "gammaloop_set_display_directive_{}_{}.toml",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        );
        let file_path = std::env::temp_dir().join(tmp_name);
        std::fs::write(
            &file_path,
            "[global]\ndisplay_directive = \"warn\"\nlogfile_directive = \"off\"\n",
        )
        .unwrap();

        assert!(SetArgs::Kv {
            pairs: vec![KvPair {
                key: "global.display_directive".to_string(),
                value: "warn".to_string(),
            }]
        }
        .updates_global_display_directive()
        .unwrap());

        assert!(SetArgs::String {
            string: "[global]\ndisplay_directive = \"warn\"\n".to_string(),
        }
        .updates_global_display_directive()
        .unwrap());

        assert!(SetArgs::File {
            file: file_path.clone(),
        }
        .updates_global_display_directive()
        .unwrap());

        assert!(!SetArgs::Kv {
            pairs: vec![KvPair {
                key: "global.n_cores.generate".to_string(),
                value: "4".to_string(),
            }]
        }
        .updates_global_display_directive()
        .unwrap());

        let _ = std::fs::remove_file(file_path);
    }

    #[test]
    fn updates_global_logfile_directive_detects_kv_string_and_file_inputs() {
        let tmp_name = format!(
            "gammaloop_set_logfile_directive_{}_{}.toml",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        );
        let file_path = std::env::temp_dir().join(tmp_name);
        std::fs::write(
            &file_path,
            "[global]\ndisplay_directive = \"warn\"\nlogfile_directive = \"debug\"\n",
        )
        .unwrap();

        assert!(SetArgs::Kv {
            pairs: vec![KvPair {
                key: "global.logfile_directive".to_string(),
                value: "debug".to_string(),
            }]
        }
        .updates_global_logfile_directive()
        .unwrap());

        assert!(SetArgs::String {
            string: "[global]\nlogfile_directive = \"debug\"\n".to_string(),
        }
        .updates_global_logfile_directive()
        .unwrap());

        assert!(SetArgs::File {
            file: file_path.clone(),
        }
        .updates_global_logfile_directive()
        .unwrap());

        assert!(!SetArgs::Kv {
            pairs: vec![KvPair {
                key: "global.display_directive".to_string(),
                value: "warn".to_string(),
            }]
        }
        .updates_global_logfile_directive()
        .unwrap());

        let _ = std::fs::remove_file(file_path);
    }

    #[test]
    fn set_global_display_directive_clears_cli_stderr_override() {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());

        let mut state = State::new_test();
        let mut cli_settings = CLISettings::default();
        let mut runtime_settings = RuntimeSettings::default();

        set_stderr_log_filter("info").unwrap();
        set_stderr_log_filter_override(Some("gammaloop_api=debug,gammalooprs=debug".to_string()))
            .unwrap();

        Set::Global {
            input: SetArgs::Kv {
                pairs: vec![KvPair {
                    key: "global.display_directive".to_string(),
                    value: "warn".to_string(),
                }],
            },
        }
        .run(&mut state, &mut cli_settings, &mut runtime_settings)
        .unwrap();

        assert_eq!(cli_settings.global.display_directive, "warn");
        assert_eq!(get_stderr_log_filter(), "warn");
    }

    #[test]
    fn set_global_logfile_directive_errors_when_file_logger_was_boot_disabled() {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());

        let mut state = State::new_test();
        let mut cli_settings = CLISettings::default();
        let mut runtime_settings = RuntimeSettings::default();

        crate::tracing::set_file_log_filter("off").unwrap();
        crate::tracing::set_file_log_filter_override(Some(
            "gammaloop_api=off,gammalooprs=off".to_string(),
        ))
        .unwrap();
        crate::tracing::configure_file_log_boot_mode(true, Some("--logfile-level off")).unwrap();

        let err = Set::Global {
            input: SetArgs::Kv {
                pairs: vec![KvPair {
                    key: "global.logfile_directive".to_string(),
                    value: "debug".to_string(),
                }],
            },
        }
        .run(&mut state, &mut cli_settings, &mut runtime_settings)
        .unwrap_err();

        assert!(format!("{err:?}").contains("logfile logger disabled"));
        crate::tracing::configure_file_log_boot_mode(false, None).unwrap();
        crate::tracing::set_file_log_filter_override(None).unwrap();
    }

    #[test]
    fn set_global_kv_preserves_existing_orientation_pattern() {
        let mut state = State::new_test();
        let mut cli_settings = CLISettings::default();
        let mut runtime_settings = RuntimeSettings::default();

        cli_settings.global.generation.orientation_pattern =
            OrientationPattern::from_user_pattern("(+,-,0)").unwrap();
        let expected = cli_settings.global.generation.orientation_pattern.clone();

        Set::Global {
            input: SetArgs::Kv {
                pairs: vec![KvPair {
                    key: "global.n_cores.feyngen".to_string(),
                    value: "10".to_string(),
                }],
            },
        }
        .run(&mut state, &mut cli_settings, &mut runtime_settings)
        .unwrap();

        assert_eq!(cli_settings.global.n_cores.feyngen, 10);
        assert_eq!(cli_settings.global.generation.orientation_pattern, expected);
    }

    #[test]
    fn set_runtime_switches_loop_rotation_between_single_and_multi_axis() {
        use super::merge_runtime_settings_input;
        use gammalooprs::settings::runtime::{LoopRotation, LoopRotationAxis};

        let mut runtime_settings = RuntimeSettings::default();
        runtime_settings.general.loop_rotation = Some(LoopRotation::single([1.0, 0.0, 0.0], 2));

        // Partial same-form update preserves the existing single-axis vector.
        let updated = merge_runtime_settings_input(
            &runtime_settings,
            &SetArgs::Kv {
                pairs: vec![KvPair {
                    key: "general.loop_rotation.images".to_string(),
                    value: "4".to_string(),
                }],
            },
        )
        .unwrap();
        assert_eq!(
            updated.general.loop_rotation,
            Some(LoopRotation::single([1.0, 0.0, 0.0], 4))
        );

        // Switching from single-axis to multi-axis via TOML clears the legacy keys.
        let switched_multi = merge_runtime_settings_input(
            &updated,
            &SetArgs::String {
                string: "[general.loop_rotation]\naxes = [{ axis = [1.0, 0.0, 0.0], images = 2 }, { axis = [0.0, 0.0, 1.0], images = 4 }]"
                    .to_string(),
            },
        )
        .unwrap();
        assert_eq!(
            switched_multi.general.loop_rotation,
            Some(LoopRotation {
                axes: vec![
                    LoopRotationAxis {
                        axis: [1.0, 0.0, 0.0],
                        images: 2,
                    },
                    LoopRotationAxis {
                        axis: [0.0, 0.0, 1.0],
                        images: 4,
                    },
                ],
                deduplicate: false,
            })
        );

        // Partial same-form multi-axis update preserves existing axes.
        let dedup_updated = merge_runtime_settings_input(
            &switched_multi,
            &SetArgs::Kv {
                pairs: vec![KvPair {
                    key: "general.loop_rotation.deduplicate".to_string(),
                    value: "true".to_string(),
                }],
            },
        )
        .unwrap();
        assert_eq!(
            dedup_updated
                .general
                .loop_rotation
                .as_ref()
                .unwrap()
                .axes
                .len(),
            2
        );
        assert!(
            dedup_updated
                .general
                .loop_rotation
                .as_ref()
                .unwrap()
                .deduplicate
        );

        // Switching from multi-axis back to single-axis via KV clears the multi-axis keys.
        let switched_single = merge_runtime_settings_input(
            &dedup_updated,
            &SetArgs::Kv {
                pairs: vec![
                    KvPair {
                        key: "general.loop_rotation.axis".to_string(),
                        value: "[1.0, 1.0, 1.0]".to_string(),
                    },
                    KvPair {
                        key: "general.loop_rotation.images".to_string(),
                        value: "3".to_string(),
                    },
                ],
            },
        )
        .unwrap();
        assert_eq!(
            switched_single.general.loop_rotation,
            Some(LoopRotation::single([1.0, 1.0, 1.0], 3))
        );

        // Switching from single-axis to multi-axis via KV (JSON/YAML value) also works.
        let switched_multi_kv = merge_runtime_settings_input(
            &switched_single,
            &SetArgs::Kv {
                pairs: vec![KvPair {
                    key: "general.loop_rotation.axes".to_string(),
                    value: "[{ axis: [1.0, 0.0, 0.0], images: 2 }, { axis: [0.0, 0.0, 1.0], images: 2 }]"
                        .to_string(),
                }],
            },
        )
        .unwrap();
        assert_eq!(
            switched_multi_kv
                .general
                .loop_rotation
                .as_ref()
                .unwrap()
                .axes
                .len(),
            2
        );

        // Explicitly mixing single- and multi-axis keys in one update is still rejected.
        let mixed = merge_runtime_settings_input(
            &switched_single,
            &SetArgs::String {
                string: "[general.loop_rotation]\naxis = [1.0, 0.0, 0.0]\naxes = [{ axis = [0.0, 0.0, 1.0], images = 2 }]"
                    .to_string(),
            },
        );
        assert!(mixed.is_err());
    }
}
