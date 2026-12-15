use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;
use std::sync::Arc;

// use bincode::{Decode, Encode};
use bincode_trait_derive::{Decode, Encode};
use color_eyre::Result;
use eyre::{Context, eyre};
use rayon::ThreadPool;
use schemars::JsonSchema;
use symbolica::evaluate::OptimizationSettings;
use tracing::debug;

use crate::settings::GlobalSettings;
use crate::settings::runtime::LockedRuntimeSettings;
use crate::utils::serde_utils::{IsDefault, is_false, is_true, is_usize, show_defaults_helper};
use crate::uv::export::UVForestExportSettings;
use crate::{GammaLoopContext, GammaLoopContextContainer};
use serde::{Deserialize, Serialize};

use crate::graph::Graph;
use crate::integrands::process::ProcessIntegrand;
use crate::model::Model;

mod generation_report;
pub use generation_report::{
    EvaluatorBuildTimings, GeneratedGraphKey, GeneratedGraphReport, GenerationTimings,
    GraphGenerationStats, NamedGraphGenerationReport, RepresentationGenerationStats,
    merge_generated_graph_reports,
};
mod generation_progress;
pub use generation_progress::{
    GenerationProcessKind, GenerationProgressMode, GenerationProgressModeGuard,
    GenerationProgressObserver, GenerationProgressObserverGuard, GenerationProgressPhase,
    begin_phase, cut_finished, detailed_progress_enabled, detailed_progress_message,
    enter_detailed_progress_span, enter_progress_context,
};
mod selection;
pub use selection::{
    CycleSignature, GraphGroupSelectionMode, GraphGroupSelectionPlan, GraphGroupSelectionReport,
    GraphGroupSelectionSpec, GraphSelectionSignatureInventory, ParticleSignature,
    RaisedCutSignatureInventory, RaisedPropagatorScope, RaisedPropagatorSignature,
    SelectionPolarity, VertexSignature,
};
pub(crate) use selection::{GraphCutSelectionSubject, GraphSelectionSubject};

#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[derive(
    Debug,
    Clone,
    Copy,
    Default,
    Serialize,
    Deserialize,
    Encode,
    Decode,
    PartialEq,
    Eq,
    Hash,
    JsonSchema,
)]
#[serde(rename_all = "snake_case")]
pub enum TensorNetworkContractionOrder {
    SparseAtomAware,
    AtomAware,
    ResultRankOnly,
    EntryAware,
    #[default]
    IntermediateCost,
}

/// How evaluator generation splits a shared numerator family into smaller families
/// before contracting it.
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[derive(
    Debug, Clone, Copy, Default, Serialize, Deserialize, Encode, Decode, PartialEq, Eq, JsonSchema,
)]
#[serde(rename_all = "snake_case")]
pub enum NumeratorFamilySplit {
    /// Split only large open families: index-disjoint blocks above 16 interface
    /// components, or blocks joined by internal Lorentz bridges above 64.
    #[default]
    InterfaceSize,
    /// Additionally split any family, closed ones included, into classes of tensor
    /// factors that share sign formals, joined by internal Lorentz bridges. A split
    /// is kept only when the distinct calls projected on the classes sum to fewer
    /// than the distinct calls of the whole family. Class components are inlined
    /// so that one call of a class shares its intermediates across components.
    /// Joint preparation fuses a product of class calls into one body only when
    /// every class body in that product is smaller than 512 bytes.
    FormalSupport,
}

#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[derive(
    Debug, Clone, Copy, Serialize, Deserialize, Encode, Decode, PartialEq, Eq, Hash, JsonSchema,
)]
pub enum ExecutionMode {
    Sequential,
    Parallel,
    SequentialRef,
    SequentialExtract,
}

#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[derive(
    Debug, Clone, Copy, Serialize, Deserialize, Encode, Decode, PartialEq, Eq, Hash, JsonSchema,
)]
pub enum ContractionMode {
    SmallestDegree,
    MinResultRank,
}
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[derive(Debug, Clone, Copy, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
pub struct EvaluatorSettings {
    /// Perform symbolic tensor and scalar algebra before lowering to an evaluator.
    #[serde(default, skip_serializing_if = "is_false")]
    pub do_algebra: bool,
    /// Re-optimize orientation expressions iteratively while building the evaluator.
    #[serde(
        default = "evaluator_default_iterative_orientation_optimization",
        skip_serializing_if = "is_true"
    )]
    pub iterative_orientation_optimization: bool,
    /// Build one evaluator for the sum of all contributions instead of separate evaluators.
    #[serde(default, skip_serializing_if = "is_false")]
    pub summed: bool,
    /// Sum all orientations, retaining each selected orientation as a separate
    /// Symbolica function-map alias instead of merging them into one expression.
    #[serde(default, skip_serializing_if = "is_false")]
    pub summed_function_map: bool,
    /// Compile the lowered evaluator using the configured generation compilation backend.
    #[serde(default, skip_serializing_if = "is_false")]
    pub compile: bool,
    /// Retain the intermediate Symbolica atom alongside the executable evaluator.
    #[serde(default, skip_serializing_if = "is_false")]
    pub store_atom: bool,
    /// Apply function-map replacements before numerical lowering.
    #[serde(default, skip_serializing_if = "is_false")]
    pub do_fn_map_replacements: bool,
    /// Inline generated numerator functions instead of retaining shared evaluator bodies.
    #[serde(
        default = "evaluator_default_inline_numerator_functions",
        skip_serializing_if = "is_true"
    )]
    pub inline_numerator_functions: bool,
    /// Translate compatible symbolic expressions directly into Spenso networks.
    #[serde(
        default = "evaluator_default_direct_translation",
        skip_serializing_if = "is_true"
    )]
    pub direct_translation: bool,
    /// Number of Horner-scheme optimization passes applied to scalar expressions.
    #[serde(
        default = "evaluator_default_horner_iterations",
        skip_serializing_if = "is_usize::<1>"
    )]
    pub horner_iterations: usize,
    /// Worker threads used while constructing one evaluator.
    #[serde(
        default = "evaluator_default_n_cores",
        skip_serializing_if = "is_usize::<1>"
    )]
    pub n_cores: usize,
    /// Optional number of common-pair-elimination optimization passes.
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    pub cpe_iterations: Option<usize>,
    /// Optimization stage at which evaluator construction aborts for diagnostic isolation.
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    pub abort_level: usize,

    /// Maximum variable count for attempting a Horner-scheme optimization.
    #[serde(
        default = "evaluator_default_max_horner_scheme_variables",
        skip_serializing_if = "is_usize::<500>"
    )]
    pub max_horner_scheme_variables: usize,

    /// Maximum cached candidate pairs during common-pair elimination.
    #[serde(
        default = "evaluator_default_max_common_pair_cache_entries",
        skip_serializing_if = "is_usize::<1000000>"
    )]
    pub max_common_pair_cache_entries: usize,

    /// Maximum expression-tree distance considered during common-pair elimination.
    #[serde(
        default = "evaluator_default_max_common_pair_distance",
        skip_serializing_if = "is_usize::<1000>"
    )]
    pub max_common_pair_distance: usize,
    /// Heuristic used to order tensor-network contractions.
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    pub tensor_network_contraction_order: TensorNetworkContractionOrder,
    /// Rule for splitting shared numerator families before contraction.
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    pub numerator_family_split: NumeratorFamilySplit,
    /// Emit detailed evaluator-construction diagnostics.
    #[serde(default, skip_serializing_if = "is_false")]
    pub verbose: bool,

    /// Spenso execution and contraction modes used by the lowered tensor network.
    #[serde(
        default = "evaluator_default_spenso_execution_mode",
        skip_serializing_if = "is_default_spenso_execution_mode"
    )]
    pub spenso_execution_mode: (ExecutionMode, ContractionMode),
}

const fn evaluator_default_iterative_orientation_optimization() -> bool {
    true
}

const fn evaluator_default_direct_translation() -> bool {
    true
}

const fn evaluator_default_inline_numerator_functions() -> bool {
    true
}

const fn evaluator_default_horner_iterations() -> usize {
    1
}

const fn evaluator_default_n_cores() -> usize {
    1
}

const fn evaluator_default_max_horner_scheme_variables() -> usize {
    500
}

const fn evaluator_default_max_common_pair_cache_entries() -> usize {
    1_000_000
}

const fn evaluator_default_max_common_pair_distance() -> usize {
    1000
}

const fn evaluator_default_spenso_execution_mode() -> (ExecutionMode, ContractionMode) {
    (ExecutionMode::Sequential, ContractionMode::MinResultRank)
}

fn is_default_spenso_execution_mode(mode: &(ExecutionMode, ContractionMode)) -> bool {
    show_defaults_helper(mode == &evaluator_default_spenso_execution_mode())
}

impl Default for EvaluatorSettings {
    fn default() -> Self {
        Self {
            iterative_orientation_optimization:
                evaluator_default_iterative_orientation_optimization(),
            summed: false,
            do_algebra: false,
            summed_function_map: false,
            direct_translation: evaluator_default_direct_translation(),
            compile: false,
            do_fn_map_replacements: false,
            inline_numerator_functions: evaluator_default_inline_numerator_functions(),
            store_atom: false,
            horner_iterations: evaluator_default_horner_iterations(),
            n_cores: evaluator_default_n_cores(),
            cpe_iterations: None,
            abort_level: 0,
            max_horner_scheme_variables: evaluator_default_max_horner_scheme_variables(),
            max_common_pair_cache_entries: evaluator_default_max_common_pair_cache_entries(),
            max_common_pair_distance: evaluator_default_max_common_pair_distance(),
            tensor_network_contraction_order: TensorNetworkContractionOrder::default(),
            numerator_family_split: NumeratorFamilySplit::default(),
            verbose: false,
            spenso_execution_mode: evaluator_default_spenso_execution_mode(),
        }
    }
}

impl EvaluatorSettings {
    pub fn optimization_settings(&self) -> OptimizationSettings {
        OptimizationSettings::new()
            .horner_iterations(self.horner_iterations)
            .cores(self.n_cores)
            .cpe_iterations(self.cpe_iterations)
            .abort_check(Some(Box::new(
                crate::is_interrupt_requested as fn() -> bool,
            )))
            .abort_level(self.abort_level)
            .max_horner_scheme_variables(self.max_horner_scheme_variables)
            .max_common_pair_cache_entries(self.max_common_pair_cache_entries)
            .max_common_pair_distance(self.max_common_pair_distance)
            .verbose(self.verbose)
            .direct_translation(self.direct_translation)
    }
}

#[derive(Clone, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub struct ProcessList {
    // pub amplitude_process: Vec<Process<Amplitude>>
    // pub cross_section_process: Vec<Process<CrossSection>>
    pub processes: Vec<Process>,
}

/// Restricts which saved processes and integrands are loaded into a process list.
///
/// An unqualified integrand selector applies to every process containing an
/// integrand with that name, while a qualified selector applies only to its
/// named process. Process selectors take precedence and load every integrand
/// in the selected process.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ProcessLoadSelection {
    pub process_names: BTreeSet<String>,
    pub integrand_selectors: Vec<ProcessLoadIntegrandSelector>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ProcessLoadIntegrandSelector {
    Name(String),
    Qualified {
        process_name: String,
        integrand_name: String,
    },
}

impl ProcessLoadSelection {
    pub fn is_unrestricted(&self) -> bool {
        self.process_names.is_empty() && self.integrand_selectors.is_empty()
    }

    pub fn selected_integrand_names<'a, I>(
        &self,
        process_name: &str,
        available_names: I,
    ) -> BTreeSet<String>
    where
        I: IntoIterator<Item = &'a str>,
    {
        let available_names = available_names.into_iter();
        if self.process_names.contains(process_name) {
            return available_names.map(str::to_string).collect();
        }

        available_names
            .filter(|integrand_name| {
                self.integrand_selectors
                    .iter()
                    .any(|selector| match selector {
                        ProcessLoadIntegrandSelector::Name(name) => name == *integrand_name,
                        ProcessLoadIntegrandSelector::Qualified {
                            process_name: selected_process,
                            integrand_name: selected_integrand,
                        } => {
                            selected_process == process_name
                                && selected_integrand == *integrand_name
                        }
                    })
            })
            .map(str::to_string)
            .collect()
    }
}

#[cfg(test)]
mod process_load_selection_tests {
    use super::{ProcessLoadIntegrandSelector, ProcessLoadSelection};
    use std::collections::BTreeSet;

    #[test]
    fn process_and_integrand_selectors_are_unioned() {
        let selection = ProcessLoadSelection {
            process_names: BTreeSet::from(["all".to_string()]),
            integrand_selectors: vec![
                ProcessLoadIntegrandSelector::Name("shared".to_string()),
                ProcessLoadIntegrandSelector::Qualified {
                    process_name: "one".to_string(),
                    integrand_name: "specific".to_string(),
                },
            ],
        };

        assert_eq!(
            selection.selected_integrand_names("all", ["a", "b"]),
            BTreeSet::from(["a".to_string(), "b".to_string()])
        );
        assert_eq!(
            selection.selected_integrand_names("one", ["shared", "specific", "other"]),
            BTreeSet::from(["shared".to_string(), "specific".to_string()])
        );
        assert_eq!(
            selection.selected_integrand_names("two", ["shared", "specific"]),
            BTreeSet::from(["shared".to_string()])
        );
    }
}

fn validate_process_load_selection(
    processes_root: &Path,
    selection: &ProcessLoadSelection,
) -> Result<()> {
    let mut available: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for (directory, binary, kind) in [
        ("amplitudes", "amp.bin", "amplitude"),
        ("cross_sections", "cs.bin", "cross section"),
    ] {
        let root = processes_root.join(directory);
        if !root.exists() {
            continue;
        }
        for entry in
            fs::read_dir(&root).with_context(|| format!("Error reading {}", root.display()))?
        {
            let entry = entry?;
            if !entry.file_type()?.is_dir() {
                continue;
            }
            let Some(process_name) = entry.file_name().to_str().map(str::to_owned) else {
                continue;
            };
            let child_dirs = process::saved_child_dirs(&entry.path(), binary, kind)?;
            let names = available.entry(process_name).or_default();
            names.extend(child_dirs.into_iter().filter_map(|path| {
                path.file_name()
                    .and_then(|name| name.to_str())
                    .map(str::to_owned)
            }));
        }
    }

    let mut errors = Vec::new();

    for process_name in &selection.process_names {
        if !available.contains_key(process_name) {
            errors.push(format!("process '{process_name}' was not found"));
        }
    }
    for selector in &selection.integrand_selectors {
        match selector {
            ProcessLoadIntegrandSelector::Name(integrand_name) => {
                if !available.values().any(|names| names.contains(integrand_name)) {
                    errors.push(format!("integrand '{integrand_name}' was not found"));
                }
            }
            ProcessLoadIntegrandSelector::Qualified {
                process_name,
                integrand_name,
            } => match available.get(process_name) {
                None => errors.push(format!(
                    "process '{process_name}' in selector '{process_name}@{integrand_name}' was not found"
                )),
                Some(names) if !names.contains(integrand_name) => errors.push(format!(
                    "integrand '{integrand_name}' was not found in process '{process_name}'"
                )),
                Some(_) => {}
            },
        }
    }

    if errors.is_empty() {
        return Ok(());
    }

    Err(eyre!(
        "Cannot load the requested process/integrand selection: {}. Available integrands by process: {:?}",
        errors.join("; "),
        available,
    ))
}

/// Controls which graph details and algebraic transformations are included in DOT exports.
#[derive(Serialize, Deserialize, Debug, Clone)]
#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pyclass)]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object, get_all, set_all))]
pub struct DotExportSettings {
    // pub root_folder: PathBuf,
    /// Write all diagrams of an integrand to one file during filesystem export.
    pub combine_diagrams: bool,
    /// Request UV counterterm graph output; currently retained for compatibility.
    pub with_uv: bool,
    /// Add the complete symbolic numerator as the graph-level `full_num` field.
    pub output_full_numerator: bool,
    /// Split cross-section graphs by distinct initial-state assignments.
    pub split_xs_by_initial_states: bool,
    /// Simplify gamma-matrix algebra in the full numerator before formatting it.
    pub do_gamma_algebra: bool,
    /// Simplify color algebra in the full numerator before formatting it.
    pub do_color_algebra: bool,
    #[serde(default, skip_serializing_if = "is_false")]
    /// Include vertex and edge fields whose values GammaLoop generated automatically.
    pub include_autogenerated_fields: bool,
}

#[derive(Serialize, Deserialize, Debug, Clone)]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object, get_all, set_all))]
pub struct StandaloneExportSettings {
    #[serde(default)]
    pub mode: StandaloneExportMode,
    #[serde(default)]
    pub format: StandaloneDataFormat,
    #[serde(default)]
    pub precision: StandaloneNumericTarget,
}

#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[derive(
    Serialize, Deserialize, Debug, Clone, Copy, PartialEq, Eq, Default, Encode, Decode, JsonSchema,
)]
#[serde(rename_all = "snake_case")]
pub enum StandaloneExportMode {
    #[default]
    Rust,
    Python,
}

#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[derive(
    Serialize, Deserialize, Debug, Clone, Copy, PartialEq, Eq, Default, Encode, Decode, JsonSchema,
)]
#[serde(rename_all = "snake_case")]
pub enum StandaloneDataFormat {
    #[default]
    Binary,
    Json,
}

#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[derive(
    Serialize, Deserialize, Debug, Clone, Copy, PartialEq, Eq, Default, Encode, Decode, JsonSchema,
)]
#[serde(rename_all = "snake_case")]
pub enum StandaloneNumericTarget {
    #[default]
    Double,
    Quad,
    Arb,
}

#[cfg(feature = "python")]
#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pymethods)]
#[cfg_attr(feature = "python", pyo3::pymethods)]
impl DotExportSettings {
    /// Construct DOT export settings with GammaLoop's defaults.
    #[new]
    fn new() -> Self {
        DotExportSettings::default()
    }
}

impl Default for DotExportSettings {
    fn default() -> Self {
        Self {
            // root_folder: PathBuf::from("."),
            split_xs_by_initial_states: false,
            output_full_numerator: false,
            do_gamma_algebra: false,
            do_color_algebra: true,
            combine_diagrams: false,
            with_uv: false,
            include_autogenerated_fields: false,
        }
    }
}

impl Default for StandaloneExportSettings {
    fn default() -> Self {
        Self {
            format: StandaloneDataFormat::Binary,
            mode: StandaloneExportMode::Rust,
            precision: StandaloneNumericTarget::Double,
        }
    }
}

impl Default for ProcessList {
    fn default() -> Self {
        Self::new()
    }
}

// Python Api
impl ProcessList {
    /// Generates a new empty process list
    pub fn new() -> Self {
        ProcessList { processes: vec![] }
    }

    pub fn warm_up_all_processes(&mut self, model: &Model) -> Result<()> {
        for process in &mut self.processes.iter_mut() {
            process.warm_up(model)?;
        }

        Ok(())
    }

    pub fn load(path: impl AsRef<Path>, context: GammaLoopContextContainer) -> Result<Self> {
        Self::load_with_selection(path, context, None)
    }

    pub fn load_with_selection(
        path: impl AsRef<Path>,
        context: GammaLoopContextContainer,
        selection: Option<&ProcessLoadSelection>,
    ) -> Result<Self> {
        let mut process_list = Self::new();
        let selection = selection.filter(|selection| !selection.is_unrestricted());

        let path = path.as_ref().join("processes");
        if let Some(selection) = selection {
            validate_process_load_selection(&path, selection)?;
        }
        let amplitudes_path = path.join("amplitudes");
        if amplitudes_path.exists() {
            debug!("Looking for amplitudes in {}", amplitudes_path.display());

            for entry in fs::read_dir(amplitudes_path).context("Error reading dir")? {
                let Ok(entry) = entry else {
                    debug!("Skipping invalid entry");

                    continue;
                };
                let path = entry.path();
                let process_name = path.file_name().and_then(|name| name.to_str());
                let process_selected = selection.is_some_and(|selection| {
                    process_name.is_some_and(|name| selection.process_names.contains(name))
                });
                let selected_integrands = match (selection, process_name) {
                    (Some(selection), Some(process_name)) => {
                        let available = process::saved_child_dirs(&path, "amp.bin", "amplitude")?;
                        Some(
                            selection.selected_integrand_names(
                                process_name,
                                available.iter().filter_map(|path| {
                                    path.file_name().and_then(|name| name.to_str())
                                }),
                            ),
                        )
                    }
                    _ => None,
                };
                if selected_integrands.as_ref().is_some_and(BTreeSet::is_empty) && !process_selected
                {
                    continue;
                }
                let process = Process::load_amplitude(path, context, selected_integrands.as_ref())
                    .context("Error loading amplitude")?;
                process_list.processes.push(process);
            }
        }

        let cross_sections_path = path.join("cross_sections");
        if cross_sections_path.exists() {
            debug!(
                "Looking for cross sections in {}",
                cross_sections_path.display()
            );

            for entry in fs::read_dir(cross_sections_path)? {
                let entry = entry?;
                let path = entry.path();
                let process_name = path.file_name().and_then(|name| name.to_str());
                let process_selected = selection.is_some_and(|selection| {
                    process_name.is_some_and(|name| selection.process_names.contains(name))
                });
                let selected_integrands =
                    match (selection, process_name) {
                        (Some(selection), Some(process_name)) => {
                            let available =
                                process::saved_child_dirs(&path, "cs.bin", "cross section")?;
                            Some(selection.selected_integrand_names(
                                process_name,
                                available.iter().filter_map(|path| {
                                    path.file_name().and_then(|name| name.to_str())
                                }),
                            ))
                        }
                        _ => None,
                    };
                if selected_integrands.as_ref().is_some_and(BTreeSet::is_empty) && !process_selected
                {
                    continue;
                }
                let process =
                    Process::load_cross_section(path, context, selected_integrands.as_ref())?;
                process_list.processes.push(process);
            }
        }
        process_list
            .processes
            .sort_by_key(|p| p.definition.process_id);

        if selection.is_some() {
            for (process_id, process) in process_list.processes.iter_mut().enumerate() {
                process.definition.process_id = process_id;
            }
        }

        Ok(process_list)
    }

    pub fn save(&mut self, folder: impl AsRef<Path>, override_existing: bool) -> Result<()> {
        let path = folder.as_ref().join("processes");

        let r = fs::create_dir_all(&path);
        if !override_existing {
            r?;
        }

        for p in self.processes.iter_mut() {
            p.save(&path, override_existing)?;
        }

        Ok(())
    }

    pub fn compile(
        &mut self,
        folder: impl AsRef<Path>,
        override_existing: bool,
        process_id: Option<usize>,
        integrand_name: Option<String>,
        thread_pool: &ThreadPool,
    ) -> Result<Vec<GeneratedGraphReport>> {
        let path = folder.as_ref().join("processes");

        let r = fs::create_dir_all(&path);
        if !override_existing {
            r?;
        }

        let mut reports = Vec::new();
        for p in self.processes.iter_mut() {
            if let Some(id) = process_id
                && p.definition.process_id != id
            {
                continue;
            }
            reports.extend(p.compile(
                &path,
                override_existing,
                integrand_name.clone(),
                thread_pool,
            )?);
        }

        Ok(reports)
    }

    pub fn activate_loaded_integrand_backends(
        &mut self,
        allow_symjit_fallback: bool,
    ) -> Result<()> {
        for process in &mut self.processes {
            process.activate_loaded_integrand_backends(allow_symjit_fallback)?;
        }
        Ok(())
    }

    pub fn get_integrand(
        &self,
        process_id: usize,
        integrand_name: impl AsRef<str>,
    ) -> Result<crate::processes::process::ResolvedIntegrandRef<'_>> {
        let process = &self.processes[process_id];
        process.get_integrand(integrand_name)
    }

    pub fn get_integrand_mut(
        &mut self,
        process_id: usize,
        integrand_name: impl AsRef<str>,
    ) -> Result<&mut crate::integrands::process::ProcessIntegrand> {
        let process = &mut self.processes[process_id];
        process.get_integrand_mut(integrand_name)
    }

    pub fn export_dot(&self, path: impl AsRef<Path>, settings: &DotExportSettings) -> Result<()> {
        let path = path.as_ref().join("processes");
        fs::create_dir_all(&path)?;

        for p in self.processes.iter() {
            p.export_dot(&path, settings)?;
        }
        Ok(())
    }

    pub fn export_uv_forests(
        &self,
        model: &Model,
        path: impl AsRef<Path>,
        process_id: usize,
        integrand_name: &str,
        graph_ids: &[usize],
        settings: &UVForestExportSettings,
    ) -> Result<()> {
        let path = path.as_ref().join("processes");
        fs::create_dir_all(&path)?;
        let process = self.processes.get(process_id).ok_or_else(|| {
            eyre!(
                "Process id {} is out of range; there are {} processes",
                process_id,
                self.processes.len()
            )
        })?;
        process.export_uv_forests(model, &path, integrand_name, graph_ids, settings)
    }

    pub fn export_standalone(
        &self,
        path: impl AsRef<Path>,
        settings: &StandaloneExportSettings,
    ) -> Result<()> {
        let path = path.as_ref().join("processes");
        fs::create_dir_all(&path)?;

        for p in self.processes.iter() {
            p.export_standalone(&path, settings)?;
        }
        Ok(())
    }

    pub fn add_process(&mut self, process: Process) {
        self.processes.push(process);
    }

    /// Every graph held by `process`: each retained source graph with its
    /// derived threshold topology and multi-channeling setup, and every graph
    /// of the generated integrands (terms and their multi-channeling setups).
    pub fn process_graphs(process: &Process) -> Vec<&Graph> {
        match &process.collection {
            ProcessCollection::Amplitudes(amplitudes) => amplitudes
                .values()
                .flat_map(|amplitude| {
                    amplitude
                        .graphs
                        .iter()
                        .flat_map(AmplitudeGraph::graphs)
                        .chain(
                            amplitude
                                .integrand
                                .iter()
                                .flat_map(ProcessIntegrand::graphs),
                        )
                })
                .collect(),
            ProcessCollection::CrossSections(cross_sections) => cross_sections
                .values()
                .flat_map(|cross_section| {
                    cross_section
                        .supergraphs
                        .iter()
                        .flat_map(CrossSectionGraph::graphs)
                        .chain(
                            cross_section
                                .integrand
                                .iter()
                                .flat_map(ProcessIntegrand::graphs),
                        )
                })
                .collect(),
        }
    }

    /// The model handle shared by the held graphs, if any graph is held.
    pub fn shared_graph_model(&self) -> Option<&Arc<Model>> {
        self.processes.iter().find_map(|process| {
            Self::process_graphs(process)
                .into_iter()
                .next()
                .map(|graph| &graph.model)
        })
    }

    /// Check that `model` resolves the typed identifiers of every held graph
    /// (see [`Self::process_graphs`]) to the same records. This is an identity
    /// check only; numerical requirements are the caller's.
    pub fn ensure_graphs_bound_to(&self, model: &Model) -> Result<()> {
        for process in &self.processes {
            Self::process_graphs(process)
                .into_iter()
                .try_for_each(|graph| graph.ensure_bound_to(model))
                .wrap_err_with(|| {
                    format!(
                        "process '{}' cannot use model '{}'; remove it with `remove processes -p \
                         name:{}` or start a new state, then regenerate it with the new model",
                        process.definition.folder_name,
                        model.name(),
                        process.definition.folder_name,
                    )
                })?;
        }
        Ok(())
    }

    /// Rebind every held graph (see [`Self::process_graphs`]) to `model`,
    /// validated with [`Self::ensure_graphs_bound_to`], and invalidate the
    /// runtime caches built from the previous model so that the next warm-up
    /// uses the new values.
    pub fn rebind_graph_models(&mut self, model: &Arc<Model>) {
        for process in &mut self.processes {
            match &mut process.collection {
                ProcessCollection::Amplitudes(amplitudes) => {
                    for amplitude in amplitudes.values_mut() {
                        for graph in &mut amplitude.graphs {
                            graph.rebind_model(model);
                        }
                        if let Some(integrand) = &mut amplitude.integrand {
                            integrand.rebind_model(model);
                        }
                    }
                }
                ProcessCollection::CrossSections(cross_sections) => {
                    for cross_section in cross_sections.values_mut() {
                        for graph in &mut cross_section.supergraphs {
                            graph.rebind_model(model);
                        }
                        if let Some(integrand) = &mut cross_section.integrand {
                            integrand.rebind_model(model);
                        }
                    }
                }
            }
        }
    }

    ///preprocesses the process list according to the settings
    pub fn preprocess(
        &mut self,
        model: &Model,
        settings: &GlobalSettings,
        locked_runtime_settings: &LockedRuntimeSettings,
        thread_pool: &ThreadPool,
    ) -> Result<Vec<GeneratedGraphReport>> {
        // Reject unsupported settings before any process changes its graphs or history.
        for process in &self.processes {
            settings
                .generation
                .validate_for_process(process.definition.request.kind())?;
            settings
                .generation
                .validate_for_grouping(&process.definition.grouping)?;
        }
        let mut reports = Vec::new();
        for process in self.processes.iter_mut() {
            reports.extend(process.preprocess(
                model,
                settings,
                locked_runtime_settings,
                thread_pool,
            )?);
        }
        Ok(reports)
    }

    pub fn generate_integrands(
        &mut self,
        model: &Model,
        global_settings: &GlobalSettings,
        runtime_default: LockedRuntimeSettings,
        thread_pool: &ThreadPool,
    ) -> Result<Vec<GeneratedGraphReport>> {
        for process in &self.processes {
            global_settings
                .generation
                .validate_for_process(process.definition.request.kind())?;
            global_settings
                .generation
                .validate_for_grouping(&process.definition.grouping)?;
        }
        let mut reports = Vec::new();
        for process in &mut self.processes {
            reports.extend(process.generate_integrands(
                model,
                global_settings,
                runtime_default,
                thread_pool,
            )?);
        }
        Ok(reports)
    }

    pub fn find_process(&self, process_id: Option<usize>) -> Result<usize> {
        if let Some(id) = process_id {
            if id >= self.processes.len() {
                return Err(color_eyre::eyre::eyre!(
                    "Invalid process id {}. Number of processes: {}",
                    id,
                    self.processes.len()
                ));
            }
            Ok(id)
        } else if self.processes.is_empty() {
            Err(color_eyre::eyre::eyre!("No processes generated yet."))
        } else if self.processes.len() > 1 {
            Err(color_eyre::eyre::eyre!(
                "There are {} processes available. Please specify a process.",
                self.processes.len()
            ))
        } else {
            Ok(0)
        }
    }

    pub fn find_integrand(
        &self,
        process_id: Option<usize>,
        integrand_name: Option<&String>,
    ) -> Result<(usize, String)> {
        let p_id = self.find_process(process_id)?;
        let integrand_name = self.processes[p_id]
            .collection
            .find_integrand(integrand_name.cloned())?;
        Ok((p_id, integrand_name))
    }
}

pub mod process;
pub use process::*;
pub mod amplitude;
pub use amplitude::*;
pub mod cross_section;
pub use cross_section::*;
pub mod threshold_counterterms;
pub use threshold_counterterms::*;

#[cfg(test)]
mod no_directive_equivalence_tests;
#[cfg(test)]
mod raised_cross_section_tests;

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use symbolica::state::State;

    use crate::GammaLoopContextContainer;
    use crate::graph::Graph;
    use crate::initialisation::test_initialise;
    use crate::settings::RuntimeSettings;
    use crate::settings::global::{
        CompilationMode, CompilationOptimizationLevel, GammaloopCompileOptions, GenerationSettings,
        TropicalSubgraphTableSettings,
    };
    use crate::settings::runtime::LockedRuntimeSettings;
    use crate::utils::load_generic_model;

    use super::{AmplitudeGraph, EvaluatorSettings};

    #[test]
    fn numerator_inlining_defaults_and_explicit_opt_out_round_trip() {
        use crate::utils::serde_utils::ShowDefaultsGuard;

        assert!(EvaluatorSettings::default().inline_numerator_functions);
        for input in ["", "n_cores = 2"] {
            let settings: EvaluatorSettings = toml::from_str(input).unwrap();
            assert!(settings.inline_numerator_functions);
        }

        {
            let _guard = ShowDefaultsGuard::new(false);
            let settings = EvaluatorSettings::default();
            let serialized = toml::to_string(&settings).unwrap();
            assert!(!serialized.contains("inline_numerator_functions"));
            assert_eq!(
                toml::from_str::<EvaluatorSettings>(&serialized).unwrap(),
                settings
            );

            let settings: EvaluatorSettings =
                toml::from_str("inline_numerator_functions = false").unwrap();
            let serialized = toml::to_string(&settings).unwrap();
            assert!(serialized.contains("inline_numerator_functions = false"));
            assert_eq!(
                toml::from_str::<EvaluatorSettings>(&serialized).unwrap(),
                settings
            );
        }

        let _guard = ShowDefaultsGuard::new(true);
        let serialized = toml::to_string(&EvaluatorSettings::default()).unwrap();
        assert!(serialized.contains("inline_numerator_functions = true"));
    }

    #[test]
    fn test_encode_decode_amplitude_graph() {
        test_initialise().unwrap();
        // Use the model routing produced by graph import for the persistence roundtrip.
        let model = load_generic_model("sm");

        let graph: Graph = crate::graph::Graph::from_dot(
            stringify!(
                digraph G{
                    e1      [style=invis]
                    e2      [style=invis]
                    e1 -> n1  [particle=H]
                    n4 -> e2    [particle=H]
                    n1 -> n2    [particle=H]
                    n1 -> n3    [particle=H]
                    n2 -> n3    [particle=t]
                    n3 -> n4    [particle=t]
                    n4 -> n2    [particle=t]
                }
            ),
            &crate::utils::load_generic_model("sm"),
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1);
            graphs.remove(0)
        })
        .unwrap();
        let mut amplitude: AmplitudeGraph = AmplitudeGraph::new(graph.clone());

        amplitude
            .preprocess(
                &model,
                &GenerationSettings {
                    compile: GammaloopCompileOptions {
                        compilation_mode: CompilationMode::Cpp,
                        jit_direct_translation: true,
                        fast_math: false,
                        optimization_level: CompilationOptimizationLevel::O0,
                        unsafe_math: false,
                        compiler: crate::settings::global::default_external_compiler().to_owned(),
                        custom: Vec::new(),
                    },
                    tropical_subgraph_table: TropicalSubgraphTableSettings {
                        panic_on_fail: false,
                        target_omega: 1.0,
                        ..Default::default()
                    },
                    ..Default::default()
                },
                &LockedRuntimeSettings::from(&RuntimeSettings::default()),
            )
            .unwrap();

        let mut symbols = Vec::new();
        State::export(&mut symbols).unwrap();
        let state_map = State::import(&mut std::io::Cursor::new(symbols), None).unwrap();

        let context = GammaLoopContextContainer {
            model: &Arc::new(model.clone()),
            state_map: &state_map,
        };

        let encoded_amplitude =
            bincode::encode_to_vec(&amplitude, bincode::config::standard()).unwrap();

        let decoded: AmplitudeGraph = bincode::decode_from_slice_with_context(
            &encoded_amplitude,
            bincode::config::standard(),
            context,
        )
        .expect("amplitude decode failed")
        .0;

        assert_eq!(decoded.graph.name, amplitude.graph.name);
        assert_eq!(decoded.graph.overall_factor, amplitude.graph.overall_factor);
        assert_eq!(
            decoded.graph.loop_momentum_basis,
            amplitude.graph.loop_momentum_basis
        );
        assert_eq!(
            decoded.graph.param_builder.reps,
            amplitude.graph.param_builder.reps
        );
        assert_eq!(
            decoded.graph.param_builder.values,
            amplitude.graph.param_builder.values
        );
        assert_eq!(
            decoded
                .derived_data
                .representations
                .keys()
                .collect::<Vec<_>>(),
            amplitude
                .derived_data
                .representations
                .keys()
                .collect::<Vec<_>>()
        );
        for (representation, expected) in &amplitude.derived_data.representations {
            assert_eq!(
                decoded.derived_data.representations[representation].all_mighty_integrand,
                expected.all_mighty_integrand
            );
        }
    }
}
