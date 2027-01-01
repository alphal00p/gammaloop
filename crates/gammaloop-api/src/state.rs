use crate::state_metadata::{StateMetadata, StateMetadataReader, StateReadGuard, StateWriteGuard};
#[cfg(test)]
use gammalooprs::integrands::process::EvaluationTarget;
use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::fs::File;
use std::io::{BufReader, BufWriter, IsTerminal, Write};
use std::ops::ControlFlow;
use std::path::{Path, PathBuf};
use std::str::FromStr;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::time::Duration;
use std::{fs, io, thread};

use clap::Args;
use color_eyre::{Result, Section};
use colored::Colorize;
use eyre::{eyre, Context};
use feynkit_generator::GenerationType;
use gammalooprs::processes::{Amplitude, CrossSection};
use gammalooprs::utils::serde_utils::IsDefault;
use linnet::half_edge::subgraph::{SuBitGraph, SubGraphLike, SubSetLike};
use schemars::{schema_for, JsonSchema, Schema};
use serde::{Deserialize, Serialize};
use spenso::algebra::complex::Complex;
use symbolica::state::State as SymbolicaState;
#[cfg(not(target_os = "linux"))]
use sysinfo::{get_current_pid, ProcessRefreshKind, ProcessesToUpdate, System};
use toml::Value as TomlValue;
use tracing::{debug, info, info_span, Span};
use tracing_indicatif::span_ext::IndicatifSpanExt;

use gammalooprs::graph::Graph;
use gammalooprs::initialisation::initialise;
use gammalooprs::integrands::process::ProcessIntegrand;
use gammalooprs::model::ParameterNature;
use gammalooprs::model::{
    InputParamCard, Model, ModelGammaLoopExt, SerializableInputParamCard, UFOSymbol,
};
use gammalooprs::momentum::ExternalMomenta;
use gammalooprs::processes::{
    begin_phase, merge_generated_graph_reports, DotExportSettings, GeneratedGraphReport,
    GenerationProcessKind, GenerationProgressMode, GenerationProgressModeGuard,
    GenerationProgressObserver, GenerationProgressObserverGuard, GenerationProgressPhase,
    GraphGenerationStats, GraphGroupSelectionMode, GraphGroupSelectionPlan,
    GraphGroupSelectionReport, GraphGroupSelectionSpec, NamedGraphGenerationReport, Process,
    ProcessCollection, ProcessDefinition, ProcessList, ProcessLoadSelection,
};
use gammalooprs::settings::global::GenerationSettings;
use gammalooprs::settings::runtime::kinematic::{Externals, KinematicsSettings};
use gammalooprs::settings::runtime::LockedRuntimeSettings;
use gammalooprs::settings::{GlobalSettings, RuntimeSettings};
use gammalooprs::utils::serde_utils::{get_schema_folder, SmartSerde};
use gammalooprs::utils::tracing::{init_bench_tracing, init_test_tracing};
use gammalooprs::utils::F;
use gammalooprs::{clear_interrupt_request, is_interrupt_requested, GammaLoopContextContainer};

use crate::command_parser::{normalize_clap_args, split_command_line};
use crate::command_template::{contains_placeholder, placeholder_specs, PlaceholderSpec};
use crate::commands::save::SaveState;
use crate::commands::Commands;
use crate::integrand_info::{collect_integrand_info, IntegrandInfo};
use crate::model_parameters::{external_model_parameter_type, validate_model_parameter_type};
use crate::tracing::{set_file_log_filter, set_log_style, set_stderr_log_filter};
use crate::{render_smart_toml, CLISettings};

#[derive(Debug, Clone, Copy, Default)]
pub struct GenerationResourceSummary {
    pub peak_ram_bytes: u64,
    pub generation_cores: usize,
}

#[derive(Debug, Clone, Default)]
pub struct GenerationReports {
    pub reports: Vec<GeneratedGraphReport>,
    pub resources: GenerationResourceSummary,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct IntegrandGenerationSummaryKey {
    pub process_id: usize,
    pub integrand_name: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct IntegrandGenerationSummary {
    pub peak_ram_bytes: u64,
    pub reports: Vec<GeneratedGraphReport>,
    /// The point this generation ran at. Absent in summaries saved before it
    /// was recorded.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub generation_point: Option<GenerationPoint>,
}

/// The model values and kinematics a generated integrand was generated at.
///
/// Generation with `generation.threshold_subtraction.check_esurface_at_generation`
/// classifies threshold existence with these values and omits the counterterms
/// proven absent, so such an integrand stays valid only at exactly this point.
/// Whether it did is recorded with the integrand, so the record travels with
/// copies into other processes.
///
/// The values are the integrand's effective numeric inputs: every parameter
/// of the model it evaluates with (the session model with the session card
/// and the integrand's settings overlay applied) that is not derived from
/// others, i.e. every external parameter and every internal parameter
/// without an expression (a numeric constant), so values from the card, from
/// the overlay and from the model's own defaults all count. Parameters with
/// an expression and all couplings (whose expression is mandatory) are not
/// recorded: they follow from the inputs through expressions that belong to
/// the structure fingerprint every held graph is checked against.
///
/// Every `f64` is stored as its bit pattern (`0x` and 16 hex digits), so the
/// record survives saving bit-exactly and comparison is exact. Signed zeros
/// are distinct inputs: comparing bits can only refuse a change, never accept
/// one, so treating `-0.0` and `+0.0` as different is the conservative rule.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GenerationPoint {
    /// Whether the generation decided on these values, in which case the
    /// integrand must stay at this point.
    pub depends_on_model_values: bool,
    /// Effective input parameter values (real, imaginary); `None` for an
    /// input parameter without a value.
    pub input_parameters: BTreeMap<String, Option<[String; 2]>>,
    /// The physical point of the integrand's stored kinematic settings right
    /// after generation.
    pub kinematics: GenerationKinematics,
}

impl GenerationPoint {
    /// The point of an integrand evaluating with `effective_model` and `settings`.
    fn new(
        effective_model: &Model,
        settings: &RuntimeSettings,
        depends_on_model_values: bool,
    ) -> Result<Self> {
        Ok(Self {
            depends_on_model_values,
            input_parameters: effective_model
                .parameters()
                .iter()
                .filter(|parameter| {
                    parameter.nature == ParameterNature::External || parameter.expression.is_none()
                })
                .map(|parameter| {
                    (
                        parameter.name.clone(),
                        parameter
                            .value
                            .map(|value| [exact_f64(value.re), exact_f64(value.im)]),
                    )
                })
                .collect(),
            kinematics: GenerationKinematics::new(&settings.kinematics),
        })
    }

    /// The first exact difference in values or kinematics from `other`, if any.
    fn difference(&self, other: &Self) -> Option<String> {
        if self
            .input_parameters
            .keys()
            .ne(other.input_parameters.keys())
        {
            return Some("the set of input model parameters".to_owned());
        }
        for ((name, value), other_value) in self
            .input_parameters
            .iter()
            .zip(other.input_parameters.values())
        {
            if value != other_value {
                return Some(format!(
                    "model parameter '{name}' ({} at generation, now {})",
                    display_exact_value(value.as_ref()),
                    display_exact_value(other_value.as_ref())
                ));
            }
        }
        (self.kinematics != other.kinematics).then(|| "the kinematic settings".to_owned())
    }
}

/// The exact, persistable form of `value`: its bit pattern in hexadecimal.
fn exact_f64(value: f64) -> String {
    format!("{:#018x}", value.to_bits())
}

fn display_exact_value(value: Option<&[String; 2]>) -> String {
    let decode = |bits: &str| {
        u64::from_str_radix(bits.trim_start_matches("0x"), 16)
            .map(|bits| format!("{:?}", f64::from_bits(bits)))
            .unwrap_or_else(|_| bits.to_owned())
    };
    value.map_or_else(
        || "no value".to_owned(),
        |value| format!("{} + {}i", decode(&value[0]), decode(&value[1])),
    )
}

/// The generation-relevant kinematics of an integrand, encoded field by field.
///
/// Threshold classification reads the centre-of-mass energy and the external
/// momenta; generation also reads the helicities (polarization sums), and the
/// phase-space improvement settings change the evaluated momenta. Each field
/// is encoded explicitly, floats as [`exact_f64`] bit patterns, so the
/// encoding does not depend on display-default serialization flags or on the
/// transient momentum caches. Non-finite floats are encoded like any other
/// bit pattern and so round-trip exactly; distinct NaN payloads are distinct.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GenerationKinematics {
    /// `kinematics.e_cm`.
    pub e_cm: String,
    /// Each external momentum's components (E, px, py, pz), or `None` for the
    /// dependent one, in process order.
    pub momenta: Vec<Option<[String; 4]>>,
    /// Each external helicity (`Debug` form), in process order.
    pub helicities: Vec<String>,
    /// The phase-space improvement mode (`Debug` form).
    pub improvement_mode: String,
    /// The maximal deformation of an improved point, if checked.
    pub large_deformation_check: Option<String>,
    /// Whether a large deformation only warns.
    pub only_warn_on_large_deformation: bool,
}

impl GenerationKinematics {
    fn new(kinematics: &KinematicsSettings) -> Self {
        let Externals::Constant {
            momenta,
            helicities,
            improvement_settings,
            ..
        } = &kinematics.externals;
        Self {
            e_cm: exact_f64(kinematics.e_cm),
            momenta: momenta
                .iter()
                .map(|momentum| match momentum {
                    ExternalMomenta::Dependent(_) => None,
                    ExternalMomenta::Independent(components) => {
                        Some(components.map(|component| exact_f64(component.0)))
                    }
                })
                .collect(),
            helicities: helicities
                .iter()
                .map(|helicity| format!("{helicity:?}"))
                .collect(),
            improvement_mode: format!("{:?}", improvement_settings.mode),
            large_deformation_check: improvement_settings
                .large_deformation_check
                .map(|bound| exact_f64(bound.0)),
            only_warn_on_large_deformation: improvement_settings.only_warn_on_large_deformation,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SelectedGraphGroups {
    pub source_process_id: usize,
    pub source_process_name: String,
    pub source_integrand_name: String,
    pub process_id: usize,
    pub process_name: String,
    pub integrand_name: String,
    pub report: GraphGroupSelectionReport,
    pub copied_to_output: bool,
    pub replaced_existing_target: bool,
    pub removed_target_artifacts: bool,
    pub discarded_generated_integrand: bool,
    pub removed_generated_artifacts: bool,
    pub removed_generation_summary: bool,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct GraphGroupSelectionTarget {
    pub output_process_name: Option<String>,
    pub output_integrand_name: Option<String>,
    pub clear_existing_processes: bool,
}

impl GraphGroupSelectionTarget {
    pub fn in_place() -> Self {
        Self::default()
    }

    pub fn copy(
        output_process_name: Option<String>,
        output_integrand_name: Option<String>,
        clear_existing_processes: bool,
    ) -> Self {
        Self {
            output_process_name,
            output_integrand_name,
            clear_existing_processes,
        }
    }

    fn is_copy_mode(&self) -> bool {
        self.output_process_name.is_some() || self.output_integrand_name.is_some()
    }
}

#[derive(Debug, Clone, Copy)]
pub struct GraphGroupSelectionContext<'a> {
    pub generation_settings: &'a GenerationSettings,
    pub state_folder: &'a Path,
    pub read_only_state: bool,
}

impl<'a> GraphGroupSelectionContext<'a> {
    pub fn new(
        generation_settings: &'a GenerationSettings,
        state_folder: &'a Path,
        read_only_state: bool,
    ) -> Self {
        Self {
            generation_settings,
            state_folder,
            read_only_state,
        }
    }
}

struct IntegrandCopyInsertion {
    process_id: usize,
    process_name: String,
    integrand_name: String,
    replaced_existing_target: bool,
    removed_target_artifacts: bool,
}

struct SelectionSource {
    process_id: usize,
    process_name: String,
    integrand_name: String,
}

enum IntegrandCopyPayload {
    Amplitude(Amplitude),
    CrossSection(CrossSection),
}

impl IntegrandCopyPayload {
    fn is_generated(&self) -> bool {
        match self {
            Self::Amplitude(amplitude) => amplitude.integrand.is_some(),
            Self::CrossSection(cross_section) => cross_section.integrand.is_some(),
        }
    }

    fn rename(&mut self, new_name: &str) {
        match self {
            Self::Amplitude(amplitude) => {
                amplitude.name = new_name.to_string();
                rename_process_integrand(amplitude.integrand.as_mut(), new_name);
            }
            Self::CrossSection(cross_section) => {
                cross_section.name = new_name.to_string();
                rename_process_integrand(cross_section.integrand.as_mut(), new_name);
            }
        }
    }

    fn apply_graph_group_selection(&mut self, plan: &GraphGroupSelectionPlan) -> Result<()> {
        match self {
            Self::Amplitude(amplitude) => amplitude.apply_graph_group_selection(plan),
            Self::CrossSection(cross_section) => cross_section.apply_graph_group_selection(plan),
        }
    }

    fn is_compatible_with(&self, collection: &ProcessCollection) -> bool {
        matches!(
            (self, collection),
            (Self::Amplitude(_), ProcessCollection::Amplitudes(_))
                | (Self::CrossSection(_), ProcessCollection::CrossSections(_))
        )
    }

    fn kind_name(&self) -> &'static str {
        match self {
            Self::Amplitude(_) => "amplitudes",
            Self::CrossSection(_) => "cross sections",
        }
    }

    fn into_collection(self) -> ProcessCollection {
        match self {
            Self::Amplitude(amplitude) => {
                let mut collection = ProcessCollection::Amplitudes(BTreeMap::new());
                collection.add_amplitude(amplitude);
                collection
            }
            Self::CrossSection(cross_section) => {
                let mut collection = ProcessCollection::CrossSections(BTreeMap::new());
                collection.add_cross_section(cross_section);
                collection
            }
        }
    }

    fn insert_into_process(self, process: &mut Process, process_name: &str) -> Result<()> {
        match (self, &mut process.collection) {
            (Self::Amplitude(amplitude), ProcessCollection::Amplitudes(amplitudes)) => {
                amplitudes.insert(amplitude.name.clone(), amplitude);
                Ok(())
            }
            (
                Self::CrossSection(cross_section),
                ProcessCollection::CrossSections(cross_sections),
            ) => {
                cross_sections.insert(cross_section.name.clone(), cross_section);
                Ok(())
            }
            (payload, _) => Err(eyre!(
                "Destination process '{}' exists but does not contain {}",
                process_name,
                payload.kind_name()
            )),
        }
    }
}

struct GenerationMonitor {
    peak_ram_bytes: Arc<AtomicU64>,
    current_ram_bytes: Arc<AtomicU64>,
    stop_requested: Arc<AtomicBool>,
    handle: Option<thread::JoinHandle<()>>,
}

struct AggregateGenerationProgressReporter {
    progress_span: Span,
    current_ram_bytes: Arc<AtomicU64>,
    peak_ram_bytes: Arc<AtomicU64>,
    state: Mutex<AggregateGenerationProgressState>,
}

#[derive(Default)]
struct AggregateGenerationProgressState {
    phase: Option<GenerationProgressPhase>,
    kind: Option<GenerationProcessKind>,
    process: String,
    integrand: String,
    total_graphs: usize,
    done_graphs: usize,
    total_cuts: Option<usize>,
    done_cuts: usize,
    discovered_st_cuts: usize,
    discovered_valid_cuts: usize,
    active_graphs: BTreeSet<String>,
    last_graph: Option<String>,
    stats: GraphGenerationStats,
}

impl AggregateGenerationProgressReporter {
    fn new(
        current_ram_bytes: Arc<AtomicU64>,
        peak_ram_bytes: Arc<AtomicU64>,
        eta_warmup_steps: u64,
    ) -> Arc<Self> {
        let span = info_span!(
            "Integrand generation",
            indicatif.pb_show = true,
            indicatif.pb_msg = "Starting integrand generation"
        );
        span.pb_set_style(
            &gammalooprs::utils::long_running_progress_style_with_eta_warmup(eta_warmup_steps),
        );
        span.pb_start();
        span.pb_set_length(0);
        span.pb_set_position(0);
        span.pb_tick();
        Self::new_with_span(current_ram_bytes, peak_ram_bytes, span)
    }

    #[cfg(test)]
    fn new_hidden(current_ram_bytes: Arc<AtomicU64>, peak_ram_bytes: Arc<AtomicU64>) -> Arc<Self> {
        Self::new_with_span(current_ram_bytes, peak_ram_bytes, Span::none())
    }

    fn new_with_span(
        current_ram_bytes: Arc<AtomicU64>,
        peak_ram_bytes: Arc<AtomicU64>,
        progress_span: Span,
    ) -> Arc<Self> {
        Arc::new(Self {
            progress_span,
            current_ram_bytes,
            peak_ram_bytes,
            state: Mutex::new(AggregateGenerationProgressState::default()),
        })
    }

    fn fixed_field(value: &str, width: usize) -> String {
        let mut chars = value.chars().collect::<Vec<_>>();
        if chars.len() > width {
            chars.truncate(width.saturating_sub(1));
            chars.push('~');
        }
        format!("{:<width$}", chars.into_iter().collect::<String>())
    }

    fn progress_memory(bytes: u64) -> String {
        const MIB: f64 = 1024.0 * 1024.0;
        const GIB: f64 = MIB * 1024.0;
        let value = bytes as f64;
        if value >= GIB {
            format!("{:>6.2} GiB", value / GIB)
        } else {
            format!("{:>6.0} MiB", value / MIB)
        }
    }

    fn progress_percent(percent: f64) -> String {
        if percent < 0.01 {
            "0%".to_string()
        } else if percent < 0.1 {
            format!("{percent:.3}%")
        } else if percent < 1.0 {
            format!("{percent:.2}%")
        } else if percent < 10.0 {
            format!("{percent:.1}%")
        } else {
            format!("{percent:.0}%")
        }
    }

    fn progress_time_share(duration: Duration, total: Duration) -> String {
        if total.is_zero() {
            "--".to_string()
        } else {
            Self::progress_percent(duration.as_secs_f64() * 100.0 / total.as_secs_f64())
        }
    }

    fn progress_units(state: &AggregateGenerationProgressState) -> (u64, u64) {
        match (state.phase, state.total_cuts) {
            (Some(GenerationProgressPhase::GraphGeneration), Some(total_cuts)) => {
                let total = total_cuts.saturating_add(state.total_graphs) as u64;
                let completed = state
                    .done_cuts
                    .saturating_add(state.done_graphs)
                    .min(total_cuts.saturating_add(state.total_graphs))
                    as u64;
                (completed, total)
            }
            _ => (state.done_graphs as u64, state.total_graphs as u64),
        }
    }

    fn graph_progress_counts(state: &AggregateGenerationProgressState) -> (usize, usize, usize) {
        let active = state
            .active_graphs
            .len()
            .min(state.total_graphs.saturating_sub(state.done_graphs));
        (state.done_graphs, active, state.total_graphs)
    }

    fn refresh(&self, state: &AggregateGenerationProgressState) {
        let (completed_units, total_units) = Self::progress_units(state);
        self.progress_span.pb_set_length(total_units);
        self.progress_span.pb_set_position(completed_units);

        let current_ram = Self::progress_memory(self.current_ram_bytes.load(Ordering::Relaxed));
        let peak_ram = Self::progress_memory(self.peak_ram_bytes.load(Ordering::Relaxed));
        let kind = match state.kind {
            Some(GenerationProcessKind::Amplitude) => "AMP",
            Some(GenerationProcessKind::CrossSection) => "XS",
            None => "GEN",
        };
        let phase = match state.phase {
            Some(GenerationProgressPhase::GraphPreprocessing) => "prep",
            Some(GenerationProgressPhase::GraphGeneration) => "graphs",
            Some(GenerationProgressPhase::Backend) => "backend",
            None => "gen",
        };
        let last_graph = state.last_graph.as_deref().unwrap_or("-");
        let cut_context = match (state.phase, state.kind, state.total_cuts) {
            (
                Some(GenerationProgressPhase::GraphPreprocessing),
                Some(GenerationProcessKind::Amplitude),
                _,
            ) => None,
            (Some(GenerationProgressPhase::GraphPreprocessing), _, _) => Some(format!(
                "{:>4}/{:<4}",
                state.discovered_valid_cuts, state.discovered_st_cuts
            )),
            (_, _, Some(total_cuts)) => Some(format!("{:>4}/{:<4}", state.done_cuts, total_cuts)),
            _ => Some(format!("{:>4}/{:<4}", "-", "-")),
        };
        let phase = Self::fixed_field(phase, 7).bold().blue();
        let kind = Self::fixed_field(kind, 3).cyan();
        let identifier = if state.process.is_empty() {
            state.integrand.clone()
        } else {
            format!("{}@{}", state.integrand, state.process)
        };
        let identifier = Self::fixed_field(&identifier, 24).yellow();
        let last_graph = Self::fixed_field(last_graph, 8).green();
        let (done_graphs, active_graphs, total_graphs) = Self::graph_progress_counts(state);
        let graph_ratio = format!(
            "{} {} / {}",
            format!("{done_graphs:>3}").green(),
            format!("({active_graphs:>3})").dimmed(),
            format!("{total_graphs:<3}").green(),
        );
        let ram = format!("{current_ram}/{peak_ram}").yellow();
        let phase_detail = if state.phase == Some(GenerationProgressPhase::GraphPreprocessing) {
            let steps = match state.kind {
                Some(GenerationProcessKind::Amplitude) => {
                    "3D expressions + LMBs + integrands + threshold CTs + tropical samplers"
                }
                _ => "cuts + 3D expressions + LMBs + integrands + threshold CTs",
            };
            format!("{} {}", "step".bold().blue(), steps.cyan())
        } else {
            let total_time = state.stats.timings.total_time;
            let expression_share =
                Self::progress_time_share(state.stats.expression_build_time(), total_time);
            let spenso_share =
                Self::progress_time_share(state.stats.timings.evaluator_spenso_time, total_time);
            let symbolica_share =
                Self::progress_time_share(state.stats.timings.evaluator_symbolica_time, total_time);
            let compile_share =
                Self::progress_time_share(state.stats.timings.evaluator_compile_time, total_time);
            format!(
                "{} {} {} / {} {} / {} {} / {} {}",
                "time".bold().blue(),
                "expr".bold().blue(),
                expression_share.magenta(),
                "spenso".bold().blue(),
                spenso_share.cyan(),
                "eval".bold().blue(),
                symbolica_share.green(),
                "compile".bold().blue(),
                compile_share.yellow(),
            )
        };
        let mut sections = vec![
            format!("{} {} {}", phase, kind, identifier),
            format!("{} {}", "g".bold().blue(), graph_ratio),
            format!("{} {}", "last".bold().blue(), last_graph),
        ];
        if let Some(cut_context) = cut_context {
            sections.push(format!("{} {}", "cut".bold().blue(), cut_context.green()));
        }
        sections.push(format!("{} {}", "ram".bold().blue(), ram));
        sections.push(phase_detail);
        self.progress_span.pb_set_message(&sections.join(" | "));
        self.progress_span.pb_tick();
    }
}

impl GenerationProgressObserver for AggregateGenerationProgressReporter {
    fn begin_phase(
        &self,
        phase: GenerationProgressPhase,
        kind: GenerationProcessKind,
        process: &str,
        integrand: &str,
        total_graphs: usize,
        total_cuts: Option<usize>,
    ) {
        let mut state = self
            .state
            .lock()
            .expect("aggregate generation progress state mutex is poisoned");
        state.phase = Some(phase);
        state.kind = Some(kind);
        state.process.clear();
        state.process.push_str(process);
        state.integrand.clear();
        state.integrand.push_str(integrand);
        state.total_graphs = total_graphs;
        state.done_graphs = 0;
        state.total_cuts = total_cuts;
        state.done_cuts = 0;
        state.discovered_st_cuts = 0;
        state.discovered_valid_cuts = 0;
        state.active_graphs.clear();
        state.last_graph = None;
        state.stats = GraphGenerationStats::default();
        self.progress_span.pb_reset_elapsed();
        self.refresh(&state);
    }

    fn graph_started(
        &self,
        _kind: GenerationProcessKind,
        _integrand: &str,
        graph: &str,
        _cut_count: Option<usize>,
    ) {
        let mut state = self
            .state
            .lock()
            .expect("aggregate generation progress state mutex is poisoned");
        state.active_graphs.insert(graph.to_string());
        state.last_graph = Some(graph.to_string());
        self.refresh(&state);
    }

    fn graph_finished(
        &self,
        _kind: GenerationProcessKind,
        _integrand: &str,
        graph: &str,
        stats: &GraphGenerationStats,
        completed_cuts: Option<usize>,
    ) {
        let mut state = self
            .state
            .lock()
            .expect("aggregate generation progress state mutex is poisoned");
        state.done_graphs = state.done_graphs.saturating_add(1).min(state.total_graphs);
        state.done_cuts += completed_cuts.unwrap_or(0);
        state.active_graphs.remove(graph);
        state.last_graph = Some(graph.to_string());
        state.stats.merge_in_place(stats);
        self.refresh(&state);
    }

    fn cuts_discovered(
        &self,
        _integrand: &str,
        graph: &str,
        st_cut_count: usize,
        valid_cut_count: usize,
    ) {
        let mut state = self
            .state
            .lock()
            .expect("aggregate generation progress state mutex is poisoned");
        state.discovered_st_cuts += st_cut_count;
        state.discovered_valid_cuts += valid_cut_count;
        state.last_graph = Some(graph.to_string());
        self.refresh(&state);
    }

    fn cut_finished(&self, _integrand: &str, graph: &str, cut_count: usize) {
        let mut state = self
            .state
            .lock()
            .expect("aggregate generation progress state mutex is poisoned");
        state.done_cuts = state.done_cuts.saturating_add(cut_count);
        if let Some(total_cuts) = state.total_cuts {
            state.done_cuts = state.done_cuts.min(total_cuts);
        }
        state.last_graph = Some(graph.to_string());
        self.refresh(&state);
    }

    fn backend_started(&self, kind: GenerationProcessKind, integrand: &str, graph_count: usize) {
        let mut state = self
            .state
            .lock()
            .expect("aggregate generation progress state mutex is poisoned");
        state.phase = Some(GenerationProgressPhase::Backend);
        state.kind = Some(kind);
        state.integrand.clear();
        state.integrand.push_str(integrand);
        state.total_graphs = graph_count;
        state.done_graphs = 0;
        state.total_cuts = None;
        state.done_cuts = 0;
        state.active_graphs.clear();
        state.last_graph = None;
        self.progress_span.pb_reset_elapsed();
        self.refresh(&state);
    }

    fn backend_finished(&self, _kind: GenerationProcessKind, _integrand: &str, elapsed: Duration) {
        let mut state = self
            .state
            .lock()
            .expect("aggregate generation progress state mutex is poisoned");
        state.done_graphs = state.total_graphs;
        state.stats.timings.total_time += elapsed;
        state.stats.timings.evaluator_compile_time += elapsed;
        self.refresh(&state);
    }
}

impl GenerationMonitor {
    const POLL_INTERVAL: Duration = Duration::from_millis(100);

    #[cfg(target_os = "linux")]
    fn parse_resident_memory_bytes(status: &str) -> Option<u64> {
        let mut fields = status
            .lines()
            .find_map(|line| line.strip_prefix("VmRSS:"))?
            .split_ascii_whitespace();
        let kibibytes = fields.next()?.parse::<u64>().ok()?;
        if fields.next()? != "kB" || fields.next().is_some() {
            return None;
        }
        kibibytes.checked_mul(1024)
    }

    #[cfg(target_os = "linux")]
    fn resident_memory_bytes() -> Option<u64> {
        // Refreshing one PID with sysinfo also walks the host's processes/tasks.
        let status = fs::read_to_string("/proc/self/status").ok()?;
        Self::parse_resident_memory_bytes(&status)
    }

    fn start() -> Result<Self> {
        #[cfg(not(target_os = "linux"))]
        let pid = get_current_pid().map_err(|err| eyre!("Failed to resolve current pid: {err}"))?;
        #[cfg(target_os = "linux")]
        let initial_memory = Self::resident_memory_bytes().unwrap_or(0);
        #[cfg(not(target_os = "linux"))]
        let initial_memory = 0;
        let peak_ram_bytes = Arc::new(AtomicU64::new(initial_memory));
        let current_ram_bytes = Arc::new(AtomicU64::new(initial_memory));
        let stop_requested = Arc::new(AtomicBool::new(false));
        let peak_ram_bytes_for_thread = Arc::clone(&peak_ram_bytes);
        let current_ram_bytes_for_thread = Arc::clone(&current_ram_bytes);
        let stop_requested_for_thread = Arc::clone(&stop_requested);

        let handle = thread::Builder::new()
            .name("generation-ram-monitor".to_string())
            .spawn(move || {
                #[cfg(not(target_os = "linux"))]
                let mut system = System::new();
                loop {
                    if stop_requested_for_thread.load(Ordering::Relaxed) || is_interrupt_requested()
                    {
                        break;
                    }

                    #[cfg(target_os = "linux")]
                    let memory = Self::resident_memory_bytes();
                    #[cfg(not(target_os = "linux"))]
                    let memory = {
                        system.refresh_processes_specifics(
                            ProcessesToUpdate::Some(&[pid]),
                            true,
                            ProcessRefreshKind::nothing().with_memory(),
                        );
                        system.process(pid).map(|process| process.memory())
                    };
                    if let Some(memory) = memory {
                        current_ram_bytes_for_thread.store(memory, Ordering::Relaxed);
                        peak_ram_bytes_for_thread.fetch_max(memory, Ordering::Relaxed);
                    }
                    thread::park_timeout(Self::POLL_INTERVAL);
                }
            })
            .map_err(|err| eyre!("Failed to spawn generation RAM monitor: {err}"))?;

        Ok(Self {
            peak_ram_bytes,
            current_ram_bytes,
            stop_requested,
            handle: Some(handle),
        })
    }

    fn current_ram_bytes(&self) -> Arc<AtomicU64> {
        Arc::clone(&self.current_ram_bytes)
    }

    fn peak_ram_bytes(&self) -> Arc<AtomicU64> {
        Arc::clone(&self.peak_ram_bytes)
    }

    fn finish(&mut self) -> u64 {
        self.stop_requested.store(true, Ordering::Relaxed);
        if let Some(handle) = self.handle.take() {
            handle.thread().unpark();
            let _ = handle.join();
        }
        self.peak_ram_bytes.load(Ordering::Relaxed)
    }
}

impl Drop for GenerationMonitor {
    fn drop(&mut self) {
        let _ = self.finish();
    }
}

#[derive(Debug, Clone, PartialEq, Eq, JsonSchema)]
pub enum ProcessRef {
    Id(usize),
    Name(String),
    Unqualified(String),
}

#[derive(Debug, Clone, Default)]
pub struct GraphImportOptions {
    pub process_name: Option<String>,
    pub process_id: Option<usize>,
    pub process_definition: Option<ProcessDefinition>,
    pub integrand_name: Option<String>,
    pub overwrite: bool,
    pub append: bool,
}

impl Serialize for ProcessRef {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        match self {
            ProcessRef::Id(id) => serializer.serialize_u64(*id as u64),
            ProcessRef::Name(name) => serializer.serialize_str(&format!("name:{name}")),
            ProcessRef::Unqualified(value) => serializer.serialize_str(value),
        }
    }
}

impl<'de> Deserialize<'de> for ProcessRef {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: serde::Deserializer<'de>,
    {
        use serde::de;
        use serde::de::Visitor;
        use std::fmt;

        struct ProcessRefVisitor;

        impl<'de> Visitor<'de> for ProcessRefVisitor {
            type Value = ProcessRef;

            fn expecting(&self, formatter: &mut fmt::Formatter) -> fmt::Result {
                formatter.write_str("a process reference string or numeric id")
            }

            fn visit_u64<E>(self, value: u64) -> Result<Self::Value, E>
            where
                E: de::Error,
            {
                usize::try_from(value)
                    .map(ProcessRef::Id)
                    .map_err(E::custom)
            }

            fn visit_i64<E>(self, value: i64) -> Result<Self::Value, E>
            where
                E: de::Error,
            {
                usize::try_from(value)
                    .map(ProcessRef::Id)
                    .map_err(E::custom)
            }

            fn visit_str<E>(self, value: &str) -> Result<Self::Value, E>
            where
                E: de::Error,
            {
                ProcessRef::from_str(value).map_err(E::custom)
            }

            fn visit_string<E>(self, value: String) -> Result<Self::Value, E>
            where
                E: de::Error,
            {
                self.visit_str(&value)
            }
        }

        deserializer.deserialize_any(ProcessRefVisitor)
    }
}

#[cfg(feature = "python")]
impl<'a, 'py> pyo3::FromPyObject<'a, 'py> for ProcessRef {
    type Error = pyo3::PyErr;

    fn extract(obj: pyo3::Borrowed<'a, 'py, pyo3::types::PyAny>) -> pyo3::PyResult<Self> {
        if let Ok(process_id) = <usize as pyo3::FromPyObject<'a, 'py>>::extract(obj) {
            return Ok(ProcessRef::Id(process_id));
        }

        let selector = <String as pyo3::FromPyObject<'a, 'py>>::extract(obj).map_err(|_| {
            pyo3::exceptions::PyTypeError::new_err(
                "process selectors must be either an integer process id or a string selector",
            )
        })?;
        ProcessRef::from_str(&selector).map_err(pyo3::exceptions::PyValueError::new_err)
    }
}

impl FromStr for ProcessRef {
    type Err = String;

    fn from_str(value: &str) -> std::result::Result<Self, Self::Err> {
        if let Some(rest) = value.strip_prefix('#') {
            let id = rest
                .parse::<usize>()
                .map_err(|_| format!("Invalid process id in '{value}'"))?;
            return Ok(ProcessRef::Id(id));
        }
        if let Some(rest) = value.strip_prefix("name:") {
            if rest.is_empty() {
                return Err("Process name cannot be empty".to_string());
            }
            return Ok(ProcessRef::Name(rest.to_string()));
        }
        if value.is_empty() {
            return Err("Process reference cannot be empty".to_string());
        }
        Ok(ProcessRef::Unqualified(value.to_string()))
    }
}

#[test]
fn try_complicated() {
    "GGHHH3loop_no_iterative_optimization_3L"
        .parse::<ProcessRef>()
        .unwrap();
    // ProcessRef::
}

impl ProcessRef {
    pub fn resolve(&self, process_list: &ProcessList) -> Result<usize> {
        let process_count = process_list.processes.len();
        match self {
            ProcessRef::Id(id) => {
                if *id >= process_count {
                    return Err(eyre!(
                        "Process ID {} invalid, only {} processes available",
                        id,
                        process_count
                    ));
                }
                Ok(*id)
            }
            ProcessRef::Name(name) => process_list
                .processes
                .iter()
                .position(|p| p.definition.folder_name == *name)
                .ok_or_else(|| {
                    eyre!(
                        "No process named '{}'. Use 'display processes' to list available processes.",
                        name
                    )
                }),
            ProcessRef::Unqualified(value) => {
                let name_match = process_list
                    .processes
                    .iter()
                    .position(|p| p.definition.folder_name == *value);
                if let Ok(id) = value.parse::<usize>() {
                    let id_valid = id < process_count;
                    match (id_valid, name_match) {
                        (true, Some(_)) => Err(eyre!(
                            "Ambiguous process reference '{}'. Use '#{}' or 'name:{}' to disambiguate.",
                            value,
                            id,
                            value
                        )),
                        (true, None) => Ok(id),
                        (false, Some(index)) => Ok(index),
                        (false, None) => Err(eyre!(
                            "No process named '{}'. Use 'display processes' to list available processes.",
                            value
                        )),
                    }
                } else if let Some(index) = name_match {
                    Ok(index)
                } else {
                    Err(eyre!(
                        "No process named '{}'. Use 'display processes' to list available processes.",
                        value
                    ))
                }
            }
        }
    }
}

pub trait ProcessListExt {
    fn find_integrand_ref(
        &self,
        process: Option<&ProcessRef>,
        integrand_name: Option<&String>,
    ) -> Result<(usize, String)>;
    fn get_amplitude_mut_ref(
        &mut self,
        process: Option<&ProcessRef>,
        integrand_name: Option<&String>,
    ) -> Result<&mut Amplitude>;
    fn get_cross_section_mut_ref(
        &mut self,
        process: Option<&ProcessRef>,
        integrand_name: Option<&String>,
    ) -> Result<&mut CrossSection>;
}

impl ProcessListExt for ProcessList {
    fn find_integrand_ref(
        &self,
        process: Option<&ProcessRef>,
        integrand_name: Option<&String>,
    ) -> Result<(usize, String)> {
        let process_id = match process {
            Some(process_ref) => process_ref.resolve(self)?,
            None => self.find_process(None)?,
        };
        let integrand_name = self.processes[process_id]
            .collection
            .find_integrand(integrand_name.cloned())
            .with_note(|| format!("in process id {process_id}"))?;
        Ok((process_id, integrand_name))
    }

    fn get_amplitude_mut_ref(
        &mut self,
        process: Option<&ProcessRef>,
        integrand_name: Option<&String>,
    ) -> Result<&mut Amplitude> {
        let (process_id, integrand_name) = self.find_integrand_ref(process, integrand_name)?;
        let process = &mut self.processes[process_id];
        match &mut process.collection {
            ProcessCollection::Amplitudes(amplitudes) => {
                amplitudes.get_mut(&integrand_name).ok_or_else(|| {
                    eyre!(
                        "No amplitude named '{}' in process '{}'",
                        integrand_name,
                        process.definition.folder_name
                    )
                })
            }
            ProcessCollection::CrossSections(_) => Err(eyre!(
                "Process '{}' does not contain amplitudes",
                process.definition.folder_name
            )),
        }
    }

    fn get_cross_section_mut_ref(
        &mut self,
        process: Option<&ProcessRef>,
        integrand_name: Option<&String>,
    ) -> Result<&mut CrossSection> {
        let (process_id, integrand_name) = self.find_integrand_ref(process, integrand_name)?;
        let process = &mut self.processes[process_id];
        match &mut process.collection {
            ProcessCollection::CrossSections(crosssections) => {
                crosssections.get_mut(&integrand_name).ok_or_else(|| {
                    eyre!(
                        "No cross section named '{}' in process '{}'",
                        integrand_name,
                        process.definition.folder_name
                    )
                })
            }
            ProcessCollection::Amplitudes(_) => Err(eyre!(
                "Process '{}' does not contain crosssections",
                process.definition.folder_name
            )),
        }
    }
}

pub trait SyncSettings {
    fn sync_settings(&self) -> Result<()>;
}

impl SyncSettings for CLISettings {
    fn sync_settings(&self) -> Result<()> {
        // println!("Syncing settings {}", self.global.logfile_directive);
        set_file_log_filter(&self.global.logfile_directive)?;
        set_stderr_log_filter(&self.global.display_directive)?;
        set_log_style(self.global.log_style.to_runtime());
        Ok(())
    }
}

// Static flag to control serialization behavior
static SERIALIZE_COMMANDS_AS_STRINGS: AtomicBool = AtomicBool::new(false);

fn is_command_blocks_empty(command_blocks: &[CommandsBlock]) -> bool {
    command_blocks.is_empty()
}

fn should_persist_command(command: &Commands) -> bool {
    !matches!(
        command,
        Commands::Quit(_) | Commands::StartCommandsBlock(_) | Commands::FinishCommandsBlock
    )
}

/// Set whether CommandHistory should serialize as strings when the raw_string is available
pub fn set_serialize_commands_as_strings(value: bool) {
    SERIALIZE_COMMANDS_AS_STRINGS.store(value, std::sync::atomic::Ordering::Relaxed);
}

/// Get the current setting for CommandHistory serialization behavior
pub fn get_serialize_commands_as_strings() -> bool {
    SERIALIZE_COMMANDS_AS_STRINGS.load(std::sync::atomic::Ordering::Relaxed)
}

pub struct SerializeCommandsAsStringsGuard {
    previous: bool,
}

impl SerializeCommandsAsStringsGuard {
    pub fn new(value: bool) -> Self {
        let previous = get_serialize_commands_as_strings();
        set_serialize_commands_as_strings(value);
        Self { previous }
    }
}

impl Drop for SerializeCommandsAsStringsGuard {
    fn drop(&mut self) {
        set_serialize_commands_as_strings(self.previous);
    }
}

/// Represents a command with optional raw string representation
///
/// This struct stores a parsed command or a template awaiting scoped variables,
/// plus the original string when available. This preserves the exact user input
/// while keeping structured command data accessible. Templates carry their own
/// required text in the command variant.
#[derive(Debug, Clone, PartialEq)]
pub struct CommandHistory {
    /// The parsed command or a template awaiting scoped variables
    pub command: Commands,
    /// The original string representation of the command, if available
    pub raw_string: Option<String>,
}

impl JsonSchema for CommandHistory {
    fn schema_name() -> std::borrow::Cow<'static, str> {
        "CommandHistory".into()
    }

    fn json_schema(generator: &mut schemars::SchemaGenerator) -> Schema {
        // Serialization exposes the command directly, including deferred template strings.
        schemars::json_schema!({
            "description": "A raw command string (including scoped templates) or a structured command.",
            "anyOf": [
                { "type": "string" },
                generator.subschema_for::<Commands>()
            ]
        })
    }
}

impl Serialize for CommandHistory {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        if let Commands::CommandTemplate(raw) = &self.command {
            return raw.serialize(serializer);
        }

        if get_serialize_commands_as_strings() {
            if let Some(ref raw_string) = self.raw_string {
                raw_string.serialize(serializer)
            } else {
                self.command.serialize(serializer)
            }
        } else {
            self.command.serialize(serializer)
        }
    }
}

impl<'de> Deserialize<'de> for CommandHistory {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: serde::Deserializer<'de>,
    {
        use serde::de;
        use serde::de::Visitor;
        use std::fmt;

        struct CommandHistoryVisitor;

        impl<'de> Visitor<'de> for CommandHistoryVisitor {
            type Value = CommandHistory;

            fn expecting(&self, formatter: &mut fmt::Formatter) -> fmt::Result {
                formatter.write_str("a string or a Commands structure")
            }

            fn visit_str<E>(self, value: &str) -> Result<Self::Value, E>
            where
                E: de::Error,
            {
                CommandHistory::from_raw_string(value).map_err(|err| {
                    E::custom(format!(
                        "Failed to parse command string '{}': {}",
                        value, err
                    ))
                })
            }

            fn visit_string<E>(self, value: String) -> Result<Self::Value, E>
            where
                E: de::Error,
            {
                self.visit_str(&value)
            }

            fn visit_seq<A>(self, mut seq: A) -> Result<Self::Value, A::Error>
            where
                A: de::SeqAccess<'de>,
            {
                // Handle TOML array format for enums like [Quit]
                let command =
                    Commands::deserialize(de::value::SeqAccessDeserializer::new(&mut seq))?;
                Ok(CommandHistory {
                    command,
                    raw_string: None,
                })
            }

            fn visit_map<A>(self, map: A) -> Result<Self::Value, A::Error>
            where
                A: de::MapAccess<'de>,
            {
                // Handle map format for enums
                let command = Commands::deserialize(de::value::MapAccessDeserializer::new(map))?;
                Ok(CommandHistory {
                    command,
                    raw_string: None,
                })
            }
        }

        deserializer.deserialize_any(CommandHistoryVisitor)
    }
}

impl CommandHistory {
    /// Create a new CommandHistory with just a command (no raw string)
    pub fn new(command: Commands) -> Self {
        Self {
            command,
            raw_string: None,
        }
    }

    /// Create a new CommandHistory with both command and raw string
    pub fn new_with_raw(command: Commands, raw_string: String) -> Self {
        Self {
            command,
            raw_string: Some(raw_string),
        }
    }

    pub fn new_template(raw_string: String) -> Self {
        Self::new(Commands::CommandTemplate(raw_string))
    }

    pub fn is_template(&self) -> bool {
        matches!(self.command, Commands::CommandTemplate(_))
    }

    pub fn raw_string(&self) -> Option<&str> {
        match &self.command {
            Commands::CommandTemplate(raw) => Some(raw),
            _ => self.raw_string.as_deref(),
        }
    }

    pub fn semantically_eq(&self, other: &Self) -> bool {
        self.command == other.command
    }

    /// Create a CommandHistory from a command (alias for new)
    pub fn from_command(command: Commands) -> Self {
        Self::new(command)
    }

    /// Parse a raw string into a CommandHistory
    ///
    /// This function attempts to parse the raw string using clap, and if successful,
    /// creates a CommandHistory with both the parsed command and the original string.
    pub fn from_raw_string(raw_string: &str) -> Result<Self, clap::Error> {
        use clap::error::ErrorKind;

        let args = split_command_line(raw_string)
            .map(normalize_clap_args)
            .map_err(|_| {
                clap::Error::raw(
                    ErrorKind::InvalidValue,
                    "Could not parse command: unmatched quotes or trailing escape",
                )
            })?;

        match Self::from_args_and_raw(args, raw_string.to_string()) {
            Ok(command) => Ok(command),
            Err(_) if contains_placeholder(raw_string) => Ok(Self::new_template(raw_string.into())),
            Err(err) => Err(err),
        }
    }

    pub fn from_args_and_raw(args: Vec<String>, raw_string: String) -> Result<Self, clap::Error> {
        use crate::Repl;
        use clap::Parser;

        let cli = Repl::try_parse_from(
            std::iter::once("gammaloop").chain(args.iter().map(String::as_str)),
        )?;

        Ok(Self::new_with_raw(cli.command, raw_string))
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, Default, JsonSchema, PartialEq)]
#[serde(default, deny_unknown_fields)]
pub struct RunHistory {
    /// Default runtime settings restored before replaying the recorded commands.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub default_runtime_settings: RuntimeSettings,

    /// State and global CLI settings captured with this run history.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub cli_settings: CLISettings,

    /// Named reusable command sequences declared by run cards.
    #[serde(skip_serializing_if = "is_command_blocks_empty")]
    pub command_blocks: Vec<CommandsBlock>,
    // #[serde(with = "serde_yaml::with::singleton_map_recursive")]
    // #[schemars(with = "Vec<CommandHistory>")]
    /// Ordered top-level commands persisted for replay.
    pub commands: Vec<CommandHistory>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Default, JsonSchema, PartialEq)]
#[serde(default, deny_unknown_fields)]
pub struct CommandsBlock {
    pub name: String,
    pub commands: Vec<CommandHistory>,
}

#[derive(Debug, Deserialize, Default)]
#[serde(default, deny_unknown_fields)]
struct RawRunHistoryToml {
    default_runtime_settings: RuntimeSettings,
    cli_settings: CLISettings,
    command_blocks: Vec<RawCommandsBlockToml>,
    commands: Vec<TomlValue>,
}

#[derive(Debug, Deserialize, Default)]
#[serde(default, deny_unknown_fields)]
struct RawCommandsBlockToml {
    name: String,
    commands: Vec<TomlValue>,
}

impl CommandsBlock {
    pub fn semantically_eq(&self, other: &Self) -> bool {
        self.name == other.name
            && self.commands.len() == other.commands.len()
            && self
                .commands
                .iter()
                .zip(other.commands.iter())
                .all(|(left, right)| left.semantically_eq(right))
    }
}

impl SmartSerde for RunHistory {
    fn has_schema_path(&self, online: bool) -> Option<Result<PathBuf>> {
        Some(get_schema_folder(online).map(|f| f.join("runhistory.json")))
    }
}

impl RunHistory {
    pub fn freeze_boot_settings_from(&mut self, boot_run_history: &RunHistory) {
        self.cli_settings.global = boot_run_history.cli_settings.global.clone();
        self.default_runtime_settings = boot_run_history.default_runtime_settings.clone();
    }

    pub fn frozen_boot_settings_match(&self, boot_run_history: &RunHistory) -> bool {
        self.cli_settings.global == boot_run_history.cli_settings.global
            && self.default_runtime_settings == boot_run_history.default_runtime_settings
    }

    /// Add a command to the run history
    pub fn push(&mut self, command: Commands) {
        self.push_with_raw(command, None);
    }

    /// Add a command with optional raw string to the run history
    ///
    /// If raw_string is provided, it will be stored alongside the command
    /// for potential later serialization as a string.
    pub fn push_with_raw(&mut self, command: Commands, raw_string: Option<String>) {
        if should_persist_command(&command) {
            self.commands.push(CommandHistory {
                command,
                raw_string,
            });
        }
    }

    pub fn schema() -> Schema {
        schema_for!(RunHistory)
    }

    pub fn validate(&self) -> Result<()> {
        let mut seen_names = HashSet::with_capacity(self.command_blocks.len());
        for block in &self.command_blocks {
            if block.name.trim().is_empty() {
                return Err(eyre!(
                    "Run card `command_blocks` contains a block with an empty name"
                ));
            }
            if !seen_names.insert(block.name.clone()) {
                return Err(eyre!(
                    "Run card `command_blocks` contains duplicate block name '{}'",
                    block.name
                ));
            }
        }
        Ok(())
    }

    pub fn command_block(&self, name: &str) -> Option<&CommandsBlock> {
        self.command_blocks.iter().find(|block| block.name == name)
    }

    pub fn command_block_placeholder_names(&self, name: &str) -> BTreeSet<String> {
        self.command_block_placeholder_specs(name)
            .into_iter()
            .map(|spec| spec.name)
            .collect()
    }

    pub fn command_block_placeholder_specs(&self, name: &str) -> BTreeSet<PlaceholderSpec> {
        let mut placeholders = BTreeSet::new();
        let mut visited = HashSet::new();
        self.collect_command_block_placeholder_specs(name, &mut visited, &mut placeholders);
        placeholders
    }

    fn collect_command_block_placeholder_specs(
        &self,
        name: &str,
        visited: &mut HashSet<String>,
        placeholders: &mut BTreeSet<PlaceholderSpec>,
    ) {
        if !visited.insert(name.to_string()) {
            return;
        }

        let Some(block) = self.command_block(name) else {
            return;
        };

        for command in &block.commands {
            if let Some(raw) = command.raw_string() {
                placeholders.extend(placeholder_specs(raw));
            }
            let Commands::Run(run) = &command.command else {
                continue;
            };
            for nested_name in run.selected_block_names() {
                let mut nested_placeholders = BTreeSet::new();
                self.collect_command_block_placeholder_specs(
                    nested_name,
                    visited,
                    &mut nested_placeholders,
                );
                for defined in &run.defines {
                    nested_placeholders.retain(|spec| spec.name.as_str() != defined.key.as_str());
                }
                placeholders.extend(nested_placeholders);
            }
        }
        visited.remove(name);
    }

    pub fn select_command_blocks(
        &self,
        selected_block_names: &[String],
    ) -> Result<Vec<CommandsBlock>> {
        let mut selected = Vec::with_capacity(selected_block_names.len());
        for name in selected_block_names {
            let block = self.command_block(name).ok_or_else(|| {
                eyre!(
                    "Unknown command block '{}'. Available command blocks: {}",
                    name,
                    self.command_blocks
                        .iter()
                        .map(|block| block.name.as_str())
                        .collect::<Vec<_>>()
                        .join(", ")
                )
            })?;
            selected.push(block.clone());
        }
        Ok(selected)
    }

    pub fn conflicting_command_block_names(&self, command_blocks: &[CommandsBlock]) -> Vec<String> {
        command_blocks
            .iter()
            .filter_map(|new_block| match self.command_block(&new_block.name) {
                Some(existing_block) if !existing_block.semantically_eq(new_block) => {
                    Some(new_block.name.clone())
                }
                _ => None,
            })
            .collect()
    }

    pub fn merge_command_blocks_with_overwrite(
        &mut self,
        command_blocks: &[CommandsBlock],
        overwrite_conflicts: bool,
    ) -> Result<()> {
        for new_block in command_blocks {
            match self
                .command_blocks
                .iter()
                .position(|existing| existing.name == new_block.name)
            {
                Some(index) if self.command_blocks[index].semantically_eq(new_block) => {}
                Some(index) if overwrite_conflicts => {
                    self.command_blocks[index] = new_block.clone();
                }
                Some(_) => {
                    return Err(eyre!(
                        "Run card command block '{}' redefines an existing block with different commands",
                        new_block.name
                    ));
                }
                None => self.command_blocks.push(new_block.clone()),
            }
        }
        self.validate()
    }

    pub fn merge_command_blocks(&mut self, command_blocks: &[CommandsBlock]) -> Result<()> {
        self.merge_command_blocks_with_overwrite(command_blocks, false)
    }

    pub fn apply_session_settings(
        &self,
        global_settings: &mut CLISettings,
        default_runtime_settings: &mut RuntimeSettings,
    ) -> Result<()> {
        if self.cli_settings.global != GlobalSettings::default() {
            global_settings.global = self.cli_settings.global.clone();
            global_settings.sync_settings()?;
        }
        if self.default_runtime_settings != RuntimeSettings::default() {
            *default_runtime_settings = self.default_runtime_settings.clone();
        }
        Ok(())
    }

    pub fn run(
        &mut self,
        state: &mut State,
        global_settings: &mut CLISettings,
        default_runtime_settings: &mut RuntimeSettings,
    ) -> Result<ControlFlow<SaveState>> {
        let mut session_state = crate::session::CliSessionState::default();
        let mut session = crate::session::CliSession::new(
            state,
            self,
            global_settings,
            default_runtime_settings,
            &mut session_state,
        );
        session.replay_run_history()
    }

    pub(crate) fn filtered_for_save(&self) -> Self {
        let mut filtered = self.clone();
        filtered.commands.retain(|command_history| {
            command_history.is_template() || should_persist_command(&command_history.command)
        });
        filtered
    }

    pub(crate) fn to_toml_string(&self, serialize_commands_as_strings: bool) -> Result<String> {
        let _serialize_commands_guard =
            SerializeCommandsAsStringsGuard::new(serialize_commands_as_strings);
        render_smart_toml(&self.filtered_for_save())
    }

    pub fn load(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref();
        debug!("Loaded run history from file {}", path.display());

        let runhistory = match path.extension().and_then(|ext| ext.to_str()) {
            Some("toml") => Self::load_toml(path)?,
            _ => Self::from_file(path, "run history")?,
        };
        runhistory.validate()?;
        Ok(runhistory)
    }

    pub fn save_toml(
        &self,
        root_folder: &Path,
        override_state_file: bool,
        _strict: bool,
    ) -> Result<()> {
        self.filtered_for_save()
            .to_file(root_folder.join("run.toml"), override_state_file)?;

        //Self::schema().to_file(root_folder.join("run_schema.json"))?;
        Ok(())
    }

    pub fn save_yaml(
        &self,
        root_folder: &Path,
        override_state_file: bool,
        _strict: bool,
    ) -> Result<()> {
        self.filtered_for_save()
            .to_file(root_folder.join("run.yaml"), override_state_file)?;
        //Self::schema().to_file(root_folder.join("run_schema.json"))?;
        Ok(())
    }

    fn load_toml(path: &Path) -> Result<Self> {
        let raw = fs::read_to_string(path)
            .with_context(|| format!("Could not open run history file {}", path.display()))?;
        let raw_run_history: RawRunHistoryToml =
            toml::from_str(&raw).wrap_err("Error parsing run history toml")?;

        let commands = raw_run_history
            .commands
            .into_iter()
            .enumerate()
            .map(|(index, value)| {
                parse_toml_command_history(value, &format!("top-level command #{}", index + 1))
            })
            .collect::<Result<Vec<_>>>()?;

        let command_blocks = raw_run_history
            .command_blocks
            .into_iter()
            .map(|block| {
                let RawCommandsBlockToml { name, commands } = block;
                let commands = commands
                    .into_iter()
                    .enumerate()
                    .map(|(index, value)| {
                        parse_toml_command_history(
                            value,
                            &format!("command block '{}' command #{}", name, index + 1),
                        )
                    })
                    .collect::<Result<Vec<_>>>()?;
                Ok(CommandsBlock { name, commands })
            })
            .collect::<Result<Vec<_>>>()?;

        Ok(Self {
            default_runtime_settings: raw_run_history.default_runtime_settings,
            cli_settings: raw_run_history.cli_settings,
            command_blocks,
            commands,
        })
    }
}

fn parse_toml_command_history(value: TomlValue, context: &str) -> Result<CommandHistory> {
    match value {
        TomlValue::String(raw) => CommandHistory::from_raw_string(&raw)
            .map_err(|err| eyre!("Failed to parse {} '{}': {}", context, raw, err)),
        other => other
            .try_into::<CommandHistory>()
            .map_err(|err| eyre!("Failed to parse {}: {}", context, err)),
    }
}

#[cfg_attr(
    feature = "python",
    pyo3::pyclass(from_py_object, unsendable, name = "GammaLoopState")
)]
#[derive(Clone)]
pub struct State {
    /// Active physics model used to interpret processes and integrands.
    pub model: Model,
    /// Numerical input-parameter values currently applied to the model.
    pub model_parameters: InputParamCard<F<f64>>,
    /// Imported processes together with their generated integrands.
    pub process_list: ProcessList,
    /// Generation provenance indexed by process and integrand.
    pub generation_summaries: BTreeMap<IntegrandGenerationSummaryKey, IntegrandGenerationSummary>,
}

const STATE_MANIFEST_FILE: &str = "state_manifest.toml";
const INTEGRAND_GENERATION_SUMMARY_FILE: &str = "generation_summary.json";
// Version 20 removes the physical-cut reversal mask from threshold runtime data.
// Projected E-surfaces now certify their own oriented momentum boundary.
// Version 19 stores ordered generated representations and their separate expression,
// evaluator and denominator payloads using main's evaluator format. Reject older
// main and combined-factorization states before importing symbolic data.
// Version 15 gives each orientation-specific Fermi sector a one-entry evaluator
// catalogue indexed locally from zero. Older full-catalogue sectors must be regenerated.
// Version 14 stores one source-frame sign per generated CFF and rational component,
// replacing the duplicate core/denominator signs in the positional bincode layout.
// Version 13 persists the selected medium in graph parameter builders. Amplitude graph
// terms store denominator H-surfaces and zero-temperature Fermi-surface evaluators.
// Frozen SymJIT, C++, and assembly modes for amplitudes and cross sections store
// CompilationOptionsSnapshot, including jit_direct_translation:
// SymJIT replaces its bare optimization level, while C++/assembly snapshots gain the field.
// Older positional bincode layouts must be regenerated.
// Version 12 names square roots OnShellEnergy and energy sums Esurface. Reject older
// states before Symbolica import can assign the new meaning to an old Esurface atom.
// Version 11 persists function inlining policies and caller-scope alias metadata.
// Version 10 records UFO and subgraph printer registrations, including symbols removed
// from a restricted model. Older archives cannot restore those callbacks and must be regenerated.
// Version 9 combines the Symbolica 3 evaluator/CFF payloads with advanced sampling
// and multiplier layouts. Earlier states must be regenerated.
// Version 8 adds multiplier function-map metadata and on-shell energy inputs to
// the positional bincode layouts. Older generated states must be regenerated.
// Version 7 stores CFF coefficients using native Rational encoding.
// Version 7 stores master-topology amplitude metadata and removes the coerced
// common-parent LU subspaces. Older generated states must be regenerated.
// Version 6 removes obsolete deferred-integrand fields from the positional
// amplitude and cut-integrand layouts.
// Version 5 persists component-local generated-CFF ownership and prefactor
// metadata. Older states use a previous positional bincode layout and must be
// regenerated rather than decoded as the new expression type.
// Local UV forest contributions remain compatible with this layout because
// they are combined into one persisted integrand before evaluator construction.
// Version 18 combines the canonical FeynKit model and current compact runtime layout.
// Older states from either development branch must be regenerated.
// Version 19 retains tensor interfaces in runtime graph fragments and numerator
// definitions. Older positional archives must be regenerated.
// Version 20 also retains the graph's global numerator and projector interfaces.
// Version 21 stores fully indexed tensor interfaces without PartialIndex wire tags.
// Older positional archives must be regenerated; unresolved ports are not assigned indices.
// Version 22 combines indexed FeynKit tensors with ordered CFF/LTD runtime payloads.
// Main version20 and published FeynKit version21 have incompatible layouts and
// must be rejected before model parsing, symbolic import or process decoding.
// Version 23 persists each graph's model as a structural fingerprint and rebinds
// graphs to the state's model.json instead of embedding a model copy per graph.
// It also keeps full finalized cuts beside selected cuts and maps compact integrand
// terms to their stored source graphs.
// Version 24 adds the fixed on-shell spatial references, exact subtraction
// velocities and axis-angle rotations to the shared-model graph layout.
// States from both version-23 branches require regeneration.
// Version 25 stores regional tensor interfaces and raw leaf ports in tensor
// archive v2.
// Version 26 keeps those tensor proofs and moves to tensor archive v3, which adds
// native composite tensor dimensions (`Dimension::Expr`) and producer-scoped private
// indices (`AbstractIndex::Scoped`), replacing the retired topology-local UV index family.
// Version 27 combines version-26 tensor archive v3 and the version-24 fixed
// on-shell graph layout with staged generation requests, checked graph
// numerator data, and amplitude left/right symmetrization (process layout 5);
// field-class search remains an execution policy.
// Version 28 adds `os_soft_carrier_edges` to `LmbMultiChannelingSetup` so OSE
// channel scoring and `auto:optimized_lmb` cover massive rest-frame OS soft
// carriers.
// Version 29 moves to tensor archive v4, dropping persisted index occurrence
// history (`ExplicitIndexOccurrences`) in favor of live public/private
// bindings and regional/raw leaf facts. States through version 28 require
// regeneration.
// Version 30 removes the UV forest orchestrator selector and adopts the
// per-component renormalization prescription layout in the positional
// generation settings. States through version 29 require regeneration.
// Version 30 cross-section integrands with raised-pole LU threshold helpers also
// save `integrand/format.toml` with their helper layout; integrands without it
// use the original layout.
// Version 31 stores process layout 6, whose topology rules add the leg_insertions
// veto (QGRAF's onshell), and keeps version 30's `integrand/format.toml` helper
// layout tag. States through version 30 require regeneration.
// Version 32 stores in each graph parameter builder which model parameters its
// evaluators accept as complex inputs, including declared-real parameters that
// were complex at generation, and in each `EvaluatorStack` which residue maps
// (`reachable_residue_maps`) can be nonzero. Version 32 keeps version 31's
// `integrand/format.toml` helper layout tag. States through version 31 require
// regeneration.
// Version 33 moves to tensor archive v5, which retires the
// `idenso::cooked_dimension_v1_*` encodings of representation dimensions and
// persists native `Dimension::Expr` and `Dimension::Slice` slots, keeping
// version 32's `integrand/format.toml` helper layout tag. States through
// version 32 can hold encoded dimensions, which would load as opaque symbols,
// and require regeneration.
// Version 34 no longer stores evaluators of the multichannel weights in the
// overlap groups of amplitude threshold counterterms, which evaluate the weights
// numerically. It keeps version 32's `integrand/format.toml` helper layout tag.
// States through version 33 require regeneration.
const CURRENT_STATE_MANIFEST_VERSION: u32 = 34;
const GENERATION_THREAD_STACK_SIZE_BYTES: usize = 32 * 1024 * 1024;
/// Buffer size for reading and writing `symbolica_state.bin`: Symbolica's state
/// (de)serialisation issues many small reads and writes.
const SYMBOLICA_STATE_IO_BUFFER_BYTES: usize = 256 * 1024;

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
struct StateManifest {
    version: u32,
    #[serde(default)]
    ufo_print_symbols: Vec<String>,
    #[serde(default)]
    linnet_subgraph_print_labels: Vec<String>,
}

impl Default for StateManifest {
    fn default() -> Self {
        Self {
            version: CURRENT_STATE_MANIFEST_VERSION,
            ufo_print_symbols: Vec::new(),
            linnet_subgraph_print_labels: Vec::new(),
        }
    }
}

fn ensure_supported_state_manifest_version(manifest: &StateManifest) -> Result<()> {
    if manifest.version < CURRENT_STATE_MANIFEST_VERSION {
        return Err(eyre!(
            "State version {} predates the supported version {} and cannot be migrated. Please regenerate the saved state with this gammaloop binary.",
            manifest.version,
            CURRENT_STATE_MANIFEST_VERSION
        ));
    }
    if manifest.version > CURRENT_STATE_MANIFEST_VERSION {
        return Err(eyre!(
            "State version {} is newer than this binary supports (max {}). Please upgrade gammaloop.",
            manifest.version,
            CURRENT_STATE_MANIFEST_VERSION
        ));
    }

    Ok(())
}

fn validate_state_layout(manifest: &StateManifest, save_path: &Path) -> Result<()> {
    ensure_supported_state_manifest_version(manifest)?;

    match manifest.version {
        CURRENT_STATE_MANIFEST_VERSION => {
            if !save_path.join("symbolica_state.bin").exists() {
                return Err(eyre!(
                    "Saved state at '{}' is missing required file symbolica_state.bin",
                    save_path.display()
                ));
            }
            if !save_path.join("processes").exists() {
                return Err(eyre!(
                    "Saved state at '{}' is missing required folder processes/",
                    save_path.display()
                ));
            }
            if !save_path.join("model.json").exists() {
                return Err(eyre!(
                    "Saved state at '{}' is missing required file model.json",
                    save_path.display()
                ));
            }
            Ok(())
        }
        _ => Err(eyre!(
            "State version {} is not supported by this binary.",
            manifest.version
        )),
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum StateFolderKind {
    /// The configured state path does not exist.
    Missing,
    /// The state directory is empty apart from its optional `logs` directory.
    Scratch,
    /// The directory contains data but no state manifest.
    Unmanifested,
    /// The directory contains a supported manifest and all required state files.
    Saved,
    /// The path cannot be used as a saved state; the payload explains why.
    Invalid(String),
}

fn is_scratch_state_entry(entry: &fs::DirEntry) -> bool {
    entry.file_type().map(|ft| ft.is_dir()).unwrap_or(false)
        && entry.file_name().to_string_lossy() == "logs"
}

pub fn classify_state_folder(save_path: &Path) -> Result<StateFolderKind> {
    if !save_path.exists() {
        return Ok(StateFolderKind::Missing);
    }
    if !save_path.is_dir() {
        return Ok(StateFolderKind::Invalid(format!(
            "'{}' exists but is not a directory",
            save_path.display()
        )));
    }

    let manifest_path = save_path.join(STATE_MANIFEST_FILE);
    if manifest_path.exists() {
        let manifest = load_state_manifest(save_path)?;
        return Ok(match validate_state_layout(&manifest, save_path) {
            Ok(()) => StateFolderKind::Saved,
            Err(err) => StateFolderKind::Invalid(err.to_string()),
        });
    }

    let mut entries = fs::read_dir(save_path)
        .with_context(|| format!("Trying to read state folder '{}'", save_path.display()))?;
    if entries.by_ref().all(|entry| {
        entry
            .map(|entry| is_scratch_state_entry(&entry))
            .unwrap_or(false)
    }) {
        return Ok(StateFolderKind::Scratch);
    }

    Ok(StateFolderKind::Unmanifested)
}

fn load_state_manifest(save_path: &Path) -> Result<StateManifest> {
    let manifest_path = save_path.join(STATE_MANIFEST_FILE);
    let raw_manifest = fs::read_to_string(&manifest_path).with_context(|| {
        format!(
            "Trying to read state manifest file {}",
            manifest_path.display()
        )
    })?;
    let manifest = toml::from_str::<StateManifest>(&raw_manifest).map_err(|error| {
        eyre!(
            "Trying to parse state manifest file {}: {error}",
            manifest_path.display()
        )
    })?;
    ensure_supported_state_manifest_version(&manifest)?;
    Ok(manifest)
}

fn save_state_manifest(save_path: &Path) -> Result<()> {
    // Symbolica exports the entire symbol registry, including couplings removed from the
    // active model by restrictions. Its archive cannot serialize their print callbacks.
    let mut ufo_print_symbols: Vec<_> = SymbolicaState::symbol_iter()
        .filter(|(symbol, _)| {
            symbol.get_namespace() == "UFO" && symbol.get_print_function().is_some()
        })
        .map(|(symbol, _)| symbol.get_stripped_name().to_owned())
        .collect();
    ufo_print_symbols.sort_unstable();
    let mut linnet_subgraph_print_labels: Vec<_> = SymbolicaState::symbol_iter()
        .filter(|(symbol, _)| {
            symbol.get_namespace() == "linnet" && symbol.get_print_function().is_some()
        })
        .filter_map(|(symbol, _)| {
            symbol
                .get_stripped_name()
                .strip_prefix("S_")
                .map(str::to_owned)
        })
        .collect();
    linnet_subgraph_print_labels.sort_unstable();
    let manifest = StateManifest {
        ufo_print_symbols,
        linnet_subgraph_print_labels,
        ..StateManifest::default()
    };
    let raw_manifest =
        toml::to_string_pretty(&manifest).context("Trying to serialize state manifest to TOML")?;
    StateWriteGuard::write_atomic_file(save_path, STATE_MANIFEST_FILE, raw_manifest.as_bytes())
        .with_context(|| {
            format!(
                "Trying to write state manifest file {}",
                save_path.join(STATE_MANIFEST_FILE).display()
            )
        })?;
    Ok(())
}

fn integrand_generation_summary_path(
    root_folder: &Path,
    process: &Process,
    integrand_name: &str,
) -> PathBuf {
    let process_kind_folder = match &process.collection {
        ProcessCollection::Amplitudes(_) => "amplitudes",
        ProcessCollection::CrossSections(_) => "cross_sections",
    };

    root_folder
        .join("processes")
        .join(process_kind_folder)
        .join(&process.definition.folder_name)
        .join(integrand_name)
        .join(INTEGRAND_GENERATION_SUMMARY_FILE)
}

#[cfg(test)]
fn process_kind_folder(root_folder: &Path, process: &Process) -> PathBuf {
    let process_kind_folder = match &process.collection {
        ProcessCollection::Amplitudes(_) => "amplitudes",
        ProcessCollection::CrossSections(_) => "cross_sections",
    };

    root_folder.join("processes").join(process_kind_folder)
}

#[cfg(test)]
fn process_artifact_folder(root_folder: &Path, process: &Process) -> PathBuf {
    process_kind_folder(root_folder, process).join(&process.definition.folder_name)
}

#[cfg(test)]
fn integrand_artifact_folder(
    root_folder: &Path,
    process: &Process,
    integrand_name: &str,
) -> PathBuf {
    process_artifact_folder(root_folder, process).join(integrand_name)
}

#[cfg(test)]
fn generated_integrand_artifact_path(
    root_folder: &Path,
    process: &Process,
    integrand_name: &str,
) -> PathBuf {
    integrand_artifact_folder(root_folder, process, integrand_name).join("integrand")
}

fn validate_output_name(value: &str, flag_name: &str) -> Result<()> {
    if value.trim().is_empty() {
        return Err(eyre!("{flag_name} must not be empty"));
    }
    Ok(())
}

fn rename_process_integrand(integrand: Option<&mut ProcessIntegrand>, new_name: &str) {
    let Some(integrand) = integrand else {
        return;
    };
    let _ = integrand.get_mut_settings();
    match integrand {
        ProcessIntegrand::Amplitude(amplitude) => {
            amplitude.data.name = new_name.to_string();
        }
        ProcessIntegrand::CrossSection(cross_section) => {
            cross_section.data.name = new_name.to_string();
        }
    }
}

fn load_integrand_generation_summaries(
    root_folder: &Path,
    process_list: &ProcessList,
) -> Result<BTreeMap<IntegrandGenerationSummaryKey, IntegrandGenerationSummary>> {
    let mut summaries = BTreeMap::new();

    for (process_id, process) in process_list.processes.iter().enumerate() {
        for integrand_name in process.collection.get_integrand_names() {
            let summary_path =
                integrand_generation_summary_path(root_folder, process, integrand_name);
            if !summary_path.exists() {
                continue;
            }

            let raw_summary = fs::read_to_string(&summary_path).with_context(|| {
                format!(
                    "Trying to read integrand generation summary {}",
                    summary_path.display()
                )
            })?;
            let mut summary: IntegrandGenerationSummary = serde_json::from_str(&raw_summary)
                .with_context(|| {
                    format!(
                        "Trying to parse integrand generation summary {}",
                        summary_path.display()
                    )
                })?;
            // Reports persist the process id from the state that generated them. A
            // selective load renumbers the in-memory process list densely, so the
            // summary must follow its owning process rather than retain a stale id.
            for report in &mut summary.reports {
                report.process_id = process_id;
            }
            summaries.insert(
                IntegrandGenerationSummaryKey {
                    process_id,
                    integrand_name: integrand_name.to_string(),
                },
                summary,
            );
        }
    }

    Ok(summaries)
}

impl State {
    fn overridable_model_parameter_names(card: &InputParamCard<F<f64>>) -> Vec<String> {
        let mut names = card
            .keys()
            .map(|symbol| symbol.to_string())
            .collect::<Vec<_>>();
        names.sort();
        names
    }

    fn resolve_overridable_model_parameter_type(
        model: &Model,
        card: &InputParamCard<F<f64>>,
        parameter_name: &str,
    ) -> Result<gammalooprs::model::ParameterType> {
        let possibilities = Self::overridable_model_parameter_names(card);
        let parameter_type = external_model_parameter_type(model, parameter_name)
            .ok_or_else(|| eyre!("No model parameter named '{parameter_name}'"))
            .with_note(|| {
                format!(
                    "Possible model parameters are: {}",
                    possibilities.join(", ")
                )
            })?;

        let symbol = UFOSymbol::from(parameter_name);
        if !card.contains_key(&symbol) {
            return Err(eyre!(
                "Model parameter '{parameter_name}' cannot be overridden because it is not present in the shared top-level model_parameters.json"
            ))
            .with_note(|| format!("Possible model parameters are: {}", possibilities.join(", ")));
        }

        Ok(parameter_type)
    }

    pub fn find_generated_integrand_ref_by_name(
        &self,
        integrand_name: &str,
    ) -> Result<(usize, String)> {
        let matches = self
            .process_list
            .processes
            .iter()
            .enumerate()
            .filter_map(|(process_id, process)| {
                let found = match &process.collection {
                    ProcessCollection::Amplitudes(amplitudes) => amplitudes
                        .get(integrand_name)
                        .filter(|amplitude| amplitude.integrand.is_some())
                        .map(|_| (process_id, process.definition.folder_name.clone())),
                    ProcessCollection::CrossSections(cross_sections) => cross_sections
                        .get(integrand_name)
                        .filter(|cross_section| cross_section.integrand.is_some())
                        .map(|_| (process_id, process.definition.folder_name.clone())),
                };
                found.map(|(process_id, process_name)| {
                    (process_id, process_name, integrand_name.to_string())
                })
            })
            .collect::<Vec<_>>();

        match matches.as_slice() {
            [(process_id, _, canonical_name)] => Ok((*process_id, canonical_name.clone())),
            [] => Err(eyre!(
                "No generated integrand named '{integrand_name}' was found. Per-integrand model parameters are only supported for generated integrands."
            )),
            _ => {
                let names = matches
                    .iter()
                    .map(|(process_id, process_name, _)| format!("#{process_id} ({process_name})"))
                    .collect::<Vec<_>>();
                Err(eyre!(
                    "Integrand name '{integrand_name}' is ambiguous across generated integrands"
                ))
                .with_note(|| format!("Matching processes: {}", names.join(", ")))
            }
        }
    }

    /// Replace the session model by the one at `path`, with its own values as
    /// the parameter card.
    pub fn import_model(&mut self, path: impl AsRef<Path>) -> Result<()> {
        Model::with_parameter_display_transaction(|| {
            let model = Model::from_path(path)?;
            let card = model.default_param_card();
            self.replace_model(model, card)
        })
    }

    /// Replace the session model and its parameter card, and rebind every held
    /// graph to the new model so that graphs and session read the same values.
    ///
    /// The card is authoritative: `card` is applied to `model` before anything
    /// else, so the stored model, the card and every graph agree, also after
    /// saving and loading. All checks run on that candidate before the state
    /// changes, so on error the state is unchanged:
    /// - held graphs index the model's records, so a model with different
    ///   records is refused while any process holds graphs;
    /// - for a generated integrand whose generation decided on model values
    ///   (see [`GenerationPoint::depends_on_model_values`]), the point it
    ///   resolves to must stay at its generation point (see [`Self::ensure_generation_point_kept`]);
    /// - every generated integrand must resolve its settings overlay against
    ///   the new card, and the resulting model must supply every model value
    ///   its parameter builders read.
    ///
    /// The integrands' runtime caches are invalidated, so their next warm-up
    /// uses the new values.
    /// Model construction also registers standalone display labels. When an
    /// application constructs a candidate that this method can reject, enclose
    /// both operations in [Model::with_parameter_display_transaction].
    /// File imports and CLI model imports already provide this scope.
    ///
    pub fn replace_model(&mut self, model: Model, mut card: InputParamCard<F<f64>>) -> Result<()> {
        Model::with_parameter_display_transaction(|| {
            let mut candidate = model;
            let checked = self
                .process_list
                .ensure_graphs_bound_to(&candidate)
                .and_then(|()| {
                    candidate.apply_param_card(&card)?;
                    // A computed value that is kept would contradict the next change.
                    card.retain(|name, _| !candidate.computes(name.namespaceless_string()));
                    self.ensure_model_replaceable(&candidate, &card)
                });
            if let Err(error) = checked {
                return Err(error.wrap_err(format!(
                    "Model '{}' was not applied; the state is unchanged",
                    candidate.name()
                )));
            }
            self.model = candidate;
            self.model_parameters = card;
            self.process_list
                .rebind_graph_models(&Arc::new(self.model.clone()));
            Ok(())
        })
    }

    /// The value checks of [`Self::replace_model`] for a candidate model and
    /// card with the records of the held graphs.
    fn ensure_model_replaceable(&self, model: &Model, card: &InputParamCard<F<f64>>) -> Result<()> {
        for (process_id, process) in self.process_list.processes.iter().enumerate() {
            let folder = &process.definition.folder_name;
            let integrands: Vec<(&String, &ProcessIntegrand)> = match &process.collection {
                ProcessCollection::Amplitudes(amplitudes) => amplitudes
                    .iter()
                    .filter_map(|(name, amplitude)| Some((name, amplitude.integrand.as_ref()?)))
                    .collect(),
                ProcessCollection::CrossSections(cross_sections) => cross_sections
                    .iter()
                    .filter_map(|(name, cross_section)| {
                        Some((name, cross_section.integrand.as_ref()?))
                    })
                    .collect(),
            };
            for (name, integrand) in integrands {
                // The model every evaluation of this integrand warms up with.
                let effective = Self::effective_model(model, card, integrand.get_settings())
                    .wrap_err_with(|| {
                        format!(
                            "integrand '{name}' of process '{folder}' has model settings that the \
                             new parameter card cannot resolve; reset them with `set model -p \
                             name:{folder} -i {name} defaults` first"
                        )
                    })?;
                self.ensure_effective_point_kept(
                    process_id,
                    name,
                    &effective,
                    integrand.get_settings(),
                )?;
                integrand
                    .ensure_model_values(&effective)
                    .wrap_err_with(|| {
                        format!("integrand '{name}' of process '{folder}' cannot use the new model")
                    })?;
            }
        }
        Ok(())
    }

    /// Check, before anything is written, that a save can be loaded back:
    /// saved graphs persist only their model's identity and rebind to the saved
    /// model.json. This is an identity check only, so a state of ungenerated
    /// graphs needs no numerical model values.
    pub fn ensure_graphs_match_model(&self) -> Result<()> {
        self.process_list
            .ensure_graphs_bound_to(&self.model)
            .wrap_err("State was not saved: its graphs do not match its model")
    }

    /// The model handle that graphs imported now share with the held graphs.
    pub fn shared_graph_model(&self) -> Arc<Model> {
        self.process_list
            .shared_graph_model()
            .filter(|model| model.fingerprint() == self.model.fingerprint())
            .cloned()
            .unwrap_or_else(|| Arc::new(self.model.clone()))
    }

    fn matching_process_ids(&self, process: Option<&ProcessRef>) -> Result<Vec<usize>> {
        let Some(process) = process else {
            return Ok((0..self.process_list.processes.len()).collect());
        };

        match process {
            ProcessRef::Id(id) => Ok((*id < self.process_list.processes.len())
                .then_some(*id)
                .into_iter()
                .collect()),
            ProcessRef::Name(name) => Ok(self
                .process_list
                .processes
                .iter()
                .position(|p| p.definition.folder_name == *name)
                .into_iter()
                .collect()),
            ProcessRef::Unqualified(value) => {
                let name_match = self
                    .process_list
                    .processes
                    .iter()
                    .position(|p| p.definition.folder_name == *value);
                if let Ok(id) = value.parse::<usize>() {
                    let id_valid = id < self.process_list.processes.len();
                    match (id_valid, name_match) {
                        (true, Some(_)) => Err(eyre!(
                            "Ambiguous process reference '{}'. Use '#{}' or 'name:{}' to disambiguate.",
                            value,
                            id,
                            value
                        )),
                        (true, None) => Ok(vec![id]),
                        (false, Some(index)) => Ok(vec![index]),
                        (false, None) => Ok(vec![]),
                    }
                } else {
                    Ok(name_match.into_iter().collect())
                }
            }
        }
    }

    pub fn remove_selected_integrands(
        &mut self,
        process: Option<&ProcessRef>,
        integrand_name: Option<&str>,
    ) -> Result<Vec<RemovedIntegrand>> {
        let process_ids = self.matching_process_ids(process)?;
        let mut removed = Vec::new();

        for process_id in process_ids.into_iter().rev() {
            let process_name = self.process_list.processes[process_id]
                .definition
                .folder_name
                .clone();
            let integrand_names = {
                let collection = &self.process_list.processes[process_id].collection;
                match integrand_name {
                    Some(name) => collection
                        .get_integrand_names()
                        .into_iter()
                        .find(|candidate| *candidate == name)
                        .map(|name| vec![name.to_string()])
                        .unwrap_or_default(),
                    None => collection
                        .get_integrand_names()
                        .into_iter()
                        .map(str::to_string)
                        .collect(),
                }
            };

            if integrand_names.is_empty() {
                continue;
            }

            {
                let process_entry = &mut self.process_list.processes[process_id];
                for integrand_name in &integrand_names {
                    process_entry.collection.remove_integrand(integrand_name)?;
                }
            }
            for integrand_name in &integrand_names {
                self.generation_summaries
                    .remove(&IntegrandGenerationSummaryKey {
                        process_id,
                        integrand_name: integrand_name.clone(),
                    });
            }

            let removed_empty_process = self.process_list.processes[process_id]
                .collection
                .get_integrand_names()
                .is_empty();
            if removed_empty_process {
                self.process_list.processes.remove(process_id);
                self.remove_generation_summaries_for_process(process_id);
            }

            for integrand_name in integrand_names {
                removed.push(RemovedIntegrand {
                    process_id,
                    process_name: process_name.clone(),
                    integrand_name,
                    removed_empty_process,
                });
            }
        }

        removed.reverse();
        Ok(removed)
    }

    pub fn remove_process(&mut self, process: Option<&ProcessRef>) -> Result<RemovedProcess> {
        let process_id = self.resolve_process_ref(process)?;
        let removed = self.process_list.processes.remove(process_id);
        self.remove_generation_summaries_for_process(process_id);
        Ok(RemovedProcess {
            process_id,
            process_name: removed.definition.folder_name,
        })
    }

    pub fn remove_integrand(
        &mut self,
        process: &ProcessRef,
        integrand_name: &str,
    ) -> Result<RemovedIntegrand> {
        let process_id = process.resolve(&self.process_list)?;
        let (process_name, canonical_integrand_name, removed_empty_process) = {
            let process_entry = &mut self.process_list.processes[process_id];
            let process_name = process_entry.definition.folder_name.clone();
            let canonical_integrand_name = process_entry
                .collection
                .find_integrand(Some(integrand_name.to_string()))?;
            process_entry
                .collection
                .remove_integrand(&canonical_integrand_name)?;
            let removed_empty_process = process_entry.collection.get_integrand_names().is_empty();
            (
                process_name,
                canonical_integrand_name,
                removed_empty_process,
            )
        };
        self.generation_summaries
            .remove(&IntegrandGenerationSummaryKey {
                process_id,
                integrand_name: canonical_integrand_name.clone(),
            });

        if removed_empty_process {
            self.process_list.processes.remove(process_id);
            self.remove_generation_summaries_for_process(process_id);
        }

        Ok(RemovedIntegrand {
            process_id,
            process_name,
            integrand_name: canonical_integrand_name,
            removed_empty_process,
        })
    }

    pub fn resolve_process_ref(&self, process: Option<&ProcessRef>) -> Result<usize> {
        match process {
            Some(process_ref) => process_ref.resolve(&self.process_list),
            None => self.process_list.find_process(None),
        }
    }

    pub fn find_integrand_ref(
        &self,
        process: Option<&ProcessRef>,
        integrand_name: Option<&String>,
    ) -> Result<(usize, String)> {
        let process_id = self.resolve_process_ref(process)?;
        let integrand_name = self.process_list.processes[process_id]
            .collection
            .find_integrand(integrand_name.cloned())
            .with_note(|| format!("in process id {process_id}"))?;
        Ok((process_id, integrand_name))
    }

    pub fn get_integrand_info(
        &self,
        process: Option<&ProcessRef>,
        integrand_name: Option<&String>,
    ) -> Result<IntegrandInfo> {
        let (process_id, integrand_name) = self.find_integrand_ref(process, integrand_name)?;
        collect_integrand_info(self, process_id, &integrand_name)
    }

    pub fn duplicate_integrand(
        &mut self,
        process: Option<&ProcessRef>,
        integrand_name: Option<&String>,
        output_process_name: &str,
        output_integrand_name: &str,
    ) -> Result<()> {
        validate_output_name(output_process_name, "--output_process_name")?;
        validate_output_name(output_integrand_name, "--output_integrand_name")?;

        let (source_process_id, source_integrand_name) =
            self.find_integrand_ref(process, integrand_name)?;
        let mut payload =
            self.cloned_integrand_payload(source_process_id, &source_integrand_name)?;
        payload.rename(output_integrand_name);
        let insertion = self.insert_integrand_copy(
            source_process_id,
            &source_integrand_name,
            output_process_name,
            output_integrand_name,
            payload,
            false,
            false,
            false,
        )?;
        self.copy_generation_summary(
            source_process_id,
            &source_integrand_name,
            insertion.process_id,
            &insertion.integrand_name,
        );
        Ok(())
    }

    /// Give a copied integrand the generation summary of its source, with the
    /// source's exact generation point: the copy was generated there too.
    /// Reports of graphs the copy no longer holds are dropped.
    fn copy_generation_summary(
        &mut self,
        source_process_id: usize,
        source_integrand_name: &str,
        process_id: usize,
        integrand_name: &str,
    ) {
        let key = IntegrandGenerationSummaryKey {
            process_id,
            integrand_name: integrand_name.to_string(),
        };
        let generated = self
            .process_list
            .get_integrand(process_id, integrand_name)
            .is_ok_and(|resolved| resolved.integrand.is_some());
        let source = self
            .generation_summary(source_process_id, source_integrand_name)
            .cloned();
        let Some(mut summary) = source.filter(|_| generated) else {
            self.generation_summaries.remove(&key);
            return;
        };
        let graph_names: BTreeSet<String> =
            match &self.process_list.processes[process_id].collection {
                ProcessCollection::Amplitudes(amplitudes) => amplitudes
                    .get(integrand_name)
                    .map(|amplitude| {
                        amplitude
                            .graphs
                            .iter()
                            .map(|graph| graph.graph.name.clone())
                            .collect()
                    })
                    .unwrap_or_default(),
                ProcessCollection::CrossSections(cross_sections) => cross_sections
                    .get(integrand_name)
                    .map(|cross_section| {
                        cross_section
                            .supergraphs
                            .iter()
                            .map(|graph| graph.graph.name.clone())
                            .collect()
                    })
                    .unwrap_or_default(),
            };
        summary
            .reports
            .retain(|report| graph_names.contains(&report.graph_name));
        for report in &mut summary.reports {
            report.process_id = process_id;
            report.integrand_name = integrand_name.to_string();
        }
        self.generation_summaries.insert(key, summary);
    }

    pub fn select_integrand_graph_groups(
        &mut self,
        process: Option<&ProcessRef>,
        integrand_name: Option<&String>,
        selection: &GraphGroupSelectionSpec,
        target: &GraphGroupSelectionTarget,
        context: GraphGroupSelectionContext<'_>,
    ) -> Result<SelectedGraphGroups> {
        if target.clear_existing_processes && !target.is_copy_mode() {
            return Err(eyre!(
                "--clear-existing-processes requires --output_process or --output_integrand for `select`"
            ));
        }

        let (source_process_id, source_integrand_name) =
            self.find_integrand_ref(process, integrand_name)?;
        let (source_process_name, plan, discarded_generated_integrand) = {
            let process_entry = &self.process_list.processes[source_process_id];
            let process_name = process_entry.definition.folder_name.clone();
            match &process_entry.collection {
                ProcessCollection::Amplitudes(amplitudes) => {
                    if selection.has_raised_cut_rules() {
                        return Err(eyre!(
                            "Raised-cut signature selection can only be used with cross-section integrands."
                        ));
                    }
                    if selection.mode() == GraphGroupSelectionMode::CrossSectionAmplitudeGraphs {
                        return Err(eyre!(
                            "`select --amplitude-graphs` can only be used with cross-section integrands."
                        ));
                    }
                    let amplitude = amplitudes.get(&source_integrand_name).ok_or_else(|| {
                        eyre!(
                            "No amplitude named '{}' in process '{}'",
                            source_integrand_name,
                            process_name
                        )
                    })?;
                    let plan = amplitude.plan_graph_group_selection(selection, &self.model)?;
                    amplitude.validate_graph_group_selection_plan(&plan)?;
                    (process_name, plan, amplitude.integrand.is_some())
                }
                ProcessCollection::CrossSections(cross_sections) => {
                    let cross_section =
                        cross_sections.get(&source_integrand_name).ok_or_else(|| {
                            eyre!(
                                "No cross section named '{}' in process '{}'",
                                source_integrand_name,
                                process_name
                            )
                        })?;
                    let plan = cross_section.plan_graph_group_selection_with_context(
                        selection,
                        &self.model,
                        &process_entry.definition,
                        context.generation_settings,
                    )?;
                    cross_section.validate_graph_group_selection_plan(&plan)?;
                    (process_name, plan, cross_section.integrand.is_some())
                }
            }
        };
        let report = plan.report().clone();
        let source = SelectionSource {
            process_id: source_process_id,
            process_name: source_process_name,
            integrand_name: source_integrand_name,
        };

        if target.is_copy_mode() {
            return self.select_integrand_graph_groups_to_output(
                &source,
                &plan,
                report,
                target,
                context.read_only_state,
            );
        }

        if discarded_generated_integrand && context.read_only_state {
            return Err(eyre!(
                "Cannot select graph groups for generated integrand '{}' in process '{}' because this session was started with --read-only-state. Restart without --read-only-state or select before generation.",
                source.integrand_name,
                source.process_name
            ));
        }

        {
            let process_entry = &mut self.process_list.processes[source.process_id];
            match &mut process_entry.collection {
                ProcessCollection::Amplitudes(amplitudes) => {
                    let amplitude =
                        amplitudes.get_mut(&source.integrand_name).ok_or_else(|| {
                            eyre!(
                                "No amplitude named '{}' in process '{}'",
                                source.integrand_name,
                                source.process_name
                            )
                        })?;
                    amplitude.apply_graph_group_selection(&plan)?;
                }
                ProcessCollection::CrossSections(cross_sections) => {
                    let cross_section =
                        cross_sections
                            .get_mut(&source.integrand_name)
                            .ok_or_else(|| {
                                eyre!(
                                    "No cross section named '{}' in process '{}'",
                                    source.integrand_name,
                                    source.process_name
                                )
                            })?;
                    cross_section.apply_graph_group_selection(&plan)?;
                }
            }
        }

        if discarded_generated_integrand {
            self.generation_summaries
                .remove(&IntegrandGenerationSummaryKey {
                    process_id: source.process_id,
                    integrand_name: source.integrand_name.clone(),
                });
        }

        Ok(SelectedGraphGroups {
            source_process_id: source.process_id,
            source_process_name: source.process_name.clone(),
            source_integrand_name: source.integrand_name.clone(),
            process_id: source.process_id,
            process_name: source.process_name,
            integrand_name: source.integrand_name,
            report,
            copied_to_output: false,
            replaced_existing_target: false,
            removed_target_artifacts: false,
            discarded_generated_integrand,
            removed_generated_artifacts: false,
            removed_generation_summary: false,
        })
    }

    fn select_integrand_graph_groups_to_output(
        &mut self,
        source: &SelectionSource,
        plan: &GraphGroupSelectionPlan,
        report: GraphGroupSelectionReport,
        target: &GraphGroupSelectionTarget,
        read_only_state: bool,
    ) -> Result<SelectedGraphGroups> {
        let output_process_name = target
            .output_process_name
            .as_deref()
            .unwrap_or(&source.process_name);
        let output_integrand_name = target
            .output_integrand_name
            .as_deref()
            .unwrap_or(&source.integrand_name);

        validate_output_name(output_process_name, "--output_process")?;
        validate_output_name(output_integrand_name, "--output_integrand")?;

        if output_process_name == source.process_name
            && output_integrand_name == source.integrand_name
        {
            return Err(eyre!(
                "Copy-mode select target '{} / {}' is the selected source integrand. Omit --output_process/--output_integrand for in-place selection or choose a different output target.",
                output_process_name,
                output_integrand_name
            ));
        }

        let target_process_id = self
            .process_list
            .processes
            .iter()
            .position(|process| process.definition.folder_name == output_process_name);
        let replace_existing_process = target.output_process_name.is_some()
            && target.clear_existing_processes
            && target_process_id.is_some_and(|process_id| process_id != source.process_id);

        let mut payload =
            self.cloned_integrand_payload(source.process_id, &source.integrand_name)?;
        payload.rename(output_integrand_name);
        payload.apply_graph_group_selection(plan)?;

        let insertion = self.insert_integrand_copy(
            source.process_id,
            &source.integrand_name,
            output_process_name,
            output_integrand_name,
            payload,
            target.clear_existing_processes,
            replace_existing_process,
            read_only_state,
        )?;
        self.copy_generation_summary(
            source.process_id,
            &source.integrand_name,
            insertion.process_id,
            &insertion.integrand_name,
        );

        Ok(SelectedGraphGroups {
            source_process_id: source.process_id,
            source_process_name: source.process_name.clone(),
            source_integrand_name: source.integrand_name.clone(),
            process_id: insertion.process_id,
            process_name: insertion.process_name,
            integrand_name: insertion.integrand_name,
            report,
            copied_to_output: true,
            replaced_existing_target: insertion.replaced_existing_target,
            removed_target_artifacts: insertion.removed_target_artifacts,
            discarded_generated_integrand: false,
            removed_generated_artifacts: false,
            removed_generation_summary: false,
        })
    }

    fn cloned_integrand_payload(
        &self,
        source_process_id: usize,
        source_integrand_name: &str,
    ) -> Result<IntegrandCopyPayload> {
        let source_process = &self.process_list.processes[source_process_id];
        match &source_process.collection {
            ProcessCollection::Amplitudes(amplitudes) => amplitudes
                .get(source_integrand_name)
                .cloned()
                .map(IntegrandCopyPayload::Amplitude)
                .ok_or_else(|| eyre!("Missing source amplitude '{}'", source_integrand_name)),
            ProcessCollection::CrossSections(cross_sections) => cross_sections
                .get(source_integrand_name)
                .cloned()
                .map(IntegrandCopyPayload::CrossSection)
                .ok_or_else(|| eyre!("Missing source cross section '{}'", source_integrand_name)),
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn insert_integrand_copy(
        &mut self,
        source_process_id: usize,
        source_integrand_name: &str,
        output_process_name: &str,
        output_integrand_name: &str,
        payload: IntegrandCopyPayload,
        clear_existing_processes: bool,
        replace_existing_process: bool,
        read_only_state: bool,
    ) -> Result<IntegrandCopyInsertion> {
        if let Some(destination_process_id) = self
            .process_list
            .processes
            .iter()
            .position(|process| process.definition.folder_name == output_process_name)
        {
            if replace_existing_process {
                if read_only_state {
                    return Err(eyre!(
                        "Cannot overwrite output process '{}' because this session was started with --read-only-state.",
                        output_process_name
                    ));
                }
                self.remove_generation_summaries_for_process_without_shifting(
                    destination_process_id,
                );
                let process = self.single_integrand_process(
                    source_process_id,
                    destination_process_id,
                    output_process_name,
                    payload,
                );
                self.process_list.processes[destination_process_id] = process;
                return Ok(IntegrandCopyInsertion {
                    process_id: destination_process_id,
                    process_name: output_process_name.to_string(),
                    integrand_name: output_integrand_name.to_string(),
                    replaced_existing_target: true,
                    removed_target_artifacts: false,
                });
            }

            // A process decides from its own generation history whether its
            // generated integrands depend on model values when their summary
            // is missing, so a value-dependent integrand may not join a
            // process whose history records value-independent generation.
            let destination = &self.process_list.processes[destination_process_id];
            if payload.is_generated()
                && self.integrand_depends_on_model_values(source_process_id, source_integrand_name)
                && destination
                    .settings_history
                    .as_ref()
                    .is_some_and(|history| {
                        !history
                            .generation
                            .threshold_subtraction
                            .check_esurface_at_generation
                    })
            {
                return Err(eyre!(
                    "Cannot copy integrand '{source_integrand_name}' into process \
                     '{output_process_name}': its generation decided on the generation-time model \
                     values (generation.threshold_subtraction.check_esurface_at_generation, or no \
                     recorded generation settings), but process '{output_process_name}' was \
                     generated without that setting, so the dependence would rest on the copy's \
                     optional generation summary alone; copy it into a new process or into a \
                     process generated with the same setting"
                ));
            }

            let target_exists = self.process_list.processes[destination_process_id]
                .collection
                .get_integrand_names()
                .contains(&output_integrand_name);
            if target_exists {
                if !clear_existing_processes {
                    return Err(eyre!(
                        "An integrand '{}' already exists in process '{}'",
                        output_integrand_name,
                        output_process_name
                    ));
                }
                if read_only_state {
                    return Err(eyre!(
                        "Cannot overwrite output integrand '{}' in process '{}' because this session was started with --read-only-state.",
                        output_integrand_name,
                        output_process_name
                    ));
                }
            }

            if !payload
                .is_compatible_with(&self.process_list.processes[destination_process_id].collection)
            {
                return Err(eyre!(
                    "Destination process '{}' exists but does not contain {}",
                    output_process_name,
                    payload.kind_name()
                ));
            }

            if target_exists {
                self.generation_summaries
                    .remove(&IntegrandGenerationSummaryKey {
                        process_id: destination_process_id,
                        integrand_name: output_integrand_name.to_string(),
                    });
            }

            payload.insert_into_process(
                &mut self.process_list.processes[destination_process_id],
                output_process_name,
            )?;
            Ok(IntegrandCopyInsertion {
                process_id: destination_process_id,
                process_name: output_process_name.to_string(),
                integrand_name: output_integrand_name.to_string(),
                replaced_existing_target: target_exists,
                removed_target_artifacts: false,
            })
        } else {
            let process_id = self.process_list.processes.len();
            let process = self.single_integrand_process(
                source_process_id,
                process_id,
                output_process_name,
                payload,
            );
            self.process_list.add_process(process);
            Ok(IntegrandCopyInsertion {
                process_id,
                process_name: output_process_name.to_string(),
                integrand_name: output_integrand_name.to_string(),
                replaced_existing_target: false,
                removed_target_artifacts: false,
            })
        }
    }

    fn single_integrand_process(
        &self,
        source_process_id: usize,
        process_id: usize,
        process_name: &str,
        payload: IntegrandCopyPayload,
    ) -> Process {
        let source_process = &self.process_list.processes[source_process_id];
        let mut definition = source_process.definition.clone();
        definition.folder_name = process_name.to_string();
        definition.process_id = process_id;
        Process {
            definition,
            settings_history: source_process.settings_history.clone(),
            collection: payload.into_collection(),
        }
    }

    pub fn resolve_effective_model_parameter_card_for_settings(
        &self,
        settings: &RuntimeSettings,
    ) -> Result<InputParamCard<F<f64>>> {
        Self::effective_model_parameter_card(&self.model, &self.model_parameters, settings)
    }

    /// The card that `settings` resolve to: `card` with the settings' model
    /// overlay applied, validated against `model`.
    fn effective_model_parameter_card(
        model: &Model,
        card: &InputParamCard<F<f64>>,
        settings: &RuntimeSettings,
    ) -> Result<InputParamCard<F<f64>>> {
        let shared_card = card;
        let mut card = shared_card.clone();

        for (parameter_name, value) in &settings.model.external_parameters {
            let parameter_type =
                Self::resolve_overridable_model_parameter_type(model, shared_card, parameter_name)?;
            let value = Complex::new(value.0, value.1);
            validate_model_parameter_type(parameter_name, parameter_type, &value)?;

            let parameter = card
                .get_mut(&UFOSymbol::from(parameter_name.as_str()))
                .ok_or_else(|| {
                    eyre!(
                        "Model parameter '{parameter_name}' is missing from the shared top-level model_parameters.json"
                    )
                })?;
            *parameter = value;
        }

        Ok(card)
    }

    pub fn resolve_serializable_model_parameter_card_for_settings(
        &self,
        settings: &RuntimeSettings,
    ) -> Result<SerializableInputParamCard<F<f64>>> {
        Ok(self
            .resolve_effective_model_parameter_card_for_settings(settings)?
            .to_serializable())
    }

    pub fn resolve_effective_model_parameter_card_for_integrand(
        &self,
        process_id: usize,
        integrand_name: &str,
    ) -> Result<SerializableInputParamCard<F<f64>>> {
        let resolved = self
            .process_list
            .get_integrand(process_id, integrand_name)?;
        match resolved.get_settings() {
            Some(settings) => self.resolve_serializable_model_parameter_card_for_settings(settings),
            None => Ok(self.model_parameters.to_serializable()),
        }
    }

    pub fn resolve_model_for_settings(&self, settings: &RuntimeSettings) -> Result<Model> {
        Self::effective_model(&self.model, &self.model_parameters, settings)
    }

    /// The model an integrand with `settings` evaluates with: `model` with
    /// `card` and the settings' model overlay applied.
    fn effective_model(
        model: &Model,
        card: &InputParamCard<F<f64>>,
        settings: &RuntimeSettings,
    ) -> Result<Model> {
        let card = Self::effective_model_parameter_card(model, card, settings)?;
        let mut model = model.clone();
        model.apply_param_card(&card)?;
        Ok(model)
    }

    pub fn resolve_model_for_integrand(
        &self,
        process_id: usize,
        integrand_name: &str,
    ) -> Result<Model> {
        let resolved = self
            .process_list
            .get_integrand(process_id, integrand_name)?;
        match resolved.get_settings() {
            Some(settings) => self.resolve_model_for_settings(settings),
            None => Ok(self.model.clone()),
        }
    }

    pub fn generate_integrands(
        &mut self,
        global_settings: &GlobalSettings,
        runtime_default: LockedRuntimeSettings,
    ) -> Result<GenerationReports> {
        self.ensure_generation_consumes_the_effective_model(global_settings, runtime_default)?;
        self.run_generation_with_monitor(global_settings, move |state, generation_pool| {
            let mut reports = state.process_list.preprocess(
                &state.model,
                global_settings,
                &runtime_default,
                generation_pool,
            )?;
            merge_generated_graph_reports(
                &mut reports,
                state.process_list.generate_integrands(
                    &state.model,
                    global_settings,
                    runtime_default,
                    generation_pool,
                )?,
            );
            Ok(reports)
        })
    }

    fn attach_process_id_to_named_reports(
        process_id: usize,
        reports: Vec<NamedGraphGenerationReport>,
    ) -> Vec<GeneratedGraphReport> {
        reports
            .into_iter()
            .map(|report| GeneratedGraphReport {
                process_id,
                integrand_name: report.integrand_name,
                graph_name: report.graph_name,
                stats: report.stats,
            })
            .collect()
    }

    pub fn generate_integrand(
        &mut self,
        global_settings: &GlobalSettings,
        runtime_default: LockedRuntimeSettings,
        process_id: usize,
        integrand_name: Option<String>,
    ) -> Result<GenerationReports> {
        self.ensure_generation_consumes_the_effective_model(global_settings, runtime_default)?;
        self.run_generation_with_monitor(global_settings, move |state, generation_pool| {
            let p = &mut state.process_list.processes[process_id];
            global_settings
                .generation
                .validate_for_process(p.definition.request.kind())?;
            global_settings
                .generation
                .validate_for_grouping(&p.definition.grouping)?;
            let process_name = p.definition.folder_name.clone();
            if let Some(name) = &integrand_name {
                let _ = p.get_integrand(name)?;
                // A process has one shared generation history. Do not relabel
                // a generated sibling with settings which only this target uses.
                for other in p.get_integrand_names() {
                    if other != name.as_str()
                        && p.get_integrand(other)?.integrand.is_some()
                        && p.settings_history.as_ref().is_none_or(|history| {
                            history.generation != global_settings.generation
                        })
                    {
                        return Err(eyre!(
                            "Cannot generate only integrand '{}' in process '{}' with absent or different shared generation settings while sibling '{}' is already generated; regenerate the whole process without --integrand-name",
                            name, process_name, other
                        ));
                    }
                }
                let mut reports = Vec::new();
                match &mut p.collection {
                    ProcessCollection::Amplitudes(a) => {
                        if let Some(a) = a.get_mut(name) {
                            begin_phase(
                                GenerationProgressPhase::GraphPreprocessing,
                                GenerationProcessKind::Amplitude,
                                &process_name,
                                &a.name,
                                a.graphs.len(),
                                None,
                            );
                            merge_generated_graph_reports(
                                &mut reports,
                                Self::attach_process_id_to_named_reports(
                                    process_id,
                                    a.preprocess(
                                        &state.model,
                                        &global_settings.generation,
                                        &runtime_default,
                                        generation_pool,
                                    )?,
                                ),
                            );
                            merge_generated_graph_reports(
                                &mut reports,
                                Self::attach_process_id_to_named_reports(
                                    process_id,
                                    a.build_integrand(
                                        &state.model,
                                        &process_name,
                                        global_settings,
                                        runtime_default,
                                        generation_pool,
                                    )?,
                                ),
                            );
                        } else {
                            return Err(eyre!(
                                "No amplitude named '{}' in process id {}",
                                name,
                                process_id
                            ));
                        }
                    }
                    ProcessCollection::CrossSections(cs) => {
                        if let Some(cs) = cs.get_mut(name) {
                            merge_generated_graph_reports(
                                &mut reports,
                                Self::attach_process_id_to_named_reports(
                                    process_id,
                                    cs.preprocess(
                                        &state.model,
                                        &p.definition,
                                        &global_settings.generation,
                                        runtime_default,
                                        generation_pool,
                                    )?,
                                ),
                            );
                            merge_generated_graph_reports(
                                &mut reports,
                                Self::attach_process_id_to_named_reports(
                                    process_id,
                                    cs.build_integrand(
                                        &state.model,
                                        &p.definition,
                                        global_settings,
                                        runtime_default,
                                        generation_pool,
                                    )?,
                                ),
                            );
                        } else {
                            return Err(eyre!(
                                "No cross section named '{}' in process id {}",
                                name,
                                process_id
                            ));
                        }
                    }
                }
                // Named generation bypasses Process::preprocess, which normally
                // records the settings required by persistent source exports.
                p.settings_history = Some(global_settings.clone());
                Ok(reports)
            } else {
                let mut reports = p.preprocess(
                    &state.model,
                    global_settings,
                    &runtime_default,
                    generation_pool,
                )?;
                merge_generated_graph_reports(
                    &mut reports,
                    p.generate_integrands(
                        &state.model,
                        global_settings,
                        runtime_default,
                        generation_pool,
                    )?,
                );
                Ok(reports)
            }
        })
    }

    fn run_generation_with_monitor<F>(
        &mut self,
        global_settings: &GlobalSettings,
        generation: F,
    ) -> Result<GenerationReports>
    where
        F: FnOnce(&mut Self, &rayon::ThreadPool) -> Result<Vec<GeneratedGraphReport>>,
    {
        let generation_pool = rayon::ThreadPoolBuilder::new()
            .num_threads(global_settings.n_cores.generate)
            .stack_size(GENERATION_THREAD_STACK_SIZE_BYTES)
            .build()?;
        let generation_cores = generation_pool.current_num_threads();
        clear_interrupt_request();
        let mut monitor = GenerationMonitor::start()?;
        let stderr_is_terminal = io::stderr().is_terminal();
        let progress_mode = if generation_cores == 1 && stderr_is_terminal {
            GenerationProgressMode::Detailed
        } else {
            GenerationProgressMode::Aggregate
        };
        let _progress_mode_guard = GenerationProgressModeGuard::set(progress_mode);
        let _progress_observer_guard = if generation_cores > 1 && stderr_is_terminal {
            let reporter = AggregateGenerationProgressReporter::new(
                monitor.current_ram_bytes(),
                monitor.peak_ram_bytes(),
                generation_cores as u64,
            );
            Some(GenerationProgressObserverGuard::set(reporter))
        } else {
            None
        };
        let generation_result = generation(self, &generation_pool);
        let peak_ram_bytes = monitor.finish();
        clear_interrupt_request();

        let reports = GenerationReports {
            reports: generation_result
                .inspect_err(|_| self.refresh_dependent_generation_points())?,
            resources: GenerationResourceSummary {
                peak_ram_bytes,
                generation_cores,
            },
        };
        // Every generation records its integrands' summaries with their
        // generation points, whichever entry point requested it.
        self.record_generation_summary(&reports.reports, reports.resources);
        Ok(reports)
    }

    pub fn compile_integrands(
        &mut self,
        folder: impl AsRef<Path>,
        override_existing: bool,
        global_settings: &GlobalSettings,
        process_id: Option<usize>,
        integrand_name: Option<String>,
    ) -> Result<Vec<GeneratedGraphReport>> {
        let folder = folder.as_ref();
        StateWriteGuard::validate_paths(folder)?;
        fs::create_dir_all(folder)?;
        let folder = folder.canonicalize()?;
        let compile_pool = rayon::ThreadPoolBuilder::new()
            .num_threads(global_settings.n_cores.compile)
            .build()?;
        let publication = StateWriteGuard::begin_if_published(&folder)?;
        let reports = self.process_list.compile(
            &folder,
            override_existing,
            process_id,
            integrand_name,
            &compile_pool,
        );
        publication.invalidate()?;
        reports
    }

    pub fn generation_summary(
        &self,
        process_id: usize,
        integrand_name: &str,
    ) -> Option<&IntegrandGenerationSummary> {
        self.generation_summaries
            .get(&IntegrandGenerationSummaryKey {
                process_id,
                integrand_name: integrand_name.to_string(),
            })
    }

    pub fn record_generation_summary(
        &mut self,
        reports: &[GeneratedGraphReport],
        resources: GenerationResourceSummary,
    ) {
        let mut reports_by_integrand: BTreeMap<
            IntegrandGenerationSummaryKey,
            Vec<GeneratedGraphReport>,
        > = BTreeMap::new();

        for report in reports {
            let Some(process) = self.process_list.processes.get(report.process_id) else {
                continue;
            };
            if !process
                .collection
                .get_integrand_names()
                .contains(&report.integrand_name.as_str())
            {
                continue;
            }

            reports_by_integrand
                .entry(IntegrandGenerationSummaryKey {
                    process_id: report.process_id,
                    integrand_name: report.integrand_name.clone(),
                })
                .or_default()
                .push(report.clone());
        }

        for (key, reports) in reports_by_integrand {
            let generation_point = self.current_generation_point(&key);
            self.generation_summaries.insert(
                key,
                IntegrandGenerationSummary {
                    peak_ram_bytes: resources.peak_ram_bytes,
                    reports,
                    generation_point,
                },
            );
        }
    }

    /// Keep generation points sound after a generation that returned an error.
    ///
    /// A generation that fails part-way may already have installed some
    /// integrands and updated their process' generation settings, while their
    /// summaries still describe the previous build, or no build. Every
    /// generated integrand of a process that is now value-dependent is
    /// recorded at its current point, also when it has no summary yet. Without
    /// that record, a later failed preprocessing could overwrite the process'
    /// settings and drop the fallback guard while the payload stays installed.
    /// An integrand installed by this generation gets the point it was built
    /// at; an earlier payload is held at its own values, which can only refuse
    /// more. Integrands of processes that are not value-dependent keep their
    /// records; a dependent one among them can only refuse more. The previous
    /// statistics of a summary are kept; a new summary has none.
    fn refresh_dependent_generation_points(&mut self) {
        for (process_id, process) in self.process_list.processes.iter().enumerate() {
            if !process.generation_depends_on_model_values() {
                continue;
            }
            for integrand_name in process.get_integrand_names() {
                let key = IntegrandGenerationSummaryKey {
                    process_id,
                    integrand_name: integrand_name.to_owned(),
                };
                if let Some(point) = self.current_generation_point(&key) {
                    self.generation_summaries
                        .entry(key)
                        .or_insert_with(|| IntegrandGenerationSummary {
                            peak_ram_bytes: 0,
                            reports: Vec::new(),
                            generation_point: None,
                        })
                        .generation_point = Some(point);
                }
            }
        }
    }

    /// The point a just-generated integrand was generated at: its effective
    /// input parameters and stored kinematics, and whether its process'
    /// generation decided on them. Value-dependent generation is refused
    /// unless the effective model equals the model it consumes (see
    /// [`Self::ensure_generation_consumes_the_effective_model`]), so these are
    /// exactly the values its decisions used.
    fn current_generation_point(
        &self,
        key: &IntegrandGenerationSummaryKey,
    ) -> Option<GenerationPoint> {
        let integrand = self
            .process_list
            .get_integrand(key.process_id, &key.integrand_name)
            .ok()?
            .require_generated()
            .ok()?;
        let settings = integrand.get_settings();
        let effective =
            Self::effective_model(&self.model, &self.model_parameters, settings).ok()?;
        let depends =
            self.process_list.processes[key.process_id].generation_depends_on_model_values();
        GenerationPoint::new(&effective, settings, depends).ok()
    }

    /// Refuse value-dependent generation whose integrands would evaluate with
    /// other model values than the ones generation consumes. Generation
    /// consumes the session model itself, while the generated integrands
    /// evaluate with the session card and the runtime defaults' model overlay
    /// applied; with `check_esurface_at_generation` threshold decisions would
    /// then be made at values the integrand never uses. Without the check,
    /// generation is unchanged.
    fn ensure_generation_consumes_the_effective_model(
        &self,
        global_settings: &GlobalSettings,
        runtime_default: LockedRuntimeSettings,
    ) -> Result<()> {
        if !global_settings
            .generation
            .threshold_subtraction
            .check_esurface_at_generation
        {
            return Ok(());
        }
        let settings = RuntimeSettings::from(runtime_default);
        let effective = Self::effective_model(&self.model, &self.model_parameters, &settings)?;
        let consumed = GenerationPoint::new(&self.model, &settings, true)?;
        let evaluated = GenerationPoint::new(&effective, &settings, true)?;
        match consumed.difference(&evaluated) {
            None => Ok(()),
            Some(difference) => Err(eyre!(
                "generation.threshold_subtraction.check_esurface_at_generation decides which \
                 threshold counterterms exist with the session model, but {difference} differs \
                 in the model the generated integrands would evaluate with (the session card \
                 with the runtime model overlay applied); clear the runtime model overlay or \
                 apply the card with `set model`, then generate"
            )),
        }
    }

    /// The recorded generation point of a generated integrand, if any.
    fn recorded_generation_point(
        &self,
        process_id: usize,
        integrand_name: &str,
    ) -> Option<&GenerationPoint> {
        self.generation_summary(process_id, integrand_name)
            .and_then(|summary| summary.generation_point.as_ref())
    }

    /// Whether a generated integrand must stay at its generation point: as
    /// recorded with its point, or, without a record, conservatively from
    /// its process (see [`Process::generation_depends_on_model_values`]).
    fn integrand_depends_on_model_values(&self, process_id: usize, integrand_name: &str) -> bool {
        self.recorded_generation_point(process_id, integrand_name)
            .map_or_else(
                || self.process_list.processes[process_id].generation_depends_on_model_values(),
                |point| point.depends_on_model_values,
            )
    }

    /// Refuse a model, card or settings change that moves a value-dependent
    /// generated integrand (see [`GenerationPoint::depends_on_model_values`])
    /// away from the point it was generated at. `model`, `card` and `settings`
    /// are the candidate session model, session card and integrand settings;
    /// the integrand resolves its overlay against them as every evaluation
    /// does, and its complete effective input parameters and kinematics
    /// must equal the recorded ones exactly.
    ///
    /// Without a record (an integrand copied without its summary), the
    /// reference is the current point, so any change is refused. Loading a
    /// state refuses such integrands outright, since the loaded values cannot
    /// be verified.
    pub fn ensure_generation_point_kept(
        &self,
        process_id: usize,
        integrand_name: &str,
        model: &Model,
        card: &InputParamCard<F<f64>>,
        settings: &RuntimeSettings,
    ) -> Result<()> {
        if !self.integrand_depends_on_model_values(process_id, integrand_name) {
            return Ok(());
        }
        self.ensure_effective_point_kept(
            process_id,
            integrand_name,
            &Self::effective_model(model, card, settings)?,
            settings,
        )
    }

    /// [`Self::ensure_generation_point_kept`] for an already resolved
    /// effective model of the integrand.
    fn ensure_effective_point_kept(
        &self,
        process_id: usize,
        integrand_name: &str,
        effective_model: &Model,
        settings: &RuntimeSettings,
    ) -> Result<()> {
        if !self.integrand_depends_on_model_values(process_id, integrand_name) {
            return Ok(());
        }
        let candidate = GenerationPoint::new(effective_model, settings, true)?;
        let reference = match self.recorded_generation_point(process_id, integrand_name) {
            Some(point) => point.clone(),
            None => {
                let current = self
                    .process_list
                    .get_integrand(process_id, integrand_name)?
                    .require_generated()?
                    .get_settings();
                GenerationPoint::new(&self.resolve_model_for_settings(current)?, current, true)?
            }
        };
        let Some(difference) = reference.difference(&candidate) else {
            return Ok(());
        };
        let folder = &self.process_list.processes[process_id]
            .definition
            .folder_name;
        Err(eyre!(
            "integrand '{integrand_name}' of process '{folder}' was generated with the model values \
             and kinematics deciding which threshold counterterms exist \
             (generation.threshold_subtraction.check_esurface_at_generation, or no recorded \
             generation settings), and {difference} would differ from that generation point; \
             remove it with `remove processes -p name:{folder}` and regenerate it at the new point"
        ))
    }

    /// Check a loaded state: every value-dependent generated integrand must
    /// have a recorded generation point, and its current settings with the
    /// session model and card must be exactly at that point. Without a record
    /// the state cannot be verified as unchanged, so it is refused.
    pub(crate) fn ensure_generation_points_kept(&self) -> Result<()> {
        for (process_id, process) in self.process_list.processes.iter().enumerate() {
            for name in process.collection.get_integrand_names() {
                self.ensure_generation_point_kept_for_integrand(process_id, name)?;
            }
        }
        Ok(())
    }

    pub(crate) fn ensure_generation_point_kept_for_integrand(
        &self,
        process_id: usize,
        name: &str,
    ) -> Result<()> {
        let resolved = self.process_list.get_integrand(process_id, name)?;
        let process = &self.process_list.processes[process_id];
        let folder = &process.definition.folder_name;
        if let Some(settings) = resolved.get_settings() {
            if self.recorded_generation_point(process_id, name).is_none()
                && process.generation_depends_on_model_values()
            {
                return Err(eyre!(
                    "integrand '{name}' of process '{folder}' was generated with model \
                     values and kinematics deciding which threshold counterterms exist, \
                     but its generation point was not recorded, so the loaded model \
                     values and kinematics cannot be verified as unchanged; regenerate \
                     it, loading the other processes with `--processes` if needed"
                ));
            }
            self.ensure_generation_point_kept(
                process_id,
                name,
                &self.model,
                &self.model_parameters,
                settings,
            )?;
        }
        Ok(())
    }

    fn remove_generation_summaries_for_process(&mut self, process_id: usize) {
        let mut updated = BTreeMap::new();
        for (mut key, mut summary) in std::mem::take(&mut self.generation_summaries) {
            if key.process_id == process_id {
                continue;
            }
            if key.process_id > process_id {
                key.process_id -= 1;
                for report in &mut summary.reports {
                    if report.process_id > process_id {
                        report.process_id -= 1;
                    }
                }
            }
            updated.insert(key, summary);
        }
        self.generation_summaries = updated;
    }

    fn remove_generation_summaries_for_process_without_shifting(&mut self, process_id: usize) {
        self.generation_summaries
            .retain(|key, _| key.process_id != process_id);
    }

    pub fn export_dots(
        &mut self,
        path: impl AsRef<Path>,
        settings: &DotExportSettings,
    ) -> Result<()> {
        self.process_list.export_dot(path, settings)?;
        Ok(())
    }

    pub fn import_graphs(
        &mut self,
        mut graphs: Vec<Graph>,
        options: GraphImportOptions,
    ) -> Result<()> {
        // Everything below indexes the graphs' typed identifiers against
        // `self.model`; bind them to the shared session model first.
        let model = self.shared_graph_model();
        for graph in &graphs {
            graph.ensure_bound_to(&model).wrap_err_with(|| {
                format!(
                    "Cannot import graph '{}' into a state using model '{}'; import the model \
                     the graph was built with first",
                    graph.name,
                    model.name()
                )
            })?;
        }
        for graph in &mut graphs {
            graph.rebind_model(&model);
        }
        let GraphImportOptions {
            process_name,
            process_id,
            process_definition,
            integrand_name,
            overwrite,
            append,
        } = options;
        let generation_type = Self::infer_graph_list_generation_type(&graphs)?;
        if let Some(definition) = &process_definition {
            if definition.request.kind() != generation_type {
                return Err(eyre!(
                    "--process-spec describes a {} process, but the imported graph list is {}",
                    definition.request.kind(),
                    generation_type
                ));
            }
        }

        let integrand_base_name = integrand_name.clone().unwrap_or("default".to_string());
        let process = if let Some(proc_id) = process_id {
            if proc_id >= self.process_list.processes.len() {
                return Err(eyre!(
                    "Process ID {} invalid, only {} processes available",
                    proc_id,
                    self.process_list.processes.len()
                ));
            }
            Some(&mut self.process_list.processes[proc_id])
        } else {
            let p_name = match process_name {
                Some(n) => n,
                None => {
                    return Err(eyre!(
                        "Either process ID or process name must be provided when importing graphs"
                    ));
                }
            };
            if let Some(existing_proc) = self
                .process_list
                .processes
                .iter_mut()
                .find(|p| p.definition.folder_name == p_name)
            {
                Some(existing_proc)
            } else {
                let mut process_definition = match process_definition.clone() {
                    Some(definition) => definition,
                    None => {
                        ProcessDefinition::from_graph_list(&graphs, generation_type, &self.model)?
                    }
                };
                process_definition.process_id = self.process_list.processes.len();
                let process = Process::from_graph_list(
                    p_name,
                    integrand_base_name.clone(),
                    // TODO: avoid clone here
                    graphs.clone(),
                    generation_type,
                    Some(process_definition),
                    None,
                    &self.model,
                )?;

                self.process_list.add_process(process);
                None
            }
        };
        if let Some(p) = process {
            if let Some(mut imported_definition) = process_definition {
                imported_definition.folder_name = p.definition.folder_name.clone();
                imported_definition.process_id = p.definition.process_id;
                if imported_definition != p.definition {
                    return Err(eyre!(
                        "--process-spec does not match existing process '{}'. Import the graphs into a new process or use the same process specification that created this process.",
                        p.definition.folder_name
                    ));
                }
            }

            let existing_names = p.get_integrand_names();
            let integrand_name = if existing_names.contains(&integrand_base_name.as_str()) {
                if append {
                    let mut integrand_i = 0;
                    while existing_names
                        .iter()
                        .any(|ce| *ce == format!("{}_{}", integrand_base_name, integrand_i))
                    {
                        integrand_i += 1;
                    }
                    format!("{}_{}", integrand_base_name, integrand_i)
                } else if overwrite {
                    p.collection.remove_integrand(&integrand_base_name)?;
                    integrand_base_name.clone()
                } else {
                    return Err(eyre!(
                        "Integrand name '{}' already exists in process '{}', use either --overwrite or --append flag when loading graphs",
                        integrand_base_name,
                        p.definition.folder_name
                    ));
                }
            } else {
                integrand_base_name.clone()
            };

            match generation_type {
                GenerationType::Amplitude => p
                    .collection
                    .add_amplitude(Amplitude::from_graph_list(integrand_name.clone(), graphs)?),
                GenerationType::CrossSection => {
                    p.collection
                        .add_cross_section(CrossSection::from_graph_list(
                            integrand_name.clone(),
                            graphs,
                        )?)
                }
            }
        }

        Ok(())
    }

    pub(crate) fn infer_graph_list_generation_type(graphs: &[Graph]) -> Result<GenerationType> {
        if graphs.iter().all(|g| g.initial_state_cut.nedges(g) == 0) {
            Ok(GenerationType::Amplitude)
        } else if graphs.iter().all(|g| g.initial_state_cut.nedges(g) > 0) {
            Ok(GenerationType::CrossSection)
        } else {
            Err(eyre!(
                "Mix of amplitude and cross section graphs in the same file is not supported"
            ))
        }
    }

    pub fn new(log_dir: impl AsRef<Path>, log_file_name: Option<String>) -> Self {
        super::tracing::init_tracing(log_dir.as_ref().join("logs"), log_file_name);
        let _ = initialise();

        Self {
            model: Model::empty("ModelNotLoaded"),
            process_list: ProcessList::default(),
            model_parameters: InputParamCard::default(),
            generation_summaries: BTreeMap::new(),
        }
    }

    pub fn new_test() -> Self {
        init_test_tracing();

        Self {
            model: Model::empty("ModelNotLoaded"),
            process_list: ProcessList::default(),
            model_parameters: InputParamCard::default(),
            generation_summaries: BTreeMap::new(),
        }
    }

    pub fn new_bench() -> Self {
        init_bench_tracing();

        Self {
            model: Model::empty("ModelNotLoaded"),
            process_list: ProcessList::default(),
            model_parameters: InputParamCard::default(),
            generation_summaries: BTreeMap::new(),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RemovedProcess {
    pub process_id: usize,
    pub process_name: String,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RemovedIntegrand {
    pub process_id: usize,
    pub process_name: String,
    pub integrand_name: String,
    pub removed_empty_process: bool,
}

impl State {
    pub fn load(
        save_path: PathBuf,
        model_path: Option<PathBuf>,
        trace_logs_filename: Option<String>,
    ) -> Result<Self> {
        Self::load_with_selection(save_path, model_path, trace_logs_filename, None)
    }

    pub fn load_with_selection(
        save_path: PathBuf,
        model_path: Option<PathBuf>,
        trace_logs_filename: Option<String>,
        selection: Option<&ProcessLoadSelection>,
    ) -> Result<Self> {
        Self::load_selected_at_revision(save_path, model_path, trace_logs_filename, selection, None)
    }

    fn load_selected_at_revision(
        save_path: PathBuf,
        model_path: Option<PathBuf>,
        trace_logs_filename: Option<String>,
        selection: Option<&ProcessLoadSelection>,
        expected_revision: Option<&str>,
    ) -> Result<Self> {
        let revision_guard = StateReadGuard::acquire(&save_path)?;
        let save_path = revision_guard.root();
        if let Some(expected_revision) = expected_revision {
            let reader = StateMetadataReader::read_under_lease(&revision_guard)?;
            if reader.metadata().revision != expected_revision {
                return Err(eyre!(
                    "Saved-state revision changed since metadata inspection"
                ));
            }
        }
        Model::with_parameter_display_transaction(|| {
            // let root_folder = root_folder.join("gammaloop_state");
            let manifest = load_state_manifest(save_path)?;
            validate_state_layout(&manifest, save_path)?;
            // Install GammaLoop's subscriber before importing Symbolica state. Symbolica warnings
            // initialize its fallback subscriber on first use, which would otherwise claim the global
            // tracing dispatch and escape ANSI styling in all subsequent GammaLoop output.
            let mut loaded_state = State::new(save_path, trace_logs_filename);
            debug!("Loading state manifest version {}", manifest.version);

            // Restore even symbols absent from the restricted model before parsing expressions
            // or importing the archive: Symbolica cannot attach callbacks to a plain symbol later.
            for name in &manifest.ufo_print_symbols {
                let _ = UFOSymbol::from(name);
            }
            for label in &manifest.linnet_subgraph_print_labels {
                let _ = SuBitGraph::symbol_from_label(label.clone());
            }

            // Load the model before importing Symbolica state so UFO symbols retain their custom print
            // callbacks; the import then remaps serialized symbol ids onto those definitions.
            let mut model = if let Some(model_path) = &model_path {
                info!("Loading model from {}", model_path.display());
                Model::from_path(model_path)?
            } else {
                let model_dir = save_path.join("model.json");
                info!(
                    "Loading model from default location: {}",
                    model_dir.display()
                );
                Model::from_path(model_dir)?
            };

            debug!("Loaded model: {}", model.name());

            let input_param_card = if save_path.join("model_parameters.json").exists() {
                let mut a = InputParamCard::from_file(save_path.join("model_parameters.json"))?;

                model.apply_param_card(&a).wrap_err_with(|| {
                    format!(
                        "Saved parameter card {} cannot be applied to the loaded model",
                        save_path.join("model_parameters.json").display()
                    )
                })?;
                a.retain(|name, _| !model.computes(name.namespaceless_string()));
                a
            } else {
                model.default_param_card()
            };

            let symbolica_state_path = save_path.join("symbolica_state.bin");
            let mut state_reader = BufReader::with_capacity(
                SYMBOLICA_STATE_IO_BUFFER_BYTES,
                File::open(&symbolica_state_path).with_context(|| {
                    format!(
                        "Trying to open Symbolica state file {}",
                        symbolica_state_path.display()
                    )
                })?,
            );
            let symbolica_state =
                SymbolicaState::import(&mut state_reader, None).with_context(|| {
                    format!(
                        "Trying to import Symbolica state file {}",
                        symbolica_state_path.display()
                    )
                })?;

            // Every decoded graph binds to this one shared model.
            let model = Arc::new(model);
            let context: GammaLoopContextContainer<'_> = GammaLoopContextContainer {
                state_map: &symbolica_state,
                model: &model,
            };

            let process_list = ProcessList::load_with_selection(save_path, context, selection)
                .context("Trying to load processList")?;

            loaded_state.process_list = process_list;
            loaded_state.model = Arc::unwrap_or_clone(model);
            loaded_state.model_parameters = input_param_card;
            loaded_state.generation_summaries =
                load_integrand_generation_summaries(save_path, &loaded_state.process_list)?;
            // A card edited on disk must not silently move value-dependent integrands.
            loaded_state
                .ensure_generation_points_kept()
                .wrap_err("State was not loaded: it no longer matches its generation point")?;
            Ok(loaded_state)
        })
    }

    pub fn activate_loaded_integrand_backends(
        &mut self,
        allow_symjit_fallback: bool,
    ) -> Result<()> {
        self.process_list
            .activate_loaded_integrand_backends(allow_symjit_fallback)
    }

    pub fn compile(
        &mut self,
        root_folder: &Path,
        override_compiled: bool,
        settings: &GlobalSettings,
    ) -> Result<()> {
        StateWriteGuard::validate_paths(root_folder)?;
        fs::create_dir_all(root_folder)?;
        let root_folder = root_folder.canonicalize()?;
        let compile_pool = rayon::ThreadPoolBuilder::new()
            .num_threads(settings.n_cores.compile)
            .build()?;
        let publication = StateWriteGuard::begin_if_published(&root_folder)?;
        let result =
            self.process_list
                .compile(&root_folder, override_compiled, None, None, &compile_pool);
        publication.invalidate()?;
        result.map(|_| ())
    }

    fn save_generation_summaries(&self, root_folder: &Path) -> Result<()> {
        for (process_id, process) in self.process_list.processes.iter().enumerate() {
            for integrand_name in process.collection.get_integrand_names() {
                let summary_path =
                    integrand_generation_summary_path(root_folder, process, integrand_name);
                let key = IntegrandGenerationSummaryKey {
                    process_id,
                    integrand_name: integrand_name.to_string(),
                };
                if let Some(summary) = self.generation_summaries.get(&key) {
                    if let Some(parent) = summary_path.parent() {
                        fs::create_dir_all(parent)?;
                    }
                    let raw_summary = serde_json::to_string_pretty(summary).with_context(|| {
                        format!(
                            "Trying to serialize integrand generation summary {}",
                            summary_path.display()
                        )
                    })?;
                    fs::write(&summary_path, raw_summary).with_context(|| {
                        format!(
                            "Trying to write integrand generation summary {}",
                            summary_path.display()
                        )
                    })?;
                } else if summary_path.exists() {
                    fs::remove_file(&summary_path).with_context(|| {
                        format!(
                            "Trying to remove stale integrand generation summary {}",
                            summary_path.display()
                        )
                    })?;
                }
            }
        }

        Ok(())
    }

    pub fn save(
        &mut self,
        root_folder: &Path,
        override_state_file: bool,
        strict: bool,
    ) -> Result<()> {
        self.save_with_publication(root_folder, override_state_file, strict, |_| Ok(()))
    }

    pub(crate) fn save_with_publication(
        &mut self,
        root_folder: &Path,
        override_state_file: bool,
        strict: bool,
        additional_files: impl FnOnce(&Path) -> Result<()>,
    ) -> Result<()> {
        self.ensure_graphs_match_model()?;

        // let root_folder = root_folder.join("gammaloop_state");

        // check if the export root exists, if not create it, if it does return error
        let mut selected_root_folder = PathBuf::from(root_folder);
        let mut user_input = String::new();
        StateWriteGuard::validate_paths(root_folder)?;
        if !root_folder.exists() {
            fs::create_dir_all(root_folder)?;
        } else {
            if strict {
                return Err(eyre!(
                    "Export root already exists, please choose a different path or remove the existing directory",
                ));
            }

            if !override_state_file {
                while selected_root_folder.exists() {
                    println!(
                        "Gammaloop export root {} already exists. Specify 'o' for overwriting, 'n' for not saving, or '<NEW_PATH>' to specify where to save current state to:",
                        selected_root_folder.display()
                    );
                    user_input.clear();
                    io::stdin()
                        .read_line(&mut user_input)
                        .expect("Could not read user-specified gammaloop state export destination");
                    //user_input = user_input.trim().into();
                    match user_input.trim() {
                        "o" => break,
                        "n" => {
                            return Ok(());
                        }
                        new_path => {
                            selected_root_folder = PathBuf::from(new_path);
                            continue;
                        }
                    }
                }
            }
        }

        StateWriteGuard::validate_paths(&selected_root_folder)?;
        fs::create_dir_all(&selected_root_folder)?;
        selected_root_folder = selected_root_folder.canonicalize()?;
        let mut publication = StateWriteGuard::acquire(&selected_root_folder)?;
        if selected_root_folder.join(STATE_MANIFEST_FILE).exists() {
            load_state_manifest(&selected_root_folder)?;
        }
        let metadata = StateMetadata::capture(self, CURRENT_STATE_MANIFEST_VERSION)?;
        publication.start_mutation()?;

        {
            let symbolica_state_path = selected_root_folder.join("symbolica_state.bin");
            let mut state_file = BufWriter::with_capacity(
                SYMBOLICA_STATE_IO_BUFFER_BYTES,
                File::create(&symbolica_state_path).with_context(|| {
                    format!(
                        "Trying to create Symbolica state file {}",
                        symbolica_state_path.display()
                    )
                })?,
            );
            // Late write errors such as a full disk may only surface in the flush.
            SymbolicaState::export(&mut state_file)
                .and_then(|()| state_file.flush())
                .with_context(|| {
                    format!(
                        "Trying to write Symbolica state file {}",
                        symbolica_state_path.display()
                    )
                })?;
        }
        self.process_list
            .save(&selected_root_folder, override_state_file)?;
        self.save_generation_summaries(&selected_root_folder)?;

        // let binary = bincode::encode_to_vec(&self.integrands, bincode::config::standard())?;
        // fs::write(root_folder.join("process_list.bin"), binary)?;?
        self.model
            .write_json(selected_root_folder.join("model.json"))?;
        self.model_parameters.to_file(
            selected_root_folder.join("model_parameters.json"),
            override_state_file,
        )?;
        save_state_manifest(&selected_root_folder)?;
        additional_files(&selected_root_folder)?;
        publication.publish(metadata)?;
        Ok(())
    }

    /// Load the same revision previously inspected through metadata, under a shared lease.
    /// Unlike metadata inspection, this imports symbolic state and decodes integrands.
    /// See [`StateMetadataReader`] for the inexpensive first stage.
    ///
    /// # Errors
    /// Rejects changed or incomplete revisions before loading any program.
    pub fn load_at_revision(
        save_path: PathBuf,
        expected_revision: &str,
        selection: Option<&ProcessLoadSelection>,
    ) -> Result<Self> {
        Self::load_selected_at_revision(save_path, None, None, selection, Some(expected_revision))
    }
}

#[cfg(test)]
mod tests {
    use crate::state_metadata::{DescribeRequest, MetadataError};
    use gammalooprs::settings::runtime::SamplingSettings;
    use serde_json::json;
    use std::fs;
    use std::process::Command;
    use symbolica::printer::RenderExt;

    use crate::commands::generate::ProcessArgs;
    use crate::commands::set::{KvPair, ModelSetValue};
    use crate::{OneShot, StateLoadOption, DEFAULT_RUNTIME_SETTINGS_FILENAME, LOG_TEST_MUTEX};
    use gammalooprs::graph::Graph;
    use gammalooprs::initialisation::test_initialise;
    use gammalooprs::integrands::process::{ActiveF64Backend, GaussianReferenceFunction};
    use gammalooprs::model::ModelGammaLoopExt;
    use gammalooprs::momentum::{Dep, ExternalMomenta, Helicity};
    use gammalooprs::processes::process::ProcessCollection;
    use gammalooprs::processes::{
        GenerationProcessKind, GenerationProgressObserver, GenerationProgressObserverGuard,
        GenerationProgressPhase, RaisedPropagatorScope, RaisedPropagatorSignature,
        SelectionPolarity,
    };
    use gammalooprs::request_interrupt;
    use gammalooprs::settings::global::{CompilationMode, FrozenCompilationMode};
    use gammalooprs::settings::runtime::kinematic::improvement::PhaseSpaceImprovementSettings;
    use gammalooprs::settings::runtime::kinematic::Externals;
    use gammalooprs::settings::{KinematicsSettings, RuntimeSettings};
    use gammalooprs::utils::load_generic_model;
    use gammalooprs::utils::serde_utils::ShowDefaultsGuard;
    use gammalooprs::utils::serde_utils::SHOWDEFAULTS;
    use serde_json::Value as JsonValue;
    use spenso::shadowing::symbolica_utils::SpensoPrintSettings;
    use symbolica::atom::{Atom, AtomCore, NamespacedSymbol, Symbol};
    use symbolica::numerical_integration::Sample;
    use symbolica::printer::RenderOptions;
    use tempfile::tempdir;

    use crate::commands::display::Display;
    use crate::commands::save::SaveState;
    use crate::commands::set::{ProcessSetArgs, Set, SetArgs};

    use super::*;

    const STATE_LOAD_ORDER_CHILD: &str = "GAMMALOOP_STATE_LOAD_ORDER_CHILD";
    const STATE_LOAD_ORDER_TEST: &str =
        "state::tests::state_load_preserves_ufo_symbols_and_model_values";

    #[cfg(target_os = "linux")]
    #[test]
    fn generation_ram_monitor_parses_resident_bytes() {
        assert_eq!(
            GenerationMonitor::parse_resident_memory_bytes(
                "Name:\tgammaloop\nVmSize:\t9999 kB\nVmRSS:\t 123 kB\nRssAnon:\t100 kB\n"
            ),
            Some(123 * 1024)
        );
        assert_eq!(
            GenerationMonitor::parse_resident_memory_bytes("VmRSS: 0 kB\n"),
            Some(0)
        );
        for status in [
            "VmSize: 123 kB\n",
            "VmRSS: invalid kB\n",
            "VmRSS: 123\n",
            "VmRSS: 123 MB\n",
            "VmRSS: 123 kB extra\n",
            "VmRSS: 18446744073709551615 kB\n",
        ] {
            assert_eq!(GenerationMonitor::parse_resident_memory_bytes(status), None);
        }
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn generation_ram_monitor_records_short_generation() {
        let mut monitor = GenerationMonitor::start().unwrap();
        let initial_memory = monitor.current_ram_bytes().load(Ordering::Relaxed);
        assert!(initial_memory > 0);
        let peak_memory = monitor.finish();
        assert!(peak_memory >= initial_memory);
        assert!(peak_memory >= monitor.current_ram_bytes().load(Ordering::Relaxed));
        assert!(monitor.stop_requested.load(Ordering::Relaxed));
        assert!(monitor.handle.is_none());
        assert_eq!(monitor.finish(), peak_memory);
    }

    #[test]
    fn generation_ram_monitor_wakes_on_finish() {
        let stop_requested = Arc::new(AtomicBool::new(false));
        let stop_for_thread = Arc::clone(&stop_requested);
        let (ready, ready_receiver) = std::sync::mpsc::channel();
        let handle = thread::spawn(move || {
            ready.send(()).unwrap();
            loop {
                thread::park();
                if stop_for_thread.load(Ordering::Relaxed) {
                    break;
                }
            }
        });
        let mut monitor = GenerationMonitor {
            peak_ram_bytes: Arc::new(AtomicU64::new(123)),
            current_ram_bytes: Arc::new(AtomicU64::new(123)),
            stop_requested,
            handle: Some(handle),
        };
        ready_receiver.recv().unwrap();
        assert_eq!(monitor.finish(), 123);
    }

    #[test]
    fn state_load_preserves_ufo_symbols_and_model_values() {
        if let Some(state_path) = std::env::var_os(STATE_LOAD_ORDER_CHILD) {
            for _ in 0..2 {
                let state = State::load(PathBuf::from(&state_path), None, None).unwrap();
                let ProcessCollection::Amplitudes(amplitudes) =
                    &state.process_list.processes[0].collection
                else {
                    panic!("expected an amplitude");
                };
                let mut params = amplitudes["default"].graphs[0].graph.param_builder.clone();
                let saved_values = params.values.clone();
                assert_eq!(saved_values.len(), 3);
                assert!(!params.pairs.model_parameters.params.is_empty());
                params.update_model_values(&state.model).unwrap();
                for (actual, expected) in params.values.iter().zip(&saved_values) {
                    for (actual, expected) in actual.iter().zip(expected) {
                        for (actual, expected) in
                            [(actual.re.0, expected.re.0), (actual.im.0, expected.im.0)]
                        {
                            assert!(
                                (actual - expected).abs() <= 1e-13 * expected.abs().max(1.0),
                                "model value changed after reload: {actual} != {expected}"
                            );
                        }
                    }
                }
                let mut model = state.model.clone();
                let mut card = model.default_param_card();
                card.insert("aS".into(), Complex::new_re(F(1.0)));
                model.apply_param_card(&card).unwrap();
                params.update_model_values(&model).unwrap();
                let coupling = model.get_coupling("GC_12");
                let position = params.pairs.model_parameters.value_range.start
                    + params
                        .pairs
                        .model_parameters
                        .params
                        .iter()
                        .position(|param| {
                            *param == Atom::from(UFOSymbol::from(coupling.name.as_str()))
                        })
                        .unwrap();
                for (value_index, values) in params.values.iter().enumerate() {
                    assert_eq!(
                        values[position * (value_index + 1)],
                        Complex::new(F(coupling.value.unwrap().re), F(coupling.value.unwrap().im))
                    );
                }
                for name in ["G", "orphan_ufo_printer"] {
                    let symbol = UFOSymbol::from(name);
                    assert!(symbol.0.get_print_function().is_some(), "{name}");
                    let rendered = Atom::from(symbol)
                        .render()
                        .with(&SpensoPrintSettings::typst_options())
                        .to_string();
                    assert_eq!(rendered, format!("\"{name}\""));
                }
                for label in ["Dd0E4", "1⦻2"] {
                    let symbol = symbolica::get_symbol!(&format!("linnet::S_{label}")).unwrap();
                    assert!(symbol.get_print_function().is_some(), "{label}");
                    assert_eq!(
                        Atom::var(symbol)
                            .render()
                            .with(&SpensoPrintSettings::typst_options())
                            .to_string(),
                        format!("#S(g,\"{label}\")")
                    );
                }
            }
            return;
        }

        let temp = tempdir().unwrap();
        let mut state = State::new(temp.path(), None);
        // Force a different registration order from the alphabetical manifest replay.
        let _ = UFOSymbol::from("GC_12");
        state.model = load_generic_model("sm");
        state.model_parameters = state.model.default_param_card();
        let mut graphs = Graph::from_dot(
            r#"digraph model_values {
                num=1; overall_factor=1; overall_factor_evaluated=1; projector=1;
                A [num=1];
                A:0 -> A:1 [particle="a", num=1, mass=0, id=0, lmb_id=0,
                    lmb_rep="K(0,a___)"];
            }"#,
            &state.model,
        )
        .unwrap();
        graphs[0].param_builder.initialize_duals(3);
        state
            .import_graphs(
                graphs,
                GraphImportOptions {
                    process_name: Some("model_values".into()),
                    process_id: None,
                    process_definition: None,
                    integrand_name: Some("default".into()),
                    overwrite: false,
                    append: false,
                },
            )
            .unwrap();
        // Reproduce a coupling removed by a restriction: it survives in Symbolica's
        // global registry but has no declaration in the saved model.
        let _ = UFOSymbol::from("orphan_ufo_printer");
        for label in ["Dd0E4", "1⦻2"] {
            let _ = SuBitGraph::symbol_from_label(label.to_owned());
        }
        state.save(temp.path(), true, false).unwrap();
        let manifest = load_state_manifest(temp.path()).unwrap();
        // The load guard accepts only the current constant; pin its value so a
        // layout bump must revisit this replay fixture.
        assert_eq!(manifest.version, 34);
        assert!(manifest
            .ufo_print_symbols
            .contains(&"orphan_ufo_printer".to_owned()));
        assert!(!fs::read_to_string(temp.path().join("model.json"))
            .unwrap()
            .contains("orphan_ufo_printer"));

        let output = Command::new(std::env::current_exe().unwrap())
            .arg(STATE_LOAD_ORDER_TEST)
            .arg("--exact")
            .arg("--nocapture")
            .env(STATE_LOAD_ORDER_CHILD, temp.path())
            .env_remove("GL_ALL_LOG_FILTER")
            .env("GL_DISPLAY_FILTER", "warn")
            .output()
            .unwrap();
        let transcript = format!(
            "stdout:\n{}\nstderr:\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr),
        );
        assert!(
            output.status.success(),
            "child failed: {}\n{transcript}",
            output.status
        );
        assert!(
            !transcript.contains("Imported symbol UFO::")
                && !transcript.contains("Imported symbol linnet::S_"),
            "{transcript}"
        );
    }

    #[test]
    fn saved_metadata_matches_generated_domain_without_loading_payloads() -> Result<()> {
        let _guard = LOG_TEST_MUTEX
            .lock()
            .expect("test log mutex must not be poisoned");
        let mut state = build_generated_scalar_bubble_state_with_external_backend();
        let folder = tempdir()?;
        state.save(folder.path(), true, false)?;
        let reader = StateMetadataReader::open(folder.path())?;
        reader.verify_integrity()?;
        for sampling in [
            json!({"graphs":"summed"}),
            json!({"graphs":"monte_carlo"}),
            json!({"graphs":"monte_carlo", "sampling_multichanneling":true, "sampling_channels":"monte_carlo"}),
            json!({"graphs":"monte_carlo", "coordinate_system":"hyperspherical_flat"}),
        ] {
            let description = reader.describe_integrand(&DescribeRequest {
                overrides: json!({"sampling":sampling}),
                ..Default::default()
            })?;
            let integrand = state.process_list.processes[0].get_integrand_mut("default")?;
            integrand.get_mut_settings().sampling = serde_json::from_value::<SamplingSettings>(
                description.effective_settings["sampling"].clone(),
            )?;
            for branch in description.domain.branches() {
                let mut discrete = Vec::new();
                if let Some(group) = branch.evaluation_group {
                    discrete.push(group.0);
                }
                if branch.orientation_count.is_some() {
                    discrete.push(0);
                }
                if branch.channel_count.is_some() {
                    discrete.push(0);
                }
                assert_eq!(
                    description.domain.dimension(&discrete)?,
                    integrand.expected_x_space_dimension(&discrete)?
                );
            }
        }
        let program = folder
            .path()
            .join(&reader.metadata().processes[0].integrands[0].program_file);
        fs::write(program, b"deliberately invalid program")?;
        assert!(reader
            .describe_integrand(&DescribeRequest::default())
            .is_ok());
        assert!(matches!(
            reader.verify_integrity(),
            Err(MetadataError::ArtifactChanged(_))
        ));
        let failure = state.save_with_publication(folder.path(), true, false, |root| {
            fs::write(root.join(DEFAULT_RUNTIME_SETTINGS_FILENAME), "[general]\n")?;
            Err(eyre!("injected failure after payload writes"))
        });
        assert!(failure.is_err());
        assert!(matches!(
            StateMetadataReader::open(folder.path()),
            Err(MetadataError::IncompleteSave)
        ));
        state.save_with_publication(folder.path(), true, false, |root| {
            fs::write(
                root.join(DEFAULT_RUNTIME_SETTINGS_FILENAME),
                "[general]\ngenerate_events = true\n",
            )?;
            Ok(())
        })?;
        let reader = StateMetadataReader::open(folder.path())?;
        let configuration_bytes = fs::read(folder.path().join(DEFAULT_RUNTIME_SETTINGS_FILENAME))?;
        assert_eq!(
            reader.metadata().artifacts[DEFAULT_RUNTIME_SETTINGS_FILENAME].content_id,
            blake3::hash(&configuration_bytes).to_hex().as_str()
        );
        assert!(
            State::load_at_revision(folder.path().to_path_buf(), "wrong-revision", None).is_err()
        );
        Ok(())
    }

    fn build_generated_scalar_bubble_state_with_external_backend() -> State {
        test_initialise().expect("test initialisation should succeed");
        let mut state = State::new_test();
        state.model = load_generic_model("scalars");
        state.model_parameters = state.model.default_param_card();

        let graph_path =
            crate::test_workspace_root().join("tests/resources/graphs/scalar_bubble.dot");
        let graphs = Graph::from_dot_path(&graph_path, &state.model)
            .expect("scalar bubble graph fixture should load");

        state
            .import_graphs(
                graphs,
                GraphImportOptions {
                    process_name: Some("scalar_bubble".to_string()),
                    process_id: None,
                    process_definition: None,
                    integrand_name: Some("default".to_string()),
                    overwrite: false,
                    append: false,
                },
            )
            .expect("graph import should succeed");

        let mut cli_settings = CLISettings::default();
        cli_settings.global.generation.evaluator.compile = true;
        cli_settings.global.generation.compile.compilation_mode = CompilationMode::Assembly;

        let runtime_defaults = RuntimeSettings::default();
        state
            .generate_integrands(&cli_settings.global, (&runtime_defaults).into())
            .expect("integrand generation should succeed");

        state
    }

    #[test]
    fn named_generation_records_common_settings_for_persistent_uv_exports() -> Result<()> {
        use gammalooprs::cff::expression::AllOrientations;
        use gammalooprs::cff::surface::GammaLoopSurfaceCache;
        use gammalooprs::uv::export::UVForestExportSettings;

        test_initialise()?;
        for (folder, source, model) in [
            (
                "amplitudes",
                include_str!("../../../tests/resources/graphs/scalar_bubble.dot"),
                load_generic_model("scalars"),
            ),
            (
                "cross_sections",
                include_str!(
                    "../../../tests/resources/graphs/mass_approach_scalar_self_energy.dot"
                ),
                Model::from_json(include_str!(
                    "../../../assets/models/json/scalars/scalars_2p_3p.json"
                ))?,
            ),
        ] {
            let temp = tempdir()?;
            let mut state = State::new_test();
            state.model = model;
            state.model_parameters = state.model.default_param_card();
            let mut graphs = Graph::from_dot(source, &state.model)?;
            graphs.truncate(1);
            let graph_name = graphs[0].name.clone();
            for name in ["first", "second"] {
                state.import_graphs(
                    graphs.clone(),
                    GraphImportOptions {
                        process_name: Some("named_export".into()),
                        process_id: None,
                        process_definition: None,
                        integrand_name: Some(name.into()),
                        overwrite: false,
                        append: false,
                    },
                )?;
            }
            let mut settings = GlobalSettings::default();
            settings.n_cores.generate = 1;
            assert!(!settings.generation.evaluator.compile);
            assert!(!settings.generation.evaluator.store_atom);
            assert!(settings.generation.uv.subtract_uv);
            assert!(settings.generation.uv.generate_integrated);
            assert!(settings.generation.uv.softct);
            assert!(settings.generation.threshold_subtraction.enable_thresholds);
            let runtime = RuntimeSettings::default();
            assert!(state.process_list.processes[0].settings_history.is_none());
            for name in ["first", "second"] {
                // The second named build must keep the already-generated sibling's
                // identical source settings, without regenerating the whole process.
                state.generate_integrand(&settings, (&runtime).into(), 0, Some(name.into()))?;
                assert_eq!(
                    state.process_list.processes[0].settings_history.as_ref(),
                    Some(&settings)
                );
                state.process_list.processes[0]
                    .get_integrand(name)?
                    .require_generated()?;
            }

            let source_expressions = |state: &State| {
                ["first", "second"].map(|name| {
                    let source = match &state.process_list.processes[0].collection {
                        ProcessCollection::Amplitudes(amplitudes) => {
                            &amplitudes[name].graphs[0].derived_data.representations
                                [&three_dimensional_reps::RepresentationMode::Cff]
                                .expression
                        }
                        ProcessCollection::CrossSections(cross_sections) => {
                            &cross_sections[name].supergraphs[0].derived_data.expressions
                                [&three_dimensional_reps::RepresentationMode::Cff]
                        }
                    };
                    source
                        .expression
                        .to_atom(AllOrientations)
                        .replace_multiple(source.expression.surfaces.get_all_replacements_gs(&[]))
                })
            };

            // This State boundary cannot safely overwrite a generated sibling's
            // provenance. Check both missing and conflicting process history.
            let mut changed = settings.clone();
            changed.generation.explicit_orientation_sum_only = true;
            for missing_history in [false, true] {
                if missing_history {
                    state.process_list.processes[0].settings_history = None;
                }
                let before = source_expressions(&state);
                let history_before = state.process_list.processes[0].settings_history.clone();
                let error = state
                    .generate_integrand(
                        if missing_history { &settings } else { &changed },
                        (&runtime).into(),
                        0,
                        Some("first".into()),
                    )
                    .unwrap_err();
                assert!(
                    error.to_string().contains("regenerate the whole process"),
                    "{error:?}"
                );
                assert!(
                    source_expressions(&state)
                        .into_iter()
                        .zip(before)
                        .all(|(actual, expected)| (actual - expected).expand().is_zero()),
                    "named-generation source expressions changed after rejected generation"
                );
                assert_eq!(
                    state.process_list.processes[0].settings_history,
                    history_before
                );
                for name in ["first", "second"] {
                    state.process_list.processes[0]
                        .get_integrand(name)?
                        .require_generated()?;
                }
                state.process_list.processes[0].settings_history = Some(settings.clone());
            }

            let source_before = source_expressions(&state);
            let mut exported_expression: Option<Atom> = None;
            for loaded in [false, true] {
                let process = &state.process_list.processes[0];
                assert_eq!(process.settings_history.as_ref(), Some(&settings));
                assert!(
                    source_expressions(&state)
                        .into_iter()
                        .zip(&source_before)
                        .all(|(actual, expected)| (actual - expected).expand().is_zero()),
                    "named-generation source expressions changed after persistence"
                );
                for computed in [false, true] {
                    let output = temp.path().join(format!("export-{loaded}-{computed}"));
                    state.process_list.export_uv_forests(
                        &state.model,
                        &output,
                        0,
                        "first",
                        &[0],
                        &UVForestExportSettings { computed },
                    )?;
                    let graph_dir = output
                        .join("processes")
                        .join(folder)
                        .join("named_export/first");
                    assert!(graph_dir.join(format!("{graph_name}.forest.dot")).is_file());
                    let nodes = graph_dir.join(format!("{graph_name}_nodes"));
                    if computed {
                        let mut exported_graph = false;
                        let mut expression = Atom::Zero;
                        for forest in fs::read_dir(&nodes)? {
                            for node in fs::read_dir(forest?.path())? {
                                let node = node?;
                                let dot = fs::read_to_string(node.path())?;
                                assert!(dot.contains("forest_residue_index"));
                                for graph in Graph::from_dot(&dot, &state.model)? {
                                    exported_graph = true;
                                    expression += graph.full_numerator_atom();
                                }
                            }
                        }
                        assert!(exported_graph, "computed export must contain a graph");
                        // Re-import the public export to compare its consumed function,
                        // including persisted source conventions, independently of node layout.
                        if let Some(expected) = &exported_expression {
                            assert!(
                                (&expression - expected).expand().is_zero(),
                                "computed UV export changed after persistence"
                            );
                        } else {
                            exported_expression = Some(expression);
                        }
                    } else {
                        assert!(!nodes.exists());
                    }
                }
                if !loaded {
                    let saved = temp.path().join("saved");
                    state.save(&saved, true, false)?;
                    let history_path = saved
                        .join("processes")
                        .join(folder)
                        .join("named_export/settings_history.toml");
                    let history: GlobalSettings =
                        toml::from_str(&fs::read_to_string(history_path)?)?;
                    assert_eq!(history, settings);
                    state = State::load(saved, None, None)?;
                }
            }
        }
        Ok(())
    }

    #[test]
    fn aggregate_generation_progress_tracks_counts_and_timings() {
        let current_ram_bytes = Arc::new(AtomicU64::new(256 * 1024 * 1024));
        let peak_ram_bytes = Arc::new(AtomicU64::new(512 * 1024 * 1024));
        let reporter =
            AggregateGenerationProgressReporter::new_hidden(current_ram_bytes, peak_ram_bytes);

        reporter.begin_phase(
            GenerationProgressPhase::GraphPreprocessing,
            GenerationProcessKind::CrossSection,
            "proc",
            "itg",
            2,
            None,
        );
        reporter.graph_started(GenerationProcessKind::CrossSection, "itg", "GL01", None);
        reporter.cuts_discovered("itg", "GL01", 4, 2);
        {
            let state = reporter
                .state
                .lock()
                .expect("aggregate generation progress state mutex is poisoned");
            assert_eq!(state.done_graphs, 0);
            assert_eq!(state.discovered_st_cuts, 4);
            assert_eq!(state.discovered_valid_cuts, 2);
            assert_eq!(
                AggregateGenerationProgressReporter::progress_units(&state),
                (0, 2)
            );
            assert_eq!(
                AggregateGenerationProgressReporter::graph_progress_counts(&state),
                (0, 1, 2)
            );
        }
        reporter.graph_finished(
            GenerationProcessKind::CrossSection,
            "itg",
            "GL01",
            &GraphGenerationStats {
                timings: gammalooprs::processes::GenerationTimings {
                    total_time: Duration::from_secs(3),
                    ..Default::default()
                },
                ..GraphGenerationStats::default()
            },
            None,
        );
        {
            let state = reporter
                .state
                .lock()
                .expect("aggregate generation progress state mutex is poisoned");
            assert_eq!(state.done_graphs, 1);
            assert_eq!(state.stats.timings.total_time, Duration::from_secs(3));
            assert_eq!(
                AggregateGenerationProgressReporter::graph_progress_counts(&state),
                (1, 0, 2)
            );
        }

        reporter.begin_phase(
            GenerationProgressPhase::GraphGeneration,
            GenerationProcessKind::CrossSection,
            "proc",
            "itg",
            2,
            Some(3),
        );
        reporter.graph_started(GenerationProcessKind::CrossSection, "itg", "GL01", Some(1));
        reporter.graph_started(GenerationProcessKind::CrossSection, "itg", "GL02", Some(2));
        {
            let state = reporter
                .state
                .lock()
                .expect("aggregate generation progress state mutex is poisoned");
            assert_eq!(
                AggregateGenerationProgressReporter::graph_progress_counts(&state),
                (0, 2, 2)
            );
        }
        reporter.graph_finished(
            GenerationProcessKind::CrossSection,
            "itg",
            "GL01",
            &GraphGenerationStats {
                timings: gammalooprs::processes::GenerationTimings {
                    evaluator_count: 2,
                    total_time: Duration::from_secs(4),
                    evaluator_spenso_time: Duration::from_secs(1),
                    evaluator_symbolica_time: Duration::from_secs(1),
                    evaluator_compile_time: Duration::ZERO,
                },
                ..GraphGenerationStats::default()
            },
            None,
        );
        reporter.cut_finished("itg", "GL01", 1);
        reporter.graph_finished(
            GenerationProcessKind::CrossSection,
            "itg",
            "GL02",
            &GraphGenerationStats {
                timings: gammalooprs::processes::GenerationTimings {
                    evaluator_count: 3,
                    total_time: Duration::from_secs(6),
                    evaluator_spenso_time: Duration::from_secs(2),
                    evaluator_symbolica_time: Duration::ZERO,
                    evaluator_compile_time: Duration::ZERO,
                },
                ..GraphGenerationStats::default()
            },
            None,
        );
        reporter.cut_finished("itg", "GL02", 2);

        {
            let state = reporter
                .state
                .lock()
                .expect("aggregate generation progress state mutex is poisoned");
            assert_eq!(state.done_graphs, 2);
            assert_eq!(state.done_cuts, 3);
            assert!(state.active_graphs.is_empty());
            assert_eq!(state.last_graph.as_deref(), Some("GL02"));
            assert_eq!(state.stats.timings.evaluator_count, 5);
            assert_eq!(state.stats.timings.total_time, Duration::from_secs(10));
            assert_eq!(state.stats.expression_build_time(), Duration::from_secs(6));
            assert_eq!(
                state.stats.timings.evaluator_spenso_time,
                Duration::from_secs(3)
            );
            assert_eq!(
                state.stats.timings.evaluator_symbolica_time,
                Duration::from_secs(1)
            );
            assert_eq!(
                AggregateGenerationProgressReporter::progress_units(&state),
                (5, 5)
            );
            assert_eq!(
                AggregateGenerationProgressReporter::graph_progress_counts(&state),
                (2, 0, 2)
            );
        }

        reporter.backend_started(GenerationProcessKind::CrossSection, "itg", 2);
        reporter.backend_finished(
            GenerationProcessKind::CrossSection,
            "itg",
            Duration::from_secs(2),
        );

        let state = reporter
            .state
            .lock()
            .expect("aggregate generation progress state mutex is poisoned");
        assert_eq!(state.phase, Some(GenerationProgressPhase::Backend));
        assert_eq!(state.done_graphs, 2);
        assert_eq!(state.stats.timings.total_time, Duration::from_secs(12));
        assert_eq!(
            state.stats.timings.evaluator_compile_time,
            Duration::from_secs(2)
        );
    }

    #[test]
    fn aggregate_generation_progress_tracks_amplitude_preprocessing() {
        let reporter = AggregateGenerationProgressReporter::new_hidden(
            Arc::new(AtomicU64::new(0)),
            Arc::new(AtomicU64::new(0)),
        );

        reporter.begin_phase(
            GenerationProgressPhase::GraphPreprocessing,
            GenerationProcessKind::Amplitude,
            "proc",
            "amp",
            3,
            None,
        );
        reporter.graph_started(GenerationProcessKind::Amplitude, "amp", "GL01", None);
        reporter.graph_started(GenerationProcessKind::Amplitude, "amp", "GL02", None);

        {
            let state = reporter
                .state
                .lock()
                .expect("aggregate generation progress state mutex is poisoned");
            assert_eq!(state.kind, Some(GenerationProcessKind::Amplitude));
            assert_eq!(state.process, "proc");
            assert_eq!(state.integrand, "amp");
            assert_eq!(
                AggregateGenerationProgressReporter::progress_units(&state),
                (0, 3)
            );
            assert_eq!(
                AggregateGenerationProgressReporter::graph_progress_counts(&state),
                (0, 2, 3)
            );
        }

        reporter.graph_finished(
            GenerationProcessKind::Amplitude,
            "amp",
            "GL01",
            &GraphGenerationStats::default(),
            None,
        );

        let state = reporter
            .state
            .lock()
            .expect("aggregate generation progress state mutex is poisoned");
        assert_eq!(
            AggregateGenerationProgressReporter::progress_units(&state),
            (1, 3)
        );
        assert_eq!(
            AggregateGenerationProgressReporter::graph_progress_counts(&state),
            (1, 1, 3)
        );
        assert_eq!(state.last_graph.as_deref(), Some("GL01"));
    }

    #[test]
    fn aggregate_generation_progress_formats_memory_and_time_shares() {
        assert_eq!(
            AggregateGenerationProgressReporter::progress_memory(512 * 1024 * 1024),
            "   512 MiB"
        );
        assert_eq!(
            AggregateGenerationProgressReporter::progress_memory(5 * 1024 * 1024 * 1024),
            "  5.00 GiB"
        );

        assert_eq!(
            AggregateGenerationProgressReporter::progress_percent(0.0),
            "0%"
        );
        assert_eq!(
            AggregateGenerationProgressReporter::progress_percent(0.009),
            "0%"
        );
        assert_eq!(
            AggregateGenerationProgressReporter::progress_percent(0.024),
            "0.024%"
        );
        assert_eq!(
            AggregateGenerationProgressReporter::progress_percent(0.24),
            "0.24%"
        );
        assert_eq!(
            AggregateGenerationProgressReporter::progress_percent(2.4),
            "2.4%"
        );
        assert_eq!(
            AggregateGenerationProgressReporter::progress_percent(54.0),
            "54%"
        );

        assert_eq!(
            AggregateGenerationProgressReporter::progress_time_share(
                Duration::ZERO,
                Duration::ZERO,
            ),
            "--"
        );
        assert_eq!(
            AggregateGenerationProgressReporter::progress_time_share(
                Duration::ZERO,
                Duration::from_secs(4),
            ),
            "0%"
        );
        assert_eq!(
            AggregateGenerationProgressReporter::progress_time_share(
                Duration::from_secs(1),
                Duration::from_secs(4),
            ),
            "25%"
        );
    }

    fn build_scalar_bubble_diagram_state() -> State {
        test_initialise().expect("test initialisation should succeed");
        let mut state = State::new_test();
        state.model = load_generic_model("scalars");
        state.model_parameters = state.model.default_param_card();

        let graph_path =
            crate::test_workspace_root().join("tests/resources/graphs/scalar_bubble.dot");
        let graphs = Graph::from_dot_path(&graph_path, &state.model)
            .expect("scalar bubble graph fixture should load");
        state
            .import_graphs(
                graphs,
                GraphImportOptions {
                    process_name: Some("scalar_bubble".to_string()),
                    process_id: None,
                    process_definition: None,
                    integrand_name: Some("default".to_string()),
                    overwrite: false,
                    append: false,
                },
            )
            .expect("graph import should succeed");
        state
    }

    fn scalar_bubble_master_graph_name(state: &State, integrand_name: &str) -> String {
        let process = &state.process_list.processes[0];
        match &process.collection {
            ProcessCollection::Amplitudes(amplitudes) => amplitudes
                .get(integrand_name)
                .expect("amplitude should exist")
                .graphs[0]
                .graph
                .name
                .clone(),
            ProcessCollection::CrossSections(cross_sections) => cross_sections
                .get(integrand_name)
                .expect("cross section should exist")
                .supergraphs[0]
                .graph
                .name
                .clone(),
        }
    }

    #[test]
    fn select_copy_mode_creates_pregenerated_target_without_mutating_source() {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let mut state = build_scalar_bubble_diagram_state();
        let temp = tempdir().unwrap();
        let graph_name = scalar_bubble_master_graph_name(&state, "default");
        let selection = GraphGroupSelectionSpec::new().with_master_graph_names(vec![graph_name]);
        let target = GraphGroupSelectionTarget::copy(None, Some("selected".to_string()), false);

        let selected = state
            .select_integrand_graph_groups(
                Some(&ProcessRef::Name("scalar_bubble".to_string())),
                Some(&"default".to_string()),
                &selection,
                &target,
                GraphGroupSelectionContext::new(&GenerationSettings::default(), temp.path(), false),
            )
            .unwrap();

        assert!(selected.copied_to_output);
        assert_eq!(selected.process_id, 0);
        assert_eq!(selected.integrand_name, "selected");
        let process = &state.process_list.processes[0];
        assert!(process
            .collection
            .get_integrand_names()
            .contains(&"default"));
        assert!(process
            .collection
            .get_integrand_names()
            .contains(&"selected"));
        match &process.collection {
            ProcessCollection::Amplitudes(amplitudes) => {
                assert!(amplitudes["default"].integrand.is_none());
                assert!(amplitudes["selected"].integrand.is_none());
                assert_eq!(amplitudes["default"].graphs.len(), 1);
                assert_eq!(amplitudes["selected"].graphs.len(), 1);
            }
            ProcessCollection::CrossSections(cross_sections) => {
                assert!(cross_sections["default"].integrand.is_none());
                assert!(cross_sections["selected"].integrand.is_none());
                assert_eq!(cross_sections["default"].supergraphs.len(), 1);
                assert_eq!(cross_sections["selected"].supergraphs.len(), 1);
            }
        }
    }

    #[test]
    fn select_copy_mode_rejects_and_clears_existing_target_integrand() {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let mut state = build_scalar_bubble_diagram_state();
        let temp = tempdir().unwrap();
        let graph_name = scalar_bubble_master_graph_name(&state, "default");
        let selection = GraphGroupSelectionSpec::new().with_master_graph_names(vec![graph_name]);
        let target = GraphGroupSelectionTarget::copy(None, Some("selected".to_string()), false);

        state
            .select_integrand_graph_groups(
                Some(&ProcessRef::Name("scalar_bubble".to_string())),
                Some(&"default".to_string()),
                &selection,
                &target,
                GraphGroupSelectionContext::new(&GenerationSettings::default(), temp.path(), false),
            )
            .unwrap();
        let err = state
            .select_integrand_graph_groups(
                Some(&ProcessRef::Name("scalar_bubble".to_string())),
                Some(&"default".to_string()),
                &selection,
                &target,
                GraphGroupSelectionContext::new(&GenerationSettings::default(), temp.path(), false),
            )
            .unwrap_err();
        assert!(format!("{err}").contains("already exists"));

        let process = &state.process_list.processes[0];
        let kind_folder = match &process.collection {
            ProcessCollection::Amplitudes(_) => "amplitudes",
            ProcessCollection::CrossSections(_) => "cross_sections",
        };
        let stale_integrand_folder = temp
            .path()
            .join("processes")
            .join(kind_folder)
            .join("scalar_bubble")
            .join("selected");
        fs::create_dir_all(stale_integrand_folder.join("integrand")).unwrap();
        state.generation_summaries.insert(
            IntegrandGenerationSummaryKey {
                process_id: 0,
                integrand_name: "selected".to_string(),
            },
            IntegrandGenerationSummary {
                peak_ram_bytes: 1,
                reports: Vec::new(),
                generation_point: None,
            },
        );

        let clear_target =
            GraphGroupSelectionTarget::copy(None, Some("selected".to_string()), true);
        let selected = state
            .select_integrand_graph_groups(
                Some(&ProcessRef::Name("scalar_bubble".to_string())),
                Some(&"default".to_string()),
                &selection,
                &clear_target,
                GraphGroupSelectionContext::new(&GenerationSettings::default(), temp.path(), false),
            )
            .unwrap();
        assert!(selected.replaced_existing_target);
        assert!(!selected.removed_target_artifacts);
        assert!(stale_integrand_folder.join("integrand").exists());
        assert!(!state
            .generation_summaries
            .contains_key(&IntegrandGenerationSummaryKey {
                process_id: 0,
                integrand_name: "selected".to_string(),
            }));

        state.save(temp.path(), true, false).unwrap();
        assert!(!stale_integrand_folder.join("integrand").exists());

        let err = state
            .select_integrand_graph_groups(
                Some(&ProcessRef::Name("scalar_bubble".to_string())),
                Some(&"default".to_string()),
                &selection,
                &clear_target,
                GraphGroupSelectionContext::new(&GenerationSettings::default(), temp.path(), true),
            )
            .unwrap_err();
        assert!(format!("{err}").contains("--read-only-state"));
    }

    #[test]
    fn select_amplitude_graphs_mode_rejects_amplitude_integrands() {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let mut state = build_scalar_bubble_diagram_state();
        let temp = tempdir().unwrap();
        let graph_name = scalar_bubble_master_graph_name(&state, "default");
        let selection = GraphGroupSelectionSpec::new()
            .with_mode(GraphGroupSelectionMode::CrossSectionAmplitudeGraphs)
            .with_master_graph_names(vec![graph_name]);
        let target = GraphGroupSelectionTarget::in_place();

        let err = state
            .select_integrand_graph_groups(
                Some(&ProcessRef::Name("scalar_bubble".to_string())),
                Some(&"default".to_string()),
                &selection,
                &target,
                GraphGroupSelectionContext::new(&GenerationSettings::default(), temp.path(), false),
            )
            .unwrap_err();

        assert!(format!("{err}").contains("--amplitude-graphs"));
    }

    #[test]
    fn select_raised_cut_filters_reject_amplitude_integrands() {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let mut state = build_scalar_bubble_diagram_state();
        let temp = tempdir().unwrap();
        let selection = GraphGroupSelectionSpec::new().with_raised_cut_signatures(
            SelectionPolarity::With,
            RaisedPropagatorScope::All,
            vec![RaisedPropagatorSignature::from_str("[]").unwrap()],
        );
        let target = GraphGroupSelectionTarget::in_place();

        let err = state
            .select_integrand_graph_groups(
                Some(&ProcessRef::Name("scalar_bubble".to_string())),
                Some(&"default".to_string()),
                &selection,
                &target,
                GraphGroupSelectionContext::new(&GenerationSettings::default(), temp.path(), false),
            )
            .unwrap_err();

        assert!(format!("{err}").contains("cross-section integrands"));
    }

    #[test]
    fn test_run_history() {
        use crate::state::RunHistory;
        //SHOWDEFAULTS.store(true, std::sync::atomic::Ordering::Relaxed);
        let mut run_history: RunHistory = Default::default();
        let kinematics_settings = KinematicsSettings {
            e_cm: 100.0,
            externals: Externals::Constant {
                momenta: vec![
                    ExternalMomenta::Independent([F(1.), F(2.), F(3.), F(4.)]),
                    ExternalMomenta::Dependent(Dep::Dep),
                ],
                improvement_settings: PhaseSpaceImprovementSettings::default(),
                helicities: vec![Helicity::PLUS, Helicity::MINUS],
                f_64_cache: None,
                f_128_cache: None,
                arb_cache: Default::default(),
            },
        };

        run_history.push(Commands::Set(Set::Global {
            input: SetArgs::Stored,
        }));

        run_history.default_runtime_settings.kinematics = kinematics_settings;
        set_serialize_commands_as_strings(true);
        let toml = toml::to_string_pretty(&run_history).unwrap();
        println!("{}", toml);
        let deserialized: RunHistory = toml::from_str(&toml).unwrap();
        assert_eq!(run_history, deserialized);
        SHOWDEFAULTS.store(false, std::sync::atomic::Ordering::Relaxed);

        run_history.to_file("test_path.toml", true).unwrap();
        let deserialized_from_file = RunHistory::from_file("test_path.toml", " ").unwrap();
        assert_eq!(run_history, deserialized_from_file);
    }

    #[test]
    fn run_history_applies_default_runtime_before_commands() {
        let mut run_history = RunHistory {
            default_runtime_settings: toml::from_str(
                r#"
[sampling]
graphs = "monte_carlo"
orientations = "summed"
sampling_multichanneling = false
sampling_channels = "summed"
coordinate_system = "tropical"
mapping = "linear"
b = 1.0
"#,
            )
            .unwrap(),
            ..Default::default()
        };

        let mut state = State::new_test();
        let mut cli_settings = CLISettings::default();
        let mut default_runtime_settings = RuntimeSettings::default();

        let _ = run_history
            .run(&mut state, &mut cli_settings, &mut default_runtime_settings)
            .unwrap();

        assert_eq!(
            default_runtime_settings.sampling,
            run_history.default_runtime_settings.sampling
        );
    }

    #[test]
    fn test_command_history_serialization() {
        use super::{set_serialize_commands_as_strings, CommandHistory};
        use crate::commands::Commands;

        // Test basic construction
        let cmd_history = CommandHistory::new(Commands::Quit(SaveState::default()));
        assert_eq!(cmd_history.raw_string, None);

        // Test with raw string
        let cmd_history_with_raw =
            CommandHistory::new_with_raw(Commands::Quit(SaveState::default()), "quit".to_string());
        assert_eq!(cmd_history_with_raw.raw_string, Some("quit".to_string()));

        // Test serialization as Commands (default behavior)
        set_serialize_commands_as_strings(false);

        let json = serde_json::to_string(&cmd_history).unwrap();
        let deserialized_json: CommandHistory = serde_json::from_str(&json).unwrap();
        let toml = toml::to_string(&cmd_history).unwrap();
        let deserialized_toml: CommandHistory = toml::from_str(&toml).unwrap();
        assert_eq!(cmd_history, deserialized_json);
        assert_eq!(cmd_history, deserialized_toml);

        // Test serialization as string
        set_serialize_commands_as_strings(true);

        let json_string = serde_json::to_string_pretty(&cmd_history_with_raw).unwrap();
        assert!(json_string.contains("quit"));

        // Reset flag
        set_serialize_commands_as_strings(false);
    }

    #[test]
    fn test_command_history_toml_and_json_formats() {
        use super::{set_serialize_commands_as_strings, CommandHistory};
        use crate::commands::Commands;

        // Test different command types
        let quit_cmd = CommandHistory::new(Commands::Quit(SaveState::default()));
        let quit_with_raw =
            CommandHistory::new_with_raw(Commands::Quit(SaveState::default()), "quit".to_string());

        // Test JSON serialization/deserialization
        {
            // Test Commands format in JSON
            set_serialize_commands_as_strings(false);
            let json = serde_json::to_string_pretty(&quit_cmd).unwrap();
            let deserialized: CommandHistory = serde_json::from_str(&json).unwrap();
            assert_eq!(quit_cmd, deserialized);

            // Test string format in JSON
            set_serialize_commands_as_strings(true);
            let json_string = serde_json::to_string_pretty(&quit_with_raw).unwrap();
            assert!(json_string.contains("quit"));
            let deserialized_string: CommandHistory = serde_json::from_str(&json_string).unwrap();
            assert_eq!(quit_with_raw, deserialized_string);
        }

        // Test TOML serialization/deserialization with wrapper struct
        {
            #[derive(serde::Serialize, serde::Deserialize)]
            struct CommandWrapper {
                command: CommandHistory,
            }

            // Test Commands format in TOML
            set_serialize_commands_as_strings(false);
            let wrapper = CommandWrapper {
                command: quit_cmd.clone(),
            };
            let toml = toml::to_string_pretty(&wrapper).unwrap();
            let deserialized_wrapper: CommandWrapper = toml::from_str(&toml).unwrap();
            assert_eq!(quit_cmd, deserialized_wrapper.command);

            // Test string format in TOML
            set_serialize_commands_as_strings(true);
            let wrapper_string = CommandWrapper {
                command: quit_with_raw.clone(),
            };
            let toml_string = toml::to_string_pretty(&wrapper_string).unwrap();
            assert!(toml_string.contains("quit"));
            let deserialized_string_wrapper: CommandWrapper = toml::from_str(&toml_string).unwrap();
            assert_eq!(quit_with_raw, deserialized_string_wrapper.command);
        }

        // Test cross-format compatibility: serialize in one format, deserialize in another
        {
            set_serialize_commands_as_strings(false);

            // Serialize as JSON, deserialize the Commands directly from JSON Value
            let json = serde_json::to_string(&quit_cmd).unwrap();
            let json_value: serde_json::Value = serde_json::from_str(&json).unwrap();
            let from_json: CommandHistory = serde_json::from_value(json_value).unwrap();
            assert_eq!(quit_cmd, from_json);
        }
        // Reset flag
        set_serialize_commands_as_strings(false);
    }

    #[test]
    fn run_history_push_with_raw_skips_quit_and_definition_commands() {
        use super::RunHistory;
        use crate::commands::run::Run;
        use crate::commands::StartCommandsBlock;

        let mut run_history = RunHistory::default();
        run_history.push_with_raw(
            Commands::Run(Run {
                block_names: vec!["block_a".to_string()],
                defines: Vec::new(),
                commands: None,
            }),
            Some("run block_a".to_string()),
        );
        run_history.push_with_raw(
            Commands::Quit(SaveState::default()),
            Some("quit".to_string()),
        );
        run_history.push_with_raw(
            Commands::StartCommandsBlock(StartCommandsBlock {
                name: "block_a".to_string(),
            }),
            Some("start_commands_block block_a".to_string()),
        );
        run_history.push_with_raw(
            Commands::FinishCommandsBlock,
            Some("finish_commands_block".to_string()),
        );

        assert_eq!(run_history.commands.len(), 1);
        assert_eq!(
            run_history.commands[0].raw_string.as_deref(),
            Some("run block_a")
        );
    }

    #[test]
    fn run_history_filtered_for_save_preserves_command_blocks() {
        let mut run_history = RunHistory {
            command_blocks: vec![
                CommandsBlock {
                    name: "generate".to_string(),
                    commands: vec![CommandHistory::new_with_raw(
                        Commands::Display(Display::Processes),
                        "display processes".to_string(),
                    )],
                },
                CommandsBlock {
                    name: "integrate".to_string(),
                    commands: vec![CommandHistory::new_with_raw(
                        CommandHistory::from_raw_string("quit -o").unwrap().command,
                        "quit -o".to_string(),
                    )],
                },
            ],
            ..Default::default()
        };
        run_history.push_with_raw(
            CommandHistory::from_raw_string("display processes")
                .unwrap()
                .command,
            Some("display processes".to_string()),
        );

        let filtered = run_history.filtered_for_save();
        set_serialize_commands_as_strings(true);
        let toml = toml::to_string_pretty(&filtered).unwrap();
        set_serialize_commands_as_strings(false);

        assert_eq!(filtered.command_blocks.len(), 2);
        assert!(toml.contains("commands = ["));
        assert!(toml.contains("[[command_blocks]]"));
        assert!(toml.contains("quit -o"));
    }

    #[test]
    fn command_history_parses_multiline_set_string() {
        let raw = "set process -p epem_a_tth -i LO string '[integrator]\nn_start = 1000\n'";
        let cmd = CommandHistory::from_raw_string(raw).unwrap();
        assert_eq!(cmd.raw_string.as_deref(), Some(raw));

        match cmd.command {
            Commands::Set(Set::Process { input, .. }) => match input {
                ProcessSetArgs::String { string } => {
                    assert_eq!(string, "[integrator]\nn_start = 1000\n");
                }
                other => panic!("Expected string set input, got {other:?}"),
            },
            other => panic!("Expected set process command, got {other:?}"),
        }
    }

    #[test]
    fn command_history_parses_hash_process_refs() {
        // TOML reports positive integer IDs through the signed visitor, while
        // JSON uses the unsigned visitor. Both must round-trip numeric IDs.
        for process in [
            ProcessRef::Id(0),
            ProcessRef::Id(12),
            ProcessRef::Name("12".into()),
            ProcessRef::Unqualified("scalar_bubble".into()),
        ] {
            let refs = BTreeMap::from([("process".to_string(), process)]);
            let toml = toml::to_string(&refs).unwrap();
            assert_eq!(
                toml::from_str::<BTreeMap<String, ProcessRef>>(&toml).unwrap(),
                refs
            );
            let json = serde_json::to_string(&refs).unwrap();
            assert_eq!(
                serde_json::from_str::<BTreeMap<String, ProcessRef>>(&json).unwrap(),
                refs
            );
        }
        for invalid in ["process = -1", "process = 1.5"] {
            assert!(toml::from_str::<BTreeMap<String, ProcessRef>>(invalid).is_err());
        }
        assert!(serde_json::from_str::<ProcessRef>("-1").is_err());

        let cmd = CommandHistory::from_raw_string("display integrand -p #12").unwrap();
        match cmd.command {
            Commands::Display(Display::Integrands {
                process,
                integrand_name,
                graphs,
                categories,
                hide_non_existing_thresholds,
                show_threshold_functions,
                show_sampling,
                show_threshold_subtraction,
            }) => {
                assert_eq!(process, Some(ProcessRef::Id(12)));
                assert_eq!(integrand_name, None);
                assert!(graphs.is_empty());
                assert!(categories.is_empty());
                assert!(!hide_non_existing_thresholds);
                assert!(!show_threshold_functions);
                assert_eq!(show_sampling, None);
                assert_eq!(show_threshold_subtraction, None);
            }
            other => panic!("Expected display integrand command, got {other:?}"),
        }
    }

    #[test]
    fn command_history_requires_explicit_generate_mode() {
        assert!(CommandHistory::from_raw_string("generate e+ e- > d d~").is_err());
    }

    #[test]
    fn run_history_parses_triple_quoted_set_kv_command() {
        let toml = r#"
commands = [
    """set default-runtime kv kinematics.externals='{"type":"constant","data":{"momenta":[[1.0,2.0,3.0,4.0],[5.0,6.0,-7.0,-8.0]],"helicities":[1,1]}}'""",
]

[default_runtime_settings.general]
integral_unit = "picobarn"
"#;

        let run_history: RunHistory = toml::from_str(toml).unwrap();
        assert_eq!(run_history.commands.len(), 1);

        let expected_cmd = r#"set default-runtime kv kinematics.externals='{"type":"constant","data":{"momenta":[[1.0,2.0,3.0,4.0],[5.0,6.0,-7.0,-8.0]],"helicities":[1,1]}}'"#;
        let command_history = &run_history.commands[0];
        assert_eq!(command_history.raw_string.as_deref(), Some(expected_cmd));

        match &command_history.command {
            Commands::Set(Set::DefaultRuntime {
                input: SetArgs::Kv { pairs },
            }) => {
                assert_eq!(pairs.len(), 1);
                assert_eq!(pairs[0].key, "kinematics.externals");
                assert_eq!(
                    pairs[0].value,
                    r#"{"type":"constant","data":{"momenta":[[1.0,2.0,3.0,4.0],[5.0,6.0,-7.0,-8.0]],"helicities":[1,1]}}"#
                );
            }
            other => panic!("Expected set default-runtime kv command, got {other:?}"),
        }

        assert_eq!(
            run_history.default_runtime_settings.general.integral_unit,
            gammalooprs::settings::runtime::IntegralUnit::Picobarn
        );
    }

    #[test]
    fn run_history_load_preserves_command_blocks() {
        let temp = tempdir().unwrap();
        let run_path = temp.path().join("run.toml");
        fs::write(
            &run_path,
            r#"
[[command_blocks]]
name = "zeta"
commands = ["quit -n"]

[[command_blocks]]
name = "alpha"
commands = ["quit -o"]
"#,
        )
        .unwrap();

        let run_history = RunHistory::load(&run_path).unwrap();
        assert!(run_history.commands.is_empty());
        assert_eq!(run_history.command_blocks.len(), 2);
    }

    #[test]
    fn run_history_selects_named_command_blocks_in_order() {
        let temp = tempdir().unwrap();
        let run_path = temp.path().join("run.toml");
        fs::write(
            &run_path,
            r#"
[[command_blocks]]
name = "first"
commands = ["quit -n"]

[[command_blocks]]
name = "second"
commands = ["quit -o"]
"#,
        )
        .unwrap();

        let requested = vec!["second".to_string(), "first".to_string()];
        let run_history = RunHistory::load(&run_path).unwrap();
        let selected = run_history
            .select_command_blocks(requested.as_slice())
            .unwrap();
        assert_eq!(selected.len(), 2);
        assert_eq!(
            selected[0].commands[0].raw_string.as_deref(),
            Some("quit -o")
        );
        assert_eq!(
            selected[1].commands[0].raw_string.as_deref(),
            Some("quit -n")
        );
    }

    #[test]
    fn run_history_selection_rejects_unknown_command_block() {
        let temp = tempdir().unwrap();
        let run_path = temp.path().join("run.toml");
        fs::write(
            &run_path,
            r#"
[[command_blocks]]
name = "first"
commands = ["quit -n"]
"#,
        )
        .unwrap();

        let requested = vec!["missing".to_string()];
        let run_history = RunHistory::load(&run_path).unwrap();
        let err = run_history
            .select_command_blocks(requested.as_slice())
            .unwrap_err();
        let message = format!("{err}");
        assert!(message.contains("Unknown command block 'missing'"));
        assert!(message.contains("first"));
    }

    #[test]
    fn run_history_selection_rejects_missing_command_block_when_only_legacy_commands_exist() {
        let temp = tempdir().unwrap();
        let run_path = temp.path().join("run.toml");
        fs::write(
            &run_path,
            r#"
commands = ["quit -o"]
"#,
        )
        .unwrap();

        let requested = vec!["first".to_string()];
        let run_history = RunHistory::load(&run_path).unwrap();
        let err = run_history
            .select_command_blocks(requested.as_slice())
            .unwrap_err();
        assert!(format!("{err}").contains("Unknown command block"));
    }

    #[test]
    fn run_history_load_accepts_commands_and_command_blocks_together() {
        let temp = tempdir().unwrap();
        let run_path = temp.path().join("run.toml");
        fs::write(
            &run_path,
            r#"
commands = ["quit -o"]

[[command_blocks]]
name = "first"
commands = ["quit -n"]
"#,
        )
        .unwrap();

        let run_history = RunHistory::load(&run_path).unwrap();
        assert_eq!(run_history.commands.len(), 1);
        assert_eq!(run_history.command_blocks.len(), 1);
        assert_eq!(
            run_history.commands[0].raw_string.as_deref(),
            Some("quit -o")
        );
    }

    #[test]
    fn run_history_load_rejects_duplicate_command_block_names() {
        let temp = tempdir().unwrap();
        let run_path = temp.path().join("run.toml");
        fs::write(
            &run_path,
            r#"
[[command_blocks]]
name = "first"
commands = ["quit -o"]

[[command_blocks]]
name = "first"
commands = ["quit -n"]
"#,
        )
        .unwrap();

        let err = RunHistory::load(&run_path).unwrap_err();
        assert!(format!("{err}").contains("duplicate block name"));
    }

    #[test]
    fn state_manifest_roundtrip_current_version() {
        let temp = tempdir().unwrap();
        save_state_manifest(temp.path()).unwrap();

        let manifest = load_state_manifest(temp.path()).unwrap();
        assert_eq!(manifest.version, CURRENT_STATE_MANIFEST_VERSION);
    }

    #[test]
    fn state_manifest_rejects_legacy_versions() {
        for version in 0..CURRENT_STATE_MANIFEST_VERSION {
            let temp = tempdir().unwrap();
            fs::write(
                temp.path().join(STATE_MANIFEST_FILE),
                format!("version = {version}\n"),
            )
            .unwrap();

            let err = load_state_manifest(temp.path()).unwrap_err();
            let message = err.to_string();
            assert!(message.contains("cannot be migrated"));
            assert!(message.contains("regenerate the saved state"));
            // All paths exist, but the old version must fail before either payload decodes.
            fs::write(temp.path().join("model.json"), b"invalid model payload").unwrap();
            fs::write(
                temp.path().join("symbolica_state.bin"),
                b"invalid symbolic payload",
            )
            .unwrap();
            fs::create_dir(temp.path().join("processes")).unwrap();
            let error = State::load(temp.path().to_owned(), None, None)
                .err()
                .expect("old state rejected before payload decoding");
            assert_eq!(error.to_string(), message);
            assert_eq!(
                fs::read(temp.path().join("model.json")).unwrap(),
                b"invalid model payload"
            );
            assert_eq!(
                fs::read(temp.path().join("symbolica_state.bin")).unwrap(),
                b"invalid symbolic payload"
            );
            assert!(!temp.path().join("logs").exists());
        }
    }

    #[test]
    fn state_load_rejects_previous_branch_layouts_before_deserialization() {
        for version in [20, 21, 22, 23, 24, 25] {
            let temp = tempdir().unwrap();
            fs::write(
                temp.path().join(STATE_MANIFEST_FILE),
                format!("version = {version}\n"),
            )
            .unwrap();
            fs::write(temp.path().join("model.json"), b"invalid model payload").unwrap();
            fs::write(
                temp.path().join("symbolica_state.bin"),
                b"invalid symbolic payload",
            )
            .unwrap();
            fs::create_dir(temp.path().join("processes")).unwrap();
            fs::write(
                temp.path().join("processes/processes.bin"),
                b"invalid processes",
            )
            .unwrap();

            let error = match State::load(temp.path().to_path_buf(), None, None) {
                Ok(_) => panic!("previous branch layout {version} must be rejected"),
                Err(error) => error,
            };
            let message = error.to_string();
            assert!(message.contains(&format!("State version {version}")));
            assert!(message.contains(&format!(
                "supported version {CURRENT_STATE_MANIFEST_VERSION}"
            )));
            assert!(message.contains("regenerate the saved state"));
        }
    }

    #[test]
    fn state_manifest_requires_an_explicit_version() {
        let temp = tempdir().unwrap();
        fs::write(temp.path().join(STATE_MANIFEST_FILE), "").unwrap();

        let err = load_state_manifest(temp.path()).unwrap_err();
        assert!(err.to_string().contains("missing field `version`"));
    }

    #[test]
    fn state_save_rejects_legacy_target_before_writing() {
        for version in [1, 20, 21, 22, 23, 24, 25] {
            let temp = tempdir().unwrap();
            let symbolica_state = temp.path().join("symbolica_state.bin");
            fs::write(
                temp.path().join(STATE_MANIFEST_FILE),
                format!("version = {version}\n"),
            )
            .unwrap();
            fs::write(&symbolica_state, b"legacy sentinel").unwrap();
            let mut state = State::new_test();

            let err = state.save(temp.path(), true, false).unwrap_err();
            assert!(err.to_string().contains("cannot be migrated"));
            assert_eq!(fs::read(symbolica_state).unwrap(), b"legacy sentinel");
            assert!(!temp.path().join("model.json").exists());
        }
    }

    #[test]
    fn state_manifest_rejects_future_versions() {
        let temp = tempdir().unwrap();
        let future_manifest = StateManifest {
            version: CURRENT_STATE_MANIFEST_VERSION + 1,
            ..StateManifest::default()
        };
        fs::write(
            temp.path().join(STATE_MANIFEST_FILE),
            toml::to_string_pretty(&future_manifest).unwrap(),
        )
        .unwrap();

        let err = load_state_manifest(temp.path()).unwrap_err();
        assert!(format!("{err}").contains("newer than this binary supports"));
    }

    #[test]
    fn failed_manifest_publication_preserves_previous_manifest_and_can_retry() {
        let folder = tempdir().unwrap();
        save_state_manifest(folder.path()).unwrap();
        let manifest_path = folder.path().join(STATE_MANIFEST_FILE);
        let original = fs::read(&manifest_path).unwrap();
        let temporary = folder.path().join(format!("{STATE_MANIFEST_FILE}.tmp"));
        fs::create_dir(&temporary).unwrap();
        assert!(save_state_manifest(folder.path()).is_err());
        assert_eq!(fs::read(&manifest_path).unwrap(), original);
        load_state_manifest(folder.path()).unwrap();
        fs::remove_dir(&temporary).unwrap();
        save_state_manifest(folder.path()).unwrap();
        load_state_manifest(folder.path()).unwrap();
        assert!(!temporary.exists());
    }

    #[test]
    fn failed_compilation_invalidates_metadata_without_wedging_full_load() {
        let _guard = LOG_TEST_MUTEX.lock().unwrap();
        for selected in [false, true] {
            let mut state = build_scalar_bubble_diagram_state();
            let folder = tempdir().unwrap();
            state.save(folder.path(), true, false).unwrap();
            let process = &mut state.process_list.processes[0];
            let record = match process.collection {
                ProcessCollection::Amplitudes(_) => "amp.bin",
                ProcessCollection::CrossSections(_) => "cs.bin",
            };
            process
                .definition
                .folder_name
                .push_str(&format!("/default/{record}"));
            let result = if selected {
                state
                    .compile_integrands(
                        folder.path(),
                        true,
                        &GlobalSettings::default(),
                        Some(0),
                        None,
                    )
                    .map(|_| ())
            } else {
                state.compile(folder.path(), true, &GlobalSettings::default())
            };
            assert!(result.is_err());
            assert!(!folder.path().join("state_metadata.pending").exists());
            assert!(!folder.path().join("state_metadata.json").exists());
            let loaded = State::load(folder.path().to_path_buf(), None, None).unwrap();
            assert_eq!(loaded.process_list.processes.len(), 1);
            assert_eq!(
                loaded.process_list.processes[0].definition.folder_name,
                "scalar_bubble"
            );
        }
    }

    #[test]
    fn compilation_preserves_a_pending_save_until_explicit_save_recovers() {
        let _guard = LOG_TEST_MUTEX.lock().unwrap();
        let mut state = build_scalar_bubble_diagram_state();
        let folder = tempdir().unwrap();
        state.save(folder.path(), true, false).unwrap();
        let metadata_path = folder.path().join("state_metadata.json");
        let original_metadata = fs::read(&metadata_path).unwrap();
        let pending_path = folder.path().join("state_metadata.pending");
        fs::write(&pending_path, b"unfinished save").unwrap();
        for selected in [false, true] {
            let error = if selected {
                state
                    .compile_integrands(
                        folder.path(),
                        true,
                        &GlobalSettings::default(),
                        Some(0),
                        None,
                    )
                    .unwrap_err()
            } else {
                state
                    .compile(folder.path(), true, &GlobalSettings::default())
                    .unwrap_err()
            };
            assert!(matches!(
                error.downcast_ref::<MetadataError>(),
                Some(MetadataError::IncompleteSave)
            ));
            assert_eq!(fs::read(&pending_path).unwrap(), b"unfinished save");
            assert_eq!(fs::read(&metadata_path).unwrap(), original_metadata);
            assert!(matches!(
                StateReadGuard::acquire(folder.path()),
                Err(MetadataError::IncompleteSave)
            ));
        }
        state.save(folder.path(), true, false).unwrap();
        assert!(!pending_path.exists());
        StateMetadataReader::open(folder.path())
            .unwrap()
            .verify_integrity()
            .unwrap();
        State::load(folder.path().to_path_buf(), None, None).unwrap();
    }

    #[test]
    fn state_manifest_rejects_pre_feynkit_unification_versions() {
        let temp = tempdir().unwrap();
        let legacy_manifest = StateManifest {
            version: 1,
            ufo_print_symbols: Vec::new(),
            linnet_subgraph_print_labels: Vec::new(),
        };
        fs::write(
            temp.path().join(STATE_MANIFEST_FILE),
            toml::to_string_pretty(&legacy_manifest).unwrap(),
        )
        .unwrap();

        let err = load_state_manifest(temp.path()).unwrap_err();
        let message = err.to_string();
        assert!(message.contains("cannot be migrated"));
        assert!(message.contains("regenerate the saved state"));
    }

    #[test]
    fn state_folder_classifies_saved_layout() {
        let temp = tempdir().unwrap();
        save_state_manifest(temp.path()).unwrap();
        fs::write(temp.path().join("model.json"), "{}").unwrap();
        fs::write(temp.path().join("symbolica_state.bin"), []).unwrap();
        fs::create_dir_all(temp.path().join("processes")).unwrap();

        assert_eq!(
            classify_state_folder(temp.path()).unwrap(),
            StateFolderKind::Saved
        );
    }

    #[test]
    fn state_folder_classifies_logs_only_folder_as_scratch() {
        let temp = tempdir().unwrap();
        fs::create_dir_all(temp.path().join("logs")).unwrap();
        fs::write(temp.path().join("logs").join("gammalog.jsonl"), "").unwrap();

        assert_eq!(
            classify_state_folder(temp.path()).unwrap(),
            StateFolderKind::Scratch
        );
    }

    #[test]
    fn state_folder_classifies_non_manifest_contents_as_unmanifested() {
        let temp = tempdir().unwrap();
        fs::create_dir_all(temp.path().join("processes").join("amplitudes")).unwrap();

        assert_eq!(
            classify_state_folder(temp.path()).unwrap(),
            StateFolderKind::Unmanifested
        );
    }

    #[test]
    fn activate_loaded_integrand_backends_falls_back_to_eager_when_external_artifacts_are_missing()
    {
        let mut state = build_generated_scalar_bubble_state_with_external_backend();

        state.activate_loaded_integrand_backends(false).unwrap();

        for process in &state.process_list.processes {
            match &process.collection {
                ProcessCollection::Amplitudes(amplitudes) => {
                    for amplitude in amplitudes.values() {
                        let integrand = amplitude.integrand.as_ref().unwrap();
                        if matches!(
                            integrand.frozen_compilation(),
                            FrozenCompilationMode::Cpp(_) | FrozenCompilationMode::Assembly(_)
                        ) {
                            assert_eq!(integrand.active_f64_backend(), ActiveF64Backend::Eager);
                        }
                    }
                }
                ProcessCollection::CrossSections(cross_sections) => {
                    for cross_section in cross_sections.values() {
                        let integrand = cross_section.integrand.as_ref().unwrap();
                        if matches!(
                            integrand.frozen_compilation(),
                            FrozenCompilationMode::Cpp(_) | FrozenCompilationMode::Assembly(_)
                        ) {
                            assert_eq!(integrand.active_f64_backend(), ActiveF64Backend::Eager);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn saved_generated_process_runs_reference_acceptance_after_reload() -> Result<()> {
        use gammalooprs::graph::GroupId;
        use gammalooprs::settings::runtime::{
            DiscreteGraphSamplingSettings, DiscreteGraphSamplingType, SamplingSettings,
            StabilityLevelSetting,
        };
        use symbolica::numerical_integration::Sample;

        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let bubble = build_generated_scalar_bubble_state_with_external_backend();
        let mut kite = State::new_test();
        kite.model = load_generic_model("scalars");
        kite.model_parameters = kite.model.default_param_card();
        kite.model_parameters
            .insert("mass_scalar_1".into(), Complex::new_re(F(1.0)));
        kite.model.apply_param_card(&kite.model_parameters)?;
        kite.import_graphs(
            Graph::from_dot(
                &std::fs::read_to_string(
                    crate::test_workspace_root().join("tests/resources/graphs/massive_kite.dot"),
                )?,
                &kite.model,
            )?,
            GraphImportOptions {
                process_name: Some("sampling_kite".into()),
                process_id: None,
                process_definition: None,
                integrand_name: Some("default".into()),
                overwrite: false,
                append: false,
            },
        )?;
        let global: GlobalSettings = toml::from_str(
            r#"
[n_cores]
generate = 1
[generation]
override_lmb_heuristics = true
[generation.uv]
subtract_uv = false
generate_integrated = false
[generation.evaluator]
compile = false
summed = false
summed_function_map = true
iterative_orientation_optimization = false
"#,
        )?;
        let mut runtime: RuntimeSettings = toml::from_str(
            r#"
[general]
evaluator_method = "SummedFunctionMap"
integral_unit = "none"
enable_cache = false
[kinematics]
e_cm = 5.0
[kinematics.externals]
type = "constant"
[kinematics.externals.data]
momenta = [[5.0, 0.0, 0.0, 0.0], "dependent"]
helicities = [0, 0]
[sampling]
graphs = "summed"
orientations = "summed"
sampling_multichanneling = true
sampling_channels = "summed"
power = 2.0
default_channel_selection = ["C", "D", "ordinary"]
[sampling.channel_definitions.massive_kite.C]
around = "surface(2,4,6)"
parent_lmb = [4,6]
subspace_lmb = [4,6]
[sampling.channel_definitions.massive_kite.D]
around = "surface(3,5,6)"
parent_lmb = [4,6]
subspace_lmb = [4,6]
[sampling.channel_definitions.massive_kite.ordinary]
around = "lmb(4,6)"
parent_lmb = [4,6]
[stability]
rotation_axis = [{type = "x"}, {type = "y"}]
"#,
        )?;
        runtime.stability.levels = vec![StabilityLevelSetting::default_double()];
        kite.generate_integrands(&global, (&runtime).into())?;

        // Reuse the same saved-process acceptance path for a physical cut. Two
        // names deliberately share its geometry while retaining distinct radial
        // proposals; the broad components give the shifted Gaussian full support.
        let mut cut = State::new_test();
        cut.model = kite.model.clone();
        cut.model_parameters = cut.model.default_param_card();
        cut.import_graphs(
            Graph::from_dot(
                r#"digraph sampling_cut_bubble {
                    final_state="scalar_1,scalar_1";
                    num=1; edge [pdg=1001]; node [num=1];
                    ext [style=invis, is_cut=0];
                    ext -> a [id=0];
                    a -> b [id=1, lmb_id=0];
                    a -> b [id=2];
                    b -> ext [id=3];
                }"#,
                &cut.model,
            )?,
            GraphImportOptions {
                process_name: Some("sampling_cut".into()),
                process_id: None,
                process_definition: None,
                integrand_name: Some("default".into()),
                overwrite: false,
                append: false,
            },
        )?;
        let mut cut_runtime: RuntimeSettings = toml::from_str(
            r#"
[general]
evaluator_method = "SummedFunctionMap"
integral_unit = "none"
enable_cache = false
[kinematics]
e_cm = 5.0
[kinematics.externals]
type = "constant"
[kinematics.externals.data]
momenta = [[5.0, 0.0, 0.0, 0.0]]
helicities = ["summed_averaged"]
[sampling]
graphs = "summed"
orientations = "summed"
sampling_multichanneling = true
sampling_channels = "summed"
sampling_channel_weight = "map_density"
power = 2.0
default_channel_selection = ["matched", "wide"]
[sampling.channel_definitions.sampling_cut_bubble.matched]
around = "phase_space(cut(1,2))"
parent_lmb = [1]
subspace_lmb = [1]
radial_profile = "lu_h"
[sampling.channel_definitions.sampling_cut_bubble.wide]
around = "phase_space(cut(1,2))"
parent_lmb = [1]
subspace_lmb = [1]
radial_profile = { kind = "lu_h", approximation = "log_logistic", scale = 2.0, shape = 1.5, broad_fraction = 0.08 }
"#,
        )?;
        cut_runtime.stability.levels = vec![StabilityLevelSetting::default_double()];
        // Eager dual-program construction in an unoptimized test build needs
        // the same larger stack as the graph-generation fixtures.
        std::thread::scope(|scope| {
            std::thread::Builder::new()
                .stack_size(64 * 1024 * 1024)
                .spawn_scoped(scope, || {
                    cut.generate_integrands(&global, (&cut_runtime).into())
                })?
                .join()
                .unwrap()
        })?;

        for (mut state, reference) in [
            (
                bubble,
                GaussianReferenceFunction::new(2.0, vec![0.7, -0.4, 0.2])?,
            ),
            (
                kite,
                GaussianReferenceFunction::new(1.2, vec![0.4, -0.3, 0.2, -0.2, 0.1, 0.35])?,
            ),
            (
                cut,
                GaussianReferenceFunction::new(1.5, vec![0.2, -0.3, 0.1])?,
            ),
        ] {
            let temp = tempdir()?;
            let saved = temp.path().join("saved");
            state.save(&saved, true, false)?;
            let mut loaded = State::load(saved, None, None)?;
            loaded.activate_loaded_integrand_backends(false)?;
            let integrand = loaded.process_list.get_integrand_mut(0, "default")?;
            std::thread::scope(|scope| {
                std::thread::Builder::new()
                    .stack_size(64 * 1024 * 1024)
                    .spawn_scoped(scope, || integrand.warm_up(&loaded.model))?
                    .join()
                    .unwrap()
            })?;

            // Exercise the complete saved-process parameterization with genuine
            // multidimensional Halton points. Finiteness, normalization, moments
            // and Jacobian propagation are independent of a trained integration
            // grid. The deterministic dispersion is not a randomized-MC error.
            let coordinates = (1..=8192)
                .map(|index| {
                    [2, 3, 5, 7, 11, 13]
                        .iter()
                        .take(reference.center().len())
                        .map(|&base| {
                            let (mut index, mut fraction, mut value) = (index, 1.0, 0.0);
                            while index > 0 {
                                fraction /= base as f64;
                                value += (index % base) as f64 * fraction;
                                index /= base;
                            }
                            value
                        })
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            let report = integrand.evaluate_reference_coordinates(&coordinates, &reference)?;
            assert_eq!(report.sample_count, coordinates.len());
            assert_eq!(report.finite_sample_count, coordinates.len());
            assert!((report.normalization - 1.0).abs() < 2.0e-2, "{report:?}");
            assert!(
                (report.second_moment - report.expected_second_moment).abs() < 2.0e-1,
                "{report:?}"
            );

            if reference.center().len() == 6 {
                // The same saved three-channel catalogue must also reproduce
                // the full threshold-subtracted amplitude under explicit MC
                // selection; the reference overlay cannot stand in for this gate.
                let original_settings = integrand.get_settings().clone();
                let SamplingSettings::MultiChanneling(multichanneling) =
                    original_settings.sampling.clone()
                else {
                    panic!("expected summed kite channels")
                };
                let ids = integrand.group_sampling_channel_ids(
                    GroupId(0),
                    &multichanneling.parameterization_settings,
                )?;
                assert_eq!(ids.len(), 3);
                let xs = vec![F(0.19), F(0.27), F(0.61), F(0.39), F(0.72), F(0.58)];
                let summed_sample = Sample::Continuous(F(1.0), xs.clone());
                let summed = integrand
                    .evaluate_samples_raw(
                        EvaluationTarget::Physical(&loaded.model),
                        std::slice::from_ref(&summed_sample),
                        0,
                        false,
                        false,
                        Complex::new_zero(),
                    )?
                    .samples
                    .remove(0);
                let summed_reference =
                    integrand.evaluate_reference_sample_detailed(&summed_sample, &reference)?;
                let mut settings = original_settings.clone();
                settings.sampling =
                    SamplingSettings::DiscreteGraphs(DiscreteGraphSamplingSettings {
                        sample_orientations: false,
                        sampling_type: DiscreteGraphSamplingType::SamplingMultiChanneling(
                            multichanneling,
                        ),
                        ..Default::default()
                    });
                *integrand.get_mut_settings() = settings;
                integrand.warm_up(&loaded.model)?;
                let mut expected = Complex::<F<f64>>::new_zero();
                let mut expected_reference = (0.0, 0.0);
                for channel_id in ids {
                    let sample = Sample::Discrete(
                        F(1.0),
                        0,
                        Some(Box::new(Sample::Discrete(
                            F(1.0),
                            channel_id.0,
                            Some(Box::new(Sample::Continuous(F(1.0), xs.clone()))),
                        ))),
                    );
                    let result = integrand
                        .evaluate_samples_raw(
                            EvaluationTarget::Physical(&loaded.model),
                            std::slice::from_ref(&sample),
                            0,
                            false,
                            false,
                            Complex::new_zero(),
                        )?
                        .samples
                        .remove(0);
                    expected += result.integrand_result * result.parameterization_jacobian.unwrap();
                    let result =
                        integrand.evaluate_reference_sample_detailed(&sample, &reference)?;
                    let jacobian = result.evaluation.parameterization_jacobian.unwrap().0;
                    expected_reference.0 += result.evaluation.integrand_result.re.0 * jacobian;
                    expected_reference.1 += result.moments.second_moment.0 * jacobian;
                }
                let actual = summed.integrand_result * summed.parameterization_jacobian.unwrap();
                let scale = expected.re.0.abs() + expected.im.0.abs();
                assert!(scale > 1.0e-18 && scale.is_finite());
                assert!(
                    (actual.re.0 - expected.re.0).abs() + (actual.im.0 - expected.im.0).abs()
                        < 1.0e-9 * scale
                );
                let jacobian = summed_reference
                    .evaluation
                    .parameterization_jacobian
                    .unwrap()
                    .0;
                for (actual, expected) in [
                    (
                        summed_reference.evaluation.integrand_result.re.0 * jacobian,
                        expected_reference.0,
                    ),
                    (
                        summed_reference.moments.second_moment.0 * jacobian,
                        expected_reference.1,
                    ),
                ] {
                    assert!((actual - expected).abs() < 1.0e-10 * expected.abs().max(1.0));
                }
            }

            // The loaded-state command uses the real sampling/training grids,
            // worker clones, native target and complex statistics. Re and Im
            // are normalization and normalized raw moment, not physical phases.
            std::thread::scope(|scope| {
                std::thread::Builder::new()
                    .stack_size(64 * 1024 * 1024)
                    .spawn_scoped(scope, || -> Result<()> {
                        use crate::commands::integrate::Integrate;
                        use gammalooprs::integrands::Integrand;
                        use gammalooprs::integrate::{
                            havana_integrate, slot_workspace_path, workspace_manifest_path,
                            workspace_state_path, HavanaIntegrateRequest, IntegrationSlot,
                            IntegrationState, IntegrationStatusKind, IntegrationWorkspaceManifest,
                            IterationBatchingSettings, SamplingCorrelationMode, SlotMeta,
                            WorkspaceSnapshotControl,
                        };
                        use gammalooprs::utils::serde_utils::SmartSerde;
                        use symbolica::numerical_integration::{Grid, MonteCarloRng};

                        let process = loaded.process_list.get_integrand_mut(0, "default")?;
                        let settings = process.get_mut_settings();
                        settings.integrator.n_bins = 8;
                        settings.integrator.min_samples_for_update = 4;
                        settings.integrator.n_start = 256;
                        settings.integrator.n_increase = 0;
                        settings.integrator.n_max = 512;
                        settings.integrator.seed = 7331;
                        let mut command = Integrate::from_slots([(ProcessRef::Id(0), "default")]);
                        command.n_cores = Some(2);
                        command.workspace_path = Some(temp.path().join("reference_full"));
                        command.batch_size = Some(64);
                        command.batch_timing = 0.0;
                        // Exercise centered shorthand as well as shifted descriptors.
                        command.reference_gaussian = Some(
                            if process.kind_name() == "amplitude" && reference.center().len() == 3 {
                                GaussianReferenceFunction::new(reference.width(), vec![])?
                            } else {
                                reference.clone()
                            },
                        );
                        let resolved = command
                            .reference_gaussian
                            .as_ref()
                            .unwrap()
                            .for_integrand(process)?;
                        let mut cli = CLISettings::default();
                        cli.state.folder = temp.path().join("saved");
                        cli.session.set_user_requested_read_only_state(true);
                        let source_path = generated_integrand_artifact_path(
                            &cli.state.folder,
                            &loaded.process_list.processes[0],
                            "default",
                        )
                        .join("integrand.bin");
                        let before_source = fs::read(&source_path)?;
                        let full = command.run(&mut loaded, &cli)?;
                        let result = full.result.single_slot().unwrap();
                        assert_eq!(result.integral.neval, 512);
                        assert_eq!(result.target, Some(Complex::new(F(1.0), F(1.0))));
                        for (mean, error) in [
                            (result.integral.result.re.0, result.integral.error.re.0),
                            (result.integral.result.im.0, result.integral.error.im.0),
                        ] {
                            assert!(mean.is_finite() && error.is_finite() && error > 0.0);
                            assert!(
                                (mean - 1.0).abs() < 6.0 * error,
                                "reference mean={mean}, error={error}"
                            );
                        }
                        assert!(full.observables.is_empty());
                        let meta = SlotMeta {
                            process_name: result.process.clone(),
                            integrand_name: result.integrand.clone(),
                        };
                        let manifest = IntegrationWorkspaceManifest::from_file(
                            workspace_manifest_path(&full.workspace_path),
                            "reference manifest",
                        )?;
                        assert_eq!(manifest.reference_gaussians, vec![Some(resolved.clone())]);
                        assert_eq!(
                            manifest.reference_observable_convention.as_deref(),
                            Some(GaussianReferenceFunction::INTEGRATION_CONVENTION)
                        );

                        // Produce a completed first-iteration checkpoint using the same
                        // engine and interrupt hook, then resume it through the CLI owner.
                        let partial = temp.path().join("reference_resume");
                        fs::create_dir_all(slot_workspace_path(&partial, &meta))?;
                        fs::copy(
                            workspace_manifest_path(&full.workspace_path),
                            workspace_manifest_path(&partial),
                        )?;
                        fs::copy(
                            slot_workspace_path(&full.workspace_path, &meta).join("settings.toml"),
                            slot_workspace_path(&partial, &meta).join("settings.toml"),
                        )?;
                        // The command prepared its own copy and left the loaded source
                        // cold; the direct engine call and the draws below need it warm.
                        let process = loaded.process_list.get_integrand_mut(0, "default")?;
                        process.warm_up(&loaded.model)?;
                        let process = process.clone();
                        let settings = process.get_settings().clone();
                        let mut slot = IntegrationSlot::new(
                            meta,
                            settings.clone(),
                            loaded.model.clone(),
                            Integrand::ProcessIntegrand(Box::new(process)),
                            Some(Complex::new(F(1.0), F(1.0))),
                        );
                        slot.reference_gaussian = Some(resolved.clone());
                        let stopped = havana_integrate(
                            HavanaIntegrateRequest {
                                slots: vec![slot],
                                sampling_correlation_mode: SamplingCorrelationMode::Correlated,
                                n_cores: 2,
                                state: None,
                                workspace: Some(partial.clone()),
                                output_control: WorkspaceSnapshotControl::default(),
                                batching: IterationBatchingSettings {
                                    batch_size: Some(64),
                                    batch_timing_seconds: 0.0,
                                    ..Default::default()
                                },
                                view_options: command.build_render_options(&[settings], false),
                            },
                            |status| {
                                if status.kind() == IntegrationStatusKind::Iteration {
                                    gammalooprs::request_interrupt();
                                }
                                Ok(())
                            },
                        );
                        gammalooprs::clear_interrupt_request();
                        stopped?;
                        let bytes = fs::read(workspace_state_path(&partial))?;
                        let (checkpoint, _): (IntegrationState, usize) =
                            bincode::decode_from_slice(&bytes, bincode::config::standard())?;
                        assert_eq!(checkpoint.iter, 1);
                        assert_eq!(checkpoint.num_points, 256);
                        // A draw from the trained checkpoint proves that both observables
                        // retain actual non-unit grid probabilities exactly once.
                        let serialized = serde_json::to_value(&checkpoint)?;
                        let mut grid: Grid<F<f64>> = serde_json::from_value(
                            serialized["sampling_states"][0]["grid"].clone(),
                        )?;
                        let mut rng = MonteCarloRng::new(42, 0);
                        let mut point = Sample::new();
                        grid.sample(&mut rng, &mut point);
                        assert!((point.get_weight().0 - 1.0).abs() > 1.0e-6);
                        let process = loaded.process_list.get_integrand_mut(0, "default")?;
                        let detailed =
                            process.evaluate_reference_sample_detailed(&point, &resolved)?;
                        let pair = process
                            .evaluate_samples_raw(
                                EvaluationTarget::Reference(&resolved),
                                &[point.clone()],
                                0,
                                false,
                                false,
                                Complex::new_zero(),
                            )?
                            .samples
                            .remove(0);
                        assert_eq!(pair.integrator_weight, point.get_weight());
                        assert!(
                            (pair.integrand_result.re.0
                                - detailed.evaluation.integrand_result.re.0)
                                .abs()
                                < 1.0e-12
                        );
                        assert!(
                            (pair.integrand_result.im.0
                                - detailed.moments.second_moment.0
                                    / resolved.expected_second_moment::<f64>().0)
                                .abs()
                                < 1.0e-12
                        );

                        command.workspace_path = Some(partial.clone());
                        let resumed = command.run(&mut loaded, &cli)?;
                        let actual = &resumed.result.single_slot().unwrap().integral;
                        assert_eq!(actual.neval, result.integral.neval);
                        assert_eq!(actual.result, result.integral.result);
                        assert_eq!(actual.error, result.integral.error);
                        assert_eq!(fs::read(&source_path)?, before_source);
                        // A mismatch must fail before saved settings are restored.
                        loaded
                            .process_list
                            .get_integrand_mut(0, "default")?
                            .get_mut_settings()
                            .integrator
                            .seed = 19;
                        let mut physical = command.clone();
                        physical.reference_gaussian = None;
                        let unchanged = fs::read(workspace_state_path(&partial))?;
                        assert!(physical
                            .run(&mut loaded, &cli)
                            .unwrap_err()
                            .to_string()
                            .contains("physical/reference"));
                        assert_eq!(
                            loaded
                                .process_list
                                .get_integrand_mut(0, "default")?
                                .get_settings()
                                .integrator
                                .seed,
                            19
                        );
                        assert_eq!(fs::read(workspace_state_path(&partial))?, unchanged);
                        command.target = vec!["1,2".into()];
                        assert!(command
                            .run(&mut loaded, &cli)
                            .unwrap_err()
                            .to_string()
                            .contains("contradictory"));
                        Ok(())
                    })?
                    .join()
                    .unwrap()
            })?;
        }
        Ok(())
    }

    /// Every model handle held by graphs of the state: see
    /// [`ProcessList::process_graphs`] for the holders.
    fn held_graph_models(state: &State) -> Vec<Arc<Model>> {
        state
            .process_list
            .processes
            .iter()
            .flat_map(ProcessList::process_graphs)
            .map(|graph| Arc::clone(&graph.model))
            .collect()
    }

    fn assert_graphs_share_session_model(state: &State) {
        let shared = state.shared_graph_model();
        let models = held_graph_models(state);
        assert!(models.len() >= 4, "{} graph handles", models.len());
        for model in models {
            assert!(Arc::ptr_eq(&model, &shared), "graphs must share one model");
            assert_eq!(model.fingerprint(), state.model.fingerprint());
        }
    }

    fn card_entries(state: &State) -> BTreeMap<String, Complex<F<f64>>> {
        state
            .model_parameters
            .iter()
            .map(|(name, value)| (name.to_string(), *value))
            .collect()
    }

    fn card_with(state: &State, name: &str, value: f64) -> InputParamCard<F<f64>> {
        let mut card = state.model_parameters.clone();
        card.insert(UFOSymbol::from(name), Complex::new_re(F(value)));
        card
    }

    fn model_value(model: &Model, name: &str) -> f64 {
        model.parameter(name).unwrap().value.unwrap().re
    }

    fn evaluate_first_sample(state: &mut State, name: &str) -> Result<Complex<F<f64>>> {
        let model = state.resolve_model_for_integrand(0, name)?;
        let integrand = state.process_list.get_integrand_mut(0, name)?;
        integrand.warm_up(&model)?;
        let result = integrand.evaluate_samples_raw(
            EvaluationTarget::Physical(&model),
            &[Sample::Continuous(F(1.0), vec![F(0.27), F(0.36), F(0.71)])],
            0,
            false,
            false,
            Complex::new_zero(),
        )?;
        Ok(result.samples[0].integrand_result)
    }

    fn close(a: &Complex<F<f64>>, b: &Complex<F<f64>>) -> bool {
        let scale = a.re.0.abs().max(a.im.0.abs()).max(1e-300);
        ((a.re.0 - b.re.0).abs() + (a.im.0 - b.im.0).abs()) / scale < 1e-12
    }

    fn cheap_generation_settings(check_esurface_at_generation: bool) -> Result<GlobalSettings> {
        let mut global: GlobalSettings = toml::from_str(
            r#"
[n_cores]
generate = 1
[generation.uv]
subtract_uv = false
generate_integrated = false
[generation.evaluator]
compile = false
summed = false
iterative_orientation_optimization = false
"#,
        )?;
        let thresholds = &mut global.generation.threshold_subtraction;
        thresholds.enable_thresholds = true;
        thresholds.check_esurface_at_generation = check_esurface_at_generation;
        Ok(global)
    }

    fn import_into(state: &mut State, graphs: Vec<Graph>, process: &str, name: &str) -> Result<()> {
        state.import_graphs(
            graphs,
            GraphImportOptions {
                process_name: Some(process.into()),
                process_id: None,
                process_definition: None,
                integrand_name: Some(name.into()),
                overwrite: false,
                append: false,
            },
        )
    }

    /// The scalar bubble generated twice, as integrands "plain" and
    /// "overlaid"; the latter overrides `mass_scalar_1` in its settings.
    fn generated_scalar_bubble_pair() -> Result<(State, f64)> {
        test_initialise()?;
        let mut state = State::new_test();
        state.model = load_generic_model("scalars");
        state.model_parameters = state.model.default_param_card();
        let graphs = Graph::from_dot_path(
            crate::test_workspace_root().join("tests/resources/graphs/scalar_bubble.dot"),
            &state.model,
        )?;
        for name in ["plain", "overlaid"] {
            import_into(&mut state, graphs.clone(), "scalar_bubble", name)?;
        }
        let runtime: RuntimeSettings = toml::from_str(
            r#"
[kinematics]
e_cm = 2.0
[kinematics.externals]
type = "constant"
[kinematics.externals.data]
momenta = [[0.5, 0.2, 0.3, 0.1], "dependent"]
helicities = [0, 0]
"#,
        )?;
        state.generate_integrands(&cheap_generation_settings(false)?, (&runtime).into())?;
        assert_graphs_share_session_model(&state);

        let overlay_mass = state.model_parameters[&UFOSymbol::from("mass_scalar_1")]
            .re
            .0
            + 0.25;
        state
            .process_list
            .get_integrand_mut(0, "overlaid")?
            .get_mut_settings()
            .model
            .external_parameters
            .insert("mass_scalar_1".into(), (F(overlay_mass), F(0.0)));
        Ok((state, overlay_mass))
    }

    #[test]
    fn numeric_model_replacement_rebinds_graphs_and_preserves_overlays() -> Result<()> {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let temp = tempdir()?;
        let (mut state, overlay_mass) = generated_scalar_bubble_pair()?;
        let mass = UFOSymbol::from("mass_scalar_1");
        let plain_before = evaluate_first_sample(&mut state, "plain")?;
        let overlaid_before = evaluate_first_sample(&mut state, "overlaid")?;
        assert!(
            !close(&plain_before, &overlaid_before),
            "the overlay must matter"
        );

        // Import the same records with a genuinely different mass.
        let new_mass = state.model_parameters[&mass].re.0 + 0.5;
        let mut changed = state.model.clone();
        changed.apply_param_card(&card_with(&state, "mass_scalar_1", new_mass))?;
        assert_eq!(
            changed.structure_fingerprint(),
            state.model.structure_fingerprint()
        );
        let model_path = temp.path().join("scalars_heavier.json");
        fs::write(&model_path, changed.to_json()?)?;
        let previous = state.shared_graph_model();
        state.import_model(&model_path)?;

        assert_eq!(state.model_parameters[&mass].re.0, new_mass);
        assert_eq!(model_value(&state.model, "mass_scalar_1"), new_mass);
        assert_graphs_share_session_model(&state);
        assert_eq!(
            Arc::strong_count(&previous),
            1,
            "no graph holder may keep the replaced model"
        );
        assert_eq!(
            state
                .process_list
                .get_integrand_mut(0, "overlaid")?
                .get_settings()
                .model
                .external_parameters["mass_scalar_1"],
            (F(overlay_mass), F(0.0))
        );
        let plain_after = evaluate_first_sample(&mut state, "plain")?;
        let overlaid_after = evaluate_first_sample(&mut state, "overlaid")?;
        assert!(
            !close(&plain_after, &plain_before),
            "the new mass must be used"
        );
        assert!(
            close(&overlaid_after, &overlaid_before),
            "the per-integrand overlay must still win"
        );

        let folder = temp.path().join("state");
        state.save(&folder, true, false)?;
        let mut loaded = State::load(folder, None, None)?;
        loaded.activate_loaded_integrand_backends(false)?;
        assert_eq!(loaded.model_parameters[&mass].re.0, new_mass);
        assert_graphs_share_session_model(&loaded);
        assert!(close(
            &evaluate_first_sample(&mut loaded, "plain")?,
            &plain_after
        ));
        assert!(close(
            &evaluate_first_sample(&mut loaded, "overlaid")?,
            &overlaid_after
        ));
        Ok(())
    }

    #[test]
    fn saved_integrand_keeps_its_generated_complex_inputs() -> Result<()> {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        test_initialise()?;
        let runtime: RuntimeSettings = toml::from_str(
            r#"
[kinematics]
e_cm = 2.0
[kinematics.externals]
type = "constant"
[kinematics.externals.data]
momenta = [[0.5, 0.2, 0.3, 0.1], "dependent"]
helicities = [0, 0]
"#,
        )?;
        // The model declares `lam` real; its generation value may still be complex.
        let real = Complex::new_re(F(2.0));
        let complex = Complex::new(F(0.5), F(0.75));
        let lam = UFOSymbol::from("lam");
        let set_lam = |state: &mut State, value: Complex<F<f64>>| {
            let mut card = state.model_parameters.clone();
            card.insert(lam, value);
            state.replace_model(state.model.clone(), card)
        };
        for generated in [complex, real] {
            let temp = tempdir()?;
            let mut state = State::new_test();
            state.model = load_generic_model("scalars");
            state.model_parameters = state.model.default_param_card();
            set_lam(&mut state, generated)?;
            let graphs = Graph::from_dot(
                &include_str!("../../../tests/resources/graphs/scalar_bubble.dot").replacen(
                    r#"num = "1";"#,
                    r#"num = "UFO::lam";"#,
                    1,
                ),
                &state.model,
            )?;
            import_into(&mut state, graphs, "scalar_bubble", "default")?;
            state.generate_integrands(&cheap_generation_settings(false)?, (&runtime).into())?;
            let at_generation = evaluate_first_sample(&mut state, "default")?;

            set_lam(&mut state, real)?;
            let at_real = evaluate_first_sample(&mut state, "default")?;
            let folder = temp.path().join("state");
            state.save(&folder, true, false)?;
            let mut loaded = State::load(folder, None, None)?;
            loaded.activate_loaded_integrand_backends(false)?;
            assert!(close(
                &evaluate_first_sample(&mut loaded, "default")?,
                &at_real
            ));

            let restored = set_lam(&mut loaded, complex);
            if generated == complex {
                restored?;
                assert!(!close(&at_generation, &at_real));
                assert!(close(
                    &evaluate_first_sample(&mut loaded, "default")?,
                    &at_generation
                ));
            } else {
                let error = format!("{:?}", restored.unwrap_err());
                assert!(error.contains("Regenerate the state"), "{error}");
                assert!(close(
                    &evaluate_first_sample(&mut loaded, "default")?,
                    &at_real
                ));
            }
        }
        Ok(())
    }

    #[test]
    fn computed_card_entries_are_checked_and_not_kept() -> Result<()> {
        test_initialise()?;
        let mut state = State::new_test();
        state.model = load_generic_model("sm");
        state.model_parameters = state.model.default_param_card();
        let alpha = UFOSymbol::from("aEW");
        // Nothing computes `CKM3x3`: it has a value and no expression.
        state.model_parameters = card_with(&state, "CKM3x3", 0.5);
        let inputs = card_entries(&state).len();

        let mut card = card_with(&state, "aEWM1", 128.0);
        card.insert(alpha, Complex::new_re(F(1.0 / 128.0)));
        state.replace_model(state.model.clone(), card)?;
        assert_eq!(card_entries(&state).len(), inputs);
        assert!(!state.model_parameters.contains_key(&alpha));
        // The next change meets no value of the card before it.
        state.replace_model(state.model.clone(), card_with(&state, "aEWM1", 64.0))?;
        assert_eq!(model_value(&state.model, "aEW"), 1.0 / 64.0);
        assert_eq!(model_value(&state.model, "CKM3x3"), 0.5);

        let model = state.model.fingerprint();
        let card = card_entries(&state);
        let error = state
            .replace_model(state.model.clone(), card_with(&state, "aEW", 0.5))
            .expect_err("the model computes another value");
        let error = format!("{error:?}");
        assert!(
            error.contains("'aEW'") && error.contains("the state is unchanged"),
            "{error}"
        );
        assert_eq!(state.model.fingerprint(), model);
        assert_eq!(card_entries(&state), card);

        let temp = tempdir()?;
        for (name, value) in [("right", 1.0 / 64.0), ("wrong", 0.5)] {
            let folder = temp.path().join(name);
            state.save(&folder, true, false)?;
            card_with(&state, "aEW", value).to_file(folder.join("model_parameters.json"), true)?;
            match State::load(folder, None, None) {
                Ok(loaded) => {
                    assert_eq!(name, "right");
                    assert_eq!(card_entries(&loaded), card);
                }
                Err(error) => {
                    assert_eq!(name, "wrong", "{error:?}");
                    let error = format!("{error:#}");
                    for part in ["'aEW'", "model_parameters.json", "remove this entry"] {
                        assert!(error.contains(part), "{error}");
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn replace_model_applies_the_card_to_the_model_it_stores() -> Result<()> {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let temp = tempdir()?;
        let (mut state, _) = generated_scalar_bubble_pair()?;
        let before = evaluate_first_sample(&mut state, "plain")?;
        let new_mass = model_value(&state.model, "mass_scalar_1") + 0.5;
        let card = card_with(&state, "mass_scalar_1", new_mass);
        let mut expected = state.model.clone();
        expected.apply_param_card(&card)?;
        let previous = state.shared_graph_model();
        let stored_kinematics = |state: &mut State| -> Result<GenerationKinematics> {
            Ok(GenerationKinematics::new(
                &state
                    .process_list
                    .get_integrand_mut(0, "plain")?
                    .get_settings()
                    .kinematics,
            ))
        };
        let kinematics_before = stored_kinematics(&mut state)?;

        // The old model with a new card: the card wins.
        state.replace_model(state.model.clone(), card)?;
        // The generated physical point stays explicit; no defaults are recomputed
        // from the new masses.
        assert_eq!(stored_kinematics(&mut state)?, kinematics_before);
        assert_eq!(model_value(&state.model, "mass_scalar_1"), new_mass);
        assert_eq!(state.model.fingerprint(), expected.fingerprint());
        assert_eq!(
            state.model_parameters[&UFOSymbol::from("mass_scalar_1")]
                .re
                .0,
            new_mass
        );
        assert_graphs_share_session_model(&state);
        assert_eq!(Arc::strong_count(&previous), 1);
        let after = evaluate_first_sample(&mut state, "plain")?;
        assert!(!close(&after, &before), "the new card value must be used");

        let folder = temp.path().join("state");
        state.save(&folder, true, false)?;
        let mut loaded = State::load(folder, None, None)?;
        loaded.activate_loaded_integrand_backends(false)?;
        // Saved cards and models round-trip every f64 bit-exactly (see
        // `saved_parameter_cards_round_trip_every_f64_bit_exactly`), so the
        // stored model, the card and the kinematics all come back identical.
        assert_eq!(loaded.model.fingerprint(), state.model.fingerprint());
        assert_eq!(model_value(&loaded.model, "mass_scalar_1"), new_mass);
        assert_eq!(card_entries(&loaded), card_entries(&state));
        assert_graphs_share_session_model(&loaded);
        assert!(close(&evaluate_first_sample(&mut loaded, "plain")?, &after));
        assert_eq!(stored_kinematics(&mut loaded)?, kinematics_before);
        Ok(())
    }

    #[test]
    fn grouped_threshold_amplitude_keeps_every_holder_on_the_session_model() -> Result<()> {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        test_initialise()?;
        let temp = tempdir()?;
        let mut state = State::new_test();
        state.model = load_generic_model("scalars");
        state.model_parameters = state.model.default_param_card();
        let mut graphs = Vec::new();
        for (name, group, loop_edge) in [
            ("grouped_master", "group_id=0 is_group_master=true", 0),
            ("grouped_member", "group_id=0", 1),
        ] {
            let (first, second) = if loop_edge == 0 {
                ("", " lmb_id=0")
            } else {
                (" lmb_id=0", "")
            };
            graphs.extend(Graph::from_dot(
                &format!(
                    "digraph {name} {{
                        graph [{group}]
                        edge [particle=scalar_0]
                        node [num=1]
                        e [style=invis]
                        e -> A:0 [id=3 particle=scalar_2]
                        B:1 -> e [id=2 particle=scalar_2]
                        A -> B [id=1{first}]
                        A -> B [id=0{second}]
                    }}"
                ),
                &state.model,
            )?);
        }
        import_into(&mut state, graphs, "grouped", "default")?;
        let runtime: RuntimeSettings = toml::from_str(
            r#"
[kinematics]
e_cm = 4.0
[kinematics.externals]
type = "constant"
[kinematics.externals.data]
momenta = [[4.0, 0.0, 0.0, 0.0], "dependent"]
helicities = [0, 0]
"#,
        )?;
        state.generate_integrands(&cheap_generation_settings(false)?, (&runtime).into())?;
        let ProcessCollection::Amplitudes(amplitudes) = &state.process_list.processes[0].collection
        else {
            unreachable!("grouped bubbles are amplitudes")
        };
        assert!(
            amplitudes["default"]
                .graphs
                .iter()
                .any(|graph| graph.derived_data.multi_channeling_setup.is_some()),
            "the derived multi-channeling holders must be exercised"
        );
        assert_graphs_share_session_model(&state);

        let previous = state.shared_graph_model();
        let new_mass = model_value(&state.model, "mass_scalar_1") + 0.5;
        state.replace_model(
            state.model.clone(),
            card_with(&state, "mass_scalar_1", new_mass),
        )?;
        assert_graphs_share_session_model(&state);
        assert_eq!(Arc::strong_count(&previous), 1);

        let folder = temp.path().join("state");
        state.save(&folder, true, false)?;
        let loaded = State::load(folder, None, None)?;
        assert_graphs_share_session_model(&loaded);
        assert_eq!(model_value(&loaded.model, "mass_scalar_1"), new_mass);
        Ok(())
    }

    /// The two-loop scalar self-energy cross section imported, ungenerated,
    /// as integrand "default" of each of `processes`.
    fn threshold_cross_section_state(processes: &[&str]) -> Result<State> {
        test_initialise()?;
        let mut state = State::new_test();
        state.model = Model::from_json(include_str!(
            "../../../assets/models/json/scalars/scalars_2p_3p.json"
        ))?;
        state.model_parameters = state.model.default_param_card();
        let mut graphs = Graph::from_dot(
            include_str!("../../../tests/resources/graphs/mass_approach_scalar_self_energy.dot"),
            &state.model,
        )?;
        graphs.truncate(1);
        for process in processes {
            import_into(&mut state, graphs.clone(), process, "default")?;
        }
        Ok(state)
    }

    /// The two-loop scalar self-energy cross section, generated with
    /// thresholds and the given generation-time existence check.
    fn generated_threshold_cross_section(check_esurface_at_generation: bool) -> Result<State> {
        let mut state = threshold_cross_section_state(&["self_energy"])?;
        state.generate_integrands(
            &cheap_generation_settings(check_esurface_at_generation)?,
            (&RuntimeSettings::default()).into(),
        )?;
        let point = state
            .recorded_generation_point(0, "default")
            .expect("State generation records the generation point");
        assert_eq!(point.depends_on_model_values, check_esurface_at_generation);
        assert_graphs_share_session_model(&state);
        Ok(state)
    }

    #[test]
    fn graph_selection_defers_saved_artifact_removal_until_explicit_save() -> Result<()> {
        let _guard = LOG_TEST_MUTEX.lock().unwrap();
        let mut state = generated_threshold_cross_section(false)?;
        let folder = tempdir()?;
        state.save(folder.path(), true, false)?;
        let reader = StateMetadataReader::open(folder.path())?;
        let lease = StateReadGuard::acquire(folder.path())?;
        let process = &state.process_list.processes[0];
        let artifact = generated_integrand_artifact_path(folder.path(), process, "default");
        let summary = integrand_generation_summary_path(folder.path(), process, "default");
        assert!(artifact.is_dir());
        assert!(summary.is_file());
        let graph_name = scalar_bubble_master_graph_name(&state, "default");
        let selection = GraphGroupSelectionSpec::new().with_master_graph_names(vec![graph_name]);
        let selected = state.select_integrand_graph_groups(
            None,
            None,
            &selection,
            &GraphGroupSelectionTarget::in_place(),
            GraphGroupSelectionContext::new(&GenerationSettings::default(), folder.path(), false),
        )?;
        assert!(selected.discarded_generated_integrand);
        assert!(!selected.removed_generated_artifacts);
        assert!(!selected.removed_generation_summary);
        assert!(artifact.is_dir());
        assert!(summary.is_file());
        reader.ensure_current()?;
        reader.verify_integrity()?;
        drop(lease);
        state.save(folder.path(), true, false)?;
        assert!(!artifact.exists());
        assert!(!summary.exists());
        assert!(matches!(
            reader.ensure_current(),
            Err(MetadataError::RevisionMismatch)
        ));
        StateMetadataReader::open(folder.path())?.verify_integrity()?;
        Ok(())
    }

    #[test]
    fn metadata_capture_scopes_generation_point_failures_to_each_integrand() -> Result<()> {
        let _guard = LOG_TEST_MUTEX.lock().unwrap();
        let mut state = threshold_cross_section_state(&["invalid", "valid"])?;
        state.generate_integrands(
            &cheap_generation_settings(true)?,
            (&RuntimeSettings::default()).into(),
        )?;
        state
            .generation_summaries
            .remove(&IntegrandGenerationSummaryKey {
                process_id: 0,
                integrand_name: "default".into(),
            });
        let metadata = StateMetadata::capture(&mut state, CURRENT_STATE_MANIFEST_VERSION)?;
        assert_eq!(
            metadata.processes[0].integrands[0]
                .preparation_requirements
                .len(),
            1
        );
        assert!(metadata.processes[1].integrands[0]
            .preparation_requirements
            .is_empty());
        Ok(())
    }

    /// A generation which fails after installing some integrands must not
    /// leave them with the generation point of their previous build. The
    /// interrupt flag is process-global; nextest runs each test in its own
    /// process.
    #[test]
    fn interrupted_rebuild_cannot_keep_a_stale_generation_point() -> Result<()> {
        struct InterruptAfterBackend;
        impl GenerationProgressObserver for InterruptAfterBackend {
            fn backend_finished(&self, _: GenerationProcessKind, _: &str, _: Duration) {
                request_interrupt();
            }
        }

        let mut state = threshold_cross_section_state(&["first", "second"])?;
        let mut runtime = RuntimeSettings::default();
        state.generate_integrands(&cheap_generation_settings(false)?, (&runtime).into())?;
        let original_energy = runtime.kinematics.e_cm;
        assert!(
            !state
                .recorded_generation_point(0, "default")
                .expect("generation records the point")
                .depends_on_model_values
        );
        runtime.kinematics.e_cm += 0.25;
        let observer = GenerationProgressObserverGuard::set(Arc::new(InterruptAfterBackend));
        let result =
            state.generate_integrands(&cheap_generation_settings(true)?, (&runtime).into());
        drop(observer);
        let problem = result.expect_err("the second build is interrupted");
        assert!(format!("{problem:?}").contains("interrupted"));

        // The first integrand was rebuilt, with the check, at the new energy;
        // the second keeps its previous payload.
        let energy_of = |state: &State, process_id| -> Result<f64> {
            Ok(state
                .process_list
                .get_integrand(process_id, "default")?
                .require_generated()?
                .get_settings()
                .kinematics
                .e_cm)
        };
        assert_eq!(energy_of(&state, 0)?, runtime.kinematics.e_cm);
        assert_eq!(energy_of(&state, 1)?, original_energy);
        let point = state
            .recorded_generation_point(0, "default")
            .expect("a rebuilt integrand keeps a generation point");
        assert!(point.depends_on_model_values);
        assert_eq!(point.kinematics.e_cm, exact_f64(runtime.kinematics.e_cm));
        assert_eq!(
            point,
            &state
                .current_generation_point(&IntegrandGenerationSummaryKey {
                    process_id: 0,
                    integrand_name: "default".to_string(),
                })
                .expect("a generated integrand has a point"),
        );

        // The previous payload is held at its own point, conservatively.
        let second = state
            .recorded_generation_point(1, "default")
            .expect("the previous payload keeps a generation point");
        assert!(second.depends_on_model_values);
        assert_eq!(second.kinematics.e_cm, exact_f64(original_energy));

        // The mass change of the generation-point test is refused, and the
        // state is unchanged.
        let heavy = 10.0 * model_value(&state.model, "mass_scalar_1");
        let card = card_with(&state, "mass_scalar_1", heavy);
        assert!(state.replace_model(state.model.clone(), card).is_err());
        assert_ne!(model_value(&state.model, "mass_scalar_1"), heavy);
        Ok(())
    }

    // Nextest isolates the process-global progress observer and interrupt flag.
    #[test]
    fn first_checked_install_keeps_its_point_after_a_later_failed_preprocess() -> Result<()> {
        struct InterruptAfterBackend;
        impl GenerationProgressObserver for InterruptAfterBackend {
            fn backend_finished(&self, _: GenerationProcessKind, _: &str, _: Duration) {
                request_interrupt();
            }
        }

        struct InterruptSecondPreprocess;
        impl GenerationProgressObserver for InterruptSecondPreprocess {
            fn begin_phase(
                &self,
                phase: GenerationProgressPhase,
                _: GenerationProcessKind,
                process: &str,
                _: &str,
                _: usize,
                _: Option<usize>,
            ) {
                if phase == GenerationProgressPhase::GraphPreprocessing && process == "second" {
                    request_interrupt();
                }
            }
        }

        let mut state = threshold_cross_section_state(&["first", "second"])?;
        let mut runtime = RuntimeSettings::default();
        let energy = runtime.kinematics.e_cm;
        let observer = GenerationProgressObserverGuard::set(Arc::new(InterruptAfterBackend));
        let result =
            state.generate_integrands(&cheap_generation_settings(true)?, (&runtime).into());
        drop(observer);
        assert!(format!(
            "{:?}",
            result.expect_err("the second build was interrupted")
        )
        .contains("interrupted"));
        assert!(state
            .process_list
            .get_integrand(1, "default")?
            .integrand
            .is_none());

        // Preprocessing first completes with the check disabled. The second
        // process interrupts before any unchecked replacement can be built.
        runtime.kinematics.e_cm += 0.25;
        let observer = GenerationProgressObserverGuard::set(Arc::new(InterruptSecondPreprocess));
        let result =
            state.generate_integrands(&cheap_generation_settings(false)?, (&runtime).into());
        drop(observer);
        assert!(
            format!("{:?}", result.expect_err("preprocessing was interrupted"))
                .contains("interrupted")
        );
        assert!(!state.process_list.processes[0].generation_depends_on_model_values());
        let first = state
            .process_list
            .get_integrand(0, "default")?
            .require_generated()?;
        assert_eq!(first.get_settings().kinematics.e_cm, energy);

        let base_mass = model_value(&state.model, "mass_scalar_1");
        let card = card_with(&state, "mass_scalar_1", 10.0 * base_mass);
        let error = state
            .replace_model(state.model.clone(), card)
            .expect_err("the first payload still uses the checked generation point");
        let message = format!("{error:?}");
        assert!(message.contains("mass_scalar_1"), "{message}");
        assert!(message.contains("generation point"), "{message}");
        assert_eq!(model_value(&state.model, "mass_scalar_1"), base_mass);

        let point = state
            .recorded_generation_point(0, "default")
            .expect("the partially completed batch recorded its checked payload");
        assert!(point.depends_on_model_values);
        assert_eq!(point.kinematics.e_cm, exact_f64(energy));

        let temp = tempdir()?;
        let folder = temp.path().join("state");
        state.save(&folder, true, false)?;
        let loaded = State::load(folder, None, None)?;
        assert_eq!(
            loaded.recorded_generation_point(0, "default"),
            state.recorded_generation_point(0, "default")
        );
        Ok(())
    }

    #[test]
    fn duplicates_keep_the_original_generation_point() -> Result<()> {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let temp = tempdir()?;
        let mut state = generated_threshold_cross_section(true)?;
        state.duplicate_integrand(
            Some(&ProcessRef::Name("self_energy".into())),
            Some(&"default".to_string()),
            "self_energy_copy",
            "copy",
        )?;
        let original = state.recorded_generation_point(0, "default").cloned();
        assert!(original.is_some());
        assert_eq!(
            state.recorded_generation_point(1, "copy").cloned(),
            original
        );

        let folder = temp.path().join("state");
        state.save(&folder, true, false)?;
        let loaded = State::load(folder.clone(), None, None)?;
        assert_eq!(
            loaded.recorded_generation_point(0, "default").cloned(),
            original
        );
        assert_eq!(
            loaded.recorded_generation_point(1, "copy").cloned(),
            original
        );

        // A changed point is refused for the duplicate as for the original.
        let heavy = 10.0 * model_value(&loaded.model, "mass_scalar_1");
        let card = card_with(&loaded, "mass_scalar_1", heavy);
        for (process_id, name) in [(0, "default"), (1, "copy")] {
            let settings = loaded
                .process_list
                .get_integrand(process_id, name)?
                .require_generated()?
                .get_settings();
            let error = loaded
                .ensure_generation_point_kept(process_id, name, &loaded.model, &card, settings)
                .expect_err("the duplicate was generated at the original point");
            assert!(
                format!("{error:?}").contains("regenerate"),
                "{name}: {error:?}"
            );
        }
        card.to_file(folder.join("model_parameters.json"), true)?;
        assert!(load_error(&folder).contains("no longer matches its generation point"));
        Ok(())
    }

    #[test]
    fn value_dependent_copies_only_join_value_dependent_processes() -> Result<()> {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let temp = tempdir()?;
        let mut state = threshold_cross_section_state(&["independent", "dependent"])?;
        let runtime = RuntimeSettings::default();
        for (process_id, check_esurface_at_generation) in [(0, false), (1, true)] {
            state.generate_integrand(
                &cheap_generation_settings(check_esurface_at_generation)?,
                (&runtime).into(),
                process_id,
                None,
            )?;
        }
        let dependent = ProcessRef::Name("dependent".into());
        let source = "default".to_string();

        // Into the process whose history records value-independent
        // generation, the copy is refused before anything changes.
        let names_before = |state: &State| -> Vec<Vec<String>> {
            state
                .process_list
                .processes
                .iter()
                .map(|process| {
                    process
                        .collection
                        .get_integrand_names()
                        .into_iter()
                        .map(str::to_owned)
                        .collect()
                })
                .collect()
        };
        let before = names_before(&state);
        let summaries_before = state.generation_summaries.len();
        let error = state
            .duplicate_integrand(Some(&dependent), Some(&source), "independent", "copy")
            .expect_err("the copy would lose its dependence without its summary");
        assert!(
            format!("{error:?}").contains("Cannot copy integrand"),
            "{error:?}"
        );
        assert_eq!(names_before(&state), before);
        assert_eq!(state.generation_summaries.len(), summaries_before);

        // Into the dependent process itself and into a new process (which
        // inherits the source's history), the copy is accepted.
        state.duplicate_integrand(Some(&dependent), Some(&source), "dependent", "copy")?;
        state.duplicate_integrand(Some(&dependent), Some(&source), "dependent_copy", "copy")?;
        assert!(state
            .recorded_generation_point(1, "copy")
            .is_some_and(|point| point.depends_on_model_values));
        assert!(state
            .recorded_generation_point(2, "copy")
            .is_some_and(|point| point.depends_on_model_values));

        // Without its summary on disk, each copy is refused at load because
        // its process still records value-dependent generation.
        let folder = temp.path().join("state");
        state.save(&folder, true, false)?;
        State::load(folder.clone(), None, None)?;
        for process_id in [1, 2] {
            fs::remove_file(integrand_generation_summary_path(
                &folder,
                &state.process_list.processes[process_id],
                "copy",
            ))?;
            let error = load_error(&folder);
            assert!(
                error.contains("generation point was not recorded"),
                "{error}"
            );
            assert!(error.contains("'copy'"), "{error}");
            // Restore it for the next copy.
            state.save(&folder, true, false)?;
        }
        Ok(())
    }

    #[test]
    fn constant_internal_parameters_are_generation_inputs() -> Result<()> {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        test_initialise()?;
        // The scalars model with `mass_scalar_1` turned into an internal
        // numeric constant (a value without an expression), scaled by `scale`.
        let constant_mass_model = |scale: f64| -> Result<Model> {
            let mut definition: JsonValue =
                serde_json::from_str(&load_generic_model("scalars").to_json()?)?;
            let mass = definition["parameters"]
                .as_array_mut()
                .and_then(|parameters| {
                    parameters
                        .iter_mut()
                        .find(|parameter| parameter["name"] == "mass_scalar_1")
                })
                .ok_or_else(|| eyre!("the scalars model defines mass_scalar_1"))?;
            mass["nature"] = "internal".into();
            mass["expression"] = JsonValue::Null;
            let value = mass["value"][0]
                .as_f64()
                .ok_or_else(|| eyre!("mass_scalar_1 has a real value"))?;
            mass["value"][0] = (value * scale + (scale - 1.0)).into();
            Ok(Model::from_json(&serde_json::to_string(&definition)?)?)
        };
        let mut state = State::new_test();
        state.model = constant_mass_model(1.0)?;
        state.model_parameters = state.model.default_param_card();
        assert!(!state
            .model_parameters
            .contains_key(&UFOSymbol::from("mass_scalar_1")));
        let graphs = Graph::from_dot_path(
            crate::test_workspace_root().join("tests/resources/graphs/scalar_bubble.dot"),
            &state.model,
        )?;
        import_into(&mut state, graphs, "bubble", "default")?;
        let runtime: RuntimeSettings = toml::from_str(
            r#"
[kinematics]
e_cm = 2.0
[kinematics.externals]
type = "constant"
[kinematics.externals.data]
momenta = [[0.5, 0.2, 0.3, 0.1], "dependent"]
helicities = [0, 0]
"#,
        )?;
        state.generate_integrands(&cheap_generation_settings(true)?, (&runtime).into())?;
        assert!(state
            .recorded_generation_point(0, "default")
            .is_some_and(|point| point.input_parameters.contains_key("mass_scalar_1")));

        // Unchanged: accepted. A changed constant of the same structure: refused.
        state.replace_model(constant_mass_model(1.0)?, state.model_parameters.clone())?;
        let heavier = constant_mass_model(10.0)?;
        assert_eq!(
            heavier.structure_fingerprint(),
            state.model.structure_fingerprint()
        );
        let error = state
            .replace_model(heavier, state.model_parameters.clone())
            .expect_err("the constant mass decided the generation");
        let error = format!("{error:?}");
        assert!(error.contains("mass_scalar_1"), "{error}");
        assert!(error.contains("regenerate"), "{error}");

        // The same constant change as a model override at load is refused too.
        let temp = tempdir()?;
        let folder = temp.path().join("state");
        state.save(&folder, true, false)?;
        let override_path = temp.path().join("heavier.json");
        fs::write(&override_path, constant_mass_model(10.0)?.to_json()?)?;
        let error = match State::load(folder, Some(override_path), None) {
            Ok(_) => panic!("a changed constant mass must not load silently"),
            Err(error) => format!("{error:?}"),
        };
        assert!(
            error.contains("no longer matches its generation point"),
            "{error}"
        );
        assert!(error.contains("mass_scalar_1"), "{error}");
        Ok(())
    }

    #[test]
    fn effective_external_values_count_however_the_card_is_written() -> Result<()> {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let mut state = threshold_cross_section_state(&["self_energy"])?;
        // Generate with an empty card: the model's own values are the point.
        state.model_parameters = InputParamCard::new();
        state.generate_integrands(
            &cheap_generation_settings(true)?,
            (&RuntimeSettings::default()).into(),
        )?;
        let mass = model_value(&state.model, "mass_scalar_1");

        // A same-structure model with another external mass and again an
        // empty card is a different point.
        let mut heavier = state.model.clone();
        heavier.apply_param_card(&card_with(&state, "mass_scalar_1", 10.0 * mass))?;
        let _error = state
            .replace_model(heavier, InputParamCard::new())
            .expect_err("the effective mass changes");
        assert_eq!(model_value(&state.model, "mass_scalar_1"), mass);

        // The unchanged model, with an empty or a complete card, is the same point.
        state.replace_model(state.model.clone(), InputParamCard::new())?;
        state.replace_model(state.model.clone(), state.model.default_param_card())?;
        assert_eq!(model_value(&state.model, "mass_scalar_1"), mass);
        Ok(())
    }

    #[test]
    fn generation_time_threshold_checks_refuse_a_runtime_model_overlay() -> Result<()> {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        for check_esurface_at_generation in [true, false] {
            let mut state = threshold_cross_section_state(&["self_energy"])?;
            let mut runtime = RuntimeSettings::default();
            let overlay = 2.0 * model_value(&state.model, "mass_scalar_1");
            runtime
                .model
                .external_parameters
                .insert("mass_scalar_1".into(), (F(overlay), F(0.0)));
            let result = state.generate_integrands(
                &cheap_generation_settings(check_esurface_at_generation)?,
                (&runtime).into(),
            );
            let generated = state
                .process_list
                .get_integrand(0, "default")?
                .integrand
                .is_some();
            if check_esurface_at_generation {
                let error = format!(
                    "{:?}",
                    result.expect_err("decisions would use the raw mass")
                );
                assert!(error.contains("runtime model overlay"), "{error}");
                assert!(!generated, "nothing may be built");
                assert!(state.generation_summary(0, "default").is_none());
            } else {
                result?;
                assert!(generated);
                assert_eq!(
                    state
                        .process_list
                        .get_integrand(0, "default")?
                        .require_generated()?
                        .get_settings()
                        .model
                        .external_parameters["mass_scalar_1"],
                    (F(overlay), F(0.0))
                );
            }
        }
        Ok(())
    }

    #[test]
    fn generation_kinematics_ignore_display_defaults_and_caches() -> Result<()> {
        let mut kinematics = RuntimeSettings::default().kinematics;
        // The value whose display serialization is skipped by default.
        kinematics.e_cm = 64.0;
        let point = GenerationKinematics::new(&kinematics);
        {
            let _show_defaults = ShowDefaultsGuard::new(true);
            assert_eq!(GenerationKinematics::new(&kinematics), point);
        }
        let mut cached = kinematics.clone();
        let Externals::Constant { f_64_cache, .. } = &mut cached.externals;
        *f_64_cache = Some(Default::default());
        assert_ne!(cached, kinematics, "the transient cache is populated");
        assert_eq!(GenerationKinematics::new(&cached), point);

        // Non-finite values are encoded by their bits and round-trip exactly.
        let mut points = Vec::new();
        for e_cm in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 64.0] {
            kinematics.e_cm = e_cm;
            let encoded = GenerationKinematics::new(&kinematics);
            let reloaded: GenerationKinematics =
                serde_json::from_str(&serde_json::to_string(&encoded)?)?;
            assert_eq!(reloaded, encoded);
            points.push(encoded);
        }
        for (index, point) in points.iter().enumerate() {
            for other in &points[index + 1..] {
                assert_ne!(point, other);
            }
        }
        Ok(())
    }

    #[test]
    fn a_model_override_at_load_is_compared_by_effective_values() -> Result<()> {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let temp = tempdir()?;
        let mut state = threshold_cross_section_state(&["self_energy"])?;
        // An empty card: the masses come from the model alone.
        state.model_parameters = InputParamCard::new();
        state.generate_integrands(
            &cheap_generation_settings(true)?,
            (&RuntimeSettings::default()).into(),
        )?;
        let folder = temp.path().join("state");
        state.save(&folder, true, false)?;
        let unchanged = temp.path().join("unchanged.json");
        fs::write(&unchanged, state.model.to_json()?)?;
        State::load(folder.clone(), Some(unchanged), None)?;

        let mut heavier = state.model.clone();
        heavier.apply_param_card(&card_with(
            &state,
            "mass_scalar_1",
            10.0 * model_value(&state.model, "mass_scalar_1"),
        ))?;
        let override_path = temp.path().join("heavier.json");
        fs::write(&override_path, heavier.to_json()?)?;
        let error = match State::load(folder, Some(override_path), None) {
            Ok(_) => panic!("a changed model default must not load silently"),
            Err(error) => format!("{error:?}"),
        };
        assert!(
            error.contains("no longer matches its generation point"),
            "{error}"
        );
        assert!(error.contains("mass_scalar_1"), "{error}");
        Ok(())
    }

    #[test]
    fn value_changes_require_regeneration_after_generation_time_threshold_checks() -> Result<()> {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let mut state = generated_threshold_cross_section(true)?;
        let model_before = state.model.fingerprint();
        let card_before = card_entries(&state);
        let handle_before = state.shared_graph_model();
        let handles_before = Arc::strong_count(&handle_before);
        // A tenfold mass closes the thresholds classified at generation.
        let heavy = 10.0 * model_value(&state.model, "mass_scalar_1");
        let error = state
            .replace_model(
                state.model.clone(),
                card_with(&state, "mass_scalar_1", heavy),
            )
            .expect_err("generation decided on the old masses");
        let error = format!("{error:?}");
        assert!(error.contains("regenerate"), "{error}");
        assert!(
            error.contains("remove processes -p name:self_energy"),
            "{error}"
        );
        assert!(error.contains("the state is unchanged"), "{error}");
        assert_eq!(state.model.fingerprint(), model_before);
        assert_eq!(card_entries(&state), card_before);
        assert!(Arc::ptr_eq(&state.shared_graph_model(), &handle_before));
        assert_eq!(Arc::strong_count(&handle_before), handles_before);
        assert_graphs_share_session_model(&state);

        // Without the generation-time check, the same change only refreshes values.
        let temp = tempdir()?;
        let mut state = generated_threshold_cross_section(false)?;
        let previous = state.shared_graph_model();
        let heavy = 10.0 * model_value(&state.model, "mass_scalar_1");
        state.replace_model(
            state.model.clone(),
            card_with(&state, "mass_scalar_1", heavy),
        )?;
        assert_eq!(model_value(&state.model, "mass_scalar_1"), heavy);
        assert_graphs_share_session_model(&state);
        assert_eq!(Arc::strong_count(&previous), 1);
        let folder = temp.path().join("state");
        state.save(&folder, true, false)?;
        let loaded = State::load(folder, None, None)?;
        assert_graphs_share_session_model(&loaded);
        assert_eq!(model_value(&loaded.model, "mass_scalar_1"), heavy);
        Ok(())
    }

    #[test]
    fn save_refuses_graphs_of_another_model_before_writing() -> Result<()> {
        test_initialise()?;
        let temp = tempdir()?;
        let mut state = State::new_test();
        state.model = load_generic_model("scalars");
        state.model_parameters = state.model.default_param_card();
        let graphs = Graph::from_dot_path(
            crate::test_workspace_root().join("tests/resources/graphs/scalar_bubble.dot"),
            &state.model,
        )?;
        import_into(&mut state, graphs, "bubble", "default")?;

        // Ungenerated graphs save without any numerical requirement.
        state.save(&temp.path().join("graphs_only"), true, false)?;

        // A programmatic client replaces the public model field directly.
        state.model = state.model.with_restriction(Some("other".into()))?;
        let target = temp.path().join("never_written");
        let error = state.save(&target, true, false).unwrap_err();
        assert!(
            format!("{error:?}").contains("do not match its model"),
            "{error:?}"
        );
        assert!(!target.exists(), "nothing may be written");
        Ok(())
    }

    #[test]
    fn failed_saved_model_load_preserves_committed_parameter_displays() -> Result<()> {
        test_initialise()?;
        let temporary = tempdir()?;
        let name = "state_load_display_transaction_marker";
        let mut definition = serde_json::to_value(Model::empty("display-load"))?;
        definition["parameters"] = serde_json::json!([{
            "name": name,
            "nature": "external",
            "parameter_type": "real",
            "value": [1.0, 0.0],
            "texname": "loaded_before_latex",
            "typstname": "loaded_before_typst",
            "mathmlname": "<mi>loaded_before_mathml</mi>"
        }]);
        let mut state = State::new_test();
        state.model = Model::from_json(&definition.to_string())?;
        state.model_parameters = state.model.default_param_card();
        let folder = temporary.path().join("state");
        state.save(&folder, true, false)?;
        let atom = Atom::var(
            Symbol::get_symbol(NamespacedSymbol::parse(&format!("UFO::{name}"))).unwrap(),
        );
        let expression = &atom * &atom;
        let printed = || {
            [
                RenderOptions::latex(),
                RenderOptions::typst(),
                RenderOptions::mathml(),
            ]
            .map(|options| expression.render().with(&options).to_string())
        };
        let previous_display = printed();
        definition["parameters"][0]["texname"] = "loaded_after_latex".into();
        definition["parameters"][0]["typstname"] = "loaded_after_typst".into();
        definition["parameters"][0]["mathmlname"] = "<mi>loaded_after_mathml</mi>".into();
        fs::write(folder.join("model.json"), definition.to_string())?;

        let mut rejected = state.model_parameters.clone();
        rejected.insert(
            UFOSymbol::from("not_a_display_model_parameter"),
            Complex::new_re(F(1.0)),
        );
        rejected.to_file(folder.join("model_parameters.json"), true)?;
        let error = State::load(folder.clone(), None, None)
            .err()
            .expect("the invalid card must reject this load");
        assert!(format!("{error:?}").contains("cannot be applied to the loaded model"));
        assert_eq!(printed(), previous_display);

        state
            .model_parameters
            .to_file(folder.join("model_parameters.json"), true)?;
        let restored = State::load(folder.clone(), None, None)?;
        assert_eq!(restored.model.name(), state.model.name());
        assert!(printed()[2].contains("loaded_after_mathml"));
        assert_ne!(printed(), previous_display);

        // A session can still fail after its State loads: its saved settings
        // and boot commands are validated by the enclosing application boundary.
        let committed_display = printed();
        definition["parameters"][0]["mathmlname"] = "<mi>session_after_mathml</mi>".into();
        fs::write(folder.join("model.json"), definition.to_string())?;
        let runtime_file = folder.join(DEFAULT_RUNTIME_SETTINGS_FILENAME);
        fs::write(&runtime_file, "[invalid")?;
        let _log_lock = LOG_TEST_MUTEX.lock().unwrap();
        assert!(OneShot::new_test(folder.clone()).load().is_err());
        assert_eq!(printed(), committed_display);
        assert!(StateLoadOption::read_only(folder.clone()).load().is_err());
        assert_eq!(printed(), committed_display);
        fs::remove_file(runtime_file)?;
        StateLoadOption::read_only(folder).load()?;
        assert!(printed()[2].contains("session_after_mathml"));
        Ok(())
    }

    #[test]
    fn load_reports_a_parameter_card_that_does_not_apply() -> Result<()> {
        test_initialise()?;
        let temp = tempdir()?;
        let mut state = State::new_test();
        state.model = load_generic_model("scalars");
        state.model_parameters = state.model.default_param_card();
        let folder = temp.path().join("state");
        state.save(&folder, true, false)?;
        let mut card = state.model.default_param_card();
        card.insert(
            UFOSymbol::from("not_a_model_parameter"),
            Complex::new_re(F(1.0)),
        );
        card.to_file(folder.join("model_parameters.json"), true)?;
        let error = match State::load(folder, None, None) {
            Ok(_) => panic!("an inapplicable parameter card must not load"),
            Err(error) => format!("{error:?}"),
        };
        assert!(
            error.contains("cannot be applied to the loaded model"),
            "{error}"
        );
        Ok(())
    }

    #[test]
    fn targeted_overlays_and_kinematics_keep_value_dependent_generation_points() -> Result<()> {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        for check_esurface_at_generation in [true, false] {
            let mut state = generated_threshold_cross_section(check_esurface_at_generation)?;
            let mut cli_settings = CLISettings::default();
            let mut default_runtime_settings = RuntimeSettings::default();
            let target = ProcessArgs {
                process: Some(ProcessRef::Name("self_energy".into())),
                integrand_name: Some("default".into()),
            };
            let settings = |state: &mut State| -> Result<RuntimeSettings> {
                Ok(state
                    .process_list
                    .get_integrand_mut(0, "default")?
                    .get_settings()
                    .clone())
            };
            let before = settings(&mut state)?;
            let heavy = 10.0 * model_value(&state.model, "mass_scalar_1");
            let overlay = Set::Model {
                target: target.clone(),
                values: vec![ModelSetValue::Assignment(KvPair {
                    key: "mass_scalar_1".into(),
                    value: heavy.to_string(),
                })],
            }
            .run(&mut state, &mut cli_settings, &mut default_runtime_settings);
            let after_overlay = settings(&mut state)?;
            let e_cm = 2.0
                * state
                    .process_list
                    .get_integrand_mut(0, "default")?
                    .get_settings()
                    .kinematics
                    .e_cm
                + 1.0;
            let kinematics = Set::Process {
                input: ProcessSetArgs::Kv {
                    pairs: vec![KvPair {
                        key: "kinematics.e_cm".into(),
                        value: e_cm.to_string(),
                    }],
                },
                process: target,
            }
            .run(&mut state, &mut cli_settings, &mut default_runtime_settings);
            if check_esurface_at_generation {
                for (change, result) in [("overlay", overlay), ("kinematics", kinematics)] {
                    let error = format!(
                        "{:?}",
                        result.expect_err("generation decided at the generation point")
                    );
                    assert!(error.contains("regenerate"), "{change}: {error}");
                    assert!(error.contains("generation point"), "{change}: {error}");
                }
                assert_eq!(after_overlay, before);
                assert_eq!(settings(&mut state)?, before);
            } else {
                overlay?;
                kinematics?;
                assert_ne!(after_overlay, before);
                assert_ne!(settings(&mut state)?, after_overlay);
            }
        }
        Ok(())
    }

    #[test]
    fn load_reports_a_card_edited_away_from_the_generation_point() -> Result<()> {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let temp = tempdir()?;
        let mut state = generated_threshold_cross_section(true)?;
        let folder = temp.path().join("state");
        state.save(&folder, true, false)?;

        // Unedited, the saved state is exactly at its generation point.
        let loaded = State::load(folder.clone(), None, None)?;
        assert_eq!(card_bits(&loaded), card_bits(&state));
        let settings = loaded
            .process_list
            .get_integrand(0, "default")?
            .require_generated()?
            .get_settings();
        loaded.ensure_generation_point_kept(
            0,
            "default",
            &loaded.model,
            &loaded.model_parameters,
            settings,
        )?;

        // A tenfold mass crosses the thresholds classified at generation.
        let heavy = 10.0 * model_value(&state.model, "mass_scalar_1");
        card_with(&state, "mass_scalar_1", heavy)
            .to_file(folder.join("model_parameters.json"), true)?;
        let error = load_error(&folder);
        assert!(
            error.contains("no longer matches its generation point"),
            "{error}"
        );
        assert!(error.contains("mass_scalar_1"), "{error}");
        assert!(error.contains("regenerate"), "{error}");

        // Without the record the edit cannot be detected, so the load is
        // refused whether or not the card was edited.
        strip_generation_point(&folder, &state)?;
        for edited in [true, false] {
            let value = if edited {
                heavy
            } else {
                model_value(&state.model, "mass_scalar_1")
            };
            card_with(&state, "mass_scalar_1", value)
                .to_file(folder.join("model_parameters.json"), true)?;
            let error = load_error(&folder);
            assert!(
                error.contains("generation point was not recorded"),
                "edited: {edited}: {error}"
            );
            assert!(error.contains("regenerate"), "edited: {edited}: {error}");
        }
        Ok(())
    }

    fn card_bits(state: &State) -> BTreeMap<String, [u64; 2]> {
        state
            .model_parameters
            .iter()
            .map(|(name, value)| {
                (
                    name.to_string(),
                    [value.re.0.to_bits(), value.im.0.to_bits()],
                )
            })
            .collect()
    }

    fn load_error(folder: &Path) -> String {
        match State::load(folder.to_path_buf(), None, None) {
            Ok(_) => panic!("the state must not load"),
            Err(error) => format!("{error:?}"),
        }
    }

    /// Remove the recorded generation point of integrand "default" of
    /// process 0 from a saved state, as in a state saved before it existed.
    fn strip_generation_point(folder: &Path, state: &State) -> Result<()> {
        let path =
            integrand_generation_summary_path(folder, &state.process_list.processes[0], "default");
        let mut summary: JsonValue = serde_json::from_str(&fs::read_to_string(&path)?)?;
        summary
            .as_object_mut()
            .ok_or_else(|| eyre!("a generation summary is a JSON object"))?
            .remove("generation_point")
            .ok_or_else(|| eyre!("the generation point was recorded"))?;
        fs::write(&path, serde_json::to_string_pretty(&summary)?)?;
        Ok(())
    }

    #[test]
    fn graph_only_and_value_independent_states_load_without_generation_points() -> Result<()> {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let temp = tempdir()?;

        // Generated without generation-time threshold checks: no record needed.
        let mut state = generated_threshold_cross_section(false)?;
        let folder = temp.path().join("independent");
        state.save(&folder, true, false)?;
        strip_generation_point(&folder, &state)?;
        let heavy = 10.0 * model_value(&state.model, "mass_scalar_1");
        card_with(&state, "mass_scalar_1", heavy)
            .to_file(folder.join("model_parameters.json"), true)?;
        let loaded = State::load(folder, None, None)?;
        assert_eq!(model_value(&loaded.model, "mass_scalar_1"), heavy);

        // Graphs that were never generated carry no generation decisions.
        let mut graphs_only = State::new_test();
        graphs_only.model = load_generic_model("scalars");
        graphs_only.model_parameters = graphs_only.model.default_param_card();
        let graphs = Graph::from_dot_path(
            crate::test_workspace_root().join("tests/resources/graphs/scalar_bubble.dot"),
            &graphs_only.model,
        )?;
        import_into(&mut graphs_only, graphs, "bubble", "default")?;
        let folder = temp.path().join("graphs_only");
        graphs_only.save(&folder, true, false)?;
        let heavier = model_value(&graphs_only.model, "mass_scalar_1") + 1.0;
        card_with(&graphs_only, "mass_scalar_1", heavier)
            .to_file(folder.join("model_parameters.json"), true)?;
        let loaded = State::load(folder, None, None)?;
        assert_eq!(model_value(&loaded.model, "mass_scalar_1"), heavier);
        Ok(())
    }

    #[test]
    fn next_representable_changes_leave_value_dependent_generation_points() -> Result<()> {
        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let mut state = generated_threshold_cross_section(true)?;
        let settings = state
            .process_list
            .get_integrand(0, "default")?
            .require_generated()?
            .get_settings()
            .clone();
        let check = |state: &State, card: &InputParamCard<F<f64>>, settings: &RuntimeSettings| {
            state.ensure_generation_point_kept(0, "default", &state.model, card, settings)
        };
        check(&state, &state.model_parameters, &settings)?;

        let mass = model_value(&state.model, "mass_scalar_1");
        for neighbour in [mass.next_up(), mass.next_down()] {
            let card = card_with(&state, "mass_scalar_1", neighbour);
            let error = format!("{:?}", check(&state, &card, &settings).unwrap_err());
            assert!(error.contains("mass_scalar_1"), "{error}");
            assert!(error.contains("regenerate"), "{error}");
        }
        let card_before = card_bits(&state);
        let _error = state
            .replace_model(
                state.model.clone(),
                card_with(&state, "mass_scalar_1", mass.next_up()),
            )
            .expect_err("one ulp of a classified mass is a different generation point");
        assert_eq!(card_bits(&state), card_before);

        let mut nudged = settings.clone();
        nudged.kinematics.e_cm = nudged.kinematics.e_cm.next_up();
        let error = format!(
            "{:?}",
            check(&state, &state.model_parameters, &nudged).unwrap_err()
        );
        assert!(error.contains("kinematic settings"), "{error}");

        // Signed zeros are distinct inputs.
        let with_mass = |value: f64| -> Result<GenerationPoint> {
            let mut model = state.model.clone();
            model.apply_param_card(&card_with(&state, "mass_scalar_1", value))?;
            GenerationPoint::new(&model, &settings, true)
        };
        let positive = with_mass(0.0)?;
        let negative = with_mass(-0.0)?;
        assert!(positive.difference(&negative).is_some());
        assert!(positive.difference(&positive.clone()).is_none());
        Ok(())
    }

    #[test]
    fn saved_parameter_cards_round_trip_every_f64_bit_exactly() -> Result<()> {
        test_initialise()?;
        let temp = tempdir()?;
        let values = [
            0.1_f64.next_up(),
            1.0 / 3.0,
            123_456.0 + 1.0 / 7.0,
            f64::MIN_POSITIVE / 3.0,
            f64::from_bits(1),
            f64::MAX,
            -0.0,
            0.0,
            -2.5e-310,
        ];
        let mut card = InputParamCard::<F<f64>>::new();
        for (index, value) in values.iter().enumerate() {
            card.insert(
                UFOSymbol::from(format!("round_trip_{index}").as_str()),
                Complex::new(F(*value), F(-*value)),
            );
        }
        let path = temp.path().join("model_parameters.json");
        card.to_file(&path, true)?;
        let reloaded = InputParamCard::<F<f64>>::from_file(&path)?;
        for (name, value) in card.iter() {
            let other = reloaded
                .get(name)
                .ok_or_else(|| eyre!("{name} was not reloaded"))?;
            assert_eq!(
                [value.re.0.to_bits(), value.im.0.to_bits()],
                [other.re.0.to_bits(), other.im.0.to_bits()],
                "{name}"
            );
        }
        Ok(())
    }

    #[test]
    fn summed_sampling_matches_explicit_canonical_channels() -> Result<()> {
        use gammalooprs::graph::GroupId;
        use gammalooprs::settings::runtime::{
            DiscreteGraphSamplingSettings, DiscreteGraphSamplingType, SamplingSettings,
            StabilityLevelSetting,
        };
        use symbolica::numerical_integration::Sample;

        use gammalooprs::integrands::evaluation::StabilityStatus;

        let _guard = crate::LOG_TEST_MUTEX
            .lock()
            .unwrap_or_else(|err| err.into_inner());
        let mut state = build_generated_scalar_bubble_state_with_external_backend();
        state.activate_loaded_integrand_backends(false)?;
        let integrand = state.process_list.get_integrand_mut(0, "default")?;
        let mut settings: RuntimeSettings = toml::from_str(
            r#"
[kinematics]
e_cm = 2.0
[kinematics.externals]
type = "constant"
[kinematics.externals.data]
momenta = [[0.5, 0.2, 0.3, 0.1], "dependent"]
helicities = [0, 0]
[sampling]
graphs = "summed"
orientations = "summed"
sampling_multichanneling = true
sampling_channels = "summed"
default_channel_selection = ["auto:lmb"]
[stability]
rotation_axis = [{type = "x"}, {type = "y"}]
"#,
        )?;
        settings.stability.levels = vec![StabilityLevelSetting::default_double()];
        let SamplingSettings::MultiChanneling(multichanneling) = settings.sampling.clone() else {
            panic!("expected summed sampling settings");
        };
        let channel_ids = integrand
            .group_sampling_channel_ids(GroupId(0), &multichanneling.parameterization_settings)?;
        assert_eq!(
            channel_ids.len(),
            2,
            "bubble must exercise two distinct affine LMB charts"
        );
        let coordinates = [
            vec![F(0.27), F(0.36), F(0.71)],
            vec![F(0.62), F(0.24), F(0.53)],
        ];
        let samples = coordinates
            .iter()
            .map(|xs| Sample::Continuous(F(1.0), xs.clone()))
            .collect::<Vec<_>>();
        *integrand.get_mut_settings() = settings.clone();
        integrand.warm_up(&state.model)?;
        let reference = GaussianReferenceFunction::new(2.0, vec![0.7, -0.4, 0.2])?;
        let summed_reference = samples
            .iter()
            .map(|sample| integrand.evaluate_reference_sample_detailed(sample, &reference))
            .collect::<Result<Vec<_>>>()?;
        let summed = integrand.evaluate_samples_raw(
            EvaluationTarget::Physical(&state.model),
            &samples,
            0,
            false,
            false,
            Complex::new_zero(),
        )?;

        settings.sampling = SamplingSettings::DiscreteGraphs(DiscreteGraphSamplingSettings {
            sample_orientations: false,
            sampling_type: DiscreteGraphSamplingType::SamplingMultiChanneling(
                multichanneling.clone(),
            ),
            ..Default::default()
        });
        *integrand.get_mut_settings() = settings.clone();
        integrand.warm_up(&state.model)?;
        let mut expected = vec![Complex::<F<f64>>::new_zero(); coordinates.len()];
        let mut expected_reference = vec![(0.0, 0.0); coordinates.len()];
        for channel_id in channel_ids {
            let samples = coordinates
                .iter()
                .map(|xs| {
                    Sample::Discrete(
                        F(1.0),
                        0,
                        Some(Box::new(Sample::Discrete(
                            F(1.0),
                            channel_id.0,
                            Some(Box::new(Sample::Continuous(F(1.0), xs.clone()))),
                        ))),
                    )
                })
                .collect::<Vec<_>>();
            for (expected, sample) in expected_reference.iter_mut().zip(&samples) {
                let result = integrand.evaluate_reference_sample_detailed(sample, &reference)?;
                let jacobian = result.evaluation.parameterization_jacobian.unwrap().0;
                expected.0 += result.evaluation.integrand_result.re.0 * jacobian;
                expected.1 += result.moments.second_moment.0 * jacobian;
            }
            let result = integrand.evaluate_samples_raw(
                EvaluationTarget::Physical(&state.model),
                &samples,
                0,
                false,
                false,
                Complex::new_zero(),
            )?;
            for (total, sample) in expected.iter_mut().zip(result.samples) {
                *total +=
                    sample.integrand_result * sample.parameterization_jacobian.unwrap_or(F(1.0));
            }
        }
        // Check both ways of summing channels. The physical evaluator and
        // stability rotations must see the same maps as explicit MC selections.
        settings.sampling = SamplingSettings::DiscreteGraphs(DiscreteGraphSamplingSettings {
            sample_orientations: false,
            sampling_type: DiscreteGraphSamplingType::MultiChanneling(multichanneling),
            ..Default::default()
        });
        *integrand.get_mut_settings() = settings;
        integrand.warm_up(&state.model)?;
        let samples = samples
            .into_iter()
            .map(|sample| Sample::Discrete(F(1.0), 0, Some(Box::new(sample))))
            .collect::<Vec<_>>();
        let group_summed_reference = samples
            .iter()
            .map(|sample| integrand.evaluate_reference_sample_detailed(sample, &reference))
            .collect::<Result<Vec<_>>>()?;
        for results in [summed_reference, group_summed_reference] {
            for (result, expected) in results.iter().zip(&expected_reference) {
                let jacobian = result.evaluation.parameterization_jacobian.unwrap().0;
                for (actual, expected) in [
                    (
                        result.evaluation.integrand_result.re.0 * jacobian,
                        expected.0,
                    ),
                    (result.moments.second_moment.0 * jacobian, expected.1),
                ] {
                    assert!(
                        (actual - expected).abs() < 1.0e-11 * expected.abs().max(1.0),
                        "summed reference {actual} differs from explicit channel sum {expected}"
                    );
                }
            }
        }
        let group_summed = integrand.evaluate_samples_raw(
            EvaluationTarget::Physical(&state.model),
            &samples,
            0,
            false,
            false,
            Complex::new_zero(),
        )?;
        for result in [summed, group_summed] {
            for (sample, expected) in result.samples.iter().zip(&expected) {
                let value =
                    sample.integrand_result * sample.parameterization_jacobian.unwrap_or(F(1.0));
                let scale = expected.re.0.abs() + expected.im.0.abs();
                assert!(
                    scale > 1.0e-18 && scale.is_finite(),
                    "invalid oracle {expected}"
                );
                let error = (value - expected).re.0.abs() + (value - expected).im.0.abs();
                assert!(
                    error < scale * 1.0e-10,
                    "summed {value} differs from explicit channels {expected}"
                );
                assert!(!sample.evaluation_metadata.is_nan);
                assert!(
                    sample
                        .evaluation_metadata
                        .stability_results
                        .iter()
                        .all(|level| matches!(level.status, StabilityStatus::Stable(_))),
                    "rotation invariance failed"
                );
            }
        }
        // Default selected-LMB sampling must be converted at the same boundary
        // as the reference overlay. Compare both targets to an independently
        // reconstructed raw point, including the nonzero external shift.
        use gammalooprs::integrands::process::sampling::context::SamplingMapContext;
        use gammalooprs::integrands::process::{
            GraphTerm, MomentumSpaceEvaluationInput, ProcessIntegrand, ProcessIntegrandImpl,
            SamplingMapComponent, SamplingMapDefinition, SamplingMapKernel,
        };
        use gammalooprs::momentum::ThreeMomentum;
        let mut settings = integrand.get_settings().clone();
        let mut parameterization = settings.sampling.get_parameterization_settings().unwrap();
        parameterization
            .lmb_basis_ids
            .insert("bubble".into(), vec![1]);
        parameterization.sampling_channels.default_channel_selection =
            vec!["auto:optimized_lmb".into()];
        settings.sampling = SamplingSettings::Default(parameterization.clone());
        *integrand.get_mut_settings() = settings.clone();
        integrand.warm_up(&state.model)?;
        let frame = {
            let ProcessIntegrand::Amplitude(amplitude) = integrand else {
                unreachable!()
            };
            let term = &amplitude.data.graph_terms[0];
            let basis = term.selected_lmb_basis_id(&parameterization)?;
            assert_eq!(usize::from(basis), 1);
            let externals = settings
                .kinematics
                .externals
                .get_dependent_externals::<f64>(amplitude.get_dependent_momenta_constructor())?;
            let externals = externals
                .iter()
                .map(|p| {
                    [
                        p.temporal.value.0,
                        p.spatial.px.0,
                        p.spatial.py.0,
                        p.spatial.pz.0,
                    ]
                })
                .collect::<Vec<_>>();
            let setup = term.sampling_setup();
            setup.lmb_frame_map(&setup.all_bases[basis], &externals)?
        };
        let kernel = SamplingMapKernel::new(
            SamplingMapDefinition::Lmb(vec![0]),
            parameterization,
            settings.kinematics.e_cm,
            1,
        )?;
        let xs = [0.27, 0.36, 0.71];
        let selected =
            SamplingMapComponent::forward(&kernel, &xs, &mut SamplingMapContext::detached(&[]))?;
        let raw = frame.forward(&selected.point, &mut SamplingMapContext::detached(&[]))?;
        let sampling_jacobian = selected.jacobian * raw.jacobian;
        let sample = Sample::Continuous(F(1.0), xs.into_iter().map(F).collect());
        let reference_result = integrand.evaluate_reference_sample_detailed(&sample, &reference)?;
        let distance_squared = raw
            .point
            .iter()
            .zip(reference.center())
            .map(|(x, c)| (x - c).powi(2))
            .sum::<f64>();
        let expected = (-distance_squared / (2.0 * reference.width().powi(2))).exp()
            / (2.0 * std::f64::consts::PI * reference.width().powi(2)).powf(1.5);
        // X-space results and moments now contain their native Jacobian.
        // Undo the independently reconstructed map factor for this raw-frame oracle.
        assert_eq!(
            reference_result.evaluation.parameterization_jacobian,
            Some(F(1.0))
        );
        assert!(
            (reference_result.evaluation.integrand_result.re.0 / sampling_jacobian - expected)
                .abs()
                < expected * 1.0e-12
        );
        let radius_squared = raw.point.iter().map(|x| x * x).sum::<f64>();
        assert!(
            (reference_result.moments.second_moment.0 / sampling_jacobian
                - expected * radius_squared)
                .abs()
                < 1.0e-12
        );
        let physical = integrand
            .evaluate_samples_raw(
                EvaluationTarget::Physical(&state.model),
                &[sample],
                0,
                false,
                false,
                Complex::new_zero(),
            )?
            .samples
            .remove(0);
        let raw_result = integrand.evaluate_momentum_configuration(
            &state.model,
            &MomentumSpaceEvaluationInput {
                loop_momenta: raw
                    .point
                    .as_chunks::<3>()
                    .0
                    .iter()
                    .map(|p| ThreeMomentum {
                        px: F(p[0]),
                        py: F(p[1]),
                        pz: F(p[2]),
                    })
                    .collect(),
                integrator_weight: F(1.0),
                graph_id: Some(0),
                group_id: None,
                orientation: None,
                channel_id: None,
            },
            false,
        )?;
        assert_eq!(physical.parameterization_jacobian, Some(F(1.0)));
        let delta = physical.integrand_result / Complex::new_re(F(sampling_jacobian))
            - raw_result.integrand_result;
        let scale = raw_result.integrand_result.re.0.abs() + raw_result.integrand_result.im.0.abs();
        assert!(scale > 1.0e-18 && scale.is_finite());
        assert!(delta.re.0.abs() + delta.im.0.abs() < 1.0e-10 * scale);
        Ok(())
    }

    #[test]
    fn resolve_effective_model_parameter_card_overlays_runtime_model_settings() {
        let mut state = State::new_test();
        state.model = load_generic_model("scalars");
        state.model_parameters = state.model.default_param_card();

        let mut settings = RuntimeSettings::default();
        settings
            .model
            .external_parameters
            .insert("mass_scalar_2".to_string(), (F(7.5), F(0.0)));

        let resolved = state
            .resolve_effective_model_parameter_card_for_settings(&settings)
            .unwrap();

        assert_eq!(
            resolved[&UFOSymbol::from("mass_scalar_2")],
            Complex::new(F(7.5), F(0.0))
        );
        assert_eq!(
            resolved[&UFOSymbol::from("mass_scalar_1")],
            state.model_parameters[&UFOSymbol::from("mass_scalar_1")]
        );
    }

    #[test]
    fn resolve_effective_model_parameter_card_rejects_non_overridable_parameters() {
        let mut state = State::new_test();
        state.model = load_generic_model("scalars");
        state.model_parameters = state.model.default_param_card();
        state
            .model_parameters
            .remove(&UFOSymbol::from("mass_scalar_2"));

        let mut settings = RuntimeSettings::default();
        settings
            .model
            .external_parameters
            .insert("mass_scalar_2".to_string(), (F(7.5), F(0.0)));

        let err = state
            .resolve_effective_model_parameter_card_for_settings(&settings)
            .unwrap_err();

        assert!(err
            .to_string()
            .contains("cannot be overridden because it is not present"));
    }
}

#[derive(Args, Debug, Clone)]
pub struct ExistingArgs {
    pub process_id: u32,
    pub name: Option<String>,
}
