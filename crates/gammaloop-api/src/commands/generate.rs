// file: src/cmd/generate.rs
#![allow(clippy::too_many_arguments)]

use color_eyre::owo_colors::OwoColorize;
use tracing::{info, warn};

use std::collections::BTreeMap;
use std::ffi::OsStr;
use std::fs;
use std::num::ParseIntError;
use std::path::Path;
use std::str::FromStr;

use clap::{Args, Parser, Subcommand, ValueEnum};
use color_eyre::Result;
#[cfg(test)]
use regex::Regex;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use symbolica::namespace;
use tabled::builder::Builder;
use tabled::settings::style::HorizontalLine;
use tabled::settings::themes::Theme;
use tabled::settings::Style;
use thiserror::Error;
use walkdir::WalkDir;

use eyre::{eyre, Context};
use feynkit_generator::{
    Bridges, GenerationError, GenerationType, GraphGroupingOptions, Grouping, Loops, Naming,
    ParticleSelector, Range, Request, RequestParseError, Symmetrize, TopologyRules, VertexSelector,
    Veto,
};
use feynkit_graph::{symbols, EdgeId};
use gammalooprs::model::Model;
use gammalooprs::numerator::aind::{Aind, CompactSlotSpelling};
use gammalooprs::processes::amplitude::Amplitude;
use gammalooprs::processes::{
    merge_generated_graph_reports, CrossSection, GeneratedGraphReport, GenerationTimings,
    GraphGenerationStats, Process, ProcessDefinition, ProcessList,
};
use gammalooprs::settings::global::MediumMode;
use gammalooprs::settings::{GlobalSettings, RuntimeSettings};

use crate::commands::set::KvPair;
use crate::completion::CompletionArgExt;
use crate::state::{GenerationResourceSummary, ProcessRef, State};

// =================== CLI containers (kept close to your structure) ===================

#[derive(Debug, Parser, Serialize, Deserialize, Clone, JsonSchema, PartialEq)]
/// Generate cross-section or amplitude integrands from a process specification.
pub struct Generate {
    /// Keep generated C++ source files after external compilation
    #[arg(long = "keep-sources", default_value_t = false, global = true)]
    #[serde(default)]
    pub keep_sources: bool,
    /// Selects cross-section, amplitude, or existing-process generation; when
    /// omitted, generates all integrands in the active state.
    #[command(subcommand)]
    pub mode: Option<GenerateCmd>,
}

#[derive(Debug, Subcommand, Serialize, Deserialize, Clone, JsonSchema, PartialEq)]
/// Select cross-section, amplitude, or existing-process integrand generation.
pub enum GenerateCmd {
    /// Generate a cross-section integrand through the forward-scattering construction.
    Xs(SpecArgs),

    /// Generate an amplitude integrand for the supplied process specification.
    #[command(alias = "amplitude")]
    Amp(SpecArgs),

    /// Create another integrand from an existing process without regenerating its graphs.
    Existing(ProcessArgs),
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, JsonSchema, PartialEq, Eq, ValueEnum)]
pub enum GroupingChoice {
    #[clap(name = "no_grouping")]
    NoGrouping,
    #[clap(name = "group_identical_graphs_up_to_sign")]
    GroupIdenticalGraphsUpToSign,
    #[clap(name = "group_identical_graphs_up_to_scalar_rescaling")]
    GroupIdenticalGraphsUpToScalarRescaling,
}

impl GroupingChoice {
    fn to_strategy(
        self,
        seed: Option<u16>,
        num_samples: Option<usize>,
        differentiate_particle_masses_only: Option<bool>,
        fully_numerical_substitution_when_comparing_numerators: Option<bool>,
        test_canonized_numerator: Option<bool>,
        symmetric_polarizations: Option<bool>,
    ) -> Grouping {
        let mut graph_grouping_options = GraphGroupingOptions::default();
        if let Some(seed) = seed {
            graph_grouping_options.numerical_sample_seed = seed;
        }
        if let Some(num_samples) = num_samples {
            graph_grouping_options.number_of_numerical_samples = num_samples;
        }
        if let Some(differentiate_particle_masses_only) = differentiate_particle_masses_only {
            graph_grouping_options.differentiate_particle_masses_only =
                differentiate_particle_masses_only;
        }
        if let Some(test_canonized_numerator) = test_canonized_numerator {
            graph_grouping_options.check_canonical_numerator = test_canonized_numerator;
        }
        if let Some(fully_numerical_substitution_when_comparing_numerators) =
            fully_numerical_substitution_when_comparing_numerators
        {
            graph_grouping_options.fully_numerical_substitution =
                fully_numerical_substitution_when_comparing_numerators;
        }
        if let Some(symmetric_polarizations) = symmetric_polarizations {
            graph_grouping_options.symmetric_polarizations = symmetric_polarizations;
        }
        match self {
            GroupingChoice::GroupIdenticalGraphsUpToScalarRescaling => {
                Grouping::UpToScalar(graph_grouping_options)
            }
            GroupingChoice::GroupIdenticalGraphsUpToSign => {
                Grouping::UpToSign(graph_grouping_options)
            }
            GroupingChoice::NoGrouping => Grouping::None,
        }
    }
}

#[derive(Args, Debug, Clone, Default, Serialize, Deserialize, JsonSchema, PartialEq)]
pub struct SpecArgs {
    /// Quote-free spec.
    ///
    /// Grammar (unquoted): `INITIAL to FINAL [loop_domain orders] [generation_options]`
    /// Also accepts: `INITIAL > FINAL [ ... ]`
    ///
    /// Every process spec requires a loop domain: amplitudes use `[{n}]` for total loops;
    /// cross sections use `[{{n}}]` for forward-graph loops. Cross sections may also include
    /// `{m}` in the same block for the sum of the left and right cut-amplitude loops.
    ///
    /// Examples:
    /// - Amplitude: `e+ e- > mu+ mu- [{0}]`
    /// - Cross section: `e+ e- > { z z, a a } [{{1}}]`
    ///
    /// Notes:
    /// - `veto` and `only` are synonyms for `/` and `|`.
    /// - The `[ ... ]` block also accepts orders `QCD=n` with shorthand `QCD` equivalent to 1.
    #[arg(value_name = "TOKENS", num_args = 1..)]
    pub tokens: Vec<String>,

    /// Add the graphs to the existing process of this name; for cross sections, the definition it was created with selects the Cutkosky cuts of all its graphs.
    #[arg(short = 'a', default_value_t = false)]
    pub append: bool,

    /// Clear pre-existing processes
    #[arg(
        long = "clear-existing-processes",
        short = 'c',
        alias = "clear",
        default_value_t = false
    )]
    pub clear_existing_processes: bool,

    /// Optional human-readable process name
    #[arg(long = "process-name", short = 'p')]
    pub process_name: Option<String>,

    /// Name assigned to the generated integrand; defaults to the generated process name.
    #[arg(
        long = "integrand-name",
        short = 'i',
        completion_disable_special_value()
    )]
    pub integrand_name: Option<String>,

    /// Stop after diagram generation without constructing an evaluable integrand.
    #[arg(long = "only-diagrams", short = 'o', default_value_t = false)]
    pub only_diagrams: bool,

    /// Veto self-energy topologies; omission keeps them.
    #[arg(long = "filter-selfenergies")]
    pub filter_selfenergies: Option<bool>,
    /// Veto snail topologies; omission keeps them.
    #[arg(long = "filter-snails")]
    pub filter_snails: Option<bool>,
    /// Veto tadpole topologies; omission keeps them.
    #[arg(long = "filter-tadpoles")]
    pub filter_tadpoles: Option<bool>,

    /// Exclude graphs containing any listed vertex-interaction name
    #[arg(long = "veto-vertex-interactions", num_args = 0..)]
    pub veto_vertex_interactions: Option<Vec<String>>,

    /// Restrict generation to an allow-list of vertex interactions
    #[arg(long = "allowed-vertex-interactions", num_args = 0..)]
    pub allowed_vertex_interactions: Option<Vec<String>>,

    /// Filter tadpoles formed while sewing amplitudes into a cross-section graph.
    #[arg(long = "filter-cross-section-tadpoles")]
    pub filter_cross_section_tadpoles: Option<bool>,

    /// Veto tadpoles attached to massive propagators.
    #[arg(long = "veto-tadpoles-attached-to-massive-lines")]
    pub veto_tadpoles_attached_to_massive_lines: Option<bool>,
    /// Veto tadpoles attached to massless propagators.
    #[arg(long = "veto-tadpoles-attached-to-massless-lines")]
    pub veto_tadpoles_attached_to_massless_lines: Option<bool>,

    /// Veto snail insertions attached to massive propagators.
    #[arg(long = "veto-snails-attached-to-massive-lines")]
    pub veto_snails_attached_to_massive_lines: Option<bool>,
    /// Veto snail insertions attached to massless propagators.
    #[arg(long = "veto-snails-attached-to-massless-lines")]
    pub veto_snails_attached_to_massless_lines: Option<bool>,

    /// Veto self-energy insertions on massive propagators.
    #[arg(long = "veto-self-energy-of-massive-lines")]
    pub veto_self_energy_of_massive_lines: Option<bool>,
    /// Veto self-energy insertions on massless propagators.
    #[arg(long = "veto-self-energy-of-massless-lines")]
    pub veto_self_energy_of_massless_lines: Option<bool>,

    /// Maximum number of bridges allowed in a generated graph; omission is unrestricted.
    #[arg(long = "max-n-bridges", short = 'b')]
    pub max_n_bridges: Option<usize>,
    /// Inclusive minimum and maximum number of factorized loop subtopologies.
    #[arg(
        long = "number-of-factorized-loop-subtopologies",
        short = 'f',
        alias = "nfactl",
        num_args = 2
    )]
    pub number_of_factorized_loop_subtopologies: Option<Vec<usize>>,
    /// Inclusive minimum and maximum number of closed fermion loops, excluding ghosts.
    #[arg(long = "number-of-fermion-loops", short = 'L', num_args = 2)]
    pub number_of_fermion_loops: Option<Vec<usize>>,

    /// Inclusive minimum and maximum number of cut blobs on either side of a cross-section cut.
    ///
    /// A blob is a connected part of a cut side with more than one half-edge; a lone
    /// half-edge of a crossed initial-state leg is a spectator instead. Cross sections
    /// default to `1 1`, as on GammaLoop main. The blob range does not decide
    /// whether graphs selected only through spectator cuts are generated; see
    /// `--n-cut-spectators`.
    #[arg(long = "n-cut-blobs", short = 'B', num_args = 2)]
    pub n_cut_blobs: Option<Vec<usize>>,
    /// Inclusive minimum and maximum number of spectators on each side of a cross-section cut.
    ///
    /// A spectator is an initial-state leg crossed by the cut. Cross sections default to
    /// `0 0`, as on GammaLoop main, which generates no graph selected only through a
    /// spectator cut. A range admitting spectators, such as `0 1`, also generates those
    /// graphs, as main does, and stores them as selection-only diagrams. They can be listed,
    /// drawn, exported, re-imported and grouped, but they have no physical Cutkosky cut, so
    /// no integrand or amplitude can be built from them. Integrand generation for a cross
    /// section containing any of them stops with an error naming them: before integrating,
    /// regenerate with `-S 0 0` or exclude them with `--veto-graphs`. Use `--only-diagrams`
    /// to generate them for inspection only. A range admitting spectators never changes the
    /// content of the diagrams with physical cuts, but their generated names can differ.
    #[arg(long = "n-cut-spectators", short = 'S', num_args = 2)]
    pub n_cut_spectators: Option<Vec<usize>>,

    /// Permit permutations of external fermions and ghosts when identifying equivalent amplitudes.
    #[arg(
        long = "allow-symmetrization-of-external-fermions-in-amplitudes",
        alias = "symferm"
    )]
    pub allow_symmetrization_of_external_fermions_in_amplitudes: Option<bool>,
    /// Identify graphs related by permutations of identical initial-state particles. A cross
    /// section keeps one graph per exchange of its two identical beams, weighted by the number
    /// of graphs it stands for; this assumes observables, selectors and beam helicities
    /// symmetric under the exchange, and can raise the integration error at equal sample counts.
    /// With left/right symmetrization the weights inherit its deviations and can differ from
    /// its total too. A cross section with more than two incoming particles and a repeated
    /// species is refused: no Lorentz transformation permutes those particles. This is an
    /// intentional difference from GammaLoop main, which accepted the request.
    #[arg(long = "symmetrize-initial-states")]
    pub symmetrize_initial_states: Option<bool>,
    /// Identify amplitude graphs related by permutations of identical final-state particles;
    /// cross sections reject it, their identical final states being cut edges.
    #[arg(long = "symmetrize-final-states")]
    pub symmetrize_final_states: Option<bool>,
    /// Identify graphs under left/right exchange; cross sections require CP symmetry.
    ///
    /// Cross sections identify graphs under CP-based exchange of their two forward sides. From
    /// two loops on the physical cuts can depend on which side is searched, so the total can
    /// differ from the unsymmetrized one. For amplitudes, the option sets unspecified initial-
    /// and final-state symmetrization to true and rejects an explicit false. Identical bosons,
    /// and fermions and ghosts only with the external-fermion option, are then permuted within
    /// and across the two states, an outgoing leg counting as its incoming antiparticle. Where
    /// separate side symmetrization admits the same legs with the same sign convention, this
    /// crossing identification keeps the sum of combinatorial graph weights; it does not equate
    /// amplitudes at a fixed point.
    #[arg(long = "symmetrize-left-right-states")]
    pub symmetrize_left_right_states: Option<bool>,

    /// Numerator-aware grouping choice (default: group_identical_graphs_up_to_scalar_rescaling;
    /// use no_grouping to keep every graph)
    #[arg(long = "numerator-grouping", short = 'G', value_enum)]
    pub numerator_aware_isomorphism_grouping: Option<GroupingChoice>,

    /// Remove diagrams whose numerators vanish under color algebra before grouping.
    #[arg(long = "filter-zero-color", default_value_t = false)]
    #[serde(default)]
    pub filter_zero_color: bool,

    /// Deterministic random seed used for numerical numerator comparisons.
    #[arg(long = "numerical-samples-seed")]
    pub numerical_samples_seed: Option<u16>,
    /// Number of phase-space samples used to decide whether two numerators are equivalent
    /// (default 5). Scalar rescaling requires at least two: with one sample any two nonzero
    /// numerators look proportional. Sign and identical grouping accept one with a warning.
    #[arg(long = "number-of-samples-for-numerator-comparisons")]
    pub number_of_samples_for_numerator_comparisons: Option<usize>,
    /// Distinguish mass parameters while ignoring other model-parameter labels during grouping.
    #[arg(long = "consider-internal-masses-only-in-numerator-isomorphisms")]
    pub consider_internal_masses_only_in_numerator_isomorphisms: Option<bool>,
    /// Numerically substitute every parameter when comparing candidate numerator isomorphisms.
    #[arg(long = "fully-numerical-substitution-when-comparing-numerators")]
    pub fully_numerical_substitution_when_comparing_numerators: Option<bool>,
    /// Compare canonicalized numerators in addition to graph topology when grouping. Pairs
    /// that this comparison does not match are still compared at the numerical samples.
    #[arg(long = "compare-canonized-numerator")]
    pub compare_canonized_numerator: Option<bool>,
    /// Treat left- and right-side polarization factors symmetrically during numerator grouping.
    #[arg(long = "symmetric-left-right-polarizations")]
    pub symmetric_left_right_polarizations: Option<bool>,

    /// Graph processing toggles
    ///
    /// Format:
    ///   --loop-momentum-bases "GL_12=7,10 GL_77=4,2"
    ///   --select-graphs "GL_12 GL_13"
    ///   --veto-graphs "GL_11 GL_15"
    #[arg(long = "loop-momentum-bases", value_name = "KEY=VALUE", num_args = 0.., value_parser = KvPair::from_str)]
    pub loop_momentum_bases: Option<Vec<KvPair>>,
    /// Generate only graphs whose names appear in this allow-list. Runs before
    /// numerator grouping, which can drop grouped partners and alter
    /// `overall_factor`; use `select` after generation to keep complete groups.
    #[arg(long = "select-graphs", num_args = 0..)]
    pub select_graphs: Option<Vec<String>>,
    /// Exclude graphs whose names appear in this deny-list. Runs before
    /// numerator grouping, which can drop grouped partners and alter
    /// `overall_factor`; use `select` after generation to keep complete groups.
    #[arg(long = "veto-graphs", num_args = 0..)]
    pub veto_graphs: Option<Vec<String>>,
    /// Prefix assigned to generated graph names; defaults to `GL`
    #[arg(long = "graph-prefix", short = 'g')]
    pub graph_prefix: Option<String>,

    /// Global prefactor projector (Symbolica atom string). The k-th model index
    /// of half-edge h is `hedge(h, k)`, counted from one; a projector written only
    /// with one-argument indices `hedge(h)` names the first index with each
    #[arg(
        long = "global-prefactor-projector",
        value_name = "ATOM",
        allow_hyphen_values = true
    )]
    pub global_prefactor_projector: Option<String>,

    /// Global prefactor numerator (Symbolica atom string)
    #[arg(
        long = "global-prefactor-num",
        value_name = "ATOM",
        allow_hyphen_values = true
    )]
    pub global_prefactor_num: Option<String>,

    /// Filter graph-theoretic self-loops explicitly; omission keeps them.
    #[arg(long = "filter-self-loop")]
    pub filter_self_loop: Option<bool>,

    /// Filter edges that carry zero momentum flow in the selected routing.
    #[arg(long = "filter-zero-flow-edges")]
    pub filter_zero_flow_edges: Option<bool>,
}

impl SpecArgs {
    pub(crate) fn from_process_spec_string(spec: impl Into<String>) -> Self {
        Self {
            tokens: vec![spec.into()],
            ..Self::default()
        }
    }
}

// =================== Runner ===================

fn format_generation_duration(duration: std::time::Duration) -> String {
    if duration.as_secs() >= 60 {
        let minutes = duration.as_secs() / 60;
        let seconds = duration.as_secs_f64() - (minutes * 60) as f64;
        format!("{minutes}m {seconds:.1}s")
    } else if duration.as_secs_f64() >= 1.0 {
        format!("{:.2}s", duration.as_secs_f64())
    } else {
        format!("{}ms", duration.as_millis())
    }
}

fn format_generation_fraction(
    numerator: std::time::Duration,
    total: std::time::Duration,
) -> String {
    let percent = if total.is_zero() {
        0.0
    } else {
        (numerator.as_secs_f64() / total.as_secs_f64()) * 100.0
    };

    if percent >= 10.0 {
        format!("{percent:.0}%")
    } else if percent >= 1.0 {
        format!("{percent:.1}%")
    } else {
        format!("{percent:.2}%")
    }
}

fn format_generation_memory(bytes: u64) -> String {
    const KIB: f64 = 1024.0;
    const MIB: f64 = KIB * 1024.0;
    const GIB: f64 = MIB * 1024.0;
    const TIB: f64 = GIB * 1024.0;

    let value = bytes as f64;
    if value < KIB {
        format!("{bytes} B")
    } else if value < MIB {
        format!("{:.2} KiB", value / KIB)
    } else if value < GIB {
        format!("{:.2} MiB", value / MIB)
    } else if value < TIB {
        format!("{:.2} GiB", value / GIB)
    } else {
        format!("{:.2} TiB", value / TIB)
    }
}

pub(crate) fn render_generation_summary(
    reports: &[GeneratedGraphReport],
    peak_ram_bytes: u64,
    generation_cores: Option<usize>,
    title: Option<&str>,
) -> Option<String> {
    if reports.is_empty() {
        return None;
    }

    let mut sorted_reports = reports.to_vec();
    sorted_reports.sort_by(|left, right| {
        (
            left.process_id,
            left.integrand_name.as_str(),
            left.graph_name.as_str(),
        )
            .cmp(&(
                right.process_id,
                right.integrand_name.as_str(),
                right.graph_name.as_str(),
            ))
    });

    let mut builder = Builder::new();
    builder.push_record([
        "integrand".bold().blue().to_string(),
        "graph".bold().blue().to_string(),
        "scope".bold().blue().to_string(),
        "# evals".bold().blue().to_string(),
        "total work".bold().blue().to_string(),
        "expr build".bold().blue().to_string(),
        "spenso".bold().blue().to_string(),
        "symbolica eval".bold().blue().to_string(),
        "compile".bold().blue().to_string(),
    ]);

    let mut next_row = 1;
    let mut total_stats = GraphGenerationStats::default();
    for report in &sorted_reports {
        total_stats.merge_in_place(&report.stats);
    }
    let mut separator_row = 0;
    for (index, (integrand, graph, stats)) in sorted_reports
        .iter()
        .map(|report| {
            (
                report.integrand_name.as_str(),
                report.graph_name.as_str(),
                &report.stats,
            )
        })
        .chain(std::iter::once(("Total", "", &total_stats)))
        .enumerate()
    {
        if index == sorted_reports.len() {
            separator_row = next_row;
        }
        let mut push_row = |scope: &str, timings: &GenerationTimings| {
            let duration = |value| {
                format!(
                    "{} ({})",
                    format_generation_duration(value).magenta(),
                    format_generation_fraction(value, stats.timings.total_time).cyan(),
                )
            };
            builder.push_record([
                integrand.yellow().to_string(),
                graph.yellow().to_string(),
                scope.to_string(),
                timings.evaluator_count.to_string().yellow().to_string(),
                duration(timings.total_time),
                duration(timings.expression_build_time()),
                duration(timings.evaluator_spenso_time),
                duration(timings.evaluator_symbolica_time),
                duration(timings.evaluator_compile_time),
            ]);
            next_row += 1;
        };
        push_row("all", &stats.timings);
        if !stats.representations.is_empty() {
            push_row("shared", &stats.shared_stats());
            for representation in &stats.representations {
                push_row(
                    &representation.representation.to_string(),
                    &representation.timings,
                );
            }
        }
    }

    let mut table = builder.build();
    let mut style = Theme::from_style(Style::rounded());
    style.insert_horizontal_line(separator_row, HorizontalLine::inherit(Style::modern()));
    table.with(style);
    let mut sections = Vec::new();
    if let Some(title) = title {
        sections.push(title.bold().blue().to_string());
    }
    let resources = match generation_cores {
        Some(cores) => {
            format!(
                "{} {} | {} {}",
                "peak RAM".bold().blue(),
                format_generation_memory(peak_ram_bytes).yellow(),
                "cores".bold().blue(),
                cores.to_string().yellow(),
            )
        }
        None => format!(
            "{} {}",
            "peak RAM".bold().blue(),
            format_generation_memory(peak_ram_bytes).yellow(),
        ),
    };
    sections.push(resources);
    sections.push(table.to_string());
    sections.push("Common graph/UV preparation and helpers are counted once. Representation rows partition the remaining work; percentages refer to the aggregate. Summed graph durations can overlap during parallel generation.".to_string());
    Some(sections.join("\n"))
}

fn log_generation_summary_table(
    reports: &[GeneratedGraphReport],
    resources: GenerationResourceSummary,
) {
    if let Some(summary) = render_generation_summary(
        reports,
        resources.peak_ram_bytes,
        Some(resources.generation_cores),
        Some("Integrand generation summary"),
    ) {
        info!("\n{summary}");
    }
}

fn remove_compiled_cpp_sources(root: &Path) -> Result<usize> {
    let mut removed_count = 0usize;
    for entry in WalkDir::new(root) {
        let entry = entry?;
        if !entry.file_type().is_file() {
            continue;
        }

        let source_path = entry.path();
        if source_path.extension() != Some(OsStr::new("cpp")) {
            continue;
        }

        let library_path = source_path.with_extension("so");
        if !library_path.is_file() {
            continue;
        }

        fs::remove_file(source_path).with_context(|| {
            format!(
                "Trying to remove generated C++ source {} after compiling {}",
                source_path.display(),
                library_path.display()
            )
        })?;
        removed_count += 1;
    }

    Ok(removed_count)
}

fn compile_integrands_for_generation(
    state: &mut State,
    compile_folder: &Path,
    override_existing_compiled: bool,
    global_settings: &GlobalSettings,
    process_id: Option<usize>,
    integrand_name: Option<String>,
    keep_sources: bool,
) -> Result<Vec<GeneratedGraphReport>> {
    let reports = state.compile_integrands(
        compile_folder,
        override_existing_compiled,
        global_settings,
        process_id,
        integrand_name,
    )?;

    if !keep_sources {
        let removed_count = remove_compiled_cpp_sources(compile_folder)?;
        if removed_count > 0 {
            info!(
                "Removed {} generated C++ source file(s). Use '{}' to keep them.",
                removed_count,
                "--keep-sources".green()
            );
        }
    }

    Ok(reports)
}

fn finish_generation(
    state: &mut State,
    reports: &[GeneratedGraphReport],
    resources: GenerationResourceSummary,
) {
    state.record_generation_summary(reports, resources);
    log_generation_summary_table(reports, resources);
}

impl Generate {
    pub fn run(
        &self,
        state: &mut State,
        compile_folder: impl AsRef<Path>,
        override_existing_compiled: bool,
        global_settings: &GlobalSettings,
        runtime_settings: &RuntimeSettings,
    ) -> Result<()> {
        let compile_folder = compile_folder.as_ref();
        let generation_mode = match &self.mode {
            Some(GenerateCmd::Xs(a)) => Some((GenerationType::CrossSection, a)),
            Some(GenerateCmd::Amp(a)) => Some((GenerationType::Amplitude, a)),
            _ => None,
        };
        if !generation_mode
            .as_ref()
            .is_some_and(|(_, args)| args.only_diagrams)
        {
            global_settings
                .generation
                .validate_for_runtime(runtime_settings)?;
        }
        if let Some((generation_type, args)) = generation_mode.as_ref() {
            global_settings
                .generation
                .validate_for_process(*generation_type)?;
            if !state.process_list.processes.is_empty() && args.clear_existing_processes {
                info!(
                    "Clearing all {} existing processes as requested.",
                    state.process_list.processes.len()
                );
                state.process_list = ProcessList::default();
                // Summaries and their generation points belong to the cleared processes.
                state.generation_summaries.clear();
            }
        }
        let shared_model = state.shared_graph_model();
        let generation_info = if let Some((gen_mode, args)) = generation_mode {
            let mut spec = parse_spec_with_model(args, gen_mode, &state.model)?;
            if (args.select_graphs.is_some() || args.veto_graphs.is_some())
                && spec.process_definition.grouping != Grouping::None
            {
                warn!(
                    "--select-graphs and --veto-graphs run before numerator grouping: grouped partners of the kept graphs may be dropped, which alters their overall_factor. To keep complete groups, generate without them and then run 'select --with-only-graph-names <NAME>...' or 'select --without-graph-names <NAME>...'."
                );
            }
            separate_species_in_medium(
                &mut spec.process_definition.grouping,
                global_settings.generation.medium.mode,
            );
            spec.process_definition.process_id = state.process_list.processes.len();

            let mut existing_process = None;
            if let Some(ep) = state
                .process_list
                .processes
                .iter_mut()
                .find(|p| p.definition.folder_name == spec.process_definition.folder_name)
            {
                if ep.definition != spec.process_definition {
                    if !args.append {
                        return Err(eyre!(
                            "Process with name '{}' already exists.\n> Use 'existing' subcommand to continue generation of this process.\n> Use '--clear-existing-processes' to remove all existing ones.\n> Or specify a different process name with '--process-name <chosen_process_name>'.",
                            spec.process_definition.folder_name
                        ));
                    }
                    global_settings
                        .generation
                        .validate_for_grouping(&ep.definition.grouping)?;
                } else {
                    info!(
                        "Identical process definition, with name '{}', already exists. Gammaloop will recycle it.",
                        spec.process_definition.folder_name
                    );
                    return Ok(());
                }
                spec.process_definition.process_id = ep.definition.process_id;
                existing_process = Some(ep);
            }
            Some((spec, existing_process))
        } else {
            None
        };
        match &self.mode {
            Some(GenerateCmd::Amp(args)) | Some(GenerateCmd::Xs(args)) => {
                let generation_type = generation_mode.as_ref().unwrap().0;
                let model: &Model = &state.model;
                let (spec, existing_process) = generation_info.unwrap();
                let this_process_id = spec.process_definition.process_id;
                // TODO handle existing process and continue
                let mut graphs = spec.process_definition.generate(model, global_settings)?;
                // Generated from the session model: share its handle with the held graphs.
                for graph in &mut graphs {
                    graph.rebind_model(&shared_model);
                }
                info!(
                    "Generated {} {} graphs.",
                    if matches!(self.mode, Some(GenerateCmd::Amp(_))) {
                        "amplitude"
                    } else {
                        "cross-section"
                    },
                    graphs.len()
                );
                // Keep the possibility of changing default name for the two modes
                let integrand_base_name = matches!(self.mode, Some(GenerateCmd::Amp(_)))
                    .then(|| args.integrand_name.clone().unwrap_or("default".to_string()))
                    .unwrap_or_else(|| {
                        args.integrand_name.clone().unwrap_or("default".to_string())
                    });
                let generated_integrand_name = if let Some(p) = existing_process {
                    let existing_names = p.collection.get_integrand_names();
                    let integrand_name = if existing_names.contains(&integrand_base_name.as_str()) {
                        let mut integrand_i = 0;
                        while existing_names
                            .iter()
                            .any(|ce| *ce == format!("{}_{}", integrand_base_name, integrand_i))
                        {
                            integrand_i += 1;
                        }
                        format!("{}_{}", integrand_base_name, integrand_i)
                    } else {
                        integrand_base_name
                    };
                    match &self.mode {
                        Some(GenerateCmd::Amp(_)) => {
                            p.collection.add_amplitude(Amplitude::from_graph_list(
                                integrand_name.clone(),
                                graphs,
                            )?);
                        }
                        Some(GenerateCmd::Xs(_)) => {
                            let cross_section =
                                CrossSection::from_graph_list(integrand_name.clone(), graphs)?;
                            // The graphs hold the cuts of their own request, but the stored
                            // definition selects the cuts of every integrand of the process.
                            for supergraph in &cross_section.supergraphs {
                                let cuts = supergraph.cutkosky_cut_count_for_process(
                                    model,
                                    &p.definition,
                                    &global_settings.generation,
                                )?;
                                if cuts.process_compatible_cuts < cuts.multi_edge_candidate_cuts {
                                    return Err(eyre!(
                                        "Cannot append to process '{}': the definition it was created with admits only {} of the {} Cutkosky cuts through more than one edge of the new graph '{}', and the others would be lost.\n> Use '--process-name <chosen_process_name>' to generate these graphs in a process of their own.",
                                        p.definition.folder_name,
                                        cuts.process_compatible_cuts,
                                        cuts.multi_edge_candidate_cuts,
                                        supergraph.graph.name
                                    ));
                                }
                            }
                            p.collection.add_cross_section(cross_section);
                        }
                        _ => unreachable!(),
                    }
                    integrand_name
                } else {
                    let process = Process::from_graph_list(
                        spec.process_definition.folder_name.clone(),
                        integrand_base_name.clone(),
                        graphs,
                        generation_type,
                        Some(spec.process_definition),
                        None,
                        model,
                    )?;
                    state.process_list.add_process(process);
                    integrand_base_name
                };
                if !args.only_diagrams {
                    let generated_integrand_name_for_compile = generated_integrand_name.clone();
                    let generation = state.generate_integrand(
                        global_settings,
                        runtime_settings.into(),
                        this_process_id,
                        Some(generated_integrand_name),
                    )?;
                    let mut reports = generation.reports;
                    if global_settings.generation.evaluator.compile
                        && global_settings
                            .generation
                            .compile
                            .requires_external_compilation()
                    {
                        merge_generated_graph_reports(
                            &mut reports,
                            compile_integrands_for_generation(
                                state,
                                compile_folder,
                                override_existing_compiled,
                                global_settings,
                                Some(this_process_id),
                                Some(generated_integrand_name_for_compile),
                                self.keep_sources,
                            )?,
                        );
                    }
                    finish_generation(state, &reports, generation.resources);
                    Ok(())
                } else {
                    info!(
                        "Only diagram generation was requested, skipping integrand generation. You can generate integrands later using the '{}' command.",
                        "generate existing <options>".green()
                    );
                    Ok(())
                }
            }
            Some(GenerateCmd::Existing(process_args)) => {
                let process_id = state.resolve_process_ref(process_args.process.as_ref())?;

                let generation = state.generate_integrand(
                    global_settings,
                    runtime_settings.into(),
                    process_id,
                    process_args.integrand_name.clone(),
                )?;
                let mut reports = generation.reports;
                if global_settings.generation.evaluator.compile
                    && global_settings
                        .generation
                        .compile
                        .requires_external_compilation()
                {
                    merge_generated_graph_reports(
                        &mut reports,
                        compile_integrands_for_generation(
                            state,
                            compile_folder,
                            override_existing_compiled,
                            global_settings,
                            Some(process_id),
                            process_args.integrand_name.clone(),
                            self.keep_sources,
                        )?,
                    );
                }
                finish_generation(state, &reports, generation.resources);
                Ok(())
            }
            None => {
                let generation =
                    state.generate_integrands(global_settings, runtime_settings.into())?;
                let mut reports = generation.reports;
                if global_settings.generation.evaluator.compile
                    && global_settings
                        .generation
                        .compile
                        .requires_external_compilation()
                {
                    merge_generated_graph_reports(
                        &mut reports,
                        compile_integrands_for_generation(
                            state,
                            compile_folder,
                            override_existing_compiled,
                            global_settings,
                            None,
                            None,
                            self.keep_sources,
                        )?,
                    );
                }
                finish_generation(state, &reports, generation.resources);
                Ok(())
            }
        }
    }
}

#[derive(Args, Debug, Clone, Serialize, Deserialize, JsonSchema, PartialEq)]
pub struct ProcessArgs {
    /// Process reference: `#<id>`, `name:<name>`, or `<id>/<name>`
    #[arg(
        long = "process",
        short = 'p',
        value_name = "PROCESS",
        completion_process_selector(crate::completion::SelectorKind::Any)
    )]
    pub process: Option<ProcessRef>,

    /// Optional human-readable integrand name used to disambiguate the process
    #[arg(
        long = "integrand-name",
        short = 'i',
        completion_integrand_selector(crate::completion::SelectorKind::Any)
    )]
    pub integrand_name: Option<String>,
}

/// A parsed CLI specification with phase settings owned by the saved definition.
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema, PartialEq)]
pub struct ProcessSpec {
    #[schemars(with = "serde_json::Value")]
    pub process_definition: ProcessDefinition,
}

impl ProcessSpec {
    fn particle_name(model: &Model, selector: &ParticleSelector) -> String {
        selector
            .resolve(model)
            .and_then(|id| model.particle_by_id(id).map_err(Into::into))
            .map(|particle| particle.name.to_ascii_lowercase())
            .unwrap_or_else(|_| selector.to_string())
    }

    fn order_terms(orders: &BTreeMap<String, Range>, squared: bool, shell: bool) -> Vec<String> {
        let mut terms = Vec::new();
        for (name, range) in orders {
            let name = if squared {
                format!("{name}{}", if shell { "sq" } else { "^2" })
            } else {
                name.clone()
            };
            let (min, max) = range.bounds();
            if max == Some(min) {
                terms.push(format!("{name}{}{min}", if shell { "_eq_" } else { "==" }));
            } else {
                if min > 0 {
                    terms.push(format!("{name}{}{min}", if shell { "_ge_" } else { ">=" }));
                }
                if let Some(max) = max {
                    terms.push(format!("{name}{}{max}", if shell { "_le_" } else { "<=" }));
                }
            }
        }
        terms
    }

    fn plain_orders(&self) -> &BTreeMap<String, Range> {
        let request = &self.process_definition.request;
        match request.kind() {
            GenerationType::Amplitude => &request.orders().plain,
            GenerationType::CrossSection => &request.cuts().amplitude.orders.plain,
        }
    }

    /// Deterministic shell name derived from the resolved request.
    pub fn process_shell_name(&self, model: &Model, short: bool) -> String {
        let request = &self.process_definition.request;
        let sanitize = |s: &str| s.replace('~', "x").replace('+', "p").replace('-', "m");
        let states = |particles: &[ParticleSelector]| {
            if particles.is_empty() {
                "empty".to_owned()
            } else {
                particles
                    .iter()
                    .map(|p| Self::particle_name(model, p))
                    .collect::<String>()
            }
        };
        let finals = request
            .process()
            .outgoing_alternatives()
            .iter()
            .map(|s| states(s))
            .collect::<Vec<_>>()
            .join("_or_");
        let mut pieces = vec![sanitize(&format!(
            "{}_{finals}",
            states(request.process().incoming())
        ))];
        if !short {
            let mut veto = request
                .restrictions()
                .particle_exclude
                .iter()
                .map(|p| Self::particle_name(model, p))
                .collect::<Vec<_>>();
            veto.sort();
            if !veto.is_empty() {
                pieces.push(sanitize(&format!("no__{}", veto.join("_"))));
            }
            for terms in [
                Self::order_terms(self.plain_orders(), false, true),
                Self::order_terms(&request.orders().squared, true, true),
            ] {
                if !terms.is_empty() {
                    pieces.push(terms.join("__"));
                }
            }
            if !request.orders().perturbative.is_empty() {
                pieces.push(
                    request
                        .orders()
                        .perturbative
                        .iter()
                        .map(|(name, n)| format!("{name}loop_eq_{n}"))
                        .collect::<Vec<_>>()
                        .join("__"),
                );
            }
        }
        pieces.join("-")
    }

    /// Canonical text for the shared process grammar.
    pub fn repr_str(&self, model: &Model) -> String {
        let request = &self.process_definition.request;
        let states = |particles: &[ParticleSelector]| {
            if particles.is_empty() {
                "{}".to_owned()
            } else {
                particles
                    .iter()
                    .map(|p| Self::particle_name(model, p))
                    .collect::<Vec<_>>()
                    .join(" ")
            }
        };
        let finals = request.process().outgoing_alternatives();
        let final_text = if finals.len() == 1 {
            states(&finals[0])
        } else {
            format!(
                "{{ {} }}",
                finals
                    .iter()
                    .map(|s| states(s))
                    .collect::<Vec<_>>()
                    .join(", ")
            )
        };
        let mut out = vec![
            states(request.process().incoming()),
            ">".to_owned(),
            final_text,
        ];
        let mut veto = request
            .restrictions()
            .particle_exclude
            .iter()
            .map(|p| Self::particle_name(model, p))
            .collect::<Vec<_>>();
        veto.sort();
        if !veto.is_empty() {
            out.push("/".to_owned());
            out.extend(veto);
        }
        for clause in &request.restrictions().particle_allow {
            let mut names = clause
                .iter()
                .map(|p| Self::particle_name(model, p))
                .collect::<Vec<_>>();
            names.sort();
            out.push("|".to_owned());
            out.extend(names);
        }
        out.extend(Self::order_terms(self.plain_orders(), false, false));
        out.push("[".to_owned());
        if request.kind() == GenerationType::CrossSection {
            let (min, max) = request.cuts().amplitude.loops.bounds();
            if max == Some(min) {
                out.push(format!("{{{min}}}"));
            }
        }
        match request.loops() {
            Loops::Total(range) => out.push(format!("{{{}}}", range.start())),
            Loops::Forward(range) => out.push(format!("{{{{{}}}}}", range.start())),
        }
        for (name, n) in &request.orders().perturbative {
            out.push(if *n == 1 {
                name.clone()
            } else {
                format!("{name}={n}")
            });
        }
        out.push("]".to_owned());
        out.extend(Self::order_terms(&request.orders().squared, true, false));
        out.join(" ")
    }
}

#[derive(Debug, Error)]
pub enum ParseError {
    #[error(transparent)]
    Request(#[from] RequestParseError),
    #[error(transparent)]
    Generation(#[from] GenerationError),
    #[error("invalid lmb specification: {0}")]
    InvalidLmbSpec(ParseIntError),
    #[error("{0} requires an inclusive minimum and maximum")]
    InvalidRange(&'static str),
    #[error("invalid external-state projector: {0}")]
    InvalidProjector(String),
    #[error("invalid numerator prefactor: {0}")]
    InvalidNumeratorPrefactor(String),
}

impl SpecArgs {
    fn range(values: &Option<Vec<usize>>, name: &'static str) -> Result<Range, ParseError> {
        Self::range_or(values, name, Range::Unrestricted)
    }

    fn range_or(
        values: &Option<Vec<usize>>,
        name: &'static str,
        default: Range,
    ) -> Result<Range, ParseError> {
        match values.as_deref() {
            None => Ok(default),
            Some([min, max]) if min <= max => Ok((*min..=*max).into()),
            Some(_) => Err(ParseError::InvalidRange(name)),
        }
    }

    fn veto(
        enabled: Option<bool>,
        massive: Option<bool>,
        massless: Option<bool>,
        defaults: Veto,
    ) -> Veto {
        if enabled == Some(false) {
            return Veto::default();
        }
        let defaults = if enabled == Some(true) {
            defaults
        } else {
            Veto::default()
        };
        Veto {
            massive: massive.unwrap_or(defaults.massive),
            massless: massless.unwrap_or(defaults.massless),
        }
    }
}

pub fn parse_spec_with_model(
    args: &SpecArgs,
    kind: GenerationType,
    model: &Model,
) -> Result<ProcessSpec, ParseError> {
    let mut request = Request::parse(model, kind, &args.tokens.join(" "), None)?;
    let mut restrictions = feynkit_generator::Restrict::new();
    if let Some(allowed) = &args.allowed_vertex_interactions {
        restrictions =
            restrictions.only_vertices(allowed.iter().cloned().map(VertexSelector::Name));
    }
    if let Some(vetoed) = &args.veto_vertex_interactions {
        restrictions =
            restrictions.exclude_vertices(vetoed.iter().cloned().map(VertexSelector::Name));
    }
    let topology = TopologyRules {
        bridges: args.max_n_bridges.map_or(Bridges::Any, Bridges::AtMost),
        self_loops: !args.filter_self_loop.unwrap_or(false),
        zero_flow_edges: !args.filter_zero_flow_edges.unwrap_or(true),
        self_energies: SpecArgs::veto(
            args.filter_selfenergies,
            args.veto_self_energy_of_massive_lines,
            args.veto_self_energy_of_massless_lines,
            Veto::all(),
        ),
        tadpoles: SpecArgs::veto(
            args.filter_tadpoles,
            args.veto_tadpoles_attached_to_massive_lines,
            args.veto_tadpoles_attached_to_massless_lines,
            Veto::all(),
        ),
        snails: SpecArgs::veto(
            args.filter_snails,
            args.veto_snails_attached_to_massive_lines,
            args.veto_snails_attached_to_massless_lines,
            Veto::massless(),
        ),
        fermion_loops: SpecArgs::range(&args.number_of_fermion_loops, "--number-of-fermion-loops")?,
        factorized_loops: SpecArgs::range(
            &args.number_of_factorized_loop_subtopologies,
            "--number-of-factorized-loop-subtopologies",
        )?,
        ..TopologyRules::default()
    };
    let amplitude_lr =
        kind == GenerationType::Amplitude && args.symmetrize_left_right_states.unwrap_or(false);
    let symmetrize = Symmetrize {
        initial: args.symmetrize_initial_states.unwrap_or(amplitude_lr),
        final_state: args.symmetrize_final_states.unwrap_or(amplitude_lr),
        external_fermions: args
            .allow_symmetrization_of_external_fermions_in_amplitudes
            .unwrap_or(false),
        left_right: amplitude_lr,
    };
    let mut cuts = request.cuts().clone();
    // Cross sections default to main's cut ranges: one blob on each side and no spectators.
    let (blobs, spectators) = if kind == GenerationType::CrossSection {
        (Range::from(1..=1), Range::from(0..=0))
    } else {
        (Range::Unrestricted, Range::Unrestricted)
    };
    cuts.blobs = SpecArgs::range_or(&args.n_cut_blobs, "--n-cut-blobs", blobs)?;
    cuts.spectators = SpecArgs::range_or(&args.n_cut_spectators, "--n-cut-spectators", spectators)?;
    cuts.sewn_tadpoles = args.filter_cross_section_tadpoles.unwrap_or(false);
    cuts.symmetrize_left_right =
        kind == GenerationType::CrossSection && args.symmetrize_left_right_states.unwrap_or(false);
    request = request
        .with_restrict(restrictions)
        .with_topology(topology)
        .with_cuts(cuts)
        .with_symmetrize(symmetrize);
    request.validate_in(model)?;
    let mut definition = ProcessDefinition::new(request);
    definition.grouping = build_grouping_option(args);
    definition.numerators.naming =
        Naming::prefix(args.graph_prefix.clone().unwrap_or_else(|| "GL".to_owned()));
    definition.numerators.filter_zero_color = args.filter_zero_color;
    if let Some(selected) = &args.select_graphs {
        definition.selection = definition.selection.select_names(selected.clone());
    }
    if let Some(vetoed) = &args.veto_graphs {
        definition.selection = definition.selection.veto_names(vetoed.clone());
    }
    if let Some(bases) = &args.loop_momentum_bases {
        for basis in bases {
            let edges = basis
                .value
                .split(',')
                .flat_map(str::split_whitespace)
                .map(|edge| edge.parse::<usize>().map(EdgeId))
                .collect::<Result<Vec<_>, _>>()
                .map_err(ParseError::InvalidLmbSpec)?;
            definition.numerators = definition
                .numerators
                .with_named_loop_momentum_basis(&basis.key, edges);
        }
    }
    if let Some(projector) = &args.global_prefactor_projector {
        let projector = symbols::parse_expression(projector, namespace!(), Some(model))
            .map_err(|error| ParseError::InvalidProjector(error.to_string()))?;
        let projector = CompactSlotSpelling::normalize(projector)
            .map_err(|error| ParseError::InvalidProjector(error.to_string()))?;
        Aind::validate_model_projector_slots(projector.as_view())
            .map_err(|error| ParseError::InvalidProjector(error.to_string()))?;
        definition.numerators.projector = Some(projector);
    }
    if let Some(prefactor) = &args.global_prefactor_num {
        let prefactor = symbols::parse_expression(prefactor, namespace!(), Some(model))
            .map_err(|error| ParseError::InvalidNumeratorPrefactor(error.to_string()))?;
        definition.numerators.prefactor = prefactor;
    }
    let mut spec = ProcessSpec {
        process_definition: definition,
    };
    spec.process_definition.folder_name = args
        .process_name
        .clone()
        .unwrap_or_else(|| spec.process_shell_name(model, true));
    Ok(spec)
}

/// Parse a `--process-spec` string for `import graphs`.
///
/// Imported graphs are supplied directly by the caller rather than grouped by
/// FeynKit, so the process definition records `Grouping::None` (matching
/// `ProcessDefinition::from_graph_list`) instead of the vacuum generator default.
pub(crate) fn parse_process_spec_string(
    spec: &str,
    kind: GenerationType,
    model: &Model,
) -> Result<ProcessSpec, ParseError> {
    let mut parsed = parse_spec_with_model(&SpecArgs::from_process_spec_string(spec), kind, model)?;
    parsed.process_definition.grouping = Grouping::None;
    Ok(parsed)
}

/// A medium weights each line by its statistics, chemical potential, and
/// orientation, which its propagator denominator does not record. Disabling
/// `identify_equal_denominators` switches FeynKit grouping to key internal
/// lines by propagator class, spin, and canonical expanded chemical potential
/// (and to preserve orientation on directed lines with non-zero chemical
/// potential).
fn separate_species_in_medium(grouping: &mut Grouping, medium: MediumMode) {
    if medium == MediumMode::Vacuum {
        return;
    }
    if let Grouping::Identical(options)
    | Grouping::UpToSign(options)
    | Grouping::UpToScalar(options) = grouping
    {
        options.identify_equal_denominators = false;
    }
}

fn build_grouping_option(args: &SpecArgs) -> Grouping {
    args.numerator_aware_isomorphism_grouping
        .unwrap_or(GroupingChoice::GroupIdenticalGraphsUpToScalarRescaling)
        .to_strategy(
            args.numerical_samples_seed,
            args.number_of_samples_for_numerator_comparisons,
            args.consider_internal_masses_only_in_numerator_isomorphisms,
            args.fully_numerical_substitution_when_comparing_numerators,
            args.compare_canonized_numerator,
            args.symmetric_left_right_polarizations,
        )
}

// =================== Tests ===================

#[cfg(test)]
mod tests {
    use super::*;
    use crate::command_parser;
    use crate::commands::Commands;
    use crate::Repl;
    use clap::Parser;
    use feynkit_generator::{NumeratorOptions, Run};
    use gammalooprs::initialisation::test_initialise;
    use gammalooprs::processes::ProcessCollection;
    use gammalooprs::utils::{self, load_generic_model};
    use spenso::structure::partial::PartialStructureExt;
    use spenso::structure::slot::DummyAind;
    use std::collections::BTreeSet;
    use std::sync::Arc;
    use std::time::Duration;
    use symbolica::{parse, symbol};
    use toml::Table as TomlTable;

    #[test]
    fn media_keep_lines_of_equal_denominators_apart_in_grouping() {
        for (medium, identified) in [
            (MediumMode::Vacuum, true),
            (MediumMode::ThermodynamicEquilibrium, false),
            (MediumMode::ZeroTemperatureEquilibrium, false),
        ] {
            let mut grouping = Grouping::UpToScalar(GraphGroupingOptions::default());
            separate_species_in_medium(&mut grouping, medium);
            assert_eq!(
                grouping,
                Grouping::UpToScalar(GraphGroupingOptions {
                    identify_equal_denominators: identified,
                    ..GraphGroupingOptions::default()
                })
            );
        }
        let mut none = Grouping::None;
        separate_species_in_medium(&mut none, MediumMode::ThermodynamicEquilibrium);
        assert_eq!(none, Grouping::None);
    }

    #[test]
    fn parse_process_spec_string_records_ungrouped_for_medium_reuse() {
        let model = load_generic_model("sm");
        let parsed =
            parse_process_spec_string("g > g [{2}] | g u", GenerationType::Amplitude, &model)
                .expect("process spec should parse");
        assert_eq!(parsed.process_definition.grouping, Grouping::None);
        let mut settings = GlobalSettings::default();
        settings.generation.medium.mode = MediumMode::ThermodynamicEquilibrium;
        settings
            .generation
            .validate_for_grouping(&parsed.process_definition.grouping)
            .expect("imported graphs with --process-spec must be accepted in thermal modes");
    }

    #[test]
    fn thermal_xs_generation_is_rejected_before_changing_processes() -> Result<()> {
        use gammalooprs::processes::ProcessCollection;

        let model = load_generic_model("sm");
        let request = |kind| {
            let loops = match kind {
                GenerationType::Amplitude => Loops::total(0..=0),
                GenerationType::CrossSection => Loops::forward(1..=1),
            };
            Request::parse(&model, kind, "a > d d~", Some(loops))
        };
        let mut state = State::new_test();
        let mut cross_sections = BTreeMap::new();
        cross_sections.insert(
            "default".to_string(),
            CrossSection::from_graph_list("default".to_string(), vec![])?,
        );
        state.process_list.add_process(Process {
            definition: ProcessDefinition::new(request(GenerationType::CrossSection)?),
            settings_history: None,
            collection: ProcessCollection::CrossSections(cross_sections),
        });
        let mut settings = GlobalSettings::default();
        let runtime = RuntimeSettings::default();
        let temp = tempfile::tempdir()?;

        for mode in [
            MediumMode::ThermodynamicEquilibrium,
            MediumMode::ZeroTemperatureEquilibrium,
        ] {
            settings.generation.medium.mode = mode;
            for command in [
                "generate xs a > d d~ --clear-existing-processes",
                "generate xs a > d d~ --only-diagrams --clear-existing-processes",
                "generate existing -p 0",
                "generate existing -p 0 --integrand-name default",
                "generate",
            ] {
                let repl = Repl::try_parse_from(
                    std::iter::once("gammaloop").chain(command.split_whitespace()),
                )?;
                let Commands::Generate(generate) = repl.command else {
                    unreachable!();
                };
                let error = generate
                    .run(&mut state, temp.path(), false, &settings, &runtime)
                    .unwrap_err();
                assert!(error.to_string().contains("`xs`"), "{command}: {error}");
                assert!(error.to_string().contains("not supported"));
                assert_eq!(state.process_list.processes.len(), 1);
                assert!(state.process_list.processes[0].settings_history.is_none());
            }
        }
        // The amplitude must remain untouched when a later cross section
        // rejects the batch settings. Empty graphs isolate preprocessing order.
        let vacuum_settings = GlobalSettings::default();
        state.process_list.processes.insert(
            0,
            Process {
                definition: ProcessDefinition {
                    folder_name: "amplitude".to_string(),
                    ..ProcessDefinition::new(request(GenerationType::Amplitude)?)
                },
                settings_history: Some(vacuum_settings.clone()),
                collection: ProcessCollection::Amplitudes(BTreeMap::from([(
                    "default".to_string(),
                    Amplitude::from_graph_list("default", vec![])?,
                )])),
            },
        );
        state.process_list.processes[1].definition.process_id = 1;
        settings.generation.threshold_subtraction.enable_thresholds = false;
        for mode in [
            MediumMode::ThermodynamicEquilibrium,
            MediumMode::ZeroTemperatureEquilibrium,
        ] {
            settings.generation.medium.mode = mode;
            let error = Generate {
                keep_sources: false,
                mode: None,
            }
            .run(&mut state, temp.path(), false, &settings, &runtime)
            .unwrap_err();
            assert!(error.to_string().contains("`xs`"), "{mode:?}: {error}");
            assert!(error.to_string().contains("not supported"));
            assert_eq!(state.process_list.processes.len(), 2);
            assert!(
                state.process_list.processes[0].settings_history.as_ref() == Some(&vacuum_settings),
                "failed batch generation changed the preceding amplitude's settings in {mode:?}"
            );
            assert!(state.process_list.processes[1].settings_history.is_none());
        }
        assert_eq!(std::fs::read_dir(temp.path())?.count(), 0);
        Ok(())
    }

    #[test]
    fn ltd_medium_generation_is_rejected_before_mutating_processes() -> Result<()> {
        use gammalooprs::{
            processes::ProcessCollection,
            settings::global::{MediumMode, RepresentationMode},
        };
        let temp = tempfile::tempdir()?;
        let model = load_generic_model("sm");
        for mode in [
            MediumMode::ThermodynamicEquilibrium,
            MediumMode::ZeroTemperatureEquilibrium,
        ] {
            for representations in [
                vec![RepresentationMode::Ltd],
                vec![RepresentationMode::Cff, RepresentationMode::Ltd],
                vec![RepresentationMode::Ltd, RepresentationMode::Cff],
            ] {
                let mut state = State::new_test();
                let definition = ProcessDefinition {
                    folder_name: "preserved".to_owned(),
                    ..ProcessDefinition::new(Request::parse(
                        &model,
                        GenerationType::Amplitude,
                        "a > d d~",
                        Some(Loops::total(0..=0)),
                    )?)
                };
                state.process_list.add_process(Process {
                    definition: definition.clone(),
                    settings_history: None,
                    collection: ProcessCollection::Amplitudes(BTreeMap::new()),
                });
                let mut settings = GlobalSettings::default();
                settings.generation.medium.mode = mode;
                settings.generation.three_dimensional_representations = representations;
                for command in [
                    "generate amp invalid --clear-existing-processes",
                    "generate amp invalid --only-diagrams --clear-existing-processes",
                    "generate existing -p 0",
                    "generate",
                ] {
                    let repl = Repl::try_parse_from(
                        std::iter::once("gammaloop").chain(command.split_whitespace()),
                    )?;
                    let Commands::Generate(generate) = repl.command else {
                        unreachable!()
                    };
                    let error = generate
                        .run(
                            &mut state,
                            temp.path(),
                            false,
                            &settings,
                            &RuntimeSettings::default(),
                        )
                        .unwrap_err();
                    assert!(
                        error.to_string().contains("LTD does not support"),
                        "{command}: {error}"
                    );
                    assert_eq!(state.process_list.processes.len(), 1);
                    assert_eq!(state.process_list.processes[0].definition, definition);
                    assert!(state.process_list.processes[0].settings_history.is_none());
                }
            }
        }
        assert_eq!(std::fs::read_dir(temp.path())?.count(), 0);
        Ok(())
    }

    #[test]
    fn remove_compiled_cpp_sources_only_removes_sources_with_matching_libraries() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let compiled_source = temp.path().join("integrand.cpp");
        let compiled_library = temp.path().join("integrand.so");
        let uncompiled_source = temp.path().join("orphan.cpp");
        std::fs::write(&compiled_source, "compiled source")?;
        std::fs::write(&compiled_library, "compiled library")?;
        std::fs::write(&uncompiled_source, "orphan source")?;

        let removed_count = remove_compiled_cpp_sources(temp.path())?;

        assert_eq!(removed_count, 1);
        assert!(!compiled_source.exists());
        assert!(compiled_library.is_file());
        assert!(uncompiled_source.is_file());
        Ok(())
    }

    #[test]
    fn generation_preflight_preserves_processes_before_parsing_or_clearing() -> Result<()> {
        use gammalooprs::processes::ProcessCollection;
        use gammalooprs::settings::global::RepresentationMode;

        let temp = tempfile::tempdir()?;
        let model = load_generic_model("sm");
        for amplitude in [true, false] {
            for invalid_generation in [true, false] {
                let mut state = State::new_test();
                let definition = ProcessDefinition {
                    folder_name: "preserved".to_owned(),
                    ..ProcessDefinition::new(Request::parse(
                        &model,
                        GenerationType::Amplitude,
                        "a > d d~",
                        Some(Loops::total(0..=0)),
                    )?)
                };
                state.process_list.processes.push(Process {
                    definition: definition.clone(),
                    settings_history: None,
                    collection: ProcessCollection::Amplitudes(BTreeMap::new()),
                });
                let mut global = GlobalSettings::default();
                let mut runtime = RuntimeSettings::default();
                let expected = if invalid_generation {
                    global.generation.three_dimensional_representations =
                        vec![RepresentationMode::Ltd];
                    "local_uv_cts_from_expanded_4d_integrands = true"
                } else {
                    runtime.stability.levels[0].three_dimensional_representation =
                        Some(RepresentationMode::Ltd);
                    "runtime.stability.levels[0].three_dimensional_representation"
                };
                // An invalid spec and empty model would fail if parsing or
                // diagram generation ran before the settings preflight.
                let mut args = base_args("invalid process specification");
                args.only_diagrams = false;
                args.clear_existing_processes = true;
                let command = Generate {
                    keep_sources: false,
                    mode: Some(if amplitude {
                        GenerateCmd::Amp(args)
                    } else {
                        GenerateCmd::Xs(args)
                    }),
                };
                let error = command
                    .run(&mut state, temp.path(), true, &global, &runtime)
                    .unwrap_err();
                assert!(error.to_string().contains(expected), "{error:?}");
                assert_eq!(state.process_list.processes.len(), 1);
                assert_eq!(state.process_list.processes[0].definition, definition);
                assert!(std::fs::read_dir(temp.path())?.next().is_none());
            }
        }
        Ok(())
    }

    #[test]
    fn generation_only_diagrams_ignores_integrand_representation_settings() -> Result<()> {
        use gammalooprs::processes::ProcessCollection;
        use gammalooprs::settings::global::RepresentationMode;

        test_initialise()?;
        let temp = tempfile::tempdir()?;
        let mut state = State::new_test();
        state.model = load_generic_model("sm");
        let mut global = GlobalSettings::default();
        global.generation.three_dimensional_representations = vec![RepresentationMode::Ltd];
        global
            .generation
            .uv
            .local_uv_cts_from_expanded_4d_integrands = true;
        let mut runtime = RuntimeSettings::default();
        runtime.stability.levels[0].three_dimensional_representation =
            Some(RepresentationMode::Cff);
        let mut args = base_args("a > d d~ [ {0} ]");
        args.process_name = Some("diagrams_only".to_owned());
        Generate {
            keep_sources: false,
            mode: Some(GenerateCmd::Amp(args)),
        }
        .run(&mut state, temp.path(), true, &global, &runtime)?;
        assert_eq!(state.process_list.processes.len(), 1);
        let ProcessCollection::Amplitudes(amplitudes) = &state.process_list.processes[0].collection
        else {
            panic!("expected an amplitude process");
        };
        let amplitude = &amplitudes["default"];
        assert!(!amplitude.graphs.is_empty());
        assert!(amplitude.integrand.is_none());
        assert!(std::fs::read_dir(temp.path())?.next().is_none());
        Ok(())
    }

    #[test]
    fn spectator_selected_cross_sections_are_listed_exported_and_refuse_integrands() -> Result<()> {
        use gammalooprs::graph::Graph;
        use gammalooprs::processes::{DotExportSettings, ProcessCollection};

        test_initialise()?;
        let temp = tempfile::tempdir()?;
        let global = GlobalSettings::default();
        let runtime = RuntimeSettings::default();
        let run = |state: &mut State, args: SpecArgs| {
            Generate {
                keep_sources: false,
                mode: Some(GenerateCmd::Xs(args)),
            }
            .run(state, temp.path(), true, &global, &runtime)
        };
        let new_state = || {
            let mut state = State::new_test();
            state.model = load_generic_model("sm");
            state
        };
        // One-loop forward graphs with a three-Higgs final state have no spectator-free cut,
        // so `--n-cut-spectators 0 1` selects them only through spectator cuts, as on main,
        // and the default `0 0` generates none of them.
        let spectator_args = |spectators: Option<Vec<usize>>, only_diagrams: bool| {
            let mut args = base_args("H H > H H H | H [ {{1}} ]");
            args.process_name = Some("spectators".to_owned());
            args.n_cut_spectators = spectators;
            args.filter_selfenergies = Some(false);
            args.filter_snails = Some(false);
            args.filter_tadpoles = Some(false);
            args.only_diagrams = only_diagrams;
            args
        };
        let supergraph_count = |state: &State| {
            let ProcessCollection::CrossSections(cross_sections) =
                &state.process_list.processes[0].collection
            else {
                panic!("expected a cross-section process");
            };
            cross_sections["default"].supergraphs.len()
        };

        let mut state = new_state();
        let error = run(&mut state, spectator_args(None, true));
        // The default range selects nothing: either no process is stored or it is empty.
        if error.is_ok() && !state.process_list.processes.is_empty() {
            assert_eq!(supergraph_count(&state), 0);
        }

        let mut state = new_state();
        run(&mut state, spectator_args(Some(vec![0, 1]), true))?;
        let ProcessCollection::CrossSections(cross_sections) =
            &state.process_list.processes[0].collection
        else {
            panic!("expected a cross-section process");
        };
        let supergraphs = &cross_sections["default"].supergraphs;
        assert!(!supergraphs.is_empty());
        for supergraph in supergraphs {
            assert!(supergraph.cuts.is_empty());
            assert!(!supergraph.graph.finalized_spectator_cuts.is_empty());
            // `save dot` and `import graphs` keep the selection-only state.
            let dot = supergraph
                .graph
                .dot_serialize(&DotExportSettings::default())
                .unwrap();
            let imported = Graph::from_dot(&dot, &state.model)?;
            assert_eq!(imported.len(), 1);
            assert_eq!(
                imported[0].finalized_spectator_cuts,
                supergraph.graph.finalized_spectator_cuts
            );
        }

        // The normal command path stores the diagrams and refuses the integrand, naming them.
        let mut refused = new_state();
        let error = run(&mut refused, spectator_args(Some(vec![0, 1]), false)).unwrap_err();
        let message = format!("{error:?}");
        assert!(
            message.contains("were selected only through spectator cuts"),
            "{message}"
        );
        assert!(message.contains("-S/--n-cut-spectators 0 0"), "{message}");
        let ProcessCollection::CrossSections(cross_sections) =
            &refused.process_list.processes[0].collection
        else {
            panic!("expected a cross-section process");
        };
        let cross_section = &cross_sections["default"];
        assert!(cross_section.integrand.is_none());
        assert_eq!(cross_section.supergraphs.len(), supergraphs.len());
        for supergraph in &cross_section.supergraphs {
            assert!(message.contains(&supergraph.graph.name), "{message}");
        }
        Ok(())
    }

    #[test]
    fn an_append_that_would_lose_cutkosky_cuts_is_refused() -> Result<()> {
        test_initialise()?;
        const LO: &str = "a > d d~ | a d d~ g ghG ghG~ QCD^2==0 QED^2==2 [{{1}} QCD=0]";
        const NLO: &str = "a > d d~ | a d d~ g ghG ghG~ QCD^2==2 QED^2==2 [{{2}} QCD=1]";
        // Only the cuts without a loop on either side.
        const NLO_REAL: &str = "a > d d~ | a d d~ g ghG ghG~ QCD^2==2 QED^2==2 [{0} {{2}} QCD=1]";
        // Two graphs, of which only the one with the other quark would lose its cut.
        const TWO_QUARKS: &str =
            "a > {d d~, u u~} | a d d~ u u~ g ghG ghG~ QCD^2==0 QED^2==2 [{{1}} QCD=0]";
        // Two graphs with one cut each, through one edge.
        const ONE_EDGE: &str = "e+ e- > z | e+ e- z G0 ghZ ghZ~ [{{0}}]";
        let temp = tempfile::tempdir()?;
        let mut global = GlobalSettings::default();
        let runtime = RuntimeSettings::default();
        let run = |state: &mut State, global: &GlobalSettings, integrand: &str, request: &str| {
            let mut args = base_args(request);
            args.append = true;
            args.process_name = Some("a_ddx".to_owned());
            args.integrand_name = Some(integrand.to_owned());
            args.filter_selfenergies = Some(true);
            args.filter_snails = Some(true);
            args.filter_tadpoles = Some(true);
            args.n_cut_blobs = Some(vec![1, 1]);
            args.n_cut_spectators = Some(vec![0, 0]);
            // This request also asks for its integrand: it is refused before that is built.
            args.only_diagrams = request != TWO_QUARKS;
            Generate {
                keep_sources: false,
                mode: Some(GenerateCmd::Xs(args)),
            }
            .run(state, temp.path(), false, global, &runtime)
        };
        let new_state = || {
            let mut state = State::new_test();
            state.model = load_generic_model("sm");
            state
        };
        // For each graph the cuts that it has and those that the process selects.
        let cuts = |state: &State, integrand: &str| -> Result<Vec<(usize, usize)>> {
            let [process] = state.process_list.processes.as_slice() else {
                panic!("expected one process");
            };
            let ProcessCollection::CrossSections(cross_sections) = &process.collection else {
                panic!("expected a cross-section process");
            };
            cross_sections[integrand]
                .supergraphs
                .iter()
                .map(|supergraph| {
                    let count = supergraph.cutkosky_cut_count_for_process(
                        &state.model,
                        &process.definition,
                        &GlobalSettings::default().generation,
                    )?;
                    Ok((
                        count.multi_edge_candidate_cuts,
                        count.process_compatible_cuts,
                    ))
                })
                .collect()
        };

        for (first, second, loss) in [
            (
                LO,
                NLO,
                "2 of the 3 Cutkosky cuts through more than one edge of the new graph 'GL0'",
            ),
            (
                NLO_REAL,
                NLO,
                "1 of the 3 Cutkosky cuts through more than one edge of the new graph 'GL0'",
            ),
            (
                LO,
                TWO_QUARKS,
                "0 of the 1 Cutkosky cuts through more than one edge of the new graph 'GL1'",
            ),
        ] {
            let mut state = new_state();
            run(&mut state, &global, "first", first)?;
            let before = state.process_list.processes[0].definition.clone();
            let error = run(&mut state, &global, "second", second)
                .unwrap_err()
                .to_string();
            assert!(error.contains(loss), "{error}");
            assert!(error.contains("--process-name"), "{error}");
            assert!(error.contains("process 'a_ddx'"), "{error}");
            let [process] = state.process_list.processes.as_slice() else {
                panic!("expected one process");
            };
            assert_eq!(process.definition, before);
            assert_eq!(process.collection.get_integrand_names(), ["first"]);
        }

        // The NLO request selects every cut of the LO graph. `force_cuts` narrows the
        // selection later, on purpose, and is no reason to refuse.
        let mut state = new_state();
        run(&mut state, &global, "NLO", NLO)?;
        global.generation.force_cuts = vec![vec!["no_such_edge".to_owned()]];
        run(&mut state, &global, "LO", LO)?;
        run(&mut state, &global, "again", NLO)?;
        assert_eq!(cuts(&state, "NLO")?, [(3, 3), (4, 4)]);
        assert_eq!(cuts(&state, "LO")?, [(1, 1)]);
        assert_eq!(cuts(&state, "again")?, cuts(&state, "NLO")?);
        // Cuts through one edge are never selected, so they are no loss.
        let mut state = new_state();
        run(&mut state, &global, "first", ONE_EDGE)?;
        run(&mut state, &global, "again", ONE_EDGE)?;
        assert_eq!(cuts(&state, "again")?, [(0, 0), (0, 0)]);
        Ok(())
    }

    #[test]
    fn selection_only_graphs_beside_physical_ones_refuse_the_integrand() -> Result<()> {
        test_initialise()?;
        let temp = tempfile::tempdir()?;
        let global: GlobalSettings = toml::from_str(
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
[generation.threshold_subtraction]
enable_thresholds = false
"#,
        )?;
        let runtime = RuntimeSettings::default();
        let run = |state: &mut State, mode: GenerateCmd| {
            Generate {
                keep_sources: false,
                mode: Some(mode),
            }
            .run(state, temp.path(), true, &global, &runtime)
        };
        let new_state = || {
            let mut state = State::new_test();
            state.model = load_generic_model("sm");
            state
        };
        // At one forward loop, `H H` has physical cuts, while `H H H` is selected only
        // through a spectator cut: `--n-cut-spectators 0 1` generates both kinds.
        let mixed_args = |spectators: Vec<usize>, only_diagrams: bool| {
            let mut args = base_args("H H > { H H, H H H } | H [ {{1}} ]");
            args.process_name = Some("mixed".to_owned());
            args.n_cut_spectators = Some(spectators);
            args.filter_selfenergies = Some(false);
            args.filter_snails = Some(false);
            args.filter_tadpoles = Some(false);
            args.only_diagrams = only_diagrams;
            args
        };
        let cross_section = |state: &State| {
            let ProcessCollection::CrossSections(cross_sections) =
                &state.process_list.processes[0].collection
            else {
                panic!("expected a cross-section process");
            };
            cross_sections["default"].clone()
        };
        let names = |cross_section: &CrossSection, selection_only: bool| {
            cross_section
                .supergraphs
                .iter()
                .filter(|supergraph| {
                    supergraph.graph.finalized_spectator_cuts.is_empty() != selection_only
                })
                .map(|supergraph| supergraph.graph.name.clone())
                .collect::<BTreeSet<_>>()
        };

        let mut state = new_state();
        run(&mut state, GenerateCmd::Xs(mixed_args(vec![0, 1], true)))?;
        let stored = cross_section(&state);
        let selection_only = names(&stored, true);
        let physical = names(&stored, false);
        assert!(!selection_only.is_empty(), "{physical:?}");
        assert!(!physical.is_empty(), "{selection_only:?}");

        // `generate existing` on the stored process refuses the integrand, names exactly the
        // selection-only graphs, and leaves the stored graphs unchanged.
        let refused_names = |message: &str| {
            message
                .split_once("graphs ")
                .and_then(|(_, rest)| rest.split_once(" were selected only through spectator cuts"))
                .map(|(names, _)| {
                    names
                        .split(", ")
                        .map(str::to_owned)
                        .collect::<BTreeSet<_>>()
                })
                .unwrap_or_else(|| panic!("{message}"))
        };
        let error = run(
            &mut state,
            GenerateCmd::Existing(ProcessArgs {
                process: None,
                integrand_name: None,
            }),
        )
        .unwrap_err();
        let message = format!("{error:?}");
        assert_eq!(refused_names(&message), selection_only, "{message}");
        for guidance in ["-S/--n-cut-spectators 0 0", "--veto-graphs"] {
            assert!(message.contains(guidance), "{message}");
        }
        let after = cross_section(&state);
        assert!(after.integrand.is_none());
        assert_eq!(names(&after, true), selection_only);
        assert_eq!(names(&after, false), physical);

        // So does the normal command path.
        let error = run(
            &mut new_state(),
            GenerateCmd::Xs(mixed_args(vec![0, 1], false)),
        )
        .unwrap_err();
        let message = format!("{error:?}");
        assert_eq!(refused_names(&message), selection_only, "{message}");

        // With `-S 0 0` the same process generates only graphs with physical cuts, and its
        // integrand is built.
        let mut state = new_state();
        run(&mut state, GenerateCmd::Xs(mixed_args(vec![0, 0], false)))?;
        let built = cross_section(&state);
        assert!(built.integrand.is_some());
        assert!(names(&built, true).is_empty());
        assert_eq!(names(&built, false).len(), physical.len());

        // Excluding the named graphs with `--veto-graphs`, as the error suggests, builds the
        // integrand from exactly the physical graphs listed under `-S 0 1`.
        let mut vetoed = mixed_args(vec![0, 1], false);
        vetoed.veto_graphs = Some(selection_only.iter().cloned().collect());
        let mut state = new_state();
        run(&mut state, GenerateCmd::Xs(vetoed))?;
        let built = cross_section(&state);
        assert!(built.integrand.is_some());
        assert!(names(&built, true).is_empty());
        assert_eq!(names(&built, false), physical);
        Ok(())
    }

    #[test]
    fn parse_generate_keep_sources_after_subcommand() {
        let repl =
            Repl::try_parse_from(["gammaloop", "generate", "existing", "--keep-sources"]).unwrap();

        match repl.command {
            Commands::Generate(generate) => {
                assert!(generate.keep_sources);
                assert!(matches!(generate.mode, Some(GenerateCmd::Existing(_))));
            }
            other => panic!("Expected generate command, got {other:?}"),
        }
    }

    #[test]
    fn generation_summary_includes_separator_and_total_row() {
        let reports = vec![
            GeneratedGraphReport {
                process_id: 0,
                integrand_name: "itg".to_string(),
                graph_name: "GL01".to_string(),
                stats: GraphGenerationStats {
                    timings: GenerationTimings {
                        evaluator_count: 2,
                        total_time: Duration::from_secs(4),
                        evaluator_spenso_time: Duration::from_secs(1),
                        evaluator_symbolica_time: Duration::from_secs(1),
                        evaluator_compile_time: Duration::from_secs(1),
                    },
                    ..GraphGenerationStats::default()
                },
            },
            GeneratedGraphReport {
                process_id: 0,
                integrand_name: "itg".to_string(),
                graph_name: "GL02".to_string(),
                stats: GraphGenerationStats {
                    timings: GenerationTimings {
                        evaluator_count: 3,
                        total_time: Duration::from_secs(6),
                        evaluator_spenso_time: Duration::from_secs(2),
                        evaluator_symbolica_time: Duration::ZERO,
                        evaluator_compile_time: Duration::from_secs(3),
                    },
                    ..GraphGenerationStats::default()
                },
            },
        ];

        let summary = render_generation_summary(&reports, 0, Some(4), None).unwrap();
        let plain = Regex::new(r"\x1b\[[0-9;]*m")
            .unwrap()
            .replace_all(&summary, "")
            .into_owned();

        assert!(plain.contains("Total"));
        assert!(plain.contains("5"));
        assert!(plain.contains("20%"));
        assert!(plain.contains("30%"));
        assert!(plain.contains("10%"));
        assert!(plain.contains("40%"));

        let lines = plain.lines().collect::<Vec<_>>();
        let total_line_index = lines
            .iter()
            .position(|line| line.contains("Total"))
            .expect("missing Total row");
        let separator_line = lines[..total_line_index]
            .iter()
            .rev()
            .find(|line| !line.trim().is_empty())
            .expect("missing line before Total row");
        assert!(
            separator_line.chars().any(|ch| "┼╪╫┿├┤".contains(ch)),
            "missing horizontal separator before Total row: {separator_line}"
        );
    }

    #[test]
    fn generation_summary_partitions_shared_work_and_preserves_representation_order() {
        use three_dimensional_reps::RepresentationMode;
        let mut stats = GraphGenerationStats {
            timings: GenerationTimings {
                evaluator_count: 6,
                total_time: Duration::from_secs(10),
                evaluator_spenso_time: Duration::from_secs(1),
                evaluator_symbolica_time: Duration::from_secs(2),
                evaluator_compile_time: Duration::from_secs(3),
            },
            ..GraphGenerationStats::default()
        };
        *stats.representation_mut(RepresentationMode::Ltd) = GenerationTimings {
            evaluator_count: 2,
            total_time: Duration::from_secs(3),
            evaluator_symbolica_time: Duration::from_secs(1),
            evaluator_compile_time: Duration::from_secs(1),
            ..GenerationTimings::default()
        };
        *stats.representation_mut(RepresentationMode::Cff) = GenerationTimings {
            evaluator_count: 3,
            total_time: Duration::from_secs(5),
            evaluator_spenso_time: Duration::from_secs(1),
            evaluator_symbolica_time: Duration::from_secs(1),
            evaluator_compile_time: Duration::from_secs(2),
        };
        let summary = render_generation_summary(
            &[GeneratedGraphReport {
                process_id: 0,
                integrand_name: "itg".to_string(),
                graph_name: "GL01".to_string(),
                stats,
            }],
            0,
            Some(1),
            None,
        )
        .unwrap();
        let plain = Regex::new(r"\x1b\[[0-9;]*m")
            .unwrap()
            .replace_all(&summary, "")
            .into_owned();
        let rows = plain
            .lines()
            .filter(|line| line.contains("GL01"))
            .collect::<Vec<_>>();
        assert_eq!(rows.len(), 4, "{plain}");
        for (row, scope, count, share) in [
            (rows[0], "all", 6, "100%"),
            (rows[1], "shared", 1, "20%"),
            (rows[2], "ltd", 2, "30%"),
            (rows[3], "cff", 3, "50%"),
        ] {
            let cells = row.split('│').map(str::trim).collect::<Vec<_>>();
            assert_eq!(cells[3], scope);
            assert_eq!(cells[4], count.to_string());
            assert!(cells[5].contains(share), "{row}");
        }
        assert!(plain.contains("counted once"));
    }

    fn base_args(tokens: &str) -> SpecArgs {
        SpecArgs {
            tokens: tokens.split_whitespace().map(str::to_owned).collect(),
            only_diagrams: true,
            ..SpecArgs::default()
        }
    }

    // Every fixture states its loop domain explicitly, just like a real CLI request.
    fn parse_ok_amp(s: &str) -> ProcessSpec {
        test_initialise().unwrap();
        parse_spec_with_model(
            &base_args(s),
            GenerationType::Amplitude,
            &load_generic_model("sm"),
        )
        .unwrap()
    }
    fn parse_ok_xs(s: &str) -> ProcessSpec {
        test_initialise().unwrap();
        parse_spec_with_model(
            &base_args(s),
            GenerationType::CrossSection,
            &load_generic_model("sm"),
        )
        .unwrap()
    }
    fn pdgs(
        selectors: impl IntoIterator<Item = impl std::borrow::Borrow<ParticleSelector>>,
    ) -> std::collections::BTreeSet<i64> {
        let model = load_generic_model("sm");
        selectors
            .into_iter()
            .map(|p| {
                model
                    .particle_by_id(p.borrow().resolve(&model).unwrap())
                    .unwrap()
                    .pdg_code
            })
            .collect()
    }

    #[test]
    fn topology_card_projector_crosses_the_current_cli_boundary() {
        let card: TomlTable =
            include_str!("../../../../benchmarks/performance/gg-hhh-topology.toml")
                .parse()
                .unwrap();
        let command = card["commands"].as_array().unwrap()[2].as_str().unwrap();
        let arguments = command_parser::split_command_line(command).unwrap();
        let parsed =
            Repl::try_parse_from(["gammaloop".to_owned()].into_iter().chain(arguments)).unwrap();
        let Commands::Generate(Generate {
            mode: Some(GenerateCmd::Amp(mut args)),
            ..
        }) = parsed.command
        else {
            panic!("expected the topology measurement's amplitude command")
        };
        let model = load_generic_model("sm");
        let spec = parse_spec_with_model(&args, GenerationType::Amplitude, &model).unwrap();
        // The card keeps the one-argument slots of earlier compact input; each names
        // model slot one.
        let compact = args.global_prefactor_projector.clone().unwrap();
        assert!(compact.contains("hedge(0)") && !compact.contains(",1)"));
        let model_slots = compact
            .replace("hedge(0)", "hedge(0,1)")
            .replace("hedge(1)", "hedge(1,1)");
        assert_eq!(
            spec.process_definition.numerators.projector,
            Some(parse!(&model_slots))
        );
        args.global_prefactor_projector = Some(model_slots);
        let explicit = parse_spec_with_model(&args, GenerationType::Amplitude, &model).unwrap();
        assert_eq!(
            explicit.process_definition.numerators.projector,
            spec.process_definition.numerators.projector
        );
        args.global_prefactor_projector = Some(compact.replacen("hedge(0)", "hedge(0,1)", 1));
        assert!(matches!(
            parse_spec_with_model(&args, GenerationType::Amplitude, &model),
            Err(ParseError::InvalidProjector(_))
        ));
        args.global_prefactor_projector =
            Some("ϵ(0,mink(4,hedge(0))) * g(cof(3,hedge(1)),cof(3,hedge(2)))".into());
        args.global_prefactor_num = Some("MT * Q(0,cind(0))^2".into());
        let shorthand_spec =
            parse_spec_with_model(&args, GenerationType::Amplitude, &model).unwrap();
        assert_eq!(
            shorthand_spec.process_definition.numerators.prefactor,
            parse!("UFO::MT * gammalooprs::Q(0,spenso::cind(0))^2"),
        );
        assert_eq!(
            shorthand_spec.process_definition.numerators.projector,
            Some(parse!(
                "gammalooprs::ϵ(0,spenso::mink(4,gammalooprs::hedge(0,1))) * \
                 spenso::g(spenso::cof(3,gammalooprs::hedge(1,1)),spenso::cof(3,gammalooprs::hedge(2,1)))"
            )),
        );
        args.global_prefactor_projector = None;
        args.global_prefactor_num = Some("Q(".into());
        assert!(matches!(
            parse_spec_with_model(&args, GenerationType::Amplitude, &model),
            Err(ParseError::InvalidNumeratorPrefactor(_))
        ));
    }

    #[test]
    fn supplied_projector_transports_composite_dimension_slots() {
        let model = utils::load_generic_model("sm");
        let _ = symbol!("gammaloop_api::projector_scalar_weight"; Scalar);
        let mut args = base_args("a > d d~ [{0}]");
        // Composite dimensions parse as native slots: momentum, metric and
        // `dot` tensor operands move to the UFO frame, scalar functions keep
        // their arguments opaque, and inspecting a dummy slot does not advance
        // the allocator.
        args.global_prefactor_projector = Some(format!(
            "weight(mink(dim - 2*eps,hedge(0))) * \
                 projector_scalar_weight(mink(dim - 2*eps,hedge(0))) * \
                 dot(Q(0,mink(dim - 2*eps,hedge(3))),Q(1,mink(dim - 2*eps,hedge(3)))) * \
                 ϵ(0,mink(dim - 2*eps,hedge(0))) * \
                 g(cof(Nc,hedge(1)),cof(Nc,hedge(2))) * \
                 Q(0,mink(dim - 2*eps,gammalooprs::dummy({})))",
            i64::MAX
        ));
        args.global_prefactor_num =
            Some("MT * Q(0,mink(dim - 2*eps,7)) * Q(1,mink(dim - 2*eps,7))".into());
        let spec = parse_spec_with_model(&args, GenerationType::Amplitude, &model).unwrap();
        let _ = Aind::new_dummy();
        assert_eq!(
            &spec.process_definition.numerators.prefactor,
            &parse!(
                "UFO::MT * gammalooprs::Q(0,spenso::mink(gammalooprs::dim-2*gammaloop_api::eps,7)) * \
                 gammalooprs::Q(1,spenso::mink(gammalooprs::dim-2*gammaloop_api::eps,7))"
            ),
        );
        assert_eq!(
            spec.process_definition
                .numerators
                .projector
                .as_ref()
                .unwrap(),
            &parse!(&format!(
                "gammaloop_api::weight(spenso::mink(gammalooprs::dim-2*gammaloop_api::eps,gammalooprs::hedge(0))) * \
                 gammaloop_api::projector_scalar_weight(spenso::mink(gammalooprs::dim-2*gammaloop_api::eps,gammalooprs::hedge(0))) * \
                 spenso::dot(gammalooprs::Q(0,spenso::mink(gammalooprs::dim-2*gammaloop_api::eps,gammalooprs::hedge(3,1))),gammalooprs::Q(1,spenso::mink(gammalooprs::dim-2*gammaloop_api::eps,gammalooprs::hedge(3,1)))) * \
                 gammalooprs::ϵ(0,spenso::mink(gammalooprs::dim-2*gammaloop_api::eps,gammalooprs::hedge(0,1))) * \
                 spenso::g(spenso::cof(spenso::Nc,gammalooprs::hedge(1,1)),spenso::cof(spenso::Nc,gammalooprs::hedge(2,1))) * \
                 gammalooprs::Q(0,spenso::mink(gammalooprs::dim-2*gammaloop_api::eps,gammalooprs::dummy({})))",
                i64::MAX
            )),
        );
    }

    #[test]
    fn supplied_projector_keeps_model_slots_renames_compact_ones_and_rejects_index_zero() {
        let model = load_generic_model("sm");
        let mut args = base_args("d d~ > a [{0}]");
        let projector = "gammalooprs::u(0,spenso::bis(4,gammalooprs::hedge(0,1))) * \
             gammalooprs::vbar(1,spenso::bis(4,gammalooprs::hedge(1,1))) * \
             gammalooprs::ϵbar(2,spenso::mink(4,gammalooprs::hedge(2,1))) * \
             spenso::g(spenso::dind(spenso::cof(3,gammalooprs::hedge(0,1))),spenso::cof(3,gammalooprs::hedge(1,1)))";
        args.global_prefactor_projector = Some(projector.into());
        let spec = parse_spec_with_model(&args, GenerationType::Amplitude, &model).unwrap();
        assert_eq!(
            spec.process_definition
                .numerators
                .projector
                .as_ref()
                .unwrap(),
            &parse!(projector),
        );
        // A projector written only with one-argument slots names model slot one.
        args.global_prefactor_projector =
            Some("gammalooprs::ϵ(0,spenso::mink(4,gammalooprs::hedge(0)))".into());
        assert_eq!(
            parse_spec_with_model(&args, GenerationType::Amplitude, &model)
                .unwrap()
                .process_definition
                .numerators
                .projector,
            Some(parse!(
                "gammalooprs::ϵ(0,spenso::mink(4,gammalooprs::hedge(0,1)))"
            ))
        );
        args.global_prefactor_projector = Some(
            "gammalooprs::ϵ(0,spenso::mink(4,gammalooprs::hedge(0)))\
             *gammalooprs::ϵbar(1,spenso::mink(4,gammalooprs::hedge(1,1)))"
                .into(),
        );
        assert!(matches!(
            parse_spec_with_model(&args, GenerationType::Amplitude, &model),
            Err(ParseError::InvalidProjector(ref msg))
                if msg.contains("mix the one- and two-argument")
        ));
        for zero in [
            "gammalooprs::ϵ(0,spenso::mink(4,gammalooprs::hedge(0,0)))",
            "spenso::g(spenso::dind(spenso::cof(3,gammalooprs::hedge(1,0))),spenso::cof(3,gammalooprs::hedge(2,1)))",
        ] {
            args.global_prefactor_projector = Some(zero.into());
            assert!(matches!(
                parse_spec_with_model(&args, GenerationType::Amplitude, &model),
                Err(ParseError::InvalidProjector(ref msg)) if msg.contains("slot") || msg.contains("hedge")
            ));
        }

        let maximum = "spenso::mink(4,gammalooprs::hedge(0,65535))";
        args.global_prefactor_projector = Some(maximum.into());
        let maximum_spec = parse_spec_with_model(&args, GenerationType::Amplitude, &model).unwrap();
        assert_eq!(
            maximum_spec.process_definition.numerators.projector,
            Some(parse!(maximum))
        );

        // Exercise the actual staged request and numerator owner, rather than a
        // separately assembled legacy generation configuration.
        let run = Run::default().threads(1);
        let prepared = spec
            .process_definition
            .request
            .generate(Arc::new(model), &run)
            .unwrap();
        let automatic = prepared.build(&NumeratorOptions::default(), &run).unwrap();
        let supplied = prepared
            .build(&spec.process_definition.numerators, &run)
            .unwrap();
        assert_eq!(automatic.len(), 1);
        assert_eq!(supplied.len(), 1);
        assert_eq!(
            automatic.get(0).unwrap().numerator().unwrap(),
            supplied.get(0).unwrap().numerator().unwrap()
        );
        let diagram = supplied.get(0).unwrap();
        let contracted = diagram
            .numerator()
            .unwrap()
            .try_mul(diagram.projector())
            .unwrap();
        assert!(contracted.structure().logical_slots().is_empty());
    }

    #[test]
    fn zero_color_filter_is_independent_of_grouping_and_forwarded_in_both_modes() {
        let model = load_generic_model("sm");
        for (mode, kind, loops) in [
            ("amp", GenerationType::Amplitude, "[{0}]"),
            ("xs", GenerationType::CrossSection, "[{{1}}]"),
        ] {
            for enabled in [false, true] {
                let mut command = vec!["gammaloop", "generate", mode, "a", ">", "d", "d~", loops];
                if enabled {
                    command.push("--filter-zero-color");
                }
                let repl = Repl::try_parse_from(command).unwrap();
                let Commands::Generate(Generate {
                    mode: Some(GenerateCmd::Amp(args) | GenerateCmd::Xs(args)),
                    ..
                }) = repl.command
                else {
                    panic!("expected diagram generation")
                };
                assert_eq!(args.filter_zero_color, enabled);
                assert_eq!(
                    build_grouping_option(&args),
                    Grouping::UpToScalar(GraphGroupingOptions::default())
                );
                let decoded: SpecArgs =
                    serde_json::from_value(serde_json::to_value(&args).unwrap()).unwrap();
                assert_eq!(decoded, args);
                let spec = parse_spec_with_model(&decoded, kind, &model).unwrap();
                assert_eq!(
                    spec.process_definition.numerators.filter_zero_color,
                    enabled
                );
            }
        }
    }

    #[test]
    fn cp_symmetrization_option_defaults_false_and_roundtrips() {
        let model = load_generic_model("sm");
        for option in [None, Some(false), Some(true)] {
            let mut command = vec![
                "gammaloop",
                "generate",
                "xs",
                "a",
                ">",
                "d",
                "d~",
                "[{{1}}]",
            ];
            if let Some(enabled) = option {
                command.extend([
                    "--symmetrize-left-right-states",
                    if enabled { "true" } else { "false" },
                ]);
            }
            let repl = Repl::try_parse_from(command).unwrap();
            let Commands::Generate(Generate {
                mode: Some(GenerateCmd::Xs(args)),
                ..
            }) = repl.command
            else {
                panic!("expected cross-section generation")
            };
            assert_eq!(args.symmetrize_left_right_states, option);
            let serialized = serde_json::to_value(&args).unwrap();
            assert_eq!(
                serialized["symmetrize_left_right_states"],
                serde_json::json!(option)
            );
            let decoded: SpecArgs = serde_json::from_value(serialized).unwrap();
            assert_eq!(decoded, args);
            let spec =
                parse_spec_with_model(&decoded, GenerationType::CrossSection, &model).unwrap();
            assert_eq!(
                spec.process_definition.request.cuts().symmetrize_left_right,
                option.unwrap_or(false)
            );
        }
    }

    #[test]
    fn cross_sections_default_to_unsymmetrized_external_states() {
        let spec = parse_ok_xs("e+ e- > d d~ [{{1}}]");
        assert_eq!(
            spec.process_definition.request.symmetrization(),
            Symmetrize::default()
        );
    }

    #[test]
    fn amplitude_left_right_shorthand_respects_explicit_side_options() {
        let model = load_generic_model("sm");
        let mut args = base_args("e+ e- > d d~ [{1}]");
        for (lr, initial, final_state, expected) in [
            (None, None, None, (false, false)),
            (Some(true), None, None, (true, true)),
            (Some(true), Some(false), None, (false, true)),
            (Some(true), None, Some(false), (true, false)),
        ] {
            args.symmetrize_left_right_states = lr;
            args.symmetrize_initial_states = initial;
            args.symmetrize_final_states = final_state;
            let request = parse_spec_with_model(&args, GenerationType::Amplitude, &model)
                .unwrap()
                .process_definition
                .request;
            assert_eq!(
                (
                    request.symmetrization().initial,
                    request.symmetrization().final_state
                ),
                expected
            );
            // The amplitude option is stored as such; generation refuses it one-sided.
            assert_eq!(request.symmetrization().left_right, lr.unwrap_or(false));
            assert!(!request.cuts().symmetrize_left_right);
        }
    }

    #[test]
    fn fermion_loop_filter_is_added_in_both_generation_modes() {
        let model = load_generic_model("sm");
        for (mode, kind, loops) in [
            ("amp", GenerationType::Amplitude, "[{1}]"),
            ("xs", GenerationType::CrossSection, "[{{1}}]"),
        ] {
            let repl = Repl::try_parse_from([
                "gammaloop",
                "generate",
                mode,
                "e+",
                "e-",
                ">",
                "d",
                "d~",
                loops,
                "--number-of-fermion-loops",
                "1",
                "2",
            ])
            .unwrap();
            let Commands::Generate(Generate {
                mode: Some(GenerateCmd::Amp(args) | GenerateCmd::Xs(args)),
                ..
            }) = repl.command
            else {
                panic!("expected diagram generation")
            };
            let request = parse_spec_with_model(&args, kind, &model)
                .unwrap()
                .process_definition
                .request;
            assert_eq!(request.topology().fermion_loops, Range::from(1..=2));
        }
    }

    #[test]
    fn allowed_vertex_interactions_are_added_to_generation_filters() {
        let model = load_generic_model("sm");
        let mut args = base_args("e+ e- > d d~ [{1}]");
        args.allowed_vertex_interactions = Some(vec!["V_6".to_owned(), "V_9".to_owned()]);
        let request = parse_spec_with_model(&args, GenerationType::Amplitude, &model)
            .unwrap()
            .process_definition
            .request;
        assert_eq!(
            request.restrictions().vertex_allow,
            vec![[
                VertexSelector::Name("V_6".to_owned()),
                VertexSelector::Name("V_9".to_owned())
            ]
            .into_iter()
            .collect::<std::collections::BTreeSet<_>>()]
        );
    }

    #[test]
    fn basic_process_list_arrow() {
        let ps = parse_ok_amp("e+ e- > d d~ g [{1}]");
        let p = ps.process_definition.request.process();
        assert_eq!(
            p.incoming(),
            &[ParticleSelector::from("e+"), ParticleSelector::from("e-")]
        );
        assert_eq!(
            pdgs(p.incoming()),
            std::collections::BTreeSet::from([-11, 11])
        );
        assert_eq!(
            p.outgoing_pdgs(&load_generic_model("sm")).unwrap(),
            vec![vec![1, -1, 21]]
        );
    }
    #[test]
    fn basic_process_list_to() {
        let ps = parse_ok_amp("e+ e- to d d~ g [{1}]");
        assert_eq!(
            ps.process_definition.request,
            parse_ok_amp("e+ e- > d d~ g [{1}]")
                .process_definition
                .request
        );
    }
    #[test]
    fn empty_sets_allowed() {
        let ps = parse_ok_xs("{} to {} [{{1}}]");
        assert!(ps
            .process_definition
            .request
            .process()
            .incoming()
            .is_empty());
        assert_eq!(
            ps.process_definition
                .request
                .process()
                .outgoing_alternatives(),
            &[Vec::<ParticleSelector>::new()]
        );
    }
    #[test]
    fn alternatives_in_final_states() {
        let ps = parse_ok_xs("e+ e- > { Z Z, a a } [{{1}}]");
        assert_eq!(
            ps.process_definition
                .request
                .process()
                .outgoing_pdgs(&load_generic_model("sm"))
                .unwrap(),
            vec![vec![23; 2], vec![22; 2]]
        );
    }
    #[test]
    fn veto_and_only() {
        let ps = parse_ok_xs("e+ e- > mu+ mu- / u d c g ghG e- | u g ghG [{{1}}]");
        let r = ps.process_definition.request.restrictions();
        let veto = pdgs(&r.particle_exclude);
        assert!(veto.contains(&2));
        assert!(veto.contains(&11));
        let only = pdgs(&r.particle_allow[0]);
        for pdg in [2, 21, 9000005] {
            assert!(only.contains(&pdg));
        }
    }
    #[test]
    fn amp_order_constraints() {
        let ps = parse_ok_amp("e+ e- > mu+ mu- QED==2 QCD>=2 QCD<=4 [{1}]");
        assert_eq!(
            ps.process_definition.request.orders().plain["QCD"],
            Range::from(2..=4)
        );
        assert_eq!(
            ps.process_definition.request.orders().plain["QED"],
            Range::exact(2)
        );
    }
    #[test]
    fn xs_order_constraints_powered() {
        let ps = parse_ok_xs("e+ e- > mu+ mu- QED^2==2 QCD^2>=2 QCD^2<=4 [{{1}}]");
        assert_eq!(
            ps.process_definition.request.orders().squared["QCD"],
            Range::from(2..=4)
        );
        assert_eq!(
            ps.process_definition.request.orders().squared["QED"],
            Range::exact(2)
        );
    }
    #[test]
    fn perturbative_block_all_forms() {
        let ps = parse_ok_xs("e+ e- > z [ {1} {{2}} QCD=2 QED=1 ]");
        let r = &ps.process_definition.request;
        assert_eq!(r.cuts().amplitude.loops, Range::exact(1));
        assert_eq!(r.loops(), &Loops::forward(2..=2));
        assert_eq!(r.orders().perturbative.get("QCD"), Some(&2));
        assert_eq!(r.orders().perturbative.get("QED"), Some(&1));
    }
    #[test]
    fn perturbative_block_shorthand() {
        let ps = parse_ok_xs("e+ e- > z [ {{1}} QCD ]");
        assert_eq!(
            ps.process_definition
                .request
                .orders()
                .perturbative
                .get("QCD"),
            Some(&1)
        );
    }
    #[test]
    fn amplitude_generation_type_is_set() {
        assert_eq!(
            parse_ok_amp("e+ e- > mu+ mu- [{1}]")
                .process_definition
                .request
                .kind(),
            GenerationType::Amplitude
        );
    }
    #[test]
    fn rejects_malformed_tokens() {
        let err = parse_spec_with_model(
            &base_args("e+ > z [ {{}} ]"),
            GenerationType::CrossSection,
            &load_generic_model("sm"),
        )
        .unwrap_err();
        assert!(matches!(err,ParseError::Request(RequestParseError::InvalidToken(s)) if s=="{{}}"));
    }
    #[test]
    fn missing_arrow_detected() {
        let err = parse_spec_with_model(
            &base_args("e+ e- z z"),
            GenerationType::CrossSection,
            &load_generic_model("sm"),
        )
        .unwrap_err();
        assert!(matches!(
            err,
            ParseError::Request(RequestParseError::MissingArrow)
        ));
    }
    #[test]
    fn vacuum_defaults_and_filters_xs() {
        let ps = parse_ok_xs("{} to {} [{{1}}]");
        let r = &ps.process_definition.request;
        assert_eq!(r.kind(), GenerationType::CrossSection);
        // Vacuum requests use the same defaults as other cross sections: main's one blob
        // and no spectators, which their uncut generation does not apply.
        assert_eq!(r.topology(), &TopologyRules::default());
        assert_eq!(
            r.cuts(),
            &feynkit_generator::Cuts::new()
                .with_blobs(1..=1)
                .with_spectators(0..=0)
        );
        assert_eq!(
            ps.process_definition.grouping,
            Grouping::UpToScalar(GraphGroupingOptions::default())
        );
    }
    #[test]
    fn particle_veto_resolution_cross_section() {
        // Veto both particles and antiparticles, plus a charged lepton.
        let ps = parse_ok_xs("e+ e- > mu+ mu- / u d u~ e+ [{{1}}]");
        let set = pdgs(
            &ps.process_definition
                .request
                .restrictions()
                .particle_exclude,
        );
        for pdg in [2, 1, -2, -11] {
            assert!(set.contains(&pdg), "missing PDG {pdg} in veto");
        }
    }
    #[test]
    fn particle_inclusion_resolution_cross_section() {
        let ps = parse_ok_xs("e+ e- > mu+ mu- | u d u~ e+ [{{1}}]");
        let r = ps.process_definition.request.restrictions();
        let set = pdgs(&r.particle_allow[0]);
        assert_eq!(set, std::collections::BTreeSet::from([-11, -2, 1, 2]));
        // The allow clause is kept explicitly instead of materializing its complement.
        for pdg in [
            3, 4, 5, 6, 12, 13, 14, 15, 16, 21, 22, 23, 24, 25, 250, 251, 9000001, 9000002,
            9000003, 9000004, 9000005,
        ] {
            assert!(!set.contains(&pdg), "unexpected allowed PDG {pdg}");
        }
        assert!(r.particle_exclude.is_empty());
    }
    #[test]
    fn final_sets_and_orders_and_loops_cross_section() {
        let ps = parse_ok_xs("e+ e- > { Z Z, a a, H H } [ {{3}} QCD=2 QED=1 ]");
        let r = &ps.process_definition.request;
        assert_eq!(r.process().outgoing_alternatives().len(), 3);
        assert_eq!(r.kind(), GenerationType::CrossSection);
        assert_eq!(r.loops(), &Loops::forward(3..=3));
        assert_eq!(r.orders().perturbative.get("QCD"), Some(&2));
        assert_eq!(r.orders().perturbative.get("QED"), Some(&1));
    }
    #[test]
    fn amplitude_with_powered_xs_constraints_and_only() {
        let ps = parse_ok_amp("e+ e- > mu+ mu- | g ghG QED^2==2 QCD^2>=2 QCD^2<=4 [ {1} ]");
        let r = &ps.process_definition.request;
        assert_eq!(r.loops(), &Loops::total(1..=1));
        assert!(r.orders().perturbative.is_empty());
        assert_eq!(r.orders().squared["QED"], Range::exact(2));
        assert_eq!(r.orders().squared["QCD"], Range::from(2..=4));
        let only = pdgs(&r.restrictions().particle_allow[0]);
        assert!(only.contains(&21));
        assert!(only.contains(&9000005));
    }
    #[test]
    fn amplitude_case_insensitive_and_anti_in_veto() {
        // Mixed case names and antiparticles resolve to the same model entries.
        let ps = parse_ok_amp("E+ e- to Z Z / u~ d~ A [{1}]");
        let set = pdgs(
            &ps.process_definition
                .request
                .restrictions()
                .particle_exclude,
        );
        for pdg in [-2, -1, 22] {
            assert!(set.contains(&pdg), "missing PDG {pdg} in AMP veto");
        }
    }
    #[test]
    fn shell_name_long_with_sets_veto_orders_pert_and_xs() {
        let model = load_generic_model("sm");
        // Alternatives belong to cross sections; amplitudes require a single final state.
        let ps = parse_ok_xs(
            "e+ e- > { Z Z, a a } / u d QED==2 QCD>=1 QED^2<=4 QCD^2>=2 [ {{1}} QED=1 QCD=2 ]",
        );
        assert_eq!(
            ps.process_shell_name(&model, false),
            "epem_zz_or_aa-no__d_u-QCD_ge_1__QED_eq_2-QCDsq_ge_2__QEDsq_le_4-QCDloop_eq_2__QEDloop_eq_1"
        );
    }
    #[test]
    fn repr_str_canonical_with_amp_xs_veto_loops_orders() {
        let model = load_generic_model("sm");
        let ps = parse_ok_xs(
            "mu+ mu- > g g / ghg gha QED==1 QCD<=3 [ {{2}} QED=0 QCD=1 ] QED^2==0 QCD^2>=2",
        );
        // Explicit zero orders remain in the canonical representation.
        assert_eq!(
            ps.repr_str(&model),
            "mu+ mu- > g g / gha ghg QCD<=3 QED==1 [ {{2}} QCD QED=0 ] QCD^2>=2 QED^2==0"
        );
    }
    #[test]
    fn repr_str_with_both_loop_counts_and_sorted_orders() {
        let model = load_generic_model("sm");
        let ps = parse_ok_xs("e+ e- > z z [ {{2}} QED=2 QCD=1 {1} ]");
        assert_eq!(ps.repr_str(&model), "e+ e- > z z [ {1} {{2}} QCD QED=2 ]");
    }
    #[test]
    fn shell_name_short_canonical_and_sanitization() {
        let model = load_generic_model("sm");
        let ps = parse_ok_xs("W+ W- > {} [{{1}}]");
        // Short form uses only the base slug and sanitizes +/- and ~.
        assert_eq!(ps.process_shell_name(&model, true), "wpwm_empty");
    }
    #[test]
    fn all_cli_requests_require_loops_and_reject_the_wrong_domain() {
        let model = load_generic_model("sm");
        for kind in [GenerationType::Amplitude, GenerationType::CrossSection] {
            for text in ["e+ e- > mu+ mu-", "{} > {}"] {
                assert!(matches!(
                    parse_spec_with_model(&base_args(text), kind, &model),
                    Err(ParseError::Request(RequestParseError::MissingLoops))
                ));
            }
        }
        assert!(matches!(
            parse_spec_with_model(
                &base_args("{} > {} [{{1}}]"),
                GenerationType::Amplitude,
                &model
            ),
            Err(ParseError::Request(RequestParseError::WrongLoopDomain))
        ));
    }
    #[test]
    fn explicit_empty_allow_lists_and_veto_qualifiers_are_preserved() {
        let model = load_generic_model("sm");
        let mut args = base_args("e+ e- > d d~ [{1}] |");
        args.allowed_vertex_interactions = Some(vec![]);
        args.veto_self_energy_of_massive_lines = Some(true);
        let r = parse_spec_with_model(&args, GenerationType::Amplitude, &model)
            .unwrap()
            .process_definition
            .request;
        assert_eq!(
            r.restrictions().vertex_allow,
            vec![std::collections::BTreeSet::<VertexSelector>::new()]
        );
        assert_eq!(
            r.restrictions().particle_allow,
            vec![std::collections::BTreeSet::<ParticleSelector>::new()]
        );
        assert_eq!(r.topology().self_energies, Veto::massive());
    }

    #[test]
    fn finite_density_two_species_grouping_matches_ungrouped_numerically() -> Result<()> {
        use gammalooprs::integrands::process::MomentumSpaceEvaluationInput;
        use gammalooprs::model::ModelGammaLoopExt;
        use gammalooprs::momentum::ThreeMomentum;
        use gammalooprs::utils::F;
        use spenso::algebra::complex::Complex;

        test_initialise()?;

        let run_and_eval = |mut model: gammalooprs::model::Model,
                            mode: MediumMode,
                            process_spec: &str,
                            extra_args: &str,
                            mu_q: Option<f64>|
         -> Result<(usize, Complex<F<f64>>)> {
            let mut card = model.default_param_card();
            card.insert("muB".into(), Complex::new_re(F(3.0)));
            if let Some(mu_q) = mu_q {
                card.insert("muQ".into(), Complex::new_re(F(mu_q)));
            }
            model.apply_param_card(&card)?;

            let mut state = State::new_test();
            state.model = model;
            let mut settings = GlobalSettings::default();
            settings.generation.medium.mode = mode;
            settings.generation.threshold_subtraction.enable_thresholds = false;
            settings.generation.uv.subtract_uv = false;
            settings
                .generation
                .tropical_subgraph_table
                .disable_tropical_generation = true;
            settings.generation.evaluator.compile = false;

            let mut runtime = RuntimeSettings::default();
            runtime.general.inverse_temperature = 2.0;

            let temp = tempfile::tempdir()?;
            let command = format!("generate amp {process_spec} {extra_args}");
            let repl = Repl::try_parse_from(
                std::iter::once("gammaloop").chain(command.split_whitespace()),
            )?;
            let Commands::Generate(generate) = repl.command else {
                unreachable!();
            };
            generate.run(&mut state, temp.path(), false, &settings, &runtime)?;

            let process = &mut state.process_list.processes[0];
            let ProcessCollection::Amplitudes(amplitudes) = &mut process.collection else {
                unreachable!();
            };
            let amplitude = amplitudes.get_mut("default").unwrap();
            let master_count = amplitude.graph_group_structure.len();
            let integrand = amplitude.integrand.as_mut().unwrap();
            integrand.warm_up(&state.model)?;
            let loop_momenta = vec![
                ThreeMomentum {
                    px: F(0.31),
                    py: F(-0.47),
                    pz: F(0.29),
                },
                ThreeMomentum {
                    px: F(-0.19),
                    py: F(0.53),
                    pz: F(-0.41),
                },
            ];
            let total = integrand
                .evaluate_momentum_configuration(
                    &state.model,
                    &MomentumSpaceEvaluationInput {
                        loop_momenta,
                        integrator_weight: F(1.0),
                        graph_id: None,
                        group_id: None,
                        orientation: None,
                        channel_id: None,
                    },
                    false,
                )?
                .integrand_result;
            Ok((master_count, total))
        };

        // Simplify `MU = 0, MD = 0` to `ZERO` while keeping `muB = 3.0, muQ = 1.5`
        // live, so `u` and `d` share identical mass (`ZERO`), spin (`2`), and QCD
        // couplings, while carrying distinct chemical potentials (`muu != mud`).
        let mut sm = load_generic_model("sm");
        let mut card = sm.default_param_card();
        card.insert("MU".into(), Complex::new_re(F(0.0)));
        card.insert("MD".into(), Complex::new_re(F(0.0)));
        card.insert("muB".into(), Complex::new_re(F(3.0)));
        card.insert("muQ".into(), Complex::new_re(F(1.5)));
        sm.apply_param_card(&card)?;
        sm.simplify(&mut card)?;
        let two_quark_spec = "{} > {} | g u u~ d d~ [{2}]";

        // In vacuum, massless `u` and `d` have equal mass, equal spin, and identical
        // QCD numerators, so default grouping collapses them into a single quark sunset
        // master (3 total masters: gluon figure-8, gluon sunset, grouped u+d sunset).
        let (vacuum_masters, _) = run_and_eval(
            sm.clone(),
            MediumMode::Vacuum,
            two_quark_spec,
            "",
            Some(1.5),
        )?;
        assert_eq!(vacuum_masters, 3);

        // At finite density with live `muQ != 0` (`muu = 2.0`, `mud = 0.5`), default
        // medium grouping must keep `u` and `d` separate (4 masters) and match the
        // ungrouped evaluation numerically.
        let (grouped_masters, grouped_total) = run_and_eval(
            sm.clone(),
            MediumMode::ThermodynamicEquilibrium,
            two_quark_spec,
            "",
            Some(1.5),
        )?;
        let (ungrouped_masters, ungrouped_total) = run_and_eval(
            sm.clone(),
            MediumMode::ThermodynamicEquilibrium,
            two_quark_spec,
            "--numerator-grouping no_grouping",
            Some(1.5),
        )?;
        assert_eq!(grouped_masters, 4);
        assert_eq!(ungrouped_masters, 4);
        let diff = grouped_total - ungrouped_total;
        let scale = ungrouped_total.re.0.abs() + ungrouped_total.im.0.abs();
        assert!(scale > 1.0e-12 && scale.is_finite(), "scale={scale}");
        assert!(
            (diff.re.0.abs() + diff.im.0.abs()) / scale < 1.0e-12,
            "grouped={grouped_total:?}, ungrouped={ungrouped_total:?}"
        );

        // Non-vacuousness: the `u` and `d` sunset graphs genuinely differ at `muQ = 1.5`.
        let (_, u_only_total) = run_and_eval(
            sm.clone(),
            MediumMode::ThermodynamicEquilibrium,
            "{} > {} | g u u~ [{2}]",
            "",
            Some(1.5),
        )?;
        let (_, d_only_total) = run_and_eval(
            sm.clone(),
            MediumMode::ThermodynamicEquilibrium,
            "{} > {} | g d d~ [{2}]",
            "",
            Some(1.5),
        )?;
        let u_vs_d = u_only_total - d_only_total;
        assert!(
            u_vs_d.re.0.abs() + u_vs_d.im.0.abs() > 1.0e-6 * scale,
            "u and d contributions must differ at muQ=1.5: u={u_only_total:?}, d={d_only_total:?}"
        );

        // When `muQ = 0` is simplified away in the model (as in `cool_qm_eos_NLO`),
        // `muu` and `mud` both expand to `1/3*UFO::muB`, so medium grouping still
        // collapses `u` and `d` into 3 masters and matches the ungrouped total.
        let mut simplified_sm = sm;
        let mut zero_muq = simplified_sm.default_param_card();
        zero_muq.insert("muB".into(), Complex::new_re(F(3.0)));
        zero_muq.insert("muQ".into(), Complex::new_re(F(0.0)));
        simplified_sm.apply_param_card(&zero_muq)?;
        simplified_sm.simplify(&mut zero_muq)?;
        let (simplified_grouped_masters, simplified_grouped_total) = run_and_eval(
            simplified_sm.clone(),
            MediumMode::ThermodynamicEquilibrium,
            two_quark_spec,
            "",
            None,
        )?;
        let (simplified_ungrouped_masters, simplified_ungrouped_total) = run_and_eval(
            simplified_sm,
            MediumMode::ThermodynamicEquilibrium,
            two_quark_spec,
            "--numerator-grouping no_grouping",
            None,
        )?;
        assert_eq!(simplified_grouped_masters, 3);
        assert_eq!(simplified_ungrouped_masters, 4);
        let simplified_diff = simplified_grouped_total - simplified_ungrouped_total;
        let simplified_scale =
            simplified_ungrouped_total.re.0.abs() + simplified_ungrouped_total.im.0.abs();
        assert!(
            (simplified_diff.re.0.abs() + simplified_diff.im.0.abs()) / simplified_scale < 1.0e-12,
            "simplified grouped={simplified_grouped_total:?}, ungrouped={simplified_ungrouped_total:?}"
        );
        Ok(())
    }

    #[test]
    fn generate_existing_rejects_vacuum_grouped_process_in_medium_without_mutation() -> Result<()> {
        test_initialise()?;
        let temp = tempfile::tempdir()?;
        let mut state = State::new_test();
        let mut model = load_generic_model("sm");
        {
            use gammalooprs::model::ModelGammaLoopExt;
            use gammalooprs::utils::F;
            use spenso::algebra::complex::Complex;
            let mut card = model.default_param_card();
            card.insert("MU".into(), Complex::new_re(F(0.0)));
            card.insert("MD".into(), Complex::new_re(F(0.0)));
            card.insert("muB".into(), Complex::new_re(F(3.0)));
            card.insert("muQ".into(), Complex::new_re(F(1.5)));
            model.apply_param_card(&card)?;
            model.simplify(&mut card)?;
        }
        state.model = model.clone();

        // Generate diagrams in vacuum with default grouping (`identify_equal_denominators = true`).
        let mut vacuum_settings = GlobalSettings::default();
        vacuum_settings
            .generation
            .threshold_subtraction
            .enable_thresholds = false;
        vacuum_settings.generation.uv.subtract_uv = false;
        vacuum_settings
            .generation
            .tropical_subgraph_table
            .disable_tropical_generation = true;
        vacuum_settings.generation.evaluator.compile = false;
        let runtime = RuntimeSettings::default();
        let repl = Repl::try_parse_from([
            "gammaloop",
            "generate",
            "amp",
            "{}",
            ">",
            "{}",
            "|",
            "g",
            "u",
            "u~",
            "d",
            "d~",
            "[{2}]",
            "--only-diagrams",
        ])?;
        let Commands::Generate(generate) = repl.command else {
            unreachable!();
        };
        generate.run(&mut state, temp.path(), false, &vacuum_settings, &runtime)?;
        assert_eq!(state.process_list.processes.len(), 1);
        assert!(state.process_list.processes[0].settings_history.is_none());

        // Switching to a non-vacuum medium must refuse to reuse the vacuum-grouped
        // diagrams across `generate existing`, named `generate existing`, bare
        // `generate`, and `--append` without mutating process state.
        let mut medium_settings = vacuum_settings.clone();
        for mode in [
            MediumMode::ThermodynamicEquilibrium,
            MediumMode::ZeroTemperatureEquilibrium,
        ] {
            medium_settings.generation.medium.mode = mode;
            for command in [
                "generate existing -p 0",
                "generate existing -p 0 --integrand-name default",
                "generate",
                "generate amp {} > {} | g u u~ d d~ [{2}] -a --only-diagrams",
            ] {
                let repl = Repl::try_parse_from(
                    std::iter::once("gammaloop").chain(command.split_whitespace()),
                )?;
                let Commands::Generate(generate) = repl.command else {
                    unreachable!();
                };
                let error = generate
                    .run(&mut state, temp.path(), false, &medium_settings, &runtime)
                    .unwrap_err();
                assert!(
                    error
                        .to_string()
                        .contains("identify_equal_denominators = true"),
                    "{mode:?} / {command}: {error}"
                );
                assert_eq!(state.process_list.processes.len(), 1);
                assert!(state.process_list.processes[0].settings_history.is_none());
                let ProcessCollection::Amplitudes(amplitudes) =
                    &state.process_list.processes[0].collection
                else {
                    unreachable!();
                };
                assert_eq!(amplitudes.len(), 1);
                assert!(amplitudes["default"].integrand.is_none());
            }
        }

        // An ungrouped (`Grouping::None`) vacuum diagram set has not merged species,
        // so `generate existing` in a medium accepts it cleanly.
        let mut ungrouped_state = State::new_test();
        ungrouped_state.model = model;
        let repl = Repl::try_parse_from([
            "gammaloop",
            "generate",
            "amp",
            "{}",
            ">",
            "{}",
            "|",
            "g",
            "u",
            "u~",
            "d",
            "d~",
            "[{2}]",
            "--only-diagrams",
            "--numerator-grouping",
            "no_grouping",
        ])?;
        let Commands::Generate(generate) = repl.command else {
            unreachable!();
        };
        generate.run(
            &mut ungrouped_state,
            temp.path(),
            false,
            &vacuum_settings,
            &runtime,
        )?;
        medium_settings.generation.medium.mode = MediumMode::ThermodynamicEquilibrium;
        let repl = Repl::try_parse_from(["gammaloop", "generate", "existing", "-p", "0"])?;
        let Commands::Generate(generate) = repl.command else {
            unreachable!();
        };
        generate.run(
            &mut ungrouped_state,
            temp.path(),
            false,
            &medium_settings,
            &runtime,
        )?;
        let ProcessCollection::Amplitudes(amplitudes) =
            &ungrouped_state.process_list.processes[0].collection
        else {
            unreachable!();
        };
        assert!(amplitudes["default"].integrand.is_some());
        Ok(())
    }
}
