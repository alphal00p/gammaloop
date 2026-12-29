use std::collections::{BTreeMap, BTreeSet};
use std::fs::{File, OpenOptions, TryLockError};
use std::io::{BufRead, BufReader, Seek, SeekFrom};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::Path;
use std::sync::atomic::{AtomicU8, Ordering};
use std::sync::{mpsc, Arc};
use std::time::{Duration, Instant};
use std::{fs, path::PathBuf, thread};

use crate::commands::contract_networks::own_flags::key_flags;
use crate::completion::CompletionArgExt;
use crate::state::{ProcessListExt, ProcessRef, State};
use crate::CLISettings;
use clap::Args;
use color_eyre::Result;
use colored::Colorize;
use eyre::{eyre, WrapErr};
use feynkit_graph::routing::LmbError as RoutingError;
use feynkit_renorm::direct_completion::{
    self, Binding, RecordsScheme, DIRECT_SCHEME, GROUP_RECORD, GROUP_SHA256, LORENTZ_SCHEME, RECORDS_BYTES,
    RECORDS_SHA256, STATUS, STOPPED_EVENT,
};
use gammalooprs::graph::{edge::PossibleParticle, Graph, LmbError};
use gammalooprs::model::{Model, ModelGammaLoopExt};
use gammalooprs::utils::serde_utils::is_false;
use gammalooprs::utils::GS;
use gammalooprs::uv::admission::AdmissionContext;
use gammalooprs::uv::evaluation::{
    evaluate_forest_with_depth, ForestEvaluation, ForestRequest, KeyForm, LaurentKeys, RecordLevel,
};
use gammalooprs::uv::multiplet_guard::{self, InputLabels, Monomial, MonomialDecision};
use gammalooprs::uv::records::{C12Case, ForestChecks};
use gammalooprs::uv::{
    early_traces, ApproximationType, BmhvSchemeSettings, DivergentWithoutBasis, LorentzError,
    UVgenerationSettings, UnionNotFactorized, UvLorentzScheme,
};
use idenso::{
    coad, cof,
    color::{ColorSimplifySettings, CS},
    color_cas, color_idx,
    tensor::{inference::TensorInferenceError, AlgebraSettings, SymbolicTensor},
    CookMode, CookSettings,
};
use linnet::half_edge::involution::{Flow, HedgePair};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use spenso::shadowing::symbolica_utils::SpensoPrintSettings;
use spenso::structure::abstract_index::{AbstractIndex, DUMMY_INDEX_TAG};
use std::io::Write as _;
use std::os::unix::fs::MetadataExt as _;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::printer::PrintOptions;
use symbolica::{function, parse, symbol};
use tracing::{info, warn};

#[cfg_attr(
    feature = "python_api",
    pyo3::pyclass(from_py_object, unsendable, name = "RenormalizeSettings")
)]
#[derive(Debug, Args, Serialize, Deserialize, Clone, JsonSchema, PartialEq, Default)]
pub struct Renormalize {
    /// Process reference: `#<id>`, `name:<name>`, or `<id>/<name>`
    #[arg(
        short = 'p',
        long = "process",
        value_name = "PROCESS",
        completion_process_selector(crate::completion::SelectorKind::Amplitude)
    )]
    pub process: Option<ProcessRef>,

    /// Rewrite the result into the normalization and symbol conventions used by RQFT comparisons.
    #[arg(short = 'a', long = "align-to-rqft", default_value_t = false)]
    pub align_to_rqft: bool,

    /// Preserve fully qualified Symbolica namespaces in printed expressions.
    #[arg(short = 'f', long = "print-namespaces", default_value_t = false)]
    pub print_namespaces: bool,

    /// The name of the process to inspect
    /// The amplitude name to renormalize
    #[arg(
        short = 'i',
        long = "integrand-name",
        value_name = "NAME",
        completion_integrand_selector(crate::completion::SelectorKind::Amplitude)
    )]
    pub integrand_name: Option<String>,

    /// The directory to store per-graph results in
    #[arg(short = 'o', long, value_hint = clap::ValueHint::FilePath)]
    pub result_path: Option<PathBuf>,

    /// Write one JSON line per graph (keys of the forest's counterterm by powers of the evanescent tag and of
    /// epsilon, and the forest elements) to this file, with a journal beside it (`<file>.journal`). Under the direct
    /// method (bmhv_direct) the run CREATES the file, its journal and the group file (none may exist:
    /// `DirectRecordsExist`), and is done only when the completion check passes on the file
    /// (`feynkit_renorm::direct_completion::verify_direct_completion`: the journal's last line is `finished` with the
    /// digest of the records the run wrote). The process ends behind the first graph that is refused (exit status 120),
    /// fails (121) or panics (122), once its record is written, so that no later graph reads what it left in memory:
    /// continue with `--resume`. A direct run that ends so is void. A resumed run that has a record for every graph ends
    /// with 123 if a graph of the file has no value; with `--group-record` and such a graph in this run it ends with 1
    /// and writes no group record.
    #[arg(
        long = "records",
        value_name = "FILE",
        value_hint = clap::ValueHint::FilePath,
        conflicts_with_all = ["align_to_rqft", "result_path"]
    )]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub records: Option<PathBuf>,

    /// What a record holds: the graph's keys only (`none`), also one record per forest element (`elements`,
    /// the default), also the local numerators at tag zero (`numerators`).
    #[arg(long = "record-level", value_name = "LEVEL", requires = "records")]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub record_level: Option<RecordLevelOption>,

    /// Conventional scheme only: keep the coupling symbols in the records (no coupling expansion, no parameter
    /// replacement rules). Under the BMHV scheme the forest writes every coupling in the model's input parameters
    /// before the forest (records: `couplings` = `input_parameters`), so the option is refused by name there.
    #[arg(
        long = "symbolic-couplings",
        default_value_t = false,
        requires = "records"
    )]
    #[serde(default, skip_serializing_if = "is_false")]
    pub symbolic_couplings: bool,

    /// Skip the graphs that already have a record. A graph that started and has none (its process was killed or
    /// crashed) is evaluated again; after a second such start it is recorded `failed`. Never under the direct method
    /// (bmhv_direct), whose run creates its files afresh: an existing records file, journal or group file is refused
    /// there (`DirectRecordsExist`), with or without this flag.
    #[arg(long = "resume", default_value_t = false, requires = "records")]
    #[serde(default, skip_serializing_if = "is_false")]
    pub resume: bool,

    /// Compute every vacuum integral of the forest this many orders of epsilon beyond the forest's own depth
    /// (the depth-convergence check compares the pole keys of margins 0 and 1).
    #[arg(long = "depth-margin", value_name = "N", requires = "records")]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub depth_margin: Option<u32>,

    /// Wall-time limit of one evaluation of one graph, in seconds: a graph still running after it is recorded
    /// `timed_out` (with the limit) and the process ends with exit status 124, since the forest cannot be
    /// interrupted inside a process; continue with `--resume`, which skips the timed-out graph. Under the direct
    /// method (bmhv_direct) the stopped run is void instead: its journal's last line is `stopped` (`void: true`, the
    /// counts of its constants), nothing is moved, and the run is redone on fresh paths.
    #[arg(
        long = "wall-limit",
        value_name = "SECONDS",
        requires = "records",
        value_parser = positive_seconds
    )]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wall_limit: Option<f64>,

    /// Under the BMHV scheme: route every graph by the loop-momentum rule (`on`) or keep the graph's own loop
    /// momentum basis (`off`). Without it the UV settings decide (code default: off). Every record names the value
    /// used (`loop_momentum_rule`).
    #[arg(
        long = "loop-momentum-rule",
        value_name = "on|off",
        requires = "records",
        value_parser = on_off
    )]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub loop_momentum_rule: Option<bool>,

    /// Under the BMHV scheme: the split guard's limit, the full gamma matrices of one Dirac structure that the
    /// scheme splits before it refuses the graph (`SplitLimit`). Without it the UV settings decide (code default:
    /// 12). Every record names the value used (`max_split_gammas`).
    #[arg(long = "max-split-gammas", value_name = "N", requires = "records")]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_split_gammas: Option<usize>,

    /// Under the BMHV scheme: evaluate the vacuum integrals of a forest node one Vakint term at a time and add the
    /// values, when the node has two terms or more whose numerators after tensor reduction take at least BYTES
    /// together (`0`: always). Without it the UV settings decide (code default: one call for all terms). A record
    /// names the value (`separate_term_calls_above_bytes`) only when it is set.
    #[arg(
        long = "separate-term-calls-above-bytes",
        value_name = "BYTES",
        requires = "records"
    )]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub separate_term_calls_above_bytes: Option<usize>,

    /// Under the BMHV scheme: hand the vacuum integration each loop-scalar monomial with one opaque alias for its
    /// loop-free coefficient and put the coefficients back afterwards (`on`), or the numerators as written (`off`).
    /// Without it the UV settings decide (code default: off). A record names it (`alias_loop_coefficients`) only when
    /// it is on.
    #[arg(
        long = "alias-loop-coefficients",
        value_name = "on|off",
        requires = "records",
        value_parser = on_off
    )]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub alias_loop_coefficients: Option<bool>,

    /// Under the BMHV scheme: the space of the TRUE external momenta and of the open Lorentz indices of the external
    /// legs, `d-dimensional` (the default) or `four-dimensional` (their hatted parts zero from the Feynman rules on:
    /// the keys are `P_ext` of the full keys). Only for the ghost-number-one classes of an order whose hatted external
    /// dependence nothing reads (under the direct method a ghost-zero graph is refused). A record and the group record
    /// name the space (`external_space`) only when it is `four_dimensional`.
    #[arg(
        long = "external-space",
        value_name = "d-dimensional|four-dimensional",
        requires = "records",
        value_parser = external_space
    )]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub external_space: Option<gammalooprs::uv::external_space::ExternalSpace>,

    /// Under the BMHV scheme: the most open slots a prefactor may have for the open-slot path of the node's Dirac
    /// algebra (its algebra once with the slots open, contracted by index bookkeeping); one with more is contracted
    /// first (`0`: every prefactor). The two paths give identical records; the choice is one of cost. Without it the
    /// UV settings decide (code default: 5). A BMHV record names the value (`open_slot_threshold`).
    #[arg(
        long = "open-slot-threshold",
        value_name = "SLOTS",
        requires = "records"
    )]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub open_slot_threshold: Option<usize>,

    /// After the records: write the GROUP record of all graphs of the run to this file, the sum over the graphs of
    /// `(-1)^(L - L_G)` times each graph's keys, per key `(k, r)` (`L` the group's order, `L_G` the graph's loop
    /// count: the factor that takes a graph with inserted vertices to the units of the order, as the Python
    /// route's class sum does). Refused unless every graph has an `ok` record with the same legs and key form. Under
    /// the direct method the run writes it from its own records before its `finished` line, and the file must not
    /// exist.
    #[arg(long = "group-record", value_name = "FILE", requires = "records", value_hint = clap::ValueHint::FilePath)]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group_record: Option<PathBuf>,

    /// The order `L` of the group record (default: the largest loop count of its graphs).
    #[arg(long = "group-order", value_name = "L", requires = "group_record")]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group_order: Option<i64>,

    /// Under the BMHV scheme: append one JSON line per stage of every forest node (format
    /// `gammaloop.workflow_trace/1`: graph, node, stage, seconds, terms and bytes in and out, memo hits) to this file.
    #[arg(
        long = "workflow-trace",
        value_name = "FILE",
        value_hint = clap::ValueHint::FilePath
    )]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub workflow_trace: Option<PathBuf>,

    /// Under the BMHV scheme: write what each stage of each forest node of the graph GRAPH_ID received and returned
    /// (Feynman rules, prefactors and loop tensors, reduced tables, contracted structures, scalar coefficients, the
    /// integration's input and value, the node's value), as Symbolica canonical text, one file per node, stage and
    /// direction, into DIR.
    #[arg(long = "workflow-dump", num_args = 2, value_names = ["GRAPH_ID", "DIR"])]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub workflow_dump: Option<Vec<String>>,

    /// Write the capabilities of this binary (build identity, record schema, vacuum loop counts) as JSON to
    /// this file and do nothing else.
    #[arg(
        long = "capabilities",
        value_name = "FILE",
        value_hint = clap::ValueHint::FilePath,
        conflicts_with_all = ["records", "align_to_rqft", "result_path", "process", "integrand_name"]
    )]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub capabilities: Option<PathBuf>,
}

/// `d-dimensional` or `four-dimensional` (`--external-space`).
fn external_space(text: &str) -> std::result::Result<gammalooprs::uv::external_space::ExternalSpace, String> {
    use gammalooprs::uv::external_space::ExternalSpace;
    match text {
        "d-dimensional" => Ok(ExternalSpace::DDimensional),
        "four-dimensional" => Ok(ExternalSpace::FourDimensional),
        _ => Err(format!("'{text}' is neither 'd-dimensional' nor 'four-dimensional'")),
    }
}

/// `on` or `off` (`--loop-momentum-rule`).
fn on_off(text: &str) -> std::result::Result<bool, String> {
    match text {
        "on" => Ok(true),
        "off" => Ok(false),
        _ => Err(format!("'{text}' is neither 'on' nor 'off'")),
    }
}

/// The BMHV scheme's request options of a records run (`--loop-momentum-rule`, `--max-split-gammas`) written into
/// `settings`; nothing changes when neither is given. Refused when one is given and the settings select the
/// conventional scheme, which has neither a routing rule nor a split guard.
///
/// ```
/// use gammaloop_api::commands::renormalize::with_scheme_options;
/// use gammalooprs::uv::{BmhvSchemeSettings, UVgenerationSettings, UvLorentzScheme};
///
/// let mut settings = UVgenerationSettings {
///     lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings::default()),
///     ..Default::default()
/// };
/// with_scheme_options(&mut settings, Some(true), Some(40)).unwrap();
/// let UvLorentzScheme::Bmhv(scheme) = &settings.lorentz_scheme else { unreachable!() };
/// assert!(scheme.loop_momentum_rule);
/// assert_eq!(scheme.max_split_gammas, 40);
/// let mut conventional = UVgenerationSettings::default();
/// assert!(with_scheme_options(&mut conventional, Some(true), None).is_err());
/// assert!(with_scheme_options(&mut conventional, None, None).is_ok());
/// ```
pub fn with_scheme_options(
    settings: &mut UVgenerationSettings,
    loop_momentum_rule: Option<bool>,
    max_split_gammas: Option<usize>,
) -> Result<()> {
    if loop_momentum_rule.is_none() && max_split_gammas.is_none() {
        return Ok(());
    }
    let Some(scheme) = settings.lorentz_scheme.bmhv_settings_mut() else {
        return Err(eyre!(
            "--loop-momentum-rule and --max-split-gammas are options of the BMHV scheme; the UV settings select \
             the conventional scheme"
        ));
    };
    if let Some(rule) = loop_momentum_rule {
        scheme.loop_momentum_rule = rule;
    }
    if let Some(limit) = max_split_gammas {
        scheme.max_split_gammas = limit;
    }
    Ok(())
}

/// A positive, finite number of seconds (`--wall-limit`).
fn positive_seconds(text: &str) -> std::result::Result<f64, String> {
    match text.parse::<f64>() {
        Ok(seconds) if seconds.is_finite() && seconds > 0.0 => Ok(seconds),
        _ => Err(format!("'{text}' is not a positive number of seconds")),
    }
}

/// The `--record-level` values of [`Renormalize`].
#[derive(
    Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema, clap::ValueEnum,
)]
#[serde(rename_all = "snake_case")]
pub enum RecordLevelOption {
    /// The graph's keys only.
    None,
    /// The keys and one record per forest element.
    #[default]
    Elements,
    /// The keys, the elements and the local numerators at tag zero.
    Numerators,
}

impl Renormalize {
    /// The UV settings of this command: the global UV settings with `generate_integrated`, `MUV` read as `PolePart`,
    /// and the scheme options of the command line. The `gammaloop-request-census` binary evaluates its graphs with the
    /// settings of the same options.
    pub fn uv_settings(&self, global_cli_settings: &CLISettings) -> Result<UVgenerationSettings> {
        let mut settings = global_cli_settings.global.generation.uv.clone();

        settings.generate_integrated = true;
        let prescription = &mut settings.renormalization_prescription;
        for scheme in [
            &mut prescription.log_divergent,
            &mut prescription.massive_power_divergent,
            &mut prescription.massless_power_divergent,
        ] {
            if *scheme == ApproximationType::MUV {
                *scheme = ApproximationType::PolePart;
            }
        }
        for rule in &mut prescription.overrides {
            if rule.prescription == ApproximationType::MUV {
                rule.prescription = ApproximationType::PolePart;
            }
        }

        with_scheme_options(
            &mut settings,
            self.loop_momentum_rule,
            self.max_split_gammas,
        )?;
        if let Some(bytes) = self.separate_term_calls_above_bytes {
            let Some(scheme) = settings.lorentz_scheme.bmhv_settings_mut() else {
                return Err(eyre!(
                    "--separate-term-calls-above-bytes is an option of the BMHV scheme; the UV settings select the \
                     conventional scheme"
                ));
            };
            scheme.separate_term_calls_above_bytes = Some(bytes);
        }
        if let Some(on) = self.alias_loop_coefficients {
            let Some(scheme) = settings.lorentz_scheme.bmhv_settings_mut() else {
                return Err(eyre!(
                    "--alias-loop-coefficients is an option of the BMHV scheme; the UV settings select the \
                     conventional scheme"
                ));
            };
            scheme.alias_loop_coefficients = on;
        }
        if let Some(space) = self.external_space {
            let Some(scheme) = settings.lorentz_scheme.bmhv_settings_mut() else {
                return Err(eyre!(
                    "--external-space is an option of the BMHV scheme; the UV settings select the conventional scheme"
                ));
            };
            scheme.external_space = space;
        }
        if let Some(slots) = self.open_slot_threshold {
            let Some(scheme) = settings.lorentz_scheme.bmhv_settings_mut() else {
                return Err(eyre!(
                    "--open-slot-threshold is an option of the BMHV scheme; the UV settings select the conventional \
                     scheme"
                ));
            };
            scheme.open_slot_threshold = slots;
        }
        Ok(settings)
    }

    /// `renormalize`. The error precedence under the direct method: after the scheme options, another loop
    /// normalisation is refused first (`DirectNormalisationRefused`, before any trace or dump file is opened). With
    /// `--records`, then: `--symbolic-couplings` (refused under BMHV), `--record-level none`
    /// (`DirectWithoutElementChecks`), a symbols override (`DirectSymbolOverrideRefused`) and a model without the
    /// regularization block, all before the records file is created. WITHOUT `--records`, the plain output path
    /// refuses the direct method by name (`DirectWithoutRecords`) whatever else the settings hold: a symbols
    /// override is then not named.
    pub fn run(&self, state: &mut State, global_cli_settings: &CLISettings) -> Result<Vec<Atom>> {
        if let Some(path) = &self.capabilities {
            write_capabilities(path)?;
            return Ok(Vec::new());
        }
        let (process_id, _) =
            state.find_integrand_ref(self.process.as_ref(), self.integrand_name.as_ref())?;
        let amplitude = state
            .process_list
            .get_amplitude_mut_ref(self.process.as_ref(), self.integrand_name.as_ref())?;

        let settings = self.uv_settings(global_cli_settings)?;
        // The direct method's loop normalisation (Vakint's MSbar with the additional normalisation -1, exact
        // strings), refused before any trace or dump file is created
        gammalooprs::uv::lorentz::admit_direct_normalisation(&settings)?;
        if let Some(path) = &self.workflow_trace {
            gammalooprs::uv::evaluation::open_workflow_trace(path)?;
        }
        if let Some([graph, dir]) = self.workflow_dump.as_deref() {
            gammalooprs::uv::evaluation::open_workflow_dump(graph, std::path::Path::new(dir))?;
        }
        if let Some(path) = &self.records {
            if self.symbolic_couplings && !settings.lorentz_scheme.is_conventional() {
                return Err(eyre!(
                    "--symbolic-couplings is refused under the BMHV scheme: the forest writes every coupling in the \
                     model's input parameters before the forest (a record states couplings = input_parameters), so \
                     the option has no meaning there"
                ));
            }
            // The direct method's coloured elements are checked with the element records; a direct run without them
            // would write records whose checks were never done
            if settings.lorentz_scheme.direct_option().is_some()
                && self.record_level == Some(RecordLevelOption::None)
            {
                return Err(eyre!(
                    "DirectWithoutElementChecks: the direct method checks its coloured elements with the element \
                     records: --record-level none is refused"
                ));
            }
            // The direct method's symbols are the model's regularization block only, refused before the run: a
            // symbols override by name, a model without the four declarations
            if settings.lorentz_scheme.direct_option().is_some() {
                if let Some(symbols) = settings.lorentz_scheme.bmhv_settings().and_then(|scheme| scheme.symbols.as_ref()) {
                    // the typed error stays in the chain; the message names it first, as every CLI refusal does
                    return Err(eyre::Report::new(LorentzError::DirectSymbolOverrideRefused {
                        symbols: serde_json::to_string(symbols)?,
                    })
                    .wrap_err("DirectSymbolOverrideRefused: a symbols override under the direct method"));
                }
                regularization_sha256(&state.model)?;
            }
            let direct = settings.lorentz_scheme.direct_option().is_some();
            let options = RecordOptions {
                level: self.record_level.unwrap_or_default(),
                symbolic_couplings: self.symbolic_couplings,
                resume: self.resume,
                depth_margin: self.depth_margin.unwrap_or(0),
                wall_limit: self.wall_limit,
                group: self.group_record.clone().map(|group| (group, self.group_order)),
            };
            let graphs: Vec<&Graph> = amplitude.graphs.iter().map(|term| &term.graph).collect();
            let ended = write_records(
                path,
                &options,
                &state.model,
                &graphs,
                &settings,
                evaluate_forest_with_depth,
            );
            write_early_traces();
            let ended = ended?;
            if let Some(end) = ended.filter(|end| *end != GraphEnd::Earlier) {
                // no later graph and no later command reads what the graph left in the stores of this process
                std::process::exit(end.exit_status());
            }
            if let Some(group) = self.group_record.as_ref().filter(|_| !direct) {
                // the graphs of this run only: it names those without a value, and one that the file has beside them is no
                // obstacle
                let ids: Vec<String> = graphs.iter().map(|graph| graph.name.to_string()).collect();
                write_group_record(path, group, &ids, self.group_order, &settings, &state.model)?;
            }
            if let Some(end) = ended {
                std::process::exit(end.exit_status());
            }
            return Ok(Vec::new());
        }
        // The direct method runs only through the records path, whose evaluator checks every used coupling expanded in
        // input parameters for the regulator and the tag before the forest; the plain output path below expands the
        // couplings after the Laurent calculation, unchecked
        if settings.lorentz_scheme.direct_option().is_some() {
            return Err(eyre!(
                "DirectWithoutRecords: the direct method (bmhv_direct) is evaluated through the records path only: pass \
                 --records <file>"
            ));
        }

        let mut renormalization_part: Vec<Atom> = Vec::new();
        let output_dir = if let Some(path) = self.result_path.clone() {
            fs::create_dir_all(&path)?;
            Some(path)
        } else {
            None
        };

        const MAX_PRINT_CHARS: usize = 4000;
        let clip_expr = |expr: &Atom, print_namespaces: bool| -> (String, bool) {
            let expr_str = if print_namespaces {
                format!("{:#}", expr)
            } else {
                format!("{}", expr)
            };
            if expr_str.len() > MAX_PRINT_CHARS {
                (format!("{}...", &expr_str[..MAX_PRINT_CHARS]), true)
            } else {
                (expr_str, false)
            }
        };

        for (index, graph_term) in amplitude.graphs.iter_mut().enumerate() {
            let mut part = graph_term
                .renormalization_part(&state.model, &settings)?
                .expression;

            let cooking = CookSettings::indices()
                .with_mode(CookMode::ReversibleEncoding)
                .with_representation_payloads(true, true);
            let simplified = SymbolicTensor::infer_indexed(cooking.try_cook(part.as_view())?)?
                .simplify_algebra(&AlgebraSettings {
                    color: Some(ColorSimplifySettings::default()),
                    ..Default::default()
                })?
                .to_dots()?;
            let simplified = cooking.uncook(simplified.expression().as_view()).expand();
            part = state
                .model
                .apply_parameter_replacement_rules(&state.model.expand_couplings(&simplified))
                .collect_factors();

            if self.align_to_rqft {
                part = (part
                    .replace(color_idx!(2, cof!(3)))
                    .with(Atom::num((1, 2)))
                    .replace(CS.nc)
                    .with(color_cas!(2, coad!(8)))
                    .replace(parse!("UFO::aS"))
                    .with(parse!("gs").pow(2) / (Atom::var(Symbol::PI) * 4))
                    / 8)
                .expand_num()
            }

            let (expr_to_print, clipped) = clip_expr(&part, self.print_namespaces);
            if clipped {
                info!(
                    "Renormalization part for graph '{}' (clipped):\n{}",
                    graph_term.graph.name, expr_to_print
                );
            } else {
                info!(
                    "Renormalization part for graph '{}':\n{}",
                    graph_term.graph.name, expr_to_print
                );
            }
            if let Some(dir) = &output_dir {
                let sanitized_name = graph_term
                    .graph
                    .name
                    .chars()
                    .map(|c| if c.is_ascii_alphanumeric() { c } else { '_' })
                    .collect::<String>();
                let file_name = format!("{:03}_{}.txt", index + 1, sanitized_name);
                let typst_name = format!("{:03}_{}.typ", index + 1, sanitized_name);
                let mut path = File::create(dir.join(file_name))?;
                write!(path, "{}", part.printer(PrintOptions::file()))?;
                let mut path = File::create(dir.join(typst_name))?;
                write!(
                    path,
                    "$ {} $",
                    part.printer(SpensoPrintSettings::typst_options())
                )?;
            }
            renormalization_part.push(part);
        }
        write_early_traces();

        if let Some(dir) = &output_dir {
            info!(
                "Saved renormalization part per graph for process {} in directory: {}",
                state.process_list.processes[process_id]
                    .definition
                    .folder_name
                    .green(),
                dir.display()
            );
        }

        Ok(renormalization_part)
    }
}

/// The named engine defects whose fix the code of this binary holds (the labels of the defect list), each
/// with the regression test of its fix: `(label, the test's file in the repository, the test's name)`. The
/// capabilities list the labels (`fixed_defects`); a label stands here only together with its own regression test,
/// which `renormalize_records` checks is in the tree. E1: the embedding of split loop momenta and function-valued
/// index labels; E2: a rescaled boundary momentum inside an embedding or a Levi-Civita tensor in the local Taylor
/// step; E3: the split guard per distinct Dirac structure; E4: canonical BMHV keys; E5: the two-loop gluon
/// self-energy with three-gluon vertices.
pub const FIXED_DEFECTS: [(&str, &str, &str); 5] = [
    (
        "E1",
        "crates/gammalooprs/src/uv/lorentz_embed_tests.rs",
        "bmhv_embedding_returns_function_valued_labels_uncooked",
    ),
    (
        "E2",
        "crates/gammalooprs/src/uv/lorentz_bmhv_tests.rs",
        "bmhv_components_let_the_rescaling_reach_a_boundary_momentum",
    ),
    (
        "E3",
        "crates/gammalooprs/src/uv/lorentz_bmhv_tests.rs",
        "bmhv_split_guard_counts_each_distinct_structure",
    ),
    (
        "E4",
        "crates/gammalooprs/src/uv/lorentz_bmhv_tests.rs",
        "bmhv_canonical_keys_identify_relabelled_terms",
    ),
    (
        "E5",
        "crates/gammalooprs/tests/uv_bmhv_gluon.rs",
        "bmhv_two_loop_three_gluon_self_energies_in_barred_slots",
    ),
];

/// The schema name of a record line of `renormalize --records`.
pub const RECORD_SCHEMA: &str = "gammaloop.renormalize.record/1";
/// The schema name of the `renormalize --capabilities` output. Version 2: `key_form` is an object with the key
/// form of each Lorentz scheme (version 1: one string), and `fixed_defects` lists the engine defects fixed in the
/// binary's code; a reader that knows only version 1 must refuse version 2.
pub const CAPABILITIES_SCHEMA: &str = "gammaloop.renormalize.capabilities/2";
/// The member of a journal's `started` line with the SHA-256 of the graph file that the graph was read from. It is `null`
/// for a graph that the command `import graphs` has not read, for example one of a saved state. The capabilities have a
/// member of this name with the value `true`.
const GRAPH_FILE: &str = "graph_file_sha256";
/// The form of the values of an `ok` record whose forest keys are raw ([`KeyForm::Raw`], the conventional scheme),
/// its field `key_form`: the forest's keys as it returns them (no tensor canonicalisation), with their contracted
/// dummy labels renamed by [`canonical_dummies`]. Keys in a canonical form of the forest carry that form's label
/// instead ([`record_key_form`]).
pub const KEY_FORM: &str = "raw_dummies_renamed/1";
/// The meaning of the keys of the form `bmhv_blocks/2`, written in each record that carries it (field
/// `key_meaning`), so that a reader needs no other document. The sentence `key_meaning` adds for a record of a
/// model with an index-model block; a record of a model without the block keeps [`BMHV_BLOCKS_MEANING`] alone.
pub const MULTIPLET_MEANING: &str = "MULTIPLET (a model with an index-model block): the record is stamped (field \
index_model: the sha256 of the block's canonical JSON and the state raw) and is NOT a class datum, with or without labels: \
only the contraction tool reads it, which contracts the index network of every decoration; group_sum, the comparison \
tool and the relabelling tool refuse it. A key value is a polynomial in the graph's occurrence labels UFO::lab of a row \
id and an occurrence integer, one label per labelled occurrence in every term (a graph without labels: the unit \
monomial); occurrence_labels lists the labelled occurrences (vertex = the occurrence integer, rule, label ids) and the \
label monomials of the keys (pairs [label id, occurrence integer]); input_monomials lists the monomials of the input, \
each with all_keys_zero, a positive decision (decided_by: present_in_keys, graph_evaluation, or own_evaluation = the \
decoration evaluated alone gave zero keys), never read off an absence; momentum_eliminated is the index i of the \
external momentum P(i) the keys eliminate by momentum conservation; loop_ratio is the per-loop ratio m/c of the \
engine's settings (its exact text), on which the class sum's weight rests; uncovered lists per site and key the colour \
signatures without a basis and the full Minkowski slots outside the building blocks.";
pub const BMHV_BLOCKS_MEANING: &str = "BMHV scheme (Breitenlohner-Maison-'t Hooft-Veltman), d = 4 - 2 eps = 4 + dh. \
A key {k, r, value} is the coefficient of eta^r eps^-k of the graph's counterterm, eps the regulator and r the TOTAL \
power of the evanescent tag eta of the term: the scalar dh of closed hatted lines (every scalar dh produced by the \
Dirac algebra written -2 eta) and the power of eta of any coupling the engine admits (today none: a coupling holding \
eta is refused by name); no key value holds eta. Values: polynomials \
in the model's input parameters (couplings written by their expressions), the masses and pi, times building blocks: \
gammalooprs::pbar(i, mink(dim, mu)) and gammalooprs::phat(i, mink(dim, mu)), the barred (4-dimensional) and hatted \
((d-4)-dimensional) parts of external momentum i with the open index mu; in element values (a subgraph's external \
momenta are edge momenta Q(e) of the graph) gammalooprs::qbar(e, mink(dim, mu)) and gammalooprs::qhat(e, mink(dim, mu)), \
the same for the momentum of edge e; gammalooprs::gbar(mink(dim, mu), mink(dim, nu)) \
and gammalooprs::ghat(..), the barred and hatted metrics between two open indices; dot(P(i, mink(4)), P(j, mink(4))) = \
pbar_i.pbar_j and dot(P(i, mink(dh)), P(j, mink(dh))) = phat_i.phat_j. No full momentum, full product or projector \
beside them. Levi-Civita tensor: gammalooprs::levi_civita with levi_civita(0,1,2,3) = +1, \
antisymmetric (indices in canonical order, sign of the permutation); an argument mink(dim, mu) is the open index mu \
(its barred part: the tensor is 4-dimensional), an argument P(i, mink(4)) or Q(e, mink(4)) the contraction with \
that barred momentum; a summed argument mink(4, x) remains only against an object that is not a building block \
(e.g. a gamma matrix of an open spinor line). EQUAL TEXT: two keys with equal text are equal \
values. A key is written in a canonical form (summed labels canonical, Dirac words and Levi-Civita products in \
Idenso's canonical form, colour by Idenso's colour simplification), so equal values are equal text EXCEPT: a key \
with an open spinor line (a Dirac word with open spinor indices) is not reduced by the 4-dimensional Dirac identities \
(e.g. epsilon times five gammas against epsilon times three): two such keys can be equal values with different text; \
compare them by value (e.g. the port's reduction onto antisymmetrised barred and hatted products). \
ELEMENT VALUES (elements[].value, value_before_mass_identification, keys_before_mass_identification) are written in \
this same normal form by the same function as the keys (blocks, canonical summed labels, colour, numeric invariants); \
elements[].value carries value_symbolic_colour beside each value as the keys do. \
COLOUR: the colour factor of every term is written in a basis of the invariants of its open colour slots (cof, coad; \
two adjoint g^{ab}; three adjoint f^{abc} and Tr(T^a T^b T^c) + Tr(T^a T^c T^b); a fundamental and an antifundamental \
delta; with one adjoint T^a_{ij}; every other signature by a basis selected greedily from products of generator chains \
and traces, e.g. four adjoint slots a<b<c<d at N = 3: d_ab d_cd, d_ac d_bd, d_ad d_bc, Tr(abcd) + Tr(adcb), \
Tr(abdc) + Tr(acdb), Tr(abcd) - Tr(adcb), Tr(abdc) - Tr(acdb), Tr(acbd) - Tr(adbc), the SU(3) relation \
Tr(abcd) + Tr(adcb) + Tr(abdc) + Tr(acdb) + Tr(acbd) + Tr(adbc) = (d_ab d_cd + d_ac d_bd + d_ad d_bc)/4 removing \
Tr(acbd) + Tr(adbc)), and then, as the LAST step, every group invariant is written as its exact number for the \
model's colour group SU(N) (N from the model's gauge_groups; gammalooprs::uv::blocks::numeric_group_invariants): \
Tr(T^a T^b) = T_F delta^{ab} with T_F = idx(2, cof(N)) = 1/2, C_F = cas(2, cof(N)) = (N^2 - 1)/(2N), \
C_A = cas(2, coad(N^2 - 1)) = idx(2, coad(N^2 - 1)) = N, Nc = N, the Gram and higher invariants of normalised \
symmetrised traces (d_F^{abc} = Tr(T^(a T^b T^c)) = d^{abc}/4) by Idenso's SU(N) tables. So the value is canonical \
in the group: two values equal through a group relation (e.g. C_A - 2 C_F = 1/N) have equal text. The field \
value_symbolic_colour beside a value is the same key BEFORE that numeric step (invariants as symbols; in a basis \
selected greedily the coefficients are already numbers): FOR DISPLAY; NOT CANONICAL; NEVER COMPARED. \
C12: the record's field c12 is the witness C12 of the graph (GENERAL_BOOKKEEPING 2.9): (i) an ordinary (ghost-zero) \
graph has keys with r = 0 only; (ii) the pole of every ordinary proper child, read before the building-block split, \
holds no tag and no hatted object; ordinary_children_examined counts the children read, vacuous marks a graph with \
none, failures name the check, the support and the key; the group record sums the members' witnesses.";

/// The meaning of the keys of the form `bmhv_direct/1` (the direct, coloured-vertex BMHV scheme), written in each
/// record that carries it (field `key_meaning`).
pub const BMHV_DIRECT_MEANING: &str = "DIRECT BMHV scheme (coloured vertex, no evanescent tag), d = 4 - 2 eps = 4 + dh, \
every scalar dh written -2 eps. A key {k, r, value} has r = 0 always. k >= 1: the coefficient of eps^-k of the \
graph's counterterm -K[Rbar G], the OPEN POLE (hatted parts kept, not projected). k = 0 (ghost-number-one graphs \
only): the coefficient of eps^0 of -P[Rbar G]_0, the PROJECTED CONSTANT (P: hatted external objects to zero, full \
slots to barred; barred building blocks only), with the sign of the poles; Rbar subtracts every divergent subgraph \
by its poles, and one that contains the source vertex (the vertex of an insertion role) also by its projected \
constant, re-embedded in the parent (-K[F] - PiBar P[F]_0). The field constant certifies the k = 0 key: complete \
(the eps^0 window was complete: a missing k = 0 key MEANS zero), not_requested (ghost-number-zero graph: poles \
only), zero_convergent_root (a ghost-number-one graph whose top has a negative degree: no root counterterm, every \
key zero by definition), incomplete (no constant: refuse it). The field direct_option is the sub-option (A: the \
complete product at every ghost-one root; C: coefficient orders). Values: as in bmhv_blocks/2 (the same writer: \
polynomials in the model's input parameters, the masses and pi, times building blocks pbar, phat, qbar, qhat, gbar, \
ghat, dot products of barred or hatted momenta, gammalooprs::levi_civita with levi_civita(0,1,2,3) = +1; colour in \
a basis of its open slots, group invariants as numbers). No key value holds eps or a symbol named like the \
model's evanescent tag (refused). ELEMENT VALUES: an element's value is its counterterm, a coloured element's \
with its subtracted projected constant -P[F]_0 as k = 0.";

/// Appended to `key_meaning` in a record of the four-dimensional external space (field `external_space`
/// `four_dimensional`): there the open pole and the element values carry no hatted part of a true external object.
/// The text before it stays that of a full record, which is written unchanged.
pub const FOUR_DIMENSIONAL_EXTERNAL_MEANING: &str = "FOUR-DIMENSIONAL EXTERNAL SPACE (field external_space \
four_dimensional): the true external objects (the external momenta, the open slots on the external half-edges) are \
four-dimensional; their hatted occurrences are zero from the Feynman rules on and P_ext drops every term that holds \
one, in every key (the open pole included) and in every element's keys, before C1 and the exact-zero step of the \
elements. Hatted parts kept, above, then means the hatted parts of the internal objects (loop momenta, internal \
slots) only; P of the projected constant already sets the hatted external objects to zero.";

/// Appended to [`BMHV_DIRECT_MEANING`] in the records of option C (the records of option A keep their text).
pub const OPTION_C_MEANING: &str = "OPTION C: at the ghost-number-one root each loop-free coefficient c gives its \
open pole [c I] through 1/eps and its projected constant [P c I] at eps^0 (two readouts), the integral I requested \
through the order the coefficient's valuation in eps needs; a coefficient whose split by P is not certified keeps \
the complete product through eps^0 and is counted in fallbacks. root_channels counts the root's coefficients and \
planned readouts by channel; scalar_order_max and root_scalar_order_max are the largest orders of eps through which \
a scalar integral was requested, over the forest and at the root's pairs; master_order_max is the largest Laurent \
order of a master integral that the reduction required during THIS evaluation, master_depth_max the largest number \
of orders beyond a master's leading power: pooled over the forest (proper nodes included), and counting only the \
integrals requested from the reduction during the evaluation (an integral served by the process's memo of scalar \
integrals is not counted: null when every integral was served), so they compare schemes only between fresh \
processes.";

/// The field `key_form` of an `ok` record whose forest keys are in `form` (`ForestEvaluation::key_form`, the one
/// source of the field): [`KEY_FORM`] for raw keys, whose dummy labels the record renames; the forest's own label
/// for a canonical form, whose keys the record writes as the forest returns them (never renamed on top of it).
///
/// ```
/// use gammaloop_api::commands::renormalize::{record_key_form, KEY_FORM};
/// use gammalooprs::uv::evaluation::KeyForm;
///
/// assert_eq!(record_key_form(KeyForm::Raw), KEY_FORM);
/// assert_eq!(record_key_form(KeyForm::BMHV_CANONICAL), "bmhv_canonical/1");
/// assert_eq!(record_key_form(KeyForm::BMHV_BLOCKS), "bmhv_blocks/2");
/// ```
pub fn record_key_form(form: KeyForm) -> String {
    if form.is_canonical() {
        form.label()
    } else {
        KEY_FORM.to_owned()
    }
}
/// Attempts of one graph (starts since its last record, over all runs of one records file) before it is
/// recorded `failed`. A process starts a graph once, and a refusal, a failure or a panic is recorded at once: a start
/// without a record is one whose process was killed or crashed. `--resume` evaluates such a graph again, and the bound
/// keeps a graph that takes down every process from being started for ever.
const MAX_ATTEMPTS: u32 = 2;
/// Starts of one graph ended from OUTSIDE the engine that are not counted as attempts: an `interrupted` journal
/// line directly after the graph's `started` line, as an existing journal may hold one (the supervisor itself
/// writes none: a retry sets the earlier work directory aside). Beyond this many such starts of one graph, an
/// interruption counts again, so a graph cannot escape [`MAX_ATTEMPTS`] by taking down its supervisor instead of
/// the engine.
const MAX_INTERRUPTIONS: u32 = 3;
/// Exit status of a process ended by `--wall-limit` (that of `timeout(1)`).
const TIMED_OUT_EXIT: i32 = 124;

/// How a graph without a value ended. Its record is written, then the process ends: its stores (reduced tables, words,
/// colour networks) can hold what the graph left, and a later graph would read it. A new process starts with empty
/// stores (`--resume`); a direct run, which is never resumed, is void.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum GraphEnd {
    /// Refused by name ([`refusal`]).
    Refused,
    /// Another error, or no record after [`MAX_ATTEMPTS`] starts.
    Failed,
    /// A panic of the evaluation; the record is `failed`.
    Panicked,
    /// No graph of this run: every graph has a record, and one of an earlier process has no value (`--resume`).
    Earlier,
}

impl GraphEnd {
    /// The `reason` of the journal's `stopped` line.
    fn reason(self) -> &'static str {
        match self {
            Self::Refused => "refused",
            Self::Failed => "failed",
            Self::Panicked => "panicked",
            Self::Earlier => "records without a value",
        }
    }

    /// The exit status of the process. It is not that of an error of the command (1), of a stop by name in the algebra
    /// (86, `idenso::watch::stop`), of a panic that nobody caught (101), of the wall limit ([`TIMED_OUT_EXIT`]) or of a
    /// signal (above 128).
    fn exit_status(self) -> i32 {
        match self {
            Self::Refused => 120,
            Self::Failed => 121,
            Self::Panicked => 122,
            Self::Earlier => 123,
        }
    }
}

/// The named error of a refusal in `report`: the variant of the forest's [`LorentzError`] in the error
/// chain (an entry without a kernel of the scheme, an admission or a guard of the scheme), or of the label checks
/// of a model with an index-model block ([`multiplet_guard::LabelError`]), or a subgraph without a counterterm that
/// the forest needs ([`DivergentWithoutBasis`], [`UnionNotFactorized`]), or a momentum routing along a tree that leaves
/// out a node ([`RoutingError::ForestGuideMismatch`]), or one of five refusals of Idenso (`OneNameForTwoSums`,
/// `OppositeEmbedding`, `OpenInTwoSpaces`, `IndexInScalarData`, `WordInScalarData`). A failure of the
/// BMHV algebra itself ([`LorentzError::Bmhv`]) and every other error are failures, not refusals.
fn refusal(report: &eyre::Report) -> Option<String> {
    report.chain().find_map(|cause| {
        // the label checks of a model with an index-model block refuse by name
        if let Some(error) = cause.downcast_ref::<multiplet_guard::LabelError>() {
            let name = format!("{error:?}");
            let end = name
                .find(|c: char| !(c.is_ascii_alphanumeric() || c == '_'))
                .unwrap_or(name.len());
            return Some(name[..end].to_owned());
        }
        if cause.is::<DivergentWithoutBasis>() {
            return Some("DivergentWithoutBasis".to_owned());
        }
        if cause.is::<UnionNotFactorized>() {
            return Some("UnionNotFactorized".to_owned());
        }
        if matches!(
            cause.downcast_ref::<LmbError>(),
            Some(LmbError::Routing(RoutingError::ForestGuideMismatch { .. }))
        ) {
            return Some("ForestGuideMismatch".to_owned());
        }
        match cause.downcast_ref::<TensorInferenceError>() {
            Some(TensorInferenceError::OneNameForTwoSums { .. }) => {
                return Some("OneNameForTwoSums".to_owned());
            }
            Some(TensorInferenceError::OppositeEmbedding { .. }) => {
                return Some("OppositeEmbedding".to_owned());
            }
            Some(TensorInferenceError::OpenInTwoSpaces { .. }) => {
                return Some("OpenInTwoSpaces".to_owned());
            }
            Some(TensorInferenceError::IndexInScalarData { .. }) => {
                return Some("IndexInScalarData".to_owned());
            }
            Some(TensorInferenceError::WordInScalarData { .. }) => {
                return Some("WordInScalarData".to_owned());
            }
            _ => {}
        }
        let error = cause.downcast_ref::<LorentzError>()?;
        if matches!(error, LorentzError::Bmhv(_)) {
            return None;
        }
        let name = format!("{error:?}");
        let end = name
            .find(|c: char| !(c.is_ascii_alphanumeric() || c == '_'))
            .unwrap_or(name.len());
        Some(name[..end].to_owned())
    })
}

/// The build identity of this binary: the build-time environment variable `GAMMALOOP_ID` (set by the
/// build script that names the binary), else `unidentified`.
///
/// ```
/// let id = gammaloop_api::commands::renormalize::gammaloop_id();
/// assert!(!id.is_empty());
/// ```
pub fn gammaloop_id() -> &'static str {
    option_env!("GAMMALOOP_ID").unwrap_or("unidentified")
}

/// The capabilities of this binary for `renormalize --records`, as written by `--capabilities`.
///
/// ```
/// let capabilities = gammaloop_api::commands::renormalize::capabilities();
/// assert_eq!(capabilities["record_schema"], "gammaloop.renormalize.record/1");
/// ```
pub fn capabilities() -> Value {
    json!({
        "schema": CAPABILITIES_SCHEMA,
        "gammaloop_id": gammaloop_id(),
        "record_schema": RECORD_SCHEMA,
        "key_form": {
            "conventional": record_key_form(KeyForm::Raw),
            "bmhv": record_key_form(KeyForm::BMHV_BLOCKS),
            "bmhv_direct": record_key_form(KeyForm::BMHV_DIRECT),
        },
        "record_levels": ["none", "elements", "numerators"],
        "lorentz_schemes": ["conventional", "bmhv", "bmhv_direct"],
        "options": [
            "records", "record-level", "symbolic-couplings", "resume", "depth-margin", "wall-limit",
            "loop-momentum-rule", "max-split-gammas", "workflow-trace", "workflow-dump", "external-space",
        ],
        GRAPH_FILE: true,
        "fixed_defects": FIXED_DEFECTS.iter().map(|(label, _, _)| *label).collect::<Vec<_>>(),
        "max_vacuum_loops": gammalooprs::utils::init_vakint()
            .and_then(|_| gammalooprs::uv::records::capabilities())
            .map(|capabilities| Value::from(capabilities.max_vacuum_loops))
            .unwrap_or(Value::Null),
    })
}

fn write_capabilities(path: &Path) -> Result<()> {
    let mut text = serde_json::to_string(&capabilities())?;
    text.push('\n');
    fs::write(path, text)
        .wrap_err_with(|| format!("could not write the capabilities to '{}'", path.display()))?;
    info!(
        "Wrote the capabilities of this binary to {}",
        path.display()
    );
    Ok(())
}

/// The options of one `renormalize --records` run.
struct RecordOptions {
    level: RecordLevelOption,
    symbolic_couplings: bool,
    resume: bool,
    depth_margin: u32,
    wall_limit: Option<f64>,
    /// The group file and its order (`--group-record`, `--group-order`). A direct run writes it itself, before its
    /// `finished` line; in the tagged method it is written after the run.
    group: Option<(PathBuf, Option<i64>)>,
}

/// What an earlier run of the same records file left: the graphs with a record, and the attempts of every
/// graph since its last record (its `started` journal lines after its last `done` line: a graph whose record
/// was deleted starts afresh; a start followed directly by an `interrupted` line is not counted, at most
/// [`MAX_INTERRUPTIONS`] times per graph).
#[derive(Default)]
struct Previous {
    recorded: BTreeSet<String>,
    /// The graphs of the file whose last record has another status than `ok` (`refused`, `failed`, `timed_out`), with it.
    without_value: BTreeMap<String, String>,
    started: BTreeMap<String, u32>,
    /// Per graph since its last record: (starts interrupted from outside the engine, of them not counted).
    interrupted: BTreeMap<String, (u32, u32)>,
}

/// The journal of a records file: `<records>.journal` (the completion check's, [`direct_completion::journal_path`]).
fn journal_path(records: &Path) -> PathBuf {
    direct_completion::journal_path(records)
}

/// The group record of a records file (`--group-record`; the tagged method: read back from the file after the run):
/// the sum over the graphs `ids` of `(-1)^(order - loops)` times each graph's keys, per key `(k, r)`, expanded
/// ([`group_document`]).
fn write_group_record(
    records: &Path,
    out: &Path,
    ids: &[String],
    order: Option<i64>,
    settings: &UVgenerationSettings,
    model: &Model,
) -> Result<()> {
    // The run's own records file read back through its journal's scheme (the `begin` line this tagged run wrote),
    // and no record of it contradicts that scheme
    match direct_completion::records_scheme(records) {
        Ok(RecordsScheme::Tagged) => {}
        Ok(RecordsScheme::Direct) => {
            return Err(eyre!(
                "REFUSED SchemeContradiction: {}: the journal begins a {DIRECT_SCHEME} run; the tagged group record is \
                 not written from it",
                records.display()
            ))
        }
        Err(refusal) => return Err(eyre!("REFUSED {refusal}")),
    }
    let lines = complete_lines(records)?;
    if let Some(record) = lines.iter().find(|record| feynkit_renorm::records_read::is_direct_record(record)) {
        return Err(eyre!(
            "REFUSED SchemeContradiction: {}: graph '{}' is a record of the direct method in a tagged run's file",
            records.display(),
            record["id"]
        ));
    }
    let doc = group_document(lines, ids, order, settings, model)?;
    fs::write(out, serde_json::to_string(&doc)? + "\n")
        .wrap_err_with(|| format!("could not write '{}'", out.display()))?;
    Ok(())
}

/// The group record of the graphs `ids` from the records `lines` (the last line of each id): refused unless every
/// graph has an `ok` record; the sum of [`group_sum`] (its admission and join included). A direct run calls it on its
/// OWN records, before its `finished` line.
fn group_document(
    lines: Vec<Value>,
    ids: &[String],
    order: Option<i64>,
    settings: &UVgenerationSettings,
    model: &Model,
) -> Result<Value> {
    let mut latest: BTreeMap<String, Value> = BTreeMap::new();
    for line in lines {
        if let Some(id) = line["id"].as_str() {
            latest.insert(id.to_owned(), line);
        }
    }
    let mut problems = Vec::new();
    let mut graphs = Vec::new();
    for id in ids {
        match latest.get(id) {
            Some(record) if record["status"].as_str() == Some("ok") => graphs.push(record),
            Some(record) => problems.push(format!("{id}: {}", record["status"])),
            None => problems.push(format!("{id}: no record")),
        }
    }
    if !problems.is_empty() {
        return Err(eyre!(
            "no group record: {} of {} graphs are not ok ({})",
            problems.len(),
            ids.len(),
            problems.join("; ")
        ));
    }
    Ok(sum_members(&graphs, order, settings, model)?.document())
}

/// The sum of a group's per-graph records (the content of the group record of `--group-record`).
pub struct GroupSum {
    /// The group's loop order.
    pub order: i64,
    /// Per graph: `id`, `loops`, `weight`.
    pub members: Vec<Value>,
    /// Per key: the number of terms of the expanded sum before the canonical form.
    pub terms_as_summed: Vec<Value>,
    /// The summed keys, by `(r, k)`, in the scheme's canonical form; zero keys dropped.
    pub keys: BTreeMap<(u32, u32), Atom>,
    /// The keys `(r, k)` of the members (the union over the graphs) whose sum is zero in the scheme's canonical form:
    /// the only keys of a member the group record does not carry (every other key of every member is in `keys`).
    pub keys_zero_in_sum: Vec<(u32, u32)>,
    /// The members' witnesses C12 summed ([`group_c12`]); `None` when no member carries one.
    pub c12: Option<Value>,
    /// The members' stamp (`index_model`), the same for every member once admitted: a record `contracted` with the
    /// model's index-model fingerprint; `None` for unstamped members (a model without the block), whose group
    /// record is written as before.
    pub index_model: Option<Value>,
    /// The direct form's joined stamp of the group ([`join_direct_stamps`]): `None` for tagged members, whose group
    /// record is written as before.
    pub direct: Option<DirectStamp>,
    gammaloop_id: Value,
    legs: Value,
    key_form: Value,
    /// The members' `external_space` (the same for every member); `None` when they state none (`d_dimensional`).
    external_space: Option<Value>,
}

impl GroupSum {
    /// The group record (`gammaloop.renormalize.group/1`).
    pub fn document(&self) -> Value {
        let keys: Vec<Value> = self
            .keys
            .iter()
            .map(|((r, k), value)| {
                let terms = match value.as_view() {
                    AtomView::Add(add) => add.get_nargs(),
                    _ => 1,
                };
                json!({"k": k, "r": r, "terms": terms, "value": value.to_canonical_string()})
            })
            .collect();
        let mut document = json!({
            "schema": "gammaloop.renormalize.group/1",
            "gammaloop_id": self.gammaloop_id,
            "order": self.order,
            "graphs": self.members,
            "legs": self.legs,
            "key_form": self.key_form,
            "terms_as_summed": self.terms_as_summed,
            "keys_zero_in_sum": self
                .keys_zero_in_sum
                .iter()
                .map(|(r, k)| json!({"k": k, "r": r}))
                .collect::<Vec<_>>(),
            "keys": keys,
            "c12": self.c12,
        });
        if let Some(stamp) = &self.index_model {
            document[multiplet_guard::STAMP_FIELD] = stamp.clone();
        }
        if let Some(space) = &self.external_space {
            document[feynkit_renorm::direct::EXTERNAL_SPACE_FIELD] = space.clone();
        }
        if let Some(stamp) = &self.direct {
            for (field, value) in stamp.fields() {
                document[field] = value;
            }
        }
        document
    }
}

/// The sum over the records `graphs` (each `ok`, of one group) of `(-1)^(order - loops)` times each graph's keys,
/// per key `(k, r)`, expanded, then in the scheme's canonical form; `order` `None`: the largest loop count.
///
/// A RAW record of the direct form is refused by name (`DirectRunNotFinished`): the public sum reads direct records
/// only from a records file that passes the completion check ([`group_sum_of_records`]). Its members are tagged
/// records and direct members transported by the contraction tool (the stamp `contracted`), whose raw records the
/// tool checked.
pub fn group_sum(
    graphs: &[&Value],
    order: Option<i64>,
    settings: &UVgenerationSettings,
    model: &Model,
) -> Result<GroupSum> {
    if let Some(record) = graphs.iter().find(|record| raw_direct(record)) {
        return Err(eyre!(
            "no group record: {}: graph '{}' is a raw direct record, summed only from its records file once the \
             completion check passes (group_sum_of_records)",
            direct_completion::NOT_FINISHED,
            record["id"]
        ));
    }
    sum_members(graphs, order, settings, model)
}

/// Whether `record` is a RAW record of the direct form (its form `bmhv_direct/1`, not transported by the contraction
/// tool: no `index_model` stamp in the state `contracted`).
fn raw_direct(record: &Value) -> bool {
    record["key_form"] == record_key_form(KeyForm::BMHV_DIRECT)
        && !feynkit_renorm::record_admission::read_stamp(record)
            .ok()
            .flatten()
            .is_some_and(|(_, state)| state == feynkit_renorm::record_admission::STATE_CONTRACTED)
}

/// The public sum of a records file's graphs (the last record of each id, every one `ok`), read through the scheme its
/// journal's `begin` line declares ([`crate::commands::compare_records::read_records`]): a file without a readable
/// `begin` line is refused (`SchemeUndeclared`), and a direct file passes
/// [`direct_completion::verify_direct_completion`] (on the bytes read) before any line is parsed: the group sum of a
/// direct run is the sum of a run that is done.
pub fn group_sum_of_records(
    records: &Path,
    order: Option<i64>,
    settings: &UVgenerationSettings,
    model: &Model,
) -> Result<GroupSum> {
    let read = crate::commands::compare_records::read_records(records)?;
    let graphs: Vec<&Value> = read.values().collect();
    if let Some(record) = graphs.iter().find(|record| record["status"] != "ok") {
        return Err(eyre!("no group record: graph '{}' has the status {}", record["id"], record["status"]));
    }
    sum_members(&graphs, order, settings, model)
}

/// A record's id for a refusal text: `'a'` for a string id, the JSON text of anything else (exact integers).
fn quoted_id(record: &Value) -> String {
    match &record["id"] {
        Value::String(id) => format!("'{id}'"),
        other => other.to_string(),
    }
}

/// [`group_sum`] without the refusal of raw direct members: for a direct run's own records and for records a
/// verified reading returned ([`group_sum_of_records`]).
fn sum_members(
    graphs: &[&Value],
    order: Option<i64>,
    settings: &UVgenerationSettings,
    model: &Model,
) -> Result<GroupSum> {
    let Some(first) = graphs.first() else {
        return Err(eyre!("no group record: the run has no graph"));
    };
    // Only admitted records are summed (an unstamped record when the model has no index-model block, a record
    // contracted with the model's own block; never a raw record, labelled or not, nor a record holding a label
    // head), each refusal by name
    let index_model = multiplet_guard::index_model_fingerprint(model);
    for record in graphs {
        feynkit_renorm::record_admission::admit_record(index_model.as_deref(), record)
            .map_err(|refusal| eyre!("no group record: {refusal}"))?;
    }
    for record in graphs {
        if record["legs"] != first["legs"] || record["key_form"] != first["key_form"] {
            return Err(eyre!(
                "no group record: graph '{}' has other legs or another key form than '{}'",
                record["id"],
                first["id"]
            ));
        }
        let space = feynkit_renorm::direct::EXTERNAL_SPACE_FIELD;
        if record.get(space) != first.get(space) {
            return Err(eyre!(
                "MixedExternalSpace: no group record: graph '{}' states {space} {} and graph '{}' {}: records of \
                 different external spaces are never added",
                record["id"],
                record.get(space).unwrap_or(&Value::Null),
                first["id"],
                first.get(space).unwrap_or(&Value::Null)
            ));
        }
    }
    let direct = direct_stamp_of_group(graphs)?;
    // the members' symbols are the summing model's
    if let Some(stamp) = &direct {
        // direct members are summed with the BMHV key writer of the model's own symbols: a symbols setting is refused
        // by name, and settings of another scheme (the conventional key writer keeps a key whose sum is zero) or of
        // another direct option are refused (`DirectSettingsMismatch`); the BMHV settings of the class path
        // (`compare_records::bmhv_settings`) pass
        if let Some(symbols) = settings.lorentz_scheme.bmhv_settings().and_then(|scheme| scheme.symbols.as_ref()) {
            return Err(eyre::Report::new(LorentzError::DirectSymbolOverrideRefused {
                symbols: serde_json::to_string(symbols)?,
            })
            .wrap_err("no group record: DirectSymbolOverrideRefused: a symbols setting beside direct members"));
        }
        let mismatch = match (settings.lorentz_scheme.bmhv_settings(), settings.lorentz_scheme.direct_option()) {
            (None, _) => Some("the conventional scheme".to_owned()),
            (Some(_), Some(option)) if option.label() != stamp.option => {
                Some(format!("the direct option {}", option.label()))
            }
            _ => None,
        };
        if let Some(scheme) = mismatch {
            return Err(eyre!(
                "no group record: DirectSettingsMismatch: direct members of option {} are summed under BMHV settings \
                 (their direct option's, or the class path's), not under {scheme}",
                stamp.option
            ));
        }
        let own = regularization_sha256(model).map_err(|error| eyre!("no group record: {error}"))?;
        if stamp.regularization_sha256 != own {
            return Err(eyre!(
                "no group record: ForeignRegularization: the members state the regularization digest {}, the model's \
                 is {own}",
                stamp.regularization_sha256
            ));
        }
    }
    let loops = |record: &Value| record["loops"].as_i64();
    if let Some(record) = graphs.iter().find(|record| loops(record).is_none()) {
        return Err(eyre!(
            "no group record: graph '{}' has no loop count",
            record["id"]
        ));
    }
    // exact integers: a negative loop count is refused (loops >= 0); with 0 <= loops <= order the parity's
    // `order - loops` below cannot overflow (its check is defence in depth)
    if let Some(record) = graphs.iter().find(|record| loops(record).is_some_and(|l| l < 0)) {
        return Err(eyre::Report::new(feynkit_renorm::exact_int::ExactIntError::new(
            "renormalize::group_sum",
            format!("graph {} has a negative loop count", quoted_id(record)),
            &record["loops"],
        )));
    }
    let order = order.unwrap_or_else(|| graphs.iter().filter_map(|r| loops(r)).max().unwrap_or(0));
    // The order narrowed exactly (a reader of the group record read 4294967299 as 3), refused by name
    feynkit_renorm::exact_int::narrow::<u32, i64>("renormalize::group_sum", "the group's order", order)
        .map_err(eyre::Report::new)?;
    // The model's couplings and parameters that carry a constant (each member's own check below)
    let carriers = feynkit_renorm::member_check::ConstantCarriers::of_model(model);
    let mut sums: BTreeMap<(u32, u32), Atom> = BTreeMap::new();
    let mut members = Vec::new();
    for record in graphs {
        let graph_loops = loops(record).unwrap();
        if graph_loops > order {
            return Err(eyre!(
                "no group record: graph '{}' has {graph_loops} loops, more than the order {order}",
                record["id"]
            ));
        }
        let weight = if feynkit_renorm::exact_int::checked(
            "renormalize::group_sum",
            "an order minus a loop count",
            "-",
            order,
            graph_loops,
            order.checked_sub(graph_loops),
        )? % 2
            == 0
        {
            1
        } else {
            -1
        };
        members.push(json!({"id": record["id"], "loops": graph_loops, "weight": weight}));
        // each member's keys: checked coordinates, each once
        let mut seen = BTreeSet::new();
        // exact integers: the record's key list is read by name. A missing (or `null`) or mistyped `keys` is refused,
        // never read as an empty list (a fallback that reads a missing or mistyped field as a value stays a refusal by
        // name)
        let keys = match &record["keys"] {
            Value::Array(keys) => keys,
            Value::Null => {
                return Err(eyre!(
                    "REFUSED [MissingList] at renormalize::group_sum: record {} has no list `keys`",
                    quoted_id(record)
                ));
            }
            other => {
                return Err(eyre!(
                    "REFUSED [NotAList] at renormalize::group_sum: record {} has a `keys` that is not a list: {other}",
                    quoted_id(record)
                ));
            }
        };
        for key in keys {
            let (Some((r, k)), Some(text)) = (key_coordinate(key), key["value"].as_str()) else {
                return Err(eyre!(
                    "graph '{}': a key without a coordinate (r, k) of u32 or a value: {key}",
                    record["id"]
                ));
            };
            if !seen.insert((r, k)) {
                return Err(eyre!("no group record: graph '{}' has the key ({r}, {k}) twice", record["id"]));
            }
            let value = symbolica::try_parse!(text)
                .map_err(|error| eyre!("graph '{}': key ({k}, {r}): {error}", record["id"]))?;
            // The member's OWN key before it is added, whatever its flags say, under the member's scheme, ghost
            // number (its legs, and its direct certificate) and validated loop count
            // (`AdmissionContext::replay_record`), never the order
            graph_key_check(&value, || member_rule(record, model), (r, k), &carriers)
                .map_err(|refusal| eyre!("no group record: graph {}: {refusal}", quoted_id(record)))?;
            // Nothing flagged is added, whatever the flags of a contracted direct member say, so that no two members
            // cancel a logarithm; the raw records of a run (`group_sum_of_records`) keep their own way
            if direct.is_some() && !raw_direct(record) {
                key_flags(&value, (r, k), || AdmissionContext::replay_record(record, model).map_err(|e| e.to_string()))
                    .map_err(|(name, detail)| eyre!("REFUSED [{name}] graph {}: {detail}", quoted_id(record)))?;
            }
            *sums.entry((k, r)).or_insert(Atom::Zero) += value * Atom::num(weight);
        }
    }
    // The sum in the scheme's canonical form (the per-graph keys' form): terms of different graphs equal up to
    // dummy labels and embedding pairs merge, terms that cancel across graphs are gone.
    let mut summed = BTreeMap::new();
    let mut terms_as_summed = Vec::new();
    for ((k, r), sum) in sums {
        let sum = sum.expand();
        let terms = match sum.as_view() {
            AtomView::Add(add) => add.get_nargs(),
            _ => usize::from(!sum.is_zero()),
        };
        terms_as_summed.push(json!({"k": k, "r": r, "terms": terms}));
        summed.insert((r, k), sum);
    }
    let keys = gammalooprs::uv::lorentz::canonical_keys_of(settings, model, &summed)?;
    // the union of the members' keys is kept, except a key whose sum is zero (named in the record)
    let keys_zero_in_sum = summed
        .keys()
        .filter(|key| !keys.contains_key(key))
        .copied()
        .collect();
    Ok(GroupSum {
        order,
        members,
        terms_as_summed,
        keys,
        keys_zero_in_sum,
        c12: group_c12(graphs),
        index_model: first.get(multiplet_guard::STAMP_FIELD).cloned(),
        direct,
        gammaloop_id: first["gammaloop_id"].clone(),
        legs: first["legs"].clone(),
        key_form: first["key_form"].clone(),
        external_space: first.get(feynkit_renorm::direct::EXTERNAL_SPACE_FIELD).cloned(),
    })
}

/// THE graph-local check of one key of one graph before any sum or contraction
/// ([`feynkit_renorm::member_check::check_graph_key`]), with the engine's own reading of a master constant
/// ([`gammalooprs::uv::admission::is_master_constant`]): a master constant that is no declared constant (Vakint's
/// constant heads included) is refused first. `value` is the key as the engine wrote it; `rule` is asked only when
/// the key holds a declared constant. Before the substitution, the model replacement of every carrier the key uses
/// passes the native check ([`feynkit_renorm::member_check::check_used_carriers`], with the real carriers), so a
/// foreign scalar that neither the engine's master list nor the check below reads is refused at the member, before
/// any sum.
///
/// # Errors
///
/// The refusal, naming the key (and the carrier, for a carrier's replacement).
pub fn graph_key_check(
    value: &Atom,
    rule: impl Fn() -> std::result::Result<feynkit_renorm::member_check::GraphRule, String>,
    (r, k): (u32, u32),
    carriers: &feynkit_renorm::member_check::ConstantCarriers,
) -> std::result::Result<(), String> {
    feynkit_renorm::member_check::check_used_carriers(value, (r, k), carriers)?;
    let substituted = carriers.substitute(value);
    let mut foreign: Option<String> = None;
    substituted.visitor(&mut |view| {
        if foreign.is_some() {
            return false;
        }
        if gammalooprs::uv::admission::is_master_constant(view)
            && !matches!(feynkit_renorm::constants::of_key_function(view), Ok(Some(_)))
        {
            foreign = Some(view.to_canonical_string());
        }
        true
    });
    if let Some(constant) = foreign {
        return Err(format!(
            "the graph's own key ({r}, {k}) before any sum: the master constant {constant} is no declared constant \
             (refused)"
        ));
    }
    feynkit_renorm::member_check::check_graph_key(
        &substituted,
        rule,
        (r, k),
        &feynkit_renorm::member_check::ConstantCarriers::default(),
    )
}

/// The rule of a member record read back (`AdmissionContext::replay_record`: the scheme of its key form, its
/// validated `loops`, the ghost number of its legs' class, a direct record's certificate cross-checked against it).
///
/// # Errors
///
/// The replay's refusal.
pub fn member_rule(record: &Value, model: &Model) -> std::result::Result<feynkit_renorm::member_check::GraphRule, String> {
    let ctx = gammalooprs::uv::admission::AdmissionContext::replay_record(record, model).map_err(|e| e.to_string())?;
    Ok(feynkit_renorm::member_check::GraphRule {
        scheme: ctx.scheme(),
        ghost: ctx.ghost(),
        loops: ctx.loops(),
    })
}

/// The direct form's admission, its stamp, its fields, the coordinate of a key and the join of a sum's stamps: ONE
/// admission, in `feynkit-renorm` ([`feynkit_renorm::direct_admission`]: the forest gate calls the same one), moved
/// there unchanged.
pub use feynkit_renorm::direct_admission::{
    admit_direct_member, join_direct_stamps, key_coordinate, C12NotComputed, DirectStamp, DIRECT_FIELDS,
};

/// Option C's six fields: their required types and the eight counts of `root_channels`, moved with the admission to
/// `feynkit-renorm` ([`admit_direct_member`] calls the check).
pub use feynkit_renorm::direct_admission::{check_option_c_fields, ROOT_CHANNEL_KEYS};

/// The sha256 of the model's four regularization symbols as the direct method resolves them
/// ([`gammalooprs::uv::lorentz::regularization_symbols`]): the text `dimension=<name>\nhat_dimension=<name>\n
/// epsilon=<name>\nevanescent_tag=<name>\n` of the four symbols' full names. Every direct record states it
/// (`regularization_sha256`); a join refuses two digests and a sum refuses a digest that is not its model's
/// (two models declaring other symbols never sum).
///
/// # Errors
///
/// `MissingRegularization`: the model has no `regularization` block or lacks one of the four declarations.
pub fn regularization_sha256(model: &Model) -> Result<String> {
    let [dimension, hat_dimension, epsilon, evanescent_tag] =
        gammalooprs::uv::lorentz::regularization_symbols(model).map_err(|error| eyre!("{error}"))?;
    let text = format!(
        "dimension={}\nhat_dimension={}\nepsilon={}\nevanescent_tag={}\n",
        dimension.get_name(),
        hat_dimension.get_name(),
        epsilon.get_name(),
        evanescent_tag.get_name()
    );
    Ok(feynkit_renorm::group_graphs::sha256_hex(text.as_bytes()))
}

/// The run's loop normalisation as a direct record states it: Vakint's `additional_normalization` and the per-loop
/// ratio `m/c` it gives ([`gammalooprs::uv::bmhv_order1::loop_ratio`], its canonical text), and Vakint's
/// `normalization`, the run's actual string (`FMFTandMATAD` writes the same two texts as `MSbar`). A sum weights its
/// members by `(-1)^(order - loops)`, which holds only for one normalisation: a join of two is refused
/// (`DirectLoopNormalisationMix`), and the join admits the one triple (`MSbar`, `-1`, `-1`) only
/// (`DirectNormalisationRefused`).
pub fn loop_normalisation(settings: &UVgenerationSettings) -> Value {
    json!({
        "normalization": settings.vakint.normalization,
        "additional_normalization": settings.vakint.additional_normalization,
        "loop_ratio": gammalooprs::uv::bmhv_order1::loop_ratio(&settings.vakint).to_canonical_string(),
    })
}

/// The direct form's stamp of a group: `None` for tagged members; else the join of the members' admitted stamps.
fn direct_stamp_of_group(graphs: &[&Value]) -> Result<Option<DirectStamp>> {
    let mut stamps = Vec::with_capacity(graphs.len());
    let mut tagged = 0usize;
    for record in graphs {
        match admit_direct_member(record, "key_form").map_err(|refusal| eyre!("no group record: {refusal}"))? {
            Some(stamp) => stamps.push(stamp),
            None => tagged += 1,
        }
    }
    if stamps.is_empty() {
        return Ok(None);
    }
    if tagged > 0 {
        return Err(eyre!("no group record: members of the tagged and of the direct form in one sum"));
    }
    join_direct_stamps(&stamps)
        .map(Some)
        .map_err(|refusal| eyre!("no group record: {refusal}"))
}

/// The three flagged-group counts of a direct run's certified constants (O(1) counters, never a reread of the records
/// file), incremented on each record the run writes (a direct run is never resumed). Per `ok` record of the direct
/// key form whose constant is `complete`, its `constant_flagged_groups`. ("Resolved" means the two-decider resolution
/// only: the engine's single reader never writes `flagged_all_resolved`.)
#[derive(Debug, Clone)]
struct DirectCounts(BTreeMap<&'static str, usize>);

impl Default for DirectCounts {
    fn default() -> Self {
        Self(BTreeMap::from([("no_flagged_group", 0), ("flagged_all_resolved", 0), ("unresolved", 0)]))
    }
}

impl DirectCounts {
    /// Count `record` (a record of any form; only a complete direct one counts). Refused by name
    /// (`InconsistentDirectCounts`): a record whose `status`, `constant` and `retained_constant_groups` disagree: an
    /// `ok` direct record without a `constant` or with a certificate outside the four, without its flagged status or
    /// retained list, or with a flagged status outside the three or one that disagrees with the retained list (as the
    /// admission, [`admit_direct_member`]); a record without a value, or of another form, that carries a certificate,
    /// a flagged status or retained groups.
    fn count(&mut self, record: &Value) -> Result<()> {
        let id = &record["id"];
        let refused = |what: String| eyre!("InconsistentDirectCounts: the record of graph {id} {what}");
        if record["status"] != "ok" || record["key_form"] != record_key_form(KeyForm::BMHV_DIRECT) {
            if let Some(field) = ["constant", "constant_flagged_groups", "retained_constant_groups"]
                .into_iter()
                .find(|field| record.get(*field).is_some())
            {
                return Err(refused(format!(
                    "(status {}, key form {}) carries {field}",
                    record["status"], record["key_form"]
                )));
            }
            return Ok(());
        }
        let constant = record["constant"]
            .as_str()
            .ok_or_else(|| refused("is an ok direct record without a constant".into()))?;
        if !["complete", "zero_convergent_root", "not_requested", "incomplete"].contains(&constant) {
            return Err(refused(format!("has the certificate {constant}")));
        }
        let status = record["constant_flagged_groups"]
            .as_str()
            .ok_or_else(|| refused("has no constant_flagged_groups".into()))?;
        let retained = record["retained_constant_groups"]
            .as_array()
            .ok_or_else(|| refused("has no array retained_constant_groups".into()))?;
        match (status, retained.is_empty()) {
            ("no_flagged_group", true) | ("flagged_all_resolved" | "unresolved", false) => {}
            _ => {
                return Err(refused(format!(
                    "has the constant_flagged_groups {status} with {} retained groups",
                    retained.len()
                )));
            }
        }
        if constant != "complete" {
            return Ok(());
        }
        let Some(count) = self.0.iter_mut().find(|(name, _)| **name == status).map(|(_, count)| count) else {
            return Err(refused(format!("has the constant_flagged_groups {status}")));
        };
        *count += 1;
        Ok(())
    }
}

/// The complete lines of a JSON-Lines file, ONE AT A TIME (no materialisation of the file): `f` is called with each
/// line's number and value; a last line without its newline (a write cut by a crash) is removed from the file, as
/// [`complete_lines`] does.
fn for_each_complete_line(path: &Path, mut f: impl FnMut(usize, Value) -> Result<()>) -> Result<()> {
    if !path.exists() {
        return Ok(());
    }
    let file = File::open(path).wrap_err_with(|| format!("could not read '{}'", path.display()))?;
    let mut reader = BufReader::new(file);
    let mut line = Vec::new();
    let (mut offset, mut number) = (0u64, 0usize);
    loop {
        line.clear();
        let read = reader.read_until(b'\n', &mut line)?;
        if read == 0 {
            return Ok(());
        }
        if line.last() != Some(&b'\n') {
            warn!("{}: removing a last line without its newline ({read} bytes)", path.display());
            OpenOptions::new().write(true).open(path)?.set_len(offset)?;
            return Ok(());
        }
        number += 1;
        offset += read as u64;
        let value: Value = serde_json::from_slice(&line[..line.len() - 1])
            .wrap_err_with(|| format!("{} line {number}: not a JSON object", path.display()))?;
        f(number, value)?;
    }
}

/// The complete lines of a JSON-Lines file; a last line without its newline (a write cut by a crash) is
/// removed from the file.
fn complete_lines(path: &Path) -> Result<Vec<Value>> {
    if !path.exists() {
        return Ok(Vec::new());
    }
    let mut text = fs::read_to_string(path)
        .wrap_err_with(|| format!("could not read '{}'", path.display()))?;
    if !text.is_empty() && !text.ends_with('\n') {
        let keep = text.rfind('\n').map_or(0, |end| end + 1);
        warn!(
            "{}: removing a last line without its newline ({} bytes)",
            path.display(),
            text.len() - keep
        );
        OpenOptions::new()
            .write(true)
            .open(path)?
            .set_len(keep as u64)?;
        text.truncate(keep);
    }
    BufReader::new(text.as_bytes())
        .lines()
        .enumerate()
        .map(|(number, line)| {
            let line = line?;
            serde_json::from_str(&line).wrap_err_with(|| {
                format!("{} line {}: not a JSON object", path.display(), number + 1)
            })
        })
        .collect()
}

/// The `--resume` reading's scheme, checked under the journal's lock before [`previous_run`] reads anything: a path
/// with a records file or a non-empty journal is resumed only when its journal's `begin` line declares a TAGGED run. A
/// journal without a readable `begin` line (a run killed before it, an old file without a journal) is refused
/// (`SchemeUndeclared`), a direct run's (never resumed) too (`SchemeContradiction`). A path with neither a records
/// file nor a journal line starts fresh (the journal was just created, 0 bytes, by this run).
fn resumed_scheme(records: &Path, journal: &Path) -> Result<()> {
    let journal_bytes = fs::metadata(journal).map(|metadata| metadata.len()).unwrap_or(0);
    if journal_bytes == 0 && fs::symlink_metadata(records).is_err() {
        return Ok(());
    }
    match direct_completion::records_scheme(records) {
        Ok(RecordsScheme::Tagged) => Ok(()),
        Ok(RecordsScheme::Direct) => Err(eyre!(
            "REFUSED SchemeContradiction: {}: the journal begins a {DIRECT_SCHEME} run, which is never resumed (this \
             run is tagged)",
            records.display()
        )),
        Err(refusal) => Err(eyre!("REFUSED {refusal}")),
    }
}

/// The records and attempts an earlier run left. A record written with other run fields (build, scheme, record
/// level, coupling mode) is refused: one file holds the records of one kind of run. Two fields that change a value stand in
/// a record only if they are set; a record that names one is refused by a run without it.
fn previous_run(
    records: &Path,
    journal: &Path,
    run: &serde_json::Map<String, Value>,
) -> Result<Previous> {
    let mut previous = Previous::default();
    for_each_complete_line(records, |_, line| {
        let id = line["id"]
            .as_str()
            .ok_or_else(|| eyre!("{}: a record without an id", records.display()))?;
        for (field, value) in run {
            if &line[field] != value {
                return Err(eyre!(
                    "{}: the record of '{id}' was written with {field} = {}, this run has {value}: \
                     write the records of this run to another file",
                    records.display(),
                    line[field]
                ));
            }
        }
        for field in [feynkit_renorm::direct::EXTERNAL_SPACE_FIELD, "barred_line_indices"] {
            if !run.contains_key(field) && !line[field].is_null() {
                return Err(eyre!(
                    "{}: the record of '{id}' was written with {field} = {}, this run has none: write the \
                     records of this run to another file",
                    records.display(),
                    line[field]
                ));
            }
        }
        previous.recorded.insert(id.to_owned());
        let status = line["status"].as_str().unwrap_or("without a status");
        if status == "ok" {
            previous.without_value.remove(id);
        } else {
            previous.without_value.insert(id.to_owned(), status.to_owned());
        }
        Ok(())
    })?;
    // the graph whose `started` line is the journal's last line so far (in flight when the journal stopped there)
    let mut in_flight: Option<String> = None;
    let mut discounted: BTreeMap<String, u32> = BTreeMap::new();
    for_each_complete_line(journal, |_, line| {
        let event = line["event"].as_str();
        let Some(id) = line["id"].as_str() else {
            in_flight = None;
            return Ok(());
        };
        match event {
            Some("started") => {
                *previous.started.entry(id.to_owned()).or_default() += 1;
                in_flight = Some(id.to_owned());
                return Ok(());
            }
            // A record was written: the starts before it are spent.
            Some("done") => {
                previous.started.remove(id);
                discounted.remove(id);
                previous.interrupted.remove(id);
            }
            // The start of the graph in flight ended from outside the engine (MAX_INTERRUPTIONS): not an attempt.
            Some("interrupted") if in_flight.as_deref() == Some(id) => {
                let n = discounted.entry(id.to_owned()).or_default();
                let i = previous.interrupted.entry(id.to_owned()).or_default();
                i.0 += 1;
                if let Some(s) = previous.started.get_mut(id) {
                    if *n < MAX_INTERRUPTIONS && *s > 0 {
                        *n += 1;
                        *s -= 1;
                        i.1 += 1;
                    }
                }
            }
            _ => {}
        }
        in_flight = None;
        Ok(())
    })?;
    Ok(previous)
}

/// Append one line and flush it to the disk.
fn append_line(file: &mut File, value: &Value) -> Result<()> {
    append_bound(file, value, None)
}

/// [`append_line`]; under the direct method the bytes written go into the run's binding of the file.
fn append_bound(file: &mut File, value: &Value, binding: Option<&mut Binding>) -> Result<()> {
    let mut line = serde_json::to_string(value)?;
    line.push('\n');
    file.seek(SeekFrom::End(0))?;
    file.write_all(line.as_bytes())?;
    file.sync_data()?;
    if let Some(binding) = binding {
        binding.update(line.as_bytes());
    }
    Ok(())
}

fn utc_now() -> String {
    chrono::Utc::now().to_rfc3339_opts(chrono::SecondsFormat::Millis, true)
}

/// Evaluate every graph through the forest (`evaluate`: [`evaluate_forest_with_depth`] in the command) and write one
/// record per graph. Under the direct method the run CREATES its records file, its journal and its group file
/// ([`create_direct_outputs`]; none may exist), keeps the digest of exactly the bytes it writes ([`Binding`]), writes
/// the group file from its own records, closes and syncs its outputs and appends `finished` with the binding as its
/// LAST write; a run that stops before appends `stopped` with `void: true` ([`write_void_line`]; the watchdog's for a
/// wall limit). Nothing is renamed, moved or removed.
///
/// The run ends at the first graph without a value: its record and its `done` line are written, then `stopped` with the
/// graph's id and the reason, and the result says how the graph ended (`None`: every graph has a value). A run that
/// continues a file with such a record (`--resume`) goes on with the graphs behind it; its `finished` line counts these
/// records, and the result is [`GraphEnd::Earlier`]. The caller ends the process ([`GraphEnd`]).
fn write_records<E>(
    path: &Path,
    options: &RecordOptions,
    model: &Model,
    graphs: &[&Graph],
    settings: &UVgenerationSettings,
    evaluate: E,
) -> Result<Option<GraphEnd>>
where
    E: Fn(
        &mut Graph,
        &Model,
        &UVgenerationSettings,
        &ForestRequest,
        u32,
    ) -> eyre::Result<ForestEvaluation>,
{
    let request = ForestRequest {
        records: match options.level {
            RecordLevelOption::None => RecordLevel::None,
            RecordLevelOption::Elements => RecordLevel::Elements,
            RecordLevelOption::Numerators => RecordLevel::ElementsAndNumerators,
        },
    };
    let mut ids = BTreeSet::new();
    for graph in graphs {
        if !ids.insert(graph.name.clone()) {
            return Err(eyre!(
                "two graphs of the integrand are named '{}': a record is identified by the graph name",
                graph.name
            ));
        }
    }
    // conventional scheme: couplings expanded after the forest's split must not hold a symbol of the split; under
    // BMHV the forest writes them in the input parameters before the split (and refuses a tagged one by name)
    if !options.symbolic_couplings && settings.lorentz_scheme.is_conventional() {
        refuse_split_symbols_in_couplings(model, graphs, settings)?;
    }
    let direct = settings.lorentz_scheme.direct_option().is_some();
    if !direct && !options.resume && fs::metadata(path).is_ok_and(|metadata| metadata.len() > 0) {
        return Err(eyre!(
            "the records file '{}' exists and is not empty: pass --resume to continue it",
            path.display()
        ));
    }
    if let Some(parent) = path
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty())
    {
        fs::create_dir_all(parent)?;
    }
    let journal_path = journal_path(path);
    // the model's index-model block: its fingerprint stamps every record of the run
    let index_model = multiplet_guard::index_model_fingerprint(model);
    let index_model = index_model.as_deref();
    let (mut records, mut journal, previous, mut bound) = if direct {
        // A direct run is never resumed and never reuses a path: its three outputs are created afresh, the
        // journal locked at its creation until the terminal line, nothing truncated.
        let outputs = create_direct_outputs(path, &journal_path, options.group.as_ref().map(|(group, _)| group.as_path()))?;
        let bound = DirectRun {
            binding: Binding::new(),
            group: outputs.group.map(|(file, resolved)| DirectGroup {
                file,
                resolved,
                order: options.group.as_ref().and_then(|(_, order)| *order),
                sha256: None,
            }),
            own: Vec::new(),
        };
        (outputs.records, outputs.journal, Previous::default(), Some(bound))
    } else {
        three_outputs(path, &journal_path, options.group.as_ref().map(|(group, _)| group.as_path()), &|what| {
            eyre!("OutputsNotDistinct: {what}")
        })?;
        let open = |path: &Path| {
            OpenOptions::new()
                .create(true)
                .append(true)
                .open(path)
                .wrap_err_with(|| format!("could not open '{}'", path.display()))
        };
        let journal = open(&journal_path)?;
        // One process per records file: the journal is locked for the whole run.
        lock_journal(&journal, &journal_path, path)?;
        let previous = if options.resume {
            resumed_scheme(path, &journal_path)?;
            previous_run(path, &journal_path, &run_fields(options, settings, model, index_model)?)?
        } else {
            journal.set_len(0)?;
            Previous::default()
        };
        (open(path)?, journal, previous, None)
    };
    let mut begin = json!({
        "event": "begin", "utc": utc_now(), "gammaloop_id": gammaloop_id(),
        "graphs": graphs.len(), "resume": options.resume && !direct,
    });
    if let Some(sha256) = index_model {
        begin["index_model"] = sha256.into();
    }
    // The direct run declares its scheme in its `begin` line, written before any record by the writer that holds the
    // journal's lock; every reader reads a file's scheme from that line only (`direct_completion::records_scheme`).
    // The tagged `begin` line is unchanged.
    if direct {
        begin[LORENTZ_SCHEME] = DIRECT_SCHEME.into();
    }
    append_line(&mut journal, &begin)?;
    let (mut ok, mut skipped) = (0usize, 0usize);
    // the direct run's three flagged-group counts: O(1), incremented on each record written
    let mut constants = DirectCounts::default();
    let total = graphs.len();
    // every graph, then (direct) the group file and the sync of the outputs: a failure or a panic in between makes a
    // direct run void (`stopped`), written below with the counts so far; a graph without a value ends the run
    let run = catch_unwind(AssertUnwindSafe(|| -> Result<Option<(GraphEnd, Value)>> {
        for (index, graph) in graphs.iter().enumerate() {
            let id = graph.name.clone();
            if previous.recorded.contains(&id) {
                append_line(
                    &mut journal,
                    &json!({"event": "skipped", "id": id, "index": index}),
                )?;
                skipped += 1;
                continue;
            }
            // the record's loops and C1's count are ONE count: a graph whose typed loop count differs from
            // its loop momentum basis STOPS the run here, before its evaluation, naming the graph and both counts (no
            // record line is written for it)
            gammalooprs::uv::admission::ValidatedLoops::of_graph(graph)
                .map_err(|differ| eyre!("graph '{id}': {differ}"))?;
            let loops = graph.loop_momentum_basis.loop_edges.len();
            let mut attempts = previous.started.get(&id).copied().unwrap_or(0);
            let mut error = match previous.interrupted.get(&id) {
                // the reason says how many starts were interrupted from outside the engine and how many of them were
                // not counted (MAX_INTERRUPTIONS); without an interruption the text is the one it always was
                Some((total, taken_back)) if *total > 0 => format!(
                    "no record after {attempts} attempts ({total} start(s) interrupted from outside the engine, \
                     {taken_back} of them not counted, at most {MAX_INTERRUPTIONS})"
                ),
                _ => format!("no record after {attempts} attempts"),
            };
            let mut evaluation = None;
            let mut refused_by = None;
            let mut panicked = false;
            let started = Instant::now();
            // one start in a process: a second one would read what the first one left in the stores
            if attempts < MAX_ATTEMPTS {
                attempts += 1;
                append_line(
                    &mut journal,
                    &json!({
                        "event": "started", "id": id, "index": index, "attempt": attempts, "utc": utc_now(),
                        GRAPH_FILE: graph.file_digest.sha256(),
                    }),
                )?;
                let watchdog = match options.wall_limit {
                    Some(limit) => Some(Watchdog::start(
                        limit,
                        records.try_clone()?,
                        journal.try_clone()?,
                        record_without_value(
                            &id,
                            loops,
                            "timed_out",
                            &[("wall_limit", Value::from(limit))],
                            &format!("no result after {limit} s (wall limit)"),
                            options,
                            settings,
                            model,
                            index_model,
                        )?,
                        {
                            let mut done = json!({
                                "event": "done", "id": id, "index": index, "status": "timed_out",
                                "attempts": attempts, "seconds": limit, "elements": null, "forest_nodes": null,
                                "forest_seconds": null,
                            });
                            if direct {
                                done["constant"] = Value::Null;
                                done["constant_flagged_groups"] = Value::Null;
                            }
                            done
                        },
                        id.clone(),
                        // the direct run's stop: the counts of the records written so far (an O(1) snapshot: the
                        // graph in flight has no record)
                        direct.then(|| DirectStop {
                            counts: json!(constants.0),
                        }),
                    )),
                    None => None,
                };
                let mut work = (*graph).clone();
                // for a model with an index-model block, the input label monomials and their decisions belong to
                // the attempt: under its wall limit, and a refusal of theirs is recorded at once
                let outcome =
                    catch_unwind(AssertUnwindSafe(|| -> Result<(ForestEvaluation, Option<LabelOutcome>)> {
                        let value = evaluate(&mut work, model, settings, &request, options.depth_margin)?;
                        let labels = match index_model {
                            Some(_) => Some(label_outcome(
                                graph,
                                model,
                                settings,
                                &value,
                                &evaluate,
                                options.depth_margin,
                            )?),
                            None => None,
                        };
                        Ok((value, labels))
                    }));
                if let Some(watchdog) = watchdog {
                    watchdog.finish();
                }
                match outcome {
                    Ok(Ok(value)) => evaluation = Some(value),
                    Ok(Err(report)) => {
                        error = format!("{report:#}");
                        // A refusal is the scheme's decision, not an accident: the record names it.
                        refused_by = refusal(&report);
                        match &refused_by {
                            Some(name) => warn!("graph '{id}': refused by {name}: {error}"),
                            None => warn!("graph '{id}': attempt {attempts} failed: {error}"),
                        }
                    }
                    Err(panic) => {
                        panicked = true;
                        error = format!(
                            "panic: {}",
                            panic
                                .downcast_ref::<String>()
                                .map(String::as_str)
                                .or_else(|| panic.downcast_ref::<&str>().copied())
                                .unwrap_or("(no message)")
                        );
                        warn!("graph '{id}': attempt {attempts} failed: {error}");
                    }
                }
            }
            let seconds = started.elapsed().as_secs_f64();
            let (record, end) = match (&evaluation, refused_by) {
                (Some((evaluation, labels)), _) => {
                    ok += 1;
                    let record = record_ok(
                        &id,
                        options,
                        settings,
                        model,
                        graph,
                        evaluation,
                        index_model,
                        labels.as_ref(),
                    )?;
                    (record, None)
                }
                (None, Some(name)) => {
                    let record = record_without_value(
                        &id,
                        loops,
                        "refused",
                        &[("refusal", Value::from(name))],
                        &error,
                        options,
                        settings,
                        model,
                        index_model,
                    )?;
                    (record, Some(GraphEnd::Refused))
                }
                (None, None) => {
                    let record = record_without_value(
                        &id,
                        loops,
                        "failed",
                        &[],
                        &error,
                        options,
                        settings,
                        model,
                        index_model,
                    )?;
                    let end = if panicked { GraphEnd::Panicked } else { GraphEnd::Failed };
                    (record, Some(end))
                }
            };
            append_bound(&mut records, &record, bound.as_mut().map(|bound| &mut bound.binding))?;
            constants.count(&record)?;
            if let Some(bound) = bound.as_mut().filter(|bound| bound.group.is_some()) {
                bound.own.push(record.clone());
            }
            let mut done = json!({
                "event": "done", "id": id, "index": index, "status": record["status"],
                "attempts": attempts, "seconds": seconds,
                "elements": evaluation.as_ref().map(|(evaluation, _)| evaluation.elements.len()),
                "forest_nodes": evaluation.as_ref().map(|(evaluation, _)| evaluation.stats.forest_nodes),
                "forest_seconds": evaluation.as_ref().map(|(evaluation, _)| evaluation.stats.wall_seconds),
            });
            if direct {
                // the record's certificate and flagged status, streamed with the run
                done["constant"] = record["constant"].clone();
                done["constant_flagged_groups"] = record["constant_flagged_groups"].clone();
            }
            // the cost of the label decisions (a record holds no time): the decorations evaluated alone and their
            // seconds
            if let Some((_, Some(labels))) = &evaluation {
                done["label_own_evaluations"] = labels.own_evaluations().into();
                done["label_seconds"] = labels.seconds().into();
            }
            append_line(&mut journal, &done)?;
            info!(
                "Graph '{}' ({}/{}): {} in {:.1} s",
                id,
                index + 1,
                total,
                record["status"].as_str().unwrap_or("?"),
                seconds
            );
            if let Some(end) = end {
                // a direct run binds the bytes of its records in the line that ends it
                if bound.is_some() {
                    records.sync_all()?;
                }
                return Ok(Some((end, record)));
            }
        }
        // The group file from the run's OWN records, then the outputs synced, before the `finished` line
        if let Some(bound) = bound.as_mut() {
            if let Some(group) = bound.group.as_mut() {
                let ids: Vec<String> = graphs.iter().map(|graph| graph.name.to_string()).collect();
                let document = group_document(std::mem::take(&mut bound.own), &ids, group.order, settings, model)?;
                let text = serde_json::to_string(&document)? + "\n";
                group.file.write_all(text.as_bytes())?;
                group.file.sync_all()?;
                let mut binding = Binding::new();
                binding.update(text.as_bytes());
                group.sha256 = Some(binding.sha256_hex());
            }
            records.sync_all()?;
        }
        Ok(None)
    }));
    let ended = match run {
        Ok(Ok(ended)) => ended,
        Ok(Err(error)) => {
            if bound.is_some() {
                write_void_line(&mut journal, "error", json!({"error": format!("{error:#}")}), &constants);
            }
            return Err(error);
        }
        Err(panic) => {
            if bound.is_some() {
                write_void_line(&mut journal, "panic", json!({}), &constants);
            }
            std::panic::resume_unwind(panic);
        }
    };
    if let Some((end, record)) = ended {
        let reason = end.reason();
        let id = record["id"].as_str().unwrap_or_default();
        if let Some(bound) = &bound {
            let mut graph = json!({"id": id, STATUS: record["status"], "error": record["error"]});
            if !record["refusal"].is_null() {
                graph["refusal"] = record["refusal"].clone();
            }
            graph[RECORDS_SHA256] = bound.binding.sha256_hex().into();
            graph[RECORDS_BYTES] = bound.binding.bytes().into();
            write_void_line(&mut journal, reason, graph, &constants);
            warn!(
                "graph '{id}': {reason}: the direct run is void (its journal ends with stopped; \
                 redo it on fresh paths); ending the process"
            );
        } else {
            let stopped = json!({
                "event": STOPPED_EVENT, "reason": reason, "id": id, "utc": utc_now(),
            });
            if let Err(failure) = append_line(&mut journal, &stopped) {
                warn!("graph '{id}': the run's stopped line could not be written: {failure:#}");
            }
            warn!(
                "graph '{id}': {reason}: its record is written; ending the process (continue with \
                 --resume)"
            );
        }
        return Ok(Some(end));
    }
    // no graph of this process was refused or failed: the first one would have ended it. What is counted are the records
    // that an earlier process left in the file (`--resume`; a direct run has none)
    let mut without_value = BTreeMap::<&str, usize>::new();
    for status in previous.without_value.values() {
        *without_value.entry(status).or_default() += 1;
    }
    let left = |status: &str| without_value.get(status).copied().unwrap_or(0);
    let mut finished = json!({
        "event": "finished", "utc": utc_now(), "ok": ok, "failed": left("failed"), "refused": left("refused"),
        "skipped": skipped,
    });
    for (status, records) in &without_value {
        finished[*status] = json!(records);
    }
    if direct {
        // the direct run's three counts of its certified constants: the counters incremented on this run's records (no
        // reread of the records file; a direct run is never resumed)
        let constants = &constants.0;
        finished["direct_constants"] = json!(constants);
        info!(
            "Direct constants of this run: {} without a flagged group, {} with flagged groups all resolved, {} \
             with an unresolved group",
            constants["no_flagged_group"],
            constants["flagged_all_resolved"],
            constants["unresolved"]
        );
    }
    if let Some(bound) = bound {
        // The binding of the bytes this run wrote, in its LAST write (the outputs are closed first)
        finished[RECORDS_SHA256] = bound.binding.sha256_hex().into();
        finished[RECORDS_BYTES] = bound.binding.bytes().into();
        if let Some(group) = bound.group {
            finished[GROUP_SHA256] = group.sha256.into();
            finished[GROUP_RECORD] = group.resolved.display().to_string().into();
        }
        drop(records);
    }
    append_line(&mut journal, &finished)?;
    info!("{} to {}", written_line(ok, left("failed"), left("refused"), skipped), path.display());
    if without_value.is_empty() {
        return Ok(None);
    }
    warn!(
        "{}: records without a value, left by an earlier process: {}",
        path.display(),
        without_value
            .iter()
            .map(|(status, records)| format!("{records} {status}"))
            .collect::<Vec<_>>()
            .join(", ")
    );
    Ok(Some(GraphEnd::Earlier))
}

/// The log line at the end of the evaluations, at the wall limit too, on the closed traces before the integration: how
/// many texts were asked and how many refusals there were, by name. No record shows such a refusal, the text goes on as it
/// was ([`early_traces`]); a warning of its own names the graph.
fn write_early_traces() {
    let (asked, refusals) = early_traces::seen();
    let mut names = BTreeMap::<&str, u64>::new();
    for ((_, name), times) in &refusals {
        *names.entry(name).or_default() += times;
    }
    let refused: u64 = names.values().sum();
    let names: String = names.iter().map(|(name, times)| format!(", {name} {times}")).collect();
    info!("Early closed traces: {asked} texts asked, {refused} refused{names}");
}

/// The log line at the end of a run in which every graph has a record. [`super::compare_records::run_check`] reads the two
/// numbers of graphs without a value in it.
fn written_line(ok: usize, failed: usize, refused: usize, skipped: usize) -> String {
    format!(
        "Wrote the records of {ok} graphs ({failed} failed, {refused} refused, {skipped} skipped as already recorded)"
    )
}

/// Lock the journal of a records file for the whole run (one process per records file).
fn lock_journal(journal: &File, journal_path: &Path, records: &Path) -> Result<()> {
    match journal.try_lock() {
        Ok(()) => Ok(()),
        Err(TryLockError::WouldBlock) => Err(eyre!(
            "'{}' is locked: another process writes the records of '{}' (one records file per process)",
            journal_path.display(),
            records.display()
        )),
        Err(TryLockError::Error(error)) => {
            Err(error).wrap_err_with(|| format!("could not lock '{}'", journal_path.display()))
        }
    }
}

/// A direct run's state beside its outputs: the binding of its records file, its group file, and its own
/// records (kept only when it writes a group file).
struct DirectRun {
    binding: Binding,
    group: Option<DirectGroup>,
    own: Vec<Value>,
}

/// A direct run's group file: created at the start, written after the last graph.
struct DirectGroup {
    file: File,
    /// Its path with its directory resolved (written into the `finished` line).
    resolved: PathBuf,
    order: Option<i64>,
    /// The sha256 of its bytes, once written.
    sha256: Option<String>,
}

/// The outputs a direct run creates ([`create_direct_outputs`]).
struct DirectOutputs {
    records: File,
    journal: File,
    /// The group file and its path with its directory resolved.
    group: Option<(File, PathBuf)>,
}

/// What is at a path, for a refusal.
fn form_of(metadata: &fs::Metadata) -> String {
    if metadata.file_type().is_symlink() {
        "a symbolic link".into()
    } else if metadata.is_dir() {
        "a directory".into()
    } else if metadata.len() == 0 {
        "an empty file".into()
    } else {
        format!("a file of {} bytes", metadata.len())
    }
}

/// The outputs of a run, each with its name, its path and its entry: the path with its directory resolved, so that an
/// alias of a directory names the same entry. `refuse` makes the error if two of them are one file, by the entry or, if
/// both exist, by the file behind it (a link): the one written last would take the place of the other. It also makes the
/// error for a link without a target, since only the opening makes the file behind it, and that can be another output.
fn three_outputs<'a>(
    records: &'a Path,
    journal: &'a Path,
    group: Option<&'a Path>,
    refuse: &dyn Fn(String) -> eyre::Report,
) -> Result<Vec<(&'static str, &'a Path, PathBuf)>> {
    let mut named: Vec<(&str, &Path, PathBuf)> = Vec::new();
    let outputs = [("records file", Some(records)), ("journal", Some(journal)), ("group file", group)];
    for (what, path) in outputs.into_iter().filter_map(|(what, path)| Some((what, path?))) {
        let name = path
            .file_name()
            .ok_or_else(|| refuse(format!("'{}' names no file", path.display())))?;
        let parent = path.parent().filter(|parent| !parent.as_os_str().is_empty()).unwrap_or(Path::new("."));
        let entry = fs::canonicalize(parent)
            .wrap_err_with(|| format!("could not resolve the directory of '{}'", path.display()))?
            .join(name);
        let link = fs::symlink_metadata(&entry).is_ok_and(|entry| entry.file_type().is_symlink());
        if link && fs::metadata(&entry).is_err() {
            return Err(refuse(format!("the {what} '{}' is a link without a target", path.display())));
        }
        let one_file = |other: &Path| {
            let file = |path: &Path| fs::metadata(path).ok().map(|file| (file.dev(), file.ino()));
            entry == other || file(&entry).is_some_and(|this| file(other) == Some(this))
        };
        if let Some((other, other_path, _)) = named.iter().find(|(_, _, other)| one_file(other)) {
            return Err(refuse(format!(
                "the {what} '{}' is the {other} '{}' (the three paths must be distinct)",
                path.display(),
                other_path.display()
            )));
        }
        named.push((what, path, entry));
    }
    Ok(named)
}

/// The three outputs of a direct run, each CREATED with `create_new`: the records file, its journal (created
/// first and locked until the run's terminal line) and the group file of `--group-record`. Refused by name
/// (`DirectRecordsExist`) before anything is written: two of the paths naming one entry ([`three_outputs`]), and a path
/// that exists in any form (a file, an empty file, a hard link, a symbolic link, dangling or not, a directory). Two runs
/// racing on one absent entry, through any alias of its directory: exactly one creates it, the other is refused.
fn create_direct_outputs(records: &Path, journal: &Path, group: Option<&Path>) -> Result<DirectOutputs> {
    let exists = |what: String| {
        eyre!(
            "DirectRecordsExist: {what}: a direct run creates its records file, its journal and its group file afresh \
             and never reuses a path (relaunch it on fresh paths)"
        )
    };
    let named = three_outputs(records, journal, group, &exists)?;
    for (what, path, entry) in &named {
        match fs::symlink_metadata(entry) {
            Ok(metadata) => {
                return Err(exists(format!("the {what} '{}' exists ({})", path.display(), form_of(&metadata))));
            }
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => {}
            Err(error) => return Err(error).wrap_err_with(|| format!("could not inspect '{}'", path.display())),
        }
    }
    let create = |index: usize| -> Result<File> {
        let (what, path, entry) = &named[index];
        OpenOptions::new().append(true).create_new(true).open(entry).map_err(|error| {
            if error.kind() == std::io::ErrorKind::AlreadyExists {
                exists(format!("the {what} '{}' was created by another process", path.display()))
            } else {
                eyre!("could not create '{}': {error}", path.display())
            }
        })
    };
    let journal_file = create(1)?;
    lock_journal(&journal_file, journal, records)?;
    let records_file = create(0)?;
    let group_file = match group {
        Some(_) => Some((create(2)?, named[2].2.clone())),
        None => None,
    };
    Ok(DirectOutputs {
        records: records_file,
        journal: journal_file,
        group: group_file,
    })
}

/// The terminal line of a void direct run that the process survived: `stopped` with `void: true`, the reason, the three
/// flagged-group counts of the records written so far, and what `more` says: the error, or, if a graph without a value
/// ended the run, its id, status and reason and the binding of the records file ([`direct_completion::verify_direct_stop`]).
/// Nothing is renamed, moved or removed; the files stay as the void attempt's diagnostic. A failed write is logged (the
/// run is void either way: no `finished` line).
fn write_void_line(
    journal: &mut File,
    reason: &str,
    more: Value,
    counts: &DirectCounts,
) {
    let mut stopped = json!({
        "event": STOPPED_EVENT, "reason": reason, "void": true, "direct_constants": counts.0, "utc": utc_now(),
    });
    for (field, value) in more.as_object().into_iter().flatten() {
        stopped[field] = value.clone();
    }
    if let Err(failure) = append_line(journal, &stopped) {
        warn!("the void direct run's stopped line could not be written: {failure:#}");
    }
}

/// The claims of one evaluation under `--wall-limit`.
const RUNNING: u8 = 0;
const FINISHED: u8 = 1;
const TIMED_OUT: u8 = 2;

/// What the watchdog of a DIRECT run adds when it stops the run: the three flagged-group counts of the records
/// written before the graph in flight (an O(1) snapshot), written into the `stopped` line with `void: true`. Nothing
/// is renamed, moved or removed.
struct DirectStop {
    counts: Value,
}

/// The watchdog's writes when it stops a DIRECT run: the timed-out record, the graph's `done` line and the
/// `stopped` line (`void: true`, the counts), EACH attempted whatever happened to the one before (a failed write is
/// logged and does not suppress the next), the `stopped` line last. Returns the failures.
fn write_direct_stop(
    records: &mut File,
    journal: &mut File,
    record: &Value,
    done: &Value,
    stopped: &mut Value,
    stop: &DirectStop,
) -> Vec<String> {
    stopped["void"] = true.into();
    stopped["direct_constants"] = stop.counts.clone();
    [
        ("the timed-out record", append_line(records, record)),
        ("the done line", append_line(journal, done)),
        ("the stopped line", append_line(journal, stopped)),
    ]
    .into_iter()
    .filter_map(|(what, written)| written.err().map(|error| format!("{what}: {error:#}")))
    .collect()
}

/// Ends the process when one evaluation outlives the wall limit, after writing the graph's `timed_out` record,
/// its journal `done` line and a `stopped` line (for a direct run, [`write_direct_stop`]: each write independent, the
/// counts in the `stopped` line). The evaluation and the watchdog claim the graph through one atomic: whoever claims
/// first writes; an evaluation that returns after the watchdog's claim writes nothing.
struct Watchdog {
    claim: Arc<AtomicU8>,
    stop: mpsc::Sender<()>,
    thread: thread::JoinHandle<()>,
}

impl Watchdog {
    fn start(
        limit: f64,
        mut records: File,
        mut journal: File,
        record: Value,
        done: Value,
        id: String,
        direct: Option<DirectStop>,
    ) -> Self {
        let claim = Arc::new(AtomicU8::new(RUNNING));
        let (stop, wait) = mpsc::channel::<()>();
        let thread = {
            let claim = claim.clone();
            thread::spawn(move || {
                if matches!(
                    wait.recv_timeout(Duration::from_secs_f64(limit)),
                    Err(mpsc::RecvTimeoutError::Timeout)
                ) && claim
                    .compare_exchange(RUNNING, TIMED_OUT, Ordering::SeqCst, Ordering::SeqCst)
                    .is_ok()
                {
                    let mut stopped = json!({
                        "event": "stopped", "reason": "wall limit", "id": id, "wall_limit": limit,
                        "utc": utc_now(),
                    });
                    match &direct {
                        Some(stop) => {
                            let failures =
                                write_direct_stop(&mut records, &mut journal, &record, &done, &mut stopped, stop);
                            for failure in &failures {
                                warn!("graph '{id}': timed out; {failure}");
                            }
                            warn!(
                                "graph '{id}': no result after the wall limit of {limit} s: the direct run is void \
                                 (its journal ends with stopped; redo it on fresh paths); ending the process"
                            );
                        }
                        None => {
                            let written = append_line(&mut records, &record)
                                .and_then(|()| append_line(&mut journal, &done))
                                .and_then(|()| append_line(&mut journal, &stopped));
                            match written {
                                Ok(()) => warn!(
                                    "graph '{id}': no result after the wall limit of {limit} s: recorded \
                                     timed_out; ending the process (continue with --resume)"
                                ),
                                Err(error) => {
                                    warn!("graph '{id}': timed out; the record failed: {error:#}")
                                }
                            }
                        }
                    }
                    write_early_traces();
                    std::process::exit(TIMED_OUT_EXIT);
                }
            })
        };
        Self {
            claim,
            stop,
            thread,
        }
    }

    /// The evaluation has returned: claim the graph, or, if the watchdog has claimed it, wait for the process to
    /// end.
    fn finish(self) {
        if self
            .claim
            .compare_exchange(RUNNING, FINISHED, Ordering::SeqCst, Ordering::SeqCst)
            .is_err()
        {
            loop {
                thread::park();
            }
        }
        let _ = self.stop.send(());
        let _ = self.thread.join();
    }
}

/// The symbols that must not reach a key through the expansion of the couplings, which happens after the
/// forest has split its value into the keys `(r, k)`: GammaLoop's regulator and the model's, and under BMHV the
/// evanescent tag (from the scheme's settings, else from the model's `regularization` block, as the scheme reads
/// them).
fn split_symbols(model: &Model, settings: &UVgenerationSettings) -> Result<Vec<Symbol>> {
    let parse_symbol = |field: &str, name: &str| -> Result<Symbol> {
        match Atom::parse(name, "UFO", Default::default())
            .map_err(|error| eyre!("symbols.{field} = '{name}': {error}"))?
            .as_view()
        {
            AtomView::Var(variable) => Ok(variable.get_symbol()),
            _ => Err(eyre!("symbols.{field} = '{name}' is not a single symbol")),
        }
    };
    let regularization = model.regularization();
    let mut symbols = vec![GS.dim_epsilon];
    symbols.extend(regularization.map(|regularization| regularization.epsilon));
    if let Some(bmhv) = settings.lorentz_scheme.bmhv_settings() {
        match &bmhv.symbols {
            Some(names) => {
                symbols.push(parse_symbol("evanescent_tag", &names.evanescent_tag)?);
                symbols.push(parse_symbol("epsilon", &names.epsilon)?);
            }
            None => symbols.extend(regularization.and_then(|r| r.evanescent_tag)),
        }
    }
    let mut distinct = Vec::new();
    for symbol in symbols {
        if !distinct.contains(&symbol) {
            distinct.push(symbol);
        }
    }
    Ok(distinct)
}

/// Without `--symbolic-couplings` the couplings (with the model's parameter rules) are expanded after the forest
/// has split its value into the keys `(r, k)`: a coupling whose expansion holds the evanescent tag or the
/// regulator would put a tagged or `epsilon`-dependent quantity into a key labelled with another `r` or `k`.
/// Such a run is refused before any graph is evaluated (nothing is written).
fn refuse_split_symbols_in_couplings(
    model: &Model,
    graphs: &[&Graph],
    settings: &UVgenerationSettings,
) -> Result<()> {
    let symbols = split_symbols(model, settings)?;
    for graph in graphs {
        for (_, _, vertex) in graph.underlying.iter_nodes() {
            let numerator = &vertex.num.value;
            let expanded =
                model.apply_parameter_replacement_rules(&model.expand_couplings(numerator));
            if let Some(symbol) = symbols.iter().find(|symbol| {
                expanded.contains_symbol(**symbol) && !numerator.contains_symbol(**symbol)
            }) {
                return Err(eyre!(
                    "the couplings of vertex '{}' of graph '{}' hold '{}' once expanded: without \
                     --symbolic-couplings they would be expanded after the forest's split into the keys (r, k), \
                     inside a key of the wrong order; pass --symbolic-couplings and substitute the couplings' \
                     values in the keys afterwards",
                    vertex.name.value,
                    graph.name,
                    symbol.get_name()
                ));
            }
        }
    }
    Ok(())
}

/// The same value with its contracted dummy indices renamed canonically.
///
/// GammaLoop's dummy labels (`gammalooprs::dummy(N)`) and Spenso's (`spenso::d_N`) are numbered by
/// process-wide counters, so one term can carry other numbers in another run. Every term of the expanded value
/// gets the numbers `0, 1, ...` of each kind, in the order that gives the smallest canonical text: all orders
/// are tried when there are at most 720 of them per term, else the order of first appearance in the term's
/// canonical text, repeated until it no longer changes. A value without dummy labels is returned unchanged.
/// Within one term every label of either kind is a summed index, so the renaming leaves the value unchanged.
///
/// ```
/// use gammaloop_api::commands::renormalize::canonical_dummies;
/// use gammalooprs::utils::GS;
/// use symbolica::{atom::{Atom, AtomCore}, function, parse, symbol};
///
/// gammalooprs::initialisation::test_initialise().unwrap();
/// let (f, g) = (symbol!("example::f"), symbol!("example::g"));
/// let term = |a: i64, b: i64| {
///     let (a, b) = (function!(GS.dummyaind, a), function!(GS.dummyaind, b));
///     function!(f, &a, &b) * function!(g, &b, &a)
/// };
/// assert_eq!(
///     canonical_dummies(&term(7, 3)).to_canonical_string(),
///     canonical_dummies(&term(12, 40)).to_canonical_string()
/// );
/// let plain = parse!("x + y");
/// assert_eq!(canonical_dummies(&plain), plain);
/// ```
pub fn canonical_dummies(value: &Atom) -> Atom {
    if dummy_labels(value.as_view()).iter().all(Vec::is_empty) {
        return value.clone();
    }
    let expanded = value.expand();
    let mut result = Atom::Zero;
    match expanded.as_view() {
        AtomView::Add(sum) => {
            for term in sum.iter() {
                result = &result + &canonical_term(term);
            }
        }
        term => result = canonical_term(term),
    }
    result
}

/// The distinct dummy labels of `value` in the order of first visit: GammaLoop's, then Spenso's.
fn dummy_labels(value: AtomView<'_>) -> [Vec<Atom>; 2] {
    let mut labels: [Vec<Atom>; 2] = [Vec::new(), Vec::new()];
    value.visitor(&mut |part| {
        let kind = match part {
            AtomView::Fun(function) if function.get_symbol() == GS.dummyaind => 0,
            AtomView::Var(variable) if variable.get_symbol().has_tag(DUMMY_INDEX_TAG) => 1,
            _ => return true,
        };
        let label = part.to_owned();
        if !labels[kind].contains(&label) {
            labels[kind].push(label);
        }
        false
    });
    labels
}

/// The label number `n` of a kind of [`dummy_labels`].
fn dummy_label(kind: usize, n: usize) -> Atom {
    if kind == 0 {
        function!(GS.dummyaind, n as i64)
    } else {
        Atom::from(AbstractIndex::Dummy(n))
    }
}

/// Every order of `0..n`.
fn orders(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    let mut all = Vec::new();
    for order in orders(n - 1) {
        for position in 0..=order.len() {
            let mut longer = order.clone();
            longer.insert(position, n - 1);
            all.push(longer);
        }
    }
    all
}

/// One term with canonical dummy labels (see [`canonical_dummies`]).
fn canonical_term(term: AtomView<'_>) -> Atom {
    let labels = dummy_labels(term);
    if labels.iter().all(Vec::is_empty) {
        return term.to_owned();
    }
    // First every label to a fresh placeholder, so that no new label meets an old one.
    let placeholder = symbol!("gammaloop_api::dummy_placeholder");
    let mut held = term.to_owned();
    let mut placeholders: [Vec<Atom>; 2] = [Vec::new(), Vec::new()];
    for (kind, kind_labels) in labels.iter().enumerate() {
        for label in kind_labels {
            let hold = function!(placeholder, kind as i64, placeholders[kind].len() as i64);
            held = held.replace(label.clone()).with(hold.clone());
            placeholders[kind].push(hold);
        }
    }
    let relabel = |numbers: &[Vec<usize>; 2]| -> Atom {
        let mut relabelled = held.clone();
        for kind in 0..2 {
            for (hold, n) in placeholders[kind].iter().zip(&numbers[kind]) {
                relabelled = relabelled.replace(hold.clone()).with(dummy_label(kind, *n));
            }
        }
        relabelled
    };
    let factorial = |n: usize| (1..=n).product::<usize>();
    if factorial(labels[0].len()) * factorial(labels[1].len()) <= 720 {
        let mut best: Option<(String, Atom)> = None;
        for first in orders(labels[0].len()) {
            for second in orders(labels[1].len()) {
                let candidate = relabel(&[first.clone(), second]);
                let text = candidate.to_canonical_string();
                if best.as_ref().is_none_or(|(smallest, _)| text < *smallest) {
                    best = Some((text, candidate));
                }
            }
        }
        return best.expect("at least one order").1;
    }
    // Many labels: number them in the order of their first appearance in the canonical text, until stable.
    let mut numbers: [Vec<usize>; 2] = [
        (0..labels[0].len()).collect(),
        (0..labels[1].len()).collect(),
    ];
    let mut current = relabel(&numbers);
    for _ in 0..4 {
        let text = current.to_canonical_string();
        let mut next = numbers.clone();
        for kind in 0..2 {
            let mut by_position: Vec<(usize, usize)> = (0..numbers[kind].len())
                .map(|i| {
                    let printed = dummy_label(kind, numbers[kind][i]).to_canonical_string();
                    (text.find(&printed).unwrap_or(usize::MAX), i)
                })
                .collect();
            by_position.sort();
            for (rank, (_, i)) in by_position.into_iter().enumerate() {
                next[kind][i] = rank;
            }
        }
        if next == numbers {
            break;
        }
        numbers = next;
        current = relabel(&numbers);
    }
    current
}

fn scheme_name(settings: &UVgenerationSettings) -> &'static str {
    match &settings.lorentz_scheme {
        UvLorentzScheme::Conventional {} => "conventional",
        UvLorentzScheme::Bmhv(_) => "bmhv",
        UvLorentzScheme::BmhvDirect(_) => "bmhv_direct",
    }
}

/// Option C's fields of a direct record: the fallbacks, the counts by channel at the root's pairs, the
/// largest scalar orders requested and the largest master order with its depth.
fn insert_option_c_fields(
    record: &mut serde_json::Map<String, Value>,
    c: &gammalooprs::uv::evaluation::OptionCReadout,
) {
    let order = |o: Option<i64>| o.map_or(Value::Null, Value::from);
    record.insert("fallbacks".into(), c.fallbacks.into());
    record.insert(
        "root_channels".into(),
        serde_json::json!({
            "certified": c.root.certified,
            "pole": c.root.pole,
            "constant": c.root.constant,
            "zero_constant": c.root.zero_constant,
            "fallbacks": c.root.fallbacks,
            "margin": c.root.margin,
            "empty": c.root.empty,
            "mixed": c.root.mixed,
        }),
    );
    record.insert("scalar_order_max".into(), order(c.scalar_order_max));
    record.insert("root_scalar_order_max".into(), order(c.root_scalar_order_max));
    let (master, depth) = c.master_order_max.unzip();
    record.insert("master_order_max".into(), order(master));
    record.insert("master_depth_max".into(), order(depth));
}

/// The fields every record has: with the graph's loop count `loops`, on which the loop normalisation of its
/// keys depends. A record holds no time and no attempt count (both are in the journal), so a resumed run
/// writes the bytes of an uninterrupted one.
fn record_head(
    id: &str,
    status: &str,
    loops: usize,
    options: &RecordOptions,
    settings: &UVgenerationSettings,
    model: &Model,
    index_model: Option<&str>,
) -> Result<serde_json::Map<String, Value>> {
    let mut record = serde_json::Map::new();
    record.insert("schema".into(), RECORD_SCHEMA.into());
    record.insert("id".into(), id.into());
    record.insert("status".into(), status.into());
    record.insert("loops".into(), loops.into());
    record.extend(run_fields(options, settings, model, index_model)?);
    Ok(record)
}

/// The fields of a record that describe the run: the build, the scheme, the record level, the coupling mode, the depth
/// margin, and under BMHV the routing rule and the split guard's limit used (`null` under the conventional scheme). For
/// a model with an index-model block, the STAMP (`index_model`: the block's fingerprint and the state `raw`): every
/// line of such a run carries it, and a resumed run refuses a records file of another model (or of none); a model
/// without the block adds nothing.
fn run_fields(
    options: &RecordOptions,
    settings: &UVgenerationSettings,
    model: &Model,
    index_model: Option<&str>,
) -> Result<serde_json::Map<String, Value>> {
    let mut record = serde_json::Map::new();
    if let Some(sha256) = index_model {
        record.insert(
            multiplet_guard::STAMP_FIELD.into(),
            multiplet_guard::stamp(sha256, multiplet_guard::STATE_RAW),
        );
    }
    record.insert("gammaloop_id".into(), gammaloop_id().into());
    record.insert("lorentz_scheme".into(), scheme_name(settings).into());
    record.insert(
        "record_level".into(),
        serde_json::to_value(options.level).unwrap_or(Value::Null),
    );
    // how the record writes couplings: conventional, the flag as given; BMHV, always in the model's input
    // parameters (written by the forest before the forest; `--symbolic-couplings` is refused there)
    if settings.lorentz_scheme.is_conventional() {
        record.insert(
            "symbolic_couplings".into(),
            options.symbolic_couplings.into(),
        );
    } else {
        record.insert("couplings".into(), "input_parameters".into());
    }
    record.insert("depth_margin".into(), options.depth_margin.into());
    let (rule, limit) = match settings.lorentz_scheme.bmhv_settings() {
        Some(scheme) => (
            Value::from(scheme.loop_momentum_rule),
            Value::from(scheme.max_split_gammas),
        ),
        None => (Value::Null, Value::Null),
    };
    record.insert("loop_momentum_rule".into(), rule);
    record.insert("max_split_gammas".into(), limit);
    // the space is written only when it is not the default (every default record unchanged; absent = d_dimensional)
    if let Some(scheme) = settings.lorentz_scheme.bmhv_settings() {
        if !scheme.external_space.is_default() {
            record.insert(
                feynkit_renorm::direct::EXTERNAL_SPACE_FIELD.into(),
                scheme.external_space.name().into(),
            );
        }
    }
    if let Some(BmhvSchemeSettings {
        separate_term_calls_above_bytes: Some(bytes),
        ..
    }) = settings.lorentz_scheme.bmhv_settings()
    {
        record.insert("separate_term_calls_above_bytes".into(), (*bytes).into());
    }
    if let Some(BmhvSchemeSettings {
        alias_loop_coefficients: true,
        ..
    }) = settings.lorentz_scheme.bmhv_settings()
    {
        record.insert("alias_loop_coefficients".into(), true.into());
    }
    if let Some(BmhvSchemeSettings {
        barred_line_indices: true,
        ..
    }) = settings.lorentz_scheme.bmhv_settings()
    {
        record.insert("barred_line_indices".into(), true.into());
    }
    if let Some(scheme) = settings.lorentz_scheme.bmhv_settings() {
        record.insert(
            "open_slot_threshold".into(),
            scheme.open_slot_threshold.into(),
        );
    }
    // the direct method's sub-option, in every line of its run (absent under every other setting)
    if let Some(option) = settings.lorentz_scheme.direct_option() {
        record.insert("direct_option".into(), option.label().into());
        // the settings that decide the colour (which vertices are sources), in the run's identity
        if let Some(scheme) = settings.lorentz_scheme.bmhv_settings() {
            record.insert(
                "insertion_roles".into(),
                scheme.insertion_roles.iter().cloned().collect::<Vec<_>>().into(),
            );
        }
        // the symbols are the model's: no override (`null`; one is refused before the run), and the digest of the
        // model's four regularization symbols; the run's loop normalisation
        record.insert("symbols".into(), Value::Null);
        record.insert("regularization_sha256".into(), regularization_sha256(model)?.into());
        record.insert("loop_normalisation".into(), loop_normalisation(settings));
    }
    Ok(record)
}

/// The check flags of the graph's pole keys.
/// The witness C12 of a graph as a record writes it: whether it was computed (the forest's elements evaluated),
/// (i) on the whole graph (`pass`, `fail`, or `not_applicable` for a ghost-one graph), (ii) on its ordinary proper
/// children (`pass`, `fail`, or `vacuous` when there is none), the number of ordinary children examined, every
/// failure (`check`, `support`, and the key `{r, k}` at fault when one is named), the two support lists, `clean`.
/// Whether (i) or (ii) fails is the witness's answer per case ([`C12Witness::fails`]), never read off a check's name.
///
/// [`C12Witness::fails`]: gammalooprs::uv::records::C12Witness::fails
pub fn c12_json(witness: &gammalooprs::uv::records::C12Witness) -> Value {
    if !witness.computed {
        return json!({"computed": false, "reason": "no forest elements evaluated (record level none)"});
    }
    let i = if !witness.graph_ordinary {
        "not_applicable"
    } else if witness.fails(C12Case::WholeGraph) {
        "fail"
    } else {
        "pass"
    };
    let ii = if witness.fails(C12Case::ProperChild) {
        "fail"
    } else if witness.is_vacuous() {
        "vacuous"
    } else {
        "pass"
    };
    json!({
        "computed": true,
        "i": i,
        "ii": ii,
        "vacuous": witness.is_vacuous(),
        "ordinary_children_examined": witness.ordinary_children_examined,
        "failures": witness.failures.iter().map(|f| {
            let mut failure = json!({"check": f.check.name(), "support": f.support});
            if let Some((r, k)) = f.key {
                failure["key"] = json!({"r": r, "k": k});
            }
            failure
        }).collect::<Vec<_>>(),
        "tagged_ordinary": witness.tagged_ordinary,
        "hatted_ordinary_children": witness.hatted_ordinary_children,
        "clean": witness.is_clean(),
    })
}

/// The witness C12 of a group (`c12` of the group record): the members' witnesses summed. `graphs`: the members;
/// `with_witness`: those whose record carries a computed witness; `ordinary_children_examined`: summed; `vacuous`:
/// members whose (ii) examined no child; `failing`: the ids of members with a failure; `clean`: every member has a
/// computed witness and none fails. `None` when no member carries a witness field (records of another scheme). When
/// EVERY member states one typed reason why its witness was not computed (`not_computed`, [`C12NotComputed`]: a
/// direct sum), the summary states it too; a tagged sum is unchanged.
pub(crate) fn group_c12(graphs: &[&Value]) -> Option<Value> {
    if graphs.iter().all(|record| record.get("c12").is_none()) {
        return None;
    }
    let mut with_witness = 0usize;
    let mut examined = 0u64;
    let mut vacuous = 0usize;
    let mut failing = Vec::new();
    for record in graphs {
        let witness = &record["c12"];
        if witness["computed"] != Value::Bool(true) {
            continue;
        }
        with_witness += 1;
        examined += witness["ordinary_children_examined"].as_u64().unwrap_or(0);
        if witness["vacuous"] == Value::Bool(true) {
            vacuous += 1;
        }
        if witness["clean"] != Value::Bool(true) {
            failing.push(record["id"].clone());
        }
    }
    let mut summary = json!({
        "graphs": graphs.len(),
        "with_witness": with_witness,
        "ordinary_children_examined": examined,
        "vacuous": vacuous,
        "failing": failing,
        "clean": with_witness == graphs.len() && failing.is_empty(),
    });
    // a typed reason is read from a witness that was NOT computed only (a direct sum's, the only records that
    // state one)
    let reason_of = |record: &&Value| {
        (record["c12"]["computed"] == Value::Bool(false))
            .then(|| record["c12"]["not_computed"].as_str().and_then(C12NotComputed::from_label))
            .flatten()
    };
    let shared = graphs.first().and_then(reason_of);
    if let Some(reason) = shared.filter(|reason| graphs.iter().all(|record| reason_of(record) == Some(*reason))) {
        summary["not_computed"] = reason.label().into();
    }
    Some(summary)
}

/// The retained groups of a direct constant: graph, coordinate, factor, terms, the reader's outcome.
fn retained_json(id: &str, retained: &[gammalooprs::uv::exact_zero::RetainedGroup]) -> Value {
    retained
        .iter()
        .map(|group| {
            json!({
                "graph": id, "r": group.key.0, "k": group.key.1, "mass_state": group.mass_state.as_str(),
                "factor": group.factor, "terms": group.terms, "reader_outcome": group.reader_outcome,
            })
        })
        .collect::<Vec<_>>()
        .into()
}

fn checks_json(checks: &ForestChecks) -> Value {
    json!({
        "auxiliary_mass": checks.auxiliary_mass,
        "logarithm": checks.logarithm,
        "master_constant": checks.master_constant,
        "float": checks.float,
    })
}

/// The record of a graph without a value: `status` `refused` (with `refusal`, the named error of the scheme),
/// `failed` or `timed_out` (with `wall_limit`); `error` is the error chain or what happened.
#[allow(clippy::too_many_arguments)]
fn record_without_value(
    id: &str,
    loops: usize,
    status: &str,
    fields: &[(&str, Value)],
    error: &str,
    options: &RecordOptions,
    settings: &UVgenerationSettings,
    model: &Model,
    index_model: Option<&str>,
) -> Result<Value> {
    let mut record = record_head(id, status, loops, options, settings, model, index_model)?;
    for (field, value) in fields {
        record.insert((*field).into(), value.clone());
    }
    record.insert("error".into(), error.into());
    Ok(Value::Object(record))
}

/// What a record of a model with an index-model block adds to an `ok` record (3.3 of the multiplet design): the
/// graph's input labels ([`multiplet_guard::input_label_monomials`]), the label monomials of its keys, and the
/// positive decision `all_keys_zero` per input monomial ([`multiplet_guard::decide_input_monomials`]).
struct LabelOutcome {
    input: InputLabels,
    present: BTreeSet<Monomial>,
    decisions: Vec<MonomialDecision>,
}

impl LabelOutcome {
    /// The number of decorations evaluated alone.
    fn own_evaluations(&self) -> usize {
        self.decisions
            .iter()
            .filter(|decision| decision.decided_by == multiplet_guard::DecidedBy::OwnEvaluation)
            .count()
    }

    /// The wall time of the decorations evaluated alone.
    fn seconds(&self) -> f64 {
        self.decisions.iter().map(|decision| decision.seconds).sum()
    }
}

/// The labels of `graph` (as the run receives it) and their decisions on `evaluation`'s keys: a decoration absent
/// from every key is evaluated alone by `evaluate` (the run's own evaluation, without element records); the
/// external momentum the record names as eliminated must not stand in a key. Every refusal is named
/// ([`multiplet_guard::LabelError`]).
fn label_outcome<E>(
    graph: &Graph,
    model: &Model,
    settings: &UVgenerationSettings,
    evaluation: &ForestEvaluation,
    evaluate: &E,
    depth_margin: u32,
) -> Result<LabelOutcome>
where
    E: Fn(
        &mut Graph,
        &Model,
        &UVgenerationSettings,
        &ForestRequest,
        u32,
    ) -> eyre::Result<ForestEvaluation>,
{
    let input = multiplet_guard::input_label_monomials(graph, model)?;
    let present = multiplet_guard::key_monomials(&evaluation.keys)?
        .into_keys()
        .collect();
    let decisions = multiplet_guard::decide_input_monomials(
        &graph.name,
        &input,
        &evaluation.keys,
        |monomial| {
            let mut alone = multiplet_guard::decoration_alone(graph, monomial);
            Ok(evaluate(
                &mut alone,
                model,
                settings,
                &ForestRequest::default(),
                depth_margin,
            )?
            .keys)
        },
    )?;
    if let Some(momentum) = evaluation.momentum_eliminated {
        multiplet_guard::check_eliminated_momentum(&evaluation.keys, momentum)?;
    }
    Ok(LabelOutcome {
        input,
        present,
        decisions,
    })
}

/// The record of an evaluated graph. For a model with an index-model block (`index_model`: its fingerprint) the
/// record is stamped `raw` and carries the fields of 3.3 of the multiplet design (`labels`, the uncovered report, the
/// eliminated momentum) and one more sentence in `key_meaning`; a record of a model without the block is written
/// as before.
#[allow(clippy::too_many_arguments)]
fn record_ok(
    id: &str,
    options: &RecordOptions,
    settings: &UVgenerationSettings,
    model: &Model,
    graph: &Graph,
    evaluation: &ForestEvaluation,
    index_model: Option<&str>,
    labels: Option<&LabelOutcome>,
) -> Result<Value> {
    // Contracted dummy labels are renamed canonically, so that the text of a record does not depend on the
    // process-wide counters that numbered them; keys in a canonical form of the forest (`key_form`) are written as the
    // forest returns them, and only the numerators (never canonical) are renamed.
    // under BMHV the couplings are already written in the input parameters by the forest (a coupling with a
    // Laurent block stays its symbol there): nothing is expanded again
    let coupled = |atom: &Atom| -> Atom {
        if options.symbolic_couplings || !settings.lorentz_scheme.is_conventional() {
            atom.clone()
        } else {
            model
                .apply_parameter_replacement_rules(&model.expand_couplings(atom))
                .expand()
        }
    };
    let value = |atom: &Atom| -> Atom { canonical_dummies(&coupled(atom)) };
    let key_value = |atom: &Atom| -> Atom {
        if evaluation.key_form.is_canonical() {
            coupled(atom)
        } else {
            value(atom)
        }
    };
    let keys = |keys: &LaurentKeys| -> Value {
        Value::Array(
            keys.iter()
                .map(|((r, k), coefficient)| (r, k, key_value(coefficient)))
                .filter(|(_, _, coefficient)| !coefficient.is_zero())
                .map(|(r, k, coefficient)| {
                    json!({"r": r, "k": k, "value": coefficient.to_canonical_string()})
                })
                .collect(),
        )
    };
    // `bmhv_blocks/2`: beside each value, the same key before the numeric step of the colour group
    // (`value_symbolic_colour`: for display; not canonical; never compared)
    let with_symbolic = |canonical: &LaurentKeys, symbolic: &LaurentKeys| -> Value {
        let mut written = keys(canonical);
        // the direct form writes its values with the same writer
        if evaluation.key_form != KeyForm::BMHV_BLOCKS && evaluation.key_form != KeyForm::BMHV_DIRECT {
            return written;
        }
        if let Value::Array(entries) = &mut written {
            for entry in entries {
                let key = (
                    entry["r"].as_u64().unwrap_or_default() as u32,
                    entry["k"].as_u64().unwrap_or_default() as u32,
                );
                if let Some(value) = symbolic.get(&key) {
                    entry["value_symbolic_colour"] = key_value(value).to_canonical_string().into();
                }
            }
        }
        written
    };
    // the record's loops are the validated count C1 admitted by: when the two counts differ the run STOPS here,
    // naming the graph and both counts, and no record line is written for it
    gammalooprs::uv::admission::ValidatedLoops::of_graph(graph).map_err(|differ| eyre!("graph '{id}': {differ}"))?;
    let loops = graph.loop_momentum_basis.loop_edges.len();
    let mut record = record_head(id, "ok", loops, options, settings, model, index_model)?;
    record.insert("legs".into(), legs(graph, model));
    record.insert(
        "keys".into(),
        with_symbolic(&evaluation.keys, &evaluation.keys_symbolic_colour),
    );
    let elements = if options.level == RecordLevelOption::None {
        Value::Null
    } else {
        evaluation
            .elements
            .iter()
            .map(|element| {
                let mut entry = json!({
                    "support": element.support,
                    "loops": element.loops,
                    "dod": element.dod,
                    "ghost_number": element.ghost_number,
                    "ct_identifier": serde_json::to_value(&element.ct_identifier)?,
                    "prescription": serde_json::to_value(element.prescription)?,
                    "value": element.value.as_ref().map(|value| match &element.value_symbolic_colour {
                        Some(symbolic) => with_symbolic(value, symbolic),
                        None => keys(value),
                    }),
                    "value_before_mass_identification":
                        element.value_before_mass_identification.as_ref().map(&keys),
                });
                // the direct method's support-level checks of a coloured element
                if let Some(checks) = evaluation
                    .direct_element_checks
                    .iter()
                    .find(|checks| checks.support == element.support)
                {
                    entry["checks"] = checks_json(&checks.checks);
                    entry["checks_before_mass_identification"] =
                        checks_json(&checks.checks_before_mass_identification);
                    // the evidence: written ONLY when non-empty, per mass state, so that order-1 and order-2 records
                    // stay byte-identical
                    if !checks.master_constants_found.is_empty() {
                        entry["master_constants_found"] = json!(checks.master_constants_found);
                    }
                    if !checks.master_constants_found_before_mass_identification.is_empty() {
                        entry["master_constants_found_before_mass_identification"] =
                            json!(checks.master_constants_found_before_mass_identification);
                    }
                    let removed = |report: &gammalooprs::uv::exact_zero::ExactZeroReport| -> Value {
                        report
                            .removed
                            .iter()
                            .map(|((r, k), terms)| json!({"k": k, "r": r, "terms": terms}))
                            .collect::<Vec<_>>()
                            .into()
                    };
                    entry["removed_by_exact_reduction"] = removed(&checks.exact_zero);
                    entry["removed_by_exact_reduction_before_mass_identification"] =
                        removed(&checks.exact_zero_before_mass_identification);
                    // both mass states' retained groups, each labelled with its state
                    entry["retained_constant_groups"] = retained_json(id, &checks.retained());
                }
                Ok(entry)
            })
            .collect::<Result<Vec<_>>>()?
            .into()
    };
    record.insert("elements".into(), elements);
    record.insert(
        "keys_before_mass_identification".into(),
        evaluation
            .keys_before_mass_identification
            .as_ref()
            .map(&keys)
            .unwrap_or(Value::Null),
    );
    record.insert(
        "numerators_at_tag_zero".into(),
        if options.level == RecordLevelOption::Numerators {
            evaluation
                .numerators_at_tag_zero
                .iter()
                .map(|(support, numerator)| {
                    json!({"support": support, "value": value(numerator).to_canonical_string()})
                })
                .collect::<Vec<_>>()
                .into()
        } else {
            Value::Null
        },
    );
    record.insert("checks".into(), checks_json(&evaluation.checks));
    // the evidence: ONLY when a key `checks` reads holds a master constant (admitted or not); absent otherwise, so
    // that order-1 and order-2 records stay byte-identical (P's unconditional write is not ported)
    if !evaluation.master_constants_found.is_empty() {
        record.insert("master_constants_found".into(), json!(evaluation.master_constants_found));
    }
    // the repeated Lorentz indices left before the pole cut, all of them settled: ONLY when there are any
    if !evaluation.open_contractions.is_empty() {
        let counts = &evaluation.open_contractions;
        record.insert("open_contractions".into(), json!({"finished": counts.finished, "harmless": counts.harmless}));
    }
    if !evaluation.exact_zero.is_empty() {
        let report = &evaluation.exact_zero;
        record.insert(
            "removed_by_exact_reduction".into(),
            Value::Array(
                report
                    .removed
                    .iter()
                    .map(|((r, k), terms)| json!({"k": k, "r": r, "terms": terms}))
                    .collect(),
            ),
        );
        record.insert(
            "exact_reduction".into(),
            json!({
                "rule": if evaluation.key_form == KeyForm::BMHV_DIRECT {
                    // the direct form: nothing removed at the constant (0, 0)
                    "C1 on values (hook A, gammalooprs::uv::exact_zero::remove_zero_remainders): in a POLE key \
                     flagged by C1 in canonical form, the flagged terms grouped by their non-local factor; a group \
                     whose sum is exactly zero on the basis gammabar^S gammahat^[T] (feynkit_renorm::dirac_basis) is \
                     removed from `keys` and counted in `removed_by_exact_reduction`. The projected constant (0, 0): \
                     NOTHING is removed; every flagged group is retained and named in \
                     `retained_constant_groups` with the reader's outcome as information only; the record keeps \
                     its locality flag; `checks` are of the keys after"
                } else {
                    "C1 on values (hook A, gammalooprs::uv::exact_zero::remove_zero_remainders): in a pole key \
                     flagged by C1 in canonical form, the flagged terms grouped by their non-local factor; a group \
                     whose sum is exactly zero on the basis gammabar^S gammahat^[T] (feynkit_renorm::dirac_basis) is \
                     removed from `keys` and counted in `removed_by_exact_reduction`; `checks` are of the keys after"
                },
                "groups_tested": report.groups_tested,
                "seconds": report.seconds,
                "refused": report.refused.iter().map(|((r, k), reasons)| json!({"k": k, "r": r, "reasons": reasons})).collect::<Vec<_>>(),
            }),
        );

    }
    record.insert(
        "key_form".into(),
        record_key_form(evaluation.key_form).into(),
    );
    let direct = evaluation.key_form == KeyForm::BMHV_DIRECT;
    if evaluation.key_form == KeyForm::BMHV_BLOCKS || direct {
        let option_c = direct
            && evaluation
                .direct
                .is_some_and(|readout| readout.option_c.is_some());
        let meaning: std::borrow::Cow<'static, str> = if option_c {
            format!("{BMHV_DIRECT_MEANING} {OPTION_C_MEANING}").into()
        } else if direct {
            BMHV_DIRECT_MEANING.into()
        } else {
            BMHV_BLOCKS_MEANING.into()
        };
        // the physical path: a four-dimensional record qualifies the text (a full record's is unchanged)
        let meaning: std::borrow::Cow<'static, str> = match settings.lorentz_scheme.bmhv_settings() {
            Some(scheme)
                if scheme.external_space == gammalooprs::uv::external_space::ExternalSpace::FourDimensional =>
            {
                format!("{meaning} {FOUR_DIMENSIONAL_EXTERNAL_MEANING}").into()
            }
            _ => meaning,
        };
        record.insert(
            "key_meaning".into(),
            match index_model {
                Some(_) => format!("{meaning} {MULTIPLET_MEANING}").into(),
                None => meaning.into(),
            },
        );
        if direct {
            // the direct readout: the sub-option and the completeness certificate of the projected constant
            let readout = evaluation.direct.ok_or_else(|| {
                eyre!("graph '{id}': a direct record without the direct readout of the engine")
            })?;
            // (`direct_option` is a run field of every line, `run_fields`)
            if readout.option.label()
                != settings
                    .lorentz_scheme
                    .direct_option()
                    .map_or("", |option| option.label())
            {
                return Err(eyre!("graph '{id}': the engine's direct option differs from the run's"));
            }
            record.insert("constant".into(), readout.constant.label().into());
            // the constant's flagged groups, retained and named, and their status
            record.insert(
                "retained_constant_groups".into(),
                retained_json(id, &evaluation.exact_zero.retained),
            );
            record.insert(
                "constant_flagged_groups".into(),
                gammalooprs::uv::exact_zero::constant_status(&evaluation.exact_zero.retained).into(),
            );
            // the support-level checks of the coloured elements, in one field: every element's C1 clean in both mass
            // states (a direct record without element records is refused)
            record.insert(
                "coloured_elements_clean".into(),
                if options.level == RecordLevelOption::None {
                    // defence in depth: the CLI refuses this before the run
                    return Err(eyre!(
                        "DirectWithoutElementChecks: a direct record without its coloured elements' checks"
                    ));
                } else {
                    evaluation.direct_element_checks.iter().all(|checks| checks.is_clean()).into()
                },
            );
            // every field of the tagged writer stays: C12 reads the evanescent tag, which the direct method
            // does not produce, so it is not run; its typed reason `not_computed` from the closed enum
            let not_computed = C12NotComputed::DirectScheme;
            record.insert(
                "c12".into(),
                json!({"computed": false, "not_computed": not_computed.label(), "reason": not_computed.reason()}),
            );
            // option C's instrumentation: the fallbacks (root coefficients kept in a complete product), the
            // counts by channel at the root's pairs, the largest scalar orders requested
            if let Some(c) = readout.option_c {
                insert_option_c_fields(&mut record, &c);
            }
        } else {
            // C12 (checks table): the witness of every computed graph, by the engine's C12 function
            // (`records::c12_witness`); a failure is written, never a stop
            record.insert("c12".into(), c12_json(&evaluation.c12));
        }
        let values: Vec<&Atom> = evaluation.keys.values().collect();
        record.insert(
            "parameter_monomial".into(),
            gammalooprs::uv::blocks::parameter_monomial(model, &values)?
                .to_canonical_string()
                .into(),
        );
        record.insert(
            "key_terms".into(),
            Value::Array(
                evaluation
                    .keys
                    .iter()
                    .map(|((r, k), value)| {
                        json!({"k": k, "r": r, "terms": gammalooprs::uv::blocks::term_count(value)})
                    })
                    .collect(),
            ),
        );
    }
    // a model with an index-model block: the fields of the multiplet formulation
    if index_model.is_some() {
        let labels = labels.ok_or_else(|| {
            eyre!("graph '{id}': a record of a model with an index-model block needs its label decisions")
        })?;
        let (occurrence_labels, input_monomials) =
            multiplet_guard::label_fields(&labels.input, &labels.present, &labels.decisions);
        record.insert("occurrence_labels".into(), occurrence_labels);
        record.insert("input_monomials".into(), input_monomials);
        // the per-loop ratio m/c the engine's settings give (the class sum's weight rests on it): written so that its
        // source is the record itself (`gammalooprs::uv::bmhv_order1::loop_ratio`, its canonical text)
        record.insert(
            "loop_ratio".into(),
            gammalooprs::uv::bmhv_order1::loop_ratio(&settings.vakint)
                .to_canonical_string()
                .into(),
        );
        record.insert(
            "momentum_eliminated".into(),
            evaluation.momentum_eliminated.map_or(Value::Null, Value::from),
        );
        record.insert(
            "uncovered".into(),
            Value::Array(
                evaluation
                    .uncovered
                    .iter()
                    .map(|(site, entry)| {
                        json!({
                            "site": site, "r": entry.key.0, "k": entry.key.1,
                            "colour": entry.colour, "minkowski": entry.minkowski,
                        })
                    })
                    .collect(),
            ),
        );
    }
    Ok(Value::Object(record))
}

/// The external legs in the order of the external momenta `P(i)`: FeynKit's edge and half-edge ids (kept by
/// the conversion of a FeynKit diagram), the particle and the flow of the external half-edge (`sink`: the
/// momentum enters the graph).
fn legs(graph: &Graph, model: &Model) -> Value {
    Value::Array(
        graph
            .loop_momentum_basis
            .ext_edges
            .iter()
            .enumerate()
            .map(|(momentum, edge)| {
                let (data, pair) = &graph.underlying[edge];
                let (hedge, flow) = match pair {
                    HedgePair::Unpaired { hedge, flow } => (Some(hedge.0), Some(*flow)),
                    _ => (None, None),
                };
                let particle = match &data.particle {
                    PossibleParticle::Particle(particle)
                    | PossibleParticle::MassOverriddenParticle { particle, .. } => {
                        model.particle_by_id(*particle).ok()
                    }
                    PossibleParticle::JustMass { .. } => None,
                };
                json!({
                    "momentum": momentum,
                    "edge": usize::from(*edge),
                    "hedge": hedge,
                    "flow": flow.map(|flow| if flow == Flow::Sink { "sink" } else { "source" }),
                    "particle": particle.map(|particle| particle.name.clone()),
                    "pdg": particle.map(|particle| particle.pdg_code),
                })
            })
            .collect(),
    )
}

#[cfg(test)]
mod tests {
    use std::sync::Mutex;

    use gammalooprs::initialisation::test_initialise;

    use super::*;
    use crate::commands::import::Import;

    /// A subgraph without the counterterm that the forest needs is a refusal by name, also below a context: it is
    /// recorded at once and not tried again. An error of another kind is none.
    #[test]
    fn a_subgraph_without_its_counterterm_is_a_refusal() {
        let basis = DivergentWithoutBasis { graph: "g".into(), lines: vec![2, 3], dod: 0, reason: "no basis".into() };
        let union = UnionNotFactorized { graph: "g".into(), lines: vec![2, 3, 5, 6] };
        let guide = LmbError::from(RoutingError::ForestGuideMismatch {
            forest_guide_dot: "tree".into(),
            subgraph_dot: "lines".into(),
        });
        for (report, name) in [
            (eyre::Report::new(basis.clone()), Some("DivergentWithoutBasis")),
            (eyre::Report::new(basis).wrap_err("the forest"), Some("DivergentWithoutBasis")),
            (eyre::Report::new(union).wrap_err("the forest"), Some("UnionNotFactorized")),
            (eyre::Report::new(guide).wrap_err("the forest"), Some("ForestGuideMismatch")),
            (eyre::Report::new(LmbError::from(RoutingError::SplitEdgeOnFullGraph)), None),
            (eyre!("DivergentWithoutBasis"), None),
        ] {
            assert_eq!(refusal(&report).as_deref(), name, "{report:#}");
        }
    }

    /// The counts check each record's consistency: an `ok` direct record without a constant, with a flagged status
    /// that disagrees with its retained groups, or without them, and a record without a value that carries a
    /// certificate are refused by name (`InconsistentDirectCounts`); before, the first was skipped and the second
    /// counted. A complete record counts its status; a pole-only one and a tagged one count nothing.
    #[test]
    fn the_direct_counts_check_each_record() {
        let form = record_key_form(KeyForm::BMHV_DIRECT);
        let group = json!({"graph": "g", "r": 0, "k": 0});
        let ok = |constant: Option<&str>, flagged: &str, retained: Value| {
            let mut record = json!({"id": "g", "status": "ok", "key_form": form, "constant_flagged_groups": flagged,
                                     "retained_constant_groups": retained});
            if let Some(constant) = constant {
                record["constant"] = constant.into();
            }
            record
        };
        let mut counts = DirectCounts::default();
        counts.count(&ok(Some("complete"), "no_flagged_group", json!([]))).unwrap();
        counts.count(&ok(Some("complete"), "unresolved", json!([group.clone()]))).unwrap();
        counts.count(&ok(Some("not_requested"), "no_flagged_group", json!([]))).unwrap();
        counts.count(&json!({"id": "t", "status": "ok", "key_form": "bmhv_blocks/2"})).unwrap();
        counts.count(&json!({"id": "f", "status": "failed", "direct_option": "A"})).unwrap();
        assert_eq!(
            json!(counts.0),
            json!({"no_flagged_group": 1, "flagged_all_resolved": 0, "unresolved": 1})
        );
        let mut failed_with_constant = json!({"id": "f", "status": "timed_out", "direct_option": "A"});
        failed_with_constant["constant"] = "complete".into();
        for (what, record) in [
            ("an ok direct record without a constant", ok(None, "no_flagged_group", json!([]))),
            ("an unknown certificate", ok(Some("maybe"), "no_flagged_group", json!([]))),
            ("no_flagged_group with a retained group", ok(Some("complete"), "no_flagged_group", json!([group.clone()]))),
            ("unresolved without a retained group", ok(Some("complete"), "unresolved", json!([]))),
            ("no retained list", ok(Some("complete"), "no_flagged_group", Value::Null)),
            ("a record without a value with a constant", failed_with_constant),
        ] {
            let error = DirectCounts::default().count(&record).unwrap_err().to_string();
            assert!(error.contains("InconsistentDirectCounts"), "{what}: {error}");
        }
    }

    /// Option C's fallbacks reach the record (the last link of the chain root plan -> census -> `OptionCReadout`
    /// -> record; no fixture reaches a fallback, so each link is tested alone).
    #[test]
    fn option_c_fallbacks_are_written_into_the_record() {
        let c = gammalooprs::uv::evaluation::OptionCReadout {
            fallbacks: 2,
            root: gammalooprs::uv::evaluation::RootChannels {
                certified: 1,
                fallbacks: 2,
                ..Default::default()
            },
            scalar_order_max: Some(0),
            root_scalar_order_max: Some(0),
            master_order_max: None,
        };
        let mut record = serde_json::Map::new();
        insert_option_c_fields(&mut record, &c);
        assert_eq!(record["fallbacks"], 2);
        assert_eq!(record["root_channels"]["fallbacks"], 2);
        assert_eq!(record["root_channels"]["certified"], 1);
        assert_eq!(record["master_order_max"], Value::Null);
        // the reader's check of the six fields admits what the writer writes
        assert_eq!(check_option_c_fields(&Value::Object(record), "g"), Ok(()));
    }

    /// The record's C12 flags for EVERY check the engine can produce, exhaustively over `C12Check` (a new check
    /// does not compile here until its case is stated): a proper child's failure alone gives `i: pass` and
    /// `ii: fail`; the whole graph's failure alone gives `i: fail` and `ii` `pass` or `vacuous` as the witness
    /// says; both give `fail` twice; a ghost-one graph gives `i: not_applicable`; every failure is written under
    /// its check's name and `clean` is false.
    #[test]
    fn c12_flags_follow_the_case_of_each_check() {
        use gammalooprs::uv::records::{C12Check, C12Failure, C12Witness};
        let case_of = |check: C12Check| match check {
            C12Check::GraphTagged => C12Case::WholeGraph,
            C12Check::ChildTagged
            | C12Check::ChildNoCanonicalForm
            | C12Check::ChildNoKeysBeforeSplit
            | C12Check::ChildHatted => C12Case::ProperChild,
        };
        let (graph, child) = (vec![0, 1, 2, 3], vec![6, 7]);
        let failure = |check: C12Check| C12Failure {
            check,
            support: if case_of(check) == C12Case::WholeGraph {
                graph.clone()
            } else {
                child.clone()
            },
            key: Some((0, 1)),
        };
        let witness = |graph_ordinary: bool, examined: usize, checks: &[C12Check]| {
            let mut witness = C12Witness {
                computed: true,
                graph_ordinary,
                ordinary_children_examined: examined,
                ..Default::default()
            };
            for &check in checks {
                let failure = failure(check);
                match check {
                    C12Check::GraphTagged | C12Check::ChildTagged => {
                        witness.tagged_ordinary.push(failure.support.clone())
                    }
                    _ => witness
                        .hatted_ordinary_children
                        .push(failure.support.clone()),
                }
                witness.failures.push(failure);
            }
            witness
        };
        let flags = |witness: &C12Witness| {
            let record = c12_json(witness);
            let names: Vec<&str> = witness.failures.iter().map(|f| f.check.name()).collect();
            let written: Vec<&str> = record["failures"]
                .as_array()
                .unwrap()
                .iter()
                .map(|f| f["check"].as_str().unwrap())
                .collect();
            assert_eq!(written, names, "{record}");
            (
                record["i"].as_str().unwrap().to_owned(),
                record["ii"].as_str().unwrap().to_owned(),
                record["clean"].as_bool().unwrap(),
            )
        };
        let expect = |i: &str, ii: &str, clean: bool| (i.to_owned(), ii.to_owned(), clean);
        assert_eq!(flags(&witness(true, 1, &[])), expect("pass", "pass", true));
        assert_eq!(
            flags(&witness(true, 0, &[])),
            expect("pass", "vacuous", true)
        );
        assert_eq!(
            flags(&witness(false, 1, &[])),
            expect("not_applicable", "pass", true)
        );
        let children: Vec<C12Check> = C12Check::ALL
            .iter()
            .copied()
            .filter(|check| case_of(*check) == C12Case::ProperChild)
            .collect();
        let wholes: Vec<C12Check> = C12Check::ALL
            .iter()
            .copied()
            .filter(|check| case_of(*check) == C12Case::WholeGraph)
            .collect();
        assert_eq!((children.len(), wholes.len()), (4, 1));
        for &check in C12Check::ALL {
            let name = check.name();
            match case_of(check) {
                C12Case::ProperChild => {
                    let only = witness(true, 1, &[check]);
                    assert_eq!(flags(&only), expect("pass", "fail", false), "{name} alone");
                    for &whole in &wholes {
                        let both = witness(true, 1, &[check, whole]);
                        assert_eq!(
                            flags(&both),
                            expect("fail", "fail", false),
                            "{name} and {}",
                            whole.name()
                        );
                    }
                    let ghost_one = witness(false, 1, &[check]);
                    assert_eq!(
                        flags(&ghost_one),
                        expect("not_applicable", "fail", false),
                        "{name} in a ghost-one graph"
                    );
                }
                C12Case::WholeGraph => {
                    for (examined, ii) in [(0, "vacuous"), (1, "pass")] {
                        let only = witness(true, examined, &[check]);
                        assert_eq!(
                            flags(&only),
                            expect("fail", ii, false),
                            "{name} alone, {examined} children"
                        );
                    }
                    for &child_check in &children {
                        let both = witness(true, 1, &[child_check, check]);
                        assert_eq!(
                            flags(&both),
                            expect("fail", "fail", false),
                            "{name} and {}",
                            child_check.name()
                        );
                    }
                }
            }
        }
    }

    /// A failure of the BMHV algebra itself is not a refusal (it is recorded `failed`); a named refusal of the
    /// scheme is found under the context the forest wraps around it; a plain error is no refusal.
    #[test]
    fn refusals_are_named_errors_of_the_scheme_other_than_its_algebra() {
        let algebra = eyre::Report::new(LorentzError::Bmhv("an algebra failure".into()))
            .wrap_err("forest node 3");
        assert_eq!(refusal(&algebra), None);
        let guard = eyre::Report::new(LorentzError::SplitLimit {
            units: 61,
            limit: 12,
            term: "gamma(..)".into(),
        })
        .wrap_err("integrated counterterm")
        .wrap_err("graph D0");
        assert_eq!(refusal(&guard).as_deref(), Some("SplitLimit"));
        let entry = eyre::Report::new(LorentzError::RstarNeedsConventional);
        assert_eq!(refusal(&entry).as_deref(), Some("RstarNeedsConventional"));
        let missing = eyre::Report::new(LorentzError::MissingIntegral("no value".into())).wrap_err("forest node 1");
        assert_eq!(refusal(&missing).as_deref(), Some("MissingIntegral"));
        let opposite = TensorInferenceError::OppositeEmbedding {
            embedding: "PiBar".into(),
            step: "in a planted text",
        };
        let opposite = eyre::Report::new(opposite).wrap_err("forest node 1");
        assert_eq!(refusal(&opposite).as_deref(), Some("OppositeEmbedding"));
        let twice = TensorInferenceError::OneNameForTwoSums {
            slot: "mink(4,1)".into(),
            times: 4,
            step: "in a planted text",
        };
        let twice = eyre::Report::new(twice).wrap_err("forest node 1");
        assert_eq!(refusal(&twice).as_deref(), Some("OneNameForTwoSums"));
        let open = TensorInferenceError::OpenInTwoSpaces {
            full: "mink(d,1)".into(),
            part: "mink(4,1)".into(),
            step: "in a planted text",
        };
        let open = eyre::Report::new(open).wrap_err("forest node 1");
        assert_eq!(refusal(&open).as_deref(), Some("OpenInTwoSpaces"));
        let data = TensorInferenceError::IndexInScalarData {
            scalar: "F(p(mink(d,1)))".into(),
            slot: "mink(d,1)".into(),
            step: "in a planted text",
        };
        let data = eyre::Report::new(data).wrap_err("forest node 1");
        assert_eq!(refusal(&data).as_deref(), Some("IndexInScalarData"));
        let word = TensorInferenceError::WordInScalarData {
            scalar: "F(trace(bis(4)))".into(),
            part: "trace(bis(4))".into(),
            step: "in a planted text",
        };
        let word = eyre::Report::new(word).wrap_err("forest node 1");
        assert_eq!(refusal(&word).as_deref(), Some("WordInScalarData"));
        // an error of the inference without a name of its own is a failure
        let other = eyre::Report::new(TensorInferenceError::Invalid("a planted text".into()));
        assert_eq!(refusal(&other), None);
        assert_eq!(refusal(&eyre!("RustRed could not lower")), None);
    }

    /// A graph has one attempt in a process, also when a second one would succeed: one call, one `started` line, no
    /// keys. A scalar integral without an answer is a refusal by name, any other error a failure, a panic a failure
    /// that says so; each of them ends the run and is named in its last line.
    #[test]
    fn a_missing_integral_is_not_tried_again() -> Result<()> {
        let (model, graphs, settings) = direct_fixture()?;
        let graphs: Vec<&Graph> = graphs.iter().collect();
        let directory = tempfile::tempdir()?;
        let run = |name: &str, fault: &dyn Fn() -> eyre::Report, end: GraphEnd| -> Result<Value> {
            let path = directory.path().join(name).join("records.jsonl");
            fs::create_dir(path.parent().unwrap())?;
            let calls = std::sync::atomic::AtomicUsize::new(0);
            let ended = write_records(
                &path,
                &direct_options(None),
                &model,
                &graphs[..1],
                &settings,
                |graph, model, settings, request, margin| {
                    if calls.fetch_add(1, std::sync::atomic::Ordering::Relaxed) == 0 {
                        return Err(fault());
                    }
                    evaluate_forest_with_depth(graph, model, settings, request, margin)
                },
            )?;
            assert_eq!((ended, calls.into_inner()), (Some(end), 1), "{name}");
            let records = lines(&path);
            assert_eq!(records.len(), 1, "{name}");
            assert!(records[0].get("keys").is_none_or(Value::is_null), "{}", records[0]);
            let journal = lines(&journal_path(&path));
            assert_eq!(events(&journal), ["begin", "started", "done", "stopped"], "{name}");
            assert_eq!(journal[2]["attempts"], 1, "{name}");
            let stopped = &journal[3];
            assert_eq!(stopped["id"], records[0]["id"], "{stopped}");
            assert_eq!(stopped["status"], records[0]["status"], "{stopped}");
            assert_eq!(stopped["reason"], end.reason(), "{stopped}");
            Ok(records[0].clone())
        };
        let missing = "no value through ε^-1 for the integral I";
        let record = run(
            "missing",
            &|| {
                eyre::Report::new(LorentzError::MissingIntegral(missing.into()))
                    .wrap_err("forest node 1")
            },
            GraphEnd::Refused,
        )?;
        assert_eq!((&record["status"], &record["refusal"]), (&json!("refused"), &json!("MissingIntegral")));
        assert!(record["error"].as_str().unwrap().contains(missing), "{record}");
        let record = run("other", &|| eyre!("an accident"), GraphEnd::Failed)?;
        assert_eq!(record["status"], "failed");
        assert_eq!(record["error"], "an accident");
        assert!(record.get("refusal").is_none(), "{record}");
        let record = run("panic", &|| panic!("a planted panic"), GraphEnd::Panicked)?;
        assert_eq!(record["status"], "failed");
        assert_eq!(record["error"], "panic: a planted panic");
        assert!(record.get("refusal").is_none(), "{record}");
        Ok(())
    }

    /// A process that ends at a graph without a value says by its exit status how the graph ended, and one that finds such
    /// a record of an earlier process says that: four statuses that nothing else has (0 success, 1 an error of the command,
    /// 86 a stop by name in the algebra, 101 a panic that nobody caught, 124 the wall limit, above 128 a signal).
    /// The table alone: that a run does end with 120, 121 and 123 is asked by the tests in tests/renormalize_records.rs; no
    /// test has a process that ends with 122.
    #[test]
    fn each_end_of_a_graph_has_its_exit_status() {
        let ends = [GraphEnd::Refused, GraphEnd::Failed, GraphEnd::Panicked, GraphEnd::Earlier];
        assert_eq!(ends.map(GraphEnd::exit_status), [120, 121, 122, 123]);
        assert_eq!(
            ends.map(GraphEnd::reason),
            ["refused", "failed", "panicked", "records without a value"]
        );
    }

    /// The check of a run finds the numbers in the log line that this command writes, and passes only with none.
    #[test]
    fn the_check_of_a_run_reads_the_line_of_its_end() -> Result<()> {
        use crate::commands::compare_records::{NEW_KEY_FORM, run_check};
        let directory = tempfile::tempdir()?;
        let (records, log) = (directory.path().join("records.jsonl"), directory.path().join("log"));
        fs::write(&records, format!("{}\n", json!({"id": "a", "status": "ok", "key_form": NEW_KEY_FORM})))?;
        fs::write(journal_path(&records), "{\"event\":\"begin\"}\n")?;
        for (failed, refused) in [(0, 0), (1, 0), (0, 2)] {
            fs::write(&log, format!("{} to x\n", written_line(3, failed, refused, 4)))?;
            let (document, passed) = run_check(&records, &log, None)?;
            assert_eq!((&document["failed"], &document["refused"]), (&json!(failed), &json!(refused)), "{document}");
            assert_eq!(passed, failed + refused == 0, "{document}");
        }
        Ok(())
    }

    /// The graph `graph` three times, as `a`, `b` and `c`.
    fn three_of(graph: &Graph) -> [Graph; 3] {
        ["a", "b", "c"].map(|name| {
            let mut graph = graph.clone();
            graph.name = name.into();
            graph
        })
    }

    /// A tagged list right, wrong, right, the second graph refused, failing or with a panic: the run ends behind the
    /// second record, the third graph is not started, and the run says how the second one ended. The run after it with
    /// `--resume` starts the third graph only and gives it the bytes it has in a run of its own; its last line counts the
    /// second record, and it does not end like a run in which every graph has a value.
    #[test]
    fn a_tagged_run_ends_at_the_first_graph_without_a_value() -> Result<()> {
        let (model, graphs, _) = direct_fixture()?;
        let settings = crate::commands::compare_records::bmhv_settings();
        let graphs = three_of(&graphs[0]);
        let list: Vec<&Graph> = graphs.iter().collect();
        let directory = tempfile::tempdir()?;
        let alone = directory.path().join("alone.jsonl");
        let ended = write_records(
            &alone,
            &direct_options(None),
            &model,
            &list[2..],
            &settings,
            evaluate_forest_with_depth,
        )?;
        assert_eq!(ended, None);
        let alone = fs::read_to_string(&alone)?;
        assert_eq!(serde_json::from_str::<Value>(&alone)?["status"], "ok", "{alone}");
        let run = |fault: &dyn Fn() -> eyre::Report, end: GraphEnd, status: &str| -> Result<()> {
            let path = directory.path().join(format!("{}.jsonl", end.reason()));
            let ended = write_records(
                &path,
                &direct_options(None),
                &model,
                &list,
                &settings,
                |graph, model, settings, request, margin| {
                    if graph.name == "b" {
                        return Err(fault());
                    }
                    evaluate_forest_with_depth(graph, model, settings, request, margin)
                },
            )?;
            assert_eq!(ended, Some(end));
            let written = fs::read_to_string(&path)?;
            let records = lines(&path);
            assert_eq!(records.len(), 2, "{written}");
            assert_eq!((&records[0]["id"], &records[0]["status"]), (&json!("a"), &json!("ok")));
            assert_eq!((&records[1]["id"], &records[1]["status"]), (&json!("b"), &json!(status)));
            let journal = lines(&journal_path(&path));
            assert_eq!(
                events(&journal),
                ["begin", "started", "done", "started", "done", "stopped"]
            );
            let stopped = &journal[5];
            assert_eq!(stopped["id"], "b", "{stopped}");
            assert_eq!(stopped["reason"], end.reason(), "{stopped}");
            assert!(stopped.get("void").is_none(), "a tagged run goes on with --resume: {stopped}");
            let resume = RecordOptions { resume: true, ..direct_options(None) };
            let ended = write_records(
                &path,
                &resume,
                &model,
                &list,
                &settings,
                evaluate_forest_with_depth,
            )?;
            assert_eq!(ended, Some(GraphEnd::Earlier));
            assert_eq!(fs::read_to_string(&path)?, written + alone.as_str(), "the third graph's record");
            let journal = lines(&journal_path(&path));
            assert_eq!(
                events(&journal[6..]),
                ["begin", "skipped", "skipped", "started", "done", "finished"]
            );
            let last = &journal[11];
            assert_eq!((&last["ok"], &last["skipped"]), (&json!(1), &json!(2)), "{last}");
            for other in ["refused", "failed"] {
                assert_eq!(last[other], usize::from(other == status), "{other}: {last}");
            }
            Ok(())
        };
        run(
            &|| eyre::Report::new(LorentzError::RstarNeedsConventional),
            GraphEnd::Refused,
            "refused",
        )?;
        run(&|| eyre!("an accident"), GraphEnd::Failed, "failed")?;
        run(&|| panic!("a planted panic"), GraphEnd::Panicked, "failed")
    }

    /// A direct run is never resumed, so one that ends at a refused graph is void: its last line says so and names the
    /// graph, the graph behind it is not started, its group file stays empty, and the completion check refuses the
    /// run. Control: the same list without the refusal is complete.
    #[test]
    fn a_direct_run_is_void_at_a_refused_graph() -> Result<()> {
        let (model, graphs, settings) = direct_fixture()?;
        let graphs = three_of(&graphs[0]);
        let list: Vec<&Graph> = graphs.iter().collect();
        let directory = tempfile::tempdir()?;
        let path = directory.path().join("void.jsonl");
        let group = directory.path().join("void.json");
        let ended = write_records(
            &path,
            &direct_options(Some((group.clone(), None))),
            &model,
            &list,
            &settings,
            |graph, model, settings, request, margin| {
                if graph.name == "b" {
                    return Err(eyre::Report::new(LorentzError::RstarNeedsConventional));
                }
                evaluate_forest_with_depth(graph, model, settings, request, margin)
            },
        )?;
        assert_eq!(ended, Some(GraphEnd::Refused));
        let records = lines(&path);
        assert_eq!(records.len(), 2);
        assert_eq!((&records[0]["id"], &records[0]["status"]), (&json!("a"), &json!("ok")));
        assert_eq!((&records[1]["id"], &records[1]["status"]), (&json!("b"), &json!("refused")));
        let journal = lines(&journal_path(&path));
        assert_eq!(events(&journal), ["begin", "started", "done", "started", "done", "stopped"]);
        let stopped = &journal[5];
        assert_eq!((&stopped["void"], &stopped["id"]), (&json!(true), &json!("b")), "{stopped}");
        assert_eq!(stopped["reason"], "refused", "{stopped}");
        // the line says what the record says, and binds the records file: both records of it
        assert_eq!((&stopped["status"], &stopped["refusal"]), (&json!("refused"), &records[1]["refusal"]), "{stopped}");
        assert!(stopped["error"].is_string() && stopped["error"] == records[1]["error"], "{stopped}");
        let (written, text) = (fs::read(&path)?, fs::read(journal_path(&path))?);
        let stop = direct_completion::verify_direct_stop(&path, &text, &written).map_err(|error| eyre!(error))?;
        assert_eq!((stop.id.as_str(), stop.status.as_str()), ("b", "refused"));
        assert!(direct_completion::verify_direct_stop(&path, &text, &written[1..]).is_err());
        let one = json!({"no_flagged_group": 1, "flagged_all_resolved": 0, "unresolved": 0});
        assert_eq!(stopped["direct_constants"], one, "the record of the first graph");
        assert_eq!(fs::metadata(&group)?.len(), 0, "no group record");
        let refusal = direct_completion::verify_direct_completion(&path)
            .expect_err("a void run")
            .to_string();
        assert!(refusal.starts_with("DirectRunNotFinished"), "{refusal}");
        assert!(refusal.contains("a void run"), "{refusal}");
        let path = directory.path().join("complete.jsonl");
        let ended = write_records(
            &path,
            &direct_options(None),
            &model,
            &list,
            &settings,
            evaluate_forest_with_depth,
        )?;
        assert_eq!(ended, None);
        let completion =
            direct_completion::verify_direct_completion(&path).map_err(|error| eyre!(error))?;
        assert_eq!(completion.finished["ok"], 3);
        Ok(())
    }

    /// A stored graph with an inner line whose propagator in the model file has another form than the one that is
    /// written, read as this command reads the graphs of the Python package `hepkit_renorm`: the record is refused by
    /// name, in the direct method and in the tagged one.
    #[test]
    fn a_stored_graph_with_an_unsupported_propagator_is_a_refused_record() -> Result<()> {
        let (model, _, direct) = direct_fixture()?;
        let repository = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let mut definition: Value = serde_json::from_str(&fs::read_to_string(
            repository.join("crates/gammalooprs/tests/resources/uv_bmhv/toy_two_loop/toy_model.json"),
        )?)?;
        let entries = definition["propagators"].as_array_mut().expect("propagators");
        let line = entries.iter_mut().find(|entry| entry["particle"] == "H").expect("the line H");
        line["denominator"] = json!("((P(idx(1,1)))^2)^2");
        let planted = Model::from_json(&definition.to_string()).map_err(|error| eyre!("{error:?}"))?;
        // a stored graph names its model by the fingerprint
        let stored = fs::read_to_string(
            repository.join("tests/resources/renormalize_records/toy_one_loop/toy_child_1l_o1_0.dot"),
        )?;
        let (of_the_toy, of_the_planted) = (model.fingerprint().to_string(), planted.fingerprint().to_string());
        assert_ne!(of_the_toy, of_the_planted);
        let directory = tempfile::tempdir()?;
        let file = directory.path().join("planted.dot");
        fs::write(&file, stored.replace(&of_the_toy, &of_the_planted))?;
        let graphs = Import::load_graphs(&file, &planted)?;
        let list: Vec<&Graph> = graphs.iter().collect();
        for (name, settings) in [("direct", direct), ("tagged", crate::commands::compare_records::bmhv_settings())] {
            let path = directory.path().join(format!("{name}.jsonl"));
            let ended =
                write_records(&path, &direct_options(None), &planted, &list, &settings, evaluate_forest_with_depth)?;
            assert_eq!(ended, Some(GraphEnd::Refused), "{name}");
            let records = lines(&path);
            assert_eq!(records.len(), 1, "{name}");
            assert_eq!(records[0]["status"], "refused", "{name}: {}", records[0]);
            assert_eq!(records[0]["refusal"], "UnsupportedPropagator", "{name}: {}", records[0]);
            let error = records[0]["error"].as_str().expect("the text of the refusal");
            assert!(error.contains("for the particle H") && error.contains("H_prop"), "{name}: {error}");
        }
        Ok(())
    }

    /// The evaluation receives the run's depth margin, and the record names it.
    #[test]
    fn the_depth_margin_reaches_the_evaluation() -> Result<()> {
        test_initialise()?;
        let repository = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let model = Model::from_json(&fs::read_to_string(
            repository
                .join("crates/gammalooprs/tests/resources/uv_bmhv/toy_two_loop/toy_model.json"),
        )?)
        .map_err(|error| eyre!("{error:?}"))?;
        let graphs = Import::load_graphs(
            &repository.join("tests/resources/renormalize_records/toy/toy_2l_o2_0.dot"),
            &model,
        )?;
        let graphs: Vec<&Graph> = graphs.iter().collect();
        let directory = tempfile::tempdir()?;
        let path = directory.path().join("records.jsonl");
        let options = RecordOptions {
            level: RecordLevelOption::None,
            symbolic_couplings: true,
            resume: false,
            depth_margin: 3,
            wall_limit: None,
            group: None,
        };
        let margins = Mutex::new(Vec::new());
        let ended = write_records(
            &path,
            &options,
            &model,
            &graphs,
            &UVgenerationSettings::default(),
            |_, _, _, _, margin| {
                margins.lock().unwrap().push(margin);
                Err(eyre!("not evaluated"))
            },
        )?;
        assert_eq!(ended, Some(GraphEnd::Failed));
        assert_eq!(*margins.lock().unwrap(), [3], "one attempt, with the margin");
        let record: Value =
            serde_json::from_str(fs::read_to_string(&path)?.lines().next().unwrap())?;
        assert_eq!(record["status"], "failed");
        assert_eq!(record["depth_margin"], 3);
        Ok(())
    }

    /// Dummy labels of both kinds get canonical numbers per term, whatever the numbers were; a value without them
    /// is returned as it is. At the record writer: the same toy graph written with a model WITHOUT an index-model
    /// block and with one (the engine only hashes the block). With the block every line is stamped `raw` with the
    /// block's fingerprint and an `ok` line carries the fields of the index model and `loop_ratio` (the per-loop ratio
    /// of the settings, its exact text) and the sentence of `key_meaning`; without it, none of them. PLANTED CONTROL:
    /// the two records are equal once the block-only fields and `key_meaning` are removed (nothing else moved), and the
    /// label-free graph's one decoration is decided by its own evaluation.
    #[test]
    fn a_model_with_an_index_model_block_stamps_its_records() -> Result<()> {
        test_initialise()?;
        let repository = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let text = fs::read_to_string(
            repository.join("crates/gammalooprs/tests/resources/uv_bmhv/toy_two_loop/toy_model.json"),
        )?;
        let plain = Model::from_json(&text).map_err(|error| eyre!("{error:?}"))?;
        let mut value: Value = serde_json::from_str(&text)?;
        value["extensions"]["hepkit_renorm"]["index_model"] = json!({"format": "gamma5-index-model/1"});
        let blocked = Model::from_json(&value.to_string()).map_err(|error| eyre!("{error:?}"))?;
        let sha = multiplet_guard::index_model_fingerprint(&blocked).expect("the block");
        let graphs = Import::load_graphs(
            &repository.join("tests/resources/renormalize_records/toy/toy_2l_o2_0.dot"),
            &plain,
        )?;
        let graphs: Vec<&Graph> = graphs.iter().take(1).collect();
        let settings = crate::commands::compare_records::bmhv_settings();
        let options = RecordOptions {
            level: RecordLevelOption::None,
            symbolic_couplings: false,
            resume: false,
            depth_margin: 0,
            wall_limit: None,
            group: None,
        };
        let directory = tempfile::tempdir()?;
        let mut written = Vec::new();
        for (name, model) in [("plain", &plain), ("blocked", &blocked)] {
            let path = directory.path().join(format!("{name}.jsonl"));
            write_records(&path, &options, model, &graphs, &settings, evaluate_forest_with_depth)?;
            let record: Value = serde_json::from_str(fs::read_to_string(&path)?.lines().next().unwrap())?;
            assert_eq!(record["status"], "ok", "{name}: {record}");
            written.push(record);
        }
        let (plain_record, blocked_record) = (&written[0], &written[1]);
        let block_only = [
            multiplet_guard::STAMP_FIELD,
            "occurrence_labels",
            "input_monomials",
            "momentum_eliminated",
            "uncovered",
            "loop_ratio",
        ];
        for field in block_only {
            assert!(plain_record.get(field).is_none(), "{field} without a block");
            assert!(blocked_record.get(field).is_some(), "{field} with the block");
        }
        assert_eq!(
            blocked_record[multiplet_guard::STAMP_FIELD],
            multiplet_guard::stamp(&sha, multiplet_guard::STATE_RAW)
        );
        assert_eq!(
            blocked_record["loop_ratio"],
            Value::from(gammalooprs::uv::bmhv_order1::loop_ratio(&settings.vakint).to_canonical_string())
        );
        assert!(blocked_record["loop_ratio"].is_string());
        assert_eq!(
            blocked_record["input_monomials"],
            json!([{"labels": [], "all_keys_zero": false, "decided_by": "graph_evaluation"}])
        );
        assert_eq!(blocked_record["occurrence_labels"], json!({"vertices": [], "monomials": [[]]}));
        assert_eq!(plain_record["key_meaning"], BMHV_BLOCKS_MEANING);
        assert_eq!(
            blocked_record["key_meaning"],
            Value::from(format!("{BMHV_BLOCKS_MEANING} {MULTIPLET_MEANING}"))
        );
        let mut stripped = blocked_record.clone();
        for field in block_only.into_iter().chain(["key_meaning"]) {
            stripped.as_object_mut().unwrap().remove(field);
        }
        let mut plain_stripped = plain_record.clone();
        plain_stripped.as_object_mut().unwrap().remove("key_meaning");
        assert_eq!(stripped, plain_stripped, "nothing else moved");
        Ok(())
    }

    #[test]
    fn dummy_labels_are_renamed_canonically() {
        test_initialise().unwrap();
        let f = symbol!("renormalize_tests::f");
        let g = symbol!("renormalize_tests::g");
        let h = symbol!("renormalize_tests::h");
        let ours = |n: i64| function!(GS.dummyaind, n);
        let spenso = |n: usize| Atom::from(AbstractIndex::Dummy(n));
        let value = |a: i64, b: i64, c: usize, d: i64| {
            function!(f, ours(a), ours(b), spenso(c)) * function!(g, ours(b), ours(a), spenso(c))
                + function!(h, ours(d)) * function!(g, ours(d), Atom::num(1), Atom::num(2))
        };
        let one = canonical_dummies(&value(7, 3, 17, 5));
        let other = canonical_dummies(&value(12, 40, 2, 7));
        assert_eq!(one.to_canonical_string(), other.to_canonical_string());
        assert_ne!(
            value(7, 3, 17, 5).to_canonical_string(),
            value(12, 40, 2, 7).to_canonical_string()
        );
        let labels = dummy_labels(one.as_view());
        assert!(labels[0].iter().all(|label| {
            let AtomView::Fun(label) = label.as_view() else {
                return false;
            };
            i64::try_from(label.get(0)).is_ok_and(|n| (0..2).contains(&n))
        }));
        assert_eq!(labels[1], [spenso(0)]);
        let plain = function!(f, Atom::var(symbol!("renormalize_tests::x")), Atom::num(3));
        assert_eq!(canonical_dummies(&plain), plain);
    }

    /// The direct admission, moved into feynkit-renorm, compares a document's form with feynkit-renorm's constant:
    /// the writer's key form is that constant.
    #[test]
    fn the_direct_key_form_is_the_admissions() {
        assert_eq!(
            super::record_key_form(KeyForm::BMHV_DIRECT),
            feynkit_renorm::networks::formats::DIRECT_VALUE_FORM
        );
    }

    /// The direct fixture of the tests of a stopped or failed direct run: the toy model (with its regularization
    /// block), the toy child (a ghost-one one-loop root, `tests/resources/renormalize_records/toy_one_loop`) and the
    /// direct settings (option A, the pole part, Vakint's RustRed). Records of different external spaces are never
    /// added (`MixedExternalSpace`), absence counting against `four_dimensional`; a sum of four-dimensional members
    /// states their space.
    #[test]
    fn a_group_of_mixed_external_spaces_is_refused() -> Result<()> {
        let (model, _, settings) = direct_fixture()?;
        let a = json!({"id": "a", "status": "ok", "loops": 1, "legs": [], "key_form": "bmhv_blocks/2", "keys": []});
        let mut b = a.clone();
        b["id"] = json!("b");
        b[feynkit_renorm::direct::EXTERNAL_SPACE_FIELD] = json!(feynkit_renorm::direct::FOUR_DIMENSIONAL);
        let error = sum_members(&[&a, &b], Some(1), &settings, &model).err().expect("mixed spaces");
        assert!(format!("{error:#}").starts_with("MixedExternalSpace"), "{error:#}");
        let error = sum_members(&[&b, &a], Some(1), &settings, &model).err().expect("mixed spaces");
        assert!(format!("{error:#}").starts_with("MixedExternalSpace"), "{error:#}");
        Ok(())
    }

    fn direct_fixture() -> Result<(Model, Vec<Graph>, UVgenerationSettings)> {
        test_initialise()?;
        let repository = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let model = Model::from_json(&fs::read_to_string(
            repository.join("crates/gammalooprs/tests/resources/uv_bmhv/toy_two_loop/toy_model.json"),
        )?)
        .map_err(|error| eyre!("{error:?}"))?;
        let graphs = Import::load_graphs(
            &repository.join("tests/resources/renormalize_records/toy_one_loop/toy_child_1l_o1_0.dot"),
            &model,
        )?;
        let mut settings = UVgenerationSettings {
            lorentz_scheme: UvLorentzScheme::BmhvDirect(gammalooprs::uv::lorentz::BmhvDirectSettings {
                direct_option: gammalooprs::uv::lorentz::DirectOption::A,
                bmhv: BmhvSchemeSettings::default(),
                publication_manifest_sha256: None,
            }),
            renormalization_prescription: gammalooprs::uv::RenormalizationPrescriptionSettings {
                log_divergent: ApproximationType::PolePart,
                massive_power_divergent: ApproximationType::PolePart,
                massless_power_divergent: ApproximationType::PolePart,
                ..Default::default()
            },
            ..Default::default()
        };
        settings.vakint.evaluation_methods = vec!["rustred".into()];
        Ok((model, graphs, settings))
    }

    fn direct_options(group: Option<(PathBuf, Option<i64>)>) -> RecordOptions {
        RecordOptions {
            level: RecordLevelOption::Elements,
            symbolic_couplings: false,
            resume: false,
            depth_margin: 0,
            wall_limit: None,
            group,
        }
    }

    /// An evaluation that always fails (the graph is recorded `failed` and ends the run).
    fn not_evaluated(
        _: &mut Graph,
        _: &Model,
        _: &UVgenerationSettings,
        _: &ForestRequest,
        _: u32,
    ) -> eyre::Result<ForestEvaluation> {
        Err(eyre!("not evaluated"))
    }

    fn lines(path: &Path) -> Vec<Value> {
        fs::read_to_string(path)
            .unwrap()
            .lines()
            .map(|line| serde_json::from_str(line).unwrap())
            .collect()
    }

    /// The events of journal lines.
    fn events(journal: &[Value]) -> Vec<&str> {
        journal.iter().map(|line| line["event"].as_str().unwrap()).collect()
    }

    /// The group's C12 summary states the members' typed reason only when every member's witness was NOT computed
    /// (`computed: false`) with that reason; a member whose witness is computed yet carries a reason (a malformed
    /// record) gives no reason in the summary.
    #[test]
    fn the_group_c12_reads_the_reason_of_an_uncomputed_witness_only() {
        let member = |computed: bool| {
            json!({"id": "g", "c12": {"computed": computed, "clean": computed, "not_computed": "direct_scheme"}})
        };
        let (computed, uncomputed) = (member(true), member(false));
        let summary = group_c12(&[&uncomputed, &uncomputed]).expect("a summary");
        assert_eq!(summary["not_computed"], "direct_scheme");
        for members in [vec![&computed, &uncomputed], vec![&computed, &computed]] {
            let summary = group_c12(&members).expect("a summary");
            assert_eq!(summary.get("not_computed"), None, "{summary}");
        }
    }

    /// The public forest entry refuses the direct method with a loop normalisation other than Vakint's MSbar with the
    /// additional normalisation -1, exact strings (`DirectNormalisationRefused`), first; the same settings under the
    /// tagged method are not refused by it.
    #[test]
    fn the_forest_entry_refuses_another_direct_normalisation() -> Result<()> {
        let (model, graphs, settings) = direct_fixture()?;
        for (normalization, additional) in
            [("FMFTandMATAD", "-1"), ("MSbar", "1"), ("MSbar", "-1.0"), ("MSbar", " -1"), ("msbar", "-1")]
        {
            let mut odd = settings.clone();
            odd.vakint.normalization = normalization.into();
            odd.vakint.additional_normalization = additional.into();
            let mut graph = graphs[0].clone();
            let error = evaluate_forest_with_depth(&mut graph, &model, &odd, &ForestRequest::default(), 0)
                .expect_err("another normalisation");
            let text = format!("{error:#}");
            assert!(text.starts_with("DirectNormalisationRefused"), "{normalization} {additional}: {text}");
            assert!(matches!(
                error.downcast_ref::<LorentzError>(),
                Some(LorentzError::DirectNormalisationRefused { .. })
            ));
            assert_eq!(refusal(&error).as_deref(), Some("DirectNormalisationRefused"));
            let mut tagged = odd.clone();
            tagged.lorentz_scheme = UvLorentzScheme::Bmhv(BmhvSchemeSettings::default());
            gammalooprs::uv::lorentz::admit_direct_normalisation(&tagged).expect("the tagged method");
        }
        gammalooprs::uv::lorentz::admit_direct_normalisation(&settings).expect("MSbar and -1");
        Ok(())
    }

    /// A direct run CREATES its records file, its journal and its group file, so each of them that already exists,
    /// in every form, is refused by name (`DirectRecordsExist`) before anything is written: an empty file (before: a
    /// direct run appended to it), a file, a hard link, a symbolic link to a file, a dangling symbolic link, a
    /// directory; the journal path alone; the group path alone; a group path equal to the records path or to the
    /// journal path, also through an alias of the directory. Nothing is created beside the refused path and the
    /// refused entry is unchanged.
    #[test]
    fn a_direct_run_refuses_every_existing_path_before_writing() -> Result<()> {
        let (model, graphs, settings) = direct_fixture()?;
        let graphs: Vec<&Graph> = graphs.iter().collect();
        let directory = tempfile::tempdir()?;
        let root = directory.path();
        let other = root.join("other.jsonl");
        fs::write(&other, "{\"id\":\"x\"}\n")?;
        let alias = root.join("alias");
        std::os::unix::fs::symlink(root, &alias)?;
        let forms: Vec<(&str, Box<dyn Fn(&Path) -> std::io::Result<()>>)> = vec![
            ("an empty file", Box::new(|path| fs::write(path, ""))),
            ("a file", Box::new(|path| fs::write(path, "{\"id\":\"g\"}\n"))),
            ("a hard link", Box::new(|path| fs::hard_link(&other, path))),
            ("a symbolic link to a file", Box::new(|path| std::os::unix::fs::symlink(&other, path))),
            ("a dangling symbolic link", Box::new(|path| std::os::unix::fs::symlink(root.join("absent"), path))),
            ("a directory", Box::new(|path| fs::create_dir(path))),
        ];
        let refused = |records: &Path, group: Option<PathBuf>, what: &str| -> Result<()> {
            let error = write_records(records, &direct_options(group.map(|group| (group, None))), &model, &graphs,
                &settings, not_evaluated)
            .expect_err(what);
            assert!(format!("{error:#}").contains("DirectRecordsExist"), "{what}: {error:#}");
            Ok(())
        };
        for (index, (what, make)) in forms.iter().enumerate() {
            // the records path in each form
            let records = root.join(format!("records_{index}.jsonl"));
            make(&records)?;
            let before = fs::symlink_metadata(&records)?;
            refused(&records, None, what)?;
            assert!(!journal_path(&records).exists(), "{what}: a journal was created");
            let after = fs::symlink_metadata(&records)?;
            assert_eq!((before.len(), before.file_type()), (after.len(), after.file_type()), "{what}: changed");
            // the journal path in each form, the records path absent
            let records = root.join(format!("journal_{index}.jsonl"));
            make(&journal_path(&records))?;
            refused(&records, None, &format!("the journal as {what}"))?;
            assert!(fs::symlink_metadata(&records).is_err(), "the journal as {what}: a records file was created");
            // the group path in each form
            let records = root.join(format!("group_{index}.jsonl"));
            let group = root.join(format!("group_{index}.json"));
            make(&group)?;
            refused(&records, Some(group), &format!("the group file as {what}"))?;
            assert!(fs::symlink_metadata(&records).is_err(), "the group as {what}: a records file was created");
            assert!(!journal_path(&records).exists(), "the group as {what}: a journal was created");
        }
        // a group path that names the records file or the journal, also through an alias of the directory
        let records = root.join("same.jsonl");
        for (what, group) in [
            ("the records path", records.clone()),
            ("the journal path", journal_path(&records)),
            ("the records path through an alias", alias.join("same.jsonl")),
            ("the journal path through an alias", journal_path(&alias.join("same.jsonl"))),
        ] {
            refused(&records, Some(group), &format!("a group path equal to {what}"))?;
            assert!(fs::symlink_metadata(&records).is_err() && !journal_path(&records).exists(), "{what}: created");
        }
        Ok(())
    }

    /// The three outputs of a run of the tagged method are three files. A group path that names the records file or the
    /// journal, also through an alias of the directory or a link, is refused before a graph is evaluated and before
    /// anything is written: written last, the group would take the place of the other. With three files each has its own.
    #[test]
    fn a_tagged_run_refuses_two_outputs_in_one_file() -> Result<()> {
        let (model, graphs, _) = direct_fixture()?;
        let settings = crate::commands::compare_records::bmhv_settings();
        let graphs: Vec<&Graph> = graphs.iter().collect();
        let directory = tempfile::tempdir()?;
        let root = directory.path();
        let alias = root.join("alias");
        std::os::unix::fs::symlink(root, &alias)?;
        let records = root.join("records.jsonl");
        let journal = journal_path(&records);
        let refused = |group: PathBuf, resume: bool, what: &str| {
            let options = RecordOptions { resume, ..direct_options(Some((group, None))) };
            let error = write_records(&records, &options, &model, &graphs, &settings, |_, _, _, _, _| {
                panic!("{what}: a graph was evaluated")
            })
            .expect_err(what);
            assert!(format!("{error:#}").contains("OutputsNotDistinct"), "{what}: {error:#}");
        };
        for (what, group) in [
            ("the records path", records.clone()),
            ("the journal path", journal.clone()),
            ("the records path through an alias", alias.join("records.jsonl")),
            ("the journal path through an alias", journal_path(&alias.join("records.jsonl"))),
        ] {
            refused(group, false, what);
            assert!(!records.exists() && !journal.exists(), "{what}: created");
        }

        let group = root.join("group.json");
        let options = direct_options(Some((group.clone(), None)));
        let ended = write_records(&records, &options, &model, &graphs, &settings, evaluate_forest_with_depth)?;
        assert_eq!(ended, None);
        let ids: Vec<String> = graphs.iter().map(|graph| graph.name.to_string()).collect();
        write_group_record(&records, &group, &ids, None, &settings, &model)?;
        assert_eq!(lines(&records).len(), 1);
        assert_eq!(events(&lines(&journal)), ["begin", "started", "done", "finished"]);
        assert_eq!(lines(&group)[0]["graphs"].as_array().map(Vec::len), Some(1));

        // links to the files of an earlier run
        let (link, second) = (root.join("link.json"), root.join("second.json"));
        std::os::unix::fs::symlink(&records, &link)?;
        fs::hard_link(&journal, &second)?;
        let before = [fs::read(&records)?, fs::read(&journal)?];
        refused(link, true, "a link to the records file");
        refused(second, true, "a second name of the journal");
        assert_eq!([fs::read(&records)?, fs::read(&journal)?], before);
        Ok(())
    }

    /// A link to a file that is not there yet names no file that could be compared, and the run itself would make it: a
    /// group link to the records file, a records link to the journal. It is refused by name before a graph is evaluated,
    /// with `--resume` too, and nothing is written.
    #[test]
    fn a_tagged_run_refuses_a_link_without_a_target() -> Result<()> {
        let (model, graphs, _) = direct_fixture()?;
        let settings = crate::commands::compare_records::bmhv_settings();
        let graphs: Vec<&Graph> = graphs.iter().collect();
        for resume in [false, true] {
            for (link, target) in [("group.json", "records.jsonl"), ("records.jsonl", "records.jsonl.journal")] {
                let what = format!("{link} to {target}, resume {resume}");
                let directory = tempfile::tempdir()?;
                let root = directory.path();
                let records = root.join("records.jsonl");
                assert_eq!(journal_path(&records), root.join("records.jsonl.journal"));
                std::os::unix::fs::symlink(target, root.join(link))?;
                let group = (link == "group.json").then(|| (root.join(link), None));
                let options = RecordOptions { resume, ..direct_options(group) };
                let error = write_records(&records, &options, &model, &graphs, &settings, |_, _, _, _, _| {
                    panic!("{what}: a graph was evaluated")
                })
                .expect_err(&what);
                let error = format!("{error:#}");
                assert!(error.contains("OutputsNotDistinct"), "{what}: {error}");
                assert!(error.contains("is a link without a target"), "{what}: {error}");
                assert!(!root.join(target).exists(), "{what}: the target was made");
                assert_eq!(fs::read_dir(root)?.count(), 1, "{what}: a file was made");
            }
        }
        Ok(())
    }

    /// The check of a log knows a warning by its first 96 characters. That of an early closed trace has the name of the
    /// refusal there, and neither the graph nor the data: other graphs are one kind, another refusal is another kind.
    #[test]
    fn the_warning_of_an_early_trace_has_its_refusal_as_its_kind() -> Result<()> {
        let directory = tempfile::tempdir()?;
        let log = directory.path().join("run.log");
        let module = "@gammalooprs::uv::index_guards::early_traces";
        let mut text = String::new();
        for (refusal, data, graph) in [
            ("WordInScalarData", "the data of F hold a word", "GL01"),
            ("WordInScalarData", "the data of G hold another word", "a_graph"),
            ("IndexInScalarData", "the data of F hold an index", "GL01"),
            ("Io", "a short name", "GL01"),
            ("Io", "another text", "GL02"),
        ] {
            let message = early_traces::warning(refusal, &data, graph);
            assert!(message.ends_with(&format!("graph '{graph}'")), "{message}");
            text += &format!("[2026-01-01 08:00:00.000] {module} WARNING : {message}\n");
        }
        fs::write(&log, text)?;
        let kinds = crate::commands::compare_records::warning_kinds(&log)?;
        assert_eq!(kinds.values().copied().collect::<Vec<usize>>(), [1_usize, 2, 2], "{kinds:?}");
        for (refusal, lines) in [("IndexInScalarData", 1_usize), ("Io", 2), ("WordInScalarData", 2)] {
            let start = format!("{module} early closed traces, {refusal}: ");
            let found: Vec<usize> =
                kinds.iter().filter(|(kind, _)| kind.starts_with(&start)).map(|(_, lines)| *lines).collect();
            assert_eq!(found, [lines], "{refusal}: {kinds:?}");
        }
        Ok(())
    }

    /// A limit that the manual states: a run with `--resume` knows a graph by its name. The graph with twice the
    /// coefficient has twice the value in a run of its own, and under the old name it is skipped and the old record stays.
    /// The journal names the file of a graph, and `--resume` does not compare it.
    #[test]
    fn a_resumed_run_knows_a_graph_by_its_name_alone() -> Result<()> {
        let (model, graphs, _) = direct_fixture()?;
        let settings = crate::commands::compare_records::bmhv_settings();
        let mut double = graphs[0].clone();
        double.global_prefactor.num = &double.global_prefactor.num * 2;
        let directory = tempfile::tempdir()?;
        let run = |name: &str, graph: &Graph, resume: bool| -> Result<(Option<GraphEnd>, Vec<Value>)> {
            let path = directory.path().join(name);
            let options = RecordOptions { resume, ..direct_options(None) };
            let ended = write_records(&path, &options, &model, &[graph], &settings, evaluate_forest_with_depth)?;
            Ok((ended, lines(&path)))
        };
        let (ended, old) = run("records.jsonl", &graphs[0], false)?;
        assert_eq!((ended, old.len()), (None, 1));
        let (_, new) = run("double.jsonl", &double, false)?;
        assert_eq!((&old[0]["status"], &new[0]["status"]), (&json!("ok"), &json!("ok")));
        assert_eq!(old[0]["id"], new[0]["id"]);
        assert_ne!(old[0]["keys"], new[0]["keys"], "twice the coefficient, another value");
        let (ended, after) = run("records.jsonl", &double, true)?;
        assert_eq!((ended, &after), (None, &old));
        Ok(())
    }

    /// The `started` line names the bytes that were read, also when the file is another one by then. A graph that came
    /// from no file has `null` there.
    #[test]
    fn the_journal_names_the_graph_file_that_was_read() -> Result<()> {
        let (model, _, settings) = direct_fixture()?;
        let directory = tempfile::tempdir()?;
        let dots = directory.path().join("dots");
        fs::create_dir(&dots)?;
        let file = dots.join("graph.dot");
        let source = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/resources/renormalize_records/toy_one_loop/toy_child_1l_o1_0.dot");
        let text = fs::read(source)?;
        fs::write(&file, &text)?;
        let from_file = Import::load_graphs(&file, &model)?.remove(0);
        let from_folder = Import::load_graphs(&dots, &model)?.remove(0);
        fs::write(&file, "another text")?;
        let mut from_no_file = from_file.clone();
        from_no_file.file_digest = Default::default();
        let sha256 = json!(feynkit_renorm::group_graphs::sha256_hex(&text));
        for (name, graph, expected) in [
            ("file", from_file, &sha256),
            ("folder", from_folder, &sha256),
            ("none", from_no_file, &Value::Null),
        ] {
            let records = directory.path().join(format!("{name}.jsonl"));
            write_records(
                &records,
                &direct_options(None),
                &model,
                &[&graph],
                &settings,
                not_evaluated,
            )?;
            let journal = lines(&journal_path(&records));
            let started: Vec<_> = journal
                .iter()
                .filter(|line| line["event"] == "started")
                .collect();
            assert_eq!(started.len(), 1, "{name}");
            assert_eq!(
                started[0].get("graph_file_sha256"),
                Some(expected),
                "{name}"
            );
        }
        assert_eq!(capabilities()["graph_file_sha256"], true);
        Ok(())
    }

    /// Two direct runs racing on one absent records path through two aliases of its directory: exactly one
    /// creates the files and runs, the other is refused (`DirectRecordsExist`) and writes nothing. Before: both
    /// appended to one inode through two pathname-derived journals.
    /// A control: it passes too if a run goes on behind a graph without a value.
    #[test]
    fn two_direct_runs_racing_on_one_path_one_creates_it() -> Result<()> {
        let directory = tempfile::tempdir()?;
        let root = directory.path().to_path_buf();
        let alias = directory.path().join("alias");
        std::os::unix::fs::symlink(&root, &alias)?;
        let barrier = std::sync::Barrier::new(2);
        let outcomes: Vec<std::result::Result<Option<GraphEnd>, String>> = thread::scope(|scope| {
            let runs: Vec<_> = [root.join("records.jsonl"), alias.join("records.jsonl")]
                .into_iter()
                .map(|path| {
                    let barrier = &barrier;
                    scope.spawn(move || {
                        let (model, graphs, settings) = direct_fixture().map_err(|error| error.to_string())?;
                        let graphs: Vec<&Graph> = graphs.iter().collect();
                        barrier.wait();
                        let options = direct_options(None);
                        write_records(
                            &path,
                            &options,
                            &model,
                            &graphs,
                            &settings,
                            evaluate_forest_with_depth,
                        )
                        .map_err(|error| format!("{error:#}"))
                    })
                })
                .collect();
            runs.into_iter().map(|run| run.join().unwrap()).collect()
        });
        let complete = outcomes.iter().filter(|outcome| matches!(outcome, Ok(None)));
        assert_eq!(complete.count(), 1, "{outcomes:?}");
        let refused = outcomes.iter().find_map(|outcome| outcome.as_ref().err()).expect("one refusal");
        assert!(refused.contains("DirectRecordsExist"), "{refused}");
        assert_eq!(lines(&root.join("records.jsonl")).len(), 1, "one run's one record");
        let journal = lines(&journal_path(&root.join("records.jsonl")));
        assert_eq!(journal.iter().filter(|line| line["event"] == "begin").count(), 1, "one run's journal");
        direct_completion::verify_direct_completion(&root.join("records.jsonl")).map_err(|error| eyre!(error))?;
        Ok(())
    }

    /// Completion is a bound `finished` line, checked by ONE function. A reader during the run (here: the evaluation
    /// of each graph) is refused (`DirectRunNotFinished`); a reader after the `finished` line passes, with the digest
    /// and the length of exactly the bytes the run wrote. Then refused by name: a line appended to the records file
    /// (a second writer), a record edited, a journal line after `finished`, a legacy journal whose `finished` line
    /// has no binding, and an archive of an older build (`.stopped.jsonl`, no journal). Nothing of the run is
    /// renamed: the journal's last line is the `finished` line, its records file in place.
    /// A control: it passes too if a run goes on behind a graph without a value.
    #[test]
    fn a_reader_before_the_finished_line_fails_and_after_it_passes() -> Result<()> {
        let (model, graphs, settings) = direct_fixture()?;
        let mut second = graphs[0].clone();
        second.name = format!("{}_second", second.name);
        let graphs: Vec<&Graph> = vec![&graphs[0], &second];
        let directory = tempfile::tempdir()?;
        let records = directory.path().join("records.jsonl");
        let during = std::sync::Mutex::new(Vec::new());
        let ended = write_records(
            &records,
            &direct_options(None),
            &model,
            &graphs,
            &settings,
            |graph, model, settings, request, margin| {
                during.lock().unwrap().push(direct_completion::verify_direct_completion(&records));
                evaluate_forest_with_depth(graph, model, settings, request, margin)
            },
        )?;
        assert_eq!(ended, None);
        let during = during.into_inner().unwrap();
        assert_eq!(during.len(), 2, "one attempt of each of two graphs");
        for refusal in &during {
            let refusal = refusal.as_ref().expect_err("a reader during the run").to_string();
            assert!(refusal.starts_with("DirectRunNotFinished"), "{refusal}");
        }
        let completion = direct_completion::verify_direct_completion(&records).map_err(|error| eyre!(error))?;
        let bytes = fs::read(&records)?;
        assert_eq!(completion.records_bytes, bytes.len() as u64);
        assert_eq!(completion.records_sha256, feynkit_renorm::group_graphs::sha256_hex(&bytes));
        let journal = lines(&journal_path(&records));
        assert_eq!(journal.last().unwrap(), &completion.finished, "the finished line is the journal's last");
        // The journal's FIRST line is the begin line naming the direct method, the one line every reader decides the
        // file's scheme from
        assert_eq!((&journal[0]["event"], &journal[0][LORENTZ_SCHEME]), (&json!("begin"), &json!(DIRECT_SCHEME)));
        assert_eq!(direct_completion::records_scheme(&records), Ok(RecordsScheme::Direct));
        assert_eq!(completion.finished["ok"], 2);
        let two = json!({"no_flagged_group": 2, "flagged_all_resolved": 0, "unresolved": 0});
        assert_eq!(completion.finished["direct_constants"], two);
        assert_eq!(lines(&records).len(), 2);
        let refused = |what: &str, edit: &dyn Fn(&Path)| {
            let copy = directory.path().join(format!("{}.jsonl", what.replace(' ', "_")));
            fs::copy(&records, &copy).unwrap();
            fs::copy(journal_path(&records), journal_path(&copy)).unwrap();
            edit(&copy);
            let refusal = direct_completion::verify_direct_completion(&copy).expect_err(what).to_string();
            assert!(refusal.starts_with("DirectRunNotFinished"), "{what}: {refusal}");
        };
        let append = |path: &Path, text: &str| {
            let mut file = OpenOptions::new().append(true).open(path).unwrap();
            file.write_all(text.as_bytes()).unwrap();
        };
        refused("a line appended", &|copy| {
            append(copy, &(serde_json::to_string(&lines(copy)[0]).unwrap() + "\n"))
        });
        refused("a record edited", &|copy| {
            let text = fs::read_to_string(copy).unwrap().replacen("\"ok\"", "\"failed\"", 1);
            fs::write(copy, text).unwrap();
        });
        refused("a journal line after finished", &|copy| append(&journal_path(copy), "{\"event\":\"started\"}\n"));
        refused("a legacy finished line", &|copy| {
            let mut journal = lines(&journal_path(copy));
            let last = journal.last_mut().unwrap().as_object_mut().unwrap();
            last.remove(RECORDS_SHA256);
            last.remove(RECORDS_BYTES);
            let text: String = journal.iter().map(|line| serde_json::to_string(line).unwrap() + "\n").collect();
            fs::write(journal_path(copy), text).unwrap();
        });
        let archive = directory.path().join("records.stopped.jsonl");
        fs::copy(&records, &archive)?;
        let refusal = direct_completion::verify_direct_completion(&archive).expect_err("an archive").to_string();
        assert!(refusal.starts_with("DirectRunNotFinished"), "{refusal}");
        Ok(())
    }

    /// A direct run with `--group-record` and a writer error: the group file is written from the run's OWN records
    /// before the `finished` line, which binds it; the public sum of the verified records file gives the same
    /// document. A group that fails (here: an order below its graph's loops) gives NO `finished` line: the
    /// run is void, its journal's last line `stopped` with `void: true` and the counts, its files left in place. A
    /// writer error after a complete record (here: the engine's direct readout missing on the second graph) gives
    /// `stopped` with the counts of the records written so far, one complete record: the counts are not lost. A
    /// control: it passes too if a run goes on behind a graph without a value.
    #[test]
    fn a_direct_group_or_writer_failure_leaves_a_void_run() -> Result<()> {
        let (model, graphs, settings) = direct_fixture()?;
        let mut second = graphs[0].clone();
        second.name = format!("{}_second", second.name);
        let directory = tempfile::tempdir()?;
        let root = directory.path();
        let cached: std::sync::Mutex<Option<ForestEvaluation>> = std::sync::Mutex::new(None);
        let evaluate = |graph: &mut Graph, model: &Model, settings: &UVgenerationSettings, request: &ForestRequest,
                        margin: u32|
         -> eyre::Result<ForestEvaluation> {
            let mut cached = cached.lock().unwrap();
            if cached.is_none() {
                *cached = Some(evaluate_forest_with_depth(graph, model, settings, request, margin)?);
            }
            let mut evaluation = cached.clone().unwrap();
            if graph.name.ends_with("_second") {
                evaluation.direct = None;
            }
            Ok(evaluation)
        };
        // the group of one complete graph, bound by the finished line
        let records = root.join("records.jsonl");
        let group = root.join("group.json");
        write_records(&records, &direct_options(Some((group.clone(), Some(1)))), &model, &[&graphs[0]], &settings,
            &evaluate)?;
        let completion = direct_completion::verify_direct_completion(&records).map_err(|error| eyre!(error))?;
        let (bound_group, sha256) = completion.group.clone().expect("the group binding");
        assert_eq!(bound_group, fs::canonicalize(&group)?);
        assert_eq!(sha256, feynkit_renorm::group_graphs::sha256_hex(&fs::read(&group)?));
        assert_eq!(completion.finished["direct_constants"]["no_flagged_group"], 1);
        let document: Value = serde_json::from_str(&fs::read_to_string(&group)?)?;
        assert_eq!(group_sum_of_records(&records, Some(1), &settings, &model)?.document(), document);
        // the public sum refuses the raw direct record itself
        let record = lines(&records).remove(0);
        let error = group_sum(&[&record], Some(1), &settings, &model).err().expect("a raw direct member");
        assert!(format!("{error:#}").contains("DirectRunNotFinished"), "{error:#}");
        // a group that fails: no finished line
        let records = root.join("failed.jsonl");
        let group = Some((root.join("failed.json"), Some(0)));
        let error = write_records(
            &records,
            &direct_options(group),
            &model,
            &[&graphs[0]],
            &settings,
            &evaluate,
        )
        .expect_err("a group of order 0 with a graph of one loop");
        assert!(format!("{error:#}").contains("no group record"), "{error:#}");
        let journal = lines(&journal_path(&records));
        assert!(journal.iter().all(|line| line["event"] != "finished"), "no finished line");
        let stopped = journal.last().unwrap();
        assert_eq!((&stopped["event"], &stopped["void"]), (&json!("stopped"), &json!(true)), "{stopped}");
        assert_eq!(lines(&records).len(), 1, "the records file stays");
        assert!(root.join("failed.json").exists(), "the group file stays");
        assert!(direct_completion::verify_direct_completion(&records).is_err());
        // a writer error after a complete record
        let records = root.join("error.jsonl");
        let error = write_records(&records, &direct_options(None), &model, &[&graphs[0], &second], &settings,
            &evaluate)
        .expect_err("a record without the direct readout");
        assert!(format!("{error:#}").contains("without the direct readout"), "{error:#}");
        let stopped = lines(&journal_path(&records)).pop().unwrap();
        assert_eq!(stopped["event"], "stopped");
        assert_eq!(stopped["void"], true);
        assert_eq!(stopped["reason"], "error");
        let one = json!({"no_flagged_group": 1, "flagged_all_resolved": 0, "unresolved": 0});
        assert_eq!(stopped["direct_constants"], one);
        assert_eq!(lines(&records).len(), 1, "the complete record stays in place");
        let refusal = direct_completion::verify_direct_completion(&records).expect_err("a void run").to_string();
        assert!(refusal.contains("'stopped'"), "{refusal}");
        Ok(())
    }

    /// The watchdog's stop of a direct run: the timed-out record, the `done` line and the `stopped` line are each
    /// attempted whatever happened before; with the records file unwritable the journal still ends with `stopped`,
    /// `void: true` and the counts of the records written before the graph in flight (nonzero here).
    #[test]
    fn a_direct_stop_writes_each_line_whatever_failed_before() -> Result<()> {
        let directory = tempfile::tempdir()?;
        let records_path = directory.path().join("records.jsonl");
        fs::write(&records_path, "")?;
        let mut records = File::open(&records_path)?;
        let journal_path = directory.path().join("records.jsonl.journal");
        let mut journal = OpenOptions::new().create_new(true).append(true).open(&journal_path)?;
        let counts = json!({"no_flagged_group": 2, "flagged_all_resolved": 0, "unresolved": 1});
        let mut stopped = json!({"event": "stopped", "reason": "wall limit", "id": "g"});
        let failures = write_direct_stop(
            &mut records,
            &mut journal,
            &json!({"id": "g", "status": "timed_out"}),
            &json!({"event": "done", "id": "g", "status": "timed_out"}),
            &mut stopped,
            &DirectStop { counts: counts.clone() },
        );
        assert_eq!(failures.len(), 1, "the record alone fails: {failures:?}");
        let journal = lines(&journal_path);
        assert_eq!(journal.len(), 2);
        assert_eq!(journal[0]["event"], "done");
        assert_eq!(journal[1]["event"], "stopped");
        assert_eq!(journal[1]["void"], true);
        assert_eq!(journal[1]["direct_constants"], counts);
        assert_eq!(fs::read_to_string(&records_path)?, "", "nothing moved, nothing written");
        Ok(())
    }
}
