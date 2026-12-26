//! The GROUPS back-end of the driver: the order-2 step over the groups of the
//! plan (`gamma5-twoloop-plan/1`, written by `feynkit-group-graphs plan`),
//! each group (one component tuple of external legs) renormalised by the
//! ENGINE (the `gammaloop` binary, a run input that is replaced later) in one
//! process, or in CHUNKS of graphs for a giant group.
//!
//! ```toml
//! [inputs]
//! plan = "plan.json"                  # the plan (its groups, counts and chunk rule)
//! rules = "model_order2_minimal.json" # the Feynman-rule model file of the graphs and of the engine (not `model`:
//!                                     # the driver gives that name to RUN/models/order<l>.model)
//! settings = "settings.toml"          # the engine's settings
//! engine = "/path/to/gammaloop"       # the engine binary (its sha256 is in every input hash)
//!
//! [backend]
//! name = "groups"
//! order = 2                           # REQUIRED (no default): the run's loop order; refused when missing
//! max_graphs_per_chunk = 5000         # must be the plan's
//! groups = ["B_gh_B__B_gh_B", "W_W_W_W__W1_W1_W1_W1#0"]  # optional: a named selection ...
//! selection_reason = "rehearsal"      # ... with its reason (required with `groups`)
//! engine_options = ["--loop-momentum-rule", "on", "--alias-loop-coefficients", "on"]
//!
//! [limits] # operations, never part of an identity or a work path:
//! engine_wall_limit_s = 5400.0        # the engine's `--wall-limit`, appended to its command line at invocation
//! barrier_memory_max_mb = 32000.0     # ceiling of the engine run that sums a chunked group at the barrier
//! ```
//!
//! - ONE UNIT PER CHUNK (`<group id>#<k>`, the driver's chunks hold one unit:
//!   `run.max_units_per_chunk = 1`); a group of at most `max_graphs_per_chunk`
//!   graphs is one chunk. The chunk rule is the plan's
//!   (`feynkit_renorm::group_plan::chunk_bounds` on the graph ids sorted).
//!   `groups` may name a group (all its chunks) or one chunk of it
//!   (`<id>#<k>`): a group of which not every chunk is selected is never
//!   summed (PARTIAL in the barrier's notes).
//! - The graphs of a group are generated natively once per run into
//!   `RUN/dots/<group id>/` (`feynkit_renorm::group_graphs`, the plan's
//!   selection rules, graphs named by the class), under an exclusive lock;
//!   their number must be the plan's count (else the unit is an error).
//! - A unit runs the engine over its chunk's graphs in
//!   `RUN/work/<group id>/c<k>-<hash>` (the hash covers the engine, model,
//!   settings, the science's options and graph ids: a changed input never
//!   resumes another's records; the wall limit is not in it), with `--resume` (a unit killed half-way continues from its
//!   records) and `--group-record`. The child gets `PR_SET_PDEATHSIG`
//!   (it dies with its worker), the worker's NUMA binding and the drive's
//!   memory slice; the driver's RSS guard sees the engine (it measures the
//!   worker's own scope, `driver::scope_anon_mb`) and applies the lane's guard
//!   or the unit's ceiling. An engine killed by a signal (the slice's OOM
//!   killer, an operator) ends the worker (abort), so
//!   that the DRIVER's crash rules apply (re-queued once, then the heavy lane
//!   alone, then quarantined); a re-run resumes from the chunk's records. CPU seconds are the kernel's:
//!   `/proc/<pid>/stat` while it runs, `wait4`'s rusage at its end.
//! - Live files `RUN/live/<unit>.<pid>.json` (every few seconds while the engine
//!   runs) and the ledger `RUN/ledger/node<k>.w<i>.jsonl` (one line per engine
//!   process at its end) feed the status file (`groups-status`).
//! - A chunk is `Values` only if EVERY graph of it has an `ok` record and the
//!   chunk's group record lists exactly its graphs; a graph `refused` makes
//!   the unit `Refused` naming the graph, any other status an `Error` naming
//!   it (never dropped, never assumed zero).
//! - The BARRIER sums each group whose chunks are all `Values`: one chunk: its
//!   group record; several: the ENGINE's own group sum (`renormalize
//!   --resume --group-record` over all graphs of the group with the
//!   concatenated per-graph records of its chunks: every graph is skipped as
//!   recorded and the record is the engine's `group_sum` of the union),
//!   written to `merged/<phase>/groups/<group id>.json`.
//!
//! The rows a unit returns are the keys of its chunk's group record (raw
//! Symbolica text); the driver's own class sums of them are exact sums but
//! not in the scheme's canonical form: the group records of the barrier are
//! the result.

use std::collections::{BTreeMap, BTreeSet};
use std::io::{Read, Seek, SeekFrom};
use std::os::unix::process::CommandExt;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Condvar, Mutex, PoisonError};
use std::time::{Duration, Instant};

use eyre::{Result, WrapErr, eyre};
use feynkit_renorm::group_graphs::{GroupRequest, Legs, Scheme, for_each_graph_streamed_cut, sha256_hex};
use feynkit_renorm::group_plan::vertex_cut::VertexCut;
use feynkit_renorm::group_plan::{PLAN_FORMAT, chunk_bounds};
use gammaloop_renorm::backend::{
    Backend, BackendFactory, BarrierContext, BarrierOutcome, DeltaStore, OrderContext, PhaseSpec,
    PlanContext, Row, UnitEvaluator, UnitFailure, UnitOutcome, UnitSpec, WorkerContext,
};
use gammaloop_renorm::config::{RunConfig, WorkerSection};
use gammaloop_renorm::fsutil::{append_line, create_exclusive, utc_stamp, write_atomic};
use gammaloop_renorm::packed::source::ExternalSpace;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use symbolica::atom::AtomCore;

/// The phase of the groups run.
pub const PHASE: &str = "o2.groups";

/// The run inputs every unit reads.
pub const UNIT_INPUTS: [&str; 4] = ["engine", "plan", "rules", "settings"];

/// Factory of the groups back-end.
pub struct GroupsFactory;

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct GroupsConfig {
    name: String,
    /// REQUIRED: a config that names no order is refused by serde ("missing field `order`"); it was read as 2
    /// (exact integers, targeted port, guard 3).
    order: u32,
    max_graphs_per_chunk: usize,
    /// A named selection of groups (`<id>`) or chunks (`<id>#<k>`).
    #[serde(default)]
    groups: Option<Vec<String>>,
    #[serde(default)]
    selection_reason: Option<String>,
    /// The engine's options (science): never its wall limit, which is the
    /// operations value `[limits] engine_wall_limit_s` (refused here).
    #[serde(default = "default_options")]
    engine_options: Vec<String>,
    /// The assumed time per graph for the claims' staleness only (never for
    /// admission: units are `assumed`). One of the plan's estimates: it sets
    /// the units' predicted time in the manifest (science).
    #[serde(default = "per_graph")]
    assumed_s_per_graph: f64,
    /// THE MULTIPLET ROUTE's row form (`crate::multiplet::ROW_FORMS`): set exactly when the model has an
    /// index-model block and the plan is `/3` (`crate::multiplet::route`); absent on the component route.
    #[serde(default)]
    row_form: Option<String>,
    /// The second decider's side file `{path, sha256}`, given to every `contract` call of a multiplet run and frozen
    /// as `second_verdicts_sha256` (`crate::multiplet::with_pins`); absent: as before.
    #[serde(default)]
    second_verdicts: Option<crate::multiplet::SecondVerdictsPin>,
    /// The seed source `{source_run, unseeded_units}` of the seed route (B) (`crate::multiplet::admit_seed`: a seeded
    /// unit replays the admitted records and journal and runs no engine: `unseeded_units` the expected list of the
    /// units the source did not seal, which run the engine, checked against the sealed partition,
    /// `crate::multiplet::seal_seed_partition`); absent: as before.
    #[serde(default)]
    seed: Option<crate::multiplet::SeedPin>,
    /// `true` declares a CONTROL run, whose engine switches may hold any value the engine admits (Off/Shadow and every
    /// diagnostic setting run on the controls only); absent (`false`): a production run, admitted only with the
    /// engine's production defaults (`crate::multiplet::with_engine_switches`). Not written when false, so a run
    /// without it projects as before.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    control_switches: bool,
    /// The run's pre-use model admission record `{path, sha256}` (`crate::multiplet::ModelAdmissionPin`), required
    /// for a new symbolic run at an order above the sealed ones and refused elsewhere
    /// (`crate::multiplet::with_model_admission`); absent: as before (not written, so a run without it projects as
    /// before).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    model_admission: Option<crate::multiplet::ModelAdmissionPin>,
    /// `0` declares a run of the graphs without a counterterm vertex. Stated here AND in the plan's header
    /// (`crate::multiplet::RunPins::vertex_cut`: another cut is refused), on the multiplet route only; absent: every
    /// graph (not written, so a run without it projects as before).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    max_vertex_loop_order: Option<u64>,
    /// `1` declares the complementary run: every graph with a counterterm vertex. The rules of `max_vertex_loop_order`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    min_vertex_loop_order: Option<u64>,
}

impl GroupsConfig {
    /// Run control's pins of the run (the pre-use record and the config's order).
    fn pins(&self) -> Result<crate::multiplet::RunPins> {
        Ok(crate::multiplet::RunPins {
            second_verdicts: self.second_verdicts.clone(),
            seed: self.seed.clone(),
            control_switches: self.control_switches,
            model_admission: self.model_admission.clone(),
            run_order: Some(self.order),
            vertex_cut: self.vertex_cut()?,
        })
    }

    /// The vertex cut the config states.
    fn vertex_cut(&self) -> Result<VertexCut> {
        VertexCut::of_numbers(self.max_vertex_loop_order, self.min_vertex_loop_order).map_err(|e| eyre!("[backend]: {e}"))
    }
}

/// The science engine options of a run directory (seed admission (A), `crate::multiplet::admit_seed`): its
/// `config.toml`'s `[backend] engine_options` through the factory's own [`science_options`] (the tokens that run,
/// the default when absent), so two runs are compared on what ran.
///
/// # Errors
///
/// The config unreadable, its `[backend]` not the groups back-end's, options the factory refuses, or a vertex cut:
/// there the options depend on the class (`crate::multiplet::options_of_unit`).
pub(crate) fn engine_options_of_run(run_dir: &Path) -> Result<Vec<String>> {
    let cfg = gammaloop_renorm::config::RunConfig::load(run_dir)?;
    let gc: GroupsConfig = toml::Value::Table(cfg.backend.clone())
        .try_into()
        .wrap_err("[backend] of the groups back-end")?;
    let cut = gc.vertex_cut()?;
    if cut.is_cut() {
        return Err(eyre!("a run under a vertex cut ({}) has no one list of options for all classes", cut.describe()));
    }
    science_options(&gc.engine_options)
}

fn per_graph() -> f64 {
    5.0
}
fn default_options() -> Vec<String> {
    [
        "--loop-momentum-rule",
        "on",
        "--alias-loop-coefficients",
        "on",
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect()
}

impl BackendFactory for GroupsFactory {
    fn name(&self) -> &str {
        "groups"
    }
    fn create(&self, config: &toml::Table, run_dir: &Path) -> Result<Box<dyn Backend>> {
        let groups = Groups::of_config(config)?;
        if groups.cfg.vertex_cut()?.is_cut() {
            refuse_other_worker_env(&RunConfig::load(run_dir)?.workers)?;
        }
        Ok(Box::new(groups))
    }
}

impl Groups {
    /// The back-end of `[backend]`, for a reader of a run (the status, the gate). What computes takes
    /// [`GroupsFactory::create`], which under a vertex cut looks at the environment of the workers as well.
    ///
    /// # Errors
    ///
    /// A key or a value of the table that the back-end does not take.
    pub(crate) fn of_config(config: &toml::Table) -> Result<Self> {
        let cfg: GroupsConfig = toml::Value::Table(config.clone())
            .try_into()
            .wrap_err("[backend] of the groups back-end")?;
        if cfg.max_graphs_per_chunk == 0 {
            return Err(eyre!("[backend] max_graphs_per_chunk must be at least 1"));
        }
        let reason = cfg.selection_reason.as_deref().map(str::trim).unwrap_or("");
        match (&cfg.groups, reason.is_empty()) {
            (Some(_), true) => {
                return Err(eyre!(
                    "[backend] a named selection of groups needs its selection_reason (refused)"
                ));
            }
            (None, false) => {
                return Err(eyre!(
                    "[backend] selection_reason is given without a selection (refused)"
                ));
            }
            _ => {}
        }
        if cfg.vertex_cut()?.is_cut() && cfg.row_form.is_none() {
            return Err(eyre!(
                "[backend] max_vertex_loop_order and min_vertex_loop_order are options of the multiplet route (row_form, plan /3): refused"
            ));
        }
        if cfg.vertex_cut()?.is_cut() && cfg.seed.is_some() {
            return Err(eyre!("[backend] a seed under a vertex cut: not supported (refused)"));
        }
        let mut cfg = cfg;
        // the engine's science options: the tokens that will run, from the closed table
        cfg.engine_options = science_options(&cfg.engine_options)?;
        Ok(Groups { cfg })
    }
}

/// The value an engine flag takes, AS THE ENGINE DECLARES IT (`gammaloop-api/src/commands/renormalize.rs`, struct
/// `Renormalize`): a value the engine cannot parse is refused at the factory.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum OptionKind {
    /// A presence flag (`bool`, `default_value_t = false`): no value.
    Flag,
    /// `on` or `off` (`Option<bool>` through the engine's `on_off`).
    OnOff,
    /// A decimal integer of the engine's `Option<u32>`: 0 to 4294967295 (printed canonically: `007` is `7`).
    U32,
    /// A decimal integer of the engine's `Option<usize>` (64 bits on this host): 0 to 18446744073709551615.
    Usize,
    /// One of the engine's enumeration (`clap::ValueEnum`).
    OneOf(&'static [&'static str]),
}

/// What the engine does with a flag that is OMITTED.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Omitted {
    /// The engine's UNCONDITIONAL default: the flag given with this value has the same one text as the flag
    /// omitted (it is written omitted).
    Default(&'static str),
    /// INHERITED from the sealed settings file: "omitted" is a value of its own, so an explicit value equal to the
    /// settings' gives another text (the runner does not read the settings to resolve it; stated, accepted).
    Inherited,
    /// A presence flag: omitted is off, and the engine has no spelling of off.
    Off,
}

/// THE CLOSED TABLE of the engine's science options, from the engine's own option definitions
/// (`gammaloop-api/src/commands/renormalize.rs`, struct `Renormalize`): the flags that may stand in `[backend]
/// engine_options`, each with the kind of its value. Each is science: it selects how the forest is evaluated or
/// what a record holds, and the engine names its value in the records (`loop_momentum_rule`,
/// `alias_loop_coefficients`, `max_split_gammas`, `separate_term_calls_above_bytes`, `open_slot_threshold`, the
/// record level, the depth margin, symbolic couplings). EVERY OTHER flag of the engine is refused by name
/// ([`science_options`]): the runner's own (`--records`, `--resume`, `--group-record`, `--group-order`,
/// `-p/--process`, `-i/--integrand-name`), an operations value (`--wall-limit`: `[limits] engine_wall_limit_s`), a
/// destination or a diagnostic (`--workflow-trace FILE`, `--workflow-dump GRAPH DIR`, `-o/--result-path`,
/// `--capabilities FILE`, `-f/--print-namespaces`), and `-a/--align-to-rqft`, which no run of the runner uses.
///
/// Per flag: the engine's type and range ([`OptionKind`]) and what the engine does when it is omitted
/// ([`Omitted`]): `--depth-margin` 0 (`RecordOptions`) and `--record-level` `elements` are unconditional defaults;
/// `--loop-momentum-rule`, `--max-split-gammas`, `--alias-loop-coefficients`, `--open-slot-threshold` and
/// `--separate-term-calls-above-bytes` are inherited from the sealed UV settings; `--symbolic-couplings` is a
/// presence flag.
pub const SCIENCE_OPTIONS: [(&str, OptionKind, Omitted); 8] = [
    ("--alias-loop-coefficients", OptionKind::OnOff, Omitted::Inherited),
    ("--depth-margin", OptionKind::U32, Omitted::Default("0")),
    ("--loop-momentum-rule", OptionKind::OnOff, Omitted::Inherited),
    ("--max-split-gammas", OptionKind::Usize, Omitted::Inherited),
    ("--open-slot-threshold", OptionKind::Usize, Omitted::Inherited),
    ("--record-level", OptionKind::OneOf(&["none", "elements", "numerators"]), Omitted::Default("elements")),
    ("--separate-term-calls-above-bytes", OptionKind::Usize, Omitted::Inherited),
    ("--symbolic-couplings", OptionKind::Flag, Omitted::Off),
];

/// Why a token is not a science option of the engine.
fn refused_reason(tok: &str) -> &'static str {
    let flag = tok.split('=').next().unwrap_or(tok);
    match flag {
        "--wall-limit" => "the engine's wall limit is the operations key [limits] engine_wall_limit_s",
        "--records" | "--resume" | "--group-record" | "--group-order" | "-p" | "--process" | "-i"
        | "--integrand-name" => "the back-end sets it",
        "--workflow-trace" | "--workflow-dump" | "-o" | "--result-path" | "--capabilities" | "-f"
        | "--print-namespaces" => "a destination or a diagnostic, not science",
        "-a" | "--align-to-rqft" => "no run of the runner uses it",
        f if f != tok && SCIENCE_OPTIONS.iter().any(|(s, _, _)| *s == f) => "a flag and its value are two tokens",
        _ => "not in the closed table of the engine's science options",
    }
}

/// The engine's science options `tokens` parsed against [`SCIENCE_OPTIONS`] into their CANONICAL tokens: each flag
/// at most once, sorted by flag, each followed by its value if its kind takes one (an integer printed canonically),
/// a flag given with its UNCONDITIONAL default left out (one text). Refused by name: a token that is not a flag of
/// the table (with its reason), a flag twice, a missing value, a value the engine's type cannot hold
/// (`--depth-margin 4294967296`), a value with white space, a path separator or a leading dash. The engine's command
/// is rendered from these tokens, each one argument (none holds white space).
pub fn science_options(tokens: &[String]) -> Result<Vec<String>> {
    let mut seen: BTreeMap<&'static str, Option<String>> = BTreeMap::new();
    let mut it = tokens.iter();
    while let Some(tok) = it.next() {
        let Some((flag, kind, _)) = SCIENCE_OPTIONS.iter().find(|(f, _, _)| *f == tok.as_str()) else {
            return Err(eyre!(
                "[backend] engine_options: {tok:?} is refused: {}",
                refused_reason(tok)
            ));
        };
        if seen.contains_key(flag) {
            return Err(eyre!("[backend] engine_options: {flag} is given twice (refused)"));
        }
        let value = if *kind == OptionKind::Flag {
            None
        } else {
            let v = it
                .next()
                .ok_or_else(|| eyre!("[backend] engine_options: {flag} needs a value (refused)"))?;
            if v.is_empty() || v.starts_with('-') || v.chars().any(|c| c.is_whitespace() || c == '/' || c == '\\') {
                return Err(eyre!(
                    "[backend] engine_options: the value {v:?} of {flag} is empty or has white space, a path \
                     separator or a leading dash (refused)"
                ));
            }
            let canonical = match kind {
                OptionKind::OnOff => (v == "on" || v == "off").then(|| v.clone()),
                OptionKind::U32 => {
                    (v.bytes().all(|b| b.is_ascii_digit())).then(|| v.parse::<u32>().ok().map(|n| n.to_string())).flatten()
                }
                OptionKind::Usize => {
                    (v.bytes().all(|b| b.is_ascii_digit())).then(|| v.parse::<usize>().ok().map(|n| n.to_string())).flatten()
                }
                OptionKind::OneOf(list) => list.contains(&v.as_str()).then(|| v.clone()),
                OptionKind::Flag => None,
            };
            Some(canonical.ok_or_else(|| {
                eyre!("[backend] engine_options: {v:?} is not a value of {flag} ({kind:?}) (refused)")
            })?)
        };
        seen.insert(flag, value);
    }
    let mut out = Vec::new();
    for (flag, value) in seen {
        let omitted = SCIENCE_OPTIONS.iter().find(|(f, _, _)| *f == flag).map(|(_, _, o)| *o);
        if let (Some(Omitted::Default(d)), Some(v)) = (omitted, &value)
            && v == d
        {
            // the engine's unconditional default: the same one text as the flag omitted
            continue;
        }
        out.push(flag.to_owned());
        out.extend(value);
    }
    Ok(out)
}

pub(crate) struct Groups {
    cfg: GroupsConfig,
}

/// One group of the plan as the back-end reads it.
#[derive(Debug, Clone, PartialEq)]
pub struct PlannedGroup {
    pub id: String,
    pub class_fields: Vec<String>,
    pub tuple: Vec<String>,
    pub n_point: usize,
    pub ghost_number: i64,
    /// `None`: not counted or refused before generation.
    pub total: Option<usize>,
    pub no_graphs_reason: Option<String>,
    /// The orbit's members other than the representative: (components, permutation, sign).
    pub members: Vec<(Vec<String>, Vec<usize>, i64)>,
    /// The plan's stage (`unlisted` or absent: scheduled last).
    pub stage: String,
    /// A `/3` plan's class status (`generated`, `proved empty`, `refused`); `None` for a `/2` plan.
    pub class_status: Option<String>,
    /// A `/3` plan's basis dimension.
    pub basis_dimension: Option<usize>,
    /// A `/3` plan's basis id.
    pub basis_id: Option<String>,
    /// Whether the plan's stage scope admits the group (`feynkit_renorm::group_plan::StageScope`): a group out of
    /// scope has no unit, is not selected and is not gated. Always `true` on a `/2` plan and under `full`.
    pub in_scope: bool,
}

/// The plan's groups, checked: its format, order, model sha256 and chunk
/// rule must be the run's.
pub fn read_plan(
    path: &Path,
    order: u32,
    model_sha256: &str,
    max_graphs_per_chunk: usize,
) -> Result<Vec<PlannedGroup>> {
    let text = std::fs::read_to_string(path)
        .wrap_err_with(|| format!("reading the plan {}", path.display()))?;
    let v: Value = serde_json::from_str(&text).wrap_err("the plan is not JSON")?;
    if v["format"].as_str() != Some(PLAN_FORMAT) {
        return Err(eyre!(
            "the plan has format {}, not {PLAN_FORMAT} (refused)",
            v["format"]
        ));
    }
    if v["order"].as_u64() != Some(u64::from(order)) {
        return Err(eyre!(
            "the plan is of order {}, the run of order {order} (refused)",
            v["order"]
        ));
    }
    if v["model"]["sha256"].as_str() != Some(model_sha256) {
        return Err(eyre!(
            "the plan was made from the model {}, the run's model is {model_sha256} (refused)",
            v["model"]["sha256"]
        ));
    }
    if v["chunk_rule"]["max_graphs_per_chunk"].as_u64() != Some(max_graphs_per_chunk as u64) {
        return Err(eyre!(
            "the plan's chunk rule has max_graphs_per_chunk {}, the run {max_graphs_per_chunk} (refused)",
            v["chunk_rule"]["max_graphs_per_chunk"]
        ));
    }
    let mut out = Vec::new();
    let mut seen = BTreeSet::new();
    for g in v["groups"]
        .as_array()
        .ok_or_else(|| eyre!("the plan has no groups"))?
    {
        let id = g["id"]
            .as_str()
            .ok_or_else(|| eyre!("a plan group without id"))?
            .to_owned();
        if !seen.insert(id.clone()) {
            return Err(eyre!("the plan lists the group {id} twice (refused)"));
        }
        out.push(PlannedGroup {
            class_fields: g["legs"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|l| l["field"].as_str().map(str::to_owned))
                .collect(),
            tuple: g["legs"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|l| l["particle"].as_str().map(str::to_owned))
                .collect(),
            n_point: g["n_point"].as_u64().unwrap_or(0) as usize,
            // exact integers (targeted port, guard 3): the plan reader's ghost number is never defaulted to 0
            ghost_number: g["ghost_number"].as_i64().ok_or_else(|| {
                eyre::Report::new(feynkit_renorm::exact_int::ExactIntError::new(
                    "groups::read_plan",
                    "a plan group without an integer ghost number",
                    &g["ghost_number"],
                ))
            })?,
            total: g["graphs"]["total"].as_u64().map(|n| n as usize),
            no_graphs_reason: g["no_graphs_reason"].as_str().map(str::to_owned),
            stage: g["stage"].as_str().unwrap_or("unlisted").to_owned(),
            members: g["orbit"]["members"]
                .as_array()
                .into_iter()
                .flatten()
                .skip(1)
                .map(|m| {
                    let c = m["components"]
                        .as_array()
                        .into_iter()
                        .flatten()
                        .filter_map(|x| x.as_str().map(str::to_owned))
                        .collect();
                    let pi = m["permutation"]
                        .as_array()
                        .into_iter()
                        .flatten()
                        .filter_map(|x| x.as_u64().map(|v| v as usize))
                        .collect();
                    (c, pi, m["sign"].as_i64().unwrap_or(0))
                })
                .collect(),
            id,
            class_status: None,
            basis_dimension: None,
            basis_id: None,
            in_scope: true,
        });
    }
    Ok(out)
}

/// The selection: group id -> the chunk indices selected (`None`: all).
fn selection(
    cfg: &GroupsConfig,
    plan: &[PlannedGroup],
) -> Result<BTreeMap<String, Option<BTreeSet<usize>>>> {
    let known: BTreeMap<&str, &PlannedGroup> = plan.iter().map(|g| (g.id.as_str(), g)).collect();
    let mut out: BTreeMap<String, Option<BTreeSet<usize>>> = BTreeMap::new();
    match &cfg.groups {
        None => {
            // The plan's stage scope decides which groups run (the one filter, read at the plan)
            for g in plan.iter().filter(|g| g.in_scope) {
                out.insert(g.id.clone(), None);
            }
        }
        Some(list) => {
            for item in list {
                let (id, chunk) = match item.rsplit_once('#') {
                    Some((id, k)) => (
                        id,
                        Some(
                            k.parse::<usize>()
                                .map_err(|e| eyre!("[backend] groups: {item:?}: {e}"))?,
                        ),
                    ),
                    None => (item.as_str(), None),
                };
                if !known.contains_key(id) {
                    return Err(eyre!(
                        "[backend] groups: {id:?} is not a group of the plan (refused)"
                    ));
                }
                if known.get(id).is_some_and(|g| !g.in_scope) {
                    return Err(eyre!(
                        "StageOutOfScope: [backend] groups: {id:?} is of stage {}, outside the plan's stage scope (refused)",
                        known[id].stage
                    ));
                }
                match (out.get_mut(id), chunk) {
                    (Some(_), None) | (Some(None), Some(_)) => {
                        return Err(eyre!("[backend] groups: {item:?} selected twice (refused)"));
                    }
                    (Some(Some(set)), Some(k)) => {
                        if !set.insert(k) {
                            return Err(eyre!(
                                "[backend] groups: {item:?} selected twice (refused)"
                            ));
                        }
                    }
                    (None, None) => {
                        out.insert(id.to_owned(), None);
                    }
                    (None, Some(k)) => {
                        out.insert(id.to_owned(), Some(BTreeSet::from([k])));
                    }
                }
            }
        }
    }
    Ok(out)
}

/// What a unit carries to its worker.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Payload {
    pub group: String,
    pub class_fields: Vec<String>,
    pub tuple: Vec<String>,
    pub chunk: usize,
    pub chunks: usize,
    /// The half-open range of the chunk in the group's graph ids sorted.
    pub first: usize,
    pub end: usize,
    pub graphs_total: usize,
    pub order: u32,
    /// The class's external space (`crate::multiplet::space_of_class`); absent: the settings', as for every class.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub external_space: Option<ExternalSpace>,
}

/// One planned chunk of a run: its group (a class of the plan), its index, the group's number of chunks, its first and
/// end graph, the group's graph count.
struct PlannedChunk<'a> {
    group: &'a PlannedGroup,
    chunk: usize,
    chunks: usize,
    first: usize,
    end: usize,
    total: usize,
}

/// THE planned chunks of a run (the plan's selected groups, each cut into its chunks, the selection's chunks only), in
/// the plan's order: the list [`Groups::units`] makes its units of, and the list the seed partition is computed over
/// ([`seal_seed_partition_of`]).
///
/// # Errors
///
/// A selected group without a graph count (unless the plan states why it has none); a selected chunk that does not
/// exist.
fn planned_chunks<'a>(cfg: &GroupsConfig, plan: &'a [PlannedGroup]) -> Result<Vec<PlannedChunk<'a>>> {
    let sel = selection(cfg, plan)?;
    let mut out = Vec::new();
    for g in plan {
        let Some(chosen) = sel.get(&g.id) else {
            continue;
        };
        let Some(total) = g.total else {
            if g.no_graphs_reason.is_some() {
                continue; // refused before generation or by the generator: a class without units
            }
            return Err(eyre!(
                "the plan has no graph count for the selected group {} (counts incomplete): refused",
                g.id
            ));
        };
        let bounds = chunk_bounds(total, cfg.max_graphs_per_chunk);
        if let Some(set) = chosen
            && let Some(k) = set.iter().find(|k| **k >= bounds.len())
        {
            return Err(eyre!(
                "[backend] groups: chunk {k} of {} does not exist ({} chunks)",
                g.id,
                bounds.len()
            ));
        }
        for (k, (first, end)) in bounds.iter().copied().enumerate() {
            if chosen.as_ref().is_some_and(|s| !s.contains(&k)) {
                continue;
            }
            out.push(PlannedChunk { group: g, chunk: k, chunks: bounds.len(), first, end, total });
        }
    }
    Ok(out)
}

/// A multiplet run pinned to a seed (`[backend] seed`) seals its partition (`crate::multiplet::seal_seed_partition`)
/// over its planned chunks ([`planned_chunks`]) BEFORE its identifiers are first frozen, since the frozen
/// `seed_source.partition_sha256` binds it: at the first plan ([`Groups::units`]) or the first `groups-frozen`
/// ([`frozen_main`]), whichever comes first, both on the same list; a later call checks the sealed partition against
/// the list and the pin. Without a seed or off the multiplet route: nothing. Returns the seal's binding
/// (`crate::multiplet::seal_seed_partition_bound`), which both callers pass to the run's first freeze
/// (`crate::multiplet::check_frozen_sealed`); `None` without a seed, off the multiplet route, or when the run's
/// established freeze binds the partition. the seal compares the source with this process's EFFECTIVE engine switches
/// (`crate::multiplet::engine_switches_now`, resolved first) and the run's role (its pins), as the run's first freeze
/// records them.
///
/// # Errors
///
/// The plan unreadable; `EngineSwitchInvalid`; the refusals of `crate::multiplet::seal_seed_partition`.
fn seal_seed_partition_of(
    run_dir: &Path,
    cfg: &GroupsConfig,
    inputs: &BTreeMap<String, PathBuf>,
) -> Result<Option<crate::multiplet::SeedSealBinding>> {
    let (Some(seed), Some(_)) = (&cfg.seed, cfg.row_form.as_deref()) else {
        return Ok(None);
    };
    // no seeded use on the pre-use route, refused before the seal writes anything
    crate::multiplet::refuse_seed_on_pre_use_route(inputs, &cfg.pins()?)?;
    let switches = crate::multiplet::engine_switches_now()?;
    let plan = read_any_plan(inputs, cfg.order, cfg.max_graphs_per_chunk, cfg.row_form.as_deref(), cfg.vertex_cut()?)?;
    let planned: Vec<crate::multiplet::UnitRef> = planned_chunks(cfg, &plan)?
        .into_iter()
        .map(|c| crate::multiplet::UnitRef { group: c.group.id.clone(), chunk: c.chunk })
        .collect();
    let options = science_options(&cfg.engine_options)?;
    let (_, binding) =
        crate::multiplet::seal_seed_partition_bound(run_dir, inputs, seed, &options, &planned, &switches, &cfg.pins()?)?;
    Ok(binding)
}

/// What the configured environment of the workers may name under a vertex cut, beside the five engine switches that the
/// run freezes (`gammalooprs::engine_switches::NAMES`): the licence and the variables of campaign A's kit.
pub const WORKER_ENV_UNDER_A_CUT: [&str; 7] = [
    "PATH",
    "SYMBOLICA_LICENSE",
    "SYMBOLICA_HIDE_BANNER",
    "RAYON_NUM_THREADS",
    "MALLOC_MMAP_THRESHOLD_",
    "MALLOC_TRIM_THRESHOLD_",
    "GL_NO_HARD_WARNINGS",
];

/// A variable beside those that a run under a vertex cut knows ([`refuse_other_worker_env`], [`refuse_other_live_env`]).
pub const WORKER_ENVIRONMENT: &str = "WorkerEnvironment";

/// How the variables begin that the engine and its libraries read.
const ENGINE_PREFIXES: [&str; 9] =
    ["GAMMALOOP_", "GL_", "IDENSO_", "PINT6_", "BETA_RUSTRED_", "RUSTRED_", "SPENSO_", "SYMBOLICA_", "VAKINT_"];

fn refuse_other_env(whose: &str, names: impl Iterator<Item = String>) -> Result<()> {
    let known =
        |name: &str| WORKER_ENV_UNDER_A_CUT.contains(&name) || gammalooprs::engine_switches::NAMES.contains(&name);
    let other: BTreeSet<String> = names.filter(|name| !known(name)).collect();
    if other.is_empty() {
        return Ok(());
    }
    Err(eyre!(
        "REFUSED [{WORKER_ENVIRONMENT}] {whose} {other:?}: a run under a vertex cut knows {WORKER_ENV_UNDER_A_CUT:?} \
         and the five frozen engine switches only"
    ))
}

/// Under a vertex cut the other half of the order is computed elsewhere, in the environment of its kit. The engine
/// reads many more variables than the five that a run freezes, and nothing would tell the two halves apart. The
/// environment is a key of the site, so it is in no digest of the plan: it is looked at whenever the driver or a worker
/// makes the back-end from the configuration, when a worker opens, and by the gate, whose verdict names it, so that an
/// edit after the plan is refused as well.
///
/// # Errors
///
/// [`WORKER_ENVIRONMENT`]: `[workers] env` or `pass_env` names another variable.
pub fn refuse_other_worker_env(w: &WorkerSection) -> Result<()> {
    refuse_other_env("[workers] env or pass_env names", w.env.keys().chain(&w.pass_env).cloned())
}

/// The same of the environment that a worker has: the driver hands it every `SYMBOLICA_*` of its own shell, and a
/// worker started by hand has all of its caller's. Of `names` those count that begin as the engine's do
/// ([`ENGINE_PREFIXES`]), without the driver's own (`GAMMALOOP_RENORM_*`, the schema path) and two that no program reads
/// when it runs: the commit that a build is given (`GAMMALOOP_ID`) and the store of the build tool cargo-dyndrv, which a
/// host sets for every process.
///
/// # Errors
///
/// [`WORKER_ENVIRONMENT`], as [`refuse_other_worker_env`].
pub fn refuse_other_live_env(names: impl Iterator<Item = String>) -> Result<()> {
    let own = |name: &str| {
        name.starts_with("GAMMALOOP_RENORM_")
            || ["GAMMALOOP_SCHEMA_PATH", "GAMMALOOP_ID", "GAMMALOOP_DYNDRV_STORE_CONFIG"].contains(&name)
    };
    let engines = names.filter(|name| ENGINE_PREFIXES.iter().any(|p| name.starts_with(p)) && !own(name));
    refuse_other_env("the worker's own environment has", engines)
}

/// The unit id of a chunk.
pub fn unit_id(group: &str, chunk: usize) -> String {
    format!("{group}#{chunk}")
}

fn input<'a>(inputs: &'a BTreeMap<String, PathBuf>, name: &str) -> Result<&'a PathBuf> {
    inputs
        .get(name)
        .ok_or_else(|| eyre!("the groups back-end needs the run input {name:?}"))
}

/// The sha256 of a file.
pub fn file_sha256(p: &Path) -> Result<String> {
    gammaloop_renorm::fsutil::sha256_file(p)
}

/// `RUN/frozen.json`: the identifiers a run is frozen to at its first plan.
pub fn frozen_path(run_dir: &Path) -> PathBuf {
    run_dir.join("frozen.json")
}

/// `RUN/frozen_key_form.txt`: the key form of the run's first chunk.
pub fn frozen_key_form_path(run_dir: &Path) -> PathBuf {
    run_dir.join("frozen_key_form.txt")
}

/// `RUN/graphs.tsv`: the table of the check of the graph files, in a run of the counterterm graphs (campaign B). The
/// run is frozen to its digest, and the workers take only graph files that stand in it.
pub fn checked_graphs_path(run_dir: &Path) -> PathBuf {
    run_dir.join("graphs.tsv")
}

/// The head line of [`checked_graphs_path`].
pub const CHECKED_GRAPHS_HEAD: &str = "#class\tgraph\tloops\tsha256";

/// The refusal of a graph file, or of a list of a class, that is not the one of the check.
pub const GRAPHS_NOT_CHECKED: &str = "GraphsNotChecked";

/// A graph file that was checked.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CheckedGraph {
    pub id: String,
    pub loops: usize,
    pub sha256: String,
}

/// The checked graphs by class, each class in the order of the table: of all classes, or of `class` alone.
///
/// # Errors
///
/// Another head line; a row that has not these four fields.
pub fn checked_graphs(table: &[u8], class: Option<&str>) -> Result<BTreeMap<String, Vec<CheckedGraph>>> {
    let mut rows = std::str::from_utf8(table)?.lines();
    if rows.next() != Some(CHECKED_GRAPHS_HEAD) {
        return Err(eyre!("the table of the checked graphs does not begin with {CHECKED_GRAPHS_HEAD:?}"));
    }
    let mut out: BTreeMap<String, Vec<CheckedGraph>> = BTreeMap::new();
    for row in rows {
        let bad = || eyre!("the table of the checked graphs has the row {row:?}");
        let [of, id, loops, sha256] = row.split('\t').collect::<Vec<_>>()[..] else { return Err(bad()) };
        if class.is_none_or(|class| class == of) {
            let loops = loops.parse().map_err(|_| bad())?;
            out.entry(of.to_owned()).or_default().push(CheckedGraph { id: id.to_owned(), loops, sha256: sha256.to_owned() });
        }
    }
    Ok(out)
}

/// The identifiers of a run from its inputs: the engine binary's sha256 and
/// commit (`<engine>.commit` beside the binary, else null), and the sha256 of
/// the model file, the plan and the settings.
pub fn run_identity(inputs: &BTreeMap<String, PathBuf>) -> Result<Value> {
    let engine = input(inputs, "engine")?;
    let commit = std::fs::read_to_string(engine.with_extension("commit"))
        .ok()
        .or_else(|| std::fs::read_to_string(format!("{}.commit", engine.display())).ok())
        .map(|s| s.trim().to_owned());
    Ok(json!({
        "engine_sha256": file_sha256(engine)?,
        "engine_commit": commit,
        "model_sha256": file_sha256(input(inputs, "rules")?)?,
        "plan_sha256": file_sha256(input(inputs, "plan")?)?,
        "settings_sha256": file_sha256(input(inputs, "settings")?)?,
    }))
}

/// Freezes the run's identifiers at its first call and refuses, naming every
/// field that differs, a later call with other ones: a run is never continued
/// with another engine, model, plan or settings (start a new run directory).
/// Then the component route's guard ([`refuse_direct_on_component_route`]).
pub fn check_frozen(run_dir: &Path, inputs: &BTreeMap<String, PathBuf>) -> Result<()> {
    check_frozen_identifiers(run_dir, inputs)?;
    refuse_direct_on_component_route(run_dir, inputs)
}

/// The refusal name of a verified direct run on the component route ([`refuse_direct_on_component_route`]).
pub const DIRECT_NEEDS_MULTIPLET_ROUTE: &str = "DirectNeedsMultipletRoute";

/// The component route's guard: a run whose configured settings are VERIFIED against its frozen identity
/// (`RUN/frozen.json`'s `settings_sha256`) and declare the direct method by the engine's own type
/// ([`crate::direct_scheme::direct_scheme_of`]) is refused by name ([`DIRECT_NEEDS_MULTIPLET_ROUTE`]): a direct run
/// takes the multiplet route only. Called before any engine start (at planning, worker open and `groups-frozen`,
/// through [`check_frozen`]) and at the barrier. Every other run (no settings input, no frozen identity yet,
/// settings that are not verified direct) keeps the base behaviour.
///
/// # Errors
///
/// `DirectNeedsMultipletRoute`.
pub fn refuse_direct_on_component_route(run_dir: &Path, inputs: &BTreeMap<String, PathBuf>) -> Result<()> {
    let Some(settings) = inputs.get("settings") else { return Ok(()) };
    let Ok(text) = std::fs::read_to_string(frozen_path(run_dir)) else { return Ok(()) };
    let Ok(frozen) = serde_json::from_str::<Value>(&text) else { return Ok(()) };
    let sealed = frozen["settings_sha256"].as_str().unwrap_or("");
    match crate::direct_scheme::direct_scheme_of_file(settings, sealed) {
        None => Ok(()),
        Some(direct) => Err(eyre!(
            "REFUSED [{DIRECT_NEEDS_MULTIPLET_ROUTE}] the settings '{}' (sha256 {sealed}, as frozen) declare the direct \
             method, option {}: a direct run takes the multiplet route only (no engine is started on the component \
             route)",
            settings.display(),
            direct.option.label()
        )),
    }
}

/// [`check_frozen`]'s comparison of the identifiers, without the guard.
fn check_frozen_identifiers(run_dir: &Path, inputs: &BTreeMap<String, PathBuf>) -> Result<()> {
    let now = run_identity(inputs)?;
    let path = frozen_path(run_dir);
    let text = serde_json::to_string_pretty(&now)?;
    if create_exclusive(&path, text.as_bytes())? {
        return Ok(());
    }
    let was: Value = serde_json::from_str(&std::fs::read_to_string(&path)?)
        .wrap_err_with(|| format!("{}", path.display()))?;
    let differ: Vec<String> = [
        "engine_sha256",
        "engine_commit",
        "model_sha256",
        "plan_sha256",
        "settings_sha256",
    ]
    .iter()
    .filter(|k| was[**k] != now[**k])
    .map(|k| format!("{k}: frozen {} now {}", was[*k], now[*k]))
    .collect();
    if differ.is_empty() {
        Ok(())
    } else {
        Err(eyre!(
            "the run's identifiers differ from those it was frozen to ({}): refused (a changed input needs a new run directory)",
            differ.join("; ")
        ))
    }
}

/// The worker side of either route.
enum OpenedWorker {
    Component(Box<GroupsWorker>),
    Multiplet(Box<crate::multiplet::MultipletWorker>),
}

impl Groups {
    /// The worker of the run's route: the science's engine options, and the
    /// operations' wall limit from the context (appended at invocation only).
    fn open_typed(&self, ctx: &WorkerContext) -> Result<OpenedWorker> {
        if self.route(ctx.inputs)?.is_some() {
            let form = self.cfg.row_form.as_deref().expect("the route checks row_form");
            return Ok(OpenedWorker::Multiplet(Box::new(crate::multiplet::MultipletWorker::open(
                ctx,
                self.cfg.engine_options.clone(),
                form,
                self.cfg.pins()?,
            )?)));
        }
        check_frozen(ctx.run_dir, ctx.inputs)?;
        Ok(OpenedWorker::Component(Box::new(GroupsWorker {
            run_dir: ctx.run_dir.to_path_buf(),
            node: ctx.node,
            worker: ctx.worker,
            engine: input(ctx.inputs, "engine")?.clone(),
            model: input(ctx.inputs, "rules")?.clone(),
            settings: input(ctx.inputs, "settings")?.clone(),
            options: self.cfg.engine_options.clone(),
            wall_limit_s: ctx.engine_wall_limit_s,
            generator: None,
            children_peak_mb: 0.0,
        })))
    }

    /// The route of the run (`crate::multiplet::route`: `None` component, `Some(index sha)` multiplet).
    fn route(&self, inputs: &BTreeMap<String, PathBuf>) -> Result<Option<String>> {
        crate::multiplet::route(
            input(inputs, "rules")?,
            input(inputs, "plan")?,
            self.cfg.row_form.as_deref(),
        )
    }

    fn plan(&self, inputs: &BTreeMap<String, PathBuf>) -> Result<Vec<PlannedGroup>> {
        read_any_plan(
            inputs,
            self.cfg.order,
            self.cfg.max_graphs_per_chunk,
            self.cfg.row_form.as_deref(),
            self.cfg.vertex_cut()?,
        )
    }
}

/// `groups-frozen --run RUN`: the route of the run and its frozen identifiers checked BY NAME, as every plan, worker
/// start and barrier checks them (the multiplet route: `crate::multiplet::check_frozen`, then the plan `/3` read;
/// the component route: [`check_frozen`] and the plan `/2`); writes `RUN/frozen.json` at the first call. The launch runs
/// it at every start and resume, before any unit: `gammaloop-renorm-forest plan` only lists the phases.
///
/// In a run of the counterterm graphs it compares only, and refuses if there is no freeze. The first freeze is a call of
/// its own, after the check of the graph files: `groups-frozen --run RUN --graphs TABLE --graphs-sha256 HEX`
/// ([`crate::multiplet::freeze_with_graphs`]).
pub fn frozen_main(args: &[String]) -> Result<i32> {
    let words: Vec<&str> = args.iter().map(String::as_str).collect();
    let (run, graphs) = match words[..] {
        ["--run", run] => (PathBuf::from(run), None),
        ["--run", run, "--graphs", table, "--graphs-sha256", sha256] => (PathBuf::from(run), Some((Path::new(table), sha256))),
        _ => return Err(eyre!("usage: groups-frozen --run RUN [--graphs TABLE --graphs-sha256 HEX] (refused: {args:?})")),
    };
    let cfg = gammaloop_renorm::config::RunConfig::load(&run)?;
    let inputs = cfg.resolved_inputs(&run);
    let gc: GroupsConfig = toml::Value::Table(cfg.backend.clone())
        .try_into()
        .wrap_err("[backend] of the groups back-end")?;
    let cut = gc.vertex_cut()?;
    let classes = read_any_plan(&inputs, gc.order, gc.max_graphs_per_chunk, gc.row_form.as_deref(), cut);
    match crate::multiplet::route(input(&inputs, "rules")?, input(&inputs, "plan")?, gc.row_form.as_deref())? {
        Some(_) => {
            // A seeded run's partition is sealed before its first freeze (the plan's list)
            let seal = seal_seed_partition_of(&run, &gc, &inputs)?;
            let form = gc.row_form.as_deref().expect("route");
            let f = match graphs {
                Some((table, sha256)) => crate::multiplet::freeze_with_graphs(&run, &inputs, form, &gc.pins()?, table, sha256)?,
                None => crate::multiplet::check_frozen_sealed(&run, &inputs, form, &gc.pins()?, seal.as_ref())?,
            };
            let n = classes?.len();
            println!(
                "multiplet run: the route agrees (model block, plan /3, row_form), {} frozen identifiers equal, the \
                 consistency checks pass, {n} classes in the plan",
                f.as_object().map_or(0, |o| o.len())
            );
        }
        None if graphs.is_some() => return Err(eyre!("--graphs: only a run of the multiplet route is frozen with its graph files")),
        None => {
            check_frozen(&run, &inputs)?;
            let n = classes?.len();
            println!("component run: the frozen identifiers equal, {n} groups in the plan");
        }
    }
    Ok(0)
}

/// The plan of a run on its route: `/2` (component, [`read_plan`]) or `/3` (multiplet,
/// `crate::multiplet::read_plan3`).
pub fn read_any_plan(
    inputs: &BTreeMap<String, PathBuf>,
    order: u32,
    max_graphs_per_chunk: usize,
    row_form: Option<&str>,
    vertex_cut: VertexCut,
) -> Result<Vec<PlannedGroup>> {
    let model = input(inputs, "rules")?;
    let plan = input(inputs, "plan")?;
    let model_sha = file_sha256(model)?;
    match crate::multiplet::route(model, plan, row_form)? {
        None => read_plan(plan, order, &model_sha, max_graphs_per_chunk),
        Some(_) => crate::multiplet::read_plan3(plan, order, &model_sha, max_graphs_per_chunk, vertex_cut),
    }
}

impl Backend for Groups {
    fn name(&self) -> &str {
        "groups"
    }

    /// The groups back-end's science: EVERY member of its typed table, each read by the factory or the plan: name;
    /// order; max_graphs_per_chunk (the chunks); groups (the named selection) and selection_reason (its sealed
    /// reason); engine_options (the canonical tokens of the closed table, [`science_options`]); assumed_s_per_graph
    /// (a sealed estimate of the plan); row_form (the multiplet route's row form, absent on the component route);
    /// second_verdicts and seed (run control's pins, absent when not pinned, so a run without them projects as
    /// before); model_admission (the pre-use record's pin, absent when not given); max_vertex_loop_order (the
    /// vertex cut, absent without one). Defaults are written (`order = 2`, `assumed_s_per_graph = 5.0`, the default
    /// options).
    fn science(&self) -> Result<toml::Value> {
        Ok(toml::Value::try_from(&self.cfg)?)
    }

    fn build_id(&self) -> String {
        format!(
            "gammaloop-renorm-forest/{}/groups",
            env!("CARGO_PKG_VERSION")
        )
    }

    fn phases(&self) -> Result<Vec<PhaseSpec>> {
        let mut plan_inputs: Vec<String> = vec![
            "engine".into(),
            "plan".into(),
            "rules".into(),
            "settings".into(),
        ];
        // the multiplet route (row_form set; checked against the model and the plan at planning) freezes its
        // own inputs too
        if self.cfg.row_form.is_some() {
            plan_inputs.extend(crate::multiplet::MULTIPLET_INPUTS.iter().map(|s| (*s).to_owned()));
        }
        Ok(vec![PhaseSpec {
            id: PHASE.to_owned(),
            order: self.cfg.order,
            deps: vec![],
            has_units: true,
            // the frozen identifiers (check_frozen) read all four at planning
            plan_inputs,
            optional_inputs: vec![],
        }])
    }

    fn units(&self, ctx: &PlanContext) -> Result<Vec<UnitSpec>> {
        let multiplet = self.route(ctx.inputs)?.is_some();
        let direct = if let (true, Some(form)) = (multiplet, self.cfg.row_form.as_deref()) {
            // A seeded run seals its partition before its first freeze binds the sha256
            let seal = seal_seed_partition_of(ctx.run_dir, &self.cfg, ctx.inputs)?;
            let (pins, settings) = (self.cfg.pins()?, input(ctx.inputs, "settings")?);
            let frozen = if pins.vertex_cut == VertexCut::Counterterms && !frozen_path(ctx.run_dir).exists() {
                // the graph files that the freeze binds are made from this plan, so nothing is frozen here
                crate::multiplet::admit_before_dots(ctx.run_dir, ctx.inputs, form, &pins)?;
                json!({"settings_sha256": file_sha256(settings)?})
            } else {
                crate::multiplet::check_frozen_sealed(ctx.run_dir, ctx.inputs, form, &pins, seal.as_ref())?
            };
            crate::multiplet::sealed_direct(settings, &frozen).is_some()
        } else {
            check_frozen(ctx.run_dir, ctx.inputs)?;
            false
        };
        let cut = self.cfg.vertex_cut()?;
        let plan = self.plan(ctx.inputs)?;
        let mut units = Vec::new();
        for PlannedChunk { group: g, chunk: k, chunks, first, end, total } in planned_chunks(&self.cfg, &plan)? {
            let external_space = if cut.is_cut() {
                let ghost = u64::try_from(g.ghost_number).wrap_err_with(|| format!("group {}: its ghost number", g.id))?;
                crate::multiplet::space_of_class(cut, direct, ghost)?
            } else {
                None
            };
            let payload = Payload {
                group: g.id.clone(),
                class_fields: g.class_fields.clone(),
                tuple: g.tuple.clone(),
                chunk: k,
                chunks,
                first,
                end,
                graphs_total: total,
                order: self.cfg.order,
                external_space,
            };
            let mut inputs: Vec<String> = UNIT_INPUTS.iter().map(|s| (*s).to_owned()).collect();
            if multiplet {
                inputs.extend(crate::multiplet::MULTIPLET_INPUTS.iter().map(|s| (*s).to_owned()));
                inputs.sort();
            }
            units.push(UnitSpec {
                id: unit_id(&g.id, k),
                class: g.id.clone(),
                stratum: format!("{}pt-gh{}", g.n_point, g.ghost_number),
                loops: self.cfg.order,
                sort_key: format!("{}#{k:06}", g.id),
                predicted_s: (end - first) as f64 * self.cfg.assumed_s_per_graph,
                predicted_rss_mb: 1.0,
                sample: false,
                last: false,
                inputs,
                payload: serde_json::to_value(&payload)?,
                assumed: true,
                alone: false,
                rss_ceiling_mb: None,
                // the stage first (feynkit_renorm::group_plan::STAGE_ORDER, unlisted last), then the
                // estimated cost = the chunk's number of graphs, increasing
                schedule: Some(format!(
                    "{:02}|{:012}|{}#{k:06}",
                    feynkit_renorm::group_plan::STAGE_ORDER
                        .iter()
                        .position(|s| *s == g.stage)
                        .unwrap_or(99),
                    end - first,
                    g.id
                )),
                after: Vec::new(),
                start_check: None,
            });
        }
        Ok(units)
    }

    fn classes(&self, ctx: &PlanContext) -> Result<Vec<String>> {
        let plan = self.plan(ctx.inputs)?;
        let sel = selection(&self.cfg, &plan)?;
        Ok(plan
            .into_iter()
            .filter(|g| sel.contains_key(&g.id))
            .map(|g| g.id)
            .collect())
    }

    fn open_worker(&self, ctx: &WorkerContext) -> Result<Box<dyn UnitEvaluator>> {
        let w: Box<dyn UnitEvaluator> = match self.open_typed(ctx)? {
            OpenedWorker::Component(w) => w,
            OpenedWorker::Multiplet(w) => w,
        };
        Ok(w)
    }

    fn barrier(&self, ctx: &BarrierContext) -> Result<BarrierOutcome> {
        if self.route(ctx.inputs)?.is_some() {
            let plan = self.plan(ctx.inputs)?;
            let sel = selection(&self.cfg, &plan)?;
            let outs = outcomes(ctx.result_files)?;
            return crate::multiplet::barrier(
                ctx,
                &plan,
                &sel,
                &outs,
                self.cfg.max_graphs_per_chunk,
                self.cfg.order,
                self.cfg.row_form.as_deref().expect("the route checks row_form"),
                ctx.barrier_memory_max_mb,
                self.cfg.selection_reason.as_deref(),
                &self.cfg.pins()?,
            );
        }
        refuse_direct_on_component_route(ctx.run_dir, ctx.inputs)?;
        barrier(&self.cfg, ctx)
    }

    fn insertion_model(&self, _ctx: &OrderContext) -> Result<()> {
        Err(eyre!(
            "the groups back-end runs the order-2 groups only: no insertion model of a later order (refused)"
        ))
    }

    fn add_values(&self, a: &str, b: &str) -> Result<String> {
        let x = symbolica::try_parse!(a).map_err(|e| eyre!("{e}"))?;
        let y = symbolica::try_parse!(b).map_err(|e| eyre!("{e}"))?;
        Ok((x + y).expand().to_canonical_string())
    }

    fn values_equal(&self, a: &str, b: &str) -> Result<bool> {
        let x = symbolica::try_parse!(a).map_err(|e| eyre!("{e}"))?;
        let y = symbolica::try_parse!(b).map_err(|e| eyre!("{e}"))?;
        Ok((x - y).expand().is_zero())
    }

    /// Two deliveries of a chunk are the same when their rows, checks and the
    /// content fields of the record are (timings, process ids, host data and
    /// file locations left out).
    fn same_delivery(&self, a: &UnitOutcome, b: &UnitOutcome) -> Result<bool> {
        Ok(content_of(a) == content_of(b))
    }
}

/// The fields of a record that do not depend on the process or the clock.
const CONTENT_FIELDS: [&str; 8] = [
    "group",
    "chunk",
    "chunks",
    "graphs",
    "first",
    "end",
    "graph_ids_sha256",
    "group_record_keys",
];

fn content_of(o: &UnitOutcome) -> Value {
    let UnitOutcome::Values {
        rows,
        checks,
        record,
    } = o;
    let mut r = serde_json::Map::new();
    let fields: &[&str] = if record["formulation"].as_str() == Some(crate::multiplet::FORMULATION) {
        &crate::multiplet::CONTENT_FIELDS
    } else {
        &CONTENT_FIELDS
    };
    for f in fields {
        r.insert((*f).to_owned(), record[*f].clone());
    }
    json!({"rows": rows, "checks": checks, "record": r})
}

/// The worker side.
struct GroupsWorker {
    run_dir: PathBuf,
    node: usize,
    worker: usize,
    engine: PathBuf,
    model: PathBuf,
    settings: PathBuf,
    /// The engine's options of the science (they enter the work directory's digest).
    options: Vec<String>,
    /// The engine's wall limit, s (operations: on its command line only).
    wall_limit_s: f64,
    generator: Option<(Scheme, Arc<feynkit_model::Model>)>,
    /// The peak RSS, MB, of the processes started for the unit evaluated last.
    children_peak_mb: f64,
}

/// The listing of a group's generated graphs.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct DotListing {
    pub group: String,
    pub model_sha256: String,
    pub order: u32,
    pub per_loops: BTreeMap<String, usize>,
    /// The graph ids, sorted.
    pub ids: Vec<String>,
    /// Graph id -> loop count.
    pub loops: BTreeMap<String, usize>,
}

/// `RUN/dots/<group>`.
pub fn dots_dir(run_dir: &Path, group: &str) -> PathBuf {
    run_dir.join("dots").join(group)
}

/// The generator's model of a model file.
pub fn load_generator(model: &Path) -> Result<(Scheme, Arc<feynkit_model::Model>)> {
    let text =
        std::fs::read_to_string(model).wrap_err_with(|| format!("reading {}", model.display()))?;
    let scheme = Scheme::from_text(&text).map_err(|e| eyre!("{e}"))?;
    let m = feynkit_model::Model::from_json(&text)
        .map_err(|e| eyre!("FeynKit does not load the model: {e}"))?;
    scheme.check_model(&m).map_err(|e| eyre!("{e}"))?;
    Ok((scheme, Arc::new(m)))
}

fn pid_alive(pid: i32) -> bool {
    // SAFETY: kill with signal 0 only checks for existence.
    unsafe { libc::kill(pid, 0) == 0 || *libc::__errno_location() == libc::EPERM }
}

/// The graphs of a group in `RUN/dots/<group>/` (generated once per run under
/// an exclusive lock; another worker waits for them), with their listing.
/// The count must be `expected` (the plan's).
pub fn ensure_dots(
    run_dir: &Path,
    generator: &(Scheme, Arc<feynkit_model::Model>),
    group: &str,
    class_fields: &[String],
    tuple: &[String],
    order: u32,
    expected: usize,
) -> Result<DotListing> {
    ensure_dots_cut(run_dir, generator, group, class_fields, tuple, order, expected, VertexCut::Uncut)
}

/// [`ensure_dots`] under the run's vertex cut: only the cut's graphs are generated, each checked
/// (`feynkit_renorm::group_graphs::for_each_graph_cut`), and a listing already there must state the cut's loop counts
/// only. The graph files of such a listing are checked by the worker that takes them. A run of the counterterm graphs
/// makes no graph after its freeze, which binds the files that were checked: one that is missing then is refused.
#[allow(clippy::too_many_arguments)]
pub fn ensure_dots_cut(
    run_dir: &Path,
    generator: &(Scheme, Arc<feynkit_model::Model>),
    group: &str,
    class_fields: &[String],
    tuple: &[String],
    order: u32,
    expected: usize,
    cut: VertexCut,
) -> Result<DotListing> {
    let dir = dots_dir(run_dir, group);
    let listing_path = dir.join("graphs.json");
    let lock = run_dir.join("dots").join(format!("{group}.lock"));
    std::fs::create_dir_all(run_dir.join("dots"))?;
    loop {
        if listing_path.exists() {
            let l: DotListing = serde_json::from_str(&std::fs::read_to_string(&listing_path)?)
                .wrap_err_with(|| format!("{}", listing_path.display()))?;
            if l.model_sha256 != generator.0.model_sha256 || l.order != order || l.group != group {
                return Err(eyre!(
                    "{}: generated from another model, order or group (refused)",
                    listing_path.display()
                ));
            }
            if l.ids.len() != expected {
                return Err(eyre!(
                    "group {group}: {} graphs generated, the plan counts {expected} (refused)",
                    l.ids.len()
                ));
            }
            let loops = cut.loops(order as usize);
            if cut.is_cut()
                && let Some((id, n)) = l.ids.iter().map(|id| (id, l.loops.get(id))).find(|(_, n)| !n.is_some_and(|n| loops.contains(n)))
            {
                return Err(eyre!(
                    "REFUSED [{}] {}: the graph {id} has {n:?} integration loops, the run's vertex cut {loops:?} only",
                    cut.outside(),
                    listing_path.display()
                ));
            }
            return Ok(l);
        }
        if cut == VertexCut::Counterterms && frozen_path(run_dir).exists() {
            return Err(eyre!(
                "REFUSED [{GRAPHS_NOT_CHECKED}] {}: no list of the graphs, and after the freeze none are made",
                listing_path.display()
            ));
        }
        let me = format!(
            "{} {} {}",
            std::process::id(),
            gammaloop_renorm::fsutil::host_name(),
            utc_stamp()
        );
        if create_exclusive(&lock, me.as_bytes())? {
            let r = generate_dots(run_dir, generator, group, class_fields, tuple, order, cut, &lock);
            let _ = std::fs::remove_file(&lock);
            r?;
            continue;
        }
        // another process generates: wait; a lock whose holder died is removed
        let holder = std::fs::read_to_string(&lock).unwrap_or_default();
        let mut it = holder.split_whitespace();
        let pid: Option<i32> = it.next().and_then(|p| p.parse().ok());
        let host = it.next().unwrap_or("");
        let age = gammaloop_renorm::fsutil::age_s(&lock).unwrap_or(0.0);
        let dead =
            host == gammaloop_renorm::fsutil::host_name() && pid.is_some_and(|p| !pid_alive(p));
        if dead || age > 900.0 {
            let _ = std::fs::remove_file(&lock);
            continue;
        }
        std::thread::sleep(Duration::from_secs(3));
    }
}

/// The period of the lock's heartbeat ([`LockHeartbeat`]) while a group's graphs are generated: well under the age
/// at which a waiter takes the lock for its dead holder's (900 s, [`ensure_dots`]).
const LOCK_HEARTBEAT: Duration = Duration::from_secs(60);

/// A thread that refreshes a lock file's modification time every `interval` while it lives: the generator hands on
/// no graph while it enumerates the topologies and the interaction assignments, which can outlast the age at which a
/// waiter removes the lock ([`ensure_dots`]); the touches on each graph handed on are kept. Stopped and joined on
/// drop (woken at once, not at its next beat). A touch never creates the file (`fsutil::touch`): a lock removed
/// meanwhile is not brought back.
struct LockHeartbeat {
    beat: Arc<Beat>,
    thread: Option<std::thread::JoinHandle<()>>,
}

struct Beat {
    stop: AtomicBool,
    /// Held while the flag is read before a wait and while it is announced, so a stop is never missed.
    gate: Mutex<()>,
    wake: Condvar,
}

impl LockHeartbeat {
    fn start(lock: PathBuf, interval: Duration) -> Result<Self> {
        let beat = Arc::new(Beat {
            stop: AtomicBool::new(false),
            gate: Mutex::new(()),
            wake: Condvar::new(),
        });
        let shared = Arc::clone(&beat);
        let thread = std::thread::Builder::new()
            .name("dots-lock-heartbeat".into())
            .spawn(move || {
                let mut gate = shared.gate.lock().unwrap_or_else(PoisonError::into_inner);
                let mut next = Instant::now() + interval;
                // a wake-up before the beat (the drop's, or a spurious one) touches nothing
                while !shared.stop.load(Ordering::SeqCst) {
                    let now = Instant::now();
                    if now < next {
                        gate = shared
                            .wake
                            .wait_timeout(gate, next - now)
                            .unwrap_or_else(PoisonError::into_inner)
                            .0;
                    } else {
                        let _ = gammaloop_renorm::fsutil::touch(&lock);
                        next = now + interval;
                    }
                }
            })
            .wrap_err("starting the heartbeat of a group's lock")?;
        Ok(Self {
            beat,
            thread: Some(thread),
        })
    }
}

impl Drop for LockHeartbeat {
    fn drop(&mut self) {
        let beat = &self.beat;
        beat.stop.store(true, Ordering::SeqCst);
        {
            let _gate = beat.gate.lock().unwrap_or_else(PoisonError::into_inner);
            beat.wake.notify_all();
        }
        if let Some(thread) = self.thread.take() {
            let _ = thread.join();
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn generate_dots(
    run_dir: &Path,
    generator: &(Scheme, Arc<feynkit_model::Model>),
    group: &str,
    class_fields: &[String],
    tuple: &[String],
    order: u32,
    cut: VertexCut,
    lock: &Path,
) -> Result<()> {
    // the lock is refreshed while this runs, graph or no graph; joined before the caller removes the lock
    let _heartbeat = LockHeartbeat::start(lock.to_path_buf(), LOCK_HEARTBEAT)?;
    let dir = dots_dir(run_dir, group);
    let tmp = run_dir
        .join("dots")
        .join(format!(".{group}.tmp{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(&tmp)?;
    let request = GroupRequest {
        order: order as usize,
        legs: Legs::ClassTuple {
            fields: class_fields.to_vec(),
            particles: tuple.to_vec(),
        },
        empty_reason: None,
        one_particle_irreducible: true,
    };
    let mut loops = BTreeMap::new();
    let mut last_touch = Instant::now();
    // each DOT is written where the generator builds it and dropped there: no DOT is held, only ids and loop counts
    let io_error: Arc<Mutex<Option<String>>> = Arc::default();
    let (dots, failed) = (tmp.clone(), Arc::clone(&io_error));
    let group_out = for_each_graph_streamed_cut(
        &generator.1,
        &generator.0,
        &request,
        cut,
        1,
        move |_, id, dot| {
            if let Err(e) = std::fs::write(dots.join(format!("{id}.dot")), dot) {
                *failed.lock().unwrap_or_else(PoisonError::into_inner) = Some(e.to_string());
            }
            Ok(())
        },
        &mut |g, ()| {
            loops.insert(g.id, g.loops);
            if last_touch.elapsed() > Duration::from_secs(30) {
                let _ = gammaloop_renorm::fsutil::touch(lock);
                last_touch = Instant::now();
            }
            Ok(())
        },
    )
    .map_err(|e| eyre!("generating group {group}: {e}"))?;
    if let Some(e) = io_error
        .lock()
        .unwrap_or_else(PoisonError::into_inner)
        .take()
    {
        return Err(eyre!("writing the graphs of {group}: {e}"));
    }
    let listing = DotListing {
        group: group.to_owned(),
        model_sha256: generator.0.model_sha256.clone(),
        order,
        per_loops: group_out
            .per_loops
            .iter()
            .map(|(l, n)| (l.to_string(), *n))
            .collect(),
        ids: loops.keys().cloned().collect(),
        loops,
    };
    write_atomic(
        &tmp.join("graphs.json"),
        serde_json::to_string(&listing)?.as_bytes(),
    )?;
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::rename(&tmp, &dir)?;
    Ok(())
}

/// The kernel's CPU seconds (user + system) and RSS of a running process.
fn proc_sample(pid: i32) -> Option<(f64, f64, f64)> {
    let stat = std::fs::read_to_string(format!("/proc/{pid}/stat")).ok()?;
    let rest = &stat[stat.rfind(')')? + 2..];
    let f: Vec<&str> = rest.split_whitespace().collect();
    // fields after the command: state is index 0 (field 3); utime field 14, stime 15, cutime 16, cstime 17
    let tick = clock_ticks();
    let t = |i: usize| {
        f.get(i - 3)
            .and_then(|x| x.parse::<f64>().ok())
            .unwrap_or(0.0)
    };
    let cpu = (t(14) + t(15) + t(16) + t(17)) / tick;
    let status = std::fs::read_to_string(format!("/proc/{pid}/status")).ok()?;
    let kb = |name: &str| {
        status
            .lines()
            .find(|l| l.starts_with(name))
            .and_then(|l| l.split_whitespace().nth(1))
            .and_then(|x| x.parse::<f64>().ok())
            .unwrap_or(0.0)
    };
    Some((cpu, kb("VmRSS:") * 1024.0, kb("VmHWM:") * 1024.0))
}

fn clock_ticks() -> f64 {
    // SAFETY: sysconf has no preconditions.
    let t = unsafe { libc::sysconf(libc::_SC_CLK_TCK) };
    if t > 0 { t as f64 } else { 100.0 }
}

/// What one engine process used.
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq)]
pub struct EngineUse {
    pub rc: Option<i32>,
    pub signal: Option<i32>,
    pub cpu_seconds: f64,
    pub wall_seconds: f64,
    pub peak_rss_bytes: f64,
    /// `wait4`'s `ru_maxrss` (includes the worker's RSS at the fork: not the engine's peak).
    #[serde(default)]
    pub maxrss_with_fork_parent_bytes: f64,
    pub killed_for: Option<String>,
}

impl EngineUse {
    /// The process's peak RSS in MB, bounded from above: the larger of its own sampled high-water mark and
    /// `wait4`'s `ru_maxrss` (exact for the process, but kept across `execve` from the worker at the fork).
    pub fn peak_mb(&self) -> f64 {
        self.peak_rss_bytes.max(self.maxrss_with_fork_parent_bytes) / (1024.0 * 1024.0)
    }
}

/// Counts the lines of a growing file from `offset` on.
fn count_new_lines(path: &Path, offset: &mut u64, lines: &mut usize) {
    let Ok(mut f) = std::fs::File::open(path) else {
        return;
    };
    if f.seek(SeekFrom::Start(*offset)).is_err() {
        return;
    }
    let mut buf = vec![0u8; 1 << 20];
    loop {
        match f.read(&mut buf) {
            Ok(0) | Err(_) => break,
            Ok(n) => {
                *lines += buf[..n].iter().filter(|b| **b == b'\n').count();
                *offset += n as u64;
            }
        }
    }
}

/// Live state of a running engine process (`RUN/live/<unit>.json`).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct LiveFile {
    pub unit: String,
    pub group: String,
    pub chunk: usize,
    pub chunks: usize,
    pub attempt: String,
    pub pid: i32,
    pub host: String,
    pub started_utc: String,
    pub started_s: f64,
    pub updated_utc: String,
    pub updated_s: f64,
    pub cpu_seconds: f64,
    pub rss_bytes: f64,
    pub peak_rss_bytes: f64,
    pub graphs_done: usize,
    pub graphs: usize,
    /// "engine" (a unit's chunk) or "barrier" (the sum of a chunked group).
    pub role: String,
}

/// One line of the ledger: an engine process that ended.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct LedgerLine {
    pub attempt: String,
    pub unit: String,
    pub group: String,
    pub chunk: usize,
    pub role: String,
    pub started_utc: String,
    pub started_s: f64,
    pub ended_utc: String,
    pub ended_s: f64,
    pub usage: EngineUse,
}

/// `RUN/live/<unit file name>.<pid>.json`: one file per engine process, so that the last reading of a killed
/// process stays until the status writer has counted it (a re-run of the unit writes its own file).
pub fn live_path(run_dir: &Path, unit: &str, pid: i32) -> PathBuf {
    run_dir.join("live").join(format!(
        "{}.{pid}.json",
        gammaloop_renorm::config::safe_name(unit)
    ))
}

/// The engine run of one directory: commands, spawn, watch, account.
pub struct EngineRun<'a> {
    pub run_dir: &'a Path,
    pub engine: &'a Path,
    pub model: &'a Path,
    pub settings: &'a Path,
    /// The engine's options of the science.
    pub options: &'a [String],
    /// The engine's wall limit, s (an operations value, `[limits]
    /// engine_wall_limit_s`): `--wall-limit` on the command line, after the
    /// options; never in a work path or an identity.
    pub wall_limit_s: f64,
    pub work: &'a Path,
    pub dots: &'a Path,
    pub order: u32,
    /// For the live file and ledger.
    pub unit: &'a str,
    pub group: &'a str,
    pub chunk: usize,
    pub chunks: usize,
    pub graphs: usize,
    pub role: &'a str,
    pub ledger: PathBuf,
    /// Kill the engine above this RSS (bytes).
    pub rss_guard_bytes: Option<f64>,
    /// Run the engine through this argv prefix (a memory scope).
    pub prefix: Vec<String>,
    /// `--group-record` and `--group-order` (the component route); `false` for the multiplet route's
    /// contracting unit: raw records only (a sum of raw records is refused).
    pub group_record: bool,
}

impl EngineRun<'_> {
    /// The command list of the engine.
    pub fn commands(&self) -> String {
        let q = |p: &Path| p.display().to_string();
        let mut opts: Vec<String> = self.options.to_vec();
        opts.extend(["--wall-limit".to_owned(), self.wall_limit_s.to_string()]);
        let opts = opts.join(" ");
        let renormalize = if self.group_record {
            format!(
                "renormalize -p grp -i grp --records {} --resume {opts} --group-record {} --group-order {}",
                q(&self.work.join("records.jsonl")),
                q(&self.work.join("group.json")),
                self.order
            )
        } else {
            // the multiplet route's contracting unit: no group record of raw records
            format!(
                "renormalize -p grp -i grp --records {} --resume {opts}",
                q(&self.work.join("records.jsonl")),
            )
        };
        let lines = [
            format!("set global file {}", q(self.settings)),
            format!("import model {}", q(self.model)),
            format!("import graphs {} -p grp -i grp", q(self.dots)),
            renormalize,
            "quit".to_owned(),
        ];
        let body: Vec<String> = lines
            .iter()
            .map(|l| format!("  {},", toml_str(l)))
            .collect();
        format!("commands = [\n{}\n]\n", body.join("\n"))
    }

    /// Runs the engine to its end, writing the live file every 5 s and one
    /// ledger line at the end.
    pub fn run(&self) -> Result<EngineUse> {
        std::fs::create_dir_all(self.work)?;
        let cmds = self.work.join("commands.toml");
        std::fs::write(&cmds, self.commands())?;
        let state = self.work.join("state");
        let _ = std::fs::remove_dir_all(&state);
        let log = std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(self.work.join("engine.log"))?;
        let mut argv: Vec<String> = self.prefix.clone();
        argv.push(self.engine.display().to_string());
        argv.extend(
            [
                "--clean-state".to_owned(),
                "-s".into(),
                state.display().to_string(),
                "-n".into(),
                cmds.display().to_string(),
            ]
            .into_iter(),
        );
        let mut cmd = std::process::Command::new(&argv[0]);
        cmd.args(&argv[1..])
            .current_dir(self.work)
            .env("SYMBOLICA_HIDE_BANNER", "1")
            .env("RAYON_NUM_THREADS", "1")
            .env("MALLOC_MMAP_THRESHOLD_", "33554432")
            .env("MALLOC_TRIM_THRESHOLD_", "68719476736")
            .stdin(std::process::Stdio::null())
            .stdout(log.try_clone()?)
            .stderr(log);
        // SAFETY: prctl in the child before exec; async-signal-safe.
        unsafe {
            cmd.pre_exec(|| {
                libc::prctl(libc::PR_SET_PDEATHSIG, libc::SIGKILL);
                Ok(())
            });
        }
        let started_s = gammaloop_renorm::fsutil::now_s();
        let started_utc = utc_stamp();
        let t0 = Instant::now();
        let child = cmd
            .spawn()
            .wrap_err_with(|| format!("starting the engine {}", argv[0]))?;
        let pid = child.id() as i32;
        let attempt = format!(
            "{}-{}-{pid}-{}",
            gammaloop_renorm::fsutil::host_name(),
            self.unit,
            started_s as u64
        );
        let live = live_path(self.run_dir, self.unit, pid);
        std::fs::create_dir_all(live.parent().expect("live dir"))?;
        let records = self.work.join("records.jsonl");
        let (mut offset, mut lines) = (0u64, 0usize);
        let mut last_live = Instant::now() - Duration::from_secs(60);
        let (mut cpu, mut peak) = (0.0f64, 0.0f64);
        let mut killed_for = None;
        let (status, ru) = loop {
            let mut st: libc::c_int = 0;
            // SAFETY: zeroed rusage filled by wait4 for our own child.
            let mut ru: libc::rusage = unsafe { std::mem::zeroed() };
            let r = unsafe { libc::wait4(pid, &mut st, libc::WNOHANG, &mut ru) };
            if r == pid {
                break (st, ru);
            }
            if r < 0 {
                return Err(eyre!(
                    "wait4 on the engine: {}",
                    std::io::Error::last_os_error()
                ));
            }
            if let Some((c, rss, hwm)) = proc_sample(pid) {
                cpu = cpu.max(c);
                peak = peak.max(hwm).max(rss);
                if let Some(g) = self.rss_guard_bytes
                    && rss > g
                    && killed_for.is_none()
                {
                    killed_for = Some(format!(
                        "rss guard: {:.0} MB above the unit's ceiling {:.0} MB",
                        rss / 1e6,
                        g / 1e6
                    ));
                    // SAFETY: our own child.
                    unsafe { libc::kill(pid, libc::SIGKILL) };
                }
                if last_live.elapsed() >= Duration::from_secs(5) {
                    count_new_lines(&records, &mut offset, &mut lines);
                    let lf = LiveFile {
                        unit: self.unit.to_owned(),
                        group: self.group.to_owned(),
                        chunk: self.chunk,
                        chunks: self.chunks,
                        attempt: attempt.clone(),
                        pid,
                        host: gammaloop_renorm::fsutil::host_name(),
                        started_utc: started_utc.clone(),
                        started_s,
                        updated_utc: utc_stamp(),
                        updated_s: gammaloop_renorm::fsutil::now_s(),
                        cpu_seconds: cpu,
                        rss_bytes: rss,
                        peak_rss_bytes: peak,
                        graphs_done: lines,
                        graphs: self.graphs,
                        role: self.role.to_owned(),
                    };
                    let _ = write_atomic(&live, serde_json::to_string(&lf)?.as_bytes());
                    last_live = Instant::now();
                }
            }
            std::thread::sleep(Duration::from_millis(500));
        };
        let tv = |t: libc::timeval| t.tv_sec as f64 + t.tv_usec as f64 / 1e6;
        let usage = EngineUse {
            rc: libc::WIFEXITED(status).then(|| libc::WEXITSTATUS(status)),
            signal: libc::WIFSIGNALED(status).then(|| libc::WTERMSIG(status)),
            cpu_seconds: tv(ru.ru_utime) + tv(ru.ru_stime),
            wall_seconds: t0.elapsed().as_secs_f64(),
            // the engine's own high-water mark (VmHWM of its address space, sampled every 0.5 s): wait4's
            // ru_maxrss is kept across execve on Linux and so holds the worker's RSS at the fork when that is larger
            peak_rss_bytes: peak,
            maxrss_with_fork_parent_bytes: ru.ru_maxrss as f64 * 1024.0,
            killed_for,
        };
        let line = LedgerLine {
            attempt,
            unit: self.unit.to_owned(),
            group: self.group.to_owned(),
            chunk: self.chunk,
            role: self.role.to_owned(),
            started_utc,
            started_s,
            ended_utc: utc_stamp(),
            ended_s: gammaloop_renorm::fsutil::now_s(),
            usage: usage.clone(),
        };
        append_line(&self.ledger, &serde_json::to_string(&line)?)?;
        let _ = std::fs::remove_file(&live);
        let _ = std::fs::remove_dir_all(&state);
        Ok(usage)
    }
}

fn toml_str(s: &str) -> String {
    toml::Value::String(s.to_owned()).to_string()
}

/// The latest record of each graph of a records file (complete lines only). A file that is not there is read as
/// no record (the engine's "no record"); any other failure of the read is an error, never absence; a caller that
/// reads the file itself calls [`latest_records_in`].
pub fn latest_records(path: &Path) -> Result<BTreeMap<String, Value>> {
    let text = match std::fs::read_to_string(path) {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(BTreeMap::new()),
        r => r.wrap_err_with(|| format!("the records {}", path.display()))?,
    };
    latest_records_in(&text, path)
}

/// The latest record of each graph of the text of a records file (complete lines only; `path` names it in
/// messages).
pub fn latest_records_in(text: &str, path: &Path) -> Result<BTreeMap<String, Value>> {
    latest_records_in_by(text, path, |_, _| {})
}

/// [`latest_records_in`] that also hands each line it keeps for a graph to `per_line(id, line)`, in the file's order
/// (a later line of the same graph comes later, and the format check reads the line's format members from its
/// bytes).
pub fn latest_records_in_by(
    text: &str,
    path: &Path,
    mut per_line: impl FnMut(&str, &str),
) -> Result<BTreeMap<String, Value>> {
    let mut out = BTreeMap::new();
    for line in text.split_inclusive('\n') {
        if !line.ends_with('\n') {
            break;
        }
        let v: Value = serde_json::from_str(line.trim_end())
            .wrap_err_with(|| format!("{}: a line that is not JSON", path.display()))?;
        if let Some(id) = v["id"].as_str() {
            per_line(id, line.trim_end());
            out.insert(id.to_owned(), v);
        }
    }
    Ok(out)
}

/// THE RULE of a record's raw check flags (the end gate's, [`crate::groups_gate::RawFacts`]): CLEAR only when
/// `checks` is an object, each of [`crate::groups_gate::RAW_FLAGS`] is present in it, and EVERY value in it is
/// exactly `false`. Anything else is not clear: no object, a missing flag, a non-boolean, any value that is not
/// `false`. The one definition: [`record_unclean`] and the gate's `flags_clear` both call it.
pub fn record_flags_clear(r: &Value) -> bool {
    use crate::groups_gate::RAW_FLAGS;
    r["checks"]
        .as_object()
        .is_some_and(|m| RAW_FLAGS.iter().all(|f| m.contains_key(*f)) && m.values().all(|x| x.as_bool() == Some(false)))
}

/// Whether a record is UNCLEAN: its raw check flags (`checks`: auxiliary mass, logarithm, master constant,
/// floating-point number) are not clear ([`record_flags_clear`], the end gate's rule; before, only a raised flag
/// counted, so a record without `checks`, with a flag missing or with a non-boolean flag was counted clean). Such a
/// record is refused by the port, so its group is never done.
pub fn record_unclean(r: &Value) -> bool {
    !record_flags_clear(r)
}

/// Whether a record was cleaned by the engine's exact reduction (`removed_by_exact_reduction` or
/// `exact_reduction` set and not false/empty/zero).
pub fn record_cleaned(r: &Value) -> bool {
    ["removed_by_exact_reduction", "exact_reduction"]
        .iter()
        .any(|k| match &r[*k] {
            Value::Null | Value::Bool(false) => false,
            Value::Number(n) => n.as_f64().is_some_and(|x| x != 0.0),
            Value::Array(a) => !a.is_empty(),
            Value::Object(o) => !o.is_empty(),
            Value::String(t) => !t.is_empty(),
            _ => true,
        })
}

/// The verdict on a chunk's records: every graph `ok` (and the group record
/// listing exactly them), else the first graph that is not, by status.
pub fn chunk_verdict(
    ids: &[String],
    records: &BTreeMap<String, Value>,
) -> std::result::Result<(), (String, String, String)> {
    for id in ids {
        match records.get(id) {
            Some(r) if r["status"].as_str() == Some("ok") => {}
            Some(r) => {
                let status = r["status"].as_str().unwrap_or("?").to_owned();
                let err = r["error"].as_str().or(r["reason"].as_str()).unwrap_or("");
                // the refusal's name first (e.g. SplitLimit), then the engine's text
                let err = match r["refusal"].as_str() {
                    Some(name) => format!("{name}: {err}"),
                    None => err.to_owned(),
                };
                return Err((id.clone(), status, err));
            }
            None => return Err((id.clone(), "no record".into(), String::new())),
        }
    }
    Ok(())
}

/// THE ONE MAPPING of a chunk's engine records and exit, for both routes: `Ok` when every graph is `ok` and the
/// engine ended with status 0; otherwise `Err` with the OBSERVED cause, a failure and never a result: the first
/// graph that is not `ok` with its status and the engine's text (`refused`, `failed`, `timed_out`, no record, a
/// status the runner does not know), or every graph ok but the engine ended abnormally. `engine` names the engine's
/// exit for the message.
pub fn chunk_outcome(
    group: &str,
    chunk: usize,
    ids: &[String],
    records: &BTreeMap<String, Value>,
    engine: &str,
    exited_ok: bool,
) -> std::result::Result<(), String> {
    let Err((id, status, err)) = chunk_verdict(ids, records) else {
        return if exited_ok {
            Ok(())
        } else {
            Err(format!(
                "group {group} chunk {chunk}: every graph ok but the engine ended abnormally ({engine})"
            ))
        };
    };
    Err(format!(
        "group {group} chunk {chunk}: graph {id}: {status}{}{} ({engine})",
        if err.is_empty() { "" } else { ": " },
        err.chars().take(400).collect::<String>(),
    ))
}

/// FRESH UNIT WORK: before an engine of a chunk starts, a work directory that an earlier evaluation of the chunk left
/// (one that failed, or died: its journal of charged starts and its records, which the engine's `--resume` would
/// replay, so that it could write `failed` without evaluating) is set aside, never reused; what it holds stays as the
/// evidence of that evaluation. Returns where it went (`None`: there was none).
///
/// The destination is `{name}.earlier-{millis}-{pid}` ([`set_aside_as`]). Two set-asides of one work directory within
/// one millisecond in one process have the same stamp: the second one renamed onto the first one's non-empty
/// directory and failed ("Directory not empty", the inferred cause of a failure once seen). It now takes the next
/// free name, `….1`, `….2`, … up to [`SET_ASIDE_CANDIDATES`] names, and never replaces an earlier set-aside or
/// anything else at a candidate name. This relies on the single-writer contract of a run directory: one worker at a
/// time evaluates a chunk and owns its work directory and the names beside it.
pub fn fresh_work(work: &Path) -> Result<Option<PathBuf>> {
    match std::fs::symlink_metadata(work) {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        r => r.wrap_err_with(|| format!("the work directory {}", work.display()))?,
    };
    let stamp = format!("{}-{}", (gammaloop_renorm::fsutil::now_s() * 1000.0) as u64, std::process::id());
    set_aside_as(work, &stamp, SET_ASIDE_CANDIDATES).map(Some)
}

/// The most names one set-aside tries ([`set_aside_as`]): `{name}.earlier-{stamp}`, then `.1` to `.63`.
pub const SET_ASIDE_CANDIDATES: usize = 64;

/// A set-aside found every one of its candidate names taken ([`set_aside_as`]); nothing was moved.
#[derive(Debug)]
pub struct SetAsideNamesTaken {
    /// The work directory, still in place.
    pub work: PathBuf,
    /// The first candidate, `{name}.earlier-{stamp}`.
    pub base: PathBuf,
    /// How many names were tried: the base, then `.1` to `.{bound - 1}`.
    pub bound: usize,
}

impl std::fmt::Display for SetAsideNamesTaken {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "setting the earlier work directory {} aside: SetAsideNamesTaken: all {} candidate names from {} on are \
             taken; nothing was moved",
            self.work.display(),
            self.bound,
            self.base.display()
        )
    }
}

impl std::error::Error for SetAsideNamesTaken {}

/// Sets `work` aside under the first free name of `{name}.earlier-{stamp}`, `{name}.earlier-{stamp}.1`, … (at most
/// `max_candidates` names) and returns it. A rename never replaces what is at a candidate name, of any kind (an empty
/// directory included): it moves on to the next name ONLY when the destination exists; every other error is the
/// failure "setting the earlier work directory … aside" with its source error, and with every name taken the error is
/// [`SetAsideNamesTaken`]. Nothing is deleted, retried or waited for, and no earlier directory is changed.
fn set_aside_as(work: &Path, stamp: &str, max_candidates: usize) -> Result<PathBuf> {
    let name = work.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let base = work.with_file_name(format!("{name}.earlier-{stamp}"));
    for i in 0..max_candidates {
        let candidate = if i == 0 { base.clone() } else { work.with_file_name(format!("{name}.earlier-{stamp}.{i}")) };
        match rename_no_replace(work, &candidate) {
            Ok(()) => return Ok(candidate),
            Err(e) if destination_exists(&e) => continue,
            Err(e) => {
                return Err(e).wrap_err_with(|| format!("setting the earlier work directory {} aside", work.display()));
            }
        }
    }
    Err(SetAsideNamesTaken { work: work.to_path_buf(), base, bound: max_candidates }.into())
}

/// Whether a rename failed because its destination exists (EEXIST, or ENOTEMPTY where the platform reports it).
fn destination_exists(e: &std::io::Error) -> bool {
    matches!(e.kind(), std::io::ErrorKind::AlreadyExists | std::io::ErrorKind::DirectoryNotEmpty)
}

/// Renames `from` to `to` unless something exists at `to`: on Linux atomically, `renameat2` with `RENAME_NOREPLACE`.
#[cfg(target_os = "linux")]
fn rename_no_replace(from: &Path, to: &Path) -> std::io::Result<()> {
    use std::os::unix::ffi::OsStrExt;
    let c = |p: &Path| {
        std::ffi::CString::new(p.as_os_str().as_bytes())
            .map_err(|_| std::io::Error::from(std::io::ErrorKind::InvalidInput))
    };
    let (from, to) = (c(from)?, c(to)?);
    let r =
        unsafe { libc::renameat2(libc::AT_FDCWD, from.as_ptr(), libc::AT_FDCWD, to.as_ptr(), libc::RENAME_NOREPLACE) };
    if r == 0 { Ok(()) } else { Err(std::io::Error::last_os_error()) }
}

/// Renames `from` to `to` unless something exists at `to`: elsewhere a check, then the rename. Not atomic: it relies on
/// the single-writer contract of a run directory (no other writer creates a candidate name between the two steps).
#[cfg(not(target_os = "linux"))]
fn rename_no_replace(from: &Path, to: &Path) -> std::io::Result<()> {
    match std::fs::symlink_metadata(to) {
        Ok(_) => return Err(std::io::Error::from(std::io::ErrorKind::AlreadyExists)),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
        Err(e) => return Err(e),
    }
    std::fs::rename(from, to)
}

/// The work directory of a chunk: its inputs and graph ids in the name.
fn work_dir(run_dir: &Path, group: &str, chunk: usize, digest: &str) -> PathBuf {
    run_dir
        .join("work")
        .join(group)
        .join(format!("c{chunk}-{}", &digest[..12]))
}

impl GroupsWorker {
    /// THE work directory of a chunk with the graphs `ids` (and the sha256 of their list), as the evaluation opens
    /// it: the work digest of the run's inputs, the science's options, the graphs and the order (the tests
    /// call this very construction).
    fn work_path(&self, p: &Payload, ids: &[String]) -> Result<(PathBuf, String)> {
        let ids_sha = sha256_hex(ids.join("\n").as_bytes());
        let digest = self.work_digest(&ids_sha, p.order)?;
        Ok((work_dir(&self.run_dir, &p.group, p.chunk, &digest), ids_sha))
    }

    /// The digest of a chunk's work directory: the engine, model and settings
    /// files, the science's engine options (never the wall limit), the chunk's
    /// graph ids and the order.
    fn work_digest(&self, ids_sha: &str, order: u32) -> Result<String> {
        Ok(sha256_hex(
            [
                file_sha256(&self.engine)?,
                file_sha256(&self.model)?,
                file_sha256(&self.settings)?,
                self.options.join(" "),
                ids_sha.to_owned(),
                order.to_string(),
            ]
            .join("\0")
            .as_bytes(),
        ))
    }

    /// The unit's values; `Err` is a failure at the step `stage` names when it returns.
    fn evaluate_inner(&mut self, unit: &UnitSpec, stage: &mut &'static str) -> Result<UnitOutcome> {
        *stage = "payload";
        let p: Payload =
            serde_json::from_value(unit.payload.clone()).wrap_err("the unit's payload")?;
        *stage = "generation";
        if self.generator.is_none() {
            self.generator = Some(load_generator(&self.model)?);
        }
        let generator = self.generator.as_ref().expect("loaded");
        let listing = ensure_dots(
            &self.run_dir,
            generator,
            &p.group,
            &p.class_fields,
            &p.tuple,
            p.order,
            p.graphs_total,
        )?;
        *stage = "work";
        let ids: Vec<String> = listing.ids[p.first..p.end].to_vec();
        let (work, ids_sha) = self.work_path(&p, &ids)?;
        if let Some(aside) = fresh_work(&work)? {
            eprintln!("groups: unit {}: an earlier work directory set aside as {}", unit.id, aside.display());
        }
        let dots = work.join("dots");
        std::fs::create_dir_all(&dots)?;
        let src = dots_dir(&self.run_dir, &p.group);
        for id in &ids {
            let link = dots.join(format!("{id}.dot"));
            if !link.exists() {
                std::os::unix::fs::symlink(src.join(format!("{id}.dot")), &link)?;
            }
        }
        // the chunk's group record is rewritten by this run
        let _ = std::fs::remove_file(work.join("group.json"));
        let run = EngineRun {
            run_dir: &self.run_dir,
            engine: &self.engine,
            model: &self.model,
            settings: &self.settings,
            options: &self.options,
            wall_limit_s: self.wall_limit_s,
            work: &work,
            dots: &dots,
            order: p.order,
            unit: &unit.id,
            group: &p.group,
            chunk: p.chunk,
            chunks: p.chunks,
            graphs: ids.len(),
            role: "engine",
            ledger: self
                .run_dir
                .join("ledger")
                .join(format!("node{}.w{}.jsonl", self.node, self.worker)),
            // the DRIVER's guard watches the engine (the worker's scope's anonymous memory, the lane's
            // guard or the unit's ceiling, whichever is larger) and kills the worker, the engine dies with it
            rss_guard_bytes: None,
            prefix: Vec::new(),
            group_record: true,
        };
        *stage = "engine";
        let usage = run.run()?;
        self.children_peak_mb = self.children_peak_mb.max(usage.peak_mb());
        let rel = |q: &Path| {
            q.strip_prefix(&self.run_dir)
                .unwrap_or(q)
                .display()
                .to_string()
        };
        let mut record = json!({
            "group": p.group, "chunk": p.chunk, "chunks": p.chunks, "graphs": ids.len(),
            "first": p.first, "end": p.end, "graph_ids_sha256": ids_sha,
            "cpu_seconds": usage.cpu_seconds, "wall_seconds": usage.wall_seconds,
            "peak_rss_bytes": usage.peak_rss_bytes, "engine_rc": usage.rc, "engine_signal": usage.signal,
            "work_dir": rel(&work),
        });
        if usage.killed_for.is_some() || usage.signal.is_some() {
            // the engine was killed (the unit's memory ceiling here, the slice's OOM killer, an operator): a failure
            // with what was observed; the driver's crash rules decide (re-queued once, then the heavy lane alone,
            // then quarantined), and the next evaluation starts on fresh work
            return Err(eyre!(
                "group {} chunk {}: the engine was killed ({}, signal {:?})",
                p.group,
                p.chunk,
                usage.killed_for.as_deref().unwrap_or("not by this worker"),
                usage.signal
            ));
        }
        *stage = "records";
        let records = latest_records(&work.join("records.jsonl"))?;
        let engine = format!("engine rc {:?}, signal {:?}", usage.rc, usage.signal);
        chunk_outcome(&p.group, p.chunk, &ids, &records, &engine, usage.rc == Some(0)).map_err(|cause| eyre!(cause))?;
        // the key form: frozen at the run's first chunk, the same for every later one (compared, never read)
        *stage = "key_form";
        let forms: BTreeSet<&str> = records
            .values()
            .filter_map(|r| r["key_form"].as_str())
            .collect();
        if forms.len() != 1 {
            return Err(eyre!("group {} chunk {}: key forms {forms:?} in one chunk", p.group, p.chunk));
        }
        let form = forms.into_iter().next().expect("one");
        let kf = frozen_key_form_path(&self.run_dir);
        if !create_exclusive(&kf, form.as_bytes())? {
            let was = std::fs::read_to_string(&kf)?;
            if was != form {
                return Err(eyre!(
                    "group {} chunk {}: key form {form:?}, the run is frozen to {was:?} (refused)",
                    p.group,
                    p.chunk
                ));
            }
        }
        record["key_form"] = json!(form);
        *stage = "group_record";
        let group_path = work.join("group.json");
        let doc: Value = serde_json::from_str(
            &std::fs::read_to_string(&group_path).wrap_err("the chunk's group record")?,
        )?;
        let members: BTreeSet<String> = doc["graphs"]
            .as_array()
            .into_iter()
            .flatten()
            .filter_map(|g| g["id"].as_str().map(str::to_owned))
            .collect();
        let want: BTreeSet<String> = ids.iter().cloned().collect();
        let (rows, keys) = group_record_keys(&doc, p.order, &p.group, p.chunk)?;
        record["group_record_keys"] = json!(keys);
        record["group_record_sha256"] = json!(file_sha256(&group_path)?);
        record["records_sha256"] = json!(file_sha256(&work.join("records.jsonl"))?);
        let unclean: Vec<&String> = ids
            .iter()
            .filter(|id| records.get(*id).is_some_and(record_unclean))
            .collect();
        let cleaned = ids
            .iter()
            .filter(|id| records.get(*id).is_some_and(record_cleaned))
            .count();
        record["unclean_records"] = json!(unclean.len());
        record["unclean_graphs"] = json!(unclean.iter().take(20).collect::<Vec<_>>());
        record["cleaned_records"] = json!(cleaned);
        let mut checks = BTreeMap::new();
        checks.insert("every_graph_of_the_chunk_ok".to_owned(), true);
        // a record with a raised check flag is refused by the port: the chunk (and its group) is not done
        checks.insert("no_unclean_record".to_owned(), unclean.is_empty());
        checks.insert(
            "group_record_members_are_the_chunk".to_owned(),
            members == want,
        );
        Ok(UnitOutcome::Values {
            rows,
            checks,
            record,
        })
    }
}

/// The rows and the keys of a chunk's group record (`group.json`). The list `keys` is read by name: a missing (or
/// `null`) or mistyped `keys` is refused, never read as no keys (as `renormalize::group_sum` reads a record's list).
/// Each key's coordinate is read by THE key reader (`direct_admission::key_coordinate`) and narrowed to the row's
/// `i32` by name (guard 5: `as i32` read r = 2^32 as 0). `order`: the rows' loops.
fn group_record_keys(doc: &Value, order: u32, group: &str, chunk: usize) -> Result<(Vec<Row>, Vec<Value>)> {
    let list = match &doc["keys"] {
        Value::Array(list) => list,
        Value::Null => {
            return Err(eyre!(
                "REFUSED [MissingList] at groups::evaluate_inner: group {group} chunk {chunk}: the group record has no \
                 list `keys`"
            ));
        }
        other => {
            return Err(eyre!(
                "REFUSED [NotAList] at groups::evaluate_inner: group {group} chunk {chunk}: the group record's `keys` \
                 is not a list: {other}"
            ));
        }
    };
    let mut rows = Vec::new();
    let mut keys = Vec::new();
    for k in list {
        let (Some((r, kk)), Some(v)) = (feynkit_renorm::direct_admission::key_coordinate(k), k["value"].as_str()) else {
            return Err(eyre!(
                "group {group} chunk {chunk}: a key without a coordinate (r, k) of u32 or a value: {k}"
            ));
        };
        let site = "groups::evaluate_inner";
        let key: (i32, i32) = (
            feynkit_renorm::exact_int::narrow(site, "a key's r", r)?,
            feynkit_renorm::exact_int::narrow(site, "a key's k", kk)?,
        );
        rows.push(Row {
            key,
            loops: order,
            channel: String::new(),
            invariant: String::new(),
            coupling: String::new(),
            value: v.to_owned(),
        });
        keys.push(json!({"k": kk, "r": r, "value": v}));
    }
    Ok((rows, keys))
}

impl UnitEvaluator for GroupsWorker {
    fn evaluate(
        &mut self,
        unit: &UnitSpec,
        _store: &mut dyn DeltaStore,
    ) -> std::result::Result<UnitOutcome, UnitFailure> {
        self.children_peak_mb = 0.0;
        let mut stage = "start";
        self.evaluate_inner(unit, &mut stage)
            .map_err(|e| UnitFailure::new(stage, format!("{e:#}")))
    }

    fn children_peak_rss_mb(&self) -> Option<f64> {
        (self.children_peak_mb > 0.0).then_some(self.children_peak_mb)
    }
}

/// The units' records in the verified result files: unit id -> (outcome).
fn outcomes(files: &[PathBuf]) -> Result<BTreeMap<String, UnitOutcome>> {
    let mut out = BTreeMap::new();
    for f in files {
        let r = gammaloop_renorm::chunkfile::read_result(f, None)
            .map_err(|e| eyre!("{}: {e:?}", f.display()))?;
        for u in r.units {
            out.insert(u.unit, u.outcome);
        }
    }
    Ok(out)
}

fn barrier(cfg: &GroupsConfig, ctx: &BarrierContext) -> Result<BarrierOutcome> {
    let plan = {
        let model_sha = file_sha256(input(ctx.inputs, "rules")?)?;
        read_plan(
            input(ctx.inputs, "plan")?,
            cfg.order,
            &model_sha,
            cfg.max_graphs_per_chunk,
        )?
    };
    let sel = selection(cfg, &plan)?;
    let outs = outcomes(ctx.result_files)?;
    let groups_dir = ctx.out_dir.join("groups");
    std::fs::create_dir_all(&groups_dir)?;
    let mut summary = Vec::new();
    let mut notes = BTreeMap::new();
    let mut written_ok = true;
    let mut relabeller: Option<Relabeller> = None;
    let (mut done, mut failed, mut partial, mut no_graphs) = (0usize, 0usize, 0usize, 0usize);
    for g in plan.iter().filter(|g| sel.contains_key(&g.id)) {
        let Some(total) = g.total.filter(|n| *n > 0) else {
            no_graphs += 1;
            summary.push(json!({"id": g.id, "state": "no_graphs", "reason": g.no_graphs_reason}));
            continue;
        };
        let bounds = chunk_bounds(total, cfg.max_graphs_per_chunk);
        let mut chunk_records = Vec::new();
        let mut failure = None;
        for k in 0..bounds.len() {
            match outs.get(&unit_id(&g.id, k)) {
                Some(UnitOutcome::Values { record, .. }) => {
                    let n = record["unclean_records"].as_u64().unwrap_or(0);
                    if n > 0 {
                        failure.get_or_insert(format!("unclean records: {n} (chunk {k})"));
                    }
                    chunk_records.push(record.clone())
                }
                None => {}
            }
        }
        if let Some(reason) =
            failure.or_else(|| ctx.sums.incomplete.get(&g.id).map(|v| v.join("; ")))
        {
            failed += 1;
            summary.push(json!({"id": g.id, "state": "failed", "reason": reason}));
            continue;
        }
        if chunk_records.len() < bounds.len() {
            partial += 1;
            notes.insert(
                format!("partial {}", g.id),
                format!(
                    "{} of {} chunks run (selection: {}): no group record",
                    chunk_records.len(),
                    bounds.len(),
                    cfg.selection_reason.as_deref().unwrap_or("")
                ),
            );
            summary.push(json!({"id": g.id, "state": "partial", "chunks_done": chunk_records.len(), "chunks": bounds.len()}));
            continue;
        }
        let out = groups_dir.join(format!("{}.json", g.id));
        let r = if chunk_records.len() == 1 {
            let src = ctx
                .run_dir
                .join(chunk_records[0]["work_dir"].as_str().unwrap_or(""))
                .join("group.json");
            let sha = file_sha256(&src)?;
            if Some(sha.as_str()) != chunk_records[0]["group_record_sha256"].as_str() {
                Err(eyre!(
                    "{}: the chunk's group record changed since its unit (sha256)",
                    src.display()
                ))
            } else {
                std::fs::copy(&src, &out)
                    .map(|_| ())
                    .map_err(|e| eyre!("{e}"))
            }
        } else {
            sum_chunks(cfg, ctx, g, &chunk_records, &out)
        };
        let r = r.and_then(|()| relabel_members(ctx, g, &out, &groups_dir, &mut relabeller));
        match r {
            Ok(members) => {
                done += 1;
                summary.push(json!({"id": g.id, "state": "done", "chunks": bounds.len(),
                    "group_record": format!("groups/{}.json", g.id), "sha256": file_sha256(&out)?,
                    "members_relabelled": members}));
            }
            Err(e) => {
                written_ok = false;
                failed += 1;
                summary.push(
                    json!({"id": g.id, "state": "failed", "reason": format!("barrier sum: {e:#}")}),
                );
            }
        }
    }
    let summary_path = ctx.out_dir.join("groups.json");
    write_atomic(
        &summary_path,
        serde_json::to_string_pretty(&json!({"groups": summary, "done": done, "failed": failed,
            "partial": partial, "no_graphs": no_graphs}))?
        .as_bytes(),
    )?;
    let mut checks = BTreeMap::new();
    checks.insert(
        "every_summable_group_has_its_group_record".to_owned(),
        written_ok,
    );
    notes.insert(
        "groups".into(),
        format!("{done} done, {failed} failed, {partial} partial, {no_graphs} without graphs"),
    );
    Ok(BarrierOutcome {
        outputs: BTreeMap::from([("groups".to_owned(), summary_path)]),
        checks,
        notes,
    })
}

/// What the barrier needs to relabel: the engine's model, the scheme's settings and the particles' parity.
struct Relabeller {
    model: gammalooprs::model::Model,
    settings: gammalooprs::uv::UVgenerationSettings,
    odd: BTreeMap<String, bool>,
    codes: BTreeMap<String, (i64, String)>,
}

/// The group records of the orbit's other members, by the exact relabelling of
/// the representative's (`gammalooprs::uv::relabel`), into `groups/<member id>.json`;
/// returns their ids.
fn relabel_members(
    ctx: &BarrierContext,
    g: &PlannedGroup,
    rep_record: &Path,
    groups_dir: &Path,
    relabeller: &mut Option<Relabeller>,
) -> Result<Vec<String>> {
    if g.members.is_empty() {
        return Ok(Vec::new());
    }
    if relabeller.is_none() {
        let _ = gammalooprs::initialisation::initialise();
        let text = std::fs::read_to_string(input(ctx.inputs, "rules")?)?;
        let extras =
            feynkit_renorm::group_plan::particle_extras(&text).map_err(|e| eyre!("{e}"))?;
        *relabeller = Some(Relabeller {
            model: gammalooprs::uv::bmhv_order1::model(&text)?,
            settings: gammalooprs::uv::bmhv_order1::bmhv(
                gammalooprs::uv::bmhv_order1::RouteSettings {
                    max_split_gammas: gammalooprs::uv::BmhvSchemeSettings::default()
                        .max_split_gammas,
                    loop_momentum_rule: false,
                },
            ),
            odd: extras.into_iter().map(|(k, e)| (k, e.odd)).collect(),
            codes: serde_json::from_str::<Value>(&text)?["particles"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|p| {
                    Some((
                        p["name"].as_str()?.to_owned(),
                        (p["pdg_code"].as_i64()?, p["antiname"].as_str()?.to_owned()),
                    ))
                })
                .collect(),
        });
    }
    let rl = relabeller.as_ref().expect("set");
    let rec: Value = serde_json::from_str(&std::fs::read_to_string(rep_record)?)?;
    let mut ids = Vec::new();
    for (components, permutation, sign) in &g.members {
        let r = gammalooprs::uv::relabel::Relabelling {
            class: g.class_fields.clone(),
            representative: g.tuple.clone(),
            member: components.clone(),
            permutation: permutation.clone(),
            odd: g
                .tuple
                .iter()
                .map(|p| rl.odd.get(p).copied().unwrap_or(false))
                .collect(),
            representative_id: g.id.clone(),
            member_id: feynkit_renorm::group_plan::group_id(&g.class_fields, components),
            particles: rl.codes.clone(),
        };
        if r.sign() != *sign {
            return Err(eyre!(
                "member {components:?} of {}: the plan's sign {sign} is not the rule's {}",
                g.id,
                r.sign()
            ));
        }
        let mut doc =
            gammalooprs::uv::relabel::relabel_record(&rl.settings, &rl.model, &rec, &r, *sign)?;
        doc["group"] = json!(r.member_id);
        let path = groups_dir.join(format!("{}.json", r.member_id));
        write_atomic(&path, (serde_json::to_string(&doc)? + "\n").as_bytes())?;
        ids.push(r.member_id);
    }
    Ok(ids)
}

/// The group record of a chunked group: the engine's own group sum over the
/// union of its chunks' per-graph records (`--resume`: every graph is
/// skipped as recorded).
fn sum_chunks(
    cfg: &GroupsConfig,
    ctx: &BarrierContext,
    g: &PlannedGroup,
    chunks: &[Value],
    out: &Path,
) -> Result<()> {
    let work = ctx.out_dir.join("sum").join(&g.id);
    let _ = std::fs::remove_dir_all(&work);
    std::fs::create_dir_all(&work)?;
    let mut all = String::new();
    for c in chunks {
        let f = ctx
            .run_dir
            .join(c["work_dir"].as_str().unwrap_or(""))
            .join("records.jsonl");
        let text = std::fs::read_to_string(&f).wrap_err_with(|| format!("{}", f.display()))?;
        if Some(sha256_hex(text.as_bytes()).as_str()) != c["records_sha256"].as_str() {
            return Err(eyre!(
                "{}: the chunk's records changed since its unit (sha256)",
                f.display()
            ));
        }
        all.push_str(&text);
    }
    std::fs::write(work.join("records.jsonl"), all)?;
    let engine = input(ctx.inputs, "engine")?;
    let model = input(ctx.inputs, "rules")?;
    let settings = input(ctx.inputs, "settings")?;
    let dots = dots_dir(ctx.run_dir, &g.id);
    let mut prefix = gammaloop_renorm::numa::scope_prefix("gamma5-groups-barrier.slice");
    prefix.push("-p".into());
    prefix.push(format!("MemoryMax={}M", ctx.barrier_memory_max_mb as u64));
    let run = EngineRun {
        run_dir: ctx.run_dir,
        engine,
        model,
        settings,
        options: &cfg.engine_options,
        wall_limit_s: ctx.engine_wall_limit_s,
        work: &work,
        dots: &dots,
        order: cfg.order,
        unit: &format!("{}#sum", g.id),
        group: &g.id,
        chunk: chunks.len(),
        chunks: chunks.len(),
        graphs: g.total.unwrap_or(0),
        role: "barrier",
        ledger: ctx.run_dir.join("ledger").join("barrier.jsonl"),
        rss_guard_bytes: None,
        prefix,
        group_record: true,
    };
    let usage = run.run()?;
    if usage.rc != Some(0) {
        return Err(eyre!(
            "the engine's group sum ended with rc {:?} signal {:?}",
            usage.rc,
            usage.signal
        ));
    }
    // every graph was skipped as recorded: the records file is unchanged
    let records = latest_records(&work.join("records.jsonl"))?;
    let n: usize = chunks
        .iter()
        .map(|c| c["graphs"].as_u64().unwrap_or(0) as usize)
        .sum();
    if records.len() != n || n != g.total.unwrap_or(0) {
        return Err(eyre!(
            "{} records for {n} chunk graphs of {:?} in the group",
            records.len(),
            g.total
        ));
    }
    std::fs::copy(work.join("group.json"), out)?;
    Ok(())
}

#[cfg(test)]
mod projection_tests;

#[cfg(test)]
mod preuse_tests;

#[cfg(test)]
mod fresh_work_tests;

#[cfg(test)]
mod tests {
    use super::*;

    /// The heartbeat of a group's lock: it refreshes an old lock while it lives, a drop stops it at once (also in the
    /// middle of a long interval), and nothing touches the lock after the drop.
    #[test]
    fn the_lock_heartbeat_refreshes_the_lock_until_dropped() {
        let d = tempfile::tempdir().unwrap();
        let lock = d.path().join("g.lock");
        std::fs::write(&lock, "1 host stamp").unwrap();
        let age = || gammaloop_renorm::fsutil::age_s(&lock).unwrap();
        let make_old = || {
            let old = std::time::SystemTime::now() - Duration::from_secs(3600);
            let f = std::fs::File::options().write(true).open(&lock).unwrap();
            f.set_modified(old).unwrap();
        };
        make_old();
        assert!(age() > 3000.0);
        let beat = LockHeartbeat::start(lock.clone(), Duration::from_millis(20)).unwrap();
        let t = Instant::now();
        while age() > 60.0 {
            assert!(
                t.elapsed() < Duration::from_secs(30),
                "the heartbeat never refreshed the lock"
            );
            std::thread::sleep(Duration::from_millis(10));
        }
        drop(beat);
        make_old();
        std::thread::sleep(Duration::from_millis(200));
        assert!(age() > 3000.0, "the lock was touched after the drop");
        // a drop wakes the thread: it does not wait for the next beat
        let long = LockHeartbeat::start(lock.clone(), Duration::from_secs(3600)).unwrap();
        let t = Instant::now();
        drop(long);
        assert!(t.elapsed() < Duration::from_secs(10), "{:?}", t.elapsed());
        assert!(age() > 3000.0, "no beat before the first interval");
        // a lock removed meanwhile is not brought back
        let beat = LockHeartbeat::start(lock.clone(), Duration::from_millis(20)).unwrap();
        std::fs::remove_file(&lock).unwrap();
        std::thread::sleep(Duration::from_millis(100));
        drop(beat);
        assert!(!lock.exists());
    }

    /// `target` made unreadable (`mode`), `read` fails naming `named` and the error; it reads a path that does
    /// not exist as absence. Run as root, nothing is unreadable.
    fn unreadable_is_an_error_never_absence(target: &Path, mode: u32, named: &Path, read: impl Fn() -> Result<bool>) {
        use std::os::unix::fs::PermissionsExt;
        let restore = std::fs::metadata(target).unwrap().permissions();
        std::fs::set_permissions(target, std::fs::Permissions::from_mode(mode)).unwrap();
        let root = std::fs::symlink_metadata(named).is_ok() && std::fs::File::open(named).is_ok();
        let r = read();
        std::fs::set_permissions(target, restore).unwrap();
        if !root {
            let e = format!("{:#}", r.unwrap_err());
            assert!(e.contains(&named.display().to_string()) && e.contains("ermission denied"), "{e}");
        }
    }

    #[test]
    fn an_unreadable_records_file_is_an_error_never_absence() {
        let d = tempfile::tempdir().unwrap();
        let rec = d.path().join("records.jsonl");
        std::fs::write(&rec, "{\"id\":\"g\"}\n").unwrap();
        assert!(latest_records(&d.path().join("none")).unwrap().is_empty());
        unreadable_is_an_error_never_absence(&rec, 0o000, &rec, || latest_records(&rec).map(|m| m.is_empty()));
    }

    #[test]
    fn an_unreadable_work_directory_is_an_error_never_absence() {
        let d = tempfile::tempdir().unwrap();
        let work = d.path().join("p").join("c0-x");
        std::fs::create_dir_all(&work).unwrap();
        assert_eq!(fresh_work(&d.path().join("p").join("none")).unwrap(), None);
        let parent = work.parent().unwrap();
        unreadable_is_an_error_never_absence(parent, 0o600, &work, || fresh_work(&work).map(|a| a.is_none()));
    }

    fn cfg(groups: Option<Vec<&str>>) -> GroupsConfig {
        GroupsConfig {
            name: "groups".into(),
            order: 2,
            max_graphs_per_chunk: 50,
            groups: groups.map(|v| v.into_iter().map(str::to_owned).collect()),
            selection_reason: Some("test".into()),
            engine_options: default_options(),
            assumed_s_per_graph: 1.0,
            row_form: None,
            second_verdicts: None,
            seed: None,
            control_switches: false,
            model_admission: None,
            max_vertex_loop_order: None,
            min_vertex_loop_order: None,
        }
    }

    fn planned(id: &str, total: Option<usize>) -> PlannedGroup {
        PlannedGroup {
            id: id.into(),
            class_fields: vec!["B".into(), "gh_B".into()],
            tuple: vec!["B".into(), "gh_B".into()],
            n_point: 2,
            ghost_number: 1,
            total,
            no_graphs_reason: None,
            members: vec![],
            stage: "1".into(),
            class_status: None,
            basis_dimension: None,
            basis_id: None,
            in_scope: true,
        }
    }

    #[test]
    fn a_selection_names_groups_or_chunks_once() {
        let plan = vec![planned("a", Some(139)), planned("b", Some(10))];
        let s = selection(&cfg(Some(vec!["a#1", "a#2", "b"])), &plan).unwrap();
        assert_eq!(s["a"], Some(BTreeSet::from([1, 2])));
        assert_eq!(s["b"], None);
        assert!(selection(&cfg(Some(vec!["a", "a#1"])), &plan).is_err());
        assert!(selection(&cfg(Some(vec!["a#1", "a#1"])), &plan).is_err());
        assert!(selection(&cfg(Some(vec!["c"])), &plan).is_err());
        assert_eq!(selection(&cfg(None), &plan).unwrap().len(), 2);
    }

    #[test]
    fn a_chunk_is_ok_only_if_every_graph_is_ok() {
        let ids = vec!["g1".to_owned(), "g2".to_owned()];
        let mut r = BTreeMap::new();
        r.insert("g1".to_owned(), json!({"id": "g1", "status": "ok"}));
        assert_eq!(chunk_verdict(&ids, &r).unwrap_err().1, "no record");
        r.insert(
            "g2".to_owned(),
            json!({"id": "g2", "status": "refused", "error": "SplitLimit"}),
        );
        let e = chunk_verdict(&ids, &r).unwrap_err();
        assert_eq!(
            (e.0.as_str(), e.1.as_str(), e.2.as_str()),
            ("g2", "refused", "SplitLimit")
        );
        r.insert("g2".to_owned(), json!({"id": "g2", "status": "ok"}));
        assert!(chunk_verdict(&ids, &r).is_ok());
    }

    #[test]
    fn the_engine_commands_resume_and_write_the_group_record() {
        let p = PathBuf::from("/x");
        let run = EngineRun {
            run_dir: &p,
            engine: &p,
            model: Path::new("/m.json"),
            settings: Path::new("/s.toml"),
            options: &default_options(),
            wall_limit_s: 7200.0,
            work: Path::new("/w"),
            dots: Path::new("/w/dots"),
            order: 2,
            unit: "u",
            group: "g",
            chunk: 0,
            chunks: 1,
            graphs: 1,
            role: "engine",
            ledger: p.clone(),
            rss_guard_bytes: None,
            prefix: vec![],
            group_record: true,
        };
        let c = run.commands();
        let v: toml::Value = toml::from_str(&c).unwrap();
        let lines: Vec<&str> = v["commands"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_str().unwrap())
            .collect();
        assert_eq!(lines[0], "set global file /s.toml");
        assert_eq!(lines[1], "import model /m.json");
        assert_eq!(lines[2], "import graphs /w/dots -p grp -i grp");
        assert!(lines[3].contains("--records /w/records.jsonl --resume --loop-momentum-rule on"));
        assert!(
            !lines[3].contains("--symbolic-couplings"),
            "refused by the engine under BMHV"
        );
        assert!(lines[3].ends_with("--group-record /w/group.json --group-order 2"));
        assert_eq!(lines[4], "quit");
        // the wall limit (operations) on the command line, after the science's options
        assert!(lines[3].contains("--alias-loop-coefficients on --wall-limit 7200 --group-record"), "{}", lines[3]);
        assert!(!default_options().iter().any(|o| o.contains("wall-limit")));
        // without science options: the wall limit alone
        let bare = EngineRun { options: &[], wall_limit_s: 0.5, ..run };
        assert!(bare.commands().contains("--resume --wall-limit 0.5 --group-record"), "{}", bare.commands());
    }

    #[test]
    fn the_wall_limit_and_the_barrier_ceiling_are_refused_in_the_backend_table() {
        let table = |extra: &str| -> toml::Table {
            toml::from_str(&format!("name = \"groups\"\norder = 2\nmax_graphs_per_chunk = 5\n{extra}")).unwrap()
        };
        assert!(GroupsFactory.create(&table(""), Path::new("/r")).is_ok());
        for extra in [
            "engine_options = [\"--wall-limit\", \"5400\"]",
            "engine_options = [\"--loop-momentum-rule\", \"on\", \"--wall-limit=60\"]",
        ] {
            let e = GroupsFactory.create(&table(extra), Path::new("/r")).err().unwrap();
            assert!(format!("{e:#}").contains("engine_wall_limit_s"), "{extra}: {e:#}");
        }
        assert!(GroupsFactory.create(&table("barrier_memory_max_mb = 1000.0"), Path::new("/r")).is_err());
    }

    #[test]
    fn same_delivery_ignores_timings() {
        let a = UnitOutcome::Values {
            rows: vec![],
            checks: BTreeMap::new(),
            record: json!({"group": "g", "chunk": 0, "cpu_seconds": 1.0, "work_dir": "a"}),
        };
        let b = UnitOutcome::Values {
            rows: vec![],
            checks: BTreeMap::new(),
            record: json!({"group": "g", "chunk": 0, "cpu_seconds": 2.0, "work_dir": "b"}),
        };
        let c = UnitOutcome::Values {
            rows: vec![],
            checks: BTreeMap::new(),
            record: json!({"group": "g", "chunk": 1}),
        };
        let g = Groups { cfg: cfg(None) };
        assert!(g.same_delivery(&a, &b).unwrap());
        assert!(!g.same_delivery(&a, &c).unwrap());
    }

    /// The component route refuses a run whose settings are VERIFIED against its frozen identity and declare the
    /// direct method (`DirectNeedsMultipletRoute`), at the first call and on re-entry (the frozen file then exists),
    /// before any engine start; tagged settings, a direct `settings.json` (not the launch path's form) and changed
    /// settings keep the base behaviour.
    #[test]
    fn a_verified_direct_run_is_refused_on_the_component_route() {
        let d = tempfile::tempdir().unwrap();
        let mut inputs = BTreeMap::new();
        for (k, text) in [("engine", "e"), ("rules", "r"), ("plan", "p")] {
            let p = d.path().join(k);
            std::fs::write(&p, text).unwrap();
            inputs.insert(k.to_owned(), p);
        }
        let direct = "[global.generation.uv.lorentz_scheme]\nscheme = \"bmhv_direct\"\ndirect_option = \"A\"\n";
        let json = serde_json::to_string(&toml::from_str::<toml::Value>(direct).unwrap()).unwrap();
        let tagged = "[global.generation.uv.lorentz_scheme]\nscheme = \"bmhv\"\n";
        for (name, text, refused) in [("direct.toml", direct, true), ("direct.json", json.as_str(), false), ("tagged.toml", tagged, false)] {
            let run = d.path().join(format!("run-{name}"));
            std::fs::create_dir_all(&run).unwrap();
            let p = d.path().join(name);
            std::fs::write(&p, text).unwrap();
            inputs.insert("settings".into(), p);
            for call in ["first", "re-entry"] {
                match (check_frozen(&run, &inputs), refused) {
                    (Err(e), true) => assert!(e.to_string().starts_with("REFUSED [DirectNeedsMultipletRoute]"), "{name} {call}: {e}"),
                    (Ok(()), false) => {}
                    (r, _) => panic!("{name} {call}: {r:?}"),
                }
                assert!(frozen_path(&run).is_file(), "{name} {call}");
            }
        }
        // the frozen identity is the reference: settings changed after the freeze are refused by the base comparison
        let run = d.path().join("run-direct.toml");
        let p = d.path().join("direct.toml");
        inputs.insert("settings".into(), p.clone());
        std::fs::write(&p, format!("{direct}# changed\n")).unwrap();
        let e = check_frozen(&run, &inputs).unwrap_err().to_string();
        assert!(e.contains("settings_sha256"), "{e}");
        assert!(refuse_direct_on_component_route(&run, &inputs).is_ok(), "changed settings are not verified");
    }

    /// The group record's `keys` read by name. A missing, `null`, scalar, text or object `keys` is refused by name;
    /// the explicit empty list with the same roster reads as no rows (in an earlier version every malformed shape
    /// read as that empty list: `as_array().into_iter().flatten()`).
    #[test]
    fn a_malformed_group_key_list_is_refused_never_read_as_empty() {
        let roster = json!([{"id": "g0"}, {"id": "g1"}]);
        let doc = |keys: Option<Value>| {
            let mut d = json!({"graphs": roster.clone()});
            if let Some(k) = keys {
                d["keys"] = k;
            }
            d
        };
        // (case, the group record, the refusal; None: read, with this many rows)
        let cases: Vec<(&str, Value, Result<usize, &str>)> = vec![
            ("missing", doc(None), Err("REFUSED [MissingList]")),
            ("null", doc(Some(Value::Null)), Err("REFUSED [MissingList]")),
            ("a number", doc(Some(json!(3))), Err("REFUSED [NotAList]")),
            ("a text", doc(Some(json!("[]"))), Err("REFUSED [NotAList]")),
            ("an object", doc(Some(json!({"r": 0, "k": 1, "value": "x"}))), Err("REFUSED [NotAList]")),
            ("the explicit empty list", doc(Some(json!([]))), Ok(0)),
            ("one key", doc(Some(json!([{"r": 0, "k": 1, "value": "x"}]))), Ok(1)),
        ];
        for (case, d, want) in cases {
            let got = group_record_keys(&d, 3, "G_G", 0);
            match want {
                Ok(n) => {
                    let (rows, keys) = got.unwrap_or_else(|e| panic!("{case}: {e:#}"));
                    assert_eq!((rows.len(), keys.len()), (n, n), "{case}");
                    assert!(rows.iter().all(|r| r.loops == 3), "{case}");
                }
                Err(w) => {
                    let e = format!("{:#}", got.expect_err(case));
                    assert!(e.contains(w) && e.contains("group G_G chunk 0"), "{case}: {e}");
                }
            }
        }
    }
}
