//! The run configuration (`RUN/config.toml`) and the layout of the run
//! directory.
//!
//! ```text
//! RUN/config.toml                          the configuration (copied by `plan`)
//! RUN/phases/<phase>/manifest.jsonl        chunks of a phase (header line first)
//! RUN/phases/<phase>/plan.json             the plan's input state (model, inputs)
//! RUN/claims/<phase>/<chunk>.claim         O_EXCL claims, heartbeat = mtime
//! RUN/results/<phase>/<class>/<chunk>.jsonl  chunk files (header, rows, trailer sha256)
//! RUN/units/<phase>/<unit-hash>.jsonl      single-unit results (heavy lane, bisection)
//! RUN/spill/<phase>/<chunk>.jsonl          per-unit spill of a running chunk
//! RUN/marks/<phase>/{heavy,quarantine,split}/...  lane markers (O_EXCL)
//! RUN/stops/<phase>/<stratum>.json        the stop rule fired for a stratum
//! RUN/stores/<phase>/node<k>.w<i>.jsonl    Δ store segments (append-only)
//! RUN/merged/<phase>/                      barrier: sums.json, store.jsonl, barrier.json, outputs
//! RUN/models/order<l>.model                the insertion model of order l (driver)
//! RUN/events/node<k>.jsonl                 events (crash, watchdog, rss, corrupt, ...)
//! RUN/records/<phase>/node<k>.jsonl        per-unit records (time, RSS, checks)
//! RUN/status/node<k>.json                  the status file (every status_interval_s)
//! RUN/nodes/node<k>.lock                   one driver per node (flock)
//! RUN/report.md, RUN/report.json           the run report
//! ```
//!
//! # Science, operations, site
//!
//! Every key of `config.toml` is of exactly one class. **Science** is what can change a value, a plan, an item hash, a
//! proof or a work path; **operations** is what schedules, admits, guards, limits and stops, and nothing else; **site**
//! names this host's programs, environment and binding. The binding of a run holds each class as a table of its own
//! ([`Science`], [`Operations`], [`Site`]: `science.toml`, `operations.toml`, `site.toml`), and an attempt's
//! `config.toml` is rendered from the three in today's form ([`render`]). Only the science enters an identity: the text
//! of [`RunConfig::projection`] is the one text of every unit and item input hash ([`crate::manifest::input_hash`]),
//! the plan hash, the worker proof, the gate's and the status's digests and the back-ends' work-directory digests. So
//! no operations change alters a hash or a work path.
//!
//! | `config.toml` | class |
//! |---|---|
//! | `run.name`, `run.target_chunk_s`, `run.max_units_per_chunk` | science |
//! | `run.nodes`, `run.budget_core_h` | operations |
//! | `[inputs]` | science |
//! | `workers.per_node`, `numa`, `numa_min_free_mb`, `membind`, `memory`, `group_memory_max_mb`, `oom_score_adj` | operations |
//! | `workers.command`, `env`, `pass_env`, `numactl` | site |
//! | `[limits]` (with `engine_wall_limit_s` and `barrier_memory_max_mb`) | operations |
//! | `[stop_rule]` | operations |
//! | `[predictions]`: the plan's estimates (sealed copies) | science |
//! | `[admission]`: the admission's estimates (`rss_margin`, `unknown_rss_mb`, the plan's names) and rule (`reserve`) | operations |
//! | `[holds]`: the flags and the free disk space that stop or hold a drive | operations |
//! | `[backend]` (the engine's options without a wall limit) | science |
//!
//! **The plan reads science only.** The estimates that choose chunk boundaries or enter the plan hash are the
//! sealed copies of `[predictions]` (and a back-end's own, such as the groups back-end's `assumed_s_per_graph`);
//! the driver's admission and guards read `[admission]`, keys of the same names.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use eyre::{Result, WrapErr, eyre};
use serde::{Deserialize, Serialize};

use crate::predict::PredictionSection;

/// The whole configuration (`RUN/config.toml`, today's form): the three
/// classes of the module documentation side by side.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct RunConfig {
    #[serde(default)]
    pub run: RunSection,
    /// Named input files (relative to the run directory or absolute).
    #[serde(default)]
    pub inputs: BTreeMap<String, PathBuf>,
    #[serde(default)]
    pub workers: WorkerSection,
    #[serde(default)]
    pub limits: Limits,
    #[serde(default)]
    pub stop_rule: StopRuleSection,
    /// The plan's estimates of run time and memory per unit (`predict`): science.
    #[serde(default)]
    pub predictions: PredictionSection,
    /// The admission's estimates: operations.
    #[serde(default)]
    pub admission: AdmissionSection,
    /// What makes a drive wait or stop from outside: operations.
    #[serde(default)]
    pub holds: HoldsSection,
    /// The back-end's own table (`name` selects it): science.
    pub backend: toml::Table,
}

/// Chunking and identity (science), nodes and budget (operations).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields, default)]
pub struct RunSection {
    /// A name for the report.
    pub name: String,
    /// Target predicted seconds per chunk (chunk size by measured time).
    pub target_chunk_s: f64,
    /// At most this many units per chunk.
    pub max_units_per_chunk: usize,
    /// Number of nodes (claim halves).
    pub nodes: usize,
    /// The node-hour budget in core-hours, for the report.
    pub budget_core_h: f64,
}

impl Default for RunSection {
    fn default() -> Self {
        let (s, o) = (ScienceRun::default(), OperationsRun::default());
        RunSection {
            name: s.name,
            target_chunk_s: s.target_chunk_s,
            max_units_per_chunk: s.max_units_per_chunk,
            nodes: o.nodes,
            budget_core_h: o.budget_core_h,
        }
    }
}

/// Worker processes: operations, but for the site's program and environment.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields, default)]
pub struct WorkerSection {
    /// Workers per node (single-threaded each).
    pub per_node: usize,
    /// The worker command (argv); empty: this binary with `worker`.
    pub command: Vec<String>,
    /// NUMA binding: `"off"`, `"auto"` (domains with free memory, round
    /// robin) or a list of node numbers.
    pub numa: NumaSetting,
    /// The numactl executable.
    pub numactl: String,
    /// At least this much free memory (MB) on a NUMA node for `auto`.
    pub numa_min_free_mb: f64,
    /// Extra environment of the workers. Empty by default: the allocator
    /// settings of a single-process timing run (`MIMALLOC_ARENA_RESERVE`,
    /// `MIMALLOC_ARENA_MAX_OBJECT_SIZE`, `MIMALLOC_PURGE_DELAY`) are refused
    /// with more than one worker (each would reserve and keep its arena).
    pub env: BTreeMap<String, String>,
    /// Names of the driver's environment passed to the workers besides the
    /// fixed allow-list (`driver::WORKER_ENV`). Workers start from a cleared
    /// environment: nothing else of the caller's shell reaches them.
    pub pass_env: Vec<String>,
    /// Memory binding of a bound worker: `"preferred"` (default: CPUs on the
    /// domain, memory preferred there, `numactl --cpunodebind=N
    /// --preferred=N`) or `"strict"` (`--membind=N`, an explicit choice).
    pub membind: String,
    /// The memory ceiling of the node's workers: `"slice"` (default: every
    /// worker in a systemd user scope inside one slice per drive whose
    /// `MemoryMax` is `group_memory_max_mb`, swap 0) or `"none"` (an explicit
    /// choice, for hosts without a systemd user manager).
    pub memory: String,
    /// `MemoryMax` of the workers' slice in MB (0: the admission limit,
    /// `admission_fraction x node_mem_mb`).
    pub group_memory_max_mb: f64,
    /// The OOM score of the workers (0..=1000; default 1000: when the
    /// kernel must kill for memory, it kills a worker, not other processes).
    pub oom_score_adj: i32,
}

impl Default for WorkerSection {
    fn default() -> Self {
        let (o, s) = (WorkerOperations::default(), WorkerSite::default());
        WorkerSection {
            per_node: o.per_node,
            command: s.command,
            numa: o.numa,
            numactl: s.numactl,
            numa_min_free_mb: o.numa_min_free_mb,
            env: s.env,
            pass_env: s.pass_env,
            membind: o.membind,
            memory: o.memory,
            group_memory_max_mb: o.group_memory_max_mb,
            oom_score_adj: o.oom_score_adj,
        }
    }
}

/// `"off"`, `"auto"` or a list of NUMA nodes.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(untagged)]
pub enum NumaSetting {
    Mode(String),
    Nodes(Vec<u32>),
}

/// Memory, time and liveness limits (operations).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields, default)]
pub struct Limits {
    /// Memory of the node in MB (0: `MemTotal` of `/proc/meminfo`).
    pub node_mem_mb: f64,
    /// A chunk starts only while the predicted RSS of the node stays below
    /// this fraction of `node_mem_mb`.
    pub admission_fraction: f64,
    /// RSS guard of the normal lane, MB.
    pub rss_guard_mb: f64,
    /// RSS guard of the heavy lane, MB.
    pub heavy_rss_guard_mb: f64,
    /// Time limit of a heavy-lane unit, s.
    pub heavy_time_limit_s: f64,
    /// No heavy lane: a unit of its own that crashed twice, or that the driver ended at its own limits, is
    /// quarantined, and a later drive with other limits takes it.
    pub single_lane: bool,
    /// Per-unit watchdog: the larger of `watchdog_factor` x the stratum's
    /// pilot median and `watchdog_floor_s`.
    pub watchdog_factor: f64,
    pub watchdog_floor_s: f64,
    /// Pilot medians per stratum (s); missing: the unit's predicted time.
    pub pilot_median_s: BTreeMap<String, f64>,
    /// Heartbeat period of claims, s.
    pub heartbeat_s: f64,
    /// A claim whose heartbeat is older than `stale_factor` x its predicted
    /// time (and at least `stale_min_s`) is reclaimed.
    pub stale_factor: f64,
    pub stale_min_s: f64,
    /// Status file period, s.
    pub status_interval_s: f64,
    /// Sampling period of the worker RSS, s.
    pub rss_sample_s: f64,
    /// Memory of one NUMA domain in MB for the per-domain admission of bound
    /// workers (0: `MemTotal` of the domain from `/sys`).
    pub domain_mem_mb: f64,
    /// Consecutive worker failures without a unit (a worker that cannot
    /// start, an I/O error) before the drive stops by name.
    pub max_worker_failures: usize,
    /// The engine's wall limit per graph, s, for a back-end that runs an
    /// engine: appended to its command line (`--wall-limit`) at invocation
    /// only, never part of an identity or a work path.
    pub engine_wall_limit_s: f64,
    /// The wall limit, s, of the second pass over the graphs a packed unit cut at `engine_wall_limit_s` (0: no second
    /// pass).
    pub engine_second_wall_limit_s: f64,
    /// The memory, MB, at which a packed unit kills its engine process (0: not set; a packed run refuses that). The
    /// graph in flight is tried once more alone in a new process.
    pub engine_rss_guard_mb: f64,
    /// The memory ceiling, MB, of a barrier's class sums (the engine's group
    /// sum on the groups back-end's component route, the contraction tool's
    /// on its multiplet route).
    pub barrier_memory_max_mb: f64,
}

impl Default for Limits {
    fn default() -> Self {
        Limits {
            node_mem_mb: 0.0,
            admission_fraction: 0.7,
            rss_guard_mb: 3072.0,
            heavy_rss_guard_mb: 122_880.0,
            heavy_time_limit_s: 21_600.0,
            single_lane: false,
            watchdog_factor: 20.0,
            watchdog_floor_s: 600.0,
            pilot_median_s: BTreeMap::new(),
            heartbeat_s: 60.0,
            stale_factor: 2.0,
            stale_min_s: 300.0,
            status_interval_s: 600.0,
            rss_sample_s: 1.0,
            domain_mem_mb: 0.0,
            max_worker_failures: 5,
            engine_wall_limit_s: 5400.0,
            engine_second_wall_limit_s: 0.0,
            engine_rss_guard_mb: 0.0,
            barrier_memory_max_mb: 32_000.0,
        }
    }
}

/// The stop rule (operations).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields, default)]
pub struct StopRuleSection {
    /// Budget share of each stratum, core-seconds. A stratum without a share
    /// is not under the rule.
    pub budget_s: BTreeMap<String, f64>,
    /// Judged after this fraction of the stratum's units.
    pub min_fraction: f64,
    /// Stops when the projection exceeds the share by more than this.
    pub tolerance: f64,
    /// The rule is off, for this reason (recorded). Without it, every
    /// stratum of a phase needs a budget share or an exemption: a stratum
    /// without either refuses the phase (a check without its input refuses).
    pub off: Option<String>,
    /// Strata not under the rule, each with its reason (recorded).
    pub exempt: BTreeMap<String, String>,
}

impl Default for StopRuleSection {
    fn default() -> Self {
        StopRuleSection {
            budget_s: BTreeMap::new(),
            min_fraction: 0.1,
            tolerance: 0.2,
            off: None,
            exempt: BTreeMap::new(),
        }
    }
}

/// The admission's estimates (operations): the names of the plan's in
/// `[predictions]`, read by the driver's admission and guards and never by the
/// plan, so that an operator changes them without a new plan.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields, default)]
pub struct AdmissionSection {
    /// Factor on a stratum's measured peak when a unit planned alone is
    /// admitted at it (`driver::admission_mb`).
    pub rss_margin: f64,
    /// The admission reservation and memory guard, MB, of a unit planned alone
    /// (without a measurement; the plan's `unknown_rss_mb` decides which those
    /// are). 0: none, allowed only when the plan's is 0 too.
    pub unknown_rss_mb: f64,
    /// What a unit of a measured stratum reserves: `"peak"` (default: the stratum's largest measured peak) or `"mean"`
    /// (the mean of its peaks times `rss_margin`, and at least what the worker holds now). With `"mean"` the guard and
    /// the ceiling of the workers' slice bound the units above it.
    pub reserve: String,
}

impl Default for AdmissionSection {
    fn default() -> Self {
        let p = PredictionSection::default();
        AdmissionSection {
            rss_margin: p.rss_margin,
            unknown_rss_mb: p.unknown_rss_mb,
            reserve: "peak".into(),
        }
    }
}

/// What holds a drive from outside (operations). Every flag is a file: it holds while it exists. `RUN/STOP` is a stop
/// flag of every run.
///
/// - A STOP flag: nothing new is started; the workers end the graph in flight (at most `drain_s`), keep what is sealed
///   for the next drive, and the drive ends as `paused`.
/// - A WAIT flag, less than `min_free_gb` free where `free_disk_of` lies (the run directory if empty), a 5-minute load
///   above `max_load_5min` or less than `min_available_gib` of memory available on the host: nothing new is started,
///   running units go on, and the drive goes on when the reason is gone. So does a flag that cannot be looked at (its
///   folder is away): it may be there.
/// - `last_start_s` after the drive's start nothing new is started; the drive ends as `paused` when the running units
///   have ended.
/// - `shared_class_stops`: folders in common with other runs of the same campaign. A class stopped in one of them is
///   stopped here, and the other way round.
/// - `attempts_arrive`: the archives a run takes its units from are still coming. A unit without one in which every graph
///   ended with 0 is not started, nor what waits for it, and the drive ends as `paused` when nothing else is left; the
///   next drive looks again. Without it a unit is read with what is there.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields, default)]
pub struct HoldsSection {
    pub stop_flags: Vec<PathBuf>,
    pub wait_flags: Vec<PathBuf>,
    /// 0: the free space is not looked at.
    pub min_free_gb: f64,
    pub free_disk_of: Vec<PathBuf>,
    /// How often the flags and the disk are looked at, s.
    pub every_s: f64,
    /// What a graph in flight gets at a stop, s.
    pub drain_s: f64,
    /// 0: the load is not looked at.
    pub max_load_5min: f64,
    /// 0: the memory is not looked at.
    pub min_available_gib: f64,
    /// 0: no last start.
    pub last_start_s: f64,
    pub shared_class_stops: Vec<PathBuf>,
    pub attempts_arrive: bool,
}

impl Default for HoldsSection {
    fn default() -> Self {
        HoldsSection {
            stop_flags: Vec::new(),
            wait_flags: Vec::new(),
            min_free_gb: 0.0,
            free_disk_of: Vec::new(),
            every_s: 5.0,
            drain_s: 60.0,
            max_load_5min: 0.0,
            min_available_gib: 0.0,
            last_start_s: 0.0,
            shared_class_stops: Vec::new(),
            attempts_arrive: false,
        }
    }
}

/// The science of a run (`science.toml`): the keys that can change a value, a
/// plan, an item hash, a proof or a work path.
///
/// ```
/// use gammaloop_renorm::config::Science;
///
/// let s = Science::parse("[run]\ntarget_chunk_s = 60.0\n[backend]\nname = \"synthetic\"\n").unwrap();
/// assert_eq!(s.run.target_chunk_s, 60.0);
/// // an operations key is not science
/// assert!(Science::parse("[limits]\nrss_guard_mb = 1.0\n[backend]\nname = \"s\"\n").is_err());
/// ```
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Science {
    #[serde(default)]
    pub run: ScienceRun,
    #[serde(default)]
    pub inputs: BTreeMap<String, PathBuf>,
    /// The plan's estimates (sealed copies: they choose chunk boundaries and
    /// enter the plan hash).
    #[serde(default)]
    pub predictions: PredictionSection,
    pub backend: toml::Table,
}

/// The science keys of `[run]`.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields, default)]
pub struct ScienceRun {
    pub name: String,
    pub target_chunk_s: f64,
    pub max_units_per_chunk: usize,
}

impl Default for ScienceRun {
    fn default() -> Self {
        ScienceRun {
            name: "run".to_owned(),
            target_chunk_s: 2400.0,
            max_units_per_chunk: 1000,
        }
    }
}

/// The operations of a run (`operations.toml`): what schedules, admits,
/// guards, limits and stops. An attempt's choices are values of this table.
///
/// ```
/// use gammaloop_renorm::config::Operations;
///
/// let o = Operations::parse("[limits]\nengine_wall_limit_s = 7200.0\n").unwrap();
/// assert_eq!(o.limits.engine_wall_limit_s, 7200.0);
/// // a science key is not operations
/// assert!(Operations::parse("[run]\ntarget_chunk_s = 1.0\n").is_err());
/// ```
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Default)]
#[serde(deny_unknown_fields)]
pub struct Operations {
    #[serde(default)]
    pub run: OperationsRun,
    #[serde(default)]
    pub workers: WorkerOperations,
    #[serde(default)]
    pub limits: Limits,
    #[serde(default)]
    pub stop_rule: StopRuleSection,
    #[serde(default)]
    pub admission: AdmissionSection,
    #[serde(default)]
    pub holds: HoldsSection,
}

/// The operations keys of `[run]`.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields, default)]
pub struct OperationsRun {
    pub nodes: usize,
    pub budget_core_h: f64,
}

impl Default for OperationsRun {
    fn default() -> Self {
        OperationsRun {
            nodes: 1,
            budget_core_h: 0.0,
        }
    }
}

/// The operations keys of `[workers]` ([`WorkerSection`] has their meaning).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields, default)]
pub struct WorkerOperations {
    pub per_node: usize,
    pub numa: NumaSetting,
    pub numa_min_free_mb: f64,
    pub membind: String,
    pub memory: String,
    pub group_memory_max_mb: f64,
    pub oom_score_adj: i32,
}

impl Default for WorkerOperations {
    fn default() -> Self {
        WorkerOperations {
            per_node: 1,
            numa: NumaSetting::Mode("auto".into()),
            numa_min_free_mb: 4096.0,
            membind: "preferred".into(),
            memory: "slice".into(),
            group_memory_max_mb: 0.0,
            oom_score_adj: 1000,
        }
    }
}

/// The site of a run (`site.toml`): this host's worker program and
/// environment. The worker program's sha256 is in every proof and build
/// string (a site change may change those, and nothing else).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Default)]
#[serde(deny_unknown_fields)]
pub struct Site {
    #[serde(default)]
    pub workers: WorkerSite,
}

/// The site keys of `[workers]` ([`WorkerSection`] has their meaning).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields, default)]
pub struct WorkerSite {
    pub command: Vec<String>,
    pub numactl: String,
    pub env: BTreeMap<String, String>,
    pub pass_env: Vec<String>,
}

impl Default for WorkerSite {
    fn default() -> Self {
        WorkerSite {
            command: Vec::new(),
            numactl: "numactl".into(),
            env: BTreeMap::new(),
            pass_env: Vec::new(),
        }
    }
}

/// The schema name at the head of every [`Science::text`].
pub const SCIENCE_TEXT_SCHEMA: &str = "gammaloop-renorm.science/3";

/// Every floating value of `v` as the TOML library parsed it, minus zero written as zero; a non-finite value is
/// refused, named by its path (the identity text holds each value in its canonical shortest form).
fn canonical_floats(path: &str, v: toml::Value) -> Result<toml::Value> {
    Ok(match v {
        toml::Value::Float(x) if !x.is_finite() => return Err(refused(format!("{path} = {x}: not a finite number"))),
        toml::Value::Float(x) => toml::Value::Float(if x == 0.0 { 0.0 } else { x }),
        toml::Value::Table(t) => toml::Value::Table(
            t.into_iter()
                .map(|(k, x)| {
                    let p = format!("{path}.{k}");
                    Ok((k, canonical_floats(&p, x)?))
                })
                .collect::<Result<toml::Table>>()?,
        ),
        toml::Value::Array(a) => toml::Value::Array(
            a.into_iter()
                .enumerate()
                .map(|(i, x)| canonical_floats(&format!("{path}[{i}]"), x))
                .collect::<Result<Vec<_>>>()?,
        ),
        other => other,
    })
}

fn refused(what: String) -> eyre::Report {
    eyre!("run configuration: {what}")
}

impl Science {
    /// Parses `science.toml` and checks it by the rules of [`RunConfig::parse`]
    /// that concern the science.
    pub fn parse(text: &str) -> Result<Science> {
        let s: Science = toml::from_str(text).wrap_err("parsing the science of a run")?;
        s.validate()?;
        Ok(s)
    }

    /// The checks of [`Science::parse`] (no file is read; a non-empty `[predictions] records` is
    /// refused by name).
    pub fn validate(&self) -> Result<()> {
        canonical_floats("science", toml::Value::try_from(self)?)?;
        self.predictions.validate()
    }

    /// THE canonical text of the science: exactly the TYPED values that a decision reads. Members (each with its
    /// kind): `schema`; [run]'s science keys; the NAMES of [inputs] (a file enters by its sha256 where it is read:
    /// the input hashes, the plan hash, the proofs); [predictions]: what the configuration states itself (no
    /// record file is read, and `records`, refused when not empty, is no member), each `peak` entry's class, loop
    /// selector, peak and wall time (its `source`, an attribution, stays in the file and is not a member),
    /// `rss_margin` and `unknown_rss_mb`; and `backend`, the back-end's typed members
    /// ([`crate::backend::Backend::science`]). Numbers are printed from the typed values, a floating member as the
    /// value parsed in its canonical shortest form (`4000.0` and `4.0e3` give one text, `-0.0` and `0.0` one
    /// zero), a default written out equals the default left out, and every table's keys are sorted (a
    /// `toml::Table` is a BTreeMap: no crate of the workspace switches on toml's `preserve_order`; the unit test
    /// `the_science_text_is_canonical` fails if one does). No member is a path, a time or a host name, and nothing
    /// is read.
    ///
    /// ```
    /// use gammaloop_renorm::config::Science;
    ///
    /// let a = Science::parse("[backend]\nname = \"s\"\n[run]\nname = \"x\"\n").unwrap();
    /// let b = Science::parse("[run]\nname = \"x\"\n[backend]\nname = \"s\"\n").unwrap();
    /// let backend = toml::Value::Table(toml::Table::new());
    /// assert_eq!(a.text(&backend).unwrap(), b.text(&backend).unwrap());
    /// ```
    pub fn text(&self, backend: &toml::Value) -> Result<String> {
        let mut t = toml::Table::new();
        t.insert("schema".into(), toml::Value::String(SCIENCE_TEXT_SCHEMA.into()));
        t.insert("run".into(), toml::Value::try_from(&self.run)?);
        t.insert(
            "inputs".into(),
            toml::Value::Array(
                self.inputs
                    .keys()
                    .map(|k| toml::Value::String(k.clone()))
                    .collect(),
            ),
        );
        let mut predictions = toml::Value::try_from(&self.predictions)?;
        if let toml::Value::Table(p) = &mut predictions {
            // no record file enters (a non-empty selection is refused)
            p.remove("records");
            // a measurement's attribution is not science: the planner reads class, loops, peak and wall time only
            if let Some(toml::Value::Array(peaks)) = p.get_mut("peak") {
                for e in peaks {
                    if let toml::Value::Table(e) = e {
                        e.remove("source");
                    }
                }
            }
        }
        t.insert("predictions".into(), predictions);
        t.insert("backend".into(), backend.clone());
        // every floating member as the value parsed, minus zero as zero
        for key in ["run", "predictions", "backend"] {
            if let Some(v) = t.remove(key) {
                t.insert(key.into(), canonical_floats(key, v)?);
            }
        }
        toml::to_string(&t).wrap_err("the canonical text of the science")
    }
}

/// THE science of one invocation: the back-end's typed members, the canonical text and its sha256, made once and
/// kept. Every identity of the invocation (the plan hash, the item hashes, the proofs, the gate's and the status's
/// digests) takes this one value. It reads no file.
#[derive(Debug)]
pub struct Projection {
    /// [`Science::text`].
    pub text: String,
    /// The sha256 of `text` (the proofs' science digest).
    pub sha256: String,
}

impl Operations {
    /// Parses `operations.toml` and checks it by the rules of
    /// [`RunConfig::parse`] that concern the operations.
    pub fn parse(text: &str) -> Result<Operations> {
        let o: Operations = toml::from_str(text).wrap_err("parsing the operations of a run")?;
        o.validate()?;
        Ok(o)
    }

    /// The checks of [`Operations::parse`].
    pub fn validate(&self) -> Result<()> {
        canonical_floats("operations", toml::Value::try_from(self)?)?;
        let w = &self.workers;
        if let NumaSetting::Nodes(v) = &w.numa
            && v.is_empty()
        {
            return Err(refused(
                "workers.numa = []: no node (\"off\" runs the workers unbound)".into(),
            ));
        }
        if let NumaSetting::Mode(m) = &w.numa
            && m != "off"
            && m != "auto"
        {
            return Err(refused(format!(
                "workers.numa = {m:?}: \"off\", \"auto\" or a list of nodes"
            )));
        }
        if w.membind != "preferred" && w.membind != "strict" {
            return Err(refused(format!(
                "workers.membind = {:?}: \"preferred\" or \"strict\"",
                w.membind
            )));
        }
        if w.memory != "slice" && w.memory != "none" {
            return Err(refused(format!(
                "workers.memory = {:?}: \"slice\" or \"none\"",
                w.memory
            )));
        }
        if !(0..=1000).contains(&w.oom_score_adj) {
            return Err(refused(format!(
                "workers.oom_score_adj = {}: 0 to 1000",
                w.oom_score_adj
            )));
        }
        if w.group_memory_max_mb < 0.0 {
            return Err(refused("workers.group_memory_max_mb < 0".into()));
        }
        let l = &self.limits;
        if l.admission_fraction.is_nan()
            || l.admission_fraction <= 0.0
            || l.admission_fraction > 1.0
        {
            return Err(refused(format!(
                "limits.admission_fraction = {}: in (0, 1]",
                l.admission_fraction
            )));
        }
        for (name, v) in [
            ("rss_guard_mb", l.rss_guard_mb),
            ("heavy_rss_guard_mb", l.heavy_rss_guard_mb),
            ("heavy_time_limit_s", l.heavy_time_limit_s),
            ("watchdog_factor", l.watchdog_factor),
            ("watchdog_floor_s", l.watchdog_floor_s),
            ("heartbeat_s", l.heartbeat_s),
            ("stale_factor", l.stale_factor),
            ("stale_min_s", l.stale_min_s),
            ("status_interval_s", l.status_interval_s),
            ("rss_sample_s", l.rss_sample_s),
            ("engine_wall_limit_s", l.engine_wall_limit_s),
            ("barrier_memory_max_mb", l.barrier_memory_max_mb),
        ] {
            if v.is_nan() || v <= 0.0 {
                return Err(refused(format!("limits.{name} = {v}: must be > 0")));
            }
            if v.is_infinite() {
                return Err(refused(format!(
                    "limits.{name} = {v}: must be finite (an infinite guard or limit is none)"
                )));
            }
        }
        for (name, v) in [
            ("limits.engine_second_wall_limit_s", l.engine_second_wall_limit_s),
            ("limits.engine_rss_guard_mb", l.engine_rss_guard_mb),
            ("holds.min_free_gb", self.holds.min_free_gb),
            ("holds.max_load_5min", self.holds.max_load_5min),
            ("holds.min_available_gib", self.holds.min_available_gib),
            ("holds.last_start_s", self.holds.last_start_s),
        ] {
            if !v.is_finite() || v < 0.0 {
                return Err(refused(format!("{name} = {v}: must be positive and finite (or 0: none)")));
            }
        }
        for (name, v) in [("every_s", self.holds.every_s), ("drain_s", self.holds.drain_s)] {
            if !v.is_finite() || v <= 0.0 {
                return Err(refused(format!("holds.{name} = {v}: must be > 0 and finite")));
            }
        }
        let h = &self.holds;
        let holds = [&h.stop_flags, &h.wait_flags, &h.free_disk_of, &h.shared_class_stops];
        if let Some(p) = holds.into_iter().flatten().find(|p| !p.is_absolute()) {
            return Err(refused(format!("holds: {} is not an absolute path", p.display())));
        }
        if self.admission.reserve != "peak" && self.admission.reserve != "mean" {
            return Err(refused(format!("admission.reserve = {:?}: \"peak\" or \"mean\"", self.admission.reserve)));
        }
        if l.heartbeat_s >= l.stale_min_s {
            return Err(refused(format!(
                "limits.heartbeat_s = {} is not below limits.stale_min_s = {} (live claims would be taken over)",
                l.heartbeat_s, l.stale_min_s
            )));
        }
        if l.max_worker_failures == 0 {
            return Err(refused("limits.max_worker_failures = 0".into()));
        }
        let r = &self.stop_rule;
        if let Some(off) = &r.off
            && off.trim().is_empty()
        {
            return Err(refused(
                "stop_rule.off needs a reason, not an empty text".into(),
            ));
        }
        if let Some((k, _)) = r.exempt.iter().find(|(_, v)| v.trim().is_empty()) {
            return Err(refused(format!(
                "stop_rule.exempt.{k:?} needs a reason, not an empty text"
            )));
        }
        if r.min_fraction.is_nan()
            || r.min_fraction <= 0.0
            || r.min_fraction > 1.0
            || r.tolerance.is_nan()
            || r.tolerance < 0.0
        {
            return Err(refused(
                "stop_rule.min_fraction in (0, 1] and tolerance >= 0".into(),
            ));
        }
        if let Some((k, v)) = r.budget_s.iter().find(|(_, v)| v.is_nan() || **v <= 0.0) {
            return Err(refused(format!(
                "stop_rule.budget_s.{k:?} = {v}: must be > 0"
            )));
        }
        let a = &self.admission;
        if !a.rss_margin.is_finite() || a.rss_margin < 1.0 {
            return Err(refused(format!(
                "admission.rss_margin = {}: must be at least 1 and finite",
                a.rss_margin
            )));
        }
        if !a.unknown_rss_mb.is_finite() || a.unknown_rss_mb < 0.0 {
            return Err(refused(format!(
                "admission.unknown_rss_mb = {}: must be positive and finite (or 0: none)",
                a.unknown_rss_mb
            )));
        }
        if self.run.nodes == 0 || w.per_node == 0 {
            return Err(refused(
                "run.nodes and workers.per_node must be at least 1".into(),
            ));
        }
        Ok(())
    }
}

impl Site {
    /// Parses `site.toml` (every rule of [`RunConfig::parse`] on the site
    /// needs the operations too: [`render`] checks them).
    pub fn parse(text: &str) -> Result<Site> {
        toml::from_str(text).wrap_err("parsing the site of a run")
    }
}

/// An attempt's `config.toml` from the binding's three tables, in today's form
/// with every key written, checked by every rule of [`RunConfig::parse`]: bytes
/// only (the caller writes them). The text reads back to the same three tables,
/// and so to the same [`Science::text`] (the unit test
/// `the_rendered_configuration_reads_back_to_its_three_tables`).
///
/// ```
/// use gammaloop_renorm::config::{Operations, RunConfig, Science, Site, render};
///
/// let s = Science::parse("[backend]\nname = \"synthetic\"\n").unwrap();
/// let mut o = Operations::default();
/// let a = RunConfig::parse(&render(&s, &o, &Site::default()).unwrap()).unwrap();
/// o.limits.engine_wall_limit_s = 7200.0;
/// let b = RunConfig::parse(&render(&s, &o, &Site::default()).unwrap()).unwrap();
/// assert_eq!(b.limits.engine_wall_limit_s, 7200.0);
/// assert_eq!(a.science(), b.science());
/// ```
pub fn render(science: &Science, operations: &Operations, site: &Site) -> Result<String> {
    let c = RunConfig::of(science, operations, site);
    c.validate()?;
    toml::to_string(&c).wrap_err("rendering the run configuration")
}

impl RunConfig {
    /// Parses a TOML text and checks every value (a wrong kind is refused
    /// by name, never run).
    pub fn parse(text: &str) -> Result<RunConfig> {
        let c: RunConfig = toml::from_str(text).wrap_err("parsing the run configuration")?;
        c.validate()?;
        Ok(c)
    }

    /// The checks of [`RunConfig::parse`]: those of the science and of the
    /// operations, and the two that need two classes.
    pub fn validate(&self) -> Result<()> {
        let science = self.science();
        let operations = self.operations();
        science.validate()?;
        operations.validate()?;
        let w = &self.workers;
        const SINGLE: [&str; 3] = [
            "MIMALLOC_ARENA_RESERVE",
            "MIMALLOC_ARENA_MAX_OBJECT_SIZE",
            "MIMALLOC_PURGE_DELAY",
        ];
        // in any spelling: the allocator may read its settings case-insensitively
        let single = |name: &str| SINGLE.iter().any(|k| k.eq_ignore_ascii_case(name));
        if w.per_node > 1
            && let Some(k) = w
                .env
                .keys()
                .chain(w.pass_env.iter())
                .find(|k| single(k.as_str()))
        {
            return Err(refused(format!(
                "workers.env or workers.pass_env names {k}, an allocator setting of a single-process timing run, with {} workers (each would reserve and keep its arena)",
                w.per_node
            )));
        }
        if science.predictions.unknown_rss_mb > 0.0 && operations.admission.unknown_rss_mb <= 0.0 {
            return Err(refused(format!(
                "predictions.unknown_rss_mb = {} plans units alone, but admission.unknown_rss_mb is 0: such a unit \
                 needs the admission's reservation and guard",
                science.predictions.unknown_rss_mb
            )));
        }
        Ok(())
    }

    /// Reads `RUN/config.toml`.
    pub fn load(run_dir: &Path) -> Result<RunConfig> {
        let p = run_dir.join("config.toml");
        let text =
            std::fs::read_to_string(&p).wrap_err_with(|| format!("reading {}", p.display()))?;
        Self::parse(&text)
    }

    /// The configuration of the three tables (not checked: [`render`]).
    pub fn of(science: &Science, operations: &Operations, site: &Site) -> RunConfig {
        let (s, o, w, ws) = (&science.run, &operations.run, &operations.workers, &site.workers);
        RunConfig {
            run: RunSection {
                name: s.name.clone(),
                target_chunk_s: s.target_chunk_s,
                max_units_per_chunk: s.max_units_per_chunk,
                nodes: o.nodes,
                budget_core_h: o.budget_core_h,
            },
            inputs: science.inputs.clone(),
            workers: WorkerSection {
                per_node: w.per_node,
                command: ws.command.clone(),
                numa: w.numa.clone(),
                numactl: ws.numactl.clone(),
                numa_min_free_mb: w.numa_min_free_mb,
                env: ws.env.clone(),
                pass_env: ws.pass_env.clone(),
                membind: w.membind.clone(),
                memory: w.memory.clone(),
                group_memory_max_mb: w.group_memory_max_mb,
                oom_score_adj: w.oom_score_adj,
            },
            limits: operations.limits.clone(),
            stop_rule: operations.stop_rule.clone(),
            predictions: science.predictions.clone(),
            admission: operations.admission.clone(),
            holds: operations.holds.clone(),
            backend: science.backend.clone(),
        }
    }

    /// The science keys of this configuration.
    pub fn science(&self) -> Science {
        Science {
            run: ScienceRun {
                name: self.run.name.clone(),
                target_chunk_s: self.run.target_chunk_s,
                max_units_per_chunk: self.run.max_units_per_chunk,
            },
            inputs: self.inputs.clone(),
            predictions: self.predictions.clone(),
            backend: self.backend.clone(),
        }
    }

    /// The operations keys of this configuration.
    pub fn operations(&self) -> Operations {
        let w = &self.workers;
        Operations {
            run: OperationsRun {
                nodes: self.run.nodes,
                budget_core_h: self.run.budget_core_h,
            },
            workers: WorkerOperations {
                per_node: w.per_node,
                numa: w.numa.clone(),
                numa_min_free_mb: w.numa_min_free_mb,
                membind: w.membind.clone(),
                memory: w.memory.clone(),
                group_memory_max_mb: w.group_memory_max_mb,
                oom_score_adj: w.oom_score_adj,
            },
            limits: self.limits.clone(),
            stop_rule: self.stop_rule.clone(),
            admission: self.admission.clone(),
            holds: self.holds.clone(),
        }
    }

    /// The site keys of this configuration.
    pub fn site(&self) -> Site {
        let w = &self.workers;
        Site {
            workers: WorkerSite {
                command: w.command.clone(),
                numactl: w.numactl.clone(),
                env: w.env.clone(),
                pass_env: w.pass_env.clone(),
            },
        }
    }

    /// THE [`Projection`] of this configuration, made once per invocation (a periodic `groups-status` makes one per
    /// document it writes, from that document's one read of the configuration): `backend` is the back-end the factory
    /// made from this configuration's `[backend]`. It reads no file. It replaced the text of the `[backend]` table
    /// alone, which is gone.
    ///
    /// ```compile_fail
    /// let c = gammaloop_renorm::config::RunConfig::parse("[backend]\nname = \"s\"\n").unwrap();
    /// let _ = c.backend_text(); // no such function: every identity takes the science
    /// ```
    pub fn projection(&self, backend: &dyn crate::backend::Backend) -> Result<Projection> {
        let text = self.science().text(&backend.science()?)?;
        Ok(Projection {
            sha256: crate::fsutil::sha256_hex(text.as_bytes()),
            text,
        })
    }

    /// The configured inputs resolved against the run directory.
    pub fn resolved_inputs(&self, run_dir: &Path) -> BTreeMap<String, PathBuf> {
        self.inputs
            .iter()
            .map(|(k, v)| {
                let p = if v.is_absolute() {
                    v.clone()
                } else {
                    run_dir.join(v)
                };
                (k.clone(), p)
            })
            .collect()
    }
}

/// Paths inside a run directory.
#[derive(Debug, Clone)]
pub struct Layout {
    pub root: PathBuf,
}

/// A file-name-safe form of an identifier: kept if it is made of
/// `[A-Za-z0-9._-]`, else a readable prefix and a hash.
pub fn safe_name(id: &str) -> String {
    if !id.is_empty()
        && id.len() <= 80
        && id
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-'))
    {
        return id.to_owned();
    }
    let prefix: String = id
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-') {
                c
            } else {
                '_'
            }
        })
        .take(40)
        .collect();
    format!(
        "{prefix}~{}",
        &crate::fsutil::sha256_hex(id.as_bytes())[..16]
    )
}

impl Layout {
    pub fn new(root: &Path) -> Layout {
        Layout {
            root: root.to_owned(),
        }
    }
    pub fn config(&self) -> PathBuf {
        self.root.join("config.toml")
    }
    pub fn phase_dir(&self, phase: &str) -> PathBuf {
        self.root.join("phases").join(safe_name(phase))
    }
    pub fn manifest(&self, phase: &str) -> PathBuf {
        self.phase_dir(phase).join("manifest.jsonl")
    }
    pub fn plan_lock(&self, phase: &str) -> PathBuf {
        self.phase_dir(phase).join("plan.lock")
    }
    pub fn claim(&self, phase: &str, item: &str) -> PathBuf {
        self.root
            .join("claims")
            .join(safe_name(phase))
            .join(format!("{}.claim", safe_name(item)))
    }
    pub fn claims_dir(&self, phase: &str) -> PathBuf {
        self.root.join("claims").join(safe_name(phase))
    }
    pub fn chunk_result(&self, phase: &str, class: &str, chunk: &str) -> PathBuf {
        self.root
            .join("results")
            .join(safe_name(phase))
            .join(safe_name(class))
            .join(format!("{}.jsonl", safe_name(chunk)))
    }
    pub fn unit_result(&self, phase: &str, unit: &str) -> PathBuf {
        self.root
            .join("units")
            .join(safe_name(phase))
            .join(format!("{}.jsonl", safe_name(unit)))
    }
    pub fn spill(&self, phase: &str, chunk: &str) -> PathBuf {
        self.root
            .join("spill")
            .join(safe_name(phase))
            .join(format!("{}.jsonl", safe_name(chunk)))
    }
    pub fn mark(&self, phase: &str, kind: &str, id: &str) -> PathBuf {
        self.root
            .join("marks")
            .join(safe_name(phase))
            .join(kind)
            .join(format!("{}.json", safe_name(id)))
    }
    pub fn marks_dir(&self, phase: &str, kind: &str) -> PathBuf {
        self.root.join("marks").join(safe_name(phase)).join(kind)
    }
    pub fn stop(&self, phase: &str, stratum: &str) -> PathBuf {
        self.stops_dir(phase)
            .join(format!("{}.json", safe_name(stratum)))
    }
    pub fn stops_dir(&self, phase: &str) -> PathBuf {
        self.root.join("stops").join(safe_name(phase))
    }
    pub fn store_segment(&self, phase: &str, node: usize, worker: usize) -> PathBuf {
        self.root
            .join("stores")
            .join(safe_name(phase))
            .join(format!("node{node}.w{worker}.jsonl"))
    }
    pub fn stores_dir(&self, phase: &str) -> PathBuf {
        self.root.join("stores").join(safe_name(phase))
    }
    pub fn merged_dir(&self, phase: &str) -> PathBuf {
        self.root.join("merged").join(safe_name(phase))
    }
    pub fn model(&self, order: u32) -> PathBuf {
        self.root.join("models").join(format!("order{order}.model"))
    }
    pub fn model_record(&self, order: u32) -> PathBuf {
        self.root.join("models").join(format!("order{order}.json"))
    }
    pub fn events(&self, node: usize) -> PathBuf {
        self.root.join("events").join(format!("node{node}.jsonl"))
    }
    pub fn events_dir(&self) -> PathBuf {
        self.root.join("events")
    }
    pub fn records(&self, phase: &str, node: usize) -> PathBuf {
        self.root
            .join("records")
            .join(safe_name(phase))
            .join(format!("node{node}.jsonl"))
    }
    pub fn records_dir(&self, phase: &str) -> PathBuf {
        self.root.join("records").join(safe_name(phase))
    }
    pub fn status(&self, node: usize) -> PathBuf {
        self.root.join("status").join(format!("node{node}.json"))
    }
    pub fn node_lock(&self, node: usize) -> PathBuf {
        self.root.join("nodes").join(format!("node{node}.lock"))
    }
    pub fn worker_log(&self, node: usize, worker: usize) -> PathBuf {
        self.root
            .join("logs")
            .join(format!("node{node}.w{worker}.log"))
    }
    pub fn driver_log(&self, node: usize) -> PathBuf {
        self.root
            .join("logs")
            .join(format!("node{node}.driver.log"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A run directory for the factory (nothing is read below it).
    fn here() -> &'static Path {
        Path::new("/nonexistent/run")
    }

    /// The projection of `c`, its back-end made by the registry.
    fn proj(c: &RunConfig, run_dir: &Path) -> Result<Projection> {
        let backend = crate::backend::Registry::with_builtin().create(&c.backend, run_dir)?;
        c.projection(backend.as_ref())
    }

    /// The science text of `s` (default operations and site).
    fn text_of(s: &Science, run_dir: &Path) -> Result<String> {
        proj(&RunConfig::of(s, &Operations::default(), &Site::default()), run_dir).map(|p| p.text)
    }

    #[test]
    fn defaults_parse_from_a_minimal_text() {
        let c = RunConfig::parse("[backend]\nname = \"synthetic\"\n").unwrap();
        assert_eq!(c.limits.admission_fraction, 0.7);
        assert_eq!(c.limits.rss_guard_mb, 3072.0);
        assert_eq!(c.limits.watchdog_floor_s, 600.0);
        assert_eq!(c.limits.status_interval_s, 600.0);
        assert_eq!(c.stop_rule.min_fraction, 0.1);
        assert_eq!(c.stop_rule.tolerance, 0.2);
        assert!(c.workers.env.is_empty(), "no allocator settings by default");
        assert_eq!(c.workers.membind, "preferred");
        assert_eq!(c.workers.memory, "slice");
        assert_eq!(c.workers.oom_score_adj, 1000);
    }

    #[test]
    fn wrong_kinds_are_refused_by_name() {
        let base = "[backend]\nname = \"s\"\n";
        for (extra, word) in [
            ("[workers]\nnuma = \"autoo\"\n", "workers.numa"),
            ("[workers]\nmembind = \"loose\"\n", "workers.membind"),
            ("[workers]\nmemory = \"cgroup\"\n", "workers.memory"),
            ("[workers]\noom_score_adj = -5\n", "oom_score_adj"),
            (
                "[workers]\nper_node = 4\nenv = { MIMALLOC_ARENA_RESERVE = \"15GIB\" }\n",
                "single-process",
            ),
            // In any spelling, and in the names passed from the driver's environment
            (
                "[workers]\nper_node = 4\nenv = { mimalloc_arena_reserve = \"15GIB\" }\n",
                "single-process",
            ),
            (
                "[workers]\nper_node = 4\npass_env = [\"MIMALLOC_ARENA_MAX_OBJECT_SIZE\"]\n",
                "single-process",
            ),
            ("[limits]\nadmission_fraction = 0.0\n", "admission_fraction"),
            ("[limits]\nadmission_fraction = 2.0\n", "admission_fraction"),
            ("[limits]\nrss_guard_mb = 0.0\n", "rss_guard_mb"),
            ("[limits]\nheartbeat_s = 400.0\n", "heartbeat_s"),
            // the boundaries (verification 2): equal heartbeat and stale limit,
            // no failure allowed, two workers, the third allocator key
            (
                "[limits]\nheartbeat_s = 10.0\nstale_min_s = 10.0\n",
                "heartbeat_s",
            ),
            ("[limits]\nmax_worker_failures = 0\n", "max_worker_failures"),
            // An infinite guard, an empty node list
            ("[limits]\nrss_guard_mb = inf\n", "rss_guard_mb"),
            ("[workers]\nnuma = []\n", "workers.numa"),
            (
                "[workers]\nper_node = 2\nenv = { MIMALLOC_PURGE_DELAY = \"-1\" }\n",
                "single-process",
            ),
            ("[stop_rule]\noff = \"\"\n", "stop_rule.off"),
            ("[stop_rule]\nexempt = { a = \" \" }\n", "exempt"),
            ("[stop_rule]\nbudget_s = { a = 0.0 }\n", "budget_s"),
        ] {
            let text = format!("{extra}{base}");
            let e = RunConfig::parse(&text).unwrap_err();
            assert!(format!("{e:#}").contains(word), "{extra}: {e:#}");
        }
        // the single-process allocator settings with one worker: allowed
        let one = "[workers]\nper_node = 1\nenv = { MIMALLOC_ARENA_RESERVE = \"15GIB\" }\n[backend]\nname = \"s\"\n";
        assert!(RunConfig::parse(one).is_ok());
    }

    #[test]
    fn unknown_fields_are_refused() {
        assert!(RunConfig::parse("[backend]\nname = \"s\"\n[limits]\nrss_gaurd_mb = 1\n").is_err());
    }

    #[test]
    fn safe_names_are_injective_on_unsafe_ids() {
        assert_eq!(safe_name("abc.d-1_x"), "abc.d-1_x");
        let a = safe_name("B B#1");
        let b = safe_name("B_B#1");
        assert_ne!(a, b);
        assert!(!a.contains(' ') && !a.contains('/'));
    }

    /// The key paths (`section.key`, or `key` at the top) of a serialised table.
    fn paths(v: &toml::Value) -> std::collections::BTreeSet<String> {
        let mut out = std::collections::BTreeSet::new();
        for (k, x) in v.as_table().expect("a table") {
            match x {
                toml::Value::Table(t) if k != "backend" && k != "inputs" => {
                    for kk in t.keys() {
                        out.insert(format!("{k}.{kk}"));
                    }
                }
                _ => {
                    out.insert(k.clone());
                }
            }
        }
        out
    }

    /// Every operations value moved away from its default (each one checked).
    fn changed_operations() -> Operations {
        let mut o = Operations::default();
        o.run.nodes = 2;
        o.run.budget_core_h = 7.0;
        o.workers.per_node = 3;
        o.workers.numa = NumaSetting::Nodes(vec![1, 3]);
        o.workers.numa_min_free_mb = 1.0;
        o.workers.membind = "strict".into();
        o.workers.memory = "none".into();
        o.workers.group_memory_max_mb = 9.0;
        o.workers.oom_score_adj = 500;
        let l = &mut o.limits;
        l.node_mem_mb = 1.0;
        l.admission_fraction = 0.5;
        l.rss_guard_mb = 2.0;
        l.heavy_rss_guard_mb = 3.0;
        l.heavy_time_limit_s = 4.0;
        l.watchdog_factor = 5.0;
        l.watchdog_floor_s = 6.0;
        l.pilot_median_s.insert("s".into(), 7.0);
        l.heartbeat_s = 8.0;
        l.stale_factor = 9.0;
        l.stale_min_s = 10.0;
        l.status_interval_s = 11.0;
        l.rss_sample_s = 12.0;
        l.domain_mem_mb = 13.0;
        l.max_worker_failures = 14;
        l.engine_wall_limit_s = 15.0;
        l.barrier_memory_max_mb = 16.0;
        l.engine_second_wall_limit_s = 19.0;
        l.engine_rss_guard_mb = 20.0;
        l.single_lane = true;
        let r = &mut o.stop_rule;
        r.budget_s.insert("s".into(), 17.0);
        r.min_fraction = 0.5;
        r.tolerance = 0.3;
        r.off = Some("a reason".into());
        r.exempt.insert("t".into(), "a reason".into());
        o.admission.rss_margin = 2.0;
        o.admission.unknown_rss_mb = 18.0;
        o.admission.reserve = "mean".into();
        o.holds = HoldsSection {
            stop_flags: vec!["/flags/PAUSE".into()],
            wait_flags: vec!["/flags/DISK_HOLD".into()],
            min_free_gb: 21.0,
            free_disk_of: vec!["/disk".into()],
            every_s: 22.0,
            drain_s: 23.0,
            max_load_5min: 24.0,
            min_available_gib: 25.0,
            last_start_s: 26.0,
            shared_class_stops: vec!["/store/class_stops".into()],
            attempts_arrive: true,
        };
        o
    }

    fn science() -> Science {
        Science::parse(
            "[run]\nname = \"r\"\ntarget_chunk_s = 3.0\nmax_units_per_chunk = 4\n[inputs]\nplan = \"plan.json\"\n\
             [predictions]\nunknown_rss_mb = 500.0\n[backend]\nname = \"synthetic\"\nseed = 1\nphases = []\n",
        )
        .unwrap()
    }

    #[test]
    fn every_key_is_of_exactly_one_class() {
        let full = toml::Value::try_from(RunConfig::of(
            &science(),
            &changed_operations(),
            &Site::default(),
        ))
        .unwrap();
        let s = paths(&toml::Value::try_from(science()).unwrap());
        let o = paths(&toml::Value::try_from(changed_operations()).unwrap());
        let site = paths(&toml::Value::try_from(Site::default()).unwrap());
        assert!(s.is_disjoint(&o) && s.is_disjoint(&site) && o.is_disjoint(&site));
        let union: std::collections::BTreeSet<String> =
            s.iter().chain(&o).chain(&site).cloned().collect();
        assert_eq!(union, paths(&full), "a key of config.toml without its class");
        // the design's table and the keys it leaves to the run
        for k in ["run.name", "run.target_chunk_s", "run.max_units_per_chunk", "inputs", "predictions.records",
            "predictions.peak", "predictions.rss_margin", "predictions.unknown_rss_mb", "backend"] {
            assert!(s.contains(k), "{k} is science");
        }
        for k in ["run.nodes", "run.budget_core_h", "workers.per_node", "workers.numa", "workers.numa_min_free_mb",
            "workers.membind", "workers.memory", "workers.group_memory_max_mb", "workers.oom_score_adj",
            "limits.engine_wall_limit_s", "limits.barrier_memory_max_mb", "limits.rss_guard_mb",
            "stop_rule.tolerance", "admission.rss_margin", "admission.unknown_rss_mb", "admission.reserve",
            "limits.engine_second_wall_limit_s", "limits.engine_rss_guard_mb", "holds.stop_flags", "holds.wait_flags",
            "holds.min_free_gb", "holds.free_disk_of", "holds.every_s", "holds.drain_s",
            "limits.single_lane", "holds.max_load_5min", "holds.min_available_gib", "holds.last_start_s",
            "holds.shared_class_stops", "holds.attempts_arrive"] {
            assert!(o.contains(k), "{k} is operations");
        }
        for k in ["workers.command", "workers.env", "workers.pass_env", "workers.numactl"] {
            assert!(site.contains(k), "{k} is site");
        }
    }

    #[test]
    fn the_rendered_configuration_reads_back_to_its_three_tables() {
        let (s, o) = (science(), changed_operations());
        let site = Site {
            workers: WorkerSite {
                command: vec!["/bin/worker".into(), "worker".into()],
                numactl: "/bin/numactl".into(),
                env: BTreeMap::from([("A".into(), "1".into())]),
                pass_env: vec!["B".into()],
            },
        };
        let text = render(&s, &o, &site).unwrap();
        let c = RunConfig::parse(&text).unwrap();
        assert_eq!((c.science(), c.operations(), c.site()), (s.clone(), o.clone(), site.clone()));
        assert_eq!(c, RunConfig::of(&s, &o, &site));
        // deterministic bytes
        assert_eq!(render(&s, &o, &site).unwrap(), text);
        // the rules of RunConfig::parse hold for the rendering: an allocator setting of a single process with
        // three workers (site and operations together)
        let mut bad = site.clone();
        bad.workers.env.insert("MIMALLOC_ARENA_RESERVE".into(), "15GIB".into());
        assert!(format!("{:#}", render(&s, &o, &bad).unwrap_err()).contains("single-process"));
        // a unit planned alone needs the admission's reservation
        let mut none = o.clone();
        none.admission.unknown_rss_mb = 0.0;
        assert!(format!("{:#}", render(&s, &none, &site).unwrap_err()).contains("admission.unknown_rss_mb"));
    }

    #[test]
    fn the_science_text_ignores_operations_and_site() {
        let s = science();
        let base = RunConfig::of(&s, &Operations::default(), &Site::default());
        let other = RunConfig::of(
            &s,
            &changed_operations(),
            &Site {
                workers: WorkerSite {
                    command: vec!["/elsewhere".into()],
                    numactl: "n".into(),
                    env: BTreeMap::from([("X".into(), "y".into())]),
                    pass_env: vec!["Z".into()],
                },
            },
        );
        assert_ne!(base, other);
        assert_eq!(proj(&base, here()).unwrap().text, proj(&other, here()).unwrap().text);
        assert_eq!(proj(&base, here()).unwrap().text, text_of(&s, here()).unwrap());
        assert!(text_of(&s, here()).unwrap().contains(SCIENCE_TEXT_SCHEMA));
        // the proofs' digest is the sha256 of that text
        assert_eq!(proj(&base, here()).unwrap().sha256, crate::fsutil::sha256_hex(text_of(&s, here()).unwrap().as_bytes()));
        assert_eq!(proj(&base, here()).unwrap().sha256, proj(&other, here()).unwrap().sha256);
    }

    #[test]
    fn the_science_text_follows_every_science_key() {
        let s = science();
        let t = text_of(&s, here()).unwrap();
        let mut changes: Vec<(&str, Science)> = Vec::new();
        let mut x = s.clone();
        x.run.name = "other".into();
        changes.push(("run.name", x));
        let mut x = s.clone();
        x.run.target_chunk_s = 3.5;
        changes.push(("run.target_chunk_s", x));
        let mut x = s.clone();
        x.run.max_units_per_chunk = 5;
        changes.push(("run.max_units_per_chunk", x));
        let mut x = s.clone();
        x.inputs.insert("rules".into(), "rules.json".into());
        changes.push(("inputs (a name)", x));
        let mut x = s.clone();
        x.predictions.peak.push(crate::predict::PeakEntry {
            class: "A".into(),
            loops: None,
            peak_rss_mb: 1.0,
            wall_s: None,
            source: "a measurement".into(),
        });
        changes.push(("predictions.peak (an entry)", x));
        // every member of a peak entry alone, the attribution excepted
        let peak = |f: &dyn Fn(&mut crate::predict::PeakEntry)| {
            let mut x = s.clone();
            let mut e = crate::predict::PeakEntry {
                class: "A".into(),
                loops: Some(2),
                peak_rss_mb: 1.0,
                wall_s: Some(3.0),
                source: "measured on host h at 10:00".into(),
            };
            f(&mut e);
            x.predictions.peak.push(e);
            x
        };
        let with_peak = text_of(&peak(&|_| {}), here()).unwrap();
        for (what, f) in [
            ("peak.class", &(|e: &mut crate::predict::PeakEntry| e.class = "B".into()) as &dyn Fn(&mut crate::predict::PeakEntry)),
            ("peak.loops", &|e| e.loops = Some(3)),
            ("peak.loops absent", &|e| e.loops = None),
            ("peak.peak_rss_mb", &|e| e.peak_rss_mb = 2.0),
            ("peak.wall_s", &|e| e.wall_s = Some(4.0)),
            ("peak.wall_s absent", &|e| e.wall_s = None),
        ] {
            assert_ne!(text_of(&peak(f), here()).unwrap(), with_peak, "{what} must change the science text");
        }
        assert_eq!(
            text_of(&peak(&|e| e.source = "measured elsewhere, another day".into()), here()).unwrap(),
            with_peak,
            "a measurement's attribution is not science"
        );
        assert!(!with_peak.contains("host h") && !with_peak.contains("source"), "{with_peak}");
        let mut x = s.clone();
        x.predictions.rss_margin = 1.5;
        changes.push(("predictions.rss_margin", x));
        let mut x = s.clone();
        x.predictions.unknown_rss_mb = 600.0;
        changes.push(("predictions.unknown_rss_mb", x));
        let mut x = s.clone();
        x.backend.insert("seed".into(), toml::Value::Integer(2));
        changes.push(("backend.seed", x));
        for (what, x) in changes {
            assert_ne!(text_of(&x, here()).unwrap(), t, "{what} must change the science text");
        }
        // where an input lies is not what it is (its sha256 enters where it is read)
        let mut x = s.clone();
        x.inputs.insert("plan".into(), "/elsewhere/plan.json".into());
        assert_eq!(text_of(&x, here()).unwrap(), t);
    }

    #[test]
    fn the_three_tables_refuse_each_others_keys_and_wrong_values() {
        assert!(Science::parse("[run]\nnodes = 2\n[backend]\nname = \"s\"\n").is_err());
        assert!(Science::parse("[workers]\ncommand = [\"x\"]\n[backend]\nname = \"s\"\n").is_err());
        assert!(Science::parse("[admission]\nrss_margin = 2.0\n[backend]\nname = \"s\"\n").is_err());
        assert!(Science::parse("[predictions]\nrss_margin = 0.5\n[backend]\nname = \"s\"\n").is_err());
        assert!(Operations::parse("[backend]\nname = \"s\"\n").is_err());
        assert!(Operations::parse("[workers]\ncommand = [\"x\"]\n").is_err());
        assert!(Operations::parse("[predictions]\nrss_margin = 2.0\n").is_err());
        assert!(Operations::parse("[limits]\nengine_wall_limit_s = 0.0\n").is_err());
        assert!(Operations::parse("[limits]\nbarrier_memory_max_mb = inf\n").is_err());
        assert!(Operations::parse("[admission]\nrss_margin = 0.9\n").is_err());
        assert!(Operations::parse("[admission]\nunknown_rss_mb = -1.0\n").is_err());
        for bad in [
            "[admission]\nreserve = \"none\"\n",
            "[limits]\nengine_second_wall_limit_s = -1.0\n",
            "[limits]\nengine_rss_guard_mb = inf\n",
            "[holds]\nstop_flags = [\"PAUSE\"]\n",
            "[holds]\nmin_free_gb = -1.0\n",
            "[holds]\nevery_s = 0.0\n",
            "[holds]\nmax_load_5min = -1.0\n",
            "[holds]\nmin_available_gib = inf\n",
            "[holds]\nlast_start_s = -1.0\n",
            "[holds]\nshared_class_stops = [\"stops\"]\n",
        ] {
            assert!(Operations::parse(bad).is_err(), "{bad}");
        }
        assert!(Site::parse("[workers]\nper_node = 2\n").is_err());
        assert!(Site::parse("[limits]\nrss_guard_mb = 1.0\n").is_err());
        assert!(Site::parse("[workers]\ncommand = [\"/bin/w\"]\n").is_ok());
        // RunConfig::parse applies the science's rules and the operations' (the whole config.toml)
        let bad = |text: &str| format!("{:#}", RunConfig::parse(text).unwrap_err());
        assert!(bad("[predictions]\nrss_margin = 0.5\n[backend]\nname = \"s\"\n").contains("rss_margin"));
        assert!(bad("[admission]\nrss_margin = 0.5\n[backend]\nname = \"s\"\n").contains("admission.rss_margin"));
    }

    /// The text of the `[backend]` table alone is gone, and every site that hashed it (manifest.rs 2, phase.rs
    /// 4, driver.rs 8, worker.rs 1, merge.rs 4, tests/scale.rs 1) takes the science.
    #[test]
    fn every_former_site_takes_the_science_text() {
        let gone = [concat!("backend", "_text"), concat!("backend", "_sha256")];
        for (file, text, sites) in [
            ("config.rs", include_str!("config.rs"), 1),
            ("manifest.rs", include_str!("manifest.rs"), 2),
            ("phase.rs", include_str!("phase.rs"), 2),
            ("driver.rs", include_str!("driver.rs"), 8),
            ("worker.rs", include_str!("worker.rs"), 1),
            ("merge.rs", include_str!("merge.rs"), 4),
            ("chunkfile.rs", include_str!("chunkfile.rs"), 1),
            ("tests/scale.rs", include_str!("../tests/scale.rs"), 1),
        ] {
            for g in gone {
                // config.rs names it once: in the doctest that does not compile
                let allowed = usize::from(file == "config.rs" && g == gone[0]);
                assert_eq!(text.matches(g).count(), allowed, "{file} still names {g}");
            }
            let n = text.matches("science").count();
            assert!(n >= sites, "{file}: {n} uses of the science, {sites} former sites");
        }
        assert!(include_str!("config.rs").contains("/// ```compile_fail\n    /// let c = gammaloop_renorm::config"));
    }

    #[test]
    fn the_admission_reads_the_admission_section_and_the_plan_its_prediction() {
        let a = AdmissionSection {
            rss_margin: 2.0,
            unknown_rss_mb: 600.0,
            reserve: "peak".into(),
        };
        // a unit planned alone: the admission's reservation, then its stratum's measured peak with the admission's margin
        assert_eq!(crate::driver::admission_mb(None, 250.0, true, &a), 600.0);
        assert_eq!(crate::driver::admission_mb(Some(100.0), 250.0, true, &a), 200.0);
        // any other: the plan's prediction, or the measured peak if larger
        assert_eq!(crate::driver::admission_mb(None, 250.0, false, &a), 250.0);
        assert_eq!(crate::driver::admission_mb(Some(300.0), 250.0, false, &a), 300.0);
    }

    /// A non-empty `[predictions] records` is refused by name at the factory of every table that holds it (the
    /// science's and the whole configuration's parse), saying where the import belongs; an empty selection is the
    /// default and is no member of the text.
    #[test]
    fn a_records_selection_is_refused_by_name() {
        let base = "[backend]\nname = \"synthetic\"\nphases = []\n";
        let empty = format!("[predictions]\nrecords = []\n{base}");
        assert_eq!(text_of(&Science::parse(&empty).unwrap(), here()).unwrap(), text_of(&Science::parse(base).unwrap(), here()).unwrap());
        assert!(!text_of(&Science::parse(base).unwrap(), here()).unwrap().contains("records"));
        let one = format!("[predictions]\nrecords = [\"/earlier/run/records/o1.S\"]\n{base}");
        for e in [Science::parse(&one).unwrap_err(), RunConfig::parse(&one).unwrap_err()] {
            let e = format!("{e:#}");
            assert!(e.contains("[predictions] records") && e.contains("`run create`") && e.contains("refused"), "{e}");
        }
    }

    /// The text is printed from TYPED values: an integer and a float spelling of a floating member give one
    /// text, a default written out equals the default left out, the order of a file does not matter.
    #[test]
    fn the_science_text_is_canonical() {
        let parse = |text: &str| Science::parse(text).unwrap();
        let a = parse(
            "[run]\nname = \"x\"\nmax_units_per_chunk = 4\n[predictions]\nunknown_rss_mb = 4000\n\
             [backend]\nname = \"synthetic\"\nphases = [{ id = \"o1\", order = 1 }]\n\
             classes = [{ phase = \"o1\", name = \"A\", units = 2, rss_mb = 4000 }]\n",
        );
        let b = parse(
            "[backend]\nphases = [{ order = 1, id = \"o1\", deps = [] }]\nseed = 0\nname = \"synthetic\"\n\
             build = \"synthetic-1\"\nclasses = [{ name = \"A\", phase = \"o1\", units = 2, rss_mb = 4000.0, loops = 1 }]\n\
             [predictions]\nunknown_rss_mb = 4000.0\nrss_margin = 1.25\n[run]\ntarget_chunk_s = 2400.0\n\
             max_units_per_chunk = 4\nname = \"x\"\n",
        );
        let (ta, tb) = (text_of(&a, here()).unwrap(), text_of(&b, here()).unwrap());
        assert_eq!(ta, tb);
        assert!(ta.contains("unknown_rss_mb = 4000.0") && ta.contains("rss_mb = 4000.0"), "{ta}");
        // keys sorted at every depth
        assert!(ta.find("max_units_per_chunk").unwrap() < ta.find("target_chunk_s").unwrap(), "{ta}");
        assert!(ta.find("build = ").unwrap() < ta.find("seed = ").unwrap(), "{ta}");
    }

    /// A floating member is the value the TOML library parsed (two spellings of one number are one text, minus
    /// zero is zero, the project's 1.01 s against 1.0 s two texts); a non-finite value is refused by name, for a
    /// member of the science, of a back-end and of the operations, through `RunConfig::parse`.
    #[test]
    fn a_floating_member_is_the_value_parsed_and_finite() {
        let doc = |run: &str, class: &str, limits: &str| {
            format!(
                "[run]\n{run}\n[limits]\n{limits}\n[backend]\nname = \"synthetic\"\n\
                 phases = [{{ id = \"o1\", order = 1 }}]\nclasses = [{{ phase = \"o1\", name = \"A\", units = 2, {class} }}]\n"
            )
        };
        let text = |run: &str, class: &str| {
            let c = RunConfig::parse(&doc(run, class, "")).unwrap();
            text_of(&c.science(), here()).unwrap()
        };
        assert_eq!(text("target_chunk_s = 1", "rss_mb = 0.5"), text("target_chunk_s = 1.00", "rss_mb = 5e-1"));
        assert_eq!(text("target_chunk_s = 2.0", "rss_mb = -0.0"), text("target_chunk_s = 2.0", "rss_mb = 0.0"));
        assert_ne!(text("target_chunk_s = 1.01", "rss_mb = 0.5"), text("target_chunk_s = 1.0", "rss_mb = 0.5"));
        for (run, class, limits, path) in [
            ("target_chunk_s = inf", "rss_mb = 1.0", "", "science.run.target_chunk_s"),
            ("target_chunk_s = 1.0", "rss_mb = nan", "", "science.backend.classes[0].rss_mb"),
            ("target_chunk_s = 1.0", "rss_mb = 1.0", "heartbeat_s = -inf", "operations.limits.heartbeat_s"),
        ] {
            let e = format!("{:#}", RunConfig::parse(&doc(run, class, limits)).unwrap_err());
            assert!(e.contains(path) && e.contains("not a finite number"), "{e}");
        }
    }
}
