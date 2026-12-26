//! The one trait behind which the work of a unit sits.
//!
//! The driver knows nothing of graphs, forests or Laurent coefficients: it
//! asks a [`Backend`] for the phases of an order, the units of a phase, a
//! worker-side [`UnitEvaluator`] that turns one unit into a [`UnitOutcome`],
//! the algebra of a barrier, and once per order the insertion model of the
//! next order. Values are opaque canonical texts owned by the back-end; the
//! driver adds and compares them only through [`Backend::add_values`] and
//! [`Backend::values_equal`], within one process (canonical forms are not
//! comparable as text across processes in general).
//!
//! Rules every back-end keeps (they are the driver's contract):
//! - ONLY VALUES ARE RESULTS: an evaluation that does not end in
//!   [`UnitOutcome::Values`] (a refusal, an error, a time-out, a missing
//!   record, a tool's exit, whatever its cause) returns a [`UnitFailure`] with
//!   its stage and the cause it observed. It is never published, spilled or
//!   reused: the worker fails the item, the driver's crash rules bound it
//!   within the attempt (re-queued, the heavy lane, quarantine), and the next
//!   attempt computes the unit from its beginning. A unit for which no diagram
//!   is generated, or which the scheme refuses, is such a failure, never empty
//!   rows (an empty row set means "the unit is exactly zero");
//! - rows carry the loop count of their contribution: class sums are kept per
//!   loop stratum;
//! - a unit is a pure function of its [`UnitSpec`], the files of its declared
//!   inputs and the back-end's build: the driver re-runs exactly the chunks
//!   whose declared inputs changed.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use eyre::Result;
use serde::{Deserialize, Serialize};

/// One phase of an order (A, B, B', B'', C, C', C7, D).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct PhaseSpec {
    /// Identifier, unique in the run (for example `"o2.B"`).
    pub id: String,
    /// The order of the step this phase belongs to.
    pub order: u32,
    /// Phases (of this or earlier orders) whose barrier must be passed first.
    pub deps: Vec<String>,
    /// Whether the phase has units (`false`: algebra only, run at its barrier).
    pub has_units: bool,
    /// The run inputs `units()` and `classes()` read (a class list, the
    /// generation options, ...). Their sha256 enter the plan hash: a change
    /// re-plans the phase. `PlanContext.inputs` holds exactly these (an
    /// undeclared input cannot be read while planning).
    #[serde(default)]
    pub plan_inputs: Vec<String>,
    /// Run inputs of the same kind that a run may leave out (a restriction to
    /// a part of the units).
    #[serde(default)]
    pub optional_inputs: Vec<String>,
}

impl PhaseSpec {
    /// The names of the inputs of a run over `inputs` that planning reads.
    pub fn read_by_planning<'a>(&'a self, inputs: &'a BTreeMap<String, PathBuf>) -> impl Iterator<Item = &'a String> {
        self.plan_inputs.iter().chain(self.optional_inputs.iter().filter(|n| inputs.contains_key(*n)))
    }
}

/// One unit of work (an SO unit, a graph of the reference-route sample, a check-class unit, ...).
/// One unit is one scheduling item.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct UnitSpec {
    /// Identifier, unique in the phase; stable across plans.
    pub id: String,
    /// The leg class the unit belongs to; chunks hold units of one class.
    pub class: String,
    /// The cost stratum (legs, degree, ghost number, loops); the stop rule,
    /// the watchdog and the cost tracker work per stratum.
    pub stratum: String,
    /// Loop count of the unit's contribution.
    pub loops: u32,
    /// Sort key inside a class: root vacuum-family set, then certificate.
    pub sort_key: String,
    /// Predicted single-thread seconds (from measured stratum times).
    pub predicted_s: f64,
    /// Predicted peak RSS in MB.
    pub predicted_rss_mb: f64,
    /// Belongs to a check sample (reference route, per member, check
    /// class): scheduled first.
    #[serde(default)]
    pub sample: bool,
    /// Scheduled last and dropped first (for example the five-leg check
    /// class).
    #[serde(default)]
    pub last: bool,
    /// Names of the run inputs the unit reads (for input-hash invalidation).
    #[serde(default)]
    pub inputs: Vec<String>,
    /// Back-end data the worker needs to evaluate the unit (opaque).
    #[serde(default)]
    pub payload: serde_json::Value,
    /// The back-end's predictions are assumed, not measured: the driver
    /// never admits the unit on them (`predict`).
    #[serde(default)]
    pub assumed: bool,
    /// Set by the driver: no measurement, the unit runs alone (the plan's
    /// `[predictions] unknown_rss_mb`), admitted and guarded at the
    /// admission's `[admission] unknown_rss_mb`.
    #[serde(default)]
    pub alone: bool,
    /// Set by the driver: the unit's memory guard from its measured peak
    /// (with the margin) or the ceiling of an unmeasured unit.
    #[serde(default)]
    pub rss_ceiling_mb: Option<f64>,
    /// A scheduling rank of the back-end (e.g. the groups run's stage, then its estimated cost): chunks are
    /// taken by priority, then by this rank (absent: after every ranked chunk), then longest predicted first.
    /// Scheduling only: not part of any input hash.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub schedule: Option<String>,
    /// Units of the same phase that must have a result first (a unit that reads theirs from the run directory). They
    /// stand in the unit's input hash.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub after: Vec<String>,
    /// The key of the check of the engine's settings that the unit waits for: until a worker of this drive has written
    /// that check ([`crate::packed::unit::start_check_path`]), one unit of the key runs at a time. Scheduling only: not
    /// part of any input hash.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub start_check: Option<String>,
}

/// The stage of a [`UnitFailure`] that is the host's, not the unit's (no space, an unreadable input): the driver tries
/// the unit again later, and stops by name after `max_worker_failures` in a row; no crash is counted.
pub const HOST_STAGE: &str = "host";
/// The stage of a [`UnitFailure`] that ends the drive by name: something is wrong with the run, not with the unit.
pub const STOP_STAGE: &str = "stop";
/// The stage of a failure that stops the unit's class ([`crate::packed::unit::class_stop_path`]): no unit of the class
/// is started any more, the drive goes on with the others.
pub const CLASS_STAGE: &str = "class";
/// The field of a unit's record that says its rows are in a file and not in the result. The class of such a unit has no
/// sum from rows; it is listed in [`PhaseSums::in_files`].
pub const ROWS_IN_PACK: &str = "rows_in_pack";

/// One row of a unit's result: the coefficient of `eta^r eps^-k` of one
/// channel, invariant and coupling monomial.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord)]
pub struct Row {
    /// `(r, k)`.
    pub key: (i32, i32),
    /// Loop count of this contribution (class sums per loop stratum).
    pub loops: u32,
    /// Projector channel (empty if none).
    #[serde(default)]
    pub channel: String,
    /// Group-flavour invariant (empty if none).
    #[serde(default)]
    pub invariant: String,
    /// Coupling monomial (empty if none).
    #[serde(default)]
    pub coupling: String,
    /// The value, a canonical text of the back-end.
    pub value: String,
}

/// What a unit produced: VALUES, the only kind of result. A negative outcome is a [`UnitFailure`], which no
/// result file and no spill can hold: a line of an older format that holds one does not parse as a
/// [`UnitOutcome`], so every reader takes it as no delivery (a result file: corrupted, recomputed; a spill line:
/// skipped).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(tag = "outcome", rename_all = "snake_case")]
pub enum UnitOutcome {
    /// Values (possibly no row: the unit is exactly zero) and the per-unit
    /// checks (C1, C3, C12, no Dirac word, ...): `false` marks the unit wrong.
    Values {
        rows: Vec<Row>,
        #[serde(default)]
        checks: BTreeMap<String, bool>,
        /// The back-end's own per-unit record (for example the per-graph
        /// record of the forest with its raw keys and loop ratio), kept in
        /// the result file for the barrier algebra and for audits.
        #[serde(default, skip_serializing_if = "serde_json::Value::is_null")]
        record: serde_json::Value,
    },
}

impl UnitOutcome {
    /// Whether every check passed.
    pub fn checks_pass(&self) -> bool {
        let UnitOutcome::Values { checks, .. } = self;
        checks.values().all(|v| *v)
    }

    /// The names of the unit's checks that failed. THE ONE RULE of a failed check: the barrier's class sums leave
    /// the unit's class without a sum for exactly these names, and a status that reads results marks the unit
    /// failed by the same names.
    pub fn failed_checks(&self) -> Vec<&str> {
        let UnitOutcome::Values { checks, .. } = self;
        checks
            .iter()
            .filter(|(_, v)| !**v)
            .map(|(k, _)| k.as_str())
            .collect()
    }
}

/// A FAILED evaluation of a unit: never a result. The worker publishes and spills nothing for its item and fails
/// the item with this text (the existing item-failed route: the driver's crash rules bound it within the attempt),
/// and the attempt keeps it in its events, ledger and marks. A failure before the unit's files are whole is not a
/// failed CHECK on whole files: that stays a [`UnitOutcome::Values`] with a `false` check and its diagnosis.
#[derive(Debug, Clone, PartialEq)]
pub struct UnitFailure {
    /// The step of the evaluation that failed (`engine`, `contraction`, `generation`, ...).
    pub stage: String,
    /// What was OBSERVED, nothing inferred: the exit status or signal, the engine's status and message, the tool's
    /// record; `unknown` where nothing more is known.
    pub cause: String,
}

impl UnitFailure {
    /// A failure at `stage` with the observed `cause`.
    pub fn new(stage: impl Into<String>, cause: impl std::fmt::Display) -> UnitFailure {
        let cause = cause.to_string();
        UnitFailure {
            stage: stage.into(),
            cause: if cause.trim().is_empty() { "unknown".to_owned() } else { cause },
        }
    }
}

impl std::fmt::Display for UnitFailure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "failed at {}: {}", self.stage, self.cause)
    }
}

/// One file of a unit as [`UnitEvaluator::compute`] names it (receipt `computed`).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct NamedFile {
    /// Relative to the run directory.
    pub path: String,
    /// The sha256 of its bytes (lowercase hex) and its length.
    pub sha256: String,
    pub len: u64,
}

/// What [`UnitEvaluator::compute`] gives: the unit's files, whole and synced, all in its work directory `work`
/// (relative to the run directory; the sync of the ancestors of a new work directory is not made here: these
/// names alone do not make a unit durable across a crash); or `Ended`, a failure observed before the files were
/// whole (a [`UnitFailure`], never a result); or `Fault`, no outcome (the session ends): the run's root refused
/// for its form or not there (its one form: absolute and normalised; a root longer than one operating-system
/// pathname is refused as unreadable), or a file compute reads that cannot be read (Unreadable: a link at or
/// below the root, a permission, an I/O error), be it a sealed input, the engine's records, a step-(1) or a
/// tool's output. An absent output of the engine, of step (1) or of a tool keeps the failure it had before the
/// split (`Ended`): in particular records that are ABSENT (an engine that exited without writing them) give the
/// engine's `no record`, an exception decided (no value and no verdict changes); records that are there and not
/// UTF-8 are the records' failure; only a records file that exists and cannot be read is the `Fault`.
#[derive(Debug, Clone, PartialEq)]
pub enum Computed {
    Files { work: String, files: Vec<NamedFile> },
    Ended(UnitFailure),
    Fault(FilesFault),
}

/// Why [`UnitEvaluator::checks`] gave no [`UnitOutcome`]: `Absent` and `Changed` (a named file gone, or not the
/// bytes it was named with, or names that are not the unit's) are a FALSE CHECK of the unit (receipt `check`);
/// `Unreadable` (a link or a directory in its place, a permission, an I/O error) is no outcome: the session ends
/// and the unit stays unchecked. A sealed input of the checks gives the same kinds, its `path` absolute.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FilesFault {
    Absent { path: String },
    Changed { path: String, detail: String },
    Unreadable { path: String, detail: String },
}

impl std::fmt::Display for FilesFault {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            FilesFault::Absent { path } => write!(f, "absent: {path}"),
            FilesFault::Changed { path, detail } => write!(f, "changed: {path}: {detail}"),
            FilesFault::Unreadable { path, detail } => write!(f, "unreadable: {path}: {detail}"),
        }
    }
}

impl std::error::Error for FilesFault {}

/// A key-value Δ store (child entries in child form). The driver gives each
/// worker one: reads see the merged stores of the phases whose store the
/// item's units declare as an input (`"<phase>.store"`: its sha256 is in the
/// input hash of every unit that reads it) plus what this worker appended in
/// this phase; writes go to the worker's own append-only segment, each line
/// tagged with the item and input hash that wrote it. At the barrier only
/// lines of items whose result is current are merged (a re-run replaces its
/// earlier lines), collisions compared by value.
pub trait DeltaStore {
    /// The value stored under `key`.
    fn get(&mut self, key: &str) -> Option<String>;
    /// Appends `key -> value` (a miss computed on the spot).
    fn put(&mut self, key: &str, value: &str) -> Result<()>;
}

/// A store that holds nothing and refuses writes (phases that must not write).
pub struct NoStore;

impl DeltaStore for NoStore {
    fn get(&mut self, _key: &str) -> Option<String> {
        None
    }
    fn put(&mut self, key: &str, _value: &str) -> Result<()> {
        Err(eyre::eyre!("this phase has no writable store (key {key})"))
    }
}

/// What a back-end is told when it enumerates the units of a phase.
#[derive(Debug, Clone)]
pub struct PlanContext<'a> {
    pub run_dir: &'a Path,
    pub phase: &'a PhaseSpec,
    /// The insertion model of this order made by the driver (`None` at order
    /// 1, where the back-end's own model is used): path and sha256.
    pub model: Option<(&'a Path, &'a str)>,
    /// Named input files of the run (configured inputs and barrier outputs).
    pub inputs: &'a BTreeMap<String, PathBuf>,
}

/// What a worker is told when it opens (long-lived; it may be handed chunks
/// of several phases of the same order).
#[derive(Debug, Clone)]
pub struct WorkerContext<'a> {
    pub run_dir: &'a Path,
    pub node: usize,
    pub worker: usize,
    pub order: u32,
    pub model: Option<(&'a Path, &'a str)>,
    pub inputs: &'a BTreeMap<String, PathBuf>,
    /// The engine's wall limit per graph, s (`[limits] engine_wall_limit_s`, an operations value):
    /// appended to an engine's command line at invocation, never part of a work path or an
    /// identity.
    pub engine_wall_limit_s: f64,
    /// The wall limit, s, of a second pass over the graphs cut at the first (`[limits] engine_second_wall_limit_s`; 0:
    /// no second pass), and the memory at which one engine process is killed, MB (`[limits] engine_rss_guard_mb`; 0:
    /// none set). Operations, as the first limit.
    pub engine_second_wall_limit_s: f64,
    pub engine_rss_guard_mb: f64,
}

/// One summed entry of a class and loop stratum.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord)]
pub struct SumRow {
    pub key: (i32, i32),
    pub channel: String,
    pub invariant: String,
    pub coupling: String,
    pub value: String,
}

/// Per class and loop stratum: the summed rows, sorted by
/// `(key, channel, invariant, coupling)`.
pub type StratumSums = Vec<SumRow>;

/// The merged result of one phase, handed to the barrier algebra.
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq)]
pub struct PhaseSums {
    /// `class -> loops -> sums`, only for complete classes.
    pub classes: BTreeMap<String, BTreeMap<u32, StratumSums>>,
    /// Classes without a sum, with the reasons (refused units, errors,
    /// quarantined units, stopped strata).
    pub incomplete: BTreeMap<String, Vec<String>>,
    /// Complete classes whose units keep their rows in files of their own ([`ROWS_IN_PACK`]): class -> the units' ids
    /// and their records' field, in the order of the units. They have no entry in `classes`: no sum was made.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub in_files: BTreeMap<String, Vec<(String, serde_json::Value)>>,
}

/// What the barrier algebra is told.
#[derive(Debug, Clone)]
pub struct BarrierContext<'a> {
    pub run_dir: &'a Path,
    pub phase: &'a PhaseSpec,
    pub sums: &'a PhaseSums,
    /// Where the algebra writes its outputs.
    pub out_dir: &'a Path,
    pub inputs: &'a BTreeMap<String, PathBuf>,
    /// The merged Δ store of the phase (a JSON-lines file of `[key, value]`).
    pub store: &'a Path,
    /// The verified result files of the phase (chunk, part and unit files),
    /// for a back-end that sums from its own per-unit records
    /// (`classsum::ClassSum::add_record`) rather than from the rows.
    pub result_files: &'a [PathBuf],
    /// The engine's wall limit per graph, s (operations; [`WorkerContext`]).
    pub engine_wall_limit_s: f64,
    /// The memory ceiling, MB, of the barrier's class sums (`[limits]
    /// barrier_memory_max_mb`, an operations value).
    pub barrier_memory_max_mb: f64,
}

/// What a barrier produced.
#[derive(Debug, Clone, Default)]
pub struct BarrierOutcome {
    /// Named output files; each becomes a run input of later phases.
    pub outputs: BTreeMap<String, PathBuf>,
    /// Checks of the algebra (C2-C6, C10, C11, C12 at the order barrier, the
    /// weight-sensitive class checks); a `false` stops the run. An empty
    /// set is refused by the driver (a barrier without a check does not pass).
    pub checks: BTreeMap<String, bool>,
    /// Texts the algebra records (a relaxed normalisation refused, a skipped
    /// check and its reason); kept in the barrier record and the report.
    pub notes: BTreeMap<String, String>,
}

/// What the order step is told when the driver asks for the insertion model.
#[derive(Debug, Clone)]
pub struct OrderContext<'a> {
    pub run_dir: &'a Path,
    /// The order just completed; the model is that of order `order + 1`.
    pub order: u32,
    pub inputs: &'a BTreeMap<String, PathBuf>,
    /// Where to write the model.
    pub out: &'a Path,
}

/// The failure of [`UnitEvaluator::compute`] and [`UnitEvaluator::checks`] of a back-end that does not split.
fn unsplit(unit: &UnitSpec) -> UnitFailure {
    UnitFailure::new("backend", format!("unit {}: this back-end does not split its checks from its evaluation", unit.id))
}

/// The worker side of a back-end: holds what is long-lived (model,
/// projector tables, group-factor table, read-only store handles).
pub trait UnitEvaluator {
    /// Evaluates one unit: its values, or the failure it observed (never a result). By default
    /// [`UnitEvaluator::compute`], then [`UnitEvaluator::checks`]; a file fault of either is the failure of stage
    /// `files`. A back-end that does not split implements this method alone.
    fn evaluate(
        &mut self,
        unit: &UnitSpec,
        store: &mut dyn DeltaStore,
    ) -> std::result::Result<UnitOutcome, UnitFailure> {
        match self.compute(unit, store) {
            Computed::Ended(failure) => Err(failure),
            Computed::Fault(fault) => Err(UnitFailure::new("files", fault)),
            Computed::Files { work, files } => {
                self.checks(unit, &work, &files).unwrap_or_else(|fault| Err(UnitFailure::new("files", fault)))
            }
        }
    }

    /// Computes one unit's files and names them (`Backend::files`): the evaluation up to the point where
    /// the files are whole, with its failures on the way. Default: a failure.
    fn compute(&mut self, unit: &UnitSpec, store: &mut dyn DeltaStore) -> Computed {
        let _ = store;
        Computed::Ended(unsplit(unit))
    }

    /// The checks of one unit (`Backend::checks`), made ONLY from the unit's spec, the named `files` (each
    /// read without following a link and compared with its name before it is parsed; all in the work directory
    /// `work`, which the caller gives: that it is this unit's of this attempt is the caller's obligation) and
    /// the run's sealed inputs. No process, no write, no clock. The unit's values, or the failure a decision
    /// on the named files observed; `Err`, a fault of the files (no outcome). Default: a failure.
    fn checks(
        &self,
        unit: &UnitSpec,
        work: &str,
        files: &[NamedFile],
    ) -> std::result::Result<std::result::Result<UnitOutcome, UnitFailure>, FilesFault> {
        let _ = (work, files);
        Ok(Err(unsplit(unit)))
    }

    /// The comparisons a unit's files hold, made once more from the records themselves, by graph: for a gate, which takes
    /// no result of the run over. `work` is a folder of its own that does not exist yet. Default: the unit holds none.
    ///
    /// # Errors
    ///
    /// Files that cannot be read or are not the unit's; a comparison that did not come to an end.
    fn compare_again(&self, unit: &UnitSpec, work: &Path) -> Result<BTreeMap<String, crate::packed::unit::Again>> {
        let _ = (unit, work);
        Ok(BTreeMap::new())
    }

    /// Runs a unit whose checks failed through the reference route and the
    /// cache route and compares them; returns a human-readable diagnosis and
    /// whether the two routes agree.
    fn diagnose(&mut self, unit: &UnitSpec, store: &mut dyn DeltaStore) -> (bool, String) {
        let _ = (unit, store);
        (false, "this back-end has no reference route".to_owned())
    }

    /// The peak resident memory, MB, of the processes the evaluator started for the unit it evaluated last (an
    /// engine, a tool; they run one after another while the worker waits), `None` if it started none. The worker
    /// adds it to its own peak: a unit's record then states the memory the unit held (worker and children), which
    /// is what the driver's measured stratum peak and later predictions read (the worker's own peak alone is a
    /// fraction of an engine child's).
    fn children_peak_rss_mb(&self) -> Option<f64> {
        None
    }
}

/// The member paths of a back-end's science value ([`Backend::science`]): a table's keys; an array of tables'
/// members as `key.member` (the union over its entries), nested the same way; any other value is a leaf. The
/// inventory tests compare it with their single-field controls (a member that leaves the science leaves this
/// set).
pub fn science_member_paths(v: &toml::Value) -> std::collections::BTreeSet<String> {
    fn walk(prefix: &str, v: &toml::Value, out: &mut std::collections::BTreeSet<String>) {
        match v {
            toml::Value::Table(t) => {
                for (k, x) in t {
                    let p = if prefix.is_empty() { k.clone() } else { format!("{prefix}.{k}") };
                    walk(&p, x, out);
                }
            }
            toml::Value::Array(a) if !a.is_empty() && a.iter().all(|x| x.is_table()) => {
                for x in a {
                    walk(prefix, x, out);
                }
            }
            _ => {
                out.insert(prefix.to_owned());
            }
        }
    }
    let mut out = std::collections::BTreeSet::new();
    walk("", v, &mut out);
    out
}

/// A back-end: the driver's view of the physics.
pub trait Backend {
    /// Name (as in the run configuration).
    fn name(&self) -> &str;

    /// Build identity: everything that makes two binaries' results
    /// comparable (commit, features). Part of every input hash.
    fn build_id(&self) -> String;

    /// The members of the back-end's `[backend]` table that a decision reads, TYPED and validated as the factory
    /// parsed them: the `backend` member of the science text. Numbers are the typed values (an integer and a float
    /// spelling of one floating value give one text), a default written out equals the default left out, and no
    /// member is a path, a time, a host name or an output-only switch. Each back-end documents its inventory.
    fn science(&self) -> Result<toml::Value>;

    /// The phases of the run, in an order compatible with their deps.
    fn phases(&self) -> Result<Vec<PhaseSpec>>;

    /// The units of a phase (deterministic).
    fn units(&self, ctx: &PlanContext) -> Result<Vec<UnitSpec>>;

    /// The classes the phase must produce, units or not. A class without a
    /// unit (no diagram generated) is a refusal: it is reported without a
    /// sum, never left out. A unit of a class not listed here is refused at
    /// planning.
    fn classes(&self, ctx: &PlanContext) -> Result<Vec<String>>;

    /// Opens the worker side (called once per worker process and order).
    fn open_worker(&self, ctx: &WorkerContext) -> Result<Box<dyn UnitEvaluator>>;

    /// The algebra of a phase's barrier, run on one node.
    fn barrier(&self, ctx: &BarrierContext) -> Result<BarrierOutcome>;

    /// The units that wait for something still on its way (`[holds] attempts_arrive`), by id, each with what is missing.
    /// Asked once per drive.
    fn not_home(&self, _inputs: &BTreeMap<String, PathBuf>) -> Result<BTreeMap<String, String>> {
        Err(eyre::eyre!("holds.attempts_arrive: the back-end {} takes no attempts", self.name()))
    }

    /// What a gate over the files of a run ([`crate::packed::gate`]) takes from them without a check of its own, one
    /// sentence each: named in its verdict.
    fn taken_over(&self) -> Vec<String> {
        Vec::new()
    }

    /// What the values of a run are, name by name (the order, what was left out of it), so that nobody takes them for
    /// others: named in the gate's verdict and beside every pack it lets pass. `sample`: the graphs are a sample, and its
    /// description; no class of such a run is whole.
    fn values_of(&self) -> BTreeMap<String, String> {
        BTreeMap::new()
    }

    /// What judges the values of a run with these inputs, name by name: the comparing program, the checkers asked for, the
    /// settings every record must state. A run and the cuts that close its open graphs have the same.
    ///
    /// # Errors
    ///
    /// An input that cannot be read.
    fn judged_by(&self, _inputs: &BTreeMap<String, PathBuf>) -> Result<BTreeMap<String, String>> {
        Ok(BTreeMap::new())
    }

    /// The independent checkers whose answer on every pack a class needs to pass ([`crate::packed::closing`]).
    fn checkers(&self) -> Vec<String> {
        Vec::new()
    }

    /// The insertion model of order `ctx.order + 1`, written to `ctx.out`.
    /// Called once per order, by the driver.
    fn insertion_model(&self, ctx: &OrderContext) -> Result<()>;

    /// `a + b` of two values.
    fn add_values(&self, a: &str, b: &str) -> Result<String>;

    /// Whether two values are equal as values.
    fn values_equal(&self, a: &str, b: &str) -> Result<bool>;

    /// Whether two deliveries of one unit (two hosts, a recomputation) are the
    /// same result: decided on their content, never on what depends on the
    /// process or the clock (timings, a text form a process may choose). The
    /// default is exact equality; a back-end whose records carry such data
    /// (the forest) compares the rest.
    fn same_delivery(&self, a: &UnitOutcome, b: &UnitOutcome) -> Result<bool> {
        Ok(a == b)
    }
}

/// Makes a back-end from the `[backend]` table of a run configuration.
pub trait BackendFactory: Send + Sync {
    /// The name in `[backend] name = ...`.
    fn name(&self) -> &str;
    /// Builds the back-end.
    fn create(&self, config: &toml::Table, run_dir: &Path) -> Result<Box<dyn Backend>>;
}

/// The back-ends a binary offers.
#[derive(Default)]
pub struct Registry {
    factories: Vec<Box<dyn BackendFactory>>,
}

impl Registry {
    /// A registry with the synthetic back-end.
    pub fn with_builtin() -> Self {
        let mut r = Registry::default();
        r.add(Box::new(crate::synthetic::SyntheticFactory));
        r
    }

    /// Adds a factory (a binary that links the forest adds its back-end).
    pub fn add(&mut self, factory: Box<dyn BackendFactory>) {
        self.factories.push(factory);
    }

    /// The names of the back-ends offered, in the order they were added.
    pub fn names(&self) -> Vec<&str> {
        self.factories.iter().map(|f| f.name()).collect()
    }

    /// Builds the back-end named in `config`.
    pub fn create(&self, config: &toml::Table, run_dir: &Path) -> Result<Box<dyn Backend>> {
        let name = config
            .get("name")
            .and_then(|v| v.as_str())
            .ok_or_else(|| eyre::eyre!("[backend] has no name"))?;
        let f = self
            .factories
            .iter()
            .find(|f| f.name() == name)
            .ok_or_else(|| {
                eyre::eyre!(
                    "no back-end named {name:?} in this binary (have: {})",
                    self.factories
                        .iter()
                        .map(|f| f.name().to_owned())
                        .collect::<Vec<_>>()
                        .join(", ")
                )
            })?;
        f.create(config, run_dir)
    }
}
