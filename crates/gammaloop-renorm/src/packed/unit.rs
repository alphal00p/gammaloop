//! A unit of the packed run, from its plan to its pack.
//!
//! What is common to every engine sits here: the plan of the units from the index ([`plan_units`]), the scratch folder,
//! the engine session, the pack written and read back, the comparison of the settings used with those planned, the
//! control sample. What the engine's records mean sits behind [`Route`].
//!
//! Two kinds of units ([`Kind`]):
//! - `main`: one chunk of a class; every graph evaluated, its record kept as the engine wrote it. Nothing is contracted
//!   or summed here: that works on finished packs, after the gate let them pass;
//! - `control`: the graphs of the control sample in [`CONTROL_SPAN`] chunks of a class, each computed again in a process
//!   of its own and compared with its record in the main pack. It runs after those main units. A different value stops
//!   the drive.
//!
//! A failure whose stage is [`HOST_STAGE`] is not the unit's (no space, an unreadable input, an engine that starts
//! nothing): the driver tries it again later. One whose stage is [`STOP_STAGE`] ends the drive by name. One whose stage is
//! [`CLASS_STAGE`] stops its class ([`class_stop_path`]).

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::process::Command;

use eyre::{Result, WrapErr, eyre};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use super::container::{GraphState, Pack, PackParts, PackedGraph, Span, read_index, write_proven};
use super::second::Held;
use super::second_value::{self, Told, journal_fault};
use super::session::{Engine, Event, Job, Limits, Outcome, Run, Seal, Session, Staged, Used, Why};
use super::source::{ChunkGraph, ClassEntry, ExternalSpace, Index, Keys, graphs_digest};
use super::supplement::unstated;
use super::take::{Attempts, Kit, Repeat, Taken};
use crate::backend::{
    CLASS_STAGE, Computed, DeltaStore, FilesFault, HOST_STAGE, NamedFile, ROWS_IN_PACK, STOP_STAGE, UnitEvaluator, UnitFailure,
    UnitOutcome, UnitSpec,
};
use crate::fsutil::{sha256_hex, sha256_parts, utc_stamp};

/// Chunks of a class whose control graphs make one control unit.
pub const CONTROL_SPAN: usize = 32;
/// The environment variable by which a worker knows the drive it belongs to (the start checks are kept per drive).
pub const DRIVE_ENV: &str = "GAMMALOOP_RENORM_DRIVE";

/// The run input that holds the index.
pub const INDEX_INPUT: &str = "packed_index";
/// The check that fails where a graph of a unit has no result.
pub const EVERY_GRAPH: &str = "every_graph_of_the_chunk_ok";
/// The check that fails where a graph of a control unit is not compared.
pub const EVERY_COMPARISON: &str = "every_control_graph_compared";
/// The check that fails where a further sealed run of a graph is not equal to its result (only where attempts were made
/// elsewhere, [`super::take`]).
pub const EVERY_REPEAT: &str = "every_repeated_run_equal";
/// The key of a unit's record that holds its [`ForClosing`].
pub const FOR_CLOSING: &str = "for_closing";

/// The key of a pack's identity with the digest of its graphs' DOT files, in their order.
pub const DOTS: &str = "dots_sha256";
/// The key of a pack's identity with the sha256 of the program that compared records for it: there in every pack that
/// holds a comparison, a control unit's or one of repeated runs ([`super::take`]).
pub const COMPARE_TOOL: &str = "compare_tool_sha256";
/// The key of a pack's identity with the whole environment of its engine processes, a JSON map of names to values
/// ([`Route::environment`]): in every pack whose values were computed here. A pack read from the archives of a cluster has
/// none; its environment is that of the kit it names ([`Kit::env`]), which is the run's ([`Route::check_kit`]).
pub const ENVIRONMENT: &str = "engine_environment";
/// The variable with the engine's licence. Beside [`ENVIRONMENT`] an engine gets this one from its worker, and a home and a
/// folder for temporary files of its own; no pack and no log has its value.
const LICENCE: &str = "SYMBOLICA_LICENSE";
/// The key of a member `usage` with the number of lines of the session that were rejected for their checksum.
const REJECTED_LINES: &str = "rejected_lines";

/// The receipts an engine may write beside a run's records file.
pub const RECEIPTS_FILE: &str = "writer_receipts.jsonl";

/// The kind of a unit.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum Kind {
    Main,
    Control,
}

/// A graph of a control unit: its chunk and its place in it.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Reference {
    pub unit: usize,
    pub place: usize,
}

/// What a packed unit carries to its worker.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct PackedPayload {
    pub kind: Kind,
    pub class: String,
    /// The chunk of a main unit; the number of a control unit in its class.
    pub chunk: usize,
    pub order: u32,
    pub ghost_number: u64,
    pub external_space: ExternalSpace,
    pub stage: String,
    pub graphs: usize,
    /// Graphs one engine process gets at most (1: a process per graph; a control unit has 1).
    pub graphs_per_process: usize,
    /// Of a main unit: the index's digest of its graph list.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub graphs_sha256: String,
    /// Of a control unit: its graphs.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub references: Vec<Reference>,
}

impl PackedPayload {
    pub fn of(unit: &UnitSpec) -> Result<PackedPayload> {
        serde_json::from_value(unit.payload.clone()).wrap_err("the unit's payload")
    }

    /// The name of the unit's files.
    pub fn stem(&self) -> String {
        match self.kind {
            Kind::Main => format!("c{}", self.chunk),
            Kind::Control => format!("control{}", self.chunk),
        }
    }

    /// The unit's pack, relative to the run directory.
    pub fn pack_path(&self) -> String {
        format!("packs/{}/{}.pack.zst", self.class, self.stem())
    }
}

/// The id of a unit.
pub fn unit_id(class: &str, kind: Kind, chunk: usize) -> String {
    match kind {
        Kind::Main => format!("{class}#{chunk}"),
        Kind::Control => format!("{class}#control{chunk}"),
    }
}

/// What the back-end says of a class when it plans.
#[derive(Debug, Clone, PartialEq)]
pub struct ClassPlan {
    /// The stage: the units of one stage wait for the check of the engine's settings on its first unit.
    pub stage: String,
    pub stratum: String,
    /// The rank of the class in the schedule (sorted as text).
    pub rank: String,
    pub seconds_per_graph: f64,
    /// Graphs one engine process gets at most: chosen class by class, by measured cost.
    pub graphs_per_process: usize,
}

/// The run input that restricts a run to a part of the units: a file with one id of a main unit in each line.
pub const PART_INPUT: &str = "units";

/// The units a run is restricted to ([`PART_INPUT`]), in the order in which they are started; none: it computes all of its
/// classes.
///
/// # Errors
///
/// No unit, or one twice.
pub fn part_of(inputs: &BTreeMap<String, PathBuf>) -> Result<Option<Vec<String>>> {
    let Some(path) = inputs.get(PART_INPUT) else { return Ok(None) };
    let text = std::fs::read_to_string(path).wrap_err_with(|| format!("reading {}", path.display()))?;
    let units: Vec<String> = text.lines().map(str::to_owned).collect();
    let different = units.iter().collect::<BTreeSet<_>>().len();
    if units.is_empty() || different != units.len() {
        return Err(eyre!("REFUSED [Part] {}: {} lines, {different} units", path.display(), units.len()));
    }
    Ok(Some(units))
}

/// The run input with the graphs that are computed once more here, alone, and compared with the main pack beside the
/// control sample: a file with one id in each line, or none. The gate asks for them ([`ForClosing::again`]), and
/// `packed attempts --again` finds them.
pub const AGAIN_INPUT: &str = "compute_again";

/// The graphs of [`AGAIN_INPUT`].
///
/// # Errors
///
/// One twice; an empty file is a list without a graph.
pub fn again_of(inputs: &BTreeMap<String, PathBuf>) -> Result<BTreeSet<String>> {
    let Some(path) = inputs.get(AGAIN_INPUT) else { return Ok(BTreeSet::new()) };
    let text = std::fs::read_to_string(path).wrap_err_with(|| format!("reading {}", path.display()))?;
    let ids: BTreeSet<String> = text.lines().map(str::to_owned).collect();
    if ids.len() != text.lines().count() {
        return Err(eyre!("REFUSED [ComputeAgain] {}: a graph twice", path.display()));
    }
    Ok(ids)
}

/// The classes of a part's units.
pub fn classes_of(part: &[String]) -> BTreeSet<String> {
    part.iter().filter_map(|u| u.split_once('#')).map(|(c, _)| c.to_owned()).collect()
}

/// The units of the classes in `plans`: every chunk of the index as a main unit, and the control units, which compute the
/// control sample and the graphs `again`. With `part`: the main units named there, in that order, and no other unit (a
/// control unit needs the packs of its class; it runs where they all are).
///
/// # Errors
///
/// A unit of `part` that is no main unit of these classes; a graph of `again` that is not in the index, or of no class
/// that runs.
pub fn plan_units(
    index: &Index,
    plans: &BTreeMap<String, ClassPlan>,
    order: u32,
    inputs: &[String],
    part: Option<&[String]>,
    again: &BTreeSet<String>,
) -> Result<Vec<UnitSpec>> {
    let again = index.places(again)?;
    if let Some(class) = again.keys().find(|c| part.is_some() || !plans.contains_key(*c)) {
        return Err(eyre!("REFUSED [ComputeAgain] {class} has no control units in this run"));
    }
    let mut out = Vec::new();
    let mut left: BTreeMap<&String, usize> = part.into_iter().flatten().enumerate().map(|(at, u)| (u, at)).collect();
    for (class, plan) in plans {
        let entry = index.classes.get(class).ok_or_else(|| eyre!("REFUSED [PackedIndex] class {class} is not in the index"))?;
        let units = &index.units[class];
        if plan.graphs_per_process == 0 {
            return Err(eyre!("class {class}: graphs_per_process must be at least 1"));
        }
        let mut push = |payload: PackedPayload, rank: String, after: Vec<String>| -> Result<()> {
            let control = payload.kind == Kind::Control;
            out.push(UnitSpec {
                id: unit_id(class, payload.kind, payload.chunk),
                class: class.clone(),
                stratum: if control { format!("{}-control", plan.stratum) } else { plan.stratum.clone() },
                loops: order,
                sort_key: format!("{class}#{:?}{:06}", payload.kind, payload.chunk),
                predicted_s: payload.graphs as f64 * plan.seconds_per_graph,
                predicted_rss_mb: 1.0,
                sample: false,
                last: false,
                inputs: inputs.to_vec(),
                payload: serde_json::to_value(&payload)?,
                // the memory is the admission's: its reservation until the stratum is measured
                assumed: false,
                alone: true,
                rss_ceiling_mb: None,
                schedule: Some(rank),
                after,
                start_check: Some(plan.stage.clone()),
            });
            Ok(())
        };
        let payload = |kind, chunk, graphs| PackedPayload {
            kind,
            class: class.clone(),
            chunk,
            order,
            ghost_number: entry.ghost_number,
            external_space: entry.external_space,
            stage: plan.stage.clone(),
            graphs,
            graphs_per_process: if kind == Kind::Control { 1 } else { plan.graphs_per_process },
            graphs_sha256: String::new(),
            references: Vec::new(),
        };
        for u in units {
            let rank = match (part, left.remove(&unit_id(class, Kind::Main, u.unit))) {
                (None, _) => format!("{}|{:06}", plan.rank, u.unit),
                (Some(_), Some(at)) => format!("{at:06}"),
                (Some(_), None) => continue,
            };
            let p = PackedPayload { graphs_sha256: u.graphs_sha256.clone(), ..payload(Kind::Main, u.unit, u.graphs) };
            push(p, rank, Vec::new())?;
        }
        let mut n = 0;
        for span in units.chunks(CONTROL_SPAN).filter(|_| part.is_none()) {
            let of = |u: &super::source::UnitEntry| {
                let more = again.get(class).and_then(|units| units.get(&u.unit)).into_iter().flatten();
                let places: BTreeSet<usize> = u.control.iter().chain(more).copied().collect();
                places.into_iter().map(|place| Reference { unit: u.unit, place }).collect::<Vec<_>>()
            };
            let references: Vec<Reference> = span.iter().flat_map(of).collect();
            let Some(last) = references.last() else { continue };
            let rank = format!("{}|{:06}~control", plan.rank, last.unit);
            let mut after: Vec<String> = references.iter().map(|r| unit_id(class, Kind::Main, r.unit)).collect();
            after.dedup();
            let p = PackedPayload { references: references.clone(), ..payload(Kind::Control, n, references.len()) };
            push(p, rank, after)?;
            n += 1;
        }
    }
    if !left.is_empty() {
        let first: Vec<&&String> = left.keys().take(5).collect();
        return Err(eyre!("REFUSED [Part] {} units are no chunks of the classes that run: {first:?}", left.len()));
    }
    Ok(out)
}

/// The comparison of a control graph's record with the one of the main pack.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(tag = "result", rename_all = "snake_case")]
pub enum Compared {
    /// Equal bytes (without the number of a clock).
    Equal,
    /// Equal status, degrees, flags, counts and final keys; the values of the elements equal by exact reduction.
    EqualByValue { detail: String },
    /// No other value, but a degree, a flag, a count or the text of a final key that is another one. Between two runs of
    /// one build that is not equal: the graph is named with the field and its class held.
    OtherAccount { detail: String },
    Different { detail: String },
    /// No difference found, but something could not be compared: neither equal nor different.
    Undecided { detail: String },
    /// The main pack has no record of the graph.
    NoReference { state: GraphState },
}

impl Compared {
    #[must_use]
    pub fn is_equal(&self) -> bool {
        matches!(self, Compared::Equal | Compared::EqualByValue { .. })
    }

    /// The name of the result and what it says.
    #[must_use]
    pub fn told(&self) -> String {
        match self {
            Compared::Equal => "equal".into(),
            Compared::EqualByValue { detail } => format!("equal by value ({detail})"),
            Compared::OtherAccount { detail } => format!("no other value, another account ({detail})"),
            Compared::Different { detail } => format!("different ({detail})"),
            Compared::Undecided { detail } => format!("undecided ({detail})"),
            Compared::NoReference { state } => format!("nothing to compare with: {state:?}"),
        }
    }
}

/// The comparison of a control graph as the gate makes it itself, from the records in the two packs
/// ([`UnitEvaluator::compare_again`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Again {
    /// The chunk of the main pack and its sha256.
    pub with: (usize, String),
    pub control_pack_sha256: String,
    pub compared: Compared,
}

/// A control graph with a value on both sides: the two sealed runs' records files, each with its journal beside it.
#[derive(Debug, Clone, PartialEq)]
pub struct Pair {
    pub id: String,
    /// The run of the main pack, unpacked.
    pub reference: PathBuf,
    /// The control's own run.
    pub own: PathBuf,
}

/// The sealed run of a graph of the control sample, as the pack that holds it tells it.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct ControlRun {
    /// sha256 of the run's journal. Its lines carry their times: two runs of a graph have two.
    pub journal_sha256: String,
    /// The node its process ran on, and when that began.
    pub host: String,
    pub utc: String,
    /// Of a control unit: the chunk and the sha256 of the main pack whose run it was compared with.
    pub compared_with: Option<(usize, String)>,
    /// Its seconds and memory, with the limits the unit's processes had.
    pub used: String,
}

/// A run of a graph that left no value.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct FailedRun {
    /// Why it has no sealed record; `None`: it has one, and that says no value.
    pub why: Option<Why>,
    pub detail: String,
}

impl FailedRun {
    /// The run in words.
    #[must_use]
    pub fn told(&self) -> String {
        let why = self.why.and_then(|w| serde_json::to_value(w).ok()).and_then(|w| w.as_str().map(str::to_owned));
        format!("{}: {}", why.unwrap_or_else(|| "a sealed record without a value".into()), self.detail)
    }
}

/// What the closing of a class ([`super::closing`]) asks of a unit.
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct ForClosing {
    /// Of a main unit: its runs were made elsewhere and taken over ([`super::take`]).
    pub taken_over: bool,
    /// Of a main unit: the graphs without a value. Of a control unit: those that were not compared.
    pub open: BTreeMap<String, GraphState>,
    /// Of a main unit: every run of those graphs ([`super::supplement`]).
    pub failed: BTreeMap<String, Vec<FailedRun>>,
    /// The graphs with a value in whose record a part is flagged, with the sha256 of the record: each needs a proof.
    pub flagged: BTreeMap<String, String>,
    /// The graphs with a value in whose record there are retained groups: each needs the second decider's zero for every
    /// group ([`super::second`]).
    pub held: BTreeMap<String, Held>,
    /// Of a main unit: how many of its graphs with a value have a clean record ([`super::flags::Flags::clean`]).
    pub clean: usize,
    /// Of a main unit: the runs of its graphs that are in the control sample or named by [`AGAIN_INPUT`] and have a value.
    /// Of a control unit: the runs that were compared and found equal.
    pub control: BTreeMap<String, ControlRun>,
    /// Of a main unit: its graphs that need a second value, with the reason and whether they have a first one or not
    /// ([`super::second_value`]).
    pub again: BTreeMap<String, String>,
    /// The graphs of which a comparison found neither equal runs nor different values, with what it found: those of the
    /// control sample in a control unit, those with repeated runs in a main unit. A graph without a value in the main
    /// pack is not one of them: it is open there.
    pub not_equal: BTreeMap<String, String>,
    /// Of a main unit: the digest of its graphs and their DOT files ([`DOTS`]) and what their ids say of the control
    /// sample.
    pub dots_sha256: String,
    pub keys: Keys,
}

impl ForClosing {
    /// The graphs that pass only with a proof from outside, with the sha256 of their records.
    #[must_use]
    pub fn to_prove(&self) -> BTreeMap<&String, &String> {
        self.flagged.iter().chain(self.held.iter().map(|(g, h)| (g, &h.record_sha256))).collect()
    }
}

/// The route's verdict on a unit's pack.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Judged {
    pub checks: BTreeMap<String, bool>,
    /// Fields for the unit's record.
    pub record: serde_json::Map<String, Value>,
    /// [`ForClosing::flagged`]. They have a value and fail no check here: the closing asks for their proofs.
    pub flagged: BTreeMap<String, String>,
    /// [`ForClosing::held`], in the same way.
    pub held: BTreeMap<String, Held>,
    /// [`ForClosing::clean`].
    pub clean: usize,
}

/// The engine and the meaning of its records.
pub trait Route {
    /// The names of everything that computes the unit's values: binaries, model, settings, options, external space.
    fn identity(&self, p: &PackedPayload) -> Result<BTreeMap<String, String>>;
    /// Every variable of the environment of an engine process and its value, but for the engine's licence and its folders.
    fn environment(&self) -> Result<BTreeMap<String, String>>;
    /// The command of one engine process ([`Engine::command`]). What it says of the environment does not count.
    fn command(&self, p: &PackedPayload, job: &Job) -> Result<Command>;
    /// The state of a run's folder ([`Engine::seal`]).
    fn seal(&self, run: &Run) -> Result<Seal>;
    /// Refuses a sealed graph that has no place in this run, from its DOT file: asked for every graph before anything is
    /// computed with it and again when its pack is judged.
    fn check_graph(&self, p: &PackedPayload, graph: &ChunkGraph) -> Result<()>;
    /// The settings a record of the unit must state.
    fn planned_settings(&self, p: &PackedPayload) -> Result<BTreeMap<String, String>>;
    /// The same settings as a sealed run with a value states them, in its record or its journal.
    fn used_settings(&self, record: &[u8], journal: &[u8]) -> Result<BTreeMap<String, String>>;
    /// Why a sealed record, whatever its state, stops its class at once (`None`: it does not).
    fn stops_class(&self, record: &[u8]) -> Result<Option<String>>;
    /// Compares the control graphs of a unit with their references, in order; `work` is an empty folder. Beside the
    /// results the largest memory of a tool, MB.
    fn compare(&self, pairs: &[Pair], work: &Path) -> Result<(Vec<Compared>, f64)>;
    /// Whether two records of a graph with a value are the same but for the number of a clock: read here, by no program.
    fn same_record(&self, a: &[u8], b: &[u8]) -> Result<bool>;
    /// The sha256 of the program behind [`Route::compare`].
    fn compare_tool(&self) -> &str;
    /// Refuses a kit that computes with anything else than this run: engine, model, settings, options, environment.
    fn check_kit(&self, kit: &Kit) -> Result<()>;
    /// The checks on a unit's pack, from the pack and the index alone: every record is sealed by its journal and was made
    /// by the run's engine with the planned settings.
    fn judge(&self, index: &Index, p: &PackedPayload, pack: &Pack) -> Result<Judged>;
}

/// The lines of the engine's command file: settings, model, then per run its import and its own `renormalize`. A
/// four-dimensional external space is named; the other is the engine's default and is not, so its records name none.
pub fn command_file(settings: &Path, model: &Path, options: &[String], space: ExternalSpace, runs: &[Run]) -> Result<String> {
    let q = |p: &Path| -> Result<String> {
        let s = p.to_str().ok_or_else(|| eyre!("{}: not UTF-8", p.display()))?;
        if s.chars().any(|c| c.is_whitespace() || c == '"' || c == '\'' || c == '\\') {
            return Err(eyre!("{s}: a path with white space or a quote cannot stand in the engine's command file"));
        }
        Ok(s.to_owned())
    };
    let mut lines = vec![format!("set global file {}", q(settings)?), format!("import model {}", q(model)?)];
    let space = match space {
        ExternalSpace::DDimensional => String::new(),
        s @ ExternalSpace::FourDimensional => format!(" --external-space {}", s.option()),
    };
    let options = options.join(" ");
    for r in runs {
        let name = format!("g{:03}", r.graph);
        lines.push(format!("import graphs {} -p {name} -i {name}", q(&r.dot)?));
        lines.push(format!(
            "renormalize -p {name} -i {name} --records {} {options}{space} --wall-limit {}",
            q(&r.records())?,
            r.wall_s
        ));
    }
    lines.push("quit".to_owned());
    let body: String = lines.iter().map(|l| format!("  \"{l}\",\n")).collect();
    Ok(format!("commands = [\n{body}]\n"))
}

/// The start check of a stage in this drive: `RUN/start_checks/<drive>/<stage>.json`, written by the first unit that
/// seals a record with a value; the driver holds the stage's other units until it is there.
pub fn start_check_path(run_dir: &Path, drive: &str, stage: &str) -> PathBuf {
    run_dir.join("start_checks").join(crate::config::safe_name(drive)).join(format!("{}.json", crate::config::safe_name(stage)))
}

/// What a drive tells its workers when it ends early (a stop flag).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Drain {
    pub reason: String,
    /// What a graph in flight still gets, s.
    pub drain_s: f64,
}

/// Where a drive leaves its [`Drain`].
pub fn drain_path(run_dir: &Path, drive: &str) -> PathBuf {
    run_dir.join("drain").join(crate::config::safe_name(drive))
}

/// The stop of a class: `RUN/class_stops/<class>.json`, written by the first worker that finds a record for which
/// [`Route::stops_class`] gives a reason. While it is there no unit of the class is started, and those that run end at
/// their next look. The units left are marked `quarantine` with the reason; whoever settles the cause without another
/// engine moves this file and those marks away.
pub fn class_stop_path(run_dir: &Path, class: &str) -> PathBuf {
    run_dir.join("class_stops").join(format!("{class}.json"))
}

/// The class stops of a run and those of a folder in common with other runs, each brought to where it is missing.
///
/// # Errors
///
/// The folder in common cannot be read or written; the run then does not know which classes are stopped.
pub fn share_class_stops(own: &Path, shared: &Path) -> Result<()> {
    let names = |dir: &Path| -> std::io::Result<BTreeSet<std::ffi::OsString>> {
        std::fs::read_dir(dir)?.map(|e| e.map(|e| e.file_name())).filter(|n| n.as_ref().map_or(true, |n| n.as_encoded_bytes().ends_with(b".json"))).collect()
    };
    let there = names(shared)?;
    let here = if own.exists() { names(own)? } else { BTreeSet::new() };
    for (from, to, name) in there.difference(&here).map(|n| (shared, own, n)).chain(here.difference(&there).map(|n| (own, shared, n))) {
        let _: Value = crate::fsutil::read_json(&from.join(name))?;
        crate::fsutil::write_atomic(&to.join(name), &std::fs::read(from.join(name))?)?;
    }
    Ok(())
}

/// Stops the class (the first reason stays) and gives the error the unit ends with.
fn stop_class(run_dir: &Path, class: &str, unit: &str, graph: &str, why: &str) -> Result<eyre::Report> {
    let doc = json!({"class": class, "unit": unit, "graph": graph, "why": why, "host": crate::fsutil::node_name(), "utc": utc_stamp()});
    crate::fsutil::create_exclusive(&class_stop_path(run_dir, class), (serde_json::to_string_pretty(&doc)? + "\n").as_bytes())?;
    Ok(eyre!("{CLASS_STAGE}: ClassStopped: graph {graph}: {why}"))
}

struct UnitEngine<'a, R: Route> {
    route: &'a R,
    environment: BTreeMap<String, String>,
    payload: &'a PackedPayload,
    planned: BTreeMap<String, String>,
    run_dir: &'a Path,
    unit: &'a str,
    drive: Option<String>,
}

impl<R: Route> Engine for UnitEngine<'_, R> {
    fn command(&self, job: &Job) -> Result<Command> {
        let unknown = unstated(&self.environment);
        if !unknown.is_empty() {
            return Err(eyre!("{STOP_STAGE}: SwitchNotStated: the worker was given {unknown:?}, which no pack would name"));
        }
        let home = job.dir.join("home");
        std::fs::create_dir_all(&home)?;
        let mut c = self.route.command(self.payload, job)?;
        c.env_clear().envs(&self.environment).env("HOME", &home).env("TMPDIR", &home);
        if let Some(licence) = std::env::var_os(LICENCE) {
            c.env(LICENCE, licence);
        }
        Ok(c)
    }

    fn doubt(&self, run: &Run) -> Result<Option<String>> {
        Ok(journal_fault(&run.id, &std::fs::read(run.records())?, &std::fs::read(run.journal())?))
    }

    fn seal(&self, run: &Run) -> Result<Seal> {
        self.route.seal(run)
    }

    fn sealed(&mut self, run: &Run, state: GraphState, fresh: bool) -> Result<()> {
        if let Some(why) = self.route.stops_class(&std::fs::read(run.records())?)? {
            return Err(stop_class(self.run_dir, &self.payload.class, self.unit, &run.id, &why)?);
        }
        if state != GraphState::Ok {
            return Ok(());
        }
        let used = self.route.used_settings(&std::fs::read(run.records())?, &std::fs::read(run.journal())?)?;
        let equal = used == self.planned;
        if fresh && let Some(drive) = self.drive.take() {
            let doc = json!({"unit": self.unit, "graph": run.id, "stage": self.payload.stage, "planned": self.planned,
                "used": used, "equal": equal, "utc": utc_stamp()});
            crate::fsutil::write_json_atomic(&start_check_path(self.run_dir, &drive, &self.payload.stage), &doc)?;
        }
        if !equal {
            let differ: Vec<String> = self
                .planned
                .keys()
                .chain(used.keys())
                .filter(|k| self.planned.get(*k) != used.get(*k))
                .map(|k| format!("{k}: planned {:?}, used {:?}", self.planned.get(k), used.get(k)))
                .collect();
            return Err(eyre!("{STOP_STAGE}: WrongSetting: graph {}: {}", run.id, differ.join("; ")));
        }
        Ok(())
    }
}

/// A failure at `stage`, or at [`STOP_STAGE`], [`CLASS_STAGE`] or [`HOST_STAGE`] when the error says so: a cause that
/// begins with the stage's name, or an error of the operating system anywhere below it.
pub fn failure_of(stage: &str, e: &eyre::Report) -> UnitFailure {
    let named = |s: &str| e.chain().any(|c| c.to_string().starts_with(&format!("{s}: ")));
    let stage = if named(STOP_STAGE) {
        STOP_STAGE
    } else if named(CLASS_STAGE) {
        CLASS_STAGE
    } else if named(HOST_STAGE) || e.chain().any(|c| c.downcast_ref::<std::io::Error>().is_some()) {
        HOST_STAGE
    } else {
        stage
    };
    UnitFailure::new(stage, format!("{e:#}"))
}

/// The worker side of a packed run over the route `R`.
pub struct PackedEvaluator<R: Route> {
    pub run_dir: PathBuf,
    pub index: Index,
    pub route: R,
    pub limits: Limits,
    /// Set: the main units come from these attempts, made elsewhere. The control units are always computed here.
    attempts: Option<Attempts>,
    /// The graphs of [`AGAIN_INPUT`].
    again: BTreeSet<String>,
    /// The largest memory of a child of the unit evaluated last, MB.
    pub children_peak_mb: f64,
}

impl<R: Route> PackedEvaluator<R> {
    pub fn new(run_dir: &Path, index: Index, route: R, limits: Limits) -> Result<Self> {
        let positive = |v: f64| v.is_finite() && v > 0.0;
        if !positive(limits.wall_s) || !positive(limits.rss_guard_mb) {
            return Err(eyre!("a packed run needs [limits] engine_wall_limit_s and engine_rss_guard_mb above 0 ({limits:?})"));
        }
        Ok(PackedEvaluator { run_dir: run_dir.to_path_buf(), index, route, limits, attempts: None, again: BTreeSet::new(), children_peak_mb: 0.0 })
    }

    /// Takes the main units from the attempts the run input [`super::take::ATTEMPTS_INPUT`] names, if there is one, and
    /// the graphs of [`AGAIN_INPUT`] into the control units.
    ///
    /// # Errors
    ///
    /// A kit that is not of this run.
    pub fn with_attempts(mut self, inputs: &BTreeMap<String, PathBuf>) -> Result<Self> {
        self.again = again_of(inputs)?;
        if let Some(path) = inputs.get(super::take::ATTEMPTS_INPUT) {
            let attempts = Attempts::open(path, &self.index)?;
            self.route.check_kit(&attempts.kit)?;
            self.attempts = Some(attempts);
        }
        Ok(self)
    }

    /// The graphs of a unit: its chunk, or the control graphs out of theirs, each one the route computes.
    fn graphs(&self, p: &PackedPayload) -> Result<Vec<ChunkGraph>> {
        let graphs = self.sealed_graphs(p)?;
        graphs.iter().try_for_each(|g| self.route.check_graph(p, g))?;
        Ok(graphs)
    }

    fn sealed_graphs(&self, p: &PackedPayload) -> Result<Vec<ChunkGraph>> {
        match p.kind {
            Kind::Main => {
                let (_, u) = self.index.unit(&p.class, p.chunk)?;
                if u.graphs_sha256 != p.graphs_sha256 || u.graphs != p.graphs {
                    return Err(eyre!("REFUSED [GraphsNotTheUnit] the plan's unit is not the index's"));
                }
                self.index.graphs(&p.class, p.chunk)
            }
            Kind::Control => {
                let mut out = Vec::with_capacity(p.references.len());
                let mut chunk: Option<(usize, Vec<ChunkGraph>)> = None;
                for r in &p.references {
                    if chunk.as_ref().is_none_or(|(k, _)| *k != r.unit) {
                        chunk = Some((r.unit, self.index.graphs(&p.class, r.unit)?));
                    }
                    let (_, graphs) = chunk.as_ref().expect("read");
                    out.push(graphs.get(r.place).cloned().ok_or_else(|| eyre!("no graph at {r:?}"))?);
                }
                Ok(out)
            }
        }
    }

    fn check_space(&self, p: &PackedPayload) -> Result<&ClassEntry> {
        let (c, _) = self.index.unit(&p.class, 0)?;
        if c.external_space != p.external_space || c.ghost_number != p.ghost_number {
            return Err(eyre!(
                "REFUSED [ExternalSpaceMismatch] class {}: the plan says ghost number {} and {}, the index {} and {}",
                p.class,
                p.ghost_number,
                p.external_space.name(),
                c.ghost_number,
                c.external_space.name()
            ));
        }
        Ok(c)
    }

    /// The archives the unit's values come from; `None`: they are computed here, as those of every control unit are.
    fn from_archives(&self, p: &PackedPayload) -> Option<&Attempts> {
        self.attempts.as_ref().filter(|_| p.kind == Kind::Main)
    }

    /// The unit's identity: the route's, the unit, the generator's seal and chunk table its graphs come from (the same
    /// in a run over a cut), the digests of its graph list and of the very DOT files, and the environment of the engine
    /// where it is computed here.
    fn identity(&self, p: &PackedPayload, graphs: &[ChunkGraph]) -> Result<BTreeMap<String, String>> {
        let mut identity = self.route.identity(p)?;
        let environment = if self.from_archives(p).is_none() { Some(json!(self.route.environment()?).to_string()) } else { None };
        let [seal, chunk_table] = self.index.origin();
        for (k, v) in [
            ("origin_seal_sha256", seal),
            ("origin_chunk_table_sha256", chunk_table),
            ("external_space", p.external_space.name().to_owned()),
            ("order", p.order.to_string()),
            ("graphs_per_process", p.graphs_per_process.to_string()),
            ("graphs_sha256", graphs_digest(graphs.iter().map(|g| (g.id.as_str(), g.content_sha256.as_str())))),
            (DOTS, {
                let dots: Vec<String> = graphs.iter().map(|g| sha256_hex(&g.dot)).collect();
                graphs_digest(graphs.iter().zip(&dots).map(|(g, d)| (g.id.as_str(), d.as_str())))
            }),
        ]
        .into_iter()
        .chain((p.kind == Kind::Control).then(|| (COMPARE_TOOL, self.route.compare_tool().to_owned())))
        .chain(environment.map(|all| (ENVIRONMENT, all)))
        {
            if identity.insert(k.to_owned(), v).is_some() {
                return Err(eyre!("the route's identity names {k} itself"));
            }
        }
        Ok(identity)
    }

    /// Computes the unit's pack, or takes over the one that is there. Returns its path relative to the run and the pack
    /// as read from disk.
    fn pack(&mut self, unit: &UnitSpec, stage: &mut &'static str) -> Result<(String, Pack)> {
        *stage = "payload";
        let p = PackedPayload::of(unit)?;
        self.check_space(&p)?;
        *stage = "graphs";
        let graphs = self.graphs(&p)?;
        let identity = self.identity(&p, &graphs)?;
        let rel = p.pack_path();
        let path = self.run_dir.join(&rel);
        let parts: Vec<String> = identity.iter().map(|(k, v)| format!("{k}={v}")).collect();
        let work = self.run_dir.join("work").join(&p.class).join(format!("{}-{}", p.stem(), &sha256_parts(&parts)[..12]));
        *stage = "pack";
        if path.exists() {
            let why = match Pack::read(&path) {
                Ok(pack) => match self.is_of(&pack, unit, &p, &identity, &graphs).and_then(|()| self.evidence_in(&p, &pack)) {
                    Ok(()) => {
                        // of a worker that died between the pack and the end of its work folder
                        if work.exists() {
                            std::fs::remove_dir_all(&work).wrap_err_with(|| format!("removing {}", work.display()))?;
                        }
                        eprintln!("packed: unit {}: its pack is there and is taken over", unit.id);
                        return Ok((rel, pack));
                    }
                    Err(e) => format!("{e:#}"),
                },
                // a pack that could not be read is not a damaged one: it stays where it is
                Err(e) if e.downcast_ref::<std::io::Error>().is_some() => return Err(e.wrap_err("host: the unit's pack is there")),
                Err(e) => format!("{e:#}"),
            };
            let aside = path.with_extension(format!("aside.{}", utc_stamp().replace(':', "")));
            std::fs::rename(&path, &aside)?;
            eprintln!("packed: unit {}: a pack that is not this unit's set aside as {}: {why}", unit.id, aside.display());
        }
        // a control graph without a value in its main pack is not computed: there is nothing to compare with
        let mut without: BTreeMap<usize, GraphState> = BTreeMap::new();
        if p.kind == Kind::Control {
            for (at, (r, g)) in p.references.iter().zip(&graphs).enumerate() {
                let main = PackedPayload { kind: Kind::Main, chunk: r.unit, ..p.clone() }.pack_path();
                let path = self.run_dir.join(&main);
                // its unit was given up: that is a failure of this unit too, and none of the host
                if !path.exists() {
                    return Err(eyre!("REFUSED [NoMainPack] no pack to compare with: {main} is not there"));
                }
                let index = read_index(&path).wrap_err("no pack to compare with")?;
                let state = index.graphs.get(r.place).filter(|m| m.id == g.id).map(|m| m.state);
                let state = state.ok_or_else(|| eyre!("graph {} is not at place {} of {main}", g.id, r.place))?;
                if state != GraphState::Ok {
                    without.insert(at, state);
                }
            }
        }
        *stage = "work";
        let dots = work.join("dots");
        std::fs::create_dir_all(&dots)?;
        let computed = graphs.iter().enumerate().filter(|(at, _)| !without.contains_key(at)).map(|(_, g)| g);
        let list: Vec<Staged> =
            computed.clone().map(|g| Staged { id: g.id.clone(), dot: dots.join(format!("{}.dot", g.id)), sha256: sha256_hex(&g.dot) }).collect();
        // an earlier worker had staged every graph before its session began: what it computed with a file that is another
        // now is not looked at, whatever its seals say; and what stood in a rejected line of its log nobody knows
        let session = work.join("session");
        if session.exists() {
            let rejected = crate::fsutil::read_checked_lines(&session.join("session.jsonl"))?.1;
            let whole = if rejected == 0 { Ok(()) } else { Err(eyre!("[SessionNotWhole] {rejected} of its lines are rejected")) };
            if let Err(e) = list.iter().try_for_each(Staged::check).and(whole) {
                eprintln!("packed: unit {}: the session of an earlier worker is begun anew: {e:#}", unit.id);
                std::fs::remove_dir_all(&session)?;
            }
        }
        for (s, g) in list.iter().zip(computed) {
            if s.check().is_err() {
                std::fs::write(&s.dot, &g.dot)?;
            }
        }
        *stage = "engine";
        let class_stop = class_stop_path(&self.run_dir, &p.class);
        let stopped = || eyre!("{CLASS_STAGE}: ClassStopped: {}", class_stop.display());
        if class_stop.exists() {
            return Err(stopped());
        }
        let drive = std::env::var(DRIVE_ENV).ok();
        let told = drive.as_ref().map(|d| drain_path(&self.run_dir, d));
        let drain = || {
            if class_stop.exists() {
                return Some(0.0);
            }
            let path = told.as_ref().filter(|p| p.exists())?;
            // a notice that cannot be read is a notice: the graph in flight gets nothing
            Some(crate::fsutil::read_json::<Drain>(path).map_or(0.0, |d| d.drain_s))
        };
        let session = Session {
            drain: &drain,
            dir: session,
            graphs: &list,
            limits: self.limits,
            graphs_per_process: p.graphs_per_process,
            clean: p.kind == Kind::Control,
        };
        let mut taken: Option<(Vec<Event>, Vec<Value>, Value)> = None;
        let mut ended = {
            let mut engine = UnitEngine {
                route: &self.route,
                environment: self.route.environment()?,
                payload: &p,
                planned: self.route.planned_settings(&p)?,
                run_dir: &self.run_dir,
                unit: &unit.id,
                drive,
            };
            match self.from_archives(&p) {
                Some(a) => {
                    let t = a.take(&p, &graphs, &mut engine, &session.dir)?;
                    let repeats = self.repeats(&graphs, &t, &work.join("repeats"))?;
                    taken = Some((t.events, repeats, t.source));
                    t.ended
                }
                // cut because another unit stopped the class: not the host's failure, and the first reason stands there
                None => session.run(&mut engine).map_err(|e| if class_stop.exists() { e.wrap_err(stopped()) } else { e })?,
            }
        };
        // the processes of an archive held their memory on another host: this one's admission does not count it
        if taken.is_none() {
            self.children_peak_mb = self.children_peak_mb.max(ended.used.peak_rss_mb);
        }
        for (at, state) in &without {
            let detail = "not computed: no value in the main pack".to_owned();
            let o = Outcome { state: *state, detail, attempts: 0, pass: 0, process: 0, place: 0, seconds: 0.0, peak_rss_mb: 0.0, run: None };
            ended.outcomes.insert(*at, o);
        }
        let ids: Vec<String> = graphs.iter().map(|g| g.id.clone()).collect();
        let mut control = Vec::new();
        if p.kind == Kind::Control {
            *stage = "control";
            let compare = work.join("compare");
            if compare.exists() {
                std::fs::remove_dir_all(&compare)?;
            }
            let mut pairs = Vec::new();
            for (place, ((r, id), o)) in p.references.iter().zip(&ids).zip(&ended.outcomes).enumerate() {
                if let Some(state) = without.get(&place) {
                    let compared = serde_json::to_value(Compared::NoReference { state: *state })?;
                    control.push(json!({"id": id, "unit": r.unit, "compared": compared}));
                    continue;
                }
                let Some(run) = o.run.as_ref().filter(|_| o.state == GraphState::Ok) else { continue };
                let main = PackedPayload { kind: Kind::Main, chunk: r.unit, ..p.clone() };
                let reference = Pack::read(&self.run_dir.join(main.pack_path()))?;
                let g = reference
                    .index
                    .graphs
                    .iter()
                    .find(|g| g.id == *id)
                    .ok_or_else(|| eyre!("graph {id} is not in the pack of unit {}", r.unit))?;
                let line = json!({"id": id, "unit": r.unit, "pack_sha256": reference.sha256,
                    "seconds": o.seconds, "reference_seconds": g.seconds, "reference_place": g.place});
                let (GraphState::Ok, Some(records), Some(journal)) = (g.state, g.records, g.journal) else {
                    return Err(eyre!("graph {id}: the pack of unit {} has changed", r.unit));
                };
                let from = compare.join("reference").join(format!("{place:03}"));
                std::fs::create_dir_all(&from)?;
                std::fs::write(from.join("records.jsonl"), reference.span("records", records)?)?;
                std::fs::write(from.join("records.jsonl.journal"), reference.span("journals", journal)?)?;
                pairs.push(Pair { id: id.clone(), reference: from.join("records.jsonl"), own: run.join("records.jsonl") });
                control.push(line);
            }
            if !pairs.is_empty() {
                let into = compare.join("work");
                std::fs::create_dir_all(&into)?;
                let (compared, peak) = self.route.compare(&pairs, &into)?;
                self.children_peak_mb = self.children_peak_mb.max(peak);
                if compared.len() != pairs.len() {
                    return Err(eyre!("{} results for {} control graphs", compared.len(), pairs.len()));
                }
                for (line, c) in control.iter_mut().filter(|l| l.get("compared").is_none()).zip(compared) {
                    line["compared"] = serde_json::to_value(c)?;
                }
            }
        }
        *stage = "pack";
        let mut parts = PackParts {
            unit: unit.id.clone(),
            class: p.class.clone(),
            chunk: p.chunk,
            repair: 0,
            identity: identity.clone(),
            members: BTreeMap::new(),
            graphs: Vec::with_capacity(graphs.len()),
        };
        let mut members: BTreeMap<&str, Vec<u8>> = BTreeMap::new();
        for (g, o) in graphs.iter().zip(&ended.outcomes) {
            let mut take = |member: &'static str, file: &str| -> Result<Option<Span>> {
                let Some(run) = &o.run else { return Ok(None) };
                let bytes = match std::fs::read(run.join(file)) {
                    Ok(b) => b,
                    Err(e) if e.kind() == std::io::ErrorKind::NotFound && member == "receipts" => return Ok(None),
                    Err(e) => return Err(e).wrap_err_with(|| format!("{}/{file}", run.display())),
                };
                let to = members.entry(member).or_default();
                let span = Span(to.len() as u64, bytes.len() as u64);
                to.extend_from_slice(&bytes);
                Ok(Some(span))
            };
            parts.graphs.push(PackedGraph {
                id: g.id.clone(),
                content_sha256: g.content_sha256.clone(),
                state: o.state,
                detail: o.detail.clone(),
                attempts: o.attempts,
                pass: o.pass,
                process: o.process,
                place: o.place,
                seconds: o.seconds,
                peak_rss_mb: o.peak_rss_mb,
                records: take("records", "records.jsonl")?,
                journal: take("journals", "records.jsonl.journal")?,
                receipts: take("receipts", RECEIPTS_FILE)?,
            });
        }
        // the runs are numbered as the session had the graphs
        let ids: Vec<&str> = list.iter().map(|s| s.id.as_str()).collect();
        members.insert("void", void_lines(&session.dir.join("void"), &ids)?);
        let (events, repeats, source) = match taken {
            Some((events, repeats, source)) => (events, json!(repeats), source),
            None => (session.events()?, Value::Null, Value::Null),
        };
        let events: String = events.iter().map(|e| serde_json::to_string(e).map(|l| l + "\n")).collect::<Result<_, _>>()?;
        members.insert("session", events.into_bytes());
        let mut usage = json!({"session": ended.used, "control": control, "host": crate::fsutil::node_name(), "utc": utc_stamp()});
        if source.is_null() {
            usage[REJECTED_LINES] = json!(session.rejected_lines()?);
        } else {
            if repeats.as_array().is_some_and(|r| !r.is_empty()) {
                parts.identity.insert(COMPARE_TOOL.to_owned(), self.route.compare_tool().to_owned());
            }
            (usage["repeats"], usage["attempts"]) = (repeats, source);
        }
        members.insert("usage", (serde_json::to_string(&usage)? + "\n").into_bytes());
        parts.members = members.into_iter().map(|(k, v)| (k.to_owned(), v)).collect();
        if p.kind == Kind::Control
            && let Err(e) = evidence(&p, &parts.graphs, &|m| parts.members.get(m).map_or(&[], Vec::as_slice))
        {
            // every doubtful run was made again: what the session says is not what it did, and it cannot become whole
            std::fs::remove_dir_all(&session.dir)?;
            return Err(e.wrap_err("host: the unit's session is begun anew"));
        }
        let pack = write_proven(&path, &parts)?;
        self.is_of(&pack, unit, &p, &identity, &graphs)?;
        // only now the scratch goes: the pack holds everything and was read back
        std::fs::remove_dir_all(&work).wrap_err_with(|| format!("removing {}", work.display()))?;
        Ok((rel, pack))
    }

    /// The comparison of every further sealed run with its graph's result, for the pack.
    fn repeats(&mut self, graphs: &[ChunkGraph], taken: &Taken, work: &Path) -> Result<Vec<Value>> {
        // of a worker that died while it compared
        if work.exists() {
            std::fs::remove_dir_all(work).wrap_err_with(|| format!("removing {}", work.display()))?;
        }
        let result = |graph: usize| &taken.ended.outcomes[graph];
        let mut compared: Vec<Option<Compared>> = taken
            .repeats
            .iter()
            .map(|r| {
                let o = result(r.graph);
                if (r.state, &r.detail) != (o.state, &o.detail) {
                    Some(Compared::Different { detail: format!("{:?} {}, first {:?} {}", r.state, r.detail, o.state, o.detail) })
                } else {
                    // two equal refusals have no value to compare
                    (r.state != GraphState::Ok).then_some(Compared::Equal)
                }
            })
            .collect();
        let mut left: Vec<usize> = (0..compared.len()).filter(|i| compared[*i].is_none()).collect();
        while !left.is_empty() {
            // a comparison takes a graph once
            let mut seen = BTreeSet::new();
            let (now, later): (Vec<usize>, Vec<usize>) = left.iter().partition(|i| seen.insert(taken.repeats[**i].graph));
            let mut pairs = Vec::with_capacity(now.len());
            for r in now.iter().map(|i| &taken.repeats[*i]) {
                let first = result(r.graph).run.as_ref().ok_or_else(|| eyre!("a result without its run"))?;
                pairs.push(Pair { id: graphs[r.graph].id.clone(), reference: first.join("records.jsonl"), own: r.run.join("records.jsonl") });
            }
            let into = work.join(later.len().to_string());
            std::fs::create_dir_all(&into)?;
            let (results, peak) = self.route.compare(&pairs, &into)?;
            self.children_peak_mb = self.children_peak_mb.max(peak);
            if results.len() != now.len() {
                return Err(eyre!("{} results for {} repeated runs", results.len(), now.len()));
            }
            for (i, c) in now.iter().zip(results) {
                compared[*i] = Some(c);
            }
            left = later;
        }
        let line = |(r, c): (&Repeat, Option<Compared>)| json!({"id": graphs[r.graph].id, "first": r.first, "other": r.other, "compared": c});
        Ok(taken.repeats.iter().zip(compared).map(line).collect())
    }

    /// [`evidence`] in a pack that was made here.
    fn evidence_in(&self, p: &PackedPayload, pack: &Pack) -> Result<()> {
        if self.from_archives(p).is_some() { Ok(()) } else { evidence(p, &pack.index.graphs, &|m| pack.member(m)) }
    }

    /// Whether a pack is this unit's: its name, the source of its values, its identity and its graphs in order.
    fn is_of(&self, pack: &Pack, unit: &UnitSpec, p: &PackedPayload, identity: &BTreeMap<String, String>, graphs: &[ChunkGraph]) -> Result<()> {
        let i = &pack.index;
        if i.unit != unit.id || i.class != p.class || i.chunk != p.chunk || i.repair != 0 {
            return Err(eyre!("PackNotTheUnit: the pack of {} (class {}, chunk {}, repair {})", i.unit, i.class, i.chunk, i.repair));
        }
        let usage = usage_of(pack)?;
        let source = &usage["attempts"];
        match self.from_archives(p) {
            None if !source.is_null() => {
                return Err(eyre!("REFUSED [OtherSource] it was read from the archives of the kit {}, and this unit is computed here", source["kit_sha256"]));
            }
            None => {}
            Some(a) => {
                for (k, v) in a.kit.source()? {
                    if source[k] != *v {
                        return Err(eyre!("REFUSED [OtherSource] its values are from archives with the {k} {}, those of this unit from {v}", source[k]));
                    }
                }
            }
        }
        let mut identity = identity.clone();
        if p.kind == Kind::Main && usage["repeats"].as_array().is_some_and(|r| !r.is_empty()) {
            identity.insert(COMPARE_TOOL.to_owned(), self.route.compare_tool().to_owned());
        }
        if i.identity != identity {
            let differ: BTreeSet<&String> =
                identity.keys().chain(i.identity.keys()).filter(|k| identity.get(*k) != i.identity.get(*k)).collect();
            return Err(eyre!("PackNotTheUnit: another identity in {differ:?}"));
        }
        let same = i.graphs.len() == graphs.len()
            && i.graphs.iter().zip(graphs).all(|(a, b)| a.id == b.id && a.content_sha256 == b.content_sha256);
        if !same {
            return Err(eyre!("PackNotTheUnit: its graphs are not the unit's"));
        }
        Ok(())
    }

    /// The outcome of a unit from its pack.
    fn outcome(&self, unit: &UnitSpec, pack: &Pack, rel: &str, stage: &mut &'static str) -> Result<UnitOutcome> {
        *stage = "pack";
        let p = PackedPayload::of(unit)?;
        self.check_space(&p)?;
        let graphs = self.graphs(&p)?;
        self.is_of(pack, unit, &p, &self.identity(&p, &graphs)?, &graphs)?;
        self.evidence_in(&p, pack)?;
        let open: Vec<&PackedGraph> = pack.open_graphs().collect();
        let usage = usage_of(pack)?;
        let taken_over = self.from_archives(&p).is_some();
        let used: Used = serde_json::from_value(usage["session"].clone()).wrap_err("the member usage")?;
        let mut checks = BTreeMap::new();
        let mut record = serde_json::Map::new();
        let mut closing = ForClosing { taken_over, open: open.iter().map(|g| (g.id.clone(), g.state)).collect(), ..ForClosing::default() };
        *stage = "checks";
        match p.kind {
            Kind::Main => {
                for g in &pack.index.graphs {
                    if let Some(span) = g.records
                        && let Some(why) = self.route.stops_class(pack.span("records", span)?)?
                    {
                        return Err(stop_class(&self.run_dir, &p.class, &unit.id, &g.id, &why)?);
                    }
                }
                let j = self.route.judge(&self.index, &p, pack)?;
                checks.extend(j.checks);
                if let Some(source) = usage.get("attempts") {
                    let repeats = usage["repeats"].as_array().ok_or_else(|| eyre!("the member usage has no list of repeated runs"))?;
                    let mut not_equal = Vec::new();
                    for r in repeats {
                        let compared: Compared = serde_json::from_value(r["compared"].clone()).wrap_err("the member usage")?;
                        if let Compared::Different { detail } = &compared {
                            return Err(eyre!("{STOP_STAGE}: RepeatDiffers: unit {} ({rel}): {} and {} of graph {}: {detail}", unit.id, r["first"], r["other"], r["id"]));
                        }
                        if !compared.is_equal() {
                            let id = r["id"].as_str().ok_or_else(|| eyre!("the member usage has a repeated run of no graph"))?;
                            closing.not_equal.insert(id.to_owned(), compared.told());
                            not_equal.push(r.clone());
                        }
                    }
                    checks.insert(EVERY_REPEAT.to_owned(), not_equal.is_empty());
                    record.insert("attempts".into(), source.clone());
                    record.insert("repeats".into(), json!({"runs": repeats.len(), "not_equal": not_equal}));
                }
                record.extend(j.record);
                (closing.flagged, closing.held, closing.clean) = (j.flagged, j.held, j.clean);
                let sample: BTreeSet<usize> = self.index.unit(&p.class, p.chunk)?.1.control.iter().copied().collect();
                let sampled = pack.index.graphs.iter().enumerate().filter(|(at, g)| sample.contains(at) || self.again.contains(&g.id));
                let sampled = sampled.filter(|(_, g)| g.state == GraphState::Ok).map(|(_, g)| (g, None)).collect();
                closing.control = control_runs(pack, sampled)?;
                closing.failed = failed_runs(pack, &closing.open)?;
                closing.again = second_value::of_pack(pack, &usage)?;
                closing.dots_sha256 = pack.index.identity.get(DOTS).cloned().unwrap_or_default();
                closing.keys = Keys::of(pack.index.graphs.iter().map(|g| g.id.as_str()));
            }
            Kind::Control => {
                // the control's own runs are read as those of a main unit are; what is flagged needs its proof there
                checks.extend(self.route.judge(&self.index, &p, pack)?.checks);
                let listed = usage["control"].as_array().ok_or_else(|| eyre!("the member usage has no comparison"))?;
                // the unit's own graphs and no other, each once and with the chunk it is a reference of
                let mut own: BTreeMap<&str, (&PackedGraph, usize)> =
                    pack.index.graphs.iter().zip(&p.references).map(|(g, r)| (g.id.as_str(), (g, r.unit))).collect();
                let (mut done, mut equal) = (Vec::<(String, Compared)>::with_capacity(listed.len()), Vec::new());
                for c in listed {
                    let id = c["id"].as_str().unwrap_or_default();
                    let no = |why: String| eyre!("REFUSED [ComparisonNotTheUnits] {}: {id:?} {why}", unit.id);
                    let mine = own.remove(id).filter(|(_, chunk)| c["unit"].as_u64() == Some(*chunk as u64));
                    let (g, chunk) = mine.ok_or_else(|| no(format!("of chunk {}", c["unit"])))?;
                    let compared: Compared = serde_json::from_value(c["compared"].clone())?;
                    if compared.is_equal() {
                        let with = c["pack_sha256"].as_str().filter(|_| g.state == GraphState::Ok);
                        let with = with.ok_or_else(|| no("is called equal without two runs".to_owned()))?;
                        equal.push((g, Some((chunk, with.to_owned()))));
                    } else if !matches!(compared, Compared::NoReference { .. }) {
                        closing.not_equal.insert(id.to_owned(), compared.told());
                    }
                    done.push((id.to_owned(), compared));
                }
                closing.control = control_runs(pack, equal)?;
                let different: Vec<String> = done
                    .iter()
                    .filter_map(|(id, c)| match c {
                        Compared::Different { detail } => Some(format!("{id}: {detail}")),
                        _ => None,
                    })
                    .collect();
                if !different.is_empty() {
                    return Err(eyre!("{STOP_STAGE}: ControlDiffers: unit {} ({rel}): {}", unit.id, different.join("; ")));
                }
                let compared = closing.control.len();
                checks.insert(EVERY_COMPARISON.to_owned(), compared == pack.index.graphs.len());
                let not_compared = pack.index.graphs.iter().filter(|g| !closing.control.contains_key(&g.id));
                closing.open = not_compared.map(|g| (g.id.clone(), g.state)).collect();
                let by_value: Vec<&String> =
                    done.iter().filter(|(_, c)| matches!(c, Compared::EqualByValue { .. })).map(|(id, _)| id).collect();
                let not: Vec<Value> = done
                    .iter()
                    .filter(|(_, c)| !c.is_equal())
                    .map(|(id, c)| json!({"id": id, "compared": c}))
                    .collect();
                record.insert(
                    "control".into(),
                    json!({"graphs": pack.index.graphs.len(), "equal": compared, "equal_by_value": by_value, "not_compared": not}),
                );
            }
        }
        checks.insert(EVERY_GRAPH.to_owned(), open.is_empty());
        let named: Vec<Value> = open.iter().map(|g| json!({"id": g.id, "state": g.state, "detail": g.detail})).collect();
        for (k, v) in [
            ("kind", json!(p.kind)),
            ("class", json!(p.class)),
            ("chunk", json!(p.chunk)),
            ("stage", json!(p.stage)),
            ("graphs", json!(pack.index.graphs.len())),
            ("ok", json!(pack.index.graphs.iter().filter(|g| g.state == GraphState::Ok).count())),
            ("open_graphs", json!(named)),
            (FOR_CLOSING, serde_json::to_value(&closing)?),
            ("graphs_sha256", json!(pack.index.identity.get("graphs_sha256"))),
            ("pack", json!({"path": rel, "sha256": pack.sha256, "bytes": pack.len})),
            (
                ROWS_IN_PACK,
                json!({"path": rel, "sha256": pack.sha256, "kind": p.kind, "graphs": pack.index.graphs.len(),
                    "flagged": closing.to_prove()}),
            ),
            ("engine_cpu_s", json!(used.cpu_s)),
            ("engine_wall_s", json!(used.wall_s)),
            ("engine_processes", json!(used.processes)),
            ("engine_peak_rss_mb", json!(used.peak_rss_mb)),
            ("engine_warnings", json!(warnings_of(pack)?)),
            ("graphs_run_again", json!(run_again(pack)?)),
        ] {
            record.insert(k.to_owned(), v);
        }
        Ok(UnitOutcome::Values { rows: Vec::new(), checks, record: Value::Object(record) })
    }
}

/// The member `usage` of a pack.
fn usage_of(pack: &Pack) -> Result<Value> {
    serde_json::from_slice(pack.member("usage")).wrap_err("the member usage")
}

/// The records and the journal of a graph's sealed run in a pack.
fn run_in<'a>(pack: &'a Pack, g: &PackedGraph) -> Result<[&'a [u8]; 2]> {
    let (Some(records), Some(journal)) = (g.records, g.journal) else { return Err(eyre!("graph {}: no sealed run in the pack of {}", g.id, pack.index.unit)) };
    Ok([pack.span("records", records)?, pack.span("journals", journal)?])
}

/// Refuses what was computed here if the log of its session has a line that nobody can read, and a control unit in which
/// the evidence for the run of a value is not whole ([`Told::doubt`]). A main unit names such a graph instead, as every
/// other one it computed ([`ForClosing::again`]). `member`: the members of the pack.
fn evidence<'a>(p: &PackedPayload, graphs: &[PackedGraph], member: &dyn Fn(&str) -> &'a [u8]) -> Result<()> {
    let usage: Value = serde_json::from_slice(member("usage")).wrap_err("the member usage")?;
    if usage[REJECTED_LINES] != 0 {
        return Err(eyre!("REFUSED [SessionNotWhole] the number of rejected lines of its session is {}, not 0", usage[REJECTED_LINES]));
    }
    if p.kind == Kind::Main {
        return Ok(());
    }
    let told = Told::of(member("session"))?;
    let file = |name: &str, span: Option<Span>| -> &'a [u8] {
        let range = span.and_then(|Span(at, len)| Some(usize::try_from(at).ok()?..usize::try_from(at.checked_add(len)?).ok()?));
        range.and_then(|r| member(name).get(r)).unwrap_or_default()
    };
    let with_value = graphs.iter().filter(|g| g.state == GraphState::Ok);
    match with_value.into_iter().find_map(|g| Some((g, told.doubt(g, file("records", g.records), file("journals", g.journal))?))) {
        Some((g, why)) => Err(eyre!("REFUSED [DoubtfulControl] {}: {why}", g.id)),
        None => Ok(()),
    }
}

/// The runs of `graphs` in a pack, each with what it was compared with ([`ControlRun`]).
///
/// # Errors
///
/// A graph for whose value the session does not tell of exactly one start ([`Told::start_of`]): on which node it was made
/// is then not known, whatever it was compared with (`NoReceipt`).
fn control_runs(pack: &Pack, graphs: Vec<(&PackedGraph, Option<(usize, String)>)>) -> Result<BTreeMap<String, ControlRun>> {
    if graphs.is_empty() {
        return Ok(BTreeMap::new());
    }
    let told = Told::of(pack.member("session"))?;
    let limits = told.limits.iter().map(String::as_str).collect::<Vec<_>>().join(" or ");
    let run = |(g, compared_with): (&PackedGraph, Option<(usize, String)>)| {
        let no = |why: &str| eyre!("REFUSED [NoReceipt] graph {}: its pack does not say which run gave its value: {why}", g.id);
        let start = told.start_of(g).map_err(|why| no(&why))?;
        let (host, utc) = (start.host.clone(), start.utc.clone());
        let journal = g.journal.ok_or_else(|| no("it has no journal"))?;
        let journal_sha256 = sha256_hex(pack.span("journals", journal)?);
        let used = format!("{:.1} s, {:.0} MB; limits {limits}", g.seconds, g.peak_rss_mb);
        Ok((g.id.clone(), ControlRun { journal_sha256, host, utc, compared_with, used }))
    };
    graphs.into_iter().map(run).collect()
}

/// Every run of the graphs `open`, none of which has a value, in the order of the session.
fn failed_runs(pack: &Pack, open: &BTreeMap<String, GraphState>) -> Result<BTreeMap<String, Vec<FailedRun>>> {
    let mut out: BTreeMap<String, Vec<FailedRun>> = open.keys().map(|id| (id.clone(), Vec::new())).collect();
    let ends: BTreeMap<&String, &PackedGraph> = pack.open_graphs().map(|g| (&g.id, g)).collect();
    for line in std::str::from_utf8(pack.member("session"))?.lines().filter(|_| !open.is_empty()) {
        let (graph, run) = match serde_json::from_str(line).wrap_err("the member session")? {
            Event::Cut { graph, why, detail, .. } => (graph, FailedRun { why: Some(why), detail }),
            Event::Sealed { graph, state, .. } => {
                // the pack has the reason of the run that stands for the graph
                let reason = ends.get(&graph).filter(|g| g.state == state).map_or("", |g| g.detail.as_str());
                let detail = format!("{state:?}: {reason}");
                (graph, FailedRun { why: None, detail })
            }
            _ => continue,
        };
        if let Some(runs) = out.get_mut(&graph) {
            runs.push(run);
        }
    }
    Ok(out)
}

/// The kinds of the warnings the engine wrote while it made the unit, with their numbers.
pub fn warnings_of(pack: &Pack) -> Result<BTreeMap<String, usize>> {
    let mut out: BTreeMap<String, usize> = BTreeMap::new();
    for line in std::str::from_utf8(pack.member("session"))?.lines() {
        if let Event::End { warnings, .. } = serde_json::from_str(line).wrap_err("the member session")? {
            for (kind, n) in warnings {
                *out.entry(kind).or_default() += n;
            }
        }
    }
    Ok(out)
}

/// The graphs of a unit that ran more than once: every run with its pass, its process, its place there, its seconds and
/// its end (`why` of a cut, the state of a seal).
pub fn run_again(pack: &Pack) -> Result<BTreeMap<String, Vec<Value>>> {
    let mut out: BTreeMap<String, Vec<Value>> = BTreeMap::new();
    for line in std::str::from_utf8(pack.member("session"))?.lines() {
        let (graph, run) = match serde_json::from_str(line).wrap_err("the member session")? {
            Event::Sealed { graph, process, place, pass, seconds, state, .. } => {
                (graph, json!({"pass": pass, "process": process, "place": place, "seconds": seconds, "end": state}))
            }
            Event::Cut { graph, process, place, pass, seconds, why, .. } => {
                (graph, json!({"pass": pass, "process": process, "place": place, "seconds": seconds, "end": why}))
            }
            _ => continue,
        };
        out.entry(graph).or_default().push(run);
    }
    out.retain(|_, runs| runs.len() > 1);
    Ok(out)
}

/// The void runs of a session as JSON lines: the graph, the attempt, the journal, the size of the records file and the
/// engine's log of the run.
fn void_lines(void: &Path, ids: &[&str]) -> Result<Vec<u8>> {
    let mut dirs: Vec<PathBuf> = std::fs::read_dir(void)?.map(|e| Ok(e?.path())).collect::<Result<_>>()?;
    dirs.sort();
    let mut out = Vec::new();
    for d in dirs {
        let name = d.file_name().and_then(|n| n.to_str()).unwrap_or_default().to_owned();
        let (g, attempt) = name.split_once('.').ok_or_else(|| eyre!("a foreign folder {}", d.display()))?;
        let id = ids.get(g.parse::<usize>()?).ok_or_else(|| eyre!("a foreign folder {}", d.display()))?;
        let text = |f: &str| -> Result<Value> {
            match std::fs::read(d.join(f)) {
                Ok(b) => Ok(json!(String::from_utf8_lossy(&b))),
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(Value::Null),
                Err(e) => Err(e).wrap_err_with(|| format!("{}/{f}", d.display())),
            }
        };
        let line = json!({"graph": id, "attempt": attempt.parse::<u32>()?, "journal": text("records.jsonl.journal")?,
            "records_bytes": std::fs::metadata(d.join("records.jsonl")).map(|m| m.len()).ok(), "engine_log": text("engine.log")?});
        out.extend_from_slice((serde_json::to_string(&line)? + "\n").as_bytes());
    }
    Ok(out)
}

impl<R: Route> UnitEvaluator for PackedEvaluator<R> {
    /// Computes the unit's pack (or takes over the one there) and names it.
    fn compute(&mut self, unit: &UnitSpec, _store: &mut dyn DeltaStore) -> Computed {
        self.children_peak_mb = 0.0;
        let mut stage = "start";
        match self.pack(unit, &mut stage) {
            Ok((path, pack)) => {
                let work = path.rsplit_once('/').map_or("", |(d, _)| d).to_owned();
                Computed::Files { work, files: vec![NamedFile { path, sha256: pack.sha256, len: pack.len }] }
            }
            Err(e) => Computed::Ended(failure_of(stage, &e)),
        }
    }

    /// The outcome from the named pack alone, read again and verified.
    fn checks(&self, unit: &UnitSpec, _work: &str, files: &[NamedFile]) -> std::result::Result<std::result::Result<UnitOutcome, UnitFailure>, FilesFault> {
        let mut stage = "files";
        let r = (|| -> Result<UnitOutcome> {
            let want = PackedPayload::of(unit)?.pack_path();
            let [f] = files else { return Err(eyre!("{} files named, not the one pack", files.len())) };
            if f.path != want {
                return Err(eyre!("the file {} is not the unit's pack {want}", f.path));
            }
            let pack = Pack::read(&self.run_dir.join(&f.path))?;
            if pack.sha256 != f.sha256 || pack.len != f.len {
                return Err(eyre!("REFUSED [PackChanged] {}: not the pack that was named", f.path));
            }
            self.outcome(unit, &pack, &f.path, &mut stage)
        })();
        Ok(r.map_err(|e| failure_of(stage, &e)))
    }

    /// The records are compared here as they are read; the comparing program sees only those that are not the same.
    fn compare_again(&self, unit: &UnitSpec, work: &Path) -> Result<BTreeMap<String, Again>> {
        let p = PackedPayload::of(unit)?;
        if p.kind == Kind::Main {
            return Ok(BTreeMap::new());
        }
        let own = Pack::read(&self.run_dir.join(p.pack_path()))?;
        if own.index.graphs.len() != p.references.len() {
            return Err(eyre!("REFUSED [PackNotTheUnit] {} graphs for {} references", own.index.graphs.len(), p.references.len()));
        }
        let (mut out, mut pairs, mut main) = (BTreeMap::new(), Vec::new(), None::<(usize, Pack)>);
        for (n, (g, r)) in own.index.graphs.iter().zip(&p.references).enumerate() {
            if main.as_ref().is_none_or(|(chunk, _)| *chunk != r.unit) {
                let of = PackedPayload { kind: Kind::Main, chunk: r.unit, ..p.clone() };
                main = Some((r.unit, Pack::read(&self.run_dir.join(of.pack_path()))?));
            }
            let (_, theirs) = main.as_ref().expect("read");
            let there = theirs.index.graphs.get(r.place).filter(|t| t.id == g.id);
            let there = there.ok_or_else(|| eyre!("REFUSED [PackNotTheUnit] {} is not at place {} of chunk {}", g.id, r.place, r.unit))?;
            let compared = if there.state != GraphState::Ok {
                Compared::NoReference { state: there.state }
            } else if g.state != GraphState::Ok {
                Compared::Undecided { detail: format!("the control run is {:?}", g.state) }
            } else {
                let ([theirs, their_journal], [ours, our_journal]) = (run_in(theirs, there)?, run_in(&own, g)?);
                if !self.route.same_record(theirs, ours)? {
                    let file = |side: &str, records: &[u8], journal: &[u8]| -> Result<PathBuf> {
                        let dir = work.join(side).join(format!("{n:03}"));
                        std::fs::create_dir_all(&dir)?;
                        std::fs::write(dir.join("records.jsonl.journal"), journal)?;
                        std::fs::write(dir.join("records.jsonl"), records)?;
                        Ok(dir.join("records.jsonl"))
                    };
                    pairs.push(Pair { id: g.id.clone(), reference: file("reference", theirs, their_journal)?, own: file("own", ours, our_journal)? });
                }
                Compared::Equal
            };
            out.insert(g.id.clone(), Again { with: (r.unit, theirs.sha256.clone()), control_pack_sha256: own.sha256.clone(), compared });
        }
        if !pairs.is_empty() {
            let into = work.join("work");
            std::fs::create_dir_all(&into)?;
            let (results, _) = self.route.compare(&pairs, &into)?;
            if results.len() != pairs.len() {
                return Err(eyre!("{} results for {} control graphs", results.len(), pairs.len()));
            }
            for (pair, compared) in pairs.iter().zip(results) {
                out.get_mut(&pair.id).expect("a pair is a graph of the unit").compared = compared;
            }
        }
        Ok(out)
    }

    fn children_peak_rss_mb(&self) -> Option<f64> {
        (self.children_peak_mb > 0.0).then_some(self.children_peak_mb)
    }
}

/// The digest of a pack's bytes, for whoever names one.
pub fn pack_digest(path: &Path) -> Result<String> {
    Ok(sha256_hex(&std::fs::read(path)?))
}
