//! `drive`: the driver of one node.
//!
//! One driver per node (a `flock` on `nodes/node<k>.lock`) supervises
//! long-lived single-thread workers, bound to NUMA domains. Phase after phase
//! (in the back-end's order, each after the barriers of its deps) it plans
//! the phase (deterministic manifest; any node may write it; re-planned when
//! a plan input, the build, the `[backend]` table or the order's model
//! changes), then claims items with `O_EXCL` files (its own half first, then
//! the other halves), keeps a heartbeat on its own claims, reclaims claims
//! whose heartbeat is stale, admits an item only while the memory of the node
//! and of the worker's NUMA domain (predicted, the stratum's measured peak
//! and the measured resident memory) stays below the admission fraction,
//! watches every unit (watchdog, RSS guard), re-queues a crashed chunk once
//! and bisects it on a second crash, sends units to the heavy lane and
//! quarantines what fails there, applies the stop rule, writes the status
//! file, and at the end of a phase runs the barrier (merge of the store
//! segments of current items, by value; class sums per loop stratum; the
//! back-end's algebra; at the end of an order the insertion model of the next
//! order).
//!
//! It stops by name, never "complete": when a worker proves another build,
//! configuration or input than the run's; when `config.toml` or an input
//! changes during the drive (checked before every barrier and before the end);
//! when a file the driver wrote and reads again (barrier record, outputs,
//! model, class sums, merged store) does not match its recorded sha256; when
//! workers fail repeatedly without a unit; when a barrier returns no check or
//! a failing one; when a stratum has no stop-rule budget and no exemption.

use std::collections::{BTreeMap, BTreeSet};
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::{Child, ChildStdin, Command, Stdio};
use std::sync::mpsc::{Receiver, Sender, channel};
use std::time::{Duration, Instant};

use eyre::{Result, WrapErr, eyre};
use serde::{Deserialize, Serialize};

use crate::backend::{Backend, BarrierContext, OrderContext, PhaseSpec, PlanContext, Registry};
use crate::chunkfile::Proof;
use crate::config::{Layout, RunConfig};
use crate::fsutil::{
    FileLock, age_s, append_line, create_exclusive, now_s, read_json, sha256_file, sha256_hex,
    sha256_parts, touch, utc_stamp, write_json_atomic,
};
use crate::manifest::{ChunkParams, Manifest, input_shas, make_chunks};
use crate::phase::{
    Gathered, Item, ItemKind, Lane, Mark, PhaseCtx, VerifyCache, class_sums, home_node, put_mark,
    put_split, scan, state_hash,
};
use crate::status::{StatusWriter, UnitRecord};
use crate::store::MergeStats;
use crate::worker::{FromWorker, ItemMsg, ToWorker, proc_status_kb};

/// Options of `drive`.
#[derive(Debug, Clone)]
pub struct DriveOptions {
    pub run_dir: PathBuf,
    pub node: usize,
    /// Overrides `workers.per_node`.
    pub workers: Option<usize>,
    /// Overrides `workers.command`.
    pub worker_cmd: Option<Vec<String>>,
}

/// How a drive ended.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "status", rename_all = "snake_case")]
pub enum DriveEnd {
    /// Every phase passed its barrier, under unchanged inputs.
    Complete,
    /// The stop rule fired: units of these strata were not started.
    Stopped { phase: String, strata: Vec<String> },
    /// Stopped by name (see the module documentation).
    Failed { phase: String, reason: String },
    /// Every phase ran, but included units have no good result: quarantined in this attempt by the crash rules or
    /// the admission, each with the reason its mark observed. A scan that is complete is not success; the next
    /// attempt computes these units from their beginning.
    Unfinished { units: Vec<UnfinishedUnit> },
    /// A stop flag of `[holds]` (or `RUN/STOP`) was seen: nothing new was started and the workers have ended. The next
    /// drive goes on from what is there.
    Paused { phase: String, reason: String },
}

/// A unit of an [`DriveEnd::Unfinished`] attempt.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct UnfinishedUnit {
    pub phase: String,
    pub unit: String,
    /// The quarantine mark's reason (what the crash rules or the admission observed).
    pub reason: String,
}

/// The prefix of the reason the driver kills a worker for when the worker reported a failed item.
const ITEM_FAILED: &str = "item failed: ";
/// How the reason of a [`DriveEnd::Paused`] begins that is no flag's but `[holds] last_start_s`.
pub const LAST_START: &str = "last start";

/// The claim file's content.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Claim {
    pub node: usize,
    pub instance: String,
    /// Unique per claim: a heartbeat or a release touches only a claim with
    /// this token.
    #[serde(default)]
    pub token: String,
    pub item: String,
    pub predicted_s: f64,
    pub utc: String,
}

/// The record of a passed barrier (`merged/<phase>/barrier.json`). Paths are
/// relative to the run directory; every file is recorded with its sha256 and
/// verified when the record is used; the record carries its own checksum.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct BarrierRecord {
    pub phase: String,
    pub state_hash: String,
    /// Named outputs: name -> (path, sha256).
    pub outputs: BTreeMap<String, (PathBuf, String)>,
    pub checks: BTreeMap<String, bool>,
    #[serde(default)]
    pub notes: BTreeMap<String, String>,
    /// The insertion model made at this barrier (end of an order).
    pub model: Option<(u32, PathBuf, String)>,
    pub incomplete: BTreeMap<String, Vec<String>>,
    pub store: MergeStats,
    pub store_sha256: String,
    pub sums_sha256: String,
    /// The sha256 of every run input when the phase ran.
    pub input_shas: BTreeMap<String, String>,
    /// Every file the barrier wrote in its `outputs` directory (path
    /// relative to the run directory -> sha256): what readers of the outputs
    /// (e.g. the forest's run directory) rely on. `None`: an older record.
    #[serde(default)]
    pub output_files: Option<BTreeMap<String, String>>,
    /// Units delivered twice with the same content (kept once; a second
    /// delivery with another content is refused).
    #[serde(default)]
    pub duplicate_deliveries: usize,
    /// Further files of the phase written before or at the barrier, read by no
    /// value after it but listed with their sha256 and rechecked: the phase's
    /// `plan.json` and the record of the model made at this barrier. Not
    /// listed, and why: the Δ-store segments and `records/<phase>` (a late
    /// duplicate computation may append to them after the barrier; their
    /// entries reach later phases only through the merged store, which is
    /// hashed, and the records feed the status and the report only),
    /// `build.json` (rewritten at every drive start), `config.in.toml` (the
    /// user's input; `config.toml` is re-hashed during every drive).
    #[serde(default)]
    pub side_files: Option<BTreeMap<String, String>>,
    /// sha256 of the record with this field empty.
    pub record_sha256: String,
}

impl BarrierRecord {
    fn digest(&self) -> Result<String> {
        let mut c = self.clone();
        c.record_sha256 = String::new();
        Ok(sha256_hex(serde_json::to_string(&c)?.as_bytes()))
    }

    /// Sets the record's own checksum (what `read_barrier_record` verifies).
    pub fn seal(&mut self) -> Result<()> {
        self.record_sha256 = self.digest()?;
        Ok(())
    }

    /// The names of the checks that failed (none: the barrier passed).
    pub fn failed_checks(&self) -> Vec<&str> {
        self.checks
            .iter()
            .filter(|(_, v)| !**v)
            .map(|(k, _)| k.as_str())
            .collect()
    }

    /// Whether every check passed. A record with a failed check is a verdict, never a result: the driver
    /// computes such a barrier again instead of replaying it, and a reader never takes it as passed.
    pub fn passed(&self) -> bool {
        self.failed_checks().is_empty()
    }
}

/// Reads a barrier record: `Ok(None)` if missing, `Err(reason)` if damaged.
pub fn read_barrier_record(path: &Path) -> std::result::Result<Option<BarrierRecord>, String> {
    let bytes = match std::fs::read(path) {
        Ok(b) => b,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(format!("{}: {e}", path.display())),
    };
    barrier_record_from_bytes(path, &bytes).map(Some)
}

/// [`read_barrier_record`] of bytes already read (`path` names them in a reason): a reader that also hashes the
/// bytes it verified (the end gate) reads the file once.
pub fn barrier_record_from_bytes(path: &Path, bytes: &[u8]) -> std::result::Result<BarrierRecord, String> {
    let rec: BarrierRecord = serde_json::from_slice(bytes)
        .map_err(|e| format!("{} is damaged ({e})", path.display()))?;
    match rec.digest() {
        Ok(d) if d == rec.record_sha256 => Ok(rec),
        _ => Err(format!(
            "{} is damaged (its checksum does not match)",
            path.display()
        )),
    }
}

fn rel(root: &Path, p: &Path) -> PathBuf {
    p.strip_prefix(root)
        .map(Path::to_path_buf)
        .unwrap_or_else(|_| p.to_path_buf())
}

/// A phase as it ran: id, inputs, their sha256, plan hash.
type PhaseRan = (
    String,
    BTreeMap<String, PathBuf>,
    BTreeMap<String, String>,
    String,
);

struct WorkerProc {
    idx: usize,
    child: Child,
    stdin: ChildStdin,
    pid: u32,
    started: Instant,
    ready: bool,
    running: Option<Running>,
    killed_for: Option<String>,
}

struct Running {
    item: Item,
    claim: PathBuf,
    token: String,
    t0: Instant,
    t0_utc: f64,
    unit: Option<(String, Instant)>,
    claim_lost: bool,
}

enum Ev {
    Msg(usize, FromWorker),
    Eof(usize),
}

/// What an event means for the scheduler.
enum Seen {
    /// Nothing changed that it reads.
    Nothing,
    /// New records, and this item is finished (its result file is there and valid): a scan can wait.
    Finished(Option<String>),
    /// Marks or the crash count may have changed: scan before anything is started.
    Changed,
}

/// The files and the free space that hold a drive ([`crate::config::HoldsSection`]), as last looked at.
#[derive(Default)]
struct Holds {
    looked: Option<Instant>,
    /// The drive is ending: a flag, or the last start is over (which a flag replaces).
    stop: Option<String>,
    /// When the drive began.
    began: Option<Instant>,
    wait: Option<String>,
    /// The classes with a stop ([`crate::packed::unit::class_stop_path`]) and its reason.
    classes: BTreeMap<String, String>,
    /// The units whose attempts have not all arrived ([`Backend::not_home`]), as this drive found them.
    not_home: BTreeMap<String, String>,
}

/// The live state of one drive.
struct Driver<'r> {
    cfg: RunConfig,
    layout: Layout,
    node: usize,
    instance: String,
    backend: Box<dyn Backend>,
    worker_cmd: Vec<String>,
    /// Build id of the back-end and sha256 of the worker executable: the
    /// build string of every input hash and marker.
    build: String,
    proof: Proof,
    config_sha: String,
    /// THE science of the drive (`RunConfig::projection`, made once): its text is every hash's, its sha256 the
    /// proof's.
    science: crate::config::Projection,
    n_workers: usize,
    numa_nodes: Vec<u32>,
    workers: Vec<Option<WorkerProc>>,
    respawn_after: Vec<Instant>,
    /// The last memory sample of each slot, MB; `None`: none taken (unmeasured, never zero).
    last_rss: Vec<Option<f64>>,
    tx: Sender<Ev>,
    rx: Receiver<Ev>,
    node_mem_mb: f64,
    crashes: BTreeMap<String, Vec<Option<String>>>,
    /// Per phase, its units quarantined at its barrier's scan (the drive then ends `Unfinished`).
    unfinished: BTreeMap<String, Vec<UnfinishedUnit>>,
    worker_failures: usize,
    /// Per item, its tries that ended without a result, by no fault of a unit, since its last result.
    item_failures: BTreeMap<String, usize>,
    fatal: Option<String>,
    cur_shas: BTreeMap<String, String>,
    status: StatusWriter,
    claim_seq: u64,
    /// The workers' slice (memory ceiling of the group), if any.
    slice: Option<String>,
    /// Consecutive failures without a unit, per worker slot.
    slot_failures: Vec<usize>,
    holds: Holds,
    _lock: FileLock,
    _registry: &'r Registry,
}

/// `MemTotal` of `/proc/meminfo`, MB.
pub fn mem_total_mb() -> f64 {
    proc_status_kb(Path::new("/proc/meminfo"), "MemTotal:").unwrap_or(0.0) / 1024.0
}

/// The memory a worker holds, MB: the anonymous memory of its own systemd scope (the worker and every
/// process it started, e.g. an engine child of the groups back-end) when the worker runs in a scope of its
/// own, else its own `VmRSS`. Anonymous memory, not `memory.current`: the page cache must not trip a guard.
fn worker_rss_mb(pid: u32) -> Option<f64> {
    let own = proc_status_kb(Path::new(&format!("/proc/{pid}/status")), "VmRSS:")? / 1024.0;
    Some(scope_anon_mb(pid).map_or(own, |scope| scope.max(own)))
}

/// `anon` of `memory.stat` of the cgroup of `pid`, MB, if that cgroup is a scope of its own
/// (`*.scope`, as the drive's `systemd-run --scope` makes one per worker).
pub fn scope_anon_mb(pid: u32) -> Option<f64> {
    let cg = std::fs::read_to_string(format!("/proc/{pid}/cgroup")).ok()?;
    let path = cg
        .lines()
        .find_map(|l| l.strip_prefix("0::"))?
        .trim()
        .to_owned();
    if !path.ends_with(".scope") {
        return None;
    }
    let stat = std::fs::read_to_string(format!("/sys/fs/cgroup{path}/memory.stat")).ok()?;
    let bytes: f64 = stat
        .lines()
        .find_map(|l| l.strip_prefix("anon "))?
        .trim()
        .parse()
        .ok()?;
    Some(bytes / (1024.0 * 1024.0))
}

fn event(layout: &Layout, node: usize, kind: &str, data: serde_json::Value) {
    let mut v = serde_json::json!({"utc": utc_stamp(), "t": now_s(), "node": node, "kind": kind});
    if let (Some(o), serde_json::Value::Object(d)) = (v.as_object_mut(), data) {
        o.extend(d);
    }
    if let Err(e) = append_line(&layout.events(node), &v.to_string()) {
        eprintln!("gammaloop-renorm: cannot write an event: {e:#}");
    }
}

/// Every file below a directory (none if it does not exist), sorted.
pub fn files_below(dir: &Path) -> Result<Vec<PathBuf>> {
    let mut out = Vec::new();
    let mut stack = vec![dir.to_path_buf()];
    while let Some(d) = stack.pop() {
        let rd = match std::fs::read_dir(&d) {
            Ok(rd) => rd,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => continue,
            Err(e) => return Err(e.into()),
        };
        for e in rd {
            let e = e?;
            if e.file_type()?.is_dir() {
                stack.push(e.path());
            } else {
                out.push(e.path());
            }
        }
    }
    out.sort();
    Ok(out)
}

/// Whether a barrier record's files are as recorded: its named outputs, the
/// model it made, the class sums, the merged store, and every file of its
/// `outputs` directory, with no file beside them. `Some(why)` names the first
/// that is not (edited, damaged, removed or added).
pub fn barrier_files_changed(root: &Path, dir: &Path, rec: &BarrierRecord) -> Option<String> {
    let mut files: Vec<(String, PathBuf, String)> = rec
        .outputs
        .iter()
        .map(|(n, (p, sha))| (format!("output {n}"), root.join(p), sha.clone()))
        .collect();
    if let Some((o, p, sha)) = &rec.model {
        files.push((format!("the model of order {o}"), root.join(p), sha.clone()));
    }
    files.push((
        "the class sums".into(),
        dir.join("sums.json"),
        rec.sums_sha256.clone(),
    ));
    files.push((
        "the merged store".into(),
        dir.join("store.jsonl"),
        rec.store_sha256.clone(),
    ));
    let Some(listed) = &rec.output_files else {
        return Some(format!(
            "the barrier record of phase {} lists no output files (an older record)",
            rec.phase
        ));
    };
    for (f, sha) in listed {
        files.push((format!("the output file {f}"), root.join(f), sha.clone()));
    }
    for (f, sha) in rec.side_files.iter().flatten() {
        files.push((format!("the file {f}"), root.join(f), sha.clone()));
    }
    for (what, p, sha) in files {
        if sha256_file(&p).ok().as_deref() != Some(sha.as_str()) {
            return Some(format!(
                "{what} of phase {} ({}) does not match its recorded sha256 (damaged, edited or removed)",
                rec.phase,
                p.display()
            ));
        }
    }
    match files_below(&dir.join("outputs")) {
        Ok(present) => {
            for f in present {
                let r = rel(root, &f).display().to_string();
                if !listed.contains_key(&r) {
                    return Some(format!(
                        "the file {r} among the outputs of phase {} was not written by its barrier",
                        rec.phase
                    ));
                }
            }
            None
        }
        Err(e) => Some(format!("the outputs of phase {}: {e:#}", rec.phase)),
    }
}

/// The names of the driver's environment a worker receives (with the
/// prefixes `LC_` and `SYMBOLICA_`, and the configured `workers.pass_env`):
/// what a process needs to run (`PATH`, the locale, the temporary directory),
/// to start a systemd user scope (`XDG_RUNTIME_DIR`,
/// `DBUS_SESSION_BUS_ADDRESS`), the Symbolica licence, and GammaLoop's schema
/// path. Everything else is dropped.
pub const WORKER_ENV: [&str; 15] = [
    "PATH",
    "HOME",
    "USER",
    "LOGNAME",
    "LANG",
    "LANGUAGE",
    "TZ",
    "TMPDIR",
    "XDG_RUNTIME_DIR",
    "DBUS_SESSION_BUS_ADDRESS",
    "LD_LIBRARY_PATH",
    "RAYON_NUM_THREADS",
    "RUST_BACKTRACE",
    "RUST_LOG",
    "GAMMALOOP_SCHEMA_PATH",
];

/// Whether a name of the driver's environment reaches the workers.
pub fn worker_env_allowed(name: &str, pass: &[String]) -> bool {
    WORKER_ENV.contains(&name)
        || name.starts_with("LC_")
        || name.starts_with("SYMBOLICA_")
        || pass.iter().any(|p| p == name)
}

/// The executable a command runs (a path, or looked up in `PATH`).
pub fn resolve_exe(cmd: &str) -> Result<PathBuf> {
    let p = Path::new(cmd);
    if cmd.contains('/') {
        return Ok(p.to_path_buf());
    }
    let path = std::env::var_os("PATH").unwrap_or_default();
    for dir in std::env::split_paths(&path) {
        let c = dir.join(cmd);
        if c.is_file() {
            return Ok(c);
        }
    }
    Err(eyre!("worker command {cmd:?} not found in PATH"))
}

fn log_tail(path: &Path, n: usize) -> String {
    let text = std::fs::read_to_string(path).unwrap_or_default();
    let lines: Vec<&str> = text.lines().collect();
    lines[lines.len().saturating_sub(n)..].join(" | ")
}

/// Runs the driver of one node until every phase is done, the stop rule
/// fires or the drive stops by name.
pub fn drive(registry: &Registry, opts: &DriveOptions) -> Result<DriveEnd> {
    let layout = Layout::new(&opts.run_dir);
    let config_sha = sha256_file(&layout.config())?;
    let cfg = RunConfig::load(&opts.run_dir)?;
    if opts.node >= cfg.run.nodes.max(1) {
        return Err(eyre!(
            "node {} but the run has {} node(s)",
            opts.node,
            cfg.run.nodes
        ));
    }
    let lock = FileLock::try_lock(&layout.node_lock(opts.node))?.ok_or_else(|| {
        eyre!(
            "another driver runs node {} of {}",
            opts.node,
            opts.run_dir.display()
        )
    })?;
    let backend = registry.create(&cfg.backend, &opts.run_dir)?;
    let worker_cmd = match (&opts.worker_cmd, cfg.workers.command.is_empty()) {
        (Some(c), _) => c.clone(),
        (None, false) => cfg.workers.command.clone(),
        (None, true) => vec![
            std::env::current_exe()?.to_string_lossy().into_owned(),
            "worker".into(),
        ],
    };
    let exe = resolve_exe(&worker_cmd[0])?;
    let science = cfg.projection(backend.as_ref())?;
    let (build, proof) = build_and_proof(backend.as_ref(), &science, &exe)?;
    let n_workers = opts.workers.unwrap_or(cfg.workers.per_node).max(1);
    let numa_nodes = crate::numa::choose_nodes(&cfg.workers.numa, cfg.workers.numa_min_free_mb);
    let node_mem_mb = if cfg.limits.node_mem_mb > 0.0 {
        cfg.limits.node_mem_mb
    } else {
        mem_total_mb()
    };
    let (tx, rx) = channel();
    let instance = format!(
        "node{}-pid{}-{}",
        opts.node,
        std::process::id(),
        &sha256_parts(&[format!("{}", now_s())])[..8]
    );
    let mut status = StatusWriter::new(&layout, opts.node, cfg.limits.status_interval_s, n_workers);
    status.set_budget(cfg.run.budget_core_h);
    status.stop_rule_off = cfg.stop_rule.off.clone();
    let mut d = Driver {
        cfg,
        layout,
        node: opts.node,
        instance,
        backend,
        worker_cmd,
        build,
        proof,
        config_sha,
        science,
        n_workers,
        numa_nodes,
        workers: (0..n_workers).map(|_| None).collect(),
        respawn_after: vec![Instant::now(); n_workers],
        last_rss: vec![None; n_workers],
        tx,
        rx,
        node_mem_mb,
        crashes: BTreeMap::new(),
        unfinished: BTreeMap::new(),
        worker_failures: 0,
        item_failures: BTreeMap::new(),
        fatal: None,
        cur_shas: BTreeMap::new(),
        status,
        claim_seq: 0,
        slice: None,
        slot_failures: vec![0; n_workers],
        holds: Holds { began: Some(Instant::now()), ..Holds::default() },
        _lock: lock,
        _registry: registry,
    };
    event(
        &d.layout,
        d.node,
        "drive_start",
        serde_json::json!({"instance": d.instance, "workers": d.n_workers, "numa": d.numa_nodes, "worker_cmd": d.worker_cmd, "build": d.build, "config_sha256": d.config_sha, "stop_rule_off": d.cfg.stop_rule.off}),
    );
    // the build the run is driven with, for readers outside a drive (`merge`)
    write_json_atomic(
        &d.layout.root.join("build.json"),
        &serde_json::json!({"build": d.build, "proof": d.proof, "utc": utc_stamp(), "node": d.node}),
    )?;
    d.release_own_claims()?;
    let removed = crate::fsutil::remove_dead_temps(&d.layout.root);
    if removed > 0 {
        event(
            &d.layout,
            d.node,
            "temporary_files_removed",
            serde_json::json!({"count": removed, "why": "left by processes of this host killed between a write and its rename"}),
        );
    }
    // empty cgroup directories of inactive driver slices (left after worker crashes)
    if d.cfg.workers.memory == "slice"
        && let Some(base) = crate::numa::user_manager_cgroup()
    {
        let removed = crate::numa::sweep_stale_slice_dirs(&base);
        if !removed.is_empty() {
            event(
                &d.layout,
                d.node,
                "stale_slice_dirs_removed",
                serde_json::json!({"count": removed.len(), "slices": removed}),
            );
        }
    }
    // the memory ceiling of the node's workers; set last, so that no early return lies between its
    // creation and its removal below
    if d.cfg.workers.memory == "slice" {
        let name = format!(
            "gammaloop_renorm_{}.slice",
            // one name per run directory and node: a restarted driver reuses it
            &sha256_parts(&[
                d.layout.root.to_string_lossy().into_owned(),
                d.node.to_string()
            ])[..12]
        );
        let max = if d.cfg.workers.group_memory_max_mb > 0.0 {
            d.cfg.workers.group_memory_max_mb
        } else {
            d.cfg.limits.admission_fraction * d.node_mem_mb
        };
        if max < 64.0 {
            return Err(eyre!(
                "the workers' memory ceiling {max:.1} MB (workers.group_memory_max_mb, or limits.admission_fraction x the node's memory) is below 64 MB: refused"
            ));
        }
        crate::numa::set_slice_ceiling(&name, max)?;
        event(
            &d.layout,
            d.node,
            "workers_slice",
            serde_json::json!({"slice": name, "memory_max_mb": max, "oom_score_adj": d.cfg.workers.oom_score_adj, "membind": d.cfg.workers.membind}),
        );
        d.slice = Some(name);
    }
    let end = d.run_phases();
    d.shutdown();
    if let Some(slice) = &d.slice {
        // the workers have exited: the slice and its runtime settings go
        crate::numa::remove_slice(slice);
    }
    let end = end?;
    event(&d.layout, d.node, "drive_end", serde_json::to_value(&end)?);
    Ok(end)
}

impl Driver<'_> {
    /// Claims of this node left by an earlier instance (dead: we hold the
    /// node lock) are released at once.
    fn release_own_claims(&self) -> Result<()> {
        let root = self.layout.root.join("claims");
        let Ok(rd) = std::fs::read_dir(&root) else {
            return Ok(());
        };
        for ph in rd.flatten() {
            for e in std::fs::read_dir(ph.path())?.flatten() {
                let p = e.path();
                if p.extension().is_some_and(|x| x == "claim")
                    && let Ok(c) = read_json::<Claim>(&p)
                    && c.node == self.node
                    && c.instance != self.instance
                {
                    let _ = std::fs::remove_file(&p);
                    event(
                        &self.layout,
                        self.node,
                        "claim_released",
                        serde_json::json!({"item": c.item, "old_instance": c.instance}),
                    );
                }
            }
        }
        Ok(())
    }

    fn failed(&self, phase: &str, reason: String) -> DriveEnd {
        event(
            &self.layout,
            self.node,
            "stopped_by_name",
            serde_json::json!({"phase": phase, "reason": reason}),
        );
        DriveEnd::Failed {
            phase: phase.to_owned(),
            reason,
        }
    }

    /// Looks at the flags and the disk every `every_s` and names each change in an event. A stop is told to the workers
    /// by a file of this drive.
    fn look_at_holds(&mut self, phase: &str) -> Result<()> {
        let h = &self.cfg.holds;
        let flagged = self.holds.stop.as_ref().is_some_and(|w| !w.starts_with(LAST_START));
        if flagged || self.holds.looked.is_some_and(|t| t.elapsed().as_secs_f64() < h.every_s) {
            return Ok(());
        }
        let root = &self.layout.root;
        let stops = root.join("class_stops");
        let unshared = h.shared_class_stops.iter().find_map(|d| crate::packed::unit::share_class_stops(&stops, d).err().map(|e| format!("the class stops of {}: {e:#}", d.display())));
        for e in std::fs::read_dir(&stops).into_iter().flatten() {
            let path = e?.path();
            let Some(class) = path.file_name().and_then(|n| n.to_str()).and_then(|n| n.strip_suffix(".json")) else { continue };
            if !self.holds.classes.contains_key(class) {
                let v: serde_json::Value = read_json(&path)?;
                event(&self.layout, self.node, "class_stopped", serde_json::json!({"phase": phase, "stop": v}));
                let why = format!("class stopped by graph {} of unit {}: {}", v["graph"], v["unit"], v["why"]);
                self.holds.classes.insert(class.to_owned(), why);
            }
        }
        let own = root.join("STOP");
        // a flag is there, or not, or its folder cannot be seen
        let seen = |p: &PathBuf| match p.symlink_metadata() {
            Ok(_) => Ok(true),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound && p.parent().is_some_and(Path::is_dir) => Ok(false),
            Err(e) => Err(format!("the flag {} cannot be looked at: {e}", p.display())),
        };
        let flag = |p: &&PathBuf| seen(p) == Ok(true);
        if let Some(p) = std::iter::once(&own).chain(&h.stop_flags).find(flag) {
            let why = format!("stop flag {}", p.display());
            let told = crate::packed::unit::Drain { reason: why.clone(), drain_s: h.drain_s };
            write_json_atomic(&crate::packed::unit::drain_path(root, &self.instance), &told)?;
            event(&self.layout, self.node, "stop_flag", serde_json::json!({"phase": phase, "reason": why}));
            self.status.hold = Some(why.clone());
            self.holds.stop = Some(why);
            return Ok(());
        }
        if h.last_start_s > 0.0 && self.holds.stop.is_none() && self.holds.began.is_some_and(|t| t.elapsed().as_secs_f64() >= h.last_start_s) {
            let why = format!("{LAST_START}: {} s after the beginning", h.last_start_s);
            event(&self.layout, self.node, "last_start", serde_json::json!({"phase": phase, "reason": why}));
            self.holds.stop = Some(why);
        }
        let wait = h.wait_flags.iter().find(flag).map(|p| format!("wait flag {}", p.display())).or(unshared);
        let wait = wait.or_else(|| h.stop_flags.iter().chain(&h.wait_flags).find_map(|p| seen(p).err()));
        let wait = wait.or_else(|| {
            (h.max_load_5min > 0.0).then(crate::fsutil::load_5min).and_then(|l| match l {
                Ok(l) if l <= h.max_load_5min => None,
                Ok(l) => Some(format!("the 5-minute load is {l:.0}, above {}", h.max_load_5min)),
                Err(e) => Some(format!("the load: {e:#}")),
            })
        });
        let wait = wait.or_else(|| {
            (h.min_available_gib > 0.0).then(crate::fsutil::mem_available_gib).and_then(|g| match g {
                Ok(g) if g >= h.min_available_gib => None,
                Ok(g) => Some(format!("{g:.0} GiB of memory available, below {}", h.min_available_gib)),
                Err(e) => Some(format!("the available memory: {e:#}")),
            })
        });
        let wait = wait.or_else(|| {
            if h.min_free_gb <= 0.0 {
                return None;
            }
            let places = if h.free_disk_of.is_empty() { std::slice::from_ref(root) } else { &h.free_disk_of[..] };
            places.iter().find_map(|p| match crate::fsutil::free_gb(p) {
                Ok(gb) if gb >= h.min_free_gb => None,
                Ok(gb) => Some(format!("{gb:.0} GB free at {}, below {}", p.display(), h.min_free_gb)),
                Err(e) => Some(format!("the free space at {}: {e:#}", p.display())),
            })
        });
        if wait.is_some() != self.holds.wait.is_some() {
            let kind = if wait.is_some() { "held" } else { "released" };
            let reason = wait.as_ref().or(self.holds.wait.as_ref());
            event(&self.layout, self.node, kind, serde_json::json!({"phase": phase, "reason": reason}));
        }
        self.status.hold = wait.clone();
        self.holds.wait = wait;
        self.holds.looked = Some(Instant::now());
        Ok(())
    }

    /// The candidates' keys of start checks that no unit may be started for now: one unit of the key runs and its check
    /// is not there yet. A check that says "not equal" ends the drive.
    fn start_checks(&mut self, checked: &mut BTreeSet<String>) -> Result<BTreeSet<String>> {
        let running: BTreeSet<String> = self
            .workers
            .iter()
            .flatten()
            .filter_map(|w| w.running.as_ref())
            .flat_map(|r| r.item.units.iter().filter_map(|u| u.start_check.clone()))
            .filter(|k| !checked.contains(k))
            .collect();
        let mut held = BTreeSet::new();
        for k in running {
            let path = crate::packed::unit::start_check_path(&self.layout.root, &self.instance, &k);
            if !path.exists() {
                held.insert(k);
                continue;
            }
            let v: serde_json::Value = read_json(&path)?;
            event(&self.layout, self.node, "start_check", serde_json::json!({"key": k, "equal": v["equal"], "unit": v["unit"]}));
            if v["equal"] == true {
                checked.insert(k);
            } else {
                self.fatal.get_or_insert(format!("start check {k}: the engine's settings are not the plan's ({})", path.display()));
                held.insert(k);
            }
        }
        Ok(held)
    }

    /// `config.toml` as when the drive started?
    fn config_changed(&self) -> Option<String> {
        match sha256_file(&self.layout.config()) {
            Ok(s) if s == self.config_sha => None,
            _ => Some(format!(
                "{} changed during the drive",
                self.layout.config().display()
            )),
        }
    }

    /// The inputs a phase ran with, as they are now.
    fn inputs_changed(
        &self,
        inputs: &BTreeMap<String, PathBuf>,
        shas: &BTreeMap<String, String>,
    ) -> Option<String> {
        for (name, want) in shas {
            let now = inputs.get(name).and_then(|p| sha256_file(p).ok());
            if now.as_deref() != Some(want.as_str()) {
                return Some(format!(
                    "input {name:?} ({}) changed during the drive",
                    inputs
                        .get(name)
                        .map(|p| p.display().to_string())
                        .unwrap_or_default()
                ));
            }
        }
        None
    }

    fn run_phases(&mut self) -> Result<DriveEnd> {
        let phases = self.backend.phases()?;
        let ids: BTreeSet<&String> = phases.iter().map(|p| &p.id).collect();
        for p in &phases {
            for dep in &p.deps {
                if !ids.contains(dep) {
                    return Err(eyre!("phase {} depends on unknown phase {dep}", p.id));
                }
            }
        }
        let mut passed: BTreeMap<String, BarrierRecord> = BTreeMap::new();
        // phase -> (inputs, their sha256, plan hash) as the phase ran
        let mut ran: Vec<PhaseRan> = Vec::new();
        let mut strata_seen: BTreeSet<String> = BTreeSet::new();
        for (i, phase) in phases.iter().enumerate() {
            for dep in &phase.deps {
                if !passed.contains_key(dep) {
                    return Err(eyre!("phase {} is listed before its dep {dep}", phase.id));
                }
            }
            let inputs = self.inputs_for(phase, &passed)?;
            for pi in &phase.plan_inputs {
                if !inputs.contains_key(pi) {
                    return Ok(self.failed(
                        &phase.id,
                        format!("plan input {pi:?} of phase {} is not a run input", phase.id),
                    ));
                }
            }
            let shas = input_shas(&inputs)?;
            let manifest = plan_manifest(
                self.backend.as_ref(),
                &self.cfg,
                &self.layout,
                phase,
                &inputs,
                &self.build,
                &self.science,
                self.node,
            )?;
            if manifest.header.classes.is_empty() {
                return Ok(self.failed(
                    &phase.id,
                    format!(
                        "phase {} has no class (the back-end's classes() is empty): refused",
                        phase.id
                    ),
                ));
            }
            // the stop rule, fail closed: every stratum has a share or an exemption

            if self.cfg.stop_rule.off.is_none() {
                let strata: BTreeSet<&String> =
                    manifest.chunks.iter().map(|c| &c.stratum).collect();
                for s in &strata {
                    if !self.cfg.stop_rule.budget_s.contains_key(*s)
                        && !self.cfg.stop_rule.exempt.contains_key(*s)
                    {
                        return Ok(self.failed(
                            &phase.id,
                            format!(
                                "stratum {s:?} of phase {} has no budget share in [stop_rule] budget_s and no exemption (or set [stop_rule] off = \"<reason>\")",
                                phase.id
                            ),
                        ));
                    }
                }
                strata_seen.extend(strata.into_iter().cloned());
            }
            self.cur_shas = shas.clone();
            let end = self.run_phase(phase, &manifest, &inputs, &shas, &passed)?;
            if let Some(end) = end {
                return Ok(end);
            }
            if let Some(why) = self
                .config_changed()
                .or_else(|| self.inputs_changed(&inputs, &shas))
            {
                return Ok(self.failed(&phase.id, why));
            }
            let last_of_order = phases.get(i + 1).is_none_or(|n| n.order != phase.order);
            let later_order = phases.iter().any(|n| n.order > phase.order);
            match self.barrier(
                phase,
                &manifest,
                &inputs,
                &shas,
                last_of_order && later_order,
            )? {
                Ok(rec) => {
                    passed.insert(phase.id.clone(), rec);
                }
                Err(end) => return Ok(end),
            }
            ran.push((
                phase.id.clone(),
                inputs,
                shas,
                manifest.header.plan_hash.clone(),
            ));
        }
        // before reporting anything: the inputs every phase ran with, and its
        // plan, are still those of now
        if let Some(why) = self.config_changed() {
            return Ok(self.failed("", why));
        }
        for (pid, inputs, shas, plan_hash) in &ran {
            if let Some(why) = self.inputs_changed(inputs, shas) {
                return Ok(self.failed(pid, why));
            }
            // what the phase's barrier wrote and relied on, as recorded
            if let Some(rec) = passed.get(pid)
                && let Some(why) =
                    barrier_files_changed(&self.layout.root, &self.layout.merged_dir(pid), rec)
            {
                return Ok(self.failed(pid, why));
            }
            let phase = phases.iter().find(|p| &p.id == pid).expect("ran");
            let now = plan_hash_of(
                self.backend.as_ref(),
                &self.science,
                &self.layout,
                phase,
                inputs,
                &self.build,
            )?;
            if &now != plan_hash {
                return Ok(self.failed(
                    pid,
                    format!("the plan inputs of phase {pid} changed during the drive"),
                ));
            }
        }
        let unknown: Vec<&String> = self
            .cfg
            .stop_rule
            .budget_s
            .keys()
            .chain(self.cfg.stop_rule.exempt.keys())
            .filter(|k| !strata_seen.contains(*k))
            .collect();
        if !unknown.is_empty() && self.cfg.stop_rule.off.is_none() {
            event(
                &self.layout,
                self.node,
                "stop_rule_unknown_strata",
                serde_json::json!({"strata": unknown}),
            );
        }
        // an attempt whose included units have no good result is unfinished, with the units and reasons
        let units: Vec<UnfinishedUnit> = self.unfinished.values().flatten().cloned().collect();
        if !units.is_empty() {
            event(
                &self.layout,
                self.node,
                "unfinished",
                serde_json::json!({"units": units}),
            );
            return Ok(DriveEnd::Unfinished { units });
        }
        Ok(DriveEnd::Complete)
    }

    /// Configured inputs, the outputs and merged stores of passed barriers,
    /// and the model of the phase's order.
    fn inputs_for(
        &self,
        phase: &PhaseSpec,
        passed: &BTreeMap<String, BarrierRecord>,
    ) -> Result<BTreeMap<String, PathBuf>> {
        let mut inputs = self.cfg.resolved_inputs(&self.layout.root);
        for (pid, rec) in passed {
            for (name, (path, _)) in &rec.outputs {
                inputs.insert(name.clone(), self.layout.root.join(path));
            }
            inputs.insert(
                format!("{pid}.store"),
                self.layout.merged_dir(pid).join("store.jsonl"),
            );
        }
        if phase.order >= 2 {
            let m = self.layout.model(phase.order);
            if m.exists() {
                inputs.insert("model".into(), m);
            }
        }
        Ok(inputs)
    }

    fn model_of(&self, order: u32) -> Result<Option<(PathBuf, String)>> {
        let m = self.layout.model(order);
        if order >= 2 && m.exists() {
            let sha = sha256_file(&m)?;
            return Ok(Some((m, sha)));
        }
        Ok(None)
    }

    fn spawn_worker(&mut self, idx: usize) -> Result<()> {
        let mut argv = match &self.slice {
            Some(slice) => crate::numa::scope_prefix(slice),
            None => Vec::new(),
        };
        argv.extend(crate::numa::bind_prefix(
            &self.cfg.workers.numactl,
            &self.numa_nodes,
            idx,
            self.cfg.workers.membind == "strict",
        ));
        argv.extend(self.worker_cmd.iter().cloned());
        argv.extend([
            "--run".to_owned(),
            // the root's very bytes, or a refusal (never a lossy spelling: the worker would open another path)
            self.layout
                .root
                .to_str()
                .ok_or_else(|| {
                    eyre!(
                        "REFUSED [RootForm] the run's root {} is not UTF-8: a worker's argument cannot carry it \
                         unchanged",
                        self.layout.root.display()
                    )
                })?
                .to_owned(),
            "--node".to_owned(),
            self.node.to_string(),
            "--worker".to_owned(),
            idx.to_string(),
        ]);
        let log = self.layout.worker_log(self.node, idx);
        crate::fsutil::ensure_parent(&log)?;
        let logf = std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(&log)?;
        let mut cmd = Command::new(&argv[0]);
        // a cleared environment: the allow-list, the configured names, then [workers.env]
        // (nothing of the caller's shell, e.g. allocator settings of a timing run)
        cmd.env_clear();
        for (k, v) in std::env::vars_os() {
            if worker_env_allowed(&k.to_string_lossy(), &self.cfg.workers.pass_env) {
                cmd.env(k, v);
            }
        }
        cmd.args(&argv[1..])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::from(logf))
            .envs(self.cfg.workers.env.iter())
            .env(
                "GAMMALOOP_RENORM_OOM_SCORE_ADJ",
                self.cfg.workers.oom_score_adj.to_string(),
            )
            .env(
                "GAMMALOOP_RENORM_DRIVER_PID",
                std::process::id().to_string(),
            )
            .env(crate::packed::unit::DRIVE_ENV, &self.instance);
        // nothing a worker writes leaves the run directory
        if std::env::var_os("GAMMALOOP_SCHEMA_PATH").is_none() {
            cmd.env("GAMMALOOP_SCHEMA_PATH", self.layout.root.join("schemas"));
        }
        let mut child = match cmd.spawn() {
            Ok(c) => c,
            Err(e) => {
                self.worker_failure(idx, format!("spawning {argv:?}: {e}"));
                return Ok(());
            }
        };
        let stdin = child.stdin.take().ok_or_else(|| eyre!("no stdin"))?;
        let stdout = child.stdout.take().ok_or_else(|| eyre!("no stdout"))?;
        let tx = self.tx.clone();
        std::thread::spawn(move || {
            for line in BufReader::new(stdout).lines() {
                let Ok(line) = line else { break };
                match serde_json::from_str::<FromWorker>(&line) {
                    Ok(m) => {
                        if tx.send(Ev::Msg(idx, m)).is_err() {
                            return;
                        }
                    }
                    Err(e) => eprintln!("gammaloop-renorm: worker {idx}: bad line {line:?}: {e}"),
                }
            }
            let _ = tx.send(Ev::Eof(idx));
        });
        let pid = child.id();
        event(
            &self.layout,
            self.node,
            "worker_start",
            serde_json::json!({"worker": idx, "pid": pid, "argv": argv}),
        );
        self.workers[idx] = Some(WorkerProc {
            idx,
            child,
            stdin,
            pid,
            started: Instant::now(),
            ready: false,
            running: None,
            killed_for: None,
        });
        Ok(())
    }

    /// A worker failed without a unit (cannot start, an I/O error): back off,
    /// and stop by name after `max_worker_failures` in a row.
    fn worker_failure(&mut self, idx: usize, what: String) {
        if self.holds.stop.is_some() {
            // the drive is ending: a worker that gives its unit back is no failure
            event(&self.layout, self.node, "worker_drained", serde_json::json!({"worker": idx, "what": what}));
            return;
        }
        self.worker_failures += 1;
        self.slot_failures[idx] += 1;
        // the node's failures in a row, or one slot's failures since its
        // last finished unit (a broken slot beside healthy ones)
        let n = self.worker_failures.max(self.slot_failures[idx]);
        let backoff = (0.25 * 2f64.powi(n as i32 - 1)).min(10.0);
        self.respawn_after[idx] = Instant::now() + Duration::from_secs_f64(backoff);
        let tail = log_tail(&self.layout.worker_log(self.node, idx), 3);
        event(
            &self.layout,
            self.node,
            "worker_failure",
            serde_json::json!({"worker": idx, "count": n, "what": what, "log_tail": tail, "backoff_s": backoff}),
        );
        if n >= self.cfg.limits.max_worker_failures.max(1) && self.fatal.is_none() {
            self.fatal = Some(format!(
                "{n} worker failures without a unit (in a row on the node, or since the last finished unit of worker slot {idx}; the last: {what}; worker log: {tail})"
            ));
        }
    }

    /// An item ended without a result that could be kept, by no fault of a unit: other items may go on well beside it, so
    /// the same number of tries bounds each item by itself.
    fn item_failure(&mut self, item: &str, what: &str) {
        if self.holds.stop.is_some() {
            return;
        }
        let n = self.item_failures.entry(item.to_owned()).or_default();
        *n += 1;
        if *n >= self.cfg.limits.max_worker_failures.max(1) && self.fatal.is_none() {
            self.fatal = Some(format!("item {item}: {n} tries without a result that could be kept (the last: {what})"));
        }
    }

    /// Lets the idle workers end; a later item starts new ones.
    fn end_idle_workers(&mut self, why: &str) {
        for w in self.workers.iter_mut().flatten().filter(|w| w.ready && w.running.is_none() && w.killed_for.is_none()) {
            w.killed_for = Some(why.to_owned());
            if writeln!(w.stdin, "{}", serde_json::to_string(&ToWorker::Exit).unwrap_or_default()).is_err() {
                let _ = w.child.kill();
            }
        }
    }

    fn kill_worker(&mut self, idx: usize, why: &str) {
        if let Some(w) = self.workers[idx].as_mut() {
            w.killed_for = Some(why.to_owned());
            let _ = w.child.kill();
        }
    }

    fn shutdown(&mut self) {
        for w in self.workers.iter_mut().flatten() {
            let _ = writeln!(
                w.stdin,
                "{}",
                serde_json::to_string(&ToWorker::Exit).unwrap_or_default()
            );
        }
        let t0 = Instant::now();
        for w in self.workers.iter_mut().flatten() {
            loop {
                match w.child.try_wait() {
                    Ok(Some(_)) => break,
                    _ if t0.elapsed() > Duration::from_secs(5) => {
                        let _ = w.child.kill();
                        let _ = w.child.wait();
                        break;
                    }
                    _ => std::thread::sleep(Duration::from_millis(20)),
                }
            }
        }
        for w in self.workers.iter().flatten() {
            if let Some(r) = &w.running {
                remove_claim_if_mine(&r.claim, &r.token);
            }
        }
    }

    fn try_claim(&mut self, phase: &str, item: &Item) -> Result<Option<(PathBuf, String)>> {
        let path = self.layout.claim(phase, &item.id);
        self.claim_seq += 1;
        let token = format!("{}-{}", self.instance, self.claim_seq);
        let claim = Claim {
            node: self.node,
            instance: self.instance.clone(),
            token: token.clone(),
            item: item.id.clone(),
            predicted_s: item.predicted_s,
            utc: utc_stamp(),
        };
        let text = serde_json::to_string(&claim)? + "\n";
        if create_exclusive(&path, text.as_bytes())? {
            return Ok(Some((path, token)));
        }
        // stale? (heartbeat older than stale_factor x predicted, at least stale_min_s)
        let limit =
            (self.cfg.limits.stale_factor * item.predicted_s).max(self.cfg.limits.stale_min_s);
        let Some(age) = age_s(&path) else {
            return Ok(None);
        };
        if age <= limit {
            return Ok(None);
        }
        let Ok(old) = read_json::<Claim>(&path) else {
            return Ok(None);
        };
        // take it aside under a name of our own, then check it is the claim
        // judged stale (another reclaimer may have replaced it meanwhile)
        let aside = path.with_extension(format!("stale.{token}"));
        if std::fs::rename(&path, &aside).is_err() {
            return Ok(None);
        }
        let taken: Option<Claim> = read_json(&aside).ok();
        let still_stale = age_s(&aside).is_some_and(|a| a > limit);
        if taken.as_ref().map(|c| &c.token) != Some(&old.token) || !still_stale {
            // not the stale one: put it back (never over an existing claim)
            let _ = std::fs::hard_link(&aside, &path);
            let _ = std::fs::remove_file(&aside);
            return Ok(None);
        }
        let _ = std::fs::remove_file(&aside);
        event(
            &self.layout,
            self.node,
            "claim_reclaimed",
            serde_json::json!({"phase": phase, "item": item.id, "age_s": age, "limit_s": limit, "old": old.instance}),
        );
        if create_exclusive(&path, text.as_bytes())? {
            return Ok(Some((path, token)));
        }
        Ok(None)
    }

    fn item_msg(
        &self,
        phase: &PhaseSpec,
        item: &Item,
        inputs: &BTreeMap<String, PathBuf>,
        idx: usize,
        expected: Proof,
    ) -> Result<ItemMsg> {
        // the merged stores the item's units declare, nothing else
        let mut merged: Vec<PathBuf> = item
            .units
            .iter()
            .flat_map(|u| u.inputs.iter())
            .filter(|n| n.ends_with(".store"))
            .filter_map(|n| inputs.get(n).cloned())
            .collect();
        merged.sort();
        merged.dedup();
        Ok(ItemMsg {
            phase: phase.id.clone(),
            order: phase.order,
            item: item.id.clone(),
            chunk: item.chunk.clone(),
            class: item.class.clone(),
            units: item.units.clone(),
            deferred: item.deferred.clone(),
            input_hash: item.input_hash.clone(),
            build: self.build.clone(),
            result_path: item.result_path.clone(),
            spill_path: item.spill_path.clone(),
            model: self.model_of(phase.order)?,
            inputs: inputs.clone(),
            merged_stores: merged,
            segment: self.layout.store_segment(&phase.id, self.node, idx),
            expected,
            config_sha256: self.config_sha.clone(),
        })
    }

    fn unit_limit_s(&self, item: &Item, unit: &str) -> f64 {
        if item.lane == Lane::Heavy {
            return self.cfg.limits.heavy_time_limit_s;
        }
        let pred = item
            .units
            .iter()
            .find(|u| u.id == unit)
            .map(|u| u.predicted_s)
            .unwrap_or(0.0);
        let median = self
            .cfg
            .limits
            .pilot_median_s
            .get(&item.stratum)
            .copied()
            .unwrap_or(pred);
        (self.cfg.limits.watchdog_factor * median).max(self.cfg.limits.watchdog_floor_s)
    }

    /// The memory guard of an item: its lane's, or the largest ceiling of
    /// its units from their measured peaks (the plan's) or, for a unit planned
    /// alone, the admission's `unknown_rss_mb` (operations), if that is larger.
    fn rss_guard(&self, item: &Item) -> f64 {
        let lane = match item.lane {
            Lane::Normal => self.cfg.limits.rss_guard_mb,
            Lane::Heavy => self.cfg.limits.heavy_rss_guard_mb,
        };
        item.units
            .iter()
            .filter_map(|u| {
                if u.alone {
                    Some(self.cfg.admission.unknown_rss_mb)
                } else {
                    u.rss_ceiling_mb
                }
            })
            .fold(lane, f64::max)
    }

    /// The NUMA domain of a worker slot (`None` without binding).
    fn domain_of(&self, idx: usize) -> Option<u32> {
        if self.numa_nodes.is_empty() {
            None
        } else {
            Some(self.numa_nodes[idx % self.numa_nodes.len()])
        }
    }

    fn domain_admit_mb(&self, d: u32) -> f64 {
        let total = if self.cfg.limits.domain_mem_mb > 0.0 {
            self.cfg.limits.domain_mem_mb
        } else {
            crate::numa::node_total_mb(Path::new("/sys/devices/system/node"), d)
                .unwrap_or(self.node_mem_mb)
        };
        self.cfg.limits.admission_fraction * total
    }

    /// The memory an item is admitted with: its prediction, or the largest RSS measured for its
    /// stratum if that is larger. An item whose units all sit at the unknown reservation (`alone`:
    /// no measurement when the phase was planned) is admitted at the admission's reservation only
    /// until its stratum has a measured unit in this run; then at the stratum's largest measured
    /// peak with the admission's margin (otherwise this run's measurements never lower the
    /// reservation and the configured worker count is never reached). The stratum's peak rises with
    /// every finished unit (never a killed one); the guards (lane, unit ceiling) are unchanged.
    fn effective_rss(
        tracker: &crate::status::Tracker,
        it: &Item,
        admission: &crate::config::AdmissionSection,
    ) -> f64 {
        let measured = if admission.reserve == "mean" {
            tracker.stratum_mean_mb(&it.stratum).map(|m| m * admission.rss_margin)
        } else {
            tracker.stratum_peak_mb(&it.stratum)
        };
        if admission.reserve == "mean" && it.units.iter().all(|u| u.alone) && let Some(m) = measured {
            return m; // the margin is in it
        }
        admission_mb(
            measured,
            it.predicted_rss_mb,
            !it.units.is_empty() && it.units.iter().all(|u| u.alone),
            admission,
        )
    }

    /// Memory in use on the node (or one domain): each worker's measured
    /// resident memory, and for a running item at least its effective RSS.
    fn used_mb(&self, tracker: &crate::status::Tracker, domain: Option<Option<u32>>) -> f64 {
        let mut sum = 0.0;
        for (i, w) in self.workers.iter().enumerate() {
            let Some(w) = w else { continue };
            if let Some(d) = domain
                && self.domain_of(i) != d
            {
                continue;
            }
            let measured = self.last_rss[i].unwrap_or(0.0);
            sum += match &w.running {
                Some(r) => measured.max(Self::effective_rss(
                    tracker,
                    &r.item,
                    &self.cfg.admission,
                )),
                None => measured,
            };
        }
        sum
    }

    /// Runs the items of a phase. `Ok(None)`: complete; `Ok(Some(end))`:
    /// stopped or failed.
    fn run_phase(
        &mut self,
        phase: &PhaseSpec,
        manifest: &Manifest,
        inputs: &BTreeMap<String, PathBuf>,
        shas: &BTreeMap<String, String>,
        _passed: &BTreeMap<String, BarrierRecord>,
    ) -> Result<Option<DriveEnd>> {
        let science_text = self.science.text.clone();
        let build = self.build.clone();
        let admit_mb = self.cfg.limits.admission_fraction * self.node_mem_mb;
        let proof = self.proof.clone();
        let mut cache = VerifyCache::default();
        let mut last_scan = Instant::now() - Duration::from_secs(3600);
        // a scan reads the state of every unit: at most a tenth of the time goes into scans unless one is needed now
        let mut scan_pause = Duration::ZERO;
        let mut must_scan = true;
        let mut finished: BTreeSet<String> = BTreeSet::new();
        let mut checked: BTreeSet<String> = BTreeSet::new();
        let mut last_heartbeat = Instant::now();
        let mut last_rss = Instant::now() - Duration::from_secs(3600);
        let mut items: Vec<Item> = Vec::new();
        let mut complete = false;
        let mut stopped: BTreeSet<String> = BTreeSet::new();
        let mut dirty = true;
        let mut reported_foreign: BTreeSet<PathBuf> = BTreeSet::new();
        let mut tracker = crate::status::Tracker::new(&self.layout, &phase.id, manifest);
        self.status.set_phase(&phase.id, manifest);
        self.load_crashes(&phase.id);
        if self.cfg.holds.attempts_arrive {
            self.holds.not_home = self.backend.not_home(inputs)?;
            event(&self.layout, self.node, "not_home", serde_json::json!({"phase": phase.id, "units": self.holds.not_home}));
        }
        loop {
            // 1. events from workers
            while let Ok(ev) = self.rx.try_recv() {
                match self.handle(ev, phase)? {
                    Seen::Nothing => {}
                    Seen::Finished(item) => {
                        finished.extend(item);
                        dirty = true;
                    }
                    Seen::Changed => must_scan = true,
                }
            }
            if let Some(why) = self.fatal.take() {
                self.status.write_now(&self.layout, Some(&tracker))?;
                return Ok(Some(self.failed(&phase.id, why)));
            }
            self.look_at_holds(&phase.id)?;
            // nothing left that this node could start: what remains is decided by a scan
            must_scan |= dirty && items.iter().all(|i| finished.contains(&i.id));
            // 2. rescan the files (own completions as soon as the pause allows, others' every second)
            let pause = if dirty { scan_pause } else { scan_pause.max(Duration::from_millis(1000)) };
            if must_scan || last_scan.elapsed() > pause {
                let scan_start = Instant::now();
                if let Some(why) = self.config_changed() {
                    return Ok(Some(self.failed(&phase.id, why)));
                }
                let ctx = PhaseCtx {
                    layout: &self.layout,
                    phase: &phase.id,
                    manifest,
                    build: &build,
                    science_text: &science_text,
                    shas,
                    rss_guard_mb: self.cfg.limits.rss_guard_mb,
                    proof: &proof,
                    delete_corrupt: true,
                };
                let s = scan(&ctx, &mut cache, None)?;
                for c in &s.corrupt {
                    event(
                        &self.layout,
                        self.node,
                        "corrupt_result",
                        serde_json::json!({"phase": phase.id, "path": c}),
                    );
                }
                for f in cache.foreign.difference(&reported_foreign.clone()) {
                    event(
                        &self.layout,
                        self.node,
                        "foreign_result",
                        serde_json::json!({"phase": phase.id, "path": f, "why": "its proof (build, executable, configuration or inputs) is not the run's: recomputed"}),
                    );
                    reported_foreign.insert(f.clone());
                }
                complete = s.complete;
                stopped = s.stopped_strata.clone();
                items = s.items;
                tracker.refresh()?;
                self.status
                    .update_from_scan(s.heavy_marks, s.quarantined.len(), &stopped);
                last_scan = Instant::now();
                scan_pause = 10 * scan_start.elapsed();
                (dirty, must_scan) = (false, false);
                finished.clear();
                // the stop rule, on all nodes' records
                for st in tracker.check_stop_rule(&self.cfg.stop_rule) {
                    if self.cfg.stop_rule.off.is_some() {
                        break;
                    }
                    if create_exclusive(
                        &self.layout.stop(&phase.id, &st.stratum),
                        (serde_json::to_string_pretty(&st)? + "\n").as_bytes(),
                    )? {
                        event(
                            &self.layout,
                            self.node,
                            "stop_rule",
                            serde_json::to_value(&st)?,
                        );
                    }
                    stopped.insert(st.stratum.clone());
                }
                // once a stratum is stopped, the units scheduled last are dropped first
                if !stopped.is_empty() {
                    let last: BTreeSet<String> = items
                        .iter()
                        .filter(|i| i.priority == 2 && !stopped.contains(&i.stratum))
                        .map(|i| i.stratum.clone())
                        .collect();
                    for st in last {
                        let v = serde_json::json!({"phase": phase.id, "stratum": st, "reason": "units scheduled last are dropped first once the stop rule fired", "utc": utc_stamp()});
                        if create_exclusive(
                            &self.layout.stop(&phase.id, &st),
                            (serde_json::to_string_pretty(&v)? + "\n").as_bytes(),
                        )? {
                            event(&self.layout, self.node, "dropped_last", v);
                        }
                        stopped.insert(st);
                    }
                }
            }
            let running_ids: BTreeSet<String> = self
                .workers
                .iter()
                .flatten()
                .filter_map(|w| w.running.as_ref().map(|r| r.item.id.clone()))
                .collect();
            let n_running = running_ids.len();
            if complete && n_running == 0 {
                self.status.write_now(&self.layout, Some(&tracker))?;
                return Ok(None);
            }
            if let Some(reason) = self.holds.stop.clone()
                && n_running == 0
            {
                self.status.write_now(&self.layout, Some(&tracker))?;
                return Ok(Some(DriveEnd::Paused { phase: phase.id.clone(), reason }));
            }
            // what is left waits for attempts on their way: the next drive looks again
            if n_running == 0 && !self.holds.not_home.is_empty() {
                let away = |id: &String| self.holds.not_home.contains_key(id);
                let left: Vec<&Item> = items.iter().filter(|i| !finished.contains(&i.id) && !stopped.contains(&i.stratum)).collect();
                if !left.is_empty() && left.iter().all(|i| i.units.iter().any(|u| away(&u.id) || u.after.iter().any(away))) {
                    let units = left.iter().flat_map(|i| &i.units).filter(|u| away(&u.id)).count();
                    self.status.write_now(&self.layout, Some(&tracker))?;
                    return Ok(Some(DriveEnd::Paused { phase: phase.id.clone(), reason: format!("{units} units wait for their attempts (holds.attempts_arrive)") }));
                }
            }
            // 3. heartbeat (own claims only), watchdog, RSS sampling and guard
            if last_heartbeat.elapsed().as_secs_f64() >= self.cfg.limits.heartbeat_s {
                let mut lost = Vec::new();
                for w in self.workers.iter_mut().flatten() {
                    if let Some(r) = w.running.as_mut() {
                        let mine = read_json::<Claim>(&r.claim)
                            .map(|c| c.token == r.token)
                            .unwrap_or(false);
                        if mine {
                            let _ = touch(&r.claim);
                        } else if !r.claim_lost {
                            r.claim_lost = true;
                            lost.push(r.item.id.clone());
                        }
                    }
                }
                for item in lost {
                    event(
                        &self.layout,
                        self.node,
                        "claim_lost",
                        serde_json::json!({"phase": phase.id, "item": item}),
                    );
                }
                last_heartbeat = Instant::now();
            }
            let sample_rss = last_rss.elapsed().as_secs_f64() >= self.cfg.limits.rss_sample_s;
            if sample_rss {
                let mut total = 0.0;
                for i in 0..self.n_workers {
                    let r = self.workers[i].as_ref().and_then(|w| worker_rss_mb(w.pid));
                    // a worker that is being ended keeps the sample for which it is: what is left of it says nothing
                    let ending = self.workers[i].as_ref().is_some_and(|w| w.killed_for.is_some());
                    if !ending || self.last_rss[i].is_none() {
                        self.last_rss[i] = r;
                    }
                    total += r.unwrap_or(0.0);
                    tracker.observe_rss(r.unwrap_or(0.0));
                }
                tracker.max_node_rss_mb = tracker.max_node_rss_mb.max(total);
                last_rss = Instant::now();
            }
            let mut to_kill: Vec<(usize, String)> = Vec::new();
            for w in self.workers.iter().flatten() {
                let Some(r) = &w.running else { continue };
                if w.killed_for.is_some() {
                    continue;
                }
                if let Some((u, t)) = &r.unit {
                    let lim = self.unit_limit_s(&r.item, u);
                    if t.elapsed().as_secs_f64() > lim {
                        to_kill.push((w.idx, format!("watchdog: unit {u} over {lim:.1} s")));
                        continue;
                    }
                }
                // the guard bounds a UNIT in flight; an opening or idle worker, the workers' slice alone
                if sample_rss && r.unit.is_some() && let Some(rss) = self.last_rss[w.idx] {
                    let guard = self.rss_guard(&r.item);
                    if rss > guard {
                        to_kill.push((
                            w.idx,
                            format!("rss: {rss:.0} MB over the guard {guard:.0} MB"),
                        ));
                    }
                }
            }
            for (idx, why) in to_kill {
                self.kill_worker(idx, &why);
            }
            // 4. schedule
            let now = Instant::now();
            let idle: Vec<usize> = (0..self.n_workers)
                .filter(|i| match &self.workers[*i] {
                    Some(w) => w.running.is_none() && w.killed_for.is_none(),
                    None => self.respawn_after[*i] <= now,
                })
                .collect();
            // the units of a stopped class that do not run are taken out, each with the reason
            let out: Vec<(&Item, String)> = items
                .iter()
                .filter(|i| !running_ids.contains(&i.id) && !finished.contains(&i.id))
                .filter_map(|i| Some((i, i.units.iter().find_map(|u| self.holds.classes.get(&u.class))?.clone())))
                .collect();
            for (it, why) in out {
                if it.kind == ItemKind::Diagnose {
                    // its unit has a result, and no mark would end the wait for the diagnosis: that is ended by name
                    let text = format!("not made: {why}");
                    crate::fsutil::write_json_atomic(&it.result_path, &serde_json::json!({"unit": it.units[0].id, "agree": false, "diagnosis": text}))?;
                } else {
                    self.mark_units(phase, it, "quarantine", "quarantined", &why)?;
                }
                must_scan = true;
            }
            let mut claimed_any = false;
            let held = self.holds.stop.is_some() || self.holds.wait.is_some() || self.fatal.is_some();
            if !idle.is_empty() && !held {
                let nodes = self.cfg.run.nodes.max(1);
                let mut held_checks = self.start_checks(&mut checked)?;
                // the units without a result, if any candidate waits for one
                let unfinished: BTreeSet<&str> = if items.iter().any(|i| i.units.iter().any(|u| !u.after.is_empty())) {
                    let left = items.iter().filter(|i| i.kind != ItemKind::Diagnose && !finished.contains(&i.id));
                    left.flat_map(|i| i.units.iter().map(|u| u.id.as_str())).collect()
                } else {
                    BTreeSet::new()
                };
                let (classes, not_home) = (&self.holds.classes, &self.holds.not_home);
                let ready = |i: &Item| {
                    i.units.iter().all(|u| !classes.contains_key(&u.class) && !not_home.contains_key(&u.id) && u.after.iter().all(|a| !unfinished.contains(a.as_str())))
                };
                let mut candidates: Vec<&Item> = items
                    .iter()
                    .filter(|i| !running_ids.contains(&i.id) && !finished.contains(&i.id) && !stopped.contains(&i.stratum) && ready(i))
                    .collect();
                // own half first (stable: keeps the scheduling order inside each half)
                candidates.sort_by_key(|i| {
                    (home_node(&i.chunk, nodes) != self.node && i.kind != ItemKind::Diagnose) as u8
                });
                let mut free_slots = idle;
                let mut running_strata: BTreeSet<String> = self
                    .workers
                    .iter()
                    .flatten()
                    .filter_map(|w| w.running.as_ref().map(|r| r.item.stratum.clone()))
                    .collect();
                let mut used = self.used_mb(&tracker, None);
                // reservations that did not fit: what is in use only grows in this pass
                let mut too_large = f64::INFINITY;
                // the most one item may ever reserve: a slot's domain, where there are domains, is less than the node
                let most = (0..self.n_workers)
                    .map(|i| self.domain_of(i).map_or(admit_mb, |d| self.domain_admit_mb(d).min(admit_mb)))
                    .fold(0.0, f64::max);
                for it in candidates {
                    // a start check may have ended the drive
                    if free_slots.is_empty() || self.fatal.is_some() {
                        break;
                    }
                    let eff = Self::effective_rss(&tracker, it, &self.cfg.admission);
                    if eff >= too_large || it.units.iter().any(|u| u.start_check.as_ref().is_some_and(|k| held_checks.contains(k))) {
                        continue;
                    }
                    // a stratum without a measured RSS runs one pilot at a time (unless means are reserved: a mean
                    // needs no pilot, the guard of each unit holds the excess)
                    if self.cfg.admission.reserve != "mean"
                        && tracker.stratum_peak_mb(&it.stratum).is_none()
                        && running_strata.contains(&it.stratum)
                    {
                        continue;
                    }
                    // admission by memory: the node, then the slot's NUMA domain
                    let none_running = self.workers.iter().flatten().all(|w| w.running.is_none());
                    if none_running && eff > most {
                        // can never be admitted on this node: named, never a wait
                        self.refuse_admission(phase, it, eff, most)?;
                        must_scan = true;
                        continue;
                    }
                    if used + eff > admit_mb {
                        too_large = too_large.min(eff);
                        continue;
                    }
                    let Some(pos) = free_slots.iter().position(|&i| match self.domain_of(i) {
                        None => true,
                        Some(d) => {
                            let dom_used = self.used_mb(&tracker, Some(Some(d)));
                            let dom_admit = self.domain_admit_mb(d);
                            dom_used + eff <= dom_admit || (dom_used <= 0.0 && eff <= dom_admit)
                        }
                    }) else {
                        too_large = too_large.min(eff);
                        continue;
                    };
                    let idx = free_slots[pos];
                    // the flags as they are before each start
                    self.holds.looked = None;
                    self.look_at_holds(&phase.id)?;
                    if self.holds.stop.is_some() || self.holds.wait.is_some() {
                        break;
                    }
                    if it.units.iter().any(|u| self.holds.classes.contains_key(&u.class)) {
                        continue;
                    }
                    let Some((claim, token)) = self.try_claim(&phase.id, it)? else {
                        continue;
                    };
                    // re-check after the claim: another node may have finished it
                    let done_elsewhere = if it.kind == ItemKind::Diagnose {
                        it.result_path.exists()
                    } else {
                        let want = self.expected_proof(it, shas);
                        let ids: Vec<String> = it.units.iter().map(|u| u.id.clone()).collect();
                        // the same rule as the scan: this item's units, this proof
                        crate::chunkfile::read_result(&it.result_path, Some(&it.input_hash))
                            .is_ok_and(|f| {
                                f.header.proof == want
                                    && f.header.units == ids
                                    && f.header.deferred == it.deferred
                            })
                    };
                    if done_elsewhere {
                        remove_claim_if_mine(&claim, &token);
                        continue;
                    }
                    if self.workers[idx].is_none() {
                        self.spawn_worker(idx)?;
                        if self.workers[idx].is_none() {
                            remove_claim_if_mine(&claim, &token);
                            free_slots.remove(pos);
                            continue;
                        }
                    }
                    let ctx_proof = self.expected_proof(it, shas);
                    let dom = self.domain_of(idx);
                    let dom_used = dom.map(|d| self.used_mb(&tracker, Some(Some(d))));
                    let dom_admit = dom.map(|d| self.domain_admit_mb(d));
                    let msg = self.item_msg(phase, it, inputs, idx, ctx_proof)?;
                    let cmd = if it.kind == ItemKind::Diagnose {
                        ToWorker::Diagnose {
                            item: msg,
                            out: it.result_path.clone(),
                        }
                    } else {
                        ToWorker::Run(msg)
                    };
                    let w = self.workers[idx].as_mut().expect("spawned");
                    let line = serde_json::to_string(&cmd)? + "\n";
                    if w.stdin
                        .write_all(line.as_bytes())
                        .and_then(|_| w.stdin.flush())
                        .is_err()
                    {
                        remove_claim_if_mine(&claim, &token);
                        self.kill_worker(idx, "stdin closed");
                        free_slots.remove(pos);
                        continue;
                    }
                    w.running = Some(Running {
                        item: it.clone(),
                        claim,
                        token,
                        t0: Instant::now(),
                        t0_utc: now_s(),
                        unit: None,
                        claim_lost: false,
                    });
                    free_slots.remove(pos);
                    running_strata.insert(it.stratum.clone());
                    held_checks.extend(it.units.iter().filter_map(|u| u.start_check.clone()).filter(|k| !checked.contains(k)));
                    claimed_any = true;
                    event(
                        &self.layout,
                        self.node,
                        "item_start",
                        serde_json::json!({"phase": phase.id, "item": it.id, "item_kind": it.kind, "lane": it.lane, "worker": idx, "units": it.units.len(), "predicted_rss_mb": it.predicted_rss_mb, "effective_rss_mb": eff, "used_mb_before": used, "admit_mb": admit_mb, "domain": dom, "domain_used_mb_before": dom_used, "domain_admit_mb": dom_admit}),
                    );
                    used = self.used_mb(&tracker, None);
                }
                // what fits an empty node does not fit beside the memory of idle workers: with nothing else to wait for
                // they end, and the next pass finds the room
                if too_large.is_finite() && !claimed_any && self.workers.iter().flatten().all(|w| w.running.is_none()) {
                    self.end_idle_workers("idle, and its memory is needed");
                }
            }
            // 5. stopped with nothing left to run?
            let n_running_now = self
                .workers
                .iter()
                .flatten()
                .filter(|w| w.running.is_some())
                .count();
            if n_running_now == 0
                && !claimed_any
                && !items.is_empty()
                && items.iter().all(|i| stopped.contains(&i.stratum))
            {
                self.status.write_now(&self.layout, Some(&tracker))?;
                let strata: Vec<String> = stopped.iter().cloned().collect();
                event(
                    &self.layout,
                    self.node,
                    "phase_stopped",
                    serde_json::json!({"phase": phase.id, "strata": strata}),
                );
                return Ok(Some(DriveEnd::Stopped {
                    phase: phase.id.clone(),
                    strata,
                }));
            }
            self.status.maybe_write(&self.layout, &tracker)?;
            // 6. wait for an event
            match self.rx.recv_timeout(Duration::from_millis(100)) {
                Ok(ev) => match self.handle(ev, phase)? {
                    Seen::Nothing => {}
                    Seen::Finished(item) => {
                        finished.extend(item);
                        dirty = true;
                    }
                    Seen::Changed => must_scan = true,
                },
                Err(std::sync::mpsc::RecvTimeoutError::Timeout) => {}
                Err(e) => return Err(eyre!("worker channel: {e}")),
            }
        }
    }

    /// Crash counts of the phase under this build, from every node's events.
    fn load_crashes(&mut self, phase: &str) {
        self.crashes.clear();
        let Ok(rd) = std::fs::read_dir(self.layout.events_dir()) else {
            return;
        };
        for e in rd.flatten() {
            let Ok((lines, _)) = crate::fsutil::read_checked_lines(&e.path()) else {
                continue;
            };
            for l in lines {
                let Ok(v) = serde_json::from_str::<serde_json::Value>(&l) else {
                    continue;
                };
                if v["kind"] == "crash"
                    && v["phase"] == phase
                    && v["build"] == self.build.as_str()
                    && let Some(item) = v["item"].as_str()
                {
                    self.crashes
                        .entry(item.to_owned())
                        .or_default()
                        .push(v["unit"].as_str().map(str::to_owned));
                }
            }
        }
    }

    fn record(&self, phase: &PhaseSpec, rec: &UnitRecord) -> Result<()> {
        append_line(
            &self.layout.records(&phase.id, self.node),
            &serde_json::to_string(rec)?,
        )
    }

    fn handle(&mut self, ev: Ev, phase: &PhaseSpec) -> Result<Seen> {
        let mut seen = Seen::Changed;
        match ev {
            Ev::Msg(idx, msg) => {
                let node = self.node;
                let Some(w) = self.workers[idx].as_mut() else {
                    return Ok(Seen::Nothing);
                };
                match msg {
                    FromWorker::Ready { .. } => {
                        w.ready = true;
                        seen = Seen::Nothing;
                    }
                    FromWorker::UnitStart { unit } => {
                        if let Some(r) = w.running.as_mut() {
                            r.unit = Some((unit, Instant::now()));
                        }
                        seen = Seen::Nothing;
                    }
                    FromWorker::UnitDone {
                        unit,
                        wall_s,
                        cpu_s,
                        peak_rss_mb,
                        kind,
                        checks_pass,
                        resumed,
                    } => {
                        if let Some(r) = w.running.as_mut() {
                            r.unit = None;
                            let rec = UnitRecord {
                                phase: phase.id.clone(),
                                item: r.item.id.clone(),
                                chunk: r.item.chunk.clone(),
                                unit,
                                class: r.item.class.clone(),
                                stratum: r.item.stratum.clone(),
                                node,
                                worker: idx,
                                lane: r.item.lane,
                                wall_s,
                                cpu_s,
                                peak_rss_mb: Some(peak_rss_mb),
                                kind,
                                checks_pass,
                                resumed,
                                t_end: now_s(),
                                cause: None,
                            };
                            self.record(phase, &rec)?;
                        }
                        seen = Seen::Finished(None);
                    }
                    FromWorker::ItemDone {
                        item,
                        path,
                        duplicate,
                    } => {
                        if let Some(r) = w.running.take() {
                            let ok = r.item.kind == ItemKind::Diagnose
                                || crate::chunkfile::read_result(&path, Some(&r.item.input_hash))
                                    .is_ok();
                            remove_claim_if_mine(&r.claim, &r.token);
                            if ok {
                                seen = Seen::Finished(Some(r.item.id.clone()));
                                // only a result that can be read ends a row of failures
                                self.worker_failures = 0;
                                self.slot_failures[idx] = 0;
                                self.item_failures.remove(&r.item.id);
                            } else {
                                self.item_failure(&r.item.id, "its result cannot be read back");
                            }
                            event(
                                &self.layout,
                                node,
                                if ok { "item_done" } else { "item_bad_file" },
                                serde_json::json!({"phase": phase.id, "item": item, "worker": idx, "seconds": r.t0.elapsed().as_secs_f64(), "t_start": r.t0_utc}),
                            );
                            if duplicate {
                                event(
                                    &self.layout,
                                    node,
                                    "duplicate_result",
                                    serde_json::json!({"phase": phase.id, "item": item, "claim_lost": r.claim_lost, "bytes": "equal"}),
                                );
                            }
                            self.status.busy(r.t0.elapsed().as_secs_f64());
                        }
                    }
                    FromWorker::Diagnosed { unit, agree } => {
                        if let Some(r) = w.running.take() {
                            remove_claim_if_mine(&r.claim, &r.token);
                            seen = Seen::Finished(Some(r.item.id.clone()));
                            event(
                                &self.layout,
                                node,
                                "diagnosed",
                                serde_json::json!({"phase": phase.id, "unit": unit, "agree": agree}),
                            );
                        }
                    }
                    FromWorker::Refused { item, reason } => {
                        if let Some(r) = w.running.take() {
                            remove_claim_if_mine(&r.claim, &r.token);
                        }
                        event(
                            &self.layout,
                            node,
                            "worker_refused",
                            serde_json::json!({"phase": phase.id, "item": item, "reason": reason}),
                        );
                        if self.fatal.is_none() {
                            self.fatal = Some(reason);
                        }
                    }
                    FromWorker::ItemFailed { item, message } => {
                        // the item fails with the observed cause, no result; the worker is ended and the crash
                        // rules bound the unit in flight (never the protocol's refusal, which ends the drive)
                        event(
                            &self.layout,
                            node,
                            "item_failed",
                            serde_json::json!({"phase": phase.id, "item": item, "message": message}),
                        );
                        let of_unit = w.running.as_ref().and_then(|r| r.unit.as_ref()).map(|(u, _)| format!("unit {u} failed at "));
                        let stage = of_unit.and_then(|p| message.strip_prefix(&p)).and_then(|m| m.split_once(": "));
                        match stage.map(|(s, _)| s) {
                            // the run is wrong, not the unit: the drive ends by name, the unit has no crash
                            Some(crate::backend::STOP_STAGE) => {
                                if let Some(r) = w.running.take() {
                                    remove_claim_if_mine(&r.claim, &r.token);
                                }
                                self.fatal.get_or_insert(message);
                            }
                            // the class is wrong: its stop is on the disk, and this unit goes out with the others
                            Some(crate::backend::CLASS_STAGE) => {
                                if let Some(r) = w.running.take() {
                                    remove_claim_if_mine(&r.claim, &r.token);
                                }
                                self.holds.looked = None;
                            }
                            stage => {
                                if stage == Some(crate::backend::HOST_STAGE) && let Some(r) = w.running.as_mut() {
                                    // the host's: the worker's end counts as a failure without a unit
                                    r.unit = None;
                                }
                                self.kill_worker(idx, &format!("{ITEM_FAILED}{message}"));
                            }
                        }
                    }
                }
            }
            Ev::Eof(idx) => {
                let Some(mut w) = self.workers[idx].take() else {
                    return Ok(Seen::Nothing);
                };
                let status = w.child.wait().ok();
                let killed_for = w.killed_for.clone();
                event(
                    &self.layout,
                    self.node,
                    "worker_exit",
                    serde_json::json!({"worker": idx, "pid": w.pid, "status": status.map(|s| format!("{s:?}")), "killed_for": killed_for, "alive_s": w.started.elapsed().as_secs_f64()}),
                );
                let running = w.running.take();
                let unitless = running.as_ref().is_none_or(|r| r.unit.is_none());
                if unitless && (running.is_some() || !w.ready) {
                    // not a unit's fault: re-queue, back off, count
                    if let Some(r) = &running {
                        remove_claim_if_mine(&r.claim, &r.token);
                        self.status.busy(r.t0.elapsed().as_secs_f64());
                    }
                    let what = format!(
                        "worker exited {} without a unit{}",
                        status.map(|s| format!("{s}")).unwrap_or_default(),
                        killed_for.map(|k| format!(" ({k})")).unwrap_or_default()
                    );
                    self.worker_failure(idx, what.clone());
                    if let Some(r) = &running {
                        self.item_failure(&r.item.id, &what);
                    }
                } else if let Some(r) = running {
                    self.status.busy(r.t0.elapsed().as_secs_f64());
                    // what was observed: the failure the worker returned, the guard that killed it, or its exit
                    // status or signal; never inferred
                    let observed = killed_for.clone().unwrap_or_else(|| match status {
                        Some(s) => format!("the worker ended: {s}"),
                        None => "unknown".to_owned(),
                    });
                    self.after_abnormal_end(phase, idx, r, killed_for, observed)?;
                }
                // the slot's sample goes only after the end was recorded with it
                self.last_rss[idx] = None;
            }
        }
        Ok(seen)
    }

    /// The proof a result of an item's units must carry.
    fn expected_proof(&self, it: &Item, shas: &BTreeMap<String, String>) -> Proof {
        let mut p = self.proof.clone();
        for u in &it.units {
            for n in &u.inputs {
                if let Some(sha) = shas.get(n) {
                    p.inputs.insert(n.clone(), sha.clone());
                }
            }
        }
        p
    }

    /// An item whose memory (predicted, or measured for its stratum) is above
    /// the node's admission limit: its units go to the heavy lane, and from
    /// the heavy lane to quarantine ("admission refusal").
    fn refuse_admission(
        &mut self,
        phase: &PhaseSpec,
        it: &Item,
        eff: f64,
        admit: f64,
    ) -> Result<()> {
        let (kind, ev) = match it.lane {
            Lane::Normal if !self.cfg.limits.single_lane => ("heavy", "to_heavy_lane"),
            _ => ("quarantine", "quarantined"),
        };
        let reason = format!(
            "admission refusal: {eff:.0} MB (predicted or measured for stratum {}) above the node's admission limit {admit:.0} MB",
            it.stratum
        );
        self.mark_units(phase, it, kind, ev, &reason)
    }

    /// Marks every unit of an item with the reason observed (`kind`: the mark's, `ev`: the event's).
    fn mark_units(&mut self, phase: &PhaseSpec, it: &Item, kind: &str, ev: &str, reason: &str) -> Result<()> {
        for u in &it.units {
            let m = Mark {
                unit: u.id.clone(),
                chunk: it.chunk.clone(),
                reason: reason.to_owned(),
                node: self.node,
                utc: utc_stamp(),
                build: self.build.clone(),
                unit_hash: self.unit_hash_of(it, &u.id)?,
            };
            if put_mark(&self.layout, &phase.id, kind, &m)? {
                event(
                    &self.layout,
                    self.node,
                    ev,
                    serde_json::json!({"phase": phase.id, "item": it.id, "unit": u.id, "reason": m.reason}),
                );
            }
        }
        Ok(())
    }

    fn unit_hash_of(&self, it: &Item, unit: &str) -> Result<String> {
        let u = it
            .units
            .iter()
            .find(|u| u.id == unit)
            .ok_or_else(|| eyre!("unit {unit} not in item {}", it.id))?;
        crate::phase::item_hash(
            &self.build,
            &self.science.text,
            &self.cur_shas,
            &format!("unit:{}", u.id),
            std::slice::from_ref(u),
        )
    }

    /// A worker died or was killed while it ran a unit, or it returned a failure of the unit (killed by the driver
    /// with `item failed: ...`): the same crash rules bound both; `observed` is the cause as observed, kept in the
    /// ledger record, the crash event and the marks.
    fn after_abnormal_end(
        &mut self,
        phase: &PhaseSpec,
        idx: usize,
        r: Running,
        killed_for: Option<String>,
        observed: String,
    ) -> Result<()> {
        let unit = r.unit.as_ref().map(|(u, _)| u.clone());
        let returned = killed_for.as_deref().is_some_and(|k| k.starts_with(ITEM_FAILED));
        // the time of the attempt is charged to the stratum (stop rule)
        if let Some((u, t)) = &r.unit {
            let rec = UnitRecord {
                phase: phase.id.clone(),
                item: r.item.id.clone(),
                chunk: r.item.chunk.clone(),
                unit: u.clone(),
                class: r.item.class.clone(),
                stratum: r.item.stratum.clone(),
                node: self.node,
                worker: idx,
                lane: r.item.lane,
                wall_s: t.elapsed().as_secs_f64(),
                cpu_s: 0.0,
                peak_rss_mb: self.last_rss[idx],
                kind: if returned { "failed" } else { "killed" }.into(),
                checks_pass: false,
                resumed: false,
                t_end: now_s(),
                cause: Some(observed.clone()),
            };
            self.record(phase, &rec)?;
        }
        let mk = |me: &Self, u: &str, reason: String| -> Result<Mark> {
            Ok(Mark {
                unit: u.to_owned(),
                chunk: r.item.chunk.clone(),
                reason,
                node: me.node,
                utc: utc_stamp(),
                build: me.build.clone(),
                unit_hash: me.unit_hash_of(&r.item, u)?,
            })
        };
        match (&killed_for, &unit) {
            // watchdog or RSS guard on a unit: heavy lane, or quarantine from the heavy lane
            (Some(why), Some(u)) if why.starts_with("watchdog") || why.starts_with("rss") => {
                let kind = if r.item.lane == Lane::Heavy || self.cfg.limits.single_lane {
                    "quarantine"
                } else {
                    "heavy"
                };
                put_mark(&self.layout, &phase.id, kind, &mk(self, u, why.clone())?)?;
                event(
                    &self.layout,
                    self.node,
                    if kind == "heavy" {
                        "to_heavy_lane"
                    } else {
                        "quarantined"
                    },
                    serde_json::json!({"phase": phase.id, "item": r.item.id, "unit": u, "reason": why}),
                );
            }
            _ => {
                // a crash in a known unit
                let entry = self.crashes.entry(r.item.id.clone()).or_default();
                entry.push(unit.clone());
                let n = entry.len();
                event(
                    &self.layout,
                    self.node,
                    "crash",
                    serde_json::json!({"phase": phase.id, "item": r.item.id, "unit": unit, "count": n, "killed_for": killed_for, "cause": observed, "build": self.build}),
                );
                if n >= 2 && r.item.kind == ItemKind::Diagnose {
                    let u = r
                        .item
                        .units
                        .first()
                        .map(|u| u.id.clone())
                        .unwrap_or_default();
                    write_json_atomic(
                        &r.item.result_path,
                        &serde_json::json!({"unit": u, "agree": false, "diagnosis": format!("the diagnosis crashed {n} times")}),
                    )?;
                } else if n >= 2 {
                    let last_lane = r.item.lane == Lane::Heavy || (self.cfg.limits.single_lane && r.item.units.len() == 1);
                    if last_lane {
                        if let Some(u) = r.item.units.first() {
                            let m = mk(
                                self,
                                &u.id,
                                format!("crashed {n} times in the {} lane; the last: {observed}", if r.item.lane == Lane::Heavy { "heavy" } else { "only" }),
                            )?;
                            put_mark(&self.layout, &phase.id, "quarantine", &m)?;
                            event(
                                &self.layout,
                                self.node,
                                "quarantined",
                                serde_json::json!({"phase": phase.id, "unit": u.id, "reason": m.reason}),
                            );
                        }
                    } else {
                        let crashed = &self.crashes[&r.item.id];
                        let same_unit = crashed.iter().all(|u| u.is_some() && *u == crashed[0]);
                        if same_unit && let Some(u) = &unit {
                            // the crashing unit is known: it is isolated in the heavy lane
                            let m = mk(self, u, format!("crashed {n} times; the last: {observed}"))?;
                            put_mark(&self.layout, &phase.id, "heavy", &m)?;
                            event(
                                &self.layout,
                                self.node,
                                "to_heavy_lane",
                                serde_json::json!({"phase": phase.id, "item": r.item.id, "unit": unit, "reason": "crash"}),
                            );
                        } else if r.item.units.len() > 1 {
                            let ids: Vec<String> =
                                r.item.units.iter().map(|u| u.id.clone()).collect();
                            put_split(
                                &self.layout,
                                &phase.id,
                                &r.item.id,
                                &ids,
                                &format!("crashed {n} times"),
                                &self.build,
                            )?;
                            event(
                                &self.layout,
                                self.node,
                                "bisected",
                                serde_json::json!({"phase": phase.id, "item": r.item.id}),
                            );
                        } else if let Some(u) = r.item.units.first() {
                            let m = mk(self, &u.id, format!("crashed {n} times; the last: {observed}"))?;
                            put_mark(&self.layout, &phase.id, "heavy", &m)?;
                        }
                    }
                }
            }
        }
        remove_claim_if_mine(&r.claim, &r.token);
        Ok(())
    }

    /// The barrier of a phase: on the node that takes the lock; the others
    /// wait for its record. `Err(end)`: stopped by name.
    fn barrier(
        &mut self,
        phase: &PhaseSpec,
        manifest: &Manifest,
        inputs: &BTreeMap<String, PathBuf>,
        shas: &BTreeMap<String, String>,
        make_model: bool,
    ) -> Result<std::result::Result<BarrierRecord, DriveEnd>> {
        let dir = self.layout.merged_dir(&phase.id);
        let science_text = self.science.text.clone();
        let build = self.build.clone();
        let proof = self.proof.clone();
        let root = self.layout.root.clone();
        let ctx = PhaseCtx {
            layout: &self.layout,
            phase: &phase.id,
            manifest,
            build: &build,
            science_text: &science_text,
            shas,
            rss_guard_mb: self.cfg.limits.rss_guard_mb,
            proof: &proof,
            delete_corrupt: true,
        };
        let rec_path = dir.join("barrier.json");
        loop {
            let mut gathered = Gathered::default();
            let s = scan(&ctx, &mut VerifyCache::default(), Some(&mut gathered))?;
            if !s.complete {
                return Err(eyre!(
                    "barrier of {} reached with an incomplete phase",
                    phase.id
                ));
            }
            // included units without a good result: the drive cannot end `Complete`
            self.unfinished.insert(
                phase.id.clone(),
                s.quarantined
                    .values()
                    .map(|m| UnfinishedUnit {
                        phase: phase.id.clone(),
                        unit: m.unit.clone(),
                        reason: m.reason.clone(),
                    })
                    .collect(),
            );
            let sh = state_hash(manifest, &s);
            match read_barrier_record(&rec_path) {
                Err(why) => {
                    return Ok(Err(self.failed(
                        &phase.id,
                        format!("{why}; delete {} to recompute the barrier", dir.display()),
                    )));
                }
                Ok(Some(rec)) if rec.state_hash == sh && rec.input_shas != *shas => {
                    // an input the barrier was given changed since (one no unit reads, e.g.
                    // a proof file): the barrier is computed again and decides by name
                    let changed: Vec<&String> = shas
                        .keys()
                        .chain(rec.input_shas.keys())
                        .filter(|n| rec.input_shas.get(*n) != shas.get(*n))
                        .collect::<BTreeSet<_>>()
                        .into_iter()
                        .collect();
                    event(
                        &self.layout,
                        self.node,
                        "barrier_inputs_changed",
                        serde_json::json!({"phase": phase.id, "inputs": changed}),
                    );
                }
                Ok(Some(rec)) if rec.state_hash == sh && !rec.passed() => {
                    // a record with a failed check is a verdict, not a result: computed again (a transient
                    // failure, e.g. a killed sum or a full disk, passes on retry; a lasting one fails again by name)
                    event(
                        &self.layout,
                        self.node,
                        "barrier_recomputed_after_failed_checks",
                        serde_json::json!({"phase": phase.id, "failed_checks": rec.failed_checks()}),
                    );
                }
                Ok(Some(rec)) if rec.state_hash == sh => {
                    // every file of the record as recorded, and no other among its outputs
                    if let Some(why) = barrier_files_changed(&root, &dir, &rec) {
                        return Ok(Err(self.failed(
                            &phase.id,
                            format!("{why}; delete {} to recompute the barrier", dir.display()),
                        )));
                    }
                    return Ok(self.barrier_verdict(phase, rec));
                }
                Ok(_) => {}
            }
            let Some(_lock) = FileLock::try_lock(&dir.join("barrier.lock"))? else {
                std::thread::sleep(Duration::from_millis(200));
                continue;
            };
            // under the lock: another node may have written it meanwhile (a passed one: replayed above; a failed
            // one is computed again here)
            if let Ok(Some(rec)) = read_barrier_record(&rec_path)
                && rec.state_hash == sh
                && rec.input_shas == *shas
                && rec.passed()
            {
                continue;
            }
            let t0 = Instant::now();
            let sums = class_sums(self.backend.as_ref(), manifest, &gathered, &s.quarantined)?;
            let sums_path = dir.join("sums.json");
            write_json_atomic(&sums_path, &sums)?;
            let segments = crate::store::list_segments(&self.layout.stores_dir(&phase.id))?;
            let store_path = dir.join("store.jsonl");
            let store = match crate::store::merge_segments(
                self.backend.as_ref(),
                &segments,
                &s.verified_hash,
                &s.store_writes,
                &store_path,
            ) {
                Ok(n) => n,
                Err(e) => {
                    event(
                        &self.layout,
                        self.node,
                        "store_merge_stopped",
                        serde_json::json!({"phase": phase.id, "error": format!("{e:#}")}),
                    );
                    return Ok(Err(DriveEnd::Failed {
                        phase: phase.id.clone(),
                        reason: format!("{e:#}"),
                    }));
                }
            };
            let files: Vec<PathBuf> = s.verified.values().map(|(p, _)| p.clone()).collect();
            let out_dir = dir.join("outputs");
            // nothing of an earlier barrier stays among the outputs
            if out_dir.exists() {
                std::fs::remove_dir_all(&out_dir)?;
            }
            std::fs::create_dir_all(&out_dir)?;
            let bout = self.backend.barrier(&BarrierContext {
                run_dir: &self.layout.root,
                phase,
                sums: &sums,
                out_dir: &out_dir,
                inputs,
                store: &store_path,
                result_files: &files,
                engine_wall_limit_s: self.cfg.limits.engine_wall_limit_s,
                barrier_memory_max_mb: self.cfg.limits.barrier_memory_max_mb,
            })?;
            if bout.checks.is_empty() {
                return Ok(Err(self.failed(
                    &phase.id,
                    format!(
                        "the barrier of phase {} returned no check: refused",
                        phase.id
                    ),
                )));
            }
            let mut outputs = BTreeMap::new();
            for (name, p) in &bout.outputs {
                outputs.insert(name.clone(), (rel(&root, p), sha256_file(p)?));
            }
            let mut output_files = BTreeMap::new();
            for f in files_below(&out_dir)? {
                output_files.insert(rel(&root, &f).display().to_string(), sha256_file(&f)?);
            }
            let mut model = None;
            if make_model {
                let mut all_inputs = inputs.clone();
                for (n, p) in &bout.outputs {
                    all_inputs.insert(n.clone(), p.clone());
                }
                let out = self.layout.model(phase.order + 1);
                self.backend.insertion_model(&OrderContext {
                    run_dir: &self.layout.root,
                    order: phase.order,
                    inputs: &all_inputs,
                    out: &out,
                })?;
                let sha = sha256_file(&out)?;
                write_json_atomic(
                    &self.layout.model_record(phase.order + 1),
                    &serde_json::json!({"order": phase.order + 1, "path": rel(&root, &out), "sha256": sha, "from_phase": phase.id, "utc": utc_stamp()}),
                )?;
                model = Some((phase.order + 1, rel(&root, &out), sha));
            }
            let mut side_files = BTreeMap::new();
            let mut side = vec![self.layout.phase_dir(&phase.id).join("plan.json")];
            if model.is_some() {
                side.push(self.layout.model_record(phase.order + 1));
            }
            for f in side {
                side_files.insert(rel(&root, &f).display().to_string(), sha256_file(&f)?);
            }
            let mut rec = BarrierRecord {
                phase: phase.id.clone(),
                state_hash: sh,
                outputs,
                checks: bout.checks,
                notes: bout.notes,
                model,
                incomplete: sums.incomplete.clone(),
                store: store.clone(),
                store_sha256: sha256_file(&store_path)?,
                sums_sha256: sha256_file(&sums_path)?,
                input_shas: shas.clone(),
                output_files: Some(output_files),
                // equal bytes, or the same content by the back-end's judgement
                duplicate_deliveries: gathered.duplicates + gathered.second_deliveries.len(),
                side_files: Some(side_files),
                record_sha256: String::new(),
            };
            rec.seal()?;
            write_json_atomic(&rec_path, &rec)?;
            event(
                &self.layout,
                self.node,
                "barrier",
                serde_json::json!({"phase": phase.id, "seconds": t0.elapsed().as_secs_f64(), "store": store, "incomplete": rec.incomplete.len(), "checks": rec.checks}),
            );
            return Ok(self.barrier_verdict(phase, rec));
        }
    }

    fn barrier_verdict(
        &self,
        phase: &PhaseSpec,
        rec: BarrierRecord,
    ) -> std::result::Result<BarrierRecord, DriveEnd> {
        let failed = rec.failed_checks();
        if failed.is_empty() {
            Ok(rec)
        } else {
            Err(DriveEnd::Failed {
                phase: phase.id.clone(),
                reason: format!("barrier check(s) failed: {}", failed.join(", ")),
            })
        }
    }
}

/// The build string and the proof base of the run in `run_dir`, for a
/// reader outside a drive (`merge`): the worker command of the
/// configuration, else this executable.
pub fn run_build(
    backend: &dyn Backend,
    cfg: &RunConfig,
    science: &crate::config::Projection,
) -> Result<(String, Proof)> {
    let exe = if cfg.workers.command.is_empty() {
        std::env::current_exe()?
    } else {
        resolve_exe(&cfg.workers.command[0])?
    };
    build_and_proof(backend, science, &exe)
}

/// THE build string and base proof of the worker program `exe` under `cfg` in the run directory `run_dir`, for a
/// drive and for a reader alike: the back-end's build id, the program's digest (a site value) and the science
/// digest; no operations value. The inputs are added per item.
pub fn build_and_proof(
    backend: &dyn Backend,
    science: &crate::config::Projection,
    exe: &Path,
) -> Result<(String, Proof)> {
    let exe_sha = crate::fsutil::exe_digest(exe)
        .wrap_err_with(|| format!("hashing the worker {}", exe.display()))?;
    Ok((
        format!("{}|exe:{exe_sha}", backend.build_id()),
        Proof {
            build: backend.build_id(),
            exe_sha256: exe_sha,
            science_sha256: science.sha256.clone(),
            inputs: BTreeMap::new(),
        },
    ))
}

/// The build a run was last driven with (`RUN/build.json`), else that of
/// [`run_build`].
pub fn recorded_build(
    layout: &Layout,
    backend: &dyn Backend,
    cfg: &RunConfig,
    science: &crate::config::Projection,
) -> Result<(String, Proof)> {
    if let Ok(v) = read_json::<serde_json::Value>(&layout.root.join("build.json"))
        && let (Some(b), Ok(p)) = (
            v["build"].as_str(),
            serde_json::from_value::<Proof>(v["proof"].clone()),
        )
    {
        return Ok((b.to_owned(), p));
    }
    run_build(backend, cfg, science)
}

/// Removes a claim file only if it still holds this token.
pub fn remove_claim_if_mine(path: &Path, token: &str) {
    if read_json::<Claim>(path).is_ok_and(|c| c.token == token) {
        let _ = std::fs::remove_file(path);
    }
}

/// THE memory reservation an item is admitted with (the driver's `effective_rss`): an item whose units all sit at
/// the unknown reservation (`all_alone`) takes the admission's `unknown_rss_mb` until its stratum has a measured
/// peak (`stratum_peak`, this run's finished units), then that peak times the admission's `rss_margin`; any other
/// item its prediction (the plan's), or the stratum's measured peak if that is larger. Only operations values and
/// the plan's sealed predictions enter.
pub fn admission_mb(
    stratum_peak: Option<f64>,
    predicted_rss_mb: f64,
    all_alone: bool,
    admission: &crate::config::AdmissionSection,
) -> f64 {
    if all_alone {
        return match stratum_peak {
            Some(p) => p * admission.rss_margin,
            None => admission.unknown_rss_mb,
        };
    }
    predicted_rss_mb.max(stratum_peak.unwrap_or(0.0))
}

/// One round of the scheduler's memory admission on a phase's chunks, with every worker slot idle and nothing
/// running, computed by the driver's own rules and nothing run: the chunks in the scan's order for a fresh phase
/// (priority, then manifest order), each reserved [`admission_mb`] of its stratum's peak from `peak`; a stratum
/// without a peak runs one pilot at a time; a chunk is admitted while the reservations stay within `admit_mb`; at
/// most `workers` at once. Returns (chunk id, stratum, reservation) of the admitted chunks. NUMA domains and the
/// running workers' sampled memory (which can only lower the count) are not modelled.
pub fn admission_round(
    manifest: &Manifest,
    peak: &dyn Fn(&str) -> Option<f64>,
    admission: &crate::config::AdmissionSection,
    admit_mb: f64,
    workers: usize,
) -> Vec<(String, String, f64)> {
    let mut chunks: Vec<(usize, &crate::manifest::Chunk)> =
        manifest.chunks.iter().enumerate().collect();
    chunks.sort_by_key(|(i, c)| (c.priority, *i));
    let (mut used, mut out) = (0.0f64, Vec::new());
    let mut running_strata: BTreeSet<&str> = BTreeSet::new();
    for (_, c) in chunks {
        if out.len() >= workers {
            break;
        }
        let p = peak(&c.stratum);
        // a stratum without a measured RSS runs one pilot at a time (the scheduler's rule; not where means are reserved)
        if admission.reserve != "mean" && p.is_none() && running_strata.contains(c.stratum.as_str()) {
            continue;
        }
        let all_alone = !c.units.is_empty() && c.units.iter().all(|u| u.alone);
        let eff = admission_mb(p, c.predicted_rss_mb, all_alone, admission);
        if used + eff > admit_mb {
            continue;
        }
        used += eff;
        running_strata.insert(c.stratum.as_str());
        out.push((c.id.clone(), c.stratum.clone(), eff));
    }
    out
}

/// `admission --run RUN [--workers N]... [--peak STRATUM=MB]... [--node-mem-mb MB]`: what memory admission does on
/// every planned phase of a run ([`admission_round`]): BEFORE the pilots (no stratum measured) and AFTER them
/// (every stratum at its `--peak`, the strata without one still unmeasured), per worker count. JSON on stdout.
pub fn admission_report(
    run: &Path,
    workers: &[usize],
    peaks: &BTreeMap<String, f64>,
    node_mem_mb: Option<f64>,
) -> Result<serde_json::Value> {
    let cfg = RunConfig::load(run)?;
    let layout = Layout::new(run);
    let node = node_mem_mb.unwrap_or(cfg.limits.node_mem_mb);
    let admit = cfg.limits.admission_fraction * node;
    let admission = &cfg.admission;
    let mut phases = serde_json::Map::new();
    let mut dirs: Vec<PathBuf> = std::fs::read_dir(run.join("phases"))?
        .flatten()
        .map(|e| e.path())
        .collect();
    dirs.sort();
    for d in dirs {
        let Some(phase) = d.file_name().map(|n| n.to_string_lossy().into_owned()) else {
            continue;
        };
        let Ok(m) = Manifest::read(&layout.manifest(&phase)) else {
            continue;
        };
        let mut strata: BTreeMap<&str, usize> = BTreeMap::new();
        for c in &m.chunks {
            *strata.entry(c.stratum.as_str()).or_default() += 1;
        }
        let summary = |round: &[(String, String, f64)]| {
            let mut by: BTreeMap<&str, (usize, f64)> = BTreeMap::new();
            for (_, s, e) in round {
                let x = by.entry(s.as_str()).or_default();
                x.0 += 1;
                x.1 = *e;
            }
            serde_json::json!({
                "admitted_at_once": round.len(),
                "reserved_mb": round.iter().map(|(_, _, e)| e).sum::<f64>(),
                "by_stratum": by.iter().map(|(s, (n, e))| ((*s).to_owned(), serde_json::json!({"chunks": n, "reservation_mb": e}))).collect::<serde_json::Map<_, _>>(),
            })
        };
        let mut per_workers = serde_json::Map::new();
        for w in workers {
            let before = admission_round(&m, &|_| None, admission, admit, *w);
            let after = admission_round(&m, &|s| peaks.get(s).copied(), admission, admit, *w);
            per_workers.insert(
                w.to_string(),
                serde_json::json!({"before_pilots": summary(&before), "after_pilots": summary(&after)}),
            );
        }
        phases.insert(
            phase,
            serde_json::json!({
                "chunks": m.chunks.len(),
                "chunks_per_stratum": strata,
                "unmeasured_strata_after_pilots": strata.keys().filter(|s| !peaks.contains_key(**s)).collect::<Vec<_>>(),
                "workers": per_workers,
            }),
        );
    }
    Ok(serde_json::json!({
        "rule": "the driver's admission_mb and pilot rule, one round with every slot idle (admission_round)",
        "admit_mb": admit, "node_mem_mb": node, "admission_fraction": cfg.limits.admission_fraction,
        "unknown_rss_mb": admission.unknown_rss_mb, "rss_margin": admission.rss_margin,
        "peaks_mb": peaks, "phases": phases,
    }))
}

/// The plan hash of a phase: phase, build, the science of the run
/// (`RunConfig::science_text`: the back-end's table, chunking, the plan's
/// predictions; no operations value), the order's model, and the sha256 of
/// every record file the predictions read and of every declared plan input.
pub fn plan_hash_of(
    backend: &dyn Backend,
    science: &crate::config::Projection,
    layout: &Layout,
    phase: &PhaseSpec,
    inputs: &BTreeMap<String, PathBuf>,
    build: &str,
) -> Result<String> {
    let m = layout.model(phase.order);
    let model_sha = if phase.order >= 2 && m.exists() {
        sha256_file(&m)?
    } else {
        String::new()
    };
    let mut parts = vec![
        "plan/3".to_owned(),
        phase.id.clone(),
        build.to_owned(),
        backend.build_id(),
        science.text.clone(),
        model_sha,
    ];
    // the measurements predictions are made from are in the science text (`[[predictions.peak]]`)
    for name in phase.read_by_planning(inputs) {
        let p = inputs.get(name).ok_or_else(|| {
            eyre!(
                "plan input {name:?} of phase {} is not a run input",
                phase.id
            )
        })?;
        parts.push(format!("{name}={}", sha256_file(p)?));
    }
    Ok(sha256_parts(&parts))
}

/// The manifest of a phase: read if its plan hash matches, else made from
/// the back-end's units and classes and written atomically (deterministic:
/// any node may write it).
#[allow(clippy::too_many_arguments)]
pub fn plan_manifest(
    backend: &dyn Backend,
    cfg: &RunConfig,
    layout: &Layout,
    phase: &PhaseSpec,
    inputs: &BTreeMap<String, PathBuf>,
    build: &str,
    science: &crate::config::Projection,
    node: usize,
) -> Result<Manifest> {
    let plan_hash = plan_hash_of(backend, science, layout, phase, inputs, build)?;
    let mpath = layout.manifest(&phase.id);
    if let Ok(m) = Manifest::read(&mpath)
        && m.header.plan_hash == plan_hash
    {
        return Ok(m);
    }
    let t0 = Instant::now();
    let MadePlan { manifest: man, model, predictions } = make_plan(backend, cfg, layout, phase, inputs, &plan_hash)?;
    man.write(&mpath)?;
    write_json_atomic(
        &layout.phase_dir(&phase.id).join("plan.json"),
        &serde_json::json!({
            "phase": phase.id, "plan_hash": plan_hash, "model": model.map(|(p, s)| (rel(&layout.root, &p), s)),
            "chunks": man.header.chunks, "units": man.header.units, "classes": man.header.classes,
            "predictions": predictions,
            "plan_seconds": t0.elapsed().as_secs_f64(), "utc": utc_stamp(), "node": node,
        }),
    )?;
    event(
        layout,
        node,
        "planned",
        serde_json::json!({"phase": phase.id, "chunks": man.header.chunks, "units": man.header.units, "predictions": predictions}),
    );
    Ok(man)
}

/// A plan as made by [`make_plan`].
pub struct MadePlan {
    pub manifest: Manifest,
    /// The order's model and its sha256, if the driver made one.
    pub model: Option<(PathBuf, String)>,
    /// What [`crate::predict::apply`] says of the predictions.
    pub predictions: serde_json::Value,
}

/// Makes the manifest of a phase from the back-end's units and classes, whatever plan the run has, and writes nothing.
pub fn make_plan(
    backend: &dyn Backend,
    cfg: &RunConfig,
    layout: &Layout,
    phase: &PhaseSpec,
    inputs: &BTreeMap<String, PathBuf>,
    plan_hash: &str,
) -> Result<MadePlan> {
    let m = layout.model(phase.order);
    let model = if phase.order >= 2 && m.exists() {
        let sha = sha256_file(&m)?;
        Some((m, sha))
    } else {
        None
    };
    // planning sees its declared inputs only
    let plan_inputs: BTreeMap<String, PathBuf> = phase
        .read_by_planning(inputs)
        .filter_map(|n| inputs.get(n).map(|p| (n.clone(), p.clone())))
        .collect();
    let ctx = PlanContext {
        run_dir: &layout.root,
        phase,
        model: model.as_ref().map(|(p, s)| (p.as_path(), s.as_str())),
        inputs: &plan_inputs,
    };
    let mut units = backend.units(&ctx)?;
    let classes = backend.classes(&ctx)?;
    // the measurements the configuration states itself (no record file is read)
    let predictions = crate::predict::apply(&phase.id, &mut units, &cfg.predictions)?;
    let chunks = make_chunks(
        &phase.id,
        units,
        ChunkParams {
            target_chunk_s: cfg.run.target_chunk_s,
            max_units: cfg.run.max_units_per_chunk,
        },
    )?;
    let manifest = Manifest::build(&phase.id, plan_hash, classes, chunks)?;
    Ok(MadePlan { manifest, model, predictions: serde_json::to_value(predictions)? })
}

#[cfg(test)]
mod tests {
    /// A worker whose memory cannot be read (here no such process) is unmeasured, never 0 MB.
    #[test]
    fn an_unavailable_memory_sample_is_unmeasured() {
        assert_eq!(super::worker_rss_mb(u32::MAX), None);
    }
}
