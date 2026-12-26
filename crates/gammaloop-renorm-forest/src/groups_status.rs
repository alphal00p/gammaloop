//! The status file of the groups run (`gamma5-twoloop-run/1`) and the
//! pre-generation of the groups' graphs.
//!
//! ```text
//! gammaloop-renorm-forest groups-status --plan PLAN.json --out STATUS.json [--run RUN] [--copy-to FILE ...]
//!                                       [--run-id ID] [--engine BIN] [--model M] [--interval S] [--once]
//!                                       [--gate-verdict FILE --attempt ID [--frozen SEALED]]
//! gammaloop-renorm-forest groups-dots   --run RUN [--jobs N]
//! ```
//!
//! `groups-status` writes the status file (atomic replace) every `--interval`
//! seconds (default 30), or once. Without a run directory (or before any
//! engine process) every group is `waiting` and the state `not_started`: the
//! page has data from the plan alone. Its sources, all written by Rust:
//!
//! - the plan (groups, graph counts, chunks);
//! - the driver's verified result files (`chunkfile::read_result`) whose proof
//!   is the run's current one (build, backend table, sha256 of every declared
//!   input): a chunk is done (`Values`) or failed (`Refused`/`Error`, with the
//!   reason and the graph id);
//! - the live files `RUN/live/<unit>.<pid>.json` of running engine processes
//!   (only the names their writer gives, never the temporary file of an
//!   atomic write beside one; CPU seconds from `/proc/<pid>/stat`, graphs
//!   done = record lines so far);
//! - the ledger `RUN/ledger/*.jsonl` (one checksummed line per engine process
//!   that ended: the kernel's user + system seconds from `wait4`).
//!
//! CPU seconds = every ledger line + every running process + the last reading
//! of a live file whose process died without a ledger line (killed: at most
//! the last few seconds of it are missing). Not wall time times cores.
//!
//! The file is PUBLIC: ids, numbers and reasons only; any absolute path in a
//! reason is replaced by `<path>`.
//!
//! The run's `state` ([`run_state`]): `not_started`, `running`, `paused`,
//! `finished` (every group terminal AND the barrier record of the current
//! phase read and passed, [`barrier_now`]), `barrier_failed` (that record
//! has a failed check: the drive ended with exit 4; or its outputs are no
//! longer the files it recorded, the driver's `barrier_files_changed`),
//! `barrier_pending` (every group terminal, no live engine or driver, and no
//! barrier record of the current phase: none yet, another plan's, one of
//! other results or inputs, or damaged). The last two carry one line in
//! `notes` naming why.
//!
//! THE BARRIER IS DECIDED BY CONTENT, never by a file's modification time: a record is CURRENT when it reads (its own
//! checksum), is of the current plan (its side file), and its `state_hash` and `input_shas` are those of the DRIVER'S
//! OWN read-only scan of the phase now ([`driver_scan`]: `phase::scan` with nothing deleted and nothing marked, the
//! inputs of `merge::phase_inputs`, the build of `RUN/build.json`). That scan, the barrier's inventory of outputs and
//! the digest of the class records are computed only when every group of the run is terminal and no engine is live;
//! while units run the status reads what it read before (a barrier record is then `Stale`: a barrier is only written on
//! a complete phase).
//!
//! With `--gate-verdict FILE --attempt ID` (a multiplet run's END GATE, `groups-gate`) a run whose state would be
//! `finished` is `finished` only when that verdict BINDS to the current files ([`gate_state`]): it parses as
//! `gamma5-groups-gate-verdict/2`, says `pass`, its `attempt` is ID, its `plan_sha256` the run's plan's, its
//! `barrier_sha256` the sha256 of the CURRENT barrier record and its `outputs_digest` the digest of the CURRENT class
//! records ([`outputs_digest`]); a refused verdict that binds is `gate_failed` (its refusal names in `notes`); anything
//! else `gate_pending`, the note naming what does not bind. Without the option nothing changes. A DIRECT verdict
//! (`gamma5-groups-gate-verdict/3`) is read only with `--frozen SEALED`, the seal the gate itself was given, and only
//! when the run's configured settings are verified against it and declare the direct method ([`gate_state_in`]);
//! otherwise it stays `gate_pending`, as any verdict that is not `/2`.
//!
//! `groups-dots` generates the graphs of every selected group of a run in its plan's stage scope ([`dots_todo`]) into
//! `RUN/dots/` (the same function and lock the units use), `--jobs` at a time.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::sync::Mutex;

use eyre::{Result, WrapErr, eyre};
use feynkit_renorm::group_plan::vertex_cut::VertexCut;
use feynkit_renorm::group_plan::{StageScope, chunk_bounds};
use gammaloop_renorm::backend::{Backend, UnitOutcome};
use gammaloop_renorm::chunkfile::Proof;
use gammaloop_renorm::chunkfile::Invalid;
use gammaloop_renorm::config::{Layout, Projection, RunConfig};
use gammaloop_renorm::driver::{BarrierRecord, barrier_files_changed, barrier_record_from_bytes};
use gammaloop_renorm::fsutil::{
    now_s, read_checked_lines, sha256_file, sha256_hex, utc_stamp, utc_stamp_of, write_atomic,
};
use gammaloop_renorm::manifest::{Manifest, input_shas};
use gammaloop_renorm::phase::{Gathered, PhaseCtx, Scan, VerifyCache, scan, state_hash};
use feynkit_renorm::direct_verdict::{DIRECT_VERDICT_FORMAT, DirectOutcome, DirectVerdict};
use serde_json::{Value, json};

use crate::groups::{Groups, LedgerLine, LiveFile, PHASE, ensure_dots_cut, live_path, load_generator, unit_id};

/// The format name of the status file.
pub const STATUS_FORMAT: &str = "gamma5-twoloop-run/1";

/// The sha256 of files, recomputed only when size or mtime change.
#[derive(Default)]
pub struct ShaCache(BTreeMap<PathBuf, (u64, i128, String)>);

impl ShaCache {
    pub fn sha(&mut self, p: &Path) -> Option<String> {
        let m = std::fs::metadata(p).ok()?;
        let mtime = m
            .modified()
            .ok()
            .and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok())
            .map(|d| d.as_nanos() as i128)
            .unwrap_or(0);
        if let Some((s, t, h)) = self.0.get(p)
            && *s == m.len()
            && *t == mtime
        {
            return Some(h.clone());
        }
        let h = sha256_file(p).ok()?;
        self.0.insert(p.to_path_buf(), (m.len(), mtime, h.clone()));
        Some(h)
    }
}

/// Any absolute path in a text replaced by `<path>` (the status file is public).
pub fn sanitize(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut chars = text.chars().peekable();
    let mut prev: Option<char> = None;
    while let Some(c) = chars.next() {
        let starts = c == '/'
            && prev.is_none_or(|p| p.is_whitespace() || "'\"(=:[{,".contains(p))
            && chars
                .peek()
                .is_some_and(|n| n.is_alphanumeric() || *n == '_' || *n == '.');
        if starts {
            while let Some(n) = chars.peek() {
                if n.is_whitespace() || "'\")]},;".contains(*n) {
                    break;
                }
                chars.next();
            }
            out.push_str("<path>");
            prev = Some('>');
            continue;
        }
        out.push(c);
        prev = Some(c);
    }
    out
}

/// What the status knows of the barrier of the phase (`merged/<phase>/barrier.json`). Only a record that reads
/// (its own checksum), belongs to the CURRENT plan (the sha256 it recorded of `phases/<phase>/plan.json`, the file
/// that carries the plan hash, is the file's now) and whose state hash and input digests are those of the driver's
/// scan now ([`barrier_now`]; never a modification time) is the barrier of the work shown; of that record, every
/// check true is `Passed`, else `Failed`. A record of another plan (phase A's during phase B) or of other results
/// or inputs (a unit computed again after it) is `Stale`.
#[derive(Debug, Clone, PartialEq)]
pub enum BarrierState {
    None,
    Unreadable,
    Stale,
    Failed(Vec<String>),
    Passed,
}

impl BarrierState {
    /// The barrier record holds for the work shown (passed or failed).
    pub fn current(&self) -> bool {
        matches!(self, BarrierState::Passed | BarrierState::Failed(_))
    }

    /// The line the status's `notes` carry when the run's state is decided by the barrier.
    pub fn note(&self) -> String {
        match self {
            BarrierState::Failed(checks) => format!("barrier failed: {}", checks.join(", ")),
            BarrierState::None => "barrier pending: none".into(),
            BarrierState::Unreadable => "barrier pending: unreadable".into(),
            BarrierState::Stale => "barrier pending: stale".into(),
            // (the reason of `Stale` and `Unreadable` is a second note, `BarrierNow::why`)
            BarrierState::Passed => "barrier passed".into(),
        }
    }
}

/// The driver's own read-only scan of a run's phase now: the phase's manifest, `phase::scan` with the verified
/// result files and the units' outcomes (`Gathered`), its `state_hash`, the inputs' sha256 (computed now, no
/// cache), and the build the results must carry (`RUN/build.json`, else that of the configured worker,
/// `driver::run_build`). Nothing is deleted or marked: `delete_corrupt` is off and both guards are infinite (the
/// two places where a scan writes a lane mark are not reached), as in `merge`. `Ok(None)`: the phase has no
/// manifest yet.
pub struct DriverScan {
    pub manifest: Manifest,
    pub scan: Scan,
    pub gathered: Gathered,
    pub state_hash: String,
    pub shas: BTreeMap<String, String>,
    pub build: String,
    pub proof: Proof,
    /// `RUN/build.json` was read (else the build of the configured worker).
    pub build_recorded: bool,
    /// The back-end's build id (the first part of a build string).
    pub build_id: String,
}

/// `RUN/build.json` (the build a drive wrote at its start): (build string, proof base).
pub fn read_build_json(run: &Path) -> Option<(String, Proof)> {
    let v: Value = serde_json::from_slice(&std::fs::read(run.join("build.json")).ok()?).ok()?;
    let proof: Proof = serde_json::from_value(v["proof"].clone()).ok()?;
    Some((v["build"].as_str()?.to_owned(), proof))
}

/// THE projection of a groups run: its back-end made from its configuration; it reads no file.
pub fn run_projection(cfg: &RunConfig) -> Result<Projection> {
    cfg.projection(&Groups::of_config(&cfg.backend)?)
}

/// [`DriverScan`] of a run (module documentation), under the caller's configuration and its projection.
pub fn driver_scan(run: &Path, cfg: &RunConfig, science: &Projection) -> Result<Option<DriverScan>> {
    let layout = Layout::new(run);
    let backend = Groups::of_config(&cfg.backend)?;
    let phases = backend.phases()?;
    let phase = phases
        .iter()
        .find(|p| p.id == PHASE)
        .ok_or_else(|| eyre!("the back-end has no phase {PHASE}"))?;
    let Ok(manifest) = Manifest::read(&layout.manifest(PHASE)) else {
        return Ok(None);
    };
    let inputs = gammaloop_renorm::merge::phase_inputs(&layout, cfg, PHASE, phase.order, &phases)?;
    let shas = input_shas(&inputs)?;
    let (build, proof, build_recorded) = match read_build_json(run) {
        Some((b, p)) => (b, p, true),
        None => {
            let (b, p) = gammaloop_renorm::driver::run_build(&backend, cfg, science)?;
            (b, p, false)
        }
    };
    let text = science.text.clone();
    let ctx = PhaseCtx {
        layout: &layout,
        phase: PHASE,
        manifest: &manifest,
        build: &build,
        science_text: &text,
        shas: &shas,
        rss_guard_mb: f64::INFINITY,
        proof: &proof,
        delete_corrupt: false,
    };
    let mut gathered = Gathered::default();
    let s = scan(&ctx, &mut VerifyCache::default(), Some(&mut gathered))?;
    let sh = state_hash(&manifest, &s);
    Ok(Some(DriverScan {
        manifest,
        scan: s,
        gathered,
        state_hash: sh,
        shas,
        build,
        proof,
        build_recorded,
        build_id: backend.build_id(),
    }))
}

/// The barrier of a run's phase now ([`barrier_now`]).
#[derive(Debug, Clone)]
pub struct BarrierNow {
    pub state: BarrierState,
    /// The record as read (also a stale or failed one), and the sha256 of the bytes read.
    pub record: Option<BarrierRecord>,
    pub record_sha256: Option<String>,
    /// Why the record is not current (`Stale`), or why it does not read (`Unreadable`).
    pub why: Option<String>,
    /// A CURRENT passed record whose files are not as recorded: the driver's `barrier_files_changed` reason.
    pub outputs_changed: Option<String>,
}

/// The barrier record of a run's phase, decided BY CONTENT (module documentation). `scan`: the driver's scan now,
/// given only when every group is terminal; without it a record that reads is `Stale` (a barrier is written only
/// on a complete phase). A current record: `Passed` (every check true; then its files are compared with the
/// record, `outputs_changed`) or `Failed`.
pub fn barrier_now(run: &Path, scan: Option<&DriverScan>) -> BarrierNow {
    let layout = Layout::new(run);
    let dir = layout.merged_dir(PHASE);
    let path = dir.join("barrier.json");
    let mut out = BarrierNow { state: BarrierState::None, record: None, record_sha256: None, why: None, outputs_changed: None };
    let bytes = match std::fs::read(&path) {
        Ok(b) => b,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return out,
        Err(e) => {
            out.state = BarrierState::Unreadable;
            out.why = Some(e.to_string());
            return out;
        }
    };
    out.record_sha256 = Some(sha256_hex(&bytes));
    let rec = match barrier_record_from_bytes(&path, &bytes) {
        Ok(r) => r,
        Err(e) => {
            out.state = BarrierState::Unreadable;
            out.why = Some(e);
            return out;
        }
    };
    let plan = layout.phase_dir(PHASE).join("plan.json");
    let key = plan.strip_prefix(run).map(|p| p.display().to_string()).unwrap_or_default();
    let recorded = rec.side_files.as_ref().and_then(|m| m.get(&key));
    let of_this_plan = rec.phase == PHASE && recorded.is_some() && recorded.cloned() == sha256_file(&plan).ok();
    let stale = if !of_this_plan {
        Some("of another plan".to_owned())
    } else {
        match scan {
            None => Some("not every group is terminal".to_owned()),
            Some(s) if s.state_hash != rec.state_hash => {
                Some("the phase's verified results are not those of the record (state hash)".to_owned())
            }
            Some(s) if s.shas != rec.input_shas => Some("an input changed since the record".to_owned()),
            Some(_) => None,
        }
    };
    if let Some(why) = stale {
        out.state = BarrierState::Stale;
        out.why = Some(why);
        out.record = Some(rec);
        return out;
    }
    let failed = rec.failed_checks();
    if failed.is_empty() {
        out.state = BarrierState::Passed;
        out.outputs_changed = barrier_files_changed(run, &dir, &rec);
    } else {
        out.state = BarrierState::Failed(failed.into_iter().map(str::to_owned).collect());
    }
    out.record = Some(rec);
    out
}

/// The digest of a run's outputs the end gate binds its verdict to: the sha256 of the lines `"<class id> <sha256
/// of its class_record.json>\n"` (`-` for a missing or unreadable record) over `classes` in their order.
pub fn outputs_digest(run: &Path, classes: &[String]) -> String {
    let dir = Layout::new(run).merged_dir(PHASE).join("outputs").join("classes");
    let lines: Vec<(String, Option<String>)> = classes
        .iter()
        .map(|c| (c.clone(), sha256_file(&dir.join(c).join("class_record.json")).ok()))
        .collect();
    outputs_digest_of(&lines)
}

/// [`outputs_digest`] of (class, sha256 of its record) pairs.
pub fn outputs_digest_of(lines: &[(String, Option<String>)]) -> String {
    let mut text = String::new();
    for (c, sha) in lines {
        text.push_str(&format!("{c} {}\n", sha.as_deref().unwrap_or("-")));
    }
    sha256_hex(text.as_bytes())
}

/// The state of the run: a live engine runs; a current failed barrier says so (also while the driver's status
/// file is still fresh after it ended); a live driver without a passed barrier runs; every group terminal with a
/// passed barrier is `finished`, without one `barrier_pending`; else `paused` (or `not_started` before any work).
pub fn run_state(
    live_engine: bool,
    driver_live: bool,
    any_work: bool,
    all_terminal: bool,
    barrier: &BarrierState,
) -> &'static str {
    if live_engine {
        "running"
    } else if matches!(barrier, BarrierState::Failed(_)) {
        "barrier_failed"
    } else if driver_live && *barrier != BarrierState::Passed {
        "running"
    } else if !any_work {
        "not_started"
    } else if all_terminal {
        if *barrier == BarrierState::Passed {
            "finished"
        } else {
            "barrier_pending"
        }
    } else {
        "paused"
    }
}

/// Whether a process holds a lock on the file `lock` (a node's driver holds `nodes/node<k>.lock` from its start to
/// its end), read from the kernel's lock table `/proc/locks` WITHOUT taking the lock (a probe that took it, even for
/// an instant, could make a driver starting at that instant refuse to run). `None` when this cannot be known here:
/// no lock file, a network file system (a holder on another host is not in this host's table), no lock table.
pub fn node_lock_held(lock: &Path) -> Option<bool> {
    use std::os::unix::fs::MetadataExt;
    let meta = std::fs::metadata(lock).ok()?;
    if !local_file_system(lock)? {
        return None;
    }
    let table = std::fs::read_to_string("/proc/locks").ok()?;
    Some(lock_table_holds(&table, meta.dev(), meta.ino()))
}

/// Whether the kernel's lock table (the text of `/proc/locks`) holds THE DRIVER'S lock on the file of device `dev`
/// and inode `ino`: a granted, exclusive, whole-file `flock` (`FLOCK ... WRITE ... 0 EOF`, what `FileLock` takes).
/// A line reads `N: TYPE MODE ACCESS PID MAJ:MIN:INODE START END` (the device as `%02x:%02x`, the inode in
/// decimal); a request still waiting reads `N: -> TYPE ...` and holds nothing; a POSIX, OFD or lease lock, a
/// shared (`READ`) flock or a byte range is not the driver's.
pub fn lock_table_holds(table: &str, dev: u64, ino: u64) -> bool {
    // the kernel's (glibc's) split of a dev_t into its major and minor numbers
    let major = ((dev >> 32) & 0xffff_f000) | ((dev >> 8) & 0x0000_0fff);
    let minor = ((dev >> 12) & 0xffff_ff00) | (dev & 0x0000_00ff);
    let want = format!("{major:02x}:{minor:02x}:{ino}");
    table.lines().any(|l| {
        let f: Vec<&str> = l.split_whitespace().collect();
        f.len() == 8
            && f[1] == "FLOCK"
            && f[3] == "WRITE"
            && f[5] == want.as_str()
            && f[6] == "0"
            && f[7] == "EOF"
    })
}

/// Whether `path` is on a file system whose locks this host's lock table shows in full (`None`: not known). Network
/// and cluster file systems (NFS, SMB/CIFS, FUSE, Lustre, GPFS, AFS, Ceph) are not.
fn local_file_system(path: &Path) -> Option<bool> {
    use std::os::unix::ffi::OsStrExt;
    let c = std::ffi::CString::new(path.as_os_str().as_bytes()).ok()?;
    // SAFETY: `c` is a valid NUL-terminated path and `st` a properly sized, writable statfs buffer.
    let mut st: libc::statfs = unsafe { std::mem::zeroed() };
    if unsafe { libc::statfs(c.as_ptr(), &mut st) } != 0 {
        return None;
    }
    const NETWORK: [u64; 9] = [
        0x6969,      // NFS
        0xff53_4d42, // CIFS
        0xfe53_4d42, // SMB2
        0x517b,      // SMB
        0x6573_5546, // FUSE
        0x0bd0_0bd0, // Lustre
        0x4750_4653, // GPFS
        0x5346_414f, // AFS
        0x00c3_6400, // Ceph
    ];
    let kind = (st.f_type as u64) & 0xffff_ffff;
    Some(!NETWORK.contains(&kind))
}

/// The format of the end gate's verdict (`groups-gate`).
pub const VERDICT_FORMAT: &str = "gamma5-groups-gate-verdict/2";

/// The run's state with its END GATE (`groups-gate`'s verdict file `verdict`; module documentation): a state
/// other than `finished` is kept; `finished` stays only with a verdict that BINDS to `binding` (the status's
/// `gate_binding`: the run's plan sha256, the sha256 of the current barrier record, the digest of the current
/// class records) and to `attempt`, and says `pass`; a binding refused verdict is `gate_failed`; else
/// `gate_pending`, the note naming what does not bind. Never a modification time. Returns the state and its note.
pub fn gate_state(state: &str, verdict: &Path, attempt: &str, binding: &Value) -> (String, Option<String>) {
    if state != "finished" {
        return (state.to_owned(), None);
    }
    let pending = |why: String| ("gate_pending".to_owned(), Some(format!("end gate pending: {why}")));
    let bytes = match std::fs::read(verdict) {
        Ok(b) => b,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return pending("no verdict".into()),
        Err(_) => return pending("the verdict is unreadable".into()),
    };
    let Ok(doc) = serde_json::from_slice::<Value>(&bytes) else {
        return pending("the verdict is unreadable".into());
    };
    if doc["format"].as_str() != Some(VERDICT_FORMAT) {
        return pending(format!("the verdict is not of the format {VERDICT_FORMAT}"));
    }
    if doc["attempt"].as_str() != Some(attempt) {
        return pending(format!("the verdict is of another attempt ({})", doc["attempt"]));
    }
    let bind = |k: &str| -> bool {
        binding[k].as_str().is_some_and(|b| !b.is_empty() && doc[k].as_str() == Some(b))
    };
    if !bind("plan_sha256") {
        return pending("the verdict is of another plan".into());
    }
    if !bind("barrier_sha256") {
        return pending("the verdict is of another barrier record".into());
    }
    if !bind("outputs_digest") {
        return pending("the verdict is of other outputs (class records)".into());
    }
    match doc["verdict"].as_str() {
        // a pass binds only with no refusal by any count: an empty list, a total of 0 and no name counted; a field
        // missing or of another type is pending, never a pass
        Some("pass")
            if doc["refusals"].as_array().is_some_and(Vec::is_empty)
                && doc["refusals_total"].as_u64() == Some(0)
                && doc["refusals_by_name"].as_object().is_some_and(serde_json::Map::is_empty) =>
        {
            ("finished".into(), Some("end gate passed".into()))
        }
        Some("refused") => {
            let names: Vec<String> = doc["refusals_by_name"]
                .as_object()
                .map(|m| m.keys().cloned().collect())
                .unwrap_or_default();
            ("gate_failed".into(), Some(format!("end gate refused: {}", names.join(", "))))
        }
        _ => pending("the verdict says neither a pass without refusals nor refused".into()),
    }
}

/// [`gate_state`] with the run directory `run` and the gate's OWN seal `sealed` (`groups-gate --frozen`, passed to
/// `groups-status --frozen`).
/// - A verdict that is not `/3` (or cannot be read) takes [`gate_state`] unchanged, with NO settings lookup.
/// - A `/3` is read only when the run's configured settings are verified against that seal and declare the direct
///   method ([`crate::direct_scheme::direct_scheme_of_run`]; the run's own `frozen.json` is not the reference).
///   Otherwise it takes [`gate_state`]: `gate_pending`, "not of the format" (a foreign `/3` on a tagged run).
/// - Verified direct: the attempt and the three bindings as in [`gate_state`], then THE admission
///   ([`DirectVerdict::admit`]) with the verified option: `Pass` gives `finished`; `Refused` gives `gate_failed` with
///   its names (all of them, beyond the 2,000 details); a refusal of the admission gives `gate_failed` with the
///   admission's name.
pub fn gate_state_in(
    state: &str,
    verdict: &Path,
    attempt: &str,
    binding: &Value,
    run: Option<&Path>,
    sealed: Option<&Path>,
) -> (String, Option<String>) {
    if state != "finished" {
        return (state.to_owned(), None);
    }
    let Some((bytes, doc)) = std::fs::read(verdict)
        .ok()
        .and_then(|b| serde_json::from_slice::<Value>(&b).ok().map(|d| (b, d)))
        .filter(|(_, d)| d["format"].as_str() == Some(DIRECT_VERDICT_FORMAT))
    else {
        return gate_state(state, verdict, attempt, binding);
    };
    let Some(declared) = run.zip(sealed).and_then(|(run, sealed)| crate::direct_scheme::direct_scheme_of_run(run, sealed))
    else {
        return gate_state(state, verdict, attempt, binding);
    };
    let pending = |why: String| ("gate_pending".to_owned(), Some(format!("end gate pending: {why}")));
    if doc["attempt"].as_str() != Some(attempt) {
        return pending(format!("the verdict is of another attempt ({})", doc["attempt"]));
    }
    for (k, why) in [
        ("plan_sha256", "the verdict is of another plan"),
        ("barrier_sha256", "the verdict is of another barrier record"),
        ("outputs_digest", "the verdict is of other outputs (class records)"),
    ] {
        if !binding[k].as_str().is_some_and(|b| !b.is_empty() && doc[k].as_str() == Some(b)) {
            return pending(why.to_owned());
        }
    }
    match DirectVerdict::admit(&bytes, Some(declared.option)) {
        Ok(v) => match v.outcome {
            DirectOutcome::Pass => {
                ("finished".into(), Some(format!("end gate passed (direct, option {})", declared.option.label())))
            }
            DirectOutcome::Refused { names, .. } => (
                "gate_failed".into(),
                Some(format!("end gate refused: {}", names.into_iter().collect::<Vec<_>>().join(", "))),
            ),
        },
        Err(r) => ("gate_failed".into(), Some(format!("end gate refused: {} ({})", r.name, r.detail))),
    }
}

/// [`gate_state`] applied to a status document (its `state`, its `gate_binding` and one line of `notes`): with no
/// run and no seal, so a `/3` stays `gate_pending` ([`apply_gate_in`]).
pub fn apply_gate(doc: &mut Value, verdict: &Path, attempt: &str) {
    apply_gate_in(doc, verdict, attempt, None, None);
}

/// [`gate_state_in`] applied to a status document, with the run and the gate's own seal.
pub fn apply_gate_in(doc: &mut Value, verdict: &Path, attempt: &str, run: Option<&Path>, sealed: Option<&Path>) {
    let binding = doc["gate_binding"].clone();
    let (state, note) =
        gate_state_in(doc["state"].as_str().unwrap_or(""), verdict, attempt, &binding, run, sealed);
    doc["state"] = json!(state);
    if let (Some(n), Some(notes)) = (note, doc["notes"].as_array_mut()) {
        notes.push(json!(n));
    }
}

/// The graph id named in a unit's failure message (`... graph <id>: ...`).
pub fn failed_graph(message: &str) -> Option<String> {
    let at = message.find(": graph ")? + ": graph ".len();
    let rest = &message[at..];
    let end = rest.find(':').unwrap_or(rest.len());
    Some(rest[..end].trim().to_owned()).filter(|s| !s.is_empty())
}

#[derive(Debug, Clone, Default)]
struct ChunkState {
    done: bool,
    unclean: usize,
    cleaned: usize,
    decorations: usize,
    zero_dec: usize,
    zero_graphs: usize,
    failure: Option<(String, Option<String>)>,
    graphs: usize,
    cpu: f64,
    wall: f64,
    peak: f64,
}

#[derive(Debug, Default, Clone)]
struct Acc {
    cpu: f64,
    peak: f64,
    first_start: Option<f64>,
    last_end: Option<f64>,
}

impl Acc {
    fn add(&mut self, cpu: f64, peak: f64, start: f64, end: Option<f64>) {
        self.cpu += cpu;
        self.peak = self.peak.max(peak);
        self.first_start = Some(self.first_start.map_or(start, |s| s.min(start)));
        if let Some(e) = end {
            self.last_end = Some(self.last_end.map_or(e, |x| x.max(e)));
        }
    }
}

/// Per stage of the plan: the groups by state, graphs total, graphs done, CPU seconds, unclean and cleaned records.
type StageAcc<'a> = (BTreeMap<&'a str, usize>, usize, usize, f64, usize, usize);

/// What the status of a run is made from.
pub struct StatusInputs<'a> {
    pub plan: &'a Path,
    pub run: Option<&'a Path>,
    pub run_id: &'a str,
    /// The engine binary and model of a run not yet planned (else the run's inputs).
    pub engine: Option<&'a Path>,
    pub model: Option<&'a Path>,
    /// The caller's configuration and its projection; `None`: the document reads and projects its own once.
    pub config: Option<(&'a RunConfig, &'a Projection)>,
}

/// The status document.
pub fn status_document(inp: &StatusInputs, shas: &mut ShaCache) -> Result<Value> {
    let now = now_s();
    let plan: Value = serde_json::from_str(
        &std::fs::read_to_string(inp.plan)
            .wrap_err_with(|| format!("reading {}", inp.plan.display()))?,
    )?;
    let max_chunk = plan["chunk_rule"]["max_graphs_per_chunk"]
        .as_u64()
        .unwrap_or(1) as usize;
    let mut engine_path = inp.engine.map(Path::to_path_buf);
    let mut model_path = inp.model.map(Path::to_path_buf);
    let mut plan_path = inp.plan.to_path_buf();
    let mut selection: Option<BTreeMap<String, Option<BTreeSet<usize>>>> = None;
    let mut selection_reason = Value::Null;
    let mut cfg_opt = None;
    let own;
    let config = match (inp.config, inp.run) {
        (Some(c), _) => Some(c),
        (None, Some(run)) if run.join("config.toml").exists() => {
            let cfg = RunConfig::load(run)?;
            own = (run_projection(&cfg)?, cfg);
            Some((&own.1, &own.0))
        }
        _ => None,
    };
    if let (Some(run), Some((cfg, _))) = (inp.run, config) {
        let inputs = cfg.resolved_inputs(run);
        engine_path = inputs.get("engine").cloned().or(engine_path);
        model_path = inputs.get("rules").cloned().or(model_path);
        if let Some(p) = inputs.get("plan") {
            plan_path = p.clone();
        }
        if let Some(list) = cfg.backend.get("groups").and_then(|v| v.as_array()) {
            let mut sel: BTreeMap<String, Option<BTreeSet<usize>>> = BTreeMap::new();
            for item in list.iter().filter_map(|v| v.as_str()) {
                match item
                    .rsplit_once('#')
                    .and_then(|(g, k)| Some((g, k.parse::<usize>().ok()?)))
                {
                    Some((g, k)) => {
                        sel.entry(g.to_owned())
                            .or_insert_with(|| Some(BTreeSet::new()))
                            .as_mut()
                            .map(|s| s.insert(k));
                    }
                    None => {
                        sel.insert(item.to_owned(), None);
                    }
                }
            }
            selection = Some(sel);
            selection_reason = cfg
                .backend
                .get("selection_reason")
                .map(|v| json!(v.as_str()))
                .unwrap_or(Value::Null);
        }
        cfg_opt = Some((cfg, inputs));
    }
    let science = config.map(|c| c.1);
    if plan_path != inp.plan {
        let a = shas.sha(&plan_path);
        let b = shas.sha(inp.plan);
        if a != b {
            return Err(eyre!(
                "the run's plan is not the plan given (sha256 differ): refused"
            ));
        }
    }

    // chunk states from the driver's verified, current results
    let mut chunk_states: BTreeMap<String, ChunkState> = BTreeMap::new();
    let mut notes = Vec::new();
    if let (Some(run), Some((_, inputs))) = (inp.run, &cfg_opt) {
        let layout = Layout::new(run);
        let build = std::fs::read_to_string(run.join("build.json"))
            .ok()
            .and_then(|t| serde_json::from_str::<Value>(&t).ok());
        let science_sha = science.map(|s| s.sha256.clone()).unwrap_or_default();
        let mut cur: BTreeMap<String, String> = BTreeMap::new();
        for (k, p) in inputs {
            if let Some(h) = shas.sha(p) {
                cur.insert(k.clone(), h);
            }
        }
        if let Ok(m) = gammaloop_renorm::manifest::Manifest::read(&layout.manifest(PHASE)) {
            for chunk in &m.chunks {
                let mut files = vec![layout.chunk_result(PHASE, &chunk.class, &chunk.id)];
                for u in &chunk.units {
                    files.push(layout.unit_result(PHASE, &u.id));
                }
                for f in files {
                    let r = match gammaloop_renorm::chunkfile::read_result(&f, None) {
                        Ok(r) => r,
                        // Unreadable is never absence (as the phase scan); missing or corrupt: not done
                        Err(Invalid::Unreadable(why)) => return Err(eyre!("a result file cannot be read: {why}")),
                        Err(_) => continue,
                    };
                    if !proof_is_current(&r.header.proof, &science_sha, build.as_ref(), &cur) {
                        continue;
                    }
                    for u in r.units {
                        let st = chunk_states.entry(u.unit.clone()).or_default();
                        match &u.outcome {
                            UnitOutcome::Values { record, .. } => {
                                st.done = true;
                                st.unclean =
                                    record["unclean_records"].as_u64().unwrap_or(0) as usize;
                                st.cleaned =
                                    record["cleaned_records"].as_u64().unwrap_or(0) as usize;
                                st.graphs = record["graphs"].as_u64().unwrap_or(0) as usize;
                                st.decorations = record["decorations"].as_u64().unwrap_or(0) as usize;
                                st.zero_dec =
                                    record["computed_zero_decorations"].as_u64().unwrap_or(0) as usize;
                                st.zero_graphs = record["computed_zero_graphs"].as_u64().unwrap_or(0) as usize;
                                st.cpu = record["cpu_seconds"].as_f64().unwrap_or(0.0);
                                st.wall = record["wall_seconds"].as_f64().unwrap_or(0.0);
                                st.peak = record["peak_rss_bytes"].as_f64().unwrap_or(0.0);
                                // the barrier's rule: a failed check leaves the chunk's group without a sum
                                // (`UnitOutcome::failed_checks`, what the class sums read); `no_unclean_record` is
                                // the unclean rule itself, reported below as "unclean records: N"
                                let failed: Vec<&str> = u
                                    .outcome
                                    .failed_checks()
                                    .into_iter()
                                    .filter(|c| *c != "no_unclean_record")
                                    .collect();
                                if !failed.is_empty() {
                                    st.failure =
                                        Some((format!("failed check(s) {}", failed.join(", ")), None));
                                }
                            }
                        }
                    }
                }
                for u in &chunk.units {
                    if !chunk_states
                        .get(&u.id)
                        .is_some_and(|s| s.done || s.failure.is_some())
                        && layout.mark(PHASE, "quarantine", &u.id).exists()
                    {
                        // No raw mark reason here (its cause is in the drive's end record)
                        chunk_states.entry(u.id.clone()).or_default().failure =
                            Some(("quarantined by the driver".into(), None));
                    }
                }
            }
        } else {
            notes.push("no manifest yet (the run is not planned)".to_owned());
        }
    }

    // engine processes: ledger (ended) and live files (running or killed)
    let mut ledger: Vec<LedgerLine> = Vec::new();
    let mut live: Vec<(LiveFile, bool)> = Vec::new();
    if let Some(run) = inp.run {
        if let Ok(rd) = std::fs::read_dir(run.join("ledger")) {
            for e in rd.flatten() {
                let (lines, _) = read_checked_lines(&e.path())?;
                for l in lines {
                    if let Ok(x) = serde_json::from_str::<LedgerLine>(&l) {
                        ledger.push(x);
                    }
                }
            }
        }
        let ended: BTreeSet<&str> = ledger.iter().map(|l| l.attempt.as_str()).collect();
        if let Ok(rd) = std::fs::read_dir(run.join("live")) {
            for e in rd.flatten() {
                let Ok(text) = std::fs::read_to_string(e.path()) else {
                    continue;
                };
                let Ok(lf) = serde_json::from_str::<LiveFile>(&text) else {
                    continue;
                };
                // a live file is the file its writer names (`live_path` of its unit and pid), complete once renamed
                // into place; the temporary file of `write_atomic` beside it (the same payload during its sync and
                // rename) or any other name is not one
                if live_path(run, &lf.unit, lf.pid).file_name() != Some(e.file_name().as_os_str()) {
                    continue;
                }
                if ended.contains(lf.attempt.as_str()) {
                    continue;
                }
                let here = lf.host == gammaloop_renorm::fsutil::host_name();
                // SAFETY: signal 0 only checks for existence.
                let alive = if here {
                    unsafe { libc::kill(lf.pid, 0) == 0 }
                } else {
                    now - lf.updated_s < 120.0
                };
                live.push((
                    lf,
                    alive && now - lf_updated(&e.path()).unwrap_or(now) < 120.0,
                ));
            }
        }
    }

    // THE CLOCK OF THE WALL TIMES: `now` was read BEFORE the scans above, so an engine whose first start fell
    // during the scan (its live file or ledger line written after `now`) gave its group, and the run, a NEGATIVE
    // wall time. The wall times use a clock read AFTER the scans, taken as the later of a fresh reading and every
    // start, update and end the scans read: never earlier than a time it is subtracted from (the maximum only
    // matters for a clock stepped back, or a file of a node on another host).
    let wall_now = ledger
        .iter()
        .flat_map(|l| [l.started_s, l.ended_s])
        .chain(live.iter().flat_map(|(lf, _)| [lf.started_s, lf.updated_s]))
        .fold(now_s(), f64::max);
    let mut run_acc = Acc::default();
    let mut group_acc: BTreeMap<String, Acc> = BTreeMap::new();
    let mut running_units: BTreeMap<String, (usize, f64)> = BTreeMap::new();
    for l in &ledger {
        run_acc.add(
            l.usage.cpu_seconds,
            l.usage.peak_rss_bytes,
            l.started_s,
            Some(l.ended_s),
        );
        group_acc.entry(l.group.clone()).or_default().add(
            l.usage.cpu_seconds,
            l.usage.peak_rss_bytes,
            l.started_s,
            Some(l.ended_s),
        );
    }
    for (lf, alive) in &live {
        let end = if *alive { None } else { Some(lf.updated_s) };
        run_acc.add(lf.cpu_seconds, lf.peak_rss_bytes, lf.started_s, end);
        group_acc.entry(lf.group.clone()).or_default().add(
            lf.cpu_seconds,
            lf.peak_rss_bytes,
            lf.started_s,
            end,
        );
        if *alive && lf.role == "engine" {
            running_units.insert(lf.unit.clone(), (lf.graphs_done, lf.cpu_seconds));
        }
    }

    // groups
    let mut groups_out = Vec::new();
    let mut t = BTreeMap::<&str, usize>::new();
    let (mut graphs_total, mut graphs_done) = (0usize, 0usize);
    let mut graphs_total_known = true;
    // per stage: states, graphs total, graphs done, cpu seconds
    let mut stage_acc: BTreeMap<String, StageAcc<'_>> = BTreeMap::new();
    let (mut total_unclean, mut total_cleaned) = (0usize, 0usize);
    for st in feynkit_renorm::group_plan::STAGE_ORDER {
        stage_acc.insert(st.to_owned(), Default::default());
    }
    // THE MULTIPLET ROUTE (a plan /3): every class is a group, with its class status; the barrier's class
    // records named per class
    let multiplet =
        plan["format"].as_str() == Some(feynkit_renorm::group_plan::plan3::PLAN3_FORMAT);
    // The plan's stage scope, the ONE filter the scheduler applies (`multiplet.rs`, a class's `in_scope`;
    // `groups.rs`, `selection`): a class outside it is not in the run, with or without an explicit selection; an
    // unreadable scope, a class it cannot place, or a class selected outside it is a refusal by name
    // (`scope_refusals`), and such a run is never finished
    let mut scope_refusals: Vec<String> = Vec::new();
    let scope = plan_scope(&plan, multiplet).unwrap_or_else(|e| {
        scope_refusals.push(e);
        StageScope::Full
    });
    // The plan's vertex cut, stated by the document; an unreadable one is a refusal like an unreadable scope
    let vertex_cut = if multiplet { VertexCut::read_stamp(&plan) } else { Ok(VertexCut::Uncut) }.unwrap_or_else(|e| {
        scope_refusals.push(e);
        VertexCut::Uncut
    });
    // the plan's classes outside the scope (plan-wide information, apart from the run's totals): per class status,
    // and their graphs
    let mut outside: BTreeMap<String, usize> = BTreeMap::new();
    let mut outside_graphs = 0usize;
    // the barrier of the work shown: read from its record, never from its existence; CURRENT by content: the
    // driver's own scan, made only when every group is resolved and no engine is live (module documentation),
    // else a record that reads is `Stale`
    let live_engine = live.iter().any(|(_, a)| *a);
    let resolved =
        cfg_opt.is_some() && every_group_resolved(&plan, multiplet, selection.as_ref(), &chunk_states, max_chunk);
    let scan_now = match inp.run {
        Some(run) if resolved && !live_engine => match config
            .ok_or_else(|| eyre!("the run has no configuration"))
            .and_then(|(c, s)| driver_scan(run, c, s))
        {
            Ok(s) => s,
            Err(e) => {
                notes.push(format!("the driver's scan of the phase failed: {}", sanitize(&format!("{e:#}"))));
                None
            }
        },
        _ => None,
    };
    let bnow = inp.run.map(|run| barrier_now(run, scan_now.as_ref()));
    let barrier = bnow.as_ref().map_or(BarrierState::None, |b| b.state.clone());
    // the classes with graphs of the run, in the plan's order (the outputs the end gate's verdict binds to)
    let mut expected_classes: Vec<String> = Vec::new();
    // the barrier's summary (`outputs/groups.json`) of the CURRENT barrier record only: per group its state and
    // reason (both routes), and per class its class record (the multiplet route)
    let summary: BTreeMap<String, Value> = if barrier.current() {
        inp.run
            .and_then(|run| {
                std::fs::read_to_string(Layout::new(run).merged_dir(PHASE).join("outputs").join("groups.json")).ok()
            })
            .and_then(|t| serde_json::from_str::<Value>(&t).ok())
            .map(|v| {
                v["groups"]
                    .as_array()
                    .into_iter()
                    .flatten()
                    .filter_map(|e| Some((e["id"].as_str()?.to_owned(), e.clone())))
                    .collect()
            })
            .unwrap_or_default()
    } else {
        BTreeMap::new()
    };
    let barrier_failed: BTreeMap<&str, &str> = summary
        .iter()
        .filter(|(_, e)| e["state"] == "failed")
        .map(|(id, e)| (id.as_str(), e["reason"].as_str().unwrap_or("failed at the barrier")))
        .collect();
    let class_records: BTreeMap<String, Value> = if multiplet { summary.clone() } else { BTreeMap::new() };
    let (mut total_decorations, mut total_zero_dec) = (0usize, 0usize);
    for g in plan["groups"].as_array().into_iter().flatten() {
        // a class refused before generation (no tuple, no legs) is no group
        if !multiplet && g["legs"].as_array().is_none_or(|l| l.is_empty()) {
            continue;
        }
        let id = g["id"].as_str().unwrap_or("").to_owned();
        let sel = selection.as_ref().map(|s| s.get(&id));
        // In the run = in the stage scope AND in the explicit selection (when there is one); decided BEFORE any run
        // count, empty proof or expected output
        let selected = matches!(sel, Some(Some(_)));
        let in_scope = match in_stage_scope(scope, multiplet, g, selected) {
            Ok(true) => true,
            Ok(false) => {
                *outside.entry(g["status"].as_str().unwrap_or("unlisted").to_owned()).or_default() += 1;
                outside_graphs += g["graphs"]["total"].as_u64().unwrap_or(0) as usize;
                false
            }
            Err(e) => {
                scope_refusals.push(e);
                false
            }
        };
        let in_run = in_scope
            && match &sel {
                None => true,
                Some(x) => x.is_some(),
            };
        let class_status = if multiplet {
            g["status"].as_str().map(str::to_owned)
        } else {
            None
        };
        if let Some(cs) = class_status.as_deref().filter(|s| *s != "generated") {
            // a class of the plan /3 without units: proved empty (its proof's route) or refused (its name)
            if !in_run {
                continue;
            }
            let state = if cs == "proved empty" {
                "proved_empty"
            } else {
                "refused"
            };
            *t.entry(state).or_default() += 1;
            *t.entry("terminal").or_default() += 1;
            let stage = g["stage"].as_str().unwrap_or("unlisted").to_owned();
            *stage_acc.entry(stage).or_default().0.entry(state).or_default() += 1;
            groups_out.push(json!({
                "id": id,
                "state": state,
                "class_status": cs,
                "detail": g["proof"]["route"].as_str().map(|r| format!("route {r}"))
                    .or_else(|| g["refusal"]["name"].as_str().map(str::to_owned)),
                "graphs_done": 0,
                "graphs_total": 0,
                "chunks_done": 0,
                "chunks_total": 0,
                "basis_dimension": g["basis"]["dimension"],
            }));
            continue;
        }
        let total = g["graphs"]["total"].as_u64().map(|n| n as usize);
        let bounds = chunk_bounds(total.unwrap_or(0), max_chunk);
        let chosen: Vec<usize> = match sel.flatten() {
            Some(Some(set)) => set.iter().copied().filter(|k| *k < bounds.len()).collect(),
            _ => (0..bounds.len()).collect(),
        };
        let acc = group_acc.get(&id).cloned().unwrap_or_default();
        let (mut cdone, mut gdone) = (0usize, 0usize);
        let (mut unclean, mut cleaned) = (0usize, 0usize);
        let (mut decorations, mut zero_dec, mut zero_graphs) = (0usize, 0usize, 0usize);
        let mut failure: Option<(String, Option<String>)> = None;
        let mut running = false;
        for k in &chosen {
            let u = unit_id(&id, *k);
            let (a, b) = bounds[*k];
            match chunk_states.get(&u) {
                Some(s) if s.done => {
                    cdone += 1;
                    gdone += b - a;
                    unclean += s.unclean;
                    cleaned += s.cleaned;
                    decorations += s.decorations;
                    zero_dec += s.zero_dec;
                    zero_graphs += s.zero_graphs;
                    // computed, but a check failed: its group has no sum
                    if let Some(f) = &s.failure {
                        failure.get_or_insert(f.clone());
                    }
                }
                Some(s) if s.failure.is_some() => {
                    failure.get_or_insert(s.failure.clone().expect("failure"));
                }
                _ => {
                    if let Some((n, _)) = running_units.get(&u) {
                        running = true;
                        gdone += (*n).min(b - a);
                    }
                }
            }
        }
        let no_graphs = total == Some(0) || (total.is_none() && !g["no_graphs_reason"].is_null());
        if unclean > 0 {
            // the port refuses a record with a raised check flag: the group is never done
            failure.get_or_insert((format!("unclean records: {unclean}"), None));
        }
        // a group the CURRENT barrier's summary calls failed (e.g. its sum failed) is failed, with that reason
        if let Some(reason) = barrier_failed.get(id.as_str()) {
            failure.get_or_insert((format!("barrier: {}", sanitize(reason)), None));
        }
        if !in_run {
            continue;
        }
        if multiplet {
            expected_classes.push(id.clone());
        }
        let state = if no_graphs {
            "no_graphs"
        } else if failure.is_some() {
            "failed"
        } else if !chosen.is_empty() && cdone == chosen.len() {
            if chosen.len() == bounds.len() {
                "done"
            } else {
                "waiting"
            }
        } else if running {
            "running"
        } else {
            "waiting"
        };
        let measured = acc.first_start.is_some();
        let partial = chosen.len() < bounds.len();
        let stage = g["stage"].as_str().unwrap_or("unlisted").to_owned();
        {
            let e = stage_acc.entry(stage).or_default();
            *e.0.entry(state).or_default() += 1;
            e.1 += total.unwrap_or(0);
            e.2 += gdone;
            e.3 += if measured { acc.cpu } else { 0.0 };
            e.4 += unclean;
            e.5 += cleaned;
        }
        total_unclean += unclean;
        total_cleaned += cleaned;
        let terminal_here = matches!(state, "done" | "failed" | "no_graphs")
            || (partial && !chosen.is_empty() && cdone == chosen.len());
        *t.entry(state).or_default() += 1;
        if terminal_here {
            *t.entry("terminal").or_default() += 1;
        }
        match total {
            Some(n) => graphs_total += n,
            None if !no_graphs => graphs_total_known = false,
            None => {}
        }
        graphs_done += gdone;
        let end = if terminal_here { acc.last_end } else { None };
        // a wall time is never negative: when the realtime clocks of the group's attempts disagree (an end before
        // the first start) it is unknown (null) with a note
        let wall = acc.first_start.map(|s| end.unwrap_or(wall_now) - s);
        let wall = match wall {
            Some(w) if w < 0.0 => {
                notes.push(format!(
                    "wall time of {id} unknown: the clocks of its attempts disagree (an end {:.3} s before the first start)",
                    -w
                ));
                None
            }
            w => w,
        };
        groups_out.push(json!({
            "id": id,
            "state": state,
            "graphs_done": gdone,
            "graphs_total": total,
            "cpu_seconds": measured.then(|| round3(acc.cpu)),
            "wall_seconds": if measured { wall.map(round3) } else { None },
            "peak_memory_bytes": measured.then(|| acc.peak as u64),
            "started_utc": acc.first_start.map(utc_stamp_of),
            "finished_utc": end.map(utc_stamp_of),
            "chunks_done": cdone,
            "chunks_total": bounds.len(),
            "failure": failure.map(|(r, gid)| json!({"reason": r, "graph": gid})),
            "unclean_records": unclean,
            "cleaned_records": cleaned,
        }));
        if partial {
            let last = groups_out.last_mut().expect("pushed");
            last["chunks_in_run"] = json!(chosen.len());
        }
        if multiplet {
            // per class: its status, basis dimension, graphs (above), decorations and computed zeros of the
            // chunks done, unclean and cleaned counts (above), the barrier's class record
            total_decorations += decorations;
            total_zero_dec += zero_dec;
            let last = groups_out.last_mut().expect("pushed");
            last["class_status"] = json!(class_status);
            last["basis_dimension"] = g["basis"]["dimension"].clone();
            last["decorations_done"] = json!(decorations);
            last["computed_zero_decorations_done"] = json!(zero_dec);
            last["computed_zero_graphs_done"] = json!(zero_graphs);
            last["class_record"] = class_records.get(&id).map_or(Value::Null, |e| {
                json!({"state": e["state"], "sha256": e["sha256"], "keys": e["keys"],
                       "decorations": e["decorations"], "computed_zero_decorations": e["computed_zero_decorations"],
                       "reason": e["reason"]})
            });
        }
    }
    let terminal = t.remove("terminal").unwrap_or(0);
    let in_run_groups: usize = t.values().sum();
    let driver_live = inp.run.is_some_and(|run| {
        let layout = Layout::new(run);
        let interval = cfg_opt
            .as_ref()
            .map(|(c, _)| c.limits.status_interval_s)
            .unwrap_or(30.0);
        let nodes = cfg_opt.as_ref().map(|(c, _)| c.run.nodes).unwrap_or(1);
        // a node's driver is live exactly while it holds its node lock (`drive` takes it first and keeps it to its
        // end; the kernel drops it when the process dies, also on SIGKILL), read from the kernel's lock table
        // without taking the lock; only where that cannot be read (no lock file, a network file system, no lock
        // table) the age of the node's status file decides, as before (it said `running` for up to 2 minutes after
        // a killed driver)
        (0..nodes).any(|n| match node_lock_held(&layout.node_lock(n)) {
            Some(held) => held,
            None => gammaloop_renorm::fsutil::age_s(&layout.status(n))
                .is_some_and(|a| a < (3.0 * interval).max(120.0)),
        })
    });
    let any_work = !ledger.is_empty() || !live.is_empty() || !chunk_states.is_empty();
    // A stage-scope refusal leaves the run never terminal (never `finished`, no gate binding), each one named
    let all_terminal = terminal == in_run_groups && scope_refusals.is_empty();
    for r in &scope_refusals {
        notes.push(format!("stage scope refused: {}", sanitize(r)));
    }
    let mut state = run_state(live_engine, driver_live, any_work, all_terminal, &barrier).to_owned();
    let why = bnow.as_ref().and_then(|b| b.why.clone());
    let outputs_changed = bnow.as_ref().and_then(|b| b.outputs_changed.clone());
    if let (true, Some(changed)) = (state == "finished", &outputs_changed) {
        // a current, passed record whose files are not as recorded: the driver fails such a barrier by name
        // (`barrier_files_changed`); a stop-and-report state, never finished
        state = "barrier_failed".into();
        notes.push(format!("barrier failed: its outputs are not the files it recorded: {}", sanitize(changed)));
    } else if matches!(state.as_str(), "barrier_failed" | "barrier_pending") {
        notes.push(match &why {
            Some(w) => format!("{} ({})", barrier.note(), sanitize(w)),
            None => barrier.note(),
        });
    }
    let run_end = if state == "running" {
        None
    } else {
        run_acc.last_end
    };
    let wall = run_acc.first_start.map(|s| run_end.unwrap_or(wall_now) - s);
    let wall = match wall {
        Some(w) if w < 0.0 => {
            notes.push(format!(
                "wall time of the run unknown: the clocks of its attempts disagree (an end {:.3} s before the first start)",
                -w
            ));
            None
        }
        w => Some(w.unwrap_or(0.0)),
    };
    let sha = |p: &Option<PathBuf>, s: &mut ShaCache| p.as_ref().and_then(|p| s.sha(p));
    let engine_commit = engine_path
        .as_ref()
        .and_then(|p| std::fs::read_to_string(p.with_extension("commit")).ok())
        .map(|s| s.trim().to_owned());
    let frozen = inp
        .run
        .and_then(|run| std::fs::read_to_string(crate::groups::frozen_path(run)).ok())
        .and_then(|t| serde_json::from_str::<Value>(&t).ok());
    let key_form = inp
        .run
        .and_then(|run| std::fs::read_to_string(crate::groups::frozen_key_form_path(run)).ok());
    let engine_commit = frozen
        .as_ref()
        .and_then(|f| f["engine_commit"].as_str().map(str::to_owned))
        .or(engine_commit);
    let mut doc = json!({
        "format": STATUS_FORMAT,
        "updated_utc": utc_stamp(),
        "run_id": inp.run_id,
        "started_utc": run_acc.first_start.map(utc_stamp_of),
        "engine": {"commit": engine_commit, "binary_sha256": sha(&engine_path, shas)},
        "model_sha256": sha(&model_path, shas),
        "plan_sha256": shas.sha(&plan_path),
        "key_form": key_form,
        // the identifiers the run is frozen to at its first plan (null before): the runner refuses to continue
        // with others
        "frozen": frozen.as_ref().map(|f| json!({
            "engine_commit": f["engine_commit"],
            "engine_sha256": f["engine_sha256"],
            "model_sha256": f["model_sha256"],
            "plan_sha256": f["plan_sha256"],
            "settings_sha256": f["settings_sha256"],
            "key_form": key_form,
        })),
        "state": &state,
        "selection": selection.as_ref().map(|s| json!({"groups": s.len(), "reason": selection_reason})),
        "totals": {
            "groups": {
                "total": in_run_groups,
                "done": t.get("done").copied().unwrap_or(0),
                "running": t.get("running").copied().unwrap_or(0),
                "waiting": t.get("waiting").copied().unwrap_or(0),
                "failed": t.get("failed").copied().unwrap_or(0),
                "no_graphs": t.get("no_graphs").copied().unwrap_or(0),
            },
            "graphs": {"total": if graphs_total_known { json!(graphs_total) } else { Value::Null }, "done": graphs_done},
            "unclean_records": total_unclean,
            "cleaned_records": total_cleaned,
            "by_stage": stage_acc.iter().map(|(st, (states, total, done, cpu, unclean, cleaned))| {
                let n = |k: &str| states.get(k).copied().unwrap_or(0);
                (st.clone(), json!({
                    "groups": {"total": states.values().sum::<usize>(), "done": n("done"), "running": n("running"),
                               "waiting": n("waiting"), "failed": n("failed"), "no_graphs": n("no_graphs")},
                    "graphs": {"total": total, "done": done},
                    "cpu_seconds": round3(*cpu),
                    "unclean_records": unclean,
                    "cleaned_records": cleaned,
                }))
            }).collect::<serde_json::Map<_, _>>(),
            "cpu_seconds": round3(run_acc.cpu),
            "cpu_seconds_rule": "user + system seconds of every engine process of the run so far (wait4 rusage at its end; /proc/<pid>/stat while it runs; the last reading of a killed one)",
            "wall_seconds": wall.map(round3),
            "peak_memory_bytes": run_acc.peak as u64,
            "engine_processes": {"ended": ledger.len(), "running": live.iter().filter(|(_, a)| *a).count(),
                                 "killed_without_ledger_line": live.iter().filter(|(_, a)| !*a).count()},
        },
        "notes": notes,
        "groups": groups_out,
    });
    if multiplet {
        // the multiplet route: its header (the frozen identifiers in full, by name) and the class counts
        doc["formulation"] = json!(crate::multiplet::FORMULATION);
        doc["frozen"] = frozen.clone().unwrap_or(Value::Null);
        doc["frozen"]["key_form"] = json!(key_form);
        doc["index_model_sha256"] = plan["index_model_sha256"].clone();
        doc["row_form"] = frozen.as_ref().map_or(Value::Null, |f| f["row_form"].clone());
        doc["contraction_tool"] = frozen.as_ref().map_or(Value::Null, |f| {
            json!({"commit": f["contraction_tool_commit"], "sha256": f["contraction_tool_sha256"]})
        });
        doc["totals"]["groups"]["proved_empty"] = json!(t.get("proved_empty").copied().unwrap_or(0));
        doc["totals"]["groups"]["refused"] = json!(t.get("refused").copied().unwrap_or(0));
        doc["totals"]["classes_in_plan"] = plan["totals"].clone();
        doc["totals"]["decorations_done"] = json!(total_decorations);
        doc["totals"]["computed_zero_decorations_done"] = json!(total_zero_dec);
        // The run's totals above count the classes IN the scope; the plan's classes outside it, apart (plan-wide);
        // nothing is added under `full` without a refusal (the document as before)
        if scope.is_restricted() || !scope_refusals.is_empty() {
            doc["stage_scope"] = json!({
                "scope": scope.label(),
                "stages": scope.stages(),
                "outside_scope": {"classes": outside, "graphs": outside_graphs},
                "refusals": scope_refusals.iter().map(|r| sanitize(r)).collect::<Vec<_>>(),
            });
        }
        // only under a cut: the totals above are then those of the graphs without a counterterm vertex
        vertex_cut.stamp(&mut doc);
    }
    // what the end gate's verdict must bind to: computed only for a run that would be finished
    if let (true, Some(run)) = (state == "finished", inp.run) {
        doc["gate_binding"] = json!({
            "plan_sha256": sha256_file(&plan_path).ok(),
            "barrier_sha256": bnow.as_ref().and_then(|b| b.record_sha256.clone()),
            "outputs_digest": outputs_digest(run, &expected_classes),
        });
    }
    Ok(doc)
}

/// Whether every group of the run is RESOLVED by the status's own reading of the results: every chosen chunk done
/// or failed (a quarantine mark without a result is a failure), or a group without units. The driver's scan is
/// made only then (module documentation).
fn every_group_resolved(
    plan: &Value,
    multiplet: bool,
    selection: Option<&BTreeMap<String, Option<BTreeSet<usize>>>>,
    chunk_states: &BTreeMap<String, ChunkState>,
    max_chunk: usize,
) -> bool {
    // A `/3` plan's stage scope (the one filter: the same as the status's main loop); a scope refusal
    // (`plan_scope`, `in_stage_scope`) is never resolved
    let Ok(scope) = plan_scope(plan, multiplet) else {
        return false;
    };
    if multiplet && VertexCut::read_stamp(plan).is_err() {
        return false;
    }
    for g in plan["groups"].as_array().into_iter().flatten() {
        if !multiplet && g["legs"].as_array().is_none_or(|l| l.is_empty()) {
            continue;
        }
        let id = g["id"].as_str().unwrap_or("");
        let sel = selection.map(|s| s.get(id));
        match in_stage_scope(scope, multiplet, g, matches!(sel, Some(Some(_)))) {
            Ok(true) => {}
            Ok(false) => continue,
            Err(_) => return false,
        }
        if matches!(sel, Some(None)) {
            continue;
        }
        if multiplet && g["status"].as_str() != Some("generated") {
            continue;
        }
        let total = g["graphs"]["total"].as_u64().map(|n| n as usize);
        if total == Some(0) || (total.is_none() && !g["no_graphs_reason"].is_null()) {
            continue;
        }
        let bounds = chunk_bounds(total.unwrap_or(0), max_chunk);
        let chosen: Vec<usize> = match sel.flatten() {
            Some(Some(set)) => set.iter().copied().filter(|k| *k < bounds.len()).collect(),
            _ => (0..bounds.len()).collect(),
        };
        if chosen.is_empty() {
            return false;
        }
        for k in chosen {
            if !chunk_states.get(&unit_id(id, k)).is_some_and(|s| s.done || s.failure.is_some()) {
                return false;
            }
        }
    }
    true
}

/// The stage scope of a plan: a `/3` plan's checked stamp ([`StageScope::read_stamp`]; `UnknownStageScope`
/// by name); `full` for any other plan (no stage scope).
fn plan_scope(plan: &Value, multiplet: bool) -> std::result::Result<StageScope, String> {
    if multiplet { StageScope::read_stamp(plan) } else { Ok(StageScope::Full) }
}

/// Whether the plan row `g` is in the stage scope `scope` (always on a plan that is not `/3`), the scheduler's rule
/// (`multiplet.rs`, `in_scope`; `groups.rs`, `selection`). `Err` names, row first, a row the scope cannot place
/// ([`StageScope::admits`]: `UnlistedStageInScope`, `UnknownStageScope`) or one the explicit selection names outside
/// it (`StageOutOfScope`, as the scheduler refuses it).
fn in_stage_scope(scope: StageScope, multiplet: bool, g: &Value, selected: bool) -> std::result::Result<bool, String> {
    if !multiplet {
        return Ok(true);
    }
    let id = g["id"].as_str().unwrap_or("");
    match scope.admits(g["stage"].as_str()) {
        Ok(false) if selected => Err(format!(
            "StageOutOfScope: {id} is selected and of stage {}, outside the plan's stage scope {scope} (refused)",
            g["stage"]
        )),
        Ok(b) => Ok(b),
        Err(e) => Err(match e.split_once(": ") {
            Some((name, rest)) => format!("{name}: {id}: {rest}"),
            None => format!("{id}: {e}"),
        }),
    }
}

fn lf_updated(p: &Path) -> Option<f64> {
    let m = std::fs::metadata(p).ok()?.modified().ok()?;
    Some(m.duration_since(std::time::UNIX_EPOCH).ok()?.as_secs_f64())
}

fn round3(x: f64) -> f64 {
    (x * 1000.0).round() / 1000.0
}

fn arg_values(args: &[String], key: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < args.len() {
        if args[i] == key && i + 1 < args.len() {
            out.push(args[i + 1].clone());
            i += 2;
        } else {
            i += 1;
        }
    }
    out
}

fn arg(args: &[String], key: &str) -> Option<String> {
    arg_values(args, key).into_iter().next()
}

/// `groups-status` (module documentation).
pub fn status_main(args: &[String]) -> Result<i32> {
    let plan = PathBuf::from(arg(args, "--plan").ok_or_else(|| eyre!("--plan is required"))?);
    let out = PathBuf::from(arg(args, "--out").ok_or_else(|| eyre!("--out is required"))?);
    let run = arg(args, "--run").map(PathBuf::from);
    let copies: Vec<PathBuf> = arg_values(args, "--copy-to")
        .into_iter()
        .map(PathBuf::from)
        .collect();
    let run_id = arg(args, "--run-id").unwrap_or_else(|| "twoloop".into());
    let engine = arg(args, "--engine").map(PathBuf::from);
    let model = arg(args, "--model").map(PathBuf::from);
    let interval: f64 = arg(args, "--interval")
        .unwrap_or_else(|| "30".into())
        .parse()?;
    // a finite number of seconds that a Duration holds (`inf` or `1e400` panicked: checked before the one-second
    // minimum, which turned NaN and -inf into one second)
    if !interval.is_finite() {
        return Err(eyre!("groups-status: --interval {interval}: not a finite number (refused)"));
    }
    let interval = std::time::Duration::try_from_secs_f64(interval.max(1.0))
        .map_err(|e| eyre!("groups-status: --interval {interval}: {e} (refused)"))?;
    let once = args.iter().any(|a| a == "--once");
    let gate = arg(args, "--gate-verdict").map(PathBuf::from);
    // a verdict binds to an attempt: `--attempt` is required with `--gate-verdict`
    let attempt = arg(args, "--attempt");
    // The gate's own seal, for a direct verdict (`gate_state_in`)
    let sealed = arg(args, "--frozen").map(PathBuf::from);
    if gate.is_some() && attempt.as_deref().is_none_or(str::is_empty) {
        return Err(eyre!("groups-status: --gate-verdict needs --attempt ID (refused)"));
    }
    let mut cache = ShaCache::default();
    loop {
        let mut doc = status_document(
            &StatusInputs {
                plan: &plan,
                run: run.as_deref(),
                run_id: &run_id,
                engine: engine.as_deref(),
                model: model.as_deref(),
                config: None,
            },
            &mut cache,
        )?;
        if let (Some(verdict), Some(_)) = (&gate, &run) {
            apply_gate_in(&mut doc, verdict, attempt.as_deref().unwrap_or(""), run.as_deref(), sealed.as_deref());
        }
        let bytes = serde_json::to_string_pretty(&doc)? + "\n";
        write_atomic(&out, bytes.as_bytes())?;
        for c in &copies {
            write_atomic(c, bytes.as_bytes())?;
        }
        if once {
            return Ok(0);
        }
        std::thread::sleep(interval);
    }
}

/// The groups `groups-dots` generates, the largest first (they take longest): those with graphs, in the plan's stage
/// scope (a restricted plan makes no DOT of a class it excludes; the scheduler's `in_scope`, set by the plan's reader;
/// every group of a `/2` plan and under `full`), and in the explicit selection when there is one.
///
/// # Errors
///
/// `StageOutOfScope`: the explicit selection names a group outside the scope (as the scheduler refuses it).
pub(crate) fn dots_todo(
    plan: Vec<crate::groups::PlannedGroup>,
    wanted: Option<&BTreeSet<String>>,
) -> Result<Vec<crate::groups::PlannedGroup>> {
    let outside: Vec<String> = plan
        .iter()
        .filter(|g| !g.in_scope && wanted.is_some_and(|w| w.contains(&g.id)))
        .map(|g| format!("{} (stage {})", g.id, g.stage))
        .collect();
    if !outside.is_empty() {
        return Err(eyre!(
            "StageOutOfScope: [backend] groups names {} outside the plan's stage scope (refused)",
            outside.join(", ")
        ));
    }
    let mut todo: Vec<crate::groups::PlannedGroup> = plan
        .into_iter()
        .filter(|g| g.in_scope)
        .filter(|g| g.total.is_some_and(|n| n > 0))
        .filter(|g| wanted.is_none_or(|w| w.contains(&g.id)))
        .collect();
    todo.sort_by_key(|g| std::cmp::Reverse(g.total.unwrap_or(0)));
    Ok(todo)
}

/// `groups-dots` (module documentation).
pub fn dots_main(args: &[String]) -> Result<i32> {
    let run = PathBuf::from(arg(args, "--run").ok_or_else(|| eyre!("--run is required"))?);
    let jobs: usize = arg(args, "--jobs").unwrap_or_else(|| "4".into()).parse()?;
    let cfg = RunConfig::load(&run)?;
    let inputs = cfg.resolved_inputs(&run);
    let get = |k: &str| {
        inputs
            .get(k)
            .cloned()
            .ok_or_else(|| eyre!("the run has no input {k:?}"))
    };
    // exact integers (targeted port, guard 3): the gate's ONE reader of the config's order (a missing or mistyped
    // order was read as 2, a negative or oversized one narrowed by `as u32`); the chunk size narrowed by name (a
    // negative one was cast by `as usize`)
    let order = crate::groups_gate::config_order(&cfg.backend, "groups_status::dots_main")?;
    let max: usize = feynkit_renorm::exact_int::narrow(
        "groups_status::dots_main",
        "the config's max_graphs_per_chunk",
        cfg.backend
            .get("max_graphs_per_chunk")
            .and_then(|v| v.as_integer())
            .ok_or_else(|| eyre!("[backend] max_graphs_per_chunk"))?,
    )?;
    let model = get("rules")?;
    let row_form = cfg.backend.get("row_form").and_then(|v| v.as_str()).map(str::to_owned);
    // On the multiplet route THE shared admission of the run (the plan's order, the pre-use record with the
    // configured pin and the rank table, any existing freeze compared) BEFORE any generation, reuse or write of the
    // DOT cache the workers reuse; the component route as before
    if let (Some(_), Some(form)) =
        (crate::multiplet::route(&model, &get("plan")?, row_form.as_deref())?, row_form.as_deref())
    {
        let pins = crate::multiplet::RunPins::of_backend(&cfg.backend)?;
        crate::multiplet::admit_before_dots(&run, &inputs, form, &pins)?;
    }
    // The run's vertex cut, as its config states it (the plan's must be the same: `read_any_plan`)
    let cut = crate::multiplet::RunPins::of_backend(&cfg.backend)?.vertex_cut;
    let plan = crate::groups::read_any_plan(&inputs, order, max, row_form.as_deref(), cut)?;
    let wanted: Option<BTreeSet<String>> = cfg
        .backend
        .get("groups")
        .and_then(|v| v.as_array())
        .map(|a| {
            a.iter()
                .filter_map(|x| x.as_str())
                .map(|s| s.rsplit_once('#').map_or(s, |(g, _)| g).to_owned())
                .collect()
        });
    let todo = dots_todo(plan, wanted.as_ref())?;
    let generator = load_generator(&model)?;
    let queue = Mutex::new(todo.into_iter());
    let errors = Mutex::new(Vec::new());
    std::thread::scope(|s| {
        for _ in 0..jobs.max(1) {
            s.spawn(|| {
                loop {
                    let Some(g) = queue.lock().expect("lock").next() else {
                        break;
                    };
                    let t = std::time::Instant::now();
                    match ensure_dots_cut(
                        &run,
                        &generator,
                        &g.id,
                        &g.class_fields,
                        &g.tuple,
                        order,
                        g.total.unwrap_or(0),
                        cut,
                    ) {
                        Ok(l) => eprintln!(
                            "{} {}: {} graphs in {:.1} s",
                            utc_stamp(),
                            g.id,
                            l.ids.len(),
                            t.elapsed().as_secs_f64()
                        ),
                        Err(e) => {
                            eprintln!("{} {}: ERROR {e:#}", utc_stamp(), g.id);
                            errors
                                .lock()
                                .expect("lock")
                                .push(format!("{}: {e:#}", g.id));
                        }
                    }
                }
            });
        }
    });
    let e = errors.into_inner().expect("lock");
    if e.is_empty() {
        Ok(0)
    } else {
        Err(eyre!("{} groups failed: {}", e.len(), e.join("; ")))
    }
}

/// Whether a result's proof is that of the run as configured now: the configuration's science digest `science_sha`,
/// the back-end's build of build.json (`build`, if it reads) and the current sha256 `cur` of every input the result
/// names.
pub fn proof_is_current(proof: &Proof, science_sha: &str, build: Option<&Value>, cur: &BTreeMap<String, String>) -> bool {
    proof.science_sha256 == science_sha
        && build.is_none_or(|b| b["proof"]["build"].as_str() == Some(proof.build.as_str()))
        && proof.inputs.iter().all(|(k, v)| cur.get(k) == Some(v))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A result counts as current only under the configuration's science digest, the recorded build and the current
    /// inputs.
    #[test]
    fn a_result_is_current_only_under_the_configurations_science() {
        let proof = Proof {
            build: "b".into(),
            exe_sha256: "e".into(),
            science_sha256: "s1".into(),
            inputs: BTreeMap::from([("in".to_owned(), "h".to_owned())]),
        };
        let cur = BTreeMap::from([("in".to_owned(), "h".to_owned())]);
        let build = serde_json::json!({"proof": {"build": "b"}});
        assert!(proof_is_current(&proof, "s1", Some(&build), &cur));
        assert!(proof_is_current(&proof, "s1", None, &cur));
        assert!(!proof_is_current(&proof, "s2", Some(&build), &cur), "another science");
        assert!(!proof_is_current(&proof, "s1", Some(&serde_json::json!({"proof": {"build": "c"}})), &cur));
        assert!(!proof_is_current(&proof, "s1", None, &BTreeMap::new()), "an input changed");
    }

    #[test]
    fn paths_are_removed_from_reasons() {
        assert_eq!(
            sanitize("could not read '/common/x/y.json': no such file"),
            "could not read '<path>': no such file"
        );
        assert_eq!(sanitize("a /home/u/file b"), "a <path> b");
        assert_eq!(sanitize("ratio 1/2 and a/b"), "ratio 1/2 and a/b");
    }

    #[test]
    fn the_failed_graph_is_read_from_the_message() {
        assert_eq!(
            failed_graph("group B_gh_B__B_gh_B chunk 0: graph B_gh_B-5cc6131159: failed: panic")
                .as_deref(),
            Some("B_gh_B-5cc6131159")
        );
        assert_eq!(failed_graph("rss guard"), None);
    }

    /// The status of a run directory whose configuration does not exist yet is the plan-only document (one read of
    /// the configuration per document).
    #[test]
    fn the_status_of_a_run_without_its_configuration_is_the_plan_only_document() {
        let dir = tempfile::tempdir().unwrap();
        let plan = dir.path().join("plan.json");
        std::fs::write(&plan, r#"{"chunk_rule": {"max_graphs_per_chunk": 98}, "groups": []}"#).unwrap();
        let out = dir.path().join("status.json");
        let run = dir.path().join("run");
        let args: Vec<String> = ["--plan", plan.to_str().unwrap(), "--out", out.to_str().unwrap(), "--run",
            run.to_str().unwrap(), "--once"].iter().map(|s| (*s).to_owned()).collect();
        assert_eq!(status_main(&args).unwrap(), 0);
        assert!(out.exists());
    }

    /// The live status counts each engine process once: beside its live file, the temporary file of
    /// `write_atomic` (the same payload while an update is synced and renamed) and a file of any other name are
    /// not live files. A running process (this one) and a killed one (a reaped child), each with 39.55 CPU
    /// seconds.
    #[test]
    fn a_temporary_copy_of_a_live_file_is_not_counted() {
        use gammaloop_renorm::fsutil::{host_name, tmp_name};
        let dir = tempfile::tempdir().unwrap();
        let plan = dir.path().join("plan.json");
        std::fs::write(
            &plan,
            r#"{"chunk_rule": {"max_graphs_per_chunk": 98}, "groups": []}"#,
        )
        .unwrap();
        let mut reaped = std::process::Command::new("true").spawn().unwrap();
        let dead_pid = reaped.id() as i32;
        reaped.wait().unwrap();
        for (pid, running, killed) in [(std::process::id() as i32, 1, 0), (dead_pid, 0, 1)] {
            let run = dir.path().join(format!("run-{pid}"));
            let now = now_s();
            let lf = LiveFile {
                unit: "W_W_W_gh_W__W_W_W_gh_W#0".into(),
                group: "W_W_W_gh_W__W_W_W_gh_W".into(),
                chunk: 0,
                chunks: 36,
                attempt: format!("{}-unit-{pid}-1", host_name()),
                pid,
                host: host_name(),
                started_utc: utc_stamp_of(now - 60.0),
                started_s: now - 60.0,
                updated_utc: utc_stamp_of(now),
                updated_s: now,
                cpu_seconds: 39.55,
                rss_bytes: 1e9,
                peak_rss_bytes: 2e9,
                graphs_done: 3,
                graphs: 98,
                role: "engine".into(),
            };
            let payload = serde_json::to_string(&lf).unwrap();
            let live = live_path(&run, &lf.unit, pid);
            write_atomic(&live, payload.as_bytes()).unwrap();
            let status = |run: &Path| {
                status_document(
                    &StatusInputs {
                        plan: &plan,
                        run: Some(run),
                        run_id: "live-race",
                        engine: None,
                        model: None,
                        config: None,
                    },
                    &mut ShaCache::default(),
                )
                .unwrap()
            };
            let counted = |status: &Value| {
                (
                    status["totals"]["engine_processes"]["running"].clone(),
                    status["totals"]["engine_processes"]["killed_without_ledger_line"].clone(),
                    status["totals"]["cpu_seconds"].clone(),
                )
            };
            let once = (json!(running), json!(killed), json!(39.55));
            assert_eq!(
                counted(&status(&run)),
                once,
                "pid {pid}: the live file alone"
            );
            let temporary = tmp_name(&live);
            std::fs::write(&temporary, &payload).unwrap();
            let planted = live.with_file_name(format!(
                ".{}.tmp.planted",
                live.file_name().unwrap().to_string_lossy()
            ));
            std::fs::write(&planted, &payload).unwrap();
            assert_eq!(
                std::fs::read_dir(live.parent().unwrap()).unwrap().count(),
                3
            );
            assert_eq!(
                counted(&status(&run)),
                once,
                "pid {pid}: the live file beside {} and {}",
                temporary.display(),
                planted.display()
            );
        }
    }

    /// A run directory the status reads: a plan of two groups of three graphs (one chunk each), the phase's
    /// manifest and `plan.json`, `build.json` (build `b`, executable `e`), and one CURRENT result file per chunk
    /// (its input hash the driver's for that build; no declared input). Returns (plan, run).
    pub(crate) mod mini {
        use super::super::*;
        use gammaloop_renorm::chunkfile::{Proof, RESULT_SCHEMA, ResultHeader, UnitResult, write_result};
        use gammaloop_renorm::driver::BarrierRecord;
        use gammaloop_renorm::manifest::{Chunk, Manifest};

        pub const GROUPS: [&str; 2] = ["G_A", "G_B"];

        /// A `Values` outcome of a chunk with these checks and this record.
        pub fn values(checks: &[(&str, bool)], record: Value) -> UnitOutcome {
            UnitOutcome::Values {
                rows: vec![],
                checks: checks.iter().map(|(k, v)| ((*k).to_owned(), *v)).collect(),
                record,
            }
        }

        /// The chunk outcome of a group record whose members are the chunk (the groups back-end's checks).
        pub fn clean() -> UnitOutcome {
            values(
                &[
                    ("every_graph_of_the_chunk_ok", true),
                    ("no_unclean_record", true),
                    ("group_record_members_are_the_chunk", true),
                ],
                json!({"graphs": 3, "unclean_records": 0, "cleaned_records": 0}),
            )
        }

        pub fn make(dir: &Path, outcomes: [UnitOutcome; 2]) -> (PathBuf, PathBuf) {
            let groups: Vec<Value> = GROUPS
                .iter()
                .map(|g| json!({"id": g, "legs": ["x", "y"], "graphs": {"total": 3}, "stage": "s"}))
                .collect();
            let plan = json!({"chunk_rule": {"max_graphs_per_chunk": 10}, "groups": groups});
            let ran: Vec<(&str, UnitOutcome)> = GROUPS.into_iter().zip(outcomes).collect();
            make_run(dir, &plan, &GROUPS, ran)
        }

        /// The run of `plan` (written as `plan.json`): the phase's classes `classes`, and one chunk of one unit per
        /// group of `ran` with its CURRENT result; every other group never ran (no unit, no result).
        pub fn make_run(dir: &Path, plan_doc: &Value, classes: &[&str], ran: Vec<(&str, UnitOutcome)>) -> (PathBuf, PathBuf) {
            let plan = dir.join("plan.json");
            std::fs::write(&plan, serde_json::to_string(plan_doc).unwrap()).unwrap();
            let run = dir.join("run");
            std::fs::create_dir_all(&run).unwrap();
            // one declared run input (read by no unit): the barrier records its sha256 (`input_shas`)
            // exact integers: the config names its order (a missing one is not read as 2)
            let config = "[inputs]\nsettings = \"settings.toml\"\n[backend]\nname = \"groups\"\norder = 2\nmax_graphs_per_chunk = 10\n";
            std::fs::write(run.join("config.toml"), config).unwrap();
            std::fs::write(run.join("settings.toml"), "x = 1\n").unwrap();
            let cfg = RunConfig::load(&run).unwrap();
            let layout = Layout::new(&run);
            let mut chunks = Vec::new();
            let (ran, outcomes): (Vec<&str>, Vec<UnitOutcome>) = ran.into_iter().unzip();
            for (k, g) in ran.iter().enumerate() {
                let unit: gammaloop_renorm::backend::UnitSpec = serde_json::from_value(json!({
                    "id": unit_id(g, 0), "class": g, "stratum": "2pt-gh0", "loops": 2, "sort_key": "a",
                    "predicted_s": 1.0, "predicted_rss_mb": 1.0,
                }))
                .unwrap();
                chunks.push(Chunk {
                    id: format!("c{k}"),
                    phase: PHASE.into(),
                    class: (*g).into(),
                    stratum: "2pt-gh0".into(),
                    priority: 1,
                    predicted_s: 1.0,
                    predicted_rss_mb: 1.0,
                    inputs: vec![],
                    units: vec![unit],
                });
            }
            let man = Manifest::build(
                PHASE,
                "plan-hash",
                classes.iter().map(|g| (*g).to_owned()).collect(),
                chunks.clone(),
            )
            .unwrap();
            std::fs::create_dir_all(layout.phase_dir(PHASE)).unwrap();
            man.write(&layout.manifest(PHASE)).unwrap();
            write_plan_json(&run, "plan-hash");
            let science = run_projection(&cfg).unwrap();
            let proof = Proof {
                build: "b".into(),
                exe_sha256: "e".into(),
                science_sha256: science.sha256.clone(),
                inputs: Default::default(),
            };
            std::fs::write(run.join("build.json"), json!({"build": "b|exe:e", "proof": proof}).to_string()).unwrap();
            for (chunk, outcome) in chunks.iter().zip(outcomes) {
                let header = ResultHeader {
                    schema: RESULT_SCHEMA.into(),
                    phase: PHASE.into(),
                    item: chunk.id.clone(),
                    chunk: chunk.id.clone(),
                    class: chunk.class.clone(),
                    input_hash: gammaloop_renorm::manifest::input_hash(
                        &chunk.id,
                        "b|exe:e",
                        &science.text,
                        &chunk.units,
                        &Default::default(),
                    )
                    .unwrap(),
                    build: "b|exe:e".into(),
                    units: vec![chunk.units[0].id.clone()],
                    deferred: vec![],
                    proof: Proof {
                        build: "b".into(),
                        exe_sha256: "e".into(),
                        science_sha256: science.sha256.clone(),
                        inputs: Default::default(),
                    },
                };
                let r = UnitResult {
                    unit: chunk.units[0].id.clone(),
                    stratum: chunk.stratum.clone(),
                    loops: 2,
                    outcome,
                    store: vec![],
                    content_sha: None,
                };
                let path = layout.chunk_result(PHASE, &chunk.class, &chunk.id);
                std::fs::create_dir_all(path.parent().unwrap()).unwrap();
                write_result(&path, &header, &[r]).unwrap();
            }
            (plan, run)
        }

        /// `phases/<phase>/plan.json` with this plan hash (what the driver writes when it plans the phase).
        pub fn write_plan_json(run: &Path, plan_hash: &str) {
            let p = Layout::new(run).phase_dir(PHASE).join("plan.json");
            std::fs::write(p, format!("{{\"phase\": \"{PHASE}\", \"plan_hash\": \"{plan_hash}\"}}\n")).unwrap();
        }

        /// A sealed barrier record of the run's CURRENT state (the state hash and input digests of the driver's
        /// scan now, as the driver writes it) and current `plan.json`, with these checks; the barrier summary
        /// `outputs/groups.json`, the class sums and the merged store, every file listed with its sha256.
        pub fn barrier(run: &Path, checks: &[(&str, bool)], summary: Value) {
            let layout = Layout::new(run);
            let dir = layout.merged_dir(PHASE);
            std::fs::create_dir_all(dir.join("outputs")).unwrap();
            let groups = dir.join("outputs").join("groups.json");
            std::fs::write(&groups, serde_json::to_string_pretty(&summary).unwrap()).unwrap();
            std::fs::write(dir.join("sums.json"), "{}").unwrap();
            std::fs::write(dir.join("store.jsonl"), "").unwrap();
            let rel = |p: &Path| p.strip_prefix(run).unwrap().to_path_buf();
            let plan = layout.phase_dir(PHASE).join("plan.json");
            let key = rel(&plan).display().to_string();
            let cfg = RunConfig::load(run).unwrap();
            let science = run_projection(&cfg).unwrap();
            let ds = driver_scan(run, &cfg, &science).unwrap().expect("a manifest");
            let mut output_files = BTreeMap::new();
            for f in gammaloop_renorm::driver::files_below(&dir.join("outputs")).unwrap() {
                output_files.insert(rel(&f).display().to_string(), sha256_file(&f).unwrap());
            }
            let mut rec = BarrierRecord {
                phase: PHASE.into(),
                state_hash: ds.state_hash.clone(),
                outputs: [("groups".to_owned(), (rel(&groups), sha256_file(&groups).unwrap()))].into(),
                checks: checks.iter().map(|(k, v)| ((*k).to_owned(), *v)).collect(),
                notes: Default::default(),
                model: None,
                incomplete: Default::default(),
                store: Default::default(),
                store_sha256: sha256_file(&dir.join("store.jsonl")).unwrap(),
                sums_sha256: sha256_file(&dir.join("sums.json")).unwrap(),
                input_shas: ds.shas.clone(),
                output_files: Some(output_files),
                duplicate_deliveries: 0,
                side_files: Some([(key, sha256_file(&plan).unwrap())].into_iter().collect()),
                record_sha256: String::new(),
            };
            rec.seal().unwrap();
            std::fs::write(dir.join("barrier.json"), serde_json::to_string(&rec).unwrap()).unwrap();
        }

        /// The summary of a barrier that summed both groups.
        pub fn both_done() -> Value {
            json!({"groups": GROUPS.iter().map(|g| json!({"id": g, "state": "done", "chunks": 1})).collect::<Vec<_>>(),
                   "done": 2, "failed": 0, "partial": 0, "no_graphs": 0})
        }

        /// The result of a chunk written again with this record (a valid file of another content).
        pub fn rewrite_result(run: &Path, class: &str, chunk: &str, record: Value) {
            let path = Layout::new(run).chunk_result(PHASE, class, chunk);
            let f = gammaloop_renorm::chunkfile::read_result(&path, None).unwrap();
            let mut units = f.units.clone();
            let UnitOutcome::Values { record: r, .. } = &mut units[0].outcome;
            *r = record;
            std::fs::remove_file(&path).unwrap();
            write_result(&path, &f.header, &units).unwrap();
        }

        pub fn status(plan: &Path, run: &Path) -> Value {
            status_document(
                &StatusInputs {
                    plan,
                    run: Some(run),
                    run_id: "mini",
                    engine: None,
                    model: None,
                    config: None,
                },
                &mut ShaCache::default(),
            )
            .unwrap()
        }
    }

    const SUM_CHECK: &str = "every_summable_group_has_its_group_record";

    /// `--interval` refuses a non-finite value by name (before its one-second minimum).
    #[test]
    fn a_non_finite_interval_is_refused_by_name() {
        for v in ["NaN", "inf", "-inf"] {
            let args: Vec<String> = ["--plan", "p.json", "--out", "o.json", "--once", "--interval", v]
                .iter()
                .map(|s| (*s).to_owned())
                .collect();
            let e = format!("{:#}", status_main(&args).unwrap_err());
            assert!(e.contains("--interval") && e.contains("not a finite number"), "{v}: {e}");
        }
    }

    /// A verified result that exists and cannot be read fails the status document naming it and the error (never
    /// `waiting`); one that does not exist is a group not done. Run as root, nothing is unreadable.
    #[test]
    fn an_unreadable_result_fails_the_status_by_name() {
        use std::os::unix::fs::PermissionsExt;
        let dir = tempfile::tempdir().unwrap();
        let (plan, run) = mini::make(dir.path(), [mini::clean(), mini::clean()]);
        let result = Layout::new(&run).chunk_result(PHASE, "G_A", "c0");
        let doc = || {
            let inp = StatusInputs { plan: &plan, run: Some(&run), run_id: "mini", engine: None, model: None, config: None };
            status_document(&inp, &mut ShaCache::default())
        };
        std::fs::set_permissions(&result, std::fs::Permissions::from_mode(0o000)).unwrap();
        let root = std::fs::read(&result).is_ok();
        let r = doc();
        std::fs::set_permissions(&result, std::fs::Permissions::from_mode(0o644)).unwrap();
        if !root {
            let e = format!("{:#}", r.unwrap_err());
            assert!(e.contains(&result.display().to_string()) && e.contains("ermission denied"), "{e}");
        }
        std::fs::remove_file(&result).unwrap();
        assert_eq!(doc().unwrap()["totals"]["groups"]["done"], 1);
    }

    /// `finished` only with the barrier record of the current plan, read and passed.
    #[test]
    fn finished_only_with_a_passed_barrier_of_the_current_plan() {
        let dir = tempfile::tempdir().unwrap();
        let (plan, run) = mini::make(dir.path(), [mini::clean(), mini::clean()]);
        let notes = |s: &Value| s["notes"].clone();
        // every group done, no barrier record yet (a drive that ended before its barrier, or phase B's units
        // done before its barrier): not finished
        let s = mini::status(&plan, &run);
        assert_eq!(s["state"], "barrier_pending");
        assert_eq!(notes(&s), json!(["barrier pending: none"]));
        assert_eq!(s["totals"]["groups"]["done"], 2);
        // the passed barrier of the current plan: finished, no note
        mini::barrier(&run, &[(SUM_CHECK, true)], mini::both_done());
        let s = mini::status(&plan, &run);
        assert_eq!(s["state"], "finished");
        assert_eq!(notes(&s), json!([]));
        // a record with a failed check: the barrier failed (drive exit 4), never finished
        mini::barrier(&run, &[(SUM_CHECK, false), ("other", true)], mini::both_done());
        let s = mini::status(&plan, &run);
        assert_eq!(s["state"], "barrier_failed");
        assert_eq!(notes(&s), json!([format!("barrier failed: {SUM_CHECK}")]));
        // ... also while the driver's status file is still fresh after the drive ended
        let node_status = Layout::new(&run).status(0);
        std::fs::create_dir_all(node_status.parent().unwrap()).unwrap();
        std::fs::write(&node_status, "{}").unwrap();
        assert_eq!(mini::status(&plan, &run)["state"], "barrier_failed");
        std::fs::remove_file(&node_status).unwrap();
        // the passed record of ANOTHER plan (phase A's during phase B): pending, not finished
        mini::barrier(&run, &[(SUM_CHECK, true)], mini::both_done());
        mini::write_plan_json(&run, "the plan of phase B");
        let s = mini::status(&plan, &run);
        assert_eq!(s["state"], "barrier_pending");
        assert_eq!(notes(&s), json!(["barrier pending: stale (of another plan)"]));
        // ... and while the driver is live it runs
        std::fs::write(&node_status, "{}").unwrap();
        assert_eq!(mini::status(&plan, &run)["state"], "running");
        std::fs::remove_file(&node_status).unwrap();
        // a passed record of this plan: a result written again with the SAME bytes (a new modification time) is
        // still the record's (the content decides, never a time stamp); a result computed again with another
        // content is not: pending
        mini::write_plan_json(&run, "plan-hash");
        mini::barrier(&run, &[(SUM_CHECK, true)], mini::both_done());
        assert_eq!(mini::status(&plan, &run)["state"], "finished");
        std::thread::sleep(std::time::Duration::from_millis(20));
        let layout = Layout::new(&run);
        let result = layout.chunk_result(PHASE, "G_A", "c0");
        let bytes = std::fs::read(&result).unwrap();
        std::fs::write(&result, &bytes).unwrap();
        assert_eq!(mini::status(&plan, &run)["state"], "finished");
        mini::rewrite_result(&run, "G_A", "c0", json!({"graphs": 3, "unclean_records": 0, "cleaned_records": 1}));
        let s = mini::status(&plan, &run);
        assert_eq!(s["state"], "barrier_pending");
        assert_eq!(notes(&s), json!(["barrier pending: stale (the phase's verified results are not those of the record (state hash))"]));
        // a damaged record (its checksum): pending
        mini::barrier(&run, &[(SUM_CHECK, true)], mini::both_done());
        assert_eq!(mini::status(&plan, &run)["state"], "finished");
        let rec = layout.merged_dir(PHASE).join("barrier.json");
        let text = std::fs::read_to_string(&rec).unwrap();
        std::fs::write(&rec, text.replace(SUM_CHECK, "another_check")).unwrap();
        let s = mini::status(&plan, &run);
        assert_eq!(s["state"], "barrier_pending");
        assert!(notes(&s)[0].as_str().unwrap().starts_with("barrier pending: unreadable (<path> is damaged"), "{s}");
    }

    /// A `/3` plan of a RESTRICTED stage scope run with the DEFAULT selection (`[backend] groups` unset). The status
    /// counts the classes in the scope only (the scheduler's one filter), so with the admitted work done and the
    /// barrier passed the run is `finished` with its gate binding while the excluded generated classes never ran;
    /// their numbers stand apart (`stage_scope`). The generated stage-4 class is the difference of the two scopes.
    /// The gate's own reading of that status refuses nothing. A scope refusal is named and the run never finished.
    #[test]
    fn a_restricted_plan_is_finished_on_its_scope_with_the_default_selection() {
        use crate::groups_gate::{Counts, check_run, check_totals};
        let row = |id: &str, status: &str, stage: &str| {
            if status == "generated" {
                json!({"id": id, "status": status, "stage": stage, "graphs": {"total": 3}, "basis": {"dimension": 1}})
            } else {
                json!({"id": id, "status": status, "stage": stage, "proof": {"route": "r"}})
            }
        };
        let rows = [
            ("C1", "generated", "1"),
            ("E1", "proved empty", "1"),
            ("C2a", "generated", "2a"),
            ("C4", "generated", "4"),
            ("C5", "generated", "5"),
            ("E5", "proved empty", "5"),
        ];
        let ids = |s: &Value| -> Vec<String> {
            s["groups"].as_array().unwrap().iter().map(|g| g["id"].as_str().unwrap().to_owned()).collect()
        };
        let mut last = None;
        for (scope, admitted, outside) in [
            (StageScope::Stages12, vec!["C1", "E1", "C2a"], json!({"classes": {"generated": 2, "proved empty": 1}, "graphs": 6})),
            (StageScope::NoStage5, vec!["C1", "E1", "C2a", "C4"], json!({"classes": {"generated": 1, "proved empty": 1}, "graphs": 3})),
        ] {
            let dir = tempfile::tempdir().unwrap();
            let mut plan = json!({
                "format": feynkit_renorm::group_plan::plan3::PLAN3_FORMAT,
                "chunk_rule": {"max_graphs_per_chunk": 10},
                "groups": rows.iter().map(|(i, s, st)| row(i, s, st)).collect::<Vec<_>>(),
            });
            scope.stamp(&mut plan);
            // what ran: the classes the scheduler admits (`multiplet.rs`, `in_scope`, through the same `admits`)
            for (id, _, stage) in rows {
                assert_eq!(scope.admits(Some(stage)), Ok(admitted.contains(&id)), "{scope}: {id}");
            }
            let generated: Vec<&str> = admitted.iter().copied().filter(|id| id.starts_with('C')).collect();
            let n = generated.len();
            let ran = generated.iter().map(|g| (*g, mini::clean())).collect();
            let (plan_path, run) = mini::make_run(dir.path(), &plan, &admitted, ran);
            // every admitted class terminal, no barrier yet: pending
            let s = mini::status(&plan_path, &run);
            assert_eq!(s["state"], "barrier_pending", "{scope}: {s}");
            assert_eq!(ids(&s), admitted, "{scope}");
            // the passed barrier of the admitted classes (their class records): finished, and bound to them
            let classes_dir = Layout::new(&run).merged_dir(PHASE).join("outputs").join("classes");
            let mut lines = Vec::new();
            for g in &generated {
                let rec = classes_dir.join(g).join("class_record.json");
                std::fs::create_dir_all(rec.parent().unwrap()).unwrap();
                std::fs::write(&rec, json!({"class": g}).to_string()).unwrap();
                lines.push(((*g).to_owned(), Some(sha256_file(&rec).unwrap())));
            }
            let rows_of = |id: &&str| {
                let state = if id.starts_with('C') { "done" } else { "proved_empty" };
                json!({"id": id, "state": state})
            };
            let summary = json!({
                "groups": admitted.iter().map(rows_of).collect::<Vec<_>>(),
                "done": n, "proved_empty": 1, "failed": 0, "partial": 0, "refused": 0,
            });
            mini::barrier(&run, &[(SUM_CHECK, true)], summary.clone());
            let s = mini::status(&plan_path, &run);
            assert_eq!(s["state"], "finished", "{scope}: {s}");
            assert_eq!(s["notes"], json!([]), "{scope}");
            assert_eq!(ids(&s), admitted, "{scope}");
            assert_eq!(s["gate_binding"]["outputs_digest"], json!(outputs_digest_of(&lines)), "{scope}");
            assert_eq!(
                s["totals"]["groups"],
                json!({"total": n + 1, "done": n, "running": 0, "waiting": 0, "failed": 0, "no_graphs": 0,
                       "proved_empty": 1, "refused": 0}),
                "{scope}"
            );
            assert_eq!(s["totals"]["graphs"], json!({"total": 3 * n, "done": 3 * n}), "{scope}");
            assert_eq!(
                s["stage_scope"],
                json!({"scope": scope.label(), "stages": scope.stages(), "outside_scope": outside, "refusals": []}),
                "{scope}"
            );
            // the stage-4 class: outside `stages_1_2`, done under `no_stage5`
            let stage4 = usize::from(scope == StageScope::NoStage5);
            assert_eq!(s["totals"]["by_stage"]["4"]["groups"]["done"], json!(stage4), "{scope}");
            assert_eq!(s["totals"]["by_stage"]["5"]["groups"]["total"], json!(0), "{scope}");
            // the gate's reading of this status: its counts on the scope, nothing refused (`StatusNotFinished`,
            // `StatusDisagrees`, `SummaryRows`)
            let counts = Counts {
                classes_with_graphs: n,
                classes_proved_empty: 1,
                graphs_planned: 3 * n,
                graphs_counted: 3 * n,
                raw_records: 3 * n,
                ..Counts::default()
            };
            let run_list: Vec<String> = admitted.iter().map(|id| (*id).to_owned()).collect();
            let run_ids: BTreeSet<String> = run_list.iter().cloned().collect();
            let plan_sha = s["plan_sha256"].as_str().unwrap().to_owned();
            let mut r = check_run(&counts, &BarrierState::Passed, &run_ids, &run_ids, Some(&s), &s, &plan_sha);
            r.extend(check_totals(Some(&summary), Some(&s), &run_list, &counts));
            assert!(r.is_empty(), "{scope}: {:?}", r.iter().map(|r| (r.name, &r.detail)).collect::<Vec<_>>());
            last = Some((dir, plan, plan_path, run));
        }
        // the finished `no_stage5` run: each scope refusal is named, and the run is no longer finished
        let (_dir, plan, plan_path, run) = last.expect("ran");
        let config = std::fs::read_to_string(run.join("config.toml")).unwrap();
        let unknown_stage = |p: &mut Value| p["groups"][4]["stage"] = json!("9");
        let unknown_scope = |p: &mut Value| p["stage_scope"] = json!("stages_9");
        for (what, edit, selection, note) in [
            ("a class of an unknown stage", Some(&unknown_stage as &dyn Fn(&mut Value)), None, "UnknownStageScope: C5: "),
            ("an unknown scope", Some(&unknown_scope as &dyn Fn(&mut Value)), None, "UnknownStageScope: \"stages_9\""),
            ("a class selected outside the scope", None, Some("[\"C1\", \"C4\", \"C5\"]"), "StageOutOfScope: C5 "),
        ] {
            let mut p = plan.clone();
            if let Some(edit) = edit {
                edit(&mut p);
            }
            std::fs::write(&plan_path, serde_json::to_string(&p).unwrap()).unwrap();
            if let Some(list) = selection {
                std::fs::write(run.join("config.toml"), format!("{config}groups = {list}\nselection_reason = \"t\"\n"))
                    .unwrap();
            }
            let s = mini::status(&plan_path, &run);
            assert_ne!(s["state"], "finished", "{what}: {s}");
            assert!(s.get("gate_binding").is_none(), "{what}");
            let named = |v: &Value| {
                v.as_array().unwrap().iter().any(|x| x.as_str().unwrap().contains(note))
            };
            assert!(named(&s["notes"]) && named(&s["stage_scope"]["refusals"]), "{what}: {s}");
            std::fs::write(&plan_path, serde_json::to_string(&plan).unwrap()).unwrap();
            std::fs::write(run.join("config.toml"), &config).unwrap();
            assert_eq!(mini::status(&plan_path, &run)["state"], "finished", "{what}: restored");
        }
    }

    /// `groups-dots` makes no DOT of a class its plan's stage scope excludes, under both restricted scopes; `full`
    /// is unchanged; an explicit selection is intersected with the scope, and one naming an excluded class is
    /// refused by name, as the scheduler refuses it. `in_scope` as the plan's reader sets it
    /// (`StageScope::admits`, `multiplet::read_plan3`).
    #[test]
    fn groups_dots_makes_no_dot_of_a_class_outside_the_scope() {
        let rows: [(&str, &str, usize); 5] = [("C1", "1", 3), ("C2a", "2a", 5), ("C4", "4", 7), ("C5", "5", 11), ("E1", "1", 0)];
        let plan = |scope: StageScope| -> Vec<crate::groups::PlannedGroup> {
            rows.iter()
                .map(|&(id, stage, total)| crate::groups::PlannedGroup {
                    id: id.to_owned(),
                    class_fields: vec![],
                    tuple: vec![],
                    n_point: 2,
                    ghost_number: 0,
                    total: Some(total),
                    no_graphs_reason: None,
                    members: vec![],
                    stage: stage.to_owned(),
                    class_status: Some("generated".to_owned()),
                    basis_dimension: None,
                    basis_id: None,
                    in_scope: scope.admits(Some(stage)).expect("a known stage"),
                })
                .collect()
        };
        let ids = |todo: Vec<crate::groups::PlannedGroup>| -> Vec<String> { todo.into_iter().map(|g| g.id).collect() };
        for (scope, want) in [
            (StageScope::Full, vec!["C5", "C4", "C2a", "C1"]),
            (StageScope::NoStage5, vec!["C4", "C2a", "C1"]),
            (StageScope::Stages12, vec!["C2a", "C1"]),
        ] {
            let made = ids(dots_todo(plan(scope), None).expect("no selection"));
            assert_eq!(made, want, "{scope}");
            // the expected DOT inventory is filtered the same way: the gate reads `dots/<class>/graphs.json` of exactly
            // the classes with graphs its `stage_admits` places in the scope
            let mut expected: Vec<String> = rows
                .iter()
                .filter(|(id, stage, total)| {
                    *total > 0
                        && crate::groups_gate::stage_admits(scope, id, &json!(stage), false).is_ok_and(|b| b)
                })
                .map(|(id, _, _)| (*id).to_owned())
                .collect();
            let mut made = made;
            expected.sort();
            made.sort();
            assert_eq!(made, expected, "{scope}");
        }
        let wanted: BTreeSet<String> = ["C1".to_owned(), "C4".to_owned()].into();
        assert_eq!(ids(dots_todo(plan(StageScope::NoStage5), Some(&wanted)).expect("in the scope")), ["C4", "C1"]);
        let e = format!("{:#}", dots_todo(plan(StageScope::Stages12), Some(&wanted)).expect_err("C4 is excluded"));
        assert!(e.starts_with("StageOutOfScope: ") && e.contains("C4 (stage 4)"), "{e}");
    }

    /// A current, passed barrier record whose outputs are no longer the files it recorded (one removed, edited or
    /// added) is `barrier_failed` by the driver's own rule, never `finished`; restored, it is `finished` again.
    #[test]
    fn a_passed_barrier_whose_outputs_changed_is_not_finished() {
        let dir = tempfile::tempdir().unwrap();
        let (plan, run) = mini::make(dir.path(), [mini::clean(), mini::clean()]);
        mini::barrier(&run, &[(SUM_CHECK, true)], mini::both_done());
        assert_eq!(mini::status(&plan, &run)["state"], "finished");
        let outputs = Layout::new(&run).merged_dir(PHASE).join("outputs");
        let groups = outputs.join("groups.json");
        let bytes = std::fs::read(&groups).unwrap();
        for (what, plant) in [
            ("removed", Box::new(|| std::fs::remove_file(&groups).unwrap()) as Box<dyn Fn()>),
            ("edited", Box::new(|| std::fs::write(&groups, b"{}").unwrap())),
        ] {
            plant();
            let s = mini::status(&plan, &run);
            assert_eq!(s["state"], "barrier_failed", "{what}");
            assert!(s["notes"][0].as_str().unwrap().starts_with("barrier failed: its outputs are not the files"), "{s}");
            assert!(s.get("gate_binding").is_none());
            std::fs::write(&groups, &bytes).unwrap();
            assert_eq!(mini::status(&plan, &run)["state"], "finished", "{what} undone");
        }
        // a file added among the outputs (an unexpected class record)
        let extra = outputs.join("classes").join("E").join("class_record.json");
        std::fs::create_dir_all(extra.parent().unwrap()).unwrap();
        std::fs::write(&extra, "{}").unwrap();
        assert_eq!(mini::status(&plan, &run)["state"], "barrier_failed");
        std::fs::remove_dir_all(outputs.join("classes")).unwrap();
        assert_eq!(mini::status(&plan, &run)["state"], "finished");
    }

    /// A passed record whose recorded inputs are not the run's inputs now (an input changed after the barrier)
    /// is not the barrier of the work shown: pending, by content; restored, finished.
    #[test]
    fn an_input_changed_after_the_barrier_is_not_finished() {
        let dir = tempfile::tempdir().unwrap();
        let (plan, run) = mini::make(dir.path(), [mini::clean(), mini::clean()]);
        mini::barrier(&run, &[(SUM_CHECK, true)], mini::both_done());
        assert_eq!(mini::status(&plan, &run)["state"], "finished");
        std::fs::write(run.join("settings.toml"), "x = 2\n").unwrap();
        let s = mini::status(&plan, &run);
        assert_eq!(s["state"], "barrier_pending");
        assert_eq!(s["notes"], json!(["barrier pending: stale (an input changed since the record)"]));
        std::fs::write(run.join("settings.toml"), "x = 1\n").unwrap();
        assert_eq!(mini::status(&plan, &run)["state"], "finished");
    }

    /// The status's verdict binding end to end (`--gate-verdict --attempt`): the binding a finished run states, a
    /// verdict made of it says `finished`; the barrier record written again (other bytes) or another attempt:
    /// `gate_pending`.
    #[test]
    fn the_status_binds_the_verdict_to_the_current_files() {
        let dir = tempfile::tempdir().unwrap();
        let (plan, run) = mini::make(dir.path(), [mini::clean(), mini::clean()]);
        mini::barrier(&run, &[(SUM_CHECK, true)], mini::both_done());
        let s = mini::status(&plan, &run);
        assert_eq!(s["state"], "finished");
        let b = s["gate_binding"].clone();
        assert_eq!(b["plan_sha256"], json!(sha256_file(&plan).unwrap()));
        let rec = Layout::new(&run).merged_dir(PHASE).join("barrier.json");
        assert_eq!(b["barrier_sha256"], json!(sha256_file(&rec).unwrap()));
        assert_eq!(b["outputs_digest"], json!(outputs_digest_of(&[])));
        let v = dir.path().join("verdict.json");
        let verdict = json!({"format": VERDICT_FORMAT, "verdict": "pass", "attempt": "A1", "refusals": [],
                             "refusals_total": 0, "refusals_by_name": {},
                             "plan_sha256": b["plan_sha256"], "barrier_sha256": b["barrier_sha256"],
                             "outputs_digest": b["outputs_digest"]});
        std::fs::write(&v, verdict.to_string()).unwrap();
        let with_gate = |attempt: &str| {
            let mut d = mini::status(&plan, &run);
            apply_gate(&mut d, &v, attempt);
            d["state"].as_str().unwrap().to_owned()
        };
        assert_eq!(with_gate("A1"), "finished");
        assert_eq!(with_gate("A2"), "gate_pending");
        // the barrier computed again (another record): the old verdict does not bind
        mini::barrier(&run, &[(SUM_CHECK, true), ("x", true)], mini::both_done());
        assert_eq!(with_gate("A1"), "gate_pending");
    }

    /// A terminal group whose attempts' clocks disagree (an end before the first start) has an unknown wall time
    /// (null, with a note), never a negative one; so has the run.
    #[test]
    fn a_wall_time_is_never_negative() {
        use crate::groups::EngineUse;
        let dir = tempfile::tempdir().unwrap();
        let (plan, run) = mini::make(dir.path(), [mini::clean(), mini::clean()]);
        let usage = EngineUse {
            rc: Some(0),
            signal: None,
            cpu_seconds: 1.0,
            wall_seconds: 1.0,
            peak_rss_bytes: 1e6,
            maxrss_with_fork_parent_bytes: 0.0,
            killed_for: None,
        };
        let t = now_s() - 100.0;
        for (attempt, start, end) in [("a1", t, t + 10.0), ("a2", t + 40.0, t - 10.0)] {
            let l = LedgerLine {
                attempt: attempt.into(),
                unit: unit_id("G_A", 0),
                group: "G_A".into(),
                chunk: 0,
                role: "engine".into(),
                started_utc: utc_stamp_of(start),
                started_s: start,
                ended_utc: utc_stamp_of(end),
                ended_s: end,
                usage: usage.clone(),
            };
            gammaloop_renorm::fsutil::append_line(&run.join("ledger").join("w.jsonl"), &serde_json::to_string(&l).unwrap())
                .unwrap();
        }
        // the clocks agree for G_A's first attempt only: its terminal wall uses the latest end (t + 10)
        let s = mini::status(&plan, &run);
        let g = |s: &Value| s["groups"].as_array().unwrap().iter().find(|g| g["id"] == "G_A").unwrap().clone();
        assert_eq!(g(&s)["wall_seconds"], json!(10.0));
        // a third attempt whose end lies before the first start: unknown, with a note
        let l = LedgerLine {
            attempt: "a3".into(),
            unit: unit_id("G_A", 0),
            group: "G_A".into(),
            chunk: 0,
            role: "engine".into(),
            started_utc: utc_stamp_of(t - 50.0),
            started_s: t + 60.0,
            ended_utc: utc_stamp_of(t - 60.0),
            ended_s: t - 60.0,
            usage,
        };
        let ledger = run.join("ledger").join("w.jsonl");
        std::fs::remove_file(&ledger).unwrap();
        gammaloop_renorm::fsutil::append_line(&ledger, &serde_json::to_string(&l).unwrap()).unwrap();
        let s = mini::status(&plan, &run);
        // (the group's and the run's together: a check taken out shows in this one comparison)
        assert_eq!((g(&s)["wall_seconds"].clone(), s["totals"]["wall_seconds"].clone()), (Value::Null, Value::Null), "{s}");
        let notes = s["notes"].to_string();
        assert!(notes.contains("wall time of G_A unknown") && notes.contains("wall time of the run unknown"), "{notes}");
    }

    /// The status and the barrier apply ONE rule to a unit's checks (`UnitOutcome::failed_checks`): a chunk whose
    /// group record does not list exactly its graphs is computed (Values) but its group has no sum, and the status
    /// says `failed` by the check's name; an unclean record stays "unclean records: N"; a group the current
    /// barrier failed (its sum) is failed with the barrier's reason.
    #[test]
    fn a_failed_unit_check_fails_its_group_as_the_barrier_does() {
        let members = "group_record_members_are_the_chunk";
        let planted = mini::values(
            &[
                ("every_graph_of_the_chunk_ok", true),
                ("no_unclean_record", true),
                (members, false),
            ],
            json!({"graphs": 3, "unclean_records": 0, "cleaned_records": 0}),
        );
        // the class sums leave the class without a sum for exactly these names
        assert_eq!(planted.failed_checks(), [members]);
        let dir = tempfile::tempdir().unwrap();
        let (plan, run) = mini::make(dir.path(), [mini::clean(), planted]);
        // the barrier's own summary of this case (sums.incomplete) and its record (its checks pass)
        mini::barrier(
            &run,
            &[(SUM_CHECK, true)],
            json!({"groups": [{"id": "G_A", "state": "done", "chunks": 1},
                              {"id": "G_B", "state": "failed", "reason": format!("G_B#0: failed check(s) {members}")}],
                   "done": 1, "failed": 1, "partial": 0, "no_graphs": 0}),
        );
        let s = mini::status(&plan, &run);
        let g = |i: usize| (s["groups"][i]["state"].clone(), s["groups"][i]["failure"]["reason"].clone());
        assert_eq!(g(0), (json!("done"), Value::Null));
        assert_eq!(g(1), (json!("failed"), json!(format!("failed check(s) {members}"))));
        assert_eq!(s["totals"]["groups"]["done"], 1);
        assert_eq!(s["totals"]["groups"]["failed"], 1);
        assert_eq!(s["totals"]["graphs"]["done"], 6, "the graphs of the chunk were computed");
        assert_eq!(s["state"], "finished", "every group terminal, the barrier passed");

        // an unclean record: the unclean rule's own text, as before
        let unclean = mini::values(
            &[
                ("every_graph_of_the_chunk_ok", true),
                ("no_unclean_record", false),
                (members, true),
            ],
            json!({"graphs": 3, "unclean_records": 2, "cleaned_records": 0}),
        );
        let dir = tempfile::tempdir().unwrap();
        let (plan, run) = mini::make(dir.path(), [unclean, mini::clean()]);
        let s = mini::status(&plan, &run);
        assert_eq!(s["groups"][0]["state"], "failed");
        assert_eq!(s["groups"][0]["failure"]["reason"], "unclean records: 2");
        assert_eq!(s["totals"]["unclean_records"], 2);

        // every unit clean, but the barrier failed one group's sum: failed, with the barrier's reason
        let dir = tempfile::tempdir().unwrap();
        let (plan, run) = mini::make(dir.path(), [mini::clean(), mini::clean()]);
        mini::barrier(
            &run,
            &[(SUM_CHECK, false)],
            json!({"groups": [{"id": "G_A", "state": "done", "chunks": 1},
                              {"id": "G_B", "state": "failed", "reason": "barrier sum: the engine was killed"}],
                   "done": 1, "failed": 1, "partial": 0, "no_graphs": 0}),
        );
        let s = mini::status(&plan, &run);
        assert_eq!(s["groups"][1]["state"], "failed");
        assert_eq!(s["groups"][1]["failure"]["reason"], "barrier: barrier sum: the engine was killed");
        assert_eq!(s["state"], "barrier_failed");
        // ... read from a CURRENT record only: the same summary under another plan's record is not read
        mini::write_plan_json(&run, "another plan");
        let s = mini::status(&plan, &run);
        assert_eq!(s["groups"][1]["state"], "done");
        assert_eq!(s["state"], "barrier_pending");
    }

    /// A group whose first engine started AFTER the status's first clock reading (its live file written during
    /// the scan; here a start 5 s after that reading, the race made certain) has a wall time of at least 0, and
    /// so has the run (about -5 s for both).
    #[test]
    fn a_start_after_the_sampled_clock_gives_no_negative_wall() {
        use gammaloop_renorm::fsutil::host_name;
        let dir = tempfile::tempdir().unwrap();
        let (plan, run) = mini::make(dir.path(), [mini::clean(), mini::clean()]);
        let pid = std::process::id() as i32;
        let later = now_s() + 5.0;
        let lf = LiveFile {
            unit: unit_id("G_A", 0),
            group: "G_A".into(),
            chunk: 0,
            chunks: 1,
            attempt: format!("{}-unit-{pid}-9", host_name()),
            pid,
            host: host_name(),
            started_utc: utc_stamp_of(later),
            started_s: later,
            updated_utc: utc_stamp_of(later),
            updated_s: later,
            cpu_seconds: 1.0,
            rss_bytes: 1e8,
            peak_rss_bytes: 1e8,
            graphs_done: 1,
            graphs: 3,
            role: "engine".into(),
        };
        write_atomic(
            &live_path(&run, &lf.unit, pid),
            serde_json::to_string(&lf).unwrap().as_bytes(),
        )
        .unwrap();
        let s = mini::status(&plan, &run);
        assert_eq!(s["state"], "running");
        let g = s["groups"]
            .as_array()
            .unwrap()
            .iter()
            .find(|g| g["id"] == "G_A")
            .unwrap()
            .clone();
        let gw = g["wall_seconds"].as_f64().unwrap();
        let rw = s["totals"]["wall_seconds"].as_f64().unwrap();
        assert!(gw >= 0.0, "the group's wall {gw}");
        assert!(rw >= 0.0, "the run's wall {rw}");
    }

    /// The driver is live exactly while it holds its node lock. A fresh node status file (a driver killed a
    /// moment ago) with its lock free: NOT running at once (`running` for 120 s); the lock held: running;
    /// released: not running at once. The kernel's table is read, never the lock taken.
    #[test]
    fn a_dead_driver_is_known_from_its_free_node_lock() {
        let dir = tempfile::tempdir().unwrap();
        let (plan, run) = mini::make(dir.path(), [mini::clean(), mini::clean()]);
        let layout = Layout::new(&run);
        let node_status = layout.status(0);
        std::fs::create_dir_all(node_status.parent().unwrap()).unwrap();
        std::fs::write(&node_status, "{}").unwrap();
        // no lock file (a driver of a run before the lock rule, or none): the status file's age decides, as before
        assert_eq!(node_lock_held(&layout.node_lock(0)), None);
        assert_eq!(mini::status(&plan, &run)["state"], "running");
        // the driver held the lock and was killed: the lock file stays, the lock is gone
        let lock = gammaloop_renorm::fsutil::FileLock::try_lock(&layout.node_lock(0))
            .unwrap()
            .unwrap();
        assert_eq!(node_lock_held(&layout.node_lock(0)), Some(true));
        assert_eq!(mini::status(&plan, &run)["state"], "running");
        drop(lock);
        assert_eq!(node_lock_held(&layout.node_lock(0)), Some(false));
        let s = mini::status(&plan, &run);
        assert_eq!(s["state"], "barrier_pending", "every group terminal, no barrier: {s}");
        // the status file is still fresh: the lock, not the age, decided
        assert!(gammaloop_renorm::fsutil::age_s(&node_status).unwrap() < 120.0);
        // the lock is free for a driver that starts now (the status took nothing)
        assert!(gammaloop_renorm::fsutil::FileLock::try_lock(&layout.node_lock(0)).unwrap().is_some());
    }

    /// The lock table's lines: only a granted, exclusive, whole-file flock (the driver's) on the file's device and
    /// inode holds it; a waiting request (`->`), another inode, another device, a POSIX, OFD or shared lock, a
    /// byte range, do not.
    #[test]
    fn the_lock_table_is_read_by_device_and_inode() {
        let dev: u64 = 0x5b; // major 0, minor 0x5b
        let table = "1: FLOCK  ADVISORY  WRITE 2235007 00:5b:144570666 0 EOF\n\
                     2: -> FLOCK  ADVISORY  WRITE 99 00:5b:777 0 EOF\n\
                     3: POSIX  ADVISORY  WRITE 12 00:5c:888 0 EOF\n";
        assert!(lock_table_holds(table, dev, 144570666));
        assert!(!lock_table_holds(table, dev, 777), "a waiting request holds nothing");
        assert!(!lock_table_holds(table, dev, 888), "another device");
        assert!(!lock_table_holds(table, 0x5c, 888), "a POSIX lock is not the driver's");
        assert!(!lock_table_holds("", dev, 144570666));
        // a device with a major number: 8:1 -> "08:01"
        // every kind of lock on 8:1 inode 42, reported together: only the driver's (exclusive whole-file flock) holds
        let kinds = [
            ("FLOCK ADVISORY WRITE 5 08:01:42 0 EOF", true),
            ("OFDLCK ADVISORY READ -1 08:01:42 0 EOF", false),
            ("FLOCK ADVISORY READ 5 08:01:42 0 EOF", false),
            ("POSIX ADVISORY WRITE 5 08:01:42 0 EOF", false),
            ("POSIX ADVISORY READ 5 08:01:42 0 0", false),
            ("FLOCK ADVISORY WRITE 5 08:01:42 0 10", false),
        ];
        let got: Vec<(&str, bool)> =
            kinds.iter().map(|(l, _)| (*l, lock_table_holds(&format!("7: {l}\n"), (8 << 8) | 1, 42))).collect();
        assert_eq!(got, kinds);
    }

    #[test]
    fn the_run_state_by_precedence() {
        use BarrierState::*;
        let f = Failed(vec!["x".into()]);
        // (live engine, live driver, any work, all terminal, barrier) -> state
        let cases: [(bool, bool, bool, bool, &BarrierState, &str); 10] = [
            (true, false, true, true, &f, "running"),
            (false, true, true, true, &f, "barrier_failed"),
            (false, false, true, true, &f, "barrier_failed"),
            (false, true, true, true, &Stale, "running"),
            (false, true, true, true, &Passed, "finished"),
            (false, false, false, false, &None, "not_started"),
            (false, false, true, true, &Passed, "finished"),
            (false, false, true, true, &None, "barrier_pending"),
            (false, false, true, true, &Unreadable, "barrier_pending"),
            (false, false, true, false, &Passed, "paused"),
        ];
        for (engine, driver, work, terminal, barrier, want) in cases {
            assert_eq!(
                run_state(engine, driver, work, terminal, barrier),
                want,
                "{engine} {driver} {work} {terminal} {barrier:?}"
            );
        }
    }
}

/// `groups-measure --status STATUS.json --plan PLAN.json`: CPU seconds per
/// graph of every group that is done (or every chunk-complete partial
/// group), and by kind (number of legs, ghost number, source leg), from the
/// status file's measured numbers. Measured only: no extrapolation.
pub fn measure_main(args: &[String]) -> Result<i32> {
    let status: Value = serde_json::from_str(&std::fs::read_to_string(
        arg(args, "--status").ok_or_else(|| eyre!("--status is required"))?,
    )?)?;
    let plan: Value = serde_json::from_str(&std::fs::read_to_string(
        arg(args, "--plan").ok_or_else(|| eyre!("--plan is required"))?,
    )?)?;
    let max_chunk = plan["chunk_rule"]["max_graphs_per_chunk"]
        .as_u64()
        .unwrap_or(1) as usize;
    let info: BTreeMap<&str, &Value> = plan["groups"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|g| Some((g["id"].as_str()?, g)))
        .collect();
    let mut rows = Vec::new();
    let mut kinds: BTreeMap<String, (usize, f64, f64, usize)> = BTreeMap::new();
    for g in status["groups"].as_array().into_iter().flatten() {
        let id = g["id"].as_str().unwrap_or("");
        let Some(p) = info.get(id) else { continue };
        let done_chunks = g["chunks_done"].as_u64().unwrap_or(0) as usize;
        let running_partial = g["state"] == "running" && g["graphs_done"].as_u64().unwrap_or(0) > 0;
        if done_chunks == 0 && !running_partial {
            continue;
        }
        let total = p["graphs"]["total"].as_u64().unwrap_or(0) as usize;
        // the graphs of the done chunks (a partial group: its first chunks by the plan's rule)
        let graphs: usize = chunk_bounds(total, max_chunk)
            .iter()
            .take(done_chunks)
            .map(|(a, b)| b - a)
            .sum();
        let graphs = if g["state"] == "done" {
            total
        } else if running_partial {
            // the graphs done so far of a running group (its CPU seconds are those so far)
            g["graphs_done"].as_u64().unwrap_or(0) as usize
        } else {
            graphs
        };
        let cpu = g["cpu_seconds"].as_f64().unwrap_or(0.0);
        let per = if graphs > 0 { cpu / graphs as f64 } else { 0.0 };
        let kind = format!(
            "{}-point, ghost number {}{}",
            p["n_point"],
            p["ghost_number"],
            if p["has_source"].as_bool() == Some(true) {
                ", source"
            } else {
                ""
            }
        );
        let k = kinds.entry(kind.clone()).or_default();
        k.0 += graphs;
        k.1 += cpu;
        k.2 = k.2.max(g["peak_memory_bytes"].as_f64().unwrap_or(0.0));
        k.3 += 1;
        rows.push(json!({
            "id": id, "state": g["state"], "kind": kind, "partial_measurement": running_partial, "graphs": graphs, "chunks_done": done_chunks,
            "chunks_total": g["chunks_total"], "cpu_seconds": cpu, "wall_seconds": g["wall_seconds"],
            "peak_memory_bytes": g["peak_memory_bytes"], "cpu_seconds_per_graph": round3(per),
        }));
    }
    let by_kind: BTreeMap<String, Value> = kinds
        .into_iter()
        .map(|(k, (n, c, peak, groups))| {
            (
                k,
                json!({"groups": groups, "graphs": n, "cpu_seconds": round3(c),
                       "cpu_seconds_per_graph": round3(if n > 0 { c / n as f64 } else { 0.0 }),
                       "largest_peak_memory_bytes": peak as u64}),
            )
        })
        .collect();
    let all_g: usize = rows
        .iter()
        .map(|r| r["graphs"].as_u64().unwrap_or(0) as usize)
        .sum();
    let all_c: f64 = rows
        .iter()
        .map(|r| r["cpu_seconds"].as_f64().unwrap_or(0.0))
        .sum();
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "rule": "measured cpu seconds (user + system of the engine processes) of the done chunks divided by their graphs; no extrapolation",
            "groups": rows,
            "by_kind": by_kind,
            "all": {"graphs": all_g, "cpu_seconds": round3(all_c),
                    "cpu_seconds_per_graph": round3(if all_g > 0 { all_c / all_g as f64 } else { 0.0 })},
        }))?
    );
    Ok(0)
}

/// `groups-keys --run RUN --plan PLAN.json`: the set of keys `(r, k)` over every per-graph record of a run
/// (the `ok` records of every chunk's work directory), per ghost number, with the number of graph records
/// holding each, and the same over the group records of the barrier.
pub fn keys_main(args: &[String]) -> Result<i32> {
    let run = PathBuf::from(arg(args, "--run").ok_or_else(|| eyre!("--run is required"))?);
    let plan: Value = serde_json::from_str(&std::fs::read_to_string(
        arg(args, "--plan").ok_or_else(|| eyre!("--plan is required"))?,
    )?)?;
    let ghost: BTreeMap<String, i64> = plan["groups"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|g| Some((g["id"].as_str()?.to_owned(), g["ghost_number"].as_i64()?)))
        .collect();
    let mut graph_keys: BTreeMap<i64, BTreeMap<String, usize>> = BTreeMap::new();
    let mut records = BTreeMap::<i64, usize>::new();
    let mut unclean_by_group = BTreeMap::<String, usize>::new();
    let work = run.join("work");
    for g in std::fs::read_dir(&work).into_iter().flatten().flatten() {
        let gid = g.file_name().to_string_lossy().into_owned();
        let gh = *ghost
            .get(&gid)
            .ok_or_else(|| eyre!("work directory {gid} is not a group of the plan"))?;
        for c in std::fs::read_dir(g.path()).into_iter().flatten().flatten() {
            for (_, r) in crate::groups::latest_records(&c.path().join("records.jsonl"))? {
                if r["status"].as_str() != Some("ok") {
                    continue;
                }
                *records.entry(gh).or_default() += 1;
                if crate::groups::record_unclean(&r) {
                    *unclean_by_group.entry(gid.clone()).or_default() += 1;
                }
                for k in r["keys"].as_array().into_iter().flatten() {
                    let key = format!("({}, {})", k["r"], k["k"]);
                    *graph_keys.entry(gh).or_default().entry(key).or_default() += 1;
                }
            }
        }
    }
    let mut group_keys: BTreeMap<i64, BTreeMap<String, usize>> = BTreeMap::new();
    let gdir = Layout::new(&run)
        .merged_dir(PHASE)
        .join("outputs")
        .join("groups");
    for f in std::fs::read_dir(&gdir).into_iter().flatten().flatten() {
        let v: Value = serde_json::from_str(&std::fs::read_to_string(f.path())?)?;
        let id = v["group"].as_str().map(str::to_owned).unwrap_or_else(|| {
            f.path()
                .file_stem()
                .map(|s| s.to_string_lossy().into_owned())
                .unwrap_or_default()
        });
        let gh = ghost.get(&id).copied().unwrap_or(-1);
        for k in v["keys"].as_array().into_iter().flatten() {
            *group_keys
                .entry(gh)
                .or_default()
                .entry(format!("({}, {})", k["r"], k["k"]))
                .or_default() += 1;
        }
    }
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "rule": "keys (r, k) = coefficient of eta^r eps^-k; counts = records holding the key",
            "graph_records_ok": records,
            "unclean_records_by_group": unclean_by_group,
            "graph_record_keys": graph_keys,
            "group_record_keys": group_keys,
        }))?
    );
    Ok(0)
}

/// `groups-estimate --plan PLAN.json --measure M.json [--measure M2.json ...]`: the CPU estimate of the full
/// run from MEASURED seconds per graph (`groups-measure` outputs): per kind (number of legs, ghost number,
/// source leg) the pooled rate (all measured graphs of that kind), the spread from the slowest and fastest
/// measured group of the kind; a kind without a measurement takes the pooled rate of the same number of legs
/// and ghost number, else of the same number of legs, else the slowest measured kind, and is NAMED. Per stage,
/// total, and the ten most expensive groups.
pub fn estimate_main(args: &[String]) -> Result<i32> {
    let plan: Value = serde_json::from_str(&std::fs::read_to_string(
        arg(args, "--plan").ok_or_else(|| eyre!("--plan is required"))?,
    )?)?;
    let max_chunk = plan["chunk_rule"]["max_graphs_per_chunk"]
        .as_u64()
        .unwrap_or(1) as usize;
    // kind -> (graphs, cpu, min rate, max rate)
    let mut kinds: BTreeMap<String, (f64, f64, f64, f64)> = BTreeMap::new();
    for m in arg_values(args, "--measure") {
        let v: Value = serde_json::from_str(&std::fs::read_to_string(&m)?)?;
        for g in v["groups"].as_array().into_iter().flatten() {
            let n = g["graphs"].as_f64().unwrap_or(0.0);
            let c = g["cpu_seconds"].as_f64().unwrap_or(0.0);
            if n <= 0.0 {
                continue;
            }
            let r = c / n;
            let e = kinds
                .entry(g["kind"].as_str().unwrap_or("").to_owned())
                .or_insert((0.0, 0.0, f64::INFINITY, 0.0));
            e.0 += n;
            e.1 += c;
            e.2 = e.2.min(r);
            e.3 = e.3.max(r);
        }
    }
    if kinds.is_empty() {
        return Err(eyre!("no measurement"));
    }
    let slowest = kinds.values().map(|k| k.1 / k.0).fold(0.0, f64::max);
    let kind_of = |g: &Value| {
        format!(
            "{}-point, ghost number {}{}",
            g["n_point"],
            g["ghost_number"],
            if g["has_source"].as_bool() == Some(true) {
                ", source"
            } else {
                ""
            }
        )
    };
    let prefix = |k: &str, upto: usize| k.split(", ").take(upto).collect::<Vec<_>>().join(", ");
    // the rate of a kind: (central, low, high, source of the rate)
    let rate = |k: &str| -> (f64, f64, f64, String) {
        if let Some(e) = kinds.get(k) {
            return (e.1 / e.0, e.2, e.3, "measured".into());
        }
        for upto in [2, 1] {
            let p = prefix(k, upto);
            let pool: Vec<&(f64, f64, f64, f64)> = kinds
                .iter()
                .filter(|(kk, _)| prefix(kk, upto) == p)
                .map(|(_, v)| v)
                .collect();
            if !pool.is_empty() {
                let (n, c) = pool.iter().fold((0.0, 0.0), |a, e| (a.0 + e.0, a.1 + e.1));
                let lo = pool.iter().map(|e| e.2).fold(f64::INFINITY, f64::min);
                let hi = pool.iter().map(|e| e.3).fold(0.0, f64::max);
                return (
                    c / n,
                    lo,
                    hi,
                    format!("not measured: pooled rate of \"{p}\""),
                );
            }
        }
        (
            slowest,
            slowest,
            slowest,
            "not measured: the slowest measured kind".into(),
        )
    };
    let mut by_stage: BTreeMap<String, (f64, f64, f64, usize)> = BTreeMap::new();
    let mut by_kind: BTreeMap<String, (usize, f64, String)> = BTreeMap::new();
    let mut groups: Vec<(f64, String, usize, usize, String)> = Vec::new();
    let (mut t, mut lo, mut hi) = (0.0, 0.0, 0.0);
    for g in plan["groups"].as_array().into_iter().flatten() {
        let n = g["graphs"]["total"].as_u64().unwrap_or(0) as usize;
        if n == 0 {
            continue;
        }
        let k = kind_of(g);
        let (c, l, h, src) = rate(&k);
        let st = g["stage"].as_str().unwrap_or("unlisted").to_owned();
        let e = by_stage.entry(st.clone()).or_default();
        e.0 += c * n as f64;
        e.1 += l * n as f64;
        e.2 += h * n as f64;
        e.3 += n;
        let bk = by_kind.entry(k.clone()).or_insert((0, c, src));
        bk.0 += n;
        t += c * n as f64;
        lo += l * n as f64;
        hi += h * n as f64;
        groups.push((
            c * n as f64,
            g["id"].as_str().unwrap_or("").to_owned(),
            n,
            chunk_bounds(n, max_chunk).len(),
            st,
        ));
    }
    groups.sort_by(|a, b| b.0.total_cmp(&a.0));
    let h = |s: f64| round3(s / 3600.0);
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "rule": "core-hours = graphs x measured CPU seconds per graph of the group's kind (pooled over the measured groups of the kind); low/high from the fastest/slowest measured group of the kind; kinds without a measurement named with the rate they take",
            "measured_kinds": kinds.iter().map(|(k, e)| (k.clone(), json!({"graphs": e.0, "cpu_seconds_per_graph": round3(e.1 / e.0), "low": round3(e.2), "high": round3(e.3)}))).collect::<serde_json::Map<_, _>>(),
            "plan_kinds": by_kind.iter().map(|(k, (n, c, src))| (k.clone(), json!({"graphs": n, "cpu_seconds_per_graph": round3(*c), "rate": src}))).collect::<serde_json::Map<_, _>>(),
            "by_stage_core_hours": by_stage.iter().map(|(st, e)| (st.clone(), json!({"graphs": e.3, "central": h(e.0), "low": h(e.1), "high": h(e.2)}))).collect::<serde_json::Map<_, _>>(),
            "total_core_hours": {"central": h(t), "low": h(lo), "high": h(hi)},
            "ten_most_expensive_groups": groups.iter().take(10).map(|(c, id, n, ch, st)| json!({"id": id, "graphs": n, "chunks": ch, "stage": st, "core_hours": h(*c)})).collect::<Vec<_>>(),
        }))?
    );
    Ok(0)
}
