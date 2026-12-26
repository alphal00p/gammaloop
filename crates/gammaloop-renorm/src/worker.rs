//! The long-lived, single-thread worker process (`... worker`).
//!
//! A worker reads JSON lines from stdin ([`ToWorker`]) and answers on stdout
//! ([`FromWorker`]); everything else it prints goes to stderr (the driver's
//! log of that worker). It holds the back-end's worker side (model, tables,
//! store handles) across items of one order, logs the unit id at the start of
//! every unit, appends every finished unit to the spill of its chunk, writes
//! the item's result file atomically at the end, and dies with its driver
//! (`PR_SET_PDEATHSIG`).
//!
//! Before every item the worker proves what it computes with: its back-end's
//! build id, the sha256 of its own executable, of the `[backend]` table and
//! of `config.toml` it loaded at start, and of every declared input file as
//! it is now. Any difference from what the driver expects is a named refusal
//! ([`FromWorker::Refused`]): the driver stops the drive by name. The proof
//! goes into the result header. A result file that exists already (another
//! node computed the item) is compared byte for byte: equal is recorded,
//! different is a refusal (the back-end is not deterministic).

use std::collections::BTreeMap;
use std::io::{BufRead, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use eyre::{Result, eyre};
use serde::{Deserialize, Serialize};

use crate::backend::{Registry, UnitEvaluator, UnitSpec, WorkerContext};
use crate::chunkfile::{
    Proof, RESULT_SCHEMA, ResultHeader, UnitResult, read_result, result_text, spill_append,
    spill_read,
};
use crate::config::RunConfig;
use crate::fsutil::{sha256_file, write_atomic};
use crate::store::SegmentStore;

/// One work item handed to a worker.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ItemMsg {
    pub phase: String,
    pub order: u32,
    pub item: String,
    pub chunk: String,
    pub class: String,
    /// Units to evaluate, in order.
    pub units: Vec<UnitSpec>,
    /// Units of the item handed to the heavy lane.
    pub deferred: Vec<String>,
    pub input_hash: String,
    pub build: String,
    pub result_path: PathBuf,
    pub spill_path: Option<PathBuf>,
    pub model: Option<(PathBuf, String)>,
    pub inputs: BTreeMap<String, PathBuf>,
    pub merged_stores: Vec<PathBuf>,
    pub segment: PathBuf,
    /// What the worker must prove it computes with.
    pub expected: Proof,
    /// sha256 of `config.toml` when the driver started.
    pub config_sha256: String,
}

/// Driver to worker.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(tag = "cmd", rename_all = "snake_case")]
pub enum ToWorker {
    Run(ItemMsg),
    /// Reference route against cache route for a unit whose checks failed.
    Diagnose {
        item: ItemMsg,
        out: PathBuf,
    },
    Exit,
}

/// Worker to driver.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(tag = "ev", rename_all = "snake_case")]
pub enum FromWorker {
    Ready {
        pid: u32,
    },
    UnitStart {
        unit: String,
    },
    UnitDone {
        unit: String,
        wall_s: f64,
        cpu_s: f64,
        peak_rss_mb: f64,
        kind: String,
        checks_pass: bool,
        resumed: bool,
    },
    ItemDone {
        item: String,
        path: PathBuf,
        /// The result file existed already, byte-equal (computed twice).
        duplicate: bool,
    },
    /// A named refusal: the proof differs from the driver's expectation, or
    /// a second evaluation of an item gave other bytes.
    Refused {
        item: String,
        reason: String,
    },
    ItemFailed {
        item: String,
        message: String,
    },
    Diagnosed {
        unit: String,
        agree: bool,
    },
}

/// Options of the worker command.
#[derive(Debug, Clone)]
pub struct WorkerOptions {
    pub run_dir: PathBuf,
    pub node: usize,
    pub worker: usize,
}

fn send(out: &mut impl Write, ev: &FromWorker) -> Result<()> {
    let mut line = serde_json::to_string(ev)?;
    line.push('\n');
    out.write_all(line.as_bytes())?;
    out.flush()?;
    Ok(())
}

fn cpu_seconds() -> f64 {
    // SAFETY: getrusage writes into the zeroed struct we own.
    unsafe {
        let mut ru: libc::rusage = std::mem::zeroed();
        if libc::getrusage(libc::RUSAGE_SELF, &mut ru) != 0 {
            return 0.0;
        }
        let tv = |t: libc::timeval| t.tv_sec as f64 + t.tv_usec as f64 * 1e-6;
        tv(ru.ru_utime) + tv(ru.ru_stime)
    }
}

/// `VmHWM` (peak RSS) of this process in MB.
pub fn peak_rss_mb() -> f64 {
    proc_status_kb(Path::new("/proc/self/status"), "VmHWM:").unwrap_or(0.0) / 1024.0
}

/// A `kB` field of a `/proc/<pid>/status` file.
pub fn proc_status_kb(path: &Path, field: &str) -> Option<f64> {
    let text = std::fs::read_to_string(path).ok()?;
    text.lines()
        .find(|l| l.starts_with(field))
        .and_then(|l| l.split_whitespace().nth(1))
        .and_then(|v| v.parse().ok())
}

fn reset_peak_rss() {
    // "5" resets VmHWM to the current RSS (Linux >= 4.0)
    let _ = std::fs::write("/proc/self/clear_refs", b"5");
}

fn die_with_parent() {
    // SAFETY: prctl and getppid with integer arguments.
    unsafe {
        if libc::prctl(libc::PR_SET_PDEATHSIG, libc::SIGKILL) != 0 {
            eprintln!("worker: PR_SET_PDEATHSIG: {}", std::io::Error::last_os_error());
            libc::_exit(3);
        }
        // the driver may have died before the signal was armed; its pid is
        // in the environment (a new parent may be a subreaper, not pid 1)
        let ppid = libc::getppid();
        let driver = std::env::var("GAMMALOOP_RENORM_DRIVER_PID")
            .ok()
            .and_then(|v| v.parse::<i32>().ok());
        if ppid == 1 || driver.is_some_and(|d| d != ppid) {
            libc::_exit(3);
        }
    }
    // the kernel kills a worker before other processes (MEMORY rules)
    if let Ok(v) = std::env::var("GAMMALOOP_RENORM_OOM_SCORE_ADJ") {
        let _ = std::fs::write("/proc/self/oom_score_adj", v.as_bytes());
    }
}

struct Open {
    key: String,
    eval: Box<dyn UnitEvaluator>,
}

struct StoreCache {
    key: String,
    store: SegmentStore,
}

/// Runs the worker loop until `exit` or end of input.
pub fn run_worker(registry: &Registry, opts: &WorkerOptions) -> Result<()> {
    die_with_parent();
    let config_path = opts.run_dir.join("config.toml");
    let config_sha = sha256_file(&config_path)?;
    let cfg = RunConfig::load(&opts.run_dir)?;
    let backend = registry.create(&cfg.backend, &opts.run_dir)?;
    // the worker's one projection
    let science = cfg.projection(backend.as_ref())?;
    let own = own_proof(backend.as_ref(), &science, own_exe_sha256()?);
    let stdin = std::io::stdin();
    let mut out = std::io::stdout().lock();
    send(
        &mut out,
        &FromWorker::Ready {
            pid: std::process::id(),
        },
    )?;
    let mut open: Option<Open> = None;
    let mut stores: Option<StoreCache> = None;
    for line in stdin.lock().lines() {
        let line = line?;
        if line.trim().is_empty() {
            continue;
        }
        let msg: ToWorker = serde_json::from_str(&line)?;
        let (item, diag_out) = match msg {
            ToWorker::Exit => break,
            ToWorker::Run(item) => (item, None),
            ToWorker::Diagnose { item, out } => (item, Some(out)),
        };
        // the worker side of the back-end, per order and model
        let key = format!(
            "{}|{:?}|{}",
            item.order,
            item.model.as_ref().map(|m| &m.1),
            serde_json::to_string(&item.inputs)?
        );
        if open.as_ref().is_none_or(|o| o.key != key) {
            let ctx = WorkerContext {
                run_dir: &opts.run_dir,
                node: opts.node,
                worker: opts.worker,
                order: item.order,
                model: item.model.as_ref().map(|(p, s)| (p.as_path(), s.as_str())),
                inputs: &item.inputs,
                engine_wall_limit_s: cfg.limits.engine_wall_limit_s,
                engine_second_wall_limit_s: cfg.limits.engine_second_wall_limit_s,
                engine_rss_guard_mb: cfg.limits.engine_rss_guard_mb,
            };
            open = Some(Open {
                key,
                eval: backend.open_worker(&ctx)?,
            });
        }
        let skey = format!("{:?}|{}", item.merged_stores, item.segment.display());
        if stores.as_ref().is_none_or(|s| s.key != skey) {
            stores = Some(StoreCache {
                key: skey,
                store: SegmentStore::open(&item.merged_stores, Some(item.segment.clone()))?,
            });
        }
        let eval = &mut open.as_mut().expect("opened").eval;
        let store = &mut stores.as_mut().expect("opened").store;
        store.set_writer(&item.item, &item.input_hash);
        let proof = match prove(&own, &config_sha, &config_path, &item) {
            Ok(p) => p,
            Err(reason) => {
                send(
                    &mut out,
                    &FromWorker::Refused {
                        item: item.item.clone(),
                        reason,
                    },
                )?;
                continue;
            }
        };
        if let Some(diag_out) = diag_out {
            let unit = item
                .units
                .first()
                .ok_or_else(|| eyre!("diagnose without a unit"))?;
            let (agree, text) = eval.diagnose(unit, store);
            crate::fsutil::write_json_atomic(
                &diag_out,
                &serde_json::json!({"unit": unit.id, "agree": agree, "diagnosis": text}),
            )?;
            send(
                &mut out,
                &FromWorker::Diagnosed {
                    unit: unit.id.clone(),
                    agree,
                },
            )?;
            continue;
        }
        let written = match run_item(&item, &proof, eval.as_mut(), store, &mut out) {
            Ok(w) => w,
            Err(e) => {
                send(
                    &mut out,
                    &FromWorker::ItemFailed {
                        item: item.item.clone(),
                        message: format!("{e:#}"),
                    },
                )?;
                continue;
            }
        };
        if written == Written::Differs {
            send(
                &mut out,
                &FromWorker::Refused {
                    item: item.item.clone(),
                    reason: format!(
                        "item {} computed twice gave different bytes ({}): the back-end is not deterministic",
                        item.item,
                        item.result_path.display()
                    ),
                },
            )?;
            continue;
        }
        send(
            &mut out,
            &FromWorker::ItemDone {
                item: item.item.clone(),
                path: item.result_path.clone(),
                duplicate: written == Written::Duplicate,
            },
        )?;
    }
    Ok(())
}

/// sha256 of this process's executable.
pub fn own_exe_sha256() -> Result<String> {
    crate::fsutil::exe_digest(Path::new("/proc/self/exe"))
}

/// What this worker proves it computes with, from its own view: the back-end's build id, the digest
/// `exe_sha256` of the program it runs as ([`own_exe_sha256`]: the program the site's
/// `workers.command` names) and the science digest of the configuration it loaded (the sha256 of the
/// worker's one `RunConfig::projection`). No operations value enters it; the inputs are added per item
/// ([`prove`]).
pub fn own_proof(
    backend: &dyn crate::backend::Backend,
    science: &crate::config::Projection,
    exe_sha256: String,
) -> Proof {
    Proof {
        build: backend.build_id(),
        exe_sha256,
        science_sha256: science.sha256.clone(),
        inputs: BTreeMap::new(),
    }
}

/// Compares the worker's own view with what the driver expects; `Err` is
/// the named reason of a refusal.
fn prove(
    own: &Proof,
    config_sha: &str,
    config_path: &Path,
    item: &ItemMsg,
) -> std::result::Result<Proof, String> {
    let e = &item.expected;
    if own.build != e.build {
        return Err(format!(
            "proof: the worker's build is {:?}, the run's {:?}",
            own.build, e.build
        ));
    }
    if own.exe_sha256 != e.exe_sha256 {
        return Err(format!(
            "proof: the worker's executable has digest {}, the run's worker {}",
            own.exe_sha256, e.exe_sha256
        ));
    }
    // the science digest is the proof's; the whole file's sha256 is a check within one drive (an attempt's
    // config.toml is fixed for its drive, and the driver stops when it changes)
    if own.science_sha256 != e.science_sha256 || config_sha != item.config_sha256 {
        return Err(
            "proof: the worker loaded another configuration than the driver (its science or config.toml differ)"
                .to_owned(),
        );
    }
    match sha256_file(config_path) {
        Ok(now) if now == config_sha => {}
        _ => {
            return Err(format!(
                "proof: {} changed during the drive",
                config_path.display()
            ));
        }
    }
    let mut p = own.clone();
    for (name, want) in &e.inputs {
        let path = item
            .inputs
            .get(name)
            .ok_or_else(|| format!("proof: input {name:?} not given to the worker"))?;
        let now = sha256_file(path).map_err(|err| format!("proof: input {name:?}: {err:#}"))?;
        if &now != want {
            return Err(format!(
                "proof: input {name:?} ({}) changed during the drive (sha256 {now}, the run's {want})",
                path.display()
            ));
        }
        p.inputs.insert(name.clone(), now);
    }
    Ok(p)
}

/// How an item's result was written.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Written {
    New,
    Duplicate,
    Differs,
}

fn run_item(
    item: &ItemMsg,
    proof: &Proof,
    eval: &mut dyn UnitEvaluator,
    store: &mut SegmentStore,
    out: &mut impl Write,
) -> Result<Written> {
    let mut done: BTreeMap<String, UnitResult> = BTreeMap::new();
    if let Some(sp) = &item.spill_path {
        for r in spill_read(sp, &item.input_hash)? {
            done.insert(r.unit.clone(), r);
        }
    }
    let mut results = Vec::with_capacity(item.units.len());
    for u in &item.units {
        if let Some(r) = done.remove(&u.id) {
            send(
                out,
                &FromWorker::UnitDone {
                    unit: u.id.clone(),
                    wall_s: 0.0,
                    cpu_s: 0.0,
                    peak_rss_mb: 0.0,
                    kind: outcome_kind(&r.outcome).into(),
                    checks_pass: r.outcome.checks_pass(),
                    resumed: true,
                },
            )?;
            results.push(r);
            continue;
        }
        send(out, &FromWorker::UnitStart { unit: u.id.clone() })?;
        eprintln!("unit start {} ({})", u.id, crate::fsutil::utc_stamp());
        reset_peak_rss();
        let t0 = Instant::now();
        let c0 = cpu_seconds();
        let _ = store.take_written();
        let outcome = match eval.evaluate(u, store) {
            Ok(o) => o,
            Err(failure) => {
                // ONLY VALUES ARE RESULTS: a failure is never spilled or published, its store writes are no one's
                // (the merge takes the declared writes of results only); the item fails by the existing route
                // with the observed cause, and the driver's crash rules bound it
                let _ = store.take_written();
                return Err(eyre!("unit {} {failure}", u.id));
            }
        };
        let wall = t0.elapsed().as_secs_f64();
        let cpu = cpu_seconds() - c0;
        let r = UnitResult {
            unit: u.id.clone(),
            stratum: u.stratum.clone(),
            loops: u.loops,
            outcome,
            store: store.take_written(),
            content_sha: None,
        };
        if let Some(sp) = &item.spill_path {
            spill_append(sp, &item.input_hash, &r)?;
        }
        send(
            out,
            &FromWorker::UnitDone {
                unit: u.id.clone(),
                wall_s: wall,
                cpu_s: cpu,
                // the worker's own peak and that of the processes it started for the unit
                peak_rss_mb: peak_rss_mb() + eval.children_peak_rss_mb().unwrap_or(0.0),
                kind: outcome_kind(&r.outcome).into(),
                checks_pass: r.outcome.checks_pass(),
                resumed: false,
            },
        )?;
        results.push(r);
    }
    let header = ResultHeader {
        schema: RESULT_SCHEMA.into(),
        phase: item.phase.clone(),
        item: item.item.clone(),
        chunk: item.chunk.clone(),
        class: item.class.clone(),
        input_hash: item.input_hash.clone(),
        build: item.build.clone(),
        units: item.units.iter().map(|u| u.id.clone()).collect(),
        deferred: item.deferred.clone(),
        proof: proof.clone(),
    };
    let text = result_text(&header, &results)?;
    let existing = read_result(&item.result_path, Some(&item.input_hash))
        .ok()
        .filter(|f| {
            f.header.proof == *proof
                && f.header.units == header.units
                && f.header.deferred == header.deferred
        });
    let written = if existing.is_some() {
        // computed elsewhere too (a late heartbeat, clock skew): never a
        // silent overwrite
        if std::fs::read(&item.result_path)? == text.as_bytes() {
            Written::Duplicate
        } else {
            Written::Differs
        }
    } else {
        write_atomic(&item.result_path, text.as_bytes())?;
        Written::New
    };
    if let Some(sp) = &item.spill_path {
        let _ = std::fs::remove_file(sp);
    }
    Ok(written)
}

/// `"values"`: the only kind of a result.
pub fn outcome_kind(o: &crate::backend::UnitOutcome) -> &'static str {
    match o {
        crate::backend::UnitOutcome::Values { .. } => "values",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn item(dir: &Path, expected: Proof, config_sha: &str) -> ItemMsg {
        ItemMsg {
            phase: "p".into(),
            order: 1,
            item: "c1".into(),
            chunk: "c1".into(),
            class: "A".into(),
            units: vec![],
            deferred: vec![],
            input_hash: "h".into(),
            build: "b".into(),
            result_path: dir.join("r.jsonl"),
            spill_path: None,
            model: None,
            inputs: [("in".to_owned(), dir.join("in.txt"))].into(),
            merged_stores: vec![],
            segment: dir.join("s.jsonl"),
            expected,
            config_sha256: config_sha.into(),
        }
    }

    // each layer of the worker's proof refuses on its own (the driver's
    // configuration scan and result check are other layers)
    #[test]
    fn the_worker_proof_refuses_every_difference_by_name() {
        let dir = tempfile::tempdir().unwrap();
        let cfg = dir.path().join("config.toml");
        std::fs::write(&cfg, "a = 1\n").unwrap();
        std::fs::write(dir.path().join("in.txt"), "v1\n").unwrap();
        let cfg_sha = sha256_file(&cfg).unwrap();
        let in_sha = sha256_file(&dir.path().join("in.txt")).unwrap();
        let own = Proof {
            build: "b1".into(),
            exe_sha256: "e1".into(),
            science_sha256: "k1".into(),
            inputs: BTreeMap::new(),
        };
        let mut expected = own.clone();
        expected.inputs.insert("in".into(), in_sha.clone());
        let ok = item(dir.path(), expected.clone(), &cfg_sha);
        let p = prove(&own, &cfg_sha, &cfg, &ok).unwrap();
        assert_eq!(p.inputs["in"], in_sha);
        // another build, executable, science
        for (field, word) in [
            ("build", "build"),
            ("exe", "executable"),
            ("science", "configuration"),
        ] {
            let mut e = expected.clone();
            match field {
                "build" => e.build = "b2".into(),
                "exe" => e.exe_sha256 = "e2".into(),
                _ => e.science_sha256 = "k2".into(),
            }
            let err = prove(&own, &cfg_sha, &cfg, &item(dir.path(), e, &cfg_sha)).unwrap_err();
            assert!(err.contains(word), "{field}: {err}");
        }
        // config.toml loaded at start differs from the driver's
        let err = prove(&own, "other", &cfg, &ok).unwrap_err();
        assert!(err.contains("configuration"), "{err}");
        // config.toml edited since: the worker's own re-hash
        std::fs::write(&cfg, "a = 2\n").unwrap();
        let err = prove(&own, &cfg_sha, &cfg, &ok).unwrap_err();
        assert!(err.contains("changed during the drive"), "{err}");
        std::fs::write(&cfg, "a = 1\n").unwrap();
        // an input edited since
        std::fs::write(dir.path().join("in.txt"), "v2\n").unwrap();
        let err = prove(&own, &cfg_sha, &cfg, &ok).unwrap_err();
        assert!(err.contains("\"in\"") && err.contains("changed"), "{err}");
    }
}
