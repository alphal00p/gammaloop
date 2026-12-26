//! Helpers of the driver's integration tests: run directories with the
//! synthetic back-end, drivers as child processes, comparisons of files.
#![allow(dead_code)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Output, Stdio};
use std::time::{Duration, Instant};

use gammaloop_renorm::backend::Registry;
use gammaloop_renorm::config::Layout;
use gammaloop_renorm::status::{UnitRecord, read_records};

/// The driver binary the tests run: a hard link (or a copy) of the built
/// binary, made once per build under the temporary directory. A build running
/// meanwhile in the same target directory replaces the target's file (cargo
/// unlinks and links it again), never the inode linked here, so drives already
/// running keep their worker's digest (seen in a gate run beside a build:
/// drives stopped on a changed worker digest, timing tests timed out).
pub fn bin() -> &'static str {
    static BIN: std::sync::OnceLock<String> = std::sync::OnceLock::new();
    BIN.get_or_init(|| {
        let built = std::path::Path::new(env!("CARGO_BIN_EXE_gammaloop-renorm"));
        let meta = std::fs::metadata(built).unwrap();
        let stamp = meta
            .modified()
            .unwrap()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir = std::env::temp_dir().join("gammaloop-renorm-test-bin");
        std::fs::create_dir_all(&dir).unwrap();
        let link = dir.join(format!("gammaloop-renorm-{}-{stamp}", meta.len()));
        if !link.exists() {
            let tmp = dir.join(format!(".{}.{}", std::process::id(), stamp));
            if std::fs::hard_link(built, &tmp).is_err() {
                std::fs::copy(built, &tmp).unwrap();
            }
            // published by a link, which never replaces: another test process may have published its own copy
            // meanwhile, and a child of it may already run that inode (a rename replaced it, and that child's
            // current_exe() then named a deleted file); the first copy published stays
            let published = std::fs::hard_link(&tmp, &link);
            let _ = std::fs::remove_file(&tmp);
            assert!(
                published.is_ok() || link.exists(),
                "publishing the test binary: {published:?}"
            );
            // links of older builds are removed a day after their inode was
            // last linked (ctime: making a link sets it; atime is not kept
            // on every file system, and a build's mtime is older than its
            // link, so neither tells whether another test process still
            // runs that build)
            for e in std::fs::read_dir(&dir).unwrap().flatten() {
                use std::os::unix::fs::MetadataExt;
                let now = std::time::SystemTime::now()
                    .duration_since(std::time::UNIX_EPOCH)
                    .unwrap()
                    .as_secs() as i64;
                let old = e.metadata().ok().is_some_and(|m| now - m.ctime() > 86_400);
                if old && e.path() != link {
                    let _ = std::fs::remove_file(e.path());
                }
            }
        }
        link.to_string_lossy().into_owned()
    })
}

/// The base configuration: two orders, three phases' worth of classes.
/// `extra_backend` is appended inside `[backend]` (rules), `extra` at the end.
pub fn config(limits: &str, stop_rule: &str, backend_extra: &str) -> String {
    let stop_rule = if stop_rule.is_empty() {
        "off = \"tests of other machinery than the stop rule\""
    } else {
        stop_rule
    };
    format!(
        r#"
[run]
name = "test"
target_chunk_s = 0.2
max_units_per_chunk = 6
nodes = 1
budget_core_h = 1.0

[inputs]
hatDelta1 = "inputs/hatDelta1.txt"
inA2 = "inputs/inA2.txt"
hatA1 = "inputs/hatA1.txt"
classlist = "inputs/classlist.txt"

[workers]
per_node = 3
numa = "off"

[limits]
node_mem_mb = 100000.0
heartbeat_s = 0.3
stale_min_s = 4.0
status_interval_s = 1.0
rss_sample_s = 0.05
watchdog_floor_s = 30.0
{limits}

[stop_rule]
{stop_rule}

[backend]
name = "synthetic"
seed = 11
{backend_extra}

[[backend.phases]]
id = "o1.A"
order = 1

[[backend.phases]]
id = "o2.B"
order = 2
deps = ["o1.A"]

[[backend.classes]]
phase = "o1.A"
name = "A1"
units = 12
loops = 1
stratum = "L1.a"
time_ms = 40
store_put = true
inputs = ["hatA1"]

[[backend.classes]]
phase = "o1.A"
name = "A2"
units = 8
loops = 1
stratum = "L1.b"
time_ms = 40
samples = 2
inputs = ["inA2"]

[[backend.classes]]
phase = "o2.B"
name = "B1"
units = 10
loops = 2
stratum = "L2.a"
time_ms = 50
inputs = ["model"]
store_get = "A1"

[[backend.classes]]
phase = "o2.B"
name = "B2"
units = 6
loops = 1
stratum = "L1.c"
time_ms = 50
inputs = ["hatDelta1"]

[[backend.classes]]
phase = "o2.B"
name = "B3"
units = 4
loops = 2
stratum = "L2.b"
time_ms = 50
store_get = "A1"
"#
    )
}

/// Symbolica's fixed abort when a process cannot start another restricted thread (an attempt that shows it has NO
/// RESULT).
pub const RESTRICTED_ABORT: &str = "Cannot start another restricted Symbolica thread";

/// Ends the test with Symbolica's restricted-thread abort marker ALONE when a child's captured output holds it, so
/// that the gate's classifier sees an abort, never a failed (killed) test. Called on a child's output BEFORE any
/// ordinary assertion on it; nothing else of the output is printed.
pub fn abort_marker_only(o: &Output) {
    if holds_abort(o) {
        panic!("{RESTRICTED_ABORT}");
    }
}

/// Whether a child's captured output (either stream) holds Symbolica's restricted-thread abort marker.
pub fn holds_abort(o: &Output) -> bool {
    let m = RESTRICTED_ABORT.as_bytes();
    [&o.stdout, &o.stderr].iter().any(|b| b.windows(m.len()).any(|w| w == m))
}

/// Writes a run directory's inputs and its `config.in.toml`; returns the run and the configuration's path.
fn run_inputs(dir: &Path, config_text: &str) -> (PathBuf, PathBuf) {
    let run = dir.to_path_buf();
    std::fs::create_dir_all(run.join("inputs")).unwrap();
    std::fs::write(run.join("inputs/hatDelta1.txt"), "hatDelta1 v1\n").unwrap();
    std::fs::write(run.join("inputs/inA2.txt"), "inA2 v1\n").unwrap();
    std::fs::write(run.join("inputs/hatA1.txt"), "hatA1 v1\n").unwrap();
    std::fs::write(run.join("inputs/classlist.txt"), "3 v1\n").unwrap();
    let cfg = run.join("config.in.toml");
    std::fs::write(&cfg, config_text).unwrap();
    (run, cfg)
}

/// [`make_run`] whose planner's environment the test sets itself: `set` edits the planner's `Command` before its
/// arguments, as [`spawn_drive_with`] does for the driver (a test takes variables out of the inherited environment
/// this way). A failed plan is reported by its exit status only, never by its output; the planner's output is
/// returned with the run, captured and not printed. No `Debug` of the `Command` or of a spawn error (a failed
/// start names the error's kind only).
pub fn make_run_with(dir: &Path, config_text: &str, set: impl FnOnce(&mut Command)) -> (PathBuf, Output) {
    let (run, cfg) = run_inputs(dir, config_text);
    let mut c = Command::new(bin());
    set(&mut c);
    let out = c
        .args(["plan", "--config"])
        .arg(&cfg)
        .arg("--run")
        .arg(&run)
        .output()
        .unwrap_or_else(|e| panic!("starting the planner failed: {}", e.kind()));
    abort_marker_only(&out);
    assert!(out.status.success(), "plan failed ({}; its output is not printed)", out.status);
    (run, out)
}

/// Makes a run directory with inputs and `config.toml` and plans it.
pub fn make_run(dir: &Path, config_text: &str) -> PathBuf {
    let (run, cfg) = run_inputs(dir, config_text);
    let out = Command::new(bin())
        .args(["plan", "--config"])
        .arg(&cfg)
        .arg("--run")
        .arg(&run)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "plan failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    run
}

/// The run and node of every driver a test started (by pid), so that a killed
/// driver's worker slice can be removed (the driver removes it itself when it
/// ends; a SIGKILL leaves it, and every test's run directory is new).
static DRIVES: std::sync::Mutex<BTreeMap<u32, (PathBuf, usize)>> =
    std::sync::Mutex::new(BTreeMap::new());

/// Starts a driver (own process group, so a test can kill it with its workers).
pub fn spawn_drive(run: &Path, node: usize) -> Child {
    spawn_drive_env(run, node, &[])
}

/// [`spawn_drive`] with extra variables in the driver's environment.
pub fn spawn_drive_env(run: &Path, node: usize, env: &[(&str, &str)]) -> Child {
    spawn_drive_with(run, node, |c| {
        c.envs(env.iter().copied());
    })
}

/// [`spawn_drive`] whose driver environment the test sets itself (`set` edits the driver's `Command` before its
/// arguments; a test takes variables out of the inherited environment this way).
pub fn spawn_drive_with(run: &Path, node: usize, set: impl FnOnce(&mut Command)) -> Child {
    let c = spawn_drive_inner(run, node, set);
    DRIVES
        .lock()
        .unwrap()
        .insert(c.id(), (run.to_path_buf(), node));
    c
}

fn spawn_drive_inner(run: &Path, node: usize, set: impl FnOnce(&mut Command)) -> Child {
    use std::os::unix::process::CommandExt;
    let mut cmd = Command::new(bin());
    set(&mut cmd);
    cmd.args(["drive", "--run"])
        .arg(run)
        .args(["--node", &node.to_string()])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .process_group(0);
    // the driver dies with its test (a test killed by the harness's timeout
    // must not leave a driver running; its workers die with it)
    // the driver starts with a core limit of 1 byte (soft; below a page, so systemd-coredump
    // stores nothing even then): the driver must lower it to 0 itself, which a test reads
    // from a live worker
    // SAFETY: prctl and setrlimit are async-signal-safe.
    unsafe {
        cmd.pre_exec(|| {
            libc::prctl(libc::PR_SET_PDEATHSIG, libc::SIGKILL);
            let mut r = libc::rlimit {
                rlim_cur: 0,
                rlim_max: 0,
            };
            if libc::getrlimit(libc::RLIMIT_CORE, &mut r) == 0 && r.rlim_max >= 1 {
                r.rlim_cur = 1;
                libc::setrlimit(libc::RLIMIT_CORE, &r);
            }
            Ok(())
        });
    }
    cmd.spawn().unwrap()
}

/// Runs a driver to its end.
pub fn drive(run: &Path, node: usize) -> Output {
    let c = spawn_drive(run, node);
    c.wait_with_output().unwrap()
}

/// Runs a driver and asserts it completed.
pub fn drive_ok(run: &Path) {
    let o = drive(run, 0);
    assert!(
        o.status.success(),
        "drive failed ({:?}): {}\n{}",
        o.status,
        String::from_utf8_lossy(&o.stdout),
        String::from_utf8_lossy(&o.stderr)
    );
}

/// Runs a driver that must end UNFINISHED (exit 5, `{"status": "unfinished"}`): the units of its end record,
/// each with its phase, unit and the reason its quarantine mark observed.
pub fn drive_unfinished(run: &Path) -> Vec<serde_json::Value> {
    let o = drive(run, 0);
    let out = String::from_utf8_lossy(&o.stdout).into_owned();
    assert_eq!(o.status.code(), Some(5), "{out}\n{}", String::from_utf8_lossy(&o.stderr));
    let last = out.lines().rev().find(|l| !l.trim().is_empty()).unwrap_or("");
    let end: serde_json::Value = serde_json::from_str(last).unwrap_or_else(|e| panic!("{e}: {out}"));
    assert_eq!(end["status"], "unfinished", "{end}");
    end["units"].as_array().unwrap().clone()
}

/// Runs a driver with extra environment variables (a test harness's switches, e.g. the synthetic back-end's).
pub fn drive_with(run: &Path, env: &[(&str, &str)]) -> Output {
    spawn_drive_env(run, 0, env).wait_with_output().unwrap()
}

/// [`drive_with`], asserting that the drive completed.
pub fn drive_ok_with(run: &Path, env: &[(&str, &str)]) {
    let o = drive_with(run, env);
    assert!(
        o.status.success(),
        "drive failed ({:?}): {}\n{}",
        o.status,
        String::from_utf8_lossy(&o.stdout),
        String::from_utf8_lossy(&o.stderr)
    );
}

/// Kills a driver and its workers (SIGKILL to the process group).
pub fn kill_group(c: &mut Child) {
    unsafe {
        libc::kill(-(c.id() as i32), libc::SIGKILL);
    }
    let _ = c.wait();
    release_slice(c.id());
}

/// Removes the worker slice of a driver this test killed (named in its node's
/// events); call it once the driver and its workers are gone.
pub fn release_slice(driver_pid: u32) {
    let Some((run, node)) = DRIVES.lock().unwrap().remove(&driver_pid) else {
        return;
    };
    let file = run.join("events").join(format!("node{node}.jsonl"));
    let Ok((lines, _)) = gammaloop_renorm::fsutil::read_checked_lines(&file) else {
        return;
    };
    let names: std::collections::BTreeSet<String> = lines
        .iter()
        .filter_map(|l| serde_json::from_str::<serde_json::Value>(l).ok())
        .filter(|x| x["kind"] == "workers_slice")
        .filter_map(|x| x["slice"].as_str().map(str::to_owned))
        .collect();
    for name in names {
        gammaloop_renorm::numa::remove_slice(&name);
    }
}

/// All unit records of a run (every phase, every node).
pub fn records(run: &Path) -> Vec<UnitRecord> {
    let layout = Layout::new(run);
    let mut v = Vec::new();
    for p in ["o1.A", "o2.B", "o1.S", "o1.D"] {
        v.extend(read_records(&layout, p).unwrap());
    }
    v
}

/// Units evaluated (records not taken from a spill).
pub fn evaluations(run: &Path) -> Vec<String> {
    records(run)
        .into_iter()
        .filter(|r| !r.resumed)
        .map(|r| r.unit)
        .collect()
}

/// Waits until `f` holds (or panics after `secs`).
pub fn wait_until(secs: f64, mut f: impl FnMut() -> bool) {
    let t0 = Instant::now();
    while !f() {
        assert!(
            t0.elapsed().as_secs_f64() < secs,
            "condition not reached in {secs} s"
        );
        std::thread::sleep(Duration::from_millis(20));
    }
}

/// The deterministic files of a run, relative path -> bytes: chunk and unit
/// results, merged sums, merged stores, barrier outputs, models.
pub fn result_files(run: &Path) -> BTreeMap<String, Vec<u8>> {
    let mut out = BTreeMap::new();
    for top in ["results", "units", "merged", "models"] {
        let root = run.join(top);
        let mut stack = vec![root.clone()];
        while let Some(d) = stack.pop() {
            let Ok(rd) = std::fs::read_dir(&d) else {
                continue;
            };
            for e in rd.flatten() {
                let p = e.path();
                if p.is_dir() {
                    stack.push(p);
                    continue;
                }
                let name = p.file_name().unwrap().to_string_lossy().into_owned();
                // barrier.json and model records carry absolute paths and times
                if name == "barrier.json"
                    || name.ends_with(".json") && top == "models"
                    || name.ends_with(".lock")
                {
                    continue;
                }
                out.insert(
                    p.strip_prefix(run).unwrap().to_string_lossy().into_owned(),
                    std::fs::read(&p).unwrap(),
                );
            }
        }
    }
    out
}

/// Asserts two runs have byte-equal result files.
pub fn assert_same_files(a: &Path, b: &Path) {
    let fa = result_files(a);
    let fb = result_files(b);
    let ka: Vec<&String> = fa.keys().collect();
    let kb: Vec<&String> = fb.keys().collect();
    assert_eq!(ka, kb, "different sets of result files");
    for (k, v) in &fa {
        assert!(v == &fb[k], "file {k} differs");
    }
    assert!(fa.keys().any(|k| k.ends_with("sums.json")));
}

/// Event lines of a run of a given kind.
pub fn events(run: &Path, kind: &str) -> Vec<serde_json::Value> {
    let mut v = Vec::new();
    let Ok(rd) = std::fs::read_dir(run.join("events")) else {
        return v;
    };
    for e in rd.flatten() {
        let (lines, _) = gammaloop_renorm::fsutil::read_checked_lines(&e.path()).unwrap();
        for l in lines {
            let x: serde_json::Value = serde_json::from_str(&l).unwrap();
            if x["kind"] == kind {
                v.push(x);
            }
        }
    }
    v
}

/// Compares two runs by value with the synthetic back-end.
pub fn compare(a: &Path, b: &Path) -> gammaloop_renorm::merge::Comparison {
    gammaloop_renorm::merge::compare_runs(&Registry::with_builtin(), a, b, None).unwrap()
}

/// The number of units planned in a run's phases.
pub fn planned_units(run: &Path) -> usize {
    let layout = Layout::new(run);
    let mut n = 0;
    for p in ["o1.A", "o2.B", "o1.S"] {
        if let Ok(m) = gammaloop_renorm::manifest::Manifest::read(&layout.manifest(p)) {
            n += m.header.units;
        }
    }
    n
}

/// The largest chunk of a run (units).
pub fn max_chunk_units(run: &Path) -> usize {
    let layout = Layout::new(run);
    let mut n = 0;
    for p in ["o1.A", "o2.B", "o1.S"] {
        if let Ok(m) = gammaloop_renorm::manifest::Manifest::read(&layout.manifest(p)) {
            n = n.max(m.chunks.iter().map(|c| c.units.len()).max().unwrap_or(0));
        }
    }
    n
}

/// Runs a driver; kills it and panics after `secs` (a drive that spins).
pub fn drive_within(run: &Path, node: usize, secs: f64) -> Output {
    let mut c = spawn_drive(run, node);
    let t0 = Instant::now();
    loop {
        if c.try_wait().unwrap().is_some() {
            return c.wait_with_output().unwrap();
        }
        if t0.elapsed().as_secs_f64() > secs {
            kill_group(&mut c);
            panic!("the drive did not end within {secs} s");
        }
        std::thread::sleep(Duration::from_millis(50));
    }
}

/// The reason of a drive that ended `failed` (its last stdout line).
pub fn failed_reason(o: &Output) -> String {
    let out = String::from_utf8_lossy(&o.stdout);
    let last = out.lines().last().unwrap_or("");
    let v: serde_json::Value = serde_json::from_str(last).unwrap_or_default();
    assert_eq!(
        v["status"],
        "failed",
        "not a failed drive: {last}\n{}",
        String::from_utf8_lossy(&o.stderr)
    );
    v["reason"].as_str().unwrap_or("").to_owned()
}
