//! A share of a packed run, computed by one job on a machine that nobody watches: the units of its tasks in a sealed list
//! that have no pack in the common store yet.
//!
//! The job has a folder of its own, KIT, a copy of the sealed inputs that every job of the campaign gets:
//!
//! ```text
//! KIT/SEALED             the output of `sha256sum`, paths relative to KIT; the caller gives the sha256 of this file
//! KIT/config.toml        the run's configuration; its inputs are paths relative to KIT, each named in SEALED
//! KIT/<list>             lines `task TAB unit`; a unit stands in it once
//! KIT/drive/             made here: the folder of this job's drive
//! ```
//!
//! and one folder, STORE, in common with the other jobs, which may lie on a slow or distant file system:
//!
//! ```text
//! STORE/SEALED           the same file as KIT/SEALED: the store holds the packs of one kit only
//! STORE/packs/           the packs, each written beside its place, synced, renamed and read back ([`super::container`])
//! STORE/STOP             while it is there no job starts a unit, and the running ones end after the graph in flight
//! STORE/class_stops/     a class one job stopped is stopped in all of them
//! STORE/jobs/<job>.jsonl the account of a job, one JSON object a line, only appended to
//! ```
//!
//! The same call can be made again at any time, by the same job or by a later one with other limits: it takes what has no
//! pack. A unit that fails twice in a job is left open there, named with the reason, and holds up nothing else. Two jobs
//! with the same unit do the work twice and lose nothing: a pack appears whole or not at all.
//!
//! The lines of the account (`event`): `start`, `unit` (one for each end of a try), `note` (a hold, a stopped class, a
//! failure that is the machine's), `alive`, `end`, `refused`. A job that was killed has no `end`. A line that is no JSON
//! was cut off (a killed job, a full store); what it said and was not lost with the job stands whole in the next one.

use std::collections::{BTreeMap, BTreeSet};
use std::io::{Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::{Duration, Instant};

use eyre::{Result, WrapErr, eyre};
use serde_json::{Value, json};

use super::container::read_index;
use super::unit::{Kind, PART_INPUT, unit_id};
use crate::backend::{Registry, UnitOutcome};
use crate::config::{Layout, RunConfig, safe_name};
use crate::driver::{DriveEnd, DriveOptions, drive};
use crate::fsutil::{host_name, plain_path, read_checked_lines, sha256_file, sha256_hex, utc_stamp, write_atomic};
use crate::status::UnitRecord;

pub const ACCOUNT_SCHEMA: &str = "gammaloop-renorm.share/1";
/// The list of the sealed files, in the kit and in the store.
pub const SEALED_FILE: &str = "SEALED";
/// How often the account looks at the drive, and how often it says that the job is alive.
const LOOK: Duration = Duration::from_secs(2);
const ALIVE: Duration = Duration::from_secs(300);

/// The events of the drive that go into the account.
const NOTED: [&str; 8] =
    ["class_stopped", "held", "last_start", "quarantined", "released", "stop_flag", "stopped_by_name", "worker_failure"];

/// What a job is told.
#[derive(Debug, Clone, PartialEq)]
pub struct ShareOptions {
    pub kit: PathBuf,
    pub sealed_sha256: String,
    pub store: PathBuf,
    /// The list of the units, relative to the kit.
    pub units: PathBuf,
    /// The first and the last task of the list that are this job's.
    pub tasks: (u32, u32),
    /// The name of the account; a job that is started again under the same name goes on in the same file.
    pub job: String,
    pub workers: usize,
    /// The memory for the workers and their engines, MB.
    pub mem_mb: f64,
    /// The limits of a graph in place of the configuration's: s, s alone in its process, MB of its process.
    pub wall_s: Option<f64>,
    pub second_wall_s: Option<f64>,
    pub guard_mb: Option<f64>,
    /// No unit is started later than this many seconds after the start.
    pub last_start_s: Option<f64>,
    /// Check everything and say what would be computed; start nothing and write nothing.
    pub look: bool,
    pub worker_cmd: Option<Vec<String>>,
}

/// The sealed files of a kit: path -> sha256, every one of them compared with the file.
fn sealed_files(kit: &Path, sha256: &str) -> Result<BTreeMap<String, String>> {
    let path = kit.join(SEALED_FILE);
    let bytes = std::fs::read(&path).wrap_err_with(|| format!("reading {}", path.display()))?;
    let found = sha256_hex(&bytes);
    if found != sha256 {
        return Err(eyre!("REFUSED [NotTheKit] {}: sha256 {found}, the call says {sha256}", path.display()));
    }
    let mut out = BTreeMap::new();
    for l in std::str::from_utf8(&bytes)?.lines() {
        let (want, name) = l.split_once("  ").ok_or_else(|| eyre!("REFUSED [NotTheKit] {SEALED_FILE}: the line {l:?}"))?;
        if !plain_path(name.as_bytes(), false) || out.insert(name.to_owned(), want.to_owned()).is_some() {
            return Err(eyre!("REFUSED [NotTheKit] {SEALED_FILE}: {name:?} is no plain relative path, or stands twice"));
        }
        let found = sha256_file(&kit.join(name))?;
        if found != want {
            return Err(eyre!("REFUSED [NotTheKit] {name}: sha256 {found}, sealed {want}"));
        }
    }
    Ok(out)
}

/// The units of the tasks `first` to `last` in the list, in its order.
fn units_of(list: &str, (first, last): (u32, u32)) -> Result<Vec<(String, usize)>> {
    let (mut seen, mut out) = (BTreeSet::new(), Vec::new());
    for l in list.lines().filter(|l| !l.starts_with('#')) {
        let bad = || eyre!("REFUSED [List] the line {l:?}");
        let (task, unit) = l.split_once('\t').ok_or_else(bad)?;
        let task: u32 = task.parse().map_err(|_| bad())?;
        let (class, chunk) = unit.split_once('#').ok_or_else(bad)?;
        let chunk: usize = chunk.parse().map_err(|_| bad())?;
        if unit_id(class, Kind::Main, chunk) != unit || !seen.insert(unit) {
            return Err(eyre!("REFUSED [List] {unit}: twice, or another spelling"));
        }
        if (first..=last).contains(&task) {
            out.push((class.to_owned(), chunk));
        }
    }
    if out.is_empty() {
        return Err(eyre!("REFUSED [List] no unit of the tasks {first} to {last}"));
    }
    Ok(out)
}

/// The account of a job. What cannot be written now is written later: the job does not end for it.
struct Account {
    path: PathBuf,
    waiting: String,
    /// The file may end inside a line: at the start, and after a write that failed.
    unsure: bool,
}

impl Account {
    fn new(path: PathBuf) -> Self {
        Account { path, waiting: String::new(), unsure: true }
    }

    fn say(&mut self, event: &str, mut fields: Value) {
        fields["event"] = json!(event);
        fields["utc"] = json!(utc_stamp());
        self.waiting.push_str(&format!("{fields}\n"));
        self.write();
    }

    fn write(&mut self) {
        if self.waiting.is_empty() {
            return;
        }
        let append = || -> std::io::Result<()> {
            let mut f = std::fs::OpenOptions::new().create(true).read(true).append(true).open(&self.path)?;
            if self.unsure && f.metadata()?.len() > 0 {
                let mut end = [0];
                f.seek(SeekFrom::End(-1))?;
                f.read_exact(&mut end)?;
                if end != *b"\n" {
                    f.write_all(b"\n")?;
                }
            }
            f.write_all(self.waiting.as_bytes())
        };
        match append() {
            Ok(()) => {
                self.waiting.clear();
                self.unsure = false;
            }
            Err(e) => {
                self.unsure = true;
                eprintln!("share: the account {} waits: {e}", self.path.display());
            }
        }
    }
}

/// What the account has seen of the drive.
struct Watch<'a> {
    layout: &'a Layout,
    phase: String,
    records: usize,
    events: usize,
    /// Units with a result whose file was not there yet at the last look.
    done: Vec<UnitRecord>,
    n_done: usize,
    n_failed: usize,
    /// The last reason of a unit's failure.
    why: BTreeMap<String, String>,
}

impl Watch<'_> {
    /// The new lines of the drive's records and events, into the account.
    fn look(&mut self, account: &mut Account, last: bool) -> Result<()> {
        let (records, _) = read_checked_lines(&self.layout.records(&self.phase, 0))?;
        for l in &records[self.records.min(records.len())..] {
            let r: UnitRecord = serde_json::from_str(l)?;
            if r.kind == "values" {
                self.done.push(r);
            } else {
                self.n_failed += 1;
                let why = r.cause.clone().unwrap_or_default();
                account.say("unit", json!({"unit": r.unit, "end": r.kind, "seconds": r.wall_s, "why": why}));
                self.why.insert(r.unit, why);
            }
        }
        self.records = records.len();
        for r in std::mem::take(&mut self.done) {
            match self.result(&r) {
                Some(mut v) => {
                    self.n_done += 1;
                    v["unit"] = json!(r.unit);
                    v["end"] = json!("done");
                    v["seconds"] = json!(r.wall_s);
                    account.say("unit", v);
                }
                None if last => account.say("unit", json!({"unit": r.unit, "end": "done", "seconds": r.wall_s, "why": "its result file cannot be read"})),
                None => self.done.push(r),
            }
        }
        let (events, _) = read_checked_lines(&self.layout.events(0))?;
        for l in &events[self.events.min(events.len())..] {
            let v: Value = serde_json::from_str(l)?;
            let kind = v["kind"].as_str().unwrap_or_default();
            if NOTED.contains(&kind) {
                if let (Some(u), Some(why)) = (v["unit"].as_str(), v["reason"].as_str()) {
                    self.why.insert(u.to_owned(), why.to_owned());
                }
                account.say("note", json!({"what": v}));
            }
        }
        self.events = events.len();
        account.write();
        Ok(())
    }

    /// The numbers of a finished unit from its result.
    fn result(&self, r: &UnitRecord) -> Option<Value> {
        let file = crate::chunkfile::read_result(&self.layout.chunk_result(&self.phase, &r.class, &r.chunk), None).ok()?;
        let unit = file.units.iter().find(|u| u.unit == r.unit)?;
        let UnitOutcome::Values { record, .. } = &unit.outcome;
        let n = |k: &str| record["for_closing"][k].as_object().map_or(0, serde_json::Map::len);
        let mut out = json!({"flagged": n("flagged"), "held": n("held")});
        for k in ["graphs", "ok", "open_graphs", "engine_cpu_s", "engine_peak_rss_mb", "engine_warnings"] {
            out[k] = record[k].clone();
        }
        out["pack_sha256"] = record["pack"]["sha256"].clone();
        out["pack_bytes"] = record["pack"]["bytes"].clone();
        Some(out)
    }

    fn in_work(&self) -> usize {
        let there = std::fs::read_dir(self.layout.claims_dir(&self.phase)).into_iter().flatten().flatten();
        there.filter(|e| e.path().extension().is_some_and(|x| x == "claim")).count()
    }
}

/// What a job has to do, after every check.
struct Work {
    /// The units of the tasks, and those without a pack.
    units: Vec<(String, usize)>,
    left: Vec<(String, usize)>,
    config: RunConfig,
}

fn pack_of(store: &Path, (class, chunk): &(String, usize)) -> PathBuf {
    store.join("packs").join(class).join(format!("c{chunk}.pack.zst"))
}

/// Whether the unit has a pack: its trailer and its index are whole and name the unit. Its members are checked by whoever
/// reads them; the writer has read them back.
fn has_pack(store: &Path, unit: &(String, usize)) -> bool {
    read_index(&pack_of(store, unit)).is_ok_and(|i| i.unit == unit_id(&unit.0, Kind::Main, unit.1))
}

fn work_of(o: &ShareOptions) -> Result<Work> {
    let sealed = sealed_files(&o.kit, &o.sealed_sha256)?;
    let there = sha256_file(&o.store.join(SEALED_FILE)).wrap_err("the store's list of the sealed files")?;
    if there != o.sealed_sha256 {
        return Err(eyre!("REFUSED [NotTheKit] the store {} is another kit's: {there}", o.store.display()));
    }
    let own = sha256_file(Path::new("/proc/self/exe"))?;
    if !sealed.values().any(|s| *s == own) {
        return Err(eyre!("REFUSED [NotTheKit] the program that runs has the sha256 {own}, which is not sealed"));
    }
    let need = |name: &str| sealed.contains_key(name).then_some(()).ok_or_else(|| eyre!("REFUSED [NotTheKit] {name} is not sealed"));
    let list = o.units.to_str().ok_or_else(|| eyre!("the list's name"))?;
    need("config.toml")?;
    need(list)?;
    let mut config = RunConfig::load(&o.kit)?;
    if !config.workers.command.is_empty() || config.inputs.contains_key(PART_INPUT) {
        return Err(eyre!("REFUSED [Config] a kit's configuration names no worker command and no input {PART_INPUT}"));
    }
    for path in config.inputs.values_mut() {
        let name = path.to_str().ok_or_else(|| eyre!("an input's name"))?.to_owned();
        need(&name)?;
        *path = o.kit.join(&name);
        // what stands beside a binary names its commit
        let commit = format!("{name}.commit");
        if o.kit.join(&commit).exists() {
            need(&commit)?;
        }
    }
    let units = units_of(&std::fs::read_to_string(o.kit.join(list))?, o.tasks)?;
    let left = units.iter().filter(|u| !has_pack(&o.store, u)).cloned().collect();
    Ok(Work { units, left, config })
}

/// The configuration of the job's drive.
fn configure(o: &ShareOptions, mut c: RunConfig, run: &Path) -> Result<RunConfig> {
    c.inputs.insert(PART_INPUT.to_owned(), run.join("part.txt"));
    c.workers.per_node = o.workers;
    c.limits.node_mem_mb = o.mem_mb;
    c.limits.single_lane = true;
    for (to, from) in [
        (&mut c.limits.engine_wall_limit_s, o.wall_s),
        (&mut c.limits.engine_second_wall_limit_s, o.second_wall_s),
        (&mut c.limits.engine_rss_guard_mb, o.guard_mb),
        (&mut c.holds.last_start_s, o.last_start_s),
    ] {
        if let Some(v) = from {
            *to = v;
        }
    }
    c.holds.stop_flags.push(o.store.join("STOP"));
    c.holds.shared_class_stops = vec![o.store.join("class_stops")];
    if c.holds.min_free_gb > 0.0 {
        c.holds.free_disk_of = vec![run.to_path_buf(), o.store.clone()];
    }
    c.validate()?;
    Ok(c)
}

/// Runs a share and returns the exit code and the last line of the account: 0 every unit has a pack, 5 some are open, 6
/// stopped, 4 the drive failed by name (a wrong setting, a machine that fails again and again).
///
/// # Errors
///
/// Anything that is not as it was sealed, before a unit is started; an operating-system error of the drive.
pub fn share(registry: &Registry, o: &ShareOptions) -> Result<(i32, Value)> {
    let name = |u: &(String, usize)| unit_id(&u.0, Kind::Main, u.1);
    if safe_name(&o.job) != o.job || o.workers == 0 || !(o.mem_mb.is_finite() && o.mem_mb > 0.0) || o.tasks.0 > o.tasks.1 {
        return Err(eyre!("REFUSED [Share] a job's name of letters, digits, '.', '_' and '-', a worker, memory above 0, tasks in order"));
    }
    if !o.store.is_absolute() || !o.store.is_dir() {
        return Err(eyre!("REFUSED [Share] the store {} is no folder with an absolute path", o.store.display()));
    }
    let mut account = Account::new(o.store.join("jobs").join(format!("{}.jsonl", o.job)));
    let who = json!({"schema": ACCOUNT_SCHEMA, "job": o.job, "host": host_name(), "sealed_sha256": o.sealed_sha256,
        "tasks": [o.tasks.0, o.tasks.1], "workers": o.workers, "mem_mb": o.mem_mb});
    let refuse = |account: &mut Account, e: eyre::Report| {
        if !o.look {
            account.say("refused", json!({"who": who, "why": format!("{e:#}")}));
        }
        e
    };
    if !o.look {
        std::fs::create_dir_all(o.store.join("jobs"))?;
        std::fs::create_dir_all(o.store.join("packs"))?;
        std::fs::create_dir_all(o.store.join("class_stops"))?;
    }
    let run = o.kit.join("drive");
    let work = work_of(o).and_then(|w| {
        if run.exists() {
            return Err(eyre!("REFUSED [Share] {} is there: each start has a new copy of the kit", run.display()));
        }
        Ok((configure(o, w.config.clone(), &run)?, w))
    });
    let (config, work) = work.map_err(|e| refuse(&mut account, e))?;
    let mut start = who.clone();
    start["units"] = json!(work.units.len());
    start["present"] = json!(work.units.len() - work.left.len());
    start["to_do"] = json!(work.left.len());
    start["limits"] = json!({"wall_s": config.limits.engine_wall_limit_s, "second_wall_s": config.limits.engine_second_wall_limit_s,
        "guard_mb": config.limits.engine_rss_guard_mb, "last_start_s": config.holds.last_start_s});
    if o.look {
        start["open"] = json!(work.left.iter().map(name).collect::<Vec<_>>());
        return Ok((if work.left.is_empty() { 0 } else { 5 }, start));
    }
    account.say("start", start);
    let t0 = Instant::now();
    let (mut rc, mut why, mut reasons) = (0, String::new(), BTreeMap::new());
    if !work.left.is_empty() {
        (rc, why, reasons) = drive_part(registry, o, &config, &work.left, &run, &mut account)
            .unwrap_or_else(|e| (4, format!("the drive: {e:#}"), BTreeMap::new()));
    }
    let open: BTreeMap<String, String> = work
        .left
        .iter()
        .filter(|u| !has_pack(&o.store, u))
        .map(|u| (name(u), reasons.get(&name(u)).cloned().unwrap_or_else(|| "not started, or not ended".to_owned())))
        .collect();
    if rc == 0 && !open.is_empty() {
        rc = 5;
    }
    let end = json!({"job": o.job, "rc": rc, "why": why, "units": work.units.len(), "computed": work.left.len() - open.len(),
        "open": open, "seconds": t0.elapsed().as_secs_f64()});
    account.say("end", end.clone());
    // the last line is the one that is looked for
    for _ in 0..30 {
        if account.waiting.is_empty() {
            break;
        }
        std::thread::sleep(LOOK);
        account.write();
    }
    Ok((rc, end))
}

/// The drive of the units `left`: its code, why it ended early, and the last reason of every unit that failed.
fn drive_part(registry: &Registry, o: &ShareOptions, config: &RunConfig, left: &[(String, usize)], run: &Path, account: &mut Account) -> Result<(i32, String, BTreeMap<String, String>)> {
    std::fs::create_dir(run).wrap_err_with(|| format!("{}", run.display()))?;
    let part: String = left.iter().map(|(c, k)| unit_id(c, Kind::Main, *k) + "\n").collect();
    write_atomic(&run.join("part.txt"), part.as_bytes())?;
    write_atomic(&run.join("config.toml"), toml::to_string(config)?.as_bytes())?;
    std::os::unix::fs::symlink(o.store.join("packs"), run.join("packs"))?;
    let backend = registry.create(&config.backend, run)?;
    let [phase] = &backend.phases()?[..] else { return Err(eyre!("a share is of a run with one phase")) };
    let layout = Layout::new(run);
    let mut watch = Watch {
        layout: &layout,
        phase: phase.id.clone(),
        records: 0,
        events: 0,
        done: Vec::new(),
        n_done: 0,
        n_failed: 0,
        why: BTreeMap::new(),
    };
    let options = DriveOptions { run_dir: run.to_path_buf(), node: 0, workers: None, worker_cmd: o.worker_cmd.clone() };
    let ended = AtomicBool::new(false);
    // the drive stays on this thread: its workers end with the thread that started them
    let end = std::thread::scope(|s| {
        let watching = s.spawn(|| {
            let (mut said, mut looked) = (Instant::now(), Instant::now());
            loop {
                let last = ended.load(Ordering::Acquire);
                if last || looked.elapsed() >= LOOK {
                    if let Err(e) = watch.look(account, last) {
                        eprintln!("share: the account cannot follow the drive: {e:#}");
                    }
                    looked = Instant::now();
                }
                if last {
                    return;
                }
                if said.elapsed() >= ALIVE {
                    let (done, failed) = (watch.n_done, watch.n_failed);
                    account.say("alive", json!({"done": done, "failed_tries": failed, "in_work": watch.in_work(), "left": left.len().saturating_sub(done)}));
                    said = Instant::now();
                }
                std::thread::sleep(Duration::from_millis(200));
            }
        });
        let end = drive(registry, &options);
        ended.store(true, Ordering::Release);
        watching.join().map_err(|_| eyre!("the thread of the account died"))?;
        end
    })?;
    let mut reasons = std::mem::take(&mut watch.why);
    let (rc, why) = match end {
        DriveEnd::Complete => (0, String::new()),
        DriveEnd::Unfinished { units } => {
            reasons.extend(units.into_iter().map(|u| (u.unit, u.reason)));
            (0, String::new())
        }
        DriveEnd::Paused { reason, .. } if reason.starts_with(crate::driver::LAST_START) => (0, reason),
        DriveEnd::Paused { reason, .. } => (6, reason),
        DriveEnd::Stopped { strata, .. } => (4, format!("stop rule: {strata:?}")),
        DriveEnd::Failed { reason, .. } => (4, reason),
    };
    Ok((rc, why, reasons))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_list_is_read_strictly_and_gives_the_units_of_its_tasks() {
        let list = "# task\tunit\n0\tB_B#0\n0\tB_B#2\n1\tB_gh_B#0\n2\tB_B#1\n";
        let of = |t| units_of(list, t).map(|v| v.into_iter().map(|(c, k)| format!("{c}#{k}")).collect::<Vec<_>>());
        assert_eq!(of((0, 0)).unwrap(), ["B_B#0", "B_B#2"]);
        assert_eq!(of((1, 2)).unwrap(), ["B_gh_B#0", "B_B#1"]);
        assert!(of((3, 9)).unwrap_err().to_string().contains("no unit"));
        for bad in ["0\tB_B#0\n1\tB_B#0\n", "0\tB_B#00\n", "0 B_B#0\n", "x\tB_B#0\n", "0\tB_B#control0\n", "\n", "0\tB_B\n"] {
            assert!(units_of(bad, (0, 9)).unwrap_err().to_string().contains("[List]"), "{bad:?}");
        }
    }

    #[test]
    fn an_account_cut_off_in_a_line_goes_on_in_the_next_one() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("j.jsonl");
        std::fs::write(&path, "{\"event\":\"start\"}\n{\"event\":\"al").unwrap();
        // the storage does not answer at first
        let mut a = Account::new(dir.path().to_path_buf());
        a.say("start", json!({"n": 1}));
        assert!(!a.waiting.is_empty() && a.unsure);
        a.path.clone_from(&path);
        a.say("alive", json!({"n": 2}));
        a.say("end", json!({"n": 3}));
        let text = std::fs::read_to_string(&path).unwrap();
        let read: Vec<Option<Value>> = text.lines().map(|l| serde_json::from_str(l).ok()).collect();
        assert_eq!(read.iter().map(Option::is_some).collect::<Vec<_>>(), [true, false, true, true, true]);
        assert_eq!(read[2..].iter().map(|v| v.as_ref().unwrap()["n"].as_u64().unwrap()).collect::<Vec<_>>(), [1, 2, 3]);
    }

    #[test]
    fn a_kit_is_its_sealed_files() {
        let dir = tempfile::tempdir().unwrap();
        let (a, b) = (dir.path().join("a"), dir.path().join("in"));
        std::fs::write(&a, "1").unwrap();
        std::fs::create_dir(&b).unwrap();
        std::fs::write(b.join("b"), "2").unwrap();
        let seal = |text: String| {
            std::fs::write(dir.path().join(SEALED_FILE), &text).unwrap();
            sha256_hex(text.as_bytes())
        };
        let good = format!("{}  a\n{}  in/b\n", sha256_hex(b"1"), sha256_hex(b"2"));
        let sha = seal(good.clone());
        assert_eq!(sealed_files(dir.path(), &sha).unwrap().len(), 2);
        assert!(sealed_files(dir.path(), &"0".repeat(64)).unwrap_err().to_string().contains("the call says"));
        std::fs::write(&a, "3").unwrap();
        assert!(sealed_files(dir.path(), &sha).unwrap_err().to_string().contains("[NotTheKit] a: sha256"));
        std::fs::write(&a, "1").unwrap();
        for bad in [good.repeat(2), good.replace("  a", "  ../a"), good.replace("  a", " *a"), format!("{good}{}  c\n", sha256_hex(b"3"))] {
            let sha = seal(bad);
            assert!(sealed_files(dir.path(), &sha).is_err());
        }
    }
}
