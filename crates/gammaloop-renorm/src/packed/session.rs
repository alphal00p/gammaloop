//! The engine session of a unit: many graphs in few processes, each graph a sealed run of its own.
//!
//! A direct run of the engine is sealed by the last line of its journal or it is void, and it is never resumed. So each
//! graph gets its own run (its own folder `runs/<place>.<attempt>/`), and one process makes the runs of up to
//! `graphs_per_process` graphs one after the other. When a process ends early (wall limit, memory guard, crash) the
//! next one starts at the first graph without a seal: a sealed graph is never computed again, whoever died.
//! An engine also ends its process behind a graph without a value (refused or failed), whose run is sealed as that: the
//! graphs behind it go on in the next process, and nothing is counted against them. The number of processes has no limit
//! of its own; each of these seals at least one graph.
//!
//! The rules that decide on a graph without a seal are one pure function, [`next_step`], on the graph's history of cuts:
//! - `timed_out`: a graph can be much slower behind others in a process than alone, so a time-out there is no verdict.
//!   It runs again in pass 2: alone in its process, at its own limit ([`Limits::alone_s`]), after every other graph has
//!   gone on in new processes. Open is a graph cut there, or cut as the first of a process if its own limit is no higher;
//! - `memory`: open if it was the first graph of its process; else once more as the first of a new one (what earlier
//!   graphs left in memory is gone);
//! - `crashed`: open after [`CRASHES`] crashes as the first graph of a process;
//! - `not_started` (the engine never began its run): open after [`CRASHES`] tries as the first, and only if another
//!   graph of the unit began. If no graph begins, the session fails: that is the host or the engine, not a graph;
//! - `interrupted` (the worker or the driver died while it ran): open as `crashed` after [`INTERRUPTIONS`].
//!
//! `session.jsonl` keeps the whole history: every process with its graphs in order, every seal with its process and its
//! place in it, every cut with its reason. It is what a later worker resumes from, and it goes into the pack.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

use eyre::{Result, WrapErr, eyre};
use serde::{Deserialize, Serialize};

use super::container::GraphState;
use super::second_value::end_fault;
use crate::fsutil::{append_line, read_checked_lines, sha256_hex, utc_stamp, write_atomic};

/// Crashes, and failed starts, as the first graph of a process after which a graph is open.
pub const CRASHES: usize = 2;
/// Deaths of the worker or the driver while a graph ran after which the graph is open.
pub const INTERRUPTIONS: usize = 3;
/// Different graphs in a row that no process begins after which the session fails.
pub const DEAD_STARTS: usize = 3;
/// How often the session looks at its process.
const POLL: Duration = Duration::from_millis(100);
/// The bytes of an engine log kept for a graph without a record: the first and the last ones.
const LOG_HEAD: u64 = 4 << 20;
const LOG_TAIL: u64 = 12 << 20;

/// The limits of a session (operations: no part of any identity).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Limits {
    /// Seconds per graph in pass 1.
    pub wall_s: f64,
    /// Seconds for a graph alone in its process (pass 2); below `wall_s`, `wall_s` holds there too.
    pub second_wall_s: f64,
    /// Resident memory at which the engine is killed, MB.
    pub rss_guard_mb: f64,
}

impl Limits {
    /// The limit of a graph alone in its process, s.
    pub fn alone_s(&self) -> f64 {
        self.second_wall_s.max(self.wall_s)
    }

    fn of_pass(&self, pass: u32) -> f64 {
        if pass == 2 { self.alone_s() } else { self.wall_s }
    }

    /// Whether a graph alone gets more than one in a chunk.
    fn raised(&self) -> bool {
        self.alone_s() > self.wall_s
    }
}

/// One run the engine is asked for.
#[derive(Debug, Clone, PartialEq)]
pub struct Run {
    /// The graph's place in the unit.
    pub graph: usize,
    pub id: String,
    pub dot: PathBuf,
    /// The run's own folder (it exists and is empty).
    pub dir: PathBuf,
    pub attempt: u32,
    /// The wall limit the engine is given, s.
    pub wall_s: f64,
}

impl Run {
    pub fn records(&self) -> PathBuf {
        self.dir.join("records.jsonl")
    }

    pub fn journal(&self) -> PathBuf {
        self.dir.join("records.jsonl.journal")
    }
}

/// One process: its runs in order and the folder it may write into.
#[derive(Debug)]
pub struct Job<'a> {
    pub runs: &'a [Run],
    pub dir: &'a Path,
}

/// What a run folder holds.
#[derive(Debug, Clone, PartialEq)]
pub enum Seal {
    /// No journal: the engine has not begun the run.
    NotBegun,
    /// Begun and not sealed; `timed_out` if the engine's own watchdog ended it.
    Open { timed_out: bool },
    /// Sealed by the engine and verified: `Ok`, `Refused` or `Failed`, with the reason of the latter two.
    Sealed { state: GraphState, detail: String, seconds: f64 },
}

/// The engine as a session sees it.
pub trait Engine {
    /// The command of one process that makes `job.runs` in order (files it needs are written into `job.dir`).
    fn command(&self, job: &Job) -> Result<Command>;
    /// The state of a run's folder, by the engine's own completion check.
    fn seal(&self, run: &Run) -> Result<Seal>;
    /// Called for every seal as soon as it is seen, `fresh`, and again for a seal found when the session is resumed (not
    /// `fresh`). An error ends the session (a wrong setting).
    fn sealed(&mut self, run: &Run, state: GraphState, fresh: bool) -> Result<()>;
    /// What speaks against a sealed run with a value in the engine's own account of it ([`super::second_value::journal_fault`]).
    fn doubt(&self, run: &Run) -> Result<Option<String>>;
}

/// A line of `session.jsonl`.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(tag = "event", rename_all = "snake_case")]
pub enum Event {
    /// A worker opened the session (more than once: it was resumed).
    Open { utc: String, host: String, pid: u32, wall_s: f64, second_wall_s: f64, rss_guard_mb: f64, graphs_per_process: usize },
    /// Process `process` started on `host` with these graphs in this order.
    Process { utc: String, host: String, process: u32, pass: u32, graphs: Vec<String> },
    /// Graph `graph` sealed, at place `place` (from 0) of its process.
    Sealed { graph: String, process: u32, place: usize, pass: u32, attempt: u32, seconds: f64, peak_rss_mb: f64, state: GraphState },
    /// Graph `graph` ended without a seal.
    Cut { graph: String, process: u32, place: usize, pass: u32, attempt: u32, why: Why, detail: String, seconds: f64, peak_rss_mb: f64 },
    /// The process ended, and its log was read to the end. `warnings`: the kinds of the warnings in it ([`warning_kinds`]),
    /// with their numbers. A line that leaves one of these out tells of no end.
    End {
        utc: String,
        process: u32,
        #[serde(deserialize_with = "Option::deserialize")]
        rc: Option<i32>,
        #[serde(deserialize_with = "Option::deserialize")]
        signal: Option<i32>,
        #[serde(deserialize_with = "Option::deserialize")]
        killed_for: Option<String>,
        cpu_s: f64,
        wall_s: f64,
        peak_rss_mb: f64,
        warnings: BTreeMap<String, usize>,
    },
}

/// Why a run has no seal.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum Why {
    TimedOut,
    Memory,
    Crashed,
    NotStarted,
    Interrupted,
}

/// A cut in a graph's history.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Cut {
    pub why: Why,
    pub pass: u32,
    /// The graph was the first of its process.
    pub first: bool,
}

/// What to do with a graph without a seal.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Step {
    Run {
        pass: u32,
        /// It must be the first graph of its process.
        first: bool,
    },
    Open(GraphState),
}

/// THE rule for a graph without a seal, from its history (module documentation). `raised`: a graph alone in its process
/// has a higher limit than one in a chunk.
pub fn next_step(cuts: &[Cut], raised: bool) -> Step {
    let count = |why: Why| cuts.iter().filter(|c| c.why == why && (c.first || why == Why::Interrupted)).count();
    let mut timed_out = cuts.iter().filter(|c| c.why == Why::TimedOut).peekable();
    let pass = if timed_out.peek().is_some() { 2 } else { 1 };
    // the first graph of a process ran as if alone
    if timed_out.any(|c| c.pass == 2 || (c.first && !raised)) {
        return Step::Open(GraphState::TimedOut);
    }
    if count(Why::Memory) > 0 {
        return Step::Open(GraphState::Memory);
    }
    if count(Why::Crashed) >= CRASHES || count(Why::Interrupted) >= INTERRUPTIONS {
        return Step::Open(GraphState::Crashed);
    }
    if count(Why::NotStarted) >= CRASHES {
        return Step::Open(GraphState::NotStarted);
    }
    // a graph cut for a reason that earlier graphs of the process may have caused runs first in the next one
    let first = cuts.last().is_some_and(|c| c.why != Why::TimedOut);
    Step::Run { pass, first }
}

/// A graph's end.
#[derive(Debug, Clone, PartialEq)]
pub struct Outcome {
    pub state: GraphState,
    pub detail: String,
    pub attempts: u32,
    pub pass: u32,
    /// The process that sealed or last cut it, and its place there.
    pub process: u32,
    pub place: usize,
    pub seconds: f64,
    pub peak_rss_mb: f64,
    /// The folder of its sealed run.
    pub run: Option<PathBuf>,
}

/// The resources of a session's processes.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct Used {
    pub processes: u32,
    pub cpu_s: f64,
    pub wall_s: f64,
    pub peak_rss_mb: f64,
}

/// A finished session: one outcome per graph in the unit's order, and what it used over all its workers.
#[derive(Debug, Clone, PartialEq)]
pub struct Ended {
    pub outcomes: Vec<Outcome>,
    pub used: Used,
}

/// A graph as it lies in the scratch for the engine.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Staged {
    pub id: String,
    pub dot: PathBuf,
    /// sha256 of the sealed DOT file, of which `dot` is a copy.
    pub sha256: String,
}

impl Staged {
    /// Refuses a copy that is not the sealed file any more: what was computed with it belongs to no graph of the unit.
    pub fn check(&self) -> Result<()> {
        let bytes = std::fs::read(&self.dot).wrap_err_with(|| format!("host: {}", self.dot.display()))?;
        if sha256_hex(&bytes) != self.sha256 {
            return Err(eyre!("host: [StagedDot] {} is not the sealed DOT file", self.dot.display()));
        }
        Ok(())
    }
}

/// The file in the folder of a run without a seal that says how it ended, written before the folder goes to `void/`: a
/// worker that dies between the two leaves the reason, and the graph has its attempt.
const CUT_FILE: &str = "cut.json";

/// A session in its scratch folder (`runs/`, `void/`, `proc/`, `session.jsonl`).
pub struct Session<'a> {
    pub dir: PathBuf,
    /// The graphs in the unit's order.
    pub graphs: &'a [Staged],
    pub limits: Limits,
    pub graphs_per_process: usize,
    /// A value counts only from a run without a doubt ([`super::second_value::Told::doubt`]), as that of a control graph
    /// must: a sealed run whose process ended in another way than by itself with 0, or whose journal says anything else than
    /// one first attempt, is cut as [`Why::Crashed`]; one whose worker died before it had read the log as
    /// [`Why::Interrupted`]. The graph then runs again by the rule for its cuts. Only with a process per graph.
    pub clean: bool,
    /// Asked while a process runs: `Some(seconds)` once the drive wants its workers to end, with what the graph in
    /// flight still gets. The session then ends with a host error; the run it cut is as if never begun.
    pub drain: &'a dyn Fn() -> Option<f64>,
}

/// The state a session keeps in memory, rebuilt from `session.jsonl` and the run folders.
struct Live {
    done: BTreeMap<usize, Outcome>,
    cuts: Vec<Vec<Cut>>,
    /// The last cut of each graph, for its outcome.
    last: Vec<Option<Outcome>>,
    attempts: Vec<u32>,
    process: u32,
    used: Used,
    /// A graph whose run the engine began, in any process.
    began: bool,
}

/// One sample of a process: its resident memory in MB and the largest it had so far; `None` when it is gone. A process that
/// ends before the first sample has none: its memory stands as 0, which no engine process has.
fn rss_mb(pid: u32) -> Option<(f64, f64)> {
    let status = PathBuf::from(format!("/proc/{pid}/status"));
    let mb = |field: &str| crate::worker::proc_status_kb(&status, field).map(|kb| kb / 1024.0);
    let now = mb("VmRSS:")?;
    Some((now, mb("VmHWM:").unwrap_or(now).max(now)))
}

/// An engine process that does not outlive its session: whatever ends the session, it is killed and reaped.
struct Kept(std::process::Child);

impl Drop for Kept {
    fn drop(&mut self) {
        // nothing is sent to a child that was reaped
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}

fn file_len(path: &Path) -> u64 {
    std::fs::metadata(path).map_or(0, |m| m.len())
}

impl Session<'_> {
    fn log(&self, event: &Event) -> Result<()> {
        append_line(&self.dir.join("session.jsonl"), &serde_json::to_string(event)?)
    }

    fn run_dir(&self, graph: usize, attempt: u32) -> PathBuf {
        self.dir.join("runs").join(format!("{graph:03}.{attempt}"))
    }

    /// The events of `session.jsonl` as written so far.
    pub fn events(&self) -> Result<Vec<Event>> {
        let path = self.dir.join("session.jsonl");
        if !path.exists() {
            return Ok(Vec::new());
        }
        let (lines, _) = read_checked_lines(&path)?;
        lines.iter().map(|l| serde_json::from_str(l).wrap_err("session.jsonl")).collect()
    }

    /// The number of lines in `session.jsonl` whose checksum is not theirs: what stood in them nobody knows.
    pub fn rejected_lines(&self) -> Result<usize> {
        Ok(read_checked_lines(&self.dir.join("session.jsonl"))?.1)
    }

    /// Runs the session to its end: every graph sealed or open. `Err`: no verdict on any graph (the host's error, an
    /// engine that begins no graph, a wrong setting); what is sealed stays for the next call.
    pub fn run(&self, engine: &mut dyn Engine) -> Result<Ended> {
        for d in ["runs", "void", "proc"] {
            std::fs::create_dir_all(self.dir.join(d))?;
        }
        let mut live = self.resume(engine)?;
        self.log(&Event::Open {
            utc: utc_stamp(),
            host: crate::fsutil::node_name(),
            pid: std::process::id(),
            wall_s: self.limits.wall_s,
            second_wall_s: self.limits.second_wall_s,
            rss_guard_mb: self.limits.rss_guard_mb,
            graphs_per_process: self.graphs_per_process,
        })?;
        let mut dead: BTreeSet<usize> = BTreeSet::new();
        loop {
            let Some((pass, list)) = self.next_process(&live) else { break };
            if (self.drain)().is_some() {
                return Err(eyre!("host: drained before process {}", live.process + 1));
            }
            let begun = self.process(engine, &mut live, pass, &list)?;
            if begun {
                dead.clear();
            } else {
                dead.insert(list[0]);
                if dead.len() >= DEAD_STARTS {
                    return Err(eyre!("host: no process begins a graph; the last: {}", self.last_detail(&live, list[0])));
                }
            }
        }
        if !live.began && !self.graphs.is_empty() {
            return Err(eyre!("host: no process began a graph of the unit; the first: {}", self.last_detail(&live, 0)));
        }
        let mut outcomes = Vec::with_capacity(self.graphs.len());
        for (i, Staged { id, .. }) in self.graphs.iter().enumerate() {
            let o = match live.done.remove(&i) {
                Some(o) => o,
                None => {
                    let Step::Open(state) = next_step(&live.cuts[i], self.limits.raised()) else {
                        return Err(eyre!("graph {id} was left without an outcome"));
                    };
                    let mut o = live.last[i].take().ok_or_else(|| eyre!("graph {id} has no history"))?;
                    o.state = state;
                    o
                }
            };
            outcomes.push(o);
        }
        Ok(Ended { outcomes, used: live.used })
    }

    fn last_detail(&self, live: &Live, i: usize) -> String {
        live.last[i].as_ref().map_or_else(|| "unknown".to_owned(), |o| o.detail.clone())
    }

    /// The next process: its pass and its graphs. A graph that must run first opens a process; the others follow in the
    /// unit's order; pass 2, one graph per process, starts when pass 1 has nothing left.
    fn next_process(&self, live: &Live) -> Option<(u32, Vec<usize>)> {
        for (pass, most) in [(1, self.graphs_per_process.max(1)), (2, 1)] {
            let (mut first, mut rest) = (Vec::new(), Vec::new());
            for i in (0..self.graphs.len()).filter(|i| !live.done.contains_key(i)) {
                if let Step::Run { pass: p, first: f } = next_step(&live.cuts[i], self.limits.raised())
                    && p == pass
                {
                    if f { first.push(i) } else { rest.push(i) }
                }
            }
            let list: Vec<usize> = first.into_iter().take(1).chain(rest).take(most).collect();
            if !list.is_empty() {
                return Some((pass, list));
            }
        }
        None
    }

    /// Rebuilds the state: the cuts from the events, the seals from the run folders themselves (each checked again).
    /// A run folder without a seal and without a cut belongs to a process that died with its worker: interrupted if
    /// the engine had begun it, else as if never tried.
    fn resume(&self, engine: &mut dyn Engine) -> Result<Live> {
        let n = self.graphs.len();
        let place: BTreeMap<&str, usize> = self.graphs.iter().enumerate().map(|(i, g)| (g.id.as_str(), i)).collect();
        let at = |id: &str| place.get(id).copied().ok_or_else(|| eyre!("session.jsonl: {id} is not a graph of the unit"));
        let mut live = Live {
            done: BTreeMap::new(),
            cuts: vec![Vec::new(); n],
            last: vec![None; n],
            attempts: vec![0; n],
            process: 0,
            used: Used::default(),
            began: false,
        };
        let mut sealed: BTreeMap<(usize, u32), (u32, usize, u32, f64, f64)> = BTreeMap::new();
        let mut started: BTreeMap<u32, (u32, Vec<String>)> = BTreeMap::new();
        let mut ended: BTreeMap<u32, Option<String>> = BTreeMap::new();
        let mut events = self.events()?;
        // a run whose worker died before its cut was in the log: the reason lies in its folder
        let logged: BTreeSet<(String, u32)> =
            events.iter().filter_map(|e| if let Event::Cut { graph, attempt, .. } = e { Some((graph.clone(), *attempt)) } else { None }).collect();
        let mut late: Vec<PathBuf> = Vec::new();
        for kind in ["void", "runs"] {
            for e in std::fs::read_dir(self.dir.join(kind))? {
                late.push(e?.path());
            }
        }
        late.sort();
        for dir in late {
            let text = match std::fs::read(dir.join(CUT_FILE)) {
                Ok(t) => t,
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => continue,
                Err(e) => return Err(e).wrap_err_with(|| dir.display().to_string()),
            };
            // written whole or not at all
            let e: Event = serde_json::from_slice(&text).wrap_err_with(|| format!("{}/{CUT_FILE}", dir.display()))?;
            let Event::Cut { graph, attempt, .. } = &e else { return Err(eyre!("{}/{CUT_FILE} is no cut", dir.display())) };
            if !logged.contains(&(graph.clone(), *attempt)) {
                let void = self.dir.join("void").join(dir.file_name().expect("a run folder"));
                if dir != void {
                    std::fs::rename(&dir, &void)?;
                }
                self.log(&e)?;
                events.push(e);
            }
        }
        for e in events {
            match e {
                Event::Open { .. } => {}
                Event::Process { process, pass, graphs, .. } => {
                    live.process = live.process.max(process);
                    live.used.processes += 1;
                    started.insert(process, (pass, graphs));
                }
                Event::Sealed { graph, process, place, pass, attempt, seconds, peak_rss_mb, .. } => {
                    sealed.insert((at(&graph)?, attempt), (process, place, pass, seconds, peak_rss_mb));
                }
                Event::Cut { graph, process, place, pass, attempt, why, detail, seconds, peak_rss_mb } => {
                    let i = at(&graph)?;
                    live.cuts[i].push(Cut { why, pass, first: place == 0 });
                    live.began |= why != Why::NotStarted;
                    live.last[i] = Some(Outcome {
                        state: GraphState::Crashed,
                        detail,
                        attempts: attempt,
                        pass,
                        process,
                        place,
                        seconds,
                        peak_rss_mb,
                        run: None,
                    });
                }
                Event::End { process, rc, signal, killed_for, cpu_s, wall_s, peak_rss_mb, .. } => {
                    ended.insert(process, end_fault(rc, signal, killed_for.as_deref()));
                    live.used.cpu_s += cpu_s;
                    live.used.wall_s += wall_s;
                    live.used.peak_rss_mb = live.used.peak_rss_mb.max(peak_rss_mb);
                }
            }
        }
        let mut dirs: Vec<(usize, u32, PathBuf)> = Vec::new();
        for kind in ["runs", "void"] {
            for e in std::fs::read_dir(self.dir.join(kind))? {
                let path = e?.path();
                let name = path.file_name().and_then(|n| n.to_str()).unwrap_or_default().to_owned();
                let (g, a) = name
                    .split_once('.')
                    .and_then(|(g, a)| Some((g.parse::<usize>().ok()?, a.parse::<u32>().ok()?)))
                    .filter(|(g, _)| *g < n)
                    .ok_or_else(|| eyre!("a foreign folder {} in the session", path.display()))?;
                live.attempts[g] = live.attempts[g].max(a);
                if kind == "runs" {
                    dirs.push((g, a, path));
                }
            }
        }
        dirs.sort();
        for (g, a, dir) in dirs {
            let run = Run { graph: g, id: self.graphs[g].id.clone(), dot: self.graphs[g].dot.clone(), dir, attempt: a, wall_s: 0.0 };
            match engine.seal(&run)? {
                Seal::Sealed { state, detail, seconds } => {
                    let known = sealed.get(&(g, a)).copied();
                    // sealed after the last look of the worker that died: its process is the last one that had it
                    let (process, place, pass, _, peak) = known.unwrap_or_else(|| {
                        started
                            .iter()
                            .rev()
                            .find_map(|(p, (pass, ids))| ids.iter().position(|x| *x == run.id).map(|k| (*p, k, *pass, seconds, 0.0)))
                            .unwrap_or((0, 0, 1, seconds, 0.0))
                    });
                    live.began = true;
                    engine.sealed(&run, state, false)?;
                    let doubt = match ended.get(&process) {
                        _ if !self.clean => None,
                        None => Some((Why::Interrupted, "the worker ended before it had read the log of the run".to_owned())),
                        Some(end) => self.doubt(engine, &run, state, end.clone())?.map(|why| (Why::Crashed, why)),
                    };
                    if let Some((why, detail)) = doubt {
                        self.cut(&mut live, &run, Cut { why, pass, first: place == 0 }, process, place, detail, seconds, peak, None)?;
                        continue;
                    }
                    let o = Outcome { state, detail, attempts: a, pass, process, place, seconds, peak_rss_mb: peak, run: Some(run.dir.clone()) };
                    if known.is_none() {
                        self.log_sealed(&run.id, &o)?;
                    }
                    if live.done.insert(g, o).is_some() {
                        return Err(eyre!("graph {} has two sealed runs", run.id));
                    }
                }
                Seal::NotBegun => {
                    std::fs::remove_dir_all(&run.dir)?;
                    // the last attempt of the graph; an earlier one stays counted
                    if live.attempts[g] == a {
                        live.attempts[g] = a.saturating_sub(1);
                    }
                }
                Seal::Open { .. } => {
                    let (process, place, pass) = started
                        .iter()
                        .rev()
                        .find_map(|(p, (pass, ids))| ids.iter().position(|x| *x == run.id).map(|k| (*p, k, *pass)))
                        .unwrap_or((0, 0, 1));
                    live.began = true;
                    self.cut(&mut live, &run, Cut { why: Why::Interrupted, pass, first: place == 0 }, process, place, "the worker ended while the graph ran".into(), 0.0, 0.0, None)?;
                }
            }
        }
        Ok(live)
    }

    /// What speaks against a sealed run where only one without a doubt counts. `end`: what is wrong with that of its process.
    fn doubt(&self, engine: &dyn Engine, run: &Run, state: GraphState, end: Option<String>) -> Result<Option<String>> {
        if !self.clean || state != GraphState::Ok {
            return Ok(None);
        }
        Ok(end.or(engine.doubt(run)?))
    }

    fn log_sealed(&self, id: &str, o: &Outcome) -> Result<()> {
        self.log(&Event::Sealed {
            graph: id.to_owned(),
            process: o.process,
            place: o.place,
            pass: o.pass,
            attempt: o.attempts,
            seconds: o.seconds,
            peak_rss_mb: o.peak_rss_mb,
            state: o.state,
        })
    }

    /// Records a run without a seal: its folder goes to `void/` with the engine's log of the run, then the event.
    #[allow(clippy::too_many_arguments)]
    fn cut(
        &self,
        live: &mut Live,
        run: &Run,
        cut: Cut,
        process: u32,
        place: usize,
        detail: String,
        seconds: f64,
        peak_rss_mb: f64,
        log: Option<(&Path, u64)>,
    ) -> Result<()> {
        if let Some((path, from)) = log {
            std::fs::write(run.dir.join("engine.log"), log_part(path, from)?)?;
        }
        let event = Event::Cut {
            graph: run.id.clone(),
            process,
            place,
            pass: cut.pass,
            attempt: run.attempt,
            why: cut.why,
            detail: detail.clone(),
            seconds,
            peak_rss_mb,
        };
        write_atomic(&run.dir.join(CUT_FILE), serde_json::to_string(&event)?.as_bytes())?;
        let void = self.dir.join("void").join(run.dir.file_name().expect("a run folder"));
        std::fs::rename(&run.dir, &void).wrap_err_with(|| format!("moving {} aside", run.dir.display()))?;
        self.log(&event)?;
        live.cuts[run.graph].push(cut);
        live.last[run.graph] = Some(Outcome {
            state: GraphState::Crashed,
            detail,
            attempts: run.attempt,
            pass: cut.pass,
            process,
            place,
            seconds,
            peak_rss_mb,
            run: None,
        });
        Ok(())
    }

    /// One process over `list`. Returns whether it began a graph.
    fn process(&self, engine: &mut dyn Engine, live: &mut Live, pass: u32, list: &[usize]) -> Result<bool> {
        live.process += 1;
        let process = live.process;
        let dir = self.dir.join("proc").join(format!("{process:03}"));
        std::fs::create_dir_all(&dir)?;
        let mut runs = Vec::with_capacity(list.len());
        for &g in list {
            self.graphs[g].check()?;
            live.attempts[g] += 1;
            let run = Run {
                graph: g,
                id: self.graphs[g].id.clone(),
                dot: self.graphs[g].dot.clone(),
                dir: self.run_dir(g, live.attempts[g]),
                attempt: live.attempts[g],
                wall_s: self.limits.of_pass(pass),
            };
            std::fs::create_dir(&run.dir).wrap_err_with(|| format!("the run folder {}", run.dir.display()))?;
            runs.push(run);
        }
        let graphs = runs.iter().map(|r| r.id.clone()).collect();
        self.log(&Event::Process { utc: utc_stamp(), host: crate::fsutil::node_name(), process, pass, graphs })?;
        live.used.processes += 1;
        let log_path = dir.join("engine.log");
        let log = std::fs::File::create(&log_path)?;
        let mut cmd = engine.command(&Job { runs: &runs, dir: &dir })?;
        cmd.stdin(Stdio::null()).stdout(log.try_clone()?).stderr(log);
        die_with_parent(&mut cmd);
        let (t0, cpu_before) = (Instant::now(), children_cpu_s());
        let mut child = Kept(cmd.spawn().wrap_err("host: starting the engine")?);
        let pid = child.0.id();
        // the run in flight, since when, where its log starts, its largest memory
        let (mut at, mut since, mut log_from, mut peak) = (0usize, Instant::now(), 0u64, 0.0f64);
        let mut peak_all = 0.0f64;
        // the run in flight when the process was killed, and why
        let mut killed: Option<(usize, Why, String)> = None;
        let mut error = None;
        let (mut drain, mut sealed_at_drain, mut drained): (Option<Instant>, usize, bool) = (None, 0, false);
        let mut looked = Instant::now();
        let status = loop {
            let status = child.0.try_wait()?;
            if let Some((mb, most)) = rss_mb(pid) {
                peak_all = peak_all.max(most);
                // the largest of the process is that of the graph only where it has one graph
                peak = peak.max(if runs.len() == 1 { most } else { mb });
                if mb > self.limits.rss_guard_mb && killed.is_none() {
                    killed = Some((at, Why::Memory, format!("{mb:.0} MB, above the guard of {:.0} MB", self.limits.rss_guard_mb)));
                    let _ = child.0.kill();
                }
            }
            // the seals made since the last look, in order
            while at < runs.len() && error.is_none() {
                let Seal::Sealed { state, detail, seconds } = engine.seal(&runs[at])? else { break };
                // the engine read the copy between the two looks at it
                self.graphs[runs[at].graph].check()?;
                let o = Outcome {
                    state,
                    detail,
                    attempts: runs[at].attempt,
                    pass,
                    process,
                    place: at,
                    seconds,
                    peak_rss_mb: peak,
                    run: Some(runs[at].dir.clone()),
                };
                self.log_sealed(&runs[at].id, &o)?;
                live.done.insert(runs[at].graph, o);
                live.began = true;
                if let Err(e) = engine.sealed(&runs[at], state, true) {
                    error = Some(e);
                    let _ = child.0.kill();
                }
                at += 1;
                (since, log_from, peak) = (Instant::now(), file_len(&log_path), 0.0);
            }
            if let Some(s) = status {
                break s;
            }
            if drain.is_none() && looked.elapsed() > Duration::from_secs(1) {
                looked = Instant::now();
                if let Some(s) = (self.drain)() {
                    // never before now: a graph sealed after this instant ends the wait
                    drain = Some(Instant::now() + Duration::from_secs_f64(s));
                    sealed_at_drain = at;
                }
            }
            if at < runs.len() && killed.is_none() && drain.is_some_and(|end| at > sealed_at_drain || Instant::now() > end) {
                drained = true;
                let _ = child.0.kill();
            }
            if at < runs.len() && killed.is_none() && !drained {
                // the engine's own watchdog ends a graph at its limit; if it does not, the session does
                let limit = runs[at].wall_s + (0.5 * runs[at].wall_s).max(120.0);
                if since.elapsed().as_secs_f64() > limit {
                    killed = Some((at, Why::Crashed, format!("no end {limit:.0} s after its start (wall limit {} s)", runs[at].wall_s)));
                    let _ = child.0.kill();
                }
            }
            std::thread::sleep(POLL);
        };
        use std::os::unix::process::ExitStatusExt;
        // no other child of the worker ran beside it
        let cpu = children_cpu_s() - cpu_before;
        let killed_for = killed.as_ref().map(|k| k.2.clone()).or_else(|| {
            // the last graph may have been sealed before the kill arrived
            (drained && at < runs.len()).then(|| format!("drain: graph {} cut after {:.1} s, as if never begun", runs[at].id, since.elapsed().as_secs_f64()))
        });
        self.log(&Event::End {
            utc: utc_stamp(),
            process,
            rc: status.code(),
            signal: status.signal(),
            killed_for: killed_for.clone(),
            cpu_s: cpu,
            wall_s: t0.elapsed().as_secs_f64(),
            peak_rss_mb: peak_all,
            warnings: warning_kinds(std::io::BufReader::new(std::fs::File::open(&log_path)?))?,
        })?;
        live.used.cpu_s += cpu;
        live.used.wall_s += t0.elapsed().as_secs_f64();
        live.used.peak_rss_mb = live.used.peak_rss_mb.max(peak_all);
        if let Some(e) = error {
            return Err(e);
        }
        if drained && at < runs.len() {
            for run in &runs[at..] {
                std::fs::remove_dir_all(&run.dir)?;
                live.attempts[run.graph] -= 1;
            }
            return Err(eyre!("host: drained: {at} of {} graphs of process {process} sealed", runs.len()));
        }
        for (place, run) in runs[..at].iter().enumerate() {
            let state = live.done[&run.graph].state;
            if let Some(why) = self.doubt(engine, run, state, end_fault(status.code(), status.signal(), killed_for.as_deref()))? {
                let o = live.done.remove(&run.graph).expect("sealed above");
                let log = Some((log_path.as_path(), 0));
                // the kill of a drain is not the graph's fault
                let kind = if drained { Why::Interrupted } else { Why::Crashed };
                self.cut(live, run, Cut { why: kind, pass, first: place == 0 }, process, place, why, o.seconds, o.peak_rss_mb, log)?;
            }
        }
        let mut began = at > 0;
        // the run it was killed for was sealed before the kill arrived: the one behind it is not to blame
        let late = killed.as_ref().is_some_and(|k| k.0 < at);
        // nor is one behind a graph without a value, where the engine ends its process
        let without_value = at > 0 && live.done.get(&runs[at - 1].graph).is_some_and(|o| o.state != GraphState::Ok);
        if (late || without_value) && at < runs.len() && engine.seal(&runs[at])? == Seal::NotBegun {
            for run in &runs[at..] {
                std::fs::remove_dir_all(&run.dir)?;
                live.attempts[run.graph] -= 1;
            }
        } else if at < runs.len() {
            let run = &runs[at];
            let seal = engine.seal(run)?;
            began |= seal != Seal::NotBegun;
            live.began |= began;
            let ended = format!("the engine ended with {status}");
            let (why, detail) = match (&seal, killed) {
                (_, Some((_, _, text))) if late => (Why::Interrupted, format!("killed for graph {}, which ended before: {text}", runs[at - 1].id)),
                (_, Some((_, why, text))) => (why, text),
                (Seal::Open { timed_out: true }, None) => (Why::TimedOut, format!("cut at the wall limit of {} s", run.wall_s)),
                (Seal::NotBegun, None) => (Why::NotStarted, format!("{ended} before it began the graph: {}", last_line(&log_path))),
                _ => (Why::Crashed, format!("{ended}: {}", last_line(&log_path))),
            };
            let seconds = since.elapsed().as_secs_f64();
            self.cut(live, run, Cut { why, pass, first: at == 0 }, process, at, detail, seconds, peak, Some((&log_path, log_from)))?;
            // the runs behind it were never begun: their folders go, and their attempts are not counted
            for run in &runs[at + 1..] {
                if engine.seal(run)? != Seal::NotBegun {
                    return Err(eyre!("graph {} was begun before {} ended", run.id, runs[at].id));
                }
                std::fs::remove_dir_all(&run.dir)?;
                live.attempts[run.graph] -= 1;
            }
        }
        // logs of sealed graphs are not kept
        std::fs::remove_dir_all(&dir)?;
        Ok(began)
    }
}

/// The engine's log from byte `from`, its middle left out (and named) when it is longer than what is kept.
fn log_part(path: &Path, from: u64) -> Result<Vec<u8>> {
    use std::io::{Read, Seek, SeekFrom};
    let mut f = std::fs::File::open(path)?;
    let len = f.metadata()?.len().saturating_sub(from);
    let mut out = Vec::new();
    f.seek(SeekFrom::Start(from))?;
    if len <= LOG_HEAD + LOG_TAIL {
        f.read_to_end(&mut out)?;
        return Ok(out);
    }
    (&mut f).take(LOG_HEAD).read_to_end(&mut out)?;
    out.extend_from_slice(format!("\n[{} bytes left out]\n", len - LOG_HEAD - LOG_TAIL).as_bytes());
    f.seek(SeekFrom::End(-i64::try_from(LOG_TAIL)?))?;
    f.read_to_end(&mut out)?;
    Ok(out)
}

/// The kinds of the warnings and errors in an engine log, with their numbers. A line with `WARN` or `ERROR` anywhere in it is
/// one: the rule by which `g5job` keeps a line of the middle of a log. Its kind is its text from there on, at most 160
/// characters, a graph's 16 hex digits and every decimal digit written `#`: the same
/// warning on two graphs is one kind.
pub fn warning_kinds(mut log: impl std::io::BufRead) -> Result<BTreeMap<String, usize>> {
    let mut out: BTreeMap<String, usize> = BTreeMap::new();
    let mut raw = Vec::new();
    loop {
        raw.clear();
        if log.read_until(b'\n', &mut raw)? == 0 {
            return Ok(out);
        }
        let line = String::from_utf8_lossy(&raw);
        let Some(at) = ["WARN", "ERROR"].iter().filter_map(|w| line.find(w)).min() else { continue };
        let text: Vec<char> = line[at..].trim().chars().take(400).collect();
        let mut kind = String::new();
        let mut i = 0;
        while i < text.len() && kind.len() < 160 {
            let id = text[i..].iter().take_while(|c| matches!(c, '0'..='9' | 'a'..='f')).count();
            if id == 16 && i > 0 && text[i - 1] == '-' {
                kind.push('#');
                i += id;
                continue;
            }
            let c = text[i];
            i += 1;
            match c {
                '0'..='9' if kind.ends_with('#') => {}
                '0'..='9' => kind.push('#'),
                c if c.is_whitespace() => {
                    if !kind.ends_with(' ') {
                        kind.push(' ');
                    }
                }
                c => kind.push(c),
            }
        }
        *out.entry(kind).or_default() += 1;
    }
}

/// The last non-empty line of a log, at most 300 characters.
fn last_line(path: &Path) -> String {
    use std::io::{Read, Seek, SeekFrom};
    let tail = || -> Option<String> {
        let mut f = std::fs::File::open(path).ok()?;
        let len = f.metadata().ok()?.len();
        f.seek(SeekFrom::Start(len.saturating_sub(4096))).ok()?;
        let mut b = Vec::new();
        f.read_to_end(&mut b).ok()?;
        let text = String::from_utf8_lossy(&b).into_owned();
        Some(text.lines().rev().find(|l| !l.trim().is_empty())?.chars().take(300).collect())
    };
    tail().unwrap_or_else(|| "no log".to_owned())
}

/// User and system seconds of all children this process has reaped, whole processes and not samples of them.
fn children_cpu_s() -> f64 {
    // SAFETY: getrusage fills the zeroed struct it is given.
    let r = unsafe {
        let mut r: libc::rusage = std::mem::zeroed();
        libc::getrusage(libc::RUSAGE_CHILDREN, &mut r);
        r
    };
    let s = |t: libc::timeval| t.tv_sec as f64 + t.tv_usec as f64 / 1e6;
    s(r.ru_utime) + s(r.ru_stime)
}

/// The child is killed when its parent dies; a child whose parent died before that was arranged does not begin.
fn die_with_parent(cmd: &mut Command) {
    use std::os::unix::process::CommandExt;
    let parent = std::process::id();
    // SAFETY: prctl and getppid in the child before exec; async-signal-safe.
    unsafe {
        cmd.pre_exec(move || {
            if libc::prctl(libc::PR_SET_PDEATHSIG, libc::SIGKILL) != 0 {
                return Err(std::io::Error::last_os_error());
            }
            if libc::getppid() as u32 != parent {
                return Err(std::io::Error::from_raw_os_error(libc::ESRCH));
            }
            Ok(())
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cut(why: Why, pass: u32, first: bool) -> Cut {
        Cut { why, pass, first }
    }

    /// An engine that is one line of the shell for each run: `begun` in the run's folder says that it began, a records file
    /// that it is sealed.
    struct Shell(&'static str);

    impl Engine for Shell {
        fn command(&self, job: &Job) -> Result<Command> {
            let line = |r: &Run| self.0.replace("RUN", r.dir.to_str().unwrap()).replace("DOT", r.dot.to_str().unwrap());
            let mut c = Command::new("/bin/sh");
            c.arg("-c").arg(job.runs.iter().map(line).collect::<Vec<_>>().join("\n"));
            Ok(c)
        }
        fn seal(&self, run: &Run) -> Result<Seal> {
            Ok(if run.records().exists() {
                Seal::Sealed { state: GraphState::Ok, detail: String::new(), seconds: 0.1 }
            } else if run.dir.join("begun").exists() {
                Seal::Open { timed_out: false }
            } else {
                Seal::NotBegun
            })
        }
        fn sealed(&mut self, _run: &Run, _state: GraphState, _fresh: bool) -> Result<()> {
            Ok(())
        }
        fn doubt(&self, run: &Run) -> Result<Option<String>> {
            Ok(run.dir.join("doubtful").exists().then(|| "planted".to_owned()))
        }
    }

    fn staged(dir: &Path) -> Vec<Staged> {
        let dot = dir.join("g.dot");
        std::fs::write(&dot, "sealed").unwrap();
        vec![Staged { id: "g".into(), dot, sha256: sha256_hex(b"sealed") }]
    }

    fn session<'a>(dir: &Path, graphs: &'a [Staged], drain: &'a dyn Fn() -> Option<f64>) -> Session<'a> {
        let limits = Limits { wall_s: 20.0, second_wall_s: 0.0, rss_guard_mb: 1e4 };
        Session { dir: dir.join("session"), graphs, limits, graphs_per_process: 1, clean: false, drain }
    }

    #[test]
    fn nothing_is_taken_from_a_run_whose_copy_of_the_graph_changed() {
        let dir = tempfile::tempdir().unwrap();
        let graphs = staged(dir.path());
        let s = session(dir.path(), &graphs, &|| None);
        let done = s.run(&mut Shell("touch RUN/begun RUN/records.jsonl")).unwrap();
        assert_eq!((done.outcomes[0].state, done.outcomes[0].attempts), (GraphState::Ok, 1));
        // changed while the engine ran, then before it starts
        for line in ["echo other > DOT; touch RUN/begun RUN/records.jsonl", "touch RUN/begun RUN/records.jsonl"] {
            let _ = std::fs::remove_dir_all(dir.path().join("session"));
            let e = format!("{:#}", s.run(&mut Shell(line)).err().expect("a changed copy"));
            assert!(e.contains("host: [StagedDot]") && e.contains("g.dot"), "{e}");
        }
    }

    #[test]
    fn a_worker_that_dies_before_a_cut_is_in_the_log_leaves_its_reason() {
        let dir = tempfile::tempdir().unwrap();
        let graphs = staged(dir.path());
        let s = session(dir.path(), &graphs, &|| None);
        let crash = "touch RUN/begun; echo planted; exit 7";
        let whole = s.run(&mut Shell(crash)).unwrap();
        assert_eq!((whole.outcomes[0].state, whole.outcomes[0].attempts), (GraphState::Crashed, CRASHES as u32));
        let log = s.dir.join("session.jsonl");
        let lines: Vec<String> = std::fs::read_to_string(&log).unwrap().lines().filter(|l| !l.is_empty()).map(str::to_owned).collect();
        assert_eq!(lines.len(), s.events().unwrap().len());
        let last_cut = s.events().unwrap().iter().rposition(|e| matches!(e, Event::Cut { .. })).unwrap();
        let folder = format!("000.{CRASHES}");
        // it died after the folder was in `void/`, and before
        for in_void in [true, false] {
            std::fs::write(&log, lines[..last_cut].iter().map(|l| format!("\n{l}")).collect::<String>()).unwrap();
            if !in_void {
                std::fs::rename(s.dir.join("void").join(&folder), s.dir.join("runs").join(&folder)).unwrap();
            }
            // a third run would be sealed
            let again = s.run(&mut Shell("touch RUN/begun RUN/records.jsonl")).unwrap();
            assert_eq!((again.outcomes[0].state, again.outcomes[0].attempts), (GraphState::Crashed, CRASHES as u32), "{in_void}");
            assert_eq!(again.outcomes[0].detail, whole.outcomes[0].detail);
            let events = s.events().unwrap();
            let count = |f: fn(&Event) -> bool| events.iter().filter(|e| f(e)).count();
            assert_eq!((count(|e| matches!(e, Event::Process { .. })), count(|e| matches!(e, Event::Cut { .. }))), (CRASHES, CRASHES));
            assert!(s.dir.join("void").join(&folder).join(CUT_FILE).is_file());
        }
    }

    /// A worker that dies after the seal and before it has read the log: where only a clean run counts, the graph is made
    /// again; elsewhere it keeps its value, and nothing in the session says that its log was read.
    #[test]
    fn a_sealed_run_whose_log_nobody_read_is_made_again_where_only_a_clean_one_counts() {
        for clean in [true, false] {
            let dir = tempfile::tempdir().unwrap();
            let graphs = staged(dir.path());
            let s = Session { clean, ..session(dir.path(), &graphs, &|| None) };
            let good = "touch RUN/begun RUN/records.jsonl";
            s.run(&mut Shell(good)).unwrap();
            let log = s.dir.join("session.jsonl");
            let kept: Vec<Event> = s.events().unwrap().into_iter().filter(|e| !matches!(e, Event::End { .. })).collect();
            std::fs::remove_file(&log).unwrap();
            for e in &kept {
                append_line(&log, &serde_json::to_string(e).unwrap()).unwrap();
            }
            assert_eq!((s.events().unwrap(), s.rejected_lines().unwrap()), (kept.clone(), 0));
            assert!(matches!(kept[..], [Event::Open { .. }, Event::Process { process: 1, .. }, Event::Sealed { process: 1, .. }]), "{kept:?}");
            let again = s.run(&mut Shell(good)).unwrap();
            assert_eq!((again.outcomes[0].state, again.outcomes[0].attempts), (GraphState::Ok, if clean { 2 } else { 1 }));
            let events = s.events().unwrap();
            assert_eq!(events.iter().filter(|e| matches!(e, Event::End { .. })).count(), usize::from(clean));
            let cuts: Vec<&Event> = events.iter().filter(|e| matches!(e, Event::Cut { .. })).collect();
            assert_eq!(cuts.len(), usize::from(clean));
            assert!(cuts.iter().all(|e| matches!(e, Event::Cut { process: 1, attempt: 1, why: Why::Interrupted, .. })), "{cuts:?}");
        }
    }

    /// A process that ends badly behind its seal, and a run that the engine's own journal does not call a first attempt.
    #[test]
    fn a_doubtful_run_is_made_again_where_only_a_clean_one_counts() {
        let once = "if [ -e DOT.once ]; then touch RUN/begun RUN/records.jsonl; else touch DOT.once RUN/begun RUN/records.jsonl; BAD; fi";
        let always = "touch RUN/begun RUN/records.jsonl; BAD";
        for (bad, why) in [("exit 3", "(code 3, signal none)"), ("kill -9 $$", "(code none, signal 9)"), ("touch RUN/doubtful", "planted")] {
            for (line, state, attempts) in [(once, GraphState::Ok, 2), (always, GraphState::Crashed, CRASHES as u32)] {
                let dir = tempfile::tempdir().unwrap();
                let graphs = staged(dir.path());
                let line: &'static str = Box::leak(line.replace("BAD", bad).into_boxed_str());
                let s = Session { clean: true, ..session(dir.path(), &graphs, &|| None) };
                let o = s.run(&mut Shell(line)).unwrap().outcomes.remove(0);
                assert_eq!((o.state, o.attempts, o.run.is_some()), (state, attempts, state == GraphState::Ok), "{line}");
                let cuts: Vec<String> = s.events().unwrap().into_iter().filter_map(|e| if let Event::Cut { why: Why::Crashed, detail, .. } = e { Some(detail) } else { None }).collect();
                assert!(cuts.len() == if state == GraphState::Ok { 1 } else { CRASHES } && cuts.iter().all(|c| c.contains(why)), "{why}: {cuts:?}");
                // a worker that died before the cut was written finds the same
                if state == GraphState::Ok {
                    let log = s.dir.join("session.jsonl");
                    let kept: Vec<Event> = s.events().unwrap().into_iter().take_while(|e| !matches!(e, Event::Cut { .. })).collect();
                    std::fs::remove_file(&log).unwrap();
                    kept.iter().for_each(|e| append_line(&log, &serde_json::to_string(e).unwrap()).unwrap());
                    std::fs::remove_file(s.dir.join("void/000.1").join(CUT_FILE)).unwrap();
                    std::fs::rename(s.dir.join("void/000.1"), s.dir.join("runs/000.1")).unwrap();
                    std::fs::remove_dir_all(s.dir.join("runs/000.2")).unwrap();
                    let o = s.run(&mut Shell(line)).unwrap().outcomes.remove(0);
                    assert_eq!((o.state, o.attempts), (state, attempts), "{line}");
                }
                // elsewhere the run keeps its value
                let s = Session { dir: dir.path().join("other"), clean: false, ..session(dir.path(), &graphs, &|| None) };
                let _ = std::fs::remove_file(dir.path().join("g.dot.once"));
                let o = s.run(&mut Shell(line)).unwrap().outcomes.remove(0);
                assert_eq!((o.state, o.attempts), (GraphState::Ok, 1), "{line}");
            }
        }
    }

    #[test]
    fn a_warning_on_two_graphs_is_one_kind() {
        let log = "[2026-01-01 00:00:01.000] @uv::lorentz   WARNING : graph B_B-0123456789abcdef: 12 slots remain\n\
                   [2026-01-01 00:00:02.000] @uv::lorentz   WARNING : graph B_B-fedcba9876543210: 7 slots  remain\n\
                   [2026-01-01 00:00:03.000] @uv::lorentz   INFO    : nothing\n\
                   \u{fffd} ERROR   : other\nERROR   : other\n[x]WARNING at the start of no word\n";
        let kinds = warning_kinds(log.as_bytes()).unwrap();
        // also without a space before it, and at the start of a line, as the writer of a cluster's archives keeps them
        let want = [("ERROR : other", 2), ("WARNING : graph B_B-#: # slots remain", 2), ("WARNING at the start of no word", 1)];
        assert_eq!(kinds, BTreeMap::from(want.map(|(k, n)| (k.to_owned(), n))));
    }

    #[test]
    fn the_rule_for_a_graph_without_a_seal() {
        let run = |pass, first| Step::Run { pass, first };
        assert_eq!(next_step(&[], true), run(1, false));
        // a time-out behind other graphs is never a verdict: once more alone, whatever the limit there, then open
        for raised in [true, false] {
            assert_eq!(next_step(&[cut(Why::TimedOut, 1, false)], raised), run(2, false));
            let twice = [cut(Why::TimedOut, 1, false), cut(Why::TimedOut, 2, true)];
            assert_eq!(next_step(&twice, raised), Step::Open(GraphState::TimedOut));
        }
        // a time-out as the first graph: once more only if the limit alone is higher
        assert_eq!(next_step(&[cut(Why::TimedOut, 1, true)], true), run(2, false));
        assert_eq!(next_step(&[cut(Why::TimedOut, 1, true)], false), Step::Open(GraphState::TimedOut));
        // memory: open only as the first graph
        assert_eq!(next_step(&[cut(Why::Memory, 1, false)], true), run(1, true));
        assert_eq!(next_step(&[cut(Why::Memory, 1, false), cut(Why::Memory, 1, true)], true), Step::Open(GraphState::Memory));
        // crashes and failed starts count as the first graph only
        assert_eq!(next_step(&[cut(Why::Crashed, 1, false), cut(Why::Crashed, 1, true)], true), run(1, true));
        assert_eq!(next_step(&[cut(Why::Crashed, 1, true); CRASHES], true), Step::Open(GraphState::Crashed));
        assert_eq!(next_step(&[cut(Why::NotStarted, 1, true); CRASHES], true), Step::Open(GraphState::NotStarted));
        assert_eq!(next_step(&[cut(Why::Interrupted, 1, false); INTERRUPTIONS], true), Step::Open(GraphState::Crashed));
        // a time-out in pass 1, then a crash in pass 2: pass 2 again, first
        assert_eq!(next_step(&[cut(Why::TimedOut, 1, false), cut(Why::Crashed, 2, true)], true), run(2, true));
    }
}
